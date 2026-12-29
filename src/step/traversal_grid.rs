//! Reuse exact evaluations across repeated source-edge traversal checks.
//!
//! Truck isolates a trim endpoint by scanning an evenly spaced parameter
//! grid twice, then repeating for the other endpoint. A shared vertex and
//! a retry can revisit that same grid. Only the curve evaluations are
//! cached. Every root, residual and uniqueness check still runs in Truck.

use super::policy_geometry::{PolicyCurve, PolicySurface};
use rayon::prelude::*;
use std::sync::{
    Arc,
    atomic::{AtomicUsize, Ordering},
};
use truck_meshalgo::prelude::*;
use truck_stepio::r#in::step_geometry::Curve3D;
use truck_topology::compress::CompressedShell;

// Match the finer scan in truck-meshalgo's source_edge::isolate_vertex_root.
// A change in Truck's grid can reduce hits, never change the curve.
const INTERVALS: usize = 1 << 17;
// A table costs 3 MiB plus one endpoint. Bound the total across assemblies
// and concurrent import requests. When full, use the normal evaluator.
static AVAILABLE: AtomicUsize = AtomicUsize::new(16);

#[derive(Debug)]
pub(super) struct Grid {
    origin: f64,
    step: f64,
    points: Vec<Point3>,
}

impl Drop for Grid {
    fn drop(&mut self) {
        AVAILABLE.fetch_add(1, Ordering::Relaxed);
    }
}

impl Grid {
    fn build(curve: &Curve3D, a: Point3, b: Point3, tol: f64) -> Option<Self> {
        let (origin, end) = curve.evaluation_range();
        let step = (end - origin) / INTERVALS as f64;
        if !step.is_finite()
            || step <= 0.0
            || (curve.subs(origin).distance(a) <= tol && curve.subs(end).distance(b) <= tol)
        {
            return None;
        }
        AVAILABLE
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |n| n.checked_sub(1))
            .ok()?;
        let mut grid = Self {
            origin,
            step,
            points: vec![],
        };
        grid.points = (0..INTERVALS + 1)
            .into_par_iter()
            .with_min_len(2048)
            .map(|i| curve.subs(origin + step * i as f64))
            .collect();
        Some(grid)
    }

    #[inline]
    pub(super) fn get(&self, t: f64) -> Option<Point3> {
        let i = ((t - self.origin) / self.step).round() as usize;
        let p = self.points.as_slice().get(i)?;
        // No interpolation or snapping, including at the ends of the scan.
        ((self.origin + self.step * i as f64).to_bits() == t.to_bits()).then_some(*p)
    }
}

pub(super) fn prepare(shell: &mut CompressedShell<Point3, PolicyCurve, PolicySurface>, tol: f64) {
    let vertices = &shell.vertices;
    for edge in &mut shell.edges {
        let curve = edge.curve.inner();
        let (i, j) = edge.vertices;
        if i == j || !matches!(curve, Curve3D::BSplineCurve(_) | Curve3D::NurbsCurve(_)) {
            continue;
        }
        // Preserve the per-edge panic boundary for malformed inputs.
        if let Ok(Some(grid)) =
            std::panic::catch_unwind(|| Grid::build(curve, vertices[i], vertices[j], tol))
        {
            edge.curve.grid = Some(Arc::new(grid));
        }
    }
}
