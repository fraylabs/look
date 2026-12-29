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
pub(super) enum Grid {
    Linear {
        lo: f64,
        hi: f64,
        inverse: f64,
        a: Point3,
        b: Point3,
    },
    Samples(Samples),
}

#[derive(Debug)]
pub(super) struct Samples {
    origin: f64,
    step: f64,
    points: Vec<Point3>,
}

impl Drop for Samples {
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
        // Two clamped controls have just one nonzero span. Keep the
        // basis formula instead of a table, freeing slots for splines
        // whose basis evaluation actually benefits from caching.
        if let Curve3D::BSplineCurve(s) = curve
            && let &[a, b] = s.control_points().as_slice()
            && s.degree() == 1
            && s.knot_vec()[0] == origin
            && s.knot_vec()[3] == end
            && end - origin > TOLERANCE
        {
            return Some(Self::Linear {
                lo: origin,
                hi: end,
                inverse: (end - origin).recip(),
                a,
                b,
            });
        }
        AVAILABLE
            .try_update(Ordering::Relaxed, Ordering::Relaxed, |n| n.checked_sub(1))
            .ok()?;
        let mut grid = Samples {
            origin,
            step,
            points: vec![],
        };
        grid.points = (0..INTERVALS + 1)
            .into_par_iter()
            .with_min_len(2048)
            .map(|i| curve.subs(origin + step * i as f64))
            .collect();
        Some(Self::Samples(grid))
    }

    #[inline]
    pub(super) fn get(&self, t: f64) -> Option<Point3> {
        match self {
            Self::Linear {
                lo,
                hi,
                inverse,
                a,
                b,
            } => {
                // Match Truck's order of operations for the degree-one
                // basis and the weighted control-point sum. Keep general
                // evaluation for parameters outside the clamped span.
                if !(*lo..=*hi).contains(&t) {
                    return None;
                }
                let left = inverse * (hi - t);
                Some(Point3::from_vec(
                    (Vector3::zero() + a.to_vec() * left) + b.to_vec() * (1.0 - left),
                ))
            }
            Self::Samples(samples) => samples.get(t),
        }
    }
}

impl Samples {
    #[inline]
    fn get(&self, t: f64) -> Option<Point3> {
        let i = ((t - self.origin) / self.step).round() as usize;
        let p = self.points.as_slice().get(i)?;
        // No interpolation or snapping, including at the ends of the scan.
        ((self.origin + self.step * i as f64).to_bits() == t.to_bits()).then_some(*p)
    }
}

pub(super) fn prepare(shell: &mut CompressedShell<Point3, PolicyCurve, PolicySurface>, tol: f64) {
    let vertices = &shell.vertices;
    // Each table claims a slot atomically. When requests race for
    // the last one, the loser still runs the exact evaluator.
    shell.edges.par_iter_mut().for_each(|edge| {
        let curve = edge.curve.inner();
        let (i, j) = edge.vertices;
        if i == j || !matches!(curve, Curve3D::BSplineCurve(_) | Curve3D::NurbsCurve(_)) {
            return;
        }
        // Preserve the per-edge panic boundary for malformed inputs.
        if let Ok(Some(grid)) =
            std::panic::catch_unwind(|| Grid::build(curve, vertices[i], vertices[j], tol))
        {
            edge.curve.grid = Some(Arc::new(grid));
        }
    });
}

#[cfg(test)]
mod tests {
    use super::*;
    use truck_stepio::r#in::step_geometry::{BSplineCurve, KnotVec};

    #[test]
    fn clamped_span_matches_truck_across_the_scan() {
        let (lo, hi) = (-0.125, 5.78);
        let a = Point3::new(-1.0, 1.0, 0.0);
        let b = Point3::new(0.25, -7.2, -0.0);
        let curve = Curve3D::BSplineCurve(BSplineCurve::new(
            KnotVec::from(vec![lo, lo, hi, hi]),
            vec![a, b],
        ));
        let grid = Grid::build(&curve, a.midpoint(b), b, 0.01).unwrap();
        assert!(matches!(grid, Grid::Linear { .. }));
        for i in 0..=INTERVALS {
            let t = lo + (hi - lo) / INTERVALS as f64 * i as f64;
            let bits = |p: Point3| [p.x, p.y, p.z].map(f64::to_bits);
            assert_eq!(bits(grid.get(t).unwrap()), bits(curve.subs(t)));
        }
        assert!(grid.get(lo - 1.0).is_none());
        assert!(grid.get(hi + 1.0).is_none());
    }
}
