//! One bounded resampling pass for folded, non-periodic ruled patches.
//!
//! Truck aligns individual triangles to evaluator normals. When a chord
//! crosses a narrow strip, that alignment reverses a triangle in the
//! parameter chart. Simply reversing it back can leave intersecting sheets.
//! Retry with finer samples on both the surface and its shared trims.

use super::MINIMUM_TOLERANCE;
use super::policy_geometry::{PolicyCurve, PolicySurface};
use truck_meshalgo::prelude::*;
use truck_meshalgo::tessellation::MeshedShellOutcome;
use truck_stepio::r#in::step_geometry::Surface;
use truck_topology::compress::CompressedShell;

type Shell = CompressedShell<Point3, PolicyCurve, PolicySurface>;

#[derive(Clone, Copy, Debug)]
pub(super) struct Sampling {
    tolerance: f64,
    thin_axis: Option<usize>,
}

impl Sampling {
    fn for_patch(surface: &PolicySurface, tol: f64) -> Option<Self> {
        let (du, dv, rows, cols) = match surface.inner() {
            Surface::BSplineSurface(s) => (
                s.udegree(),
                s.vdegree(),
                s.control_points().len(),
                s.control_points().first()?.len(),
            ),
            Surface::NurbsSurface(s) => (
                s.udegree(),
                s.vdegree(),
                s.control_points().len(),
                s.control_points().first()?.len(),
            ),
            _ => return None,
        };
        // The winding check needs one ordinary chart. Do not apply it
        // across a quotient seam or to a piecewise linear spline.
        let axis = match (du, dv) {
            (1, 2..) if rows == 2 => 0,
            (2.., 1) if cols == 2 => 1,
            _ => return None,
        };
        if surface.u_quotient().is_some()
            || surface.v_quotient().is_some()
            || surface.u_period().is_some()
            || surface.v_period().is_some()
        {
            return None;
        }
        let (u, v) = surface.try_range_tuple();
        let ((a, b), (c, d)) = (u?, v?);
        let point = |u, v| surface.subs(u, v);
        let width = if axis == 0 {
            (point(a, c) - point(b, c))
                .magnitude()
                .min((point(a, d) - point(b, d)).magnitude())
        } else {
            (point(a, c) - point(a, d))
                .magnitude()
                .min((point(b, c) - point(b, d)).magnitude())
        };
        if !width.is_finite() || width <= MINIMUM_TOLERANCE {
            return None;
        }
        // Target four times the chord density (quadratic error). For a
        // sub-tolerance end ruling, scale to its width in dyadic steps,
        // limited to five further halvings even at a very narrow tip.
        let scale = (tol / width).ceil().clamp(1., 32.) as usize;
        let tolerance = (tol / (16 * scale.next_power_of_two()) as f64).max(MINIMUM_TOLERANCE);
        (tolerance < tol).then_some(Self {
            tolerance,
            thin_axis: (width < tol).then_some(axis),
        })
    }

    pub(super) fn division(
        self,
        surface: &Surface,
        range: ((f64, f64), (f64, f64)),
        tol: f64,
    ) -> (Vec<f64>, Vec<f64>) {
        let (mut u, mut v) = surface.parameter_division(range, tol.min(self.tolerance));
        if let Some(axis) = self.thin_axis {
            // The tighter tolerance is for the curved direction. Straight
            // rulings need support across the strip, but packing rows too
            // close together lets the stagger between rails dominate the
            // transverse spacing. Use a uniform four-level subdivision.
            let (out, (lo, hi)) = if axis == 0 {
                (&mut u, range.0)
            } else {
                (&mut v, range.1)
            };
            *out = (0..16)
                .map(|i| lo + (hi - lo) * (i as f64 / 16.))
                .chain([hi])
                .collect();
        }
        (u, v)
    }
}

fn mixed_winding(mesh: &PolygonMesh) -> bool {
    let uv = mesh.uv_coords();
    let mut positive = false;
    let mut negative = false;
    for &[a, b, c] in mesh.tri_faces() {
        let [Some(i), Some(j), Some(k)] = [a.uv, b.uv, c.uv] else {
            return false;
        };
        let area = (uv[j] - uv[i]).perp_dot(uv[k] - uv[i]);
        positive |= area > 0.;
        negative |= area < 0.;
        if positive && negative {
            return true;
        }
    }
    false
}

// Predict at most one expensive thin patch. Retain shared edge identity,
// vertex IDs and the source uncertainty. An explicit diagnostic/probe run
// must see the original face indices and exactly the normal two passes.
fn preview(shell: &Shell, tol: f64) -> Option<(usize, Shell)> {
    if rayon::current_num_threads() < 2 || shell.faces.len() < 2 {
        return None;
    }
    let (i, sampling) = shell.faces.iter().enumerate().find_map(|(i, face)| {
        // Probing an unsupported carrier must not escape Truck's
        // per-face failure boundary.
        let sampling =
            std::panic::catch_unwind(|| Sampling::for_patch(&face.surface, tol)).ok()??;
        sampling.thin_axis.map(|_| (i, sampling))
    })?;
    if std::env::vars_os().any(|(key, _)| key.to_string_lossy().starts_with("TRUCK_")) {
        return None;
    }
    let mut patch = Shell {
        vertices: shell.vertices.clone(),
        edges: Vec::new(),
        faces: vec![shell.faces[i].clone()],
        source_geometric_uncertainty: shell.source_geometric_uncertainty,
    };
    // Start the expensive face as soon as its own edges are ready.
    // An unrelated edge may itself require a full traversal scan.
    let mut local = std::collections::HashMap::new();
    let face = &mut patch.faces[0];
    face.surface.ruled_retry = Some(sampling);
    for edge in face.boundaries.iter_mut().flatten() {
        let source = shell.edges.get(edge.index)?;
        edge.index = *local.entry(edge.index).or_insert_with(|| {
            let mut trimmed = source.clone();
            trimmed.curve.retry_tolerance = sampling.tolerance;
            patch.edges.push(trimmed);
            patch.edges.len() - 1
        });
    }
    Some((i, patch))
}

fn request_retry(shell: &mut Shell, original: &MeshedShellOutcome, tol: f64) -> bool {
    let mut retry = false;
    for (face, src) in original.shell.faces.iter().zip(&mut shell.faces) {
        let Some(mesh) = &face.surface else {
            continue;
        };
        if !matches!(
            src.surface.inner(),
            Surface::BSplineSurface(_) | Surface::NurbsSurface(_)
        ) || !mixed_winding(mesh)
        {
            continue;
        }
        let Some(sampling) = Sampling::for_patch(&src.surface, tol) else {
            continue;
        };
        src.surface.ruled_retry = Some(sampling);
        for edge in src.boundaries.iter().flatten() {
            let cap = &mut shell.edges[edge.index].curve.retry_tolerance;
            *cap = cap.min(sampling.tolerance);
        }
        retry = true;
    }
    retry
}

// Recompute every face touching a tightened trim, plus every plane
// (Truck resolves planar chord crossings before it builds any faces).
// Retaining the full edge array keeps edge IDs stable and gives us a
// fresh, canonical polyline for *every* boundary, including the preview.
fn retry_region(
    shell: &Shell,
    skip: usize,
    run: &impl Fn(&Shell) -> MeshedShellOutcome,
) -> (Vec<usize>, MeshedShellOutcome) {
    use truck_stepio::r#in::step_geometry::ElementarySurface;
    let mut region = Shell {
        vertices: shell.vertices.clone(),
        edges: shell.edges.clone(),
        faces: vec![],
        source_geometric_uncertainty: shell.source_geometric_uncertainty,
    };
    let mut indices = vec![];
    for (index, face) in shell.faces.iter().enumerate() {
        if index == skip {
            continue;
        }
        let planar = matches!(
            face.surface.inner(),
            Surface::ElementarySurface(ElementarySurface::Plane(_))
        );
        let tightened = face
            .boundaries
            .iter()
            .flatten()
            .any(|e| shell.edges[e.index].curve.retry_tolerance.is_finite());
        if planar || tightened || face.surface.ruled_retry.is_some() {
            indices.push(index);
            region.faces.push(face.clone());
        }
    }
    (indices, run(&region))
}

// Walk the same source boundary in both index spaces. Compare the
// complete edge, including direction and every interior point: a
// neighboring face may have requested a tighter cap.
fn matches_boundary(
    source: &MeshedShellOutcome,
    index: usize,
    original: &MeshedShellOutcome,
    global: usize,
    retry: &MeshedShellOutcome,
) -> bool {
    let face = &source.shell.faces[index];
    let wires = &original.shell.faces[global].boundaries;
    face.surface.is_some()
        && face.boundaries.len() == wires.len()
        && face.boundaries.iter().zip(wires).all(|(local, wire)| {
            local.len() == wire.len()
                && local.iter().zip(wire).all(|(e, other)| {
                    let edge = &source.shell.edges[e.index];
                    let (a, b) = edge.vertices;
                    e.orientation == other.orientation
                        && edge == &retry.shell.edges[other.index]
                        && source.shell.vertices[a] == retry.shell.vertices[a]
                        && source.shell.vertices[b] == retry.shell.vertices[b]
                })
        })
}

fn combine(
    original: &MeshedShellOutcome,
    skip: usize,
    mut patch: MeshedShellOutcome,
    (indices, mut changed): (Vec<usize>, MeshedShellOutcome),
) -> Option<MeshedShellOutcome> {
    if !matches_boundary(&patch, 0, original, skip, &changed)
        || changed.face_failures.iter().any(Option::is_some)
        || original.face_failures.iter().any(Option::is_some)
    {
        return None;
    }
    for i in 0..original.shell.faces.len() {
        if i != skip
            && indices.binary_search(&i).is_err()
            && !matches_boundary(original, i, original, i, &changed)
        {
            return None;
        }
    }
    let mut result = original.clone();
    result.shell.edges = std::mem::take(&mut changed.shell.edges);
    // Faces and their diagnostics are parallel arrays in source order.
    // Keep the original global boundaries, orientation and provenance.
    let mut replace = |i: usize, mesh: &mut MeshedShellOutcome| -> Option<()> {
        result.shell.faces[i].surface = mesh.shell.faces.pop()?.surface;
        result.face_failures[i] = mesh.face_failures.pop()?;
        result.face_diagnoses[i] = mesh.face_diagnoses.pop()?;
        result.band_attempts[i] = mesh.band_attempts.pop()?;
        result.cone_band_attempts[i] = mesh.cone_band_attempts.pop()?;
        result.torus_band_attempts[i] = mesh.torus_band_attempts.pop()?;
        Some(())
    };
    for i in indices.into_iter().rev() {
        replace(i, &mut changed)?;
    }
    replace(skip, &mut patch)?;
    Some(result)
}

pub(super) fn triangulate(
    shell: &mut Shell,
    tol: f64,
    run: impl Fn(&Shell) -> MeshedShellOutcome + Sync,
) -> MeshedShellOutcome {
    let (original, refined) = if let Some((i, patch)) = preview(shell, tol) {
        let (early, (original, region)) = rayon::join(
            || std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| run(&patch))).ok(),
            || {
                let original = run(shell);
                if !request_retry(shell, &original, tol) {
                    return (original, None);
                }
                let region = shell.faces[i]
                    .surface
                    .ruled_retry
                    .is_some()
                    .then(|| retry_region(shell, i, &run));
                (original, Some(region))
            },
        );
        let Some(region) = region else {
            return original;
        };
        let refined = early
            .zip(region)
            .and_then(|(patch, region)| combine(&original, i, patch, region))
            .unwrap_or_else(|| run(shell));
        (original, refined)
    } else {
        let original = run(shell);
        if !request_retry(shell, &original, tol) {
            return original;
        }
        (original, run(shell))
    };
    // Accept or reject the shell as a whole.
    for ((before, after), src) in original
        .shell
        .faces
        .iter()
        .zip(&refined.shell.faces)
        .zip(&shell.faces)
    {
        if before
            .surface
            .as_ref()
            .is_some_and(|p| !p.faces().is_empty())
            && after.surface.as_ref().is_none_or(|p| p.faces().is_empty())
        {
            return original;
        }
        // A shared trim also changes the adjacent face. Reject a new
        // fold there, even if the original patch now meshes cleanly.
        if matches!(
            src.surface.inner(),
            Surface::BSplineSurface(_) | Surface::NurbsSurface(_)
        ) && after.surface.as_ref().is_some_and(mixed_winding)
            && (src.surface.ruled_retry.is_some()
                || !before.surface.as_ref().is_some_and(mixed_winding))
        {
            return original;
        }
    }
    refined
}

#[cfg(test)]
mod tests {
    use super::*;
    use truck_topology::compress::{CompressedEdge, CompressedFace};

    fn triangle_edge(mid_y: f64, orientation: bool) -> MeshedShellOutcome {
        let a = Point3::new(0., 0., 0.);
        let b = Point3::new(1., 0., 0.);
        MeshedShellOutcome {
            shell: CompressedShell {
                vertices: vec![a, b],
                edges: vec![CompressedEdge {
                    vertices: (0, 1),
                    curve: vec![a, Point3::new(0.5, mid_y, 0.), b].into(),
                }],
                faces: vec![CompressedFace {
                    boundaries: vec![vec![(0, true).into()]],
                    orientation,
                    surface: Some(PolygonMesh::default()),
                    provenance: Default::default(),
                }],
                source_geometric_uncertainty: None,
            },
            face_failures: vec![None],
            face_diagnoses: vec![None],
            band_attempts: vec![None],
            cone_band_attempts: vec![None],
            torus_band_attempts: vec![None],
        }
    }

    #[test]
    fn early_patch_requires_the_entire_shared_polyline() {
        let rest = triangle_edge(0., false);
        let merge = |patch| combine(&rest, 0, patch, (vec![], rest.clone()));
        assert!(merge(triangle_edge(f64::EPSILON, true)).is_none());
        let mut missing = triangle_edge(0., true);
        missing.shell.faces[0].surface = None;
        assert!(merge(missing).is_none());
        let mut moved = triangle_edge(0., true);
        moved.shell.vertices[0].x += f64::EPSILON;
        assert!(merge(moved).is_none());
        // A preview may number its only edge differently. Keep the
        // original wire and reject the same samples in reverse order.
        let mut local = triangle_edge(0., true);
        local
            .shell
            .edges
            .insert(0, triangle_edge(1., true).shell.edges.remove(0));
        local.shell.faces[0].boundaries[0][0].index = 1;
        let result = merge(local.clone()).unwrap();
        assert_eq!(result.shell.faces[0].boundaries[0][0].index, 0);
        local.shell.faces[0].boundaries[0][0].orientation = false;
        assert!(merge(local).is_none());
        assert!(!result.shell.faces[0].orientation);
        assert_eq!(result.face_failures.len(), 1);
        assert_eq!(result.face_diagnoses.len(), 1);
        assert_eq!(result.band_attempts.len(), 1);
        assert_eq!(result.cone_band_attempts.len(), 1);
        assert_eq!(result.torus_band_attempts.len(), 1);
    }
}
