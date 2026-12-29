//! Reconcile independently approximated STEP junctions before sampling.
//!
//! An open spline may extend past its edge. An interior trim vertex can be
//! slightly off the carrier even when one position satisfies the vertex and
//! *all* its incident curves within the declared source uncertainty. Use that
//! position consistently throughout the display shell or leave it untouched.

use truck_meshalgo::prelude::*;
use truck_meshalgo::tessellation::source_edge::{
    ParamTraversal, SOURCE_INCIDENCE_TOLERANCE, SourceEdgeTraversal as Traversal,
    establish_source_edge_traversal as traverse,
};
use truck_stepio::r#in::step_geometry::{Curve3D, Surface};
use truck_topology::compress::{CompressedEdge, CompressedShell};

type Shell = CompressedShell<Point3, Curve3D, Surface>;

pub(super) fn reconcile(shell: &mut Shell, tol: f64) {
    let Some(eps) = shell
        .source_geometric_uncertainty
        .filter(|&e| e >= SOURCE_INCIDENCE_TOLERANCE && e < tol)
    else {
        return;
    };
    for edge in &shell.edges {
        if !matches!(
            edge.curve,
            Curve3D::BSplineCurve(_) | Curve3D::NurbsCurve(_)
        ) {
            continue;
        }
        // Preserve Truck's per-edge panic containment on malformed input.
        if let Ok(Some((i, p))) = std::panic::catch_unwind(|| candidate(shell, edge, eps, tol)) {
            shell.vertices[i] = p;
        }
    }
}

fn candidate(
    shell: &Shell,
    edge: &CompressedEdge<Curve3D>,
    eps: f64,
    tol: f64,
) -> Option<(usize, Point3)> {
    let (i, j) = edge.vertices;
    let (a, b) = (shell.vertices[i], shell.vertices[j]);
    let curve = &edge.curve;
    let (lo, hi) = curve.evaluation_range();
    let (first, last) = (curve.subs(lo), curve.subs(hi));
    // Only consider one interior trim on an otherwise anchored open spline.
    let (da, db) = (a.distance(first), b.distance(last));
    if i == j
        || first.distance(last) <= tol
        || !((da > tol && db <= eps) || (db > tol && da <= eps))
    {
        return None;
    }
    if !matches!(
        traverse(curve, a, b, false, eps, tol),
        Traversal::Unresolved { .. }
    ) {
        return None;
    }
    // Two uncertainty balls can intersect only within 2 eps. This search
    // proposes a point, never a traversal to use for tessellation.
    let Traversal::CanonicalBySourceInterval {
        traversal: ParamTraversal::Simple { start, end },
        witness: w,
    } = traverse(curve, a, b, false, 2.0 * eps, tol)
    else {
        return None;
    };
    let (index, t) = match (w.start_residual > eps, w.end_residual > eps) {
        (true, false) if da > tol => (i, start),
        (false, true) if db > tol => (j, end),
        _ => return None,
    };
    let original = shell.vertices[index];
    let point = original.midpoint(curve.subs(t));
    if point.distance(original) > eps {
        return None;
    }
    // Require a common point at the original precision on every incident edge.
    let mut incident = 0;
    for other in &shell.edges {
        let (u, v) = other.vertices;
        if u != index && v != index {
            continue;
        }
        incident += 1;
        let at = |k| if k == index { point } else { shell.vertices[k] };
        if u == v || at(u).distance(at(v)) <= eps {
            return None;
        }
        // Check the traversal that Truck will actually use. In particular,
        // an endpoint accepted under mesh tolerance must also pass at eps.
        match traverse(&other.curve, at(u), at(v), false, eps, tol) {
            Traversal::CanonicalByEvalRange { range: (lo, hi) }
                if other.curve.subs(lo).distance(at(u)) <= eps
                    && other.curve.subs(hi).distance(at(v)) <= eps => {}
            Traversal::CanonicalBySourceInterval {
                traversal: ParamTraversal::Simple { .. },
                ..
            } => {}
            _ => return None,
        }
    }
    (incident > 1).then_some((index, point))
}

#[cfg(test)]
mod tests {
    use super::*;
    use truck_stepio::r#in::step_geometry::{BSplineCurve, KnotVec, Line};
    use truck_topology::compress::CompressedEdge;

    const EPS: f64 = 1e-4;

    // The first edge starts halfway along a longer spline. Its carrier and
    // the incident line independently approximate a shared vertex.
    fn junction(offset: f64, neighbor: f64) -> Shell {
        let p = Point3::new(0., 0., 0.);
        let q = Point3::new(1., offset, 0.);
        let r = Point3::new(0., -1., 0.);
        Shell {
            vertices: vec![p, q, r],
            edges: vec![
                CompressedEdge {
                    vertices: (0, 1),
                    curve: Curve3D::BSplineCurve(BSplineCurve::new(
                        KnotVec::bezier_knot(1),
                        vec![Point3::new(-1., offset, 0.), q],
                    )),
                },
                CompressedEdge {
                    vertices: (2, 0),
                    curve: Curve3D::Line(Line(r, Point3::new(0., neighbor, 0.))),
                },
            ],
            faces: vec![],
            source_geometric_uncertainty: Some(EPS),
        }
    }

    #[test]
    fn shared_point_must_meet_every_incidence_at_source_precision() {
        let mut shell = junction(1.8 * EPS, 0.);
        reconcile(&mut shell, 0.01);
        let y = shell.vertices[0].y;
        assert!(y <= EPS && (1.8 * EPS - y).abs() <= EPS, "shared y {y}");
        assert_eq!(shell.source_geometric_uncertainty, Some(EPS));
    }

    #[test]
    fn stable_or_incompatible_vertices_stay_put() {
        let mut undeclared = junction(1.8 * EPS, 0.);
        undeclared.source_geometric_uncertainty = None;
        for mut shell in [
            junction(0.8 * EPS, 0.),
            junction(2.1 * EPS, 0.),
            junction(1.8 * EPS, -0.5 * EPS),
            undeclared,
        ] {
            reconcile(&mut shell, 0.01);
            assert_eq!(shell.vertices[0].y, 0.);
        }
    }
}
