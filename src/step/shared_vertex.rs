//! Reconcile independently approximated STEP junctions before sampling.
//!
//! An open spline may extend past its edge. An interior trim vertex can be
//! slightly off the carrier even when one position satisfies the vertex and
//! *all* its incident curves within the declared source uncertainty. Use that
//! position consistently throughout the display shell or leave it untouched.

use super::policy_geometry::{PolicyCurve, PolicySurface};
use rayon::prelude::*;
use truck_meshalgo::prelude::*;
use truck_meshalgo::tessellation::source_edge::{
    ParamTraversal, SOURCE_INCIDENCE_TOLERANCE, SourceEdgeTraversal as Traversal,
    establish_source_edge_traversal as traverse,
};
use truck_stepio::r#in::step_geometry::Curve3D;
use truck_topology::compress::{CompressedEdge, CompressedShell};

type Shell = CompressedShell<Point3, PolicyCurve, PolicySurface>;

pub(super) fn reconcile(shell: &mut Shell, tol: f64) {
    let Some(eps) = shell
        .source_geometric_uncertainty
        .filter(|&e| e >= SOURCE_INCIDENCE_TOLERANCE && e < tol)
    else {
        return;
    };
    // Accept only the first valid proposal in source order. A move can
    // affect the other edges at this junction and their neighbors, so
    // discard all speculative work past that point and resume on the
    // updated vertices. No shell-sized list of proposals is needed.
    let mut remaining = shell.edges.as_slice();
    while let Some((offset, (i, point))) =
        remaining
            .par_iter()
            .enumerate()
            .find_map_first(|(index, edge)| {
                if !matches!(
                    edge.curve.inner(),
                    Curve3D::BSplineCurve(_) | Curve3D::NurbsCurve(_)
                ) {
                    return None;
                }
                // Preserve Truck's per-edge panic containment on malformed input.
                let proposal =
                    std::panic::catch_unwind(|| candidate(shell, edge, eps, tol)).ok()??;
                Some((index, proposal))
            })
    {
        shell.vertices[i] = point;
        remaining = &remaining[offset + 1..];
    }
}

fn candidate(
    shell: &Shell,
    edge: &CompressedEdge<PolicyCurve>,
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
        let wrap = |c| PolicyCurve::new(c, Default::default(), false);
        Shell {
            vertices: vec![p, q, r],
            edges: vec![
                CompressedEdge {
                    vertices: (0, 1),
                    curve: wrap(Curve3D::BSplineCurve(BSplineCurve::new(
                        KnotVec::bezier_knot(1),
                        vec![Point3::new(-1., offset, 0.), q],
                    ))),
                },
                CompressedEdge {
                    vertices: (2, 0),
                    curve: wrap(Curve3D::Line(Line(r, Point3::new(0., neighbor, 0.)))),
                },
            ],
            faces: vec![],
            source_geometric_uncertainty: Some(EPS),
        }
    }

    #[test]
    fn scan_cache_is_exact_even_one_ulp_off_grid() {
        let mut shell = junction(1.8 * EPS, 0.);
        // Use three controls so this tests the sampled grid, not the
        // two-control direct evaluator.
        shell.edges[0].curve = PolicyCurve::new(
            Curve3D::BSplineCurve(BSplineCurve::new(
                KnotVec::bezier_knot(2),
                vec![
                    Point3::new(-1., 1.8 * EPS, 0.),
                    Point3::new(0., 1.8 * EPS, 0.),
                    shell.vertices[1],
                ],
            )),
            Default::default(),
            false,
        );
        let mut direct = shell.clone();
        crate::step::traversal_grid::prepare(&mut shell, 0.01);
        let curve = &shell.edges[0].curve;
        let grid = curve.grid.as_ref().unwrap();
        let t = 0.5_f64;
        assert_eq!(grid.get(t), Some(curve.inner().subs(t)));
        for u in [t.next_up(), t.next_down(), -0.1, 1.1] {
            assert_eq!(grid.get(u), None);
            assert_eq!(curve.subs(u), curve.inner().subs(u));
        }
        assert!(shell.edges[1].curve.grid.is_none());
        reconcile(&mut shell, 0.01);
        reconcile(&mut direct, 0.01);
        assert_eq!(shell.vertices, direct.vertices);
        assert!(shell.vertices[0].y > 0.);
    }

    #[test]
    fn ordinary_spline_endpoints_need_no_scan_buffer() {
        let mut shell = junction(0., 0.);
        shell.vertices[0] = Point3::new(-1., 0., 0.);
        crate::step::traversal_grid::prepare(&mut shell, 0.01);
        assert!(shell.edges[0].curve.grid.is_none());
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
    fn earlier_shared_vertex_repair_invalidates_later_proposal() {
        // Both carriers initially propose distinct, valid midpoints.
        // After the first edit the second carrier is already within EPS.
        let mut shell = junction(1.8 * EPS, 0.);
        let offset = 1.7 * EPS;
        shell.vertices[2] = Point3::new(1., offset, 0.);
        shell.edges[1] = CompressedEdge {
            vertices: (0, 2),
            curve: PolicyCurve::new(
                Curve3D::BSplineCurve(BSplineCurve::new(
                    KnotVec::bezier_knot(1),
                    vec![Point3::new(-1., offset, 0.), shell.vertices[2]],
                )),
                Default::default(),
                false,
            ),
        };
        crate::step::traversal_grid::prepare(&mut shell, 0.01);
        let (_, expected) = candidate(&shell, &shell.edges[0], EPS, 0.01).unwrap();
        let (_, stale) = candidate(&shell, &shell.edges[1], EPS, 0.01).unwrap();
        assert_ne!(expected, stale);
        reconcile(&mut shell, 0.01);
        assert_eq!(shell.vertices[0], expected);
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
