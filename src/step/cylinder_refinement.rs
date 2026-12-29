//! Bound interior cylinder chords before flattening a STEP face.
//!
//! A straight generatrix needs only its endpoints. On a winding strip the
//! corresponding grid rows can miss the material entirely, leaving Truck's
//! UV triangulation to join the trims across nearly a full turn. The lifted
//! UVs still describe the correct region. Subdivide there, without changing
//! any of the canonical edge samples shared with neighboring faces.

use std::collections::HashMap;
use std::f64::consts::FRAC_PI_2;
use truck_meshalgo::prelude::*;
use truck_stepio::r#in::step_geometry::Surface;

use super::cylinder::identify_source_cylinder;

/// Match the work cap in Truck’s surface subdivision.
/// If a pathological chart exhausts it, keep the complete original face.
const MAX_ADDED_VERTICES: usize = 1 << 16;

pub(super) fn refine(surface: &Surface, mesh: &PolygonMesh, tol: f64) -> Option<PolygonMesh> {
    let radius = identify_source_cylinder(surface)
        .ok()?
        .schema()
        .radius()
        .get();
    // An inverted Processor exchanges the generatrix and revolution axes.
    let axis = if surface.u_period().is_some() { 0 } else { 1 };
    // Sagitta = 2 R sin²(span / 4). Use the lifted span, never the shortest
    // arc between the endpoints, which can be on different turns.
    let span = 4.0 * (tol / (2.0 * radius)).min(0.5).sqrt().asin();
    if !span.is_finite() || span <= 0.0 {
        return None;
    }
    // Ordinary strips already have a dedicated grid in Truck. Only
    // oblique trims (changing both angle and height) need this refinement.
    // Avoid building incidence on meshes that already meet the bound.
    let coords = mesh.uv_coords();
    let mut widest = 0.0_f64;
    for &[a, b, c] in mesh.tri_faces() {
        let [x, y, z] = [a.uv?, b.uv?, c.uv?].map(|i| coords[i][axis]);
        widest = widest.max(x.max(y).max(z) - x.min(y).min(z));
    }
    if widest <= span {
        return None;
    }
    let mut counts = HashMap::new();
    for &[a, b, c] in mesh.tri_faces() {
        for (i, j) in [(a, b), (b, c), (c, a)] {
            let (i, j) = (i.uv?, j.uv?);
            *counts.entry((i.min(j), i.max(j))).or_insert(0) += 1;
        }
    }
    // The widest trim interval is a lower bound on achievable angular
    // resolution. Never split a boundary on just one incident face.
    let mut limit = span;
    let mut oblique = false;
    for ((i, j), count) in counts {
        if count != 2 {
            let d = coords[i] - coords[j];
            limit = limit.max(d[axis].abs());
            oblique |= d.x.abs() > TOLERANCE && d.y.abs() > TOLERANCE;
        }
    }
    if !oblique || widest <= limit {
        return None;
    }
    // Round up to whole intervals per quadrant so cuts line up along common
    // meridians, including at the seam and across opposite sides.
    let step = FRAC_PI_2 / (FRAC_PI_2 / span).ceil();
    let mut attrs = mesh.attributes().clone();
    let mut pending = Vec::new();
    let mut faces = Vec::with_capacity(mesh.tri_faces().len());
    let mut cuts = HashMap::new();
    for &original in mesh.tri_faces() {
        pending.push(original);
        while let Some(mut tri) = pending.pop() {
            let uv = |v: StandardVertex| attrs.uv_coords[v.uv.unwrap()];
            tri.sort_by(|a, b| uv(*a)[axis].total_cmp(&uv(*b)[axis]));
            let [a, b, c] = tri;
            let (lo, hi) = (uv(a)[axis], uv(c)[axis]);
            // Allow for subtraction of two lifted meridians far from zero.
            let slack = 8.0 * f64::EPSILON * lo.abs().max(hi.abs());
            if hi - lo <= limit + slack {
                // Truck may have flipped a broad chord to match its world normal.
                // Recover the chart winding before applying the face orientation.
                if (uv(b) - uv(a)).perp_dot(uv(c) - uv(a)) < 0.0 {
                    tri.swap(1, 2);
                }
                faces.push(tri);
                continue;
            }
            // Only the extreme pair spans the whole angular interval. Repeating
            // the same edge-local split from either side keeps the mesh conforming.
            let key = (a.uv?, c.uv?);
            let cut = if let Some(&v) = cuts.get(&key) {
                v
            } else {
                // Bound work on pathological lifts and never return a partial split.
                if cuts.len() >= MAX_ADDED_VERTICES {
                    return None;
                }
                let angle = ((lo + hi) * 0.5 / step).round() * step;
                if !(lo < angle && angle < hi) {
                    return None;
                }
                let mut p = uv(a) + (uv(c) - uv(a)) * ((angle - lo) / (hi - lo));
                p[axis] = angle;
                let v = StandardVertex {
                    pos: attrs.positions.len(),
                    uv: Some(attrs.uv_coords.len()),
                    nor: Some(attrs.normals.len()),
                };
                attrs.positions.push(surface.subs(p.x, p.y));
                attrs.normals.push(surface.normal(p.x, p.y));
                attrs.uv_coords.push(p);
                cuts.insert(key, v);
                v
            };
            pending.extend([[a, b, cut], [cut, b, c]]);
        }
    }
    Some(PolygonMesh::debug_new(
        attrs,
        Faces::from_tri_and_quad_faces(faces, vec![]),
    ))
}
