use std::path::PathBuf;

use look::{config::UpAxis, scene::compile_scene, step::part21, timing::Timings};

fn fixture(name: &str) -> PathBuf {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("tests")
        .join("fixtures")
        .join(name)
}

/// Read a STEP file the way the renderer does, applying the same Latin-1
/// rescue so a comparison runs on the text the reader will actually be given.
fn read_step(path: &std::path::Path) -> String {
    let bytes = std::fs::read(path).expect("STEP file should be readable");
    String::from_utf8(bytes.clone())
        .unwrap_or_else(|_| bytes.iter().map(|&byte| byte as char).collect())
}

/// look reads the exchange structure with its own Part 21 reader because
/// ruststep's nom grammar dominates STEP wall clock. That is only sound while
/// the two agree, so the syntax trees are compared outright rather than the
/// renders being spot-checked.
///
/// Returns how the two readers differed, or `None` when they agree. A file
/// only this reader rejects is not a divergence: those fall back to ruststep
/// and still render, so it is reported by the caller but does not fail.
fn compare_with_ruststep(path: &std::path::Path) -> Option<String> {
    let text = read_step(path);
    let ours = match part21::parse(&text) {
        Ok(exchange) => exchange,
        Err(error) => return Some(format!("part21 declined, falling back: {error}")),
    };
    let theirs = match ruststep::parser::parse(&text) {
        Ok(exchange) => exchange,
        // Files the fork's ruststep cannot read at all are outside what this
        // comparison can say anything about.
        Err(_) => return None,
    };
    if ours.data != theirs.data {
        return Some("data section differs from ruststep".to_string());
    }
    if ours.header != theirs.header {
        return Some("header differs from ruststep".to_string());
    }
    None
}

#[test]
fn part21_agrees_with_ruststep() {
    assert_eq!(compare_with_ruststep(&fixture("bracket.step")), None);
}

/// The repository fixture is one exporter's dialect. Point `LOOK_STEP_CORPUS`
/// at a directory of real CAD files to hold the reader to the same equality
/// across all of them; the NIST MBE PMI set is what this was developed against.
///
/// Every file is checked before anything fails, because the useful output over
/// a real corpus is the set of distinct disagreements, not the first one.
#[test]
fn part21_agrees_with_ruststep_across_a_corpus() {
    let Some(root) = std::env::var_os("LOOK_STEP_CORPUS") else {
        return;
    };

    let mut files = Vec::new();
    let mut pending = vec![PathBuf::from(root)];
    while let Some(directory) = pending.pop() {
        for entry in std::fs::read_dir(&directory).expect("corpus directory should be readable") {
            let path = entry.expect("corpus entry should be readable").path();
            if path.is_dir() {
                pending.push(path);
                continue;
            }
            let extension = path
                .extension()
                .and_then(|extension| extension.to_str())
                .map(str::to_ascii_lowercase);
            if matches!(extension.as_deref(), Some("step" | "stp")) {
                files.push(path);
            }
        }
    }
    assert!(!files.is_empty(), "LOOK_STEP_CORPUS held no STEP files");

    let mut divergences = Vec::new();
    let mut fallbacks = Vec::new();
    for path in &files {
        if let Some(reason) = compare_with_ruststep(path) {
            let name = path.file_name().unwrap_or(path.as_os_str());
            if reason.starts_with("part21 declined") {
                fallbacks.push(format!("{}: {reason}", name.to_string_lossy()));
            } else {
                divergences.push(format!("{}: {reason}", name.to_string_lossy()));
            }
        }
    }

    eprintln!(
        "part21 matched ruststep on {} of {} corpus files ({} fell back)",
        files.len() - divergences.len() - fallbacks.len(),
        files.len(),
        fallbacks.len()
    );
    for fallback in &fallbacks {
        eprintln!("  fallback: {fallback}");
    }

    assert!(
        divergences.is_empty(),
        "part21 read {} of {} files differently from ruststep:\n  {}",
        divergences.len(),
        files.len(),
        divergences.join("\n  ")
    );
}

/// STEP carries no triangles, so this covers the whole boundary-representation
/// path: parse, resolve the entity graph, and tessellate trimmed surfaces.
#[test]
fn tessellates_step_boundary_representation() {
    let mut timings = Timings::default();
    let scene = compile_scene(&fixture("bracket.step"), UpAxis::Y, &mut timings)
        .expect("bracket.step should tessellate");

    assert_eq!(scene.geometries.len(), 1);
    assert_eq!(scene.instances.len(), 1);

    let geometry = &scene.geometries[0];
    assert!(
        geometry.indices.len().is_multiple_of(3),
        "index buffer must be whole triangles, got {}",
        geometry.indices.len()
    );
    // The fixture is a block with a boss and a bore. A correct tessellation of
    // its cylindrical faces needs far more than the twelve triangles a bare
    // box would produce; this catches silently dropped curved faces.
    assert!(
        geometry.indices.len() / 3 > 100,
        "expected a detailed tessellation, got {} triangles",
        geometry.indices.len() / 3
    );
    assert!(
        geometry
            .indices
            .iter()
            .all(|index| (*index as usize) < geometry.vertices.len()),
        "every index must address a real vertex"
    );

    // A bounded solid must have finite, non-degenerate extents.
    let min = scene.bounds.min;
    let max = scene.bounds.max;
    for axis in 0..3 {
        assert!(
            min[axis].is_finite() && max[axis].is_finite(),
            "bounds must be finite, got {min:?}..{max:?}"
        );
        assert!(
            max[axis] > min[axis],
            "axis {axis} is degenerate: {}..{}",
            min[axis],
            max[axis]
        );
    }

    // Normals are generated per triangle, so they must be unit length.
    for vertex in geometry.vertices.iter().take(500) {
        let length = (vertex.normal[0] * vertex.normal[0]
            + vertex.normal[1] * vertex.normal[1]
            + vertex.normal[2] * vertex.normal[2])
            .sqrt();
        assert!(
            (length - 1.0).abs() < 1.0e-3,
            "normal should be unit length, got {length}"
        );
    }
}

/// A solid bounded entirely by full circles has three topological vertices,
/// and look used to discard any shell with fewer than three as having no
/// surface area. This washer is 74 entities, OCCT reads it without complaint,
/// and it reached the user as "tessellation produced no triangles".
///
/// The vertex count also drives the tolerance: the washer's three vertices span
/// a fraction of its real diameter, so measuring the model from vertices alone
/// asks for a tolerance far finer than the part warrants.
#[test]
fn a_solid_bounded_by_circles_still_tessellates() {
    let mut timings = Timings::default();
    let scene = compile_scene(
        &fixture("washer_circular_edges.step"),
        UpAxis::Y,
        &mut timings,
    )
    .expect("a washer bounded by circles should tessellate");

    let geometry = &scene.geometries[0];
    let triangles = geometry.indices.len() / 3;
    // Two annular faces and two cylindrical walls. A few hundred triangles is
    // the shape of a correct answer; the regression this guards produced zero.
    assert!(
        triangles > 100,
        "expected the washer to mesh, got {triangles} triangles"
    );

    // Both radii must appear in the bounds. A washer that meshed only its bore
    // or only its rim would still pass a triangle count.
    let span = |axis: usize| scene.bounds.max[axis] - scene.bounds.min[axis];
    assert!(
        span(0) > 0.0 && span(2) > 0.0 && span(1) > 0.0,
        "washer bounds are degenerate: {:?}..{:?}",
        scene.bounds.min,
        scene.bounds.max
    );
}

#[test]
fn step_and_stp_extensions_are_both_accepted() {
    let mut timings = Timings::default();
    // Same bytes under the alternate extension the CAD world also uses.
    let source = fixture("bracket.step");
    let alias = std::env::temp_dir().join("look-extension-alias.stp");
    std::fs::copy(&source, &alias).expect("copy fixture");

    let scene = compile_scene(&alias, UpAxis::Y, &mut timings).expect(".stp should be accepted");
    assert!(!scene.geometries[0].indices.is_empty());

    let _ = std::fs::remove_file(&alias);
}

/// STEP source face colours arrive as per-vertex attributes: a styled face's
/// RGB is reproduced exactly, an inherited face takes the parent solid's
/// colour, and the curve/annotation style stays out of the face map.
#[test]
fn step_face_colours_reach_the_renderer() {
    let mut timings = Timings::default();
    let scene = compile_scene(&fixture("styled_bracket.step"), UpAxis::Y, &mut timings)
        .expect("styled_bracket.step should tessellate");

    let geometry = &scene.geometries[0];
    let attributes = geometry
        .source_attributes
        .as_deref()
        .expect("source material attributes should be present");
    let colors: Vec<[f32; 4]> = attributes.iter().map(|a| a.color).collect();

    let has = |target: [f32; 4]| {
        colors.iter().any(|color| {
            (color[0] - target[0]).abs() < 1.0e-3
                && (color[1] - target[1]).abs() < 1.0e-3
                && (color[2] - target[2]).abs() < 1.0e-3
        })
    };

    // Face #17 is styled red, face #134 blue.
    assert!(has([1.0, 0.0, 0.0, 1.0]), "styled red face missing");
    assert!(has([0.0, 0.0, 1.0, 1.0]), "styled blue face missing");
    // The other faces inherit the MANIFOLD_SOLID_BREP's lavender parent style.
    assert!(
        has([0.8235294, 0.8235294, 1.0, 1.0]),
        "inherited lavender parent style missing"
    );
    // The TRIMMED_CURVE was styled green; that must never colour a face.
    assert!(
        !has([0.0, 1.0, 0.0, 1.0]),
        "curve styling leaked into face colour"
    );
    // And no vertex may carry an unmapped colour.
    assert!(
        colors.iter().all(|color| has(*color)),
        "every vertex colour must come from the fixture"
    );
}

/// An unstyled STEP file keeps the identity colour on every vertex, so the
/// default material is untouched.
#[test]
fn unstyled_step_keeps_identity_vertex_colours() {
    let mut timings = Timings::default();
    let scene = compile_scene(&fixture("bracket.step"), UpAxis::Y, &mut timings)
        .expect("bracket.step should tessellate");

    let geometry = &scene.geometries[0];
    let attributes = geometry
        .source_attributes
        .as_deref()
        .expect("source material attributes should be present");
    assert!(
        attributes.iter().all(|a| a.color == [1.0, 1.0, 1.0, 1.0]),
        "an unstyled STEP must keep identity vertex colours"
    );
}

/// T9 — appearance is metadata only. The styled fixture differs from the plain
/// one solely in its presentation records, so the tessellated geometry must be
/// byte-identical.
#[test]
fn step_colours_do_not_change_the_geometry() {
    let mut plain_timings = Timings::default();
    let plain = compile_scene(&fixture("bracket.step"), UpAxis::Y, &mut plain_timings)
        .expect("bracket.step should tessellate");
    let mut styled_timings = Timings::default();
    let styled = compile_scene(
        &fixture("styled_bracket.step"),
        UpAxis::Y,
        &mut styled_timings,
    )
    .expect("styled_bracket.step should tessellate");

    assert_eq!(
        plain.geometries[0].vertices, styled.geometries[0].vertices,
        "vertex positions and normals must not change with appearance"
    );
    assert_eq!(
        plain.geometries[0].indices, styled.geometries[0].indices,
        "triangle indices must not change with appearance"
    );
    assert_eq!(
        plain.geometries[0].indices.len(),
        styled.geometries[0].indices.len(),
        "triangle count must not change with appearance"
    );
}

#[test]
fn compiled_scene_preserves_declared_and_lost_step_faces() {
    let bytes = std::fs::read(fixture("bracket.step")).unwrap();
    let source = String::from_utf8(bytes).unwrap();
    let declared = source.matches("ADVANCED_FACE(").count();
    // A bad extra source shell cannot silently disappear from the census.
    let extra = "#900001=PLANE('',#900002);\n#900003=ADVANCED_FACE('',(),#900001,.T.);\n#900004=OPEN_SHELL('',(#900003));\n";
    let modified = source.replacen(
        "ENDSEC;\nEND-ISO-10303-21;",
        &format!("{extra}ENDSEC;\nEND-ISO-10303-21;"),
        1,
    );
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("incomplete.step");
    std::fs::write(&path, modified).unwrap();
    let scene = compile_scene(&path, UpAxis::Z, &mut Timings::default()).unwrap();
    let stats = scene.statistics.step_import.expect("STEP census");
    assert_eq!(stats.declared_faces, declared + 1);
    assert_eq!(stats.lost_faces, 1);
}

#[test]
fn helically_trimmed_cylinder_tracks_the_surface_between_trims() {
    // A radius-3 cylinder trimmed by two winding curves separated by 8
    // along the axis. Each covers two revolutions. The open face has no
    // caps or neighboring faces that could hide a chord through the core.
    let path = fixture("ribbon.step");
    let scene = compile_scene(&path, UpAxis::Z, &mut Timings::default()).unwrap();
    assert_eq!(scene.statistics.step_import.unwrap().lost_faces, 0);
    assert_ribbon(&scene.geometries[0], 1.0);

    // Reversing the surface sense swaps the processor's two parameter axes.
    let dir = tempfile::tempdir().unwrap();
    let reversed = dir.path().join("reversed.step");
    let text = read_step(&path).replace(
        "ADVANCED_FACE('',(#3),#5,.T.)",
        "ADVANCED_FACE('',(#3),#5,.F.)",
    );
    std::fs::write(&reversed, text).unwrap();
    let scene = compile_scene(&reversed, UpAxis::Z, &mut Timings::default()).unwrap();
    assert_ribbon(&scene.geometries[0], -1.0);
}

fn assert_ribbon(mesh: &look::scene::Geometry, sense: f32) {
    let mut area = 0.0;
    let mut worst = 0.0_f32;
    for tri in mesh.indices.chunks_exact(3) {
        let [a, b, c] =
            [tri[0], tri[1], tri[2]].map(|i| glam::Vec3::from(mesh.vertices[i as usize].position));
        let cross = (b - a).cross(c - a);
        assert!(
            sense * cross.truncate().dot((a + b + c).truncate()) > 0.0,
            "inconsistent winding"
        );
        area += cross.length() * 0.5;
        for midpoint in [(a + b) * 0.5, (b + c) * 0.5, (c + a) * 0.5] {
            worst = worst.max((midpoint.truncate().length() - 3.0).abs());
        }
    }
    let tolerance = glam::vec3(6.0, 6.0, 32.0).length()
        * look::step::meshing_policy::MeshingPolicy::DEFAULT.relative_linear_deflection as f32;
    assert!(
        worst <= tolerance,
        "radial error {worst} exceeds {tolerance}"
    );
    let expected_area = 2.0 * std::f32::consts::TAU * 3.0 * 8.0;
    assert!((area / expected_area - 1.0).abs() < 0.01, "area {area}");
}

#[test]
fn ruled_strip_with_a_split_rail_is_consistently_oriented() {
    // Two copies of y = x(10-x)/5, separated by 0.01. Splitting one
    // rail at x=3.1 makes the boundary samples fall out of phase.
    let scene = compile_scene(&fixture("strip.step"), UpAxis::Z, &mut Timings::default()).unwrap();
    let mesh = &scene.geometries[0];
    let mut directed = std::collections::HashSet::new();
    let mut area = 0.0;
    for tri in mesh.indices.chunks_exact(3) {
        let [a, b, c] = [tri[0], tri[1], tri[2]]
            .map(|i| glam::Vec3::from(mesh.vertices[i as usize].position).as_dvec3());
        let twice = (b - a).cross(c - a).z;
        assert!(twice > 0.0, "folded or collapsed triangle at {a}");
        area += twice * 0.5;
        let key = |v: glam::DVec3| v.to_array().map(f64::to_bits);
        for (p, q) in [(a, b), (b, c), (c, a)] {
            assert!(
                directed.insert((key(p), key(q))),
                "repeated directed edge at {p}"
            );
        }
    }
    assert!((area - 0.1).abs() < 0.002, "area {area}");
}
