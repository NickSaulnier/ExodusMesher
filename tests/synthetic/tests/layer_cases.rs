//! Milestone 22, stage 5: the exit criterion's cases through the pipeline:
//! an L-shaped duct (a concave and a convex wall corner), two chambers
//! joined by a channel 0.05 wide (a narrow gap), and a U (a channel turning
//! back). Each extruded polygon's sides are the group `wall`, with layers,
//! its ends the group `end`, without. For each: every wall face has the
//! layers it asks for or a record says why; every prism is valid by exact
//! orientation of its corners; no two layer tops cross (all pairs, exact);
//! and every layer point is in the volume (its winding number at least a
//! half: on the walls beside, or inside).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::{BTreeMap, BTreeSet};

use mesher_core::diagnose::{Tolerances, check_part_pairs, diagnose, select_parts};
use mesher_core::layers::{face_controls, part_layer_mesh};
use mesher_core::repair::repair;
use mesher_core::report::LayersSummary;
use mesher_core::{DefectCode, JobConfig, LayerControl, RecordLog};
use mesher_geom::intersect::faces_intersect;
use mesher_geom::polygon::triangulate_polygon;
use mesher_geom::predicates::orient3d;
use mesher_geom::winding::winding_number_brute;
use mesher_geom::{Sign, TriangleSoup};
use mesher_io::parse_obj;
use mesher_synthetic::{Scene, Solid};

/// The side walls' rows between the end caps, so that columns between the
/// caps are not on them.
const ROWS: u32 = 4;

/// The longest polygon edge after refinement, so that facing walls have
/// columns across from each other.
const SPACING: f64 = 0.25;

/// `polygon` with each edge split into pieces no longer than `SPACING`.
fn refined(polygon: &[[f64; 2]]) -> Vec<[f64; 2]> {
    let n = polygon.len();
    let mut out = Vec::new();
    for i in 0..n {
        let (a, b) = (polygon[i], polygon[(i + 1) % n]);
        let len = ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2)).sqrt();
        let pieces = (len / SPACING).ceil().max(1.0) as usize;
        for k in 0..pieces {
            let t = k as f64 / pieces as f64;
            out.push([a[0] + t * (b[0] - a[0]), a[1] + t * (b[1] - a[1])]);
        }
    }
    out
}

/// A polygon (counter-clockwise, its edges refined) extruded from z = 0 to
/// 1 in `ROWS` rows, its caps triangulated by ear clipping; the sides
/// first, group `wall`, then the caps, group `end`. With the number of side
/// triangles.
fn extruded(name: &str, polygon: &[[f64; 2]]) -> (Scene, u64) {
    let polygon = refined(polygon);
    let n = polygon.len() as u32;
    let points = (0..=ROWS)
        .flat_map(|r| {
            let z = f64::from(r) / f64::from(ROWS);
            polygon.iter().map(move |&[x, y]| [x, y, z])
        })
        .collect();
    let at = |row: u32, i: u32| row * n + i;
    let mut tris = Vec::new();
    for row in 0..ROWS {
        for i in 0..n {
            let j = (i + 1) % n;
            tris.push([at(row, i), at(row, j), at(row + 1, j)]);
            tris.push([at(row, i), at(row + 1, j), at(row + 1, i)]);
        }
    }
    let sides = tris.len();
    let flat: Vec<[f64; 3]> = polygon.iter().map(|&[x, y]| [x, y, 0.0]).collect();
    for t in triangulate_polygon(&flat).triangles {
        let [a, b, c] = t.map(|v| v as u32);
        // Counter-clockwise in the plane, whatever order ear clipping gives.
        let (pa, pb, pc) = (
            polygon[a as usize],
            polygon[b as usize],
            polygon[c as usize],
        );
        let ccw = (pb[0] - pa[0]) * (pc[1] - pa[1]) - (pb[1] - pa[1]) * (pc[0] - pa[0]) > 0.0;
        let [a, b, c] = if ccw { [a, b, c] } else { [a, c, b] };
        tris.push([a, c, b]);
        tris.push([at(ROWS, a), at(ROWS, b), at(ROWS, c)]);
    }
    let groups = (0..tris.len())
        .map(|t| if t < sides { "wall" } else { "end" }.to_owned())
        .collect();
    (
        Scene::default().with_groups(Some(name), Solid { points, tris }, groups),
        sides as u64,
    )
}

fn walls(layers: u32, first: f64) -> JobConfig {
    JobConfig {
        layers: vec![LayerControl {
            part: None,
            group: Some("wall".to_owned()),
            layers,
            growth: 1.2,
            first_height: Some(first),
            y_plus: None,
            reynolds: None,
            reference_length: None,
        }],
        ..JobConfig::default()
    }
}

/// Mesh the layers of `scene` and check the exit criterion on them.
fn check(scene: &Scene, config: &JobConfig) -> LayersSummary {
    let obj = scene.to_obj();
    let mut log = RecordLog::new();
    let model = parse_obj(obj.as_bytes(), &mut log, &mut |_| {});
    let diagnosis = diagnose(&model, &Tolerances::default(), &mut log).unwrap();
    let selected = select_parts(&diagnosis, config, &mut log).unwrap();
    let mut overlay = diagnosis.overlay.clone();
    check_part_pairs(&model, &diagnosis, &selected, &mut log, &mut overlay).unwrap();
    let parts = repair(
        &model,
        &diagnosis,
        &selected,
        &Tolerances::default(),
        &mut log,
    )
    .unwrap();
    let r = &parts[0];
    let mut log = RecordLog::new();
    let (s, l) = part_layer_mesh(&model, r, config, &mut log).unwrap();
    let records = log.records();
    let of = |code: DefectCode, cause: &str| {
        records
            .iter()
            .filter(|x| {
                x.code == code && x.measured.get("cause").and_then(|c| c.as_str()) == Some(cause)
            })
            .collect::<Vec<_>>()
    };

    // The records' locations: the model faces and vertices they list (none
    // capped in these cases).
    let layer_records = || {
        records.iter().filter(|x| {
            matches!(
                x.code,
                DefectCode::BlLayersReduced | DefectCode::BlCollision
            )
        })
    };
    assert!(
        layer_records().all(|x| !x.measured.contains_key("faces_total")
            && !x.measured.contains_key("vertices_total")),
        "a location list was capped"
    );
    let listed_faces: BTreeSet<u32> = layer_records()
        .flat_map(|x| x.location.faces.iter().copied())
        .collect();
    let listed_vertices: BTreeSet<u32> = layer_records()
        .filter(|x| x.code == DefectCode::BlLayersReduced)
        .flat_map(|x| x.location.vertices.iter().copied())
        .collect();
    let face_origin = |f: usize| r.face_origin[f].unwrap();
    let vertex_origin = |v: u32| r.vertex_origin[v as usize].unwrap();

    // Every wall face with fewer layers than asked is listed by a record of
    // why: `fewer_layers` where its columns allow fewer, a `BL_COLLISION` of
    // its stop's cause where it stopped below them.
    let controls = face_controls(&model, r, config);
    let asked_of = |f: usize| controls[f].map_or(0, |c| config.layers[c].layers);
    for (f, c) in controls.iter().enumerate() {
        if c.is_none() {
            assert_eq!(l.face_built[f], 0);
            continue;
        }
        let asked = asked_of(f);
        if l.face_allowed[f] < asked {
            assert!(
                of(DefectCode::BlLayersReduced, "fewer_layers")
                    .iter()
                    .any(|x| x.location.faces.contains(&face_origin(f))),
                "face {f} has fewer layers, unlisted"
            );
        }
        if l.face_built[f] < l.face_allowed[f] {
            let stop = l.stops.iter().find(|s| s.0 as usize == f).unwrap();
            assert!(
                of(DefectCode::BlCollision, stop.2.as_str())
                    .iter()
                    .any(|x| x.location.faces.contains(&face_origin(f))),
                "face {f} stopped, unlisted"
            );
        }
    }

    // Every wall vertex has its full layers (every face around it all it
    // asks for, its column the full height) or a located record: its faces
    // listed, or, where its column is lower than asked, the vertex itself
    // listed by a `BL_LAYERS_REDUCED`. Columns traced up the prisms, each
    // corner's top above its bottom; heights measured from the points.
    let n0 = r.points.len() as u32;
    let mut column: Vec<Option<(u32, u32)>> = vec![None; l.points.len()];
    let mut order: Vec<usize> = (0..l.prisms.len()).collect();
    order.sort_by_key(|&i| l.prism_layer[i]);
    for &i in &order {
        let q = l.prisms[i];
        for j in 0..3 {
            let (bottom, top) = (q[j], q[j + 3]);
            let (v, k) = if bottom < n0 {
                (bottom, 0)
            } else {
                column[bottom as usize].unwrap()
            };
            assert_eq!(k + 1, l.prism_layer[i], "prism {i}'s corner {j}");
            let up = Some((v, k + 1));
            assert!(column[top as usize].is_none_or(|c| Some(c) == up));
            column[top as usize] = up;
        }
    }
    let mut reach: BTreeMap<u32, (u32, u32)> = BTreeMap::new();
    for (p, c) in column.iter().enumerate() {
        if let Some((v, k)) = *c {
            let e = reach.entry(v).or_insert((0, p as u32));
            if k > e.0 {
                *e = (k, p as u32);
            }
        }
    }
    let total = s.controls.last().unwrap().total_height;
    let mut faces_at: BTreeMap<u32, Vec<usize>> = BTreeMap::new();
    for (f, face) in r.faces.iter().enumerate() {
        if controls[f].is_some() {
            for &v in face {
                faces_at.entry(v).or_default().push(f);
            }
        }
    }
    let (mut full, mut located) = (0, 0);
    for (&v, around) in &faces_at {
        let asked = around.iter().map(|&f| asked_of(f)).max().unwrap();
        let short: Vec<usize> = around
            .iter()
            .copied()
            .filter(|&f| l.face_built[f] < asked_of(f))
            .collect();
        let (k, top) = reach.get(&v).copied().unwrap_or((0, v));
        let height = {
            let (a, b) = (r.points[v as usize], l.points[top as usize]);
            ((b[0] - a[0]).powi(2) + (b[1] - a[1]).powi(2) + (b[2] - a[2]).powi(2)).sqrt()
        };
        assert!(
            height <= total * (1.0 + 1e-9),
            "vertex {v} above its height"
        );
        let lower = k == asked && height < total * (1.0 - 1e-9);
        if short.is_empty() && k == asked && !lower {
            full += 1;
            continue;
        }
        if lower {
            assert!(
                listed_vertices.contains(&vertex_origin(v)),
                "vertex {v}'s column is lower ({height} of {total}), unlisted"
            );
        }
        for &f in &short {
            assert!(
                listed_faces.contains(&face_origin(f)),
                "vertex {v}'s face {f}"
            );
        }
        assert!(
            listed_vertices.contains(&vertex_origin(v)) || !short.is_empty(),
            "vertex {v} without its full layers, unlisted"
        );
        located += 1;
    }
    assert_eq!(full + located, s.vertices as usize);
    if s.reduced_columns > 0 {
        assert!(
            records.iter().any(|x| x.code == DefectCode::BlLayersReduced
                && x.measured["cause"] != "fewer_layers"
                && x.location.point.is_some()),
            "reduced columns without a located record"
        );
    }
    eprintln!("{full} wall vertices full, {located} located");

    // Every prism valid: its six corners, by exact orientation.
    let at = |i: u32| l.points[i as usize];
    for (i, q) in l.prisms.iter().enumerate() {
        let [a, b, c, x, y, z] = q.map(at);
        for top in [x, y, z] {
            assert_eq!(
                orient3d(a, b, c, top),
                Sign::Negative,
                "prism {i} at its base"
            );
        }
        for base in [a, b, c] {
            assert_eq!(
                orient3d(x, y, z, base),
                Sign::Positive,
                "prism {i} at its top"
            );
        }
    }

    // No two tops cross, other than along the columns they share.
    let tops: Vec<[u32; 3]> = l.prisms.iter().map(|q| [q[3], q[4], q[5]]).collect();
    for i in 0..tops.len() {
        for j in i + 1..tops.len() {
            let (u, v) = (tops[i], tops[j]);
            assert!(
                !faces_intersect(u, u.map(at), v, v.map(at)),
                "tops of prisms {i} and {j} cross"
            );
        }
    }

    // No top crosses the walls (all pairs, exact; tops share no vertex with
    // the surface), and none crosses an end cap: every layer point in
    // 0 <= z <= 1 exactly, so a top can only touch a cap, never cross it.
    for (f, face) in r.faces.iter().enumerate() {
        if controls[f].is_none() {
            continue;
        }
        let w = face.map(|v| r.points[v as usize]);
        for (i, &u) in tops.iter().enumerate() {
            assert!(
                !faces_intersect(u, u.map(at), *face, w),
                "top of prism {i} crosses wall face {f}"
            );
        }
    }
    for p in &l.points[r.points.len()..] {
        assert!(
            (0.0..=1.0).contains(&p[2]),
            "layer point {p:?} beyond a cap"
        );
    }

    // Every layer point inside the volume, but those of the border columns,
    // which slide along the end caps: exactly in their planes (z = 0 or 1),
    // where the winding number is not defined.
    let soup = TriangleSoup::new(&r.points, &r.faces).unwrap();
    let mut used: Vec<u32> = l.prisms.iter().flat_map(|q| q[3..].to_vec()).collect();
    used.sort_unstable();
    used.dedup();
    let mut inside = 0;
    for &v in &used {
        let p = at(v);
        if p[2] == 0.0 || p[2] == 1.0 {
            continue;
        }
        let w = winding_number_brute(&soup, p);
        assert!(
            (w - 1.0).abs() < 1e-6,
            "layer point {v} at {p:?} is not inside: winding {w}"
        );
        inside += 1;
    }
    assert!(inside > 0);
    assert!(!l.prisms.is_empty());
    s
}

#[test]
fn an_l_shaped_duct() {
    // The L: [0, 2]^2 less [1, 2]^2; its inner corner (1, 1) a sharp wall
    // edge, its outer corner (0, 0) concave to the flow.
    let l = [
        [0.0, 0.0],
        [2.0, 0.0],
        [2.0, 1.0],
        [1.0, 1.0],
        [1.0, 2.0],
        [0.0, 2.0],
    ];
    let (scene, sides) = extruded("duct", &l);
    let s = check(&scene, &walls(5, 0.02));
    assert_eq!(s.faces, sides);
    eprintln!("L duct: {s:?}");
}

#[test]
fn a_narrow_channel() {
    // Two unit chambers joined by a channel 1 long and 0.05 wide: its walls
    // face each other, so each side takes at most 0.4 of the gap.
    let poly = [
        [0.0, 0.0],
        [1.0, 0.0],
        [1.0, 0.475],
        [2.0, 0.475],
        [2.0, 0.0],
        [3.0, 0.0],
        [3.0, 1.0],
        [2.0, 1.0],
        [2.0, 0.525],
        [1.0, 0.525],
        [1.0, 1.0],
        [0.0, 1.0],
    ];
    let (scene, sides) = extruded("channel", &poly);
    let s = check(&scene, &walls(5, 0.005));
    assert_eq!(s.faces, sides);
    assert!(s.reduced_columns > 0, "{s:?}");
    // 0.4 of 0.05 at most in the channel, of 0.0372 asked.
    assert!(s.smallest_height_ratio <= 0.02 / 0.037_2 + 1e-9, "{s:?}");
    eprintln!("channel: {s:?}");
}

#[test]
fn a_u_turn() {
    // A U: [0, 3] x [0, 2] less the slot [1, 2] x [1, 2].
    let u = [
        [0.0, 0.0],
        [3.0, 0.0],
        [3.0, 2.0],
        [2.0, 2.0],
        [2.0, 1.0],
        [1.0, 1.0],
        [1.0, 2.0],
        [0.0, 2.0],
    ];
    let (scene, sides) = extruded("u", &u);
    let s = check(&scene, &walls(5, 0.02));
    assert_eq!(s.faces, sides);
    eprintln!("U: {s:?}");
}
