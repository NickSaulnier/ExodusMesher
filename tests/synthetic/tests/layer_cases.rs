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

    // Every wall face has its layers, or a record says why.
    let controls = face_controls(&model, r, config);
    for (f, c) in controls.iter().enumerate() {
        let Some(c) = *c else {
            assert_eq!(l.face_built[f], 0);
            continue;
        };
        let asked = config.layers[c].layers;
        if l.face_built[f] == asked {
            continue;
        }
        if l.face_allowed[f] < asked {
            assert!(
                !of(DefectCode::BlLayersReduced, "fewer_layers").is_empty(),
                "face {f}"
            );
        }
        if l.face_built[f] < l.face_allowed[f] {
            let stop = l.stops.iter().find(|s| s.0 as usize == f).unwrap();
            assert!(
                !of(DefectCode::BlCollision, stop.2.as_str()).is_empty(),
                "face {f}"
            );
        }
    }
    if s.reduced_columns > 0 {
        assert!(
            records.iter().any(|x| x.code == DefectCode::BlLayersReduced
                && x.measured["cause"] != "fewer_layers"
                && x.location.point.is_some()),
            "reduced columns without a located record"
        );
    }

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
