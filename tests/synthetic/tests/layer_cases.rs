//! Milestone 22, stage 5: the exit criterion's cases through the pipeline:
//! an L-shaped duct (a concave and a convex wall corner), two chambers
//! joined by a channel 0.05 wide (a narrow gap), and a U (a channel turning
//! back). Each extruded polygon's sides are the group `wall`, with layers,
//! its ends the group `end`, without. For each: every wall face has the
//! layers it asks for or a record says why; every prism is valid by exact
//! orientation of its corners; no two layer tops cross (all pairs, exact);
//! and every layer point is in the volume (its winding number at least a
//! half: on the walls beside, or inside).
//!
//! Milestone 23, stage 5: each joined mesh as the mesh files hold it
//! (`join::cells`, `volume::assemble`): its OBJ groups as side sets of
//! their areas exactly, every boundary side in one, the layer top an
//! interior side set; Exodus written; `mesher-fvm` solving a manufactured
//! problem on it. With `SUITE_FOAM_DIR=<dir>` each case's OpenFOAM case,
//! Fluent file and `.meshb` go there, for `tests/foam/check.sh` (CI runs
//! `checkMesh` on them).
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::{BTreeMap, BTreeSet};

use mesher_core::Kernel;
use mesher_core::diagnose::{Tolerances, check_part_pairs, diagnose, select_parts};
use mesher_core::join::{PartJoin, part_join};
use mesher_core::layers::face_controls;
use mesher_core::mesh::VolumeMesh;
use mesher_core::mesh::{Cell, cell_volume};
use mesher_core::model::SurfaceModel;
use mesher_core::repair::repair;
use mesher_core::report::LayersSummary;
use mesher_core::volume::{MeshedPart, assemble, with_layer_tops};
use mesher_core::{DefectCode, JobConfig, LayerControl, RecordLog};
use mesher_geom::intersect::faces_intersect;
use mesher_geom::polygon::triangulate_polygon;
use mesher_geom::predicates::orient3d;
use mesher_geom::vec3::{add, cross, dot};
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
        element_size: 0.06,
        ..JobConfig::default()
    }
}

/// Mesh the layers of `scene` and check the exit criterion on them.
fn check(name: &str, scene: &Scene, config: &JobConfig) -> LayersSummary {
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
    // The layers grow from the surface remeshed at the element size and
    // are joined to the tet core, as the pipeline does it (Milestone 23).
    let mut log = RecordLog::new();
    let pj = part_join(&model, &parts[0], config, &mut log).unwrap();
    let r = &pj.surface;
    let m = &pj.layers;
    let (s, l, core) = (&m.summary, &m.layers, &m.core);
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
    // The model faces the height reductions list, around their columns.
    let height_causes = [
        "corner",
        "facing_layers",
        "gap",
        "converging",
        "border",
        "neighbour",
    ];
    let height_faces: BTreeSet<u32> = layer_records()
        .filter(|x| {
            x.code == DefectCode::BlLayersReduced
                && x.measured
                    .get("cause")
                    .and_then(|c| c.as_str())
                    .is_some_and(|c| height_causes.contains(&c))
        })
        .flat_map(|x| x.location.faces.iter().copied())
        .collect();

    // Every wall face with fewer layers than asked is listed by a record of
    // why: `fewer_layers` where its columns allow fewer, a `BL_COLLISION` of
    // its stop's cause where it stopped below them.
    let controls = face_controls(&model, r, config);
    let asked_of = |f: usize| controls[f].map_or(0, |c| config.layers[c].layers);
    for (f, c) in controls.iter().enumerate() {
        if c.is_none() {
            assert_eq!(core.built[f], 0);
            continue;
        }
        // Lowered so that the core's surface closes: listed by a record of
        // why.
        if core.built[f] < l.face_built[f] {
            let lowered = core.lowered.iter().find(|x| x.0 as usize == f).unwrap();
            assert!(
                of(DefectCode::BlLayersReduced, lowered.3.as_str())
                    .iter()
                    .any(|x| x.location.faces.contains(&face_origin(f))),
                "face {f} lowered, unlisted"
            );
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
    // A column located by a height reduction: its model vertex listed, or
    // the model face of a wall face around it.
    let located_column = |v: u32| {
        r.vertex_origin
            .get(v as usize)
            .copied()
            .flatten()
            .is_some_and(|o| listed_vertices.contains(&o))
            || faces_at[&v]
                .iter()
                .any(|&f| height_faces.contains(&face_origin(f)))
    };
    let (mut full, mut located) = (0, 0);
    for (&v, around) in &faces_at {
        let asked = around.iter().map(|&f| asked_of(f)).max().unwrap();
        let short: Vec<usize> = around
            .iter()
            .copied()
            .filter(|&f| core.built[f] < asked_of(f))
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
                located_column(v),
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
            located_column(v) || !short.is_empty(),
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

    // The core's surface: closed, crossing nothing, and with the cells
    // under it keeping the volume.
    let q = &core.points;
    let mut directed: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for t in &core.triangles {
        for k in 0..3 {
            *directed.entry((t[k], t[(k + 1) % 3])).or_default() += 1;
        }
    }
    for (&(a, b), &n) in &directed {
        assert!(
            n == 1 && directed.get(&(b, a)) == Some(&1),
            "core edge {a}-{b}"
        );
    }
    let qat = |t: [u32; 3]| t.map(|v| q[v as usize]);
    for i in 0..core.triangles.len() {
        for j in i + 1..core.triangles.len() {
            let (a, b) = (core.triangles[i], core.triangles[j]);
            assert!(
                !faces_intersect(a, qat(a), b, qat(b)),
                "core triangles {i} and {j} cross"
            );
        }
    }
    let enclosed = |p: &[[f64; 3]], t: &[[u32; 3]]| -> f64 {
        t.iter()
            .map(|f| {
                let [a, b, c] = f.map(|v| p[v as usize]);
                dot(a, cross(b, c)) / 6.0
            })
            .sum()
    };
    let cells: f64 = core
        .wedges
        .iter()
        .map(|&w| Cell::Wedge(w))
        .chain(core.pyramids.iter().map(|&y| Cell::Pyramid(y)))
        .chain(core.tets.iter().map(|&t| Cell::Tet(t)))
        .map(|c| {
            assert_eq!(c.is_valid(q), Some(true), "{c:?}");
            cell_volume(q, &c).unwrap()
        })
        .sum();
    let whole = enclosed(&r.points, &r.faces);
    let left = enclosed(q, &core.triangles);
    assert!(
        (left + cells - whole).abs() < 1e-12 * whole,
        "core {left} and cells {cells} against {whole}"
    );
    eprintln!(
        "core: {} triangles, {} pyramids, {} faces lowered",
        core.triangles.len(),
        core.pyramids.len(),
        core.lowered.len()
    );

    // The join: one valid, conformal mesh of the part's solid. Every cell
    // valid (exact), every face on at most two cells, the cells' volume the
    // surface's, and the boundary the surface (its area: a face matched on
    // one side only would be boundary twice over).
    let joined = pj.joined.as_ref().expect("the layers join the core");
    assert!(s.joined && s.core_tets > 0, "{s:?}");
    // The gate (stage 4): every cell valid as a solver computes it, its
    // quality measured, the layer top between the layers and the core.
    let q = s.quality.as_ref().expect("the joined mesh's quality");
    assert!(q.top_faces > 0 && q.top_mean_volume_ratio >= 1.0, "{q:?}");
    assert!(
        log.records()
            .iter()
            .all(|r| r.code != DefectCode::BlInvertedPrism),
        "{:?}",
        log.records()
    );
    let mesh = VolumeMesh {
        points: joined.points.clone(),
        blocks: vec![joined.block("part")],
        side_sets: Vec::new(),
    };
    assert!(mesh.validate(5).is_empty(), "{:?}", mesh.validate(5));
    let faces = mesh.faces().expect("every face on at most two cells");
    let area = |p: &[[f64; 3]], f: &[u32]| {
        let mut a = [0.0; 3];
        for i in 0..f.len() {
            let (x, y) = (p[f[i] as usize], p[f[(i + 1) % f.len()] as usize]);
            a = add(a, cross(x, y));
        }
        0.5 * dot(a, a).sqrt()
    };
    let boundary: f64 = (faces.internal()..faces.faces.len())
        .map(|k| area(&mesh.points, faces.faces.get(k)))
        .sum();
    let surface: f64 = r.faces.iter().map(|f| area(&r.points, f)).sum();
    assert!(
        (boundary - surface).abs() < 1e-9 * surface,
        "boundary {boundary} against the surface's {surface}"
    );
    let cells: f64 = mesh
        .elements()
        .map(|c| cell_volume(&mesh.points, &c).unwrap())
        .sum();
    assert!(
        (cells - whole).abs() < 1e-9 * whole,
        "the joined cells hold {cells}, the surface {whole}"
    );
    eprintln!(
        "joined: {} prisms, {} pyramids, {} tets in the layers, {} in the core; {} Steiner points carried down",
        joined.wedges.len(),
        joined.pyramids.len(),
        joined.layer_tets,
        joined.tets.len() - joined.layer_tets,
        joined.steiner_points
    );
    through_the_files(name, &model, &pj, q.top_faces);
    s.clone()
}

/// The vector area's length of polygon `f`.
fn polygon_area(p: &[[f64; 3]], f: &[u32]) -> f64 {
    let mut a = [0.0; 3];
    for i in 0..f.len() {
        let (x, y) = (p[f[i] as usize], p[f[(i + 1) % f.len()] as usize]);
        a = add(a, cross(x, y));
    }
    0.5 * dot(a, a).sqrt()
}

/// Stage 5: the joined mesh as the files hold it.
fn through_the_files(name: &str, model: &SurfaceModel, pj: &PartJoin, top_faces: u64) {
    let r = &pj.surface;
    let cells = mesher_core::join::cells(model, pj)
        .expect("every boundary side labelled")
        .expect("joined");
    let part = MeshedPart {
        part: 0,
        name: r.name.clone(),
        kernel: Kernel::Delaunay,
        points: Vec::new(),
        tets: Vec::new(),
        face_groups: Vec::new(),
        layers: Some(cells),
    };
    let mesh = assemble(std::slice::from_ref(&part));
    assert_eq!(mesh.blocks.len(), 1);
    assert!(!mesh.blocks[0].wedges.is_empty());
    // Each group's area on the surface the layers grew from.
    let mut want: BTreeMap<String, f64> = BTreeMap::new();
    for (f, t) in r.faces.iter().enumerate() {
        let g = r.face_origin[f]
            .and_then(|t| model.polygon_of(t))
            .and_then(|p| p.group)
            .map(|g| model.groups[g as usize].clone())
            .expect("every face in a group");
        *want.entry(g).or_default() += polygon_area(&r.points, t);
    }
    let boundary: BTreeSet<(u32, u8)> = mesh.boundary_sides(0).into_iter().collect();
    let side_area = |&(e, s): &(u32, u8)| {
        let face = mesh.element(e).unwrap().side(s).unwrap();
        polygon_area(&mesh.points, face.nodes())
    };
    let mut listed: BTreeMap<(u32, u8), usize> = BTreeMap::new();
    for set in &mesh.side_sets {
        if set.name == format!("{}_boundary", r.name) {
            assert_eq!(set.sides.len(), boundary.len());
            continue;
        }
        let area: f64 = set.sides.iter().map(side_area).sum();
        let w = want[&set.name];
        assert!(
            (area - w).abs() < 1e-9 * w,
            "{name}: side set {} holds {area}, the group {w}",
            set.name
        );
        for &side in &set.sides {
            assert!(
                boundary.contains(&side),
                "{name}: {side:?} not on the boundary"
            );
            *listed.entry(side).or_default() += 1;
        }
    }
    assert_eq!(
        mesh.side_sets.len(),
        want.len() + 1,
        "{name}: a side set per group"
    );
    assert!(
        boundary.iter().all(|s| listed.get(s) == Some(&1)),
        "{name}: every boundary side in one group"
    );
    // The prisms' bottoms on the walls: side 4 of each wedge at the wall
    // is in `wall`.
    let wall: BTreeSet<(u32, u8)> = mesh
        .side_sets
        .iter()
        .find(|s| s.name == "wall")
        .map(|s| s.sides.iter().copied().collect())
        .unwrap();
    let wedge_sides = wall
        .iter()
        .filter(|&&(e, s)| matches!(mesh.element(e), Some(Cell::Wedge(_))) && s == 4)
        .count();
    assert!(wedge_sides > 0, "{name}: no prism bottom on the walls");

    // The layer top, as Exodus holds it: interior sides, as many as the
    // gate counted.
    let exodus = with_layer_tops(std::slice::from_ref(&part), mesh.clone());
    let top = exodus
        .side_sets
        .iter()
        .find(|s| s.name == format!("{}_layer_top", r.name))
        .expect("the layer top");
    assert_eq!(top.sides.len() as u64, top_faces, "{name}");
    assert!(top.sides.iter().all(|s| !boundary.contains(s)));
    let dir = std::path::Path::new(env!("CARGO_TARGET_TMPDIR")).join("layer_cases");
    std::fs::create_dir_all(&dir).unwrap();
    let mut log = RecordLog::new();
    mesher_io::exodus::write_exodus(
        &dir.join(format!("{name}.exo")),
        &exodus,
        &mesher_io::exodus::ExodusOptions::default(),
        &mut log,
    )
    .expect("Exodus written");

    // The face view, its patches the groups.
    let faces = mesh.faces().expect("faces");
    let mut patches: Vec<&str> = faces.patches.iter().map(|p| p.name.as_str()).collect();
    patches.sort_unstable();
    let mut groups: Vec<&str> = want.keys().map(String::as_str).collect();
    groups.sort_unstable();
    assert_eq!(patches, groups, "{name}");

    // A manufactured problem: the corrected scheme on the mixed cells.
    let nodes: Vec<&[u32]> = faces.faces.iter().collect();
    let poly = mesher_fvm::Polyhedra {
        points: &mesh.points,
        faces: &nodes,
        owner: &faces.owner,
        neighbour: &faces.neighbour,
        cells: faces.cells,
    };
    let exact = |p: [f64; 3]| libm::sin(p[0]) * libm::cos(0.7 * p[1]) + 0.5 * p[2];
    let source = |p: [f64; 3]| 1.49 * libm::sin(p[0]) * libm::cos(0.7 * p[1]);
    let solved = mesher_fvm::solve_polyhedra(&poly, &exact, &source, mesher_fvm::Scheme::Corrected)
        .expect("solved");
    eprintln!(
        "{name}: mesher-fvm on {} cells, L2 error {:.2e}, max {:.2e}, correction converged {}",
        solved.cells, solved.l2_error, solved.max_error, solved.converged
    );
    // The correction may stop short of its tolerance (60 passes) and keep
    // its best pass; the error is what matters (u is of order 1).
    assert!(solved.max_error < 0.01, "{name}: {solved:?}");

    // For checkMesh (CI) and the Fluent and meshio round trips.
    if let Some(root) = std::env::var_os("SUITE_FOAM_DIR").filter(|d| !d.is_empty()) {
        let case = std::path::Path::new(&root).join(format!("layers_{name}"));
        for (file, text) in mesher_io::foam::foam_files(&mesh, &mut log).expect("faces") {
            let path = case.join(file);
            std::fs::create_dir_all(path.parent().unwrap()).unwrap();
            std::fs::write(&path, text).unwrap();
        }
        let fluent = mesher_io::fluent::fluent_text(&mesh, &mut log).expect("faces");
        std::fs::write(case.join("mesh_fluent.msh"), fluent).unwrap();
        let m = mesher_io::meshb::meshb(&mesh).expect("faces");
        std::fs::write(case.join("mesh.meshb"), m.bytes).unwrap();
        std::fs::write(case.join("mesh_refs.txt"), m.refs).unwrap();
    }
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
    let (scene, _) = extruded("duct", &l);
    let s = check("duct", &scene, &walls(5, 0.02));
    eprintln!("L duct: {s:?}");
}

#[test]
fn a_narrow_channel() {
    // Two unit chambers joined by a channel 1 long and 0.05 wide: its walls
    // face each other, so each side takes at most a quarter of the gap.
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
    let (scene, _) = extruded("channel", &poly);
    let s = check("channel", &scene, &walls(5, 0.005));
    assert!(s.reduced_columns > 0, "{s:?}");
    // A quarter of 0.05 at most in the channel, of 0.0372 asked.
    assert!(s.smallest_height_ratio <= 0.0125 / 0.037_2 + 1e-9, "{s:?}");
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
    let (scene, _) = extruded("u", &u);
    let s = check("u", &scene, &walls(5, 0.02));
    eprintln!("U: {s:?}");
}
