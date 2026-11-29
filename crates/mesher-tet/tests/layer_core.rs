//! Milestone 23, stage 2: the core's surface over the boundary layers,
//! checked independently of its construction: closed (every edge in two
//! triangles of opposite direction), crossing nothing (every pair of
//! triangles, exact), every wedge and pyramid valid (every corner, exact),
//! and the volume kept: the core's (by its surface) and the cells' add up
//! to the input's.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;

use mesher_geom::Point3;
use mesher_geom::Sign;
use mesher_geom::intersect::faces_intersect;
use mesher_geom::predicates::orient3d;
use mesher_geom::vec3::{add, cross, dot, scale, sub};
use mesher_tet::layer_core::{CoreFace, CoreSurface, Lowering, core_surface};
use mesher_tet::layers::{
    ColumnSpec, DirectionParams, HeightParams, Heights, Layers, Reduction, build_layers,
    column_heights, marching_directions,
};

/// A floor of `n` x `n` squares over the unit square in a box of `height`,
/// oriented out of it; the first `2 n^2` triangles are the floor.
fn floor_box(n: usize, height: f64) -> (Vec<Point3>, Vec<[u32; 3]>, usize) {
    let id = |i: usize, j: usize| (i * (n + 1) + j) as u32;
    let mut p: Vec<Point3> = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            p.push([i as f64 / n as f64, j as f64 / n as f64, 0.0]);
        }
    }
    let mut t = Vec::new();
    for i in 0..n {
        for j in 0..n {
            t.push([id(i, j), id(i, j + 1), id(i + 1, j + 1)]);
            t.push([id(i, j), id(i + 1, j + 1), id(i + 1, j)]);
        }
    }
    let floor = t.len();
    let lid: Vec<u32> = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
        .iter()
        .map(|&[x, y]| {
            p.push([x, y, height]);
            (p.len() - 1) as u32
        })
        .collect();
    t.push([lid[0], lid[1], lid[2]]);
    t.push([lid[0], lid[2], lid[3]]);
    for k in 0..4 {
        let e: Vec<u32> = match k {
            0 => (0..=n).map(|i| id(i, 0)).collect(),
            1 => (0..=n).map(|j| id(n, j)).collect(),
            2 => (0..=n).rev().map(|i| id(i, n)).collect(),
            _ => (0..=n).rev().map(|j| id(0, j)).collect(),
        };
        let (a, b) = (lid[k], lid[(k + 1) % 4]);
        for w in e.windows(2) {
            t.push([w[0], w[1], a]);
        }
        t.push([e[n], b, a]);
    }
    (p, t, floor)
}

fn layered(
    p: &[Point3],
    t: &[[u32; 3]],
    wall: &[bool],
    asked: f64,
    layers: u32,
) -> (Heights, Layers) {
    let c = marching_directions(p, t, wall, &DirectionParams::default());
    let h = column_heights(
        p,
        t,
        wall,
        &c,
        &vec![asked; c.vertices.len()],
        &HeightParams::default(),
    );
    let specs = vec![
        ColumnSpec {
            layers,
            growth: 1.2
        };
        c.vertices.len()
    ];
    let l = build_layers(p, t, wall, &c, &h, &specs);
    (h, l)
}

/// The volume a closed surface oriented out of it encloses.
fn enclosed(p: &[Point3], t: &[[u32; 3]]) -> f64 {
    t.iter()
        .map(|f| {
            let [a, b, c] = f.map(|v| p[v as usize]);
            dot(a, cross(b, c)) / 6.0
        })
        .sum()
}

/// A cell's volume by its faces (outward), each coned to the average of
/// its nodes (quads cut in four about theirs).
fn cell_volume(p: &[Point3], nodes: &[u32], faces: &[&[usize]]) -> f64 {
    let avg = |vs: &[u32]| {
        scale(
            vs.iter().fold([0.0; 3], |s, &v| add(s, p[v as usize])),
            1.0 / vs.len() as f64,
        )
    };
    let centre = avg(nodes);
    let tet = |a: Point3, b: Point3, c: Point3| {
        dot(sub(a, centre), cross(sub(b, centre), sub(c, centre))) / 6.0
    };
    let mut v = 0.0;
    for f in faces {
        let f: Vec<u32> = f.iter().map(|&i| nodes[i]).collect();
        if f.len() == 3 {
            v += tet(p[f[0] as usize], p[f[1] as usize], p[f[2] as usize]);
        } else {
            let m = avg(&f);
            for i in 0..f.len() {
                v += tet(p[f[i] as usize], p[f[(i + 1) % f.len()] as usize], m);
            }
        }
    }
    v
}

const WEDGE: [&[usize]; 5] = [
    &[0, 1, 4, 3],
    &[1, 2, 5, 4],
    &[0, 3, 5, 2],
    &[0, 2, 1],
    &[3, 4, 5],
];
const PYRAMID: [&[usize]; 5] = [
    &[0, 1, 4],
    &[1, 2, 4],
    &[2, 3, 4],
    &[3, 0, 4],
    &[0, 3, 2, 1],
];

/// Check `core` on the exit criterion's terms; the number of pyramids.
fn check(p: &[Point3], t: &[[u32; 3]], core: &CoreSurface) -> usize {
    let q = &core.points;
    // Closed: every directed edge once, its reverse once.
    let mut directed: BTreeMap<(u32, u32), usize> = BTreeMap::new();
    for f in &core.triangles {
        for k in 0..3 {
            *directed.entry((f[k], f[(k + 1) % 3])).or_default() += 1;
        }
    }
    for (&(a, b), &n) in &directed {
        assert_eq!(n, 1, "edge {a}-{b} in {n} triangles");
        assert_eq!(directed.get(&(b, a)), Some(&1), "edge {a}-{b} open");
    }
    // No two triangles crossing.
    let at = |f: [u32; 3]| f.map(|v| q[v as usize]);
    for i in 0..core.triangles.len() {
        for j in i + 1..core.triangles.len() {
            let (a, b) = (core.triangles[i], core.triangles[j]);
            assert!(
                !faces_intersect(a, at(a), b, at(b)),
                "{:?} and {:?} cross",
                core.origin[i],
                core.origin[j]
            );
        }
    }
    // Every cell valid.
    let positive = |a: u32, b: u32, c: u32, d: u32| {
        orient3d(q[a as usize], q[b as usize], q[c as usize], q[d as usize]) == Sign::Positive
    };
    for w in &core.wedges {
        for i in 0..3 {
            let (j, k) = ((i + 1) % 3, (i + 2) % 3);
            assert!(positive(w[i], w[j], w[k], w[i + 3]), "wedge {w:?}");
            assert!(positive(w[i + 3], w[k + 3], w[j + 3], w[i]), "wedge {w:?}");
        }
    }
    for y in &core.pyramids {
        for i in 0..4 {
            assert!(
                positive(y[i], y[(i + 1) % 4], y[(i + 3) % 4], y[4]),
                "pyramid {y:?}"
            );
        }
    }
    // The volume kept.
    let cells: f64 = core
        .wedges
        .iter()
        .map(|w| cell_volume(q, w, &WEDGE))
        .sum::<f64>()
        + core
            .pyramids
            .iter()
            .map(|y| cell_volume(q, y, &PYRAMID))
            .sum::<f64>();
    let whole = enclosed(p, t);
    let left = enclosed(q, &core.triangles);
    assert!(left > 0.0);
    assert!(
        (left + cells - whole).abs() < 1e-12 * whole,
        "core {left} and cells {cells} against {whole}"
    );
    core.pyramids.len()
}

#[test]
fn a_floor_with_full_layers_lifts_the_walls_beside_it() {
    let (p, t, floor) = floor_box(4, 1.0);
    let wall: Vec<bool> = (0..t.len()).map(|f| f < floor).collect();
    let (h, l) = layered(&p, &t, &wall, 0.1, 3);
    // Only border columns are lowered: the side walls are fans from the
    // lid's corners, whose long thin triangles beside the corners reach a
    // short way up the columns.
    assert!(
        h.reductions
            .iter()
            .all(|&r| r == Reduction::None || r == Reduction::Border)
    );
    assert!(
        h.reduced() > 0 && h.smallest_ratio() >= 0.5,
        "{:?}",
        h.given
    );
    let core = core_surface(&p, &t, &wall, &l);
    assert_eq!(check(&p, &t, &core), 0);
    assert!(core.lowered.is_empty());
    assert_eq!(core.wedges.len(), 3 * floor);
    // The floor's tops at the third layer, the side walls lifted: each
    // still a triangle (the layers the same on both sides of each border
    // vertex), its floor vertices moved to the border columns' tops, so no
    // triangle of the core has a floor vertex.
    let tops = core
        .origin
        .iter()
        .filter(|o| matches!(o, CoreFace::Top { layer: 3, .. }))
        .count();
    assert_eq!(tops, floor);
    let lifted = core
        .origin
        .iter()
        .filter(|o| matches!(o, CoreFace::Lifted { .. }))
        .count();
    assert_eq!(lifted, t.len() - floor);
    let floor_vertices = 5 * 5;
    assert!(
        core.triangles
            .iter()
            .flatten()
            .all(|&v| v as usize >= floor_vertices)
    );
    // Deterministic.
    assert_eq!(core, core_surface(&p, &t, &wall, &l));
}

#[test]
fn a_stair_step_is_closed_by_pyramids() {
    let (p, t, floor) = floor_box(4, 1.0);
    let wall: Vec<bool> = (0..t.len()).map(|f| f < floor).collect();
    let (_, mut l) = layered(&p, &t, &wall, 0.1, 3);
    // The two triangles of an inner square and the two of its neighbour
    // keep one layer: steps of two layers on their other edges.
    for f in [10, 11, 12, 13] {
        l.face_built[f] = 1;
    }
    let core = core_surface(&p, &t, &wall, &l);
    let pyramids = check(&p, &t, &core);
    assert!(core.lowered.is_empty(), "{:?}", core.lowered);
    // Each step edge of the four faces gets two pyramids (layers 2 and 3).
    assert!(pyramids > 0 && pyramids % 2 == 0, "{pyramids}");
    assert!(core.pyramid_layer.iter().all(|&k| k == 2 || k == 3));
    assert_eq!(core.wedges.len(), 3 * floor - 4 * 2);
}

#[test]
fn a_stair_step_at_the_border_lifts_its_neighbours_by_chains() {
    let (p, t, floor) = floor_box(4, 1.0);
    let wall: Vec<bool> = (0..t.len()).map(|f| f < floor).collect();
    let (_, mut l) = layered(&p, &t, &wall, 0.1, 3);
    // The corner square (0, 0) and the one beside it along y = 0 keep one
    // layer: the side walls beside them meet columns at two levels.
    for f in [0, 1, 8, 9] {
        l.face_built[f] = 1;
    }
    let core = core_surface(&p, &t, &wall, &l);
    let pyramids = check(&p, &t, &core);
    assert!(core.lowered.is_empty(), "{:?}", core.lowered);
    assert!(pyramids > 0);
    // Some side wall cut into more than one piece: a chain of column
    // points where its border vertex meets two levels.
    let lifted = core
        .origin
        .iter()
        .filter(|o| matches!(o, CoreFace::Lifted { .. }))
        .count();
    assert!(lifted > t.len() - floor, "{lifted}");
}

#[test]
fn alternating_steps_around_a_column_are_levelled() {
    let (p, t, floor) = floor_box(4, 1.0);
    let wall: Vec<bool> = (0..t.len()).map(|f| f < floor).collect();
    let (_, mut l) = layered(&p, &t, &wall, 0.1, 3);
    // Around the centre vertex (2, 2): its faces alternately 3 and 1
    // layers, so below layer 3 the short ones are not one run.
    let centre = 2 * 5 + 2;
    let around: Vec<usize> = (0..floor).filter(|&f| t[f].contains(&centre)).collect();
    assert_eq!(around.len(), 6);
    // In order around the vertex: alternate by position in that order.
    let mut order = vec![around[0]];
    while order.len() < around.len() {
        let f = *order.last().unwrap();
        let k = t[f].iter().position(|&v| v == centre).unwrap();
        let w = t[f][(k + 2) % 3];
        let g = around
            .iter()
            .copied()
            .find(|&g| {
                let j = t[g].iter().position(|&v| v == centre).unwrap();
                t[g][(j + 1) % 3] == w
            })
            .unwrap();
        order.push(g);
    }
    for (i, &f) in order.iter().enumerate() {
        l.face_built[f] = if i % 2 == 0 { 3 } else { 1 };
    }
    let core = core_surface(&p, &t, &wall, &l);
    check(&p, &t, &core);
    // The three faces with three layers lowered to one, for the steps.
    let lowered: Vec<(u32, u32, u32, Lowering)> = core.lowered.clone();
    assert_eq!(lowered.len(), 3, "{lowered:?}");
    assert!(
        lowered
            .iter()
            .all(|&(_, from, to, why)| (from, to, why) == (3, 1, Lowering::Steps))
    );
}

#[test]
fn border_columns_rise_at_most_a_share_of_the_faces_beside_them() {
    // A box 0.05 tall with layers asked 0.04: the side walls' triangles
    // beside the floor's border are short, so the border columns are
    // lowered to keep them well shaped.
    let (p, t, floor) = floor_box(4, 0.05);
    let wall: Vec<bool> = (0..t.len()).map(|f| f < floor).collect();
    let (h, l) = layered(&p, &t, &wall, 0.04, 3);
    assert!(
        h.reductions.contains(&Reduction::Border),
        "{:?}",
        h.reductions
    );
    let core = core_surface(&p, &t, &wall, &l);
    check(&p, &t, &core);
}

#[test]
fn a_cube_with_a_thicker_lid_steps_down_at_its_edges() {
    // Every face of a unit cube with layers: the lid's 5, the others 3, so
    // the lid's layers 4 and 5 step down to the sides along its edges.
    let (p, t, floor) = floor_box(1, 1.0);
    let wall = vec![true; t.len()];
    let c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    let h = column_heights(
        &p,
        &t,
        &wall,
        &c,
        &vec![0.1; c.vertices.len()],
        &HeightParams::default(),
    );
    let lid: Vec<u32> = (0..p.len() as u32)
        .filter(|&v| p[v as usize][2] == 1.0)
        .collect();
    let specs: Vec<ColumnSpec> = c
        .vertices
        .iter()
        .map(|v| ColumnSpec {
            layers: if lid.contains(v) { 5 } else { 3 },
            growth: 1.2,
        })
        .collect();
    let l = build_layers(&p, &t, &wall, &c, &h, &specs);
    assert_eq!(l.face_built.iter().filter(|&&b| b == 5).count(), 2);
    assert!(l.stops.is_empty());
    let core = core_surface(&p, &t, &wall, &l);
    // Each of the lid's four edges steps down two layers: a pyramid on each
    // of its prisms' sides there. Where they meet the sides' tops the free
    // space is a narrow wedge, so the apexes are low.
    assert_eq!(check(&p, &t, &core), 4 * 2);
    assert!(core.lowered.is_empty(), "{:?}", core.lowered);
    let _ = floor;
}
