//! Milestone 22, stage 4: building the prism layers, each prism checked
//! valid and each layer checked against the layers before it and the
//! surface, a face stopping at the layer below where its prism fails.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use mesher_geom::Point3;
use mesher_geom::vec3::{cross, dot, norm, scale, sub};
use mesher_tet::layers::{
    ColumnSpec, Columns, DirectionParams, HeightParams, Heights, Layers, Reduction, Stop,
    build_layers, column_heights, marching_directions,
};

/// A prism of `height` over a counter-clockwise polygon in the xy plane,
/// its caps fanned from `centre`.
fn prism(polygon: &[[f64; 2]], centre: usize, height: f64) -> (Vec<Point3>, Vec<[u32; 3]>) {
    let n = polygon.len();
    let mut points: Vec<Point3> = polygon.iter().map(|p| [p[0], p[1], 0.0]).collect();
    points.extend(polygon.iter().map(|p| [p[0], p[1], height]));
    let (b, t) = (|i: usize| i as u32, |i: usize| (n + i) as u32);
    let mut tris = Vec::new();
    for i in 0..n {
        let j = (i + 1) % n;
        tris.push([b(i), b(j), t(j)]);
        tris.push([b(i), t(j), t(i)]);
        if i != centre && j != centre {
            tris.push([t(centre), t(i), t(j)]);
            tris.push([b(centre), b(j), b(i)]);
        }
    }
    (points, tris)
}

fn square() -> Vec<[f64; 2]> {
    vec![[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
}

/// A floor of `n` x `n` squares over the unit square in a box of `height`;
/// the first `2 n^2` triangles are the floor.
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
            t.push([w[1], w[0], a]);
        }
        t.push([e[n], a, b]);
    }
    (p, t, floor)
}

/// The volume of a prism (bottom oriented out of the volume), by three
/// tets.
fn prism_volume(p: &[Point3], q: [u32; 6]) -> f64 {
    let at = |i: u32| p[i as usize];
    let tet = |a: u32, b: u32, c: u32, d: u32| {
        -dot(
            sub(at(b), at(a)),
            cross(sub(at(c), at(a)), sub(at(d), at(a))),
        ) / 6.0
    };
    tet(q[0], q[1], q[2], q[3]) + tet(q[1], q[2], q[3], q[4]) + tet(q[2], q[3], q[4], q[5])
}

fn layered(
    p: &[Point3],
    t: &[[u32; 3]],
    wall: &[bool],
    asked: f64,
    layers: u32,
    growth: f64,
) -> (Columns, Heights, Layers) {
    let c = marching_directions(p, t, wall, &DirectionParams::default());
    let h = column_heights(
        p,
        t,
        wall,
        &c,
        &vec![asked; c.vertices.len()],
        &HeightParams::default(),
    );
    let specs = vec![ColumnSpec { layers, growth }; c.vertices.len()];
    let l = build_layers(p, t, wall, &c, &h, &specs);
    (c, h, l)
}

/// Every column of every face given `given` (bypassing the height limits).
fn forced(c: &Columns, given: f64) -> Heights {
    Heights {
        asked: vec![given; c.vertices.len()],
        given: vec![given; c.vertices.len()],
        reductions: vec![Reduction::None; c.vertices.len()],
    }
}

#[test]
fn a_floor_gets_its_layers() {
    let (p, t) = prism(&square(), 0, 1.0);
    let wall: Vec<bool> = t
        .iter()
        .map(|f| f.iter().all(|&v| p[v as usize][2] == 0.0))
        .collect();
    let (c, h, l) = layered(&p, &t, &wall, 0.1, 3, 1.2);
    assert_eq!(h.reduced(), 0);
    assert_eq!(c.vertices.len(), 4);
    assert_eq!(l.points.len(), 8 + 4 * 3);
    assert_eq!(l.prisms.len(), 6);
    assert!(l.stops.is_empty());
    for (f, &w) in wall.iter().enumerate() {
        assert_eq!(l.face_built[f], if w { 3 } else { 0 });
        assert_eq!(l.face_allowed[f], l.face_built[f]);
    }
    // Layer k at 0.1 (1.2^k - 1) / (1.2^3 - 1): the first 0.02747.
    for (q, &k) in l.prisms.iter().zip(&l.prism_layer) {
        let z = l.points[q[3] as usize][2];
        let want = 0.1 * (libm::pow(1.2, f64::from(k)) - 1.0) / (libm::pow(1.2, 3.0) - 1.0);
        assert!((z - want).abs() < 1e-15, "layer {k}: {z} against {want}");
        assert!(prism_volume(&l.points, *q) > 0.0);
    }
    assert!((l.points[8][2] - 0.027_472_527_472_527_475).abs() < 1e-15);
    let volume: f64 = l.prisms.iter().map(|&q| prism_volume(&l.points, q)).sum();
    assert!((volume - 0.1).abs() < 1e-12, "{volume}");
}

#[test]
fn a_cube_gets_a_shell_of_layers() {
    // Inside the unit cube the corner columns run to the centre: the layer
    // tops at height h form the cube [s, 1 - s]^3, s = h / sqrt(3), so the
    // layers fill 1 - (1 - 2s)^3.
    let (p, t) = prism(&square(), 0, 1.0);
    let wall = vec![true; t.len()];
    let (_, h, l) = layered(&p, &t, &wall, 0.2, 4, 1.1);
    assert_eq!(h.reduced(), 0);
    assert!(l.stops.is_empty(), "{:?}", l.stops);
    assert_eq!(l.prisms.len(), 12 * 4);
    assert!(l.prisms.iter().all(|&q| prism_volume(&l.points, q) > 0.0));
    let volume: f64 = l.prisms.iter().map(|&q| prism_volume(&l.points, q)).sum();
    let s = 0.2 / 3f64.sqrt();
    let want = 1.0 - libm::pow(1.0 - 2.0 * s, 3.0);
    assert!((volume - want).abs() < 1e-12, "{volume} against {want}");
    // Deterministic.
    assert_eq!(l, layered(&p, &t, &wall, 0.2, 4, 1.1).2);
}

#[test]
fn layers_meeting_across_a_gap_stop_at_the_crossing() {
    // A slab 0.1 thick with layers on its floor and ceiling, each forced to
    // 0.06 in 3 layers of 0.02: the third layer of each side meets the
    // second of the other (at z = 0.06 and 0.04), so neither is built.
    let (p, t) = prism(&square(), 0, 0.1);
    let flat = |f: &[u32; 3], z: f64| f.iter().all(|&v| p[v as usize][2] == z);
    let wall: Vec<bool> = t.iter().map(|f| flat(f, 0.0) || flat(f, 0.1)).collect();
    let c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    let specs = vec![
        ColumnSpec {
            layers: 3,
            growth: 1.0
        };
        c.vertices.len()
    ];
    let l = build_layers(&p, &t, &wall, &c, &forced(&c, 0.06), &specs);
    let walls: Vec<usize> = (0..t.len()).filter(|&f| wall[f]).collect();
    assert_eq!(walls.len(), 4);
    for &f in &walls {
        assert_eq!((l.face_allowed[f], l.face_built[f]), (3, 2), "face {f}");
    }
    assert_eq!(l.prisms.len(), 4 * 2);
    assert_eq!(l.stops.len(), 4);
    assert!(
        l.stops
            .iter()
            .all(|&(_, k, why)| k == 3 && why == Stop::Front),
        "{:?}",
        l.stops
    );
}

#[test]
fn columns_through_the_surface_stop_before_it() {
    // A 2 x 2 floor in a box 0.1 tall, its columns forced to 0.16 in 3
    // layers: the second layer's top (0.1067) is past the lid, so every
    // floor face stops at its first, the border ones too (their columns
    // slide up the side walls, but meet the lid).
    let (p, t, floor) = floor_box(2, 0.1);
    let wall: Vec<bool> = (0..t.len()).map(|f| f < floor).collect();
    let c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    let specs = vec![
        ColumnSpec {
            layers: 3,
            growth: 1.0
        };
        c.vertices.len()
    ];
    let l = build_layers(&p, &t, &wall, &c, &forced(&c, 0.16), &specs);
    for f in 0..floor {
        assert_eq!((l.face_allowed[f], l.face_built[f]), (3, 1), "face {f}");
    }
    assert!(
        l.stops
            .iter()
            .all(|&(_, k, why)| k == 2 && why == Stop::Surface),
        "{:?}",
        l.stops
    );
    assert_eq!(l.stops.len(), floor);
    // At 0.09 the third layer is just under the lid: everything is built.
    let l = build_layers(&p, &t, &wall, &c, &forced(&c, 0.09), &specs);
    assert!(l.stops.is_empty(), "{:?}", l.stops);
    assert_eq!(l.prisms.len(), floor * 3);
}

#[test]
fn crossing_columns_make_invalid_prisms() {
    // The cube's floor, its columns at (0, 0) and (1, 0) leaning towards
    // each other, (2, 0, 1) and (-2, 0, 1) over sqrt(5): at height h they
    // are 1 - 1.789 h apart in x, and cross past h = 0.559. In 3 layers of
    // 0.3, the second inverts the prisms on them.
    let (p, t) = prism(&square(), 0, 1.0);
    let wall: Vec<bool> = t
        .iter()
        .map(|f| f.iter().all(|&v| p[v as usize][2] == 0.0))
        .collect();
    let mut c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    let r5 = 5f64.sqrt();
    c.directions[0] = scale([2.0, 0.0, 1.0], 1.0 / r5);
    c.directions[1] = scale([-2.0, 0.0, 1.0], 1.0 / r5);
    assert!((norm(c.directions[0]) - 1.0).abs() < 1e-15);
    let specs = vec![
        ColumnSpec {
            layers: 3,
            growth: 1.0
        };
        c.vertices.len()
    ];
    let l = build_layers(&p, &t, &wall, &c, &forced(&c, 0.9), &specs);
    assert!(!l.stops.is_empty());
    // The floor face on both columns inverts; its neighbour's top is
    // crossed by the inverted one's.
    for &(f, k, why) in &l.stops {
        let tri = t[f as usize];
        let both = tri.contains(&0) && tri.contains(&1);
        let want = if both { Stop::Invalid } else { Stop::Front };
        assert_eq!((k, why), (2, want), "face {f}: {tri:?}");
    }
    assert!(l.stops.iter().any(|&(_, _, why)| why == Stop::Invalid));
    assert!(l.prisms.iter().all(|&q| prism_volume(&l.points, q) > 0.0));
}
