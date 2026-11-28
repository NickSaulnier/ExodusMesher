//! Milestone 22, stage 2: the marching directions of boundary-layer
//! columns on small closed shapes: a cube (convex corners of the volume),
//! its floor alone (border columns kept on the side walls), an L-shaped
//! prism (a re-entrant edge), a square with a 10-degree notch (a corner no
//! direction sees within the lean limit), and a hexagonal pyramid with walls
//! on half its sides (a border on more than two planes).

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use mesher_geom::Point3;
use mesher_geom::vec3::{cross, dot, norm, sub};
use mesher_tet::layers::{ColumnKind, Columns, DirectionParams, marching_directions};

/// A prism over a counter-clockwise polygon in the xy plane, z from 0 to 1,
/// its caps fanned from `centre` (a vertex that sees the whole polygon).
fn prism(polygon: &[[f64; 2]], centre: usize) -> (Vec<Point3>, Vec<[u32; 3]>) {
    let n = polygon.len();
    let mut points: Vec<Point3> = polygon.iter().map(|p| [p[0], p[1], 0.0]).collect();
    points.extend(polygon.iter().map(|p| [p[0], p[1], 1.0]));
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

fn outward(points: &[Point3], t: [u32; 3]) -> Point3 {
    let [a, b, c] = t.map(|v| points[v as usize]);
    cross(sub(b, a), sub(c, a))
}

/// Every column sees every wall face around it (dot with the inward normal
/// positive), within the lean limit unless it is a corner.
fn check_visible(points: &[Point3], tris: &[[u32; 3]], wall: &[bool], c: &Columns) {
    let limit = libm::cos(80f64.to_radians());
    for (i, &v) in c.vertices.iter().enumerate() {
        let d = c.directions[i];
        assert!((norm(d) - 1.0).abs() < 1e-12, "column {v} not unit: {d:?}");
        for (t, tri) in tris.iter().enumerate() {
            if wall[t] && tri.contains(&v) {
                let n = outward(points, *tri);
                let s = -dot(n, d) / norm(n);
                assert!(s > 0.0, "column {v} does not see face {t}: {s}");
                if c.kinds[i] != ColumnKind::Corner {
                    assert!(
                        s >= limit - 1e-12,
                        "column {v} leans past the limit at face {t}: {s}"
                    );
                }
            }
        }
    }
}

fn cube() -> (Vec<Point3>, Vec<[u32; 3]>) {
    prism(&[[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]], 0)
}

#[test]
fn a_cube_grows_along_its_diagonals() {
    let (p, t) = cube();
    let wall = vec![true; t.len()];
    let c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    check_visible(&p, &t, &wall, &c);
    assert_eq!(c.vertices, (0..8).collect::<Vec<u32>>());
    assert!(c.kinds.iter().all(|&k| k == ColumnKind::Interior));
    // Each corner's direction points to the centre, seeing its three faces
    // at 1/sqrt(3): a lean of 54.74 degrees.
    for (i, &v) in c.vertices.iter().enumerate() {
        let to_centre = sub([0.5, 0.5, 0.5], p[v as usize]);
        let s = dot(to_centre, c.directions[i]) / norm(to_centre);
        assert!((s - 1.0).abs() < 1e-9, "corner {v}: {:?}", c.directions[i]);
    }
    assert!((c.worst_lean_degrees() - libm::acos(1.0 / 3f64.sqrt()).to_degrees()).abs() < 1e-6);
    // The same again: deterministic.
    assert_eq!(
        c,
        marching_directions(&p, &t, &wall, &DirectionParams::default())
    );
}

#[test]
fn a_floor_grows_up_its_side_walls() {
    let (p, t) = cube();
    // The floor (z = 0) alone gets layers.
    let wall: Vec<bool> = t
        .iter()
        .map(|tri| tri.iter().all(|&v| p[v as usize][2] == 0.0))
        .collect();
    assert_eq!(wall.iter().filter(|&&w| w).count(), 2);
    let c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    check_visible(&p, &t, &wall, &c);
    assert_eq!(c.vertices, vec![0, 1, 2, 3]);
    // Every floor corner is on two side walls: kept on the line they share.
    assert!(
        c.kinds.iter().all(|&k| k == ColumnKind::Border),
        "{:?}",
        c.kinds
    );
    for d in &c.directions {
        assert!((d[2] - 1.0).abs() < 1e-12, "{d:?}");
    }
    assert_eq!(c.worst_lean_degrees(), 0.0);
}

#[test]
fn a_re_entrant_edge_is_seen_by_its_bisector() {
    // An L: the square [0, 2]^2 less [1, 2]^2, the re-entrant vertex (1, 1).
    let l = [
        [0.0, 0.0],
        [2.0, 0.0],
        [2.0, 1.0],
        [1.0, 1.0],
        [1.0, 2.0],
        [0.0, 2.0],
    ];
    let (p, t) = prism(&l, 3);
    let wall = vec![true; t.len()];
    let c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    check_visible(&p, &t, &wall, &c);
    assert_eq!(c.vertices.len(), 12);
    assert!(
        c.kinds.iter().all(|&k| k == ColumnKind::Interior),
        "{:?}",
        c.kinds
    );
    // At the re-entrant edge's foot (1, 1, 0): the floor (+z) and the two
    // walls (-x, -y) inward: (-1, -1, 1)/sqrt(3) sees each equally. The
    // angle-weighted start (floor 270 degrees, walls 90 each) sees them
    // within the limit already, and the vertex is at a feature, so
    // smoothing leaves it: (-1, -1, 3)/sqrt(11).
    let i = c.vertices.iter().position(|&v| v == 3).unwrap();
    let d = c.directions[i];
    assert!(d[0] < 0.0 && d[1] < 0.0 && d[2] > 0.0, "{d:?}");
    assert!((d[0] - d[1]).abs() < 1e-12, "symmetric: {d:?}");
    let s = 11f64.sqrt();
    assert!(
        (d[2] - 3.0 / s).abs() < 1e-12 && (d[0] + 1.0 / s).abs() < 1e-12,
        "{d:?}"
    );
}

#[test]
fn smooth_walls_are_smoothed() {
    // A gently curved floor: a 20 x 20 grid on z = 0.05 sin(pi x) sin(pi y)
    // over the unit square, closed by a box above it; only the floor gets
    // layers. Its columns are smoothed, stay unit and visible, and lean
    // little.
    let n = 20usize;
    let id = |i: usize, j: usize| (i * (n + 1) + j) as u32;
    let mut p: Vec<Point3> = Vec::new();
    for i in 0..=n {
        for j in 0..=n {
            let (x, y) = (i as f64 / n as f64, j as f64 / n as f64);
            let pi = std::f64::consts::PI;
            p.push([x, y, 0.05 * libm::sin(pi * x) * libm::sin(pi * y)]);
        }
    }
    let mut t = Vec::new();
    for i in 0..n {
        for j in 0..n {
            // Outward is down (-z) for the floor of a volume above it.
            t.push([id(i, j), id(i, j + 1), id(i + 1, j + 1)]);
            t.push([id(i, j), id(i + 1, j + 1), id(i + 1, j)]);
        }
    }
    let floor = t.len();
    // The lid at z = 1 and four walls, fanned to the floor's edge.
    let lid: Vec<u32> = [[0.0, 0.0], [1.0, 0.0], [1.0, 1.0], [0.0, 1.0]]
        .iter()
        .map(|&[x, y]| {
            p.push([x, y, 1.0]);
            (p.len() - 1) as u32
        })
        .collect();
    t.push([lid[0], lid[1], lid[2]]);
    t.push([lid[0], lid[2], lid[3]]);
    let edge = |k: usize| -> Vec<u32> {
        match k {
            0 => (0..=n).map(|i| id(i, 0)).collect(),
            1 => (0..=n).map(|j| id(n, j)).collect(),
            2 => (0..=n).rev().map(|i| id(i, n)).collect(),
            _ => (0..=n).rev().map(|j| id(0, j)).collect(),
        }
    };
    for k in 0..4 {
        let e = edge(k);
        let (a, b) = (lid[k], lid[(k + 1) % 4]);
        for w in e.windows(2) {
            t.push([w[1], w[0], a]);
        }
        t.push([e[n], a, b]);
    }
    let wall: Vec<bool> = (0..t.len()).map(|f| f < floor).collect();
    let c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    check_visible(&p, &t, &wall, &c);
    assert_eq!(c.vertices.len(), (n + 1) * (n + 1));
    assert_eq!(c.count(ColumnKind::Interior), (n - 1) * (n - 1));
    assert_eq!(c.count(ColumnKind::Corner), 0);
    assert!(c.worst_lean_degrees() < 20.0, "{}", c.worst_lean_degrees());
    let unsmoothed = DirectionParams {
        smoothing_passes: 0,
        ..DirectionParams::default()
    };
    assert_ne!(c, marching_directions(&p, &t, &wall, &unsmoothed));
}

#[test]
fn a_thin_notch_is_a_corner() {
    // The square [-1, 1]^2 with a notch of 10 degrees cut from the middle of
    // its top edge down to the centre.
    let e = libm::tan(5f64.to_radians());
    let poly = [
        [-1.0, -1.0],
        [1.0, -1.0],
        [1.0, 1.0],
        [e, 1.0],
        [0.0, 0.0],
        [-e, 1.0],
        [-1.0, 1.0],
    ];
    let (p, t) = prism(&poly, 4);
    let wall = vec![true; t.len()];
    let c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    check_visible(&p, &t, &wall, &c);
    // The notch's tip, at the bottom (vertex 4) and the top (11), sees its
    // two faces 170 degrees apart: no direction leans under 80 from both.
    let corners: Vec<u32> = c
        .vertices
        .iter()
        .zip(&c.kinds)
        .filter(|&(_, &k)| k == ColumnKind::Corner)
        .map(|(&v, _)| v)
        .collect();
    assert_eq!(corners, vec![4, 11]);
    assert!(c.worst_lean_degrees() > 80.0);
    // With a lean limit of 89 degrees it is no corner.
    let loose = DirectionParams {
        max_lean_degrees: 89.0,
        ..DirectionParams::default()
    };
    let c = marching_directions(&p, &t, &wall, &loose);
    assert_eq!(c.count(ColumnKind::Corner), 0);
}

#[test]
fn a_border_on_many_planes_is_approximated() {
    // A hexagonal pyramid, apex (0, 0, 1) over the unit hexagon at z = 0;
    // three neighbouring sides get layers, the base and the other sides not.
    let mut p: Vec<Point3> = (0..6)
        .map(|k| {
            let a = (60.0 * k as f64).to_radians();
            [libm::cos(a), libm::sin(a), 0.0]
        })
        .collect();
    p.push([0.0, 0.0, 1.0]);
    p.push([0.0, 0.0, 0.0]);
    let mut t = Vec::new();
    for k in 0..6u32 {
        let j = (k + 1) % 6;
        t.push([k, j, 6]);
        t.push([7, j, k]);
    }
    let wall: Vec<bool> = (0..t.len()).map(|f| f % 2 == 0 && f < 6).collect();
    let c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    check_visible(&p, &t, &wall, &c);
    // The apex touches the three other sides, on three planes.
    let apex = c.vertices.iter().position(|&v| v == 6).unwrap();
    assert_eq!(c.kinds[apex], ColumnKind::BorderCurved);
    // The base corners of the walls are on the base and a side: a line.
    for v in [0u32, 3] {
        let i = c.vertices.iter().position(|&u| u == v).unwrap();
        assert_eq!(c.kinds[i], ColumnKind::Border, "vertex {v}");
    }
}
