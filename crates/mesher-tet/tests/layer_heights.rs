//! Milestone 22, stage 3: boundary-layer column heights, reduced where they
//! do not fit: a thin slab (a narrow gap, with and without layers on the
//! facing side), a cube's converging corner columns, a notch's corner, and
//! the spread that keeps neighbouring heights close.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use mesher_geom::Point3;
use mesher_geom::vec3::{norm, sub};
use mesher_tet::layers::{
    Columns, DirectionParams, HeightParams, Heights, Reduction, column_heights, marching_directions,
};

/// A prism of `height` over a counter-clockwise polygon in the xy plane,
/// its caps fanned from `centre` (a vertex that sees the whole polygon).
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

/// The default heights without the border limit (Milestone 23: a border
/// column rises at most 0.3 of the way across the faces beside it, which
/// on these boxes, every column beside side walls as tall as the gap, would
/// hide the limits these tests are about; `layer_core.rs` tests it).
fn without_border() -> HeightParams {
    HeightParams {
        border_fraction: f64::INFINITY,
        ..HeightParams::default()
    }
}

fn run(p: &[Point3], t: &[[u32; 3]], wall: &[bool], asked: f64) -> (Columns, Heights) {
    run_with(p, t, wall, asked, &without_border())
}

fn run_with(
    p: &[Point3],
    t: &[[u32; 3]],
    wall: &[bool],
    asked: f64,
    params: &HeightParams,
) -> (Columns, Heights) {
    let c = marching_directions(p, t, wall, &DirectionParams::default());
    let h = column_heights(p, t, wall, &c, &vec![asked; c.vertices.len()], params);
    (c, h)
}

/// Neighbouring columns (along wall edges) differ by at most half the
/// distance between them.
fn check_slope(p: &[Point3], t: &[[u32; 3]], wall: &[bool], c: &Columns, h: &Heights) {
    for (f, tri) in t.iter().enumerate() {
        if !wall[f] {
            continue;
        }
        for k in 0..3 {
            let (u, v) = (tri[k], tri[(k + 1) % 3]);
            let (Ok(a), Ok(b)) = (c.vertices.binary_search(&u), c.vertices.binary_search(&v))
            else {
                continue;
            };
            let l = norm(sub(p[v as usize], p[u as usize]));
            assert!(
                (h.given[a] - h.given[b]).abs() <= 0.5 * l + 1e-12,
                "columns {u} and {v}: {} and {} over {l}",
                h.given[a],
                h.given[b]
            );
        }
    }
}

#[test]
fn a_narrow_gap_shares_its_width() {
    // A slab 0.1 thick: its floor's columns meet the ceiling 0.1 above.
    let (p, t) = prism(&square(), 0, 0.1);
    let floor: Vec<bool> = t
        .iter()
        .map(|f| f.iter().all(|&v| p[v as usize][2] == 0.0))
        .collect();
    let both: Vec<bool> = t
        .iter()
        .map(|f| {
            f.iter().all(|&v| p[v as usize][2] == 0.0) || f.iter().all(|&v| p[v as usize][2] == 0.1)
        })
        .collect();
    // The ceiling without layers: the floor's columns take 0.8 of the gap.
    let (c, h) = run(&p, &t, &floor, 0.5);
    assert_eq!(c.vertices.len(), 4);
    for i in 0..4 {
        assert_eq!(h.reductions[i], Reduction::Gap);
        assert!((h.given[i] - 0.08).abs() < 1e-9, "{}", h.given[i]);
    }
    assert!((h.smallest_ratio() - 0.16).abs() < 1e-9);
    // The ceiling with layers too: each side takes a quarter of it.
    let (c, h) = run(&p, &t, &both, 0.5);
    assert_eq!(c.vertices.len(), 8);
    for i in 0..8 {
        assert_eq!(h.reductions[i], Reduction::FacingLayers);
        assert!((h.given[i] - 0.025).abs() < 1e-9, "{}", h.given[i]);
    }
    // Asked for less than fits: as asked.
    let (_, h) = run(&p, &t, &both, 0.01);
    assert_eq!(h.reduced(), 0);
    assert_eq!(h.smallest_ratio(), 1.0);
    assert!(h.given.iter().all(|&g| g == 0.01));
}

#[test]
fn converging_columns_stop_before_their_faces_shrink() {
    // Inside a unit cube the corner columns run along the diagonals and
    // converge: the edge between (0, 0, 0) and (1, 0, 0), directions
    // (1, 1, 1) and (-1, 1, 1) over sqrt(3), halves at
    // h = (2/sqrt(3) - sqrt(1/3)) / (4/3) = 0.4330.
    let (p, t) = prism(&square(), 0, 1.0);
    let wall = vec![true; t.len()];
    // The diagonals meet across the cube at sqrt(3): a quarter of that is
    // the same height, so the gap rule is given room here.
    let roomy = HeightParams {
        gap_fraction: 0.4,
        ..without_border()
    };
    let (c, h) = run_with(&p, &t, &wall, 0.6, &roomy);
    let expected = (2.0 / 3f64.sqrt() - (1.0 / 3.0f64).sqrt()) / (4.0 / 3.0);
    assert!((expected - 0.4330).abs() < 1e-4);
    for i in 0..c.vertices.len() {
        assert!(
            (h.given[i] - expected).abs() < 1e-9,
            "{}: {}",
            c.vertices[i],
            h.given[i]
        );
        assert!(
            matches!(h.reductions[i], Reduction::Converging),
            "{:?}",
            h.reductions[i]
        );
    }
    check_slope(&p, &t, &wall, &c, &h);
    // Under that, nothing to reduce.
    let (_, h) = run(&p, &t, &wall, 0.2);
    assert_eq!(h.reduced(), 0);
}

#[test]
fn a_corner_stops_the_layers_and_its_neighbours_follow() {
    // The square [-1, 1]^2 with a 10-degree notch to the centre, 1 tall:
    // the notch's tip is a corner, its column gets nothing, and its
    // neighbours at most half their distance from it.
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
    let (p, t) = prism(&poly, 4, 1.0);
    let wall = vec![true; t.len()];
    let (c, h) = run(&p, &t, &wall, 0.3);
    for v in [4u32, 11] {
        let i = c.vertices.binary_search(&v).unwrap();
        assert_eq!((h.given[i], h.reductions[i]), (0.0, Reduction::Corner));
    }
    assert_eq!(h.smallest_ratio(), 0.0);
    // Its neighbours are about 1 away, so 0.5 would do: they keep 0.3.
    check_slope(&p, &t, &wall, &c, &h);
    // Deterministic.
    assert_eq!(h, run(&p, &t, &wall, 0.3).1);
}

#[test]
fn reductions_spread_to_the_neighbours() {
    // A flat floor of 10 x 10 squares (0.1 apart) in a unit box, its centre
    // column made a corner: its neighbours get at most 0.05, the next ring
    // 0.1, and so on, up to the 0.3 asked; along the grid's edges at most
    // half the distance more each step.
    let n = 10usize;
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
            p.push([x, y, 1.0]);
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
    let wall: Vec<bool> = (0..t.len()).map(|f| f < floor).collect();
    let mut c = marching_directions(&p, &t, &wall, &DirectionParams::default());
    let centre = c.vertices.binary_search(&id(5, 5)).unwrap();
    c.kinds[centre] = mesher_tet::layers::ColumnKind::Corner;
    let asked = vec![0.3; c.vertices.len()];
    let h = column_heights(&p, &t, &wall, &c, &asked, &without_border());
    assert_eq!(
        (h.given[centre], h.reductions[centre]),
        (0.0, Reduction::Corner)
    );
    let at = |i: usize, j: usize| h.given[c.vertices.binary_search(&id(i, j)).unwrap()];
    assert!((at(5, 6) - 0.05).abs() < 1e-12 && (at(6, 5) - 0.05).abs() < 1e-12);
    assert!((at(5, 7) - 0.10).abs() < 1e-12);
    assert_eq!(at(0, 0), 0.3);
    assert_eq!(
        h.reductions[c.vertices.binary_search(&id(5, 6)).unwrap()],
        Reduction::Neighbour
    );
    check_slope(&p, &t, &wall, &c, &h);
}
