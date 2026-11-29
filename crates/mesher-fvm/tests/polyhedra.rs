//! The solver on polyhedral meshes: a tet mesh's face view gives the tets'
//! answer to rounding, and the manufactured solution's error falls on the
//! median duals of refined cube meshes, as on their tets.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::f64::consts::PI;

use mesher_core::dual;
use mesher_core::mesh::{Block, FaceMesh, VolumeMesh};
use mesher_fvm::{FvmError, Polyhedra, Scheme, solve_polyhedra, solve_with};
use mesher_geom::{Aabb, Point3};
use mesher_tet::{ConformingParams, StuffingParams, conforming_mesh, stuff};

fn exact(p: Point3) -> f64 {
    libm::sin(PI * p[0]) * libm::sin(PI * p[1]) * libm::sin(PI * p[2])
}

fn source(p: Point3) -> f64 {
    3.0 * PI * PI * exact(p)
}

fn cube() -> (Vec<Point3>, Vec<[u32; 3]>) {
    let p: Vec<Point3> = (0..8)
        .map(|i| {
            [
                f64::from(i & 1),
                f64::from((i >> 1) & 1),
                f64::from((i >> 2) & 1),
            ]
        })
        .collect();
    let quads = [
        [0, 2, 3, 1],
        [4, 5, 7, 6],
        [0, 1, 5, 4],
        [2, 6, 7, 3],
        [0, 4, 6, 2],
        [1, 3, 7, 5],
    ];
    let t = quads
        .iter()
        .flat_map(|&[a, b, c, d]| [[a, b, c], [a, c, d]])
        .collect();
    (p, t)
}

fn volume_mesh(points: Vec<Point3>, tets: Vec<[u32; 4]>) -> VolumeMesh {
    VolumeMesh {
        points,
        blocks: vec![Block {
            name: "cube".to_owned(),
            tets,
            ..Block::default()
        }],
        side_sets: Vec::new(),
    }
}

fn solve(points: &[Point3], faces: &FaceMesh, scheme: Scheme) -> mesher_fvm::PoissonResult {
    let nodes: Vec<&[u32]> = faces.faces.iter().collect();
    let mesh = Polyhedra {
        points,
        faces: &nodes,
        owner: &faces.owner,
        neighbour: &faces.neighbour,
        cells: faces.cells,
    };
    solve_polyhedra(&mesh, &exact, &source, scheme).unwrap()
}

/// The median dual, merged where invalid, as the volume gate builds it.
fn valid_dual(mesh: &VolumeMesh) -> dual::Dual {
    let d = dual::dual(mesh).unwrap();
    let g = dual::geometry(&d.points, &d.faces);
    if dual::check(&d.points, &d.faces, &g).valid() {
        return d;
    }
    let m = dual::merge(&d).dual;
    let g = dual::geometry(&m.points, &m.faces);
    assert!(dual::check(&m.points, &m.faces, &g).valid());
    m
}

#[test]
fn a_tet_face_view_gives_the_tets_answer() {
    let (p, t) = cube();
    let m = conforming_mesh(&p, &t, &ConformingParams::with_size(0.25)).unwrap();
    let vm = volume_mesh(m.points.clone(), m.tets.clone());
    let faces = vm.faces().unwrap();
    for scheme in [Scheme::TwoPoint, Scheme::Corrected] {
        let tets = solve_with(&m.points, &m.tets, &exact, &source, scheme).unwrap();
        let poly = solve(&vm.points, &faces, scheme);
        assert_eq!(tets.cells, poly.cells);
        let close = |a: f64, b: f64| (a - b).abs() <= 1e-9 * a.abs().max(b.abs());
        assert!(close(tets.l2_error, poly.l2_error), "{tets:?} {poly:?}");
        assert!(close(tets.max_error, poly.max_error), "{tets:?} {poly:?}");
    }
}

#[test]
fn duals_of_conforming_meshes_converge() {
    let (p, t) = cube();
    let mut errors = Vec::new();
    for size in [0.25, 0.125, 0.0625] {
        let m = conforming_mesh(&p, &t, &ConformingParams::with_size(size)).unwrap();
        let tets = solve_with(&m.points, &m.tets, &exact, &source, Scheme::Corrected).unwrap();
        let d = valid_dual(&volume_mesh(m.points, m.tets));
        let r = solve(&d.points, &d.faces, Scheme::Corrected);
        let two = solve(&d.points, &d.faces, Scheme::TwoPoint);
        eprintln!(
            "conforming h={size}: tets {} cells L2 {:.3e} max {:.3e} ({} iterations); dual {} cells L2 {:.3e} max {:.3e} ({} iterations, {} passes), {:.3e} two-point",
            tets.cells,
            tets.l2_error,
            tets.max_error,
            tets.iterations,
            r.cells,
            r.l2_error,
            r.max_error,
            r.iterations,
            r.correction_passes,
            two.l2_error
        );
        assert!(r.converged && tets.converged);
        errors.push(r.l2_error);
    }
    assert!(
        errors.windows(2).all(|w| w[1] < 0.6 * w[0]),
        "error did not fall: {errors:?}"
    );
}

#[test]
fn duals_of_stuffed_meshes_converge() {
    let level = |q: Point3| {
        (0..3)
            .map(|k| (q[k] - 0.5).abs() - 0.5)
            .fold(f64::NEG_INFINITY, f64::max)
    };
    let bounds = Aabb::of_points(&[[0.0; 3], [1.0; 3]]);
    let mut errors = Vec::new();
    for h in [0.1, 0.05] {
        let m = stuff(level, &bounds, &StuffingParams::with_cell_size(h)).unwrap();
        let d = valid_dual(&volume_mesh(m.points, m.tets));
        let r = solve(&d.points, &d.faces, Scheme::Corrected);
        eprintln!(
            "stuffing h={h}: dual {} cells, L2 {:.3e} max {:.3e}",
            r.cells, r.l2_error, r.max_error
        );
        errors.push(r.l2_error);
    }
    assert!(
        errors[1] < 0.7 * errors[0],
        "error did not fall: {errors:?}"
    );
}

#[test]
fn bad_meshes_are_errors() {
    let points = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];
    let tet = [[0u32, 1, 2, 3]];
    let solve_faces = |faces: &[&[u32]], owner: &[u32], neighbour: &[u32], cells: usize| {
        let mesh = Polyhedra {
            points: &points,
            faces,
            owner,
            neighbour,
            cells,
        };
        solve_polyhedra(&mesh, &exact, &source, Scheme::Corrected)
    };
    // One tet as a polyhedron, its faces out of it, solves.
    let outward: [&[u32]; 4] = [&[1, 2, 3], &[0, 3, 2], &[0, 1, 3], &[0, 2, 1]];
    assert!(solve_faces(&outward, &[0; 4], &[], 1).is_ok());
    assert_eq!(solve_faces(&outward, &[0; 4], &[], 0), Err(FvmError::Empty));
    // Faces into the cell: a negative volume.
    let inward: [&[u32]; 4] = [&[1, 3, 2], &[0, 2, 3], &[0, 3, 1], &[0, 1, 2]];
    assert_eq!(
        solve_faces(&inward, &[0; 4], &[], 1),
        Err(FvmError::Degenerate { cell: 0 })
    );
    // A node out of range, a face of two nodes, an owner out of range, a
    // neighbour that is the owner, and a cell with no faces.
    let far: [&[u32]; 4] = [&[1, 2, 9], &[0, 3, 2], &[0, 1, 3], &[0, 2, 1]];
    assert_eq!(
        solve_faces(&far, &[0; 4], &[], 1),
        Err(FvmError::BadFace { face: 0 })
    );
    let short: [&[u32]; 4] = [&[1, 2, 3], &[0, 3], &[0, 1, 3], &[0, 2, 1]];
    assert_eq!(
        solve_faces(&short, &[0; 4], &[], 1),
        Err(FvmError::BadFace { face: 1 })
    );
    assert_eq!(
        solve_faces(&outward, &[0, 0, 5, 0], &[], 1),
        Err(FvmError::BadFace { face: 2 })
    );
    assert_eq!(
        solve_faces(&outward, &[0; 4], &[0], 1),
        Err(FvmError::BadFace { face: 0 })
    );
    assert_eq!(
        solve_faces(&outward, &[0; 4], &[], 2),
        Err(FvmError::Degenerate { cell: 1 })
    );
    assert_eq!(
        solve_faces(&outward, &[0; 3], &[], 1),
        Err(FvmError::BadFace { face: 3 })
    );
    // The tet path: an inverted tet, and nodes out of range.
    let inverted = [[0u32, 2, 1, 3]];
    assert_eq!(
        solve_with(&points, &inverted, &exact, &source, Scheme::Corrected),
        Err(FvmError::Degenerate { cell: 0 })
    );
    assert!(solve_with(&points, &tet, &exact, &source, Scheme::Corrected).is_ok());
    assert!(matches!(
        solve_with(&points, &[[0, 1, 2, 7]], &exact, &source, Scheme::Corrected),
        Err(FvmError::BadFace { .. })
    ));
}
