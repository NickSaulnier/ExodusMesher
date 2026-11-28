//! Tets against their polyhedral duals in a finite-volume solver (Milestone
//! 21, stage 6).
//!
//!     cargo run --release -p mesher-synthetic --example dual_compare -- [obj files]
//!
//! Each geometry (the unit cube, an icosphere and a torus, faceted coarser
//! than the coarsest size so that refinement sets every cell's size, then
//! any OBJ files given) goes through the pipeline at each element size (relative to the
//! bounding-box diagonal; `DUAL_SIZES=0.08,0.04` overrides the default four,
//! and `DUAL_GRADED=1` keeps the sizing field instead of `uniform_size`;
//! `DUAL_FINE=1` adds an icosphere faceted finer than the sizes, whose
//! remeshed tet mesh at 0.028 makes the corrected scheme diverge).
//! Each meshed part's tets, and its dual as the volume gate builds it (merged
//! where invalid), are solved by `mesher-fvm` on the manufactured problem
//! `φ = sin(πx')·sin(πy')·sin(πz')`, `x'` the coordinates scaled to the
//! part's bounding box (`-∇²φ = f`, `φ` on the boundary), with both schemes.
//!
//! One line per part, mesh and size (tab-separated, header first): cells,
//! L2 and largest error with the corrected scheme, CG iterations and
//! correction passes, whether the correction converged (when not, the
//! errors are the best pass's), the solve's wall time, the two-point
//! scheme's L2 error, the mesh's worst non-orthogonality and skewness, and
//! (tets) its smallest dihedral angle and whether its surface was remeshed.
//! Then, on lines starting `#order`, each mesh's observed order of accuracy
//! (`-3 · d log e / d log cells` between the coarsest and finest sizes) and,
//! on lines starting `#match`, the dual's L2 error at each size against the
//! tets' at the same number of cells (interpolated log-log between sizes),
//! as a ratio (marked `extrapolated` outside the tets' range); both only
//! where the cells grew at least twice over the sizes (a surface faceted
//! finer than every size fixes the mesh). Lines starting `#same` compare
//! each dual with the tets it was built from: its cells, L2 error, CG
//! iterations and solve time as ratios to the tets'.
#![allow(
    clippy::unwrap_used,
    clippy::expect_used,
    clippy::print_stdout,
    clippy::print_stderr
)]

use std::f64::consts::PI;
use std::path::Path;
use std::time::Instant;

use mesher_core::diagnose::{Tolerances, check_part_pairs, diagnose, select_parts};
use mesher_core::mesh::FaceMesh;
use mesher_core::model::SurfaceModel;
use mesher_core::repair::repair;
use mesher_core::volume::{dual_gate, mesh_parts};
use mesher_core::{JobConfig, RecordLog};
use mesher_fvm::{PoissonResult, Polyhedra, Scheme, solve_polyhedra, solve_with};
use mesher_geom::Point3;
use mesher_io::parse_obj;
use mesher_synthetic::{Scene, Solid};

const SIZES: [f64; 4] = [0.08, 0.057, 0.04, 0.028];

/// One solved mesh.
struct Row {
    geometry: String,
    part: String,
    mesh: &'static str,
    size: f64,
    corrected: PoissonResult,
    two_point: PoissonResult,
    seconds: f64,
    non_orthogonality: f64,
    skewness: f64,
    /// Tets only.
    min_dihedral: Option<f64>,
    remeshed: Option<bool>,
}

/// The manufactured problem on a part's bounding box.
struct Problem {
    min: Point3,
    length: f64,
}

impl Problem {
    fn of(points: &[Point3]) -> Problem {
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        for p in points {
            for k in 0..3 {
                min[k] = min[k].min(p[k]);
                max[k] = max[k].max(p[k]);
            }
        }
        let length = (0..3).map(|k| max[k] - min[k]).fold(0.0, f64::max);
        Problem { min, length }
    }

    fn exact(&self, p: Point3) -> f64 {
        (0..3)
            .map(|k| libm::sin(PI * (p[k] - self.min[k]) / self.length))
            .product()
    }

    fn source(&self, p: Point3) -> f64 {
        3.0 * PI * PI / (self.length * self.length) * self.exact(p)
    }
}

fn solve_faces(
    points: &[Point3],
    faces: &FaceMesh,
    problem: &Problem,
) -> (PoissonResult, PoissonResult, f64) {
    let nodes: Vec<&[u32]> = faces.faces.iter().collect();
    let mesh = Polyhedra {
        points,
        faces: &nodes,
        owner: &faces.owner,
        neighbour: &faces.neighbour,
        cells: faces.cells,
    };
    let exact = |p: Point3| problem.exact(p);
    let source = |p: Point3| problem.source(p);
    let start = Instant::now();
    let corrected = solve_polyhedra(&mesh, &exact, &source, Scheme::Corrected).unwrap();
    let seconds = start.elapsed().as_secs_f64();
    let two_point = solve_polyhedra(&mesh, &exact, &source, Scheme::TwoPoint).unwrap();
    (corrected, two_point, seconds)
}

fn solve_tets(
    points: &[Point3],
    tets: &[[u32; 4]],
    problem: &Problem,
) -> (PoissonResult, PoissonResult, f64) {
    let exact = |p: Point3| problem.exact(p);
    let source = |p: Point3| problem.source(p);
    let start = Instant::now();
    let corrected = solve_with(points, tets, &exact, &source, Scheme::Corrected).unwrap();
    let seconds = start.elapsed().as_secs_f64();
    let two_point = solve_with(points, tets, &exact, &source, Scheme::TwoPoint).unwrap();
    (corrected, two_point, seconds)
}

/// Mesh `model` at relative size `size` and solve each part both ways.
fn compare(geometry: &str, model: &SurfaceModel, size: f64, graded: bool, rows: &mut Vec<Row>) {
    let config = JobConfig {
        element_size: size,
        uniform_size: !graded,
        ..JobConfig::default()
    };
    let mut log = RecordLog::new();
    let tol = Tolerances::default();
    let diagnosis = diagnose(model, &tol, &mut log).expect("diagnosis");
    let Some(selected) = select_parts(&diagnosis, &config, &mut log) else {
        eprintln!("{geometry}: no parts");
        return;
    };
    let mut overlay = diagnosis.overlay.clone();
    check_part_pairs(model, &diagnosis, &selected, &mut log, &mut overlay).expect("part check");
    let repaired = repair(model, &diagnosis, &selected, &tol, &mut log).expect("repair");
    let outcome = mesh_parts(model, &repaired, &config, &mut log).expect("meshing");
    for part in &outcome.meshed {
        let Some((_, summary)) = outcome.summaries.iter().find(|(i, _)| *i == part.part) else {
            continue;
        };
        let problem = Problem::of(&part.points);
        let (corrected, two_point, seconds) = solve_tets(&part.points, &part.tets, &problem);
        let name = format!("{}:{:?}", part.name, part.kernel);
        rows.push(Row {
            geometry: geometry.to_owned(),
            part: name.clone(),
            mesh: "tet",
            size,
            corrected,
            two_point,
            seconds,
            non_orthogonality: summary.max_non_orthogonality_degrees,
            skewness: summary.max_skewness,
            min_dihedral: Some(summary.min_dihedral_degrees),
            remeshed: Some(summary.remeshed),
        });
        let dual = dual_gate(part, &mut log);
        match (&dual.dual, dual.summary.accepted) {
            (Some(d), true) => {
                let (corrected, two_point, seconds) = solve_faces(&d.points, &d.faces, &problem);
                rows.push(Row {
                    geometry: geometry.to_owned(),
                    part: name,
                    mesh: "dual",
                    size,
                    corrected,
                    two_point,
                    seconds,
                    non_orthogonality: dual.summary.max_non_orthogonality_degrees,
                    skewness: dual.summary.max_skewness,
                    min_dihedral: None,
                    remeshed: None,
                });
            }
            _ => eprintln!("{geometry} {name} at {size}: no accepted dual"),
        }
    }
}

fn print_row(r: &Row) {
    println!(
        "{}\t{}\t{}\t{}\t{}\t{:.4e}\t{:.4e}\t{}\t{}\t{}\t{:.3}\t{:.4e}\t{:.1}\t{:.3}\t{}\t{}",
        r.geometry,
        r.part,
        r.mesh,
        r.size,
        r.corrected.cells,
        r.corrected.l2_error,
        r.corrected.max_error,
        r.corrected.iterations,
        r.corrected.correction_passes,
        r.corrected.converged,
        r.seconds,
        r.two_point.l2_error,
        r.non_orthogonality,
        r.skewness,
        r.min_dihedral.map_or("-".to_owned(), |a| format!("{a:.1}")),
        r.remeshed.map_or("-".to_owned(), |b| b.to_string())
    );
}

/// `log e` at `log cells`, interpolated (or extrapolated at the ends)
/// between the two nearest of `series` (sorted by cells).
fn log_error_at(series: &[(f64, f64)], log_cells: f64) -> Option<f64> {
    if series.len() < 2 {
        return None;
    }
    let i = series
        .windows(2)
        .position(|w| log_cells <= w[1].0)
        .unwrap_or(series.len() - 2);
    let (a, b) = (series[i], series[i + 1]);
    let t = (log_cells - a.0) / (b.0 - a.0);
    Some(a.1 + t * (b.1 - a.1))
}

fn main() {
    let sizes: Vec<f64> = std::env::var("DUAL_SIZES").map_or(SIZES.to_vec(), |s| {
        s.split(',').map(|v| v.trim().parse().unwrap()).collect()
    });
    let graded = std::env::var_os("DUAL_GRADED").is_some();
    let mut inputs: Vec<(String, Vec<u8>)> = vec![
        (
            "cube".to_owned(),
            Scene::single(Solid::unit_cube()).to_obj().into_bytes(),
        ),
        (
            "icosphere".to_owned(),
            Scene::single(Solid::icosphere(1)).to_obj().into_bytes(),
        ),
        (
            "torus".to_owned(),
            Scene::single(Solid::torus(2.0, 0.75, 12, 6))
                .to_obj()
                .into_bytes(),
        ),
    ];
    if std::env::var_os("DUAL_FINE").is_some() {
        // Faceted finer than the sizes: its surface is remeshed, and at 0.028
        // the tets' correction diverges (a skewed pair near the surface).
        inputs.push((
            "icosphere_fine".to_owned(),
            Scene::single(Solid::icosphere(4)).to_obj().into_bytes(),
        ));
    }
    for arg in std::env::args().skip(1) {
        let path = Path::new(&arg);
        let stem = path
            .file_stem()
            .map_or(arg.clone(), |s| s.to_string_lossy().into_owned());
        // Files of one name (the suite's `<run>/input.obj`) by their folder.
        let id = if stem == "input" {
            path.parent()
                .and_then(Path::file_name)
                .map_or(stem.clone(), |d| d.to_string_lossy().into_owned())
        } else {
            stem
        };
        inputs.push((id, std::fs::read(path).expect("readable input")));
    }
    println!(
        "geometry\tpart\tmesh\tsize\tcells\tl2\tmax\titerations\tpasses\tconverged\tseconds\tl2_two_point\tmax_non_orthogonality\tmax_skewness\tmin_dihedral\tremeshed"
    );
    let mut rows = Vec::new();
    for (geometry, bytes) in &inputs {
        let model = parse_obj(bytes, &mut RecordLog::new(), &mut |_| {});
        for &size in &sizes {
            let first = rows.len();
            compare(geometry, &model, size, graded, &mut rows);
            for r in &rows[first..] {
                print_row(r);
            }
        }
    }

    // Observed orders and matched errors, per geometry, part and mesh.
    let mut keys: Vec<(String, String)> = Vec::new();
    for r in &rows {
        let key = (r.geometry.clone(), r.part.clone());
        if !keys.contains(&key) {
            keys.push(key);
        }
    }
    // The dual against the tets it was built from, size by size.
    for r in rows.iter().filter(|r| r.mesh == "dual") {
        if let Some(t) = rows.iter().find(|t| {
            t.mesh == "tet" && t.geometry == r.geometry && t.part == r.part && t.size == r.size
        }) {
            println!(
                "#same\t{}\t{}\t{}\t{:.3}\t{:.3}\t{:.3}\t{:.3}",
                r.geometry,
                r.part,
                r.size,
                r.corrected.cells as f64 / t.corrected.cells as f64,
                r.corrected.l2_error / t.corrected.l2_error,
                r.corrected.iterations as f64 / t.corrected.iterations as f64,
                r.seconds / t.seconds.max(1e-9)
            );
        }
    }
    for (geometry, part) in &keys {
        let series = |mesh: &str| -> Vec<(f64, f64)> {
            let mut s: Vec<(f64, f64)> = rows
                .iter()
                .filter(|r| &r.geometry == geometry && &r.part == part && r.mesh == mesh)
                .map(|r| {
                    (
                        libm::log(r.corrected.cells as f64),
                        libm::log(r.corrected.l2_error),
                    )
                })
                .collect();
            s.sort_by(|a, b| a.0.total_cmp(&b.0));
            s
        };
        let (tet, dual) = (series("tet"), series("dual"));
        for (mesh, s) in [("tet", &tet), ("dual", &dual)] {
            if let (Some(a), Some(b)) = (s.first(), s.last()) {
                // Orders only where the cells grew by at least twice.
                if b.0 - a.0 >= core::f64::consts::LN_2 {
                    println!(
                        "#order\t{geometry}\t{part}\t{mesh}\t{:.2}",
                        -3.0 * (b.1 - a.1) / (b.0 - a.0)
                    );
                } else {
                    println!("#order\t{geometry}\t{part}\t{mesh}\tn/a");
                }
            }
        }
        let refined = tet
            .first()
            .zip(tet.last())
            .is_some_and(|(a, b)| b.0 - a.0 >= core::f64::consts::LN_2);
        for &(c, e) in dual.iter().filter(|_| refined) {
            if let Some(t) = log_error_at(&tet, c) {
                let inside =
                    tet.first().is_some_and(|a| a.0 <= c) && tet.last().is_some_and(|b| c <= b.0);
                println!(
                    "#match\t{geometry}\t{part}\t{:.0}\t{:.3}\t{}",
                    libm::exp(c),
                    libm::exp(e - t),
                    if inside {
                        "interpolated"
                    } else {
                        "extrapolated"
                    }
                );
            }
        }
    }
}
