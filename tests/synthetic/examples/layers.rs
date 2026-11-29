//! Boundary layers on real models (Milestone 22, stage 5).
//!
//!     cargo run --release -p mesher-synthetic --example layers -- <obj files>
//!
//! Each file goes through diagnosis and repair at the default settings (in
//! this process); every face of every repaired part then gets layers:
//! `LAYERS_N` of them (default 5), growing by `LAYERS_GROWTH` (1.2), the
//! first `LAYERS_FIRST` of the part's bounding-box diagonal (0.001). The
//! layers grow from the repaired surface as it is (not remeshed). One line
//! per part (tab-separated, header first): faces and columns, border and
//! corner columns, the worst lean, the columns reduced and the smallest
//! height ratio, prisms, faces full, with fewer layers and stopped, faces
//! lowered for the core's surface, pyramids, the core's triangles, the
//! `BL_` records by code, and the time. With `LAYERS_OUT=<dir>` each model's
//! prisms and pyramids are written there as `<model>.vtu`, and the core's
//! surface (Milestone 23) as `<model>_core.obj`. With `LAYERS_JOIN=1` the
//! layers grow from the surface remeshed at the element size and are joined
//! to the tet core (`mesher_core::join::part_join`): the line also says
//! whether they joined, the core's tets and the `BL_JOIN_FAILED` records,
//! and `<model>.vtu` holds the core's tets too.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::print_stdout)]

use std::fmt::Write as _;
use std::path::Path;
use std::time::Instant;

use mesher_core::diagnose::{Tolerances, check_part_pairs, diagnose, select_parts};
use mesher_core::join::{Joined, part_join};
use mesher_core::layers::part_layer_mesh;
use mesher_core::repair::repair;
use mesher_core::{DefectCode, JobConfig, LayerControl, RecordLog};
use mesher_geom::Aabb;
use mesher_io::read_obj;
use mesher_io::vtu::{LayerPart, vtu_layers_text};

fn env<T: std::str::FromStr>(name: &str, default: T) -> T {
    std::env::var(name)
        .ok()
        .and_then(|v| v.parse().ok())
        .unwrap_or(default)
}

fn main() {
    let layers: u32 = env("LAYERS_N", 5);
    let growth: f64 = env("LAYERS_GROWTH", 1.2);
    let first: f64 = env("LAYERS_FIRST", 0.001);
    let out = std::env::var_os("LAYERS_OUT");
    let join = std::env::var_os("LAYERS_JOIN").is_some_and(|v| v == "1");
    println!(
        "model\tpart\tfaces\tcolumns\tborder\tcorners\tworst_lean\treduced\tsmallest_ratio\tprisms\tfull\tfewer\tstopped\tlowered\tpyramids\tcore_faces\treduced_records\tcollision_records\tjoined\tcore_tets\tsteiner\tconed\tpyramids_tets\tjoin_records\tseconds"
    );
    for arg in std::env::args().skip(1) {
        let path = Path::new(&arg);
        let id = path
            .file_stem()
            .map_or(arg.clone(), |s| s.to_string_lossy().into_owned());
        let mut log = RecordLog::new();
        let Some(model) = read_obj(path, &mut log, &mut |_| {}) else {
            println!("{id}\t-\tunreadable");
            continue;
        };
        let base = JobConfig::default();
        let Ok(diagnosis) = diagnose(&model, &Tolerances::default(), &mut log) else {
            println!("{id}\t-\tdiagnosis failed");
            continue;
        };
        let Some(selected) = select_parts(&diagnosis, &base, &mut log) else {
            println!("{id}\t-\tno parts");
            continue;
        };
        let mut overlay = diagnosis.overlay.clone();
        if check_part_pairs(&model, &diagnosis, &selected, &mut log, &mut overlay).is_err() {
            println!("{id}\t-\tpart check failed");
            continue;
        }
        let Ok(repaired) = repair(
            &model,
            &diagnosis,
            &selected,
            &Tolerances::default(),
            &mut log,
        ) else {
            println!("{id}\t-\trepair failed");
            continue;
        };
        let mut built = Vec::new();
        for r in &repaired {
            let diagonal = Aabb::of_points(&r.points).diagonal();
            let config = JobConfig {
                layers: vec![LayerControl {
                    part: Some(r.name.clone()),
                    group: None,
                    layers,
                    growth,
                    first_height: Some(first * diagonal),
                    y_plus: None,
                    reynolds: None,
                    reference_length: None,
                }],
                ..JobConfig::default()
            };
            let mut records = RecordLog::new();
            let start = Instant::now();
            let (m, cells) = if join {
                let Some(pj) = part_join(&model, r, &config, &mut records) else {
                    println!("{id}\t{}\tno layers", r.name);
                    continue;
                };
                let joined = pj
                    .joined
                    .unwrap_or_else(|| Joined::of_layers(&pj.layers.core));
                (pj.layers, joined)
            } else {
                let Some(m) = part_layer_mesh(&model, r, &config, &mut records) else {
                    println!("{id}\t{}\tno layers", r.name);
                    continue;
                };
                let joined = Joined::of_layers(&m.core);
                (m, joined)
            };
            let seconds = start.elapsed().as_secs_f64();
            if std::env::var_os("LAYERS_DEBUG").is_some() {
                for x in records
                    .records()
                    .iter()
                    .filter(|x| x.code == DefectCode::BlJoinFailed)
                {
                    eprintln!("{id}: {:?}", x.measured);
                }
            }
            let s = &m.summary;
            let count =
                |code: DefectCode| records.records().iter().filter(|x| x.code == code).count();
            println!(
                "{id}\t{}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{:.3}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}/{}\t{}\t{seconds:.2}",
                r.name,
                s.faces,
                s.vertices,
                s.border_columns,
                s.corner_columns,
                s.worst_lean_degrees,
                s.reduced_columns,
                s.smallest_height_ratio,
                s.prisms,
                s.full_faces,
                s.fewer_layer_faces,
                s.stopped_faces,
                s.lowered_faces,
                s.pyramids,
                s.core_faces,
                count(DefectCode::BlLayersReduced),
                count(DefectCode::BlCollision),
                s.joined,
                s.core_tets,
                s.steiner_points,
                s.coned_cells,
                s.pyramids,
                s.layer_tets,
                count(DefectCode::BlJoinFailed),
            );
            built.push((r.part as u32 + 1, m, cells));
        }
        if let Some(dir) = &out {
            let parts: Vec<LayerPart<'_>> = built
                .iter()
                .map(|(part, m, cells)| {
                    LayerPart::of_joined(*part, cells, &m.core.built, &m.layers.face_allowed)
                })
                .collect();
            std::fs::create_dir_all(dir).unwrap();
            let file = Path::new(dir).join(format!("{id}.vtu"));
            std::fs::write(&file, vtu_layers_text(&parts)).unwrap();
            // The core's surface of each part, one object each.
            let mut obj = String::new();
            let mut base = 1usize;
            for (part, m, _) in &built {
                let _ = writeln!(obj, "o part{part}");
                for p in &m.core.points {
                    let _ = writeln!(obj, "v {} {} {}", p[0], p[1], p[2]);
                }
                for t in &m.core.triangles {
                    let [a, b, c] = t.map(|v| v as usize + base);
                    let _ = writeln!(obj, "f {a} {b} {c}");
                }
                base += m.core.points.len();
            }
            std::fs::write(Path::new(dir).join(format!("{id}_core.obj")), obj).unwrap();
        }
    }
}
