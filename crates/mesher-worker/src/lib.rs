//! The worker: runs one job and reports through [`WorkerMessage`]s. The binary
//! wraps [`run`] with the stdin/stdout protocol; keeping the logic here lets
//! tests drive it in-process too.
//!
//! Pipeline: parse, diagnose, select, then (unless `no_repair`) repair, the
//! surface gate, volume meshing (conforming Delaunay, with isosurface stuffing
//! as the fallback), the volume gate, under `cells` `dual` the polyhedral
//! dual and its gate, and the mesh files. Diagnosis runs if parsing
//! produced geometry; repair and meshing run on every selected part without a
//! fatal defect of its own.

use std::path::Path;

use mesher_core::diagnose::{Tolerances, check_part_pairs, diagnose, select_parts};
use mesher_core::mesh::{PolyMesh, VolumeMesh};
use mesher_core::model::SurfaceModel;
use mesher_core::protocol::{
    FEATURES_FILE, Job, LAYERS_FILE, MESH_EXODUS_FILE, MESH_FLUENT_FILE, MESH_FOAM_DIR,
    MESH_MESHB_FILE, MESH_MESHB_REFS_FILE, MESH_MSH_FILE, MESH_VTU_FILE, OVERLAY_FILE,
    REPAIRED_FILE, REPORT_FILE, WorkerMessage,
};
use mesher_core::repair::{RepairedPart, repair};
use mesher_core::volume::{MeshedPart, assemble, dual_mesh, mesh_parts};
use mesher_core::{
    Action, DefectCode, ExitStatus, Outcome, OutputFormat, Record, RecordLog, Report, Severity,
    Stage,
};
use mesher_io::exodus::{ExodusError, ExodusOptions, QaRecord, write_exodus, write_exodus_poly};

/// Run a job to completion, sending progress, records and the final result to
/// `emit`. Returns the exit code. Never panics on bad input.
pub fn run(job: &Job, emit: &mut dyn FnMut(&WorkerMessage)) -> i32 {
    let mut log = RecordLog::new();
    let mut report = Report::new(&job.input, job.config.clone());

    emit(&WorkerMessage::Progress {
        stage: Stage::Parse,
        fraction: 0.0,
    });
    let model = mesher_io::read_surface(Path::new(&job.input), &mut log, &mut |fraction| {
        emit(&WorkerMessage::Progress {
            stage: Stage::Parse,
            fraction,
        });
    });
    report.stages_run.push(Stage::Parse);
    report.input.stats = model.as_ref().map(SurfaceModel::stats);

    let mut files: Vec<(String, Vec<u8>)> = Vec::new();
    let mut internal_error = None;
    if let Some(model) = model.as_ref().filter(|_| !log.has_fatal()) {
        match process(job, model, &mut log, &mut report, emit) {
            Ok(outputs) => files = outputs,
            Err(message) => internal_error = Some(message),
        }
    }
    if let Some(message) = &internal_error {
        log.push(
            Record::new(DefectCode::MeshWorkerFailed, Stage::Worker)
                .measured("reason", "internal_error")
                .action(Action::Abort, Outcome::Applied)
                .hint(format!("internal error (a bug): {message}")),
        );
    }

    for record in log.records() {
        emit(&WorkerMessage::Record {
            record: Box::new(record.clone()),
        });
    }

    let report_path = write_outputs(
        job,
        &mut report,
        log,
        &files,
        internal_error.is_some(),
        emit,
    );
    let exit_code = report.summary.exit_code;
    emit(&WorkerMessage::Result {
        exit_code,
        report_path,
        report: Box::new(report),
    });
    exit_code
}

/// Diagnose, select parts, check selected pairs, then repair and gate.
/// Returns the files to write, or an internal-error message.
fn process(
    job: &Job,
    model: &SurfaceModel,
    log: &mut RecordLog,
    report: &mut Report,
    emit: &mut dyn FnMut(&WorkerMessage),
) -> Result<Vec<(String, Vec<u8>)>, String> {
    let tol = Tolerances::for_job(&job.config);
    emit(&WorkerMessage::Progress {
        stage: Stage::Diagnose,
        fraction: 0.0,
    });
    let diagnosis = diagnose(model, &tol, log).map_err(|e| e.0)?;
    report.stages_run.push(Stage::Diagnose);

    emit(&WorkerMessage::Progress {
        stage: Stage::Select,
        fraction: 0.0,
    });
    let selected = select_parts(&diagnosis, &job.config, log);
    report.stages_run.push(Stage::Select);
    let mut overlay = diagnosis.overlay.clone();
    if let Some(selected) = &selected {
        check_part_pairs(model, &diagnosis, selected, log, &mut overlay).map_err(|e| e.0)?;
    }
    report.parts = diagnosis.summaries(selected.as_deref().unwrap_or(&[]));

    let mut part_of = vec![0u32; model.triangles.len()];
    for (i, part) in diagnosis.parts.iter().enumerate() {
        for &t in &part.triangles {
            if let Some(slot) = part_of.get_mut(t as usize) {
                *slot = i as u32 + 1;
            }
        }
    }
    let mut files = vec![(
        OVERLAY_FILE.to_owned(),
        mesher_io::vtp::overlay_vtp(model, &part_of, &overlay).into_bytes(),
    )];

    let Some(selected) = selected.filter(|_| !job.config.no_repair) else {
        return Ok(files);
    };
    emit(&WorkerMessage::Progress {
        stage: Stage::Repair,
        fraction: 0.0,
    });
    let repaired = repair(model, &diagnosis, &selected, &tol, log).map_err(|e| e.0)?;
    report.stages_run.push(Stage::Repair);
    report.stages_run.push(Stage::SurfaceGate);

    emit(&WorkerMessage::Progress {
        stage: Stage::VolumeMesh,
        fraction: 0.0,
    });
    let mut meshes = mesh_parts(model, &repaired, &job.config, log).map_err(|e| e.0)?;
    // A part wrapped as the last resort (repair rung 3) has the wrap as its
    // repaired surface.
    let repaired: Vec<&RepairedPart> = repaired
        .iter()
        .map(|r| {
            meshes
                .wrapped
                .iter()
                .find(|w| w.part == r.part)
                .unwrap_or(r)
        })
        .collect();
    // The feature lines of each final surface.
    let features: Vec<mesher_core::features::PartFeatures> = repaired
        .iter()
        .map(|r| mesher_core::features::part_features(model, r, &job.config))
        .collect();
    let mut layers: Vec<(u32, mesher_core::join::PartJoin)> = Vec::new();
    // The joined cells, by part position, for the mesh files.
    let mut joined_cells: Vec<(usize, mesher_core::join::JoinedCells)> = Vec::new();
    for (r, f) in repaired.iter().zip(&features) {
        if let Some(p) = report.parts.get_mut(r.part) {
            p.repair = Some(r.summary);
            p.features = Some(f.summary(&r.points));
            let meshed = meshes.meshed.iter().any(|m| m.part == r.part);
            if let Some((j, cells)) =
                mesher_core::join::part_join_cells(model, r, &job.config, meshed, log)
            {
                p.layers = Some(j.layers.summary.clone());
                if let Some(c) = cells {
                    joined_cells.push((r.part, c));
                }
                layers.push((r.part as u32 + 1, j));
            }
        }
    }
    // The boundary-layer prisms and pyramids joined to the core's tets, for
    // inspection (the mesh files hold them too).
    let layers: Vec<(
        u32,
        &mesher_core::layers::PartLayerMesh,
        &mesher_core::join::Joined,
    )> = layers
        .iter()
        .filter_map(|(part, j)| j.joined.as_ref().map(|joined| (*part, &j.layers, joined)))
        .collect();
    if !layers.is_empty() {
        let parts: Vec<mesher_io::vtu::LayerPart<'_>> = layers
            .iter()
            .map(|&(part, m, joined)| {
                mesher_io::vtu::LayerPart::of_joined(
                    part,
                    joined,
                    &m.core.built,
                    &m.layers.face_allowed,
                )
            })
            .collect();
        files.push((
            LAYERS_FILE.to_owned(),
            mesher_io::vtu::vtu_layers_text(&parts).into_bytes(),
        ));
    }
    if !repaired.is_empty() {
        let causes: Vec<Vec<u8>> = features
            .iter()
            .map(mesher_core::features::PartFeatures::cause_codes)
            .collect();
        let lines: Vec<mesher_io::vtp::FeatureLines<'_>> = repaired
            .iter()
            .zip(&features)
            .zip(&causes)
            .map(|((r, f), c)| mesher_io::vtp::FeatureLines {
                part: r.part as u32 + 1,
                points: &r.points,
                segments: &f.features.segments,
                causes: c,
                curves: &f.curves,
            })
            .collect();
        files.push((
            FEATURES_FILE.to_owned(),
            mesher_io::vtp::features_vtp(&lines).into_bytes(),
        ));
    }
    if !repaired.is_empty() {
        let surfaces: Vec<mesher_io::NamedSurface<'_>> = repaired
            .iter()
            .map(|r| (r.name.as_str(), &r.points[..], &r.faces[..]))
            .collect();
        files.push((
            REPAIRED_FILE.to_owned(),
            mesher_io::write_obj(&surfaces).into_bytes(),
        ));
    }
    report.stages_run.push(Stage::VolumeMesh);
    report.stages_run.push(Stage::VolumeGate);
    report.attempts.extend(meshes.attempts.iter().cloned());
    for (i, summary) in &meshes.summaries {
        if let Some(p) = report.parts.get_mut(*i) {
            p.mesh = Some(summary.clone());
        }
    }
    if meshes.meshed.is_empty() {
        return Ok(files);
    }
    // A part with its layers joined is written as the joined cells.
    for (part, cells) in joined_cells {
        if let Some(m) = meshes.meshed.iter_mut().find(|m| m.part == part) {
            m.layers = Some(cells);
        }
    }
    let mesh = assemble(&meshes.meshed);
    let config = &job.config;
    // Milestone 21: under `cells` `dual`, the files hold each part's dual
    // where its gate accepts it (the tets otherwise, as polyhedra).
    let poly = if config.dual_cells() {
        let d = dual_mesh(&meshes.meshed, log)
            .map_err(|p| format!("the mesh has no face view: {p:?}"))?;
        for (i, summary) in d.summaries {
            if let Some(p) = report.parts.get_mut(i) {
                p.dual = Some(summary);
            }
        }
        Some(d.mesh)
    } else {
        None
    };
    report.stages_run.push(Stage::Emit);
    if let Some(poly) = &poly {
        write_poly(job, poly, &meshes.meshed, log, &mut files)?;
        return Ok(files);
    }
    if config.writes(OutputFormat::Gmsh) {
        files.push((
            MESH_MSH_FILE.to_owned(),
            mesher_io::msh::msh_text(&mesh).into_bytes(),
        ));
    }
    if config.writes(OutputFormat::Vtu) {
        files.push((
            MESH_VTU_FILE.to_owned(),
            mesher_io::vtu::vtu_text(&mesh).into_bytes(),
        ));
    }
    if config.writes(OutputFormat::Openfoam) {
        // A face on more than two cells is a bug: the volume gate rejects
        // such meshes.
        let case = mesher_io::foam::foam_files(&mesh, log)
            .map_err(|p| format!("the mesh has no face view: {p:?}"))?;
        files.extend(
            case.into_iter()
                .map(|(name, text)| (format!("{MESH_FOAM_DIR}/{name}"), text.into_bytes())),
        );
    }
    if config.writes(OutputFormat::Fluent) {
        let text = mesher_io::fluent::fluent_text(&mesh, log)
            .map_err(|p| format!("the mesh has no face view: {p:?}"))?;
        files.push((MESH_FLUENT_FILE.to_owned(), text.into_bytes()));
    }
    if config.writes(OutputFormat::Meshb) {
        let m = mesher_io::meshb::meshb(&mesh)
            .map_err(|p| format!("the mesh has no face view: {p:?}"))?;
        files.push((MESH_MESHB_FILE.to_owned(), m.bytes));
        files.push((MESH_MESHB_REFS_FILE.to_owned(), m.refs.into_bytes()));
    }
    if config.writes(OutputFormat::Exodus) {
        let mesh = mesher_core::volume::with_layer_tops(&meshes.meshed, mesh);
        write_mesh_exodus(job, Cells::Tets(&mesh), &meshes.meshed, log);
    }
    Ok(files)
}

/// The mesh files of a polyhedral mesh (`cells` `dual`): Exodus (`NFACED`),
/// VTU (`VTK_POLYHEDRON`), OpenFOAM and Fluent; Gmsh and `.meshb` hold no
/// polyhedra, so each one asked for is recorded (`OUT_FORMAT_UNSUPPORTED`):
/// information when the formats are the default set, a warning when they
/// were chosen.
fn write_poly(
    job: &Job,
    poly: &PolyMesh,
    parts: &[MeshedPart],
    log: &mut RecordLog,
    files: &mut Vec<(String, Vec<u8>)>,
) -> Result<(), String> {
    let config = &job.config;
    for format in OutputFormat::ALL {
        if !config.writes(format) || format.holds_polyhedra() {
            continue;
        }
        let severity = if OutputFormat::are_defaults(&config.formats) {
            Severity::Info
        } else {
            Severity::Warning
        };
        log.push(
            Record::new(DefectCode::OutFormatUnsupported, Stage::Emit)
                .severity(severity)
                .measured("format", format.as_str())
                .measured("cells", config.cells.as_str())
                .hint(format!(
                    "{} holds tetrahedra only, not the polyhedral dual; mesh with `cells` `tet` for it",
                    format.as_str()
                )),
        );
    }
    if config.writes(OutputFormat::Vtu) {
        files.push((
            MESH_VTU_FILE.to_owned(),
            mesher_io::vtu::vtu_poly_text(poly).into_bytes(),
        ));
    }
    if config.writes(OutputFormat::Openfoam) {
        let case = mesher_io::foam::case_files(&poly.points, &poly.faces, log)
            .map_err(|p| format!("the dual has no face view: {p:?}"))?;
        files.extend(
            case.into_iter()
                .map(|(name, text)| (format!("{MESH_FOAM_DIR}/{name}"), text.into_bytes())),
        );
    }
    if config.writes(OutputFormat::Fluent) {
        let text = mesher_io::fluent::text(&poly.points, &poly.faces, log)
            .map_err(|p| format!("the dual has no face view: {p:?}"))?;
        files.push((MESH_FLUENT_FILE.to_owned(), text.into_bytes()));
    }
    if config.writes(OutputFormat::Exodus) {
        write_mesh_exodus(job, Cells::Poly(poly), parts, log);
    }
    Ok(())
}

/// The cells `mesh.exo` holds.
enum Cells<'a> {
    Tets(&'a VolumeMesh),
    Poly(&'a PolyMesh),
}

/// Write `mesh.exo`, recording any failure.
fn write_mesh_exodus(job: &Job, cells: Cells<'_>, parts: &[MeshedPart], log: &mut RecordLog) {
    let dir = Path::new(&job.output_dir);
    let path = dir.join(MESH_EXODUS_FILE);
    let failed = |log: &mut RecordLog, why: String| {
        log.push(
            Record::new(DefectCode::OutWriteFailed, Stage::Emit)
                .measured("path", path.display().to_string())
                .action(Action::Abort, Outcome::Applied)
                .hint(why),
        );
    };
    if let Err(err) = std::fs::create_dir_all(dir) {
        failed(log, format!("could not create {}: {err}", dir.display()));
        return;
    }
    let mut info = vec![
        format!("input: {}", job.input),
        format!(
            "element size {} x part diagonal; max deviation {}",
            job.config.element_size, job.config.max_deviation
        ),
    ];
    info.extend(parts.iter().enumerate().map(|(b, p)| {
        let kernel = match p.kernel {
            mesher_core::Kernel::Delaunay => "conforming Delaunay",
            mesher_core::Kernel::Stuffing => "isosurface stuffing",
            mesher_core::Kernel::Exact => "exact constrained Delaunay",
        };
        match (&cells, &p.layers) {
            (Cells::Tets(_), Some(j)) => format!(
                "block {}: {} tets, {} prisms, {} pyramids (boundary layers joined to a {kernel} core)",
                p.name,
                j.tets.len(),
                j.wedges.len(),
                j.pyramids.len()
            ),
            (Cells::Tets(_), None) => format!("block {}: {} tets ({kernel})", p.name, p.tets.len()),
            (Cells::Poly(poly), _) => {
                let n = poly.faces.zones.get(b).map_or(0, |z| z.count);
                if let Some(j) = &p.layers {
                    format!(
                        "block {}: {n} polyhedra, {} tets, {} prisms and {} pyramids with boundary layers ({kernel} core; no dual)",
                        p.name,
                        j.tets.len(),
                        j.wedges.len(),
                        j.pyramids.len()
                    )
                } else if n == p.tets.len() {
                    format!(
                        "block {}: {n} tets as polyhedra ({kernel}; no dual)",
                        p.name
                    )
                } else {
                    format!(
                        "block {}: {n} polyhedra, the dual of {} tets ({kernel})",
                        p.name,
                        p.tets.len()
                    )
                }
            }
        }
    }));
    let options = ExodusOptions {
        title: format!("ExodusMesher mesh of {}", job.input),
        qa: vec![QaRecord {
            program: "ExodusMesher".into(),
            version: env!("CARGO_PKG_VERSION").into(),
            ..QaRecord::default()
        }],
        info,
    };
    let written = match cells {
        Cells::Tets(mesh) => write_exodus(&path, mesh, &options, log),
        Cells::Poly(poly) => write_exodus_poly(&path, poly, &options, log),
    };
    match written {
        Ok(()) | Err(ExodusError::Empty) => {}
        Err(ExodusError::Capacity { variable, bytes }) => {
            log.push(
                Record::new(DefectCode::ExoCapacityExceeded, Stage::Emit)
                    .measured("variable", variable)
                    .measured("bytes", bytes)
                    .threshold("max_variable_bytes", mesher_io::exodus::MAX_VARIABLE_BYTES)
                    .hint(
                        "the mesh is too large for the 64-bit-offset format; raise --element-size",
                    ),
            );
        }
        Err(ExodusError::Write(e)) => failed(log, format!("could not write the Exodus file: {e}")),
    }
}

/// Write auxiliary files, then finish and write the report. Any write failure
/// becomes an `OUT_WRITE_FAILED` record (streamed too); the report path is
/// `None` if the report itself could not be written.
fn write_outputs(
    job: &Job,
    report: &mut Report,
    mut log: RecordLog,
    files: &[(String, Vec<u8>)],
    internal_error: bool,
    emit: &mut dyn FnMut(&WorkerMessage),
) -> Option<String> {
    let dir = Path::new(&job.output_dir);
    let mut fail = |log: &mut RecordLog, path: &Path, err: &std::io::Error| {
        let record = Record::new(DefectCode::OutWriteFailed, Stage::Emit)
            .measured("path", path.display().to_string())
            .measured("io_error", err.kind().to_string())
            .action(Action::Abort, Outcome::Applied)
            .hint(format!("could not write {}: {err}", path.display()));
        if let Some(kept) = log.push(record) {
            emit(&WorkerMessage::Record {
                record: Box::new(kept.clone()),
            });
        }
    };
    let finish = |report: &mut Report, log: RecordLog| {
        report.finish(log);
        if internal_error {
            report.summary.exit_code = ExitStatus::InternalBug.code();
        }
    };

    if let Err(err) = std::fs::create_dir_all(dir) {
        fail(&mut log, dir, &err);
        finish(report, log);
        return None;
    }
    for (name, text) in files {
        let path = dir.join(name);
        let written = match path.parent() {
            Some(parent) if parent != dir => std::fs::create_dir_all(parent),
            _ => Ok(()),
        }
        .and_then(|()| std::fs::write(&path, text));
        if let Err(err) = written {
            fail(&mut log, &path, &err);
        }
    }
    let path = dir.join(REPORT_FILE);
    let mut finished = report.clone();
    finish(&mut finished, log.clone());
    match std::fs::write(&path, finished.to_json()) {
        Ok(()) => {
            *report = finished;
            Some(path.display().to_string())
        }
        Err(err) => {
            fail(&mut log, &path, &err);
            finish(report, log);
            None
        }
    }
}
