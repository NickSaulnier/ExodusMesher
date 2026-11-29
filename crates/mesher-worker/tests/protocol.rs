//! End-to-end tests of the worker binary: job on stdin, JSON lines on stdout,
//! `report.json` on disk.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::io::Write;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

use mesher_core::protocol::{Job, PROTOCOL_VERSION, WorkerMessage};
use mesher_core::{
    Action, DefectCode, JobConfig, Kernel, KernelChoice, Outcome, Report, Severity, Stage,
};

fn fixture(name: &str) -> String {
    PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../tests/fixtures/obj")
        .join(name)
        .display()
        .to_string()
}

struct Run {
    exit_code: i32,
    messages: Vec<WorkerMessage>,
    report_file: Option<Report>,
}

fn job_for(input: &str, out: &Path) -> Job {
    Job {
        input: input.to_owned(),
        output_dir: out.display().to_string(),
        config: JobConfig::default(),
    }
}

fn run_worker(input: &str, out: &Path) -> Run {
    run_job(&job_for(input, out), out)
}

fn run_job(job: &Job, out: &Path) -> Run {
    let mut child = Command::new(env!("CARGO_BIN_EXE_mesher-worker"))
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .unwrap();
    child
        .stdin
        .take()
        .unwrap()
        .write_all(serde_json::to_string(job).unwrap().as_bytes())
        .unwrap();
    let output = child.wait_with_output().unwrap();
    let stdout = String::from_utf8(output.stdout).unwrap();
    let messages = stdout
        .lines()
        .map(|l| WorkerMessage::from_line(l).unwrap_or_else(|e| panic!("bad line {l:?}: {e}")))
        .collect();
    let report_file = std::fs::read_to_string(out.join("report.json"))
        .ok()
        .map(|text| {
            validate(&text);
            serde_json::from_str(&text).unwrap()
        });
    Run {
        exit_code: output.status.code().unwrap(),
        messages,
        report_file,
    }
}

fn validate(report_json: &str) {
    let schema: serde_json::Value = serde_json::from_str(&Report::json_schema()).unwrap();
    let validator = jsonschema::validator_for(&schema).unwrap();
    let instance: serde_json::Value = serde_json::from_str(report_json).unwrap();
    let errors: Vec<String> = validator
        .iter_errors(&instance)
        .map(|e| e.to_string())
        .collect();
    assert!(errors.is_empty(), "report fails schema: {errors:?}");
}

fn result_of(run: &Run) -> (&Report, &Option<String>) {
    match run.messages.last() {
        Some(WorkerMessage::Result {
            report,
            report_path,
            exit_code,
        }) => {
            assert_eq!(*exit_code, run.exit_code);
            (report, report_path)
        }
        other => panic!("last message is not a result: {other:?}"),
    }
}

#[test]
fn clean_cube_is_meshed_conformally() {
    let dir = tempfile::tempdir().unwrap();
    let run = run_worker(&fixture("cube.obj"), dir.path());
    assert_eq!(run.exit_code, 0);
    assert!(matches!(
        run.messages.first(),
        Some(WorkerMessage::Started { protocol, .. }) if *protocol == PROTOCOL_VERSION
    ));
    let (report, path) = result_of(&run);
    assert!(path.is_some());
    assert_eq!(Some(report), run.report_file.as_ref());
    let stats = report.input.stats.as_ref().unwrap();
    assert_eq!(
        (stats.vertices, stats.polygons, stats.triangles),
        (8, 6, 12)
    );
}

#[test]
fn parse_defects_are_streamed_and_reported() {
    let dir = tempfile::tempdir().unwrap();
    let run = run_worker(&fixture("cube_parse_defects.obj"), dir.path());
    assert_eq!(run.exit_code, 10);
    let streamed: Vec<(DefectCode, Vec<u32>)> = run
        .messages
        .iter()
        .filter_map(|m| match m {
            WorkerMessage::Record { record } => {
                Some((record.code, record.location.obj_lines.clone()))
            }
            _ => None,
        })
        .collect();
    assert_eq!(
        streamed,
        vec![
            (DefectCode::ParseBadLine, vec![11]),
            (DefectCode::ParseUnsupportedElement, vec![19]),
            (DefectCode::ParseBadLine, vec![20]),
            (DefectCode::ParseBadIndex, vec![18]),
        ]
    );
    let report = run.report_file.unwrap();
    assert_eq!(report.records.len(), 4);
    assert_eq!(report.summary.warnings, 3);
    assert_eq!(report.summary.info, 1);
}

#[test]
fn multi_object_and_concave_crlf_inputs() {
    let dir = tempfile::tempdir().unwrap();
    let run = run_worker(&fixture("two_objects.obj"), dir.path());
    assert_eq!(run.exit_code, 0);
    let report = run.report_file.unwrap();
    let stats = report.input.stats.as_ref().unwrap();
    assert_eq!(stats.objects, vec!["left", "right"]);
    assert_eq!(stats.groups, vec!["left_shell"]);
    let parts: Vec<(&str, u64, bool)> = report
        .parts
        .iter()
        .map(|p| (p.name.as_str(), p.triangles, p.selected))
        .collect();
    assert_eq!(parts, vec![("left", 4, true), ("right", 4, true)]);
    assert_eq!(
        report.stages_run,
        vec![
            Stage::Parse,
            Stage::Diagnose,
            Stage::Select,
            Stage::Repair,
            Stage::SurfaceGate,
            Stage::VolumeMesh,
            Stage::VolumeGate,
            Stage::Emit
        ]
    );
    let meshed: Vec<bool> = report
        .parts
        .iter()
        .map(|p| p.mesh.as_ref().is_some_and(|m| m.accepted && m.tets > 0))
        .collect();
    assert_eq!(meshed, vec![true, true]);
    assert!(
        report
            .parts
            .iter()
            .all(|p| p.repair.is_some_and(|r| r.gate_passed))
    );

    // A single flat pentagon: parsed into 3 triangles, then diagnosed as an
    // open sheet, which is fatal for its part.
    let dir = tempfile::tempdir().unwrap();
    let run = run_worker(&fixture("concave_pentagon_crlf.obj"), dir.path());
    assert_eq!(run.exit_code, 30);
    let report = run.report_file.unwrap();
    assert_eq!(report.input.stats.unwrap().triangles, 3);
    let codes: Vec<DefectCode> = report.records.iter().map(|r| r.code).collect();
    assert_eq!(codes, vec![DefectCode::TopOpenSheet]);
    assert_eq!(report.records[0].location.faces, vec![0, 1, 2]);
}

#[test]
fn diagnosis_writes_an_overlay_and_honours_selection() {
    let dir = tempfile::tempdir().unwrap();
    let run = run_worker(&fixture("cube.obj"), dir.path());
    assert_eq!(run.exit_code, 0);
    let vtp = std::fs::read_to_string(dir.path().join("defects.vtp")).unwrap();
    assert!(vtp.contains(r#"NumberOfPoints="8""#) && vtp.contains(r#"NumberOfPolys="12""#));

    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("two_objects.obj"), dir.path());
    job.config.parts = vec!["right".into()];
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 0);
    let selected: Vec<bool> = run
        .report_file
        .unwrap()
        .parts
        .iter()
        .map(|p| p.selected)
        .collect();
    assert_eq!(selected, vec![false, true]);

    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("two_objects.obj"), dir.path());
    job.config.parts = vec!["middle".into()];
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 30);
    let report = run.report_file.unwrap();
    assert_eq!(report.records[0].code, DefectCode::PartEmptySelection);
}

#[test]
fn missing_input_is_a_fatal_report_not_a_crash() {
    let dir = tempfile::tempdir().unwrap();
    let run = run_worker(&fixture("does_not_exist.obj"), dir.path());
    assert_eq!(run.exit_code, 30);
    let report = run.report_file.unwrap();
    assert_eq!(report.records[0].code, DefectCode::ParseReadFailed);
    assert!(report.input.stats.is_none());
}

#[test]
fn unwritable_output_dir_is_reported_on_stdout() {
    let dir = tempfile::tempdir().unwrap();
    // A file where the output directory should be.
    let blocker = dir.path().join("blocker");
    std::fs::write(&blocker, b"").unwrap();
    let run = run_worker(&fixture("cube.obj"), &blocker.join("out"));
    assert_eq!(run.exit_code, 30);
    let (report, path) = result_of(&run);
    assert!(path.is_none());
    assert!(
        report
            .records
            .iter()
            .any(|r| r.code == DefectCode::OutWriteFailed)
    );
}

#[test]
fn reruns_are_byte_identical() {
    let a = tempfile::tempdir().unwrap();
    let b = tempfile::tempdir().unwrap();
    run_worker(&fixture("cube_parse_defects.obj"), a.path());
    run_worker(&fixture("cube_parse_defects.obj"), b.path());
    let read = |d: &Path| std::fs::read(d.join("report.json")).unwrap();
    assert_eq!(read(a.path()), read(b.path()));
}

#[test]
fn malformed_job_exits_70() {
    let mut child = Command::new(env!("CARGO_BIN_EXE_mesher-worker"))
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .spawn()
        .unwrap();
    child.stdin.take().unwrap().write_all(b"{not json").unwrap();
    assert_eq!(child.wait().unwrap().code(), Some(70));
}

#[test]
fn repair_writes_a_gated_surface_and_no_repair_stops_after_selection() {
    // A cube with one face missing: repaired by filling the hole.
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("holed.obj");
    let cube = std::fs::read_to_string(fixture("cube.obj")).unwrap();
    std::fs::write(
        &input,
        cube.replace(
            "f 5 6 7 8
",
            "",
        ),
    )
    .unwrap();
    let out = dir.path().join("out");
    let run = run_worker(&input.display().to_string(), &out);
    assert_eq!(run.exit_code, 10);
    let report = run.report_file.unwrap();
    let summary = report.parts[0].repair.unwrap();
    assert!(summary.gate_passed);
    assert_eq!((summary.faces_before, summary.faces_after), (10, 12));
    let filled = report
        .records
        .iter()
        .find(|r| r.stage == Stage::Repair && r.code == DefectCode::TopBoundaryEdge)
        .unwrap();
    assert_eq!(filled.outcome, Some(mesher_core::Outcome::Applied));
    let repaired = std::fs::read_to_string(out.join("repaired.obj")).unwrap();
    assert_eq!(repaired.lines().filter(|l| l.starts_with("f ")).count(), 12);

    // Lint mode: same findings, nothing repaired, no repaired surface.
    let out = dir.path().join("lint");
    let mut job = job_for(&input.display().to_string(), &out);
    job.config.no_repair = true;
    let run = run_job(&job, &out);
    assert_eq!(run.exit_code, 10);
    let report = run.report_file.unwrap();
    assert_eq!(
        report.stages_run,
        vec![Stage::Parse, Stage::Diagnose, Stage::Select]
    );
    assert!(report.parts[0].repair.is_none());
    assert!(report.records.iter().all(|r| r.stage != Stage::Repair));
    assert!(!out.join("repaired.obj").exists());
}

/// `--kernel exact`: the cube is tetrahedralized exactly, without
/// refinement; cubes sharing an edge (touching at duplicated vertices after
/// repair) are refused by it, and the rest of the ladder takes over, the
/// exact kernel's failure becoming a warning.
#[test]
fn exact_kernel_meshes_a_cube_and_falls_back_where_it_cannot() {
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cube.obj"), dir.path());
    job.config.kernel = KernelChoice::Exact;
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 0);
    let report = run.report_file.unwrap();
    let mesh = report.parts[0].mesh.clone().unwrap();
    assert!(mesh.accepted);
    assert_eq!(mesh.kernel, Kernel::Exact);
    // No refinement: a handful of tets, not thousands.
    assert!(mesh.tets < 50, "{} tets", mesh.tets);
    assert!((mesh.volume - 1.0).abs() < 1e-12, "volume {}", mesh.volume);
    assert_eq!(report.attempts.len(), 1);
    assert!(dir.path().join("mesh.exo").exists());

    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cubes_sharing_edge.obj"), dir.path());
    job.config.kernel = KernelChoice::Exact;
    let run = run_job(&job, dir.path());
    let report = run.report_file.unwrap();
    assert_eq!(report.attempts[0].kernel, Kernel::Exact);
    assert_eq!(
        report.attempts[0].outcome,
        mesher_core::AttemptOutcome::Failed
    );
    assert!(report.parts[0].mesh.as_ref().unwrap().accepted);
    let exact = report
        .records
        .iter()
        .find(|r| {
            r.code == DefectCode::MeshRecoveryFailed
                && r.measured.get("kernel").and_then(|k| k.as_str()) == Some("exact")
        })
        .unwrap();
    assert_eq!(exact.severity, Severity::Warning);
    assert_eq!(exact.outcome, Some(Outcome::Applied));
}

#[test]
fn only_the_chosen_formats_are_written() {
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cube.obj"), dir.path());
    job.config.formats = vec![mesher_core::OutputFormat::Vtu];
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 0);
    assert!(dir.path().join("mesh.vtu").exists());
    for file in ["mesh.exo", "mesh.msh"] {
        assert!(!dir.path().join(file).exists(), "{file} written");
    }
    let report = run.report_file.unwrap();
    assert_eq!(report.config.formats, vec![mesher_core::OutputFormat::Vtu]);
}

#[test]
fn an_openfoam_case_is_written_when_chosen() {
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cube.obj"), dir.path());
    job.config.formats = vec![mesher_core::OutputFormat::Openfoam];
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 0);
    let case = dir.path().join("openfoam");
    for file in [
        "constant/polyMesh/points",
        "constant/polyMesh/faces",
        "constant/polyMesh/owner",
        "constant/polyMesh/neighbour",
        "constant/polyMesh/boundary",
        "constant/polyMesh/cellZones",
        "system/controlDict",
    ] {
        assert!(case.join(file).exists(), "{file} missing");
    }
    for file in ["mesh.exo", "mesh.msh", "mesh.vtu"] {
        assert!(!dir.path().join(file).exists(), "{file} written");
    }
    // The owner file's note counts the cells the report does.
    let report = run.report_file.unwrap();
    let tets = report.parts[0].mesh.as_ref().unwrap().tets;
    let owner = std::fs::read_to_string(case.join("constant/polyMesh/owner")).unwrap();
    assert!(owner.contains(&format!("nCells:{tets} ")), "{owner:.400}");
}

/// The cube meshed to `.meshb`, then that file meshed again as an input: its
/// boundary triangles are the surface (its tetrahedra are read past), its
/// one reference a group.
#[test]
fn a_meshb_file_is_written_and_read_back_as_input() {
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cube.obj"), dir.path());
    job.config.formats = vec![mesher_core::OutputFormat::Meshb];
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 0);
    let meshb = dir.path().join("mesh.meshb");
    let bytes = std::fs::read(&meshb).unwrap();
    assert_eq!(&bytes[..8], &[1, 0, 0, 0, 2, 0, 0, 0]);
    let refs = std::fs::read_to_string(dir.path().join("mesh_refs.txt")).unwrap();
    assert!(refs.starts_with("tetrahedra 1 "), "{refs}");
    assert!(refs.contains("triangles 1 "), "{refs}");

    let again = tempfile::tempdir().unwrap();
    let run = run_worker(&meshb.display().to_string(), again.path());
    assert_eq!(run.exit_code, 0);
    let report = run.report_file.unwrap();
    assert_eq!(
        report.input.stats.as_ref().unwrap().groups,
        vec!["ref1".to_owned()]
    );
    assert_eq!(report.parts.len(), 1, "the groups are patches, not parts");
    assert!(report.parts[0].mesh.is_some());
    assert!(
        report
            .records
            .iter()
            .any(|r| r.code == mesher_core::DefectCode::ParseUnsupportedElement)
    );
}

#[test]
fn a_fluent_file_is_written_when_chosen() {
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cube.obj"), dir.path());
    job.config.formats = vec![
        mesher_core::OutputFormat::Fluent,
        mesher_core::OutputFormat::Gmsh,
    ];
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 0);
    // Beside Gmsh's mesh.msh, not over it.
    assert!(dir.path().join("mesh.msh").exists());
    let text = std::fs::read_to_string(dir.path().join("mesh_fluent.msh")).unwrap();
    let report = run.report_file.unwrap();
    let tets = report.parts[0].mesh.as_ref().unwrap().tets;
    assert!(
        text.contains(&format!("(12 (0 1 {tets:x} 0))")),
        "{text:.400}"
    );
}

/// Milestone 21 stage 4: `cells` `dual` writes each part's dual to the
/// formats that hold polyhedra, and records those that do not: a warning
/// when chosen, information under the default formats (the exit code stays
/// clean).
#[test]
fn layer_controls_are_summarized_and_unused_ones_recorded() {
    use mesher_core::LayerControl;
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cube.obj"), dir.path());
    let control = |part: &str| LayerControl {
        part: Some(part.to_owned()),
        group: None,
        layers: 4,
        growth: 1.25,
        first_height: Some(0.01),
        y_plus: None,
        reynolds: None,
        reference_length: None,
    };
    job.config.layers = vec![control("1"), control("nosuch")];
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 10, "the unused control is a warning");
    let report = run.report_file.unwrap();
    let p = &report.parts[0];
    let layers = p.layers.as_ref().unwrap();
    // The layers grow from the cube remeshed at the element size, every
    // face of it.
    assert!(layers.faces > p.triangles, "{layers:?}");
    assert_eq!(layers.controls.len(), 1);
    let c = &layers.controls[0];
    assert_eq!((c.control, c.layers, c.first_height), (1, 4, 0.01));
    assert!((c.total_height - 0.01 * (1.0 + 1.25 + 1.5625 + 1.953_125)).abs() < 1e-15);
    let ignored: Vec<_> = report
        .records
        .iter()
        .filter(|r| r.code == DefectCode::BlControlIgnored)
        .collect();
    assert_eq!(ignored.len(), 1);
    assert_eq!(ignored[0].measured["control"], 2);
    // The mesh files are the tet mesh, as without layers.
    assert!(dir.path().join("mesh.exo").exists());
    // The layers joined to the tet core, for inspection: every face's 4
    // layers (more prisms where Steiner points were carried down), and the
    // core's tets.
    assert!(layers.joined && layers.core_tets > 0, "{layers:?}");
    assert!(layers.prisms >= 4 * layers.faces, "{layers:?}");
    let vtu = std::fs::read_to_string(dir.path().join("layers.vtu")).unwrap();
    let cells = layers.prisms + layers.pyramids + layers.layer_tets + layers.core_tets;
    assert!(
        vtu.contains(&format!(r#"NumberOfCells="{cells}""#)),
        "{}",
        &vtu[..300]
    );
}

#[test]
fn the_dual_is_written_where_a_format_holds_polyhedra() {
    use mesher_core::{CellChoice, OutputFormat};
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("two_objects.obj"), dir.path());
    job.config.cells = CellChoice::Dual;
    job.config.formats = OutputFormat::ALL.to_vec();
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 10, "the unsupported formats are warnings");
    let report = run.report_file.unwrap();
    assert_eq!(report.config.cells, CellChoice::Dual);
    let mut cells = 0;
    for p in &report.parts {
        let d = p.dual.as_ref().unwrap();
        assert!(d.accepted, "{d:?}");
        assert!(d.cells > 0 && d.cells < p.mesh.as_ref().unwrap().tets);
        cells += d.cells;
    }
    for file in [
        "mesh.exo",
        "mesh.vtu",
        "mesh_fluent.msh",
        "openfoam/constant/polyMesh/faces",
    ] {
        assert!(dir.path().join(file).exists(), "{file} missing");
    }
    for file in ["mesh.msh", "mesh.meshb", "mesh_refs.txt"] {
        assert!(!dir.path().join(file).exists(), "{file} written");
    }
    let unsupported: Vec<(&str, Severity)> = report
        .records
        .iter()
        .filter(|r| r.code == DefectCode::OutFormatUnsupported)
        .map(|r| {
            let format = r.measured.get("format").and_then(|v| v.as_str()).unwrap();
            (format, r.severity)
        })
        .collect();
    assert_eq!(
        unsupported,
        [("gmsh", Severity::Warning), ("meshb", Severity::Warning)]
    );
    let owner =
        std::fs::read_to_string(dir.path().join("openfoam/constant/polyMesh/owner")).unwrap();
    assert!(owner.contains(&format!("nCells:{cells} ")), "{owner:.400}");
    let vtu = std::fs::read_to_string(dir.path().join("mesh.vtu")).unwrap();
    assert!(vtu.contains("Name=\"faceoffsets\""));
    let (ds, _) = netcdf3::FileReader::open(dir.path().join("mesh.exo"))
        .unwrap()
        .close();
    assert_eq!(ds.dim_size("num_elem"), Some(cells as usize));
    assert_eq!(
        ds.get_var_attr_as_string("facconn1", "elem_type"),
        Some("NFACED".into())
    );

    // The default formats: Gmsh's record is information.
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cube.obj"), dir.path());
    job.config.cells = CellChoice::Dual;
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 0);
    let report = run.report_file.unwrap();
    let records: Vec<_> = report
        .records
        .iter()
        .filter(|r| r.code == DefectCode::OutFormatUnsupported)
        .collect();
    assert_eq!(records.len(), 1);
    assert_eq!(records[0].severity, Severity::Info);
    assert!(dir.path().join("mesh.exo").exists() && !dir.path().join("mesh.msh").exists());
}

#[test]
fn cube_end_to_end_writes_a_valid_exodus_mesh() {
    let dir = tempfile::tempdir().unwrap();
    let run = run_worker(&fixture("cube.obj"), dir.path());
    assert_eq!(run.exit_code, 0);
    let report = run.report_file.unwrap();
    let mesh = report.parts[0].mesh.clone().unwrap();
    assert!(mesh.accepted && mesh.tets > 1000);
    assert_eq!(mesh.kernel, Kernel::Delaunay);
    assert!((mesh.volume - 1.0).abs() < 1e-12, "volume {}", mesh.volume);
    assert!(mesh.hausdorff_relative < 1e-12);
    assert!(mesh.min_dihedral_degrees >= 10.0 && mesh.max_dihedral_degrees <= 170.0);
    assert_eq!(mesh.dihedral_histogram.iter().sum::<u64>(), 6 * mesh.tets);
    assert_eq!(report.attempts.len(), 1);
    for file in ["mesh.exo", "mesh.msh", "mesh.vtu", "repaired.obj"] {
        assert!(dir.path().join(file).exists(), "{file} missing");
    }
    let exo = std::fs::read(dir.path().join("mesh.exo")).unwrap();
    assert_eq!(&exo[..4], b"CDF\x02", "64-bit-offset netCDF");

    // Its feature lines: the cube's 12 edges, 8 corners, in the report and
    // features.vtp.
    let features = report.parts[0].features.unwrap();
    assert_eq!(
        (features.edges, features.angle_edges, features.corners),
        (12, 12, 8)
    );
    assert!((features.length - 12.0).abs() < 1e-12);
    let vtp = std::fs::read_to_string(dir.path().join("features.vtp")).unwrap();
    assert!(vtp.contains(r#"NumberOfLines="12""#), "{vtp}");

    // Overrides: an edge smoothed, and a pair that is no edge (opposite
    // corners), which is reported and changes nothing.
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cube.obj"), dir.path());
    job.config.smooth_edges = vec![[1, 0]];
    job.config.feature_edges = vec![[0, 6]];
    let run = run_job(&job, dir.path());
    let report = run.report_file.unwrap();
    let features = report.parts[0].features.unwrap();
    assert_eq!((features.edges, features.smoothed_edges), (11, 1));
    let ignored: Vec<_> = report
        .records
        .iter()
        .filter(|r| r.code == DefectCode::FeatOverrideIgnored)
        .collect();
    assert_eq!(ignored.len(), 1, "{ignored:?}");
    assert_eq!(ignored[0].location.vertices, vec![0, 6]);
    assert_eq!(ignored[0].severity, Severity::Warning);

    // Strict mode on a clean cube: the conformal mesh is all it needs.
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cube.obj"), dir.path());
    job.config.strict = true;
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 0);
    assert!(dir.path().join("mesh.exo").exists());

    // Without strict, cubes sharing an edge (split apart by repair, so they
    // touch at duplicated vertices) fall back to stuffing ...
    let dir = tempfile::tempdir().unwrap();
    let run = run_worker(&fixture("cubes_sharing_edge.obj"), dir.path());
    assert_eq!(run.exit_code, 20);
    let report = run.report_file.unwrap();
    let mesh = report.parts[0].mesh.clone().unwrap();
    assert!(mesh.accepted);
    assert_eq!(mesh.kernel, Kernel::Stuffing);
    let failed = report
        .records
        .iter()
        .find(|r| r.code == DefectCode::MeshRecoveryFailed)
        .unwrap();
    assert_eq!(failed.severity, Severity::Warning);
    assert_eq!(failed.action, Some(Action::Fallback));
    assert_eq!(failed.outcome, Some(Outcome::Applied));

    // ... and strict mode refuses them.
    let dir = tempfile::tempdir().unwrap();
    let mut job = job_for(&fixture("cubes_sharing_edge.obj"), dir.path());
    job.config.strict = true;
    let run = run_job(&job, dir.path());
    assert_eq!(run.exit_code, 30);
    let report = run.report_file.unwrap();
    assert!(
        report
            .records
            .iter()
            .any(|r| r.code == DefectCode::MeshStrictUnmet)
    );
    assert!(!dir.path().join("mesh.exo").exists());
}
