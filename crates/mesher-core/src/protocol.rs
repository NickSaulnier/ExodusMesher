//! The worker protocol: the job goes to the worker as one JSON document on stdin,
//! and the worker answers with JSON lines on stdout, one [`WorkerMessage`] each.

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};

use crate::report::{JobConfig, Record, Report, Stage};

pub const PROTOCOL_VERSION: u32 = 1;

/// Name of the report file the worker writes into the job's output directory.
pub const REPORT_FILE: &str = "report.json";

/// Name of the defect overlay the worker writes after diagnosis.
pub const OVERLAY_FILE: &str = "defects.vtp";

/// Name of the repaired surface the worker writes after repair.
pub const REPAIRED_FILE: &str = "repaired.obj";

/// Name of the feature lines of the repaired surfaces.
pub const FEATURES_FILE: &str = "features.vtp";

/// Name of the boundary-layer prisms (Milestone 22), for inspection.
pub const LAYERS_FILE: &str = "layers.vtu";

/// Names of the volume mesh files.
pub const MESH_EXODUS_FILE: &str = "mesh.exo";
pub const MESH_MSH_FILE: &str = "mesh.msh";
pub const MESH_VTU_FILE: &str = "mesh.vtu";
/// The OpenFOAM case directory (`constant/polyMesh/`, `system/controlDict`).
pub const MESH_FOAM_DIR: &str = "openfoam";
/// The Fluent mesh file (beside Gmsh's `mesh.msh`).
pub const MESH_FLUENT_FILE: &str = "mesh_fluent.msh";
/// The libMeshb binary mesh, and what its references are.
pub const MESH_MESHB_FILE: &str = "mesh.meshb";
pub const MESH_MESHB_REFS_FILE: &str = "mesh_refs.txt";

/// Environment variable that makes the worker fail on purpose (`panic`,
/// `hang`, or `alloc`: allocate up to 1 GiB), so tests can exercise the
/// front ends' failure handling, timeout and memory cap.
pub const TEST_FAULT_ENV: &str = "MESHER_TEST_FAULT";

/// One meshing job.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Job {
    /// Path of the input surface (.obj, or .meshb by its extension), as the user gave it.
    pub input: String,
    /// Directory the worker writes `report.json` and meshes into; created if missing.
    pub output_dir: String,
    #[serde(default)]
    pub config: JobConfig,
}

/// One line of worker stdout.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "type", rename_all = "snake_case")]
pub enum WorkerMessage {
    Started {
        protocol: u32,
        worker_version: String,
    },
    Progress {
        stage: Stage,
        /// Fraction of the stage done, in `[0, 1]`.
        fraction: f64,
    },
    Record {
        record: Box<Record>,
    },
    Result {
        exit_code: i32,
        /// Path of the written report, or `None` if writing it failed (the
        /// report then carries an `OUT_WRITE_FAILED` record).
        report_path: Option<String>,
        report: Box<Report>,
    },
}

impl WorkerMessage {
    /// Serialize as a single protocol line (no trailing newline).
    #[must_use]
    pub fn to_line(&self) -> String {
        // Serializing these plain data types cannot fail: no maps with non-string
        // keys, no fallible Serialize impls.
        serde_json::to_string(self).unwrap_or_default()
    }

    /// Parse one protocol line.
    pub fn from_line(line: &str) -> Result<WorkerMessage, serde_json::Error> {
        serde_json::from_str(line)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::report::{DefectCode, Record};

    #[test]
    fn messages_round_trip_as_tagged_lines() {
        let messages = [
            WorkerMessage::Started {
                protocol: PROTOCOL_VERSION,
                worker_version: "0.1.0".into(),
            },
            WorkerMessage::Progress {
                stage: Stage::Parse,
                fraction: 0.5,
            },
            WorkerMessage::Record {
                record: Box::new(Record::new(DefectCode::ParseBadLine, Stage::Parse).line(3)),
            },
        ];
        for m in messages {
            let line = m.to_line();
            assert!(!line.contains('\n'));
            assert_eq!(WorkerMessage::from_line(&line).ok(), Some(m));
        }
        let progress = WorkerMessage::Progress {
            stage: Stage::Parse,
            fraction: 1.0,
        };
        assert!(progress.to_line().starts_with(r#"{"type":"progress""#));
    }

    #[test]
    fn job_rejects_unknown_fields() {
        let ok = r#"{"input":"a.obj","output_dir":"out"}"#;
        assert!(serde_json::from_str::<Job>(ok).is_ok());
        let bad = r#"{"input":"a.obj","output_dir":"out","bogus":1}"#;
        assert!(serde_json::from_str::<Job>(bad).is_err());
    }
}
