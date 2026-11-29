//! Report types, exit codes and the worker protocol shared by every ExodusMesher
//! crate. Later milestones add parts, diagnosis, repair, gates and sizing here.

pub mod diagnose;
pub mod dual;
pub mod exit;
pub mod features;
pub mod join;
pub mod layers;
pub mod mesh;
pub mod model;
pub mod overlay;
pub mod project;
pub mod protocol;
pub mod remedy;
pub mod repair;
pub mod report;
pub mod sizes;
pub mod survival;
pub mod volume;

pub use exit::ExitStatus;
/// Timing scopes, for profiling builds (the `profile` feature).
#[doc(hidden)]
pub use mesher_tet::prof;
pub use report::{
    Action, Attempt, AttemptOutcome, CellChoice, DefectCode, InputInfo, InputStats, JobConfig,
    Kernel, KernelChoice, LayerControl, Location, MeshSummary, Outcome, OutputFormat, PartSource,
    PartSummary, QualityMeasure, Record, RecordLog, RepairSummary, Report, Severity, SizeControl,
    Stage, Summary, WorstCell,
};
