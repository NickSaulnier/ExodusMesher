//! The structured report: defect codes, records, attempts and the run summary.
//!
//! Every finding is a [`Record`] with a stable [`DefectCode`]. The code list here
//! and the taxonomy table in `PLAN.md` must stay identical; a test enforces it.

use std::collections::BTreeMap;

use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::Value;

use crate::exit::ExitStatus;
use crate::remedy::{self, Remedy};

/// Version of the `report.json` layout. Bump on any breaking change.
pub const SCHEMA_VERSION: u32 = 1;

/// At most this many detailed records are kept per defect code and stage (so
/// a repair's or the surface gate's records stay when diagnosis has filled
/// its share of a code); the summary still counts every occurrence.
pub const MAX_RECORDS_PER_CODE: u64 = 100;

/// At most this many entries per location list.
pub const MAX_LOCATION_ITEMS: usize = 256;

#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum Severity {
    /// Noteworthy, no action needed.
    Info,
    /// Repaired automatically; output still valid.
    Warning,
    /// Blocks a stage; a fallback may still succeed.
    Error,
    /// No usable output possible.
    Fatal,
}

macro_rules! defect_codes {
    ($( $variant:ident = $name:literal, $severity:ident, $doc:literal; )*) => {
        /// Stable defect codes. Serialized as `SCREAMING_SNAKE_CASE` strings.
        #[derive(
            Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash,
            Serialize, Deserialize, JsonSchema,
        )]
        pub enum DefectCode {
            $(
                #[doc = $doc]
                #[serde(rename = $name)]
                $variant,
            )*
        }

        impl DefectCode {
            /// Every code, in taxonomy order.
            pub const ALL: &'static [DefectCode] = &[$(DefectCode::$variant,)*];

            /// The code as it appears in reports and `PLAN.md`.
            #[must_use]
            pub fn as_str(self) -> &'static str {
                match self { $(DefectCode::$variant => $name,)* }
            }

            /// Severity when the default action applies.
            #[must_use]
            pub fn default_severity(self) -> Severity {
                match self { $(DefectCode::$variant => Severity::$severity,)* }
            }

            /// One-line meaning, as in the taxonomy table.
            #[must_use]
            pub fn description(self) -> &'static str {
                match self { $(DefectCode::$variant => $doc,)* }
            }
        }
    };
}

defect_codes! {
    ParseBadLine = "PARSE_BAD_LINE", Warning, "Malformed or non-numeric OBJ line, or a .meshb vertex that is not finite";
    ParseBadIndex = "PARSE_BAD_INDEX", Warning, "Face references a missing vertex";
    ParseReadFailed = "PARSE_READ_FAILED", Fatal, "Input file cannot be opened or read";
    ParseProjectInvalid = "PARSE_PROJECT_INVALID", Fatal, "Project file cannot be read or is not a valid project";
    ParseNoGeometry = "PARSE_NO_GEOMETRY", Fatal, "No faces survive parsing";
    ParseFormatInvalid = "PARSE_FORMAT_INVALID", Error, "A binary input file (.meshb) is malformed or truncated";
    ParseUnsupportedElement = "PARSE_UNSUPPORTED_ELEMENT", Info, "Lines, points, curves or surfaces in the OBJ file, or elements other than triangles in a .meshb file";
    ParsePolygonFallback = "PARSE_POLYGON_FALLBACK", Warning, "Polygon could not be ear-clipped and was fan-triangulated";
    PartEmptySelection = "PART_EMPTY_SELECTION", Fatal, "No parts selected, or a named part does not exist";
    PartOverlap = "PART_OVERLAP", Error, "Two selected parts intersect";
    PartSharedInterface = "PART_SHARED_INTERFACE", Info, "Two selected parts touch along a surface";
    GeoDuplicateVertex = "GEO_DUPLICATE_VERTEX", Warning, "Vertices closer than tolerance";
    GeoDegenerateFace = "GEO_DEGENERATE_FACE", Warning, "Zero-area or collinear face";
    GeoDuplicateFace = "GEO_DUPLICATE_FACE", Warning, "Same face listed twice";
    TopBoundaryEdge = "TOP_BOUNDARY_EDGE", Warning, "Hole: edge with one adjacent face";
    TopNonmanifoldEdge = "TOP_NONMANIFOLD_EDGE", Warning, "Edge shared by three or more faces";
    TopNonmanifoldVertex = "TOP_NONMANIFOLD_VERTEX", Warning, "Vertex joining separate fans";
    TopInconsistentOrientation = "TOP_INCONSISTENT_ORIENTATION", Warning, "Neighbouring faces disagree on winding";
    TopInvertedShell = "TOP_INVERTED_SHELL", Warning, "Shell with negative signed volume";
    TopOpenSheet = "TOP_OPEN_SHEET", Fatal, "Surface encloses no volume";
    IntSelfIntersection = "INT_SELF_INTERSECTION", Error, "Faces of one shell intersect";
    IntShellOverlap = "INT_SHELL_OVERLAP", Error, "Two shells of one part intersect";
    QualSliverFace = "QUAL_SLIVER_FACE", Warning, "Minimum angle below threshold";
    QualSuspectScale = "QUAL_SUSPECT_SCALE", Info, "Bounding box suggests wrong units";
    FeatOverrideIgnored = "FEAT_OVERRIDE_IGNORED", Warning, "A feature or smooth edge override took no effect";
    SizeControlIgnored = "SIZE_CONTROL_IGNORED", Warning, "A size control took no effect";
    BlControlIgnored = "BL_CONTROL_IGNORED", Warning, "A boundary-layer control took no effect";
    BlLayersReduced = "BL_LAYERS_REDUCED", Warning, "Boundary layers are thinner than asked where they do not fit";
    BlCollision = "BL_COLLISION", Warning, "A boundary layer would collide or invert, so its face stops below it";
    BlJoinFailed = "BL_JOIN_FAILED", Warning, "Boundary layers could not be joined to the tet core where they were built";
    BlInvertedPrism = "BL_INVERTED_PRISM", Warning, "A cell of the joined boundary layers is inverted, so the part keeps no layers";
    MeshRecoveryFailed = "MESH_RECOVERY_FAILED", Error, "Constrained Delaunay could not recover a facet";
    MeshBudgetExceeded = "MESH_BUDGET_EXCEEDED", Error, "Steiner-point or element budget hit";
    GeoCapacityExceeded = "GEO_CAPACITY_EXCEEDED", Fatal, "Part too large for 32-bit vertex and face indices";
    RepairGuardExceeded = "REPAIR_GUARD_EXCEEDED", Error, "A repair changed the shell count or enclosed volume beyond its limit";
    MeshStrictUnmet = "MESH_STRICT_UNMET", Error, "--strict was given but no conformal mesh could be produced";
    MeshWorkerFailed = "MESH_WORKER_FAILED", Error, "Worker panicked, timed out or ran out of memory";
    MeshRoundingRepaired = "MESH_ROUNDING_REPAIRED", Warning, "A tet that rounding to f64 turned over or flattened was untangled";
    MeshRoundingFailed = "MESH_ROUNDING_FAILED", Error, "Tets that rounding to f64 turned over or flattened could not be untangled";
    VolInvertedTet = "VOL_INVERTED_TET", Error, "Tetrahedron with non-positive volume";
    VolNonmanifold = "VOL_NONMANIFOLD", Error, "Mesh face held by more than two tets, or by two on the same side";
    VolLowQuality = "VOL_LOW_QUALITY", Warning, "Non-orthogonality, skewness or volume ratio out of bounds";
    VolBoundaryDeviation = "VOL_BOUNDARY_DEVIATION", Error, "Hausdorff distance to input over tolerance";
    VolGradation = "VOL_GRADATION", Warning, "Neighbouring cells' sizes differ beyond the gradation limit";
    VolDualInvalid = "VOL_DUAL_INVALID", Warning, "Polyhedral dual cells a solver cannot use (an inverted face pyramid), merged away or left";
    ExoNameTruncated = "EXO_NAME_TRUNCATED", Warning, "Part or set name over the Exodus limit";
    ExoCapacityExceeded = "EXO_CAPACITY_EXCEEDED", Error, "Mesh too large for the 64-bit-offset format";
    OutNameChanged = "OUT_NAME_CHANGED", Warning, "A part or patch name was changed to one the output format accepts";
    OutFormatUnsupported = "OUT_FORMAT_UNSUPPORTED", Warning, "A requested mesh format cannot hold the mesh's cells, so it was not written";
    OutWriteFailed = "OUT_WRITE_FAILED", Fatal, "An output file could not be written";
}

/// Pipeline stage that produced a record.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum Stage {
    Parse,
    Diagnose,
    Select,
    Repair,
    SurfaceGate,
    Sizing,
    VolumeMesh,
    VolumeGate,
    Emit,
    /// The worker process itself (crash, timeout, protocol failure).
    Worker,
}

/// What was done about a finding.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Action {
    SkipLine,
    DropFace,
    FanTriangulate,
    Remesh,
    Merge,
    Remove,
    FillHole,
    SplitEdge,
    DuplicateVertex,
    Reorient,
    Flip,
    Truncate,
    /// A name an output format cannot hold, written as one it can.
    Rename,
    Fallback,
    Abort,
    /// A tet rounding turned over, fixed by moving a constructed vertex
    /// within its rounding or by a flip.
    Untangle,
    /// Repair rung 2: a surface that intersects itself or whose shells
    /// overlap, cut along its intersections and replaced by the boundary of
    /// the solid it encloses.
    Resolve,
    /// Repair rung 3: a surface the gate still rejects (open, non-manifold,
    /// intersecting where rung 2 could not resolve it), replaced by a wrap:
    /// a closed, manifold, intersection-free surface at a small offset
    /// around it.
    Wrap,
}

/// Result of the action.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Outcome {
    /// The action was carried out.
    Applied,
    /// The action was attempted and did not succeed.
    Failed,
    /// Left for a later stage to decide.
    Deferred,
}

/// Where a finding is. `vertices` are 0-based indices into the parsed vertex
/// list and `faces` are 0-based indices into the triangulated face list (a
/// polygon with n corners becomes n - 2 consecutive triangles); `obj_lines` are
/// 1-based line numbers in the input file. Each list holds at most
/// [`MAX_LOCATION_ITEMS`] entries; a truncated list has its full length in the
/// record's `measured` map (`vertices_total`, `faces_total`, `obj_lines_total`).
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Location {
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub vertices: Vec<u32>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub faces: Vec<u32>,
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub obj_lines: Vec<u32>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub point: Option<[f64; 3]>,
}

impl Location {
    fn is_empty(&self) -> bool {
        self.vertices.is_empty()
            && self.faces.is_empty()
            && self.obj_lines.is_empty()
            && self.point.is_none()
    }
}

/// One finding.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Record {
    pub code: DefectCode,
    pub severity: Severity,
    pub stage: Stage,
    /// Part the finding belongs to, once parts exist.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub part: Option<String>,
    #[serde(default, skip_serializing_if = "Location::is_empty")]
    pub location: Location,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub measured: BTreeMap<String, Value>,
    #[serde(default, skip_serializing_if = "BTreeMap::is_empty")]
    pub threshold: BTreeMap<String, Value>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub action: Option<Action>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub outcome: Option<Outcome>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub hint: Option<String>,
    /// Settings changes to try next, best first (see the report reference);
    /// filled in when the report is finished.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub remedies: Vec<Remedy>,
}

impl Record {
    /// A record with the code's default severity and nothing else filled in.
    #[must_use]
    pub fn new(code: DefectCode, stage: Stage) -> Record {
        Record {
            code,
            severity: code.default_severity(),
            stage,
            part: None,
            location: Location::default(),
            measured: BTreeMap::new(),
            threshold: BTreeMap::new(),
            action: None,
            outcome: None,
            hint: None,
            remedies: Vec::new(),
        }
    }

    #[must_use]
    pub fn severity(mut self, severity: Severity) -> Record {
        self.severity = severity;
        self
    }

    #[must_use]
    pub fn line(mut self, obj_line: u32) -> Record {
        self.location.obj_lines.push(obj_line);
        self
    }

    #[must_use]
    pub fn vertices(mut self, vertices: impl IntoIterator<Item = u32>) -> Record {
        self.location.vertices.extend(vertices);
        self
    }

    #[must_use]
    pub fn face(mut self, face: u32) -> Record {
        self.location.faces.push(face);
        self
    }

    /// Set the face list (sorted, deduplicated, capped at [`MAX_LOCATION_ITEMS`]).
    #[must_use]
    pub fn faces(mut self, faces: impl IntoIterator<Item = u32>) -> Record {
        let (list, total) = capped(faces);
        if let Some(total) = total {
            self = self.measured("faces_total", total);
        }
        self.location.faces = list;
        self
    }

    /// Set the vertex list (sorted, deduplicated, capped).
    #[must_use]
    pub fn vertex_set(mut self, vertices: impl IntoIterator<Item = u32>) -> Record {
        let (list, total) = capped(vertices);
        if let Some(total) = total {
            self = self.measured("vertices_total", total);
        }
        self.location.vertices = list;
        self
    }

    /// Set the input-line list (sorted, deduplicated, capped; zeros dropped).
    #[must_use]
    pub fn lines(mut self, lines: impl IntoIterator<Item = u32>) -> Record {
        let (list, total) = capped(lines.into_iter().filter(|&l| l > 0));
        if let Some(total) = total {
            self = self.measured("obj_lines_total", total);
        }
        self.location.obj_lines = list;
        self
    }

    #[must_use]
    pub fn point(mut self, point: [f64; 3]) -> Record {
        self.location.point = Some(point);
        self
    }

    #[must_use]
    pub fn part(mut self, part: &str) -> Record {
        self.part = Some(part.to_owned());
        self
    }

    #[must_use]
    pub fn measured(mut self, key: &str, value: impl Into<Value>) -> Record {
        self.measured.insert(key.to_owned(), value.into());
        self
    }

    #[must_use]
    pub fn threshold(mut self, key: &str, value: impl Into<Value>) -> Record {
        self.threshold.insert(key.to_owned(), value.into());
        self
    }

    #[must_use]
    pub fn action(mut self, action: Action, outcome: Outcome) -> Record {
        self.action = Some(action);
        self.outcome = Some(outcome);
        self
    }

    #[must_use]
    pub fn hint(mut self, hint: impl Into<String>) -> Record {
        self.hint = Some(hint.into());
        self
    }
}

/// Sort, deduplicate and cap a list; the second value is the full length when
/// it was truncated.
fn capped(items: impl IntoIterator<Item = u32>) -> (Vec<u32>, Option<u64>) {
    let mut list: Vec<u32> = items.into_iter().collect();
    list.sort_unstable();
    list.dedup();
    let total = list.len();
    if total > MAX_LOCATION_ITEMS {
        list.truncate(MAX_LOCATION_ITEMS);
        (list, Some(total as u64))
    } else {
        (list, None)
    }
}

/// Collects records, keeping at most [`MAX_RECORDS_PER_CODE`] per code and
/// stage while counting every one.
#[derive(Debug, Clone, Default)]
pub struct RecordLog {
    records: Vec<Record>,
    by_code: BTreeMap<DefectCode, CodeCount>,
    /// Records kept per code and stage, for the cap.
    kept: BTreeMap<(DefectCode, Stage), u64>,
    severity_counts: BTreeMap<Severity, u64>,
    /// Errors per part, stage and code, kept or not, so a fallback that
    /// works around them can downgrade every one of them.
    part_errors: BTreeMap<(String, Stage, DefectCode), u64>,
}

/// The stages whose errors send a part down the fallback ladder: diagnosis,
/// repair and the surface gate keep it from the conformal kernel, and the
/// volume gate rejects a candidate mesh.
const LADDER_STAGES: [Stage; 4] = [
    Stage::Diagnose,
    Stage::Repair,
    Stage::SurfaceGate,
    Stage::VolumeGate,
];

impl RecordLog {
    #[must_use]
    pub fn new() -> RecordLog {
        RecordLog::default()
    }

    /// Count the record and keep it if its code is under the cap. Returns the
    /// kept record, so callers can stream it.
    pub fn push(&mut self, record: Record) -> Option<&Record> {
        *self.severity_counts.entry(record.severity).or_default() += 1;
        if let (Severity::Error, Some(part)) = (record.severity, &record.part) {
            *self
                .part_errors
                .entry((part.clone(), record.stage, record.code))
                .or_default() += 1;
        }
        let count = self.by_code.entry(record.code).or_default();
        count.total += 1;
        let kept = self.kept.entry((record.code, record.stage)).or_default();
        if *kept < MAX_RECORDS_PER_CODE {
            *kept += 1;
            count.reported += 1;
            self.records.push(record);
            self.records.last()
        } else {
            None
        }
    }

    #[must_use]
    pub fn records(&self) -> &[Record] {
        &self.records
    }

    #[must_use]
    pub fn count(&self, severity: Severity) -> u64 {
        self.severity_counts.get(&severity).copied().unwrap_or(0)
    }

    #[must_use]
    pub fn has_fatal(&self) -> bool {
        self.count(Severity::Fatal) > 0
    }

    /// The step that `part`'s findings were deferred to (`action`) has now
    /// been taken: each of its records with that action and outcome
    /// `deferred` becomes `applied`, keeping its severity. Returns how many.
    pub fn deferred_applied(&mut self, part: &str, action: Action) -> usize {
        let mut n = 0;
        for r in &mut self.records {
            if r.part.as_deref() == Some(part)
                && r.action == Some(action)
                && r.outcome == Some(Outcome::Deferred)
            {
                r.outcome = Some(Outcome::Applied);
                n += 1;
            }
        }
        n
    }

    /// A repair (`action`) dealt with `part`'s findings of the codes in
    /// `codes`: each of its errors with one of them, from diagnosis, repair
    /// or the surface gate, becomes a warning, and one left for later or
    /// with no action gets `action` / `applied`. Returns how many errors were
    /// downgraded, including those over the per-code cap.
    pub fn repaired(&mut self, part: &str, codes: &[DefectCode], action: Action) -> u64 {
        let mut moved = 0;
        self.part_errors.retain(|(p, stage, code), n| {
            if p == part && LADDER_STAGES.contains(stage) && codes.contains(code) {
                moved += *n;
                false
            } else {
                true
            }
        });
        for r in &mut self.records {
            if r.severity == Severity::Error
                && r.part.as_deref() == Some(part)
                && LADDER_STAGES.contains(&r.stage)
                && codes.contains(&r.code)
            {
                r.severity = Severity::Warning;
                if matches!(r.outcome, None | Some(Outcome::Deferred)) {
                    r.action = Some(action);
                    r.outcome = Some(Outcome::Applied);
                }
            }
        }
        let errors = self.severity_counts.entry(Severity::Error).or_default();
        *errors = errors.saturating_sub(moved);
        *self.severity_counts.entry(Severity::Warning).or_default() += moved;
        moved
    }

    /// A later step of the fallback ladder (`action`: `remesh` or `fallback`)
    /// meshed `part` and its mesh passed the volume gate, so the part's errors
    /// that sent it down the ladder were worked around: those from diagnosis,
    /// repair and the surface gate, and the volume gate's rejections of earlier
    /// candidates. Each becomes a warning, as a conformal failure that a
    /// fallback recovered does. A finding left for later, or with no action,
    /// gets `action` / `applied`; a repair that failed keeps its own action and
    /// outcome. `REPAIR_GUARD_EXCEEDED` stays an error: the fallback meshed the
    /// surface the guard objected to. Returns how many errors were downgraded,
    /// including those over the per-code cap.
    pub fn worked_around(&mut self, part: &str, action: Action) -> u64 {
        let keep = |code: DefectCode| code == DefectCode::RepairGuardExceeded;
        let mut moved = 0;
        self.part_errors.retain(|(p, stage, code), n| {
            if p == part && LADDER_STAGES.contains(stage) && !keep(*code) {
                moved += *n;
                false
            } else {
                true
            }
        });
        if moved == 0 {
            return 0;
        }
        for r in &mut self.records {
            if r.severity == Severity::Error
                && r.part.as_deref() == Some(part)
                && LADDER_STAGES.contains(&r.stage)
                && !keep(r.code)
            {
                r.severity = Severity::Warning;
                if matches!(r.outcome, None | Some(Outcome::Deferred)) {
                    r.action = Some(action);
                    r.outcome = Some(Outcome::Applied);
                }
            }
        }
        let errors = self.severity_counts.entry(Severity::Error).or_default();
        *errors = errors.saturating_sub(moved);
        *self.severity_counts.entry(Severity::Warning).or_default() += moved;
        moved
    }
}

/// Per-code totals in the summary.
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub struct CodeCount {
    /// Every occurrence found.
    pub total: u64,
    /// Occurrences with a detailed record in `records`.
    pub reported: u64,
}

/// Counts and the resulting exit code.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Summary {
    pub exit_code: i32,
    pub info: u64,
    pub warnings: u64,
    pub errors: u64,
    pub fatal: u64,
    pub by_code: BTreeMap<DefectCode, CodeCount>,
}

/// User-facing job settings (the policy flags). Recorded in the report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields, default)]
pub struct JobConfig {
    /// Names or indices of the parts to mesh; empty means all.
    pub parts: Vec<String>,
    /// Diagnose and report only.
    pub no_repair: bool,
    /// Conformal paths only; never use the stuffing fallback.
    pub strict: bool,
    /// Largest acceptable fallback deviation, relative to the part's bounding-box diagonal.
    pub max_deviation: f64,
    /// Target element size (the stuffing lattice spacing), relative to the
    /// part's bounding-box diagonal.
    pub element_size: f64,
    /// Skip the conformal kernel and mesh with stuffing only. Set by the
    /// client when a worker running the conformal kernel timed out or ran out
    /// of memory, for its one retry (`MESH_WORKER_FAILED`, fallback).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub stuffing_only: bool,
    /// Mesh at `element_size` everywhere, without the sizing field (which
    /// grades the size down to a quarter of it where the surface is curved
    /// or the part is thin).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub uniform_size: bool,
    /// Never remesh a part's surface (by default it is remeshed when its
    /// conformal mesh fails or its cells are beyond the quality limits).
    #[serde(skip_serializing_if = "std::ops::Not::not")]
    pub no_remesh: bool,
    /// The volume kernel tried first.
    #[serde(default, skip_serializing_if = "KernelChoice::is_default")]
    pub kernel: KernelChoice,
    /// The wrap's α (repair rung 3: openings narrower than about 2α are
    /// closed), relative to the element size.
    pub wrap_alpha: f64,
    /// The feature angle, degrees: edges where the surface turns by more
    /// than this are feature lines, which remeshing keeps and the report
    /// lists. Unset: 40° for remeshing and the report, 45° for the size
    /// field's curvature term; set, both use it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub feature_angle: Option<f64>,
    /// Edges made feature lines whatever the angle, each a pair of 0-based
    /// indices into the parsed vertex list (as in report locations).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub feature_edges: Vec<[u32; 2]>,
    /// Edges that are not feature lines although they turn by more than the
    /// feature angle, as pairs like `feature_edges` (a group boundary stays
    /// a feature line).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub smooth_edges: Vec<[u32; 2]>,
    /// Element sizes per part and per patch (OBJ group), overriding
    /// `element_size` there.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub sizes: Vec<SizeControl>,
    /// Boundary layers per part and per patch (OBJ group): only the faces a
    /// control names get layers.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub layers: Vec<LayerControl>,
    /// The mesh files written: by default Exodus II, Gmsh and VTU.
    #[serde(
        default = "OutputFormat::defaults",
        skip_serializing_if = "OutputFormat::are_defaults"
    )]
    pub formats: Vec<OutputFormat>,
    /// The cells written: tetrahedra, or the polyhedral dual of each part's
    /// tet mesh where its gate accepts it (Milestone 21, experimental).
    #[serde(default, skip_serializing_if = "CellChoice::is_default")]
    pub cells: CellChoice,
}

/// The cells of the mesh files (`cells`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum CellChoice {
    /// Tetrahedra.
    #[default]
    Tet,
    /// The median dual of each part's tet mesh, one polyhedron around each
    /// vertex (experimental). A part whose dual fails its gate keeps its
    /// tets, written as polyhedra of four faces (`VOL_DUAL_INVALID`). Gmsh
    /// and libMeshb hold no polyhedra and are not written
    /// (`OUT_FORMAT_UNSUPPORTED`).
    Dual,
}

impl CellChoice {
    #[must_use]
    pub fn is_default(&self) -> bool {
        *self == CellChoice::Tet
    }

    /// The name used on the command line and in the project file.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            CellChoice::Tet => "tet",
            CellChoice::Dual => "dual",
        }
    }
}

/// A mesh file format the worker writes.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum OutputFormat {
    /// Exodus II (`mesh.exo`): a `TETRA4` block per part (with boundary
    /// layers also `WEDGE6` and `PYRAMID5` blocks; with `cells` `dual`, an
    /// `NSIDED` face block and an `NFACED` element block), side sets.
    Exodus,
    /// Gmsh MSH 4.1 (`mesh.msh`): tetrahedra, and with boundary layers
    /// prisms and pyramids; no polyhedra.
    Gmsh,
    /// VTK unstructured grid (`mesh.vtu`).
    Vtu,
    /// An OpenFOAM case (`openfoam/`): an ASCII polyMesh with a patch per
    /// boundary patch and a cell zone per part. Not written by default.
    Openfoam,
    /// A Fluent mesh file (`mesh_fluent.msh`, ASCII): a cell zone per part,
    /// an interior face zone, a wall face zone per boundary patch. Not
    /// written by default.
    Fluent,
    /// A libMeshb binary file (`mesh.meshb`): tetrahedra (and with boundary
    /// layers prisms and pyramids) referenced by part, boundary triangles
    /// (and quads) by patch, with `mesh_refs.txt` naming each reference; no
    /// polyhedra. Not written by default.
    Meshb,
}

impl OutputFormat {
    /// Every format, in the order written.
    pub const ALL: [OutputFormat; 6] = [
        OutputFormat::Exodus,
        OutputFormat::Gmsh,
        OutputFormat::Vtu,
        OutputFormat::Openfoam,
        OutputFormat::Fluent,
        OutputFormat::Meshb,
    ];

    /// The formats written by default.
    #[must_use]
    pub fn defaults() -> Vec<OutputFormat> {
        vec![OutputFormat::Exodus, OutputFormat::Gmsh, OutputFormat::Vtu]
    }

    /// Whether `formats` is the default set, in any order.
    #[must_use]
    pub fn are_defaults(formats: &[OutputFormat]) -> bool {
        let mut f = formats.to_vec();
        f.sort_unstable();
        f.dedup();
        f == OutputFormat::defaults()
    }

    /// Whether the format can hold polyhedral cells (`cells` `dual`).
    #[must_use]
    pub fn holds_polyhedra(self) -> bool {
        !matches!(self, OutputFormat::Gmsh | OutputFormat::Meshb)
    }

    /// The name used on the command line and in the project file.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            OutputFormat::Exodus => "exodus",
            OutputFormat::Gmsh => "gmsh",
            OutputFormat::Vtu => "vtu",
            OutputFormat::Openfoam => "openfoam",
            OutputFormat::Fluent => "fluent",
            OutputFormat::Meshb => "meshb",
        }
    }
}

/// One size control (`[[settings.sizes]]` in the project file).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SizeControl {
    /// The part, by name or 1-based index; absent: every part.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub part: Option<String>,
    /// The OBJ group (patch); absent: the whole part.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    /// The element size, relative to the part's bounding-box diagonal. For a
    /// whole part it replaces `element_size` (the last such control listed
    /// wins); for a patch it is the size on its faces, graded from there,
    /// and only refines: it cannot exceed the part's size.
    pub element_size: f64,
}

/// One boundary-layer control (`[[settings.layers]]` in the project file):
/// prism layers grown from the faces it names into the meshed volume.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LayerControl {
    /// The part, by name or 1-based index; absent: every part.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub part: Option<String>,
    /// The OBJ group (patch); absent: every face of the part. Where controls
    /// overlap, the last one listed wins.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    /// The number of layers (at least 1).
    pub layers: u32,
    /// Each layer's height over the one below it (at least 1).
    #[serde(default = "LayerControl::default_growth")]
    pub growth: f64,
    /// The first layer's height, in model units. Give this or `y_plus`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub first_height: Option<f64>,
    /// A target y+ for the first cell, its height estimated from `reynolds`
    /// and `reference_length` (a turbulent flat plate's skin friction).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y_plus: Option<f64>,
    /// The flow's Reynolds number over `reference_length`, for `y_plus`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reynolds: Option<f64>,
    /// The length `reynolds` is based on, in model units, for `y_plus`.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub reference_length: Option<f64>,
}

impl LayerControl {
    /// The growth ratio when none is given.
    pub const DEFAULT_GROWTH: f64 = 1.2;

    fn default_growth() -> f64 {
        Self::DEFAULT_GROWTH
    }
}

/// The volume kernel tried first; the rest of the fallback ladder follows it.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum KernelChoice {
    /// The conforming Delaunay kernel, refined to the element size.
    #[default]
    Conformal,
    /// The exact constrained Delaunay kernel (`--kernel exact`): the input
    /// surface tetrahedralized exactly, then rounded to f64, without
    /// refinement; the conforming kernel and stuffing follow if it fails.
    Exact,
}

impl KernelChoice {
    #[must_use]
    pub fn is_default(&self) -> bool {
        *self == KernelChoice::Conformal
    }
}

impl Default for JobConfig {
    fn default() -> JobConfig {
        JobConfig {
            parts: Vec::new(),
            no_repair: false,
            strict: false,
            max_deviation: 0.05,
            element_size: 0.03,
            stuffing_only: false,
            uniform_size: false,
            no_remesh: false,
            kernel: KernelChoice::Conformal,
            wrap_alpha: 1.0,
            feature_angle: None,
            feature_edges: Vec::new(),
            smooth_edges: Vec::new(),
            sizes: Vec::new(),
            layers: Vec::new(),
            formats: OutputFormat::defaults(),
            cells: CellChoice::Tet,
        }
    }
}

impl JobConfig {
    /// Whether `format` is written.
    #[must_use]
    pub fn writes(&self, format: OutputFormat) -> bool {
        self.formats.contains(&format)
    }

    /// Whether the mesh files hold the polyhedral dual.
    #[must_use]
    pub fn dual_cells(&self) -> bool {
        self.cells == CellChoice::Dual
    }

    /// The remesher's feature angle, degrees.
    #[must_use]
    pub fn remesh_feature_degrees(&self) -> f64 {
        self.feature_angle.unwrap_or(40.0)
    }
}

/// Volume kernel used by a meshing attempt.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum Kernel {
    Delaunay,
    Stuffing,
    /// The exact constrained Delaunay kernel, rounded to f64.
    Exact,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum AttemptOutcome {
    Succeeded,
    Failed,
}

/// One meshing attempt, in the order tried.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Attempt {
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub part: Option<String>,
    pub kernel: Kernel,
    pub outcome: AttemptOutcome,
    /// The attempt meshed the remeshed surface, not the repaired one.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub remeshed: bool,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub stdout: String,
    #[serde(default, skip_serializing_if = "String::is_empty")]
    pub stderr: String,
}

/// What the parser found in the input.
#[derive(Debug, Clone, Default, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub struct InputStats {
    pub bytes: u64,
    pub lines: u64,
    pub vertices: u64,
    /// Faces as written in the file (polygons of any size).
    pub polygons: u64,
    /// Triangles after triangulating the polygons.
    pub triangles: u64,
    /// `o` names in order of first appearance.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub objects: Vec<String>,
    /// `g` names in order of first appearance.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub groups: Vec<String>,
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct InputInfo {
    /// The input path exactly as given.
    pub path: String,
    /// Absent when the file could not be read.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub stats: Option<InputStats>,
}

/// How a part was formed.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum PartSource {
    /// An `o` statement (faces before any `o` form the part `default`).
    Object,
    /// A `g` statement, in a file without `o` statements.
    Group,
    /// A connected component, in a file with neither; enclosed cavities join
    /// the component that contains them.
    Component,
}

/// One part, as the GUI part tree shows it.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct PartSummary {
    /// 1-based; `--parts` accepts this or the name.
    pub index: u32,
    pub name: String,
    pub source: PartSource,
    pub triangles: u64,
    /// Distinct vertices after merging duplicates.
    pub vertices: u64,
    /// Edge-connected surface pieces.
    pub shells: u64,
    /// Bounding box `[min, max]`.
    pub bounds: [[f64; 3]; 2],
    pub selected: bool,
    /// Present when the part was repaired.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub repair: Option<RepairSummary>,
    /// Present when a volume mesh was attempted.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub mesh: Option<MeshSummary>,
    /// Present when the polyhedral dual of the part's tet mesh was built.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub dual: Option<DualSummary>,
    /// The feature lines of the repaired surface (the final one: the wrap,
    /// for a wrapped part), present when the part was repaired.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub features: Option<FeatureSummary>,
    /// The boundary layers asked of the part's faces, present when a layer
    /// control covers some of them.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub layers: Option<LayersSummary>,
}

/// The boundary layers a part's controls ask for (Milestone 22).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct LayersSummary {
    /// Faces with layers, of the part's faces.
    pub faces: u64,
    /// Their vertices (the columns layers grow along).
    pub vertices: u64,
    /// Columns on the border of the faces with layers, kept on the faces
    /// beside them (on their plane, or the line two planes share).
    pub border_columns: u64,
    /// Of them, columns beside faces on more than two planes (a curved
    /// neighbour): kept on the plane of their average normal, so the layers'
    /// side faces only approximate those faces.
    pub curved_border_columns: u64,
    /// Columns with no direction leaning less than the limit (80 degrees)
    /// from every face with layers around them: sharp edges and corners the
    /// layers must split or stop at.
    pub corner_columns: u64,
    /// The largest angle between a column and the inward normal of a face
    /// it grows from, degrees.
    pub worst_lean_degrees: f64,
    /// Columns given less height than their control asks (in a narrow gap,
    /// a converging region, at a corner, or beside one of those); each
    /// cause is a `BL_LAYERS_REDUCED` record.
    pub reduced_columns: u64,
    /// The smallest share of its asked height a column is given (1 when
    /// none is reduced; 0 at a corner).
    pub smallest_height_ratio: f64,
    /// Prisms built (each face's layers, those it keeps).
    pub prisms: u64,
    /// Faces with all the layers their control asks for.
    pub full_faces: u64,
    /// Faces given fewer layers because a column of theirs has fewer (a
    /// corner's, or at a border with a control of fewer layers): a
    /// `BL_LAYERS_REDUCED` record (`fewer_layers`).
    pub fewer_layer_faces: u64,
    /// Faces stopped below what their columns allow, a prism of theirs
    /// invalid or crossing the surface or other layers: `BL_COLLISION`
    /// records.
    pub stopped_faces: u64,
    /// Faces given fewer layers than they were built with so that the
    /// core's surface is clean (Milestone 23): `BL_LAYERS_REDUCED` records
    /// (`lifted_face`, `invalid_cell`, `core_surface`).
    #[serde(default)]
    pub lowered_faces: u64,
    /// Faces some of whose corners keep fewer layers than they do (a
    /// column keeps the fewest of the faces around it), so the layers ramp
    /// down across them: a `BL_LAYERS_REDUCED` record (`ramp`).
    #[serde(default)]
    pub ramped_faces: u64,
    /// Pyramids and tets in the layers, where a face's columns keep
    /// different layers (above its lowest corner).
    #[serde(default)]
    pub pyramids: u64,
    #[serde(default)]
    pub layer_tets: u64,
    /// Triangles of the core's surface: the part's surface with every
    /// column vertex moved up its column.
    #[serde(default)]
    pub core_faces: u64,
    /// Whether the layers were joined to the tet core, so that the mesh
    /// files hold the joined cells in place of the part's tets: false when
    /// the join failed (`BL_JOIN_FAILED`) and the part keeps no layers.
    #[serde(default)]
    pub joined: bool,
    /// The core's tets, joined to the layers.
    #[serde(default)]
    pub core_tets: u64,
    /// Steiner points the core's mesh put on its surface over the layers
    /// (to recover it), each carried down to the wall in a column of its
    /// own, and the wall faces whose cells were cut for them, so that the
    /// join stays face to face.
    #[serde(default)]
    pub steiner_points: u64,
    #[serde(default)]
    pub coned_cells: u64,
    /// The joined mesh's quality, present when the layers joined
    /// (Milestone 23).
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub quality: Option<JoinedQuality>,
    /// Each control that covers some of the part's faces, in the order
    /// listed.
    pub controls: Vec<LayerPatch>,
}

/// The quality of a part's layers joined to its tet core (Milestone 23),
/// measured as `dual`'s, on the centres a solver computes, over every cell
/// (the layers' prisms, pyramids and tets, and the core's tets); a cell's
/// size is its longest edge, as for `mesh`.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct JoinedQuality {
    pub cells: u64,
    pub faces: u64,
    /// The cells' volume, as a solver computes it.
    pub volume: f64,
    /// As `mesh`'s, on interior faces.
    pub max_non_orthogonality_degrees: f64,
    pub mean_non_orthogonality_degrees: f64,
    pub max_skewness: f64,
    /// Over the faces of wall-adjacent cells, as `dual`'s.
    pub wall_max_non_orthogonality_degrees: f64,
    pub wall_max_skewness: f64,
    /// The largest skewness of a boundary face as `checkMesh` reports it,
    /// as `dual`'s.
    pub boundary_max_skewness: f64,
    /// The largest angle between a face's triangles (about its nodes'
    /// average) and the face: 0 when every quad is planar.
    pub max_flatness_degrees: f64,
    /// Largest ratio between face neighbours' longest edges, against
    /// `VOL_GRADATION`'s limit.
    pub max_size_ratio: f64,
    /// The layer top: the faces between a cell in the layers and a core
    /// tet, their non-orthogonality (largest and mean), skewness, and the
    /// volume jump across them (the larger cell's volume over the
    /// smaller's, largest and mean).
    pub top_faces: u64,
    pub top_max_non_orthogonality_degrees: f64,
    pub top_mean_non_orthogonality_degrees: f64,
    pub top_max_skewness: f64,
    pub top_max_volume_ratio: f64,
    pub top_mean_volume_ratio: f64,
    /// As `mesh`'s; `element` and `neighbour` are 1-based cell numbers in
    /// the part's joined block (the layers' tets, the core's tets, the
    /// prisms, the pyramids).
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub worst_cells: Vec<WorstCell>,
    /// The worst faces of the layer top: non-orthogonality, skewness and
    /// volume ratio.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub top_worst_cells: Vec<WorstCell>,
}

/// What one layer control asks of a part's faces.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct LayerPatch {
    /// The control's place in `layers` (1-based).
    pub control: u32,
    /// Its group; absent: the whole part.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub group: Option<String>,
    /// The faces it covers (where no later control does).
    pub faces: u64,
    pub layers: u32,
    pub growth: f64,
    /// The first layer's height, model units: as given, or from `y_plus`.
    pub first_height: f64,
    /// All the layers' height together, model units.
    pub total_height: f64,
    /// The y+ target the height was estimated from, if any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub y_plus: Option<f64>,
    /// The skin-friction coefficient the estimate used, if any.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub skin_friction: Option<f64>,
}

/// The feature lines of a part's surface: edges where it turns by more than
/// the feature angle, where OBJ groups meet, and those the user forced, as
/// the remesher keeps them. `features.vtp` holds the lines.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct FeatureSummary {
    /// The angle used, degrees.
    pub feature_angle_degrees: f64,
    /// Feature edges in all.
    pub edges: u64,
    /// Of them, edges turning by more than the angle.
    pub angle_edges: u64,
    /// Edges between faces of different OBJ groups (fill faces are a group
    /// of their own).
    pub group_edges: u64,
    /// Edges forced by `feature_edges`.
    pub forced_edges: u64,
    /// Edges `smooth_edges` turned smooth.
    pub smoothed_edges: u64,
    /// Feature vertices not on one smooth line (they never move).
    pub corners: u64,
    /// Chains of feature edges between corners (or closed loops).
    pub curves: u64,
    /// Total length of the feature edges, in model units.
    pub length: f64,
}

/// The volume mesh of one part and its quality.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct MeshSummary {
    pub kernel: Kernel,
    /// Whether the mesh passed the volume gate and was written.
    pub accepted: bool,
    pub tets: u64,
    pub nodes: u64,
    /// Points the kernel added (Delaunay: boundary and interior Steiner points).
    #[serde(default)]
    pub steiner_points: u64,
    /// Element size used (absolute): the largest target size.
    pub element_size: f64,
    /// Smallest target size (absolute), when the size was graded: the
    /// sizing field's for a conformal mesh, the surface cell size for graded
    /// stuffing.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub min_element_size: Option<f64>,
    /// The mesh conforms to the remeshed surface, not the repaired one (the
    /// conformal mesh of the repaired surface failed); its deviation from
    /// the repaired surface is `hausdorff`.
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub remeshed: bool,
    pub volume: f64,
    /// Signed volume enclosed by the repaired surface (for a surface that
    /// failed the gate, overlapping shells count their overlap twice).
    pub surface_volume: f64,
    pub min_dihedral_degrees: f64,
    pub max_dihedral_degrees: f64,
    /// Every dihedral angle (six per tet) in 10° bins from [0°, 10°) to [170°, 180°].
    #[serde(default)]
    pub dihedral_histogram: Vec<u64>,
    /// Finite-volume quality on interior faces: angle between face normal and
    /// centroid line, its mean, skewness, and neighbour volume ratio.
    #[serde(default)]
    pub max_non_orthogonality_degrees: f64,
    #[serde(default)]
    pub mean_non_orthogonality_degrees: f64,
    #[serde(default)]
    pub max_skewness: f64,
    #[serde(default)]
    pub max_volume_ratio: f64,
    /// Largest ratio between face neighbours' sizes (each cell's longest
    /// edge), against `VOL_GRADATION`'s limit.
    pub max_size_ratio: f64,
    /// Two-sided Hausdorff distance between the input surface and the mesh
    /// boundary (sampled at vertices and face centroids), absolute and
    /// relative to the part's bounding-box diagonal.
    pub hausdorff: f64,
    pub hausdorff_relative: f64,
    /// Where the worst cells are: the smallest dihedral angle, and the
    /// largest non-orthogonality and skewness over interior faces and,
    /// separately, over the faces of wall-adjacent cells.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub worst_cells: Vec<WorstCell>,
}

/// The polyhedral dual of a part's tet mesh (Milestone 21): one cell around
/// each vertex, invalid cells merged into neighbours. Its quality is
/// measured as `mesh`'s, on the centres a solver computes; there are no
/// dihedral angles, and a cell's size is the cube root of its volume.
#[derive(Debug, Clone, Default, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct DualSummary {
    /// Whether every cell is valid (closed, every face pyramid positive), so
    /// the dual is written in place of the tets.
    pub accepted: bool,
    pub cells: u64,
    pub faces: u64,
    pub nodes: u64,
    /// Merges of an invalid cell into a neighbour (each one cell fewer).
    pub merges: u64,
    /// Cells still invalid after merging.
    pub invalid_cells: u64,
    pub min_faces_per_cell: u64,
    pub max_faces_per_cell: u64,
    pub volume: f64,
    /// As `mesh`'s, on interior faces.
    pub max_non_orthogonality_degrees: f64,
    pub mean_non_orthogonality_degrees: f64,
    pub max_skewness: f64,
    pub max_volume_ratio: f64,
    pub max_size_ratio: f64,
    /// Over the faces of wall-adjacent cells (boundary faces by the line
    /// from the cell's centre to the face's; skewness on interior faces).
    pub wall_max_non_orthogonality_degrees: f64,
    pub wall_max_skewness: f64,
    /// The largest skewness of a boundary face as `checkMesh` reports it:
    /// the face centre's offset from the foot of the normal through the
    /// cell's centre, over the larger of the face's reach in that direction
    /// and two fifths of the centre's height above the face (as if the
    /// cell's mirror image lay beyond it). `checkMesh` fails a mesh over 4.
    pub boundary_max_skewness: f64,
    /// The largest angle between a face's triangles (about its nodes'
    /// average) and the face: 0 for planar faces.
    pub max_flatness_degrees: f64,
    /// As `mesh`'s; `element` and `neighbour` are 1-based cell numbers in
    /// the part's dual.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub worst_cells: Vec<WorstCell>,
}

/// A quality measure whose worst value is located.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum QualityMeasure {
    /// A cell's smallest dihedral angle, in degrees (the worst is smallest).
    MinDihedral,
    /// A face's angle between its normal and the line joining the cell
    /// centroids, in degrees (on the boundary, the line from the cell's
    /// centroid to the face's).
    NonOrthogonality,
    /// A face's distance from its centroid to where the centroid line
    /// crosses it, over the centroid distance.
    Skewness,
    /// The ratio of the sizes (longest edges) of a face's two cells.
    SizeRatio,
    /// The ratio of the volumes of a face's two cells (the larger's over
    /// the smaller's).
    VolumeRatio,
}

/// The worst cell or face for one measure.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct WorstCell {
    pub measure: QualityMeasure,
    /// Over the wall-adjacent cells only (cells with a boundary face; their
    /// boundary faces count for non-orthogonality).
    #[serde(default, skip_serializing_if = "std::ops::Not::not")]
    pub wall: bool,
    pub value: f64,
    /// The cell: its 1-based element number in the part's element block.
    /// For a face measure, the first of the face's two cells.
    pub element: u64,
    /// For an interior face, the cell across it.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub neighbour: Option<u64>,
    /// The cell's centroid, or the face's for a face measure.
    pub point: [f64; 3],
}

/// Face and vertex counts through repair, and the surface gate's verdict.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub struct RepairSummary {
    /// Triangles in the part as parsed.
    pub faces_before: u64,
    pub faces_after: u64,
    /// Vertices entering repair (after merging duplicates).
    pub vertices_before: u64,
    pub vertices_after: u64,
    pub gate_passed: bool,
    /// The highest repair rung that changed the surface: 1 for local fixes
    /// (or none), 2 when its intersections were resolved.
    #[serde(default = "rung_one")]
    pub rung: u8,
    /// Connected pieces of the surface (by shared vertices) and its Euler
    /// characteristic (vertices − edges + faces; 2 per sphere-like shell),
    /// entering repair and after it.
    #[serde(default)]
    pub components_before: u64,
    #[serde(default)]
    pub components_after: u64,
    #[serde(default)]
    pub euler_before: i64,
    #[serde(default)]
    pub euler_after: i64,
}

fn rung_one() -> u8 {
    1
}

#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct ToolInfo {
    pub name: String,
    pub version: String,
}

/// The complete `report.json`.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct Report {
    pub schema_version: u32,
    pub tool: ToolInfo,
    pub input: InputInfo,
    pub config: JobConfig,
    /// Stages that ran, in order.
    pub stages_run: Vec<Stage>,
    /// Parts found by diagnosis, in index order.
    #[serde(default, skip_serializing_if = "Vec::is_empty")]
    pub parts: Vec<PartSummary>,
    pub records: Vec<Record>,
    pub attempts: Vec<Attempt>,
    pub summary: Summary,
}

impl Report {
    /// An empty report for a job on `input_path`.
    #[must_use]
    pub fn new(input_path: &str, config: JobConfig) -> Report {
        Report {
            schema_version: SCHEMA_VERSION,
            tool: ToolInfo {
                name: "exodus-mesher".to_owned(),
                version: env!("CARGO_PKG_VERSION").to_owned(),
            },
            input: InputInfo {
                path: input_path.to_owned(),
                stats: None,
            },
            config,
            stages_run: Vec::new(),
            parts: Vec::new(),
            records: Vec::new(),
            attempts: Vec::new(),
            summary: Summary::default(),
        }
    }

    /// Move the log's records into the report and compute the summary and exit code.
    pub fn finish(&mut self, log: RecordLog) {
        let used_fallback = self
            .attempts
            .iter()
            .any(|a| a.kernel == Kernel::Stuffing && a.outcome == AttemptOutcome::Succeeded);
        let (info, warnings, errors, fatal) = (
            log.count(Severity::Info),
            log.count(Severity::Warning),
            log.count(Severity::Error),
            log.count(Severity::Fatal),
        );
        self.summary = Summary {
            exit_code: ExitStatus::from_counts(warnings, errors, fatal, used_fallback).code(),
            info,
            warnings,
            errors,
            fatal,
            by_code: log.by_code,
        };
        self.records = log.records;
        remedy::fill(&mut self.records, &self.config);
    }

    /// Put a record that does not come from this report's own run (the
    /// client's account of an earlier, failed worker run) at the front, and
    /// update the summary and exit code to match.
    pub fn prepend(&mut self, mut record: Record) {
        let coincident = record
            .part
            .as_ref()
            .is_some_and(|p| remedy::coincident_parts(&self.records).contains(p));
        record.remedies = remedy::suggest(&record, &self.config, coincident);
        let s = &mut self.summary;
        match record.severity {
            Severity::Info => s.info += 1,
            Severity::Warning => s.warnings += 1,
            Severity::Error => s.errors += 1,
            Severity::Fatal => s.fatal += 1,
        }
        let count = s.by_code.entry(record.code).or_default();
        count.total += 1;
        count.reported += 1;
        self.records.insert(0, record);
        let used_fallback = self
            .attempts
            .iter()
            .any(|a| a.kernel == Kernel::Stuffing && a.outcome == AttemptOutcome::Succeeded);
        let s = &self.summary;
        self.summary.exit_code =
            ExitStatus::from_counts(s.warnings, s.errors, s.fatal, used_fallback).code();
    }

    /// The settings of the job to run next: the first remedy that applies of
    /// the worst record at `min` severity or above ([`remedy::next_config`]).
    #[must_use]
    pub fn next_config(&self, min: Severity) -> Option<remedy::Next> {
        remedy::next_config(&self.records, &self.config, min)
    }

    /// Serialize as pretty JSON with a trailing newline. Deterministic: same
    /// report, same bytes.
    #[must_use]
    pub fn to_json(&self) -> String {
        let mut s = serde_json::to_string_pretty(self).unwrap_or_default();
        s.push('\n');
        s
    }

    /// The JSON schema of `report.json`, pretty-printed with a trailing newline.
    #[must_use]
    pub fn json_schema() -> String {
        let schema = schemars::schema_for!(Report);
        let mut s = serde_json::to_string_pretty(&schema).unwrap_or_default();
        s.push('\n');
        s
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn codes_serialize_as_their_names() {
        for &code in DefectCode::ALL {
            let json = serde_json::to_string(&code).unwrap();
            assert_eq!(json, format!("\"{}\"", code.as_str()));
            assert_eq!(serde_json::from_str::<DefectCode>(&json).unwrap(), code);
        }
    }

    #[test]
    fn log_caps_detail_but_counts_everything() {
        let mut log = RecordLog::new();
        for line in 0..250 {
            log.push(Record::new(DefectCode::ParseBadLine, Stage::Parse).line(line));
        }
        log.push(Record::new(DefectCode::ParseNoGeometry, Stage::Parse));
        let mut report = Report::new("x.obj", JobConfig::default());
        report.finish(log);
        assert_eq!(report.records.len() as u64, MAX_RECORDS_PER_CODE + 1);
        let bad = report.summary.by_code[&DefectCode::ParseBadLine];
        assert_eq!(bad.total, 250);
        assert_eq!(bad.reported, MAX_RECORDS_PER_CODE);
        assert_eq!(report.summary.warnings, 250);
        assert_eq!(report.summary.fatal, 1);
        assert_eq!(report.summary.exit_code, 30);
    }

    /// The cap is per code and stage: a later stage's records of a code stay
    /// when an earlier stage has used its share.
    #[test]
    fn log_caps_per_code_and_stage() {
        let mut log = RecordLog::new();
        for _ in 0..150 {
            log.push(Record::new(
                DefectCode::IntSelfIntersection,
                Stage::Diagnose,
            ));
        }
        log.push(Record::new(
            DefectCode::IntSelfIntersection,
            Stage::SurfaceGate,
        ));
        let gate = log
            .records()
            .iter()
            .filter(|r| r.stage == Stage::SurfaceGate)
            .count();
        assert_eq!(gate, 1);
        assert_eq!(log.records().len() as u64, MAX_RECORDS_PER_CODE + 1);
    }

    /// A part's surface errors become warnings once the fallback meshed it,
    /// including those over the per-code cap; other parts, other stages and
    /// the repair guard keep theirs.
    #[test]
    fn a_deferred_remesh_becomes_applied() {
        let mut log = RecordLog::new();
        for part in ["a", "b"] {
            log.push(
                Record::new(DefectCode::QualSliverFace, Stage::Diagnose)
                    .part(part)
                    .action(Action::Remesh, Outcome::Deferred),
            );
        }
        log.push(
            Record::new(DefectCode::IntSelfIntersection, Stage::Diagnose)
                .part("a")
                .action(Action::Fallback, Outcome::Deferred),
        );
        assert_eq!(log.deferred_applied("a", Action::Remesh), 1);
        assert_eq!(log.deferred_applied("a", Action::Remesh), 0);
        let outcome = |part: &str, code| {
            log.records()
                .iter()
                .find(|r| r.part.as_deref() == Some(part) && r.code == code)
                .and_then(|r| r.outcome)
        };
        assert_eq!(
            outcome("a", DefectCode::QualSliverFace),
            Some(Outcome::Applied)
        );
        assert_eq!(
            outcome("b", DefectCode::QualSliverFace),
            Some(Outcome::Deferred)
        );
        assert_eq!(
            outcome("a", DefectCode::IntSelfIntersection),
            Some(Outcome::Deferred)
        );
        assert_eq!(log.count(Severity::Warning), 2);
    }

    #[test]
    fn fallback_downgrades_the_errors_that_sent_a_part_there() {
        let mut log = RecordLog::new();
        for _ in 0..150 {
            log.push(
                Record::new(DefectCode::IntSelfIntersection, Stage::Diagnose)
                    .part("a")
                    .action(Action::Fallback, Outcome::Deferred),
            );
        }
        log.push(
            Record::new(DefectCode::TopNonmanifoldEdge, Stage::Repair)
                .severity(Severity::Error)
                .part("a")
                .action(Action::SplitEdge, Outcome::Failed),
        );
        log.push(
            Record::new(DefectCode::TopBoundaryEdge, Stage::SurfaceGate)
                .severity(Severity::Error)
                .part("a"),
        );
        log.push(Record::new(DefectCode::RepairGuardExceeded, Stage::Repair).part("a"));
        log.push(Record::new(DefectCode::IntSelfIntersection, Stage::Diagnose).part("b"));
        log.push(Record::new(DefectCode::PartOverlap, Stage::Select).part("a"));
        assert_eq!(log.count(Severity::Error), 155);

        log.push(Record::new(DefectCode::VolInvertedTet, Stage::VolumeGate).part("a"));
        assert_eq!(log.count(Severity::Error), 156);

        assert_eq!(log.worked_around("a", Action::Fallback), 153);
        assert_eq!(log.worked_around("a", Action::Fallback), 0);
        assert_eq!(log.count(Severity::Error), 3);
        assert_eq!(log.count(Severity::Warning), 153);
        let a = |code, stage| {
            log.records()
                .iter()
                .find(|r| r.part.as_deref() == Some("a") && r.code == code && r.stage == stage)
                .unwrap()
                .clone()
        };
        let diag = a(DefectCode::IntSelfIntersection, Stage::Diagnose);
        assert_eq!(diag.severity, Severity::Warning);
        assert_eq!(
            (diag.action, diag.outcome),
            (Some(Action::Fallback), Some(Outcome::Applied))
        );
        let split = a(DefectCode::TopNonmanifoldEdge, Stage::Repair);
        assert_eq!(split.severity, Severity::Warning);
        assert_eq!(split.outcome, Some(Outcome::Failed));
        let gate = a(DefectCode::TopBoundaryEdge, Stage::SurfaceGate);
        assert_eq!(gate.action, Some(Action::Fallback));
        assert_eq!(
            a(DefectCode::RepairGuardExceeded, Stage::Repair).severity,
            Severity::Error
        );
        assert_eq!(
            a(DefectCode::PartOverlap, Stage::Select).severity,
            Severity::Error
        );
    }

    #[test]
    fn report_round_trips() {
        let mut log = RecordLog::new();
        log.push(
            Record::new(DefectCode::TopNonmanifoldEdge, Stage::Diagnose)
                .severity(Severity::Error)
                .vertices([1042, 1043])
                .face(2201)
                .line(1088)
                .measured("incident_faces", 3)
                .threshold("max_incident_faces", 2)
                .action(Action::SplitEdge, Outcome::Failed)
                .hint("two touching parts"),
        );
        let mut report = Report::new("in.obj", JobConfig::default());
        report.finish(log);
        let json = report.to_json();
        let back: Report = serde_json::from_str(&json).unwrap();
        assert_eq!(back, report);
        assert_eq!(back.to_json(), json);
    }
}
