# The report (`report.json`)

Every run writes `report.json` to its output directory, whatever happens: a clean mesh, a repaired one, a fallback, or a failure with no mesh at all. It records every finding, every repair, every meshing attempt and the quality of every mesh written, so a script can decide what to do without reading the logs. The layout is versioned (`schema_version`, currently 1), and its JSON schema is [`schema/report.schema.json`](../schema/report.schema.json), also printed by `mesher schema`.

The same input and settings give a byte-identical report, from the command line, the GUI or Python. In Python (`mesher`, [docs/python.md](python.md)) the report is typed: each object below a frozen dataclass with the same field names, and each set of string values an enum whose members are the values in upper case (`Severity.FATAL`, `DefectCode.TOP_NONMANIFOLD_EDGE`).

## Top level

| Field | Contents |
| --- | --- |
| `schema_version` | Layout version; bumped on any breaking change |
| `tool` | `name` and `version` of the mesher |
| `input` | `path` as given, and `stats` (absent if the file could not be read): `bytes`, `lines`, `vertices`, `polygons` (faces as written), `triangles` (after triangulating polygons), `objects` and `groups` (names in order of appearance; a `.meshb` input has no objects or lines, and its groups are its triangles' references, `ref<k>`, which name patches, not parts) |
| `config` | The job's settings; see [Settings](#settings) |
| `stages_run` | Stages that ran, in order: `parse`, `diagnose`, `select`, `repair`, `surface_gate`, `volume_mesh`, `volume_gate`, `emit`; empty when the worker failed before reporting (its record has stage `worker`) |
| `parts` | One entry per part found, in index order; see [Parts](#parts) |
| `records` | The findings; see [Records](#records) |
| `attempts` | Every meshing attempt, in the order tried; see [Attempts](#attempts) |
| `summary` | Counts by severity and by code, and the exit code; see [Summary and exit code](#summary-and-exit-code) |

## Settings

`config` holds the settings the job ran with (the CLI flags or the project file's `[settings]`):

| Field | Meaning |
| --- | --- |
| `parts` | Names or 1-based indices of the parts to mesh; empty means all |
| `no_repair` | Diagnose and report only |
| `strict` | Conformal meshes only; never use the stuffing fallback |
| `max_deviation` | Largest acceptable distance between the mesh boundary and the surface, relative to the part's bounding-box diagonal (default 0.05) |
| `element_size` | Target element size, relative to the part's bounding-box diagonal (default 0.03): the largest size anywhere |
| `uniform_size` | Present (true) when the size was not graded |
| `no_remesh` | Present (true) when remeshing a part's surface was turned off |
| `wrap_alpha` | The wrap's α for repair rung 3, relative to `element_size` (default 1): openings narrower than about 2α are closed |
| `stuffing_only` | Present (true) when the client retried a worker that timed out or ran out of memory with the stuffing fallback only |
| `feature_angle` | Present when set (`--feature-angle`): the feature angle in degrees, between 0 and 180. Edges where the surface turns by more than it are feature lines, which remeshing keeps (their vertices move only along them, corners never) and `features` lists. Unset, remeshing and `features` use 40° and the size field's curvature term 45°; set, all use it |
| `feature_edges` | Present when set (project file only): edges made feature lines whatever the angle, each `[a, b]`, 0-based indices into the parsed vertex list as in record locations; every repaired edge between vertices that came from `a` and `b` counts. One that matches no edge of a selected part is `FEAT_OVERRIDE_IGNORED` |
| `sizes` | Present when set (project file only, `[[settings.sizes]]`): size controls, each with `element_size` (relative to the part's bounding-box diagonal, like `element_size`) and `part` (a name or 1-based index; absent: every part) and/or `group` (an OBJ group, the patch). A control with a part and no group sets that part's element size (the last listed wins); one with a group sets the size on that group's faces, graded away from them (it only refines: the floor of a quarter of the size moves down to it, and it cannot exceed the part's size). Under `uniform_size` only the patch sizes grade the field. One that takes no effect is `SIZE_CONTROL_IGNORED` |
| `layers` | Present when set (project file only, `[[settings.layers]]`): boundary-layer controls (Milestones 22 and 23: the layers are built, joined to the tet core, and the mesh files hold the joined cells; see [Boundary layers](#boundary-layers)). Each has `layers` (1 to 200), `growth` (each layer's height over the one below, at least 1; default 1.2), and the first layer's height as `first_height` (model units) or a `y_plus` target with the flow's `reynolds` number over `reference_length` (model units), from which the height is estimated (a turbulent flat plate: skin friction `Cf = (2 log10 Re - 0.65)^-2.3`, height `y+ L / (Re sqrt(Cf / 2))`); and `part` (a name or 1-based index; absent: every part) and/or `group` (an OBJ group, the patch). Layers go only on the faces a control names: a part's control covers all its faces, a group's control that group's faces (in the named part, or in every part); where controls overlap, the last listed wins. One that takes no effect is `BL_CONTROL_IGNORED` |
| `formats` | Present when not the default (`--formats`, or the project file): the mesh files written, of `exodus` (`mesh.exo`), `gmsh` (`mesh.msh`), `vtu` (`mesh.vtu`), `openfoam` (the case directory `openfoam/`), `fluent` (`mesh_fluent.msh`) and `meshb` (`mesh.meshb`, `mesh_refs.txt`). Default `exodus`, `gmsh` and `vtu` |
| `cells` | Present when not the default (`--cells`, or the project file): `dual` writes the polyhedral dual of each part's tet mesh (see [The polyhedral dual](#the-polyhedral-dual)) in place of its tets. Default `tet` |
| `smooth_edges` | Present when set (project file only): edges, as for `feature_edges`, that are not feature lines although they turn by more than the angle. A group boundary stays a feature line (`FEAT_OVERRIDE_IGNORED`) |

## Parts

Each part is an OBJ object (`o`), or in a file without objects an OBJ group (`g`), or in a file with neither a connected component (`source`: `object`, `group` or `component`).

| Field | Meaning |
| --- | --- |
| `index` | 1-based; `--parts` accepts it or the name |
| `name`, `source` | As above |
| `triangles`, `vertices` | After triangulating and merging duplicate vertices |
| `shells` | Edge-connected surface pieces |
| `bounds` | Bounding box `[min, max]` |
| `selected` | Whether the job meshed it |
| `repair` | `faces_before`, `faces_after`, `vertices_before`, `vertices_after`, and `gate_passed`: whether the repaired surface is a valid closed solid; `rung`: the highest repair rung that changed the surface (1 for local fixes or none, 2 when its intersections were resolved, 3 when it was wrapped as the last resort); `components_before`, `components_after`, `euler_before`, `euler_after`: the surface's connected pieces and Euler characteristic (vertices − edges + faces, 2 per sphere-like shell, 0 for a ring) entering repair and after it |
| `mesh` | Present when a volume mesh was attempted; see [Mesh quality](#mesh-quality) |
| `dual` | Present when the polyhedral dual of the part's tet mesh was built; see [The polyhedral dual](#the-polyhedral-dual) |
| `layers` | Present when a layer control covers some of the part's faces (of its surface remeshed at the element size, which the layers grow from; the repaired surface when no remeshing passes the gate): `faces` with layers and their `vertices` (the columns); how the columns' marching directions were found: `border_columns` (on the border of the faces with layers, kept on the faces beside them: on their plane, or the line two planes share), of them `curved_border_columns` (beside faces on more than two planes, a curved neighbour: kept on the plane of their average normal, so the layers' sides only approximate those faces), and `corner_columns` (no direction leans less than 80° from every face with layers around them: sharp edges and corners the layers will have to split or stop at); `worst_lean_degrees`, the largest angle between a column and the inward normal of a face it grows from; `reduced_columns`, the columns given less height than asked (each cause a `BL_LAYERS_REDUCED` record), and `smallest_height_ratio`, the smallest share of its asked height a column gets (1 with none reduced, 0 at a corner); `prisms` built, `full_faces` with all the layers their control asks for, `fewer_layer_faces` (fewer because a column of theirs has fewer) and `stopped_faces` (stopped by a `BL_COLLISION`); `lowered_faces` (given fewer layers than were built so that the core's surface is clean, `BL_LAYERS_REDUCED` records), `ramped_faces` (faces some of whose corners keep fewer layers than they do, `BL_LAYERS_REDUCED` `ramp`), `pyramids` and `layer_tets` (the cells in the layers above a face's lowest corner), `core_faces` (the triangles of the core's surface); `joined` (whether the layers were joined to the tet core; false with a `BL_JOIN_FAILED`), `core_tets` (the core's tets), `steiner_points` (points the core's mesh put on its surface over the layers, each carried down to the wall in a column of its own) and `coned_cells` (the wall faces whose cells were cut for them); `quality`, present when the layers joined: the joined mesh's quality as a finite-volume solver computes it, over every cell (`cells`, `faces`, `volume`; `max_non_orthogonality_degrees`, `mean_non_orthogonality_degrees` and `max_skewness` on interior faces, `wall_max_non_orthogonality_degrees`, `wall_max_skewness`, `boundary_max_skewness` and `max_flatness_degrees`, as the dual's; `max_size_ratio`, by the cells' longest edges, as the tets'), the layer top's (the faces between a cell in the layers and a core tet: `top_faces`, `top_max_non_orthogonality_degrees`, `top_mean_non_orthogonality_degrees`, `top_max_skewness`) and the volume jump across it (`top_max_volume_ratio` and `top_mean_volume_ratio`, the larger cell's volume over the smaller's), with `worst_cells` and `top_worst_cells` as the mesh's (`element` and `neighbour` 1-based in the part's joined cells: the layers' tets, the core's tets, the prisms, the pyramids; `measure` `volume_ratio` for the jump); see [Boundary layers](#boundary-layers); and per control that covers some, in the order listed, `control` (its 1-based place in `layers`), `group`, `faces` (where no later control covers them), `layers`, `growth`, `first_height` (model units: as given, or estimated from `y_plus`), `total_height` (all its layers together), and for a y+ target `y_plus` and the `skin_friction` coefficient the estimate used |
| `features` | Present when the part was repaired: the feature lines of its final surface (the wrap, for a wrapped part), as the remesher keeps them. `feature_angle_degrees` (the angle used); `edges` in all, of them `angle_edges` (turning by more than the angle, or with a degenerate face), `group_edges` (between faces of different OBJ groups; fill faces are a group of their own) and `forced_edges` (`feature_edges`); `smoothed_edges` (`smooth_edges` that took effect); `corners` (feature vertices not on one smooth line: never moved); `curves` (chains of feature edges between corners, or closed loops); `length` (total, in model units). The lines are in `features.vtp` |

## Records

A record is one finding:

```json
{
  "code": "TOP_NONMANIFOLD_EDGE",
  "severity": "error",
  "stage": "diagnose",
  "part": "body",
  "location": {
    "vertices": [1042, 1043],
    "faces": [2201, 2209, 3310],
    "obj_lines": [1088, 1096, 2197],
    "point": [0.412, -1.07, 3.3]
  },
  "measured": { "incident_faces": 3 },
  "threshold": { "max_incident_faces": 2 },
  "action": "split_edge",
  "outcome": "applied",
  "hint": "Three faces share this edge; likely two touching parts exported as one object."
}
```

| Field | Meaning |
| --- | --- |
| `code` | A stable defect code; see [Defect codes](#defect-codes) |
| `severity` | `info` (noteworthy, nothing to do), `warning` (repaired or worked around; the output is still valid), `error` (a stage failed; a fallback may still have succeeded), `fatal` (no usable output) |
| `stage` | The stage that found it |
| `part` | The part, once parts exist |
| `location` | Where it is: `vertices` (0-based indices into the parsed vertex list), `faces` (0-based indices into the triangulated face list; a polygon of n corners becomes n − 2 consecutive triangles), `obj_lines` (1-based lines of the input file), `point` (a position, when one stands for the finding). Each list holds at most 256 entries; a longer one keeps its full length in `measured` as `vertices_total`, `faces_total` or `obj_lines_total` |
| `measured`, `threshold` | What was measured, and the limit it was held against, by name |
| `action`, `outcome` | What was done (`skip_line`, `drop_face`, `fan_triangulate`, `remesh`, `merge`, `remove`, `fill_hole`, `split_edge`, `duplicate_vertex`, `reorient`, `flip`, `truncate`, `rename`, `fallback`, `abort`, `untangle`, `resolve`, `wrap`) and whether it was `applied`, `failed` or `deferred` to a later stage |
| `hint` | A sentence on what it means or what to try |
| `remedies` | Present when a settings change is known to help: what to try next, best first; see [Remedies](#remedies) |

At most 100 records are kept per code and stage (a repair's and the surface gate's records stay when diagnosis has used its share); `summary.by_code` still counts every occurrence. A finding is never repaired without a record.

The same records are in `defects.vtp` (open it in ParaView beside the mesh) and are drawn by the GUI, which shows each record's OBJ lines.

### Remedies

A record that left a part without a mesh (an error or fatal record), or a failure of the conformal kernel that a fallback covered (a warning with `fallback` or `wrap` / `applied`), carries `remedies` when a change to the job's settings is known to help: each names a `setting` (a field of `config`) and either its new `value` or a `scale` to multiply it by, with a one-line `reason`, best first. They are steps the fallback ladder did not take under the job's settings, or sizes that move what the record measured the right way; a code with none known (input problems, repairs that already ran, kernel bugs, output that is still valid) gets none, and `no_repair` is never undone (diagnosis only is a choice). Neither the exact kernel nor remeshing is suggested for a part whose repair split a non-manifold edge or vertex (`split_edge` or `duplicate_vertex` / `applied`): its surface touches itself at coincident vertices, which no Delaunay kernel can mesh. Applying one never gives an invalid configuration, and each changes it.

| Code | When | Remedies, in order |
| --- | --- | --- |
| `PART_EMPTY_SELECTION` | `parts` was set | `parts` = `[]` (every part) |
| `MESH_STRICT_UNMET` | | `kernel` = `exact` (under `conformal`); `no_remesh` = `false` (if set); `strict` = `false` |
| `MESH_RECOVERY_FAILED` | not the exact kernel's | `no_remesh` = `false` (if set); `kernel` = `exact` (under `conformal`) |
| `MESH_BUDGET_EXCEEDED` | not the exact kernel's (it does not refine) | `element_size` × 2, while at most 0.25 |
| `MESH_WORKER_FAILED` | `reason` `timeout` or `out_of_memory` | `element_size` × 2, while at most 0.25 |
| `EXO_CAPACITY_EXCEEDED` | | `element_size` × 2, while at most 0.25 |
| `VOL_BOUNDARY_DEVIATION` | | `element_size` × 0.5, while at least 1/512; `max_deviation` = 1.25 × `hausdorff_relative` |
| Any, with `wrap` / `failed` and `deviation` (a wrap too far from the surface; `threshold.max_deviation` the limit) | | `wrap_alpha` × 0.5; `max_deviation` = 1.25 × `deviation` |

`Report.next_job()` in the Python package ([docs/python.md](python.md#remedies-and-the-next-job)) applies the first remedy that changes the settings of the worst such record (fatal records first, then errors, in report order).

### Records from repair rung 2

A closed part whose surface intersects itself or whose shells overlap is cut along its intersections and replaced by the boundary of the solid it encloses (exact arithmetic, then rounded to f64 and checked; nested shells inside the solid and interfaces between solids touching face to face go). One `INT_SELF_INTERSECTION` or `INT_SHELL_OVERLAP` record per code found, stage `repair`, severity `info`, action `resolve` / `applied`, with `rung` (2), `intersecting_pairs` and `coplanar_pairs` (pairs of input triangles that meet), `faces_before`, `faces_after`, `pieces_dropped` (pieces of the cut surface inside or outside the solid), `components_before`, `components_after`, `euler_before`, `euler_after`, `rounding_rounds` (times the rounded surface had to be resolved again); the first also `faces_removed`, `faces_added` and `vertices_added` (net). Diagnosis's findings of those codes become warnings with `resolve` / `applied`. When it cannot be done (the part is open, or rounding cannot make it clean), the records have `resolve` / `failed` and `reason`, and the part goes to the fallback. The part's `repair` summary carries `rung` and the counts too, since the per-code cap can leave a record out.

### Records from repair rung 3

The last resort: a part whose repaired surface failed the surface gate (a hole too large to fill, an edge whose faces do not pair up, an open part that intersects itself, rounding that could not be made clean), or passed it but did not mesh conformally (not under `strict`, which meshes such a surface as it is or fails), and whose stuffing fallback was rejected by the volume gate (or not allowed, under `strict`) is replaced by a wrap: a closed, oriented, manifold surface with no intersecting triangles, at a small offset δ around the surface, that closes openings narrower than about 2α (α = `wrap_alpha` × `element_size` × the part's diagonal, δ = α / 30). For an open part, the wrap closes holes across the level set where the surface's generalized winding number is 1/2 (the winding guard), instead of wrapping both sides of its walls. The wrap is kept when the faces bounding the solid the surface encloses (those with the winding number below 1/2 just off one side) are all within `max_deviation` of it. One record per gate check the surface failed (`TOP_BOUNDARY_EDGE`, `TOP_NONMANIFOLD_EDGE`, `TOP_NONMANIFOLD_VERTEX`, `TOP_INCONSISTENT_ORIENTATION`, `TOP_OPEN_SHEET`, `TOP_INVERTED_SHELL`, `INT_SELF_INTERSECTION`, `INT_SHELL_OVERLAP`; for a surface that passed the gate, one `MESH_RECOVERY_FAILED`), stage `repair`, severity `info`, action `wrap` / `applied`, with `rung` (3), `alpha` and `offset` (relative to the diagonal), `winding_guard`, `deviation` (the largest distance from those faces to the wrap, relative to the diagonal: features closed over), `faces_before`, `faces_after`, `components_before`, `components_after`, `euler_before`, `euler_after`, `cap_points` (wrap vertices on the winding guard's level set) and `cells_relabelled` (to make it manifold); the first also `faces_removed`, `faces_added` and `vertices_added` (net). The part's errors of those codes become warnings with `wrap` / `applied` (a repair that failed keeps its own action). A wrap triangle's `faces` location is the model triangle nearest its centre, so side sets keep their groups; its vertices have no model vertex. The wrapped part then goes through the volume pipeline from the start (the conformal kernel, then stuffing on the wrap), and its `repair` summary, and `repaired.obj`, are the wrap's; once it meshes, the records that sent the part to the last resort (the gate's, the rejected stuffing's) become warnings with `wrap` / `applied`. These records come after the rejected stuffing's. When the wrap fails or is too far from the surface, the records have `wrap` / `failed` and `reason` (too far: also `deviation`, against `threshold.max_deviation`), and the part has no mesh.

### Records from meshing

These carry the measurements most often needed to act on them:

| Code | `measured` (and `threshold`) |
| --- | --- |
| `MESH_RECOVERY_FAILED` | `missing_faces`, or for a recovery stopped early because it grew instead of converging, `stalled` (`missing_grew`: the first recovery's missing subsegments and subfacets passed 8 × the input triangles + 1,024; `points_grew`: its new points passed 8 × the input points + 4,096; `cascade`: a later recovery's missing count passed 8 × its count at the start + 1,024) with `missing_pieces` against `max_missing_pieces` or `new_points` against `max_new_points`; after a remesh retry, `remeshed_triangles`, `remesh_rung` (the rung whose surface was kept, below) and, when remeshing merged features too small to mesh (corners closer than a tenth of the local size along a feature edge, and the two sides of strips that narrow), `merged_small_features`, and when other remeshings were tried, `other_remeshings`: each such rung in order, `name: why it was not kept` (it did not mesh, or its `worst cell` was worse; a surface that meshes with a worst cell under 0.25 does not end the ladder: the rungs below are tried until one meshes with a worst cell of at least 0.25, and the best kept; a checked rung runs only when the same rung unchecked did not mesh) (the rungs: `snapped`, which snaps narrow strips shut and collapses edges shorter than a tenth of the local size whatever lengths they leave; `snapped, checked`, with every remeshing operation checked against making the surface cross itself; `free collapses` and `free collapses, checked`, without snapping; `plain`, without either) (it succeeded: the record is then a warning with `remesh` / `applied`) or `remesh_retry` (why the retry did not help; for a remeshed surface that failed the surface gate, each failed check with its count, such as `3 self-intersecting triangle pairs`) |
| `MESH_BUDGET_EXCEEDED` | `points` against `max_points`, `work_steps` against `max_work_steps` (the constrained kernel), or `lattice_vertices` against `max_lattice_vertices` (stuffing) |
| `MESH_WORKER_FAILED` | `reason`: `timeout` (with `timeout_seconds`), `out_of_memory` (with `memory_limit_bytes`), `cancelled`, `spawn_failed` (with `io_error`), `died` (with `exit_status`) or `unreadable_result` (the worker finished but its result line did not parse, with `parse_error`; a bug, exit 70); `stderr_tail`. After a timeout or out-of-memory, the client retries with stuffing only and the record becomes a warning with `fallback` / `applied` if that produced a mesh |
| `MESH_ROUNDING_REPAIRED` | One record per fix of the exact kernel's rounding (`--kernel exact`): `fix` is `vertex_move` (a constructed point moved within 64 ulps per coordinate of its exact position, by `moved`; two records when two points move together), `flip_2_3` or `edge_removal`; `location.point` is where. Action `untangle` / `applied` |
| `MESH_ROUNDING_FAILED` | `tets_left` still turned over or flat in floating point after untangling, `turned_over_before`, `fixes`; `location.point` is the first one. The conformal kernel and stuffing follow |
| `VOL_LOW_QUALITY` | One record per measure beyond its limit: `min_dihedral_degrees` and `max_dihedral_degrees` against the kernel's bounds (10° and 170° for the constrained Delaunay kernel; 9.3171° and 161.6432°, the bounds Labelle and Shewchuk prove for its warping parameters, for stuffing); `max_non_orthogonality_degrees` against 70°; `max_skewness` against 2; for a polyhedral dual, and a part's boundary layers joined to its core (`cells` `layers`, measured as the dual's, without dihedral angles), also `boundary_max_skewness` against 4 (`checkMesh`'s limit). Each is located at the worst cell: `element` (its 1-based number in the part's element block), for a face measure `neighbour` (the cell across the face), and the location's `point` (the cell's centroid, or the face's). An `info` record with `remesh/applied` instead says the surface was remeshed for quality: `input_worst_cell` and `remeshed_worst_cell` (1 is at the limits, smaller is worse), `remeshed_triangles`, and `remesh_rung`, `merged_small_features` and `other_remeshings` as for `MESH_RECOVERY_FAILED`. A warning with `fallback/applied` says every conformal mesh was far beyond the limits (worst cell under 0.25) and the stuffing mesh, whose cells were better, was kept: `conformal_worst_cell`, `stuffing_worst_cell` and `volume_error` (it must be at most 1 %), and what remeshing gave though not kept: `remeshed_worst_cell`, `remeshed_triangles`, `remesh_rung`, `merged_small_features` and `other_remeshings` as for `MESH_RECOVERY_FAILED`, or `remesh_retry` when no rung meshed; its boundary only approximates the surface (the mesh's `hausdorff`) |
| `VOL_BOUNDARY_DEVIATION` | `hausdorff` and `hausdorff_relative` against `max_deviation_relative` |
| `VOL_INVERTED_TET` | `tets` not positive by the exact predicate (a kernel bug), or `flat_in_float`: tets positive by the exact predicate but with no positive volume when computed in floating point, as a solver computes it (flat to rounding). Either rejects the candidate mesh, and the next step of the fallback ladder runs |
| `VOL_NONMANIFOLD` | `crowded_faces` (faces held by more than two tets) and `same_side_faces` (faces whose two tets lie on the same side, so they overlap), with `kernel`. With every tet positive and the boundary on the surface, a mesh with neither covers each point of the part once. A kernel bug: it rejects the candidate mesh, and the next step of the fallback ladder runs |

## Defect codes

Severity is the code's default; records can be upgraded or downgraded where the outcome warrants it. A conformal failure that a fallback recovered is a warning. So are a part's errors from diagnosis, repair and the surface gate (a self-intersection, an overlap, a hole too large to fill, a non-manifold edge that could not be split), and the volume gate's rejections of earlier candidate meshes, once a later step (the remesh retry or the stuffing fallback) has meshed the part and its mesh passed the volume gate: a finding left for later becomes `remesh` or `fallback` / `applied`, and a failed repair keeps its `failed` outcome. `REPAIR_GUARD_EXCEEDED` stays an error.

| Code | Default severity | Meaning | Default action |
| --- | --- | --- | --- |
| `PARSE_BAD_LINE` | warning | Malformed or non-numeric OBJ line, or a .meshb vertex that is not finite | Skip line, warning (`.meshb`: `vertex`, 1-based) |
| `PARSE_BAD_INDEX` | warning | Face references a missing vertex | Drop face, warning |
| `PARSE_READ_FAILED` | fatal | Input file cannot be opened or read | Fatal |
| `PARSE_PROJECT_INVALID` | fatal | Project file cannot be read or is not a valid project | Fatal |
| `PARSE_NO_GEOMETRY` | fatal | No faces survive parsing | Fatal |
| `PARSE_FORMAT_INVALID` | error | A binary input file (.meshb) is malformed or truncated | Abort reading at `offset` (bytes) with a `reason` (byte-order code, version, truncation, a bad next position); what was read before is kept |
| `PARSE_UNSUPPORTED_ELEMENT` | info | Lines, points, curves or surfaces in the OBJ file, or elements other than triangles in a .meshb file | Skip line, info (`.meshb`: one per keyword, `statement` its name and `count`) |
| `PARSE_POLYGON_FALLBACK` | warning | Polygon could not be ear-clipped and was fan-triangulated | Fan-triangulate, warning |
| `PART_EMPTY_SELECTION` | fatal | No parts selected, or a named part does not exist | Fatal |
| `PART_OVERLAP` | error | Two selected parts intersect | Error |
| `PART_SHARED_INTERFACE` | info | Two selected parts touch along a surface | Info; meshed independently in v1 |
| `GEO_DUPLICATE_VERTEX` | warning | Vertices closer than tolerance | Merge, warning |
| `GEO_DEGENERATE_FACE` | warning | Zero-area or collinear face | Remove, warning |
| `GEO_DUPLICATE_FACE` | warning | Same face listed twice | Remove, warning |
| `TOP_BOUNDARY_EDGE` | warning | Hole: edge with one adjacent face | Fill if small, else error, triggers fallback (stuffing, then the wrap of repair rung 3) |
| `TOP_NONMANIFOLD_EDGE` | warning | Edge shared by three or more faces | Split, else error, triggers fallback (stuffing, then the wrap of repair rung 3) |
| `TOP_NONMANIFOLD_VERTEX` | warning | Vertex joining separate fans | Duplicate vertex, warning |
| `TOP_INCONSISTENT_ORIENTATION` | warning | Neighbouring faces disagree on winding | Reorient, warning |
| `TOP_INVERTED_SHELL` | warning | Shell with negative signed volume | Flip, warning |
| `TOP_OPEN_SHEET` | fatal | Surface encloses no volume | Fatal for that part |
| `INT_SELF_INTERSECTION` | error | Faces of one shell intersect | Resolve (repair rung 2) for a closed part, warning; else error, triggers fallback (stuffing, then the wrap of repair rung 3) |
| `INT_SHELL_OVERLAP` | error | Two shells of one part intersect | Resolve (repair rung 2) for a closed part, warning; else error, triggers fallback (stuffing, then the wrap of repair rung 3) |
| `QUAL_SLIVER_FACE` | warning | Minimum angle below threshold | Remesh, warning |
| `QUAL_SUSPECT_SCALE` | info | Bounding box suggests wrong units | Info; tolerances are relative |
| `FEAT_OVERRIDE_IGNORED` | warning | A feature or smooth edge override took no effect | Warning: the override is ignored |
| `SIZE_CONTROL_IGNORED` | warning | A size control took no effect | Warning: the control is ignored |
| `BL_COLLISION` | warning | A boundary layer would collide or invert, so its face stops below it | Warning (stage `volume_mesh`), one per part and cause, located at the first face stopped (lowest layer first; `point` its centroid): `cause` (`invalid_prism`: a corner of the prism inverted or flat, by exact orientation; `crosses_surface`: its top or a column crosses the surface; `crosses_layers`: its top crosses another layer, or a column passes through one), `faces` stopped for that cause, and at the first `layer` refused, `given_layers` and `asked_layers`; `location.faces` lists every face stopped for that cause (the model triangles they came from). Its neighbours keep theirs |
| `BL_JOIN_FAILED` | warning | Boundary layers could not be joined to the tet core where they were built | Warning (stage `volume_mesh`), with `cause` and `reason`: `core_mesh` (the conformal kernel did not mesh the core's surface) or `invalid` (the joined cells were not a conformal mesh, or did not hold the surface's volume, or a boundary side of them was on no face of the surface; an inverted cell is `BL_INVERTED_PRISM`): the part keeps no layers; `unmeshed` (every kernel failed the part without layers, so it has no mesh, and its joined layers are not written either); `remesh` (no rung of the remesher gave a surface that passes the gate): the layers grow from the repaired surface as it is |
| `BL_INVERTED_PRISM` | warning | A cell of the joined boundary layers is inverted, so the part keeps no layers | Warning, located at the first such cell's nodes' centroid: `cause` `orientation` (stage `volume_mesh`: a cell made for the join is inverted or flat by exact orientation of its corners) or `solver_geometry` (stage `volume_gate`: a face's pyramid on the cell's centre, as a finite-volume solver computes it, is not positive, as `checkMesh` checks), `cell_type` (`prism`, `pyramid` or `tet`) and `cells` (how many) |
| `BL_LAYERS_REDUCED` | warning | Boundary layers are thinner than asked where they do not fit | Warning (stage `volume_mesh`), one per part and cause, located at its worst column (the smallest share of its asked height; `point` its wall vertex): `cause` (`corner`: no direction sees every face with layers around the column, so it gets none; `facing_layers`: the surface its direction meets has layers too, and it takes at most 0.4 of the distance; `gap`: that surface has none, at most 0.8; `converging`: its columns converge and stop before an edge between them halves; `border`: on the border of the faces with layers, it rises at most 0.3 of the way across each face without layers beside it, whose vertex the core's surface lifts to its top; `neighbour`: lowered so heights change by at most half the distance between columns), `columns` reduced for that cause, and at the worst `asked_height`, `given_height` (model units) and `height_ratio`; `location.vertices` lists every column reduced for that cause (by the model vertex it grows from, where it came from one) and `location.faces` the model triangles of the faces with layers around them. A column's layers are compressed, keeping their count. With `cause` `fewer_layers` (`faces`, `asked_layers`, `given_layers`, at the first face's centroid; `location.faces` lists them all): faces given fewer layers than their control asks because a column of theirs has fewer (a corner's, which has none, or at a border with a control of fewer layers). With `cause` `ramp` (`faces`, `fewest_layers`, at the first face's centroid; `location.faces` lists them all): faces with layers some of whose columns keep fewer, because a neighbour has fewer (a column keeps the fewest layers of the faces around it, and at most one more than any column beside it on the walls), so their layers ramp down to those corners, a layer a face. With `cause` `lifted_face`, `invalid_cell` or `core_surface` (`faces`, `built_layers`, `given_layers`, at the first face's centroid; `location.faces` lists them all): faces given fewer layers so that the core's surface is clean: a face without layers beside them would turn over where its vertices rise up the columns (`lifted_face`), a cell under them was not valid (`invalid_cell`), or the core's surface over them crossed itself (`core_surface`); each a layer fewer, again until it is clean |
| `BL_CONTROL_IGNORED` | warning | A boundary-layer control took no effect | Warning (stage `sizing`): the control is ignored and its faces get no layers from it. `control` (its 1-based place in `layers`), `layers`, `part` and `group` as given, and `reason`: values out of range, no selected part of that name or index, no face of the selected parts in the group, neither a part nor a group named, or later controls covering every face it names |
| `MESH_RECOVERY_FAILED` | error | Constrained Delaunay could not recover a facet | Error, triggers fallback (stuffing, then the wrap of repair rung 3) |
| `MESH_BUDGET_EXCEEDED` | error | Steiner-point or element budget hit | Error, triggers fallback |
| `GEO_CAPACITY_EXCEEDED` | fatal | Part too large for 32-bit vertex and face indices | Fatal |
| `REPAIR_GUARD_EXCEEDED` | error | A repair changed the shell count or enclosed volume beyond its limit | Error |
| `MESH_STRICT_UNMET` | error | --strict was given but no conformal mesh could be produced | Error |
| `MESH_WORKER_FAILED` | error | Worker panicked, timed out or ran out of memory | Error, triggers fallback |
| `MESH_ROUNDING_REPAIRED` | warning | A tet that rounding to f64 turned over or flattened was untangled | Untangle, warning |
| `MESH_ROUNDING_FAILED` | error | Tets that rounding to f64 turned over or flattened could not be untangled | Error, triggers fallback |
| `VOL_INVERTED_TET` | error | Tetrahedron with non-positive volume | Error |
| `VOL_NONMANIFOLD` | error | Mesh face held by more than two tets, or by two on the same side | Error |
| `VOL_LOW_QUALITY` | warning | Non-orthogonality, skewness or volume ratio out of bounds | Warning or error by threshold |
| `VOL_BOUNDARY_DEVIATION` | error | Hausdorff distance to input over tolerance | Error |
| `VOL_GRADATION` | warning | Neighbouring cells' sizes differ beyond the gradation limit | Warning, located at the face with the largest ratio of its cells' longest edges (`max_size_ratio` against 4; `element`, `neighbour`, `point`). Conformal meshes are graded to the limit before the gate, so it is rare: where a cell could not be split, or grading ran out of budget |
| `VOL_DUAL_INVALID` | warning | Polyhedral dual cells a solver cannot use (an inverted face pyramid), merged away or left | Merging that leaves every cell valid: information, `merge` / `applied` (`invalid_cells_before_merging`, `merges`). Cells still invalid, or a tet mesh with no dual: a warning, `fallback` / `applied`, the part keeps its tet mesh (`invalid_cells`, `merges`, `cell` and `point`: one of them, by its 1-based cell number in the part's dual and its centre). See [The polyhedral dual](#the-polyhedral-dual) |
| `EXO_NAME_TRUNCATED` | warning | Part or set name over the Exodus limit | Truncate, warning |
| `EXO_CAPACITY_EXCEEDED` | error | Mesh too large for the 64-bit-offset format | Error |
| `OUT_FORMAT_UNSUPPORTED` | warning | A requested mesh format cannot hold the mesh's cells, so it was not written | Under `cells` `dual`, Gmsh (`gmsh`) and libMeshb (`meshb`), which hold no polyhedra: a warning when the formats were chosen, information when they are the default set (so a dual run with the default formats writes `mesh.exo` and `mesh.vtu`, and its exit code is not raised): `format`, `cells` |
| `OUT_NAME_CHANGED` | warning | A part or patch name was changed to one the output format accepts | Rename, warning (info when only the letter case changed, as Fluent's lowercase names often do): `format` (`openfoam` or `fluent`), `entity` (`patch` or `cell_zone`), `name`, `written_as`. OpenFOAM names here are ASCII letters, digits, `_`, `.` and `-`, starting with a letter or `_`; Fluent zone names lowercase letters, digits, `_`, `.`, `+` and `-`, starting with a letter or `_` (capitals are lowered, and the interior zone is `interior`). Other characters become `_`, and a repeated name takes `_2`, `_3`, ... |
| `OUT_WRITE_FAILED` | fatal | An output file could not be written | Fatal |

`VOL_LOW_QUALITY` is raised, a warning, for each of a mesh's dihedral angles outside its kernel's bounds, its worst non-orthogonality over 70° and its worst skewness over 2 (the targets the cell improvement aims at). The volume ratio is reported in the mesh summary but not gated.

## Attempts

Each meshing attempt, in the order tried: `part`, `kernel` (`delaunay`, the constrained Delaunay kernel, or `stuffing`, isosurface stuffing), `outcome` (`succeeded` or `failed`), `remeshed` (present when the attempt meshed the remeshed surface), and for a failed worker run its `stderr`. Within one worker run a part goes through at most three: the conformal mesh of the repaired surface, the conformal mesh of the remeshed surface, and stuffing. When every conformal mesh is far beyond the quality limits, stuffing is tried before they are gated: kept, the conformal attempts are listed as `failed` (meshed, not kept); not kept, the stuffing attempt is listed as `failed` and the conformal ones follow. When the client retried a timed-out worker with stuffing only, the failed run comes first, as a `delaunay` attempt with no part.

## Mesh quality

`parts[].mesh` describes the final attempt's mesh of the part:

| Field | Meaning |
| --- | --- |
| `kernel`, `accepted` | The kernel, and whether the mesh passed the volume gate (and was written) |
| `tets`, `nodes`, `steiner_points` | Counts; Steiner points are those the constrained kernel added |
| `element_size` | The largest target size (absolute) |
| `min_element_size` | The smallest target size, when it was graded: the sizing field's for a conformal mesh, the surface cell size for graded stuffing |
| `remeshed` | Present when the mesh conforms to the remeshed surface rather than the repaired one |
| `volume`, `surface_volume` | The mesh's volume, and the volume the repaired surface encloses |
| `min_dihedral_degrees`, `max_dihedral_degrees` | Extreme dihedral angles |
| `dihedral_histogram` | Every dihedral angle (six per tet) in 10° bins, [0°, 10°) to [170°, 180°] |
| `max_non_orthogonality_degrees`, `mean_non_orthogonality_degrees` | On interior faces, the angle between the face normal and the line joining the two cell centroids; what a finite-volume solver's non-orthogonal correction has to make up |
| `max_skewness` | On interior faces, as OpenFOAM's `checkMesh` reports it: the distance from the face centroid to where the line joining the two cell centroids crosses the face, over the larger of a fifth of the distance between the cell centroids and the face's reach in the direction of that offset (the largest distance, along it, from the face centroid to a corner). Found from `checkMesh`'s output and matching it to rounding (Nov 29, 2026; before then it was over the distance between the cell centroids, which reads thin faces wrongly: across a thin boundary layer that distance is the layer's height) |
| `max_volume_ratio` | Largest volume ratio between neighbouring cells, over pairs whose floating-point volumes are both positive |
| `max_size_ratio` | Largest ratio between neighbouring cells' sizes (each cell's longest edge): how abruptly the size changes. Above 4 it is `VOL_GRADATION` (stuffing's graded lattice stays under 2.9) |
| `hausdorff`, `hausdorff_relative` | Two-sided distance between the input surface and the mesh boundary (sampled at vertices and face centroids), absolute and relative to the part's diagonal; zero to rounding for a conformal mesh of the repaired surface |
| `worst_cells` | Where the worst cells are, one entry per measure: `measure` (`min_dihedral`, `non_orthogonality`, `skewness`, `size_ratio`, or for a joined mesh's layer top `volume_ratio`), `wall` (present for the worst over the wall-adjacent cells, those with a boundary face; their boundary faces count for non-orthogonality, by the line from the cell's centroid to the face's), `value`, `element` (the cell's 1-based number in the part's element block; for a face, the first of its two cells), `neighbour` (for an interior face, the cell across it) and `point` (the cell's centroid, or the face's). Entries in order: smallest dihedral angle, then non-orthogonality and skewness over every interior face, then both over the wall-adjacent cells. Ties go to the lowest element number |

Every number is finite: JSON has no infinity or NaN. A value that could not be measured (the deviation of an empty mesh, for one) is written as -1.


## The polyhedral dual

A part's `dual` summarizes the polyhedral dual of its tet mesh: one cell around each vertex of the tets (one per connected piece of the vertex's tets, where they fall apart), about one cell for every four to five tets. Its faces are rings of tet and face centroids around each edge; its boundary is the tet mesh's surface exactly, a face per boundary vertex and patch where the surface is flat. A cell is valid when it is closed and every face's pyramid on the cell's centre (as a solver computes it) is positive. Invalid cells, thin ones at the wall, are merged into neighbours (`merges`); a dual with cells still invalid is not written, and the part keeps its tet mesh (`VOL_DUAL_INVALID`).

| Field | Meaning |
| --- | --- |
| `accepted` | Every cell valid, so the dual is written in place of the tets |
| `cells`, `faces`, `nodes` | Its size |
| `merges`, `invalid_cells` | Merges made, and cells still invalid after them |
| `min_faces_per_cell`, `max_faces_per_cell` | Faces per cell |
| `volume` | The cells' volume, which is the tets' |
| `max_non_orthogonality_degrees`, `mean_non_orthogonality_degrees`, `max_skewness`, `max_volume_ratio` | As the mesh's, on interior faces, between the cell centres a solver computes |
| `max_size_ratio` | As the mesh's, each cell's size the cube root of its volume |
| `wall_max_non_orthogonality_degrees`, `wall_max_skewness` | Over the faces of wall-adjacent cells (boundary faces by the line from the cell's centre to the face's, for non-orthogonality): where the dual is weakest |
| `boundary_max_skewness` | The largest skewness of a boundary face as OpenFOAM's `checkMesh` reports it, which fails a mesh over 4: the cell's mirror image beyond the face stands in for a neighbour, and the skewness is the face centre's distance from the foot of the normal through the cell's centre, over the larger of the face's reach in that direction and two fifths of the centre's height above the face (found to match `checkMesh`'s output to rounding) |
| `max_flatness_degrees` | The largest angle between a face's triangles (about its nodes' average) and the face: the rings are not planar |
| `worst_cells` | As the mesh's, `element` and `neighbour` 1-based cell numbers in the part's dual |

It is built under `cells` `dual`, for each meshed part. An accepted dual's quality beyond the tet limits is `VOL_LOW_QUALITY` (non-orthogonality over 70°, skewness over 2, and `boundary_max_skewness` over 4, so a dual `checkMesh` would fail on skewness at the wall is warned of) and `VOL_GRADATION` (size ratio over 4), as for tets, with `cells` `dual` among the measured values and `cell`, `neighbour` and `point` locating the worst.

The dual is experimental. In a cell-centred finite-volume solver (`mesher-fvm`, a manufactured Poisson problem, Milestone 21's comparison in `PLAN.md`) it has about a third of the cells of the tets it is built from, converges at the same or a higher order, and is about as accurate per cell (better on 7 of 10 refined geometries, within 13 % on the rest), with about 0.15 of the solver's iterations and 0.18 of its time on the same mesh. Its non-orthogonal correction converged on every mesh measured, where on tets it failed on some.

## Boundary layers

A `[[settings.layers]]` control asks for prism layers on a part's faces or a patch's (see [Settings](#settings)). They grow from the part's repaired surface into its volume, one column per wall vertex:

- *Directions.* Each column leans at most 80° from every face with layers around it (from their angle-weighted normal, or the direction that sees them all best), smoothed where the wall is smooth and kept at features over 40°. A column on the border of the faces with layers stays on the faces beside it, so the layers' sides lie on the surface. A column no direction serves (a sharp edge or corner) gets no layers.
- *Heights.* Each column's height is its control's (the first height growing by `growth`), reduced where it does not fit: in a narrow gap to a quarter of the distance across when the far side has layers too (so that the core keeps half the gap, as thick as its faces there are wide) and 0.8 when not, where columns converge before the layers' faces halve, and beside a reduced column so heights change gradually. A reduced column keeps its layer count, compressed.
- *Building.* Layer by layer, each face gets a prism over its three columns, up to the fewest layers they have. A prism that would invert (by exact orientation of its six corners), cross the surface, or cross the layers already built (exact triangle tests on its top and its columns) stops its face below it; its neighbours keep theirs.
- *The core's surface* (Milestone 23). Each column keeps the fewest layers of the faces around it, and at most one more than any column beside it on the walls (its level: a ramp drops a layer a face, so no face holds a stack of collapsed cells, whose faces would be skewed without bound), and the core's surface is the part's with every column vertex moved up to its level: each wall face's top, and each face without layers beside the walls lifted to meet the layers' sides. It keeps the part's triangles, so it is closed; where faces beside each other were built with different layers, it ramps across a face rather than stepping (cause `ramp`), and the cells above a face's lowest corner are pyramids and tets (collapsed prisms), each inside the prisms built. The surface is checked: every lifted face turned as before, no two triangles crossing (exact tests), every cell valid; where not, faces keep a layer fewer (causes `lifted_face`, `core_surface`, `invalid_cell`), at worst none. A border column rises at most 0.3 of the way across the faces beside it (cause `border`), so that the lifted faces keep their shape.
- *The join* (Milestone 23). The core is meshed from that surface by the conformal kernel, each of its triangles its own facet and side set, its refinement splitting no boundary piece (a point that would is refused, and the interior is refined for quality as any mesh's), improvement and grading leaving the boundary as it is. A Steiner point the kernel needs to recover the surface (on a top or one of its edges) is carried down to the wall in a column of its own (at each layer between the columns at its top's corners), and the cells of each wall face it splits are made again over the kernel's pieces. The cells together are checked: every cell valid by exact orientation, every face on at most two cells, the volume the surface's. A part whose core does not mesh, or whose join fails a check, keeps no layers (`BL_JOIN_FAILED`).
- *The files* (Milestone 23). A part whose layers join is written as the joined cells, in place of its tets: one block of its tets (the layers', then the core's), prisms and pyramids. Its boundary sides are labelled by the faces they lie on: the walls on the layer cells' bottoms (a prism's side 4 in Exodus), the faces beside the walls on the layer cells' sides at the walls' borders (a prism's quads, in those faces' planes) and on the core's tets; each OBJ group is a side set as for tets, and `<part>_boundary` holds every boundary side. `mesh.exo` also has `<part>_layer_top`: the layer cells' sides facing the core (interior faces, so in no other format). Under `cells` `dual` such a part keeps its cells, as polyhedra (the dual is of tets alone). A part that has no mesh without layers keeps none with them (`BL_JOIN_FAILED` `unmeshed`).
- *The gate* (Milestone 23). The joined mesh is measured as a finite-volume solver computes it (face centres and areas, cell centres and volumes, as for the dual): a cell with a face whose pyramid on its centre is not positive fails the join (`BL_INVERTED_PRISM`, `solver_geometry`), and the part keeps no layers; non-orthogonality, skewness and boundary skewness beyond the tets' limits are `VOL_LOW_QUALITY`, and neighbours' longest edges more than 4 apart `VOL_GRADATION`, with `cells` `layers` among the measured values and the worst located. The layer top (the faces between the layers and the core) and the volume jump across it are in the `layers` summary's `quality`, not warned on.

No layer is thinned silently: every column lower than asked is listed by a `BL_LAYERS_REDUCED` record of its cause, every face with fewer layers by a `BL_LAYERS_REDUCED` (`fewer_layers`) or `BL_COLLISION` record, and the part's `layers` summary counts them ([Parts](#parts)). The mesh files hold the joined mesh in place of the part's tets ([Other outputs](#other-outputs)); the part's `mesh` summary is still that of its tets without layers, which the files hold where the layers do not join.

## Summary and exit code

`summary` counts records by severity (`info`, `warnings`, `errors`, `fatal`) and by code (`by_code`: `total` occurrences and `reported` records), and gives `exit_code`, which `mesher` also exits with:

| Code | Meaning | Rule |
| --- | --- | --- |
| 0 | Clean | No warnings, errors or fatal records |
| 10 | Succeeded after repairs | At least one warning, no errors |
| 20 | Succeeded via the stuffing fallback | A part was meshed by stuffing, no errors |
| 30 | Failed | At least one error or fatal record; the report says why |
| 70 | Internal bug | The worker panicked, could not start, or broke its protocol |

## Other outputs

Beside `report.json`, a run writes:

- `mesh.exo`: Exodus II (netCDF-3 64-bit offset). One `TETRA4` element block per meshed part, named after it (a part with boundary layers joined: its tets as `<part>`, its prisms as a `WEDGE6` block `<part>_layers` and its pyramids as a `PYRAMID5` block `<part>_pyramids`, consecutive, with the side ordinals of each type: a wedge's quads 1 to 3, bottom 4, top 5; a pyramid's triangles 1 to 4, base 5; and the side set `<part>_layer_top`, see [Boundary layers](#boundary-layers)); a side set `<part>_boundary` per block, and one per OBJ group (on every kernel: a stuffed mesh's boundary faces take the group of a nearby input triangle facing their way, so near a group boundary they may go to either side; fill faces are in `<part>_boundary` only; a group in several parts is one side set spanning their blocks), using Exodus's tetrahedron face numbering; QA records with the tool and version. Names longer than 32 characters are truncated (`EXO_NAME_TRUNCATED`).
- `mesh.msh` (Gmsh 4) and `mesh.vtu` (VTK), the same mesh (with boundary layers, Gmsh's prisms and pyramids as types 6 and 7 and quads 3 on the side sets; VTK's wedges 13 and pyramids 14).
- Under `cells` `dual`, the files hold polyhedra: each part's dual where its gate accepts it, else its tets, each as a polyhedron of four triangles. `mesh.exo` has, per part, an `NSIDED` face block (the faces its cells own, numbered globally block by block, each listed out of the cell that owns it) and an `NFACED` element block (each cell's faces, in face order), as the Exodus library defines them; a side set holds `(element, side)` with the side a face's 1-based place in its element's list, and `<part>_boundary` and the groups' sets are as for tets. `mesh.vtu` has `VTK_POLYHEDRON` cells (type 42) with their faces out of each cell (`faces`, `faceoffsets`); the OpenFOAM case and the Fluent file hold the polyhedra as they are (Fluent's polyhedral cells and polygonal faces). Gmsh and libMeshb are not written (`OUT_FORMAT_UNSUPPORTED`). A face shared by two cells is stored once, listed out of its owner, as in the Exodus library's own `NFACED` example, so the file gives no face's orientation per element; a reader must work it out.

  ParaView (6.2) opens `.exo` files with its *IOSS Reader*, which has no polyhedral element types and fails on a dual with `vtkIOSSReader returned failure for request`; its legacy *Exodus II Reader* reads them, but 6.2 no longer offers it for any file type, so create it in **View > Python Shell**:

  ```python
  r = ExodusIIReader(FileName=[r"path	o\mesh.exo"])
  r.NodeSetArrayStatus = r.NodeSetArrayStatus.Available   # the patches, as node sets
  Show(r)
  Render()
  ```

  The legacy reader shows the cells, the face block and the node sets, but its side sets come out empty (the Exodus library's side-set node lists support only the standard element shapes), and it passes each shared face as stored, so for about half the cells their faces point inward. `mesh.vtu`, whose faces point out of each cell, is the better file to look at a dual in ParaView. (ParaView's *Cell Size* filter overstates polyhedra's volumes either way: it measures a tetrahedralization of each cell's points, which overlaps where a cell is not convex.)
- `openfoam/`, with `--formats openfoam`: an OpenFOAM case, ready for `checkMesh`. `constant/polyMesh/` holds the mesh in ASCII (`points`, `faces`, `owner`, `neighbour`, `boundary`, `cellZones`): a cell zone per part, and a patch (type `patch`) per OBJ group, each boundary face in exactly one (a face in a group's side set goes to that group's patch, the rest of a part's boundary to `<part>_boundary`; empty patches are left out). `system/` holds a minimal `controlDict`, `fvSchemes` and `fvSolution` for a solver's case to replace. Names that are not OpenFOAM words are changed (`OUT_NAME_CHANGED`).
- `mesh_fluent.msh`, with `--formats fluent`: a Fluent mesh file (ASCII): a cell zone of tetrahedra per part (type `fluid`), the internal faces as the zone `interior`, and a `wall` face zone per patch, the same patches as the OpenFOAM case. Names that are not lowercase Fluent symbols are changed (`OUT_NAME_CHANGED`).
- `mesh.meshb`, with `--formats meshb`: a libMeshb binary file (version 2, or 3 beyond 2 GiB): the points, the boundary triangles (and quads, on boundary layers' prisms) out of the mesh with each patch's 1-based number as reference, and the tetrahedra (and prisms and pyramids) with each part's. `mesh_refs.txt` names each reference (`tetrahedra <ref> <part>`, `triangles <ref> <patch>`), as the format holds no names.
- `repaired.obj`: the repaired surface.
- `defects.vtp`: the findings' faces, edges and vertices, for ParaView.
- `features.vtp`: the feature lines of every repaired part (as `features` counts them), one line cell per feature edge, with cell arrays `part` (1-based), `cause` (0 the angle, 1 a group boundary, 2 forced) and `curve` (within the part); written whenever a part was repaired.
- `layers.vtu`: every part with layer controls (`layers`) joined, for inspection: the prisms (VTK wedges, type 13), pyramids (14) and tets (10) in the layers and the core's tets, with cell arrays `part` (1-based), `layer` (1 at the wall), `face_layers` (the layers its wall face keeps), `face_allowed` (the layers that face's columns allow; all three 0 for the core's tets) and `kind` (1 a prism, 2 a pyramid, 3 a tet in the layers, 4 a tet of the core). Written when some part's layers joined; the mesh files hold the same cells.
- `project.toml`, when the GUI ran the job: the input, output directory and settings, for `mesher run project.toml`.
