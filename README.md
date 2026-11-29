# ExodusMesher

A pure-Rust automatic mesher that turns OBJ files (or `.meshb` surfaces), as they occur in the wild, into tetrahedral volume meshes for a finite-volume solver. Every run ends in a valid mesh or a report that says exactly why not: structured defect codes, locations back to OBJ lines, every repair and every meshing attempt.

- **Inputs:** OBJ (or a libMeshb `.meshb` surface, its references as patches) with triangles, quads and n-gons, several objects and groups, and the usual defects (duplicate vertices, degenerate faces, holes, non-manifold edges, flipped or inconsistent orientation, self-intersections, touching or nested shells, unknown units).
- **Outputs:** Exodus II (`mesh.exo`, one `TETRA4` block per part, side sets per part boundary and OBJ group), Gmsh `.msh` v4, VTK `.vtu`, and on request (`--formats`) an OpenFOAM case, a Fluent `.msh` and a libMeshb `.meshb` (a patch per OBJ group, each boundary face in one), the repaired surface (`repaired.obj`), a defect overlay for ParaView (`defects.vtp`) and `report.json`.
- **Repair:** local fixes first (merging, removing, reorienting, splitting, filling small holes); then a closed part that intersects itself or whose shells overlap is cut along its intersections in exact arithmetic and replaced by the boundary of the solid it encloses (nested shells dropped, shells touching face to face joined), rounded to f64 and checked; a part still not a valid solid (a hole too large to fill, an open part that intersects itself) goes to the stuffing fallback, and as the last resort, when that is rejected, it is wrapped: replaced by a closed, manifold surface at a small offset around it, closing openings narrower than about twice the element size (`--wrap-alpha`), kept if it stays within `--max-deviation`, and meshed again. Every repair is a record.
- **Meshing:** a constrained Delaunay kernel that conforms exactly to the surface, with a size field graded for curvature and thin walls. When it cannot mesh a part, the part's surface is remeshed and the kernel retried; isosurface stuffing is the last, recorded fallback, also taken when every conformal mesh has cells far beyond the quality limits and stuffing's are better. Both are written here; TetGen is used only as a test oracle.
- **Front ends:** a CLI, a desktop GUI (egui with a wgpu viewport) and a Python API. All three run the meshing in a separate `mesher-worker` process under a timeout and memory cap, so a crash or a runaway refinement becomes a report, not a hang.

The design, decisions and benchmark results are in [PLAN.md](PLAN.md); the phases after it are in [ROADMAP.md](ROADMAP.md).

## Build

Rust 1.85 or newer:

```bash
cargo build --release -p mesher-cli -p mesher-worker -p mesher-gui
```

The binaries land in `target/release/`; `mesher` and `mesher-gui` look for `mesher-worker` next to themselves (or in `$MESHER_WORKER`). On Linux the GUI needs the GTK 3, xkbcommon and Wayland development packages.

## Command line

```bash
mesher run model.obj
```

meshes every part of `model.obj` into `model_out/` and prints a summary:

```text
mesher: model.obj
  parts (3 selected of 3):
    *1 base: 12 triangles, 1 shell; repaired to 12 faces, gate passed
       meshed: 7923 tets, dihedral 10.4°–163.0°, deviation 0.00% of diagonal (Delaunay)
  ...
  exit 0: clean
```

| Option | Meaning |
| --- | --- |
| `-o, --out DIR` | Output directory (default `<input stem>_out`) |
| `--parts a,b,3` | Parts to mesh, by name or index (default: all) |
| `--element-size F` | Target element size, relative to each part's bounding-box diagonal (default 0.03) |
| `--max-deviation F` | Largest acceptable fallback deviation, relative to the diagonal (default 0.05) |
| `--strict` | Conformal meshes only; never use the stuffing fallback |
| `--uniform-size` | Mesh at the element size everywhere (by default the size is graded down to a quarter of it where the surface curves or the part is thin) |
| `--no-remesh` | Keep each part's own surface triangulation: never remesh it (by default a part's surface is remeshed to the element size when its conformal mesh fails or its cells are beyond the quality limits) |
| `--kernel exact` | Try the exact constrained Delaunay kernel first: the surface tetrahedralized exactly and rounded to f64, without refinement (so few, often thin, tets); the conformal kernel and stuffing follow if it fails. Default `conformal` |
| `--wrap-alpha F` | The wrap's α for repair rung 3, relative to the element size (default 1): a part still not a valid solid after local repairs and resolving its intersections, whose stuffing fallback is rejected, is wrapped as the last resort, closing openings narrower than about 2α |
| `--formats exodus,gmsh,vtu,openfoam,fluent,meshb` | The mesh files written: `mesh.exo`, `mesh.msh`, `mesh.vtu`, an OpenFOAM case in `openfoam/`, a Fluent mesh `mesh_fluent.msh`, and a libMeshb `mesh.meshb` with `mesh_refs.txt` (default the first three) |
| `--cells dual` | Experimental: write each part's polyhedral dual (one cell around each vertex of its tet mesh, about a quarter as many cells) where its gate accepts it, to Exodus (`NFACED`), VTU, OpenFOAM and Fluent; Gmsh and libMeshb hold no polyhedra and are not written (`OUT_FORMAT_UNSUPPORTED`). Default `tet` |
| `--no-repair` | Diagnose and report only (a linter) |
| `--timeout S`, `--memory-limit MiB` | Limits for the worker (defaults 3600 s, 8192 MiB) |

`mesher schema` prints the JSON schema of `report.json` ([schema/report.schema.json](schema/report.schema.json)).

**Parts.** Each `o` object is a part; in a file without objects, each `g` group; in a file with neither, each connected component (with enclosed cavities kept in the component around them).

**Exit codes**, for scripts and CI:

| Code | Meaning |
| --- | --- |
| 0 | Clean: conformal mesh, no warnings |
| 10 | Succeeded after recorded repairs |
| 20 | Succeeded via the stuffing fallback (the deviation is reported) |
| 30 | Failed; the report says why |
| 70 | Internal bug (a worker panic) |

## Project files

The GUI saves a project with every export, and the CLI replays it:

```toml
input = "model.obj"
output = "model_out"

[settings]
parts = ["body", "lid"]
element_size = 0.03
```

```bash
mesher run model_out/project.toml
```

Paths are relative to the project file. Options on the command line override the project's settings.

## GUI

```bash
mesher-gui model.obj
```

Open an OBJ or a project (or drop one on the window); pick parts in the list or by clicking them in the viewport; inspect diagnosis records, which highlight their faces and point to their OBJ lines; set the element size, policy and kernel (an "Exact kernel" switch tries the exact kernel first); Run and export. The viewport orbits (drag), pans (right-drag), zooms (scroll) and fits (double-click); wireframe, defect overlay and a clipping plane are toggles in the toolbar.

## Python

```python
import mesher

report = mesher.run("model.obj", element_size=0.02, formats=["exodus", "meshb"])
print(report.exit_code, [(p.name, p.mesh.tets) for p in report.parts if p.mesh])
mesh = report.mesh()               # numpy arrays: points, tets, boundary triangles, parts, patches
following = report.next_job()      # a failed run's suggested remedy, as a job to run
```

`mesher.run` takes the command line's options as keywords and returns `report.json` typed (frozen dataclasses and enums generated from the schema); the same options give the same files as `mesher run`, byte for byte. Build the wheel, with the worker inside it, with `python -I crates/mesher-py/build_wheel.py` (maturin 1.16 on `PATH`); CI builds it on Linux and Windows. **[docs/python.md](docs/python.md)** is the reference.

## The report

`report.json` holds the run's config and tool versions, every record, each meshing attempt and the final mesh quality per part. A record looks like this:

```json
{
  "code": "TOP_NONMANIFOLD_EDGE",
  "severity": "error",
  "stage": "diagnose",
  "location": { "vertices": [1042, 1043], "faces": [2201, 2209, 3310], "obj_lines": [1088, 1096, 2197] },
  "measured": { "incident_faces": 3 },
  "threshold": { "max_incident_faces": 2 },
  "action": "split_edge",
  "outcome": "repaired",
  "hint": "Three faces share this edge; likely two touching parts exported as one object."
}
```

Severities are `info`, `warning` (repaired; output still valid), `error` (blocks a stage; a fallback may still succeed) and `fatal`. Mesh quality is reported with finite-volume metrics: face non-orthogonality, skewness (as OpenFOAM's `checkMesh` reports it), neighbour volume ratio and the dihedral angle range and histogram.

**[docs/report.md](docs/report.md)** is the full reference: every field, every defect code with its default severity and action, what the meshing records measure, the quality metrics, the exit codes, and the other output files.

## Polyhedral dual (experimental)

`--cells dual` (or `cells = "dual"` in a project file, `cells="dual"` in Python) writes each part's median dual instead of its tets: one polyhedral cell around each vertex of the final tet mesh, its boundary the tet mesh's surface exactly. Each dual is checked as a solver would see it, thin cells at the wall merged into neighbours, and a part whose dual stays invalid keeps its tets (`VOL_DUAL_INVALID`); the report's `dual` summary gives its size and quality ([report reference](docs/report.md#the-polyhedral-dual)). The polyhedra go to Exodus (`NSIDED` face blocks and `NFACED` element blocks), VTU, OpenFOAM and Fluent; Gmsh and libMeshb cannot hold them. ParaView's default *IOSS Reader* cannot read a dual `mesh.exo` (it has no polyhedra): open it with the legacy *Exodus II Reader* from ParaView's Python shell, or open `mesh.vtu` instead ([details](docs/report.md#other-outputs)).

Against the tets it comes from, in the in-house finite-volume solver (`mesher-fvm`, a manufactured Poisson problem; Milestone 21 in [PLAN.md](PLAN.md)): about a third of the cells, the same or a higher order of convergence, about the same error per cell (better on 7 of 10 refined geometries, within 13 % on the rest), and 0.15 of the solver iterations. Rerun the comparison with

```bash
cargo run --release -p mesher-synthetic --example dual_compare -- [obj files]
```

## Boundary layers (in progress)

Prism layers grow from the walls a project names, by part or by patch (an OBJ group):

```toml
[[settings.layers]]
group = "wall"
layers = 5
growth = 1.2
first_height = 0.001        # model units; or y_plus with reynolds and reference_length
```

Each wall vertex gets a column leaning into the volume. Columns are lowered where the layers do not fit (narrow gaps, converging walls, sharp corners), and a face's layers stop below any prism that would invert or cross the surface or other layers, checked by exact predicates. Every reduction and stop is a located record (`BL_LAYERS_REDUCED`, `BL_COLLISION`), and each part's `layers` summary counts them ([report reference](docs/report.md#boundary-layers)). The layers are joined to the tet core (one conformal mesh of prisms, pyramids and tets), gated as a finite-volume solver sees it (an inverted cell is `BL_INVERTED_PRISM` and the part keeps no layers; quality beyond the limits is `VOL_LOW_QUALITY` and `VOL_GRADATION`, and the `layers` summary's `quality` gives the layer top's and the volume jump into the core), and written to every mesh format in place of the part's tets (prisms and pyramids in their own Exodus blocks, the walls' groups on the prisms' bottoms, and a `<part>_layer_top` side set in `mesh.exo`), with `layers.vtu` kept for inspection. Try them on any model with

```bash
cargo run --release -p mesher-synthetic --example layers -- model.obj
```

## Development

```bash
cargo fmt --all
cargo clippy --workspace --all-targets -- -D warnings
cargo test --workspace
```

- `tests/synthetic/`: the defect-injection suite. Every injected defect must be found at its exact location and none reported on clean shapes; `cargo test -p mesher-synthetic -- --nocapture` prints precision and recall per code. Each run is compared with `tests/synthetic/golden.txt`; regenerate it with `UPDATE_GOLDEN=1 cargo test -p mesher-synthetic` after an intended change.
- `tests/oracle/`: comparisons against TetGen (needs a C++ compiler; MSVC on Windows). Quality samples go to `target/tmp/oracle/`.
- After changing report types, regenerate the schema: `UPDATE_SCHEMA=1 cargo test -p mesher-core --test schema`, then the Python types: `UPDATE_REPORT_MODULE=1 cargo test -p mesher-py --test report_module`.
- The Python module is behind `mesher-py`'s `python` feature: `cargo clippy -p mesher-py --features python --all-targets -- -D warnings`; check an installed wheel with `python -I crates/mesher-py/tests/python/smoke.py <dir>` (see [docs/python.md](docs/python.md) > Checks).
- Thingi10k benchmarks (local only; the meshes carry their authors' licences and are not in the repository):

  ```bash
  python tests/thingi10k/fetch.py tests/thingi10k/sample1000.txt
  cargo build --release -p mesher-cli -p mesher-worker
  cargo test --release -p mesher-oracle --test thingi10k stratified_sample_benchmark -- --ignored --nocapture
  ```

## Benchmark

The stratified 1,000-model Thingi10k sample was last run on Nov 21, 2026 (after the clean-gap remeshing work), with default settings, against TetGen (`pzAfq`) at the same element size. Full details, and the runs of Nov 8, Nov 13 and Nov 15, are in [PLAN.md](PLAN.md) (Milestone 10).

| Class | Models | Conformal (exit 0 or 10) | Stuffing fallback (20) | Failed (30) | TetGen meshed |
| --- | ---: | ---: | ---: | ---: | ---: |
| Clean | 350 | 310 | 40 | 0 | 325 |
| Multi-component | 150 | 112 | 35 | 3 | 127 |
| Non-manifold | 120 | 61 | 56 | 3 | 73 |
| Open | 80 | 64 | 14 | 2 | 19 |
| Self-intersecting | 300 | 120 | 163 | 17 | 3 |
| All | 1,000 | 667 | 308 | 25 | 547 |

ExodusMesher meshes 975 of the 1,000 models (572 conformal on Nov 15, 667 now); TetGen meshes 547. Some stuffing meshes are kept by choice: those models had a conformal mesh, but its worst cells were far beyond the quality limits and stuffing's were better. On the 545 models both meshed, the median per-model minimum dihedral is 15.0° for ExodusMesher (also 15.0° for its conformal meshes alone) and 0.71° for TetGen. The median mean non-orthogonality is 21.8° against 27.2°. ExodusMesher takes about 14 times TetGen's total time (median 24 s a model).

## Licensing

MIT (see [LICENSE](LICENSE)). The shipped crates depend only on permissively licensed Rust crates. TetGen (AGPL) is a dev-dependency of the oracle tests and is never linked into the binaries. The Thingi10k models used for benchmarking are not redistributed.
