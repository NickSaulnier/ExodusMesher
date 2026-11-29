"""The package's check, run against an installed wheel (no test framework
needed):

    python -I crates/mesher-py/tests/python/smoke.py <output dir>

Meshes the cube fixture through the packaged worker, checks the report and
`report.json` agree, that progress arrives, and that a bad job raises before
anything runs (stage 1); that requests build the CLI's jobs (stage 2); and
`mesher.run`, `run_project` and the typed report (stage 3); and reading
the mesh back, with numpy when it is installed and without (stage 4); and
remedies and the next job (stage 5).
"""

import json
import pathlib
import sys

import mesher

ROOT = pathlib.Path(__file__).resolve().parents[4]


def main():
    out = pathlib.Path(sys.argv[1])
    cube = ROOT / "tests" / "fixtures" / "obj" / "cube.obj"
    assert pathlib.Path(mesher.worker_path()).is_file(), mesher.worker_path()

    stages = []
    run = mesher.run_job(
        {"input": str(cube), "output_dir": str(out), "config": {}},
        timeout=600,
        progress=lambda stage, fraction: stages.append((stage, fraction)),
    )
    report = json.loads(run.report_json)
    assert report["summary"]["exit_code"] == 0, report["summary"]
    assert run.report_path is not None
    assert pathlib.Path(run.report_path).read_text() == run.report_json
    tets = report["parts"][0]["mesh"]["tets"]
    assert tets > 0
    assert (out / "mesh.exo").is_file()
    assert stages and stages[0][0] == "parse", stages[:3]

    # An exception from the progress callback cancels the worker; the report
    # is still written, and the exception raised after it.
    class Stop(Exception):
        pass

    def stop(stage, fraction):
        raise Stop(stage)

    cancelled = out / "cancelled"
    try:
        mesher.run_job({"input": str(cube), "output_dir": str(cancelled), "config": {}}, progress=stop)
    except Stop:
        pass
    else:
        raise AssertionError("the callback's exception was not raised")
    after = json.loads((cancelled / "report.json").read_text())
    reasons = [r["measured"].get("reason") for r in after["records"] if r["code"] == "MESH_WORKER_FAILED"]
    assert reasons == ["cancelled"], reasons

    # Requests, as `mesher run` takes them.
    job = mesher.build_job({"input": cube, "element_size": 0.05, "formats": ["vtu", "exodus"]})
    assert job["output_dir"] == "cube_out", job
    assert job["config"]["element_size"] == 0.05
    assert job["config"]["formats"] == ["exodus", "vtu"]
    for bad in [{"input": cube, "element_size": 0}, {"input": cube, "colour": 1}, {"out": "x"}]:
        try:
            mesher.build_job(bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"{bad} built a job")
    broken = out / "broken.toml"
    broken.write_text("not a project")
    assert mesher.build_job({"input": broken}) is None
    failed = mesher.run_request({"input": broken, "out": out / "broken_out"})
    codes = [r["code"] for r in json.loads(failed.report_json)["records"]]
    assert codes == ["PARSE_PROJECT_INVALID"], codes
    assert pathlib.Path(failed.report_path).read_text() == failed.report_json
    by_request = mesher.run_request({"input": cube, "out": out / "by_request"}, timeout=600)
    assert by_request.report_json == run.report_json, "a request and its job differ"

    for bad in [{"input": 3}, {"output_dir": "x"}]:
        try:
            mesher.run_job(bad)
        except ValueError as e:
            assert "not a valid job" in str(e), e
        else:
            raise AssertionError(f"{bad} ran")

    typed(out, cube, run)
    meshes(out, cube)
    remedies(out, cube)

    print(f"mesher {mesher.__version__}: cube meshed, {tets} tets, {len(stages)} progress messages")


def typed(out, cube, run):
    """Stage 3: `mesher.run` and `run_project`, and the typed report."""
    report = mesher.run(cube, out / "typed", timeout=600)
    assert isinstance(report, mesher.Report)
    assert report.to_json() == run.report_json, "run and run_job differ"
    assert report.path == out / "typed" / "report.json", report.path
    assert report.path.read_text() == report.to_json()
    assert report.exit_code == 0 and report.summary.exit_code == 0
    assert report.schema_version >= 1
    part = report.parts[0]
    assert report.part(part.name) is part
    mesh = part.mesh
    assert isinstance(mesh, mesher.MeshSummary) and mesh.accepted
    assert mesh.kernel is mesher.Kernel.DELAUNAY, mesh.kernel
    assert mesh.tets == json.loads(run.report_json)["parts"][0]["mesh"]["tets"]
    assert isinstance(part.bounds, tuple) and len(part.bounds) == 2 and len(part.bounds[0]) == 3
    assert all(isinstance(s, mesher.Stage) for s in report.stages_run)
    assert report.stages_run[0] is mesher.Stage.PARSE
    assert report.records_by_code == {}, report.records_by_code
    assert mesher.read_report(report.path) == report
    try:
        report.schema_version = 0
    except Exception as e:
        assert type(e).__name__ == "FrozenInstanceError", e
    else:
        raise AssertionError("a report could be changed")

    # Options as keywords, enums or their values.
    opts = mesher.run(
        cube,
        out / "opts",
        element_size=0.2,
        formats=[mesher.OutputFormat.VTU, "exodus"],
        kernel="conformal",
        timeout=600,
    )
    assert opts.config.formats == (mesher.OutputFormat.EXODUS, mesher.OutputFormat.VTU)
    assert opts.config.element_size == 0.2
    assert (out / "opts" / "mesh.vtu").is_file() and not (out / "opts" / "mesh.msh").exists()
    assert opts.parts[0].mesh.tets < report.parts[0].mesh.tets
    # The polyhedral dual (Milestone 21).
    dual = mesher.run(cube, out / "dual", element_size=0.2, formats=["vtu"], cells="dual", timeout=600)
    assert dual.config.cells is mesher.CellChoice.DUAL, dual.config.cells
    assert dual.parts[0].dual.accepted and 0 < dual.parts[0].dual.cells < dual.parts[0].mesh.tets
    assert "faceoffsets" in (out / "dual" / "mesh.vtu").read_text()
    # A dual run writes no .meshb, even when asked, and says so.
    asked = mesher.run(cube, out / "dual_meshb", element_size=0.2, formats=["meshb"], cells="dual", timeout=600)
    assert not (out / "dual_meshb" / "mesh.meshb").exists()
    assert any(r.code is mesher.DefectCode.OUT_FORMAT_UNSUPPORTED for r in asked.records)
    try:
        asked.mesh()
    except ValueError:
        pass
    else:
        raise AssertionError("a dual run's mesh() read a .meshb")
    for bad in [dict(element_size=0), dict(kernel="fastest"), dict(formats=["stl"])]:
        try:
            mesher.run(cube, out / "bad", **bad)
        except ValueError:
            pass
        else:
            raise AssertionError(f"{bad} ran")

    # A project, and one that cannot be used.
    project = out / "cube.toml"
    project.write_text(f"input = '{cube}'\noutput = 'project_out'\n\n[settings]\nelement_size = 0.2\n")
    from_project = mesher.run_project(project, timeout=600)
    assert from_project.config.element_size == 0.2
    assert from_project.path == out / "project_out" / "report.json", from_project.path
    assert from_project.parts[0].mesh.tets == opts.parts[0].mesh.tets
    # Boundary-layer controls (Milestone 22): summarized per part.
    layered = out / "layers.toml"
    layered.write_text(
        f"input = '{cube}'\noutput = 'layers_out'\n\n[settings]\nelement_size = 0.2\nformats = ['exodus', 'meshb']\n\n"
        "[[settings.layers]]\npart = '1'\nlayers = 3\ny_plus = 1.0\nreynolds = 1e6\nreference_length = 1.0\n"
    )
    with_layers = mesher.run_project(layered, timeout=600)
    summary = with_layers.parts[0].layers
    assert isinstance(summary, mesher.LayersSummary), summary
    # The layers grow from the surface remeshed at the element size
    # (Milestone 23), every face of it under the part's control, and join.
    assert summary.faces == summary.controls[0].faces > with_layers.parts[0].triangles, summary
    assert summary.joined and summary.prisms > 0 and summary.quality is not None, summary
    # The mesh files hold the joined cells: prisms and their side quads.
    layered_mesh = with_layers.mesh(numpy=False)
    assert len(layered_mesh.prisms) == summary.prisms, (len(layered_mesh.prisms), summary.prisms)
    assert len(layered_mesh.pyramids) == summary.pyramids
    assert len(layered_mesh.tets) == summary.layer_tets + summary.core_tets
    assert set(layered_mesh.prism_parts) == {0} and layered_mesh.parts == (with_layers.parts[0].name,)
    assert len(layered_mesh.quads) == len(layered_mesh.quad_patches)
    assert isinstance(with_layers.config.layers[0], mesher.LayerControl)
    assert 2e-5 < summary.controls[0].first_height < 3e-5, summary
    broken = mesher.run_project(out / "broken.toml")
    assert list(broken.records_by_code) == [mesher.DefectCode.PARSE_PROJECT_INVALID]
    record = broken.records_by_code[mesher.DefectCode.PARSE_PROJECT_INVALID][0]
    assert record.severity is mesher.Severity.FATAL, record.severity
    assert broken.exit_code == 30
    try:
        mesher.run_project(cube)
    except ValueError:
        pass
    else:
        raise AssertionError("an OBJ ran as a project")
    # The raw runners' reports, typed.
    assert run.report() == report


def meshes(out, cube):
    """Stage 4: the run's mesh, read back from its `.meshb`."""
    report = mesher.run(cube, out / "mesh", formats=["exodus", "meshb"], timeout=600)
    assert (out / "mesh" / "mesh.meshb").is_file()
    plain = report.mesh(numpy=False)
    assert isinstance(plain, mesher.Mesh) and plain.path == out / "mesh" / "mesh.meshb"
    assert plain.parts == tuple(p.name for p in report.parts), plain.parts
    assert len(plain.tets) == report.parts[0].mesh.tets
    assert len(plain.points) == report.parts[0].mesh.nodes
    assert len(plain.tet_parts) == len(plain.tets) and set(plain.tet_parts) == {0}
    n = len(plain.points)
    assert all(0 <= v < n for t in plain.tets for v in t)
    assert all(0 <= v < n for t in plain.triangles for v in t)
    assert plain.patches and set(plain.triangle_patches) == set(range(len(plain.patches)))
    # The unit cube: the tets fill its volume, the boundary is its six
    # faces, each triangle's normal out of the mesh (so the boundary
    # encloses a volume of +1).
    p = plain.points

    def sub(a, b):
        return (a[0] - b[0], a[1] - b[1], a[2] - b[2])

    def cross(a, b):
        return (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])

    def dot(a, b):
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]

    vols = [dot(sub(p[b], p[a]), cross(sub(p[c], p[a]), sub(p[d], p[a]))) / 6 for a, b, c, d in plain.tets]
    assert abs(abs(sum(vols)) - 1) < 1e-9, sum(vols)
    assert all((v > 0) == (vols[0] > 0) and v != 0 for v in vols), "tets of both orientations"
    area = 0.0
    enclosed = 0.0
    for a, b, c in plain.triangles:
        nrm = cross(sub(p[b], p[a]), sub(p[c], p[a]))
        area += dot(nrm, nrm) ** 0.5 / 2
        enclosed += dot(p[a], nrm) / 6
    assert abs(area - 6) < 1e-9, area
    assert abs(enclosed - 1) < 1e-9, enclosed
    name = plain.patches[0]
    assert len(plain.patch_triangles(name)) == plain.triangle_patches.count(0)
    assert plain.part_tets(plain.parts[0]) == plain.tets
    for bad in [lambda: plain.part_tets("nope"), lambda: plain.patch_triangles("nope")]:
        try:
            bad()
        except KeyError:
            pass
        else:
            raise AssertionError("an unknown name was found")
    assert mesher.read_mesh(out / "mesh", numpy=False).tets == plain.tets
    assert mesher.read_mesh(out / "mesh" / "mesh.meshb", numpy=False).patches == plain.patches

    try:
        import numpy
    except ImportError:
        numpy = None
    if numpy is not None:
        arrays = report.mesh()
        assert arrays.points.shape == (len(p), 3) and arrays.points.dtype == numpy.float64
        assert arrays.tets.shape == (len(plain.tets), 4) and arrays.tets.dtype == numpy.int64
        assert arrays.points.tolist() == [list(x) for x in p]
        assert arrays.tets.tolist() == [list(t) for t in plain.tets]
        assert arrays.triangles.tolist() == [list(t) for t in plain.triangles]
        assert arrays.tet_parts.tolist() == list(plain.tet_parts)
        assert arrays.triangle_patches.tolist() == list(plain.triangle_patches)
        assert not arrays.points.flags.writeable
        assert len(arrays.patch_triangles(name)) == len(plain.patch_triangles(name))
        assert len(arrays.part_tets(plain.parts[0])) == len(plain.tets)
    else:
        try:
            report.mesh(numpy=True)
        except ImportError:
            pass
        else:
            raise AssertionError("numpy=True without numpy")
    print(f"mesh read back {'with' if numpy is not None else 'without'} numpy")

    # A run that wrote no .meshb, and a directory with none.
    no_meshb = mesher.read_report(out / "typed" / "report.json")
    try:
        no_meshb.mesh()
    except ValueError as e:
        assert "meshb" in str(e), e
    else:
        raise AssertionError("a run without a .meshb gave a mesh")
    try:
        mesher.read_mesh(out / "typed")
    except FileNotFoundError:
        pass
    else:
        raise AssertionError("a directory without a mesh gave one")
    broken = out / "broken.meshb"
    broken.write_bytes(b"not a mesh")
    try:
        mesher.read_mesh(broken)
    except ValueError:
        pass
    else:
        raise AssertionError("a broken file gave a mesh")


def remedies(out, cube):
    """Stage 5: remedies on records, and the job they make."""
    report = mesher.run(cube, out / "missing", parts=["nope"], timeout=600)
    assert report.exit_code == 30
    (record,) = report.records_by_code[mesher.DefectCode.PART_EMPTY_SELECTION]
    assert record.severity is mesher.Severity.FATAL
    (remedy,) = record.remedies
    assert isinstance(remedy, mesher.Remedy) and remedy.setting is mesher.Setting.PARTS
    assert remedy.value == [] and remedy.scale is None and remedy.reason
    following = report.next_job(out / "found")
    assert isinstance(following, mesher.NextJob)
    assert following.record == record and following.remedy == remedy
    assert following.job["config"]["parts"] == [], following.job
    assert following.job["output_dir"] == str(out / "found")
    assert following.job["input"] == report.input.path
    fixed = mesher.run_job(following.job, timeout=600).report()
    assert fixed.exit_code == 0 and fixed.parts[0].mesh.accepted
    assert fixed.next_job() is None
    assert fixed.next_job(severity=mesher.Severity.WARNING) is None
    # By default the next job writes to the run's own directory.
    assert report.next_job().job["output_dir"] == str(out / "missing")
    assert report.next_job(severity="fatal") == report.next_job(severity=mesher.Severity.FATAL)
    try:
        report.next_job(severity="worst")
    except ValueError:
        pass
    else:
        raise AssertionError("an unknown severity was taken")
    print("remedies: the next job meshes the missing part's input")


if __name__ == "__main__":
    main()
