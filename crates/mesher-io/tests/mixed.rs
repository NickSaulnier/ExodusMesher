//! Milestone 23, stage 1: meshes of tetrahedra, wedges and pyramids through
//! every writer. A hand-made mixed mesh (a box of Kuhn tetrahedra with a
//! layer of prisms on its floor and three pyramids in its top corner, and a
//! second part of tetrahedra alone) is checked (every cell valid, every
//! face matched, the volume) and read back by independent readers:
//! `netcdf3` for Exodus II, `mshio` for MSH 4.1, `vtkio` for VTU, and our
//! `.meshb` reader; the OpenFOAM and Fluent files are checked for their
//! quads and cell types. With `SUITE_FOAM_DIR=<dir>` the OpenFOAM case,
//! the Fluent file and the `.meshb` file go there, for `tests/foam/check.sh`
//! (`checkMesh`, and the Fluent file round-tripped through OpenFOAM) and
//! `tests/meshb/meshio_roundtrip.py`.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use std::collections::BTreeMap;

use mesher_core::RecordLog;
use mesher_core::mesh::{Block, Cell, CellShape, CellType, SideSet, VolumeMesh};
use mesher_geom::predicates::orient3d;
use mesher_geom::vec3::{add, cross, dot, scale, sub};
use mesher_geom::{Point3, Sign};
use mesher_io::exodus::{ExodusOptions, write_exodus};
use mesher_io::{fluent, foam, meshb, msh, vtu};
use netcdf3::FileReader;

/// Cells per side in x and y.
const N: usize = 2;
/// Levels in z: the floor, the top of the prism layer, then the cubes'.
const Z: [f64; 4] = [0.0, 0.1, 0.55, 1.0];

/// The box [0, 1]^2 x [0, 1] of `N` x `N` columns: its first level a layer
/// of prisms (two per square, cut along the diagonal from its lower
/// corner), the levels above Kuhn tetrahedra (six per hexahedron, about the
/// same diagonal), but the top corner hexahedron, three pyramids with their
/// apex at its lower corner. The Kuhn cut of every face is the diagonal
/// through its lower corner, which is how the prisms' tops and the
/// pyramids' sides cut theirs, so every face is shared whole.
fn mixed_box(points: &mut Vec<Point3>) -> Block {
    let base = points.len() as u32;
    let h = 1.0 / N as f64;
    for &z in &Z {
        for j in 0..=N {
            for i in 0..=N {
                points.push([i as f64 * h, j as f64 * h, z]);
            }
        }
    }
    let at = |i: usize, j: usize, k: usize| base + (k * (N + 1) * (N + 1) + j * (N + 1) + i) as u32;
    let mut block = Block {
        name: "box".into(),
        ..Block::default()
    };
    for j in 0..N {
        for i in 0..N {
            let (a, b, c, d) = (
                at(i, j, 0),
                at(i + 1, j, 0),
                at(i + 1, j + 1, 0),
                at(i, j + 1, 0),
            );
            let up = |v: u32| v + ((N + 1) * (N + 1)) as u32;
            block.wedges.push([a, b, c, up(a), up(b), up(c)]);
            block.wedges.push([a, c, d, up(a), up(c), up(d)]);
        }
    }
    for k in 1..Z.len() - 1 {
        for j in 0..N {
            for i in 0..N {
                let c = |dx: usize, dy: usize, dz: usize| at(i + dx, j + dy, k + dz);
                if (i, j, k) == (N - 1, N - 1, Z.len() - 2) {
                    let apex = c(0, 0, 0);
                    for base in [
                        [c(1, 0, 0), c(1, 1, 0), c(1, 1, 1), c(1, 0, 1)],
                        [c(0, 1, 0), c(0, 1, 1), c(1, 1, 1), c(1, 1, 0)],
                        [c(0, 0, 1), c(1, 0, 1), c(1, 1, 1), c(0, 1, 1)],
                    ] {
                        let [p, q, r, s] = base;
                        block.pyramids.push([p, q, r, s, apex]);
                    }
                    continue;
                }
                for axes in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut d = [0usize; 3];
                    let mut path = vec![c(0, 0, 0)];
                    for a in axes {
                        d[a] = 1;
                        path.push(c(d[0], d[1], d[2]));
                    }
                    block.tets.push([path[0], path[1], path[2], path[3]]);
                }
            }
        }
    }
    // Orient each tet and pyramid positively (the order of its axes, or of
    // the base, decides).
    for t in &mut block.tets {
        let p = t.map(|v| points[v as usize]);
        if orient3d(p[0], p[1], p[2], p[3]) == Sign::Negative {
            t.swap(1, 2);
        }
    }
    for q in &mut block.pyramids {
        if Cell::Pyramid(*q).is_valid(points) != Some(true) {
            q.swap(1, 3);
        }
    }
    block
}

/// The mixed box, and beside it a unit cube of six Kuhn tets as a second
/// part; side sets `floor` (z = 0 of the box), `top` (z = 1 of the box)
/// and each block's `<block>_boundary`.
fn sample() -> VolumeMesh {
    let mut points = Vec::new();
    let mixed = mixed_box(&mut points);
    let base = points.len() as u32;
    for k in 0..2 {
        for j in 0..2 {
            for i in 0..2 {
                points.push([2.0 + i as f64, j as f64, k as f64]);
            }
        }
    }
    let c = |i: u32, j: u32, k: u32| base + k * 4 + j * 2 + i;
    let mut tets = Vec::new();
    for axes in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut d = [0u32; 3];
        let mut path = vec![c(0, 0, 0)];
        for a in axes {
            d[a] = 1;
            path.push(c(d[0], d[1], d[2]));
        }
        let p = [path[0], path[1], path[2], path[3]];
        let q = p.map(|v| points[v as usize]);
        tets.push(if orient3d(q[0], q[1], q[2], q[3]) == Sign::Negative {
            [p[0], p[2], p[1], p[3]]
        } else {
            p
        });
    }
    let mut mesh = VolumeMesh {
        points,
        blocks: vec![mixed, Block::of_tets("cube", tets)],
        side_sets: Vec::new(),
    };
    let sides = mesh.boundary_sides(0);
    let on = |z: f64| -> Vec<(u32, u8)> {
        sides
            .iter()
            .copied()
            .filter(|&(e, s)| {
                let f = mesh.element(e).unwrap().side(s).unwrap();
                f.nodes().iter().all(|&v| mesh.points[v as usize][2] == z)
            })
            .collect()
    };
    let (floor, top) = (on(0.0), on(1.0));
    mesh.side_sets.push(SideSet {
        name: "floor".into(),
        sides: floor,
    });
    mesh.side_sets.push(SideSet {
        name: "top".into(),
        sides: top,
    });
    mesh.add_boundary_side_sets();
    mesh
}

/// A face's area vector by Newell's method (right-hand rule).
fn area_vector(points: &[Point3], face: &[u32]) -> Point3 {
    let mut s = [0.0; 3];
    for (i, &a) in face.iter().enumerate() {
        let b = face[(i + 1) % face.len()];
        s = add(s, cross(points[a as usize], points[b as usize]));
    }
    scale(s, 0.5)
}

fn average(points: &[Point3], nodes: &[u32]) -> Point3 {
    let sum = nodes
        .iter()
        .fold([0.0; 3], |s, &v| add(s, points[v as usize]));
    scale(sum, 1.0 / nodes.len() as f64)
}

/// The cells of type `kind` read back, as 0-based node lists.
fn cells_of(mesh: &VolumeMesh, kind: CellType) -> Vec<Vec<u32>> {
    mesh.elements()
        .filter(|c| c.kind() == kind)
        .map(|c| c.nodes().to_vec())
        .collect()
}

#[test]
fn the_sample_is_valid_and_its_faces_match() {
    let mesh = sample();
    assert!(mesh.validate(10).is_empty(), "{:?}", mesh.validate(10));
    let b = &mesh.blocks[0];
    assert_eq!((b.tets.len(), b.wedges.len(), b.pyramids.len()), (42, 8, 3));
    assert!((mesh.volume() - 2.0).abs() < 1e-12, "{}", mesh.volume());
    let f = mesh.faces().unwrap();
    f.check(mesh.points.len()).unwrap();
    assert_eq!(f.shape, CellShape::Mixed);
    assert_eq!(f.cells, 42 + 8 + 3 + 6);
    // Every cell closed, its faces out of it: the area vectors sum to zero
    // and each points away from the cell's centre.
    let cell_faces = f.cell_faces();
    let elements: Vec<Cell> = mesh.elements().collect();
    for (c, cell) in elements.iter().enumerate() {
        let centre = average(&mesh.points, cell.nodes());
        let mut sum = [0.0; 3];
        let faces = cell_faces.get(c);
        assert_eq!(faces.len(), usize::from(cell.side_count()), "cell {c}");
        for &k in faces {
            let mut a = area_vector(&mesh.points, f.faces.get(k as usize));
            if f.owner[k as usize] as usize != c {
                a = scale(a, -1.0);
            }
            let out = sub(average(&mesh.points, f.faces.get(k as usize)), centre);
            assert!(dot(a, out) > 0.0, "cell {c}, face {k} inward");
            sum = add(sum, a);
        }
        assert!(
            sum.iter().all(|x| x.abs() < 1e-12),
            "cell {c} open: {sum:?}"
        );
    }
    // The quads: the prisms' sides (each square's two prisms share their
    // diagonal one) and the pyramids' bases, which are on the boundary.
    let quads =
        |range: std::ops::Range<usize>| range.filter(|&k| f.faces.get(k).len() == 4).count();
    assert_eq!(quads(0..f.internal()), 4 + 4); // 4 diagonals, 4 between squares
    assert_eq!(quads(f.internal()..f.faces.len()), 8 + 3); // walls, bases
    let patches: Vec<(&str, usize)> = f
        .patches
        .iter()
        .map(|p| (p.name.as_str(), p.count))
        .collect();
    assert_eq!(
        patches,
        vec![
            ("floor", 8),
            ("top", 6 + 1),
            ("box_boundary", 8 + 8 * 2 + 1 + 1 + 2 * 6),
            ("cube_boundary", 12)
        ],
    );
}

#[test]
fn exodus_holds_a_block_per_type() {
    let mesh = sample();
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("mixed.exo");
    let mut log = RecordLog::new();
    write_exodus(&path, &mesh, &ExodusOptions::default(), &mut log).unwrap();
    assert!(log.records().is_empty(), "{:?}", log.records());
    let (ds, _) = FileReader::open(&path).unwrap().close();
    let mut r = FileReader::open(&path).unwrap();
    assert_eq!(ds.dim_size("num_el_blk"), Some(4));
    assert_eq!(ds.dim_size("num_elem"), Some(mesh.element_count()));
    let names: Vec<String> = r
        .read_var_u8("eb_names")
        .unwrap()
        .chunks(33)
        .map(|c| String::from_utf8_lossy(c).trim_end_matches('\0').to_owned())
        .collect();
    assert_eq!(names, ["box", "box_layers", "box_pyramids", "cube"]);
    let kinds = [
        (CellType::Tetrahedron, 0),
        (CellType::Wedge, 0),
        (CellType::Pyramid, 0),
        (CellType::Tetrahedron, 1),
    ];
    // Each block's type and connectivity; together, in order, every cell.
    let mut read: Vec<Cell> = Vec::new();
    for (k, &(kind, block)) in kinds.iter().enumerate() {
        let k = k + 1;
        assert_eq!(
            ds.get_var_attr_as_string(&format!("connect{k}"), "elem_type")
                .as_deref(),
            Some(kind.exodus_name())
        );
        assert_eq!(
            ds.dim_size(&format!("num_nod_per_el{k}")),
            Some(kind.nodes())
        );
        let conn = r.read_var_i32(&format!("connect{k}")).unwrap();
        let cells: Vec<Vec<u32>> = conn
            .chunks(kind.nodes())
            .map(|c| c.iter().map(|&v| (v - 1) as u32).collect())
            .collect();
        let expected: Vec<Vec<u32>> = mesh.blocks[block]
            .cells()
            .filter(|c| c.kind() == kind)
            .map(|c| c.nodes().to_vec())
            .collect();
        assert_eq!(cells, expected, "block {k}");
        for c in cells {
            read.push(match kind {
                CellType::Tetrahedron => Cell::Tet([c[0], c[1], c[2], c[3]]),
                CellType::Wedge => Cell::Wedge([c[0], c[1], c[2], c[3], c[4], c[5]]),
                CellType::Pyramid => Cell::Pyramid([c[0], c[1], c[2], c[3], c[4]]),
            });
        }
    }
    assert_eq!(read, mesh.elements().collect::<Vec<_>>());
    // Side sets: each side, by the Exodus table of its element's type on
    // the connectivity read back, points out of its element, on its plane.
    let count = ds.dim_size("num_side_sets").unwrap();
    assert_eq!(count, mesh.side_sets.len());
    for (k, set) in mesh.side_sets.iter().enumerate() {
        let k = k + 1;
        let elems = r.read_var_i32(&format!("elem_ss{k}")).unwrap();
        let sides = r.read_var_i32(&format!("side_ss{k}")).unwrap();
        assert_eq!(elems.len(), set.sides.len());
        for (&e, &s) in elems.iter().zip(&sides) {
            let cell = read[(e - 1) as usize];
            let face = cell.side(s as u8).unwrap();
            let a = area_vector(&mesh.points, face.nodes());
            let out = sub(
                average(&mesh.points, face.nodes()),
                average(&mesh.points, cell.nodes()),
            );
            assert!(dot(a, out) > 0.0, "{} side {e}/{s}", set.name);
            let z = |v: &u32| mesh.points[*v as usize][2];
            match set.name.as_str() {
                "floor" => assert!(face.nodes().iter().all(|v| z(v) == 0.0)),
                "top" => assert!(face.nodes().iter().all(|v| z(v) == 1.0)),
                _ => {}
            }
        }
    }
}

#[test]
fn gmsh_vtu_and_meshb_hold_every_type() {
    let mesh = sample();
    let (tets, wedges, pyramids) = (
        cells_of(&mesh, CellType::Tetrahedron),
        cells_of(&mesh, CellType::Wedge),
        cells_of(&mesh, CellType::Pyramid),
    );

    // Gmsh: a volume entity per block, an element block per type in it.
    let text = msh::msh_text(&mesh);
    let parsed = mshio::parse_msh_bytes(text.as_bytes()).unwrap();
    let elements = parsed.data.elements.unwrap();
    let mut by_type: BTreeMap<String, Vec<Vec<u32>>> = BTreeMap::new();
    for block in &elements.element_blocks {
        for e in &block.elements {
            by_type
                .entry(format!("{}:{:?}", block.entity_dim, block.element_type))
                .or_default()
                .push(e.nodes.iter().map(|&v| (v - 1) as u32).collect());
        }
    }
    let get = |k: &str| by_type.get(k).cloned().unwrap_or_default();
    // In block order: the box's tets, then the cube's.
    let mut gmsh_tets = get("3:Tet4");
    gmsh_tets.sort();
    let mut all_tets = tets.clone();
    all_tets.sort();
    assert_eq!(gmsh_tets, all_tets);
    assert_eq!(get("3:Pri6"), wedges);
    assert_eq!(get("3:Pyr5"), pyramids);
    let boundary: usize = mesh.side_sets.iter().map(|s| s.sides.len()).sum();
    assert_eq!(get("2:Tri3").len() + get("2:Qua4").len(), boundary);
    // Per side set: the box's 11 (the prisms' walls, the pyramids' bases), and
    // the top's pyramid base again.
    assert_eq!(get("2:Qua4").len(), 8 + 3 + 1);

    // VTU: each cell's type and nodes, in global order.
    let dir = tempfile::tempdir().unwrap();
    let path = dir.path().join("mixed.vtu");
    std::fs::write(&path, vtu::vtu_text(&mesh)).unwrap();
    let vtk = vtkio::Vtk::import(&path).unwrap();
    let vtkio::model::DataSet::UnstructuredGrid { pieces, .. } = vtk.data else {
        panic!("not an unstructured grid");
    };
    let piece = pieces[0].load_piece_data(None).unwrap();
    let (n, legacy) = piece.cells.cell_verts.into_legacy();
    assert_eq!(n as usize, mesh.element_count());
    let mut at = 0;
    for (cell, kind) in mesh.elements().zip(&piece.cells.types) {
        let len = legacy[at] as usize;
        assert_eq!(&legacy[at + 1..at + 1 + len], cell.nodes());
        at += len + 1;
        let expected = match cell.kind() {
            CellType::Tetrahedron => vtkio::model::CellType::Tetra,
            CellType::Wedge => vtkio::model::CellType::Wedge,
            CellType::Pyramid => vtkio::model::CellType::Pyramid,
        };
        assert_eq!(*kind, expected);
    }

    // .meshb: every element keyword, references the blocks and patches.
    let file = meshb::meshb(&mesh).unwrap();
    let (read, error) = meshb::read_meshb(&file.bytes);
    assert_eq!(error, None);
    let f = mesh.faces().unwrap();
    let refs = |v: &[i64]| {
        v.iter().fold(BTreeMap::new(), |mut m, &r| {
            *m.entry(r).or_insert(0) += 1;
            m
        })
    };
    assert_eq!(read.tetrahedra.len(), tets.len());
    assert_eq!(read.prisms.len(), wedges.len());
    assert_eq!(read.pyramids.len(), pyramids.len());
    assert_eq!(
        refs(&read.prisms.iter().map(|p| p.1).collect::<Vec<_>>()),
        BTreeMap::from([(1, 8)])
    );
    assert_eq!(
        read.triangles.len() + read.quadrilaterals.len(),
        f.faces.len() - f.internal()
    );
    assert_eq!(read.quadrilaterals.len(), 8 + 3);
    assert!(file.refs.contains("tetrahedra 2 cube"));
    // The nodes as ours, 1-based (every point is used, so none renumbered).
    let one_based = |c: &[u32]| c.iter().map(|&v| u64::from(v) + 1).collect::<Vec<_>>();
    assert_eq!(
        read.prisms.iter().map(|p| p.0.to_vec()).collect::<Vec<_>>(),
        wedges.iter().map(|w| one_based(w)).collect::<Vec<_>>()
    );
    assert_eq!(
        read.pyramids
            .iter()
            .map(|p| p.0.to_vec())
            .collect::<Vec<_>>(),
        pyramids.iter().map(|w| one_based(w)).collect::<Vec<_>>()
    );
}

#[test]
fn openfoam_and_fluent_hold_quads_and_cell_types() {
    let mesh = sample();
    let mut log = RecordLog::new();
    let files = foam::foam_files(&mesh, &mut log).unwrap();
    let text = fluent::fluent_text(&mesh, &mut log).unwrap();
    let bytes = meshb::meshb(&mesh).unwrap();
    assert!(log.records().is_empty(), "{:?}", log.records());
    let faces = &files.iter().find(|(n, _)| *n == foam::FACES).unwrap().1;
    assert_eq!(faces.matches("\n4(").count(), 4 + 4 + 8 + 3);
    // Fluent: the box's zone mixed (its cells' types listed: 42 tets,
    // then 8 wedges, then 3 pyramids), the cube's of tetrahedra; the
    // interior's and the walls' faces mixed triangles and quads.
    let types: Vec<String> = std::iter::repeat_n("2", 42)
        .chain(std::iter::repeat_n("6", 8))
        .chain(std::iter::repeat_n("5", 3))
        .map(str::to_owned)
        .collect();
    assert!(text.contains("(12 (2 1 35 1 0)(\n"), "{}", &text[..400]);
    let list: String = types.chunks(32).map(|c| c.join(" ") + "\n").collect();
    assert!(text.contains(&format!("(12 (2 1 35 1 0)(\n{list}))")));
    assert!(text.contains("(12 (3 36 3b 1 2))"));
    assert!(text.contains(" 2 0)(\n"), "an interior zone of mixed faces");
    if let Some(root) = std::env::var_os("SUITE_FOAM_DIR").filter(|d| !d.is_empty()) {
        let case = std::path::Path::new(&root).join("mixed_box");
        for (file, text) in &files {
            let path = case.join(file);
            std::fs::create_dir_all(path.parent().unwrap()).unwrap();
            std::fs::write(&path, text).unwrap();
        }
        std::fs::write(case.join("mesh_fluent.msh"), &text).unwrap();
        std::fs::write(case.join("mesh.meshb"), &bytes.bytes).unwrap();
        std::fs::write(case.join("mesh_refs.txt"), &bytes.refs).unwrap();
    }
}
