//! Gmsh MSH 4.1 (ASCII) writer.
//!
//! Each element block becomes a volume entity carrying a physical volume of
//! the same name (tag = block number), with an element block per cell type
//! (tetrahedra, then prisms, then pyramids); each side set becomes a surface
//! entity carrying a physical surface (tag = set number) with one outward
//! face per side, its triangles then its quads. All nodes are listed in one
//! block on the first volume entity. Gmsh's node orders for the
//! tetrahedron, the prism and the pyramid match ours (Exodus's).

use std::fmt::Write as _;

use mesher_core::mesh::{Block, CellType, VolumeMesh};

/// Gmsh element type numbers.
const GMSH_TRIANGLE: u32 = 2;
const GMSH_QUADRANGLE: u32 = 3;
const GMSH_TETRAHEDRON: u32 = 4;
const GMSH_PRISM: u32 = 6;
const GMSH_PYRAMID: u32 = 7;

fn gmsh_type(kind: CellType) -> u32 {
    match kind {
        CellType::Tetrahedron => GMSH_TETRAHEDRON,
        CellType::Wedge => GMSH_PRISM,
        CellType::Pyramid => GMSH_PYRAMID,
    }
}

/// A block's cells of type `kind`, as node lists.
fn cells_of(block: &Block, kind: CellType) -> Vec<Vec<u32>> {
    match kind {
        CellType::Tetrahedron => block.tets.iter().map(|c| c.to_vec()).collect(),
        CellType::Wedge => block.wedges.iter().map(|c| c.to_vec()).collect(),
        CellType::Pyramid => block.pyramids.iter().map(|c| c.to_vec()).collect(),
    }
}

fn bbox(points: impl Iterator<Item = [f64; 3]>) -> [f64; 6] {
    let mut b = [
        f64::INFINITY,
        f64::INFINITY,
        f64::INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
        f64::NEG_INFINITY,
    ];
    let mut any = false;
    for p in points {
        any = true;
        for k in 0..3 {
            b[k] = b[k].min(p[k]);
            b[k + 3] = b[k + 3].max(p[k]);
        }
    }
    if any { b } else { [0.0; 6] }
}

fn quoted(name: &str) -> String {
    format!("\"{}\"", name.replace('"', "'"))
}

/// Render `mesh` as MSH 4.1 text. Deterministic.
#[must_use]
pub fn msh_text(mesh: &VolumeMesh) -> String {
    let elements: Vec<_> = mesh.elements().collect();
    let point = |v: u32| mesh.points.get(v as usize).copied().unwrap_or([0.0; 3]);
    // Each set's faces: its triangles, then its quads.
    let set_faces: Vec<[Vec<Vec<u32>>; 2]> = mesh
        .side_sets
        .iter()
        .map(|set| {
            let faces: Vec<Vec<u32>> = set
                .sides
                .iter()
                .filter_map(|&(e, s)| elements.get(e as usize).and_then(|c| c.side(s)))
                .map(|f| f.nodes().to_vec())
                .collect();
            let (tris, quads) = faces.into_iter().partition(|f| f.len() == 3);
            [tris, quads]
        })
        .collect();

    let mut s = String::new();
    let _ = writeln!(s, "$MeshFormat\n4.1 0 8\n$EndMeshFormat");

    let _ = writeln!(s, "$PhysicalNames");
    let _ = writeln!(s, "{}", mesh.blocks.len() + mesh.side_sets.len());
    for (i, set) in mesh.side_sets.iter().enumerate() {
        let _ = writeln!(s, "2 {} {}", i + 1, quoted(&set.name));
    }
    for (i, block) in mesh.blocks.iter().enumerate() {
        let _ = writeln!(s, "3 {} {}", i + 1, quoted(&block.name));
    }
    let _ = writeln!(s, "$EndPhysicalNames");

    let _ = writeln!(s, "$Entities");
    let _ = writeln!(s, "0 0 {} {}", mesh.side_sets.len(), mesh.blocks.len());
    for (i, faces) in set_faces.iter().enumerate() {
        let b = bbox(faces.iter().flatten().flatten().map(|&v| point(v)));
        let _ = writeln!(
            s,
            "{} {} {} {} {} {} {} 1 {} 0",
            i + 1,
            b[0],
            b[1],
            b[2],
            b[3],
            b[4],
            b[5],
            i + 1
        );
    }
    for (i, block) in mesh.blocks.iter().enumerate() {
        let b = bbox(block.cells().flat_map(|c| c.nodes().to_vec()).map(point));
        let _ = writeln!(
            s,
            "{} {} {} {} {} {} {} 1 {} 0",
            i + 1,
            b[0],
            b[1],
            b[2],
            b[3],
            b[4],
            b[5],
            i + 1
        );
    }
    let _ = writeln!(s, "$EndEntities");

    let n = mesh.points.len();
    let _ = writeln!(s, "$Nodes");
    if n == 0 {
        let _ = writeln!(s, "0 0 0 0");
    } else {
        let _ = writeln!(s, "1 {n} 1 {n}");
        let _ = writeln!(s, "3 1 0 {n}");
        for i in 1..=n {
            let _ = writeln!(s, "{i}");
        }
        for p in &mesh.points {
            let _ = writeln!(s, "{} {} {}", p[0], p[1], p[2]);
        }
    }
    let _ = writeln!(s, "$EndNodes");

    let blocks = mesh
        .blocks
        .iter()
        .map(|b| CellType::ALL.iter().filter(|&&k| b.count(k) > 0).count())
        .sum::<usize>()
        + set_faces.iter().flatten().filter(|f| !f.is_empty()).count();
    let total = elements.len() + set_faces.iter().flatten().map(Vec::len).sum::<usize>();
    let _ = writeln!(s, "$Elements");
    let _ = writeln!(s, "{blocks} {total} {} {total}", u32::from(total > 0));
    let mut tag = 1usize;
    let mut line = |s: &mut String, nodes: &[u32]| {
        let _ = write!(s, "{tag}");
        for &v in nodes {
            let _ = write!(s, " {}", v + 1);
        }
        let _ = writeln!(s);
        tag += 1;
    };
    for (i, block) in mesh.blocks.iter().enumerate() {
        for kind in CellType::ALL {
            let cells = cells_of(block, kind);
            if cells.is_empty() {
                continue;
            }
            let _ = writeln!(s, "3 {} {} {}", i + 1, gmsh_type(kind), cells.len());
            for c in &cells {
                line(&mut s, c);
            }
        }
    }
    for (i, faces) in set_faces.iter().enumerate() {
        for (shape, faces) in [GMSH_TRIANGLE, GMSH_QUADRANGLE].into_iter().zip(faces) {
            if faces.is_empty() {
                continue;
            }
            let _ = writeln!(s, "2 {} {shape} {}", i + 1, faces.len());
            for f in faces {
                line(&mut s, f);
            }
        }
    }
    let _ = writeln!(s, "$EndElements");
    s
}
