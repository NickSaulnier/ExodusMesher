//! VTK XML UnstructuredGrid (.vtu, ASCII) writer: points, tetrahedra
//! (VTK type 10, same node order as ours) and a `block` cell array holding
//! each tet's 1-based block number. A polyhedral mesh ([`vtu_poly_text`])
//! has `VTK_POLYHEDRON` cells (type 42): each cell's points in
//! `connectivity`, and its faces, out of the cell, in `faces` and
//! `faceoffsets`.

use std::fmt::Write as _;

use mesher_core::mesh::{CellType, PolyMesh, VolumeMesh};

const VTK_TETRA: u8 = 10;
const VTK_WEDGE: u8 = 13;
const VTK_PYRAMID: u8 = 14;

/// The VTK cell type of a cell: VTK's tetrahedron, wedge and pyramid take
/// their nodes in our (Exodus's) order.
fn vtk_type(kind: CellType) -> u8 {
    match kind {
        CellType::Tetrahedron => VTK_TETRA,
        CellType::Wedge => VTK_WEDGE,
        CellType::Pyramid => VTK_PYRAMID,
    }
}
const VTK_POLYHEDRON: u8 = 42;

/// One part's boundary-layer prisms, for [`vtu_layers_text`].
#[derive(Debug, Clone, Copy)]
pub struct LayerPart<'a> {
    /// The part's 1-based number.
    pub part: u32,
    pub points: &'a [[f64; 3]],
    /// Each prism's bottom (oriented away from its top) and then its top.
    pub prisms: &'a [[u32; 6]],
    /// Each prism's layer (1 at the wall) and wall face.
    pub layer: &'a [u32],
    pub face: &'a [u32],
    /// Per wall face, the layers built and the layers its columns allow.
    pub face_built: &'a [u32],
    pub face_allowed: &'a [u32],
}

/// Render boundary-layer prisms as .vtu text: every prism a `VTK_WEDGE`
/// (type 13; VTK's base is oriented towards the top, ours away from it, so
/// both triangles are written reversed), the parts' points one after
/// another, and cell arrays `part`,
/// `layer`, `face_layers` (the layers its face got) and `face_allowed` (the
/// layers its face's columns allow). Deterministic.
#[must_use]
pub fn vtu_layers_text(parts: &[LayerPart<'_>]) -> String {
    let n_points: usize = parts.iter().map(|p| p.points.len()).sum();
    let n_cells: usize = parts.iter().map(|p| p.prisms.len()).sum();
    let mut s = String::new();
    let _ = writeln!(s, r#"<?xml version="1.0"?>"#);
    let _ = writeln!(
        s,
        r#"<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">"#
    );
    let _ = writeln!(s, "  <UnstructuredGrid>");
    let _ = writeln!(
        s,
        r#"    <Piece NumberOfPoints="{n_points}" NumberOfCells="{n_cells}">"#
    );
    let _ = writeln!(s, "      <Points>");
    let _ = write!(
        s,
        r#"        <DataArray type="Float64" NumberOfComponents="3" format="ascii">"#
    );
    for part in parts {
        for p in part.points {
            let _ = write!(s, " {} {} {}", p[0], p[1], p[2]);
        }
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = writeln!(s, "      </Points>");
    let _ = writeln!(s, "      <Cells>");
    let _ = write!(
        s,
        r#"        <DataArray type="Int64" Name="connectivity" format="ascii">"#
    );
    let mut base = 0u64;
    for part in parts {
        for q in part.prisms {
            for k in [0, 2, 1, 3, 5, 4] {
                let _ = write!(s, " {}", base + u64::from(q[k]));
            }
        }
        base += part.points.len() as u64;
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = write!(
        s,
        r#"        <DataArray type="Int64" Name="offsets" format="ascii">"#
    );
    for k in 1..=n_cells {
        let _ = write!(s, " {}", 6 * k);
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = write!(
        s,
        r#"        <DataArray type="UInt8" Name="types" format="ascii">"#
    );
    for _ in 0..n_cells {
        let _ = write!(s, " {VTK_WEDGE}");
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = writeln!(s, "      </Cells>");
    let _ = writeln!(s, r#"      <CellData Scalars="layer">"#);
    let array = |s: &mut String, name: &str, value: &dyn Fn(&LayerPart<'_>, usize) -> u32| {
        let _ = write!(
            s,
            r#"        <DataArray type="Int32" Name="{name}" format="ascii">"#
        );
        for part in parts {
            for i in 0..part.prisms.len() {
                let _ = write!(s, " {}", value(part, i));
            }
        }
        let _ = writeln!(s, " </DataArray>");
    };
    let face = |p: &LayerPart<'_>, i: usize| p.face.get(i).copied().unwrap_or(0) as usize;
    array(&mut s, "part", &|p, _| p.part);
    array(&mut s, "layer", &|p, i| {
        p.layer.get(i).copied().unwrap_or(0)
    });
    array(&mut s, "face_layers", &|p, i| {
        p.face_built.get(face(p, i)).copied().unwrap_or(0)
    });
    array(&mut s, "face_allowed", &|p, i| {
        p.face_allowed.get(face(p, i)).copied().unwrap_or(0)
    });
    let _ = writeln!(s, "      </CellData>");
    let _ = writeln!(s, "    </Piece>");
    let _ = writeln!(s, "  </UnstructuredGrid>");
    let _ = writeln!(s, "</VTKFile>");
    s
}

/// Render `mesh` as .vtu text: tetrahedra, wedges (`VTK_WEDGE`, 13) and
/// pyramids (`VTK_PYRAMID`, 14) in global element order, each cell's
/// 1-based block in `block`. Deterministic.
#[must_use]
pub fn vtu_text(mesh: &VolumeMesh) -> String {
    let n_cells = mesh.element_count();
    let mut s = String::new();
    let _ = writeln!(s, r#"<?xml version="1.0"?>"#);
    let _ = writeln!(
        s,
        r#"<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">"#
    );
    let _ = writeln!(s, "  <UnstructuredGrid>");
    let _ = writeln!(
        s,
        r#"    <Piece NumberOfPoints="{}" NumberOfCells="{n_cells}">"#,
        mesh.points.len()
    );

    let _ = writeln!(s, "      <Points>");
    let _ = write!(
        s,
        r#"        <DataArray type="Float64" NumberOfComponents="3" format="ascii">"#
    );
    for p in &mesh.points {
        let _ = write!(s, " {} {} {}", p[0], p[1], p[2]);
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = writeln!(s, "      </Points>");

    let _ = writeln!(s, "      <Cells>");
    let _ = write!(
        s,
        r#"        <DataArray type="Int64" Name="connectivity" format="ascii">"#
    );
    for c in mesh.elements() {
        for &v in c.nodes() {
            let _ = write!(s, " {v}");
        }
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = write!(
        s,
        r#"        <DataArray type="Int64" Name="offsets" format="ascii">"#
    );
    let mut end = 0usize;
    for c in mesh.elements() {
        end += c.nodes().len();
        let _ = write!(s, " {end}");
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = write!(
        s,
        r#"        <DataArray type="UInt8" Name="types" format="ascii">"#
    );
    for c in mesh.elements() {
        let _ = write!(s, " {}", vtk_type(c.kind()));
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = writeln!(s, "      </Cells>");

    let _ = writeln!(s, r#"      <CellData Scalars="block">"#);
    let _ = write!(
        s,
        r#"        <DataArray type="Int32" Name="block" format="ascii">"#
    );
    for (i, block) in mesh.blocks.iter().enumerate() {
        for _ in 0..block.len() {
            let _ = write!(s, " {}", i + 1);
        }
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = writeln!(s, "      </CellData>");
    let _ = writeln!(s, "    </Piece>");
    let _ = writeln!(s, "  </UnstructuredGrid>");
    let _ = writeln!(s, "</VTKFile>");
    s
}

/// Render a polyhedral mesh (`cells` `dual`) as .vtu text: every cell a
/// `VTK_POLYHEDRON`, its points (each once, in the order its faces meet
/// them) in `connectivity`, its faces in `faces` (per cell: the face count,
/// then each face's point count and points, ordered out of the cell) with
/// `faceoffsets` (where each cell's list ends), and its 1-based block in
/// `block`. Deterministic.
#[must_use]
pub fn vtu_poly_text(mesh: &PolyMesh) -> String {
    let f = &mesh.faces;
    let cell_faces = f.cell_faces();
    let n_cells = f.cells;
    let mut connectivity: Vec<u32> = Vec::new();
    let mut offsets: Vec<usize> = Vec::with_capacity(n_cells);
    let mut faces: Vec<u32> = Vec::new();
    let mut face_offsets: Vec<usize> = Vec::with_capacity(n_cells);
    let mut seen: Vec<u32> = Vec::new();
    for c in 0..n_cells {
        let list = cell_faces.get(c);
        faces.push(list.len() as u32);
        seen.clear();
        for &k in list {
            let nodes = f.faces.get(k as usize);
            faces.push(nodes.len() as u32);
            let outward = f.owner.get(k as usize) == Some(&(c as u32));
            let ordered: Vec<u32> = if outward {
                nodes.to_vec()
            } else {
                nodes.iter().rev().copied().collect()
            };
            for &v in &ordered {
                if !seen.contains(&v) {
                    seen.push(v);
                }
            }
            faces.extend(ordered);
        }
        connectivity.extend_from_slice(&seen);
        offsets.push(connectivity.len());
        face_offsets.push(faces.len());
    }

    let mut s = String::new();
    let _ = writeln!(s, r#"<?xml version="1.0"?>"#);
    let _ = writeln!(
        s,
        r#"<VTKFile type="UnstructuredGrid" version="1.0" byte_order="LittleEndian" header_type="UInt64">"#
    );
    let _ = writeln!(s, "  <UnstructuredGrid>");
    let _ = writeln!(
        s,
        r#"    <Piece NumberOfPoints="{}" NumberOfCells="{n_cells}">"#,
        mesh.points.len()
    );
    let _ = writeln!(s, "      <Points>");
    let _ = write!(
        s,
        r#"        <DataArray type="Float64" NumberOfComponents="3" format="ascii">"#
    );
    for p in &mesh.points {
        let _ = write!(s, " {} {} {}", p[0], p[1], p[2]);
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = writeln!(s, "      </Points>");
    let _ = writeln!(s, "      <Cells>");
    let array =
        |s: &mut String, kind: &str, name: &str, values: &mut dyn Iterator<Item = String>| {
            let _ = write!(
                s,
                r#"        <DataArray type="{kind}" Name="{name}" format="ascii">"#
            );
            for v in values {
                let _ = write!(s, " {v}");
            }
            let _ = writeln!(s, " </DataArray>");
        };
    array(
        &mut s,
        "Int64",
        "connectivity",
        &mut connectivity.iter().map(u32::to_string),
    );
    array(
        &mut s,
        "Int64",
        "offsets",
        &mut offsets.iter().map(usize::to_string),
    );
    array(
        &mut s,
        "UInt8",
        "types",
        &mut (0..n_cells).map(|_| VTK_POLYHEDRON.to_string()),
    );
    array(
        &mut s,
        "Int64",
        "faces",
        &mut faces.iter().map(u32::to_string),
    );
    array(
        &mut s,
        "Int64",
        "faceoffsets",
        &mut face_offsets.iter().map(usize::to_string),
    );
    let _ = writeln!(s, "      </Cells>");
    let _ = writeln!(s, r#"      <CellData Scalars="block">"#);
    let mut blocks = f
        .zones
        .iter()
        .enumerate()
        .flat_map(|(i, z)| std::iter::repeat_n((i + 1).to_string(), z.count));
    array(&mut s, "Int32", "block", &mut blocks);
    let _ = writeln!(s, "      </CellData>");
    let _ = writeln!(s, "    </Piece>");
    let _ = writeln!(s, "  </UnstructuredGrid>");
    let _ = writeln!(s, "</VTKFile>");
    s
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wedges_are_written_in_vtk_order() {
        // One prism: its base (oriented down, away from the top) at z = 0,
        // its top at z = 1. VTK wants the base towards the top: reversed.
        let points = [
            [0.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [1.0, 0.0, 1.0],
        ];
        let part = LayerPart {
            part: 2,
            points: &points,
            prisms: &[[0, 1, 2, 3, 4, 5]],
            layer: &[1],
            face: &[0],
            face_built: &[3],
            face_allowed: &[4],
        };
        let s = vtu_layers_text(&[part]);
        assert!(s.contains(r#"NumberOfPoints="6" NumberOfCells="1""#), "{s}");
        assert!(
            s.contains(r#"Name="connectivity" format="ascii"> 0 2 1 3 5 4 </DataArray>"#),
            "{s}"
        );
        assert!(
            s.contains(r#"Name="types" format="ascii"> 13 </DataArray>"#),
            "{s}"
        );
        assert!(
            s.contains(r#"Name="part" format="ascii"> 2 </DataArray>"#),
            "{s}"
        );
        assert!(
            s.contains(r#"Name="face_layers" format="ascii"> 3 </DataArray>"#),
            "{s}"
        );
        assert!(
            s.contains(r#"Name="face_allowed" format="ascii"> 4 </DataArray>"#),
            "{s}"
        );
    }
}
