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

impl<'a> LayerPart<'a> {
    /// Part `part`'s cells as joined (`mesher_core::join::Joined`), with
    /// each wall face's layers kept and allowed.
    #[must_use]
    pub fn of_joined(
        part: u32,
        joined: &'a mesher_core::join::Joined,
        face_built: &'a [u32],
        face_allowed: &'a [u32],
    ) -> LayerPart<'a> {
        LayerPart {
            part,
            points: &joined.points,
            tets: &joined.tets,
            tet_layer: &joined.tet_layer,
            tet_face: &joined.tet_face,
            wedges: &joined.wedges,
            wedge_layer: &joined.wedge_layer,
            wedge_face: &joined.wedge_face,
            pyramids: &joined.pyramids,
            pyramid_layer: &joined.pyramid_layer,
            pyramid_face: &joined.pyramid_face,
            face_built,
            face_allowed,
        }
    }
}

/// A cell array's value of a part's cell, from the cell's layer, wall face
/// and whether it is a pyramid.
type CellValue = dyn for<'p> Fn(&LayerPart<'p>, (u32, usize, u32)) -> u32;

/// One part's boundary-layer cells, for [`vtu_layers_text`].
#[derive(Debug, Clone, Copy)]
pub struct LayerPart<'a> {
    /// The part's 1-based number.
    pub part: u32,
    pub points: &'a [[f64; 3]],
    /// The tets: first those in the layers (where a face's columns keep
    /// different layers), each one's layer and wall face in `tet_layer`
    /// and `tet_face`, then the core's joined to the layers (Milestone 23),
    /// if any.
    pub tets: &'a [[u32; 4]],
    pub tet_layer: &'a [u32],
    pub tet_face: &'a [u32],
    /// The prisms in Exodus order (the bottom facing the top), each one's
    /// layer (1 at the wall) and wall face.
    pub wedges: &'a [[u32; 6]],
    pub wedge_layer: &'a [u32],
    pub wedge_face: &'a [u32],
    /// The pyramids closing the steps (Exodus order, the base facing the
    /// apex), each one's layer and the wall face whose prism it sits on.
    pub pyramids: &'a [[u32; 5]],
    pub pyramid_layer: &'a [u32],
    pub pyramid_face: &'a [u32],
    /// Per wall face, the layers it keeps and the layers its columns allow.
    pub face_built: &'a [u32],
    pub face_allowed: &'a [u32],
}

/// Render boundary-layer cells as .vtu text: each part's prisms
/// (`VTK_WEDGE`, 13), its pyramids (`VTK_PYRAMID`, 14), both in Exodus
/// order, which is VTK's, and the core's tets joined to them (`VTK_TETRA`);
/// the parts' points one after another; and cell arrays `part`, `layer`,
/// `face_layers` (the layers its face keeps), `face_allowed` (the layers
/// its face's columns allow; all three 0 for a tet of the core) and `kind`
/// (1 a prism, 2 a pyramid, 3 a tet in the layers, 4 a tet of the core).
/// Deterministic.
#[must_use]
pub fn vtu_layers_text(parts: &[LayerPart<'_>]) -> String {
    let n_points: usize = parts.iter().map(|p| p.points.len()).sum();
    let n_cells: usize = parts
        .iter()
        .map(|p| p.wedges.len() + p.pyramids.len() + p.tets.len())
        .sum();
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
        let cells = part
            .wedges
            .iter()
            .map(|w| w.as_slice())
            .chain(part.pyramids.iter().map(|y| y.as_slice()))
            .chain(part.tets.iter().map(|t| t.as_slice()));
        for c in cells {
            for &v in c {
                let _ = write!(s, " {}", base + u64::from(v));
            }
        }
        base += part.points.len() as u64;
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = write!(
        s,
        r#"        <DataArray type="Int64" Name="offsets" format="ascii">"#
    );
    let mut end = 0usize;
    for part in parts {
        for _ in part.wedges {
            end += 6;
            let _ = write!(s, " {end}");
        }
        for _ in part.pyramids {
            end += 5;
            let _ = write!(s, " {end}");
        }
        for _ in part.tets {
            end += 4;
            let _ = write!(s, " {end}");
        }
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = write!(
        s,
        r#"        <DataArray type="UInt8" Name="types" format="ascii">"#
    );
    for part in parts {
        for _ in part.wedges {
            let _ = write!(s, " {VTK_WEDGE}");
        }
        for _ in part.pyramids {
            let _ = write!(s, " {VTK_PYRAMID}");
        }
        for _ in part.tets {
            let _ = write!(s, " {VTK_TETRA}");
        }
    }
    let _ = writeln!(s, " </DataArray>");
    let _ = writeln!(s, "      </Cells>");
    let _ = writeln!(s, r#"      <CellData Scalars="layer">"#);
    // Each cell's layer and wall face: the wedges', then the pyramids'.
    let cells =
        |p: &LayerPart<'_>| -> Vec<(u32, usize, u32)> {
            let wedges = p
                .wedge_layer
                .iter()
                .zip(p.wedge_face)
                .map(|(&k, &f)| (k, f as usize, 1));
            let pyramids = p
                .pyramid_layer
                .iter()
                .zip(p.pyramid_face)
                .map(|(&k, &f)| (k, f as usize, 2));
            let tets = p.tets.iter().enumerate().map(|(i, _)| {
                match (p.tet_layer.get(i), p.tet_face.get(i)) {
                    (Some(&k), Some(&f)) => (k, f as usize, 3),
                    _ => (0, usize::MAX, 4),
                }
            });
            wedges.chain(pyramids).chain(tets).collect()
        };
    let array = |s: &mut String, name: &str, value: &CellValue| {
        let _ = write!(
            s,
            r#"        <DataArray type="Int32" Name="{name}" format="ascii">"#
        );
        for part in parts {
            for c in cells(part) {
                let _ = write!(s, " {}", value(part, c));
            }
        }
        let _ = writeln!(s, " </DataArray>");
    };
    array(&mut s, "part", &|p, _| p.part);
    array(&mut s, "layer", &|_, (k, _, _)| k);
    array(&mut s, "face_layers", &|p, (_, f, _)| {
        p.face_built.get(f).copied().unwrap_or(0)
    });
    array(&mut s, "face_allowed", &|p, (_, f, _)| {
        p.face_allowed.get(f).copied().unwrap_or(0)
    });
    array(&mut s, "kind", &|_, (_, _, y)| y);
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
    fn layer_cells_are_written_in_vtk_order() {
        // One prism in Exodus order (its bottom at z = 0 facing its top at
        // z = 1, as VTK wants it), and a pyramid on its side y = 0.
        let points = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [1.0, 0.0, 1.0],
            [0.0, 1.0, 1.0],
            [0.5, -0.5, 0.5],
        ];
        let part = LayerPart {
            part: 2,
            points: &points,
            wedges: &[[0, 1, 2, 3, 4, 5]],
            wedge_layer: &[1],
            wedge_face: &[0],
            tets: &[],
            tet_layer: &[],
            tet_face: &[],
            pyramids: &[[0, 1, 4, 3, 6]],
            pyramid_layer: &[1],
            pyramid_face: &[0],
            face_built: &[3],
            face_allowed: &[4],
        };
        let s = vtu_layers_text(&[part]);
        assert!(s.contains(r#"NumberOfPoints="7" NumberOfCells="2""#), "{s}");
        assert!(
            s.contains(r#"Name="connectivity" format="ascii"> 0 1 2 3 4 5 0 1 4 3 6 </DataArray>"#),
            "{s}"
        );
        assert!(
            s.contains(r#"Name="offsets" format="ascii"> 6 11 </DataArray>"#),
            "{s}"
        );
        assert!(
            s.contains(r#"Name="types" format="ascii"> 13 14 </DataArray>"#),
            "{s}"
        );
        assert!(
            s.contains(r#"Name="part" format="ascii"> 2 2 </DataArray>"#),
            "{s}"
        );
        assert!(
            s.contains(r#"Name="face_layers" format="ascii"> 3 3 </DataArray>"#),
            "{s}"
        );
        assert!(
            s.contains(r#"Name="face_allowed" format="ascii"> 4 4 </DataArray>"#),
            "{s}"
        );
        assert!(
            s.contains(r#"Name="kind" format="ascii"> 1 2 </DataArray>"#),
            "{s}"
        );
    }
}
