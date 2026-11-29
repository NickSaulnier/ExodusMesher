//! Reading a run's mesh back (Milestone 20 stage 4): the `.meshb` file the
//! worker writes (`mesh.meshb`, with `mesh_refs.txt` naming its
//! references), as flat arrays for Python.
//!
//! Cells (tetrahedra, and with boundary layers prisms and pyramids) carry
//! their part, boundary faces (triangles, and quads on the prisms) their
//! patch, each as an index into the names; vertex numbers become 0-based. Names come from the
//! references file beside the mesh (`<stem>_refs.txt`, so `mesh_refs.txt`
//! for `mesh.meshb`); a reference it does not name (or a file without one)
//! is `ref<k>`. Parts and patches are in order of their reference numbers.

use std::collections::BTreeMap;
use std::path::{Path, PathBuf};

use mesher_core::protocol::{MESH_MESHB_FILE, MESH_MESHB_REFS_FILE};
use mesher_io::meshb::{MeshbFile, read_meshb};

/// A volume mesh as read: 0-based, flat.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct MeshData {
    pub points: Vec<[f64; 3]>,
    pub tets: Vec<[u32; 4]>,
    /// Per tetrahedron: its index in `parts`.
    pub tet_parts: Vec<u32>,
    /// Prisms (Exodus order: a bottom triangle, then the top over it) and
    /// pyramids (the base quad, then the apex), each with its part.
    pub prisms: Vec<[u32; 6]>,
    pub prism_parts: Vec<u32>,
    pub pyramids: Vec<[u32; 5]>,
    pub pyramid_parts: Vec<u32>,
    pub parts: Vec<String>,
    pub triangles: Vec<[u32; 3]>,
    /// Per boundary triangle: its index in `patches`.
    pub triangle_patches: Vec<u32>,
    /// Boundary quads (the prisms' sides), each with its patch.
    pub quads: Vec<[u32; 4]>,
    pub quad_patches: Vec<u32>,
    pub patches: Vec<String>,
}

/// Why a mesh could not be read.
#[derive(Debug)]
pub enum ReadError {
    /// The file could not be read (missing, unreadable).
    Io(PathBuf, std::io::Error),
    /// The file is not a mesh this reader can follow.
    Invalid(PathBuf, String),
}

impl std::fmt::Display for ReadError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            ReadError::Io(p, e) => write!(f, "{}: {e}", p.display()),
            ReadError::Invalid(p, e) => write!(f, "{}: {e}", p.display()),
        }
    }
}

impl std::error::Error for ReadError {}

/// The mesh file and its references file for `path`: a run's output
/// directory (its `mesh.meshb`) or a `.meshb` file.
#[must_use]
pub fn mesh_files(path: &Path) -> (PathBuf, PathBuf) {
    if path.is_dir() {
        return (path.join(MESH_MESHB_FILE), path.join(MESH_MESHB_REFS_FILE));
    }
    let stem = path.file_stem().and_then(|s| s.to_str()).unwrap_or("mesh");
    let refs = path.with_file_name(format!("{stem}_refs.txt"));
    (path.to_path_buf(), refs)
}

/// Read the mesh at `path` (a run's output directory or a `.meshb` file).
///
/// # Errors
/// The file cannot be read, or is not a complete volume mesh (a reading
/// problem, a vertex number out of range).
pub fn read_mesh(path: &Path) -> Result<MeshData, ReadError> {
    let (file, refs) = mesh_files(path);
    let bytes = std::fs::read(&file).map_err(|e| ReadError::Io(file.clone(), e))?;
    // A missing references file leaves the references unnamed.
    let names = match std::fs::read_to_string(&refs) {
        Ok(text) => text,
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => String::new(),
        Err(e) => return Err(ReadError::Io(refs, e)),
    };
    mesh_from_bytes(&bytes, &names).map_err(|e| ReadError::Invalid(file, e))
}

/// The mesh in `.meshb` bytes, named by the references file's text.
///
/// # Errors
/// As [`read_mesh`], as a message.
pub fn mesh_from_bytes(bytes: &[u8], refs: &str) -> Result<MeshData, String> {
    let (file, error) = read_meshb(bytes);
    if let Some(e) = error {
        return Err(format!("at byte {}: {}", e.offset, e.reason));
    }
    convert(&file, refs)
}

/// The names `refs` gives each reference of `kind` (`tetrahedra` or
/// `triangles`): lines `<kind> <ref> <name>`, the name the rest of the line.
fn names(refs: &str, kind: &str) -> BTreeMap<i64, String> {
    let mut out = BTreeMap::new();
    for line in refs.lines() {
        let mut it = line.splitn(3, ' ');
        if let (Some(k), Some(r), Some(name)) = (it.next(), it.next(), it.next())
            && k == kind
            && let Ok(r) = r.parse::<i64>()
        {
            out.entry(r).or_insert_with(|| name.to_owned());
        }
    }
    out
}

/// Each element's group index, and the groups' names: every reference used
/// or named (a named one may have no elements), in order of number.
fn groups(references: &[i64], named: &BTreeMap<i64, String>) -> (Vec<u32>, Vec<String>) {
    let used: BTreeMap<i64, u32> = {
        let mut refs: Vec<i64> = references.to_vec();
        refs.extend(named.keys());
        refs.sort_unstable();
        refs.dedup();
        refs.into_iter().zip(0u32..).collect()
    };
    let index = references
        .iter()
        .map(|r| used.get(r).copied().unwrap_or(0))
        .collect();
    let names = used
        .keys()
        .map(|r| named.get(r).cloned().unwrap_or_else(|| format!("ref{r}")))
        .collect();
    (index, names)
}

fn convert(file: &MeshbFile, refs: &str) -> Result<MeshData, String> {
    let n = file.vertices.len() as u64;
    let vertex = |v: u64| -> Result<u32, String> {
        if v == 0 || v > n {
            return Err(format!("vertex number {v} out of range 1..={n}"));
        }
        u32::try_from(v - 1).map_err(|_| format!("vertex number {v} beyond 32 bits"))
    };
    fn zero_based<const N: usize>(
        rows: &[([u64; N], i64)],
        vertex: &dyn Fn(u64) -> Result<u32, String>,
    ) -> Result<Vec<[u32; N]>, String> {
        rows.iter()
            .map(|(row, _)| {
                let mut out = [0u32; N];
                for (slot, &v) in out.iter_mut().zip(row) {
                    *slot = vertex(v)?;
                }
                Ok(out)
            })
            .collect()
    }
    fn refs_of<const N: usize>(rows: &[([u64; N], i64)]) -> Vec<i64> {
        rows.iter().map(|(_, r)| *r).collect()
    }
    // A block's prisms and pyramids share its tetrahedra's reference, and
    // a patch's quads its triangles': one numbering of the names for each.
    let cell_refs: Vec<i64> = [
        refs_of(&file.tetrahedra),
        refs_of(&file.prisms),
        refs_of(&file.pyramids),
    ]
    .concat();
    let (mut cell_parts, parts) = groups(&cell_refs, &names(refs, "tetrahedra"));
    let pyramid_parts = cell_parts.split_off(file.tetrahedra.len() + file.prisms.len());
    let prism_parts = cell_parts.split_off(file.tetrahedra.len());
    let face_refs: Vec<i64> = [refs_of(&file.triangles), refs_of(&file.quadrilaterals)].concat();
    let (mut triangle_patches, patches) = groups(&face_refs, &names(refs, "triangles"));
    let quad_patches = triangle_patches.split_off(file.triangles.len());
    Ok(MeshData {
        points: file.vertices.clone(),
        tets: zero_based(&file.tetrahedra, &vertex)?,
        tet_parts: cell_parts,
        prisms: zero_based(&file.prisms, &vertex)?,
        prism_parts,
        pyramids: zero_based(&file.pyramids, &vertex)?,
        pyramid_parts,
        parts,
        triangles: zero_based(&file.triangles, &vertex)?,
        triangle_patches,
        quads: zero_based(&file.quadrilaterals, &vertex)?,
        quad_patches,
        patches,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;
    use mesher_core::mesh::{Block, SideSet, VolumeMesh};

    /// Two parts of one tet each (sharing a face), a named side set on the
    /// first, and a point no cell uses.
    fn two_parts() -> VolumeMesh {
        let mut mesh = VolumeMesh {
            points: vec![
                [9.0, 9.0, 9.0],
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 1.0, 1.0],
            ],
            blocks: vec![
                Block {
                    name: "base part".into(),
                    tets: vec![[1, 2, 3, 4]],
                    ..Block::default()
                },
                Block {
                    name: "cap".into(),
                    tets: vec![[2, 5, 3, 4]],
                    ..Block::default()
                },
            ],
            side_sets: Vec::new(),
        };
        mesh.add_boundary_side_sets();
        mesh.side_sets.push(SideSet {
            name: "floor".into(),
            sides: vec![(0, 1)],
        });
        mesh
    }

    #[test]
    fn a_written_mesh_reads_back_zero_based_and_named() {
        let mesh = two_parts();
        let written = mesher_io::meshb::meshb(&mesh).unwrap();
        let m = mesh_from_bytes(&written.bytes, &written.refs).unwrap();
        // The unused point is left out, so every index moves down one.
        assert_eq!(m.points, mesh.points[1..].to_vec());
        assert_eq!(m.tets, vec![[0, 1, 2, 3], [1, 4, 2, 3]]);
        assert_eq!(m.tet_parts, vec![0, 1]);
        assert_eq!(m.parts, vec!["base part", "cap"]);
        // Each boundary face once, in its patch; the shared face is internal.
        let f = mesh.faces().unwrap();
        assert_eq!(m.triangles.len(), f.faces.len() - f.internal());
        assert_eq!(m.triangles.len(), 6);
        let names: Vec<&str> = m
            .triangle_patches
            .iter()
            .map(|&p| m.patches[p as usize].as_str())
            .collect();
        assert_eq!(names.iter().filter(|n| **n == "floor").count(), 1);
        assert_eq!(
            m.patches.iter().map(String::as_str).collect::<Vec<_>>(),
            f.patches
                .iter()
                .map(|p| p.name.as_str())
                .collect::<Vec<_>>()
        );
        for t in &m.triangles {
            assert!(t.iter().all(|&v| (v as usize) < m.points.len()));
        }
    }

    #[test]
    fn prisms_pyramids_and_quads_read_back_with_their_groups() {
        // A prism on the unit right triangle, a pyramid on its side quad
        // over y = 0 (apex below), and a tet on the pyramid's far triangle.
        let mut mesh = VolumeMesh {
            points: vec![
                [0.0, 0.0, 0.0],
                [1.0, 0.0, 0.0],
                [0.0, 1.0, 0.0],
                [0.0, 0.0, 1.0],
                [1.0, 0.0, 1.0],
                [0.0, 1.0, 1.0],
                [0.5, -1.0, 0.5],
                [0.0, -1.0, 0.0],
            ],
            blocks: vec![Block {
                name: "layered".into(),
                tets: vec![[0, 7, 6, 3]],
                wedges: vec![[0, 1, 2, 3, 4, 5]],
                pyramids: vec![[0, 1, 4, 3, 6]],
            }],
            side_sets: Vec::new(),
        };
        let cells: Vec<_> = mesh.elements().collect();
        assert!(
            cells.iter().all(|c| c.is_valid(&mesh.points) == Some(true)),
            "{cells:?}"
        );
        mesh.add_boundary_side_sets();
        // The prism's bottom (side 4) its own patch.
        mesh.side_sets.push(SideSet {
            name: "floor".into(),
            sides: vec![(1, 4)],
        });
        let written = mesher_io::meshb::meshb(&mesh).unwrap();
        let m = mesh_from_bytes(&written.bytes, &written.refs).unwrap();
        assert_eq!((m.tets.len(), m.prisms.len(), m.pyramids.len()), (1, 1, 1));
        assert_eq!(m.parts, vec!["layered"]);
        assert_eq!(
            (
                m.tet_parts.clone(),
                m.prism_parts.clone(),
                m.pyramid_parts.clone()
            ),
            (vec![0], vec![0], vec![0])
        );
        // The boundary as the face view has it: triangles and quads.
        let f = mesh.faces().unwrap();
        let boundary: Vec<&[u32]> = (f.internal()..f.faces.len())
            .map(|k| f.faces.get(k))
            .collect();
        let quads = boundary.iter().filter(|n| n.len() == 4).count();
        assert_eq!(m.quads.len(), quads);
        assert_eq!(m.triangles.len() + m.quads.len(), boundary.len());
        assert_eq!(m.quad_patches.len(), m.quads.len());
        let floor = m.patches.iter().position(|p| p == "floor").unwrap() as u32;
        assert_eq!(
            m.triangle_patches.iter().filter(|&&p| p == floor).count(),
            1
        );
        assert!(
            m.quad_patches
                .iter()
                .all(|&p| m.patches[p as usize] == "layered_boundary")
        );
        assert_eq!(m.prisms[0], [0, 1, 2, 3, 4, 5]);
    }

    #[test]
    fn unnamed_references_are_numbered() {
        let written = mesher_io::meshb::meshb(&two_parts()).unwrap();
        let m = mesh_from_bytes(&written.bytes, "tetrahedra 2 cap\n").unwrap();
        assert_eq!(m.parts, vec!["ref1", "cap"]);
        assert!(m.patches.iter().all(|p| p.starts_with("ref")));
    }

    #[test]
    fn a_broken_file_is_an_error() {
        let written = mesher_io::meshb::meshb(&two_parts()).unwrap();
        let cut = &written.bytes[..written.bytes.len() - 20];
        assert!(mesh_from_bytes(cut, "").unwrap_err().contains("truncated"));
        assert!(mesh_from_bytes(b"not a mesh", "").is_err());
        // A vertex number past the vertices: the last tet's last vertex.
        let mut bad = written.bytes.clone();
        let at = bad.len() - 8 - 8;
        bad[at..at + 4].copy_from_slice(&99u32.to_le_bytes());
        assert!(
            mesh_from_bytes(&bad, "")
                .unwrap_err()
                .contains("out of range")
        );
    }

    #[test]
    fn a_directory_means_its_mesh_meshb() {
        let dir = std::env::temp_dir().join(format!("mesher-py-mesh-{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let written = mesher_io::meshb::meshb(&two_parts()).unwrap();
        std::fs::write(dir.join(MESH_MESHB_FILE), &written.bytes).unwrap();
        std::fs::write(dir.join(MESH_MESHB_REFS_FILE), &written.refs).unwrap();
        let from_dir = read_mesh(&dir).unwrap();
        assert_eq!(read_mesh(&dir.join(MESH_MESHB_FILE)).unwrap(), from_dir);
        assert_eq!(from_dir.parts, vec!["base part", "cap"]);
        let missing = read_mesh(&dir.join("none.meshb")).unwrap_err();
        assert!(matches!(missing, ReadError::Io(..)), "{missing}");
        std::fs::remove_dir_all(&dir).unwrap();
    }
}
