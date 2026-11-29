//! The volume mesh handed to the writers: points, cells grouped into
//! element blocks (one per part: its tetrahedra, and with boundary layers
//! its prisms and pyramids), and side sets.
//!
//! Conventions (shared by every writer):
//! - Cells are positively oriented, in Exodus II node order: a tetrahedron's
//!   `orient3d(n0, n1, n2, n3)` is positive; a wedge's bottom `n0 n1 n2`
//!   faces its top `n3 n4 n5` (by the right-hand rule), `n3` over `n0` and
//!   so on; a pyramid's base `n0 n1 n2 n3` faces its apex `n4`. Each is
//!   valid when every corner is (see [`Cell::is_valid`]).
//! - Elements are numbered globally block by block, in block order, and in
//!   a block its tetrahedra, then its wedges, then its pyramids: the first
//!   cell of block 2 follows the last of block 1.
//! - Sides use Exodus II side ordinals ([`TET_SIDES`], [`WEDGE_SIDES`],
//!   [`PYRAMID_SIDES`]), each listed so its normal points out of the cell.
//!   Writers that hold one element type per block (Exodus) write a block's
//!   tetrahedra as `<block>`, its wedges as `<block>_layers` and its
//!   pyramids as `<block>_pyramids` ([`Block::type_names`]).

use mesher_geom::Point3;
use mesher_geom::predicates::orient3d;
use mesher_geom::{Sign, vec3};

/// Exodus II TETRA4 sides: side `s` (1-based) has local nodes
/// `TET_SIDES[s - 1]` (0-based), listed so the face normal points out of a
/// positively oriented tetrahedron. In the 1-based numbering of the Exodus II
/// manual: side 1 = (1, 2, 4), side 2 = (2, 3, 4), side 3 = (1, 4, 3),
/// side 4 = (1, 3, 2).
pub const TET_SIDES: [[usize; 3]; 4] = [[0, 1, 3], [1, 2, 3], [0, 3, 2], [0, 2, 1]];

/// The local node opposite each side.
pub const TET_SIDE_OPPOSITE: [usize; 4] = [2, 0, 1, 3];

/// The nodes of side `side` (1-based) of `tet`, outward-ordered, or `None`
/// for a side number outside 1–4.
#[must_use]
pub fn tet_side_nodes(tet: [u32; 4], side: u8) -> Option<[u32; 3]> {
    let local = TET_SIDES.get(usize::from(side).checked_sub(1)?)?;
    Some(local.map(|i| tet[i]))
}

/// Exodus II WEDGE6 sides, 0-based local nodes, outward (as SEACAS's
/// `Ioss_Wedge6` lists them): the three quads 1 to 3, then the bottom 4 and
/// the top 5. In the 1-based numbering of the Exodus II manual: side 1 =
/// (1, 2, 5, 4), 2 = (2, 3, 6, 5), 3 = (1, 4, 6, 3), 4 = (1, 3, 2), 5 =
/// (4, 5, 6).
pub const WEDGE_SIDES: [&[usize]; 5] = [
    &[0, 1, 4, 3],
    &[1, 2, 5, 4],
    &[0, 3, 5, 2],
    &[0, 2, 1],
    &[3, 4, 5],
];

/// Exodus II PYRAMID5 sides, 0-based local nodes, outward (as SEACAS's
/// `Ioss_Pyramid5`): the four triangles 1 to 4, then the base 5. In the
/// 1-based numbering: side 1 = (1, 2, 5), 2 = (2, 3, 5), 3 = (3, 4, 5),
/// 4 = (4, 1, 5), 5 = (1, 4, 3, 2).
pub const PYRAMID_SIDES: [&[usize]; 5] = [
    &[0, 1, 4],
    &[1, 2, 4],
    &[2, 3, 4],
    &[3, 0, 4],
    &[0, 3, 2, 1],
];

const TET_SIDE_LISTS: [&[usize]; 4] = [&[0, 1, 3], &[1, 2, 3], &[0, 3, 2], &[0, 2, 1]];

/// The cell types of a [`VolumeMesh`].
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum CellType {
    Tetrahedron,
    Wedge,
    Pyramid,
}

impl CellType {
    /// In the order a block holds them.
    pub const ALL: [CellType; 3] = [CellType::Tetrahedron, CellType::Wedge, CellType::Pyramid];

    /// The number of nodes.
    #[must_use]
    pub fn nodes(self) -> usize {
        match self {
            CellType::Tetrahedron => 4,
            CellType::Wedge => 6,
            CellType::Pyramid => 5,
        }
    }

    /// Each side's local nodes, outward, by Exodus ordinal (side `s` is
    /// `sides()[s - 1]`).
    #[must_use]
    pub fn sides(self) -> &'static [&'static [usize]] {
        match self {
            CellType::Tetrahedron => &TET_SIDE_LISTS,
            CellType::Wedge => &WEDGE_SIDES,
            CellType::Pyramid => &PYRAMID_SIDES,
        }
    }

    /// The Exodus II element type.
    #[must_use]
    pub fn exodus_name(self) -> &'static str {
        match self {
            CellType::Tetrahedron => "TETRA4",
            CellType::Wedge => "WEDGE6",
            CellType::Pyramid => "PYRAMID5",
        }
    }
}

/// A face of a cell: three or four nodes, outward.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct Face {
    nodes: [u32; 4],
    len: u8,
}

impl Face {
    fn of(cell: &[u32], local: &[usize]) -> Face {
        let mut nodes = [0u32; 4];
        for (slot, &i) in nodes.iter_mut().zip(local) {
            *slot = cell.get(i).copied().unwrap_or(u32::MAX);
        }
        Face {
            nodes,
            len: local.len().min(4) as u8,
        }
    }

    /// Its nodes, outward.
    #[must_use]
    pub fn nodes(&self) -> &[u32] {
        &self.nodes[..usize::from(self.len)]
    }

    /// Its nodes sorted (and a triangle padded with `u32::MAX`): the same
    /// for the face seen from either cell.
    #[must_use]
    pub fn key(&self) -> [u32; 4] {
        let mut k = [u32::MAX; 4];
        let n = usize::from(self.len);
        k[..n].copy_from_slice(&self.nodes[..n]);
        k[..n].sort_unstable();
        k
    }
}

/// A cell of a [`VolumeMesh`], its nodes in Exodus order.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Cell {
    Tet([u32; 4]),
    Wedge([u32; 6]),
    Pyramid([u32; 5]),
}

impl Cell {
    #[must_use]
    pub fn kind(&self) -> CellType {
        match self {
            Cell::Tet(_) => CellType::Tetrahedron,
            Cell::Wedge(_) => CellType::Wedge,
            Cell::Pyramid(_) => CellType::Pyramid,
        }
    }

    #[must_use]
    pub fn nodes(&self) -> &[u32] {
        match self {
            Cell::Tet(n) => n,
            Cell::Wedge(n) => n,
            Cell::Pyramid(n) => n,
        }
    }

    /// The number of sides.
    #[must_use]
    pub fn side_count(&self) -> u8 {
        self.kind().sides().len() as u8
    }

    /// Side `side` (1-based Exodus ordinal), outward, or `None` out of range.
    #[must_use]
    pub fn side(&self, side: u8) -> Option<Face> {
        let local = self.kind().sides().get(usize::from(side).checked_sub(1)?)?;
        Some(Face::of(self.nodes(), local))
    }

    /// Every side with its ordinal.
    pub fn sides(&self) -> impl Iterator<Item = (u8, Face)> + '_ {
        (1..=self.side_count()).filter_map(move |s| self.side(s).map(|f| (s, f)))
    }

    /// Whether every corner is positive by exact orientation: a
    /// tetrahedron's one; a wedge's six (each bottom corner with its two
    /// neighbours and the node above it, each top corner likewise with the
    /// node below); a pyramid's four base corners with the apex (so both
    /// ways of cutting it into two tetrahedra are positive). `None` when a
    /// node is out of range.
    #[must_use]
    pub fn is_valid(&self, points: &[Point3]) -> Option<bool> {
        let at = |v: u32| points.get(v as usize).copied();
        let p: Vec<Point3> = self.nodes().iter().map(|&v| at(v)).collect::<Option<_>>()?;
        let positive = |a: usize, b: usize, c: usize, d: usize| {
            orient3d(p[a], p[b], p[c], p[d]) == Sign::Positive
        };
        Some(match self {
            Cell::Tet(_) => positive(0, 1, 2, 3),
            Cell::Wedge(_) => (0..3).all(|i| {
                let (j, k) = ((i + 1) % 3, (i + 2) % 3);
                positive(i, j, k, i + 3) && positive(i + 3, k + 3, j + 3, i)
            }),
            Cell::Pyramid(_) => (0..4).all(|i| positive(i, (i + 1) % 4, (i + 3) % 4, 4)),
        })
    }
}

/// The volume of `cell` as a solver computes it: each face (a quad cut into
/// four triangles about its nodes' average) coned to the average of the
/// cell's nodes; a tetrahedron's exactly. `None` when a node is out of range.
#[must_use]
pub fn cell_volume(points: &[Point3], cell: &Cell) -> Option<f64> {
    let at = |v: u32| points.get(v as usize).copied();
    let nodes: Vec<Point3> = cell.nodes().iter().map(|&v| at(v)).collect::<Option<_>>()?;
    let n = nodes.len() as f64;
    let centre = [0, 1, 2].map(|k| nodes.iter().map(|p| p[k]).sum::<f64>() / n);
    let tet = |a: Point3, b: Point3, c: Point3, d: Point3| {
        let (u, v, w) = (vec3::sub(b, a), vec3::sub(c, a), vec3::sub(d, a));
        vec3::dot(u, vec3::cross(v, w)) / 6.0
    };
    if let Cell::Tet(_) = cell {
        return Some(tet(nodes[0], nodes[1], nodes[2], nodes[3]));
    }
    let mut volume = 0.0;
    for (_, face) in cell.sides() {
        let f: Vec<Point3> = face.nodes().iter().map(|&v| at(v)).collect::<Option<_>>()?;
        // Outward faces: the centre is behind each, so each cone is
        // positive as (centre, a, b, c).
        if f.len() == 3 {
            volume += tet(centre, f[0], f[1], f[2]);
        } else {
            let m = [0, 1, 2].map(|k| f.iter().map(|p| p[k]).sum::<f64>() / f.len() as f64);
            for i in 0..f.len() {
                volume += tet(centre, f[i], f[(i + 1) % f.len()], m);
            }
        }
    }
    Some(volume)
}

/// An element block: one part's cells, its tetrahedra and, with boundary
/// layers, its wedges (prisms) and pyramids.
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct Block {
    pub name: String,
    pub tets: Vec<[u32; 4]>,
    pub wedges: Vec<[u32; 6]>,
    pub pyramids: Vec<[u32; 5]>,
}

impl Block {
    /// A block of tetrahedra alone.
    #[must_use]
    pub fn of_tets(name: impl Into<String>, tets: Vec<[u32; 4]>) -> Block {
        Block {
            name: name.into(),
            tets,
            ..Block::default()
        }
    }

    /// The number of cells.
    #[must_use]
    pub fn len(&self) -> usize {
        self.tets.len() + self.wedges.len() + self.pyramids.len()
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Every cell, in order: the tetrahedra, the wedges, the pyramids.
    pub fn cells(&self) -> impl Iterator<Item = Cell> + '_ {
        let tets = self.tets.iter().map(|&t| Cell::Tet(t));
        let wedges = self.wedges.iter().map(|&w| Cell::Wedge(w));
        let pyramids = self.pyramids.iter().map(|&p| Cell::Pyramid(p));
        tets.chain(wedges).chain(pyramids)
    }

    /// The number of cells of type `kind`.
    #[must_use]
    pub fn count(&self, kind: CellType) -> usize {
        match kind {
            CellType::Tetrahedron => self.tets.len(),
            CellType::Wedge => self.wedges.len(),
            CellType::Pyramid => self.pyramids.len(),
        }
    }

    /// Whether every cell is a tetrahedron.
    #[must_use]
    pub fn tets_only(&self) -> bool {
        self.wedges.is_empty() && self.pyramids.is_empty()
    }

    /// The name of the sub-block of type `kind`, for writers that hold one
    /// element type per block: `<block>` for its tetrahedra, `<block>_layers`
    /// for its wedges, `<block>_pyramids` for its pyramids.
    #[must_use]
    pub fn type_name(&self, kind: CellType) -> String {
        match kind {
            CellType::Tetrahedron => self.name.clone(),
            CellType::Wedge => format!("{}_layers", self.name),
            CellType::Pyramid => format!("{}_pyramids", self.name),
        }
    }

    /// The types it has cells of, with their sub-block names, in order (its
    /// tetrahedra always, so that an empty block is still one).
    #[must_use]
    pub fn type_names(&self) -> Vec<(CellType, String)> {
        CellType::ALL
            .into_iter()
            .filter(|&k| k == CellType::Tetrahedron || self.count(k) > 0)
            .map(|k| (k, self.type_name(k)))
            .collect()
    }
}

/// A side set: element sides, as `(global element, side)` with the element
/// 0-based in the global numbering and the side 1-based (Exodus ordinal).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SideSet {
    pub name: String,
    pub sides: Vec<(u32, u8)>,
}

#[derive(Debug, Clone, Default, PartialEq)]
pub struct VolumeMesh {
    pub points: Vec<Point3>,
    pub blocks: Vec<Block>,
    pub side_sets: Vec<SideSet>,
}

/// Something wrong with a mesh handed to a writer (a bug in the stage that
/// built it, not bad user input).
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum MeshProblem {
    NodeOutOfRange {
        element: u32,
        node: u32,
    },
    NotPositive {
        element: u32,
    },
    BadSide {
        set: String,
        element: u32,
        side: u8,
    },
    NonFinitePoint {
        node: u32,
    },
    /// A face shared by more than two tets (one of them, and its side).
    FaceOnManyCells {
        element: u32,
        side: u8,
    },
    /// A face view that breaks [`FaceMesh`]'s conventions: the face (or, for
    /// a patch or zone, the first face or cell it covers wrongly) and what
    /// is wrong.
    BadFaceView {
        face: u32,
        problem: &'static str,
    },
    /// A vertex in tets of two blocks (parts share no vertices).
    SharedVertex {
        node: u32,
    },
    /// The tets around an edge do not form one fan (an open one for a
    /// boundary edge, a closed one otherwise).
    NonManifoldEdge {
        a: u32,
        b: u32,
    },
}

/// Faces as polygons, in one flat list: face `k` is the nodes
/// `nodes[starts[k]..starts[k + 1]]`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Polygons {
    nodes: Vec<u32>,
    starts: Vec<u32>,
}

impl Default for Polygons {
    fn default() -> Polygons {
        Polygons {
            nodes: Vec::new(),
            starts: vec![0],
        }
    }
}

impl Polygons {
    /// Room for `faces` faces of `nodes` nodes in all.
    #[must_use]
    pub fn with_capacity(faces: usize, nodes: usize) -> Polygons {
        let mut starts = Vec::with_capacity(faces + 1);
        starts.push(0);
        Polygons {
            nodes: Vec::with_capacity(nodes),
            starts,
        }
    }

    /// Append a face.
    pub fn push(&mut self, face: &[u32]) {
        self.nodes.extend_from_slice(face);
        self.starts.push(self.nodes.len() as u32);
    }

    /// The number of faces.
    #[must_use]
    pub fn len(&self) -> usize {
        self.starts.len() - 1
    }

    #[must_use]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Face `k`'s nodes; empty for `k` out of range.
    #[must_use]
    pub fn get(&self, k: usize) -> &[u32] {
        match (self.starts.get(k), self.starts.get(k + 1)) {
            (Some(&a), Some(&b)) => self.nodes.get(a as usize..b as usize).unwrap_or(&[]),
            _ => &[],
        }
    }

    /// Every face in order.
    pub fn iter(&self) -> impl ExactSizeIterator<Item = &[u32]> + '_ {
        (0..self.len()).map(|k| self.get(k))
    }

    /// Every node of every face, in face order.
    #[must_use]
    pub fn nodes(&self) -> &[u32] {
        &self.nodes
    }

    /// Whether every face is a triangle.
    #[must_use]
    pub fn all_triangles(&self) -> bool {
        self.starts.windows(2).all(|w| w[1] - w[0] == 3)
    }
}

/// The cells of a [`FaceMesh`].
#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum CellShape {
    /// Every cell a tetrahedron (four triangles).
    #[default]
    Tetrahedron,
    /// Tetrahedra, wedges and pyramids: triangles and quads.
    Mixed,
    /// General polyhedra.
    Polyhedron,
}

/// A boundary patch of a [`FaceMesh`]: faces `start..start + count`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Patch {
    pub name: String,
    pub start: usize,
    pub count: usize,
}

/// A cell zone of a [`FaceMesh`] (an element block): cells
/// `start..start + count`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Zone {
    pub name: String,
    pub start: usize,
    pub count: usize,
}

/// A volume mesh as faces, in OpenFOAM's layout: the internal faces first,
/// ordered by owner and then neighbour (the owner the lower-numbered cell),
/// then each patch's faces together, patches in side set order. Each face is
/// listed out of its owner (its right-hand normal points from the owner
/// towards the neighbour, or out of the mesh); cells are the global
/// elements.
///
/// Every boundary face is in exactly one patch: the first side set listing
/// it other than a block's `<block>_boundary` set (an OBJ group's), else its
/// `<block>_boundary` set, which so holds the boundary faces in no group;
/// faces in no side set go to a patch `boundary`. Patches left empty are
/// omitted. Zones are the blocks.
///
/// Faces are polygons of three or more nodes; [`VolumeMesh::faces`] gives
/// triangles and [`CellShape::Tetrahedron`] for a mesh of tets, triangles
/// and quads and [`CellShape::Mixed`] for one with wedges or pyramids, other
/// face views (the polyhedral dual) any polygons and
/// [`CellShape::Polyhedron`].
#[derive(Debug, Clone, Default, PartialEq, Eq)]
pub struct FaceMesh {
    pub faces: Polygons,
    /// Per face.
    pub owner: Vec<u32>,
    /// Per internal face (the first `neighbour.len()` faces).
    pub neighbour: Vec<u32>,
    pub patches: Vec<Patch>,
    pub zones: Vec<Zone>,
    pub cells: usize,
    pub shape: CellShape,
}

impl FaceMesh {
    /// The number of internal faces.
    #[must_use]
    pub fn internal(&self) -> usize {
        self.neighbour.len()
    }

    /// Check the layout above against `points` points: every face of three
    /// or more nodes, each in range and none repeated in the face; owners
    /// and neighbours in range, each internal face's owner below its
    /// neighbour, internal faces in owner and then neighbour order; the
    /// patches covering the boundary faces in order, once each; the zones
    /// covering the cells in order, once each; and, for
    /// [`CellShape::Tetrahedron`], every face a triangle. The first problem
    /// found, if any. It does not check that cells are closed or faces
    /// oriented (geometry, for the gate).
    ///
    /// # Errors
    /// A [`MeshProblem::BadFaceView`].
    pub fn check(&self, points: usize) -> Result<(), MeshProblem> {
        let bad = |face: usize, problem: &'static str| {
            Err(MeshProblem::BadFaceView {
                face: face as u32,
                problem,
            })
        };
        let n = self.faces.len();
        if self.owner.len() != n {
            return bad(0, "one owner per face");
        }
        if self.neighbour.len() > n {
            return bad(0, "more neighbours than faces");
        }
        for (k, face) in self.faces.iter().enumerate() {
            if face.len() < 3 {
                return bad(k, "fewer than three nodes");
            }
            if self.shape == CellShape::Tetrahedron && face.len() != 3 {
                return bad(k, "not a triangle in a tetrahedral mesh");
            }
            if self.shape == CellShape::Mixed && face.len() > 4 {
                return bad(
                    k,
                    "more than four nodes in a mesh of tets, wedges and pyramids",
                );
            }
            if face.iter().any(|&v| v as usize >= points) {
                return bad(k, "node out of range");
            }
            if (1..face.len()).any(|i| face[..i].contains(&face[i])) {
                return bad(k, "node repeated");
            }
            if self.owner[k] as usize >= self.cells {
                return bad(k, "owner out of range");
            }
        }
        let mut last = (0, 0);
        for (k, (&o, &nb)) in self.owner.iter().zip(&self.neighbour).enumerate() {
            if nb as usize >= self.cells || nb <= o {
                return bad(k, "neighbour out of range or not above the owner");
            }
            if k > 0 && (o, nb) <= last {
                return bad(k, "internal faces out of owner and neighbour order");
            }
            last = (o, nb);
        }
        let mut next = self.internal();
        for p in &self.patches {
            if p.start != next || p.count == 0 {
                return bad(
                    p.start,
                    "patches not consecutive, nonempty, after the internal faces",
                );
            }
            next += p.count;
        }
        if next != n {
            return bad(next, "boundary faces in no patch");
        }
        let mut next = 0;
        for z in &self.zones {
            if z.start != next {
                return bad(z.start, "zones not consecutive from the first cell");
            }
            next += z.count;
        }
        if next != self.cells {
            return bad(next, "cells in no zone");
        }
        Ok(())
    }

    /// Each cell's faces, in face order: cell `c`'s are `get(c)`. A face
    /// is listed by its owner and, if internal, its neighbour.
    #[must_use]
    pub fn cell_faces(&self) -> Polygons {
        let mut count = vec![0u32; self.cells + 1];
        let cells = self.owner.iter().chain(&self.neighbour);
        for &c in cells.clone() {
            if let Some(n) = count.get_mut(c as usize + 1) {
                *n += 1;
            }
        }
        for c in 1..count.len() {
            count[c] += count[c - 1];
        }
        let total = count.last().copied().unwrap_or(0) as usize;
        let mut nodes = vec![0u32; total];
        let mut next = count.clone();
        // Faces in order: each cell's list comes out sorted.
        let mut listed: Vec<(u32, u32)> = self
            .owner
            .iter()
            .enumerate()
            .map(|(f, &c)| (c, f as u32))
            .chain(
                self.neighbour
                    .iter()
                    .enumerate()
                    .map(|(f, &c)| (c, f as u32)),
            )
            .collect();
        listed.sort_unstable_by_key(|&(_, f)| f);
        for (c, f) in listed {
            if let Some(at) = next.get_mut(c as usize) {
                if let Some(slot) = nodes.get_mut(*at as usize) {
                    *slot = f;
                }
                *at += 1;
            }
        }
        Polygons {
            nodes,
            starts: count,
        }
    }
}

/// A side set of a [`PolyMesh`]: boundary faces, by face number, in order.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FaceSet {
    pub name: String,
    pub faces: Vec<u32>,
}

/// A volume mesh of polyhedral cells for the writers (Milestone 21: the
/// polyhedral dual, `cells` `dual`): its points, its face view (every cell a
/// polyhedron, each zone an element block) and side sets of boundary faces,
/// as [`VolumeMesh`]'s are of sides: a block's `<block>_boundary` set holds
/// all its boundary faces, an OBJ group's set the faces of its patch.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct PolyMesh {
    pub points: Vec<Point3>,
    pub faces: FaceMesh,
    pub side_sets: Vec<FaceSet>,
}

impl PolyMesh {
    /// Join the face views of separately meshed parts (each with its own
    /// points, cells and zones, in part order) into one mesh: points, cells
    /// and zones in part order, the internal faces in part order (which
    /// keeps them in owner order), each patch's faces together across parts.
    /// Patches are ordered as `side_sets` names them (the tet mesh's side
    /// sets, so the order of [`VolumeMesh::faces`]), others after them in
    /// the order met. The side sets are `side_sets`, each a block's
    /// `<block>_boundary` (every boundary face of its zone) or a patch's
    /// faces; empty ones are kept, as the tet mesh's are.
    #[must_use]
    pub fn join(parts: &[(&[Point3], &FaceMesh)], side_sets: &[String]) -> PolyMesh {
        let mut out = PolyMesh::default();
        out.faces.shape = CellShape::Polyhedron;
        // Each part's offsets: points, cells.
        let mut offsets = Vec::with_capacity(parts.len());
        for (points, f) in parts {
            offsets.push((out.points.len() as u32, out.faces.cells as u32));
            out.points.extend_from_slice(points);
            out.faces.cells += f.cells;
        }
        for ((_, f), &(po, co)) in parts.iter().zip(&offsets) {
            for k in 0..f.internal() {
                let face: Vec<u32> = f.faces.get(k).iter().map(|&v| v + po).collect();
                out.faces.faces.push(&face);
                out.faces.owner.push(f.owner[k] + co);
                out.faces.neighbour.push(f.neighbour[k] + co);
            }
        }
        // Patch names in order: `side_sets`, then any other met.
        let mut names: Vec<&str> = side_sets.iter().map(String::as_str).collect();
        for (_, f) in parts {
            for p in &f.patches {
                if !names.contains(&p.name.as_str()) {
                    names.push(&p.name);
                }
            }
        }
        for name in names {
            let start = out.faces.faces.len();
            for ((_, f), &(po, co)) in parts.iter().zip(&offsets) {
                for p in f.patches.iter().filter(|p| p.name == name) {
                    for k in p.start..p.start + p.count {
                        let face: Vec<u32> = f.faces.get(k).iter().map(|&v| v + po).collect();
                        out.faces.faces.push(&face);
                        out.faces.owner.push(f.owner[k] + co);
                    }
                }
            }
            let count = out.faces.faces.len() - start;
            if count > 0 {
                out.faces.patches.push(Patch {
                    name: name.to_owned(),
                    start,
                    count,
                });
            }
        }
        for ((_, f), &(_, co)) in parts.iter().zip(&offsets) {
            for z in &f.zones {
                out.faces.zones.push(Zone {
                    name: z.name.clone(),
                    start: z.start + co as usize,
                    count: z.count,
                });
            }
        }
        for name in side_sets {
            let zone = out
                .faces
                .zones
                .iter()
                .find(|z| *name == format!("{}_boundary", z.name));
            let mut faces: Vec<u32> = Vec::new();
            match zone {
                Some(z) => {
                    let cells = z.start..z.start + z.count;
                    faces.extend(
                        (out.faces.internal()..out.faces.faces.len())
                            .filter(|&k| cells.contains(&(out.faces.owner[k] as usize)))
                            .map(|k| k as u32),
                    );
                }
                None => {
                    for p in out.faces.patches.iter().filter(|p| p.name == *name) {
                        faces.extend((p.start..p.start + p.count).map(|k| k as u32));
                    }
                }
            }
            out.side_sets.push(FaceSet {
                name: name.clone(),
                faces,
            });
        }
        out
    }

    /// The number of cells.
    #[must_use]
    pub fn cell_count(&self) -> usize {
        self.faces.cells
    }
}

impl VolumeMesh {
    /// The number of cells.
    #[must_use]
    pub fn element_count(&self) -> usize {
        self.blocks.iter().map(Block::len).sum()
    }

    /// Every cell in global element order.
    pub fn elements(&self) -> impl Iterator<Item = Cell> + '_ {
        self.blocks.iter().flat_map(Block::cells)
    }

    /// Every tetrahedron, in block order. Their places are the global
    /// element numbers only when every cell is a tetrahedron
    /// ([`VolumeMesh::tets_only`]).
    pub fn tets(&self) -> impl Iterator<Item = [u32; 4]> + '_ {
        self.blocks.iter().flat_map(|b| b.tets.iter().copied())
    }

    /// Whether every cell is a tetrahedron.
    #[must_use]
    pub fn tets_only(&self) -> bool {
        self.blocks.iter().all(Block::tets_only)
    }

    /// Global element `element`, or `None` out of range.
    #[must_use]
    pub fn element(&self, element: u32) -> Option<Cell> {
        let mut e = element as usize;
        for b in &self.blocks {
            if e < b.len() {
                return b.cells().nth(e);
            }
            e -= b.len();
        }
        None
    }

    /// Global number of the first element of each block.
    #[must_use]
    pub fn block_offsets(&self) -> Vec<u32> {
        let mut offsets = Vec::with_capacity(self.blocks.len());
        let mut next = 0u32;
        for b in &self.blocks {
            offsets.push(next);
            next = next.saturating_add(b.len() as u32);
        }
        offsets
    }

    /// The faces of block `b` that no other cell of the block shares, as
    /// `(global element, side)`, in element order.
    #[must_use]
    pub fn boundary_sides(&self, b: usize) -> Vec<(u32, u8)> {
        let Some(block) = self.blocks.get(b) else {
            return Vec::new();
        };
        let offset = self.block_offsets().get(b).copied().unwrap_or(0);
        let mut faces: Vec<([u32; 4], u32, u8)> = Vec::with_capacity(block.len() * 5);
        for (e, cell) in block.cells().enumerate() {
            for (side, face) in cell.sides() {
                faces.push((face.key(), offset + e as u32, side));
            }
        }
        faces.sort_unstable();
        let mut out = Vec::new();
        let mut i = 0;
        while i < faces.len() {
            let j = (i..faces.len())
                .find(|&j| faces[j].0 != faces[i].0)
                .unwrap_or(faces.len());
            if j - i == 1 {
                out.push((faces[i].1, faces[i].2));
            }
            i = j;
        }
        out.sort_unstable();
        out
    }

    /// Add a side set `<block>_boundary` for every block with a boundary.
    pub fn add_boundary_side_sets(&mut self) {
        for b in 0..self.blocks.len() {
            let sides = self.boundary_sides(b);
            if !sides.is_empty() {
                let name = format!("{}_boundary", self.blocks[b].name);
                self.side_sets.push(SideSet { name, sides });
            }
        }
    }

    /// Total cell volume ([`cell_volume`]: a tetrahedron's exactly, others'
    /// as a solver computes it).
    #[must_use]
    pub fn volume(&self) -> f64 {
        self.elements()
            .filter_map(|cell| cell_volume(&self.points, &cell))
            .sum()
    }

    /// The mesh as faces, for the face-based formats (OpenFOAM, Fluent):
    /// each unique face once, or the first problem found (a face on more than
    /// two cells, a node or side out of range).
    pub fn faces(&self) -> Result<FaceMesh, MeshProblem> {
        let n = self.points.len() as u32;
        let elements: Vec<Cell> = self.elements().collect();
        let mut keys: Vec<([u32; 4], u32, u8)> = Vec::with_capacity(5 * elements.len());
        for (e, cell) in elements.iter().enumerate() {
            if let Some(&node) = cell.nodes().iter().find(|&&v| v >= n) {
                return Err(MeshProblem::NodeOutOfRange {
                    element: e as u32,
                    node,
                });
            }
            for (side, face) in cell.sides() {
                keys.push((face.key(), e as u32, side));
            }
        }
        keys.sort_unstable();

        // Each boundary face's patch: the first side set listing it other
        // than a block's `<block>_boundary`, else that set.
        let catch_all: Vec<bool> = self
            .side_sets
            .iter()
            .map(|s| {
                self.blocks
                    .iter()
                    .any(|b| s.name == format!("{}_boundary", b.name))
            })
            .collect();
        let mut listed: Vec<((u32, u8), usize)> = Vec::new();
        for pass in [false, true] {
            for (i, set) in self.side_sets.iter().enumerate() {
                if catch_all[i] != pass {
                    continue;
                }
                for &(element, side) in &set.sides {
                    let ok = elements
                        .get(element as usize)
                        .is_some_and(|c| (1..=c.side_count()).contains(&side));
                    if !ok {
                        return Err(MeshProblem::BadSide {
                            set: set.name.clone(),
                            element,
                            side,
                        });
                    }
                    listed.push(((element, side), i));
                }
            }
        }
        // The first listing wins: a stable sort keeps the pass order.
        listed.sort_by_key(|(k, _)| *k);
        listed.dedup_by_key(|(k, _)| *k);

        let mut internal: Vec<(u32, u32, Face)> = Vec::new();
        // Per side set, then for faces in none: the patch's faces.
        let mut by_set: Vec<Vec<(u32, Face)>> = vec![Vec::new(); self.side_sets.len() + 1];
        let side_nodes = |e: u32, s: u8| elements[e as usize].side(s);
        let mut i = 0;
        while i < keys.len() {
            let j = (i..keys.len())
                .find(|&j| keys[j].0 != keys[i].0)
                .unwrap_or(keys.len());
            let (_, e, side) = keys[i];
            let Some(nodes) = side_nodes(e, side) else {
                i = j;
                continue;
            };
            match j - i {
                1 => {
                    let set = listed
                        .binary_search_by_key(&(e, side), |(k, _)| *k)
                        .map_or(self.side_sets.len(), |at| listed[at].1);
                    by_set[set].push((e, nodes));
                }
                2 => {
                    // Owned by the lower cell, oriented out of it.
                    internal.push((e, keys[i + 1].1, nodes));
                }
                _ => {
                    return Err(MeshProblem::FaceOnManyCells { element: e, side });
                }
            }
            i = j;
        }
        internal.sort_unstable_by_key(|&(o, nb, _)| (o, nb));

        let faces = internal.len() + by_set.iter().map(Vec::len).sum::<usize>();
        let shape = if self.tets_only() {
            CellShape::Tetrahedron
        } else {
            CellShape::Mixed
        };
        let mut fm = FaceMesh {
            faces: Polygons::with_capacity(faces, 4 * faces),
            owner: Vec::with_capacity(faces),
            neighbour: Vec::with_capacity(internal.len()),
            patches: Vec::new(),
            zones: Vec::new(),
            cells: elements.len(),
            shape,
        };
        for (o, nb, nodes) in internal {
            fm.faces.push(nodes.nodes());
            fm.owner.push(o);
            fm.neighbour.push(nb);
        }
        for (set, mut faces) in by_set.into_iter().enumerate() {
            if faces.is_empty() {
                continue;
            }
            faces.sort_unstable_by_key(|&(e, nodes)| (e, nodes.nodes));
            let name = self
                .side_sets
                .get(set)
                .map_or_else(|| "boundary".to_owned(), |s| s.name.clone());
            fm.patches.push(Patch {
                name,
                start: fm.faces.len(),
                count: faces.len(),
            });
            for (e, nodes) in faces {
                fm.faces.push(nodes.nodes());
                fm.owner.push(e);
            }
        }
        let offsets = self.block_offsets();
        for (b, block) in self.blocks.iter().enumerate() {
            let start = offsets.get(b).copied().unwrap_or(0) as usize;
            fm.zones.push(Zone {
                name: block.name.clone(),
                start,
                count: block.len(),
            });
        }
        Ok(fm)
    }

    /// Check the conventions above. Returns the first problems found (at most
    /// `limit`).
    #[must_use]
    pub fn validate(&self, limit: usize) -> Vec<MeshProblem> {
        let mut problems = Vec::new();
        let n = self.points.len() as u32;
        for (i, p) in self.points.iter().enumerate() {
            if !p.iter().all(|c| c.is_finite()) {
                problems.push(MeshProblem::NonFinitePoint { node: i as u32 });
            }
        }
        let elements: Vec<Cell> = self.elements().collect();
        for (e, cell) in elements.iter().enumerate() {
            if let Some(&node) = cell.nodes().iter().find(|&&v| v >= n) {
                problems.push(MeshProblem::NodeOutOfRange {
                    element: e as u32,
                    node,
                });
                continue;
            }
            if cell.is_valid(&self.points) != Some(true) {
                problems.push(MeshProblem::NotPositive { element: e as u32 });
            }
        }
        for set in &self.side_sets {
            for &(element, side) in &set.sides {
                let ok = elements
                    .get(element as usize)
                    .is_some_and(|c| (1..=c.side_count()).contains(&side));
                if !ok {
                    problems.push(MeshProblem::BadSide {
                        set: set.name.clone(),
                        element,
                        side,
                    });
                }
            }
        }
        problems.truncate(limit);
        problems
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const UNIT: [Point3; 4] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
    ];

    /// The ordinals match the Exodus II manual's 1-based table exactly.
    #[test]
    fn side_ordinals_match_the_exodus_table() {
        let one_based: Vec<[usize; 3]> = TET_SIDES.iter().map(|s| s.map(|i| i + 1)).collect();
        assert_eq!(one_based, vec![[1, 2, 4], [2, 3, 4], [1, 4, 3], [1, 3, 2]]);
    }

    /// Every side, on a single positive tet, points away from the opposite node
    /// and covers the three other nodes.
    #[test]
    fn every_side_is_outward_on_a_single_tet() {
        assert_eq!(orient3d(UNIT[0], UNIT[1], UNIT[2], UNIT[3]), Sign::Positive);
        for side in 1..=4u8 {
            let nodes = tet_side_nodes([0, 1, 2, 3], side).unwrap();
            let opposite = TET_SIDE_OPPOSITE[usize::from(side) - 1] as u32;
            let mut all: Vec<u32> = nodes.to_vec();
            all.push(opposite);
            all.sort_unstable();
            assert_eq!(all, vec![0, 1, 2, 3], "side {side}");
            let [a, b, c] = nodes.map(|v| UNIT[v as usize]);
            // Outward: the opposite node is behind the face.
            assert_eq!(
                orient3d(a, b, c, UNIT[opposite as usize]),
                Sign::Negative,
                "side {side}"
            );
        }
        // Each side's face lies on the expected plane of the unit tet.
        let plane = |side: u8| tet_side_nodes([0, 1, 2, 3], side).unwrap();
        assert_eq!(plane(1), [0, 1, 3]); // y = 0
        assert_eq!(plane(3), [0, 3, 2]); // x = 0
        assert_eq!(plane(4), [0, 2, 1]); // z = 0
        assert_eq!(plane(2), [1, 2, 3]); // x + y + z = 1
        assert_eq!(tet_side_nodes([0, 1, 2, 3], 0), None);
        assert_eq!(tet_side_nodes([0, 1, 2, 3], 5), None);
    }

    #[test]
    fn boundary_of_two_tets_sharing_a_face() {
        let mut points = UNIT.to_vec();
        points.push([1.0, 1.0, 1.0]);
        // Second tet on the other side of face (1, 2, 3).
        let mesh = VolumeMesh {
            points,
            blocks: vec![Block {
                name: "b".into(),
                tets: vec![[0, 1, 2, 3], [1, 4, 2, 3]],
                ..Block::default()
            }],
            side_sets: Vec::new(),
        };
        assert!(mesh.validate(10).is_empty(), "{:?}", mesh.validate(10));
        let sides = mesh.boundary_sides(0);
        assert_eq!(sides.len(), 6);
        assert!(!sides.contains(&(0, 2)));
        assert!((mesh.volume() - (1.0 / 6.0 + 1.0 / 3.0)).abs() < 1e-15);
    }

    /// The right-hand normal of face `f` points away from node `away`.
    fn points_away(p: &[Point3], f: [u32; 3], away: Point3) -> bool {
        let [a, b, c] = f.map(|v| p[v as usize]);
        let n = vec3::cross(vec3::sub(b, a), vec3::sub(c, a));
        vec3::dot(n, vec3::sub(away, a)) < 0.0
    }

    fn centroid(p: &[Point3], t: [u32; 4]) -> Point3 {
        let q = t.map(|v| p[v as usize]);
        [0, 1, 2].map(|k| q.iter().map(|x| x[k]).sum::<f64>() / 4.0)
    }

    #[test]
    fn a_single_tet_is_four_boundary_faces_out_of_it() {
        let mut mesh = VolumeMesh {
            points: UNIT.to_vec(),
            blocks: vec![Block {
                name: "b".into(),
                tets: vec![[0, 1, 2, 3]],
                ..Block::default()
            }],
            side_sets: Vec::new(),
        };
        mesh.add_boundary_side_sets();
        let f = mesh.faces().unwrap();
        f.check(mesh.points.len()).unwrap();
        assert_eq!((f.internal(), f.faces.len(), f.cells), (0, 4, 1));
        assert_eq!(
            f.patches,
            vec![Patch {
                name: "b_boundary".into(),
                start: 0,
                count: 4
            }]
        );
        let c = centroid(&mesh.points, [0, 1, 2, 3]);
        for face in f.faces.iter() {
            assert!(points_away(&mesh.points, tri(face), c), "{face:?}");
        }
        assert_eq!(f.owner, vec![0; 4]);
    }

    /// Two tets sharing a face: one internal face, owned by the first and
    /// pointing into the second; an OBJ group's side set takes its faces out
    /// of `<block>_boundary`, which keeps the rest.
    #[test]
    fn two_tets_have_one_internal_face_and_patches_partition_the_boundary() {
        let mut points = UNIT.to_vec();
        points.push([1.0, 1.0, 1.0]);
        let tets = vec![[0, 1, 2, 3], [1, 4, 2, 3]];
        let mut mesh = VolumeMesh {
            points,
            blocks: vec![Block {
                name: "b".into(),
                tets: tets.clone(),
                ..Block::default()
            }],
            side_sets: Vec::new(),
        };
        mesh.add_boundary_side_sets();
        // Tet 1's sides other than the shared one (its side 3, nodes 1, 3, 2).
        let group: Vec<(u32, u8)> = vec![(1, 1), (1, 2), (1, 4)];
        mesh.side_sets.push(SideSet {
            name: "top".into(),
            sides: group,
        });
        let f = mesh.faces().unwrap();
        f.check(mesh.points.len()).unwrap();
        assert_eq!(f.internal(), 1);
        assert_eq!((f.owner[0], f.neighbour[0]), (0, 1));
        let mut shared = tri(f.faces.get(0));
        shared.sort_unstable();
        assert_eq!(shared, [1, 2, 3]);
        assert!(points_away(
            &mesh.points,
            tri(f.faces.get(0)),
            centroid(&mesh.points, tets[0])
        ));
        assert!(!points_away(
            &mesh.points,
            tri(f.faces.get(0)),
            centroid(&mesh.points, tets[1])
        ));
        // Patches in side set order, together covering the 6 boundary faces once.
        let names: Vec<(&str, usize)> = f
            .patches
            .iter()
            .map(|p| (p.name.as_str(), p.count))
            .collect();
        assert_eq!(names, vec![("b_boundary", 3), ("top", 3)]);
        assert_eq!(f.patches[0].start, 1);
        assert_eq!(f.patches[1].start, 4);
        for p in &f.patches {
            for k in p.start..p.start + p.count {
                let o = f.owner[k] as usize;
                assert_eq!(o, usize::from(p.name == "top"));
                assert!(points_away(
                    &mesh.points,
                    tri(f.faces.get(k)),
                    centroid(&mesh.points, tets[o])
                ));
            }
        }
        let mut all: Vec<[u32; 3]> = f
            .faces
            .iter()
            .map(|x| {
                let mut x = tri(x);
                x.sort_unstable();
                x
            })
            .collect();
        all.sort_unstable();
        all.dedup();
        assert_eq!(all.len(), 7);
        assert_eq!(
            f.zones,
            vec![Zone {
                name: "b".into(),
                start: 0,
                count: 2
            }]
        );
    }

    fn tri(face: &[u32]) -> [u32; 3] {
        face.try_into().unwrap()
    }

    /// Polygons keep each face's nodes; the check finds each broken
    /// convention.
    #[test]
    fn polygon_faces_and_their_check() {
        let mut p = Polygons::default();
        assert!(p.is_empty() && p.get(0).is_empty());
        p.push(&[0, 1, 2]);
        p.push(&[3, 4, 5, 6]);
        assert_eq!(
            (p.len(), p.get(1), p.get(2)),
            (2, &[3, 4, 5, 6][..], &[][..])
        );
        assert_eq!(p.nodes(), &[0, 1, 2, 3, 4, 5, 6]);
        assert!(!p.all_triangles());
        // Two cells sharing the quad: a valid polyhedral view.
        let mut faces = Polygons::default();
        for face in [
            &[0, 1, 2, 3][..],
            &[0, 1, 4],
            &[1, 2, 4],
            &[2, 3, 4],
            &[3, 0, 4],
        ] {
            faces.push(face);
        }
        let good = FaceMesh {
            faces,
            owner: vec![0, 1, 1, 1, 1],
            neighbour: vec![1],
            patches: vec![Patch {
                name: "w".into(),
                start: 1,
                count: 4,
            }],
            zones: vec![Zone {
                name: "z".into(),
                start: 0,
                count: 2,
            }],
            cells: 2,
            shape: CellShape::Polyhedron,
        };
        good.check(5).unwrap();
        let problem = |f: &FaceMesh, points: usize| match f.check(points) {
            Err(MeshProblem::BadFaceView { problem, .. }) => problem,
            other => panic!("{other:?}"),
        };
        assert_eq!(problem(&good, 4), "node out of range");
        let tets = FaceMesh {
            shape: CellShape::Tetrahedron,
            ..good.clone()
        };
        assert_eq!(problem(&tets, 5), "not a triangle in a tetrahedral mesh");
        let flipped = FaceMesh {
            owner: vec![1, 1, 1, 1, 1],
            neighbour: vec![0],
            ..good.clone()
        };
        assert_eq!(
            problem(&flipped, 5),
            "neighbour out of range or not above the owner"
        );
        let unpatched = FaceMesh {
            patches: vec![Patch {
                name: "w".into(),
                start: 1,
                count: 3,
            }],
            ..good.clone()
        };
        assert_eq!(problem(&unpatched, 5), "boundary faces in no patch");
        let unzoned = FaceMesh {
            zones: Vec::new(),
            ..good
        };
        assert_eq!(problem(&unzoned, 5), "cells in no zone");
    }

    #[test]
    fn a_face_on_three_tets_is_a_problem() {
        let mut points = UNIT.to_vec();
        points.push([1.0, 1.0, 1.0]);
        points.push([2.0, 2.0, 2.0]);
        let mesh = VolumeMesh {
            points,
            blocks: vec![Block {
                name: "b".into(),
                tets: vec![[0, 1, 2, 3], [1, 4, 2, 3], [1, 5, 2, 3]],
                ..Block::default()
            }],
            side_sets: Vec::new(),
        };
        assert!(matches!(
            mesh.faces(),
            Err(MeshProblem::FaceOnManyCells { .. })
        ));
    }

    #[test]
    fn validation_catches_inverted_and_bad_sides() {
        let mesh = VolumeMesh {
            points: UNIT.to_vec(),
            blocks: vec![Block {
                name: "b".into(),
                tets: vec![[0, 2, 1, 3], [0, 1, 2, 9]],
                ..Block::default()
            }],
            side_sets: vec![SideSet {
                name: "s".into(),
                sides: vec![(0, 5)],
            }],
        };
        let problems = mesh.validate(10);
        assert!(problems.contains(&MeshProblem::NotPositive { element: 0 }));
        assert!(problems.contains(&MeshProblem::NodeOutOfRange {
            element: 1,
            node: 9
        }));
        assert_eq!(problems.len(), 3);
    }

    /// A unit right wedge: the triangle (0,0), (1,0), (0,1) at z = 0, its
    /// top at z = 1.
    const WEDGE: [Point3; 6] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
    ];

    /// A unit pyramid: the square [0, 1]^2 at z = 0, its apex above its
    /// centre at z = 1.
    const PYRAMID: [Point3; 5] = [
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [1.0, 1.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.5, 0.5, 1.0],
    ];

    /// The ordinals match the Exodus II manual's 1-based tables exactly.
    #[test]
    fn wedge_and_pyramid_ordinals_match_the_exodus_tables() {
        let one_based = |sides: &[&[usize]]| -> Vec<Vec<usize>> {
            sides
                .iter()
                .map(|s| s.iter().map(|i| i + 1).collect())
                .collect()
        };
        assert_eq!(
            one_based(&WEDGE_SIDES),
            vec![
                vec![1, 2, 5, 4],
                vec![2, 3, 6, 5],
                vec![1, 4, 6, 3],
                vec![1, 3, 2],
                vec![4, 5, 6]
            ]
        );
        assert_eq!(
            one_based(&PYRAMID_SIDES),
            vec![
                vec![1, 2, 5],
                vec![2, 3, 5],
                vec![3, 4, 5],
                vec![4, 1, 5],
                vec![1, 4, 3, 2]
            ]
        );
        let tets: Vec<Vec<usize>> = TET_SIDES.iter().map(|s| s.to_vec()).collect();
        let lists: Vec<Vec<usize>> = TET_SIDE_LISTS.iter().map(|s| s.to_vec()).collect();
        assert_eq!(tets, lists);
    }

    /// On a single cell of each type: every side points away from the nodes
    /// off it, the sides close the cell (each edge in two, opposite ways),
    /// and the cell is valid.
    #[test]
    fn every_side_is_outward_on_a_single_cell_of_each_type() {
        let cells = [
            (Cell::Tet([0, 1, 2, 3]), UNIT.to_vec()),
            (Cell::Wedge([0, 1, 2, 3, 4, 5]), WEDGE.to_vec()),
            (Cell::Pyramid([0, 1, 2, 3, 4]), PYRAMID.to_vec()),
        ];
        for (cell, p) in &cells {
            assert_eq!(cell.is_valid(p), Some(true), "{cell:?}");
            assert_eq!(cell.nodes().len(), cell.kind().nodes());
            let mut edges: Vec<(u32, u32)> = Vec::new();
            for (s, face) in cell.sides() {
                let f = face.nodes();
                // Every way of taking three of its nodes in order (a quad's
                // four corners) has the nodes off the face behind it.
                for i in 0..f.len() {
                    let [a, b, c] =
                        [f[i], f[(i + 1) % f.len()], f[(i + 2) % f.len()]].map(|v| p[v as usize]);
                    for &v in cell.nodes().iter().filter(|v| !f.contains(v)) {
                        assert_eq!(
                            orient3d(a, b, c, p[v as usize]),
                            Sign::Negative,
                            "{cell:?} side {s}, corner {i}, node {v}"
                        );
                    }
                }
                for i in 0..f.len() {
                    edges.push((f[i], f[(i + 1) % f.len()]));
                }
            }
            for &(a, b) in &edges {
                assert!(edges.contains(&(b, a)), "{cell:?}: edge {a}-{b} once");
            }
            assert_eq!(cell.side(0), None);
            assert_eq!(cell.side(cell.side_count() + 1), None);
        }
        // Known planes.
        let w = Cell::Wedge([0, 1, 2, 3, 4, 5]);
        assert_eq!(w.side(4).unwrap().nodes(), &[0, 2, 1]); // z = 0
        assert_eq!(w.side(5).unwrap().nodes(), &[3, 4, 5]); // z = 1
        assert_eq!(w.side(1).unwrap().nodes(), &[0, 1, 4, 3]); // y = 0
        assert_eq!(w.side(3).unwrap().nodes(), &[0, 3, 5, 2]); // x = 0
        let q = Cell::Pyramid([0, 1, 2, 3, 4]);
        assert_eq!(q.side(5).unwrap().nodes(), &[0, 3, 2, 1]); // z = 0
        assert_eq!(q.side(1).unwrap().nodes(), &[0, 1, 4]);
    }

    #[test]
    fn inverted_and_twisted_cells_are_not_valid() {
        // Upside down: the top below the bottom.
        assert_eq!(
            Cell::Wedge([3, 4, 5, 0, 1, 2]).is_valid(&WEDGE),
            Some(false)
        );
        // The bottom reversed.
        assert_eq!(
            Cell::Wedge([0, 2, 1, 3, 5, 4]).is_valid(&WEDGE),
            Some(false)
        );
        // One top corner pushed past its neighbours' column: a corner flips.
        let mut p = WEDGE.to_vec();
        p[3] = [1.5, 1.5, 1.0];
        assert_eq!(Cell::Wedge([0, 1, 2, 3, 4, 5]).is_valid(&p), Some(false));
        // The apex below the base.
        let mut p = PYRAMID.to_vec();
        p[4][2] = -1.0;
        assert_eq!(Cell::Pyramid([0, 1, 2, 3, 4]).is_valid(&p), Some(false));
        // A bow-tie base.
        assert_eq!(
            Cell::Pyramid([0, 2, 1, 3, 4]).is_valid(&PYRAMID),
            Some(false)
        );
        assert_eq!(Cell::Pyramid([0, 1, 2, 3, 9]).is_valid(&PYRAMID), None);
    }

    #[test]
    fn cell_volumes() {
        let v = |cell: Cell, p: &[Point3]| cell_volume(p, &cell).unwrap();
        assert!((v(Cell::Tet([0, 1, 2, 3]), &UNIT) - 1.0 / 6.0).abs() < 1e-15);
        assert!((v(Cell::Wedge([0, 1, 2, 3, 4, 5]), &WEDGE) - 0.5).abs() < 1e-15);
        assert!((v(Cell::Pyramid([0, 1, 2, 3, 4]), &PYRAMID) - 1.0 / 3.0).abs() < 1e-15);
        // A sheared wedge keeps its volume.
        let p: Vec<Point3> = WEDGE
            .iter()
            .map(|q| [q[0] + 0.3 * q[2], q[1] - 0.2 * q[2], q[2]])
            .collect();
        assert!((v(Cell::Wedge([0, 1, 2, 3, 4, 5]), &p) - 0.5).abs() < 1e-15);
    }

    /// A wedge, a tet on its top and a pyramid on its first quad: one block,
    /// numbered tet, wedge, pyramid; two internal faces, a triangle and a
    /// quad, out of the lower cell; every face once.
    fn mixed() -> VolumeMesh {
        let mut points = WEDGE.to_vec();
        points.push([0.2, 0.2, 2.0]); // 6: the tet's apex over the top
        points.push([0.5, -1.0, 0.5]); // 7: the pyramid's apex beyond y = 0
        let mut mesh = VolumeMesh {
            points,
            blocks: vec![Block {
                name: "b".into(),
                tets: vec![[3, 4, 5, 6]],
                wedges: vec![[0, 1, 2, 3, 4, 5]],
                // Its base is the wedge's side 1 (0, 1, 4, 3), facing out of it.
                pyramids: vec![[0, 1, 4, 3, 7]],
            }],
            side_sets: Vec::new(),
        };
        mesh.side_sets.push(SideSet {
            name: "floor".into(),
            sides: vec![(1, 4)],
        });
        mesh.add_boundary_side_sets();
        mesh
    }

    #[test]
    fn a_mixed_block_has_matched_triangles_and_quads() {
        let mesh = mixed();
        assert!(mesh.validate(10).is_empty(), "{:?}", mesh.validate(10));
        assert_eq!(mesh.element_count(), 3);
        assert!(!mesh.tets_only());
        assert_eq!(mesh.element(1), Some(Cell::Wedge([0, 1, 2, 3, 4, 5])));
        assert_eq!(mesh.element(3), None);
        // 4 + 5 + 5 sides, two shared.
        assert_eq!(mesh.boundary_sides(0).len(), 14 - 4);
        let f = mesh.faces().unwrap();
        f.check(mesh.points.len()).unwrap();
        assert_eq!(f.shape, CellShape::Mixed);
        assert_eq!(f.cells, 3);
        assert_eq!(f.internal(), 2);
        assert_eq!(f.faces.len(), 12);
        // The tet (0) and the wedge (1) share the top; the wedge and the
        // pyramid (2) its first quad, listed out of the wedge.
        assert_eq!((f.owner[0], f.neighbour[0]), (0, 1));
        assert_eq!(f.faces.get(0).len(), 3);
        assert_eq!((f.owner[1], f.neighbour[1]), (1, 2));
        assert_eq!(f.faces.get(1), &[0, 1, 4, 3]);
        // The floor's own patch first, then the rest.
        assert_eq!(f.patches[0].name, "floor");
        assert_eq!(f.faces.get(f.patches[0].start), &[0, 2, 1]);
        let quads = f.faces.iter().filter(|q| q.len() == 4).count();
        assert_eq!(quads, 3 + 1 - 1);
        assert_eq!(f.zones[0].count, 3);
        let volume = 0.5
            + cell_volume(&mesh.points, &Cell::Tet([3, 4, 5, 6])).unwrap()
            + cell_volume(&mesh.points, &Cell::Pyramid([0, 1, 4, 3, 7])).unwrap();
        assert!((mesh.volume() - volume).abs() < 1e-15);
        assert_eq!(
            mesh.blocks[0].type_names(),
            vec![
                (CellType::Tetrahedron, "b".to_owned()),
                (CellType::Wedge, "b_layers".to_owned()),
                (CellType::Pyramid, "b_pyramids".to_owned())
            ]
        );
    }

    #[test]
    fn mixed_validation_catches_bad_sides_and_cells() {
        let mut mesh = mixed();
        mesh.blocks[0].wedges[0] = [3, 4, 5, 0, 1, 2];
        mesh.side_sets[0].sides.push((0, 5)); // a tet has four sides
        mesh.side_sets[0].sides.push((2, 5)); // a pyramid five
        let problems = mesh.validate(10);
        assert!(problems.contains(&MeshProblem::NotPositive { element: 1 }));
        assert!(problems.contains(&MeshProblem::BadSide {
            set: "floor".into(),
            element: 0,
            side: 5
        }));
        assert_eq!(problems.len(), 2, "{problems:?}");
    }
}
