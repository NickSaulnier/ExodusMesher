//! The boundary layers joined to the tet core (Milestone 23, stages 3 and 4).
//!
//! A part with layer controls grows its layers from its surface remeshed at
//! the element size (`volume::remeshed_surface`; the repaired surface when
//! no rung of the remesher passes the gate, recorded), builds the prisms and
//! the core's surface over them (`layers::part_layer_mesh`), and meshes the
//! core from that surface with the conformal kernel, each of its triangles
//! its own facet so that none is retriangulated. Improvement never touches
//! the boundary, and grading here splits no boundary edge, so the core's
//! boundary stays the core's surface but for the points recovery adds: its
//! tets meet the layers' cells face to face, and the cells together are one
//! conformal mesh of the part.
//!
//! A Steiner point the kernel puts on a top over the layers is carried down
//! to the wall in a column of its own, and the cells of each wall face it
//! splits are made again over the kernel's pieces ([`join`]). Where the
//! kernel fails, or the join is not a valid conformal mesh, the part keeps
//! no layers: a `BL_JOIN_FAILED` warning, or `BL_INVERTED_PRISM` for a cell
//! inverted. A triangle the kernel splits on the part's own surface (the
//! faces beside the walls, a wall face with no layers) is the surface's, as
//! in any mesh.
//!
//! The joined mesh is checked: every cell valid by exact orientation
//! (`mesh::Cell::is_valid`), every face on at most two cells
//! (`VolumeMesh::faces`), and its volume the surface's; then gated as a
//! finite-volume solver sees it ([`gate`]): every cell valid on the centres
//! a solver computes, and its quality (with the layer top's, and the volume
//! jump across it) measured, warned on beyond the tets' limits.
//! Deterministic.

use std::collections::{BTreeMap, BTreeSet};

use mesher_geom::{Aabb, Point3};
use mesher_tet::layer_core::{CoreFace, CoreSurface};
use mesher_tet::{ConformingParams, GradeParams, ImproveParams, conforming_mesh, grade, improve};

use mesher_tet::quality::WorstAt;

use crate::dual;
use crate::layers::{Layers, PartLayerMesh, face_controls, part_layer_mesh};
use crate::mesh::{Block, Cell, CellType, MeshProblem, VolumeMesh, cell_volume};
use crate::model::SurfaceModel;
use crate::repair::RepairedPart;
use crate::report::{
    DefectCode, JobConfig, JoinedQuality, QualityMeasure, Record, RecordLog, Stage, WorstCell,
};
use crate::volume::{MAX_SIZE_RATIO, remeshed_surface, size_field};

/// A part's layers and core, joined.
#[derive(Debug, Clone, PartialEq)]
pub struct Joined {
    /// The core surface's points (`CoreSurface::points`: the layers'
    /// points), then the Steiner points the kernel put on it and the
    /// centres of the layer cells it split, then the core's own.
    pub points: Vec<Point3>,
    /// The cells in the layers, Exodus order, each with its wall face and
    /// layer.
    pub wedges: Vec<[u32; 6]>,
    pub wedge_face: Vec<u32>,
    pub wedge_layer: Vec<u32>,
    pub pyramids: Vec<[u32; 5]>,
    pub pyramid_face: Vec<u32>,
    pub pyramid_layer: Vec<u32>,
    /// The tets in the layers (`layer_tets` of them, with `tet_face` and
    /// `tet_layer`), then the core's.
    pub tets: Vec<[u32; 4]>,
    pub tet_face: Vec<u32>,
    pub tet_layer: Vec<u32>,
    pub layer_tets: usize,
    /// Steiner points the kernel put on the core's surface over the
    /// layers, and the layer cells split into cones to take them.
    pub steiner_points: usize,
    pub coned_cells: usize,
    /// The kernel's boundary: each piece of the core's surface (in `points`'
    /// numbering) and the surface face it is a piece of.
    pub pieces: Vec<([u32; 3], u32)>,
    /// Each Steiner point's column carried down: the surface vertices it
    /// lies between (its top's corners, or its edge's ends) and its points
    /// layer by layer, the wall's first.
    pub steiner_columns: Vec<(Vec<u32>, Vec<u32>)>,
}

impl Joined {
    /// The layers' cells alone, before any join: the core's surface's
    /// points and cells.
    #[must_use]
    pub fn of_layers(core: &CoreSurface) -> Joined {
        Joined {
            points: core.points.clone(),
            wedges: core.wedges.clone(),
            wedge_face: core.wedge_face.clone(),
            wedge_layer: core.wedge_layer.clone(),
            pyramids: core.pyramids.clone(),
            pyramid_face: core.pyramid_face.clone(),
            pyramid_layer: core.pyramid_layer.clone(),
            tets: core.tets.clone(),
            tet_face: core.tet_face.clone(),
            tet_layer: core.tet_layer.clone(),
            layer_tets: core.tets.len(),
            steiner_points: 0,
            coned_cells: 0,
            pieces: Vec::new(),
            steiner_columns: Vec::new(),
        }
    }

    /// The cells as one block named `name`.
    #[must_use]
    pub fn block(&self, name: &str) -> Block {
        Block {
            name: name.to_owned(),
            tets: self.tets.clone(),
            wedges: self.wedges.clone(),
            pyramids: self.pyramids.clone(),
        }
    }
}

/// Why the core could not be joined.
#[derive(Debug, Clone, PartialEq)]
pub enum JoinFailure {
    /// The kernel did not mesh the core's surface.
    Kernel(String),
    /// The joined cells are not a valid conformal mesh.
    Invalid(String),
    /// A cell is inverted: by exact orientation of its corners, or (`solver`)
    /// as a finite-volume solver computes it (a face pyramid on its centre
    /// not positive, `dual::check`). The cell's type and centre, and how
    /// many there are.
    Inverted {
        kind: CellType,
        point: Point3,
        cells: usize,
        solver: bool,
    },
}

/// The centroid of `cell`'s nodes.
fn centroid(points: &[Point3], cell: &Cell) -> Point3 {
    let nodes = cell.nodes();
    let sum = nodes.iter().fold([0.0; 3], |s, &v| {
        mesher_geom::vec3::add(s, points.get(v as usize).copied().unwrap_or([0.0; 3]))
    });
    mesher_geom::vec3::scale(sum, 1.0 / nodes.len().max(1) as f64)
}

/// A part's layers, from the surface they grew on, and the joined mesh.
#[derive(Debug, Clone)]
pub struct PartJoin {
    /// The surface the layers grew from (remeshed, or the repaired one).
    pub surface: RepairedPart,
    pub layers: PartLayerMesh,
    /// `None` when the part keeps no layers (the join failed).
    pub joined: Option<Joined>,
}

/// Mesh the core over `core` (the core's surface of layers grown on
/// `surface`) and join it to the layers' cells.
///
/// # Errors
/// The [`JoinFailure`].
pub fn join(
    model: &SurfaceModel,
    surface: &RepairedPart,
    layers: &Layers,
    core: &CoreSurface,
    h: f64,
    config: &JobConfig,
) -> Result<Joined, JoinFailure> {
    let _prof = mesher_tet::prof::scope("join::join");
    // The core's surface on its own points.
    let used: BTreeSet<u32> = core.triangles.iter().flatten().copied().collect();
    let used: Vec<u32> = used.into_iter().collect();
    let local = |v: u32| used.binary_search(&v).map_or(u32::MAX, |i| i as u32);
    let core_part = RepairedPart {
        points: used.iter().map(|&v| core.points[v as usize]).collect(),
        faces: core.triangles.iter().map(|t| t.map(local)).collect(),
        vertex_origin: Vec::new(),
        face_origin: core
            .origin
            .iter()
            .map(|o| match *o {
                CoreFace::Top { face, .. } | CoreFace::Lifted { face } => {
                    surface.face_origin.get(face as usize).copied().flatten()
                }
            })
            .collect(),
        ..surface.clone()
    };
    let n = core_part.faces.len() as u32;
    let size = size_field(model, &core_part, h, config).filter(|f| !f.is_uniform());
    let params = ConformingParams {
        groups: (0..n).collect(),
        // Each triangle its own side set too, so that no rounding sliver
        // is flattened across one's edge (its pieces stay inside it).
        side_sets: Vec::new(),
        size: size.map(std::sync::Arc::new),
        // Refinement splits no boundary piece (the core's surface is the
        // layers', so only recovery may split it), but refines the interior
        // for quality as any mesh's.
        split_boundary: false,
        ..ConformingParams::with_size(h)
    };
    let m = conforming_mesh(&core_part.points, &core_part.faces, &params)
        .map_err(|e| JoinFailure::Kernel(e.to_string()))?;

    // One numbering: the core surface's points, then the Steiner points the
    // kernel put on it, then the core's own. Boundary points are never
    // moved, so they are found again by position after improvement.
    let key = |p: Point3| p.map(f64::to_bits);
    let mut all = core.points.clone();
    let mut by_position: BTreeMap<[u64; 3], u32> = used
        .iter()
        .map(|&v| (key(core.points[v as usize]), v))
        .collect();
    let mut gid = |p: Point3, all: &mut Vec<Point3>| -> u32 {
        *by_position.entry(key(p)).or_insert_with(|| {
            all.push(p);
            (all.len() - 1) as u32
        })
    };
    // Each core triangle's pieces in the kernel's boundary.
    let mut pieces: Vec<Vec<[u32; 3]>> = vec![Vec::new(); core.triangles.len()];
    for &(face, o) in &m.boundary {
        let face = face.map(|v| gid(m.points[v as usize], &mut all));
        if let Some(list) = pieces.get_mut(o as usize) {
            list.push(face);
        }
    }
    let steiner_from = core.points.len() as u32;
    let carried = carry(surface, layers, core, &pieces, steiner_from, &mut all)?;

    // Improve, grade without splitting the boundary, improve again.
    let improve_params = ImproveParams {
        max_size_ratio: MAX_SIZE_RATIO,
        ..ImproveParams::default()
    };
    let mut points = m.points;
    let mut tets = m.tets;
    let r = improve(&points, &tets, &improve_params);
    (points, tets) = (r.points, r.tets);
    let g = grade(
        &points,
        &tets,
        &[],
        &GradeParams {
            limit: MAX_SIZE_RATIO,
            split_boundary: false,
            ..GradeParams::default()
        },
    );
    if g.stats.splits > 0 {
        let r = improve(&g.points, &g.tets, &improve_params);
        (points, tets) = (r.points, r.tets);
    }
    let ids: Vec<u32> = points.iter().map(|&p| gid(p, &mut all)).collect();
    let mut joined = carried;
    joined.pieces = pieces
        .iter()
        .enumerate()
        .flat_map(|(t, list)| list.iter().map(move |&f| (f, t as u32)))
        .collect();
    joined.layer_tets = joined.tets.len();
    joined
        .tets
        .extend(tets.iter().map(|t| t.map(|v| ids[v as usize])));
    joined.points = all;
    check(surface, &joined)?;
    Ok(joined)
}

/// The layers' cells with the kernel's splits of the core's surface
/// carried down to the walls. Each Steiner point the kernel put on a top
/// gets a column of its own: at each layer the point at the same place
/// between the columns at its top's corners (each at that layer, or at its
/// level below it), up to the highest of their levels, where it is the
/// Steiner point itself. Each wall face whose top was split is cut as its
/// top's pieces, and the cells over each piece are made as the core's
/// surface makes them (prisms, and pyramids and tets where the columns'
/// levels differ). Each new cell is a slice of a cell before, so the
/// layers' checks hold; each is checked valid all the same. The cells,
/// each with its wall face and layer, as a [`Joined`] without points or
/// the core's tets.
///
/// # Errors
/// A [`JoinFailure::Invalid`] when a Steiner point is not on one top or
/// one edge, or a new cell is not valid.
fn carry(
    surface: &RepairedPart,
    layers: &Layers,
    core: &CoreSurface,
    pieces: &[Vec<[u32; 3]>],
    steiner_from: u32,
    all: &mut Vec<Point3>,
) -> Result<Joined, JoinFailure> {
    let mut out = Joined::of_layers(core);
    out.points.clear();
    // The Steiner points on each core triangle.
    let mut holds: BTreeMap<u32, BTreeSet<usize>> = BTreeMap::new();
    for (t, list) in pieces.iter().enumerate() {
        for &v in list.iter().flatten() {
            if v >= steiner_from {
                holds.entry(v).or_default().insert(t);
            }
        }
    }
    out.steiner_points = holds.len();
    if holds.is_empty() {
        return Ok(out);
    }
    let level = |v: u32| core.level(layers, v);
    // The point of input vertex `v`'s column at layer `j` (at its level
    // above it).
    let at = |v: u32, j: u32| layers.point(v, j.min(level(v))).unwrap_or(v);
    // Each Steiner point's column: its points by layer.
    struct Column {
        corners: Vec<u32>,
        points: Vec<u32>,
    }
    let mut columns: BTreeMap<u32, Column> = BTreeMap::new();
    for (&sp, ts) in &holds {
        // On one triangle (inside it) or two (on the edge they share).
        let tris: Vec<usize> = ts.iter().copied().collect();
        let corners: Vec<u32> = match tris.as_slice() {
            [t] => surface.faces[*t].to_vec(),
            [t, u] => {
                let shared: Vec<u32> = surface.faces[*t]
                    .iter()
                    .copied()
                    .filter(|v| surface.faces[*u].contains(v))
                    .collect();
                if shared.len() != 2 {
                    return Err(JoinFailure::Invalid(
                        "a Steiner point on two tops that share no edge".to_owned(),
                    ));
                }
                shared
            }
            _ => {
                let shared: BTreeSet<u32> = tris
                    .iter()
                    .flat_map(|&t| surface.faces[t])
                    .filter(|v| tris.iter().all(|&t| surface.faces[t].contains(v)))
                    .collect();
                return Err(JoinFailure::Invalid(format!(
                    "a Steiner point on {} tops ({:?}, sharing vertices {shared:?}; at {:?}; their triangles {:?})",
                    tris.len(),
                    tris,
                    all[sp as usize],
                    tris.iter()
                        .map(|&t| core.triangles[t].map(|v| all[v as usize]))
                        .collect::<Vec<_>>()
                )));
            }
        };
        // Its weights: by the corners' tops (their points at their levels).
        let q = all[sp as usize];
        let tops: Vec<Point3> = corners
            .iter()
            .map(|&v| all[at(v, level(v)) as usize])
            .collect();
        let weights: Vec<f64> = if tops.len() == 2 {
            let d = mesher_geom::vec3::sub(tops[1], tops[0]);
            let len2 = mesher_geom::vec3::dot(d, d);
            let t = if len2 > 0.0 {
                (mesher_geom::vec3::dot(mesher_geom::vec3::sub(q, tops[0]), d) / len2)
                    .clamp(0.0, 1.0)
            } else {
                0.5
            };
            vec![1.0 - t, t]
        } else {
            let (a, b, c) = (tops[0], tops[1], tops[2]);
            let n = mesher_geom::vec3::cross(
                mesher_geom::vec3::sub(b, a),
                mesher_geom::vec3::sub(c, a),
            );
            let area = |x: Point3, y: Point3, z: Point3| {
                mesher_geom::vec3::dot(
                    mesher_geom::vec3::cross(
                        mesher_geom::vec3::sub(y, x),
                        mesher_geom::vec3::sub(z, x),
                    ),
                    n,
                )
            };
            let whole = area(a, b, c);
            if whole.is_nan() || whole == 0.0 {
                return Err(JoinFailure::Invalid(
                    "a flat top holds a Steiner point".to_owned(),
                ));
            }
            vec![
                area(q, b, c) / whole,
                area(a, q, c) / whole,
                area(a, b, q) / whole,
            ]
        };
        let top = corners.iter().map(|&v| level(v)).max().unwrap_or(0);
        let mut points = Vec::with_capacity(top as usize + 1);
        for j in 0..=top {
            if j == top {
                points.push(sp);
            } else {
                let mut p = [0.0; 3];
                for (&v, &w) in corners.iter().zip(&weights) {
                    p = mesher_geom::vec3::add(
                        p,
                        mesher_geom::vec3::scale(all[at(v, j) as usize], w),
                    );
                }
                all.push(p);
                points.push((all.len() - 1) as u32);
            }
        }
        columns.insert(sp, Column { corners, points });
    }
    // A node of a cut face: an input vertex's column, or a Steiner point's.
    #[derive(Clone, Copy, PartialEq)]
    enum Node {
        Vertex(u32),
        Steiner(u32),
    }
    let node_level = |n: Node| match n {
        Node::Vertex(v) => level(v),
        Node::Steiner(s) => columns
            .get(&s)
            .map_or(0, |c| c.points.len().saturating_sub(1) as u32),
    };
    let node_at = |n: Node, j: u32| match n {
        Node::Vertex(v) => at(v, j),
        Node::Steiner(s) => columns
            .get(&s)
            .map_or(s, |c| c.points[(j as usize).min(c.points.len() - 1)]),
    };
    // The wall faces whose tops were split: their cells made again.
    let split: BTreeSet<usize> = holds.values().flatten().copied().collect();
    let keep = |f: u32| !split.contains(&(f as usize));
    let mut fresh = Joined::of_layers(&CoreSurface::default());
    fresh.steiner_points = holds.len();
    for (i, &w) in out.wedges.iter().enumerate() {
        if keep(out.wedge_face[i]) {
            fresh.wedges.push(w);
            fresh.wedge_face.push(out.wedge_face[i]);
            fresh.wedge_layer.push(out.wedge_layer[i]);
        }
    }
    for (i, &y) in out.pyramids.iter().enumerate() {
        if keep(out.pyramid_face[i]) {
            fresh.pyramids.push(y);
            fresh.pyramid_face.push(out.pyramid_face[i]);
            fresh.pyramid_layer.push(out.pyramid_layer[i]);
        }
    }
    for (i, &t) in out.tets.iter().enumerate() {
        if keep(out.tet_face[i]) {
            fresh.tets.push(t);
            fresh.tet_face.push(out.tet_face[i]);
            fresh.tet_layer.push(out.tet_layer[i]);
        }
    }
    let mut coned = 0;
    for &f in &split {
        // Only wall faces have cells; a face without layers is the part's
        // own surface, split as any mesh's.
        if !matches!(core.origin[f], CoreFace::Top { layer, .. } if layer > 0) {
            continue;
        }
        coned += 1;
        let tri = surface.faces[f];
        let corner_of = |id: u32| tri.iter().copied().find(|&v| at(v, level(v)) == id);
        for piece in &pieces[f] {
            let nodes: Vec<Node> = piece
                .iter()
                .map(|&id| match corner_of(id) {
                    Some(v) => Node::Vertex(v),
                    None => Node::Steiner(id),
                })
                .collect();
            let n = [nodes[0], nodes[1], nodes[2]];
            let ls = n.map(node_level);
            let most = ls.iter().copied().max().unwrap_or(0);
            for k in 1..=most {
                let up = |j: usize| ls[j] >= k;
                let pt = |j: usize, layer: u32| node_at(n[j], layer);
                let rising: Vec<usize> = (0..3).filter(|&j| up(j)).collect();
                let cell = match rising.len() {
                    3 => Cell::Wedge([
                        pt(0, k - 1),
                        pt(2, k - 1),
                        pt(1, k - 1),
                        pt(0, k),
                        pt(2, k),
                        pt(1, k),
                    ]),
                    2 => {
                        let z = (0..3).find(|&j| !up(j)).unwrap_or(0);
                        let (x, y) = ((z + 1) % 3, (z + 2) % 3);
                        Cell::Pyramid([
                            pt(x, k - 1),
                            pt(y, k - 1),
                            pt(y, k),
                            pt(x, k),
                            pt(z, ls[z]),
                        ])
                    }
                    _ => {
                        let x = rising[0];
                        let (y, z) = ((x + 1) % 3, (x + 2) % 3);
                        Cell::Tet([pt(x, k - 1), pt(z, ls[z]), pt(y, ls[y]), pt(x, k)])
                    }
                };
                if cell.is_valid(all) != Some(true) {
                    return Err(JoinFailure::Inverted {
                        kind: cell.kind(),
                        point: centroid(all, &cell),
                        cells: 1,
                        solver: false,
                    });
                }
                match cell {
                    Cell::Wedge(c) => {
                        fresh.wedges.push(c);
                        fresh.wedge_face.push(f as u32);
                        fresh.wedge_layer.push(k);
                    }
                    Cell::Pyramid(c) => {
                        fresh.pyramids.push(c);
                        fresh.pyramid_face.push(f as u32);
                        fresh.pyramid_layer.push(k);
                    }
                    Cell::Tet(c) => {
                        fresh.tets.push(c);
                        fresh.tet_face.push(f as u32);
                        fresh.tet_layer.push(k);
                    }
                }
            }
        }
    }
    fresh.coned_cells = coned;
    fresh.steiner_columns = columns
        .into_values()
        .map(|c| (c.corners, c.points))
        .collect();
    Ok(fresh)
}

/// Check `joined` is a valid conformal mesh of `surface`'s solid.
fn check(surface: &RepairedPart, joined: &Joined) -> Result<(), JoinFailure> {
    let mesh = VolumeMesh {
        points: joined.points.clone(),
        blocks: vec![joined.block("part")],
        side_sets: Vec::new(),
    };
    let problems = mesh.validate(usize::MAX);
    let inverted: Vec<u32> = problems
        .iter()
        .filter_map(|p| match p {
            MeshProblem::NotPositive { element } => Some(*element),
            _ => None,
        })
        .collect();
    if let Some(cell) = inverted.first().and_then(|&e| mesh.element(e)) {
        return Err(JoinFailure::Inverted {
            kind: cell.kind(),
            point: centroid(&mesh.points, &cell),
            cells: inverted.len(),
            solver: false,
        });
    }
    if let Some(problem) = problems.first() {
        return Err(JoinFailure::Invalid(format!("{problem:?}")));
    }
    mesh.faces()
        .map_err(|e| JoinFailure::Invalid(format!("{e:?}")))?;
    let cells: f64 = mesh
        .elements()
        .filter_map(|c: Cell| cell_volume(&mesh.points, &c))
        .sum();
    let whole = enclosed(&surface.points, &surface.faces);
    let off = (cells - whole).abs();
    if off.is_nan() || off > 1e-9 * whole.abs() {
        return Err(JoinFailure::Invalid(format!(
            "the cells hold {cells}, the surface {whole}"
        )));
    }
    Ok(())
}

/// The joined mesh's quality as a finite-volume solver sees it (stage 4):
/// through its face view, on the centres a solver computes
/// ([`dual::geometry`]).
#[derive(Debug, Clone, Default, PartialEq)]
pub struct JoinQuality {
    /// Closure and face pyramids ([`dual::check`]).
    pub check: dual::CellCheck,
    /// Non-orthogonality, skewness (interior, at the wall, on the boundary
    /// as `checkMesh` measures it) and flatness over every face
    /// ([`dual::quality`]; its size ratio, by volumes, is not used).
    pub quality: dual::PolyQuality,
    /// The largest ratio of face neighbours' longest edges (as the tets'
    /// gate measures gradation: a thin prism's longest edge is along the
    /// wall, so the layers' flatness is no jump), located.
    pub max_size_ratio: f64,
    pub worst_size_ratio: Option<WorstAt>,
    /// The layer top: the faces between a cell in the layers and a core tet.
    pub top_faces: usize,
    pub top_max_non_orthogonality_degrees: f64,
    pub top_mean_non_orthogonality_degrees: f64,
    pub top_max_skewness: f64,
    /// The volume jump across it: the larger cell's volume over the
    /// smaller's, the largest and the mean.
    pub top_max_volume_ratio: f64,
    pub top_mean_volume_ratio: f64,
    pub top_worst_non_orthogonality: Option<WorstAt>,
    pub top_worst_skewness: Option<WorstAt>,
    pub top_worst_volume_ratio: Option<WorstAt>,
}

/// Measure `joined` (a mesh [`join`] made). Cells are numbered as in
/// [`Joined::block`]: the layers' tets, the core's, the prisms, the
/// pyramids.
///
/// # Errors
/// A face shared by more than two cells: a bug, as [`join`] checks it.
pub fn quality(joined: &Joined) -> Result<JoinQuality, MeshProblem> {
    let mesh = VolumeMesh {
        points: joined.points.clone(),
        blocks: vec![joined.block("part")],
        side_sets: Vec::new(),
    };
    let faces = mesh.faces()?;
    let points = &mesh.points;
    let g = dual::geometry(points, &faces);
    let mut out = JoinQuality {
        check: dual::check(points, &faces, &g),
        quality: dual::quality(points, &faces, &g),
        ..JoinQuality::default()
    };
    // Each cell's longest edge, over its faces' edges.
    let mut longest = vec![0.0f64; faces.cells];
    for (k, face) in faces.faces.iter().enumerate() {
        let mut most = 0.0f64;
        for (i, &u) in face.iter().enumerate() {
            let w = face[(i + 1) % face.len()];
            let d = mesher_geom::vec3::sub(points[u as usize], points[w as usize]);
            most = most.max(mesher_geom::vec3::dot(d, d).sqrt());
        }
        longest[faces.owner[k] as usize] = longest[faces.owner[k] as usize].max(most);
        if let Some(&n) = faces.neighbour.get(k) {
            longest[n as usize] = longest[n as usize].max(most);
        }
    }
    let core = joined.layer_tets..joined.tets.len();
    let (mut angles, mut measured, mut ratios, mut jumps) = (0.0f64, 0usize, 0.0f64, 0usize);
    for k in 0..faces.internal() {
        let (o, n) = (faces.owner[k] as usize, faces.neighbour[k] as usize);
        let at = |value| WorstAt {
            value,
            tet: o,
            neighbour: Some(n),
            point: g.face_centres[k],
        };
        let (lo, ln) = (longest[o], longest[n]);
        if lo > 0.0 && ln > 0.0 {
            let ratio = (lo.max(ln) / lo.min(ln)).min(f64::MAX);
            out.max_size_ratio = out.max_size_ratio.max(ratio);
            dual::keep_larger(&mut out.worst_size_ratio, at(ratio));
        }
        if core.contains(&o) == core.contains(&n) {
            continue;
        }
        out.top_faces += 1;
        if let Some((angle, skew)) = dual::interior_face(points, &faces, &g, k) {
            out.top_max_non_orthogonality_degrees =
                out.top_max_non_orthogonality_degrees.max(angle);
            out.top_max_skewness = out.top_max_skewness.max(skew);
            angles += angle;
            measured += 1;
            dual::keep_larger(&mut out.top_worst_non_orthogonality, at(angle));
            dual::keep_larger(&mut out.top_worst_skewness, at(skew));
        }
        let (vo, vn) = (g.cell_volumes[o], g.cell_volumes[n]);
        if vo > 0.0 && vn > 0.0 {
            let ratio = (vo.max(vn) / vo.min(vn)).min(f64::MAX);
            out.top_max_volume_ratio = out.top_max_volume_ratio.max(ratio);
            ratios += ratio;
            jumps += 1;
            dual::keep_larger(&mut out.top_worst_volume_ratio, at(ratio));
        }
    }
    if measured > 0 {
        out.top_mean_non_orthogonality_degrees = angles / measured as f64;
    }
    if jumps > 0 {
        out.top_mean_volume_ratio = ratios / jumps as f64;
    }
    Ok(out)
}

/// The volume a closed surface oriented out of it encloses.
fn enclosed(points: &[Point3], faces: &[[u32; 3]]) -> f64 {
    faces
        .iter()
        .map(|f| {
            let [a, b, c] = f.map(|v| points[v as usize]);
            mesher_geom::vec3::dot(a, mesher_geom::vec3::cross(b, c)) / 6.0
        })
        .sum()
}

/// The record of a join that failed on part `name`: `BL_INVERTED_PRISM` for
/// an inverted cell (located at its centre), else `BL_JOIN_FAILED`.
#[must_use]
pub fn failure_record(name: &str, failure: &JoinFailure) -> Record {
    let failed = |cause: &str, reason: &str| {
        Record::new(DefectCode::BlJoinFailed, Stage::VolumeMesh)
            .part(name)
            .measured("cause", cause)
            .measured("reason", reason)
            .hint("the layers could not be joined to the tet core: the part keeps no layers")
    };
    match failure {
        JoinFailure::Kernel(e) => failed("core_mesh", e),
        JoinFailure::Invalid(e) => failed("invalid", e),
        JoinFailure::Inverted {
            kind,
            point,
            cells,
            solver,
        } => {
            let (stage, cause, hint) = if *solver {
                (
                    Stage::VolumeGate,
                    "solver_geometry",
                    "a cell of the joined mesh has a face whose pyramid on the cell's centre, as a finite-volume solver computes it, is not positive (located: the first, at its nodes' centroid); a solver would reject it, so the part keeps no layers",
                )
            } else {
                (
                    Stage::VolumeMesh,
                    "orientation",
                    "a cell of the joined mesh is inverted or flat by exact orientation of its corners (located: the first, at its nodes' centroid); the part keeps no layers",
                )
            };
            Record::new(DefectCode::BlInvertedPrism, stage)
                .part(name)
                .measured("cause", cause)
                .measured(
                    "cell_type",
                    match kind {
                        CellType::Tetrahedron => "tet",
                        CellType::Wedge => "prism",
                        CellType::Pyramid => "pyramid",
                    },
                )
                .measured("cells", *cells as u64)
                .threshold("cells", 0u64)
                .point(*point)
                .hint(hint)
        }
    }
}

/// The volume gate on a joined mesh (Milestone 23, stage 4): its cells as a
/// finite-volume solver computes them ([`quality`]). A cell a solver would
/// see inverted fails the join ([`JoinFailure::Inverted`], `solver`);
/// quality beyond the tets' limits is `VOL_LOW_QUALITY` and `VOL_GRADATION`
/// (with `cells` `layers`), located, as for tets. The summary of the mesh's
/// quality.
///
/// # Errors
/// The [`JoinFailure`].
pub fn gate(
    name: &str,
    joined: &Joined,
    log: &mut RecordLog,
) -> Result<JoinedQuality, JoinFailure> {
    use crate::volume::{MAX_BOUNDARY_SKEWNESS, MAX_NON_ORTHOGONALITY_DEGREES, MAX_SKEWNESS};
    let q = quality(joined).map_err(|e| JoinFailure::Invalid(format!("{e:?}")))?;
    let c = &q.check;
    if !c.valid() {
        let first = c.inverted_pyramids.0.first().or(c.open.0.first()).copied();
        let cell = first.and_then(|e| joined.block("part").cells().nth(e as usize));
        let (kind, point) = cell.map_or((CellType::Tetrahedron, [0.0; 3]), |cell| {
            (cell.kind(), centroid(&joined.points, &cell))
        });
        return Err(JoinFailure::Inverted {
            kind,
            point,
            cells: c.inverted_pyramids.1 + c.open.1,
            solver: true,
        });
    }
    let p = &q.quality;
    let record = |code| {
        Record::new(code, Stage::VolumeGate)
            .part(name)
            .measured("cells", "layers")
    };
    let located = |rec: Record, w: Option<WorstAt>| match w {
        Some(w) => {
            let rec = rec.measured("cell", w.tet as u64 + 1).point(w.point);
            match w.neighbour {
                Some(n) => rec.measured("neighbour", n as u64 + 1),
                None => rec,
            }
        }
        None => rec,
    };
    if p.max_non_orthogonality_degrees > MAX_NON_ORTHOGONALITY_DEGREES {
        log.push(located(
            record(DefectCode::VolLowQuality)
                .measured("max_non_orthogonality_degrees", p.max_non_orthogonality_degrees)
                .threshold("max_non_orthogonality_degrees", MAX_NON_ORTHOGONALITY_DEGREES)
                .hint("faces of the joined mesh whose normal is far from the line joining their cells' centres (located: the worst); a solver needs strong non-orthogonal correction there"),
            p.worst_non_orthogonality,
        ));
    }
    if p.max_skewness > MAX_SKEWNESS {
        log.push(located(
            record(DefectCode::VolLowQuality)
                .measured("max_skewness", p.max_skewness)
                .threshold("max_skewness", MAX_SKEWNESS)
                .hint("faces of the joined mesh whose centre is far from where the line joining their cells' centres crosses them (located: the worst); interpolation to the face loses accuracy there"),
            p.worst_skewness,
        ));
    }
    if p.boundary_max_skewness > MAX_BOUNDARY_SKEWNESS {
        log.push(located(
            record(DefectCode::VolLowQuality)
                .measured("boundary_max_skewness", p.boundary_max_skewness)
                .threshold("boundary_max_skewness", MAX_BOUNDARY_SKEWNESS)
                .hint("a boundary face whose centre is far off to the side of its cell's centre, as checkMesh measures skewness at the wall (located: the worst); checkMesh fails the mesh on skewness"),
            p.boundary_worst_skewness,
        ));
    }
    if q.max_size_ratio > MAX_SIZE_RATIO {
        log.push(located(
            record(DefectCode::VolGradation)
                .measured("max_size_ratio", q.max_size_ratio)
                .threshold("max_size_ratio", MAX_SIZE_RATIO)
                .hint("a small cell of the joined mesh meets a much larger one across a face, by their longest edges (located: the worst)"),
            q.worst_size_ratio,
        ));
    }
    Ok(summary(&q))
}

/// The report's summary of a joined mesh's quality.
fn summary(q: &JoinQuality) -> JoinedQuality {
    let p = &q.quality;
    let worst = |list: &[(QualityMeasure, bool, Option<WorstAt>)]| -> Vec<WorstCell> {
        list.iter()
            .filter_map(|&(measure, wall, w)| {
                let w = w?;
                w.value.is_finite().then(|| WorstCell {
                    measure,
                    wall,
                    value: w.value,
                    element: w.tet as u64 + 1,
                    neighbour: w.neighbour.map(|n| n as u64 + 1),
                    point: w.point,
                })
            })
            .collect()
    };
    JoinedQuality {
        cells: p.cells as u64,
        faces: p.faces as u64,
        volume: q.check.volume,
        max_non_orthogonality_degrees: p.max_non_orthogonality_degrees,
        mean_non_orthogonality_degrees: p.mean_non_orthogonality_degrees,
        max_skewness: p.max_skewness,
        wall_max_non_orthogonality_degrees: p.wall_max_non_orthogonality_degrees,
        wall_max_skewness: p.wall_max_skewness,
        boundary_max_skewness: p.boundary_max_skewness,
        max_flatness_degrees: p.max_flatness_degrees,
        max_size_ratio: q.max_size_ratio,
        top_faces: q.top_faces as u64,
        top_max_non_orthogonality_degrees: q.top_max_non_orthogonality_degrees,
        top_mean_non_orthogonality_degrees: q.top_mean_non_orthogonality_degrees,
        top_max_skewness: q.top_max_skewness,
        top_max_volume_ratio: q.top_max_volume_ratio,
        top_mean_volume_ratio: q.top_mean_volume_ratio,
        worst_cells: worst(&[
            (
                QualityMeasure::NonOrthogonality,
                false,
                p.worst_non_orthogonality,
            ),
            (QualityMeasure::Skewness, false, p.worst_skewness),
            (
                QualityMeasure::NonOrthogonality,
                true,
                p.wall_worst_non_orthogonality,
            ),
            (QualityMeasure::Skewness, true, p.wall_worst_skewness),
            (QualityMeasure::SizeRatio, false, q.worst_size_ratio),
        ]),
        top_worst_cells: worst(&[
            (
                QualityMeasure::NonOrthogonality,
                false,
                q.top_worst_non_orthogonality,
            ),
            (QualityMeasure::Skewness, false, q.top_worst_skewness),
            (QualityMeasure::VolumeRatio, false, q.top_worst_volume_ratio),
        ]),
    }
}

/// The layers of part `r` and their join to its core: `None` when no layer
/// control covers it. Each join that fails is a `BL_JOIN_FAILED` or
/// `BL_INVERTED_PRISM` warning in `log`, and the part keeps no layers; the
/// layers' own records, and the joined mesh's gate's (`VOL_LOW_QUALITY`,
/// `VOL_GRADATION`), go there too.
pub fn part_join(
    model: &SurfaceModel,
    r: &RepairedPart,
    config: &JobConfig,
    log: &mut RecordLog,
) -> Option<PartJoin> {
    let _prof = mesher_tet::prof::scope("join::part_join");
    if face_controls(model, r, config).iter().all(Option::is_none) {
        return None;
    }
    let surface = match remeshed_surface(model, r, config) {
        Ok(s) => s,
        Err(reason) => {
            log.push(
                Record::new(DefectCode::BlJoinFailed, Stage::VolumeMesh)
                    .part(&r.name)
                    .measured("cause", "remesh")
                    .measured("reason", reason)
                    .hint("no remeshing of the surface passed the surface gate: the layers grow from the repaired surface as it is"),
            );
            r.clone()
        }
    };
    let mut layers = part_layer_mesh(model, &surface, config, log)?;
    let diagonal = Aabb::of_points(&surface.points).diagonal();
    let h = crate::sizes::part_size(&surface, config) * diagonal;
    let joined = if layers.core.wedges.is_empty()
        && layers.core.pyramids.is_empty()
        && layers.core.tets.is_empty()
    {
        None
    } else {
        match join(model, &surface, &layers.layers, &layers.core, h, config).and_then(|j| {
            let q = gate(&r.name, &j, log)?;
            Ok((j, q))
        }) {
            Ok(jq) => Some(jq),
            Err(failure) => {
                log.push(failure_record(&r.name, &failure));
                None
            }
        }
    };
    let (joined, joined_quality) = match joined {
        Some((j, q)) => (Some(j), Some(q)),
        None => (None, None),
    };
    // The summary of the layers kept.
    let core = &layers.core;
    let s = &mut layers.summary;
    s.prisms = joined.as_ref().map_or(0, |j| j.wedges.len() as u64);
    s.pyramids = joined.as_ref().map_or(0, |j| j.pyramids.len() as u64);
    s.layer_tets = joined.as_ref().map_or(0, |j| j.layer_tets as u64);
    s.steiner_points = joined.as_ref().map_or(0, |j| j.steiner_points as u64);
    s.coned_cells = joined.as_ref().map_or(0, |j| j.coned_cells as u64);
    s.core_faces = core.triangles.len() as u64;
    s.lowered_faces = core.lowered.len() as u64;
    s.joined = joined.is_some();
    s.core_tets = joined
        .as_ref()
        .map_or(0, |j| (j.tets.len() - j.layer_tets) as u64);
    s.ramped_faces = core.ramped(&surface.faces, &layers.layers).len() as u64;
    let controls = face_controls(model, &surface, config);
    s.full_faces = controls
        .iter()
        .zip(&core.built)
        .filter(|&(c, &b)| {
            c.is_some_and(|c| {
                joined.is_some() && config.layers.get(c).is_some_and(|l| l.layers == b)
            })
        })
        .count() as u64;
    s.quality = joined_quality;
    Some(PartJoin {
        surface,
        layers,
        joined,
    })
}

/// A part's joined cells as the mesh files hold them (stage 5): one block
/// of its tets (the layers', then the core's), prisms and pyramids, and its
/// boundary sides by OBJ group. Elements are numbered in the block's order
/// (`mesh::Block::cells`), sides by Exodus ordinal.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct JoinedCells {
    pub points: Vec<Point3>,
    pub tets: Vec<[u32; 4]>,
    pub wedges: Vec<[u32; 6]>,
    pub pyramids: Vec<[u32; 5]>,
    /// The boundary sides of each OBJ group, by name: the walls on the
    /// layer cells' bottoms, the faces beside them on the layer cells'
    /// sides at the walls' borders and on the core's tets.
    pub groups: Vec<(String, Vec<(u32, u8)>)>,
    /// The layer top: each layer cell's side facing a core tet.
    pub layer_top: Vec<(u32, u8)>,
}

/// The cells of `pj`'s joined mesh with their boundary sides labelled by
/// the surface faces they lie on, and those faces' OBJ groups; `None` when
/// the part keeps no layers.
///
/// A core tet's boundary side is a piece of the core's surface (the
/// kernel's boundary), so of its face. A layer cell's is on its own wall
/// face when every node is at the wall (the surface's vertices and the
/// carried columns' first points), else on its wall face's border, at the
/// layers' side over one of its edges: that is in the plane of the face
/// across the edge (border columns slide on it), whose side it is.
///
/// # Errors
/// A [`JoinFailure::Invalid`] when a boundary side is on neither (the join
/// is not conformal).
pub fn cells(model: &SurfaceModel, pj: &PartJoin) -> Result<Option<JoinedCells>, JoinFailure> {
    let Some(joined) = &pj.joined else {
        return Ok(None);
    };
    let surface = &pj.surface;
    let layers = &pj.layers.layers;
    let n_surface = surface.points.len() as u32;
    // Each node's surface vertices: a column's point its vertex, a carried
    // column's its corners; and whether it is at the wall.
    let mut vertices: BTreeMap<u32, Vec<u32>> = BTreeMap::new();
    let mut wall: BTreeSet<u32> = BTreeSet::new();
    for (c, &v) in layers.column_vertices.iter().enumerate() {
        let (Some(first), Some(&n)) = (
            layers.column_first.get(c).copied().flatten(),
            layers.column_layers.get(c),
        ) else {
            continue;
        };
        for p in first..first + n {
            vertices.insert(p, vec![v]);
        }
    }
    for (corners, points) in &joined.steiner_columns {
        for (j, &p) in points.iter().enumerate() {
            vertices.insert(p, corners.clone());
            if j == 0 {
                wall.insert(p);
            }
        }
    }
    let vertices_of = |p: u32| -> Vec<u32> {
        if p < n_surface {
            vec![p]
        } else {
            vertices.get(&p).cloned().unwrap_or_default()
        }
    };
    let at_wall = |p: u32| p < n_surface || wall.contains(&p);
    // The surface's faces across each edge.
    let mut across: BTreeMap<(u32, u32), Vec<u32>> = BTreeMap::new();
    for (f, t) in surface.faces.iter().enumerate() {
        for k in 0..3 {
            let (u, v) = (t[k], t[(k + 1) % 3]);
            across
                .entry((u.min(v), u.max(v)))
                .or_default()
                .push(f as u32);
        }
    }
    let mut piece_of: BTreeMap<[u32; 3], u32> = BTreeMap::new();
    for &(mut nodes, f) in &joined.pieces {
        nodes.sort_unstable();
        piece_of.insert(nodes, f);
    }

    let block = joined.block("part");
    let cells: Vec<Cell> = block.cells().collect();
    let (n_tets, n_wedges) = (joined.tets.len(), joined.wedges.len());
    let core = |e: usize| (joined.layer_tets..n_tets).contains(&e);
    // A layer cell's wall face.
    let wall_face = |e: usize| -> Option<u32> {
        if e < joined.layer_tets {
            joined.tet_face.get(e).copied()
        } else if e < n_tets {
            None
        } else if e < n_tets + n_wedges {
            joined.wedge_face.get(e - n_tets).copied()
        } else {
            joined.pyramid_face.get(e - n_tets - n_wedges).copied()
        }
    };
    let mut keys: Vec<([u32; 4], u32, u8)> = Vec::with_capacity(5 * cells.len());
    for (e, cell) in cells.iter().enumerate() {
        for (side, face) in cell.sides() {
            keys.push((face.key(), e as u32, side));
        }
    }
    keys.sort_unstable();
    let mut on_face: Vec<(u32, u8, u32)> = Vec::new();
    let mut layer_top = Vec::new();
    let mut i = 0;
    while i < keys.len() {
        let j = (i..keys.len())
            .find(|&j| keys[j].0 != keys[i].0)
            .unwrap_or(keys.len());
        match keys[i..j] {
            [(_, e, side)] => {
                let nodes: Vec<u32> = cells[e as usize]
                    .side(side)
                    .map(|f| f.nodes().to_vec())
                    .unwrap_or_default();
                let f = if core(e as usize) {
                    core_side(&nodes, &piece_of, &joined.points)?
                } else {
                    let own = wall_face(e as usize).ok_or_else(|| {
                        JoinFailure::Invalid(format!("cell {e} has no wall face"))
                    })?;
                    if nodes.iter().all(|&p| at_wall(p)) {
                        own
                    } else {
                        let edge: BTreeSet<u32> =
                            nodes.iter().flat_map(|&p| vertices_of(p)).collect();
                        let edge: Vec<u32> = edge.into_iter().collect();
                        let tri = surface.faces.get(own as usize).copied().unwrap_or_default();
                        let other = match edge[..] {
                            [u, v] if tri.contains(&u) && tri.contains(&v) => across
                                .get(&(u, v))
                                .and_then(|fs| fs.iter().copied().find(|&g| g != own)),
                            _ => None,
                        };
                        other.ok_or_else(|| {
                            JoinFailure::Invalid(format!(
                                "a layer cell's boundary side is neither on its wall nor at its border (at {:?})",
                                nodes.first().and_then(|&p| joined.points.get(p as usize))
                            ))
                        })?
                    }
                };
                on_face.push((e, side, f));
            }
            [(_, a, sa), (_, b, sb)] => {
                if core(a as usize) != core(b as usize) {
                    layer_top.push(if core(a as usize) { (b, sb) } else { (a, sa) });
                }
            }
            _ => {
                return Err(JoinFailure::Invalid(
                    "a face on more than two cells".to_owned(),
                ));
            }
        }
        i = j;
    }
    let group_of = |f: u32| -> Option<&String> {
        surface
            .face_origin
            .get(f as usize)
            .copied()
            .flatten()
            .and_then(|t| model.polygon_of(t))
            .and_then(|p| p.group)
            .and_then(|g| model.groups.get(g as usize))
    };
    let mut groups: BTreeMap<String, Vec<(u32, u8)>> = BTreeMap::new();
    for &(e, side, f) in &on_face {
        if let Some(g) = group_of(f) {
            groups.entry(g.clone()).or_default().push((e, side));
        }
    }
    for sides in groups.values_mut() {
        sides.sort_unstable();
    }
    layer_top.sort_unstable();
    Ok(Some(JoinedCells {
        points: joined.points.clone(),
        tets: block.tets,
        wedges: block.wedges,
        pyramids: block.pyramids,
        groups: groups.into_iter().collect(),
        layer_top,
    }))
}

/// The surface face a core tet's boundary side (`nodes`) is a piece of.
fn core_side(
    nodes: &[u32],
    piece_of: &BTreeMap<[u32; 3], u32>,
    points: &[Point3],
) -> Result<u32, JoinFailure> {
    let mut k: Vec<u32> = nodes.to_vec();
    k.sort_unstable();
    let at = k.first().and_then(|&p| points.get(p as usize)).copied();
    <[u32; 3]>::try_from(k)
        .ok()
        .and_then(|k| piece_of.get(&k).copied())
        .ok_or_else(|| {
            JoinFailure::Invalid(format!(
                "a core tet's boundary side is not on the core's surface (at {at:?})"
            ))
        })
}

/// [`part_join`], and the joined cells for the mesh files (stage 5):
/// `None` when no layer control covers the part. A part without a mesh of
/// its own (`meshed` false: every kernel failed it without layers) keeps
/// no layers, as does one whose boundary sides cannot all be labelled
/// ([`cells`]): a `BL_JOIN_FAILED` warning each.
pub fn part_join_cells(
    model: &SurfaceModel,
    r: &RepairedPart,
    config: &JobConfig,
    meshed: bool,
    log: &mut RecordLog,
) -> Option<(PartJoin, Option<JoinedCells>)> {
    let mut pj = part_join(model, r, config, log)?;
    if pj.joined.is_none() {
        return Some((pj, None));
    }
    let record = if meshed {
        match cells(model, &pj) {
            Ok(c) => return Some((pj, c)),
            Err(failure) => failure_record(&r.name, &failure),
        }
    } else {
        Record::new(DefectCode::BlJoinFailed, Stage::VolumeMesh)
            .part(&r.name)
            .measured("cause", "unmeshed")
            .measured("reason", "the part has no mesh without layers")
            .hint("every kernel failed the part without layers, so it has no mesh; its joined layers are not written either")
    };
    log.push(record);
    keep_no_layers(&mut pj);
    Some((pj, None))
}

/// Drop `pj`'s join: the part keeps no layers.
fn keep_no_layers(pj: &mut PartJoin) {
    pj.joined = None;
    let s = &mut pj.layers.summary;
    s.joined = false;
    s.prisms = 0;
    s.pyramids = 0;
    s.layer_tets = 0;
    s.steiner_points = 0;
    s.coned_cells = 0;
    s.core_tets = 0;
    s.full_faces = 0;
    s.quality = None;
}
