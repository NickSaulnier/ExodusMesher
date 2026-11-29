//! The boundary layers joined to the tet core (Milestone 23, stage 3).
//!
//! A part with layer controls grows its layers from its surface remeshed at
//! the element size (`volume::remeshed_surface`; the repaired surface when
//! no rung of the remesher passes the gate, recorded), builds the prisms and
//! the core's surface over them (`layers::part_layer_mesh`), and meshes the
//! core from that surface with the conformal kernel, each of its triangles
//! its own facet so that none is retriangulated. Improvement never touches
//! the boundary, and grading here splits no boundary edge, so the core's
//! boundary stays the core's surface exactly: its tets meet the prisms' tops
//! and the pyramids' sides face to face, and the cells together are one
//! conformal mesh of the part.
//!
//! Where the kernel splits a triangle over the layers (a top or a pyramid's
//! side: a Steiner point the recovery needed), the wall faces under it keep
//! a layer fewer and the core is meshed again, at most `MAX_ATTEMPTS` times;
//! where the kernel fails, or the join is not a valid conformal mesh, the
//! part keeps no layers. Each is a `BL_JOIN_FAILED` warning. A triangle the
//! kernel splits on the part's own surface (the faces beside the walls, a
//! wall face with no layers) is the surface's, as in any mesh.
//!
//! The joined mesh is checked: every cell valid by exact orientation
//! (`mesh::Cell::is_valid`), every face on at most two cells
//! (`VolumeMesh::faces`), and its volume the surface's. Deterministic.

use std::collections::{BTreeMap, BTreeSet};

use mesher_geom::{Aabb, Point3};
use mesher_tet::layer_core::{CoreFace, CoreSurface};
use mesher_tet::{ConformingParams, GradeParams, ImproveParams, conforming_mesh, grade, improve};

use crate::layers::{Layers, PartLayerMesh, face_controls, part_layer_mesh};
use crate::mesh::{Block, Cell, VolumeMesh, cell_volume};
use crate::model::SurfaceModel;
use crate::repair::RepairedPart;
use crate::report::{DefectCode, JobConfig, Record, RecordLog, Stage};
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
        side_sets: vec![u32::MAX; n as usize],
        size: size.map(std::sync::Arc::new),
        // Refinement splits no boundary piece: the core's surface is the
        // layers', so only recovery may split it.
        min_boundary_size: f64::INFINITY,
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
                return Err(JoinFailure::Invalid(format!(
                    "a Steiner point on {} tops",
                    tris.len()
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
        columns.insert(sp, Column { points });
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
                    return Err(JoinFailure::Invalid(format!(
                        "a {:?} under a split top is not valid",
                        cell.kind()
                    )));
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
    Ok(fresh)
}

/// Check `joined` is a valid conformal mesh of `surface`'s solid.
fn check(surface: &RepairedPart, joined: &Joined) -> Result<(), JoinFailure> {
    let mesh = VolumeMesh {
        points: joined.points.clone(),
        blocks: vec![joined.block("part")],
        side_sets: Vec::new(),
    };
    if let Some(problem) = mesh.validate(1).first() {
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

/// The layers of part `r` and their join to its core: `None` when no layer
/// control covers it. Each join that fails is a `BL_JOIN_FAILED` warning in
/// `log`; the layers' own records go there too.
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
        match join(model, &surface, &layers.layers, &layers.core, h, config) {
            Ok(j) => Some(j),
            Err(failure) => {
                let (cause, reason) = match &failure {
                    JoinFailure::Kernel(e) => ("core_mesh", e.clone()),
                    JoinFailure::Invalid(e) => ("invalid", e.clone()),
                };
                log.push(
                    Record::new(DefectCode::BlJoinFailed, Stage::VolumeMesh)
                        .part(&r.name)
                        .measured("cause", cause)
                        .measured("reason", reason)
                        .hint("the layers could not be joined to the tet core: the part keeps no layers"),
                );
                None
            }
        }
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
    Some(PartJoin {
        surface,
        layers,
        joined,
    })
}
