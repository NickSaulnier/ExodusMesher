//! The core's surface (Milestone 23, stage 2): the closed surface the
//! boundary layers leave for the tet core to fill, and the cells under it.
//!
//! Given a closed surface oriented out of its volume, its wall faces and the
//! layers built on them ([`Layers`], from [`crate::layers::build_layers`]),
//! each column's *level* is the fewest layers of the wall faces around its
//! vertex, and the core's surface is the input's with every vertex that has
//! a column moved up it to its level: a wall face becomes its *top*, a face
//! without layers beside the walls is *lifted* (its border vertices moved
//! up the columns there, so it meets the layers' sides). The surface keeps
//! the input's triangles, so it is closed wherever the input is; and where
//! faces beside each other were built with different layers it ramps
//! across a face rather than stepping, so the core meets no narrow faces
//! (pyramids on the steps, the first design, were needles an element wide
//! and a fraction of a layer tall, and the tet kernel refined around them
//! without end: decided Nov 28, 2026).
//!
//! Under each wall face the cells fill the space between the face and its
//! top, layer by layer (*collapsed prisms*): at layer `k` a column whose
//! level is at least `k` rises from its point at `k - 1` to `k`, one below
//! that stays at its level's point; three rising columns make a prism, two
//! a pyramid (its base the two columns' side, its apex the third column's
//! point), one a tet. Every cell is inside the prisms built (the face was
//! built with at least as many layers as any of its columns' levels), so
//! the layers' collision checks hold for them too; each is checked valid by
//! exact orientation of its corners all the same.
//!
//! The surface is checked: every lifted face turned as before and not flat,
//! no two triangles crossing (exact tests). Where a check fails, or a cell
//! is not valid, the faces concerned are given a layer fewer and the
//! surface is made again ([`Lowering`]); at worst every face keeps none and
//! the core's surface is the input's.
//!
//! The triangles are oriented out of the core (as the input's are out of
//! its volume). Cells are in Exodus order (`mesher_core::mesh`): a wedge's
//! bottom facing its top, a pyramid's base facing its apex, a tet positive.
//! Deterministic.

use std::collections::{BTreeMap, BTreeSet};

use mesher_geom::bvh::Bvh;
use mesher_geom::intersect::faces_intersect;
use mesher_geom::predicates::orient3d;
use mesher_geom::vec3::{add, cross, sub};
use mesher_geom::{Point3, Sign, TriangleSoup};

use crate::layers::Layers;

/// Where a triangle of the core's surface comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum CoreFace {
    /// Wall face `face`'s top; `layer` is the highest level of its columns
    /// (0: the face itself, with no layers under it).
    Top { face: u32, layer: u32 },
    /// Face `face`, without layers, its vertices moved up the columns
    /// beside it (the face itself where it has none).
    Lifted { face: u32 },
}

/// Why faces were given fewer layers so that the core's surface is clean.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Lowering {
    /// A face without layers beside these would turn over (or flatten)
    /// where its vertices rise up the columns.
    Lifted,
    /// A cell under these faces is not valid.
    Cell,
    /// The core's surface over these faces crossed itself.
    Surface,
}

impl Lowering {
    /// The name in records.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Lowering::Lifted => "lifted_face",
            Lowering::Cell => "invalid_cell",
            Lowering::Surface => "core_surface",
        }
    }
}

/// The core's surface and the cells between it and the walls.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CoreSurface {
    /// The layers' points.
    pub points: Vec<Point3>,
    /// Oriented out of the core: the input's triangles, their vertices
    /// moved up their columns, in the input's order.
    pub triangles: Vec<[u32; 3]>,
    pub origin: Vec<CoreFace>,
    /// Exodus order: bottom facing top. Each one's wall face and layer.
    pub wedges: Vec<[u32; 6]>,
    pub wedge_face: Vec<u32>,
    pub wedge_layer: Vec<u32>,
    /// Exodus order: base facing apex. Each one's wall face and layer.
    pub pyramids: Vec<[u32; 5]>,
    pub pyramid_face: Vec<u32>,
    pub pyramid_layer: Vec<u32>,
    /// Positive. Each one's wall face and layer.
    pub tets: Vec<[u32; 4]>,
    pub tet_face: Vec<u32>,
    pub tet_layer: Vec<u32>,
    /// Per input face, the layers it keeps (its own columns may have fewer:
    /// their levels); 0 for faces without layers.
    pub built: Vec<u32>,
    /// Per column (as `Layers::column_vertices`), its level.
    pub levels: Vec<u32>,
    /// The faces given fewer layers here: the face, the layers it had, the
    /// layers it keeps, and why (the first reason it was lowered).
    pub lowered: Vec<(u32, u32, u32, Lowering)>,
}

impl CoreSurface {
    /// The level of vertex `v`'s column (0 without one).
    #[must_use]
    pub fn level(&self, layers: &Layers, v: u32) -> u32 {
        level(layers, &self.levels, v)
    }

    /// The faces with layers some of whose columns have fewer (a column's
    /// level is the fewest layers of the faces around it): each keeps its
    /// layers in the middle, fewer towards those corners.
    #[must_use]
    pub fn ramped(&self, triangles: &[[u32; 3]], layers: &Layers) -> Vec<u32> {
        (0..triangles.len())
            .filter(|&f| {
                let b = self.built.get(f).copied().unwrap_or(0);
                b > 0
                    && triangles[f]
                        .iter()
                        .any(|&v| level(layers, &self.levels, v) < b)
            })
            .map(|f| f as u32)
            .collect()
    }
}

/// The level of vertex `v`'s column (0 without one).
fn level(layers: &Layers, levels: &[u32], v: u32) -> u32 {
    layers
        .column_vertices
        .binary_search(&v)
        .ok()
        .and_then(|c| levels.get(c).copied())
        .unwrap_or(0)
}

/// The core's surface over `layers` on the wall faces (`wall[t]`) of a
/// closed surface oriented out of its volume, as the module describes.
#[must_use]
pub fn core_surface(
    points: &[Point3],
    triangles: &[[u32; 3]],
    wall: &[bool],
    layers: &Layers,
) -> CoreSurface {
    let is_wall = |t: usize| wall.get(t).copied().unwrap_or(false);
    let mut built: Vec<u32> = (0..triangles.len())
        .map(|f| {
            if is_wall(f) {
                layers.face_built.get(f).copied().unwrap_or(0)
            } else {
                0
            }
        })
        .collect();
    let original = built.clone();
    // Each vertex's faces.
    let mut faces_at: Vec<Vec<usize>> = vec![Vec::new(); points.len()];
    for (f, t) in triangles.iter().enumerate() {
        for &v in t {
            if let Some(list) = faces_at.get_mut(v as usize) {
                list.push(f);
            }
        }
    }
    let mut why: BTreeMap<u32, Lowering> = BTreeMap::new();
    loop {
        let demands = match assemble(points, triangles, wall, layers, &built, &faces_at) {
            Ok(mut surface) => {
                surface.lowered = (0..triangles.len())
                    .filter(|&f| built[f] < original[f])
                    .map(|f| {
                        let reason = why.get(&(f as u32)).copied().unwrap_or(Lowering::Surface);
                        (f as u32, original[f], built[f], reason)
                    })
                    .collect();
                return surface;
            }
            Err(demands) => demands,
        };
        let mut lowered_any = false;
        for (f, to, reason) in demands {
            if to < built[f] {
                built[f] = to;
                why.entry(f as u32).or_insert(reason);
                lowered_any = true;
            }
        }
        if !lowered_any {
            // Nothing left to lower where the problem is: no layers at all,
            // which leaves the input's own (closed) surface.
            let mut s = bare(triangles, wall, layers);
            s.lowered = (0..triangles.len())
                .filter(|&f| original[f] > 0)
                .map(|f| {
                    let reason = why.get(&(f as u32)).copied().unwrap_or(Lowering::Surface);
                    (f as u32, original[f], 0, reason)
                })
                .collect();
            return s;
        }
    }
}

/// The input's own surface as the core's, every face without layers.
fn bare(triangles: &[[u32; 3]], wall: &[bool], layers: &Layers) -> CoreSurface {
    let origin = (0..triangles.len())
        .map(|f| {
            if wall.get(f).copied().unwrap_or(false) {
                CoreFace::Top {
                    face: f as u32,
                    layer: 0,
                }
            } else {
                CoreFace::Lifted { face: f as u32 }
            }
        })
        .collect();
    CoreSurface {
        points: layers.points.clone(),
        triangles: triangles.to_vec(),
        origin,
        built: vec![0; triangles.len()],
        levels: vec![0; layers.column_vertices.len()],
        ..CoreSurface::default()
    }
}

/// The most two neighbouring columns' levels may differ by.
pub const LEVEL_STEP: u32 = 1;

/// `levels` lowered until neighbouring columns (along the wall faces'
/// edges) differ by at most [`LEVEL_STEP`] layers, so that a ramp drops
/// one layer per face and no face holds a stack of collapsed cells: the
/// cells over one rising column share their two other corners, so their
/// centres nearly meet and the faces between them are skewed without
/// bound (measured Nov 29, 2026, on 40 models: 3,154 faces between such
/// tets over a skewness of 2; with the step, none).
fn smoothed_levels(
    triangles: &[[u32; 3]],
    wall: &[bool],
    layers: &Layers,
    mut levels: Vec<u32>,
) -> Vec<u32> {
    let step = LEVEL_STEP;
    let col = |v: u32| layers.column_vertices.binary_search(&v).ok();
    let mut edges: Vec<(usize, usize)> = Vec::new();
    for (f, t) in triangles.iter().enumerate() {
        if !wall.get(f).copied().unwrap_or(false) {
            continue;
        }
        for i in 0..3 {
            if let (Some(a), Some(b)) = (col(t[i]), col(t[(i + 1) % 3])) {
                edges.push((a.min(b), a.max(b)));
            }
        }
    }
    edges.sort_unstable();
    edges.dedup();
    loop {
        let mut changed = false;
        for &(a, b) in &edges {
            for (x, y) in [(a, b), (b, a)] {
                let cap = levels[y].saturating_add(step);
                if levels[x] > cap {
                    levels[x] = cap;
                    changed = true;
                }
            }
        }
        if !changed {
            return levels;
        }
    }
}

/// Requests to give face `.0` at most `.1` layers, for `.2`.
type Demands = Vec<(usize, u32, Lowering)>;

/// Whether every corner of a cell is positive by exact orientation (as
/// `mesher_core::mesh::Cell::is_valid`).
fn wedge_valid(p: &[Point3], w: [u32; 6]) -> bool {
    let at = |i: usize| p[w[i] as usize];
    (0..3).all(|i| {
        let (j, k) = ((i + 1) % 3, (i + 2) % 3);
        orient3d(at(i), at(j), at(k), at(i + 3)) == Sign::Positive
            && orient3d(at(i + 3), at(k + 3), at(j + 3), at(i)) == Sign::Positive
    })
}

fn pyramid_valid(p: &[Point3], y: [u32; 5]) -> bool {
    let at = |i: usize| p[y[i] as usize];
    (0..4).all(|i| orient3d(at(i), at((i + 1) % 4), at((i + 3) % 4), at(4)) == Sign::Positive)
}

fn tet_valid(p: &[Point3], t: [u32; 4]) -> bool {
    let at = |i: usize| p[t[i] as usize];
    orient3d(at(0), at(1), at(2), at(3)) == Sign::Positive
}

/// The core's surface with each face given `built` layers, or the faces to
/// lower first.
fn assemble(
    points: &[Point3],
    triangles: &[[u32; 3]],
    wall: &[bool],
    layers: &Layers,
    built: &[u32],
    faces_at: &[Vec<usize>],
) -> Result<CoreSurface, Demands> {
    let is_wall = |t: usize| wall.get(t).copied().unwrap_or(false);
    let all = &layers.points;
    // Each column's level: the fewest layers of the wall faces around it.
    let levels: Vec<u32> = layers
        .column_vertices
        .iter()
        .map(|&v| {
            faces_at[v as usize]
                .iter()
                .filter(|&&f| is_wall(f))
                .map(|&f| built[f])
                .min()
                .unwrap_or(0)
        })
        .collect();
    let levels = smoothed_levels(triangles, wall, layers, levels);
    let lev = |v: u32| level(layers, &levels, v);
    let top = |v: u32| layers.point(v, lev(v)).unwrap_or(v);
    let mut demands: Demands = Vec::new();

    // The surface: every triangle, its vertices at their levels.
    let mut out_tris = Vec::with_capacity(triangles.len());
    let mut origin = Vec::with_capacity(triangles.len());
    for (f, t) in triangles.iter().enumerate() {
        let moved = t.map(top);
        if is_wall(f) {
            origin.push(CoreFace::Top {
                face: f as u32,
                layer: t.iter().map(|&v| lev(v)).max().unwrap_or(0),
            });
        } else {
            origin.push(CoreFace::Lifted { face: f as u32 });
            if moved != *t {
                // Turned as before, and not flat.
                let [a, b, c] = t.map(|v| points[v as usize]);
                let normal = cross(sub(b, a), sub(c, a));
                let [p, q, r] = moved.map(|v| all[v as usize]);
                if orient3d(p, q, r, add(p, normal)) != Sign::Positive {
                    for &v in t {
                        for &g in faces_at[v as usize].iter().filter(|&&g| is_wall(g)) {
                            demands.push((g, built[g].saturating_sub(1), Lowering::Lifted));
                        }
                    }
                }
            }
        }
        out_tris.push(moved);
    }
    if !demands.is_empty() {
        return Err(demands);
    }

    // The cells under each wall face, layer by layer.
    let mut s = CoreSurface {
        points: all.clone(),
        built: built.to_vec(),
        levels: levels.clone(),
        ..CoreSurface::default()
    };
    for (f, t) in triangles.iter().enumerate() {
        if !is_wall(f) {
            continue;
        }
        let ls = t.map(lev);
        let most = ls.iter().copied().max().unwrap_or(0);
        let at = |j: usize, layer: u32| layers.point(t[j], layer).unwrap_or(t[j]);
        for k in 1..=most {
            let up = |j: usize| ls[j] >= k;
            let rising: Vec<usize> = (0..3).filter(|&j| up(j)).collect();
            let ok = match rising.len() {
                3 => {
                    // Ours: the face is out of the volume, away from the top.
                    let w = [
                        at(0, k - 1),
                        at(2, k - 1),
                        at(1, k - 1),
                        at(0, k),
                        at(2, k),
                        at(1, k),
                    ];
                    s.wedges.push(w);
                    s.wedge_face.push(f as u32);
                    s.wedge_layer.push(k);
                    wedge_valid(all, w)
                }
                2 => {
                    // The two rising columns are x then y in the face's
                    // order, z the third: the base on their side faces z.
                    let z = (0..3).find(|&j| !up(j)).unwrap_or(0);
                    let (x, y) = ((z + 1) % 3, (z + 2) % 3);
                    let p = [at(x, k - 1), at(y, k - 1), at(y, k), at(x, k), at(z, ls[z])];
                    s.pyramids.push(p);
                    s.pyramid_face.push(f as u32);
                    s.pyramid_layer.push(k);
                    pyramid_valid(all, p)
                }
                1 => {
                    let x = rising[0];
                    let (y, z) = ((x + 1) % 3, (x + 2) % 3);
                    let q = [at(x, k - 1), at(z, ls[z]), at(y, ls[y]), at(x, k)];
                    s.tets.push(q);
                    s.tet_face.push(f as u32);
                    s.tet_layer.push(k);
                    tet_valid(all, q)
                }
                _ => true,
            };
            if !ok {
                demands.push((f, k - 1, Lowering::Cell));
            }
        }
    }
    if !demands.is_empty() {
        return Err(demands);
    }

    // No two triangles crossing.
    let blame = |t: usize, demands: &mut Demands| {
        let faces: BTreeSet<usize> = match origin[t] {
            CoreFace::Top { face, layer } if layer > 0 => [face as usize].into(),
            CoreFace::Lifted { face } => triangles[face as usize]
                .iter()
                .flat_map(|&v| faces_at[v as usize].iter().copied())
                .filter(|&g| is_wall(g))
                .collect(),
            CoreFace::Top { .. } => BTreeSet::new(),
        };
        for g in faces {
            demands.push((g, built[g].saturating_sub(1), Lowering::Surface));
        }
    };
    if let Ok(soup) = TriangleSoup::new(all, &out_tris) {
        let bvh = Bvh::new(soup);
        let at = |t: [u32; 3]| t.map(|v| all[v as usize]);
        for (i, j) in bvh.self_overlaps() {
            let (a, b) = (out_tris[i as usize], out_tris[j as usize]);
            if faces_intersect(a, at(a), b, at(b)) {
                blame(i as usize, &mut demands);
                blame(j as usize, &mut demands);
            }
        }
    }
    if !demands.is_empty() {
        return Err(demands);
    }
    s.triangles = out_tris;
    s.origin = origin;
    Ok(s)
}
