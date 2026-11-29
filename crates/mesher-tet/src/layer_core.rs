//! The core's surface (Milestone 23, stage 2): the closed surface the
//! boundary layers leave for the tet core to fill, and the cells that close
//! it.
//!
//! Given a closed surface oriented out of its volume, its wall faces and the
//! layers built on them ([`Layers`], from [`crate::layers::build_layers`]),
//! the core's surface is made of:
//!
//! - each wall face's *top*: its triangle at the layers it was given (the
//!   face itself when it was given none);
//! - each face without layers, *lifted*: each of its vertices that has a
//!   column replaced by the column's points between the levels of the two
//!   edges it has there (an edge shared with a wall face takes that face's
//!   layers, one shared with another face without layers the most layers of
//!   any wall face around the vertex), so that its edges meet the layers'
//!   side faces on the surface beside the walls; the polygon is cut into
//!   triangles in its plane;
//! - and where two wall faces beside each other were given different
//!   layers (a *stair-step*), each side face of the higher one's prisms
//!   above the lower one's top is closed by a *pyramid* on it, its apex off
//!   the face into the core, so that the core's tets meet triangles: the
//!   pyramids' sides are on the core's surface.
//!
//! The surface is then checked: every edge in two triangles of opposite
//! direction, every vertex's triangles one fan, no two triangles crossing
//! (exact tests), every lifted piece turned as its face, every pyramid
//! valid ([`crate::layers`]' corners, by exact orientation). Where a check
//! fails, faces are given fewer layers ([`Lowering`]) and the surface is
//! made again; at worst every face is given none and the surface is the
//! input's, which is closed. Around a column, the wall faces given fewer
//! layers than some level must be one run (else the column's segment at
//! that level would be an edge of four triangles): where they are not, the
//! faces around it are given the fewest of them.
//!
//! The triangles are oriented out of the core (as the input's are out of
//! its volume): a top as its wall face, a lifted piece as its face, a
//! pyramid's side reversed. Cells are in Exodus order
//! (`mesher_core::mesh`): a wedge's bottom facing its top, a pyramid's base
//! facing its apex. Deterministic.

use std::collections::{BTreeMap, BTreeSet};

use mesher_geom::bvh::Bvh;
use mesher_geom::intersect::faces_intersect;
use mesher_geom::polygon::{TriangulationMethod, triangulate_polygon};
use mesher_geom::predicates::orient3d;
use mesher_geom::vec3::{add, cross, norm, scale, sub};
use mesher_geom::{Point3, Sign, TriangleSoup};

use crate::layers::Layers;

/// Where a triangle of the core's surface comes from.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum CoreFace {
    /// Wall face `face`'s top at `layer` (0: the face itself, given no
    /// layers).
    Top { face: u32, layer: u32 },
    /// A piece of face `face`, without layers, its vertices lifted up the
    /// columns beside it (the face itself where it has none).
    Lifted { face: u32 },
    /// A side of pyramid `pyramid`.
    Pyramid { pyramid: u32 },
}

/// Why faces were given fewer layers so that the core's surface closes.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Lowering {
    /// Around a column, the faces given fewer layers than some level were
    /// not one run: the faces around it get the fewest of them.
    Steps,
    /// No apex made a valid pyramid on a stair-step's face: the higher
    /// face gets the lower one's layers.
    Pyramid,
    /// A face without layers turned over (or flattened) where its vertices
    /// were lifted: the wall faces around them get none.
    Lifted,
    /// The core's surface was not closed, or crossed itself: the wall faces
    /// whose tops, pyramids or lifted neighbours were concerned get one
    /// layer fewer.
    Surface,
}

impl Lowering {
    /// The name in records.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Lowering::Steps => "steps",
            Lowering::Pyramid => "pyramid",
            Lowering::Lifted => "lifted_face",
            Lowering::Surface => "core_surface",
        }
    }
}

/// The core's surface and the cells between it and the walls.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct CoreSurface {
    /// The layers' points, then the pyramids' apexes.
    pub points: Vec<Point3>,
    /// Oriented out of the core.
    pub triangles: Vec<[u32; 3]>,
    pub origin: Vec<CoreFace>,
    /// Exodus order: bottom facing top. Each one's wall face and layer.
    pub wedges: Vec<[u32; 6]>,
    pub wedge_face: Vec<u32>,
    pub wedge_layer: Vec<u32>,
    /// Exodus order: base facing apex. Each one's base is a side of the
    /// prism of wall face `pyramid_face` at layer `pyramid_layer`.
    pub pyramids: Vec<[u32; 5]>,
    pub pyramid_face: Vec<u32>,
    pub pyramid_layer: Vec<u32>,
    /// Per input face, the layers it keeps (0 for faces without layers).
    pub built: Vec<u32>,
    /// The faces given fewer layers here: the face, the layers it had, the
    /// layers it keeps, and why (the first reason it was lowered).
    pub lowered: Vec<(u32, u32, u32, Lowering)>,
}

/// The surface's adjacency: each directed edge's face, and each vertex's
/// faces in order around it.
struct Adjacency {
    /// Directed edge (a, b) of face f, with the corner of `a` in it.
    directed: BTreeMap<(u32, u32), usize>,
    /// Per vertex, its faces in order around it (each the face holding the
    /// edge out of the vertex that the one before holds into it).
    around: Vec<Vec<usize>>,
}

fn adjacency(n: usize, triangles: &[[u32; 3]]) -> Adjacency {
    let mut directed = BTreeMap::new();
    let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); n];
    for (f, t) in triangles.iter().enumerate() {
        for k in 0..3 {
            directed.insert((t[k], t[(k + 1) % 3]), f);
            if let Some(list) = faces_of.get_mut(t[k] as usize) {
                list.push(f);
            }
        }
    }
    let mut around = vec![Vec::new(); n];
    for (v, faces) in faces_of.iter().enumerate() {
        let Some(&start) = faces.first() else {
            continue;
        };
        let v = v as u32;
        let mut order = vec![start];
        let mut f = start;
        // The next face around `v`: the one holding the edge (v, w) where
        // `f` holds (w, v).
        while order.len() <= faces.len() {
            let t = triangles[f];
            let Some(k) = t.iter().position(|&x| x == v) else {
                break;
            };
            let w = t[(k + 2) % 3];
            let Some(&g) = directed.get(&(v, w)) else {
                break;
            };
            if g == start {
                break;
            }
            order.push(g);
            f = g;
        }
        around[v as usize] = order;
    }
    Adjacency { directed, around }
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
    let adj = adjacency(points.len(), triangles);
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
    let mut why: BTreeMap<u32, Lowering> = BTreeMap::new();
    // Per step face (its quad), the first apex height to try.
    let mut shrink: BTreeMap<[u32; 4], usize> = BTreeMap::new();
    loop {
        let (demands, shrinks) =
            match assemble(points, triangles, wall, layers, &built, &adj, &shrink) {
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
                Err(problems) => problems,
            };
        // A pyramid that crosses the surface is tried lower first.
        if !shrinks.is_empty() {
            for (quad, next) in shrinks {
                shrink.insert(quad, next);
            }
            continue;
        }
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
            if built.iter().all(|&b| b == 0) {
                return bare(triangles, wall, layers, &original, &why);
            }
            for (f, b) in built.iter_mut().enumerate() {
                if *b > 0 {
                    why.entry(f as u32).or_insert(Lowering::Surface);
                    *b = 0;
                }
            }
        }
    }
}

/// The input's own surface as the core's, every face without layers.
fn bare(
    triangles: &[[u32; 3]],
    wall: &[bool],
    layers: &Layers,
    original: &[u32],
    why: &BTreeMap<u32, Lowering>,
) -> CoreSurface {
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
        lowered: (0..triangles.len())
            .filter(|&f| original[f] > 0)
            .map(|f| {
                let reason = why.get(&(f as u32)).copied().unwrap_or(Lowering::Surface);
                (f as u32, original[f], 0, reason)
            })
            .collect(),
        ..CoreSurface::default()
    }
}

/// Requests to give face `.0` at most `.1` layers, for `.2`.
type Demands = Vec<(usize, u32, Lowering)>;

/// Requests to try the pyramid on a step face (its quad) with the apex
/// height of [`APEX`] at `.1`.
type Shrinks = Vec<([u32; 4], usize)>;

/// The apex heights a pyramid tries, as shares of its base's sides: a
/// pyramid whose sides cross the surface is tried with the next.
const APEX: [f64; 4] = [0.25, 0.1, 0.04, 0.5];

/// The core's surface with each face given `built` layers, or the faces to
/// lower first, and the pyramids to try with a lower apex (each step face's
/// quad, and the next apex height to try); a pyramid starts from the apex
/// height `shrink` gives its quad.
fn assemble(
    points: &[Point3],
    triangles: &[[u32; 3]],
    wall: &[bool],
    layers: &Layers,
    built: &[u32],
    adj: &Adjacency,
    shrink: &BTreeMap<[u32; 4], usize>,
) -> Result<CoreSurface, (Demands, Shrinks)> {
    let is_wall = |t: usize| wall.get(t).copied().unwrap_or(false);
    let mut demands: Demands = Vec::new();
    // Each column vertex's most layers around it.
    let top_level = |v: u32| -> u32 {
        adj.around
            .get(v as usize)
            .map(|fs| {
                fs.iter()
                    .filter(|&&f| is_wall(f))
                    .map(|&f| built[f])
                    .max()
                    .unwrap_or(0)
            })
            .unwrap_or(0)
    };

    // 1. The steps around each column: below each level, the wall faces
    // given fewer layers one run among the wall faces around it (a run of
    // faces without layers between two wall faces is lifted to the higher
    // of the two, so at each level it is a step between them).
    let mut arc_level: BTreeMap<(u32, usize), u32> = BTreeMap::new();
    for &v in &layers.column_vertices {
        let around = &adj.around[v as usize];
        let walls: Vec<usize> = around.iter().copied().filter(|&f| is_wall(f)).collect();
        let top = top_level(v);
        let fewest = walls.iter().map(|&f| built[f]).min().unwrap_or(0);
        for k in (fewest + 1)..=top {
            let short: Vec<bool> = walls.iter().map(|&f| built[f] < k).collect();
            let runs = (0..short.len())
                .filter(|&i| short[i] && !short[(i + short.len() - 1) % short.len()])
                .count();
            if runs > 1 {
                for &f in &walls {
                    demands.push((f, fewest, Lowering::Steps));
                }
                break;
            }
        }
        // Each run of faces without layers: lifted to the higher of the
        // wall faces on either side of it.
        let m = around.len();
        for (i, &n) in around.iter().enumerate() {
            if is_wall(n) {
                continue;
            }
            let before = (1..m)
                .map(|d| around[(i + m - d) % m])
                .find(|&f| is_wall(f));
            let after = (1..m).map(|d| around[(i + d) % m]).find(|&f| is_wall(f));
            let level = before
                .map_or(0, |f| built[f])
                .max(after.map_or(0, |f| built[f]));
            arc_level.insert((v, n), level);
        }
    }
    if !demands.is_empty() {
        return Err((demands, Vec::new()));
    }

    let mut all = layers.points.clone();
    let mut out_tris: Vec<[u32; 3]> = Vec::new();
    let mut origin: Vec<CoreFace> = Vec::new();
    let missing = |f: usize| vec![(f, 0, Lowering::Surface)];

    // 2. The tops.
    for (f, t) in triangles.iter().enumerate() {
        if !is_wall(f) {
            continue;
        }
        let k = built[f];
        let top: Option<Vec<u32>> = t.iter().map(|&v| layers.point(v, k)).collect();
        let Some(top) = top else {
            return Err((missing(f), Vec::new()));
        };
        out_tris.push([top[0], top[1], top[2]]);
        origin.push(CoreFace::Top {
            face: f as u32,
            layer: k,
        });
    }

    // 3. The faces without layers, lifted.
    // The level at vertex `v` of face `n`'s edge to `w`.
    let level = |n: usize, v: u32, w: u32| -> u32 {
        if layers.layers_at(v) == 0 {
            return 0;
        }
        let across = [(w, v), (v, w)]
            .iter()
            .filter_map(|e| adj.directed.get(e).copied())
            .find(|&o| o != n);
        match across {
            Some(o) if is_wall(o) => built[o],
            _ => arc_level.get(&(v, n)).copied().unwrap_or(0),
        }
    };
    for (n, t) in triangles.iter().enumerate() {
        if is_wall(n) {
            continue;
        }
        let mut polygon: Vec<u32> = Vec::new();
        let mut lifted: Vec<u32> = Vec::new();
        for j in 0..3 {
            let (prev, v, next) = (t[(j + 2) % 3], t[j], t[(j + 1) % 3]);
            let (from, to) = (level(n, v, prev), level(n, v, next));
            let chain: Vec<u32> = if from <= to {
                (from..=to).collect()
            } else {
                (to..=from).rev().collect()
            };
            if from > 0 || to > 0 {
                lifted.push(v);
            }
            for k in chain {
                match layers.point(v, k) {
                    Some(p) => polygon.push(p),
                    None => return Err((missing(n), Vec::new())),
                }
            }
        }
        if polygon.len() == 3 && lifted.is_empty() {
            out_tris.push(*t);
            origin.push(CoreFace::Lifted { face: n as u32 });
            continue;
        }
        let at = |v: u32| all[v as usize];
        let [a, b, c] = t.map(|v| points[v as usize]);
        let normal = cross(sub(b, a), sub(c, a));
        let positions: Vec<Point3> = polygon.iter().map(|&v| at(v)).collect();
        let cut = triangulate_polygon(&positions);
        let turned = |piece: [u32; 3]| {
            let [p, q, r] = piece.map(at);
            orient3d(p, q, r, add(p, normal)) == Sign::Positive
        };
        let pieces: Vec<[u32; 3]> = cut
            .triangles
            .iter()
            .map(|&[i, j, k]| [polygon[i], polygon[j], polygon[k]])
            .collect();
        if cut.method != TriangulationMethod::EarClip || !pieces.iter().copied().all(turned) {
            for &v in &lifted {
                for &f in adj.around[v as usize].iter().filter(|&&f| is_wall(f)) {
                    demands.push((f, 0, Lowering::Lifted));
                }
            }
            continue;
        }
        for piece in pieces {
            out_tris.push(piece);
            origin.push(CoreFace::Lifted { face: n as u32 });
        }
    }
    if !demands.is_empty() {
        return Err((demands, Vec::new()));
    }

    // 4. The stair-steps, closed by pyramids.
    let mut pyramids: Vec<[u32; 5]> = Vec::new();
    let mut pyramid_quad: Vec<([u32; 4], usize)> = Vec::new();
    let mut pyramid_face = Vec::new();
    let mut pyramid_layer = Vec::new();
    for (&(u, v), &f) in &adj.directed {
        let Some(&g) = adj.directed.get(&(v, u)) else {
            continue;
        };
        if !is_wall(f) || !is_wall(g) || built[f] <= built[g] {
            continue;
        }
        // The higher face `f` holds (u, v): its prisms' side on that edge,
        // out of them, is (v, u, u', v') at each layer.
        for k in built[g] + 1..=built[f] {
            let ids = [
                layers.point(v, k - 1),
                layers.point(u, k - 1),
                layers.point(u, k),
                layers.point(v, k),
            ];
            let [Some(q0), Some(q1), Some(q2), Some(q3)] = ids else {
                return Err((missing(f), Vec::new()));
            };
            let quad = [q0, q1, q2, q3];
            let start = shrink.get(&quad).copied().unwrap_or(0);
            let Some((apex, used)) = pyramid_apex(&all, quad, start) else {
                demands.push((f, built[g], Lowering::Pyramid));
                break;
            };
            pyramid_quad.push((quad, used));
            let a = all.len() as u32;
            all.push(apex);
            let p = pyramids.len() as u32;
            pyramids.push([q0, q1, q2, q3, a]);
            pyramid_face.push(f as u32);
            pyramid_layer.push(k);
            for i in 0..4 {
                // The pyramid's side (q_i, q_i+1, apex) is out of it; the
                // core's surface faces into it.
                out_tris.push([quad[(i + 1) % 4], quad[i], a]);
                origin.push(CoreFace::Pyramid { pyramid: p });
            }
        }
    }
    if !demands.is_empty() {
        return Err((demands, Vec::new()));
    }

    // 5. Closed, one fan at each vertex, and crossing nothing.
    let mut shrinks: Shrinks = Vec::new();
    let blame = |t: usize, demands: &mut Demands, shrinks: &mut Shrinks| match origin[t] {
        CoreFace::Top { face, layer } if layer > 0 => {
            demands.push((face as usize, layer - 1, Lowering::Surface));
        }
        CoreFace::Pyramid { pyramid } => {
            let (quad, used) = pyramid_quad[pyramid as usize];
            if used + 1 < APEX.len() {
                shrinks.push((quad, used + 1));
            } else {
                let f = pyramid_face[pyramid as usize] as usize;
                demands.push((f, built[f].saturating_sub(1), Lowering::Surface));
            }
        }
        CoreFace::Lifted { face } => {
            for &v in &triangles[face as usize] {
                for &f in adj.around[v as usize].iter().filter(|&&f| is_wall(f)) {
                    demands.push((f, built[f].saturating_sub(1), Lowering::Surface));
                }
            }
        }
        CoreFace::Top { .. } => {}
    };
    if let Some(bad) = open_triangles(all.len(), &out_tris) {
        for t in bad {
            blame(t, &mut demands, &mut shrinks);
        }
        return Err((demands, shrinks));
    }
    if let Ok(soup) = TriangleSoup::new(&all, &out_tris) {
        let bvh = Bvh::new(soup);
        let at = |t: [u32; 3]| t.map(|v| all[v as usize]);
        for (i, j) in bvh.self_overlaps() {
            let (a, b) = (out_tris[i as usize], out_tris[j as usize]);
            if faces_intersect(a, at(a), b, at(b)) {
                // A pyramid concerned is tried lower before any face is
                // lowered.
                let pyramids = [i as usize, j as usize]
                    .into_iter()
                    .filter(|&t| matches!(origin[t], CoreFace::Pyramid { .. }))
                    .collect::<Vec<_>>();
                if pyramids.is_empty() {
                    blame(i as usize, &mut demands, &mut shrinks);
                    blame(j as usize, &mut demands, &mut shrinks);
                } else {
                    for t in pyramids {
                        blame(t, &mut demands, &mut shrinks);
                    }
                }
            }
        }
    }
    if !demands.is_empty() || !shrinks.is_empty() {
        shrinks.sort_unstable();
        shrinks.dedup();
        return Err((demands, shrinks));
    }

    // The cells: the prisms kept, in Exodus order.
    let mut wedges = Vec::new();
    let mut wedge_face = Vec::new();
    let mut wedge_layer = Vec::new();
    for ((q, &f), &k) in layers
        .prisms
        .iter()
        .zip(&layers.prism_face)
        .zip(&layers.prism_layer)
    {
        if k <= built.get(f as usize).copied().unwrap_or(0) {
            // Ours: the bottom out of the volume, away from the top.
            wedges.push([q[0], q[2], q[1], q[3], q[5], q[4]]);
            wedge_face.push(f);
            wedge_layer.push(k);
        }
    }
    Ok(CoreSurface {
        points: all,
        triangles: out_tris,
        origin,
        wedges,
        wedge_face,
        wedge_layer,
        pyramids,
        pyramid_face,
        pyramid_layer,
        built: built.to_vec(),
        lowered: Vec::new(),
    })
}

/// An apex over `quad` (outward by the right-hand rule) that makes a
/// valid pyramid: off its centre along its normal by a share of its
/// sides' mean length, the first of [`APEX`] from `start` on that does,
/// with the share's place; `None` when none does.
fn pyramid_apex(points: &[Point3], quad: [u32; 4], start: usize) -> Option<(Point3, usize)> {
    let q = quad.map(|v| points[v as usize]);
    let centre = scale(add(add(q[0], q[1]), add(q[2], q[3])), 0.25);
    let mut normal = [0.0; 3];
    for i in 0..4 {
        normal = add(normal, cross(q[i], q[(i + 1) % 4]));
    }
    let length = norm(normal);
    if !(length > 0.0 && length.is_finite()) {
        return None;
    }
    let n = scale(normal, 1.0 / length);
    let sides = (norm(sub(q[3], q[0])) + norm(sub(q[2], q[1]))) / 2.0;
    for (i, &factor) in APEX.iter().enumerate().skip(start) {
        let apex = add(centre, scale(n, factor * sides));
        let positive =
            (0..4).all(|i| orient3d(q[i], q[(i + 1) % 4], q[(i + 3) % 4], apex) == Sign::Positive);
        if positive {
            return Some((apex, i));
        }
    }
    None
}

/// The triangles at an edge that is not in exactly two triangles of
/// opposite direction, or at a vertex whose triangles are not one fan;
/// `None` when there are none.
fn open_triangles(n: usize, triangles: &[[u32; 3]]) -> Option<Vec<usize>> {
    let mut directed: BTreeMap<(u32, u32), Vec<usize>> = BTreeMap::new();
    for (t, tri) in triangles.iter().enumerate() {
        for k in 0..3 {
            directed
                .entry((tri[k], tri[(k + 1) % 3]))
                .or_default()
                .push(t);
        }
    }
    let mut bad: BTreeSet<usize> = BTreeSet::new();
    for (&(a, b), ts) in &directed {
        let twins = directed.get(&(b, a)).map_or(0, Vec::len);
        if ts.len() != 1 || twins != 1 {
            bad.extend(ts.iter().copied());
        }
    }
    if bad.is_empty() {
        // Each vertex's triangles one fan.
        let mut faces_of: Vec<Vec<usize>> = vec![Vec::new(); n];
        for (t, tri) in triangles.iter().enumerate() {
            for &v in tri {
                if let Some(list) = faces_of.get_mut(v as usize) {
                    list.push(t);
                }
            }
        }
        for (v, faces) in faces_of.iter().enumerate() {
            let Some(&start) = faces.first() else {
                continue;
            };
            let v = v as u32;
            let (mut f, mut seen) = (start, 1);
            loop {
                let tri = triangles[f];
                let Some(k) = tri.iter().position(|&x| x == v) else {
                    break;
                };
                let w = tri[(k + 2) % 3];
                let Some(&g) = directed.get(&(v, w)).and_then(|ts| ts.first()) else {
                    break;
                };
                if g == start {
                    break;
                }
                f = g;
                seen += 1;
                if seen > faces.len() {
                    break;
                }
            }
            if seen != faces.len() {
                bad.extend(faces.iter().copied());
            }
        }
    }
    (!bad.is_empty()).then(|| bad.into_iter().collect())
}
