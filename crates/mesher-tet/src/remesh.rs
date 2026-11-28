//! Isotropic surface remeshing to a size field (after Botsch and Kobbelt,
//! 2004): repeated passes of splitting long edges, collapsing short ones,
//! Delaunay edge flips (instead of their valence flips; see `try_flip`), and
//! tangential smoothing, with every
//! vertex projected back onto the input surface.
//!
//! Features are kept: edges where the surface turns by more than the feature
//! angle, or where the group (OBJ group, hence side set) changes, are
//! feature lines. Vertices on them only move along them (projected onto the
//! input's feature segments), and corners (feature vertices that are not on
//! a single smooth line) never move. Smooth vertices are projected onto the
//! nearest input triangle facing their way.
//!
//! The result is a closed, consistently oriented, manifold surface whose
//! triangles each record the input triangle they lie on (for groups). It is
//! an approximation of the input: the caller measures its deviation.

use std::collections::{HashMap, HashSet, VecDeque};

use mesher_geom::bvh::{Bvh, closest_point_on_segment, closest_point_on_triangle};
use mesher_geom::vec3::{add, cross, distance_squared, dot, norm, scale, sub};
use mesher_geom::{Point3, TriangleSoup, faces_intersect};

/// How the remesher works.
#[derive(Debug, Clone, PartialEq)]
pub struct RemeshParams {
    /// Edges turning by more than this are features, degrees.
    pub feature_degrees: f64,
    /// Passes of split, collapse, flip and smooth.
    pub iterations: usize,
    /// Refuse to grow beyond this many triangles.
    pub max_triangles: usize,
    /// A feature edge between two corners shorter than this fraction of the
    /// target size is a feature too small to mesh: one corner merges into
    /// the other (moving the surface by at most the edge's length).
    pub small_feature: f64,
    /// Collapse an edge shorter than `small_feature` of the size whatever
    /// the lengths of the edges it leaves: they grow by less than that. Off,
    /// every collapse keeps the edges within 4/3 of the size, and narrow
    /// strips beside long feature edges, whose edges are already near it,
    /// never merge and leave needles along them.
    pub free_small_collapses: bool,
    /// Merge narrow strips whose two sides' vertices do not line up: a
    /// feature vertex closer than `small_feature` of the size to a feature
    /// edge of another line is snapped onto it (the edge split at its foot,
    /// then the vertex collapsed into the new vertex), and a corner merges
    /// into another corner closer than that along any edge, not only a
    /// feature edge. A collapse merging two lines may not make a triangle's
    /// smallest angle worse once it is under 1° (the merged lines can
    /// otherwise leave a flat triangle on them).
    pub snap_strips: bool,
    /// Refuse any operation that would make the surface cross itself: each
    /// triangle it would make is tested exactly against the live triangles
    /// near it. The input must not cross itself; then neither does the
    /// output. A split that would cross falls back to the edge's midpoint.
    /// Off by default: the checks also refuse crossings later passes would
    /// undo, and the pipeline turns them on only for a surface that failed.
    pub check_crossings: bool,
    /// Edges (input vertex pairs, either order) that are features whatever
    /// the angle: the user's overrides. Pairs that are not edges are ignored.
    pub forced_features: Vec<(u32, u32)>,
    /// Edges that are not features although they turn by more than
    /// `feature_degrees` (a group boundary stays a feature).
    pub forced_smooth: Vec<(u32, u32)>,
}

impl Default for RemeshParams {
    fn default() -> RemeshParams {
        RemeshParams {
            feature_degrees: 40.0,
            iterations: 6,
            max_triangles: 2_000_000,
            small_feature: 0.1,
            free_small_collapses: true,
            snap_strips: true,
            check_crossings: false,
            forced_features: Vec::new(),
            forced_smooth: Vec::new(),
        }
    }
}

/// Why an edge is a feature.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum FeatureCause {
    /// Its faces' normals differ by more than the feature angle (or one is
    /// zero).
    Angle,
    /// Its faces are in different groups.
    Group,
    /// The user made it a feature (`RemeshParams::forced_features`).
    Forced,
}

/// The feature lines of a surface, as the remesher keeps them.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Features {
    /// Feature edges (input vertex pairs, smaller first), in a fixed order.
    pub segments: Vec<(u32, u32)>,
    /// Why each segment is a feature.
    pub causes: Vec<FeatureCause>,
    /// Feature vertices that are not on one smooth line through them: the
    /// remesher never moves them.
    pub corners: Vec<u32>,
    /// Edges `forced_smooth` turned from features into smooth edges.
    pub smoothed: usize,
}

/// The feature edges of a surface: where its faces turn by more than
/// `feature_degrees`, where their groups differ (`groups` per triangle,
/// missing ones group 0), and the forced ones, less the forced smooth ones.
/// Only edges with exactly one triangle each way count (a boundary or
/// non-manifold edge is no feature).
#[must_use]
pub fn features(
    points: &[Point3],
    triangles: &[[u32; 3]],
    groups: &[u32],
    params: &RemeshParams,
) -> Features {
    let group = |t: usize| groups.get(t).copied().unwrap_or(0);
    let normals: Vec<Point3> = triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| points[v as usize]);
            unit(normal(a, b, c))
        })
        .collect();
    let mut directed: HashMap<(u32, u32), Option<u32>> = HashMap::new();
    for (t, tri) in triangles.iter().enumerate() {
        for k in 0..3 {
            directed
                .entry((tri[k], tri[(k + 1) % 3]))
                .and_modify(|e| *e = None)
                .or_insert(Some(t as u32));
        }
    }
    let smooth: HashSet<(u32, u32)> = params
        .forced_smooth
        .iter()
        .map(|&(u, v)| key(u, v))
        .collect();
    let forced: HashSet<(u32, u32)> = params
        .forced_features
        .iter()
        .map(|&(u, v)| key(u, v))
        .collect();
    let cos_feature = libm::cos(params.feature_degrees.to_radians());
    let mut f = Features::default();
    let mut sorted: Vec<(&(u32, u32), &Option<u32>)> = directed.iter().collect();
    sorted.sort_unstable();
    for (&(u, v), &t) in sorted {
        if u >= v {
            continue;
        }
        let (Some(t), Some(&Some(s))) = (t, directed.get(&(v, u))) else {
            continue;
        };
        let sharp = dot(normals[t as usize], normals[s as usize]) < cos_feature
            || normals[t as usize] == [0.0; 3]
            || normals[s as usize] == [0.0; 3];
        let cause = if group(t as usize) != group(s as usize) {
            Some(FeatureCause::Group)
        } else if sharp && smooth.contains(&(u, v)) {
            f.smoothed += 1;
            None
        } else if sharp {
            Some(FeatureCause::Angle)
        } else if forced.contains(&(u, v)) {
            Some(FeatureCause::Forced)
        } else {
            None
        };
        if let Some(cause) = cause {
            f.segments.push((u, v));
            f.causes.push(cause);
        }
    }
    let vertex_segments = vertex_segments(points.len(), &f.segments);
    f.corners = (0..points.len())
        .filter(|&v| {
            !vertex_segments[v].is_empty()
                && !on_one_line(points, &f.segments, &vertex_segments, v, cos_feature)
        })
        .map(|v| v as u32)
        .collect();
    f
}

/// The segments at each vertex.
fn vertex_segments(n: usize, segments: &[(u32, u32)]) -> Vec<Vec<u32>> {
    let mut at = vec![Vec::new(); n];
    for (s, &(u, v)) in segments.iter().enumerate() {
        at[u as usize].push(s as u32);
        at[v as usize].push(s as u32);
    }
    at
}

/// Whether vertex `v` is on one feature line through it: two segments, not
/// turning by more than the feature angle.
fn on_one_line(
    points: &[Point3],
    segments: &[(u32, u32)],
    vertex_segments: &[Vec<u32>],
    v: usize,
    cos_feature: f64,
) -> bool {
    let segs = &vertex_segments[v];
    if segs.len() != 2 {
        return false;
    }
    let other = |s: u32| {
        let (a, b) = segments[s as usize];
        if a as usize == v { b } else { a }
    };
    let p = points[v];
    let d0 = unit(sub(points[other(segs[0]) as usize], p));
    let d1 = unit(sub(points[other(segs[1]) as usize], p));
    dot(d0, d1) < -cos_feature
}

/// A remeshed surface.
#[derive(Debug, Clone, PartialEq)]
pub struct Remeshed {
    pub points: Vec<Point3>,
    pub triangles: Vec<[u32; 3]>,
    /// The input triangle each triangle lies on (for its group).
    pub origin: Vec<u32>,
    /// Features too small to mesh that were merged away
    /// (`RemeshParams::small_feature`): corners merged into corners, feature
    /// vertices merged across a strip into another line, and feature lines
    /// moved onto the apex of a cap on them (`flip_caps`).
    pub merged_small_features: usize,
}

/// Why a surface could not be remeshed.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum RemeshError {
    /// The input is not a closed, consistently oriented manifold surface.
    Surface(String),
    /// The result would exceed `max_triangles`.
    TooLarge { triangles: usize, limit: usize },
    /// The passes broke the surface (a bug; reported, not hidden).
    Broken(String),
}

impl std::fmt::Display for RemeshError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            RemeshError::Surface(e) => write!(f, "surface cannot be remeshed: {e}"),
            RemeshError::TooLarge { triangles, limit } => {
                write!(
                    f,
                    "remeshing would make {triangles} triangles (limit {limit})"
                )
            }
            RemeshError::Broken(e) => write!(f, "remeshing broke the surface: {e}"),
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Smooth,
    Feature,
    Corner,
}

fn key(u: u32, v: u32) -> (u32, u32) {
    (u.min(v), u.max(v))
}

fn normal(a: Point3, b: Point3, c: Point3) -> Point3 {
    cross(sub(b, a), sub(c, a))
}

fn unit(v: Point3) -> Point3 {
    let l = norm(v);
    if l > 0.0 { scale(v, 1.0 / l) } else { [0.0; 3] }
}

/// The input surface, for projection.
struct Input<'a> {
    points: &'a [Point3],
    triangles: &'a [[u32; 3]],
    normals: Vec<Point3>,
    bvh: Bvh<'a>,
    /// Triangles around each input vertex.
    vertex_tris: Vec<Vec<u32>>,
    /// Feature segments (input vertex pairs) and those at each input vertex.
    segments: Vec<(u32, u32)>,
    vertex_segments: Vec<Vec<u32>>,
    /// Whether an input vertex is on one smooth feature line (two segments,
    /// not turning sharply), so a feature vertex may slide past it.
    line: Vec<bool>,
}

impl Input<'_> {
    /// The closest point on the input surface facing along `n`, starting
    /// from triangle `home`: the global nearest point if it faces the same
    /// way, else the nearest among the triangles around `home`.
    fn project(&self, p: Point3, n: Point3, home: u32) -> (Point3, u32) {
        if let Some(near) = self.bvh.nearest(p) {
            if dot(self.normals[near.triangle as usize], n) > 0.0 {
                return (near.point, near.triangle);
            }
        }
        let mut best = (closest(self, p, home), home);
        for &v in &self.triangles[home as usize] {
            for &t in &self.vertex_tris[v as usize] {
                if dot(self.normals[t as usize], n) <= 0.0 {
                    continue;
                }
                let q = closest(self, p, t);
                if distance_squared(p, q) < distance_squared(p, best.0) {
                    best = (q, t);
                }
            }
        }
        best
    }

    /// The closest point on the feature lines of segments `starts` (at
    /// least one), searching outward along them but never past a corner: a
    /// vertex stays on its own line, never jumping to a nearby one (the
    /// other side of a thin slot).
    fn project_feature(&self, p: Point3, starts: &[u32]) -> (Point3, u32) {
        let seg = |s: u32| {
            let (a, b) = self.segments[s as usize];
            closest_point_on_segment(p, self.points[a as usize], self.points[b as usize])
        };
        let home = starts.first().copied().unwrap_or(0);
        let mut best = (seg(home), home);
        let mut seen: HashSet<u32> = HashSet::new();
        let mut queue: VecDeque<u32> = VecDeque::new();
        for &s in starts {
            if seen.insert(s) {
                let q = seg(s);
                if distance_squared(p, q) < distance_squared(p, best.0) {
                    best = (q, s);
                }
                queue.push_back(s);
            }
        }
        while let Some(s) = queue.pop_front() {
            if seen.len() > 512 {
                break;
            }
            let (a, b) = self.segments[s as usize];
            for &v in &[a, b] {
                if !self.line[v as usize] {
                    continue;
                }
                for &t in &self.vertex_segments[v as usize] {
                    if seen.insert(t) {
                        let q = seg(t);
                        if distance_squared(p, q) < distance_squared(p, best.0) {
                            best = (q, t);
                        }
                        queue.push_back(t);
                    }
                }
            }
        }
        best
    }
}

fn closest(input: &Input<'_>, p: Point3, t: u32) -> Point3 {
    let [a, b, c] = input.triangles[t as usize].map(|v| input.points[v as usize]);
    closest_point_on_triangle(p, [a, b, c])
}

/// The surface being remeshed.
struct Mesh {
    pos: Vec<Point3>,
    kind: Vec<Kind>,
    /// Input triangle (smooth) or feature segment (feature, corner).
    home: Vec<u32>,
    tris: Vec<[u32; 3]>,
    alive: Vec<bool>,
    origin: Vec<u32>,
    /// Live triangles at each vertex.
    vt: Vec<Vec<u32>>,
    feature: HashSet<(u32, u32)>,
    /// Collapses that merged a feature too small to mesh.
    merged: usize,
    /// The live triangles by place, for `crosses`.
    grid: Grid,
}

/// Boxes spanning more cells than this are kept in `Grid::big`.
const GRID_MAX_CELLS: i64 = 512;

/// Live triangles by the grid cells their bounding boxes overlap, so an
/// operation can test the triangles it would make against those near them.
/// Off (`cell` zero), nothing is listed and nothing crosses.
struct Grid {
    cell: f64,
    cells: HashMap<[i64; 3], Vec<u32>>,
    /// Triangles whose boxes span too many cells to list, always tested.
    big: Vec<u32>,
    /// Where each triangle is listed.
    slot: Vec<Option<Slot>>,
}

#[derive(Debug, Clone, Copy)]
enum Slot {
    Cells([i64; 3], [i64; 3]),
    Big,
}

fn bbox(p: [Point3; 3]) -> (Point3, Point3) {
    let mut lo = p[0];
    let mut hi = p[0];
    for q in &p[1..] {
        for k in 0..3 {
            lo[k] = lo[k].min(q[k]);
            hi[k] = hi[k].max(q[k]);
        }
    }
    (lo, hi)
}

fn boxes_meet((lo, hi): (Point3, Point3), (a, b): (Point3, Point3)) -> bool {
    (0..3).all(|k| a[k] <= hi[k] && lo[k] <= b[k])
}

impl Grid {
    fn new(cell: f64) -> Grid {
        Grid {
            cell: if cell.is_finite() && cell > 0.0 {
                cell
            } else {
                0.0
            },
            cells: HashMap::new(),
            big: Vec::new(),
            slot: Vec::new(),
        }
    }

    fn on(&self) -> bool {
        self.cell > 0.0
    }

    /// The cells a box overlaps, or `None` if more than `GRID_MAX_CELLS`.
    fn range(&self, (lo, hi): (Point3, Point3)) -> Option<([i64; 3], [i64; 3])> {
        let f = |x: f64| {
            let c = libm::floor(x / self.cell);
            // Far outside any real part: treated as too many cells.
            if c.abs() < 1e15 { Some(c as i64) } else { None }
        };
        let mut a = [0; 3];
        let mut b = [0; 3];
        let mut count: i64 = 1;
        for k in 0..3 {
            a[k] = f(lo[k])?;
            b[k] = f(hi[k])?;
            count = count.saturating_mul(b[k] - a[k] + 1);
        }
        (count <= GRID_MAX_CELLS).then_some((a, b))
    }

    fn remove(&mut self, t: u32) {
        let Some(slot) = self.slot.get_mut(t as usize).and_then(Option::take) else {
            return;
        };
        match slot {
            Slot::Big => self.big.retain(|&x| x != t),
            Slot::Cells(a, b) => {
                for i in a[0]..=b[0] {
                    for j in a[1]..=b[1] {
                        for k in a[2]..=b[2] {
                            if let Some(list) = self.cells.get_mut(&[i, j, k]) {
                                list.retain(|&x| x != t);
                            }
                        }
                    }
                }
            }
        }
    }

    fn insert(&mut self, t: u32, b: (Point3, Point3)) {
        if self.slot.len() <= t as usize {
            self.slot.resize(t as usize + 1, None);
        }
        let slot = match self.range(b) {
            Some((a, b)) => {
                for i in a[0]..=b[0] {
                    for j in a[1]..=b[1] {
                        for k in a[2]..=b[2] {
                            self.cells.entry([i, j, k]).or_default().push(t);
                        }
                    }
                }
                Slot::Cells(a, b)
            }
            None => {
                self.big.push(t);
                Slot::Big
            }
        };
        self.slot[t as usize] = Some(slot);
    }
}

impl Mesh {
    fn edge_tris(&self, u: u32, v: u32) -> Vec<u32> {
        self.vt[u as usize]
            .iter()
            .copied()
            .filter(|&t| self.tris[t as usize].contains(&v))
            .collect()
    }

    fn neighbours(&self, u: u32) -> Vec<u32> {
        let mut n: Vec<u32> = self.vt[u as usize]
            .iter()
            .flat_map(|&t| self.tris[t as usize])
            .filter(|&x| x != u)
            .collect();
        n.sort_unstable();
        n.dedup();
        n
    }

    fn tri_normal(&self, t: u32) -> Point3 {
        let [a, b, c] = self.tris[t as usize].map(|v| self.pos[v as usize]);
        normal(a, b, c)
    }

    fn vertex_normal(&self, u: u32) -> Point3 {
        let mut n = [0.0; 3];
        for &t in &self.vt[u as usize] {
            n = add(n, self.tri_normal(t));
        }
        unit(n)
    }

    /// The live edges, sorted.
    fn edges(&self) -> Vec<(u32, u32)> {
        let mut e: Vec<(u32, u32)> = (0..self.tris.len())
            .filter(|&t| self.alive[t])
            .flat_map(|t| {
                let [a, b, c] = self.tris[t];
                [key(a, b), key(b, c), key(c, a)]
            })
            .collect();
        e.sort_unstable();
        e.dedup();
        e
    }

    fn push_tri(&mut self, t: [u32; 3], origin: u32) -> u32 {
        let i = self.tris.len() as u32;
        self.tris.push(t);
        self.alive.push(true);
        self.origin.push(origin);
        for &v in &t {
            self.vt[v as usize].push(i);
        }
        self.reindex(i);
        i
    }

    /// List triangle `t` in the grid where it now is (or not, if dead).
    fn reindex(&mut self, t: u32) {
        if !self.grid.on() {
            return;
        }
        self.grid.remove(t);
        if self.alive[t as usize] {
            let b = bbox(self.tris[t as usize].map(|v| self.pos[v as usize]));
            self.grid.insert(t, b);
        }
    }

    /// Would triangles `new` (vertex positions from `at`) cross each other
    /// or any live triangle but those in `skip` (the ones they replace)?
    /// Triangles not in `skip` must not hold a vertex `at` moves.
    fn crosses(&self, new: &[[u32; 3]], at: &dyn Fn(u32) -> Point3, skip: &[u32]) -> bool {
        if !self.grid.on() {
            return false;
        }
        let mut seen: HashSet<u32> = HashSet::new();
        for (i, &n) in new.iter().enumerate() {
            let pn = n.map(at);
            if new[i + 1..]
                .iter()
                .any(|&o| faces_intersect(n, pn, o, o.map(at)))
            {
                return true;
            }
            let b = bbox(pn);
            seen.clear();
            let mut hit = |t: u32| {
                if skip.contains(&t) || !self.alive[t as usize] || !seen.insert(t) {
                    return false;
                }
                let c = self.tris[t as usize];
                let pc = c.map(|v| self.pos[v as usize]);
                boxes_meet(b, bbox(pc)) && faces_intersect(n, pn, c, pc)
            };
            if self.grid.big.iter().any(|&t| hit(t)) {
                return true;
            }
            match self.grid.range(b) {
                Some((lo, hi)) => {
                    for x in lo[0]..=hi[0] {
                        for y in lo[1]..=hi[1] {
                            for z in lo[2]..=hi[2] {
                                if let Some(list) = self.grid.cells.get(&[x, y, z]) {
                                    if list.iter().any(|&t| hit(t)) {
                                        return true;
                                    }
                                }
                            }
                        }
                    }
                }
                // A box too large to list: test every live triangle.
                None => {
                    if (0..self.tris.len() as u32).any(&mut hit) {
                        return true;
                    }
                }
            }
        }
        false
    }

    fn unlink(&mut self, v: u32, t: u32) {
        self.vt[v as usize].retain(|&x| x != t);
    }

    /// Split edge `uv` at `m` (position already set).
    fn split(&mut self, u: u32, v: u32, m: u32) {
        for t in self.edge_tris(u, v) {
            let tri = self.tris[t as usize];
            // Rotate to [p, q, w] with pq the edge in this triangle's order.
            let r = (0..3)
                .find(|&k| key(tri[k], tri[(k + 1) % 3]) == key(u, v))
                .unwrap_or(0);
            let (p, q, w) = (tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]);
            self.tris[t as usize] = [p, m, w];
            self.unlink(q, t);
            self.vt[m as usize].push(t);
            self.reindex(t);
            let origin = self.origin[t as usize];
            self.push_tri([m, q, w], origin);
        }
        if self.feature.remove(&key(u, v)) {
            self.feature.insert(key(u, m));
            self.feature.insert(key(m, v));
        }
    }
}

/// Remesh a closed, outward-oriented, manifold surface so its edges follow
/// `size` (an edge of length L at a point of size h is split above 4h/3 and
/// collapsed below 4h/5). `groups` gives each triangle's group (empty: one
/// group); group boundaries are kept as feature lines.
///
/// # Errors
/// `Surface` for an input that is not a closed oriented manifold, `TooLarge`
/// past `max_triangles`, `Broken` if a pass broke the surface.
pub fn remesh(
    points: &[Point3],
    triangles: &[[u32; 3]],
    groups: &[u32],
    size: &dyn Fn(Point3) -> f64,
    params: &RemeshParams,
) -> Result<Remeshed, RemeshError> {
    let soup =
        TriangleSoup::new(points, triangles).map_err(|e| RemeshError::Surface(e.to_string()))?;
    let normals: Vec<Point3> = triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| points[v as usize]);
            unit(normal(a, b, c))
        })
        .collect();
    let mut vertex_tris = vec![Vec::new(); points.len()];
    for (t, tri) in triangles.iter().enumerate() {
        for &v in tri {
            vertex_tris[v as usize].push(t as u32);
        }
    }
    // Every edge must have exactly two triangles, in opposite directions.
    let mut directed: HashMap<(u32, u32), u32> = HashMap::new();
    for (t, tri) in triangles.iter().enumerate() {
        for k in 0..3 {
            if directed
                .insert((tri[k], tri[(k + 1) % 3]), t as u32)
                .is_some()
            {
                return Err(RemeshError::Surface(
                    "an edge is used twice in one direction".into(),
                ));
            }
        }
    }
    if directed
        .keys()
        .any(|&(u, v)| !directed.contains_key(&(v, u)))
    {
        return Err(RemeshError::Surface("the surface is open".into()));
    }
    let cos_feature = libm::cos(params.feature_degrees.to_radians());
    let segments = features(points, triangles, groups, params).segments;
    let vertex_segments = vertex_segments(points.len(), &segments);
    // A vertex on one line through it, unless the line turns sharply there.
    let line: Vec<bool> = (0..points.len())
        .map(|v| on_one_line(points, &segments, &vertex_segments, v, cos_feature))
        .collect();
    let input = Input {
        points,
        triangles,
        normals,
        bvh: Bvh::new(soup),
        vertex_tris,
        segments,
        vertex_segments,
        line,
    };

    // The starting mesh: the input itself.
    let mut m = Mesh {
        pos: points.to_vec(),
        kind: Vec::with_capacity(points.len()),
        home: Vec::with_capacity(points.len()),
        tris: Vec::new(),
        alive: Vec::new(),
        origin: Vec::new(),
        vt: vec![Vec::new(); points.len()],
        feature: input.segments.iter().map(|&(u, v)| key(u, v)).collect(),
        merged: 0,
        grid: Grid::new(if params.check_crossings {
            // The median target size: a triangle near it spans a few cells.
            let mut sizes: Vec<f64> = points.iter().map(|&p| size(p)).collect();
            sizes.sort_by(f64::total_cmp);
            sizes.get(sizes.len() / 2).copied().unwrap_or(0.0)
        } else {
            0.0
        }),
    };
    for v in 0..points.len() {
        let segs = &input.vertex_segments[v];
        let kind = if segs.is_empty() {
            Kind::Smooth
        } else if input.line[v] {
            Kind::Feature
        } else {
            Kind::Corner
        };
        m.kind.push(kind);
        m.home.push(match kind {
            Kind::Smooth => input.vertex_tris[v].first().copied().unwrap_or(0),
            _ => segs[0],
        });
    }
    for (t, tri) in triangles.iter().enumerate() {
        m.push_tri(*tri, t as u32);
    }

    let length = |m: &Mesh, u: u32, v: u32| norm(sub(m.pos[u as usize], m.pos[v as usize]));
    let target =
        |m: &Mesh, u: u32, v: u32| size(scale(add(m.pos[u as usize], m.pos[v as usize]), 0.5));

    for _ in 0..params.iterations {
        // 1. Split long edges, longest first.
        let mut long: Vec<(f64, (u32, u32))> = m
            .edges()
            .into_iter()
            .filter_map(|(u, v)| {
                let l = length(&m, u, v);
                (l > 4.0 / 3.0 * target(&m, u, v)).then_some((l, (u, v)))
            })
            .collect();
        long.sort_by(|a, b| b.0.total_cmp(&a.0).then(a.1.cmp(&b.1)));
        for (_, (u, v)) in long {
            if m.edge_tris(u, v).len() != 2 {
                continue;
            }
            let live = m.alive.iter().filter(|&&a| a).count();
            if live + 2 > params.max_triangles {
                return Err(RemeshError::TooLarge {
                    triangles: live + 2,
                    limit: params.max_triangles,
                });
            }
            let mid = scale(add(m.pos[u as usize], m.pos[v as usize]), 0.5);
            let i = m.pos.len() as u32;
            let feature = m.feature.contains(&key(u, v));
            let (p, kind, home) = if feature {
                // From a feature end's segment, or from every segment at
                // a corner (corners are input vertices).
                let starts = if m.kind[u as usize] == Kind::Feature {
                    vec![m.home[u as usize]]
                } else if m.kind[v as usize] == Kind::Feature {
                    vec![m.home[v as usize]]
                } else {
                    input.vertex_segments[u as usize].clone()
                };
                let (q, s) = input.project_feature(mid, &starts);
                (q, Kind::Feature, s)
            } else {
                let tris = m.edge_tris(u, v);
                let n = unit(add(m.tri_normal(tris[0]), m.tri_normal(tris[1])));
                let (q, t) = input.project(mid, n, m.origin[tris[0] as usize]);
                (q, Kind::Smooth, t)
            };
            // The triangles the split makes, with the new vertex at `at`.
            let edge = m.edge_tris(u, v);
            let made: Vec<[u32; 3]> = edge
                .iter()
                .flat_map(|&t| {
                    let tri = m.tris[t as usize];
                    let r = (0..3)
                        .find(|&k| key(tri[k], tri[(k + 1) % 3]) == key(u, v))
                        .unwrap_or(0);
                    let (a, b, w) = (tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]);
                    [[a, i, w], [i, b, w]]
                })
                .collect();
            let crosses = |at: Point3| {
                m.crosses(
                    &made,
                    &|w| if w == i { at } else { m.pos[w as usize] },
                    &edge,
                )
            };
            // Projected, else at the midpoint (on the old triangles), else
            // not at all.
            let p = if !crosses(p) {
                p
            } else if !crosses(mid) {
                mid
            } else {
                continue;
            };
            m.pos.push(p);
            m.kind.push(kind);
            m.home.push(home);
            m.vt.push(Vec::new());
            m.split(u, v, i);
        }

        // 2. Collapse short edges, shortest first.
        let mut short: Vec<(f64, (u32, u32))> = m
            .edges()
            .into_iter()
            .filter_map(|(u, v)| {
                let l = length(&m, u, v);
                (l < 0.8 * target(&m, u, v)).then_some((l, (u, v)))
            })
            .collect();
        short.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        for (_, (u, v)) in short {
            if m.edge_tris(u, v).len() != 2 {
                continue;
            }
            let h = target(&m, u, v);
            let small = params.small_feature * h;
            let rules = Rules::of(params);
            if !(try_collapse(&mut m, u, v, h, small, rules)
                || try_collapse(&mut m, v, u, h, small, rules))
            {
                continue;
            }
        }

        // 2b. Snap feature vertices onto the other side of narrow strips.
        if params.snap_strips {
            snap_strips(&mut m, &input, size, params);
        }

        // 3. Flip edges to Delaunay.
        for (u, v) in m.edges() {
            try_flip(&mut m, u, v);
        }

        // 4. Tangential smoothing, projected back onto the input.
        let order: Vec<u32> = (0..m.pos.len() as u32)
            .filter(|&v| !m.vt[v as usize].is_empty() && m.kind[v as usize] != Kind::Corner)
            .collect();
        for v in order {
            smooth(&mut m, &input, v);
        }
    }
    align_sharp_edges(&mut m);
    flip_caps(&mut m, size, params.small_feature);

    finish(&m)
}

/// Collapse `x` into `y` if that keeps the surface valid and its edges no
/// longer than 4h/3 (unless the edge is shorter than `small` and `free`;
/// see `RemeshParams::free_small_collapses`). A corner collapses only into another corner along a
/// feature edge shorter than `small`; a feature vertex along its line, or
/// into a feature vertex or corner of another line closer than `small`.
/// The collapse rules `RemeshParams` turns on.
#[derive(Debug, Clone, Copy)]
struct Rules {
    /// `free_small_collapses`.
    free: bool,
    /// `snap_strips`.
    strips: bool,
}

impl Rules {
    fn of(params: &RemeshParams) -> Rules {
        Rules {
            free: params.free_small_collapses,
            strips: params.snap_strips,
        }
    }
}

fn try_collapse(m: &mut Mesh, x: u32, y: u32, h: f64, small: f64, rules: Rules) -> bool {
    let Rules { free, strips } = rules;
    let (kx, ky) = (m.kind[x as usize], m.kind[y as usize]);
    match kx {
        Kind::Corner => {
            if ky != Kind::Corner
                || !(strips || m.feature.contains(&key(x, y)))
                || norm(sub(m.pos[x as usize], m.pos[y as usize])) >= small
            {
                return false;
            }
        }
        Kind::Feature => {
            // Along its line, or across to another line closer than
            // `small` (the two sides of a strip too narrow to mesh).
            if ky == Kind::Smooth
                || !(m.feature.contains(&key(x, y))
                    || norm(sub(m.pos[x as usize], m.pos[y as usize])) < small)
            {
                return false;
            }
        }
        Kind::Smooth => {}
    }
    // A collapse merging a feature too small to mesh (two corners, or two
    // feature lines).
    let merge = kx == Kind::Corner || (kx == Kind::Feature && !m.feature.contains(&key(x, y)));
    let edge = m.edge_tris(x, y);
    if edge.len() != 2 {
        return false;
    }
    let opposite: Vec<u32> = edge
        .iter()
        .map(|&t| {
            m.tris[t as usize]
                .iter()
                .copied()
                .find(|&w| w != x && w != y)
                .unwrap_or(x)
        })
        .collect();
    // Link condition: x and y share exactly the two opposite vertices.
    let (nx, ny) = (m.neighbours(x), m.neighbours(y));
    let common: Vec<u32> = nx.iter().copied().filter(|w| ny.contains(w)).collect();
    if common.len() != 2 || !opposite.iter().all(|w| common.contains(w)) {
        return false;
    }
    // Opposite vertices keep a valence of at least 3.
    if opposite.iter().any(|&w| m.neighbours(w).len() <= 3) {
        return false;
    }
    let py = m.pos[y as usize];
    let longest = if free && norm(sub(m.pos[x as usize], py)) < small {
        f64::INFINITY
    } else {
        4.0 / 3.0 * h
    };
    for &t in &m.vt[x as usize] {
        if edge.contains(&t) {
            continue;
        }
        let tri = m.tris[t as usize];
        let old = m.tri_normal(t);
        let moved = tri.map(|w| if w == x { py } else { m.pos[w as usize] });
        let new = normal(moved[0], moved[1], moved[2]);
        // No flipped or collapsed triangle, no edge longer than allowed.
        if dot(unit(old), unit(new)) < 0.5 || norm(new) <= 0.0 {
            return false;
        }
        if strips && merge {
            // No needle made worse: a triangle whose smallest angle falls
            // below 1° keeps at least its old one (merging two feature lines
            // can otherwise leave a flat triangle with all three edges on
            // the merged line).
            let floor = 1f64.to_radians().min(smallest_angle(m, tri));
            if smallest_angle_of(moved) < floor {
                return false;
            }
        }
        for &w in &tri {
            if w != x && norm(sub(m.pos[w as usize], py)) > longest {
                return false;
            }
        }
    }
    // No crossing: the triangles around x, moved to y.
    let made: Vec<[u32; 3]> = m.vt[x as usize]
        .iter()
        .filter(|t| !edge.contains(t))
        .map(|&t| m.tris[t as usize].map(|w| if w == x { y } else { w }))
        .collect();
    if m.crosses(&made, &|w| m.pos[w as usize], &m.vt[x as usize]) {
        return false;
    }
    // Do it.
    if merge {
        m.merged += 1;
    }
    for &t in &edge {
        m.alive[t as usize] = false;
        for w in m.tris[t as usize] {
            m.unlink(w, t);
        }
    }
    for &t in &edge {
        m.reindex(t);
    }
    let around = std::mem::take(&mut m.vt[x as usize]);
    for t in around {
        for w in &mut m.tris[t as usize] {
            if *w == x {
                *w = y;
            }
        }
        m.vt[y as usize].push(t);
        m.reindex(t);
    }
    let rekey: Vec<(u32, u32)> = m
        .feature
        .iter()
        .copied()
        .filter(|&(a, b)| a == x || b == x)
        .collect();
    for (a, b) in rekey {
        m.feature.remove(&(a, b));
        let other = if a == x { b } else { a };
        if other != y {
            m.feature.insert(key(other, y));
        }
    }
    true
}

/// Flip edge `uv` if it is not locally Delaunay (its opposite angles sum
/// past 180°) and the two triangles are nearly coplanar. Delaunay flips
/// rather than the usual valence flips: the volume kernel recovers a surface
/// whose triangles are (close to) Delaunay with little work, while
/// valence-optimal triangles are often missing from the tetrahedralization
/// of their vertices and cost a cascade of Steiner points.
fn try_flip(m: &mut Mesh, u: u32, v: u32) -> bool {
    let Some(f) = flippable(m, u, v) else {
        return false;
    };
    let angle = |at: u32, x: u32, y: u32| {
        let p = m.pos[at as usize];
        let (d0, d1) = (
            unit(sub(m.pos[x as usize], p)),
            unit(sub(m.pos[y as usize], p)),
        );
        libm::acos(dot(d0, d1).clamp(-1.0, 1.0))
    };
    // A small margin keeps cocircular quads from flipping back and forth.
    if angle(f.a, u, v) + angle(f.b, u, v) <= std::f64::consts::PI + 1e-9 || flip_crosses(m, &f) {
        return false;
    }
    flip(m, &f);
    true
}

/// A flip of edge `uv`: `t1` holds u → v with third vertex `a`, `t2` holds
/// v → u with third vertex `b`; the flip makes `[a, u, b]` and `[b, v, a]`.
#[derive(Debug, Clone, Copy)]
struct Flip {
    u: u32,
    v: u32,
    t1: u32,
    t2: u32,
    a: u32,
    b: u32,
}

/// Whether edge `uv` may flip: not a feature, two triangles nearly
/// coplanar, the new edge not already present, the ends keeping a valence
/// over 3, and the new triangles facing the old ones' way.
fn flippable(m: &Mesh, u: u32, v: u32) -> Option<Flip> {
    let f = flip_of(m, u, v)?;
    let Flip { t1, t2, a, b, .. } = f;
    let (n1, n2) = (unit(m.tri_normal(t1)), unit(m.tri_normal(t2)));
    if dot(n1, n2) < 0.94 {
        return None;
    }
    let p = |w: u32| m.pos[w as usize];
    let (na, nb) = (
        unit(normal(p(a), p(u), p(b))),
        unit(normal(p(b), p(v), p(a))),
    );
    if [na, nb]
        .iter()
        .any(|&n| dot(n, n1) < 0.5 || dot(n, n2) < 0.5)
    {
        return None;
    }
    Some(f)
}

/// The flip of edge `uv` if its topology allows one: not a feature, and
/// `flip_topology`.
fn flip_of(m: &Mesh, u: u32, v: u32) -> Option<Flip> {
    if m.feature.contains(&key(u, v)) {
        return None;
    }
    flip_topology(m, u, v)
}

/// The flip of edge `uv`, feature or not, if its topology allows one: two
/// triangles each way round it, the new edge not already present, and the
/// ends keeping a valence over 3. Says nothing of the triangles' shapes.
fn flip_topology(m: &Mesh, u: u32, v: u32) -> Option<Flip> {
    let tris = m.edge_tris(u, v);
    let &[t1, t2] = tris.as_slice() else {
        return None;
    };
    // Orient: t1 holds u → v.
    let has = |t: u32, a: u32, b: u32| {
        let x = m.tris[t as usize];
        (0..3).any(|k| x[k] == a && x[(k + 1) % 3] == b)
    };
    let (t1, t2) = if has(t1, u, v) { (t1, t2) } else { (t2, t1) };
    if !has(t1, u, v) || !has(t2, v, u) {
        return None;
    }
    let third = |t: u32| {
        m.tris[t as usize]
            .iter()
            .copied()
            .find(|&w| w != u && w != v)
            .unwrap_or(u)
    };
    let (a, b) = (third(t1), third(t2));
    if a == b || m.neighbours(a).contains(&b) {
        return None;
    }
    if m.neighbours(u).len() <= 3 || m.neighbours(v).len() <= 3 {
        return None;
    }
    Some(Flip { u, v, t1, t2, a, b })
}

/// Flip away caps: triangles with an angle over `CAP_DEGREES`, their apex
/// so close to the long edge that they are nearly a segment. Where a
/// feature line zigzags (the wrap's rounded edges, far narrower than the
/// size, are faceted by triangles longer than they are wide, so the
/// feature angle picks a facet rim on one side, then the other), its
/// vertices can line up with a third one off it, and the triangle between
/// them is a cap. It has no short edge to collapse, and the Delaunay flips
/// refuse it: its normal is noise, so it never looks coplanar with its
/// neighbour. The volume kernel then splits its long edge over and over,
/// and the tets on it are slivers improvement cannot reach (it never moves
/// the boundary). The long edge flips when the apex is within `small` of
/// the size of it (the surface moves by no more), the two new triangles
/// face the neighbour's way and have a larger smallest angle than the two
/// old ones, and the flip makes nothing cross. Then the triangles of the
/// quad are the neighbour split at the apex. A long edge on a feature line
/// is the zigzag's chord: the line then runs through the apex instead (the
/// cap's two short edges become features), which is the long edge split
/// at the apex's foot and that vertex merged into the apex, so it counts
/// as a merged small feature. Repeated until no cap flips, at most
/// `CAP_PASSES` times. The last pass of remeshing: no smoothing or
/// collapse follows to undo it.
fn flip_caps(m: &mut Mesh, size: &dyn Fn(Point3) -> f64, small: f64) {
    const CAP_DEGREES: f64 = 170.0;
    const CAP_PASSES: usize = 4;
    let cos_cap = libm::cos(CAP_DEGREES.to_radians());
    for _ in 0..CAP_PASSES {
        let mut flipped = false;
        for t in 0..m.tris.len() as u32 {
            if !m.alive[t as usize] {
                continue;
            }
            let tri = m.tris[t as usize];
            let p = tri.map(|w| m.pos[w as usize]);
            // The apex: the corner whose angle is over the cap angle.
            let Some(k) = (0..3).find(|&k| {
                let (d0, d1) = (
                    unit(sub(p[(k + 1) % 3], p[k])),
                    unit(sub(p[(k + 2) % 3], p[k])),
                );
                dot(d0, d1) < cos_cap
            }) else {
                continue;
            };
            let (apex, u, v) = (tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]);
            let (pu, pv) = (m.pos[u as usize], m.pos[v as usize]);
            let foot = closest_point_on_segment(m.pos[apex as usize], pu, pv);
            let height = norm(sub(m.pos[apex as usize], foot));
            if height.is_nan() || height > small * size(foot) {
                continue;
            }
            let Some(f) = flip_topology(m, u, v) else {
                continue;
            };
            // The neighbour across the long edge, and its far vertex.
            let (other, far) = if f.t1 == t { (f.t2, f.b) } else { (f.t1, f.a) };
            let n = unit(m.tri_normal(other));
            let pos = |w: u32| m.pos[w as usize];
            let (na, nb) = (
                unit(normal(pos(f.a), pos(f.u), pos(f.b))),
                unit(normal(pos(f.b), pos(f.v), pos(f.a))),
            );
            if far == apex || dot(na, n) < 0.5 || dot(nb, n) < 0.5 {
                continue;
            }
            let old = smallest_angle(m, m.tris[f.t1 as usize])
                .min(smallest_angle(m, m.tris[f.t2 as usize]));
            let new = smallest_angle(m, [f.a, f.u, f.b]).min(smallest_angle(m, [f.b, f.v, f.a]));
            if new <= old || flip_crosses(m, &f) {
                continue;
            }
            flip(m, &f);
            if m.feature.remove(&key(u, v)) {
                m.feature.insert(key(u, apex));
                m.feature.insert(key(apex, v));
                m.merged += 1;
            }
            flipped = true;
        }
        if !flipped {
            break;
        }
    }
}

fn flip(m: &mut Mesh, f: &Flip) {
    let Flip { u, v, t1, t2, a, b } = *f;
    m.tris[t1 as usize] = [a, u, b];
    m.tris[t2 as usize] = [b, v, a];
    m.unlink(u, t2);
    m.unlink(v, t1);
    m.vt[a as usize].push(t2);
    m.vt[b as usize].push(t1);
    m.reindex(t1);
    m.reindex(t2);
}

/// Would flip `f` make the surface cross itself?
fn flip_crosses(m: &Mesh, f: &Flip) -> bool {
    let Flip { u, v, t1, t2, a, b } = *f;
    m.crosses(&[[a, u, b], [b, v, a]], &|w| m.pos[w as usize], &[t1, t2])
}

/// The smallest angle of the triangle `tri`, radians.
fn smallest_angle(m: &Mesh, tri: [u32; 3]) -> f64 {
    smallest_angle_of(tri.map(|w| m.pos[w as usize]))
}

/// The smallest angle of the triangle with corners `p`, radians.
fn smallest_angle_of(p: [Point3; 3]) -> f64 {
    (0..3)
        .map(|k| {
            let (d0, d1) = (
                unit(sub(p[(k + 1) % 3], p[k])),
                unit(sub(p[(k + 2) % 3], p[k])),
            );
            libm::acos(dot(d0, d1).clamp(-1.0, 1.0))
        })
        .fold(std::f64::consts::PI, f64::min)
}

/// Along a sharp feature edge (the solid's angle there under
/// `SHARP_DEGREES`), the cell standing on both walls is the tet of the edge
/// and the two triangles' far vertices. It is flat whatever its size, and
/// its faces are far from orthogonal when the far vertices sit at opposite
/// ends of the edge (twisted); best when both sit over the edge's middle,
/// next best over the same end (at a 15° wedge: 77.5°, 67.7° and 72.1°).
/// On the narrow walls beside a sharp edge the remesher's vertices often
/// line up across the wall, so either diagonal of each quad is as good a
/// triangle: on either wall, flip the edge from an end of the feature edge
/// to the far vertex where that brings the far vertices together, keeping
/// the flipped triangles' smallest angle at least half the old.
fn align_sharp_edges(m: &mut Mesh) {
    const SHARP_DEGREES: f64 = 60.0;
    let cos_sharp = libm::cos((180.0 - SHARP_DEGREES).to_radians());
    let mut edges: Vec<(u32, u32)> = m.feature.iter().copied().collect();
    edges.sort_unstable();
    for (u, v) in edges {
        let tris = m.edge_tris(u, v);
        let &[t1, t2] = tris.as_slice() else {
            continue;
        };
        // Outward normals turned back on each other: a sharp edge.
        if dot(unit(m.tri_normal(t1)), unit(m.tri_normal(t2))) > cos_sharp {
            continue;
        }
        let along = sub(m.pos[v as usize], m.pos[u as usize]);
        let length2 = dot(along, along);
        if length2 <= 0.0 || length2.is_nan() {
            continue;
        }
        let param = |w: u32| dot(sub(m.pos[w as usize], m.pos[u as usize]), along) / length2;
        // Each wall's options: keep its far vertex, or flip the edge from
        // u or v to it, which makes the next triangle's far vertex the
        // feature edge's.
        let options = |t: u32| {
            let w = m.tris[t as usize]
                .iter()
                .copied()
                .find(|&w| w != u && w != v)
                .unwrap_or(u);
            let mut out: Vec<(f64, Option<Flip>)> = vec![(param(w), None)];
            for end in [u, v] {
                let Some(f) = flippable(m, end, w) else {
                    continue;
                };
                // The thirds of the flipped edge's triangles: the feature
                // edge's other end, and the far vertex across.
                let x = if f.a == u || f.a == v { f.b } else { f.a };
                let old = smallest_angle(m, m.tris[f.t1 as usize])
                    .min(smallest_angle(m, m.tris[f.t2 as usize]));
                let new =
                    smallest_angle(m, [f.a, f.u, f.b]).min(smallest_angle(m, [f.b, f.v, f.a]));
                if new >= 0.5 * old {
                    out.push((param(x), Some(f)));
                }
            }
            out
        };
        let (o1, o2) = (options(t1), options(t2));
        let score = |a: f64, b: f64| (a - 0.5).powi(2) + (b - 0.5).powi(2) + (a - b).powi(2);
        let mut best = (score(o1[0].0, o2[0].0) - 1e-3, None);
        for (i, (a, _)) in o1.iter().enumerate() {
            for (j, (b, _)) in o2.iter().enumerate() {
                let s = score(*a, *b);
                if s < best.0 {
                    best = (s, Some((i, j)));
                }
            }
        }
        if let (_, Some((i, j))) = best {
            for f in [o1[i].1, o2[j].1].into_iter().flatten() {
                if !flip_crosses(m, &f) {
                    flip(m, &f);
                }
            }
        }
    }
}

/// Move a vertex halfway to the centroid of its neighbours, in its tangent
/// plane (or along its feature line), then back onto the input; undone if
/// any triangle around it would turn over.
fn smooth(m: &mut Mesh, input: &Input<'_>, v: u32) {
    let p = m.pos[v as usize];
    let (target, home) = match m.kind[v as usize] {
        Kind::Corner => return,
        Kind::Feature => {
            let along: Vec<u32> = m
                .neighbours(v)
                .into_iter()
                .filter(|&w| m.feature.contains(&key(v, w)))
                .collect();
            if along.len() != 2 {
                return;
            }
            let c = scale(add(m.pos[along[0] as usize], m.pos[along[1] as usize]), 0.5);
            input.project_feature(add(p, scale(sub(c, p), 0.5)), &[m.home[v as usize]])
        }
        Kind::Smooth => {
            let ring = m.neighbours(v);
            if ring.is_empty() {
                return;
            }
            let mut c = [0.0; 3];
            for &w in &ring {
                c = add(c, m.pos[w as usize]);
            }
            c = scale(c, 1.0 / ring.len() as f64);
            let n = m.vertex_normal(v);
            let d = sub(c, p);
            let tangential = sub(d, scale(n, dot(d, n)));
            input.project(add(p, scale(tangential, 0.5)), n, m.home[v as usize])
        }
    };
    let before: Vec<Point3> = m.vt[v as usize]
        .iter()
        .map(|&t| unit(m.tri_normal(t)))
        .collect();
    m.pos[v as usize] = target;
    let around = m.vt[v as usize].clone();
    let ok = around.iter().zip(&before).all(|(&t, &n)| {
        let after = m.tri_normal(t);
        norm(after) > 0.0 && dot(unit(after), n) > 0.5
    }) && {
        let made: Vec<[u32; 3]> = around.iter().map(|&t| m.tris[t as usize]).collect();
        !m.crosses(&made, &|w| m.pos[w as usize], &around)
    };
    if ok {
        m.home[v as usize] = home;
        for t in around {
            m.reindex(t);
        }
    } else {
        m.pos[v as usize] = p;
    }
}

/// Compact the live mesh and check it is closed and consistently oriented.
fn finish(m: &Mesh) -> Result<Remeshed, RemeshError> {
    let mut index = vec![u32::MAX; m.pos.len()];
    let mut points = Vec::new();
    for (v, around) in m.vt.iter().enumerate() {
        if !around.is_empty() {
            index[v] = points.len() as u32;
            points.push(m.pos[v]);
        }
    }
    let mut triangles = Vec::new();
    let mut origin = Vec::new();
    for t in 0..m.tris.len() {
        if m.alive[t] {
            triangles.push(m.tris[t].map(|v| index[v as usize]));
            origin.push(m.origin[t]);
        }
    }
    let mut directed: HashSet<(u32, u32)> = HashSet::new();
    for t in &triangles {
        if t[0] == t[1] || t[1] == t[2] || t[2] == t[0] {
            return Err(RemeshError::Broken("a degenerate triangle".into()));
        }
        for k in 0..3 {
            if !directed.insert((t[k], t[(k + 1) % 3])) {
                return Err(RemeshError::Broken(
                    "an edge used twice in one direction".into(),
                ));
            }
        }
    }
    if directed.iter().any(|&(a, b)| !directed.contains(&(b, a))) {
        return Err(RemeshError::Broken("an open edge".into()));
    }
    Ok(Remeshed {
        points,
        triangles,
        origin,
        merged_small_features: m.merged,
    })
}

/// Snap feature vertices onto a feature edge of another line closer than
/// `small_feature` of the size: split the edge at the vertex's foot on the
/// input line, then collapse the vertex into it.
fn snap_strips(
    m: &mut Mesh,
    input: &Input<'_>,
    size: &dyn Fn(Point3) -> f64,
    params: &RemeshParams,
) {
    let count = m.tris.len();
    for t in 0..count {
        if !m.alive[t] {
            continue;
        }
        let tri = m.tris[t];
        for r in 0..3 {
            let (x, a, b) = (tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]);
            if m.kind[x as usize] != Kind::Feature
                || !m.feature.contains(&key(a, b))
                || m.feature.contains(&key(x, a))
                || m.feature.contains(&key(x, b))
            {
                continue;
            }
            let (pa, pb, px) = (m.pos[a as usize], m.pos[b as usize], m.pos[x as usize]);
            let ab = sub(pb, pa);
            let l2 = dot(ab, ab);
            if l2.is_nan() || l2 <= 0.0 {
                continue;
            }
            let l = libm::sqrt(l2);
            let st = dot(sub(px, pa), ab) / l2;
            let q = add(pa, scale(ab, st));
            let h = size(q);
            let small = params.small_feature * h;
            if norm(sub(px, q)) >= small || st * l < small || (1.0 - st) * l < small {
                continue;
            }
            let edge = m.edge_tris(a, b);
            if edge.len() != 2 {
                continue;
            }
            let starts = if m.kind[a as usize] == Kind::Feature {
                vec![m.home[a as usize]]
            } else if m.kind[b as usize] == Kind::Feature {
                vec![m.home[b as usize]]
            } else {
                input.vertex_segments[a as usize].clone()
            };
            let (p, seg) = input.project_feature(q, &starts);
            let i = m.pos.len() as u32;
            let made: Vec<[u32; 3]> = edge
                .iter()
                .flat_map(|&e| {
                    let tri = m.tris[e as usize];
                    let r = (0..3)
                        .find(|&k| key(tri[k], tri[(k + 1) % 3]) == key(a, b))
                        .unwrap_or(0);
                    let (u, v, w) = (tri[r], tri[(r + 1) % 3], tri[(r + 2) % 3]);
                    [[u, i, w], [i, v, w]]
                })
                .collect();
            if m.crosses(
                &made,
                &|w| if w == i { p } else { m.pos[w as usize] },
                &edge,
            ) {
                continue;
            }
            m.pos.push(p);
            m.kind.push(Kind::Feature);
            m.home.push(seg);
            m.vt.push(Vec::new());
            m.split(a, b, i);
            try_collapse(m, x, i, h, small, Rules::of(params));
            break;
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    fn boxed(lo: Point3, hi: Point3) -> (Vec<Point3>, Vec<[u32; 3]>) {
        let p: Vec<Point3> = (0..8)
            .map(|i| {
                [
                    if i & 1 == 0 { lo[0] } else { hi[0] },
                    if i & 2 == 0 { lo[1] } else { hi[1] },
                    if i & 4 == 0 { lo[2] } else { hi[2] },
                ]
            })
            .collect();
        let f = vec![
            [0, 2, 3],
            [0, 3, 1],
            [4, 5, 7],
            [4, 7, 6],
            [0, 1, 5],
            [0, 5, 4],
            [2, 6, 7],
            [2, 7, 3],
            [0, 4, 6],
            [0, 6, 2],
            [1, 3, 7],
            [1, 7, 5],
        ];
        (p, f)
    }

    fn volume(p: &[Point3], f: &[[u32; 3]]) -> f64 {
        f.iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| p[v as usize]);
                dot(a, cross(b, c)) / 6.0
            })
            .sum()
    }

    fn edge_lengths(r: &Remeshed) -> Vec<f64> {
        let mut e: Vec<(u32, u32)> = r
            .triangles
            .iter()
            .flat_map(|t| [key(t[0], t[1]), key(t[1], t[2]), key(t[2], t[0])])
            .collect();
        e.sort_unstable();
        e.dedup();
        e.iter()
            .map(|&(a, b)| norm(sub(r.points[a as usize], r.points[b as usize])))
            .collect()
    }

    /// A box's feature lines: its 12 edges by angle and 8 corners; a face
    /// diagonal forced in and an edge smoothed out; and a group boundary,
    /// which smoothing leaves a feature.
    #[test]
    fn features_follow_the_angle_groups_and_overrides() {
        let (p, f) = boxed([0.0; 3], [1.0; 3]);
        let plain = features(&p, &f, &[], &RemeshParams::default());
        assert_eq!(plain.segments.len(), 12);
        assert!(plain.causes.iter().all(|&c| c == FeatureCause::Angle));
        assert_eq!(plain.corners, (0..8).collect::<Vec<u32>>());
        let params = RemeshParams {
            // Either order: (3, 0) is the z = 0 face's diagonal.
            forced_features: vec![(3, 0)],
            forced_smooth: vec![(1, 0)],
            ..RemeshParams::default()
        };
        let o = features(&p, &f, &[], &params);
        let cause = |f: &Features, e: (u32, u32)| {
            f.segments.iter().position(|&s| s == e).map(|i| f.causes[i])
        };
        assert_eq!(cause(&o, (0, 3)), Some(FeatureCause::Forced));
        assert_eq!(cause(&o, (0, 1)), None);
        assert_eq!((o.segments.len(), o.smoothed), (12, 1));
        // Faces z = 0 (triangles 0 and 1) in a group of their own: edge
        // (0, 1) is a group boundary and stays a feature.
        let mut groups = vec![0; f.len()];
        groups[0] = 1;
        groups[1] = 1;
        let g = features(&p, &f, &groups, &params);
        assert_eq!(cause(&g, (0, 1)), Some(FeatureCause::Group));
        assert_eq!(g.smoothed, 0);
        // The remesher takes the overrides: the forced diagonal is kept as a
        // line, so its midpoint region keeps vertices on it.
        let r = remesh(&p, &f, &[], &|_| 0.2, &params).unwrap();
        let on_diagonal = r
            .points
            .iter()
            .filter(|q| q[2] == 0.0 && (q[0] - q[1]).abs() < 1e-12 && q[0] > 0.0 && q[0] < 1.0)
            .count();
        assert!(
            on_diagonal >= 3,
            "{on_diagonal} vertices on the forced diagonal"
        );
    }

    #[test]
    fn a_box_keeps_its_shape_and_corners() {
        let (p, f) = boxed([0.0; 3], [1.0, 2.0, 0.5]);
        let r = remesh(&p, &f, &[], &|_| 0.2, &RemeshParams::default()).unwrap();
        assert!(r.triangles.len() > 100, "{}", r.triangles.len());
        // Flat faces and sharp edges: the volume is exact to rounding.
        assert!((volume(&r.points, &r.triangles) - 1.0).abs() < 1e-9);
        for corner in &p {
            assert!(r.points.contains(corner), "lost corner {corner:?}");
        }
        let lengths = edge_lengths(&r);
        // Smoothing comes last, so a few edges near the sharp edges end
        // somewhat long.
        let max = lengths.iter().copied().fold(0.0, f64::max);
        assert!(max < 1.8 * 0.2, "{max}");
        let within = lengths
            .iter()
            .filter(|&&l| (0.4 * 0.2..=1.4 * 0.2).contains(&l))
            .count();
        assert!(
            within as f64 > 0.95 * lengths.len() as f64,
            "{within} of {}",
            lengths.len()
        );
        let mean = lengths.iter().sum::<f64>() / lengths.len() as f64;
        assert!((0.12..0.3).contains(&mean), "{mean}");
    }

    /// The unit cube with the edge at x = 1, z = 1 cut by a 45° chamfer `w`
    /// wide, each convex face triangulated as a fan and oriented outwards.
    fn chamfered_cube(w: f64) -> (Vec<Point3>, Vec<[u32; 3]>) {
        let mut p = Vec::new();
        for y in [0.0, 1.0] {
            p.extend([
                [0.0, y, 0.0],
                [1.0, y, 0.0],
                [1.0, y, 1.0 - w],
                [1.0 - w, y, 1.0],
                [0.0, y, 1.0],
            ]);
        }
        let faces: [&[u32]; 7] = [
            &[0, 1, 2, 3, 4],
            &[5, 6, 7, 8, 9],
            &[0, 4, 9, 5],
            &[0, 1, 6, 5],
            &[1, 2, 7, 6],
            &[2, 3, 8, 7],
            &[3, 4, 9, 8],
        ];
        let centre = [0.5; 3];
        let mut f = Vec::new();
        for poly in faces {
            for k in 1..poly.len() - 1 {
                let t = [poly[0], poly[k], poly[k + 1]];
                let [a, b, c] = t.map(|v| p[v as usize]);
                f.push(if dot(normal(a, b, c), sub(a, centre)) > 0.0 {
                    t
                } else {
                    [t[0], t[2], t[1]]
                });
            }
        }
        (p, f)
    }

    fn smallest_angle(r: &Remeshed) -> f64 {
        let angle = |a: Point3, b: Point3, c: Point3| {
            let (u, w) = (sub(b, a), sub(c, a));
            libm::acos((dot(u, w) / (norm(u) * norm(w))).clamp(-1.0, 1.0)).to_degrees()
        };
        r.triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| r.points[v as usize]);
                angle(a, b, c).min(angle(b, c, a)).min(angle(c, a, b))
            })
            .fold(180.0, f64::min)
    }

    /// A chamfer far narrower than the size is merged away (its two lines
    /// into one, its end corners into each other), so no needle triangles
    /// run along it; the surface moves by at most the chamfer's width.
    #[test]
    fn a_feature_too_small_to_mesh_is_merged() {
        let w = 0.005;
        let (p, f) = chamfered_cube(w);
        assert!((volume(&p, &f) - (1.0 - w * w / 2.0)).abs() < 1e-12);
        let kept = remesh(
            &p,
            &f,
            &[],
            &|_| 0.2,
            &RemeshParams {
                small_feature: 0.0,
                ..RemeshParams::default()
            },
        )
        .unwrap();
        assert_eq!(kept.merged_small_features, 0);
        assert!(smallest_angle(&kept) < 5.0, "{}", smallest_angle(&kept));
        let r = remesh(&p, &f, &[], &|_| 0.2, &RemeshParams::default()).unwrap();
        assert!(r.merged_small_features > 0);
        assert!(smallest_angle(&r) > 20.0, "{}", smallest_angle(&r));
        // A merged corner tilts the faces at it by up to `w`: the volume
        // moves by at most w times their area (here one unit face).
        let moved = (volume(&r.points, &r.triangles) - volume(&p, &f)).abs();
        assert!(moved <= w, "{moved}");
        // The six corners off the chamfer are kept.
        for corner in [0, 1, 4, 5, 6, 9] {
            assert!(r.points.contains(&p[corner]), "lost corner {corner}");
        }
    }

    /// A flat 5 × 5 grid with unit spacing, each square split along its
    /// rising diagonal, the node at (3, 2) moved to (2.01, 2): the edge from
    /// it to the node at (2, 2) is a needle's short edge.
    const FREE: Rules = Rules {
        free: true,
        strips: false,
    };
    const STRICT: Rules = Rules {
        free: false,
        strips: false,
    };

    fn needle_grid() -> Mesh {
        let (mut pos, tris) = grid_sheet(0.0, 0);
        pos[13] = [2.01, 2.0, 0.0];
        mesh_of(pos, tris, 0.0)
    }

    /// A flat 5 × 5 grid at height `z`, unit spacing, each square split
    /// along its rising diagonal, its vertices numbered from `first`.
    fn grid_sheet(z: f64, first: u32) -> (Vec<Point3>, Vec<[u32; 3]>) {
        let id = |i: u32, j: u32| first + 5 * j + i;
        let pos: Vec<Point3> = (0..25)
            .map(|v| [(v % 5) as f64, (v / 5) as f64, z])
            .collect();
        let mut tris = Vec::new();
        for j in 0..4 {
            for i in 0..4 {
                tris.push([id(i, j), id(i + 1, j), id(i + 1, j + 1)]);
                tris.push([id(i, j), id(i + 1, j + 1), id(i, j + 1)]);
            }
        }
        (pos, tris)
    }

    /// A mesh of smooth vertices, with a crossing grid of `cell` (0: off).
    fn mesh_of(pos: Vec<Point3>, tris: Vec<[u32; 3]>, cell: f64) -> Mesh {
        let mut m = Mesh {
            kind: vec![Kind::Smooth; pos.len()],
            home: vec![0; pos.len()],
            alive: Vec::new(),
            origin: Vec::new(),
            vt: vec![Vec::new(); pos.len()],
            pos,
            tris: Vec::new(),
            feature: HashSet::new(),
            merged: 0,
            grid: Grid::new(cell),
        };
        for t in tris {
            m.push_tri(t, 0);
        }
        m
    }

    /// Two sheets 0.01 apart: moving a vertex of one through the other
    /// crosses it, moving it within its plane does not; nor does anything
    /// with the grid off.
    #[test]
    fn a_move_through_another_sheet_crosses() {
        let (mut pos, mut tris) = grid_sheet(0.0, 0);
        let (top, top_tris) = grid_sheet(0.01, 25);
        pos.extend(top);
        tris.extend(top_tris);
        for cell in [1.0, 0.3, 0.0] {
            let m = mesh_of(pos.clone(), tris.clone(), cell);
            let v = 12;
            let around = m.vt[v as usize].clone();
            let made: Vec<[u32; 3]> = around.iter().map(|&t| m.tris[t as usize]).collect();
            let moved = |to: Point3| {
                m.crosses(
                    &made,
                    &|w| if w == v { to } else { m.pos[w as usize] },
                    &around,
                )
            };
            assert_eq!(moved([2.0, 2.0, 0.02]), cell > 0.0, "cell {cell}");
            assert!(!moved([2.2, 1.9, 0.0]), "cell {cell}");
            assert!(!moved([2.0, 2.0, 0.005]), "cell {cell}");
        }
    }

    /// After collapses and flips the grid lists each live triangle in the
    /// cells its box overlaps, and no dead one.
    #[test]
    fn the_grid_follows_the_mesh() {
        let (mut pos, tris) = grid_sheet(0.0, 0);
        pos[13] = [2.01, 2.0, 0.0];
        let mut m = mesh_of(pos, tris, 0.5);
        assert!(try_collapse(&mut m, 12, 13, 1.0, 0.1, FREE));
        for (u, v) in m.edges() {
            if let Some(f) = flippable(&m, u, v) {
                flip(&mut m, &f);
            }
        }
        for t in 0..m.tris.len() as u32 {
            let listed: Vec<[i64; 3]> = m
                .grid
                .cells
                .iter()
                .filter(|(_, list)| list.contains(&t))
                .map(|(&c, _)| c)
                .collect();
            if !m.alive[t as usize] {
                assert!(listed.is_empty(), "dead triangle {t} listed");
                continue;
            }
            let b = bbox(m.tris[t as usize].map(|v| m.pos[v as usize]));
            let (lo, hi) = m.grid.range(b).unwrap();
            let count = (0..3).map(|k| hi[k] - lo[k] + 1).product::<i64>();
            assert_eq!(listed.len() as i64, count, "triangle {t}");
            assert!(
                listed
                    .iter()
                    .all(|c| (0..3).all(|k| lo[k] <= c[k] && c[k] <= hi[k]))
            );
        }
    }

    /// Collapsing the needle's short edge leaves an edge 1.42 long, over
    /// 4h/3 for h = 1: refused unless small collapses are free, when it
    /// moves the surface by less than `small`.
    #[test]
    fn a_needle_collapses_when_small_collapses_are_free() {
        let (x, y) = (12, 13);
        let mut m = needle_grid();
        assert!(!try_collapse(&mut m, x, y, 1.0, 0.1, STRICT));
        assert_eq!(m.vt[x as usize].len(), 6);
        // Not free when the edge is not small.
        assert!(!try_collapse(&mut m, x, y, 1.0, 0.005, FREE));
        assert!(try_collapse(&mut m, x, y, 1.0, 0.1, FREE));
        assert!(m.vt[x as usize].is_empty());
        assert_eq!(m.alive.iter().filter(|&&a| a).count(), 30);
        assert_eq!(m.merged, 0);
    }

    /// A flat fan with a cap: A = (0, 0), B = (2, 0) and M 0.001 above the
    /// middle of AB, so the triangle A B M is nearly the segment AB; C above
    /// it, D below, E and F beyond A and B. Vertices A, B, M, C, D, E, F are
    /// 0 to 6.
    fn cap_fan() -> Mesh {
        let pos = vec![
            [0.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [1.0, 0.001, 0.0],
            [1.0, 1.0, 0.0],
            [1.0, -1.0, 0.0],
            [-1.0, 0.0, 0.0],
            [3.0, 0.0, 0.0],
        ];
        let tris = vec![
            [0, 1, 2],
            [0, 2, 3],
            [2, 1, 3],
            [1, 0, 4],
            [5, 0, 3],
            [5, 4, 0],
            [1, 6, 3],
            [4, 6, 1],
        ];
        mesh_of(pos, tris, 0.0)
    }

    fn largest_angle(m: &Mesh) -> f64 {
        (0..m.tris.len())
            .filter(|&t| m.alive[t])
            .flat_map(|t| {
                let p = m.tris[t].map(|w| m.pos[w as usize]);
                (0..3).map(move |k| {
                    let (d0, d1) = (
                        unit(sub(p[(k + 1) % 3], p[k])),
                        unit(sub(p[(k + 2) % 3], p[k])),
                    );
                    libm::acos(dot(d0, d1).clamp(-1.0, 1.0)).to_degrees()
                })
            })
            .fold(0.0, f64::max)
    }

    /// The cap's long edge flips to M D, splitting the triangle below at M;
    /// not when M is further from AB than `small` of the size.
    #[test]
    fn a_cap_flips_away() {
        let mut m = cap_fan();
        assert!(largest_angle(&m) > 179.0);
        flip_caps(&mut m, &|_| 1.0, 0.0005);
        assert!(largest_angle(&m) > 179.0);
        flip_caps(&mut m, &|_| 1.0, 0.1);
        assert!(largest_angle(&m) < 170.0);
        assert!(m.neighbours(2).contains(&4));
        assert!(!m.neighbours(0).contains(&1));
        assert_eq!(m.merged, 0);
    }

    /// A cap on a feature line: the line then runs through the apex, and
    /// that counts as a merged small feature.
    #[test]
    fn a_cap_on_a_feature_line_moves_the_line_to_its_apex() {
        let mut m = cap_fan();
        m.feature.insert(key(0, 1));
        flip_caps(&mut m, &|_| 1.0, 0.1);
        assert!(largest_angle(&m) < 170.0);
        assert!(!m.feature.contains(&key(0, 1)));
        assert!(m.feature.contains(&key(0, 2)) && m.feature.contains(&key(2, 1)));
        assert_eq!(m.merged, 1);
    }

    /// A prism on a triangle with a corner of `degrees` at the z axis: walls
    /// `r` wide meeting at a sharp edge, `l` long.
    fn wedge(degrees: f64, r: f64, l: f64) -> (Vec<Point3>, Vec<[u32; 3]>) {
        let a = degrees.to_radians() / 2.0;
        let (c, s) = (r * libm::cos(a), r * libm::sin(a));
        let p = vec![
            [0.0, 0.0, 0.0],
            [c, -s, 0.0],
            [c, s, 0.0],
            [0.0, 0.0, l],
            [c, -s, l],
            [c, s, l],
        ];
        let f = vec![
            [0, 2, 1],
            [3, 4, 5],
            [0, 1, 4],
            [0, 4, 3],
            [1, 2, 5],
            [1, 5, 4],
            [2, 0, 3],
            [2, 3, 5],
        ];
        (p, f)
    }

    /// Along each sharp edge segment (the outward normals of its two
    /// triangles more than 120° apart), where each triangle's far vertex
    /// lies along the segment (0 at one end, 1 at the other).
    fn sharp_segments(r: &Remeshed) -> Vec<(f64, f64)> {
        let mut by_edge: HashMap<(u32, u32), Vec<(Point3, u32)>> = HashMap::new();
        for t in &r.triangles {
            let [a, b, c] = t.map(|v| r.points[v as usize]);
            let n = unit(normal(a, b, c));
            for k in 0..3 {
                by_edge
                    .entry(key(t[k], t[(k + 1) % 3]))
                    .or_default()
                    .push((n, t[(k + 2) % 3]));
            }
        }
        let mut out: Vec<((u32, u32), (f64, f64))> = by_edge
            .iter()
            .filter_map(|(&(u, v), around)| {
                let &[(n1, w1), (n2, w2)] = around.as_slice() else {
                    return None;
                };
                if dot(n1, n2) > -0.5 {
                    return None;
                }
                let (pu, pv) = (r.points[u as usize], r.points[v as usize]);
                let along = sub(pv, pu);
                let t = |w: u32| dot(sub(r.points[w as usize], pu), along) / dot(along, along);
                Some(((u, v), (t(w1), t(w2))))
            })
            .collect();
        out.sort_unstable_by_key(|x| x.0);
        out.into_iter().map(|x| x.1).collect()
    }

    /// Beside a sharp edge the far vertices of the two triangles on each
    /// segment never sit at opposite ends of it, where the cell on both
    /// walls would be twisted (`align_sharp_edges`).
    #[test]
    fn sharp_edges_are_not_twisted() {
        // Without the alignment 11, 5 and 3 of the 16 segments are twisted.
        for (degrees, r) in [(15.0, 1.0), (20.0, 0.6), (30.0, 0.4)] {
            let (p, f) = wedge(degrees, r, 2.3);
            let s = remesh(&p, &f, &[], &|_| 0.2, &RemeshParams::default()).unwrap();
            let sharp = sharp_segments(&s);
            assert!(
                sharp.len() >= 8,
                "{degrees}°: {} sharp segments",
                sharp.len()
            );
            for &(a, b) in &sharp {
                assert!((a - b).abs() <= 0.5, "{degrees}°: twisted {a} {b}");
            }
        }
    }

    #[test]
    fn group_boundaries_are_kept() {
        // A box split into two groups at its top face: the top's boundary
        // edges must stay edges of the result, and each triangle keeps the
        // group of its origin.
        let (p, f) = boxed([0.0; 3], [1.0; 3]);
        let groups: Vec<u32> = (0..12).map(|t| u32::from(t == 2 || t == 3)).collect();
        let r = remesh(&p, &f, &groups, &|_| 0.15, &RemeshParams::default()).unwrap();
        for (t, &o) in r.triangles.iter().zip(&r.origin) {
            let z: f64 = t.iter().map(|&v| r.points[v as usize][2]).sum::<f64>() / 3.0;
            let top = (z - 1.0).abs() < 1e-12;
            assert_eq!(groups[o as usize] == 1, top, "triangle {t:?} from {o}");
        }
    }

    /// A UV sphere, coordinates rounded to six decimals.
    fn sphere(segments: u32, rings: u32) -> (Vec<Point3>, Vec<[u32; 3]>) {
        let round = |x: f64| (x * 1e6).round() / 1e6;
        let mut p = vec![[0.0, 0.0, 1.0]];
        for i in 1..rings {
            let t = f64::from(i) / f64::from(rings) * std::f64::consts::PI;
            for j in 0..segments {
                let a = f64::from(j) / f64::from(segments) * std::f64::consts::TAU;
                p.push([
                    round(libm::sin(t) * libm::cos(a)),
                    round(libm::sin(t) * libm::sin(a)),
                    round(libm::cos(t)),
                ]);
            }
        }
        let south = p.len() as u32;
        p.push([0.0, 0.0, -1.0]);
        let ring = |i: u32, j: u32| 1 + i * segments + j % segments;
        let mut f = Vec::new();
        for j in 0..segments {
            f.push([0, ring(0, j), ring(0, j + 1)]);
            f.push([south, ring(rings - 2, j + 1), ring(rings - 2, j)]);
        }
        for i in 0..rings - 2 {
            for j in 0..segments {
                f.push([ring(i, j), ring(i + 1, j), ring(i + 1, j + 1)]);
                f.push([ring(i, j), ring(i + 1, j + 1), ring(i, j + 1)]);
            }
        }
        (p, f)
    }

    #[test]
    fn a_sphere_stays_on_its_surface() {
        let (p, f) = sphere(16, 10);
        let r = remesh(&p, &f, &[], &|_| 0.15, &RemeshParams::default()).unwrap();
        let v0 = volume(&p, &f);
        let v1 = volume(&r.points, &r.triangles);
        assert!((v1 - v0).abs() / v0 < 0.02, "{v0} -> {v1}");
        for q in &r.points {
            let d = norm(*q);
            assert!((0.95..=1.0 + 1e-6).contains(&d), "{q:?} off the sphere");
        }
        // Thin pole triangles are gone: the smallest angle is reasonable.
        let worst = r
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| r.points[v as usize]);
                let angle = |p: Point3, q: Point3, s: Point3| {
                    libm::acos(dot(unit(sub(q, p)), unit(sub(s, p))).clamp(-1.0, 1.0)).to_degrees()
                };
                angle(a, b, c).min(angle(b, c, a)).min(angle(c, a, b))
            })
            .fold(180.0, f64::min);
        assert!(worst > 15.0, "{worst}");
    }

    #[test]
    fn open_surfaces_are_refused() {
        let (p, mut f) = boxed([0.0; 3], [1.0; 3]);
        f.pop();
        assert!(matches!(
            remesh(&p, &f, &[], &|_| 0.2, &RemeshParams::default()),
            Err(RemeshError::Surface(_))
        ));
    }

    /// A strip 0.05 wide between two feature lines (y = 0 and y = 0.05)
    /// whose vertices sit half a spacing apart, so no vertex is near one
    /// across: a vertex of one line is snapped onto the other, no triangle
    /// turns over, and every vertex added lies on a line.
    #[test]
    fn a_strip_with_offset_sides_is_snapped_shut() {
        let w = 0.05;
        // Rows: d (y = -1, x = 0..3), a (y = 0, x = 0..3, the lower line),
        // b (y = w, x = 0.5..2.5, the upper line), c (y = 1, x = 0.5..2.5).
        let mut pos: Vec<Point3> = Vec::new();
        let d: Vec<u32> = (0..4)
            .map(|i| {
                pos.push([f64::from(i), -1.0, 0.0]);
                pos.len() as u32 - 1
            })
            .collect();
        let a: Vec<u32> = (0..4)
            .map(|i| {
                pos.push([f64::from(i), 0.0, 0.0]);
                pos.len() as u32 - 1
            })
            .collect();
        let b: Vec<u32> = (0..3)
            .map(|i| {
                pos.push([f64::from(i) + 0.5, w, 0.0]);
                pos.len() as u32 - 1
            })
            .collect();
        let c: Vec<u32> = (0..3)
            .map(|i| {
                pos.push([f64::from(i) + 0.5, 1.0, 0.0]);
                pos.len() as u32 - 1
            })
            .collect();
        let mut tris = Vec::new();
        for i in 0..3 {
            tris.push([d[i], d[i + 1], a[i + 1]]);
            tris.push([d[i], a[i + 1], a[i]]);
        }
        for i in 0..3 {
            tris.push([a[i], a[i + 1], b[i]]);
            if i < 2 {
                tris.push([a[i + 1], b[i + 1], b[i]]);
            }
        }
        for i in 0..2 {
            tris.push([b[i], b[i + 1], c[i + 1]]);
            tris.push([b[i], c[i + 1], c[i]]);
        }
        // The input: the same patch, its two lines as feature segments.
        let mut segments: Vec<(u32, u32)> = Vec::new();
        for i in 0..3 {
            segments.push((a[i], a[i + 1]));
        }
        for i in 0..2 {
            segments.push((b[i], b[i + 1]));
        }
        let mut vertex_segments = vec![Vec::new(); pos.len()];
        for (s, &(u, v)) in segments.iter().enumerate() {
            vertex_segments[u as usize].push(s as u32);
            vertex_segments[v as usize].push(s as u32);
        }
        let mut vertex_tris = vec![Vec::new(); pos.len()];
        for (t, tri) in tris.iter().enumerate() {
            for &v in tri {
                vertex_tris[v as usize].push(t as u32);
            }
        }
        let line: Vec<bool> = (0..pos.len())
            .map(|v| vertex_segments[v].len() == 2)
            .collect();
        let input = Input {
            points: &pos,
            triangles: &tris,
            normals: vec![[0.0, 0.0, 1.0]; tris.len()],
            bvh: Bvh::new(TriangleSoup::new(&pos, &tris).unwrap()),
            vertex_tris,
            segments: segments.clone(),
            vertex_segments: vertex_segments.clone(),
            line: line.clone(),
        };
        let mut m = mesh_of(pos.clone(), tris.clone(), 0.0);
        for (s, &(u, v)) in segments.iter().enumerate() {
            m.feature.insert(key(u, v));
            for x in [u, v] {
                m.kind[x as usize] = if line[x as usize] {
                    Kind::Feature
                } else {
                    Kind::Corner
                };
                m.home[x as usize] = s as u32;
            }
        }
        snap_strips(&mut m, &input, &|_| 1.0, &RemeshParams::default());
        let live: Vec<[u32; 3]> = (0..m.tris.len())
            .filter(|&t| m.alive[t])
            .map(|t| m.tris[t])
            .collect();
        // A line vertex between two others is gone, merged onto the other
        // line.
        assert!(
            [a[1], a[2], b[1]]
                .iter()
                .any(|&v| m.vt[v as usize].is_empty()),
            "nothing snapped"
        );
        assert!(m.merged >= 1);
        for t in &live {
            let [p0, p1, p2] = t.map(|v| m.pos[v as usize]);
            let n = normal(p0, p1, p2);
            assert!(n[2] > 0.0, "triangle {t:?} turned over or flat: {n:?}");
        }
        // Every vertex added lies on a line.
        for v in pos.len()..m.pos.len() {
            if !m.vt[v].is_empty() {
                let y = m.pos[v][1];
                assert!(
                    y.abs() < 1e-12 || (y - w).abs() < 1e-12,
                    "vertex {v} at {:?}",
                    m.pos[v]
                );
            }
        }
    }

    /// Two feature lines leave one corner 3° apart (the two walls of a thin
    /// slot): a vertex on the first, projected from near the second, stays
    /// on the first; it never jumps across past the corner.
    #[test]
    fn a_feature_vertex_stays_on_its_own_line() {
        let points = vec![
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [2.0, 0.0, 0.0],
            [1.0, 0.05, 0.0],
            [2.0, 0.1, 0.0],
        ];
        let triangles = vec![[0, 1, 3]];
        let segments = vec![(0, 1), (1, 2), (0, 3), (3, 4)];
        let mut vertex_segments = vec![Vec::new(); points.len()];
        for (s, &(a, b)) in segments.iter().enumerate() {
            vertex_segments[a as usize].push(s as u32);
            vertex_segments[b as usize].push(s as u32);
        }
        let input = Input {
            points: &points,
            triangles: &triangles,
            normals: vec![[0.0, 0.0, 1.0]],
            bvh: Bvh::new(TriangleSoup::new(&points, &triangles).unwrap()),
            vertex_tris: vec![vec![0], vec![0], Vec::new(), vec![0], Vec::new()],
            segments,
            vertex_segments,
            // Vertices 1 and 3 are on straight lines; 0 is a corner.
            line: vec![false, true, false, true, false],
        };
        let (q, s) = input.project_feature([1.5, 0.08, 0.0], &[1]);
        assert!(s <= 1, "jumped to segment {s}");
        assert!(distance_squared(q, [1.5, 0.0, 0.0]) < 1e-24, "{q:?}");
        // From the corner both lines are open.
        let (_, s) = input.project_feature([1.5, 0.08, 0.0], &[0, 2]);
        assert_eq!(s, 3);
    }
}
