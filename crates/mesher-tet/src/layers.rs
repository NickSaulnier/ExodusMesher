//! Boundary layers (Milestone 22): the directions prism columns grow in.
//!
//! The surface is closed and oriented out of the volume it bounds (as every
//! part's surface is), so layers grow along the faces' inward normals. Each
//! vertex of a wall face (a face that gets layers) gets one column, along a
//! *marching direction* that must see every wall face around it: lean less
//! than `max_lean_degrees` from each of their inward normals (the visibility
//! condition; a column that does not see a face would fold the prism on it).
//! The direction starts as the angle-weighted average of those normals; where
//! that does not see them all it is the *most visible* direction, the one
//! whose smallest dot with them is largest (the direction of the point of
//! their convex hull nearest the origin), and where even that leans too far
//! the vertex is a [`ColumnKind::Corner`], left for the heights stage to
//! split or stop. A few passes of smoothing then even the directions out
//! between neighbouring columns on smooth parts of the walls (a column whose
//! wall faces turn by more than `feature_degrees` keeps its direction, as a
//! feature corner does in remeshing), each pulled back towards its most
//! visible direction wherever smoothing would break the condition.
//!
//! A column on the border of the walls (its vertex also on faces without
//! layers) must stay on those faces, so that the layers' side faces lie on
//! the surface beside them: on one plane of them it is kept in that plane,
//! on two the line they share, on more (a curved neighbour) the plane of
//! their average normal, an approximation ([`ColumnKind::BorderCurved`]).
//! Which faces share a plane is decided by exact orientation.
//!
//! From the published descriptions of advancing-layer meshing (Löhner;
//! Garimella and Shephard; the most visible normal of Aubry and Löhner);
//! no mesher's code read. Deterministic.

use std::cmp::Reverse;
use std::collections::BinaryHeap;

use mesher_geom::bvh::{Bvh, Ray};
use mesher_geom::intersect::faces_intersect;
use mesher_geom::predicates::orient3d;
use mesher_geom::vec3::{add, cross, dot, norm, scale, sub};
use mesher_geom::{Aabb, Point3, Sign, TriangleSoup};

/// How a column's direction was found.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum ColumnKind {
    /// Inside the walls, the direction seeing every wall face around it.
    Interior,
    /// On the border of the walls, kept on the plane (or the line of two
    /// planes) of the faces without layers beside it.
    Border,
    /// On the border, beside faces without layers on more than two planes:
    /// kept on the plane of their average normal, so the layers' side faces
    /// only approximate them.
    BorderCurved,
    /// No allowed direction sees every wall face around the vertex within
    /// the lean limit: a sharp edge or corner the heights stage must split,
    /// or stop the layers at. The direction is the most visible one.
    Corner,
}

/// The parameters of [`marching_directions`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct DirectionParams {
    /// The largest angle a column may make with the inward normal of a wall
    /// face around it, degrees (below 90: at 90 the prism on that face is
    /// flat).
    pub max_lean_degrees: f64,
    /// Columns whose wall faces turn by more than this many degrees (any
    /// two of their inward normals) are at a feature and keep their
    /// direction through smoothing.
    pub feature_degrees: f64,
    /// Smoothing passes over the directions.
    pub smoothing_passes: usize,
    /// How far each pass moves a direction towards its neighbours' average
    /// (0 to 1).
    pub smoothing_weight: f64,
}

impl Default for DirectionParams {
    fn default() -> DirectionParams {
        DirectionParams {
            max_lean_degrees: 80.0,
            feature_degrees: 40.0,
            smoothing_passes: 10,
            smoothing_weight: 0.5,
        }
    }
}

/// The columns of a surface's walls.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Columns {
    /// The wall vertices, ascending: one column each.
    pub vertices: Vec<u32>,
    /// Each column's unit direction into the volume.
    pub directions: Vec<Point3>,
    pub kinds: Vec<ColumnKind>,
    /// Each column's visibility: the smallest dot of its direction with the
    /// inward unit normals of the wall faces around it (the cosine of its
    /// largest lean).
    pub visibility: Vec<f64>,
}

impl Columns {
    /// The largest lean of any column from a wall face it grows from,
    /// degrees (0 with no columns).
    #[must_use]
    pub fn worst_lean_degrees(&self) -> f64 {
        self.visibility
            .iter()
            .map(|&v| libm::acos(v.clamp(-1.0, 1.0)).to_degrees())
            .fold(0.0, f64::max)
    }

    /// How many columns are of `kind`.
    #[must_use]
    pub fn count(&self, kind: ColumnKind) -> usize {
        self.kinds.iter().filter(|&&k| k == kind).count()
    }
}

fn unit(v: Point3) -> Option<Point3> {
    let n = norm(v);
    (n > 0.0 && n.is_finite()).then(|| scale(v, 1.0 / n))
}

/// The direction `d` maximizing the smallest `d · n` over `normals` (unit
/// vectors), and that smallest dot: the direction of the point of their
/// convex hull nearest the origin (projected-gradient descent on the
/// simplex of weights, deterministic). `None` when that point is the
/// origin, so no direction sees them all.
#[must_use]
pub fn most_visible(normals: &[Point3]) -> Option<(Point3, f64)> {
    let k = normals.len();
    if k == 0 {
        return None;
    }
    let mut w = vec![1.0 / k as f64; k];
    let point = |w: &[f64]| {
        normals
            .iter()
            .zip(w)
            .fold([0.0; 3], |p, (&n, &x)| add(p, scale(n, x)))
    };
    // Minimize |sum w_i n_i|^2 on the simplex. The gradient is
    // 2 (n_i . p); step 1/2 suits unit vectors (the Hessian's largest
    // eigenvalue is at most 2k, but the projection keeps it stable).
    let step = 0.5 / k as f64;
    for _ in 0..2000 {
        let p = point(&w);
        let mut next: Vec<f64> = w
            .iter()
            .zip(normals)
            .map(|(&x, &n)| x - step * 2.0 * dot(n, p))
            .collect();
        project_to_simplex(&mut next);
        let moved = next
            .iter()
            .zip(&w)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0, f64::max);
        w = next;
        if moved < 1e-15 {
            break;
        }
    }
    let d = unit(point(&w))?;
    let worst = normals
        .iter()
        .map(|&n| dot(n, d))
        .fold(f64::INFINITY, f64::min);
    (worst > 0.0).then_some((d, worst))
}

/// Project `v` onto the unit simplex (non-negative, summing to 1), by
/// sorting (Held, Wolfe and Crowder).
fn project_to_simplex(v: &mut [f64]) {
    let mut sorted = v.to_vec();
    sorted.sort_by(|a, b| b.total_cmp(a));
    let mut sum = 0.0;
    let mut theta = 0.0;
    for (i, &s) in sorted.iter().enumerate() {
        sum += s;
        let t = (sum - 1.0) / (i + 1) as f64;
        if s - t > 0.0 {
            theta = t;
        }
    }
    for x in v.iter_mut() {
        *x = (*x - theta).max(0.0);
    }
}

/// The constraint on a border column: the subspace its direction must stay
/// in.
#[derive(Debug, Clone, Copy, PartialEq)]
enum Constraint {
    Free,
    /// Perpendicular to this unit normal.
    Plane(Point3),
    /// Along this unit line (either way).
    Line(Point3),
}

impl Constraint {
    fn apply(self, d: Point3) -> Option<Point3> {
        match self {
            Constraint::Free => unit(d),
            Constraint::Plane(n) => unit(sub(d, scale(n, dot(d, n)))),
            Constraint::Line(l) => {
                let s = dot(d, l);
                unit(scale(l, if s < 0.0 { -1.0 } else { 1.0 }))
            }
        }
    }
}

/// The most visible direction within a constraint.
fn most_visible_in(normals: &[Point3], c: Constraint) -> Option<(Point3, f64)> {
    let worst = |d: Point3| {
        normals
            .iter()
            .map(|&n| dot(n, d))
            .fold(f64::INFINITY, f64::min)
    };
    match c {
        Constraint::Free => most_visible(normals),
        Constraint::Plane(p) => {
            // The best direction in the plane: the most visible of the
            // normals projected into it, which sees each as well as the
            // normal itself does (d is in the plane).
            let projected: Vec<Point3> = normals.iter().filter_map(|&n| c.apply(n)).collect();
            let (d, _) = most_visible(&projected)?;
            let d = unit(sub(d, scale(p, dot(d, p))))?;
            let w = worst(d);
            (w > 0.0).then_some((d, w))
        }
        Constraint::Line(l) => {
            let (a, b) = (worst(l), worst(scale(l, -1.0)));
            let (d, w) = if a >= b { (l, a) } else { (scale(l, -1.0), b) };
            (w > 0.0).then_some((d, w))
        }
    }
}

/// The marching directions of the columns on the wall faces of a closed
/// surface oriented out of its volume (`wall[t]` for each triangle).
#[must_use]
pub fn marching_directions(
    points: &[Point3],
    triangles: &[[u32; 3]],
    wall: &[bool],
    params: &DirectionParams,
) -> Columns {
    let np = points.len();
    let is_wall = |t: usize| wall.get(t).copied().unwrap_or(false);
    // Inward unit normals; None for a degenerate face.
    let inward: Vec<Option<Point3>> = triangles
        .iter()
        .map(|t| {
            let [a, b, c] = t.map(|v| points[v as usize]);
            unit(cross(sub(c, a), sub(b, a)))
        })
        .collect();
    // Faces around each vertex.
    let mut start = vec![0usize; np + 1];
    for t in triangles {
        for &v in t {
            if let Some(s) = start.get_mut(v as usize + 1) {
                *s += 1;
            }
        }
    }
    for i in 0..np {
        start[i + 1] += start[i];
    }
    let mut fill = start.clone();
    let mut around = vec![0u32; start[np]];
    for (f, t) in triangles.iter().enumerate() {
        for &v in t {
            if let Some(slot) = fill.get_mut(v as usize) {
                around[*slot] = f as u32;
                *slot += 1;
            }
        }
    }
    let faces_of = |v: usize| &around[start[v]..start[v + 1]];

    let mut vertices: Vec<u32> = (0..np as u32)
        .filter(|&v| faces_of(v as usize).iter().any(|&f| is_wall(f as usize)))
        .collect();
    vertices.sort_unstable();
    let index_of = |v: u32| vertices.binary_search(&v).ok();
    let min_visibility = libm::cos(params.max_lean_degrees.to_radians());

    let mut directions = Vec::with_capacity(vertices.len());
    let mut kinds = Vec::with_capacity(vertices.len());
    let mut constraints = Vec::with_capacity(vertices.len());
    let mut targets = Vec::with_capacity(vertices.len());
    let mut wall_normals: Vec<Vec<Point3>> = Vec::with_capacity(vertices.len());
    for &v in &vertices {
        let vi = v as usize;
        let mut normals = Vec::new();
        let mut weighted = [0.0; 3];
        let mut others: Vec<usize> = Vec::new();
        for &f in faces_of(vi) {
            let f = f as usize;
            let Some(n) = inward[f] else { continue };
            if is_wall(f) {
                normals.push(n);
                weighted = add(weighted, scale(n, corner_angle(points, triangles[f], v)));
            } else {
                others.push(f);
            }
        }
        let constraint = border_constraint(points, triangles, &inward, &others, v);
        let curved = matches!(constraint, Some((_, true)));
        let constraint = constraint.map_or(Constraint::Free, |(c, _)| c);
        let best = most_visible_in(&normals, constraint);
        let start_dir = constraint.apply(weighted).filter(|&d| {
            normals
                .iter()
                .all(|&n| dot(n, d) >= min_visibility.min(best.map_or(0.0, |b| b.1)))
        });
        let (d, kind) = match (start_dir, best) {
            (_, Some((m, w))) if w < min_visibility => (m, ColumnKind::Corner),
            (Some(d), _) => (d, border_kind(constraint, curved)),
            (None, Some((m, _))) => (m, border_kind(constraint, curved)),
            (None, None) => (
                constraint.apply(weighted).unwrap_or([0.0, 0.0, 0.0]),
                ColumnKind::Corner,
            ),
        };
        directions.push(d);
        kinds.push(kind);
        constraints.push(constraint);
        targets.push(best.map(|b| b.0));
        wall_normals.push(normals);
    }

    // Neighbouring columns: the other vertices of their wall faces.
    let neighbours: Vec<Vec<usize>> = vertices
        .iter()
        .map(|&v| {
            let mut n: Vec<usize> = faces_of(v as usize)
                .iter()
                .filter(|&&f| is_wall(f as usize))
                .flat_map(|&f| triangles[f as usize])
                .filter(|&u| u != v)
                .filter_map(index_of)
                .collect();
            n.sort_unstable();
            n.dedup();
            n
        })
        .collect();

    // Smoothing: each pass from the previous pass's directions (Jacobi), so
    // the result does not depend on the order.
    let w = params.smoothing_weight.clamp(0.0, 1.0);
    let feature = libm::cos(params.feature_degrees.to_radians());
    let fixed: Vec<bool> = (0..vertices.len())
        .map(|i| {
            let n = &wall_normals[i];
            kinds[i] == ColumnKind::Corner
                || matches!(constraints[i], Constraint::Line(_))
                || n.iter()
                    .enumerate()
                    .any(|(a, &x)| n[a + 1..].iter().any(|&y| dot(x, y) < feature))
        })
        .collect();
    for _ in 0..params.smoothing_passes {
        let before = directions.clone();
        for i in 0..vertices.len() {
            if fixed[i] {
                continue;
            }
            let avg = neighbours[i]
                .iter()
                .fold([0.0; 3], |s, &j| add(s, before[j]));
            let Some(avg) = unit(avg) else { continue };
            let Some(mut d) = constraints[i].apply(add(scale(before[i], 1.0 - w), scale(avg, w)))
            else {
                continue;
            };
            let normals = &wall_normals[i];
            let sees = |d: Point3| normals.iter().all(|&n| dot(n, d) >= min_visibility);
            if !sees(d) {
                // Back towards the most visible direction, by bisection on
                // the blend, until the condition holds.
                let Some(m) = targets[i] else { continue };
                let (mut lo, mut hi) = (0.0f64, 1.0f64);
                for _ in 0..40 {
                    let t = 0.5 * (lo + hi);
                    let blend = constraints[i].apply(add(scale(d, 1.0 - t), scale(m, t)));
                    if blend.is_some_and(sees) {
                        hi = t;
                    } else {
                        lo = t;
                    }
                }
                match constraints[i].apply(add(scale(d, 1.0 - hi), scale(m, hi))) {
                    Some(b) if sees(b) => d = b,
                    _ => d = before[i],
                }
            }
            directions[i] = d;
        }
    }

    let visibility = directions
        .iter()
        .zip(&wall_normals)
        .map(|(&d, normals)| normals.iter().map(|&n| dot(n, d)).fold(1.0, f64::min))
        .collect();
    Columns {
        vertices,
        directions,
        kinds,
        visibility,
    }
}

fn border_kind(c: Constraint, curved: bool) -> ColumnKind {
    match (c, curved) {
        (Constraint::Free, _) => ColumnKind::Interior,
        (_, true) => ColumnKind::BorderCurved,
        _ => ColumnKind::Border,
    }
}

/// The angle of triangle `t` at its vertex `v`, radians.
fn corner_angle(points: &[Point3], t: [u32; 3], v: u32) -> f64 {
    let k = t.iter().position(|&u| u == v).unwrap_or(0);
    let p = points[t[k] as usize];
    let a = sub(points[t[(k + 1) % 3] as usize], p);
    let b = sub(points[t[(k + 2) % 3] as usize], p);
    let (na, nb) = (norm(a), norm(b));
    if na > 0.0 && nb > 0.0 {
        libm::acos((dot(a, b) / (na * nb)).clamp(-1.0, 1.0))
    } else {
        0.0
    }
}

/// The constraint on a column at `v` from the faces `others` (without
/// layers) around it, and whether it only approximates them (more than two
/// planes). `None` when there are none.
fn border_constraint(
    points: &[Point3],
    triangles: &[[u32; 3]],
    inward: &[Option<Point3>],
    others: &[usize],
    v: u32,
) -> Option<(Constraint, bool)> {
    // Group the faces by plane, exactly: a face is on a plane when its three
    // vertices are coplanar with the plane's first face.
    let mut planes: Vec<(usize, Point3)> = Vec::new();
    let mut average = [0.0; 3];
    for &f in others {
        let Some(n) = inward[f] else { continue };
        average = add(average, scale(n, corner_angle(points, triangles[f], v)));
        let on = |g: usize| {
            let [a, b, c] = triangles[g].map(|u| points[u as usize]);
            triangles[f]
                .iter()
                .all(|&u| orient3d(a, b, c, points[u as usize]) == Sign::Zero)
        };
        if !planes.iter().any(|&(g, _)| on(g)) {
            planes.push((f, n));
        }
    }
    match planes.as_slice() {
        [] => None,
        [(_, n)] => Some((Constraint::Plane(*n), false)),
        [(_, a), (_, b)] => unit(cross(*a, *b)).map(|l| (Constraint::Line(l), false)),
        _ => unit(average).map(|n| (Constraint::Plane(n), true)),
    }
}

/// Why a column is shorter than asked.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Reduction {
    /// As tall as asked.
    None,
    /// The surface facing it along its direction, without layers, is near:
    /// it takes at most `free_fraction` of the distance.
    Gap,
    /// The surface facing it has layers too: it takes at most
    /// `gap_fraction` of the distance, leaving room for those and the core.
    FacingLayers,
    /// Its columns converge (a concave region): an edge to a neighbouring
    /// column would shrink below `min_edge_ratio` of its length.
    Converging,
    /// No direction sees its wall faces (a [`ColumnKind::Corner`]): no
    /// layers.
    Corner,
    /// A neighbouring column's reduction, spread so that heights change by
    /// at most `slope` times the distance between columns.
    Neighbour,
    /// A border column, lowered so that the faces without layers beside it,
    /// whose vertex it lifts to its top (Milestone 23), stay well shaped: it
    /// rises at most `border_fraction` of the way to the opposite edge of
    /// each of them.
    Border,
}

impl Reduction {
    /// The name in records.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Reduction::None => "none",
            Reduction::Gap => "gap",
            Reduction::FacingLayers => "facing_layers",
            Reduction::Converging => "converging",
            Reduction::Corner => "corner",
            Reduction::Neighbour => "neighbour",
            Reduction::Border => "border",
        }
    }
}

/// The parameters of [`column_heights`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeightParams {
    /// The share of the distance to a facing surface with layers a column
    /// may take (below a half, so both sides and the core fit). A quarter,
    /// so that the core keeps half the gap: the surface there is sized to
    /// the gap, and a core thinner than its faces are wide is flat tets
    /// (measured Nov 29, 2026: at 0.4, a thin CAD part's core had 11,022
    /// faces over 70° of non-orthogonality; at 0.25, 4).
    pub gap_fraction: f64,
    /// The share of the distance to a facing surface without layers.
    pub free_fraction: f64,
    /// The shortest an edge between two columns may become, at the top of
    /// the layers, as a share of its length at the wall.
    pub min_edge_ratio: f64,
    /// The largest difference between neighbouring columns' heights, per
    /// unit of distance between them.
    pub slope: f64,
    /// The share of the way to the opposite edge of each face without
    /// layers beside it a border column may rise (its top replaces its
    /// vertex in those faces, for the core's surface).
    pub border_fraction: f64,
}

impl Default for HeightParams {
    fn default() -> HeightParams {
        HeightParams {
            gap_fraction: 0.25,
            free_fraction: 0.8,
            min_edge_ratio: 0.5,
            slope: 0.5,
            border_fraction: 0.3,
        }
    }
}

/// Each column's total layer height: asked and given, and why given is
/// less.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Heights {
    pub asked: Vec<f64>,
    pub given: Vec<f64>,
    pub reductions: Vec<Reduction>,
}

impl Heights {
    /// The columns given less than asked.
    #[must_use]
    pub fn reduced(&self) -> usize {
        self.reductions
            .iter()
            .filter(|&&r| r != Reduction::None)
            .count()
    }

    /// The smallest share of its asked height any column is given (1 with
    /// none reduced).
    #[must_use]
    pub fn smallest_ratio(&self) -> f64 {
        self.asked
            .iter()
            .zip(&self.given)
            .filter(|&(&a, _)| a > 0.0)
            .map(|(&a, &g)| g / a)
            .fold(1.0, f64::min)
    }
}

/// The height along `d` from `p` to the first face of `bvh` met from
/// inside (its outward normal along `d`), and that face; faces met from
/// outside are passed (a few at most).
fn facing(
    bvh: &Bvh<'_>,
    outward: &[Option<Point3>],
    p: Point3,
    d: Point3,
    step: f64,
) -> Option<(f64, u32)> {
    let mut travelled = step;
    let mut origin = add(p, scale(d, step));
    for _ in 0..8 {
        let hit = bvh.ray_cast(&Ray { origin, dir: d })?;
        if outward
            .get(hit.triangle as usize)
            .copied()
            .flatten()
            .is_some_and(|n| dot(n, d) > 0.0)
        {
            return Some((travelled + hit.t, hit.triangle));
        }
        travelled += hit.t + step;
        origin = add(origin, scale(d, hit.t + step));
    }
    None
}

/// The largest height at which the edge `e` between two columns whose
/// directions differ by `delta` (the second's less the first's) is still at
/// least `q` times as long, both grown by the same height; infinite when it
/// never gets that short.
fn converging_limit(e: Point3, delta: Point3, q: f64) -> f64 {
    // |e + h delta|^2 = q^2 |e|^2: a h^2 + 2 b h + c = 0.
    let a = dot(delta, delta);
    let b = dot(e, delta);
    let c = (1.0 - q * q) * dot(e, e);
    if a <= 0.0 || b >= 0.0 {
        return f64::INFINITY;
    }
    let disc = b * b - a * c;
    if disc < 0.0 {
        return f64::INFINITY;
    }
    let h = (-b - disc.sqrt()) / a;
    if h > 0.0 { h } else { f64::INFINITY }
}

/// How far `u` may move along `d` before the triangle `(u, p, q)` turns
/// over: the distance, along `d` projected into its plane, to the line
/// through `p` and `q`; `None` when `d` does not approach it.
fn border_limit(u: Point3, p: Point3, q: Point3, d: Point3) -> Option<f64> {
    let n = unit(cross(sub(p, u), sub(q, u)))?;
    let e = sub(q, p);
    let mut m = unit(cross(n, e))?;
    if dot(m, sub(u, p)) < 0.0 {
        m = scale(m, -1.0);
    }
    let distance = dot(m, sub(u, p));
    let speed = -dot(d, m);
    (speed > 1e-12 && distance > 0.0).then(|| distance / speed)
}

/// Lower column `i`'s height to `h`, for `why`, if that is lower.
fn lower(i: usize, h: f64, why: Reduction, given: &mut [f64], reductions: &mut [Reduction]) {
    if h < given[i] {
        given[i] = h.max(0.0);
        reductions[i] = why;
    }
}

/// Each column's total layer height: `asked` (per column, in the order of
/// `columns.vertices`), reduced where it does not fit. A corner gets none;
/// a column facing the surface along its direction (a ray on the surface,
/// the first face met from inside) takes at most `gap_fraction` of the
/// distance when that face has layers, `free_fraction` when not; columns
/// that converge stop before an edge between them shrinks below
/// `min_edge_ratio`; a border column rises at most `border_fraction` of the
/// way to the opposite edge of each face without layers around its vertex
/// (along its direction, in that face's plane); and the reductions spread
/// to the neighbours, so that
/// heights change by at most `slope` times the distance between columns
/// (shortest first, deterministic).
#[must_use]
pub fn column_heights(
    points: &[Point3],
    triangles: &[[u32; 3]],
    wall: &[bool],
    columns: &Columns,
    asked: &[f64],
    params: &HeightParams,
) -> Heights {
    let n = columns.vertices.len();
    let asked: Vec<f64> = (0..n)
        .map(|i| asked.get(i).copied().unwrap_or(0.0).max(0.0))
        .collect();
    let mut given = asked.clone();
    let mut reductions = vec![Reduction::None; n];
    for (i, &kind) in columns.kinds.iter().enumerate().take(n) {
        if kind == ColumnKind::Corner {
            lower(i, 0.0, Reduction::Corner, &mut given, &mut reductions);
        }
    }

    // The facing surface.
    let is_wall = |t: usize| wall.get(t).copied().unwrap_or(false);
    if let Ok(soup) = TriangleSoup::new(points, triangles) {
        let outward: Vec<Option<Point3>> = triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|v| points[v as usize]);
                unit(cross(sub(b, a), sub(c, a)))
            })
            .collect();
        let bvh = Bvh::new(soup);
        let step = 1e-9 * Aabb::of_points(points).diagonal();
        for i in 0..n {
            if given[i] <= 0.0 {
                continue;
            }
            let p = points[columns.vertices[i] as usize];
            if let Some((t, face)) = facing(&bvh, &outward, p, columns.directions[i], step) {
                let (share, why) = if is_wall(face as usize) {
                    (params.gap_fraction, Reduction::FacingLayers)
                } else {
                    (params.free_fraction, Reduction::Gap)
                };
                lower(i, share * t, why, &mut given, &mut reductions);
            }
        }
    }

    // Wall edges between columns: converging limits, and the neighbours for
    // spreading.
    let index_of = |v: u32| columns.vertices.binary_search(&v).ok();
    let mut edges: Vec<(usize, usize)> = Vec::new();
    for (t, tri) in triangles.iter().enumerate() {
        if !is_wall(t) {
            continue;
        }
        for k in 0..3 {
            if let (Some(a), Some(b)) = (index_of(tri[k]), index_of(tri[(k + 1) % 3])) {
                edges.push((a.min(b), a.max(b)));
            }
        }
    }
    edges.sort_unstable();
    edges.dedup();
    let point = |i: usize| points[columns.vertices[i] as usize];
    for &(a, b) in &edges {
        if columns.kinds[a] == ColumnKind::Corner || columns.kinds[b] == ColumnKind::Corner {
            continue;
        }
        let e = sub(point(b), point(a));
        let delta = sub(columns.directions[b], columns.directions[a]);
        let h = converging_limit(e, delta, params.min_edge_ratio);
        lower(a, h, Reduction::Converging, &mut given, &mut reductions);
        lower(b, h, Reduction::Converging, &mut given, &mut reductions);
    }

    // Border columns: the faces without layers around them, whose vertex
    // each lifts to its top, keep their shape.
    for (t, tri) in triangles.iter().enumerate() {
        if is_wall(t) {
            continue;
        }
        for k in 0..3 {
            let Some(i) = index_of(tri[k]) else { continue };
            if given[i] <= 0.0 {
                continue;
            }
            let [u, p, q] =
                [tri[k], tri[(k + 1) % 3], tri[(k + 2) % 3]].map(|v| points[v as usize]);
            if let Some(h) = border_limit(u, p, q, columns.directions[i]) {
                let h = params.border_fraction * h;
                lower(i, h, Reduction::Border, &mut given, &mut reductions);
            }
        }
    }

    // Spread, shortest first: no column more than `slope` times the
    // distance above a neighbour.
    let mut adjacent: Vec<Vec<(usize, f64)>> = vec![Vec::new(); n];
    for &(a, b) in &edges {
        let l = norm(sub(point(b), point(a)));
        adjacent[a].push((b, l));
        adjacent[b].push((a, l));
    }
    // Non-negative heights order as their bits do.
    let key = |h: f64| h.to_bits();
    let mut heap: BinaryHeap<Reverse<(u64, usize)>> =
        (0..n).map(|i| Reverse((key(given[i]), i))).collect();
    while let Some(Reverse((k, i))) = heap.pop() {
        if k != key(given[i]) {
            continue;
        }
        for &(j, l) in &adjacent[i] {
            let h = given[i] + params.slope * l;
            if h < given[j] {
                given[j] = h;
                reductions[j] = Reduction::Neighbour;
                heap.push(Reverse((key(h), j)));
            }
        }
    }
    Heights {
        asked,
        given,
        reductions,
    }
}

/// Why a face's layers stop below what its columns allow.
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum Stop {
    /// The prism would not be valid: a corner of it inverted or flat (by
    /// exact orientation).
    Invalid,
    /// The prism's top or its columns would cross the surface.
    Surface,
    /// The prism's top would cross a layer already built, or another of its
    /// own layer.
    Front,
}

impl Stop {
    /// The name in records.
    #[must_use]
    pub fn as_str(self) -> &'static str {
        match self {
            Stop::Invalid => "invalid_prism",
            Stop::Surface => "crosses_surface",
            Stop::Front => "crosses_layers",
        }
    }
}

/// A column's layers: how many, and each one's height over the one below.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ColumnSpec {
    pub layers: u32,
    pub growth: f64,
}

/// The prism layers grown from a surface's walls.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct Layers {
    /// The surface's points, then each column's points above its wall
    /// vertex, layer by layer.
    pub points: Vec<Point3>,
    /// Each prism's bottom (as its wall face, oriented out of the volume)
    /// and then its top, over the same columns.
    pub prisms: Vec<[u32; 6]>,
    /// Each prism's wall face and layer (1 at the wall).
    pub prism_face: Vec<u32>,
    pub prism_layer: Vec<u32>,
    /// Per triangle, the layers its columns allow (the fewest of its three)
    /// and the layers built; 0 for faces without layers.
    pub face_allowed: Vec<u32>,
    pub face_built: Vec<u32>,
    /// The faces stopped below what their columns allow: the face, the
    /// first layer refused, and why.
    pub stops: Vec<(u32, u32, Stop)>,
    /// The columns' wall vertices (ascending), each one's first point above
    /// the wall in `points` (none without layers) and its layers.
    pub column_vertices: Vec<u32>,
    pub column_first: Vec<Option<u32>>,
    pub column_layers: Vec<u32>,
}

impl Layers {
    /// The point of column `c` at layer `k` (0 at the wall), as an index
    /// into `points`, given the columns' first points.
    fn id(vertex: u32, offset: Option<u32>, k: u32) -> u32 {
        match (k, offset) {
            (0, _) | (_, None) => vertex,
            (k, Some(o)) => o + k - 1,
        }
    }

    /// The point at layer `k` (0: the vertex itself) of the column over
    /// vertex `v`, as an index into `points`: `None` when `v` has no column
    /// with that many layers (for `k` above 0).
    #[must_use]
    pub fn point(&self, v: u32, k: u32) -> Option<u32> {
        if k == 0 {
            return Some(v);
        }
        let c = self.column_vertices.binary_search(&v).ok()?;
        let first = self.column_first.get(c).copied().flatten()?;
        (k <= self.column_layers.get(c).copied().unwrap_or(0)).then(|| first + k - 1)
    }

    /// The layers of the column over vertex `v` (0 without one).
    #[must_use]
    pub fn layers_at(&self, v: u32) -> u32 {
        self.column_vertices
            .binary_search(&v)
            .ok()
            .and_then(|c| self.column_layers.get(c).copied())
            .unwrap_or(0)
    }
}

/// Whether a prism (`bottom` oriented out of the volume, `top` above it on
/// the same columns) is valid: its six corners positively oriented, by
/// exact orientation (each bottom corner's edges to its two neighbours and
/// up its column, and each top corner's likewise, down).
fn prism_valid(p: &[Point3], bottom: [u32; 3], top: [u32; 3]) -> bool {
    let at = |i: u32| p[i as usize];
    let [a, b, c] = bottom.map(at);
    let [x, y, z] = top.map(at);
    // Above the bottom means against its outward normal: negative.
    let below = |q: Point3| orient3d(a, b, c, q) == Sign::Negative;
    let corners_down = [(b, c, a, y), (c, a, b, z)]
        .iter()
        .all(|&(u, v, w, t)| orient3d(u, v, w, t) == Sign::Negative);
    // The bottom corners below the top, on its outward side: positive.
    let above = |q: Point3| orient3d(x, y, z, q) == Sign::Positive;
    let corners_up = [(y, z, x, b), (z, x, y, c)]
        .iter()
        .all(|&(u, v, w, t)| orient3d(u, v, w, t) == Sign::Positive);
    below(x) && corners_down && above(a) && corners_up
}

/// The prism layers on the wall faces (`wall[t]`) of a closed surface
/// oriented out of its volume, along `columns` (from
/// [`marching_directions`]) to the heights `heights` (from
/// [`column_heights`]), each column's layers as `specs` says (in the order
/// of `columns.vertices`; a column given no height has none). A face gets
/// prisms up to the layers all three of its columns have; each layer is
/// built over every face that allows it, and a prism that is not valid, or
/// whose top crosses a layer built before or another of its own layer, or
/// whose top or columns cross the surface, stops its face at the layer
/// below (exact tests on the f64 points); the layer is checked again until
/// none does. A border column slides along the surface beside the walls
/// by design, so the surface faces it lies in (exactly coplanar with its
/// segment) are not tested against it or the tops it holds up; and a
/// first-layer column's foot touches the faces around its vertex.
/// Deterministic.
#[must_use]
pub fn build_layers(
    points: &[Point3],
    triangles: &[[u32; 3]],
    wall: &[bool],
    columns: &Columns,
    heights: &Heights,
    specs: &[ColumnSpec],
) -> Layers {
    let nc = columns.vertices.len();
    let is_wall = |t: usize| wall.get(t).copied().unwrap_or(false);
    // Each column's layers, and its points.
    let mut all = points.to_vec();
    let mut offset: Vec<Option<u32>> = vec![None; nc];
    let mut count = vec![0u32; nc];
    for i in 0..nc {
        let spec = specs.get(i).copied().unwrap_or(ColumnSpec {
            layers: 0,
            growth: 1.0,
        });
        let total = heights.given.get(i).copied().unwrap_or(0.0);
        if spec.layers == 0 || !(total > 0.0 && total.is_finite()) {
            continue;
        }
        let n = spec.layers;
        let g = spec.growth;
        let fraction = |k: u32| {
            if g == 1.0 {
                f64::from(k) / f64::from(n)
            } else {
                (libm::pow(g, f64::from(k)) - 1.0) / (libm::pow(g, f64::from(n)) - 1.0)
            }
        };
        let base = all[columns.vertices[i] as usize];
        offset[i] = Some(all.len() as u32);
        count[i] = n;
        for k in 1..=n {
            all.push(add(base, scale(columns.directions[i], total * fraction(k))));
        }
    }
    let col = |v: u32| columns.vertices.binary_search(&v).ok();
    let interior: Vec<bool> = columns
        .kinds
        .iter()
        .map(|&k| k == ColumnKind::Interior)
        .collect();

    // Per wall face: its columns and the layers they allow.
    let mut face_allowed = vec![0u32; triangles.len()];
    let mut face_cols: Vec<Option<[usize; 3]>> = vec![None; triangles.len()];
    for (f, tri) in triangles.iter().enumerate() {
        if !is_wall(f) {
            continue;
        }
        if let (Some(a), Some(b), Some(c)) = (col(tri[0]), col(tri[1]), col(tri[2])) {
            face_cols[f] = Some([a, b, c]);
            face_allowed[f] = count[a].min(count[b]).min(count[c]);
        }
    }
    let mut alive = face_allowed.clone();
    let top_of = |f: usize, k: u32, cols: [usize; 3]| -> [u32; 3] {
        let tri = triangles[f];
        [0, 1, 2].map(|j| Layers::id(tri[j], offset[cols[j]], k))
    };

    let surface = TriangleSoup::new(&all, triangles).ok().map(Bvh::new);
    let mut stops: Vec<(u32, u32, Stop)> = Vec::new();
    let mut prisms = Vec::new();
    let mut prism_face = Vec::new();
    let mut prism_layer = Vec::new();
    let mut tops_so_far: Vec<[u32; 3]> = Vec::new();
    let max_layers = alive.iter().copied().max().unwrap_or(0);
    for k in 1..=max_layers {
        loop {
            let faces: Vec<usize> = (0..triangles.len()).filter(|&f| alive[f] >= k).collect();
            let mut bad: Vec<(usize, Stop)> = Vec::new();
            let mut tops = Vec::with_capacity(faces.len());
            for &f in &faces {
                let Some(cols) = face_cols[f] else { continue };
                let bottom = top_of(f, k - 1, cols);
                let top = top_of(f, k, cols);
                if !prism_valid(&all, bottom, top) {
                    bad.push((f, Stop::Invalid));
                }
                tops.push((f, top));
            }
            // The new tops against each other and the tops built before.
            // This layer's column segments, each with a face it holds up.
            let mut segments: Vec<(usize, [u32; 3])> = Vec::new();
            for &(f, _) in &tops {
                let Some(cols) = face_cols[f] else { continue };
                for (j, &c) in cols.iter().enumerate() {
                    let v = triangles[f][j];
                    let (lo, hi) = (Layers::id(v, offset[c], k - 1), Layers::id(v, offset[c], k));
                    segments.push((f, [lo, hi, hi]));
                }
            }
            if let Some(hit) = front_crossings(&all, &tops, &tops_so_far, &segments) {
                bad.extend(hit.into_iter().map(|f| (f, Stop::Front)));
            }
            // The new tops and column segments against the surface.
            if let Some(bvh) = &surface {
                // Each probe: a top or a column segment (a triangle with a
                // repeated point), its face, and the segments of the border
                // columns it has, which lie on the faces beside the walls.
                let mut probe: Vec<[u32; 3]> = Vec::new();
                let mut owner: Vec<usize> = Vec::new();
                let mut slides: Vec<Vec<(u32, u32)>> = Vec::new();
                for &(f, top) in &tops {
                    let Some(cols) = face_cols[f] else { continue };
                    let mut border = Vec::new();
                    for (j, &c) in cols.iter().enumerate() {
                        let v = triangles[f][j];
                        let seg = (Layers::id(v, offset[c], k - 1), Layers::id(v, offset[c], k));
                        let on_border = !interior[c];
                        if on_border {
                            border.push(seg);
                        }
                        probe.push([seg.0, seg.1, seg.1]);
                        owner.push(f);
                        slides.push(if on_border { vec![seg] } else { Vec::new() });
                    }
                    probe.push(top);
                    owner.push(f);
                    slides.push(border);
                }
                if let Ok(soup) = TriangleSoup::new(&all, &probe) {
                    let probes = Bvh::new(soup);
                    let at = |t: [u32; 3]| t.map(|v| all[v as usize]);
                    for (i, sf) in probes.overlaps_with(bvh) {
                        let (i, sf) = (i as usize, sf as usize);
                        let (pi, si) = (probe[i], triangles[sf]);
                        // A first-layer column starts on the faces around
                        // its vertex: that contact is its foot.
                        if k == 1 && pi[1] == pi[2] && si.contains(&pi[0]) {
                            continue;
                        }
                        // A border column slides on the faces it lies in.
                        let [a, b, c] = at(si);
                        let lies_in = |&(lo, hi): &(u32, u32)| {
                            orient3d(a, b, c, all[lo as usize]) == Sign::Zero
                                && orient3d(a, b, c, all[hi as usize]) == Sign::Zero
                        };
                        if slides[i].iter().any(lies_in) {
                            continue;
                        }
                        if faces_intersect(pi, at(pi), si, at(si)) {
                            bad.push((owner[i], Stop::Surface));
                        }
                    }
                }
            }
            if bad.is_empty() {
                for (f, top) in tops {
                    let Some(cols) = face_cols[f] else { continue };
                    let bottom = top_of(f, k - 1, cols);
                    prisms.push([bottom[0], bottom[1], bottom[2], top[0], top[1], top[2]]);
                    prism_face.push(f as u32);
                    prism_layer.push(k);
                    tops_so_far.push(top);
                }
                break;
            }
            bad.sort_unstable();
            bad.dedup_by_key(|b| b.0);
            for (f, why) in bad {
                if alive[f] >= k {
                    alive[f] = k - 1;
                    stops.push((f as u32, k, why));
                }
            }
        }
    }
    let face_built = alive;
    stops.sort_unstable();
    Layers {
        points: all,
        prisms,
        prism_face,
        prism_layer,
        face_allowed,
        face_built,
        stops,
        column_vertices: columns.vertices.clone(),
        column_first: offset,
        column_layers: count,
    }
}

/// The faces among `tops` (face, its top) whose top crosses another of
/// them or one of `before` (other than along the columns they share), or
/// whose column segment (in `segments`, as triangles with a repeated point)
/// meets one of those tops other than at its own ends; `None` when none
/// does. The segments catch layers that pass through each other with their
/// tops parallel, so that no two tops cross.
fn front_crossings(
    points: &[Point3],
    tops: &[(usize, [u32; 3])],
    before: &[[u32; 3]],
    segments: &[(usize, [u32; 3])],
) -> Option<Vec<usize>> {
    let new: Vec<[u32; 3]> = tops.iter().map(|&(_, t)| t).collect();
    let at = |t: [u32; 3]| t.map(|v| points[v as usize]);
    let mut hit = Vec::new();
    let soup = TriangleSoup::new(points, &new).ok()?;
    let bvh = Bvh::new(soup);
    for (i, j) in bvh.self_overlaps() {
        let (a, b) = (new[i as usize], new[j as usize]);
        if faces_intersect(a, at(a), b, at(b)) {
            hit.push(tops[i as usize].0);
            hit.push(tops[j as usize].0);
        }
    }
    let old = if before.is_empty() {
        None
    } else {
        TriangleSoup::new(points, before).ok().map(Bvh::new)
    };
    if let Some(old) = &old {
        for (i, j) in bvh.overlaps_with(old) {
            let (a, b) = (new[i as usize], before[j as usize]);
            if faces_intersect(a, at(a), b, at(b)) {
                hit.push(tops[i as usize].0);
            }
        }
    }
    // A segment against a top that has neither of its ends.
    let segs: Vec<[u32; 3]> = segments.iter().map(|&(_, s)| s).collect();
    if let Ok(soup) = TriangleSoup::new(points, &segs) {
        let sb = Bvh::new(soup);
        let mut check = |pairs: Vec<(u32, u32)>, against: &[[u32; 3]]| {
            for (i, j) in pairs {
                let (s, t) = (segs[i as usize], against[j as usize]);
                if t.contains(&s[0]) || t.contains(&s[1]) {
                    continue;
                }
                if faces_intersect(s, at(s), t, at(t)) {
                    hit.push(segments[i as usize].0);
                }
            }
        };
        check(sb.overlaps_with(&bvh), &new);
        if let Some(old) = &old {
            check(sb.overlaps_with(old), before);
        }
    }
    (!hit.is_empty()).then_some(hit)
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    #[test]
    fn the_most_visible_direction() {
        let (x, y, z) = ([1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]);
        // Three orthogonal normals: the diagonal, seeing each at 1/sqrt(3).
        let (d, w) = most_visible(&[x, y, z]).unwrap();
        let s = 1.0 / 3f64.sqrt();
        assert!(d.iter().all(|&c| (c - s).abs() < 1e-9), "{d:?}");
        assert!((w - s).abs() < 1e-9);
        // One normal: itself.
        assert_eq!(most_visible(&[z]).unwrap().0, z);
        // Opposite normals: none.
        assert!(most_visible(&[z, [0.0, 0.0, -1.0]]).is_none());
        // Normals 170 degrees apart: the bisector, at cos 85 degrees.
        let t = 85f64.to_radians();
        let a = [libm::sin(t), 0.0, libm::cos(t)];
        let b = [-libm::sin(t), 0.0, libm::cos(t)];
        let (d, w) = most_visible(&[a, b]).unwrap();
        assert!(
            (d[2] - 1.0).abs() < 1e-9 && (w - libm::cos(t)).abs() < 1e-9,
            "{d:?} {w}"
        );
        // A normal inside the others' cone changes nothing.
        let (d2, _) = most_visible(&[a, b, z]).unwrap();
        assert!((d2[2] - 1.0).abs() < 1e-9);
    }

    #[test]
    fn simplex_projection() {
        let mut v = vec![0.5, 0.5];
        project_to_simplex(&mut v);
        assert_eq!(v, vec![0.5, 0.5]);
        let mut v = vec![2.0, 0.0, -1.0];
        project_to_simplex(&mut v);
        assert_eq!(v, vec![1.0, 0.0, 0.0]);
        let mut v = vec![0.4, 0.4, 0.4];
        project_to_simplex(&mut v);
        assert!(v.iter().all(|&x| (x - 1.0 / 3.0).abs() < 1e-15));
    }
}
