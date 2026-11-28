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

use mesher_geom::Point3;
use mesher_geom::Sign;
use mesher_geom::predicates::orient3d;
use mesher_geom::vec3::{add, cross, dot, norm, scale, sub};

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
