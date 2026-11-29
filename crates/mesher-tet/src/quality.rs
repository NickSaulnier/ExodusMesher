//! Element quality measures. Milestone 6 needs dihedral angles; the
//! finite-volume metrics (non-orthogonality, skewness, volume ratio) follow
//! in Milestone 8.

use mesher_geom::Point3;
use mesher_geom::vec3::{add, cross, dot, norm, scale, sub};

/// An interior face's skewness as `checkMesh` reports it: the distance from
/// the face's centre `centre` to where the line from its cell's centre `a`
/// to the centre across `b` crosses the face's plane (normal `normal`, out
/// of `a`'s cell, any length), over the larger of a fifth of the line's
/// length and the face's reach in the direction of that offset (the
/// largest distance, along it, from the centre to a corner of `corners`).
/// Where the line does not cross the plane forward, the offset is the
/// centre's from `a`. Found to match `checkMesh`'s output to rounding (its
/// skewness field, on tet, mixed and polyhedral cases; Nov 29, 2026), not
/// taken from its code. A thin face with its offset along the face is
/// measured against its width there, not against the cells' spacing
/// (which across a thin layer is the layer's height).
#[must_use]
pub fn face_skewness(
    corners: &[Point3],
    centre: Point3,
    normal: Point3,
    a: Point3,
    b: Point3,
) -> f64 {
    let d = sub(b, a);
    let along = dot(d, normal);
    let off = if along > 0.0 {
        let t = dot(sub(centre, a), normal) / along;
        sub(centre, add(a, scale(d, t)))
    } else {
        sub(centre, a)
    };
    let m = norm(off);
    if m.is_nan() || m <= 0.0 {
        return if m == 0.0 { 0.0 } else { f64::NAN };
    }
    let dir = scale(off, 1.0 / m);
    let reach = corners
        .iter()
        .map(|&p| dot(dir, sub(p, centre)).abs())
        .fold(0.2 * norm(d), f64::max);
    m / reach
}

/// The six dihedral angles of a tetrahedron, in degrees, at edges
/// (0,1), (0,2), (0,3), (1,2), (1,3), (2,3).
#[must_use]
pub fn dihedral_angles(p: [Point3; 4]) -> [f64; 6] {
    const EDGES: [(usize, usize, usize, usize); 6] = [
        (0, 1, 2, 3),
        (0, 2, 1, 3),
        (0, 3, 1, 2),
        (1, 2, 0, 3),
        (1, 3, 0, 2),
        (2, 3, 0, 1),
    ];
    EDGES.map(|(i, j, k, l)| {
        let e = sub(p[j], p[i]);
        let ee = dot(e, e);
        let perp = |q: Point3| {
            let d = sub(q, p[i]);
            if ee > 0.0 {
                sub(d, scale(e, dot(d, e) / ee))
            } else {
                d
            }
        };
        let (u, v) = (perp(p[k]), perp(p[l]));
        libm::atan2(norm(cross(u, v)), dot(u, v)).to_degrees()
    })
}

/// Smallest and largest dihedral angle over a mesh, in degrees; `None` for no tets.
#[must_use]
pub fn dihedral_range(points: &[Point3], tets: &[[u32; 4]]) -> Option<(f64, f64)> {
    tets.iter()
        .filter_map(|t| {
            let p = t.map(|v| points.get(v as usize).copied());
            let [Some(a), Some(b), Some(c), Some(d)] = p else {
                return None;
            };
            let angles = dihedral_angles([a, b, c, d]);
            Some((
                angles.iter().copied().fold(f64::INFINITY, f64::min),
                angles.iter().copied().fold(f64::NEG_INFINITY, f64::max),
            ))
        })
        .reduce(|x, y| (x.0.min(y.0), x.1.max(y.1)))
}

/// Finite-volume quality of a tetrahedral mesh: what a cell-centred solver
/// sees. Non-orthogonality and skewness are measured on interior faces.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct FvQuality {
    pub cells: usize,
    pub min_dihedral_degrees: f64,
    pub max_dihedral_degrees: f64,
    /// Every dihedral angle (six per tet) in 10° bins, [0°, 10°) to [170°, 180°].
    pub dihedral_histogram: Vec<u64>,
    /// Angle between a face normal and the line joining the two cell centroids.
    pub max_non_orthogonality_degrees: f64,
    pub mean_non_orthogonality_degrees: f64,
    /// Distance from the face centroid to where the centroid line crosses the
    /// face, over the centroid distance.
    pub max_skewness: f64,
    /// Largest volume ratio between face neighbours whose floating-point
    /// volumes are both positive; always finite.
    pub max_volume_ratio: f64,
    /// Largest ratio between face neighbours' sizes (each cell's longest
    /// edge): how abruptly the size changes from cell to cell.
    pub max_size_ratio: f64,
    /// Tets whose volume, computed in floating point as a solver would, is
    /// not positive. Exact predicates can find such a tet positive (it is
    /// flat to rounding), but a finite-volume solver cannot use it.
    pub flat_in_float: usize,
    /// Cells with a boundary face (wall-adjacent).
    pub wall_cells: usize,
    /// The largest non-orthogonality over every face of a wall-adjacent
    /// cell: interior faces as above, boundary faces by the line from the
    /// cell's centroid to the face's.
    pub wall_max_non_orthogonality_degrees: f64,
    /// The largest skewness over the interior faces of wall-adjacent cells.
    pub wall_max_skewness: f64,
    /// Where the worst values are (`None` for a mesh without cells or
    /// faces of the kind): the tet with the smallest dihedral angle, and the
    /// faces with the largest non-orthogonality and skewness, over all
    /// interior faces and over the faces of wall-adjacent cells.
    pub worst_dihedral: Option<WorstAt>,
    pub worst_non_orthogonality: Option<WorstAt>,
    pub worst_skewness: Option<WorstAt>,
    pub wall_worst_non_orthogonality: Option<WorstAt>,
    pub wall_worst_skewness: Option<WorstAt>,
    /// The interior face with the largest size ratio.
    pub worst_size_ratio: Option<WorstAt>,
}

/// Where a measure's worst value is.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct WorstAt {
    pub value: f64,
    /// The cell (its index in the tets), for a face measure the first of
    /// its two cells.
    pub tet: usize,
    /// For an interior face, the cell across it.
    pub neighbour: Option<usize>,
    /// The cell's centroid, or the face's for a face measure.
    pub point: Point3,
}

/// Keep `c` in `slot` if it is worse: larger when `larger`, else smaller;
/// ties go to the lower cell indices, so the result does not depend on the
/// order the faces are visited in.
fn keep(slot: &mut Option<WorstAt>, c: WorstAt, larger: bool) {
    let worse = match slot {
        None => !c.value.is_nan(),
        Some(w) => {
            let (a, b) = if larger {
                (c.value, w.value)
            } else {
                (w.value, c.value)
            };
            a > b || (a == b && (c.tet, c.neighbour) < (w.tet, w.neighbour))
        }
    };
    if worse {
        *slot = Some(c);
    }
}

/// The signed volume of a tet in floating point, the way a solver computes it.
#[must_use]
pub fn float_volume(p: [Point3; 4]) -> f64 {
    dot(sub(p[1], p[0]), cross(sub(p[2], p[0]), sub(p[3], p[0]))) / 6.0
}

/// The vertex order of tet `v` (an even permutation, so the orientation is
/// kept) whose floating-point volume is largest, and that volume. A tet
/// nearly flat to rounding can come out zero from one corner and positive
/// from another; the order stored is the one a solver computes from.
#[must_use]
pub fn best_float_order(v: [u32; 4], at: &dyn Fn(u32) -> Point3) -> ([u32; 4], f64) {
    const EVEN: [[usize; 4]; 12] = [
        [0, 1, 2, 3],
        [0, 2, 3, 1],
        [0, 3, 1, 2],
        [1, 0, 3, 2],
        [1, 2, 0, 3],
        [1, 3, 2, 0],
        [2, 0, 1, 3],
        [2, 1, 3, 0],
        [2, 3, 0, 1],
        [3, 0, 2, 1],
        [3, 1, 0, 2],
        [3, 2, 1, 0],
    ];
    let mut best = (v, float_volume(v.map(at)));
    for e in &EVEN[1..] {
        let w = e.map(|k| v[k]);
        let vol = float_volume(w.map(at));
        if vol > best.1 {
            best = (w, vol);
        }
    }
    best
}

/// Faces of a positive tet, outward.
const OUTWARD: [[usize; 3]; 4] = [[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]];

#[must_use]
pub fn fv_quality(points: &[Point3], tets: &[[u32; 4]]) -> FvQuality {
    let corners = |t: &[u32; 4]| t.map(|v| points.get(v as usize).copied().unwrap_or([0.0; 3]));
    let centroid =
        |p: [Point3; 4]| [0, 1, 2].map(|k| (p[0][k] + p[1][k] + p[2][k] + p[3][k]) / 4.0);
    let volume = float_volume;

    let mut q = FvQuality {
        cells: tets.len(),
        min_dihedral_degrees: f64::INFINITY,
        max_dihedral_degrees: f64::NEG_INFINITY,
        dihedral_histogram: vec![0; 18],
        ..FvQuality::default()
    };
    for (i, t) in tets.iter().enumerate() {
        let p = corners(t);
        let v = volume(p);
        if v <= 0.0 || v.is_nan() {
            q.flat_in_float += 1;
        }
        let angles = dihedral_angles(p);
        let least = angles.iter().copied().fold(f64::INFINITY, f64::min);
        keep(
            &mut q.worst_dihedral,
            WorstAt {
                value: least,
                tet: i,
                neighbour: None,
                point: centroid(p),
            },
            false,
        );
        for a in angles {
            q.min_dihedral_degrees = q.min_dihedral_degrees.min(a);
            q.max_dihedral_degrees = q.max_dihedral_degrees.max(a);
            let bin = ((a / 10.0).floor().max(0.0) as usize).min(17);
            q.dihedral_histogram[bin] += 1;
        }
    }
    if tets.is_empty() {
        q.min_dihedral_degrees = 0.0;
        q.max_dihedral_degrees = 0.0;
        return q;
    }

    let mut faces: std::collections::HashMap<[u32; 3], (usize, usize)> =
        std::collections::HashMap::with_capacity(tets.len() * 2);
    // Interior faces in the order found: (first cell, its face, second cell).
    let mut interior = Vec::with_capacity(tets.len() * 2);
    for (i, t) in tets.iter().enumerate() {
        for (k, f) in OUTWARD.iter().enumerate() {
            let mut key = f.map(|j| t[j]);
            key.sort_unstable();
            match faces.remove(&key) {
                Some((j, kj)) => interior.push((j, kj, i)),
                None => {
                    faces.insert(key, (i, k));
                }
            }
        }
    }
    let mut wall = vec![false; tets.len()];
    for &(i, k) in faces.values() {
        wall[i] = true;
        // A boundary face: the line from the cell's centroid to the face's.
        let p = corners(&tets[i]);
        let face = OUTWARD[k].map(|m| p[m]);
        let fc = [0, 1, 2].map(|m| (face[0][m] + face[1][m] + face[2][m]) / 3.0);
        let n = cross(sub(face[1], face[0]), sub(face[2], face[0]));
        let d = sub(fc, centroid(p));
        let (nn, dd) = (norm(n), norm(d));
        if nn > 0.0 && dd > 0.0 {
            let angle = libm::acos((dot(d, n) / (nn * dd)).clamp(-1.0, 1.0)).to_degrees();
            q.wall_max_non_orthogonality_degrees = q.wall_max_non_orthogonality_degrees.max(angle);
            keep(
                &mut q.wall_worst_non_orthogonality,
                WorstAt {
                    value: angle,
                    tet: i,
                    neighbour: None,
                    point: fc,
                },
                true,
            );
        }
    }
    q.wall_cells = wall.iter().filter(|&&w| w).count();
    let longest: Vec<f64> = tets
        .iter()
        .map(|t| {
            let p = corners(t);
            [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
                .iter()
                .map(|&(a, b)| norm(sub(p[a], p[b])))
                .fold(0.0, f64::max)
        })
        .collect();
    let (mut sum, mut count) = (0.0f64, 0usize);
    for (j, kj, i) in interior {
        let (pj, pi) = (corners(&tets[j]), corners(&tets[i]));
        let (cj, ci) = (centroid(pj), centroid(pi));
        let face = OUTWARD[kj].map(|m| pj[m]);
        let fc = [0, 1, 2].map(|m| (face[0][m] + face[1][m] + face[2][m]) / 3.0);
        let n = cross(sub(face[1], face[0]), sub(face[2], face[0]));
        let nn = norm(n);
        let d = sub(ci, cj);
        let dd = norm(d);
        if nn <= 0.0 || dd <= 0.0 {
            continue;
        }
        let n = scale(n, 1.0 / nn);
        let cos = (dot(d, n) / dd).clamp(-1.0, 1.0);
        let angle = libm::acos(cos).to_degrees();
        q.max_non_orthogonality_degrees = q.max_non_orthogonality_degrees.max(angle);
        sum += angle;
        count += 1;
        let skew = face_skewness(&face, fc, n, cj, ci);
        q.max_skewness = q.max_skewness.max(skew);
        let at = |value| WorstAt {
            value,
            tet: j,
            neighbour: Some(i),
            point: fc,
        };
        keep(&mut q.worst_non_orthogonality, at(angle), true);
        keep(&mut q.worst_skewness, at(skew), true);
        if wall[i] || wall[j] {
            q.wall_max_non_orthogonality_degrees = q.wall_max_non_orthogonality_degrees.max(angle);
            q.wall_max_skewness = q.wall_max_skewness.max(skew);
            keep(&mut q.wall_worst_non_orthogonality, at(angle), true);
            keep(&mut q.wall_worst_skewness, at(skew), true);
        }
        // Flat cells are counted in `flat_in_float`; a ratio against one
        // would be unbounded.
        let (vj, vi) = (volume(pj), volume(pi));
        if vj > 0.0 && vi > 0.0 {
            let ratio = (vj.max(vi) / vj.min(vi)).min(f64::MAX);
            q.max_volume_ratio = q.max_volume_ratio.max(ratio);
        }
        let (lj, li) = (longest[j], longest[i]);
        if lj > 0.0 && li > 0.0 {
            let ratio = (lj.max(li) / lj.min(li)).min(f64::MAX);
            q.max_size_ratio = q.max_size_ratio.max(ratio);
            keep(&mut q.worst_size_ratio, at(ratio), true);
        }
    }
    q.mean_non_orthogonality_degrees = if count > 0 { sum / count as f64 } else { 0.0 };
    q
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The offset over the face's reach along it, floored at a fifth of the
    /// centres' distance: on a square, and on a thin quad (a layer's side),
    /// where the floor holds.
    #[test]
    fn skewness_is_the_offset_over_the_faces_reach() {
        let square = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 1.0, 0.0],
            [0.0, 1.0, 0.0],
        ];
        let n = [0.0, 0.0, 1.0];
        let s = face_skewness(
            &square,
            [0.5, 0.5, 0.0],
            n,
            [0.8, 0.5, -0.5],
            [0.8, 0.5, 0.5],
        );
        assert!((s - 0.3 / 0.5).abs() < 1e-12, "{s}");
        // Centres on the face's normal: no offset.
        let s = face_skewness(
            &square,
            [0.5, 0.5, 0.0],
            n,
            [0.5, 0.5, -1.0],
            [0.5, 0.5, 2.0],
        );
        assert_eq!(s, 0.0);
        // A quad 1 wide and 0.01 tall in y = 0, the centres across it 1
        // apart and 0.003 above its centre: the reach along the offset is
        // 0.005, the floor 0.2.
        let thin = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [1.0, 0.0, 0.01],
            [0.0, 0.0, 0.01],
        ];
        let s = face_skewness(
            &thin,
            [0.5, 0.0, 0.005],
            [0.0, 1.0, 0.0],
            [0.5, -0.5, 0.008],
            [0.5, 0.5, 0.008],
        );
        assert!((s - 0.003 / 0.2).abs() < 1e-12, "{s}");
    }

    /// Two tets on one face, the second's apex far out: their longest edges
    /// differ, and the size ratio names that face.
    #[test]
    fn size_ratio_across_a_face() {
        let p = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [0.0, 0.0, -5.0],
        ];
        // Both positive: 0 1 2 3, and 0 2 1 4 below the shared face 0 1 2.
        let q = fv_quality(&p, &[[0, 1, 2, 3], [0, 2, 1, 4]]);
        let first = 2f64.sqrt();
        let second = 26f64.sqrt();
        assert!(
            (q.max_size_ratio - second / first).abs() < 1e-12,
            "{}",
            q.max_size_ratio
        );
        let w = q.worst_size_ratio.unwrap();
        assert_eq!((w.tet, w.neighbour), (0, Some(1)));
    }

    #[test]
    fn regular_tetrahedron() {
        let p = [
            [1.0, 1.0, 1.0],
            [1.0, -1.0, -1.0],
            [-1.0, 1.0, -1.0],
            [-1.0, -1.0, 1.0],
        ];
        let expected = libm::acos(1.0 / 3.0).to_degrees();
        for a in dihedral_angles(p) {
            assert!((a - expected).abs() < 1e-12);
        }
    }

    #[test]
    fn corner_tetrahedron() {
        let p = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
        ];
        let a = dihedral_angles(p);
        // Edges at the right-angled corner are 90°.
        assert!((a[0] - 90.0).abs() < 1e-12);
        assert!((a[1] - 90.0).abs() < 1e-12);
        assert!((a[2] - 90.0).abs() < 1e-12);
    }

    #[test]
    fn fv_quality_of_two_mirror_tets() {
        // Two tets mirrored through the face x + y + z = 1 opposite the
        // corner: the centroid line is perpendicular to the shared face.
        let p = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [2.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
        ];
        let tets = [[0, 1, 2, 3], [4, 1, 3, 2]];
        let q = fv_quality(&p, &tets);
        assert_eq!(q.cells, 2);
        assert!(
            q.max_non_orthogonality_degrees < 1e-6,
            "{}",
            q.max_non_orthogonality_degrees
        );
        assert!(q.max_skewness < 1e-9);
        assert!((q.max_volume_ratio - 1.0).abs() < 1e-12);
        assert_eq!(q.dihedral_histogram.iter().sum::<u64>(), 12);
        assert_eq!(q.flat_in_float, 0);
        // Both cells are on the boundary; the corner tet's face on x = 0
        // makes acos(0.25 / |(0.25, 1/12, 1/12)|) with its centroid line.
        assert_eq!(q.wall_cells, 2);
        let corner = libm::acos(0.25 / (0.0625f64 + 2.0 / 144.0).sqrt()).to_degrees();
        assert!(q.wall_max_non_orthogonality_degrees >= corner - 1e-9);
        assert!(q.wall_max_non_orthogonality_degrees < 90.0);
        assert_eq!(q.wall_max_skewness, q.max_skewness);
        // The worst values are located: the one interior face, between
        // cells 0 and 1, at its centroid.
        let face = [1.0 / 3.0; 3];
        for w in [q.worst_non_orthogonality, q.worst_skewness] {
            let w = w.expect("an interior face");
            assert_eq!((w.tet, w.neighbour), (0, Some(1)));
            assert!(w.point.iter().zip(face).all(|(a, b)| (a - b).abs() < 1e-12));
        }
        assert_eq!(
            q.worst_non_orthogonality.map(|w| w.value),
            Some(q.max_non_orthogonality_degrees)
        );
        let wall = q.wall_worst_non_orthogonality.expect("a boundary face");
        assert_eq!(wall.value, q.wall_max_non_orthogonality_degrees);
        assert_eq!(wall.neighbour, None);
        let d = q.worst_dihedral.expect("a cell");
        assert_eq!(d.value, q.min_dihedral_degrees);
        // Mirror images tie; the lower index wins.
        assert_eq!(d.tet, 0);
    }

    #[test]
    fn worst_values_are_located_independently_of_tet_order() {
        // A sliver among good tets: wherever it is in the list, it is found.
        let p = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            [2.0 / 3.0, 2.0 / 3.0, 2.0 / 3.0],
            [0.0, 0.0, -0.01],
        ];
        let tets = [[0, 1, 2, 3], [4, 1, 3, 2], [5, 2, 1, 0]];
        let q = fv_quality(&p, &tets);
        assert_eq!(q.worst_dihedral.map(|w| w.tet), Some(2));
        let reversed: Vec<[u32; 4]> = tets.iter().rev().copied().collect();
        let r = fv_quality(&p, &reversed);
        assert_eq!(r.worst_dihedral.map(|w| w.tet), Some(0));
        assert_eq!(q.min_dihedral_degrees, r.min_dihedral_degrees);
        assert!(q.min_dihedral_degrees < 5.0);
        assert!(fv_quality(&p, &[]).worst_dihedral.is_none());
    }

    /// A neighbour flat in floating point is counted, not divided by: the
    /// volume ratio stays finite (an infinite one cannot be written as JSON).
    #[test]
    fn flat_neighbour_is_counted_and_ratio_stays_finite() {
        let p = [
            [0.0, 0.0, 0.0],
            [1.0, 0.0, 0.0],
            [0.0, 1.0, 0.0],
            [0.0, 0.0, 1.0],
            // Exactly on the shared face's plane x + y + z = 1: a flat tet.
            [0.5, 0.5, 0.0],
        ];
        let tets = [[0, 1, 2, 3], [4, 1, 3, 2]];
        let q = fv_quality(&p, &tets);
        assert_eq!(q.flat_in_float, 1);
        assert!(q.max_volume_ratio.is_finite());
    }
}
