//! Milestone 23, stage 4: the volume gate on a joined mesh
//! (`mesher_core::join::gate`), on a hand-made column: a prism on the floor
//! of a triangular column, the column above it three tets. Measured as a
//! finite-volume solver sees it: the layer top is the prism's top, the
//! volume jump across it the tet's volume over the prism's. With a tet
//! turned over, the gate fails the join as `BL_INVERTED_PRISM`.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use mesher_core::join::{JoinFailure, Joined, failure_record, gate};
use mesher_core::report::{Severity, Stage};
use mesher_core::{DefectCode, RecordLog};

/// The column: a unit right triangle, a prism 0.1 tall on it, three tets
/// up to 1.
fn column() -> Joined {
    let points = vec![
        [0.0, 0.0, 0.0],
        [1.0, 0.0, 0.0],
        [0.0, 1.0, 0.0],
        [0.0, 0.0, 0.1],
        [1.0, 0.0, 0.1],
        [0.0, 1.0, 0.1],
        [0.0, 0.0, 1.0],
        [1.0, 0.0, 1.0],
        [0.0, 1.0, 1.0],
    ];
    Joined {
        points,
        wedges: vec![[0, 1, 2, 3, 4, 5]],
        wedge_face: vec![0],
        wedge_layer: vec![1],
        pyramids: Vec::new(),
        pyramid_face: Vec::new(),
        pyramid_layer: Vec::new(),
        tets: vec![[3, 4, 5, 6], [4, 5, 6, 7], [5, 6, 7, 8]],
        tet_face: Vec::new(),
        tet_layer: Vec::new(),
        layer_tets: 0,
        steiner_points: 0,
        coned_cells: 0,
        pieces: Vec::new(),
        steiner_columns: Vec::new(),
    }
}

#[test]
fn a_clean_column_passes_with_its_top_measured() {
    let joined = column();
    let mut log = RecordLog::new();
    let q = gate("column", &joined, &mut log).expect("every cell valid");
    assert_eq!((q.cells, q.top_faces), (4, 1), "{q:?}");
    assert!((q.volume - 0.5).abs() < 1e-12, "{q:?}");
    // The prism holds 0.05, the tet on its top 0.15.
    assert!((q.top_max_volume_ratio - 3.0).abs() < 1e-9, "{q:?}");
    assert!((q.top_mean_volume_ratio - 3.0).abs() < 1e-9, "{q:?}");
    // The prism's top is orthogonal to the line between the centres only
    // when the tet's centre is above the prism's: it is not, quite.
    assert!(q.top_max_non_orthogonality_degrees > 0.0, "{q:?}");
    assert!(q.top_max_non_orthogonality_degrees < 70.0, "{q:?}");
    // Every quad is planar; the longest edges within 1.2 of each other.
    // (An arc cosine near 1: rounding alone gives a millionth of a degree.)
    assert!(q.max_flatness_degrees < 1e-4, "{q:?}");
    assert!(q.max_size_ratio < 1.2, "{q:?}");
    assert_eq!(q.top_worst_cells.len(), 3, "{q:?}");
    // No record beyond the limits.
    assert!(log.records().is_empty(), "{:?}", log.records());
}

#[test]
fn a_cell_turned_over_fails_the_join() {
    let mut joined = column();
    // The tet on the prism's top, two corners swapped: turned over.
    joined.tets[0] = [3, 5, 4, 6];
    let mut log = RecordLog::new();
    let failure = gate("column", &joined, &mut log).expect_err("a cell inverted");
    let JoinFailure::Inverted {
        cells,
        solver,
        point,
        ..
    } = failure
    else {
        panic!("{failure:?}");
    };
    assert!(solver && cells >= 1, "{failure:?}");
    // Located inside the column.
    assert!(point.iter().all(|&c| (0.0..=1.0).contains(&c)), "{point:?}");
    let r = failure_record("column", &failure);
    assert_eq!(r.code, DefectCode::BlInvertedPrism);
    assert_eq!(r.severity, Severity::Warning);
    assert_eq!(r.stage, Stage::VolumeGate);
    assert_eq!(r.measured["cause"], "solver_geometry");
    assert!(r.location.point.is_some(), "{r:?}");
}
