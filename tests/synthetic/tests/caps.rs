//! Caps on a remeshed wrap. The thin wall on a cube's edge is meshed from
//! its wrap (repair rung 3), whose rounded edges are far narrower than the
//! element size and faceted by triangles longer than they are wide, so its
//! feature lines zigzag from one rim of a rounding to the other. At a
//! uniform size of 0.028 the remesher left caps on them (a triangle of
//! 179.55°, its apex 1.6e-4 from its long edge), the volume kernel split
//! them into boundary edges of 2e-5, and the kept mesh had a dihedral angle
//! of 0.035°, skewness 9.8 and non-orthogonality 89.9°, which the volume
//! gate only warns on. The remesher now flips caps away (`flip_caps` in
//! `mesher_tet::remesh`), moving a feature line onto the apex where the
//! cap's long edge is on one, recorded as merged small features.

#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use mesher_core::diagnose::{Tolerances, check_part_pairs, diagnose, select_parts};
use mesher_core::repair::repair;
use mesher_core::volume::{
    FAR_WORST_CELL, MAX_NON_ORTHOGONALITY_DEGREES, MAX_SKEWNESS, SLIVER_DEGREES, mesh_parts,
};
use mesher_core::{DefectCode, JobConfig, Kernel, RecordLog};
use mesher_io::parse_obj;
use mesher_synthetic::{Scene, Solid};

#[test]
fn a_remeshed_wrap_has_no_caps() {
    let s = Solid::unit_cube().union(&Solid::cuboid([1.0, 1.0, 0.0], [2.0, 1.02, 1.0]));
    let obj = Scene::single(s).to_obj();
    let config = JobConfig {
        element_size: 0.028,
        uniform_size: true,
        ..JobConfig::default()
    };
    let mut log = RecordLog::new();
    let model = parse_obj(obj.as_bytes(), &mut log, &mut |_| {});
    let diagnosis = diagnose(&model, &Tolerances::default(), &mut log).unwrap();
    let selected = select_parts(&diagnosis, &config, &mut log).unwrap();
    let mut overlay = diagnosis.overlay.clone();
    check_part_pairs(&model, &diagnosis, &selected, &mut log, &mut overlay).unwrap();
    let repaired = repair(
        &model,
        &diagnosis,
        &selected,
        &Tolerances::default(),
        &mut log,
    )
    .unwrap();
    let outcome = mesh_parts(&model, &repaired, &config, &mut log).unwrap();

    // Meshed conformally from the wrap, on a remeshed surface.
    assert_eq!(outcome.wrapped.len(), 1);
    assert_eq!(outcome.meshed.len(), 1);
    assert_eq!(outcome.meshed[0].kernel, Kernel::Delaunay);
    let (_, summary) = &outcome.summaries[0];
    assert!(summary.accepted && summary.remeshed);
    // Within `FAR_WORST_CELL` of the quality limits on each measure.
    assert!(
        summary.min_dihedral_degrees >= FAR_WORST_CELL * SLIVER_DEGREES,
        "smallest dihedral angle {}",
        summary.min_dihedral_degrees
    );
    assert!(
        summary.max_skewness <= MAX_SKEWNESS / FAR_WORST_CELL,
        "skewness {}",
        summary.max_skewness
    );
    assert!(
        summary.max_non_orthogonality_degrees
            <= 90.0 - FAR_WORST_CELL * (90.0 - MAX_NON_ORTHOGONALITY_DEGREES),
        "non-orthogonality {}",
        summary.max_non_orthogonality_degrees
    );
    // The feature lines moved onto caps' apexes are recorded.
    let merged = log
        .records()
        .iter()
        .filter(|r| r.code == DefectCode::MeshRecoveryFailed)
        .find_map(|r| r.measured.get("merged_small_features"))
        .and_then(serde_json::Value::as_u64)
        .unwrap_or(0);
    assert!(merged > 0, "no merged small features recorded");
}
