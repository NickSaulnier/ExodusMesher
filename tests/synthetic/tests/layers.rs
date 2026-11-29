//! Milestone 22, stage 1: boundary-layer controls per part and per patch
//! (`JobConfig::layers`). Layers go only on the faces a control names, the
//! last control listed winning where they overlap; each part's `layers`
//! summary says what its faces are asked for; controls that take no effect
//! are `BL_CONTROL_IGNORED` warnings.
#![allow(clippy::unwrap_used, clippy::expect_used, clippy::panic)]

use mesher_core::diagnose::{Tolerances, check_part_pairs, diagnose, select_parts};
use mesher_core::layers::{
    first_height_for_y_plus, part_layers, record_ignored_controls, total_height,
};
use mesher_core::model::SurfaceModel;
use mesher_core::repair::{RepairedPart, repair};
use mesher_core::volume::mesh_parts;
use mesher_core::{DefectCode, JobConfig, LayerControl, Record, RecordLog};
use mesher_io::parse_obj;
use mesher_synthetic::{Scene, Solid};

fn repaired(scene: &Scene, config: &JobConfig) -> (SurfaceModel, Vec<RepairedPart>) {
    let obj = scene.to_obj();
    let mut log = RecordLog::new();
    let model = parse_obj(obj.as_bytes(), &mut log, &mut |_| {});
    let diagnosis = diagnose(&model, &Tolerances::default(), &mut log).unwrap();
    let selected = select_parts(&diagnosis, config, &mut log).unwrap();
    let mut overlay = diagnosis.overlay.clone();
    check_part_pairs(&model, &diagnosis, &selected, &mut log, &mut overlay).unwrap();
    let parts = repair(
        &model,
        &diagnosis,
        &selected,
        &Tolerances::default(),
        &mut log,
    )
    .unwrap();
    (model, parts)
}

/// Two unit cubes, `a` and `b`; `b`'s top face (z = 1) is the group `lid`,
/// its other faces `side`.
fn scene() -> Scene {
    let b = Solid::cuboid([2.0, 0.0, 0.0], [3.0, 1.0, 1.0]);
    // `cuboid` writes z = min first, then z = max, two triangles each.
    let groups = (0..b.tris.len())
        .map(|t| if (2..4).contains(&t) { "lid" } else { "side" }.to_owned())
        .collect();
    Scene::default()
        .with(Some("a"), Solid::unit_cube())
        .with_groups(Some("b"), b, groups)
}

fn control(part: Option<&str>, group: Option<&str>, layers: u32, first: f64) -> LayerControl {
    LayerControl {
        part: part.map(str::to_owned),
        group: group.map(str::to_owned),
        layers,
        growth: LayerControl::DEFAULT_GROWTH,
        first_height: Some(first),
        y_plus: None,
        reynolds: None,
        reference_length: None,
    }
}

fn ignored(model: &SurfaceModel, parts: &[RepairedPart], config: &JobConfig) -> Vec<Record> {
    let mut log = RecordLog::new();
    record_ignored_controls(model, parts, config, &mut log);
    log.records()
        .iter()
        .filter(|r| r.code == DefectCode::BlControlIgnored)
        .cloned()
        .collect()
}

fn reason(r: &Record) -> String {
    r.measured["reason"].as_str().unwrap().to_owned()
}

#[test]
fn only_named_faces_get_layers() {
    let config = JobConfig {
        layers: vec![
            // All of `b`, then its lid again with more layers: the last wins.
            control(Some("b"), None, 3, 0.01),
            control(Some("b"), Some("lid"), 5, 0.002),
        ],
        ..JobConfig::default()
    };
    let (model, parts) = repaired(&scene(), &config);
    let by_name = |n: &str| parts.iter().find(|r| r.name == n).unwrap();
    // `a` is named by no control: no layers.
    assert_eq!(
        part_layers(&model, by_name("a"), &config, &mut RecordLog::new()),
        None
    );
    let b = part_layers(&model, by_name("b"), &config, &mut RecordLog::new()).unwrap();
    assert_eq!(b.faces, 12);
    assert_eq!(b.vertices, 8);
    assert_eq!(b.controls.len(), 2);
    let (all, lid) = (&b.controls[0], &b.controls[1]);
    assert_eq!(
        (all.control, all.group.as_deref(), all.faces, all.layers),
        (1, None, 10, 3)
    );
    assert_eq!(
        (lid.control, lid.group.as_deref(), lid.faces, lid.layers),
        (2, Some("lid"), 2, 5)
    );
    assert_eq!(all.first_height, 0.01);
    assert!((all.total_height - total_height(0.01, 1.2, 3)).abs() < 1e-15);
    assert!((all.total_height - 0.01 * (1.0 + 1.2 + 1.44)).abs() < 1e-15);
    assert_eq!((all.y_plus, all.skin_friction), (None, None));
    assert!(ignored(&model, &parts, &config).is_empty());
    // Every face of `b` has layers: no border; its corners lean 54.74
    // degrees from each of their three faces (stage 2).
    assert_eq!((b.border_columns, b.corner_columns), (0, 0));
    // Stage 4: 10 faces of 3 layers and the lid's 2 of 5, all built; but
    // every corner of the lid is a side's too, whose 3 layers its column
    // keeps (Milestone 23), so the lid's prisms stop at 3, its two faces
    // ramped.
    assert_eq!(
        (b.prisms, b.full_faces, b.fewer_layer_faces, b.stopped_faces),
        (36, 12, 0, 0)
    );
    assert_eq!(b.ramped_faces, 2);
    assert!(
        (b.worst_lean_degrees - 54.7356).abs() < 1e-3,
        "{}",
        b.worst_lean_degrees
    );

    // The lid alone: its four corners are columns on the border, kept on
    // the line two side walls share, straight down.
    let config = JobConfig {
        layers: vec![control(Some("b"), Some("lid"), 3, 0.01)],
        ..JobConfig::default()
    };
    let lid = part_layers(&model, by_name("b"), &config, &mut RecordLog::new()).unwrap();
    assert_eq!((lid.faces, lid.vertices, lid.border_columns), (2, 4, 4));
    assert_eq!((lid.curved_border_columns, lid.corner_columns), (0, 0));
    assert!(lid.worst_lean_degrees < 1e-6, "{}", lid.worst_lean_degrees);
    assert_eq!((lid.prisms, lid.full_faces), (6, 2));

    // A group control without a part covers that group in every part.
    let config = JobConfig {
        layers: vec![control(None, Some("side"), 2, 0.01)],
        ..JobConfig::default()
    };
    assert_eq!(
        part_layers(&model, by_name("a"), &config, &mut RecordLog::new()),
        None
    );
    assert_eq!(
        part_layers(&model, by_name("b"), &config, &mut RecordLog::new())
            .unwrap()
            .faces,
        10
    );
}

#[test]
fn a_y_plus_target_sets_the_first_height() {
    let mut c = control(Some("a"), None, 10, 1.0);
    c.first_height = None;
    c.y_plus = Some(1.0);
    c.reynolds = Some(1e6);
    c.reference_length = Some(1.0);
    c.growth = 1.15;
    let config = JobConfig {
        layers: vec![c],
        ..JobConfig::default()
    };
    let (model, parts) = repaired(&scene(), &config);
    let a = part_layers(&model, &parts[0], &config, &mut RecordLog::new()).unwrap();
    let p = &a.controls[0];
    let (h, cf) = first_height_for_y_plus(1.0, 1e6, 1.0).unwrap();
    assert_eq!(
        (p.first_height, p.skin_friction, p.y_plus),
        (h, Some(cf), Some(1.0))
    );
    assert!((p.total_height - total_height(h, 1.15, 10)).abs() < 1e-18);
    assert_eq!(a.faces, 12);
}

#[test]
fn controls_that_take_no_effect_are_recorded() {
    let mut bad = control(Some("a"), None, 3, 0.01);
    bad.growth = 0.5;
    let config = JobConfig {
        layers: vec![
            control(Some("nosuch"), None, 3, 0.01),
            control(Some("a"), Some("lid"), 3, 0.01),
            control(None, None, 3, 0.01),
            bad,
            // Covered everywhere by the control after it.
            control(Some("b"), Some("lid"), 3, 0.01),
            control(Some("b"), None, 4, 0.01),
        ],
        ..JobConfig::default()
    };
    let (model, parts) = repaired(&scene(), &config);
    let records = ignored(&model, &parts, &config);
    let reasons: Vec<(u64, String)> = records
        .iter()
        .map(|r| (r.measured["control"].as_u64().unwrap(), reason(r)))
        .collect();
    assert_eq!(
        reasons,
        vec![
            (1, "no selected part has this name or index".to_owned()),
            (
                2,
                "no face of the selected parts is in this group".to_owned()
            ),
            (
                3,
                "it names neither a part nor a group (layers grow only where a control names them)"
                    .to_owned()
            ),
            (4, "`growth` must be at least 1".to_owned()),
            (5, "later controls cover every face it names".to_owned()),
        ]
    );
    // The usable controls still apply.
    let b = part_layers(&model, &parts[1], &config, &mut RecordLog::new()).unwrap();
    assert_eq!(
        (b.faces, b.controls.len(), b.controls[0].control),
        (12, 1, 6)
    );
    assert_eq!(
        part_layers(&model, &parts[0], &config, &mut RecordLog::new()),
        None
    );

    // The pipeline records them too, and meshes as before.
    let mut log = RecordLog::new();
    let config = JobConfig {
        element_size: 0.3,
        ..config
    };
    let outcome = mesh_parts(&model, &parts, &config, &mut log).unwrap();
    assert_eq!(outcome.meshed.len(), 2);
    assert_eq!(
        log.records()
            .iter()
            .filter(|r| r.code == DefectCode::BlControlIgnored)
            .count(),
        5
    );
}

#[test]
fn layers_that_do_not_fit_are_reduced_and_recorded() {
    // A slab 0.1 thick, its floor (z = 0, the first two triangles) the group
    // `floor`: 5 layers of 0.01 growing by 1.5 ask for 0.13 there. The
    // ceiling (no layers) 0.1 above would allow 0.08, but every column is on
    // the floor's border, beside side faces 0.1 tall whose corner it lifts
    // (Milestone 23): it rises at most 0.3 of them, 0.03.
    let slab = Solid::cuboid([0.0, 0.0, 0.0], [1.0, 1.0, 0.1]);
    let groups = (0..slab.tris.len())
        .map(|t| if t < 2 { "floor" } else { "other" }.to_owned())
        .collect();
    let scene = Scene::default().with_groups(Some("slab"), slab, groups);
    let mut c = control(Some("slab"), Some("floor"), 5, 0.01);
    c.growth = 1.5;
    let config = JobConfig {
        layers: vec![c],
        ..JobConfig::default()
    };
    let (model, parts) = repaired(&scene, &config);
    let mut log = RecordLog::new();
    let s = part_layers(&model, &parts[0], &config, &mut log).unwrap();
    let asked = total_height(0.01, 1.5, 5);
    assert!((asked - 0.131_875).abs() < 1e-12);
    assert_eq!((s.faces, s.vertices, s.reduced_columns), (2, 4, 4));
    // Compressed, not dropped: all five layers, in 0.03.
    assert_eq!((s.prisms, s.full_faces, s.stopped_faces), (10, 2, 0));
    assert!(
        (s.smallest_height_ratio - 0.03 / asked).abs() < 1e-9,
        "{}",
        s.smallest_height_ratio
    );
    let records: Vec<&Record> = log
        .records()
        .iter()
        .filter(|r| r.code == DefectCode::BlLayersReduced)
        .collect();
    assert_eq!(records.len(), 1, "{records:?}");
    let r = records[0];
    assert_eq!(r.measured["cause"], "border");
    assert_eq!(r.measured["columns"], 4);
    assert!((r.measured["given_height"].as_f64().unwrap() - 0.03).abs() < 1e-9);
    assert_eq!(r.part.as_deref(), Some("slab"));
    assert!(r.location.point.is_some());

    // Asked for less than fits (0.022): nothing reduced, no record.
    let config = JobConfig {
        layers: vec![control(Some("slab"), Some("floor"), 2, 0.01)],
        ..JobConfig::default()
    };
    let mut log = RecordLog::new();
    let s = part_layers(&model, &parts[0], &config, &mut log).unwrap();
    assert_eq!((s.reduced_columns, s.smallest_height_ratio), (0, 1.0));
    assert!(
        log.records()
            .iter()
            .all(|r| r.code != DefectCode::BlLayersReduced)
    );
}

#[test]
fn a_border_with_fewer_layers_is_recorded() {
    // All of `b` in 4 layers, then its lid in 2: the lid's columns take 2,
    // so the eight side faces touching them get 2 of their 4.
    let config = JobConfig {
        layers: vec![
            control(Some("b"), None, 4, 0.01),
            control(Some("b"), Some("lid"), 2, 0.01),
        ],
        ..JobConfig::default()
    };
    let (model, parts) = repaired(&scene(), &config);
    let mut log = RecordLog::new();
    let b = part_layers(&model, &parts[1], &config, &mut log).unwrap();
    assert_eq!(
        (b.fewer_layer_faces, b.full_faces, b.stopped_faces),
        (8, 4, 0)
    );
    // The lid's two faces get their 2, the sides 2; the floor is built with
    // its 4, but its corners are the sides' too, whose columns keep 2
    // (Milestone 23), so it keeps 2, its two faces ramped.
    assert_eq!(b.prisms, 2 * 2 + 2 * 2 + 8 * 2);
    assert_eq!(b.ramped_faces, 2);
    let fewer: Vec<&Record> = log
        .records()
        .iter()
        .filter(|r| r.code == DefectCode::BlLayersReduced)
        .collect();
    // One for the sides, one for the floor's ramp.
    assert_eq!(fewer.len(), 2, "{fewer:?}");
    assert_eq!(fewer[1].measured["cause"], "ramp");
    assert_eq!(fewer[1].measured["faces"], 2);
    let r = fewer[0];
    assert_eq!(r.measured["cause"], "fewer_layers");
    assert_eq!(r.measured["faces"], 8);
    assert_eq!(
        (
            r.measured["asked_layers"].as_u64(),
            r.measured["given_layers"].as_u64()
        ),
        (Some(4), Some(2))
    );
    assert!(
        log.records()
            .iter()
            .all(|r| r.code != DefectCode::BlCollision)
    );
}
