//! Boundary-layer controls per part and per patch (Milestone 22, stage 1):
//! `JobConfig::layers`.
//!
//! Layers grow only on the faces a control names: a control naming a part
//! and no group covers all that part's faces; one naming a group covers that
//! group's faces, in the named part or in every part. Where controls
//! overlap, the last one listed wins. Each asks for `layers` prisms of
//! growing height (`growth` each over the one below), the first of
//! `first_height` model units or of the height a `y_plus` target gives at
//! the flow's Reynolds number (a turbulent flat plate's skin friction,
//! Schlichting's formula). A control that cannot be used (its values out of
//! range), matches no selected part, names a group with no faces there,
//! names neither a part nor a group, or is covered everywhere by later ones
//! is a `BL_CONTROL_IGNORED` warning.
//!
//! Stage 2: each part's summary counts its columns by how their marching
//! directions were found (`mesher_tet::layers::marching_directions`).
//!
//! Stage 3: each column's total height is its control's (the last listed
//! among its faces' controls), reduced where it does not fit
//! (`mesher_tet::layers::column_heights`: narrow gaps, converging columns,
//! corners, and spread to the neighbours); each cause of reduction in a part
//! is a `BL_LAYERS_REDUCED` warning at its worst column.
//!
//! Stage 4: the prisms are built layer by layer
//! (`mesher_tet::layers::build_layers`), a face's layers stopping below a
//! prism that would invert or cross the surface or other layers (one
//! `BL_COLLISION` warning per cause), and a face given fewer layers than
//! asked because a column of its has fewer recorded too.
//!
//! Milestone 23, stage 2: the core's surface over the layers
//! (`mesher_tet::layer_core::core_surface`): the surface with every column
//! vertex moved up to its level (the fewest layers of the faces around it),
//! the cells under each face collapsing to pyramids and tets where its
//! columns' levels differ; faces whose corners keep fewer layers are one
//! `BL_LAYERS_REDUCED` warning (`ramp`), and faces given fewer layers so
//! that the surface is clean one per cause.

use std::collections::BTreeSet;

/// The core's surface and the cells under it, as `mesher_tet::layer_core`
/// gives them.
pub use mesher_tet::layer_core::CoreSurface;
use mesher_tet::layer_core::{Lowering, core_surface};
/// The prisms built, as `mesher_tet::layers` gives them.
pub use mesher_tet::layers::Layers;
use mesher_tet::layers::{
    ColumnKind, ColumnSpec, DirectionParams, HeightParams, Reduction, Stop, build_layers,
    column_heights, marching_directions,
};

use crate::features::face_groups;
use crate::model::SurfaceModel;
use crate::repair::RepairedPart;
use crate::report::{
    DefectCode, JobConfig, LayerControl, LayerPatch, LayersSummary, Record, RecordLog, Stage,
};

/// The most layers a control may ask for.
pub const MAX_LAYERS: u32 = 200;

/// The skin-friction coefficient of a turbulent flat plate at Reynolds
/// number `reynolds` (Schlichting: `(2 log10 Re - 0.65)^-2.3`, for Reynolds
/// numbers up to about 10^9); `None` where the formula does not apply
/// (`2 log10 Re` at most 0.65, or not finite).
#[must_use]
pub fn skin_friction(reynolds: f64) -> Option<f64> {
    if !(reynolds.is_finite() && reynolds > 0.0) {
        return None;
    }
    let base = 2.0 * libm::log10(reynolds) - 0.65;
    if base.is_nan() || base <= 0.0 {
        return None;
    }
    let cf = libm::pow(base, -2.3);
    cf.is_finite().then_some(cf)
}

/// The first cell's height for a y+ target: `y+ L / (Re sqrt(Cf / 2))`, the
/// wall distance at which `y+` is reached when the friction velocity is
/// `U sqrt(Cf / 2)` and the kinematic viscosity `U L / Re`. With the
/// skin-friction coefficient used.
#[must_use]
pub fn first_height_for_y_plus(y_plus: f64, reynolds: f64, length: f64) -> Option<(f64, f64)> {
    let cf = skin_friction(reynolds)?;
    let h = y_plus * length / (reynolds * libm::sqrt(cf / 2.0));
    (h.is_finite() && h > 0.0).then_some((h, cf))
}

/// The height of `layers` layers together, the first `first` and each
/// `growth` times the one below.
#[must_use]
pub fn total_height(first: f64, growth: f64, layers: u32) -> f64 {
    if growth == 1.0 {
        first * f64::from(layers)
    } else {
        first * (libm::pow(growth, f64::from(layers)) - 1.0) / (growth - 1.0)
    }
}

/// Why a control's values cannot be used, if they cannot.
#[must_use]
pub fn invalid(c: &LayerControl) -> Option<&'static str> {
    let positive = |v: Option<f64>| v.is_some_and(|x| x > 0.0 && x.is_finite());
    if c.layers == 0 {
        return Some("`layers` must be at least 1");
    }
    if c.layers > MAX_LAYERS {
        return Some("`layers` must be at most 200");
    }
    if !(c.growth >= 1.0 && c.growth.is_finite()) {
        return Some("`growth` must be at least 1");
    }
    match (c.first_height, c.y_plus) {
        (Some(_), Some(_)) => Some("give `first_height` or `y_plus`, not both"),
        (None, None) => Some("give `first_height` or `y_plus`"),
        (Some(_), None) if !positive(c.first_height) => Some("`first_height` must be positive"),
        (Some(_), None) => None,
        (None, Some(_)) if !positive(c.y_plus) => Some("`y_plus` must be positive"),
        (None, Some(_)) if !positive(c.reynolds) || !positive(c.reference_length) => {
            Some("`y_plus` needs a positive `reynolds` and `reference_length`")
        }
        (None, Some(y)) => {
            let (Some(re), Some(l)) = (c.reynolds, c.reference_length) else {
                return Some("`y_plus` needs a positive `reynolds` and `reference_length`");
            };
            if first_height_for_y_plus(y, re, l).is_none() {
                Some("`reynolds` is too small for the skin-friction estimate")
            } else {
                None
            }
        }
    }
}

/// A usable control's first height and, for a y+ target, the skin-friction
/// coefficient it was estimated with.
#[must_use]
pub fn first_height(c: &LayerControl) -> Option<(f64, Option<f64>)> {
    if invalid(c).is_some() {
        return None;
    }
    match (c.first_height, c.y_plus, c.reynolds, c.reference_length) {
        (Some(h), _, _, _) => Some((h, None)),
        (None, Some(y), Some(re), Some(l)) => {
            first_height_for_y_plus(y, re, l).map(|(h, cf)| (h, Some(cf)))
        }
        _ => None,
    }
}

/// Whether a control's part matches `r` (by name or 1-based index).
fn names(c: &LayerControl, r: &RepairedPart) -> bool {
    c.part
        .as_deref()
        .is_none_or(|p| p == r.name || p.parse::<usize>().is_ok_and(|i| i == r.part + 1))
}

/// The control (its place in `config.layers`) each face of `r` takes: the
/// last usable one listed that names it; `None` for a face without layers.
#[must_use]
pub fn face_controls(
    model: &SurfaceModel,
    r: &RepairedPart,
    config: &JobConfig,
) -> Vec<Option<usize>> {
    let mut out = vec![None; r.faces.len()];
    if config.layers.is_empty() {
        return out;
    }
    let groups = config
        .layers
        .iter()
        .any(|c| c.group.is_some())
        .then(|| face_groups(model, r));
    for (i, c) in config.layers.iter().enumerate() {
        if invalid(c).is_some() || !names(c, r) || (c.part.is_none() && c.group.is_none()) {
            continue;
        }
        match (c.group.as_deref(), &groups) {
            (None, _) => out.iter_mut().for_each(|f| *f = Some(i)),
            (Some(g), Some(groups)) => {
                if let Some(id) = model.groups.iter().position(|n| n == g) {
                    for (f, &fg) in out.iter_mut().zip(groups) {
                        if fg == id as u32 {
                            *f = Some(i);
                        }
                    }
                }
            }
            (Some(_), None) => {}
        }
    }
    out
}

/// The layers `r`'s controls ask for, and what fits; `None` when no control
/// covers any of its faces. Each cause of reduction is a `BL_LAYERS_REDUCED`
/// record in `log`, each cause of a face stopping a `BL_COLLISION`.
pub fn part_layers(
    model: &SurfaceModel,
    r: &RepairedPart,
    config: &JobConfig,
    log: &mut RecordLog,
) -> Option<LayersSummary> {
    part_layer_mesh(model, r, config, log).map(|m| m.summary)
}

/// A part's layers: their summary, the prisms as built, and the core's
/// surface over them with the cells kept.
#[derive(Debug, Clone, PartialEq)]
pub struct PartLayerMesh {
    pub summary: LayersSummary,
    pub layers: Layers,
    pub core: CoreSurface,
}

/// [`part_layers`], with the prisms built and the core's surface.
pub fn part_layer_mesh(
    model: &SurfaceModel,
    r: &RepairedPart,
    config: &JobConfig,
    log: &mut RecordLog,
) -> Option<PartLayerMesh> {
    let controls = face_controls(model, r, config);
    let mut faces_of = vec![0u64; config.layers.len()];
    let mut vertices = BTreeSet::new();
    for (f, c) in r.faces.iter().zip(&controls) {
        if let Some(i) = *c {
            faces_of[i] += 1;
            vertices.extend(f.iter().copied());
        }
    }
    let faces: u64 = faces_of.iter().sum();
    if faces == 0 {
        return None;
    }
    let wall: Vec<bool> = controls.iter().map(Option::is_some).collect();
    let columns = marching_directions(&r.points, &r.faces, &wall, &DirectionParams::default());
    // Each column's control: the last listed among its faces'.
    let mut column_control: Vec<Option<usize>> = vec![None; columns.vertices.len()];
    for (f, c) in r.faces.iter().zip(&controls) {
        let Some(c) = *c else { continue };
        for &v in f {
            if let Ok(i) = columns.vertices.binary_search(&v) {
                column_control[i] = Some(column_control[i].map_or(c, |d| d.max(c)));
            }
        }
    }
    let asked: Vec<f64> = column_control
        .iter()
        .map(|c| {
            c.and_then(|c| {
                let control = &config.layers[c];
                first_height(control).map(|(h, _)| total_height(h, control.growth, control.layers))
            })
            .unwrap_or(0.0)
        })
        .collect();
    let heights = column_heights(
        &r.points,
        &r.faces,
        &wall,
        &columns,
        &asked,
        &HeightParams::default(),
    );
    record_reductions(r, &wall, &columns.vertices, &heights, log);
    let specs: Vec<ColumnSpec> = column_control
        .iter()
        .map(|c| {
            c.map_or(
                ColumnSpec {
                    layers: 0,
                    growth: 1.0,
                },
                |c| ColumnSpec {
                    layers: config.layers[c].layers,
                    growth: config.layers[c].growth,
                },
            )
        })
        .collect();
    let built = build_layers(&r.points, &r.faces, &wall, &columns, &heights, &specs);
    let core = core_surface(&r.points, &r.faces, &wall, &built);
    let asked_layers: Vec<u32> = controls
        .iter()
        .map(|c| c.map_or(0, |c| config.layers[c].layers))
        .collect();
    let fewer: Vec<usize> = (0..r.faces.len())
        .filter(|&f| built.face_allowed[f] < asked_layers[f])
        .collect();
    let full = (0..r.faces.len())
        .filter(|&f| asked_layers[f] > 0 && core.built[f] == asked_layers[f])
        .count();
    record_stops(r, &built, &asked_layers, &fewer, log);
    record_lowered(r, &built, &core, log);
    let patches = config
        .layers
        .iter()
        .zip(&faces_of)
        .enumerate()
        .filter(|&(_, (_, &n))| n > 0)
        .filter_map(|(i, (c, &n))| {
            let (first, cf) = first_height(c)?;
            Some(LayerPatch {
                control: i as u32 + 1,
                group: c.group.clone(),
                faces: n,
                layers: c.layers,
                growth: c.growth,
                first_height: first,
                total_height: total_height(first, c.growth, c.layers),
                y_plus: c.y_plus,
                skin_friction: cf,
            })
        })
        .collect();
    let summary = LayersSummary {
        faces,
        vertices: vertices.len() as u64,
        border_columns: (columns.count(ColumnKind::Border)
            + columns.count(ColumnKind::BorderCurved)) as u64,
        curved_border_columns: columns.count(ColumnKind::BorderCurved) as u64,
        corner_columns: columns.count(ColumnKind::Corner) as u64,
        worst_lean_degrees: columns.worst_lean_degrees(),
        reduced_columns: heights.reduced() as u64,
        smallest_height_ratio: heights.smallest_ratio(),
        prisms: core.wedges.len() as u64,
        full_faces: full as u64,
        fewer_layer_faces: fewer.len() as u64,
        stopped_faces: built.stops.len() as u64,
        lowered_faces: core.lowered.len() as u64,
        pyramids: core.pyramids.len() as u64,
        layer_tets: core.tets.len() as u64,
        ramped_faces: core.ramped(&r.faces, &built).len() as u64,
        core_faces: core.triangles.len() as u64,
        joined: false,
        core_tets: 0,
        steiner_points: 0,
        coned_cells: 0,
        quality: None,
        controls: patches,
    };
    Some(PartLayerMesh {
        summary,
        layers: built,
        core,
    })
}

/// One `BL_LAYERS_REDUCED` warning per cause of faces being given fewer
/// layers so that the core's surface closes, at the first face, listing
/// them all.
fn record_lowered(r: &RepairedPart, layers: &Layers, core: &CoreSurface, log: &mut RecordLog) {
    // Faces whose corners keep fewer layers than they do (a column's level
    // is the fewest of the faces around it): the layers ramp down across
    // them.
    let ramped = core.ramped(&r.faces, layers);
    if let Some(&first) = ramped.first() {
        let fewest = ramped
            .iter()
            .flat_map(|&f| r.faces[f as usize].iter().map(|&v| core.level(layers, v)))
            .min()
            .unwrap_or(0);
        log.push(
            Record::new(DefectCode::BlLayersReduced, Stage::VolumeMesh)
                .part(&r.name)
                .measured("cause", "ramp")
                .measured("faces", ramped.len() as u64)
                .measured("fewest_layers", u64::from(fewest))
                .faces(model_faces(r, ramped.iter().map(|&f| f as usize)))
                .point(centroid(r, first as usize))
                .hint("a neighbour of these faces has fewer layers: their columns there keep the neighbour's, so the layers ramp down across them (the cells above the lower corners pyramids and tets)"),
        );
    }
    for why in [Lowering::Lifted, Lowering::Cell, Lowering::Surface] {
        let faces: Vec<&(u32, u32, u32, Lowering)> =
            core.lowered.iter().filter(|l| l.3 == why).collect();
        let Some(&&(first, _, _, _)) = faces.first() else {
            continue;
        };
        let hint = match why {
            Lowering::Lifted => {
                "a face without layers beside these would turn over where its vertices rise up the columns: they keep a layer fewer, again until it does not"
            }
            Lowering::Cell => "a cell under these faces was not valid: they keep fewer layers",
            Lowering::Surface => {
                "the core's surface over these faces crossed itself: they keep a layer fewer, again until it does not"
            }
        };
        let from = faces.iter().map(|l| l.1).max().unwrap_or(0);
        let to = faces.iter().map(|l| l.2).min().unwrap_or(0);
        log.push(
            Record::new(DefectCode::BlLayersReduced, Stage::VolumeMesh)
                .part(&r.name)
                .measured("cause", why.as_str())
                .measured("faces", faces.len() as u64)
                .measured("built_layers", u64::from(from))
                .measured("given_layers", u64::from(to))
                .faces(model_faces(r, faces.iter().map(|l| l.0 as usize)))
                .point(centroid(r, first as usize))
                .hint(hint),
        );
    }
}

/// The centroid of face `f` of `r`.
fn centroid(r: &RepairedPart, f: usize) -> [f64; 3] {
    let [a, b, c] = r.faces[f].map(|v| r.points[v as usize]);
    [0, 1, 2].map(|k| (a[k] + b[k] + c[k]) / 3.0)
}

/// One `BL_LAYERS_REDUCED` warning (`fewer_layers`) for the faces given
/// fewer layers than asked because a column of theirs has fewer, and one
/// `BL_COLLISION` warning per cause of a face stopping, each at its first
/// face.
fn record_stops(
    r: &RepairedPart,
    built: &Layers,
    asked: &[u32],
    fewer: &[usize],
    log: &mut RecordLog,
) {
    if let Some(&f) = fewer.first() {
        log.push(
            Record::new(DefectCode::BlLayersReduced, Stage::VolumeMesh)
                .part(&r.name)
                .measured("cause", "fewer_layers")
                .measured("faces", fewer.len() as u64)
                .measured("asked_layers", u64::from(asked[f]))
                .measured("given_layers", u64::from(built.face_allowed[f]))
                .faces(model_faces(r, fewer.iter().copied()))
                .point(centroid(r, f))
                .hint("these faces get no more layers than the fewest of their columns: a corner's (none), or at a border with a control of fewer layers"),
        );
    }
    for why in [Stop::Invalid, Stop::Surface, Stop::Front] {
        let stopped: Vec<&(u32, u32, Stop)> = built.stops.iter().filter(|s| s.2 == why).collect();
        let Some(&&(f, k, _)) = stopped.iter().min_by_key(|s| (s.1, s.0)) else {
            continue;
        };
        let hint = match why {
            Stop::Invalid => {
                "a prism of these faces would invert (its columns cross or lean too far apart): their layers stop below it"
            }
            Stop::Surface => {
                "a prism of these faces would cross the surface: their layers stop below it"
            }
            Stop::Front => {
                "a prism of these faces would cross other layers: their layers stop below it"
            }
        };
        log.push(
            Record::new(DefectCode::BlCollision, Stage::VolumeMesh)
                .part(&r.name)
                .measured("cause", why.as_str())
                .measured("faces", stopped.len() as u64)
                .measured("layer", u64::from(k))
                .measured("given_layers", u64::from(k - 1))
                .measured("asked_layers", u64::from(asked[f as usize]))
                .faces(model_faces(r, stopped.iter().map(|s| s.0 as usize)))
                .point(centroid(r, f as usize))
                .hint(hint),
        );
    }
}

/// The model triangles the repaired faces `faces` came from (fill faces
/// have none), for a record's location.
fn model_faces(r: &RepairedPart, faces: impl Iterator<Item = usize>) -> Vec<u32> {
    faces
        .filter_map(|f| r.face_origin.get(f).copied().flatten())
        .collect()
}

/// One `BL_LAYERS_REDUCED` warning per cause of reduction in the part, at
/// its worst column (the smallest share of its asked height), with how many
/// columns it reduced, their model vertices (those that came from one) and
/// the model triangles of the wall faces around them (so that a remeshed
/// surface's columns, whose vertices came from none, are located too).
fn record_reductions(
    r: &RepairedPart,
    wall: &[bool],
    vertices: &[u32],
    heights: &mesher_tet::layers::Heights,
    log: &mut RecordLog,
) {
    let mut faces_at: Vec<Vec<usize>> = vec![Vec::new(); r.points.len()];
    for (f, t) in r.faces.iter().enumerate() {
        if wall.get(f).copied().unwrap_or(false) {
            for &v in t {
                if let Some(list) = faces_at.get_mut(v as usize) {
                    list.push(f);
                }
            }
        }
    }
    for why in [
        Reduction::Corner,
        Reduction::FacingLayers,
        Reduction::Gap,
        Reduction::Converging,
        Reduction::Border,
        Reduction::Neighbour,
    ] {
        let mut count = 0u64;
        let mut worst: Option<(f64, usize)> = None;
        let mut located = Vec::new();
        let mut around = Vec::new();
        for (i, &red) in heights.reductions.iter().enumerate() {
            if red != why {
                continue;
            }
            count += 1;
            if let Some(&v) = vertices.get(i) {
                around.extend(faces_at.get(v as usize).into_iter().flatten().copied());
            }
            if let Some(o) = vertices
                .get(i)
                .and_then(|&v| r.vertex_origin.get(v as usize).copied().flatten())
            {
                located.push(o);
            }
            let ratio = if heights.asked[i] > 0.0 {
                heights.given[i] / heights.asked[i]
            } else {
                1.0
            };
            if worst.is_none_or(|(w, _)| ratio < w) {
                worst = Some((ratio, i));
            }
        }
        let Some((ratio, i)) = worst else { continue };
        let hint = match why {
            Reduction::Corner => {
                "no direction sees every face with layers around these columns (sharp edges or corners): they get no layers, and their neighbours less"
            }
            Reduction::FacingLayers => {
                "the surface facing these columns has layers too: each side takes at most 0.4 of the gap"
            }
            Reduction::Gap => {
                "the surface facing these columns is near: they take at most 0.8 of the distance"
            }
            Reduction::Converging => {
                "these columns converge (a concave region): they stop before the layers' faces shrink to half"
            }
            Reduction::Border => {
                "these columns are on the border of the faces with layers: they rise at most 0.3 of the way across the faces beside them, which the core's surface lifts to their tops"
            }
            _ => "these columns are lowered so that heights change gradually beside reduced ones",
        };
        let mut rec = Record::new(DefectCode::BlLayersReduced, Stage::VolumeMesh)
            .part(&r.name)
            .measured("cause", why.as_str())
            .measured("columns", count)
            .measured("asked_height", heights.asked[i])
            .measured("given_height", heights.given[i])
            .measured("height_ratio", ratio)
            .vertex_set(located)
            .faces(model_faces(r, around.into_iter()))
            .hint(hint);
        if let Some(&v) = vertices.get(i) {
            rec = rec.point(r.points[v as usize]);
        }
        log.push(rec);
    }
}

/// Record the controls that took no effect.
pub fn record_ignored_controls(
    model: &SurfaceModel,
    repaired: &[RepairedPart],
    config: &JobConfig,
    log: &mut RecordLog,
) {
    if config.layers.is_empty() {
        return;
    }
    let taken: Vec<Vec<Option<usize>>> = repaired
        .iter()
        .map(|r| face_controls(model, r, config))
        .collect();
    for (i, c) in config.layers.iter().enumerate() {
        let parts: Vec<&RepairedPart> = repaired.iter().filter(|r| names(c, r)).collect();
        let reason = if let Some(why) = invalid(c) {
            Some(why)
        } else if c.part.is_none() && c.group.is_none() {
            Some(
                "it names neither a part nor a group (layers grow only where a control names them)",
            )
        } else if parts.is_empty() {
            Some("no selected part has this name or index")
        } else if let Some(g) = c.group.as_deref()
            && !model.groups.iter().position(|n| n == g).is_some_and(|id| {
                parts
                    .iter()
                    .any(|r| face_groups(model, r).contains(&(id as u32)))
            })
        {
            Some("no face of the selected parts is in this group")
        } else if !taken.iter().flatten().any(|&t| t == Some(i)) {
            Some("later controls cover every face it names")
        } else {
            None
        };
        if let Some(reason) = reason {
            let mut rec = Record::new(DefectCode::BlControlIgnored, Stage::Sizing)
                .measured("control", i as u64 + 1)
                .measured("layers", u64::from(c.layers))
                .measured("reason", reason)
                .hint("the boundary-layer control took no effect: its faces get no layers from it");
            if let Some(p) = &c.part {
                rec = rec.measured("part", p.clone());
            }
            if let Some(g) = &c.group {
                rec = rec.measured("group", g.clone());
            }
            log.push(rec);
        }
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::unwrap_used)]
    use super::*;

    #[test]
    fn stops_are_recorded_by_cause() {
        let r = RepairedPart {
            part: 0,
            name: "p".into(),
            points: vec![[0.0; 3], [3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]],
            faces: vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]],
            vertex_origin: vec![None; 4],
            face_origin: vec![None; 4],
            summary: crate::report::RepairSummary {
                faces_before: 4,
                faces_after: 4,
                vertices_before: 4,
                vertices_after: 4,
                gate_passed: true,
                rung: 1,
                components_before: 1,
                components_after: 1,
                euler_before: 2,
                euler_after: 2,
            },
        };
        let built = Layers {
            face_allowed: vec![3, 3, 3, 1],
            face_built: vec![1, 2, 1, 1],
            stops: vec![
                (0, 2, Stop::Front),
                (1, 3, Stop::Front),
                (2, 2, Stop::Invalid),
            ],
            ..Layers::default()
        };
        let mut log = RecordLog::new();
        record_stops(&r, &built, &[3, 3, 3, 3], &[3], &mut log);
        let rec = log.records();
        assert_eq!(rec.len(), 3);
        assert_eq!(rec[0].code, DefectCode::BlLayersReduced);
        assert_eq!(rec[0].measured["cause"], "fewer_layers");
        assert_eq!(rec[0].measured["given_layers"], 1);
        assert_eq!(rec[0].location.point, Some([1.0, 1.0, 1.0]));
        // Invalid first, then the front: two faces, the first at layer 2.
        assert_eq!(rec[1].code, DefectCode::BlCollision);
        assert_eq!(rec[1].measured["cause"], "invalid_prism");
        assert_eq!(rec[2].measured["cause"], "crosses_layers");
        assert_eq!(rec[2].measured["faces"], 2);
        assert_eq!(rec[2].measured["layer"], 2);
        assert_eq!(rec[2].measured["given_layers"], 1);
        assert_eq!(rec[2].location.point, Some([1.0, 1.0, 0.0]));
        assert_eq!(rec[2].part.as_deref(), Some("p"));
    }

    fn control(layers: u32, growth: f64) -> LayerControl {
        LayerControl {
            part: Some("p".into()),
            group: None,
            layers,
            growth,
            first_height: Some(0.01),
            y_plus: None,
            reynolds: None,
            reference_length: None,
        }
    }

    #[test]
    fn heights() {
        assert!((total_height(0.01, 1.0, 5) - 0.05).abs() < 1e-15);
        // 0.01 (1 + 2 + 4) = 0.07.
        assert!((total_height(0.01, 2.0, 3) - 0.07).abs() < 1e-15);
        // Re 10^6: 2 log10 Re - 0.65 = 11.35, Cf = 11.35^-2.3.
        let cf = skin_friction(1e6).unwrap();
        assert!((cf - libm::pow(11.35, -2.3)).abs() < 1e-15, "{cf}");
        assert!((cf - 0.003_75).abs() < 1e-4, "{cf}");
        let (h, used) = first_height_for_y_plus(1.0, 1e6, 1.0).unwrap();
        assert_eq!(used, cf);
        assert!(
            (h - 1.0 / (1e6 * libm::sqrt(cf / 2.0))).abs() < 1e-18,
            "{h}"
        );
        assert!((h - 2.31e-5).abs() < 1e-7, "{h}");
        // Twice the y+, twice the height; a longer body, a taller cell.
        assert!((first_height_for_y_plus(2.0, 1e6, 1.0).unwrap().0 - 2.0 * h).abs() < 1e-18);
        assert!(first_height_for_y_plus(1.0, 1e6, 3.0).unwrap().0 > h);
        assert!(skin_friction(1.0).is_none() && skin_friction(0.0).is_none());
        assert!(skin_friction(f64::NAN).is_none() && skin_friction(f64::INFINITY).is_none());
    }

    #[test]
    fn invalid_values() {
        assert_eq!(invalid(&control(5, 1.2)), None);
        assert_eq!(first_height(&control(5, 1.2)), Some((0.01, None)));
        assert!(invalid(&control(0, 1.2)).is_some());
        assert!(invalid(&control(MAX_LAYERS + 1, 1.2)).is_some());
        assert!(invalid(&control(5, 0.9)).is_some());
        assert!(invalid(&control(5, f64::NAN)).is_some());
        let mut c = control(5, 1.2);
        c.first_height = Some(-1.0);
        assert!(invalid(&c).is_some());
        c.first_height = None;
        assert!(invalid(&c).is_some(), "neither height nor y+");
        c.y_plus = Some(1.0);
        assert!(invalid(&c).is_some(), "y+ without a Reynolds number");
        c.reynolds = Some(1e6);
        assert!(invalid(&c).is_some(), "y+ without a reference length");
        c.reference_length = Some(2.0);
        assert_eq!(invalid(&c), None);
        let (h, cf) = first_height(&c).unwrap();
        assert_eq!(
            Some((h, cf.unwrap())),
            first_height_for_y_plus(1.0, 1e6, 2.0)
        );
        c.reynolds = Some(1.5);
        assert!(invalid(&c).is_some(), "Reynolds number too small");
        c.reynolds = Some(1e6);
        c.first_height = Some(0.01);
        assert!(invalid(&c).is_some(), "both height and y+");
        assert_eq!(first_height(&c), None);
    }
}
