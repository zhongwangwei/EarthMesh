//! Structured coarse-to-fine crystalline initialization on the sphere.
//!
//! Starts from an optimized `MotherGrid` (pristine `I_h` hexagonal crystal) and
//! applies Bank–Sherman–Weiser `1→4` Red-Green midpoint subdivision
//! octave-by-octave against `h*(x)`. Both the fine core and the coarse
//! far-field remain defect-free hexagonal lattices, and memory/work stay
//! `O(N_final)`.

use std::collections::{BTreeMap, BTreeSet};

use earthmesh_mesh::{CartesianPoint, MeshState, MESH_STATE_FIRST_ID};

use crate::certificate::AngleContractId;

use super::hybrid_polish::internal_angle_guard;
use super::scvt_lbfgs::{optimize_scvt_lbfgs_ex, ScvtOptConfig};
use super::size_field::SmoothSizeField;
use super::topology_cleanup::cleanup_degrees;
use super::{add_p, legalize_all_illegal_edges, normalize_p, unit_xyz};

#[inline]
fn edge_key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

/// Crystalline `1→4` Red-Green midpoint subdivision octave-by-octave with
/// progressive per-octave SCVT relaxation and dislocation cleanup.
/// Preserves placeholder slots `0..MESH_STATE_FIRST_ID` so the 12 original
/// icosahedral pentagon slot indices stay unchanged.
#[allow(clippy::too_many_arguments)]
pub(crate) fn refine_mesh_dyadic_crystal(
    mother_mesh: &MeshState,
    field: &SmoothSizeField,
    ico_pentagons: &mut [usize; 12],
    chosen_level: usize,
    angle_contract: AngleContractId,
    sphere_radius: f64,
    max_cells: usize,
    thresh_factor: f64,
) -> Result<MeshState, String> {
    let angle_guard = internal_angle_guard(angle_contract);
    let soft_lo = (angle_guard.0 + 2.25).min(43.5);
    let soft_hi = (angle_guard.1 - 5.5).max(75.0);
    let mut verts: Vec<CartesianPoint> = mother_mesh.vertices().to_vec();
    let mut tris: Vec<[usize; 3]> = mother_mesh.triangles().to_vec();

    for level in 1..=chosen_level {
        let h_thresh = thresh_factor * field.h_crystal * 2.0_f64.powi(-((level - 1) as i32));
        let mut red = vec![false; tris.len()];
        let mut split_edges = BTreeSet::new();

        for (t, &[a, b, c]) in tris.iter().enumerate().skip(MESH_STATE_FIRST_ID) {
            let (Some(pa), Some(pb), Some(pc)) =
                (unit_xyz(verts[a]), unit_xyz(verts[b]), unit_xyz(verts[c]))
            else {
                continue;
            };
            let Some(center) = normalize_p(add_p(add_p(pa, pb), pc)) else {
                continue;
            };
            if field.h_at(center) < h_thresh {
                red[t] = true;
                split_edges.insert(edge_key(a, b));
                split_edges.insert(edge_key(b, c));
                split_edges.insert(edge_key(c, a));
            }
        }

        if split_edges.is_empty() {
            continue;
        }

        // Bank–Sherman–Weiser Red-Green closure: any triangle with >= 2 split
        // edges is promoted to Red until fixed point.
        loop {
            let mut promoted = false;
            for (t, &[a, b, c]) in tris.iter().enumerate().skip(MESH_STATE_FIRST_ID) {
                if red[t] {
                    continue;
                }
                let e_ab = edge_key(a, b);
                let e_bc = edge_key(b, c);
                let e_ca = edge_key(c, a);
                let count = usize::from(split_edges.contains(&e_ab))
                    + usize::from(split_edges.contains(&e_bc))
                    + usize::from(split_edges.contains(&e_ca));
                if count >= 2 {
                    red[t] = true;
                    split_edges.insert(e_ab);
                    split_edges.insert(e_bc);
                    split_edges.insert(e_ca);
                    promoted = true;
                }
            }
            if !promoted {
                break;
            }
        }

        let live_verts = verts.len().saturating_sub(MESH_STATE_FIRST_ID);
        if live_verts.saturating_add(split_edges.len()) > max_cells {
            return Err(format!(
                "density_scvt dyadic crystal at level {level} needs {} vertices, exceeding budget {max_cells}",
                live_verts.saturating_add(split_edges.len())
            ));
        }

        // Allocate midpoint vertices deterministically in BTreeSet order.
        let mut mid_of = BTreeMap::new();
        verts.reserve(split_edges.len());
        for &(u, v) in &split_edges {
            let (Some(pu), Some(pv)) = (unit_xyz(verts[u]), unit_xyz(verts[v])) else {
                return Err(format!(
                    "density_scvt invalid endpoint while splitting edge ({u}, {v})"
                ));
            };
            let Some(pm) = normalize_p(add_p(pu, pv)) else {
                return Err(format!(
                    "density_scvt degenerate midpoint on edge ({u}, {v})"
                ));
            };
            let slot = verts.len();
            verts.push(CartesianPoint::new(
                pm[0] * sphere_radius,
                pm[1] * sphere_radius,
                pm[2] * sphere_radius,
            ));
            mid_of.insert((u, v), slot);
        }

        let mut next_tris = Vec::with_capacity(tris.len() + split_edges.len() * 2);
        next_tris.push([0, 0, 0]);
        next_tris.push([0, 0, 0]);

        for (t, &[a, b, c]) in tris.iter().enumerate().skip(MESH_STATE_FIRST_ID) {
            if red[t] {
                let mab = mid_of[&edge_key(a, b)];
                let mbc = mid_of[&edge_key(b, c)];
                let mca = mid_of[&edge_key(c, a)];
                next_tris.push([a, mab, mca]);
                next_tris.push([mab, b, mbc]);
                next_tris.push([mca, mbc, c]);
                next_tris.push([mab, mbc, mca]);
            } else if let Some(&m) = mid_of.get(&edge_key(a, b)) {
                next_tris.push([a, m, c]);
                next_tris.push([m, b, c]);
            } else if let Some(&m) = mid_of.get(&edge_key(b, c)) {
                next_tris.push([b, m, a]);
                next_tris.push([m, c, a]);
            } else if let Some(&m) = mid_of.get(&edge_key(c, a)) {
                next_tris.push([c, m, b]);
                next_tris.push([m, a, b]);
            } else {
                next_tris.push([a, b, c]);
            }
        }

        tris = next_tris;

        // Progressive octave relaxation + dislocation cleanup keeps green-edge
        // defects from compounding across deep hierarchies (L5–L20).
        if level < chosen_level {
            let mut step_mesh = MeshState::from_parts(verts, tris).map_err(|errs| {
                format!("density_scvt dyadic crystal level {level} invalid: {errs:?}")
            })?;
            let _ = legalize_all_illegal_edges(&mut step_mesh, 16);
            let octave_h_min = field.h_crystal * 2.0_f64.powi(-(level.min(60) as i32));
            let octave_field = field.with_min_spacing(octave_h_min);
            optimize_scvt_lbfgs_ex(
                &mut step_mesh,
                &octave_field,
                sphere_radius,
                6,
                60,
                ScvtOptConfig {
                    beta: 1.0,
                    quad_depth: 0,
                    max_step_factor: 0.25,
                    degree_bounded: true,
                    soft_angle_barrier: Some((soft_lo, soft_hi, 80.0)),
                    ..ScvtOptConfig::default()
                },
            );
            cleanup_degrees(
                &mut step_mesh,
                &octave_field,
                ico_pentagons,
                sphere_radius,
                8,
                max_cells,
            );
            let _ = legalize_all_illegal_edges(&mut step_mesh, 8);

            // Compact active vertices and triangles into flat (verts, tris),
            // preserving placeholder slots 0..MESH_STATE_FIRST_ID and remapping
            // ico_pentagons so deleted degree-3/4 slots are never resurrected
            // as degree-0 orphans by MeshState::from_parts on the next octave.
            let old_verts = step_mesh.vertices();
            let mut slot_map = vec![usize::MAX; old_verts.len()];
            let mut new_verts = Vec::with_capacity(step_mesh.vertex_count() + MESH_STATE_FIRST_ID);
            new_verts.extend_from_slice(&old_verts[..MESH_STATE_FIRST_ID]);
            for slot in step_mesh.active_vertex_slots() {
                slot_map[slot] = new_verts.len();
                new_verts.push(old_verts[slot]);
            }
            for p in ico_pentagons.iter_mut() {
                let mapped = *slot_map.get(*p).unwrap_or(&usize::MAX);
                *p = if mapped == usize::MAX { 0 } else { mapped };
            }
            let mut live_tris =
                Vec::with_capacity(step_mesh.triangle_count() + MESH_STATE_FIRST_ID);
            for _ in 0..MESH_STATE_FIRST_ID {
                live_tris.push([0, 0, 0]);
            }
            for t in step_mesh.active_triangle_slots() {
                let [a, b, c] = step_mesh.triangles()[t];
                live_tris.push([slot_map[a], slot_map[b], slot_map[c]]);
            }
            verts = new_verts;
            tris = live_tris;
        }
    }

    let mut mesh = MeshState::from_parts(verts, tris)
        .map_err(|errs| format!("density_scvt dyadic crystal MeshState invalid: {errs:?}"))?;
    let _ = legalize_all_illegal_edges(&mut mesh, 16);
    cleanup_degrees(
        &mut mesh,
        field,
        ico_pentagons,
        sphere_radius,
        10,
        max_cells,
    );
    let _ = legalize_all_illegal_edges(&mut mesh, 8);
    Ok(mesh)
}
