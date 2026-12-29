//! Angle-window closure and scale-normalized `Hybrid HR95 + SCVT` polish.
//!
//! Moves vertices strictly inside the angle contract window while keeping all
//! incident triangles positively oriented and locally Delaunay.

use earthmesh_mesh::{
    compute_hr95_energy_and_gradients, orientation_on_sphere, CartesianPoint, MeshState, Sign,
};
use rayon::prelude::*;

use crate::certificate::{spherical_triangle_angles, AngleContract, AngleContractId};

use super::scvt_lbfgs::{
    evaluate_scvt_moments_ex, fan_edges_legal, local_min_edge_lengths, ActiveLayout,
};
use super::size_field::SmoothSizeField;
use super::{
    add_p, arc_unit, legalize_degree_bounded, mag_p, normalize_p, project_tangent, scale_p, sub_p,
    triangle_circumcenter_unit, unit_xyz, vertex_degrees, AreaBounds, P,
};

/// Internal angle window guards slightly tighter than the final delivery contract.
pub(crate) fn internal_angle_guard(contract: AngleContractId) -> (f64, f64) {
    let w = AngleContract::for_id(contract).final_delivery;
    (w.minimum_degrees + 0.25, w.maximum_degrees - 0.25)
}

fn tri_angle_bounds(verts: &[CartesianPoint], tri: [usize; 3]) -> Option<(f64, f64)> {
    let pts = [verts[tri[0]], verts[tri[1]], verts[tri[2]]];
    if !matches!(
        orientation_on_sphere(pts[0], pts[1], pts[2]),
        Ok(Sign::Positive)
    ) {
        return None;
    }
    let a = spherical_triangle_angles(pts)?;
    let lo = a[0].min(a[1]).min(a[2]);
    let hi = a[0].max(a[1]).max(a[2]);
    Some((lo, hi))
}

fn angle_margin(lo: f64, hi: f64, lo_guard: f64, hi_guard: f64) -> f64 {
    (lo - lo_guard).min(hi_guard - hi)
}

/// Close any triangles outside `[lo_guard, hi_guard]` via vertex moves
/// toward ring centroids, obtuse-corner bisector push, and 1-ring tangent
/// compass search with backtracking. Returns remaining offending triangles.
pub(crate) fn close_angle_window(
    mesh: &mut MeshState,
    contract: AngleContractId,
    sphere_radius: f64,
    max_rounds: usize,
) -> usize {
    let (lo_guard, hi_guard) = internal_angle_guard(contract);
    let mut remaining = count_triangles_outside(mesh, lo_guard, hi_guard);
    if remaining == 0 {
        return 0;
    }

    let rounds = max_rounds.max(36);
    for round in 0..rounds {
        let layout = ActiveLayout::build(mesh);
        let mut offending_verts = vec![false; mesh.vertices().len()];
        let mut any_bad = false;
        for &t in &layout.active_tris {
            let tri = mesh.triangles()[t];
            let ok = tri_angle_bounds(mesh.vertices(), tri)
                .is_some_and(|(lo, hi)| lo >= lo_guard && hi <= hi_guard);
            if !ok {
                any_bad = true;
                for &v in &tri {
                    offending_verts[v] = true;
                }
            }
        }
        if !any_bad {
            break;
        }

        // Expand active halo by 1 ring once only stubborn triangles remain (or after round 3)
        // so neighboring vertices can make room for the last 1-2 degrees.
        if round >= 3 || remaining <= 40 {
            let base = offending_verts.clone();
            for &t in &layout.active_tris {
                let tri = mesh.triangles()[t];
                if tri.iter().any(|&v| base[v]) {
                    for &v in &tri {
                        offending_verts[v] = true;
                    }
                }
            }
        }

        let use_compass = round >= 2 || remaining <= 30;
        let mut moved_any = false;
        for &site in &layout.slots {
            if !offending_verts[site] {
                continue;
            }
            let seed = layout.seeds[site];
            if seed == usize::MAX {
                continue;
            }
            let Ok(fan) = mesh.triangle_fan_from(site, seed) else {
                continue;
            };
            let Some(p0) = unit_xyz(mesh.vertices()[site]) else {
                continue;
            };
            // Current worst margin and candidate directions.
            let mut cur_margin = f64::INFINITY;
            let mut avg = [0.0_f64; 3];
            let mut n_ring = 0.0_f64;
            let mut local_min_l = f64::INFINITY;
            let mut worst_push = [0.0_f64; 3];
            let mut worst_tri_margin = f64::INFINITY;
            for &t in &fan {
                let tri = mesh.triangles()[t];
                let pts = [
                    mesh.vertices()[tri[0]],
                    mesh.vertices()[tri[1]],
                    mesh.vertices()[tri[2]],
                ];
                let tm = if let Some((lo, hi)) = tri_angle_bounds(mesh.vertices(), tri) {
                    angle_margin(lo, hi, lo_guard, hi_guard)
                } else {
                    -180.0
                };
                cur_margin = cur_margin.min(tm);
                if tm < worst_tri_margin {
                    worst_tri_margin = tm;
                    if let (Some(angs), Some(pos)) = (
                        spherical_triangle_angles(pts),
                        tri.iter().position(|&v| v == site),
                    ) {
                        let a_here = angs[pos];
                        let o1 = tri[(pos + 1) % 3];
                        let o2 = tri[(pos + 2) % 3];
                        if let (Some(p1), Some(p2)) =
                            (unit_xyz(mesh.vertices()[o1]), unit_xyz(mesh.vertices()[o2]))
                        {
                            if let Some(mid) = normalize_p(add_p(p1, p2)) {
                                // Obtuse corner: pull away from opposite edge; sharp corner: pull toward it.
                                let sign = if a_here > hi_guard {
                                    -1.0
                                } else if a_here < lo_guard {
                                    1.0
                                } else {
                                    0.0
                                };
                                if sign != 0.0 {
                                    worst_push = project_tangent(scale_p(sub_p(mid, p0), sign), p0);
                                }
                            }
                        }
                    }
                }
                for &nb in &tri {
                    if nb != site {
                        if let Some(pn) = unit_xyz(mesh.vertices()[nb]) {
                            avg = add_p(avg, pn);
                            n_ring += 1.0;
                            local_min_l = local_min_l.min(mag_p(sub_p(pn, p0)));
                        }
                    }
                }
            }
            if n_ring <= 0.0 || !local_min_l.is_finite() || local_min_l <= 0.0 {
                continue;
            }
            let orig_cart = mesh.vertices()[site];
            let orig_legal = fan_edges_legal(mesh, &fan);
            let mut best_u: Option<P> = None;
            let mut best_margin = cur_margin;

            let try_dir = |mesh: &mut MeshState,
                           dir: P,
                           scales: &[f64],
                           best_u: &mut Option<P>,
                           best_margin: &mut f64| {
                let dn = mag_p(dir);
                if !dn.is_finite() || dn <= 1.0e-12 {
                    return;
                }
                for &s in scales {
                    let step = scale_p(dir, s);
                    let Some(cand_u) = normalize_p(add_p(p0, step)) else {
                        continue;
                    };
                    mesh.move_vertex(
                        site,
                        CartesianPoint::new(
                            cand_u[0] * sphere_radius,
                            cand_u[1] * sphere_radius,
                            cand_u[2] * sphere_radius,
                        ),
                    );
                    let mut next_margin = f64::INFINITY;
                    let mut ok_ori = true;
                    for &t in &fan {
                        match tri_angle_bounds(mesh.vertices(), mesh.triangles()[t]) {
                            Some((lo, hi)) => {
                                next_margin =
                                    next_margin.min(angle_margin(lo, hi, lo_guard, hi_guard));
                            }
                            None => {
                                ok_ori = false;
                                break;
                            }
                        }
                    }
                    if ok_ori
                        && next_margin > *best_margin + 1.0e-5
                        && (!orig_legal || fan_edges_legal(mesh, &fan))
                    {
                        *best_margin = next_margin;
                        *best_u = Some(cand_u);
                    }
                }
            };

            if let Some(target) = normalize_p(scale_p(avg, 1.0 / n_ring)) {
                let dir = project_tangent(sub_p(target, p0), p0);
                try_dir(
                    mesh,
                    dir,
                    &[0.6, 0.3, 0.15, 0.075],
                    &mut best_u,
                    &mut best_margin,
                );
            }
            if mag_p(worst_push) > 1.0e-12 {
                try_dir(
                    mesh,
                    worst_push,
                    &[0.5, 0.25, 0.12, 0.06],
                    &mut best_u,
                    &mut best_margin,
                );
            }
            if use_compass && best_u.is_none() {
                // Build orthonormal tangent basis (e1, e2) at p0 and run 8-way compass search.
                let ref_v = if p0[2].abs() < 0.9 {
                    [0.0, 0.0, 1.0]
                } else {
                    [1.0, 0.0, 0.0]
                };
                if let Some(e1) = normalize_p(super::cross_p(p0, ref_v)) {
                    let e2 = super::cross_p(p0, e1);
                    let step_base = 0.08 * local_min_l;
                    for k in 0..8 {
                        let ang = (k as f64) * std::f64::consts::FRAC_PI_4;
                        let dir = add_p(
                            scale_p(e1, ang.cos() * step_base),
                            scale_p(e2, ang.sin() * step_base),
                        );
                        try_dir(mesh, dir, &[1.0, 0.5, 0.25], &mut best_u, &mut best_margin);
                    }
                }
            }

            if let Some(bu) = best_u {
                mesh.move_vertex(
                    site,
                    CartesianPoint::new(
                        bu[0] * sphere_radius,
                        bu[1] * sphere_radius,
                        bu[2] * sphere_radius,
                    ),
                );
                moved_any = true;
            } else {
                mesh.move_vertex(site, orig_cart);
            }
        }

        // Only run degree-bounded legalization after close rounds so deg=7 cannot become deg=8.
        if round % 3 == 2 {
            let _ = legalize_degree_bounded(mesh, 4);
        }
        remaining = count_triangles_outside(mesh, lo_guard, hi_guard);
        if remaining == 0 || !moved_any {
            break;
        }
    }
    if remaining > 0 {
        let _ = legalize_degree_bounded(mesh, 8);
    }
    if remaining > 0 && remaining <= 64 {
        close_stubborn_angle_patch(mesh, contract, sphere_radius, 48);
        remaining = count_triangles_outside(mesh, lo_guard, hi_guard);
    }

    remaining
}

/// Cooperative multi-ring angle-window fallback invoked ONLY when Phase 1 of
/// `close_angle_window` finishes with a small stubborn set (<= 64 triangles).
/// Allows relaxed neighbors to give up slack via a smooth soft-min energy
/// while strictly keeping every already-valid triangle inside `[lo_safe, hi_safe]`.
fn close_stubborn_angle_patch(
    mesh: &mut MeshState,
    contract: AngleContractId,
    sphere_radius: f64,
    max_rounds: usize,
) {
    let w = AngleContract::for_id(contract).final_delivery;
    let lo_safe = w.minimum_degrees + 0.04;
    let hi_safe = w.maximum_degrees - 0.04;
    let (lo_target, hi_target) = internal_angle_guard(contract);
    let debug = std::env::var("EARTHMESH_DENSITY_SCVT_DEBUG").as_deref() == Ok("1");

    let tri_penalty = |lo: f64, hi: f64| -> f64 {
        let hard_lo = (lo_safe - lo).max(0.0);
        let hard_hi = (hi - hi_safe).max(0.0);
        let soft_lo = (lo_target - lo).max(0.0);
        let soft_hi = (hi - hi_target).max(0.0);
        let margin_safe = (lo - lo_safe).min(hi_safe - hi).clamp(-10.0, 20.0);
        1.0e4 * (hard_lo * hard_lo + hard_hi * hard_hi)
            + 20.0 * (soft_lo * soft_lo + soft_hi * soft_hi)
            + (-1.5 * margin_safe).exp()
    };

    let eval_fan = |m: &MeshState, fan: &[usize]| -> Option<(f64, f64, Vec<bool>)> {
        let verts = m.vertices();
        let tris = m.triangles();
        let mut energy = 0.0_f64;
        let mut worst_safe = f64::INFINITY;
        let mut safe_flags = Vec::with_capacity(fan.len());
        for &t in fan {
            let (lo, hi) = tri_angle_bounds(verts, tris[t])?;
            let ms = (lo - lo_safe).min(hi_safe - hi);
            worst_safe = worst_safe.min(ms);
            safe_flags.push(lo >= lo_safe && hi <= hi_safe);
            energy += tri_penalty(lo, hi);
        }
        Some((energy, worst_safe, safe_flags))
    };

    for round in 0..max_rounds {
        let layout = ActiveLayout::build(mesh);
        let mut offending_tris = Vec::new();
        let mut patch_verts = vec![false; mesh.vertices().len()];
        for &t in &layout.active_tris {
            let tri = mesh.triangles()[t];
            let ok = tri_angle_bounds(mesh.vertices(), tri)
                .is_some_and(|(lo, hi)| lo >= lo_safe && hi <= hi_safe);
            if !ok {
                offending_tris.push(t);
                for &v in &tri {
                    patch_verts[v] = true;
                }
            }
        }
        if offending_tris.is_empty() {
            if debug {
                eprintln!("[density_scvt] stubborn angle patch closed at round {round}");
            }
            break;
        }
        for _ in 0..3 {
            let base = patch_verts.clone();
            for &t in &layout.active_tris {
                let tri = mesh.triangles()[t];
                if tri.iter().any(|&v| base[v]) {
                    for &v in &tri {
                        patch_verts[v] = true;
                    }
                }
            }
        }

        let mut moved_any = false;
        for &site in &layout.slots {
            if !patch_verts[site] {
                continue;
            }
            let seed = layout.seeds[site];
            if seed == usize::MAX {
                continue;
            }
            let Ok(fan) = mesh.triangle_fan_from(site, seed) else {
                continue;
            };
            let Some(p0) = unit_xyz(mesh.vertices()[site]) else {
                continue;
            };
            let Some((orig_energy, orig_worst_safe, orig_safe_flags)) = eval_fan(mesh, &fan) else {
                continue;
            };
            let orig_legal = fan_edges_legal(mesh, &fan);

            let mut avg = [0.0_f64; 3];
            let mut n_ring = 0.0_f64;
            let mut local_min_l = f64::INFINITY;
            let mut worst_push = [0.0_f64; 3];
            let mut worst_ms = f64::INFINITY;
            for &t in &fan {
                let tri = mesh.triangles()[t];
                let pts = [
                    mesh.vertices()[tri[0]],
                    mesh.vertices()[tri[1]],
                    mesh.vertices()[tri[2]],
                ];
                if let (Some((lo, hi)), Some(angs), Some(pos)) = (
                    tri_angle_bounds(mesh.vertices(), tri),
                    spherical_triangle_angles(pts),
                    tri.iter().position(|&v| v == site),
                ) {
                    let ms = (lo - lo_safe).min(hi_safe - hi);
                    if ms < worst_ms {
                        worst_ms = ms;
                        let a_here = angs[pos];
                        let o1 = tri[(pos + 1) % 3];
                        let o2 = tri[(pos + 2) % 3];
                        if let (Some(p1), Some(p2)) =
                            (unit_xyz(mesh.vertices()[o1]), unit_xyz(mesh.vertices()[o2]))
                        {
                            if let Some(mid) = normalize_p(add_p(p1, p2)) {
                                let sign = if a_here > hi_target {
                                    -1.0
                                } else if a_here < lo_target {
                                    1.0
                                } else {
                                    0.0
                                };
                                if sign != 0.0 {
                                    worst_push = project_tangent(scale_p(sub_p(mid, p0), sign), p0);
                                }
                            }
                        }
                    }
                }
                for &nb in &tri {
                    if nb != site {
                        if let Some(pn) = unit_xyz(mesh.vertices()[nb]) {
                            avg = add_p(avg, pn);
                            n_ring += 1.0;
                            local_min_l = local_min_l.min(mag_p(sub_p(pn, p0)));
                        }
                    }
                }
            }
            if n_ring <= 0.0 || !local_min_l.is_finite() || local_min_l <= 0.0 {
                continue;
            }

            let orig_cart = mesh.vertices()[site];
            let mut best_u: Option<P> = None;
            let mut best_energy = orig_energy;

            let try_dir = |m: &mut MeshState,
                           dir: P,
                           scales: &[f64],
                           best_u: &mut Option<P>,
                           best_energy: &mut f64| {
                let dn = mag_p(dir);
                if !dn.is_finite() || dn <= 1.0e-12 {
                    return;
                }
                for &s in scales {
                    let Some(cand_u) = normalize_p(add_p(p0, scale_p(dir, s))) else {
                        continue;
                    };
                    m.move_vertex(
                        site,
                        CartesianPoint::new(
                            cand_u[0] * sphere_radius,
                            cand_u[1] * sphere_radius,
                            cand_u[2] * sphere_radius,
                        ),
                    );
                    if orig_legal && !fan_edges_legal(m, &fan) {
                        continue;
                    }
                    let mut cand_energy = 0.0_f64;
                    let mut cand_worst_safe = f64::INFINITY;
                    let mut ok = true;
                    for (&t, &was_safe) in fan.iter().zip(orig_safe_flags.iter()) {
                        let Some((lo, hi)) = tri_angle_bounds(m.vertices(), m.triangles()[t])
                        else {
                            ok = false;
                            break;
                        };
                        if was_safe && (lo < lo_safe || hi > hi_safe) {
                            ok = false;
                            break;
                        }
                        let ms = (lo - lo_safe).min(hi_safe - hi);
                        cand_worst_safe = cand_worst_safe.min(ms);
                        cand_energy += tri_penalty(lo, hi);
                    }
                    if ok
                        && cand_worst_safe >= orig_worst_safe - 1.0e-9
                        && cand_energy < *best_energy - 1.0e-7
                    {
                        *best_energy = cand_energy;
                        *best_u = Some(cand_u);
                    }
                }
            };

            if let Some(target) = normalize_p(scale_p(avg, 1.0 / n_ring)) {
                let dir = project_tangent(sub_p(target, p0), p0);
                try_dir(
                    mesh,
                    dir,
                    &[0.5, 0.25, 0.12, 0.06],
                    &mut best_u,
                    &mut best_energy,
                );
            }
            if mag_p(worst_push) > 1.0e-12 {
                try_dir(
                    mesh,
                    worst_push,
                    &[0.5, 0.25, 0.12, 0.06],
                    &mut best_u,
                    &mut best_energy,
                );
            }
            let ref_v = if p0[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            if let Some(e1) = normalize_p(super::cross_p(p0, ref_v)) {
                let e2 = super::cross_p(p0, e1);
                for k in 0..16 {
                    let ang = (k as f64) * (std::f64::consts::PI / 8.0);
                    let dir = add_p(
                        scale_p(e1, ang.cos() * local_min_l),
                        scale_p(e2, ang.sin() * local_min_l),
                    );
                    try_dir(
                        mesh,
                        dir,
                        &[0.16, 0.08, 0.04, 0.02, 0.01, 0.004],
                        &mut best_u,
                        &mut best_energy,
                    );
                }
            }

            if let Some(bu) = best_u {
                mesh.move_vertex(
                    site,
                    CartesianPoint::new(
                        bu[0] * sphere_radius,
                        bu[1] * sphere_radius,
                        bu[2] * sphere_radius,
                    ),
                );
                moved_any = true;
            } else {
                mesh.move_vertex(site, orig_cart);
            }
        }

        let mut flipped_any = false;
        if round % 4 == 3 || !moved_any {
            let _ = legalize_degree_bounded(mesh, 4);
            for &t in &offending_tris {
                if !mesh.is_triangle_live(t) {
                    continue;
                }
                let tri_a = mesh.triangles()[t];
                let Some((lo_a, hi_a)) = tri_angle_bounds(mesh.vertices(), tri_a) else {
                    continue;
                };
                if lo_a >= lo_safe && hi_a <= hi_safe {
                    continue;
                }
                for corner in 0..3 {
                    let nb = mesh.neighbours()[t][corner];
                    if nb == 0 || !mesh.is_triangle_live(nb) || nb == t {
                        continue;
                    }
                    let tri_b = mesh.triangles()[nb];
                    let Some((lo_b, hi_b)) = tri_angle_bounds(mesh.vertices(), tri_b) else {
                        continue;
                    };
                    let v_opp_a = tri_a[corner];
                    let e0 = tri_a[(corner + 1) % 3];
                    let e1 = tri_a[(corner + 2) % 3];
                    let Some(v_opp_b) = tri_b.iter().copied().find(|&x| x != e0 && x != e1) else {
                        continue;
                    };
                    let deg_e0 = mesh.triangle_fan_from(e0, t).map(|f| f.len()).unwrap_or(0);
                    let deg_e1 = mesh.triangle_fan_from(e1, t).map(|f| f.len()).unwrap_or(0);
                    let deg_opp_a = mesh
                        .triangle_fan_from(v_opp_a, t)
                        .map(|f| f.len())
                        .unwrap_or(0);
                    let deg_opp_b = mesh
                        .triangle_fan_from(v_opp_b, nb)
                        .map(|f| f.len())
                        .unwrap_or(0);
                    if !(deg_e0 >= 6 && deg_e1 >= 6 && deg_opp_a <= 6 && deg_opp_b <= 6) {
                        continue;
                    }
                    let old_margin = angle_margin(lo_a, hi_a, lo_safe, hi_safe)
                        .min(angle_margin(lo_b, hi_b, lo_safe, hi_safe));
                    let new_a = [v_opp_a, e0, v_opp_b];
                    let new_b = [v_opp_a, v_opp_b, e1];
                    let (Some((nlo_a, nhi_a)), Some((nlo_b, nhi_b))) = (
                        tri_angle_bounds(mesh.vertices(), new_a),
                        tri_angle_bounds(mesh.vertices(), new_b),
                    ) else {
                        continue;
                    };
                    let new_margin = angle_margin(nlo_a, nhi_a, lo_safe, hi_safe)
                        .min(angle_margin(nlo_b, nhi_b, lo_safe, hi_safe));
                    if new_margin > old_margin + 1.0e-5
                        && matches!(mesh.edge_is_illegal(t, corner), Ok(true))
                        && mesh.flip_edge(t, corner).is_ok()
                    {
                        flipped_any = true;
                        break;
                    }
                }
            }
        }
        if !moved_any && !flipped_any {
            if debug {
                let rem = offending_tris.len();
                eprintln!(
                    "[density_scvt] stubborn angle patch stalled at round {round} (rem={rem})"
                );
            }
            break;
        }
    }
}

pub(crate) fn count_triangles_outside(mesh: &MeshState, lo_guard: f64, hi_guard: f64) -> usize {
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    mesh.active_triangle_slots()
        .filter(|&t| {
            !tri_angle_bounds(verts, tris[t])
                .is_some_and(|(lo, hi)| lo >= lo_guard && hi <= hi_guard)
        })
        .count()
}

/// Collect interior shared edges `(c0, c1, tri0, tri1)` for `compute_hr95_energy_and_gradients`.
fn collect_interior_edges(mesh: &MeshState) -> Vec<(usize, usize, usize, usize)> {
    let tris = mesh.triangles();
    let nbrs = mesh.neighbours();
    let mut edges = Vec::with_capacity(mesh.triangle_count() * 3 / 2);
    for t0 in mesh.active_triangle_slots() {
        let tri0 = tris[t0];
        let nb0 = nbrs[t0];
        for corner in 0..3 {
            let t1 = nb0[corner];
            if t1 == 0 || t1 <= t0 || !mesh.is_triangle_live(t1) {
                continue;
            }
            let c0 = tri0[(corner + 1) % 3];
            let c1 = tri0[(corner + 2) % 3];
            edges.push((c0, c1, t0, t1));
        }
    }
    edges
}

fn local_dual_area(mesh: &MeshState, site: usize, seed: usize) -> Option<f64> {
    let fan = mesh.triangle_fan_from(site, seed).ok()?;
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    let mut area = 0.0_f64;
    for &t in &fan {
        let tri = tris[t];
        let pos = tri.iter().position(|&v| v == site)?;
        let p0 = unit_xyz(verts[tri[pos]])?;
        let p1 = unit_xyz(verts[tri[(pos + 1) % 3]])?;
        let p2 = unit_xyz(verts[tri[(pos + 2) % 3]])?;
        let c = triangle_circumcenter_unit(p0, p1, p2)?;
        let ma = normalize_p(add_p(p0, p1))?;
        let mb = normalize_p(add_p(p0, p2))?;
        area += super::scvt_lbfgs::fast_spherical_triangle_area_unit(p0, ma, c)
            + super::scvt_lbfgs::fast_spherical_triangle_area_unit(p0, mb, c);
    }
    Some(area)
}

fn local_dual_ar_cv(mesh: &MeshState, fan: &[usize]) -> Option<(f64, f64)> {
    let m = fan.len();
    if m < 3 {
        return None;
    }
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    let mut ccs = Vec::with_capacity(m);
    for &t in fan {
        let [a, b, c] = tris[t];
        ccs.push(triangle_circumcenter_unit(
            unit_xyz(verts[a])?,
            unit_xyz(verts[b])?,
            unit_xyz(verts[c])?,
        )?);
    }
    let mut dv_min = f64::INFINITY;
    let mut dv_max = 0.0_f64;
    let mut sum = 0.0_f64;
    let mut dvs = Vec::with_capacity(m);
    for k in 0..m {
        let d = arc_unit(ccs[k], ccs[(k + 1) % m]);
        if !d.is_finite() {
            return None;
        }
        dv_min = dv_min.min(d);
        dv_max = dv_max.max(d);
        sum += d;
        dvs.push(d);
    }
    let mean = sum / m as f64;
    if dv_min <= 1.0e-30 || mean <= 1.0e-30 {
        return None;
    }
    let var = dvs.iter().map(|&d| (d - mean) * (d - mean)).sum::<f64>() / m as f64;
    let cv = var.max(0.0).sqrt() / mean;
    Some((dv_max / dv_min, cv))
}

fn local_uniform_centroid_and_off(
    mesh: &MeshState,
    site: usize,
    fan: &[usize],
) -> Option<(P, f64)> {
    let m = fan.len();
    if m < 3 {
        return None;
    }
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    let p0 = unit_xyz(verts[site])?;
    let cp = |p: P| CartesianPoint::new(p[0], p[1], p[2]);
    let c0 = cp(p0);
    let mut ccs = Vec::with_capacity(m);
    for &t in fan {
        let [a, b, c] = tris[t];
        ccs.push(triangle_circumcenter_unit(
            unit_xyz(verts[a])?,
            unit_xyz(verts[b])?,
            unit_xyz(verts[c])?,
        )?);
    }
    let mut area_sum = 0.0_f64;
    let mut cent_num = [0.0_f64; 3];
    for k in 0..m {
        let va = ccs[k];
        let vb = ccs[(k + 1) % m];
        let a = earthmesh_mesh::spherical_triangle_area_unit([c0, cp(va), cp(vb)]);
        if !a.is_finite() || a <= 0.0 {
            continue;
        }
        let w = a / 3.0;
        area_sum += a;
        cent_num = add_p(cent_num, scale_p(add_p(add_p(p0, va), vb), w));
    }
    if area_sum <= 1.0e-30 {
        return None;
    }
    let cent = normalize_p(cent_num)?;
    let off = arc_unit(p0, cent) / area_sum.sqrt();
    Some((cent, off))
}

fn local_max_adj_ratio(
    mesh: &MeshState,
    site: usize,
    fan: &[usize],
    seeds: &[usize],
) -> Option<f64> {
    let site_seed = seeds[site];
    if site_seed == usize::MAX {
        return None;
    }
    let a_site = local_dual_area(mesh, site, site_seed)?;
    if a_site <= 1.0e-30 {
        return None;
    }
    let tris = mesh.triangles();
    let mut worst = 1.0_f64;
    let mut seen = [usize::MAX; 16];
    let mut n_seen = 0usize;
    for &t in fan {
        for &nb in &tris[t] {
            if nb == site || seen[..n_seen].contains(&nb) {
                continue;
            }
            if n_seen < seen.len() {
                seen[n_seen] = nb;
                n_seen += 1;
            }
            let nb_seed = seeds[nb];
            if nb_seed == usize::MAX {
                continue;
            }
            if let Some(a_nb) = local_dual_area(mesh, nb, nb_seed) {
                if a_nb > 1.0e-30 {
                    worst = worst.max((a_site / a_nb).max(a_nb / a_site));
                }
            }
        }
    }
    Some(worst)
}

fn collect_ring_verts(mesh: &MeshState, fan: &[usize], out: &mut Vec<usize>) {
    out.clear();
    let tris = mesh.triangles();
    for &t in fan {
        for &v in &tris[t] {
            if !out.contains(&v) {
                out.push(v);
            }
        }
    }
}

fn ring_area_bounds_ok(
    mesh: &MeshState,
    ring_verts: &[usize],
    seeds: &[usize],
    bounds: &AreaBounds,
) -> bool {
    for &u in ring_verts {
        if !bounds.is_constrained(u) {
            continue;
        }
        let seed = seeds[u];
        if seed == usize::MAX {
            return false;
        }
        let Some(area) = local_dual_area(mesh, u, seed) else {
            return false;
        };
        if area < bounds.min_area[u] || area > bounds.max_area[u] {
            return false;
        }
    }
    true
}

/// Locally shrink up to a few dozen borderline deficit Voronoi cells by nudging
/// their 1-ring neighbors slightly inward while strictly preserving angle guard,
/// Delaunay legality, and existing deficit cells.
pub(crate) fn shrink_deficit_cells(
    mesh: &mut MeshState,
    deficits: &[(usize, usize)],
    a_base: f64,
    contract: AngleContractId,
    sphere_radius: f64,
) -> usize {
    if deficits.is_empty() {
        return 0;
    }
    let (lo_guard, hi_guard) = internal_angle_guard(contract);
    let seeds = super::site_seeds(mesh);
    let mut is_deficit = std::collections::BTreeMap::new();
    for &(site, req_level) in deficits {
        let cap = 0.996 * a_base * 4.0_f64.powi(-(req_level as i32));
        is_deficit.insert(site, cap);
    }
    let mut total_moved = 0usize;
    let mut nb_ring = Vec::with_capacity(12);

    for _pass in 0..16 {
        let mut moved_pass = 0usize;
        let mut all_ok = true;
        for &(site, req_level) in deficits {
            let max_allowed = 0.996 * a_base * 4.0_f64.powi(-(req_level as i32));
            let site_seed = seeds[site];
            if site_seed == usize::MAX {
                continue;
            }
            let Some(mut cur_area) = local_dual_area(mesh, site, site_seed) else {
                continue;
            };
            if cur_area <= max_allowed {
                continue;
            }
            all_ok = false;
            let Some(p_site) = unit_xyz(mesh.vertices()[site]) else {
                continue;
            };
            let Ok(site_fan) = mesh.triangle_fan_from(site, site_seed) else {
                continue;
            };
            let mut nbs = Vec::with_capacity(site_fan.len());
            for &t in &site_fan {
                for &v in &mesh.triangles()[t] {
                    if v != site && !nbs.contains(&v) {
                        nbs.push(v);
                    }
                }
            }
            for nb in nbs {
                let nb_seed = seeds[nb];
                if nb_seed == usize::MAX {
                    continue;
                }
                let Ok(nb_fan) = mesh.triangle_fan_from(nb, nb_seed) else {
                    continue;
                };
                let Some(p_nb) = unit_xyz(mesh.vertices()[nb]) else {
                    continue;
                };
                let dir = project_tangent(sub_p(p_site, p_nb), p_nb);
                if mag_p(dir) <= 1.0e-14 {
                    continue;
                }
                collect_ring_verts(mesh, &nb_fan, &mut nb_ring);
                let mut other_deficits = Vec::new();
                for &u in &nb_ring {
                    if u != site && is_deficit.contains_key(&u) && seeds[u] != usize::MAX {
                        if let Some(a_u) = local_dual_area(mesh, u, seeds[u]) {
                            other_deficits.push((u, a_u));
                        }
                    }
                }
                let orig_nb = mesh.vertices()[nb];
                let orig_nb_cvt = local_uniform_centroid_and_off(mesh, nb, &nb_fan)
                    .map(|(_, c)| c)
                    .unwrap_or(f64::INFINITY);
                let mut accepted = false;
                for &s in &[0.005_f64, 0.0025] {
                    let Some(cand_u) = normalize_p(add_p(p_nb, scale_p(dir, s))) else {
                        continue;
                    };
                    mesh.move_vertex(
                        nb,
                        CartesianPoint::new(
                            cand_u[0] * sphere_radius,
                            cand_u[1] * sphere_radius,
                            cand_u[2] * sphere_radius,
                        ),
                    );
                    let ang_ok = nb_fan.iter().all(|&t| {
                        tri_angle_bounds(mesh.vertices(), mesh.triangles()[t])
                            .is_some_and(|(lo, hi)| lo >= lo_guard && hi <= hi_guard)
                    });
                    if !ang_ok || !fan_edges_legal(mesh, &nb_fan) {
                        continue;
                    }
                    let cvt_ok = local_uniform_centroid_and_off(mesh, nb, &nb_fan)
                        .is_some_and(|(_, ncvt)| ncvt <= orig_nb_cvt.max(0.0098) + 1.0e-6);
                    if !cvt_ok {
                        continue;
                    }
                    let Some(next_area) = local_dual_area(mesh, site, site_seed) else {
                        continue;
                    };
                    let min_gain = (cur_area * 1.0e-6).clamp(f64::MIN_POSITIVE, 1.0e-12);
                    if next_area >= cur_area - min_gain {
                        continue;
                    }
                    let others_ok = other_deficits.iter().all(|&(u, a_u)| {
                        let tol = (a_u * 1.0e-6).min(1.0e-12);
                        local_dual_area(mesh, u, seeds[u]).is_some_and(|na| na <= a_u + tol)
                    });
                    if others_ok {
                        cur_area = next_area;
                        accepted = true;
                        moved_pass += 1;
                        total_moved += 1;
                        break;
                    }
                }
                if !accepted {
                    mesh.move_vertex(nb, orig_nb);
                } else if cur_area <= max_allowed {
                    break;
                }
            }
        }
        if all_ok || moved_pass == 0 {
            break;
        }
    }
    total_moved
}

/// Options for `hybrid_hr95_scvt_polish`.
#[derive(Clone, Copy)]
pub(crate) struct PolishOpts {
    pub(crate) hr_weight: f64,
    pub(crate) strict_ring_guards: bool,
}

/// Build a boolean mask covering vertices moved relative to `before`, expanded
/// by `rings` triangle-adjacency hops. Returns `None` if no vertex moved.
pub(crate) fn touched_halo_mask(
    mesh: &MeshState,
    before: &[CartesianPoint],
    sphere_radius: f64,
    rings: usize,
) -> Option<Vec<bool>> {
    let thresh_sq = (1.0e-12 * sphere_radius).powi(2);
    let verts = mesh.vertices();
    let mut mask = vec![false; verts.len()];
    let mut any = false;
    for v in mesh.active_vertex_slots() {
        if v >= before.len() {
            mask[v] = true;
            any = true;
            continue;
        }
        let a = verts[v];
        let b = before[v];
        let dx = a.x - b.x;
        let dy = a.y - b.y;
        let dz = a.z - b.z;
        if dx * dx + dy * dy + dz * dz > thresh_sq {
            mask[v] = true;
            any = true;
        }
    }
    if !any {
        return None;
    }
    let tris = mesh.triangles();
    for _ in 0..rings {
        let base = mask.clone();
        for t in mesh.active_triangle_slots() {
            let tri = tris[t];
            if tri.iter().any(|&v| base[v]) {
                for &v in &tri {
                    mask[v] = true;
                }
            }
        }
    }
    Some(mask)
}

/// Build a boolean mask covering all non-hexagonal defect vertices (`deg != 6`),
/// expanded by `rings` triangle-adjacency hops. Returns `None` if none exist.
#[cfg(test)]
pub(crate) fn defect_halo_mask(mesh: &MeshState, rings: usize) -> Option<Vec<bool>> {
    let degs = vertex_degrees(mesh);
    let mut mask = vec![false; mesh.vertices().len()];
    let mut any = false;
    for v in mesh.active_vertex_slots() {
        if degs[v] != 6 {
            mask[v] = true;
            any = true;
        }
    }
    if !any {
        return None;
    }
    let tris = mesh.triangles();
    for _ in 0..rings {
        let base = mask.clone();
        for t in mesh.active_triangle_slots() {
            let tri = tris[t];
            if tri.iter().any(|&v| base[v]) {
                for &v in &tri {
                    mask[v] = true;
                }
            }
        }
    }
    Some(mask)
}

/// Run scale-normalized `Hybrid HR95 + Variable-Density SCVT` polish sweeps while
/// strictly preserving triangle orientation, `[lo_guard, hi_guard]`, Delaunay
/// legality, per-cell area bounds, and dual CV/AR guards.
#[allow(clippy::too_many_arguments)]
pub(crate) fn hybrid_hr95_scvt_polish(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    contract: AngleContractId,
    sphere_radius: f64,
    sweeps: usize,
    bounds: &AreaBounds,
    opts: PolishOpts,
    active_mask: Option<&[bool]>,
) {
    let hr_weight = opts.hr_weight;
    let strict_ring_guards = opts.strict_ring_guards;
    if sweeps == 0 {
        return;
    }
    let (lo_guard, hi_guard) = internal_angle_guard(contract);
    let layout = ActiveLayout::build(mesh);
    let degs = vertex_degrees(mesh);
    let interior_edges = if hr_weight > 0.0 {
        collect_interior_edges(mesh)
    } else {
        Vec::new()
    };
    let triangles: Vec<[usize; 3]> = if hr_weight > 0.0 {
        mesh.triangles().to_vec()
    } else {
        Vec::new()
    };
    let mut ring_verts = Vec::with_capacity(12);
    let mut ring_orig_metrics: Vec<(usize, f64, f64, f64)> = Vec::with_capacity(12);

    for sweep in 0..sweeps {
        let eta_cvt = if strict_ring_guards {
            0.50_f64
        } else {
            0.65_f64
        };
        let hr_hex = if sweep >= 12 || hr_weight <= 0.0 {
            0.0_f64
        } else {
            hr_weight
        };
        let min_rel_thresh = if strict_ring_guards {
            1.0e-6_f64
        } else {
            1.0e-7_f64
        };
        let unit_verts: Vec<CartesianPoint> = mesh
            .vertices()
            .iter()
            .map(|&p| {
                unit_xyz(p)
                    .map(|u| CartesianPoint::new(u[0], u[1], u[2]))
                    .unwrap_or(CartesianPoint::new(0.0, 0.0, 0.0))
            })
            .collect();
        let x: Vec<P> = layout
            .slots
            .iter()
            .map(|&s| {
                let p = unit_verts[s];
                [p.x, p.y, p.z]
            })
            .collect();
        let min_len = local_min_edge_lengths(mesh, &layout, &x);

        let use_par = layout.slots.len() >= super::PAR_HEAVY_THRESHOLD;
        let hr_grad = if hr_hex > 0.0 {
            // Compute scale-normalized edge weights w_e = 1 / dc_e^2.
            let ew = |&(c0, c1, _, _): &(usize, usize, usize, usize)| {
                let p0 = unit_verts[c0];
                let p1 = unit_verts[c1];
                let dx = p1.x - p0.x;
                let dy = p1.y - p0.y;
                let dz = p1.z - p0.z;
                let d2 = dx * dx + dy * dy + dz * dz;
                if d2 > 1.0e-18 {
                    1.0 / d2
                } else {
                    0.0
                }
            };
            let edge_weights: Vec<f64> = if use_par {
                interior_edges.par_iter().map(ew).collect()
            } else {
                interior_edges.iter().map(ew).collect()
            };
            compute_hr95_energy_and_gradients(
                &unit_verts,
                &triangles,
                &interior_edges,
                Some(&edge_weights),
            )
            .map(|(_, g)| g)
        } else {
            None
        };

        let tris_ref = mesh.triangles();
        let mut tri_cc = vec![[0.0; 3]; tris_ref.len()];
        let cc_one = |&t: &usize| {
            let [a, b, c] = tris_ref[t];
            triangle_circumcenter_unit(
                x[layout.slot_to_idx[a]],
                x[layout.slot_to_idx[b]],
                x[layout.slot_to_idx[c]],
            )
            .map(|cc| (t, cc))
        };
        let computed: Option<Vec<(usize, P)>> = if use_par {
            layout.active_tris.par_iter().map(cc_one).collect()
        } else {
            layout.active_tris.iter().map(cc_one).collect()
        };
        let Some(computed_cc) = computed else {
            break;
        };
        for (t, cc) in computed_cc {
            tri_cc[t] = cc;
        }
        let (masses, ps) = evaluate_scvt_moments_ex(mesh, &layout, &x, &tri_cc, field, 1.0, 0);
        let scvt_cents: Vec<Option<P>> = if use_par {
            masses
                .par_iter()
                .zip(ps.par_iter())
                .map(|(&m, &p)| (m > 1.0e-30).then(|| normalize_p(p)).flatten())
                .collect()
        } else {
            masses
                .iter()
                .zip(ps.iter())
                .map(|(&m, &p)| (m > 1.0e-30).then(|| normalize_p(p)).flatten())
                .collect()
        };

        // Proposed displacements (computed in parallel, then committed safely).
        let prop_one = |idx: usize| {
            let site = layout.slots[idx];
            if active_mask.is_some_and(|m| !m[site]) {
                return None;
            }
            let xi = x[idx];
            let ml = min_len[idx];
            if ml <= 0.0 {
                return None;
            }
            let c_scvt = scvt_cents[idx]?;
            let cvt_vec = project_tangent(sub_p(c_scvt, xi), xi);
            let mut disp = scale_p(cvt_vec, eta_cvt);
            // Keep defects strictly centered on their uniform Voronoi centroid;
            // apply gentle HR95 midpoint-skewness polish on regular hexagons.
            let eta_hr = if degs[site] == 6 { hr_hex } else { 0.0 };
            if eta_hr > 0.0 {
                if let Some(ref hg) = hr_grad {
                    let g = hg[site];
                    let hr_vec = project_tangent([-g.x, -g.y, -g.z], xi);
                    disp = add_p(disp, scale_p(hr_vec, eta_hr * ml * ml));
                }
            }
            let dn = mag_p(disp);
            if !dn.is_finite() || dn <= min_rel_thresh * ml {
                return None;
            }
            let cap = 0.22 * ml;
            if dn > cap {
                disp = scale_p(disp, cap / dn);
            }
            Some(disp)
        };
        let proposals: Vec<Option<P>> = if use_par {
            (0..x.len()).into_par_iter().map(prop_one).collect()
        } else {
            (0..x.len()).map(prop_one).collect()
        };

        // Check in deterministic order; only accept moves keeping angles, orientation,
        // Delaunay legality, per-cell area bounds, and dual CV/AR/(CVT/adjA) guards.
        let mut moved = 0usize;
        let mut max_rel_move = 0.0_f64;
        for (idx, prop) in proposals.into_iter().enumerate() {
            let Some(disp) = prop else {
                continue;
            };
            let site = layout.slots[idx];
            let seed = layout.seeds[site];
            if seed == usize::MAX {
                continue;
            }
            let Ok(fan) = mesh.triangle_fan_from(site, seed) else {
                continue;
            };
            collect_ring_verts(mesh, &fan, &mut ring_verts);
            let any_constrained = ring_verts.iter().any(|&u| bounds.is_constrained(u));
            let orig_ar_cv = if strict_ring_guards {
                None
            } else {
                local_dual_ar_cv(mesh, &fan)
            };
            let mut oadj_site = 1.0_f64;
            if strict_ring_guards {
                ring_orig_metrics.clear();
                let mut ring_metrics_ok = true;
                for &u in &ring_verts {
                    let u_seed = layout.seeds[u];
                    if u_seed == usize::MAX {
                        continue;
                    }
                    let Ok(u_fan) = mesh.triangle_fan_from(u, u_seed) else {
                        ring_metrics_ok = false;
                        break;
                    };
                    let (Some((oar, ocv)), Some((_, ocvt))) = (
                        local_dual_ar_cv(mesh, &u_fan),
                        local_uniform_centroid_and_off(mesh, u, &u_fan),
                    ) else {
                        ring_metrics_ok = false;
                        break;
                    };
                    ring_orig_metrics.push((u, oar, ocv, ocvt));
                }
                if !ring_metrics_ok {
                    continue;
                }
                let Some(adj) = local_max_adj_ratio(mesh, site, &fan, &layout.seeds) else {
                    continue;
                };
                oadj_site = adj;
            }
            let orig_cart = mesh.vertices()[site];
            let xi = x[idx];
            let ml = min_len[idx];

            let mut orig_ok = true;
            let mut orig_margin = f64::INFINITY;
            for &t in &fan {
                match tri_angle_bounds(mesh.vertices(), mesh.triangles()[t]) {
                    Some((lo, hi)) => {
                        let mg = angle_margin(lo, hi, lo_guard, hi_guard);
                        orig_margin = orig_margin.min(mg);
                        if mg < 0.0 {
                            orig_ok = false;
                        }
                    }
                    None => {
                        orig_ok = false;
                        orig_margin = -180.0;
                    }
                }
            }

            let mut accepted = false;
            let mut alpha = 1.0_f64;
            for _ in 0..4 {
                let step = scale_p(disp, alpha);
                let Some(cand_u) = normalize_p(add_p(xi, step)) else {
                    alpha *= 0.5;
                    continue;
                };
                mesh.move_vertex(
                    site,
                    CartesianPoint::new(
                        cand_u[0] * sphere_radius,
                        cand_u[1] * sphere_radius,
                        cand_u[2] * sphere_radius,
                    ),
                );
                let mut valid = true;
                let mut next_margin = f64::INFINITY;
                for &t in &fan {
                    match tri_angle_bounds(mesh.vertices(), mesh.triangles()[t]) {
                        Some((lo, hi)) => {
                            let mg = angle_margin(lo, hi, lo_guard, hi_guard);
                            next_margin = next_margin.min(mg);
                            if orig_ok && mg < 0.0 {
                                valid = false;
                                break;
                            }
                        }
                        None => {
                            valid = false;
                            break;
                        }
                    }
                }
                if valid && (orig_ok || next_margin >= orig_margin) && fan_edges_legal(mesh, &fan) {
                    let ar_cv_ok = if strict_ring_guards {
                        let ring_ok = ring_orig_metrics.iter().all(|&(u, oar, ocv, ocvt)| {
                            let u_seed = layout.seeds[u];
                            let Ok(u_fan) = mesh.triangle_fan_from(u, u_seed) else {
                                return false;
                            };
                            match (
                                local_dual_ar_cv(mesh, &u_fan),
                                local_uniform_centroid_and_off(mesh, u, &u_fan),
                            ) {
                                (Some((nar, ncv)), Some((_, ncvt))) => {
                                    nar <= oar.max(4.88) + 1.0e-6
                                        && ncv <= ocv.max(0.348) + 1.0e-6
                                        && ncvt <= ocvt.max(0.0100) + 1.0e-6
                                }
                                _ => false,
                            }
                        });
                        ring_ok
                            && local_max_adj_ratio(mesh, site, &fan, &layout.seeds)
                                .is_some_and(|nadj| nadj <= oadj_site.max(1.245) + 1.0e-4)
                    } else {
                        match (orig_ar_cv, local_dual_ar_cv(mesh, &fan)) {
                            (Some((oar, ocv)), Some((nar, ncv))) => {
                                nar <= oar.max(4.85) + 1.0e-6 && ncv <= ocv.max(0.346) + 1.0e-6
                            }
                            _ => false,
                        }
                    };
                    let area_ok = !any_constrained
                        || ring_area_bounds_ok(mesh, &ring_verts, &layout.seeds, bounds);
                    if ar_cv_ok && area_ok {
                        accepted = true;
                        moved += 1;
                        if ml > 0.0 {
                            max_rel_move = max_rel_move.max(mag_p(step) / ml);
                        }
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !accepted {
                mesh.move_vertex(site, orig_cart);
            }
        }

        if moved == 0 || max_rel_move < 1.0e-5 {
            break;
        }
    }
}

/// Targeted three-phase polish:
/// - Phase A (`0`): dual Voronoi cells exceeding aspect ratio `4.6` or edge CV `0.34`.
/// - Phase B (`1`): dual Voronoi cells exceeding uniform centroid offset `cvt_threshold`,
///   strictly preserving Phase A's AR/CV ceilings.
/// - Phase C (`2`): adjacent-cell dual area ratio `adjA > 1.22` around `(5, 7)` dipoles,
///   strictly preserving Phase A/B ceilings.
pub(crate) fn polish_dual_cv_ar_and_cvt_outliers(
    mesh: &mut MeshState,
    contract: AngleContractId,
    sphere_radius: f64,
    max_rounds: usize,
    cvt_threshold: f64,
    bounds: &AreaBounds,
) {
    if max_rounds == 0 {
        return;
    }
    let (lo_guard, hi_guard) = internal_angle_guard(contract);
    let layout = ActiveLayout::build(mesh);
    let use_par = layout.slots.len() >= super::PAR_HEAVY_THRESHOLD;
    let mut orig_cvt = vec![0.0_f64; mesh.vertices().len()];
    let cvt_one = |&site: &usize| {
        let seed = layout.seeds[site];
        if seed == usize::MAX {
            return None;
        }
        let fan = mesh.triangle_fan_from(site, seed).ok()?;
        let (_, off) = local_uniform_centroid_and_off(mesh, site, &fan)?;
        Some((site, off))
    };
    let init_cvts: Vec<(usize, f64)> = if use_par {
        layout.slots.par_iter().filter_map(cvt_one).collect()
    } else {
        layout.slots.iter().filter_map(cvt_one).collect()
    };
    for (site, off) in init_cvts {
        orig_cvt[site] = off;
    }
    let debug = std::env::var("EARTHMESH_DENSITY_SCVT_DEBUG").as_deref() == Ok("1");

    let run_phase = |mesh: &mut MeshState, phase_rounds: usize, phase: u8| -> (usize, usize) {
        let mut ring_verts = Vec::with_capacity(12);
        let mut ring_caps = Vec::with_capacity(12);
        let mut ring_metrics: Vec<Option<(f64, f64, f64, f64)>> = Vec::with_capacity(12);

        let cell_excess = |ar: f64, cv: f64, cvt_off: f64, adj_r: f64| -> f64 {
            match phase {
                0 => {
                    (cv - 0.335).max(0.0) * 4.0
                        + (ar - 4.70).max(0.0) * 0.5
                        + (ar - 4.92).max(0.0) * 3.0
                }
                1 => (cvt_off - (cvt_threshold - 0.0006).max(0.0)).max(0.0),
                _ => (adj_r - 1.225).max(0.0),
            }
        };

        let worst_ring_score_with_caps = |m: &MeshState,
                                          verts_in_ring: &[usize],
                                          caps: &[(f64, f64, f64, f64)]|
         -> Option<f64> {
            let mut sum_sq = 0.0_f64;
            let mut max_ex = 0.0_f64;
            for (&u, &(ar_cap, cv_cap, cvt_cap, adj_cap)) in verts_in_ring.iter().zip(caps.iter()) {
                let seed = layout.seeds[u];
                if seed == usize::MAX {
                    continue;
                }
                let fan = m.triangle_fan_from(u, seed).ok()?;
                let (ar, cv) = local_dual_ar_cv(m, &fan)?;
                if ar > ar_cap || cv > cv_cap {
                    return None;
                }
                let (_, cvt_off) = local_uniform_centroid_and_off(m, u, &fan)?;
                if cvt_off > cvt_cap {
                    return None;
                }
                let adj_r = if phase == 2 {
                    let r = local_max_adj_ratio(m, u, &fan, &layout.seeds)?;
                    if r > adj_cap {
                        return None;
                    }
                    r
                } else {
                    1.0
                };
                let ex = cell_excess(ar, cv, cvt_off, adj_r);
                sum_sq += ex * ex;
                max_ex = max_ex.max(ex);
            }
            Some(sum_sq.sqrt() + 0.5 * max_ex)
        };

        let scan_outliers = |m: &MeshState| -> Vec<usize> {
            let score_one = |&site: &usize| -> Option<(f64, usize)> {
                let seed = layout.seeds[site];
                if seed == usize::MAX {
                    return None;
                }
                let fan = m.triangle_fan_from(site, seed).ok()?;
                match phase {
                    0 => {
                        let (ar, cv) = local_dual_ar_cv(m, &fan)?;
                        if ar > 4.80 || cv > 0.344 {
                            let ex = cell_excess(ar, cv, 0.0, 1.0);
                            Some((ex, site))
                        } else {
                            None
                        }
                    }
                    1 => {
                        let (_, off) = local_uniform_centroid_and_off(m, site, &fan)?;
                        if off > cvt_threshold {
                            Some((off - cvt_threshold, site))
                        } else {
                            None
                        }
                    }
                    _ => {
                        let r = local_max_adj_ratio(m, site, &fan, &layout.seeds)?;
                        if r > 1.235 {
                            Some((r - 1.235, site))
                        } else {
                            None
                        }
                    }
                }
            };
            let mut scored: Vec<(f64, usize)> = if use_par {
                layout.slots.par_iter().filter_map(score_one).collect()
            } else {
                layout.slots.iter().filter_map(score_one).collect()
            };
            if scored.len() > 512 {
                scored.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
                scored.truncate(512);
            }
            scored.into_iter().map(|(_, s)| s).collect()
        };

        let init_count = scan_outliers(mesh).len();
        let eff_phase_rounds = if init_count > 1024 {
            phase_rounds.min(4)
        } else if init_count > 256 {
            phase_rounds.min(10)
        } else {
            phase_rounds
        };
        let max_phase_rounds = if phase == 0 && init_count <= 256 {
            eff_phase_rounds + 12
        } else {
            eff_phase_rounds
        };
        for round in 0..max_phase_rounds {
            let outliers = scan_outliers(mesh);
            if outliers.is_empty() {
                break;
            }
            let mut severe_count = 0usize;
            let mut active = vec![false; mesh.vertices().len()];
            let mut severe = if phase == 0 {
                vec![false; mesh.vertices().len()]
            } else {
                Vec::new()
            };
            for site in outliers {
                active[site] = true;
                if phase == 0 {
                    let seed = layout.seeds[site];
                    if seed != usize::MAX {
                        if let Ok(fan) = mesh.triangle_fan_from(site, seed) {
                            if local_dual_ar_cv(mesh, &fan).is_some_and(|(_, cv)| cv > 0.348) {
                                severe[site] = true;
                                severe_count += 1;
                            }
                        }
                    }
                }
            }
            let use_severe_two_ring = severe_count > 0 && severe_count <= 128;
            if round >= eff_phase_rounds && !use_severe_two_ring {
                break;
            }
            // Expand active set by 1 ring so neighbors controlling outlier dual edges can adjust.
            let base = active.clone();
            for &t in &layout.active_tris {
                let tri = mesh.triangles()[t];
                if tri.iter().any(|&v| base[v]) {
                    for &v in &tri {
                        active[v] = true;
                    }
                }
            }
            // Second ring expansion ONLY around localized severe cv > 0.348 outliers so pinched edges
            // on complex coastlines/multi-threshold fronts have room to relax without blowing up crystal runs.
            if phase == 0 && use_severe_two_ring {
                let mut sev_ring1 = severe;
                let sev_base = sev_ring1.clone();
                for &t in &layout.active_tris {
                    let tri = mesh.triangles()[t];
                    if tri.iter().any(|&v| sev_base[v]) {
                        for &v in &tri {
                            sev_ring1[v] = true;
                        }
                    }
                }
                for &t in &layout.active_tris {
                    let tri = mesh.triangles()[t];
                    if tri.iter().any(|&v| sev_ring1[v]) {
                        for &v in &tri {
                            active[v] = true;
                        }
                    }
                }
            }

            let mut improved_any = false;
            for &site in &layout.slots {
                if !active[site] {
                    continue;
                }
                let seed = layout.seeds[site];
                if seed == usize::MAX {
                    continue;
                }
                let Ok(fan) = mesh.triangle_fan_from(site, seed) else {
                    continue;
                };
                let Some(p0) = unit_xyz(mesh.vertices()[site]) else {
                    continue;
                };
                collect_ring_verts(mesh, &fan, &mut ring_verts);
                ring_caps.clear();
                ring_metrics.clear();
                let mut sum_sq = 0.0_f64;
                let mut max_ex = 0.0_f64;
                let mut ring_max_cv = 0.0_f64;
                let mut ring_max_cvt = 0.0_f64;
                let mut ring_ok = true;
                for &u in &ring_verts {
                    let u_seed = layout.seeds[u];
                    if u_seed == usize::MAX {
                        ring_metrics.push(None);
                        continue;
                    }
                    let Ok(u_fan) = mesh.triangle_fan_from(u, u_seed) else {
                        ring_ok = false;
                        break;
                    };
                    let (Some((ar, cv)), Some((_, cvt_off))) = (
                        local_dual_ar_cv(mesh, &u_fan),
                        local_uniform_centroid_and_off(mesh, u, &u_fan),
                    ) else {
                        ring_ok = false;
                        break;
                    };
                    let adj_r = if phase == 2 {
                        let Some(r) = local_max_adj_ratio(mesh, u, &u_fan, &layout.seeds) else {
                            ring_ok = false;
                            break;
                        };
                        r
                    } else {
                        1.0
                    };
                    ring_max_cv = ring_max_cv.max(cv);
                    ring_max_cvt = ring_max_cvt.max(cvt_off);
                    ring_metrics.push(Some((ar, cv, cvt_off, adj_r)));
                    let ex = cell_excess(ar, cv, cvt_off, adj_r);
                    sum_sq += ex * ex;
                    max_ex = max_ex.max(ex);
                }
                if !ring_ok {
                    continue;
                }
                for (&u, m) in ring_verts.iter().zip(ring_metrics.iter()) {
                    let Some((ar, cv, cvt_off, adj_r)) = *m else {
                        ring_caps.push((
                            f64::INFINITY,
                            f64::INFINITY,
                            f64::INFINITY,
                            f64::INFINITY,
                        ));
                        continue;
                    };
                    let cv_cap = match phase {
                        0 => {
                            if cv > 0.344 {
                                (cv + 0.015).min(ring_max_cv).max(0.344)
                            } else {
                                0.344
                            }
                        }
                        1 => {
                            if cv > 0.348 {
                                (cv + 0.008).min(0.495).max(cv + 1.0e-6)
                            } else {
                                0.348
                            }
                        }
                        _ => cv.max(0.348),
                    };
                    let base_cvt = orig_cvt[u];
                    let cvt_cap = match phase {
                        0 => {
                            let slack = if ring_max_cv > 0.348 { 0.0022 } else { 0.0007 };
                            (base_cvt + slack).min(0.0098).max(cvt_off)
                        }
                        1 => {
                            if cvt_off > cvt_threshold {
                                (cvt_off + 0.0015).min(ring_max_cvt).max(cvt_threshold)
                            } else {
                                cvt_threshold + 0.0002
                            }
                        }
                        _ => cvt_off.max(0.0102),
                    };
                    let adj_cap = if phase == 2 {
                        adj_r.max(1.238) + 0.002
                    } else {
                        f64::INFINITY
                    };
                    ring_caps.push((ar.max(4.85), cv_cap, cvt_cap, adj_cap));
                }
                let orig_score = sum_sq.sqrt() + 0.5 * max_ex;
                let Some((c_unif, _)) = local_uniform_centroid_and_off(mesh, site, &fan) else {
                    continue;
                };
                let any_constrained = ring_verts.iter().any(|&u| bounds.is_constrained(u));

                let mut ml = f64::INFINITY;
                for &t in &fan {
                    for &nb in &mesh.triangles()[t] {
                        if nb != site {
                            if let Some(pn) = unit_xyz(mesh.vertices()[nb]) {
                                ml = ml.min(mag_p(sub_p(pn, p0)));
                            }
                        }
                    }
                }
                if !ml.is_finite() || ml <= 0.0 {
                    continue;
                }

                let orig_cart = mesh.vertices()[site];
                let mut orig_fan_min_ang = f64::INFINITY;
                for &t in &fan {
                    if let Some((lo, _)) = tri_angle_bounds(mesh.vertices(), mesh.triangles()[t]) {
                        orig_fan_min_ang = orig_fan_min_ang.min(lo);
                    }
                }
                let eff_lo_guard = if phase == 0 {
                    lo_guard.max(orig_fan_min_ang.min(lo_guard + 0.75))
                } else {
                    lo_guard
                };
                let mut best_u: Option<P> = None;
                let mut best_score = orig_score;

                let try_dir = |m: &mut MeshState,
                               dir: P,
                               scales: &[f64],
                               best_u: &mut Option<P>,
                               best_score: &mut f64| {
                    let dn = mag_p(dir);
                    if !dn.is_finite() || dn <= 1.0e-12 {
                        return;
                    }
                    for &s in scales {
                        let Some(cand_u) = normalize_p(add_p(p0, scale_p(dir, s))) else {
                            continue;
                        };
                        m.move_vertex(
                            site,
                            CartesianPoint::new(
                                cand_u[0] * sphere_radius,
                                cand_u[1] * sphere_radius,
                                cand_u[2] * sphere_radius,
                            ),
                        );
                        let ang_ok = fan.iter().all(|&t| {
                            tri_angle_bounds(m.vertices(), m.triangles()[t])
                                .is_some_and(|(lo, hi)| lo >= eff_lo_guard && hi <= hi_guard)
                        });
                        if !ang_ok || !fan_edges_legal(m, &fan) {
                            continue;
                        }
                        if any_constrained
                            && !ring_area_bounds_ok(m, &ring_verts, &layout.seeds, bounds)
                        {
                            continue;
                        }
                        if let Some(new_score) =
                            worst_ring_score_with_caps(m, &ring_verts, &ring_caps)
                        {
                            if new_score < *best_score - 1.0e-5 {
                                *best_score = new_score;
                                *best_u = Some(cand_u);
                            }
                        }
                    }
                };

                let cent_dir = project_tangent(sub_p(c_unif, p0), p0);
                try_dir(
                    mesh,
                    cent_dir,
                    &[0.5, 0.25, 0.12],
                    &mut best_u,
                    &mut best_score,
                );

                let ref_v = if p0[2].abs() < 0.9 {
                    [0.0, 0.0, 1.0]
                } else {
                    [1.0, 0.0, 0.0]
                };
                if let Some(e1) = normalize_p(super::cross_p(p0, ref_v)) {
                    let e2 = super::cross_p(p0, e1);
                    for k in 0..8 {
                        let ang = (k as f64) * std::f64::consts::FRAC_PI_4;
                        let dir = add_p(scale_p(e1, ang.cos() * ml), scale_p(e2, ang.sin() * ml));
                        try_dir(
                            mesh,
                            dir,
                            &[0.06, 0.03, 0.015, 0.0075],
                            &mut best_u,
                            &mut best_score,
                        );
                    }
                }

                if let Some(bu) = best_u {
                    mesh.move_vertex(
                        site,
                        CartesianPoint::new(
                            bu[0] * sphere_radius,
                            bu[1] * sphere_radius,
                            bu[2] * sphere_radius,
                        ),
                    );
                    improved_any = true;
                } else {
                    mesh.move_vertex(site, orig_cart);
                }
            }

            if !improved_any {
                break;
            }
        }
        let final_count = scan_outliers(mesh).len();
        (init_count, final_count)
    };

    let (init_cvar, mid_cvar) = run_phase(mesh, max_rounds.max(28), 0);
    let (init_cvt, mid_cvt) = run_phase(mesh, 24, 1);
    let final_cvar = if mid_cvar > 0 && mid_cvar <= 256 {
        run_phase(mesh, 16, 0).1
    } else {
        mid_cvar
    };
    let final_cvt = if mid_cvt <= 256 && (mid_cvt > 0 || final_cvar != mid_cvar) {
        run_phase(mesh, 16, 1).1
    } else {
        mid_cvt
    };
    let (init_adj, final_adj) = run_phase(mesh, 8, 2);
    if debug {
        eprintln!(
            "[density_scvt] outlier polish: cv_ar={init_cvar}->{mid_cvar}->{final_cvar} cvt={init_cvt}->{mid_cvt}->{final_cvt} adj={init_adj}->{final_adj}"
        );
    }
}

/// Exact `SO(3)`-rotation-invariant 5-mode degree-2 spherical-harmonic Voronoi
/// Laplacian error upper bound at `site` (`||L_h f - (-6) f||_2 / 6`).
fn local_voronoi_lap_sup_err(
    mesh: &MeshState,
    site: usize,
    fan: &[usize],
    seeds: &[usize],
) -> Option<f64> {
    let m = fan.len();
    if m < 3 {
        return None;
    }
    let site_seed = seeds[site];
    if site_seed == usize::MAX {
        return None;
    }
    let area = local_dual_area(mesh, site, site_seed)?;
    if area <= 1.0e-30 {
        return None;
    }
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    let p0 = unit_xyz(verts[site])?;
    let mut ccs = Vec::with_capacity(m);
    for &t in fan {
        let [a, b, c] = tris[t];
        ccs.push(triangle_circumcenter_unit(
            unit_xyz(verts[a])?,
            unit_xyz(verts[b])?,
            unit_xyz(verts[c])?,
        )?);
    }
    let inv_sqrt3 = 1.0 / 3.0_f64.sqrt();
    let y2_modes = |p: P| -> [f64; 5] {
        [
            p[0] * p[0] - p[1] * p[1],
            2.0 * p[0] * p[1],
            2.0 * p[0] * p[2],
            2.0 * p[1] * p[2],
            (3.0 * p[2] * p[2] - 1.0) * inv_sqrt3,
        ]
    };
    let f0 = y2_modes(p0);
    let mut lap = [0.0_f64; 5];
    for k in 0..m {
        let t_a = fan[k];
        let t_b = fan[(k + 1) % m];
        let tri_a = tris[t_a];
        let tri_b = tris[t_b];
        let nb = tri_a
            .iter()
            .copied()
            .find(|&v| v != site && tri_b.contains(&v))?;
        let pn = unit_xyz(verts[nb])?;
        let dc = arc_unit(p0, pn);
        let dv = arc_unit(ccs[k], ccs[(k + 1) % m]);
        if !dc.is_finite() || dc <= 1.0e-15 || !dv.is_finite() {
            return None;
        }
        let w = dv / dc;
        let fn_ = y2_modes(pn);
        for (l_k, (&f_nk, &f_0k)) in lap.iter_mut().zip(fn_.iter().zip(f0.iter())) {
            *l_k += w * (f_nk - f_0k);
        }
    }
    let inv_a = 1.0 / area;
    let mut err_sq = 0.0_f64;
    for (&l_k, &f_0k) in lap.iter().zip(f0.iter()) {
        let d = l_k * inv_a + 6.0 * f_0k;
        err_sq += d * d;
    }
    Some(err_sq.sqrt() / 6.0)
}

/// Targeted polish reducing worst-case `SO(3)`-invariant degree-2 Voronoi
/// Laplacian error outliers while strictly preserving angles, Delaunay legality,
/// per-cell area bounds, dual AR/CV, uniform CVT offset, and `adjA`.
pub(crate) fn polish_voronoi_laplacian_outliers(
    mesh: &mut MeshState,
    contract: AngleContractId,
    sphere_radius: f64,
    max_rounds: usize,
    lap_threshold: f64,
    bounds: &AreaBounds,
) {
    if max_rounds == 0 {
        return;
    }
    let (lo_guard, hi_guard) = internal_angle_guard(contract);
    let layout = ActiveLayout::build(mesh);
    let use_par = layout.slots.len() >= super::PAR_HEAVY_THRESHOLD;
    let mut orig_cvt = vec![0.0_f64; mesh.vertices().len()];
    let cvt_one = |&site: &usize| {
        let seed = layout.seeds[site];
        if seed == usize::MAX {
            return None;
        }
        let fan = mesh.triangle_fan_from(site, seed).ok()?;
        let (_, off) = local_uniform_centroid_and_off(mesh, site, &fan)?;
        Some((site, off))
    };
    let init_cvts: Vec<(usize, f64)> = if use_par {
        layout.slots.par_iter().filter_map(cvt_one).collect()
    } else {
        layout.slots.iter().filter_map(cvt_one).collect()
    };
    for (site, off) in init_cvts {
        orig_cvt[site] = off;
    }
    let debug = std::env::var("EARTHMESH_DENSITY_SCVT_DEBUG").as_deref() == Ok("1");
    let floor_ex = (lap_threshold - 0.0025).max(0.0);

    let scan_outliers = |m: &MeshState| -> Vec<usize> {
        let score_one = |&site: &usize| -> Option<(f64, usize)> {
            let seed = layout.seeds[site];
            if seed == usize::MAX {
                return None;
            }
            let fan = m.triangle_fan_from(site, seed).ok()?;
            let err = local_voronoi_lap_sup_err(m, site, &fan, &layout.seeds)?;
            (err > lap_threshold).then_some((err - lap_threshold, site))
        };
        let mut scored: Vec<(f64, usize)> = if use_par {
            layout.slots.par_iter().filter_map(score_one).collect()
        } else {
            layout.slots.iter().filter_map(score_one).collect()
        };
        if scored.len() > 512 {
            scored.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
            scored.truncate(512);
        }
        scored.into_iter().map(|(_, s)| s).collect()
    };

    type LapMetrics = (f64, f64, f64, f64, f64);
    let mut ring_verts = Vec::with_capacity(12);
    let mut ring_caps: Vec<LapMetrics> = Vec::with_capacity(12);
    let mut ring_metrics: Vec<Option<LapMetrics>> = Vec::with_capacity(12);

    let eval_ring_score =
        |m: &MeshState, verts_in_ring: &[usize], caps: &[LapMetrics]| -> Option<f64> {
            let mut sum_sq = 0.0_f64;
            let mut max_ex = 0.0_f64;
            for (&u, &(ar_cap, cv_cap, cvt_cap, adj_cap, lap_cap)) in
                verts_in_ring.iter().zip(caps.iter())
            {
                let seed = layout.seeds[u];
                if seed == usize::MAX {
                    continue;
                }
                let fan = m.triangle_fan_from(u, seed).ok()?;
                let (ar, cv) = local_dual_ar_cv(m, &fan)?;
                if ar > ar_cap || cv > cv_cap {
                    return None;
                }
                let (_, cvt_off) = local_uniform_centroid_and_off(m, u, &fan)?;
                if cvt_off > cvt_cap {
                    return None;
                }
                let adj_r = local_max_adj_ratio(m, u, &fan, &layout.seeds)?;
                if adj_r > adj_cap {
                    return None;
                }
                let lap = local_voronoi_lap_sup_err(m, u, &fan, &layout.seeds)?;
                if lap > lap_cap {
                    return None;
                }
                let ex = (lap - floor_ex).max(0.0);
                sum_sq += ex * ex;
                max_ex = max_ex.max(ex);
            }
            Some(sum_sq.sqrt() + 0.5 * max_ex)
        };

    let init_count = scan_outliers(mesh).len();
    let eff_rounds = if init_count > 1024 {
        max_rounds.min(3)
    } else if init_count > 512 {
        max_rounds.min(4)
    } else {
        max_rounds
    };
    for _round in 0..eff_rounds {
        let outliers = scan_outliers(mesh);
        if outliers.is_empty() {
            break;
        }
        let mut active = vec![false; mesh.vertices().len()];
        for site in outliers {
            active[site] = true;
        }
        let base = active.clone();
        for &t in &layout.active_tris {
            let tri = mesh.triangles()[t];
            if tri.iter().any(|&v| base[v]) {
                for &v in &tri {
                    active[v] = true;
                }
            }
        }

        let mut improved_any = false;
        for &site in &layout.slots {
            if !active[site] {
                continue;
            }
            let seed = layout.seeds[site];
            if seed == usize::MAX {
                continue;
            }
            let Ok(fan) = mesh.triangle_fan_from(site, seed) else {
                continue;
            };
            let Some(p0) = unit_xyz(mesh.vertices()[site]) else {
                continue;
            };
            collect_ring_verts(mesh, &fan, &mut ring_verts);
            ring_caps.clear();
            ring_metrics.clear();
            let mut sum_sq = 0.0_f64;
            let mut max_ex = 0.0_f64;
            let mut ring_max_lap = 0.0_f64;
            let mut ring_ok = true;
            for &u in &ring_verts {
                let u_seed = layout.seeds[u];
                if u_seed == usize::MAX {
                    ring_metrics.push(None);
                    continue;
                }
                let Ok(u_fan) = mesh.triangle_fan_from(u, u_seed) else {
                    ring_ok = false;
                    break;
                };
                let (Some((ar, cv)), Some((_, cvt_off)), Some(adj_r), Some(lap)) = (
                    local_dual_ar_cv(mesh, &u_fan),
                    local_uniform_centroid_and_off(mesh, u, &u_fan),
                    local_max_adj_ratio(mesh, u, &u_fan, &layout.seeds),
                    local_voronoi_lap_sup_err(mesh, u, &u_fan, &layout.seeds),
                ) else {
                    ring_ok = false;
                    break;
                };
                ring_max_lap = ring_max_lap.max(lap);
                ring_metrics.push(Some((ar, cv, cvt_off, adj_r, lap)));
                let ex = (lap - floor_ex).max(0.0);
                sum_sq += ex * ex;
                max_ex = max_ex.max(ex);
            }
            if !ring_ok {
                continue;
            }
            for (&u, m) in ring_verts.iter().zip(ring_metrics.iter()) {
                let Some((ar, cv, cvt_off, adj_r, lap)) = *m else {
                    ring_caps.push((
                        f64::INFINITY,
                        f64::INFINITY,
                        f64::INFINITY,
                        f64::INFINITY,
                        f64::INFINITY,
                    ));
                    continue;
                };
                let lap_cap = if lap > lap_threshold {
                    (lap + 0.002).min(ring_max_lap).max(lap_threshold)
                } else {
                    lap_threshold + 0.0003
                };
                let cvt_cap = (orig_cvt[u] + 0.0009).min(0.0098).max(cvt_off);
                ring_caps.push((
                    ar.max(4.75),
                    cv.max(0.348),
                    cvt_cap,
                    adj_r.max(1.238) + 0.002,
                    lap_cap,
                ));
            }
            let orig_score = sum_sq.sqrt() + 0.5 * max_ex;
            let Some((c_unif, _)) = local_uniform_centroid_and_off(mesh, site, &fan) else {
                continue;
            };
            let any_constrained = ring_verts.iter().any(|&u| bounds.is_constrained(u));
            let mut ml = f64::INFINITY;
            for &t in &fan {
                for &nb in &mesh.triangles()[t] {
                    if nb != site {
                        if let Some(pn) = unit_xyz(mesh.vertices()[nb]) {
                            ml = ml.min(mag_p(sub_p(pn, p0)));
                        }
                    }
                }
            }
            if !ml.is_finite() || ml <= 0.0 {
                continue;
            }
            let orig_cart = mesh.vertices()[site];
            let mut best_u: Option<P> = None;
            let mut best_score = orig_score;

            let try_dir = |m: &mut MeshState,
                           dir: P,
                           scales: &[f64],
                           best_u: &mut Option<P>,
                           best_score: &mut f64| {
                let dn = mag_p(dir);
                if !dn.is_finite() || dn <= 1.0e-12 {
                    return;
                }
                for &s in scales {
                    let Some(cand_u) = normalize_p(add_p(p0, scale_p(dir, s))) else {
                        continue;
                    };
                    m.move_vertex(
                        site,
                        CartesianPoint::new(
                            cand_u[0] * sphere_radius,
                            cand_u[1] * sphere_radius,
                            cand_u[2] * sphere_radius,
                        ),
                    );
                    let ang_ok = fan.iter().all(|&t| {
                        tri_angle_bounds(m.vertices(), m.triangles()[t])
                            .is_some_and(|(lo, hi)| lo >= lo_guard && hi <= hi_guard)
                    });
                    if !ang_ok || !fan_edges_legal(m, &fan) {
                        continue;
                    }
                    if any_constrained
                        && !ring_area_bounds_ok(m, &ring_verts, &layout.seeds, bounds)
                    {
                        continue;
                    }
                    if let Some(new_score) = eval_ring_score(m, &ring_verts, &ring_caps) {
                        if new_score < *best_score - 1.0e-5 {
                            *best_score = new_score;
                            *best_u = Some(cand_u);
                        }
                    }
                }
            };

            let cent_dir = project_tangent(sub_p(c_unif, p0), p0);
            try_dir(
                mesh,
                cent_dir,
                &[0.25, 0.12, 0.06],
                &mut best_u,
                &mut best_score,
            );

            let ref_v = if p0[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            if let Some(e1) = normalize_p(super::cross_p(p0, ref_v)) {
                let e2 = super::cross_p(p0, e1);
                for k in 0..8 {
                    let ang = (k as f64) * std::f64::consts::FRAC_PI_4;
                    let dir = add_p(scale_p(e1, ang.cos() * ml), scale_p(e2, ang.sin() * ml));
                    try_dir(
                        mesh,
                        dir,
                        &[0.04, 0.02, 0.01, 0.005],
                        &mut best_u,
                        &mut best_score,
                    );
                }
            }

            if let Some(bu) = best_u {
                mesh.move_vertex(
                    site,
                    CartesianPoint::new(
                        bu[0] * sphere_radius,
                        bu[1] * sphere_radius,
                        bu[2] * sphere_radius,
                    ),
                );
                improved_any = true;
            } else {
                mesh.move_vertex(site, orig_cart);
            }
        }
        if !improved_any {
            break;
        }
    }
    if debug {
        let final_count = scan_outliers(mesh).len();
        eprintln!("[density_scvt] laplacian polish: outliers={init_count}->{final_count}");
    }
}

/// Shortest-dual-edge direction on `site`'s Voronoi cell: returns a unit
/// tangent direction perpendicular to the shared primal edge corresponding
/// to the shortest dual edge, nudging the two nearly-coincident circumcenters
/// apart.
fn shortest_dual_edge_push_dir(mesh: &MeshState, site: usize, fan: &[usize]) -> Option<P> {
    let m = fan.len();
    if m < 3 {
        return None;
    }
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    let p0 = unit_xyz(verts[site])?;
    let mut ccs = Vec::with_capacity(m);
    for &t in fan {
        let [a, b, c] = tris[t];
        ccs.push(triangle_circumcenter_unit(
            unit_xyz(verts[a])?,
            unit_xyz(verts[b])?,
            unit_xyz(verts[c])?,
        )?);
    }
    let mut best_len = f64::INFINITY;
    let mut best_k = 0usize;
    for k in 0..m {
        let d = arc_unit(ccs[k], ccs[(k + 1) % m]);
        if d < best_len {
            best_len = d;
            best_k = k;
        }
    }
    let tri_a = tris[fan[best_k]];
    let tri_b = tris[fan[(best_k + 1) % m]];
    let nb = tri_a
        .iter()
        .copied()
        .find(|&v| v != site && tri_b.contains(&v))?;
    let pn = unit_xyz(verts[nb])?;
    let edge_vec = sub_p(pn, p0);
    normalize_p(project_tangent(super::cross_p(p0, edge_vec), p0))
}

/// Targeted localized micro-polish clearing rare severe dual edge-length CV
/// outliers (`cv > 0.346`, soft warning threshold `0.35`) at multi-threshold
/// fronts while strictly preserving angles, Delaunay legality, and area bounds.
pub(crate) fn polish_severe_dual_cv_outliers(
    mesh: &mut MeshState,
    contract: AngleContractId,
    sphere_radius: f64,
    bounds: &AreaBounds,
) {
    let (lo_guard, hi_guard) = internal_angle_guard(contract);
    let layout = ActiveLayout::build(mesh);
    let use_par = layout.slots.len() >= super::PAR_HEAVY_THRESHOLD;

    let scan_severe = |m: &MeshState| -> Vec<usize> {
        let pred = |&&site: &&usize| {
            let seed = layout.seeds[site];
            if seed == usize::MAX {
                return false;
            }
            let Ok(fan) = m.triangle_fan_from(site, seed) else {
                return false;
            };
            local_dual_ar_cv(m, &fan).is_some_and(|(_, cv)| cv > 0.346)
        };
        if use_par {
            layout.slots.par_iter().filter(pred).copied().collect()
        } else {
            layout.slots.iter().filter(pred).copied().collect()
        }
    };

    let init = scan_severe(mesh);
    if init.is_empty() {
        return;
    }
    if init.len() > 128 {
        polish_severe_dual_cv_tail_batched(mesh, &layout, contract, sphere_radius, bounds);
        let after_tail = scan_severe(mesh);
        if after_tail.is_empty() || after_tail.len() > 128 {
            return;
        }
    }

    let mut orig_cvt = vec![0.0_f64; mesh.vertices().len()];
    for &site in &layout.slots {
        let seed = layout.seeds[site];
        if seed == usize::MAX {
            continue;
        }
        if let Ok(fan) = mesh.triangle_fan_from(site, seed) {
            if let Some((_, off)) = local_uniform_centroid_and_off(mesh, site, &fan) {
                orig_cvt[site] = off;
            }
        }
    }

    let debug = std::env::var("EARTHMESH_DENSITY_SCVT_DEBUG").as_deref() == Ok("1");
    let mut ring_verts = Vec::with_capacity(12);
    let mut ring_caps: Vec<(f64, f64, f64)> = Vec::with_capacity(12);
    let mut ring_metrics: Vec<Option<(f64, f64, f64)>> = Vec::with_capacity(12);
    let floor_cv = 0.335_f64;

    let eval_ring =
        |m: &MeshState, verts_in_ring: &[usize], caps: &[(f64, f64, f64)]| -> Option<f64> {
            let mut sum_sq = 0.0_f64;
            let mut max_ex = 0.0_f64;
            for (&u, &(ar_cap, cv_cap, cvt_cap)) in verts_in_ring.iter().zip(caps.iter()) {
                let seed = layout.seeds[u];
                if seed == usize::MAX {
                    continue;
                }
                let fan = m.triangle_fan_from(u, seed).ok()?;
                let (ar, cv) = local_dual_ar_cv(m, &fan)?;
                if ar > ar_cap || cv > cv_cap {
                    return None;
                }
                let (_, cvt_off) = local_uniform_centroid_and_off(m, u, &fan)?;
                if cvt_off > cvt_cap {
                    return None;
                }
                let ex = (cv - floor_cv).max(0.0);
                sum_sq += ex * ex;
                max_ex = max_ex.max(ex);
            }
            Some(sum_sq.sqrt() + 0.5 * max_ex)
        };

    for _round in 0..24 {
        let severe = scan_severe(mesh);
        if severe.is_empty() || severe.len() > 128 {
            break;
        }
        let mut active = vec![false; mesh.vertices().len()];
        for site in severe {
            active[site] = true;
        }
        // Expand 2 rings so both primal and circumcenter-controlling neighbors can adjust.
        for _ in 0..2 {
            let base = active.clone();
            for &t in &layout.active_tris {
                let tri = mesh.triangles()[t];
                if tri.iter().any(|&v| base[v]) {
                    for &v in &tri {
                        active[v] = true;
                    }
                }
            }
        }

        let mut improved_any = false;
        for &site in &layout.slots {
            if !active[site] {
                continue;
            }
            let seed = layout.seeds[site];
            if seed == usize::MAX {
                continue;
            }
            let Ok(fan) = mesh.triangle_fan_from(site, seed) else {
                continue;
            };
            let Some(p0) = unit_xyz(mesh.vertices()[site]) else {
                continue;
            };
            collect_ring_verts(mesh, &fan, &mut ring_verts);
            ring_caps.clear();
            ring_metrics.clear();
            let mut sum_sq = 0.0_f64;
            let mut max_ex = 0.0_f64;
            let mut ring_max_cv = 0.0_f64;
            let mut ring_ok = true;
            for &u in &ring_verts {
                let u_seed = layout.seeds[u];
                if u_seed == usize::MAX {
                    ring_metrics.push(None);
                    continue;
                }
                let Ok(u_fan) = mesh.triangle_fan_from(u, u_seed) else {
                    ring_ok = false;
                    break;
                };
                let (Some((ar, cv)), Some((_, cvt_off))) = (
                    local_dual_ar_cv(mesh, &u_fan),
                    local_uniform_centroid_and_off(mesh, u, &u_fan),
                ) else {
                    ring_ok = false;
                    break;
                };
                ring_max_cv = ring_max_cv.max(cv);
                ring_metrics.push(Some((ar, cv, cvt_off)));
                let ex = (cv - floor_cv).max(0.0);
                sum_sq += ex * ex;
                max_ex = max_ex.max(ex);
            }
            if !ring_ok {
                continue;
            }
            for (&u, m) in ring_verts.iter().zip(ring_metrics.iter()) {
                let Some((ar, cv, cvt_off)) = *m else {
                    ring_caps.push((f64::INFINITY, f64::INFINITY, f64::INFINITY));
                    continue;
                };
                let cv_cap = if cv > 0.346 {
                    (cv + 0.008).min(ring_max_cv).max(0.346)
                } else {
                    0.346
                };
                let cvt_cap = orig_cvt[u].max(0.014).max(cvt_off);
                ring_caps.push((ar.max(4.88), cv_cap, cvt_cap));
            }
            let orig_score = sum_sq.sqrt() + 0.5 * max_ex;
            let any_constrained = ring_verts.iter().any(|&u| bounds.is_constrained(u));

            let mut ml = f64::INFINITY;
            for &t in &fan {
                for &nb in &mesh.triangles()[t] {
                    if nb != site {
                        if let Some(pn) = unit_xyz(mesh.vertices()[nb]) {
                            ml = ml.min(mag_p(sub_p(pn, p0)));
                        }
                    }
                }
            }
            if !ml.is_finite() || ml <= 0.0 {
                continue;
            }

            let orig_cart = mesh.vertices()[site];
            let mut best_u: Option<P> = None;
            let mut best_score = orig_score;

            let try_dir = |m: &mut MeshState,
                           dir: P,
                           scales: &[f64],
                           best_u: &mut Option<P>,
                           best_score: &mut f64| {
                let dn = mag_p(dir);
                if !dn.is_finite() || dn <= 1.0e-12 {
                    return;
                }
                for &s in scales {
                    let Some(cand_u) = normalize_p(add_p(p0, scale_p(dir, s))) else {
                        continue;
                    };
                    m.move_vertex(
                        site,
                        CartesianPoint::new(
                            cand_u[0] * sphere_radius,
                            cand_u[1] * sphere_radius,
                            cand_u[2] * sphere_radius,
                        ),
                    );
                    let ang_ok = fan.iter().all(|&t| {
                        tri_angle_bounds(m.vertices(), m.triangles()[t])
                            .is_some_and(|(lo, hi)| lo >= lo_guard && hi <= hi_guard)
                    });
                    if !ang_ok || !fan_edges_legal(m, &fan) {
                        continue;
                    }
                    if any_constrained
                        && !ring_area_bounds_ok(m, &ring_verts, &layout.seeds, bounds)
                    {
                        continue;
                    }
                    if let Some(new_score) = eval_ring(m, &ring_verts, &ring_caps) {
                        if new_score < *best_score - 1.0e-6 {
                            *best_score = new_score;
                            *best_u = Some(cand_u);
                        }
                    }
                }
                m.move_vertex(site, orig_cart);
            };

            if let Some((c_unif, _)) = local_uniform_centroid_and_off(mesh, site, &fan) {
                let cent_dir = project_tangent(sub_p(c_unif, p0), p0);
                try_dir(
                    mesh,
                    cent_dir,
                    &[0.5, 0.25, 0.12],
                    &mut best_u,
                    &mut best_score,
                );
            }

            if let Some(perp) = shortest_dual_edge_push_dir(mesh, site, &fan) {
                let s_dir = scale_p(perp, ml);
                try_dir(
                    mesh,
                    s_dir,
                    &[0.10, 0.05, 0.025, 0.012, -0.10, -0.05, -0.025, -0.012],
                    &mut best_u,
                    &mut best_score,
                );
            }

            let ref_v = if p0[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            if let Some(e1) = normalize_p(super::cross_p(p0, ref_v)) {
                let e2 = super::cross_p(p0, e1);
                for k in 0..16 {
                    let ang = (k as f64) * (std::f64::consts::PI / 8.0);
                    let dir = add_p(scale_p(e1, ang.cos() * ml), scale_p(e2, ang.sin() * ml));
                    try_dir(
                        mesh,
                        dir,
                        &[0.10, 0.05, 0.025, 0.012, 0.005],
                        &mut best_u,
                        &mut best_score,
                    );
                }
            }

            if let Some(bu) = best_u {
                mesh.move_vertex(
                    site,
                    CartesianPoint::new(
                        bu[0] * sphere_radius,
                        bu[1] * sphere_radius,
                        bu[2] * sphere_radius,
                    ),
                );
                improved_any = true;
            } else {
                mesh.move_vertex(site, orig_cart);
            }
        }
        if !improved_any {
            break;
        }
    }
    if debug {
        let final_severe = scan_severe(mesh).len();
        eprintln!(
            "[density_scvt] severe CV polish: {}->{final_severe}",
            init.len()
        );
    }
}

/// Rolling worst-tail batch polish for large/deep meshes (`init.len() > 128`)
/// that previously bypassed `polish_severe_dual_cv_outliers`.
///
/// Uses lazy O(active_halo) `orig_cvt` caching and a tight CVT drift cap
/// (`<= orig_cvt + 0.002`, capped at `0.012`) so operator accuracy is never
/// traded away just to lower the worst-cell edge-length CV.
fn polish_severe_dual_cv_tail_batched(
    mesh: &mut MeshState,
    layout: &ActiveLayout,
    contract: AngleContractId,
    sphere_radius: f64,
    bounds: &AreaBounds,
) {
    let (lo_guard, hi_guard) = internal_angle_guard(contract);
    let use_par = layout.slots.len() >= super::PAR_HEAVY_THRESHOLD;
    let debug = std::env::var("EARTHMESH_DENSITY_SCVT_DEBUG").as_deref() == Ok("1");
    let floor_cv = 0.335_f64;

    let scan_scored = |m: &MeshState| -> Vec<(f64, usize)> {
        let score_one = |&site: &usize| -> Option<(f64, usize)> {
            let seed = layout.seeds[site];
            if seed == usize::MAX {
                return None;
            }
            let fan = m.triangle_fan_from(site, seed).ok()?;
            let (_, cv) = local_dual_ar_cv(m, &fan)?;
            if cv > 0.346 {
                Some((cv, site))
            } else {
                None
            }
        };
        let mut out: Vec<(f64, usize)> = if use_par {
            layout.slots.par_iter().filter_map(score_one).collect()
        } else {
            layout.slots.iter().filter_map(score_one).collect()
        };
        out.sort_by(|a, b| b.0.total_cmp(&a.0).then_with(|| a.1.cmp(&b.1)));
        out
    };

    let init_scored = scan_scored(mesh);
    if init_scored.is_empty() {
        return;
    }
    let init_count = init_scored.len();
    let init_max_cv = init_scored[0].0;

    let mut orig_cvt = vec![f64::NAN; mesh.vertices().len()];
    let mut ring_verts = Vec::with_capacity(12);
    let mut ring_caps: Vec<(f64, f64, f64)> = Vec::with_capacity(12);
    let mut ring_metrics: Vec<Option<(f64, f64, f64)>> = Vec::with_capacity(12);
    let mut max_cv_history: Vec<f64> = Vec::with_capacity(20);

    let eval_ring =
        |m: &MeshState, verts_in_ring: &[usize], caps: &[(f64, f64, f64)]| -> Option<f64> {
            let mut sum_sq = 0.0_f64;
            let mut max_ex = 0.0_f64;
            for (&u, &(ar_cap, cv_cap, cvt_cap)) in verts_in_ring.iter().zip(caps.iter()) {
                let seed = layout.seeds[u];
                if seed == usize::MAX {
                    continue;
                }
                let fan = m.triangle_fan_from(u, seed).ok()?;
                let (ar, cv) = local_dual_ar_cv(m, &fan)?;
                if ar > ar_cap || cv > cv_cap {
                    return None;
                }
                let (_, cvt_off) = local_uniform_centroid_and_off(m, u, &fan)?;
                if cvt_off > cvt_cap {
                    return None;
                }
                let ex = (cv - floor_cv).max(0.0);
                sum_sq += ex * ex;
                max_ex = max_ex.max(ex);
            }
            Some(sum_sq.sqrt() + 0.5 * max_ex)
        };

    for round in 0..20 {
        let severe = if round == 0 {
            init_scored.clone()
        } else {
            scan_scored(mesh)
        };
        if severe.is_empty() {
            break;
        }
        let round_max_cv = severe[0].0;
        max_cv_history.push(round_max_cv);
        if round >= 4 {
            let prev = max_cv_history[round - 3];
            if prev - round_max_cv < 5.0e-4 {
                break;
            }
        }

        let mut two_ring = vec![false; mesh.vertices().len()];
        let mut one_ring = vec![false; mesh.vertices().len()];
        for &(_, site) in severe.iter().take(64) {
            two_ring[site] = true;
        }
        for &(_, site) in severe.iter().skip(64).take(128) {
            one_ring[site] = true;
        }
        for _ in 0..2 {
            let base = two_ring.clone();
            for &t in &layout.active_tris {
                let tri = mesh.triangles()[t];
                if tri.iter().any(|&v| base[v]) {
                    for &v in &tri {
                        two_ring[v] = true;
                    }
                }
            }
        }
        let base_one = one_ring.clone();
        for &t in &layout.active_tris {
            let tri = mesh.triangles()[t];
            if tri.iter().any(|&v| base_one[v]) {
                for &v in &tri {
                    one_ring[v] = true;
                }
            }
        }

        let mut active_sites = Vec::with_capacity(1024);
        for &site in &layout.slots {
            if two_ring[site] || one_ring[site] {
                active_sites.push(site);
            }
        }

        let mut improved_any = false;
        for site in active_sites {
            let seed = layout.seeds[site];
            if seed == usize::MAX {
                continue;
            }
            let Ok(fan) = mesh.triangle_fan_from(site, seed) else {
                continue;
            };
            let Some(p0) = unit_xyz(mesh.vertices()[site]) else {
                continue;
            };
            collect_ring_verts(mesh, &fan, &mut ring_verts);
            ring_caps.clear();
            ring_metrics.clear();
            let mut sum_sq = 0.0_f64;
            let mut max_ex = 0.0_f64;
            let mut ring_max_cv = 0.0_f64;
            let mut ring_ok = true;
            for &u in &ring_verts {
                let u_seed = layout.seeds[u];
                if u_seed == usize::MAX {
                    ring_metrics.push(None);
                    continue;
                }
                let Ok(u_fan) = mesh.triangle_fan_from(u, u_seed) else {
                    ring_ok = false;
                    break;
                };
                let (Some((ar, cv)), Some((_, cvt_off))) = (
                    local_dual_ar_cv(mesh, &u_fan),
                    local_uniform_centroid_and_off(mesh, u, &u_fan),
                ) else {
                    ring_ok = false;
                    break;
                };
                if orig_cvt[u].is_nan() {
                    orig_cvt[u] = cvt_off;
                }
                ring_max_cv = ring_max_cv.max(cv);
                ring_metrics.push(Some((ar, cv, cvt_off)));
                let ex = (cv - floor_cv).max(0.0);
                sum_sq += ex * ex;
                max_ex = max_ex.max(ex);
            }
            if !ring_ok {
                continue;
            }
            for (&u, m) in ring_verts.iter().zip(ring_metrics.iter()) {
                let Some((ar, cv, cvt_off)) = *m else {
                    ring_caps.push((f64::INFINITY, f64::INFINITY, f64::INFINITY));
                    continue;
                };
                let cv_cap = if cv > 0.346 {
                    (cv + 0.010).min(ring_max_cv).max(0.346)
                } else {
                    0.346
                };
                // Tight CVT drift guard: never let local CVT slip past +0.002 (or 0.012 ceiling).
                let cvt_cap = (orig_cvt[u] + 0.002).min(0.012).max(cvt_off);
                ring_caps.push((ar.max(4.85), cv_cap, cvt_cap));
            }
            let orig_score = sum_sq.sqrt() + 0.5 * max_ex;
            let any_constrained = ring_verts.iter().any(|&u| bounds.is_constrained(u));

            let mut ml = f64::INFINITY;
            for &t in &fan {
                for &nb in &mesh.triangles()[t] {
                    if nb != site {
                        if let Some(pn) = unit_xyz(mesh.vertices()[nb]) {
                            ml = ml.min(mag_p(sub_p(pn, p0)));
                        }
                    }
                }
            }
            if !ml.is_finite() || ml <= 0.0 {
                continue;
            }

            let orig_cart = mesh.vertices()[site];
            let mut best_u: Option<P> = None;
            let mut best_score = orig_score;

            let try_dir = |m: &mut MeshState,
                           dir: P,
                           scales: &[f64],
                           best_u: &mut Option<P>,
                           best_score: &mut f64| {
                let dn = mag_p(dir);
                if !dn.is_finite() || dn <= 1.0e-12 {
                    return;
                }
                for &s in scales {
                    let Some(cand_u) = normalize_p(add_p(p0, scale_p(dir, s))) else {
                        continue;
                    };
                    m.move_vertex(
                        site,
                        CartesianPoint::new(
                            cand_u[0] * sphere_radius,
                            cand_u[1] * sphere_radius,
                            cand_u[2] * sphere_radius,
                        ),
                    );
                    let ang_ok = fan.iter().all(|&t| {
                        tri_angle_bounds(m.vertices(), m.triangles()[t])
                            .is_some_and(|(lo, hi)| lo >= lo_guard && hi <= hi_guard)
                    });
                    if !ang_ok || !fan_edges_legal(m, &fan) {
                        continue;
                    }
                    if any_constrained
                        && !ring_area_bounds_ok(m, &ring_verts, &layout.seeds, bounds)
                    {
                        continue;
                    }
                    if let Some(new_score) = eval_ring(m, &ring_verts, &ring_caps) {
                        if new_score < *best_score - 1.0e-6 {
                            *best_score = new_score;
                            *best_u = Some(cand_u);
                        }
                    }
                }
                m.move_vertex(site, orig_cart);
            };

            if let Some((c_unif, _)) = local_uniform_centroid_and_off(mesh, site, &fan) {
                let cent_dir = project_tangent(sub_p(c_unif, p0), p0);
                try_dir(
                    mesh,
                    cent_dir,
                    &[0.5, 0.25, 0.12],
                    &mut best_u,
                    &mut best_score,
                );
            }

            if let Some(perp) = shortest_dual_edge_push_dir(mesh, site, &fan) {
                let s_dir = scale_p(perp, ml);
                try_dir(
                    mesh,
                    s_dir,
                    &[0.10, 0.05, 0.025, 0.012, -0.10, -0.05, -0.025, -0.012],
                    &mut best_u,
                    &mut best_score,
                );
            }

            let ref_v = if p0[2].abs() < 0.9 {
                [0.0, 0.0, 1.0]
            } else {
                [1.0, 0.0, 0.0]
            };
            if let Some(e1) = normalize_p(super::cross_p(p0, ref_v)) {
                let e2 = super::cross_p(p0, e1);
                for k in 0..16 {
                    let ang = (k as f64) * (std::f64::consts::PI / 8.0);
                    let dir = add_p(scale_p(e1, ang.cos() * ml), scale_p(e2, ang.sin() * ml));
                    try_dir(
                        mesh,
                        dir,
                        &[0.10, 0.05, 0.025, 0.012, 0.005],
                        &mut best_u,
                        &mut best_score,
                    );
                }
            }

            if let Some(bu) = best_u {
                mesh.move_vertex(
                    site,
                    CartesianPoint::new(
                        bu[0] * sphere_radius,
                        bu[1] * sphere_radius,
                        bu[2] * sphere_radius,
                    ),
                );
                improved_any = true;
            } else {
                mesh.move_vertex(site, orig_cart);
            }
        }
        if !improved_any {
            break;
        }
    }
    if debug {
        let final_scored = scan_scored(mesh);
        let final_max = final_scored.first().map(|&(cv, _)| cv).unwrap_or(0.0);
        eprintln!(
            "[density_scvt] severe CV tail polish (tight CVT): {} ({init_max_cv:.4})->{} ({final_max:.4})",
            init_count,
            final_scored.len()
        );
    }
}
