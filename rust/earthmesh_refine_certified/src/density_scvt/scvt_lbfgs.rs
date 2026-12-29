//! Diagonally preconditioned L-BFGS variable-density SCVT optimizer on `S^2`.
//!
//! Minimizes `E = sum_i int_{V_i} rho(y) ||y - x_i||^2 dA(y) = 2 sum_i (M_i - x_i . P_i)`
//! with exact Riemannian gradient `g_i = -2 (P_i - (P_i . x_i) x_i)` and
//! diagonal preconditioner `D_i = 1 / (2 M_i)`.

use std::collections::VecDeque;

use earthmesh_mesh::{in_circle_on_sphere, orientation_on_sphere, CartesianPoint, MeshState, Sign};
use rayon::prelude::*;

use super::size_field::SmoothSizeField;
use super::{
    add_p, cross_p, dot_p, legalize_all_illegal_edges, mag_p, normalize_p, project_tangent,
    scale_p, site_seeds, sub_p, triangle_circumcenter_unit, unit_xyz, vdot_p, P,
    PAR_HEAVY_THRESHOLD, PAR_VEC_THRESHOLD,
};

const LBFGS_MEMORY_COARSE: usize = 10;
const LBFGS_MEMORY_FINE: usize = 16;
const MAX_LOCAL_STEP_FACTOR: f64 = 0.35;
const ARMIJO_C1: f64 = 1.0e-4;
const MAX_LINE_SEARCH_STEPS: usize = 12;

/// Precomputed active-slot indexing and CSR triangle fans for deterministic parallel L-BFGS.
pub(crate) struct ActiveLayout {
    pub(crate) slots: Vec<usize>,
    pub(crate) slot_to_idx: Vec<usize>,
    pub(crate) seeds: Vec<usize>,
    pub(crate) active_tris: Vec<usize>,
    pub(crate) fan_offsets: Vec<usize>,
    pub(crate) fan_tris: Vec<usize>,
}

impl ActiveLayout {
    pub(crate) fn build(mesh: &MeshState) -> Self {
        let slots: Vec<usize> = mesh.active_vertex_slots().collect();
        let mut slot_to_idx = vec![usize::MAX; mesh.vertices().len()];
        for (i, &s) in slots.iter().enumerate() {
            slot_to_idx[s] = i;
        }
        let seeds = site_seeds(mesh);
        let active_tris: Vec<usize> = mesh.active_triangle_slots().collect();
        let mut fan_offsets = Vec::with_capacity(slots.len() + 1);
        let mut fan_tris = Vec::with_capacity(slots.len() * 6);
        let mut tmp = Vec::with_capacity(12);
        fan_offsets.push(0);
        for &site in &slots {
            let seed = seeds[site];
            if seed != usize::MAX && mesh.triangle_fan_into(site, seed, &mut tmp).is_ok() {
                fan_tris.extend_from_slice(&tmp);
            }
            fan_offsets.push(fan_tris.len());
        }
        Self {
            slots,
            slot_to_idx,
            seeds,
            active_tris,
            fan_offsets,
            fan_tris,
        }
    }
}

/// Exact Van Oosterom-Strackee spherical excess for unit-sphere triangle `(a, b, c)`.
#[inline]
pub(crate) fn fast_spherical_triangle_area_unit(a: P, b: P, c: P) -> f64 {
    let num = dot_p(a, cross_p(sub_p(b, a), sub_p(c, a))).abs();
    let den = 1.0 + dot_p(a, b) + dot_p(b, c) + dot_p(c, a);
    2.0 * num.atan2(den)
}

/// Compute `tri_cc[t]` (unit outward circumcenter) for all live triangles from
/// a dense unit-position slice indexed by `ActiveLayout`.
fn compute_tri_circumcenters(mesh: &MeshState, layout: &ActiveLayout, x: &[P]) -> Option<Vec<P>> {
    let tris = mesh.triangles();
    let mut cc = vec![[0.0; 3]; tris.len()];
    let compute_one = |&t: &usize| {
        let [a, b, c] = tris[t];
        let pa = x[layout.slot_to_idx[a]];
        let pb = x[layout.slot_to_idx[b]];
        let pc = x[layout.slot_to_idx[c]];
        triangle_circumcenter_unit(pa, pb, pc).map(|center| (t, center))
    };
    let computed: Option<Vec<(usize, P)>> = if x.len() >= PAR_HEAVY_THRESHOLD {
        layout.active_tris.par_iter().map(compute_one).collect()
    } else {
        layout.active_tris.iter().map(compute_one).collect()
    };
    for (t, center) in computed? {
        cc[t] = center;
    }
    Some(cc)
}

#[inline]
fn accum_subtri_depth(
    p0: P,
    tri: [P; 3],
    orient_sign: f64,
    field: &SmoothSizeField,
    beta: f64,
    depth: u8,
    acc: &mut (f64, P, P, f64),
) {
    let [a, b, c] = tri;
    if depth > 0 {
        if let (Some(mab), Some(mbc), Some(mca)) = (
            normalize_p(add_p(a, b)),
            normalize_p(add_p(b, c)),
            normalize_p(add_p(c, a)),
        ) {
            let next = depth - 1;
            accum_subtri_depth(p0, [a, mab, mca], orient_sign, field, beta, next, acc);
            accum_subtri_depth(p0, [mab, b, mbc], orient_sign, field, beta, next, acc);
            accum_subtri_depth(p0, [mca, mbc, c], orient_sign, field, beta, next, acc);
            accum_subtri_depth(p0, [mab, mbc, mca], orient_sign, field, beta, next, acc);
            return;
        }
    }
    let raw_area = fast_spherical_triangle_area_unit(a, b, c);
    if !raw_area.is_finite() || raw_area <= 0.0 {
        return;
    }
    let area = raw_area * orient_sign;
    let q1 = normalize_p(add_p(a, b)).unwrap_or(a);
    let q2 = normalize_p(add_p(b, c)).unwrap_or(b);
    let q3 = normalize_p(add_p(c, a)).unwrap_or(c);
    let r1 = field.rho_pow_at(q1, beta);
    let r2 = field.rho_pow_at(q2, beta);
    let r3 = field.rho_pow_at(q3, beta);
    let w = area / 3.0;
    let w1 = w * r1;
    let w2 = w * r2;
    let w3 = w * r3;
    acc.0 += w1 + w2 + w3;
    acc.1[0] += w1 * q1[0] + w2 * q2[0] + w3 * q3[0];
    acc.1[1] += w1 * q1[1] + w2 * q2[1] + w3 * q3[1];
    acc.1[2] += w1 * q1[2] + w2 * q2[2] + w3 * q3[2];
    // Cancellation-free relative first moment and squared chordal energy:
    // ||q - p0||^2 = 2 (1 - p0 . q).
    let d1 = sub_p(q1, p0);
    let d2 = sub_p(q2, p0);
    let d3 = sub_p(q3, p0);
    acc.2[0] += w1 * d1[0] + w2 * d2[0] + w3 * d3[0];
    acc.2[1] += w1 * d1[1] + w2 * d2[1] + w3 * d3[1];
    acc.2[2] += w1 * d1[2] + w2 * d2[2] + w3 * d3[2];
    acc.3 += w1 * dot_p(d1, d1) + w2 * dot_p(d2, d2) + w3 * dot_p(d3, d3);
}

/// Evaluate density-weighted Voronoi moments `(M_i, P_i)` for every active site
/// using recursive midpoint quadrature (`quad_depth`: 0 = 3-pt, 1 = 12-pt, 2 = 48-pt)
/// on each sub-triangle `(x_i, v_k, v_{k+1})`.
pub(crate) fn evaluate_scvt_moments_ex(
    mesh: &MeshState,
    layout: &ActiveLayout,
    x: &[P],
    tri_cc: &[P],
    field: &SmoothSizeField,
    beta: f64,
    quad_depth: u8,
) -> (Vec<f64>, Vec<P>) {
    let (masses, ps, _, _, _) =
        evaluate_scvt_moments_energy_with_folds(mesh, layout, x, tri_cc, field, beta, quad_depth);
    (masses, ps)
}

/// Evaluate density-weighted Voronoi moments, cancellation-free relative
/// moments/energies, and the count of folded dual sub-triangles.
fn evaluate_scvt_moments_energy_with_folds(
    _mesh: &MeshState,
    layout: &ActiveLayout,
    x: &[P],
    tri_cc: &[P],
    field: &SmoothSizeField,
    beta: f64,
    quad_depth: u8,
) -> (Vec<f64>, Vec<P>, Vec<P>, Vec<f64>, usize) {
    let eval_site = |idx: usize| {
        let p0 = x[idx];
        let fan = &layout.fan_tris[layout.fan_offsets[idx]..layout.fan_offsets[idx + 1]];
        let m = fan.len();
        if m < 3 {
            return (0.0, [0.0; 3], [0.0; 3], 0.0, 0usize);
        }
        let mut acc = (0.0_f64, [0.0_f64; 3], [0.0_f64; 3], 0.0_f64);
        let mut folds = 0usize;
        if quad_depth == 0 && m <= 16 {
            let mut q_spokes = [[0.0_f64; 3]; 16];
            let mut r_spokes = [0.0_f64; 16];
            for k in 0..m {
                let va = tri_cc[fan[k]];
                let qk = normalize_p(add_p(p0, va)).unwrap_or(p0);
                q_spokes[k] = qk;
                r_spokes[k] = field.rho_pow_at(qk, beta);
            }
            for k in 0..m {
                let kn = if k + 1 == m { 0 } else { k + 1 };
                let va = tri_cc[fan[k]];
                let vb = tri_cc[fan[kn]];
                let orient = dot_p(cross_p(sub_p(va, p0), sub_p(vb, p0)), p0);
                let edge_scale = mag_p(sub_p(va, p0)) * mag_p(sub_p(vb, p0));
                if orient < -1.0e-9 * edge_scale.max(1.0e-24) {
                    folds += 1;
                }
                let raw_area = fast_spherical_triangle_area_unit(p0, va, vb);
                if !raw_area.is_finite() || raw_area <= 0.0 {
                    continue;
                }
                let orient_sign = if orient >= 0.0 { 1.0 } else { -1.0 };
                let w = (raw_area * orient_sign) / 3.0;
                let q1 = q_spokes[k];
                let r1 = r_spokes[k];
                let q2 = normalize_p(add_p(va, vb)).unwrap_or(va);
                let r2 = field.rho_pow_at(q2, beta);
                let q3 = q_spokes[kn];
                let r3 = r_spokes[kn];
                let w1 = w * r1;
                let w2 = w * r2;
                let w3 = w * r3;
                acc.0 += w1 + w2 + w3;
                acc.1[0] += w1 * q1[0] + w2 * q2[0] + w3 * q3[0];
                acc.1[1] += w1 * q1[1] + w2 * q2[1] + w3 * q3[1];
                acc.1[2] += w1 * q1[2] + w2 * q2[2] + w3 * q3[2];
                let d1 = sub_p(q1, p0);
                let d2 = sub_p(q2, p0);
                let d3 = sub_p(q3, p0);
                acc.2[0] += w1 * d1[0] + w2 * d2[0] + w3 * d3[0];
                acc.2[1] += w1 * d1[1] + w2 * d2[1] + w3 * d3[1];
                acc.2[2] += w1 * d1[2] + w2 * d2[2] + w3 * d3[2];
                acc.3 += w1 * dot_p(d1, d1) + w2 * dot_p(d2, d2) + w3 * dot_p(d3, d3);
            }
            return (acc.0, acc.1, acc.2, acc.3, folds);
        }
        for k in 0..m {
            let kn = if k + 1 == m { 0 } else { k + 1 };
            let va = tri_cc[fan[k]];
            let vb = tri_cc[fan[kn]];
            // Signed sub-triangle area relative to CCW fan order around p0 keeps
            // energy C^1-continuous if a Voronoi edge temporarily folds during line search.
            let orient = dot_p(cross_p(sub_p(va, p0), sub_p(vb, p0)), p0);
            let edge_scale = mag_p(sub_p(va, p0)) * mag_p(sub_p(vb, p0));
            if orient < -1.0e-9 * edge_scale.max(1.0e-24) {
                folds += 1;
            }
            let orient_sign = if orient >= 0.0 { 1.0 } else { -1.0 };
            accum_subtri_depth(
                p0,
                [p0, va, vb],
                orient_sign,
                field,
                beta,
                quad_depth,
                &mut acc,
            );
        }
        (acc.0, acc.1, acc.2, acc.3, folds)
    };
    let moments: Vec<(f64, P, P, f64, usize)> = if x.len() >= PAR_HEAVY_THRESHOLD {
        (0..layout.slots.len())
            .into_par_iter()
            .map(eval_site)
            .collect()
    } else {
        (0..layout.slots.len()).map(eval_site).collect()
    };

    let mut masses = Vec::with_capacity(moments.len());
    let mut ps = Vec::with_capacity(moments.len());
    let mut p_diffs = Vec::with_capacity(moments.len());
    let mut energies = Vec::with_capacity(moments.len());
    let mut folded_count = 0usize;
    for (m, p, pd, e, f) in moments {
        masses.push(m);
        ps.push(p);
        p_diffs.push(pd);
        energies.push(e);
        folded_count += f;
    }
    (masses, ps, p_diffs, energies, folded_count)
}

/// Evaluate SCVT energy `E = sum_i sum_q w_q r_q ||q - x_i||^2` and tangent gradient
/// `g_i = -2 proj_{T_{x_i}}(sum_q w_q r_q (q - x_i))` without catastrophic cancellation.
/// Rejects (`None`) any state with non-positive mass or negative per-cell energy.
fn evaluate_energy_and_grad_ex(
    mesh: &MeshState,
    layout: &ActiveLayout,
    x: &[P],
    field: &SmoothSizeField,
    beta: f64,
    quad_depth: u8,
) -> Option<(f64, Vec<P>, Vec<f64>, usize)> {
    let tri_cc = compute_tri_circumcenters(mesh, layout, x)?;
    let (masses, _ps, p_diffs, energies, folded_count) =
        evaluate_scvt_moments_energy_with_folds(mesh, layout, x, &tri_cc, field, beta, quad_depth);
    let eval_term = |i: usize| {
        let xi = x[i];
        let p_diff = p_diffs[i];
        let m_i = masses[i];
        let e_i = energies[i];
        if !m_i.is_finite() || m_i <= 0.0 || !e_i.is_finite() || e_i < -1.0e-15 {
            return None;
        }
        let g_i = scale_p(project_tangent(p_diff, xi), -2.0);
        Some((e_i, g_i))
    };
    let terms: Option<Vec<(f64, P)>> = if x.len() >= PAR_VEC_THRESHOLD {
        (0..x.len()).into_par_iter().map(eval_term).collect()
    } else {
        (0..x.len()).map(eval_term).collect()
    };
    let terms = terms?;
    // Deterministic chunked summation.
    let energy: f64 = terms
        .chunks(4096)
        .map(|ch| ch.iter().map(|t| t.0).sum::<f64>())
        .sum();
    if !energy.is_finite() || energy <= 0.0 {
        return None;
    }
    let grad: Vec<P> = terms.into_iter().map(|t| t.1).collect();
    Some((energy, grad, masses, folded_count))
}

type BarrierTriContrib = (f64, [(usize, P, f64); 3]);

/// Evaluate the C^2 cubic spherical angle-window barrier on `S^2`.
///
/// Penalizes triangle corner cosines outside `[cos(hi_deg), cos(lo_deg)]` with
/// `phi(d) = (weight / 3) * d^3`, returning `(energy, tangent_grad, h_diag)`.
pub(crate) fn evaluate_angle_barrier(
    mesh: &MeshState,
    layout: &ActiveLayout,
    x: &[P],
    lo_deg: f64,
    hi_deg: f64,
    weight: f64,
) -> (f64, Vec<P>, Vec<f64>) {
    let n = x.len();
    if weight <= 0.0 {
        return (0.0, vec![[0.0; 3]; n], vec![0.0; n]);
    }
    let c_hi = hi_deg.to_radians().cos();
    let c_lo = lo_deg.to_radians().cos();
    let tris = mesh.triangles();

    let eval_tri = |&t: &usize| {
        let [a, b, c] = tris[t];
        let ia = layout.slot_to_idx[a];
        let ib = layout.slot_to_idx[b];
        let ic = layout.slot_to_idx[c];
        let mut e_t = 0.0_f64;
        let mut g_acc = [[0.0_f64; 3]; 3];
        let mut h_acc = [0.0_f64; 3];
        let corners = [(0usize, 1usize, 2usize), (1, 2, 0), (2, 0, 1)];
        let idxs = [ia, ib, ic];
        for (ku, kv, kw) in corners {
            let u = x[idxs[ku]];
            let v = x[idxs[kv]];
            let w = x[idxs[kw]];
            let n1 = cross_p(u, v);
            let n2 = cross_p(u, w);
            let l1 = mag_p(n1);
            let l2 = mag_p(n2);
            if l1 <= 1.0e-15 || l2 <= 1.0e-15 {
                continue;
            }
            let n1h = scale_p(n1, 1.0 / l1);
            let n2h = scale_p(n2, 1.0 / l2);
            let cos_a = dot_p(n1h, n2h).clamp(-1.0, 1.0);
            let (d, sign) = if cos_a < c_hi {
                (c_hi - cos_a, -1.0)
            } else if cos_a > c_lo {
                (cos_a - c_lo, 1.0)
            } else {
                continue;
            };
            e_t += (weight / 3.0) * d * d * d;
            let dphi_dc = sign * weight * d * d;
            let h_c = 2.0 * weight * d;
            let q1 = scale_p(sub_p(n2h, scale_p(n1h, cos_a)), 1.0 / l1);
            let q2 = scale_p(sub_p(n1h, scale_p(n2h, cos_a)), 1.0 / l2);
            let gu = add_p(cross_p(v, q1), cross_p(w, q2));
            let gv = cross_p(q1, u);
            let gw = cross_p(q2, u);
            for (slot, gk) in [(ku, gu), (kv, gv), (kw, gw)] {
                g_acc[slot] = add_p(g_acc[slot], scale_p(gk, dphi_dc));
                h_acc[slot] += h_c * dot_p(gk, gk);
            }
        }
        (e_t > 0.0).then_some((
            e_t,
            [
                (ia, g_acc[0], h_acc[0]),
                (ib, g_acc[1], h_acc[1]),
                (ic, g_acc[2], h_acc[2]),
            ],
        ))
    };
    let sparse: Vec<BarrierTriContrib> = if n >= PAR_HEAVY_THRESHOLD {
        layout.active_tris.par_iter().filter_map(eval_tri).collect()
    } else {
        layout.active_tris.iter().filter_map(eval_tri).collect()
    };

    let mut e_bar = 0.0_f64;
    let mut g_bar = vec![[0.0_f64; 3]; n];
    let mut h_bar = vec![0.0_f64; n];
    for (e_t, contrib) in sparse {
        e_bar += e_t;
        for (idx, gi, hi) in contrib {
            g_bar[idx] = add_p(g_bar[idx], gi);
            h_bar[idx] += hi;
        }
    }
    for i in 0..n {
        if dot_p(g_bar[i], g_bar[i]) > 0.0 {
            g_bar[i] = project_tangent(g_bar[i], x[i]);
        }
    }
    (e_bar, g_bar, h_bar)
}

type ObjectiveEval = (f64, Vec<P>, Vec<f64>, Vec<f64>, usize, f64);

fn evaluate_objective_and_grad(
    mesh: &MeshState,
    layout: &ActiveLayout,
    x: &[P],
    field: &SmoothSizeField,
    cfg: ScvtOptConfig,
    barrier_weight: f64,
) -> Option<ObjectiveEval> {
    let (e_scvt, mut g, masses, folded) =
        evaluate_energy_and_grad_ex(mesh, layout, x, field, cfg.beta, cfg.quad_depth)?;
    if let Some((lo_deg, hi_deg, _)) = cfg.soft_angle_barrier {
        if barrier_weight > 0.0 {
            let (e_bar, g_bar, h_bar) =
                evaluate_angle_barrier(mesh, layout, x, lo_deg, hi_deg, barrier_weight);
            if g.len() >= PAR_VEC_THRESHOLD {
                g.par_iter_mut()
                    .zip(g_bar.par_iter())
                    .for_each(|(gi, &bi)| *gi = add_p(*gi, bi));
            } else {
                g.iter_mut()
                    .zip(g_bar.iter())
                    .for_each(|(gi, &bi)| *gi = add_p(*gi, bi));
            }
            return Some((e_scvt + e_bar, g, masses, h_bar, folded, e_bar));
        }
    }
    Some((e_scvt, g, masses, vec![0.0; x.len()], folded, 0.0))
}

/// Evaluate the variable-density SCVT energy `E` on the current mesh state.
pub(crate) fn scvt_energy_value(
    mesh: &MeshState,
    field: &SmoothSizeField,
    beta: f64,
    quad_depth: u8,
) -> Option<f64> {
    let layout = ActiveLayout::build(mesh);
    let x = read_positions_from_mesh(mesh, &layout);
    evaluate_energy_and_grad_ex(mesh, &layout, &x, field, beta, quad_depth).map(|(e, _, _, _)| e)
}

/// Compute minimum incident edge length on unit sphere for each active site.
pub(crate) fn local_min_edge_lengths(mesh: &MeshState, layout: &ActiveLayout, x: &[P]) -> Vec<f64> {
    let tris = mesh.triangles();
    let mut min_len = vec![f64::INFINITY; x.len()];
    for &t in &layout.active_tris {
        let [a, b, c] = tris[t];
        let ia = layout.slot_to_idx[a];
        let ib = layout.slot_to_idx[b];
        let ic = layout.slot_to_idx[c];
        let dab = mag_p(sub_p(x[ia], x[ib]));
        let dbc = mag_p(sub_p(x[ib], x[ic]));
        let dca = mag_p(sub_p(x[ic], x[ia]));
        min_len[ia] = min_len[ia].min(dab).min(dca);
        min_len[ib] = min_len[ib].min(dab).min(dbc);
        min_len[ic] = min_len[ic].min(dbc).min(dca);
    }
    for v in &mut min_len {
        if !v.is_finite() || *v <= 0.0 {
            *v = 0.0;
        }
    }
    min_len
}

fn all_triangles_positively_oriented(mesh: &MeshState, layout: &ActiveLayout, x: &[P]) -> bool {
    let tris = mesh.triangles();
    let cp = |p: P| CartesianPoint::new(p[0], p[1], p[2]);
    let ok = |&t: &usize| {
        let [a, b, c] = tris[t];
        let pa = cp(x[layout.slot_to_idx[a]]);
        let pb = cp(x[layout.slot_to_idx[b]]);
        let pc = cp(x[layout.slot_to_idx[c]]);
        matches!(orientation_on_sphere(pa, pb, pc), Ok(Sign::Positive))
    };
    if x.len() >= PAR_HEAVY_THRESHOLD {
        layout.active_tris.par_iter().all(ok)
    } else {
        layout.active_tris.iter().all(ok)
    }
}

fn min_corner_cos_on_sphere(mesh: &MeshState, layout: &ActiveLayout, x: &[P]) -> f64 {
    let tris = mesh.triangles();
    let tri_min = |&t: &usize| {
        let [a, b, c] = tris[t];
        let pa = x[layout.slot_to_idx[a]];
        let pb = x[layout.slot_to_idx[b]];
        let pc = x[layout.slot_to_idx[c]];
        let mut min_c = 1.0_f64;
        for (u, v, w) in [(pa, pb, pc), (pb, pc, pa), (pc, pa, pb)] {
            let n1 = cross_p(u, v);
            let n2 = cross_p(u, w);
            let denom = (dot_p(n1, n1) * dot_p(n2, n2)).sqrt();
            if denom > 0.0 {
                min_c = min_c.min(dot_p(n1, n2) / denom);
            }
        }
        min_c
    };
    if x.len() >= PAR_HEAVY_THRESHOLD {
        layout
            .active_tris
            .par_iter()
            .map(tri_min)
            .reduce(|| 1.0_f64, f64::min)
    } else {
        layout
            .active_tris
            .iter()
            .map(tri_min)
            .fold(1.0_f64, f64::min)
    }
}

fn all_triangles_valid_for_scvt(
    mesh: &MeshState,
    layout: &ActiveLayout,
    x: &[P],
    cos_floor_sq: f64,
) -> bool {
    let tris = mesh.triangles();
    let cp = |p: P| CartesianPoint::new(p[0], p[1], p[2]);
    let ok = |&t: &usize| {
        let [a, b, c] = tris[t];
        let pa = x[layout.slot_to_idx[a]];
        let pb = x[layout.slot_to_idx[b]];
        let pc = x[layout.slot_to_idx[c]];
        if !matches!(
            orientation_on_sphere(cp(pa), cp(pb), cp(pc)),
            Ok(Sign::Positive)
        ) {
            return false;
        }
        for (u, v, w) in [(pa, pb, pc), (pb, pc, pa), (pc, pa, pb)] {
            let n1 = cross_p(u, v);
            let n2 = cross_p(u, w);
            let d = dot_p(n1, n2);
            if d < 0.0 && d * d >= cos_floor_sq * dot_p(n1, n1) * dot_p(n2, n2) {
                return false;
            }
        }
        true
    };
    if x.len() >= PAR_HEAVY_THRESHOLD {
        layout.active_tris.par_iter().all(ok)
    } else {
        layout.active_tris.iter().all(ok)
    }
}

fn write_positions_to_mesh(
    mesh: &mut MeshState,
    layout: &ActiveLayout,
    x: &[P],
    sphere_radius: f64,
) {
    for (idx, &site) in layout.slots.iter().enumerate() {
        let p = x[idx];
        mesh.move_vertex(
            site,
            CartesianPoint::new(
                p[0] * sphere_radius,
                p[1] * sphere_radius,
                p[2] * sphere_radius,
            ),
        );
    }
}

pub(crate) fn read_positions_from_mesh(mesh: &MeshState, layout: &ActiveLayout) -> Vec<P> {
    let verts = mesh.vertices();
    layout
        .slots
        .iter()
        .map(|&s| unit_xyz(verts[s]).unwrap_or([0.0, 0.0, 1.0]))
        .collect()
}

/// Configuration for homotopy/quadrature/guard controls in SCVT optimization.
#[derive(Clone, Copy)]
pub(crate) struct ScvtOptConfig {
    pub(crate) beta: f64,
    pub(crate) quad_depth: u8,
    pub(crate) max_step_factor: f64,
    pub(crate) degree_bounded: bool,
    pub(crate) forbid_flat_nucleation: bool,
    pub(crate) nucleate_angle_sum_deg: f64,
    pub(crate) fixed_delaunay_guard: bool,
    pub(crate) angle_guard_deg: Option<(f64, f64)>,
    /// Optional C^2 cubic barrier on spherical triangle angles `(lo_deg, hi_deg, strength)`,
    /// where `strength` multiplies `e_gersho / n_cells`.
    pub(crate) soft_angle_barrier: Option<(f64, f64, f64)>,
}

impl Default for ScvtOptConfig {
    fn default() -> Self {
        Self {
            beta: 1.0,
            quad_depth: 0,
            max_step_factor: MAX_LOCAL_STEP_FACTOR,
            degree_bounded: false,
            forbid_flat_nucleation: false,
            nucleate_angle_sum_deg: 0.0,
            fixed_delaunay_guard: false,
            angle_guard_deg: None,
            soft_angle_barrier: None,
        }
    }
}

#[inline]
fn legalize_with_cfg(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    max_sweeps: usize,
    cfg: ScvtOptConfig,
) -> usize {
    if cfg.nucleate_angle_sum_deg > 180.0 {
        super::legalize_stress_relief(mesh, max_sweeps, cfg.nucleate_angle_sum_deg)
    } else if cfg.degree_bounded && cfg.forbid_flat_nucleation && field.contrast_ratio() > 1.5 {
        let (h_min, h_max) = field.h_min_max();
        super::legalize_degree_bounded_guarded(mesh, field, 1.06 * h_min, 0.92 * h_max, max_sweeps)
    } else if cfg.degree_bounded {
        super::legalize_degree_bounded(mesh, max_sweeps)
    } else {
        legalize_all_illegal_edges(mesh, max_sweeps)
    }
}

/// Homotopy- and quadrature-aware damped variable-density Lloyd sweeps.
pub(crate) fn damped_lloyd_sweeps_ex(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    sphere_radius: f64,
    sweeps: usize,
    omega: f64,
    cfg: ScvtOptConfig,
) -> usize {
    let mut total_flips = 0usize;
    for _ in 0..sweeps {
        let layout = ActiveLayout::build(mesh);
        let x = read_positions_from_mesh(mesh, &layout);
        let Some(tri_cc) = compute_tri_circumcenters(mesh, &layout, &x) else {
            break;
        };
        let (masses, ps) =
            evaluate_scvt_moments_ex(mesh, &layout, &x, &tri_cc, field, cfg.beta, cfg.quad_depth);
        let min_len = local_min_edge_lengths(mesh, &layout, &x);

        let mut cand = vec![[0.0; 3]; x.len()];
        let update_cand = |(i, out): (usize, &mut P)| {
            let xi = x[i];
            if masses[i] <= 0.0 || min_len[i] <= 0.0 {
                *out = xi;
                return;
            }
            let c_bar = scale_p(ps[i], 1.0 / masses[i]);
            let disp = project_tangent(sub_p(c_bar, xi), xi);
            let mut step = scale_p(disp, omega);
            let max_step = cfg.max_step_factor * min_len[i];
            let norm = mag_p(step);
            if norm > max_step && norm > 0.0 {
                step = scale_p(step, max_step / norm);
            }
            *out = normalize_p(add_p(xi, step)).unwrap_or(xi);
        };
        if x.len() >= PAR_VEC_THRESHOLD {
            cand.par_iter_mut().enumerate().for_each(update_cand);
        } else {
            cand.iter_mut().enumerate().for_each(update_cand);
        }

        let mut cur = cand;
        let mut accepted = all_triangles_positively_oriented(mesh, &layout, &cur);
        if !accepted {
            for _ in 0..5 {
                if x.len() >= PAR_VEC_THRESHOLD {
                    cur.par_iter_mut().zip(x.par_iter()).for_each(|(c, &xi)| {
                        *c = normalize_p(add_p(xi, scale_p(sub_p(*c, xi), 0.5))).unwrap_or(xi);
                    });
                } else {
                    cur.iter_mut().zip(x.iter()).for_each(|(c, &xi)| {
                        *c = normalize_p(add_p(xi, scale_p(sub_p(*c, xi), 0.5))).unwrap_or(xi);
                    });
                }
                if all_triangles_positively_oriented(mesh, &layout, &cur) {
                    accepted = true;
                    break;
                }
            }
        }
        if accepted {
            write_positions_to_mesh(mesh, &layout, &cur, sphere_radius);
        } else {
            break;
        }
        total_flips += legalize_with_cfg(mesh, field, 8, cfg);
    }
    total_flips
}

/// Adaptive damped Lloyd warm-start that runs until flips and displacements
/// settle enough for L-BFGS to build clean curvature history.
fn adaptive_lloyd_warmup_ex(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    sphere_radius: f64,
    max_sweeps: usize,
    omega: f64,
    cfg: ScvtOptConfig,
) -> (usize, usize) {
    let mut total_flips = 0usize;
    let mut last_flips = 0usize;
    let mut last_disp = 0.0_f64;
    let mut done = 0usize;
    for sweep in 0..max_sweeps {
        let layout = ActiveLayout::build(mesh);
        let x = read_positions_from_mesh(mesh, &layout);
        let Some(tri_cc) = compute_tri_circumcenters(mesh, &layout, &x) else {
            break;
        };
        let (masses, ps) =
            evaluate_scvt_moments_ex(mesh, &layout, &x, &tri_cc, field, cfg.beta, cfg.quad_depth);
        let min_len = local_min_edge_lengths(mesh, &layout, &x);

        let mut cand = vec![[0.0; 3]; x.len()];
        let update_cand = |(i, out): (usize, &mut P)| {
            let xi = x[i];
            if masses[i] <= 0.0 || min_len[i] <= 0.0 {
                *out = xi;
                return;
            }
            let c_bar = scale_p(ps[i], 1.0 / masses[i]);
            let disp = project_tangent(sub_p(c_bar, xi), xi);
            let mut step = scale_p(disp, omega);
            let max_step = cfg.max_step_factor * min_len[i];
            let norm = mag_p(step);
            if norm > max_step && norm > 0.0 {
                step = scale_p(step, max_step / norm);
            }
            *out = normalize_p(add_p(xi, step)).unwrap_or(xi);
        };
        if x.len() >= PAR_VEC_THRESHOLD {
            cand.par_iter_mut().enumerate().for_each(update_cand);
        } else {
            cand.iter_mut().enumerate().for_each(update_cand);
        }

        let mut accepted = all_triangles_positively_oriented(mesh, &layout, &cand);
        let mut cur = cand;
        if !accepted {
            for _ in 0..5 {
                if x.len() >= PAR_VEC_THRESHOLD {
                    cur.par_iter_mut().zip(x.par_iter()).for_each(|(c, &xi)| {
                        *c = normalize_p(add_p(xi, scale_p(sub_p(*c, xi), 0.5))).unwrap_or(xi);
                    });
                } else {
                    cur.iter_mut().zip(x.iter()).for_each(|(c, &xi)| {
                        *c = normalize_p(add_p(xi, scale_p(sub_p(*c, xi), 0.5))).unwrap_or(xi);
                    });
                }
                if all_triangles_positively_oriented(mesh, &layout, &cur) {
                    accepted = true;
                    break;
                }
            }
        }
        if !accepted {
            break;
        }
        let max_rel_disp: f64 = if x.len() >= PAR_VEC_THRESHOLD {
            cur.par_iter()
                .zip(x.par_iter().zip(min_len.par_iter()))
                .map(|(&cn, (&xo, &ml))| {
                    if ml > 0.0 {
                        mag_p(sub_p(cn, xo)) / ml
                    } else {
                        0.0
                    }
                })
                .reduce(|| 0.0_f64, f64::max)
        } else {
            cur.iter()
                .zip(x.iter().zip(min_len.iter()))
                .map(|(&cn, (&xo, &ml))| {
                    if ml > 0.0 {
                        mag_p(sub_p(cn, xo)) / ml
                    } else {
                        0.0
                    }
                })
                .fold(0.0_f64, f64::max)
        };
        write_positions_to_mesh(mesh, &layout, &cur, sphere_radius);
        let flips = legalize_with_cfg(mesh, field, 8, cfg);
        total_flips += flips;
        last_flips = flips;
        last_disp = max_rel_disp;
        done = sweep + 1;
        if (done >= 8 && flips == 0 && max_rel_disp < 0.015)
            || (done >= 25 && flips == 0 && max_rel_disp < 0.02)
            || (done >= 35 && flips.saturating_mul(5000) <= x.len() && max_rel_disp < 0.03)
        {
            break;
        }
    }
    if std::env::var("EARTHMESH_DENSITY_SCVT_DEBUG").as_deref() == Ok("1") {
        eprintln!(
            "[density_scvt] lloyd warmup: sweeps={done} flips={total_flips} last_flips={last_flips} max_disp={last_disp:.2e}"
        );
    }
    (done, total_flips)
}

fn collect_active_interior_edges(mesh: &MeshState, layout: &ActiveLayout) -> Vec<[usize; 4]> {
    let tris = mesh.triangles();
    let nbrs = mesh.neighbours();
    let mut edges = Vec::with_capacity(layout.active_tris.len() * 3 / 2);
    for &t in &layout.active_tris {
        let here = tris[t];
        let [a, b, c] = here;
        let ia = layout.slot_to_idx[a];
        let ib = layout.slot_to_idx[b];
        let ic = layout.slot_to_idx[c];
        for &nb in &nbrs[t] {
            if nb == 0 || nb <= t || !mesh.is_triangle_live(nb) {
                continue;
            }
            if let Some(opp) = tris[nb].iter().copied().find(|v| !here.contains(v)) {
                edges.push([ia, ib, ic, layout.slot_to_idx[opp]]);
            }
        }
    }
    edges
}

#[inline]
fn tri_min_max_cos(pa: P, pb: P, pc: P) -> (f64, f64) {
    let mut min_c = 1.0_f64;
    let mut max_c = -1.0_f64;
    for (u, v, w) in [(pa, pb, pc), (pb, pc, pa), (pc, pa, pb)] {
        let n1 = cross_p(u, v);
        let n2 = cross_p(u, w);
        let denom = (dot_p(n1, n1) * dot_p(n2, n2)).sqrt();
        if denom > 0.0 {
            let c = (dot_p(n1, n2) / denom).clamp(-1.0, 1.0);
            min_c = min_c.min(c);
            max_c = max_c.max(c);
        }
    }
    (min_c, max_c)
}

fn damp_dir_for_delaunay_and_angles(
    mesh: &MeshState,
    layout: &ActiveLayout,
    interior_edges: &[[usize; 4]],
    x: &[P],
    dir: &mut [P],
    cand: &mut [P],
    angle_guard_deg: (f64, f64),
) {
    let (lo_deg, hi_deg) = angle_guard_deg;
    let min_cos_floor = hi_deg.to_radians().cos();
    let max_cos_ceil = lo_deg.to_radians().cos();
    let tris = mesh.triangles();
    let cp = |p: P| CartesianPoint::new(p[0], p[1], p[2]);

    // Effective per-triangle cosine bounds ensure `x` itself is always strictly feasible,
    // allowing any initially out-of-window triangle to improve without ever regressing.
    let use_par_heavy = x.len() >= PAR_HEAVY_THRESHOLD;
    let use_par_vec = x.len() >= PAR_VEC_THRESHOLD;
    let eval_bound = |&t: &usize| {
        let [a, b, c] = tris[t];
        let pa = x[layout.slot_to_idx[a]];
        let pb = x[layout.slot_to_idx[b]];
        let pc = x[layout.slot_to_idx[c]];
        let (orig_min, orig_max) = tri_min_max_cos(pa, pb, pc);
        (
            min_cos_floor.min(orig_min - 1.0e-6),
            max_cos_ceil.max(orig_max + 1.0e-6),
        )
    };
    let tri_bounds: Vec<(f64, f64)> = if use_par_heavy {
        layout.active_tris.par_iter().map(eval_bound).collect()
    } else {
        layout.active_tris.iter().map(eval_bound).collect()
    };

    let mut marked = vec![false; x.len()];
    for pass in 0..8usize {
        if use_par_vec {
            cand.par_iter_mut()
                .zip(x.par_iter().zip(dir.par_iter()))
                .for_each(|(c, (&xi, &di))| {
                    *c = normalize_p(add_p(xi, di)).unwrap_or(xi);
                });
        } else {
            cand.iter_mut()
                .zip(x.iter().zip(dir.iter()))
                .for_each(|(c, (&xi, &di))| {
                    *c = normalize_p(add_p(xi, di)).unwrap_or(xi);
                });
        }

        let eval_bad_tri = |(ti, &t): (usize, &usize)| {
            let [a, b, c] = tris[t];
            let pa = cand[layout.slot_to_idx[a]];
            let pb = cand[layout.slot_to_idx[b]];
            let pc = cand[layout.slot_to_idx[c]];
            if !matches!(
                orientation_on_sphere(cp(pa), cp(pb), cp(pc)),
                Ok(Sign::Positive)
            ) {
                return Some(t);
            }
            let (c_min, c_max) = tri_min_max_cos(pa, pb, pc);
            let (t_floor, t_ceil) = tri_bounds[ti];
            if c_min < t_floor || c_max > t_ceil {
                Some(t)
            } else {
                None
            }
        };
        let bad_tris: Vec<usize> = if use_par_heavy {
            layout
                .active_tris
                .par_iter()
                .enumerate()
                .filter_map(eval_bad_tri)
                .collect()
        } else {
            layout
                .active_tris
                .iter()
                .enumerate()
                .filter_map(eval_bad_tri)
                .collect()
        };

        let eval_bad_edge = |&&[a, b, c, d]: &&[usize; 4]| {
            matches!(
                in_circle_on_sphere(cp(cand[a]), cp(cand[b]), cp(cand[c]), cp(cand[d])),
                Ok(Sign::Positive)
            )
        };
        let bad_edges: Vec<[usize; 4]> = if use_par_heavy {
            interior_edges
                .par_iter()
                .filter(eval_bad_edge)
                .copied()
                .collect()
        } else {
            interior_edges
                .iter()
                .filter(eval_bad_edge)
                .copied()
                .collect()
        };

        if bad_tris.is_empty() && bad_edges.is_empty() {
            break;
        }
        marked.fill(false);
        for t in bad_tris {
            for &v in &tris[t] {
                marked[layout.slot_to_idx[v]] = true;
            }
        }
        for [a, b, c, d] in bad_edges {
            marked[a] = true;
            marked[b] = true;
            marked[c] = true;
            marked[d] = true;
        }
        if pass < 4 {
            for (i, &m) in marked.iter().enumerate() {
                if m {
                    dir[i] = scale_p(dir[i], 0.25);
                }
            }
        } else {
            for (i, &m) in marked.iter().enumerate() {
                if m {
                    dir[i] = [0.0; 3];
                }
            }
        }
    }
}

fn compute_cos_floor_sq(
    mesh: &MeshState,
    layout: &ActiveLayout,
    x: &[P],
    cfg: ScvtOptConfig,
) -> f64 {
    let cur_min_cos = min_corner_cos_on_sphere(mesh, layout, x);
    let cap_cos = if cfg.nucleate_angle_sum_deg > 180.0 {
        -0.342_020 // 110 deg
    } else {
        -0.573_576 // 125 deg
    };
    let floor_cos = (cur_min_cos - 0.05).min(cap_cos).max(-0.984_808); // always strictly looser than current mesh, <= 170 deg
    floor_cos * floor_cos
}

/// Core two-loop preconditioned L-BFGS runner with optional sparse topology
/// legalization and a flip-free convergent tail.
fn run_lbfgs_loop(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    sphere_radius: f64,
    lbfgs_iters: usize,
    cfg: ScvtOptConfig,
    allow_topology_flips: bool,
) {
    if lbfgs_iters == 0 {
        return;
    }

    let allow_topology_flips = allow_topology_flips && !cfg.fixed_delaunay_guard;
    let mut layout = ActiveLayout::build(mesh);
    let mut x = read_positions_from_mesh(mesh, &layout);
    let interior_edges = if cfg.fixed_delaunay_guard {
        collect_active_interior_edges(mesh, &layout)
    } else {
        Vec::new()
    };
    let guard_deg = cfg.angle_guard_deg.unwrap_or((38.25, 81.75));
    let mut cos_floor_sq = compute_cos_floor_sq(mesh, &layout, &x, cfg);
    let barrier_weight = cfg
        .soft_angle_barrier
        .map(|(_, _, s)| s * field.gersho_energy_lower_bound(x.len()) / x.len().max(1) as f64)
        .unwrap_or(0.0);
    let Some((mut e, mut g, mut masses, mut h_bar, mut cur_folded, mut e_bar)) =
        evaluate_objective_and_grad(mesh, &layout, &x, field, cfg, barrier_weight)
    else {
        return;
    };
    let e0 = e - e_bar;
    let mut min_len = local_min_edge_lengths(mesh, &layout, &x);
    let lbfgs_memory = if x.len() > 20_000 {
        LBFGS_MEMORY_FINE
    } else {
        LBFGS_MEMORY_COARSE
    };
    let mut history: VecDeque<(Vec<P>, Vec<P>, f64)> = VecDeque::with_capacity(lbfgs_memory);
    let mut cand = vec![[0.0; 3]; x.len()];
    let mut iters_done = 0usize;
    let mut total_flips = 0usize;
    let mut last_disp = 0.0_f64;
    let mut last_rms = 0.0_f64;
    let mut lloyd_recoveries = 0usize;
    let mut stall_flip_recoveries = 0usize;
    let mut last_checked_folded = usize::MAX;
    let mut mesh_dirty = false;
    let mut plateau_streak = 0usize;
    let debug = std::env::var("EARTHMESH_DENSITY_SCVT_DEBUG").as_deref() == Ok("1");

    let topology_iters: usize = if allow_topology_flips { lbfgs_iters } else { 0 };

    for iter in 0..lbfgs_iters {
        let use_par_vec = x.len() >= PAR_VEC_THRESHOLD;
        let diag: Vec<f64> = if use_par_vec {
            masses
                .par_iter()
                .zip(h_bar.par_iter())
                .map(|(&m, &hb)| {
                    let denom = 2.0 * m + hb;
                    if denom > 1.0e-30 {
                        1.0 / denom
                    } else {
                        0.0
                    }
                })
                .collect()
        } else {
            masses
                .iter()
                .zip(h_bar.iter())
                .map(|(&m, &hb)| {
                    let denom = 2.0 * m + hb;
                    if denom > 1.0e-30 {
                        1.0 / denom
                    } else {
                        0.0
                    }
                })
                .collect()
        };

        // Diagonally preconditioned two-loop L-BFGS recursion.
        let mut q = g.clone();
        let mut alphas = Vec::with_capacity(history.len());
        for (s, y, rho) in history.iter().rev() {
            let alpha = rho * vdot_p(s, &q);
            if use_par_vec {
                q.par_iter_mut()
                    .zip(y.par_iter())
                    .for_each(|(qi, &yi)| *qi = sub_p(*qi, scale_p(yi, alpha)));
            } else {
                q.iter_mut()
                    .zip(y.iter())
                    .for_each(|(qi, &yi)| *qi = sub_p(*qi, scale_p(yi, alpha)));
            }
            alphas.push(alpha);
        }

        let gamma = match history.back() {
            Some((s, y, _)) => {
                let sy = vdot_p(s, y);
                let ydy: f64 = if use_par_vec {
                    y.par_chunks(4096)
                        .zip(diag.par_chunks(4096))
                        .map(|(yc, dc)| {
                            yc.iter()
                                .zip(dc.iter())
                                .map(|(&yi, &di)| di * dot_p(yi, yi))
                                .sum::<f64>()
                        })
                        .collect::<Vec<_>>()
                        .into_iter()
                        .sum()
                } else {
                    y.chunks(4096)
                        .zip(diag.chunks(4096))
                        .map(|(yc, dc)| {
                            yc.iter()
                                .zip(dc.iter())
                                .map(|(&yi, &di)| di * dot_p(yi, yi))
                                .sum::<f64>()
                        })
                        .sum()
                };
                if sy > 1.0e-30 && ydy > 1.0e-30 {
                    (sy / ydy).clamp(0.05, 5.0)
                } else {
                    1.0
                }
            }
            None => 1.0,
        };

        if use_par_vec {
            q.par_iter_mut()
                .zip(diag.par_iter())
                .for_each(|(qi, &di)| *qi = scale_p(*qi, gamma * di));
        } else {
            q.iter_mut()
                .zip(diag.iter())
                .for_each(|(qi, &di)| *qi = scale_p(*qi, gamma * di));
        }

        for ((s, y, rho), alpha) in history.iter().zip(alphas.iter().rev()) {
            let beta = rho * vdot_p(y, &q);
            if use_par_vec {
                q.par_iter_mut()
                    .zip(s.par_iter())
                    .for_each(|(qi, &si)| *qi = add_p(*qi, scale_p(si, alpha - beta)));
            } else {
                q.iter_mut()
                    .zip(s.iter())
                    .for_each(|(qi, &si)| *qi = add_p(*qi, scale_p(si, alpha - beta)));
            }
        }

        // Tangent projection + descent check.
        let mut dir: Vec<P> = if use_par_vec {
            q.par_iter()
                .zip(x.par_iter())
                .map(|(&qi, &xi)| project_tangent(scale_p(qi, -1.0), xi))
                .collect()
        } else {
            q.iter()
                .zip(x.iter())
                .map(|(&qi, &xi)| project_tangent(scale_p(qi, -1.0), xi))
                .collect()
        };
        let mut slope = vdot_p(&dir, &g);
        if !slope.is_finite() || slope >= 0.0 {
            dir = if use_par_vec {
                g.par_iter()
                    .zip(diag.par_iter().zip(x.par_iter()))
                    .map(|(&gi, (&di, &xi))| project_tangent(scale_p(gi, -di), xi))
                    .collect()
            } else {
                g.iter()
                    .zip(diag.iter().zip(x.iter()))
                    .map(|(&gi, (&di, &xi))| project_tangent(scale_p(gi, -di), xi))
                    .collect()
            };
            slope = vdot_p(&dir, &g);
            history.clear();
            if !slope.is_finite() || slope >= 0.0 {
                break;
            }
        }

        // Purely geometric per-vertex step cap preserves true quasi-Newton
        // L-BFGS curvature across all coupled vertices.
        let cap_dir = |(i, &di): (usize, &P)| {
            let cap = cfg.max_step_factor * min_len[i];
            let vn = mag_p(di);
            if vn > cap && vn > 0.0 {
                scale_p(di, cap / vn)
            } else {
                di
            }
        };
        let mut active_dir: Vec<P> = if use_par_vec {
            dir.par_iter().enumerate().map(cap_dir).collect()
        } else {
            dir.iter().enumerate().map(cap_dir).collect()
        };
        if cfg.fixed_delaunay_guard {
            damp_dir_for_delaunay_and_angles(
                mesh,
                &layout,
                &interior_edges,
                &x,
                &mut active_dir,
                &mut cand,
                guard_deg,
            );
        }
        let mut eff_slope = vdot_p(&active_dir, &g);
        if !eff_slope.is_finite() || eff_slope >= 0.0 {
            history.clear();
            let sd_cap = |(&gi, (&di, (&xi, &ml))): (&P, (&f64, (&P, &f64)))| {
                let mut v = project_tangent(scale_p(gi, -di), xi);
                let cap = cfg.max_step_factor * ml;
                let vn = mag_p(v);
                if vn > cap && vn > 0.0 {
                    v = scale_p(v, cap / vn);
                }
                v
            };
            active_dir = if use_par_vec {
                g.par_iter()
                    .zip(diag.par_iter().zip(x.par_iter().zip(min_len.par_iter())))
                    .map(sd_cap)
                    .collect()
            } else {
                g.iter()
                    .zip(diag.iter().zip(x.iter().zip(min_len.iter())))
                    .map(sd_cap)
                    .collect()
            };
            if cfg.fixed_delaunay_guard {
                damp_dir_for_delaunay_and_angles(
                    mesh,
                    &layout,
                    &interior_edges,
                    &x,
                    &mut active_dir,
                    &mut cand,
                    guard_deg,
                );
            }
            eff_slope = vdot_p(&active_dir, &g);
            if !eff_slope.is_finite() || eff_slope >= 0.0 {
                break;
            }
        }
        let mut alpha = 1.0_f64;

        let max_allowed_folds = if cfg.fixed_delaunay_guard {
            cur_folded
        } else if !allow_topology_flips || iter >= topology_iters {
            cur_folded.saturating_add(4)
        } else if x.len() <= 3_000 {
            cur_folded.saturating_add(16)
        } else {
            cur_folded.saturating_add(32)
        };

        // Armijo backtracking line search with strict orientation, max-angle, and fold guards.
        let mut accepted: Option<ObjectiveEval> = None;
        for _ in 0..MAX_LINE_SEARCH_STEPS {
            if use_par_vec {
                cand.par_iter_mut()
                    .zip(x.par_iter().zip(active_dir.par_iter()))
                    .for_each(|(c, (&xi, &di))| {
                        *c = normalize_p(add_p(xi, scale_p(di, alpha))).unwrap_or(xi);
                    });
            } else {
                cand.iter_mut()
                    .zip(x.iter().zip(active_dir.iter()))
                    .for_each(|(c, (&xi, &di))| {
                        *c = normalize_p(add_p(xi, scale_p(di, alpha))).unwrap_or(xi);
                    });
            }
            let geom_ok = all_triangles_valid_for_scvt(mesh, &layout, &cand, cos_floor_sq);
            let guard_ok = if !geom_ok || !cfg.fixed_delaunay_guard {
                geom_ok
            } else {
                let min_cos_floor = guard_deg.1.to_radians().cos();
                let max_cos_ceil = guard_deg.0.to_radians().cos();
                let tris_ok = layout.active_tris.iter().all(|&t| {
                    let [a, b, c] = mesh.triangles()[t];
                    let pa = cand[layout.slot_to_idx[a]];
                    let pb = cand[layout.slot_to_idx[b]];
                    let pc = cand[layout.slot_to_idx[c]];
                    let xa = x[layout.slot_to_idx[a]];
                    let xb = x[layout.slot_to_idx[b]];
                    let xc = x[layout.slot_to_idx[c]];
                    let (orig_min, orig_max) = tri_min_max_cos(xa, xb, xc);
                    let (c_min, c_max) = tri_min_max_cos(pa, pb, pc);
                    c_min >= min_cos_floor.min(orig_min - 1.0e-6)
                        && c_max <= max_cos_ceil.max(orig_max + 1.0e-6)
                });
                let cp_s = |p: P| {
                    CartesianPoint::new(
                        p[0] * sphere_radius,
                        p[1] * sphere_radius,
                        p[2] * sphere_radius,
                    )
                };
                tris_ok
                    && interior_edges.iter().all(|&[a, b, c, d]| {
                        !matches!(
                            in_circle_on_sphere(
                                cp_s(cand[a]),
                                cp_s(cand[b]),
                                cp_s(cand[c]),
                                cp_s(cand[d])
                            ),
                            Ok(Sign::Positive)
                        ) || matches!(
                            in_circle_on_sphere(cp_s(x[a]), cp_s(x[b]), cp_s(x[c]), cp_s(x[d])),
                            Ok(Sign::Positive)
                        )
                    })
            };
            if guard_ok {
                if let Some((e_new, g_new, m_new, hb_new, folded_new, ebar_new)) =
                    evaluate_objective_and_grad(mesh, &layout, &cand, field, cfg, barrier_weight)
                {
                    if folded_new <= max_allowed_folds
                        && e_new.is_finite()
                        && e_new > 0.0
                        && e_new <= e + ARMIJO_C1 * alpha * eff_slope
                    {
                        accepted = Some((e_new, g_new, m_new, hb_new, folded_new, ebar_new));
                        break;
                    }
                }
            }
            alpha *= 0.5;
        }

        let Some((e_new, g_new, m_new, hb_new, folded_new, ebar_new)) = accepted else {
            if !history.is_empty() {
                history.clear();
                continue;
            }
            if allow_topology_flips && iter < topology_iters && stall_flip_recoveries < 8 {
                if mesh_dirty {
                    write_positions_to_mesh(mesh, &layout, &x, sphere_radius);
                    mesh_dirty = false;
                }
                let stall_flips = legalize_with_cfg(mesh, field, 8, cfg);
                if stall_flips > 0 {
                    stall_flip_recoveries += 1;
                    total_flips += stall_flips;
                    last_checked_folded = usize::MAX;
                    layout = ActiveLayout::build(mesh);
                    x = read_positions_from_mesh(mesh, &layout);
                    cos_floor_sq = compute_cos_floor_sq(mesh, &layout, &x, cfg);
                    min_len = local_min_edge_lengths(mesh, &layout, &x);
                    history.clear();
                    if let Some((e_r, g_r, m_r, hb_r, f_r, ebar_r)) =
                        evaluate_objective_and_grad(mesh, &layout, &x, field, cfg, barrier_weight)
                    {
                        e = e_r;
                        g = g_r;
                        masses = m_r;
                        h_bar = hb_r;
                        cur_folded = f_r;
                        e_bar = ebar_r;
                        continue;
                    }
                    break;
                }
            }
            if allow_topology_flips && iter < topology_iters && lloyd_recoveries < 3 {
                if mesh_dirty {
                    write_positions_to_mesh(mesh, &layout, &x, sphere_radius);
                    mesh_dirty = false;
                }
                lloyd_recoveries += 1;
                total_flips += damped_lloyd_sweeps_ex(mesh, field, sphere_radius, 2, 0.70, cfg);
                last_checked_folded = usize::MAX;
                layout = ActiveLayout::build(mesh);
                x = read_positions_from_mesh(mesh, &layout);
                cos_floor_sq = compute_cos_floor_sq(mesh, &layout, &x, cfg);
                min_len = local_min_edge_lengths(mesh, &layout, &x);
                if let Some((e_r, g_r, m_r, hb_r, f_r, ebar_r)) =
                    evaluate_objective_and_grad(mesh, &layout, &x, field, cfg, barrier_weight)
                {
                    e = e_r;
                    g = g_r;
                    masses = m_r;
                    h_bar = hb_r;
                    cur_folded = f_r;
                    e_bar = ebar_r;
                    continue;
                }
            }
            break;
        };

        // Compute max and deterministic RMS relative displacement before updating state.
        let rel_disps: Vec<f64> = if use_par_vec {
            cand.par_iter()
                .zip(x.par_iter().zip(min_len.par_iter()))
                .map(|(&cn, (&xo, &ml))| {
                    if ml > 0.0 {
                        mag_p(sub_p(cn, xo)) / ml
                    } else {
                        0.0
                    }
                })
                .collect()
        } else {
            cand.iter()
                .zip(x.iter().zip(min_len.iter()))
                .map(|(&cn, (&xo, &ml))| {
                    if ml > 0.0 {
                        mag_p(sub_p(cn, xo)) / ml
                    } else {
                        0.0
                    }
                })
                .collect()
        };
        let max_rel_disp = rel_disps.iter().copied().fold(0.0_f64, f64::max);
        let sum_sq: f64 = rel_disps
            .chunks(4096)
            .map(|ch| ch.iter().map(|&d| d * d).sum::<f64>())
            .sum();
        let rms_rel_disp = if rel_disps.is_empty() {
            0.0
        } else {
            (sum_sq / rel_disps.len() as f64).sqrt()
        };
        let eff_alpha = alpha.max(1.0e-12);
        let full_max_disp = max_rel_disp / eff_alpha;
        let full_rms_disp = rms_rel_disp / eff_alpha;
        last_disp = full_max_disp;
        last_rms = full_rms_disp;
        iters_done += 1;

        let e_prev = e;
        let s: Vec<P> = if use_par_vec {
            cand.par_iter()
                .zip(x.par_iter())
                .map(|(&cn, &xo)| project_tangent(sub_p(cn, xo), cn))
                .collect()
        } else {
            cand.iter()
                .zip(x.iter())
                .map(|(&cn, &xo)| project_tangent(sub_p(cn, xo), cn))
                .collect()
        };
        let y: Vec<P> = if use_par_vec {
            g_new
                .par_iter()
                .zip(g.par_iter().zip(cand.par_iter()))
                .map(|(&gn, (&go, &cn))| project_tangent(sub_p(gn, go), cn))
                .collect()
        } else {
            g_new
                .iter()
                .zip(g.iter().zip(cand.iter()))
                .map(|(&gn, (&go, &cn))| project_tangent(sub_p(gn, go), cn))
                .collect()
        };

        x.copy_from_slice(&cand);
        e = e_new;
        g = g_new;
        masses = m_new;
        h_bar = hb_new;
        cur_folded = folded_new;
        e_bar = ebar_new;
        mesh_dirty = true;

        let should_legalize = allow_topology_flips
            && iter < topology_iters
            && ((cur_folded > 0
                && (cfg.nucleate_angle_sum_deg <= 180.0 || cur_folded != last_checked_folded))
                || iter + 1 == topology_iters);
        let flips = if should_legalize {
            if mesh_dirty {
                write_positions_to_mesh(mesh, &layout, &x, sphere_radius);
                mesh_dirty = false;
            }
            legalize_with_cfg(mesh, field, 8, cfg)
        } else {
            0
        };
        total_flips += flips;
        if flips > 0 {
            last_checked_folded = usize::MAX;
            layout = ActiveLayout::build(mesh);
            x = read_positions_from_mesh(mesh, &layout);
            cos_floor_sq = compute_cos_floor_sq(mesh, &layout, &x, cfg);
            min_len = local_min_edge_lengths(mesh, &layout, &x);
            history.clear();
            plateau_streak = 0;
            if let Some((e_r, g_r, m_r, hb_r, f_r, ebar_r)) =
                evaluate_objective_and_grad(mesh, &layout, &x, field, cfg, barrier_weight)
            {
                e = e_r;
                g = g_r;
                masses = m_r;
                h_bar = hb_r;
                cur_folded = f_r;
                e_bar = ebar_r;
            } else {
                break;
            }
        } else {
            if should_legalize {
                last_checked_folded = cur_folded;
            }
            let sy = vdot_p(&s, &y);
            if sy > 1.0e-30 {
                if history.len() == lbfgs_memory {
                    history.pop_front();
                }
                history.push_back((s, y, 1.0 / sy));
            }
            if iter % 8 == 7 || max_rel_disp > 0.01 {
                min_len = local_min_edge_lengths(mesh, &layout, &x);
            }
        }

        if cfg.fixed_delaunay_guard
            && iter >= 120
            && alpha >= 0.25
            && e_bar < 1.0e-8
            && full_rms_disp < 1.2e-4
            && (e_prev - e_new).abs() <= 1.0e-8 * e_prev.max(1.0e-30)
        {
            plateau_streak += 1;
        } else {
            plateau_streak = 0;
        }

        let converged = flips == 0
            && (iter >= topology_iters || cur_folded == 0 || cur_folded == last_checked_folded)
            && alpha >= 0.25
            && (full_max_disp < 1.0e-5
                || (full_rms_disp < 1.5e-6 && full_max_disp < 3.0e-5)
                || plateau_streak >= 6);
        if converged {
            break;
        }
    }
    if mesh_dirty {
        write_positions_to_mesh(mesh, &layout, &x, sphere_radius);
    }

    if debug {
        if (cfg.beta - 1.0).abs() <= 1.0e-12 {
            let e_scvt = e - e_bar;
            let e_gersho = field.gersho_energy_lower_bound(mesh.vertex_count());
            let ratio = if e_gersho > 1.0e-30 {
                e_scvt / e_gersho
            } else {
                0.0
            };
            let tag = if allow_topology_flips {
                "lbfgs"
            } else {
                "lbfgs_fix"
            };
            if cfg.soft_angle_barrier.is_some() {
                eprintln!(
                    "[density_scvt] {tag}: iters={iters_done} e={e0:.6e}->{e_scvt:.6e} (e/G={ratio:.4}) e_bar={e_bar:.2e} flips={total_flips} max_disp={last_disp:.2e} rms_disp={last_rms:.2e}"
                );
            } else {
                eprintln!(
                    "[density_scvt] {tag}: iters={iters_done} e={e0:.6e}->{e_scvt:.6e} (e/G={ratio:.4}) flips={total_flips} max_disp={last_disp:.2e} rms_disp={last_rms:.2e}"
                );
            }
        } else {
            eprintln!(
                "[density_scvt] lbfgs: iters={iters_done} beta={:.2} e={e0:.6e}->{e:.6e} flips={total_flips} max_disp={last_disp:.2e} rms_disp={last_rms:.2e}",
                cfg.beta
            );
        }
    }
}

/// Homotopy- and quadrature-aware warm-start Lloyd + preconditioned L-BFGS SCVT.
pub(crate) fn optimize_scvt_lbfgs_ex(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    sphere_radius: f64,
    lloyd_warmup: usize,
    lbfgs_iters: usize,
    cfg: ScvtOptConfig,
) {
    if cfg.fixed_delaunay_guard {
        if lbfgs_iters > 0 {
            run_lbfgs_loop(mesh, field, sphere_radius, lbfgs_iters, cfg, false);
        }
        return;
    }
    if lloyd_warmup >= 20 {
        let _ = adaptive_lloyd_warmup_ex(mesh, field, sphere_radius, lloyd_warmup, 0.90, cfg);
    } else if lloyd_warmup > 0 {
        damped_lloyd_sweeps_ex(mesh, field, sphere_radius, lloyd_warmup, 0.85, cfg);
    }
    if lbfgs_iters == 0 {
        return;
    }

    let v_cnt = mesh.vertex_count();
    if v_cnt <= 1_000 || (v_cnt <= 3_000 && cfg.soft_angle_barrier.is_none()) {
        run_lbfgs_loop(mesh, field, sphere_radius, lbfgs_iters, cfg, true);
        let _ = legalize_with_cfg(mesh, field, 16, cfg);
        return;
    }
    let topo_iters: usize = if v_cnt > 20_000 {
        (lbfgs_iters / 5).min(45)
    } else if v_cnt > 3_000 {
        (lbfgs_iters / 3).min(85)
    } else {
        (lbfgs_iters * 2) / 3
    };
    let tail_iters = lbfgs_iters.saturating_sub(topo_iters);

    if topo_iters > 0 {
        let stage_a_cfg = ScvtOptConfig {
            soft_angle_barrier: None,
            ..cfg
        };
        run_lbfgs_loop(mesh, field, sphere_radius, topo_iters, stage_a_cfg, true);
        let _ = legalize_with_cfg(mesh, field, 16, stage_a_cfg);
    }
    if tail_iters > 0 {
        let tail_cfg = ScvtOptConfig {
            fixed_delaunay_guard: true,
            angle_guard_deg: cfg.angle_guard_deg.or(Some((22.0, 130.0))),
            soft_angle_barrier: cfg.soft_angle_barrier,
            ..cfg
        };
        run_lbfgs_loop(mesh, field, sphere_radius, tail_iters, tail_cfg, false);
    }
}

/// Fast local check: are all edges incident to triangles in `fan` Delaunay?
pub(crate) fn fan_edges_legal(mesh: &MeshState, fan: &[usize]) -> bool {
    let tris = mesh.triangles();
    let nbrs = mesh.neighbours();
    let verts = mesh.vertices();
    for &t in fan {
        if !mesh.is_triangle_live(t) {
            continue;
        }
        let here = tris[t];
        for &other in &nbrs[t] {
            if !mesh.is_triangle_live(other) {
                continue;
            }
            let there = tris[other];
            if let Some(opp) = there.iter().copied().find(|v| !here.contains(v)) {
                if matches!(
                    in_circle_on_sphere(verts[here[0]], verts[here[1]], verts[here[2]], verts[opp]),
                    Ok(Sign::Positive)
                ) {
                    return false;
                }
            }
        }
    }
    true
}
