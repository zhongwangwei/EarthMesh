//! Multigrid coarse-to-fine global-bisection SCVT initialization on `S^2`.
//!
//! Solves homotopy SCVT (`beta` ramping to `1.0`) with fine 4-subtriangle
//! quadrature and degree cleanup on a very coarse `MotherGrid(n0)` (`n0 <= 18`),
//! where defects organize cleanly into a minimal count (~10–40 heptagons even
//! for multi-region or curved coastline demands). Each global `1->4` bisection
//! then adds only degree-6 vertices, preserving that low heptagon count all the
//! way to full resolution.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use earthmesh_mesh::{orientation_on_sphere, CartesianPoint, MeshState, Sign, MESH_STATE_FIRST_ID};
use rayon::prelude::*;

use crate::certificate::AngleContractId;
use crate::construction::certified_icosahedron_vertices;
use crate::mother_grid::MotherGrid;

#[cfg(test)]
use super::cross_p;
use super::hybrid_polish::{close_angle_window, internal_angle_guard};
use super::scvt_lbfgs::{optimize_scvt_lbfgs_ex, scvt_energy_value, ScvtOptConfig};
use super::size_field::SmoothSizeField;
use super::topology_cleanup::cleanup_degrees;
use super::{
    add_p, angle_stats, arc_unit, degree_hist_str, dot_p, dual_areas, has_degree_outside_5_to_7,
    legalize_all_illegal_edges, mag_p, normalize_p, scale_p, sub_p, triangle_circumcenter_unit,
    unit_xyz, vertex_degrees, P,
};

#[cfg(test)]
const MOSER_LMAX: usize = 12;
const MOSER_NLON: usize = 180;
const MOSER_NLAT: usize = 90;

/// Exact spherical conformal Möbius transformation focusing resolution toward
/// the density dipole direction `u_hat` whenever `||d|| >= 0.25`.
///
/// Preserves the exact icosahedral topology (`deg7 = 0`, acute triangles) with
/// zero shear before SCVT relaxation. Returns `Some(c)` when applied.
#[cfg(test)]
pub(crate) fn conformal_mobius_init(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    sphere_radius: f64,
) -> Option<f64> {
    conformal_mobius_init_with_cap(mesh, field, sphere_radius, field.contrast_ratio() > 40.0)
}

fn conformal_mobius_init_with_cap(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    sphere_radius: f64,
    deep_contrast: bool,
) -> Option<f64> {
    let nlon = MOSER_NLON;
    let nlat = MOSER_NLAT;
    let dlon = 2.0 * PI / nlon as f64;
    let dlat = PI / nlat as f64;

    let mut sum_mu = 0.0_f64;
    let mut sum_vec = [0.0_f64; 3];
    let mut h_min = f64::INFINITY;
    let mut h_max = 0.0_f64;
    for j in 0..nlat {
        let lat_s = -0.5 * PI + j as f64 * dlat;
        let lat_n = lat_s + dlat;
        let lat = lat_s + 0.5 * dlat;
        let cl = lat.cos();
        let sl = lat.sin();
        let da = dlon * (lat_n.sin() - lat_s.sin());
        for i in 0..nlon {
            let lon = -PI + (i as f64 + 0.5) * dlon;
            let p = [cl * lon.cos(), cl * lon.sin(), sl];
            let h = field.h_at(p).max(1.0e-12);
            h_min = h_min.min(h);
            h_max = h_max.max(h);
            let w = da / (h * h);
            sum_mu += w;
            sum_vec[0] += p[0] * w;
            sum_vec[1] += p[1] * w;
            sum_vec[2] += p[2] * w;
        }
    }
    if !sum_mu.is_finite() || sum_mu <= 0.0 || !h_min.is_finite() || h_min <= 0.0 || h_max <= 0.0 {
        return None;
    }
    let d = scale_p(sum_vec, 1.0 / sum_mu);
    let d_norm = mag_p(d);
    if !d_norm.is_finite() || d_norm < 0.25 {
        return None;
    }
    let u_hat = scale_p(d, 1.0 / d_norm);
    let exact_contrast = field.contrast_ratio();
    let c = if !deep_contrast && exact_contrast <= 40.0 {
        (0.95 * (h_max / h_min).sqrt()).clamp(1.25, 2.35)
    } else {
        // Möbius pole-to-antipode linear contrast is c^2; match deep L6-L8 fields directly.
        (0.95 * exact_contrast.sqrt()).clamp(2.35, 16.0)
    };
    let a = (c - 1.0) / (c + 1.0);
    let a2 = a * a;

    let slots: Vec<usize> = mesh.active_vertex_slots().collect();
    let mut slot_to_idx = vec![usize::MAX; mesh.vertices().len()];
    let mut pts = Vec::with_capacity(slots.len());
    for (idx, &v) in slots.iter().enumerate() {
        slot_to_idx[v] = idx;
        let p = unit_xyz(mesh.vertices()[v])?;
        let p_par = dot_p(p, u_hat);
        let p_perp = sub_p(p, scale_p(u_hat, p_par));
        let den = (1.0 + a2) + 2.0 * a * p_par;
        let num = add_p(
            scale_p(p_perp, 1.0 - a2),
            scale_p(u_hat, 2.0 * a + (1.0 + a2) * p_par),
        );
        pts.push(normalize_p(scale_p(num, 1.0 / den))?);
    }

    let cp = |p: P| CartesianPoint::new(p[0], p[1], p[2]);
    let all_pos = mesh.active_triangle_slots().all(|t| {
        let [v0, v1, v2] = mesh.triangles()[t];
        matches!(
            orientation_on_sphere(
                cp(pts[slot_to_idx[v0]]),
                cp(pts[slot_to_idx[v1]]),
                cp(pts[slot_to_idx[v2]])
            ),
            Ok(Sign::Positive)
        )
    });
    if !all_pos {
        return None;
    }

    for (idx, &v) in slots.iter().enumerate() {
        let p = pts[idx];
        mesh.move_vertex(
            v,
            CartesianPoint::new(
                p[0] * sphere_radius,
                p[1] * sphere_radius,
                p[2] * sphere_radius,
            ),
        );
    }
    let _ = legalize_all_illegal_edges(mesh, 8);
    Some(c)
}

/// Compute orthonormal associated Legendre functions `P_bar[l][m](z)` stored
/// flat at `l * (l_max + 1) + m` for `0 <= m <= l <= l_max`.
#[cfg(test)]
fn eval_bar_plm(z: f64, l_max: usize) -> Vec<f64> {
    let stride = l_max + 1;
    let mut p = vec![0.0_f64; stride * stride];
    let z = z.clamp(-1.0, 1.0);
    let sin_t = (1.0 - z * z).max(0.0).sqrt();
    p[0] = 1.0 / (4.0 * PI).sqrt();
    for m in 1..=l_max {
        let f = (((2 * m + 1) as f64) / ((2 * m) as f64)).sqrt();
        p[m * stride + m] = f * sin_t * p[(m - 1) * stride + (m - 1)];
    }
    for m in 0..l_max {
        p[(m + 1) * stride + m] = ((2 * m + 3) as f64).sqrt() * z * p[m * stride + m];
    }
    for m in 0..=l_max {
        for l in (m + 2)..=l_max {
            let lm = (l - m) as f64;
            let lp = (l + m) as f64;
            let a = (((2 * l + 1) * (2 * l - 1)) as f64 / (lm * lp)).sqrt();
            let b = (((2 * l + 1) * (l - m - 1) * (l + m - 1)) as f64
                / (((2 * l - 3) as f64) * lm * lp))
                .sqrt();
            p[l * stride + m] = a * z * p[(l - 1) * stride + m] - b * p[(l - 2) * stride + m];
        }
    }
    p
}

/// Evaluate the tapered, positivity-scaled Moser density `tilde_mu(p)` and
/// potential `gamma * phi_L(p)` solving `Delta_{S^2} phi = tilde_mu - 1`.
#[cfg(test)]
fn eval_moser_phi_and_mu(p: P, coeffs: &[(usize, usize, f64, f64)], l_max: usize) -> (f64, f64) {
    let stride = l_max + 1;
    let z = p[2].clamp(-1.0 + 1.0e-12, 1.0 - 1.0e-12);
    let lon = p[1].atan2(p[0]);
    let plm = eval_bar_plm(z, l_max);
    let sqrt2 = std::f64::consts::SQRT_2;
    let mut phi = 0.0_f64;
    let mut mu = 1.0_f64;
    for &(l, m, cc, cs) in coeffs {
        let val = if m == 0 {
            plm[l * stride] * cc
        } else {
            let ml = m as f64 * lon;
            sqrt2 * plm[l * stride + m] * (cc * ml.cos() + cs * ml.sin())
        };
        mu += val;
        phi -= val / ((l * (l + 1)) as f64);
    }
    (phi, mu.max(0.05))
}

/// Moser spherical-harmonic diffeomorphism equidistributing `mesh` vertices
/// to approximate the target density `mu(x) ~ 1 / h*(x)^2`.
///
/// Uses a Gaussian-tapered degree-12 real spherical-harmonic expansion and
/// 12 RK2 steps of `dx/dt = -grad phi / ((1 - t) + t * tilde_mu)` with
/// pole-free central tangent finite differences. Returns `true` iff all
/// triangles remain positively oriented and the mesh is updated.
#[cfg(test)]
pub(crate) fn moser_equidistribute_mesh(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    sphere_radius: f64,
) -> bool {
    let l_max = MOSER_LMAX;
    let stride = l_max + 1;
    let nlon = MOSER_NLON;
    let nlat = MOSER_NLAT;
    let dlon = 2.0 * PI / nlon as f64;
    let dlat = PI / nlat as f64;
    let sqrt2 = std::f64::consts::SQRT_2;

    let mut mu_grid = vec![0.0_f64; nlon * nlat];
    let mut da_row = vec![0.0_f64; nlat];
    let mut plm_row = Vec::with_capacity(nlat);
    let mut cos_m = vec![0.0_f64; nlon * (l_max + 1)];
    let mut sin_m = vec![0.0_f64; nlon * (l_max + 1)];

    for i in 0..nlon {
        let lon = -PI + (i as f64 + 0.5) * dlon;
        for m in 0..=l_max {
            let ml = m as f64 * lon;
            cos_m[i * stride + m] = ml.cos();
            sin_m[i * stride + m] = ml.sin();
        }
    }

    let mut mu_int = 0.0_f64;
    for j in 0..nlat {
        let lat_s = -0.5 * PI + j as f64 * dlat;
        let lat_n = lat_s + dlat;
        let lat = lat_s + 0.5 * dlat;
        let cl = lat.cos();
        let sl = lat.sin();
        let da = dlon * (lat_n.sin() - lat_s.sin());
        da_row[j] = da;
        plm_row.push(eval_bar_plm(sl, l_max));
        for i in 0..nlon {
            let lon = -PI + (i as f64 + 0.5) * dlon;
            let p = [cl * lon.cos(), cl * lon.sin(), sl];
            let h = field.h_at(p).max(1.0e-12);
            let mval = 1.0 / (h * h);
            mu_grid[j * nlon + i] = mval;
            mu_int += mval * da;
        }
    }
    if !mu_int.is_finite() || mu_int <= 0.0 {
        return false;
    }
    let norm_scale = (4.0 * PI) / mu_int;
    for v in &mut mu_grid {
        *v *= norm_scale;
    }

    // Project (mu - 1) onto degree-1..=12 real orthonormal SH with Gaussian taper.
    let mut coeffs: Vec<(usize, usize, f64, f64)> =
        Vec::with_capacity((l_max + 1) * (l_max + 2) / 2);
    for l in 1..=l_max {
        let taper = (-((l as f64) / (l_max as f64)).powi(2)).exp();
        for m in 0..=l {
            let mut cc = 0.0_f64;
            let mut cs = 0.0_f64;
            for j in 0..nlat {
                let da = da_row[j];
                let p_lm = plm_row[j][l * stride + m];
                let row_w = da * p_lm;
                let base = j * nlon;
                if m == 0 {
                    let mut sum_i = 0.0_f64;
                    for i in 0..nlon {
                        sum_i += mu_grid[base + i] - 1.0;
                    }
                    cc += row_w * sum_i;
                } else {
                    let mut sum_c = 0.0_f64;
                    let mut sum_s = 0.0_f64;
                    for i in 0..nlon {
                        let dm = mu_grid[base + i] - 1.0;
                        let ci = i * stride + m;
                        sum_c += dm * cos_m[ci];
                        sum_s += dm * sin_m[ci];
                    }
                    cc += sqrt2 * row_w * sum_c;
                    cs += sqrt2 * row_w * sum_s;
                }
            }
            coeffs.push((l, m, taper * cc, taper * cs));
        }
    }

    // Reconstruct mu_L on the grid to enforce strict positivity tilde_mu >= 0.15.
    let mut mu_min = f64::INFINITY;
    for plm in &plm_row {
        for i in 0..nlon {
            let mut val = 1.0_f64;
            for &(l, m, cc, cs) in &coeffs {
                let p_lm = plm[l * stride + m];
                if m == 0 {
                    val += p_lm * cc;
                } else {
                    let ci = i * stride + m;
                    val += sqrt2 * p_lm * (cc * cos_m[ci] + cs * sin_m[ci]);
                }
            }
            mu_min = mu_min.min(val);
        }
    }
    let gamma = if mu_min >= 0.15 {
        1.0
    } else {
        (1.0 - 0.15) / (1.0 - mu_min).max(1.0e-12)
    };
    if gamma < 1.0 {
        for c in &mut coeffs {
            c.2 *= gamma;
            c.3 *= gamma;
        }
    }

    // Integrate Moser ODE on active vertices using 12 RK2 steps.
    let slots: Vec<usize> = mesh.active_vertex_slots().collect();
    let mut slot_to_idx = vec![usize::MAX; mesh.vertices().len()];
    let mut pts = Vec::with_capacity(slots.len());
    for (idx, &v) in slots.iter().enumerate() {
        slot_to_idx[v] = idx;
        let Some(u) = unit_xyz(mesh.vertices()[v]) else {
            return false;
        };
        pts.push(u);
    }

    let vel_at = |p: P, t: f64| -> P {
        let (_, mu0) = eval_moser_phi_and_mu(p, &coeffs, l_max);
        let ref_v = if p[2].abs() < 0.9 {
            [0.0, 0.0, 1.0]
        } else {
            [1.0, 0.0, 0.0]
        };
        let Some(e1) = normalize_p(cross_p(p, ref_v)) else {
            return [0.0; 3];
        };
        let e2 = cross_p(p, e1);
        let eps = 1.0e-5_f64;
        let p1p = normalize_p(add_p(p, scale_p(e1, eps))).unwrap_or(p);
        let p1m = normalize_p(add_p(p, scale_p(e1, -eps))).unwrap_or(p);
        let p2p = normalize_p(add_p(p, scale_p(e2, eps))).unwrap_or(p);
        let p2m = normalize_p(add_p(p, scale_p(e2, -eps))).unwrap_or(p);
        let g1 = (eval_moser_phi_and_mu(p1p, &coeffs, l_max).0
            - eval_moser_phi_and_mu(p1m, &coeffs, l_max).0)
            / (2.0 * eps);
        let g2 = (eval_moser_phi_and_mu(p2p, &coeffs, l_max).0
            - eval_moser_phi_and_mu(p2m, &coeffs, l_max).0)
            / (2.0 * eps);
        let rho_t = ((1.0 - t) + t * mu0).max(0.05);
        let vx = -(g1 * e1[0] + g2 * e2[0]) / rho_t;
        let vy = -(g1 * e1[1] + g2 * e2[1]) / rho_t;
        let vz = -(g1 * e1[2] + g2 * e2[2]) / rho_t;
        if vx.is_finite() && vy.is_finite() && vz.is_finite() {
            [vx, vy, vz]
        } else {
            [0.0; 3]
        }
    };

    const N_STEPS: usize = 12;
    let dt = 1.0 / N_STEPS as f64;
    for s in 0..N_STEPS {
        let t = s as f64 * dt;
        let tm = t + 0.5 * dt;
        for p in &mut pts {
            let v1 = vel_at(*p, t);
            let mid = normalize_p(add_p(*p, scale_p(v1, 0.5 * dt))).unwrap_or(*p);
            let v2 = vel_at(mid, tm);
            if let Some(next_p) = normalize_p(add_p(*p, scale_p(v2, dt))) {
                if mag_p(next_p) > 0.5 {
                    *p = next_p;
                }
            }
        }
    }

    // Require every triangle to remain positively oriented before committing.
    let cp = |p: P| CartesianPoint::new(p[0], p[1], p[2]);
    let all_pos = mesh.active_triangle_slots().all(|t| {
        let [a, b, c] = mesh.triangles()[t];
        matches!(
            orientation_on_sphere(
                cp(pts[slot_to_idx[a]]),
                cp(pts[slot_to_idx[b]]),
                cp(pts[slot_to_idx[c]])
            ),
            Ok(Sign::Positive)
        )
    });
    if !all_pos {
        return false;
    }

    for (idx, &v) in slots.iter().enumerate() {
        let p = pts[idx];
        mesh.move_vertex(
            v,
            CartesianPoint::new(
                p[0] * sphere_radius,
                p[1] * sphere_radius,
                p[2] * sphere_radius,
            ),
        );
    }
    let _ = legalize_all_illegal_edges(mesh, 24);
    true
}

#[inline]
fn edge_key(a: usize, b: usize) -> (usize, usize) {
    (a.min(b), a.max(b))
}

#[inline]
fn cells_of(nxp: usize) -> usize {
    10usize
        .saturating_mul(nxp)
        .saturating_mul(nxp)
        .saturating_add(2)
}

/// Deterministically compact active slots and apply uniform global `1->4`
/// spherical midpoint bisection. Every newly added edge midpoint has degree 6,
/// preserving the existing degree-5 / degree-7 defect counts.
pub(crate) fn bisect_mesh_global_1to4(
    mesh: &MeshState,
    ico_pentagons: &mut [usize; 12],
    sphere_radius: f64,
) -> Result<MeshState, String> {
    let old_verts = mesh.vertices();
    let old_tris = mesh.triangles();

    let mut v_map = vec![usize::MAX; old_verts.len()];
    let mut verts = Vec::with_capacity(mesh.vertex_count() * 4 + MESH_STATE_FIRST_ID);
    for _ in 0..MESH_STATE_FIRST_ID {
        verts.push(CartesianPoint::new(0.0, 0.0, 0.0));
    }
    for old_v in mesh.active_vertex_slots() {
        let new_v = verts.len();
        v_map[old_v] = new_v;
        verts.push(old_verts[old_v]);
    }
    for p in ico_pentagons.iter_mut() {
        if *p < old_verts.len() && mesh.is_vertex_live(*p) && v_map[*p] != usize::MAX {
            *p = v_map[*p];
        } else {
            *p = 0;
        }
    }

    let parent_tris: Vec<[usize; 3]> = mesh
        .active_triangle_slots()
        .map(|t| old_tris[t].map(|v| v_map[v]))
        .collect();

    let mut mid_of: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut get_mid =
        |u: usize, v: usize, verts: &mut Vec<CartesianPoint>| -> Result<usize, String> {
            let key = edge_key(u, v);
            if let Some(&idx) = mid_of.get(&key) {
                return Ok(idx);
            }
            let (Some(pu), Some(pv)) = (unit_xyz(verts[u]), unit_xyz(verts[v])) else {
                return Err(format!(
                    "density_scvt multigrid invalid endpoint while bisecting edge ({u}, {v})"
                ));
            };
            let Some(pm) = normalize_p(add_p(pu, pv)) else {
                return Err(format!(
                    "density_scvt multigrid degenerate midpoint on edge ({u}, {v})"
                ));
            };
            let idx = verts.len();
            verts.push(CartesianPoint::new(
                pm[0] * sphere_radius,
                pm[1] * sphere_radius,
                pm[2] * sphere_radius,
            ));
            mid_of.insert(key, idx);
            Ok(idx)
        };

    let mut tris = Vec::with_capacity(parent_tris.len() * 4 + MESH_STATE_FIRST_ID);
    for _ in 0..MESH_STATE_FIRST_ID {
        tris.push([0, 0, 0]);
    }
    for &[a, b, c] in &parent_tris {
        let mab = get_mid(a, b, &mut verts)?;
        let mbc = get_mid(b, c, &mut verts)?;
        let mca = get_mid(c, a, &mut verts)?;
        tris.push([a, mab, mca]);
        tris.push([mab, b, mbc]);
        tris.push([mca, mbc, c]);
        tris.push([mab, mbc, mca]);
    }

    let mut next = MeshState::from_parts(verts, tris)
        .map_err(|errs| format!("density_scvt multigrid bisection MeshState invalid: {errs:?}"))?;
    let _ = legalize_all_illegal_edges(&mut next, 16);
    Ok(next)
}

#[allow(clippy::too_many_arguments)]
fn solve_lvl0_candidate(
    base_mesh: &MeshState,
    field: &SmoothSizeField,
    base_pents: &[usize; 12],
    sphere_radius: f64,
    betas: &[f64],
    use_mobius: bool,
    deep_contrast: bool,
    step_iters: usize,
    max_cells: usize,
) -> Option<(MeshState, [usize; 12], f64, usize)> {
    let mut m = base_mesh.clone();
    let pents = *base_pents;
    if use_mobius
        && conformal_mobius_init_with_cap(&mut m, field, sphere_radius, deep_contrast).is_none()
    {
        return None;
    }
    let qd_step: u8 = if base_mesh.vertex_count() > 400 { 1 } else { 2 };
    for &beta in betas {
        let is_final = (beta - 1.0).abs() <= 1.0e-12;
        let cfg_lvl0 = ScvtOptConfig {
            beta,
            quad_depth: if is_final { 2 } else { qd_step },
            max_step_factor: 0.30,
            degree_bounded: false,
            nucleate_angle_sum_deg: 0.0,
            ..ScvtOptConfig::default()
        };
        if !is_final {
            optimize_scvt_lbfgs_ex(&mut m, field, sphere_radius, 20, step_iters, cfg_lvl0);
        } else {
            optimize_scvt_lbfgs_ex(&mut m, field, sphere_radius, 25, 400, cfg_lvl0);
            cleanup_degrees(&mut m, field, &pents, sphere_radius, 12, max_cells);
            let cfg_polish = ScvtOptConfig {
                beta: 1.0,
                quad_depth: 2,
                max_step_factor: 0.28,
                degree_bounded: true,
                nucleate_angle_sum_deg: 0.0,
                ..ScvtOptConfig::default()
            };
            optimize_scvt_lbfgs_ex(&mut m, field, sphere_radius, 6, 200, cfg_polish);
        }
    }
    let e = scvt_energy_value(&m, field, 1.0, 2)?;
    let degs = vertex_degrees(&m);
    let deg7 = m.active_vertex_slots().filter(|&v| degs[v] == 7).count();
    Some((m, pents, e, deg7))
}

/// Rotation-invariant quality diagnostics for coarse multigrid tournament selection.
#[derive(Clone, Copy, Debug)]
pub(crate) struct CoarseMeshQuality {
    pub(crate) deg_ok: bool,
    pub(crate) e_ratio: f64,
    pub(crate) deg7: usize,
    pub(crate) flat_coarse_deg7: usize,
    pub(crate) flat_fine_deg7: usize,
    pub(crate) cv_rms: f64,
    pub(crate) cv_w_frac: f64,
    pub(crate) unpaired_deg7: usize,
    pub(crate) lap_linf: f64,
    pub(crate) lap_l2: f64,
    pub(crate) ang_lo: f64,
    pub(crate) ang_hi: f64,
    pub(crate) score: f64,
}

/// Evaluate a candidate mesh at coarse/intermediate resolution (`V <= ~6,000`)
/// using 100% coordinate-free, `SO(3)`-rotation-invariant metrics:
/// normalized SCVT energy, defect counts in flat zones, dual-edge CV fraction,
/// and exact 5-mode degree-2 spherical-harmonic Voronoi Laplacian errors.
pub(crate) fn evaluate_coarse_mesh_quality(
    mesh: &MeshState,
    field: &SmoothSizeField,
) -> Option<CoarseMeshQuality> {
    let n_active = mesh.vertex_count();
    let deg_ok = !has_degree_outside_5_to_7(mesh);
    let e_val = scvt_energy_value(mesh, field, 1.0, 1)?;
    let e_gersho = field.gersho_energy_lower_bound(n_active).max(1.0e-30);
    let e_ratio = e_val / e_gersho;

    let areas = dual_areas(mesh);
    let degs = vertex_degrees(mesh);
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    let nbrs = mesh.neighbours();
    let n_slots = verts.len();

    let use_flat = field.contrast_ratio() > 1.5;
    let (h_min, h_max) = field.h_min_max();
    let h_hi = 0.92 * h_max;
    let h_lo = 1.06 * h_min;

    let mut unit_pts: Vec<Option<P>> = vec![None; n_slots];
    let mut deg7 = 0usize;
    let mut flat_coarse_deg7 = 0usize;
    let mut flat_fine_deg7 = 0usize;
    for v in mesh.active_vertex_slots() {
        let p = unit_xyz(verts[v]);
        unit_pts[v] = p;
        if degs[v] == 7 {
            deg7 += 1;
            if use_flat {
                if let Some(pu) = p {
                    let hv = field.h_at(pu);
                    if hv >= h_hi {
                        flat_coarse_deg7 += 1;
                    } else if hv <= h_lo {
                        flat_fine_deg7 += 1;
                    }
                }
            }
        }
    }

    let mut tri_cc: Vec<Option<P>> = vec![None; tris.len()];
    for t in mesh.active_triangle_slots() {
        let [a, b, c] = tris[t];
        if let (Some(pa), Some(pb), Some(pc)) = (unit_pts[a], unit_pts[b], unit_pts[c]) {
            tri_cc[t] = triangle_circumcenter_unit(pa, pb, pc);
        }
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

    let mut dv_sum = vec![0.0_f64; n_slots];
    let mut dv_sq_sum = vec![0.0_f64; n_slots];
    let mut dv_cnt = vec![0usize; n_slots];
    let mut lap = vec![[0.0_f64; 5]; n_slots];

    for t0 in mesh.active_triangle_slots() {
        let tri0 = tris[t0];
        let nb0 = nbrs[t0];
        let Some(cc0) = tri_cc[t0] else {
            continue;
        };
        for corner in 0..3 {
            let t1 = nb0[corner];
            if t1 == 0 || t1 <= t0 || !mesh.is_triangle_live(t1) {
                continue;
            }
            let Some(cc1) = tri_cc[t1] else {
                continue;
            };
            let c0 = tri0[(corner + 1) % 3];
            let c1 = tri0[(corner + 2) % 3];
            let (Some(p0), Some(p1)) = (unit_pts[c0], unit_pts[c1]) else {
                continue;
            };
            let dc = arc_unit(p0, p1);
            let dv = arc_unit(cc0, cc1);
            if !dv.is_finite() {
                continue;
            }
            let dv2 = dv * dv;
            dv_sum[c0] += dv;
            dv_sq_sum[c0] += dv2;
            dv_cnt[c0] += 1;
            dv_sum[c1] += dv;
            dv_sq_sum[c1] += dv2;
            dv_cnt[c1] += 1;

            if dc > 1.0e-15 {
                let w = dv / dc;
                let f0 = y2_modes(p0);
                let f1 = y2_modes(p1);
                for k in 0..5 {
                    let flux = w * (f1[k] - f0[k]);
                    lap[c0][k] += flux;
                    lap[c1][k] -= flux;
                }
            }
        }
    }

    let mut cv_w = 0usize;
    let mut cv_sq_sum = 0.0_f64;
    let mut cv_cnt = 0usize;
    let mut lap_linf = 0.0_f64;
    let mut lap_l2_num = 0.0_f64;
    let mut area_sum = 0.0_f64;
    for v in mesh.active_vertex_slots() {
        let cnt = dv_cnt[v];
        if cnt > 0 {
            let mean = dv_sum[v] / cnt as f64;
            if mean > 1.0e-30 {
                let var = (dv_sq_sum[v] / cnt as f64 - mean * mean).max(0.0);
                let cv = var.sqrt() / mean;
                cv_sq_sum += cv * cv;
                cv_cnt += 1;
                if cv > 0.35 {
                    cv_w += 1;
                }
            }
        }
        let area = areas[v];
        if area > 1.0e-30 {
            if let Some(pv) = unit_pts[v] {
                let fk = y2_modes(pv);
                let inv_a = 1.0 / area;
                let mut err_sq = 0.0_f64;
                for k in 0..5 {
                    let d = lap[v][k] * inv_a + 6.0 * fk[k];
                    err_sq += d * d;
                }
                let cell_err = (0.75 * err_sq).sqrt() / 6.0;
                lap_linf = lap_linf.max(cell_err);
                lap_l2_num += area * cell_err * cell_err;
                area_sum += area;
            }
        }
    }
    let cv_rms = if cv_cnt > 0 {
        (cv_sq_sum / cv_cnt as f64).sqrt()
    } else {
        0.0
    };
    let cv_w_frac = cv_w as f64 / n_active.max(1) as f64;
    let lap_l2 = if area_sum > 1.0e-30 {
        (lap_l2_num / area_sum).sqrt()
    } else {
        0.0
    };
    let mut near_d5 = vec![false; n_slots];
    for v in mesh.active_vertex_slots() {
        if degs[v] == 5 {
            near_d5[v] = true;
        }
    }
    for _ in 0..2 {
        let prev = near_d5.clone();
        for t in mesh.active_triangle_slots() {
            let [a, b, c] = tris[t];
            if prev[a] || prev[b] || prev[c] {
                near_d5[a] = true;
                near_d5[b] = true;
                near_d5[c] = true;
            }
        }
    }
    let unpaired_deg7 = mesh
        .active_vertex_slots()
        .filter(|&v| degs[v] == 7 && !near_d5[v])
        .count();
    let (ang_lo, ang_hi, _) = angle_stats(mesh, 38.0, 82.0);
    let score = 22.0 * (e_ratio - 1.0)
        + 0.20 * cv_rms
        + 0.80 * cv_w_frac
        + 1.20 * lap_l2
        + 0.03 * lap_linf
        + 0.0006 * unpaired_deg7 as f64
        + 0.0016 * flat_coarse_deg7 as f64
        + 0.0018 * flat_fine_deg7 as f64
        + 0.00055 * deg7 as f64;

    Some(CoarseMeshQuality {
        deg_ok,
        e_ratio,
        deg7,
        flat_coarse_deg7,
        flat_fine_deg7,
        cv_rms,
        cv_w_frac,
        unpaired_deg7,
        lap_linf,
        lap_l2,
        ang_lo,
        ang_hi,
        score,
    })
}

#[allow(clippy::too_many_arguments)]
fn advance_multigrid_level(
    mesh: &mut MeshState,
    ico_pentagons: &mut [usize; 12],
    field: &SmoothSizeField,
    angle_contract: AngleContractId,
    sphere_radius: f64,
    lvl: usize,
    levels: usize,
    log_steps: bool,
    max_cells: usize,
) -> Result<(), String> {
    let angle_guard = internal_angle_guard(angle_contract);
    let soft_lo = (angle_guard.0 + 2.25).min(43.5);
    let soft_hi = (angle_guard.1 - 3.75).max(75.5);
    let next_v_approx = mesh.vertex_count().saturating_mul(4);
    if lvl + 1 == levels && mesh.vertex_count() <= 80_000 {
        let _ = close_angle_window(mesh, angle_contract, sphere_radius, 16);
    } else if next_v_approx >= 8_000 && mesh.vertex_count() <= 80_000 {
        let (_, hi, _) = angle_stats(mesh, 38.0, 82.0);
        if hi > 88.5 {
            let _ = close_angle_window(mesh, angle_contract, sphere_radius, 12);
        }
    }
    *mesh = bisect_mesh_global_1to4(mesh, ico_pentagons, sphere_radius)?;
    if lvl + 1 < levels {
        let beta = 1.0_f64;
        let v = mesh.vertex_count();
        let use_fixed_fine = v >= 20_000;
        let quad_depth = if v < 1_500 {
            2
        } else if v < 18_000 {
            1
        } else {
            0
        };
        let is_settle_level = v < 6_000;
        let next_is_fixed = !use_fixed_fine && v.saturating_mul(4) >= 20_000;
        let degree_bounded = !is_settle_level;
        let nucleate_angle_sum_deg = 0.0;
        if use_fixed_fine {
            if has_degree_outside_5_to_7(mesh) {
                cleanup_degrees(mesh, field, ico_pentagons, sphere_radius, 10, max_cells);
            }
            let (_, hi_cur, _) = angle_stats(mesh, 38.0, 82.0);
            if hi_cur > 90.0 {
                let _ = close_angle_window(mesh, angle_contract, sphere_radius, 8);
            }
            let soft_hi_fine = (angle_guard.1 - 6.95).max(73.8);
            let cfg = ScvtOptConfig {
                beta,
                quad_depth,
                max_step_factor: 0.24,
                degree_bounded: true,
                forbid_flat_nucleation: false,
                nucleate_angle_sum_deg,
                fixed_delaunay_guard: true,
                angle_guard_deg: Some((34.0, 92.0)),
                soft_angle_barrier: Some((soft_lo, soft_hi_fine, 100.0)),
            };
            optimize_scvt_lbfgs_ex(mesh, field, sphere_radius, 0, 260, cfg);
        } else {
            let lloyd_warmup = if is_settle_level { 10 } else { 6 };
            let max_step_factor = if is_settle_level { 0.28 } else { 0.24 };
            let max_iters = if next_is_fixed { 260 } else { 240 };
            let cfg = ScvtOptConfig {
                beta,
                quad_depth,
                max_step_factor,
                degree_bounded,
                forbid_flat_nucleation: degree_bounded && !use_fixed_fine,
                nucleate_angle_sum_deg,
                soft_angle_barrier: next_is_fixed.then_some((soft_lo, soft_hi, 120.0)),
                ..ScvtOptConfig::default()
            };
            optimize_scvt_lbfgs_ex(mesh, field, sphere_radius, lloyd_warmup, max_iters, cfg);
            if is_settle_level || has_degree_outside_5_to_7(mesh) {
                cleanup_degrees(mesh, field, ico_pentagons, sphere_radius, 10, max_cells);
            }
        }
        if log_steps {
            let (lo, hi, out) = angle_stats(mesh, 38.0, 82.0);
            let degs = degree_hist_str(mesh);
            eprintln!(
                "[density_scvt] multigrid lvl {}: V={} beta={beta:.2} quad_depth={quad_depth} deg_bounded={degree_bounded} fix={use_fixed_fine} nuc_ang={nucleate_angle_sum_deg:.0} ang=[{lo:.2},{hi:.2}] out={out} deg={degs}",
                lvl + 1,
                mesh.vertex_count()
            );
        }
    }
    Ok(())
}

/// Classified failure from `build_multigrid_scvt_mesh`.
///
/// `Fallback` denotes expected heuristic/budget/quality conditions where
/// `dyadic_crystal` may still succeed; `Fatal` denotes unexpected internal
/// geometry or mother-grid corruption that should not be silently masked.
#[derive(Debug, Clone)]
pub(crate) enum MultigridInitError {
    Fallback(String),
    Fatal(String),
}

impl std::fmt::Display for MultigridInitError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::Fallback(msg) | Self::Fatal(msg) => f.write_str(msg),
        }
    }
}

/// Build a low-defect, strictly Delaunay variable-density SCVT mesh by solving
/// homotopy SCVT on a coarse `MotherGrid(n0)` (`n0 <= 6`) and applying global
/// `1->4` bisections with intermediate SCVT + degree cleanup.
pub(crate) fn build_multigrid_scvt_mesh(
    field: &mut SmoothSizeField,
    base_nxp: usize,
    angle_contract: AngleContractId,
    max_cells: usize,
    uniform_objective: earthmesh_mesh::UniformMeshObjective,
    orientation: earthmesh_mesh::IcosahedronOrientation,
) -> Result<(MeshState, [usize; 12], usize, usize, f64), MultigridInitError> {
    let raw_pred = field.predicted_cell_count();
    let nxp_target =
        (((raw_pred as f64 - 2.0) / 10.0).max(1.0).sqrt().ceil() as usize).max(base_nxp + 1);

    let high_contrast = field.contrast_ratio() > 9.0;
    let n0_cap = if high_contrast { 8 } else { 6 };
    let mut levels = 0usize;
    let mut n0 = nxp_target;
    while n0 > n0_cap {
        levels += 1;
        n0 = nxp_target.div_ceil(1usize << levels);
    }
    if levels == 0 && nxp_target >= 8 {
        levels = 1;
        n0 = nxp_target.div_ceil(2);
    }

    let mut nxp_final = n0 << levels;
    if cells_of(nxp_final) > max_cells {
        let n0_down = n0.saturating_sub(1);
        let nxp_down = n0_down << levels;
        if n0_down >= 4
            && cells_of(nxp_down) <= max_cells
            && cells_of(nxp_down) >= (0.92 * raw_pred as f64) as usize
        {
            n0 = n0_down;
            nxp_final = nxp_down;
        } else {
            return Err(MultigridInitError::Fallback(format!(
                "density_scvt multigrid init needs {} cells (n0={n0}, levels={levels}, nxp_final={nxp_final}), exceeding budget {max_cells}",
                cells_of(nxp_final)
            )));
        }
    }

    let raw_contrast = field.contrast_ratio();
    let is_deep_contrast = raw_contrast > 40.0;
    let mut bg_scale = field.calibrate_background_for_cell_count(cells_of(nxp_final));
    let mother = MotherGrid::generate_optimized_with(n0, uniform_objective, orientation)
        .map_err(MultigridInitError::Fatal)?;
    let ico_pentagons = certified_icosahedron_vertices(&mother.addresses)
        .map_err(|e| MultigridInitError::Fatal(e.to_string()))?;
    let sphere_radius = mother.mesh.sphere_radius();
    let base_mesh = mother.mesh;
    let base_pents = ico_pentagons;
    let debug = std::env::var("EARTHMESH_DENSITY_SCVT_DEBUG").as_deref() == Ok("1");

    // Multi-start smooth homotopy at lvl 0 (V = 162..642) with degree_bounded=false
    // avoids metastable grain orientations; top distinct finalists advance through
    // a rotation-invariant tournament at V <= ~7,000.
    let base_candidates: &[(&str, &[f64], bool, usize)] = &[
        ("3step", &[0.35, 0.68, 1.0], false, 140),
        ("4step", &[0.25, 0.50, 0.75, 1.0], false, 140),
        ("4step_soft", &[0.25, 0.50, 0.75, 1.0], false, 95),
        ("4step_b", &[0.30, 0.58, 0.82, 1.0], false, 140),
        ("5step", &[0.20, 0.40, 0.60, 0.80, 1.0], false, 140),
        ("6step", &[0.17, 0.34, 0.50, 0.67, 0.84, 1.0], false, 140),
        ("mobius_direct", &[1.0], true, 140),
        ("mobius_2step", &[0.75, 1.0], true, 140),
        ("mobius_2step_b", &[0.62, 1.0], true, 140),
        ("mobius_3step", &[0.50, 0.78, 1.0], true, 140),
    ];
    let high_contrast_candidates: &[(&str, &[f64], bool, usize)] = &[
        (
            "8step",
            &[0.12, 0.25, 0.38, 0.52, 0.66, 0.78, 0.90, 1.0],
            false,
            140,
        ),
        (
            "10step",
            &[0.10, 0.20, 0.30, 0.42, 0.54, 0.66, 0.76, 0.86, 0.94, 1.0],
            false,
            140,
        ),
        ("mobius_4step", &[0.35, 0.58, 0.80, 1.0], true, 140),
    ];
    let ultra_contrast_candidates: &[(&str, &[f64], bool, usize)] = &[
        ("mobius_direct", &[1.0], true, 140),
        ("mobius_2step", &[0.75, 1.0], true, 140),
        ("mobius_2step_b", &[0.62, 1.0], true, 140),
        ("mobius_3step", &[0.50, 0.78, 1.0], true, 140),
        ("mobius_4step", &[0.35, 0.58, 0.80, 1.0], true, 140),
        (
            "mobius_6step",
            &[0.20, 0.36, 0.52, 0.68, 0.84, 1.0],
            true,
            140,
        ),
    ];
    let mut candidates: Vec<(&str, &[f64], bool, usize)> = if is_deep_contrast {
        // For very high contrast (>40x), conformal Möbius initialization places the
        // coarse mesh directly in the steep scaling regime without defect blow-up.
        ultra_contrast_candidates.to_vec()
    } else {
        let mut v = base_candidates.to_vec();
        if high_contrast {
            v.extend_from_slice(high_contrast_candidates);
        }
        v
    };
    if is_deep_contrast && {
        let mut probe = base_mesh.clone();
        conformal_mobius_init_with_cap(&mut probe, field, sphere_radius, is_deep_contrast).is_none()
    } {
        candidates = base_candidates.to_vec();
        candidates.extend_from_slice(high_contrast_candidates);
    }
    let e_gersho_0 = field.gersho_energy_lower_bound(base_mesh.vertex_count());
    struct Lvl0Candidate {
        tag: &'static str,
        mesh: MeshState,
        pents: [usize; 12],
        energy: f64,
        deg7: usize,
        coarse_deg7: usize,
        fine_deg7: usize,
        score: f64,
    }
    let mut good_cands: Vec<Lvl0Candidate> = Vec::new();
    let mut any_cands: Vec<Lvl0Candidate> = Vec::new();
    // Outer-parallel over independent lvl-0 candidates (V <= 362 runs strictly
    // single-threaded internally via PAR_HEAVY_THRESHOLD, avoiding nested Rayon contention).
    let raw_results: Vec<_> = candidates
        .par_iter()
        .map(|&(tag, betas, use_mobius, step_iters)| {
            let solved = solve_lvl0_candidate(
                &base_mesh,
                field,
                &base_pents,
                sphere_radius,
                betas,
                use_mobius,
                is_deep_contrast,
                step_iters,
                max_cells,
            );
            (tag, solved)
        })
        .collect();
    for (tag, solved) in raw_results {
        let Some((cand_m, cand_pents, e, deg7)) = solved else {
            if debug {
                eprintln!("[density_scvt] multigrid lvl 0 cand={tag} skipped");
            }
            continue;
        };
        let deg_ok = !has_degree_outside_5_to_7(&cand_m);
        let (coarse_deg7, fine_deg7) = if field.contrast_ratio() > 1.5 {
            let degs = vertex_degrees(&cand_m);
            let verts = cand_m.vertices();
            let mut h_min_cand = f64::INFINITY;
            let mut h_max_cand = 0.0_f64;
            for v in cand_m.active_vertex_slots() {
                if let Some(p) = unit_xyz(verts[v]) {
                    let hv = field.h_at(p);
                    h_min_cand = h_min_cand.min(hv);
                    h_max_cand = h_max_cand.max(hv);
                }
            }
            let h_hi = 0.96 * h_max_cand;
            let h_lo = 1.06 * h_min_cand;
            let mut c7 = 0usize;
            let mut f7 = 0usize;
            for v in cand_m.active_vertex_slots() {
                if degs[v] == 7 {
                    if let Some(p) = unit_xyz(verts[v]) {
                        let hv = field.h_at(p);
                        if hv >= h_hi {
                            c7 += 1;
                        } else if hv <= h_lo {
                            f7 += 1;
                        }
                    }
                }
            }
            (c7, f7)
        } else {
            (0, 0)
        };
        let score = e
            * (1.0
                + 0.0002 * deg7 as f64
                + 0.0006 * coarse_deg7 as f64
                + 0.0004 * fine_deg7 as f64);
        if debug {
            let ratio = if e_gersho_0 > 1.0e-30 {
                e / e_gersho_0
            } else {
                0.0
            };
            let (lo, hi, out) = angle_stats(&cand_m, 38.0, 82.0);
            eprintln!(
                "[density_scvt] multigrid lvl 0 cand={tag} deg_ok={deg_ok} e/G={ratio:.4} deg7={deg7} c_deg7={coarse_deg7} f_deg7={fine_deg7} score={score:.6e} ang=[{lo:.2},{hi:.2}] out={out}"
            );
        }
        let cand = Lvl0Candidate {
            tag,
            mesh: cand_m,
            pents: cand_pents,
            energy: e,
            deg7,
            coarse_deg7,
            fine_deg7,
            score,
        };
        if deg_ok {
            good_cands.push(cand);
        } else {
            any_cands.push(cand);
        }
    }
    let mut pool = if !good_cands.is_empty() {
        good_cands
    } else {
        any_cands
    };
    if pool.is_empty() {
        return Err(MultigridInitError::Fallback(
            "density_scvt multigrid lvl 0: all candidates failed".to_string(),
        ));
    }
    pool.sort_by(|a, b| a.score.total_cmp(&b.score));
    let same_basin = |a: &Lvl0Candidate, b: &Lvl0Candidate| {
        (a.energy - b.energy).abs() <= 1.0e-8 * b.energy.max(1.0)
            && a.deg7 == b.deg7
            && a.coarse_deg7 == b.coarse_deg7
            && a.fine_deg7 == b.fine_deg7
    };
    let max_finalists = if base_mesh.vertex_count() <= 200 {
        5
    } else if high_contrast {
        4
    } else {
        3
    };
    let min_e_idx = pool
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| a.energy.total_cmp(&b.energy))
        .map(|(idx, _)| idx);
    let mut finalists: Vec<Lvl0Candidate> = Vec::with_capacity(max_finalists);
    let mut min_e_cand: Option<Lvl0Candidate> = None;
    for (idx, cand) in pool.into_iter().enumerate() {
        let is_min_e = min_e_idx == Some(idx);
        let is_dup = finalists.iter().any(|b| same_basin(&cand, b));
        if !is_dup && finalists.len() < max_finalists {
            finalists.push(cand);
        } else if is_min_e && !is_dup {
            min_e_cand = Some(cand);
        }
    }
    if let Some(cand) = min_e_cand {
        if let Some(last) = finalists.last_mut() {
            *last = cand;
        } else {
            finalists.push(cand);
        }
    }

    let mut tournament_levels = 0usize;
    let mut v_sim = base_mesh.vertex_count();
    while tournament_levels + 1 < levels && v_sim.saturating_mul(4) <= 7_000 {
        v_sim = v_sim.saturating_mul(4).saturating_sub(6);
        tournament_levels += 1;
    }

    let (best_tag, mut mesh, mut ico_pentagons, start_lvl) = if tournament_levels > 0
        && finalists.len() > 1
    {
        if debug {
            eprintln!(
                    "[density_scvt] multigrid tournament: advancing {} finalists through {tournament_levels} level(s) (n0={n0})",
                    finalists.len()
                );
        }
        let mut best_good_t: Option<(&'static str, MeshState, [usize; 12], CoarseMeshQuality)> =
            None;
        let mut best_any_t: Option<(&'static str, MeshState, [usize; 12], CoarseMeshQuality)> =
            None;
        let mut fallback: Option<(&'static str, MeshState, [usize; 12])> = None;
        // Outer-parallel over independent finalists (V <= 7,000 runs strictly
        // single-threaded internally via PAR_HEAVY_THRESHOLD).
        let tourn_results: Vec<_> = finalists
            .into_par_iter()
            .map(|fin| {
                let mut m = fin.mesh;
                let mut pents = fin.pents;
                let mut ok = true;
                for lvl in 0..tournament_levels {
                    if advance_multigrid_level(
                        &mut m,
                        &mut pents,
                        field,
                        angle_contract,
                        sphere_radius,
                        lvl,
                        levels,
                        false,
                        max_cells,
                    )
                    .is_err()
                    {
                        ok = false;
                        break;
                    }
                }
                let q = if ok {
                    evaluate_coarse_mesh_quality(&m, field)
                } else {
                    None
                };
                (fin.tag, ok, m, pents, q)
            })
            .collect();
        for (tag, ok, m, pents, q_opt) in tourn_results {
            if !ok {
                if debug {
                    eprintln!(
                        "[density_scvt] multigrid tourn lvl={tournament_levels} cand={tag} failed"
                    );
                }
                continue;
            }
            let Some(q) = q_opt else {
                if fallback.is_none() {
                    fallback = Some((tag, m, pents));
                }
                continue;
            };
            if debug {
                eprintln!(
                        "[density_scvt] multigrid tourn lvl={tournament_levels} cand={tag} V={} deg_ok={} e/G={:.4} deg7={} fc7={} ff7={} cvRms={:.4} unp7={} cv_w={:.4} lapL2={:.4} lapLi={:.4} ang=[{:.2},{:.2}] score={:.5}",
                        m.vertex_count(),
                        q.deg_ok,
                        q.e_ratio,
                        q.deg7,
                        q.flat_coarse_deg7,
                        q.flat_fine_deg7,
                        q.cv_rms,
                        q.unpaired_deg7,
                        q.cv_w_frac,
                        q.lap_l2,
                        q.lap_linf,
                        q.ang_lo,
                        q.ang_hi,
                        q.score
                    );
            }
            let slot = if q.deg_ok {
                &mut best_good_t
            } else {
                &mut best_any_t
            };
            if slot.as_ref().is_none_or(|b| q.score < b.3.score) {
                *slot = Some((tag, m, pents, q));
            }
        }
        if let Some((tag, m, pents, q)) = best_good_t.or(best_any_t) {
            if debug {
                eprintln!(
                        "[density_scvt] multigrid tourn winner={tag} V={} e/G={:.4} deg7={} fc7={} ff7={} cvRms={:.4} unp7={} cv_w={:.4} lapL2={:.4} lapLi={:.4} score={:.5}",
                        m.vertex_count(),
                        q.e_ratio,
                        q.deg7,
                        q.flat_coarse_deg7,
                        q.flat_fine_deg7,
                        q.cv_rms,
                        q.unpaired_deg7,
                        q.cv_w_frac,
                        q.lap_l2,
                        q.lap_linf,
                        q.score
                    );
            }
            (tag, m, pents, tournament_levels)
        } else if let Some((tag, m, pents)) = fallback {
            (tag, m, pents, tournament_levels)
        } else {
            return Err(MultigridInitError::Fallback(
                "density_scvt multigrid tournament: all finalists failed".to_string(),
            ));
        }
    } else {
        let winner = finalists.into_iter().next().unwrap();
        if debug {
            let ratio = if e_gersho_0 > 1.0e-30 {
                winner.energy / e_gersho_0
            } else {
                0.0
            };
            let (lo, hi, out) = angle_stats(&winner.mesh, 38.0, 82.0);
            let degs = degree_hist_str(&winner.mesh);
            eprintln!(
                    "[density_scvt] multigrid lvl 0 winner={} e/G={ratio:.4} deg7={} V={} n0={n0} ang=[{lo:.2},{hi:.2}] out={out} deg={degs}",
                    winner.tag,
                    winner.deg7,
                    winner.mesh.vertex_count()
                );
        }
        (winner.tag, winner.mesh, winner.pents, 0usize)
    };
    let _ = best_tag;

    // Remaining coarse-to-fine global 1->4 bisection hierarchy.
    for lvl in start_lvl..levels {
        advance_multigrid_level(
            &mut mesh,
            &mut ico_pentagons,
            field,
            angle_contract,
            sphere_radius,
            lvl,
            levels,
            debug,
            max_cells,
        )
        .map_err(MultigridInitError::Fatal)?;
        if lvl + 1 == levels {
            bg_scale = field.calibrate_background_for_cell_count(mesh.vertex_count());
            if debug {
                let (lo, hi, out) = angle_stats(&mesh, 38.0, 82.0);
                let degs = degree_hist_str(&mesh);
                eprintln!(
                    "[density_scvt] multigrid final pre-lbfgs: V={} n0={n0} nxp_final={nxp_final} bg_scale={bg_scale:.4} ang=[{lo:.2},{hi:.2}] out={out} deg={degs}",
                    mesh.vertex_count()
                );
            }
        }
    }

    if high_contrast {
        let verts = mesh.vertices();
        let any_bad_tri = mesh.active_triangle_slots().any(|t| {
            let [a, b, c] = mesh.triangles()[t];
            !matches!(
                orientation_on_sphere(verts[a], verts[b], verts[c]),
                Ok(Sign::Positive)
            )
        });
        if any_bad_tri {
            return Err(MultigridInitError::Fallback(
                "density_scvt high-contrast multigrid produced invalid triangle".into(),
            ));
        }
        let degs = vertex_degrees(&mesh);
        let deg7 = mesh.active_vertex_slots().filter(|&v| degs[v] == 7).count();
        if deg7 > mesh.vertex_count() / 20 {
            return Err(MultigridInitError::Fallback(format!(
                "density_scvt high-contrast multigrid deg7={deg7} exceeds 5% of V={}",
                mesh.vertex_count()
            )));
        }
    }

    Ok((mesh, ico_pentagons, n0, nxp_final, bg_scale))
}
