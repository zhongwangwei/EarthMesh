//! Topology cleanup ensuring every vertex degree lies strictly in `{5, 6, 7}`
//! plus requirement-coverage tightening helpers.

use std::collections::BTreeSet;

use earthmesh_mesh::{orientation_on_sphere, CartesianPoint, MeshState, Sign};

use super::scvt_lbfgs::{damped_lloyd_sweeps_ex, ScvtOptConfig};
use super::size_field::SmoothSizeField;
use super::{
    add_p, cross_p, dot_p, legalize_degree_bounded, mag_p, normalize_p, project_tangent, scale_p,
    site_seeds, sub_p, unit_xyz, vertex_degrees,
};

/// Repair vertices with degree `< 5` (retire) and degree `>= 8` (flip / split)
/// until every active vertex lies in `{5, 6, 7}` or no more progress can be made.
pub(crate) fn cleanup_degrees(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    ico_pentagons: &[usize; 12],
    sphere_radius: f64,
    max_rounds: usize,
    max_cells: usize,
) -> (usize, usize) {
    let mut retired = 0usize;
    let mut flips_or_splits = 0usize;
    let protected: BTreeSet<usize> = ico_pentagons.iter().copied().collect();
    let total_rounds = max_rounds.max(12);

    for round in 0..total_rounds {
        let degs = vertex_degrees(mesh);
        let low: Vec<usize> = mesh
            .active_vertex_slots()
            .filter(|&v| degs[v] > 0 && degs[v] < 5)
            .collect();
        let high: Vec<usize> = mesh
            .active_vertex_slots()
            .filter(|&v| degs[v] >= 8)
            .collect();

        if low.is_empty() && high.is_empty() {
            break;
        }

        let mut progress = false;

        // 1. Retire degree-3 and degree-4 vertices (skipping protected pentagons first).
        for allow_protected in [false, true] {
            for &v in &low {
                if !mesh.is_vertex_live(v) {
                    continue;
                }
                if !allow_protected && protected.contains(&v) {
                    continue;
                }
                let ok = if degs[v] == 4 {
                    mesh.retire_degree_four_vertex_transactionally(v, |_, _| true)
                        .is_ok()
                } else {
                    mesh.retire_vertex_transactionally(v, |_, _| true).is_ok()
                };
                if ok {
                    retired += 1;
                    progress = true;
                }
            }
        }

        // 2. Lower degree >= 8 vertices via targeted edge flips first.
        let mut degs = vertex_degrees(mesh);
        let mut seeds = site_seeds(mesh);
        for &u in &high {
            if !mesh.is_vertex_live(u) || degs[u] < 8 {
                continue;
            }
            let seed = seeds[u];
            if seed == usize::MAX {
                continue;
            }
            let Ok(fan) = mesh.triangle_fan_from(u, seed) else {
                continue;
            };
            if fan.len() < 8 {
                continue;
            }
            let d_now = vertex_degrees(mesh);
            let verts = mesh.vertices();
            let mut best_flip: Option<(usize, usize, f64)> = None;
            for &fa in &fan {
                if !mesh.is_triangle_live(fa) {
                    continue;
                }
                let tri_a = mesh.triangles()[fa];
                let Some(pos_u) = tri_a.iter().position(|&x| x == u) else {
                    continue;
                };
                // Edge incident to u is opposite the next corner `(pos_u + 1) % 3` or `(pos_u + 2) % 3`.
                for corner_a in [(pos_u + 1) % 3, (pos_u + 2) % 3] {
                    let fb = mesh.neighbours()[fa][corner_a];
                    if !mesh.is_triangle_live(fb) || fb == fa {
                        continue;
                    }
                    let tri_b = mesh.triangles()[fb];
                    let v_opp_a = tri_a[corner_a];
                    let e0 = tri_a[(corner_a + 1) % 3];
                    let e1 = tri_a[(corner_a + 2) % 3];
                    let v = if e0 == u { e1 } else { e0 };
                    let Some(v_opp_b) = tri_b.iter().copied().find(|&x| x != e0 && x != e1) else {
                        continue;
                    };
                    if d_now[u] < 8 || d_now[v] < 6 || d_now[v_opp_a] > 6 || d_now[v_opp_b] > 6 {
                        continue;
                    }
                    let t1 = [verts[v_opp_a], verts[e0], verts[v_opp_b]];
                    let t2 = [verts[v_opp_b], verts[e1], verts[v_opp_a]];
                    // Check new triangles remain positively oriented and avoid slivers.
                    let ok_ori = matches!(
                        orientation_on_sphere(t1[0], t1[1], t1[2]),
                        Ok(Sign::Positive)
                    ) && matches!(
                        orientation_on_sphere(t2[0], t2[1], t2[2]),
                        Ok(Sign::Positive)
                    );
                    if !ok_ori {
                        continue;
                    }
                    let (Some(a1), Some(a2)) = (
                        crate::certificate::spherical_triangle_angles(t1),
                        crate::certificate::spherical_triangle_angles(t2),
                    ) else {
                        continue;
                    };
                    let min_ang = a1[0].min(a1[1]).min(a1[2]).min(a2[0]).min(a2[1]).min(a2[2]);
                    let max_ang = a1[0].max(a1[1]).max(a1[2]).max(a2[0]).max(a2[1]).max(a2[2]);
                    if min_ang < 15.0 || max_ang > 150.0 {
                        continue;
                    }
                    if best_flip.is_none_or(|(_, _, b_min)| min_ang > b_min) {
                        best_flip = Some((fa, corner_a, min_ang));
                    }
                }
            }
            let flipped = if let Some((best_fa, best_corner, _)) = best_flip {
                if mesh.flip_edge(best_fa, best_corner).is_ok() {
                    flips_or_splits += 1;
                    progress = true;
                    degs = vertex_degrees(mesh);
                    seeds = site_seeds(mesh);
                    true
                } else {
                    false
                }
            } else {
                false
            };

            // Fallback: insert a neighbor site near u toward a low-degree pair in its ring
            // to split its star cleanly.
            if !flipped
                && mesh.is_vertex_live(u)
                && try_split_high_degree(mesh, u, sphere_radius, max_cells)
            {
                flips_or_splits += 1;
                progress = true;
                degs = vertex_degrees(mesh);
                seeds = site_seeds(mesh);
            }
        }

        let _ = legalize_degree_bounded(mesh, 8);
        if progress {
            if round + 1 < total_rounds {
                let lloyd_cfg = ScvtOptConfig {
                    degree_bounded: true,
                    ..ScvtOptConfig::default()
                };
                if round < total_rounds / 2 {
                    damped_lloyd_sweeps_ex(mesh, field, sphere_radius, 4, 0.70, lloyd_cfg);
                } else {
                    damped_lloyd_sweeps_ex(mesh, field, sphere_radius, 2, 0.40, lloyd_cfg);
                }
            }
        } else {
            break;
        }
    }

    (retired, flips_or_splits)
}

/// Split a vertex `u` of degree `>= 8` by symmetrically shifting `u` slightly
/// opposite to `v_hat` and inserting one new Bowyer-Watson site `w` at
/// `u + shift * v_hat`. Never calls `retire_vertex_transactionally` on `u`.
fn try_split_high_degree(
    mesh: &mut MeshState,
    u: usize,
    sphere_radius: f64,
    max_cells: usize,
) -> bool {
    if mesh.vertex_count() >= max_cells {
        return false;
    }
    let seeds = site_seeds(mesh);
    let seed = seeds[u];
    if seed == usize::MAX {
        return false;
    }
    let Ok(fan) = mesh.triangle_fan_from(u, seed) else {
        return false;
    };
    let d = fan.len();
    if d < 8 {
        return false;
    }
    let Some(pu) = unit_xyz(mesh.vertices()[u]) else {
        return false;
    };
    let mut ring = Vec::with_capacity(d);
    let mut r_loc = f64::INFINITY;
    for &t in &fan {
        let tri = mesh.triangles()[t];
        let Some(pos) = tri.iter().position(|&x| x == u) else {
            return false;
        };
        let nb = tri[(pos + 1) % 3];
        if let Some(pn) = unit_xyz(mesh.vertices()[nb]) {
            r_loc = r_loc.min(mag_p(sub_p(pn, pu)));
        }
        ring.push(nb);
    }
    if !r_loc.is_finite() || r_loc <= 0.0 {
        return false;
    }

    let half = d / 2;
    let degs = vertex_degrees(mesh);
    let Some(best_k) = (0..d).min_by_key(|&k| degs[ring[k]] + degs[ring[(k + half) % d]]) else {
        return false;
    };
    let n0 = ring[best_k];
    let n1 = ring[(best_k + half) % d];
    let n_perp = ring[(best_k + d / 4) % d];
    let (Some(p0), Some(p1), Some(pp)) = (
        unit_xyz(mesh.vertices()[n0]),
        unit_xyz(mesh.vertices()[n1]),
        unit_xyz(mesh.vertices()[n_perp]),
    ) else {
        return false;
    };

    // Orthogonalize v_hat against pu and the split axis (p1 - p0).
    let axis = project_tangent(sub_p(p1, p0), pu);
    let mut v_raw = project_tangent(sub_p(pp, pu), pu);
    if let Some(a_hat) = normalize_p(axis) {
        let perp_from_axis = sub_p(v_raw, scale_p(a_hat, dot_p(v_raw, a_hat)));
        if mag_p(perp_from_axis) > 1.0e-12 {
            v_raw = perp_from_axis;
        } else {
            v_raw = cross_p(pu, a_hat);
        }
    }
    let Some(v_hat) = normalize_p(v_raw) else {
        return false;
    };

    let orig_u = mesh.vertices()[u];
    let mut shift = 0.25 * r_loc;
    let mut shifted_ok = false;
    for _ in 0..4 {
        let Some(pu_new) = normalize_p(sub_p(pu, scale_p(v_hat, shift))) else {
            shift *= 0.5;
            continue;
        };
        mesh.move_vertex(
            u,
            CartesianPoint::new(
                pu_new[0] * sphere_radius,
                pu_new[1] * sphere_radius,
                pu_new[2] * sphere_radius,
            ),
        );
        let all_pos = fan.iter().all(|&t| {
            let tri = mesh.triangles()[t];
            matches!(
                orientation_on_sphere(
                    mesh.vertices()[tri[0]],
                    mesh.vertices()[tri[1]],
                    mesh.vertices()[tri[2]]
                ),
                Ok(Sign::Positive)
            )
        });
        if all_pos {
            shifted_ok = true;
            break;
        }
        shift *= 0.5;
    }
    if !shifted_ok {
        mesh.move_vertex(u, orig_u);
        return false;
    }

    let Some(pw) = normalize_p(add_p(pu, scale_p(v_hat, shift))) else {
        mesh.move_vertex(u, orig_u);
        return false;
    };
    let pw_s = scale_p(pw, sphere_radius);
    let cw = CartesianPoint::new(pw_s[0], pw_s[1], pw_s[2]);
    let Ok(tw) = mesh
        .locate_triangle(cw, Some(seed))
        .or_else(|_| mesh.locate_triangle(cw, None))
    else {
        mesh.move_vertex(u, orig_u);
        return false;
    };
    let Ok(cavw) = mesh.delaunay_cavity(cw, tw) else {
        mesh.move_vertex(u, orig_u);
        return false;
    };
    let backup = mesh.clone();
    if mesh.insert_site_with_cavity(cw, tw, &cavw).is_err() {
        *mesh = backup;
        mesh.move_vertex(u, orig_u);
        return false;
    }
    let all_new_positive = mesh.active_triangle_slots().all(|t| {
        let tri = mesh.triangles()[t];
        matches!(
            orientation_on_sphere(
                mesh.vertices()[tri[0]],
                mesh.vertices()[tri[1]],
                mesh.vertices()[tri[2]]
            ),
            Ok(Sign::Positive)
        )
    });
    if !all_new_positive {
        *mesh = backup;
        mesh.move_vertex(u, orig_u);
        return false;
    }
    true
}

/// Collect raster cell indices around vertices whose delivered Voronoi level
/// fell below the required raster level, plus any exact witness `source_cells`.
pub(crate) fn raster_cells_for_deficit_sites(
    mesh: &MeshState,
    field: &SmoothSizeField,
    required_sites: &[usize],
    source_cells: &[usize],
) -> Vec<usize> {
    let mut out = BTreeSet::new();
    let nlon = field.nlon() as isize;
    let nlat = field.nlat() as isize;
    let mut insert_5x5 = |idx: usize| {
        let i = (idx as isize) % nlon;
        let j = (idx as isize) / nlon;
        for dj in -2..=2 {
            let jj = j + dj;
            if jj < 0 || jj >= nlat {
                continue;
            }
            for di in -2..=2 {
                let ii = (i + di).rem_euclid(nlon);
                out.insert((jj * nlon + ii) as usize);
            }
        }
    };
    for &site in required_sites {
        let Some(p) = unit_xyz(mesh.vertices()[site]) else {
            continue;
        };
        insert_5x5(field.raster_index(p));
    }
    for &idx in source_cells {
        insert_5x5(idx);
    }
    out.into_iter().collect()
}
