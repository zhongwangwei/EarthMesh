//! Ideal Option 3: Certified variable-density SCVT mesh construction.
//!
//! Combines:
//! 1. Smooth Lipschitz-limited continuous size field `h*(x)` (`size_field`).
//! 2. Structured coarse-to-fine Frontal-Delaunay initialization starting from
//!    an optimized `MotherGrid` (`frontal_init`).
//! 3. Diagonally preconditioned two-loop L-BFGS variable-density SCVT
//!    optimization on `S^2` (`scvt_lbfgs`).
//! 4. Topology cleanup to `{5, 6, 7}` vertex degrees and requirement coverage
//!    tightening (`topology_cleanup`).
//! 5. Angle-window closure and scale-normalized `Hybrid HR95 + SCVT` polish
//!    followed by CMRC's hard geometry and requirement certificates
//!    (`hybrid_polish`).

mod frontal_init;
mod hybrid_polish;
mod multigrid_init;
mod scvt_lbfgs;
mod size_field;
mod topology_cleanup;

use std::collections::BTreeSet;

use earthmesh_mesh::{CartesianPoint, MeshState};
use rayon::prelude::*;

use crate::certificate::{AngleContract, AngleContractId};
use crate::construction::certified_icosahedron_vertices;
use crate::mother_geometry::{dual_areas, P};
use crate::mother_grid::MotherGrid;
use crate::outcome::{CertifiedMeshOutcome, GeometryCertifiedMotherGrid};
use crate::requirement::{
    certify_final_cell_requirements_from_raster, FinalCellRequirementCertificate,
    FinalCellRequirementError, RasterLevelField, TargetLevelField,
};

use frontal_init::refine_mesh_dyadic_crystal;
use hybrid_polish::{
    close_angle_window, count_triangles_outside, hybrid_hr95_scvt_polish,
    polish_dual_cv_ar_and_cvt_outliers, polish_severe_dual_cv_outliers,
    polish_voronoi_laplacian_outliers, shrink_deficit_cells, touched_halo_mask, PolishOpts,
};
use multigrid_init::{build_multigrid_scvt_mesh, MultigridInitError};
use scvt_lbfgs::{optimize_scvt_lbfgs_ex, ScvtOptConfig};
use size_field::SmoothSizeField;
use topology_cleanup::{cleanup_degrees, raster_cells_for_deficit_sites};

/// Certified mesh produced by `CertifiedMode::DensityScvt`.
pub struct DensityScvtMesh {
    pub geometry: GeometryCertifiedMotherGrid,
    pub pentagons: [usize; 12],
    /// Display/reporting refinement levels (may have unrequired isolated peaks lowered).
    pub delivered_levels: Vec<usize>,
    /// Area-measured refinement levels captured before isolated-peak suppression.
    pub geometric_levels: Vec<usize>,
    pub final_requirements: FinalCellRequirementCertificate,
}

/// Build a certified variable-density SCVT mesh matching `raster` with the
/// default `Balanced` objective and `Canonical` orientation.
pub fn density_scvt_certified_mesh(
    base_nxp: usize,
    chosen_level: usize,
    raster: &RasterLevelField,
    angle_contract: AngleContractId,
    max_cells: usize,
    gradation_rings_per_level: usize,
) -> Result<DensityScvtMesh, String> {
    density_scvt_certified_mesh_with_config(
        base_nxp,
        chosen_level,
        raster,
        angle_contract,
        max_cells,
        gradation_rings_per_level,
        earthmesh_mesh::UniformMeshObjective::Balanced,
        earthmesh_mesh::IcosahedronOrientation::PoleAligned,
    )
}

/// Build a certified variable-density SCVT mesh matching `raster` with an
/// explicit default uniform objective and icosahedron orientation.
#[allow(clippy::too_many_arguments)]
pub fn density_scvt_certified_mesh_with_config(
    base_nxp: usize,
    chosen_level: usize,
    raster: &RasterLevelField,
    angle_contract: AngleContractId,
    max_cells: usize,
    gradation_rings_per_level: usize,
    uniform_objective: earthmesh_mesh::UniformMeshObjective,
    orientation: earthmesh_mesh::IcosahedronOrientation,
) -> Result<DensityScvtMesh, String> {
    if base_nxp == 0 {
        return Err("density_scvt requires positive base_nxp".into());
    }
    let has_refined_raster = raster.levels().iter().any(|&l| l > 0);
    if chosen_level == 0 || !has_refined_raster {
        let uniform_cells = 10usize
            .checked_mul(base_nxp)
            .and_then(|v| v.checked_mul(base_nxp))
            .and_then(|v| v.checked_add(2))
            .ok_or_else(|| "density_scvt base cell count overflows usize".to_string())?;
        if uniform_cells > max_cells {
            return Err(format!(
                "density_scvt level-0 grid requires {uniform_cells} cells, exceeding budget {max_cells}"
            ));
        }
        let mother = MotherGrid::generate_optimized_with(base_nxp, uniform_objective, orientation)?;
        let pentagons =
            certified_icosahedron_vertices(&mother.addresses).map_err(|e| e.to_string())?;
        let delivered_levels = vec![0usize; mother.mesh.vertex_count()];
        let target =
            TargetLevelField::from_active_voronoi_cells(&mother.mesh, delivered_levels.clone())?;
        let final_requirements =
            certify_final_cell_requirements_from_raster(raster, &mother.mesh, &target, 1).map_err(
                |e| format!("density_scvt level-0 requirement certification failed: {e:?}"),
            )?;
        let geometry = match crate::certify_geometry_with_contract(mother.mesh, angle_contract) {
            CertifiedMeshOutcome::GeometryCertified(g) => *g,
            other => {
                return Err(format!(
                    "density_scvt level-0 geometry certification failed: {other:?}"
                ))
            }
        };
        return Ok(DensityScvtMesh {
            geometry,
            pentagons,
            geometric_levels: delivered_levels.clone(),
            delivered_levels,
            final_requirements,
        });
    }

    let debug = std::env::var("EARTHMESH_DENSITY_SCVT_DEBUG").as_deref() == Ok("1");

    // Stage 1: Smooth continuous size field h*(x) (C^inf power-gradation).
    // Extend Multigrid + conformal Möbius up to contrast <= 300.0 (covering L6-L8),
    // keeping contrast <= 40.0 (L1-L5) unchanged and falling back to dyadic_crystal
    // for >300x contrast or tighter max_cells budgets.
    let raster_max_level = raster.levels().iter().copied().max().unwrap_or(0);
    let mut used_multigrid = false;
    let mut field_opt = None;
    let mut multigrid_err: Option<String> = None;
    let multigrid_attempt = if raster_max_level <= 9 {
        let mut f =
            SmoothSizeField::new(raster, base_nxp, base_nxp, 0.928, gradation_rings_per_level);
        let raw_predicted = f.predicted_cell_count();
        let contrast = f.contrast_ratio();
        if raw_predicted > max_cells {
            if contrast <= 40.0 {
                return Err(format!(
                    "density_scvt predicted {raw_predicted} cells, exceeding budget {max_cells}"
                ));
            }
            multigrid_err = Some(format!(
                "predicted {raw_predicted} cells exceeds budget {max_cells}"
            ));
            None
        } else {
            let attempt = if contrast <= 300.0 {
                match build_multigrid_scvt_mesh(
                    &mut f,
                    base_nxp,
                    angle_contract,
                    max_cells,
                    uniform_objective,
                    orientation,
                ) {
                    Ok(built) => Some(built),
                    Err(MultigridInitError::Fatal(err)) => {
                        return Err(format!("density_scvt multigrid fatal error: {err}"));
                    }
                    Err(MultigridInitError::Fallback(err)) => {
                        if debug {
                            eprintln!(
                                "[density_scvt] multigrid init fallback to dyadic_crystal: {err}"
                            );
                        }
                        multigrid_err = Some(err);
                        None
                    }
                }
            } else {
                None
            };
            field_opt = Some((f, raw_predicted));
            attempt
        }
    } else {
        None
    };

    let (mut mesh, ico_pentagons, sphere_radius, mut field) = if let Some((
        m,
        pents,
        n0,
        nxp_final,
        bg_scale,
    )) = multigrid_attempt
    {
        used_multigrid = true;
        let (f, raw_predicted) = field_opt.take().expect("multigrid field present");
        let sr = m.sphere_radius();
        if debug {
            let (lo, hi, out) = angle_stats(&m, 38.0, 82.0);
            let degs = degree_hist_str(&m);
            eprintln!(
                    "[density_scvt] after multigrid: V={} n0={n0} nxp_final={nxp_final} raw_pred={raw_predicted} cal_pred={} bg_scale={bg_scale:.4} ang=[{lo:.2},{hi:.2}] out={out} deg={degs}",
                    m.vertex_count(),
                    f.predicted_cell_count()
                );
        }
        (m, pents, sr, f)
    } else {
        let crystal_base_nxp =
            ((base_nxp as f64) * 1.07).ceil().max((base_nxp + 1) as f64) as usize;
        let mut f = SmoothSizeField::new_with_gradation_mult(
            raster,
            base_nxp,
            crystal_base_nxp,
            0.98,
            gradation_rings_per_level,
            5.4,
            20.0,
        );
        let with_mg_context = |crystal_err: String| -> String {
            match &multigrid_err {
                Some(mg_err) => {
                    format!("density_scvt failed: multigrid_init: {mg_err}; dyadic_crystal fallback: {crystal_err}")
                }
                None => crystal_err,
            }
        };
        let fb_raw_predicted = f.predicted_cell_count();
        if fb_raw_predicted > max_cells {
            return Err(with_mg_context(format!(
                "density_scvt predicted {fb_raw_predicted} cells, exceeding budget {max_cells}"
            )));
        }
        let mother =
            MotherGrid::generate_optimized_with(crystal_base_nxp, uniform_objective, orientation)
                .map_err(&with_mg_context)?;
        let pents = certified_icosahedron_vertices(&mother.addresses)
            .map_err(|e| with_mg_context(e.to_string()))?;
        let sr = mother.mesh.sphere_radius();
        let target_crystal = (0.96 * fb_raw_predicted as f64).round() as usize;
        let mut mesh_opt = None;
        let mut chosen_pents = pents;
        let mut last_err = None;
        let mut chosen_thresh = 0.66;
        for thresh in [0.66_f64, 0.72, 0.78, 0.85, 0.92, 0.985] {
            let mut cand_pents = pents;
            match refine_mesh_dyadic_crystal(
                &mother.mesh,
                &f,
                &mut cand_pents,
                chosen_level,
                angle_contract,
                sr,
                max_cells,
                thresh,
            ) {
                Ok(candidate) => {
                    let enough = candidate.vertex_count() >= target_crystal;
                    chosen_thresh = thresh;
                    chosen_pents = cand_pents;
                    mesh_opt = Some(candidate);
                    if enough {
                        break;
                    }
                }
                Err(err) => {
                    last_err = Some(err);
                    if mesh_opt.is_some() {
                        break;
                    }
                }
            }
        }
        let m = match mesh_opt {
            Some(m) => m,
            None => {
                return Err(with_mg_context(
                    last_err.unwrap_or_else(|| "density_scvt crystal init failed".into()),
                ))
            }
        };
        let bg_scale = f.calibrate_background_for_cell_count(m.vertex_count());
        if debug {
            let (lo, hi, out) = angle_stats(&m, 38.0, 82.0);
            let degs = degree_hist_str(&m);
            eprintln!(
                    "[density_scvt] after crystal: V={} crystal_nxp={crystal_base_nxp} thresh={chosen_thresh:.2} raw_pred={fb_raw_predicted} cal_pred={} bg_scale={bg_scale:.4} ang=[{lo:.2},{hi:.2}] out={out} deg={degs}",
                    m.vertex_count(),
                    f.predicted_cell_count()
                );
        }
        (m, chosen_pents, sr, f)
    };

    // Stage 3: Fixed-Delaunay angle-guarded L-BFGS SCVT (multigrid) or scaled Lloyd + L-BFGS (crystal).
    let angle_guard = hybrid_polish::internal_angle_guard(angle_contract);
    let soft_lo = (angle_guard.0 + 2.25).min(43.5);
    let soft_hi = (angle_guard.1 - 6.95).max(73.8);
    let soft_barrier = Some((soft_lo, soft_hi, 100.0));
    let n_verts = mesh.vertex_count();
    if used_multigrid {
        let fine_iters = if n_verts > 1_000_000 {
            140
        } else if n_verts > 400_000 {
            220
        } else if n_verts > 200_000 {
            360
        } else {
            680
        };
        optimize_scvt_lbfgs_ex(
            &mut mesh,
            &field,
            sphere_radius,
            0,
            fine_iters,
            ScvtOptConfig {
                beta: 1.0,
                quad_depth: 0,
                max_step_factor: 0.24,
                degree_bounded: true,
                forbid_flat_nucleation: false,
                nucleate_angle_sum_deg: 0.0,
                fixed_delaunay_guard: true,
                angle_guard_deg: Some(angle_guard),
                soft_angle_barrier: soft_barrier,
            },
        );
    } else {
        // Intermediate octaves are already relaxed inside refine_mesh_dyadic_crystal;
        // run L-BFGS directly (0 Lloyd warmup) so deep high-contrast levels never
        // nucleate slivers during unguarded Lloyd sweeps.
        let lbfgs_iters = if n_verts > 1_000_000 {
            120
        } else if n_verts > 400_000 {
            180
        } else if n_verts > 200_000 {
            240
        } else {
            280
        };
        optimize_scvt_lbfgs_ex(
            &mut mesh,
            &field,
            sphere_radius,
            0,
            lbfgs_iters,
            ScvtOptConfig {
                beta: 1.0,
                quad_depth: 0,
                max_step_factor: 0.24,
                degree_bounded: true,
                forbid_flat_nucleation: false,
                nucleate_angle_sum_deg: 0.0,
                fixed_delaunay_guard: false,
                angle_guard_deg: None,
                soft_angle_barrier: soft_barrier,
            },
        );
    }
    if debug {
        let (lo, hi, out) = angle_stats(&mesh, 38.0, 82.0);
        let degs = degree_hist_str(&mesh);
        eprintln!(
            "[density_scvt] after lbfgs:   V={} ang=[{lo:.2},{hi:.2}] out={out} deg={degs}",
            mesh.vertex_count()
        );
    }

    // Stage 4: Topology cleanup ({5, 6, 7}) & requirement coverage outer loop.
    cleanup_degrees(
        &mut mesh,
        &field,
        &ico_pentagons,
        sphere_radius,
        12,
        max_cells,
    );
    if !used_multigrid && count_triangles_outside(&mesh, angle_guard.0, angle_guard.1) > 0 {
        optimize_scvt_lbfgs_ex(
            &mut mesh,
            &field,
            sphere_radius,
            0,
            80,
            ScvtOptConfig {
                beta: 1.0,
                quad_depth: 0,
                max_step_factor: 0.24,
                degree_bounded: true,
                forbid_flat_nucleation: false,
                nucleate_angle_sum_deg: 0.0,
                fixed_delaunay_guard: true,
                angle_guard_deg: Some(angle_guard),
                soft_angle_barrier: Some((soft_lo, soft_hi, 120.0)),
            },
        );
    }
    if debug {
        let (lo, hi, out) = angle_stats(&mesh, 38.0, 82.0);
        let degs = degree_hist_str(&mesh);
        eprintln!(
            "[density_scvt] after cleanup: V={} ang=[{lo:.2},{hi:.2}] out={out} deg={degs}",
            mesh.vertex_count()
        );
    }

    // Stage 4 + 5a: Joint closure loop certifying both requirement coverage
    // and angle window on the exact same mesh state (no stale certificates).
    let mut pre_close_verts = mesh.vertices().to_vec();
    let final_window = AngleContract::for_id(angle_contract).final_delivery;
    let mut post_close_req = None;
    let mut last_req_err = String::new();
    for outer in 0..4 {
        pre_close_verts = mesh.vertices().to_vec();
        let _ = close_angle_window(&mut mesh, angle_contract, sphere_radius, 36);
        let mut delivered_levels = compute_delivered_levels(&mesh, field.a_base);
        let mut inner_ok = false;
        for pass in 0..6 {
            let target =
                TargetLevelField::from_active_voronoi_cells(&mesh, delivered_levels.clone())?;
            match certify_final_cell_requirements_from_raster(raster, &mesh, &target, 1) {
                Ok(_) => {
                    inner_ok = true;
                    break;
                }
                Err(FinalCellRequirementError::InvalidInput(msg)) => {
                    if debug {
                        eprintln!(
                            "[density_scvt] outer {outer} req pass {pass}: invalid input: {msg}"
                        );
                    }
                    last_req_err =
                        format!("density_scvt requirement certification invalid input: {msg}");
                    let _ = legalize_degree_bounded(&mut mesh, 16);
                    let _ = close_angle_window(&mut mesh, angle_contract, sphere_radius, 36);
                    delivered_levels = compute_delivered_levels(&mesh, field.a_base);
                    continue;
                }
                Err(err) => {
                    last_req_err = format!(
                        "density_scvt requirement certification failed (physical={}, balance={})",
                        err.physical_residuals(),
                        err.balance_residuals()
                    );
                    if debug {
                        eprintln!(
                            "[density_scvt] outer {outer} req pass {pass}: physical={}, balance={}",
                            err.physical_residuals(),
                            err.balance_residuals()
                        );
                    }
                    if err.physical_residuals() == 0 && err.balance_residuals() == 0 {
                        break;
                    }
                    let mut active_err = err;
                    let mut deficits =
                        deficit_pairs_from_error(&mesh, &delivered_levels, &active_err);
                    if !deficits.is_empty() && deficits.len() <= 48 {
                        let nudged = shrink_deficit_cells(
                            &mut mesh,
                            &deficits,
                            field.a_base,
                            angle_contract,
                            sphere_radius,
                        );
                        if nudged > 0 {
                            delivered_levels = compute_delivered_levels(&mesh, field.a_base);
                            let retry_target = TargetLevelField::from_active_voronoi_cells(
                                &mesh,
                                delivered_levels.clone(),
                            )?;
                            match certify_final_cell_requirements_from_raster(
                                raster,
                                &mesh,
                                &retry_target,
                                1,
                            ) {
                                Ok(_) => {
                                    inner_ok = true;
                                    break;
                                }
                                Err(err2) => {
                                    active_err = err2;
                                    deficits = deficit_pairs_from_error(
                                        &mesh,
                                        &delivered_levels,
                                        &active_err,
                                    );
                                }
                            }
                        }
                    }
                    let mut deficit_sites: Vec<usize> = deficits.iter().map(|&(s, _)| s).collect();
                    if deficit_sites.is_empty() && active_err.balance_residuals() > 0 {
                        deficit_sites =
                            balance_coarser_sites_from_error(&delivered_levels, &active_err);
                    }
                    let source_cells = witness_source_cells(&active_err);
                    if deficit_sites.is_empty() && source_cells.is_empty() {
                        break;
                    }
                    let tighten = raster_cells_for_deficit_sites(
                        &mesh,
                        &field,
                        &deficit_sites,
                        &source_cells,
                    );
                    field.tighten_cells(&tighten, 0.92);
                    let _bg = field.calibrate_background_for_cell_count(mesh.vertex_count());
                    optimize_scvt_lbfgs_ex(
                        &mut mesh,
                        &field,
                        sphere_radius,
                        0,
                        160,
                        ScvtOptConfig {
                            beta: 1.0,
                            quad_depth: 0,
                            max_step_factor: 0.24,
                            degree_bounded: true,
                            forbid_flat_nucleation: false,
                            nucleate_angle_sum_deg: 0.0,
                            fixed_delaunay_guard: true,
                            angle_guard_deg: Some(angle_guard),
                            soft_angle_barrier: soft_barrier,
                        },
                    );
                    cleanup_degrees(
                        &mut mesh,
                        &field,
                        &ico_pentagons,
                        sphere_radius,
                        8,
                        max_cells,
                    );
                    pre_close_verts = mesh.vertices().to_vec();
                    let _ = close_angle_window(&mut mesh, angle_contract, sphere_radius, 36);
                    delivered_levels = compute_delivered_levels(&mesh, field.a_base);
                }
            }
        }
        if !inner_ok && outer == 3 {
            return Err(last_req_err);
        }

        cleanup_degrees(
            &mut mesh,
            &field,
            &ico_pentagons,
            sphere_radius,
            12,
            max_cells,
        );
        let _remaining = close_angle_window(&mut mesh, angle_contract, sphere_radius, 36);
        let out_after = count_triangles_outside(
            &mesh,
            final_window.minimum_degrees,
            final_window.maximum_degrees,
        );
        let bad_deg = has_degree_outside_5_to_7(&mesh);
        if debug {
            let (lo, hi, out) = angle_stats(
                &mesh,
                final_window.minimum_degrees,
                final_window.maximum_degrees,
            );
            let degs = degree_hist_str(&mesh);
            eprintln!("[density_scvt] after close (outer {outer}): V={} ang=[{lo:.2},{hi:.2}] out={out} bad_deg={bad_deg} deg={degs}", mesh.vertex_count());
        }

        let post_levels = compute_delivered_levels(&mesh, field.a_base);
        let post_target = TargetLevelField::from_active_voronoi_cells(&mesh, post_levels.clone())?;
        match certify_final_cell_requirements_from_raster(raster, &mesh, &post_target, 1) {
            Ok(cert) if out_after == 0 && !bad_deg => {
                post_close_req = Some((post_levels, cert));
                break;
            }
            Ok(_) => {
                if out_after > 0 && !bad_deg {
                    let _ = close_angle_window(&mut mesh, angle_contract, sphere_radius, 72);
                    let out_after2 = count_triangles_outside(
                        &mesh,
                        final_window.minimum_degrees,
                        final_window.maximum_degrees,
                    );
                    let bad_deg2 = has_degree_outside_5_to_7(&mesh);
                    if out_after2 == 0 && !bad_deg2 {
                        let post_levels2 = compute_delivered_levels(&mesh, field.a_base);
                        let post_target2 = TargetLevelField::from_active_voronoi_cells(
                            &mesh,
                            post_levels2.clone(),
                        )?;
                        if let Ok(cert2) = certify_final_cell_requirements_from_raster(
                            raster,
                            &mesh,
                            &post_target2,
                            1,
                        ) {
                            post_close_req = Some((post_levels2, cert2));
                            break;
                        }
                    }
                    last_req_err = format!(
                        "density_scvt closure incomplete (triangles outside [{}, {}]: {out_after2}, degree outside 5..=7: {bad_deg2})",
                        final_window.minimum_degrees, final_window.maximum_degrees
                    );
                } else {
                    last_req_err = format!(
                        "density_scvt closure incomplete (triangles outside [{}, {}]: {out_after}, degree outside 5..=7: {bad_deg})",
                        final_window.minimum_degrees, final_window.maximum_degrees
                    );
                }
            }
            Err(err) => {
                last_req_err = format!(
                    "density_scvt post-close requirement certification failed (physical={}, balance={})",
                    err.physical_residuals(),
                    err.balance_residuals()
                );
                if debug {
                    eprintln!("[density_scvt] post-close req fail (outer {outer}): physical={}, balance={}", err.physical_residuals(), err.balance_residuals());
                }
                if out_after == 0
                    && !bad_deg
                    && err.physical_residuals() > 0
                    && err.physical_residuals() <= 64
                {
                    let deficits = deficit_pairs_from_error(&mesh, &post_levels, &err);
                    let nudged = shrink_deficit_cells(
                        &mut mesh,
                        &deficits,
                        field.a_base,
                        angle_contract,
                        sphere_radius,
                    );
                    if nudged > 0 {
                        let post_levels2 = compute_delivered_levels(&mesh, field.a_base);
                        let post_target2 = TargetLevelField::from_active_voronoi_cells(
                            &mesh,
                            post_levels2.clone(),
                        )?;
                        let still_ok = count_triangles_outside(
                            &mesh,
                            final_window.minimum_degrees,
                            final_window.maximum_degrees,
                        ) == 0
                            && !has_degree_outside_5_to_7(&mesh);
                        if still_ok {
                            if let Ok(cert) = certify_final_cell_requirements_from_raster(
                                raster,
                                &mesh,
                                &post_target2,
                                1,
                            ) {
                                if debug {
                                    eprintln!(
                                        "[density_scvt] post-close shrink CLOSED outer {outer} (nudged={nudged})"
                                    );
                                }
                                post_close_req = Some((post_levels2, cert));
                                break;
                            }
                        }
                    }
                }
                // Tighten exact overlapping deficit cells (or coarser side of balance witnesses) and re-balance.
                let deficits = deficit_pairs_from_error(&mesh, &post_levels, &err);
                let mut deficit_sites: Vec<usize> = deficits.iter().map(|&(s, _)| s).collect();
                if err.balance_residuals() > 0 {
                    deficit_sites.extend(balance_coarser_sites_from_error(&post_levels, &err));
                }
                let source_cells = witness_source_cells(&err);
                if !deficit_sites.is_empty() || !source_cells.is_empty() {
                    let tighten = raster_cells_for_deficit_sites(
                        &mesh,
                        &field,
                        &deficit_sites,
                        &source_cells,
                    );
                    field.tighten_cells(&tighten, 0.92);
                    let _bg = field.calibrate_background_for_cell_count(mesh.vertex_count());
                }
            }
        }
    }
    let Some((pre_polish_levels, post_close_req)) = post_close_req else {
        return Err(last_req_err);
    };

    // Stage 5b: Guard per-cell Voronoi areas so scale-normalized Hybrid HR95 + SCVT
    // and dual CV/AR/CVT outlier polish preserve exact requirement & balance compliance.
    let area_bounds = compute_polish_area_bounds(
        &mesh,
        raster,
        &pre_polish_levels,
        post_close_req.required_levels(),
        field.a_base,
    );
    let pre_polish_snapshot = mesh.clone();
    if used_multigrid {
        let close_halo = touched_halo_mask(&mesh, &pre_close_verts, sphere_radius, 6);
        if let Some(ref mask) = close_halo {
            hybrid_hr95_scvt_polish(
                &mut mesh,
                &field,
                angle_contract,
                sphere_radius,
                20,
                &area_bounds,
                PolishOpts {
                    hr_weight: 0.0,
                    strict_ring_guards: false,
                },
                Some(mask),
            );
        }
        polish_dual_cv_ar_and_cvt_outliers(
            &mut mesh,
            angle_contract,
            sphere_radius,
            28,
            0.0100,
            &area_bounds,
        );
        let polish_halo = touched_halo_mask(&mesh, &pre_close_verts, sphere_radius, 8);
        if let Some(ref mask) = polish_halo {
            hybrid_hr95_scvt_polish(
                &mut mesh,
                &field,
                angle_contract,
                sphere_radius,
                24,
                &area_bounds,
                PolishOpts {
                    hr_weight: 0.0,
                    strict_ring_guards: true,
                },
                Some(mask),
            );
        }
        polish_voronoi_laplacian_outliers(
            &mut mesh,
            angle_contract,
            sphere_radius,
            14,
            0.0172,
            &area_bounds,
        );
    } else {
        optimize_scvt_lbfgs_ex(
            &mut mesh,
            &field,
            sphere_radius,
            0,
            40,
            ScvtOptConfig {
                beta: 1.0,
                quad_depth: 0,
                max_step_factor: 0.20,
                degree_bounded: true,
                forbid_flat_nucleation: false,
                nucleate_angle_sum_deg: 0.0,
                fixed_delaunay_guard: true,
                angle_guard_deg: Some(angle_guard),
                soft_angle_barrier: soft_barrier,
            },
        );
        hybrid_hr95_scvt_polish(
            &mut mesh,
            &field,
            angle_contract,
            sphere_radius,
            20,
            &area_bounds,
            PolishOpts {
                hr_weight: 0.015,
                strict_ring_guards: false,
            },
            None,
        );
        polish_dual_cv_ar_and_cvt_outliers(
            &mut mesh,
            angle_contract,
            sphere_radius,
            18,
            0.018,
            &area_bounds,
        );
        let polish_halo = touched_halo_mask(&mesh, &pre_close_verts, sphere_radius, 6);
        if let Some(ref mask) = polish_halo {
            hybrid_hr95_scvt_polish(
                &mut mesh,
                &field,
                angle_contract,
                sphere_radius,
                12,
                &area_bounds,
                PolishOpts {
                    hr_weight: 0.0,
                    strict_ring_guards: true,
                },
                Some(mask),
            );
        }
        polish_voronoi_laplacian_outliers(
            &mut mesh,
            angle_contract,
            sphere_radius,
            10,
            0.020,
            &area_bounds,
        );
    }
    polish_severe_dual_cv_outliers(&mut mesh, angle_contract, sphere_radius, &area_bounds);

    // Final hard gates: if polish nudged any cell below its required level or
    // outside the angle contract, fall back to pre_polish_snapshot paired with
    // its EXACT matching post_close_req certificate.
    let polished_levels = compute_delivered_levels(&mesh, field.a_base);
    let polished_result =
        TargetLevelField::from_active_voronoi_cells(&mesh, polished_levels.clone())
            .ok()
            .and_then(|target| {
                certify_final_cell_requirements_from_raster(raster, &mesh, &target, 1).ok()
            })
            .and_then(|req| {
                match crate::certify_geometry_with_contract(mesh.clone(), angle_contract) {
                    CertifiedMeshOutcome::GeometryCertified(g) => Some((*g, polished_levels, req)),
                    _ => None,
                }
            });

    let (geometry, mut final_levels, mut final_req) = if let Some(ok) = polished_result {
        if debug {
            let (lo, hi, out) = angle_stats(
                ok.0.primal(),
                final_window.minimum_degrees,
                final_window.maximum_degrees,
            );
            let degs = degree_hist_str(ok.0.primal());
            eprintln!("[density_scvt] after polish:  ACCEPTED V={} ang=[{lo:.2},{hi:.2}] out={out} deg={degs}", ok.0.primal().vertex_count());
        }
        ok
    } else {
        if debug {
            let (lo, hi, out) = angle_stats(
                &mesh,
                final_window.minimum_degrees,
                final_window.maximum_degrees,
            );
            let degs = degree_hist_str(&mesh);
            eprintln!("[density_scvt] after polish:  ROLLED_BACK V={} ang=[{lo:.2},{hi:.2}] out={out} deg={degs}", mesh.vertex_count());
        }
        let geometry =
            match crate::certify_geometry_with_contract(pre_polish_snapshot, angle_contract) {
                CertifiedMeshOutcome::GeometryCertified(g) => *g,
                other => {
                    return Err(format!(
                        "density_scvt final geometry certification failed: {other:?}"
                    ))
                }
            };
        (geometry, pre_polish_levels, post_close_req)
    };

    // Preserve area-measured geometric levels before suppressing unrequired
    // isolated refined peaks for display/quality-warning cleanliness.
    let geometric_levels = final_levels.clone();
    let mut candidate_levels = final_levels.clone();
    let suppressed = suppress_isolated_refined_peaks(
        geometry.primal(),
        &mut candidate_levels,
        final_req.required_levels(),
    );
    if suppressed > 0 {
        if let Ok(target) =
            TargetLevelField::from_active_voronoi_cells(geometry.primal(), candidate_levels.clone())
        {
            if let Ok(new_req) =
                certify_final_cell_requirements_from_raster(raster, geometry.primal(), &target, 1)
            {
                final_levels = candidate_levels;
                final_req = new_req;
                if debug {
                    eprintln!("[density_scvt] suppressed {suppressed} unrequired isolated refined peak(s)");
                }
            }
        }
    }

    let pentagons = select_twelve_pentagons(geometry.primal(), &ico_pentagons)?;
    Ok(DensityScvtMesh {
        geometry,
        pentagons,
        delivered_levels: final_levels,
        geometric_levels,
        final_requirements: final_req,
    })
}

fn suppress_isolated_refined_peaks(
    mesh: &MeshState,
    delivered_levels: &mut [usize],
    required_levels: &[usize],
) -> usize {
    let n = delivered_levels.len();
    if n == 0 || required_levels.len() != n {
        return 0;
    }
    let mut slot_to_idx = vec![usize::MAX; mesh.vertices().len()];
    for (idx, slot) in mesh.active_vertex_slots().enumerate() {
        slot_to_idx[slot] = idx;
    }
    let mut adj: Vec<Vec<usize>> = vec![Vec::with_capacity(6); n];
    for t in mesh.active_triangle_slots() {
        let [a, b, c] = mesh.triangles()[t];
        let (ia, ib, ic) = (slot_to_idx[a], slot_to_idx[b], slot_to_idx[c]);
        if ia == usize::MAX || ib == usize::MAX || ic == usize::MAX {
            continue;
        }
        adj[ia].push(ib);
        adj[ia].push(ic);
        adj[ib].push(ia);
        adj[ib].push(ic);
        adj[ic].push(ia);
        adj[ic].push(ib);
    }
    for nbs in &mut adj {
        nbs.sort_unstable();
        nbs.dedup();
    }

    let mut total = 0usize;
    loop {
        let mut changed = false;
        for idx in 0..n {
            let lvl = delivered_levels[idx];
            if lvl == 0 || adj[idx].is_empty() {
                continue;
            }
            let max_nb = adj[idx]
                .iter()
                .map(|&nb| delivered_levels[nb])
                .max()
                .unwrap_or(0);
            if max_nb < lvl && required_levels[idx] <= max_nb {
                delivered_levels[idx] = max_nb;
                total += 1;
                changed = true;
            }
        }
        if !changed {
            break;
        }
    }
    total
}

fn compute_delivered_levels(mesh: &MeshState, a_base: f64) -> Vec<usize> {
    let areas = dual_areas(mesh);
    mesh.active_vertex_slots()
        .map(|v| {
            let a = areas[v];
            if !a.is_finite() || a <= 0.0 {
                return 0;
            }
            let level = (0.5 * (a_base / a).log2() + 1.0e-9).floor();
            if !level.is_finite() || level < 0.0 {
                0
            } else {
                level as usize
            }
        })
        .collect()
}

/// Per-vertex dual-area bounds preserving requirement coverage and 1-level
/// balance during fixed-topology polish.
pub(crate) struct AreaBounds {
    pub(crate) min_area: Vec<f64>,
    pub(crate) max_area: Vec<f64>,
}

impl AreaBounds {
    #[inline]
    pub(crate) fn is_constrained(&self, v: usize) -> bool {
        self.max_area[v].is_finite() || self.min_area[v] > 0.0
    }
}

fn compute_polish_area_bounds(
    mesh: &MeshState,
    raster: &RasterLevelField,
    pre_polish_levels: &[usize],
    exact_req_levels: &[usize],
    a_base: f64,
) -> AreaBounds {
    let orig_areas = dual_areas(mesh);
    let (nlon, nlat) = (raster.nlon(), raster.nlat());
    let levels = raster.levels();
    let sample_level = |p: P| -> usize {
        let lat = p[2].clamp(-1.0, 1.0).asin().to_degrees();
        let lon = p[1].atan2(p[0]).to_degrees();
        let j = (((lat + 90.0) / 180.0 * nlat as f64).floor().max(0.0) as usize).min(nlat - 1);
        let i = (((lon + 180.0) / 360.0 * nlon as f64).floor()).rem_euclid(nlon as f64) as usize;
        levels[j * nlon + i.min(nlon - 1)]
    };
    let seeds = site_seeds(mesh);
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    let mut pre_level_by_slot = vec![0usize; verts.len()];
    let mut exact_req_by_slot = vec![0usize; verts.len()];
    for (slot, (&lvl, &req)) in mesh
        .active_vertex_slots()
        .zip(pre_polish_levels.iter().zip(exact_req_levels.iter()))
    {
        pre_level_by_slot[slot] = lvl;
        exact_req_by_slot[slot] = req;
    }

    let mut min_area = vec![0.0_f64; verts.len()];
    let mut max_area = vec![f64::INFINITY; verts.len()];

    for site in mesh.active_vertex_slots() {
        let Some(p) = unit_xyz(verts[site]) else {
            continue;
        };
        let mut max_req = sample_level(p).max(exact_req_by_slot[site]);
        let mut max_nb_pre = pre_level_by_slot[site];
        let mut min_nb_pre = pre_level_by_slot[site];
        let seed = seeds[site];
        if seed != usize::MAX {
            if let Ok(fan) = mesh.triangle_fan_from(site, seed) {
                for &t in &fan {
                    let [a, b, c] = tris[t];
                    if let (Some(pa), Some(pb), Some(pc)) =
                        (unit_xyz(verts[a]), unit_xyz(verts[b]), unit_xyz(verts[c]))
                    {
                        if let Some(cc) = triangle_circumcenter_unit(pa, pb, pc) {
                            max_req = max_req.max(sample_level(cc));
                            if let Some(mid) = normalize_p(add_p(p, cc)) {
                                max_req = max_req.max(sample_level(mid));
                            }
                        }
                    }
                    for &nb in &[a, b, c] {
                        if nb == site {
                            continue;
                        }
                        max_nb_pre = max_nb_pre.max(pre_level_by_slot[nb]);
                        min_nb_pre = min_nb_pre.min(pre_level_by_slot[nb]);
                        if let Some(pn) = unit_xyz(verts[nb]) {
                            max_req = max_req.max(sample_level(pn));
                        }
                        let nb_seed = seeds[nb];
                        if nb_seed != usize::MAX {
                            if let Ok(nb_fan) = mesh.triangle_fan_from(nb, nb_seed) {
                                for &nt in &nb_fan {
                                    let [na, nb_v, nc] = tris[nt];
                                    if let (Some(pna), Some(pnb), Some(pnc)) = (
                                        unit_xyz(verts[na]),
                                        unit_xyz(verts[nb_v]),
                                        unit_xyz(verts[nc]),
                                    ) {
                                        if let Some(ncc) = triangle_circumcenter_unit(pna, pnb, pnc)
                                        {
                                            max_req = max_req.max(sample_level(ncc));
                                        }
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }

        let min_keep_level = max_req.max(max_nb_pre.saturating_sub(1));
        if min_keep_level > 0 {
            let cap = 0.9985 * a_base * 4.0_f64.powi(-(min_keep_level as i32));
            max_area[site] = cap.max(orig_areas[site]);
        }
        if min_nb_pre < pre_level_by_slot[site] {
            let floor = 1.0015 * a_base * 4.0_f64.powi(-((pre_level_by_slot[site] + 1) as i32));
            min_area[site] = floor.min(orig_areas[site]);
        }
    }

    AreaBounds { min_area, max_area }
}

fn deficit_pairs_from_error(
    mesh: &MeshState,
    delivered_levels: &[usize],
    err: &FinalCellRequirementError,
) -> Vec<(usize, usize)> {
    match err {
        FinalCellRequirementError::Residuals(report) => mesh
            .active_vertex_slots()
            .zip(delivered_levels.iter().copied())
            .zip(report.required_levels().iter().copied())
            .filter_map(|((site, del), req)| (del < req).then_some((site, req)))
            .collect(),
        FinalCellRequirementError::InvalidInput(_) => Vec::new(),
    }
}

fn balance_coarser_sites_from_error(
    delivered_levels: &[usize],
    err: &FinalCellRequirementError,
) -> Vec<usize> {
    let mut out = BTreeSet::new();
    for w in err.witnesses() {
        if w.kind == "balance" {
            if let (Some(nb_cell), Some(nb_site)) = (w.neighbour_cell, w.neighbour_site) {
                let dl = delivered_levels.get(w.target_cell).copied().unwrap_or(0);
                let dr = delivered_levels.get(nb_cell).copied().unwrap_or(0);
                out.insert(if dl < dr { w.target_site } else { nb_site });
            }
        }
    }
    out.into_iter().collect()
}

fn witness_source_cells(err: &FinalCellRequirementError) -> Vec<usize> {
    let mut out = BTreeSet::new();
    for w in err.witnesses() {
        if let Some(src) = w.source_cell {
            out.insert(src);
        }
    }
    out.into_iter().collect()
}

/// Select 12 live degree-5 vertices (preferring the original icosahedral
/// pentagons when still alive with degree 5, then nearest remaining deg-5).
pub(crate) fn select_twelve_pentagons(
    mesh: &MeshState,
    ico_pentagons: &[usize; 12],
) -> Result<[usize; 12], String> {
    let degs = vertex_degrees(mesh);
    let mut chosen = Vec::with_capacity(12);
    let mut used = BTreeSet::new();

    for &p in ico_pentagons {
        if mesh.is_vertex_live(p) && degs[p] == 5 && used.insert(p) {
            chosen.push(p);
        }
    }
    if chosen.len() < 12 {
        for v in mesh.active_vertex_slots() {
            if degs[v] == 5 && used.insert(v) {
                chosen.push(v);
                if chosen.len() == 12 {
                    break;
                }
            }
        }
    }
    chosen
        .try_into()
        .map_err(|v: Vec<usize>| format!("density_scvt expected 12 pentagons, found {}", v.len()))
}

// ---------------------------------------------------------------------------
// Shared geometry & topology helpers
// ---------------------------------------------------------------------------

#[inline]
pub(crate) fn dot_p(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

#[inline]
pub(crate) fn cross_p(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

#[inline]
pub(crate) fn sub_p(a: P, b: P) -> P {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}

#[inline]
pub(crate) fn add_p(a: P, b: P) -> P {
    [a[0] + b[0], a[1] + b[1], a[2] + b[2]]
}

#[inline]
pub(crate) fn scale_p(a: P, s: f64) -> P {
    [a[0] * s, a[1] * s, a[2] * s]
}

#[inline]
pub(crate) fn mag_p(a: P) -> f64 {
    dot_p(a, a).sqrt()
}

#[inline]
pub(crate) fn normalize_p(a: P) -> Option<P> {
    let n = mag_p(a);
    (n.is_finite() && n > 1.0e-15).then(|| [a[0] / n, a[1] / n, a[2] / n])
}

#[inline]
pub(crate) fn unit_xyz(p: CartesianPoint) -> Option<P> {
    normalize_p([p.x, p.y, p.z])
}

#[inline]
pub(crate) fn project_tangent(v: P, n: P) -> P {
    sub_p(v, scale_p(n, dot_p(v, n)))
}

#[inline]
pub(crate) fn arc_unit(a: P, b: P) -> f64 {
    let d = sub_p(a, b);
    2.0 * (0.5 * mag_p(d)).min(1.0).asin()
}

#[inline]
pub(crate) fn triangle_circumcenter_unit(a: P, b: P, c: P) -> Option<P> {
    let n = cross_p(sub_p(b, a), sub_p(c, a));
    let mut u = normalize_p(n)?;
    if dot_p(u, add_p(add_p(a, b), c)) < 0.0 {
        u = scale_p(u, -1.0);
    }
    Some(u)
}

/// Deterministic chunked dot product over `P` slices.
/// Minimum active site count before geometry-heavy loops fan out across Rayon.
pub(crate) const PAR_HEAVY_THRESHOLD: usize = 8_192;
/// Minimum vector length before memory-bound elementwise sweeps fan out across Rayon.
pub(crate) const PAR_VEC_THRESHOLD: usize = 65_536;

pub(crate) fn vdot_p(a: &[P], b: &[P]) -> f64 {
    if a.len() < PAR_VEC_THRESHOLD {
        a.chunks(4096)
            .zip(b.chunks(4096))
            .map(|(x, y)| {
                x.iter()
                    .zip(y.iter())
                    .map(|(&p, &q)| dot_p(p, q))
                    .sum::<f64>()
            })
            .sum()
    } else {
        a.par_chunks(4096)
            .zip(b.par_chunks(4096))
            .map(|(x, y)| {
                x.iter()
                    .zip(y.iter())
                    .map(|(&p, &q)| dot_p(p, q))
                    .sum::<f64>()
            })
            .collect::<Vec<_>>()
            .into_iter()
            .sum()
    }
}

/// One-pass `O(F)` seed triangle per vertex slot.
pub(crate) fn site_seeds(mesh: &MeshState) -> Vec<usize> {
    let mut seeds = vec![usize::MAX; mesh.vertices().len()];
    for t in mesh.active_triangle_slots() {
        for &v in &mesh.triangles()[t] {
            if seeds[v] == usize::MAX {
                seeds[v] = t;
            }
        }
    }
    seeds
}

/// One-pass `O(F)` degree per vertex slot.
pub(crate) fn vertex_degrees(mesh: &MeshState) -> Vec<usize> {
    let mut deg = vec![0usize; mesh.vertices().len()];
    for t in mesh.active_triangle_slots() {
        for &v in &mesh.triangles()[t] {
            deg[v] += 1;
        }
    }
    deg
}

/// Returns true if any active vertex has degree outside `5..=7`.
pub(crate) fn has_degree_outside_5_to_7(mesh: &MeshState) -> bool {
    let degs = vertex_degrees(mesh);
    mesh.active_vertex_slots()
        .any(|v| !(5..=7).contains(&degs[v]))
}

/// Sweep the mesh and flip illegal Delaunay edges while staying in `{5, 6, 7}`.
/// Non-nucleating flips (glide / annihilation) are always permitted; nucleating
/// flips (creating a new heptagon) are permitted only when the opposing angle sum
/// reaches `nucleate_angle_sum_deg`.
pub(crate) fn legalize_stress_relief(
    mesh: &mut MeshState,
    max_sweeps: usize,
    nucleate_angle_sum_deg: f64,
) -> usize {
    let mut total = 0usize;
    let mut seed = BTreeSet::new();
    for _ in 0..max_sweeps {
        seed.clear();
        for t in mesh.active_triangle_slots() {
            for corner in 0..3 {
                let nb = mesh.neighbours()[t][corner];
                if nb != 0 && t < nb && matches!(mesh.edge_is_illegal(t, corner), Ok(true)) {
                    seed.insert(t);
                }
            }
        }
        if seed.is_empty() {
            break;
        }
        let Ok(flips) = mesh.legalize_around_if(&seed, |m, t, corner| {
            let tri_a = m.triangles()[t];
            let nb = m.neighbours()[t][corner];
            if !m.is_triangle_live(nb) || nb == t {
                return false;
            }
            let tri_b = m.triangles()[nb];
            let v_opp_a = tri_a[corner];
            let e0 = tri_a[(corner + 1) % 3];
            let e1 = tri_a[(corner + 2) % 3];
            let Some(pos_b) = tri_b.iter().position(|&x| x != e0 && x != e1) else {
                return false;
            };
            let v_opp_b = tri_b[pos_b];
            let deg_e0 = m.triangle_fan_from(e0, t).map(|f| f.len()).unwrap_or(0);
            let deg_e1 = m.triangle_fan_from(e1, t).map(|f| f.len()).unwrap_or(0);
            let deg_opp_a = m
                .triangle_fan_from(v_opp_a, t)
                .map(|f| f.len())
                .unwrap_or(0);
            let deg_opp_b = m
                .triangle_fan_from(v_opp_b, nb)
                .map(|f| f.len())
                .unwrap_or(0);
            if !(deg_e0 >= 6 && deg_e1 >= 6 && deg_opp_a <= 6 && deg_opp_b <= 6) {
                return false;
            }
            let h_before = usize::from(deg_e0 == 7) + usize::from(deg_e1 == 7);
            let h_after = usize::from(deg_opp_a == 6) + usize::from(deg_opp_b == 6);
            if h_after <= h_before {
                return true;
            }
            let verts = m.vertices();
            let (Some(angs_a), Some(angs_b)) = (
                crate::certificate::spherical_triangle_angles([
                    verts[tri_a[0]],
                    verts[tri_a[1]],
                    verts[tri_a[2]],
                ]),
                crate::certificate::spherical_triangle_angles([
                    verts[tri_b[0]],
                    verts[tri_b[1]],
                    verts[tri_b[2]],
                ]),
            ) else {
                return false;
            };
            angs_a[corner] + angs_b[pos_b] >= nucleate_angle_sum_deg
        }) else {
            break;
        };
        total += flips;
        if flips == 0 {
            break;
        }
    }
    total
}

/// Sweep the mesh and flip illegal Delaunay edges while refusing any flip that
/// would push a vertex degree outside `{5, 6, 7}`.
pub(crate) fn legalize_degree_bounded(mesh: &mut MeshState, max_sweeps: usize) -> usize {
    let mut total = 0usize;
    let mut seed = BTreeSet::new();
    for _ in 0..max_sweeps {
        seed.clear();
        for t in mesh.active_triangle_slots() {
            for corner in 0..3 {
                let nb = mesh.neighbours()[t][corner];
                if nb != 0 && t < nb && matches!(mesh.edge_is_illegal(t, corner), Ok(true)) {
                    seed.insert(t);
                }
            }
        }
        if seed.is_empty() {
            break;
        }
        let Ok(flips) = mesh.legalize_around_if(&seed, |m, t, corner| {
            let tri_a = m.triangles()[t];
            let nb = m.neighbours()[t][corner];
            if !m.is_triangle_live(nb) || nb == t {
                return false;
            }
            let v_opp_a = tri_a[corner];
            let e0 = tri_a[(corner + 1) % 3];
            let e1 = tri_a[(corner + 2) % 3];
            let Some(v_opp_b) = m.triangles()[nb]
                .iter()
                .copied()
                .find(|&x| x != e0 && x != e1)
            else {
                return false;
            };
            let deg_e0 = m.triangle_fan_from(e0, t).map(|f| f.len()).unwrap_or(0);
            let deg_e1 = m.triangle_fan_from(e1, t).map(|f| f.len()).unwrap_or(0);
            let deg_opp_a = m
                .triangle_fan_from(v_opp_a, t)
                .map(|f| f.len())
                .unwrap_or(0);
            let deg_opp_b = m
                .triangle_fan_from(v_opp_b, nb)
                .map(|f| f.len())
                .unwrap_or(0);
            deg_e0 >= 6 && deg_e1 >= 6 && deg_opp_a <= 6 && deg_opp_b <= 6
        }) else {
            break;
        };
        total += flips;
        if flips == 0 {
            break;
        }
    }
    total
}

/// Sweep the mesh and flip illegal Delaunay edges while staying in `{5, 6, 7}`.
/// Always permits glide and annihilation flips (`h_after <= h_before`) and
/// transition-zone nucleation, while forbidding new `6-6 -> 5-7` nucleation
/// inside dead-flat regions (`h <= h_lo_flat` or `h >= h_hi_flat`) unless the
/// opposing angle sum reaches `195°` (emergency Delaunay safeguard).
pub(crate) fn legalize_degree_bounded_guarded(
    mesh: &mut MeshState,
    field: &SmoothSizeField,
    h_lo_flat: f64,
    h_hi_flat: f64,
    max_sweeps: usize,
) -> usize {
    let mut total = 0usize;
    let mut seed = BTreeSet::new();
    for _ in 0..max_sweeps {
        seed.clear();
        for t in mesh.active_triangle_slots() {
            for corner in 0..3 {
                let nb = mesh.neighbours()[t][corner];
                if nb != 0 && t < nb && matches!(mesh.edge_is_illegal(t, corner), Ok(true)) {
                    seed.insert(t);
                }
            }
        }
        if seed.is_empty() {
            break;
        }
        let Ok(flips) = mesh.legalize_around_if(&seed, |m, t, corner| {
            let tri_a = m.triangles()[t];
            let nb = m.neighbours()[t][corner];
            if !m.is_triangle_live(nb) || nb == t {
                return false;
            }
            let tri_b = m.triangles()[nb];
            let v_opp_a = tri_a[corner];
            let e0 = tri_a[(corner + 1) % 3];
            let e1 = tri_a[(corner + 2) % 3];
            let Some(pos_b) = tri_b.iter().position(|&x| x != e0 && x != e1) else {
                return false;
            };
            let v_opp_b = tri_b[pos_b];
            let deg_e0 = m.triangle_fan_from(e0, t).map(|f| f.len()).unwrap_or(0);
            let deg_e1 = m.triangle_fan_from(e1, t).map(|f| f.len()).unwrap_or(0);
            let deg_opp_a = m
                .triangle_fan_from(v_opp_a, t)
                .map(|f| f.len())
                .unwrap_or(0);
            let deg_opp_b = m
                .triangle_fan_from(v_opp_b, nb)
                .map(|f| f.len())
                .unwrap_or(0);
            if !(deg_e0 >= 6 && deg_e1 >= 6 && deg_opp_a <= 6 && deg_opp_b <= 6) {
                return false;
            }
            let h_before = usize::from(deg_e0 == 7) + usize::from(deg_e1 == 7);
            let h_after = usize::from(deg_opp_a == 6) + usize::from(deg_opp_b == 6);
            if h_after <= h_before {
                return true;
            }
            let verts = m.vertices();
            if let (Some(p0), Some(p1)) = (unit_xyz(verts[e0]), unit_xyz(verts[e1])) {
                if let Some(mid) = normalize_p(add_p(p0, p1)) {
                    let h_mid = field.h_at(mid);
                    if h_mid > h_lo_flat && h_mid < h_hi_flat {
                        return true;
                    }
                }
            }
            let (Some(angs_a), Some(angs_b)) = (
                crate::certificate::spherical_triangle_angles([
                    verts[tri_a[0]],
                    verts[tri_a[1]],
                    verts[tri_a[2]],
                ]),
                crate::certificate::spherical_triangle_angles([
                    verts[tri_b[0]],
                    verts[tri_b[1]],
                    verts[tri_b[2]],
                ]),
            ) else {
                return false;
            };
            angs_a[corner] + angs_b[pos_b] >= 195.0
        }) else {
            break;
        };
        total += flips;
        if flips == 0 {
            break;
        }
    }
    total
}

/// Sweep the mesh and flip illegal Delaunay edges up to `max_sweeps` passes.
pub(crate) fn legalize_all_illegal_edges(mesh: &mut MeshState, max_sweeps: usize) -> usize {
    let mut total = 0usize;
    let mut seed = BTreeSet::new();
    for _ in 0..max_sweeps {
        seed.clear();
        for t in mesh.active_triangle_slots() {
            for corner in 0..3 {
                let nb = mesh.neighbours()[t][corner];
                if nb != 0 && t < nb && matches!(mesh.edge_is_illegal(t, corner), Ok(true)) {
                    seed.insert(t);
                }
            }
        }
        if seed.is_empty() {
            break;
        }
        let Ok(flips) = mesh.legalize_around(&seed) else {
            break;
        };
        total += flips;
        if flips == 0 {
            break;
        }
    }
    total
}

#[cfg(test)]
mod tests;

fn angle_stats(mesh: &MeshState, lo_w: f64, hi_w: f64) -> (f64, f64, usize) {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    let mut out = 0usize;
    let verts = mesh.vertices();
    for t in mesh.active_triangle_slots() {
        let tri = mesh.triangles()[t];
        let pts = [verts[tri[0]], verts[tri[1]], verts[tri[2]]];
        if let Some(a) = crate::certificate::spherical_triangle_angles(pts) {
            let tlo = a[0].min(a[1]).min(a[2]);
            let thi = a[0].max(a[1]).max(a[2]);
            lo = lo.min(tlo);
            hi = hi.max(thi);
            if tlo < lo_w || thi > hi_w {
                out += 1;
            }
        } else {
            out += 1;
        }
    }
    (lo, hi, out)
}

fn degree_hist_str(mesh: &MeshState) -> String {
    let degs = vertex_degrees(mesh);
    let mut hist = std::collections::BTreeMap::<usize, usize>::new();
    for v in mesh.active_vertex_slots() {
        *hist.entry(degs[v]).or_insert(0) += 1;
    }
    format!("{hist:?}")
}
