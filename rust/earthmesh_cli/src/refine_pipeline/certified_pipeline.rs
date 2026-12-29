//! CMRC's own pipeline: build the certified mother grid, coarsen it against
//! the requirement plan, publish the domain or MPAS delivery.
//!
//! Moved out of `global_source.rs` unchanged (layering step 6a). It still runs
//! as its own pipeline -- dispatched before the shared source-mesh setup --
//! and delivering through the shared result is step 6b.

use crate::atomic_output::publish_artifacts;
use crate::certified_options::{
    read_certified_merge_options, CertifiedDelivery, CertifiedMergeOptions, CertifiedMode,
    CertifiedRunOptions, DualRepairMode,
};
use crate::gridfile_mesh_from_one_based_state;
use crate::mkgrd_run_types::CertifiedRunRecord;
use crate::native_grid_refinement_requested;
use crate::read_method_c_calculated_refinement_regions;
use crate::read_method_c_domain_region;
use crate::read_method_c_specified_refinement_regions;
use crate::GridRegion;
use crate::GridfileMetadataSlices;
use crate::RefinePipelineRunReport;
use rayon::prelude::*;
use std::collections::BTreeSet;
use std::fs;
use std::io::{self, BufWriter, Write};
use std::path::{Path, PathBuf};
use std::time::Instant;

use earthmesh_core::{EarthmeshConfig, RefineConfig};
use earthmesh_mesh::{MeshState, RefinementRegion};

use earthmesh_refine_certified::construction::{
    build_certified_construction, certified_outcome_error, cmrc_timing_enabled, log_cmrc_phase,
    CertifiedConstruction, LocalUpdateDecision, RegionPublication,
};

use super::global_source::*;

/// What a regional publication covers, for the certificate and the manifest.
fn region_publication_json(region: &RegionPublication) -> serde_json::Value {
    // A region that reaches round the sphere settles nothing and is closed.
    let closed = region.settled_base_faces == 0;
    serde_json::json!({
        "scope": if closed { "built_region_closed_sphere" } else { "built_region_open_mesh" },
        "outer_boundary_sites": region.outer_sites,
        "certified_cells": region.certified_cells,
        "built_finest_mother_cells": region.built_cells,
        "whole_finest_mother_cells": region.whole_cells,
        "base_subdivision": region.base_subdivision,
        "delivered_base_faces": region.delivered_base_faces,
        "region_base_faces": region.region_base_faces,
        "frame_base_faces": region.frame_base_faces,
        "settled_base_faces": region.settled_base_faces,
        "settled_by_construction": if closed { "nothing: the built region is the sphere" } else { "outside the outer boundary: never built, the base mother there" },
    })
}

pub(super) fn certified_gridfile_refine_levels(
    mesh: &crate::UnstructuredMesh,
    delivered_levels: &[usize],
) -> io::Result<(Vec<i32>, Vec<i32>)> {
    let w_has_placeholders =
        crate::unstructured_mesh_support::mesh_w_has_two_placeholder_rows(mesh);
    let mut source_levels = delivered_levels.iter().copied();
    let mut w_levels = vec![0; mesh.w_points.len()];
    for (row, level) in w_levels.iter_mut().enumerate() {
        let Some(id) =
            crate::unstructured_mesh_support::mesh_canonical_id_for_row(row, w_has_placeholders)
        else {
            continue;
        };
        if id <= 1 {
            continue;
        }
        *level = i32::try_from(source_levels.next().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "CMRC delivered levels do not cover every published W cell",
            )
        })?)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "CMRC level exceeds i32"))?;
    }
    if source_levels.next().is_some() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "CMRC delivered levels exceed the published W-cell count",
        ));
    }

    let m_has_placeholders =
        crate::unstructured_mesh_support::mesh_m_has_two_placeholder_rows(mesh);
    let mut m_levels = vec![0; mesh.m_points.len()];
    for (row, triangle) in mesh.m_to_w.iter().enumerate() {
        let Some(id) =
            crate::unstructured_mesh_support::mesh_canonical_id_for_row(row, m_has_placeholders)
        else {
            continue;
        };
        if id <= 1 {
            continue;
        }
        m_levels[row] = triangle
            .iter()
            .map(|&w_id| {
                crate::unstructured_mesh_support::mesh_row_for_canonical_id(
                    w_id,
                    mesh.w_points.len(),
                    w_has_placeholders,
                )
                .and_then(|w_row| w_levels.get(w_row).copied())
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("CMRC triangle row {row} has invalid W id {w_id}"),
                    )
                })
            })
            .collect::<io::Result<Vec<_>>>()?
            .into_iter()
            .max()
            .unwrap_or(0);
    }
    Ok((m_levels, w_levels))
}

// These IDs identify the final closed-sphere export rows, not coarsening ancestry.
pub(super) fn certified_gridfile_pre_export_lineages(
    mesh: &crate::UnstructuredMesh,
) -> (Vec<i64>, Vec<i64>) {
    let m_has_placeholders =
        crate::unstructured_mesh_support::mesh_m_has_two_placeholder_rows(mesh);
    let w_has_placeholders =
        crate::unstructured_mesh_support::mesh_w_has_two_placeholder_rows(mesh);
    let lineage_for_row = |row: usize, has_placeholders: bool| {
        crate::unstructured_mesh_support::mesh_canonical_id_for_row(row, has_placeholders)
            .map(i64::from)
            .unwrap_or(0)
    };
    (
        (0..mesh.m_points.len())
            .map(|row| lineage_for_row(row, m_has_placeholders))
            .collect(),
        (0..mesh.w_points.len())
            .map(|row| lineage_for_row(row, w_has_placeholders))
            .collect(),
    )
}

pub(super) fn elastic_outcome_name(
    outcome: earthmesh_refine_certified::coarsen::ComponentOutcomeKind,
) -> &'static str {
    outcome.as_str()
}

pub(super) fn elastic_report_json(
    report: &earthmesh_refine_certified::coarsen::ElasticCmrcReport,
) -> serde_json::Value {
    serde_json::json!({
        "aggregate": {
            "initial_faces": report.initial_faces,
            "final_faces": report.final_faces,
            "initial_vertices": report.initial_vertices,
            "final_vertices": report.final_vertices,
            "components_total": report.components_total,
            "components_committed": report.components_committed,
            "components_promoted": report.components_promoted,
            "components_exhausted": report.components_exhausted,
            "total_topology_states": report.total_topology_states,
            "total_elastic_iterations": report.total_elastic_iterations,
            "total_interval_boxes": report.total_interval_boxes,
            "core_vertices_removed": report.core_vertices_removed,
            "search_complete": report.search_complete,
        },
        "requested_histogram": report.requested_histogram,
        "delivered_histogram": report.delivered_histogram,
        "per_level_histograms": report.levels.iter().map(|level| serde_json::json!({
            "source_level": level.source_level,
            "target_level": level.target_level,
            "components_total": level.components_total,
            "components_committed": level.components_committed,
            "components_promoted": level.components_promoted,
            "components_exhausted": level.components_exhausted,
            "delivered_histogram": level.delivered_histogram,
        })).collect::<Vec<_>>(),
        "per_component_records": report.components.iter().map(|component| serde_json::json!({
            "component_id": component.component_id,
            "source_level": component.source_level,
            "target_level": component.target_level,
            "parent_count": component.parent_count,
            "core_parent_count": component.core_parent_count,
            "transition_parent_count": component.transition_parent_count,
            "core_vertices_removed": component.core_vertices_removed,
            "topology_states": component.topology_states,
            "elastic_iterations": component.elastic_iterations,
            "interval_boxes": component.interval_boxes,
            "transition_ring_width": component.transition_ring_width,
            "outcome": elastic_outcome_name(component.outcome),
            "reason": component.reason,
        })).collect::<Vec<_>>(),
    })
}

pub(super) struct CertifiedDomainPublication {
    pub(super) report: crate::UnstructuredMeshWriteReport,
    pub(super) kept_cells: usize,
    pub(super) boundary_edge_flips: usize,
    pub(super) topology: serde_json::Value,
    pub(super) quality_topology: (usize, Vec<serde_json::Value>),
    pub(super) geometry: serde_json::Value,
}

fn certified_mpas_step(
    geometric_levels: Option<&[usize]>,
    delivered_level: usize,
) -> io::Result<usize> {
    // MPAS describes the producer geometry before display peak suppression
    // and domain cropping, just like its W-cell widths.
    geometric_levels
        .and_then(|levels| levels.iter().copied().max())
        .unwrap_or(delivered_level)
        .checked_add(1)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "certified MPAS step overflow"))
}

pub(super) fn certified_mpas_cellwidth(
    base_nxp: usize,
    w_refine_levels: &[i32],
) -> io::Result<Vec<f64>> {
    if base_nxp == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "CMRC MPAS export requires positive NXP",
        ));
    }
    let base_width = 7680.0 / base_nxp as f64;
    w_refine_levels
        .iter()
        .map(|&level| {
            if level < 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "CMRC MPAS export requires non-negative W refinement levels",
                ));
            }
            Ok(base_width / 2_f64.powi(level))
        })
        .collect()
}

fn certify_angle_tier(
    name: &str,
    tier: earthmesh_quality::PublicationAngles,
    window: earthmesh_refine_certified::AngleWindow,
) -> io::Result<serde_json::Value> {
    let populated = tier.cells > 0;
    let passed = !populated || window.contains_range(tier.minimum, tier.maximum);
    if !passed {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "{name} triangle angle contract failed: [{}, {}] is outside [{}, {}]",
                tier.minimum, tier.maximum, window.minimum_degrees, window.maximum_degrees
            ),
        ));
    }
    Ok(serde_json::json!({
        "cells": tier.cells,
        "minimum_angle_deg": populated.then_some(tier.minimum),
        "maximum_angle_deg": populated.then_some(tier.maximum),
        "contract_minimum_deg": window.minimum_degrees,
        "contract_maximum_deg": window.maximum_degrees,
        "contract_pass": populated.then_some(passed),
    }))
}

#[allow(clippy::too_many_arguments)]
pub(super) fn publish_certified_domain_gridfile(
    source_gridfile: &Path,
    output_gridfile: &Path,
    config: &EarthmeshConfig,
    base_nxp: usize,
    workdir: &Path,
    domain_region: Option<&GridRegion>,
    angle_contract: earthmesh_refine_certified::AngleContractId,
    hard_center_demand: Option<&[bool]>,
    allow_boundary_snap: bool,
) -> io::Result<CertifiedDomainPublication> {
    let mode_grid = config.mode_grid.trim();
    let mesh_type = config.mesh_type.trim();
    let mut snap = crate::regional_gridfile_writers::BoundarySnapOutcome::default();
    let kept_cells = if let (Some(region), "earthmesh" | "atmos" | "atmosmesh") =
        (domain_region, mesh_type)
    {
        if mode_grid == "hex" {
            return super::cmrc_region::publish_regional_hex(
                source_gridfile,
                output_gridfile,
                None,
                region,
                workdir,
            );
        }
        let kept = crate::regional_gridfile_writers::write_regional_gridfile(
            source_gridfile,
            output_gridfile,
            region,
            mode_grid,
        )?;
        Some(kept)
    } else {
        let gridnum_perdegree = crate::mkgrd_gridinit_driver::landtype_gridnum_perdegree(
            Path::new(config.landtype_file.trim()),
        )?;
        if let (Some(region), "landmesh" | "oceanmesh", "hex") =
            (domain_region, mesh_type, mode_grid)
        {
            return super::cmrc_region::publish_regional_hex(
                source_gridfile,
                output_gridfile,
                Some(super::cmrc_region::RegionalHexSurfaceMask {
                    landtype_file: Path::new(config.landtype_file.trim()),
                    gridnum_perdegree,
                    mesh_type,
                    isolated_ocean: mesh_type == "oceanmesh" && config.isolated_ocean,
                }),
                region,
                workdir,
            );
        }
        let clean_region = match (domain_region, mesh_type, mode_grid) {
            (Some(region), "oceanmesh", "tri") => Some(region),
            _ => None,
        };

        if let Some(region) = clean_region {
            let delivery_window =
                earthmesh_refine_certified::AngleContract::for_id(angle_contract).final_delivery;
            let force_snap = match std::env::var("EARTHMESH_BOUNDARY_SNAP").ok().as_deref() {
                Some("0") => false,
                Some("1") => true,
                _ => allow_boundary_snap,
            };
            let snap_options = force_snap.then(|| {
                crate::regional_gridfile_writers::BoundarySnapOptions::for_angle_window(
                    delivery_window.minimum_degrees + 0.5,
                    delivery_window.maximum_degrees - 0.5,
                )
            });
            let (plan, report) =
                crate::regional_gridfile_writers::carve_regional_ocean_with_snap_report(
                    source_gridfile,
                    region,
                    Path::new(config.landtype_file.trim()),
                    base_nxp,
                    gridnum_perdegree,
                    config.mask_sea_ratio,
                    workdir,
                    snap_options,
                )?;
            snap = report;
            // The boundary context travels in the gridfile, where the shared
            // FVCOM delivery reads it.
            fs::copy(&plan.result_gridfile, output_gridfile)?;
            None
        } else if let (Some(region), "landmesh", "tri") = (domain_region, mesh_type, mode_grid) {
            fs::create_dir_all(workdir)?;
            let regional_gridfile = workdir.join("whole_regional_tri.nc4");
            crate::regional_gridfile_writers::write_regional_gridfile(
                source_gridfile,
                &regional_gridfile,
                region,
                "tri",
            )?;
            let kept = crate::write_landtype_masked_gridfile_with_refine_levels(
                &regional_gridfile,
                output_gridfile,
                &config.landtype_file,
                gridnum_perdegree,
                "tri",
                "landmesh",
                None,
                None,
                false,
                None,
            )?;
            Some(kept)
        } else {
            // The carve every backend's mesh gets: the largest water body is
            // kept when `isolated_ocean` asks for it (on by default for an
            // ocean mesh, as the project lowers it), and a body holding a cell
            // the run named outright is kept whatever its size.
            let kept = crate::write_landtype_masked_gridfile_with_refine_levels(
                source_gridfile,
                output_gridfile,
                &config.landtype_file,
                gridnum_perdegree,
                mode_grid,
                mesh_type,
                None,
                None,
                config.isolated_ocean,
                hard_center_demand,
            )?;
            // The carve records whether its boundary is coastline only; the
            // shared FVCOM delivery refuses a bounded mesh without that record
            // rather than exporting it as all wall.
            Some(kept)
        }
    };

    let boundary_edge_flips = snap.report.flipped_edges;
    let mut quality_mesh = crate::read_gridfile_mesh_points(output_gridfile)?;
    let topology = earthmesh_delivery::check_gridfile_mesh_points_topology(&quality_mesh);
    if !topology.is_consistent() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "CMRC published domain topology failed: {}",
                topology.violations.join("; ")
            ),
        ));
    }
    let quality_input = match mode_grid {
        "hex" => crate::grid_quality_pipeline::quality_input_from_gridfile_hex_without_neighbors(
            &quality_mesh,
        )?,
        _ => crate::grid_quality_pipeline::quality_input_from_gridfile_without_neighbors(
            &quality_mesh,
        )?,
    };
    if domain_region.is_some() && mode_grid == "tri" {
        if boundary_edge_flips == 0 {
            // Only this in-memory copy is used for exact parent identity. The
            // quality input above already owns the final, post-snap coordinates.
            for (sites, lon, lat) in [
                (
                    &snap.original_m_sites,
                    &mut quality_mesh.m_lon,
                    &mut quality_mesh.m_lat,
                ),
                (
                    &snap.original_w_sites,
                    &mut quality_mesh.w_lon,
                    &mut quality_mesh.w_lat,
                ),
            ] {
                for &(row, point) in sites {
                    if row >= lon.len() || row >= lat.len() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            "snap row outside published grid",
                        ));
                    }
                    lon[row] = point.lon;
                    lat[row] = point.lat;
                }
            }
            crate::regional_gridfile_writers::lineage::verify_whole_triangle_lineage(
                source_gridfile,
                output_gridfile,
                &quality_mesh,
            )?;
        } else {
            crate::regional_gridfile_writers::lineage::verify_partial_triangle_lineage_with_flips(
                source_gridfile,
                output_gridfile,
                &quality_mesh,
                boundary_edge_flips,
            )?;
        }
    }
    drop(quality_mesh);
    let wall_mask = crate::obc_boundary_io::read_gridfile_boundary_wall_mask(
        output_gridfile,
        quality_input.vertices.len(),
    )?;
    let marked = wall_mask
        .iter()
        .flatten()
        .enumerate()
        .filter_map(|(row, &flag)| flag.then_some(row));
    if !marked.eq(snap.report.snapped_wall_w_rows.iter().copied()) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "published wall mask disagrees with final snap report",
        ));
    }
    let (quality_audit, [interior, wall]) =
        earthmesh_quality::audit_domain_publication_with_boundary(
            &quality_input,
            wall_mask.as_deref(),
        );
    drop(quality_input);
    earthmesh_delivery::release_unused_heap_memory();
    let published_minimum = quality_audit.min_angle_deg;
    let published_maximum = quality_audit.max_angle_deg;
    let delivery_window =
        earthmesh_refine_certified::AngleContract::for_id(angle_contract).final_delivery;
    if !published_minimum.is_finite() || !published_maximum.is_finite() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "CMRC published domain has non-finite cell angles",
        ));
    }
    let mut geometry = serde_json::json!({
        "cell_view": mode_grid,
        "cells": quality_audit.cell_count,
        "minimum_angle_deg": published_minimum,
        "maximum_angle_deg": published_maximum,
        "geometry_modified": snap.geometry_changed(),
    });
    if mode_grid == "tri" {
        if interior.cells + wall.cells != quality_audit.cell_count {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "published triangle has no valid angles",
            ));
        }
        let (wall_min, wall_max) = earthmesh_quality::BOUNDARY_SNAPPED_TRIANGLE_ANGLE_WINDOW_DEG;
        let wall_window = earthmesh_refine_certified::AngleWindow {
            minimum_degrees: delivery_window.minimum_degrees.min(wall_min),
            maximum_degrees: delivery_window.maximum_degrees.max(wall_max),
        };
        geometry["interior"] = certify_angle_tier("interior", interior, delivery_window)?;
        geometry["wall"] = certify_angle_tier("outer-wall", wall, wall_window)?;
        // The top-level range describes all cells. The stricter interior
        // window remains mandatory even when the mesh includes wall cells.
        let overall = if wall.cells > 0 {
            wall_window
        } else {
            delivery_window
        };
        geometry["contract_minimum_deg"] = overall.minimum_degrees.into();
        geometry["contract_maximum_deg"] = overall.maximum_degrees.into();
        geometry["contract_pass"] = overall
            .contains_range(published_minimum, published_maximum)
            .into();
    }
    if mode_grid == "hex"
        && (quality_audit.non_finite_cell_count > 0
            || quality_audit.invalid_polygon_count > 0
            || quality_audit.zero_area_cell_count > 0
            || quality_audit.negative_area_cell_count > 0
            || quality_audit.self_intersection_count > 0)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "CMRC published Hex domain contains invalid geometry",
        ));
    }
    let component_count = quality_audit.connected_component_count;
    let mut quality_issues = quality_audit.topology_issues;
    if mesh_type == "landmesh"
        || (domain_region.is_some() && mesh_type != "oceanmesh")
        || (mesh_type == "oceanmesh" && !config.isolated_ocean)
    {
        // As for regional dual cells, retain islands (including one-cell islands)
        // and their diagnostics without relaxing winding or manifold checks. An
        // ocean mesh keeps its separate water bodies when `isolated_ocean` is
        // off, as the shared carve does, and they are reported, not refused.
        for issue in &mut quality_issues {
            if matches!(
                issue.issue_type,
                earthmesh_quality::topology::TopologyIssueType::DisconnectedMesh
                    | earthmesh_quality::topology::TopologyIssueType::OrphanCell
            ) {
                issue.severity = earthmesh_quality::topology::Severity::Warn;
            }
        }
    }
    let hard_issues = quality_issues
        .iter()
        .filter(|issue| issue.severity == earthmesh_quality::topology::Severity::Fail)
        .map(|issue| format!("{}: {}", issue.issue_type.as_str(), issue.message))
        .collect::<Vec<_>>();
    if !hard_issues.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "CMRC published domain quality topology failed: {}",
                hard_issues.join("; ")
            ),
        ));
    }
    let quality_issue_json = quality_issues
        .iter()
        .map(|issue| {
            serde_json::json!({
                "type": issue.issue_type.as_str(),
                "severity": issue.severity.as_str(),
                "message": issue.message,
            })
        })
        .collect::<Vec<_>>();
    Ok(CertifiedDomainPublication {
        report: crate::unstructured_mesh_write_report_from_file(output_gridfile)?,
        kept_cells: kept_cells.unwrap_or(quality_audit.cell_count),
        boundary_edge_flips,
        topology: serde_json::json!({
            "boundary_loops": topology.boundary_loop_count,
            "boundary_vertex_degree_violations": topology.boundary_vertex_degree_violation_count,
            "euler": topology.euler_characteristic,
            "expected_euler": topology.expected_euler_characteristic,
            "violations": topology.violations,
        }),
        quality_topology: (component_count, quality_issue_json),
        geometry,
    })
}

pub(super) fn validate_local_update_mode(
    config: &EarthmeshConfig,
    options: &CertifiedRunOptions,
    required_levels: &[usize],
) -> io::Result<()> {
    let maximum = required_levels.iter().copied().max().unwrap_or(0);
    if !config.refine
        || !config.mask_domain_global
        || !matches!(config.mesh_type.trim(), "atmos" | "atmosmesh")
        || config.mode_grid.trim() != "hex"
        || !config.output_format.trim().eq_ignore_ascii_case("MPAS")
        || options.mode != CertifiedMode::ReverseCoarsening
        || options.delivery != CertifiedDelivery::Coupled
        || options.angle_contract.as_str() != "domain_quality_38_to_82_v1"
        || maximum == 0
        || maximum > 2
        || !required_levels.iter().any(|&level| level < maximum)
    {
        return Err(io::Error::new(io::ErrorKind::InvalidInput,
            "local updates require global coupled atmosmesh/hex MPAS mixed reverse coarsening with the 38..82 angle contract"));
    }
    Ok(())
}

/// Everything CMRC's construction hands to its delivery: the certified mesh and
/// its dual, the delivered levels, and the record of how they were reached.
pub(super) struct CertifiedRefinement {
    options: CertifiedRunOptions,
    cvsm: Option<earthmesh_refine_certified::construction::CvsmRunOptions>,
    regional_domain: Option<GridRegion>,
    is_surface_masked: bool,
    is_domain_export: bool,
    regional_whole_cells: bool,
    refine: RefineConfig,
    base_nxp: usize,
    requirements: CertifiedRequirementPlan,
    chosen_level: usize,
    delivered_level: usize,
    delivered_levels: earthmesh_refine_certified::TargetLevelField,
    geometric_levels: Option<Vec<usize>>,
    coarsening_strategy: &'static str,
    initial_subdivision: usize,
    subdivision: usize,
    initial_cells: usize,
    attempted_patches: usize,
    accepted_patches: usize,
    removed_vertices: usize,
    removed_faces: usize,
    search_budget_exhausted: bool,
    elastic_report: Option<earthmesh_refine_certified::coarsen::ElasticCmrcReport>,
    local_update: Option<serde_json::Value>,
    final_mesh: Box<earthmesh_refine_certified::CertifiedPrimalDualMesh>,
    fulfillment: Box<earthmesh_refine_certified::AdaptivityFulfillmentReport>,
    product_outcome: &'static str,
    fallback_reason: Option<String>,
    safe_fallback: bool,
    remap: earthmesh_refine_certified::remap::ConservativeRemap,
    pentagons: [usize; 12],
    /// The closed sphere's Voronoi state; a regional publication has none.
    state: Option<earthmesh_mesh::VoronoiGridState>,
    region: Option<RegionPublication>,
    /// The regional parent's open edge, for the model writers.
    open_boundary: Option<crate::open_boundary_sites::OpenBoundarySites>,
    started: Instant,
    timing_enabled: bool,
    phase_started: Instant,
}

/// CMRC's construction in the shape the shared dispatch hands the tail: the
/// published mesh and its per-cell levels as the `RefinedGrid`, the rest of the
/// construction record in `diagnostics.certified` for certified delivery.
pub(super) fn refine_with_certified_as_grid(
    contents: &str,
    config: &EarthmeshConfig,
    options: CertifiedRunOptions,
    workdir: &Path,
    max_tris: usize,
    output_dir: Option<&Path>,
) -> io::Result<(RefinedGrid, TailInputs)> {
    let (refinement, output_mesh) = refine_with_certified(contents, config, options, max_tris)?;
    finish_certified_or_cvsm_grid(refinement, output_mesh, config, workdir, output_dir)
}

/// Independent CVSM backend in the same `RefinedGrid` shape handed to the
/// shared delivery tail (closed global sphere or Route A regional cut-out).
pub(super) fn refine_with_cvsm_as_grid(
    contents: &str,
    config: &EarthmeshConfig,
    cvsm_options: earthmesh_refine_certified::construction::CvsmRunOptions,
    workdir: &Path,
    max_tris: usize,
    output_dir: Option<&Path>,
) -> io::Result<(RefinedGrid, TailInputs)> {
    let shadow_options = CertifiedRunOptions {
        mode: if cvsm_options.uniform_only {
            CertifiedMode::SafeMotherOnly
        } else {
            CertifiedMode::DensityScvt
        },
        delivery: cvsm_options.delivery,
        angle_contract: cvsm_options.angle_contract,
        maximum_level: cvsm_options.maximum_level,
        maximum_cells: cvsm_options.maximum_cells,
        gradation_rings_per_level: cvsm_options.gradation_rings_per_level,
        quality_thresholds: cvsm_options.quality_thresholds,
        ..CertifiedRunOptions::default()
    };
    let (refinement, output_mesh) = refine_with_certified_or_cvsm(
        contents,
        config,
        shadow_options,
        Some(cvsm_options),
        max_tris,
    )?;
    finish_certified_or_cvsm_grid(refinement, output_mesh, config, workdir, output_dir)
}

fn finish_certified_or_cvsm_grid(
    refinement: CertifiedRefinement,
    output_mesh: crate::UnstructuredMesh,
    config: &EarthmeshConfig,
    workdir: &Path,
    output_dir: Option<&Path>,
) -> io::Result<(RefinedGrid, TailInputs)> {
    let configured_dir = PathBuf::from(config.file_dir());
    let file_dir = if let Some(directory) = output_dir {
        directory.to_path_buf()
    } else if configured_dir.is_absolute() {
        configured_dir
    } else {
        workdir.join(configured_dir)
    };
    let published_levels = match &refinement.region {
        Some(region) => region.published(refinement.delivered_levels.levels()),
        None => refinement.delivered_levels.levels().to_vec(),
    };
    let (m, w) = certified_gridfile_refine_levels(&output_mesh, &published_levels)?;
    let inputs = TailInputs {
        refine: refinement.refine.clone(),
        max_level: refinement.chosen_level,
        native_cartesian_xy: false,
        domain_region: refinement.regional_domain.clone(),
        gridinit: None,
        regions: refinement.requirements.regions.clone(),
        nxp: refinement.base_nxp,
        spring_nest_iterations: 0,
        file_dir,
    };
    let refined = RefinedGrid {
        output_mesh,
        cell_levels: Some(CellRefineLevels { m, w }),
        pentagon_indices: refinement.pentagons,
        demand: RefinedDemandRecord::default(),
        diagnostics: BackendDiagnostics {
            certified: Some(Box::new(refinement)),
            ..Default::default()
        },
    };
    Ok((refined, inputs))
}

/// CMRC's construction: requirement plan, certified mother grid, reverse
/// coarsening, final certification and the published dual.
pub(super) fn refine_with_certified(
    contents: &str,
    config: &EarthmeshConfig,
    options: CertifiedRunOptions,
    max_tris: usize,
) -> io::Result<(CertifiedRefinement, crate::UnstructuredMesh)> {
    refine_with_certified_or_cvsm(contents, config, options, None, max_tris)
}

fn refine_with_certified_or_cvsm(
    contents: &str,
    config: &EarthmeshConfig,
    options: CertifiedRunOptions,
    cvsm_options: Option<earthmesh_refine_certified::construction::CvsmRunOptions>,
    max_tris: usize,
) -> io::Result<(CertifiedRefinement, crate::UnstructuredMesh)> {
    let started = Instant::now();
    let timing_enabled = cmrc_timing_enabled();
    let mut phase_started = Instant::now();
    let is_cvsm = cvsm_options.is_some();
    let owner = if is_cvsm { "CVSM" } else { "CMRC" };
    let options = if config.refine && !cvsm_options.is_some_and(|c| c.uniform_only) {
        options
    } else {
        CertifiedRunOptions {
            mode: CertifiedMode::SafeMotherOnly,
            ..options
        }
    };
    let regional_domain = (!config.mask_domain_global)
        .then(|| read_method_c_domain_region(config))
        .transpose()?
        .flatten();
    let is_surface_masked = matches!(config.mesh_type.trim(), "landmesh" | "oceanmesh");
    let is_coupled_loc = config.mesh_type.trim() == "LOCmesh";
    let is_domain_export = is_surface_masked || regional_domain.is_some();
    let regional_whole_cells = (matches!(
        config.mesh_type.trim(),
        "earthmesh" | "atmos" | "atmosmesh" | "landmesh"
    ) && matches!(config.mode_grid.trim(), "hex" | "tri")
        || (is_cvsm && config.mesh_type.trim() == "oceanmesh" && config.mode_grid.trim() == "hex"))
        && matches!(
            regional_domain,
            Some(
                GridRegion::Bbox { .. }
                    | GridRegion::Circle { .. }
                    | GridRegion::Close { .. }
                    | GridRegion::Any(_)
            )
        );
    if regional_domain.is_some()
        && !regional_whole_cells
        && !matches!(
            (
                config.mesh_type.trim(),
                config.mode_grid.trim(),
                regional_domain.as_ref()
            ),
            (
                "oceanmesh",
                "tri",
                Some(
                    GridRegion::Close { .. } | GridRegion::Bbox { .. } | GridRegion::Circle { .. }
                )
            )
        )
    {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!(
                "{owner} regional publication supports {{earthmesh,atmos,atmosmesh,landmesh}}/{{hex,tri}} with bbox, circle or close regions, or oceanmesh/tri with a single bbox, circle or close region only"
            ),
        ));
    }
    if (is_surface_masked || is_coupled_loc)
        && !(crate::namelist_sets_landtype_file(contents)
            && crate::landtype_file_is_real(&config.landtype_file))
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "{owner} certified land/ocean/coupled publication requires a real NL%landtype_file"
            ),
        ));
    }
    let requested_view = config.mode_grid.trim();
    if !matches!(requested_view, "tri" | "hex") {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{owner} mode_grid must be tri or hex"),
        ));
    }
    if matches!(
        (options.delivery, requested_view),
        (CertifiedDelivery::Tri, "hex") | (CertifiedDelivery::Hex, "tri")
    ) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{owner} delivery must match mode_grid unless delivery='coupled'"),
        ));
    }
    let refine =
        if config.refine && crate::namelist_reader::namelist_has_section(contents, "mkrefine") {
            RefineConfig::from_mkrefine_namelist_with_external_field(
                contents,
                config.mesh_type.trim(),
                requested_view,
                crate::hfield_refine::read_hfield_refine_options(contents)?.is_some()
                    || crate::namelist_reader::namelist_has_section(contents, "certified_merge"),
            )
            .map_err(|error| io::Error::new(io::ErrorKind::InvalidInput, error))?
        } else {
            RefineConfig::default()
        };
    let specified_level = if refine.refine_spc {
        usize::try_from(refine.max_iter_spc).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "CMRC max_iter_spc must be non-negative",
            )
        })?
    } else {
        0
    };
    let calculated_level = if refine.refine_cal {
        usize::try_from(refine.max_iter_cal).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "CMRC max_iter_cal must be non-negative",
            )
        })?
    } else {
        0
    };
    let base_nxp = usize::try_from(config.nxp)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "CMRC NXP must be positive"))?;
    if base_nxp == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "CMRC NXP must be positive",
        ));
    }
    let requirements = match read_certified_merge_options(contents)? {
        // The merge criteria are the requirement: reverse coarsening of a
        // regional domain, built and published as the region, with no other
        // source.
        Some(merge) => {
            if is_cvsm {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "CVSM does not use &certified_merge; use refine_backend='certified' with mode='reverse_coarsening'",
                ));
            }
            let (true, CertifiedMode::ReverseCoarsening, Some(domain)) =
                (config.refine, options.mode, regional_domain.as_ref())
            else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "CMRC merge criteria (&certified_merge) need NL%refine=.true., a regional \
                     domain, and &certified mode='reverse_coarsening'",
                ));
            };
            let hydro = crate::hfield_refine::read_hfield_refine_options(contents)?
                .is_some_and(|hfield| hfield.hydro_target_paths().is_some());
            if refine.refine_spc || refine.refine_cal || hydro {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "CMRC merge criteria (&certified_merge) replace the specified, calculated \
                     and hydro requirement sources: turn those off",
                ));
            }
            certified_merge_plan(&merge, base_nxp, domain, options.maximum_level)?
        }
        None if config.refine && !cvsm_options.is_some_and(|c| c.uniform_only) => {
            certified_requirement_plan(
                contents,
                config,
                &refine,
                base_nxp,
                specified_level,
                calculated_level,
                regional_domain.as_ref(),
            )?
        }
        None => CertifiedRequirementPlan::uniform(),
    };
    let requirement_nlon = requirements.nlon;
    let requirement_nlat = requirements.nlat;
    let required_levels = &requirements.effective_levels;
    let chosen_level = requirements.chosen_level();
    if chosen_level > options.maximum_level {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "{owner} MaximumLevelReached: requested level {chosen_level}, maximum {}",
                options.maximum_level
            ),
        ));
    }
    // Validate retained explicit named regions BEFORE collapsing a zero-demand
    // raster into SafeMotherOnly so an unsampled explicit region is never
    // silently delivered as level 0 with a passing certificate.
    for (index, region) in requirements.regions.iter().enumerate() {
        let requested = region.level();
        if requested == 0 {
            continue;
        }
        if options.mode == CertifiedMode::SafeMotherOnly {
            if chosen_level < requested {
                return Err(io::Error::new(
                    io::ErrorKind::Unsupported,
                    format!(
                        "{owner} CriterionNotCertifiable: refinement region {index} at level {requested} cannot be satisfied by level-{chosen_level} safe mother on the {requirement_nlon}x{requirement_nlat} requirement raster"
                    ),
                ));
            }
            continue;
        }
        let sampled = (0..requirement_nlat).any(|j| {
            let row_offset = j * requirement_nlon;
            let lat = -90.0 + (j as f64 + 0.5) * 180.0 / requirement_nlat as f64;
            (0..requirement_nlon).any(|i| {
                required_levels[row_offset + i] >= requested
                    && region.contains_lonlat_canonical(earthmesh_mesh::LonLatDegrees::new(
                        -180.0 + (i as f64 + 0.5) * 360.0 / requirement_nlon as f64,
                        lat,
                    ))
            })
        });
        if !sampled {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!(
                    "{owner} CriterionNotCertifiable: refinement region {index} at level {requested} has no qualifying HField sample centers on the {requirement_nlon}x{requirement_nlat} requirement raster"
                ),
            ));
        }
    }
    // Without any source, a uniform requirement is reverse coarsening's own
    // complete-hierarchy epoch (level 1 back to 0, with its lineage); with
    // sources that asked for nothing, it is an answer.
    let options = if config.refine && chosen_level == 0 && requirements.sourced {
        requirements.nothing_requested();
        CertifiedRunOptions {
            mode: CertifiedMode::SafeMotherOnly,
            ..options
        }
    } else {
        options
    };
    let raster_requirements = earthmesh_refine_certified::RasterLevelField::new(
        requirement_nlon,
        requirement_nlat,
        required_levels.clone(),
    )
    .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
    let local_update_path = std::env::var_os("EARTHMESH_CMRC_LOCAL_UPDATE").map(PathBuf::from);
    if let Some(path) = &local_update_path {
        if !path.is_absolute() || !path.is_file() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "local update request must be an existing absolute file",
            ));
        }
        validate_local_update_mode(config, &options, required_levels)?;
    }
    // The request is read here; the construction applies it to the coarsened
    // mesh before its final gates.
    let apply_local_update = local_update_path.as_deref().map(|path| {
        move |mesh: &mut MeshState,
              levels: &[usize],
              anchors: &[usize; 12],
              contract: earthmesh_refine_certified::AngleContractId| {
            super::cmrc_local_updates::apply(mesh, levels, anchors, path, contract)
        }
    });
    log_cmrc_phase(timing_enabled, "requirement_planning", &mut phase_started);
    let CertifiedConstruction {
        geometry,
        pentagons,
        remap,
        remap_certificate,
        final_cell_requirements,
        delivered_level,
        delivered_levels,
        geometric_levels,
        coarsening_strategy,
        initial_subdivision,
        final_subdivision: subdivision,
        initial_cells,
        attempted_patches,
        accepted_patches,
        removed_vertices,
        removed_faces,
        search_budget_exhausted,
        components_total,
        components_committed,
        components_promoted,
        components_exhausted,
        search_complete,
        elastic_report,
        local_update,
        region,
    } = if let Some(mut cvsm_opts) = cvsm_options {
        let spec = earthmesh_project::ModelFormat::parse_str(config.output_format.trim())
            .map(|fmt| fmt.spec());
        let fixed_topology = spec.is_some_and(|s| s.forbids_5_7_pairs) && !is_domain_export;
        if let Some(s) = spec {
            cvsm_opts.uniform_objective = match s.uniform_objective {
                earthmesh_project::UniformMeshObjective::Balanced => {
                    earthmesh_mesh::UniformMeshObjective::Balanced
                }
                earthmesh_project::UniformMeshObjective::Centroidal => {
                    earthmesh_mesh::UniformMeshObjective::Centroidal
                }
                earthmesh_project::UniformMeshObjective::DualOrthogonal => {
                    earthmesh_mesh::UniformMeshObjective::DualOrthogonal
                }
                earthmesh_project::UniformMeshObjective::HarmonicDualOrthogonal => {
                    earthmesh_mesh::UniformMeshObjective::HarmonicDualOrthogonal
                }
                earthmesh_project::UniformMeshObjective::SpringDynamics => {
                    earthmesh_mesh::UniformMeshObjective::SpringDynamics
                }
            };
            cvsm_opts.icosahedron_orientation = match s.icosahedron_orientation {
                earthmesh_project::IcosahedronOrientation::Canonical => {
                    earthmesh_mesh::IcosahedronOrientation::Canonical
                }
                earthmesh_project::IcosahedronOrientation::PoleAligned => {
                    earthmesh_mesh::IcosahedronOrientation::PoleAligned
                }
            };
        }
        earthmesh_refine_certified::construction::build_cvsm_construction(
            base_nxp,
            chosen_level,
            &cvsm_opts,
            &raster_requirements,
            max_tris,
            fixed_topology,
        )?
    } else {
        let spec = earthmesh_project::ModelFormat::parse_str(config.output_format.trim())
            .map(|fmt| fmt.spec());
        let mut cert_opts = options;
        if let Some(s) = spec {
            cert_opts.uniform_objective = match s.uniform_objective {
                earthmesh_project::UniformMeshObjective::Balanced => {
                    earthmesh_mesh::UniformMeshObjective::Balanced
                }
                earthmesh_project::UniformMeshObjective::Centroidal => {
                    earthmesh_mesh::UniformMeshObjective::Centroidal
                }
                earthmesh_project::UniformMeshObjective::DualOrthogonal => {
                    earthmesh_mesh::UniformMeshObjective::DualOrthogonal
                }
                earthmesh_project::UniformMeshObjective::HarmonicDualOrthogonal => {
                    earthmesh_mesh::UniformMeshObjective::HarmonicDualOrthogonal
                }
                earthmesh_project::UniformMeshObjective::SpringDynamics => {
                    earthmesh_mesh::UniformMeshObjective::SpringDynamics
                }
            };
            cert_opts.icosahedron_orientation = match s.icosahedron_orientation {
                earthmesh_project::IcosahedronOrientation::Canonical => {
                    earthmesh_mesh::IcosahedronOrientation::Canonical
                }
                earthmesh_project::IcosahedronOrientation::PoleAligned => {
                    earthmesh_mesh::IcosahedronOrientation::PoleAligned
                }
            };
        }
        build_certified_construction(
            base_nxp,
            chosen_level,
            &cert_opts,
            &raster_requirements,
            max_tris,
            apply_local_update.as_ref().map(|apply| {
                apply
                    as &earthmesh_refine_certified::construction::LocalUpdate<'_, serde_json::Value>
            }),
            // Some target models (declared via ModelSpec::forbids_5_7_pairs) take no 5/7 pair: a closed refined sphere needs them.
            spec.is_some_and(|s| s.forbids_5_7_pairs) && !is_domain_export,
            regional_domain.as_ref(),
            requirements.lattice.as_ref(),
        )?
    };
    let local_update = local_update.map(|decision| match decision {
        LocalUpdateDecision::Candidate(report) => {
            serde_json::json!({"decision": "candidate", "proposal_validation": report})
        }
        LocalUpdateDecision::Control(reason) => {
            serde_json::json!({"decision": "control", "reason": reason})
        }
    });
    if let Some(report) = &local_update {
        eprintln!("earthmesh_cli: experimental_local_update {report}");
    }
    log_cmrc_phase(timing_enabled, "certified_construction", &mut phase_started);
    let delivered_levels = earthmesh_refine_certified::TargetLevelField::from_active_voronoi_cells(
        geometry.primal(),
        delivered_levels,
    )
    .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
    let final_cell_requirements = match final_cell_requirements {
        Some(requirements) => requirements,
        None => {
            earthmesh_refine_certified::certify_final_cell_requirements_from_raster_global_bound(
                &raster_requirements,
                geometry.primal(),
                &delivered_levels,
                1,
            )
            .map_err(|error| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("{owner} final-cell certification failed: {error}"),
                )
            })?
        }
    };
    let evidence = earthmesh_refine_certified::FinalCertificationEvidence::from_final_cells(
        &final_cell_requirements,
        remap_certificate,
    )
    .map_err(|error| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{owner} remap certification failed: {error}"),
        )
    })?;
    // A run on a built region certifies its remap for R's cells only; the
    // settled cells are certified by construction (guide 11.106).
    let final_mesh = match remap.covered_targets() {
        None => earthmesh_refine_certified::finalize_geometry_certified_mother(*geometry, evidence),
        Some(covered) => {
            earthmesh_refine_certified::finalize_region_geometry(*geometry, evidence, covered.len())
        }
    }
    .map_err(|error| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("{owner} final certification failed: {error}"),
        )
    })?;
    let fulfillment = earthmesh_refine_certified::AdaptivityFulfillmentReport::from_levels(
        requirements.requested_levels(),
        delivered_levels.levels().iter().copied(),
        initial_cells,
        final_mesh.primal().triangle_count(),
        components_total,
        components_committed,
        components_promoted,
        components_exhausted,
        search_complete,
    );
    let (final_mesh, fulfillment, product_outcome, fallback_reason, safe_fallback) =
        match earthmesh_refine_certified::classify_adaptivity_delivery(
            final_mesh,
            fulfillment,
            // A moved-mother run, or a smooth variable-density SCVT / CVSM run
            // whose dense global demand legitimately saturates to a uniform
            // fine mesh, may deliver a certified uniform fallback. Reverse
            // coarsening stays strictly fail-closed.
            if cvsm_options.is_some() || options.mode == CertifiedMode::DensityScvt {
                true
            } else {
                options.mode == CertifiedMode::SafeMotherOnly
                    || (matches!(
                        options.mode,
                        CertifiedMode::StretchedMother | CertifiedMode::EquidistributedMother
                    ) && !matches!(coarsening_strategy, "schmidt_stretch" | "equidistribution"))
            },
        ) {
            earthmesh_refine_certified::CertifiedMeshOutcome::CertifiedAdaptive {
                mesh,
                fulfillment,
            } => (mesh, fulfillment, "certified_adaptive", None, false),
            earthmesh_refine_certified::CertifiedMeshOutcome::CertifiedSafeFallback {
                mesh,
                fulfillment,
                reason,
            } => (
                mesh,
                fulfillment,
                "certified_safe_fallback",
                Some(reason.to_string()),
                true,
            ),
            incomplete @ earthmesh_refine_certified::CertifiedMeshOutcome::CompressionIncomplete {
                ..
            } => {
                let error = certified_outcome_error(incomplete);
                let component = elastic_report.as_ref().map_or_else(String::new, |report| {
                    let start = report.components.len().saturating_sub(8);
                    let records = report.components[start..]
                        .iter()
                        .map(|component| {
                            format!(
                                "id:{} {}->{} outcome:{} topology_states:{} elastic_iterations:{} halo_width:{} reason:{}",
                                component.component_id,
                                component.source_level,
                                component.target_level,
                                elastic_outcome_name(component.outcome),
                                component.topology_states,
                                component.elastic_iterations,
                                component.transition_ring_width,
                                component.reason.as_deref().unwrap_or("none")
                            )
                        })
                        .collect::<Vec<_>>()
                        .join(" | ");
                    format!("; recent_components=[{records}]")
                });
                let message = format!("{error}{component}");
                let message = if is_cvsm {
                    message.replacen("CMRC ", "CVSM ", 1)
                } else {
                    message
                };
                return Err(io::Error::new(error.kind(), message));
            }
            other => {
                let error = certified_outcome_error(other);
                let message = if is_cvsm {
                    error.to_string().replacen("CMRC ", "CVSM ", 1)
                } else {
                    error.to_string()
                };
                return Err(io::Error::new(error.kind(), message));
            }
        };
    // A regional publication's mesh is open: published as it is, without the
    // closed sphere's Voronoi state.
    let (state, output_mesh, open_boundary) = if let Some(region) = &region {
        let (output_mesh, open_boundary) = build_open_cmrc_gridfile(
            final_mesh.primal(),
            requested_view,
            Some(region.site_radius),
        )?;
        let rows = region.cell_sites.iter().filter(|&&cell| cell).count();
        if output_mesh.w_points.len() != rows + 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "CMRC regional parent has {} cells, the region {rows}",
                    output_mesh.w_points.len() - 1
                ),
            ));
        }
        (None, output_mesh, open_boundary)
    } else if final_mesh.primal().active_vertex_slots().count() + 1 > 100_000 {
        let output_mesh = build_certified_cmrc_gridfile_direct(final_mesh.primal(), pentagons)?;
        (None, output_mesh, None)
    } else {
        let triangular = final_mesh.primal().to_triangular_mesh(pentagons, None)?;
        let state = spherical_voronoi_state(&triangular)?;
        drop(triangular);
        let output_mesh = build_certified_cmrc_gridfile(final_mesh.primal(), &state)?;
        (Some(state), output_mesh, None)
    };
    log_cmrc_phase(
        timing_enabled,
        "final_certification_and_dual",
        &mut phase_started,
    );
    let refinement = CertifiedRefinement {
        options,
        cvsm: cvsm_options,
        regional_domain,
        is_surface_masked,
        is_domain_export,
        regional_whole_cells,
        refine,
        base_nxp,
        requirements,
        chosen_level,
        delivered_level,
        delivered_levels,
        geometric_levels,
        coarsening_strategy,
        initial_subdivision,
        subdivision,
        initial_cells,
        attempted_patches,
        accepted_patches,
        removed_vertices,
        removed_faces,
        search_budget_exhausted,
        elastic_report,
        local_update,
        final_mesh,
        fulfillment,
        product_outcome,
        fallback_reason,
        safe_fallback,
        remap,
        pentagons,
        state,
        region,
        open_boundary,
        started,
        timing_enabled,
        phase_started,
    };
    Ok((refinement, output_mesh))
}

/// All intermediate files belong to this invocation, including unfinished
/// land/ocean exports. Only publish_artifacts moves them into public paths.
struct CertifiedStage(PathBuf);

impl Drop for CertifiedStage {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.0);
    }
}

/// CMRC's delivery: gridfile(s), remap table, certificate, manifest and model
/// exports, staged and published atomically.
pub(super) fn deliver_certified(
    refinement: CertifiedRefinement,
    output_mesh: crate::UnstructuredMesh,
    cell_levels: CellRefineLevels,
    realized: RealizedResolution,
    config: &EarthmeshConfig,
    file_dir: &Path,
    source_gridnum_perdegree: Option<usize>,
) -> io::Result<RefinePipelineRunReport> {
    let CertifiedRefinement {
        options,
        cvsm,
        regional_domain,
        is_surface_masked,
        is_domain_export,
        regional_whole_cells,
        refine,
        base_nxp,
        requirements,
        chosen_level,
        delivered_level,
        delivered_levels,
        geometric_levels,
        coarsening_strategy,
        initial_subdivision,
        subdivision,
        initial_cells,
        attempted_patches,
        accepted_patches,
        removed_vertices,
        removed_faces,
        search_budget_exhausted,
        elastic_report,
        local_update,
        final_mesh,
        fulfillment,
        product_outcome,
        fallback_reason,
        safe_fallback,
        remap,
        pentagons,
        state,
        region,
        open_boundary,
        started,
        timing_enabled,
        mut phase_started,
    } = refinement;
    let requested_view = config.mode_grid.trim();
    let required_levels = &requirements.effective_levels;
    let requirement_nlon = requirements.nlon;
    let requirement_nlat = requirements.nlat;
    let result_dir = file_dir.join("result");
    fs::create_dir_all(&result_dir)?;
    let gridfile_suffix = if safe_fallback {
        "_certified_safe_fallback"
    } else {
        ""
    };
    let domain_suffix = if is_domain_export {
        format!("_{}", config.mesh_type.trim())
    } else {
        String::new()
    };
    let artifact_stem = if safe_fallback {
        "certified_safe_fallback"
    } else {
        "certified"
    };
    let output_stem = format!(
        "gridfile_NXP{base_nxp:04}_{}{domain_suffix}{gridfile_suffix}",
        config.mode_grid.trim(),
    );
    let output_path = result_dir.join(format!("{output_stem}.nc4"));
    let stage_dir = result_dir.join(format!(
        ".cmrc-tmp-{}-{}",
        std::process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos()
    ));
    fs::create_dir(&stage_dir)?;
    let stage = CertifiedStage(stage_dir);
    let temporary_path = stage.0.join("gridfile.nc4");
    // The parent the domain is cut from: the closed sphere, or for a regional
    // publication the built region (domain, transition ring and frame).
    let parent_kind = if region.is_some() {
        "regional"
    } else {
        "global"
    };
    let global_parent_path = is_domain_export.then(|| {
        output_path.with_file_name(format!(
            "{}_{parent_kind}_parent.nc4",
            output_path.file_stem().unwrap().to_string_lossy()
        ))
    });
    let pre_export_scope = if region.is_some() {
        "pre_export_region"
    } else {
        "pre_export_closed_sphere"
    };
    let temporary_source_path = stage.0.join("parent.nc4");
    let remap_role = if is_domain_export {
        "pre_export_remap"
    } else {
        "remap"
    };
    let remap_path = result_dir.join(format!("{artifact_stem}_{remap_role}.csv"));
    let obsolete_remap_path = result_dir.join(format!(
        "{artifact_stem}_{}.csv",
        if is_domain_export {
            "remap"
        } else {
            "pre_export_remap"
        }
    ));
    let temporary_remap_path = stage.0.join("remap.csv");
    let certificate_path = result_dir.join(format!("{artifact_stem}_certificate.json"));
    let temporary_certificate_path = stage.0.join("certificate.json");
    let manifest_path = result_dir.join(format!("{artifact_stem}_manifest.json"));
    let temporary_manifest_path = stage.0.join("manifest.json");
    let resources_path = result_dir.join(format!("{artifact_stem}_resources.json"));
    let temporary_resources_path = stage.0.join("resources.json");
    let ready_marker = result_dir.join(format!("{artifact_stem}_ready"));
    let temporary_ready_marker = stage.0.join("ready");
    let certificate = final_mesh.certificate();
    let geometry_report = &certificate.geometry;
    let backend_name = if cvsm.is_some() { "cvsm" } else { "certified" };
    let owner = if cvsm.is_some() { "CVSM" } else { "CMRC" };
    let mode_name = if cvsm.is_some() {
        match coarsening_strategy {
            "cvsm_uniform" => "uniform",
            "cvsm_conformal_stretch" => "conformal_stretch",
            "density_scvt" => "density_scvt",
            "schmidt_stretch" | "equidistribution" => "zero_defect_certified",
            _ => "safe_mother_fallback",
        }
    } else {
        match options.mode {
            CertifiedMode::SafeMotherOnly => "safe_mother_only",
            CertifiedMode::ReverseCoarsening => "reverse_coarsening",
            CertifiedMode::StretchedMother => "stretched_mother",
            CertifiedMode::EquidistributedMother => "equidistributed_mother",
            CertifiedMode::DensityScvt => "density_scvt",
        }
    };
    let physical_balance_scope = if requirements.lattice.is_some() {
        "final_voronoi_cells_conservative_lattice_remap"
    } else if matches!(
        coarsening_strategy,
        "elastic_component_epochs"
            | "density_scvt"
            | "cvsm_uniform"
            | "cvsm_conformal_stretch"
            | "schmidt_stretch"
            | "equidistribution"
    ) {
        "final_voronoi_cells_exact_raster_overlap"
    } else {
        "final_voronoi_cells_global_raster_max_bound"
    };
    let requirement_layers =
        requirements.layer_report(elastic_report.as_ref(), options.gradation_rings_per_level);
    let effective_dual_repair = options.dual_repair.resolve_with_env();
    let elastic_report_json = elastic_report.as_ref().map(elastic_report_json);
    let is_coupled_loc = config.mesh_type.trim() == "LOCmesh" && regional_domain.is_none();
    let suppressed_isolated_refined_peaks = geometric_levels
        .as_deref()
        .map(|geo| {
            geo.iter()
                .zip(delivered_levels.levels().iter())
                .filter(|(&g, &d)| g > d)
                .count()
        })
        .unwrap_or(0);
    let geometric_delivered_histogram = geometric_levels.as_deref().map(|geo| {
        let mut hist = std::collections::BTreeMap::<usize, usize>::new();
        for &lvl in geo {
            *hist.entry(lvl).or_default() += 1;
        }
        hist
    });
    let mut certificate_document = serde_json::json!({
        "backend": backend_name,
        "angle_contract": options.angle_contract.as_str(),
        "dqx_execution_status": if options.angle_contract.as_str() == "domain_quality_38_to_82_v1" { "geometry_contract_only" } else { "not_applicable" },
        "mode": mode_name,
        "product_outcome": product_outcome,
        "safe_fallback_reason": fallback_reason,
        "coarsening_strategy": coarsening_strategy,
        "geometry_scope": if is_domain_export { pre_export_scope } else { "published_grid" },
        "published_grid_is_certified_face_subset": is_domain_export && requested_view == "tri",
        "requirement_balance_scope": physical_balance_scope,
        "physical_balance_scope": physical_balance_scope,
        "remap_cells": "voronoi",
        "remap_scope": if is_domain_export { format!("{pre_export_scope}_voronoi") } else { "published_grid_voronoi".to_string() },
        "published_grid_remap_available": !is_domain_export,
        "published_grid_refinement_metadata": true,
        "chosen_level": chosen_level,
        "delivered_level": delivered_level,
        "delivered_level_min": delivered_levels.levels().iter().copied().min().unwrap_or(0),
        "delivered_level_max": delivered_levels.levels().iter().copied().max().unwrap_or(0),
        "requirement_samples": requirements.lattice.is_none().then_some(required_levels.len()),
        "requirement_grid": requirements.lattice.is_none().then_some(
            serde_json::json!({ "nlon": requirement_nlon, "nlat": requirement_nlat })
        ),
        "requirement_max_level": chosen_level,
        "initial_mother_subdivision": initial_subdivision,
        "mother_subdivision": subdivision,
        "initial_mother_cells": initial_cells,
        "coarsening": {
            "attempted_patches": attempted_patches,
            "accepted_patches": accepted_patches,
            "removed_vertices": removed_vertices,
            "removed_faces": removed_faces,
            "search_budget_exhausted": search_budget_exhausted,
            "components_total": fulfillment.components_total,
            "components_committed": fulfillment.components_committed,
            "components_promoted": fulfillment.components_promoted,
            "components_exhausted": fulfillment.components_exhausted,
            "search_complete": fulfillment.search_complete,
        },
        "adaptivity_fulfillment": {
            "requested_level_min": fulfillment.requested_level_min,
            "requested_level_max": fulfillment.requested_level_max,
            "requested_histogram": fulfillment.requested_histogram,
            "delivered_level_min": fulfillment.delivered_level_min,
            "delivered_level_max": fulfillment.delivered_level_max,
            "delivered_histogram": fulfillment.delivered_histogram,
            "geometric_delivered_histogram": geometric_delivered_histogram,
            "suppressed_isolated_refined_peaks": suppressed_isolated_refined_peaks,
            "mixed_levels_requested": fulfillment.mixed_levels_requested,
            "mixed_levels_delivered": fulfillment.mixed_levels_delivered,
            "initial_faces": fulfillment.initial_faces,
            "final_faces": fulfillment.final_faces,
            "compression_ratio": fulfillment.compression_ratio,
        },
        "geometry": {
            "vertices": geometry_report.vertices,
            "edges": geometry_report.edges,
            "faces": geometry_report.faces,
            "minimum_angle_deg": geometry_report.min_angle_degrees,
            "maximum_angle_deg": geometry_report.max_angle_degrees,
            "open_edges": geometry_report.open_edges,
            "topology_errors": geometry_report.topology_errors,
            "degree_outside_window": geometry_report.degree_outside_window,
            "euler": geometry_report.euler,
            "charge": geometry_report.charge,
            "delaunay_violations": geometry_report.delaunay_violations,
            "voronoi_invalid_cells": geometry_report.voronoi_invalid_cells,
            "primal_dual_errors": geometry_report.voronoi_reciprocal_errors,
        },
        "physical_residuals": certificate.physical_residuals,
        "balance_residuals": certificate.balance_residuals,
        "remap_closure_errors": certificate.remap_closure_errors,
        "elastic_component_epochs": elastic_report_json,
    });
    // Only whole regional HEX publication proves dual-cell lineage. Neither
    // TRI output nor legacy global surface masks carry that dual-view proof.
    certificate_document["published_grid_is_certified_dual_cell_subset"] =
        if is_domain_export && requested_view == "hex" && !regional_whole_cells {
            serde_json::Value::Null
        } else {
            (regional_whole_cells && requested_view == "hex").into()
        };
    certificate_document["requirement_layers"] = requirement_layers.clone();
    certificate_document["physical_balance_domain_scope"] =
        serde_json::Value::from(if is_domain_export {
            pre_export_scope
        } else {
            "published_grid"
        });
    certificate_document["published_grid_lineage_scope"] =
        serde_json::Value::from(if is_domain_export {
            format!("{pre_export_scope}_canonical_ids")
        } else {
            "not_emitted".to_string()
        });
    certificate_document["region"] = region
        .as_ref()
        .map_or(serde_json::Value::Null, region_publication_json);
    if let Some(cvsm_opts) = cvsm {
        certificate_document["cvsm"] = serde_json::json!({
            "uniform_only": cvsm_opts.uniform_only,
            "allow_heptagons": cvsm_opts.allow_heptagons,
            "allow_far_side_coarsening": cvsm_opts.allow_far_side_coarsening,
        });
    } else {
        certificate_document["dual_repair"] = serde_json::json!({
            "mode": match effective_dual_repair.mode {
                DualRepairMode::Off => "off",
                DualRepairMode::PerComponentRatioOnly => "per_component",
                DualRepairMode::WholeMeshCoupled => "coupled",
            },
            "topology_lookahead": effective_dual_repair.topology_lookahead,
        });
    }
    let mut manifest = serde_json::json!({
        "backend": backend_name,
        "angle_contract": options.angle_contract.as_str(),
        "dqx_execution_status": if options.angle_contract.as_str() == "domain_quality_38_to_82_v1" { "geometry_contract_only" } else { "not_applicable" },
        "mode": mode_name,
        "product_outcome": product_outcome,
        "safe_fallback_reason": fallback_reason,
        "geometry_scope": if is_domain_export { pre_export_scope } else { "published_grid" },
        "delivery": match options.delivery {
            CertifiedDelivery::Tri => "tri",
            CertifiedDelivery::Hex => "hex",
            CertifiedDelivery::Coupled => "coupled",
        },
        "gridfile": output_path.display().to_string(),
        "global_parent_gridfile": global_parent_path.as_ref().filter(|_| region.is_none()).map(|path| path.display().to_string()),
        "regional_parent_gridfile": global_parent_path.as_ref().filter(|_| region.is_some()).map(|path| path.display().to_string()),
        "region": region.as_ref().map_or(serde_json::Value::Null, region_publication_json),
        "remap": if is_domain_export { serde_json::Value::Null } else { serde_json::Value::String(remap_path.display().to_string()) },
        "pre_export_remap": if is_domain_export { serde_json::Value::String(remap_path.display().to_string()) } else { serde_json::Value::Null },
        "remap_scope": if is_domain_export { format!("{pre_export_scope}_voronoi") } else { "published_grid_voronoi".to_string() },
        "published_grid_remap_status": if is_surface_masked { "not_available_after_landtype_subset" } else if is_domain_export { "not_available_after_regional_subset" } else { "certified" },
        "certificate": certificate_path.display().to_string(),
        "resources": resources_path.display().to_string(),
        "ready": ready_marker.display().to_string(),
    });
    if let Some(mut report) = local_update {
        report["full_delivery_recertified"] = serde_json::json!(true);
        report["angle_guard"] =
            serde_json::json!("global_extrema_and_preferred_distribution_not_per_element");
        manifest["experimental_local_update"] = report;
    }
    let manifest_json = serde_json::to_vec_pretty(&manifest).map_err(io::Error::other)?;
    let CellRefineLevels {
        m: m_refine_levels,
        w: w_refine_levels,
    } = cell_levels;
    let voronoi_cells = geometry_report.voronoi_cells;
    let mother_cells = geometry_report.faces;
    let minimum_angle_deg = geometry_report.min_angle_degrees;
    let maximum_angle_deg = geometry_report.max_angle_degrees;
    let physical_residuals = certificate.physical_residuals;
    let balance_residuals = certificate.balance_residuals;
    let topology_errors = geometry_report.topology_errors;
    let dual_errors =
        geometry_report.voronoi_invalid_cells + geometry_report.voronoi_reciprocal_errors;
    let remap_closure_errors = certificate.remap_closure_errors;
    drop(final_mesh);
    log_cmrc_phase(timing_enabled, "artifact_assembly", &mut phase_started);
    let output_m_len = output_mesh.m_points.len();
    let output_w_len = output_mesh.w_points.len();
    let geometric_levels = geometric_levels
        .as_deref()
        .filter(|levels| !levels.is_empty());
    let mpas_widths = if let Some(geo) = geometric_levels {
        let published = region.as_ref().map(|r| r.published(geo));
        let (_, w) =
            certified_gridfile_refine_levels(&output_mesh, published.as_deref().unwrap_or(geo))?;
        certified_mpas_cellwidth(base_nxp, &w)?
    } else {
        certified_mpas_cellwidth(base_nxp, &w_refine_levels)?
    };
    let mpas_context = crate::mpas_gridfile_context::MpasGridfileContext::from_producer(
        &output_mesh,
        mpas_widths,
        base_nxp,
        certified_mpas_step(geometric_levels, delivered_level)?,
        crate::mpas_gridfile_context::MpasWidthSource::CertifiedDeliveredLevels,
    )?;
    let mut coupled_publications = Vec::new();
    let mut coupled_outputs = None;
    let mut raw_output = None;
    let (temporary, landtype_masked_cells) = {
        let mut coupled_hard_center_demand = None;
        {
            let mut writer = BufWriter::new(fs::File::create(&temporary_remap_path)?);
            write_remap_csv(&mut writer, remap.rows())?;
            writer.flush()?;
        }
        let remap_rows = remap.rows().len();
        let remap_entries = remap
            .rows()
            .iter()
            .map(|row| row.sources.len())
            .sum::<usize>();
        drop(remap);
        log_cmrc_phase(timing_enabled, "remap_csv", &mut phase_started);
        fs::write(&temporary_manifest_path, manifest_json)?;
        fs::write(&temporary_ready_marker, format!("{product_outcome}\n"))?;
        let mut published_boundary_edge_flips = 0usize;
        let (
            report,
            landtype_masked_cells,
            topology,
            domain_quality,
            published_geometry,
            region_center_retention,
        ) = if is_domain_export {
            let requested_center_lineages;
            let hard_center_demand;
            {
                let mesh_ref = &output_mesh;
                let (m_pre_export_lineage, w_pre_export_lineage) =
                    certified_gridfile_pre_export_lineages(mesh_ref);
                // The cells the run named outright, as the shared tail takes them
                // (`region_center_demand`): the carve keeps the water bodies they
                // sit in, and the audit below counts any the domain mask removed.
                hard_center_demand = (!requirements.regions.is_empty())
                    .then(|| region_center_demand(&requirements.regions, requested_view, mesh_ref));
                requested_center_lineages = hard_center_demand.as_ref().map(|demand| {
                    let center_lineages = if requested_view == "tri" {
                        &m_pre_export_lineage
                    } else {
                        &w_pre_export_lineage
                    };
                    let mut ids: Vec<i64> = demand
                        .iter()
                        .copied()
                        .zip(center_lineages.iter().copied())
                        .filter_map(|(requested, lineage)| {
                            (requested && lineage > 1).then_some(lineage)
                        })
                        .collect();
                    ids.par_sort_unstable();
                    ids.dedup();
                    ids
                });
                let mut parent_report = crate::write_unstructured_mesh_netcdf_with_metadata(
                    &temporary_source_path,
                    mesh_ref,
                    GridfileMetadataSlices {
                        mpas: Some(&mpas_context),
                        m_lineage: Some(&m_pre_export_lineage),
                        w_lineage: Some(&w_pre_export_lineage),
                        m_refine_level: Some(&m_refine_levels),
                        w_refine_level: Some(&w_refine_levels),
                        open_boundary: open_boundary.as_ref(),
                        ..Default::default()
                    },
                )?;
                parent_report.output = global_parent_path.as_ref().unwrap().clone();
                raw_output = Some(parent_report);
            }
            drop(output_mesh);
            drop(mpas_context);
            let domain_workdir = stage.0.join("domain");
            let output_requires_exact_parent =
                earthmesh_project::ModelFormat::parse_str(config.output_format.trim())
                    .is_some_and(|fmt| fmt.spec().requires_closed_parent_for_regional);
            let allow_boundary_snap = cvsm.is_some() && !output_requires_exact_parent;
            let published = publish_certified_domain_gridfile(
                &temporary_source_path,
                &temporary_path,
                config,
                base_nxp,
                &domain_workdir,
                regional_domain.as_ref(),
                options.angle_contract,
                hard_center_demand.as_deref(),
                allow_boundary_snap,
            )?;
            published_boundary_edge_flips = published.boundary_edge_flips;
            let region_center_retention = if let Some(requested) =
                requested_center_lineages.as_ref()
            {
                let lineages = crate::read_gridfile_cell_lineages(&temporary_path)?;
                let mut published_centers = if requested_view == "tri" {
                    lineages.m
                } else {
                    lineages.w
                };
                if !requested.is_empty() && published_centers.is_empty() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("{owner} published domain lacks center lineage needed to audit requested regions"),
                    ));
                }
                published_centers.par_sort_unstable();
                published_centers.dedup();
                let mut retained = 0usize;
                let mut i = 0usize;
                let mut j = 0usize;
                while i < requested.len() && j < published_centers.len() {
                    match requested[i].cmp(&published_centers[j]) {
                        std::cmp::Ordering::Less => i += 1,
                        std::cmp::Ordering::Greater => j += 1,
                        std::cmp::Ordering::Equal => {
                            retained += 1;
                            i += 1;
                            j += 1;
                        }
                    }
                }
                let dropped = requested.len() - retained;
                if dropped > 0 {
                    eprintln!(
                        "earthmesh_cli: {owner} final domain mask removed {dropped} of {} pre-export cell centers in declared refinement regions",
                        requested.len()
                    );
                }
                Some(serde_json::json!({
                    "scope": "pre_export_cell_centers_in_declared_regions",
                    "requested": requested.len(),
                    "retained": retained,
                    "dropped": dropped,
                }))
            } else {
                None
            };
            (
                published.report,
                is_surface_masked.then_some(published.kept_cells),
                Some(published.topology),
                Some(published.quality_topology),
                Some(published.geometry),
                region_center_retention,
            )
        } else {
            let report = {
                let mesh_ref = &output_mesh;
                if is_coupled_loc && !requirements.regions.is_empty() {
                    coupled_hard_center_demand = Some(region_center_demand(
                        &requirements.regions,
                        requested_view,
                        mesh_ref,
                    ));
                }
                crate::write_unstructured_mesh_netcdf_with_metadata(
                    &temporary_path,
                    mesh_ref,
                    GridfileMetadataSlices {
                        mpas: Some(&mpas_context),
                        m_refine_level: Some(&m_refine_levels),
                        w_refine_level: Some(&w_refine_levels),
                        ..Default::default()
                    },
                )?
            };
            drop(output_mesh);
            drop(mpas_context);
            (report, None, None, None, None, None)
        };
        log_cmrc_phase(
            timing_enabled,
            "domain_export_and_audit",
            &mut phase_started,
        );
        if is_domain_export && requested_view == "tri" {
            let obj = certificate_document
                .as_object_mut()
                .expect("CMRC certificate document is an object");
            obj.insert(
                "published_grid_is_certified_face_subset".to_string(),
                serde_json::Value::from(published_boundary_edge_flips == 0),
            );
            obj.insert(
                "published_grid_boundary_edge_flips".to_string(),
                serde_json::Value::from(published_boundary_edge_flips),
            );
            obj.insert(
                "published_grid_topology_modified".to_string(),
                serde_json::Value::from(published_boundary_edge_flips > 0),
            );
            if published_boundary_edge_flips > 0 {
                obj.insert(
                    "published_grid_lineage_scope".to_string(),
                    serde_json::Value::from(format!(
                        "{pre_export_scope}_canonical_ids_excluding_boundary_flips"
                    )),
                );
            }
        }
        if let Some(published_geometry) = &published_geometry {
            certificate_document
                .as_object_mut()
                .expect("CMRC certificate document is an object")
                .insert(
                    "published_domain_geometry".to_string(),
                    published_geometry.clone(),
                );
        }
        if let Some(retention) = &region_center_retention {
            certificate_document
                .as_object_mut()
                .expect("CMRC certificate document is an object")
                .insert(
                    "published_refinement_region_centers".to_string(),
                    retention.clone(),
                );
        }
        fs::write(
            &temporary_certificate_path,
            serde_json::to_vec_pretty(&certificate_document).map_err(io::Error::other)?,
        )?;
        let landtype_masked_cells = if is_coupled_loc {
            let (kept, coupled) = super::outputs::write_coupled_loc_outputs(
                config,
                source_gridnum_perdegree,
                file_dir,
                base_nxp,
                gridfile_suffix,
                &temporary_path,
                &output_stem,
                coupled_hard_center_demand.as_deref(),
                "certified LOC coupling",
                |destination| {
                    let staged = stage.0.join(destination.file_name().unwrap());
                    coupled_publications.push((staged.clone(), destination.to_path_buf()));
                    staged
                },
            )?;
            coupled_outputs = Some(coupled);
            Some(kept)
        } else {
            landtype_masked_cells
        };
        let resource_json = serde_json::to_vec_pretty(&serde_json::json!({
            "certification_elapsed_ms": started.elapsed().as_millis(),
            "requirement_layers": requirement_layers,
            "requirement_raster_cells": requirements.lattice.is_none().then_some(required_levels.len()),
            "target_voronoi_cells": voronoi_cells,
            "remap_rows": remap_rows,
            "remap_entries": remap_entries,
            "artifact_bytes": {
                "gridfile": fs::metadata(&temporary_path)?.len(),
                "remap": fs::metadata(&temporary_remap_path)?.len(),
                "certificate": fs::metadata(&temporary_certificate_path)?.len(),
                "manifest": fs::metadata(&temporary_manifest_path)?.len(),
            },
            "peak_memory_bytes": serde_json::Value::Null,
            "peak_memory_measurement": "external acceptance harness required",
            "landtype_masked_cells": landtype_masked_cells,
            "landtype_kept_cells": landtype_masked_cells,
            "remap_scope": if is_domain_export { format!("{pre_export_scope}_voronoi") } else { "published_grid_voronoi".to_string() },
            "physical_balance_domain_scope": if is_domain_export { pre_export_scope } else { "published_grid" },
            "published_grid_remap_available": !is_domain_export,
            "published_domain_topology": topology,
            "published_domain_quality_topology": domain_quality.as_ref().map(|(component_count, issues)| serde_json::json!({
                "connected_components": component_count,
                "issues": issues,
            })),
            "published_domain_geometry": published_geometry,
            "published_refinement_region_centers": region_center_retention,
            "elastic_component_epochs": elastic_report_json,
        }))
        .map_err(io::Error::other)?;
        fs::write(&temporary_resources_path, resource_json)?;
        log_cmrc_phase(timing_enabled, "artifact_staging", &mut phase_started);
        (report, landtype_masked_cells)
    };
    let mut publications = vec![
        (
            temporary_certificate_path.as_path(),
            certificate_path.as_path(),
        ),
        (temporary_remap_path.as_path(), remap_path.as_path()),
        (temporary_path.as_path(), output_path.as_path()),
        (temporary_resources_path.as_path(), resources_path.as_path()),
        (temporary_manifest_path.as_path(), manifest_path.as_path()),
    ];
    if let Some(parent) = &global_parent_path {
        publications.push((temporary_source_path.as_path(), parent.as_path()));
    }
    publications.extend(
        coupled_publications
            .iter()
            .map(|(src, dst)| (src.as_path(), dst.as_path())),
    );
    publications.push((temporary_ready_marker.as_path(), ready_marker.as_path()));
    let runtime_state = refined_runtime_state_with_counts(
        config,
        &refine,
        state,
        output_m_len,
        output_w_len,
        pentagons,
        delivered_level + 1,
    )?;

    publish_artifacts(&publications, &[&obsolete_remap_path]).map_err(|error| {
        io::Error::new(
            error.kind(),
            format!("{owner} atomic artifact publication failed: {error}"),
        )
    })?;
    log_cmrc_phase(timing_enabled, "artifact_publish", &mut phase_started);
    let output = crate::UnstructuredMeshWriteReport {
        output: output_path.clone(),
        sjx_points: temporary.sjx_points,
        lbx_points: temporary.lbx_points,
        dimc: temporary.dimc,
    };

    Ok(RefinePipelineRunReport {
        gridinit: None,
        refine,
        regions: requirements.regions,
        max_level: chosen_level,
        realized_max_level: realized.max_level,
        finest_cell_km: realized.finest_cell_km,
        coarsest_cell_km: realized.coarsest_cell_km,
        realized_region_halvings: realized.region_halvings,
        hfield_diagnostics: Default::default(),
        transition_faces: 0,
        spring_nest_passes: 0,
        icon_nest_run: None,
        certified_run: Some(CertifiedRunRecord {
            mode: mode_name.to_string(),
            product_outcome: product_outcome.to_string(),
            safe_fallback_reason: fallback_reason,
            fulfillment: *fulfillment,
            chosen_level,
            delivered_level,
            initial_mother_subdivision: initial_subdivision,
            mother_subdivision: subdivision,
            initial_mother_cells: initial_cells,
            mother_cells,
            attempted_patches,
            accepted_patches,
            removed_vertices,
            removed_faces,
            search_budget_exhausted,
            minimum_angle_deg,
            maximum_angle_deg,
            physical_residuals,
            balance_residuals,
            topology_errors,
            dual_errors,
            remap_closure_errors,
            remap: (!is_domain_export).then(|| remap_path.clone()),
            pre_export_remap: is_domain_export.then_some(remap_path),
            certificate: certificate_path,
            manifest: manifest_path,
            resources: resources_path,
            ready_marker,
        }),
        lepp_adaptive_hybrid: None,
        lepp_post_quality: None,
        spring_nest_iterations: 0,
        raw_output,
        landtype_masked_cells,
        coupled_outputs,
        output,
        runtime_state,
    })
}

/// The gridfile of an open certified mesh -- a built region's final mesh --
/// in `build_certified_cmrc_gridfile`'s layout and arithmetic, without a
/// closed sphere's Voronoi state: a placeholder row, then the sites whose
/// fan closes -- the cells; a site on the open boundary has none -- and the
/// faces, in slot order, each face at the spherical circumcentre `pcvt`
/// puts it at. For `view` "hex" every face with a cell at a corner is kept,
/// its cell-less corners naming the placeholder row, and every cell has its
/// certified cyclic fan, as the closed builder publishes it; those corners
/// are the sites on the open edge, returned beside the mesh with their
/// positions for the model writers (guide 11.116). For "tri" the faces are
/// those with cells at all three corners, and each cell lists the ones it
/// has, in fan order. On a closed mesh both are the closed builder's.
///
/// `radius` is what circumcentres are normalized to; `None` takes `pcvt`'s
/// own choice, the first active site's radius.
pub(super) fn build_open_cmrc_gridfile(
    primal: &MeshState,
    view: &str,
    radius: Option<f64>,
) -> io::Result<(
    crate::UnstructuredMesh,
    Option<crate::open_boundary_sites::OpenBoundarySites>,
)> {
    use earthmesh_mesh::{CartesianPoint, VoronoiError, MESH_STATE_FIRST_ID};
    let invalid = |message: String| io::Error::new(io::ErrorKind::InvalidData, message);
    let id = |row: usize| {
        i32::try_from(row + MESH_STATE_FIRST_ID)
            .map_err(|_| invalid("CMRC gridfile id exceeds i32".into()))
    };
    let mut incident = vec![Vec::new(); primal.vertices().len()];
    for face in primal.active_triangle_slots() {
        for site in primal.triangles()[face] {
            incident[site].push(face);
        }
    }
    // Cells: the sites whose fan closes, with their certified fans.
    let mut fans = vec![None; primal.vertices().len()];
    for site in primal.active_vertex_slots() {
        let seed = *incident[site]
            .first()
            .ok_or_else(|| invalid(format!("CMRC site {site} has no incident face")))?;
        match primal.voronoi_cell_from(site, seed) {
            Ok(cell) => fans[site] = Some(cell.triangles),
            Err(VoronoiError::FanIsOpen { .. }) => {}
            Err(error) => return Err(invalid(error.to_string())),
        }
    }
    let sites = primal
        .active_vertex_slots()
        .filter(|&site| fans[site].is_some())
        .collect::<Vec<_>>();
    let tri = match view.trim() {
        "tri" => true,
        "hex" => false,
        other => {
            return Err(invalid(format!(
                "CMRC view must be tri or hex, got {other}"
            )))
        }
    };
    let faces = primal
        .active_triangle_slots()
        .filter(|&face| {
            let cells = primal.triangles()[face]
                .iter()
                .filter(|&&site| fans[site].is_some())
                .count();
            if tri {
                cells == 3
            } else {
                cells > 0
            }
        })
        .collect::<Vec<_>>();
    let mut site_id = vec![1i32; primal.vertices().len()];
    for (row, &site) in sites.iter().enumerate() {
        site_id[site] = id(row)?;
    }
    let mut face_id = vec![0i32; primal.triangles().len()];
    for (row, &face) in faces.iter().enumerate() {
        face_id[face] = id(row)?;
    }
    let lon_lat = |point: CartesianPoint| {
        let degrees = earthmesh_mesh::xyz_to_lonlat_degrees(point);
        crate::LonLatPoint {
            lon: degrees.lon_degrees,
            lat: degrees.lat_degrees,
        }
    };
    let placeholder = lon_lat(CartesianPoint::new(0.0, 0.0, 0.0));
    let first_site_radius = || {
        primal
            .active_vertex_slots()
            .map(|site| earthmesh_mesh::magnitude(primal.vertices()[site]))
            .find(|radius| radius.is_finite() && *radius > 0.0)
            .ok_or_else(|| invalid("CMRC open mesh has no active site".into()))
    };
    let radius = match radius {
        Some(radius) => radius,
        None => first_site_radius()?,
    };

    // The corners that are no cell, numbered from 1 as first met.
    let mut open_site = vec![0i32; primal.vertices().len()];
    let mut open_points = Vec::new();
    let mut m_corners = vec![[0i32; 3]];
    for &face in &faces {
        let mut corners = [0i32; 3];
        for (slot, site) in primal.triangles()[face].into_iter().enumerate() {
            if fans[site].is_some() {
                continue;
            }
            if open_site[site] == 0 {
                open_points.push(lon_lat(primal.vertices()[site]));
                open_site[site] = i32::try_from(open_points.len())
                    .map_err(|_| invalid("CMRC open edge exceeds i32 sites".into()))?;
            }
            corners[slot] = open_site[site];
        }
        m_corners.push(corners);
    }
    let open_boundary =
        (!open_points.is_empty()).then_some(crate::open_boundary_sites::OpenBoundarySites {
            points: open_points,
            m_corners,
        });

    let mut m_points = Vec::with_capacity(faces.len() + 1);
    let mut m_to_w = Vec::with_capacity(faces.len() + 1);
    m_points.push(placeholder);
    m_to_w.push(earthmesh_core::ItabM::default().iw);
    for &face in &faces {
        let corners = primal.triangles()[face];
        let points = corners.map(|site| primal.vertices()[site]);
        let barycenter = earthmesh_mesh::normalize_cartesian_to_radius(
            CartesianPoint::new(
                (points[0].x + points[1].x + points[2].x) / 3.0,
                (points[0].y + points[1].y + points[2].y) / 3.0,
                (points[0].z + points[1].z + points[2].z) / 3.0,
            ),
            earthmesh_core::EARTH_RADIUS_METERS,
        )?;
        let circumcenter = earthmesh_mesh::spherical_circumcenter_from_barycenter_with_radius(
            barycenter, points, radius,
        )
        .filter(|&circumcenter| {
            earthmesh_mesh::circumcenter_is_local_enough(barycenter, circumcenter, points)
        })
        .ok_or_else(|| invalid(format!("CMRC face {face} has no local circumcentre")))?;
        m_points.push(lon_lat(circumcenter));
        m_to_w.push(corners.map(|site| site_id[site]));
    }

    let width = earthmesh_core::ItabW::default().im.len();
    let mut w_points = Vec::with_capacity(sites.len() + 1);
    let mut w_to_m = Vec::with_capacity(sites.len() + 1);
    let mut n_w_to_m = Vec::with_capacity(sites.len() + 1);
    w_points.push(placeholder);
    w_to_m.push(earthmesh_core::ItabW::default().im.to_vec());
    n_w_to_m.push(1);
    for &site in &sites {
        let fan = fans[site]
            .as_ref()
            .expect("cells have fans")
            .iter()
            .copied()
            .filter(|&face| face_id[face] != 0)
            .collect::<Vec<_>>();
        if fan.len() > width {
            return Err(invalid(format!(
                "CMRC site {site} meets {} faces; the gridfile holds {width}",
                fan.len()
            )));
        }
        let mut row = vec![1; width];
        for (slot, face) in fan.iter().enumerate() {
            row[slot] = face_id[*face];
        }
        w_points.push(lon_lat(primal.vertices()[site]));
        w_to_m.push(row);
        n_w_to_m.push(fan.len() as i32);
    }
    Ok((
        crate::UnstructuredMesh {
            m_points,
            w_points,
            m_to_w,
            w_to_m,
            n_w_to_m,
        },
        open_boundary,
    ))
}

fn sort_and_dedup_stack(slice: &mut [usize]) -> usize {
    slice.sort_unstable();
    let mut out = 0usize;
    for i in 0..slice.len() {
        if out == 0 || slice[i] != slice[out - 1] {
            slice[out] = slice[i];
            out += 1;
        }
    }
    out
}

fn same_unit_direction(
    left: earthmesh_mesh::CartesianPoint,
    right: earthmesh_mesh::CartesianPoint,
) -> bool {
    let left_norm = earthmesh_mesh::magnitude(left);
    let right_norm = earthmesh_mesh::magnitude(right);
    left_norm > 0.0
        && right_norm > 0.0
        && ((left.x / left_norm - right.x / right_norm).powi(2)
            + (left.y / left_norm - right.y / right_norm).powi(2)
            + (left.z / left_norm - right.z / right_norm).powi(2))
        .sqrt()
            <= 1.0e-12
}

/// Build the published closed-sphere `UnstructuredMesh` directly from a
/// certified primal `MeshState` without materializing intermediate
/// `TriangularMesh` or `VoronoiGridState` copies, preserving bit-for-bit
/// arithmetic with `to_triangular_mesh` -> `spherical_voronoi_state` ->
/// `build_certified_cmrc_gridfile`.
pub(super) fn build_certified_cmrc_gridfile_direct(
    primal: &MeshState,
    pentagons: [usize; 12],
) -> io::Result<crate::UnstructuredMesh> {
    let first_id = earthmesh_mesh::MESH_STATE_FIRST_ID;
    let total_sites = primal.vertices().len();
    let is_dense_sites = total_sites >= first_id
        && (first_id..total_sites)
            .into_par_iter()
            .all(|site| primal.is_vertex_live(site));
    let (active_sites, site_remap): (Option<Vec<usize>>, Option<Vec<usize>>) = if is_dense_sites {
        (None, None)
    } else {
        let sites: Vec<usize> = primal.active_vertex_slots().collect();
        let mut remap = vec![0usize; total_sites];
        for (compact, &site) in sites.iter().enumerate() {
            remap[site] = compact + first_id;
        }
        (Some(sites), Some(remap))
    };
    let active_site_count = active_sites
        .as_ref()
        .map_or_else(|| total_sites.saturating_sub(first_id), Vec::len);
    let site_at = |idx: usize| -> usize {
        active_sites
            .as_ref()
            .map_or(first_id + idx, |sites| sites[idx])
    };
    let map_site = |site: usize| -> usize {
        match &site_remap {
            None => {
                if (first_id..total_sites).contains(&site) {
                    site
                } else {
                    0
                }
            }
            Some(remap) => remap.get(site).copied().unwrap_or(0),
        }
    };
    for site in pentagons {
        if map_site(site) == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("pentagon id {site} is not a site of this mesh"),
            ));
        }
    }
    let earth_radius = (0..active_site_count)
        .find_map(|idx| {
            let site = site_at(idx);
            let radius = earthmesh_mesh::magnitude(primal.vertices()[site]);
            (radius.is_finite() && radius > 0.0).then_some(radius)
        })
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "Voronoi grid state has no active W point with a positive radius",
            )
        })?;

    let total_faces = primal.triangles().len();
    let is_dense_faces = total_faces >= first_id
        && (first_id..total_faces)
            .into_par_iter()
            .all(|face| primal.is_triangle_live(face));
    let (active_faces, face_remap): (Option<Vec<usize>>, Option<Vec<usize>>) = if is_dense_faces {
        (None, None)
    } else {
        let faces: Vec<usize> = primal.active_triangle_slots().collect();
        let mut remap = vec![0usize; total_faces];
        for (compact, &face) in faces.iter().enumerate() {
            remap[face] = compact + first_id;
        }
        (Some(faces), Some(remap))
    };
    let active_face_count = active_faces
        .as_ref()
        .map_or_else(|| total_faces.saturating_sub(first_id), Vec::len);
    let face_at = |idx: usize| -> usize {
        active_faces
            .as_ref()
            .map_or(first_id + idx, |faces| faces[idx])
    };
    let map_face = |face: usize| -> usize {
        match &face_remap {
            None => {
                if (first_id..total_faces).contains(&face) {
                    face
                } else {
                    0
                }
            }
            Some(remap) => remap.get(face).copied().unwrap_or(0),
        }
    };

    let seed_by_site: Vec<std::sync::atomic::AtomicUsize> = (0..total_sites)
        .into_par_iter()
        .map(|_| std::sync::atomic::AtomicUsize::new(usize::MAX))
        .collect();
    if let Some(faces) = active_faces.as_ref() {
        faces.par_chunks(65_536).for_each(|chunk| {
            for &face in chunk {
                for site in primal.triangles()[face] {
                    seed_by_site[site].fetch_min(face, std::sync::atomic::Ordering::Relaxed);
                }
            }
        });
    } else {
        let num_chunks = active_face_count.div_ceil(65_536);
        (0..num_chunks).into_par_iter().for_each(|chunk_idx| {
            let start = first_id + chunk_idx * 65_536;
            let end = (start + 65_536).min(total_faces);
            for face in start..end {
                for site in primal.triangles()[face] {
                    seed_by_site[site].fetch_min(face, std::sync::atomic::Ordering::Relaxed);
                }
            }
        });
    }

    let lon_lat = |point: earthmesh_mesh::CartesianPoint| {
        let degrees = earthmesh_mesh::xyz_to_lonlat_degrees(point);
        crate::LonLatPoint {
            lon: degrees.lon_degrees,
            lat: degrees.lat_degrees,
        }
    };
    let placeholder = lon_lat(earthmesh_mesh::CartesianPoint::new(0.0, 0.0, 0.0));

    let mut m_points = vec![placeholder; active_face_count + 1];
    let mut m_to_w = vec![earthmesh_core::ItabM::default().iw; active_face_count + 1];
    (0..active_face_count)
        .into_par_iter()
        .zip(m_points[1..].par_iter_mut())
        .zip(m_to_w[1..].par_iter_mut())
        .try_for_each(|((idx, point_out), mw_out)| -> io::Result<()> {
            let face = face_at(idx);
            let corners = primal.triangles()[face];
            let mapped = corners.map(&map_site);
            if mapped.contains(&0)
                || mapped[0] == mapped[1]
                || mapped[1] == mapped[2]
                || mapped[0] == mapped[2]
            {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("CMRC primal face {face} has invalid or duplicate corners"),
                ));
            }
            *mw_out = [
                i32::try_from(mapped[0]).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "CMRC site id exceeds i32")
                })?,
                i32::try_from(mapped[1]).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "CMRC site id exceeds i32")
                })?,
                i32::try_from(mapped[2]).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "CMRC site id exceeds i32")
                })?,
            ];
            let points = corners.map(|site| primal.vertices()[site]);
            let bary_raw = earthmesh_mesh::CartesianPoint::new(
                (points[0].x + points[1].x + points[2].x) / 3.0,
                (points[0].y + points[1].y + points[2].y) / 3.0,
                (points[0].z + points[1].z + points[2].z) / 3.0,
            );
            let barycenter = earthmesh_mesh::normalize_cartesian_to_radius(
                bary_raw,
                earthmesh_core::EARTH_RADIUS_METERS,
            )?;
            let circumcenter = earthmesh_mesh::spherical_circumcenter_from_barycenter_with_radius(
                barycenter,
                points,
                earth_radius,
            )
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("CMRC face {face} has degenerate spherical circumcenter"),
                )
            })?;
            if !earthmesh_mesh::circumcenter_is_local_enough(barycenter, circumcenter, points) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("CMRC face {face} has a non-local spherical circumcenter"),
                ));
            }
            let expected = earthmesh_mesh::spherical_circumcenter_from_barycenter(bary_raw, points)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        earthmesh_mesh::VoronoiError::CircumcentreUndefined { triangle: face },
                    )
                })?;
            if !same_unit_direction(expected, circumcenter) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "CMRC published dual vertex {face} differs from the certified circumcentre"
                    ),
                ));
            }
            *point_out = lon_lat(circumcenter);
            Ok(())
        })?;

    let width = earthmesh_core::ItabW::default().im.len();
    let mut w_points = vec![placeholder; active_site_count + 1];
    let mut n_w_to_m = vec![1i32; active_site_count + 1];
    let w_to_m = rayon::iter::once(Ok(earthmesh_core::ItabW::default().im.to_vec()))
        .chain(
            (0..active_site_count)
                .into_par_iter()
                .zip(w_points[1..].par_iter_mut())
                .zip(n_w_to_m[1..].par_iter_mut())
                .map_init(
                    || Vec::with_capacity(8),
                    |fan, ((idx, point_out), degree_out)| -> io::Result<Vec<i32>> {
                        let site = site_at(idx);
                        let seed = seed_by_site[site].load(std::sync::atomic::Ordering::Relaxed);
                        if seed == usize::MAX {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("CMRC certified primal site {site} has no incident face"),
                            ));
                        }
                        primal
                            .triangle_fan_into(site, seed, fan)
                            .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
                        if let Some((start, _)) = fan.iter().enumerate().min_by_key(|(_, &t)| t) {
                            fan.rotate_left(start);
                        }
                        let degree = fan.len();
                        if degree == 0 || degree > width {
                            return Err(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!(
                                    "CMRC site {site} has Voronoi degree {degree}; gridfile holds 1..={width}"
                                ),
                            ));
                        }
                        *point_out = lon_lat(primal.vertices()[site]);
                        *degree_out = i32::try_from(degree).map_err(|_| {
                            io::Error::new(io::ErrorKind::InvalidData, "CMRC degree exceeds i32")
                        })?;
                        let mut row = vec![1i32; width];
                        for (slot, &face) in fan.iter().enumerate() {
                            let mapped_face = map_face(face);
                            if mapped_face == 0 {
                                return Err(io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    format!("CMRC site {site} fan references inactive face {face}"),
                                ));
                            }
                            row[slot] = i32::try_from(mapped_face).map_err(|_| {
                                io::Error::new(io::ErrorKind::InvalidData, "CMRC face id exceeds i32")
                            })?;
                        }
                        Ok(row)
                    },
                ),
        )
        .collect::<io::Result<Vec<Vec<i32>>>>()?;

    let total_fan_entries: usize = n_w_to_m[1..].par_iter().map(|&deg| deg as usize).sum();
    if total_fan_entries != active_face_count * 3 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "CMRC closed dual incidence mismatch: sum of vertex degrees {total_fan_entries} != 3 * faces ({})",
                active_face_count * 3
            ),
        ));
    }

    Ok(crate::UnstructuredMesh {
        m_points,
        w_points,
        m_to_w,
        w_to_m,
        n_w_to_m,
    })
}

pub(super) fn build_certified_cmrc_gridfile(
    primal: &MeshState,
    state: &earthmesh_mesh::VoronoiGridState,
) -> io::Result<crate::UnstructuredMesh> {
    let mut output = gridfile_mesh_from_one_based_state(&state.grid, &state.tabs)?;
    let active_sites: Vec<usize> = primal.active_vertex_slots().collect();
    let mut site_remap = vec![0usize; primal.vertices().len()];
    for (compact, &site) in active_sites.iter().enumerate() {
        site_remap[site] = compact + earthmesh_mesh::MESH_STATE_FIRST_ID;
    }
    let active_faces: Vec<usize> = primal.active_triangle_slots().collect();
    let total_faces = primal.triangles().len();
    let is_dense_faces = total_faces == active_faces.len() + earthmesh_mesh::MESH_STATE_FIRST_ID;
    let face_remap: Vec<usize> = if is_dense_faces {
        (0..total_faces)
            .into_par_iter()
            .map(|face| {
                if face >= earthmesh_mesh::MESH_STATE_FIRST_ID {
                    face
                } else {
                    0
                }
            })
            .collect()
    } else {
        let mut map = vec![0usize; total_faces];
        for (compact, &face) in active_faces.iter().enumerate() {
            map[face] = compact + earthmesh_mesh::MESH_STATE_FIRST_ID;
        }
        map
    };
    let seed_by_site: Vec<std::sync::atomic::AtomicUsize> = (0..primal.vertices().len())
        .map(|_| std::sync::atomic::AtomicUsize::new(usize::MAX))
        .collect();
    active_faces.par_chunks(65_536).for_each(|chunk| {
        for &face in chunk {
            for site in primal.triangles()[face] {
                seed_by_site[site].fetch_min(face, std::sync::atomic::Ordering::Relaxed);
            }
        }
    });
    if let Some(&first_missing) = active_sites.iter().find(|&&site| {
        let published_site = site_remap[site];
        published_site > state.grid.nwa || published_site >= state.tabs.w.len()
    }) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("CMRC published dual is missing primal site {first_missing}"),
        ));
    }
    let site_rows_start = earthmesh_mesh::MESH_STATE_FIRST_ID - 1;
    let site_rows_end = site_rows_start + active_sites.len();
    if site_rows_end > output.w_to_m.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "CMRC published Voronoi cell table has insufficient rows",
        ));
    }
    active_sites
        .par_iter()
        .zip(output.w_to_m[site_rows_start..site_rows_end].par_iter_mut())
        .try_for_each(|(&site, w_row)| -> io::Result<()> {
            let published_site = site_remap[site];
            let published = earthmesh_mesh::CartesianPoint::new(
                state.grid.xew[published_site],
                state.grid.yew[published_site],
                state.grid.zew[published_site],
            );
            if !same_unit_direction(primal.vertices()[site], published) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("CMRC published site {site} differs from the certified primal"),
                ));
            }
            let raw_im = &state.tabs.w[published_site].im;
            let mut pub_stack = [0usize; 16];
            let mut pub_heap = Vec::new();
            let pub_slice: &[usize] = if raw_im.len() <= 16 {
                let mut n = 0usize;
                for &face in raw_im {
                    if face >= 2 {
                        pub_stack[n] = face as usize;
                        n += 1;
                    }
                }
                let dedup = sort_and_dedup_stack(&mut pub_stack[..n]);
                &pub_stack[..dedup]
            } else {
                pub_heap.extend(
                    raw_im
                        .iter()
                        .copied()
                        .filter(|&face| face >= 2)
                        .map(|face| face as usize),
                );
                pub_heap.sort_unstable();
                pub_heap.dedup();
                &pub_heap
            };
            if pub_slice.is_empty() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("CMRC published Voronoi cell {site} has no incident face"),
                ));
            }
            let seed = seed_by_site[site].load(std::sync::atomic::Ordering::Relaxed);
            if seed == usize::MAX {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("CMRC certified primal site {site} has no incident face"),
                ));
            }
            let cell = primal
                .voronoi_cell_from(site, seed)
                .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
            let mut cert_stack = [0usize; 16];
            let mut cert_heap = Vec::new();
            let cert_slice: &[usize] = if cell.triangles.len() <= 16 {
                for (i, &face) in cell.triangles.iter().enumerate() {
                    cert_stack[i] = face_remap[face];
                }
                let dedup = sort_and_dedup_stack(&mut cert_stack[..cell.triangles.len()]);
                &cert_stack[..dedup]
            } else {
                cert_heap.extend(cell.triangles.iter().map(|&face| face_remap[face]));
                cert_heap.sort_unstable();
                cert_heap.dedup();
                &cert_heap
            };
            if pub_slice != cert_slice {
                let published_faces: BTreeSet<usize> = pub_slice.iter().copied().collect();
                let certified_faces: BTreeSet<usize> = cert_slice.iter().copied().collect();
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("CMRC published Voronoi cell {site} has incident faces {published_faces:?}, certified {certified_faces:?}"),
                ));
            }
            // The generic state carries incident-face adjacency; native W cells
            // require the certified cyclic fan, not just the same unordered set.
            // This conversion emits one placeholder row, so canonical id maps to id-1.
            let row = published_site - 1;
            if output.n_w_to_m[row] as usize != cell.degree() || cell.degree() > w_row.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("CMRC published Voronoi cell {site} has inconsistent degree"),
                ));
            }
            w_row.fill(1);
            for (slot, face) in cell.triangles.iter().enumerate() {
                w_row[slot] = i32::try_from(face_remap[*face]).map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidData, "CMRC face id exceeds i32")
                })?;
            }
            Ok(())
        })?;

    active_faces
        .par_iter()
        .try_for_each(|&face| -> io::Result<()> {
            let published_face = face_remap[face];
            if published_face > state.grid.nma || published_face >= state.tabs.m.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("CMRC published dual is missing primal face {face}"),
                ));
            }
            let expected = primal
                .circumcentre(face)
                .map_err(|error| io::Error::new(io::ErrorKind::InvalidData, error))?;
            let published = earthmesh_mesh::CartesianPoint::new(
                state.grid.xem[published_face],
                state.grid.yem[published_face],
                state.grid.zem[published_face],
            );
            if !same_unit_direction(expected, published) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "CMRC published dual vertex {face} differs from the certified circumcentre"
                    ),
                ));
            }
            let raw_iw = &state.tabs.m[published_face].iw;
            let mut pub_stack = [0usize; 8];
            let mut plen = 0usize;
            for &site in raw_iw {
                if site >= 2 {
                    if plen >= pub_stack.len() {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("CMRC published dual vertex {face} has different primal sites"),
                        ));
                    }
                    pub_stack[plen] = site as usize;
                    plen += 1;
                }
            }
            let pub_len = sort_and_dedup_stack(&mut pub_stack[..plen]);
            let mut tri_sites = primal.triangles()[face].map(|site| site_remap[site]);
            let tri_len = sort_and_dedup_stack(&mut tri_sites);
            if pub_stack[..pub_len] != tri_sites[..tri_len] {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("CMRC published dual vertex {face} has different primal sites"),
                ));
            }
            Ok(())
        })?;
    Ok(output)
}

/// Separate source provenance from the effective raster that is still hard-certified.
pub(super) struct CertifiedRequirementPlan {
    regions: Vec<RefinementRegion>,
    nlon: usize,
    nlat: usize,
    effective_levels: Vec<usize>,
    // None for threshold/hydro sources: partial raw provenance would be misleading.
    raw_region_levels: Option<Vec<usize>>,
    threshold_provenance: Option<serde_json::Value>,
    conservative_global_bound: bool,
    /// Composed from at least one refinement source: criteria, named regions
    /// or hydro targets.
    sourced: bool,
    /// Composed inside a regional domain rather than over the globe.
    domain_scoped: bool,
    /// Named regions dropped because they never reach the domain.
    regions_outside_domain: usize,
    /// The lattice requirement field of merge criteria (guide 11.111); when
    /// set it is the requirement, and the raster is an unused placeholder.
    lattice: Option<earthmesh_refine_certified::requirement::heterogeneity::HeterogeneityField>,
    /// What the merge criteria read and found, for the certificate.
    lattice_record: Option<super::certified_merge::MergeRecord>,
}

impl CertifiedRequirementPlan {
    fn uniform() -> Self {
        Self {
            regions: Vec::new(),
            nlon: 4,
            nlat: 2,
            effective_levels: vec![0; 8],
            raw_region_levels: Some(vec![0; 8]),
            threshold_provenance: None,
            conservative_global_bound: false,
            sourced: false,
            domain_scoped: false,
            regions_outside_domain: 0,
            lattice: None,
            lattice_record: None,
        }
    }

    /// The level the finest mother is built at: the lattice field's, or the
    /// raster's highest.
    fn chosen_level(&self) -> usize {
        match &self.lattice {
            Some(field) => field.levels(),
            None => self.effective_levels.iter().copied().max().unwrap_or(0),
        }
    }

    /// The requested levels the fulfillment report counts: the raster's
    /// samples, or the leaves of the merge criteria's own mesh.
    fn requested_levels(&self) -> Vec<usize> {
        match &self.lattice {
            Some(field) => field
                .leaves_per_level()
                .iter()
                .enumerate()
                .flat_map(|(level, &leaves)| std::iter::repeat_n(level, leaves))
                .collect(),
            None => self.effective_levels.clone(),
        }
    }

    /// Valid source samples the threshold criteria read, when they report any;
    /// summed over criteria, as the demand plan counts them.
    fn threshold_valid_samples(&self) -> Option<u64> {
        let criteria = self.threshold_provenance.as_ref()?["criteria"].as_array()?;
        let counts = criteria
            .iter()
            .filter_map(|criterion| criterion["raw_support"]["valid_source_samples"].as_u64())
            .collect::<Vec<_>>();
        (!counts.is_empty()).then(|| counts.iter().sum())
    }

    /// A requirement of level 0 everywhere: refinement was enabled and nothing
    /// asks for it -- the criteria found nothing over their thresholds, or on
    /// a regional run all the demand lies outside the domain. Reverse
    /// coarsening would build the level-1 mother only to coarsen all of it
    /// back, and gave up on Yunnan's 1.47M cells as CompressionIncomplete,
    /// when the certified level-0 mother is the answer -- as it is on every
    /// other backend (guide 11.98). Criteria that read no valid sample are
    /// said so rather than refused: an ocean domain judged by a land-type
    /// criterion reads none, and CMRC delivered there before.
    fn nothing_requested(&self) {
        let place = if self.domain_scoped {
            "in the regional domain"
        } else {
            "anywhere"
        };
        let why = match self.threshold_valid_samples() {
            Some(0) => format!(
                "the enabled criteria read no valid source sample {place} (check that their \
                 sources cover it)"
            ),
            Some(samples) => format!(
                "the enabled criteria read {samples} valid source samples {place} and none of \
                 them meets a threshold at this resolution"
            ),
            None => format!("the requirement asks for no refinement {place}"),
        };
        eprintln!(
            "earthmesh_cli: warning: refinement was requested, but {why}; the certified mother \
             is delivered unrefined"
        );
    }

    fn layer_report(
        &self,
        elastic: Option<&earthmesh_refine_certified::coarsen::ElasticCmrcReport>,
        rings: usize,
    ) -> serde_json::Value {
        let histogram = |levels: &[usize]| {
            let mut counts = std::collections::BTreeMap::<usize, usize>::new();
            for &level in levels {
                *counts.entry(level).or_default() += 1;
            }
            counts
        };
        let graph_scheduling_target = serde_json::json!({
            "status": if elastic.is_some() { "applied" } else { "not_applied" },
            "scope": "initial_mother_voronoi_cells_after_raster_overlap_and_graph_gradation",
            "histogram": elastic.map(|report| &report.requested_histogram),
            "gradation_rings_per_level": elastic.map(|_| rings),
        });
        if let Some(lattice) = &self.lattice_record {
            return serde_json::json!({
                "policy": "lattice_requirement_remains_hard",
                "requirement_scope": "regional_domain",
                "lattice": lattice,
                "graph_scheduling_target": graph_scheduling_target,
            });
        }
        serde_json::json!({
            "policy": "effective_raster_remains_hard",
            "requirement_scope": if self.domain_scoped { "regional_domain" } else { "global" },
            "regions_outside_domain": self.regions_outside_domain,
            "raw_source_raster": {
                "status": if self.raw_region_levels.is_some() { "available" } else { "unavailable_threshold_or_hydro" },
                "scope": "canonical_region_sample_centers_quantized_not_analytic_coverage",
                "histogram": self.raw_region_levels.as_deref().map(histogram),
            },
            "threshold_sources": self.threshold_provenance.as_ref(),
            "effective_source_raster": {
                "scope": "gradient_limited_composed_sources_with_conservative_bounds",
                "histogram": histogram(&self.effective_levels),
                "conservative_global_bound": self.conservative_global_bound,
                "raised_samples_over_raw": self.raw_region_levels.as_ref().map(|raw| {
                    raw.iter().zip(&self.effective_levels).filter(|(r, e)| e > r).count()
                }),
            },
            "raster_grid": { "nlon": self.nlon, "nlat": self.nlat },
            "graph_scheduling_target": graph_scheduling_target,
        })
    }
}

/// The requirement raster's sample centres that lie in `domain`, as
/// `(i, j, lon, lat)`.
fn domain_sample_centers(
    domain: &GridRegion,
    nlon: usize,
    nlat: usize,
) -> Vec<(usize, usize, f64, f64)> {
    let prepared = domain.prepared();
    let mut inside = Vec::new();
    for j in 0..nlat {
        let lat = -90.0 + (j as f64 + 0.5) * 180.0 / nlat as f64;
        for i in 0..nlon {
            let lon = -180.0 + (i as f64 + 0.5) * 360.0 / nlon as f64;
            if prepared.contains(lon, lat) {
                inside.push((i, j, lon, lat));
            }
        }
    }
    inside
}

/// Whether `region` asks anything of a mesh that keeps only `domain`: one of
/// its own points lies in the domain (a region smaller than a raster cell
/// holds no sample centre), or a sample centre of the domain lies in it.
fn region_reaches_domain(
    region: &RefinementRegion,
    domain: &GridRegion,
    domain_samples: &[(usize, usize, f64, f64)],
) -> bool {
    let own_points = match region {
        RefinementRegion::Circle { center, .. } => vec![*center],
        RefinementRegion::Bbox {
            west_degrees,
            east_degrees,
            south_degrees,
            north_degrees,
            ..
        } => {
            let span = (east_degrees - west_degrees).rem_euclid(360.0);
            vec![earthmesh_mesh::LonLatDegrees::new(
                west_degrees + span / 2.0,
                (south_degrees + north_degrees) / 2.0,
            )]
        }
        RefinementRegion::Corridor { points, .. } | RefinementRegion::Polygon { points, .. } => {
            points.clone()
        }
    };
    own_points
        .iter()
        .any(|point| domain.contains(point.lon_degrees, point.lat_degrees))
        || domain_samples.iter().any(|&(_, _, lon, lat)| {
            region.contains_lonlat_canonical(earthmesh_mesh::LonLatDegrees::new(lon, lat))
        })
}

pub(super) fn certified_requirement_plan(
    contents: &str,
    config: &EarthmeshConfig,
    refine: &RefineConfig,
    base_nxp: usize,
    specified_level: usize,
    calculated_level: usize,
    domain: Option<&GridRegion>,
) -> io::Result<CertifiedRequirementPlan> {
    let is_cvsm = config.refine_backend.trim().eq_ignore_ascii_case("cvsm");
    let owner = if is_cvsm { "CVSM" } else { "CMRC" };
    if crate::adaptive_refine::read_adaptive_refine_options(contents)?.is_some() {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!(
                "{owner} CriterionNotCertifiable: &adaptive demand has no final-cell certificate"
            ),
        ));
    }
    if native_grid_refinement_requested(contents, config.mesh_type.trim())? {
        return Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!("{owner} CriterionNotCertifiable: native ngrids/nsfcgrids are not certified requirement sources"),
        ));
    }

    let configured_hfield = crate::hfield_refine::read_hfield_refine_options(contents)?;
    let mut hfield = configured_hfield.clone().unwrap_or_default();
    let hydro_cap = if is_cvsm {
        crate::certified_options::read_cvsm_options(contents)?
            .maximum_level
            .clamp(1, 20) as u8
    } else {
        5
    };
    let hydro_level = configured_hfield
        .as_ref()
        .map(|opts| {
            crate::hydro_refinement_adapter::hydro_target_max_level_with_cap(opts, hydro_cap)
        })
        .transpose()?
        .unwrap_or(0);
    let mesh_type = config.mesh_type.trim();
    let has_threshold_sources =
        refine.refine_cal && crate::hfield_refine::has_threshold_hfield_sources(refine, mesh_type);

    let specified_regions = if refine.refine_spc {
        read_method_c_specified_refinement_regions(refine, specified_level, base_nxp, false)?
    } else {
        Vec::new()
    };
    let calculated_region_prefix = refine.mask_refine_cal_fprefix.trim().trim_end_matches('/');
    let has_configured_calculated_regions =
        !matches!(calculated_region_prefix, "" | "/tmp" | "none");
    let calculated_regions =
        if refine.refine_cal && (!has_threshold_sources || has_configured_calculated_regions) {
            read_method_c_calculated_refinement_regions(
                refine,
                calculated_level,
                has_threshold_sources,
            )?
        } else {
            Vec::new()
        };
    if (refine.refine_spc || refine.refine_cal || hydro_level > 0)
        && specified_regions.is_empty()
        && calculated_regions.is_empty()
        && !has_threshold_sources
        && hydro_level == 0
    {
        return Err(io::Error::new(
            io::ErrorKind::NotFound,
            format!("{owner} found no certifiable specified, calculated, threshold, or hydro requirement source"),
        ));
    }

    // Upgrade default 720x360 (~55 km) HField raster for deep CVSM runs (L >= 5)
    // BEFORE filtering regional domains so small/boundary-straddling regions
    // are tested at the final raster resolution rather than the coarse default.
    let base_m = hfield.base_m.unwrap_or_else(|| {
        2.0 * std::f64::consts::PI * earthmesh_hfield::EARTH_RADIUS_METERS / (5.0 * base_nxp as f64)
    });
    let preliminary_max_level = specified_level
        .max(calculated_level)
        .max(hydro_level)
        .max(1);
    let preliminary_field_max = hfield.max_level.unwrap_or(preliminary_max_level);
    let auto_upgrade_raster = is_cvsm
        && !configured_hfield
            .as_ref()
            .is_some_and(|opts| opts.explicit_raster_shape);
    if auto_upgrade_raster {
        let (nlon, nlat) =
            crate::hfield_refine::default_cvsm_hfield_shape(base_m, preliminary_field_max);
        hfield.nlon = nlon;
        hfield.nlat = nlat;
    }

    // A regional run publishes its domain alone, yet the requirement set the
    // mother's depth and its coarsening over the whole globe: Yunnan at 40 km
    // (soil k_s) built a level-1 mother of 1.47M cells for demand in northern
    // Vietnam, then published 595. Composed inside the domain, demand
    // elsewhere no longer reaches the mother, and a named region that never
    // touches the domain asks nothing of this mesh.
    let domain_samples =
        domain.map(|domain| domain_sample_centers(domain, hfield.nlon, hfield.nlat));
    let mut regions_outside_domain = 0;
    let (specified_regions, calculated_regions) = match (domain, &domain_samples) {
        (Some(domain), Some(samples)) => {
            let named = specified_regions.len() + calculated_regions.len();
            let reaching = |regions: Vec<RefinementRegion>| {
                regions
                    .into_iter()
                    .filter(|region| region_reaches_domain(region, domain, samples))
                    .collect::<Vec<_>>()
            };
            let (specified, calculated) =
                (reaching(specified_regions), reaching(calculated_regions));
            regions_outside_domain = named - specified.len() - calculated.len();
            if regions_outside_domain > 0 {
                if specified.is_empty()
                    && calculated.is_empty()
                    && !has_threshold_sources
                    && hydro_level == 0
                {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "{owner}: all {named} refinement region(s) lie outside the regional domain, \
                             so none of them asks anything of the mesh this run publishes"
                        ),
                    ));
                }
                eprintln!(
                    "earthmesh_cli: warning: {owner} ignores {regions_outside_domain} of {named} \
                     refinement region(s): they lie outside the regional domain"
                );
            }
            (specified, calculated)
        }
        _ => (specified_regions, calculated_regions),
    };
    let specified_requested_max = specified_regions
        .iter()
        .map(earthmesh_mesh::RefinementRegion::level)
        .max()
        .unwrap_or(0);
    let calculated_requested_max = calculated_regions
        .iter()
        .map(earthmesh_mesh::RefinementRegion::level)
        .max()
        .unwrap_or(0);
    let mut regions = specified_regions;
    regions.extend(calculated_regions);
    if regions.is_empty() && !has_threshold_sources && hydro_level == 0 {
        return Ok(CertifiedRequirementPlan::uniform());
    }

    let source_max_level = specified_level
        .max(calculated_level)
        .max(hydro_level)
        .max(1);
    let field_max_level = hfield.max_level.unwrap_or(source_max_level);
    let quantized_max_level = u8::try_from(field_max_level).map_err(|_| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{owner} h-field maximum level must fit u8"),
        )
    })?;
    if auto_upgrade_raster {
        let (nlon, nlat) = crate::hfield_refine::default_cvsm_hfield_shape(base_m, field_max_level);
        hfield.nlon = nlon;
        hfield.nlat = nlat;
    }
    // The requirement every raster route starts from (`compose_requirement`);
    // what follows -- quantizing it at the base, and raising what a
    // certificate cannot see between raster samples -- is CMRC's own reading.
    let requirement = crate::hfield_refine::compose_requirement(
        &regions,
        refine,
        mesh_type,
        config,
        base_m,
        &hfield,
        calculated_level.clamp(1, field_max_level),
        domain,
        base_m,
    )?;
    let threshold_provenance = has_threshold_sources.then_some(requirement.threshold_report);
    let field = requirement.field;
    let mut levels = field
        .level_map(base_m, quantized_max_level)?
        .into_iter()
        .map(usize::from)
        .collect::<Vec<_>>();
    // Do not mistake a region-only subset for the raw demand of a mixed-source run.
    let raw_region_levels = if !has_threshold_sources && hfield.hydro_target_paths().is_none() {
        let mask = domain.map(|domain| {
            crate::hfield_refine::HfieldDomainMask::new(field.nlon(), field.nlat(), domain)
        });
        Some(
            crate::hfield_refine::build_raw_region_hfield(
                &regions,
                base_m,
                field.nlon(),
                field.nlat(),
                mask.as_ref(),
            )?
            .level_map(base_m, quantized_max_level)?
            .into_iter()
            .map(usize::from)
            .collect(),
        )
    } else {
        None
    };
    let mut conservative_global_bound = false;
    // A sub-raster specified region can fall between HField sample centers.
    // The safe-mother path is global, so retaining its declared level is the
    // conservative bound and costs no additional geometric machinery. Over a
    // regional domain the bound is the domain's: the rest is carved away.
    let raise = |levels: &mut Vec<usize>, level: usize| -> bool {
        match domain {
            Some(domain) => {
                let centers = domain_sample_centers(domain, field.nlon(), field.nlat());
                if centers.is_empty() {
                    return false;
                }
                for (i, j, ..) in centers {
                    let at = &mut levels[j * field.nlon() + i];
                    *at = (*at).max(level);
                }
                true
            }
            None => {
                levels.fill(level);
                !levels.is_empty()
            }
        }
    };
    let specified_target = specified_requested_max.min(field_max_level);
    let calculated_target = calculated_requested_max.min(field_max_level);
    if specified_target > 0 && levels.iter().copied().max().unwrap_or(0) < specified_target {
        if !raise(&mut levels, specified_target) {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!(
                    "{owner} CriterionNotCertifiable: regional domain has no HField sample centers on the {}x{} requirement raster to certify requested refinement level {specified_target}",
                    field.nlon(),
                    field.nlat()
                ),
            ));
        }
        conservative_global_bound = true;
    }
    if calculated_target > 0 && levels.iter().copied().max().unwrap_or(0) < calculated_target {
        if !raise(&mut levels, calculated_target) {
            return Err(io::Error::new(
                io::ErrorKind::Unsupported,
                format!(
                    "{owner} CriterionNotCertifiable: regional domain has no HField sample centers on the {}x{} requirement raster to certify requested refinement level {calculated_target}",
                    field.nlon(),
                    field.nlat()
                ),
            ));
        }
        conservative_global_bound = true;
    }
    Ok(CertifiedRequirementPlan {
        regions,
        nlon: field.nlon(),
        nlat: field.nlat(),
        effective_levels: levels,
        raw_region_levels,
        threshold_provenance,
        conservative_global_bound,
        sourced: true,
        domain_scoped: domain.is_some(),
        regions_outside_domain,
        lattice: None,
        lattice_record: None,
    })
}

/// The merge criteria as the requirement plan: the lattice field is the
/// requirement, the raster an unused placeholder (`certified_merge`).
fn certified_merge_plan(
    merge: &CertifiedMergeOptions,
    base_nxp: usize,
    domain: &GridRegion,
    maximum_level: usize,
) -> io::Result<CertifiedRequirementPlan> {
    let requirement =
        super::certified_merge::merge_requirement(merge, base_nxp, domain, maximum_level)?;
    Ok(CertifiedRequirementPlan {
        lattice: Some(requirement.field),
        lattice_record: Some(requirement.record),
        sourced: true,
        domain_scoped: true,
        ..CertifiedRequirementPlan::uniform()
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::certified_options::{CertifiedDelivery, CertifiedMode, CertifiedRunOptions};
    use std::collections::BTreeMap;

    #[test]
    fn local_update_admission_is_explicit_and_mixed_coupled_only() {
        let config = EarthmeshConfig {
            refine: true,
            mask_domain_global: true,
            mesh_type: "atmosmesh".into(),
            mode_grid: "hex".into(),
            output_format: "MPAS".into(),
            ..EarthmeshConfig::default()
        };
        let options = CertifiedRunOptions {
            mode: CertifiedMode::ReverseCoarsening,
            delivery: CertifiedDelivery::Coupled,
            angle_contract: earthmesh_refine_certified::AngleContractId::DomainQuality38To82V1,
            ..CertifiedRunOptions::default()
        };
        for levels in [vec![0, 1], vec![0, 1, 2]] {
            validate_local_update_mode(&config, &options, &levels).expect("mixed scope");
        }
        for levels in [vec![], vec![0], vec![1, 1], vec![0, 3]] {
            assert!(validate_local_update_mode(&config, &options, &levels).is_err());
        }
        for rejected in [
            EarthmeshConfig {
                mask_domain_global: false,
                ..config.clone()
            },
            EarthmeshConfig {
                refine: false,
                ..config.clone()
            },
            EarthmeshConfig {
                mesh_type: "oceanmesh".into(),
                ..config.clone()
            },
            EarthmeshConfig {
                mode_grid: "tri".into(),
                ..config.clone()
            },
            EarthmeshConfig {
                output_format: "FVCOM".into(),
                ..config.clone()
            },
        ] {
            assert!(validate_local_update_mode(&rejected, &options, &[0, 1]).is_err());
        }
        for rejected in [
            CertifiedRunOptions {
                mode: CertifiedMode::SafeMotherOnly,
                ..options
            },
            CertifiedRunOptions {
                delivery: CertifiedDelivery::Hex,
                ..options
            },
            CertifiedRunOptions {
                angle_contract: earthmesh_refine_certified::AngleContractId::LegacyStrict40To80,
                ..options
            },
        ] {
            assert!(validate_local_update_mode(&config, &rejected, &[0, 1]).is_err());
        }
    }
    #[test]
    fn calculated_zero_mask_does_not_force_a_quiet_threshold_to_refine() {
        let root = std::env::temp_dir().join(format!("cmrc_quiet_cal_mask_{}", std::process::id()));
        std::fs::create_dir_all(&root).unwrap();
        let mask = root.join("mask.nml");
        std::fs::write(&mask, "bbox_num = 1\nbbox_refine = 0\n0 90 90 0\n").unwrap();
        let land = root.join("land.nc");
        let mut file = crate::create_netcdf_quiet(&land).unwrap();
        file.add_dimension("longitude", 8).unwrap();
        file.add_dimension("latitude", 4).unwrap();
        file.add_variable::<i8>("landtype", &["longitude", "latitude"])
            .unwrap()
            .put_values(&[1_i8; 32], (.., ..))
            .unwrap();
        drop(file);
        let config = EarthmeshConfig {
            mesh_type: "landmesh".into(),
            landtype_file: land.display().to_string(),
            ..EarthmeshConfig::default()
        };
        let mut refine = RefineConfig {
            refine_cal: true,
            max_iter_cal: 2,
            refine_num_landtypes: true,
            th_num_landtypes: 10,
            mask_refine_cal_type: "bbox".into(),
            mask_refine_cal_fprefix: mask.display().to_string(),
            ..RefineConfig::default()
        };
        let contents = "&hfield\n NL%hfield_nlon=8\n NL%hfield_nlat=4\n/\n";
        let plan = certified_requirement_plan(contents, &config, &refine, 144, 0, 2, None).unwrap();
        assert!(
            plan.regions.is_empty(),
            "evaluation mask is not a hard demand"
        );
        assert!(plan.effective_levels.iter().all(|&level| level == 0));
        assert!(!plan.conservative_global_bound);
        let report = plan
            .threshold_provenance
            .as_ref()
            .expect("quiet threshold still reports provenance");
        assert_eq!(report["scope"], "threshold_only_before_gradient");
        assert!(report["criteria"].is_array());
        let layers = plan.layer_report(None, 3);
        assert_eq!(
            layers["threshold_sources"]["scope"],
            "threshold_only_before_gradient"
        );
        assert!(!layers["threshold_sources"]
            .to_string()
            .contains("composition_timing_ms"));
        let repeat =
            certified_requirement_plan(contents, &config, &refine, 144, 0, 2, None).unwrap();
        assert_eq!(layers, repeat.layer_report(None, 3));
        // Preserve the named-region-only contract when there is no threshold.
        refine.refine_num_landtypes = false;
        let plan = certified_requirement_plan(contents, &config, &refine, 144, 0, 2, None).unwrap();
        assert_eq!(plan.regions.len(), 1);
        assert_eq!(plan.effective_levels.iter().max(), Some(&2));
        assert!(plan.threshold_provenance.is_none());
        assert!(plan.layer_report(None, 3)["threshold_sources"].is_null());
        std::fs::remove_dir_all(root).unwrap();
    }

    #[test]
    fn a_regional_requirement_is_composed_inside_its_domain() {
        // A 5-degree raster, a domain of 20 degrees, level-2 circles in and far
        // outside it.
        let contents = "&hfield\n NL%hfield_nlon=72\n NL%hfield_nlat=36\n/\n";
        let config = EarthmeshConfig::default();
        let circles = |chain: &str| RefineConfig {
            refine_spc: true,
            max_iter_spc: 2,
            mask_refine_spc_type: "circle".into(),
            mask_refine_spc_fprefix: format!("inline:circles:{chain}"),
            ..RefineConfig::default()
        };
        let domain = GridRegion::Bbox {
            west: 0.0,
            east: 20.0,
            north: 20.0,
            south: 0.0,
        };
        let level_at = |plan: &CertifiedRequirementPlan, lon: f64, lat: f64| {
            let i = ((lon + 180.0) / 360.0 * plan.nlon as f64) as usize;
            let j = ((lat + 90.0) / 180.0 * plan.nlat as f64) as usize;
            plan.effective_levels[j * plan.nlon + i]
        };
        let plan = |refine: &RefineConfig, domain: Option<&GridRegion>| {
            certified_requirement_plan(contents, &config, refine, 144, 2, 0, domain)
        };

        let both = circles("lon=10,lat=10,radius_km=600;lon=100,lat=10,radius_km=600");
        let global = plan(&both, None).unwrap();
        assert!(!global.domain_scoped);
        assert_eq!(global.regions.len(), 2);
        assert_eq!(level_at(&global, 100.0, 10.0), 2);
        let regional = plan(&both, Some(&domain)).unwrap();
        assert!(regional.domain_scoped);
        assert_eq!(
            (regional.regions.len(), regional.regions_outside_domain),
            (1, 1)
        );
        assert_eq!(level_at(&regional, 10.0, 10.0), 2);
        assert_eq!(
            level_at(&regional, 100.0, 10.0),
            0,
            "demand outside the domain no longer reaches the mother"
        );
        let report = regional.layer_report(None, 3);
        assert_eq!(report["requirement_scope"], "regional_domain");
        assert_eq!(report["regions_outside_domain"], 1);

        // The far circle alone asks nothing of the mesh the run publishes.
        let error = plan(&circles("lon=100,lat=10,radius_km=600"), Some(&domain))
            .err()
            .expect("a run whose regions all miss the domain is refused");
        assert!(
            error
                .to_string()
                .contains("lie outside the regional domain"),
            "{error}"
        );

        // A circle between sample centres keeps its level: over the domain,
        // no longer over the globe.
        let tiny = circles("lon=10,lat=10,radius_km=20");
        let bounded = plan(&tiny, Some(&domain)).unwrap();
        assert!(bounded.conservative_global_bound);
        assert_eq!(level_at(&bounded, 12.5, 12.5), 2);
        assert_eq!(level_at(&bounded, 100.0, 10.0), 0);
        let unbounded = plan(&tiny, None).unwrap();
        assert!(unbounded.effective_levels.iter().all(|&level| level == 2));

        // When a specified mask asks for level 1 below a higher max_iter_spc cap (2),
        // the conservative bound must honor the requested level (1), not inflate to the cap (2).
        let root = std::env::temp_dir().join(format!("earthmesh_cmrc_cap_{}", std::process::id()));
        std::fs::create_dir_all(&root).unwrap();
        let close_nml = root.join("close_level1.nml");
        std::fs::write(
            &close_nml,
            "close_num = 4\nclose_refine = 1\n10.1 10.1\n10.3 10.1\n10.3 10.3\n10.1 10.3\n",
        )
        .unwrap();
        let close_refine = RefineConfig {
            refine_spc: true,
            max_iter_spc: 2,
            mask_refine_spc_type: "close".into(),
            mask_refine_spc_fprefix: close_nml.display().to_string(),
            ..RefineConfig::default()
        };
        let close_plan =
            certified_requirement_plan(contents, &config, &close_refine, 144, 2, 0, None).unwrap();
        assert_eq!(close_plan.effective_levels.iter().max(), Some(&1));
        assert!(close_plan.conservative_global_bound);
        std::fs::remove_dir_all(root).unwrap();
    }

    /// By address, a domain delivers the base faces the whole base finds:
    /// boxes (across the dateline and round a pole too), circles, polygons
    /// and unions, larger and smaller than a face.
    fn pentagon_slots(grid: &earthmesh_refine_certified::MotherGrid) -> [usize; 12] {
        let mut slots = [0; 12];
        for (slot, address) in grid.addresses.iter().enumerate() {
            if let Some(earthmesh_refine_certified::VertexAddress::IcosahedronVertex(vertex)) =
                address
            {
                slots[*vertex as usize] = slot;
            }
        }
        slots
    }

    /// On a closed mesh the open builder publishes exactly what the closed
    /// builder does, through the sphere's Voronoi state and `pcvt`.
    #[test]
    fn the_open_builder_publishes_a_closed_mesh_as_the_closed_builder_does() {
        for n in [1, 2, 4, 7] {
            let grid = earthmesh_refine_certified::MotherGrid::generate(n).unwrap();
            let triangular = grid
                .mesh
                .to_triangular_mesh(pentagon_slots(&grid), None)
                .unwrap();
            let state = spherical_voronoi_state(&triangular).unwrap();
            let closed = build_certified_cmrc_gridfile(&grid.mesh, &state).unwrap();
            for view in ["tri", "hex"] {
                let open = build_open_cmrc_gridfile(&grid.mesh, view, None).unwrap().0;
                assert_eq!(open, closed, "n {n} {view}");
            }
        }
    }

    /// On a built region the cells are the sites whose fan closes, each
    /// published as the whole mesh publishes it; boundary sites have no row.
    /// The hex view keeps every face with a cell at a corner (the others'
    /// corners naming the placeholder), the tri view the faces with cells at
    /// all three -- each at the whole mesh's circumcentre.
    #[test]
    fn an_open_meshs_cells_are_published_as_the_whole_meshs() {
        use earthmesh_refine_certified::mother_grid::{lattice, region};
        use earthmesh_refine_certified::TriangleAddress;
        let n = 8;
        let whole = earthmesh_refine_certified::MotherGrid::generate(n).unwrap();
        let start = whole
            .triangle_addresses
            .iter()
            .flatten()
            .copied()
            .nth(70)
            .unwrap();
        let mut built = BTreeSet::from([start]);
        for _ in 0..3 {
            for face in built.clone() {
                built.extend(lattice::faces_around(face).unwrap());
            }
        }
        let part =
            earthmesh_refine_certified::MotherGrid::generate_faces(n, built.clone()).unwrap();
        let index = part.region.as_ref().unwrap();
        let numbering = region::GlobalNumbering::new(n);
        let whole_rows = build_open_cmrc_gridfile(&whole.mesh, "hex", None)
            .unwrap()
            .0;
        // The whole mesh's first site is the rank-0 lattice vertex.
        let radius = earthmesh_mesh::magnitude(whole.mesh.vertices()[2]);
        // Whole-mesh rows by address and by origin.
        let mut whole_face_row = BTreeMap::new();
        for (row, slot) in whole.mesh.active_triangle_slots().enumerate() {
            whole_face_row.insert(whole.triangle_addresses[slot].unwrap(), row + 1);
        }
        let whole_site_row = |slot: usize| {
            whole
                .mesh
                .active_vertex_slots()
                .position(|s| s == slot)
                .unwrap()
                + 1
        };
        let boundary = index.outer_boundary();
        for view in ["tri", "hex"] {
            let rows = build_open_cmrc_gridfile(&part.mesh, view, Some(radius))
                .unwrap()
                .0;
            // Faces: which are kept, and where.
            let mut face_of_row = BTreeMap::<usize, TriangleAddress>::new();
            let mut kept = 0;
            for slot in part.mesh.active_triangle_slots() {
                let corners = part.mesh.triangles()[slot];
                let cells = corners
                    .iter()
                    .filter(|site| !boundary.contains(site))
                    .count();
                if (view == "tri" && cells < 3) || cells == 0 {
                    continue;
                }
                kept += 1;
                let address = part.triangle_addresses[slot].unwrap();
                face_of_row.insert(kept, address);
                assert_eq!(
                    rows.m_points[kept],
                    whole_rows.m_points[whole_face_row[&address]]
                );
            }
            assert_eq!(rows.m_points.len(), kept + 1, "{view}");
            // Cells: the sites off the boundary, in slot order.
            let cells = part
                .mesh
                .active_vertex_slots()
                .filter(|site| !boundary.contains(site))
                .collect::<Vec<_>>();
            assert_eq!(rows.w_points.len(), cells.len() + 1, "{view}");
            let mut trimmed = 0;
            for (row, &slot) in cells.iter().enumerate() {
                let whole_row = whole_site_row(numbering.rank(index.origin(slot).unwrap()) + 2);
                assert_eq!(rows.w_points[row + 1], whole_rows.w_points[whole_row]);
                let fan = rows.w_to_m[row + 1][..rows.n_w_to_m[row + 1] as usize]
                    .iter()
                    .map(|&id| face_of_row[&(id as usize - 1)])
                    .collect::<Vec<_>>();
                let whole_fan = whole_rows.w_to_m[whole_row]
                    [..whole_rows.n_w_to_m[whole_row] as usize]
                    .iter()
                    .map(|&id| {
                        *whole_face_row
                            .iter()
                            .find(|(_, &r)| r as i32 + 1 == id)
                            .unwrap()
                            .0
                    })
                    .collect::<Vec<_>>();
                if view == "hex" {
                    assert_eq!(fan, whole_fan);
                } else {
                    // The tri view drops the faces at boundary sites, in order.
                    let kept_whole = whole_fan
                        .iter()
                        .copied()
                        .filter(|face| face_of_row.values().any(|kept| kept == face))
                        .collect::<Vec<_>>();
                    assert_eq!(fan, kept_whole);
                    trimmed += usize::from(fan.len() < whole_fan.len());
                }
            }
            if view == "tri" {
                assert!(trimmed > 10, "{trimmed} cells lose boundary faces");
            }
            // Every face corner names a cell or, in hex, the placeholder.
            for triangle in &rows.m_to_w[1..] {
                for &corner in triangle {
                    assert!(corner >= 1 && (corner as usize) < rows.w_points.len() + 1);
                    assert!(view == "hex" || corner >= 2);
                }
            }
        }
    }

    #[test]
    fn direct_closed_builder_matches_voronoi_state_builder_bit_for_bit() {
        for n in [1, 2, 4, 7] {
            let grid = earthmesh_refine_certified::MotherGrid::generate(n).unwrap();
            let pentagons = pentagon_slots(&grid);
            let triangular = grid.mesh.to_triangular_mesh(pentagons, None).unwrap();
            let state = spherical_voronoi_state(&triangular).unwrap();
            let reference = build_certified_cmrc_gridfile(&grid.mesh, &state).unwrap();
            let direct = build_certified_cmrc_gridfile_direct(&grid.mesh, pentagons).unwrap();
            assert_eq!(direct.m_points, reference.m_points, "m_points n={n}");
            assert_eq!(direct.w_points, reference.w_points, "w_points n={n}");
            assert_eq!(direct.m_to_w, reference.m_to_w, "m_to_w n={n}");
            assert_eq!(direct.w_to_m, reference.w_to_m, "w_to_m n={n}");
            assert_eq!(direct.n_w_to_m, reference.n_w_to_m, "n_w_to_m n={n}");
        }

        // Also test a coarsened multi-level mesh with inactive holes and pentagon/hexagon/heptagon mix.
        let mut levels = vec![0usize; 32 * 16];
        for row in 4..12 {
            for col in 8..20 {
                levels[row * 32 + col] = 1;
            }
        }
        let raster = earthmesh_refine_certified::RasterLevelField::new(32, 16, levels).unwrap();
        let options = CertifiedRunOptions {
            mode: CertifiedMode::ReverseCoarsening,
            delivery: CertifiedDelivery::Coupled,
            angle_contract: earthmesh_refine_certified::AngleContractId::DomainQuality38To82V1,
            ..CertifiedRunOptions::default()
        };
        let built = build_certified_construction::<usize>(
            8, 1, &options, &raster, 200_000, None, false, None, None,
        )
        .expect("mixed coarsened certified mesh");
        let certified_primal = built.geometry.primal();
        let triangular = certified_primal
            .to_triangular_mesh(built.pentagons, None)
            .unwrap();
        let state = spherical_voronoi_state(&triangular).unwrap();
        let reference = build_certified_cmrc_gridfile(certified_primal, &state).unwrap();
        let direct =
            build_certified_cmrc_gridfile_direct(certified_primal, built.pentagons).unwrap();
        assert_eq!(direct, reference, "mixed coarsened mesh bit-for-bit parity");
    }

    #[test]
    fn regional_domain_with_no_hfield_sample_centers_fails_instead_of_dropping_demand() {
        let contents = "&hfield\n NL%hfield_nlon=4\n NL%hfield_nlat=2\n/\n";
        let config = EarthmeshConfig {
            refine: true,
            refine_backend: "cvsm".into(),
            ..EarthmeshConfig::default()
        };
        let refine = RefineConfig {
            refine_spc: true,
            max_iter_spc: 1,
            mask_refine_spc_type: "circle".into(),
            mask_refine_spc_fprefix: "inline:circle:lon=0,lat=0,radius_km=300".into(),
            ..RefineConfig::default()
        };
        let domain = GridRegion::Bbox {
            west: -20.0,
            east: 20.0,
            south: -20.0,
            north: 20.0,
        };
        let err = certified_requirement_plan(contents, &config, &refine, 16, 1, 0, Some(&domain))
            .err()
            .expect("empty domain sample centers must be rejected");
        assert_eq!(err.kind(), io::ErrorKind::Unsupported);
        assert!(err.to_string().contains("CriterionNotCertifiable"), "{err}");
    }

    #[test]
    fn suppressed_highest_peak_keeps_native_step_and_mpas_nominal_width_in_sync() {
        let dir = std::env::temp_dir().join(format!("earthmesh_mpas_peak_{}", std::process::id()));
        let config = EarthmeshConfig {
            nxp: 4,
            mesh_type: "atmosmesh".into(),
            output_format: "MPAS".into(),
            mode_grid: "hex".into(),
            mask_domain_global: true,
            refine: false,
            ..Default::default()
        };
        // Inject a single suppressed peak at the construction/delivery boundary
        // so this regression does not depend on a particular SCVT relaxation.
        let (mut refinement, mesh) =
            refine_with_certified("", &config, CertifiedRunOptions::default(), 1_000).unwrap();
        let displayed = refinement.delivered_levels.levels();
        assert_eq!(refinement.delivered_level, 0);
        let (m, w) = certified_gridfile_refine_levels(&mesh, displayed).unwrap();
        let mut geometry = displayed.to_vec();
        geometry[0] = 1;
        refinement.geometric_levels = Some(geometry);
        let run = deliver_certified(
            refinement,
            mesh,
            CellRefineLevels { m, w },
            RealizedResolution {
                max_level: 0,
                finest_cell_km: 0.0,
                coarsest_cell_km: 0.0,
                region_halvings: 0.0,
            },
            &config,
            &dir,
            None,
        )
        .unwrap();
        let native = crate::mpas_gridfile_context::read_mpas_gridfile_context(&run.output.output)
            .unwrap()
            .unwrap();
        assert_eq!(native.step, 2);
        assert_eq!(native.density_reference_width_km, 960.0);
        let (mpas, _) = crate::mpas_gridfile_writers::write_mpas_from_final_gridfile(
            &run.output.output,
            dir.join("mpas"),
            earthmesh_project::ModelFormat::Mpas,
        )
        .unwrap();
        let nominal = netcdf::open(mpas)
            .unwrap()
            .variable("nominalMinDc")
            .unwrap()
            .get_values::<f64, _>(..)
            .unwrap();
        assert_eq!(
            nominal,
            vec![960.0 / earthmesh_core::EARTH_RADIUS_METERS * 1000.0]
        );
        fs::remove_dir_all(dir).unwrap();
    }

    #[test]
    fn certified_mpas_cellwidth_reflects_geometric_levels_not_suppressed_display_levels() {
        let base_width = 7680.0 / 16.0;
        let geometric_w = vec![0, 0, 1, 0];
        let suppressed_w = vec![0, 0, 0, 0];
        let widths_geo = certified_mpas_cellwidth(16, &geometric_w).unwrap();
        let widths_sup = certified_mpas_cellwidth(16, &suppressed_w).unwrap();
        assert_eq!(widths_geo[2], base_width / 2.0);
        assert_eq!(widths_sup[2], base_width);
        let step = certified_mpas_step(Some(&[0, 0, 1, 0]), 0).unwrap();
        assert_eq!(step, 2);
        assert_eq!(widths_geo[2], base_width / 2_f64.powi(step as i32 - 1));
        assert_eq!(certified_mpas_step(None, 2).unwrap(), 3);
        assert_eq!(certified_mpas_step(Some(&[]), 2).unwrap(), 3);
        assert!(certified_mpas_step(Some(&[usize::MAX]), 0).is_err());
    }
}
