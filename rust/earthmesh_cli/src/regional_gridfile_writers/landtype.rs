use crate::classify_area_judge_landtype_one_based;
use crate::ensure_leading_mask_postproc_placeholder;
use crate::finalize_mask_postproc_layout_with_reindex_report;
use crate::mask_postproc_layout_from_unstructured_mesh;
use crate::read_unstructured_mesh_netcdf;
use crate::sample_landtype_values_for_points_one_based;
use crate::write_unstructured_mesh_netcdf_with_metadata;
use crate::AreaJudgeLandtypeClass;
use earthmesh_mesh::retain_edge_connected_components_with_hard_demand_one_based;
use std::io;
use std::path::Path;
use std::time::Instant;

use super::levels::{final_method_c_metadata_for_mask_postproc, refine_levels_from_gridfile};

/// Carve a gridfile to land-only or ocean-only cells from a land-type NetCDF.
///
/// This is the direct, post-run counterpart of the data_preprocess/Area_judge
/// sea-land classification: sample each grid cell centre against `landtype_file`,
/// keep land cells for `landmesh`, keep ocean cells for `oceanmesh`, then use the
/// existing mask-postproc finalization path so connectivity is compacted and
/// renumbered consistently. Returns the number of cells kept.
pub fn write_landtype_masked_gridfile(
    input_gridfile: impl AsRef<Path>,
    output_gridfile: impl AsRef<Path>,
    landtype_file: impl AsRef<Path>,
    gridnum_perdegree: usize,
    mode_grid: &str,
    mesh_type: &str,
) -> io::Result<usize> {
    write_landtype_masked_gridfile_with_refine_levels(
        input_gridfile,
        output_gridfile,
        landtype_file,
        gridnum_perdegree,
        mode_grid,
        mesh_type,
        None,
        None,
        false,
        None,
    )
}

/// As [`write_landtype_masked_gridfile`], plus the carve-time topology cleanup.
///
/// `hard_center_demand` marks cell centres a run named outright, by one-based
/// centre id. A component holding one survives whatever its size: a refinement
/// circle over a small bay produces exactly the disjoint piece the
/// largest-component rule deletes, and nothing would report that the region the
/// run asked for is gone.
///
/// `retain_largest_ocean_component` drops every `oceanmesh` cell outside the
/// largest edge-connected piece of the carved domain — the narrow bays and river
/// mouths a centre-sample carve leaves behind as orphan cells or vertex-only
/// contacts. It is ignored for `landmesh`, where disjoint pieces are islands and
/// must survive.
#[allow(clippy::too_many_arguments)]
pub fn write_landtype_masked_gridfile_with_refine_levels(
    input_gridfile: impl AsRef<Path>,
    output_gridfile: impl AsRef<Path>,
    landtype_file: impl AsRef<Path>,
    gridnum_perdegree: usize,
    mode_grid: &str,
    mesh_type: &str,
    m_refine_level: Option<&[i32]>,
    w_refine_level: Option<&[i32]>,
    retain_largest_ocean_component: bool,
    hard_center_demand: Option<&[bool]>,
) -> io::Result<usize> {
    let keep_land = match mesh_type.trim() {
        "landmesh" => true,
        "oceanmesh" => false,
        other => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("landtype masked gridfile supports landmesh or oceanmesh, got {other}"),
            ));
        }
    };
    let timing_enabled = std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
    let log_phase = |phase: &str, started: &mut Instant| {
        if timing_enabled {
            eprintln!(
                "earthmesh_cli: cmrc_timing phase={phase} elapsed_ms={}{}",
                started.elapsed().as_millis(),
                earthmesh_delivery::format_cmrc_memory_suffix()
            );
            *started = Instant::now();
        }
    };
    let mut phase_started = Instant::now();
    let input_gridfile = input_gridfile.as_ref();
    let mesh = read_unstructured_mesh_netcdf(input_gridfile)?;
    log_phase("landtype_read", &mut phase_started);
    let raw_layout = mask_postproc_layout_from_unstructured_mesh(&mesh, mode_grid)?;
    let write_empty_obc = if !keep_land && mode_grid.trim() == "tri" {
        let input = crate::unstructured_mesh_support::check_unstructured_mesh_topology(&mesh);
        input.is_consistent() && input.boundary_loop_count == 0
    } else {
        false
    };
    drop(mesh);
    let raw_points = raw_layout.ustr_points;
    let layout = ensure_leading_mask_postproc_placeholder(raw_layout);
    log_phase("landtype_layout", &mut phase_started);
    let landtype_values = sample_landtype_values_for_points_one_based(
        landtype_file,
        gridnum_perdegree,
        &layout.center_points[2..],
    )?;
    log_phase("landtype_sample", &mut phase_started);

    let mut is_in_domain = vec![-1i32; layout.ustr_points];
    let mut kept = 0usize;
    if !is_in_domain.is_empty() {
        is_in_domain[0] = 0;
    }
    if is_in_domain.len() > 1 {
        is_in_domain[1] = 0;
    }
    for (i, landtype_value) in (2..layout.ustr_points).zip(landtype_values) {
        let is_land = matches!(
            classify_area_judge_landtype_one_based(landtype_value),
            AreaJudgeLandtypeClass::Land
        );
        if is_land == keep_land {
            is_in_domain[i] = 1;
            kept += 1;
        }
    }
    if kept == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("{mesh_type} landtype mask kept no cells"),
        ));
    }
    if retain_largest_ocean_component && !keep_land {
        let aligned_demand = hard_center_demand.map(|demand| {
            super::regional::align_mask_postproc_hard_demand(demand, raw_points, layout.ustr_points)
        });
        let retention = retain_edge_connected_components_with_hard_demand_one_based(
            &mut is_in_domain,
            &layout.center_neighbors,
            &layout.center_neighbor_counts,
            &layout.vertex_neighbors,
            &layout.vertex_neighbor_counts,
            aligned_demand.as_deref().unwrap_or(&[]),
        )?;
        if !retention.removed_cell_ids.is_empty() {
            eprintln!(
                "earthmesh_cli: ocean carve dropped {} cell(s) ({} from pinched vertex fans) \
                 to keep the largest connected water body ({} components, {} cells retained)",
                retention.removed_cell_ids.len(),
                retention.non_manifold_removed_cell_count,
                retention.component_count,
                retention.retained_cell_count
            );
        }
        if retention.demanded_component_removed_cell_count > 0 {
            // A named water body the domain does not reach. Only the largest
            // connected body is kept, because a model that wants one domain
            // cannot use fifty; saying how much was given up is what keeps that
            // from reading as success.
            eprintln!(
                "earthmesh_cli: ocean carve dropped {} demanded cell(s) in water bodies not \
                 connected to the main domain; refine them as a separate regional mesh if they \
                 are needed",
                retention.demanded_component_removed_cell_count
            );
        }
        if retention.demanded_isolated_removed_cell_count > 0 {
            // Named regions that came out of the carve as single cells. They
            // cannot be kept -- a cell with no edge neighbour fails the orphan
            // gate and exchanges nothing with the mesh -- but losing a region
            // the run asked for is worth saying out loud.
            eprintln!(
                "earthmesh_cli: ocean carve dropped {} demanded cell(s) that were left with no \
                 neighbour; those refinement regions came out too thin for this resolution",
                retention.demanded_isolated_removed_cell_count
            );
        }
        kept = retention.retained_cell_count;
    }
    log_phase("landtype_components", &mut phase_started);
    let mut report =
        finalize_mask_postproc_layout_with_reindex_report(&layout, &is_in_domain, mode_grid)?;
    let ustr_points = layout.ustr_points;
    drop(layout);
    log_phase("landtype_finalize", &mut phase_started);
    let mut source_metadata = refine_levels_from_gridfile(input_gridfile)?;
    if let Some(levels) = m_refine_level {
        source_metadata.m = levels.to_vec();
    }
    if let Some(levels) = w_refine_level {
        source_metadata.w = levels.to_vec();
    }
    let mut final_metadata = final_method_c_metadata_for_mask_postproc(
        mode_grid,
        &report,
        &is_in_domain,
        ustr_points,
        &source_metadata,
    )?;
    drop(is_in_domain);
    drop(source_metadata);
    report.final_data = earthmesh_mesh::MaskPostprocFinalData {
        points_final: 0,
        bounds_final: 0,
        center_coordinates_final: Vec::new(),
        vertex_coordinates_final: Vec::new(),
        center_neighbors_final: Vec::new(),
        vertex_neighbors_final: Vec::new(),
        center_neighbor_counts_final: Vec::new(),
        vertex_neighbor_counts_final: Vec::new(),
    };
    report.vertex_reindex = earthmesh_mesh::VertexReindex {
        sorted_vertices: Vec::new(),
        vertex_mapping: Vec::new(),
    };
    if mode_grid.trim() == "tri" {
        // A carve can leave a vertex where the surviving cells fall into more
        // than one fan -- the mesh pinches to a point there, which the
        // `non_manifold_vertex_fan` gate rejects. Duplicating the vertex splits
        // the fans apart and keeps every cell; deleting the smaller fan also
        // clears the pinch but throws away cells the carve had decided to keep,
        // and on a demanded region that is the loss this whole path exists to
        // prevent.
        let duplicate_sources =
            crate::unstructured_mesh_support::split_non_manifold_triangle_vertex_fans(
                &mut report.mesh,
            )?;
        final_metadata.duplicate_w_vertices(&duplicate_sources)?;
    }
    write_unstructured_mesh_netcdf_with_metadata(
        &output_gridfile,
        &report.mesh,
        final_metadata.slices(),
    )?;
    log_phase("landtype_write", &mut phase_started);
    if write_empty_obc {
        // Carving a closed sphere leaves only coastline: no boundary is open,
        // and FVCOM treats every unlisted boundary as a wall. Say so in the
        // file, because final delivery refuses a bounded mesh whose context is
        // absent -- absent means "never classified", not "none open". A
        // bounded input keeps it absent: its inherited cut edges may be open,
        // and nothing here can tell.
        crate::obc_boundary_io::write_gridfile_obc_order(output_gridfile.as_ref(), &[])?;
    }
    Ok(kept)
}
