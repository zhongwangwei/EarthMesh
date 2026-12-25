//! The output layer: what a refined mesh becomes on disk.
//!
//! The gridfile mesh types, their NetCDF reading and writing, and the records
//! a gridfile carries beside the mesh (the h-field a run marked from, the
//! nominal MPAS widths). Nothing here depends on a refinement backend or on
//! how the demand was produced -- `scripts/check_architecture.py` holds that
//! -- so every backend's mesh is written the same way. See
//! docs/architecture_layering_audit_2026-09-25.md, step 5.

pub use earthmesh_geometry::coordinate_types;
pub mod fs_support;
pub mod hfield_gridfile_context;
pub mod mpas_gridfile_context;
pub mod netcdf_io;
pub mod unstructured_mesh_io;
pub mod unstructured_mesh_support;

pub mod atomic_output;
pub use earthmesh_mesh::boundary_model;
pub mod colm_coupling_csv;
pub mod colm_coupling_netcdf;
pub mod colm_manifest_writer;
pub mod colm_package_io;
pub mod colm_surface_reader;
pub mod colm_template_writers;
pub mod colm_types;
pub mod contain_io;
pub mod fvcom_mesh_writer;
pub mod grid_production_adapters;
pub mod grid_quality_global;
pub mod gridfile_levels;
pub mod gridfile_lineage;
pub mod gridfile_output_writers;
pub mod gridfile_quality_input;
pub mod hydro_delivery_manifest;
pub mod hydro_delivery_qa;
pub mod hydro_workflow_types;
// Hydro delivery products: cell masks, river-corridor intersections and the
// reports that evaluate a run (moved from the input layer, which only reads).
pub mod hydro_delivery_common;
pub mod hydro_delivery_complete_mask;
pub mod hydro_delivery_intersections;
pub mod hydro_refinement_eval;
pub mod hydro_sweep_ranking;
pub use hydro_delivery_common::{
    format_coupling_number, read_text_maybe_gzip, HYDRO_EARTH_RADIUS_M,
};
pub use hydro_delivery_complete_mask::write_complete_cell_mask_geojson;
pub use hydro_delivery_intersections::write_earthmesh_intersection_geojson;
pub use hydro_delivery_intersections::{geometry_outer_rings, json_node_to_string};
pub mod icon_writer;
pub mod json_support;
pub mod mask_postproc_layout;
pub mod mask_postproc_ocean;
pub mod mask_postproc_patchtypes;
pub mod mask_postproc_types;
pub mod mask_postproc_writers;
pub mod mesh_conversion_gridfile_state;
pub mod mesh_conversion_iap;
pub mod mesh_conversion_support;
pub mod mesh_metric_writers;
pub mod model_delivery_registry;
pub mod mpas_edge_index_io;
pub mod mpas_full_writer;
pub mod mpas_graph_info_writer;
pub mod mpas_gridfile_writers;
pub mod mpas_mesh_types;
pub mod mpas_netcdf_rows;
pub mod mpas_regional_connectivity;
pub mod mpas_simple_writer;
pub mod mpas_subset;
pub mod mpas_topology;
pub mod mpas_topology_checker;
pub mod mpas_unstructured_mesh_builders;
pub mod obc_boundary_io;
pub mod open_boundary_sites;
pub mod quality_global_writer;
pub use colm_package_io::{
    write_colm_coupling_netcdf_from_csv, write_colm_package_delivery_manifest_with_quality,
};
pub use colm_types::{
    ColmCouplingNetcdfWriteReport, ColmForcingTemplateNetcdfWriteReport,
    ColmRestartTemplateNetcdfWriteReport, ColmSurfaceClassPoint, ColmSurfaceCounts,
};
pub use contain_io::validate_contain_mesh;
pub use contain_io::{
    read_contain_netcdf, write_flat_contain_netcdf, ContainMesh, ContainWriteReport,
    FlatContainMesh,
};
pub use coordinate_types::{
    lat_values, lon_values, GridRegion, LonLatBounds, LonLatPoint, PreparedGridRegion,
};
pub use earthmesh_mesh::LonLatDegrees;
pub use fs_support::ensure_parent_dir;
pub use fvcom_mesh_writer::{
    fvcom_mesh_2dm_output_path, write_fvcom_from_final_gridfile, write_fvcom_native_dat_from_2dm,
    write_fvcom_ns_records, FvcomMesh2dmWriteReport, FvcomNativeDatWriteReport,
};
pub use model_delivery_registry::{
    ModelDeliveryAdapter, ModelDeliveryOutcome, ModelDeliveryPolicy, ModelDeliveryRegistry,
    ModelDeliveryRequest,
};
pub use grid_production_adapters::{
    get_area_from_unstructured_gridfile, get_area_from_unstructured_mesh,
    get_edge_from_unstructured_gridfile, get_edge_from_unstructured_mesh,
};
pub use gridfile_output_writers::{
    write_mpas_mesh_from_netcdf_inputs, write_mpas_mesh_from_netcdf_inputs_with_format,
    write_mpas_simple_mesh_from_netcdf_inputs,
    write_mpas_simple_mesh_from_netcdf_inputs_with_format,
};
pub use gridfile_quality_input::{
    quality_input_from_gridfile, quality_input_from_gridfile_hex,
    quality_input_from_gridfile_hex_native,
    quality_input_from_gridfile_hex_native_without_neighbors,
    quality_input_from_gridfile_hex_without_neighbors,
    quality_input_from_gridfile_without_neighbors, read_gridfile_cell_lineages,
    read_gridfile_mesh_points,
};
pub use hydro_workflow_types::{HydroMeshQaCheck, HydroMeshQaReport, HydroWorkflowReport};
pub use icon_writer::{
    validate_icon_nest_set, write_icon_from_final_gridfile,
    write_icon_from_final_gridfile_with_parent, write_icon_grid_netcdf, write_icon_nest_set,
    IconGridWriteReport, IconNestFileReport, ICON_NEST_BOUNDARY_DEPTH, ICON_SPHERE_RADIUS_METERS,
};
pub use json_support::{
    geojson_feature_nodes, json_escape_string, json_node_to_f64, json_node_to_usize, json_number,
    json_string_array, json_string_usize_map, json_usize_f64_map, json_usize_f64_map_node,
    json_usize_map, JsonNode, JsonParser,
};
pub use mask_postproc_layout::ensure_leading_mask_postproc_placeholder;
pub use mask_postproc_layout::{
    finalize_mask_postproc_layout_with_reindex_report, mask_postproc_layout_from_unstructured_mesh,
    read_mask_postproc_domain_inputs, write_mask_postproc_final_gridfile,
};
pub use mask_postproc_ocean::{
    apply_ocean_mask_sea_ratio_one_based, renew_mask_postproc_ocean_domain_one_based,
};
pub use mask_postproc_patchtypes::{
    build_earth_patchtypes_one_based, build_land_patchtypes_one_based,
    write_mask_postproc_earth_info_netcdf, write_mask_postproc_patchtype_netcdf,
};
pub use mask_postproc_types::{
    EarthPatchtypes, LandPatchtypes, MaskPostprocDomainInputs, MaskPostprocDomainIoPlan,
    MaskPostprocEarthDomainReport, MaskPostprocEarthRunOptions, MaskPostprocFinalizationReport,
    MaskPostprocLandDomainReport, MaskPostprocLandRunOptions, MaskPostprocLayout,
    MaskPostprocOceanDomainReport, MaskPostprocOceanRenewalReport, MaskPostprocOceanRunOptions,
    MaskRestartAction, MaskRestartRemaskPlan,
};
pub use mask_postproc_writers::{
    write_earthmesh_info_netcdf, write_patchid_netcdf, EarthmeshInfo, EarthmeshInfoWriteReport,
    PatchIdMesh, PatchIdWriteReport,
};
pub use mesh_conversion_gridfile_state::earthmesh_runtime_state_from_compact_mesh;
pub use mesh_conversion_gridfile_state::{
    gridfile_mesh_from_one_based_state, gridfile_mesh_from_state,
};
pub use mesh_conversion_iap::derive_iap_w_to_m_one_based;
pub use mesh_conversion_support::{
    cells_on_triangle_one_based_from_mesh, f64_matrix_width, flatten_i32_rows, i32_counts_as_usize,
    i32_matrix_from_flat, i32_rows_as_usize, lonlat_degrees_from_points, lonlat_pairs_from_points,
    lonlat_points_from_pairs, lookup_f64, m_to_w_as_usize_rows, matrix_width,
    n_edges_on_cell_usize_from_mesh, normalize_degrees, one_to_n_i32, patchtype_indices,
    rad_to_deg, rows_from_flat_i32, rows_to_triangle_connectivity,
    scale_cartesian_points_by_earth_radius, split_cartesian_components,
    triangles_on_cell_one_based_from_mesh, usize_from_i32_connectivity, usize_from_i32_nonnegative,
    usize_from_i32_positive, usize_rows_to_i32, usize_to_i32, usize_values_to_i32,
    validate_mask_postproc_layout, write_f64_1d, write_f64_matrix_rows, write_i32_1d,
    write_i32_matrix_rows, write_i32_pair_rows,
};
pub use mesh_metric_writers::{
    read_cellwidth_netcdf, write_cellwidth_netcdf, write_dists_on_edge_netcdf, CellwidthMesh,
    CellwidthWriteReport, DistsOnEdgeMesh, DistsOnEdgeWriteReport,
};
pub use mpas_full_writer::{
    write_mpas_mesh_netcdf, write_mpas_mesh_netcdf_with_format, write_mpas_ocean_mesh_netcdf,
    write_mpas_ocean_mesh_netcdf_with_format, MPAS_OCEAN_SPHERE_RADIUS_METERS,
};
pub use mpas_graph_info_writer::{write_mpas_graph_info, MpasGraphInfoWriteReport};
pub use earthmesh_project::MpasNetcdfFormat;
pub(crate) use mpas_mesh_types::CompactMpasMesh;
pub use mpas_mesh_types::{
    MeshTopologyReport, MpasFullMeshPipelineReport, MpasMesh, MpasMeshWriteReport,
    RegionalMpasConnectivity,
};
pub use mpas_simple_writer::{
    write_mpas_simple_mesh_netcdf, write_mpas_simple_mesh_netcdf_with_format, MpasSimpleMesh,
    MpasSimpleMeshWriteReport,
};
pub use mpas_topology::subset_mpas_mesh;
pub use mpas_topology::{
    mpas_lat_lon_radians, pad_f64_rows, pad_f64_rows_in_place, validate_mpas_mesh,
    validate_mpas_simple_mesh, zero_based_padded_rows, zero_based_pair_rows,
    zero_based_triplet_rows,
};
pub(crate) use mpas_topology::{validate_compact_mpas_mesh, zero_based_fixed_triplets};
#[cfg(test)]
pub(crate) use mpas_unstructured_mesh_builders::build_compact_mpas_mesh_from_unstructured_one_based;
pub(crate) use mpas_unstructured_mesh_builders::{
    build_compact_mpas_mesh_from_open_parent_one_based_owned,
    build_compact_mpas_mesh_from_unstructured_one_based_owned,
};
pub use mpas_unstructured_mesh_builders::{
    build_mpas_mesh_from_open_parent_one_based, build_mpas_mesh_from_unstructured_one_based,
    build_mpas_simple_mesh_from_unstructured_one_based,
};
pub use netcdf_io::{
    create_netcdf, create_netcdf_with_options, netcdf_to_io_error, open_netcdf, require_len,
    required_dimension_len, required_values_f64, required_values_f64_any, required_values_i32,
    required_values_i32_matrix, required_values_i8, write_f64_scalar,
};
pub use obc_boundary_io::{
    obc_boundary_output_path, obcv2_boundary_output_path, read_obc_order_netcdf,
    write_obc_boundary_netcdf, write_obcv2_boundary_netcdf, ObcBoundaryWriteReport,
    Obcv2BoundaryWriteReport,
};
pub use quality_global_writer::{
    write_quality_global_netcdf, GlobalQualityMesh, GlobalQualityWriteReport, QualityClassMetrics,
};
pub use unstructured_mesh_io::{
    read_unstructured_mesh_netcdf, write_unstructured_mesh_netcdf,
    write_unstructured_mesh_netcdf_with_metadata,
};
pub use unstructured_mesh_support::{
    check_gridfile_mesh_points_topology, gridfile_m_row_layout, gridfile_w_row_layout,
    unstructured_dimc, validate_published_cell_degrees, validate_unstructured_mesh,
    GridfileMeshPoints, GridfileMetadataSlices, GridfileRowLayout, MethodCGridfileLineages,
    UnstructuredMesh, UnstructuredMeshWriteReport,
};

#[cfg_attr(not(target_os = "linux"), allow(dead_code))]
fn parse_proc_status_kib(status: &str, key: &str) -> Option<u64> {
    status.lines().find_map(|line| {
        let rest = line.strip_prefix(key)?.trim_start();
        rest.split_whitespace().next()?.parse::<u64>().ok()
    })
}

pub fn format_cmrc_memory_suffix() -> String {
    #[cfg(target_os = "linux")]
    {
        if let Ok(status) = std::fs::read_to_string("/proc/self/status") {
            let mut suffix = String::new();
            if let Some(rss) = parse_proc_status_kib(&status, "VmRSS:") {
                suffix.push_str(&format!(" rss_mib={:.1}", rss as f64 / 1024.0));
            }
            if let Some(hwm) = parse_proc_status_kib(&status, "VmHWM:") {
                suffix.push_str(&format!(" hwm_mib={:.1}", hwm as f64 / 1024.0));
            }
            return suffix;
        }
    }
    String::new()
}

/// Return freed glibc heap pages back to the OS on Linux GNU toolchains.
///
/// No-op on other platforms and toolchains.
pub fn release_unused_heap_memory() {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        extern "C" {
            fn malloc_trim(pad: usize) -> std::os::raw::c_int;
        }
        // SAFETY: `malloc_trim(0)` is a standard glibc heap-maintenance call
        // with no pointer arguments or aliasing preconditions.
        unsafe {
            let _ = malloc_trim(0);
        }
    }
}
