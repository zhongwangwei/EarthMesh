use crate::cells_on_triangle_one_based_from_mesh;
use crate::lonlat_degrees_from_points;
use crate::mpas_lat_lon_radians;
use crate::mpas_netcdf_rows::zero_based_fixed_u32_rows;
use crate::n_edges_on_cell_usize_from_mesh;
use crate::pad_f64_rows_in_place;
use crate::split_cartesian_components;
use crate::triangles_on_cell_one_based_from_mesh;
use crate::usize_values_to_i32;
use crate::validate_compact_mpas_mesh;
use crate::validate_mpas_mesh;
use crate::validate_unstructured_mesh;
use crate::zero_based_fixed_triplets;
use crate::zero_based_padded_rows;
use crate::zero_based_pair_rows;
use crate::zero_based_triplet_rows;
use crate::CompactMpasMesh;
use crate::MpasMesh;
use crate::UnstructuredMesh;
use earthmesh_mesh::connect_on_cell_compact_i32_one_based;
use earthmesh_mesh::connect_on_cell_one_based;
use earthmesh_mesh::edge_dc_with_prepared_cells_i32_one_based;
use earthmesh_mesh::edge_distance_angle_one_based;
use earthmesh_mesh::edge_dv_angle_from_lonlat_i32_one_based;
use earthmesh_mesh::get_area_production_one_based;
use earthmesh_mesh::get_area_unit_fixed10_i32_with_prepared_cells_one_based;
use earthmesh_mesh::get_area_unit_one_based;
use earthmesh_mesh::get_edge_production_with_cell_xyz_one_based;
use earthmesh_mesh::get_edge_production_with_unit_xyz_one_based;
use earthmesh_mesh::lonlat_points_to_unit_xyz;
use earthmesh_mesh::order_vertices_on_cell_by_shared_edges_in_place_fixed10_one_based;
use earthmesh_mesh::order_vertices_on_cell_by_shared_edges_one_based;
use earthmesh_mesh::order_vertices_on_cell_in_place_fixed10_one_based;
use earthmesh_mesh::order_vertices_on_cell_one_based;
use earthmesh_mesh::prepare_arc_points;
use earthmesh_mesh::set_weights_on_edge_one_based;
use earthmesh_mesh::standardize_vertices_on_cell_rotation_in_place_fixed10_one_based;
use earthmesh_mesh::standardize_vertices_on_cell_rotation_in_place_one_based;
use earthmesh_mesh::triangle_neighbors_from_cell_membership_fixed10_one_based;
use earthmesh_mesh::triangle_neighbors_from_cell_membership_one_based;
use earthmesh_mesh::validate_area_triangle_cells_i32_one_based;
use earthmesh_mesh::GetAreaUnitFixed10I32Input;
use earthmesh_mesh::GetAreaUnitInput;
use earthmesh_mesh::{
    CartesianPoint, CellConnectivityOnCell, EdgeDistanceAngleOutput, GetAreaUnitOutput,
    GetEdgeProductionOutput, LonLatDegrees,
};
use rayon::prelude::*;
use std::borrow::Cow;
use std::io;
use std::time::Instant;

use super::placeholder_rows::{
    extract_normalized_compact_inputs, normalize_mpas_placeholder_inputs_cow,
    normalized_mpas_output_trim_counts, trim_mpas_inserted_placeholder_rows,
};

/// Build the in-memory payload produced by `MOD_mask_postproc.F90:MPAS_Mesh_Cal`
/// before `MPAS_Mesh_Save` and `MPAS_info_Save` write side effects.
///
/// The input mesh preserves EarthMesh/Canonical indexing. The returned payload
/// keeps a placeholder row at index 0. Connectivity ids have that internal
/// placeholder removed before `write_mpas_mesh_netcdf` writes rows, so `0` stays
/// a missing/boundary marker and valid file ids start at `1`.
pub fn build_mpas_mesh_from_unstructured_one_based(
    mesh: &UnstructuredMesh,
    cellwidth: &[f64],
    nxp: usize,
    step: usize,
) -> io::Result<MpasMesh> {
    build_mpas_mesh(mesh, cellwidth, nxp, step, false)
}

/// The same payload over an open regional parent (guide 11.116) whose open
/// sites are appended as W rows without a ring
/// (`open_boundary_sites::mesh_with_open_sites`). Every cell's edges and
/// vertices are whole; the open sites have no cell, so the edges between a
/// cell and one carry no weights and the payload is not validated: it is a
/// source to subset, and the subset is what is checked.
pub fn build_mpas_mesh_from_open_parent_one_based(
    mesh: &UnstructuredMesh,
    cellwidth: &[f64],
    nxp: usize,
    step: usize,
) -> io::Result<MpasMesh> {
    build_mpas_mesh(mesh, cellwidth, nxp, step, true)
}

#[cfg(test)]
pub(crate) fn build_compact_mpas_mesh_from_unstructured_one_based(
    mesh: &UnstructuredMesh,
    cellwidth: &[f64],
    nxp: usize,
    step: usize,
) -> io::Result<CompactMpasMesh> {
    build_compact_mpas_mesh(Cow::Borrowed(mesh), cellwidth, nxp, step, false)
}

pub(crate) fn build_compact_mpas_mesh_from_unstructured_one_based_owned(
    mesh: UnstructuredMesh,
    cellwidth: &[f64],
    nxp: usize,
    step: usize,
) -> io::Result<CompactMpasMesh> {
    build_compact_mpas_mesh(Cow::Owned(mesh), cellwidth, nxp, step, false)
}

pub(crate) fn build_compact_mpas_mesh_from_open_parent_one_based_owned(
    mesh: UnstructuredMesh,
    cellwidth: &[f64],
    nxp: usize,
    step: usize,
) -> io::Result<CompactMpasMesh> {
    build_compact_mpas_mesh(Cow::Owned(mesh), cellwidth, nxp, step, true)
}

struct PreparedMpasBuild<'a> {
    cellwidth_cow: Cow<'a, [f64]>,
    trim_cell_rows: usize,
    trim_vertex_rows: usize,
    cells_on_triangle: Vec<[usize; 3]>,
    n_edges_on_cell: Vec<usize>,
    triangle_lonlat: Vec<LonLatDegrees>,
    cell_lonlat: Vec<LonLatDegrees>,
    edge_output: GetEdgeProductionOutput,
    vertices: Vec<CartesianPoint>,
    cells: Vec<CartesianPoint>,
    edge_points: Vec<CartesianPoint>,
    ordered_vertices_on_cell: Vec<Vec<usize>>,
    cell_connectivity: CellConnectivityOnCell,
    area: GetAreaUnitOutput,
    edge_metrics: EdgeDistanceAngleOutput,
}

fn log_cmrc_phase(timing_enabled: bool, phase: &str, started: &mut Instant) {
    if timing_enabled {
        eprintln!(
            "earthmesh_delivery: cmrc_timing phase={phase} elapsed_ms={}{}",
            started.elapsed().as_millis(),
            crate::format_cmrc_memory_suffix()
        );
        *started = Instant::now();
    }
}

fn prepare_mpas_build<'a>(
    mesh_cow: Cow<'a, UnstructuredMesh>,
    cellwidth_cow: Cow<'a, [f64]>,
    nxp: usize,
    step: usize,
    open: bool,
    timing_enabled: bool,
    phase_started: &mut Instant,
) -> io::Result<PreparedMpasBuild<'a>> {
    let (trim_cell_rows, trim_vertex_rows) = normalized_mpas_output_trim_counts(&mesh_cow);
    if matches!(mesh_cow, Cow::Owned(_)) {
        validate_unstructured_mesh(&mesh_cow)?;
    }
    if cellwidth_cow.len() != mesh_cow.w_points.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "cellwidth length {} must match w_points length {}",
                cellwidth_cow.len(),
                mesh_cow.w_points.len()
            ),
        ));
    }
    if nxp == 0 || step == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "nxp and step must be positive for MPAS nominalMinDc",
        ));
    }
    if cellwidth_cow
        .iter()
        .any(|value| !value.is_finite() || *value <= 0.0)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cellwidth values must be finite and positive",
        ));
    }

    let cells_on_triangle = cells_on_triangle_one_based_from_mesh(&mesh_cow)?;
    let vertices_on_cell = triangles_on_cell_one_based_from_mesh(&mesh_cow)?;
    let n_edges_on_cell = n_edges_on_cell_usize_from_mesh(&mesh_cow)?;
    let triangle_lonlat = lonlat_degrees_from_points(&mesh_cow.m_points);
    let cell_lonlat = lonlat_degrees_from_points(&mesh_cow.w_points);
    drop(mesh_cow);
    log_cmrc_phase(timing_enabled, "mpas_build_prepare", phase_started);

    let triangle_neighbors = triangle_neighbors_from_cell_membership_one_based(
        &cells_on_triangle,
        &vertices_on_cell,
        &n_edges_on_cell,
    )
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to derive triangle neighbors for GetEdge adapter",
        )
    })?;
    let (edge_output, vertices, edge_points) = get_edge_production_with_unit_xyz_one_based(
        &triangle_neighbors,
        &cells_on_triangle,
        &triangle_lonlat,
        &cell_lonlat,
    )
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to run GetEdge production adapter from unstructured mesh",
        )
    })?;
    drop(triangle_neighbors);
    log_cmrc_phase(timing_enabled, "mpas_build_get_edge", phase_started);

    let cells = lonlat_points_to_unit_xyz(&cell_lonlat);
    log_cmrc_phase(timing_enabled, "mpas_build_unit_xyz", phase_started);

    let mut ordered_vertices_on_cell =
        order_vertices_on_cell_one_based(&cells, &vertices, &vertices_on_cell, &n_edges_on_cell)
            .and_then(|mut ordered| {
                standardize_vertices_on_cell_rotation_in_place_one_based(
                    &mut ordered,
                    &n_edges_on_cell,
                )?;
                Some(ordered)
            })
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "failed to order MPAS verticesOnCell from unstructured mesh",
                )
            })?;
    let mut cell_connectivity = connect_on_cell_one_based(
        &n_edges_on_cell,
        &edge_output.cells_on_edge,
        &edge_output.edges_on_vertex,
        &ordered_vertices_on_cell,
    );
    if cell_connectivity.is_none() {
        if let Some(topological_order) = order_vertices_on_cell_by_shared_edges_one_based(
            &vertices_on_cell,
            &n_edges_on_cell,
            &edge_output.edges_on_vertex,
            &vertices,
            &cells,
        )
        .and_then(|mut ordered| {
            standardize_vertices_on_cell_rotation_in_place_one_based(
                &mut ordered,
                &n_edges_on_cell,
            )?;
            Some(ordered)
        }) {
            if let Some(topological_connectivity) = connect_on_cell_one_based(
                &n_edges_on_cell,
                &edge_output.cells_on_edge,
                &edge_output.edges_on_vertex,
                &topological_order,
            ) {
                ordered_vertices_on_cell = topological_order;
                cell_connectivity = Some(topological_connectivity);
            }
        }
    }
    let cell_connectivity = cell_connectivity.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to build MPAS cell connectivity from unstructured mesh",
        )
    })?;
    drop(vertices_on_cell);
    log_cmrc_phase(timing_enabled, "mpas_build_connectivity", phase_started);

    let area_input = GetAreaUnitInput {
        vertices: &vertices,
        edge_points: &edge_points,
        cell_points: &cells,
        cells_on_vertex: &cells_on_triangle,
        edges_on_vertex: &edge_output.edges_on_vertex,
        cells_on_edge: &edge_output.cells_on_edge,
        vertices_on_cell: &ordered_vertices_on_cell,
        n_edges_on_cell: &n_edges_on_cell,
    };
    // The closed path keeps the production wrapper and its reconstruction
    // check; an open parent's edge vertices have no third cell to check.
    let area = if open {
        get_area_unit_one_based(area_input)
    } else {
        get_area_production_one_based(area_input).map(|area| area.unit)
    }
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to compute MPAS area payload from unstructured mesh",
        )
    })?;
    log_cmrc_phase(timing_enabled, "mpas_build_area", phase_started);

    let lon_edge_degrees = edge_output
        .edge_points
        .par_iter()
        .map(|point| point.lon_degrees)
        .collect::<Vec<_>>();
    let lat_edge_degrees = edge_output
        .edge_points
        .par_iter()
        .map(|point| point.lat_degrees)
        .collect::<Vec<_>>();
    let lat_vertex_degrees = triangle_lonlat
        .par_iter()
        .map(|point| point.lat_degrees)
        .collect::<Vec<_>>();
    let edge_metrics = edge_distance_angle_one_based(
        &vertices,
        &cells,
        &edge_points,
        &edge_output.vertices_on_edge,
        &edge_output.cells_on_edge,
        &lat_vertex_degrees,
        &lon_edge_degrees,
        &lat_edge_degrees,
    )
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to compute MPAS edge distance/angle payload",
        )
    })?;
    drop(lon_edge_degrees);
    drop(lat_edge_degrees);
    drop(lat_vertex_degrees);
    log_cmrc_phase(timing_enabled, "mpas_build_edge_angle", phase_started);

    Ok(PreparedMpasBuild {
        cellwidth_cow,
        trim_cell_rows,
        trim_vertex_rows,
        cells_on_triangle,
        n_edges_on_cell,
        triangle_lonlat,
        cell_lonlat,
        edge_output,
        vertices,
        cells,
        edge_points,
        ordered_vertices_on_cell,
        cell_connectivity,
        area,
        edge_metrics,
    })
}

fn weighed_cells_on_edge_cow<'a>(
    cells_on_edge: &'a [[usize; 2]],
    n_edges_on_cell: &[usize],
    open: bool,
) -> Cow<'a, [[usize; 2]]> {
    if open {
        Cow::Owned(
            cells_on_edge
                .par_iter()
                .map(|cells| cells.map(|cell| if n_edges_on_cell[cell] == 0 { 0 } else { cell }))
                .collect::<Vec<_>>(),
        )
    } else {
        Cow::Borrowed(cells_on_edge)
    }
}

fn nominal_min_dc_radians(nxp: usize, step: usize) -> f64 {
    let nominal_min_dc_km = match u32::try_from(step - 1)
        .ok()
        .and_then(|shift| 1_usize.checked_shl(shift))
        .and_then(|pow| nxp.checked_mul(pow).map(|subdivision| (pow, subdivision)))
    {
        Some((pow, subdivision)) => {
            let legacy_km = 7680 / nxp / pow;
            if legacy_km > 0 {
                legacy_km as f64
            } else {
                7680.0 / subdivision as f64
            }
        }
        None => 0.0,
    };
    nominal_min_dc_km / earthmesh_core::EARTH_RADIUS_METERS * 1000.0
}

fn compute_mesh_density_trimmed(cellwidth: &[f64], trim_cells: usize) -> Vec<f64> {
    let min_cellwidth = cellwidth
        .par_iter()
        .copied()
        .reduce(|| f64::INFINITY, f64::min);
    cellwidth[trim_cells..]
        .par_iter()
        .map(|width| (min_cellwidth / width).powi(4))
        .collect()
}

fn build_mpas_mesh(
    mesh: &UnstructuredMesh,
    cellwidth: &[f64],
    nxp: usize,
    step: usize,
    open: bool,
) -> io::Result<MpasMesh> {
    let timing_enabled = std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
    let mut phase_started = Instant::now();
    let (mesh_cow, cellwidth_cow) = normalize_mpas_placeholder_inputs_cow(mesh, cellwidth)?;
    let mut prep = prepare_mpas_build(
        mesh_cow,
        cellwidth_cow,
        nxp,
        step,
        open,
        timing_enabled,
        &mut phase_started,
    )?;

    let weighed_cells_on_edge =
        weighed_cells_on_edge_cow(&prep.edge_output.cells_on_edge, &prep.n_edges_on_cell, open);
    let weights = set_weights_on_edge_one_based(
        &prep.area.area_cell,
        &prep.edge_metrics.angle_edge,
        &prep.edge_metrics.dc_edge,
        &prep.edge_metrics.dv_edge,
        &prep.area.kite_areas_on_vertex,
        &prep.cell_connectivity.edges_on_cell,
        &prep.cells_on_triangle,
        weighed_cells_on_edge.as_ref(),
        &prep.ordered_vertices_on_cell,
        &prep.edge_output.vertices_on_edge,
        &prep.n_edges_on_cell,
    )
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to compute MPAS weightsOnEdge payload",
        )
    })?;
    drop(weighed_cells_on_edge);
    prep.cells_on_triangle = Vec::new();
    log_cmrc_phase(timing_enabled, "mpas_build_weights", &mut phase_started);

    let (x_vertex, y_vertex, z_vertex) = split_cartesian_components(&prep.vertices);
    prep.vertices = Vec::new();
    let (x_cell, y_cell, z_cell) = split_cartesian_components(&prep.cells);
    prep.cells = Vec::new();
    let (x_edge, y_edge, z_edge) = split_cartesian_components(&prep.edge_points);
    prep.edge_points = Vec::new();
    let (lat_cell, lon_cell) = mpas_lat_lon_radians(&prep.cell_lonlat);
    prep.cell_lonlat = Vec::new();
    let (lat_vertex, lon_vertex) = mpas_lat_lon_radians(&prep.triangle_lonlat);
    prep.triangle_lonlat = Vec::new();
    let (lat_edge, lon_edge) = mpas_lat_lon_radians(&prep.edge_output.edge_points);
    prep.edge_output.edge_points = Vec::new();

    let mesh_density = compute_mesh_density_trimmed(&prep.cellwidth_cow, 0);
    drop(prep.cellwidth_cow);
    let nominal_min_dc = nominal_min_dc_radians(nxp, step);

    let n_edges_on_cell_i32 = usize_values_to_i32("n_edges_on_cell", &prep.n_edges_on_cell)?;
    let cells_on_cell =
        zero_based_padded_rows("cells_on_cell", &prep.cell_connectivity.cells_on_cell, 10)?;
    prep.cell_connectivity.cells_on_cell = Vec::new();
    let vertices_on_cell =
        zero_based_padded_rows("vertices_on_cell", &prep.ordered_vertices_on_cell, 10)?;
    prep.ordered_vertices_on_cell = Vec::new();
    let edges_on_cell =
        zero_based_padded_rows("edges_on_cell", &prep.cell_connectivity.edges_on_cell, 10)?;
    prep.cell_connectivity.edges_on_cell = Vec::new();
    let cells_on_vertex =
        zero_based_triplet_rows("cells_on_vertex", &prep.edge_output.cells_on_vertex)?;
    prep.edge_output.cells_on_vertex = Vec::new();
    let edges_on_vertex =
        zero_based_triplet_rows("edges_on_vertex", &prep.edge_output.edges_on_vertex)?;
    prep.edge_output.edges_on_vertex = Vec::new();
    let cells_on_edge = zero_based_pair_rows("cells_on_edge", &prep.edge_output.cells_on_edge)?;
    prep.edge_output.cells_on_edge = Vec::new();
    let vertices_on_edge =
        zero_based_pair_rows("vertices_on_edge", &prep.edge_output.vertices_on_edge)?;
    prep.edge_output.vertices_on_edge = Vec::new();
    let n_edges_on_edge = usize_values_to_i32("n_edges_on_edge", &weights.n_edges_on_edge)?;
    drop(weights.n_edges_on_edge);
    let edges_on_edge = zero_based_padded_rows("edges_on_edge", &weights.edges_on_edge, 20)?;
    drop(weights.edges_on_edge);
    let weights_on_edge = pad_f64_rows_in_place(weights.weights_on_edge, 20);
    let kite_areas_on_vertex = prep
        .area
        .kite_areas_on_vertex
        .into_par_iter()
        .map(|row| row.to_vec())
        .collect();

    let mut mpas = crate::MpasMesh {
        lat_cell,
        lon_cell,
        x_cell,
        y_cell,
        z_cell,
        lat_vertex,
        lon_vertex,
        x_vertex,
        y_vertex,
        z_vertex,
        lat_edge,
        lon_edge,
        x_edge,
        y_edge,
        z_edge,
        n_edges_on_cell: n_edges_on_cell_i32,
        cells_on_cell,
        vertices_on_cell,
        edges_on_cell,
        cells_on_vertex,
        edges_on_vertex,
        cells_on_edge,
        vertices_on_edge,
        n_edges_on_edge,
        edges_on_edge,
        area_cell: prep.area.area_cell,
        area_triangle: prep.area.area_triangle,
        kite_areas_on_vertex,
        dv_edge: prep.edge_metrics.dv_edge,
        dc_edge: prep.edge_metrics.dc_edge,
        angle_edge: prep.edge_metrics.angle_edge,
        weights_on_edge,
        mesh_density,
        nominal_min_dc,
        error_segment: weights.error_segment,
    };
    trim_mpas_inserted_placeholder_rows(&mut mpas, prep.trim_cell_rows, prep.trim_vertex_rows);
    if !open {
        validate_mpas_mesh(&mpas)?;
    }
    log_cmrc_phase(timing_enabled, "mpas_build_pack", &mut phase_started);
    Ok(mpas)
}

fn build_compact_mpas_mesh(
    mesh_cow: Cow<'_, UnstructuredMesh>,
    cellwidth: &[f64],
    nxp: usize,
    step: usize,
    open: bool,
) -> io::Result<CompactMpasMesh> {
    let timing_enabled = std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
    let mut phase_started = Instant::now();

    if nxp == 0 || step == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "nxp and step must be positive for MPAS nominalMinDc",
        ));
    }

    let extracted = extract_normalized_compact_inputs(mesh_cow, cellwidth)?;
    let trim_c = extracted.trim_c;
    let trim_v = extracted.trim_v;
    let trim_e = trim_c.max(trim_v);
    let mut cells_on_triangle = extracted.cells_on_triangle;
    let mut vertices_on_cell = extracted.vertices_on_cell;
    let n_edges_on_cell = extracted.n_edges_on_cell;
    let mut triangle_lonlat = extracted.triangle_lonlat;
    let mut cell_lonlat = extracted.cell_lonlat;
    let mesh_density = extracted.mesh_density;
    let mut cells = lonlat_points_to_unit_xyz(&cell_lonlat);
    let nominal_min_dc = nominal_min_dc_radians(nxp, step);
    log_cmrc_phase(timing_enabled, "mpas_build_prepare", &mut phase_started);

    let triangle_neighbors = triangle_neighbors_from_cell_membership_fixed10_one_based(
        &cells_on_triangle,
        &vertices_on_cell,
        &n_edges_on_cell,
    )
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to derive triangle neighbors for GetEdge adapter",
        )
    })?;
    let (mut edge_output, mut vertices, mut edge_points) =
        get_edge_production_with_cell_xyz_one_based(
            &triangle_neighbors,
            &cells_on_triangle,
            &triangle_lonlat,
            &cell_lonlat,
            &cells,
        )
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "failed to run GetEdge production adapter from unstructured mesh",
            )
        })?;
    drop(triangle_neighbors);
    let cells_on_vertex =
        zero_based_fixed_triplets("cells_on_vertex", &edge_output.cells_on_vertex[trim_v..])?;
    edge_output.cells_on_vertex = Vec::new();
    log_cmrc_phase(timing_enabled, "mpas_build_get_edge", &mut phase_started);

    order_vertices_on_cell_in_place_fixed10_one_based(
        &cells,
        &vertices,
        &mut vertices_on_cell,
        &n_edges_on_cell,
    )
    .and_then(|()| {
        standardize_vertices_on_cell_rotation_in_place_fixed10_one_based(
            &mut vertices_on_cell,
            &n_edges_on_cell,
        )
    })
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to order MPAS verticesOnCell from unstructured mesh",
        )
    })?;
    let connectivity = connect_on_cell_compact_i32_one_based(
        &n_edges_on_cell,
        &edge_output.cells_on_edge,
        &edge_output.edges_on_vertex,
        &vertices_on_cell,
        trim_c,
    );
    let (edges_on_cell, cells_on_cell) = match connectivity {
        Some(pair) => pair,
        None => order_vertices_on_cell_by_shared_edges_in_place_fixed10_one_based(
            &mut vertices_on_cell,
            &n_edges_on_cell,
            &edge_output.edges_on_vertex,
            &vertices,
            &cells,
        )
        .and_then(|()| {
            standardize_vertices_on_cell_rotation_in_place_fixed10_one_based(
                &mut vertices_on_cell,
                &n_edges_on_cell,
            )?;
            connect_on_cell_compact_i32_one_based(
                &n_edges_on_cell,
                &edge_output.cells_on_edge,
                &edge_output.edges_on_vertex,
                &vertices_on_cell,
                trim_c,
            )
        })
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "failed to build MPAS cell connectivity from unstructured mesh",
            )
        })?,
    };
    log_cmrc_phase(
        timing_enabled,
        "mpas_build_connectivity",
        &mut phase_started,
    );

    let vertices_on_edge =
        zero_based_pair_rows("vertices_on_edge", &edge_output.vertices_on_edge[trim_e..])?;
    edge_output.vertices_on_edge = Vec::new();
    let edges_on_vertex =
        zero_based_fixed_triplets("edges_on_vertex", &edge_output.edges_on_vertex[trim_v..])?;
    edge_output.edges_on_vertex = Vec::new();
    let kite_cells_on_vertex =
        zero_based_fixed_triplets("kite_cells_on_vertex", &cells_on_triangle[trim_v..])?;
    cells_on_triangle.clear();
    cells_on_triangle.shrink_to_fit();
    let n_edges_on_cell_i32 = usize_values_to_i32("n_edges_on_cell", &n_edges_on_cell[trim_c..])?;
    drop(n_edges_on_cell);
    let cells_on_edge =
        zero_based_pair_rows("cells_on_edge", &edge_output.cells_on_edge[trim_e..])?;
    edge_output.cells_on_edge = Vec::new();

    let prepared_cells = prepare_arc_points(&cells);
    let area_input = GetAreaUnitFixed10I32Input {
        vertices: &vertices,
        edge_points: &edge_points,
        prepared_cells: &prepared_cells,
        cells_on_vertex: &kite_cells_on_vertex,
        edges_on_vertex: &edges_on_vertex,
        cells_on_edge: &cells_on_edge,
        vertices_on_cell: &vertices_on_cell,
        n_edges_on_cell: &n_edges_on_cell_i32,
        trim_c,
        trim_v,
        trim_e,
    };
    let mut area =
        get_area_unit_fixed10_i32_with_prepared_cells_one_based(area_input).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "failed to compute MPAS area payload from unstructured mesh",
            )
        })?;
    if !open {
        validate_area_triangle_cells_i32_one_based(
            &area.area_triangle,
            &cells,
            &kite_cells_on_vertex,
            trim_v,
        )
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "failed to validate MPAS area triangle reconstruction cells",
            )
        })?;
    }
    let vertices_on_cell_i32 =
        zero_based_fixed_u32_rows("vertices_on_cell", &vertices_on_cell[trim_c..])?;
    drop(vertices_on_cell);
    log_cmrc_phase(timing_enabled, "mpas_build_area", &mut phase_started);

    let dc_edge =
        edge_dc_with_prepared_cells_i32_one_based(&prepared_cells, &cells_on_edge, trim_e)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "failed to compute MPAS dcEdge payload from prepared cells",
                )
            })?;
    drop(prepared_cells);
    let (dv_edge, angle_edge) = edge_dv_angle_from_lonlat_i32_one_based(
        &vertices,
        &edge_points,
        &vertices_on_edge,
        &triangle_lonlat,
        &edge_output.edge_points,
        trim_e,
    )
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to compute MPAS edge distance/angle payload",
        )
    })?;
    let edge_metrics = EdgeDistanceAngleOutput {
        dc_edge,
        dv_edge,
        angle_edge,
    };
    log_cmrc_phase(timing_enabled, "mpas_build_edge_angle", &mut phase_started);

    if trim_c > 0 || trim_v > 0 || trim_e > 0 {
        let cell_lonlat_ref = &mut cell_lonlat;
        let cells_ref = &mut cells;
        let triangle_lonlat_ref = &mut triangle_lonlat;
        let vertices_ref = &mut vertices;
        let edge_lonlat_ref = &mut edge_output.edge_points;
        let edge_points_ref = &mut edge_points;
        let area_cell = &mut area.area_cell;
        let area_triangle = &mut area.area_triangle;
        let kite_areas_on_vertex = &mut area.kite_areas_on_vertex;
        rayon::scope(|s| {
            if trim_c > 0 {
                s.spawn(move |_| {
                    cell_lonlat_ref.drain(0..trim_c);
                });
                s.spawn(move |_| {
                    cells_ref.drain(0..trim_c);
                });
                s.spawn(move |_| {
                    area_cell.drain(0..trim_c);
                });
            }
            if trim_v > 0 {
                s.spawn(move |_| {
                    triangle_lonlat_ref.drain(0..trim_v);
                });
                s.spawn(move |_| {
                    vertices_ref.drain(0..trim_v);
                });
                s.spawn(move |_| {
                    area_triangle.drain(0..trim_v);
                });
                s.spawn(move |_| {
                    kite_areas_on_vertex.drain(0..trim_v);
                });
            }
            if trim_e > 0 {
                s.spawn(move |_| {
                    edge_lonlat_ref.drain(0..trim_e);
                });
                s.spawn(move |_| {
                    edge_points_ref.drain(0..trim_e);
                });
            }
        });
    }

    let mpas = CompactMpasMesh {
        cell_lonlat,
        cells_xyz: cells,
        vertex_lonlat: triangle_lonlat,
        vertices_xyz: vertices,
        edge_lonlat: edge_output.edge_points,
        edges_xyz: edge_points,
        n_edges_on_cell: n_edges_on_cell_i32,
        cells_on_cell,
        vertices_on_cell: vertices_on_cell_i32,
        edges_on_cell,
        cells_on_vertex,
        edges_on_vertex,
        cells_on_edge,
        vertices_on_edge,
        area_cell: area.area_cell,
        area_triangle: area.area_triangle,
        kite_cells_on_vertex,
        kite_areas_on_vertex: area.kite_areas_on_vertex,
        dv_edge: edge_metrics.dv_edge,
        dc_edge: edge_metrics.dc_edge,
        angle_edge: edge_metrics.angle_edge,
        mesh_density,
        nominal_min_dc,
    };
    if !open {
        validate_compact_mpas_mesh(&mpas)?;
    }
    log_cmrc_phase(timing_enabled, "mpas_build_pack", &mut phase_started);
    Ok(mpas)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::LonLatPoint;

    #[test]
    fn direct_normalized_compact_build_matches_legacy_on_placeholder_layouts() {
        let base_w_pts = [
            LonLatPoint { lon: 0.0, lat: 0.0 },
            LonLatPoint {
                lon: 10.0,
                lat: 10.0,
            },
            LonLatPoint {
                lon: 20.0,
                lat: 10.0,
            },
            LonLatPoint {
                lon: 10.0,
                lat: 20.0,
            },
            LonLatPoint {
                lon: 20.0,
                lat: 20.0,
            },
        ];
        let base_m_pts = vec![
            LonLatPoint {
                lon: 13.3,
                lat: 13.3,
            },
            LonLatPoint {
                lon: 16.7,
                lat: 16.7,
            },
        ];
        // Test 0-placeholder (starts at canonical 1 without origin rows) and 2-placeholder layouts.
        let unpadded = UnstructuredMesh {
            m_points: base_m_pts.clone(),
            w_points: base_w_pts[1..].to_vec(),
            m_to_w: vec![[1, 2, 3], [2, 4, 3]],
            w_to_m: vec![vec![1], vec![1, 2], vec![1, 2], vec![2]],
            n_w_to_m: vec![1, 2, 2, 1],
        };
        let cw_unpadded = vec![50.0; unpadded.w_points.len()];
        let two_padded = UnstructuredMesh {
            m_points: [vec![LonLatPoint { lon: 0.0, lat: 0.0 }; 2], base_m_pts].concat(),
            w_points: [
                vec![LonLatPoint { lon: 0.0, lat: 0.0 }; 2],
                base_w_pts[1..].to_vec(),
            ]
            .concat(),
            m_to_w: vec![[1, 1, 1], [1, 1, 1], [2, 3, 4], [3, 5, 4]],
            w_to_m: vec![vec![1], vec![1], vec![2], vec![2, 3], vec![2, 3], vec![3]],
            n_w_to_m: vec![1, 1, 1, 2, 2, 1],
        };
        let cw_padded = vec![50.0; two_padded.w_points.len()];

        for (mesh, cw) in [(unpadded, cw_unpadded), (two_padded, cw_padded)] {
            let (norm_mesh, norm_cw) = normalize_mpas_placeholder_inputs_cow(&mesh, &cw).unwrap();
            let (legacy_trim_c, legacy_trim_v) = normalized_mpas_output_trim_counts(&norm_mesh);
            let legacy_cot = cells_on_triangle_one_based_from_mesh(&norm_mesh).unwrap();
            let legacy_ne = n_edges_on_cell_usize_from_mesh(&norm_mesh).unwrap();
            let legacy_density = compute_mesh_density_trimmed(&norm_cw, legacy_trim_c);
            let extracted_owned = extract_normalized_compact_inputs(Cow::Owned(mesh), &cw).unwrap();
            assert_eq!(extracted_owned.trim_c, legacy_trim_c);
            assert_eq!(extracted_owned.trim_v, legacy_trim_v);
            assert_eq!(extracted_owned.cells_on_triangle, legacy_cot);
            assert_eq!(extracted_owned.n_edges_on_cell, legacy_ne);
            assert_eq!(extracted_owned.mesh_density, legacy_density);
        }
    }
}
