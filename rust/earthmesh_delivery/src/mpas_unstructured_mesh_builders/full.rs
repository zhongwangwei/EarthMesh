use crate::cells_on_triangle_one_based_from_mesh;
use crate::get_edge_from_unstructured_mesh;
use crate::lonlat_degrees_from_points;
use crate::mpas_lat_lon_radians;
use crate::n_edges_on_cell_usize_from_mesh;
use crate::pad_f64_rows;
use crate::split_cartesian_components;
use crate::triangles_on_cell_one_based_from_mesh;
use crate::usize_values_to_i32;
use crate::validate_mpas_mesh;
use crate::validate_unstructured_mesh;
use crate::zero_based_padded_rows;
use crate::zero_based_pair_rows;
use crate::zero_based_triplet_rows;
use crate::MpasMesh;
use crate::UnstructuredMesh;
use earthmesh_mesh::connect_on_cell_one_based;
use earthmesh_mesh::edge_distance_angle_one_based;
use earthmesh_mesh::get_area_production_one_based;
use earthmesh_mesh::get_area_unit_one_based;
use earthmesh_mesh::lonlat_points_to_unit_xyz;
use earthmesh_mesh::order_vertices_on_cell_by_shared_edges_one_based;
use earthmesh_mesh::order_vertices_on_cell_one_based;
use earthmesh_mesh::set_weights_on_edge_one_based;
use earthmesh_mesh::standardize_vertices_on_cell_rotation_one_based;
use earthmesh_mesh::GetAreaUnitInput;
use std::io;

use super::placeholder_rows::{
    normalize_mpas_placeholder_inputs, normalized_mpas_output_trim_counts,
    trim_mpas_inserted_placeholder_rows,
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

fn build_mpas_mesh(
    mesh: &UnstructuredMesh,
    cellwidth: &[f64],
    nxp: usize,
    step: usize,
    open: bool,
) -> io::Result<MpasMesh> {
    let (mesh, cellwidth) = normalize_mpas_placeholder_inputs(mesh, cellwidth)?;
    let mesh = &mesh;
    let (trim_cell_rows, trim_vertex_rows) = normalized_mpas_output_trim_counts(mesh);
    let cellwidth = cellwidth.as_slice();
    validate_unstructured_mesh(mesh)?;
    if cellwidth.len() != mesh.w_points.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "cellwidth length {} must match w_points length {}",
                cellwidth.len(),
                mesh.w_points.len()
            ),
        ));
    }
    if nxp == 0 || step == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "nxp and step must be positive for MPAS nominalMinDc",
        ));
    }
    if cellwidth
        .iter()
        .any(|value| !value.is_finite() || *value <= 0.0)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "cellwidth values must be finite and positive",
        ));
    }

    let cells_on_triangle = cells_on_triangle_one_based_from_mesh(mesh)?;
    let vertices_on_cell = triangles_on_cell_one_based_from_mesh(mesh)?;
    let n_edges_on_cell = n_edges_on_cell_usize_from_mesh(mesh)?;
    let triangle_lonlat = lonlat_degrees_from_points(&mesh.m_points);
    let cell_lonlat = lonlat_degrees_from_points(&mesh.w_points);
    let edge_output = get_edge_from_unstructured_mesh(mesh)?;

    let vertices = lonlat_points_to_unit_xyz(&triangle_lonlat);
    let cells = lonlat_points_to_unit_xyz(&cell_lonlat);
    let edge_points = lonlat_points_to_unit_xyz(&edge_output.edge_points);

    let ordered_vertices_on_cell =
        order_vertices_on_cell_one_based(&cells, &vertices, &vertices_on_cell, &n_edges_on_cell)
            .and_then(|ordered| {
                standardize_vertices_on_cell_rotation_one_based(&ordered, &n_edges_on_cell)
            })
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "failed to order MPAS verticesOnCell from unstructured mesh",
                )
            })?;
    let mut ordered_vertices_on_cell = ordered_vertices_on_cell;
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
        .and_then(|ordered| {
            standardize_vertices_on_cell_rotation_one_based(&ordered, &n_edges_on_cell)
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

    let lon_edge_degrees = edge_output
        .edge_points
        .iter()
        .map(|point| point.lon_degrees)
        .collect::<Vec<_>>();
    let lat_edge_degrees = edge_output
        .edge_points
        .iter()
        .map(|point| point.lat_degrees)
        .collect::<Vec<_>>();
    let lat_vertex_degrees = triangle_lonlat
        .iter()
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

    // An open site has no cell to weigh: its edges are left without weights,
    // as an edge with no second cell is.
    let weighed_cells_on_edge = if open {
        edge_output
            .cells_on_edge
            .iter()
            .map(|cells| cells.map(|cell| if n_edges_on_cell[cell] == 0 { 0 } else { cell }))
            .collect::<Vec<_>>()
    } else {
        edge_output.cells_on_edge.clone()
    };
    let weights = set_weights_on_edge_one_based(
        &area.area_cell,
        &edge_metrics.angle_edge,
        &edge_metrics.dc_edge,
        &edge_metrics.dv_edge,
        &area.kite_areas_on_vertex,
        &cell_connectivity.edges_on_cell,
        &cells_on_triangle,
        &weighed_cells_on_edge,
        &ordered_vertices_on_cell,
        &edge_output.vertices_on_edge,
        &n_edges_on_cell,
    )
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to compute MPAS weightsOnEdge payload",
        )
    })?;

    let (x_vertex, y_vertex, z_vertex) = split_cartesian_components(&vertices);
    let (x_cell, y_cell, z_cell) = split_cartesian_components(&cells);
    let (x_edge, y_edge, z_edge) = split_cartesian_components(&edge_points);
    let (lat_cell, lon_cell) = mpas_lat_lon_radians(&cell_lonlat);
    let (lat_vertex, lon_vertex) = mpas_lat_lon_radians(&triangle_lonlat);
    let (lat_edge, lon_edge) = mpas_lat_lon_radians(&edge_output.edge_points);

    let min_cellwidth = cellwidth.iter().copied().fold(f64::INFINITY, f64::min);
    let mesh_density = cellwidth
        .iter()
        .map(|width| (min_cellwidth / width).powi(4))
        .collect::<Vec<_>>();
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
    let nominal_min_dc = nominal_min_dc_km / earthmesh_core::EARTH_RADIUS_METERS * 1000.0;

    let mut mpas = MpasMesh {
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
        n_edges_on_cell: usize_values_to_i32("n_edges_on_cell", &n_edges_on_cell)?,
        cells_on_cell: zero_based_padded_rows(
            "cells_on_cell",
            &cell_connectivity.cells_on_cell,
            10,
        )?,
        vertices_on_cell: zero_based_padded_rows(
            "vertices_on_cell",
            &ordered_vertices_on_cell,
            10,
        )?,
        edges_on_cell: zero_based_padded_rows(
            "edges_on_cell",
            &cell_connectivity.edges_on_cell,
            10,
        )?,
        cells_on_vertex: zero_based_triplet_rows("cells_on_vertex", &edge_output.cells_on_vertex)?,
        edges_on_vertex: zero_based_triplet_rows("edges_on_vertex", &edge_output.edges_on_vertex)?,
        cells_on_edge: zero_based_pair_rows("cells_on_edge", &edge_output.cells_on_edge)?,
        vertices_on_edge: zero_based_pair_rows("vertices_on_edge", &edge_output.vertices_on_edge)?,
        n_edges_on_edge: usize_values_to_i32("n_edges_on_edge", &weights.n_edges_on_edge)?,
        edges_on_edge: zero_based_padded_rows("edges_on_edge", &weights.edges_on_edge, 20)?,
        area_cell: area.area_cell,
        area_triangle: area.area_triangle,
        kite_areas_on_vertex: area
            .kite_areas_on_vertex
            .into_iter()
            .map(|row| row.to_vec())
            .collect(),
        dv_edge: edge_metrics.dv_edge,
        dc_edge: edge_metrics.dc_edge,
        angle_edge: edge_metrics.angle_edge,
        weights_on_edge: pad_f64_rows(&weights.weights_on_edge, 20),
        mesh_density,
        nominal_min_dc,
        error_segment: weights.error_segment,
    };
    trim_mpas_inserted_placeholder_rows(&mut mpas, trim_cell_rows, trim_vertex_rows);
    if !open {
        validate_mpas_mesh(&mpas)?;
    }
    Ok(mpas)
}
