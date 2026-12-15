use super::*;
use rayon::prelude::*;

/// Production-facing `GetEdge` output after the same post-processing sequence
/// used by the global mesh workflow.
#[derive(Debug, Clone, PartialEq)]
pub struct GetEdgeProductionOutput {
    pub cells_on_edge: Vec<[usize; 2]>,
    pub vertices_on_edge: Vec<[usize; 2]>,
    pub edges_on_vertex: Vec<[usize; 3]>,
    pub cells_on_vertex: Vec<[usize; 3]>,
    pub edge_points: Vec<LonLatDegrees>,
}

/// Production wrapper for `MOD_grid_preprocess:GetEdge` plus the immediate
/// post-processing used before MPAS-style mesh outputs are consumed.
///
/// The sequence matches the current workflow surfaces:
/// `GetEdge`, `GetSort_verticesOnEdge`, optional `vp` midpoint generation, and
/// `orderVertexArrays`.
pub fn get_edge_production_one_based(
    triangle_neighbors: &[[usize; 3]],
    cells_on_vertex: &[[usize; 3]],
    triangle_lonlat: &[LonLatDegrees],
    cell_lonlat: &[LonLatDegrees],
) -> Option<GetEdgeProductionOutput> {
    let (output, _, _) = get_edge_production_with_unit_xyz_one_based(
        triangle_neighbors,
        cells_on_vertex,
        triangle_lonlat,
        cell_lonlat,
    )?;
    Some(output)
}

/// Same as [`get_edge_production_one_based`], also returning the unit-XYZ points
/// computed for `triangle_lonlat` and `edge_points` so downstream MPAS
/// builders do not re-run spherical-to-Cartesian trigonometry on every triangle
/// and edge.
pub fn get_edge_production_with_unit_xyz_one_based(
    triangle_neighbors: &[[usize; 3]],
    cells_on_vertex: &[[usize; 3]],
    triangle_lonlat: &[LonLatDegrees],
    cell_lonlat: &[LonLatDegrees],
) -> Option<(
    GetEdgeProductionOutput,
    Vec<CartesianPoint>,
    Vec<CartesianPoint>,
)> {
    let mut connectivity = get_edge_connectivity_one_based(triangle_neighbors, cells_on_vertex)?;
    order_vertices_on_edge_in_place_one_based(
        triangle_lonlat,
        cell_lonlat,
        &connectivity.cells_on_edge,
        &mut connectivity.vertices_on_edge,
    )?;
    let edge_points =
        edge_midpoints_from_cells_one_based(&connectivity.cells_on_edge, cell_lonlat)?;
    let triangle_points = triangle_lonlat
        .par_iter()
        .copied()
        .map(lonlat_degrees_to_unit_xyz)
        .collect::<Vec<_>>();
    let edge_points_cartesian = edge_points
        .par_iter()
        .copied()
        .map(lonlat_degrees_to_unit_xyz)
        .collect::<Vec<_>>();
    let ordered_cells_on_vertex = order_vertex_arrays_in_place_one_based(
        &triangle_points,
        &edge_points_cartesian,
        &mut connectivity.edges_on_vertex,
        &connectivity.vertices_on_edge,
        &connectivity.cells_on_edge,
    )?;

    Some((
        GetEdgeProductionOutput {
            cells_on_edge: connectivity.cells_on_edge,
            vertices_on_edge: connectivity.vertices_on_edge,
            edges_on_vertex: connectivity.edges_on_vertex,
            cells_on_vertex: ordered_cells_on_vertex,
            edge_points,
        },
        triangle_points,
        edge_points_cartesian,
    ))
}

/// Port of the optional `vp` midpoint calculation in `MOD_grid_preprocess:GetEdge`.
///
/// For each Canonical-indexed edge id from `2..`, the edge point is the spherical
/// centroid of the two neighboring polygon cell centers `wp(cellsOnEdge(:, k), :)`.
pub fn edge_midpoints_from_cells_one_based(
    cells_on_edge: &[[usize; 2]],
    cell_lonlat: &[LonLatDegrees],
) -> Option<Vec<LonLatDegrees>> {
    let mut midpoints = vec![LonLatDegrees::new(0.0, 0.0); cells_on_edge.len()];
    if cells_on_edge.len() > 2 {
        midpoints[2..]
            .par_iter_mut()
            .enumerate()
            .try_for_each(|(idx, slot)| -> Option<()> {
                let cells = cells_on_edge[idx + 2];
                let cell1 = *cell_lonlat.get(cells[0])?;
                let cell2 = *cell_lonlat.get(cells[1])?;
                *slot = spherical_centroid_degrees(&[cell1, cell2])?;
                Some(())
            })?;
    }
    Some(midpoints)
}
