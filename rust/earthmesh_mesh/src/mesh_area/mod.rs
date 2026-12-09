use super::*;
use rayon::prelude::*;

/// Borrowed inputs for the Canonical-indexed subset of `MOD_grid_preprocess:GetArea`.
///
/// Index `0` is unused and index `1` is skipped to mirror the Canonical loops
/// that run from `2` through the allocated counts. Positive connectivity ids
/// are therefore used directly as Rust vector indices.
#[derive(Debug, Clone, Copy)]
pub struct GetAreaUnitInput<'a> {
    pub vertices: &'a [CartesianPoint],
    pub edge_points: &'a [CartesianPoint],
    pub cell_points: &'a [CartesianPoint],
    pub cells_on_vertex: &'a [[usize; 3]],
    pub edges_on_vertex: &'a [[usize; 3]],
    pub cells_on_edge: &'a [[usize; 2]],
    pub vertices_on_cell: &'a [Vec<usize>],
    pub n_edges_on_cell: &'a [usize],
}

/// Unit-sphere area outputs from the Canonical-indexed `GetArea` subset.
#[derive(Debug, Clone, PartialEq)]
pub struct GetAreaUnitOutput {
    pub kite_areas_on_vertex: Vec<[f64; 3]>,
    pub area_triangle: Vec<f64>,
    pub area_cell: Vec<f64>,
}

/// Relative reconstruction error summary printed by `MOD_grid_preprocess:GetArea`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AreaTriangleReconstructionError {
    pub max_relative: f64,
    pub avg_relative: f64,
}

/// Port of the core array workflow in `MOD_grid_preprocess:GetArea`.
///
/// This keeps the Canonical indexing convention and computes:
///
/// - `kiteAreasOnVertex(icv, i)` from consecutive edge pairs around a vertex.
/// - `areaTriangle(i)` as the sum of the three kite slots for each vertex.
/// - `areaCell(i)` by fan-triangulating `verticesOnCell(:, i)`.
pub fn get_area_unit_one_based(input: GetAreaUnitInput<'_>) -> Option<GetAreaUnitOutput> {
    if input.cells_on_vertex.len() < input.vertices.len()
        || input.edges_on_vertex.len() < input.vertices.len()
    {
        return None;
    }

    let mut kite_areas_on_vertex = vec![[0.0; 3]; input.vertices.len()];
    let mut area_triangle = vec![0.0; input.vertices.len()];
    if input.n_edges_on_cell.len() < input.cell_points.len() {
        return None;
    }

    let mut area_cell = vec![0.0; input.cell_points.len()];

    if input.vertices.len() > 2 {
        kite_areas_on_vertex[2..]
            .par_iter_mut()
            .zip(&mut area_triangle[2..])
            .enumerate()
            .try_for_each(|(idx, (kites_slot, tri_area_slot))| -> Option<()> {
                let vertex_id = idx + 2;
                let vertex = input.vertices[vertex_id];
                let cells_on_vertex = input.cells_on_vertex[vertex_id];
                let edges_on_vertex = input.edges_on_vertex[vertex_id];

                for edge_slot in 0..3 {
                    let next_edge_slot = (edge_slot + 1) % 3;
                    let edge1 = edges_on_vertex[edge_slot];
                    let edge2 = edges_on_vertex[next_edge_slot];
                    if edge1 == 0 || edge2 == 0 {
                        continue;
                    }

                    let edge1_cells = *input.cells_on_edge.get(edge1)?;
                    let edge2_cells = *input.cells_on_edge.get(edge2)?;
                    let Some(cell_id) = shared_cell_for_edge_pair(edge1_cells, edge2_cells) else {
                        continue;
                    };
                    let Some(vertex_cell_slot) = vertex_cell_position(cells_on_vertex, cell_id)
                    else {
                        continue;
                    };

                    let edge1_point = *input.edge_points.get(edge1)?;
                    let edge2_point = *input.edge_points.get(edge2)?;
                    let cell_point = *input.cell_points.get(cell_id)?;
                    kites_slot[vertex_cell_slot] =
                        spherical_kite_area_unit(vertex, edge1_point, edge2_point, cell_point);
                }
                *tri_area_slot = kites_slot.iter().sum();
                Some(())
            })?;
    }

    if input.cell_points.len() > 2 {
        area_cell[2..].par_iter_mut().enumerate().try_for_each(
            |(idx, cell_area_slot)| -> Option<()> {
                let cell_id = idx + 2;
                let Some(vertex_ids) = input.vertices_on_cell.get(cell_id) else {
                    return Some(());
                };
                if vertex_ids.len() < 3 {
                    return Some(());
                }
                let num_edges = *input.n_edges_on_cell.get(cell_id)?;
                if num_edges < 3 || num_edges > vertex_ids.len() {
                    return Some(());
                }
                if vertex_ids.len() <= 16 {
                    let mut buf = [CartesianPoint::new(0.0, 0.0, 0.0); 16];
                    for (slot, &vertex_id) in vertex_ids.iter().enumerate() {
                        buf[slot] = *input.vertices.get(vertex_id)?;
                    }
                    *cell_area_slot = spherical_cell_area_from_vertices_unit(
                        &buf[..vertex_ids.len()],
                        num_edges,
                    )?;
                } else {
                    let vertices = vertex_ids
                        .iter()
                        .map(|vertex_id| input.vertices.get(*vertex_id).copied())
                        .collect::<Option<Vec<_>>>()?;
                    *cell_area_slot = spherical_cell_area_from_vertices_unit(&vertices, num_edges)?;
                }
                Some(())
            },
        )?;
    }

    Some(GetAreaUnitOutput {
        kite_areas_on_vertex,
        area_triangle,
        area_cell,
    })
}
