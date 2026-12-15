use super::*;
use rayon::prelude::*;

/// Single-vertex output from `orderVertexArrays`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct OrderedVertexArrays {
    pub edges_on_vertex: [usize; 3],
    pub cells_on_vertex: [usize; 3],
}

/// Array-level output from the Canonical-indexed `orderVertexArrays` port.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct OrderedVertexArraysOutput {
    pub edges_on_vertex: Vec<[usize; 3]>,
    pub cells_on_vertex: Vec<[usize; 3]>,
}

/// Port of the per-vertex mutation/rebuild workflow in `MOD_grid_preprocess:orderVertexArrays`.
///
/// This preserves the Canonical algorithm: mutate `edgesOnVertex` by repeatedly
/// swapping the next smallest positive-CCW edge into the following slot, then
/// rebuild `cellsOnVertex` from `verticesOnEdge` and `cellsOnEdge`.
pub fn order_vertex_arrays_for_vertex(
    vertex_id: usize,
    vertex: CartesianPoint,
    edges_on_vertex: [usize; 3],
    edge_points: &[CartesianPoint],
    vertices_on_edge: &[[usize; 2]],
    cells_on_edge: &[[usize; 2]],
) -> Option<OrderedVertexArrays> {
    let mut ordered_edges = edges_on_vertex;

    for j in 0..3 {
        let edge1 = ordered_edges[j];
        if edge1 == 0 {
            continue;
        }
        let canonical_edge = *edge_points.get(edge1)?;
        let mut candidate_slots = [0usize; 2];
        let mut candidate_points = [CartesianPoint::new(0.0, 0.0, 0.0); 2];
        let mut count = 0usize;
        for slot in (j + 1)..3 {
            if ordered_edges[slot] > 0 {
                candidate_slots[count] = slot;
                candidate_points[count] = *edge_points.get(ordered_edges[slot])?;
                count += 1;
            }
        }
        let Some(relative_slot) =
            next_ccw_edge_candidate_slot(vertex, canonical_edge, &candidate_points[..count])
        else {
            continue;
        };
        let swap_slot = candidate_slots[relative_slot];
        if swap_slot != j + 1 {
            ordered_edges.swap(j + 1, swap_slot);
        }
    }

    let mut ordered_cells = [0usize; 3];
    for j in 0..3 {
        let edge = ordered_edges[j];
        if edge == 0 {
            continue;
        }
        let vertices = *vertices_on_edge.get(edge)?;
        let cells = *cells_on_edge.get(edge)?;
        ordered_cells[j] = if vertex_id == vertices[0] {
            cells[0]
        } else {
            cells[1]
        };
    }

    Some(OrderedVertexArrays {
        edges_on_vertex: ordered_edges,
        cells_on_vertex: ordered_cells,
    })
}

/// Canonical-indexed array wrapper for `MOD_grid_preprocess:orderVertexArrays`.
///
/// Indices `0` and `1` are preserved/skipped so existing Canonical-style ids can
/// be used directly while the rest of the mesh workflow is current.
pub fn order_vertex_arrays_one_based(
    vertex_points: &[CartesianPoint],
    edge_points: &[CartesianPoint],
    edges_on_vertex: &[[usize; 3]],
    vertices_on_edge: &[[usize; 2]],
    cells_on_edge: &[[usize; 2]],
) -> Option<OrderedVertexArraysOutput> {
    let mut ordered_edges = edges_on_vertex.to_vec();
    let ordered_cells = order_vertex_arrays_in_place_one_based(
        vertex_points,
        edge_points,
        &mut ordered_edges,
        vertices_on_edge,
        cells_on_edge,
    )?;
    Some(OrderedVertexArraysOutput {
        edges_on_vertex: ordered_edges,
        cells_on_vertex: ordered_cells,
    })
}

/// In-place companion to [`order_vertex_arrays_one_based`] that sorts
/// `edges_on_vertex` without cloning and returns `cells_on_vertex`.
pub fn order_vertex_arrays_in_place_one_based(
    vertex_points: &[CartesianPoint],
    edge_points: &[CartesianPoint],
    edges_on_vertex: &mut [[usize; 3]],
    vertices_on_edge: &[[usize; 2]],
    cells_on_edge: &[[usize; 2]],
) -> Option<Vec<[usize; 3]>> {
    if edges_on_vertex.len() < vertex_points.len() {
        return None;
    }

    let mut ordered_cells = vec![[0usize; 3]; vertex_points.len()];

    if vertex_points.len() > 2 {
        edges_on_vertex[2..vertex_points.len()]
            .par_iter_mut()
            .zip(&mut ordered_cells[2..])
            .enumerate()
            .try_for_each(|(idx, (edges_slot, cells_slot))| -> Option<()> {
                let vertex_id = idx + 2;
                let ordered = order_vertex_arrays_for_vertex(
                    vertex_id,
                    vertex_points[vertex_id],
                    *edges_slot,
                    edge_points,
                    vertices_on_edge,
                    cells_on_edge,
                )?;
                *edges_slot = ordered.edges_on_vertex;
                *cells_slot = ordered.cells_on_vertex;
                Some(())
            })?;
    }

    Some(ordered_cells)
}
