use rayon::prelude::*;

/// Output of `MOD_grid_preprocess:set_weightsOnEdge`.
#[derive(Debug, Clone, PartialEq)]
pub struct WeightsOnEdgeOutput {
    pub weights_on_edge: Vec<Vec<f64>>,
    pub edges_on_edge: Vec<Vec<usize>>,
    pub n_edges_on_edge: Vec<usize>,
    pub error_segment: Vec<f64>,
}

/// Fixed-width contiguous output of `MOD_grid_preprocess:set_weightsOnEdge`
/// matching MPAS `maxEdges2 = 20` with zero-based file edge ids.
#[derive(Debug, Clone, PartialEq)]
pub struct FixedWeightsOnEdgeOutput {
    pub weights_on_edge: Vec<[f64; 20]>,
    pub edges_on_edge: Vec<[i32; 20]>,
    pub n_edges_on_edge: Vec<i32>,
    pub error_segment: Vec<f64>,
}

fn find_index_in_prefix(index: usize, indices: &[usize], n_indices: usize) -> Option<usize> {
    indices
        .iter()
        .take(n_indices)
        .position(|candidate| *candidate == index)
}

#[allow(clippy::too_many_arguments)]
fn compute_edge_weights_kernel(
    edge_id: usize,
    cell1: usize,
    cell2: usize,
    edge_vertices: [usize; 2],
    area_cell: &[f64],
    angle_edge: &[f64],
    dc_edge: &[f64],
    dv_edge: &[f64],
    kite_areas_on_vertex: &[[f64; 3]],
    edges_on_cell: &[Vec<usize>],
    cells_on_vertex: &[[usize; 3]],
    cells_on_edge: &[[usize; 2]],
    vertices_on_cell: &[Vec<usize>],
    n_edges_on_cell: &[usize],
    mut emit: impl FnMut(usize, usize, f64) -> Option<()>,
) -> Option<(usize, f64)> {
    let ne1 = *n_edges_on_cell.get(cell1)?;
    let ne2 = *n_edges_on_cell.get(cell2)?;

    let mut nw_total = 0usize;
    let mut v_edge = 0.0;
    let mut riv_stack = [0.0_f64; 16];
    let mut riv_heap = Vec::new();
    let mut edge_stack = [0_usize; 16];
    let mut edge_heap = Vec::new();

    for side in 0..2 {
        let (cell_id, vertex_start, tev2, ne) = if side == 0 {
            (cell1, edge_vertices[1], -1.0, ne1)
        } else {
            (cell2, edge_vertices[0], 1.0, ne2)
        };
        if ne == 0
            || vertices_on_cell.get(cell_id)?.len() < ne
            || edges_on_cell.get(cell_id)?.len() < ne
        {
            return None;
        }
        let area = *area_cell.get(cell_id)?;
        if area == 0.0 {
            return None;
        }

        let riv_wrap: &[f64] = if ne <= 8 {
            for (pos, vertex_id) in vertices_on_cell[cell_id]
                .iter()
                .copied()
                .take(ne)
                .enumerate()
            {
                let cells_for_vertex = *cells_on_vertex.get(vertex_id)?;
                let kite_slot = cells_for_vertex
                    .iter()
                    .position(|candidate| *candidate == cell_id)?;
                let val = kite_areas_on_vertex.get(vertex_id)?[kite_slot] / area;
                riv_stack[pos] = val;
                riv_stack[pos + ne] = val;
            }
            &riv_stack[..2 * ne]
        } else {
            riv_heap.clear();
            riv_heap.reserve(2 * ne);
            for vertex_id in vertices_on_cell[cell_id].iter().copied().take(ne) {
                let cells_for_vertex = *cells_on_vertex.get(vertex_id)?;
                let kite_slot = cells_for_vertex
                    .iter()
                    .position(|candidate| *candidate == cell_id)?;
                riv_heap.push(kite_areas_on_vertex.get(vertex_id)?[kite_slot] / area);
            }
            riv_heap.extend_from_within(0..ne);
            &riv_heap
        };

        let vertex_index = find_index_in_prefix(vertex_start, &vertices_on_cell[cell_id], ne)?;
        let edge_index_cell = find_index_in_prefix(edge_id, &edges_on_cell[cell_id], ne)?;
        let edge_index: &[usize] = if ne <= 8 {
            let src = &edges_on_cell[cell_id][0..ne];
            edge_stack[..ne].copy_from_slice(src);
            edge_stack[ne..2 * ne].copy_from_slice(src);
            &edge_stack[..2 * ne]
        } else {
            edge_heap.clear();
            edge_heap.reserve(2 * ne);
            edge_heap.extend_from_slice(&edges_on_cell[cell_id][0..ne]);
            edge_heap.extend_from_within(0..ne);
            &edge_heap
        };

        for local_edge_slot in 0..(ne - 1) {
            let wrapped_index = vertex_index + local_edge_slot;
            let mut kahan_sum = 0.0;
            let mut kahan_c = 0.0;
            for value in &riv_wrap[vertex_index..=wrapped_index] {
                let kahan_y = *value - kahan_c;
                let kahan_t = kahan_sum + kahan_y;
                kahan_c = (kahan_t - kahan_sum) - kahan_y;
                kahan_sum = kahan_t;
            }
            let raw_weight = (kahan_sum - 0.5) * tev2;
            let contributing_edge_id = edge_index[edge_index_cell + local_edge_slot + 1];
            let factor = *dv_edge.get(contributing_edge_id)? / *dc_edge.get(edge_id)?;
            let mut weight = raw_weight * factor;
            if cells_on_edge.get(contributing_edge_id)?[1] == cell_id {
                weight = -weight;
            }
            v_edge += angle_edge.get(contributing_edge_id)?.cos() * weight;
            let output_slot = nw_total + local_edge_slot;
            emit(output_slot, contributing_edge_id, weight)?;
        }

        nw_total += ne - 1;
    }

    let ve = -angle_edge[edge_id].sin();
    Some((nw_total, (v_edge - ve).abs()))
}

/// Port of `MOD_grid_preprocess:set_weightsOnEdge`.
///
/// The routine computes MPAS-compatible edge stencils and reconstruction
/// weights for Canonical-indexed mesh arrays. Weight rows are stored compactly per
/// edge rather than in a fixed `maxEdges2 x num_edge` matrix.
pub fn set_weights_on_edge_one_based(
    area_cell: &[f64],
    angle_edge: &[f64],
    dc_edge: &[f64],
    dv_edge: &[f64],
    kite_areas_on_vertex: &[[f64; 3]],
    edges_on_cell: &[Vec<usize>],
    cells_on_vertex: &[[usize; 3]],
    cells_on_edge: &[[usize; 2]],
    vertices_on_cell: &[Vec<usize>],
    vertices_on_edge: &[[usize; 2]],
    n_edges_on_cell: &[usize],
) -> Option<WeightsOnEdgeOutput> {
    let num_edges = cells_on_edge.len();
    if vertices_on_edge.len() != num_edges
        || angle_edge.len() < num_edges
        || dc_edge.len() < num_edges
        || dv_edge.len() < num_edges
    {
        return None;
    }

    let mut weights_on_edge = vec![Vec::new(); num_edges];
    let mut edges_on_edge = vec![Vec::new(); num_edges];
    let mut n_edges_on_edge = vec![0usize; num_edges];
    let mut error_segment = vec![0.0; num_edges];

    if num_edges > 2 {
        weights_on_edge[2..]
            .par_iter_mut()
            .zip(&mut edges_on_edge[2..])
            .zip(&mut n_edges_on_edge[2..])
            .zip(&mut error_segment[2..])
            .enumerate()
            .try_for_each(
                |(idx, (((weights_row, edges_row), n_edges_slot), error_slot))| -> Option<()> {
                    let edge_id = idx + 2;
                    let [cell1, cell2] = cells_on_edge[edge_id];
                    let edge_vertices = vertices_on_edge[edge_id];
                    if cell1 == 0
                        || cell2 == 0
                        || edge_vertices[0] == 0
                        || edge_vertices[1] == 0
                        || cell1 >= n_edges_on_cell.len()
                        || cell2 >= n_edges_on_cell.len()
                    {
                        return Some(());
                    }
                    let total_cap = n_edges_on_cell[cell1].saturating_sub(1)
                        + n_edges_on_cell[cell2].saturating_sub(1);
                    weights_row.reserve(total_cap);
                    edges_row.reserve(total_cap);
                    let (nw, err) = compute_edge_weights_kernel(
                        edge_id,
                        cell1,
                        cell2,
                        edge_vertices,
                        area_cell,
                        angle_edge,
                        dc_edge,
                        dv_edge,
                        kite_areas_on_vertex,
                        edges_on_cell,
                        cells_on_vertex,
                        cells_on_edge,
                        vertices_on_cell,
                        n_edges_on_cell,
                        |_, contrib_edge, weight| {
                            edges_row.push(contrib_edge);
                            weights_row.push(weight);
                            Some(())
                        },
                    )?;
                    *n_edges_slot = nw;
                    *error_slot = err;
                    Some(())
                },
            )?;
    }

    Some(WeightsOnEdgeOutput {
        weights_on_edge,
        edges_on_edge,
        n_edges_on_edge,
        error_segment,
    })
}

/// Fixed-width contiguous variant of [`set_weights_on_edge_one_based`] writing
/// directly into `[T; 20]` rows with zero per-edge heap allocations.
pub fn set_weights_on_edge_fixed_one_based(
    area_cell: &[f64],
    angle_edge: &[f64],
    dc_edge: &[f64],
    dv_edge: &[f64],
    kite_areas_on_vertex: &[[f64; 3]],
    edges_on_cell: &[Vec<usize>],
    cells_on_vertex: &[[usize; 3]],
    cells_on_edge: &[[usize; 2]],
    vertices_on_cell: &[Vec<usize>],
    vertices_on_edge: &[[usize; 2]],
    n_edges_on_cell: &[usize],
) -> Option<FixedWeightsOnEdgeOutput> {
    let num_edges = cells_on_edge.len();
    if vertices_on_edge.len() != num_edges
        || angle_edge.len() < num_edges
        || dc_edge.len() < num_edges
        || dv_edge.len() < num_edges
    {
        return None;
    }

    let mut weights_on_edge = vec![[0.0; 20]; num_edges];
    let mut edges_on_edge = vec![[0i32; 20]; num_edges];
    let mut n_edges_on_edge = vec![0i32; num_edges];
    let mut error_segment = vec![0.0; num_edges];

    if num_edges > 2 {
        weights_on_edge[2..]
            .par_iter_mut()
            .zip(&mut edges_on_edge[2..])
            .zip(&mut n_edges_on_edge[2..])
            .zip(&mut error_segment[2..])
            .enumerate()
            .try_for_each(
                |(idx, (((weights_row, edges_row), n_edges_slot), error_slot))| -> Option<()> {
                    let edge_id = idx + 2;
                    let [cell1, cell2] = cells_on_edge[edge_id];
                    let edge_vertices = vertices_on_edge[edge_id];
                    if cell1 == 0
                        || cell2 == 0
                        || edge_vertices[0] == 0
                        || edge_vertices[1] == 0
                        || cell1 >= n_edges_on_cell.len()
                        || cell2 >= n_edges_on_cell.len()
                    {
                        return Some(());
                    }
                    let total_cap = n_edges_on_cell[cell1].saturating_sub(1)
                        + n_edges_on_cell[cell2].saturating_sub(1);
                    if total_cap > 20 {
                        return None;
                    }
                    let (nw, err) = compute_edge_weights_kernel(
                        edge_id,
                        cell1,
                        cell2,
                        edge_vertices,
                        area_cell,
                        angle_edge,
                        dc_edge,
                        dv_edge,
                        kite_areas_on_vertex,
                        edges_on_cell,
                        cells_on_vertex,
                        cells_on_edge,
                        vertices_on_cell,
                        n_edges_on_cell,
                        |slot, contrib_edge, weight| {
                            let id = if contrib_edge == 0 {
                                0
                            } else {
                                i32::try_from(contrib_edge - 1).ok()?
                            };
                            edges_row[slot] = id;
                            weights_row[slot] = weight;
                            Some(())
                        },
                    )?;
                    *n_edges_slot = i32::try_from(nw).ok()?;
                    *error_slot = err;
                    Some(())
                },
            )?;
    }

    Some(FixedWeightsOnEdgeOutput {
        weights_on_edge,
        edges_on_edge,
        n_edges_on_edge,
        error_segment,
    })
}
