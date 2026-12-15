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

trait EdgeWeightsView {
    fn n_edges(&self, cell: usize) -> Option<usize>;
    fn cell_ring_len(&self, cell: usize) -> Option<usize>;
    fn edge_ring_len(&self, cell: usize) -> Option<usize>;
    fn vertex_on_cell(&self, cell: usize, slot: usize) -> Option<usize>;
    fn edge_on_cell(&self, cell: usize, slot: usize) -> Option<usize>;
    fn kite_slot_for_cell(&self, vertex: usize, cell: usize) -> Option<usize>;
    fn edge_cell_1(&self, edge: usize) -> Option<usize>;
}

struct OneBasedWeightsView<'a> {
    edges_on_cell: &'a [Vec<usize>],
    cells_on_vertex: &'a [[usize; 3]],
    cells_on_edge: &'a [[usize; 2]],
    vertices_on_cell: &'a [Vec<usize>],
    n_edges_on_cell: &'a [usize],
}

impl EdgeWeightsView for OneBasedWeightsView<'_> {
    fn n_edges(&self, cell: usize) -> Option<usize> {
        self.n_edges_on_cell.get(cell).copied()
    }
    fn cell_ring_len(&self, cell: usize) -> Option<usize> {
        self.vertices_on_cell.get(cell).map(Vec::len)
    }
    fn edge_ring_len(&self, cell: usize) -> Option<usize> {
        self.edges_on_cell.get(cell).map(Vec::len)
    }
    fn vertex_on_cell(&self, cell: usize, slot: usize) -> Option<usize> {
        Some(self.vertices_on_cell[cell][slot])
    }
    fn edge_on_cell(&self, cell: usize, slot: usize) -> Option<usize> {
        Some(self.edges_on_cell[cell][slot])
    }
    fn kite_slot_for_cell(&self, vertex: usize, cell: usize) -> Option<usize> {
        self.cells_on_vertex
            .get(vertex)?
            .iter()
            .position(|&candidate| candidate == cell)
    }
    fn edge_cell_1(&self, edge: usize) -> Option<usize> {
        self.cells_on_edge.get(edge).map(|pair| pair[1])
    }
}

struct CompactWeightsView<'a> {
    edges_on_cell: &'a [[i32; 10]],
    kite_cells_on_vertex: &'a [[i32; 3]],
    cells_on_edge: &'a [[i32; 2]],
    vertices_on_cell: &'a [[i32; 10]],
    n_edges_on_cell: &'a [i32],
}

impl EdgeWeightsView for CompactWeightsView<'_> {
    fn n_edges(&self, cell: usize) -> Option<usize> {
        usize::try_from(*self.n_edges_on_cell.get(cell)?).ok()
    }
    fn cell_ring_len(&self, cell: usize) -> Option<usize> {
        self.vertices_on_cell.get(cell).map(|row| row.len())
    }
    fn edge_ring_len(&self, cell: usize) -> Option<usize> {
        self.edges_on_cell.get(cell).map(|row| row.len())
    }
    fn vertex_on_cell(&self, cell: usize, slot: usize) -> Option<usize> {
        usize::try_from(self.vertices_on_cell[cell][slot]).ok()
    }
    fn edge_on_cell(&self, cell: usize, slot: usize) -> Option<usize> {
        usize::try_from(self.edges_on_cell[cell][slot]).ok()
    }
    fn kite_slot_for_cell(&self, vertex: usize, cell: usize) -> Option<usize> {
        let target = i32::try_from(cell).ok()?;
        self.kite_cells_on_vertex
            .get(vertex)?
            .iter()
            .position(|&candidate| candidate == target)
    }
    fn edge_cell_1(&self, edge: usize) -> Option<usize> {
        usize::try_from(self.cells_on_edge.get(edge)?[1]).ok()
    }
}

#[allow(clippy::too_many_arguments)]
fn compute_edge_weights_core<V: EdgeWeightsView>(
    edge_id: usize,
    cell1: usize,
    cell2: usize,
    edge_vertices: [usize; 2],
    area_cell: &[f64],
    angle_edge: &[f64],
    dc_edge: &[f64],
    dv_edge: &[f64],
    kite_areas_on_vertex: &[[f64; 3]],
    view: &V,
    mut emit: impl FnMut(usize, usize, f64) -> Option<()>,
) -> Option<(usize, f64)> {
    let ne1 = view.n_edges(cell1)?;
    let ne2 = view.n_edges(cell2)?;

    let mut nw_total = 0usize;
    let mut v_edge = 0.0;
    let mut riv_stack = [0.0_f64; 20];
    let mut riv_heap = Vec::new();
    let mut edge_stack = [0_usize; 20];
    let mut edge_heap = Vec::new();

    for side in 0..2 {
        let (cell_id, vertex_start, tev2, ne) = if side == 0 {
            (cell1, edge_vertices[1], -1.0, ne1)
        } else {
            (cell2, edge_vertices[0], 1.0, ne2)
        };
        if ne == 0 || view.cell_ring_len(cell_id)? < ne || view.edge_ring_len(cell_id)? < ne {
            return None;
        }
        let area = *area_cell.get(cell_id)?;
        if area == 0.0 {
            return None;
        }

        let mut vertex_index = None;
        let riv_wrap: &[f64] = if ne <= 10 {
            for pos in 0..ne {
                let vertex_id = view.vertex_on_cell(cell_id, pos)?;
                if vertex_index.is_none() && vertex_id == vertex_start {
                    vertex_index = Some(pos);
                }
                let kite_slot = view.kite_slot_for_cell(vertex_id, cell_id)?;
                let val = kite_areas_on_vertex.get(vertex_id)?[kite_slot] / area;
                riv_stack[pos] = val;
                riv_stack[pos + ne] = val;
            }
            &riv_stack[..2 * ne]
        } else {
            riv_heap.clear();
            riv_heap.reserve(2 * ne);
            for pos in 0..ne {
                let vertex_id = view.vertex_on_cell(cell_id, pos)?;
                if vertex_index.is_none() && vertex_id == vertex_start {
                    vertex_index = Some(pos);
                }
                let kite_slot = view.kite_slot_for_cell(vertex_id, cell_id)?;
                riv_heap.push(kite_areas_on_vertex.get(vertex_id)?[kite_slot] / area);
            }
            riv_heap.extend_from_within(0..ne);
            &riv_heap
        };
        let vertex_index = vertex_index?;

        let mut edge_index_cell = None;
        let edge_index: &[usize] = if ne <= 10 {
            for pos in 0..ne {
                let e = view.edge_on_cell(cell_id, pos)?;
                if edge_index_cell.is_none() && e == edge_id {
                    edge_index_cell = Some(pos);
                }
                edge_stack[pos] = e;
                edge_stack[pos + ne] = e;
            }
            &edge_stack[..2 * ne]
        } else {
            edge_heap.clear();
            edge_heap.reserve(2 * ne);
            for pos in 0..ne {
                let e = view.edge_on_cell(cell_id, pos)?;
                if edge_index_cell.is_none() && e == edge_id {
                    edge_index_cell = Some(pos);
                }
                edge_heap.push(e);
            }
            edge_heap.extend_from_within(0..ne);
            &edge_heap
        };
        let edge_index_cell = edge_index_cell?;

        let mut kahan_sum = 0.0;
        let mut kahan_c = 0.0;
        let dc_this_edge = *dc_edge.get(edge_id)?;
        for local_edge_slot in 0..(ne - 1) {
            let value = riv_wrap[vertex_index + local_edge_slot];
            let kahan_y = value - kahan_c;
            let kahan_t = kahan_sum + kahan_y;
            kahan_c = (kahan_t - kahan_sum) - kahan_y;
            kahan_sum = kahan_t;
            let raw_weight = (kahan_sum - 0.5) * tev2;
            let contributing_edge_id = edge_index[edge_index_cell + local_edge_slot + 1];
            let factor = *dv_edge.get(contributing_edge_id)? / dc_this_edge;
            let mut weight = raw_weight * factor;
            if view.edge_cell_1(contributing_edge_id)? == cell_id {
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
    emit: impl FnMut(usize, usize, f64) -> Option<()>,
) -> Option<(usize, f64)> {
    let view = OneBasedWeightsView {
        edges_on_cell,
        cells_on_vertex,
        cells_on_edge,
        vertices_on_cell,
        n_edges_on_cell,
    };
    compute_edge_weights_core(
        edge_id,
        cell1,
        cell2,
        edge_vertices,
        area_cell,
        angle_edge,
        dc_edge,
        dv_edge,
        kite_areas_on_vertex,
        &view,
        emit,
    )
}

/// Compute a single row of MPAS `nEdgesOnEdge`, `edgesOnEdge`, `weightsOnEdge`,
/// and `error_segment` directly from 1-based file-indexed compact arrays.
#[allow(clippy::too_many_arguments)]
pub fn compute_compact_edge_weights_row(
    edge_id: usize,
    area_cell: &[f64],
    angle_edge: &[f64],
    dc_edge: &[f64],
    dv_edge: &[f64],
    kite_areas_on_vertex: &[[f64; 3]],
    edges_on_cell: &[[i32; 10]],
    kite_cells_on_vertex: &[[i32; 3]],
    cells_on_edge: &[[i32; 2]],
    vertices_on_cell: &[[i32; 10]],
    vertices_on_edge: &[[i32; 2]],
    n_edges_on_cell: &[i32],
) -> Option<(i32, [i32; 20], [f64; 20], f64)> {
    let [c1_i32, c2_i32] = *cells_on_edge.get(edge_id)?;
    let [v0_i32, v1_i32] = *vertices_on_edge.get(edge_id)?;
    if c1_i32 <= 0 || c2_i32 <= 0 || v0_i32 <= 0 || v1_i32 <= 0 {
        return Some((0, [0; 20], [0.0; 20], 0.0));
    }
    let cell1 = c1_i32 as usize;
    let cell2 = c2_i32 as usize;
    let edge_vertices = [v0_i32 as usize, v1_i32 as usize];
    if cell1 >= n_edges_on_cell.len() || cell2 >= n_edges_on_cell.len() {
        return Some((0, [0; 20], [0.0; 20], 0.0));
    }
    let ne1 = usize::try_from(n_edges_on_cell[cell1]).unwrap_or(0);
    let ne2 = usize::try_from(n_edges_on_cell[cell2]).unwrap_or(0);
    if ne1 == 0 || ne2 == 0 {
        return Some((0, [0; 20], [0.0; 20], 0.0));
    }
    if ne1 > 10 || ne2 > 10 || ne1.saturating_sub(1) + ne2.saturating_sub(1) > 20 {
        return None;
    }

    let view = CompactWeightsView {
        edges_on_cell,
        kite_cells_on_vertex,
        cells_on_edge,
        vertices_on_cell,
        n_edges_on_cell,
    };
    let mut edges_row = [0i32; 20];
    let mut weights_row = [0.0f64; 20];
    let (nw, err) = compute_edge_weights_core(
        edge_id,
        cell1,
        cell2,
        edge_vertices,
        area_cell,
        angle_edge,
        dc_edge,
        dv_edge,
        kite_areas_on_vertex,
        &view,
        |slot, contrib_edge, weight| {
            edges_row[slot] = i32::try_from(contrib_edge).ok()?;
            weights_row[slot] = weight;
            Some(())
        },
    )?;
    Some((i32::try_from(nw).ok()?, edges_row, weights_row, err))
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

#[cfg(test)]
mod tests {
    use super::{compute_compact_edge_weights_row, set_weights_on_edge_one_based};

    #[test]
    fn compact_row_with_linear_kahan_matches_reference_bit_exact() {
        let area_cell = [0.0f64, 0.0, 2.0, 2.5];
        let angle_edge = [0.0f64, 0.0, 0.3, -0.7, 1.1, 0.2, -0.4];
        let dc_edge = [0.0f64, 0.0, 1.2, 1.1, 1.3, 1.0, 1.4];
        let dv_edge = [0.0f64, 0.0, 0.7, 0.65, 0.75, 0.6, 0.8];
        let kite_areas = [[0.0; 3], [0.0; 3], [0.4, 0.5, 0.6], [0.45, 0.55, 0.65]];
        let edges_on_cell_vec = vec![vec![], vec![], vec![2, 3, 4], vec![2, 5, 6]];
        let vertices_on_cell_vec = vec![vec![], vec![], vec![2, 3, 2], vec![3, 2, 3]];
        let n_edges_vec = vec![0, 0, 3, 3];
        let kite_cells = [[0; 3], [0; 3], [2, 3, 0], [3, 2, 0]];
        let cells_on_edge_usize = [[0, 0], [0, 0], [2, 3], [2, 0], [2, 0], [3, 0], [3, 0]];
        let vertices_on_edge_usize = [[0, 0], [0, 0], [2, 3], [2, 3], [2, 3], [3, 2], [3, 2]];

        let ref_out = set_weights_on_edge_one_based(
            &area_cell,
            &angle_edge,
            &dc_edge,
            &dv_edge,
            &kite_areas,
            &edges_on_cell_vec,
            &kite_cells,
            &cells_on_edge_usize,
            &vertices_on_cell_vec,
            &vertices_on_edge_usize,
            &n_edges_vec,
        )
        .unwrap();

        let edges_on_cell = [
            [0; 10],
            [0; 10],
            [2, 3, 4, 0, 0, 0, 0, 0, 0, 0],
            [2, 5, 6, 0, 0, 0, 0, 0, 0, 0],
        ];
        let vertices_on_cell = [
            [0; 10],
            [0; 10],
            [2, 3, 2, 0, 0, 0, 0, 0, 0, 0],
            [3, 2, 3, 0, 0, 0, 0, 0, 0, 0],
        ];
        let cells_on_edge_i32 = cells_on_edge_usize.map(|[a, b]| [a as i32, b as i32]);
        let vertices_on_edge_i32 = vertices_on_edge_usize.map(|[a, b]| [a as i32, b as i32]);
        let n_edges_i32 = [0, 0, 3, 3];
        let kite_cells_i32 = kite_cells.map(|[a, b, c]| [a as i32, b as i32, c as i32]);

        let (nw, eoe, woe, err) = compute_compact_edge_weights_row(
            2,
            &area_cell,
            &angle_edge,
            &dc_edge,
            &dv_edge,
            &kite_areas,
            &edges_on_cell,
            &kite_cells_i32,
            &cells_on_edge_i32,
            &vertices_on_cell,
            &vertices_on_edge_i32,
            &n_edges_i32,
        )
        .unwrap();
        assert_eq!(nw as usize, ref_out.n_edges_on_edge[2]);
        for slot in 0..ref_out.n_edges_on_edge[2] {
            assert_eq!(eoe[slot] as usize, ref_out.edges_on_edge[2][slot]);
            assert_eq!(
                woe[slot].to_bits(),
                ref_out.weights_on_edge[2][slot].to_bits()
            );
        }
        assert_eq!(err.to_bits(), ref_out.error_segment[2].to_bits());
    }
}
