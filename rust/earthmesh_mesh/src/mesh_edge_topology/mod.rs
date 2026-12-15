use crate::cells_on_edge_from_neighbor_cells;
use rayon::prelude::*;
use std::sync::atomic::{AtomicU32, Ordering};

/// Port of the shared-cell lookup in `MOD_grid_preprocess:GetArea`.
///
/// Canonical checks all four combinations from `cellsOnEdge(:, edge1)` and
/// `cellsOnEdge(:, edge2)` and keeps the maximum matching positive cell id.
/// Zero is the no-cell sentinel and is returned as `None`.
pub fn shared_cell_for_edge_pair(
    edge1_cells: [usize; 2],
    edge2_cells: [usize; 2],
) -> Option<usize> {
    let mut shared_cell = 0usize;
    for cell1 in edge1_cells {
        for cell2 in edge2_cells {
            if cell1 == cell2 {
                shared_cell = shared_cell.max(cell1);
            }
        }
    }

    (shared_cell > 0).then_some(shared_cell)
}

/// Port of the `cellsOnVertex(:, i)` scan in `MOD_grid_preprocess:GetArea`.
///
/// Returns a zero-based Rust index for the matching Canonical `icv` slot.
pub fn vertex_cell_position(cells_on_vertex: [usize; 3], cell: usize) -> Option<usize> {
    cells_on_vertex
        .iter()
        .position(|candidate| *candidate == cell)
}

/// Output from the core connectivity part of `MOD_grid_preprocess:GetEdge`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GetEdgeConnectivity {
    pub cells_on_edge: Vec<[usize; 2]>,
    pub vertices_on_edge: Vec<[usize; 2]>,
    pub edges_on_vertex: Vec<[usize; 3]>,
}

const PARALLEL_EDGE_CONNECTIVITY_THRESHOLD: usize = 4096;
const PARALLEL_EDGE_CONNECTIVITY_CHUNK: usize = 4096;

/// Port of the core connectivity loop in `MOD_grid_preprocess:GetEdge`.
///
/// The optional midpoint calculation is intentionally separate; this function
/// ports edge-id creation/reuse, `verticesOnEdge`, `cellsOnEdge`, and
/// `edgesOnVertex` for Canonical-indexed arrays.
pub fn get_edge_connectivity_one_based(
    triangle_neighbors: &[[usize; 3]],
    cells_on_vertex: &[[usize; 3]],
) -> Option<GetEdgeConnectivity> {
    if cells_on_vertex.len() != triangle_neighbors.len() || triangle_neighbors.len() < 2 {
        return None;
    }

    if triangle_neighbors.len() < PARALLEL_EDGE_CONNECTIVITY_THRESHOLD {
        return get_edge_connectivity_one_based_sequential(triangle_neighbors, cells_on_vertex);
    }

    get_edge_connectivity_one_based_parallel(triangle_neighbors, cells_on_vertex)
}

fn get_edge_connectivity_one_based_sequential(
    triangle_neighbors: &[[usize; 3]],
    cells_on_vertex: &[[usize; 3]],
) -> Option<GetEdgeConnectivity> {
    let mut edges_on_vertex = vec![[0usize; 3]; triangle_neighbors.len()];
    let mut cells_on_edge = vec![[0usize; 2]; 2];
    let mut vertices_on_edge = vec![[0usize; 2]; 2];
    let mut triangle_used = vec![false; triangle_neighbors.len()];
    let mut edge_id = 1usize;

    for triangle_id in 2..triangle_neighbors.len() {
        for neighbor_slot in 0..3 {
            let neighbor_id = triangle_neighbors[triangle_id][neighbor_slot];
            if neighbor_id == 0 {
                continue;
            }
            if neighbor_id >= triangle_neighbors.len() {
                return None;
            }

            if triangle_used[neighbor_id] {
                let reuse_slot = triangle_neighbors[neighbor_id]
                    .iter()
                    .position(|candidate| *candidate == triangle_id)?;
                edges_on_vertex[triangle_id][neighbor_slot] =
                    edges_on_vertex[neighbor_id][reuse_slot];
                continue;
            }

            edge_id += 1;
            if cells_on_edge.len() <= edge_id {
                cells_on_edge.resize(edge_id + 1, [0usize; 2]);
                vertices_on_edge.resize(edge_id + 1, [0usize; 2]);
            }

            edges_on_vertex[triangle_id][neighbor_slot] = edge_id;
            vertices_on_edge[edge_id] = [triangle_id, neighbor_id];
            cells_on_edge[edge_id] = cells_on_edge_from_neighbor_cells(
                cells_on_vertex[triangle_id],
                cells_on_vertex[neighbor_id],
            )?;
        }
        triangle_used[triangle_id] = true;
    }

    Some(GetEdgeConnectivity {
        cells_on_edge,
        vertices_on_edge,
        edges_on_vertex,
    })
}

fn get_edge_connectivity_one_based_parallel(
    triangle_neighbors: &[[usize; 3]],
    cells_on_vertex: &[[usize; 3]],
) -> Option<GetEdgeConnectivity> {
    let n = triangle_neighbors.len();
    let mut new_counts = vec![0u8; n];
    triangle_neighbors[2..]
        .par_iter()
        .zip(&mut new_counts[2..])
        .enumerate()
        .try_for_each(|(idx, (neighbors, count_out))| -> Option<()> {
            let t = idx + 2;
            let mut cnt = 0u8;
            for &nb in neighbors {
                if nb == 0 {
                    continue;
                }
                if nb >= n {
                    return None;
                }
                // `triangle_used[nb]` is true iff `nb` was already visited by
                // the `2..n` scan, i.e., `nb >= 2 && nb < t`.
                if !(nb >= 2 && nb < t) {
                    cnt += 1;
                }
            }
            *count_out = cnt;
            Some(())
        })?;

    let mut edge_offsets = Vec::with_capacity(n + 1);
    edge_offsets.push(2usize);
    edge_offsets.push(2usize);
    edge_offsets.push(2usize);
    let mut total_edges = 2usize;
    for &cnt in &new_counts[2..] {
        total_edges += cnt as usize;
        edge_offsets.push(total_edges);
    }
    drop(new_counts);

    if total_edges > u32::MAX as usize {
        return get_edge_connectivity_one_based_sequential(triangle_neighbors, cells_on_vertex);
    }

    let mut cells_on_edge = vec![[0usize; 2]; total_edges];
    let mut vertices_on_edge = vec![[0usize; 2]; total_edges];
    let new_eids: Vec<AtomicU32> = (0..(n * 3))
        .into_par_iter()
        .map(|_| AtomicU32::new(0))
        .collect();

    {
        struct EdgeChunk<'a> {
            t_start: usize,
            base_edge: usize,
            cells: &'a mut [[usize; 2]],
            verts: &'a mut [[usize; 2]],
        }
        let mut chunks = Vec::with_capacity((n - 2).div_ceil(PARALLEL_EDGE_CONNECTIVITY_CHUNK));
        let mut cells_rest = &mut cells_on_edge[2..];
        let mut verts_rest = &mut vertices_on_edge[2..];
        let mut prev_edge = 2usize;
        for t_start in (2..n).step_by(PARALLEL_EDGE_CONNECTIVITY_CHUNK) {
            let t_end = (t_start + PARALLEL_EDGE_CONNECTIVITY_CHUNK).min(n);
            let len = edge_offsets[t_end] - prev_edge;
            let (c_head, c_tail) = cells_rest.split_at_mut(len);
            let (v_head, v_tail) = verts_rest.split_at_mut(len);
            chunks.push(EdgeChunk {
                t_start,
                base_edge: prev_edge,
                cells: c_head,
                verts: v_head,
            });
            cells_rest = c_tail;
            verts_rest = v_tail;
            prev_edge = edge_offsets[t_end];
        }

        chunks.into_par_iter().try_for_each(|chunk| -> Option<()> {
            let t_end = (chunk.t_start + PARALLEL_EDGE_CONNECTIVITY_CHUNK).min(n);
            for t in chunk.t_start..t_end {
                let mut eid = edge_offsets[t];
                let neighbors = triangle_neighbors[t];
                for (slot, &nb) in neighbors.iter().enumerate() {
                    if nb == 0 || (nb >= 2 && nb < t) {
                        continue;
                    }
                    let local = eid - chunk.base_edge;
                    chunk.verts[local] = [t, nb];
                    chunk.cells[local] =
                        cells_on_edge_from_neighbor_cells(cells_on_vertex[t], cells_on_vertex[nb])?;
                    new_eids[t * 3 + slot].store(eid as u32, Ordering::Relaxed);
                    eid += 1;
                }
            }
            Some(())
        })?;
    }
    drop(edge_offsets);

    let edges_on_vertex: Vec<[usize; 3]> = (0..n)
        .into_par_iter()
        .map(|t| -> Option<[usize; 3]> {
            if t < 2 {
                return Some([0usize; 3]);
            }
            let neighbors = triangle_neighbors[t];
            let mut out = [0usize; 3];
            for (slot, &nb) in neighbors.iter().enumerate() {
                if nb == 0 {
                    continue;
                }
                if nb >= 2 && nb < t {
                    let reuse_slot = triangle_neighbors[nb]
                        .iter()
                        .position(|candidate| *candidate == t)?;
                    out[slot] = new_eids[nb * 3 + reuse_slot].load(Ordering::Relaxed) as usize;
                } else {
                    out[slot] = new_eids[t * 3 + slot].load(Ordering::Relaxed) as usize;
                }
            }
            Some(out)
        })
        .collect::<Option<Vec<_>>>()?;

    Some(GetEdgeConnectivity {
        cells_on_edge,
        vertices_on_edge,
        edges_on_vertex,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn parallel_edge_connectivity_matches_sequential_above_threshold() {
        // Build a synthetic mesh chain of 4100 triangles (>= 4096) with
        // boundary slots (0), sentinel slot (1), and internal shared edges.
        let n = PARALLEL_EDGE_CONNECTIVITY_THRESHOLD + 128;
        let mut neighbors = vec![[0usize; 3]; n];
        let mut cells = vec![[0usize; 3]; n];
        // Leave triangle 1 unused (sentinel), matching Canonical layout,
        // and let triangle 2 reference sentinel 1 in slot 2 to test `nb == 1`.
        for t in 2..n {
            cells[t] = [t * 2, t * 2 + 1, t * 2 + 2];
        }
        neighbors[2][2] = 1;
        cells[1] = [cells[2][0], cells[2][1], 999_999];
        for t in 2..n {
            if t > 2 {
                neighbors[t][0] = t - 1;
                cells[t][0] = cells[t - 1][1];
                cells[t][1] = cells[t - 1][2];
            }
            if t + 1 < n {
                neighbors[t][1] = t + 1;
            }
        }

        let seq = get_edge_connectivity_one_based_sequential(&neighbors, &cells).unwrap();
        let par = get_edge_connectivity_one_based(&neighbors, &cells).unwrap();
        assert_eq!(par, seq);

        // Missing reciprocal neighbor triggers None just like sequential.
        let mut broken = neighbors;
        broken[9][1] = 0;
        assert!(get_edge_connectivity_one_based(&broken, &cells).is_none());
    }
}
