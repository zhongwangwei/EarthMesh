use rayon::prelude::*;

/// Output of `MOD_grid_preprocess:Get_ConnectOnCell`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CellConnectivityOnCell {
    pub edges_on_cell: Vec<Vec<usize>>,
    pub cells_on_cell: Vec<Vec<usize>>,
}

/// Port of `MOD_grid_preprocess:Get_ConnectOnCell`.
///
/// The input `vertices_on_cell` must already be ordered around each cell. For
/// each consecutive vertex pair, this finds the shared edge from the two
/// `edgesOnVertex` triplets, then maps that edge to the neighboring cell via
/// `cellsOnEdge`.
pub fn connect_on_cell_one_based(
    n_edges_on_cell: &[usize],
    cells_on_edge: &[[usize; 2]],
    edges_on_vertex: &[[usize; 3]],
    vertices_on_cell: &[Vec<usize>],
) -> Option<CellConnectivityOnCell> {
    let debug = std::env::var_os("EARTHMESH_MPAS_DEBUG").is_some();
    if n_edges_on_cell.len() < vertices_on_cell.len() {
        if debug {
            eprintln!(
                "EARTHMESH_MPAS_DEBUG: n_edges_on_cell len {} < vertices_on_cell len {}",
                n_edges_on_cell.len(),
                vertices_on_cell.len()
            );
        }
        return None;
    }

    let mut edges_on_cell = vec![Vec::new(); vertices_on_cell.len()];
    let mut cells_on_cell = vec![Vec::new(); vertices_on_cell.len()];

    if vertices_on_cell.len() > 2 {
        edges_on_cell[2..]
            .par_iter_mut()
            .zip(&mut cells_on_cell[2..])
            .enumerate()
            .try_for_each(|(idx, (edges_slot, cells_slot))| -> Option<()> {
                let cell_id = idx + 2;
                let ne = n_edges_on_cell[cell_id];
                if ne == 0 {
                    return Some(());
                }
                let verts = &vertices_on_cell[cell_id];
                let mut cell_edges = Vec::with_capacity(ne);
                let mut neighbor_cells = Vec::with_capacity(ne);
                connect_cell_ring(
                    cell_id,
                    ne,
                    verts,
                    cells_on_edge,
                    edges_on_vertex,
                    |v| v,
                    debug,
                    |_, edge_id, neighbor| {
                        cell_edges.push(edge_id);
                        neighbor_cells.push(neighbor);
                        Some(())
                    },
                )?;
                *edges_slot = cell_edges;
                *cells_slot = neighbor_cells;
                Some(())
            })?;
    }

    Some(CellConnectivityOnCell {
        edges_on_cell,
        cells_on_cell,
    })
}

/// Compact file-indexed companion to [`connect_on_cell_one_based`] returning
/// trimmed `([edgesOnCell], [cellsOnCell])` directly as `[[i32; 10]]` (`0` = boundary).
pub fn connect_on_cell_compact_i32_one_based(
    n_edges_on_cell: &[usize],
    cells_on_edge: &[[usize; 2]],
    edges_on_vertex: &[[usize; 3]],
    vertices_on_cell: &[[u32; 10]],
    trim_cell_rows: usize,
) -> Option<(Vec<[i32; 10]>, Vec<[i32; 10]>)> {
    let debug = std::env::var_os("EARTHMESH_MPAS_DEBUG").is_some();
    if n_edges_on_cell.len() < vertices_on_cell.len() || trim_cell_rows > vertices_on_cell.len() {
        return None;
    }

    let out_len = vertices_on_cell.len() - trim_cell_rows;
    let mut edges_on_cell = vec![[0i32; 10]; out_len];
    let mut cells_on_cell = vec![[0i32; 10]; out_len];

    edges_on_cell
        .par_iter_mut()
        .zip(&mut cells_on_cell)
        .enumerate()
        .try_for_each(|(out_idx, (edges_slot, cells_slot))| -> Option<()> {
            let cell_id = out_idx + trim_cell_rows;
            if cell_id < 2 {
                return Some(());
            }
            let ne = n_edges_on_cell[cell_id];
            if ne == 0 {
                return Some(());
            }
            if ne > 10 {
                return None;
            }
            connect_cell_ring(
                cell_id,
                ne,
                &vertices_on_cell[cell_id],
                cells_on_edge,
                edges_on_vertex,
                |v| v as usize,
                debug,
                |slot, edge_id, neighbor| {
                    edges_slot[slot] = if edge_id == 0 {
                        0
                    } else {
                        i32::try_from(edge_id - 1).ok()?
                    };
                    cells_slot[slot] = if neighbor == 0 {
                        0
                    } else {
                        i32::try_from(neighbor - 1).ok()?
                    };
                    Some(())
                },
            )
        })?;

    Some((edges_on_cell, cells_on_cell))
}

#[allow(clippy::too_many_arguments)]
fn connect_cell_ring<T: Copy>(
    cell_id: usize,
    ne: usize,
    vertices: &[T],
    cells_on_edge: &[[usize; 2]],
    edges_on_vertex: &[[usize; 3]],
    to_usize: impl Fn(T) -> usize,
    debug: bool,
    mut push: impl FnMut(usize, usize, usize) -> Option<()>,
) -> Option<()> {
    if vertices.len() < ne {
        return None;
    }
    for vertex_slot in 0..ne {
        let vertex1 = to_usize(vertices[vertex_slot]);
        let vertex2 = to_usize(vertices[(vertex_slot + 1) % ne]);
        let edges_vertex1 = *edges_on_vertex.get(vertex1)?;
        let edges_vertex2 = *edges_on_vertex.get(vertex2)?;
        let edge_id = match edges_vertex1
            .iter()
            .copied()
            .find(|edge| *edge > 0 && edges_vertex2.contains(edge))
        {
            Some(edge_id) => edge_id,
            None => {
                if debug {
                    eprintln!(
                        "EARTHMESH_MPAS_DEBUG: no shared edge cell={cell_id} slot={vertex_slot} vertex1={vertex1} vertex2={vertex2} edges1={edges_vertex1:?} edges2={edges_vertex2:?}",
                    );
                }
                return None;
            }
        };
        let cells = *cells_on_edge.get(edge_id)?;
        let neighbor = if cells[0] == cell_id {
            cells[1]
        } else if cells[1] == cell_id {
            cells[0]
        } else {
            if debug {
                eprintln!(
                    "EARTHMESH_MPAS_DEBUG: edge cell mismatch cell={cell_id} slot={vertex_slot} edge={edge_id} cells_on_edge={cells:?}",
                );
            }
            return None;
        };
        push(vertex_slot, edge_id, neighbor)?;
    }
    Some(())
}
