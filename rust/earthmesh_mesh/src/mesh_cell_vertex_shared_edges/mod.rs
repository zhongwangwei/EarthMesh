use super::*;

/// Topological fallback vertex-ring orderer (used when the geometric
/// `order_vertices_on_cell_one_based` fails). Walks shared edges to
/// rebuild each cell's vertex cycle, then orients it counterclockwise as seen
/// from outside the sphere (`cross(v_i - c, v_{i+1} - c) . c > 0`, the same
/// convention as the geometric orderer). Without the orientation pass the walk
/// direction was decided by vertex-ID magnitude, so a clockwise ring could
/// silently reach the CCW-assuming area/quality consumers downstream.
pub fn order_vertices_on_cell_by_shared_edges_one_based(
    vertices_on_cell: &[Vec<usize>],
    n_edges_on_cell: &[usize],
    edges_on_vertex: &[[usize; 3]],
    vertex_points: &[CartesianPoint],
    cell_points: &[CartesianPoint],
) -> Option<Vec<Vec<usize>>> {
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
    let mut ordered = vertices_on_cell.to_vec();
    for (cell_id, cell_vertices) in ordered.iter_mut().enumerate().skip(2) {
        let cycle = order_cell_cycle_by_shared_edges(
            cell_id,
            cell_vertices,
            n_edges_on_cell[cell_id],
            edges_on_vertex,
            vertex_points,
            cell_points,
            |v| v,
            debug,
        )?;
        if let Some(cycle) = cycle {
            cell_vertices[0..cycle.len()].copy_from_slice(&cycle);
        }
    }
    Some(ordered)
}

/// Fixed-width (`10`), in-place companion to [`order_vertices_on_cell_by_shared_edges_one_based`].
pub fn order_vertices_on_cell_by_shared_edges_in_place_fixed10_one_based(
    vertices_on_cell: &mut [[u32; 10]],
    n_edges_on_cell: &[usize],
    edges_on_vertex: &[[usize; 3]],
    vertex_points: &[CartesianPoint],
    cell_points: &[CartesianPoint],
) -> Option<()> {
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
    for (cell_id, cell_vertices) in vertices_on_cell.iter_mut().enumerate().skip(2) {
        let cycle = order_cell_cycle_by_shared_edges(
            cell_id,
            cell_vertices,
            n_edges_on_cell[cell_id],
            edges_on_vertex,
            vertex_points,
            cell_points,
            |v| v as usize,
            debug,
        )?;
        if let Some(cycle) = cycle {
            for (slot, vertex_id) in cycle.into_iter().enumerate() {
                cell_vertices[slot] = u32::try_from(vertex_id).ok()?;
            }
        }
    }
    Some(())
}

#[allow(clippy::too_many_arguments)]
fn order_cell_cycle_by_shared_edges<T: Copy>(
    cell_id: usize,
    cell_vertices: &[T],
    ne: usize,
    edges_on_vertex: &[[usize; 3]],
    vertex_points: &[CartesianPoint],
    cell_points: &[CartesianPoint],
    to_usize: impl Fn(T) -> usize,
    debug: bool,
) -> Option<Option<Vec<usize>>> {
    if ne <= 2 {
        return Some(None);
    }
    if cell_vertices.len() < ne {
        if debug {
            eprintln!(
                "EARTHMESH_MPAS_DEBUG: cell {cell_id} vertices len {} < n_edges {ne}",
                cell_vertices.len()
            );
        }
        return None;
    }
    let active = cell_vertices[0..ne]
        .iter()
        .copied()
        .map(&to_usize)
        .filter(|vertex| *vertex > 0)
        .collect::<Vec<_>>();
    if active.len() != ne {
        if debug {
            eprintln!(
                "EARTHMESH_MPAS_DEBUG: cell {cell_id} has inactive vertices active={active:?} ne={ne}",
            );
        }
        return None;
    }

    let start = *active.iter().min()?;
    let mut start_neighbors = active
        .iter()
        .copied()
        .filter(|candidate| {
            *candidate != start
                && vertices_share_edge(start, *candidate, edges_on_vertex).unwrap_or(false)
        })
        .collect::<Vec<_>>();
    if start_neighbors.len() != 2 {
        if debug {
            eprintln!(
                "EARTHMESH_MPAS_DEBUG: cell {cell_id} start {start} neighbor count {} active={active:?}",
                start_neighbors.len(),
            );
        }
        return None;
    }
    start_neighbors.sort_unstable();

    let mut cycle = vec![start, start_neighbors[0]];
    while cycle.len() < ne {
        let prev = cycle[cycle.len() - 2];
        let current = cycle[cycle.len() - 1];
        let mut next_candidates = active
            .iter()
            .copied()
            .filter(|candidate| {
                *candidate != prev
                    && !cycle.contains(candidate)
                    && vertices_share_edge(current, *candidate, edges_on_vertex).unwrap_or(false)
            })
            .collect::<Vec<_>>();
        if next_candidates.len() != 1 {
            if debug {
                eprintln!(
                    "EARTHMESH_MPAS_DEBUG: cell {cell_id} current {current} next candidate count {} active={active:?} cycle={cycle:?}",
                    next_candidates.len(),
                );
            }
            return None;
        }
        cycle.push(next_candidates.remove(0));
    }
    if !vertices_share_edge(*cycle.last()?, start, edges_on_vertex)? {
        if debug {
            eprintln!(
                "EARTHMESH_MPAS_DEBUG: cell {cell_id} cycle does not close start={start} cycle={cycle:?}",
            );
        }
        return None;
    }

    let Some(&cell_center) = cell_points.get(cell_id) else {
        if debug {
            eprintln!("EARTHMESH_MPAS_DEBUG: cell {cell_id} missing cell point for orientation");
        }
        return None;
    };
    let center_mag = magnitude(cell_center);
    if !center_mag.is_finite() || center_mag <= 0.0 {
        if debug {
            eprintln!("EARTHMESH_MPAS_DEBUG: cell {cell_id} has zero-magnitude center");
        }
        return None;
    }
    let normal = CartesianPoint::new(
        cell_center.x / center_mag,
        cell_center.y / center_mag,
        cell_center.z / center_mag,
    );
    let mut orientation = 0.0;
    for k in 0..cycle.len() {
        let Some(&pa) = vertex_points.get(cycle[k]) else {
            if debug {
                eprintln!(
                    "EARTHMESH_MPAS_DEBUG: cell {cell_id} vertex {} missing point for orientation",
                    cycle[k]
                );
            }
            return None;
        };
        let Some(&pb) = vertex_points.get(cycle[(k + 1) % cycle.len()]) else {
            if debug {
                eprintln!(
                    "EARTHMESH_MPAS_DEBUG: cell {cell_id} vertex {} missing point for orientation",
                    cycle[(k + 1) % cycle.len()]
                );
            }
            return None;
        };
        let va = vector_between(cell_center, pa);
        let vb = vector_between(cell_center, pb);
        orientation += dot(cross(va, vb), normal);
    }
    if !orientation.is_finite() || orientation == 0.0 {
        return None;
    }
    if orientation < 0.0 {
        // Reverse the walk direction while keeping the deterministic
        // min-id start vertex in slot 0.
        cycle[1..].reverse();
    }
    Some(Some(cycle))
}

fn vertices_share_edge(
    vertex1: usize,
    vertex2: usize,
    edges_on_vertex: &[[usize; 3]],
) -> Option<bool> {
    let edges_vertex1 = edges_on_vertex.get(vertex1)?;
    let edges_vertex2 = edges_on_vertex.get(vertex2)?;
    Some(
        edges_vertex1
            .iter()
            .any(|edge| *edge > 0 && edges_vertex2.contains(edge)),
    )
}
