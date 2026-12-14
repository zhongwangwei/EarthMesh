use super::*;

/// Result of `MOD_mask_postproc.F90:bdy_connection_closed_curve`.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BoundaryClosedCurves {
    pub num_closed_curve: usize,
    pub num_bdy_long: [usize; 3],
    pub close_curves: Vec<Vec<usize>>,
    pub n_close_curve: Vec<usize>,
}

pub fn push_boundary_neighbor(
    boundary_vertex_neighbors: &mut [Vec<usize>],
    vertex_id: usize,
    neighbor_id: usize,
) -> io::Result<()> {
    if boundary_vertex_neighbors[vertex_id].len() >= 4 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("boundary vertex {vertex_id} has more than four boundary connections"),
        ));
    }
    boundary_vertex_neighbors[vertex_id].push(neighbor_id);
    Ok(())
}

/// Controls whether shared interior chords between boundary vertices are
/// ignored (`ExteriorOnly`, used for `boundary_connection_one_based`) or kept
/// when both incident active cells touch an interior vertex
/// (`ExteriorAndInteriorWaterwayChords`, used for narrow-waterway widening).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum BoundaryEdgeMode {
    ExteriorOnly,
    ExteriorAndInteriorWaterwayChords,
}

fn collect_with_boundary_flags(
    center_neighbors_new: &[Vec<usize>],
    center_neighbor_counts_new: &[usize],
    edge_uses: &std::collections::HashMap<(usize, usize), (usize, bool)>,
    is_boundary_vertex: &[bool],
    ustr_bounds: usize,
    mode: BoundaryEdgeMode,
) -> io::Result<Vec<Vec<usize>>> {
    let mut edge_has_all_boundary_cell = std::collections::HashMap::<(usize, usize), bool>::new();
    if mode == BoundaryEdgeMode::ExteriorAndInteriorWaterwayChords {
        for center_id in 2..center_neighbors_new.len() {
            let count = center_neighbor_counts_new[center_id];
            if count < 3 {
                continue;
            }
            let has_interior_vertex = center_neighbors_new[center_id][..count]
                .iter()
                .any(|&vertex_id| !is_boundary_vertex[vertex_id]);
            if !has_interior_vertex {
                for slot in 0..count {
                    let left_vertex_id = center_neighbors_new[center_id][slot];
                    let right_vertex_id = center_neighbors_new[center_id][(slot + 1) % count];
                    let key = (
                        left_vertex_id.min(right_vertex_id),
                        left_vertex_id.max(right_vertex_id),
                    );
                    edge_has_all_boundary_cell.insert(key, true);
                }
            }
        }
    }

    let mut boundary_vertex_neighbors = vec![Vec::<usize>::new(); ustr_bounds + 1];
    for center_id in 2..center_neighbors_new.len() {
        let count = center_neighbor_counts_new[center_id];
        if count < 2 {
            continue;
        }
        let edge_count = if count == 2 { 1 } else { count };
        for slot in 0..edge_count {
            let left_vertex_id = center_neighbors_new[center_id][slot];
            if !is_boundary_vertex[left_vertex_id] {
                continue;
            }
            let right_vertex_id = center_neighbors_new[center_id][(slot + 1) % count];
            if !is_boundary_vertex[right_vertex_id] {
                continue;
            }
            let key = (
                left_vertex_id.min(right_vertex_id),
                left_vertex_id.max(right_vertex_id),
            );
            let uses = edge_uses.get(&key).map_or(0, |&(u, _)| u);
            let skip = match mode {
                BoundaryEdgeMode::ExteriorOnly => uses >= 2,
                BoundaryEdgeMode::ExteriorAndInteriorWaterwayChords => {
                    if count == 2 {
                        false
                    } else {
                        let all_boundary = edge_has_all_boundary_cell
                            .get(&key)
                            .copied()
                            .unwrap_or(false);
                        !(uses == 1 || (uses == 2 && !all_boundary))
                    }
                }
            };
            if skip {
                continue;
            }
            push_boundary_neighbor(
                &mut boundary_vertex_neighbors,
                left_vertex_id,
                right_vertex_id,
            )?;
            push_boundary_neighbor(
                &mut boundary_vertex_neighbors,
                right_vertex_id,
                left_vertex_id,
            )?;
        }
    }

    Ok(boundary_vertex_neighbors)
}

/// Build the exterior boundary-vertex adjacency graph from active centers.
///
/// An edge shared by two active polygons (`count >= 3`) has `uses >= 2` and is
/// an interior ocean edge rather than a coastline edge, even if both of its
/// endpoints sit on the boundary.  Under
/// `BoundaryEdgeMode::ExteriorAndInteriorWaterwayChords`, a real 1-edge TRI
/// strait edge (`uses == 2`) whose two incident active triangles each contain
/// an interior ocean vertex is also emitted twice so
/// `widen_narrow_waterway_one_based` sees the compatibility 4-connection
/// signature, whereas two adjacent all-boundary triangles remain suppressed.
pub(crate) fn collect_boundary_vertex_neighbors_one_based(
    center_neighbors_new: &[Vec<usize>],
    center_neighbor_counts_new: &[usize],
    vertex_neighbor_counts: &[usize],
    vertex_neighbor_counts_new: &[usize],
    ustr_bounds: usize,
    mode: BoundaryEdgeMode,
) -> io::Result<Vec<Vec<usize>>> {
    let mut edge_uses = std::collections::HashMap::<(usize, usize), (usize, bool)>::new();
    for center_id in 2..center_neighbors_new.len() {
        let count = center_neighbor_counts_new[center_id];
        if count > center_neighbors_new[center_id].len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("center {center_id} neighbor count exceeds available row width"),
            ));
        }
        if count < 2 {
            continue;
        }
        for &vertex_id in center_neighbors_new[center_id].iter().take(count) {
            if vertex_id > ustr_bounds {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "center {center_id} canonicals vertex {vertex_id}, outside 0..={ustr_bounds}"
                    ),
                ));
            }
        }
        let is_polygon = count >= 3;
        let edge_count = if count == 2 { 1 } else { count };
        for slot in 0..edge_count {
            let left_vertex_id = center_neighbors_new[center_id][slot];
            let right_vertex_id = center_neighbors_new[center_id][(slot + 1) % count];
            let key = (
                left_vertex_id.min(right_vertex_id),
                left_vertex_id.max(right_vertex_id),
            );
            let entry = edge_uses.entry(key).or_insert((0, false));
            entry.0 += 1;
            entry.1 |= is_polygon;
        }
    }

    let mut is_boundary_vertex = vec![false; ustr_bounds + 1];
    for vertex_id in 2..=ustr_bounds {
        is_boundary_vertex[vertex_id] =
            vertex_neighbor_counts_new[vertex_id] != vertex_neighbor_counts[vertex_id];
    }

    let first_pass = collect_with_boundary_flags(
        center_neighbors_new,
        center_neighbor_counts_new,
        &edge_uses,
        &is_boundary_vertex,
        ustr_bounds,
        mode,
    )?;

    // Preserve exact legacy behavior on closed/synthetic fixtures, and only fall
    // back to exterior (`uses == 1`) polygon endpoints when an open regional
    // source rim leaves an unclosed odd-degree boundary vertex.
    if mode == BoundaryEdgeMode::ExteriorOnly
        && first_pass[2..].iter().any(|nbrs| nbrs.len() % 2 == 1)
    {
        for (&(u, v), &(uses, is_polygon)) in &edge_uses {
            if uses == 1 && is_polygon {
                is_boundary_vertex[u] = true;
                is_boundary_vertex[v] = true;
            }
        }
        return collect_with_boundary_flags(
            center_neighbors_new,
            center_neighbor_counts_new,
            &edge_uses,
            &is_boundary_vertex,
            ustr_bounds,
            mode,
        );
    }

    Ok(first_pass)
}

/// Port of `MOD_mask_postproc.F90:bdy_connection_closed_curve`.
///
/// `boundary_order[0]` and output curve slot `0` are placeholders matching the
/// Canonical convention that useful records start at index `1`/`2` depending on
/// the source array.  `num_bdy_long[0..2]` preserves the compatibility final `+1` on
/// longest/second-longest lengths because downstream allocation expects the
/// extra placeholder space.  Slot `1` (second-longest) deliberately deviates
/// from the compatibility Canonical, whose tracking logic was wrong (no demotion of the
/// old longest, curve 1 excluded); the Canonical canonical has been fixed the
/// same way.
pub fn boundary_closed_curves_one_based(
    boundary_order: &[usize],
    boundary_neighbors: &[Vec<usize>],
) -> io::Result<BoundaryClosedCurves> {
    if boundary_order.len() < 2 {
        return Ok(BoundaryClosedCurves {
            num_closed_curve: 0,
            num_bdy_long: [1, 1, 0],
            close_curves: vec![Vec::new()],
            n_close_curve: vec![0],
        });
    }

    let mut boundary_available = vec![true; boundary_order.len()];
    let mut boundary_position = vec![usize::MAX; boundary_neighbors.len()];
    for (position, &vertex) in boundary_order.iter().enumerate().skip(1) {
        if let Some(slot) = boundary_position.get_mut(vertex) {
            if *slot == usize::MAX {
                *slot = position;
            }
        }
    }
    let mut num_bdy_long = [0usize; 3];
    let mut close_curves = vec![Vec::new()];
    let mut n_close_curve = vec![0usize];

    while boundary_available
        .iter()
        .skip(1)
        .any(|&available| available)
    {
        let start_pos = boundary_available
            .iter()
            .enumerate()
            .skip(1)
            .find_map(|(pos, &available)| available.then_some(pos))
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing boundary start"))?;

        let start_vertex = boundary_order[start_pos];
        require_boundary_neighbor_row(start_vertex, boundary_neighbors)?;
        let mut boundary_queue = vec![start_vertex];
        boundary_available[start_pos] = false;

        let boundary_end = boundary_neighbors[start_vertex][1];
        let mut selected_neighbor = boundary_neighbors[start_vertex][0];
        while selected_neighbor != boundary_end {
            require_boundary_neighbor_row(selected_neighbor, boundary_neighbors)?;
            if boundary_queue.len() >= boundary_order.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("boundary curve loop starting at {start_vertex} failed to close"),
                ));
            }
            let previous_vertex = *boundary_queue.last().ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "empty boundary queue")
            })?;
            boundary_queue.push(selected_neighbor);
            let selected_pos = boundary_position
                .get(selected_neighbor)
                .copied()
                .filter(|&position| position != usize::MAX)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!("boundary vertex {selected_neighbor} not found in boundary_order"),
                    )
                })?;
            if !boundary_available[selected_pos] {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("boundary curve revisited vertex {selected_neighbor}"),
                ));
            }
            boundary_available[selected_pos] = false;

            selected_neighbor = if boundary_neighbors[selected_neighbor][0] == previous_vertex {
                boundary_neighbors[selected_neighbor][1]
            } else {
                boundary_neighbors[selected_neighbor][0]
            };
        }

        boundary_queue.push(boundary_end);
        let end_pos = boundary_position
            .get(boundary_end)
            .copied()
            .filter(|&position| position != usize::MAX)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("boundary end vertex {boundary_end} not found in boundary_order"),
                )
            })?;
        boundary_available[end_pos] = false;
        if boundary_queue.len() < 3 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "boundary closed curve has fewer than three points",
            ));
        }

        let curve_id = close_curves.len();
        let num_points = boundary_queue.len();
        close_curves.push(boundary_queue);
        n_close_curve.push(num_points);

        // Two-slot max tracking. The compatibility Canonical had three flaws here, fixed
        // identically on the Canonical side: it never demoted the previous
        // longest into slot 1, it permanently excluded curve 1 from the
        // second-longest slot, and it excluded curves tying the longest
        // length. Slot 1 has no production consumer, so this cannot change any
        // mesh output.
        if num_points > num_bdy_long[0] {
            num_bdy_long[1] = num_bdy_long[0];
            num_bdy_long[0] = num_points;
            num_bdy_long[2] = curve_id;
        } else if num_points > num_bdy_long[1] {
            num_bdy_long[1] = num_points;
        }
    }

    num_bdy_long[0] += 1;
    num_bdy_long[1] += 1;

    Ok(BoundaryClosedCurves {
        num_closed_curve: close_curves.len() - 1,
        num_bdy_long,
        close_curves,
        n_close_curve,
    })
}

fn require_boundary_neighbor_row(
    vertex_id: usize,
    boundary_neighbors: &[Vec<usize>],
) -> io::Result<()> {
    if vertex_id >= boundary_neighbors.len() || boundary_neighbors[vertex_id].len() < 2 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("boundary vertex {vertex_id} must have two neighbor entries"),
        ));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::boundary_closed_curves_one_based;

    #[test]
    fn boundary_closed_curves_rejects_revisited_cycle_without_looping() {
        // 2 -> [3, 4], 3 -> [2, 5], 5 -> [3, 6], 6 -> [5, 3] never reaches 4.
        let boundary_order = vec![1, 2, 3, 4, 5, 6];
        let mut boundary_neighbors = vec![vec![1, 1]; 7];
        boundary_neighbors[2] = vec![3, 4];
        boundary_neighbors[3] = vec![2, 5];
        boundary_neighbors[4] = vec![1, 1];
        boundary_neighbors[5] = vec![3, 6];
        boundary_neighbors[6] = vec![5, 3];
        let err = boundary_closed_curves_one_based(&boundary_order, &boundary_neighbors)
            .expect_err("malformed boundary graph must error rather than spin forever");
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
    }
}
