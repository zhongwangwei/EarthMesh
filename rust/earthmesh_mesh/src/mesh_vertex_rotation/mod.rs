use rayon::prelude::*;

/// Port of one-vertex rotation logic from `MOD_grid_preprocess:normalizeRotation`.
///
/// The minimum positive cell id is rotated into slot 0, and the edge slots are
/// rotated in lockstep. If no positive cell id exists, arrays are unchanged.
pub fn normalize_vertex_rotation(
    cells_on_vertex: [usize; 3],
    edges_on_vertex: [usize; 3],
) -> ([usize; 3], [usize; 3]) {
    let mut min_cell = cells_on_vertex[0];
    let mut min_pos = 0usize;

    for pos in 1..3 {
        let cell = cells_on_vertex[pos];
        if cell > 0 && (min_cell == 0 || cell < min_cell) {
            min_cell = cell;
            min_pos = pos;
        }
    }

    if min_pos == 1 && min_cell > 0 {
        (
            [cells_on_vertex[1], cells_on_vertex[2], cells_on_vertex[0]],
            [edges_on_vertex[1], edges_on_vertex[2], edges_on_vertex[0]],
        )
    } else if min_pos == 2 && min_cell > 0 {
        (
            [cells_on_vertex[2], cells_on_vertex[0], cells_on_vertex[1]],
            [edges_on_vertex[2], edges_on_vertex[0], edges_on_vertex[1]],
        )
    } else {
        (cells_on_vertex, edges_on_vertex)
    }
}

/// Port of `MOD_grid_preprocess:standardizeVerticesOnCellRotation`.
///
/// Cell ids preserve the current Canonical indexing convention: slot `1` is
/// skipped and valid cells are visited from id `2`. Only the first
/// `n_edges_on_cell[cell_id]` entries are rotated; any storage tail is kept in
/// place, matching Canonical's fixed-width `verticesOnCell(:, i)` arrays.
pub fn standardize_vertices_on_cell_rotation_in_place_one_based(
    vertices_on_cell: &mut [Vec<usize>],
    n_edges_on_cell: &[usize],
) -> Option<()> {
    let len = vertices_on_cell.len();
    if n_edges_on_cell.len() < len {
        return None;
    }

    if len > 2 {
        vertices_on_cell[2..]
            .par_iter_mut()
            .zip(&n_edges_on_cell[2..len])
            .try_for_each(|(row, &ne)| rotate_cell_row_in_place(row, ne, |v| v))?;
    }

    Some(())
}

/// Fixed-width (`10`) companion to [`standardize_vertices_on_cell_rotation_in_place_one_based`].
pub fn standardize_vertices_on_cell_rotation_in_place_fixed10_one_based(
    vertices_on_cell: &mut [[u32; 10]],
    n_edges_on_cell: &[usize],
) -> Option<()> {
    let len = vertices_on_cell.len();
    if n_edges_on_cell.len() < len {
        return None;
    }

    if len > 2 {
        vertices_on_cell[2..]
            .par_iter_mut()
            .zip(&n_edges_on_cell[2..len])
            .try_for_each(|(row, &ne)| rotate_cell_row_in_place(row, ne, |v| v as usize))?;
    }

    Some(())
}

fn rotate_cell_row_in_place<T: Copy>(
    row: &mut [T],
    ne: usize,
    to_usize: impl Fn(T) -> usize,
) -> Option<()> {
    if ne == 0 {
        return Some(());
    }
    if row.len() < ne {
        return None;
    }

    let mut min_vertex_id = usize::MAX;
    let mut min_pos = 0usize;
    for (pos, &val) in row[..ne].iter().enumerate() {
        let vertex_id = to_usize(val);
        if vertex_id > 0 && vertex_id < min_vertex_id {
            min_vertex_id = vertex_id;
            min_pos = pos;
        }
    }

    if min_vertex_id != usize::MAX && min_pos != 0 {
        row[..ne].rotate_left(min_pos);
    }
    Some(())
}

/// Port of `MOD_grid_preprocess:standardizeVerticesOnCellRotation`.
///
/// Cell ids preserve the current Canonical indexing convention: slot `1` is
/// skipped and valid cells are visited from id `2`. Only the first
/// `n_edges_on_cell[cell_id]` entries are rotated; any storage tail is kept in
/// place, matching Canonical's fixed-width `verticesOnCell(:, i)` arrays.
pub fn standardize_vertices_on_cell_rotation_one_based(
    vertices_on_cell: &[Vec<usize>],
    n_edges_on_cell: &[usize],
) -> Option<Vec<Vec<usize>>> {
    let mut standardized = vertices_on_cell.to_vec();
    standardize_vertices_on_cell_rotation_in_place_one_based(&mut standardized, n_edges_on_cell)?;
    Some(standardized)
}
