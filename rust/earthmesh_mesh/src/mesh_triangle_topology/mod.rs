/// Port of `MOD_grid_preprocess:IsNgrmm`.
///
/// Returns the one-based Canonical code for the vertex in `a` opposite the shared
/// edge with `b`: `1`, `2`, or `3`. Non-neighbor triangles return `None`
/// instead of Canonical's `0` sentinel.
pub fn is_ngrmm(a: [usize; 3], b: [usize; 3]) -> Option<usize> {
    if b.contains(&a[0]) {
        if b.contains(&a[1]) {
            Some(3)
        } else if b.contains(&a[2]) {
            Some(2)
        } else {
            None
        }
    } else if b.contains(&a[1]) && b.contains(&a[2]) {
        Some(1)
    } else {
        None
    }
}

/// Port of the `GetEdge` `cellsOnEdge(:, k)` mapping after `IsNgrmm`.
///
/// The two shared polygon-cell ids are selected from `a` according to the
/// Canonical opposite-vertex code and sorted ascending before return.
pub fn cells_on_edge_from_neighbor_cells(a: [usize; 3], b: [usize; 3]) -> Option<[usize; 2]> {
    let mut cells = match is_ngrmm(a, b)? {
        1 => [a[1], a[2]],
        2 => [a[2], a[0]],
        3 => [a[0], a[1]],
        _ => return None,
    };
    if cells[0] > cells[1] {
        cells.swap(0, 1);
    }
    Some(cells)
}

use rayon::prelude::*;

/// Port of `MOD_grid_preprocess:set_ngrmm`.
///
/// Builds triangle-neighbor slots from triangle-to-cell membership
/// (`cells_on_triangle`) and the inverse cell-to-triangle membership
/// (`triangles_on_cell`). Slots preserve the Canonical `IsNgrmm` meaning:
/// neighbor slot `0`, `1`, or `2` is opposite the corresponding triangle cell.
pub fn triangle_neighbors_from_cell_membership_one_based(
    cells_on_triangle: &[[usize; 3]],
    triangles_on_cell: &[Vec<usize>],
    triangle_counts_on_cell: &[usize],
) -> Option<Vec<[usize; 3]>> {
    triangle_neighbors_from_cell_membership_impl(
        cells_on_triangle,
        triangles_on_cell.len(),
        triangle_counts_on_cell,
        |cell_id, count| {
            let cell_triangles = triangles_on_cell.get(cell_id)?;
            cell_triangles.get(..count)
        },
        |v| v,
    )
}

/// Fixed-width (`10`) companion to [`triangle_neighbors_from_cell_membership_one_based`]
/// that reads compact `[[u32; 10]]` rows without per-cell heap allocations.
pub fn triangle_neighbors_from_cell_membership_fixed10_one_based(
    cells_on_triangle: &[[usize; 3]],
    triangles_on_cell: &[[u32; 10]],
    triangle_counts_on_cell: &[usize],
) -> Option<Vec<[usize; 3]>> {
    triangle_neighbors_from_cell_membership_impl(
        cells_on_triangle,
        triangles_on_cell.len(),
        triangle_counts_on_cell,
        |cell_id, count| {
            let cell_triangles = triangles_on_cell.get(cell_id)?;
            cell_triangles.get(..count)
        },
        |v| v as usize,
    )
}

fn triangle_neighbors_from_cell_membership_impl<'a, T: Copy + Sync + 'a>(
    cells_on_triangle: &[[usize; 3]],
    cell_row_len: usize,
    triangle_counts_on_cell: &[usize],
    cell_slice: impl Fn(usize, usize) -> Option<&'a [T]> + Sync,
    to_usize: impl Fn(T) -> usize + Sync,
) -> Option<Vec<[usize; 3]>> {
    if cell_row_len != triangle_counts_on_cell.len() {
        return None;
    }

    let mut triangle_neighbors = vec![[0usize; 3]; cells_on_triangle.len()];
    if cells_on_triangle.len() > 2 {
        triangle_neighbors[2..]
            .par_iter_mut()
            .enumerate()
            .try_for_each(|(idx, neighbors)| -> Option<()> {
                let triangle_id = idx + 2;
                let mut neighbor_count = 0usize;
                for &cell_id in &cells_on_triangle[triangle_id] {
                    if cell_id == 0 {
                        continue;
                    }
                    let count = *triangle_counts_on_cell.get(cell_id)?;
                    let cell_triangles = cell_slice(cell_id, count)?;
                    if neighbor_count == 3 {
                        break;
                    }
                    for &candidate_raw in cell_triangles {
                        if neighbor_count == 3 {
                            break;
                        }
                        let candidate_triangle_id = to_usize(candidate_raw);
                        if candidate_triangle_id == 0 || candidate_triangle_id == triangle_id {
                            continue;
                        }
                        let candidate_cells = *cells_on_triangle.get(candidate_triangle_id)?;
                        let Some(opposite_slot) =
                            is_ngrmm(cells_on_triangle[triangle_id], candidate_cells)
                        else {
                            continue;
                        };
                        if neighbors[opposite_slot - 1] == 0 {
                            neighbor_count += 1;
                        }
                        neighbors[opposite_slot - 1] = candidate_triangle_id;
                    }
                }
                Some(())
            })?;
    }

    Some(triangle_neighbors)
}

#[cfg(test)]
mod tests {
    use super::{
        triangle_neighbors_from_cell_membership_fixed10_one_based,
        triangle_neighbors_from_cell_membership_one_based,
    };

    #[test]
    fn returns_none_when_triangle_count_exceeds_row_len_without_panicking() {
        let cells_on_triangle = [[0, 0, 0], [0, 0, 0], [1, 2, 3]];
        let triangles_on_cell_vec = vec![vec![], vec![2], vec![2], vec![2]];
        let triangles_on_cell_fixed10 = [
            [0u32; 10],
            [2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
            [2, 0, 0, 0, 0, 0, 0, 0, 0, 0],
        ];
        // Cell 1 declares count 2 (exceeding vec len 1) and count 11 (exceeding fixed10 width 10).
        assert_eq!(
            triangle_neighbors_from_cell_membership_one_based(
                &cells_on_triangle,
                &triangles_on_cell_vec,
                &[0, 2, 1, 1],
            ),
            None
        );
        assert_eq!(
            triangle_neighbors_from_cell_membership_fixed10_one_based(
                &cells_on_triangle,
                &triangles_on_cell_fixed10,
                &[0, 11, 1, 1],
            ),
            None
        );
    }
}
