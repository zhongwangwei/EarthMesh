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

    // For a valid 3-cell primal triangle (even an obtuse one whose circumcenter
    // lies outside the triangle), order the 3 incident edges using the medial
    // triangle `(m0, m1, m2)` whose centroid always lies strictly inside the
    // primal triangle.
    let mut used_medial = false;
    if ordered_edges.iter().all(|&e| e != 0) {
        let mut pair_cells = [[0usize; 2]; 3];
        let mut all_valid = true;
        for k in 0..3 {
            let Some(&cells) = cells_on_edge.get(ordered_edges[k]) else {
                all_valid = false;
                break;
            };
            if cells[0] == 0 || cells[1] == 0 || cells[0] == cells[1] {
                all_valid = false;
                break;
            }
            pair_cells[k] = cells;
        }
        if all_valid {
            let mut distinct = [0usize; 3];
            let mut ndistinct = 0usize;
            for cells in &pair_cells {
                for &c in cells {
                    if !distinct[..ndistinct].contains(&c) {
                        if ndistinct == 3 {
                            ndistinct = 4;
                            break;
                        }
                        distinct[ndistinct] = c;
                        ndistinct += 1;
                    }
                }
                if ndistinct > 3 {
                    break;
                }
            }
            if ndistinct == 3 {
                let m0 = *edge_points.get(ordered_edges[0])?;
                let m1 = *edge_points.get(ordered_edges[1])?;
                let m2 = *edge_points.get(ordered_edges[2])?;
                let g =
                    CartesianPoint::new(m0.x + m1.x + m2.x, m0.y + m1.y + m2.y, m0.z + m1.z + m2.z);
                let orient = dot(cross(vector_between(m0, m1), vector_between(m0, m2)), g);
                if orient.is_finite() && orient != 0.0 {
                    if orient < 0.0 {
                        ordered_edges.swap(1, 2);
                    }
                    used_medial = true;
                }
            }
        }
    }

    if !used_medial {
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
            let relative_slot =
                next_ccw_edge_candidate_slot(vertex, canonical_edge, &candidate_points[..count])
                    .or_else(|| {
                        if count > 0 {
                            crate::mesh_vertex_ordering::next_ccw_edge_candidate_slot_full_circle(
                                vertex,
                                canonical_edge,
                                &candidate_points[..count],
                            )
                        } else {
                            None
                        }
                    });
            let Some(relative_slot) = relative_slot else {
                continue;
            };
            let swap_slot = candidate_slots[relative_slot];
            if swap_slot != j + 1 {
                ordered_edges.swap(j + 1, swap_slot);
            }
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn obtuse_triangle_keeps_ccw_order_using_medial_triangle() {
        // Construct an obtuse spherical triangle near the North pole:
        // c1, c2, c3 in CCW order viewed from +z, angle at c1 > 110 deg so
        // its circumcenter lies outside the triangle.
        let c1 = lonlat_degrees_to_unit_xyz(LonLatDegrees::new(0.0, 80.0));
        let c2 = lonlat_degrees_to_unit_xyz(LonLatDegrees::new(-80.0, 75.0));
        let c3 = lonlat_degrees_to_unit_xyz(LonLatDegrees::new(80.0, 75.0));
        let mut edge_points = vec![CartesianPoint::new(0.0, 0.0, 0.0); 10];
        let mid = |a: CartesianPoint, b: CartesianPoint| {
            let s = CartesianPoint::new(a.x + b.x, a.y + b.y, a.z + b.z);
            let n = magnitude(s);
            CartesianPoint::new(s.x / n, s.y / n, s.z / n)
        };
        // Edge 2: (c1, c2), Edge 3: (c2, c3), Edge 4: (c3, c1)
        edge_points[2] = mid(c1, c2);
        edge_points[3] = mid(c2, c3);
        edge_points[4] = mid(c3, c1);
        let mut cells_on_edge = vec![[0usize; 2]; 10];
        cells_on_edge[2] = [2, 3];
        cells_on_edge[3] = [3, 4];
        cells_on_edge[4] = [4, 2];
        let mut vertices_on_edge = vec![[0usize; 2]; 10];
        vertices_on_edge[2] = [2, 9];
        vertices_on_edge[3] = [2, 9];
        vertices_on_edge[4] = [2, 9];
        // Place the circumcenter vertex outside the triangle (shifted past edge 3).
        let vertex = lonlat_degrees_to_unit_xyz(LonLatDegrees::new(0.0, 60.0));
        let ordered = order_vertex_arrays_for_vertex(
            2,
            vertex,
            [2, 4, 3], // CW input order
            &edge_points,
            &vertices_on_edge,
            &cells_on_edge,
        )
        .expect("obtuse triangle ordering succeeds");
        let m0 = edge_points[ordered.edges_on_vertex[0]];
        let m1 = edge_points[ordered.edges_on_vertex[1]];
        let m2 = edge_points[ordered.edges_on_vertex[2]];
        let g = CartesianPoint::new(m0.x + m1.x + m2.x, m0.y + m1.y + m2.y, m0.z + m1.z + m2.z);
        assert!(dot(cross(vector_between(m0, m1), vector_between(m0, m2)), g) > 0.0);
        // c1=(0,80), c2=(-80,75), c3=(80,75) viewed from +z:
        // medial vertices m2=(c1,c2) -> m4=(c3,c1) -> m3=(c2,c3) are CCW.
        assert_eq!(ordered.edges_on_vertex, [2, 4, 3]);
    }
}
