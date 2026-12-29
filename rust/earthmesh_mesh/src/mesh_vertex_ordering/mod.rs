use super::*;

/// Port of `MOD_grid_preprocess:CheckLon`.
///
/// The Canonical routine performs a single +/-360 adjustment rather than a full
/// modulo normalization. Preserve that behavior for parity.
pub fn normalize_lon_m180_180(lon_degrees: f64) -> f64 {
    if lon_degrees > 180.0 {
        lon_degrees - 360.0
    } else if lon_degrees < -180.0 {
        lon_degrees + 360.0
    } else {
        lon_degrees
    }
}

/// Determine whether `verticesOnEdge` should be swapped to satisfy the exact
/// 3D spherical MPAS right-hand rule `dot(cross(e, c2 - c1), v2 - v1) > 0`.
///
/// Since `(c1 + c2) x (c2 - c1) = 2 * (c1 x c2)`, `dot(c1 x c2, v2 - v1) > 0`
/// is equivalent everywhere on the sphere, including poles and the antimeridian.
pub fn should_swap_vertices_on_edge(
    cell1: LonLatDegrees,
    cell2: LonLatDegrees,
    vertex1: LonLatDegrees,
    vertex2: LonLatDegrees,
) -> bool {
    let c1 = lonlat_degrees_to_unit_xyz(cell1);
    let c2 = lonlat_degrees_to_unit_xyz(cell2);
    let v1 = lonlat_degrees_to_unit_xyz(vertex1);
    let v2 = lonlat_degrees_to_unit_xyz(vertex2);
    let orient = dot(cross(c1, c2), vector_between(v1, v2));
    !orient.is_finite() || orient <= 0.0
}

/// Port of `MOD_grid_preprocess:GetSort_verticesOnEdge`.
///
/// Returns a sorted copy of `verticesOnEdge`, preserving the Canonical convention
/// that edge ids start at `2`. Each edge is swapped when the current
/// cross-product predicate indicates Canonical would exchange
/// `verticesOnEdge(1:2, i)`.
use rayon::prelude::*;

pub fn order_vertices_on_edge_one_based(
    point_lonlat: &[LonLatDegrees],
    cell_lonlat: &[LonLatDegrees],
    cells_on_edge: &[[usize; 2]],
    vertices_on_edge: &[[usize; 2]],
) -> Option<Vec<[usize; 2]>> {
    let mut ordered = vertices_on_edge.to_vec();
    order_vertices_on_edge_in_place_one_based(
        point_lonlat,
        cell_lonlat,
        cells_on_edge,
        &mut ordered,
    )?;
    Some(ordered)
}

/// In-place companion to [`order_vertices_on_edge_one_based`].
pub fn order_vertices_on_edge_in_place_one_based(
    point_lonlat: &[LonLatDegrees],
    cell_lonlat: &[LonLatDegrees],
    cells_on_edge: &[[usize; 2]],
    vertices_on_edge: &mut [[usize; 2]],
) -> Option<()> {
    if cells_on_edge.len() != vertices_on_edge.len() {
        return None;
    }

    if vertices_on_edge.len() > 2 {
        vertices_on_edge[2..]
            .par_iter_mut()
            .enumerate()
            .try_for_each(|(idx, vertices)| -> Option<()> {
                let edge_id = idx + 2;
                let cells = cells_on_edge[edge_id];
                let cell1 = *cell_lonlat.get(cells[0])?;
                let cell2 = *cell_lonlat.get(cells[1])?;
                let vertex1 = *point_lonlat.get(vertices[0])?;
                let vertex2 = *point_lonlat.get(vertices[1])?;

                if should_swap_vertices_on_edge(cell1, cell2, vertex1, vertex2) {
                    vertices.swap(0, 1);
                }
                Some(())
            })?;
    }

    Some(())
}

pub fn next_ccw_edge_candidate_slot(
    vertex: CartesianPoint,
    canonical_edge: CartesianPoint,
    candidate_edges: &[CartesianPoint],
) -> Option<usize> {
    let normal = vertex;
    let normal_mag = magnitude(normal);
    let canonical_vec = vector_between(vertex, canonical_edge);
    let canonical_mag = magnitude(canonical_vec);
    let mut min_angle = std::f64::consts::PI * 2.0;
    let mut best_slot = None;

    for (slot, candidate_edge) in candidate_edges.iter().copied().enumerate() {
        let candidate_vec = vector_between(vertex, candidate_edge);
        let candidate_mag = magnitude(candidate_vec);
        let cross_prod = cross(canonical_vec, candidate_vec);
        let cross_mag = magnitude(cross_prod);

        if cross_mag > 1.0e-15 && normal_mag > 1.0e-15 {
            let dot_val = dot(cross_prod, normal) / (cross_mag * normal_mag);
            if dot_val > 0.0 {
                let denom = canonical_mag * candidate_mag;
                if denom == 0.0 {
                    continue;
                }
                let cos_angle = (dot(canonical_vec, candidate_vec) / denom).clamp(-1.0, 1.0);
                let angle = cos_angle.acos();
                if angle < min_angle {
                    min_angle = angle;
                    best_slot = Some(slot);
                }
            }
        }
    }

    best_slot
}

/// Full-circle `[0, 2*PI)` CCW angle variant of [`next_ccw_edge_candidate_slot`].
/// Handles reflex gaps `>= 180°` where no candidate lies strictly in `(0, PI)`.
pub(crate) fn next_ccw_edge_candidate_slot_full_circle(
    vertex: CartesianPoint,
    canonical_edge: CartesianPoint,
    candidate_edges: &[CartesianPoint],
) -> Option<usize> {
    let normal_mag = magnitude(vertex);
    if !normal_mag.is_finite() || normal_mag <= 1.0e-15 {
        return None;
    }
    let n_hat = CartesianPoint::new(
        vertex.x / normal_mag,
        vertex.y / normal_mag,
        vertex.z / normal_mag,
    );
    let canon_vec = vector_between(vertex, canonical_edge);
    let canon_dot_n = dot(canon_vec, n_hat);
    let e1_raw = CartesianPoint::new(
        canon_vec.x - n_hat.x * canon_dot_n,
        canon_vec.y - n_hat.y * canon_dot_n,
        canon_vec.z - n_hat.z * canon_dot_n,
    );
    let e1_mag = magnitude(e1_raw);
    if !e1_mag.is_finite() || e1_mag <= 1.0e-15 {
        return None;
    }
    let e1 = CartesianPoint::new(e1_raw.x / e1_mag, e1_raw.y / e1_mag, e1_raw.z / e1_mag);
    let e2 = cross(n_hat, e1);

    let mut min_angle = std::f64::consts::TAU;
    let mut best_slot = None;
    for (slot, candidate_edge) in candidate_edges.iter().copied().enumerate() {
        let cand_vec = vector_between(vertex, candidate_edge);
        let cand_dot_n = dot(cand_vec, n_hat);
        let cand_t = CartesianPoint::new(
            cand_vec.x - n_hat.x * cand_dot_n,
            cand_vec.y - n_hat.y * cand_dot_n,
            cand_vec.z - n_hat.z * cand_dot_n,
        );
        let cand_t_mag = magnitude(cand_t);
        if !cand_t_mag.is_finite() || cand_t_mag <= 1.0e-15 {
            continue;
        }
        let x = dot(cand_t, e1);
        let y = dot(cand_t, e2);
        if x > 0.0 && y.abs() <= 1.0e-15 * cand_t_mag {
            continue;
        }
        let mut angle = y.atan2(x);
        if angle <= 0.0 {
            angle += std::f64::consts::TAU;
        }
        if angle < min_angle {
            min_angle = angle;
            best_slot = Some(slot);
        }
    }
    best_slot
}
