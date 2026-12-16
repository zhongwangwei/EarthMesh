use super::mesh_area_primitives::{
    arc_length_prepared, arc_unit_prepared, spherical_triangle_area_from_edges,
    spherical_triangle_signed_area_prepared_with_edges, PreparedArcPoint,
};
use super::*;
use rayon::prelude::*;

/// Borrowed inputs for the Canonical-indexed subset of `MOD_grid_preprocess:GetArea`.
///
/// Index `0` is unused and index `1` is skipped to mirror the Canonical loops
/// that run from `2` through the allocated counts. Positive connectivity ids
/// are therefore used directly as Rust vector indices.
#[derive(Debug, Clone, Copy)]
pub struct GetAreaUnitInput<'a> {
    pub vertices: &'a [CartesianPoint],
    pub edge_points: &'a [CartesianPoint],
    pub cell_points: &'a [CartesianPoint],
    pub cells_on_vertex: &'a [[usize; 3]],
    pub edges_on_vertex: &'a [[usize; 3]],
    pub cells_on_edge: &'a [[usize; 2]],
    pub vertices_on_cell: &'a [Vec<usize>],
    pub n_edges_on_cell: &'a [usize],
}

/// Fixed-width (`10`) input for [`get_area_unit_fixed10_one_based`].
#[derive(Debug, Clone, Copy)]
pub struct GetAreaUnitFixed10Input<'a> {
    pub vertices: &'a [CartesianPoint],
    pub edge_points: &'a [CartesianPoint],
    pub cell_points: &'a [CartesianPoint],
    pub cells_on_vertex: &'a [[usize; 3]],
    pub edges_on_vertex: &'a [[usize; 3]],
    pub cells_on_edge: &'a [[usize; 2]],
    pub vertices_on_cell: &'a [[u32; 10]],
    pub n_edges_on_cell: &'a [usize],
}

/// Compact `i32` input reusing precomputed cell [`PreparedArcPoint`]s across
/// `GetArea` and downstream edge-distance calculations.
#[derive(Debug, Clone, Copy)]
pub struct GetAreaUnitFixed10I32Input<'a> {
    pub vertices: &'a [CartesianPoint],
    pub edge_points: &'a [CartesianPoint],
    pub prepared_cells: &'a [PreparedArcPoint],
    pub cells_on_vertex: &'a [[i32; 3]],
    pub edges_on_vertex: &'a [[i32; 3]],
    pub cells_on_edge: &'a [[i32; 2]],
    pub vertices_on_cell: &'a [[u32; 10]],
    pub n_edges_on_cell: &'a [i32],
    pub trim_c: usize,
    pub trim_v: usize,
    pub trim_e: usize,
}

/// Unit-sphere area outputs from the Canonical-indexed `GetArea` subset.
#[derive(Debug, Clone, PartialEq)]
pub struct GetAreaUnitOutput {
    pub kite_areas_on_vertex: Vec<[f64; 3]>,
    pub area_triangle: Vec<f64>,
    pub area_cell: Vec<f64>,
}

/// Relative reconstruction error summary printed by `MOD_grid_preprocess:GetArea`.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AreaTriangleReconstructionError {
    pub max_relative: f64,
    pub avg_relative: f64,
}

/// Port of the core array workflow in `MOD_grid_preprocess:GetArea`.
///
/// This keeps the Canonical indexing convention and computes:
///
/// - `kiteAreasOnVertex(icv, i)` from consecutive edge pairs around a vertex.
/// - `areaTriangle(i)` as the sum of the three kite slots for each vertex.
/// - `areaCell(i)` by fan-triangulating `verticesOnCell(:, i)`.
pub fn get_area_unit_one_based(input: GetAreaUnitInput<'_>) -> Option<GetAreaUnitOutput> {
    get_area_unit_impl(
        input.vertices,
        input.edge_points,
        input.cell_points,
        input.cells_on_vertex,
        input.edges_on_vertex,
        input.cells_on_edge,
        input.n_edges_on_cell,
        |cell_id| input.vertices_on_cell.get(cell_id).map(Vec::as_slice),
        |v| v,
    )
}

/// Fixed-width (`10`) companion to [`get_area_unit_one_based`] reading `[[u32; 10]]` rows.
pub fn get_area_unit_fixed10_one_based(
    input: GetAreaUnitFixed10Input<'_>,
) -> Option<GetAreaUnitOutput> {
    get_area_unit_impl(
        input.vertices,
        input.edge_points,
        input.cell_points,
        input.cells_on_vertex,
        input.edges_on_vertex,
        input.cells_on_edge,
        input.n_edges_on_cell,
        |cell_id| input.vertices_on_cell.get(cell_id).map(|row| &row[..]),
        |v| v as usize,
    )
}

/// Companion to [`get_area_unit_fixed10_one_based`] reading trimmed `i32`
/// connectivity rows (`0` missing sentinel, positive `id` decoded as `id + 1`)
/// and reusing precomputed [`PreparedArcPoint`] cell entries.
pub fn get_area_unit_fixed10_i32_with_prepared_cells_one_based(
    input: GetAreaUnitFixed10I32Input<'_>,
) -> Option<GetAreaUnitOutput> {
    let vertices = input.vertices;
    let edge_points = input.edge_points;
    let prepared_cells = input.prepared_cells;
    if input.cells_on_vertex.len() + input.trim_v < vertices.len()
        || input.edges_on_vertex.len() + input.trim_v < vertices.len()
        || input.n_edges_on_cell.len() + input.trim_c < prepared_cells.len()
    {
        return None;
    }

    let decode_id = |id: i32| -> Option<usize> {
        if id == 0 {
            Some(0)
        } else {
            usize::try_from(id).ok().map(|v| v + 1)
        }
    };

    let mut kite_areas_on_vertex = vec![[0.0; 3]; vertices.len()];
    let mut area_triangle = vec![0.0; vertices.len()];
    let mut area_cell = vec![0.0; prepared_cells.len()];

    if vertices.len() > 2 {
        kite_areas_on_vertex[2..]
            .par_iter_mut()
            .zip(&mut area_triangle[2..])
            .enumerate()
            .try_for_each(|(idx, (kites_slot, tri_area_slot))| -> Option<()> {
                let vertex_id = idx + 2;
                let vertex = vertices[vertex_id];
                let p_vertex = PreparedArcPoint::from_cartesian(vertex);
                let v_row = vertex_id.checked_sub(input.trim_v)?;
                let cov_i32 = input.cells_on_vertex[v_row];
                let eov_i32 = input.edges_on_vertex[v_row];
                let cov = [
                    decode_id(cov_i32[0])?,
                    decode_id(cov_i32[1])?,
                    decode_id(cov_i32[2])?,
                ];
                let mut edge_cache: [Option<(PreparedArcPoint, f64)>; 3] = [None; 3];

                for edge_slot in 0..3 {
                    let next_edge_slot = if edge_slot == 2 { 0 } else { edge_slot + 1 };
                    let edge1 = decode_id(eov_i32[edge_slot])?;
                    let edge2 = decode_id(eov_i32[next_edge_slot])?;
                    if edge1 == 0 || edge2 == 0 {
                        continue;
                    }

                    let e1_pair_i32 = *input.cells_on_edge.get(edge1.checked_sub(input.trim_e)?)?;
                    let e2_pair_i32 = *input.cells_on_edge.get(edge2.checked_sub(input.trim_e)?)?;
                    let edge1_cells = [decode_id(e1_pair_i32[0])?, decode_id(e1_pair_i32[1])?];
                    let edge2_cells = [decode_id(e2_pair_i32[0])?, decode_id(e2_pair_i32[1])?];
                    let Some(cell_id) = shared_cell_for_edge_pair(edge1_cells, edge2_cells) else {
                        continue;
                    };
                    let Some(vertex_cell_slot) = vertex_cell_position(cov, cell_id) else {
                        continue;
                    };

                    let (p_e1, len_v_e1) = match edge_cache[edge_slot] {
                        Some(cached) => cached,
                        None => {
                            let pt = *edge_points.get(edge1)?;
                            let p = PreparedArcPoint::from_cartesian(pt);
                            let d = arc_length_prepared(p_vertex, p);
                            edge_cache[edge_slot] = Some((p, d));
                            (p, d)
                        }
                    };
                    let (p_e2, len_v_e2) = match edge_cache[next_edge_slot] {
                        Some(cached) => cached,
                        None => {
                            let pt = *edge_points.get(edge2)?;
                            let p = PreparedArcPoint::from_cartesian(pt);
                            let d = arc_length_prepared(p_vertex, p);
                            edge_cache[next_edge_slot] = Some((p, d));
                            (p, d)
                        }
                    };
                    let p_cell = *prepared_cells.get(cell_id)?;
                    let len_c_v = arc_length_prepared(p_cell, p_vertex);
                    let t1 = spherical_triangle_area_from_edges(
                        arc_length_prepared(p_cell, p_e1),
                        len_c_v,
                        len_v_e1,
                    )
                    .abs();
                    let t2 = spherical_triangle_area_from_edges(
                        arc_length_prepared(p_cell, p_e2),
                        len_c_v,
                        len_v_e2,
                    )
                    .abs();
                    kites_slot[vertex_cell_slot] = t1 + t2;
                }
                *tri_area_slot = kites_slot.iter().sum();
                Some(())
            })?;
    }

    if prepared_cells.len() > 2 {
        area_cell[2..].par_iter_mut().enumerate().try_for_each(
            |(idx, cell_area_slot)| -> Option<()> {
                let cell_id = idx + 2;
                let Some(vertex_ids) = input.vertices_on_cell.get(cell_id).map(|row| &row[..])
                else {
                    return Some(());
                };
                let c_row = cell_id.checked_sub(input.trim_c)?;
                let Ok(num_edges) = usize::try_from(*input.n_edges_on_cell.get(c_row)?) else {
                    return Some(());
                };
                *cell_area_slot =
                    compute_cell_fan_area(vertices, vertex_ids, num_edges, |v| v as usize)?;
                Some(())
            },
        )?;
    }

    Some(GetAreaUnitOutput {
        kite_areas_on_vertex,
        area_triangle,
        area_cell,
    })
}

fn compute_cell_fan_area<T: Copy>(
    vertices: &[CartesianPoint],
    vertex_ids: &[T],
    num_edges: usize,
    to_usize: impl Fn(T) -> usize,
) -> Option<f64> {
    if vertex_ids.len() < 3 || num_edges < 3 || num_edges > vertex_ids.len() {
        return Some(0.0);
    }
    if num_edges <= 16 {
        let mut buf = [CartesianPoint::new(0.0, 0.0, 0.0); 16];
        for (slot, &vertex_id) in vertex_ids[..num_edges].iter().enumerate() {
            buf[slot] = *vertices.get(to_usize(vertex_id))?;
        }
        let mut prep = [PreparedArcPoint::from_cartesian(buf[0]); 16];
        for slot in 1..num_edges {
            prep[slot] = PreparedArcPoint::from_cartesian(buf[slot]);
        }
        let anchor = buf[0];
        let anchor_p = prep[0];
        let anchor_valid = anchor_p.is_valid();
        let anchor_r = anchor_p.radius();
        let mut prev_spoke_unit = arc_unit_prepared(anchor_p, prep[1]);
        let mut area = 0.0;
        for j in 0..(num_edges - 2) {
            let next_spoke_unit = arc_unit_prepared(anchor_p, prep[j + 2]);
            let edge_a = arc_length_prepared(prep[j + 2], prep[j + 1]);
            let edge_b = if prep[j + 2].is_valid() && anchor_valid {
                prep[j + 2].radius() * next_spoke_unit
            } else {
                0.0
            };
            let edge_c = if anchor_valid && prep[j + 1].is_valid() {
                anchor_r * prev_spoke_unit
            } else {
                0.0
            };
            area += spherical_triangle_signed_area_prepared_with_edges(
                anchor,
                buf[j + 1],
                buf[j + 2],
                edge_a,
                edge_b,
                edge_c,
            );
            prev_spoke_unit = next_spoke_unit;
        }
        area.is_finite().then(|| area.abs())
    } else {
        let collected = vertex_ids
            .iter()
            .map(|vertex_id| vertices.get(to_usize(*vertex_id)).copied())
            .collect::<Option<Vec<_>>>()?;
        spherical_cell_area_from_vertices_unit(&collected, num_edges)
    }
}

#[allow(clippy::too_many_arguments)]
fn get_area_unit_impl<'a, T: Copy + Sync + 'a>(
    vertices: &[CartesianPoint],
    edge_points: &[CartesianPoint],
    cell_points: &[CartesianPoint],
    cells_on_vertex: &[[usize; 3]],
    edges_on_vertex: &[[usize; 3]],
    cells_on_edge: &[[usize; 2]],
    n_edges_on_cell: &[usize],
    cell_vertex_slice: impl Fn(usize) -> Option<&'a [T]> + Sync,
    to_usize: impl Fn(T) -> usize + Sync,
) -> Option<GetAreaUnitOutput> {
    if cells_on_vertex.len() < vertices.len() || edges_on_vertex.len() < vertices.len() {
        return None;
    }

    let mut kite_areas_on_vertex = vec![[0.0; 3]; vertices.len()];
    let mut area_triangle = vec![0.0; vertices.len()];
    if n_edges_on_cell.len() < cell_points.len() {
        return None;
    }

    let mut area_cell = vec![0.0; cell_points.len()];

    if vertices.len() > 2 {
        kite_areas_on_vertex[2..]
            .par_iter_mut()
            .zip(&mut area_triangle[2..])
            .enumerate()
            .try_for_each(|(idx, (kites_slot, tri_area_slot))| -> Option<()> {
                let vertex_id = idx + 2;
                let vertex = vertices[vertex_id];
                let p_vertex = PreparedArcPoint::from_cartesian(vertex);
                let cov = cells_on_vertex[vertex_id];
                let eov = edges_on_vertex[vertex_id];
                let mut edge_cache: [Option<(PreparedArcPoint, f64)>; 3] = [None; 3];

                for edge_slot in 0..3 {
                    let next_edge_slot = if edge_slot == 2 { 0 } else { edge_slot + 1 };
                    let edge1 = eov[edge_slot];
                    let edge2 = eov[next_edge_slot];
                    if edge1 == 0 || edge2 == 0 {
                        continue;
                    }

                    let edge1_cells = *cells_on_edge.get(edge1)?;
                    let edge2_cells = *cells_on_edge.get(edge2)?;
                    let Some(cell_id) = shared_cell_for_edge_pair(edge1_cells, edge2_cells) else {
                        continue;
                    };
                    let Some(vertex_cell_slot) = vertex_cell_position(cov, cell_id) else {
                        continue;
                    };

                    let (p_e1, len_v_e1) = match edge_cache[edge_slot] {
                        Some(cached) => cached,
                        None => {
                            let pt = *edge_points.get(edge1)?;
                            let p = PreparedArcPoint::from_cartesian(pt);
                            let d = arc_length_prepared(p_vertex, p);
                            edge_cache[edge_slot] = Some((p, d));
                            (p, d)
                        }
                    };
                    let (p_e2, len_v_e2) = match edge_cache[next_edge_slot] {
                        Some(cached) => cached,
                        None => {
                            let pt = *edge_points.get(edge2)?;
                            let p = PreparedArcPoint::from_cartesian(pt);
                            let d = arc_length_prepared(p_vertex, p);
                            edge_cache[next_edge_slot] = Some((p, d));
                            (p, d)
                        }
                    };
                    let cell_point = *cell_points.get(cell_id)?;
                    let p_cell = PreparedArcPoint::from_cartesian(cell_point);
                    let len_c_v = arc_length_prepared(p_cell, p_vertex);
                    let t1 = spherical_triangle_area_from_edges(
                        arc_length_prepared(p_cell, p_e1),
                        len_c_v,
                        len_v_e1,
                    )
                    .abs();
                    let t2 = spherical_triangle_area_from_edges(
                        arc_length_prepared(p_cell, p_e2),
                        len_c_v,
                        len_v_e2,
                    )
                    .abs();
                    kites_slot[vertex_cell_slot] = t1 + t2;
                }
                *tri_area_slot = kites_slot.iter().sum();
                Some(())
            })?;
    }

    if cell_points.len() > 2 {
        area_cell[2..].par_iter_mut().enumerate().try_for_each(
            |(idx, cell_area_slot)| -> Option<()> {
                let cell_id = idx + 2;
                let Some(vertex_ids) = cell_vertex_slice(cell_id) else {
                    return Some(());
                };
                let num_edges = *n_edges_on_cell.get(cell_id)?;
                *cell_area_slot =
                    compute_cell_fan_area(vertices, vertex_ids, num_edges, &to_usize)?;
                Some(())
            },
        )?;
    }

    Some(GetAreaUnitOutput {
        kite_areas_on_vertex,
        area_triangle,
        area_cell,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn get_area_unit_prepared_matches_primitive_equations_bit_exact() {
        let p = |lon, lat| lonlat_degrees_to_unit_xyz(LonLatDegrees::new(lon, lat));
        let dummy = CartesianPoint::new(0.0, 0.0, 0.0);
        // 3 vertices forming one triangular cell center and three dual cells.
        let vertices = vec![dummy, dummy, p(10.0, 20.0), p(11.0, 20.0), p(10.5, 21.0)];
        let cell_points = vec![dummy, dummy, p(10.5, 20.3), p(9.5, 20.2), p(11.2, 20.8)];
        let edge_points = vec![dummy, dummy, p(10.2, 20.1), p(10.8, 20.5), p(10.5, 20.0)];
        let cells_on_vertex = vec![[0; 3], [0; 3], [2, 3, 4], [2, 3, 4], [2, 3, 4]];
        let edges_on_vertex = vec![[0; 3], [0; 3], [2, 3, 4], [2, 3, 4], [2, 3, 4]];
        let cells_on_edge = vec![[0; 2], [0; 2], [2, 3], [3, 4], [4, 2]];
        let vertices_on_cell = vec![vec![], vec![], vec![2, 3, 4], vec![2, 3, 4], vec![2, 3, 4]];
        let n_edges_on_cell = vec![0, 0, 3, 3, 3];

        let out = get_area_unit_one_based(GetAreaUnitInput {
            vertices: &vertices,
            edge_points: &edge_points,
            cell_points: &cell_points,
            cells_on_vertex: &cells_on_vertex,
            edges_on_vertex: &edges_on_vertex,
            cells_on_edge: &cells_on_edge,
            vertices_on_cell: &vertices_on_cell,
            n_edges_on_cell: &n_edges_on_cell,
        })
        .unwrap();

        for vid in 2..vertices.len() {
            for slot in 0..3 {
                let next_slot = (slot + 1) % 3;
                let e1 = edges_on_vertex[vid][slot];
                let e2 = edges_on_vertex[vid][next_slot];
                if let Some(cid) = shared_cell_for_edge_pair(cells_on_edge[e1], cells_on_edge[e2]) {
                    if let Some(cpos) = vertex_cell_position(cells_on_vertex[vid], cid) {
                        let expected = spherical_kite_area_unit(
                            vertices[vid],
                            edge_points[e1],
                            edge_points[e2],
                            cell_points[cid],
                        );
                        assert_eq!(
                            out.kite_areas_on_vertex[vid][cpos].to_bits(),
                            expected.to_bits()
                        );
                    }
                }
            }
        }
        for cid in 2..cell_points.len() {
            let tri = vertices_on_cell[cid]
                .iter()
                .map(|&v| vertices[v])
                .collect::<Vec<_>>();
            let expected =
                spherical_cell_area_from_vertices_unit(&tri, n_edges_on_cell[cid]).unwrap();
            assert_eq!(out.area_cell[cid].to_bits(), expected.to_bits());
        }

        let fixed_voc: Vec<[u32; 10]> = vertices_on_cell
            .iter()
            .map(|row| {
                let mut fixed = [0u32; 10];
                for (slot, &val) in row.iter().enumerate() {
                    fixed[slot] = val as u32;
                }
                fixed
            })
            .collect();
        let fixed_out = get_area_unit_fixed10_one_based(GetAreaUnitFixed10Input {
            vertices: &vertices,
            edge_points: &edge_points,
            cell_points: &cell_points,
            cells_on_vertex: &cells_on_vertex,
            edges_on_vertex: &edges_on_vertex,
            cells_on_edge: &cells_on_edge,
            vertices_on_cell: &fixed_voc,
            n_edges_on_cell: &n_edges_on_cell,
        })
        .unwrap();
        assert_eq!(
            out.kite_areas_on_vertex.len(),
            fixed_out.kite_areas_on_vertex.len()
        );
        for i in 0..out.kite_areas_on_vertex.len() {
            assert_eq!(
                out.area_triangle[i].to_bits(),
                fixed_out.area_triangle[i].to_bits()
            );
            for j in 0..3 {
                assert_eq!(
                    out.kite_areas_on_vertex[i][j].to_bits(),
                    fixed_out.kite_areas_on_vertex[i][j].to_bits()
                );
            }
        }
        for i in 0..out.area_cell.len() {
            assert_eq!(out.area_cell[i].to_bits(), fixed_out.area_cell[i].to_bits());
        }

        let prep_cells = prepare_arc_points(&cell_points);
        let to_i32 = |v: usize| if v == 0 { 0 } else { (v - 1) as i32 };
        let cov_i32: Vec<[i32; 3]> = cells_on_vertex.iter().map(|r| r.map(to_i32)).collect();
        let eov_i32: Vec<[i32; 3]> = edges_on_vertex.iter().map(|r| r.map(to_i32)).collect();
        let coe_i32: Vec<[i32; 2]> = cells_on_edge.iter().map(|r| r.map(to_i32)).collect();
        let nec_i32: Vec<i32> = n_edges_on_cell.iter().map(|&n| n as i32).collect();
        for trim in [0usize, 1] {
            let i32_out = get_area_unit_fixed10_i32_with_prepared_cells_one_based(
                GetAreaUnitFixed10I32Input {
                    vertices: &vertices,
                    edge_points: &edge_points,
                    prepared_cells: &prep_cells,
                    cells_on_vertex: &cov_i32[trim..],
                    edges_on_vertex: &eov_i32[trim..],
                    cells_on_edge: &coe_i32[trim..],
                    vertices_on_cell: &fixed_voc,
                    n_edges_on_cell: &nec_i32[trim..],
                    trim_c: trim,
                    trim_v: trim,
                    trim_e: trim,
                },
            )
            .unwrap();
            for i in 0..fixed_out.area_triangle.len() {
                assert_eq!(
                    i32_out.area_triangle[i].to_bits(),
                    fixed_out.area_triangle[i].to_bits()
                );
                for j in 0..3 {
                    assert_eq!(
                        i32_out.kite_areas_on_vertex[i][j].to_bits(),
                        fixed_out.kite_areas_on_vertex[i][j].to_bits()
                    );
                }
            }
            for i in 0..fixed_out.area_cell.len() {
                assert_eq!(
                    i32_out.area_cell[i].to_bits(),
                    fixed_out.area_cell[i].to_bits()
                );
            }
        }
    }
}
