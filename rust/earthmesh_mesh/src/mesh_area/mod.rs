use super::mesh_area_primitives::{
    arc_length_prepared, spherical_triangle_area_from_edges,
    spherical_triangle_signed_area_prepared, PreparedArcPoint,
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
    if input.cells_on_vertex.len() < input.vertices.len()
        || input.edges_on_vertex.len() < input.vertices.len()
    {
        return None;
    }

    let mut kite_areas_on_vertex = vec![[0.0; 3]; input.vertices.len()];
    let mut area_triangle = vec![0.0; input.vertices.len()];
    if input.n_edges_on_cell.len() < input.cell_points.len() {
        return None;
    }

    let mut area_cell = vec![0.0; input.cell_points.len()];

    if input.vertices.len() > 2 {
        kite_areas_on_vertex[2..]
            .par_iter_mut()
            .zip(&mut area_triangle[2..])
            .enumerate()
            .try_for_each(|(idx, (kites_slot, tri_area_slot))| -> Option<()> {
                let vertex_id = idx + 2;
                let vertex = input.vertices[vertex_id];
                let p_vertex = PreparedArcPoint::from_cartesian(vertex);
                let cells_on_vertex = input.cells_on_vertex[vertex_id];
                let edges_on_vertex = input.edges_on_vertex[vertex_id];
                let mut edge_cache: [Option<(PreparedArcPoint, f64)>; 3] = [None; 3];

                for edge_slot in 0..3 {
                    let next_edge_slot = (edge_slot + 1) % 3;
                    let edge1 = edges_on_vertex[edge_slot];
                    let edge2 = edges_on_vertex[next_edge_slot];
                    if edge1 == 0 || edge2 == 0 {
                        continue;
                    }

                    let edge1_cells = *input.cells_on_edge.get(edge1)?;
                    let edge2_cells = *input.cells_on_edge.get(edge2)?;
                    let Some(cell_id) = shared_cell_for_edge_pair(edge1_cells, edge2_cells) else {
                        continue;
                    };
                    let Some(vertex_cell_slot) = vertex_cell_position(cells_on_vertex, cell_id)
                    else {
                        continue;
                    };

                    let (p_e1, len_v_e1) = match edge_cache[edge_slot] {
                        Some(cached) => cached,
                        None => {
                            let pt = *input.edge_points.get(edge1)?;
                            let p = PreparedArcPoint::from_cartesian(pt);
                            let d = arc_length_prepared(p_vertex, p);
                            edge_cache[edge_slot] = Some((p, d));
                            (p, d)
                        }
                    };
                    let (p_e2, len_v_e2) = match edge_cache[next_edge_slot] {
                        Some(cached) => cached,
                        None => {
                            let pt = *input.edge_points.get(edge2)?;
                            let p = PreparedArcPoint::from_cartesian(pt);
                            let d = arc_length_prepared(p_vertex, p);
                            edge_cache[next_edge_slot] = Some((p, d));
                            (p, d)
                        }
                    };
                    let cell_point = *input.cell_points.get(cell_id)?;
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

    if input.cell_points.len() > 2 {
        area_cell[2..].par_iter_mut().enumerate().try_for_each(
            |(idx, cell_area_slot)| -> Option<()> {
                let cell_id = idx + 2;
                let Some(vertex_ids) = input.vertices_on_cell.get(cell_id) else {
                    return Some(());
                };
                if vertex_ids.len() < 3 {
                    return Some(());
                }
                let num_edges = *input.n_edges_on_cell.get(cell_id)?;
                if num_edges < 3 || num_edges > vertex_ids.len() {
                    return Some(());
                }
                if vertex_ids.len() <= 16 {
                    let mut buf = [CartesianPoint::new(0.0, 0.0, 0.0); 16];
                    for (slot, &vertex_id) in vertex_ids.iter().enumerate() {
                        buf[slot] = *input.vertices.get(vertex_id)?;
                    }
                    let mut prep = [PreparedArcPoint::from_cartesian(buf[0]); 16];
                    for slot in 1..num_edges {
                        prep[slot] = PreparedArcPoint::from_cartesian(buf[slot]);
                    }
                    let anchor = buf[0];
                    let anchor_p = prep[0];
                    let mut area = 0.0;
                    for j in 0..(num_edges - 2) {
                        area += spherical_triangle_signed_area_prepared(
                            anchor,
                            buf[j + 1],
                            buf[j + 2],
                            anchor_p,
                            prep[j + 1],
                            prep[j + 2],
                        );
                    }
                    *cell_area_slot = area.is_finite().then_some(area)?.abs();
                } else {
                    let vertices = vertex_ids
                        .iter()
                        .map(|vertex_id| input.vertices.get(*vertex_id).copied())
                        .collect::<Option<Vec<_>>>()?;
                    *cell_area_slot = spherical_cell_area_from_vertices_unit(&vertices, num_edges)?;
                }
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
    }
}
