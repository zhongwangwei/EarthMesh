use earthmesh_core::deg_to_rad;
use rayon::prelude::*;

use crate::coordinates::{cross, dot, magnitude, vector_between};
use crate::mesh_area_primitives::{arc_length_prepared, PreparedArcPoint};
use crate::{arc_length_unit_sphere, CartesianPoint, LonLatDegrees};

/// Port of `MOD_grid_preprocess:planeAngle`.
pub fn plane_angle_signed(
    point_a: CartesianPoint,
    point_b: CartesianPoint,
    point_c: CartesianPoint,
    normal: CartesianPoint,
) -> Option<f64> {
    let ab = vector_between(point_a, point_b);
    let ac = vector_between(point_a, point_c);
    let mab = magnitude(ab);
    let mac = magnitude(ac);
    if mab == 0.0 || mac == 0.0 {
        return None;
    }

    let cos_angle = (dot(ab, ac) / (mab * mac)).clamp(-1.0, 1.0);
    let signed = if dot(cross(ab, ac), normal) >= 0.0 {
        cos_angle.acos()
    } else {
        -cos_angle.acos()
    };
    Some(signed)
}

/// Output of `MOD_grid_preprocess:Get_Edge_DIS_Angle`.
#[derive(Debug, Clone, PartialEq)]
pub struct EdgeDistanceAngleOutput {
    pub dc_edge: Vec<f64>,
    pub dv_edge: Vec<f64>,
    pub angle_edge: Vec<f64>,
}

/// Port of `MOD_grid_preprocess:Get_Edge_DIS_Angle`.
pub fn edge_distance_angle_one_based(
    vertices: &[CartesianPoint],
    cells: &[CartesianPoint],
    edge_points: &[CartesianPoint],
    vertices_on_edge: &[[usize; 2]],
    cells_on_edge: &[[usize; 2]],
    lat_vertex_degrees: &[f64],
    lon_edge_degrees: &[f64],
    lat_edge_degrees: &[f64],
) -> Option<EdgeDistanceAngleOutput> {
    if lat_vertex_degrees.len() < vertices.len()
        || lon_edge_degrees.len() < vertices_on_edge.len()
        || lat_edge_degrees.len() < vertices_on_edge.len()
    {
        return None;
    }
    edge_distance_angle_impl(
        vertices,
        cells,
        edge_points,
        vertices_on_edge,
        cells_on_edge,
        |v| lat_vertex_degrees.get(v).copied(),
        |e| lon_edge_degrees.get(e).copied(),
        |e| lat_edge_degrees.get(e).copied(),
    )
}

/// Same as [`edge_distance_angle_one_based`], reading degrees directly from
/// `LonLatDegrees` slices without allocating flat degree copies.
pub fn edge_distance_angle_from_lonlat_one_based(
    vertices: &[CartesianPoint],
    cells: &[CartesianPoint],
    edge_points: &[CartesianPoint],
    vertices_on_edge: &[[usize; 2]],
    cells_on_edge: &[[usize; 2]],
    vertex_lonlat: &[LonLatDegrees],
    edge_lonlat: &[LonLatDegrees],
) -> Option<EdgeDistanceAngleOutput> {
    if vertex_lonlat.len() < vertices.len() || edge_lonlat.len() < vertices_on_edge.len() {
        return None;
    }
    edge_distance_angle_impl(
        vertices,
        cells,
        edge_points,
        vertices_on_edge,
        cells_on_edge,
        |v| vertex_lonlat.get(v).map(|p| p.lat_degrees),
        |e| edge_lonlat.get(e).map(|p| p.lon_degrees),
        |e| edge_lonlat.get(e).map(|p| p.lat_degrees),
    )
}

/// Companion to [`edge_distance_angle_from_lonlat_one_based`] that reads
/// already-trimmed compact `[i32; 2]` connectivity rows (`0` sentinel,
/// non-zero file id decoded as `id as usize + 1`) and returns trimmed output arrays.
#[allow(clippy::too_many_arguments)]
pub fn edge_distance_angle_from_lonlat_i32_one_based(
    vertices: &[CartesianPoint],
    cells: &[CartesianPoint],
    edge_points: &[CartesianPoint],
    vertices_on_edge: &[[i32; 2]],
    cells_on_edge: &[[i32; 2]],
    vertex_lonlat: &[LonLatDegrees],
    edge_lonlat: &[LonLatDegrees],
    trim_edge_rows: usize,
) -> Option<EdgeDistanceAngleOutput> {
    if cells_on_edge.len() != vertices_on_edge.len()
        || vertex_lonlat.len() < vertices.len()
        || edge_points.len() < vertices_on_edge.len() + trim_edge_rows
        || edge_lonlat.len() < vertices_on_edge.len() + trim_edge_rows
    {
        return None;
    }

    let out_len = vertices_on_edge.len();
    let mut dc_edge = vec![0.0; out_len];
    let mut dv_edge = vec![0.0; out_len];
    let mut angle_edge = vec![0.0; out_len];
    let start = 2usize.saturating_sub(trim_edge_rows);

    let decode_id = |id: i32| -> Option<usize> {
        if id == 0 {
            Some(0)
        } else {
            usize::try_from(id).ok().map(|v| v + 1)
        }
    };

    if out_len > start {
        dc_edge[start..]
            .par_iter_mut()
            .zip(&mut dv_edge[start..])
            .zip(&mut angle_edge[start..])
            .enumerate()
            .try_for_each(|(idx, ((dc_slot, dv_slot), angle_slot))| -> Option<()> {
                let out_idx = idx + start;
                let edge_id = out_idx + trim_edge_rows;
                let [v0_i32, v1_i32] = vertices_on_edge[out_idx];
                let [c0_i32, c1_i32] = cells_on_edge[out_idx];
                let v0 = decode_id(v0_i32)?;
                let v1 = decode_id(v1_i32)?;
                let c0 = decode_id(c0_i32)?;
                let c1 = decode_id(c1_i32)?;
                let lat_v0_deg = vertex_lonlat.get(v0)?.lat_degrees;
                let lat_v1_deg = vertex_lonlat.get(v1)?.lat_degrees;
                let edge_ll = edge_lonlat.get(edge_id)?;
                let (dc, dv, angle) = compute_edge_distance_angle_entry(
                    vertices,
                    cells,
                    edge_points,
                    [v0, v1],
                    [c0, c1],
                    edge_id,
                    lat_v0_deg,
                    lat_v1_deg,
                    edge_ll.lon_degrees,
                    edge_ll.lat_degrees,
                )?;
                *dc_slot = dc;
                *dv_slot = dv;
                *angle_slot = angle;
                Some(())
            })?;
    }

    Some(EdgeDistanceAngleOutput {
        dc_edge,
        dv_edge,
        angle_edge,
    })
}

#[inline]
fn decode_compact_i32_id(id: i32) -> Option<usize> {
    if id == 0 {
        Some(0)
    } else {
        usize::try_from(id).ok().map(|v| v + 1)
    }
}

/// Compute MPAS `dcEdge` from compact `i32` `cellsOnEdge` and precomputed cell
/// [`PreparedArcPoint`] coordinates (bit-exact with [`arc_length_unit_sphere`]).
pub fn edge_dc_with_prepared_cells_i32_one_based(
    prepared_cells: &[PreparedArcPoint],
    cells_on_edge: &[[i32; 2]],
    trim_edge_rows: usize,
) -> Option<Vec<f64>> {
    let out_len = cells_on_edge.len();
    let mut dc_edge = vec![0.0; out_len];
    let start = 2usize.saturating_sub(trim_edge_rows);
    if out_len > start {
        dc_edge[start..].par_iter_mut().enumerate().try_for_each(
            |(idx, dc_slot)| -> Option<()> {
                let out_idx = idx + start;
                let [c0_i32, c1_i32] = cells_on_edge[out_idx];
                let c0 = decode_compact_i32_id(c0_i32)?;
                let c1 = decode_compact_i32_id(c1_i32)?;
                let cell1 = *prepared_cells.get(c0)?;
                let cell2 = *prepared_cells.get(c1)?;
                *dc_slot = arc_length_prepared(cell1, cell2);
                Some(())
            },
        )?;
    }
    Some(dc_edge)
}

/// Compute MPAS `dvEdge` and `angleEdge` from compact `i32` `verticesOnEdge`
/// and vertex/edge lon-lat tables.
#[allow(clippy::too_many_arguments)]
pub fn edge_dv_angle_from_lonlat_i32_one_based(
    vertices: &[CartesianPoint],
    edge_points: &[CartesianPoint],
    vertices_on_edge: &[[i32; 2]],
    vertex_lonlat: &[LonLatDegrees],
    edge_lonlat: &[LonLatDegrees],
    trim_edge_rows: usize,
) -> Option<(Vec<f64>, Vec<f64>)> {
    if vertex_lonlat.len() < vertices.len()
        || edge_points.len() < vertices_on_edge.len() + trim_edge_rows
        || edge_lonlat.len() < vertices_on_edge.len() + trim_edge_rows
    {
        return None;
    }

    let out_len = vertices_on_edge.len();
    let mut dv_edge = vec![0.0; out_len];
    let mut angle_edge = vec![0.0; out_len];
    let start = 2usize.saturating_sub(trim_edge_rows);
    if out_len > start {
        dv_edge[start..]
            .par_iter_mut()
            .zip(&mut angle_edge[start..])
            .enumerate()
            .try_for_each(|(idx, (dv_slot, angle_slot))| -> Option<()> {
                let out_idx = idx + start;
                let edge_id = out_idx + trim_edge_rows;
                let [v0_i32, v1_i32] = vertices_on_edge[out_idx];
                let v0 = decode_compact_i32_id(v0_i32)?;
                let v1 = decode_compact_i32_id(v1_i32)?;
                let vertex1 = *vertices.get(v0)?;
                let vertex2 = *vertices.get(v1)?;
                let lat_v0_deg = vertex_lonlat.get(v0)?.lat_degrees;
                let lat_v1_deg = vertex_lonlat.get(v1)?.lat_degrees;
                let edge_point = *edge_points.get(edge_id)?;
                let edge_ll = edge_lonlat.get(edge_id)?;
                let (dv, angle) = compute_edge_dv_and_angle(
                    vertex1,
                    vertex2,
                    [v0, v1],
                    vertices.len(),
                    edge_point,
                    lat_v0_deg,
                    lat_v1_deg,
                    edge_ll.lon_degrees,
                    edge_ll.lat_degrees,
                )?;
                *dv_slot = dv;
                *angle_slot = angle;
                Some(())
            })?;
    }
    Some((dv_edge, angle_edge))
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn compute_edge_dv_and_angle(
    vertex1: CartesianPoint,
    vertex2: CartesianPoint,
    vertex_ids: [usize; 2],
    vertices_len: usize,
    edge_point: CartesianPoint,
    lat_v0_deg: f64,
    lat_v1_deg: f64,
    lon_edge_deg: f64,
    lat_edge_deg: f64,
) -> Option<(f64, f64)> {
    let pi = std::f64::consts::PI;
    let dv = arc_length_unit_sphere(vertex1, vertex2);
    if dv == 0.0 || vertex_ids[0] >= vertices_len || vertex_ids[1] >= vertices_len {
        return None;
    }

    let mut angle = (deg_to_rad(lat_v1_deg) - deg_to_rad(lat_v0_deg)) / dv;
    angle = angle.clamp(-1.0, 1.0).acos();

    let r_xy_sq = edge_point.x * edge_point.x + edge_point.y * edge_point.y;
    let mut fast_sign = None;
    if r_xy_sq > 1.0e-5 {
        let r_xy = r_xy_sq.sqrt();
        // Exact unit-sphere displacement north by +0.05 deg from unit `edge_point`, avoiding 3 trig calls.
        const COS_NORTH_STEP: f64 = 0.9999996192282494_f64;
        const SIN_NORTH_STEP: f64 = 0.0008726645152351495_f64;
        let scale_xy = COS_NORTH_STEP - (edge_point.z / r_xy) * SIN_NORTH_STEP;
        let north_point = CartesianPoint::new(
            scale_xy * edge_point.x,
            scale_xy * edge_point.y,
            edge_point.z * COS_NORTH_STEP + r_xy * SIN_NORTH_STEP,
        );
        let ab = vector_between(edge_point, north_point);
        let ac = vector_between(edge_point, vertex2);
        let mab_sq = dot(ab, ab);
        let mac_sq = dot(ac, ac);
        let cross_dot = dot(cross(ab, ac), edge_point);
        if mab_sq > 0.0 && mac_sq > 1.0e-20 && cross_dot * cross_dot > 1.0e-18 * mab_sq * mac_sq {
            fast_sign = Some(if cross_dot >= 0.0 { 1.0 } else { -1.0 });
        }
    }
    let sign = match fast_sign {
        Some(s) => s,
        None => {
            let lon_north = deg_to_rad(lon_edge_deg);
            let lat_north = deg_to_rad(lat_edge_deg + 0.05);
            let north_point = CartesianPoint::new(
                lat_north.cos() * lon_north.cos(),
                lat_north.cos() * lon_north.sin(),
                lat_north.sin(),
            );
            let mut s = plane_angle_signed(edge_point, north_point, vertex2, edge_point)?;
            if s.abs() > 1.0e-14 {
                s /= s.abs();
            } else {
                s = 1.0;
            }
            s
        }
    };

    angle *= sign;
    if angle > pi {
        angle -= 2.0 * pi;
    }
    if angle < -pi {
        angle += 2.0 * pi;
    }
    Some((dv, angle))
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn compute_edge_distance_angle_entry(
    vertices: &[CartesianPoint],
    cells: &[CartesianPoint],
    edge_points: &[CartesianPoint],
    vertex_ids: [usize; 2],
    cell_ids: [usize; 2],
    edge_id: usize,
    lat_v0_deg: f64,
    lat_v1_deg: f64,
    lon_edge_deg: f64,
    lat_edge_deg: f64,
) -> Option<(f64, f64, f64)> {
    let vertex1 = *vertices.get(vertex_ids[0])?;
    let vertex2 = *vertices.get(vertex_ids[1])?;
    let cell1 = *cells.get(cell_ids[0])?;
    let cell2 = *cells.get(cell_ids[1])?;
    let dc = arc_length_unit_sphere(cell1, cell2);
    let edge_point = *edge_points.get(edge_id)?;
    let (dv, angle) = compute_edge_dv_and_angle(
        vertex1,
        vertex2,
        vertex_ids,
        vertices.len(),
        edge_point,
        lat_v0_deg,
        lat_v1_deg,
        lon_edge_deg,
        lat_edge_deg,
    )?;
    Some((dc, dv, angle))
}

#[allow(clippy::too_many_arguments)]
fn edge_distance_angle_impl(
    vertices: &[CartesianPoint],
    cells: &[CartesianPoint],
    edge_points: &[CartesianPoint],
    vertices_on_edge: &[[usize; 2]],
    cells_on_edge: &[[usize; 2]],
    lat_vertex_deg: impl Fn(usize) -> Option<f64> + Sync,
    lon_edge_deg: impl Fn(usize) -> Option<f64> + Sync,
    lat_edge_deg: impl Fn(usize) -> Option<f64> + Sync,
) -> Option<EdgeDistanceAngleOutput> {
    if cells_on_edge.len() != vertices_on_edge.len() || edge_points.len() < vertices_on_edge.len() {
        return None;
    }

    let mut dc_edge = vec![0.0; vertices_on_edge.len()];
    let mut dv_edge = vec![0.0; vertices_on_edge.len()];
    let mut angle_edge = vec![0.0; vertices_on_edge.len()];

    if vertices_on_edge.len() > 2 {
        dc_edge[2..]
            .par_iter_mut()
            .zip(&mut dv_edge[2..])
            .zip(&mut angle_edge[2..])
            .enumerate()
            .try_for_each(|(idx, ((dc_slot, dv_slot), angle_slot))| -> Option<()> {
                let edge_id = idx + 2;
                let vertex_ids = vertices_on_edge[edge_id];
                let cell_ids = cells_on_edge[edge_id];
                let (dc, dv, angle) = compute_edge_distance_angle_entry(
                    vertices,
                    cells,
                    edge_points,
                    vertex_ids,
                    cell_ids,
                    edge_id,
                    lat_vertex_deg(vertex_ids[0])?,
                    lat_vertex_deg(vertex_ids[1])?,
                    lon_edge_deg(edge_id)?,
                    lat_edge_deg(edge_id)?,
                )?;
                *dc_slot = dc;
                *dv_slot = dv;
                *angle_slot = angle;
                Some(())
            })?;
    }

    Some(EdgeDistanceAngleOutput {
        dc_edge,
        dv_edge,
        angle_edge,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::lonlat_degrees_to_unit_xyz;

    #[test]
    fn from_lonlat_matches_flat_slice_edge_distance_angle_bit_exact() {
        let zero = LonLatDegrees::new(0.0, 0.0);
        let vertex_ll = vec![
            zero,
            zero,
            LonLatDegrees::new(10.0, 20.0),
            LonLatDegrees::new(11.0, 20.5),
            LonLatDegrees::new(10.4, 21.2),
        ];
        let cell_ll = vec![
            zero,
            zero,
            LonLatDegrees::new(10.3, 20.2),
            LonLatDegrees::new(10.8, 20.8),
        ];
        let edge_ll = vec![
            zero,
            zero,
            LonLatDegrees::new(10.5, 20.25),
            LonLatDegrees::new(10.7, 20.85),
        ];
        let to_xyz = |s: &[LonLatDegrees]| {
            s.iter()
                .copied()
                .map(lonlat_degrees_to_unit_xyz)
                .collect::<Vec<_>>()
        };
        let verts = to_xyz(&vertex_ll);
        let cells = to_xyz(&cell_ll);
        let edges = to_xyz(&edge_ll);
        let voe = vec![[0, 0], [0, 0], [2, 3], [3, 4]];
        let coe = vec![[0, 0], [0, 0], [2, 3], [2, 3]];

        let lat_v: Vec<f64> = vertex_ll.iter().map(|p| p.lat_degrees).collect();
        let lon_e: Vec<f64> = edge_ll.iter().map(|p| p.lon_degrees).collect();
        let lat_e: Vec<f64> = edge_ll.iter().map(|p| p.lat_degrees).collect();

        let ref_out = edge_distance_angle_one_based(
            &verts, &cells, &edges, &voe, &coe, &lat_v, &lon_e, &lat_e,
        )
        .unwrap();
        let ll_out = edge_distance_angle_from_lonlat_one_based(
            &verts, &cells, &edges, &voe, &coe, &vertex_ll, &edge_ll,
        )
        .unwrap();
        assert_eq!(ref_out.dc_edge.len(), ll_out.dc_edge.len());
        for i in 0..ref_out.dc_edge.len() {
            assert_eq!(ref_out.dc_edge[i].to_bits(), ll_out.dc_edge[i].to_bits());
            assert_eq!(ref_out.dv_edge[i].to_bits(), ll_out.dv_edge[i].to_bits());
            assert_eq!(
                ref_out.angle_edge[i].to_bits(),
                ll_out.angle_edge[i].to_bits()
            );
        }

        let to_i32_pairs = |rows: &[[usize; 2]]| {
            rows.iter()
                .map(|&[a, b]| {
                    [
                        if a == 0 { 0 } else { (a - 1) as i32 },
                        if b == 0 { 0 } else { (b - 1) as i32 },
                    ]
                })
                .collect::<Vec<_>>()
        };
        let voe_i32_t0 = to_i32_pairs(&voe);
        let coe_i32_t0 = to_i32_pairs(&coe);
        let out_t0 = edge_distance_angle_from_lonlat_i32_one_based(
            &verts,
            &cells,
            &edges,
            &voe_i32_t0,
            &coe_i32_t0,
            &vertex_ll,
            &edge_ll,
            0,
        )
        .unwrap();
        for i in 0..ref_out.dc_edge.len() {
            assert_eq!(ref_out.dc_edge[i].to_bits(), out_t0.dc_edge[i].to_bits());
            assert_eq!(ref_out.dv_edge[i].to_bits(), out_t0.dv_edge[i].to_bits());
            assert_eq!(
                ref_out.angle_edge[i].to_bits(),
                out_t0.angle_edge[i].to_bits()
            );
        }
        let voe_i32_t1 = to_i32_pairs(&voe[1..]);
        let coe_i32_t1 = to_i32_pairs(&coe[1..]);
        let out_t1 = edge_distance_angle_from_lonlat_i32_one_based(
            &verts,
            &cells,
            &edges,
            &voe_i32_t1,
            &coe_i32_t1,
            &vertex_ll,
            &edge_ll,
            1,
        )
        .unwrap();
        assert_eq!(out_t1.dc_edge.len(), ref_out.dc_edge.len() - 1);
        for i in 0..out_t1.dc_edge.len() {
            assert_eq!(
                ref_out.dc_edge[i + 1].to_bits(),
                out_t1.dc_edge[i].to_bits()
            );
            assert_eq!(
                ref_out.dv_edge[i + 1].to_bits(),
                out_t1.dv_edge[i].to_bits()
            );
            assert_eq!(
                ref_out.angle_edge[i + 1].to_bits(),
                out_t1.angle_edge[i].to_bits()
            );
        }
    }

    #[test]
    fn from_lonlat_and_i32_return_none_on_out_of_bounds_vertex_ids() {
        let zero = LonLatDegrees::new(0.0, 0.0);
        let vertex_ll = vec![zero; 3];
        let edge_ll = vec![zero; 3];
        let verts = vec![lonlat_degrees_to_unit_xyz(zero); 3];
        let cells = vec![lonlat_degrees_to_unit_xyz(zero); 3];
        let edges = vec![lonlat_degrees_to_unit_xyz(zero); 3];
        let bad_voe_usize = vec![[0, 0], [0, 0], [2, 99]];
        let coe_usize = vec![[0, 0], [0, 0], [2, 2]];
        assert!(edge_distance_angle_from_lonlat_one_based(
            &verts,
            &cells,
            &edges,
            &bad_voe_usize,
            &coe_usize,
            &vertex_ll,
            &edge_ll,
        )
        .is_none());

        let bad_voe_i32 = vec![[0, 0], [0, 0], [1, 99]];
        let coe_i32 = vec![[0, 0], [0, 0], [1, 1]];
        assert!(edge_distance_angle_from_lonlat_i32_one_based(
            &verts,
            &cells,
            &edges,
            &bad_voe_i32,
            &coe_i32,
            &vertex_ll,
            &edge_ll,
            0,
        )
        .is_none());
    }

    #[test]
    fn fast_north_sign_matches_reference_plane_angle_across_spheres() {
        let mut vertex_ll = vec![LonLatDegrees::new(0.0, 0.0); 2];
        let mut cell_ll = vec![LonLatDegrees::new(0.0, 0.0); 2];
        let mut edge_ll = vec![LonLatDegrees::new(0.0, 0.0); 2];
        let mut voe = vec![[0usize, 0]; 2];
        let mut coe = vec![[0usize, 0]; 2];
        let mut seed: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next_f64 = || {
            seed ^= seed >> 12;
            seed ^= seed << 25;
            seed ^= seed >> 27;
            let bits = seed.wrapping_mul(0x2545_f491_4f6c_dd1d);
            (bits >> 11) as f64 / ((1u64 << 53) as f64)
        };
        for _ in 0..200 {
            let lon0 = -180.0 + 360.0 * next_f64();
            let lat0 = -89.95 + 179.9 * next_f64();
            let lon1 = lon0 + (next_f64() - 0.5) * 0.5;
            let lat1 = (lat0 + (next_f64() - 0.5) * 0.5).clamp(-89.98, 89.98);
            let clon0 = 0.5 * (lon0 + lon1) + (next_f64() - 0.5) * 0.2;
            let clat0 = (0.5 * (lat0 + lat1) + (next_f64() - 0.5) * 0.2).clamp(-89.98, 89.98);
            let clon1 = clon0 + 0.1;
            let clat1 = (clat0 - 0.1).clamp(-89.98, 89.98);
            let v0 = vertex_ll.len();
            vertex_ll.push(LonLatDegrees::new(lon0, lat0));
            vertex_ll.push(LonLatDegrees::new(lon1, lat1));
            let c0 = cell_ll.len();
            cell_ll.push(LonLatDegrees::new(clon0, clat0));
            cell_ll.push(LonLatDegrees::new(clon1, clat1));
            let eid = edge_ll.len();
            edge_ll.push(LonLatDegrees::new(0.5 * (lon0 + lon1), 0.5 * (lat0 + lat1)));
            voe.push([v0, v0 + 1]);
            coe.push([c0, c0 + 1]);
            let _ = eid;
        }
        // Include near-meridional and near-polar edges explicitly.
        for (lon0, lat0, lon1, lat1) in [
            (10.0, 20.0, 10.0, 20.5),
            (10.0, 20.5, 10.0, 20.0),
            (-179.9, 89.92, 0.1, 89.96),
            (45.0, -89.93, 45.05, -89.91),
        ] {
            let v0 = vertex_ll.len();
            vertex_ll.push(LonLatDegrees::new(lon0, lat0));
            vertex_ll.push(LonLatDegrees::new(lon1, lat1));
            let c0 = cell_ll.len();
            cell_ll.push(LonLatDegrees::new(lon0 - 0.05, lat0));
            cell_ll.push(LonLatDegrees::new(lon0 + 0.05, lat0));
            edge_ll.push(LonLatDegrees::new(0.5 * (lon0 + lon1), 0.5 * (lat0 + lat1)));
            voe.push([v0, v0 + 1]);
            coe.push([c0, c0 + 1]);
        }
        let to_xyz = |s: &[LonLatDegrees]| {
            s.iter()
                .copied()
                .map(lonlat_degrees_to_unit_xyz)
                .collect::<Vec<_>>()
        };
        let verts = to_xyz(&vertex_ll);
        let cells = to_xyz(&cell_ll);
        let edges = to_xyz(&edge_ll);
        let out = edge_distance_angle_from_lonlat_one_based(
            &verts, &cells, &edges, &voe, &coe, &vertex_ll, &edge_ll,
        )
        .unwrap();
        for eid in 2..voe.len() {
            let [v0, v1] = voe[eid];
            let [c0, c1] = coe[eid];
            let dv = arc_length_unit_sphere(verts[v0], verts[v1]);
            let dc = arc_length_unit_sphere(cells[c0], cells[c1]);
            let mut angle = ((deg_to_rad(vertex_ll[v1].lat_degrees)
                - deg_to_rad(vertex_ll[v0].lat_degrees))
                / dv)
                .clamp(-1.0, 1.0)
                .acos();
            let lon_n = deg_to_rad(edge_ll[eid].lon_degrees);
            let lat_n = deg_to_rad(edge_ll[eid].lat_degrees + 0.05);
            let north = CartesianPoint::new(
                lat_n.cos() * lon_n.cos(),
                lat_n.cos() * lon_n.sin(),
                lat_n.sin(),
            );
            let mut s = plane_angle_signed(edges[eid], north, verts[v1], edges[eid]).unwrap();
            s = if s.abs() > 1.0e-14 { s / s.abs() } else { 1.0 };
            angle *= s;
            if angle > std::f64::consts::PI {
                angle -= 2.0 * std::f64::consts::PI;
            }
            if angle < -std::f64::consts::PI {
                angle += 2.0 * std::f64::consts::PI;
            }
            assert_eq!(out.dc_edge[eid].to_bits(), dc.to_bits());
            assert_eq!(out.dv_edge[eid].to_bits(), dv.to_bits());
            assert_eq!(out.angle_edge[eid].to_bits(), angle.to_bits());
        }

        let prep_cells = crate::prepare_arc_points(&cells);
        let to_i32 = |v: usize| if v == 0 { 0 } else { (v - 1) as i32 };
        let voe_i32: Vec<[i32; 2]> = voe.iter().map(|r| r.map(to_i32)).collect();
        let coe_i32: Vec<[i32; 2]> = coe.iter().map(|r| r.map(to_i32)).collect();
        for trim in [0usize, 1] {
            let ref_i32 = edge_distance_angle_from_lonlat_i32_one_based(
                &verts,
                &cells,
                &edges,
                &voe_i32[trim..],
                &coe_i32[trim..],
                &vertex_ll,
                &edge_ll,
                trim,
            )
            .unwrap();
            let dc = edge_dc_with_prepared_cells_i32_one_based(&prep_cells, &coe_i32[trim..], trim)
                .unwrap();
            let (dv, ang) = edge_dv_angle_from_lonlat_i32_one_based(
                &verts,
                &edges,
                &voe_i32[trim..],
                &vertex_ll,
                &edge_ll,
                trim,
            )
            .unwrap();
            for i in 0..ref_i32.dc_edge.len() {
                assert_eq!(dc[i].to_bits(), ref_i32.dc_edge[i].to_bits());
                assert_eq!(dv[i].to_bits(), ref_i32.dv_edge[i].to_bits());
                assert_eq!(ang[i].to_bits(), ref_i32.angle_edge[i].to_bits());
            }
        }
    }
}
