use earthmesh_core::deg_to_rad;
use rayon::prelude::*;

use crate::coordinates::{cross, dot, magnitude, vector_between};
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
    let pi = std::f64::consts::PI;
    let vertex1 = *vertices.get(vertex_ids[0])?;
    let vertex2 = *vertices.get(vertex_ids[1])?;
    let cell1 = *cells.get(cell_ids[0])?;
    let cell2 = *cells.get(cell_ids[1])?;

    let dv = arc_length_unit_sphere(vertex1, vertex2);
    let dc = arc_length_unit_sphere(cell1, cell2);
    if dv == 0.0 || vertex_ids[0] >= vertices.len() || vertex_ids[1] >= vertices.len() {
        return None;
    }

    let mut angle = (deg_to_rad(lat_v1_deg) - deg_to_rad(lat_v0_deg)) / dv;
    angle = angle.clamp(-1.0, 1.0).acos();

    let edge_point = *edge_points.get(edge_id)?;
    let lon_north = deg_to_rad(lon_edge_deg);
    let lat_north = deg_to_rad(lat_edge_deg + 0.05);
    let north_point = CartesianPoint::new(
        lat_north.cos() * lon_north.cos(),
        lat_north.cos() * lon_north.sin(),
        lat_north.sin(),
    );
    let mut sign = plane_angle_signed(edge_point, north_point, vertex2, edge_point)?;
    if sign.abs() > 1.0e-14 {
        sign /= sign.abs();
    } else {
        sign = 1.0;
    }

    angle *= sign;
    if angle > pi {
        angle -= 2.0 * pi;
    }
    if angle < -pi {
        angle += 2.0 * pi;
    }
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
}
