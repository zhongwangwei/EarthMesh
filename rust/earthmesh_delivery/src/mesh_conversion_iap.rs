use std::io;

use earthmesh_mesh::{
    lonlat_degrees_to_unit_xyz, spherical_polygon_signed_area_unit, LonLatDegrees,
};

use crate::usize_to_i32;

pub fn derive_iap_w_to_m_one_based(
    canonical_vertices: usize,
    m_to_w_canonical: &[[usize; 3]],
    m_points_canonical: &[LonLatDegrees],
) -> io::Result<(Vec<Vec<i32>>, Vec<i32>)> {
    let mut incident = vec![Vec::<usize>::new(); canonical_vertices + 1];
    for triangle_id in 2..m_to_w_canonical.len() {
        for &vertex_id in &m_to_w_canonical[triangle_id] {
            if vertex_id == 0 || vertex_id > canonical_vertices {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "IAP-Ocean triangle {triangle_id} canonicals W point {vertex_id}, outside 1..={canonical_vertices}"
                    ),
                ));
            }
            incident[vertex_id].push(triangle_id);
        }
    }

    let maxnum = incident
        .iter()
        .take(canonical_vertices + 1)
        .skip(1)
        .map(Vec::len)
        .max()
        .unwrap_or(0)
        .max(7);
    let mut w_to_m = Vec::with_capacity(canonical_vertices);
    let mut n_w_to_m = Vec::with_capacity(canonical_vertices);
    for vertex_id in 1..=canonical_vertices {
        let sorted = sort_iap_incident_triangles(
            &incident[vertex_id],
            m_to_w_canonical,
            m_points_canonical,
        )?;
        n_w_to_m.push(i32::try_from(incident[vertex_id].len()).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "IAP-Ocean W point has too many incident triangles",
            )
        })?);
        let mut row = vec![1; maxnum];
        for (slot, triangle_id) in sorted.iter().copied().enumerate() {
            row[slot] = usize_to_i32("IAP-Ocean triangle id", triangle_id)?;
        }
        w_to_m.push(row);
    }
    Ok((w_to_m, n_w_to_m))
}

fn sort_iap_incident_triangles(
    incident: &[usize],
    m_to_w_canonical: &[[usize; 3]],
    m_points_canonical: &[LonLatDegrees],
) -> io::Result<Vec<usize>> {
    if incident.len() <= 1 {
        return Ok(incident.to_vec());
    }

    let mut neighbor_degree = vec![0; incident.len()];
    for (idx, &triangle_id) in incident.iter().enumerate() {
        for (other_idx, &other_triangle_id) in incident.iter().enumerate() {
            if idx == other_idx {
                continue;
            }
            if iap_triangles_are_neighbors(
                m_to_w_canonical[triangle_id],
                m_to_w_canonical[other_triangle_id],
            ) {
                neighbor_degree[idx] += 1;
            }
        }
    }

    let start_pos = neighbor_degree
        .iter()
        .position(|&degree| degree == 1)
        .unwrap_or(0);
    let mut used = vec![false; incident.len()];
    let mut ordered = Vec::with_capacity(incident.len());
    let mut ref_triangle = incident[start_pos];
    used[start_pos] = true;
    ordered.push(ref_triangle);

    while ordered.len() < incident.len() {
        let mut found_pos = None;
        for (idx, &candidate) in incident.iter().enumerate() {
            if used[idx] {
                continue;
            }
            if iap_triangles_are_neighbors(
                m_to_w_canonical[ref_triangle],
                m_to_w_canonical[candidate],
            ) {
                found_pos = Some(idx);
                break;
            }
        }
        if found_pos.is_none() {
            found_pos = used.iter().position(|is_used| !*is_used);
        }
        let Some(pos) = found_pos else {
            break;
        };
        ref_triangle = incident[pos];
        used[pos] = true;
        ordered.push(ref_triangle);
    }

    let polygon_xyz = ordered
        .iter()
        .map(|&triangle_id| {
            m_points_canonical
                .get(triangle_id)
                .copied()
                .map(lonlat_degrees_to_unit_xyz)
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "IAP-Ocean sorted triangle id missing M point",
                    )
                })
        })
        .collect::<io::Result<Vec<_>>>()?;
    if let Some(area) = spherical_polygon_signed_area_unit(&polygon_xyz) {
        if area < 0.0 {
            ordered.reverse();
        }
    }
    Ok(ordered)
}

fn iap_triangles_are_neighbors(a: [usize; 3], b: [usize; 3]) -> bool {
    let shared = a
        .iter()
        .filter(|&&vertex_id| b.contains(&vertex_id))
        .count();
    shared >= 2
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn derive_iap_w_to_m_keeps_uniform_ccw_winding_at_midlatitude_and_north_pole() {
        // 5 triangles meeting around vertex 1 at the North Pole (indices 2..=6 in canonical space),
        // ordered so the ring starts clockwise and must be reversed to CCW.
        let canonical_vertices = 6;
        let m_to_w_canonical = vec![
            [1, 1, 1],
            [1, 1, 1],
            [1, 2, 3],
            [1, 3, 4],
            [1, 4, 5],
            [1, 5, 6],
            [1, 6, 2],
        ];
        // North-pole pentagon corners walking CW (lon decreasing: 0 -> -72 -> -144 -> 144 -> 72)
        let mut m_points_canonical = vec![LonLatDegrees::new(0.0, 0.0); 7];
        for (slot, lon) in [0.0, -72.0, -144.0, 144.0, 72.0].into_iter().enumerate() {
            m_points_canonical[2 + slot] = LonLatDegrees::new(lon, 85.0);
        }

        let (w_to_m, n_w_to_m) =
            derive_iap_w_to_m_one_based(canonical_vertices, &m_to_w_canonical, &m_points_canonical)
                .expect("derive IAP North Pole ring");
        assert_eq!(n_w_to_m[0], 5);
        let ring = &w_to_m[0][..5];
        let ring_xyz = ring
            .iter()
            .map(|&id| lonlat_degrees_to_unit_xyz(m_points_canonical[id as usize]))
            .collect::<Vec<_>>();
        let signed = spherical_polygon_signed_area_unit(&ring_xyz).unwrap();
        assert!(
            signed > 0.0,
            "North Pole IAP-Ocean ring must be CCW (positive signed area), got {signed} for {ring:?}"
        );

        // Mid-latitude pentagon with same CW input order must also end CCW.
        let mut mid_points = vec![LonLatDegrees::new(0.0, 0.0); 7];
        for (slot, deg) in [0.0_f64, -72.0, -144.0, 144.0, 72.0]
            .into_iter()
            .enumerate()
        {
            let rad = deg.to_radians();
            mid_points[2 + slot] =
                LonLatDegrees::new(10.0 + 2.0 * rad.cos(), 20.0 + 2.0 * rad.sin());
        }
        let (mid_w_to_m, _) =
            derive_iap_w_to_m_one_based(canonical_vertices, &m_to_w_canonical, &mid_points)
                .expect("derive IAP mid-latitude ring");
        let mid_xyz = mid_w_to_m[0][..5]
            .iter()
            .map(|&id| lonlat_degrees_to_unit_xyz(mid_points[id as usize]))
            .collect::<Vec<_>>();
        let mid_signed = spherical_polygon_signed_area_unit(&mid_xyz).unwrap();
        assert!(
            mid_signed > 0.0,
            "mid-latitude IAP-Ocean ring must be CCW, got {mid_signed}"
        );
    }
}
