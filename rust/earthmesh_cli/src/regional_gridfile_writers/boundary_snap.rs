//! Geometry-guarded boundary node snapping for clipped regional TRI meshes.
//!
//! Aligns exterior boundary vertices of a clipped ocean/regional triangular
//! mesh onto the target [`GridRegion`] boundary (`Bbox`, `Circle`, or `Close`)
//! while preserving real interior coastlines (vertices farther than
//! `max_snap_fraction * local_h` from the region boundary are never moved),
//! preventing triangle inversion or quality collapse, and relaxing the
//! 1-ring interior neighbors of snapped boundary nodes.

use std::collections::{BTreeMap, BTreeSet};

use earthmesh_geometry::{GridRegion, LonLatPoint};

use crate::UnstructuredMesh;

/// Controls boundary node snapping and 1-ring interior relaxation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundarySnapOptions {
    /// Maximum snap distance as a fraction of the vertex's mean incident edge
    /// length. Vertices farther from the region boundary (such as interior
    /// coastlines inside a bounding box) are left untouched.
    pub max_snap_fraction: f64,
    /// For `GridRegion::Bbox`, distance threshold (fraction of `local_h`) to
    /// both a longitude wall and a latitude wall that snaps the vertex onto
    /// the exact box corner.
    pub corner_snap_fraction: f64,
    /// Minimum allowed triangle angle (degrees) after snapping (or no worse
    /// than original if already below).
    pub min_angle_deg: f64,
    /// Maximum allowed triangle angle (degrees) after snapping (or no worse
    /// than original if already above).
    pub max_angle_deg: f64,
    /// Number of Laplacian relaxation passes on 1-ring interior neighbors of
    /// snapped boundary vertices (boundary vertices remain pinned).
    pub interior_smooth_passes: usize,
}

impl BoundarySnapOptions {
    /// Build snap options strictly bounded inside an angle contract window.
    pub fn for_angle_window(min_angle_deg: f64, max_angle_deg: f64) -> Self {
        Self {
            min_angle_deg,
            max_angle_deg,
            ..Self::default()
        }
    }
}

impl Default for BoundarySnapOptions {
    fn default() -> Self {
        Self {
            max_snap_fraction: 0.75,
            corner_snap_fraction: 0.55,
            min_angle_deg: 25.0,
            max_angle_deg: 125.0,
            interior_smooth_passes: 3,
        }
    }
}

/// Summary statistics from [`snap_regional_tri_boundary_nodes`].
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct BoundarySnapReport {
    pub boundary_nodes: usize,
    pub snapped_nodes: usize,
    pub snapped_corners: usize,
    pub rejected_nodes: usize,
    pub smoothed_interior_nodes: usize,
}

#[inline]
fn local_xy(lon: f64, lat: f64, lon0: f64, lat0: f64, cos0: f64) -> (f64, f64) {
    ((lon - lon0) * cos0, lat - lat0)
}

#[inline]
fn signed_area(a: (f64, f64), b: (f64, f64), c: (f64, f64)) -> f64 {
    0.5 * ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0))
}

#[inline]
fn lonlat_unit(p: LonLatPoint) -> [f64; 3] {
    let lon = p.lon.to_radians();
    let lat = p.lat.to_radians();
    let cl = lat.cos();
    [cl * lon.cos(), cl * lon.sin(), lat.sin()]
}

/// Exact spherical triangle interior angle bounds (degrees) matching
/// `earthmesh_quality::audit_domain_publication`.
fn spherical_tri_angles_deg(pa: LonLatPoint, pb: LonLatPoint, pc: LonLatPoint) -> Option<(f64, f64)> {
    let pts = [lonlat_unit(pa), lonlat_unit(pb), lonlat_unit(pc)];
    let mut mn = f64::INFINITY;
    let mut mx = f64::NEG_INFINITY;
    for i in 0..3 {
        let p = pts[i];
        let q1 = pts[(i + 1) % 3];
        let q2 = pts[(i + 2) % 3];
        let d1 = q1[0] * p[0] + q1[1] * p[1] + q1[2] * p[2];
        let d2 = q2[0] * p[0] + q2[1] * p[1] + q2[2] * p[2];
        let u = [q1[0] - d1 * p[0], q1[1] - d1 * p[1], q1[2] - d1 * p[2]];
        let v = [q2[0] - d2 * p[0], q2[1] - d2 * p[1], q2[2] - d2 * p[2]];
        let nu = (u[0] * u[0] + u[1] * u[1] + u[2] * u[2]).sqrt();
        let nv = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        if nu <= 1e-15 || nv <= 1e-15 {
            return None;
        }
        let cos_a = ((u[0] * v[0] + u[1] * v[1] + u[2] * v[2]) / (nu * nv)).clamp(-1.0, 1.0);
        let ang = cos_a.acos().to_degrees();
        mn = mn.min(ang);
        mx = mx.max(ang);
    }
    Some((mn, mx))
}

fn project_to_region_boundary(
    p: LonLatPoint,
    region: &GridRegion,
    local_h: f64,
    corner_snap_fraction: f64,
) -> Option<(LonLatPoint, f64, bool)> {
    match region {
        GridRegion::Bbox {
            west,
            east,
            north,
            south,
        } => {
            let (s, n) = ((*south).min(*north), (*south).max(*north));
            let (w, e) = ((*west).min(*east), (*west).max(*east));
            let cos_lat = p.lat.to_radians().cos().max(1e-6);
            let dw = (p.lon - w).abs() * cos_lat;
            let de = (p.lon - e).abs() * cos_lat;
            let ds = (p.lat - s).abs();
            let dn = (p.lat - n).abs();
            let (lon_wall, d_lon) = if dw <= de { (w, dw) } else { (e, de) };
            let (lat_wall, d_lat) = if ds <= dn { (s, ds) } else { (n, dn) };
            let corner_thresh = corner_snap_fraction * local_h;
            if d_lon <= corner_thresh && d_lat <= corner_thresh {
                let target = LonLatPoint {
                    lon: lon_wall,
                    lat: lat_wall,
                };
                let dist = d_lon.hypot(d_lat);
                return Some((target, dist, true));
            }
            if d_lon <= d_lat {
                let target = LonLatPoint {
                    lon: lon_wall,
                    lat: p.lat.clamp(s, n),
                };
                let dist = ((target.lon - p.lon) * cos_lat).hypot(target.lat - p.lat);
                Some((target, dist, false))
            } else {
                let target = LonLatPoint {
                    lon: p.lon.clamp(w, e),
                    lat: lat_wall,
                };
                let dist = ((target.lon - p.lon) * cos_lat).hypot(target.lat - p.lat);
                Some((target, dist, false))
            }
        }
        GridRegion::Circle {
            lon: clon,
            lat: clat,
            radius_km,
        } => {
            let r_deg = radius_km / (earthmesh_geometry::EARTH_RADIUS_KM * std::f64::consts::PI / 180.0);
            let cos0 = clat.to_radians().cos().max(1e-6);
            let dx = (p.lon - *clon) * cos0;
            let dy = p.lat - *clat;
            let d = dx.hypot(dy);
            if d <= 1e-12 {
                return None;
            }
            // Great-circle radial projection onto exact radius_km.
            let lat1 = clat.to_radians();
            let lon1 = clon.to_radians();
            let lat2 = p.lat.to_radians();
            let lon2 = p.lon.to_radians();
            let dlon = lon2 - lon1;
            let y = dlon.sin() * lat2.cos();
            let x = lat1.cos() * lat2.sin() - lat1.sin() * lat2.cos() * dlon.cos();
            let bearing = y.atan2(x);
            let ang_dist = radius_km / earthmesh_geometry::EARTH_RADIUS_KM;
            let tlat = (lat1.sin() * ang_dist.cos() + lat1.cos() * ang_dist.sin() * bearing.cos())
                .clamp(-1.0, 1.0)
                .asin();
            let tlon = lon1
                + (bearing.sin() * ang_dist.sin() * lat1.cos())
                    .atan2(ang_dist.cos() - lat1.sin() * tlat.sin());
            let target = LonLatPoint {
                lon: tlon.to_degrees(),
                lat: tlat.to_degrees(),
            };
            let _ = r_deg;
            let dist = ((target.lon - p.lon) * cos0).hypot(target.lat - p.lat);
            Some((target, dist, false))
        }
        GridRegion::Close { points } => {
            if points.len() < 3 {
                return None;
            }
            let cos0 = p.lat.to_radians().cos().max(1e-6);
            let px = p.lon * cos0;
            let py = p.lat;
            let mut best_d2 = f64::INFINITY;
            let mut best_pt = p;
            let mut best_corner = false;
            for i in 0..points.len() {
                let a = points[i];
                let b = points[(i + 1) % points.len()];
                let ax = a.lon * cos0;
                let ay = a.lat;
                let bx = b.lon * cos0;
                let by = b.lat;
                let sx = bx - ax;
                let sy = by - ay;
                let len2 = sx * sx + sy * sy;
                let t = if len2 <= 1e-18 {
                    0.0
                } else {
                    (((px - ax) * sx + (py - ay) * sy) / len2).clamp(0.0, 1.0)
                };
                let cx = ax + t * sx;
                let cy = ay + t * sy;
                let d2 = (px - cx).powi(2) + (py - cy).powi(2);
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_pt = LonLatPoint {
                        lon: cx / cos0,
                        lat: cy,
                    };
                    best_corner = t <= 1e-6 || t >= 1.0 - 1e-6;
                }
            }
            if best_d2.is_finite() {
                Some((best_pt, best_d2.sqrt(), best_corner))
            } else {
                None
            }
        }
        GridRegion::Any(_) => None,
    }
}

/// Snap exterior boundary vertices of a clipped regional TRI mesh onto
/// `region`'s boundary while strictly guarding triangle orientation, angles,
/// and interior coastlines.
pub fn snap_regional_tri_boundary_nodes(
    mesh: &mut UnstructuredMesh,
    region: &GridRegion,
    options: BoundarySnapOptions,
) -> BoundarySnapReport {
    let mut report = BoundarySnapReport::default();
    if matches!(region, GridRegion::Any(_)) {
        return report;
    }
    let nw = mesh.w_points.len();
    let mut valid_tris: Vec<(usize, [usize; 3])> = Vec::new();
    let mut edge_counts: BTreeMap<(usize, usize), usize> = BTreeMap::new();
    let mut incident_tris: Vec<Vec<usize>> = vec![Vec::new(); nw];
    let mut neighbors: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); nw];

    for (t_idx, tri) in mesh.m_to_w.iter().enumerate() {
        if t_idx == 0 {
            continue;
        }
        let Ok(a) = usize::try_from(tri[0]) else {
            continue;
        };
        let Ok(b) = usize::try_from(tri[1]) else {
            continue;
        };
        let Ok(c) = usize::try_from(tri[2]) else {
            continue;
        };
        // Skip placeholder rows (1-based vertex ids start at 2 when slot 0/1 are reserved).
        if a == 0 || b == 0 || c == 0 || a >= nw || b >= nw || c >= nw {
            continue;
        }
        if a == b || b == c || c == a {
            continue;
        }
        let slot = valid_tris.len();
        valid_tris.push((t_idx, [a, b, c]));
        for &(u, v) in &[(a, b), (b, c), (c, a)] {
            let key = (u.min(v), u.max(v));
            *edge_counts.entry(key).or_insert(0) += 1;
            neighbors[u].insert(v);
            neighbors[v].insert(u);
        }
        incident_tris[a].push(slot);
        incident_tris[b].push(slot);
        incident_tris[c].push(slot);
    }
    if valid_tris.is_empty() {
        return report;
    }

    let mut boundary_set = BTreeSet::new();
    for (&(u, v), &cnt) in &edge_counts {
        if cnt == 1 {
            boundary_set.insert(u);
            boundary_set.insert(v);
        }
    }
    report.boundary_nodes = boundary_set.len();
    if boundary_set.is_empty() {
        return report;
    }

    let orig_w = mesh.w_points.clone();
    // Remember triangle orientation signs before snapping so both CCW and CW
    // meshes are guarded identically.
    let mut orig_signs = vec![0.0_f64; valid_tris.len()];
    let mut orig_areas = vec![0.0_f64; valid_tris.len()];
    let mut orig_angles = vec![(0.0_f64, 180.0_f64); valid_tris.len()];
    for (slot, &(_, [a, b, c])) in valid_tris.iter().enumerate() {
        let lat0 = (orig_w[a].lat + orig_w[b].lat + orig_w[c].lat) / 3.0;
        let lon0 = (orig_w[a].lon + orig_w[b].lon + orig_w[c].lon) / 3.0;
        let cos0 = lat0.to_radians().cos().max(1e-6);
        let pa = local_xy(orig_w[a].lon, orig_w[a].lat, lon0, lat0, cos0);
        let pb = local_xy(orig_w[b].lon, orig_w[b].lat, lon0, lat0, cos0);
        let pc = local_xy(orig_w[c].lon, orig_w[c].lat, lon0, lat0, cos0);
        let sa = signed_area(pa, pb, pc);
        orig_signs[slot] = if sa >= 0.0 { 1.0 } else { -1.0 };
        orig_areas[slot] = sa.abs();
        if let Some(ang) = spherical_tri_angles_deg(orig_w[a], orig_w[b], orig_w[c]) {
            orig_angles[slot] = ang;
        }
    }

    let check_vertex_move = |v: usize,
                             candidate: LonLatPoint,
                             current_w: &[LonLatPoint],
                             local_h: f64,
                             min_ang_cap: f64,
                             max_ang_cap: f64|
     -> bool {
        let cos_v = candidate.lat.to_radians().cos().max(1e-6);
        for &nb in &neighbors[v] {
            let d = ((current_w[nb].lon - candidate.lon) * cos_v)
                .hypot(current_w[nb].lat - candidate.lat);
            if d < 0.20 * local_h {
                return false;
            }
        }
        for &slot in &incident_tris[v] {
            let (_, [a, b, c]) = valid_tris[slot];
            let p_a = if a == v { candidate } else { current_w[a] };
            let p_b = if b == v { candidate } else { current_w[b] };
            let p_c = if c == v { candidate } else { current_w[c] };
            let lat0 = (p_a.lat + p_b.lat + p_c.lat) / 3.0;
            let lon0 = (p_a.lon + p_b.lon + p_c.lon) / 3.0;
            let cos0 = lat0.to_radians().cos().max(1e-6);
            let pa = local_xy(p_a.lon, p_a.lat, lon0, lat0, cos0);
            let pb = local_xy(p_b.lon, p_b.lat, lon0, lat0, cos0);
            let pc = local_xy(p_c.lon, p_c.lat, lon0, lat0, cos0);
            let sa = signed_area(pa, pb, pc) * orig_signs[slot];
            if sa < 0.15 * orig_areas[slot] {
                return false;
            }
            let Some((mn, mx)) = spherical_tri_angles_deg(p_a, p_b, p_c) else {
                return false;
            };
            let min_allowed = min_ang_cap.min(orig_angles[slot].0);
            let max_allowed = max_ang_cap.max(orig_angles[slot].1);
            if mn < min_allowed || mx > max_allowed {
                return false;
            }
        }
        true
    };

    let mut snapped_set = BTreeSet::new();
    let mut moved_set = BTreeSet::new();
    for &v in &boundary_set {
        if neighbors[v].is_empty() || incident_tris[v].is_empty() {
            continue;
        }
        let p = mesh.w_points[v];
        let cos_p = p.lat.to_radians().cos().max(1e-6);
        let local_h = neighbors[v]
            .iter()
            .map(|&nb| ((mesh.w_points[nb].lon - p.lon) * cos_p).hypot(mesh.w_points[nb].lat - p.lat))
            .sum::<f64>()
            / neighbors[v].len() as f64;
        if !local_h.is_finite() || local_h <= 1e-12 {
            continue;
        }
        let Some((target, dist, is_corner)) =
            project_to_region_boundary(p, region, local_h, options.corner_snap_fraction)
        else {
            continue;
        };
        if dist > options.max_snap_fraction * local_h {
            // Preserve interior coastlines far from the region boundary.
            continue;
        }
        if dist <= 1e-12 {
            continue;
        }
        let mut accepted = None;
        for &alpha in &[1.0_f64, 0.85, 0.7, 0.55, 0.4, 0.25, 0.1] {
            let cand = LonLatPoint {
                lon: p.lon + alpha * (target.lon - p.lon),
                lat: p.lat + alpha * (target.lat - p.lat),
            };
            if check_vertex_move(
                v,
                cand,
                &mesh.w_points,
                local_h,
                options.min_angle_deg,
                options.max_angle_deg,
            ) {
                accepted = Some((cand, alpha == 1.0 && is_corner));
                break;
            }
        }
        if let Some((cand, corner_ok)) = accepted {
            mesh.w_points[v] = cand;
            snapped_set.insert(v);
            moved_set.insert(v);
            report.snapped_nodes += 1;
            if corner_ok {
                report.snapped_corners += 1;
            }
        } else {
            report.rejected_nodes += 1;
        }
    }

    // 1-ring interior Laplacian relaxation keeping all boundary nodes pinned.
    if !snapped_set.is_empty() && options.interior_smooth_passes > 0 {
        let mut interior_ring = BTreeSet::new();
        for &v in &snapped_set {
            for &nb in &neighbors[v] {
                if !boundary_set.contains(&nb) {
                    interior_ring.insert(nb);
                }
            }
        }
        let mut smoothed = BTreeSet::new();
        for _ in 0..options.interior_smooth_passes {
            for &v in &interior_ring {
                let p = mesh.w_points[v];
                let n = neighbors[v].len() as f64;
                if n <= 0.0 {
                    continue;
                }
                let avg_lon = neighbors[v].iter().map(|&nb| mesh.w_points[nb].lon).sum::<f64>() / n;
                let avg_lat = neighbors[v].iter().map(|&nb| mesh.w_points[nb].lat).sum::<f64>() / n;
                let cand = LonLatPoint {
                    lon: p.lon + 0.5 * (avg_lon - p.lon),
                    lat: p.lat + 0.5 * (avg_lat - p.lat),
                };
                let cos_p = p.lat.to_radians().cos().max(1e-6);
                let local_h = neighbors[v]
                    .iter()
                    .map(|&nb| {
                        ((mesh.w_points[nb].lon - p.lon) * cos_p).hypot(mesh.w_points[nb].lat - p.lat)
                    })
                    .sum::<f64>()
                    / n;
                if check_vertex_move(
                    v,
                    cand,
                    &mesh.w_points,
                    local_h,
                    options.min_angle_deg.max(30.0),
                    options.max_angle_deg.min(115.0),
                ) {
                    mesh.w_points[v] = cand;
                    smoothed.insert(v);
                    moved_set.insert(v);
                }
            }
        }
        report.smoothed_interior_nodes = smoothed.len();
    }

    // Recompute triangle barycenters for every triangle touching a moved vertex.
    if !moved_set.is_empty() {
        let mut touched_tris = BTreeSet::new();
        for &v in &moved_set {
            for &slot in &incident_tris[v] {
                touched_tris.insert(slot);
            }
        }
        for slot in touched_tris {
            let (t_idx, [a, b, c]) = valid_tris[slot];
            if t_idx < mesh.m_points.len() {
                mesh.m_points[t_idx] = LonLatPoint {
                    lon: (mesh.w_points[a].lon + mesh.w_points[b].lon + mesh.w_points[c].lon) / 3.0,
                    lat: (mesh.w_points[a].lat + mesh.w_points[b].lat + mesh.w_points[c].lat) / 3.0,
                };
            }
        }
    }
    report
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_rect_mesh(nx: usize, ny: usize, x0: f64, x1: f64, y0: f64, y1: f64) -> UnstructuredMesh {
        // 1-based leading placeholder at index 0.
        let mut w_points = vec![LonLatPoint { lon: 0.0, lat: 0.0 }];
        for j in 0..ny {
            let lat = y0 + (y1 - y0) * j as f64 / (ny - 1) as f64;
            for i in 0..nx {
                let lon = x0 + (x1 - x0) * i as f64 / (nx - 1) as f64;
                w_points.push(LonLatPoint { lon, lat });
            }
        }
        let mut m_points = vec![LonLatPoint { lon: 0.0, lat: 0.0 }];
        let mut m_to_w = vec![[0i32; 3]];
        for j in 0..ny - 1 {
            for i in 0..nx - 1 {
                let a = 1 + j * nx + i;
                let b = a + 1;
                let c = a + nx;
                let d = c + 1;
                for [u, v, w] in [[a, b, d], [a, d, c]] {
                    m_to_w.push([u as i32, v as i32, w as i32]);
                    m_points.push(LonLatPoint {
                        lon: (w_points[u].lon + w_points[v].lon + w_points[w].lon) / 3.0,
                        lat: (w_points[u].lat + w_points[v].lat + w_points[w].lat) / 3.0,
                    });
                }
            }
        }
        let nw = w_points.len();
        UnstructuredMesh {
            m_points,
            w_points,
            m_to_w,
            w_to_m: vec![Vec::new(); nw],
            n_w_to_m: vec![0; nw],
        }
    }

    #[test]
    fn bbox_snap_aligns_outer_walls_and_corners_without_inversion() {
        let mut mesh = make_rect_mesh(5, 4, 0.05, 3.92, -0.95, 0.94);
        let region = GridRegion::Bbox {
            west: 0.0,
            east: 4.0,
            south: -1.0,
            north: 1.0,
        };
        let report = snap_regional_tri_boundary_nodes(&mut mesh, &region, BoundarySnapOptions::default());
        assert!(report.snapped_nodes >= 12, "{report:?}");
        assert_eq!(report.snapped_corners, 4, "{report:?}");
        assert_eq!(report.rejected_nodes, 0, "{report:?}");
        // Check exact corners exist.
        for &(lon, lat) in &[(0.0, -1.0), (4.0, -1.0), (0.0, 1.0), (4.0, 1.0)] {
            assert!(
                mesh.w_points
                    .iter()
                    .skip(1)
                    .any(|p| (p.lon - lon).abs() < 1e-9 && (p.lat - lat).abs() < 1e-9),
                "missing snapped corner ({lon}, {lat})"
            );
        }
        // Check all triangle areas stay strictly positive.
        for tri in mesh.m_to_w.iter().skip(1) {
            let [a, b, c] = tri.map(|i| mesh.w_points[i as usize]);
            assert!(signed_area((a.lon, a.lat), (b.lon, b.lat), (c.lon, c.lat)) > 0.0);
        }
    }

    #[test]
    fn bbox_snap_preserves_interior_coastline_far_from_walls() {
        // Place a mesh well inside a large bbox: no boundary node should move.
        let mut mesh = make_rect_mesh(5, 4, 110.0, 114.0, 18.0, 21.0);
        let before = mesh.w_points.clone();
        let region = GridRegion::Bbox {
            west: 105.0,
            east: 122.0,
            south: 10.0,
            north: 25.0,
        };
        let report = snap_regional_tri_boundary_nodes(&mut mesh, &region, BoundarySnapOptions::default());
        assert_eq!(report.snapped_nodes, 0);
        assert_eq!(mesh.w_points, before);
    }

    #[test]
    fn circle_and_close_snap_move_boundary_without_inversion() {
        let mut circle_mesh = make_rect_mesh(5, 5, -0.9, 0.9, -0.9, 0.9);
        let circle = GridRegion::Circle {
            lon: 0.0,
            lat: 0.0,
            radius_km: 140.0,
        };
        let rep_c = snap_regional_tri_boundary_nodes(
            &mut circle_mesh,
            &circle,
            BoundarySnapOptions::default(),
        );
        assert!(rep_c.snapped_nodes > 0, "{rep_c:?}");
        for tri in circle_mesh.m_to_w.iter().skip(1) {
            let [a, b, c] = tri.map(|i| circle_mesh.w_points[i as usize]);
            assert!(signed_area((a.lon, a.lat), (b.lon, b.lat), (c.lon, c.lat)) > 0.0);
        }

        let mut close_mesh = make_rect_mesh(5, 4, 0.05, 3.92, -0.95, 0.94);
        let close = GridRegion::Close {
            points: vec![
                LonLatPoint { lon: 0.0, lat: -1.0 },
                LonLatPoint { lon: 4.0, lat: -1.0 },
                LonLatPoint { lon: 4.0, lat: 1.0 },
                LonLatPoint { lon: 0.0, lat: 1.0 },
            ],
        };
        let rep_p = snap_regional_tri_boundary_nodes(
            &mut close_mesh,
            &close,
            BoundarySnapOptions::default(),
        );
        assert!(rep_p.snapped_nodes >= 12, "{rep_p:?}");
        for tri in close_mesh.m_to_w.iter().skip(1) {
            let [a, b, c] = tri.map(|i| close_mesh.w_points[i as usize]);
            assert!(signed_area((a.lon, a.lat), (b.lon, b.lat), (c.lon, c.lat)) > 0.0);
        }
    }
}
