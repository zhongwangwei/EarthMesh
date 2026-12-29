//! Geometry-guarded boundary node snapping for clipped regional TRI meshes.
//!
//! Aligns exterior boundary vertices of a clipped ocean/regional triangular
//! mesh onto the target [`GridRegion`] boundary (`Bbox`, `Circle`, or `Close`)
//! via alternating multi-pass snapping, unique corner pinning, boundary-strip
//! `2/4 -> 3/3` interior edge flips, tangential wall sliding, and 2-ring
//! interior relaxation while strictly preserving real interior coastlines
//! (vertices farther than `max_snap_fraction * local_h` from the region
//! boundary are never moved) and triangle angle/orientation contracts.

use std::collections::{BTreeMap, BTreeSet};

use earthmesh_delivery::unstructured_mesh_support::{
    mesh_canonical_id_for_row, mesh_m_has_two_placeholder_rows, mesh_row_for_canonical_id,
    mesh_w_has_two_placeholder_rows,
};
use earthmesh_geometry::{GridRegion, LonLatPoint};

use crate::UnstructuredMesh;

const MAX_OUTER_ROUNDS: usize = 12;
const WALL_WINDOW_START_ROUND: usize = 4;
const WALL_ALIGNED_FRACTION: f64 = 1.0e-6;
const WALL_ALIGNED_DEG: f64 = 1.0e-7;
const MIN_EDGE_FACTOR: f64 = 0.38;
const MIN_AREA_FACTOR: f64 = 0.36;

/// Controls boundary node snapping and interior relaxation.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BoundarySnapOptions {
    /// Maximum snap distance as a fraction of the vertex's mean incident edge
    /// length. Vertices farther from the region boundary (such as interior
    /// coastlines inside a bounding box) are left untouched.
    pub max_snap_fraction: f64,
    /// For `GridRegion::Bbox` and `GridRegion::Close`, distance threshold
    /// (fraction of `local_h`) used to assign a unique boundary vertex onto
    /// each geometric corner/vertex of the region boundary.
    pub corner_snap_fraction: f64,
    /// Minimum allowed triangle angle (degrees) for interior and non-snapped
    /// coastline triangles after snapping (or no worse than original).
    pub min_angle_deg: f64,
    /// Maximum allowed triangle angle (degrees) for interior and non-snapped
    /// coastline triangles after snapping (or no worse than original).
    pub max_angle_deg: f64,
    /// Minimum allowed triangle angle (degrees) for outer-wall-touching
    /// primal TRI cells during the second-stage right-triangle wall closure.
    pub wall_min_angle_deg: f64,
    /// Maximum allowed triangle angle (degrees) for outer-wall-touching
    /// primal TRI cells during the second-stage right-triangle wall closure.
    pub wall_max_angle_deg: f64,
    /// Number of relaxation passes on interior neighbors of eligible boundary
    /// vertices per outer round (boundary vertices remain pinned).
    pub interior_smooth_passes: usize,
}

impl BoundarySnapOptions {
    /// Build snap options keeping interior and real-coastline triangles inside
    /// `[min_angle_deg, max_angle_deg]`, while allowing snapped outer-wall
    /// primal TRI cells to terminate cleanly as right triangles in
    /// `[min(min_angle_deg, 28.0), max(max_angle_deg, 91.4)]`.
    pub fn for_angle_window(min_angle_deg: f64, max_angle_deg: f64) -> Self {
        Self {
            min_angle_deg,
            max_angle_deg,
            wall_min_angle_deg: min_angle_deg.min(28.0),
            wall_max_angle_deg: max_angle_deg.max(91.4),
            ..Self::default()
        }
    }
}

impl Default for BoundarySnapOptions {
    fn default() -> Self {
        Self {
            max_snap_fraction: 0.75,
            corner_snap_fraction: 0.72,
            min_angle_deg: 25.0,
            max_angle_deg: 125.0,
            wall_min_angle_deg: 25.0,
            wall_max_angle_deg: 125.0,
            interior_smooth_passes: 3,
        }
    }
}

/// Summary statistics from [`snap_regional_tri_boundary_nodes`].
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BoundarySnapReport {
    pub boundary_nodes: usize,
    pub snapped_nodes: usize,
    pub snapped_corners: usize,
    pub flipped_edges: usize,
    pub rejected_nodes: usize,
    pub smoothed_interior_nodes: usize,
    /// Zero-based outer-wall rows aligned with the requested boundary after all moves.
    pub snapped_wall_w_rows: Vec<usize>,
    /// Pairs of 0-based `m_to_w` row indices `(m_tb, m_tnb)` whose shared
    /// diagonal was flipped in Substep 4b.
    pub flipped_m_pairs: Vec<(usize, usize)>,
}

#[derive(Default)]
pub(crate) struct BoundarySnapOutcome {
    pub report: BoundarySnapReport,
    /// Original positions of moved vertices and recomputed centers for parent checks.
    pub original_w_sites: Vec<(usize, LonLatPoint)>,
    pub original_m_sites: Vec<(usize, LonLatPoint)>,
}

impl BoundarySnapOutcome {
    pub fn geometry_changed(&self) -> bool {
        !self.original_w_sites.is_empty()
            || !self.original_m_sites.is_empty()
            || self.report.flipped_edges > 0
    }
}

#[derive(Clone, Copy, Debug)]
struct MeshIndexing {
    has_populated_w_to_m: bool,
    m_two_placeholders: bool,
    w_two_placeholders: bool,
    first_m_row: usize,
    first_w_row: usize,
    w_rows: usize,
}

impl MeshIndexing {
    fn detect(mesh: &UnstructuredMesh) -> Self {
        let has_populated_w_to_m = mesh.w_to_m.iter().any(|row| !row.is_empty());
        let w_rows = mesh.w_points.len();
        if has_populated_w_to_m {
            let m_two = mesh_m_has_two_placeholder_rows(mesh);
            let w_two = mesh_w_has_two_placeholder_rows(mesh);
            let first_m = if m_two {
                2
            } else if mesh
                .m_to_w
                .first()
                .is_some_and(|tri| tri.iter().all(|&id| id == 0 || id == 1))
            {
                1
            } else {
                0
            };
            let first_w = if w_two {
                2
            } else if mesh.n_w_to_m.first().is_some_and(|&c| {
                c == 0 || (c == 1 && mesh.w_to_m.first().and_then(|r| r.first()) == Some(&1))
            }) && mesh
                .w_points
                .first()
                .is_some_and(|p| p.lon == 0.0 && p.lat == 0.0)
            {
                1
            } else {
                0
            };
            Self {
                has_populated_w_to_m: true,
                m_two_placeholders: m_two,
                w_two_placeholders: w_two,
                first_m_row: first_m,
                first_w_row: first_w,
                w_rows,
            }
        } else {
            Self {
                has_populated_w_to_m: false,
                m_two_placeholders: false,
                w_two_placeholders: false,
                first_m_row: 1,
                first_w_row: 1,
                w_rows,
            }
        }
    }

    #[inline]
    fn w_row_from_id(&self, w_id: i32) -> Option<usize> {
        let row = if self.has_populated_w_to_m {
            mesh_row_for_canonical_id(w_id, self.w_rows, self.w_two_placeholders)?
        } else {
            usize::try_from(w_id).ok()?
        };
        (row >= self.first_w_row && row < self.w_rows).then_some(row)
    }

    #[inline]
    fn w_id_from_row(&self, w_row: usize) -> Option<i32> {
        if self.has_populated_w_to_m {
            mesh_canonical_id_for_row(w_row, self.w_two_placeholders)
        } else {
            i32::try_from(w_row).ok()
        }
    }

    #[inline]
    fn m_id_from_row(&self, m_row: usize) -> Option<i32> {
        if self.has_populated_w_to_m {
            mesh_canonical_id_for_row(m_row, self.m_two_placeholders)
        } else {
            i32::try_from(m_row).ok()
        }
    }
}

#[inline]
fn normalize_lon_deg(lon: f64) -> f64 {
    let mut d = (lon + 180.0).rem_euclid(360.0) - 180.0;
    if d <= -180.0 {
        d += 360.0;
    }
    d
}

#[inline]
fn wrap_dlon_deg(lon: f64, ref_lon: f64) -> f64 {
    let mut d = (lon - ref_lon).rem_euclid(360.0);
    if d > 180.0 {
        d -= 360.0;
    }
    d
}

#[inline]
fn unit_xyz_to_lonlat(p: [f64; 3]) -> LonLatPoint {
    let n = (p[0] * p[0] + p[1] * p[1] + p[2] * p[2]).sqrt();
    if !n.is_finite() || n <= 1.0e-15 {
        return LonLatPoint { lon: 0.0, lat: 0.0 };
    }
    LonLatPoint {
        lon: normalize_lon_deg(p[1].atan2(p[0]).to_degrees()),
        lat: (p[2] / n).clamp(-1.0, 1.0).asin().to_degrees(),
    }
}

#[inline]
fn bbox_span_lon(west: f64, east: f64) -> f64 {
    if (east - west).abs() >= 360.0 - 1.0e-12 {
        360.0
    } else {
        (east - west).rem_euclid(360.0)
    }
}

#[inline]
fn clamp_lon_to_bbox(lon: f64, west: f64, span: f64) -> f64 {
    if span >= 360.0 {
        return normalize_lon_deg(lon);
    }
    let off = (lon - west).rem_euclid(360.0);
    if off <= span {
        normalize_lon_deg(lon)
    } else {
        let to_east = off - span;
        let to_west = 360.0 - off;
        if to_east <= to_west {
            normalize_lon_deg(west + span)
        } else {
            normalize_lon_deg(west)
        }
    }
}

#[inline]
fn unwrap_avg_lonlat(p: LonLatPoint, nbs: &BTreeSet<usize>, pts: &[LonLatPoint]) -> LonLatPoint {
    let cnt = nbs.len() as f64;
    if cnt <= 0.0 {
        return p;
    }
    let avg_dlon = nbs
        .iter()
        .map(|&nb| wrap_dlon_deg(pts[nb].lon, p.lon))
        .sum::<f64>()
        / cnt;
    let avg_lat = nbs.iter().map(|&nb| pts[nb].lat).sum::<f64>() / cnt;
    LonLatPoint {
        lon: normalize_lon_deg(p.lon + avg_dlon),
        lat: avg_lat,
    }
}

#[inline]
fn local_xy(lon: f64, lat: f64, lon0: f64, lat0: f64, cos0: f64) -> (f64, f64) {
    (wrap_dlon_deg(lon, lon0) * cos0, lat - lat0)
}

#[inline]
fn signed_area(a: (f64, f64), b: (f64, f64), c: (f64, f64)) -> f64 {
    0.5 * ((b.0 - a.0) * (c.1 - a.1) - (b.1 - a.1) * (c.0 - a.0))
}

#[inline]
fn local_dist(a: LonLatPoint, b: LonLatPoint) -> f64 {
    let cos0 = (0.5 * (a.lat + b.lat)).to_radians().cos().max(1.0e-6);
    (wrap_dlon_deg(b.lon, a.lon) * cos0).hypot(b.lat - a.lat)
}

fn segments_properly_intersect(
    a: LonLatPoint,
    b: LonLatPoint,
    c: LonLatPoint,
    d: LonLatPoint,
) -> bool {
    let cos0 = a.lat.to_radians().cos().max(1.0e-6);
    let pa = (0.0, 0.0);
    let pb = local_xy(b.lon, b.lat, a.lon, a.lat, cos0);
    let pc = local_xy(c.lon, c.lat, a.lon, a.lat, cos0);
    // Unwrap each segment together so an edge opposite a periodic seam stays short.
    let pd = (pc.0 + wrap_dlon_deg(d.lon, c.lon) * cos0, d.lat - a.lat);
    let o1 = signed_area(pa, pb, pc);
    let o2 = signed_area(pa, pb, pd);
    let o3 = signed_area(pc, pd, pa);
    let o4 = signed_area(pc, pd, pb);
    (o1 * o2 < -1.0e-18) && (o3 * o4 < -1.0e-18)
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
fn spherical_tri_angles_deg(
    pa: LonLatPoint,
    pb: LonLatPoint,
    pc: LonLatPoint,
) -> Option<(f64, f64)> {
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

fn tri_signed_area_local(pa: LonLatPoint, pb: LonLatPoint, pc: LonLatPoint) -> f64 {
    let lat0 = (pa.lat + pb.lat + pc.lat) / 3.0;
    let lon0 = pa.lon;
    let cos0 = lat0.to_radians().cos().max(1e-6);
    signed_area(
        local_xy(pa.lon, pa.lat, lon0, lat0, cos0),
        local_xy(pb.lon, pb.lat, lon0, lat0, cos0),
        local_xy(pc.lon, pc.lat, lon0, lat0, cos0),
    )
}

fn region_corners(region: &GridRegion) -> Vec<LonLatPoint> {
    match region {
        GridRegion::Bbox {
            west,
            east,
            north,
            south,
        } => {
            if bbox_span_lon(*west, *east) == 360.0 {
                return Vec::new();
            }
            let w = normalize_lon_deg(*west);
            let e = normalize_lon_deg(*east);
            let (s, n) = ((*south).min(*north), (*south).max(*north));
            vec![
                LonLatPoint { lon: w, lat: s },
                LonLatPoint { lon: e, lat: s },
                LonLatPoint { lon: e, lat: n },
                LonLatPoint { lon: w, lat: n },
            ]
        }
        GridRegion::Close { points } if points.len() >= 3 => {
            let mut ring = Vec::with_capacity(points.len());
            for (i, &p) in points.iter().enumerate() {
                if i > 0 && local_dist(p, points[i - 1]) <= 1.0e-12 {
                    continue;
                }
                if i + 1 == points.len() && !ring.is_empty() && local_dist(p, ring[0]) <= 1.0e-12 {
                    continue;
                }
                ring.push(p);
            }
            if ring.len() < 3 {
                return Vec::new();
            }
            // Pin only sharp corners (exterior turning angle > 20 deg) so dense
            // polyline curves are free to snap smoothly without over-pinning.
            let sharp_cos = 20.0_f64.to_radians().cos();
            let n = ring.len();
            let mut out = Vec::new();
            for i in 0..n {
                let prev = ring[(i + n - 1) % n];
                let cur = ring[i];
                let next = ring[(i + 1) % n];
                let cos_p = cur.lat.to_radians().cos().max(1.0e-6);
                let d1 = (wrap_dlon_deg(cur.lon, prev.lon) * cos_p, cur.lat - prev.lat);
                let d2 = (wrap_dlon_deg(next.lon, cur.lon) * cos_p, next.lat - cur.lat);
                let l1 = d1.0.hypot(d1.1);
                let l2 = d2.0.hypot(d2.1);
                if l1 > 1.0e-12 && l2 > 1.0e-12 {
                    let cos_turn = ((d1.0 * d2.0 + d1.1 * d2.1) / (l1 * l2)).clamp(-1.0, 1.0);
                    if cos_turn < sharp_cos {
                        out.push(cur);
                    }
                }
            }
            out
        }
        _ => Vec::new(),
    }
}

/// Project `p` strictly onto the nearest wall / edge / great-circle arc of
/// `region` without corner snapping.
fn project_to_region_wall(p: LonLatPoint, region: &GridRegion) -> Option<(LonLatPoint, f64)> {
    match region {
        GridRegion::Bbox {
            west,
            east,
            north,
            south,
        } => {
            let (s, n) = ((*south).min(*north), (*south).max(*north));
            let w = normalize_lon_deg(*west);
            let e = normalize_lon_deg(*east);
            let span = bbox_span_lon(*west, *east);
            let cos_lat = p.lat.to_radians().cos().max(1e-6);
            let dw = wrap_dlon_deg(p.lon, w).abs() * cos_lat;
            let de = wrap_dlon_deg(p.lon, e).abs() * cos_lat;
            let ds = (p.lat - s).abs();
            let dn = (p.lat - n).abs();
            let (lon_wall, d_lon) = if dw <= de { (w, dw) } else { (e, de) };
            let (lat_wall, d_lat) = if ds <= dn { (s, ds) } else { (n, dn) };
            if span < 360.0 && d_lon <= d_lat {
                let target = LonLatPoint {
                    lon: lon_wall,
                    lat: p.lat.clamp(s, n),
                };
                let dist = local_dist(p, target);
                Some((target, dist))
            } else {
                let target = LonLatPoint {
                    lon: clamp_lon_to_bbox(p.lon, w, span),
                    lat: lat_wall,
                };
                let dist = local_dist(p, target);
                Some((target, dist))
            }
        }
        GridRegion::Circle {
            lon: clon,
            lat: clat,
            radius_km,
        } => {
            // Singularity-free 3D unit-vector geodesic projection (exact at poles & dateline).
            let c = lonlat_unit(LonLatPoint {
                lon: *clon,
                lat: *clat,
            });
            let u = lonlat_unit(p);
            let dot_cu = c[0] * u[0] + c[1] * u[1] + c[2] * u[2];
            let perp = [
                u[0] - dot_cu * c[0],
                u[1] - dot_cu * c[1],
                u[2] - dot_cu * c[2],
            ];
            let pnorm = (perp[0] * perp[0] + perp[1] * perp[1] + perp[2] * perp[2]).sqrt();
            if !pnorm.is_finite() || pnorm <= 1.0e-12 {
                return None;
            }
            let r =
                (radius_km / earthmesh_geometry::EARTH_RADIUS_KM).clamp(0.0, std::f64::consts::PI);
            let (sr, cr) = r.sin_cos();
            let q = [
                cr * c[0] + sr * (perp[0] / pnorm),
                cr * c[1] + sr * (perp[1] / pnorm),
                cr * c[2] + sr * (perp[2] / pnorm),
            ];
            let target = unit_xyz_to_lonlat(q);
            // acos(dot(u, q)) loses precision for vertices already on the wall.
            let dist = (pnorm.atan2(dot_cu) - r).abs().to_degrees();
            Some((target, dist))
        }
        GridRegion::Close { points } => {
            if points.len() < 3 {
                return None;
            }
            let cos0 = p.lat.to_radians().cos().max(1e-6);
            let mut best_d2 = f64::INFINITY;
            let mut best_pt = p;
            for i in 0..points.len() {
                let a = points[i];
                let b = points[(i + 1) % points.len()];
                let ax = wrap_dlon_deg(a.lon, p.lon) * cos0;
                let ay = a.lat - p.lat;
                let bx = wrap_dlon_deg(b.lon, p.lon) * cos0;
                let by = b.lat - p.lat;
                let sx = bx - ax;
                let sy = by - ay;
                let len2 = sx * sx + sy * sy;
                let t = if len2 <= 1e-18 {
                    0.0
                } else {
                    ((-ax * sx - ay * sy) / len2).clamp(0.0, 1.0)
                };
                let cx = ax + t * sx;
                let cy = ay + t * sy;
                let d2 = cx * cx + cy * cy;
                if d2 < best_d2 {
                    best_d2 = d2;
                    best_pt = LonLatPoint {
                        lon: normalize_lon_deg(p.lon + cx / cos0),
                        lat: p.lat + cy,
                    };
                }
            }
            best_d2.is_finite().then_some((best_pt, best_d2.sqrt()))
        }
        GridRegion::Any(_) => None,
    }
}

/// Slide a point already lying on a wall toward `desired` while staying
/// strictly on that exact wall / segment / circle arc.
fn project_slide_on_wall(
    current: LonLatPoint,
    desired: LonLatPoint,
    region: &GridRegion,
) -> Option<LonLatPoint> {
    match region {
        GridRegion::Bbox {
            west,
            east,
            north,
            south,
        } => {
            let (s, n) = ((*south).min(*north), (*south).max(*north));
            let w = normalize_lon_deg(*west);
            let e = normalize_lon_deg(*east);
            let span = bbox_span_lon(*west, *east);
            let tol = 1.0e-8;
            if span < 360.0 && wrap_dlon_deg(current.lon, w).abs() <= tol {
                Some(LonLatPoint {
                    lon: w,
                    lat: desired.lat.clamp(s, n),
                })
            } else if span < 360.0 && wrap_dlon_deg(current.lon, e).abs() <= tol {
                Some(LonLatPoint {
                    lon: e,
                    lat: desired.lat.clamp(s, n),
                })
            } else if (current.lat - s).abs() <= tol {
                Some(LonLatPoint {
                    lon: clamp_lon_to_bbox(desired.lon, w, span),
                    lat: s,
                })
            } else if (current.lat - n).abs() <= tol {
                Some(LonLatPoint {
                    lon: clamp_lon_to_bbox(desired.lon, w, span),
                    lat: n,
                })
            } else {
                None
            }
        }
        GridRegion::Circle { .. } => project_to_region_wall(desired, region).map(|(pt, _)| pt),
        GridRegion::Close { points } => {
            if points.len() < 3 {
                return None;
            }
            let cos0 = current.lat.to_radians().cos().max(1e-6);
            let dx = wrap_dlon_deg(desired.lon, current.lon) * cos0;
            let dy = desired.lat - current.lat;
            let mut best_seg_d2 = f64::INFINITY;
            let mut best_pt = None;
            for i in 0..points.len() {
                let a = points[i];
                let b = points[(i + 1) % points.len()];
                let ax = wrap_dlon_deg(a.lon, current.lon) * cos0;
                let ay = a.lat - current.lat;
                let bx = wrap_dlon_deg(b.lon, current.lon) * cos0;
                let by = b.lat - current.lat;
                let sx = bx - ax;
                let sy = by - ay;
                let len2 = sx * sx + sy * sy;
                if len2 <= 1e-18 {
                    continue;
                }
                let tc = ((-ax * sx - ay * sy) / len2).clamp(0.0, 1.0);
                let cx = ax + tc * sx;
                let cy = ay + tc * sy;
                let seg_d2 = cx * cx + cy * cy;
                if seg_d2 < best_seg_d2 {
                    best_seg_d2 = seg_d2;
                    let td = (((dx - ax) * sx + (dy - ay) * sy) / len2).clamp(0.0, 1.0);
                    best_pt = Some(LonLatPoint {
                        lon: normalize_lon_deg(current.lon + (ax + td * sx) / cos0),
                        lat: current.lat + (ay + td * sy),
                    });
                }
            }
            (best_seg_d2 <= 1.0e-12).then_some(best_pt).flatten()
        }
        GridRegion::Any(_) => None,
    }
}

fn wall_tolerance(local_h: f64) -> f64 {
    WALL_ALIGNED_DEG.min(WALL_ALIGNED_FRACTION * local_h)
}

fn compute_local_h(w_points: &[LonLatPoint], neighbors: &[BTreeSet<usize>], v: usize) -> f64 {
    if neighbors[v].is_empty() {
        return 0.0;
    }
    let p = w_points[v];
    neighbors[v]
        .iter()
        .map(|&nb| local_dist(p, w_points[nb]))
        .sum::<f64>()
        / neighbors[v].len() as f64
}

fn angle_margin(mn: f64, mx: f64, lo: f64, hi: f64) -> f64 {
    (mn - lo).min(hi - mx)
}

fn update_neighbors_from_tris(
    valid_tris: &[(usize, [usize; 3])],
    incident_tris: &[Vec<usize>],
    neighbors: &mut [BTreeSet<usize>],
    verts: &[usize],
) {
    for &v in verts {
        neighbors[v].clear();
        for &slot in &incident_tris[v] {
            for &u in &valid_tris[slot].1 {
                if u != v {
                    neighbors[v].insert(u);
                }
            }
        }
    }
}

/// Assign each region corner (for `Bbox` and `Close`) uniquely to the best
/// eligible boundary vertex within `max_corner_dist`, preferring convex
/// boundary-loop turns (lower incident triangle degree, sharper boundary turn)
/// so an adjacent wall node never traps a true outer corner vertex behind it.
fn assign_pinned_corners(
    w_points: &[LonLatPoint],
    eligible_nodes: &BTreeSet<usize>,
    boundary_set: &BTreeSet<usize>,
    neighbors: &[BTreeSet<usize>],
    incident_tris: &[Vec<usize>],
    init_local_h: &[f64],
    region: &GridRegion,
    options: BoundarySnapOptions,
) -> BTreeMap<usize, LonLatPoint> {
    let corners = region_corners(region);
    let mut pairs: Vec<(usize, f64, usize, usize, LonLatPoint)> = Vec::new();
    let max_frac = options.corner_snap_fraction;
    for (ci, &corner) in corners.iter().enumerate() {
        for &v in eligible_nodes {
            let lh = init_local_h[v];
            if !lh.is_finite() || lh <= 1.0e-12 {
                continue;
            }
            let d = local_dist(w_points[v], corner);
            if d > max_frac * lh {
                continue;
            }
            // Prefer true corner vertices (`deg_tris == 2`) and sharp boundary-loop turns
            // over collinear `deg_tris >= 3` wall nodes sitting slightly closer to the corner.
            let b_nbs: Vec<usize> = neighbors[v]
                .iter()
                .copied()
                .filter(|nb| boundary_set.contains(nb))
                .collect();
            let turn_cos = if b_nbs.len() == 2 {
                let p = w_points[v];
                let cos_p = p.lat.to_radians().cos().max(1.0e-6);
                let u1 = (
                    wrap_dlon_deg(w_points[b_nbs[0]].lon, p.lon) * cos_p,
                    w_points[b_nbs[0]].lat - p.lat,
                );
                let u2 = (
                    wrap_dlon_deg(w_points[b_nbs[1]].lon, p.lon) * cos_p,
                    w_points[b_nbs[1]].lat - p.lat,
                );
                let n1 = u1.0.hypot(u1.1);
                let n2 = u2.0.hypot(u2.1);
                if n1 > 1.0e-12 && n2 > 1.0e-12 {
                    ((u1.0 * u2.0 + u1.1 * u2.1) / (n1 * n2)).clamp(-1.0, 1.0)
                } else {
                    -1.0
                }
            } else {
                -1.0
            };
            // Rank bucket 0: clearly convex corner turn (angle < 135 deg) with deg_tris <= 2;
            // bucket 1: deg_tris <= 2; bucket 2: everything else.
            let rank = if incident_tris[v].len() <= 2 && turn_cos > -0.70 {
                0
            } else if incident_tris[v].len() <= 2 {
                1
            } else {
                2
            };
            let score = d - 0.12 * lh * turn_cos.max(-0.5);
            pairs.push((rank, score, ci, v, corner));
        }
    }
    pairs.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| a.1.total_cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
            .then_with(|| a.3.cmp(&b.3))
    });
    let mut used_corners = BTreeSet::new();
    let mut pinned = BTreeMap::new();
    for (_rank, _score, ci, v, corner) in pairs {
        if used_corners.contains(&ci) || pinned.contains_key(&v) {
            continue;
        }
        used_corners.insert(ci);
        pinned.insert(v, corner);
    }
    pinned
}

fn target_for_node(
    p: LonLatPoint,
    v: usize,
    pinned_corners: &BTreeMap<usize, LonLatPoint>,
    region: &GridRegion,
) -> Option<(LonLatPoint, f64, bool)> {
    if let Some(&corner) = pinned_corners.get(&v) {
        return Some((corner, local_dist(p, corner), true));
    }
    project_to_region_wall(p, region).map(|(pt, d)| (pt, d, false))
}

#[inline]
fn slot_angle_window(
    tri: [usize; 3],
    on_wall: &[bool],
    use_wall_window: bool,
    min_ang_cap: f64,
    max_ang_cap: f64,
    wall_min_ang_cap: f64,
    wall_max_ang_cap: f64,
) -> (f64, f64) {
    if use_wall_window && tri.iter().any(|&v| on_wall[v]) {
        (wall_min_ang_cap, wall_max_ang_cap)
    } else {
        (min_ang_cap, max_ang_cap)
    }
}

#[allow(clippy::too_many_arguments)]
fn check_vertex_move(
    v: usize,
    candidate: LonLatPoint,
    current_w: &[LonLatPoint],
    neighbors: &[BTreeSet<usize>],
    incident_tris: &[Vec<usize>],
    valid_tris: &[(usize, [usize; 3])],
    boundary_edges: &[(usize, usize)],
    orig_signs: &[f64],
    orig_areas: &[f64],
    orig_angles: &[(f64, f64)],
    on_wall: &[bool],
    use_wall_window: bool,
    local_h: f64,
    min_ang_cap: f64,
    max_ang_cap: f64,
    wall_min_ang_cap: f64,
    wall_max_ang_cap: f64,
) -> bool {
    let cos_v = candidate.lat.to_radians().cos().max(1e-6);
    for &nb in &neighbors[v] {
        let d = (wrap_dlon_deg(current_w[nb].lon, candidate.lon) * cos_v)
            .hypot(current_w[nb].lat - candidate.lat);
        if d < MIN_EDGE_FACTOR * local_h {
            return false;
        }
    }
    for &slot in &incident_tris[v] {
        let (_, [a, b, c]) = valid_tris[slot];
        let p_a = if a == v { candidate } else { current_w[a] };
        let p_b = if b == v { candidate } else { current_w[b] };
        let p_c = if c == v { candidate } else { current_w[c] };
        let sa = tri_signed_area_local(p_a, p_b, p_c) * orig_signs[slot];
        if sa < MIN_AREA_FACTOR * orig_areas[slot] {
            return false;
        }
        let Some((mn, mx)) = spherical_tri_angles_deg(p_a, p_b, p_c) else {
            return false;
        };
        let (slot_lo, slot_hi) = slot_angle_window(
            valid_tris[slot].1,
            on_wall,
            use_wall_window,
            min_ang_cap,
            max_ang_cap,
            wall_min_ang_cap,
            wall_max_ang_cap,
        );
        let min_allowed = slot_lo.min(orig_angles[slot].0);
        let max_allowed = slot_hi.max(orig_angles[slot].1);
        if mn < min_allowed || mx > max_allowed {
            return false;
        }
    }
    boundary_move_is_clear(v, candidate, current_w, boundary_edges)
}

fn boundary_move_is_clear(
    v: usize,
    candidate: LonLatPoint,
    current_w: &[LonLatPoint],
    boundary_edges: &[(usize, usize)],
) -> bool {
    for &(bu, bv) in boundary_edges {
        let nb_b = if bu == v {
            bv
        } else if bv == v {
            bu
        } else {
            continue;
        };
        for &(e0, e1) in boundary_edges {
            if e0 == v || e1 == v || e0 == nb_b || e1 == nb_b {
                continue;
            }
            if segments_properly_intersect(candidate, current_w[nb_b], current_w[e0], current_w[e1])
            {
                return false;
            }
        }
    }
    true
}

#[allow(clippy::too_many_arguments)]
fn min_incident_margin(
    w_points: &[LonLatPoint],
    incident: &[usize],
    valid_tris: &[(usize, [usize; 3])],
    on_wall: &[bool],
    use_wall_window: bool,
    lo: f64,
    hi: f64,
    wall_lo: f64,
    wall_hi: f64,
) -> Option<f64> {
    let mut worst = f64::INFINITY;
    for &slot in incident {
        let (_, [a, b, c]) = valid_tris[slot];
        let (mn, mx) = spherical_tri_angles_deg(w_points[a], w_points[b], w_points[c])?;
        let (slo, shi) = slot_angle_window(
            valid_tris[slot].1,
            on_wall,
            use_wall_window,
            lo,
            hi,
            wall_lo,
            wall_hi,
        );
        worst = worst.min(angle_margin(mn, mx, slo, shi));
    }
    Some(worst)
}

/// Try moving an interior vertex toward its neighbor centroid (and gently away
/// from the worst obtuse / toward the worst sharp incident triangle angle) to
/// maximize the minimum incident angle margin inside the triangle's active window.
#[allow(clippy::too_many_arguments)]
fn try_relax_interior_vertex(
    v: usize,
    current_w: &mut [LonLatPoint],
    neighbors: &[BTreeSet<usize>],
    incident_tris: &[Vec<usize>],
    valid_tris: &[(usize, [usize; 3])],
    boundary_edges: &[(usize, usize)],
    orig_signs: &[f64],
    orig_areas: &[f64],
    orig_angles: &[(f64, f64)],
    on_wall: &[bool],
    use_wall_window: bool,
    min_ang_cap: f64,
    max_ang_cap: f64,
    wall_min_ang_cap: f64,
    wall_max_ang_cap: f64,
    allow_margin_decrease: bool,
) -> bool {
    if neighbors[v].is_empty() || incident_tris[v].is_empty() {
        return false;
    }
    let p = current_w[v];
    let local_h = compute_local_h(current_w, neighbors, v);
    if !local_h.is_finite() || local_h <= 1.0e-12 {
        return false;
    }
    let orig_margin = min_incident_margin(
        current_w,
        &incident_tris[v],
        valid_tris,
        on_wall,
        use_wall_window,
        min_ang_cap,
        max_ang_cap,
        wall_min_ang_cap,
        wall_max_ang_cap,
    )
    .unwrap_or(-180.0);
    let avg = unwrap_avg_lonlat(p, &neighbors[v], current_w);
    let avg_dlon = wrap_dlon_deg(avg.lon, p.lon);
    let avg_lat = avg.lat;

    let mut best_cand: Option<LonLatPoint> = None;
    let mut best_margin = if allow_margin_decrease {
        f64::NEG_INFINITY
    } else {
        orig_margin + 1.0e-5
    };

    for &alpha in &[0.65_f64, 0.45, 0.25, 0.12] {
        let cand = LonLatPoint {
            lon: normalize_lon_deg(p.lon + alpha * avg_dlon),
            lat: p.lat + alpha * (avg_lat - p.lat),
        };
        if !check_vertex_move(
            v,
            cand,
            current_w,
            neighbors,
            incident_tris,
            valid_tris,
            boundary_edges,
            orig_signs,
            orig_areas,
            orig_angles,
            on_wall,
            use_wall_window,
            local_h,
            min_ang_cap,
            max_ang_cap,
            wall_min_ang_cap,
            wall_max_ang_cap,
        ) {
            continue;
        }
        let prev = current_w[v];
        current_w[v] = cand;
        let m_opt = min_incident_margin(
            current_w,
            &incident_tris[v],
            valid_tris,
            on_wall,
            use_wall_window,
            min_ang_cap,
            max_ang_cap,
            wall_min_ang_cap,
            wall_max_ang_cap,
        );
        current_w[v] = prev;
        if let Some(m) = m_opt {
            if allow_margin_decrease {
                if alpha == 0.65 || m > best_margin {
                    best_margin = m;
                    best_cand = Some(cand);
                    break;
                }
            } else if m > best_margin {
                best_margin = m;
                best_cand = Some(cand);
            }
        }
    }

    if best_cand.is_none() && !allow_margin_decrease {
        // Angle-bisector push on the single worst incident triangle.
        let mut worst_slot = None;
        let mut worst_m = f64::INFINITY;
        let mut push_dir = (0.0_f64, 0.0_f64);
        for &slot in &incident_tris[v] {
            let (_, [a, b, c]) = valid_tris[slot];
            let Some((mn, mx)) = spherical_tri_angles_deg(current_w[a], current_w[b], current_w[c])
            else {
                continue;
            };
            let (slo, shi) = slot_angle_window(
                valid_tris[slot].1,
                on_wall,
                use_wall_window,
                min_ang_cap,
                max_ang_cap,
                wall_min_ang_cap,
                wall_max_ang_cap,
            );
            let m = angle_margin(mn, mx, slo, shi);
            if m < worst_m {
                worst_m = m;
                worst_slot = Some(slot);
                let (o1, o2) = if a == v {
                    (b, c)
                } else if b == v {
                    (c, a)
                } else {
                    (a, b)
                };
                let mid_lon = normalize_lon_deg(
                    current_w[o1].lon + 0.5 * wrap_dlon_deg(current_w[o2].lon, current_w[o1].lon),
                );
                let mid_lat = 0.5 * (current_w[o1].lat + current_w[o2].lat);
                let sign = if mx > shi - 1.5 { -1.0 } else { 1.0 };
                push_dir = (
                    sign * wrap_dlon_deg(mid_lon, p.lon),
                    sign * (mid_lat - p.lat),
                );
            }
        }
        if worst_slot.is_some() && push_dir.0.hypot(push_dir.1) > 1.0e-12 {
            for &alpha in &[0.35_f64, 0.18, 0.09] {
                let cand = LonLatPoint {
                    lon: normalize_lon_deg(p.lon + alpha * push_dir.0),
                    lat: p.lat + alpha * push_dir.1,
                };
                if !check_vertex_move(
                    v,
                    cand,
                    current_w,
                    neighbors,
                    incident_tris,
                    valid_tris,
                    boundary_edges,
                    orig_signs,
                    orig_areas,
                    orig_angles,
                    on_wall,
                    use_wall_window,
                    local_h,
                    min_ang_cap,
                    max_ang_cap,
                    wall_min_ang_cap,
                    wall_max_ang_cap,
                ) {
                    continue;
                }
                let prev = current_w[v];
                current_w[v] = cand;
                let m_opt = min_incident_margin(
                    current_w,
                    &incident_tris[v],
                    valid_tris,
                    on_wall,
                    use_wall_window,
                    min_ang_cap,
                    max_ang_cap,
                    wall_min_ang_cap,
                    wall_max_ang_cap,
                );
                current_w[v] = prev;
                if let Some(m) = m_opt {
                    if m > best_margin {
                        best_margin = m;
                        best_cand = Some(cand);
                    }
                }
            }
        }
    }

    if let Some(cand) = best_cand {
        current_w[v] = cand;
        true
    } else {
        false
    }
}

/// Try a single tangential slide along the exact wall/arc for a boundary node
/// already lying on the wall, accepting strictly margin-improving moves.
#[allow(clippy::too_many_arguments)]
fn try_tangential_wall_slide(
    v: usize,
    current_w: &mut [LonLatPoint],
    region: &GridRegion,
    neighbors: &[BTreeSet<usize>],
    incident_tris: &[Vec<usize>],
    valid_tris: &[(usize, [usize; 3])],
    boundary_edges: &[(usize, usize)],
    orig_signs: &[f64],
    orig_areas: &[f64],
    orig_angles: &[(f64, f64)],
    on_wall: &[bool],
    use_wall_window: bool,
    min_ang_cap: f64,
    max_ang_cap: f64,
    wall_min_ang_cap: f64,
    wall_max_ang_cap: f64,
) -> bool {
    if neighbors[v].is_empty() || incident_tris[v].is_empty() {
        return false;
    }
    let p = current_w[v];
    let local_h = compute_local_h(current_w, neighbors, v);
    if !local_h.is_finite() || local_h <= 1.0e-12 {
        return false;
    }
    let Some(orig_margin) = min_incident_margin(
        current_w,
        &incident_tris[v],
        valid_tris,
        on_wall,
        use_wall_window,
        min_ang_cap,
        max_ang_cap,
        wall_min_ang_cap,
        wall_max_ang_cap,
    ) else {
        return false;
    };
    let avg = unwrap_avg_lonlat(p, &neighbors[v], current_w);
    let Some(wall_goal) = project_slide_on_wall(p, avg, region) else {
        return false;
    };
    if local_dist(p, wall_goal) <= 1.0e-9 {
        return false;
    }

    let mut best: Option<(f64, LonLatPoint)> = None;
    for &alpha in &[0.65_f64, 0.40, 0.22, 0.12] {
        let raw = LonLatPoint {
            lon: normalize_lon_deg(p.lon + alpha * wrap_dlon_deg(wall_goal.lon, p.lon)),
            lat: p.lat + alpha * (wall_goal.lat - p.lat),
        };
        let Some(cand) = project_slide_on_wall(p, raw, region) else {
            continue;
        };
        if !check_vertex_move(
            v,
            cand,
            current_w,
            neighbors,
            incident_tris,
            valid_tris,
            boundary_edges,
            orig_signs,
            orig_areas,
            orig_angles,
            on_wall,
            use_wall_window,
            local_h,
            min_ang_cap,
            max_ang_cap,
            wall_min_ang_cap,
            wall_max_ang_cap,
        ) {
            continue;
        }
        let prev = current_w[v];
        current_w[v] = cand;
        let m_opt = min_incident_margin(
            current_w,
            &incident_tris[v],
            valid_tris,
            on_wall,
            use_wall_window,
            min_ang_cap,
            max_ang_cap,
            wall_min_ang_cap,
            wall_max_ang_cap,
        );
        current_w[v] = prev;
        if let Some(m) = m_opt {
            if m > orig_margin + 1.0e-5 && best.is_none_or(|(bm, _)| m > bm) {
                best = Some((m, cand));
            }
        }
    }
    if let Some((_, cand)) = best {
        current_w[v] = cand;
        true
    } else {
        false
    }
}

/// Find the two directed edges leaving `v` in triangle `tri` and return `(u, v_opp)`
/// ordered cyclicly so `tri == [v, u, w]` (up to cyclic permutation).
fn ordered_pair_opposite(tri: [usize; 3], v: usize) -> Option<(usize, usize)> {
    if tri[0] == v {
        Some((tri[1], tri[2]))
    } else if tri[1] == v {
        Some((tri[2], tri[0]))
    } else if tri[2] == v {
        Some((tri[0], tri[1]))
    } else {
        None
    }
}

/// Rebuild `w_to_m[w_row]` and `n_w_to_m[w_row]` in cyclic CCW order for every
/// topology-dirty vertex row when the input mesh carries populated `w_to_m`.
fn sync_w_to_m_for_dirty_vertices(
    mesh: &mut UnstructuredMesh,
    indexing: MeshIndexing,
    valid_tris: &[(usize, [usize; 3])],
    incident_tris: &[Vec<usize>],
    dirty_verts: &BTreeSet<usize>,
) {
    if !indexing.has_populated_w_to_m || dirty_verts.is_empty() {
        return;
    }
    let mut target_width = mesh.w_to_m.iter().map(|row| row.len()).max().unwrap_or(0);
    let mut rebuilt: Vec<(usize, Vec<i32>)> = Vec::with_capacity(dirty_verts.len());
    for &v in dirty_verts {
        let slots = &incident_tris[v];
        if slots.is_empty() {
            rebuilt.push((v, Vec::new()));
            continue;
        }
        // Build CCW cyclic order topologically by walking shared edges around `v`
        // (immune to atan2 ±pi discontinuities on East-wall open fans).
        let mut next_of: BTreeMap<usize, usize> = BTreeMap::new();
        let mut prev_of: BTreeMap<usize, usize> = BTreeMap::new();
        for &slot in slots {
            let (_, tri) = valid_tris[slot];
            let Some(pos) = tri.iter().position(|&x| x == v) else {
                continue;
            };
            let p_a = lonlat_unit(mesh.w_points[tri[0]]);
            let p_b = lonlat_unit(mesh.w_points[tri[1]]);
            let p_c = lonlat_unit(mesh.w_points[tri[2]]);
            let orient = p_a[0] * (p_b[1] * p_c[2] - p_b[2] * p_c[1])
                + p_a[1] * (p_b[2] * p_c[0] - p_b[0] * p_c[2])
                + p_a[2] * (p_b[0] * p_c[1] - p_b[1] * p_c[0]);
            let (first_nb, second_nb) = if orient >= 0.0 {
                (tri[(pos + 1) % 3], tri[(pos + 2) % 3])
            } else {
                (tri[(pos + 2) % 3], tri[(pos + 1) % 3])
            };
            next_of.insert(first_nb, slot);
            prev_of.insert(second_nb, slot);
        }
        // For open boundary fans, start at the triangle whose CCW-first edge has
        // no predecessor triangle; for closed interior fans, start at slots[0].
        let mut start_slot = slots[0];
        for &slot in slots {
            let (_, tri) = valid_tris[slot];
            let Some(pos) = tri.iter().position(|&x| x == v) else {
                continue;
            };
            let p_a = lonlat_unit(mesh.w_points[tri[0]]);
            let p_b = lonlat_unit(mesh.w_points[tri[1]]);
            let p_c = lonlat_unit(mesh.w_points[tri[2]]);
            let orient = p_a[0] * (p_b[1] * p_c[2] - p_b[2] * p_c[1])
                + p_a[1] * (p_b[2] * p_c[0] - p_b[0] * p_c[2])
                + p_a[2] * (p_b[0] * p_c[1] - p_b[1] * p_c[0]);
            let first_nb = if orient >= 0.0 {
                tri[(pos + 1) % 3]
            } else {
                tri[(pos + 2) % 3]
            };
            if !prev_of.contains_key(&first_nb) {
                start_slot = slot;
                break;
            }
        }
        let mut ids: Vec<i32> = Vec::with_capacity(slots.len());
        let mut seen = BTreeSet::new();
        let mut cur_opt = Some(start_slot);
        while let Some(cur) = cur_opt {
            if !seen.insert(cur) {
                break;
            }
            let (t_idx, tri) = valid_tris[cur];
            if let Some(m_id) = indexing.m_id_from_row(t_idx) {
                ids.push(m_id);
            }
            let Some(pos) = tri.iter().position(|&x| x == v) else {
                break;
            };
            let p_a = lonlat_unit(mesh.w_points[tri[0]]);
            let p_b = lonlat_unit(mesh.w_points[tri[1]]);
            let p_c = lonlat_unit(mesh.w_points[tri[2]]);
            let orient = p_a[0] * (p_b[1] * p_c[2] - p_b[2] * p_c[1])
                + p_a[1] * (p_b[2] * p_c[0] - p_b[0] * p_c[2])
                + p_a[2] * (p_b[0] * p_c[1] - p_b[1] * p_c[0]);
            let second_nb = if orient >= 0.0 {
                tri[(pos + 2) % 3]
            } else {
                tri[(pos + 1) % 3]
            };
            cur_opt = next_of.get(&second_nb).copied();
        }
        if ids.len() < slots.len() {
            for &slot in slots {
                if seen.insert(slot) {
                    if let Some(m_id) = indexing.m_id_from_row(valid_tris[slot].0) {
                        ids.push(m_id);
                    }
                }
            }
        }
        target_width = target_width.max(ids.len());
        rebuilt.push((v, ids));
    }
    if target_width > 0 {
        for (row_idx, row) in mesh.w_to_m.iter_mut().enumerate() {
            if row.len() < target_width {
                let fill = if row_idx < indexing.first_w_row {
                    row.first().copied().unwrap_or(0)
                } else {
                    0
                };
                row.resize(target_width, fill);
            }
        }
    }
    for (v, ids) in rebuilt {
        mesh.n_w_to_m[v] = ids.len() as i32;
        mesh.w_to_m[v].fill(0);
        for (i, id) in ids.into_iter().enumerate() {
            mesh.w_to_m[v][i] = id;
        }
    }
}

/// Snap exterior boundary vertices of a clipped regional TRI mesh onto
/// `region`'s boundary while strictly guarding triangle orientation, angles,
/// topology reciprocity, and real interior coastlines.
pub fn snap_regional_tri_boundary_nodes(
    mesh: &mut UnstructuredMesh,
    region: &GridRegion,
    options: BoundarySnapOptions,
) -> BoundarySnapReport {
    snap_with_parent_sites(mesh, region, options).report
}

pub(super) fn snap_with_parent_sites(
    mesh: &mut UnstructuredMesh,
    region: &GridRegion,
    options: BoundarySnapOptions,
) -> BoundarySnapOutcome {
    let mut outcome = BoundarySnapOutcome::default();
    let report = &mut outcome.report;
    if matches!(region, GridRegion::Any(_)) {
        return outcome;
    }

    let indexing = MeshIndexing::detect(mesh);
    let nw = mesh.w_points.len();
    let mut valid_tris: Vec<(usize, [usize; 3])> = Vec::new();
    let mut edge_to_tris: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    let mut incident_tris: Vec<Vec<usize>> = vec![Vec::new(); nw];
    let mut neighbors: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); nw];

    for t_idx in indexing.first_m_row..mesh.m_to_w.len() {
        let tri = mesh.m_to_w[t_idx];
        let (Some(a), Some(b), Some(c)) = (
            indexing.w_row_from_id(tri[0]),
            indexing.w_row_from_id(tri[1]),
            indexing.w_row_from_id(tri[2]),
        ) else {
            continue;
        };
        if a == b || b == c || c == a {
            continue;
        }
        let slot = valid_tris.len();
        valid_tris.push((t_idx, [a, b, c]));
        for &(u, v) in &[(a, b), (b, c), (c, a)] {
            let key = (u.min(v), u.max(v));
            edge_to_tris.entry(key).or_default().push(slot);
            neighbors[u].insert(v);
            neighbors[v].insert(u);
        }
        incident_tris[a].push(slot);
        incident_tris[b].push(slot);
        incident_tris[c].push(slot);
    }
    if valid_tris.is_empty() {
        return outcome;
    }

    let mut boundary_set = BTreeSet::new();
    let mut boundary_edges: Vec<(usize, usize)> = Vec::new();
    for (&(u, v), tris) in &edge_to_tris {
        if tris.len() == 1 {
            boundary_set.insert(u);
            boundary_set.insert(v);
            boundary_edges.push((u, v));
        }
    }
    report.boundary_nodes = boundary_set.len();
    if boundary_set.is_empty() {
        return outcome;
    }

    let orig_w = mesh.w_points.clone();
    let mut orig_signs = vec![0.0_f64; valid_tris.len()];
    let mut orig_areas = vec![0.0_f64; valid_tris.len()];
    let mut orig_angles = vec![(0.0_f64, 180.0_f64); valid_tris.len()];
    let mut init_local_h = vec![0.0_f64; nw];
    for &v in &boundary_set {
        init_local_h[v] = compute_local_h(&orig_w, &neighbors, v);
    }
    for (slot, &(_, [a, b, c])) in valid_tris.iter().enumerate() {
        let sa = tri_signed_area_local(orig_w[a], orig_w[b], orig_w[c]);
        orig_signs[slot] = if sa >= 0.0 { 1.0 } else { -1.0 };
        orig_areas[slot] = sa.abs();
        if let Some(ang) = spherical_tri_angles_deg(orig_w[a], orig_w[b], orig_w[c]) {
            orig_angles[slot] = ang;
        }
    }

    // A hole has its incident triangle on the opposite side of the ring's interior.
    // Keep all boundary rows pinned during smoothing, including excluded coastlines.
    let Ok(rings) = earthmesh_boundary::closed_rings(&boundary_edges) else {
        return outcome;
    };
    let lon_span = match region {
        GridRegion::Bbox { west, east, .. } => bbox_span_lon(*west, *east),
        _ => 0.0,
    };
    // A whole ring's minor area reverses sign beyond a hemisphere. Sum a fan
    // whose anchor has its antipode outside the domain to retain the correct side.
    let fan_origin = match region {
        GridRegion::Bbox { west, .. } if (180.0..360.0).contains(&lon_span) => Some(LonLatPoint {
            lon: west + lon_span / 2.0,
            lat: 0.0,
        }),
        GridRegion::Circle {
            lon,
            lat,
            radius_km,
        } if radius_km / earthmesh_geometry::EARTH_RADIUS_KM >= std::f64::consts::FRAC_PI_2 => {
            Some(LonLatPoint {
                lon: *lon,
                lat: *lat,
            })
        }
        _ => None,
    };
    let signed_area = |rows: &[usize]| {
        earthmesh_geometry::try_spherical_polygon_signed_minor_excess_fast(rows, |&v| {
            (orig_w[v].lon, orig_w[v].lat)
        })
    };
    let outer_rings = rings.into_iter().filter(|ring| {
        // Both parallels of a periodic latitude band wind around the polar axis.
        let edges = ring.iter().zip(ring.iter().cycle().skip(1));
        if lon_span == 360.0 {
            let winding = edges
                .clone()
                .map(|(&a, &b)| wrap_dlon_deg(orig_w[b].lon, orig_w[a].lon))
                .sum::<f64>();
            if winding.abs() > 180.0 {
                return true;
            }
        }
        let (a, b) = (ring[0], ring[1]);
        let slot = edge_to_tris[&(a.min(b), a.max(b))][0];
        let Some(c) = valid_tris[slot].1.into_iter().find(|&v| v != a && v != b) else {
            return false;
        };
        let ring_area = if let Some(origin) = fan_origin {
            edges
                .map(|(&i, &j)| {
                    use earthmesh_geometry::SphericalPolygonError;
                    let tri = [origin, orig_w[i], orig_w[j]];
                    match earthmesh_geometry::try_spherical_polygon_signed_minor_excess_fast(
                        &tri,
                        |p| (p.lon, p.lat),
                    ) {
                        Err(
                            SphericalPolygonError::DegenerateArea
                            | SphericalPolygonError::DuplicateConsecutiveVertex { .. }
                            | SphericalPolygonError::TooFewVertices { .. },
                        ) => Ok(0.0),
                        value => value,
                    }
                })
                .sum()
        } else {
            signed_area(ring)
        };
        matches!((ring_area, signed_area(&[a, b, c])), (Ok(r), Ok(t)) if r * t > 0.0)
    });
    let prepared = region.prepared();
    let mut eligible_nodes = BTreeSet::new();
    for v in outer_rings.flatten() {
        let lh = init_local_h[v];
        if !lh.is_finite() || lh <= 1.0e-12 || incident_tris[v].is_empty() {
            continue;
        }
        let max_frac = if prepared.contains(orig_w[v].lon, orig_w[v].lat) {
            options.max_snap_fraction
        } else {
            options.max_snap_fraction.max(1.05)
        };
        if let Some((_, dist)) = project_to_region_wall(orig_w[v], region) {
            if dist <= max_frac * lh {
                eligible_nodes.insert(v);
            }
        }
    }
    if eligible_nodes.is_empty() {
        return outcome;
    }

    // Trial moves use the proposed alignment; partially moved rows keep strict angles.
    let mut on_wall = vec![false; nw];
    let pinned_corners = assign_pinned_corners(
        &orig_w,
        &eligible_nodes,
        &boundary_set,
        &neighbors,
        &incident_tris,
        &init_local_h,
        region,
        options,
    );
    let mut snap_order: Vec<usize> = pinned_corners.keys().copied().collect();
    for &v in &eligible_nodes {
        if !pinned_corners.contains_key(&v) {
            snap_order.push(v);
        }
    }

    // Build interior relaxation ring (up to 2 rings inside eligible boundary nodes).
    let mut relax_ring1 = BTreeSet::new();
    for &v in &eligible_nodes {
        for &nb in &neighbors[v] {
            if !boundary_set.contains(&nb) {
                relax_ring1.insert(nb);
            }
        }
    }
    let mut relax_ring2 = relax_ring1.clone();
    for &v in &relax_ring1 {
        for &nb in &neighbors[v] {
            if !boundary_set.contains(&nb) {
                relax_ring2.insert(nb);
            }
        }
    }

    let mut moved_set = BTreeSet::new();
    let mut smoothed_set = BTreeSet::new();
    let mut dirty_topo_verts = BTreeSet::new();

    for outer in 0..MAX_OUTER_ROUNDS {
        let use_wall_window = outer >= WALL_WINDOW_START_ROUND;
        let mut round_changed = false;

        // Substep 4a: Boundary snap pass (pinned corners first).
        for &v in &snap_order {
            let p = mesh.w_points[v];
            let local_h = compute_local_h(&mesh.w_points, &neighbors, v);
            if !local_h.is_finite() || local_h <= 1.0e-12 {
                continue;
            }
            let Some((target, dist, is_corner)) = target_for_node(p, v, &pinned_corners, region)
            else {
                continue;
            };
            if dist <= wall_tolerance(local_h) {
                on_wall[v] = true;
                continue;
            }
            let mut accepted: Option<(LonLatPoint, f64)> = None;
            for &alpha in &[1.0_f64, 0.85, 0.70, 0.55, 0.40, 0.25, 0.10] {
                let cand = LonLatPoint {
                    lon: normalize_lon_deg(p.lon + alpha * wrap_dlon_deg(target.lon, p.lon)),
                    lat: p.lat + alpha * (target.lat - p.lat),
                };
                on_wall[v] = alpha == 1.0;
                if check_vertex_move(
                    v,
                    cand,
                    &mesh.w_points,
                    &neighbors,
                    &incident_tris,
                    &valid_tris,
                    &boundary_edges,
                    &orig_signs,
                    &orig_areas,
                    &orig_angles,
                    &on_wall,
                    use_wall_window,
                    local_h,
                    options.min_angle_deg,
                    options.max_angle_deg,
                    options.wall_min_angle_deg,
                    options.wall_max_angle_deg,
                ) {
                    let dist_after = if (alpha - 1.0).abs() <= 1.0e-12 {
                        0.0
                    } else {
                        target_for_node(cand, v, &pinned_corners, region)
                            .map(|(_, d, _)| d)
                            .unwrap_or(dist)
                    };
                    accepted = Some((cand, dist_after));
                    break;
                }
            }
            // If pure orthogonal projection did not reach the exact wall for a
            // non-corner vertex, also try wall-projected boundary-neighbor
            // midpoint targets so cramped nodes near corners can slide onto the wall.
            if !is_corner && accepted.is_none_or(|(_, d)| d >= WALL_ALIGNED_DEG) {
                let b_nbs: Vec<usize> = neighbors[v]
                    .iter()
                    .copied()
                    .filter(|nb| boundary_set.contains(nb))
                    .collect();
                if b_nbs.len() == 2 {
                    let p1 = mesh.w_points[b_nbs[0]];
                    let p2 = mesh.w_points[b_nbs[1]];
                    let mid = LonLatPoint {
                        lon: normalize_lon_deg(p1.lon + 0.5 * wrap_dlon_deg(p2.lon, p1.lon)),
                        lat: 0.5 * (p1.lat + p2.lat),
                    };
                    if let Some((target_bal, _)) = project_to_region_wall(mid, region) {
                        for &beta in &[1.0_f64, 0.70, 0.40] {
                            let raw = LonLatPoint {
                                lon: normalize_lon_deg(
                                    target.lon + beta * wrap_dlon_deg(target_bal.lon, target.lon),
                                ),
                                lat: target.lat + beta * (target_bal.lat - target.lat),
                            };
                            let Some((t_blend, _)) = project_to_region_wall(raw, region) else {
                                continue;
                            };
                            for &alpha in &[1.0_f64, 0.85, 0.70, 0.55, 0.40, 0.25] {
                                let cand = LonLatPoint {
                                    lon: normalize_lon_deg(
                                        p.lon + alpha * wrap_dlon_deg(t_blend.lon, p.lon),
                                    ),
                                    lat: p.lat + alpha * (t_blend.lat - p.lat),
                                };
                                on_wall[v] = alpha == 1.0;
                                if !check_vertex_move(
                                    v,
                                    cand,
                                    &mesh.w_points,
                                    &neighbors,
                                    &incident_tris,
                                    &valid_tris,
                                    &boundary_edges,
                                    &orig_signs,
                                    &orig_areas,
                                    &orig_angles,
                                    &on_wall,
                                    use_wall_window,
                                    local_h,
                                    options.min_angle_deg,
                                    options.max_angle_deg,
                                    options.wall_min_angle_deg,
                                    options.wall_max_angle_deg,
                                ) {
                                    continue;
                                }
                                let dist_after = project_to_region_wall(cand, region)
                                    .map(|(_, d)| d)
                                    .unwrap_or(dist);
                                let better = match accepted {
                                    None => dist_after + 1.0e-9 < dist,
                                    Some((_, cur_d)) => {
                                        (dist_after < WALL_ALIGNED_DEG && cur_d >= WALL_ALIGNED_DEG)
                                            || (dist_after + 1.0e-9 < cur_d)
                                    }
                                };
                                if better {
                                    accepted = Some((cand, dist_after));
                                    if dist_after < WALL_ALIGNED_DEG {
                                        break;
                                    }
                                }
                            }
                            if accepted.is_some_and(|(_, d)| d < WALL_ALIGNED_DEG) {
                                break;
                            }
                        }
                    }
                }
            }
            if let Some((cand, _)) = accepted {
                mesh.w_points[v] = cand;
                moved_set.insert(v);
                round_changed = true;
            }
            on_wall[v] = project_to_region_wall(mesh.w_points[v], region)
                .is_some_and(|(_, d)| d <= wall_tolerance(local_h));
        }

        // Substep 4b: Boundary-strip `2/4 -> 3/3` interior edge flip for non-corner
        // eligible nodes still stalled off the wall with `incident_tris[b].len() == 2`.
        if outer >= 1 {
            let flip_candidates: Vec<usize> = eligible_nodes
                .iter()
                .copied()
                .filter(|&b| !pinned_corners.contains_key(&b) && incident_tris[b].len() == 2)
                .collect();
            for b in flip_candidates {
                if incident_tris[b].len() != 2 {
                    continue;
                }
                let p_b = mesh.w_points[b];
                let lh_b = compute_local_h(&mesh.w_points, &neighbors, b);
                if !lh_b.is_finite() || lh_b <= 1.0e-12 {
                    continue;
                }
                let Some((target_b, dist_b)) = project_to_region_wall(p_b, region) else {
                    continue;
                };
                let b_off_wall = dist_b > wall_tolerance(lh_b);
                if !b_off_wall {
                    continue;
                }
                let t1 = incident_tris[b][0];
                let t2 = incident_tris[b][1];
                let Some((u1, v1)) = ordered_pair_opposite(valid_tris[t1].1, b) else {
                    continue;
                };
                let Some((u2, v2)) = ordered_pair_opposite(valid_tris[t2].1, b) else {
                    continue;
                };
                // Find the single shared interior edge vertex `v_in` and two boundary neighbors.
                let mut opts: Vec<(usize, usize, usize)> = Vec::with_capacity(2);
                if v1 == u2 {
                    // Shared edge is (b, v1); outer edges are (b_prev=u1, v_in=v1) in t1
                    // and (v_in=u2, b_next=v2) in t2.
                    opts.push((t1, u1, v1));
                    opts.push((t2, v2, u2));
                } else if v2 == u1 {
                    opts.push((t1, v1, u1));
                    opts.push((t2, u2, v2));
                } else {
                    continue;
                }
                // Prefer flipping from the boundary neighbor with higher degree (e.g. 4 over 3)
                // and avoid starving a sibling deg=2 boundary node on the other side of b_adj.
                let other_nb_needs_donor = |ba: usize| -> bool {
                    for &nb in &neighbors[ba] {
                        if nb != b
                            && eligible_nodes.contains(&nb)
                            && !pinned_corners.contains_key(&nb)
                            && incident_tris[nb].len() == 2
                        {
                            return true;
                        }
                    }
                    false
                };
                opts.sort_by(|a, c| {
                    incident_tris[c.1]
                        .len()
                        .cmp(&incident_tris[a.1].len())
                        .then_with(|| other_nb_needs_donor(a.1).cmp(&other_nb_needs_donor(c.1)))
                        .then_with(|| a.1.cmp(&c.1))
                });

                let mut flipped_this_b = false;
                for (t_b, b_adj, v_in) in opts {
                    if boundary_set.contains(&v_in) {
                        continue;
                    }
                    if incident_tris[b_adj].len() < 3 || incident_tris[v_in].len() < 4 {
                        continue;
                    }
                    let (stalled_v, p_stalled, target_stalled, dist_stalled) = if b_off_wall {
                        (b, p_b, target_b, dist_b)
                    } else {
                        if !eligible_nodes.contains(&b_adj)
                            || pinned_corners.contains_key(&b_adj)
                            || incident_tris[b_adj].len() < 4
                        {
                            continue;
                        }
                        let p_adj = mesh.w_points[b_adj];
                        let lh_adj = compute_local_h(&mesh.w_points, &neighbors, b_adj);
                        if !lh_adj.is_finite() || lh_adj <= 1.0e-12 {
                            continue;
                        }
                        let Some((target_adj, dist_adj)) = project_to_region_wall(p_adj, region)
                        else {
                            continue;
                        };
                        if dist_adj <= wall_tolerance(lh_adj) {
                            continue;
                        }
                        (b_adj, p_adj, target_adj, dist_adj)
                    };
                    let e_key = (b_adj.min(v_in), b_adj.max(v_in));
                    let Some(shared) = edge_to_tris.get(&e_key) else {
                        continue;
                    };
                    if shared.len() != 2 {
                        continue;
                    }
                    let t_nb = if shared[0] == t_b {
                        shared[1]
                    } else {
                        shared[0]
                    };
                    if t_nb == t_b {
                        continue;
                    }
                    let Some((u_e, v_e)) = ordered_pair_opposite(valid_tris[t_b].1, b) else {
                        continue;
                    };
                    let Some(v_opp) = valid_tris[t_nb]
                        .1
                        .iter()
                        .copied()
                        .find(|&x| x != u_e && x != v_e)
                    else {
                        continue;
                    };
                    if v_opp == b || neighbors[b].contains(&v_opp) {
                        continue;
                    }
                    if incident_tris[v_opp].len() > 7 {
                        continue;
                    }
                    if boundary_set.contains(&v_opp) {
                        continue;
                    }
                    // Verify matching opposite winding across the shared edge before flipping.
                    let nb_pair = ordered_pair_opposite(valid_tris[t_nb].1, v_opp);
                    if nb_pair != Some((v_e, u_e)) {
                        continue;
                    }
                    let new_tb = [b, u_e, v_opp];
                    let new_tnb = [b, v_opp, v_e];
                    let quad_sign = orig_signs[t_b];
                    if orig_signs[t_nb] != quad_sign {
                        continue;
                    }

                    // Determine affected interior vertices (strictly interior 2-ring)
                    // to relax jointly with the trial flip.
                    let mut trial_interior = BTreeSet::new();
                    if !boundary_set.contains(&v_in) {
                        trial_interior.insert(v_in);
                    }
                    if !boundary_set.contains(&v_opp) {
                        trial_interior.insert(v_opp);
                    }
                    for &seed in &[b, v_in, stalled_v] {
                        for &nb in &neighbors[seed] {
                            if !boundary_set.contains(&nb) {
                                trial_interior.insert(nb);
                            }
                        }
                    }
                    let mut saved_positions: Vec<(usize, LonLatPoint)> = Vec::with_capacity(
                        trial_interior.len() + if stalled_v == b { 1 } else { 2 },
                    );
                    saved_positions.push((stalled_v, mesh.w_points[stalled_v]));
                    if stalled_v != b {
                        saved_positions.push((b, mesh.w_points[b]));
                    }
                    for &id in &trial_interior {
                        saved_positions.push((id, mesh.w_points[id]));
                    }

                    let mut affected_tris = BTreeSet::new();
                    for &id in [b, b_adj, v_in, v_opp].iter().chain(trial_interior.iter()) {
                        for &s in &incident_tris[id] {
                            affected_tris.insert(s);
                        }
                    }
                    let affected_vec: Vec<usize> = affected_tris.iter().copied().collect();

                    // Save old topology for rollback.
                    let old_tb = valid_tris[t_b].1;
                    let old_tnb = valid_tris[t_nb].1;
                    let old_inc_b = incident_tris[b].clone();
                    let old_inc_v_opp = incident_tris[v_opp].clone();
                    let old_inc_b_adj = incident_tris[b_adj].clone();
                    let old_inc_v_in = incident_tris[v_in].clone();

                    // Temporarily apply the 2-2 flip.
                    valid_tris[t_b].1 = new_tb;
                    valid_tris[t_nb].1 = new_tnb;
                    incident_tris[b].push(t_nb);
                    incident_tris[v_opp].push(t_b);
                    // Remove t_nb from u_e/v_e? Exactly one of (u_e, v_e) leaves each tri:
                    // new_tb drops v_e, new_tnb drops u_e.
                    incident_tris[u_e].retain(|&s| s != t_nb);
                    incident_tris[v_e].retain(|&s| s != t_b);
                    update_neighbors_from_tris(
                        &valid_tris,
                        &incident_tris,
                        &mut neighbors,
                        &[b, b_adj, v_in, v_opp],
                    );

                    let mut accepted_flip = false;
                    for &alpha in &[1.0_f64, 0.85, 0.70] {
                        for &(id, pos) in &saved_positions {
                            mesh.w_points[id] = pos;
                        }
                        let stalled_cand = LonLatPoint {
                            lon: normalize_lon_deg(
                                p_stalled.lon
                                    + alpha * wrap_dlon_deg(target_stalled.lon, p_stalled.lon),
                            ),
                            lat: p_stalled.lat + alpha * (target_stalled.lat - p_stalled.lat),
                        };
                        mesh.w_points[stalled_v] = stalled_cand;

                        // Joint damped Laplacian relaxation of the small interior patch around the flip.
                        for pass in 0..8 {
                            for &iv in &trial_interior {
                                let p_iv = mesh.w_points[iv];
                                if neighbors[iv].is_empty() {
                                    continue;
                                }
                                let avg = unwrap_avg_lonlat(p_iv, &neighbors[iv], &mesh.w_points);
                                let w = if pass < 4 { 0.55 } else { 0.35 };
                                mesh.w_points[iv] = LonLatPoint {
                                    lon: normalize_lon_deg(
                                        p_iv.lon + w * wrap_dlon_deg(avg.lon, p_iv.lon),
                                    ),
                                    lat: p_iv.lat + w * (avg.lat - p_iv.lat),
                                };
                            }
                            if (alpha - 1.0).abs() <= 1.0e-12 && pass >= 2 {
                                let p_cur = mesh.w_points[stalled_v];
                                if !neighbors[stalled_v].is_empty() {
                                    let avg = unwrap_avg_lonlat(
                                        p_cur,
                                        &neighbors[stalled_v],
                                        &mesh.w_points,
                                    );
                                    if let Some(slide) = project_slide_on_wall(
                                        p_cur,
                                        LonLatPoint {
                                            lon: normalize_lon_deg(
                                                p_cur.lon
                                                    + 0.45 * wrap_dlon_deg(avg.lon, p_cur.lon),
                                            ),
                                            lat: p_cur.lat + 0.45 * (avg.lat - p_cur.lat),
                                        },
                                        region,
                                    ) {
                                        mesh.w_points[stalled_v] = slide;
                                    }
                                }
                                if stalled_v != b {
                                    let p_bc = mesh.w_points[b];
                                    if !neighbors[b].is_empty() {
                                        let avg =
                                            unwrap_avg_lonlat(p_bc, &neighbors[b], &mesh.w_points);
                                        if let Some(slide) = project_slide_on_wall(
                                            p_bc,
                                            LonLatPoint {
                                                lon: normalize_lon_deg(
                                                    p_bc.lon
                                                        + 0.40 * wrap_dlon_deg(avg.lon, p_bc.lon),
                                                ),
                                                lat: p_bc.lat + 0.40 * (avg.lat - p_bc.lat),
                                            },
                                            region,
                                        ) {
                                            mesh.w_points[b] = slide;
                                        }
                                    }
                                }
                            }
                        }

                        // Strict geometric acceptance guards.
                        let new_dist = project_to_region_wall(mesh.w_points[stalled_v], region)
                            .map(|(_, d)| d)
                            .unwrap_or(f64::INFINITY);
                        on_wall[stalled_v] = new_dist <= wall_tolerance(lh_b);
                        let edges_ok = [b, b_adj, v_in, v_opp].iter().all(|&id| {
                            let lh = compute_local_h(&mesh.w_points, &neighbors, id);
                            neighbors[id].iter().all(|&nb| {
                                local_dist(mesh.w_points[id], mesh.w_points[nb])
                                    >= MIN_EDGE_FACTOR * lh
                            })
                        });
                        let tris_ok = affected_vec.iter().all(|&slot| {
                            let (_, [ta, tb, tc]) = valid_tris[slot];
                            let sa = tri_signed_area_local(
                                mesh.w_points[ta],
                                mesh.w_points[tb],
                                mesh.w_points[tc],
                            ) * orig_signs[slot];
                            if !sa.is_finite() || sa < MIN_AREA_FACTOR * orig_areas[slot] {
                                return false;
                            }
                            let Some((mn, mx)) = spherical_tri_angles_deg(
                                mesh.w_points[ta],
                                mesh.w_points[tb],
                                mesh.w_points[tc],
                            ) else {
                                return false;
                            };
                            let (slot_lo, slot_hi) = slot_angle_window(
                                valid_tris[slot].1,
                                &on_wall,
                                use_wall_window,
                                options.min_angle_deg,
                                options.max_angle_deg,
                                options.wall_min_angle_deg,
                                options.wall_max_angle_deg,
                            );
                            let min_allowed = slot_lo.min(orig_angles[slot].0);
                            let max_allowed = slot_hi.max(orig_angles[slot].1);
                            mn >= min_allowed && mx <= max_allowed
                        });
                        if edges_ok
                            && tris_ok
                            && (new_dist < 0.25 * dist_stalled || new_dist < WALL_ALIGNED_DEG)
                            && [b, stalled_v].iter().all(|&v| {
                                boundary_move_is_clear(
                                    v,
                                    mesh.w_points[v],
                                    &mesh.w_points,
                                    &boundary_edges,
                                )
                            })
                        {
                            accepted_flip = true;
                            break;
                        }
                    }

                    if accepted_flip {
                        // Commit m_to_w, edge_to_tris, orig_areas/orig_angles for the flipped pair.
                        let (m_tb, tri_tb) = valid_tris[t_b];
                        let (m_tnb, tri_tnb) = valid_tris[t_nb];
                        if let (Some(i0), Some(i1), Some(i2)) = (
                            indexing.w_id_from_row(tri_tb[0]),
                            indexing.w_id_from_row(tri_tb[1]),
                            indexing.w_id_from_row(tri_tb[2]),
                        ) {
                            mesh.m_to_w[m_tb] = [i0, i1, i2];
                        }
                        if let (Some(i0), Some(i1), Some(i2)) = (
                            indexing.w_id_from_row(tri_tnb[0]),
                            indexing.w_id_from_row(tri_tnb[1]),
                            indexing.w_id_from_row(tri_tnb[2]),
                        ) {
                            mesh.m_to_w[m_tnb] = [i0, i1, i2];
                        }
                        // Update edge_to_tris cleanly for the 5 edges of the quad.
                        if let Some(vec) = edge_to_tris.get_mut(&e_key) {
                            vec.retain(|&s| s != t_b && s != t_nb);
                            if vec.is_empty() {
                                edge_to_tris.remove(&e_key);
                            }
                        }
                        let new_diag = (b.min(v_opp), b.max(v_opp));
                        edge_to_tris.insert(new_diag, vec![t_b, t_nb]);
                        let e_ue_vopp = (u_e.min(v_opp), u_e.max(v_opp));
                        if let Some(vec) = edge_to_tris.get_mut(&e_ue_vopp) {
                            for s in vec.iter_mut() {
                                if *s == t_nb {
                                    *s = t_b;
                                }
                            }
                        }
                        let e_b_ve = (b.min(v_e), b.max(v_e));
                        if let Some(vec) = edge_to_tris.get_mut(&e_b_ve) {
                            for s in vec.iter_mut() {
                                if *s == t_b {
                                    *s = t_nb;
                                }
                            }
                        }
                        for &s in &[t_b, t_nb] {
                            let [ta, tb, tc] = valid_tris[s].1;
                            orig_areas[s] = tri_signed_area_local(
                                mesh.w_points[ta],
                                mesh.w_points[tb],
                                mesh.w_points[tc],
                            )
                            .abs()
                            .max(1.0e-18);
                            if let Some(ang) = spherical_tri_angles_deg(
                                mesh.w_points[ta],
                                mesh.w_points[tb],
                                mesh.w_points[tc],
                            ) {
                                orig_angles[s] = ang;
                            }
                        }
                        for &(id, _) in &saved_positions {
                            moved_set.insert(id);
                            if !boundary_set.contains(&id) {
                                smoothed_set.insert(id);
                                relax_ring2.insert(id);
                            }
                        }
                        for &id in &[b, b_adj, v_in, v_opp] {
                            dirty_topo_verts.insert(id);
                        }
                        report.flipped_edges += 1;
                        report.flipped_m_pairs.push((m_tb, m_tnb));
                        round_changed = true;
                        flipped_this_b = true;
                        break;
                    } else {
                        // Complete rollback of vertex positions and topology.
                        on_wall[stalled_v] = false;
                        for &(id, pos) in &saved_positions {
                            mesh.w_points[id] = pos;
                        }
                        valid_tris[t_b].1 = old_tb;
                        valid_tris[t_nb].1 = old_tnb;
                        incident_tris[b] = old_inc_b;
                        incident_tris[v_opp] = old_inc_v_opp;
                        incident_tris[b_adj] = old_inc_b_adj;
                        incident_tris[v_in] = old_inc_v_in;
                        update_neighbors_from_tris(
                            &valid_tris,
                            &incident_tris,
                            &mut neighbors,
                            &[b, b_adj, v_in, v_opp],
                        );
                    }
                }
                let _ = flipped_this_b;
            }
        }

        // Substep 4b-bis: Coupled boundary-ear + 3-ring interior pull for
        // non-corner eligible nodes still stalled off the wall after flips
        // (e.g. acute protruding ears on curved `Circle` boundaries).
        if use_wall_window {
            let stalled_nodes: Vec<usize> = eligible_nodes
                .iter()
                .copied()
                .filter(|&b| !pinned_corners.contains_key(&b))
                .collect();
            for b in stalled_nodes {
                let p_b = mesh.w_points[b];
                let lh_b = compute_local_h(&mesh.w_points, &neighbors, b);
                if !lh_b.is_finite() || lh_b <= 1.0e-12 {
                    continue;
                }
                let Some((target_b, dist_b)) = project_to_region_wall(p_b, region) else {
                    continue;
                };
                let b_off_wall = dist_b > wall_tolerance(lh_b);
                if !b_off_wall {
                    continue;
                }

                // BFS up to 3 hops of strictly interior vertices starting from `b`.
                let mut trial_interior = BTreeSet::new();
                let mut frontier = vec![b];
                for _hop in 0..3 {
                    let mut next = Vec::new();
                    for u in frontier {
                        for &nb in &neighbors[u] {
                            if !boundary_set.contains(&nb) && trial_interior.insert(nb) {
                                next.push(nb);
                            }
                        }
                    }
                    frontier = next;
                }

                // 1-ring boundary neighbors that are eligible, non-corner, and already on the wall.
                let aligned_b_nbs: Vec<_> = neighbors[b]
                    .iter()
                    .copied()
                    .filter(|&v| on_wall[v] && !pinned_corners.contains_key(&v))
                    .collect();

                let mut moved_patch = BTreeSet::new();
                moved_patch.insert(b);
                moved_patch.extend(trial_interior.iter().copied());
                moved_patch.extend(aligned_b_nbs.iter().copied());
                let saved_positions: Vec<(usize, LonLatPoint)> = moved_patch
                    .iter()
                    .copied()
                    .map(|id| (id, mesh.w_points[id]))
                    .collect();

                let mut affected_tris = BTreeSet::new();
                for &id in &moved_patch {
                    for &s in &incident_tris[id] {
                        affected_tris.insert(s);
                    }
                }
                let affected_vec: Vec<usize> = affected_tris.iter().copied().collect();

                let mut accepted_pull = false;
                for &alpha in &[1.0_f64, 0.85, 0.70, 0.55] {
                    for &(id, pos) in &saved_positions {
                        mesh.w_points[id] = pos;
                    }
                    mesh.w_points[b] = LonLatPoint {
                        lon: normalize_lon_deg(
                            p_b.lon + alpha * wrap_dlon_deg(target_b.lon, p_b.lon),
                        ),
                        lat: p_b.lat + alpha * (target_b.lat - p_b.lat),
                    };
                    for pass in 0..12 {
                        let w_int = if pass < 6 { 0.55 } else { 0.35 };
                        for &iv in &trial_interior {
                            let p_iv = mesh.w_points[iv];
                            if neighbors[iv].is_empty() {
                                continue;
                            }
                            let avg = unwrap_avg_lonlat(p_iv, &neighbors[iv], &mesh.w_points);
                            mesh.w_points[iv] = LonLatPoint {
                                lon: normalize_lon_deg(
                                    p_iv.lon + w_int * wrap_dlon_deg(avg.lon, p_iv.lon),
                                ),
                                lat: p_iv.lat + w_int * (avg.lat - p_iv.lat),
                            };
                        }
                        for &bn in &aligned_b_nbs {
                            let p_bn = mesh.w_points[bn];
                            if neighbors[bn].is_empty() {
                                continue;
                            }
                            let avg = unwrap_avg_lonlat(p_bn, &neighbors[bn], &mesh.w_points);
                            if let Some(slide) = project_slide_on_wall(
                                p_bn,
                                LonLatPoint {
                                    lon: normalize_lon_deg(
                                        p_bn.lon + 0.40 * wrap_dlon_deg(avg.lon, p_bn.lon),
                                    ),
                                    lat: p_bn.lat + 0.40 * (avg.lat - p_bn.lat),
                                },
                                region,
                            ) {
                                mesh.w_points[bn] = slide;
                            }
                        }
                        if (alpha - 1.0).abs() <= 1.0e-12 && pass >= 2 {
                            let p_cur = mesh.w_points[b];
                            if !neighbors[b].is_empty() {
                                let avg = unwrap_avg_lonlat(p_cur, &neighbors[b], &mesh.w_points);
                                if let Some(slide) = project_slide_on_wall(
                                    p_cur,
                                    LonLatPoint {
                                        lon: normalize_lon_deg(
                                            p_cur.lon + 0.40 * wrap_dlon_deg(avg.lon, p_cur.lon),
                                        ),
                                        lat: p_cur.lat + 0.40 * (avg.lat - p_cur.lat),
                                    },
                                    region,
                                ) {
                                    mesh.w_points[b] = slide;
                                }
                            }
                        }
                    }

                    let new_dist = project_to_region_wall(mesh.w_points[b], region)
                        .map(|(_, d)| d)
                        .unwrap_or(f64::INFINITY);
                    on_wall[b] = new_dist <= wall_tolerance(lh_b);
                    let dist_ok = new_dist < 0.25 * dist_b || new_dist < WALL_ALIGNED_DEG;
                    let edges_ok = moved_patch.iter().all(|&id| {
                        let lh = compute_local_h(&mesh.w_points, &neighbors, id);
                        neighbors[id].iter().all(|&nb| {
                            local_dist(mesh.w_points[id], mesh.w_points[nb]) >= MIN_EDGE_FACTOR * lh
                        })
                    });
                    let tris_ok = affected_vec.iter().all(|&slot| {
                        let (_, [ta, tb, tc]) = valid_tris[slot];
                        let sa = tri_signed_area_local(
                            mesh.w_points[ta],
                            mesh.w_points[tb],
                            mesh.w_points[tc],
                        ) * orig_signs[slot];
                        if !sa.is_finite() || sa < MIN_AREA_FACTOR * orig_areas[slot] {
                            return false;
                        }
                        let Some((mn, mx)) = spherical_tri_angles_deg(
                            mesh.w_points[ta],
                            mesh.w_points[tb],
                            mesh.w_points[tc],
                        ) else {
                            return false;
                        };
                        let (slot_lo, slot_hi) = slot_angle_window(
                            valid_tris[slot].1,
                            &on_wall,
                            use_wall_window,
                            options.min_angle_deg,
                            options.max_angle_deg,
                            options.wall_min_angle_deg,
                            options.wall_max_angle_deg,
                        );
                        let min_allowed = slot_lo.min(orig_angles[slot].0);
                        let max_allowed = slot_hi.max(orig_angles[slot].1);
                        mn >= min_allowed && mx <= max_allowed
                    });
                    if dist_ok
                        && edges_ok
                        && tris_ok
                        && std::iter::once(&b).chain(&aligned_b_nbs).all(|&v| {
                            boundary_move_is_clear(
                                v,
                                mesh.w_points[v],
                                &mesh.w_points,
                                &boundary_edges,
                            )
                        })
                    {
                        accepted_pull = true;
                        break;
                    }
                }

                if accepted_pull {
                    for &id in &moved_patch {
                        moved_set.insert(id);
                        if !boundary_set.contains(&id) {
                            smoothed_set.insert(id);
                            relax_ring2.insert(id);
                        }
                    }
                    round_changed = true;
                } else {
                    on_wall[b] = false;
                    for &(id, pos) in &saved_positions {
                        mesh.w_points[id] = pos;
                    }
                }
            }
        }

        // Substep 4c: Tangential wall slide for non-corner aligned boundary nodes.
        for &v in &eligible_nodes {
            if pinned_corners.contains_key(&v) {
                continue;
            }
            if on_wall[v]
                && try_tangential_wall_slide(
                    v,
                    &mut mesh.w_points,
                    region,
                    &neighbors,
                    &incident_tris,
                    &valid_tris,
                    &boundary_edges,
                    &orig_signs,
                    &orig_areas,
                    &orig_angles,
                    &on_wall,
                    use_wall_window,
                    options.min_angle_deg,
                    options.max_angle_deg,
                    options.wall_min_angle_deg,
                    options.wall_max_angle_deg,
                )
            {
                moved_set.insert(v);
                round_changed = true;
            }
        }

        // Substep 4d: 2-ring interior relaxation keeping all boundary nodes pinned.
        if options.interior_smooth_passes > 0 && !relax_ring2.is_empty() {
            let relax_min = options.min_angle_deg.max(30.0);
            let relax_max = options.max_angle_deg.min(115.0);
            for _ in 0..options.interior_smooth_passes {
                for &v in &relax_ring2 {
                    if try_relax_interior_vertex(
                        v,
                        &mut mesh.w_points,
                        &neighbors,
                        &incident_tris,
                        &valid_tris,
                        &boundary_edges,
                        &orig_signs,
                        &orig_areas,
                        &orig_angles,
                        &on_wall,
                        use_wall_window,
                        relax_min,
                        relax_max,
                        options.wall_min_angle_deg,
                        options.wall_max_angle_deg,
                        false,
                    ) {
                        smoothed_set.insert(v);
                        moved_set.insert(v);
                        round_changed = true;
                    }
                }
            }
        }

        // Check early convergence across all eligible boundary nodes.
        let mut max_wall_err = 0.0_f64;
        for &v in &eligible_nodes {
            if let Some((_, dist, _)) =
                target_for_node(mesh.w_points[v], v, &pinned_corners, region)
            {
                max_wall_err = max_wall_err.max(dist);
            }
        }
        if max_wall_err < WALL_ALIGNED_DEG && !round_changed {
            break;
        }
        if !round_changed && outer >= WALL_WINDOW_START_ROUND {
            break;
        }
    }

    for &v in &eligible_nodes {
        let tol = wall_tolerance(compute_local_h(&mesh.w_points, &neighbors, v));
        if project_to_region_wall(mesh.w_points[v], region).is_some_and(|(_, d)| d <= tol) {
            report.snapped_wall_w_rows.push(v);
            if pinned_corners
                .get(&v)
                .is_some_and(|&c| local_dist(mesh.w_points[v], c) <= tol)
            {
                report.snapped_corners += 1;
            }
        }
    }
    report.snapped_nodes = report.snapped_wall_w_rows.len();
    report.rejected_nodes = eligible_nodes.len() - report.snapped_nodes;
    report.smoothed_interior_nodes = smoothed_set.len();
    moved_set.retain(|&v| mesh.w_points[v] != orig_w[v]);
    outcome.original_w_sites = moved_set.iter().map(|&v| (v, orig_w[v])).collect();

    // Recompute triangle barycenters for every triangle touching a moved or flipped vertex.
    if !moved_set.is_empty() || !dirty_topo_verts.is_empty() {
        let mut touched_tris = BTreeSet::new();
        for &v in moved_set.iter().chain(dirty_topo_verts.iter()) {
            for &slot in &incident_tris[v] {
                touched_tris.insert(slot);
            }
        }
        for slot in touched_tris {
            let (t_idx, [a, b, c]) = valid_tris[slot];
            if t_idx < mesh.m_points.len() {
                let pa = lonlat_unit(mesh.w_points[a]);
                let pb = lonlat_unit(mesh.w_points[b]);
                let pc = lonlat_unit(mesh.w_points[c]);
                let center = unit_xyz_to_lonlat([
                    pa[0] + pb[0] + pc[0],
                    pa[1] + pb[1] + pc[1],
                    pa[2] + pb[2] + pc[2],
                ]);
                if center != mesh.m_points[t_idx] {
                    outcome.original_m_sites.push((t_idx, mesh.m_points[t_idx]));
                    mesh.m_points[t_idx] = center;
                }
            }
        }
    }

    // Synchronize `w_to_m` and `n_w_to_m` for every topology-dirty vertex row.
    sync_w_to_m_for_dirty_vertices(
        mesh,
        indexing,
        &valid_tris,
        &incident_tris,
        &dirty_topo_verts,
    );
    outcome
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_rect_mesh(
        nx: usize,
        ny: usize,
        x0: f64,
        x1: f64,
        y0: f64,
        y1: f64,
    ) -> UnstructuredMesh {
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

    fn small_mesh(points: &[(f64, f64)], tris: &[[i32; 3]]) -> UnstructuredMesh {
        let zero = LonLatPoint { lon: 0., lat: 0. };
        let mut w_points = vec![zero];
        w_points.extend(points.iter().map(|&(lon, lat)| LonLatPoint { lon, lat }));
        let mut m_to_w = vec![[0; 3]];
        m_to_w.extend_from_slice(tris);
        UnstructuredMesh {
            m_points: vec![zero; m_to_w.len()],
            m_to_w,
            w_to_m: vec![vec![]; w_points.len()],
            n_w_to_m: vec![0; w_points.len()],
            w_points,
        }
    }

    fn snap_west(mesh: &mut UnstructuredMesh) -> BoundarySnapOutcome {
        snap_with_parent_sites(
            mesh,
            &GridRegion::Bbox {
                west: 0.,
                east: 10.,
                south: -5.,
                north: 5.,
            },
            BoundarySnapOptions::for_angle_window(38.5, 81.5),
        )
    }

    #[test]
    fn partial_boundary_move_does_not_get_wall_exemption() {
        let mut mesh = small_mesh(
            &[(0.9, 0.), (2.2, -0.5), (2.2, 0.5), (3., 0.)],
            &[[1, 2, 3], [2, 4, 3]],
        );
        let outcome = snap_west(&mut mesh);
        let report = &outcome.report;
        assert!(mesh.w_points[1].lon > WALL_ALIGNED_DEG && mesh.w_points[1].lon < 0.9);
        assert!(report.snapped_wall_w_rows.is_empty(), "{report:?}");
        assert_eq!(report.snapped_nodes, 0);
        assert_eq!(report.rejected_nodes, 1);
        assert!(outcome.geometry_changed());
        assert_eq!(
            outcome.original_w_sites,
            [(1, LonLatPoint { lon: 0.9, lat: 0. })]
        );
        assert_eq!(
            outcome.original_m_sites,
            [(1, LonLatPoint { lon: 0., lat: 0. })]
        );
    }

    #[test]
    fn coupled_pull_cannot_cross_a_second_boundary() {
        let mut mesh = small_mesh(
            &[
                (0.3, 0.),
                (1.3, -0.5),
                (2.3, 0.),
                (1.3, 0.5),
                (0.091, 0.),
                (0.182, -0.073),
                (0.273, 0.),
                (0.182, 0.073),
            ],
            &[[1, 2, 4], [2, 3, 4], [5, 6, 8], [6, 7, 8]],
        );
        snap_west(&mut mesh);
        let p = mesh.w_points;
        for (a, b) in [(1, 2), (2, 3), (3, 4), (4, 1)] {
            for (c, d) in [(5, 6), (6, 7), (7, 8), (8, 5)] {
                assert!(
                    !segments_properly_intersect(p[a], p[b], p[c], p[d]),
                    "edge {a}-{b} crossed {c}-{d}"
                );
            }
        }
    }

    #[test]
    fn nearby_island_is_neither_moved_nor_marked_as_outer_wall() {
        let mut mesh = make_rect_mesh(4, 4, 0.05, 2.4, -1.5, 1.5);
        for row in mesh.w_points[1..].as_chunks_mut::<4>().0 {
            row[1].lon = 0.4;
            row[2].lon = 1.4;
        }
        // Remove both faces of the central square.
        mesh.m_to_w.drain(9..11);
        mesh.m_points.drain(9..11);
        let before = mesh.w_points.clone();
        let outcome = snap_west(&mut mesh);
        let report = &outcome.report;
        assert!(report.snapped_nodes > 0);
        for v in [6, 7, 10, 11] {
            assert_eq!(mesh.w_points[v], before[v]);
            assert!(!report.snapped_wall_w_rows.contains(&v));
        }
    }

    #[test]
    fn outer_rings_larger_than_a_hemisphere_are_not_islands() {
        let mut mesh = make_rect_mesh(31, 15, -150., 150., -70., 70.);
        let report = snap_regional_tri_boundary_nodes(
            &mut mesh,
            &GridRegion::Bbox {
                west: -150.,
                east: 150.,
                south: -70.,
                north: 70.,
            },
            BoundarySnapOptions::default(),
        );
        assert_eq!(report.snapped_nodes, 88, "{report:?}");

        let mut points = vec![(0., 90.)];
        let mut tris = vec![];
        for i in 0..12 {
            points.push((i as f64 * 30. - 180., -30.));
            tris.push([1, i + 2, (i + 1) % 12 + 2]);
        }
        let report = snap_regional_tri_boundary_nodes(
            &mut small_mesh(&points, &tris),
            &GridRegion::Circle {
                lon: 0.,
                lat: 90.,
                radius_km: 120_f64.to_radians() * earthmesh_geometry::EARTH_RADIUS_KM,
            },
            BoundarySnapOptions::default(),
        );
        assert_eq!(report.snapped_nodes, 12, "{report:?}");
    }

    #[test]
    fn full_longitude_band_has_no_dateline_wall_or_corners() {
        for (west, east) in [(-180., 180.), (0., 360.), (180., -180.)] {
            let region = GridRegion::Bbox {
                west,
                east,
                south: -10.,
                north: 10.,
            };
            let mut mesh = small_mesh(&[(0., 9.9), (-0.5, 9.), (0.5, 9.)], &[[1, 2, 3]]);
            let report = snap_regional_tri_boundary_nodes(
                &mut mesh,
                &region,
                BoundarySnapOptions::for_angle_window(38.5, 81.5),
            );
            assert_eq!(mesh.w_points[1].lat, 10.);
            assert_eq!(report.snapped_wall_w_rows, [1]);
            assert!(region_corners(&region).is_empty());
            let seam = LonLatPoint {
                lon: west,
                lat: 10.,
            };
            let desired = LonLatPoint { lon: 42., lat: 9. };
            assert_eq!(
                project_slide_on_wall(seam, desired, &region),
                Some(LonLatPoint { lon: 42., lat: 10. })
            );
        }
    }

    #[test]
    fn both_rings_of_a_periodic_band_snap_across_the_dateline() {
        let mut points = vec![];
        let mut tris = vec![];
        let n = 24;
        for i in 0..n {
            let lon = i as f64 * 360.0 / n as f64 - 180.0;
            points.extend([(lon, -9.9), (lon, 9.9)]);
            let a = 2 * i + 1;
            let b = 2 * ((i + 1) % n) + 1;
            tris.extend([[a, b, b + 1], [a, b + 1, a + 1]]);
        }
        let mut mesh = small_mesh(&points, &tris);
        let report = snap_regional_tri_boundary_nodes(
            &mut mesh,
            &GridRegion::Bbox {
                west: -180.,
                east: 180.,
                south: -10.,
                north: 10.,
            },
            BoundarySnapOptions::default(),
        );
        assert_eq!(report.snapped_nodes, points.len(), "{report:?}");
        assert!(mesh.w_points[1..].iter().all(|p| p.lat.abs() == 10.0));
    }

    /// Build a genuinely clipped equilateral/hexagonal lattice mesh (every
    /// initial triangle is equilateral ~60 deg) whose left/right vertical walls
    /// alternate `deg_tris = 2 / 4` boundary nodes, matching real CVSM
    /// ocean/bay clipping, with two explicit placeholder rows and populated
    /// `w_to_m` / `n_w_to_m`.
    fn make_hex_clipped_bbox_mesh() -> (UnstructuredMesh, GridRegion) {
        let h = 0.45_f64;
        let dy = h * 3.0_f64.sqrt() * 0.5;
        let nx = 14usize;
        let ny = 10usize;
        let mut raw_pts = Vec::new();
        let mut idx_map = BTreeMap::new();
        for r in 0..ny {
            let y = (r as f64 - 4.5) * dy;
            let shift = if r % 2 == 0 { 0.0 } else { 0.5 * h };
            for c in 0..nx {
                let x = (c as f64 - 2.0) * h + shift;
                idx_map.insert((r, c), raw_pts.len());
                raw_pts.push(LonLatPoint { lon: x, lat: y });
            }
        }
        let mut raw_tris = Vec::new();
        for r in 0..ny - 1 {
            for c in 0..nx - 1 {
                let a = idx_map[&(r, c)];
                let b = idx_map[&(r, c + 1)];
                let d = idx_map[&(r + 1, c)];
                let e = idx_map[&(r + 1, c + 1)];
                if r % 2 == 0 {
                    // Short diagonal is (b, d) for equilateral 60-60-60 triangles.
                    raw_tris.push([a, b, d]);
                    raw_tris.push([b, e, d]);
                } else {
                    // Short diagonal is (a, e) for equilateral 60-60-60 triangles.
                    raw_tris.push([a, b, e]);
                    raw_tris.push([a, e, d]);
                }
            }
        }
        // Clip equilateral lattice to a rectangular region (just like real ocean carving).
        let region = GridRegion::Bbox {
            west: 0.0,
            east: 3.6,
            south: -0.95,
            north: 0.95,
        };
        let mut kept_tris = Vec::new();
        let mut used = BTreeSet::new();
        for tri in raw_tris {
            let [pa, pb, pc] = tri.map(|i| raw_pts[i]);
            let cx = (pa.lon + pb.lon + pc.lon) / 3.0;
            let cy = (pa.lat + pb.lat + pc.lat) / 3.0;
            if (0.0..=3.6).contains(&cx) && (-0.95..=0.95).contains(&cy) {
                kept_tris.push(tri);
                used.extend(tri);
            }
        }
        // Check/clip any degree-1 corner ear if the lattice box grazed a single triangle.
        let mut edge_cnt: BTreeMap<(usize, usize), usize> = BTreeMap::new();
        for &tri in &kept_tris {
            for &(u, v) in &[(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                *edge_cnt.entry((u.min(v), u.max(v))).or_insert(0) += 1;
            }
        }
        let mut deg_tri: BTreeMap<usize, usize> = BTreeMap::new();
        for &tri in &kept_tris {
            for &v in &tri {
                *deg_tri.entry(v).or_insert(0) += 1;
            }
        }
        kept_tris.retain(|tri| tri.iter().all(|&v| deg_tri[&v] >= 2));
        used.clear();
        for &tri in &kept_tris {
            used.extend(tri);
        }
        let mut remap = BTreeMap::new();
        let mut w_points = vec![
            LonLatPoint { lon: 0.0, lat: 0.0 },
            LonLatPoint { lon: 0.0, lat: 0.0 },
        ];
        for old_v in used {
            let new_v = w_points.len() as i32;
            remap.insert(old_v, new_v);
            w_points.push(raw_pts[old_v]);
        }
        let mut m_points = vec![
            LonLatPoint { lon: 0.0, lat: 0.0 },
            LonLatPoint { lon: 0.0, lat: 0.0 },
        ];
        let mut m_to_w = vec![[0i32; 3], [0i32; 3]];
        for tri in kept_tris {
            let mapped = tri.map(|v| remap[&v]);
            m_to_w.push(mapped);
            let [u, v, w] = mapped.map(|i| w_points[i as usize]);
            m_points.push(LonLatPoint {
                lon: (u.lon + v.lon + w.lon) / 3.0,
                lat: (u.lat + v.lat + w.lat) / 3.0,
            });
        }
        let nw = w_points.len();
        let mut w_to_m = vec![vec![0i32; 7]; nw];
        let mut n_w_to_m = vec![0i32; nw];
        let mut lists: Vec<Vec<(f64, i32)>> = vec![Vec::new(); nw];
        for (m_row, tri) in m_to_w.iter().enumerate().skip(2) {
            let m = m_points[m_row];
            for &wid in tri {
                let wi = wid as usize;
                let p = w_points[wi];
                let ang = (m.lat - p.lat).atan2(m.lon - p.lon);
                lists[wi].push((ang, m_row as i32));
            }
        }
        for (wi, mut list) in lists.into_iter().enumerate().skip(2) {
            list.sort_by(|a, b| a.0.total_cmp(&b.0));
            n_w_to_m[wi] = list.len() as i32;
            for (k, (_, mid)) in list.into_iter().enumerate() {
                w_to_m[wi][k] = mid;
            }
        }

        let mesh = UnstructuredMesh {
            m_points,
            w_points,
            m_to_w,
            w_to_m,
            n_w_to_m,
        };
        (mesh, region)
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
        let report =
            snap_regional_tri_boundary_nodes(&mut mesh, &region, BoundarySnapOptions::default());
        assert!(report.snapped_nodes >= 12, "{report:?}");
        assert_eq!(report.snapped_corners, 4, "{report:?}");
        assert_eq!(report.rejected_nodes, 0, "{report:?}");
        for &(lon, lat) in &[(0.0, -1.0), (4.0, -1.0), (0.0, 1.0), (4.0, 1.0)] {
            assert!(
                mesh.w_points
                    .iter()
                    .skip(1)
                    .any(|p| (p.lon - lon).abs() < 1e-9 && (p.lat - lat).abs() < 1e-9),
                "missing snapped corner ({lon}, {lat})"
            );
        }
        for tri in mesh.m_to_w.iter().skip(1) {
            let [a, b, c] = tri.map(|i| mesh.w_points[i as usize]);
            assert!(signed_area((a.lon, a.lat), (b.lon, b.lat), (c.lon, c.lat)) > 0.0);
        }
    }

    #[test]
    fn hex_clipped_bbox_snaps_all_walls_inside_38_82_with_consistent_topology() {
        let (mut mesh, region) = make_hex_clipped_bbox_mesh();
        let GridRegion::Bbox {
            west,
            east,
            south,
            north,
        } = region
        else {
            unreachable!()
        };
        let opts = BoundarySnapOptions::for_angle_window(38.5, 81.5);
        let report = snap_regional_tri_boundary_nodes(&mut mesh, &region, opts);
        assert_eq!(report.snapped_corners, 4, "{report:?}");
        assert_eq!(report.rejected_nodes, 0, "{report:?}");
        assert!(
            report.flipped_edges > 0,
            "expected boundary-strip flip: {report:?}"
        );

        // Every boundary vertex must sit on one of the 4 exact box walls.
        let mut edge_counts: BTreeMap<(i32, i32), usize> = BTreeMap::new();
        for tri in mesh.m_to_w.iter().skip(2) {
            for &(u, v) in &[(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                *edge_counts.entry((u.min(v), u.max(v))).or_insert(0) += 1;
            }
        }
        let bnodes: BTreeSet<i32> = edge_counts
            .iter()
            .filter(|(_, &cnt)| cnt == 1)
            .flat_map(|(&(u, v), _)| [u, v])
            .collect();
        for &vid in &bnodes {
            let p = mesh.w_points[vid as usize];
            let err = (p.lon - west)
                .abs()
                .min((p.lon - east).abs())
                .min((p.lat - south).abs())
                .min((p.lat - north).abs());
            assert!(
                err < 1.0e-9,
                "boundary vertex {vid} off wall: {p:?}, err={err}"
            );
        }
        // Interior (non-boundary-touching) triangles must stay strictly inside [38.5, 81.5];
        // outer-wall-touching primal TRI cells stay inside the non-obtuse right-triangle window [28.5, 91.0].
        for (idx, tri) in mesh.m_to_w.iter().enumerate().skip(2) {
            let [a, b, c] = tri.map(|i| mesh.w_points[i as usize]);
            assert!(
                tri_signed_area_local(a, b, c) > 0.0,
                "inverted triangle at row {idx}"
            );
            let (mn, mx) = spherical_tri_angles_deg(a, b, c).expect("valid angles");
            let touches_boundary = tri.iter().any(|vid| bnodes.contains(vid));
            if touches_boundary {
                assert!(
                    mn >= 28.5 && mx <= 91.0,
                    "wall triangle {idx} angle [{mn:.3}, {mx:.3}] outside [28.5, 91.0]"
                );
            } else {
                assert!(
                    mn >= 38.5 && mx <= 81.5,
                    "interior triangle {idx} angle [{mn:.3}, {mx:.3}] outside [38.5, 81.5]"
                );
            }
        }
        // Bidirectional w_to_m / m_to_w topology must stay 100% consistent.
        let topo =
            earthmesh_delivery::unstructured_mesh_support::check_unstructured_mesh_topology(&mesh);
        assert!(
            topo.is_consistent(),
            "topology violations: {:?}",
            topo.violations
        );
    }

    #[test]
    fn bbox_snap_preserves_interior_coastline_far_from_walls() {
        let mut mesh = make_rect_mesh(5, 4, 110.0, 114.0, 18.0, 21.0);
        let before = mesh.w_points.clone();
        let region = GridRegion::Bbox {
            west: 105.0,
            east: 122.0,
            south: 10.0,
            north: 25.0,
        };
        let report =
            snap_regional_tri_boundary_nodes(&mut mesh, &region, BoundarySnapOptions::default());
        assert_eq!(report.snapped_nodes, 0);
        assert_eq!(report.flipped_edges, 0);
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
                LonLatPoint {
                    lon: 0.0,
                    lat: -1.0,
                },
                LonLatPoint {
                    lon: 4.0,
                    lat: -1.0,
                },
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

    #[test]
    fn hex_clipped_circle_snaps_all_outer_ears_onto_circle_without_inversion() {
        let h = 0.65_f64;
        let dy = h * 3.0_f64.sqrt() * 0.5;
        let nx = 18usize;
        let ny = 18usize;
        let mut raw_pts = Vec::new();
        let mut idx_map = BTreeMap::new();
        let clon = 114.0_f64;
        let clat = 18.0_f64;
        let radius_km = 350.0_f64;
        let cos0 = clat.to_radians().cos();
        for r in 0..ny {
            let y = clat + (r as f64 - 8.5) * dy;
            let shift = if r % 2 == 0 { 0.0 } else { 0.5 * h };
            for c in 0..nx {
                let x = clon + ((c as f64 - 8.5) * h + shift) / cos0;
                idx_map.insert((r, c), raw_pts.len());
                raw_pts.push(LonLatPoint { lon: x, lat: y });
            }
        }
        let mut raw_tris = Vec::new();
        for r in 0..ny - 1 {
            for c in 0..nx - 1 {
                let a = idx_map[&(r, c)];
                let b = idx_map[&(r, c + 1)];
                let d = idx_map[&(r + 1, c)];
                let e = idx_map[&(r + 1, c + 1)];
                if r % 2 == 0 {
                    raw_tris.push([a, b, d]);
                    raw_tris.push([b, e, d]);
                } else {
                    raw_tris.push([a, b, e]);
                    raw_tris.push([a, e, d]);
                }
            }
        }
        let circle = GridRegion::Circle {
            lon: clon,
            lat: clat,
            radius_km,
        };
        let prepared = circle.prepared();
        let mut kept_tris: Vec<[usize; 3]> = raw_tris
            .into_iter()
            .filter(|tri| {
                let [pa, pb, pc] = tri.map(|i| raw_pts[i]);
                prepared.contains(
                    (pa.lon + pb.lon + pc.lon) / 3.0,
                    (pa.lat + pb.lat + pc.lat) / 3.0,
                )
            })
            .collect();
        let mut deg_tri: BTreeMap<usize, usize> = BTreeMap::new();
        for &tri in &kept_tris {
            for &v in &tri {
                *deg_tri.entry(v).or_insert(0) += 1;
            }
        }
        kept_tris.retain(|tri| tri.iter().all(|&v| deg_tri[&v] >= 2));
        let mut used = BTreeSet::new();
        for &tri in &kept_tris {
            used.extend(tri);
        }
        let mut remap = BTreeMap::new();
        let mut w_points = vec![
            LonLatPoint { lon: 0.0, lat: 0.0 },
            LonLatPoint { lon: 0.0, lat: 0.0 },
        ];
        for old_v in used {
            remap.insert(old_v, w_points.len() as i32);
            w_points.push(raw_pts[old_v]);
        }
        let mut m_points = vec![
            LonLatPoint { lon: 0.0, lat: 0.0 },
            LonLatPoint { lon: 0.0, lat: 0.0 },
        ];
        let mut m_to_w = vec![[0i32; 3], [0i32; 3]];
        for tri in kept_tris {
            let mapped = tri.map(|v| remap[&v]);
            m_to_w.push(mapped);
            let [u, v, w] = mapped.map(|i| w_points[i as usize]);
            m_points.push(LonLatPoint {
                lon: (u.lon + v.lon + w.lon) / 3.0,
                lat: (u.lat + v.lat + w.lat) / 3.0,
            });
        }
        let nw = w_points.len();
        let mut w_to_m = vec![vec![0i32; 7]; nw];
        let mut n_w_to_m = vec![0i32; nw];
        let mut lists: Vec<Vec<(f64, i32)>> = vec![Vec::new(); nw];
        for (m_row, tri) in m_to_w.iter().enumerate().skip(2) {
            let m = m_points[m_row];
            for &wid in tri {
                let wi = wid as usize;
                let p = w_points[wi];
                lists[wi].push(((m.lat - p.lat).atan2((m.lon - p.lon) * cos0), m_row as i32));
            }
        }
        for (wi, mut list) in lists.into_iter().enumerate().skip(2) {
            list.sort_by(|a, b| a.0.total_cmp(&b.0));
            n_w_to_m[wi] = list.len() as i32;
            for (k, (_, mid)) in list.into_iter().enumerate() {
                w_to_m[wi][k] = mid;
            }
        }
        let mut mesh = UnstructuredMesh {
            m_points,
            w_points,
            m_to_w,
            w_to_m,
            n_w_to_m,
        };
        let opts = BoundarySnapOptions::for_angle_window(38.5, 81.5);
        let report = snap_regional_tri_boundary_nodes(&mut mesh, &circle, opts);
        assert_eq!(report.rejected_nodes, 0, "{report:?}");

        let mut edge_counts: BTreeMap<(i32, i32), usize> = BTreeMap::new();
        for tri in mesh.m_to_w.iter().skip(2) {
            for &(u, v) in &[(tri[0], tri[1]), (tri[1], tri[2]), (tri[2], tri[0])] {
                *edge_counts.entry((u.min(v), u.max(v))).or_insert(0) += 1;
            }
        }
        let bnodes: BTreeSet<i32> = edge_counts
            .iter()
            .filter(|(_, &cnt)| cnt == 1)
            .flat_map(|(&(u, v), _)| [u, v])
            .collect();
        for &vid in &bnodes {
            let p = mesh.w_points[vid as usize];
            let (_, dist) = project_to_region_wall(p, &circle).unwrap();
            assert!(
                dist <= 1.0e-3,
                "boundary node {vid} still off circle: dist={dist} deg"
            );
        }
        for (idx, tri) in mesh.m_to_w.iter().enumerate().skip(2) {
            let [a, b, c] = tri.map(|i| mesh.w_points[i as usize]);
            assert!(
                tri_signed_area_local(a, b, c) > 0.0,
                "inverted triangle at row {idx}"
            );
            let (mn, mx) = spherical_tri_angles_deg(a, b, c).expect("valid angles");
            let touches_boundary = tri.iter().any(|vid| bnodes.contains(vid));
            if touches_boundary {
                assert!(
                    mn >= 28.0 && mx <= 91.4,
                    "wall tri {idx} [{mn:.2}, {mx:.2}] outside [28.0, 91.4]"
                );
            } else {
                assert!(
                    mn >= 38.5 && mx <= 81.5,
                    "interior tri {idx} [{mn:.2}, {mx:.2}] outside [38.5, 81.5]"
                );
            }
        }
        let topo =
            earthmesh_delivery::unstructured_mesh_support::check_unstructured_mesh_topology(&mesh);
        assert!(
            topo.is_consistent(),
            "topology violations: {:?}",
            topo.violations
        );
    }

    #[test]
    fn antimeridian_bbox_projection_stays_near_dateline() {
        let bbox = GridRegion::Bbox {
            west: 170.0,
            east: -170.0,
            south: 10.0,
            north: 30.0,
        };
        let p = LonLatPoint {
            lon: 179.8,
            lat: 29.5,
        };
        let (proj, dist) = project_to_region_wall(p, &bbox).expect("projection exists");
        assert!(
            proj.lon.abs() > 170.0,
            "projected lon jumped away from dateline: {proj:?}"
        );
        assert!(
            (proj.lat - 30.0).abs() < 1.0e-9,
            "expected north wall snap: {proj:?}"
        );
        assert!(dist < 1.0, "unexpected distance {dist}");

        let west_p = LonLatPoint {
            lon: 170.2,
            lat: 20.0,
        };
        let (west_proj, _) = project_to_region_wall(west_p, &bbox).expect("west projection");
        assert!((west_proj.lon - 170.0).abs() < 1.0e-9);
    }

    #[test]
    fn near_polar_circle_projection_is_singularity_free() {
        let circle = GridRegion::Circle {
            lon: 0.0,
            lat: 89.5,
            radius_km: 300.0,
        };
        let p = LonLatPoint {
            lon: 180.0,
            lat: 88.0,
        };
        let (proj, dist) = project_to_region_wall(p, &circle).expect("polar circle projection");
        assert!(proj.lon.is_finite() && proj.lat.is_finite() && dist.is_finite());
        let (_, dist_back) = project_to_region_wall(proj, &circle).expect("re-project");
        assert!(
            dist_back < 1.0e-4,
            "projected point should lie on circle geodesic: {dist_back}"
        );
    }

    #[test]
    fn corner_snap_fraction_zero_disables_corner_pinning() {
        let bbox = GridRegion::Bbox {
            west: 0.0,
            east: 10.0,
            south: 0.0,
            north: 10.0,
        };
        let orig_w = vec![
            LonLatPoint { lon: 0.0, lat: 0.0 },
            LonLatPoint { lon: 0.2, lat: 0.2 },
            LonLatPoint { lon: 1.2, lat: 0.2 },
            LonLatPoint { lon: 0.2, lat: 1.2 },
        ];
        let mut eligible = BTreeSet::new();
        eligible.insert(1usize);
        let boundary = eligible.clone();
        let neighbors = vec![
            BTreeSet::new(),
            BTreeSet::from([2usize, 3usize]),
            BTreeSet::from([1usize]),
            BTreeSet::from([1usize]),
        ];
        let incident_tris = vec![vec![], vec![0], vec![0], vec![0]];
        let init_local_h = vec![1.0; 4];
        let mut opts = BoundarySnapOptions::for_angle_window(38.0, 82.0);
        opts.corner_snap_fraction = 0.0;
        let pinned = assign_pinned_corners(
            &orig_w,
            &eligible,
            &boundary,
            &neighbors,
            &incident_tris,
            &init_local_h,
            &bbox,
            opts,
        );
        assert!(
            pinned.is_empty(),
            "corner_snap_fraction=0.0 must disable pinning: {pinned:?}"
        );
    }

    #[test]
    fn sync_w_to_m_uses_topological_ccw_walk_and_preserves_placeholder() {
        // Two triangles sharing edge (w=1, w=3) around central vertex w=1 (East-wall style).
        let w_points = vec![
            LonLatPoint { lon: 0.0, lat: 0.0 },
            LonLatPoint { lon: 0.0, lat: 0.0 },
            LonLatPoint {
                lon: 1.0,
                lat: -0.2,
            },
            LonLatPoint { lon: 0.0, lat: 1.0 },
            LonLatPoint {
                lon: -1.0,
                lat: -0.2,
            },
        ];
        let m_points = vec![
            LonLatPoint { lon: 0.0, lat: 0.0 },
            LonLatPoint { lon: 0.5, lat: 0.3 },
            LonLatPoint {
                lon: -0.5,
                lat: 0.3,
            },
        ];
        let m_to_w = vec![[0i32; 3], [1, 2, 3], [1, 3, 4]];
        let w_to_m = vec![
            vec![1, 1, 1, 1],
            vec![3, 2, 1, 1], // deliberately scrambled around w=1 (1-based IDs: row 1->2, row 2->3)
            vec![2, 1, 1, 1],
            vec![2, 3, 1, 1],
            vec![3, 1, 1, 1],
        ];
        let n_w_to_m = vec![1, 2, 1, 2, 1];
        let mut mesh = UnstructuredMesh {
            m_points,
            w_points,
            m_to_w,
            w_to_m,
            n_w_to_m,
        };
        let indexing = MeshIndexing::detect(&mesh);
        let valid_tris = vec![(1usize, [1usize, 2, 3]), (2usize, [1usize, 3, 4])];
        let incident_tris = vec![vec![], vec![0, 1], vec![0], vec![0, 1], vec![1]];
        let dirty = BTreeSet::from([1usize]);
        sync_w_to_m_for_dirty_vertices(&mut mesh, indexing, &valid_tris, &incident_tris, &dirty);
        assert_eq!(mesh.n_w_to_m[1], 2);
        assert_eq!(&mesh.w_to_m[1][..2], &[2, 3]);
        assert_eq!(&mesh.w_to_m[1][2..], &[0, 0]);
        // Placeholder fill row 0 must remain untouched.
        assert_eq!(mesh.w_to_m[0], vec![1, 1, 1, 1]);
        assert_eq!(mesh.n_w_to_m[0], 1);
    }
}
