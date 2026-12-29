//! Post-epoch dual Voronoi edge-ratio and edge-CV repair across transition zones.

use super::elastic_block::{
    add_points, angle_range, dot, exponential_map, normalized_point, scale_point, tangent_basis,
};
use crate::certificate::{spherical_triangle_angles, AngleContract, AngleContractId};
use earthmesh_mesh::{
    arc_length_unit_sphere, cross, magnitude, spherical_circumcenter_from_barycenter,
    CartesianPoint, MeshState, VoronoiCell,
};
use earthmesh_quality::QualityThresholds;
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::time::Instant;

/// Dual Voronoi transition-zone repair mode for CMRC reverse coarsening.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum DualRepairMode {
    /// Disabled: exact legacy reverse coarsening behavior.
    #[default]
    Off,
    /// Legacy lightweight per-component edge-ratio-only smoothing inside elastic solves.
    PerComponentRatioOnly,
    /// Post-epoch whole-mesh coupled dual repair (edge ratio, edge CV, dual corner
    /// angle deviation, adjacent resolution ratio, with finest-level core freeze).
    WholeMeshCoupled,
}

/// Consolidated dual-quality repair controls for CMRC reverse coarsening.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct DualRepairOptions {
    pub mode: DualRepairMode,
    pub topology_lookahead: bool,
}

impl DualRepairOptions {
    pub const fn off() -> Self {
        Self {
            mode: DualRepairMode::Off,
            topology_lookahead: false,
        }
    }

    pub const fn coupled() -> Self {
        Self {
            mode: DualRepairMode::WholeMeshCoupled,
            topology_lookahead: true,
        }
    }

    /// Resolve configured options with optional environment-variable overrides.
    ///
    /// Precedence:
    /// 1. `EARTHMESH_CMRC_DUAL_REPAIR` (`off|none|0|false`, `per_component|ratio_only`,
    ///    `coupled|whole_mesh|1|true|on`) sets the preset and takes precedence over
    ///    the legacy trio.
    /// 2. Otherwise, the three legacy experimental flags
    ///    (`EARTHMESH_CMRC_DUAL_EDGE_REPAIR`, `EARTHMESH_CMRC_DUAL_EDGE_CV_REPAIR`,
    ///    `EARTHMESH_CMRC_DUAL_TOPOLOGY_LOOKAHEAD`) override `self` field-by-field
    ///    when present.
    pub fn resolve_with_env(self) -> Self {
        self.resolve_with_env_lookup(|key| std::env::var(key).ok())
    }

    fn resolve_with_env_lookup<F>(self, lookup: F) -> Self
    where
        F: Fn(&str) -> Option<String>,
    {
        if let Some(raw) = lookup("EARTHMESH_CMRC_DUAL_REPAIR") {
            let normalized = raw.trim().to_ascii_lowercase();
            match normalized.as_str() {
                "1" | "true" | "on" | "coupled" | "whole_mesh" => return Self::coupled(),
                "0" | "false" | "off" | "none" => return Self::off(),
                "per_component" | "ratio_only" => {
                    return Self {
                        mode: DualRepairMode::PerComponentRatioOnly,
                        topology_lookahead: false,
                    };
                }
                _ => return self,
            }
        }
        let mut out = self;
        let edge = lookup("EARTHMESH_CMRC_DUAL_EDGE_REPAIR").map(|v| v == "1");
        let cv = lookup("EARTHMESH_CMRC_DUAL_EDGE_CV_REPAIR").map(|v| v == "1");
        let look = lookup("EARTHMESH_CMRC_DUAL_TOPOLOGY_LOOKAHEAD").map(|v| v == "1");
        if edge.is_some() || cv.is_some() {
            let edge_on = edge.unwrap_or(out.mode != DualRepairMode::Off);
            let cv_on = cv.unwrap_or(out.mode == DualRepairMode::WholeMeshCoupled);
            out.mode = if !edge_on {
                DualRepairMode::Off
            } else if cv_on {
                DualRepairMode::WholeMeshCoupled
            } else {
                DualRepairMode::PerComponentRatioOnly
            };
        }
        if let Some(look_on) = look {
            out.topology_lookahead = look_on;
        }
        out
    }
}

fn adj_ratio_target(thresholds: &QualityThresholds) -> f64 {
    (thresholds.max_adjacent_resolution_ratio_warn * 0.995).max(1.0)
}

pub(super) fn effective_adj_ratio_limit(
    initial_max_adj: Option<f64>,
    thresholds: &QualityThresholds,
) -> f64 {
    let target = adj_ratio_target(thresholds);
    initial_max_adj.unwrap_or(1.0).max(target)
}

#[inline]
fn unit_corner(p: CartesianPoint) -> Option<CartesianPoint> {
    let n2 = p.x * p.x + p.y * p.y + p.z * p.z;
    if !n2.is_finite() || n2 <= 0.0 {
        return None;
    }
    if (n2 - 1.0).abs() <= 1.0e-12 {
        Some(p)
    } else {
        normalized_point(p)
    }
}

pub(super) fn dual_edge_metrics(cell: &VoronoiCell) -> Option<(f64, f64)> {
    let mut shortest = f64::INFINITY;
    let mut longest: f64 = 0.0;
    let mut sum = 0.0;
    let mut squares = 0.0;
    let n_corners = cell.corners.len();
    if n_corners == 0 {
        return None;
    }
    let first = unit_corner(cell.corners[0])?;
    let mut prev = first;
    for i in 0..n_corners {
        let b = if i + 1 < n_corners {
            unit_corner(cell.corners[i + 1])?
        } else {
            first
        };
        let length = arc_length_unit_sphere(prev, b);
        shortest = shortest.min(length);
        longest = longest.max(length);
        sum += length;
        squares += length * length;
        prev = b;
    }
    if !shortest.is_finite() || shortest <= 0.0 || !squares.is_finite() {
        return None;
    }
    let n = n_corners as f64;
    let mean = sum / n;
    let cv = (squares / n - mean * mean).max(0.0).sqrt() / mean;
    Some((longest / shortest, cv))
}

pub(super) fn dual_cell_metrics_and_area(
    site_pt: CartesianPoint,
    cell: &VoronoiCell,
) -> Option<(f64, f64, f64)> {
    let (ratio, cv, area, _) = voronoi_metrics_and_area_from_corners(site_pt, &cell.corners, None)?;
    Some((ratio, cv, area))
}

#[derive(Clone, Copy, Debug, Default)]
pub(super) struct DualRepairScore {
    pub(super) peak: f64,
    pub(super) max_cv: f64,
    pub(super) shape_loss: f64,
    pub(super) ratio_warnings: usize,
    pub(super) cv_warnings: usize,
}

impl DualRepairScore {
    pub(super) fn improves(
        &self,
        previous: &Self,
        joint: bool,
        ratio_limit: f64,
        cv_limit: f64,
    ) -> bool {
        let peak_limit = if joint {
            previous.peak.max(ratio_limit)
        } else {
            previous.peak
        };
        let cv_peak_limit = previous.max_cv.max(cv_limit);
        self.peak <= peak_limit
            && self.shape_loss < previous.shape_loss
            && (!joint
                || (self.max_cv <= cv_peak_limit
                    && self.ratio_warnings <= previous.ratio_warnings
                    && self.cv_warnings <= previous.cv_warnings))
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum DualLossMode {
    Normal,
    Polish,
    Minimax,
}

fn dual_cell_shape_loss(
    ratio: f64,
    cv: f64,
    ratio_limit: f64,
    cv_limit: f64,
    mode: DualLossMode,
) -> f64 {
    match mode {
        DualLossMode::Minimax => {
            let r_base = ratio_limit * 0.60;
            let cv_base = cv_limit * 0.715;
            let dr = (ratio / r_base - 1.0).max(0.0);
            let dc = (cv / cv_base - 1.0).max(0.0);
            2.0e4 * dr.powi(4) + 50.0 * dr * dr + 2.0e5 * dc.powi(4) + 200.0 * dc * dc
        }
        DualLossMode::Polish => {
            let r_target = ratio_limit * 0.96;
            let cv_target = cv_limit * 0.96;
            let r_soft = ratio_limit * 0.85;
            let cv_soft = cv_limit * 0.88;
            500.0 * (ratio / r_target - 1.0).max(0.0).powi(2)
                + 1.0 * (ratio / r_soft - 1.0).max(0.0).powi(2)
                + 2000.0 * (cv / cv_target - 1.0).max(0.0).powi(2)
                + 1.0 * (cv / cv_soft - 1.0).max(0.0).powi(2)
        }
        DualLossMode::Normal => {
            let r_soft = ratio_limit * 0.80;
            let cv_soft = cv_limit * 0.80;
            40.0 * (ratio / ratio_limit - 1.0).max(0.0).powi(2)
                + 2.0 * (ratio / r_soft - 1.0).max(0.0).powi(2)
                + 60.0 * (cv / cv_limit - 1.0).max(0.0).powi(2)
                + 3.0 * (cv / cv_soft - 1.0).max(0.0).powi(2)
        }
    }
}

#[derive(Clone, Copy, Debug)]
struct PatchEvalResult {
    smooth_loss: f64,
    score: DualRepairScore,
    max_adj_ratio: f64,
    adj_warnings: usize,
    angles_ok: bool,
    adj_ok: bool,
}

fn patch_eval_improves(
    next: &PatchEvalResult,
    before: &PatchEvalResult,
    ratio_limit: f64,
    cv_limit: f64,
) -> bool {
    if next.adj_warnings > before.adj_warnings
        || next.score.ratio_warnings > before.score.ratio_warnings
        || next.score.cv_warnings > before.score.cv_warnings
        || next.score.peak > before.score.peak.max(ratio_limit)
        || next.score.max_cv > before.score.max_cv.max(cv_limit)
    {
        return false;
    }
    if next.adj_warnings < before.adj_warnings
        || (before.adj_warnings > 0 && next.max_adj_ratio < before.max_adj_ratio - 1.0e-4)
    {
        return true;
    }
    next.score
        .improves(&before.score, true, ratio_limit, cv_limit)
        && next.score.shape_loss < before.score.shape_loss - 1.0e-10
}

fn triangle_circumcenter(verts: &[CartesianPoint], tri: [usize; 3]) -> Option<CartesianPoint> {
    let points = tri.map(|corner| verts[corner]);
    let barycentre = CartesianPoint::new(
        (points[0].x + points[1].x + points[2].x) / 3.0,
        (points[0].y + points[1].y + points[2].y) / 3.0,
        (points[0].z + points[1].z + points[2].z) / 3.0,
    );
    normalized_point(spherical_circumcenter_from_barycenter(barycentre, points)?)
}

fn dual_cell_angle_dev_loss(
    corners: &[CartesianPoint],
    mode: DualLossMode,
    angle_dev_warn_deg: f64,
) -> Option<f64> {
    let n = corners.len();
    if n < 3 {
        return None;
    }
    let reg_deg = 180.0 * (n as f64 - 2.0) / n as f64;
    let scale = (angle_dev_warn_deg / 35.0).max(0.1);
    let (soft_deg, weight) = match mode {
        DualLossMode::Minimax => (24.0 * scale, 0.25),
        DualLossMode::Normal => (26.0 * scale, 0.05),
        DualLossMode::Polish => (28.0 * scale, 0.02),
    };
    let mut pen = 0.0;
    for i in 0..n {
        let p = unit_corner(corners[i])?;
        let prev = unit_corner(corners[(i + n - 1) % n])?;
        let next = unit_corner(corners[(i + 1) % n])?;
        let t1 = add_points(prev, scale_point(p, -dot(prev, p)));
        let t2 = add_points(next, scale_point(p, -dot(next, p)));
        let l1 = magnitude(t1);
        let l2 = magnitude(t2);
        if !l1.is_finite() || l1 <= 0.0 || !l2.is_finite() || l2 <= 0.0 {
            return None;
        }
        let cos_a = (dot(t1, t2) / (l1 * l2)).clamp(-1.0, 1.0);
        let ang_deg = cos_a.acos().to_degrees();
        let excess = ((ang_deg - reg_deg).abs() - soft_deg).max(0.0);
        pen += weight * excess * excess;
    }
    pen.is_finite().then_some(pen)
}

fn voronoi_metrics_and_area_from_corners(
    site_pt: CartesianPoint,
    corners: &[CartesianPoint],
    angle_penalty: Option<(DualLossMode, f64)>,
) -> Option<(f64, f64, f64, f64)> {
    let p0 = normalized_point(site_pt)?;
    let n_corners = corners.len();
    if n_corners < 3 {
        return None;
    }
    let mut shortest = f64::INFINITY;
    let mut longest: f64 = 0.0;
    let mut sum = 0.0;
    let mut squares = 0.0;
    let mut area = 0.0;
    let first = unit_corner(corners[0])?;
    let mut prev = first;
    for i in 0..n_corners {
        let b = if i + 1 < n_corners {
            unit_corner(corners[i + 1])?
        } else {
            first
        };
        let length = arc_length_unit_sphere(prev, b);
        shortest = shortest.min(length);
        longest = longest.max(length);
        sum += length;
        squares += length * length;
        let num = dot(p0, cross(prev, b)).abs();
        let den = 1.0 + dot(p0, prev) + dot(prev, b) + dot(b, p0);
        area += 2.0 * num.atan2(den);
        prev = b;
    }
    if !shortest.is_finite()
        || shortest <= 0.0
        || !squares.is_finite()
        || !area.is_finite()
        || area <= 0.0
    {
        return None;
    }
    let dual_angle_pen = match angle_penalty {
        Some((mode, angle_dev_warn_deg)) => {
            dual_cell_angle_dev_loss(corners, mode, angle_dev_warn_deg)?
        }
        None => 0.0,
    };
    let n = n_corners as f64;
    let mean = sum / n;
    let cv = (squares / n - mean * mean).max(0.0).sqrt() / mean;
    Some((longest / shortest, cv, area, dual_angle_pen))
}

fn eval_cell_from_faces<F>(
    site_pt: CartesianPoint,
    faces: &[usize],
    angle_penalty: Option<(DualLossMode, f64)>,
    mut get_cc: F,
) -> Option<(f64, f64, f64, f64)>
where
    F: FnMut(usize) -> Option<CartesianPoint>,
{
    let n = faces.len();
    if n < 3 {
        return None;
    }
    if n <= 16 {
        let mut buf = [CartesianPoint::new(0.0, 0.0, 0.0); 16];
        for (dst, &f) in buf[..n].iter_mut().zip(faces) {
            *dst = get_cc(f)?;
        }
        voronoi_metrics_and_area_from_corners(site_pt, &buf[..n], angle_penalty)
    } else {
        let mut vec = Vec::with_capacity(n);
        for &f in faces {
            vec.push(get_cc(f)?);
        }
        voronoi_metrics_and_area_from_corners(site_pt, &vec, angle_penalty)
    }
}

struct DualMeshCache {
    triangles: Vec<[usize; 3]>,
    cell_faces: Vec<Vec<usize>>,
}

impl DualMeshCache {
    fn build(
        mesh: &MeshState,
        site_seed: &[Option<usize>],
        edge_sites: &BTreeSet<usize>,
    ) -> Option<Self> {
        let n_verts = mesh.vertices().len();
        let mut is_edge = vec![false; n_verts];
        for &site in edge_sites {
            if site < n_verts {
                is_edge[site] = true;
            }
        }
        let triangles = mesh.triangles().to_vec();
        let cell_faces = (0..n_verts)
            .into_par_iter()
            .map(|site| {
                if is_edge[site] {
                    return Some(Vec::new());
                }
                let Some(seed) = site_seed[site] else {
                    return Some(Vec::new());
                };
                let mut ring = mesh.triangle_fan_from(site, seed).ok()?;
                if let Some((start, _)) = ring.iter().enumerate().min_by_key(|(_, &t)| t) {
                    ring.rotate_left(start);
                }
                Some(ring)
            })
            .collect::<Option<Vec<_>>>()?;

        Some(Self {
            triangles,
            cell_faces,
        })
    }
}

fn smooth_angle_penalty_params(
    min_deg: f64,
    max_deg: f64,
    mode: DualLossMode,
) -> (f64, f64, f64, f64, f64, f64) {
    match mode {
        DualLossMode::Minimax => (
            min_deg + 0.018,
            max_deg - 0.018,
            min_deg + 1.0,
            max_deg - 1.0,
            350.0,
            1.0e8,
        ),
        DualLossMode::Polish => (
            min_deg + 0.008,
            max_deg - 0.008,
            min_deg + 0.03,
            max_deg - 0.03,
            1.0,
            1.0e7,
        ),
        DualLossMode::Normal => (
            min_deg + 0.005,
            max_deg - 0.005,
            min_deg + 0.05,
            max_deg - 0.05,
            50.0,
            1.0e7,
        ),
    }
}

fn smooth_angle_penalty_from_tris(
    verts: &[CartesianPoint],
    tris: &[[usize; 3]],
    min_deg: f64,
    max_deg: f64,
    mode: DualLossMode,
    override_vert: Option<(usize, CartesianPoint)>,
) -> Option<(f64, bool)> {
    let (lo_wall, hi_wall, lo_s, hi_s, soft_w, wall_w) =
        smooth_angle_penalty_params(min_deg, max_deg, mode);
    let strict_lo = min_deg + 0.0005;
    let strict_hi = max_deg - 0.0005;
    let mut penalty = 0.0;
    let mut all_strict = true;
    for &tri in tris {
        let pts = tri.map(|site| match override_vert {
            Some((ov, pt)) if site == ov => pt,
            _ => verts[site],
        });
        let angles = spherical_triangle_angles(pts)?;
        for angle in angles {
            if !angle.is_finite() {
                return None;
            }
            if angle < strict_lo || angle > strict_hi {
                all_strict = false;
            }
            let lo_v = (lo_wall - angle).max(0.0);
            let hi_v = (angle - hi_wall).max(0.0);
            let lo_b = (lo_s - angle).max(0.0);
            let hi_b = (angle - hi_s).max(0.0);
            penalty +=
                wall_w * (lo_v.powi(3) + hi_v.powi(3)) + soft_w * (lo_b * lo_b + hi_b * hi_b);
        }
    }
    Some((penalty, all_strict))
}

#[cfg(test)]
fn smooth_angle_penalty(
    mesh: &MeshState,
    faces: &[usize],
    min_deg: f64,
    max_deg: f64,
    mode: DualLossMode,
) -> Option<f64> {
    let live_tris: Vec<[usize; 3]> = faces
        .iter()
        .copied()
        .filter(|&face| mesh.is_triangle_live(face))
        .map(|face| mesh.triangles()[face])
        .collect();
    smooth_angle_penalty_from_tris(mesh.vertices(), &live_tris, min_deg, max_deg, mode, None)
        .map(|(penalty, _)| penalty)
}

fn angles_strictly_inside(mesh: &MeshState, faces: &[usize], min_deg: f64, max_deg: f64) -> bool {
    let lo = min_deg + 0.0005;
    let hi = max_deg - 0.0005;
    angle_range(mesh, faces.iter().copied()).is_some_and(|(mn, mx)| mn >= lo && mx <= hi)
}

fn local_vertex_edge_scale(mesh: &MeshState, site: usize, faces: &[usize]) -> Option<f64> {
    let center = mesh.vertices()[site];
    let mut min_len = f64::INFINITY;
    for &face in faces {
        if !mesh.is_triangle_live(face) {
            continue;
        }
        for other in mesh.triangles()[face] {
            if other == site {
                continue;
            }
            let len = arc_length_unit_sphere(center, mesh.vertices()[other]);
            if len.is_finite() && len > 0.0 {
                min_len = min_len.min(len);
            }
        }
    }
    (min_len.is_finite() && min_len > 0.0).then_some(min_len)
}

#[derive(Clone, Copy, Debug, Default)]
struct GsCellMetrics {
    metrics: Option<(f64, f64)>,
    area: Option<f64>,
}

#[derive(Clone, Copy, Debug)]
enum GsAdjTarget {
    Seed(usize),
    External(u32),
}

fn gs_cell_area(
    site_pt: CartesianPoint,
    cell_face_ids: &[u32],
    gs_face_cc: &[Option<CartesianPoint>],
) -> Option<f64> {
    let p0 = normalized_point(site_pt)?;
    let n_corners = cell_face_ids.len();
    if n_corners < 3 {
        return None;
    }
    let mut stack = [CartesianPoint::new(0.0, 0.0, 0.0); 16];
    let mut heap = Vec::new();
    let corners: &[CartesianPoint] = if n_corners <= 16 {
        for (dst, &gf) in stack[..n_corners].iter_mut().zip(cell_face_ids) {
            *dst = gs_face_cc[gf as usize]?;
        }
        &stack[..n_corners]
    } else {
        heap.reserve(n_corners);
        for &gf in cell_face_ids {
            heap.push(gs_face_cc[gf as usize]?);
        }
        &heap
    };
    let mut area_acc = 0.0;
    for (&a, &b) in corners.iter().zip(corners.iter().cycle().skip(1)) {
        let num = dot(p0, cross(a, b)).abs();
        let den = 1.0 + dot(p0, a) + dot(a, b) + dot(b, p0);
        area_acc += 2.0 * num.atan2(den);
    }
    (area_acc.is_finite() && area_acc > 0.0).then_some(area_acc)
}

fn eval_gs_cell(
    site_pt: CartesianPoint,
    cell_face_ids: &[u32],
    gs_face_cc: &[Option<CartesianPoint>],
    need_area: bool,
) -> GsCellMetrics {
    let n_corners = cell_face_ids.len();
    if n_corners < 3 {
        return GsCellMetrics::default();
    }
    let mut buf = [CartesianPoint::new(0.0, 0.0, 0.0); 16];
    let mut heap_buf = Vec::new();
    let corners: &[CartesianPoint] = if n_corners <= 16 {
        for (dst, &gf) in buf[..n_corners].iter_mut().zip(cell_face_ids) {
            let Some(cc) = gs_face_cc[gf as usize] else {
                return GsCellMetrics::default();
            };
            *dst = cc;
        }
        &buf[..n_corners]
    } else {
        heap_buf.reserve(n_corners);
        for &gf in cell_face_ids {
            let Some(cc) = gs_face_cc[gf as usize] else {
                return GsCellMetrics::default();
            };
            heap_buf.push(cc);
        }
        &heap_buf
    };

    let mut shortest = f64::INFINITY;
    let mut longest: f64 = 0.0;
    let mut sum = 0.0;
    let mut squares = 0.0;
    for (&a, &b) in corners.iter().zip(corners.iter().cycle().skip(1)) {
        let length = arc_length_unit_sphere(a, b);
        shortest = shortest.min(length);
        longest = longest.max(length);
        sum += length;
        squares += length * length;
    }
    let metrics = if !shortest.is_finite() || shortest <= 0.0 || !squares.is_finite() {
        None
    } else {
        let n = n_corners as f64;
        let mean = sum / n;
        let cv = (squares / n - mean * mean).max(0.0).sqrt() / mean;
        Some((longest / shortest, cv))
    };

    let area = if need_area {
        gs_cell_area(site_pt, cell_face_ids, gs_face_cc)
    } else {
        None
    };

    GsCellMetrics { metrics, area }
}

struct GsDualState {
    gs_sites: Vec<usize>,
    gs_faces: Vec<usize>,
    gs_cell_face_offsets: Vec<u32>,
    gs_cell_face_data: Vec<u32>,
    mov_face_offsets: Vec<u32>,
    mov_face_data: Vec<u32>,
    mov_seed_offsets: Vec<u32>,
    mov_seed_data: Vec<u32>,
    mov_adj_offsets: Vec<u32>,
    mov_adj_data: Vec<(usize, GsAdjTarget)>,
    gs_face_cc: Vec<Option<CartesianPoint>>,
    gs_cell_metrics: Vec<GsCellMetrics>,
}

impl GsDualState {
    #[allow(clippy::too_many_arguments)]
    fn build(
        verts: &[CartesianPoint],
        cache: &DualMeshCache,
        movable: &[usize],
        vertex_faces: &[Vec<usize>],
        vertex_seeds: &[Vec<(usize, usize)>],
        vertex_neighbors: &[Vec<usize>],
        site_seed: &[Option<usize>],
        is_edge: &[bool],
    ) -> Self {
        let n_verts = verts.len();
        let n_tris = cache.triangles.len();
        let mut site_to_gs = vec![u32::MAX; n_verts];
        let mut gs_sites = Vec::new();
        let mut push_gs_site = |s: usize| -> u32 {
            if site_to_gs[s] == u32::MAX {
                let id = gs_sites.len() as u32;
                site_to_gs[s] = id;
                gs_sites.push(s);
                id
            } else {
                site_to_gs[s]
            }
        };

        for u_seeds in vertex_seeds {
            for &(s, _) in u_seeds {
                push_gs_site(s);
                for &nb in &vertex_neighbors[s] {
                    if !is_edge[nb] && site_seed[nb].is_some() {
                        push_gs_site(nb);
                    }
                }
            }
        }

        let mut face_to_gs = vec![u32::MAX; n_tris];
        let mut gs_faces = Vec::new();
        let mut gs_cell_face_offsets = Vec::with_capacity(gs_sites.len() + 1);
        let mut gs_cell_face_data = Vec::new();
        gs_cell_face_offsets.push(0);
        for &s in &gs_sites {
            for &f in &cache.cell_faces[s] {
                let gf = if face_to_gs[f] == u32::MAX {
                    let id = gs_faces.len() as u32;
                    face_to_gs[f] = id;
                    gs_faces.push(f);
                    id
                } else {
                    face_to_gs[f]
                };
                gs_cell_face_data.push(gf);
            }
            gs_cell_face_offsets.push(gs_cell_face_data.len() as u32);
        }

        let mut mov_face_offsets = Vec::with_capacity(movable.len() + 1);
        let mut mov_face_data = Vec::new();
        mov_face_offsets.push(0);
        for &site in movable {
            for &f in &vertex_faces[site] {
                let gf = face_to_gs[f];
                if gf != u32::MAX {
                    mov_face_data.push(gf);
                }
            }
            mov_face_offsets.push(mov_face_data.len() as u32);
        }

        let mut mov_seed_offsets = Vec::with_capacity(movable.len() + 1);
        let mut mov_seed_data = Vec::new();
        let mut mov_adj_offsets = Vec::with_capacity(movable.len() + 1);
        let mut mov_adj_data = Vec::new();
        mov_seed_offsets.push(0);
        mov_adj_offsets.push(0);

        let mut seed_local_idx = vec![u32::MAX; gs_sites.len()];
        let mut seen_pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
        for u_seeds in vertex_seeds {
            for (local_i, &(s, _)) in u_seeds.iter().enumerate() {
                let gs_s = site_to_gs[s];
                seed_local_idx[gs_s as usize] = local_i as u32;
                mov_seed_data.push(gs_s);
            }
            seen_pairs.clear();
            for (ia, &(s, _)) in u_seeds.iter().enumerate() {
                for &nb in &vertex_neighbors[s] {
                    if is_edge[nb] || !seen_pairs.insert((s.min(nb), s.max(nb))) {
                        continue;
                    }
                    if site_seed[nb].is_none() {
                        continue;
                    }
                    let gs_nb = site_to_gs[nb];
                    let target_idx = seed_local_idx[gs_nb as usize];
                    let target = if target_idx != u32::MAX {
                        GsAdjTarget::Seed(target_idx as usize)
                    } else {
                        GsAdjTarget::External(gs_nb)
                    };
                    mov_adj_data.push((ia, target));
                }
            }
            for &(s, _) in u_seeds {
                seed_local_idx[site_to_gs[s] as usize] = u32::MAX;
            }
            mov_seed_offsets.push(mov_seed_data.len() as u32);
            mov_adj_offsets.push(mov_adj_data.len() as u32);
        }

        let mut state = Self {
            gs_sites,
            gs_faces,
            gs_cell_face_offsets,
            gs_cell_face_data,
            mov_face_offsets,
            mov_face_data,
            mov_seed_offsets,
            mov_seed_data,
            mov_adj_offsets,
            mov_adj_data,
            gs_face_cc: Vec::new(),
            gs_cell_metrics: Vec::new(),
        };
        state.refresh_all(verts, &cache.triangles);
        state
    }

    fn refresh_all(&mut self, verts: &[CartesianPoint], triangles: &[[usize; 3]]) {
        self.gs_face_cc = self
            .gs_faces
            .par_iter()
            .map(|&f| triangle_circumcenter(verts, triangles[f]))
            .collect();
        self.gs_cell_metrics = (0..self.gs_sites.len())
            .into_par_iter()
            .map(|gs_idx| {
                let s = self.gs_cell_face_offsets[gs_idx] as usize;
                let e = self.gs_cell_face_offsets[gs_idx + 1] as usize;
                let site = self.gs_sites[gs_idx];
                eval_gs_cell(
                    verts[site],
                    &self.gs_cell_face_data[s..e],
                    &self.gs_face_cc,
                    true,
                )
            })
            .collect();
    }
}

#[cfg(test)]
fn score_dual_cells(
    mesh: &MeshState,
    seeds: &[(usize, usize)],
    thresholds: &QualityThresholds,
    joint: bool,
    mode: DualLossMode,
) -> Option<DualRepairScore> {
    let ratio_limit = thresholds.aspect_ratio_warn;
    let cv_limit = thresholds.cell_edge_cv_warn;
    let mut score = DualRepairScore::default();
    for &(site, seed) in seeds {
        let (ratio, cv) = dual_edge_metrics(&mesh.voronoi_cell_from(site, seed).ok()?)?;
        score.peak = score.peak.max(ratio);
        score.max_cv = score.max_cv.max(cv);
        if joint {
            score.shape_loss += dual_cell_shape_loss(ratio, cv, ratio_limit, cv_limit, mode);
            score.ratio_warnings += usize::from(ratio > ratio_limit);
            score.cv_warnings += usize::from(cv > cv_limit);
        } else {
            score.shape_loss += (ratio - ratio_limit).max(0.0).powi(2);
        }
    }
    Some(score)
}

fn voronoi_cell_area(p0: CartesianPoint, cell: &VoronoiCell) -> Option<f64> {
    let n_corners = cell.corners.len();
    if n_corners == 0 {
        return None;
    }
    let mut area = 0.0;
    let first = unit_corner(cell.corners[0])?;
    let mut prev = first;
    for i in 0..n_corners {
        let b = if i + 1 < n_corners {
            unit_corner(cell.corners[i + 1])?
        } else {
            first
        };
        let num = dot(p0, cross(prev, b)).abs();
        let den = 1.0 + dot(p0, prev) + dot(prev, b) + dot(b, p0);
        area += 2.0 * num.atan2(den);
        prev = b;
    }
    (area.is_finite() && area > 0.0).then_some(area)
}

fn voronoi_area(mesh: &MeshState, site: usize, seed: usize) -> Option<f64> {
    let cell = mesh.voronoi_cell_from(site, seed).ok()?;
    let p0 = normalized_point(mesh.vertices()[site])?;
    voronoi_cell_area(p0, &cell)
}

fn adj_ratio_penalty_term(ratio: f64, adj_limit: f64, mode: DualLossMode) -> f64 {
    let (hard, soft, hard_w, soft_w) = match mode {
        DualLossMode::Minimax => (
            (adj_limit - 0.006).max(1.0),
            (adj_limit - 0.038).max(1.0),
            1.0e6,
            50.0,
        ),
        DualLossMode::Polish => (
            (adj_limit - 0.005).max(1.0),
            (adj_limit - 0.025).max(1.0),
            1.0e8,
            200.0,
        ),
        DualLossMode::Normal => (
            (adj_limit - 0.002).max(1.0),
            (adj_limit - 0.02).max(1.0),
            1.0e5,
            20.0,
        ),
    };
    let r_hard = (ratio - hard).max(0.0);
    let r_soft = (ratio - soft).max(0.0);
    hard_w * r_hard.powi(3) + soft_w * r_soft * r_soft
}

#[cfg(test)]
fn collect_local_adj_ratios(
    mesh: &MeshState,
    seeds: &[(usize, usize)],
    vertex_neighbors: &[Vec<usize>],
    site_seed: &[Option<usize>],
    edge_sites: &BTreeSet<usize>,
) -> Option<Vec<f64>> {
    let mut areas: BTreeMap<usize, f64> = BTreeMap::new();
    for &(site, seed) in seeds {
        areas.insert(site, voronoi_area(mesh, site, seed)?);
    }
    let mut seen_pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut ratios = Vec::new();
    for &(site, _) in seeds {
        let ac = areas[&site];
        for &nb in &vertex_neighbors[site] {
            if edge_sites.contains(&nb) || !seen_pairs.insert((site.min(nb), site.max(nb))) {
                continue;
            }
            let Some(seed_nb) = site_seed[nb] else {
                continue;
            };
            let an = if let Some(&cached) = areas.get(&nb) {
                cached
            } else {
                let area = voronoi_area(mesh, nb, seed_nb)?;
                areas.insert(nb, area);
                area
            };
            ratios.push((ac.max(an) / ac.min(an)).sqrt());
        }
    }
    Some(ratios)
}

#[cfg(test)]
fn local_adj_stats(
    mesh: &MeshState,
    seeds: &[(usize, usize)],
    vertex_neighbors: &[Vec<usize>],
    site_seed: &[Option<usize>],
    edge_sites: &BTreeSet<usize>,
    adj_warn_limit: f64,
) -> Option<(f64, usize)> {
    let ratios = collect_local_adj_ratios(mesh, seeds, vertex_neighbors, site_seed, edge_sites)?;
    let mut max_adj = 1.0_f64;
    let mut warnings = 0usize;
    for r in ratios {
        max_adj = max_adj.max(r);
        warnings += usize::from(r > adj_warn_limit);
    }
    Some((max_adj, warnings))
}

#[cfg(test)]
fn smooth_adjacent_resolution_penalty(
    mesh: &MeshState,
    seeds: &[(usize, usize)],
    vertex_neighbors: &[Vec<usize>],
    site_seed: &[Option<usize>],
    edge_sites: &BTreeSet<usize>,
    adj_limit: f64,
    mode: DualLossMode,
) -> Option<f64> {
    let ratios = collect_local_adj_ratios(mesh, seeds, vertex_neighbors, site_seed, edge_sites)?;
    let mut penalty = 0.0;
    for r in ratios {
        penalty += adj_ratio_penalty_term(r, adj_limit, mode);
    }
    penalty.is_finite().then_some(penalty)
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn eval_dual_and_adj_loss(
    mesh: &MeshState,
    seeds: &[(usize, usize)],
    vertex_neighbors: &[Vec<usize>],
    site_seed: &[Option<usize>],
    edge_sites: &BTreeSet<usize>,
    adj_limit: f64,
    thresholds: &QualityThresholds,
    mode: DualLossMode,
) -> Option<f64> {
    let ratio_limit = thresholds.aspect_ratio_warn;
    let cv_limit = thresholds.cell_edge_cv_warn;
    let mut shape_loss = 0.0;
    let mut areas: BTreeMap<usize, f64> = BTreeMap::new();
    for &(site, seed) in seeds {
        let cell = mesh.voronoi_cell_from(site, seed).ok()?;
        let (ratio, cv) = dual_edge_metrics(&cell)?;
        shape_loss += dual_cell_shape_loss(ratio, cv, ratio_limit, cv_limit, mode);
        shape_loss +=
            dual_cell_angle_dev_loss(&cell.corners, mode, thresholds.angle_deviation_warn_deg)?;
        let p0 = normalized_point(mesh.vertices()[site])?;
        areas.insert(site, voronoi_cell_area(p0, &cell)?);
    }
    let mut seen_pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut adj_penalty = 0.0;
    for &(site, _) in seeds {
        let ac = areas[&site];
        for &nb in &vertex_neighbors[site] {
            if edge_sites.contains(&nb) || !seen_pairs.insert((site.min(nb), site.max(nb))) {
                continue;
            }
            let Some(seed_nb) = site_seed[nb] else {
                continue;
            };
            let an = if let Some(&cached) = areas.get(&nb) {
                cached
            } else {
                let area = voronoi_area(mesh, nb, seed_nb)?;
                areas.insert(nb, area);
                area
            };
            let r = (ac.max(an) / ac.min(an)).sqrt();
            adj_penalty += adj_ratio_penalty_term(r, adj_limit, mode);
        }
    }
    let total = shape_loss + adj_penalty;
    total.is_finite().then_some(total)
}

pub(super) fn max_adjacent_resolution_ratio(
    mesh: &MeshState,
    edge_sites: &BTreeSet<usize>,
) -> Option<f64> {
    let n_verts = mesh.vertices().len();
    let mut is_edge = vec![false; n_verts];
    for &site in edge_sites {
        if site < n_verts {
            is_edge[site] = true;
        }
    }
    let mut site_seed: Vec<Option<usize>> = vec![None; n_verts];
    for face in mesh.active_triangle_slots() {
        for site in mesh.triangles()[face] {
            site_seed[site].get_or_insert(face);
        }
    }
    let areas: Vec<Option<f64>> = (0..n_verts)
        .into_par_iter()
        .map(|site| {
            if is_edge[site] {
                return Some(None);
            }
            let Some(seed) = site_seed[site] else {
                return Some(None);
            };
            voronoi_area(mesh, site, seed).map(Some)
        })
        .collect::<Option<Vec<Option<f64>>>>()?;
    let max_ratio = mesh
        .triangles()
        .par_chunks(4096)
        .enumerate()
        .map(|(chunk, triangles)| {
            let start = chunk * 4096;
            let mut local_max = 1.0_f64;
            for (offset, &[a, b, c]) in triangles.iter().enumerate() {
                if !mesh.is_triangle_live(start + offset) {
                    continue;
                }
                for (u, v) in [(a, b), (b, c), (c, a)] {
                    if let (Some(au), Some(av)) = (areas[u], areas[v]) {
                        local_max = local_max.max((au.max(av) / au.min(av)).sqrt());
                    }
                }
            }
            local_max
        })
        .reduce(|| 1.0_f64, f64::max);
    Some(max_ratio)
}

type DualGsCertifyFn<'a> = dyn FnMut(&MeshState, &[usize]) -> bool + 'a;
type DualCertifyFn<'a> = dyn FnMut(&MeshState, &[usize]) -> Result<(), String> + 'a;

fn cached_cell_edge_metrics(
    verts: &[CartesianPoint],
    cache: &DualMeshCache,
    site: usize,
) -> Option<(f64, f64)> {
    let faces = &cache.cell_faces[site];
    let n_corners = faces.len();
    if n_corners < 3 {
        return None;
    }
    let mut shortest = f64::INFINITY;
    let mut longest: f64 = 0.0;
    let mut sum = 0.0;
    let mut squares = 0.0;
    if n_corners <= 16 {
        let mut buf = [CartesianPoint::new(0.0, 0.0, 0.0); 16];
        for (dst, &f) in buf[..n_corners].iter_mut().zip(faces) {
            *dst = triangle_circumcenter(verts, cache.triangles[f])?;
        }
        for (&a, &b) in buf[..n_corners]
            .iter()
            .zip(buf[..n_corners].iter().cycle().skip(1))
        {
            let length = arc_length_unit_sphere(a, b);
            shortest = shortest.min(length);
            longest = longest.max(length);
            sum += length;
            squares += length * length;
        }
    } else {
        let mut corners = Vec::with_capacity(n_corners);
        for &f in faces {
            corners.push(triangle_circumcenter(verts, cache.triangles[f])?);
        }
        for (&a, &b) in corners.iter().zip(corners.iter().cycle().skip(1)) {
            let length = arc_length_unit_sphere(a, b);
            shortest = shortest.min(length);
            longest = longest.max(length);
            sum += length;
            squares += length * length;
        }
    }
    if !shortest.is_finite() || shortest <= 0.0 || !squares.is_finite() {
        return None;
    }
    let n = n_corners as f64;
    let mean = sum / n;
    let cv = (squares / n - mean * mean).max(0.0).sqrt() / mean;
    Some((longest / shortest, cv))
}

fn score_dual_cells_cached(
    verts: &[CartesianPoint],
    cache: &DualMeshCache,
    seeds: &[(usize, usize)],
    thresholds: &QualityThresholds,
    joint: bool,
    mode: DualLossMode,
) -> Option<DualRepairScore> {
    let ratio_limit = thresholds.aspect_ratio_warn;
    let cv_limit = thresholds.cell_edge_cv_warn;
    let metrics_vec: Vec<(f64, f64)> = if seeds.len() >= 128 {
        seeds
            .par_iter()
            .map(|&(site, _)| cached_cell_edge_metrics(verts, cache, site))
            .collect::<Option<Vec<_>>>()?
    } else {
        let mut out = Vec::with_capacity(seeds.len());
        for &(site, _) in seeds {
            out.push(cached_cell_edge_metrics(verts, cache, site)?);
        }
        out
    };
    let mut score = DualRepairScore::default();
    for (ratio, cv) in metrics_vec {
        score.peak = score.peak.max(ratio);
        score.max_cv = score.max_cv.max(cv);
        if joint {
            score.shape_loss += dual_cell_shape_loss(ratio, cv, ratio_limit, cv_limit, mode);
            score.ratio_warnings += usize::from(ratio > ratio_limit);
            score.cv_warnings += usize::from(cv > cv_limit);
        } else {
            score.shape_loss += (ratio - ratio_limit).max(0.0).powi(2);
        }
    }
    Some(score)
}

fn collect_local_adj_ratios_cached(
    verts: &[CartesianPoint],
    cache: &DualMeshCache,
    seeds: &[(usize, usize)],
    vertex_neighbors: &[Vec<usize>],
    site_seed: &[Option<usize>],
    edge_sites: &BTreeSet<usize>,
) -> Option<Vec<f64>> {
    let mut seen_sites = BTreeSet::new();
    let mut sites = Vec::with_capacity(seeds.len() * 2);
    for &(site, _) in seeds {
        if seen_sites.insert(site) {
            sites.push(site);
        }
    }
    let mut seen_pairs: BTreeSet<(usize, usize)> = BTreeSet::new();
    let mut pair_indices: Vec<(usize, usize)> = Vec::new();
    let mut site_pos: BTreeMap<usize, usize> =
        sites.iter().enumerate().map(|(i, &s)| (s, i)).collect();
    for &(site, _) in seeds {
        let ia = site_pos[&site];
        for &nb in &vertex_neighbors[site] {
            if edge_sites.contains(&nb) || !seen_pairs.insert((site.min(nb), site.max(nb))) {
                continue;
            }
            if site_seed[nb].is_none() {
                continue;
            }
            let ib = if let Some(&idx) = site_pos.get(&nb) {
                idx
            } else {
                let idx = sites.len();
                sites.push(nb);
                site_pos.insert(nb, idx);
                idx
            };
            pair_indices.push((ia, ib));
        }
    }

    let areas: Vec<f64> = if sites.len() >= 128 {
        sites
            .par_iter()
            .map(|&site| {
                let (_, _, area, _) =
                    eval_cell_from_faces(verts[site], &cache.cell_faces[site], None, |f| {
                        triangle_circumcenter(verts, cache.triangles[f])
                    })?;
                Some(area)
            })
            .collect::<Option<Vec<f64>>>()?
    } else {
        let mut out = Vec::with_capacity(sites.len());
        for &site in &sites {
            let (_, _, area, _) =
                eval_cell_from_faces(verts[site], &cache.cell_faces[site], None, |f| {
                    triangle_circumcenter(verts, cache.triangles[f])
                })?;
            out.push(area);
        }
        out
    };

    let mut ratios = Vec::with_capacity(pair_indices.len());
    for (ia, ib) in pair_indices {
        let ac = areas[ia];
        let an = areas[ib];
        ratios.push((ac.max(an) / ac.min(an)).sqrt());
    }
    Some(ratios)
}

fn local_adj_stats_cached(
    verts: &[CartesianPoint],
    cache: &DualMeshCache,
    seeds: &[(usize, usize)],
    vertex_neighbors: &[Vec<usize>],
    site_seed: &[Option<usize>],
    edge_sites: &BTreeSet<usize>,
    adj_warn_limit: f64,
) -> Option<(f64, usize)> {
    let ratios = collect_local_adj_ratios_cached(
        verts,
        cache,
        seeds,
        vertex_neighbors,
        site_seed,
        edge_sites,
    )?;
    let mut max_adj = 1.0_f64;
    let mut warnings = 0usize;
    for r in ratios {
        max_adj = max_adj.max(r);
        warnings += usize::from(r > adj_warn_limit);
    }
    Some((max_adj, warnings))
}

fn local_adjacent_resolution_ok_cached(
    verts: &[CartesianPoint],
    cache: &DualMeshCache,
    seeds: &[(usize, usize)],
    vertex_neighbors: &[Vec<usize>],
    site_seed: &[Option<usize>],
    edge_sites: &BTreeSet<usize>,
    adj_limit: f64,
) -> bool {
    collect_local_adj_ratios_cached(verts, cache, seeds, vertex_neighbors, site_seed, edge_sites)
        .is_some_and(|ratios| ratios.into_iter().all(|r| r <= adj_limit))
}

#[allow(clippy::too_many_arguments)]
fn run_dual_gs_sweep_cached(
    mesh: &mut MeshState,
    cache: &DualMeshCache,
    gs: &mut GsDualState,
    movable: &[usize],
    vertex_faces: &[Vec<usize>],
    initial_positions: &[CartesianPoint],
    initial_scales: &[f64],
    max_disp_frac: f64,
    contract: AngleContractId,
    thresholds: &QualityThresholds,
    mut certify: Option<&mut DualGsCertifyFn<'_>>,
) -> usize {
    let window = AngleContract::for_id(contract).internal;
    let min_deg = window.minimum_degrees;
    let max_deg = window.maximum_degrees;
    let ratio_limit = thresholds.aspect_ratio_warn;
    let cv_limit = thresholds.cell_edge_cv_warn;
    let adj_warn_limit = thresholds.max_adjacent_resolution_ratio_warn;
    let adj_target = adj_ratio_target(thresholds);
    let mut moves = 0usize;
    let rot_angles_deg = [0.0_f64, 30.0, -30.0, 60.0, -60.0, 80.0, -80.0];
    let fractions = [0.15_f64, 0.08, 0.04, 0.02, 0.01, 0.004, 0.0015];

    let mut saved_cc_buf = [None; 16];
    let mut saved_cc_heap: Vec<Option<CartesianPoint>> = Vec::new();
    let mut trial_cells: Vec<GsCellMetrics> = Vec::with_capacity(16);

    let GsDualState {
        gs_sites,
        gs_faces,
        gs_cell_face_offsets,
        gs_cell_face_data,
        mov_face_offsets,
        mov_face_data,
        mov_seed_offsets,
        mov_seed_data,
        mov_adj_offsets,
        mov_adj_data,
        gs_face_cc,
        gs_cell_metrics,
    } = gs;

    for (mov_idx, &site) in movable.iter().enumerate() {
        let u_faces = &vertex_faces[site];
        let seed_s = mov_seed_offsets[mov_idx] as usize;
        let seed_e = mov_seed_offsets[mov_idx + 1] as usize;
        let u_seed_gs = &mov_seed_data[seed_s..seed_e];
        if u_faces.is_empty() || u_seed_gs.is_empty() {
            continue;
        }

        let mut before = DualRepairScore::default();
        let mut before_ok = true;
        let mut before_areas_ok = true;
        for &gs_s in u_seed_gs {
            let cell = gs_cell_metrics[gs_s as usize];
            let Some((ratio, cv)) = cell.metrics else {
                before_ok = false;
                break;
            };
            if cell.area.is_none() {
                before_areas_ok = false;
            }
            before.peak = before.peak.max(ratio);
            before.max_cv = before.max_cv.max(cv);
            before.shape_loss +=
                dual_cell_shape_loss(ratio, cv, ratio_limit, cv_limit, DualLossMode::Normal);
            before.ratio_warnings += usize::from(ratio > ratio_limit);
            before.cv_warnings += usize::from(cv > cv_limit);
        }
        if !before_ok {
            continue;
        }

        let adj_s = mov_adj_offsets[mov_idx] as usize;
        let adj_e = mov_adj_offsets[mov_idx + 1] as usize;
        let u_adj_pairs = &mov_adj_data[adj_s..adj_e];
        let (before_adj, before_adj_w) = if !before_areas_ok {
            (1.0, 0)
        } else {
            let mut max_adj = 1.0_f64;
            let mut adj_w = 0usize;
            let mut ok = true;
            for &(ia, target) in u_adj_pairs {
                let gs_a = u_seed_gs[ia] as usize;
                let gs_b = match target {
                    GsAdjTarget::Seed(ib) => u_seed_gs[ib] as usize,
                    GsAdjTarget::External(gs_nb) => gs_nb as usize,
                };
                let (Some(aa), Some(ab)) = (gs_cell_metrics[gs_a].area, gs_cell_metrics[gs_b].area)
                else {
                    ok = false;
                    break;
                };
                let r = (aa.max(ab) / aa.min(ab)).sqrt();
                max_adj = max_adj.max(r);
                adj_w += usize::from(r > adj_warn_limit);
            }
            if ok {
                (max_adj, adj_w)
            } else {
                (1.0, 0)
            }
        };

        if (before.shape_loss <= 1.0e-12 && before_adj_w == 0) || !before.shape_loss.is_finite() {
            continue;
        }
        let site_adj_limit = before_adj.max(adj_target);
        let original = mesh.vertices()[site];
        let Some(unit) = normalized_point(original) else {
            continue;
        };
        let Some(basis) = tangent_basis(original) else {
            continue;
        };
        let scale = initial_scales[site];
        if !(scale.is_finite() && scale > 0.0) {
            continue;
        }

        let gf_s = mov_face_offsets[mov_idx] as usize;
        let gf_e = mov_face_offsets[mov_idx + 1] as usize;
        let u_gs_faces = &mov_face_data[gf_s..gf_e];
        if u_gs_faces.len() <= 16 {
            for (dst, &gf) in saved_cc_buf[..u_gs_faces.len()].iter_mut().zip(u_gs_faces) {
                *dst = gs_face_cc[gf as usize];
            }
        } else {
            saved_cc_heap.clear();
            saved_cc_heap.extend(u_gs_faces.iter().map(|&gf| gs_face_cc[gf as usize]));
        }
        let restore_saved_cc =
            |gs_face_cc: &mut [Option<CartesianPoint>],
             saved_cc_buf: &[Option<CartesianPoint>; 16],
             saved_cc_heap: &[Option<CartesianPoint>]| {
                if u_gs_faces.len() <= 16 {
                    for (&gf, &cc) in u_gs_faces.iter().zip(&saved_cc_buf[..u_gs_faces.len()]) {
                        gs_face_cc[gf as usize] = cc;
                    }
                } else {
                    for (&gf, &cc) in u_gs_faces.iter().zip(saved_cc_heap) {
                        gs_face_cc[gf as usize] = cc;
                    }
                }
            };

        let eval_trial = |mesh: &MeshState,
                          gs_face_cc: &mut [Option<CartesianPoint>],
                          need_area: bool,
                          trial_cells: &mut Vec<GsCellMetrics>|
         -> Option<(DualRepairScore, Option<f64>)> {
            let verts = mesh.vertices();
            for &gf in u_gs_faces {
                let f = gs_faces[gf as usize];
                gs_face_cc[gf as usize] = triangle_circumcenter(verts, cache.triangles[f]);
            }
            trial_cells.clear();
            let mut score = DualRepairScore::default();
            for &gs_s in u_seed_gs {
                let s_off = gs_cell_face_offsets[gs_s as usize] as usize;
                let e_off = gs_cell_face_offsets[gs_s as usize + 1] as usize;
                let global_site = gs_sites[gs_s as usize];
                let cell = eval_gs_cell(
                    verts[global_site],
                    &gs_cell_face_data[s_off..e_off],
                    gs_face_cc,
                    need_area,
                );
                let (ratio, cv) = cell.metrics?;
                score.peak = score.peak.max(ratio);
                score.max_cv = score.max_cv.max(cv);
                score.shape_loss +=
                    dual_cell_shape_loss(ratio, cv, ratio_limit, cv_limit, DualLossMode::Normal);
                score.ratio_warnings += usize::from(ratio > ratio_limit);
                score.cv_warnings += usize::from(cv > cv_limit);
                trial_cells.push(cell);
            }
            if !need_area {
                return Some((score, None));
            }
            let mut adj_pen = 0.0;
            for &(ia, target) in u_adj_pairs {
                let Some(aa) = trial_cells[ia].area else {
                    return Some((score, None));
                };
                let ab_opt = match target {
                    GsAdjTarget::Seed(ib) => trial_cells[ib].area,
                    GsAdjTarget::External(gs_nb) => gs_cell_metrics[gs_nb as usize].area,
                };
                let Some(ab) = ab_opt else {
                    return Some((score, None));
                };
                let r = (aa.max(ab) / aa.min(ab)).sqrt();
                adj_pen += adj_ratio_penalty_term(r, adj_target, DualLossMode::Normal);
            }
            Some((score, adj_pen.is_finite().then_some(adj_pen)))
        };

        let eps = scale * 1.0e-4;
        let mut grad = [0.0_f64; 2];
        let mut grad_ok = true;
        let need_grad_adj = before_adj_w > 0;
        for (k, &ek) in basis.iter().enumerate() {
            let Some(plus) = exponential_map(original, scale_point(ek, eps)) else {
                grad_ok = false;
                break;
            };
            mesh.move_vertex(site, plus);
            let Some((s_p, adj_p)) = eval_trial(mesh, gs_face_cc, need_grad_adj, &mut trial_cells)
            else {
                grad_ok = false;
                break;
            };
            let mut lp = s_p.shape_loss;
            if need_grad_adj {
                let Some(pen) = adj_p else {
                    grad_ok = false;
                    break;
                };
                lp += pen;
            }
            let Some(minus) = exponential_map(original, scale_point(ek, -eps)) else {
                grad_ok = false;
                break;
            };
            mesh.move_vertex(site, minus);
            let Some((s_m, adj_m)) = eval_trial(mesh, gs_face_cc, need_grad_adj, &mut trial_cells)
            else {
                grad_ok = false;
                break;
            };
            let mut lm = s_m.shape_loss;
            if need_grad_adj {
                let Some(pen) = adj_m else {
                    grad_ok = false;
                    break;
                };
                lm += pen;
            }
            grad[k] = (lp - lm) / (2.0 * eps);
        }
        mesh.move_vertex(site, original);
        if !grad_ok {
            restore_saved_cc(gs_face_cc, &saved_cc_buf, &saved_cc_heap);
            continue;
        }
        let raw_dir = add_points(
            scale_point(basis[0], -grad[0]),
            scale_point(basis[1], -grad[1]),
        );
        let grad_norm = magnitude(raw_dir);
        if !grad_norm.is_finite() || grad_norm <= 1.0e-12 {
            restore_saved_cc(gs_face_cc, &saved_cc_buf, &saved_cc_heap);
            continue;
        }
        let dir_v = scale_point(raw_dir, 1.0 / grad_norm);
        let perp = cross(unit, dir_v);
        let anchor = initial_positions[site];
        let max_disp = max_disp_frac * scale;
        let mut accepted = false;
        'search: for &ang_deg in &rot_angles_deg {
            let rad = ang_deg.to_radians();
            let dv = add_points(scale_point(dir_v, rad.cos()), scale_point(perp, rad.sin()));
            for &frac in &fractions {
                let Some(candidate) = exponential_map(original, scale_point(dv, scale * frac))
                else {
                    continue;
                };
                let disp = arc_length_unit_sphere(anchor, candidate);
                if !disp.is_finite() || disp > max_disp {
                    continue;
                }
                mesh.move_vertex(site, candidate);
                if !angles_strictly_inside(mesh, u_faces, min_deg, max_deg) {
                    continue;
                }
                let Some((after, _)) = eval_trial(mesh, gs_face_cc, false, &mut trial_cells) else {
                    continue;
                };
                let improved_shape = after.improves(&before, true, ratio_limit, cv_limit)
                    && after.shape_loss < before.shape_loss - 1.0e-12;
                if before_adj_w == 0 && !improved_shape {
                    continue;
                }
                let verts = mesh.vertices();
                let mut after_max_adj = 1.0_f64;
                let mut after_adj_w = 0usize;
                let mut areas_ok = true;
                for (ci, &gs_s) in u_seed_gs.iter().enumerate() {
                    let s_off = gs_cell_face_offsets[gs_s as usize] as usize;
                    let e_off = gs_cell_face_offsets[gs_s as usize + 1] as usize;
                    let global_site = gs_sites[gs_s as usize];
                    let area_opt = gs_cell_area(
                        verts[global_site],
                        &gs_cell_face_data[s_off..e_off],
                        gs_face_cc,
                    );
                    if area_opt.is_none() {
                        areas_ok = false;
                        break;
                    }
                    trial_cells[ci].area = area_opt;
                }
                if !areas_ok {
                    continue;
                }
                for &(ia, target) in u_adj_pairs {
                    let Some(aa) = trial_cells[ia].area else {
                        areas_ok = false;
                        break;
                    };
                    let ab_opt = match target {
                        GsAdjTarget::Seed(ib) => trial_cells[ib].area,
                        GsAdjTarget::External(gs_nb) => gs_cell_metrics[gs_nb as usize].area,
                    };
                    let Some(ab) = ab_opt else {
                        areas_ok = false;
                        break;
                    };
                    let r = (aa.max(ab) / aa.min(ab)).sqrt();
                    after_max_adj = after_max_adj.max(r);
                    after_adj_w += usize::from(r > adj_warn_limit);
                }
                if !areas_ok || after_max_adj > site_adj_limit || after_adj_w > before_adj_w {
                    continue;
                }
                let improved_adj = after_adj_w < before_adj_w
                    || (before_adj_w > 0 && after_max_adj < before_adj - 1.0e-4);
                let non_worsening_shape = after.ratio_warnings <= before.ratio_warnings
                    && after.cv_warnings <= before.cv_warnings
                    && after.peak <= before.peak.max(ratio_limit)
                    && after.max_cv <= before.max_cv.max(cv_limit);
                if !(improved_shape || (improved_adj && non_worsening_shape)) {
                    continue;
                }
                if let Some(check) = certify.as_deref_mut() {
                    if !check(mesh, u_faces) {
                        continue;
                    }
                }
                for (&gs_s, &cell_val) in u_seed_gs.iter().zip(&trial_cells) {
                    gs_cell_metrics[gs_s as usize] = cell_val;
                }
                accepted = true;
                moves += 1;
                break 'search;
            }
        }
        if !accepted {
            mesh.move_vertex(site, original);
            restore_saved_cc(gs_face_cc, &saved_cc_buf, &saved_cc_heap);
        }
    }
    moves
}

#[allow(clippy::too_many_arguments)]
#[cfg(test)]
fn run_dual_gs_sweep(
    mesh: &mut MeshState,
    movable: &[usize],
    vertex_faces: &[Vec<usize>],
    vertex_seeds: &[Vec<(usize, usize)>],
    vertex_neighbors: &[Vec<usize>],
    site_seed: &[Option<usize>],
    edge_sites: &BTreeSet<usize>,
    _adj_limit: f64,
    initial_positions: &[CartesianPoint],
    initial_scales: &[f64],
    max_disp_frac: f64,
    contract: AngleContractId,
    thresholds: &QualityThresholds,
    mut certify: Option<&mut DualGsCertifyFn<'_>>,
) -> usize {
    let window = AngleContract::for_id(contract).internal;
    let min_deg = window.minimum_degrees;
    let max_deg = window.maximum_degrees;
    let ratio_limit = thresholds.aspect_ratio_warn;
    let cv_limit = thresholds.cell_edge_cv_warn;
    let adj_warn_limit = thresholds.max_adjacent_resolution_ratio_warn;
    let adj_target = adj_ratio_target(thresholds);
    let mut moves = 0usize;
    let rot_angles_deg = [0.0_f64, 30.0, -30.0, 60.0, -60.0, 80.0, -80.0];
    let fractions = [0.15_f64, 0.08, 0.04, 0.02, 0.01, 0.004, 0.0015];

    for (mov_idx, &site) in movable.iter().enumerate() {
        let u_faces = &vertex_faces[site];
        let u_seeds = &vertex_seeds[mov_idx];
        if u_faces.is_empty() || u_seeds.is_empty() {
            continue;
        }
        let Some(before) = score_dual_cells(mesh, u_seeds, thresholds, true, DualLossMode::Normal)
        else {
            continue;
        };
        let (before_adj, before_adj_w) = local_adj_stats(
            mesh,
            u_seeds,
            vertex_neighbors,
            site_seed,
            edge_sites,
            adj_warn_limit,
        )
        .unwrap_or((1.0, 0));
        if (before.shape_loss <= 1.0e-12 && before_adj_w == 0) || !before.shape_loss.is_finite() {
            continue;
        }
        let site_adj_limit = before_adj.max(adj_target);
        let original = mesh.vertices()[site];
        let Some(unit) = normalized_point(original) else {
            continue;
        };
        let Some(basis) = tangent_basis(original) else {
            continue;
        };
        let scale = initial_scales[site];
        if !(scale.is_finite() && scale > 0.0) {
            continue;
        }
        let eps = scale * 1.0e-4;
        let mut grad = [0.0_f64; 2];
        let mut grad_ok = true;
        for (k, &ek) in basis.iter().enumerate() {
            let Some(plus) = exponential_map(original, scale_point(ek, eps)) else {
                grad_ok = false;
                break;
            };
            mesh.move_vertex(site, plus);
            let Some(mut lp) =
                score_dual_cells(mesh, u_seeds, thresholds, true, DualLossMode::Normal)
                    .map(|s| s.shape_loss)
            else {
                grad_ok = false;
                break;
            };
            if before_adj_w > 0 {
                let Some(adj_p) = smooth_adjacent_resolution_penalty(
                    mesh,
                    u_seeds,
                    vertex_neighbors,
                    site_seed,
                    edge_sites,
                    adj_target,
                    DualLossMode::Normal,
                ) else {
                    grad_ok = false;
                    break;
                };
                lp += adj_p;
            }
            let Some(minus) = exponential_map(original, scale_point(ek, -eps)) else {
                grad_ok = false;
                break;
            };
            mesh.move_vertex(site, minus);
            let Some(mut lm) =
                score_dual_cells(mesh, u_seeds, thresholds, true, DualLossMode::Normal)
                    .map(|s| s.shape_loss)
            else {
                grad_ok = false;
                break;
            };
            if before_adj_w > 0 {
                let Some(adj_m) = smooth_adjacent_resolution_penalty(
                    mesh,
                    u_seeds,
                    vertex_neighbors,
                    site_seed,
                    edge_sites,
                    adj_target,
                    DualLossMode::Normal,
                ) else {
                    grad_ok = false;
                    break;
                };
                lm += adj_m;
            }
            grad[k] = (lp - lm) / (2.0 * eps);
        }
        mesh.move_vertex(site, original);
        if !grad_ok {
            continue;
        }
        let raw_dir = add_points(
            scale_point(basis[0], -grad[0]),
            scale_point(basis[1], -grad[1]),
        );
        let grad_norm = magnitude(raw_dir);
        if !grad_norm.is_finite() || grad_norm <= 1.0e-12 {
            continue;
        }
        let dir_v = scale_point(raw_dir, 1.0 / grad_norm);
        let perp = cross(unit, dir_v);
        let anchor = initial_positions[site];
        let max_disp = max_disp_frac * scale;
        let mut accepted = false;
        'search: for &ang_deg in &rot_angles_deg {
            let rad = ang_deg.to_radians();
            let dv = add_points(scale_point(dir_v, rad.cos()), scale_point(perp, rad.sin()));
            for &frac in &fractions {
                let Some(candidate) = exponential_map(original, scale_point(dv, scale * frac))
                else {
                    continue;
                };
                let disp = arc_length_unit_sphere(anchor, candidate);
                if !disp.is_finite() || disp > max_disp {
                    continue;
                }
                mesh.move_vertex(site, candidate);
                if !angles_strictly_inside(mesh, u_faces, min_deg, max_deg) {
                    continue;
                }
                let Some(after) =
                    score_dual_cells(mesh, u_seeds, thresholds, true, DualLossMode::Normal)
                else {
                    continue;
                };
                let Some((after_adj, after_adj_w)) = local_adj_stats(
                    mesh,
                    u_seeds,
                    vertex_neighbors,
                    site_seed,
                    edge_sites,
                    adj_warn_limit,
                ) else {
                    continue;
                };
                if after_adj > site_adj_limit || after_adj_w > before_adj_w {
                    continue;
                }
                let improved_shape = after.improves(&before, true, ratio_limit, cv_limit)
                    && after.shape_loss < before.shape_loss - 1.0e-12;
                let improved_adj = after_adj_w < before_adj_w
                    || (before_adj_w > 0 && after_adj < before_adj - 1.0e-4);
                let non_worsening_shape = after.ratio_warnings <= before.ratio_warnings
                    && after.cv_warnings <= before.cv_warnings
                    && after.peak <= before.peak.max(ratio_limit)
                    && after.max_cv <= before.max_cv.max(cv_limit);
                if !(improved_shape || (improved_adj && non_worsening_shape)) {
                    continue;
                }
                if let Some(check) = certify.as_deref_mut() {
                    if !check(mesh, u_faces) {
                        continue;
                    }
                }
                accepted = true;
                moves += 1;
                break 'search;
            }
        }
        if !accepted {
            mesh.move_vertex(site, original);
        }
    }
    moves
}

struct DualPatchEvaluator {
    patch_verts: Vec<usize>,
    mov_local: Vec<usize>,
    orig_v: Vec<CartesianPoint>,
    bases: Vec<[CartesianPoint; 2]>,
    scales: Vec<f64>,
    cc_tris_local: Vec<[usize; 3]>,
    aff_tris_local: Vec<[usize; 3]>,
    aff_site_local_v: Vec<usize>,
    aff_site_faces_local: Vec<Vec<usize>>,
    ext_site_local_v: Vec<usize>,
    ext_site_faces_local: Vec<Vec<usize>>,
    patch_adj_pairs_local: Vec<(usize, usize)>,
    mov_u_tris_local: Vec<Vec<(Option<usize>, [usize; 3])>>,
    mov_u_cells_local: Vec<Vec<(usize, Vec<usize>)>>,
    mov_u_adj_int: Vec<Vec<(usize, usize)>>,
    mov_u_adj_ext: Vec<Vec<(usize, usize)>>,
    min_deg: f64,
    max_deg: f64,
    ratio_limit: f64,
    cv_limit: f64,
    angle_dev_warn_deg: f64,
    adj_target: f64,
    adj_warn_limit: f64,
    adj_hard_limit: f64,
    mode: DualLossMode,
}

impl DualPatchEvaluator {
    #[allow(clippy::too_many_arguments)]
    fn new(
        mesh: &MeshState,
        cache: &DualMeshCache,
        mov: &[usize],
        aff_faces: &[usize],
        aff_seeds: &[(usize, usize)],
        vertex_faces: &[Vec<usize>],
        vertex_neighbors: &[Vec<usize>],
        adj_limit: f64,
        contract: AngleContractId,
        thresholds: &QualityThresholds,
        mode: DualLossMode,
    ) -> Option<Self> {
        let window = AngleContract::for_id(contract).internal;
        let orig_v: Vec<CartesianPoint> = mov.iter().map(|&u| mesh.vertices()[u]).collect();
        let mut bases = Vec::with_capacity(mov.len());
        let mut scales = Vec::with_capacity(mov.len());
        for &u in mov {
            bases.push(tangent_basis(mesh.vertices()[u])?);
            scales.push(local_vertex_edge_scale(mesh, u, &vertex_faces[u])?);
        }

        let aff_sites: Vec<usize> = aff_seeds.iter().map(|&(site, _)| site).collect();
        let aff_site_set: BTreeSet<usize> = aff_sites.iter().copied().collect();
        let mut patch_adj_pairs_global: Vec<(usize, usize)> = Vec::new();
        let mut seen_pairs = BTreeSet::new();
        let mut area_site_set = BTreeSet::new();
        for &site in &aff_sites {
            area_site_set.insert(site);
            for &nb in &vertex_neighbors[site] {
                if cache.cell_faces[nb].is_empty()
                    || !seen_pairs.insert((site.min(nb), site.max(nb)))
                {
                    continue;
                }
                patch_adj_pairs_global.push((site, nb));
                if !aff_site_set.contains(&nb) {
                    area_site_set.insert(nb);
                }
            }
        }
        let external_area_sites: Vec<usize> = area_site_set
            .into_iter()
            .filter(|s| !aff_site_set.contains(s))
            .collect();
        let mut area_sites = Vec::with_capacity(aff_sites.len() + external_area_sites.len());
        area_sites.extend_from_slice(&aff_sites);
        area_sites.extend_from_slice(&external_area_sites);
        let area_site_idx: BTreeMap<usize, usize> = area_sites
            .iter()
            .enumerate()
            .map(|(idx, &site)| (site, idx))
            .collect();

        let mut cc_face_set = BTreeSet::new();
        for &site in &area_sites {
            cc_face_set.extend(cache.cell_faces[site].iter().copied());
        }
        let patch_cc_faces: Vec<usize> = cc_face_set.into_iter().collect();
        let cc_face_idx: BTreeMap<usize, usize> = patch_cc_faces
            .iter()
            .enumerate()
            .map(|(idx, &f)| (f, idx))
            .collect();

        let mut patch_vert_set = BTreeSet::new();
        patch_vert_set.extend(mov.iter().copied());
        patch_vert_set.extend(area_sites.iter().copied());
        for &f in aff_faces {
            patch_vert_set.extend(cache.triangles[f]);
        }
        for &f in &patch_cc_faces {
            patch_vert_set.extend(cache.triangles[f]);
        }
        let patch_verts: Vec<usize> = patch_vert_set.into_iter().collect();
        let map_vert = |gv: usize| -> usize {
            patch_verts
                .binary_search(&gv)
                .expect("vertex present in patch_verts")
        };
        let map_tri = |tri: [usize; 3]| -> [usize; 3] { tri.map(map_vert) };

        let mov_local: Vec<usize> = mov.iter().copied().map(map_vert).collect();
        let cc_tris_local: Vec<[usize; 3]> = patch_cc_faces
            .iter()
            .map(|&f| map_tri(cache.triangles[f]))
            .collect();
        let aff_tris_local: Vec<[usize; 3]> = aff_faces
            .iter()
            .map(|&f| map_tri(cache.triangles[f]))
            .collect();

        let map_site_faces = |sites: &[usize]| -> (Vec<usize>, Vec<Vec<usize>>) {
            let local_vs = sites.iter().copied().map(map_vert).collect();
            let faces_local = sites
                .iter()
                .map(|&site| {
                    cache.cell_faces[site]
                        .iter()
                        .map(|f| cc_face_idx[f])
                        .collect()
                })
                .collect();
            (local_vs, faces_local)
        };
        let (aff_site_local_v, aff_site_faces_local) = map_site_faces(&aff_sites);
        let (ext_site_local_v, ext_site_faces_local) = map_site_faces(&external_area_sites);

        let patch_adj_pairs_local: Vec<(usize, usize)> = patch_adj_pairs_global
            .into_iter()
            .map(|(a, b)| (area_site_idx[&a], area_site_idx[&b]))
            .collect();

        let mut mov_u_tris_local = Vec::with_capacity(mov.len());
        let mut mov_u_cells_local = Vec::with_capacity(mov.len());
        let mut mov_u_adj_int = Vec::with_capacity(mov.len());
        let mut mov_u_adj_ext = Vec::with_capacity(mov.len());
        for &u in mov {
            let u_tris: Vec<(Option<usize>, [usize; 3])> = vertex_faces[u]
                .iter()
                .map(|&f| (cc_face_idx.get(&f).copied(), map_tri(cache.triangles[f])))
                .collect();
            mov_u_tris_local.push(u_tris);

            let mut cells_set = BTreeSet::new();
            for &face in &vertex_faces[u] {
                for other in cache.triangles[face] {
                    if !cache.cell_faces[other].is_empty() {
                        cells_set.insert(other);
                    }
                }
            }
            let u_cells: Vec<usize> = cells_set.into_iter().collect();
            let u_cells_local: Vec<(usize, Vec<usize>)> = u_cells
                .iter()
                .map(|&sa| {
                    let faces_local = cache.cell_faces[sa]
                        .iter()
                        .map(|f| cc_face_idx[f])
                        .collect();
                    (map_vert(sa), faces_local)
                })
                .collect();
            let mut u_adj_int = Vec::new();
            let mut u_adj_ext = Vec::new();
            let mut u_seen_pairs = BTreeSet::new();
            for (ia, &sa) in u_cells.iter().enumerate() {
                for &nb in &vertex_neighbors[sa] {
                    if cache.cell_faces[nb].is_empty()
                        || !u_seen_pairs.insert((sa.min(nb), sa.max(nb)))
                    {
                        continue;
                    }
                    if let Ok(ib) = u_cells.binary_search(&nb) {
                        let (lo, hi) = if ia < ib { (ia, ib) } else { (ib, ia) };
                        u_adj_int.push((lo, hi));
                    } else {
                        u_adj_ext.push((ia, area_site_idx[&nb]));
                    }
                }
            }
            mov_u_cells_local.push(u_cells_local);
            mov_u_adj_int.push(u_adj_int);
            mov_u_adj_ext.push(u_adj_ext);
        }

        Some(Self {
            patch_verts,
            mov_local,
            orig_v,
            bases,
            scales,
            cc_tris_local,
            aff_tris_local,
            aff_site_local_v,
            aff_site_faces_local,
            ext_site_local_v,
            ext_site_faces_local,
            patch_adj_pairs_local,
            mov_u_tris_local,
            mov_u_cells_local,
            mov_u_adj_int,
            mov_u_adj_ext,
            min_deg: window.minimum_degrees,
            max_deg: window.maximum_degrees,
            ratio_limit: thresholds.aspect_ratio_warn,
            cv_limit: thresholds.cell_edge_cv_warn,
            angle_dev_warn_deg: thresholds.angle_deviation_warn_deg,
            adj_target: adj_limit,
            adj_warn_limit: thresholds.max_adjacent_resolution_ratio_warn,
            adj_hard_limit: adj_limit,
            mode,
        })
    }

    fn area_site_count(&self) -> usize {
        self.aff_site_local_v.len() + self.ext_site_local_v.len()
    }

    fn write_verts(&self, verts: &mut [CartesianPoint], x: &[f64]) -> bool {
        for (i, &lu) in self.mov_local.iter().enumerate() {
            let step = add_points(
                scale_point(self.bases[i][0], x[2 * i] * self.scales[i]),
                scale_point(self.bases[i][1], x[2 * i + 1] * self.scales[i]),
            );
            let Some(p) = exponential_map(self.orig_v[i], step) else {
                return false;
            };
            verts[lu] = p;
        }
        true
    }

    fn eval_state(
        &self,
        verts: &[CartesianPoint],
        face_cc: &mut [CartesianPoint],
        cell_areas: &mut [f64],
    ) -> Option<PatchEvalResult> {
        self.eval_state_with_parallel_threshold(verts, face_cc, cell_areas, 512)
    }

    fn eval_state_with_parallel_threshold(
        &self,
        verts: &[CartesianPoint],
        face_cc: &mut [CartesianPoint],
        cell_areas: &mut [f64],
        par_threshold: usize,
    ) -> Option<PatchEvalResult> {
        let mut score = DualRepairScore::default();
        let mut dual_angle_pen = 0.0;
        let aff_count = self.aff_site_local_v.len();

        if self.cc_tris_local.len() >= par_threshold {
            let tri_cc: Vec<CartesianPoint> = self
                .cc_tris_local
                .par_iter()
                .map(|&tri| triangle_circumcenter(verts, tri))
                .collect::<Option<Vec<_>>>()?;
            face_cc.copy_from_slice(&tri_cc);

            type AffCellEval = (f64, f64, f64, f64);
            let (aff_areas, ext_areas): (Vec<AffCellEval>, Vec<f64>) = rayon::join(
                || {
                    self.aff_site_local_v
                        .par_iter()
                        .zip(&self.aff_site_faces_local)
                        .map(|(&site_v, faces_local)| {
                            eval_cell_from_faces(
                                verts[site_v],
                                faces_local,
                                Some((self.mode, self.angle_dev_warn_deg)),
                                |f_local| Some(face_cc[f_local]),
                            )
                        })
                        .collect::<Option<Vec<_>>>()
                        .unwrap_or_default()
                },
                || {
                    self.ext_site_local_v
                        .par_iter()
                        .zip(&self.ext_site_faces_local)
                        .map(|(&site_v, faces_local)| {
                            let (_, _, area, _) = eval_cell_from_faces(
                                verts[site_v],
                                faces_local,
                                None,
                                |f_local| Some(face_cc[f_local]),
                            )?;
                            Some(area)
                        })
                        .collect::<Option<Vec<_>>>()
                        .unwrap_or_default()
                },
            );
            if aff_areas.len() != aff_count || ext_areas.len() != self.ext_site_local_v.len() {
                return None;
            }
            for (ci, &(ratio, cv, area, ang_dev_pen)) in aff_areas.iter().enumerate() {
                cell_areas[ci] = area;
                dual_angle_pen += ang_dev_pen;
                score.peak = score.peak.max(ratio);
                score.max_cv = score.max_cv.max(cv);
                score.shape_loss +=
                    dual_cell_shape_loss(ratio, cv, self.ratio_limit, self.cv_limit, self.mode);
                score.ratio_warnings += usize::from(ratio > self.ratio_limit);
                score.cv_warnings += usize::from(cv > self.cv_limit);
            }
            cell_areas[aff_count..aff_count + ext_areas.len()].copy_from_slice(&ext_areas);
        } else {
            for (fi, &tri) in self.cc_tris_local.iter().enumerate() {
                face_cc[fi] = triangle_circumcenter(verts, tri)?;
            }
            for (ci, (&site_v, faces_local)) in self
                .aff_site_local_v
                .iter()
                .zip(&self.aff_site_faces_local)
                .enumerate()
            {
                let (ratio, cv, area, ang_dev_pen) = eval_cell_from_faces(
                    verts[site_v],
                    faces_local,
                    Some((self.mode, self.angle_dev_warn_deg)),
                    |f_local| Some(face_cc[f_local]),
                )?;
                cell_areas[ci] = area;
                dual_angle_pen += ang_dev_pen;
                score.peak = score.peak.max(ratio);
                score.max_cv = score.max_cv.max(cv);
                score.shape_loss +=
                    dual_cell_shape_loss(ratio, cv, self.ratio_limit, self.cv_limit, self.mode);
                score.ratio_warnings += usize::from(ratio > self.ratio_limit);
                score.cv_warnings += usize::from(cv > self.cv_limit);
            }
            for (ei, (&site_v, faces_local)) in self
                .ext_site_local_v
                .iter()
                .zip(&self.ext_site_faces_local)
                .enumerate()
            {
                let (_, _, area, _) =
                    eval_cell_from_faces(verts[site_v], faces_local, None, |f_local| {
                        Some(face_cc[f_local])
                    })?;
                cell_areas[aff_count + ei] = area;
            }
        }

        let mut adj_penalty = 0.0;
        let mut adj_ok = true;
        let mut max_adj_ratio = 1.0_f64;
        let mut adj_warnings = 0usize;
        for &(ia, ib) in &self.patch_adj_pairs_local {
            let aa = cell_areas[ia];
            let ab = cell_areas[ib];
            let r = (aa.max(ab) / aa.min(ab)).sqrt();
            if r > self.adj_hard_limit {
                adj_ok = false;
            }
            max_adj_ratio = max_adj_ratio.max(r);
            adj_warnings += usize::from(r > self.adj_warn_limit);
            adj_penalty += adj_ratio_penalty_term(r, self.adj_target, self.mode);
        }

        let (angle_pen, angles_ok) = if self.cc_tris_local.len() >= par_threshold {
            let (lo_wall, hi_wall, lo_s, hi_s, soft_w, wall_w) =
                smooth_angle_penalty_params(self.min_deg, self.max_deg, self.mode);
            let strict_lo = self.min_deg + 0.0005;
            let strict_hi = self.max_deg - 0.0005;
            let tri_terms: Vec<([f64; 3], bool)> = self
                .aff_tris_local
                .par_iter()
                .map(|&tri| {
                    let pts = tri.map(|site| verts[site]);
                    let angles = spherical_triangle_angles(pts)?;
                    let mut terms = [0.0_f64; 3];
                    let mut tri_strict = true;
                    for (k, &angle) in angles.iter().enumerate() {
                        if !angle.is_finite() {
                            return None;
                        }
                        if angle < strict_lo || angle > strict_hi {
                            tri_strict = false;
                        }
                        let lo_v = (lo_wall - angle).max(0.0);
                        let hi_v = (angle - hi_wall).max(0.0);
                        let lo_b = (lo_s - angle).max(0.0);
                        let hi_b = (angle - hi_s).max(0.0);
                        terms[k] = wall_w * (lo_v.powi(3) + hi_v.powi(3))
                            + soft_w * (lo_b * lo_b + hi_b * hi_b);
                    }
                    Some((terms, tri_strict))
                })
                .collect::<Option<Vec<_>>>()?;
            let mut pen = 0.0;
            let mut all_strict = true;
            for ([t0, t1, t2], tri_strict) in tri_terms {
                if !tri_strict {
                    all_strict = false;
                }
                pen += t0;
                pen += t1;
                pen += t2;
            }
            (pen, all_strict)
        } else {
            smooth_angle_penalty_from_tris(
                verts,
                &self.aff_tris_local,
                self.min_deg,
                self.max_deg,
                self.mode,
                None,
            )?
        };
        let smooth_loss = angle_pen + score.shape_loss + dual_angle_pen + adj_penalty;
        smooth_loss.is_finite().then_some(PatchEvalResult {
            smooth_loss,
            score,
            max_adj_ratio,
            adj_warnings,
            angles_ok,
            adj_ok,
        })
    }

    fn grad_from_state(
        &self,
        verts: &[CartesianPoint],
        face_cc: &[CartesianPoint],
        cell_areas: &[f64],
    ) -> Option<Vec<f64>> {
        let eps = 1.0e-6;
        let eval_vertex_grad = |(i, &u_local): (usize, &usize)| -> Option<[f64; 2]> {
            let vu = verts[u_local];
            let u_faces = &self.mov_u_tris_local[i];
            let u_cells = &self.mov_u_cells_local[i];
            let u_adj_int = &self.mov_u_adj_int[i];
            let u_adj_ext = &self.mov_u_adj_ext[i];
            let sc = self.scales[i];
            let mut u_tris_only: Vec<[usize; 3]> = Vec::with_capacity(u_faces.len());
            for &(_, tri) in u_faces {
                u_tris_only.push(tri);
            }
            let mut local_cc: Vec<(usize, CartesianPoint)> = Vec::with_capacity(u_faces.len());
            let mut local_areas: Vec<f64> = vec![0.0; u_cells.len()];
            let mut eval_dir = |pt: CartesianPoint| -> Option<f64> {
                local_cc.clear();
                for &(f_local_opt, tri_local) in u_faces {
                    if let Some(f_local) = f_local_opt {
                        let tri = tri_local.map(|s| if s == u_local { pt } else { verts[s] });
                        let bary = CartesianPoint::new(
                            (tri[0].x + tri[1].x + tri[2].x) / 3.0,
                            (tri[0].y + tri[1].y + tri[2].y) / 3.0,
                            (tri[0].z + tri[1].z + tri[2].z) / 3.0,
                        );
                        local_cc.push((
                            f_local,
                            normalized_point(spherical_circumcenter_from_barycenter(bary, tri)?)?,
                        ));
                    }
                }
                let (angle_pen, _) = smooth_angle_penalty_from_tris(
                    verts,
                    &u_tris_only,
                    self.min_deg,
                    self.max_deg,
                    self.mode,
                    Some((u_local, pt)),
                )?;
                let mut shape = 0.0;
                for (ci, (cell_v_local, cell_faces_local)) in u_cells.iter().enumerate() {
                    let s_pt = if *cell_v_local == u_local {
                        pt
                    } else {
                        verts[*cell_v_local]
                    };
                    let (ratio, cv, area, dual_angle_pen) = eval_cell_from_faces(
                        s_pt,
                        cell_faces_local,
                        Some((self.mode, self.angle_dev_warn_deg)),
                        |f_local| {
                            if let Some((_, cc_pt)) =
                                local_cc.iter().find(|&&(lf, _)| lf == f_local)
                            {
                                Some(*cc_pt)
                            } else {
                                Some(face_cc[f_local])
                            }
                        },
                    )?;
                    shape +=
                        dual_cell_shape_loss(ratio, cv, self.ratio_limit, self.cv_limit, self.mode)
                            + dual_angle_pen;
                    local_areas[ci] = area;
                }
                let mut adj_pen = 0.0;
                for &(ia, ib) in u_adj_int {
                    let aa = local_areas[ia];
                    let ab = local_areas[ib];
                    adj_pen += adj_ratio_penalty_term(
                        (aa.max(ab) / aa.min(ab)).sqrt(),
                        self.adj_target,
                        self.mode,
                    );
                }
                for &(ia, nb_area_idx) in u_adj_ext {
                    let aa = local_areas[ia];
                    let ab = cell_areas[nb_area_idx];
                    adj_pen += adj_ratio_penalty_term(
                        (aa.max(ab) / aa.min(ab)).sqrt(),
                        self.adj_target,
                        self.mode,
                    );
                }
                let tot = angle_pen + shape + adj_pen;
                tot.is_finite().then_some(tot)
            };

            let mut out = [0.0_f64; 2];
            for (k, &ek) in self.bases[i].iter().enumerate() {
                let plus = exponential_map(vu, scale_point(ek, sc * eps))?;
                let fp = eval_dir(plus)?;
                let minus = exponential_map(vu, scale_point(ek, -sc * eps))?;
                let fm = eval_dir(minus)?;
                out[k] = (fp - fm) / (2.0 * eps);
            }
            Some(out)
        };

        let pairs: Option<Vec<[f64; 2]>> = if self.mov_local.len() >= 16 {
            self.mov_local
                .par_iter()
                .enumerate()
                .map(eval_vertex_grad)
                .collect()
        } else {
            self.mov_local
                .iter()
                .enumerate()
                .map(eval_vertex_grad)
                .collect()
        };
        let pairs = pairs?;
        let mut g = Vec::with_capacity(2 * self.mov_local.len());
        for [gx, gy] in pairs {
            if !gx.is_finite() || !gy.is_finite() {
                return None;
            }
            g.push(gx);
            g.push(gy);
        }
        Some(g)
    }
}

#[derive(Default)]
struct DualPatchScratch {
    cur_verts: Vec<CartesianPoint>,
    trial_verts: Vec<CartesianPoint>,
    cur_face_cc: Vec<CartesianPoint>,
    trial_face_cc: Vec<CartesianPoint>,
    cur_cell_areas: Vec<f64>,
    trial_cell_areas: Vec<f64>,
}

impl DualPatchScratch {
    fn prepare_patch(
        &mut self,
        mesh: &MeshState,
        patch_verts: &[usize],
        n_cc_faces: usize,
        n_area_sites: usize,
    ) {
        let src_verts = mesh.vertices();
        self.cur_verts
            .resize(patch_verts.len(), CartesianPoint::new(0.0, 0.0, 0.0));
        self.trial_verts
            .resize(patch_verts.len(), CartesianPoint::new(0.0, 0.0, 0.0));
        for (dst, &gv) in self.cur_verts.iter_mut().zip(patch_verts) {
            *dst = src_verts[gv];
        }
        self.trial_verts.copy_from_slice(&self.cur_verts);
        self.cur_face_cc
            .resize(n_cc_faces, CartesianPoint::new(0.0, 0.0, 0.0));
        self.trial_face_cc
            .resize(n_cc_faces, CartesianPoint::new(0.0, 0.0, 0.0));
        self.cur_cell_areas.resize(n_area_sites, 0.0_f64);
        self.trial_cell_areas.resize(n_area_sites, 0.0_f64);
    }
}

#[allow(clippy::too_many_arguments)]
fn solve_dual_lbfgs_patch(
    mesh: &MeshState,
    cache: &DualMeshCache,
    scratch: &mut DualPatchScratch,
    mov: &[usize],
    aff_faces: &[usize],
    aff_seeds: &[(usize, usize)],
    vertex_faces: &[Vec<usize>],
    vertex_neighbors: &[Vec<usize>],
    adj_limit: f64,
    initial_positions: &[CartesianPoint],
    initial_scales: &[f64],
    max_disp_frac: f64,
    contract: AngleContractId,
    thresholds: &QualityThresholds,
    max_iter: usize,
    mode: DualLossMode,
) -> Option<Vec<CartesianPoint>> {
    if mov.is_empty() || aff_faces.is_empty() || aff_seeds.is_empty() {
        return None;
    }
    let ratio_limit = thresholds.aspect_ratio_warn;
    let cv_limit = thresholds.cell_edge_cv_warn;
    let mut eval_ctx = DualPatchEvaluator::new(
        mesh,
        cache,
        mov,
        aff_faces,
        aff_seeds,
        vertex_faces,
        vertex_neighbors,
        adj_limit,
        contract,
        thresholds,
        mode,
    )?;
    eval_ctx.adj_target = adj_ratio_target(thresholds);

    let dot_vec = |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).map(|(x, y)| x * y).sum() };
    let norm_vec = |a: &[f64]| -> f64 { dot_vec(a, a).sqrt() };

    scratch.prepare_patch(
        mesh,
        &eval_ctx.patch_verts,
        eval_ctx.cc_tris_local.len(),
        eval_ctx.area_site_count(),
    );
    let mut x = vec![0.0_f64; 2 * mov.len()];
    let cur_eval = eval_ctx.eval_state(
        &scratch.cur_verts,
        &mut scratch.cur_face_cc,
        &mut scratch.cur_cell_areas,
    )?;
    if !cur_eval.score.shape_loss.is_finite()
        || (cur_eval.score.shape_loss <= 0.0
            && cur_eval.adj_warnings == 0
            && cur_eval.max_adj_ratio <= eval_ctx.adj_target)
    {
        return None;
    }
    eval_ctx.adj_hard_limit = cur_eval.max_adj_ratio.max(eval_ctx.adj_target);
    let before_eval = cur_eval;
    let mut f_cur = cur_eval.smooth_loss;
    let mut g = eval_ctx.grad_from_state(
        &scratch.cur_verts,
        &scratch.cur_face_cc,
        &scratch.cur_cell_areas,
    )?;

    let mut s_hist: Vec<Vec<f64>> = Vec::new();
    let mut y_hist: Vec<Vec<f64>> = Vec::new();
    let mut best_valid: Option<((usize, f64, f64), Vec<f64>)> = None;

    for _ in 0..max_iter {
        let gn = norm_vec(&g);
        if !gn.is_finite() || gn < 1.0e-6 {
            break;
        }
        let mut q = g.clone();
        let mut alphas = Vec::with_capacity(s_hist.len());
        for (s, y) in s_hist.iter().zip(&y_hist).rev() {
            let ys = dot_vec(y, s);
            let a_i = if ys.abs() > 1.0e-18 {
                dot_vec(s, &q) / ys
            } else {
                0.0
            };
            alphas.push(a_i);
            for (qk, &yk) in q.iter_mut().zip(y) {
                *qk -= a_i * yk;
            }
        }
        let mut r = if let (Some(s_last), Some(y_last)) = (s_hist.last(), y_hist.last()) {
            let yy = dot_vec(y_last, y_last).max(1.0e-18);
            let gamma = dot_vec(s_last, y_last) / yy;
            q.into_iter().map(|v| gamma * v).collect::<Vec<_>>()
        } else {
            let inv = 1.0 / gn.max(1.0);
            q.into_iter().map(|v| inv * v).collect::<Vec<_>>()
        };
        for ((s, y), &a_i) in s_hist.iter().zip(&y_hist).zip(alphas.iter().rev()) {
            let ys = dot_vec(y, s);
            let beta = if ys.abs() > 1.0e-18 {
                dot_vec(y, &r) / ys
            } else {
                0.0
            };
            for (rk, &sk) in r.iter_mut().zip(s) {
                *rk += sk * (a_i - beta);
            }
        }
        let mut p: Vec<f64> = r.into_iter().map(|v| -v).collect();
        if dot_vec(&p, &g) >= 0.0 {
            let inv = -1.0 / gn.max(1.0);
            p = g.iter().map(|&v| v * inv).collect();
            s_hist.clear();
            y_hist.clear();
        }
        let pn = norm_vec(&p);
        if !pn.is_finite() || pn <= 0.0 {
            break;
        }
        let max_v_step = (0..mov.len())
            .map(|i| p[2 * i].hypot(p[2 * i + 1]))
            .fold(0.0_f64, f64::max);
        if max_v_step > 0.20 {
            let scale_p = 0.20 / max_v_step;
            for pk in &mut p {
                *pk *= scale_p;
            }
        }

        let mut step = 1.0;
        let mut accepted_step = None;
        for _ in 0..24 {
            let xn: Vec<f64> = x.iter().zip(&p).map(|(&xk, &pk)| xk + step * pk).collect();
            if eval_ctx.write_verts(&mut scratch.trial_verts, &xn) {
                if let Some(ev) = eval_ctx.eval_state(
                    &scratch.trial_verts,
                    &mut scratch.trial_face_cc,
                    &mut scratch.trial_cell_areas,
                ) {
                    if ev.smooth_loss < f_cur - 1.0e-12 {
                        accepted_step = Some((xn, ev));
                        break;
                    }
                }
            }
            step *= 0.5;
        }
        let Some((xn, next_eval)) = accepted_step else {
            break;
        };

        std::mem::swap(&mut scratch.cur_verts, &mut scratch.trial_verts);
        std::mem::swap(&mut scratch.cur_face_cc, &mut scratch.trial_face_cc);
        std::mem::swap(&mut scratch.cur_cell_areas, &mut scratch.trial_cell_areas);
        for &lu in &eval_ctx.mov_local {
            scratch.trial_verts[lu] = scratch.cur_verts[lu];
        }

        let disp_ok = eval_ctx.mov_local.iter().zip(mov).all(|(&lu, &gu)| {
            let d = arc_length_unit_sphere(scratch.cur_verts[lu], initial_positions[gu]);
            d.is_finite() && d <= max_disp_frac * initial_scales[gu]
        });
        let before_key = (
            before_eval.adj_warnings,
            (before_eval.max_adj_ratio - eval_ctx.adj_target).max(0.0),
            before_eval.score.shape_loss,
        );
        let cand_key = (
            next_eval.adj_warnings,
            (next_eval.max_adj_ratio - eval_ctx.adj_target).max(0.0),
            next_eval.score.shape_loss,
        );
        let key_better = |a: &(usize, f64, f64), b: &(usize, f64, f64)| -> bool {
            a.0.cmp(&b.0)
                .then_with(|| a.1.total_cmp(&b.1))
                .then_with(|| a.2.total_cmp(&b.2))
                .is_lt()
        };
        if disp_ok
            && next_eval.angles_ok
            && next_eval.adj_ok
            && patch_eval_improves(&next_eval, &before_eval, ratio_limit, cv_limit)
            && key_better(&cand_key, &before_key)
            && best_valid
                .as_ref()
                .is_none_or(|(best_k, _)| key_better(&cand_key, best_k))
        {
            best_valid = Some((cand_key, xn.clone()));
        }

        let Some(gn_vec) = eval_ctx.grad_from_state(
            &scratch.cur_verts,
            &scratch.cur_face_cc,
            &scratch.cur_cell_areas,
        ) else {
            break;
        };
        let s: Vec<f64> = xn.iter().zip(&x).map(|(&a, &b)| a - b).collect();
        let y: Vec<f64> = gn_vec.iter().zip(&g).map(|(&a, &b)| a - b).collect();
        if dot_vec(&y, &s) > 1.0e-12 {
            s_hist.push(s);
            y_hist.push(y);
            if s_hist.len() > 10 {
                s_hist.remove(0);
                y_hist.remove(0);
            }
        }
        x = xn;
        f_cur = next_eval.smooth_loss;
        g = gn_vec;
    }

    if let Some((_, best_x)) = best_valid {
        if eval_ctx.write_verts(&mut scratch.cur_verts, &best_x) {
            return Some(
                eval_ctx
                    .mov_local
                    .iter()
                    .map(|&lu| scratch.cur_verts[lu])
                    .collect(),
            );
        }
    }
    None
}

#[allow(clippy::too_many_arguments)]
fn run_dual_lbfgs_patch(
    mesh: &mut MeshState,
    cache: &DualMeshCache,
    scratch: &mut DualPatchScratch,
    mov: &[usize],
    aff_faces: &[usize],
    aff_seeds: &[(usize, usize)],
    vertex_faces: &[Vec<usize>],
    vertex_neighbors: &[Vec<usize>],
    adj_limit: f64,
    initial_positions: &[CartesianPoint],
    initial_scales: &[f64],
    max_disp_frac: f64,
    contract: AngleContractId,
    thresholds: &QualityThresholds,
    max_iter: usize,
    mode: DualLossMode,
) -> bool {
    let Some(new_positions) = solve_dual_lbfgs_patch(
        mesh,
        cache,
        scratch,
        mov,
        aff_faces,
        aff_seeds,
        vertex_faces,
        vertex_neighbors,
        adj_limit,
        initial_positions,
        initial_scales,
        max_disp_frac,
        contract,
        thresholds,
        max_iter,
        mode,
    ) else {
        return false;
    };
    for (&u, p) in mov.iter().zip(new_positions) {
        mesh.move_vertex(u, p);
    }
    true
}

fn find_root(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}

fn union_roots(parent: &mut [usize], a: usize, b: usize) {
    let ra = find_root(parent, a);
    let rb = find_root(parent, b);
    if ra != rb {
        if ra < rb {
            parent[rb] = ra;
        } else {
            parent[ra] = rb;
        }
    }
}

/// Partition `movable` sites into connected components under `coupling_hops`-hop graph
/// adjacency in `vertex_neighbors`. For `DualPatchEvaluator`, two movable sites share
/// evaluated faces/cells/adj-pairs only within 3 hops, so components separated by >= 4
/// hops are mathematically decoupled and safe to solve in parallel.
fn partition_movable_components(
    movable: &[usize],
    vertex_neighbors: &[Vec<usize>],
    coupling_hops: usize,
) -> Vec<Vec<usize>> {
    if movable.is_empty() {
        return Vec::new();
    }
    if coupling_hops == 0 {
        let mut out: Vec<Vec<usize>> = movable.iter().map(|&u| vec![u]).collect();
        out.sort_unstable_by_key(|c| c[0]);
        return out;
    }
    if movable.len() == 1 {
        return vec![movable.to_vec()];
    }

    let n_verts = vertex_neighbors.len();
    let mut movable_idx: Vec<Option<usize>> = vec![None; n_verts];
    for (i, &u) in movable.iter().enumerate() {
        movable_idx[u] = Some(i);
    }
    let mut parent: Vec<usize> = (0..movable.len()).collect();
    let mut stamp: Vec<u32> = vec![0; n_verts];
    let mut cur_stamp: u32 = 0;
    let mut queue: VecDeque<(usize, usize)> = VecDeque::new();

    for (i, &u) in movable.iter().enumerate() {
        cur_stamp = cur_stamp.wrapping_add(1);
        if cur_stamp == 0 {
            stamp.fill(0);
            cur_stamp = 1;
        }
        stamp[u] = cur_stamp;
        queue.clear();
        queue.push_back((u, 0));
        while let Some((curr, depth)) = queue.pop_front() {
            if depth >= coupling_hops {
                continue;
            }
            for &nb in &vertex_neighbors[curr] {
                if stamp[nb] == cur_stamp {
                    continue;
                }
                stamp[nb] = cur_stamp;
                if let Some(j) = movable_idx[nb] {
                    union_roots(&mut parent, i, j);
                }
                if depth + 1 < coupling_hops {
                    queue.push_back((nb, depth + 1));
                }
            }
        }
    }

    let mut groups: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    for (i, &u) in movable.iter().enumerate() {
        let root = find_root(&mut parent, i);
        groups.entry(root).or_default().push(u);
    }
    let mut components: Vec<Vec<usize>> = groups
        .into_values()
        .map(|mut comp| {
            comp.sort_unstable();
            comp
        })
        .collect();
    components.sort_unstable_by_key(|comp| comp[0]);
    components
}

#[allow(clippy::too_many_arguments)]
fn collect_hop_patch(
    mesh: &MeshState,
    target_site: usize,
    rings: usize,
    allowed_movable: &BTreeSet<usize>,
    vertex_faces: &[Vec<usize>],
    vertex_neighbors: &[Vec<usize>],
    site_seed: &[Option<usize>],
    fixed_sites: &BTreeSet<usize>,
) -> (Vec<usize>, Vec<usize>, Vec<(usize, usize)>) {
    let mut visited = BTreeSet::new();
    let mut queue = std::collections::VecDeque::new();
    visited.insert(target_site);
    queue.push_back((target_site, 0usize));
    while let Some((u, depth)) = queue.pop_front() {
        if depth >= rings {
            continue;
        }
        for &nb in &vertex_neighbors[u] {
            if !vertex_faces[nb].is_empty() && visited.insert(nb) {
                queue.push_back((nb, depth + 1));
            }
        }
    }
    let mov: Vec<usize> = visited
        .into_iter()
        .filter(|u| allowed_movable.contains(u))
        .collect();
    let mut aff_faces_set = BTreeSet::new();
    for &u in &mov {
        aff_faces_set.extend(vertex_faces[u].iter().copied());
    }
    let aff_faces: Vec<usize> = aff_faces_set.into_iter().collect();
    let mut aff_sites_set = BTreeSet::new();
    for &f in &aff_faces {
        for v in mesh.triangles()[f] {
            if !fixed_sites.contains(&v) {
                aff_sites_set.insert(v);
            }
        }
    }
    let aff_seeds: Vec<(usize, usize)> = aff_sites_set
        .into_iter()
        .filter_map(|v| site_seed[v].map(|seed| (v, seed)))
        .collect();
    (mov, aff_faces, aff_seeds)
}

fn collect_changed_faces(moved_sites: &[usize], vertex_faces: &[Vec<usize>]) -> Vec<usize> {
    let mut faces = BTreeSet::new();
    for &u in moved_sites {
        faces.extend(vertex_faces[u].iter().copied());
    }
    faces.into_iter().collect()
}

fn collect_changed_seeds(
    mesh: &MeshState,
    changed_faces: &[usize],
    site_seed: &[Option<usize>],
    edge_sites: &BTreeSet<usize>,
) -> Vec<(usize, usize)> {
    let mut sites = BTreeSet::new();
    for &face in changed_faces {
        for v in mesh.triangles()[face] {
            if !edge_sites.contains(&v) {
                sites.insert(v);
            }
        }
    }
    sites
        .into_iter()
        .filter_map(|v| site_seed[v].map(|seed| (v, seed)))
        .collect()
}

fn extend_scan_sites_from_faces(
    mesh: &MeshState,
    faces: &[usize],
    edge_sites: &BTreeSet<usize>,
    scan_sites: &mut BTreeSet<usize>,
) {
    for &face in faces {
        for v in mesh.triangles()[face] {
            if !edge_sites.contains(&v) {
                scan_sites.insert(v);
            }
        }
    }
}

#[cfg(test)]
fn collect_warnings_cached(
    verts: &[CartesianPoint],
    cache: &DualMeshCache,
    scan_sites: &BTreeSet<usize>,
    ratio_limit: f64,
    cv_limit: f64,
) -> Vec<(bool, f64, f64, usize)> {
    let mut scan_face_set = BTreeSet::new();
    for &site in scan_sites {
        scan_face_set.extend(cache.cell_faces[site].iter().copied());
    }
    let scan_faces: Vec<usize> = scan_face_set.into_iter().collect();
    let scan_face_cc: Vec<Option<CartesianPoint>> = scan_faces
        .iter()
        .map(|&f| triangle_circumcenter(verts, cache.triangles[f]))
        .collect();

    let mut warnings = Vec::new();
    for &site in scan_sites {
        let cell_faces = &cache.cell_faces[site];
        if cell_faces.is_empty() {
            continue;
        }
        let Some((ratio, cv, _, _)) = eval_cell_from_faces(verts[site], cell_faces, None, |f| {
            scan_faces
                .binary_search(&f)
                .ok()
                .and_then(|idx| scan_face_cc[idx])
        }) else {
            continue;
        };
        if ratio > ratio_limit || cv > cv_limit {
            warnings.push((ratio > ratio_limit, ratio, cv, site));
        }
    }
    warnings.sort_by(|a, b| {
        b.0.cmp(&a.0)
            .then_with(|| b.1.total_cmp(&a.1))
            .then_with(|| b.2.total_cmp(&a.2))
            .then_with(|| a.3.cmp(&b.3))
    });
    warnings
}

#[allow(clippy::too_many_arguments)]
fn collect_warnings_with_adj(
    verts: &[CartesianPoint],
    cache: &DualMeshCache,
    scan_sites: &BTreeSet<usize>,
    vertex_neighbors: &[Vec<usize>],
    edge_sites: &BTreeSet<usize>,
    ratio_limit: f64,
    cv_limit: f64,
    adj_warn_limit: f64,
) -> Vec<(bool, f64, f64, usize)> {
    let mut eval_sites = scan_sites.clone();
    for &site in scan_sites {
        for &nb in &vertex_neighbors[site] {
            if !edge_sites.contains(&nb) && !cache.cell_faces[nb].is_empty() {
                eval_sites.insert(nb);
            }
        }
    }
    let mut scan_face_set = BTreeSet::new();
    for &site in &eval_sites {
        scan_face_set.extend(cache.cell_faces[site].iter().copied());
    }
    let scan_faces: Vec<usize> = scan_face_set.into_iter().collect();
    let scan_face_cc: Vec<Option<CartesianPoint>> = if scan_faces.len() >= 256 {
        scan_faces
            .par_iter()
            .map(|&f| triangle_circumcenter(verts, cache.triangles[f]))
            .collect()
    } else {
        scan_faces
            .iter()
            .map(|&f| triangle_circumcenter(verts, cache.triangles[f]))
            .collect()
    };
    let eval_vec: Vec<usize> = eval_sites.into_iter().collect();
    let metrics: Vec<Option<(f64, f64, f64)>> = if eval_vec.len() >= 256 {
        eval_vec
            .par_iter()
            .map(|&site| {
                let cell_faces = &cache.cell_faces[site];
                if cell_faces.is_empty() {
                    return None;
                }
                let (ratio, cv, area, _) =
                    eval_cell_from_faces(verts[site], cell_faces, None, |f| {
                        scan_faces
                            .binary_search(&f)
                            .ok()
                            .and_then(|fi| scan_face_cc[fi])
                    })?;
                Some((ratio, cv, area))
            })
            .collect()
    } else {
        let mut out = vec![None; eval_vec.len()];
        for (idx, &site) in eval_vec.iter().enumerate() {
            let cell_faces = &cache.cell_faces[site];
            if cell_faces.is_empty() {
                continue;
            }
            if let Some((ratio, cv, area, _)) =
                eval_cell_from_faces(verts[site], cell_faces, None, |f| {
                    scan_faces
                        .binary_search(&f)
                        .ok()
                        .and_then(|fi| scan_face_cc[fi])
                })
            {
                out[idx] = Some((ratio, cv, area));
            }
        }
        out
    };

    let mut warnings = Vec::new();
    for &site in scan_sites {
        let Ok(idx) = eval_vec.binary_search(&site) else {
            continue;
        };
        let Some((ratio, cv, area)) = metrics[idx] else {
            continue;
        };
        let mut max_adj = 1.0_f64;
        for &nb in &vertex_neighbors[site] {
            if edge_sites.contains(&nb) {
                continue;
            }
            if let Ok(nb_idx) = eval_vec.binary_search(&nb) {
                if let Some((_, _, nb_area)) = metrics[nb_idx] {
                    max_adj = max_adj.max((area.max(nb_area) / area.min(nb_area)).sqrt());
                }
            }
        }
        let adj_warn = max_adj > adj_warn_limit;
        if ratio > ratio_limit || cv > cv_limit || adj_warn {
            let eff_ratio = if adj_warn {
                ratio.max(ratio_limit * (max_adj / adj_warn_limit))
            } else {
                ratio
            };
            warnings.push((ratio > ratio_limit || adj_warn, eff_ratio, cv, site));
        }
    }
    warnings.sort_by(|a, b| {
        b.0.cmp(&a.0)
            .then_with(|| b.1.total_cmp(&a.1))
            .then_with(|| b.2.total_cmp(&a.2))
            .then_with(|| a.3.cmp(&b.3))
    });
    warnings
}

struct DualRoundMesh<'a> {
    cache: &'a DualMeshCache,
    vertex_faces: &'a [Vec<usize>],
    vertex_neighbors: &'a [Vec<usize>],
    site_seed: &'a [Option<usize>],
    edge_sites: &'a BTreeSet<usize>,
    initial_positions: &'a [CartesianPoint],
    initial_scales: &'a [f64],
    contract: AngleContractId,
    thresholds: &'a QualityThresholds,
    timing_enabled: bool,
}

struct DualRoundState<'a> {
    scratch: &'a mut DualPatchScratch,
    scan_sites: Option<&'a mut BTreeSet<usize>>,
}

fn run_dual_lbfgs_round(
    mesh: &mut MeshState,
    ctx: &DualRoundMesh<'_>,
    state: &mut DualRoundState<'_>,
    warnings: &[(bool, f64, f64, usize)],
    allowed_movable: &BTreeSet<usize>,
    (rings, patch_disp_frac, max_iter, mode, phase_label): (usize, f64, usize, DualLossMode, &str),
    certify: &mut DualCertifyFn<'_>,
) -> usize {
    let adj_target = adj_ratio_target(ctx.thresholds);
    let adj_warn_limit = ctx.thresholds.max_adjacent_resolution_ratio_warn;
    let mut round_orig: BTreeMap<usize, CartesianPoint> = BTreeMap::new();
    let mut round_moved_faces: BTreeSet<usize> = BTreeSet::new();
    let mut round_patches = 0usize;
    let mut round_before_adj = adj_target;

    for &(_, _, _, target_site) in warnings {
        let (mov, aff_faces, aff_seeds) = collect_hop_patch(
            mesh,
            target_site,
            rings,
            allowed_movable,
            ctx.vertex_faces,
            ctx.vertex_neighbors,
            ctx.site_seed,
            ctx.edge_sites,
        );
        if mov.is_empty() {
            continue;
        }
        let patch_before_adj = local_adj_stats_cached(
            mesh.vertices(),
            ctx.cache,
            &aff_seeds,
            ctx.vertex_neighbors,
            ctx.site_seed,
            ctx.edge_sites,
            adj_warn_limit,
        )
        .map_or(adj_target, |(adj, _)| adj);
        let patch_orig: Vec<CartesianPoint> = mov.iter().map(|&u| mesh.vertices()[u]).collect();
        if run_dual_lbfgs_patch(
            mesh,
            ctx.cache,
            state.scratch,
            &mov,
            &aff_faces,
            &aff_seeds,
            ctx.vertex_faces,
            ctx.vertex_neighbors,
            patch_before_adj.max(adj_target),
            ctx.initial_positions,
            ctx.initial_scales,
            patch_disp_frac,
            ctx.contract,
            ctx.thresholds,
            max_iter,
            mode,
        ) {
            for (&u, &p) in mov.iter().zip(&patch_orig) {
                round_orig.entry(u).or_insert(p);
            }
            round_moved_faces.extend(aff_faces);
            round_before_adj = round_before_adj.max(patch_before_adj);
            round_patches += 1;
        }
    }

    if round_patches == 0 {
        return 0;
    }

    let batch_faces: Vec<usize> = round_moved_faces.into_iter().collect();
    let batch_seeds = collect_changed_seeds(mesh, &batch_faces, ctx.site_seed, ctx.edge_sites);
    let batch_adj_ok = local_adjacent_resolution_ok_cached(
        mesh.vertices(),
        ctx.cache,
        &batch_seeds,
        ctx.vertex_neighbors,
        ctx.site_seed,
        ctx.edge_sites,
        round_before_adj.max(adj_target),
    );
    if batch_adj_ok && certify(mesh, &batch_faces).is_ok() {
        if let Some(scan) = state.scan_sites.as_deref_mut() {
            extend_scan_sites_from_faces(mesh, &batch_faces, ctx.edge_sites, scan);
        }
        return round_patches;
    }

    // Batch check failed: roll back the round and fall back to per-patch certification.
    for (&u, &p) in &round_orig {
        mesh.move_vertex(u, p);
    }

    let mut fallback_accepted = 0usize;
    for &(_, _, _, target_site) in warnings {
        let (mov, aff_faces, aff_seeds) = collect_hop_patch(
            mesh,
            target_site,
            rings,
            allowed_movable,
            ctx.vertex_faces,
            ctx.vertex_neighbors,
            ctx.site_seed,
            ctx.edge_sites,
        );
        if mov.is_empty() {
            continue;
        }
        let patch_adj_limit = local_adj_stats_cached(
            mesh.vertices(),
            ctx.cache,
            &aff_seeds,
            ctx.vertex_neighbors,
            ctx.site_seed,
            ctx.edge_sites,
            adj_warn_limit,
        )
        .map_or(adj_target, |(adj, _)| adj.max(adj_target));
        let patch_orig: Vec<CartesianPoint> = mov.iter().map(|&u| mesh.vertices()[u]).collect();
        if run_dual_lbfgs_patch(
            mesh,
            ctx.cache,
            state.scratch,
            &mov,
            &aff_faces,
            &aff_seeds,
            ctx.vertex_faces,
            ctx.vertex_neighbors,
            patch_adj_limit,
            ctx.initial_positions,
            ctx.initial_scales,
            patch_disp_frac,
            ctx.contract,
            ctx.thresholds,
            max_iter,
            mode,
        ) {
            let adj_ok = local_adjacent_resolution_ok_cached(
                mesh.vertices(),
                ctx.cache,
                &aff_seeds,
                ctx.vertex_neighbors,
                ctx.site_seed,
                ctx.edge_sites,
                patch_adj_limit,
            );
            let cert_res = if adj_ok {
                certify(mesh, &aff_faces)
            } else {
                Err("local adjacent resolution ratio exceeded limit".to_string())
            };
            match cert_res {
                Ok(()) => {
                    fallback_accepted += 1;
                    if let Some(scan) = state.scan_sites.as_deref_mut() {
                        extend_scan_sites_from_faces(mesh, &aff_faces, ctx.edge_sites, scan);
                    }
                }
                Err(reason) => {
                    if ctx.timing_enabled {
                        eprintln!(
                            "earthmesh_cli: cmrc_detail phase={phase_label} \
                             site={target_site} rings={rings} reason={reason}"
                        );
                    }
                    for (&u, &p) in mov.iter().zip(&patch_orig) {
                        mesh.move_vertex(u, p);
                    }
                }
            }
        }
    }
    fallback_accepted
}

#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub(super) struct DualQualitySummary {
    pub(super) max_ratio: f64,
    pub(super) ratio_warnings: usize,
    pub(super) max_cv: f64,
    pub(super) cv_warnings: usize,
    pub(super) max_adj: f64,
    pub(super) adj_warnings: usize,
}

pub(super) fn dual_quality_summary(
    mesh: &MeshState,
    edge_sites: &BTreeSet<usize>,
    thresholds: &QualityThresholds,
) -> Option<DualQualitySummary> {
    let ratio_limit = thresholds.aspect_ratio_warn;
    let cv_limit = thresholds.cell_edge_cv_warn;
    let adj_limit = thresholds.max_adjacent_resolution_ratio_warn;
    let n_verts = mesh.vertices().len();
    let mut site_seed: Vec<Option<usize>> = vec![None; n_verts];
    for face in mesh.active_triangle_slots() {
        for site in mesh.triangles()[face] {
            site_seed[site].get_or_insert(face);
        }
    }
    let mut is_edge = vec![false; n_verts];
    for &site in edge_sites {
        if site < n_verts {
            is_edge[site] = true;
        }
    }
    let interior: Vec<(usize, usize)> = site_seed
        .iter()
        .enumerate()
        .filter_map(|(site, seed)| {
            (!is_edge[site])
                .then_some(*seed)
                .flatten()
                .map(|s| (site, s))
        })
        .collect();
    let samples: Vec<(usize, f64, f64, f64)> = interior
        .par_iter()
        .map(|&(site, seed)| {
            let cell = mesh.voronoi_cell_from(site, seed).ok()?;
            let (ratio, cv) = dual_edge_metrics(&cell)?;
            let p0 = normalized_point(mesh.vertices()[site])?;
            let area = voronoi_cell_area(p0, &cell)?;
            Some((site, ratio, cv, area))
        })
        .collect::<Option<Vec<_>>>()?;
    let mut areas = vec![None; n_verts];
    let mut summary = DualQualitySummary {
        max_adj: 1.0,
        ..DualQualitySummary::default()
    };
    for (site, ratio, cv, area) in samples {
        areas[site] = Some(area);
        summary.max_ratio = summary.max_ratio.max(ratio);
        summary.ratio_warnings += usize::from(ratio > ratio_limit);
        summary.max_cv = summary.max_cv.max(cv);
        summary.cv_warnings += usize::from(cv > cv_limit);
    }
    let (max_adj, adj_warnings) = mesh
        .triangles()
        .par_chunks(4096)
        .enumerate()
        .map(|(chunk, triangles)| {
            let start = chunk * 4096;
            let mut local_max = 1.0_f64;
            let mut local_w = 0usize;
            for (offset, &tri) in triangles.iter().enumerate() {
                let face = start + offset;
                if !mesh.is_triangle_live(face) {
                    continue;
                }
                let nbrs = mesh.neighbours()[face];
                for (corner, &other) in nbrs.iter().enumerate() {
                    if other == 0 || !mesh.is_triangle_live(other) || face < other {
                        let u = tri[(corner + 1) % 3];
                        let v = tri[(corner + 2) % 3];
                        if let (Some(au), Some(av)) = (areas[u], areas[v]) {
                            let adj = (au.max(av) / au.min(av)).sqrt();
                            local_max = local_max.max(adj);
                            local_w += usize::from(adj > adj_limit);
                        }
                    }
                }
            }
            (local_max, local_w)
        })
        .reduce(|| (1.0_f64, 0usize), |a, b| (a.0.max(b.0), a.1 + b.1));
    summary.max_adj = max_adj;
    summary.adj_warnings = adj_warnings;
    Some(summary)
}

fn spherical_voronoi_centroid(
    site_pt: CartesianPoint,
    corners: &[CartesianPoint],
) -> Option<CartesianPoint> {
    let p0 = normalized_point(site_pt)?;
    if corners.len() < 3 {
        return None;
    }
    let mut sum = CartesianPoint::new(0.0, 0.0, 0.0);
    let mut area_sum = 0.0_f64;
    for (&a, &b) in corners.iter().zip(corners.iter().cycle().skip(1)) {
        let num = dot(p0, cross(a, b)).abs();
        let den = 1.0 + dot(p0, a) + dot(a, b) + dot(b, p0);
        let at = 2.0 * num.atan2(den);
        if !at.is_finite() || at <= 0.0 {
            continue;
        }
        area_sum += at;
        sum.x += at * (p0.x + a.x + b.x) / 3.0;
        sum.y += at * (p0.y + a.y + b.y) / 3.0;
        sum.z += at * (p0.z + a.z + b.z) / 3.0;
    }
    if !area_sum.is_finite() || area_sum <= 0.0 {
        return None;
    }
    normalized_point(sum)
}

type SiteTopology = (Vec<Option<usize>>, Vec<Vec<usize>>, Vec<Vec<usize>>);

fn build_site_topology(mesh: &MeshState) -> SiteTopology {
    let n_verts = mesh.vertices().len();
    let mut site_seed: Vec<Option<usize>> = vec![None; n_verts];
    let mut vertex_faces: Vec<Vec<usize>> = vec![Vec::new(); n_verts];
    let mut vertex_neighbors: Vec<Vec<usize>> = vec![Vec::new(); n_verts];
    for face in mesh.active_triangle_slots() {
        let tri = mesh.triangles()[face];
        for site in tri {
            site_seed[site].get_or_insert(face);
            vertex_faces[site].push(face);
            for other in tri {
                if other != site {
                    vertex_neighbors[site].push(other);
                }
            }
        }
    }
    vertex_neighbors.par_iter_mut().for_each(|nbrs| {
        nbrs.sort_unstable();
        nbrs.dedup();
    });
    (site_seed, vertex_faces, vertex_neighbors)
}

fn build_interior_spring_edges(mesh: &MeshState) -> Vec<(usize, usize, usize, usize)> {
    let mut by_edge: BTreeMap<(usize, usize), [Option<usize>; 2]> = BTreeMap::new();
    for face in mesh.active_triangle_slots() {
        let tri = mesh.triangles()[face];
        for corner in 0..3 {
            let a = tri[(corner + 1) % 3];
            let b = tri[(corner + 2) % 3];
            let opp = tri[corner];
            let key = if a < b { (a, b) } else { (b, a) };
            let entry = by_edge.entry(key).or_insert([None, None]);
            if entry[0].is_none() {
                entry[0] = Some(opp);
            } else if entry[1].is_none() {
                entry[1] = Some(opp);
            }
        }
    }
    by_edge
        .into_iter()
        .filter_map(|((u, v), opps)| Some((u, v, opps[0]?, opps[1]?)))
        .collect()
}

fn relax_angle_guards(contract: AngleContractId) -> (f64, f64) {
    let window = AngleContract::for_id(contract).internal;
    let span = window.maximum_degrees - window.minimum_degrees;
    let margin = 0.06_f64.min(0.15 * span);
    (
        window.minimum_degrees + margin,
        window.maximum_degrees - margin,
    )
}

fn cos_angle_at_apex(apex: CartesianPoint, a: CartesianPoint, b: CartesianPoint) -> Option<f64> {
    let u = add_points(a, scale_point(apex, -1.0));
    let v = add_points(b, scale_point(apex, -1.0));
    let mu = magnitude(u);
    let mv = magnitude(v);
    if !mu.is_finite() || mu <= 1.0e-15 || !mv.is_finite() || mv <= 1.0e-15 {
        return None;
    }
    Some((dot(u, v) / (mu * mv)).clamp(-1.0, 1.0))
}

fn certify_or_damp_relaxation(
    mesh: &mut MeshState,
    active: &[usize],
    checkpoint: &[CartesianPoint],
    aff_faces: &[usize],
    lo_guard: f64,
    hi_guard: f64,
    certify: &mut DualCertifyFn<'_>,
) -> bool {
    if aff_faces.is_empty() || certify(mesh, aff_faces).is_ok() {
        return true;
    }
    let final_pos: Vec<CartesianPoint> = active.iter().map(|&u| mesh.vertices()[u]).collect();
    for &t in &[0.5_f64, 0.25, 0.125] {
        for (&u, &fp) in active.iter().zip(&final_pos) {
            let cp = checkpoint[u];
            if let Some(interp) =
                normalized_point(add_points(scale_point(cp, 1.0 - t), scale_point(fp, t)))
            {
                mesh.move_vertex(u, interp);
            }
        }
        if angle_range(mesh, aff_faces.iter().copied())
            .is_some_and(|(mn, mx)| mn >= lo_guard && mx <= hi_guard)
            && certify(mesh, aff_faces).is_ok()
        {
            return true;
        }
    }
    for &u in active {
        mesh.move_vertex(u, checkpoint[u]);
    }
    false
}

pub(super) const MAX_WEIGHTED_BAND_DISTANCE: f64 = 6.0;

#[derive(Clone, Copy, PartialEq)]
struct OrdDist(f64);

impl Eq for OrdDist {}

impl PartialOrd for OrdDist {
    fn partial_cmp(&self, other: &Self) -> Option<std::cmp::Ordering> {
        Some(self.cmp(other))
    }
}

impl Ord for OrdDist {
    fn cmp(&self, other: &Self) -> std::cmp::Ordering {
        other.0.total_cmp(&self.0) // min-heap ordering
    }
}

/// Level-weighted Dijkstra distance from transition seam seeds.
/// Edge traversal cost across `(u, v)` is `1.0 / 2^(min(lvl_u, lvl_v).min(10))`:
/// at `L=0` distance `<= 6.0` is `<= 6` coarse rings (strictly inside regional frame),
/// while at `L=1` it reaches `12` rings and at `L=2` it reaches `24` rings.
pub(super) fn weighted_transition_distances(
    vertex_neighbors: &[Vec<usize>],
    site_delivered_level: &[Option<usize>],
    seeds: impl IntoIterator<Item = usize>,
    max_dist: f64,
) -> Vec<f64> {
    let n = vertex_neighbors.len();
    let mut dist = vec![f64::INFINITY; n];
    let mut heap = std::collections::BinaryHeap::new();
    for s in seeds {
        if s < n && dist[s] > 0.0 {
            dist[s] = 0.0;
            heap.push((OrdDist(0.0), s));
        }
    }
    while let Some((OrdDist(d), u)) = heap.pop() {
        if d > dist[u] || d >= max_dist {
            continue;
        }
        let lu = site_delivered_level.get(u).copied().flatten().unwrap_or(0);
        for &v in &vertex_neighbors[u] {
            if v >= n {
                continue;
            }
            let lv = site_delivered_level.get(v).copied().flatten().unwrap_or(0);
            let min_l = lu.min(lv).min(10);
            let step = 1.0_f64 / (1usize << min_l) as f64;
            let nd = d + step;
            if nd <= max_dist && nd + 1.0e-12 < dist[v] {
                dist[v] = nd;
                heap.push((OrdDist(nd), v));
            }
        }
    }
    dist
}

fn collect_transition_band_active_sites(
    cache: &DualMeshCache,
    edge_sites: &BTreeSet<usize>,
    fixed_sites: &BTreeSet<usize>,
    vertex_faces: &[Vec<usize>],
    vertex_neighbors: &[Vec<usize>],
    site_delivered_level: &[Option<usize>],
) -> Vec<usize> {
    let n_verts = vertex_faces.len();
    let mut seeds = Vec::new();
    for u in 0..n_verts {
        if edge_sites.contains(&u) || vertex_faces[u].is_empty() {
            continue;
        }
        let u_lvl = site_delivered_level.get(u).copied().flatten();
        // Seed only true coarsening-transition sites (degree >= 7 or delivered-level
        // seam), never far-field uniform icosahedron pentagons.
        let is_transition_seed = vertex_neighbors[u].len() >= 7
            || vertex_neighbors[u]
                .iter()
                .any(|&nb| site_delivered_level.get(nb).copied().flatten() != u_lvl);
        if is_transition_seed {
            seeds.push(u);
        }
    }
    let dist = weighted_transition_distances(
        vertex_neighbors,
        site_delivered_level,
        seeds,
        MAX_WEIGHTED_BAND_DISTANCE,
    );
    let mut band = Vec::new();
    for (u, &d) in dist.iter().enumerate() {
        if d <= MAX_WEIGHTED_BAND_DISTANCE
            && !fixed_sites.contains(&u)
            && !edge_sites.contains(&u)
            && !vertex_faces[u].is_empty()
            && !cache.cell_faces[u].is_empty()
        {
            band.push(u);
        }
    }
    band
}

fn diffuse_log_h(
    verts: &[CartesianPoint],
    vertex_neighbors: &[Vec<usize>],
    active: &[usize],
    iters: usize,
) -> Vec<f64> {
    let n_verts = verts.len();
    let mut log_h = vec![0.0_f64; n_verts];
    let mut has_h = vec![false; n_verts];
    for u in 0..n_verts {
        if vertex_neighbors[u].is_empty() {
            continue;
        }
        let pu = verts[u];
        let mut sum = 0.0_f64;
        let mut cnt = 0usize;
        for &nb in &vertex_neighbors[u] {
            let d = arc_length_unit_sphere(pu, verts[nb]);
            if d.is_finite() && d > 0.0 {
                sum += d;
                cnt += 1;
            }
        }
        if cnt > 0 {
            log_h[u] = (sum / cnt as f64).ln();
            has_h[u] = true;
        }
    }
    for _ in 0..iters {
        for &u in active {
            if !has_h[u] {
                continue;
            }
            let mut sum = 0.0_f64;
            let mut cnt = 0usize;
            for &nb in &vertex_neighbors[u] {
                if has_h[nb] {
                    sum += log_h[nb];
                    cnt += 1;
                }
            }
            if cnt > 0 {
                log_h[u] = 0.2 * log_h[u] + 0.8 * (sum / cnt as f64);
            }
        }
    }
    log_h.iter().map(|v| v.exp()).collect()
}

fn tri_angles_and_orientation_ok(
    a: CartesianPoint,
    b: CartesianPoint,
    c: CartesianPoint,
    lo_deg: f64,
    hi_deg: f64,
) -> Option<(f64, f64)> {
    let orient = dot(a, cross(b, c));
    if !orient.is_finite() || orient <= 0.0 {
        return None;
    }
    let ang = |p: CartesianPoint, q: CartesianPoint, r: CartesianPoint| -> Option<f64> {
        let u = normalized_point(cross(p, q))?;
        let v = normalized_point(cross(p, r))?;
        Some(dot(u, v).clamp(-1.0, 1.0).acos().to_degrees())
    };
    let a0 = ang(a, b, c)?;
    let a1 = ang(b, c, a)?;
    let a2 = ang(c, a, b)?;
    let mn = a0.min(a1).min(a2);
    let mx = a0.max(a1).max(a2);
    if mn < lo_deg || mx > hi_deg {
        return None;
    }
    Some((mn, mx))
}

/// Certificate-guarded spherical Delaunay `5-7` edge flips inside the active
/// transition band. Preserves vertex degrees in `{5, 6, 7}`, `max_adjacent_level_delta <= 1`,
/// positive outward orientation, and the internal angle window `[lo_guard, hi_guard]`.
#[allow(clippy::too_many_arguments)]
fn flip_transition_edges_in_band(
    mesh: &mut MeshState,
    active_set: &[bool],
    edge_sites: &BTreeSet<usize>,
    fixed_sites: &BTreeSet<usize>,
    vertex_neighbors: &[Vec<usize>],
    site_delivered_level: &[Option<usize>],
    lo_guard: f64,
    hi_guard: f64,
    certify: &mut DualCertifyFn<'_>,
) -> usize {
    let verts = mesh.vertices();
    let tris = mesh.triangles();
    let nbrs = mesh.neighbours();
    let mut candidates: Vec<(i64, usize, usize, usize, usize)> = Vec::new();
    let mut seen_edges = BTreeSet::new();

    for face_a in mesh.active_triangle_slots() {
        let tri_a = tris[face_a];
        for corner_a in 0..3 {
            let v_opp_a = tri_a[corner_a];
            let u = tri_a[(corner_a + 1) % 3];
            let v = tri_a[(corner_a + 2) % 3];
            let key = (u.min(v), u.max(v));
            if !seen_edges.insert(key) {
                continue;
            }
            let face_b = nbrs[face_a][corner_a];
            if face_b == 0 || face_b == face_a || !mesh.is_triangle_live(face_b) {
                continue;
            }
            let Some(corner_b) = (0..3).find(|&c| nbrs[face_b][c] == face_a) else {
                continue;
            };
            let tri_b = tris[face_b];
            if tri_b[(corner_b + 1) % 3] != v || tri_b[(corner_b + 2) % 3] != u {
                continue;
            }
            let v_opp_b = tri_b[corner_b];
            if ![u, v, v_opp_a, v_opp_b].iter().all(|&s| {
                s < active_set.len()
                    && active_set[s]
                    && !fixed_sites.contains(&s)
                    && !edge_sites.contains(&s)
            }) {
                continue;
            }
            if let (Some(la), Some(lb)) = (
                site_delivered_level.get(v_opp_a).copied().flatten(),
                site_delivered_level.get(v_opp_b).copied().flatten(),
            ) {
                if la.abs_diff(lb) > 1 {
                    continue;
                }
            }
            // Degree guard: keep all vertex degrees strictly in {5, 6, 7}.
            let deg_u = vertex_neighbors[u].len();
            let deg_v = vertex_neighbors[v].len();
            let deg_a = vertex_neighbors[v_opp_a].len();
            let deg_b = vertex_neighbors[v_opp_b].len();
            if deg_u < 6 || deg_v < 6 || deg_a > 6 || deg_b > 6 {
                continue;
            }
            if vertex_neighbors[v_opp_a].contains(&v_opp_b) {
                continue;
            }
            let (Some((omin_a, omax_a)), Some((omin_b, omax_b))) = (
                tri_angles_and_orientation_ok(verts[v_opp_a], verts[u], verts[v], 0.0, 180.0),
                tri_angles_and_orientation_ok(verts[v_opp_b], verts[v], verts[u], 0.0, 180.0),
            ) else {
                continue;
            };
            let old_min = omin_a.min(omin_b);
            let old_max = omax_a.max(omax_b);
            let (Some((nmin_a, nmax_a)), Some((nmin_b, nmax_b))) = (
                tri_angles_and_orientation_ok(
                    verts[v_opp_a],
                    verts[u],
                    verts[v_opp_b],
                    lo_guard,
                    hi_guard,
                ),
                tri_angles_and_orientation_ok(
                    verts[v_opp_b],
                    verts[v],
                    verts[v_opp_a],
                    lo_guard,
                    hi_guard,
                ),
            ) else {
                continue;
            };
            let new_min = nmin_a.min(nmin_b);
            let new_max = nmax_a.max(nmax_b);
            let improves =
                new_min > old_min + 0.5 || (new_max < old_max - 1.0 && new_min >= old_min - 0.5);
            if !improves {
                continue;
            }
            let score = (new_min - old_min) + 0.5 * (old_max - new_max);
            let q = (score * 1.0e6).round() as i64;
            candidates.push((q, key.0, key.1, face_a, corner_a));
        }
    }

    if candidates.is_empty() {
        return 0;
    }
    candidates.sort_by(|a, b| {
        b.0.cmp(&a.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });

    let mut used = vec![false; active_set.len()];
    let mut accepted_flips = 0usize;
    for (_, _, _, face_a, corner_a) in candidates {
        let tri_a = mesh.triangles()[face_a];
        let v_opp_a = tri_a[corner_a];
        let u = tri_a[(corner_a + 1) % 3];
        let v = tri_a[(corner_a + 2) % 3];
        let face_b = mesh.neighbours()[face_a][corner_a];
        let Some(corner_b) = (0..3).find(|&c| mesh.neighbours()[face_b][c] == face_a) else {
            continue;
        };
        let v_opp_b = mesh.triangles()[face_b][corner_b];
        if used[u] || used[v] || used[v_opp_a] || used[v_opp_b] {
            continue;
        }
        let seed: BTreeSet<usize> = [face_a, face_b].into_iter().collect();
        let patch = mesh.snapshot_around(&seed);
        if mesh.flip_edge(face_a, corner_a).is_ok() {
            if certify(mesh, &[face_a, face_b]).is_ok() {
                used[u] = true;
                used[v] = true;
                used[v_opp_a] = true;
                used[v_opp_b] = true;
                accepted_flips += 1;
            } else {
                let _ = mesh.restore_patch(patch);
            }
        }
    }
    accepted_flips
}

/// Stage A (v5): Interleaved macro-cycles combining wide-band diffused `log_h`
/// OLAM-2cos spring sweeps, density-weighted `Hybrid HR95 + SCVT` sweeps, and
/// certificate-guarded spherical Delaunay `5-7` edge flips.
#[allow(clippy::too_many_arguments)]
pub(super) fn relax_transition_zones_whole_mesh(
    mesh: &mut MeshState,
    edge_sites: &BTreeSet<usize>,
    fixed_sites: &BTreeSet<usize>,
    site_delivered_level: &[Option<usize>],
    contract: AngleContractId,
    macro_cycles: usize,
    spring_iters: usize,
    cvt_iters: usize,
    allow_flips: bool,
    step_scale: f64,
    timing_enabled: bool,
    certify: &mut DualCertifyFn<'_>,
) -> (usize, usize) {
    if macro_cycles == 0 || (spring_iters == 0 && cvt_iters == 0 && !allow_flips) {
        return (0, 0);
    }
    let started = Instant::now();
    let n_verts = mesh.vertices().len();
    let (mut site_seed, mut vertex_faces, mut vertex_neighbors) = build_site_topology(mesh);
    let Some(mut cache) = DualMeshCache::build(mesh, &site_seed, edge_sites) else {
        return (0, 0);
    };

    let mut active = collect_transition_band_active_sites(
        &cache,
        edge_sites,
        fixed_sites,
        &vertex_faces,
        &vertex_neighbors,
        site_delivered_level,
    );
    if active.is_empty() {
        return (0, 0);
    }
    let mut active_set = vec![false; n_verts];
    for &u in &active {
        active_set[u] = true;
    }

    let initial_positions = mesh.vertices().to_vec();
    let initial_scales: Vec<f64> = (0..n_verts)
        .into_par_iter()
        .map(|u| local_vertex_edge_scale(mesh, u, &vertex_faces[u]).unwrap_or(0.0))
        .collect();
    let (lo_guard, hi_guard) = relax_angle_guards(contract);
    let max_disp_factor = 3.5 * step_scale;
    let mut spring_moves = 0usize;
    let mut cvt_moves = 0usize;
    let mut flip_count = 0usize;
    let mut checkpoint = initial_positions.clone();
    let mut forces = vec![CartesianPoint::new(0.0, 0.0, 0.0); n_verts];
    let mut wsums = vec![0.0_f64; n_verts];
    let mut corners_buf = Vec::with_capacity(16);

    for _cycle in 0..macro_cycles {
        let target_h = diffuse_log_h(mesh.vertices(), &vertex_neighbors, &active, 300);

        // Sub-stage A1: Smooth-target OLAM-2cos spring sweeps.
        if spring_iters > 0 {
            let spring_edges = build_interior_spring_edges(mesh);
            let spring_aff_faces = collect_changed_faces(&active, &vertex_faces);
            let target_dc: Vec<f64> = spring_edges
                .iter()
                .map(|&(u, v, _, _)| (target_h[u] * target_h[v]).sqrt())
                .collect();

            for iter in 0..spring_iters {
                forces.fill(CartesianPoint::new(0.0, 0.0, 0.0));
                wsums.fill(0.0);
                let verts = mesh.vertices();
                for (&(u, v, opp0, opp1), &t_dc) in spring_edges.iter().zip(&target_dc) {
                    let p0 = verts[u];
                    let p1 = verts[v];
                    let dvec = add_points(p1, scale_point(p0, -1.0));
                    let chord = magnitude(dvec);
                    let el = arc_length_unit_sphere(p0, p1);
                    if !chord.is_finite() || chord <= 1.0e-12 || !el.is_finite() || el <= 1.0e-12 {
                        continue;
                    }
                    let (Some(c0), Some(c1)) = (
                        cos_angle_at_apex(verts[opp0], p0, p1),
                        cos_angle_at_apex(verts[opp1], p0, p1),
                    ) else {
                        continue;
                    };
                    let w_e = (2.0 * (c0 + c1)).clamp(0.1, 2.0);
                    let fe = scale_point(dvec, w_e * (el - t_dc) / chord);
                    forces[u] = add_points(forces[u], fe);
                    forces[v] = add_points(forces[v], scale_point(fe, -1.0));
                    wsums[u] += w_e;
                    wsums[v] += w_e;
                }
                let mut iter_moves = 0usize;
                for &u in &active {
                    if wsums[u] <= 1.0e-12 {
                        continue;
                    }
                    let old_p = mesh.vertices()[u];
                    let raw = scale_point(forces[u], 1.0 / wsums[u]);
                    let step_v = add_points(raw, scale_point(old_p, -dot(raw, old_p)));
                    if !magnitude(step_v).is_finite() || magnitude(step_v) <= 1.0e-14 {
                        continue;
                    }
                    let max_disp = max_disp_factor * initial_scales[u];
                    let mut alpha = 0.6 * step_scale;
                    let mut accepted = false;
                    for _ in 0..5 {
                        if let Some(cand) =
                            normalized_point(add_points(old_p, scale_point(step_v, alpha)))
                        {
                            let disp = arc_length_unit_sphere(initial_positions[u], cand);
                            if disp.is_finite() && disp <= max_disp {
                                mesh.move_vertex(u, cand);
                                if angle_range(mesh, vertex_faces[u].iter().copied())
                                    .is_some_and(|(mn, mx)| mn >= lo_guard && mx <= hi_guard)
                                {
                                    accepted = true;
                                    iter_moves += 1;
                                    break;
                                }
                            }
                        }
                        alpha *= 0.5;
                    }
                    if !accepted {
                        mesh.move_vertex(u, old_p);
                    }
                }
                spring_moves += iter_moves;
                let need_cert = (iter + 1) % 10 == 0 || iter + 1 == spring_iters || iter_moves == 0;
                if need_cert {
                    if certify_or_damp_relaxation(
                        mesh,
                        &active,
                        &checkpoint,
                        &spring_aff_faces,
                        lo_guard,
                        hi_guard,
                        certify,
                    ) {
                        checkpoint.copy_from_slice(mesh.vertices());
                    } else {
                        break;
                    }
                }
                if iter_moves == 0 {
                    break;
                }
            }
        }

        // Sub-stage A2: Density-weighted hybrid HR95 + spherical CVT sweeps.
        if cvt_iters > 0 {
            let cvt_aff_faces = collect_changed_faces(&active, &vertex_faces);
            let interior_edges = build_interior_face_edges(mesh);
            for iter in 0..cvt_iters {
                let verts = mesh.vertices().to_vec();
                let face_cc: Vec<Option<CartesianPoint>> = cache
                    .triangles
                    .par_iter()
                    .map(|&tri| {
                        if tri[0] == 0 || tri[1] == 0 || tri[2] == 0 {
                            None
                        } else {
                            triangle_circumcenter(&verts, tri)
                        }
                    })
                    .collect();
                let hr_grad = earthmesh_mesh::compute_hr95_energy_and_gradients(
                    &verts,
                    &cache.triangles,
                    &interior_edges,
                    None,
                )
                .map(|(_, g)| g);
                let mut iter_moves = 0usize;
                for &u in &active {
                    let old_p = mesh.vertices()[u];
                    corners_buf.clear();
                    let mut ok = true;
                    for &f in &cache.cell_faces[u] {
                        match face_cc.get(f).copied().flatten() {
                            Some(cc) => corners_buf.push(cc),
                            None => {
                                ok = false;
                                break;
                            }
                        }
                    }
                    if !ok {
                        continue;
                    }
                    let Some(centroid) = spherical_voronoi_centroid(old_p, &corners_buf) else {
                        continue;
                    };
                    let max_disp = max_disp_factor * initial_scales[u];
                    let raw_cvt = add_points(centroid, scale_point(old_p, -1.0));
                    let v_cvt = add_points(raw_cvt, scale_point(old_p, -dot(raw_cvt, old_p)));
                    let cvt_mag = magnitude(v_cvt);
                    let hybrid_dir = hr_grad.as_ref().and_then(|g| {
                        let g_u = g[u];
                        let v_hr_raw = scale_point(g_u, -1.0);
                        let v_hr = add_points(v_hr_raw, scale_point(old_p, -dot(v_hr_raw, old_p)));
                        let hr_mag = magnitude(v_hr);
                        if !hr_mag.is_finite() || hr_mag <= 1.0e-14 {
                            return None;
                        }
                        let cap = (0.35 * cvt_mag).min(0.15 * initial_scales[u]);
                        let scaled_hr = if hr_mag > cap && cap > 0.0 {
                            scale_point(v_hr, cap / hr_mag)
                        } else {
                            v_hr
                        };
                        Some(add_points(v_cvt, scale_point(scaled_hr, 0.35)))
                    });
                    let mut accepted = false;
                    'dir_loop: for dir_opt in [hybrid_dir, Some(v_cvt)] {
                        let Some(step_dir) = dir_opt else {
                            continue;
                        };
                        let mut alpha = 0.7 * step_scale;
                        for _ in 0..5 {
                            if let Some(cand) =
                                normalized_point(add_points(old_p, scale_point(step_dir, alpha)))
                            {
                                let disp = arc_length_unit_sphere(initial_positions[u], cand);
                                if disp.is_finite() && disp <= max_disp {
                                    mesh.move_vertex(u, cand);
                                    if angle_range(mesh, vertex_faces[u].iter().copied())
                                        .is_some_and(|(mn, mx)| mn >= lo_guard && mx <= hi_guard)
                                    {
                                        accepted = true;
                                        iter_moves += 1;
                                        break 'dir_loop;
                                    }
                                }
                            }
                            alpha *= 0.5;
                        }
                    }
                    if !accepted {
                        mesh.move_vertex(u, old_p);
                    }
                }
                cvt_moves += iter_moves;
                let need_cert = (iter + 1) % 5 == 0 || iter + 1 == cvt_iters || iter_moves == 0;
                if need_cert {
                    if certify_or_damp_relaxation(
                        mesh,
                        &active,
                        &checkpoint,
                        &cvt_aff_faces,
                        lo_guard,
                        hi_guard,
                        certify,
                    ) {
                        checkpoint.copy_from_slice(mesh.vertices());
                    } else {
                        break;
                    }
                }
                if iter_moves == 0 {
                    break;
                }
            }
        }

        // Sub-stage A3: Certificate-guarded spherical Delaunay 5-7 edge flips.
        if allow_flips {
            let mut cycle_flips = 0usize;
            for _pass in 0..2 {
                let f = flip_transition_edges_in_band(
                    mesh,
                    &active_set,
                    edge_sites,
                    fixed_sites,
                    &vertex_neighbors,
                    site_delivered_level,
                    lo_guard,
                    hi_guard,
                    certify,
                );
                if f == 0 {
                    break;
                }
                cycle_flips += f;
                (site_seed, vertex_faces, vertex_neighbors) = build_site_topology(mesh);
                if let Some(new_cache) = DualMeshCache::build(mesh, &site_seed, edge_sites) {
                    cache = new_cache;
                } else {
                    break;
                }
            }
            if cycle_flips > 0 {
                flip_count += cycle_flips;
                checkpoint.copy_from_slice(mesh.vertices());
                // Refresh active band on updated topology while staying within budget.
                active = collect_transition_band_active_sites(
                    &cache,
                    edge_sites,
                    fixed_sites,
                    &vertex_faces,
                    &vertex_neighbors,
                    site_delivered_level,
                );
                active_set.fill(false);
                for &u in &active {
                    active_set[u] = true;
                }
            }
        }
    }

    // Final settling: 15 gentle unweighted hybrid HR95 + CVT sweeps.
    if macro_cycles > 0 && cvt_iters > 0 && !active.is_empty() {
        let cvt_aff_faces = collect_changed_faces(&active, &vertex_faces);
        let interior_edges = build_interior_face_edges(mesh);
        for iter in 0..15 {
            let verts = mesh.vertices().to_vec();
            let face_cc: Vec<Option<CartesianPoint>> = cache
                .triangles
                .par_iter()
                .map(|&tri| {
                    if tri[0] == 0 || tri[1] == 0 || tri[2] == 0 {
                        None
                    } else {
                        triangle_circumcenter(&verts, tri)
                    }
                })
                .collect();
            let hr_grad = earthmesh_mesh::compute_hr95_energy_and_gradients(
                &verts,
                &cache.triangles,
                &interior_edges,
                None,
            )
            .map(|(_, g)| g);
            let mut iter_moves = 0usize;
            for &u in &active {
                let old_p = mesh.vertices()[u];
                corners_buf.clear();
                let mut ok = true;
                for &f in &cache.cell_faces[u] {
                    match face_cc.get(f).copied().flatten() {
                        Some(cc) => corners_buf.push(cc),
                        None => {
                            ok = false;
                            break;
                        }
                    }
                }
                if !ok {
                    continue;
                }
                let Some(centroid) = spherical_voronoi_centroid(old_p, &corners_buf) else {
                    continue;
                };
                let raw_cvt = add_points(centroid, scale_point(old_p, -1.0));
                let v_cvt = add_points(raw_cvt, scale_point(old_p, -dot(raw_cvt, old_p)));
                let cvt_mag = magnitude(v_cvt);
                let hybrid_dir = hr_grad.as_ref().and_then(|g| {
                    let g_u = g[u];
                    let v_hr_raw = scale_point(g_u, -1.0);
                    let v_hr = add_points(v_hr_raw, scale_point(old_p, -dot(v_hr_raw, old_p)));
                    let hr_mag = magnitude(v_hr);
                    if !hr_mag.is_finite() || hr_mag <= 1.0e-14 {
                        return None;
                    }
                    let cap = (0.35 * cvt_mag).min(0.15 * initial_scales[u]);
                    let scaled_hr = if hr_mag > cap && cap > 0.0 {
                        scale_point(v_hr, cap / hr_mag)
                    } else {
                        v_hr
                    };
                    Some(add_points(v_cvt, scale_point(scaled_hr, 0.35)))
                });
                let mut accepted = false;
                'settle_dir: for dir_opt in [hybrid_dir, Some(v_cvt)] {
                    let Some(step_dir) = dir_opt else {
                        continue;
                    };
                    let mut alpha = 0.6 * step_scale;
                    for _ in 0..5 {
                        if let Some(cand) =
                            normalized_point(add_points(old_p, scale_point(step_dir, alpha)))
                        {
                            mesh.move_vertex(u, cand);
                            if angle_range(mesh, vertex_faces[u].iter().copied())
                                .is_some_and(|(mn, mx)| mn >= lo_guard && mx <= hi_guard)
                            {
                                accepted = true;
                                iter_moves += 1;
                                break 'settle_dir;
                            }
                        }
                        alpha *= 0.5;
                    }
                }
                if !accepted {
                    mesh.move_vertex(u, old_p);
                }
            }
            cvt_moves += iter_moves;
            if (iter + 1) % 5 == 0 || iter + 1 == 15 || iter_moves == 0 {
                if certify_or_damp_relaxation(
                    mesh,
                    &active,
                    &checkpoint,
                    &cvt_aff_faces,
                    lo_guard,
                    hi_guard,
                    certify,
                ) {
                    checkpoint.copy_from_slice(mesh.vertices());
                } else {
                    break;
                }
            }
            if iter_moves == 0 {
                break;
            }
        }
    }

    let total_moves = spring_moves + cvt_moves;
    if timing_enabled {
        eprintln!(
            "earthmesh_cli: cmrc_detail phase=relax_transition_zones active={} spring_moves={} cvt_moves={} flips={} elapsed_ms={}",
            active.len(),
            spring_moves,
            cvt_moves,
            flip_count,
            started.elapsed().as_millis()
        );
    }
    (total_moves, flip_count)
}

fn build_interior_face_edges(mesh: &MeshState) -> Vec<(usize, usize, usize, usize)> {
    let mut by_edge: BTreeMap<(usize, usize), [Option<usize>; 2]> = BTreeMap::new();
    for face in mesh.active_triangle_slots() {
        let tri = mesh.triangles()[face];
        for corner in 0..3 {
            let a = tri[(corner + 1) % 3];
            let b = tri[(corner + 2) % 3];
            let key = if a < b { (a, b) } else { (b, a) };
            let entry = by_edge.entry(key).or_insert([None, None]);
            if entry[0].is_none() {
                entry[0] = Some(face);
            } else if entry[1].is_none() {
                entry[1] = Some(face);
            }
        }
    }
    by_edge
        .into_iter()
        .filter_map(|((c0, c1), faces)| Some((c0, c1, faces[0]?, faces[1]?)))
        .collect()
}

fn local_hr_rms(
    verts: &[CartesianPoint],
    edges: &[(usize, usize, usize, usize)],
    get_cc: impl Fn(usize) -> Option<CartesianPoint>,
) -> Option<f64> {
    if edges.is_empty() {
        return Some(0.0);
    }
    let mut sum_sq = 0.0_f64;
    for &(c0, c1, f0, f1) in edges {
        let e_mid = normalized_point(add_points(verts[c0], verts[c1]))?;
        let cc0 = get_cc(f0)?;
        let cc1 = get_cc(f1)?;
        let v_mid = normalized_point(add_points(cc0, cc1))?;
        let dv = arc_length_unit_sphere(cc0, cc1);
        if !dv.is_finite() || dv <= 1.0e-15 {
            return None;
        }
        let s = arc_length_unit_sphere(e_mid, v_mid) / dv;
        sum_sq += s * s;
    }
    let rms = (sum_sq / edges.len() as f64).sqrt();
    rms.is_finite().then_some(rms)
}

fn eval_cell_ratio_cv_area_cvt(
    site_pt: CartesianPoint,
    faces: &[usize],
    get_cc: impl Fn(usize) -> Option<CartesianPoint>,
) -> Option<(f64, f64, f64, f64)> {
    let p0 = normalized_point(site_pt)?;
    let n = faces.len();
    if n < 3 {
        return None;
    }
    let mut stack = [CartesianPoint::new(0.0, 0.0, 0.0); 16];
    let mut heap = Vec::new();
    let corners: &[CartesianPoint] = if n <= 16 {
        for (dst, &f) in stack[..n].iter_mut().zip(faces) {
            *dst = get_cc(f)?;
        }
        &stack[..n]
    } else {
        heap.reserve(n);
        for &f in faces {
            heap.push(get_cc(f)?);
        }
        &heap
    };
    let (ratio, cv, area, _) = voronoi_metrics_and_area_from_corners(p0, corners, None)?;
    let centroid = spherical_voronoi_centroid(p0, corners)?;
    let cvt_off = arc_length_unit_sphere(p0, centroid) / area.sqrt();
    Some((ratio, cv, area, cvt_off))
}

/// Stage C: Strictly-guarded Gauss-Seidel spherical CVT polish.
/// Accepts a single-vertex move only if angles, aspect ratio, edge CV, and
/// adjacent resolution ratio stay strictly within safe bounds and non-worsening,
/// and centroid offset of the moved site strictly decreases.
#[allow(clippy::too_many_arguments)]
pub(super) fn polish_cvt_strict_whole_mesh(
    mesh: &mut MeshState,
    edge_sites: &BTreeSet<usize>,
    fixed_sites: &BTreeSet<usize>,
    site_delivered_level: &[Option<usize>],
    contract: AngleContractId,
    thresholds: &QualityThresholds,
    adj_cap: f64,
    timing_enabled: bool,
    certify: &mut DualCertifyFn<'_>,
) -> usize {
    let started = Instant::now();
    let n_verts = mesh.vertices().len();
    let (site_seed, vertex_faces, vertex_neighbors) = build_site_topology(mesh);
    let Some(cache) = DualMeshCache::build(mesh, &site_seed, edge_sites) else {
        return 0;
    };
    let cvt_active = collect_transition_band_active_sites(
        &cache,
        edge_sites,
        fixed_sites,
        &vertex_faces,
        &vertex_neighbors,
        site_delivered_level,
    );
    if cvt_active.is_empty() {
        return 0;
    }

    let window = AngleContract::for_id(contract).internal;
    let lo_ang = window.minimum_degrees + 0.005;
    let hi_ang = window.maximum_degrees - 0.005;
    let ratio_soft = thresholds.aspect_ratio_warn * 0.985;
    let cv_soft = thresholds.cell_edge_cv_warn * 0.985;
    let sweep_faces = collect_changed_faces(&cvt_active, &vertex_faces);
    let mut total_moves = 0usize;

    // Precompute incident cells, adjacent neighbor cells, and incident interior edges per site.
    let all_face_edges = build_interior_face_edges(mesh);
    let mut vert_inc_edges: Vec<Vec<(usize, usize, usize, usize)>> = vec![Vec::new(); n_verts];
    for &(c0, c1, f0, f1) in &all_face_edges {
        vert_inc_edges[c0].push((c0, c1, f0, f1));
        vert_inc_edges[c1].push((c0, c1, f0, f1));
    }
    let mut site_aff_cells: Vec<Vec<usize>> = Vec::with_capacity(cvt_active.len());
    let mut site_adj_pairs: Vec<Vec<(usize, usize)>> = Vec::with_capacity(cvt_active.len());
    for &u in &cvt_active {
        let mut cells_set = BTreeSet::new();
        for &f in &vertex_faces[u] {
            for s in cache.triangles[f] {
                if !cache.cell_faces[s].is_empty() {
                    cells_set.insert(s);
                }
            }
        }
        let cells: Vec<usize> = cells_set.iter().copied().collect();
        let mut seen = BTreeSet::new();
        let mut pairs = Vec::new();
        for &s in &cells {
            for &nb in &vertex_neighbors[s] {
                if cache.cell_faces[nb].is_empty() || !seen.insert((s.min(nb), s.max(nb))) {
                    continue;
                }
                pairs.push((s, nb));
            }
        }
        site_aff_cells.push(cells);
        site_adj_pairs.push(pairs);
    }

    let mut face_cc_buf: Vec<(usize, CartesianPoint)> = Vec::with_capacity(16);
    let mut cur_area_map: BTreeMap<usize, f64> = BTreeMap::new();
    let mut new_area_map: BTreeMap<usize, f64> = BTreeMap::new();

    for _sweep in 0..30 {
        let sweep_orig: Vec<CartesianPoint> =
            cvt_active.iter().map(|&u| mesh.vertices()[u]).collect();
        let verts_snapshot = mesh.vertices().to_vec();
        let mut face_cc: Vec<Option<CartesianPoint>> = cache
            .triangles
            .par_iter()
            .map(|&tri| {
                if tri[0] == 0 || tri[1] == 0 || tri[2] == 0 {
                    None
                } else {
                    triangle_circumcenter(&verts_snapshot, tri)
                }
            })
            .collect();
        let mut cell_areas: Vec<Option<f64>> = (0..n_verts)
            .into_par_iter()
            .map(|s| {
                if cache.cell_faces[s].is_empty() {
                    return None;
                }
                let (_, _, area, _) =
                    eval_cell_from_faces(verts_snapshot[s], &cache.cell_faces[s], None, |f| {
                        face_cc.get(f).copied().flatten()
                    })?;
                Some(area)
            })
            .collect();
        let sweep_hr_grad = earthmesh_mesh::compute_hr95_energy_and_gradients(
            &verts_snapshot,
            &cache.triangles,
            &all_face_edges,
            None,
        )
        .map(|(_, g)| g);

        let mut sweep_moves = 0usize;
        let mut run_one = |mesh: &mut MeshState,
                           face_cc: &mut [Option<CartesianPoint>],
                           cell_areas: &mut [Option<f64>],
                           idx: usize,
                           require_local_cert: bool,
                           certify: &mut DualCertifyFn<'_>|
         -> bool {
            let u = cvt_active[idx];
            let old_p = mesh.vertices()[u];
            let aff_cells = &site_aff_cells[idx];
            let adj_pairs = &site_adj_pairs[idx];

            let Some((old_ratio_u, old_cv_u, _, old_cvt_u)) =
                eval_cell_ratio_cv_area_cvt(old_p, &cache.cell_faces[u], |f| {
                    face_cc.get(f).copied().flatten()
                })
            else {
                return false;
            };
            let _ = (old_ratio_u, old_cv_u);
            let inc_edges_u = &vert_inc_edges[u];
            let Some(old_hr_u) = local_hr_rms(mesh.vertices(), inc_edges_u, |f| {
                face_cc.get(f).copied().flatten()
            }) else {
                return false;
            };
            let old_obj_u = old_cvt_u * old_cvt_u + 0.25 * old_hr_u * old_hr_u;

            // Compute current centroid and local HR95 tangent direction for u.
            let mut corners_u = Vec::with_capacity(cache.cell_faces[u].len());
            for &f in &cache.cell_faces[u] {
                let Some(cc) = face_cc.get(f).copied().flatten() else {
                    return false;
                };
                corners_u.push(cc);
            }
            let Some(centroid) = spherical_voronoi_centroid(old_p, &corners_u) else {
                return false;
            };
            let raw_cvt = add_points(centroid, scale_point(old_p, -1.0));
            let v_cvt = add_points(raw_cvt, scale_point(old_p, -dot(raw_cvt, old_p)));
            let cvt_mag = magnitude(v_cvt);
            let hybrid_dir = sweep_hr_grad.as_ref().and_then(|g| {
                let g_u = g[u];
                let v_hr_raw = scale_point(g_u, -1.0);
                let v_hr = add_points(v_hr_raw, scale_point(old_p, -dot(v_hr_raw, old_p)));
                let hr_mag = magnitude(v_hr);
                if !hr_mag.is_finite() || hr_mag <= 1.0e-14 {
                    return None;
                }
                let cap = 0.5 * cvt_mag.max(1.0e-6);
                let scaled_hr = if hr_mag > cap {
                    scale_point(v_hr, cap / hr_mag)
                } else {
                    v_hr
                };
                Some(add_points(v_cvt, scale_point(scaled_hr, 0.35)))
            });

            cur_area_map.clear();
            let mut cur_caps: Vec<(usize, f64, f64)> = Vec::with_capacity(aff_cells.len());
            for &s in aff_cells {
                let Some((r, cv, area, _)) =
                    eval_cell_from_faces(mesh.vertices()[s], &cache.cell_faces[s], None, |f| {
                        face_cc.get(f).copied().flatten()
                    })
                else {
                    return false;
                };
                cur_area_map.insert(s, area);
                cur_caps.push((s, r.max(ratio_soft), cv.max(cv_soft)));
            }
            let mut cur_max_adj = 1.0_f64;
            for &(a, b) in adj_pairs {
                let aa = cur_area_map.get(&a).copied().or_else(|| cell_areas[a]);
                let ab = cur_area_map.get(&b).copied().or_else(|| cell_areas[b]);
                if let (Some(aa), Some(ab)) = (aa, ab) {
                    cur_max_adj = cur_max_adj.max((aa.max(ab) / aa.min(ab)).sqrt());
                } else {
                    return false;
                }
            }
            let local_adj_limit = cur_max_adj.max(1.40).min(adj_cap);

            for dir_opt in [hybrid_dir, Some(v_cvt)] {
                let Some(step_dir) = dir_opt else {
                    continue;
                };
                for &alpha in &[0.6_f64, 0.3, 0.15, 0.075, 0.035] {
                    let Some(cand) =
                        normalized_point(add_points(old_p, scale_point(step_dir, alpha)))
                    else {
                        continue;
                    };
                    mesh.move_vertex(u, cand);
                    if !angle_range(mesh, vertex_faces[u].iter().copied())
                        .is_some_and(|(mn, mx)| mn >= lo_ang && mx <= hi_ang)
                    {
                        continue;
                    }
                    let verts = mesh.vertices();
                    face_cc_buf.clear();
                    let mut cc_ok = true;
                    for &f in &vertex_faces[u] {
                        match triangle_circumcenter(verts, cache.triangles[f]) {
                            Some(cc) => face_cc_buf.push((f, cc)),
                            None => {
                                cc_ok = false;
                                break;
                            }
                        }
                    }
                    if !cc_ok {
                        continue;
                    }
                    let get_cc = |f: usize| -> Option<CartesianPoint> {
                        if let Some(&(_, cc)) = face_cc_buf.iter().find(|&&(lf, _)| lf == f) {
                            Some(cc)
                        } else {
                            face_cc.get(f).copied().flatten()
                        }
                    };

                    let Some((_, _, _, new_cvt_u)) =
                        eval_cell_ratio_cv_area_cvt(cand, &cache.cell_faces[u], get_cc)
                    else {
                        continue;
                    };
                    if new_cvt_u > old_cvt_u + 1.0e-3 {
                        continue;
                    }
                    let Some(new_hr_u) = local_hr_rms(verts, inc_edges_u, get_cc) else {
                        continue;
                    };
                    let new_obj_u = new_cvt_u * new_cvt_u + 0.25 * new_hr_u * new_hr_u;
                    if new_obj_u >= old_obj_u - 1.0e-5 {
                        continue;
                    }

                    new_area_map.clear();
                    let mut cells_ok = true;
                    for &(s, r_cap, cv_cap) in &cur_caps {
                        let Some((nr, ncv, narea, _)) =
                            eval_cell_from_faces(verts[s], &cache.cell_faces[s], None, get_cc)
                        else {
                            cells_ok = false;
                            break;
                        };
                        if nr > r_cap || ncv > cv_cap {
                            cells_ok = false;
                            break;
                        }
                        new_area_map.insert(s, narea);
                    }
                    if !cells_ok {
                        continue;
                    }
                    let mut adj_ok = true;
                    for &(a, b) in adj_pairs {
                        let aa = new_area_map.get(&a).copied().or_else(|| cell_areas[a]);
                        let ab = new_area_map.get(&b).copied().or_else(|| cell_areas[b]);
                        let (Some(aa), Some(ab)) = (aa, ab) else {
                            adj_ok = false;
                            break;
                        };
                        let r = (aa.max(ab) / aa.min(ab)).sqrt();
                        if r > local_adj_limit {
                            adj_ok = false;
                            break;
                        }
                    }
                    if !adj_ok {
                        continue;
                    }
                    if require_local_cert && certify(mesh, &vertex_faces[u]).is_err() {
                        continue;
                    }
                    for &(f, cc) in &face_cc_buf {
                        face_cc[f] = Some(cc);
                    }
                    for (&s, &a) in &new_area_map {
                        cell_areas[s] = Some(a);
                    }
                    return true;
                }
            }
            mesh.move_vertex(u, old_p);
            false
        };

        for idx in 0..cvt_active.len() {
            if run_one(mesh, &mut face_cc, &mut cell_areas, idx, false, certify) {
                sweep_moves += 1;
            }
        }
        if sweep_moves == 0 {
            break;
        }
        if certify(mesh, &sweep_faces).is_ok() {
            total_moves += sweep_moves;
        } else {
            let sweep_final: Vec<CartesianPoint> =
                cvt_active.iter().map(|&u| mesh.vertices()[u]).collect();
            let mut damped_ok = false;
            for &t in &[0.5_f64, 0.25, 0.125] {
                for ((&u, &op), &fp) in cvt_active.iter().zip(&sweep_orig).zip(&sweep_final) {
                    if let Some(interp) =
                        normalized_point(add_points(scale_point(op, 1.0 - t), scale_point(fp, t)))
                    {
                        mesh.move_vertex(u, interp);
                    }
                }
                let angles_ok = angle_range(mesh, sweep_faces.iter().copied())
                    .is_some_and(|(mn, mx)| mn >= lo_ang && mx <= hi_ang);
                let quality_ok = angles_ok
                    && dual_quality_summary(mesh, edge_sites, thresholds).is_some_and(|sum| {
                        sum.ratio_warnings == 0 && sum.cv_warnings == 0 && sum.max_adj <= adj_cap
                    });
                if quality_ok && certify(mesh, &sweep_faces).is_ok() {
                    total_moves += sweep_moves;
                    damped_ok = true;
                    break;
                }
            }
            if !damped_ok {
                for (&u, &p) in cvt_active.iter().zip(&sweep_orig) {
                    mesh.move_vertex(u, p);
                }
                break;
            }
        }
    }

    if timing_enabled {
        eprintln!(
            "earthmesh_cli: cmrc_detail phase=polish_cvt_strict active={} accepted={} elapsed_ms={}",
            cvt_active.len(),
            total_moves,
            started.elapsed().as_millis()
        );
    }
    total_moves
}

#[cfg(test)]
#[allow(clippy::too_many_arguments)]
pub(super) fn repair_dual_edges_whole_mesh(
    mesh: &mut MeshState,
    edge_sites: &BTreeSet<usize>,
    fixed_sites: &BTreeSet<usize>,
    contract: AngleContractId,
    thresholds: &QualityThresholds,
    timing_enabled: bool,
    certify: &mut DualCertifyFn<'_>,
) -> usize {
    repair_dual_edges_whole_mesh_inner(
        mesh,
        edge_sites,
        fixed_sites,
        edge_sites,
        contract,
        thresholds,
        timing_enabled,
        true,
        certify,
    )
}

#[allow(clippy::too_many_arguments)]
pub(super) fn repair_dual_edges_whole_mesh_with_hard_fixed(
    mesh: &mut MeshState,
    edge_sites: &BTreeSet<usize>,
    fixed_sites: &BTreeSet<usize>,
    hard_fixed_sites: &BTreeSet<usize>,
    contract: AngleContractId,
    thresholds: &QualityThresholds,
    timing_enabled: bool,
    certify: &mut DualCertifyFn<'_>,
) -> usize {
    repair_dual_edges_whole_mesh_inner(
        mesh,
        edge_sites,
        fixed_sites,
        hard_fixed_sites,
        contract,
        thresholds,
        timing_enabled,
        true,
        certify,
    )
}

#[allow(clippy::too_many_arguments)]
pub(super) fn repair_dual_edges_post_relaxation_with_hard_fixed(
    mesh: &mut MeshState,
    edge_sites: &BTreeSet<usize>,
    fixed_sites: &BTreeSet<usize>,
    hard_fixed_sites: &BTreeSet<usize>,
    contract: AngleContractId,
    thresholds: &QualityThresholds,
    timing_enabled: bool,
    certify: &mut DualCertifyFn<'_>,
) -> usize {
    repair_dual_edges_whole_mesh_inner(
        mesh,
        edge_sites,
        fixed_sites,
        hard_fixed_sites,
        contract,
        thresholds,
        timing_enabled,
        false,
        certify,
    )
}

#[allow(clippy::too_many_arguments)]
fn repair_dual_edges_whole_mesh_inner(
    mesh: &mut MeshState,
    edge_sites: &BTreeSet<usize>,
    fixed_sites: &BTreeSet<usize>,
    hard_fixed_sites: &BTreeSet<usize>,
    contract: AngleContractId,
    thresholds: &QualityThresholds,
    timing_enabled: bool,
    run_minimax_phase3: bool,
    certify: &mut DualCertifyFn<'_>,
) -> usize {
    let started = Instant::now();
    let ratio_limit = thresholds.aspect_ratio_warn;
    let cv_limit = thresholds.cell_edge_cv_warn;
    let adj_warn_limit = thresholds.max_adjacent_resolution_ratio_warn;
    let adj_target = adj_ratio_target(thresholds);
    let n_verts = mesh.vertices().len();
    let mut site_seed: Vec<Option<usize>> = vec![None; n_verts];
    let mut vertex_faces: Vec<Vec<usize>> = vec![Vec::new(); n_verts];
    let mut vertex_neighbors: Vec<Vec<usize>> = vec![Vec::new(); n_verts];

    for face in mesh.active_triangle_slots() {
        let tri = mesh.triangles()[face];
        for site in tri {
            site_seed[site].get_or_insert(face);
            vertex_faces[site].push(face);
            for other in tri {
                if other != site {
                    vertex_neighbors[site].push(other);
                }
            }
        }
    }
    vertex_neighbors.par_iter_mut().for_each(|nbrs| {
        nbrs.sort_unstable();
        nbrs.dedup();
    });
    let mut is_edge = vec![false; n_verts];
    for &site in edge_sites {
        if site < n_verts {
            is_edge[site] = true;
        }
    }
    let mut all_interior_seeds: Vec<(usize, usize)> = Vec::new();
    for (site, seed_opt) in site_seed.iter().enumerate() {
        if let Some(seed) = *seed_opt {
            if !is_edge[site] {
                all_interior_seeds.push((site, seed));
            }
        }
    }

    struct DualShapeSample {
        site: usize,
        area: Option<f64>,
        metrics: Option<(f64, f64)>,
    }
    struct DualEdgeChunk {
        max_adj: f64,
        adj_warnings: usize,
        warn_pairs: Vec<(usize, usize)>,
    }
    type DualSummaryTuple = (f64, usize, f64, usize, f64, usize);
    let summarize_parallel = |mesh: &MeshState,
                              collect_near_warn: bool|
     -> (DualSummaryTuple, BTreeSet<usize>) {
        let mut interior_areas: Vec<Option<f64>> = vec![None; n_verts];
        let shape_results: Vec<DualShapeSample> = all_interior_seeds
            .par_iter()
            .map(|&(site, seed)| {
                let Ok(cell) = mesh.voronoi_cell_from(site, seed) else {
                    return DualShapeSample {
                        site,
                        area: None,
                        metrics: None,
                    };
                };
                let metrics = dual_edge_metrics(&cell);
                let area = if !collect_near_warn || metrics.is_some() {
                    normalized_point(mesh.vertices()[site])
                        .and_then(|p0| voronoi_cell_area(p0, &cell))
                } else {
                    None
                };
                DualShapeSample {
                    site,
                    area,
                    metrics,
                }
            })
            .collect();
        let mut max_r = 0.0_f64;
        let mut rw = 0usize;
        let mut max_cv = 0.0_f64;
        let mut cvw = 0usize;
        let mut near_warn = BTreeSet::new();
        for sample in shape_results {
            interior_areas[sample.site] = sample.area;
            if let Some((ratio, cv)) = sample.metrics {
                max_r = max_r.max(ratio);
                max_cv = max_cv.max(cv);
                rw += usize::from(ratio > ratio_limit);
                cvw += usize::from(cv > cv_limit);
                if collect_near_warn && (ratio > ratio_limit * 0.80 || cv > cv_limit * 0.80) {
                    near_warn.insert(sample.site);
                }
            }
        }
        let edge_chunks: Vec<DualEdgeChunk> = mesh
            .triangles()
            .par_chunks(4096)
            .enumerate()
            .map(|(chunk, triangles)| {
                let start = chunk * 4096;
                let mut local_max_adj = 1.0_f64;
                let mut local_adjw = 0usize;
                let mut warn_pairs = Vec::new();
                for (offset, &tri) in triangles.iter().enumerate() {
                    let face = start + offset;
                    if !mesh.is_triangle_live(face) {
                        continue;
                    }
                    let nbrs = mesh.neighbours()[face];
                    for (corner, &other) in nbrs.iter().enumerate() {
                        if other == 0 || !mesh.is_triangle_live(other) || face < other {
                            let u = tri[(corner + 1) % 3];
                            let v = tri[(corner + 2) % 3];
                            if let (Some(au), Some(av)) = (interior_areas[u], interior_areas[v]) {
                                let adj = (au.max(av) / au.min(av)).sqrt();
                                local_max_adj = local_max_adj.max(adj);
                                if adj > adj_warn_limit {
                                    local_adjw += 1;
                                    if collect_near_warn {
                                        warn_pairs.push((u, v));
                                    }
                                }
                            }
                        }
                    }
                }
                DualEdgeChunk {
                    max_adj: local_max_adj,
                    adj_warnings: local_adjw,
                    warn_pairs,
                }
            })
            .collect();
        let mut max_adj = 1.0_f64;
        let mut adjw = 0usize;
        for chunk in edge_chunks {
            max_adj = max_adj.max(chunk.max_adj);
            adjw += chunk.adj_warnings;
            for (u, v) in chunk.warn_pairs {
                near_warn.insert(u);
                near_warn.insert(v);
            }
        }
        ((max_r, rw, max_cv, cvw, max_adj, adjw), near_warn)
    };

    let (before_stats, near_warning) = summarize_parallel(mesh, true);
    if near_warning.is_empty() {
        return 0;
    }

    let mut active_set = near_warning.clone();
    for _ in 0..4 {
        let mut next = active_set.clone();
        for &u in &active_set {
            for &nb in &vertex_neighbors[u] {
                if !vertex_faces[nb].is_empty() {
                    next.insert(nb);
                }
            }
        }
        active_set = next;
    }
    active_set.retain(|u| !fixed_sites.contains(u) && !vertex_faces[*u].is_empty());
    let movable: Vec<usize> = active_set.iter().copied().collect();
    let vertex_seeds: Vec<Vec<(usize, usize)>> = movable
        .par_iter()
        .map(|&site| {
            let mut cell_sites = BTreeSet::new();
            for &face in &vertex_faces[site] {
                for other in mesh.triangles()[face] {
                    if !is_edge[other] {
                        cell_sites.insert(other);
                    }
                }
            }
            cell_sites
                .into_iter()
                .filter_map(|other| site_seed[other].map(|seed| (other, seed)))
                .collect()
        })
        .collect();

    let mut scan_sites = near_warning;
    for &u in &movable {
        extend_scan_sites_from_faces(mesh, &vertex_faces[u], edge_sites, &mut scan_sites);
    }

    let initial_positions = mesh.vertices().to_vec();
    let initial_scales: Vec<f64> = (0..n_verts)
        .into_par_iter()
        .map(|u| local_vertex_edge_scale(mesh, u, &vertex_faces[u]).unwrap_or(0.0))
        .collect();

    let Some(cache) = DualMeshCache::build(mesh, &site_seed, edge_sites) else {
        return 0;
    };
    let max_disp_frac = 0.45_f64;
    let mut total_accepted = 0usize;
    let setup_ms = started.elapsed().as_millis();

    let gs_started = Instant::now();
    if !movable.is_empty() {
        let mut gs_state = GsDualState::build(
            mesh.vertices(),
            &cache,
            &movable,
            &vertex_faces,
            &vertex_seeds,
            &vertex_neighbors,
            &site_seed,
            &is_edge,
        );
        let sweep_faces = collect_changed_faces(&movable, &vertex_faces);
        for _sweep in 0..30 {
            let sweep_orig: Vec<CartesianPoint> =
                movable.iter().map(|&u| mesh.vertices()[u]).collect();
            let moves = run_dual_gs_sweep_cached(
                mesh,
                &cache,
                &mut gs_state,
                &movable,
                &vertex_faces,
                &initial_positions,
                &initial_scales,
                max_disp_frac,
                contract,
                thresholds,
                None,
            );
            if moves == 0 {
                break;
            }
            if certify(mesh, &sweep_faces).is_ok() {
                total_accepted += moves;
            } else {
                for (&u, &p) in movable.iter().zip(&sweep_orig) {
                    mesh.move_vertex(u, p);
                }
                gs_state.refresh_all(mesh.vertices(), &cache.triangles);
                let fallback_moves = run_dual_gs_sweep_cached(
                    mesh,
                    &cache,
                    &mut gs_state,
                    &movable,
                    &vertex_faces,
                    &initial_positions,
                    &initial_scales,
                    max_disp_frac,
                    contract,
                    thresholds,
                    Some(&mut |cand: &MeshState, faces: &[usize]| certify(cand, faces).is_ok()),
                );
                total_accepted += fallback_moves;
                if fallback_moves == 0 {
                    break;
                }
            }
        }
    }
    let gs_ms = gs_started.elapsed().as_millis();

    let mut phase2_ms = 0u128;
    let mut phase3_ms = 0u128;
    let mut scratch = DualPatchScratch::default();
    let round_ctx = DualRoundMesh {
        cache: &cache,
        vertex_faces: &vertex_faces,
        vertex_neighbors: &vertex_neighbors,
        site_seed: &site_seed,
        edge_sites,
        initial_positions: &initial_positions,
        initial_scales: &initial_scales,
        contract,
        thresholds,
        timing_enabled,
    };

    if !movable.is_empty() {
        let phase2_started = Instant::now();
        for &(rings, polish, patch_disp_frac) in &[
            (1usize, false, 0.45_f64),
            (2, false, 0.45),
            (2, false, 0.45),
            (2, true, 0.55),
            (3, true, 0.55),
            (3, true, 0.55),
            (3, true, 0.55),
        ] {
            let warnings = collect_warnings_with_adj(
                mesh.vertices(),
                &cache,
                &scan_sites,
                &vertex_neighbors,
                edge_sites,
                ratio_limit,
                cv_limit,
                adj_warn_limit,
            );
            if warnings.is_empty() {
                break;
            }
            let (max_iter, mode) = if polish {
                (100, DualLossMode::Polish)
            } else {
                (50, DualLossMode::Normal)
            };
            let mut round_state = DualRoundState {
                scratch: &mut scratch,
                scan_sites: None,
            };
            total_accepted += run_dual_lbfgs_round(
                mesh,
                &round_ctx,
                &mut round_state,
                &warnings,
                &active_set,
                (
                    rings,
                    patch_disp_frac,
                    max_iter,
                    mode,
                    "post_epoch_patch_rejected",
                ),
                certify,
            );
        }

        phase2_ms = phase2_started.elapsed().as_millis();

        // Phase 3: Partition movable transition vertices into 3-hop-decoupled connected
        // components and run minimax L-BFGS to compress tail extremes without cross-region coupling.
        if run_minimax_phase3 {
            let phase3_started = Instant::now();
            let phase3_components = partition_movable_components(&movable, &vertex_neighbors, 3);
            if phase3_components.len() <= 1 {
                let all_aff_faces = collect_changed_faces(&movable, &vertex_faces);
                let all_aff_seeds =
                    collect_changed_seeds(mesh, &all_aff_faces, &site_seed, edge_sites);
                let before_adj = local_adj_stats_cached(
                    mesh.vertices(),
                    &cache,
                    &all_aff_seeds,
                    &vertex_neighbors,
                    &site_seed,
                    edge_sites,
                    adj_warn_limit,
                )
                .unwrap_or((1.0, 0));
                let comp_adj_limit = before_adj.0.max(adj_target);
                if let Some(phase3_before) = score_dual_cells_cached(
                    mesh.vertices(),
                    &cache,
                    &all_aff_seeds,
                    thresholds,
                    true,
                    DualLossMode::Minimax,
                ) {
                    let phase3_orig: Vec<CartesianPoint> =
                        movable.iter().map(|&u| mesh.vertices()[u]).collect();
                    if run_dual_lbfgs_patch(
                        mesh,
                        &cache,
                        &mut scratch,
                        &movable,
                        &all_aff_faces,
                        &all_aff_seeds,
                        &vertex_faces,
                        &vertex_neighbors,
                        comp_adj_limit,
                        &initial_positions,
                        &initial_scales,
                        0.65,
                        contract,
                        thresholds,
                        160,
                        DualLossMode::Minimax,
                    ) {
                        match certify(mesh, &all_aff_faces) {
                            Ok(()) => {
                                total_accepted += 1;
                            }
                            Err(reason) => {
                                if timing_enabled {
                                    eprintln!(
                                    "earthmesh_cli: cmrc_detail phase=post_epoch_phase3_rejected reason={reason}"
                                );
                                }
                                let phase3_final: Vec<CartesianPoint> =
                                    movable.iter().map(|&u| mesh.vertices()[u]).collect();
                                let window = AngleContract::for_id(contract).internal;
                                let mut damped_ok = false;
                                for &t in &[0.5_f64, 0.25, 0.125] {
                                    for ((&u, &orig_p), &final_p) in
                                        movable.iter().zip(&phase3_orig).zip(&phase3_final)
                                    {
                                        if let Some(interp) = normalized_point(add_points(
                                            scale_point(orig_p, 1.0 - t),
                                            scale_point(final_p, t),
                                        )) {
                                            mesh.move_vertex(u, interp);
                                        }
                                    }
                                    let after_adj = local_adj_stats_cached(
                                        mesh.vertices(),
                                        &cache,
                                        &all_aff_seeds,
                                        &vertex_neighbors,
                                        &site_seed,
                                        edge_sites,
                                        adj_warn_limit,
                                    );
                                    let after_score = score_dual_cells_cached(
                                        mesh.vertices(),
                                        &cache,
                                        &all_aff_seeds,
                                        thresholds,
                                        true,
                                        DualLossMode::Minimax,
                                    );
                                    let improved = matches!(
                                        (after_adj, after_score),
                                        (Some((adj_a, adj_wa)), Some(after))
                                            if adj_a <= comp_adj_limit
                                                && adj_wa <= before_adj.1
                                                && ((adj_wa < before_adj.1
                                                    || (before_adj.1 > 0
                                                        && adj_a < before_adj.0 - 1.0e-4))
                                                    && after.ratio_warnings
                                                        <= phase3_before.ratio_warnings
                                                    && after.cv_warnings <= phase3_before.cv_warnings
                                                    && after.peak <= phase3_before.peak.max(ratio_limit)
                                                    && after.max_cv <= phase3_before.max_cv.max(cv_limit)
                                                    || after.improves(
                                                        &phase3_before,
                                                        true,
                                                        ratio_limit,
                                                        cv_limit,
                                                    ))
                                    );
                                    if angles_strictly_inside(
                                        mesh,
                                        &all_aff_faces,
                                        window.minimum_degrees,
                                        window.maximum_degrees,
                                    ) && improved
                                        && certify(mesh, &all_aff_faces).is_ok()
                                    {
                                        total_accepted += 1;
                                        damped_ok = true;
                                        break;
                                    }
                                }
                                if !damped_ok {
                                    for (&u, &p) in movable.iter().zip(&phase3_orig) {
                                        mesh.move_vertex(u, p);
                                    }
                                }
                            }
                        }
                    }
                }
            } else {
                let comp_faces: Vec<Vec<usize>> = phase3_components
                    .iter()
                    .map(|comp| collect_changed_faces(comp, &vertex_faces))
                    .collect();
                let comp_seeds: Vec<Vec<(usize, usize)>> = comp_faces
                    .iter()
                    .map(|faces| collect_changed_seeds(mesh, faces, &site_seed, edge_sites))
                    .collect();
                let comp_before: Vec<Option<DualRepairScore>> = comp_seeds
                    .iter()
                    .map(|seeds| {
                        score_dual_cells_cached(
                            mesh.vertices(),
                            &cache,
                            seeds,
                            thresholds,
                            true,
                            DualLossMode::Minimax,
                        )
                    })
                    .collect();
                let comp_before_adj: Vec<(f64, usize)> = comp_seeds
                    .iter()
                    .map(|seeds| {
                        local_adj_stats_cached(
                            mesh.vertices(),
                            &cache,
                            seeds,
                            &vertex_neighbors,
                            &site_seed,
                            edge_sites,
                            adj_warn_limit,
                        )
                        .unwrap_or((1.0, 0))
                    })
                    .collect();
                let solved: Vec<Option<Vec<CartesianPoint>>> = (0..phase3_components.len())
                    .into_par_iter()
                    .map_init(DualPatchScratch::default, |comp_scratch, ci| {
                        comp_before[ci]?;
                        solve_dual_lbfgs_patch(
                            mesh,
                            &cache,
                            comp_scratch,
                            &phase3_components[ci],
                            &comp_faces[ci],
                            &comp_seeds[ci],
                            &vertex_faces,
                            &vertex_neighbors,
                            comp_before_adj[ci].0.max(adj_target),
                            &initial_positions,
                            &initial_scales,
                            0.65,
                            contract,
                            thresholds,
                            160,
                            DualLossMode::Minimax,
                        )
                    })
                    .collect();
                let proposed: Vec<usize> = solved
                    .iter()
                    .enumerate()
                    .filter_map(|(ci, pos)| pos.as_ref().map(|_| ci))
                    .collect();
                let mut phase3_accepted = 0usize;
                if !proposed.is_empty() {
                    let orig_by_comp: Vec<Vec<CartesianPoint>> = proposed
                        .iter()
                        .map(|&ci| {
                            phase3_components[ci]
                                .iter()
                                .map(|&u| mesh.vertices()[u])
                                .collect()
                        })
                        .collect();
                    let mut batch_faces = BTreeSet::new();
                    for &ci in &proposed {
                        let new_pos = solved[ci].as_ref().expect("checked proposed");
                        for (&u, &p) in phase3_components[ci].iter().zip(new_pos) {
                            mesh.move_vertex(u, p);
                        }
                        batch_faces.extend(comp_faces[ci].iter().copied());
                    }
                    let batch_faces_vec: Vec<usize> = batch_faces.into_iter().collect();
                    match certify(mesh, &batch_faces_vec) {
                        Ok(()) => {
                            phase3_accepted = proposed.len();
                            total_accepted += proposed.len();
                        }
                        Err(reason) => {
                            if timing_enabled {
                                eprintln!(
                                "earthmesh_cli: cmrc_detail phase=post_epoch_phase3_batch_rejected reason={reason}"
                            );
                            }
                            for (&ci, orig) in proposed.iter().zip(&orig_by_comp) {
                                for (&u, &p) in phase3_components[ci].iter().zip(orig) {
                                    mesh.move_vertex(u, p);
                                }
                            }
                            let window = AngleContract::for_id(contract).internal;
                            for (&ci, orig) in proposed.iter().zip(&orig_by_comp) {
                                let new_pos = solved[ci].as_ref().expect("checked proposed");
                                for (&u, &p) in phase3_components[ci].iter().zip(new_pos) {
                                    mesh.move_vertex(u, p);
                                }
                                if certify(mesh, &comp_faces[ci]).is_ok() {
                                    phase3_accepted += 1;
                                    total_accepted += 1;
                                    continue;
                                }
                                let before_score = comp_before[ci].expect("checked proposed");
                                let before_adj = comp_before_adj[ci];
                                let comp_adj_limit = before_adj.0.max(adj_target);
                                let mut damped_ok = false;
                                for &t in &[0.5_f64, 0.25, 0.125] {
                                    for ((&u, &orig_p), &final_p) in
                                        phase3_components[ci].iter().zip(orig).zip(new_pos)
                                    {
                                        if let Some(interp) = normalized_point(add_points(
                                            scale_point(orig_p, 1.0 - t),
                                            scale_point(final_p, t),
                                        )) {
                                            mesh.move_vertex(u, interp);
                                        }
                                    }
                                    let after_adj = local_adj_stats_cached(
                                        mesh.vertices(),
                                        &cache,
                                        &comp_seeds[ci],
                                        &vertex_neighbors,
                                        &site_seed,
                                        edge_sites,
                                        adj_warn_limit,
                                    );
                                    let after_score = score_dual_cells_cached(
                                        mesh.vertices(),
                                        &cache,
                                        &comp_seeds[ci],
                                        thresholds,
                                        true,
                                        DualLossMode::Minimax,
                                    );
                                    let improved = matches!(
                                        (after_adj, after_score),
                                        (Some((adj_a, adj_wa)), Some(after))
                                            if adj_a <= comp_adj_limit
                                                && adj_wa <= before_adj.1
                                                && ((adj_wa < before_adj.1
                                                    || (before_adj.1 > 0
                                                        && adj_a < before_adj.0 - 1.0e-4))
                                                    && after.ratio_warnings
                                                        <= before_score.ratio_warnings
                                                    && after.cv_warnings <= before_score.cv_warnings
                                                    && after.peak <= before_score.peak.max(ratio_limit)
                                                    && after.max_cv <= before_score.max_cv.max(cv_limit)
                                                    || after.improves(
                                                        &before_score,
                                                        true,
                                                        ratio_limit,
                                                        cv_limit,
                                                    ))
                                    );
                                    if angles_strictly_inside(
                                        mesh,
                                        &comp_faces[ci],
                                        window.minimum_degrees,
                                        window.maximum_degrees,
                                    ) && improved
                                        && certify(mesh, &comp_faces[ci]).is_ok()
                                    {
                                        phase3_accepted += 1;
                                        total_accepted += 1;
                                        damped_ok = true;
                                        break;
                                    }
                                }
                                if !damped_ok {
                                    for (&u, &p) in phase3_components[ci].iter().zip(orig) {
                                        mesh.move_vertex(u, p);
                                    }
                                }
                            }
                        }
                    }
                }
                if timing_enabled {
                    eprintln!(
                    "earthmesh_cli: cmrc_detail phase=post_epoch_phase3_components total={} proposed={} accepted={}",
                    phase3_components.len(),
                    proposed.len(),
                    phase3_accepted
                );
                }
            }
            phase3_ms = phase3_started.elapsed().as_millis();
        }
    }

    // Phase 4: Targeted unfreeze around any surviving shape warnings, allowing nearby
    // interior non-edge vertices to absorb residual seam distortion at zero overhead
    // when Phases 1-3 already cleared all warnings.
    let phase4_started = Instant::now();
    let has_phase4_warnings = !collect_warnings_with_adj(
        mesh.vertices(),
        &cache,
        &scan_sites,
        &vertex_neighbors,
        edge_sites,
        ratio_limit,
        cv_limit,
        adj_warn_limit,
    )
    .is_empty();
    if has_phase4_warnings {
        let all_non_edge_movable: BTreeSet<usize> = (0..n_verts)
            .filter(|u| !hard_fixed_sites.contains(u) && !vertex_faces[*u].is_empty())
            .collect();
        let mut phase4_accepted = 0usize;
        for &(rings, patch_disp_frac, max_iter) in &[
            (1usize, 0.45_f64, 100usize),
            (2, 0.65, 120),
            (3, 0.65, 160),
            (3, 0.70, 160),
            (4, 0.85, 200),
            (4, 0.95, 240),
        ] {
            let phase4_warnings = collect_warnings_with_adj(
                mesh.vertices(),
                &cache,
                &scan_sites,
                &vertex_neighbors,
                edge_sites,
                ratio_limit,
                cv_limit,
                adj_warn_limit,
            );
            if phase4_warnings.is_empty() {
                break;
            }
            let mut round_state = DualRoundState {
                scratch: &mut scratch,
                scan_sites: Some(&mut scan_sites),
            };
            let round_accepted = run_dual_lbfgs_round(
                mesh,
                &round_ctx,
                &mut round_state,
                &phase4_warnings,
                &all_non_edge_movable,
                (
                    rings,
                    patch_disp_frac,
                    max_iter,
                    DualLossMode::Polish,
                    "phase4_patch_rejected",
                ),
                certify,
            );
            phase4_accepted += round_accepted;
            total_accepted += round_accepted;
            if rings >= 4 && round_accepted == 0 {
                break;
            }
        }
        let window = AngleContract::for_id(contract).internal;
        for _cluster_pass in 0..2 {
            let surviving = collect_warnings_with_adj(
                mesh.vertices(),
                &cache,
                &scan_sites,
                &vertex_neighbors,
                edge_sites,
                ratio_limit,
                cv_limit,
                adj_warn_limit,
            );
            if surviving.is_empty() {
                break;
            }
            let mut cluster_mov_set: BTreeSet<usize> = surviving
                .iter()
                .map(|&(_, _, _, target_site)| target_site)
                .collect();
            for _ in 0..4 {
                let mut next = cluster_mov_set.clone();
                for &u in &cluster_mov_set {
                    for &nb in &vertex_neighbors[u] {
                        if all_non_edge_movable.contains(&nb) {
                            next.insert(nb);
                        }
                    }
                }
                cluster_mov_set = next;
            }
            cluster_mov_set.retain(|u| all_non_edge_movable.contains(u));
            if cluster_mov_set.is_empty() {
                break;
            }
            let cluster_mov: Vec<usize> = cluster_mov_set.into_iter().collect();
            let cluster_components =
                partition_movable_components(&cluster_mov, &vertex_neighbors, 3);
            let mut pass_accepted = 0usize;
            for comp_mov in cluster_components {
                let comp_faces = collect_changed_faces(&comp_mov, &vertex_faces);
                let comp_seeds = collect_changed_seeds(mesh, &comp_faces, &site_seed, edge_sites);
                if comp_faces.is_empty() || comp_seeds.is_empty() {
                    continue;
                }
                let before_adj = local_adj_stats_cached(
                    mesh.vertices(),
                    &cache,
                    &comp_seeds,
                    &vertex_neighbors,
                    &site_seed,
                    edge_sites,
                    adj_warn_limit,
                )
                .unwrap_or((1.0, 0));
                let comp_adj_limit = before_adj.0.max(adj_target);
                let Some(before_score) = score_dual_cells_cached(
                    mesh.vertices(),
                    &cache,
                    &comp_seeds,
                    thresholds,
                    true,
                    DualLossMode::Polish,
                ) else {
                    continue;
                };
                let comp_orig: Vec<CartesianPoint> =
                    comp_mov.iter().map(|&u| mesh.vertices()[u]).collect();
                if run_dual_lbfgs_patch(
                    mesh,
                    &cache,
                    &mut scratch,
                    &comp_mov,
                    &comp_faces,
                    &comp_seeds,
                    &vertex_faces,
                    &vertex_neighbors,
                    comp_adj_limit,
                    &initial_positions,
                    &initial_scales,
                    0.95,
                    contract,
                    thresholds,
                    240,
                    DualLossMode::Polish,
                ) {
                    if local_adjacent_resolution_ok_cached(
                        mesh.vertices(),
                        &cache,
                        &comp_seeds,
                        &vertex_neighbors,
                        &site_seed,
                        edge_sites,
                        comp_adj_limit,
                    ) && certify(mesh, &comp_faces).is_ok()
                    {
                        pass_accepted += 1;
                        phase4_accepted += 1;
                        total_accepted += 1;
                        extend_scan_sites_from_faces(
                            mesh,
                            &comp_faces,
                            edge_sites,
                            &mut scan_sites,
                        );
                        continue;
                    }
                    let comp_final: Vec<CartesianPoint> =
                        comp_mov.iter().map(|&u| mesh.vertices()[u]).collect();
                    let mut damped_ok = false;
                    for &t in &[0.5_f64, 0.25, 0.125] {
                        for ((&u, &orig_p), &final_p) in
                            comp_mov.iter().zip(&comp_orig).zip(&comp_final)
                        {
                            if let Some(interp) = normalized_point(add_points(
                                scale_point(orig_p, 1.0 - t),
                                scale_point(final_p, t),
                            )) {
                                mesh.move_vertex(u, interp);
                            }
                        }
                        let after_adj = local_adj_stats_cached(
                            mesh.vertices(),
                            &cache,
                            &comp_seeds,
                            &vertex_neighbors,
                            &site_seed,
                            edge_sites,
                            adj_warn_limit,
                        );
                        let after_score = score_dual_cells_cached(
                            mesh.vertices(),
                            &cache,
                            &comp_seeds,
                            thresholds,
                            true,
                            DualLossMode::Polish,
                        );
                        let improved = matches!(
                            (after_adj, after_score),
                            (Some((adj_a, adj_wa)), Some(after))
                                if adj_a <= comp_adj_limit
                                    && adj_wa <= before_adj.1
                                    && ((adj_wa < before_adj.1
                                        || (before_adj.1 > 0 && adj_a < before_adj.0 - 1.0e-4))
                                        && after.ratio_warnings <= before_score.ratio_warnings
                                        && after.cv_warnings <= before_score.cv_warnings
                                        && after.peak <= before_score.peak.max(ratio_limit)
                                        && after.max_cv <= before_score.max_cv.max(cv_limit)
                                        || after.improves(
                                            &before_score,
                                            true,
                                            ratio_limit,
                                            cv_limit,
                                        ))
                        );
                        if angles_strictly_inside(
                            mesh,
                            &comp_faces,
                            window.minimum_degrees,
                            window.maximum_degrees,
                        ) && improved
                            && certify(mesh, &comp_faces).is_ok()
                        {
                            pass_accepted += 1;
                            phase4_accepted += 1;
                            total_accepted += 1;
                            extend_scan_sites_from_faces(
                                mesh,
                                &comp_faces,
                                edge_sites,
                                &mut scan_sites,
                            );
                            damped_ok = true;
                            break;
                        }
                    }
                    if !damped_ok {
                        for (&u, &p) in comp_mov.iter().zip(&comp_orig) {
                            mesh.move_vertex(u, p);
                        }
                    }
                }
            }
            if pass_accepted == 0 {
                break;
            }
        }
        if timing_enabled {
            eprintln!(
                "earthmesh_cli: cmrc_detail phase=phase4_dual_repair accepted={phase4_accepted}"
            );
        }
    }

    let phase4_ms = phase4_started.elapsed().as_millis();
    if timing_enabled {
        let (after_stats, _) = summarize_parallel(mesh, false);
        eprintln!(
            "earthmesh_cli: cmrc_detail phase=post_epoch_dual_repair_breakdown setup_ms={setup_ms} \
             gs_ms={gs_ms} phase2_ms={phase2_ms} phase3_ms={phase3_ms} phase4_ms={phase4_ms}"
        );
        eprintln!(
            "earthmesh_cli: cmrc_detail phase=post_epoch_dual_repair movable={} accepted={} \
             max_ratio={:.4}->{:.4} ratio_warnings={}->{} max_cv={:.4}->{:.4} cv_warnings={}->{} \
             max_adj={:.4}->{:.4} adj_warnings={}->{} elapsed_ms={}",
            movable.len(),
            total_accepted,
            before_stats.0,
            after_stats.0,
            before_stats.1,
            after_stats.1,
            before_stats.2,
            after_stats.2,
            before_stats.3,
            after_stats.3,
            before_stats.4,
            after_stats.4,
            before_stats.5,
            after_stats.5,
            started.elapsed().as_millis()
        );
    }
    total_accepted
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mother_grid::MotherGrid;

    struct TestTopology {
        site_seed: Vec<Option<usize>>,
        vertex_faces: Vec<Vec<usize>>,
        vertex_neighbors: Vec<Vec<usize>>,
    }

    fn build_test_topology(mesh: &MeshState) -> TestTopology {
        let n_verts = mesh.vertices().len();
        let mut site_seed: Vec<Option<usize>> = vec![None; n_verts];
        let mut vertex_faces: Vec<Vec<usize>> = vec![Vec::new(); n_verts];
        let mut nbr_sets: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); n_verts];
        for face in mesh.active_triangle_slots() {
            let tri = mesh.triangles()[face];
            for site in tri {
                site_seed[site].get_or_insert(face);
                vertex_faces[site].push(face);
                for other in tri {
                    if other != site {
                        nbr_sets[site].insert(other);
                    }
                }
            }
        }
        let vertex_neighbors = nbr_sets
            .into_iter()
            .map(|set| set.into_iter().collect())
            .collect();
        TestTopology {
            site_seed,
            vertex_faces,
            vertex_neighbors,
        }
    }

    fn create_cv_warning_target(
        mesh: &mut MeshState,
        site_seed: &[Option<usize>],
        vertex_faces: &[Vec<usize>],
        vertex_neighbors: &[Vec<usize>],
        contract: AngleContractId,
        thresholds: &QualityThresholds,
    ) -> usize {
        let target = mesh
            .active_vertex_slots()
            .find(|&u| {
                vertex_faces[u].len() == 6
                    && vertex_neighbors[u]
                        .iter()
                        .all(|&nb| vertex_faces[nb].len() == 6)
            })
            .unwrap();
        let orig_t = mesh.vertices()[target];
        let nb0 = vertex_neighbors[target][0];
        let p_nb0 = mesh.vertices()[nb0];
        let v0 = add_points(p_nb0, scale_point(orig_t, -dot(orig_t, p_nb0)));
        let e1 = normalized_point(v0).unwrap();
        let e2 = normalized_point(cross(orig_t, e1)).unwrap();

        let ring1: BTreeSet<usize> = vertex_neighbors[target].iter().copied().collect();
        let mut ring2: BTreeSet<usize> = BTreeSet::new();
        for &u in &ring1 {
            for &nb in &vertex_neighbors[u] {
                if nb != target && !ring1.contains(&nb) {
                    ring2.insert(nb);
                }
            }
        }

        let mut ring3: BTreeSet<usize> = BTreeSet::new();
        for &u in &ring2 {
            for &nb in &vertex_neighbors[u] {
                if nb != target && !ring1.contains(&nb) && !ring2.contains(&nb) {
                    ring3.insert(nb);
                }
            }
        }

        let stretch_ring = |mesh: &mut MeshState, ring: &BTreeSet<usize>, kx: f64, ky: f64| {
            for &u in ring {
                let p = mesh.vertices()[u];
                let d = add_points(p, scale_point(orig_t, -dot(orig_t, p)));
                let r = arc_length_unit_sphere(orig_t, p);
                let t_hat = normalized_point(d).unwrap();
                let x = r * dot(t_hat, e1);
                let y = r * dot(t_hat, e2);
                let step = add_points(scale_point(e1, kx * x), scale_point(e2, ky * y));
                let shifted = exponential_map(orig_t, step).unwrap();
                mesh.move_vertex(u, shifted);
            }
        };
        stretch_ring(mesh, &ring1, 1.18, 0.86);
        stretch_ring(mesh, &ring2, 1.09, 0.93);
        stretch_ring(mesh, &ring3, 1.03, 0.975);

        let window = AngleContract::for_id(contract).internal;
        let all_faces: Vec<usize> = mesh.active_triangle_slots().collect();
        let (min_deg, max_deg) = angle_range(mesh, all_faces.iter().copied()).unwrap();
        let (_, cv) = dual_edge_metrics(
            &mesh
                .voronoi_cell_from(target, site_seed[target].unwrap())
                .unwrap(),
        )
        .unwrap();
        assert!(
            angles_strictly_inside(
                mesh,
                &all_faces,
                window.minimum_degrees,
                window.maximum_degrees
            ),
            "angles outside contract: [{min_deg}, {max_deg}], cv={cv}"
        );
        assert!(cv > thresholds.cell_edge_cv_warn, "cv={cv} too low");
        target
    }

    #[test]
    fn dual_edge_ratio_includes_the_closing_edge() {
        let point = |degrees: f64| {
            let radians = degrees.to_radians();
            CartesianPoint::new(radians.cos(), radians.sin(), 0.0)
        };
        let cell = VoronoiCell {
            site: 0,
            triangles: vec![],
            corners: vec![point(0.0), point(12.0), point(1.0)],
        };
        let (ratio, cv) = dual_edge_metrics(&cell).unwrap();
        assert!((ratio - 12.0).abs() < 1.0e-11);
        assert!((cv - (74.0_f64 / 3.0).sqrt() / 8.0).abs() < 1.0e-11);
    }

    #[test]
    fn joint_dual_repair_rejects_lower_loss_with_more_warnings() {
        let before = DualRepairScore {
            peak: 5.0,
            max_cv: 0.36,
            shape_loss: 3.0,
            ratio_warnings: 2,
            cv_warnings: 2,
        };
        let mut after = DualRepairScore {
            peak: 4.5,
            max_cv: 0.355,
            shape_loss: 2.0,
            ratio_warnings: 1,
            cv_warnings: 3,
        };
        assert!(!after.improves(&before, true, 4.0, 0.35));
        after.cv_warnings = 2;
        assert!(after.improves(&before, true, 4.0, 0.35));
        after.max_cv = 0.37;
        assert!(!after.improves(&before, true, 4.0, 0.35));
    }

    #[test]
    fn dual_cell_shape_loss_penalizes_warnings_more_than_sub_threshold_buffer() {
        assert_eq!(
            dual_cell_shape_loss(3.1, 0.27, 4.0, 0.35, DualLossMode::Normal),
            0.0
        );
        let soft = dual_cell_shape_loss(3.8, 0.33, 4.0, 0.35, DualLossMode::Normal);
        let warn = dual_cell_shape_loss(4.2, 0.37, 4.0, 0.35, DualLossMode::Normal);
        assert!(soft > 0.0);
        assert!(warn > soft);
        let polish_warn = dual_cell_shape_loss(4.2, 0.37, 4.0, 0.35, DualLossMode::Polish);
        assert!(polish_warn > warn);
        let polish_just_over = dual_cell_shape_loss(2.8, 0.3507, 4.0, 0.35, DualLossMode::Polish);
        assert!(polish_just_over > 0.5);
        assert_eq!(
            dual_cell_shape_loss(2.3, 0.24, 4.0, 0.35, DualLossMode::Minimax),
            0.0
        );
        let minimax_mid = dual_cell_shape_loss(2.9, 0.31, 4.0, 0.35, DualLossMode::Minimax);
        let minimax_tail = dual_cell_shape_loss(3.4, 0.34, 4.0, 0.35, DualLossMode::Minimax);
        assert!(minimax_mid > 0.0);
        assert!(minimax_tail > 2.0 * minimax_mid);
    }

    #[test]
    fn smooth_angle_penalty_is_zero_inside_interior_and_positive_near_boundary() {
        let grid = MotherGrid::generate(4).unwrap();
        let faces: Vec<usize> = grid.mesh.active_triangle_slots().take(4).collect();
        // MotherGrid(4) angles are around 54-72 deg, well inside [39.2, 80.8].
        let interior =
            smooth_angle_penalty(&grid.mesh, &faces, 38.2, 81.8, DualLossMode::Normal).unwrap();
        assert_eq!(interior, 0.0);
        let minimax_interior =
            smooth_angle_penalty(&grid.mesh, &faces, 38.2, 81.8, DualLossMode::Minimax).unwrap();
        assert_eq!(minimax_interior, 0.0);
        // Tightening upper bound below 60 deg triggers smooth boundary penalty.
        let near =
            smooth_angle_penalty(&grid.mesh, &faces, 38.2, 55.0, DualLossMode::Normal).unwrap();
        assert!(near > 0.0);
        let minimax_near =
            smooth_angle_penalty(&grid.mesh, &faces, 38.2, 55.0, DualLossMode::Minimax).unwrap();
        assert!(minimax_near > near);
    }

    #[test]
    fn cached_dual_patch_gradient_matches_mesh_finite_difference() {
        let mut grid = MotherGrid::generate(6).unwrap();
        let n_verts = grid.mesh.vertices().len();
        let mut site_seed: Vec<Option<usize>> = vec![None; n_verts];
        let mut vertex_faces: Vec<Vec<usize>> = vec![Vec::new(); n_verts];
        let mut nbr_sets: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); n_verts];
        for face in grid.mesh.active_triangle_slots() {
            let tri = grid.mesh.triangles()[face];
            for site in tri {
                site_seed[site].get_or_insert(face);
                vertex_faces[site].push(face);
                for other in tri {
                    if other != site {
                        nbr_sets[site].insert(other);
                    }
                }
            }
        }
        let vertex_neighbors: Vec<Vec<usize>> = nbr_sets
            .into_iter()
            .map(|s| s.into_iter().collect())
            .collect();
        let edge_sites = BTreeSet::new();
        let mut vertex_seeds: Vec<Vec<(usize, usize)>> = vec![Vec::new(); n_verts];
        for site in 0..n_verts {
            let mut cell_sites = BTreeSet::new();
            for &face in &vertex_faces[site] {
                for other in grid.mesh.triangles()[face] {
                    cell_sites.insert(other);
                }
            }
            vertex_seeds[site] = cell_sites
                .into_iter()
                .filter_map(|other| site_seed[other].map(|seed| (other, seed)))
                .collect();
        }
        // Choose >= 20 movable vertices so the rayon parallel branch runs.
        let mov: Vec<usize> = (0..n_verts)
            .filter(|&u| !vertex_faces[u].is_empty())
            .take(24)
            .collect();
        assert!(mov.len() >= 16);

        // Apply a deterministic small perturbation so gradients are non-trivial.
        let bases_0: Vec<[CartesianPoint; 2]> = mov
            .iter()
            .map(|&u| tangent_basis(grid.mesh.vertices()[u]).unwrap())
            .collect();
        let scales_0: Vec<f64> = mov
            .iter()
            .map(|&u| local_vertex_edge_scale(&grid.mesh, u, &vertex_faces[u]).unwrap())
            .collect();
        for (i, &u) in mov.iter().enumerate() {
            let delta = 0.03 * ((i % 5) as f64 - 2.0) * scales_0[i];
            let shifted = exponential_map(
                grid.mesh.vertices()[u],
                add_points(
                    scale_point(bases_0[i][0], delta),
                    scale_point(bases_0[i][1], -0.5 * delta),
                ),
            )
            .unwrap();
            grid.mesh.move_vertex(u, shifted);
        }

        let mut aff_faces_set = BTreeSet::new();
        for &u in &mov {
            aff_faces_set.extend(vertex_faces[u].iter().copied());
        }
        let aff_faces: Vec<usize> = aff_faces_set.into_iter().collect();
        let mut aff_sites_set = BTreeSet::new();
        for &f in &aff_faces {
            for v in grid.mesh.triangles()[f] {
                aff_sites_set.insert(v);
            }
        }
        let aff_seeds: Vec<(usize, usize)> = aff_sites_set
            .into_iter()
            .filter_map(|v| site_seed[v].map(|seed| (v, seed)))
            .collect();

        let contract = AngleContractId::DomainQuality38To82V1;
        let window = AngleContract::for_id(contract).internal;
        let thresholds = QualityThresholds::default();
        let adj_limit = 1.05;
        let mode = DualLossMode::Minimax;

        let cache = DualMeshCache::build(&grid.mesh, &site_seed, &edge_sites).unwrap();
        let eval_ctx = DualPatchEvaluator::new(
            &grid.mesh,
            &cache,
            &mov,
            &aff_faces,
            &aff_seeds,
            &vertex_faces,
            &vertex_neighbors,
            adj_limit,
            contract,
            &thresholds,
            mode,
        )
        .unwrap();

        let mut test_scratch = DualPatchScratch::default();
        test_scratch.prepare_patch(
            &grid.mesh,
            &eval_ctx.patch_verts,
            eval_ctx.cc_tris_local.len(),
            eval_ctx.area_site_count(),
        );
        assert!(eval_ctx.patch_verts.len() < n_verts);
        let cached_eval = eval_ctx
            .eval_state(
                &test_scratch.cur_verts,
                &mut test_scratch.cur_face_cc,
                &mut test_scratch.cur_cell_areas,
            )
            .unwrap();
        let cached_grad = eval_ctx
            .grad_from_state(
                &test_scratch.cur_verts,
                &test_scratch.cur_face_cc,
                &test_scratch.cur_cell_areas,
            )
            .unwrap();

        let ref_loss = smooth_angle_penalty(
            &grid.mesh,
            &aff_faces,
            window.minimum_degrees,
            window.maximum_degrees,
            mode,
        )
        .unwrap()
            + eval_dual_and_adj_loss(
                &grid.mesh,
                &aff_seeds,
                &vertex_neighbors,
                &site_seed,
                &edge_sites,
                adj_limit,
                &thresholds,
                mode,
            )
            .unwrap();
        assert!((cached_eval.smooth_loss - ref_loss).abs() < 1.0e-10);

        let mut ref_grad = vec![0.0_f64; 2 * mov.len()];
        let eps = 1.0e-6;
        for (i, &u) in mov.iter().enumerate() {
            let vu = grid.mesh.vertices()[u];
            let u_faces = &vertex_faces[u];
            let u_seeds = &vertex_seeds[u];
            let sc = local_vertex_edge_scale(&grid.mesh, u, u_faces).unwrap();
            let base = tangent_basis(vu).unwrap();
            for (k, &ek) in base.iter().enumerate() {
                let plus = exponential_map(vu, scale_point(ek, sc * eps)).unwrap();
                grid.mesh.move_vertex(u, plus);
                let fp = smooth_angle_penalty(
                    &grid.mesh,
                    u_faces,
                    window.minimum_degrees,
                    window.maximum_degrees,
                    mode,
                )
                .unwrap()
                    + eval_dual_and_adj_loss(
                        &grid.mesh,
                        u_seeds,
                        &vertex_neighbors,
                        &site_seed,
                        &edge_sites,
                        adj_limit,
                        &thresholds,
                        mode,
                    )
                    .unwrap();
                let minus = exponential_map(vu, scale_point(ek, -sc * eps)).unwrap();
                grid.mesh.move_vertex(u, minus);
                let fm = smooth_angle_penalty(
                    &grid.mesh,
                    u_faces,
                    window.minimum_degrees,
                    window.maximum_degrees,
                    mode,
                )
                .unwrap()
                    + eval_dual_and_adj_loss(
                        &grid.mesh,
                        u_seeds,
                        &vertex_neighbors,
                        &site_seed,
                        &edge_sites,
                        adj_limit,
                        &thresholds,
                        mode,
                    )
                    .unwrap();
                ref_grad[2 * i + k] = (fp - fm) / (2.0 * eps);
            }
            grid.mesh.move_vertex(u, vu);
        }

        let max_abs_diff = cached_grad
            .iter()
            .zip(&ref_grad)
            .map(|(a, b)| (a - b).abs())
            .fold(0.0_f64, f64::max);
        let max_rel_diff = cached_grad
            .iter()
            .zip(&ref_grad)
            .map(|(a, b)| (a - b).abs() / a.abs().max(b.abs()).max(1.0))
            .fold(0.0_f64, f64::max);
        assert!(
            max_abs_diff < 1.0e-5 && max_rel_diff < 1.0e-7,
            "cached grad diverged from reference FD: max_abs_diff={max_abs_diff} max_rel_diff={max_rel_diff}"
        );
    }

    #[test]
    fn smooth_adjacent_resolution_penalty_activates_near_limit() {
        let grid = MotherGrid::generate(4).unwrap();
        let n_verts = grid.mesh.vertices().len();
        let mut site_seed = vec![None; n_verts];
        let mut nbr_sets: Vec<BTreeSet<usize>> = vec![BTreeSet::new(); n_verts];
        for face in grid.mesh.active_triangle_slots() {
            let tri = grid.mesh.triangles()[face];
            for site in tri {
                site_seed[site].get_or_insert(face);
                for other in tri {
                    if other != site {
                        nbr_sets[site].insert(other);
                    }
                }
            }
        }
        let vertex_neighbors: Vec<Vec<usize>> = nbr_sets
            .into_iter()
            .map(|s| s.into_iter().collect())
            .collect();
        let edge_sites = BTreeSet::new();
        let seeds: Vec<(usize, usize)> = site_seed
            .iter()
            .enumerate()
            .filter_map(|(site, seed)| seed.map(|s| (site, s)))
            .take(8)
            .collect();
        let safe = smooth_adjacent_resolution_penalty(
            &grid.mesh,
            &seeds,
            &vertex_neighbors,
            &site_seed,
            &edge_sites,
            2.0,
            DualLossMode::Normal,
        )
        .unwrap();
        assert_eq!(safe, 0.0);
        let tight = smooth_adjacent_resolution_penalty(
            &grid.mesh,
            &seeds,
            &vertex_neighbors,
            &site_seed,
            &edge_sites,
            1.005,
            DualLossMode::Normal,
        )
        .unwrap();
        assert!(tight > 0.0);
        let minimax_tight = smooth_adjacent_resolution_penalty(
            &grid.mesh,
            &seeds,
            &vertex_neighbors,
            &site_seed,
            &edge_sites,
            1.005,
            DualLossMode::Minimax,
        )
        .unwrap();
        assert!(minimax_tight > tight);
    }

    #[test]
    fn polish_adjacent_resolution_penalty_is_stiffer_than_normal() {
        let near_wall_polish = adj_ratio_penalty_term(1.988, 1.990, DualLossMode::Polish);
        let near_wall_normal = adj_ratio_penalty_term(1.988, 1.990, DualLossMode::Normal);
        assert!(near_wall_polish > near_wall_normal);

        let at_limit_polish = adj_ratio_penalty_term(1.990, 1.990, DualLossMode::Polish);
        let at_limit_normal = adj_ratio_penalty_term(1.990, 1.990, DualLossMode::Normal);
        assert!(at_limit_polish > 100.0 * at_limit_normal);
    }

    #[test]
    fn dual_patch_scratch_reuse_matches_fresh_allocation() {
        let grid = MotherGrid::generate(6).unwrap();
        let mut base_mesh = grid.mesh;
        let TestTopology {
            site_seed,
            vertex_faces,
            vertex_neighbors,
        } = build_test_topology(&base_mesh);
        let contract = AngleContractId::DomainQuality38To82V1;
        let thresholds = QualityThresholds::default();
        let target = create_cv_warning_target(
            &mut base_mesh,
            &site_seed,
            &vertex_faces,
            &vertex_neighbors,
            contract,
            &thresholds,
        );
        let (_, cv_before) = dual_edge_metrics(
            &base_mesh
                .voronoi_cell_from(target, site_seed[target].unwrap())
                .unwrap(),
        )
        .unwrap();
        assert!(cv_before > thresholds.cell_edge_cv_warn);

        let edge_sites = BTreeSet::new();
        let allowed: BTreeSet<usize> = base_mesh.active_vertex_slots().collect();
        let initial_positions = base_mesh.vertices().to_vec();
        let initial_scales: Vec<f64> = (0..base_mesh.vertices().len())
            .map(|u| local_vertex_edge_scale(&base_mesh, u, &vertex_faces[u]).unwrap_or(0.0))
            .collect();
        let adj_limit = max_adjacent_resolution_ratio(&base_mesh, &edge_sites)
            .unwrap()
            .max(1.990);
        let cache = DualMeshCache::build(&base_mesh, &site_seed, &edge_sites).unwrap();

        let (mov1, aff_faces1, aff_seeds1) = collect_hop_patch(
            &base_mesh,
            target,
            1,
            &allowed,
            &vertex_faces,
            &vertex_neighbors,
            &site_seed,
            &edge_sites,
        );
        let (mov2, aff_faces2, aff_seeds2) = collect_hop_patch(
            &base_mesh,
            target,
            2,
            &allowed,
            &vertex_faces,
            &vertex_neighbors,
            &site_seed,
            &edge_sites,
        );

        let mut mesh_reused = base_mesh.clone();
        let mut mesh_fresh = base_mesh;
        let mut scratch = DualPatchScratch::default();
        let orig1: Vec<CartesianPoint> = mov1.iter().map(|&u| mesh_reused.vertices()[u]).collect();

        let accepted_reused_1 = run_dual_lbfgs_patch(
            &mut mesh_reused,
            &cache,
            &mut scratch,
            &mov1,
            &aff_faces1,
            &aff_seeds1,
            &vertex_faces,
            &vertex_neighbors,
            adj_limit,
            &initial_positions,
            &initial_scales,
            0.55,
            contract,
            &thresholds,
            60,
            DualLossMode::Polish,
        );
        let mut fresh1 = DualPatchScratch::default();
        let accepted_fresh_1 = run_dual_lbfgs_patch(
            &mut mesh_fresh,
            &cache,
            &mut fresh1,
            &mov1,
            &aff_faces1,
            &aff_seeds1,
            &vertex_faces,
            &vertex_neighbors,
            adj_limit,
            &initial_positions,
            &initial_scales,
            0.55,
            contract,
            &thresholds,
            60,
            DualLossMode::Polish,
        );
        assert_eq!(accepted_reused_1, accepted_fresh_1);
        assert!(accepted_reused_1);
        assert!(scratch.cur_verts.len() < mesh_reused.vertices().len());

        // Simulate caller rejection and rollback after dirtying scratch buffers.
        for (&u, &p) in mov1.iter().zip(&orig1) {
            mesh_reused.move_vertex(u, p);
            mesh_fresh.move_vertex(u, p);
        }

        let accepted_reused_2 = run_dual_lbfgs_patch(
            &mut mesh_reused,
            &cache,
            &mut scratch,
            &mov2,
            &aff_faces2,
            &aff_seeds2,
            &vertex_faces,
            &vertex_neighbors,
            adj_limit,
            &initial_positions,
            &initial_scales,
            0.65,
            contract,
            &thresholds,
            120,
            DualLossMode::Polish,
        );
        let mut fresh2 = DualPatchScratch::default();
        let accepted_fresh_2 = run_dual_lbfgs_patch(
            &mut mesh_fresh,
            &cache,
            &mut fresh2,
            &mov2,
            &aff_faces2,
            &aff_seeds2,
            &vertex_faces,
            &vertex_neighbors,
            adj_limit,
            &initial_positions,
            &initial_scales,
            0.65,
            contract,
            &thresholds,
            120,
            DualLossMode::Polish,
        );
        assert!(accepted_reused_2);
        assert_eq!(accepted_reused_2, accepted_fresh_2);
        assert!(scratch.cur_verts.len() < mesh_reused.vertices().len());

        for (a, b) in mesh_reused.vertices().iter().zip(mesh_fresh.vertices()) {
            assert_eq!(a.x.to_bits(), b.x.to_bits());
            assert_eq!(a.y.to_bits(), b.y.to_bits());
            assert_eq!(a.z.to_bits(), b.z.to_bits());
        }
    }

    #[test]
    fn phase4_targeted_unfreeze_repairs_warning_when_all_sites_initially_frozen() {
        let grid = MotherGrid::generate(6).unwrap();
        let mut mesh = grid.mesh;
        let TestTopology {
            site_seed,
            vertex_faces,
            vertex_neighbors,
        } = build_test_topology(&mesh);
        let contract = AngleContractId::DomainQuality38To82V1;
        let thresholds = QualityThresholds::default();
        let target = create_cv_warning_target(
            &mut mesh,
            &site_seed,
            &vertex_faces,
            &vertex_neighbors,
            contract,
            &thresholds,
        );
        let (_, cv_before) = dual_edge_metrics(
            &mesh
                .voronoi_cell_from(target, site_seed[target].unwrap())
                .unwrap(),
        )
        .unwrap();
        assert!(cv_before > thresholds.cell_edge_cv_warn);

        let edge_sites = BTreeSet::new();
        // Freeze every active site so Phases 1-3 have movable.is_empty() and only Phase 4 can act.
        let fixed_sites: BTreeSet<usize> = mesh.active_vertex_slots().collect();
        let window = AngleContract::for_id(contract).internal;
        let adj_limit = max_adjacent_resolution_ratio(&mesh, &edge_sites)
            .unwrap()
            .max(1.990);
        let mut certify = |candidate: &MeshState, changed_faces: &[usize]| -> Result<(), String> {
            assert!(!changed_faces.is_empty());
            let Some((min_deg, max_deg)) = angle_range(candidate, changed_faces.iter().copied())
            else {
                return Err("invalid triangle".into());
            };
            if min_deg < window.minimum_degrees || max_deg > window.maximum_degrees {
                return Err(format!("angle out of window: [{min_deg}, {max_deg}]"));
            }
            let adj_ratio = max_adjacent_resolution_ratio(candidate, &edge_sites)
                .ok_or_else(|| "invalid voronoi area".to_string())?;
            if adj_ratio > adj_limit {
                return Err(format!("adj ratio {adj_ratio} > {adj_limit}"));
            }
            Ok(())
        };

        let accepted = repair_dual_edges_whole_mesh(
            &mut mesh,
            &edge_sites,
            &fixed_sites,
            contract,
            &thresholds,
            false,
            &mut certify,
        );
        assert!(accepted > 0);
        for (site, seed) in site_seed.iter().enumerate() {
            let Some(seed) = *seed else {
                continue;
            };
            let (ratio, cv) =
                dual_edge_metrics(&mesh.voronoi_cell_from(site, seed).unwrap()).unwrap();
            assert!(
                ratio <= thresholds.aspect_ratio_warn && cv <= thresholds.cell_edge_cv_warn,
                "site {site} still has warning: ratio={ratio}, cv={cv}"
            );
        }
    }

    #[test]
    fn dual_cell_angle_dev_loss_vanishes_for_regular_and_penalizes_skewed_polygon() {
        let regular: Vec<CartesianPoint> = (0..6)
            .map(|k| {
                let theta = (k as f64) * std::f64::consts::FRAC_PI_3;
                let r = 0.01_f64;
                normalized_point(CartesianPoint::new(r * theta.cos(), r * theta.sin(), 1.0))
                    .unwrap()
            })
            .collect();
        for mode in [
            DualLossMode::Minimax,
            DualLossMode::Normal,
            DualLossMode::Polish,
        ] {
            assert_eq!(dual_cell_angle_dev_loss(&regular, mode, 35.0).unwrap(), 0.0);
        }

        let skewed_angles = [0.0_f64, 0.25, 0.50, 2.0, 3.5, 5.0];
        let skewed: Vec<CartesianPoint> = skewed_angles
            .into_iter()
            .map(|theta| {
                let r = 0.01_f64;
                normalized_point(CartesianPoint::new(r * theta.cos(), r * theta.sin(), 1.0))
                    .unwrap()
            })
            .collect();
        let p_minimax = dual_cell_angle_dev_loss(&skewed, DualLossMode::Minimax, 35.0).unwrap();
        let p_normal = dual_cell_angle_dev_loss(&skewed, DualLossMode::Normal, 35.0).unwrap();
        let p_polish = dual_cell_angle_dev_loss(&skewed, DualLossMode::Polish, 35.0).unwrap();
        assert!(p_minimax > p_normal && p_normal > p_polish && p_polish > 0.0);
        let p_tight = dual_cell_angle_dev_loss(&skewed, DualLossMode::Normal, 17.5).unwrap();
        assert!(p_tight > p_normal);
    }

    #[test]
    fn collect_warnings_cached_matches_voronoi_cell_scan() {
        let grid = MotherGrid::generate(6).unwrap();
        let mut mesh = grid.mesh;
        let TestTopology {
            site_seed,
            vertex_faces,
            vertex_neighbors,
        } = build_test_topology(&mesh);
        let contract = AngleContractId::DomainQuality38To82V1;
        let thresholds = QualityThresholds::default();
        let _target = create_cv_warning_target(
            &mut mesh,
            &site_seed,
            &vertex_faces,
            &vertex_neighbors,
            contract,
            &thresholds,
        );
        let edge_sites = BTreeSet::new();
        let cache = DualMeshCache::build(&mesh, &site_seed, &edge_sites).unwrap();
        let scan_sites: BTreeSet<usize> = mesh.active_vertex_slots().collect();
        let cached = collect_warnings_cached(
            mesh.vertices(),
            &cache,
            &scan_sites,
            thresholds.aspect_ratio_warn,
            thresholds.cell_edge_cv_warn,
        );

        let mut reference = Vec::new();
        for &site in &scan_sites {
            let Some(seed) = site_seed[site] else {
                continue;
            };
            let (ratio, cv) =
                dual_edge_metrics(&mesh.voronoi_cell_from(site, seed).unwrap()).unwrap();
            if ratio > thresholds.aspect_ratio_warn || cv > thresholds.cell_edge_cv_warn {
                reference.push((ratio > thresholds.aspect_ratio_warn, ratio, cv, site));
            }
        }
        reference.sort_by(|a, b| {
            b.0.cmp(&a.0)
                .then_with(|| b.1.total_cmp(&a.1))
                .then_with(|| b.2.total_cmp(&a.2))
                .then_with(|| a.3.cmp(&b.3))
        });

        assert!(!cached.is_empty());
        assert_eq!(cached.len(), reference.len());
        for (a, b) in cached.iter().zip(&reference) {
            assert_eq!(a.0, b.0);
            assert_eq!(a.3, b.3);
            assert!((a.1 - b.1).abs() < 1.0e-12);
            assert!((a.2 - b.2).abs() < 1.0e-12);
        }
    }

    #[test]
    fn triangle_circumcenter_returns_unit_vector_on_coarse_triangle() {
        let grid = MotherGrid::generate(2).unwrap();
        let verts = grid.mesh.vertices();
        for t in grid.mesh.active_triangle_slots() {
            let tri = grid.mesh.triangles()[t];
            let cc = triangle_circumcenter(verts, tri).unwrap();
            assert!((magnitude(cc) - 1.0).abs() < 1.0e-12);
        }
    }

    #[test]
    fn phase4_batch_rejection_falls_back_to_per_patch_certification() {
        let grid = MotherGrid::generate(6).unwrap();
        let mut mesh = grid.mesh;
        let TestTopology {
            site_seed,
            vertex_faces,
            vertex_neighbors,
        } = build_test_topology(&mesh);
        let contract = AngleContractId::DomainQuality38To82V1;
        let thresholds = QualityThresholds::default();

        // Find two degree-6 sites separated by >= 8 hops so batch certification touches both
        // while single-site Phase 4 patches remain disjoint.
        let stretch_site = |mesh: &mut MeshState, target: usize| {
            let orig_t = mesh.vertices()[target];
            let nb0 = vertex_neighbors[target][0];
            let p_nb0 = mesh.vertices()[nb0];
            let v0 = add_points(p_nb0, scale_point(orig_t, -dot(orig_t, p_nb0)));
            let e1 = normalized_point(v0).unwrap();
            let e2 = normalized_point(cross(orig_t, e1)).unwrap();
            let ring1: BTreeSet<usize> = vertex_neighbors[target].iter().copied().collect();
            let mut ring2: BTreeSet<usize> = BTreeSet::new();
            for &u in &ring1 {
                for &nb in &vertex_neighbors[u] {
                    if nb != target && !ring1.contains(&nb) {
                        ring2.insert(nb);
                    }
                }
            }
            let mut ring3: BTreeSet<usize> = BTreeSet::new();
            for &u in &ring2 {
                for &nb in &vertex_neighbors[u] {
                    if nb != target && !ring1.contains(&nb) && !ring2.contains(&nb) {
                        ring3.insert(nb);
                    }
                }
            }
            let stretch_ring = |mesh: &mut MeshState, ring: &BTreeSet<usize>, kx: f64, ky: f64| {
                for &u in ring {
                    let p = mesh.vertices()[u];
                    let d = add_points(p, scale_point(orig_t, -dot(orig_t, p)));
                    let r = arc_length_unit_sphere(orig_t, p);
                    let t_hat = normalized_point(d).unwrap();
                    let step = add_points(
                        scale_point(e1, kx * r * dot(t_hat, e1)),
                        scale_point(e2, ky * r * dot(t_hat, e2)),
                    );
                    mesh.move_vertex(u, exponential_map(orig_t, step).unwrap());
                }
            };
            stretch_ring(mesh, &ring1, 1.18, 0.86);
            stretch_ring(mesh, &ring2, 1.09, 0.93);
            stretch_ring(mesh, &ring3, 1.03, 0.975);
        };

        let deg6: Vec<usize> = mesh
            .active_vertex_slots()
            .filter(|&u| {
                vertex_faces[u].len() == 6
                    && vertex_neighbors[u]
                        .iter()
                        .all(|&nb| vertex_faces[nb].len() == 6)
            })
            .collect();
        let t1 = deg6[0];
        let t2 = *deg6
            .iter()
            .find(|&&u| arc_length_unit_sphere(mesh.vertices()[t1], mesh.vertices()[u]) > 1.2)
            .unwrap();
        stretch_site(&mut mesh, t1);
        stretch_site(&mut mesh, t2);

        let edge_sites = BTreeSet::new();
        let fixed_sites: BTreeSet<usize> = mesh.active_vertex_slots().collect();
        let window = AngleContract::for_id(contract).internal;
        let t1_face = vertex_faces[t1][0];
        let t2_face = vertex_faces[t2][0];
        let mut batch_rejected = false;

        let mut certify = |candidate: &MeshState, changed_faces: &[usize]| -> Result<(), String> {
            if changed_faces.contains(&t1_face) && changed_faces.contains(&t2_face) {
                batch_rejected = true;
                return Err("forced batch rejection to trigger per-patch fallback".into());
            }
            let Some((min_deg, max_deg)) = angle_range(candidate, changed_faces.iter().copied())
            else {
                return Err("invalid triangle".into());
            };
            if min_deg < window.minimum_degrees || max_deg > window.maximum_degrees {
                return Err(format!("angle out of window: [{min_deg}, {max_deg}]"));
            }
            Ok(())
        };

        let accepted = repair_dual_edges_whole_mesh(
            &mut mesh,
            &edge_sites,
            &fixed_sites,
            contract,
            &thresholds,
            false,
            &mut certify,
        );
        assert!(batch_rejected);
        assert!(accepted >= 2);
        for &site in &[t1, t2] {
            let (ratio, cv) = dual_edge_metrics(
                &mesh
                    .voronoi_cell_from(site, site_seed[site].unwrap())
                    .unwrap(),
            )
            .unwrap();
            assert!(
                ratio <= thresholds.aspect_ratio_warn && cv <= thresholds.cell_edge_cv_warn,
                "site {site} still has warning: ratio={ratio}, cv={cv}"
            );
        }
    }

    #[test]
    fn dual_repair_options_resolve_consolidated_and_legacy_env_vars() {
        let lookup = |pairs: &[(&str, &str)]| {
            let map: BTreeMap<String, String> = pairs
                .iter()
                .map(|&(k, v)| (k.to_string(), v.to_string()))
                .collect();
            move |key: &str| map.get(key).cloned()
        };

        assert_eq!(
            DualRepairOptions::off().resolve_with_env_lookup(lookup(&[])),
            DualRepairOptions::off()
        );
        assert_eq!(
            DualRepairOptions::coupled().resolve_with_env_lookup(lookup(&[])),
            DualRepairOptions::coupled()
        );

        assert_eq!(
            DualRepairOptions::off()
                .resolve_with_env_lookup(lookup(&[("EARTHMESH_CMRC_DUAL_REPAIR", "coupled")])),
            DualRepairOptions::coupled()
        );
        assert_eq!(
            DualRepairOptions::off()
                .resolve_with_env_lookup(lookup(&[("EARTHMESH_CMRC_DUAL_REPAIR", "1")])),
            DualRepairOptions::coupled()
        );
        assert_eq!(
            DualRepairOptions::coupled()
                .resolve_with_env_lookup(lookup(&[("EARTHMESH_CMRC_DUAL_REPAIR", "off")])),
            DualRepairOptions::off()
        );
        assert_eq!(
            DualRepairOptions::off().resolve_with_env_lookup(lookup(&[(
                "EARTHMESH_CMRC_DUAL_REPAIR",
                "per_component"
            )])),
            DualRepairOptions {
                mode: DualRepairMode::PerComponentRatioOnly,
                topology_lookahead: false,
            }
        );

        // Consolidated var takes precedence over the legacy trio.
        assert_eq!(
            DualRepairOptions::off().resolve_with_env_lookup(lookup(&[
                ("EARTHMESH_CMRC_DUAL_REPAIR", "0"),
                ("EARTHMESH_CMRC_DUAL_EDGE_REPAIR", "1"),
                ("EARTHMESH_CMRC_DUAL_EDGE_CV_REPAIR", "1"),
                ("EARTHMESH_CMRC_DUAL_TOPOLOGY_LOOKAHEAD", "1"),
            ])),
            DualRepairOptions::off()
        );

        // Legacy trio maps field-by-field when the consolidated var is unset.
        assert_eq!(
            DualRepairOptions::off().resolve_with_env_lookup(lookup(&[
                ("EARTHMESH_CMRC_DUAL_EDGE_REPAIR", "1"),
                ("EARTHMESH_CMRC_DUAL_EDGE_CV_REPAIR", "1"),
                ("EARTHMESH_CMRC_DUAL_TOPOLOGY_LOOKAHEAD", "1"),
            ])),
            DualRepairOptions::coupled()
        );
        assert_eq!(
            DualRepairOptions::off()
                .resolve_with_env_lookup(lookup(&[("EARTHMESH_CMRC_DUAL_EDGE_REPAIR", "1")])),
            DualRepairOptions {
                mode: DualRepairMode::PerComponentRatioOnly,
                topology_lookahead: false,
            }
        );
        assert_eq!(
            DualRepairOptions::coupled()
                .resolve_with_env_lookup(lookup(&[("EARTHMESH_CMRC_DUAL_EDGE_CV_REPAIR", "0")])),
            DualRepairOptions {
                mode: DualRepairMode::PerComponentRatioOnly,
                topology_lookahead: true,
            }
        );
        assert_eq!(
            DualRepairOptions::coupled().resolve_with_env_lookup(lookup(&[(
                "EARTHMESH_CMRC_DUAL_TOPOLOGY_LOOKAHEAD",
                "0"
            )])),
            DualRepairOptions {
                mode: DualRepairMode::WholeMeshCoupled,
                topology_lookahead: false,
            }
        );
    }

    #[test]
    fn repair_dual_edges_whole_mesh_honors_custom_quality_thresholds() {
        let grid = MotherGrid::generate(6).unwrap();
        let mut mesh = grid.mesh;
        let TestTopology {
            site_seed,
            vertex_faces,
            vertex_neighbors,
        } = build_test_topology(&mesh);
        let contract = AngleContractId::DomainQuality38To82V1;
        let target = mesh
            .active_vertex_slots()
            .find(|&u| {
                vertex_faces[u].len() == 6
                    && vertex_neighbors[u]
                        .iter()
                        .all(|&nb| vertex_faces[nb].len() == 6)
            })
            .unwrap();
        let orig_t = mesh.vertices()[target];
        let p_nb0 = mesh.vertices()[vertex_neighbors[target][0]];
        let v0 = add_points(p_nb0, scale_point(orig_t, -dot(orig_t, p_nb0)));
        let e1 = normalized_point(v0).unwrap();
        let e2 = normalized_point(cross(orig_t, e1)).unwrap();
        let ring1: BTreeSet<usize> = vertex_neighbors[target].iter().copied().collect();
        let mut ring2 = BTreeSet::new();
        for &u in &ring1 {
            for &nb in &vertex_neighbors[u] {
                if nb != target && !ring1.contains(&nb) {
                    ring2.insert(nb);
                }
            }
        }
        let stretch_ring = |mesh: &mut MeshState, ring: &BTreeSet<usize>, kx: f64, ky: f64| {
            for &u in ring {
                let p = mesh.vertices()[u];
                let d = add_points(p, scale_point(orig_t, -dot(orig_t, p)));
                let r = arc_length_unit_sphere(orig_t, p);
                let t_hat = normalized_point(d).unwrap();
                let step = add_points(
                    scale_point(e1, kx * r * dot(t_hat, e1)),
                    scale_point(e2, ky * r * dot(t_hat, e2)),
                );
                mesh.move_vertex(u, exponential_map(orig_t, step).unwrap());
            }
        };
        stretch_ring(&mut mesh, &ring1, 1.12, 0.90);
        stretch_ring(&mut mesh, &ring2, 1.05, 0.95);

        let edge_sites = BTreeSet::new();
        let fixed_sites = BTreeSet::new();
        let window = AngleContract::for_id(contract).internal;
        let default_thresholds = QualityThresholds::default();
        let tight_thresholds = QualityThresholds {
            aspect_ratio_warn: 2.5,
            cell_edge_cv_warn: 0.22,
            max_adjacent_resolution_ratio_warn: 1.9,
            angle_deviation_warn_deg: 25.0,
            ..default_thresholds
        };

        let (_, cv_before) = dual_edge_metrics(
            &mesh
                .voronoi_cell_from(target, site_seed[target].unwrap())
                .unwrap(),
        )
        .unwrap();
        assert!(cv_before > tight_thresholds.cell_edge_cv_warn);
        assert!(cv_before < default_thresholds.cell_edge_cv_warn);

        // Under default thresholds the moderate distortion is already well within limits.
        let mut default_mesh = mesh.clone();
        let mut certify_noop = |_cand: &MeshState, _faces: &[usize]| Ok(());
        let accepted_default = repair_dual_edges_whole_mesh(
            &mut default_mesh,
            &edge_sites,
            &fixed_sites,
            contract,
            &default_thresholds,
            false,
            &mut certify_noop,
        );
        assert_eq!(accepted_default, 0);

        // Under tighter custom thresholds, repair activates and clears warnings against those thresholds.
        let adj_limit = effective_adj_ratio_limit(
            max_adjacent_resolution_ratio(&mesh, &edge_sites),
            &tight_thresholds,
        );
        let mut certify_tight = |candidate: &MeshState,
                                 changed_faces: &[usize]|
         -> Result<(), String> {
            let Some((min_deg, max_deg)) = angle_range(candidate, changed_faces.iter().copied())
            else {
                return Err("invalid triangle".into());
            };
            if min_deg < window.minimum_degrees || max_deg > window.maximum_degrees {
                return Err(format!("angle out of window: [{min_deg}, {max_deg}]"));
            }
            let adj_ratio = max_adjacent_resolution_ratio(candidate, &edge_sites)
                .ok_or_else(|| "invalid voronoi area".to_string())?;
            if adj_ratio > adj_limit {
                return Err(format!("adj ratio {adj_ratio} > {adj_limit}"));
            }
            Ok(())
        };
        let accepted_tight = repair_dual_edges_whole_mesh(
            &mut mesh,
            &edge_sites,
            &fixed_sites,
            contract,
            &tight_thresholds,
            false,
            &mut certify_tight,
        );
        assert!(accepted_tight > 0);
        for (site, seed) in site_seed.iter().enumerate() {
            let Some(seed) = *seed else {
                continue;
            };
            let (ratio, cv) =
                dual_edge_metrics(&mesh.voronoi_cell_from(site, seed).unwrap()).unwrap();
            assert!(
                ratio <= tight_thresholds.aspect_ratio_warn
                    && cv <= tight_thresholds.cell_edge_cv_warn,
                "site {site} still exceeds custom thresholds: ratio={ratio}, cv={cv}"
            );
        }
    }

    #[test]
    fn partition_movable_components_respects_three_hop_coupling() {
        let mut neighbors: Vec<Vec<usize>> = vec![Vec::new(); 8];
        for i in 0..7 {
            neighbors[i].push(i + 1);
            neighbors[i + 1].push(i);
        }
        assert_eq!(
            partition_movable_components(&[0, 1, 5, 6], &neighbors, 3),
            vec![vec![0, 1], vec![5, 6]]
        );
        assert_eq!(
            partition_movable_components(&[0, 1, 4, 5], &neighbors, 3),
            vec![vec![0, 1, 4, 5]]
        );
        assert_eq!(
            partition_movable_components(&[0, 2], &neighbors, 0),
            vec![vec![0], vec![2]]
        );
        assert!(partition_movable_components(&[], &neighbors, 3).is_empty());
    }

    #[test]
    fn phase3_multi_component_selective_certify_preserves_good_component() {
        let grid = MotherGrid::generate(6).unwrap();
        let mut mesh = grid.mesh;
        let TestTopology {
            site_seed,
            vertex_faces,
            vertex_neighbors,
        } = build_test_topology(&mesh);
        let contract = AngleContractId::DomainQuality38To82V1;
        let thresholds = QualityThresholds::default();

        let stretch_site = |mesh: &mut MeshState, target: usize| {
            let orig_t = mesh.vertices()[target];
            let p_nb0 = mesh.vertices()[vertex_neighbors[target][0]];
            let v0 = add_points(p_nb0, scale_point(orig_t, -dot(orig_t, p_nb0)));
            let e1 = normalized_point(v0).unwrap();
            let e2 = normalized_point(cross(orig_t, e1)).unwrap();
            let ring1: BTreeSet<usize> = vertex_neighbors[target].iter().copied().collect();
            let mut ring2: BTreeSet<usize> = BTreeSet::new();
            for &u in &ring1 {
                for &nb in &vertex_neighbors[u] {
                    if nb != target && !ring1.contains(&nb) {
                        ring2.insert(nb);
                    }
                }
            }
            let stretch_ring = |mesh: &mut MeshState, ring: &BTreeSet<usize>, kx: f64, ky: f64| {
                for &u in ring {
                    let p = mesh.vertices()[u];
                    let d = add_points(p, scale_point(orig_t, -dot(orig_t, p)));
                    let r = arc_length_unit_sphere(orig_t, p);
                    let t_hat = normalized_point(d).unwrap();
                    let step = add_points(
                        scale_point(e1, kx * r * dot(t_hat, e1)),
                        scale_point(e2, ky * r * dot(t_hat, e2)),
                    );
                    mesh.move_vertex(u, exponential_map(orig_t, step).unwrap());
                }
            };
            // Moderate stretch: well below warn limits so Phases 1-2 leave it alone,
            // while above Phase 3's minimax baseline (0.715 * 0.35 = 0.250).
            stretch_ring(mesh, &ring1, 1.15, 0.87);
            stretch_ring(mesh, &ring2, 1.07, 0.94);
        };

        let deg6: Vec<usize> = mesh
            .active_vertex_slots()
            .filter(|&u| {
                vertex_faces[u].len() == 6
                    && vertex_neighbors[u]
                        .iter()
                        .all(|&nb| vertex_faces[nb].len() == 6)
            })
            .collect();
        let t1 = deg6[0];
        let t2 = *deg6
            .iter()
            .find(|&&u| arc_length_unit_sphere(mesh.vertices()[t1], mesh.vertices()[u]) > 1.2)
            .unwrap();
        stretch_site(&mut mesh, t1);
        stretch_site(&mut mesh, t2);

        let mut allowed_movable: BTreeSet<usize> = vertex_neighbors[t1].iter().copied().collect();
        allowed_movable.insert(t1);
        allowed_movable.extend(vertex_neighbors[t2].iter().copied());
        allowed_movable.insert(t2);
        let fixed_sites: BTreeSet<usize> = mesh
            .active_vertex_slots()
            .filter(|u| !allowed_movable.contains(u))
            .collect();
        let movable_vec: Vec<usize> = allowed_movable.iter().copied().collect();
        assert_eq!(
            partition_movable_components(&movable_vec, &vertex_neighbors, 3).len(),
            2
        );

        let orig_t1 = mesh.vertices()[t1];
        let orig_t1_ring: Vec<CartesianPoint> = vertex_neighbors[t1]
            .iter()
            .map(|&u| mesh.vertices()[u])
            .collect();
        let orig_t2_ring: Vec<CartesianPoint> = vertex_neighbors[t2]
            .iter()
            .map(|&u| mesh.vertices()[u])
            .collect();
        let orig_t2 = mesh.vertices()[t2];
        let (_, cv_before_1) =
            dual_edge_metrics(&mesh.voronoi_cell_from(t1, site_seed[t1].unwrap()).unwrap())
                .unwrap();
        assert!(cv_before_1 > thresholds.cell_edge_cv_warn * 0.715);

        let edge_sites = BTreeSet::new();
        let window = AngleContract::for_id(contract).internal;
        let t2_faces: BTreeSet<usize> = vertex_faces[t2].iter().copied().collect();
        let mut rejected_t2_batch = false;

        let mut certify = |candidate: &MeshState, changed_faces: &[usize]| -> Result<(), String> {
            if changed_faces.iter().any(|f| t2_faces.contains(f)) {
                rejected_t2_batch = true;
                return Err("reject edits touching component 2".into());
            }
            let Some((min_deg, max_deg)) = angle_range(candidate, changed_faces.iter().copied())
            else {
                return Err("invalid triangle".into());
            };
            if min_deg < window.minimum_degrees || max_deg > window.maximum_degrees {
                return Err(format!("angle out of window: [{min_deg}, {max_deg}]"));
            }
            Ok(())
        };

        let accepted = repair_dual_edges_whole_mesh(
            &mut mesh,
            &edge_sites,
            &fixed_sites,
            contract,
            &thresholds,
            false,
            &mut certify,
        );
        assert!(rejected_t2_batch);
        assert!(accepted >= 1);

        let (_, cv_after_1) =
            dual_edge_metrics(&mesh.voronoi_cell_from(t1, site_seed[t1].unwrap()).unwrap())
                .unwrap();
        let moved_t1 = vertex_neighbors[t1]
            .iter()
            .zip(&orig_t1_ring)
            .any(|(&u, &orig_p)| mesh.vertices()[u] != orig_p)
            || mesh.vertices()[t1] != orig_t1;
        assert!(moved_t1);
        assert!(
            cv_after_1 < cv_before_1,
            "cv1 {cv_before_1} -> {cv_after_1}"
        );

        // Component 2 must remain bit-for-bit untouched while component 1 is accepted.
        assert_eq!(mesh.vertices()[t2], orig_t2);
        for (&u, &orig_p) in vertex_neighbors[t2].iter().zip(&orig_t2_ring) {
            assert_eq!(mesh.vertices()[u], orig_p);
        }
    }

    #[test]
    fn patch_eval_improves_accepts_adj_reduction_without_shape_regressions() {
        let before = PatchEvalResult {
            smooth_loss: 10.0,
            score: DualRepairScore {
                peak: 3.2,
                max_cv: 0.28,
                shape_loss: 0.0,
                ratio_warnings: 0,
                cv_warnings: 0,
            },
            max_adj_ratio: 2.04,
            adj_warnings: 2,
            angles_ok: true,
            adj_ok: true,
        };
        let improved_adj = PatchEvalResult {
            smooth_loss: 1.0,
            score: DualRepairScore {
                peak: 3.3,
                max_cv: 0.30,
                shape_loss: 0.2,
                ratio_warnings: 0,
                cv_warnings: 0,
            },
            max_adj_ratio: 1.98,
            adj_warnings: 0,
            angles_ok: true,
            adj_ok: true,
        };
        assert!(patch_eval_improves(&improved_adj, &before, 4.0, 0.35));

        let worse_cv_warn = PatchEvalResult {
            score: DualRepairScore {
                cv_warnings: 1,
                max_cv: 0.36,
                ..improved_adj.score
            },
            ..improved_adj
        };
        assert!(!patch_eval_improves(&worse_cv_warn, &before, 4.0, 0.35));

        let worse_adj_warn = PatchEvalResult {
            adj_warnings: 3,
            max_adj_ratio: 2.06,
            ..improved_adj
        };
        assert!(!patch_eval_improves(&worse_adj_warn, &before, 4.0, 0.35));
    }

    #[test]
    fn collect_warnings_with_adj_seeds_adj_outlier_without_shape_warnings() {
        let mut grid = MotherGrid::generate(16).unwrap();
        let mut topo = build_test_topology(&grid.mesh);
        let site = grid
            .mesh
            .active_vertex_slots()
            .find(|&v| topo.vertex_neighbors[v].len() == 6)
            .unwrap();
        let site_nbrs = topo.vertex_neighbors[site].clone();
        // Contract `site`'s 6 neighbors radially toward `site` (scale 0.40x) so `site` stays
        // nearly regular (zero shape warnings) while its area drops ~6x relative to neighbors,
        // yielding sqrt(area_nb / area_site) > 2.0.
        let center = grid.mesh.vertices()[site];
        for &nb in &site_nbrs {
            let p = grid.mesh.vertices()[nb];
            let pulled = normalized_point(add_points(
                center,
                scale_point(add_points(p, scale_point(center, -1.0)), 0.40),
            ))
            .unwrap();
            grid.mesh.move_vertex(nb, pulled);
        }
        topo = build_test_topology(&grid.mesh);
        let edge_sites = BTreeSet::new();
        let cache = DualMeshCache::build(&grid.mesh, &topo.site_seed, &edge_sites).unwrap();
        let scan_sites: BTreeSet<usize> = std::iter::once(site).collect();

        // Check whether shape-only warnings are empty for this radial dilation, and
        // verify collect_warnings_with_adj flags the resulting adj_ratio > 2.0 sites.
        let shape_only =
            collect_warnings_cached(grid.mesh.vertices(), &cache, &scan_sites, 4.0, 0.35);
        assert!(
            shape_only.is_empty(),
            "expected symmetric expansion to have zero shape warnings, got {shape_only:?}"
        );
        let with_adj = collect_warnings_with_adj(
            grid.mesh.vertices(),
            &cache,
            &scan_sites,
            &topo.vertex_neighbors,
            &edge_sites,
            4.0,
            0.35,
            2.0,
        );
        assert!(!with_adj.is_empty());
        assert!(with_adj.iter().any(|&(_, _, _, wsite)| wsite == site));
    }

    #[test]
    fn phase4_cluster_escalation_preserves_certification_and_reduces_cv() {
        let mut grid = MotherGrid::generate(8).unwrap();
        let topo = build_test_topology(&grid.mesh);
        let s1 = grid
            .mesh
            .active_vertex_slots()
            .find(|&v| topo.vertex_neighbors[v].len() == 6)
            .unwrap();
        let s2 = topo.vertex_neighbors[s1]
            .iter()
            .copied()
            .find(|&nb| topo.vertex_neighbors[nb].len() == 6)
            .unwrap();

        let contract = AngleContractId::DomainQuality38To82V1;
        let window = AngleContract::for_id(contract).internal;
        let thresholds = QualityThresholds::default();

        // Stretch `s1` and `s2` asymmetrically within angle bounds to create a small cluster
        // of shape warnings, freeze their outer neighborhoods so Phase 4 cluster unfreeze runs.
        for &s in &[s1, s2] {
            let nbs: Vec<usize> = topo.vertex_neighbors[s].clone();
            let nb = nbs[0];
            let scale = local_vertex_edge_scale(&grid.mesh, nb, &topo.vertex_faces[nb]).unwrap();
            let dir = add_points(
                grid.mesh.vertices()[s],
                scale_point(grid.mesh.vertices()[nb], -1.0),
            );
            let dir_len = magnitude(dir);
            let shifted = exponential_map(
                grid.mesh.vertices()[nb],
                scale_point(dir, (0.28 * scale) / dir_len),
            )
            .unwrap();
            grid.mesh.move_vertex(nb, shifted);
        }

        let cv_before = dual_edge_metrics(
            &grid
                .mesh
                .voronoi_cell_from(s1, topo.site_seed[s1].unwrap())
                .unwrap(),
        )
        .unwrap()
        .1
        .max(
            dual_edge_metrics(
                &grid
                    .mesh
                    .voronoi_cell_from(s2, topo.site_seed[s2].unwrap())
                    .unwrap(),
            )
            .unwrap()
            .1,
        );
        assert!(cv_before > 0.25);

        let edge_sites = BTreeSet::new();
        let fixed_sites: BTreeSet<usize> = grid
            .mesh
            .active_vertex_slots()
            .filter(|&v| v != s1 && v != s2)
            .collect();
        let mut certify = |candidate: &MeshState, changed_faces: &[usize]| -> Result<(), String> {
            let Some((min_deg, max_deg)) = angle_range(candidate, changed_faces.iter().copied())
            else {
                return Err("invalid triangle".into());
            };
            if min_deg < window.minimum_degrees || max_deg > window.maximum_degrees {
                return Err(format!("angle out of window: [{min_deg}, {max_deg}]"));
            }
            Ok(())
        };

        let accepted = repair_dual_edges_whole_mesh(
            &mut grid.mesh,
            &edge_sites,
            &fixed_sites,
            contract,
            &thresholds,
            false,
            &mut certify,
        );
        assert!(accepted >= 1);

        let all_faces: Vec<usize> = grid.mesh.active_triangle_slots().collect();
        let (min_deg, max_deg) = angle_range(&grid.mesh, all_faces).unwrap();
        assert!(min_deg >= window.minimum_degrees);
        assert!(max_deg <= window.maximum_degrees);
        for &s in &[s1, s2] {
            let (_, cv_after) = dual_edge_metrics(
                &grid
                    .mesh
                    .voronoi_cell_from(s, topo.site_seed[s].unwrap())
                    .unwrap(),
            )
            .unwrap();
            assert!(cv_after <= thresholds.cell_edge_cv_warn);
        }
    }

    #[test]
    fn cached_gs_sweep_matches_reference_bit_for_bit() {
        let mut ref_grid = MotherGrid::generate(6).unwrap();
        let topo = build_test_topology(&ref_grid.mesh);
        let contract = AngleContractId::DomainQuality38To82V1;
        let thresholds = QualityThresholds::default();
        let target = create_cv_warning_target(
            &mut ref_grid.mesh,
            &topo.site_seed,
            &topo.vertex_faces,
            &topo.vertex_neighbors,
            contract,
            &thresholds,
        );
        let mut cached_grid = ref_grid.clone();

        let edge_sites = BTreeSet::new();
        let mut active_set = BTreeSet::new();
        active_set.insert(target);
        for _ in 0..3 {
            let cur: Vec<usize> = active_set.iter().copied().collect();
            for u in cur {
                for &nb in &topo.vertex_neighbors[u] {
                    if !topo.vertex_faces[nb].is_empty() {
                        active_set.insert(nb);
                    }
                }
            }
        }
        let movable: Vec<usize> = active_set.into_iter().collect();
        let mut is_edge = vec![false; ref_grid.mesh.vertices().len()];
        for &e in &edge_sites {
            if e < is_edge.len() {
                is_edge[e] = true;
            }
        }
        let vertex_seeds: Vec<Vec<(usize, usize)>> = movable
            .iter()
            .map(|&site| {
                let mut cell_sites = BTreeSet::new();
                for &face in &topo.vertex_faces[site] {
                    for other in ref_grid.mesh.triangles()[face] {
                        if !is_edge[other] {
                            cell_sites.insert(other);
                        }
                    }
                }
                cell_sites
                    .into_iter()
                    .filter_map(|other| topo.site_seed[other].map(|seed| (other, seed)))
                    .collect()
            })
            .collect();
        let initial_positions = ref_grid.mesh.vertices().to_vec();
        let initial_scales: Vec<f64> = (0..ref_grid.mesh.vertices().len())
            .map(|u| {
                local_vertex_edge_scale(&ref_grid.mesh, u, &topo.vertex_faces[u]).unwrap_or(0.0)
            })
            .collect();
        let adj_limit = effective_adj_ratio_limit(Some(1.0), &thresholds);

        let cache = DualMeshCache::build(&cached_grid.mesh, &topo.site_seed, &edge_sites).unwrap();
        let mut gs_state = GsDualState::build(
            cached_grid.mesh.vertices(),
            &cache,
            &movable,
            &topo.vertex_faces,
            &vertex_seeds,
            &topo.vertex_neighbors,
            &topo.site_seed,
            &is_edge,
        );

        let mut total_ref = 0usize;
        let mut total_cached = 0usize;
        for _ in 0..5 {
            let ref_moves = run_dual_gs_sweep(
                &mut ref_grid.mesh,
                &movable,
                &topo.vertex_faces,
                &vertex_seeds,
                &topo.vertex_neighbors,
                &topo.site_seed,
                &edge_sites,
                adj_limit,
                &initial_positions,
                &initial_scales,
                0.45,
                contract,
                &thresholds,
                None,
            );
            let cached_moves = run_dual_gs_sweep_cached(
                &mut cached_grid.mesh,
                &cache,
                &mut gs_state,
                &movable,
                &topo.vertex_faces,
                &initial_positions,
                &initial_scales,
                0.45,
                contract,
                &thresholds,
                None,
            );
            assert_eq!(cached_moves, ref_moves);
            total_ref += ref_moves;
            total_cached += cached_moves;
            if ref_moves == 0 {
                break;
            }
        }
        assert!(total_ref > 0 && total_ref == total_cached);
        for (a, b) in ref_grid
            .mesh
            .vertices()
            .iter()
            .zip(cached_grid.mesh.vertices().iter())
        {
            assert_eq!(a.x.to_bits(), b.x.to_bits());
            assert_eq!(a.y.to_bits(), b.y.to_bits());
            assert_eq!(a.z.to_bits(), b.z.to_bits());
        }
    }

    #[test]
    fn parallel_eval_state_matches_sequential_bit_for_bit() {
        let mut grid = MotherGrid::generate(6).unwrap();
        let topo = build_test_topology(&grid.mesh);
        let contract = AngleContractId::DomainQuality38To82V1;
        let thresholds = QualityThresholds::default();
        let target = create_cv_warning_target(
            &mut grid.mesh,
            &topo.site_seed,
            &topo.vertex_faces,
            &topo.vertex_neighbors,
            contract,
            &thresholds,
        );

        let edge_sites = BTreeSet::new();
        let mut mov_set = BTreeSet::new();
        mov_set.insert(target);
        for _ in 0..2 {
            let cur: Vec<usize> = mov_set.iter().copied().collect();
            for u in cur {
                for &nb in &topo.vertex_neighbors[u] {
                    if !topo.vertex_faces[nb].is_empty() {
                        mov_set.insert(nb);
                    }
                }
            }
        }
        let mov: Vec<usize> = mov_set.into_iter().collect();
        let aff_faces = collect_changed_faces(&mov, &topo.vertex_faces);
        let aff_seeds = collect_changed_seeds(&grid.mesh, &aff_faces, &topo.site_seed, &edge_sites);
        let cache = DualMeshCache::build(&grid.mesh, &topo.site_seed, &edge_sites).unwrap();
        let eval_ctx = DualPatchEvaluator::new(
            &grid.mesh,
            &cache,
            &mov,
            &aff_faces,
            &aff_seeds,
            &topo.vertex_faces,
            &topo.vertex_neighbors,
            1.99,
            contract,
            &thresholds,
            DualLossMode::Minimax,
        )
        .unwrap();

        let mut seq_scratch = DualPatchScratch::default();
        seq_scratch.prepare_patch(
            &grid.mesh,
            &eval_ctx.patch_verts,
            eval_ctx.cc_tris_local.len(),
            eval_ctx.area_site_count(),
        );
        let mut par_scratch = DualPatchScratch::default();
        par_scratch.prepare_patch(
            &grid.mesh,
            &eval_ctx.patch_verts,
            eval_ctx.cc_tris_local.len(),
            eval_ctx.area_site_count(),
        );

        let seq_res = eval_ctx
            .eval_state_with_parallel_threshold(
                &seq_scratch.cur_verts,
                &mut seq_scratch.cur_face_cc,
                &mut seq_scratch.cur_cell_areas,
                usize::MAX,
            )
            .unwrap();
        let par_res = eval_ctx
            .eval_state_with_parallel_threshold(
                &par_scratch.cur_verts,
                &mut par_scratch.cur_face_cc,
                &mut par_scratch.cur_cell_areas,
                1,
            )
            .unwrap();

        assert_eq!(seq_res.smooth_loss.to_bits(), par_res.smooth_loss.to_bits());
        assert_eq!(seq_res.score.peak.to_bits(), par_res.score.peak.to_bits());
        assert_eq!(
            seq_res.score.max_cv.to_bits(),
            par_res.score.max_cv.to_bits()
        );
        assert_eq!(
            seq_res.score.shape_loss.to_bits(),
            par_res.score.shape_loss.to_bits()
        );
        assert_eq!(seq_res.score.ratio_warnings, par_res.score.ratio_warnings);
        assert_eq!(seq_res.score.cv_warnings, par_res.score.cv_warnings);
        assert_eq!(
            seq_res.max_adj_ratio.to_bits(),
            par_res.max_adj_ratio.to_bits()
        );
        assert_eq!(seq_res.adj_warnings, par_res.adj_warnings);
        assert_eq!(seq_res.angles_ok, par_res.angles_ok);
        assert_eq!(seq_res.adj_ok, par_res.adj_ok);
        for (a, b) in seq_scratch
            .cur_face_cc
            .iter()
            .zip(par_scratch.cur_face_cc.iter())
        {
            assert_eq!(a.x.to_bits(), b.x.to_bits());
            assert_eq!(a.y.to_bits(), b.y.to_bits());
            assert_eq!(a.z.to_bits(), b.z.to_bits());
        }
        for (a, b) in seq_scratch
            .cur_cell_areas
            .iter()
            .zip(par_scratch.cur_cell_areas.iter())
        {
            assert_eq!(a.to_bits(), b.to_bits());
        }
    }

    #[test]
    fn relax_transition_zones_preserves_angle_window_and_rolls_back_on_cert_reject() {
        let mut grid = MotherGrid::generate(8).unwrap();
        let topo = build_test_topology(&grid.mesh);
        let contract = AngleContractId::DomainQuality38To82V1;
        let (lo_guard, hi_guard) = relax_angle_guards(contract);
        let n_verts = grid.mesh.vertices().len();
        let mut levels = vec![Some(1usize); n_verts];
        let edge_sites = BTreeSet::new();
        let fixed_sites = BTreeSet::new();

        // Perturb one interior vertex and mark a mixed-level seam so the transition band activates.
        let target = grid
            .mesh
            .active_vertex_slots()
            .find(|&v| topo.vertex_neighbors[v].len() == 6)
            .unwrap();
        levels[target] = Some(2);
        let orig = grid.mesh.vertices()[target];
        let nb0 = grid.mesh.vertices()[topo.vertex_neighbors[target][0]];
        let shifted =
            normalized_point(add_points(scale_point(orig, 0.85), scale_point(nb0, 0.15))).unwrap();
        grid.mesh.move_vertex(target, shifted);
        let before = grid.mesh.vertices().to_vec();

        // First: rejecting certifier must roll back every vertex bit-for-bit.
        let mut reject_all = |_cand: &MeshState, _faces: &[usize]| -> Result<(), String> {
            Err("reject all".into())
        };
        let mut rejected_mesh = grid.mesh.clone();
        let _ = relax_transition_zones_whole_mesh(
            &mut rejected_mesh,
            &edge_sites,
            &fixed_sites,
            &levels,
            contract,
            1,
            10,
            5,
            false,
            1.0,
            false,
            &mut reject_all,
        );
        for (a, b) in rejected_mesh.vertices().iter().zip(&before) {
            assert_eq!(a.x.to_bits(), b.x.to_bits());
            assert_eq!(a.y.to_bits(), b.y.to_bits());
            assert_eq!(a.z.to_bits(), b.z.to_bits());
        }

        // Second: accepting certifier preserves angle guard strictly and reduces perturbation.
        let mut accept_all = |_cand: &MeshState, _faces: &[usize]| -> Result<(), String> { Ok(()) };
        let (moves, _flips) = relax_transition_zones_whole_mesh(
            &mut grid.mesh,
            &edge_sites,
            &fixed_sites,
            &levels,
            contract,
            1,
            15,
            8,
            false,
            1.0,
            false,
            &mut accept_all,
        );
        assert!(moves > 0);
        let all_faces: Vec<usize> = grid.mesh.active_triangle_slots().collect();
        let (mn, mx) = angle_range(&grid.mesh, all_faces).unwrap();
        assert!(
            mn >= lo_guard && mx <= hi_guard,
            "angles [{mn}, {mx}] outside [{lo_guard}, {hi_guard}]"
        );
        let dist_before = arc_length_unit_sphere(shifted, orig);
        let dist_after = arc_length_unit_sphere(grid.mesh.vertices()[target], orig);
        assert!(
            dist_after < dist_before,
            "expected perturbed site to relax back toward orig: {dist_before} -> {dist_after}"
        );
    }

    #[test]
    fn polish_cvt_strict_reduces_centroid_offset_without_worsening_shape() {
        let mut grid = MotherGrid::generate(8).unwrap();
        let topo = build_test_topology(&grid.mesh);
        let contract = AngleContractId::DomainQuality38To82V1;
        let thresholds = QualityThresholds::default();
        let target = grid
            .mesh
            .active_vertex_slots()
            .find(|&v| topo.vertex_neighbors[v].len() == 6)
            .unwrap();
        let orig = grid.mesh.vertices()[target];
        let nb0 = grid.mesh.vertices()[topo.vertex_neighbors[target][0]];
        let shifted =
            normalized_point(add_points(scale_point(orig, 0.88), scale_point(nb0, 0.12))).unwrap();
        grid.mesh.move_vertex(target, shifted);

        let edge_sites = BTreeSet::new();
        let fixed_sites = BTreeSet::new();
        let mut levels = vec![Some(1usize); grid.mesh.vertices().len()];
        levels[target] = Some(2);
        let before_sum = dual_quality_summary(&grid.mesh, &edge_sites, &thresholds).unwrap();
        let cell_before = grid
            .mesh
            .voronoi_cell_from(target, topo.site_seed[target].unwrap())
            .unwrap();
        let cen_before = spherical_voronoi_centroid(shifted, &cell_before.corners).unwrap();
        let off_before = arc_length_unit_sphere(shifted, cen_before);

        let mut accept_all = |_cand: &MeshState, _faces: &[usize]| -> Result<(), String> { Ok(()) };
        let moves = polish_cvt_strict_whole_mesh(
            &mut grid.mesh,
            &edge_sites,
            &fixed_sites,
            &levels,
            contract,
            &thresholds,
            before_sum.max_adj.max(1.5),
            false,
            &mut accept_all,
        );
        assert!(moves > 0);
        let after_sum = dual_quality_summary(&grid.mesh, &edge_sites, &thresholds).unwrap();
        assert_eq!(after_sum.ratio_warnings, 0);
        assert_eq!(after_sum.cv_warnings, 0);
        assert!(after_sum.max_adj <= before_sum.max_adj.max(1.5));
        let p_after = grid.mesh.vertices()[target];
        let cell_after = grid
            .mesh
            .voronoi_cell_from(target, topo.site_seed[target].unwrap())
            .unwrap();
        let cen_after = spherical_voronoi_centroid(p_after, &cell_after.corners).unwrap();
        let off_after = arc_length_unit_sphere(p_after, cen_after);
        assert!(
            off_after < off_before,
            "expected CVT offset to decrease: {off_before} -> {off_after}"
        );
    }
}
