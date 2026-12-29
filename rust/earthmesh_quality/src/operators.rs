//! Model-agnostic discrete spherical operator accuracy metrics.
//!
//! These metrics depend solely on spherical primal-dual geometry and evaluate
//! discretization accuracy relevant to MPAS/CoLM (dual Voronoi), ICON/FVCOM
//! (primal triangle), and C-grid edge-duality operators simultaneously.

use std::collections::HashMap;

use earthmesh_geometry::Point;

use crate::{QualityMeshInput, Stat5, Stat5Accumulator};

#[derive(Clone, Copy, Debug)]
struct Vec3 {
    x: f64,
    y: f64,
    z: f64,
}

impl Vec3 {
    #[inline]
    fn new(x: f64, y: f64, z: f64) -> Self {
        Self { x, y, z }
    }

    #[inline]
    fn zero() -> Self {
        Self::new(0.0, 0.0, 0.0)
    }

    #[inline]
    fn from_point(p: Point) -> Option<Self> {
        if !p.x.is_finite() || !p.y.is_finite() || !(-90.0..=90.0).contains(&p.y) {
            return None;
        }
        let lon = p.x.to_radians();
        let lat = p.y.to_radians();
        let clat = lat.cos();
        Some(Self::new(clat * lon.cos(), clat * lon.sin(), lat.sin()))
    }

    #[inline]
    fn add(self, o: Self) -> Self {
        Self::new(self.x + o.x, self.y + o.y, self.z + o.z)
    }

    #[inline]
    fn sub(self, o: Self) -> Self {
        Self::new(self.x - o.x, self.y - o.y, self.z - o.z)
    }

    #[inline]
    fn scale(self, s: f64) -> Self {
        Self::new(self.x * s, self.y * s, self.z * s)
    }

    #[inline]
    fn dot(self, o: Self) -> f64 {
        self.x * o.x + self.y * o.y + self.z * o.z
    }

    #[inline]
    fn cross(self, o: Self) -> Self {
        Self::new(
            self.y * o.z - self.z * o.y,
            self.z * o.x - self.x * o.z,
            self.x * o.y - self.y * o.x,
        )
    }

    #[inline]
    fn norm(self) -> f64 {
        self.dot(self).sqrt()
    }

    #[inline]
    fn normalize(self) -> Option<Self> {
        let n = self.norm();
        (n.is_finite() && n > 1.0e-15).then(|| self.scale(1.0 / n))
    }

    #[inline]
    fn arc_len(self, o: Self) -> f64 {
        2.0 * (0.5 * self.sub(o).norm()).clamp(0.0, 1.0).asin()
    }
}

#[inline]
fn signed_spherical_tri_area(a: Vec3, b: Vec3, c: Vec3) -> f64 {
    let num = a.dot(b.cross(c));
    let den = 1.0 + a.dot(b) + b.dot(c) + c.dot(a);
    2.0 * num.atan2(den)
}

fn spherical_circumcenter(a: Vec3, b: Vec3, c: Vec3) -> Option<Vec3> {
    let raw = b.sub(a).cross(c.sub(a));
    let s = raw.dot(a.add(b).add(c));
    let oriented = if s < 0.0 { raw.scale(-1.0) } else { raw };
    oriented.normalize()
}

fn cell_area_and_centroid(pts: &[Vec3]) -> Option<(f64, Vec3)> {
    let n = pts.len();
    if n < 3 {
        return None;
    }
    let mut seed = Vec3::zero();
    for &p in pts {
        seed = seed.add(p);
    }
    let p0 = seed.normalize()?;
    let mut signed_area = 0.0_f64;
    let mut num = Vec3::zero();
    for k in 0..n {
        let va = pts[k];
        let vb = pts[(k + 1) % n];
        let at = signed_spherical_tri_area(p0, va, vb);
        if !at.is_finite() {
            continue;
        }
        signed_area += at;
        num = num.add(p0.add(va).add(vb).scale(at / 3.0));
    }
    let area = signed_area.abs();
    if !area.is_finite() || area <= 0.0 {
        return None;
    }
    let centroid = num.scale(1.0 / signed_area).normalize()?;
    Some((area, centroid))
}

/// Cross-model discrete operator accuracy diagnostics on the unit sphere.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct UniversalOperatorMetrics {
    pub interior_cell_count: usize,
    pub interior_edge_count: usize,
    /// Heikes-Randall midpoint skewness `dist(primal_mid, dual_mid) / dv`.
    pub edge_midpoint_skewness: Stat5,
    /// Spherical circumcenter-to-barycenter offset divided by `sqrt(area)` (triangles only).
    pub circumcenter_barycenter_offset: Stat5,
    /// Declared cell-center to spherical area-centroid offset divided by `sqrt(area)`.
    pub centroid_offset: Stat5,
    /// Relative L2 error of the discrete FV spherical Laplacian on `Y_2^2 = x^2 - y^2`.
    pub harmonic_laplacian_y22_l2: f64,
    /// Relative L_inf error of the discrete FV spherical Laplacian on `Y_2^2 = x^2 - y^2`.
    pub harmonic_laplacian_y22_linf: f64,
}

/// Compute cross-model discrete spherical operator metrics for `input`.
///
/// For `cell_view == "tri"`, cells lacking an explicit `center` default to their
/// spherical circumcenter (matching ICON/FVCOM finite-volume node placement).
/// For other views, cells lacking an explicit `center` default to their spherical
/// area centroid.
pub fn compute_universal_operator_metrics(
    input: &QualityMeshInput,
    cell_view: &str,
) -> UniversalOperatorMetrics {
    let unit_verts: Vec<Option<Vec3>> = input
        .vertices
        .iter()
        .copied()
        .map(Vec3::from_point)
        .collect();
    let n_cells = input.cells.len();
    let is_tri_view = cell_view.eq_ignore_ascii_case("tri");

    let mut cell_node: Vec<Option<Vec3>> = vec![None; n_cells];
    let mut cell_area: Vec<f64> = vec![0.0_f64; n_cells];
    let mut cell_edge_total: Vec<usize> = vec![0usize; n_cells];
    let mut cell_edge_shared: Vec<usize> = vec![0usize; n_cells];

    let mut cc_bary_acc = Stat5Accumulator::default();
    let mut cvt_acc = Stat5Accumulator::default();

    let mut edge_map: HashMap<(usize, usize), (usize, Option<usize>)> = HashMap::new();
    let mut pts_buf = Vec::with_capacity(16);

    for (ci, cell) in input.cells.iter().enumerate() {
        let m = cell.vertices.len();
        if m < 3 {
            continue;
        }
        pts_buf.clear();
        let mut valid = true;
        for &vi in &cell.vertices {
            match unit_verts.get(vi).copied().flatten() {
                Some(v) => pts_buf.push(v),
                None => {
                    valid = false;
                    break;
                }
            }
        }
        if !valid {
            continue;
        }
        let Some((area, centroid)) = cell_area_and_centroid(&pts_buf) else {
            continue;
        };
        let sqrt_a = area.sqrt();
        if !sqrt_a.is_finite() || sqrt_a <= 0.0 {
            continue;
        }
        cell_area[ci] = area;

        let tri_cc = if m == 3 {
            let cc = spherical_circumcenter(pts_buf[0], pts_buf[1], pts_buf[2]);
            if let (Some(c), Some(bary)) =
                (cc, pts_buf[0].add(pts_buf[1]).add(pts_buf[2]).normalize())
            {
                let off = c.arc_len(bary) / sqrt_a;
                if off.is_finite() {
                    cc_bary_acc.push(off);
                }
            }
            cc
        } else {
            None
        };

        let declared = cell.center.and_then(Vec3::from_point);
        if let Some(dc) = declared {
            let off = dc.arc_len(centroid) / sqrt_a;
            if off.is_finite() {
                cvt_acc.push(off);
            }
        }

        let node = if let Some(dc) = declared {
            dc
        } else if is_tri_view {
            tri_cc.unwrap_or(centroid)
        } else {
            centroid
        };
        cell_node[ci] = Some(node);
        cell_edge_total[ci] = m;

        for k in 0..m {
            let u = cell.vertices[k];
            let v = cell.vertices[(k + 1) % m];
            let key = (u.min(v), u.max(v));
            edge_map
                .entry(key)
                .and_modify(|slot| {
                    if slot.1.is_none() {
                        slot.1 = Some(ci);
                    }
                })
                .or_insert((ci, None));
        }
    }

    let mut hr_acc = Stat5Accumulator::default();
    let mut lap_num = vec![0.0_f64; n_cells];
    let mut interior_edge_count = 0usize;
    let f_val = |p: Vec3| p.x * p.x - p.y * p.y;

    for (&(u, v), &(c0, c1_opt)) in &edge_map {
        let Some(c1) = c1_opt else {
            continue;
        };
        let (Some(pa), Some(pb), Some(va), Some(vb)) =
            (cell_node[c0], cell_node[c1], unit_verts[u], unit_verts[v])
        else {
            continue;
        };
        let dc = pa.arc_len(pb);
        let dv = va.arc_len(vb);
        if !dc.is_finite() || dc <= 1.0e-15 || !dv.is_finite() || dv <= 1.0e-15 {
            continue;
        }
        cell_edge_shared[c0] += 1;
        cell_edge_shared[c1] += 1;
        interior_edge_count += 1;

        if let (Some(e_mid), Some(v_mid)) = (pa.add(pb).normalize(), va.add(vb).normalize()) {
            let skew = e_mid.arc_len(v_mid) / dv;
            if skew.is_finite() {
                hr_acc.push(skew);
            }
        }

        let flux = (dv / dc) * (f_val(pb) - f_val(pa));
        if flux.is_finite() {
            lap_num[c0] += flux;
            lap_num[c1] -= flux;
        }
    }

    let mut interior_cell_count = 0usize;
    let mut err_sq_sum = 0.0_f64;
    let mut ex_sq_sum = 0.0_f64;
    let mut err_max = 0.0_f64;
    let mut ex_max = 0.0_f64;

    for ci in 0..n_cells {
        if cell_edge_total[ci] == 0 || cell_edge_shared[ci] != cell_edge_total[ci] {
            continue;
        }
        let Some(p) = cell_node[ci] else {
            continue;
        };
        let a = cell_area[ci];
        if a <= 0.0 {
            continue;
        }
        let exact = -6.0 * f_val(p);
        let approx = lap_num[ci] / a;
        let err = (approx - exact).abs();
        if !err.is_finite() {
            continue;
        }
        interior_cell_count += 1;
        err_sq_sum += a * err * err;
        ex_sq_sum += a * exact * exact;
        err_max = err_max.max(err);
        ex_max = ex_max.max(exact.abs());
    }

    let (lap_l2, lap_linf) = if interior_cell_count > 0 && ex_sq_sum > 0.0 && ex_max > 0.0 {
        (err_sq_sum.sqrt() / ex_sq_sum.sqrt(), err_max / ex_max)
    } else {
        (f64::NAN, f64::NAN)
    };

    UniversalOperatorMetrics {
        interior_cell_count,
        interior_edge_count,
        edge_midpoint_skewness: hr_acc.finish_or_nan(),
        circumcenter_barycenter_offset: cc_bary_acc.finish_or_nan(),
        centroid_offset: cvt_acc.finish_or_nan(),
        harmonic_laplacian_y22_l2: lap_l2,
        harmonic_laplacian_y22_linf: lap_linf,
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{io, QualityCell, QualityThresholds};

    fn regular_octahedron_tri_mesh(perturb_north: bool) -> QualityMeshInput {
        let mut verts = vec![
            Point::new(0.0, 0.0),
            Point::new(90.0, 0.0),
            Point::new(180.0, 0.0),
            Point::new(-90.0, 0.0),
            Point::new(0.0, 90.0),
            Point::new(0.0, -90.0),
        ];
        if perturb_north {
            verts[4] = Point::new(12.0, 78.0);
        }
        let tris = [
            [0, 1, 4],
            [1, 2, 4],
            [2, 3, 4],
            [3, 0, 4],
            [1, 0, 5],
            [2, 1, 5],
            [3, 2, 5],
            [0, 3, 5],
        ];
        let cells = tris
            .iter()
            .map(|t| QualityCell {
                vertices: t.to_vec(),
                refine_level: Some(0),
                neighbors: Vec::new(),
                center: None,
            })
            .collect();
        QualityMeshInput {
            vertices: verts,
            cells,
        }
    }

    #[test]
    fn universal_operator_metrics_detect_perturbation_and_serialize_json() {
        let regular = regular_octahedron_tri_mesh(false);
        let skewed = regular_octahedron_tri_mesh(true);
        let op_reg = compute_universal_operator_metrics(&regular, "tri");
        let op_skw = compute_universal_operator_metrics(&skewed, "tri");
        assert_eq!(op_reg.interior_cell_count, 8);
        assert_eq!(op_reg.interior_edge_count, 12);
        assert!(op_reg.edge_midpoint_skewness.max < 1.0e-12);
        assert!(op_reg.circumcenter_barycenter_offset.max < 1.0e-12);
        assert!(
            op_skw.edge_midpoint_skewness.max > op_reg.edge_midpoint_skewness.max + 0.05,
            "expected skewed mesh HR_skew > regular: {} vs {}",
            op_skw.edge_midpoint_skewness.max,
            op_reg.edge_midpoint_skewness.max
        );
        assert!(op_reg.harmonic_laplacian_y22_l2.is_finite());
        assert!(op_reg.harmonic_laplacian_y22_linf.is_finite());

        let report = crate::compute(&regular, &QualityThresholds::default());
        let json = io::to_summary_json(&report);
        assert!(json.contains("\"operators\""));
        assert!(json.contains("\"edge_midpoint_skewness\""));
        assert!(json.contains("\"harmonic_laplacian_y22_linf\""));
        let md = io::to_report_md(&report);
        assert!(md.contains("Discrete Operator Accuracy (Cross-Model)"));
    }

    #[test]
    fn universal_operator_metrics_computes_cvt_offset_when_center_supplied() {
        let mut mesh = regular_octahedron_tri_mesh(false);
        mesh.cells[0].center = Some(Point::new(45.0, 35.264389682754654));
        mesh.cells[1].center = Some(Point::new(150.0, 40.0));
        let ops = compute_universal_operator_metrics(&mesh, "hex");
        assert!(ops.centroid_offset.max > 0.01);
        assert!(ops.centroid_offset.min < 1.0e-3);
    }
}
