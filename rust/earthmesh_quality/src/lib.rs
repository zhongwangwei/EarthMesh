//! Mesh quality metrics + reports for EarthMesh v3 (MVP).
//!
//! Computes geometry / topology / refinement-transition metrics from a light,
//! engine-agnostic [`QualityMeshInput`] (so this crate stays free of the heavy
//! `netcdf`-linked crates and is unit-testable). Callers (CLI/GUI/mesh) build the
//! input from their own mesh representation. Output writers live in [`io`].
//!
//! Cell areas and edge lengths are spherical km²/km metrics via
//! `earthmesh_geometry`; overlay/fraction internals still carry their own planar
//! caveats. The public API is kept self-contained so it can graduate into its own
//! `earthmesh_quality` deliverable without churn (it already is one crate).

use earthmesh_geometry::{
    haversine_km, haversine_km_from_rad_cos, try_spherical_polygon_area,
    try_spherical_polygon_area_from_units, Point, SphericalArea, SphericalPolygonError,
    SphericalWinding, EARTH_RADIUS_KM,
};
use rayon::prelude::*;
use std::sync::atomic::{AtomicU8, Ordering};
use std::time::Instant;

const CFLAG_HAS_OTHER_CELL: u8 = 1 << 0;
const CFLAG_SELF_EDGE: u8 = 1 << 1;
const CFLAG_HAS_DERIVED_NB: u8 = 1 << 2;
const CFLAG_NOT_ISOLATED_REFINED: u8 = 1 << 3;

#[inline]
fn set_cflag(cell_flags: &[AtomicU8], ci: usize, bits: u8) {
    if (cell_flags[ci].load(Ordering::Relaxed) & bits) != bits {
        cell_flags[ci].fetch_or(bits, Ordering::Relaxed);
    }
}

pub mod coupling;
pub mod domain;
pub mod io;
pub mod operators;
pub mod topology;

/// Pass / warn / fail level for one gate or the whole report.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum QualityLevel {
    #[default]
    Pass,
    Warn,
    Fail,
}

impl QualityLevel {
    pub fn as_str(&self) -> &'static str {
        match self {
            QualityLevel::Pass => "pass",
            QualityLevel::Warn => "warn",
            QualityLevel::Fail => "fail",
        }
    }
    fn worse(self, other: QualityLevel) -> QualityLevel {
        use QualityLevel::*;
        match (self, other) {
            (Fail, _) | (_, Fail) => Fail,
            (Warn, _) | (_, Warn) => Warn,
            _ => Pass,
        }
    }

    pub fn is_worse_than(self, other: QualityLevel) -> bool {
        quality_level_rank(self) > quality_level_rank(other)
    }
}

fn quality_level_rank(level: QualityLevel) -> u8 {
    match level {
        QualityLevel::Pass => 0,
        QualityLevel::Warn => 1,
        QualityLevel::Fail => 2,
    }
}

/// Direction in which a guarded quality metric improves.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum QualityMetricPreference {
    Lower,
    Higher,
}

impl QualityMetricPreference {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Lower => "lower",
            Self::Higher => "higher",
        }
    }
}

/// One guarded metric that makes an AutoRefine candidate unsafe to accept.
#[derive(Clone, Debug, PartialEq)]
pub struct QualityMetricRegression {
    pub metric: String,
    pub preference: QualityMetricPreference,
    pub baseline: f64,
    pub candidate: f64,
}

impl QualityMetricRegression {
    pub fn delta(&self) -> f64 {
        self.candidate - self.baseline
    }
}

/// min/max/mean/std/CV of a sample.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Stat5 {
    pub min: f64,
    pub max: f64,
    pub mean: f64,
    pub std: f64,
    pub cv: f64,
}

impl Stat5 {
    pub fn from_slice(values: &[f64]) -> Stat5 {
        if values.is_empty() {
            return Stat5::default();
        }
        let n = values.len() as f64;
        let mean = values.iter().sum::<f64>() / n;
        let var = values.iter().map(|v| (v - mean).powi(2)).sum::<f64>() / n;
        let std = var.sqrt();
        Stat5 {
            min: values.iter().cloned().fold(f64::INFINITY, f64::min),
            max: values.iter().cloned().fold(f64::NEG_INFINITY, f64::max),
            mean,
            std,
            cv: if mean.abs() > 0.0 {
                std / mean.abs()
            } else {
                0.0
            },
        }
    }
}

/// Online / parallel variance accumulator using Chan's merge formula.
#[derive(Clone, Copy, Debug, Default)]
struct Stat5Accumulator {
    count: usize,
    min: f64,
    max: f64,
    mean: f64,
    m2: f64,
}

impl Stat5Accumulator {
    #[inline]
    fn push(&mut self, value: f64) {
        if self.count == 0 {
            self.count = 1;
            self.min = value;
            self.max = value;
            self.mean = value;
            self.m2 = 0.0;
            return;
        }
        self.min = self.min.min(value);
        self.max = self.max.max(value);
        self.count += 1;
        let delta = value - self.mean;
        self.mean += delta / (self.count as f64);
        let delta2 = value - self.mean;
        self.m2 += delta * delta2;
    }

    #[inline]
    fn merge(&mut self, other: &Self) {
        if other.count == 0 {
            return;
        }
        if self.count == 0 {
            *self = *other;
            return;
        }
        let n_a = self.count as f64;
        let n_b = other.count as f64;
        let n_total = n_a + n_b;
        let delta = other.mean - self.mean;
        self.count += other.count;
        self.min = self.min.min(other.min);
        self.max = self.max.max(other.max);
        self.mean += delta * (n_b / n_total);
        self.m2 += other.m2 + delta * delta * (n_a * n_b / n_total);
    }

    fn finish(&self) -> Stat5 {
        if self.count == 0 {
            return Stat5::default();
        }
        let var = (self.m2 / (self.count as f64)).max(0.0);
        let std = var.sqrt();
        Stat5 {
            min: self.min,
            max: self.max,
            mean: self.mean,
            std,
            cv: if self.mean.abs() > 0.0 {
                std / self.mean.abs()
            } else {
                0.0
            },
        }
    }

    fn finish_or_nan(&self) -> Stat5 {
        if self.count == 0 {
            return Stat5 {
                min: f64::NAN,
                max: f64::NAN,
                mean: f64::NAN,
                std: f64::NAN,
                cv: f64::NAN,
            };
        }
        self.finish()
    }
}

/// One cell of the quality input mesh.
#[derive(Clone, Debug, Default)]
pub struct QualityCell {
    /// Indices into [`QualityMeshInput::vertices`], an open ring (no repeated closing vertex).
    pub vertices: Vec<usize>,
    /// Refinement level (base = lowest); enables refinement/transition metrics.
    pub refine_level: Option<u32>,
    /// Adjacent cell indices; enables neighbor-reciprocity / orphan / transition metrics.
    pub neighbors: Vec<usize>,
    /// Optional declared cell center (lon, lat) degrees; enables CVT centroid-offset
    /// and exact primal-dual operator diagnostics.
    pub center: Option<Point>,
}

/// Engine-agnostic mesh for quality analysis. `vertices` are (lon, lat) degrees.
#[derive(Clone, Debug, Default)]
pub struct QualityMeshInput {
    pub vertices: Vec<Point>,
    pub cells: Vec<QualityCell>,
}

/// Geometry metrics (spherical areas, great-circle edge lengths).
#[derive(Clone, Debug, Default)]
pub struct GeometryMetrics {
    pub cell_count: usize,
    pub vertex_count: usize,
    pub edge_count: usize,
    pub cell_area: Stat5,
    pub cell_area_ratio: f64,
    pub edge_length_km: Stat5,
    /// Per-cell edge-length CV; catches skew that a global edge statistic hides.
    pub cell_edge_length_cv: Stat5,
    pub min_angle_deg: f64,
    pub max_angle_deg: f64,
    /// Per-cell max deviation from the equal-angle spherical n-gon with the
    /// same spherical excess.
    pub angle_deviation_deg: Stat5,
    /// Local Euclidean compatibility metric; omitted for triangles with an edge
    /// longer than 15 degrees.
    pub triangle_eta: Stat5,
    /// Local Euclidean compatibility metric; omitted for triangles with an edge
    /// longer than 15 degrees.
    pub triangle_nsr: Stat5,
    pub aspect_ratio: Stat5,
    /// Exact spherical isoperimetric quotient `a(4π-a)/l²`.
    pub compactness: Stat5,
    /// Cells eligible for the local triangle eta/NSR compatibility metrics.
    pub local_shape_metric_sample_count: usize,
    /// Valid cells omitted from local eta/NSR because at least one great-circle
    /// edge spans more than 15 degrees. Exact spherical angles, compactness,
    /// area, and edge statistics remain available.
    pub local_shape_metric_excluded_cell_count: usize,
    pub zero_area_cell_count: usize,
    pub negative_area_cell_count: usize,
    /// Cells with a NaN/Inf vertex coordinate; excluded from all geometry stats.
    pub non_finite_cell_count: usize,
    pub self_intersection_count: usize,
    pub invalid_polygon_count: usize,
}

/// Topology + refinement-transition metrics.
#[derive(Clone, Debug, Default)]
pub struct TopologyMetrics {
    /// `used vertices - unique valid edges + valid cells`; informational because
    /// the expected value depends on global/regional boundaries and holes.
    pub euler_characteristic: isize,
    /// Caller-provided expectation, when the mesh domain topology is known.
    pub expected_euler_characteristic: Option<isize>,
    /// `1` when an explicit expectation differs from the measured value, else `0`.
    pub euler_characteristic_mismatch_count: usize,
    /// Number of cell components connected through shared edges.
    pub connected_component_count: usize,
    /// Vertices whose incident cells form more than one disconnected fan.
    pub non_manifold_vertex_fan_count: usize,
    pub invalid_vertex_index_count: usize,
    pub invalid_cell_index_count: usize,
    pub duplicate_edge_count: usize,
    pub dangling_edge_count: usize,
    /// Edges with exactly one incident cell; informational for regional meshes.
    pub boundary_edge_count: usize,
    /// Closed components in the graph formed by single-incidence edges.
    ///
    /// A closed global mesh has none. More than one means the domain has
    /// several separate rims -- an interior hole, or a piece the carve detached
    /// -- which the edge count alone cannot distinguish from one long coastline.
    pub boundary_loop_count: usize,
    /// Boundary vertices whose single-incidence edge degree is not two.
    ///
    /// A rim passes through each of its vertices once, so degree two is the
    /// only well-formed case. Anything else is a rim that branches or pinches,
    /// which downstream tools read as a broken boundary.
    pub boundary_vertex_degree_violation_count: usize,
    /// Shared edges traversed in the same direction by both incident cells.
    pub misoriented_shared_edge_count: usize,
    /// Closed cells whose declared neighbors do not match edge-derived neighbors.
    pub neighbor_degree_mismatch_count: usize,
    pub orphan_cell_count: usize,
    pub neighbor_reciprocity_failure_count: usize,
    pub abnormal_polygon_edge_count: usize,
    pub triangle_cell_count: usize,
    pub quadrilateral_cell_count: usize,
    pub pentagon_cell_count: usize,
    pub hexagon_cell_count: usize,
    pub heptagon_cell_count: usize,
    pub other_polygon_cell_count: usize,
    pub isolated_refined_cell_count: usize,
    pub max_adjacent_resolution_ratio: f64,
    pub transition_continuity_warning_count: usize,
}

/// One gate evaluation.
#[derive(Clone, Debug)]
pub struct GateResult {
    pub metric: String,
    pub value: f64,
    pub level: QualityLevel,
    pub detail: String,
}

/// Quality summary for cells sharing the same refinement level.
#[derive(Clone, Debug, Default)]
pub struct RefineLevelQualitySummary {
    pub refine_level: Option<u32>,
    pub cell_count: usize,
    pub cell_area: Stat5,
    pub cell_edge_length_cv: Stat5,
    pub angle_deviation_deg: Stat5,
    pub triangle_eta: Stat5,
    pub triangle_nsr: Stat5,
}

/// Count of cells assigned to one h-field/refinement level.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct LevelCount {
    pub level: u32,
    pub count: usize,
}

/// Effective h-field controls recorded with a quality report.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct HfieldConfigDiagnostics {
    pub enabled: bool,
    pub g: Option<f64>,
    pub max_level: Option<u32>,
    pub base_m: Option<f64>,
}

/// Optional diagnostics for h-field driven refinement.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct HfieldDiagnostics {
    pub config: HfieldConfigDiagnostics,
    pub cell_count: usize,
    pub target_level_distribution: Vec<LevelCount>,
    pub actual_refine_level_distribution: Vec<LevelCount>,
    pub missing_target_level_count: usize,
    pub extra_target_level_count: usize,
    pub missing_actual_refine_level_count: usize,
    pub target_actual_mismatch_count: usize,
    pub target_above_actual_count: usize,
    pub actual_above_target_count: usize,
    pub max_target_actual_delta: u32,
    pub max_adjacent_target_level_jump: u32,
    pub target_level_jump_gt_one_count: usize,
    pub max_adjacent_actual_level_jump: u32,
    pub actual_level_jump_gt_one_count: usize,
}

/// What the point+radius route asked for and what the mesh delivered.
///
/// The reconciliation is the question the h-field's diagnostics answer — did
/// every cell reach the level something asked it to — so the counts carry the
/// same names. `pass_count` and `circle_count` are what only this route has: it
/// refines one level at a time and can say how much each pass emitted.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct AdaptiveDiagnostics {
    pub enabled: bool,
    pub max_level: Option<u32>,
    pub base_m: Option<f64>,
    pub coastline: bool,
    /// Levels actually refined.
    pub pass_count: usize,
    /// The deepest level the run reached. Short of `max_level` is the normal
    /// outcome when `stopped_on_empty_demand` -- nothing asked for more;
    /// otherwise the backend stopped at the depth it could build, and the
    /// `adaptive_requested_level_not_reached` gate says so.
    pub deepest_level: Option<u32>,
    pub stopped_on_empty_demand: bool,
    pub circle_count: usize,
    pub cell_count: usize,
    pub target_level_distribution: Vec<LevelCount>,
    pub actual_refine_level_distribution: Vec<LevelCount>,
    pub missing_target_level_count: usize,
    pub extra_target_level_count: usize,
    pub missing_actual_refine_level_count: usize,
    pub target_actual_mismatch_count: usize,
    pub target_above_actual_count: usize,
    pub actual_above_target_count: usize,
    pub max_target_actual_delta: u32,
    pub max_adjacent_target_level_jump: u32,
    pub target_level_jump_gt_one_count: usize,
    pub max_adjacent_actual_level_jump: u32,
    pub actual_level_jump_gt_one_count: usize,
    /// Whether the mesh carries a per-cell actual refinement level at all. A
    /// backend that records none (red-green) leaves every cell without one, and
    /// the target/actual counts above then measure that absence, not a
    /// refinement shortfall.
    pub actual_refine_levels_recorded: bool,
}

/// How a run configured the point+radius route.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AdaptiveConfigDiagnostics {
    pub enabled: bool,
    pub max_level: Option<u32>,
    pub base_m: Option<f64>,
    pub coastline: bool,
    pub pass_count: usize,
    pub deepest_level: Option<u32>,
    pub stopped_on_empty_demand: bool,
    pub circle_count: usize,
}

/// A worst-offending cell for the GeoJSON layer.
#[derive(Clone, Debug)]
pub struct WorstCell {
    pub cell_index: usize,
    /// Zero-based Method-C refinement level carried by the measured cell.
    pub refine_level: Option<u32>,
    pub centroid: Point,
    pub ring: Vec<Point>,
    pub metric: String,
    pub value: f64,
    pub level: QualityLevel,
}

impl WorstCell {
    pub fn is_refinement_repairable(&self) -> bool {
        matches!(
            self.metric.as_str(),
            "min_angle_deg"
                | "max_angle_deg"
                | "aspect_ratio"
                | "cell_edge_length_cv"
                | "angle_deviation_deg"
        )
    }
}

/// Every triangle of a delivered triangular mesh keeps its interior angles in
/// this window; outside it the mesh fails, it does not merely warn.
pub const TRIANGLE_ANGLE_WINDOW_DEG: (f64, f64) = (35.0, 85.0);

/// Hard interior-angle window for outer-wall-touching triangles of a
/// boundary-snapped regional TRI mesh (e.g., FVCOM). Strictly interior
/// triangles still enforce [`TRIANGLE_ANGLE_WINDOW_DEG`] (`[35, 85]` deg).
pub const BOUNDARY_SNAPPED_TRIANGLE_ANGLE_WINDOW_DEG: (f64, f64) = (28.0, 91.5);

/// Conservative default thresholds; future config can override fields.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct QualityThresholds {
    pub min_angle_warn_deg: f64,
    pub min_angle_fail_deg: f64,
    /// Hard interior-angle window for an all-triangle mesh: any angle outside
    /// it fails the mesh. Polygonal (hex) cells have interior angles near 120
    /// degrees and are judged by the other gates only.
    pub triangle_angle_window_deg: (f64, f64),
    /// Optional two-tier hard interior-angle window applied only to triangles
    /// touching an open boundary edge (e.g. boundary-snapped FVCOM outer walls).
    /// Strictly interior triangles continue to enforce `triangle_angle_window_deg`.
    pub boundary_triangle_angle_window_deg: Option<(f64, f64)>,
    pub angle_deviation_warn_deg: f64,
    pub aspect_ratio_warn: f64,
    pub aspect_ratio_fail: f64,
    pub cell_edge_cv_warn: f64,
    pub area_cv_warn: f64,
    pub max_adjacent_resolution_ratio_warn: f64,
    pub worst_cells_limit: usize,
    /// Maximum number of mutually connected cells in one local repair pass.
    /// This is deliberately independent of `worst_cells_limit`, which controls
    /// diagnostics rather than how much mesh is changed at once.
    pub repair_batch_limit: usize,
    /// Exclusive refinement-level ceiling for repair candidates. `None` keeps
    /// standalone quality analysis independent of a Project resolution cap.
    pub repair_level_cap: Option<u32>,
}

impl Default for QualityThresholds {
    fn default() -> Self {
        // Conservative: catastrophic topology = fail; suspicious geometry = warn.
        Self {
            min_angle_warn_deg: earthmesh_core::DEFAULT_MIN_ANGLE_WARN_DEG,
            min_angle_fail_deg: 5.0,
            triangle_angle_window_deg: TRIANGLE_ANGLE_WINDOW_DEG,
            boundary_triangle_angle_window_deg: None,
            angle_deviation_warn_deg: 35.0,
            aspect_ratio_warn: 4.0,
            aspect_ratio_fail: 10.0,
            cell_edge_cv_warn: 0.35,
            area_cv_warn: 1.5,
            max_adjacent_resolution_ratio_warn: 2.0,
            worst_cells_limit: 50,
            repair_batch_limit: 1,
            repair_level_cap: None,
        }
    }
}

/// Optional topology context for quality computation.
///
/// The legacy [`compute`] entry point uses `None`, because an Euler expectation
/// cannot be inferred safely from connectivity alone (regional holes and
/// multipart domains change it).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct QualityComputationOptions {
    pub expected_euler_characteristic: Option<isize>,
    /// When `true`, derive unique cell neighbors from the built
    /// [`topology::CompactEdgeTable`] instead of expecting callers to
    /// pre-populate `QualityCell::neighbors` or auditing `neighbor_degree_mismatch`
    /// and `neighbor_reciprocity`. Intended for admission/gridfile callers that
    /// obtain edges solely from `QualityCell::vertices`.
    pub derive_neighbors_from_edges: bool,
    /// Optional mask of snapped vertices. It can narrow the outer perimeter
    /// eligible for `boundary_triangle_angle_window_deg`, never extend it to
    /// an interior vertex or a hole.
    pub boundary_wall_vertices: Option<Vec<bool>>,
}

/// Full quality report. `to_*` serializers are in [`io`].
#[derive(Clone, Debug)]
pub struct MeshQualityReport {
    pub mesh_name: String,
    /// Which cell view was measured (`tri`, `hex`, or empty when the caller does
    /// not provide that context).
    pub cell_view: String,
    pub tool_version: String,
    pub geometry: GeometryMetrics,
    pub topology: TopologyMetrics,
    /// Per-refinement-level quality rollup; `None` means the input carried no level.
    pub refine_level_groups: Vec<RefineLevelQualitySummary>,
    /// Optional h-field target-vs-actual diagnostics, attached by callers that
    /// have sampled target levels for the measured cell view.
    pub hfield: Option<HfieldDiagnostics>,
    /// Optional point+radius target-vs-actual diagnostics. Only one of this and
    /// `hfield` is ever set: a run refines one way or the other.
    pub adaptive: Option<AdaptiveDiagnostics>,
    pub gates: Vec<GateResult>,
    pub worst_cells: Vec<WorstCell>,
    /// Geometry defects that can be repaired by one bounded local refinement
    /// pass. Kept separately so invalid cells cannot consume the display limit.
    pub repair_cells: Vec<WorstCell>,
    /// Structured topology problems from [`topology::MeshTopologyValidator`].
    pub topology_issues: Vec<topology::TopologyIssue>,
    /// Model-agnostic discrete spherical operator accuracy metrics (MPAS/ICON/FVCOM/CoLM).
    pub operators: operators::UniversalOperatorMetrics,
    pub verdict: QualityLevel,
}

impl MeshQualityReport {
    /// A failed report that local refinement cannot safely repair.
    pub fn has_unrepairable_failure(&self) -> bool {
        self.verdict == QualityLevel::Fail
            && (self.repair_cells.is_empty()
                || self.gates.iter().any(|gate| {
                    gate.level == QualityLevel::Fail
                        && !matches!(
                            gate.metric.as_str(),
                            "min_angle_deg"
                                | "max_angle_deg"
                                | "aspect_ratio_max"
                                | "cell_edge_length_cv_max"
                                | "angle_deviation_deg_max"
                        )
                })
                || self.worst_cells.iter().any(|cell| {
                    cell.level == QualityLevel::Fail && !cell.is_refinement_repairable()
                })
                || topology::worst_severity(&self.topology_issues)
                    == Some(topology::Severity::Fail))
    }

    /// Structured reasons why this candidate may not replace `baseline`.
    ///
    /// Level-valued metrics use ranks `pass=0`, `warn=1`, `fail=2`; a missing
    /// candidate gate is rank `3`; a candidate-only non-pass gate is compared
    /// with an implicit pass baseline. Count and shape metrics retain their
    /// native numeric values. This is the same guarded set used by
    /// [`Self::is_strict_improvement_over`].
    pub fn guarded_metric_regressions(&self, baseline: &Self) -> Vec<QualityMetricRegression> {
        fn push(
            regressions: &mut Vec<QualityMetricRegression>,
            metric: impl Into<String>,
            preference: QualityMetricPreference,
            baseline: f64,
            candidate: f64,
        ) {
            regressions.push(QualityMetricRegression {
                metric: metric.into(),
                preference,
                baseline,
                candidate,
            });
        }

        let mut regressions = Vec::new();
        if self.has_unrepairable_failure() {
            push(
                &mut regressions,
                "unrepairable_failure",
                QualityMetricPreference::Lower,
                f64::from(u8::from(baseline.has_unrepairable_failure())),
                1.0,
            );
        }
        if self.verdict.is_worse_than(baseline.verdict) {
            push(
                &mut regressions,
                "verdict.level",
                QualityMetricPreference::Lower,
                f64::from(quality_level_rank(baseline.verdict)),
                f64::from(quality_level_rank(self.verdict)),
            );
        }
        for prior in &baseline.gates {
            let candidate = self
                .gates
                .iter()
                .find(|candidate| candidate.metric == prior.metric);
            let candidate_rank = candidate
                .map(|gate| quality_level_rank(gate.level))
                .unwrap_or(3);
            if candidate.is_none_or(|gate| gate.level.is_worse_than(prior.level)) {
                push(
                    &mut regressions,
                    format!("gate.{}.level", prior.metric),
                    QualityMetricPreference::Lower,
                    f64::from(quality_level_rank(prior.level)),
                    f64::from(candidate_rank),
                );
            }
        }
        for candidate in &self.gates {
            if candidate.level != QualityLevel::Pass
                && !baseline
                    .gates
                    .iter()
                    .any(|prior| prior.metric == candidate.metric)
            {
                push(
                    &mut regressions,
                    format!("gate.{}.level", candidate.metric),
                    QualityMetricPreference::Lower,
                    f64::from(quality_level_rank(QualityLevel::Pass)),
                    f64::from(quality_level_rank(candidate.level)),
                );
            }
        }

        let fail_gates = |report: &Self| {
            report
                .gates
                .iter()
                .filter(|gate| gate.level == QualityLevel::Fail)
                .count()
        };
        let fail_issues = |report: &Self| {
            report
                .topology_issues
                .iter()
                .filter(|issue| issue.severity == topology::Severity::Fail)
                .count()
        };
        let warn_issues = |report: &Self| {
            report
                .topology_issues
                .iter()
                .filter(|issue| issue.severity == topology::Severity::Warn)
                .count()
        };
        let discrete = [
            ("fail_gate_count", fail_gates(baseline), fail_gates(self)),
            (
                "fail_topology_issue_count",
                fail_issues(baseline),
                fail_issues(self),
            ),
            (
                "warn_topology_issue_count",
                warn_issues(baseline),
                warn_issues(self),
            ),
            (
                "zero_area_cell_count",
                baseline.geometry.zero_area_cell_count,
                self.geometry.zero_area_cell_count,
            ),
            (
                "negative_area_cell_count",
                baseline.geometry.negative_area_cell_count,
                self.geometry.negative_area_cell_count,
            ),
            (
                "non_finite_cell_count",
                baseline.geometry.non_finite_cell_count,
                self.geometry.non_finite_cell_count,
            ),
            (
                "self_intersection_count",
                baseline.geometry.self_intersection_count,
                self.geometry.self_intersection_count,
            ),
            (
                "invalid_polygon_count",
                baseline.geometry.invalid_polygon_count,
                self.geometry.invalid_polygon_count,
            ),
            (
                "transition_continuity_warning_count",
                baseline.topology.transition_continuity_warning_count,
                self.topology.transition_continuity_warning_count,
            ),
            (
                "isolated_refined_cell_count",
                baseline.topology.isolated_refined_cell_count,
                self.topology.isolated_refined_cell_count,
            ),
        ];
        for (metric, prior, candidate) in discrete {
            if candidate > prior {
                push(
                    &mut regressions,
                    metric,
                    QualityMetricPreference::Lower,
                    prior as f64,
                    candidate as f64,
                );
            }
        }

        let lower_is_better = [
            (
                "aspect_ratio.max",
                baseline.geometry.aspect_ratio.max,
                self.geometry.aspect_ratio.max,
            ),
            (
                "cell_edge_length_cv.max",
                baseline.geometry.cell_edge_length_cv.max,
                self.geometry.cell_edge_length_cv.max,
            ),
            (
                "angle_deviation_deg.max",
                baseline.geometry.angle_deviation_deg.max,
                self.geometry.angle_deviation_deg.max,
            ),
        ];
        for (metric, prior, candidate) in lower_is_better {
            if geometry_metric_change(candidate, prior) > 0 {
                push(
                    &mut regressions,
                    metric,
                    QualityMetricPreference::Lower,
                    prior,
                    candidate,
                );
            }
        }
        // An exact ratio, not a continuous extremum: any increase is a real
        // coarsening of the transition, so it keeps the strict comparison.
        if metric_change(
            self.topology.max_adjacent_resolution_ratio,
            baseline.topology.max_adjacent_resolution_ratio,
        ) > 0
        {
            push(
                &mut regressions,
                "max_adjacent_resolution_ratio",
                QualityMetricPreference::Lower,
                baseline.topology.max_adjacent_resolution_ratio,
                self.topology.max_adjacent_resolution_ratio,
            );
        }
        if min_angle_metric_change(self.geometry.min_angle_deg, baseline.geometry.min_angle_deg) < 0
        {
            push(
                &mut regressions,
                "min_angle_deg",
                QualityMetricPreference::Higher,
                baseline.geometry.min_angle_deg,
                self.geometry.min_angle_deg,
            );
        }
        regressions
    }

    /// Whether this candidate is a strict, non-regressing improvement over a
    /// previously accepted mesh.
    ///
    /// Auto-refinement is allowed to trade cell count and within-tier global
    /// area variability for local shape quality, but it may not worsen any
    /// individual gate tier, topology defect, local shape metric, or transition
    /// metric. Equal reports are not improvements.
    pub fn is_strict_improvement_over(&self, baseline: &Self) -> bool {
        if !self.guarded_metric_regressions(baseline).is_empty() {
            return false;
        }

        let self_fail_gates = self
            .gates
            .iter()
            .filter(|gate| gate.level == QualityLevel::Fail)
            .count();
        let baseline_fail_gates = baseline
            .gates
            .iter()
            .filter(|gate| gate.level == QualityLevel::Fail)
            .count();
        let self_warn_gates = self
            .gates
            .iter()
            .filter(|gate| gate.level == QualityLevel::Warn)
            .count();
        let baseline_warn_gates = baseline
            .gates
            .iter()
            .filter(|gate| gate.level == QualityLevel::Warn)
            .count();
        let self_fail_issues = self
            .topology_issues
            .iter()
            .filter(|issue| issue.severity == topology::Severity::Fail)
            .count();
        let baseline_fail_issues = baseline
            .topology_issues
            .iter()
            .filter(|issue| issue.severity == topology::Severity::Fail)
            .count();
        let self_warn_issues = self
            .topology_issues
            .iter()
            .filter(|issue| issue.severity == topology::Severity::Warn)
            .count();
        let baseline_warn_issues = baseline
            .topology_issues
            .iter()
            .filter(|issue| issue.severity == topology::Severity::Warn)
            .count();

        let discrete = [
            (self_fail_gates, baseline_fail_gates),
            (self_warn_gates, baseline_warn_gates),
            (self_fail_issues, baseline_fail_issues),
            (self_warn_issues, baseline_warn_issues),
            (
                self.geometry.zero_area_cell_count,
                baseline.geometry.zero_area_cell_count,
            ),
            (
                self.geometry.negative_area_cell_count,
                baseline.geometry.negative_area_cell_count,
            ),
            (
                self.geometry.non_finite_cell_count,
                baseline.geometry.non_finite_cell_count,
            ),
            (
                self.geometry.self_intersection_count,
                baseline.geometry.self_intersection_count,
            ),
            (
                self.geometry.invalid_polygon_count,
                baseline.geometry.invalid_polygon_count,
            ),
            (
                self.topology.transition_continuity_warning_count,
                baseline.topology.transition_continuity_warning_count,
            ),
            (
                self.topology.isolated_refined_cell_count,
                baseline.topology.isolated_refined_cell_count,
            ),
        ];
        let lower_is_better = [
            (
                self.geometry.aspect_ratio.max,
                baseline.geometry.aspect_ratio.max,
            ),
            (
                self.geometry.cell_edge_length_cv.max,
                baseline.geometry.cell_edge_length_cv.max,
            ),
            (
                self.geometry.angle_deviation_deg.max,
                baseline.geometry.angle_deviation_deg.max,
            ),
        ];
        // Mirrors `guarded_metric_regressions`: the same tolerance decides both
        // "is this a regression" and "is this an improvement", so a candidate
        // can never fall into a dead zone that counts as neither.
        baseline.verdict.is_worse_than(self.verdict)
            || discrete.iter().any(|(candidate, prior)| candidate < prior)
            || lower_is_better
                .iter()
                .any(|&(candidate, prior)| geometry_metric_change(candidate, prior) < 0)
            || metric_change(
                self.topology.max_adjacent_resolution_ratio,
                baseline.topology.max_adjacent_resolution_ratio,
            ) < 0
            || min_angle_metric_change(self.geometry.min_angle_deg, baseline.geometry.min_angle_deg)
                > 0
    }
}

/// Float-noise guard: anything above this is a real difference in value, though
/// not necessarily a meaningful one. Used for metrics whose values are exact
/// (counts, resolution ratios).
const METRIC_NOISE_TOLERANCE: f64 = 1.0e-9;

/// Meaningfulness threshold for continuous geometry metrics.
///
/// `aspect_ratio.max`, `angle_deviation_deg.max`, `cell_edge_length_cv.max` and
/// `min_angle_deg` are extrema over the whole mesh, so touching any single cell
/// perturbs them, in a direction that is effectively random. On a 10^5-cell mesh
/// a one-cell AutoRefine repair moves `aspect_ratio.max` by ~1e-6 — three orders
/// of magnitude above the noise guard, which made
/// [`MeshQualityReport::is_strict_improvement_over`] reject otherwise fine passes
/// as regressions. A mesh-quality-relevant degradation is percent-level, so 1e-4
/// relative separates the two without masking anything real.
const GEOMETRY_METRIC_TOLERANCE: f64 = 1.0e-4;

/// Compare finite metrics with a scale-aware relative tolerance. Non-finite
/// candidate values are worse than finite baselines; two non-finite values are
/// treated as unchanged.
fn metric_change_within(candidate: f64, baseline: f64, relative_tolerance: f64) -> i8 {
    match (candidate.is_finite(), baseline.is_finite()) {
        (false, false) => 0,
        (false, true) => 1,
        (true, false) => -1,
        (true, true) => {
            let tolerance = relative_tolerance * candidate.abs().max(baseline.abs()).max(1.0);
            if candidate > baseline + tolerance {
                1
            } else if candidate < baseline - tolerance {
                -1
            } else {
                0
            }
        }
    }
}

/// Exact-valued metrics: any difference beyond float noise counts.
fn metric_change(candidate: f64, baseline: f64) -> i8 {
    metric_change_within(candidate, baseline, METRIC_NOISE_TOLERANCE)
}

/// Continuous whole-mesh extrema: only mesh-quality-relevant shifts count.
fn geometry_metric_change(candidate: f64, baseline: f64) -> i8 {
    metric_change_within(candidate, baseline, GEOMETRY_METRIC_TOLERANCE)
}

fn min_angle_metric_change(candidate: f64, baseline: f64) -> i8 {
    match (candidate.is_finite(), baseline.is_finite()) {
        (false, true) => -1,
        (true, false) => 1,
        _ => geometry_metric_change(candidate, baseline),
    }
}

fn cell_ring(input: &QualityMeshInput, cell: &QualityCell) -> Option<Vec<Point>> {
    let mut ring = Vec::with_capacity(cell.vertices.len());
    for &i in &cell.vertices {
        ring.push(*input.vertices.get(i)?);
    }
    Some(ring)
}

fn fill_cell_ring(input: &QualityMeshInput, cell: &QualityCell, out: &mut Vec<Point>) -> bool {
    out.clear();
    for &i in &cell.vertices {
        let Some(&point) = input.vertices.get(i) else {
            return false;
        };
        out.push(point);
    }
    true
}

// Bounded even for malformed but finite coordinates (e.g. a NetCDF fill value).
fn wrap_lon(lon: f64) -> f64 {
    if (-180.0..=180.0).contains(&lon) {
        return lon;
    }
    let wrapped = lon.rem_euclid(360.0);
    if wrapped > 180.0 || (wrapped == 180.0 && lon.is_sign_negative()) {
        wrapped - 360.0
    } else {
        wrapped
    }
}

/// Copy of `ring` with longitudes unwrapped to within ±180° of the first
/// vertex, so dateline-crossing cells are measured as compact polygons rather
/// than world-spanning slivers (raw lon averaging/shoelace flips sign there).
fn unwrap_ring_lon(ring: &[Point]) -> Vec<Point> {
    let Some(first) = ring.first() else {
        return Vec::new();
    };
    let lon0 = wrap_lon(first.x);
    ring.iter()
        .map(|p| {
            let mut lon = wrap_lon(p.x);
            if lon - lon0 > 180.0 {
                lon -= 360.0;
            }
            if lon - lon0 < -180.0 {
                lon += 360.0;
            }
            Point::new(lon, p.y)
        })
        .collect()
}

fn centroid(ring: &[Point]) -> Point {
    if ring.is_empty() {
        return Point::new(0.0, 0.0);
    }
    // Average in unwrapped-longitude space so dateline-crossing cells do not
    // land on the wrong side of the globe, then wrap back to [-180, 180].
    let unwrapped = unwrap_ring_lon(ring);
    let n = unwrapped.len() as f64;
    let lon = wrap_lon(unwrapped.iter().map(|p| p.x).sum::<f64>() / n);
    Point::new(lon, unwrapped.iter().map(|p| p.y).sum::<f64>() / n)
}

/// (lon, lat) degrees -> unit sphere (x, y, z). Dateline/pole-safe corner geometry.
fn lonlat_to_unit(p: Point) -> [f64; 3] {
    let lon = p.x.to_radians();
    let lat = p.y.to_radians();
    [lat.cos() * lon.cos(), lat.cos() * lon.sin(), lat.sin()]
}

fn arc_length_unit_sphere(a: [f64; 3], b: [f64; 3]) -> f64 {
    let chord = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    2.0 * (0.5 * chord).clamp(0.0, 1.0).asin()
}

fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross3(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn tangent_toward(origin: [f64; 3], target: [f64; 3]) -> Option<[f64; 3]> {
    let projection = dot3(origin, target);
    let tangent = [
        target[0] - projection * origin[0],
        target[1] - projection * origin[1],
        target[2] - projection * origin[2],
    ];
    let norm = dot3(tangent, tangent).sqrt();
    (norm > 64.0 * f64::EPSILON).then_some([
        tangent[0] / norm,
        tangent[1] / norm,
        tangent[2] / norm,
    ])
}

/// Exact geodesic corner angles from unit-vector tangent directions.
fn interior_angles_deg(ring: &[Point], winding: SphericalWinding) -> Vec<f64> {
    let n = ring.len();
    if n < 3 {
        return Vec::new();
    }
    let xyz: Vec<[f64; 3]> = ring.iter().map(|p| lonlat_to_unit(*p)).collect();
    let mut angles = Vec::with_capacity(n);
    let orientation = match winding {
        SphericalWinding::CounterClockwise => 1.0,
        SphericalWinding::Clockwise => -1.0,
        SphericalWinding::Indeterminate => return Vec::new(),
    };
    let mut prev_idx = n - 1;
    for i in 0..n {
        let next_idx = if i + 1 < n { i + 1 } else { 0 };
        let previous = xyz[prev_idx];
        let current = xyz[i];
        let next = xyz[next_idx];
        prev_idx = i;
        let (Some(to_previous), Some(to_next)) = (
            tangent_toward(current, previous),
            tangent_toward(current, next),
        ) else {
            return Vec::new();
        };
        let minor = dot3(to_previous, to_next)
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        let signed_turn = dot3(current, cross3(to_previous, to_next));
        let reflex = signed_turn * orientation > 0.0;
        angles.push(if reflex { 360.0 - minor } else { minor });
    }
    angles
}

fn interior_angle_stats_xyz(
    xyz: &[[f64; 3]],
    winding: SphericalWinding,
    ideal_deg: f64,
) -> Option<(f64, f64, f64)> {
    let n = xyz.len();
    if n < 3 {
        return None;
    }
    let orientation = match winding {
        SphericalWinding::CounterClockwise => 1.0,
        SphericalWinding::Clockwise => -1.0,
        SphericalWinding::Indeterminate => return None,
    };
    let mut min_angle = f64::INFINITY;
    let mut max_angle = f64::NEG_INFINITY;
    let mut max_dev = 0.0f64;
    let mut prev_idx = n - 1;
    for i in 0..n {
        let next_idx = if i + 1 < n { i + 1 } else { 0 };
        let previous = xyz[prev_idx];
        let current = xyz[i];
        let next = xyz[next_idx];
        prev_idx = i;
        let (Some(to_previous), Some(to_next)) = (
            tangent_toward(current, previous),
            tangent_toward(current, next),
        ) else {
            return None;
        };
        let minor = dot3(to_previous, to_next)
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees();
        let signed_turn = dot3(current, cross3(to_previous, to_next));
        let reflex = signed_turn * orientation > 0.0;
        let angle = if reflex { 360.0 - minor } else { minor };
        min_angle = min_angle.min(angle);
        max_angle = max_angle.max(angle);
        max_dev = max_dev.max((angle - ideal_deg).abs());
    }
    Some((min_angle, max_angle, max_dev))
}

fn interior_angle_stats(
    ring: &[Point],
    winding: SphericalWinding,
    ideal_deg: f64,
    xyz_scratch: &mut Vec<[f64; 3]>,
) -> Option<(f64, f64, f64)> {
    let n = ring.len();
    if n < 3 {
        return None;
    }
    let mut xyz_stack = [[0.0; 3]; 16];
    let xyz: &[[f64; 3]] = if n <= 16 {
        for (slot, p) in xyz_stack[..n].iter_mut().zip(ring.iter()) {
            *slot = lonlat_to_unit(*p);
        }
        &xyz_stack[..n]
    } else {
        xyz_scratch.clear();
        xyz_scratch.extend(ring.iter().map(|p| lonlat_to_unit(*p)));
        xyz_scratch.as_slice()
    };
    interior_angle_stats_xyz(xyz, winding, ideal_deg)
}

fn supports_local_shape_metrics_xyz(xyz: &[[f64; 3]]) -> bool {
    const MAX_LOCAL_EDGE_RAD: f64 = 15.0_f64.to_radians();
    // Exact monotonicity of 2*asin(chord/2) lets us decide nearly all edges
    // from squared Euclidean chord length without sqrt/asin, falling back to
    // exact arc_length_unit_sphere only in a tiny epsilon band around 15 deg.
    let n = xyz.len();
    if n < 3 {
        return false;
    }
    let half_sin = (0.5 * MAX_LOCAL_EDGE_RAD).sin();
    let max_chord = 2.0 * half_sin;
    let safe_chord_sq_below = (max_chord - 1.0e-12) * (max_chord - 1.0e-12);
    let safe_chord_sq_above = (max_chord + 1.0e-12) * (max_chord + 1.0e-12);
    let mut j = 1usize;
    for i in 0..n {
        if j == n {
            j = 0;
        }
        let a = xyz[i];
        let b = xyz[j];
        let dx = a[0] - b[0];
        let dy = a[1] - b[1];
        let dz = a[2] - b[2];
        let chord_sq = dx * dx + dy * dy + dz * dz;
        if chord_sq > safe_chord_sq_below
            && (chord_sq > safe_chord_sq_above || arc_length_unit_sphere(a, b) > MAX_LOCAL_EDGE_RAD)
        {
            return false;
        }
        j += 1;
    }
    true
}

fn triangle_quality(lens: &[f64]) -> Option<(f64, f64)> {
    if lens.len() != 3 || lens.iter().any(|v| *v <= 0.0) {
        return None;
    }
    let (a, b, c) = (lens[0], lens[1], lens[2]);
    let semiperimeter = 0.5 * (a + b + c);
    let area = (semiperimeter * (semiperimeter - a) * (semiperimeter - b) * (semiperimeter - c))
        .max(0.0)
        .sqrt();
    if area <= 0.0 {
        return None;
    }
    let eta = 4.0 * 3.0_f64.sqrt() * area / lens.iter().map(|v| v * v).sum::<f64>();
    let inradius = 2.0 * area / (a + b + c);
    let circumradius = 0.25 * a * b * c / area;
    (circumradius > 0.0).then_some((eta, 2.0 * inradius / circumradius))
}

#[derive(Default)]
struct RefineLevelAccumulator {
    cell_count: usize,
    areas: Stat5Accumulator,
    edge_cvs: Stat5Accumulator,
    angle_deviations: Stat5Accumulator,
    triangle_etas: Stat5Accumulator,
    triangle_nsrs: Stat5Accumulator,
}

impl RefineLevelAccumulator {
    fn merge(&mut self, other: Self) {
        self.cell_count += other.cell_count;
        self.areas.merge(&other.areas);
        self.edge_cvs.merge(&other.edge_cvs);
        self.angle_deviations.merge(&other.angle_deviations);
        self.triangle_etas.merge(&other.triangle_etas);
        self.triangle_nsrs.merge(&other.triangle_nsrs);
    }

    fn finish(self, refine_level: Option<u32>) -> RefineLevelQualitySummary {
        RefineLevelQualitySummary {
            refine_level,
            cell_count: self.cell_count,
            cell_area: self.areas.finish(),
            cell_edge_length_cv: self.edge_cvs.finish(),
            angle_deviation_deg: self.angle_deviations.finish_or_nan(),
            triangle_eta: self.triangle_etas.finish_or_nan(),
            triangle_nsr: self.triangle_nsrs.finish_or_nan(),
        }
    }
}

/// Compute a quality report without assuming a target Euler characteristic.
pub fn compute(input: &QualityMeshInput, thresholds: &QualityThresholds) -> MeshQualityReport {
    compute_with_options(input, thresholds, QualityComputationOptions::default())
}

/// Lightweight geometry/topology audit for domain publication prior to final admission.
///
/// Matches the `min_angle_deg`, `max_angle_deg`, polygon validity counts,
/// `connected_component_count`, and `topology_issues` of [`compute`] without
/// computing full statistical distributions, edge lengths, CV, or gates.
#[derive(Debug, Clone)]
pub struct DomainPublicationAudit {
    pub cell_count: usize,
    pub min_angle_deg: f64,
    pub max_angle_deg: f64,
    pub non_finite_cell_count: usize,
    pub invalid_polygon_count: usize,
    pub zero_area_cell_count: usize,
    pub negative_area_cell_count: usize,
    pub self_intersection_count: usize,
    pub connected_component_count: usize,
    pub topology_issues: Vec<topology::TopologyIssue>,
}

/// Compute the lightweight domain-publication audit (parallel geometry validity
/// and angle extrema plus topology summary).
pub fn audit_domain_publication(input: &QualityMeshInput) -> DomainPublicationAudit {
    audit_domain_publication_with_boundary(input, None).0
}

/// Extrema for cells admitted under one angle window.
#[derive(Debug, Clone, Copy)]
pub struct PublicationAngles {
    pub cells: usize,
    pub minimum: f64,
    pub maximum: f64,
}

impl Default for PublicationAngles {
    fn default() -> Self {
        Self {
            cells: 0,
            minimum: f64::INFINITY,
            maximum: f64::NEG_INFINITY,
        }
    }
}

/// Audit all cells once, keeping separate extrema for interior and snapped-wall cells.
pub fn audit_domain_publication_with_boundary(
    input: &QualityMeshInput,
    wall_vertices: Option<&[bool]>,
) -> (DomainPublicationAudit, [PublicationAngles; 2]) {
    #[derive(Clone, Copy, Default)]
    struct ChunkAudit {
        non_finite_cell_count: usize,
        invalid_polygon_count: usize,
        zero_area_cell_count: usize,
        negative_area_cell_count: usize,
        self_intersection_count: usize,
        angles: [PublicationAngles; 2],
    }

    let (topo, wall_vertices) = {
        let edges = topology::CompactEdgeTable::build(input);
        let topo = topology::audit_topology_summary_with_edges(input, &edges, true, false);
        let wall = wall_vertices
            .map(|mask| outer_perimeter_boundary_vertices_with_edges(input, &edges, Some(mask)));
        (topo, wall)
    };
    let reduced = input
        .cells
        .par_chunks(QUALITY_CELL_CHUNK)
        .map(|chunk| {
            let mut acc = ChunkAudit::default();
            let mut ring_buf = Vec::<Point>::with_capacity(16);
            let mut xyz_scratch = Vec::<[f64; 3]>::with_capacity(16);
            for cell in chunk {
                if !fill_cell_ring(input, cell, &mut ring_buf) {
                    continue;
                }
                let spherical = match try_spherical_polygon_area(&ring_buf) {
                    Ok(area) => area,
                    Err(SphericalPolygonError::NonFiniteCoordinate { .. }) => {
                        acc.non_finite_cell_count += 1;
                        continue;
                    }
                    Err(SphericalPolygonError::SelfIntersection { .. }) => {
                        acc.self_intersection_count += 1;
                        acc.invalid_polygon_count += 1;
                        continue;
                    }
                    Err(SphericalPolygonError::DegenerateArea) => {
                        acc.zero_area_cell_count += 1;
                        continue;
                    }
                    Err(_) => {
                        acc.invalid_polygon_count += 1;
                        continue;
                    }
                };
                if spherical.winding == SphericalWinding::Clockwise {
                    acc.negative_area_cell_count += 1;
                }
                let area = spherical.minor_sr * EARTH_RADIUS_KM * EARTH_RADIUS_KM;
                if !area.is_finite() || area <= 1.0e-12 {
                    acc.zero_area_cell_count += 1;
                    continue;
                }
                if let Some((c_min, c_max, _)) =
                    interior_angle_stats(&ring_buf, spherical.winding, 0.0, &mut xyz_scratch)
                {
                    let on_wall = wall_vertices.as_ref().is_some_and(|mask| {
                        cell.vertices.iter().any(|&v| mask.get(v) == Some(&true))
                    });
                    let tier = &mut acc.angles[usize::from(on_wall)];
                    tier.cells += 1;
                    tier.minimum = tier.minimum.min(c_min);
                    tier.maximum = tier.maximum.max(c_max);
                }
            }
            acc
        })
        .reduce(ChunkAudit::default, |mut a, b| {
            a.non_finite_cell_count += b.non_finite_cell_count;
            a.invalid_polygon_count += b.invalid_polygon_count;
            a.zero_area_cell_count += b.zero_area_cell_count;
            a.negative_area_cell_count += b.negative_area_cell_count;
            a.self_intersection_count += b.self_intersection_count;
            for (tier, other) in a.angles.iter_mut().zip(b.angles) {
                tier.cells += other.cells;
                tier.minimum = tier.minimum.min(other.minimum);
                tier.maximum = tier.maximum.max(other.maximum);
            }
            a
        });

    let [interior, wall] = reduced.angles;
    let minimum = interior.minimum.min(wall.minimum);
    let maximum = interior.maximum.max(wall.maximum);
    (
        DomainPublicationAudit {
            cell_count: input.cells.len(),
            min_angle_deg: if minimum.is_finite() {
                minimum
            } else {
                f64::NAN
            },
            max_angle_deg: if maximum.is_finite() {
                maximum
            } else {
                f64::NAN
            },
            non_finite_cell_count: reduced.non_finite_cell_count,
            invalid_polygon_count: reduced.invalid_polygon_count,
            zero_area_cell_count: reduced.zero_area_cell_count,
            negative_area_cell_count: reduced.negative_area_cell_count,
            self_intersection_count: reduced.self_intersection_count,
            connected_component_count: topo.components,
            topology_issues: topo.issues,
        },
        reduced.angles,
    )
}

const QUALITY_CELL_CHUNK: usize = 4096;

const SMALL_REFINE_LEVEL_SLOTS: usize = 16;

struct ChunkQualitySummary {
    invalid_vertex_indices: usize,
    dangling_edges: usize,
    invalid_cell_indices: usize,
    abnormal_polygon_edge_count: usize,
    triangle_cell_count: usize,
    quadrilateral_cell_count: usize,
    pentagon_cell_count: usize,
    hexagon_cell_count: usize,
    heptagon_cell_count: usize,
    other_polygon_cell_count: usize,
    non_finite_cell_count: usize,
    self_intersection_count: usize,
    invalid_polygon_count: usize,
    zero_area_cell_count: usize,
    negative_area_cell_count: usize,
    local_shape_metric_sample_count: usize,
    local_shape_metric_excluded_cell_count: usize,
    triangle_mesh_all_len3: bool,
    areas: Stat5Accumulator,
    edge_lengths_km: Stat5Accumulator,
    cell_edge_cvs: Stat5Accumulator,
    angle_deviations_deg: Stat5Accumulator,
    triangle_etas: Stat5Accumulator,
    triangle_nsrs: Stat5Accumulator,
    aspects: Stat5Accumulator,
    compactnesses: Stat5Accumulator,
    min_angle_deg: f64,
    max_angle_deg: f64,
    interior_min_angle_deg: f64,
    interior_max_angle_deg: f64,
    boundary_min_angle_deg: f64,
    boundary_max_angle_deg: f64,
    defect_cell_indices: Vec<usize>,
    refine_none: Option<RefineLevelAccumulator>,
    refine_small: [Option<RefineLevelAccumulator>; SMALL_REFINE_LEVEL_SLOTS],
    refine_overflow: std::collections::BTreeMap<u32, RefineLevelAccumulator>,
}

impl ChunkQualitySummary {
    fn new() -> Self {
        Self {
            invalid_vertex_indices: 0,
            dangling_edges: 0,
            invalid_cell_indices: 0,
            abnormal_polygon_edge_count: 0,
            triangle_cell_count: 0,
            quadrilateral_cell_count: 0,
            pentagon_cell_count: 0,
            hexagon_cell_count: 0,
            heptagon_cell_count: 0,
            other_polygon_cell_count: 0,
            non_finite_cell_count: 0,
            self_intersection_count: 0,
            invalid_polygon_count: 0,
            zero_area_cell_count: 0,
            negative_area_cell_count: 0,
            local_shape_metric_sample_count: 0,
            local_shape_metric_excluded_cell_count: 0,
            triangle_mesh_all_len3: true,
            areas: Stat5Accumulator::default(),
            edge_lengths_km: Stat5Accumulator::default(),
            cell_edge_cvs: Stat5Accumulator::default(),
            angle_deviations_deg: Stat5Accumulator::default(),
            triangle_etas: Stat5Accumulator::default(),
            triangle_nsrs: Stat5Accumulator::default(),
            aspects: Stat5Accumulator::default(),
            compactnesses: Stat5Accumulator::default(),
            min_angle_deg: f64::INFINITY,
            max_angle_deg: f64::NEG_INFINITY,
            interior_min_angle_deg: f64::INFINITY,
            interior_max_angle_deg: f64::NEG_INFINITY,
            boundary_min_angle_deg: f64::INFINITY,
            boundary_max_angle_deg: f64::NEG_INFINITY,
            defect_cell_indices: Vec::new(),
            refine_none: None,
            refine_small: std::array::from_fn(|_| None),
            refine_overflow: std::collections::BTreeMap::new(),
        }
    }

    #[inline]
    fn refine_group_mut(&mut self, level: Option<u32>) -> &mut RefineLevelAccumulator {
        match level {
            None => self
                .refine_none
                .get_or_insert_with(RefineLevelAccumulator::default),
            Some(l) if (l as usize) < SMALL_REFINE_LEVEL_SLOTS => {
                self.refine_small[l as usize].get_or_insert_with(RefineLevelAccumulator::default)
            }
            Some(l) => self.refine_overflow.entry(l).or_default(),
        }
    }
}

fn unique_vertex_count_fast(vertices: &[usize]) -> usize {
    if vertices.len() <= 16 {
        let mut uniq = [usize::MAX; 16];
        let mut n = 0usize;
        for &v in vertices {
            if !uniq[..n].contains(&v) {
                uniq[n] = v;
                n += 1;
            }
        }
        n
    } else {
        let mut seen = Vec::new();
        for &v in vertices {
            if !seen.contains(&v) {
                seen.push(v);
            }
        }
        seen.len()
    }
}

/// Identify vertices belonging only to **outer perimeter** boundary loops
/// (positive signed spherical area with mesh interior on the left), excluding
/// interior holes and island coastline loops so outer-wall angle relaxation
/// never leaks onto internal coastlines.
pub fn outer_perimeter_boundary_vertices(input: &QualityMeshInput) -> Vec<bool> {
    let edge_table = topology::CompactEdgeTable::build(input);
    outer_perimeter_boundary_vertices_with_edges(input, &edge_table, None)
}

fn outer_perimeter_boundary_vertices_with_edges(
    input: &QualityMeshInput,
    edge_table: &topology::CompactEdgeTable,
    snapped: Option<&[bool]>,
) -> Vec<bool> {
    use std::collections::{BTreeMap, BTreeSet};
    let nv = input.vertices.len();
    let mut bv = vec![false; nv];
    let mut out_edges: BTreeMap<usize, Vec<usize>> = BTreeMap::new();
    let mut all_half_edges: BTreeSet<(usize, usize)> = BTreeSet::new();

    for e in &edge_table.edges {
        if e.count() != 1 {
            continue;
        }
        let ci = e.first_cell as usize;
        let Some(cell) = input.cells.get(ci) else {
            continue;
        };
        let n = cell.vertices.len();
        // The edge table can retain a valid edge of an otherwise invalid ring.
        if n < 3 || cell.vertices.iter().any(|&v| v >= nv) {
            continue;
        }
        let ev0 = e.v0 as usize;
        let ev1 = e.v1 as usize;
        // Determine cell winding so the interior always lies to the LEFT of
        // each directed boundary half-edge (u -> v).
        let is_ccw = {
            let p0 = lonlat_to_unit(input.vertices[cell.vertices[0]]);
            let mut sum = 0.0_f64;
            for k in 1..(n - 1) {
                let p1 = lonlat_to_unit(input.vertices[cell.vertices[k]]);
                let p2 = lonlat_to_unit(input.vertices[cell.vertices[k + 1]]);
                let cx = p1[1] * p2[2] - p1[2] * p2[1];
                let cy = p1[2] * p2[0] - p1[0] * p2[2];
                let cz = p1[0] * p2[1] - p1[1] * p2[0];
                sum += p0[0] * cx + p0[1] * cy + p0[2] * cz;
            }
            sum >= 0.0
        };
        // Find the cell's directed edge matching {ev0, ev1}.
        let mut directed = None;
        for k in 0..n {
            let a = cell.vertices[k];
            let b = cell.vertices[(k + 1) % n];
            if a == ev0 && b == ev1 {
                directed = Some(if is_ccw { (a, b) } else { (b, a) });
                break;
            }
            if a == ev1 && b == ev0 {
                directed = Some(if is_ccw { (a, b) } else { (b, a) });
                break;
            }
        }
        if let Some((u, v)) = directed {
            if all_half_edges.insert((u, v)) {
                out_edges.entry(u).or_default().push(v);
            }
        }
    }

    let mut visited: BTreeSet<(usize, usize)> = BTreeSet::new();
    let keys: Vec<usize> = out_edges.keys().copied().collect();
    for start_u in keys {
        let Some(first_vs) = out_edges.get(&start_u) else {
            continue;
        };
        for &first_v in first_vs {
            if !visited.insert((start_u, first_v)) {
                continue;
            }
            let mut loop_verts = vec![start_u];
            let mut cur = first_v;
            let mut closed = false;
            while cur != start_u {
                loop_verts.push(cur);
                let Some(nexts) = out_edges.get(&cur) else {
                    break;
                };
                let Some(&nxt) = nexts.iter().find(|&&v| !visited.contains(&(cur, v))) else {
                    break;
                };
                visited.insert((cur, nxt));
                cur = nxt;
                if loop_verts.len() > nv + 1 {
                    break;
                }
            }
            if cur == start_u && loop_verts.len() >= 3 {
                closed = true;
            }
            if !closed {
                continue;
            }
            // A disk has just one rim even when it spans more than a hemisphere,
            // where a minor-area sign would otherwise reverse its classification.
            if let Some(mask) = snapped.filter(|_| loop_verts.len() == all_half_edges.len()) {
                for &v in &loop_verts {
                    bv[v] = mask.get(v) == Some(&true);
                }
                return bv;
            }
            let mut centroid = [0.0_f64; 3];
            let units: Vec<[f64; 3]> = loop_verts
                .iter()
                .map(|&v| {
                    let u = lonlat_to_unit(input.vertices[v]);
                    centroid[0] += u[0];
                    centroid[1] += u[1];
                    centroid[2] += u[2];
                    u
                })
                .collect();
            let cnorm =
                (centroid[0] * centroid[0] + centroid[1] * centroid[1] + centroid[2] * centroid[2])
                    .sqrt();
            if !cnorm.is_finite() || cnorm <= 1.0e-12 {
                continue;
            }
            let n_vec = [
                centroid[0] / cnorm,
                centroid[1] / cnorm,
                centroid[2] / cnorm,
            ];
            let mut signed_area = 0.0_f64;
            for i in 0..units.len() {
                let a = units[i];
                let b = units[(i + 1) % units.len()];
                let cx = a[1] * b[2] - a[2] * b[1];
                let cy = a[2] * b[0] - a[0] * b[2];
                let cz = a[0] * b[1] - a[1] * b[0];
                signed_area += n_vec[0] * cx + n_vec[1] * cy + n_vec[2] * cz;
            }
            // Only positive signed area loops represent outer perimeters with
            // the mesh interior on the left; negative loops are interior holes.
            if signed_area > 1.0e-12 {
                for &v in &loop_verts {
                    bv[v] = snapped.is_none_or(|mask| mask.get(v) == Some(&true));
                }
            }
        }
    }
    bv
}

/// Compute the full quality report with explicit domain topology context.
pub fn compute_with_options(
    input: &QualityMeshInput,
    thresholds: &QualityThresholds,
    options: QualityComputationOptions,
) -> MeshQualityReport {
    let timing_enabled = std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
    let mut phase_started = Instant::now();
    let mut geom = GeometryMetrics {
        cell_count: input.cells.len(),
        vertex_count: input.vertices.len(),
        ..Default::default()
    };
    let mut topo = TopologyMetrics::default();

    let nv = input.vertices.len();
    let nc = input.cells.len();

    let edge_table = topology::CompactEdgeTable::build(input);
    let edge_table_ms = phase_started.elapsed().as_millis();
    phase_started = Instant::now();
    let boundary_verts: Option<Vec<bool>> =
        thresholds.boundary_triangle_angle_window_deg.map(|_| {
            outer_perimeter_boundary_vertices_with_edges(
                input,
                &edge_table,
                options.boundary_wall_vertices.as_deref(),
            )
        });
    let boundary_verts_ref = boundary_verts.as_deref();

    let mut cell_scales = vec![f64::NAN; nc];
    let chunk_results: Vec<ChunkQualitySummary> = input
        .cells
        .par_chunks(QUALITY_CELL_CHUNK)
        .zip(cell_scales.par_chunks_mut(QUALITY_CELL_CHUNK))
        .enumerate()
        .map(|(chunk_idx, (chunk, scales))| {
            let base = chunk_idx * QUALITY_CELL_CHUNK;
            let mut summary = ChunkQualitySummary::new();
            let mut ring_buf = Vec::<Point>::with_capacity(16);
            let mut km_heap = Vec::<f64>::with_capacity(16);
            let mut xyz_scratch = Vec::<[f64; 3]>::with_capacity(16);
            let mut rad_cos_scratch = Vec::<(f64, f64, f64)>::with_capacity(16);
            let mut finite_scratch = Vec::<bool>::with_capacity(16);
            const DEFECT_SLACK: f64 = 1.0e-9;

            for (offset, cell) in chunk.iter().enumerate() {
                let ci = base + offset;
                let m = cell.vertices.len();
                if m != 3 {
                    summary.triangle_mesh_all_len3 = false;
                }

                let unique_vertices =
                    unique_vertex_count_fast(&cell.vertices).min(u16::MAX as usize) as u16;
                if unique_vertices < 3 {
                    summary.abnormal_polygon_edge_count += 1;
                } else {
                    match unique_vertices {
                        3 => summary.triangle_cell_count += 1,
                        4 => summary.quadrilateral_cell_count += 1,
                        5 => summary.pentagon_cell_count += 1,
                        6 => summary.hexagon_cell_count += 1,
                        7 => summary.heptagon_cell_count += 1,
                        _ => summary.other_polygon_cell_count += 1,
                    }
                }

                // Single fused vertex fetch: validates bounds/finiteness, computes (lon_rad, lat_rad, cos_lat)
                // once per vertex, and derives unit-sphere coordinates without re-indexing or re-evaluating trig.
                let mut km_stack = [0.0f64; 16];
                let mut pending_km_stack = [0.0f64; 16];
                let mut pending_km_count = 0usize;
                let mut pending_km_heap = Vec::new();
                let mut xyz_stack = [[0.0; 3]; 16];
                let mut rad_cos_stack = [(0.0f64, 0.0f64, 0.0f64); 16];
                let mut finite_stack = [false; 16];
                let mut all_indices_valid = true;
                let mut all_xyz_valid = true;

                if m <= 16 {
                    for k in 0..m {
                        let vi = cell.vertices[k];
                        if vi >= nv {
                            summary.invalid_vertex_indices += 1;
                            all_indices_valid = false;
                            all_xyz_valid = false;
                            continue;
                        }
                        let p = input.vertices[vi];
                        let finite = p.x.is_finite() && p.y.is_finite();
                        finite_stack[k] = finite;
                        if finite {
                            let lon_rad = p.x.to_radians();
                            let lat_rad = p.y.to_radians();
                            let (sin_lon, cos_lon) = lon_rad.sin_cos();
                            let (sin_lat, cos_lat) = lat_rad.sin_cos();
                            rad_cos_stack[k] = (lon_rad, lat_rad, cos_lat);
                            if (-90.0..=90.0).contains(&p.y) {
                                xyz_stack[k] = [cos_lat * cos_lon, cos_lat * sin_lon, sin_lat];
                            } else {
                                all_xyz_valid = false;
                            }
                        } else {
                            all_xyz_valid = false;
                        }
                    }
                    for k in 0..m {
                        let next_k = if k + 1 < m { k + 1 } else { 0 };
                        let a = cell.vertices[k];
                        let b = cell.vertices[next_k];
                        if a >= nv || b >= nv || a == b {
                            summary.dangling_edges += 1;
                            continue;
                        }
                        if finite_stack[k] && finite_stack[next_k] {
                            let (lon1, lat1, cos1) = rad_cos_stack[k];
                            let (lon2, lat2, cos2) = rad_cos_stack[next_k];
                            let len = haversine_km_from_rad_cos(lon1, lat1, cos1, lon2, lat2, cos2);
                            pending_km_stack[pending_km_count] = len;
                            pending_km_count += 1;
                            km_stack[k] = len;
                        }
                    }
                } else {
                    km_heap.clear();
                    km_heap.resize(m, 0.0);
                    xyz_scratch.clear();
                    rad_cos_scratch.clear();
                    rad_cos_scratch.resize(m, (0.0, 0.0, 0.0));
                    finite_scratch.clear();
                    finite_scratch.resize(m, false);
                    for k in 0..m {
                        let vi = cell.vertices[k];
                        if vi >= nv {
                            summary.invalid_vertex_indices += 1;
                            all_indices_valid = false;
                            all_xyz_valid = false;
                            continue;
                        }
                        let p = input.vertices[vi];
                        let finite = p.x.is_finite() && p.y.is_finite();
                        finite_scratch[k] = finite;
                        if finite {
                            let lon_rad = p.x.to_radians();
                            let lat_rad = p.y.to_radians();
                            let (sin_lon, cos_lon) = lon_rad.sin_cos();
                            let (sin_lat, cos_lat) = lat_rad.sin_cos();
                            rad_cos_scratch[k] = (lon_rad, lat_rad, cos_lat);
                            if (-90.0..=90.0).contains(&p.y) {
                                if all_xyz_valid {
                                    xyz_scratch.push([
                                        cos_lat * cos_lon,
                                        cos_lat * sin_lon,
                                        sin_lat,
                                    ]);
                                }
                            } else {
                                all_xyz_valid = false;
                            }
                        } else {
                            all_xyz_valid = false;
                        }
                    }
                    for k in 0..m {
                        let next_k = if k + 1 < m { k + 1 } else { 0 };
                        let a = cell.vertices[k];
                        let b = cell.vertices[next_k];
                        if a >= nv || b >= nv || a == b {
                            summary.dangling_edges += 1;
                            continue;
                        }
                        if finite_scratch[k] && finite_scratch[next_k] {
                            let (lon1, lat1, cos1) = rad_cos_scratch[k];
                            let (lon2, lat2, cos2) = rad_cos_scratch[next_k];
                            let len = haversine_km_from_rad_cos(lon1, lat1, cos1, lon2, lat2, cos2);
                            pending_km_heap.push(len);
                            km_heap[k] = len;
                        }
                    }
                }

                if !options.derive_neighbors_from_edges {
                    for &n in &cell.neighbors {
                        if n >= nc || n == ci {
                            summary.invalid_cell_indices += 1;
                        }
                    }
                }

                let area_result = if all_xyz_valid {
                    let xyz: &[[f64; 3]] = if m <= 16 {
                        &xyz_stack[..m]
                    } else {
                        xyz_scratch.as_slice()
                    };
                    try_spherical_polygon_area_from_units(xyz)
                } else {
                    if !fill_cell_ring(input, cell, &mut ring_buf) {
                        summary.refine_group_mut(cell.refine_level).cell_count += 1;
                        continue;
                    }
                    try_spherical_polygon_area(&ring_buf)
                };

                let spherical = match area_result {
                    Ok(area) => area,
                    Err(SphericalPolygonError::NonFiniteCoordinate { .. }) => {
                        summary.non_finite_cell_count += 1;
                        summary.refine_group_mut(cell.refine_level).cell_count += 1;
                        continue;
                    }
                    Err(SphericalPolygonError::SelfIntersection { .. }) => {
                        summary.self_intersection_count += 1;
                        summary.invalid_polygon_count += 1;
                        if all_indices_valid {
                            summary.defect_cell_indices.push(ci);
                        }
                        summary.refine_group_mut(cell.refine_level).cell_count += 1;
                        continue;
                    }
                    Err(SphericalPolygonError::DegenerateArea) => {
                        summary.zero_area_cell_count += 1;
                        if all_indices_valid {
                            summary.defect_cell_indices.push(ci);
                        }
                        summary.refine_group_mut(cell.refine_level).cell_count += 1;
                        continue;
                    }
                    Err(_) => {
                        summary.invalid_polygon_count += 1;
                        if all_indices_valid {
                            summary.defect_cell_indices.push(ci);
                        }
                        summary.refine_group_mut(cell.refine_level).cell_count += 1;
                        continue;
                    }
                };
                if spherical.winding == SphericalWinding::Clockwise {
                    summary.negative_area_cell_count += 1;
                }
                let area = spherical.minor_sr * EARTH_RADIUS_KM * EARTH_RADIUS_KM;
                if !area.is_finite() || area <= 1.0e-12 {
                    summary.zero_area_cell_count += 1;
                    if all_indices_valid {
                        summary.defect_cell_indices.push(ci);
                    }
                    summary.refine_group_mut(cell.refine_level).cell_count += 1;
                    continue;
                }

                if m <= 16 {
                    for &len in &pending_km_stack[..pending_km_count] {
                        summary.edge_lengths_km.push(len);
                    }
                } else {
                    for len in pending_km_heap {
                        summary.edge_lengths_km.push(len);
                    }
                }

                scales[offset] = area.sqrt();
                summary.areas.push(area);

                let km_lens: &[f64] = if m <= 16 {
                    &km_stack[..m]
                } else {
                    &km_heap[..m]
                };
                let emin = km_lens.iter().copied().fold(f64::INFINITY, f64::min);
                let emax = km_lens.iter().copied().fold(f64::NEG_INFINITY, f64::max);
                let mut maybe_defect = false;
                if emin > 0.0 {
                    let aspect_ratio = emax / emin;
                    summary.aspects.push(aspect_ratio);
                    if emin.is_finite()
                        && emax.is_finite()
                        && aspect_ratio > thresholds.aspect_ratio_warn - DEFECT_SLACK
                    {
                        maybe_defect = true;
                    }
                }
                let edge_cv = Stat5::from_slice(km_lens).cv;
                summary.cell_edge_cvs.push(edge_cv);
                if edge_cv > thresholds.cell_edge_cv_warn - DEFECT_SLACK {
                    maybe_defect = true;
                }

                let area_sr = area / (EARTH_RADIUS_KM * EARTH_RADIUS_KM);
                let perimeter_rad = km_lens.iter().sum::<f64>() / EARTH_RADIUS_KM;
                if perimeter_rad > 0.0 {
                    summary.compactnesses.push(
                        (area_sr * (4.0 * std::f64::consts::PI - area_sr) / perimeter_rad.powi(2))
                            .clamp(0.0, 1.0),
                    );
                }

                let xyz: &[[f64; 3]] = if all_xyz_valid {
                    if m <= 16 {
                        &xyz_stack[..m]
                    } else {
                        xyz_scratch.as_slice()
                    }
                } else if ring_buf.len() <= 16 {
                    for (slot, p) in xyz_stack[..ring_buf.len()].iter_mut().zip(ring_buf.iter()) {
                        *slot = lonlat_to_unit(*p);
                    }
                    &xyz_stack[..ring_buf.len()]
                } else {
                    xyz_scratch.clear();
                    xyz_scratch.extend(ring_buf.iter().map(|p| lonlat_to_unit(*p)));
                    xyz_scratch.as_slice()
                };

                let ideal_deg =
                    (((m as f64 - 2.0) * std::f64::consts::PI + area_sr) / m as f64).to_degrees();
                let mut ang_dev_opt = None;
                if let Some((c_min, c_max, ang_dev)) =
                    interior_angle_stats_xyz(xyz, spherical.winding, ideal_deg)
                {
                    summary.min_angle_deg = summary.min_angle_deg.min(c_min);
                    summary.max_angle_deg = summary.max_angle_deg.max(c_max);
                    let is_boundary_cell = boundary_verts_ref
                        .is_some_and(|bv| cell.vertices.iter().any(|&v| v < bv.len() && bv[v]));
                    if is_boundary_cell {
                        summary.boundary_min_angle_deg = summary.boundary_min_angle_deg.min(c_min);
                        summary.boundary_max_angle_deg = summary.boundary_max_angle_deg.max(c_max);
                    } else {
                        summary.interior_min_angle_deg = summary.interior_min_angle_deg.min(c_min);
                        summary.interior_max_angle_deg = summary.interior_max_angle_deg.max(c_max);
                    }
                    let (cell_win_min, cell_win_max) = if is_boundary_cell {
                        thresholds
                            .boundary_triangle_angle_window_deg
                            .unwrap_or(thresholds.triangle_angle_window_deg)
                    } else {
                        thresholds.triangle_angle_window_deg
                    };
                    summary.angle_deviations_deg.push(ang_dev);
                    ang_dev_opt = Some(ang_dev);
                    if (c_min.is_finite()
                        && (c_min < thresholds.min_angle_warn_deg + DEFECT_SLACK
                            || (m == 3 && c_min < cell_win_min + DEFECT_SLACK)))
                        || (m == 3 && c_max.is_finite() && c_max > cell_win_max - DEFECT_SLACK)
                        || ang_dev > thresholds.angle_deviation_warn_deg - DEFECT_SLACK
                    {
                        maybe_defect = true;
                    }
                } else {
                    maybe_defect = true;
                }
                if maybe_defect && all_indices_valid {
                    summary.defect_cell_indices.push(ci);
                }

                let mut eta_nsr_opt = None;
                if supports_local_shape_metrics_xyz(xyz) {
                    if let Some((eta, nsr)) = triangle_quality(km_lens) {
                        summary.local_shape_metric_sample_count += 1;
                        summary.triangle_etas.push(eta);
                        summary.triangle_nsrs.push(nsr);
                        eta_nsr_opt = Some((eta, nsr));
                    }
                } else {
                    summary.local_shape_metric_excluded_cell_count += 1;
                }

                let group = summary.refine_group_mut(cell.refine_level);
                group.cell_count += 1;
                group.areas.push(area);
                group.edge_cvs.push(edge_cv);
                if let Some(ang_dev) = ang_dev_opt {
                    group.angle_deviations.push(ang_dev);
                }
                if let Some((eta, nsr)) = eta_nsr_opt {
                    group.triangle_etas.push(eta);
                    group.triangle_nsrs.push(nsr);
                }
            }

            summary
        })
        .collect();

    let mut areas = Stat5Accumulator::default();
    let mut edge_lengths_km = Stat5Accumulator::default();
    let mut cell_edge_cvs = Stat5Accumulator::default();
    let mut angle_deviations = Stat5Accumulator::default();
    let mut triangle_etas = Stat5Accumulator::default();
    let mut triangle_nsrs = Stat5Accumulator::default();
    let mut aspects = Stat5Accumulator::default();
    let mut compactnesses = Stat5Accumulator::default();
    let mut min_angle = f64::INFINITY;
    let mut max_angle = f64::NEG_INFINITY;
    let mut interior_min_angle = f64::INFINITY;
    let mut interior_max_angle = f64::NEG_INFINITY;
    let mut boundary_min_angle = f64::INFINITY;
    let mut boundary_max_angle = f64::NEG_INFINITY;
    let mut triangle_mesh_all_len3 = nc > 0;
    let mut defect_cell_indices = Vec::new();
    let mut refine_groups: std::collections::BTreeMap<Option<u32>, RefineLevelAccumulator> =
        std::collections::BTreeMap::new();

    for summary in chunk_results {
        topo.abnormal_polygon_edge_count += summary.abnormal_polygon_edge_count;
        topo.triangle_cell_count += summary.triangle_cell_count;
        topo.quadrilateral_cell_count += summary.quadrilateral_cell_count;
        topo.pentagon_cell_count += summary.pentagon_cell_count;
        topo.hexagon_cell_count += summary.hexagon_cell_count;
        topo.heptagon_cell_count += summary.heptagon_cell_count;
        topo.other_polygon_cell_count += summary.other_polygon_cell_count;
        topo.invalid_vertex_index_count += summary.invalid_vertex_indices;
        topo.dangling_edge_count += summary.dangling_edges;
        topo.invalid_cell_index_count += summary.invalid_cell_indices;
        geom.non_finite_cell_count += summary.non_finite_cell_count;
        geom.self_intersection_count += summary.self_intersection_count;
        geom.invalid_polygon_count += summary.invalid_polygon_count;
        geom.zero_area_cell_count += summary.zero_area_cell_count;
        geom.negative_area_cell_count += summary.negative_area_cell_count;
        geom.local_shape_metric_sample_count += summary.local_shape_metric_sample_count;
        geom.local_shape_metric_excluded_cell_count +=
            summary.local_shape_metric_excluded_cell_count;
        triangle_mesh_all_len3 &= summary.triangle_mesh_all_len3;
        defect_cell_indices.extend(summary.defect_cell_indices);

        areas.merge(&summary.areas);
        edge_lengths_km.merge(&summary.edge_lengths_km);
        cell_edge_cvs.merge(&summary.cell_edge_cvs);
        angle_deviations.merge(&summary.angle_deviations_deg);
        triangle_etas.merge(&summary.triangle_etas);
        triangle_nsrs.merge(&summary.triangle_nsrs);
        aspects.merge(&summary.aspects);
        compactnesses.merge(&summary.compactnesses);
        min_angle = min_angle.min(summary.min_angle_deg);
        max_angle = max_angle.max(summary.max_angle_deg);
        interior_min_angle = interior_min_angle.min(summary.interior_min_angle_deg);
        interior_max_angle = interior_max_angle.max(summary.interior_max_angle_deg);
        boundary_min_angle = boundary_min_angle.min(summary.boundary_min_angle_deg);
        boundary_max_angle = boundary_max_angle.max(summary.boundary_max_angle_deg);
        if let Some(g) = summary.refine_none {
            refine_groups.entry(None).or_default().merge(g);
        }
        for (idx, acc_opt) in summary.refine_small.into_iter().enumerate() {
            if let Some(g) = acc_opt {
                refine_groups.entry(Some(idx as u32)).or_default().merge(g);
            }
        }
        for (level, g) in summary.refine_overflow {
            refine_groups.entry(Some(level)).or_default().merge(g);
        }
    }

    if timing_enabled {
        eprintln!(
            "earthmesh_quality: cmrc_timing phase=quality_geom_cells elapsed_ms={}",
            phase_started.elapsed().as_millis()
        );
        eprintln!(
            "earthmesh_quality: cmrc_timing phase=quality_edge_table elapsed_ms={edge_table_ms}"
        );
        phase_started = Instant::now();
    }

    geom.edge_count = edge_table.len();
    geom.cell_area = areas.finish();
    geom.cell_area_ratio = if geom.cell_area.min > 0.0 {
        geom.cell_area.max / geom.cell_area.min
    } else {
        0.0
    };
    geom.edge_length_km = edge_lengths_km.finish();
    geom.cell_edge_length_cv = cell_edge_cvs.finish();
    geom.angle_deviation_deg = angle_deviations.finish_or_nan();
    geom.triangle_eta = triangle_etas.finish_or_nan();
    geom.triangle_nsr = triangle_nsrs.finish_or_nan();
    geom.aspect_ratio = aspects.finish();
    geom.compactness = compactnesses.finish_or_nan();
    geom.min_angle_deg = if min_angle.is_finite() {
        min_angle
    } else {
        f64::NAN
    };
    geom.max_angle_deg = if max_angle.is_finite() {
        max_angle
    } else {
        f64::NAN
    };

    let pre = topology::PrecomputedTopology::compute(input, &edge_table);

    if timing_enabled {
        eprintln!(
            "earthmesh_quality: cmrc_timing phase=quality_precomputed_topo elapsed_ms={}",
            phase_started.elapsed().as_millis()
        );
        phase_started = Instant::now();
    }

    topo.duplicate_edge_count = pre.duplicate_edge_count;
    topo.boundary_edge_count = pre.boundary.edge_count;
    topo.boundary_loop_count = pre.boundary.loops.len();
    topo.boundary_vertex_degree_violation_count = pre.boundary.invalid_vertex_degrees.len();
    topo.misoriented_shared_edge_count = pre.misoriented_shared_edge_count;
    topo.euler_characteristic = pre.euler;
    topo.expected_euler_characteristic = options.expected_euler_characteristic;
    topo.euler_characteristic_mismatch_count = usize::from(
        options
            .expected_euler_characteristic
            .is_some_and(|expected| expected != topo.euler_characteristic),
    );
    topo.connected_component_count = pre.components;
    topo.non_manifold_vertex_fan_count = pre.non_manifold_fans.len();

    let (
        orphan_cell_count,
        neighbor_degree_mismatch_count,
        neighbor_reciprocity_failure_count,
        derived_invalid_cell_indices,
        max_adj_ratio,
        transition_continuity_warning_count,
        isolated_refined_cell_count,
        has_level_jump,
    ) = if options.derive_neighbors_from_edges {
        if nc == 0 {
            (0, 0, 0, 0, 0.0f64, 0, 0, false)
        } else {
            let cell_flags: Vec<AtomicU8> =
                (0..nc).into_par_iter().map(|_| AtomicU8::new(0)).collect();
            let (max_adj_ratio, mut warn_pairs, has_level_jump) = edge_table
                .edges
                .par_chunks(4096)
                .fold(
                    || (0.0f64, Vec::<(u32, u32)>::new(), false),
                    |(mut local_max, mut local_warn, mut local_jump), chunk| {
                        for e in chunk {
                            match e.count() {
                                0 | 1 => {}
                                2 => {
                                    let c0 = e.first_cell as usize;
                                    let c1 = e.second_cell() as usize;
                                    if c0 == c1 {
                                        set_cflag(&cell_flags, c0, CFLAG_SELF_EDGE);
                                        continue;
                                    }
                                    set_cflag(
                                        &cell_flags,
                                        c0,
                                        CFLAG_HAS_OTHER_CELL | CFLAG_HAS_DERIVED_NB,
                                    );
                                    set_cflag(
                                        &cell_flags,
                                        c1,
                                        CFLAG_HAS_OTHER_CELL | CFLAG_HAS_DERIVED_NB,
                                    );
                                    let (lo, hi) = if c0 < c1 { (c0, c1) } else { (c1, c0) };
                                    if input.cells[lo].vertices.len() >= 3 {
                                        let (here, there) = (cell_scales[lo], cell_scales[hi]);
                                        if here.is_finite() && there.is_finite() {
                                            let ratio = here.max(there) / here.min(there);
                                            local_max = local_max.max(ratio);
                                            if ratio > thresholds.max_adjacent_resolution_ratio_warn
                                            {
                                                local_warn.push((lo as u32, hi as u32));
                                            }
                                        }
                                    }
                                    let la = input.cells[c0].refine_level;
                                    let lb = input.cells[c1].refine_level;
                                    if let (Some(a), Some(b)) = (la, lb) {
                                        if a.abs_diff(b) > 1 {
                                            local_jump = true;
                                        }
                                    }
                                    if let Some(a) = la {
                                        if a > 0 && lb.is_none_or(|b| b >= a) {
                                            set_cflag(&cell_flags, c0, CFLAG_NOT_ISOLATED_REFINED);
                                        }
                                    }
                                    if let Some(b) = lb {
                                        if b > 0 && la.is_none_or(|a| a >= b) {
                                            set_cflag(&cell_flags, c1, CFLAG_NOT_ISOLATED_REFINED);
                                        }
                                    }
                                }
                                n => {
                                    let start = e.overflow_start() as usize;
                                    let cells =
                                        &edge_table.overflow_cells[start..start + n as usize];
                                    if cells.iter().any(|&c| c != cells[0]) {
                                        for &c in cells {
                                            set_cflag(
                                                &cell_flags,
                                                c as usize,
                                                CFLAG_HAS_OTHER_CELL,
                                            );
                                        }
                                    }
                                    for (idx, &a) in cells.iter().enumerate() {
                                        let Some(la) = input
                                            .cells
                                            .get(a as usize)
                                            .and_then(|c| c.refine_level)
                                        else {
                                            continue;
                                        };
                                        for &b in &cells[idx + 1..] {
                                            if a == b {
                                                continue;
                                            }
                                            if input
                                                .cells
                                                .get(b as usize)
                                                .and_then(|c| c.refine_level)
                                                .is_some_and(|lb| la.abs_diff(lb) > 1)
                                            {
                                                local_jump = true;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                        (local_max, local_warn, local_jump)
                    },
                )
                .reduce(
                    || (0.0f64, Vec::new(), false),
                    |(m1, mut w1, j1), (m2, mut w2, j2)| {
                        if w1.len() < w2.len() {
                            w2.extend(w1);
                            (m1.max(m2), w2, j1 || j2)
                        } else {
                            w1.extend(w2);
                            (m1.max(m2), w1, j1 || j2)
                        }
                    },
                );
            if !warn_pairs.is_empty() {
                warn_pairs.par_sort_unstable();
                warn_pairs.dedup();
            }
            let warn_cnt = warn_pairs.len();
            let (orphan_cnt, self_edge_cells, isolated_cnt) = (0..nc)
                .into_par_iter()
                .fold(
                    || (0usize, 0usize, 0usize),
                    |mut acc, ci| {
                        let cell = &input.cells[ci];
                        if cell.vertices.len() < 3 {
                            return acc;
                        }
                        let f = cell_flags[ci].load(Ordering::Relaxed);
                        if (f & CFLAG_HAS_OTHER_CELL) == 0 {
                            acc.0 += 1;
                        }
                        if (f & CFLAG_SELF_EDGE) != 0 {
                            acc.1 += 1;
                        }
                        if (f & CFLAG_HAS_DERIVED_NB) != 0
                            && (f & CFLAG_NOT_ISOLATED_REFINED) == 0
                            && cell.refine_level.is_some_and(|la| la > 0)
                        {
                            acc.2 += 1;
                        }
                        acc
                    },
                )
                .reduce(
                    || (0usize, 0usize, 0usize),
                    |a, b| (a.0 + b.0, a.1 + b.1, a.2 + b.2),
                );
            (
                orphan_cnt,
                0,
                0,
                self_edge_cells,
                max_adj_ratio,
                warn_cnt,
                isolated_cnt,
                has_level_jump,
            )
        }
    } else {
        let r = (0..nc)
            .into_par_iter()
            .fold(
                || (0usize, 0usize, 0usize, 0usize, 0.0f64, 0usize, 0usize),
                |mut acc, ci| {
                    let cell = &input.cells[ci];
                    let m = cell.vertices.len();

                    // orphan cells: share no edge with any other cell
                    if m >= 3 {
                        let shares = (0..m).any(|k| {
                            let a = cell.vertices[k];
                            let b = cell.vertices[(k + 1) % m];
                            a < nv
                                && b < nv
                                && a != b
                                && edge_table
                                    .get(a, b)
                                    .is_some_and(|e| edge_table.entry_has_other_cell(e, ci))
                        });
                        if !shares {
                            acc.0 += 1;
                        }
                    }

                    // Closed-cell adjacency sanity
                    if m >= 3 {
                        let mismatch = if m <= 16 && cell.neighbors.len() <= 16 {
                            let mut derived = [0usize; 16];
                            let mut dlen = 0usize;
                            let mut closed = true;
                            for k in 0..m {
                                let a = cell.vertices[k];
                                let b = cell.vertices[(k + 1) % m];
                                if a >= nv || b >= nv || a == b {
                                    closed = false;
                                    break;
                                }
                                let Some(entry) = edge_table.get(a, b) else {
                                    closed = false;
                                    break;
                                };
                                let Some(other) = edge_table.entry_single_other_cell(entry, ci)
                                else {
                                    closed = false;
                                    break;
                                };
                                if !derived[..dlen].contains(&other) {
                                    derived[dlen] = other;
                                    dlen += 1;
                                }
                            }
                            if closed {
                                derived[..dlen].sort_unstable();
                                let mut declared = [0usize; 16];
                                let mut nlen = 0usize;
                                for &nb in &cell.neighbors {
                                    if nb < nc && nb != ci {
                                        declared[nlen] = nb;
                                        nlen += 1;
                                    }
                                }
                                declared[..nlen].sort_unstable();
                                let mut dedup_len = 0usize;
                                for i in 0..nlen {
                                    if dedup_len == 0 || declared[i] != declared[dedup_len - 1] {
                                        declared[dedup_len] = declared[i];
                                        dedup_len += 1;
                                    }
                                }
                                declared[..dedup_len] != derived[..dlen]
                            } else {
                                false
                            }
                        } else {
                            let mut derived = Vec::new();
                            let mut closed = true;
                            for k in 0..m {
                                let a = cell.vertices[k];
                                let b = cell.vertices[(k + 1) % m];
                                if a >= nv || b >= nv || a == b {
                                    closed = false;
                                    break;
                                }
                                let Some(entry) = edge_table.get(a, b) else {
                                    closed = false;
                                    break;
                                };
                                let Some(other) = edge_table.entry_single_other_cell(entry, ci)
                                else {
                                    closed = false;
                                    break;
                                };
                                if !derived.contains(&other) {
                                    derived.push(other);
                                }
                            }
                            if closed {
                                derived.sort_unstable();
                                let mut declared: Vec<usize> = cell
                                    .neighbors
                                    .iter()
                                    .copied()
                                    .filter(|&nb| nb < nc && nb != ci)
                                    .collect();
                                declared.sort_unstable();
                                declared.dedup();
                                declared != derived
                            } else {
                                false
                            }
                        };
                        if mismatch {
                            acc.1 += 1;
                        }
                    }

                    // Neighbor reciprocity plus the physical resolution jump across each shared edge.
                    for &nb in &cell.neighbors {
                        if nb >= nc {
                            continue;
                        }
                        if !input.cells[nb].neighbors.contains(&ci) {
                            acc.2 += 1;
                        }
                        if nb > ci {
                            let (here, there) = (cell_scales[ci], cell_scales[nb]);
                            if here.is_finite() && there.is_finite() {
                                let ratio = here.max(there) / here.min(there);
                                acc.4 = acc.4.max(ratio);
                                if ratio > thresholds.max_adjacent_resolution_ratio_warn {
                                    acc.5 += 1;
                                }
                            }
                        }
                    }

                    if let Some(la) = cell.refine_level {
                        if la > 0
                            && !cell.neighbors.is_empty()
                            && cell.neighbors.iter().all(|&nb| {
                                input
                                    .cells
                                    .get(nb)
                                    .and_then(|c| c.refine_level)
                                    .map(|lb| lb < la)
                                    .unwrap_or(false)
                            })
                        {
                            acc.6 += 1;
                        }
                    }
                    acc
                },
            )
            .reduce(
                || (0usize, 0usize, 0usize, 0usize, 0.0f64, 0usize, 0usize),
                |a, b| {
                    (
                        a.0 + b.0,
                        a.1 + b.1,
                        a.2 + b.2,
                        a.3 + b.3,
                        a.4.max(b.4),
                        a.5 + b.5,
                        a.6 + b.6,
                    )
                },
            );
        (r.0, r.1, r.2, r.3, r.4, r.5, r.6, false)
    };
    if timing_enabled {
        eprintln!(
            "earthmesh_quality: cmrc_timing phase=quality_derived_edge_scan elapsed_ms={}",
            phase_started.elapsed().as_millis()
        );
        phase_started = Instant::now();
    }

    topo.orphan_cell_count = orphan_cell_count;
    topo.neighbor_degree_mismatch_count = neighbor_degree_mismatch_count;
    topo.neighbor_reciprocity_failure_count = neighbor_reciprocity_failure_count;
    topo.invalid_cell_index_count += derived_invalid_cell_indices;
    topo.max_adjacent_resolution_ratio = max_adj_ratio;
    topo.transition_continuity_warning_count = transition_continuity_warning_count;
    topo.isolated_refined_cell_count = isolated_refined_cell_count;

    let refine_level_groups: Vec<RefineLevelQualitySummary> = refine_groups
        .into_iter()
        .map(|(level, acc)| acc.finish(level))
        .collect();
    let split_angles = SplitTriangleAngles {
        interior_min: interior_min_angle,
        interior_max: interior_max_angle,
        boundary_min: boundary_min_angle,
        boundary_max: boundary_max_angle,
    };
    let (gates, worst_cells, repair_cells, gate_verdict) = evaluate_with_candidates(
        input,
        &geom,
        &topo,
        &refine_level_groups,
        thresholds,
        Some((triangle_mesh_all_len3, &defect_cell_indices)),
        boundary_verts_ref,
        split_angles,
        Some(&edge_table),
    );
    if timing_enabled {
        eprintln!(
            "earthmesh_quality: cmrc_timing phase=quality_evaluate_and_worst elapsed_ms={} candidates={}",
            phase_started.elapsed().as_millis(),
            defect_cell_indices.len()
        );
        phase_started = Instant::now();
    }

    // Run the detailed topology validator and fold its worst severity into the
    // verdict (catastrophic connectivity = Fail; transition degradation = Warn).
    let validator = topology::MeshTopologyValidator::new(input);
    let topology_issues = if options.derive_neighbors_from_edges {
        let none_level_cells = refine_level_groups
            .iter()
            .find(|g| g.refine_level.is_none())
            .map_or(0, |g| g.cell_count);
        let cell_basics_clean = topo.invalid_vertex_index_count == 0
            && topo.dangling_edge_count == 0
            && topo.abnormal_polygon_edge_count == 0
            && (none_level_cells == 0 || none_level_cells == nc);
        validator.validate_derived_topology_from_precomputed_with_known(
            &edge_table,
            &pre,
            topology::KnownDerivedValidationSummary {
                cell_basics_clean,
                orphan_cell_count: Some(orphan_cell_count),
                has_transition_discontinuity: Some(has_level_jump),
            },
        )
    } else {
        validator.validate_all_from_precomputed(&edge_table, &pre)
    };
    if timing_enabled {
        eprintln!(
            "earthmesh_quality: cmrc_timing phase=quality_topology_validate elapsed_ms={}",
            phase_started.elapsed().as_millis()
        );
    }
    let validator_level = match topology::worst_severity(&topology_issues) {
        Some(topology::Severity::Fail) => QualityLevel::Fail,
        Some(topology::Severity::Warn) => QualityLevel::Warn,
        None => QualityLevel::Pass,
    };
    let verdict = gate_verdict.worse(validator_level);

    let cell_view = if triangle_mesh_all_len3 { "tri" } else { "hex" };
    let operators = operators::compute_universal_operator_metrics(input, cell_view);

    MeshQualityReport {
        mesh_name: String::new(),
        cell_view: String::new(),
        tool_version: env!("CARGO_PKG_VERSION").to_string(),
        geometry: geom,
        topology: topo,
        refine_level_groups,
        hfield: None,
        adaptive: None,
        gates,
        worst_cells,
        repair_cells,
        topology_issues,
        operators,
        verdict,
    }
}

fn level_counts_from_map(map: std::collections::BTreeMap<u32, usize>) -> Vec<LevelCount> {
    map.into_iter()
        .map(|(level, count)| LevelCount { level, count })
        .collect()
}

/// Compute h-field diagnostics from per-cell target levels plus actual
/// refinement levels carried by [`QualityCell::refine_level`].
///
/// `target_levels[i]` is interpreted as the h-field target for `input.cells[i]`.
/// Extra targets are reported and ignored; missing target/actual values are
/// counted separately and included in the mismatch total when only one side is
/// present.
pub fn compute_hfield_diagnostics(
    input: &QualityMeshInput,
    target_levels: &[u32],
    config: HfieldConfigDiagnostics,
) -> HfieldDiagnostics {
    use std::collections::{BTreeMap, BTreeSet};

    let cell_count = input.cells.len();
    let mut target_hist = BTreeMap::<u32, usize>::new();
    let mut actual_hist = BTreeMap::<u32, usize>::new();

    for &level in target_levels.iter().take(cell_count) {
        *target_hist.entry(level).or_default() += 1;
    }
    for cell in &input.cells {
        if let Some(level) = cell.refine_level {
            *actual_hist.entry(level).or_default() += 1;
        }
    }

    let missing_target_level_count = cell_count.saturating_sub(target_levels.len());
    let extra_target_level_count = target_levels.len().saturating_sub(cell_count);
    let missing_actual_refine_level_count = input
        .cells
        .iter()
        .filter(|cell| cell.refine_level.is_none())
        .count();

    let mut target_actual_mismatch_count = 0usize;
    let mut target_above_actual_count = 0usize;
    let mut actual_above_target_count = 0usize;
    let mut max_target_actual_delta = 0u32;

    for (ci, cell) in input.cells.iter().enumerate() {
        match (target_levels.get(ci).copied(), cell.refine_level) {
            (Some(target), Some(actual)) => {
                if target != actual {
                    target_actual_mismatch_count += 1;
                    if target > actual {
                        target_above_actual_count += 1;
                    } else {
                        actual_above_target_count += 1;
                    }
                    max_target_actual_delta = max_target_actual_delta.max(target.abs_diff(actual));
                }
            }
            (Some(_), None) | (None, Some(_)) => {
                target_actual_mismatch_count += 1;
            }
            (None, None) => {}
        }
    }

    let mut pairs = BTreeSet::<(usize, usize)>::new();
    for (ci, cell) in input.cells.iter().enumerate() {
        for &nb in &cell.neighbors {
            if nb < cell_count && nb != ci {
                pairs.insert((ci.min(nb), ci.max(nb)));
            }
        }
    }

    let mut max_adjacent_target_level_jump = 0u32;
    let mut target_level_jump_gt_one_count = 0usize;
    let mut max_adjacent_actual_level_jump = 0u32;
    let mut actual_level_jump_gt_one_count = 0usize;
    for (a, b) in pairs {
        if let (Some(la), Some(lb)) = (target_levels.get(a), target_levels.get(b)) {
            let diff = la.abs_diff(*lb);
            max_adjacent_target_level_jump = max_adjacent_target_level_jump.max(diff);
            if diff > 1 {
                target_level_jump_gt_one_count += 1;
            }
        }
        if let (Some(la), Some(lb)) = (input.cells[a].refine_level, input.cells[b].refine_level) {
            let diff = la.abs_diff(lb);
            max_adjacent_actual_level_jump = max_adjacent_actual_level_jump.max(diff);
            if diff > 1 {
                actual_level_jump_gt_one_count += 1;
            }
        }
    }

    HfieldDiagnostics {
        config,
        cell_count,
        target_level_distribution: level_counts_from_map(target_hist),
        actual_refine_level_distribution: level_counts_from_map(actual_hist),
        missing_target_level_count,
        extra_target_level_count,
        missing_actual_refine_level_count,
        target_actual_mismatch_count,
        target_above_actual_count,
        actual_above_target_count,
        max_target_actual_delta,
        max_adjacent_target_level_jump,
        target_level_jump_gt_one_count,
        max_adjacent_actual_level_jump,
        actual_level_jump_gt_one_count,
    }
}

/// Attach h-field diagnostics and warn only for unmet demand, missing mappings,
/// or discontinuous levels. Conforming refinement may legitimately place a
/// cell one level above its sampled target; that safe over-refinement remains
/// observable in `actual_above_target_count` but is not a quality violation.
/// Reconcile what the point+radius route asked for against what it delivered.
///
/// Computed through the h-field routine because the question is the same one;
/// only the configuration and the per-pass counts differ. Keeping one
/// implementation is what makes the two backends answerable in the same terms.
pub fn compute_adaptive_diagnostics(
    input: &QualityMeshInput,
    target_levels: &[u32],
    config: AdaptiveConfigDiagnostics,
) -> AdaptiveDiagnostics {
    let shared = compute_hfield_diagnostics(
        input,
        target_levels,
        HfieldConfigDiagnostics {
            enabled: config.enabled,
            g: None,
            max_level: config.max_level,
            base_m: config.base_m,
        },
    );
    AdaptiveDiagnostics {
        enabled: config.enabled,
        max_level: config.max_level,
        base_m: config.base_m,
        coastline: config.coastline,
        pass_count: config.pass_count,
        deepest_level: config.deepest_level,
        stopped_on_empty_demand: config.stopped_on_empty_demand,
        circle_count: config.circle_count,
        cell_count: shared.cell_count,
        target_level_distribution: shared.target_level_distribution,
        actual_refine_level_distribution: shared.actual_refine_level_distribution,
        missing_target_level_count: shared.missing_target_level_count,
        extra_target_level_count: shared.extra_target_level_count,
        missing_actual_refine_level_count: shared.missing_actual_refine_level_count,
        target_actual_mismatch_count: shared.target_actual_mismatch_count,
        target_above_actual_count: shared.target_above_actual_count,
        actual_above_target_count: shared.actual_above_target_count,
        max_target_actual_delta: shared.max_target_actual_delta,
        max_adjacent_target_level_jump: shared.max_adjacent_target_level_jump,
        target_level_jump_gt_one_count: shared.target_level_jump_gt_one_count,
        max_adjacent_actual_level_jump: shared.max_adjacent_actual_level_jump,
        actual_level_jump_gt_one_count: shared.actual_level_jump_gt_one_count,
        actual_refine_levels_recorded: input.cells.iter().any(|cell| cell.refine_level.is_some()),
    }
}

/// Attach the point+radius diagnostics and the gate that reads them.
///
/// Only one thing is gated, and the reason is measured. A circle has a hard
/// edge, so cells whose centre sits just inside one and which Method-C cannot
/// legally refine are a fixed feature of the geometry, not a defect: on a real
/// two-level coastal run, 97 of 1017 cells asked for the deeper level and came
/// back one short, and `max_target_actual_delta` was 1 — every shortfall was
/// exactly one level, which is what a boundary produces. Warning on any
/// shortfall would warn on every run, and a gate that always fires is a gate
/// nobody reads.
///
/// Falling short by *more* than one level cannot be explained that way, so that
/// is what fires. The counts are reported either way, for anyone comparing runs
/// or comparing this route against the h-field.
pub fn attach_adaptive_diagnostics(
    report: &mut MeshQualityReport,
    input: &QualityMeshInput,
    target_levels: &[u32],
    config: AdaptiveConfigDiagnostics,
) {
    // The per-cell targets come from the passes that ran, so a run that asked
    // for a deeper level and stopped short of it reconciles clean against
    // itself: Method-C keeps the levels it could nest and ends at the first it
    // cannot. A 1000 km circle at two levels on a 200 km global grid stopped at
    // level 1 and passed every gate. Compare the depth asked with the depth
    // reached instead; a loop that ended because nothing asked for more is the
    // normal short run and does not count.
    let unreached_levels = match (config.max_level, config.deepest_level) {
        (Some(asked), Some(reached)) if !config.stopped_on_empty_demand => {
            asked.saturating_sub(reached) as usize
        }
        _ => 0,
    };
    let diagnostics = compute_adaptive_diagnostics(input, target_levels, config);
    let short_by_more_than_one = input
        .cells
        .iter()
        .zip(target_levels)
        .any(|(cell, &target)| {
            cell.refine_level
                .is_some_and(|actual| target.saturating_sub(actual) > 1)
        });
    let mut add_gate = |metric: &str, value: usize, detail: &str| {
        let level = if value > 0 {
            QualityLevel::Warn
        } else {
            QualityLevel::Pass
        };
        report.gates.push(GateResult {
            metric: metric.to_string(),
            value: value as f64,
            level,
            detail: detail.to_string(),
        });
        report.verdict = report.verdict.worse(level);
    };
    add_gate(
        "adaptive_target_short_by_more_than_one_level",
        usize::from(short_by_more_than_one),
        "a circle asked for a level the mesh missed by more than one, which a \
         hard circle edge cannot explain",
    );
    add_gate(
        "adaptive_requested_level_not_reached",
        unreached_levels,
        "levels short of the depth the run asked for, while the demand still asked \
         for more: the backend stopped at the depth it could build",
    );
    // A mesh with no actual level anywhere was not built by a backend that
    // records one, so the reconciliation is unmeasured rather than failed:
    // counting every cell as missing turned one absent field into a warning the
    // size of the mesh. A mesh with some levels and not others is incomplete,
    // and still warns.
    if diagnostics.actual_refine_levels_recorded {
        add_gate(
            "adaptive_missing_level_count",
            diagnostics.missing_target_level_count
                + diagnostics.extra_target_level_count
                + diagnostics.missing_actual_refine_level_count,
            "point+radius target/actual level mapping is incomplete",
        );
    } else {
        add_gate(
            "adaptive_missing_level_count",
            diagnostics.missing_target_level_count + diagnostics.extra_target_level_count,
            "point+radius target levels only: this mesh records no per-cell actual \
             refinement level, so target/actual reconciliation was not measured",
        );
    }
    add_gate(
        "adaptive_actual_level_jump_gt_one_count",
        diagnostics.actual_level_jump_gt_one_count,
        "adjacent actual refinement level jump > 1",
    );
    report.adaptive = Some(diagnostics);
}

pub fn attach_hfield_diagnostics(
    report: &mut MeshQualityReport,
    input: &QualityMeshInput,
    target_levels: &[u32],
    config: HfieldConfigDiagnostics,
) {
    let diagnostics = compute_hfield_diagnostics(input, target_levels, config);
    let mut add_gate = |metric: &str, value: usize, detail: &str| {
        let level = if value > 0 {
            QualityLevel::Warn
        } else {
            QualityLevel::Pass
        };
        report.gates.push(GateResult {
            metric: metric.to_string(),
            value: value as f64,
            level,
            detail: detail.to_string(),
        });
        report.verdict = report.verdict.worse(level);
    };
    add_gate(
        "hfield_target_above_actual_count",
        diagnostics.target_above_actual_count,
        "h-field target level exceeds actual refinement level",
    );
    add_gate(
        "hfield_missing_level_count",
        diagnostics.missing_target_level_count
            + diagnostics.extra_target_level_count
            + diagnostics.missing_actual_refine_level_count,
        "h-field target/actual level mapping is incomplete",
    );
    add_gate(
        "hfield_target_level_jump_gt_one_count",
        diagnostics.target_level_jump_gt_one_count,
        "adjacent h-field target level jump > 1",
    );
    add_gate(
        "hfield_actual_level_jump_gt_one_count",
        diagnostics.actual_level_jump_gt_one_count,
        "adjacent actual refinement level jump > 1",
    );
    report.hfield = Some(diagnostics);
}

#[derive(Clone, Copy, Debug)]
struct SplitTriangleAngles {
    interior_min: f64,
    interior_max: f64,
    boundary_min: f64,
    boundary_max: f64,
}

impl Default for SplitTriangleAngles {
    fn default() -> Self {
        Self {
            interior_min: f64::INFINITY,
            interior_max: f64::NEG_INFINITY,
            boundary_min: f64::INFINITY,
            boundary_max: f64::NEG_INFINITY,
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn evaluate_with_candidates(
    input: &QualityMeshInput,
    geom: &GeometryMetrics,
    topo: &TopologyMetrics,
    refine_level_groups: &[RefineLevelQualitySummary],
    th: &QualityThresholds,
    worst_candidates: Option<(bool, &[usize])>,
    boundary_verts: Option<&[bool]>,
    split: SplitTriangleAngles,
    edge_table: Option<&topology::CompactEdgeTable>,
) -> (
    Vec<GateResult>,
    Vec<WorstCell>,
    Vec<WorstCell>,
    QualityLevel,
) {
    let mut gates = Vec::new();
    let mut push = |metric: &str, value: f64, level: QualityLevel, detail: &str| {
        gates.push(GateResult {
            metric: metric.to_string(),
            value,
            level,
            detail: detail.to_string(),
        });
    };

    push(
        "cell_count",
        geom.cell_count as f64,
        if geom.cell_count == 0 {
            QualityLevel::Fail
        } else {
            QualityLevel::Pass
        },
        if geom.cell_count == 0 {
            "mesh contains no cells"
        } else {
            ""
        },
    );

    // Catastrophic topology -> Fail.
    for (name, count) in [
        (
            "invalid_vertex_index_count",
            topo.invalid_vertex_index_count,
        ),
        ("invalid_cell_index_count", topo.invalid_cell_index_count),
        ("duplicate_edge_count", topo.duplicate_edge_count),
        ("dangling_edge_count", topo.dangling_edge_count),
        (
            "misoriented_shared_edge_count",
            topo.misoriented_shared_edge_count,
        ),
        (
            "neighbor_degree_mismatch_count",
            topo.neighbor_degree_mismatch_count,
        ),
        ("orphan_cell_count", topo.orphan_cell_count),
        (
            "neighbor_reciprocity_failure_count",
            topo.neighbor_reciprocity_failure_count,
        ),
        (
            "abnormal_polygon_edge_count",
            topo.abnormal_polygon_edge_count,
        ),
        // A rim passes through each of its vertices once, so any other degree
        // is a boundary that branches or pinches -- malformed in the same way
        // the other entries here are, not a matter of degree.
        (
            "boundary_vertex_degree_violation_count",
            topo.boundary_vertex_degree_violation_count,
        ),
        ("self_intersection_count", geom.self_intersection_count),
        ("invalid_polygon_count", geom.invalid_polygon_count),
        ("zero_area_cell_count", geom.zero_area_cell_count),
        ("negative_area_cell_count", geom.negative_area_cell_count),
        ("non_finite_cell_count", geom.non_finite_cell_count),
    ] {
        push(
            name,
            count as f64,
            if count > 0 {
                QualityLevel::Fail
            } else {
                QualityLevel::Pass
            },
            if count > 0 {
                "catastrophic topology/geometry error"
            } else {
                ""
            },
        );
    }

    if let Some(expected) = topo.expected_euler_characteristic {
        let mismatch = topo.euler_characteristic != expected;
        push(
            "euler_characteristic",
            topo.euler_characteristic as f64,
            if mismatch {
                QualityLevel::Fail
            } else {
                QualityLevel::Pass
            },
            if mismatch {
                "measured Euler characteristic differs from the explicit domain expectation"
            } else {
                "matches the explicit domain expectation"
            },
        );
    }

    // Suspicious geometry degradation -> Warn (fail only when extreme). An
    // all-triangle mesh is held to a hard window on both ends instead.
    let triangle_mesh = geom.cell_count > 0 && topo.triangle_cell_count == geom.cell_count;
    let (window_min, window_max) = th.triangle_angle_window_deg;
    let two_tier_window = th.boundary_triangle_angle_window_deg;
    let min_angle_level = if !geom.min_angle_deg.is_finite() {
        QualityLevel::Pass
    } else if geom.min_angle_deg < th.min_angle_fail_deg {
        QualityLevel::Fail
    } else if triangle_mesh {
        let fails_window = if let Some((b_min, _)) = two_tier_window {
            (split.interior_min.is_finite() && split.interior_min < window_min)
                || (split.boundary_min.is_finite() && split.boundary_min < b_min)
        } else {
            geom.min_angle_deg < window_min
        };
        if fails_window {
            QualityLevel::Fail
        } else if geom.min_angle_deg < th.min_angle_warn_deg {
            QualityLevel::Warn
        } else {
            QualityLevel::Pass
        }
    } else if geom.min_angle_deg < th.min_angle_warn_deg {
        QualityLevel::Warn
    } else {
        QualityLevel::Pass
    };
    let min_angle_detail = if !geom.min_angle_deg.is_finite() {
        "N/A: no valid spherical corner-angle sample".to_string()
    } else if triangle_mesh {
        if let Some((b_min, b_max)) = two_tier_window {
            format!(
                "smallest interior angle; two-tier snapped windows: interior [{window_min}, {window_max}] deg, boundary-snapped [{b_min}, {b_max}] deg"
            )
        } else {
            "smallest interior angle; triangles must stay within the hard angle window".to_string()
        }
    } else {
        "smallest interior angle".to_string()
    };
    push(
        "min_angle_deg",
        geom.min_angle_deg,
        min_angle_level,
        &min_angle_detail,
    );
    if triangle_mesh && geom.max_angle_deg.is_finite() {
        let max_angle_level = if let Some((_, b_max)) = two_tier_window {
            if (split.interior_max.is_finite() && split.interior_max > window_max)
                || (split.boundary_max.is_finite() && split.boundary_max > b_max)
            {
                QualityLevel::Fail
            } else {
                QualityLevel::Pass
            }
        } else if geom.max_angle_deg > window_max {
            QualityLevel::Fail
        } else {
            QualityLevel::Pass
        };
        let max_angle_detail = if let Some((b_min, b_max)) = two_tier_window {
            format!(
                "largest interior angle; two-tier snapped windows: interior [{window_min}, {window_max}] deg, boundary-snapped [{b_min}, {b_max}] deg"
            )
        } else {
            "largest interior angle; triangles must stay within the hard angle window".to_string()
        };
        push(
            "max_angle_deg",
            geom.max_angle_deg,
            max_angle_level,
            &max_angle_detail,
        );
    }

    // Strict comparisons on both graded gates so a value landing exactly on a
    // threshold stays in the less severe tier, matching the min_angle gate.
    let aspect_level = if geom.aspect_ratio.max > th.aspect_ratio_fail {
        QualityLevel::Fail
    } else if geom.aspect_ratio.max > th.aspect_ratio_warn {
        QualityLevel::Warn
    } else {
        QualityLevel::Pass
    };
    push(
        "aspect_ratio_max",
        geom.aspect_ratio.max,
        aspect_level,
        "max ratio of longest to shortest cell edge",
    );

    let edge_cv_level = if geom.cell_edge_length_cv.max > th.cell_edge_cv_warn {
        QualityLevel::Warn
    } else {
        QualityLevel::Pass
    };
    push(
        "cell_edge_length_cv_max",
        geom.cell_edge_length_cv.max,
        edge_cv_level,
        "max per-cell edge-length coefficient of variation",
    );

    let angle_dev_level = if geom.angle_deviation_deg.max.is_finite()
        && geom.angle_deviation_deg.max > th.angle_deviation_warn_deg
    {
        QualityLevel::Warn
    } else {
        QualityLevel::Pass
    };
    push(
        "angle_deviation_deg_max",
        geom.angle_deviation_deg.max,
        angle_dev_level,
        "max deviation from regular n-gon angle",
    );

    let (cv_level, cv_detail) = if refine_level_groups.len() > 1 {
        let max_within_level_cv = refine_level_groups
            .iter()
            .map(|g| g.cell_area.cv)
            .filter(|v| v.is_finite())
            .fold(0.0_f64, f64::max);
        let level = if max_within_level_cv > th.area_cv_warn {
            QualityLevel::Warn
        } else {
            QualityLevel::Pass
        };
        (
            level,
            format!(
                "cross-level area CV (multi-level max within-level CV {max_within_level_cv:.3} vs warn {})",
                th.area_cv_warn
            ),
        )
    } else {
        let level = if geom.cell_area.cv > th.area_cv_warn {
            QualityLevel::Warn
        } else {
            QualityLevel::Pass
        };
        (
            level,
            "cell area coefficient of variation across all refinement levels".to_string(),
        )
    };
    push("cell_area_cv", geom.cell_area.cv, cv_level, &cv_detail);
    push(
        "cell_area_ratio",
        geom.cell_area_ratio,
        QualityLevel::Pass,
        "max/min positive cell area",
    );

    let res_level = if topo.max_adjacent_resolution_ratio > th.max_adjacent_resolution_ratio_warn {
        QualityLevel::Warn
    } else {
        QualityLevel::Pass
    };
    push(
        "max_adjacent_resolution_ratio",
        topo.max_adjacent_resolution_ratio,
        res_level,
        "max adjacent sqrt(area) ratio",
    );

    let trans_level = if topo.transition_continuity_warning_count > 0 {
        QualityLevel::Warn
    } else {
        QualityLevel::Pass
    };
    push(
        "transition_continuity_warning_count",
        topo.transition_continuity_warning_count as f64,
        trans_level,
        &format!(
            "adjacent sqrt(area) ratio > {}",
            th.max_adjacent_resolution_ratio_warn
        ),
    );

    let isolated_level = if topo.isolated_refined_cell_count > 0 {
        QualityLevel::Warn
    } else {
        QualityLevel::Pass
    };
    push(
        "isolated_refined_cell_count",
        topo.isolated_refined_cell_count as f64,
        isolated_level,
        "refined cell with only coarser neighbors",
    );

    let verdict = gates
        .iter()
        .fold(QualityLevel::Pass, |acc, g| acc.worse(g.level));
    let (worst_cells, repair_cells) = match worst_candidates {
        Some((triangle_mesh, candidate_cells)) => collect_worst_cells_from_candidates(
            input,
            th,
            triangle_mesh,
            candidate_cells,
            boundary_verts,
            edge_table,
        ),
        None => collect_worst_cells(input, th, boundary_verts),
    };
    (gates, worst_cells, repair_cells, verdict)
}

fn score_worst_cell(
    input: &QualityMeshInput,
    ci: usize,
    th: &QualityThresholds,
    triangle_mesh: bool,
    boundary_verts: Option<&[bool]>,
) -> Option<WorstCell> {
    let cell = input.cells.get(ci)?;
    let ring = cell_ring(input, cell)?;
    let is_boundary_cell =
        boundary_verts.is_some_and(|bv| cell.vertices.iter().any(|&v| v < bv.len() && bv[v]));
    let (metric, value, level) = match try_spherical_polygon_area(&ring) {
        Err(SphericalPolygonError::NonFiniteCoordinate { .. }) => return None,
        Err(SphericalPolygonError::SelfIntersection { .. }) => {
            ("self_intersection".to_string(), 1.0, QualityLevel::Fail)
        }
        Err(SphericalPolygonError::DegenerateArea) => {
            ("zero_area".to_string(), 0.0, QualityLevel::Fail)
        }
        Err(_) => ("invalid_polygon".to_string(), 0.0, QualityLevel::Fail),
        Ok(area) if area.minor_sr * EARTH_RADIUS_KM * EARTH_RADIUS_KM <= 1.0e-12 => {
            ("zero_area".to_string(), 0.0, QualityLevel::Fail)
        }
        Ok(area) => worst_local_shape_defect(&ring, area, th, triangle_mesh, is_boundary_cell)?,
    };
    Some(WorstCell {
        cell_index: ci,
        refine_level: cell.refine_level,
        centroid: centroid(&ring),
        ring,
        metric,
        value,
        level,
    })
}

fn finalize_worst_and_repair(
    input: &QualityMeshInput,
    mut scored: Vec<WorstCell>,
    th: &QualityThresholds,
    edge_table: Option<&topology::CompactEdgeTable>,
) -> (Vec<WorstCell>, Vec<WorstCell>) {
    // Fail before Warn; within a level, compare threshold-normalized severity
    // so values with different units remain attributable.
    scored.sort_by(|a, b| {
        quality_level_rank(b.level)
            .cmp(&quality_level_rank(a.level))
            .then_with(|| {
                repair_defect_badness(b, th)
                    .partial_cmp(&repair_defect_badness(a, th))
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
            .then_with(|| a.cell_index.cmp(&b.cell_index))
    });
    let repair_cells = connected_repair_batch(
        input,
        &scored,
        th.repair_batch_limit,
        th.repair_level_cap,
        edge_table,
    );
    scored.truncate(th.worst_cells_limit);
    (scored, repair_cells)
}

fn collect_worst_cells_from_candidates(
    input: &QualityMeshInput,
    th: &QualityThresholds,
    triangle_mesh: bool,
    candidate_cells: &[usize],
    boundary_verts: Option<&[bool]>,
    edge_table: Option<&topology::CompactEdgeTable>,
) -> (Vec<WorstCell>, Vec<WorstCell>) {
    let scored: Vec<WorstCell> = if candidate_cells.len() >= 1024 {
        candidate_cells
            .par_iter()
            .filter_map(|&ci| score_worst_cell(input, ci, th, triangle_mesh, boundary_verts))
            .collect()
    } else {
        candidate_cells
            .iter()
            .filter_map(|&ci| score_worst_cell(input, ci, th, triangle_mesh, boundary_verts))
            .collect()
    };
    finalize_worst_and_repair(input, scored, th, edge_table)
}

/// Worst cells: invalid rings first, then locally repairable shape defects.
fn collect_worst_cells(
    input: &QualityMeshInput,
    th: &QualityThresholds,
    boundary_verts: Option<&[bool]>,
) -> (Vec<WorstCell>, Vec<WorstCell>) {
    let triangle_mesh =
        !input.cells.is_empty() && input.cells.iter().all(|cell| cell.vertices.len() == 3);
    let scored: Vec<WorstCell> = (0..input.cells.len())
        .into_par_iter()
        .filter_map(|ci| score_worst_cell(input, ci, th, triangle_mesh, boundary_verts))
        .collect();
    finalize_worst_and_repair(input, scored, th, None)
}

fn worst_local_shape_defect(
    ring: &[Point],
    area: SphericalArea,
    th: &QualityThresholds,
    triangle_mesh: bool,
    is_boundary_cell: bool,
) -> Option<(String, f64, QualityLevel)> {
    let angles = interior_angles_deg(ring, area.winding);
    let edge_lengths = (0..ring.len())
        .map(|index| haversine_km(ring[index], ring[(index + 1) % ring.len()]))
        .collect::<Vec<_>>();
    let edge_min = edge_lengths.iter().copied().fold(f64::INFINITY, f64::min);
    let edge_max = edge_lengths
        .iter()
        .copied()
        .fold(f64::NEG_INFINITY, f64::max);
    let mut defects = Vec::with_capacity(5);

    let min_angle = angles.iter().copied().fold(f64::INFINITY, f64::min);
    let (window_min, window_max) = if is_boundary_cell {
        th.boundary_triangle_angle_window_deg
            .unwrap_or(th.triangle_angle_window_deg)
    } else {
        th.triangle_angle_window_deg
    };
    if min_angle.is_finite()
        && (min_angle < th.min_angle_warn_deg || (triangle_mesh && min_angle < window_min))
    {
        defects.push((
            "min_angle_deg".to_string(),
            min_angle,
            if min_angle < th.min_angle_fail_deg || (triangle_mesh && min_angle < window_min) {
                QualityLevel::Fail
            } else {
                QualityLevel::Warn
            },
        ));
    }
    if triangle_mesh {
        let max_angle = angles.iter().copied().fold(f64::NEG_INFINITY, f64::max);
        if max_angle.is_finite() && max_angle > window_max {
            defects.push(("max_angle_deg".to_string(), max_angle, QualityLevel::Fail));
        }
    }
    if edge_min.is_finite() && edge_min > 0.0 && edge_max.is_finite() {
        let aspect_ratio = edge_max / edge_min;
        if aspect_ratio > th.aspect_ratio_warn {
            defects.push((
                "aspect_ratio".to_string(),
                aspect_ratio,
                if aspect_ratio > th.aspect_ratio_fail {
                    QualityLevel::Fail
                } else {
                    QualityLevel::Warn
                },
            ));
        }
    }
    let edge_cv = Stat5::from_slice(&edge_lengths).cv;
    if edge_cv > th.cell_edge_cv_warn {
        defects.push((
            "cell_edge_length_cv".to_string(),
            edge_cv,
            QualityLevel::Warn,
        ));
    }
    if !angles.is_empty() {
        let ideal = (((ring.len() as f64 - 2.0) * std::f64::consts::PI + area.minor_sr)
            / ring.len() as f64)
            .to_degrees();
        let angle_deviation = angles
            .iter()
            .map(|angle| (angle - ideal).abs())
            .fold(0.0, f64::max);
        if angle_deviation > th.angle_deviation_warn_deg {
            defects.push((
                "angle_deviation_deg".to_string(),
                angle_deviation,
                QualityLevel::Warn,
            ));
        }
    }

    defects.into_iter().max_by(|left, right| {
        quality_level_rank(left.2)
            .cmp(&quality_level_rank(right.2))
            .then_with(|| {
                local_defect_badness(&left.0, left.1, th)
                    .partial_cmp(&local_defect_badness(&right.0, right.1, th))
                    .unwrap_or(std::cmp::Ordering::Equal)
            })
    })
}

fn repair_defect_badness(cell: &WorstCell, th: &QualityThresholds) -> f64 {
    local_defect_badness(&cell.metric, cell.value, th)
}

fn local_defect_badness(metric: &str, value: f64, th: &QualityThresholds) -> f64 {
    let threshold = match metric {
        "min_angle_deg" => return th.min_angle_warn_deg / value.max(f64::EPSILON),
        "max_angle_deg" => th.triangle_angle_window_deg.1,
        "aspect_ratio" => th.aspect_ratio_warn,
        "cell_edge_length_cv" => th.cell_edge_cv_warn,
        "angle_deviation_deg" => th.angle_deviation_warn_deg,
        _ => return f64::INFINITY,
    };
    if threshold > 0.0 {
        value / threshold
    } else {
        value
    }
}

/// Select one connected defect component, seeded by the worst repairable cell.
/// Refining several unrelated locations in one Method-C pass made it impossible
/// to attribute regressions and could create interacting transition skirts.
fn connected_repair_batch(
    input: &QualityMeshInput,
    scored: &[WorstCell],
    limit: usize,
    level_cap: Option<u32>,
    edge_table: Option<&topology::CompactEdgeTable>,
) -> Vec<WorstCell> {
    let Some(seed) = scored
        .iter()
        .find(|cell| repair_candidate_below_cap(cell, level_cap))
    else {
        return Vec::new();
    };
    if limit == 0 || seed.cell_index >= input.cells.len() {
        return Vec::new();
    }

    let mut repairable = vec![None; input.cells.len()];
    for cell in scored
        .iter()
        .filter(|cell| repair_candidate_below_cap(cell, level_cap))
    {
        if cell.cell_index < repairable.len() {
            repairable[cell.cell_index] = Some(cell);
        }
    }

    let mut selected = Vec::with_capacity(limit.min(scored.len()));
    let mut visited = vec![false; input.cells.len()];
    let mut pending = std::collections::VecDeque::from([seed.cell_index]);
    visited[seed.cell_index] = true;
    while let Some(cell_index) = pending.pop_front() {
        if let Some(cell) = repairable[cell_index] {
            selected.push(cell.clone());
            if selected.len() == limit {
                break;
            }
        }
        let mut neighbors = input.cells[cell_index].neighbors.clone();
        if neighbors.is_empty() {
            if let Some(edges) = edge_table {
                let verts = &input.cells[cell_index].vertices;
                let mut inline_buf = [0u32; 2];
                for k in 0..verts.len() {
                    let a = verts[k];
                    let b = verts[(k + 1) % verts.len()];
                    if let Some(entry) = edges.get(a, b) {
                        for &adj in edges.entry_cells(entry, &mut inline_buf) {
                            let adj = adj as usize;
                            if adj != cell_index {
                                neighbors.push(adj);
                            }
                        }
                    }
                }
            }
        }
        neighbors.sort_unstable();
        neighbors.dedup();
        for neighbor in neighbors {
            if neighbor < visited.len() && !visited[neighbor] && repairable[neighbor].is_some() {
                visited[neighbor] = true;
                pending.push_back(neighbor);
            }
        }
    }
    selected
}

fn repair_candidate_below_cap(cell: &WorstCell, level_cap: Option<u32>) -> bool {
    cell.is_refinement_repairable()
        && level_cap.is_none_or(|cap| cell.refine_level.unwrap_or(0) < cap)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn square_cell(a: usize, b: usize, c: usize, d: usize) -> QualityCell {
        QualityCell {
            vertices: vec![a, b, c, d],
            refine_level: Some(0),
            neighbors: Vec::new(),
            center: None,
        }
    }

    /// 2 unit squares sharing an edge.
    fn two_square_mesh() -> QualityMeshInput {
        QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(1.0, 1.0),
                Point::new(0.0, 1.0),
                Point::new(2.0, 0.0),
                Point::new(2.0, 1.0),
            ],
            cells: vec![
                QualityCell {
                    vertices: vec![0, 1, 2, 3],
                    refine_level: Some(0),
                    neighbors: vec![1],
                    center: None,
                },
                QualityCell {
                    vertices: vec![1, 4, 5, 2],
                    refine_level: Some(0),
                    neighbors: vec![0],
                    center: None,
                },
            ],
        }
    }

    #[test]
    fn triangle_meshes_fail_outside_the_hard_angle_window() {
        let triangle = |corners: [(f64, f64); 3]| QualityMeshInput {
            vertices: corners.iter().map(|&(x, y)| Point::new(x, y)).collect(),
            cells: vec![QualityCell {
                vertices: vec![0, 1, 2],
                refine_level: None,
                neighbors: vec![],
                center: None,
            }],
        };
        let gate = |mesh: &QualityMeshInput, metric: &str| {
            compute(mesh, &QualityThresholds::default())
                .gates
                .into_iter()
                .find(|gate| gate.metric == metric)
        };
        // Near-equilateral: inside the window.
        let fine = triangle([(0.0, 0.0), (1.0, 0.0), (0.5, 0.866)]);
        assert_eq!(
            gate(&fine, "min_angle_deg").unwrap().level,
            QualityLevel::Pass
        );
        assert_eq!(
            gate(&fine, "max_angle_deg").unwrap().level,
            QualityLevel::Pass
        );
        // Right angle: the largest angle is past 85 degrees.
        let right = triangle([(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)]);
        assert_eq!(
            gate(&right, "max_angle_deg").unwrap().level,
            QualityLevel::Fail
        );
        // A 30 degree corner: the smallest angle is below 35 degrees.
        let sharp = triangle([(0.0, 0.0), (1.0, 0.0), (0.866, 0.5)]);
        assert_eq!(
            gate(&sharp, "min_angle_deg").unwrap().level,
            QualityLevel::Fail
        );
        // Polygonal cells are not held to the triangle window.
        assert!(gate(&two_square_mesh(), "max_angle_deg").is_none());
        assert_eq!(
            gate(&two_square_mesh(), "min_angle_deg").unwrap().level,
            QualityLevel::Pass
        );
    }

    #[test]
    fn tiny_valid_mesh_passes() {
        let r = compute(&two_square_mesh(), &QualityThresholds::default());
        assert_eq!(r.verdict, QualityLevel::Pass);
        assert!(!r.has_unrepairable_failure());
        assert_eq!(r.geometry.cell_count, 2);
        assert_eq!(r.geometry.vertex_count, 6);
        assert_eq!(r.geometry.edge_count, 7); // 4+4 minus 1 shared
        assert_eq!(r.topology.duplicate_edge_count, 0);
        assert_eq!(r.topology.orphan_cell_count, 0);
        assert_eq!(r.topology.neighbor_reciprocity_failure_count, 0);
        assert_eq!(r.topology.quadrilateral_cell_count, 2);
        // 3D chord corner angle of a 1°×1° equatorial square is ~90° (not exactly,
        // since the chord vectors live on the sphere) — sane, not a planar artifact.
        assert!((r.geometry.min_angle_deg - 90.0).abs() < 1.0);
    }

    #[test]
    fn adaptive_requested_level_gate_compares_depth_asked_with_depth_reached() {
        let mesh = two_square_mesh();
        for (max_level, deepest_level, stopped, expected) in [
            // Stopped at level 1 of 2 with demand left: Method-C could not
            // nest the second level.
            (Some(2), Some(1), false, (1.0, QualityLevel::Warn)),
            // Stopped because nothing asked for more: a normal short run.
            (Some(2), Some(1), true, (0.0, QualityLevel::Pass)),
            (Some(2), Some(2), false, (0.0, QualityLevel::Pass)),
            // A record without either depth cannot be judged, and is not.
            (Some(2), None, false, (0.0, QualityLevel::Pass)),
            (None, Some(1), false, (0.0, QualityLevel::Pass)),
        ] {
            let mut report = compute(&mesh, &QualityThresholds::default());
            attach_adaptive_diagnostics(
                &mut report,
                &mesh,
                &[0, 0],
                AdaptiveConfigDiagnostics {
                    enabled: true,
                    max_level,
                    deepest_level,
                    stopped_on_empty_demand: stopped,
                    ..Default::default()
                },
            );
            let gate = report
                .gates
                .iter()
                .find(|gate| gate.metric == "adaptive_requested_level_not_reached")
                .unwrap();
            assert_eq!(
                (gate.value, gate.level),
                expected,
                "max={max_level:?} deepest={deepest_level:?} stopped={stopped}"
            );
            let adaptive = report.adaptive.unwrap();
            assert_eq!(adaptive.deepest_level, deepest_level);
            assert_eq!(adaptive.stopped_on_empty_demand, stopped);
        }
    }

    #[test]
    fn adaptive_shortfall_gate_ignores_over_refinement() {
        let mut mesh = two_square_mesh();
        for cell in &mut mesh.cells {
            cell.refine_level = Some(2);
        }
        for (targets, expected) in [
            ([0, 0], QualityLevel::Pass),
            ([0, 3], QualityLevel::Pass),
            ([4, 4], QualityLevel::Warn),
        ] {
            let mut report = compute(&mesh, &QualityThresholds::default());
            assert_eq!(report.verdict, QualityLevel::Pass);
            attach_adaptive_diagnostics(
                &mut report,
                &mesh,
                &targets,
                AdaptiveConfigDiagnostics {
                    enabled: true,
                    ..Default::default()
                },
            );
            let gate = report
                .gates
                .iter()
                .find(|gate| gate.metric == "adaptive_target_short_by_more_than_one_level")
                .unwrap();
            assert_eq!(gate.level, expected, "targets={targets:?}");
        }
    }

    #[test]
    fn adaptive_reconciliation_is_unmeasured_without_any_actual_level() {
        let gate_for = |levels: [Option<u32>; 2]| {
            let mut mesh = two_square_mesh();
            for (cell, level) in mesh.cells.iter_mut().zip(levels) {
                cell.refine_level = level;
            }
            let mut report = compute(&mesh, &QualityThresholds::default());
            attach_adaptive_diagnostics(
                &mut report,
                &mesh,
                &[2, 2],
                AdaptiveConfigDiagnostics {
                    enabled: true,
                    ..Default::default()
                },
            );
            let gate = report
                .gates
                .iter()
                .find(|gate| gate.metric == "adaptive_missing_level_count")
                .unwrap()
                .clone();
            (gate, report.adaptive.unwrap().actual_refine_levels_recorded)
        };

        // No cell carries a level: the backend records none, so nothing is
        // counted as missing and the gate says the side it could not measure.
        let (gate, recorded) = gate_for([None, None]);
        assert!(!recorded);
        assert_eq!(gate.level, QualityLevel::Pass);
        assert_eq!(gate.value, 0.0);
        assert!(gate.detail.contains("not measured"), "{}", gate.detail);

        // Some cells carry one and some do not: that is a real gap, and warns.
        let (gate, recorded) = gate_for([Some(2), None]);
        assert!(recorded);
        assert_eq!(gate.level, QualityLevel::Warn);
        assert_eq!(gate.value, 1.0);
    }

    #[test]
    fn empty_mesh_cannot_pass_quality_gate() {
        let report = compute(&QualityMeshInput::default(), &QualityThresholds::default());
        assert_eq!(report.verdict, QualityLevel::Fail);
        assert!(report.has_unrepairable_failure());
        assert!(report
            .gates
            .iter()
            .any(|gate| { gate.metric == "cell_count" && gate.level == QualityLevel::Fail }));
    }

    #[test]
    fn small_positive_area_uses_one_zero_area_threshold() {
        let delta = 5.0e-5;
        let mesh = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(delta, 0.0),
                Point::new(delta, delta),
                Point::new(0.0, delta),
            ],
            cells: vec![square_cell(0, 1, 2, 3)],
        };
        let report = compute(&mesh, &QualityThresholds::default());
        assert_eq!(report.geometry.zero_area_cell_count, 0);
        assert!(!report
            .worst_cells
            .iter()
            .any(|cell| cell.metric == "zero_area"));
    }

    #[test]
    fn boundary_detection_skips_invalid_rings_but_quality_reports_them() {
        let mesh = QualityMeshInput {
            vertices: vec![Point::new(0., 0.), Point::new(1., 0.), Point::new(0., 1.)],
            cells: vec![QualityCell {
                vertices: vec![0, 1, 99],
                ..Default::default()
            }],
        };
        assert_eq!(outer_perimeter_boundary_vertices(&mesh), vec![false; 3]);
        let report = compute(
            &mesh,
            &QualityThresholds {
                boundary_triangle_angle_window_deg: Some(
                    BOUNDARY_SNAPPED_TRIANGLE_ANGLE_WINDOW_DEG,
                ),
                ..Default::default()
            },
        );
        assert_eq!(report.topology.invalid_vertex_index_count, 1);
        assert_eq!(report.verdict, QualityLevel::Fail);
    }

    #[test]
    fn invalid_vertex_index_is_fail() {
        let mut m = two_square_mesh();
        m.cells[0].vertices = vec![0, 1, 2, 99];
        let r = compute(&m, &QualityThresholds::default());
        assert!(r.topology.invalid_vertex_index_count >= 1);
        assert_eq!(r.verdict, QualityLevel::Fail);
        assert!(r.has_unrepairable_failure());
    }

    #[test]
    fn repair_plan_respects_the_project_level_cap() {
        let mut mesh = two_square_mesh();
        for cell in &mut mesh.cells {
            cell.refine_level = Some(2);
        }
        let thresholds = QualityThresholds {
            min_angle_warn_deg: 179.0,
            min_angle_fail_deg: 178.0,
            ..QualityThresholds::default()
        };
        let report = compute(&mesh, &thresholds);
        assert!(!report.repair_cells.is_empty());
        let plan = crate::io::to_quality_repair_plan_json_capped(&report, 2);
        assert!(plan.contains("\"target_level\": 2"));
        assert!(!plan.contains("\"target_level\": 3"));
    }

    #[test]
    fn repair_batch_stays_inside_one_connected_defect_component() {
        let mut vertices = Vec::new();
        for x in [0.0, 5.0, 20.0, 25.0] {
            vertices.extend([
                Point::new(x, 0.0),
                Point::new(x + 4.0, 0.0),
                Point::new(x + 0.1, 0.2),
            ]);
        }
        let cells = (0..4)
            .map(|cell_index| QualityCell {
                vertices: vec![cell_index * 3, cell_index * 3 + 1, cell_index * 3 + 2],
                refine_level: Some(0),
                neighbors: vec![cell_index ^ 1],
                center: None,
            })
            .collect();
        let report = compute(
            &QualityMeshInput { vertices, cells },
            &QualityThresholds {
                min_angle_warn_deg: 179.0,
                min_angle_fail_deg: 0.0,
                repair_batch_limit: 2,
                ..QualityThresholds::default()
            },
        );

        assert_eq!(report.repair_cells.len(), 2);
        let mut selected = report
            .repair_cells
            .iter()
            .map(|cell| cell.cell_index)
            .collect::<Vec<_>>();
        selected.sort_unstable();
        assert!(selected == [0, 1] || selected == [2, 3], "{selected:?}");
    }

    #[test]
    fn repair_batch_skips_capped_seed_and_selects_next_eligible_defect() {
        let report = compute(
            &QualityMeshInput {
                vertices: vec![
                    Point::new(0.0, 0.0),
                    Point::new(4.0, 0.0),
                    Point::new(0.01, 0.01),
                    Point::new(10.0, 0.0),
                    Point::new(14.0, 0.0),
                    Point::new(10.5, 0.5),
                ],
                cells: vec![
                    QualityCell {
                        vertices: vec![0, 1, 2],
                        refine_level: Some(2),
                        neighbors: vec![],
                        center: None,
                    },
                    QualityCell {
                        vertices: vec![3, 4, 5],
                        refine_level: Some(1),
                        neighbors: vec![],
                        center: None,
                    },
                ],
            },
            &QualityThresholds {
                min_angle_warn_deg: 179.0,
                min_angle_fail_deg: 0.0,
                repair_batch_limit: 1,
                repair_level_cap: Some(2),
                ..QualityThresholds::default()
            },
        );

        assert_eq!(report.repair_cells.len(), 1);
        assert_eq!(report.repair_cells[0].cell_index, 1);
        assert_eq!(report.repair_cells[0].refine_level, Some(1));
    }

    #[test]
    fn repair_plan_can_target_aspect_ratio_without_an_edge_cv_gate() {
        let report = compute(
            &QualityMeshInput {
                vertices: vec![
                    Point::new(0.0, 0.0),
                    Point::new(5.0, 0.0),
                    Point::new(5.0, 1.0),
                    Point::new(0.0, 1.0),
                ],
                cells: vec![QualityCell {
                    vertices: vec![0, 1, 2, 3],
                    refine_level: Some(0),
                    neighbors: vec![],
                    center: None,
                }],
            },
            &QualityThresholds {
                min_angle_warn_deg: 0.0,
                cell_edge_cv_warn: 10.0,
                angle_deviation_warn_deg: 180.0,
                ..QualityThresholds::default()
            },
        );

        assert_eq!(report.repair_cells.len(), 1);
        assert_eq!(report.repair_cells[0].metric, "aspect_ratio");
    }

    #[test]
    fn repair_plan_can_target_angle_deviation_on_an_equal_edge_rhombus() {
        let report = compute(
            &QualityMeshInput {
                vertices: vec![
                    Point::new(-2.0, 0.0),
                    Point::new(0.0, -0.7),
                    Point::new(2.0, 0.0),
                    Point::new(0.0, 0.7),
                ],
                cells: vec![QualityCell {
                    vertices: vec![0, 1, 2, 3],
                    refine_level: Some(0),
                    neighbors: vec![],
                    center: None,
                }],
            },
            &QualityThresholds::default(),
        );

        assert_eq!(report.repair_cells.len(), 1);
        assert_eq!(report.repair_cells[0].metric, "angle_deviation_deg");
    }

    #[test]
    fn negligible_extremum_drift_is_not_a_regression() {
        // Reproduces a real AutoRefine rollback: a one-cell repair on a global
        // 100 km mesh improved the target metric but nudged aspect_ratio.max by
        // 3.2e-6 (2.040302169 -> 2.040305343), which the old 1e-9 guard scored
        // as a regression and rolled the whole pass back.
        let mut baseline = compute(&two_square_mesh(), &QualityThresholds::default());
        baseline.geometry.aspect_ratio.max = 2.040302169394414;
        baseline.geometry.angle_deviation_deg.max = 40.0;

        let mut candidate = baseline.clone();
        candidate.geometry.aspect_ratio.max += 3.1736e-6;
        candidate.geometry.angle_deviation_deg.max = 27.0;

        assert!(
            candidate.guarded_metric_regressions(&baseline).is_empty(),
            "drift far below mesh-quality relevance must not read as a regression"
        );
        assert!(candidate.is_strict_improvement_over(&baseline));
    }

    #[test]
    fn extremum_drift_past_the_tolerance_still_regresses() {
        let mut baseline = compute(&two_square_mesh(), &QualityThresholds::default());
        baseline.geometry.aspect_ratio.max = 2.0;
        baseline.geometry.angle_deviation_deg.max = 40.0;

        let mut candidate = baseline.clone();
        // 1e-3 relative is an order of magnitude past the 1e-4 threshold.
        candidate.geometry.aspect_ratio.max += 2.0e-3;
        candidate.geometry.angle_deviation_deg.max = 27.0;

        let regressions = candidate.guarded_metric_regressions(&baseline);
        assert_eq!(regressions.len(), 1);
        assert_eq!(regressions[0].metric, "aspect_ratio.max");
        assert!(!candidate.is_strict_improvement_over(&baseline));
    }

    #[test]
    fn adjacent_resolution_ratio_keeps_the_strict_comparison() {
        // An exact ratio, so it must not inherit the geometry tolerance: a 2 -> 3
        // transition coarsening is a real regression however small the delta.
        let mut baseline = compute(&two_square_mesh(), &QualityThresholds::default());
        baseline.topology.max_adjacent_resolution_ratio = 2.0;
        baseline.geometry.angle_deviation_deg.max = 40.0;

        let mut candidate = baseline.clone();
        candidate.topology.max_adjacent_resolution_ratio = 2.0 + 1.0e-6;
        candidate.geometry.angle_deviation_deg.max = 27.0;

        let regressions = candidate.guarded_metric_regressions(&baseline);
        assert_eq!(regressions.len(), 1);
        assert_eq!(regressions[0].metric, "max_adjacent_resolution_ratio");
        assert!(!candidate.is_strict_improvement_over(&baseline));
    }

    #[test]
    fn strict_improvement_rejects_equal_or_regressing_candidates() {
        let baseline = compute(&two_square_mesh(), &QualityThresholds::default());
        let mut improved = baseline.clone();
        improved.geometry.aspect_ratio.max *= 0.9;
        assert!(improved.is_strict_improvement_over(&baseline));
        assert!(!baseline.is_strict_improvement_over(&baseline));

        let mut regressed = baseline.clone();
        regressed.geometry.cell_edge_length_cv.max += 0.01;
        assert!(!regressed.is_strict_improvement_over(&baseline));
        let regressions = regressed.guarded_metric_regressions(&baseline);
        assert_eq!(regressions.len(), 1);
        assert_eq!(regressions[0].metric, "cell_edge_length_cv.max");
        assert_eq!(regressions[0].preference, QualityMetricPreference::Lower);
        assert!((regressions[0].delta() - 0.01).abs() < 1.0e-12);

        let mut within_tier_area_change = improved;
        within_tier_area_change.geometry.cell_area.cv += 0.01;
        assert!(within_tier_area_change.is_strict_improvement_over(&baseline));

        let mut warned_baseline = baseline.clone();
        warned_baseline.verdict = QualityLevel::Warn;
        warned_baseline
            .gates
            .iter_mut()
            .find(|gate| gate.metric == "aspect_ratio_max")
            .unwrap()
            .level = QualityLevel::Warn;
        let mut swapped_warning = warned_baseline.clone();
        swapped_warning.geometry.aspect_ratio.max *= 0.9;
        swapped_warning
            .gates
            .iter_mut()
            .find(|gate| gate.metric == "aspect_ratio_max")
            .unwrap()
            .level = QualityLevel::Pass;
        swapped_warning
            .gates
            .iter_mut()
            .find(|gate| gate.metric == "cell_area_cv")
            .unwrap()
            .level = QualityLevel::Warn;
        assert!(!swapped_warning.is_strict_improvement_over(&warned_baseline));
        let regressions = swapped_warning.guarded_metric_regressions(&warned_baseline);
        assert!(regressions
            .iter()
            .any(|item| item.metric == "gate.cell_area_cv.level"));

        let mut failed_baseline = baseline.clone();
        failed_baseline.verdict = QualityLevel::Fail;
        failed_baseline
            .gates
            .iter_mut()
            .find(|gate| gate.metric == "aspect_ratio_max")
            .unwrap()
            .level = QualityLevel::Fail;
        let mut warned_candidate = failed_baseline.clone();
        warned_candidate.verdict = QualityLevel::Warn;
        warned_candidate
            .gates
            .iter_mut()
            .find(|gate| gate.metric == "aspect_ratio_max")
            .unwrap()
            .level = QualityLevel::Warn;
        assert!(warned_candidate
            .guarded_metric_regressions(&failed_baseline)
            .is_empty());
        assert!(warned_candidate.is_strict_improvement_over(&failed_baseline));

        let mut added_warning = warned_candidate.clone();
        added_warning.gates.push(GateResult {
            metric: "candidate_only_warning".to_string(),
            value: 1.0,
            level: QualityLevel::Warn,
            detail: "new warning".to_string(),
        });
        assert!(!added_warning.is_strict_improvement_over(&failed_baseline));

        let mut topology_regressed = warned_candidate;
        topology_regressed.topology.isolated_refined_cell_count += 1;
        assert!(!topology_regressed.is_strict_improvement_over(&failed_baseline));
    }

    #[test]
    fn missing_min_angle_is_a_regression_not_an_improvement() {
        let baseline = compute(&two_square_mesh(), &QualityThresholds::default());
        assert!(baseline.geometry.min_angle_deg.is_finite());
        for missing in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut candidate = baseline.clone();
            candidate.geometry.min_angle_deg = missing;
            assert!(candidate
                .guarded_metric_regressions(&baseline)
                .iter()
                .any(|regression| regression.metric == "min_angle_deg"));
            assert!(!candidate.is_strict_improvement_over(&baseline));
            assert!(baseline.is_strict_improvement_over(&candidate));
        }
    }

    #[test]
    fn duplicate_edge_non_manifold_is_fail() {
        // three cells sharing the same edge (0,1)
        let m = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(0.5, 1.0),
                Point::new(0.5, -1.0),
                Point::new(0.5, 2.0),
            ],
            cells: vec![
                square_cell(0, 1, 2, 2),
                QualityCell {
                    vertices: vec![0, 1, 3],
                    refine_level: Some(0),
                    neighbors: vec![],
                    center: None,
                },
                QualityCell {
                    vertices: vec![0, 1, 4],
                    refine_level: Some(0),
                    neighbors: vec![],
                    center: None,
                },
            ],
        };
        let r = compute(&m, &QualityThresholds::default());
        assert!(r.topology.duplicate_edge_count >= 1);
        assert_eq!(r.verdict, QualityLevel::Fail);
    }

    #[test]
    fn zero_area_cell_is_fail() {
        let m = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(2.0, 0.0),
            ],
            cells: vec![QualityCell {
                vertices: vec![0, 1, 2],
                refine_level: Some(0),
                neighbors: vec![],
                center: None,
            }],
        };
        let r = compute(&m, &QualityThresholds::default());
        assert_eq!(r.geometry.zero_area_cell_count, 1);
        assert_eq!(r.verdict, QualityLevel::Fail);
    }

    #[test]
    fn bad_neighbor_reciprocity_is_fail() {
        let mut m = two_square_mesh();
        m.cells[1].neighbors = vec![]; // cell0 claims 1 as neighbor; 1 doesn't reciprocate
        let r = compute(&m, &QualityThresholds::default());
        assert!(r.topology.neighbor_reciprocity_failure_count >= 1);
        assert_eq!(r.verdict, QualityLevel::Fail);
    }

    #[test]
    fn clockwise_cell_counts_negative_area_and_fails() {
        let mut m = two_square_mesh();
        // Reverse cell 0's ring: CCW -> CW winding.
        m.cells[0].vertices = vec![3, 2, 1, 0];
        let r = compute(&m, &QualityThresholds::default());
        assert_eq!(r.geometry.negative_area_cell_count, 1);
        assert_eq!(r.verdict, QualityLevel::Fail);
    }

    #[test]
    fn ccw_dateline_cell_is_not_negative_area() {
        // CCW quad straddling the antimeridian; raw-longitude shoelace would
        // wrongly report it as clockwise/negative without lon unwrapping.
        let m = QualityMeshInput {
            vertices: vec![
                Point::new(179.0, 0.0),
                Point::new(-179.0, 0.0),
                Point::new(-179.0, 1.0),
                Point::new(179.0, 1.0),
            ],
            cells: vec![QualityCell {
                vertices: vec![0, 1, 2, 3],
                refine_level: Some(0),
                neighbors: vec![],
                center: None,
            }],
        };
        let r = compute(&m, &QualityThresholds::default());
        assert_eq!(r.geometry.negative_area_cell_count, 0);
        // Centroid of the worst-cells layer must sit near the dateline, not lon~0.
        let c = centroid(&[
            Point::new(179.0, 0.0),
            Point::new(-179.0, 0.0),
            Point::new(-179.0, 1.0),
            Point::new(179.0, 1.0),
        ]);
        assert!(c.x.abs() > 179.0, "centroid lon {} should hug ±180", c.x);
    }

    #[test]
    fn non_finite_vertex_is_counted_and_does_not_poison_stats() {
        let mut m = two_square_mesh();
        m.vertices[0] = Point::new(f64::NAN, 0.0);
        let r = compute(&m, &QualityThresholds::default());
        assert_eq!(r.geometry.non_finite_cell_count, 1);
        assert_eq!(r.verdict, QualityLevel::Fail);
        // Cell 1 is untouched; its stats must stay finite.
        assert!(r.geometry.cell_area.mean.is_finite());
        assert!(r.geometry.cell_area.std.is_finite());
        assert!(r.geometry.edge_length_km.mean.is_finite());
    }

    #[test]
    fn huge_finite_longitude_reports_invalid_cell_without_hanging() {
        let m = QualityMeshInput {
            vertices: vec![
                Point::new(1.0e30, 0.0),
                Point::new(1.0e30, 0.0),
                Point::new(0.0, 1.0),
            ],
            cells: vec![QualityCell {
                vertices: vec![0, 1, 2],
                refine_level: Some(0),
                neighbors: vec![],
                center: None,
            }],
        };
        let report = compute(&m, &QualityThresholds::default());
        assert_eq!(report.geometry.invalid_polygon_count, 1);
        assert_eq!(report.verdict, QualityLevel::Fail);
        assert_eq!(report.worst_cells[0].metric, "invalid_polygon");
        assert!((-180.0..=180.0).contains(&report.worst_cells[0].centroid.x));

        for lon in [f64::MAX, -f64::MAX] {
            let center = centroid(&[Point::new(lon, 0.0), Point::new(0.0, 1.0)]);
            assert!((-180.0..=180.0).contains(&center.x));
        }
    }

    #[test]
    fn non_finite_cell_cannot_hide_behind_a_repairable_sliver() {
        let input = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(0.5, 0.001),
                Point::new(f64::NAN, -1.0),
            ],
            cells: vec![
                QualityCell {
                    vertices: vec![0, 1, 2],
                    neighbors: vec![1],
                    refine_level: Some(0),
                    center: None,
                },
                QualityCell {
                    vertices: vec![1, 0, 3],
                    neighbors: vec![0],
                    refine_level: Some(0),
                    center: None,
                },
            ],
        };
        let baseline = compute(&input, &QualityThresholds::default());
        assert_eq!(baseline.geometry.non_finite_cell_count, 1);
        assert!(!baseline.repair_cells.is_empty());
        assert!(baseline.has_unrepairable_failure());

        let mut improved_sliver = input;
        improved_sliver.vertices[2].y = 0.01;
        let candidate = compute(&improved_sliver, &QualityThresholds::default());
        assert!(candidate.has_unrepairable_failure());
        assert!(!candidate.is_strict_improvement_over(&baseline));
    }

    #[test]
    fn abrupt_transition_warns() {
        let mut m = two_square_mesh();
        m.vertices[4].x = 10.0;
        m.vertices[5].x = 10.0;
        let r = compute(&m, &QualityThresholds::default());
        assert!(r.topology.max_adjacent_resolution_ratio > 2.0);
        assert!(r.topology.transition_continuity_warning_count >= 1);
        assert_ne!(r.verdict, QualityLevel::Pass); // at least Warn
    }

    #[test]
    fn triangle_hard_window_failure_populates_worst_and_repair_cells() {
        // An obtuse isosceles triangle (angles ~32, 32, 116 deg): above
        // min_angle_warn_deg (25 deg) yet outside [35, 85] deg.
        let m = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(0.5, 0.31),
            ],
            cells: vec![QualityCell {
                vertices: vec![0, 1, 2],
                neighbors: Vec::new(),
                refine_level: Some(0),
                center: None,
            }],
        };
        let th = QualityThresholds {
            angle_deviation_warn_deg: 90.0,
            ..QualityThresholds::default()
        };
        let r = compute(&m, &th);
        assert_eq!(r.verdict, QualityLevel::Fail);
        assert!(
            !r.worst_cells.is_empty() && !r.repair_cells.is_empty(),
            "triangle hard-window fail must attribute worst_cells and repair_cells"
        );
        assert_eq!(r.worst_cells[0].level, QualityLevel::Fail);
    }

    #[test]
    fn triangle_max_angle_only_failure_is_repairable_for_autorefine() {
        // Two right triangles sharing their hypotenuse (angles ~45, 45, 90 deg):
        // above min_angle (35 deg) with valid neighbor topology, failing only max_angle (85 deg).
        let input = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(1.0, 1.0),
                Point::new(0.0, 1.0),
            ],
            cells: vec![
                QualityCell {
                    vertices: vec![0, 1, 2],
                    neighbors: vec![1],
                    refine_level: Some(0),
                    center: None,
                },
                QualityCell {
                    vertices: vec![0, 2, 3],
                    neighbors: vec![0],
                    refine_level: Some(0),
                    center: None,
                },
            ],
        };
        let report = compute(&input, &QualityThresholds::default());
        assert_eq!(report.verdict, QualityLevel::Fail);
        assert!(report
            .gates
            .iter()
            .any(|g| g.metric == "max_angle_deg" && g.level == QualityLevel::Fail));
        assert!(!report.repair_cells.is_empty());
        assert!(
            !report.has_unrepairable_failure(),
            "gates={:?}, topology_issues={:?}",
            report.gates,
            report.topology_issues
        );
    }

    #[test]
    fn multilevel_cell_area_cv_uses_within_level_cv_while_single_level_uses_global_cv() {
        let quad = |x0: f64, y0: f64, side: f64, vertices: &mut Vec<Point>| {
            let base = vertices.len();
            vertices.push(Point::new(x0, y0));
            vertices.push(Point::new(x0 + side, y0));
            vertices.push(Point::new(x0 + side, y0 + side));
            vertices.push(Point::new(x0, y0 + side));
            vec![base, base + 1, base + 2, base + 3]
        };
        let th = QualityThresholds {
            aspect_ratio_warn: 100.0,
            aspect_ratio_fail: 100.0,
            angle_deviation_warn_deg: 180.0,
            ..QualityThresholds::default()
        };

        // Multi-level: 2 L0 cells (area=4.0) and 18 L2 cells (area=0.01) =>
        // global area CV > 2.5 >> 1.5, while within each level areas are
        // identical (within-level CV == 0.0).
        let mut mv = Vec::new();
        let mut mc = Vec::new();
        for k in 0..2 {
            mc.push(QualityCell {
                vertices: quad(k as f64 * 3.0, 0.0, 2.0, &mut mv),
                neighbors: Vec::new(),
                refine_level: Some(0),
                center: None,
            });
        }
        for k in 0..18 {
            mc.push(QualityCell {
                vertices: quad(20.0 + k as f64 * 0.2, 0.0, 0.1, &mut mv),
                neighbors: Vec::new(),
                refine_level: Some(2),
                center: None,
            });
        }
        let multi_report = compute(
            &QualityMeshInput {
                vertices: mv.clone(),
                cells: mc.clone(),
            },
            &th,
        );
        let multi_gate = multi_report
            .gates
            .iter()
            .find(|g| g.metric == "cell_area_cv")
            .unwrap();
        assert!(multi_gate.value > 1.5);
        assert_eq!(multi_gate.level, QualityLevel::Pass);

        // Multi-level with high within-level CV (> 1.5) still warns.
        // With n >= 7 cells at L0 (area_cv upper bound is sqrt(n - 1)), one large cell drives L0 CV > 1.5.
        let mut warn_mv = mv.clone();
        let mut warn_mc = mc.clone();
        for i in 0..4 {
            warn_mc.push(QualityCell {
                vertices: quad(30.0 + i as f64, 0.0, 0.2, &mut warn_mv),
                neighbors: Vec::new(),
                refine_level: Some(0),
                center: None,
            });
        }
        warn_mc.push(QualityCell {
            vertices: quad(40.0, 0.0, 10.0, &mut warn_mv),
            neighbors: Vec::new(),
            refine_level: Some(0),
            center: None,
        });
        let multi_warn_report = compute(
            &QualityMeshInput {
                vertices: warn_mv,
                cells: warn_mc,
            },
            &th,
        );
        let multi_warn_gate = multi_warn_report
            .gates
            .iter()
            .find(|g| g.metric == "cell_area_cv")
            .unwrap();
        assert_eq!(multi_warn_gate.level, QualityLevel::Warn);

        // Single-level with same large area spread still warns on global cell_area_cv.
        for cell in &mut mc {
            cell.refine_level = Some(0);
        }
        let single_report = compute(
            &QualityMeshInput {
                vertices: mv,
                cells: mc,
            },
            &th,
        );
        let single_gate = single_report
            .gates
            .iter()
            .find(|g| g.metric == "cell_area_cv")
            .unwrap();
        assert_eq!(single_gate.level, QualityLevel::Warn);
    }

    #[test]
    fn stat5_accumulator_matches_from_slice() {
        let data: Vec<f64> = (0..10_000)
            .map(|i| 1.25 + ((i * 73 % 997) as f64) * 0.0031 + ((i % 7) as f64) * 0.05)
            .collect();
        let expected = Stat5::from_slice(&data);

        let mut single = Stat5Accumulator::default();
        for &v in &data {
            single.push(v);
        }
        let s = single.finish();
        assert_eq!(s.min, expected.min);
        assert_eq!(s.max, expected.max);
        assert!((s.mean - expected.mean).abs() / expected.mean.abs() <= 1e-12);
        assert!((s.std - expected.std).abs() / expected.std.abs() <= 1e-12);
        assert!((s.cv - expected.cv).abs() / expected.cv.abs() <= 1e-12);

        let mut merged = Stat5Accumulator::default();
        for chunk in data.chunks(137) {
            let mut part = Stat5Accumulator::default();
            for &v in chunk {
                part.push(v);
            }
            merged.merge(&part);
        }
        let m = merged.finish();
        assert_eq!(m.min, expected.min);
        assert_eq!(m.max, expected.max);
        assert!((m.mean - expected.mean).abs() / expected.mean.abs() <= 1e-12);
        assert!((m.std - expected.std).abs() / expected.std.abs() <= 1e-12);
        assert!((m.cv - expected.cv).abs() / expected.cv.abs() <= 1e-12);
    }

    #[test]
    fn audit_domain_publication_matches_full_compute() {
        let vertices = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(0.0, 1.0),
            Point::new(1.0, 1.0),
            Point::new(0.0, 0.0),
            Point::new(0.0, 0.0),
            Point::new(0.0, 0.0),
            Point::new(f64::NAN, 0.0),
        ];
        let cells_with_neighbors = vec![
            QualityCell {
                vertices: vec![0, 1, 2],
                refine_level: Some(0),
                neighbors: vec![1],
                center: None,
            },
            // Clockwise winding -> negative_area_cell_count, plus >1 level jump vs cell 0.
            QualityCell {
                vertices: vec![1, 2, 3],
                refine_level: Some(2),
                neighbors: vec![0],
                center: None,
            },
            // Degenerate zero-area cell.
            QualityCell {
                vertices: vec![4, 5, 6],
                refine_level: Some(0),
                neighbors: vec![],
                center: None,
            },
            // Non-finite coordinate cell.
            QualityCell {
                vertices: vec![0, 1, 7],
                refine_level: Some(0),
                neighbors: vec![],
                center: None,
            },
        ];
        let cells_without_neighbors: Vec<QualityCell> = cells_with_neighbors
            .iter()
            .map(|c| QualityCell {
                vertices: c.vertices.clone(),
                refine_level: c.refine_level,
                neighbors: Vec::new(),
                center: None,
            })
            .collect();
        let full = compute(
            &QualityMeshInput {
                vertices: vertices.clone(),
                cells: cells_with_neighbors,
            },
            &QualityThresholds::default(),
        );
        let audit = audit_domain_publication(&QualityMeshInput {
            vertices,
            cells: cells_without_neighbors,
        });

        assert_eq!(audit.cell_count, full.geometry.cell_count);
        assert_eq!(audit.min_angle_deg, full.geometry.min_angle_deg);
        assert_eq!(audit.max_angle_deg, full.geometry.max_angle_deg);
        assert_eq!(
            audit.non_finite_cell_count,
            full.geometry.non_finite_cell_count
        );
        assert_eq!(
            audit.invalid_polygon_count,
            full.geometry.invalid_polygon_count
        );
        assert_eq!(
            audit.zero_area_cell_count,
            full.geometry.zero_area_cell_count
        );
        assert_eq!(
            audit.negative_area_cell_count,
            full.geometry.negative_area_cell_count
        );
        assert_eq!(
            audit.self_intersection_count,
            full.geometry.self_intersection_count
        );
        assert_eq!(
            audit.connected_component_count,
            full.topology.connected_component_count
        );
        let audit_issues: Vec<_> = audit
            .topology_issues
            .iter()
            .map(|i| {
                (
                    i.issue_type.as_str(),
                    i.severity.as_str(),
                    i.message.as_str(),
                )
            })
            .collect();
        let full_issues: Vec<_> = full
            .topology_issues
            .iter()
            .map(|i| {
                (
                    i.issue_type.as_str(),
                    i.severity.as_str(),
                    i.message.as_str(),
                )
            })
            .collect();
        assert!(audit_issues
            .iter()
            .any(|&(kind, _, _)| kind == "transition_discontinuity"));
        assert_eq!(audit_issues, full_issues);
    }

    #[test]
    fn compute_with_derived_neighbors_matches_populated_neighbors_exactly() {
        let vertices = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(2.0, 0.0),
            Point::new(0.0, 1.0),
            Point::new(1.0, 1.0),
            Point::new(2.0, 1.0),
        ];
        let cells_with_neighbors = vec![
            QualityCell {
                vertices: vec![0, 1, 4, 3],
                refine_level: Some(0),
                neighbors: vec![1],
                center: None,
            },
            QualityCell {
                vertices: vec![1, 2, 5, 4],
                refine_level: Some(2),
                neighbors: vec![0],
                center: None,
            },
        ];
        let cells_without_neighbors: Vec<QualityCell> = cells_with_neighbors
            .iter()
            .map(|c| QualityCell {
                vertices: c.vertices.clone(),
                refine_level: c.refine_level,
                neighbors: Vec::new(),
                center: None,
            })
            .collect();

        let full = compute_with_options(
            &QualityMeshInput {
                vertices: vertices.clone(),
                cells: cells_with_neighbors,
            },
            &QualityThresholds::default(),
            QualityComputationOptions {
                expected_euler_characteristic: None,
                derive_neighbors_from_edges: false,
                ..Default::default()
            },
        );
        let derived = compute_with_options(
            &QualityMeshInput {
                vertices,
                cells: cells_without_neighbors,
            },
            &QualityThresholds::default(),
            QualityComputationOptions {
                expected_euler_characteristic: None,
                derive_neighbors_from_edges: true,
                ..Default::default()
            },
        );

        assert_eq!(derived.verdict, full.verdict);
        assert_eq!(derived.geometry.cell_count, full.geometry.cell_count);
        assert_eq!(
            derived.geometry.min_angle_deg.to_bits(),
            full.geometry.min_angle_deg.to_bits()
        );
        assert_eq!(
            derived.geometry.max_angle_deg.to_bits(),
            full.geometry.max_angle_deg.to_bits()
        );
        assert_eq!(
            derived.topology.euler_characteristic,
            full.topology.euler_characteristic
        );
        assert_eq!(
            derived.topology.boundary_loop_count,
            full.topology.boundary_loop_count
        );
        assert_eq!(
            derived.topology.max_adjacent_resolution_ratio.to_bits(),
            full.topology.max_adjacent_resolution_ratio.to_bits()
        );
        assert_eq!(
            derived.topology.transition_continuity_warning_count,
            full.topology.transition_continuity_warning_count
        );
        assert_eq!(
            derived.topology.isolated_refined_cell_count,
            full.topology.isolated_refined_cell_count
        );
        assert_eq!(derived.topology_issues.len(), full.topology_issues.len());
    }

    #[test]
    fn compute_with_options_preserves_error_and_winding_counts_with_precomputed_units() {
        let vertices = vec![
            Point::new(0.0, 0.0),      // 0
            Point::new(1.0, 0.0),      // 1
            Point::new(1.0, 1.0),      // 2
            Point::new(0.0, 1.0),      // 3
            Point::new(0.0, 95.0),     // 4 out-of-range lat
            Point::new(f64::NAN, 0.0), // 5 non-finite
        ];
        let cells = vec![
            // Valid CCW quad
            QualityCell {
                vertices: vec![0, 1, 2, 3],
                refine_level: Some(0),
                neighbors: vec![],
                center: None,
            },
            // Clockwise quad -> negative_area_cell_count
            QualityCell {
                vertices: vec![3, 2, 1, 0],
                refine_level: Some(0),
                neighbors: vec![],
                center: None,
            },
            // Self-intersecting bowtie -> self_intersection_count + invalid_polygon_count
            QualityCell {
                vertices: vec![0, 2, 1, 3],
                refine_level: Some(0),
                neighbors: vec![],
                center: None,
            },
            // Out-of-range latitude -> non_finite_cell_count
            QualityCell {
                vertices: vec![0, 1, 4],
                refine_level: Some(0),
                neighbors: vec![],
                center: None,
            },
            // NaN coordinate -> non_finite_cell_count
            QualityCell {
                vertices: vec![0, 1, 5],
                refine_level: Some(0),
                neighbors: vec![],
                center: None,
            },
        ];
        let report = compute_with_options(
            &QualityMeshInput { vertices, cells },
            &QualityThresholds::default(),
            QualityComputationOptions {
                expected_euler_characteristic: None,
                derive_neighbors_from_edges: true,
                ..Default::default()
            },
        );
        assert_eq!(report.geometry.negative_area_cell_count, 1);
        assert_eq!(report.geometry.self_intersection_count, 1);
        assert_eq!(report.geometry.invalid_polygon_count, 2);
        assert_eq!(report.geometry.non_finite_cell_count, 1);
    }

    #[test]
    fn linear_derived_edge_scan_matches_reference_on_multiedge_warn_and_isolated_cases() {
        // Cell 0 (small, L2) and Cell 1 (large, L0) share TWO boundary/interior edges (1-2 and 3-4)
        // or concave shared border, plus Cell 2 (L1) also borders Cell 1 (L0) and Cell 3 (None)
        // plus degenerate cell 4 (m=2, L2).
        let vertices = vec![
            Point::new(0.0, 0.0), // 0
            Point::new(0.2, 0.0), // 1
            Point::new(0.2, 0.2), // 2
            Point::new(0.0, 0.2), // 3
            Point::new(2.0, 0.0), // 4
            Point::new(2.0, 2.0), // 5
            Point::new(0.0, 2.0), // 6
            Point::new(0.2, 0.1), // 7
            Point::new(4.0, 0.0), // 8
            Point::new(4.0, 2.0), // 9
            Point::new(2.0, 4.0), // 10
        ];
        // Cell 0 shares edges (1,7), (7,2), (2,3) with Cell 1 (multiple edges for same pair!),
        // while Cell 2 & Cell 3 are ~same scale as Cell 1 (ratio < 2.0), so warn pair {0, 1}
        // must be counted ONCE, matching explicit neighbor lists.
        let cells = vec![
            QualityCell {
                vertices: vec![0, 1, 7, 2, 3],
                refine_level: Some(2),
                neighbors: vec![1],
                center: None,
            },
            QualityCell {
                vertices: vec![1, 4, 5, 6, 3, 2, 7],
                refine_level: Some(0),
                neighbors: vec![0, 2, 3],
                center: None,
            },
            QualityCell {
                vertices: vec![4, 8, 9, 5],
                refine_level: Some(1),
                neighbors: vec![1, 3],
                center: None,
            },
            QualityCell {
                vertices: vec![5, 9, 10, 6],
                refine_level: None,
                neighbors: vec![1, 2],
                center: None,
            },
            QualityCell {
                vertices: vec![0, 1],
                refine_level: Some(3),
                neighbors: vec![],
                center: None,
            },
        ];
        let thresholds = QualityThresholds {
            max_adjacent_resolution_ratio_warn: 2.0,
            ..Default::default()
        };

        let derived = compute_with_options(
            &QualityMeshInput {
                vertices: vertices.clone(),
                cells: cells.clone(),
            },
            &thresholds,
            QualityComputationOptions {
                expected_euler_characteristic: None,
                derive_neighbors_from_edges: true,
                ..Default::default()
            },
        );
        let explicit = compute_with_options(
            &QualityMeshInput { vertices, cells },
            &thresholds,
            QualityComputationOptions {
                expected_euler_characteristic: None,
                derive_neighbors_from_edges: false,
                ..Default::default()
            },
        );
        // Cell 0 is isolated refined (L2 > L0); Cell 2 touches Cell 3 (None) -> NOT isolated; Cell 4 has m<3 -> skipped.
        assert_eq!(derived.topology.isolated_refined_cell_count, 1);
        assert_eq!(
            derived.topology.isolated_refined_cell_count,
            explicit.topology.isolated_refined_cell_count
        );
        assert_eq!(derived.topology.transition_continuity_warning_count, 1);
        assert_eq!(
            derived.topology.transition_continuity_warning_count,
            explicit.topology.transition_continuity_warning_count
        );
        assert_eq!(
            derived.topology.max_adjacent_resolution_ratio.to_bits(),
            explicit.topology.max_adjacent_resolution_ratio.to_bits()
        );
        assert_eq!(
            derived.topology.orphan_cell_count,
            explicit.topology.orphan_cell_count
        );
        assert_eq!(
            derived.topology_issues.len(),
            explicit.topology_issues.len()
        );
    }

    #[test]
    fn fused_worst_cell_candidates_and_known_validation_match_reference() {
        let vertices = vec![
            Point::new(0.0, 0.0),
            Point::new(1.0, 0.0),
            Point::new(0.5, 0.866_025_4),
            Point::new(1.5, 0.866_025_4),
            Point::new(1.0, 0.05),
            Point::new(2.0, 0.05),
            Point::new(1.05, 0.055),
        ];
        let cells = vec![
            QualityCell {
                vertices: vec![0, 1, 2],
                neighbors: vec![1],
                refine_level: Some(0),
                center: None,
            },
            QualityCell {
                vertices: vec![1, 3, 2],
                neighbors: vec![0, 2],
                refine_level: Some(2),
                center: None,
            },
            QualityCell {
                vertices: vec![1, 5, 4],
                neighbors: vec![1, 3],
                refine_level: Some(2),
                center: None,
            },
            QualityCell {
                vertices: vec![4, 5, 6],
                neighbors: vec![2],
                refine_level: None,
                center: None,
            },
        ];
        let input = QualityMeshInput { vertices, cells };
        let th = QualityThresholds {
            min_angle_warn_deg: 25.0,
            triangle_angle_window_deg: (25.0, 115.0),
            aspect_ratio_warn: 2.0,
            ..Default::default()
        };
        let report = compute_with_options(
            &input,
            &th,
            QualityComputationOptions {
                derive_neighbors_from_edges: true,
                ..Default::default()
            },
        );
        let (_, ref_worst, ref_repair, _) = evaluate_with_candidates(
            &input,
            &report.geometry,
            &report.topology,
            &report.refine_level_groups,
            &th,
            None,
            None,
            SplitTriangleAngles::default(),
            Some(&topology::CompactEdgeTable::build(&input)),
        );
        assert_eq!(report.worst_cells.len(), ref_worst.len());
        for (a, b) in report.worst_cells.iter().zip(ref_worst.iter()) {
            assert_eq!(a.cell_index, b.cell_index);
            assert_eq!(a.metric, b.metric);
            assert_eq!(a.level, b.level);
            assert_eq!(a.value.to_bits(), b.value.to_bits());
        }
        assert_eq!(report.repair_cells.len(), ref_repair.len());
        assert!(report
            .topology_issues
            .iter()
            .any(|i| i.issue_type == topology::TopologyIssueType::TransitionDiscontinuity));
        assert!(report
            .topology_issues
            .iter()
            .any(|i| i.issue_type == topology::TopologyIssueType::InvalidRefinementLevel));

        // Clean dual hexagon (~120 deg interior angles) must NOT trigger triangle_angle_window_deg
        // candidate filtering when m != 3.
        let mut hex_verts = Vec::with_capacity(6);
        for k in 0..6 {
            let ang = (k as f64) * std::f64::consts::FRAC_PI_3;
            hex_verts.push(Point::new(0.1 * ang.cos(), 0.1 * ang.sin()));
        }
        let hex_input = QualityMeshInput {
            vertices: hex_verts,
            cells: vec![QualityCell {
                vertices: vec![0, 1, 2, 3, 4, 5],
                neighbors: Vec::new(),
                refine_level: Some(0),
                center: None,
            }],
        };
        let hex_th = QualityThresholds {
            triangle_angle_window_deg: (30.0, 100.0),
            ..Default::default()
        };
        let hex_report = compute_with_options(
            &hex_input,
            &hex_th,
            QualityComputationOptions {
                derive_neighbors_from_edges: true,
                ..Default::default()
            },
        );
        let (_, hex_ref_worst, _, _) = evaluate_with_candidates(
            &hex_input,
            &hex_report.geometry,
            &hex_report.topology,
            &hex_report.refine_level_groups,
            &hex_th,
            None,
            None,
            SplitTriangleAngles::default(),
            None,
        );
        assert!(hex_report.worst_cells.is_empty());
        assert_eq!(hex_report.worst_cells.len(), hex_ref_worst.len());
    }

    #[test]
    fn two_tier_boundary_angle_window_passes_snapped_walls_and_guards_interior() {
        // Build a 2-ring regular hexagonal triangle patch (19 verts, 24 tris):
        // the 6 inner triangles around vertex 0 are strictly interior (~60 deg),
        // and the 18 outer triangles touch the open boundary ring (7..19).
        let make_hex_patch = |scale_center: f64, scale_b8: f64| -> QualityMeshInput {
            let mut vertices = Vec::with_capacity(19);
            vertices.push(Point::new(scale_center, 0.0));
            for k in 0..6 {
                let a = (k as f64) * std::f64::consts::FRAC_PI_3;
                vertices.push(Point::new(0.5 * a.cos(), 0.5 * a.sin()));
            }
            for k in 0..12 {
                let a = (k as f64) * (std::f64::consts::PI / 6.0);
                let rr = if k % 2 == 0 {
                    1.0
                } else {
                    0.5 * 3.0_f64.sqrt()
                };
                let s = if k == 1 { scale_b8 } else { 1.0 };
                vertices.push(Point::new(rr * s * a.cos(), rr * s * a.sin()));
            }
            let mut cells = Vec::with_capacity(24);
            let push_tri = |cells: &mut Vec<QualityCell>, a: usize, b: usize, c: usize| {
                cells.push(QualityCell {
                    vertices: vec![a, b, c],
                    neighbors: Vec::new(),
                    refine_level: Some(0),
                    center: None,
                });
            };
            for k in 0..6 {
                push_tri(&mut cells, 0, 1 + k, 1 + (k + 1) % 6);
            }
            for k in 0..6 {
                let b0 = 7 + 2 * k;
                let b1 = 7 + (2 * k + 1) % 12;
                let b2 = 7 + (2 * k + 2) % 12;
                let i0 = 1 + k;
                let i1 = 1 + (k + 1) % 6;
                push_tri(&mut cells, i0, b0, b1);
                push_tri(&mut cells, i0, b1, i1);
                push_tri(&mut cells, i1, b1, b2);
            }
            QualityMeshInput { vertices, cells }
        };
        let opts = QualityComputationOptions {
            derive_neighbors_from_edges: true,
            ..Default::default()
        };
        let strict_th = QualityThresholds {
            min_angle_warn_deg: 25.0,
            boundary_triangle_angle_window_deg: None,
            ..Default::default()
        };
        let two_tier_th = QualityThresholds {
            min_angle_warn_deg: 25.0,
            boundary_triangle_angle_window_deg: Some(BOUNDARY_SNAPPED_TRIANGLE_ANGLE_WINDOW_DEG),
            ..Default::default()
        };
        // Nudge boundary vertex 8 inward to ~88 deg (outside [35, 85], inside [28, 91.5]).
        let mesh = make_hex_patch(0.0, 0.80);
        let strict_rep = compute_with_options(&mesh, &strict_th, opts.clone());
        let two_tier_rep = compute_with_options(&mesh, &two_tier_th, opts.clone());
        assert!(
            strict_rep.geometry.min_angle_deg >= 28.0
                && strict_rep.geometry.max_angle_deg <= 91.5
                && (strict_rep.geometry.min_angle_deg < 35.0
                    || strict_rep.geometry.max_angle_deg > 85.0),
            "test fixture angles out of expected band: min={} max={}",
            strict_rep.geometry.min_angle_deg,
            strict_rep.geometry.max_angle_deg
        );
        assert_eq!(strict_rep.verdict, QualityLevel::Fail);
        assert_ne!(two_tier_rep.verdict, QualityLevel::Fail);

        // In-range but stale W rows must not exempt the same distorted triangles.
        for (rows, accepted) in [(&[8][..], true), (&[1, 2][..], false), (&[12][..], false)] {
            let mut mask = vec![false; mesh.vertices.len()];
            for &row in rows {
                mask[row] = true;
            }
            let report = compute_with_options(
                &mesh,
                &two_tier_th,
                QualityComputationOptions {
                    boundary_wall_vertices: Some(mask),
                    ..opts.clone()
                },
            );
            assert_eq!(report.verdict != QualityLevel::Fail, accepted, "{rows:?}");
        }

        // A boundary triangle outside [28, 91.5] STILL fails the two-tier gate.
        let bad_boundary = make_hex_patch(0.0, 0.65);
        let bad_b_rep = compute_with_options(&bad_boundary, &two_tier_th, opts.clone());
        assert_eq!(bad_b_rep.verdict, QualityLevel::Fail);

        // An interior triangle outside [35, 85] STILL fails the two-tier gate.
        let bad_interior = make_hex_patch(0.25, 1.0);
        let bad_int_rep = compute_with_options(&bad_interior, &two_tier_th, opts);
        assert_eq!(bad_int_rep.verdict, QualityLevel::Fail);
    }

    #[test]
    fn explicit_snap_on_a_disk_larger_than_a_hemisphere_keeps_its_rim() {
        let mut mesh = QualityMeshInput::default();
        mesh.vertices.push(Point::new(0., 90.));
        for i in 0..12 {
            mesh.vertices.push(Point::new(30. * i as f64 - 180., -30.));
            mesh.cells.push(QualityCell {
                vertices: vec![0, i + 1, (i + 1) % 12 + 1],
                neighbors: vec![],
                refine_level: None,
                center: None,
            });
        }
        // Only the two triangles incident on row 1 qualify, even if the pole is listed.
        let mut mask = vec![false; mesh.vertices.len()];
        mask[0] = true;
        mask[1] = true;
        let (_, [interior, wall]) = audit_domain_publication_with_boundary(&mesh, Some(&mask));
        assert_eq!((interior.cells, wall.cells), (10, 2));
    }

    #[test]
    fn annulus_inner_hole_is_never_relaxed_by_outer_wall_window() {
        let n = 12usize;
        let r_in = 0.25_f64;
        let r_out = 0.55_f64;
        let mut vertices = Vec::with_capacity(n * 2);
        for i in 0..n {
            let ang = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
            let r = if i == 0 { r_in * 0.72 } else { r_in };
            vertices.push(Point::new(30.0 + r * ang.cos(), r * ang.sin()));
        }
        for i in 0..n {
            let ang = 2.0 * std::f64::consts::PI * i as f64 / n as f64;
            vertices.push(Point::new(30.0 + r_out * ang.cos(), r_out * ang.sin()));
        }
        let mut cells = Vec::with_capacity(n * 2);
        for i in 0..n {
            let ni = (i + 1) % n;
            let i0 = i;
            let i1 = ni;
            let o0 = n + i;
            let o1 = n + ni;
            cells.push(QualityCell {
                center: None,
                vertices: vec![o0, o1, i0],
                neighbors: vec![],
                refine_level: None,
            });
            cells.push(QualityCell {
                center: None,
                vertices: vec![i0, o1, i1],
                neighbors: vec![],
                refine_level: None,
            });
        }
        let input = QualityMeshInput { vertices, cells };
        let outer_mask = outer_perimeter_boundary_vertices(&input);
        assert!(
            (0..n).all(|i| !outer_mask[i]),
            "inner hole vertices must not be classified as outer wall: {outer_mask:?}"
        );
        assert!(
            (n..2 * n).all(|i| outer_mask[i]),
            "outer perimeter vertices must be classified as outer wall: {outer_mask:?}"
        );
        let mut mask = vec![false; input.vertices.len()];
        mask[0] = true;
        let (_, [interior, wall]) = audit_domain_publication_with_boundary(&input, Some(&mask));
        assert_eq!(wall.cells, 0);
        assert_eq!(interior.cells, input.cells.len());
        mask[n] = true;
        let (_, [_, wall]) = audit_domain_publication_with_boundary(&input, Some(&mask));
        assert_eq!(wall.cells, 3);
        let th = QualityThresholds {
            min_angle_warn_deg: 25.0,
            boundary_triangle_angle_window_deg: Some(BOUNDARY_SNAPPED_TRIANGLE_ANGLE_WINDOW_DEG),
            ..Default::default()
        };
        let rep = compute_with_options(
            &input,
            &th,
            QualityComputationOptions {
                derive_neighbors_from_edges: true,
                boundary_wall_vertices: None,
                ..Default::default()
            },
        );
        assert_eq!(rep.verdict, QualityLevel::Fail);
    }
}
