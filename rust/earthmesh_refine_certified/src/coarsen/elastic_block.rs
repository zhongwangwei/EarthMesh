//! Deterministic coordinate-only repair of a closed transition topology.

use super::dual_repair::{dual_edge_metrics, DualRepairMode, DualRepairOptions, DualRepairScore};
use super::{
    build_stratified_annulus, build_stratified_annulus_from_face_bands,
    full_polygon::minor_arc_crossing_strength, relocation_step_window, FaceBandPlan,
    FullPolygonMergeTrial, GlobalExactMergeTrial, HierarchyComponent, HierarchyLeafMesh,
    RingAnchorKind, StratifiedAnnulus, TransitionTopologyCandidate,
};
use crate::{
    certificate::{
        spherical_triangle_angles, voronoi_cell_is_convex_and_contains_site, AngleContract,
        AngleContractId, AngleWindow, Certificate, CertificateError, GeometryCertificateReport,
        GEOMETRY_INTERIOR_MARGIN_DEGREES,
    },
    coarsen::TransitionTopologyTrial,
    mother_grid::{MotherGrid, VertexAddress},
    remap::SphericalCapIndex,
};
use earthmesh_boundary::SphericalCap;
use earthmesh_geometry::Point;
use earthmesh_mesh::{
    arc_length_unit_sphere, cross, in_circle_on_sphere, magnitude, orientation_on_sphere,
    spherical_circumcenter_from_barycenter, CartesianPoint, MeshState, Sign, VoronoiCell,
};
use earthmesh_quality::QualityThresholds;
use rayon::prelude::*;
use std::cell::RefCell;
use std::collections::{BTreeMap, BTreeSet, HashMap};
use std::sync::atomic::{AtomicU64, Ordering};
use std::sync::Mutex;
use std::sync::OnceLock;
use std::time::Instant;

/// `EARTHMESH_CMRC_ELASTIC_PROFILE=1` splits one elastic solve's wall time
/// into the phase test, energy evaluations, gradient and final certification,
/// and counts the iterations spent in each phase. It is a diagnostic: no
/// branch it adds changes the solve, and `log_elastic_profile` is the only
/// reader. Guide 11.167.
static ELASTIC_PROFILE_ENABLED: OnceLock<bool> = OnceLock::new();
static ELASTIC_PROFILE_PHASE_NS: AtomicU64 = AtomicU64::new(0);
static ELASTIC_PROFILE_ENERGY_NS: AtomicU64 = AtomicU64::new(0);
static ELASTIC_PROFILE_GRADIENT_NS: AtomicU64 = AtomicU64::new(0);
static ELASTIC_PROFILE_CERTIFY_NS: AtomicU64 = AtomicU64::new(0);
static ELASTIC_PROFILE_ENERGY_EVALS: AtomicU64 = AtomicU64::new(0);
static ELASTIC_PROFILE_GRADIENT_CALLS: AtomicU64 = AtomicU64::new(0);
static ELASTIC_PROFILE_CACHE_HITS: AtomicU64 = AtomicU64::new(0);
static ELASTIC_PROFILE_PHASE_ITERATIONS: [AtomicU64; 4] = [
    AtomicU64::new(0),
    AtomicU64::new(0),
    AtomicU64::new(0),
    AtomicU64::new(0),
];

fn elastic_profile_enabled() -> bool {
    *ELASTIC_PROFILE_ENABLED
        .get_or_init(|| std::env::var("EARTHMESH_CMRC_ELASTIC_PROFILE").as_deref() == Ok("1"))
}

fn reset_elastic_profile() {
    for slot in [
        &ELASTIC_PROFILE_PHASE_NS,
        &ELASTIC_PROFILE_ENERGY_NS,
        &ELASTIC_PROFILE_GRADIENT_NS,
        &ELASTIC_PROFILE_CERTIFY_NS,
        &ELASTIC_PROFILE_ENERGY_EVALS,
        &ELASTIC_PROFILE_GRADIENT_CALLS,
        &ELASTIC_PROFILE_CACHE_HITS,
    ] {
        slot.store(0, Ordering::Relaxed);
    }
    for slot in &ELASTIC_PROFILE_PHASE_ITERATIONS {
        slot.store(0, Ordering::Relaxed);
    }
}

fn profile_add(slot: &AtomicU64, started: Instant) {
    slot.fetch_add(started.elapsed().as_nanos() as u64, Ordering::Relaxed);
}

/// One line per elastic solve with the phase/energy/gradient/certification
/// split recorded since the previous call; a no-op unless
/// `EARTHMESH_CMRC_ELASTIC_PROFILE=1`.
pub(crate) fn log_elastic_profile(component: u64) {
    if !elastic_profile_enabled() {
        return;
    }
    let millis = |slot: &AtomicU64| slot.swap(0, Ordering::Relaxed) as f64 / 1.0e6;
    let count = |slot: &AtomicU64| slot.swap(0, Ordering::Relaxed);
    let iterations = ELASTIC_PROFILE_PHASE_ITERATIONS
        .iter()
        .map(|slot| slot.swap(0, Ordering::Relaxed))
        .collect::<Vec<_>>();
    eprintln!(
        "earthmesh_cli: cmrc_profile phase=elastic component={component} \
         phase_iterations={iterations:?} phase_ms={:.1} energy_ms={:.1} energy_evals={} \
         cache_hits={} gradient_ms={:.1} gradient_calls={} certify_ms={:.1}",
        millis(&ELASTIC_PROFILE_PHASE_NS),
        millis(&ELASTIC_PROFILE_ENERGY_NS),
        count(&ELASTIC_PROFILE_ENERGY_EVALS),
        count(&ELASTIC_PROFILE_CACHE_HITS),
        millis(&ELASTIC_PROFILE_GRADIENT_NS),
        count(&ELASTIC_PROFILE_GRADIENT_CALLS),
        millis(&ELASTIC_PROFILE_CERTIFY_NS),
    );
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ElasticBlockLimits {
    pub elastic_iterations: usize,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ElasticTargetMode {
    TrialReference,
    HierarchyEdge,
    HierarchyEdgeAreaDegree,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum GeometryStartId {
    MaterializedSource,
    InheritedDomainWitness { source_domain: GeometryDomainId },
    HierarchySpringEquilibrium,
    RingScaleInterpolation,
    DegreeAngleEquilibrium,
    SignedNormalPlus,
    SignedNormalMinus,
}

impl GeometryStartId {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::MaterializedSource => "MaterializedSource",
            Self::InheritedDomainWitness { .. } => "InheritedDomainWitness",
            Self::HierarchySpringEquilibrium => "HierarchySpringEquilibrium",
            Self::RingScaleInterpolation => "RingScaleInterpolation",
            Self::DegreeAngleEquilibrium => "DegreeAngleEquilibrium",
            Self::SignedNormalPlus => "SignedNormalPlus",
            Self::SignedNormalMinus => "SignedNormalMinus",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
pub enum GeometryDomainId {
    CurrentAnnulus,
    PlusOneOrdinaryRing,
    PlusTwoOrdinaryRings,
}

impl GeometryDomainId {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::CurrentAnnulus => "CurrentAnnulus",
            Self::PlusOneOrdinaryRing => "PlusOneOrdinaryRing",
            Self::PlusTwoOrdinaryRings => "PlusTwoOrdinaryRings",
        }
    }

    pub(crate) fn expansion_rings(self) -> usize {
        match self {
            Self::CurrentAnnulus => 0,
            Self::PlusOneOrdinaryRing => 1,
            Self::PlusTwoOrdinaryRings => 2,
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct AngleConstraintKey {
    pub face: usize,
    pub corner: usize,
    pub angle_deg: f64,
    pub signed_margin_deg: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct AngleMarginObjective {
    pub signed_margin_deg: f64,
    pub worst_constraints: Vec<AngleConstraintKey>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum ElasticSolverMode {
    FiniteDifferenceElastic,
    MarginFiniteDifferenceLexicographic,
    ActiveTangentTrust,
    MaxMinTangentTrust,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LocalGradientStatus {
    UndefinedNearDegenerate,
}

#[derive(Debug, Clone, PartialEq)]
struct LocalAngleGradient {
    angle_deg: f64,
    derivative: [CartesianPoint; 3],
}

#[derive(Debug, Clone, PartialEq)]
struct ActiveTrustStep {
    updates: Vec<(usize, CartesianPoint, CartesianPoint)>,
    predicted_margin_delta: f64,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum MaxMinTrustOutcomeKind {
    Step,
    FirstOrderStationary,
    ContinuousIncomplete,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MaxMinKktEvidence {
    pub outcome: MaxMinTrustOutcomeKind,
    pub active_constraints: usize,
    pub orientation_guards: usize,
    pub projection_sweeps: usize,
    pub current_slack_deg: f64,
    pub achieved_slack_deg: f64,
    pub linearized_upper_bound_deg: f64,
    pub regularized_objective: f64,
    pub projected_stationarity_norm: f64,
}

#[derive(Debug, Clone, Copy, PartialEq)]
struct TrustUpdate {
    accepted: bool,
    ratio: f64,
    next_radius: f64,
}

impl ElasticTargetMode {
    fn uses_hierarchy_edges(self) -> bool {
        !matches!(self, Self::TrialReference)
    }

    fn uses_hierarchy_area_degree(self) -> bool {
        matches!(self, Self::HierarchyEdgeAreaDegree)
    }

    pub fn as_str(self) -> &'static str {
        match self {
            Self::TrialReference => "TrialReference",
            Self::HierarchyEdge => "HierarchyEdge",
            Self::HierarchyEdgeAreaDegree => "HierarchyEdgeAreaDegree",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MotherLevelMetric {
    pub level: usize,
    pub median_edge_length: f64,
    pub median_voronoi_area: f64,
}

#[derive(Debug, Clone, PartialEq, Default)]
pub struct ElasticTargetField {
    pub target_edge_lengths: BTreeMap<(usize, usize), f64>,
    pub target_cell_areas: BTreeMap<usize, f64>,
    pub target_vertex_scales: BTreeMap<usize, f64>,
    pub target_angles: BTreeMap<usize, f64>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ElasticPatch {
    pub domain_id: GeometryDomainId,
    pub topology: TransitionTopologyCandidate,
    pub reference_positions: Vec<CartesianPoint>,
    pub fixed_compact_vertices: Vec<usize>,
    pub movable_compact_vertices: Vec<usize>,
    pub guard_faces: Vec<usize>,
    pub target_mode: ElasticTargetMode,
    pub target_field: ElasticTargetField,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ElasticBlockReport {
    pub component_id: u64,
    pub topology_id: usize,
    pub elastic_iterations: usize,
    pub initial_energy: f64,
    pub final_energy: f64,
    pub moved_compact_vertices: Vec<usize>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct MovementDistribution {
    pub count: usize,
    pub min: f64,
    pub p50: f64,
    pub p90: f64,
    pub max: f64,
    pub sum: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ActiveBoundaryConstraintRatio {
    pub numerator: usize,
    pub denominator: usize,
    pub ratio: f64,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GeometryFailureDiagnostics {
    pub movement_distribution: MovementDistribution,
    pub worst_triangle_guard_distance: Option<usize>,
    pub active_boundary_constraint_ratio: Option<ActiveBoundaryConstraintRatio>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct GeometryFailureWitness {
    pub mesh: HierarchyLeafMesh,
    pub patch: ElasticPatch,
}

/// A certified solve. `geometry` is what certified it: the whole mesh's
/// certificate, unless the caller certified only the faces that changed
/// (`solve_elastic_patch_scoped`, guide 11.143).
#[derive(Debug, Clone, PartialEq)]
pub struct ElasticBlockTrial<G = GeometryCertificateReport> {
    pub mesh: HierarchyLeafMesh,
    pub patch: ElasticPatch,
    pub geometry: G,
    pub report: ElasticBlockReport,
}

#[derive(Debug, Clone, PartialEq)]
pub enum ElasticBlockOutcome<G = GeometryCertificateReport> {
    Certified(Box<ElasticBlockTrial<G>>),
    ElasticNoImprovement {
        elastic_iterations: usize,
        initial_energy: f64,
        final_energy: f64,
        final_phase: ElasticBlockPhase,
        reason: String,
        failed_guard_face: Option<usize>,
        global_angle_degrees: Option<(f64, f64)>,
        guard_angle_degrees: Option<(f64, f64)>,
        diagnostics: Option<GeometryFailureDiagnostics>,
        witness: Box<GeometryFailureWitness>,
    },
    SearchBudgetExhausted {
        elastic_iterations: usize,
        initial_energy: f64,
        final_energy: f64,
        final_phase: ElasticBlockPhase,
        reason: String,
        failed_guard_face: Option<usize>,
        global_angle_degrees: Option<(f64, f64)>,
        guard_angle_degrees: Option<(f64, f64)>,
        diagnostics: Option<GeometryFailureDiagnostics>,
        witness: Box<GeometryFailureWitness>,
    },
    RequiresDifferentTopology {
        elastic_iterations: usize,
        initial_energy: f64,
        final_energy: f64,
        final_phase: ElasticBlockPhase,
        reason: String,
        failed_guard_face: Option<usize>,
        global_angle_degrees: Option<(f64, f64)>,
        guard_angle_degrees: Option<(f64, f64)>,
        diagnostics: Option<GeometryFailureDiagnostics>,
        witness: Box<GeometryFailureWitness>,
    },
    InvalidPatch {
        reason: String,
    },
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub enum ElasticBlockPhase {
    Untangle,
    AngleFeasibility,
    DelaunayVoronoiFeasibility,
    Interior,
}

struct EnergyContext {
    reference_edge_lengths: HashMap<(usize, usize), f64>,
    target_angles: HashMap<usize, f64>,
    /// Known fixed open sites have angle windows, but no closed-cell target.
    edge_sites: BTreeSet<usize>,
    guard_edges: Vec<(usize, usize)>,
    guard_faces: Vec<usize>,
    guard_seeds: Vec<(usize, usize)>,
    dual_pairs: Vec<DualPair>,
    derivatives: BTreeMap<usize, DerivativeContext>,
    reference_dual_areas: BTreeMap<usize, Option<f64>>,
    /// Every guard-face vertex's fan, when the patch can be proved
    /// untangled without the crossing scan (`provably_untangled`); `None`
    /// when it cannot.
    fans: Option<Vec<VertexFan>>,
    /// Whether every guard-face vertex's degree is in the window: the
    /// topological half of the region certificate's penalty, fixed for the
    /// whole solve (`region_degrees_pass`).
    degrees_pass: bool,
    /// The window, in radians, that the angle penalty pushes every corner
    /// into with its full weight, and the interior barrier keeps it in: the
    /// angle contract's internal window narrowed by the interior margin, the
    /// one the phase test reads (`geometry_interior_passes_with`).
    angle_window: (f64, f64),
    /// The contract's preferred window, narrowed the same way, where it has
    /// one: a corner the certificate accepts outside it is pushed back with
    /// `PREFERRED_WINDOW_WEIGHT` of the window's weight.
    preferred_window: Option<(f64, f64)>,
}

/// One vertex's guard faces, as (index into `guard_faces`, corner), and
/// whether they close round it.
struct VertexFan {
    closed: bool,
    corners: Vec<(usize, usize)>,
}

#[derive(Clone, Copy)]
struct DualPair {
    face: usize,
    opposite: usize,
}

struct DerivativeContext {
    guard_edges: Vec<(usize, usize)>,
    guard_faces: Vec<usize>,
    guard_seeds: Vec<(usize, usize)>,
    dual_pairs: Vec<DualPair>,
}

struct DualEnergy {
    hard_feasible: bool,
    violation: f64,
    center: f64,
    area: f64,
}

impl ElasticPatch {
    pub fn from_transition(trial: &TransitionTopologyTrial) -> Result<Self, String> {
        Self::from_transition_with_domain(trial, GeometryDomainId::CurrentAnnulus)
    }

    pub(crate) fn from_transition_with_domain(
        trial: &TransitionTopologyTrial,
        domain_id: GeometryDomainId,
    ) -> Result<Self, String> {
        let mesh = &trial.mesh.mesh;
        if trial.mesh.source_vertex_slots.len() != mesh.vertices().len() {
            return Err("transition source-slot map does not match compact vertices".into());
        }

        let source_to_compact = trial
            .mesh
            .source_vertex_slots
            .iter()
            .copied()
            .enumerate()
            .filter_map(|(compact, source)| source.map(|source| (source, compact)))
            .collect::<BTreeMap<_, _>>();
        let fixed_sources = trial
            .boundary
            .fine_outer_cycles
            .iter()
            .chain(&trial.boundary.coarse_inner_cycles)
            .flat_map(|cycle| cycle.iter().copied())
            .chain(trial.boundary.seam.iter().copied())
            .chain(trial.boundary.pentagon.iter().copied())
            .collect::<BTreeSet<_>>();

        let transition_parents = trial
            .boundary
            .halo_parents
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        let mut transition_compact_vertices = trial
            .candidate
            .source_active_vertices
            .iter()
            .copied()
            .map(|source| {
                source_to_compact.get(&source).copied().ok_or_else(|| {
                    format!("transition source vertex {source} is absent from the compact mesh")
                })
            })
            .collect::<Result<BTreeSet<_>, _>>()?;
        for face in mesh.active_triangle_slots() {
            let belongs_to_transition = trial.mesh.triangle_addresses[face]
                .and_then(|address| address.parent_2_to_1())
                .is_some_and(|parent| transition_parents.contains(&parent));
            if belongs_to_transition {
                transition_compact_vertices.extend(mesh.triangles()[face]);
            }
        }
        let base_movable = transition_compact_vertices
            .into_iter()
            .filter(|&compact| {
                trial.mesh.source_vertex_slots[compact]
                    .is_some_and(|source| !fixed_sources.contains(&source))
            })
            .collect::<BTreeSet<_>>();
        let permanent_fixed = trial
            .boundary
            .pentagon
            .iter()
            .filter_map(|source| source_to_compact.get(source).copied())
            .collect::<BTreeSet<_>>();
        let movable_compact_vertices = expand_movable_domain(
            mesh,
            &trial.mesh.source_vertex_slots,
            &base_movable,
            &permanent_fixed,
            domain_id,
        );
        if movable_compact_vertices.is_empty() {
            return Err("closed transition topology has no movable interior vertex".into());
        }

        let guard_faces = mesh
            .active_triangle_slots()
            .filter(|&face| {
                mesh.triangles()[face]
                    .iter()
                    .any(|site| movable_compact_vertices.contains(site))
            })
            .collect::<BTreeSet<_>>();
        if guard_faces.is_empty() {
            return Err("movable transition vertices have no incident guard faces".into());
        }
        let fixed_compact_vertices = guard_faces
            .iter()
            .flat_map(|&face| mesh.triangles()[face])
            .filter(|site| !movable_compact_vertices.contains(site))
            .collect::<BTreeSet<_>>();

        Ok(Self {
            domain_id,
            topology: trial.candidate.clone(),
            reference_positions: mesh.vertices().to_vec(),
            fixed_compact_vertices: fixed_compact_vertices.into_iter().collect(),
            movable_compact_vertices: movable_compact_vertices.into_iter().collect(),
            guard_faces: guard_faces.into_iter().collect(),
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        })
    }
    pub fn from_full_polygon_merge(
        source: &MotherGrid,
        component: &HierarchyComponent,
        trial: &FullPolygonMergeTrial,
        physical_fixed_sources: &BTreeSet<usize>,
    ) -> Result<Self, String> {
        Self::from_full_polygon_merge_with_domain(
            source,
            component,
            trial,
            physical_fixed_sources,
            GeometryDomainId::CurrentAnnulus,
        )
    }

    pub fn from_global_exact_merge_with_domain(
        source: &MotherGrid,
        component: &HierarchyComponent,
        trial: &GlobalExactMergeTrial,
        physical_fixed_sources: &BTreeSet<usize>,
        domain_id: GeometryDomainId,
    ) -> Result<Self, String> {
        let mesh = &trial.mesh.mesh;
        let source_slots = &trial.mesh.source_vertex_slots;
        if source_slots.len() != mesh.vertices().len() {
            return Err("global exact source-slot map does not match compact vertices".into());
        }
        let source_to_compact = source_slots
            .iter()
            .copied()
            .enumerate()
            .filter_map(|(compact, source)| source.map(|source| (source, compact)))
            .collect::<BTreeMap<_, _>>();
        let permanent_fixed = source
            .addresses
            .iter()
            .enumerate()
            .filter_map(|(slot, address)| {
                (physical_fixed_sources.contains(&slot)
                    || matches!(address, Some(VertexAddress::IcosahedronVertex(_))))
                .then_some(slot)
            })
            .collect::<BTreeSet<_>>();
        let permanent_fixed_compact = source_set_to_compact(
            &source_to_compact,
            &permanent_fixed,
            mesh,
            "global exact fixed source vertex",
        )?
        .into_iter()
        .collect::<BTreeSet<_>>();
        let base_movable_sources = trial
            .custom_triangles
            .iter()
            .flatten()
            .copied()
            .filter(|slot| !permanent_fixed.contains(slot))
            .collect::<BTreeSet<_>>();
        let base_movable = source_set_to_compact(
            &source_to_compact,
            &base_movable_sources,
            mesh,
            "global exact movable source vertex",
        )?
        .into_iter()
        .collect::<BTreeSet<_>>();
        let movable_compact_vertices = expand_movable_domain(
            mesh,
            source_slots,
            &base_movable,
            &permanent_fixed_compact,
            domain_id,
        );
        if movable_compact_vertices.is_empty() {
            return Err("global exact geometry domain has no movable source vertex".into());
        }
        let guard_faces = incident_faces(mesh, &movable_compact_vertices);
        let fixed_compact_vertices = guard_faces
            .iter()
            .flat_map(|&face| mesh.triangles()[face])
            .filter(|site| !movable_compact_vertices.contains(site))
            .collect::<BTreeSet<_>>();
        let topology = TransitionTopologyCandidate {
            component_id: component.id,
            topology_id: trial.evidence.states_examined,
            core_parents: component.core_parents.clone(),
            custom_transition_triangles: BTreeMap::new(),
            source_triangles: trial.custom_triangles.clone(),
            source_active_vertices: movable_compact_vertices
                .iter()
                .chain(&fixed_compact_vertices)
                .filter_map(|&compact| source_slots[compact])
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect(),
            source_degree_forecast: trial.evidence.vertex_degrees.clone(),
        };
        Ok(Self {
            domain_id,
            topology,
            reference_positions: mesh.vertices().to_vec(),
            fixed_compact_vertices: fixed_compact_vertices.into_iter().collect(),
            movable_compact_vertices: movable_compact_vertices.into_iter().collect(),
            guard_faces: guard_faces.into_iter().collect(),
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        })
    }

    pub fn from_full_polygon_merge_with_domain(
        source: &MotherGrid,
        component: &HierarchyComponent,
        trial: &FullPolygonMergeTrial,
        physical_fixed_sources: &BTreeSet<usize>,
        domain_id: GeometryDomainId,
    ) -> Result<Self, String> {
        let stratified = build_stratified_annulus(source, component).map_err(|error| {
            format!("stratified annulus rejected free-interface patch: {error:?}")
        })?;
        Self::from_full_polygon_merge_with_stratified(
            source,
            component,
            trial,
            physical_fixed_sources,
            domain_id,
            stratified,
        )
    }

    pub fn from_face_band_full_polygon_merge_with_domain(
        source: &MotherGrid,
        component: &HierarchyComponent,
        plan: &FaceBandPlan,
        trial: &FullPolygonMergeTrial,
        physical_fixed_sources: &BTreeSet<usize>,
        domain_id: GeometryDomainId,
    ) -> Result<Self, String> {
        let stratified = build_stratified_annulus_from_face_bands(source, component, plan)
            .map_err(|error| {
                format!("face-band annulus rejected free-interface patch: {error:?}")
            })?;
        Self::from_full_polygon_merge_with_stratified(
            source,
            component,
            trial,
            physical_fixed_sources,
            domain_id,
            stratified,
        )
    }

    fn from_full_polygon_merge_with_stratified(
        source: &MotherGrid,
        component: &HierarchyComponent,
        trial: &FullPolygonMergeTrial,
        physical_fixed_sources: &BTreeSet<usize>,
        domain_id: GeometryDomainId,
        stratified: StratifiedAnnulus,
    ) -> Result<Self, String> {
        let mesh = &trial.global_trial.mesh.mesh;
        let source_slots = &trial.global_trial.mesh.source_vertex_slots;
        if source_slots.len() != mesh.vertices().len() {
            return Err("full-polygon source-slot map does not match compact vertices".into());
        }
        let source_to_compact = source_slots
            .iter()
            .copied()
            .enumerate()
            .filter_map(|(compact, source)| source.map(|source| (source, compact)))
            .collect::<BTreeMap<_, _>>();
        let anchor_sources = source
            .addresses
            .iter()
            .enumerate()
            .filter_map(|(slot, address)| {
                matches!(address, Some(VertexAddress::IcosahedronVertex(_))).then_some(slot)
            })
            .chain(
                stratified
                    .link_contracts
                    .iter()
                    .filter_map(|(&source, contract)| {
                        matches!(
                            contract.anchor_kind,
                            RingAnchorKind::IcosahedronPentagon { .. }
                        )
                        .then_some(source)
                    }),
            )
            .collect::<BTreeSet<_>>();
        let fixed_position_sources = stratified
            .coupled
            .inner_guard
            .vertices
            .iter()
            .chain(&stratified.coupled.coarse_interface.vertices)
            .chain(
                stratified
                    .coupled
                    .intermediate_rings
                    .iter()
                    .flat_map(|ring| ring.vertices.iter()),
            )
            .chain(&stratified.coupled.fine_interface.vertices)
            .chain(&stratified.coupled.outer_guard.vertices)
            .filter_map(|vertex| vertex.fixed_position.then_some(vertex.source_slot))
            .chain(
                stratified
                    .coupled
                    .boundary_contracts
                    .iter()
                    .filter_map(|contract| contract.fixed_position.then_some(contract.source_slot)),
            )
            .collect::<BTreeSet<_>>();
        let current_guard_sources = stratified
            .coupled
            .inner_guard
            .vertices
            .iter()
            .chain(stratified.coupled.outer_guard.vertices.iter())
            .map(|vertex| vertex.source_slot)
            .collect::<BTreeSet<_>>();
        let current_fixed_sources = physical_fixed_sources
            .iter()
            .copied()
            .chain(current_guard_sources.iter().copied())
            .chain(anchor_sources.iter().copied())
            .chain(fixed_position_sources.iter().copied())
            .collect::<BTreeSet<_>>();
        let current_fixed_compact_domain = source_set_to_compact(
            &source_to_compact,
            &current_fixed_sources,
            mesh,
            "free-interface current fixed source vertex",
        )?
        .into_iter()
        .collect::<BTreeSet<_>>();
        let permanent_fixed_sources = physical_fixed_sources
            .iter()
            .copied()
            .chain(anchor_sources.iter().copied())
            .collect::<BTreeSet<_>>();
        let permanent_fixed_compact = source_set_to_compact(
            &source_to_compact,
            &permanent_fixed_sources,
            mesh,
            "free-interface permanent fixed source vertex",
        )?
        .into_iter()
        .collect::<BTreeSet<_>>();
        let current_movable_sources = trial
            .global_trial
            .custom_triangles
            .iter()
            .flat_map(|triangle| triangle.iter().copied())
            .chain(stratified.traces.iter().flat_map(|trace| {
                trace
                    .occurrences
                    .iter()
                    .map(|occurrence| occurrence.source_slot)
            }))
            .chain(
                stratified
                    .shared_junctions
                    .iter()
                    .map(|junction| junction.source_slot),
            )
            .chain(
                trial
                    .global_trial
                    .evidence
                    .selected_ears
                    .iter()
                    .flat_map(|ear| {
                        [
                            ear.removed_neighbour_slot,
                            ear.inserted_chord.0,
                            ear.inserted_chord.1,
                        ]
                    }),
            )
            .filter(|source| {
                !current_fixed_sources.contains(source) && !anchor_sources.contains(source)
            })
            .collect::<BTreeSet<_>>();
        if current_movable_sources.is_empty() {
            return Err("full-polygon free-interface patch has no movable source vertex".into());
        }

        let mut current_movable_compact_vertices = source_set_to_compact(
            &source_to_compact,
            &current_movable_sources,
            mesh,
            "free-interface movable source vertex",
        )?
        .into_iter()
        .collect::<BTreeSet<_>>();
        loop {
            let guard_faces = incident_faces(mesh, &current_movable_compact_vertices);
            let next_movable = guard_faces
                .iter()
                .flat_map(|&face| mesh.triangles()[face])
                .filter(|site| !current_fixed_compact_domain.contains(site))
                .filter(|&site| source_slots[site].is_some())
                .collect::<BTreeSet<_>>();
            if next_movable == current_movable_compact_vertices {
                break;
            }
            current_movable_compact_vertices = next_movable;
        }
        let movable_compact_vertices = expand_movable_domain(
            mesh,
            source_slots,
            &current_movable_compact_vertices,
            &permanent_fixed_compact,
            domain_id,
        );
        let movable_sources = movable_compact_vertices
            .iter()
            .filter_map(|&compact| source_slots[compact])
            .collect::<BTreeSet<_>>();
        if movable_compact_vertices.is_empty() {
            return Err("full-polygon free-interface movable closure is empty".into());
        }
        let guard_faces = incident_faces(mesh, &movable_compact_vertices);
        if guard_faces.is_empty() {
            return Err("full-polygon free-interface movable vertices have no guard faces".into());
        }
        let fixed_compact_vertices = guard_faces
            .iter()
            .flat_map(|&face| mesh.triangles()[face])
            .filter(|site| !movable_compact_vertices.contains(site))
            .collect::<BTreeSet<_>>();
        let topology = TransitionTopologyCandidate {
            component_id: component.id,
            topology_id: trial.evidence.states_examined,
            core_parents: component.core_parents.clone(),
            custom_transition_triangles: BTreeMap::new(),
            source_triangles: trial.global_trial.custom_triangles.clone(),
            source_active_vertices: movable_sources
                .iter()
                .chain(
                    fixed_compact_vertices
                        .iter()
                        .filter_map(|&site| source_slots[site].as_ref()),
                )
                .copied()
                .collect::<BTreeSet<_>>()
                .into_iter()
                .collect(),
            source_degree_forecast: trial.global_trial.evidence.vertex_degrees.clone(),
        };
        Ok(Self {
            domain_id,
            topology,
            reference_positions: mesh.vertices().to_vec(),
            fixed_compact_vertices: fixed_compact_vertices.into_iter().collect(),
            movable_compact_vertices: movable_compact_vertices.into_iter().collect(),
            guard_faces: guard_faces.into_iter().collect(),
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        })
    }

    pub fn with_hierarchy_targets(
        mut self,
        source: &MotherGrid,
        target: &HierarchyLeafMesh,
        source_levels: &[Option<usize>],
        target_mode: ElasticTargetMode,
    ) -> Result<Self, String> {
        self.target_mode = target_mode;
        self.target_field = if target_mode.uses_hierarchy_edges() {
            hierarchy_target_field(source, target, source_levels, &self)?
        } else {
            ElasticTargetField::default()
        };
        Ok(self)
    }

    pub(crate) fn with_face_band_trace_targets(
        mut self,
        source: &MotherGrid,
        target: &HierarchyLeafMesh,
        component: &HierarchyComponent,
        plan: &FaceBandPlan,
        source_levels: &[Option<usize>],
    ) -> Result<Self, String> {
        if plan.band_count != 3 {
            return Ok(self);
        }
        let stratified = build_stratified_annulus_from_face_bands(source, component, plan)
            .map_err(|error| format!("face-band trace targets rejected annulus: {error:?}"))?;
        if stratified.traces.len() != 4 {
            return Err(format!(
                "W3 trace targets require four traces, got {}",
                stratified.traces.len()
            ));
        }
        let metrics = mother_level_metrics(&source.mesh, source_levels)?;
        let coarse = metrics
            .values()
            .max_by(|left, right| left.median_edge_length.total_cmp(&right.median_edge_length))
            .ok_or_else(|| "W3 trace targets have no mother-level metrics".to_string())?;
        let source_to_compact = target
            .source_vertex_slots
            .iter()
            .copied()
            .enumerate()
            .filter_map(|(compact, source)| source.map(|source| (source, compact)))
            .collect::<BTreeMap<_, _>>();
        for (k, trace) in stratified.traces.iter().enumerate() {
            let scale = w3_trace_scale(coarse.median_edge_length, k);
            let area = coarse.median_voronoi_area * (scale / coarse.median_edge_length).powi(2);
            for occurrence in &trace.occurrences {
                let compact = source_to_compact
                    .get(&occurrence.source_slot)
                    .copied()
                    .ok_or_else(|| {
                        format!(
                            "W3 trace source vertex {} is absent from target mesh",
                            occurrence.source_slot
                        )
                    })?;
                self.target_field
                    .target_vertex_scales
                    .insert(compact, scale);
                self.target_field.target_cell_areas.insert(compact, area);
            }
        }
        for &face in &self.guard_faces {
            for edge in local_triangle_edges(target.mesh.triangles()[face]) {
                let Some(&left) = self.target_field.target_vertex_scales.get(&edge.0) else {
                    continue;
                };
                let Some(&right) = self.target_field.target_vertex_scales.get(&edge.1) else {
                    continue;
                };
                self.target_field
                    .target_edge_lengths
                    .insert(edge, (left * right).sqrt());
            }
        }
        Ok(self)
    }

    pub(crate) fn expanded_nested_domain(
        &self,
        source: &MotherGrid,
        target: &HierarchyLeafMesh,
        source_levels: &[Option<usize>],
        physical_fixed_sources: &BTreeSet<usize>,
        source_domain: GeometryDomainId,
        target_domain: GeometryDomainId,
    ) -> Result<Self, String> {
        let source_rings = source_domain.expansion_rings();
        let target_rings = target_domain.expansion_rings();
        if self.domain_id != source_domain {
            return Err(format!(
                "nested geometry patch domain {} does not match source {}",
                self.domain_id.as_str(),
                source_domain.as_str()
            ));
        }
        if target_rings <= source_rings {
            return Err(format!(
                "nested geometry target {} must strictly contain source {}",
                target_domain.as_str(),
                source_domain.as_str()
            ));
        }
        if target.source_vertex_slots.len() != target.mesh.vertices().len()
            || self.reference_positions.len() != target.mesh.vertices().len()
        {
            return Err("nested geometry source-slot/reference map does not match mesh".into());
        }
        if target
            .source_vertex_slots
            .iter()
            .flatten()
            .any(|&slot| slot >= source.addresses.len())
        {
            return Err("nested geometry source slot is outside the mother grid".into());
        }

        let permanent_fixed = target
            .source_vertex_slots
            .iter()
            .copied()
            .enumerate()
            .filter_map(|(compact, source_slot)| {
                source_slot
                    .filter(|&slot| {
                        physical_fixed_sources.contains(&slot)
                            || matches!(
                                source.addresses.get(slot),
                                Some(Some(VertexAddress::IcosahedronVertex(_)))
                            )
                    })
                    .map(|_| compact)
            })
            .collect::<BTreeSet<_>>();
        let base_movable = self
            .movable_compact_vertices
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        let movable_compact_vertices = expand_movable_domain_by_rings(
            &target.mesh,
            &target.source_vertex_slots,
            &base_movable,
            &permanent_fixed,
            target_rings - source_rings,
        );
        let guard_faces = incident_faces(&target.mesh, &movable_compact_vertices);
        let fixed_compact_vertices = guard_faces
            .iter()
            .flat_map(|&face| target.mesh.triangles()[face])
            .filter(|site| !movable_compact_vertices.contains(site))
            .collect::<BTreeSet<_>>();
        let mut topology = self.topology.clone();
        topology.source_active_vertices = movable_compact_vertices
            .iter()
            .chain(&fixed_compact_vertices)
            .filter_map(|&compact| target.source_vertex_slots[compact])
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        let mut patch = Self {
            domain_id: target_domain,
            topology,
            reference_positions: self.reference_positions.clone(),
            fixed_compact_vertices: fixed_compact_vertices.into_iter().collect(),
            movable_compact_vertices: movable_compact_vertices.into_iter().collect(),
            guard_faces: guard_faces.into_iter().collect(),
            target_mode: self.target_mode,
            target_field: ElasticTargetField::default(),
        };
        if patch.target_mode.uses_hierarchy_edges() {
            patch.target_field = hierarchy_target_field(source, target, source_levels, &patch)?;
        }
        Ok(patch)
    }

    pub(crate) fn restricted_to_movable(
        &self,
        target: &HierarchyLeafMesh,
        movable: &BTreeSet<usize>,
    ) -> Result<Self, String> {
        if movable.is_empty()
            || !movable
                .iter()
                .all(|site| self.movable_compact_vertices.contains(site))
        {
            return Err("restricted geometry block is empty or outside the target domain".into());
        }
        let guard_faces = incident_faces(&target.mesh, movable);
        let fixed_compact_vertices = guard_faces
            .iter()
            .flat_map(|&face| target.mesh.triangles()[face])
            .filter(|site| !movable.contains(site))
            .collect::<BTreeSet<_>>();
        let mut topology = self.topology.clone();
        topology.source_active_vertices = movable
            .iter()
            .chain(&fixed_compact_vertices)
            .filter_map(|&compact| target.source_vertex_slots[compact])
            .collect::<BTreeSet<_>>()
            .into_iter()
            .collect();
        Ok(Self {
            domain_id: self.domain_id,
            topology,
            reference_positions: self.reference_positions.clone(),
            fixed_compact_vertices: fixed_compact_vertices.into_iter().collect(),
            movable_compact_vertices: movable.iter().copied().collect(),
            guard_faces: guard_faces.into_iter().collect(),
            target_mode: self.target_mode,
            target_field: self.target_field.clone(),
        })
    }
}

fn w3_trace_scale(coarse_scale: f64, trace_index: usize) -> f64 {
    coarse_scale * 2.0f64.powf(-(trace_index as f64) / 3.0)
}

fn target_mode_uses_area(mode: ElasticTargetMode) -> bool {
    mode.uses_hierarchy_area_degree()
}

fn hierarchy_target_field(
    source: &MotherGrid,
    target: &HierarchyLeafMesh,
    source_levels: &[Option<usize>],
    patch: &ElasticPatch,
) -> Result<ElasticTargetField, String> {
    if source_levels.len() != source.mesh.vertices().len() {
        return Err("source level slots do not match source mesh vertices".into());
    }
    if target.source_vertex_slots.len() != target.mesh.vertices().len() {
        return Err("target source-slot map does not match target mesh vertices".into());
    }
    let metrics = mother_level_metrics(&source.mesh, source_levels)?;
    let mut field = ElasticTargetField::default();
    let degrees = vertex_degrees(&target.mesh);
    for face in &patch.guard_faces {
        let triangle = target.mesh.triangles()[*face];
        for site in triangle {
            let level = target_source_level(target, source_levels, site)?;
            let metric = metrics
                .get(&level)
                .ok_or_else(|| format!("missing mother level metric for level {level}"))?;
            field
                .target_vertex_scales
                .insert(site, metric.median_edge_length);
            field
                .target_cell_areas
                .insert(site, metric.median_voronoi_area);
            if degrees[site] != 0 {
                field
                    .target_angles
                    .insert(site, std::f64::consts::TAU / degrees[site] as f64);
            }
        }
        for edge in local_triangle_edges(triangle) {
            let left = target_source_level(target, source_levels, edge.0)?;
            let right = target_source_level(target, source_levels, edge.1)?;
            let left = metrics[&left].median_edge_length;
            let right = metrics[&right].median_edge_length;
            field
                .target_edge_lengths
                .insert(edge, (left * right).sqrt());
        }
    }
    Ok(field)
}

fn target_source_level(
    target: &HierarchyLeafMesh,
    source_levels: &[Option<usize>],
    site: usize,
) -> Result<usize, String> {
    let source = target
        .source_vertex_slots
        .get(site)
        .and_then(|source| *source)
        .ok_or_else(|| format!("target site {site} has no source slot for hierarchy targets"))?;
    source_levels
        .get(source)
        .and_then(|level| *level)
        .ok_or_else(|| format!("source site {source} has no hierarchy level"))
}

fn mother_level_metrics(
    mesh: &MeshState,
    source_levels: &[Option<usize>],
) -> Result<BTreeMap<usize, MotherLevelMetric>, String> {
    let mut edge_lengths = BTreeMap::<usize, Vec<f64>>::new();
    let mut areas = mother_level_voronoi_areas(mesh, source_levels);
    let mut edges = BTreeSet::new();
    for face in mesh.active_triangle_slots() {
        let triangle = mesh.triangles()[face];
        for edge in local_triangle_edges(triangle) {
            edges.insert(edge);
        }
    }
    for (left, right) in edges {
        let Some(left_level) = source_levels.get(left).and_then(|level| *level) else {
            continue;
        };
        let Some(right_level) = source_levels.get(right).and_then(|level| *level) else {
            continue;
        };
        if left_level == right_level {
            let length = arc_length_unit_sphere(mesh.vertices()[left], mesh.vertices()[right]);
            if length.is_finite() && length > 0.0 {
                edge_lengths.entry(left_level).or_default().push(length);
            }
        }
    }
    edge_lengths
        .into_iter()
        .map(|(level, mut lengths)| {
            let mut level_areas = areas.remove(&level).unwrap_or_default();
            let median_edge_length = median(&mut lengths)
                .ok_or_else(|| format!("level {level} has no finite source edges"))?;
            let median_voronoi_area = median(&mut level_areas)
                .ok_or_else(|| format!("level {level} has no finite source Voronoi areas"))?;
            Ok((
                level,
                MotherLevelMetric {
                    level,
                    median_edge_length,
                    median_voronoi_area,
                },
            ))
        })
        .collect()
}

fn mother_level_voronoi_areas(
    mesh: &MeshState,
    source_levels: &[Option<usize>],
) -> BTreeMap<usize, Vec<f64>> {
    let mut areas = BTreeMap::<usize, Vec<f64>>::new();
    let mut area_seeds = BTreeMap::<usize, usize>::new();
    for face in mesh.active_triangle_slots() {
        for site in mesh.triangles()[face] {
            if source_levels.get(site).and_then(|level| *level).is_some() {
                area_seeds.entry(site).or_insert(face);
            }
        }
    }
    for (site, seed) in area_seeds {
        let Some(level) = source_levels.get(site).and_then(|level| *level) else {
            continue;
        };
        if let Ok(cell) = mesh.voronoi_cell_from(site, seed) {
            if let Some(area) = cell
                .area_on_unit_sphere()
                .filter(|area| area.is_finite() && *area > 0.0)
            {
                areas.entry(level).or_default().push(area);
            }
        }
    }
    areas
}

pub(super) fn local_triangle_edges([a, b, c]: [usize; 3]) -> [(usize, usize); 3] {
    [
        (a.min(b), a.max(b)),
        (b.min(c), b.max(c)),
        (c.min(a), c.max(a)),
    ]
}

fn median(values: &mut [f64]) -> Option<f64> {
    if values.is_empty() {
        return None;
    }
    values.sort_by(f64::total_cmp);
    let mid = values.len() / 2;
    if values.len().is_multiple_of(2) {
        Some((values[mid - 1] + values[mid]) * 0.5)
    } else {
        Some(values[mid])
    }
}

pub fn solve_elastic_transition_block(
    transition: &TransitionTopologyTrial,
    limits: ElasticBlockLimits,
) -> ElasticBlockOutcome {
    let patch = match ElasticPatch::from_transition(transition) {
        Ok(patch) => patch,
        Err(reason) => return ElasticBlockOutcome::InvalidPatch { reason },
    };
    solve_elastic_patch(&transition.mesh, patch, limits)
}

pub fn initial_elastic_phase(
    source: &HierarchyLeafMesh,
    patch: &ElasticPatch,
) -> Result<ElasticBlockPhase, String> {
    validate_patch(source, patch)?;
    let guard_faces = patch.guard_faces.iter().copied().collect::<BTreeSet<_>>();
    let context = EnergyContext::new(&source.mesh, patch, AngleContractId::default())?;
    Ok(energy_phase(
        &Certificate::internal(),
        &source.mesh,
        &guard_faces,
        &context,
    ))
}

pub fn solve_elastic_patch(
    source: &HierarchyLeafMesh,
    patch: ElasticPatch,
    limits: ElasticBlockLimits,
) -> ElasticBlockOutcome {
    solve_elastic_patch_with_contract(source, patch, limits, AngleContractId::default())
}

pub(super) fn solve_elastic_patch_with_contract(
    source: &HierarchyLeafMesh,
    patch: ElasticPatch,
    limits: ElasticBlockLimits,
    angle_contract: AngleContractId,
) -> ElasticBlockOutcome {
    solve_elastic_patch_impl(
        source,
        patch,
        limits,
        GeometryStartId::MaterializedSource,
        ElasticSolverMode::FiniteDifferenceElastic,
        1.0,
        angle_contract,
        None,
    )
}

/// The mesh of a built region, open along the region's edge: the vertices
/// there and the region's Euler characteristic, for checking it as the
/// whole sphere is checked (`Certificate::verify_geometry_within`).
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct GeometryScope {
    pub edge_sites: BTreeSet<usize>,
    pub euler: isize,
}

/// A component transaction's solve. With `changed` -- the faces the
/// candidate changed, the mesh beyond them certified already
/// (`CommitCertification::Changed`, guide 11.143) -- a solution is
/// certified on those faces and every face round a movable vertex, and
/// carries no whole-mesh certificate; without, on the whole mesh. Faces
/// that reach a region's open edge are certified whole, as there.
#[allow(clippy::too_many_arguments)]
pub(super) fn solve_elastic_patch_scoped(
    source: &HierarchyLeafMesh,
    patch: ElasticPatch,
    limits: ElasticBlockLimits,
    angle_contract: AngleContractId,
    scope: Option<&GeometryScope>,
    changed: Option<&BTreeSet<usize>>,
    per_component_dual_repair: bool,
    thresholds: &QualityThresholds,
) -> ElasticBlockOutcome<Option<GeometryCertificateReport>> {
    let faces = changed
        .map(|changed| {
            let mut faces = changed.clone();
            faces.extend(patch.guard_faces.iter().copied());
            faces
        })
        .filter(|faces| {
            scope.is_none_or(|scope| {
                !source
                    .mesh
                    .sites_touching(faces)
                    .keys()
                    .any(|site| scope.edge_sites.contains(site))
            })
        });
    solve_elastic_patch_certifying(
        source,
        patch,
        limits,
        GeometryStartId::MaterializedSource,
        ElasticSolverMode::FiniteDifferenceElastic,
        1.0,
        angle_contract,
        scope,
        per_component_dual_repair,
        thresholds,
        &|certificate, mesh| match &faces {
            None => verify_scoped(certificate, mesh, scope).map(Some),
            Some(faces) => certificate
                .verify_geometry_region(mesh, faces)
                .map(|_| None),
        },
    )
}

/// `verify_geometry`, or its region form when the mesh is a built region's.
fn verify_scoped(
    certificate: &Certificate,
    mesh: &MeshState,
    scope: Option<&GeometryScope>,
) -> Result<crate::certificate::GeometryCertificateReport, CertificateError> {
    match scope {
        None => certificate.verify_geometry(mesh),
        Some(scope) => certificate.verify_geometry_within(mesh, &scope.edge_sites, scope.euler),
    }
}

pub fn solve_elastic_patch_with_start(
    source: &HierarchyLeafMesh,
    patch: ElasticPatch,
    limits: ElasticBlockLimits,
    start_id: GeometryStartId,
) -> ElasticBlockOutcome {
    solve_elastic_patch_impl(
        source,
        patch,
        limits,
        start_id,
        ElasticSolverMode::FiniteDifferenceElastic,
        1.0,
        AngleContractId::default(),
        None,
    )
}

pub fn solve_elastic_patch_with_margin_start(
    source: &HierarchyLeafMesh,
    patch: ElasticPatch,
    limits: ElasticBlockLimits,
    start_id: GeometryStartId,
) -> ElasticBlockOutcome {
    solve_elastic_patch_impl(
        source,
        patch,
        limits,
        start_id,
        ElasticSolverMode::MarginFiniteDifferenceLexicographic,
        1.0,
        AngleContractId::default(),
        None,
    )
}

pub fn solve_elastic_patch_with_active_trust_start(
    source: &HierarchyLeafMesh,
    patch: ElasticPatch,
    limits: ElasticBlockLimits,
    start_id: GeometryStartId,
) -> ElasticBlockOutcome {
    solve_elastic_patch_impl(
        source,
        patch,
        limits,
        start_id,
        ElasticSolverMode::ActiveTangentTrust,
        1.0,
        AngleContractId::default(),
        None,
    )
}

pub fn solve_elastic_patch_with_active_trust_start_and_scale(
    source: &HierarchyLeafMesh,
    patch: ElasticPatch,
    limits: ElasticBlockLimits,
    start_id: GeometryStartId,
    trust_fraction: f64,
) -> ElasticBlockOutcome {
    solve_elastic_patch_impl(
        source,
        patch,
        limits,
        start_id,
        ElasticSolverMode::ActiveTangentTrust,
        trust_fraction,
        AngleContractId::default(),
        None,
    )
}

pub fn solve_elastic_patch_with_max_min_trust_start(
    source: &HierarchyLeafMesh,
    patch: ElasticPatch,
    limits: ElasticBlockLimits,
    start_id: GeometryStartId,
) -> ElasticBlockOutcome {
    solve_elastic_patch_impl(
        source,
        patch,
        limits,
        start_id,
        ElasticSolverMode::MaxMinTangentTrust,
        1.0,
        AngleContractId::default(),
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn solve_elastic_patch_impl(
    source: &HierarchyLeafMesh,
    patch: ElasticPatch,
    limits: ElasticBlockLimits,
    start_id: GeometryStartId,
    solver_mode: ElasticSolverMode,
    trust_fraction: f64,
    angle_contract: AngleContractId,
    scope: Option<&GeometryScope>,
) -> ElasticBlockOutcome {
    let per_component_dual_repair =
        DualRepairOptions::off().resolve_with_env().mode == DualRepairMode::PerComponentRatioOnly;
    let thresholds = QualityThresholds::default();
    solve_elastic_patch_certifying(
        source,
        patch,
        limits,
        start_id,
        solver_mode,
        trust_fraction,
        angle_contract,
        scope,
        per_component_dual_repair,
        &thresholds,
        &|certificate, mesh| verify_scoped(certificate, mesh, scope),
    )
}

/// The solve, a solution certified by `certify`: the whole mesh's
/// certificate (`solve_elastic_patch_impl`), or its changed faces'
/// (`solve_elastic_patch_scoped`). Failures are explained against the whole
/// mesh either way.
#[allow(clippy::too_many_arguments)]
fn solve_elastic_patch_certifying<G>(
    source: &HierarchyLeafMesh,
    patch: ElasticPatch,
    limits: ElasticBlockLimits,
    start_id: GeometryStartId,
    solver_mode: ElasticSolverMode,
    trust_fraction: f64,
    angle_contract: AngleContractId,
    scope: Option<&GeometryScope>,
    per_component_dual_repair: bool,
    thresholds: &QualityThresholds,
    certify: &dyn Fn(&Certificate, &MeshState) -> Result<G, CertificateError>,
) -> ElasticBlockOutcome<G> {
    let profile = elastic_profile_enabled();
    if profile {
        reset_elastic_profile();
    }
    if !trust_fraction.is_finite()
        || !(0.0..=1.0).contains(&trust_fraction)
        || trust_fraction == 0.0
    {
        return ElasticBlockOutcome::InvalidPatch {
            reason: "elastic trust fraction must be finite and in (0, 1]".into(),
        };
    }
    if let Err(reason) = validate_patch(source, &patch) {
        return ElasticBlockOutcome::InvalidPatch { reason };
    }
    let certificate = Certificate::internal_for(angle_contract);
    let mut current = source.clone();
    if let Err(reason) = apply_geometry_start(&mut current.mesh, &patch, start_id) {
        return ElasticBlockOutcome::InvalidPatch { reason };
    }
    let input_positions = source.mesh.vertices().to_vec();
    if let Ok(mut geometry) = certify(&certificate, &current.mesh) {
        if per_component_dual_repair {
            geometry = repair_dual_edges(
                &mut current.mesh,
                &patch,
                angle_contract,
                scope,
                thresholds,
                geometry,
                &|mesh| certify(&certificate, mesh),
            );
        }
        return certified(current, patch, geometry, 0, 0.0, 0.0, &input_positions);
    }

    let guard_faces = patch.guard_faces.iter().copied().collect::<BTreeSet<_>>();
    let Some((initial_step, minimum_step)) = relocation_step_window(&current.mesh, &guard_faces)
    else {
        return ElasticBlockOutcome::InvalidPatch {
            reason: "transition guard has no positive finite edge length".into(),
        };
    };
    let initial_step = initial_step * trust_fraction;
    let minimum_step = minimum_step * trust_fraction;
    let context = match EnergyContext::new_scoped(&current.mesh, &patch, angle_contract, scope) {
        Ok(context) => context,
        Err(reason) => return ElasticBlockOutcome::InvalidPatch { reason },
    };
    let phase = energy_phase(&certificate, &current.mesh, &guard_faces, &context);
    let Some(initial_energy) = elastic_energy(&current.mesh, &patch, phase, &context) else {
        return ElasticBlockOutcome::InvalidPatch {
            reason: "initial transition geometry has undefined elastic energy".into(),
        };
    };
    if limits.elastic_iterations == 0 {
        return failure_plan(
            &certificate,
            &current.mesh,
            &patch,
            &guard_faces,
            &context,
            scope,
            FailureKind::BudgetExhausted,
            0,
            initial_energy,
            initial_energy,
        )
        .into_outcome(current, patch, &context);
    }

    let mut energy = initial_energy;
    let mut energy_state: Option<(ElasticBlockPhase, f64)> = Some((phase, initial_energy));
    let mut trust_radius = initial_step;
    let mut curvature = CurvatureMemory::default();
    for iteration in 1..=limits.elastic_iterations {
        let phase = if profile {
            let started = Instant::now();
            let phase = energy_phase(&certificate, &current.mesh, &guard_faces, &context);
            profile_add(&ELASTIC_PROFILE_PHASE_NS, started);
            ELASTIC_PROFILE_PHASE_ITERATIONS[phase as usize].fetch_add(1, Ordering::Relaxed);
            phase
        } else {
            energy_phase(&certificate, &current.mesh, &guard_faces, &context)
        };
        // The last accepted step left the energy of this mesh known for its
        // phase: recompute it only when the phase changed (audit 2026-10-27).
        // Equal phase means the same pure sum on the same mesh, so the value
        // is reused bit for bit.
        let phase_energy = match energy_state {
            Some((cached_phase, cached_energy)) if cached_phase == phase => {
                if profile {
                    ELASTIC_PROFILE_CACHE_HITS.fetch_add(1, Ordering::Relaxed);
                }
                cached_energy
            }
            _ => {
                let Some(computed) = (if profile {
                    let started = Instant::now();
                    let energy = elastic_energy(&current.mesh, &patch, phase, &context);
                    profile_add(&ELASTIC_PROFILE_ENERGY_NS, started);
                    ELASTIC_PROFILE_ENERGY_EVALS.fetch_add(1, Ordering::Relaxed);
                    energy
                } else {
                    elastic_energy(&current.mesh, &patch, phase, &context)
                }) else {
                    return failure_plan(
                        &certificate,
                        &current.mesh,
                        &patch,
                        &guard_faces,
                        &context,
                        scope,
                        FailureKind::NoStep,
                        iteration,
                        initial_energy,
                        energy,
                    )
                    .into_outcome(current, patch, &context);
                };
                energy_state = Some((phase, computed));
                computed
            }
        };
        energy = phase_energy;

        if matches!(
            solver_mode,
            ElasticSolverMode::ActiveTangentTrust | ElasticSolverMode::MaxMinTangentTrust
        ) && matches!(phase, ElasticBlockPhase::AngleFeasibility)
        {
            let before = current.mesh.clone();
            let Some(step_plan) = active_trust_angle_step(
                &before,
                &patch,
                &context,
                &guard_faces,
                trust_radius,
                solver_mode,
            ) else {
                return failure_plan(
                    &certificate,
                    &current.mesh,
                    &patch,
                    &guard_faces,
                    &context,
                    scope,
                    FailureKind::NoStep,
                    iteration,
                    initial_energy,
                    energy,
                )
                .into_outcome(current, patch, &context);
            };
            let trust_update = apply_active_trust_step(
                &mut current.mesh,
                ActiveTrustStepContext {
                    before: &before,
                    step_plan: &step_plan,
                    patch: &patch,
                    energy_context: &context,
                    guard_faces: &guard_faces,
                    trust_radius,
                    maximum_radius: initial_step,
                },
            );
            trust_radius = trust_update.next_radius;
            if !trust_update.accepted {
                if trust_radius <= minimum_step {
                    return failure_plan(
                        &certificate,
                        &current.mesh,
                        &patch,
                        &guard_faces,
                        &context,
                        scope,
                        FailureKind::NoStep,
                        iteration,
                        initial_energy,
                        energy,
                    )
                    .into_outcome(current, patch, &context);
                }
                continue;
            }
            energy = match if profile {
                let started = Instant::now();
                let energy = elastic_energy(&current.mesh, &patch, phase, &context);
                profile_add(&ELASTIC_PROFILE_ENERGY_NS, started);
                ELASTIC_PROFILE_ENERGY_EVALS.fetch_add(1, Ordering::Relaxed);
                energy
            } else {
                elastic_energy(&current.mesh, &patch, phase, &context)
            } {
                Some(value) => {
                    energy_state = Some((phase, value));
                    value
                }
                None => {
                    // The old path kept the pre-step reference here; do not
                    // cache it as this moved state's energy.
                    energy_state = None;
                    phase_energy
                }
            };
        } else {
            let gradient = if profile {
                let started = Instant::now();
                let gradient = if solver_mode
                    == ElasticSolverMode::MarginFiniteDifferenceLexicographic
                    && matches!(phase, ElasticBlockPhase::AngleFeasibility)
                {
                    finite_difference_angle_margin_gradient(&mut current.mesh, &patch, initial_step)
                } else {
                    finite_difference_gradient(
                        &mut current.mesh,
                        &patch,
                        phase,
                        initial_step,
                        &context,
                    )
                };
                profile_add(&ELASTIC_PROFILE_GRADIENT_NS, started);
                ELASTIC_PROFILE_GRADIENT_CALLS.fetch_add(1, Ordering::Relaxed);
                gradient
            } else if solver_mode == ElasticSolverMode::MarginFiniteDifferenceLexicographic
                && matches!(phase, ElasticBlockPhase::AngleFeasibility)
            {
                finite_difference_angle_margin_gradient(&mut current.mesh, &patch, initial_step)
            } else {
                finite_difference_gradient(&mut current.mesh, &patch, phase, initial_step, &context)
            };
            let Some(gradient) = gradient else {
                return failure_plan(
                    &certificate,
                    &current.mesh,
                    &patch,
                    &guard_faces,
                    &context,
                    scope,
                    FailureKind::NoStep,
                    iteration,
                    initial_energy,
                    energy,
                )
                .into_outcome(current, patch, &context);
            };
            let maximum_norm = gradient
                .iter()
                .map(|(_, vector)| magnitude(*vector))
                .max_by(f64::total_cmp)
                .unwrap_or(0.0);
            if !maximum_norm.is_finite() || maximum_norm <= 1.0e-14 {
                return failure_plan(
                    &certificate,
                    &current.mesh,
                    &patch,
                    &guard_faces,
                    &context,
                    scope,
                    FailureKind::NoStep,
                    iteration,
                    initial_energy,
                    energy,
                )
                .into_outcome(current, patch, &context);
            }

            let phase_minimum_step = if matches!(phase, ElasticBlockPhase::Untangle) {
                minimum_step * 1.0e-3
            } else {
                minimum_step
            };
            // The elastic solver steps along quasi-Newton directions (guide
            // 11.127); the gradient's own when it has no curvature to go on.
            let gradient_vectors = gradient
                .iter()
                .map(|&(_, vector)| vector)
                .collect::<Vec<_>>();
            let quasi_newton = if solver_mode == ElasticSolverMode::FiniteDifferenceElastic {
                curvature.observe(phase, &gradient_vectors);
                curvature.direction(&gradient_vectors)
            } else {
                None
            };
            let (search, search_norm, sign, mut step) = match quasi_newton {
                Some((direction, norm)) => {
                    let search = gradient
                        .iter()
                        .zip(direction)
                        .map(|(&(site, _), vector)| (site, vector))
                        .collect::<Vec<_>>();
                    (search, norm, 1.0, norm.min(initial_step))
                }
                None => (gradient.clone(), maximum_norm, -1.0, initial_step),
            };
            let accepted = loop {
                let scale = sign * step / search_norm;
                let Some(updates) = synchronous_updates(&current.mesh, &search, scale) else {
                    if step <= phase_minimum_step {
                        break None;
                    }
                    step = (step * 0.5).max(phase_minimum_step);
                    continue;
                };
                for &(site, _, point) in &updates {
                    current.mesh.move_vertex(site, point);
                }
                let candidate_energy = if profile {
                    let started = Instant::now();
                    let energy = elastic_energy(&current.mesh, &patch, phase, &context);
                    profile_add(&ELASTIC_PROFILE_ENERGY_NS, started);
                    ELASTIC_PROFILE_ENERGY_EVALS.fetch_add(1, Ordering::Relaxed);
                    energy
                } else {
                    elastic_energy(&current.mesh, &patch, phase, &context)
                };
                if let Some(candidate_energy) = candidate_energy {
                    let movement_norm = updates
                        .iter()
                        .map(|&(_, before, after)| arc_length_unit_sphere(before, after).abs())
                        .sum::<f64>();
                    let accepted = if matches!(phase, ElasticBlockPhase::Untangle) {
                        candidate_energy.is_finite() && candidate_energy < phase_energy
                    } else if solver_mode == ElasticSolverMode::MarginFiniteDifferenceLexicographic
                        && matches!(phase, ElasticBlockPhase::AngleFeasibility)
                    {
                        angle_phase_step_is_better(
                            mesh_before_updates(&current.mesh, &updates),
                            &current.mesh,
                            &patch,
                            &context,
                            &guard_faces,
                            movement_norm,
                        )
                    } else {
                        candidate_energy < phase_energy - 1.0e-12 * phase_energy.abs().max(1.0)
                    };
                    if accepted {
                        break Some((candidate_energy, scale));
                    }
                }
                for &(site, point, _) in &updates {
                    current.mesh.move_vertex(site, point);
                }
                if step <= phase_minimum_step {
                    break None;
                }
                step = (step * 0.5).max(phase_minimum_step);
            };

            let Some((candidate_energy, accepted_scale)) = accepted else {
                return failure_plan(
                    &certificate,
                    &current.mesh,
                    &patch,
                    &guard_faces,
                    &context,
                    scope,
                    FailureKind::NoStep,
                    iteration,
                    initial_energy,
                    energy,
                )
                .into_outcome(current, patch, &context);
            };
            energy = candidate_energy;
            energy_state = Some((phase, candidate_energy));
            if solver_mode == ElasticSolverMode::FiniteDifferenceElastic {
                curvature.accepted(
                    phase,
                    gradient_vectors,
                    search
                        .iter()
                        .map(|&(_, vector)| scale_point(vector, accepted_scale))
                        .collect(),
                );
            }
        }

        let certified_geometry = if profile {
            let started = Instant::now();
            let geometry = if certificate.geometry_region_passes_with(
                &current.mesh,
                &context.guard_faces,
                context.degrees_pass,
            ) {
                certify(&certificate, &current.mesh).ok()
            } else {
                None
            };
            profile_add(&ELASTIC_PROFILE_CERTIFY_NS, started);
            geometry
        } else if certificate.geometry_region_passes_with(
            &current.mesh,
            &context.guard_faces,
            context.degrees_pass,
        ) {
            certify(&certificate, &current.mesh).ok()
        } else {
            None
        };
        if let Some(mut geometry) = certified_geometry {
            if per_component_dual_repair {
                geometry = repair_dual_edges(
                    &mut current.mesh,
                    &patch,
                    angle_contract,
                    scope,
                    thresholds,
                    geometry,
                    &|mesh| certify(&certificate, mesh),
                );
            }
            return certified(
                current,
                patch,
                geometry,
                iteration,
                initial_energy,
                energy,
                &input_positions,
            );
        }
    }

    failure_plan(
        &certificate,
        &current.mesh,
        &patch,
        &guard_faces,
        &context,
        scope,
        FailureKind::BudgetExhausted,
        limits.elastic_iterations,
        initial_energy,
        energy,
    )
    .into_outcome(current, patch, &context)
}

fn repair_dual_edges<G>(
    mesh: &mut MeshState,
    patch: &ElasticPatch,
    contract: AngleContractId,
    scope: Option<&GeometryScope>,
    thresholds: &QualityThresholds,
    mut geometry: G,
    certify: &dyn Fn(&MeshState) -> Result<G, CertificateError>,
) -> G {
    let Ok(context) = EnergyContext::new_scoped(mesh, patch, contract, scope) else {
        return geometry;
    };
    let joint = false;
    let ratio_limit = thresholds.aspect_ratio_warn;
    let cv_limit = thresholds.cell_edge_cv_warn;
    let score = |mesh: &MeshState, seeds: &[(usize, usize)]| -> Option<DualRepairScore> {
        let mut score = DualRepairScore::default();
        for &(site, seed) in seeds {
            let (ratio, cv) = dual_edge_metrics(&mesh.voronoi_cell_from(site, seed).ok()?)?;
            score.peak = score.peak.max(ratio);
            score.max_cv = score.max_cv.max(cv);
            if joint {
                score.shape_loss += (ratio / ratio_limit - 1.0).max(0.0).powi(2)
                    + (cv / cv_limit - 1.0).max(0.0).powi(2);
                score.ratio_warnings += usize::from(ratio > ratio_limit);
                score.cv_warnings += usize::from(cv > cv_limit);
            } else {
                score.shape_loss += (ratio - ratio_limit).max(0.0).powi(2);
            }
        }
        Some(score)
    };
    let Some((step, _)) =
        relocation_step_window(mesh, &patch.guard_faces.iter().copied().collect())
    else {
        return geometry;
    };
    // Keep per-component dual repair lightweight so intermediate levels (e.g. 3->2)
    // preserve angle headroom for coarser transition levels; whole-region coupled
    // repair runs after all coarsening levels finish.
    let fractions = [0.125, 0.0625, 0.03125, 0.015625];
    for &fraction in &fractions[..if joint { 4 } else { 3 }] {
        for &site in &patch.movable_compact_vertices {
            let seeds = &context.derivatives[&site].guard_seeds;
            let Some(before) = score(mesh, seeds) else {
                continue;
            };
            if before.shape_loss <= 0.0 || !before.shape_loss.is_finite() {
                continue;
            }
            let original = mesh.vertices()[site];
            let Some(basis) = tangent_basis(original) else {
                continue;
            };
            for direction in basis
                .into_iter()
                .flat_map(|dir| [dir, scale_point(dir, -1.0)])
            {
                let Some(candidate) =
                    exponential_map(original, scale_point(direction, step * fraction))
                else {
                    continue;
                };
                mesh.move_vertex(site, candidate);
                if let Some(verified) = score(mesh, seeds)
                    .filter(|after| after.improves(&before, joint, ratio_limit, cv_limit))
                    .and_then(|_| certify(mesh).ok())
                {
                    geometry = verified;
                    break;
                }
                mesh.move_vertex(site, original);
            }
        }
    }
    geometry
}

/// Whether a failed solve's diagnostics are computed. No production caller
/// reads them -- `component_transaction` takes only the failed face, the
/// angle range and the witness -- and they cost two whole-mesh objective
/// scans plus a whole-edge graph search each. Research runs ask for them with
/// `EARTHMESH_CMRC_FAILURE_DIAGNOSTICS=1`.
fn cmrc_failure_diagnostics_enabled() -> bool {
    std::env::var("EARTHMESH_CMRC_FAILURE_DIAGNOSTICS").is_ok_and(|value| value == "1")
}

/// How a failed solve is retried: at the same topology, at a wider
/// transition, or not at all (the budget ran out).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum FailureKind {
    NoStep,
    BudgetExhausted,
}

/// A failed solve's report before the state it stopped on is moved into the
/// witness. Built once per failure: one verification of the level mesh gives
/// both the reason string and the retry classification, where the old path
/// verified it twice.
struct FailurePlan {
    kind: FailureKind,
    needs_different_topology: bool,
    elastic_iterations: usize,
    initial_energy: f64,
    final_energy: f64,
    final_phase: ElasticBlockPhase,
    reason: String,
    failed_guard_face: Option<usize>,
    global_angle_degrees: Option<(f64, f64)>,
    guard_angle_degrees: Option<(f64, f64)>,
}

impl FailurePlan {
    /// The outcome, with the whole level mesh moved -- not cloned -- into the
    /// witness (audit 2026-10-27: a clone per failed attempt was pure copy on
    /// a value the caller consumes immediately anyway).
    fn into_outcome<G>(
        self,
        mesh: HierarchyLeafMesh,
        patch: ElasticPatch,
        context: &EnergyContext,
    ) -> ElasticBlockOutcome<G> {
        let diagnostics = if cmrc_failure_diagnostics_enabled() {
            geometry_failure_diagnostics(&mesh.mesh, &patch, context)
        } else {
            None
        };
        let witness = Box::new(GeometryFailureWitness { mesh, patch });
        let FailurePlan {
            kind,
            needs_different_topology,
            elastic_iterations,
            initial_energy,
            final_energy,
            final_phase,
            reason,
            failed_guard_face,
            global_angle_degrees,
            guard_angle_degrees,
        } = self;
        match (kind, needs_different_topology) {
            (FailureKind::BudgetExhausted, _) => ElasticBlockOutcome::SearchBudgetExhausted {
                elastic_iterations,
                initial_energy,
                final_energy,
                final_phase,
                reason,
                failed_guard_face,
                global_angle_degrees,
                guard_angle_degrees,
                diagnostics,
                witness,
            },
            (FailureKind::NoStep, true) => ElasticBlockOutcome::RequiresDifferentTopology {
                elastic_iterations,
                initial_energy,
                final_energy,
                final_phase,
                reason,
                failed_guard_face,
                global_angle_degrees,
                guard_angle_degrees,
                diagnostics,
                witness,
            },
            (FailureKind::NoStep, false) => ElasticBlockOutcome::ElasticNoImprovement {
                elastic_iterations,
                initial_energy,
                final_energy,
                final_phase,
                reason,
                failed_guard_face,
                global_angle_degrees,
                guard_angle_degrees,
                diagnostics,
                witness,
            },
        }
    }
}

/// One failed solve's report, without the state it stopped on.
#[allow(clippy::too_many_arguments)]
fn failure_plan(
    certificate: &Certificate,
    mesh: &MeshState,
    patch: &ElasticPatch,
    guard_faces: &BTreeSet<usize>,
    context: &EnergyContext,
    scope: Option<&GeometryScope>,
    kind: FailureKind,
    iteration: usize,
    initial_energy: f64,
    final_energy: f64,
) -> FailurePlan {
    let final_phase = energy_phase(certificate, mesh, guard_faces, context);
    // The same verification answers both questions the old path asked twice.
    let verdict = verify_scoped(certificate, mesh, scope);
    let reason = match &verdict {
        Ok(_) => "geometry passed but the elastic objective had no descent step".into(),
        Err(error) => format!("{error:?}"),
    };
    let needs_different_topology =
        matches!(final_phase, ElasticBlockPhase::DelaunayVoronoiFeasibility)
            || matches!(
                verdict,
                Err(CertificateError::Delaunay(_) | CertificateError::Dual(_))
            );
    FailurePlan {
        kind,
        needs_different_topology,
        elastic_iterations: iteration,
        initial_energy,
        final_energy,
        final_phase,
        reason,
        failed_guard_face: failed_guard_face(certificate, mesh, patch),
        global_angle_degrees: angle_range_active(mesh),
        guard_angle_degrees: angle_range(mesh, guard_faces.iter().copied()),
    }
}

fn apply_geometry_start(
    mesh: &mut MeshState,
    patch: &ElasticPatch,
    start_id: GeometryStartId,
) -> Result<(), String> {
    match start_id {
        GeometryStartId::MaterializedSource => Ok(()),
        GeometryStartId::InheritedDomainWitness { .. } => Err(
            "inherited domain witness must be embedded before starting the elastic solver".into(),
        ),
        GeometryStartId::HierarchySpringEquilibrium => hierarchy_spring_start(mesh, patch),
        GeometryStartId::RingScaleInterpolation => ring_scale_start(mesh, patch),
        GeometryStartId::DegreeAngleEquilibrium => degree_angle_start(mesh, patch),
        GeometryStartId::SignedNormalPlus => signed_normal_start(mesh, patch, 1.0),
        GeometryStartId::SignedNormalMinus => signed_normal_start(mesh, patch, -1.0),
    }
}

fn hierarchy_spring_start(mesh: &mut MeshState, patch: &ElasticPatch) -> Result<(), String> {
    for _ in 0..8 {
        let mut updates = Vec::new();
        for &site in &patch.movable_compact_vertices {
            let Some([first, second]) = tangent_basis(mesh.vertices()[site]) else {
                continue;
            };
            let mut force = CartesianPoint::new(0.0, 0.0, 0.0);
            for &(left, right) in patch.target_field.target_edge_lengths.keys() {
                let other = if left == site {
                    right
                } else if right == site {
                    left
                } else {
                    continue;
                };
                let current = arc_length_unit_sphere(mesh.vertices()[site], mesh.vertices()[other]);
                let target = patch.target_field.target_edge_lengths[&(left, right)];
                if current <= 0.0 || target <= 0.0 || !current.is_finite() || !target.is_finite() {
                    continue;
                }
                let direction = tangent_log(mesh.vertices()[site], mesh.vertices()[other])?;
                force = add_points(force, scale_point(direction, 1.0 - target / current));
            }
            let tangent = add_points(
                scale_point(first, dot(force, first)),
                scale_point(second, dot(force, second)),
            );
            updates.push((
                site,
                exponential_map(mesh.vertices()[site], scale_point(tangent, 0.08)),
            ));
        }
        for (site, point) in updates {
            if let Some(point) = point {
                mesh.move_vertex(site, point);
            }
        }
    }
    Ok(())
}

fn ring_scale_start(mesh: &mut MeshState, patch: &ElasticPatch) -> Result<(), String> {
    let fixed = patch
        .fixed_compact_vertices
        .iter()
        .copied()
        .collect::<BTreeSet<_>>();
    let guard_edges = guard_edges_for_faces(mesh, &patch.guard_faces);
    let fixed_scales = fixed
        .iter()
        .filter_map(|site| {
            patch
                .target_field
                .target_vertex_scales
                .get(site)
                .copied()
                .filter(|scale| scale.is_finite() && *scale > 0.0)
                .map(|scale| (*site, scale))
        })
        .collect::<Vec<_>>();
    if fixed_scales.len() < 2 {
        return Ok(());
    }
    let fine_scale = fixed_scales
        .iter()
        .map(|(_, scale)| *scale)
        .min_by(f64::total_cmp)
        .unwrap();
    let coarse_scale = fixed_scales
        .iter()
        .map(|(_, scale)| *scale)
        .max_by(f64::total_cmp)
        .unwrap();
    if fine_scale == coarse_scale {
        return Ok(());
    }
    let fine_fixed = fixed_scales
        .iter()
        .filter_map(|&(site, scale)| (scale == fine_scale).then_some(site))
        .collect::<BTreeSet<_>>();
    let coarse_fixed = fixed_scales
        .iter()
        .filter_map(|&(site, scale)| (scale == coarse_scale).then_some(site))
        .collect::<BTreeSet<_>>();
    let fine_dist = graph_distances(&guard_edges, &fine_fixed);
    let coarse_dist = graph_distances(&guard_edges, &coarse_fixed);
    let mut updates = Vec::new();
    for &site in &patch.movable_compact_vertices {
        let Some(&to_coarse) = coarse_dist.get(&site) else {
            continue;
        };
        let Some(&to_fine) = fine_dist.get(&site) else {
            continue;
        };
        let denominator = to_coarse + to_fine;
        if denominator == 0 {
            continue;
        }
        let s = to_coarse as f64 / denominator as f64;
        let target_scale = ((1.0 - s) * coarse_scale.ln() + s * fine_scale.ln()).exp();
        let coarse_endpoint = nearest_fixed_endpoint(site, &coarse_fixed, mesh)
            .ok_or("missing coarse ring endpoint")?;
        let fine_endpoint =
            nearest_fixed_endpoint(site, &fine_fixed, mesh).ok_or("missing fine ring endpoint")?;
        let interpolated = spherical_lerp(
            mesh.vertices()[coarse_endpoint],
            mesh.vertices()[fine_endpoint],
            s,
        )
        .ok_or("invalid ring interpolation endpoint")?;
        let current_scale = patch
            .target_field
            .target_vertex_scales
            .get(&site)
            .copied()
            .filter(|scale| scale.is_finite() && *scale > 0.0)
            .unwrap_or(target_scale);
        let blend = (target_scale / current_scale).ln().abs().clamp(0.05, 0.35);
        let next = spherical_lerp(mesh.vertices()[site], interpolated, blend)
            .ok_or("invalid ring interpolation update")?;
        updates.push((site, next));
    }
    for (site, point) in updates {
        mesh.move_vertex(site, point);
    }
    Ok(())
}

pub(super) fn graph_distances(
    edges: &[(usize, usize)],
    seeds: &BTreeSet<usize>,
) -> BTreeMap<usize, usize> {
    let mut adjacency = BTreeMap::<usize, Vec<usize>>::new();
    for &(left, right) in edges {
        adjacency.entry(left).or_default().push(right);
        adjacency.entry(right).or_default().push(left);
    }
    let mut distances = BTreeMap::new();
    let mut frontier = seeds.iter().copied().collect::<Vec<_>>();
    for seed in &frontier {
        distances.insert(*seed, 0usize);
    }
    let mut index = 0;
    while index < frontier.len() {
        let site = frontier[index];
        index += 1;
        let distance = distances[&site];
        if let Some(neighbours) = adjacency.get(&site) {
            for &next in neighbours {
                if let std::collections::btree_map::Entry::Vacant(entry) = distances.entry(next) {
                    entry.insert(distance + 1);
                    frontier.push(next);
                }
            }
        }
    }
    distances
}

fn nearest_fixed_endpoint(
    site: usize,
    candidates: &BTreeSet<usize>,
    mesh: &MeshState,
) -> Option<usize> {
    candidates.iter().copied().min_by(|&left, &right| {
        arc_length_unit_sphere(mesh.vertices()[site], mesh.vertices()[left])
            .total_cmp(&arc_length_unit_sphere(
                mesh.vertices()[site],
                mesh.vertices()[right],
            ))
            .then_with(|| left.cmp(&right))
    })
}

fn spherical_lerp(left: CartesianPoint, right: CartesianPoint, t: f64) -> Option<CartesianPoint> {
    let left = normalized_point(left)?;
    let right = normalized_point(right)?;
    let omega = dot(left, right).clamp(-1.0, 1.0).acos();
    if omega.abs() < 1.0e-14 {
        return Some(left);
    }
    let sin_omega = omega.sin();
    if sin_omega.abs() < 1.0e-14 {
        return normalized_point(add_points(
            scale_point(left, 1.0 - t),
            scale_point(right, t),
        ));
    }
    normalized_point(add_points(
        scale_point(left, ((1.0 - t) * omega).sin() / sin_omega),
        scale_point(right, (t * omega).sin() / sin_omega),
    ))
}

fn degree_angle_start(mesh: &mut MeshState, patch: &ElasticPatch) -> Result<(), String> {
    for _ in 0..4 {
        let Some(gradient) = finite_difference_degree_angle_gradient(mesh, patch, 0.02) else {
            break;
        };
        let maximum_norm = gradient
            .iter()
            .map(|(_, vector)| magnitude(*vector))
            .max_by(f64::total_cmp)
            .unwrap_or(0.0);
        if maximum_norm <= 1.0e-14 || !maximum_norm.is_finite() {
            break;
        }
        let Some(updates) = synchronous_updates(mesh, &gradient, -0.02 / maximum_norm) else {
            break;
        };
        for (site, _, point) in updates {
            mesh.move_vertex(site, point);
        }
    }
    Ok(())
}

fn finite_difference_degree_angle_gradient(
    mesh: &mut MeshState,
    patch: &ElasticPatch,
    initial_step: f64,
) -> Option<Vec<(usize, CartesianPoint)>> {
    let epsilon = finite_difference_step(initial_step);
    let mut gradient = Vec::with_capacity(patch.movable_compact_vertices.len());
    for &site in &patch.movable_compact_vertices {
        let point = mesh.vertices()[site];
        let [first, second] = tangent_basis(point)?;
        let base_loss = degree_angle_loss(mesh, patch)?;
        let mut derivative = |direction: CartesianPoint| {
            let plus = exponential_map(point, scale_point(direction, epsilon))?;
            let minus = exponential_map(point, scale_point(direction, -epsilon))?;
            mesh.move_vertex(site, plus);
            let plus_loss = degree_angle_loss(mesh, patch);
            mesh.move_vertex(site, minus);
            let minus_loss = degree_angle_loss(mesh, patch);
            mesh.move_vertex(site, point);
            match (plus_loss, minus_loss) {
                (Some(plus), Some(minus)) => Some((plus - minus) / (2.0 * epsilon)),
                (Some(plus), None) => Some((plus - base_loss) / epsilon),
                (None, Some(minus)) => Some((base_loss - minus) / epsilon),
                (None, None) => None,
            }
        };
        let d_first = derivative(first)?;
        let d_second = derivative(second)?;
        gradient.push((
            site,
            add_points(scale_point(first, d_first), scale_point(second, d_second)),
        ));
    }
    Some(gradient)
}

fn degree_angle_loss(mesh: &MeshState, patch: &ElasticPatch) -> Option<f64> {
    let degrees = vertex_degrees(mesh);
    let mut loss = 0.0;
    let mut count = 0usize;
    for &face in &patch.guard_faces {
        let triangle = mesh.triangles()[face];
        let determinant = dot(
            mesh.vertices()[triangle[0]],
            cross(mesh.vertices()[triangle[1]], mesh.vertices()[triangle[2]]),
        );
        if determinant.is_finite() {
            loss += 1000.0 * (-determinant).max(0.0).powi(2);
        }
        for corner in 0..3 {
            let site = triangle[corner];
            let angle = corner_angle_degrees(mesh, triangle, corner)?;
            let target = patch
                .target_field
                .target_angles
                .get(&site)
                .copied()
                .unwrap_or_else(|| std::f64::consts::TAU / degrees[site] as f64)
                .to_degrees();
            loss += (angle - target).powi(2);
            count += 1;
        }
    }
    (count > 0 && loss.is_finite()).then_some(loss)
}

fn corner_angle_degrees(mesh: &MeshState, triangle: [usize; 3], corner: usize) -> Option<f64> {
    let center = normalized_point(mesh.vertices()[triangle[corner]])?;
    let left = normalized_point(mesh.vertices()[triangle[(corner + 1) % 3]])?;
    let right = normalized_point(mesh.vertices()[triangle[(corner + 2) % 3]])?;
    let left_tangent = normalized_point(subtract_points(
        left,
        scale_point(center, dot(center, left)),
    ))?;
    let right_tangent = normalized_point(subtract_points(
        right,
        scale_point(center, dot(center, right)),
    ))?;
    Some(
        dot(left_tangent, right_tangent)
            .clamp(-1.0, 1.0)
            .acos()
            .to_degrees(),
    )
}

fn signed_normal_start(
    mesh: &mut MeshState,
    patch: &ElasticPatch,
    sign: f64,
) -> Result<(), String> {
    let mut updates = Vec::new();
    for &site in &patch.movable_compact_vertices {
        let mut normal = CartesianPoint::new(0.0, 0.0, 0.0);
        for &face in &patch.guard_faces {
            let triangle = mesh.triangles()[face];
            if !triangle.contains(&site) {
                continue;
            }
            let [a, b, c] = triangle.map(|v| mesh.vertices()[v]);
            normal = add_points(normal, cross(subtract_points(b, a), subtract_points(c, a)));
        }
        let radial = normalized_point(mesh.vertices()[site]).ok_or("invalid start vertex")?;
        let tangent = subtract_points(normal, scale_point(radial, dot(radial, normal)));
        updates.push((
            site,
            exponential_map(mesh.vertices()[site], scale_point(tangent, 0.02 * sign)),
        ));
    }
    for (site, point) in updates {
        if let Some(point) = point {
            mesh.move_vertex(site, point);
        }
    }
    Ok(())
}

fn tangent_log(from: CartesianPoint, to: CartesianPoint) -> Result<CartesianPoint, String> {
    let from = normalized_point(from).ok_or("invalid tangent-log source")?;
    let to = normalized_point(to).ok_or("invalid tangent-log target")?;
    let cosine = dot(from, to).clamp(-1.0, 1.0);
    let angle = cosine.acos();
    if angle == 0.0 {
        return Ok(CartesianPoint::new(0.0, 0.0, 0.0));
    }
    let tangent = subtract_points(to, scale_point(from, cosine));
    let unit = normalized_point(tangent).ok_or("invalid tangent-log direction")?;
    Ok(scale_point(unit, angle))
}

fn guard_edges_for_faces(mesh: &MeshState, guard_faces: &[usize]) -> Vec<(usize, usize)> {
    let mut edges = BTreeSet::new();
    for &face in guard_faces {
        for edge in local_triangle_edges(mesh.triangles()[face]) {
            edges.insert(edge);
        }
    }
    edges.into_iter().collect()
}

fn mesh_before_updates(
    mesh: &MeshState,
    updates: &[(usize, CartesianPoint, CartesianPoint)],
) -> MeshState {
    let mut before = mesh.clone();
    for &(site, point, _) in updates {
        before.move_vertex(site, point);
    }
    before
}

fn angle_phase_step_is_better(
    before: MeshState,
    after: &MeshState,
    patch: &ElasticPatch,
    context: &EnergyContext,
    guard_faces: &BTreeSet<usize>,
    movement_norm: f64,
) -> bool {
    let guard_edges = &context.guard_edges;
    let before_key = angle_acceptance_key(&before, patch, context, guard_faces, guard_edges, 0.0);
    let after_key = angle_acceptance_key(
        after,
        patch,
        context,
        guard_faces,
        guard_edges,
        movement_norm,
    );
    match (before_key, after_key) {
        (Some(before), Some(after)) => after.is_better_than(&before),
        _ => false,
    }
}

#[derive(Clone, Debug)]
struct AngleAcceptanceKey {
    negative_orientation_count: usize,
    crossing_count: usize,
    signed_margin_deg: f64,
    sum_worst_k_violation: f64,
    delaunay_violations: usize,
    invalid_voronoi_cells: usize,
    movement_norm: f64,
}

impl AngleAcceptanceKey {
    fn is_better_than(&self, other: &Self) -> bool {
        if self.negative_orientation_count != other.negative_orientation_count {
            return self.negative_orientation_count < other.negative_orientation_count;
        }
        if self.crossing_count != other.crossing_count {
            return self.crossing_count < other.crossing_count;
        }
        if self.signed_margin_deg + 1.0e-12 < other.signed_margin_deg {
            return false;
        }
        if self.signed_margin_deg > other.signed_margin_deg + 1.0e-12 {
            return true;
        }
        if self
            .sum_worst_k_violation
            .total_cmp(&other.sum_worst_k_violation)
            != std::cmp::Ordering::Equal
        {
            return self.sum_worst_k_violation < other.sum_worst_k_violation;
        }
        if self.delaunay_violations != other.delaunay_violations {
            return self.delaunay_violations < other.delaunay_violations;
        }
        if self.invalid_voronoi_cells != other.invalid_voronoi_cells {
            return self.invalid_voronoi_cells < other.invalid_voronoi_cells;
        }
        self.movement_norm < other.movement_norm
    }
}

fn angle_acceptance_key(
    mesh: &MeshState,
    _patch: &ElasticPatch,
    context: &EnergyContext,
    _guard_faces: &BTreeSet<usize>,
    guard_edges: &[(usize, usize)],
    movement_norm: f64,
) -> Option<AngleAcceptanceKey> {
    let objective = angle_margin_objective(mesh, mesh.active_triangle_slots())?;
    let negative_orientation_count = mesh
        .active_triangle_slots()
        .filter(|&face| {
            let [a, b, c] = mesh.triangles()[face].map(|site| mesh.vertices()[site]);
            dot(a, cross(b, c)) <= 0.0
        })
        .count();
    let mut crossing_count = 0;
    for (i, &(a, b)) in guard_edges.iter().enumerate() {
        for &(c, d) in &guard_edges[i + 1..] {
            if a == c || a == d || b == c || b == d {
                continue;
            }
            if minor_arc_crossing_strength(
                mesh.vertices()[a],
                mesh.vertices()[b],
                mesh.vertices()[c],
                mesh.vertices()[d],
            ) > 1.0e-14
            {
                crossing_count += 1;
            }
        }
    }
    let sum_worst_k_violation = objective
        .worst_constraints
        .iter()
        .map(|constraint| (-constraint.signed_margin_deg).max(0.0))
        .sum();
    Some(AngleAcceptanceKey {
        negative_orientation_count,
        crossing_count,
        signed_margin_deg: objective.signed_margin_deg,
        sum_worst_k_violation,
        delaunay_violations: delaunay_violation_count(mesh, &context.dual_pairs),
        invalid_voronoi_cells: invalid_voronoi_count(mesh, &context.guard_seeds),
        movement_norm,
    })
}

fn delaunay_violation_count(mesh: &MeshState, dual_pairs: &[DualPair]) -> usize {
    dual_pairs
        .iter()
        .filter(|pair| {
            let triangle = mesh.triangles()[pair.face];
            let points = triangle.map(|site| normalized_point(mesh.vertices()[site]));
            let [Some(a), Some(b), Some(c)] = points else {
                return true;
            };
            let Some(d) = normalized_point(mesh.vertices()[pair.opposite]) else {
                return true;
            };
            matches!(in_circle_on_sphere(a, b, c, d), Ok(Sign::Positive) | Err(_))
        })
        .count()
}

fn invalid_voronoi_count(mesh: &MeshState, guard_seeds: &[(usize, usize)]) -> usize {
    guard_seeds
        .iter()
        .filter(|&&(site, seed)| {
            mesh.voronoi_cell_from(site, seed)
                .ok()
                .is_none_or(|cell| !voronoi_cell_is_convex_and_contains_site(mesh, &cell))
        })
        .count()
}

pub fn angle_margin_objective(
    mesh: &MeshState,
    faces: impl IntoIterator<Item = usize>,
) -> Option<AngleMarginObjective> {
    let mut worst_constraints = angle_constraints(mesh, faces)?;
    let signed_margin_deg = worst_constraints[0].signed_margin_deg;
    worst_constraints.truncate(8);
    Some(AngleMarginObjective {
        signed_margin_deg,
        worst_constraints,
    })
}

fn angle_constraints(
    mesh: &MeshState,
    faces: impl IntoIterator<Item = usize>,
) -> Option<Vec<AngleConstraintKey>> {
    let mut constraints = Vec::new();
    for face in faces {
        if !mesh.is_triangle_live(face) {
            continue;
        }
        let angles =
            spherical_triangle_angles(mesh.triangles()[face].map(|site| mesh.vertices()[site]))?;
        for (corner, angle_deg) in angles.into_iter().enumerate() {
            let signed_margin_deg = (angle_deg - 40.2).min(79.8 - angle_deg);
            constraints.push(AngleConstraintKey {
                face,
                corner,
                angle_deg,
                signed_margin_deg,
            });
        }
    }
    if constraints.is_empty() {
        return None;
    }
    constraints.sort_by(|a, b| {
        a.signed_margin_deg
            .total_cmp(&b.signed_margin_deg)
            .then_with(|| a.face.cmp(&b.face))
            .then_with(|| a.corner.cmp(&b.corner))
    });
    Some(constraints)
}

pub(super) fn angle_range(
    mesh: &MeshState,
    faces: impl IntoIterator<Item = usize>,
) -> Option<(f64, f64)> {
    let mut min_angle = f64::INFINITY;
    let mut max_angle = f64::NEG_INFINITY;
    for face in faces {
        if !mesh.is_triangle_live(face) {
            continue;
        }
        let angles =
            spherical_triangle_angles(mesh.triangles()[face].map(|site| mesh.vertices()[site]))?;
        for angle in angles {
            min_angle = min_angle.min(angle);
            max_angle = max_angle.max(angle);
        }
    }
    min_angle.is_finite().then_some((min_angle, max_angle))
}

/// `angle_range` over every active triangle, in parallel chunks. Extrema do
/// not depend on the order they are taken in, so this is bit-identical to the
/// serial scan; only the cost changes. Failure classification reads it for the
/// whole level mesh, which is large on production levels.
fn angle_range_active(mesh: &MeshState) -> Option<(f64, f64)> {
    use rayon::prelude::*;
    const CHUNK: usize = 8192;
    enum Chunk {
        Empty,
        Angles(f64, f64),
        Invalid,
    }
    let chunks = mesh
        .triangles()
        .par_chunks(CHUNK)
        .enumerate()
        .map(|(chunk, triangles)| {
            let start = chunk * CHUNK;
            let mut min_angle = f64::INFINITY;
            let mut max_angle = f64::NEG_INFINITY;
            let mut seen = false;
            for (offset, triangle) in triangles.iter().enumerate() {
                let face = start + offset;
                if !mesh.is_triangle_live(face) {
                    continue;
                }
                let Some(angles) =
                    spherical_triangle_angles(triangle.map(|site| mesh.vertices()[site]))
                else {
                    return Chunk::Invalid;
                };
                seen = true;
                for angle in angles {
                    min_angle = min_angle.min(angle);
                    max_angle = max_angle.max(angle);
                }
            }
            if seen {
                Chunk::Angles(min_angle, max_angle)
            } else {
                Chunk::Empty
            }
        })
        .collect::<Vec<_>>();
    let mut min_angle = f64::INFINITY;
    let mut max_angle = f64::NEG_INFINITY;
    for chunk in chunks {
        match chunk {
            Chunk::Empty => {}
            Chunk::Invalid => return None,
            Chunk::Angles(lo, hi) => {
                min_angle = min_angle.min(lo);
                max_angle = max_angle.max(hi);
            }
        }
    }
    min_angle.is_finite().then_some((min_angle, max_angle))
}

fn geometry_failure_diagnostics(
    mesh: &MeshState,
    patch: &ElasticPatch,
    _context: &EnergyContext,
) -> Option<GeometryFailureDiagnostics> {
    let movement_distribution = movement_distribution(mesh, patch)?;
    let worst_triangle_guard_distance = worst_triangle_guard_distance(mesh, patch);
    let active_boundary_constraint_ratio = active_boundary_constraint_ratio(mesh, patch);
    Some(GeometryFailureDiagnostics {
        movement_distribution,
        worst_triangle_guard_distance,
        active_boundary_constraint_ratio,
    })
}

fn movement_distribution(mesh: &MeshState, patch: &ElasticPatch) -> Option<MovementDistribution> {
    let mut distances = patch
        .movable_compact_vertices
        .iter()
        .copied()
        .filter_map(|site| {
            patch
                .reference_positions
                .get(site)
                .map(|&reference| arc_length_unit_sphere(reference, mesh.vertices()[site]).abs())
        })
        .filter(|value| value.is_finite())
        .collect::<Vec<_>>();
    if distances.is_empty() {
        return None;
    }
    distances.sort_by(f64::total_cmp);
    let sum = distances.iter().sum::<f64>();
    Some(MovementDistribution {
        count: distances.len(),
        min: distances[0],
        p50: percentile_sorted(&distances, 0.5),
        p90: percentile_sorted(&distances, 0.9),
        max: *distances.last()?,
        sum,
    })
}

fn percentile_sorted(values: &[f64], fraction: f64) -> f64 {
    let index = ((values.len() - 1) as f64 * fraction).round() as usize;
    values[index]
}

fn worst_triangle_guard_distance(mesh: &MeshState, patch: &ElasticPatch) -> Option<usize> {
    let objective = angle_margin_objective(mesh, mesh.active_triangle_slots())?;
    let worst_face = objective.worst_constraints.first()?.face;
    let fixed = patch
        .fixed_compact_vertices
        .iter()
        .copied()
        .collect::<BTreeSet<_>>();
    let fixed_guard_faces = patch
        .guard_faces
        .iter()
        .copied()
        .filter(|&face| {
            mesh.triangles()[face]
                .iter()
                .any(|site| fixed.contains(site))
        })
        .collect::<BTreeSet<_>>();
    face_graph_distance_to_any(mesh, worst_face, &fixed_guard_faces)
}

fn active_boundary_constraint_ratio(
    mesh: &MeshState,
    patch: &ElasticPatch,
) -> Option<ActiveBoundaryConstraintRatio> {
    let active = active_angle_constraints(mesh, mesh.active_triangle_slots())?;
    let fixed = patch
        .fixed_compact_vertices
        .iter()
        .copied()
        .collect::<BTreeSet<_>>();
    let numerator = active
        .iter()
        .filter(|constraint| {
            mesh.triangles()[constraint.face]
                .iter()
                .any(|site| fixed.contains(site))
        })
        .count();
    let denominator = active.len();
    (denominator > 0).then_some(ActiveBoundaryConstraintRatio {
        numerator,
        denominator,
        ratio: numerator as f64 / denominator as f64,
    })
}

pub(super) fn face_graph_distance_to_any(
    mesh: &MeshState,
    start_face: usize,
    targets: &BTreeSet<usize>,
) -> Option<usize> {
    if targets.contains(&start_face) {
        return Some(0);
    }
    let mut edge_to_faces = BTreeMap::<(usize, usize), Vec<usize>>::new();
    for face in mesh.active_triangle_slots() {
        for edge in local_triangle_edges(mesh.triangles()[face]) {
            edge_to_faces.entry(edge).or_default().push(face);
        }
    }
    let mut visited = BTreeSet::from([start_face]);
    let mut frontier = BTreeSet::from([start_face]);
    for distance in 1..=mesh.triangles().len() {
        let mut next = BTreeSet::new();
        for face in &frontier {
            for edge in local_triangle_edges(mesh.triangles()[*face]) {
                if let Some(neighbours) = edge_to_faces.get(&edge) {
                    for &neighbour in neighbours {
                        if visited.insert(neighbour) {
                            if targets.contains(&neighbour) {
                                return Some(distance);
                            }
                            next.insert(neighbour);
                        }
                    }
                }
            }
        }
        if next.is_empty() {
            return None;
        }
        frontier = next;
    }
    None
}

/// The guard face the next candidate widens the transition at: the one whose
/// angles leave the certificate's window furthest (guide 11.129). The first
/// face that fails the window decided before, and when several failed -- a
/// smallest angle a little short on one side of the patch, a largest angle
/// stuck far over on the other -- the retries kept widening at the first
/// while the worst stayed. When every face's angles are inside the window
/// and only the interval proof fails, the first face that fails.
fn failed_guard_face(
    certificate: &Certificate,
    mesh: &MeshState,
    patch: &ElasticPatch,
) -> Option<usize> {
    let worst = patch
        .guard_faces
        .iter()
        .copied()
        .filter_map(|face| {
            let angles = spherical_triangle_angles(
                mesh.triangles()[face].map(|site| mesh.vertices()[site]),
            )?;
            let smallest = angles.iter().copied().fold(f64::INFINITY, f64::min);
            let largest = angles.iter().copied().fold(f64::NEG_INFINITY, f64::max);
            let excess = (certificate.min_angle_degrees - smallest)
                .max(largest - certificate.max_angle_degrees);
            (excess > 0.0).then_some((excess, face))
        })
        // The largest excess; of equal ones, the lowest face.
        .max_by(|left, right| left.0.total_cmp(&right.0).then(right.1.cmp(&left.1)));
    worst.map(|(_, face)| face).or_else(|| {
        patch.guard_faces.iter().copied().find(|face| {
            certificate
                .verify_geometry_region(mesh, &BTreeSet::from([*face]))
                .is_err()
        })
    })
}

fn source_set_to_compact(
    source_to_compact: &BTreeMap<usize, usize>,
    sources: &BTreeSet<usize>,
    mesh: &MeshState,
    label: &str,
) -> Result<Vec<usize>, String> {
    sources
        .iter()
        .map(|source| {
            source_to_compact
                .get(source)
                .copied()
                .filter(|&compact| mesh.is_vertex_live(compact))
                .ok_or_else(|| format!("{label} {source} is absent from the compact mesh"))
        })
        .collect()
}

fn incident_faces(mesh: &MeshState, vertices: &BTreeSet<usize>) -> BTreeSet<usize> {
    mesh.active_triangle_slots()
        .filter(|&face| {
            mesh.triangles()[face]
                .iter()
                .any(|site| vertices.contains(site))
        })
        .collect()
}

fn expand_movable_domain(
    mesh: &MeshState,
    source_slots: &[Option<usize>],
    base_movable: &BTreeSet<usize>,
    permanent_fixed: &BTreeSet<usize>,
    domain_id: GeometryDomainId,
) -> BTreeSet<usize> {
    expand_movable_domain_by_rings(
        mesh,
        source_slots,
        base_movable,
        permanent_fixed,
        domain_id.expansion_rings(),
    )
}

fn expand_movable_domain_by_rings(
    mesh: &MeshState,
    source_slots: &[Option<usize>],
    base_movable: &BTreeSet<usize>,
    permanent_fixed: &BTreeSet<usize>,
    expansion_rings: usize,
) -> BTreeSet<usize> {
    let mut movable = base_movable
        .iter()
        .copied()
        .filter(|site| !permanent_fixed.contains(site))
        .filter(|&site| source_slots.get(site).and_then(|slot| *slot).is_some())
        .collect::<BTreeSet<_>>();
    if expansion_rings == 0 || movable.is_empty() {
        return movable;
    }
    // ponytail: keep the full face scan, but use dense membership instead of
    // six tree lookups per face; add adjacency only if scans remain a bottleneck.
    let mut movable_mask = vec![false; source_slots.len()];
    for &site in &movable {
        movable_mask[site] = true;
    }
    for _ in 0..expansion_rings {
        let mut next = movable.clone();
        for edge in mesh
            .active_triangle_slots()
            .flat_map(|face| local_triangle_edges(mesh.triangles()[face]))
        {
            for (left, right) in [(edge.0, edge.1), (edge.1, edge.0)] {
                if movable_mask.get(left).copied().unwrap_or(false)
                    && !permanent_fixed.contains(&right)
                    && source_slots.get(right).and_then(|slot| *slot).is_some()
                {
                    next.insert(right);
                }
            }
        }
        if next == movable {
            break;
        }
        // New sites participate only in the next ring, never this scan.
        for &site in next.difference(&movable) {
            movable_mask[site] = true;
        }
        movable = next;
    }
    movable
}

fn validate_patch(mesh: &HierarchyLeafMesh, patch: &ElasticPatch) -> Result<(), String> {
    if patch.reference_positions.len() != mesh.mesh.vertices().len() {
        return Err("elastic reference positions do not match compact vertices".into());
    }
    if patch.movable_compact_vertices.is_empty() {
        return Err("elastic patch has no movable transition vertex".into());
    }
    let movable = patch
        .movable_compact_vertices
        .iter()
        .copied()
        .collect::<BTreeSet<_>>();
    if movable.len() != patch.movable_compact_vertices.len()
        || movable.iter().any(|&site| !mesh.mesh.is_vertex_live(site))
    {
        return Err("elastic patch has duplicate or inactive movable vertices".into());
    }
    let fixed = patch
        .fixed_compact_vertices
        .iter()
        .copied()
        .collect::<BTreeSet<_>>();
    if !movable.is_disjoint(&fixed) {
        return Err("elastic fixed and movable vertices overlap".into());
    }
    if fixed.len() != patch.fixed_compact_vertices.len()
        || fixed.iter().any(|&site| !mesh.mesh.is_vertex_live(site))
    {
        return Err("elastic patch has duplicate or inactive fixed vertices".into());
    }
    let guard = patch.guard_faces.iter().copied().collect::<BTreeSet<_>>();
    if guard.len() != patch.guard_faces.len()
        || guard.iter().any(|&face| !mesh.mesh.is_triangle_live(face))
    {
        return Err("elastic patch has duplicate or inactive guard faces".into());
    }
    let mut seed_by_movable = BTreeMap::new();
    for &face in &guard {
        for site in mesh.mesh.triangles()[face] {
            if movable.contains(&site) {
                seed_by_movable.entry(site).or_insert(face);
            }
        }
    }
    if movable
        .iter()
        .any(|site| !seed_by_movable.contains_key(site))
    {
        return Err("elastic movable vertex lies outside the guard faces".into());
    }
    for (&site, &seed) in &seed_by_movable {
        let incident = mesh
            .mesh
            .triangle_fan_from(site, seed)
            .map_err(|error| error.to_string())?;
        if incident.iter().any(|face| !guard.contains(face)) {
            return Err("elastic guard omits a face incident to a movable vertex".into());
        }
    }
    let expected_fixed = guard
        .iter()
        .flat_map(|&face| mesh.mesh.triangles()[face])
        .filter(|site| !movable.contains(site))
        .collect::<BTreeSet<_>>();
    if fixed != expected_fixed {
        return Err("elastic fixed vertices do not match the guarded block boundary".into());
    }
    Ok(())
}

fn certified<G>(
    mesh: HierarchyLeafMesh,
    patch: ElasticPatch,
    geometry: G,
    elastic_iterations: usize,
    initial_energy: f64,
    final_energy: f64,
    input_positions: &[CartesianPoint],
) -> ElasticBlockOutcome<G> {
    let moved_compact_vertices = patch
        .movable_compact_vertices
        .iter()
        .copied()
        .filter(|&site| mesh.mesh.vertices()[site] != input_positions[site])
        .collect();
    ElasticBlockOutcome::Certified(Box::new(ElasticBlockTrial {
        report: ElasticBlockReport {
            component_id: patch.topology.component_id,
            topology_id: patch.topology.topology_id,
            elastic_iterations,
            initial_energy,
            final_energy,
            moved_compact_vertices,
        },
        mesh,
        patch,
        geometry,
    }))
}

fn energy_phase(
    certificate: &Certificate,
    mesh: &MeshState,
    guard_faces: &BTreeSet<usize>,
    context: &EnergyContext,
) -> ElasticBlockPhase {
    if !all_faces_positive(mesh, guard_faces)
        || (!provably_untangled(mesh, context)
            && edge_crossing_penalty(mesh, &context.guard_edges) > 1.0e-18)
    {
        return ElasticBlockPhase::Untangle;
    }
    if !certificate.geometry_interior_passes_with(mesh, &context.guard_faces, context.degrees_pass)
    {
        return ElasticBlockPhase::AngleFeasibility;
    }
    if !dual_energy(mesh, context, false).is_some_and(|dual| dual.hard_feasible) {
        return ElasticBlockPhase::DelaunayVoronoiFeasibility;
    }
    ElasticBlockPhase::Interior
}

impl EnergyContext {
    fn new(
        mesh: &MeshState,
        patch: &ElasticPatch,
        contract: AngleContractId,
    ) -> Result<Self, String> {
        Self::new_scoped(mesh, patch, contract, None)
    }

    fn new_scoped(
        mesh: &MeshState,
        patch: &ElasticPatch,
        contract: AngleContractId,
        scope: Option<&GeometryScope>,
    ) -> Result<Self, String> {
        let mut guard_seeds = BTreeMap::new();
        let mut guard_edges = BTreeSet::new();
        for &face in &patch.guard_faces {
            let triangle = mesh.triangles()[face];
            for site in triangle {
                guard_seeds.entry(site).or_insert(face);
            }
            for edge in [
                (triangle[0], triangle[1]),
                (triangle[1], triangle[2]),
                (triangle[2], triangle[0]),
            ] {
                guard_edges.insert((edge.0.min(edge.1), edge.0.max(edge.1)));
            }
        }
        let edge_sites = guard_seeds
            .keys()
            .copied()
            .filter(|site| scope.is_some_and(|scope| scope.edge_sites.contains(site)))
            .collect::<BTreeSet<_>>();
        guard_seeds.retain(|site, _| !edge_sites.contains(site));
        let mut reference_dual_areas = BTreeMap::new();
        for (&site, &seed) in &guard_seeds {
            let area = reference_voronoi_area(mesh, &patch.reference_positions, site, seed)
                .filter(|area| area.is_finite() && *area > 0.0);
            let area = patch
                .target_field
                .target_cell_areas
                .get(&site)
                .copied()
                .filter(|area| {
                    target_mode_uses_area(patch.target_mode) && area.is_finite() && *area > 0.0
                })
                .or(area);
            reference_dual_areas.insert(site, area);
        }
        // Topology and targets stay fixed while coordinates move during the solve.
        let target_angles = guard_seeds
            .iter()
            .map(|(&site, &seed)| {
                mesh.triangle_fan_from(site, seed)
                    .map(|fan| {
                        let angle = patch
                            .target_field
                            .target_angles
                            .get(&site)
                            .copied()
                            .unwrap_or_else(|| std::f64::consts::TAU / fan.len() as f64);
                        (site, angle)
                    })
                    .map_err(|error| error.to_string())
            })
            .collect::<Result<HashMap<_, _>, _>>()?;
        let guard_faces = patch.guard_faces.clone();
        let guard_edges = guard_edges.into_iter().collect::<Vec<_>>();
        // Coordinates move during the solve; reference positions and targets do not.
        let reference_edge_lengths = guard_edges
            .iter()
            .map(|&(left, right)| {
                let length = patch
                    .target_field
                    .target_edge_lengths
                    .get(&(left, right))
                    .copied()
                    .unwrap_or_else(|| {
                        arc_length_unit_sphere(
                            patch.reference_positions[left],
                            patch.reference_positions[right],
                        )
                    });
                ((left, right), length)
            })
            .collect();
        let guard_seeds = guard_seeds.into_iter().collect::<Vec<_>>();
        let dual_pairs = collect_dual_pairs(mesh, &guard_faces, &edge_sites)?;
        let movable = patch
            .movable_compact_vertices
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        let mut derivative_faces = BTreeMap::<usize, Vec<usize>>::new();
        let mut derivative_sites = BTreeMap::<usize, BTreeSet<usize>>::new();
        for &face in &guard_faces {
            let triangle = mesh.triangles()[face];
            for site in triangle.into_iter().filter(|site| movable.contains(site)) {
                derivative_faces.entry(site).or_default().push(face);
                derivative_sites.entry(site).or_default().extend(triangle);
            }
        }
        let mut derivative_edges = BTreeMap::<usize, Vec<(usize, usize)>>::new();
        for &edge in &guard_edges {
            for site in [edge.0, edge.1] {
                if movable.contains(&site) {
                    derivative_edges.entry(site).or_default().push(edge);
                }
            }
        }
        let mut derivative_pairs = BTreeMap::<usize, Vec<DualPair>>::new();
        for &pair in &dual_pairs {
            for site in mesh.triangles()[pair.face]
                .into_iter()
                .chain(std::iter::once(pair.opposite))
            {
                if movable.contains(&site) {
                    derivative_pairs.entry(site).or_default().push(pair);
                }
            }
        }
        let seed_by_site = guard_seeds.iter().copied().collect::<BTreeMap<_, _>>();
        let derivatives = movable
            .into_iter()
            .map(|site| {
                let guard_seeds = derivative_sites
                    .remove(&site)
                    .unwrap_or_default()
                    .into_iter()
                    .filter_map(|candidate| {
                        seed_by_site
                            .get(&candidate)
                            .copied()
                            .map(|seed| (candidate, seed))
                    })
                    .collect();
                (
                    site,
                    DerivativeContext {
                        guard_edges: derivative_edges.remove(&site).unwrap_or_default(),
                        guard_faces: derivative_faces.remove(&site).unwrap_or_default(),
                        guard_seeds,
                        dual_pairs: derivative_pairs.remove(&site).unwrap_or_default(),
                    },
                )
            })
            .collect();
        let fans = vertex_fans(mesh, &guard_faces, &derivatives);
        let degrees_pass = crate::certificate::region_degrees_pass(mesh, &guard_faces, &edge_sites);
        let contract = AngleContract::for_id(contract);
        let narrowed = |window: AngleWindow| {
            (
                (window.minimum_degrees + GEOMETRY_INTERIOR_MARGIN_DEGREES).to_radians(),
                (window.maximum_degrees - GEOMETRY_INTERIOR_MARGIN_DEGREES).to_radians(),
            )
        };
        Ok(Self {
            reference_edge_lengths,
            target_angles,
            edge_sites,
            guard_edges,
            guard_faces,
            guard_seeds,
            dual_pairs,
            derivatives,
            reference_dual_areas,
            fans,
            degrees_pass,
            angle_window: narrowed(contract.internal),
            preferred_window: contract.preferred.map(narrowed),
        })
    }
}

/// The guard faces' fans at every vertex, for `provably_untangled`; `None`
/// when the proof does not apply: a movable vertex whose fan does not close
/// (on an open edge of a built region), or a patch boundary that crosses
/// itself. The boundary -- the edges of one guard face -- has fixed ends
/// and stays where it is for the whole solve, so it is tested once.
fn vertex_fans(
    mesh: &MeshState,
    guard_faces: &[usize],
    movable: &BTreeMap<usize, DerivativeContext>,
) -> Option<Vec<VertexFan>> {
    let mut edge_faces = HashMap::<(usize, usize), u8>::new();
    let mut corners = BTreeMap::<usize, Vec<(usize, usize)>>::new();
    for (index, &face) in guard_faces.iter().enumerate() {
        let triangle = mesh.triangles()[face];
        for corner in 0..3 {
            corners
                .entry(triangle[corner])
                .or_default()
                .push((index, corner));
            let (a, b) = (triangle[corner], triangle[(corner + 1) % 3]);
            *edge_faces.entry((a.min(b), a.max(b))).or_default() += 1;
        }
    }
    let closes =
        |site: usize, other: usize| edge_faces.get(&(site.min(other), site.max(other))) == Some(&2);
    let fans = corners
        .into_iter()
        .map(|(site, corners)| {
            let closed = corners.iter().all(|&(index, corner)| {
                let triangle = mesh.triangles()[guard_faces[index]];
                closes(site, triangle[(corner + 1) % 3]) && closes(site, triangle[(corner + 2) % 3])
            });
            if !closed && movable.contains_key(&site) {
                None
            } else {
                Some(VertexFan { closed, corners })
            }
        })
        .collect::<Option<Vec<_>>>()?;
    let boundary = edge_faces
        .into_iter()
        .filter_map(|(edge, faces)| (faces == 1).then_some(edge))
        .collect::<Vec<_>>();
    (edge_crossing_penalty(mesh, &boundary) <= 1.0e-18).then_some(fans)
}

/// Whether the patch has no crossing edges, proved without scanning them
/// (guide 11.132). With every guard face positive (the caller's test), a
/// vertex whose faces' angles add up to one turn -- a closed fan below
/// 540 degrees, an open fan below 360 -- is where the map from the patch
/// is one to one locally; the patch's boundary has fixed ends and does not
/// cross itself (`vertex_fans`). A local homeomorphism whose boundary is a
/// fixed simple curve system is one to one, so no two edges cross and the
/// crossing scan would sum to zero. Answers false whenever it cannot tell,
/// and the scan runs as before.
/// How far from flat or null every guard face's angles must stay for
/// `provably_untangled` to answer.
const UNTANGLED_PROOF_MARGIN_DEGREES: f64 = 0.1;

fn provably_untangled(mesh: &MeshState, context: &EnergyContext) -> bool {
    let Some(fans) = &context.fans else {
        return false;
    };
    // A face with a near-flat or near-null angle is where rounding makes
    // the scan count crossings of edges that only touch: such a patch is
    // scanned as before.
    let Some(angles) = context
        .guard_faces
        .par_iter()
        .map(|&face| {
            spherical_triangle_angles(mesh.triangles()[face].map(|site| mesh.vertices()[site]))
                .filter(|angles| {
                    angles.iter().all(|&angle| {
                        angle > UNTANGLED_PROOF_MARGIN_DEGREES
                            && angle < 180.0 - UNTANGLED_PROOF_MARGIN_DEGREES
                    })
                })
        })
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };
    fans.par_iter().all(|fan| {
        let turn = fan
            .corners
            .iter()
            .map(|&(index, corner)| angles[index][corner])
            .sum::<f64>();
        turn.is_finite() && turn < if fan.closed { 540.0 } else { 360.0 }
    })
}

fn reference_voronoi_area(
    mesh: &MeshState,
    positions: &[CartesianPoint],
    site: usize,
    seed: usize,
) -> Option<f64> {
    if positions.len() != mesh.vertices().len() {
        return None;
    }
    let mut triangles = mesh.triangle_fan_from(site, seed).ok()?;
    let start = triangles
        .iter()
        .enumerate()
        .min_by_key(|(_, triangle)| *triangle)?
        .0;
    triangles.rotate_left(start);
    let corners = triangles
        .iter()
        .map(|&face| {
            let vertices = mesh.triangles()[face].map(|corner| positions[corner]);
            let barycenter = CartesianPoint::new(
                (vertices[0].x + vertices[1].x + vertices[2].x) / 3.0,
                (vertices[0].y + vertices[1].y + vertices[2].y) / 3.0,
                (vertices[0].z + vertices[1].z + vertices[2].z) / 3.0,
            );
            spherical_circumcenter_from_barycenter(barycenter, vertices)
        })
        .collect::<Option<Vec<_>>>()?;
    VoronoiCell {
        site,
        triangles,
        corners,
    }
    .area_on_unit_sphere()
}

fn collect_dual_pairs(
    mesh: &MeshState,
    guard_faces: &[usize],
    edge_sites: &BTreeSet<usize>,
) -> Result<Vec<DualPair>, String> {
    let mut seen = BTreeSet::new();
    let mut pairs = Vec::new();
    for &face in guard_faces {
        let triangle = mesh.triangles()[face];
        for corner in 0..3 {
            let other = mesh.neighbours()[face][corner];
            let edge = [triangle[(corner + 1) % 3], triangle[(corner + 2) % 3]];
            if other == 0 && edge.iter().all(|site| edge_sites.contains(site)) {
                continue;
            }
            if other == 0 || !mesh.is_triangle_live(other) {
                return Err("elastic guard touches an open or inactive neighbour".into());
            }
            if !seen.insert((face.min(other), face.max(other))) {
                continue;
            }
            let opposite = mesh.triangles()[other]
                .iter()
                .copied()
                .find(|site| !edge.contains(site))
                .ok_or_else(|| "elastic guard neighbour has no opposite vertex".to_string())?;
            pairs.push(DualPair { face, opposite });
        }
    }
    Ok(pairs)
}

fn vertex_degrees(mesh: &MeshState) -> Vec<usize> {
    let mut degrees = vec![0usize; mesh.vertices().len()];
    for face in mesh.active_triangle_slots() {
        for site in mesh.triangles()[face] {
            degrees[site] += 1;
        }
    }
    degrees
}

fn elastic_energy(
    mesh: &MeshState,
    patch: &ElasticPatch,
    phase: ElasticBlockPhase,
    context: &EnergyContext,
) -> Option<f64> {
    elastic_energy_in(
        mesh,
        patch,
        phase,
        context,
        &context.guard_faces,
        &context.guard_edges,
        &context.guard_seeds,
        &context.dual_pairs,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn elastic_energy_in(
    mesh: &MeshState,
    patch: &ElasticPatch,
    phase: ElasticBlockPhase,
    context: &EnergyContext,
    guard_faces: &[usize],
    guard_edges: &[(usize, usize)],
    guard_seeds: &[(usize, usize)],
    dual_pairs: &[DualPair],
    crossing_index: Option<&EdgeCrossingIndex>,
) -> Option<f64> {
    let energy = face_edge_energy(
        mesh,
        |site| mesh.vertices()[site],
        patch,
        phase,
        context,
        guard_faces,
        guard_edges,
    )?;
    elastic_energy_rest(
        mesh,
        phase,
        context,
        guard_edges,
        guard_seeds,
        dual_pairs,
        crossing_index,
        energy,
    )
}

/// The faces' and edges' part of the elastic energy -- all of it in the
/// angle-feasibility phase -- with every vertex read through `position`:
/// the parallel gradient (`finite_difference_gradient`) evaluates a moved
/// vertex this way without moving it in the shared mesh. A large set's
/// terms are worked out in parallel; every set's are added one by one in
/// the order they always were, so the sum is the same to the bit.
fn face_edge_energy(
    mesh: &MeshState,
    position: impl Fn(usize) -> CartesianPoint + Sync,
    patch: &ElasticPatch,
    phase: ElasticBlockPhase,
    context: &EnergyContext,
    guard_faces: &[usize],
    guard_edges: &[(usize, usize)],
) -> Option<f64> {
    let face = |&face: &usize| face_energy_terms(mesh, &position, patch, phase, context, face);
    let edge = |&edge: &(usize, usize)| edge_energy_term(&position, phase, context, edge);
    let mut energy = 0.0;
    if guard_faces.len() >= PARALLEL_ENERGY_TERMS {
        for (terms, count) in guard_faces
            .par_iter()
            .map(face)
            .collect::<Option<Vec<_>>>()?
        {
            for term in &terms[..count] {
                energy += term;
            }
        }
    } else {
        for index in guard_faces {
            let (terms, count) = face(index)?;
            for term in &terms[..count] {
                energy += term;
            }
        }
    }
    if guard_edges.len() >= PARALLEL_ENERGY_TERMS {
        for term in guard_edges
            .par_iter()
            .map(edge)
            .collect::<Option<Vec<_>>>()?
        {
            energy += term;
        }
    } else {
        for term in guard_edges.iter().map(edge) {
            energy += term?;
        }
    }
    Some(energy)
}

/// Guard faces or edges from which `face_edge_energy` works the terms out
/// in parallel.
const PARALLEL_ENERGY_TERMS: usize = 4096;

/// The weight of the preferred window's penalty against the certificate
/// window's 100: a tenth. Without it corners crowd the certificate's edges
/// and one settled just outside them; at the full weight -- the 40-80
/// window under the 38-82 contract -- it held corners outside the
/// certificate's window. Guide 11.134 has the trials.
const PREFERRED_WINDOW_WEIGHT: f64 = 10.0;

/// One guard face's terms of the elastic energy, in the order they are
/// added: at most two a corner and one for the face.
fn face_energy_terms(
    mesh: &MeshState,
    position: &impl Fn(usize) -> CartesianPoint,
    patch: &ElasticPatch,
    phase: ElasticBlockPhase,
    context: &EnergyContext,
    face: usize,
) -> Option<([f64; 7], usize)> {
    let (minimum_angle, maximum_angle) = context.angle_window;
    let mut terms = [0.0; 7];
    let mut count = 0;
    if !mesh.is_triangle_live(face) {
        return None;
    }
    let triangle = mesh.triangles()[face];
    let points = triangle.map(position);
    let [Some(a), Some(b), Some(c)] = points.map(normalized_point) else {
        return None;
    };
    let determinant = dot(a, cross(b, c));
    if !determinant.is_finite() {
        return None;
    }
    if matches!(phase, ElasticBlockPhase::Untangle) {
        terms[0] = 1_000_000.0 * (1.0e-10 - determinant).max(0.0).powi(2);
        return Some((terms, 1));
    }
    if determinant <= 0.0 {
        return None;
    }
    let angles = spherical_triangle_angles(points)?.map(f64::to_radians);
    for corner in 0..3 {
        let angle = angles[corner];
        let site = triangle[corner];
        let target = match context.target_angles.get(&site) {
            Some(&target) => Some(target),
            None if context.edge_sites.contains(&site) => None,
            None => return None,
        };
        let below = (minimum_angle - angle).max(0.0);
        let above = (angle - maximum_angle).max(0.0);
        terms[count] = 100.0 * (below * below + above * above);
        if let Some((low, high)) = context.preferred_window {
            let below = (low - angle).max(0.0);
            let above = (angle - high).max(0.0);
            terms[count] += PREFERRED_WINDOW_WEIGHT * (below * below + above * above);
        }
        count += 1;
        match phase {
            ElasticBlockPhase::Untangle | ElasticBlockPhase::DelaunayVoronoiFeasibility => {}
            ElasticBlockPhase::AngleFeasibility => {
                if let Some(target) =
                    target.filter(|_| patch.target_mode.uses_hierarchy_area_degree())
                {
                    terms[count] = 0.001 * (angle - target).powi(2);
                    count += 1;
                }
            }
            ElasticBlockPhase::Interior => {
                let lower = angle - minimum_angle;
                let upper = maximum_angle - angle;
                if lower <= 0.0 || upper <= 0.0 {
                    return None;
                }
                terms[count] = target.map_or(0.0, |target| 0.2 * (angle - target).powi(2))
                    - 0.001 * (lower.ln() + upper.ln());
                count += 1;
            }
        }
    }
    if matches!(phase, ElasticBlockPhase::Interior) {
        // `energy -= x` adds `-x`, to the bit.
        terms[count] = -(0.0001 * determinant.ln());
        count += 1;
    }
    Some((terms, count))
}

/// One guard edge's term of the elastic energy.
fn edge_energy_term(
    position: &impl Fn(usize) -> CartesianPoint,
    phase: ElasticBlockPhase,
    context: &EnergyContext,
    (left, right): (usize, usize),
) -> Option<f64> {
    let edge_weight = match phase {
        ElasticBlockPhase::Untangle
        | ElasticBlockPhase::AngleFeasibility
        | ElasticBlockPhase::DelaunayVoronoiFeasibility => 0.001,
        ElasticBlockPhase::Interior => 0.01,
    };
    let length = arc_length_unit_sphere(position(left), position(right));
    let edge = (left.min(right), left.max(right));
    let reference = *context.reference_edge_lengths.get(&edge)?;
    if length <= 0.0 || reference <= 0.0 || !length.is_finite() || !reference.is_finite() {
        return None;
    }
    Some(edge_weight * (length / reference).ln().powi(2))
}

/// What the phase adds to the faces' and edges' energy: the crossing
/// penalty while untangling, the dual terms after angle feasibility.
#[allow(clippy::too_many_arguments)]
fn elastic_energy_rest(
    mesh: &MeshState,
    phase: ElasticBlockPhase,
    context: &EnergyContext,
    guard_edges: &[(usize, usize)],
    guard_seeds: &[(usize, usize)],
    dual_pairs: &[DualPair],
    crossing_index: Option<&EdgeCrossingIndex>,
    mut energy: f64,
) -> Option<f64> {
    if matches!(phase, ElasticBlockPhase::Untangle) {
        energy += 10_000.0
            * crossing_index.map_or_else(
                || edge_crossing_penalty(mesh, guard_edges),
                |index| index.penalty_against(mesh, guard_edges, &context.guard_edges),
            );
        return energy.is_finite().then_some(energy);
    }
    if matches!(phase, ElasticBlockPhase::AngleFeasibility) {
        return energy.is_finite().then_some(energy);
    }

    let include_soft_dual = matches!(phase, ElasticBlockPhase::Interior);
    let dual = dual_energy_in(mesh, context, guard_seeds, dual_pairs, include_soft_dual)?;
    energy += 1_000.0 * dual.violation + 0.02 * dual.center;
    energy += 0.02 * dual.area;
    energy.is_finite().then_some(energy)
}

fn all_faces_positive(mesh: &MeshState, faces: &BTreeSet<usize>) -> bool {
    faces.iter().copied().all(|face| {
        mesh.is_triangle_live(face)
            && orientation_on_sphere(
                mesh.vertices()[mesh.triangles()[face][0]],
                mesh.vertices()[mesh.triangles()[face][1]],
                mesh.vertices()[mesh.triangles()[face][2]],
            ) == Ok(Sign::Positive)
    })
}

fn edge_crossing_penalty(mesh: &MeshState, edges: &[(usize, usize)]) -> f64 {
    let Some(index) = EdgeCrossingIndex::new(mesh, edges) else {
        return edge_crossing_penalty_quadratic(mesh, edges);
    };
    index.total_penalty(mesh, edges)
}

fn edge_crossing_penalty_quadratic(mesh: &MeshState, edges: &[(usize, usize)]) -> f64 {
    let mut penalty = 0.0;
    for (i, &(a, b)) in edges.iter().enumerate() {
        for &(c, d) in &edges[i + 1..] {
            if a == c || a == d || b == c || b == d {
                continue;
            }
            penalty += minor_arc_crossing_strength(
                mesh.vertices()[a],
                mesh.vertices()[b],
                mesh.vertices()[c],
                mesh.vertices()[d],
            );
        }
    }
    penalty
}

struct EdgeCrossingIndex {
    caps: Vec<SphericalCap>,
    index: SphericalCapIndex,
    query: RefCell<EdgeCrossingQuery>,
}

struct EdgeCrossingQuery {
    seen: Vec<u32>,
    generation: u32,
    candidates: Vec<usize>,
    /// The nonzero crossing strengths of one edge, by the edge crossed.
    crossings: Vec<(usize, f64)>,
}

impl EdgeCrossingIndex {
    fn new(mesh: &MeshState, edges: &[(usize, usize)]) -> Option<Self> {
        // Each edge's cap on its own, in order: the same caps in parallel.
        let caps = edges
            .par_iter()
            .map(|&edge| edge_cap(mesh, edge))
            .collect::<Option<Vec<_>>>()?;
        Some(Self {
            index: SphericalCapIndex::from_caps(caps.clone()),
            query: RefCell::new(EdgeCrossingQuery::new(caps.len())),
            caps,
        })
    }

    fn total_penalty(&self, mesh: &MeshState, edges: &[(usize, usize)]) -> f64 {
        let index = &self.index;
        let caps = &self.caps;
        let queries = (0..rayon::current_num_threads())
            .map(|_| Mutex::new(None))
            .collect::<Vec<_>>();
        edges
            .par_iter()
            .enumerate()
            .map_init(
                || {
                    // Reuse scratch across leaves without changing the reduction tree.
                    // The leaf body must not yield to nested Rayon work while locked.
                    let worker = rayon::current_thread_index().unwrap_or(0);
                    let mut query = queries[worker].lock().unwrap();
                    query.get_or_insert_with(|| EdgeCrossingQuery::new(edges.len()));
                    query
                },
                |query, (left, &(a, b))| {
                    let query = query.as_mut().unwrap();
                    query.fill(index, caps[left]);
                    let EdgeCrossingQuery {
                        candidates,
                        crossings,
                        ..
                    } = query;
                    crossings.clear();
                    let mut counted = false;
                    for &right in candidates.iter() {
                        let (c, d) = edges[right];
                        if right <= left
                            || !caps[left].overlaps(caps[right])
                            || a == c
                            || a == d
                            || b == c
                            || b == d
                        {
                            continue;
                        }
                        counted = true;
                        let strength = minor_arc_crossing_strength(
                            mesh.vertices()[a],
                            mesh.vertices()[b],
                            mesh.vertices()[c],
                            mesh.vertices()[d],
                        );
                        if strength != 0.0 {
                            crossings.push((right, strength));
                        }
                    }
                    // The sum `.sum::<f64>()` over the counted strengths gives,
                    // in ascending order of the edges crossed.
                    if crossings.is_empty() {
                        return if counted { 0.0 } else { -0.0 };
                    }
                    crossings.sort_unstable_by_key(|&(right, _)| right);
                    crossings.iter().map(|&(_, strength)| strength).sum::<f64>()
                },
            )
            .sum()
    }

    fn penalty_against(
        &self,
        mesh: &MeshState,
        moving_edges: &[(usize, usize)],
        all_edges: &[(usize, usize)],
    ) -> f64 {
        let mut penalty = 0.0;
        let mut query = self.query.borrow_mut();
        for &(a, b) in moving_edges {
            let Some(cap) = edge_cap(mesh, (a, b)) else {
                return edge_crossing_penalty_against_quadratic(mesh, moving_edges, all_edges);
            };
            query.fill(&self.index, cap);
            let EdgeCrossingQuery {
                candidates,
                crossings,
                ..
            } = &mut *query;
            crossings.clear();
            for &right in candidates.iter() {
                if !cap.overlaps(self.caps[right]) {
                    continue;
                }
                let (c, d) = all_edges[right];
                if a == c || a == d || b == c || b == d {
                    continue;
                }
                let strength = minor_arc_crossing_strength(
                    mesh.vertices()[a],
                    mesh.vertices()[b],
                    mesh.vertices()[c],
                    mesh.vertices()[d],
                );
                if strength != 0.0 {
                    crossings.push((right, strength));
                }
            }
            // Added in ascending order of the edges crossed, whatever order
            // the index lists them in (zero strengths change no sum).
            crossings.sort_unstable_by_key(|&(right, _)| right);
            for &(_, strength) in crossings.iter() {
                penalty += strength;
            }
        }
        penalty
    }
}

impl EdgeCrossingQuery {
    fn new(item_count: usize) -> Self {
        Self {
            seen: vec![0; item_count],
            generation: 0,
            candidates: Vec::new(),
            crossings: Vec::new(),
        }
    }

    fn fill(&mut self, index: &SphericalCapIndex, cap: SphericalCap) {
        self.generation = self.generation.wrapping_add(1);
        if self.generation == 0 {
            self.seen.fill(0);
            self.generation = 1;
        }
        index.candidates_into(cap, &mut self.seen, self.generation, &mut self.candidates);
    }
}

fn edge_crossing_penalty_against_quadratic(
    mesh: &MeshState,
    moving_edges: &[(usize, usize)],
    all_edges: &[(usize, usize)],
) -> f64 {
    let mut penalty = 0.0;
    for &(a, b) in moving_edges {
        for &(c, d) in all_edges {
            if a == c || a == d || b == c || b == d {
                continue;
            }
            penalty += minor_arc_crossing_strength(
                mesh.vertices()[a],
                mesh.vertices()[b],
                mesh.vertices()[c],
                mesh.vertices()[d],
            );
        }
    }
    penalty
}

fn edge_cap(mesh: &MeshState, (left, right): (usize, usize)) -> Option<SphericalCap> {
    let point = |site| {
        let point = normalized_point(mesh.vertices()[site])?;
        Some(Point::new(
            point.y.atan2(point.x).to_degrees(),
            point.z.clamp(-1.0, 1.0).asin().to_degrees(),
        ))
    };
    SphericalCap::for_rings(&[vec![point(left)?, point(right)?]])
}

fn dual_energy(
    mesh: &MeshState,
    context: &EnergyContext,
    include_soft: bool,
) -> Option<DualEnergy> {
    dual_energy_in(
        mesh,
        context,
        &context.guard_seeds,
        &context.dual_pairs,
        include_soft,
    )
}

fn dual_energy_in(
    mesh: &MeshState,
    context: &EnergyContext,
    guard_seeds: &[(usize, usize)],
    dual_pairs: &[DualPair],
    include_soft: bool,
) -> Option<DualEnergy> {
    let mut hard_feasible = true;
    let mut violation = 0.0;
    let mut center = 0.0;
    let mut area = 0.0;

    for &(site, seed) in guard_seeds {
        let cell = mesh.voronoi_cell_from(site, seed).ok()?;
        let degree_violation = 5usize
            .saturating_sub(cell.degree())
            .max(cell.degree().saturating_sub(7));
        hard_feasible &=
            degree_violation == 0 && voronoi_cell_is_convex_and_contains_site(mesh, &cell);
        violation += (degree_violation * degree_violation) as f64;

        if include_soft {
            let cell_area = cell.area_on_unit_sphere()?;
            if !cell_area.is_finite() || cell_area <= 0.0 {
                return None;
            }
            if let Some(target_area) = context.reference_dual_areas[&site] {
                area += (cell_area / target_area).ln().powi(2);
            }

            let mut centroid_sum = CartesianPoint::new(0.0, 0.0, 0.0);
            for corner in &cell.corners {
                centroid_sum = add_points(centroid_sum, normalized_point(*corner)?);
            }
            let centroid = normalized_point(centroid_sum)?;
            let site_position = normalized_point(mesh.vertices()[site])?;
            center += dot(site_position, centroid).clamp(-1.0, 1.0).acos().powi(2);
        }
    }

    for pair in dual_pairs {
        let face = pair.face;
        let triangle = mesh.triangles()[face];
        let points = triangle.map(|site| normalized_point(mesh.vertices()[site]));
        let [Some(a), Some(b), Some(c)] = points else {
            return None;
        };
        let d = normalized_point(mesh.vertices()[pair.opposite])?;
        match in_circle_on_sphere(a, b, c, d) {
            Ok(Sign::Positive) | Err(_) => hard_feasible = false,
            Ok(Sign::Negative | Sign::Zero) => {}
        }
        let side = dot(
            subtract_points(a, d),
            cross(subtract_points(b, d), subtract_points(c, d)),
        );
        if !side.is_finite() {
            return None;
        }
        violation += (-side).max(0.0).powi(2);
    }

    Some(DualEnergy {
        hard_feasible,
        violation,
        center,
        area,
    })
}

fn angle_margin_loss(mesh: &MeshState) -> Option<f64> {
    let objective = angle_margin_objective(mesh, mesh.active_triangle_slots())?;
    let worst_violation = objective
        .worst_constraints
        .iter()
        .map(|constraint| (-constraint.signed_margin_deg).max(0.0))
        .sum::<f64>();
    Some(-objective.signed_margin_deg + 0.001 * worst_violation)
}

#[derive(Clone, Copy, Debug)]
struct Dual9 {
    value: f64,
    derivative: [f64; 9],
}

impl Dual9 {
    fn variable(value: f64, index: usize) -> Self {
        let mut derivative = [0.0; 9];
        derivative[index] = 1.0;
        Self { value, derivative }
    }

    fn add(self, other: Self) -> Self {
        let mut derivative = [0.0; 9];
        for (i, item) in derivative.iter_mut().enumerate() {
            *item = self.derivative[i] + other.derivative[i];
        }
        Self {
            value: self.value + other.value,
            derivative,
        }
    }

    fn sub(self, other: Self) -> Self {
        self.add(other.scale(-1.0))
    }

    fn mul(self, other: Self) -> Self {
        let mut derivative = [0.0; 9];
        for (i, item) in derivative.iter_mut().enumerate() {
            *item = self.derivative[i] * other.value + other.derivative[i] * self.value;
        }
        Self {
            value: self.value * other.value,
            derivative,
        }
    }

    fn scale(self, scale: f64) -> Self {
        let mut derivative = [0.0; 9];
        for (i, item) in derivative.iter_mut().enumerate() {
            *item = self.derivative[i] * scale;
        }
        Self {
            value: self.value * scale,
            derivative,
        }
    }

    fn div(self, other: Self) -> Option<Self> {
        if other.value.abs() <= 1.0e-14 || !other.value.is_finite() {
            return None;
        }
        let denom = other.value * other.value;
        let mut derivative = [0.0; 9];
        for (i, item) in derivative.iter_mut().enumerate() {
            *item = (self.derivative[i] * other.value - self.value * other.derivative[i]) / denom;
        }
        Some(Self {
            value: self.value / other.value,
            derivative,
        })
    }

    fn sqrt(self) -> Option<Self> {
        if self.value <= 1.0e-28 || !self.value.is_finite() {
            return None;
        }
        let value = self.value.sqrt();
        let mut derivative = [0.0; 9];
        for (i, item) in derivative.iter_mut().enumerate() {
            *item = self.derivative[i] / (2.0 * value);
        }
        Some(Self { value, derivative })
    }

    fn acos_degrees(self) -> Result<Self, LocalGradientStatus> {
        if !self.value.is_finite() || self.value.abs() >= 1.0 - 1.0e-10 {
            return Err(LocalGradientStatus::UndefinedNearDegenerate);
        }
        let value = self.value.acos().to_degrees();
        let scale = -180.0 / std::f64::consts::PI / (1.0 - self.value * self.value).sqrt();
        Ok(Self {
            value,
            derivative: self.derivative.map(|d| d * scale),
        })
    }
}

fn dual_dot(left: [Dual9; 3], right: [Dual9; 3]) -> Dual9 {
    left[0]
        .mul(right[0])
        .add(left[1].mul(right[1]))
        .add(left[2].mul(right[2]))
}

fn dual_scale(point: [Dual9; 3], scale: Dual9) -> [Dual9; 3] {
    [
        point[0].mul(scale),
        point[1].mul(scale),
        point[2].mul(scale),
    ]
}

fn dual_sub(left: [Dual9; 3], right: [Dual9; 3]) -> [Dual9; 3] {
    [
        left[0].sub(right[0]),
        left[1].sub(right[1]),
        left[2].sub(right[2]),
    ]
}

fn dual_normalized(point: [Dual9; 3]) -> Result<[Dual9; 3], LocalGradientStatus> {
    let norm = dual_dot(point, point)
        .sqrt()
        .ok_or(LocalGradientStatus::UndefinedNearDegenerate)?;
    Ok([
        point[0]
            .div(norm)
            .ok_or(LocalGradientStatus::UndefinedNearDegenerate)?,
        point[1]
            .div(norm)
            .ok_or(LocalGradientStatus::UndefinedNearDegenerate)?,
        point[2]
            .div(norm)
            .ok_or(LocalGradientStatus::UndefinedNearDegenerate)?,
    ])
}

fn dual_vertex(point: CartesianPoint, offset: usize) -> [Dual9; 3] {
    [
        Dual9::variable(point.x, offset),
        Dual9::variable(point.y, offset + 1),
        Dual9::variable(point.z, offset + 2),
    ]
}

fn local_angle_gradient(
    mesh: &MeshState,
    face: usize,
    corner: usize,
) -> Result<LocalAngleGradient, LocalGradientStatus> {
    if !mesh.is_triangle_live(face) || corner >= 3 {
        return Err(LocalGradientStatus::UndefinedNearDegenerate);
    }
    let triangle = mesh.triangles()[face];
    let a = dual_normalized(dual_vertex(mesh.vertices()[triangle[corner]], 0))?;
    let b = dual_normalized(dual_vertex(mesh.vertices()[triangle[(corner + 1) % 3]], 3))?;
    let c = dual_normalized(dual_vertex(mesh.vertices()[triangle[(corner + 2) % 3]], 6))?;
    let ab = dual_dot(a, b);
    let ac = dual_dot(a, c);
    let left = dual_normalized(dual_sub(b, dual_scale(a, ab)))?;
    let right = dual_normalized(dual_sub(c, dual_scale(a, ac)))?;
    let angle = dual_dot(left, right).acos_degrees()?;
    let mut derivative = [CartesianPoint::new(0.0, 0.0, 0.0); 3];
    for vertex in 0..3 {
        let raw = CartesianPoint::new(
            angle.derivative[vertex * 3],
            angle.derivative[vertex * 3 + 1],
            angle.derivative[vertex * 3 + 2],
        );
        let position = normalized_point(mesh.vertices()[triangle[(corner + vertex) % 3]])
            .ok_or(LocalGradientStatus::UndefinedNearDegenerate)?;
        derivative[vertex] = subtract_points(raw, scale_point(position, dot(position, raw)));
    }
    Ok(LocalAngleGradient {
        angle_deg: angle.value,
        derivative,
    })
}

fn constraint_margin_gradient(
    mesh: &MeshState,
    constraint: &AngleConstraintKey,
) -> Result<[(usize, CartesianPoint); 3], LocalGradientStatus> {
    let gradient = local_angle_gradient(mesh, constraint.face, constraint.corner)?;
    let sign = if gradient.angle_deg <= 60.0 {
        1.0
    } else {
        -1.0
    };
    let triangle = mesh.triangles()[constraint.face];
    Ok([
        (
            triangle[constraint.corner],
            scale_point(gradient.derivative[0], sign),
        ),
        (
            triangle[(constraint.corner + 1) % 3],
            scale_point(gradient.derivative[1], sign),
        ),
        (
            triangle[(constraint.corner + 2) % 3],
            scale_point(gradient.derivative[2], sign),
        ),
    ])
}

fn active_angle_constraints(
    mesh: &MeshState,
    faces: impl IntoIterator<Item = usize>,
) -> Option<Vec<AngleConstraintKey>> {
    select_active_constraints(angle_constraints(mesh, faces)?)
}

fn select_active_constraints(
    mut constraints: Vec<AngleConstraintKey>,
) -> Option<Vec<AngleConstraintKey>> {
    if constraints.is_empty() {
        return None;
    }
    constraints.sort_by(|a, b| {
        a.signed_margin_deg
            .total_cmp(&b.signed_margin_deg)
            .then_with(|| a.face.cmp(&b.face))
            .then_with(|| a.corner.cmp(&b.corner))
    });
    let nearest_nonviolating_limit = 64.min(constraints.len());
    let mut selected = Vec::new();
    let mut nearest_nonviolating = Vec::new();
    for constraint in constraints {
        if constraint.signed_margin_deg < 0.0 {
            selected.push(constraint);
        } else if nearest_nonviolating.len() < nearest_nonviolating_limit {
            nearest_nonviolating.push(constraint);
        }
    }
    selected.extend(nearest_nonviolating);
    selected.sort_by(|a, b| {
        a.signed_margin_deg
            .total_cmp(&b.signed_margin_deg)
            .then_with(|| a.face.cmp(&b.face))
            .then_with(|| a.corner.cmp(&b.corner))
    });
    Some(selected)
}

#[derive(Clone, Debug)]
struct ActiveTrustRow {
    coefficients: Vec<(usize, f64)>,
    constraint: AngleConstraintKey,
}

#[derive(Clone, Debug)]
struct OrientationGuardRow {
    current: f64,
    minimum: f64,
    coefficients: Vec<(usize, f64)>,
}

struct LinearizedMaxMinSolution {
    delta: Vec<f64>,
    evidence: MaxMinKktEvidence,
}

fn active_trust_angle_step(
    mesh: &MeshState,
    patch: &ElasticPatch,
    _context: &EnergyContext,
    _guard_faces: &BTreeSet<usize>,
    trust_radius: f64,
    solver_mode: ElasticSolverMode,
) -> Option<ActiveTrustStep> {
    let active = active_angle_constraints(mesh, mesh.active_triangle_slots())?;
    let variables = active_trust_variables(mesh, patch)?;
    let rows = active_trust_rows(
        mesh,
        &active,
        &variables,
        solver_mode == ElasticSolverMode::MaxMinTangentTrust,
    )?;
    let guards = orientation_guard_rows(mesh, &variables)?;
    let mut delta = match solver_mode {
        ElasticSolverMode::ActiveTangentTrust => {
            solve_damped_normal_equations(&rows, variables.len() * 2, 1.0e-3)?
        }
        ElasticSolverMode::MaxMinTangentTrust => {
            solve_linearized_max_min(&rows, &guards, variables.len() * 2, trust_radius)?.delta
        }
        _ => return None,
    };
    clamp_trust_per_vertex(&mut delta, trust_radius);
    let mut updates = Vec::new();
    let mut delta_by_site = BTreeMap::<usize, CartesianPoint>::new();
    for (index, variable) in variables.iter().enumerate() {
        let first = delta[index * 2];
        let second = delta[index * 2 + 1];
        if first == 0.0 && second == 0.0 {
            continue;
        }
        let tangent = add_points(
            scale_point(variable.basis[0], first),
            scale_point(variable.basis[1], second),
        );
        let after = exponential_map(variable.point, tangent)?;
        delta_by_site.insert(variable.site, tangent);
        updates.push((variable.site, variable.point, after));
    }
    if updates.is_empty() {
        return None;
    }
    // Keep deterministic row assembly tied to the same sites used for updates.
    let _updated_sites = delta_by_site.len();
    let current_margin = active
        .iter()
        .map(|constraint| constraint.signed_margin_deg)
        .min_by(f64::total_cmp)?;
    Some(ActiveTrustStep {
        updates,
        predicted_margin_delta: linearized_slack(&rows, &delta) - current_margin,
    })
}

pub fn max_min_trust_step_evidence(
    mesh: &MeshState,
    patch: &ElasticPatch,
    trust_radius: f64,
) -> Option<MaxMinKktEvidence> {
    let active = active_angle_constraints(mesh, mesh.active_triangle_slots())?;
    let variables = active_trust_variables(mesh, patch)?;
    let rows = active_trust_rows(mesh, &active, &variables, true)?;
    let guards = orientation_guard_rows(mesh, &variables)?;
    solve_linearized_max_min(&rows, &guards, variables.len() * 2, trust_radius)
        .map(|solution| solution.evidence)
}

#[derive(Clone, Debug)]
struct ActiveTrustVariable {
    site: usize,
    point: CartesianPoint,
    basis: [CartesianPoint; 2],
}

fn active_trust_variables(
    mesh: &MeshState,
    patch: &ElasticPatch,
) -> Option<Vec<ActiveTrustVariable>> {
    patch
        .movable_compact_vertices
        .iter()
        .copied()
        .map(|site| {
            Some(ActiveTrustVariable {
                site,
                point: mesh.vertices()[site],
                basis: tangent_basis(mesh.vertices()[site])?,
            })
        })
        .collect()
}

fn active_trust_rows(
    mesh: &MeshState,
    active: &[AngleConstraintKey],
    variables: &[ActiveTrustVariable],
    retain_fixed_constraints: bool,
) -> Option<Vec<ActiveTrustRow>> {
    let variable_slots = variables
        .iter()
        .enumerate()
        .map(|(index, variable)| (variable.site, index))
        .collect::<BTreeMap<_, _>>();
    let mut rows = Vec::new();
    for constraint in active {
        let mut coefficients = Vec::new();
        for (site, gradient) in constraint_margin_gradient(mesh, constraint).ok()? {
            let Some(&variable_index) = variable_slots.get(&site) else {
                continue;
            };
            let variable = &variables[variable_index];
            coefficients.push((variable_index * 2, dot(gradient, variable.basis[0])));
            coefficients.push((variable_index * 2 + 1, dot(gradient, variable.basis[1])));
        }
        if retain_fixed_constraints || coefficients.iter().any(|&(_, value)| value.abs() > 1.0e-14)
        {
            rows.push(ActiveTrustRow {
                coefficients,
                constraint: constraint.clone(),
            });
        }
    }
    (!rows.is_empty()).then_some(rows)
}

fn orientation_guard_rows(
    mesh: &MeshState,
    variables: &[ActiveTrustVariable],
) -> Option<Vec<OrientationGuardRow>> {
    const MINIMUM_ORIENTATION: f64 = 1.0e-12;
    const GUARDED_ORIENTATION: f64 = 1.0e-4;
    let variable_slots = variables
        .iter()
        .enumerate()
        .map(|(index, variable)| (variable.site, index))
        .collect::<BTreeMap<_, _>>();
    let mut guards = Vec::new();
    for face in mesh.active_triangle_slots() {
        let [a, b, c] = mesh.triangles()[face];
        let [Some(pa), Some(pb), Some(pc)] =
            [a, b, c].map(|site| normalized_point(mesh.vertices()[site]))
        else {
            return None;
        };
        let current = dot(pa, cross(pb, pc));
        if current > GUARDED_ORIENTATION {
            continue;
        }
        let derivatives = [(a, cross(pb, pc)), (b, cross(pc, pa)), (c, cross(pa, pb))];
        let mut coefficients = Vec::new();
        for (site, derivative) in derivatives {
            let Some(&variable) = variable_slots.get(&site) else {
                continue;
            };
            coefficients.push((variable * 2, dot(derivative, variables[variable].basis[0])));
            coefficients.push((
                variable * 2 + 1,
                dot(derivative, variables[variable].basis[1]),
            ));
        }
        guards.push(OrientationGuardRow {
            current,
            minimum: MINIMUM_ORIENTATION,
            coefficients,
        });
    }
    Some(guards)
}

fn solve_damped_normal_equations(
    rows: &[ActiveTrustRow],
    columns: usize,
    lambda: f64,
) -> Option<Vec<f64>> {
    if columns == 0 || rows.is_empty() || lambda <= 0.0 || !lambda.is_finite() {
        return None;
    }
    let mut rhs = vec![0.0; columns];
    for row in rows {
        let residual = row.constraint.signed_margin_deg.min(0.0);
        let weight = 1.0 + (-row.constraint.signed_margin_deg).clamp(0.0, 100.0);
        for &(column, value) in &row.coefficients {
            rhs[column] -= weight * value * residual;
        }
    }
    conjugate_gradient_normal(rows, &rhs, lambda, columns)
}

fn conjugate_gradient_normal(
    rows: &[ActiveTrustRow],
    rhs: &[f64],
    lambda: f64,
    columns: usize,
) -> Option<Vec<f64>> {
    let mut x = vec![0.0; columns];
    let mut residual = rhs.to_vec();
    let mut direction = residual.clone();
    let mut norm_squared = dot_slice(&residual, &residual);
    if !norm_squared.is_finite() {
        return None;
    }
    if norm_squared.sqrt() <= 1.0e-14 {
        return Some(x);
    }
    for _ in 0..(columns * 4).max(16) {
        let applied = apply_damped_normal(rows, &direction, lambda, columns);
        let denominator = dot_slice(&direction, &applied);
        if denominator <= 1.0e-30 || !denominator.is_finite() {
            return None;
        }
        let alpha = norm_squared / denominator;
        for column in 0..columns {
            x[column] += alpha * direction[column];
            residual[column] -= alpha * applied[column];
        }
        let next_norm_squared = dot_slice(&residual, &residual);
        if !next_norm_squared.is_finite() {
            return None;
        }
        if next_norm_squared.sqrt() <= 1.0e-10 * rhs.len().max(1) as f64 {
            break;
        }
        let beta = next_norm_squared / norm_squared;
        for column in 0..columns {
            direction[column] = residual[column] + beta * direction[column];
        }
        norm_squared = next_norm_squared;
    }
    Some(x)
}

fn apply_damped_normal(
    rows: &[ActiveTrustRow],
    vector: &[f64],
    lambda: f64,
    columns: usize,
) -> Vec<f64> {
    let mut result = vector
        .iter()
        .map(|value| lambda * value)
        .collect::<Vec<_>>();
    result.resize(columns, 0.0);
    for row in rows {
        let weight = 1.0 + (-row.constraint.signed_margin_deg).clamp(0.0, 100.0);
        let product = dot_sparse(&row.coefficients, vector);
        for &(column, value) in &row.coefficients {
            result[column] += weight * value * product;
        }
    }
    result
}

fn solve_linearized_max_min(
    rows: &[ActiveTrustRow],
    guards: &[OrientationGuardRow],
    columns: usize,
    trust_radius: f64,
) -> Option<LinearizedMaxMinSolution> {
    const BISECTION_STEPS: usize = 32;
    const MAX_PROJECTION_SWEEPS: usize = 96;
    const REGULARIZATION: f64 = 1.0e-3;
    const FEASIBILITY_TOLERANCE: f64 = 1.0e-9;
    if columns == 0 || rows.is_empty() || !trust_radius.is_finite() || trust_radius <= 0.0 {
        return None;
    }
    let current_slack = rows
        .iter()
        .map(|row| row.constraint.signed_margin_deg)
        .min_by(f64::total_cmp)?;
    let linearized_upper_bound = rows
        .iter()
        .map(|row| {
            row.constraint.signed_margin_deg
                + row
                    .coefficients
                    .chunks(2)
                    .map(|pair| {
                        let first = pair[0].1;
                        let second = pair.get(1).map_or(0.0, |value| value.1);
                        trust_radius * first.hypot(second)
                    })
                    .sum::<f64>()
        })
        .min_by(f64::total_cmp)?;
    if !linearized_upper_bound.is_finite() {
        return None;
    }

    let mut lower = current_slack;
    let mut upper = linearized_upper_bound.max(lower);
    let mut best = vec![0.0; columns];
    let mut total_sweeps = 0;
    for _ in 0..BISECTION_STEPS {
        let target = 0.5 * (lower + upper);
        let Some((candidate, sweeps)) = project_to_linearized_slack(
            rows,
            guards,
            target,
            &best,
            trust_radius,
            MAX_PROJECTION_SWEEPS,
            FEASIBILITY_TOLERANCE,
        ) else {
            upper = target;
            continue;
        };
        total_sweeps += sweeps;
        let candidate_slack = linearized_slack(rows, &candidate);
        let candidate_objective =
            candidate_slack - 0.5 * REGULARIZATION * dot_slice(&candidate, &candidate);
        let best_objective =
            linearized_slack(rows, &best) - 0.5 * REGULARIZATION * dot_slice(&best, &best);
        if candidate_objective >= best_objective {
            best = candidate;
        }
        lower = target.min(candidate_slack);
    }

    let achieved_slack = linearized_slack(rows, &best);
    let projected_stationarity_norm =
        projected_stationarity_norm(rows, guards, &best, trust_radius, REGULARIZATION);
    let active_constraints = rows
        .iter()
        .filter(|row| {
            row.constraint.signed_margin_deg + dot_sparse(&row.coefficients, &best)
                <= achieved_slack + 1.0e-7
        })
        .count();
    let outcome = if achieved_slack > current_slack + 1.0e-10 {
        MaxMinTrustOutcomeKind::Step
    } else if projected_stationarity_norm <= 1.0e-8 {
        MaxMinTrustOutcomeKind::FirstOrderStationary
    } else {
        MaxMinTrustOutcomeKind::ContinuousIncomplete
    };
    Some(LinearizedMaxMinSolution {
        evidence: MaxMinKktEvidence {
            outcome,
            active_constraints,
            orientation_guards: guards.len(),
            projection_sweeps: total_sweeps,
            current_slack_deg: current_slack,
            achieved_slack_deg: achieved_slack,
            linearized_upper_bound_deg: linearized_upper_bound,
            regularized_objective: achieved_slack - 0.5 * REGULARIZATION * dot_slice(&best, &best),
            projected_stationarity_norm,
        },
        delta: best,
    })
}

fn project_to_linearized_slack(
    rows: &[ActiveTrustRow],
    guards: &[OrientationGuardRow],
    target: f64,
    seed: &[f64],
    trust_radius: f64,
    maximum_sweeps: usize,
    tolerance: f64,
) -> Option<(Vec<f64>, usize)> {
    let mut delta = seed.to_vec();
    for sweep in 1..=maximum_sweeps {
        for row in rows {
            project_halfspace(
                &mut delta,
                &row.coefficients,
                target - row.constraint.signed_margin_deg,
            )?;
            clamp_trust_per_vertex(&mut delta, trust_radius);
        }
        for guard in guards {
            project_halfspace(
                &mut delta,
                &guard.coefficients,
                guard.minimum - guard.current,
            )?;
            clamp_trust_per_vertex(&mut delta, trust_radius);
        }
        if maximum_linearized_violation(rows, guards, target, &delta) <= tolerance {
            return Some((delta, sweep));
        }
    }
    None
}

fn project_halfspace(delta: &mut [f64], coefficients: &[(usize, f64)], minimum: f64) -> Option<()> {
    let current = dot_sparse(coefficients, delta);
    if current >= minimum {
        return Some(());
    }
    let norm_squared = coefficients
        .iter()
        .map(|(_, value)| value * value)
        .sum::<f64>();
    if norm_squared <= 1.0e-30 || !norm_squared.is_finite() {
        return None;
    }
    let scale = (minimum - current) / norm_squared;
    for &(column, value) in coefficients {
        delta[column] += scale * value;
    }
    delta.iter().all(|value| value.is_finite()).then_some(())
}

fn maximum_linearized_violation(
    rows: &[ActiveTrustRow],
    guards: &[OrientationGuardRow],
    target: f64,
    delta: &[f64],
) -> f64 {
    let angle = rows
        .iter()
        .map(|row| {
            (target - row.constraint.signed_margin_deg - dot_sparse(&row.coefficients, delta))
                .max(0.0)
        })
        .max_by(f64::total_cmp)
        .unwrap_or(0.0);
    let orientation = guards
        .iter()
        .map(|guard| {
            (guard.minimum - guard.current - dot_sparse(&guard.coefficients, delta)).max(0.0)
        })
        .max_by(f64::total_cmp)
        .unwrap_or(0.0);
    angle.max(orientation)
}

fn linearized_slack(rows: &[ActiveTrustRow], delta: &[f64]) -> f64 {
    rows.iter()
        .map(|row| row.constraint.signed_margin_deg + dot_sparse(&row.coefficients, delta))
        .min_by(f64::total_cmp)
        .unwrap_or(f64::NEG_INFINITY)
}

fn projected_stationarity_norm(
    rows: &[ActiveTrustRow],
    guards: &[OrientationGuardRow],
    delta: &[f64],
    trust_radius: f64,
    regularization: f64,
) -> f64 {
    let slack = linearized_slack(rows, delta);
    let active = rows
        .iter()
        .filter(|row| {
            row.constraint.signed_margin_deg + dot_sparse(&row.coefficients, delta)
                <= slack + 1.0e-7
        })
        .collect::<Vec<_>>();
    if active.is_empty() {
        return f64::INFINITY;
    }
    let mut gradient = delta
        .iter()
        .map(|value| -regularization * value)
        .collect::<Vec<_>>();
    let weight = 1.0 / active.len() as f64;
    for row in active {
        for &(column, value) in &row.coefficients {
            gradient[column] += weight * value;
        }
    }
    let mut projected = delta
        .iter()
        .zip(&gradient)
        .map(|(value, gradient)| value + gradient)
        .collect::<Vec<_>>();
    clamp_trust_per_vertex(&mut projected, trust_radius);
    for guard in guards {
        let _ = project_halfspace(
            &mut projected,
            &guard.coefficients,
            guard.minimum - guard.current,
        );
    }
    projected
        .iter()
        .zip(delta)
        .map(|(left, right)| (left - right) * (left - right))
        .sum::<f64>()
        .sqrt()
}

fn dot_sparse(coefficients: &[(usize, f64)], vector: &[f64]) -> f64 {
    coefficients
        .iter()
        .map(|&(column, value)| value * vector[column])
        .sum()
}

fn dot_slice(left: &[f64], right: &[f64]) -> f64 {
    left.iter().zip(right).map(|(a, b)| a * b).sum()
}

fn clamp_trust_per_vertex(delta: &mut [f64], trust_radius: f64) {
    if !trust_radius.is_finite() || trust_radius <= 0.0 {
        delta.fill(0.0);
        return;
    }
    for chunk in delta.as_chunks_mut::<2>().0 {
        let norm = (chunk[0] * chunk[0] + chunk[1] * chunk[1]).sqrt();
        if norm > trust_radius {
            let scale = trust_radius / norm;
            chunk[0] *= scale;
            chunk[1] *= scale;
        }
    }
}

struct ActiveTrustStepContext<'a> {
    before: &'a MeshState,
    step_plan: &'a ActiveTrustStep,
    patch: &'a ElasticPatch,
    energy_context: &'a EnergyContext,
    guard_faces: &'a BTreeSet<usize>,
    trust_radius: f64,
    maximum_radius: f64,
}

fn apply_active_trust_step(
    mesh: &mut MeshState,
    context: ActiveTrustStepContext<'_>,
) -> TrustUpdate {
    for &(site, _, point) in &context.step_plan.updates {
        mesh.move_vertex(site, point);
    }
    let movement_norm = context
        .step_plan
        .updates
        .iter()
        .map(|&(_, before, after)| arc_length_unit_sphere(before, after).abs())
        .sum::<f64>();
    let accepted = angle_phase_step_is_better(
        context.before.clone(),
        mesh,
        context.patch,
        context.energy_context,
        context.guard_faces,
        movement_norm,
    );
    let ratio = predicted_vs_actual_margin_ratio(
        context.before,
        mesh,
        context.step_plan.predicted_margin_delta,
    )
    .unwrap_or(f64::NEG_INFINITY);
    let trust_update = update_trust_radius(
        context.trust_radius,
        accepted,
        ratio,
        context.maximum_radius,
    );
    if !trust_update.accepted {
        *mesh = context.before.clone();
    }
    trust_update
}

fn predicted_vs_actual_margin_ratio_from_margins(
    before_margin: f64,
    after_margin: f64,
    predicted_margin_delta: f64,
) -> Option<f64> {
    if predicted_margin_delta <= 1.0e-14 || !predicted_margin_delta.is_finite() {
        return None;
    }
    Some((after_margin - before_margin) / predicted_margin_delta)
}

fn predicted_vs_actual_margin_ratio(
    before: &MeshState,
    after: &MeshState,
    predicted_margin_delta: f64,
) -> Option<f64> {
    let before_margin =
        angle_margin_objective(before, before.active_triangle_slots())?.signed_margin_deg;
    let after_margin =
        angle_margin_objective(after, after.active_triangle_slots())?.signed_margin_deg;
    predicted_vs_actual_margin_ratio_from_margins(
        before_margin,
        after_margin,
        predicted_margin_delta,
    )
}

fn update_trust_radius(
    current_radius: f64,
    accepted_by_key: bool,
    ratio: f64,
    maximum_radius: f64,
) -> TrustUpdate {
    if !accepted_by_key || !ratio.is_finite() || ratio < 0.1 {
        return TrustUpdate {
            accepted: false,
            ratio,
            next_radius: current_radius * 0.5,
        };
    }
    let next_radius = if ratio > 0.75 {
        (current_radius * 1.5).min(maximum_radius)
    } else {
        current_radius
    };
    TrustUpdate {
        accepted: true,
        ratio,
        next_radius,
    }
}

fn finite_difference_angle_margin_gradient(
    mesh: &mut MeshState,
    patch: &ElasticPatch,
    initial_step: f64,
) -> Option<Vec<(usize, CartesianPoint)>> {
    let epsilon = finite_difference_step(initial_step);
    let mut gradient = Vec::with_capacity(patch.movable_compact_vertices.len());
    for &site in &patch.movable_compact_vertices {
        let point = mesh.vertices()[site];
        let [first, second] = tangent_basis(point)?;
        // The base loss is only read when one side is undefined: evaluating
        // it lazily drops one of the five energy evaluations per vertex
        // (audit 2026-10-27). The failure semantics are unchanged -- a base
        // that cannot be evaluated still yields no gradient.
        let mut base_loss: Option<f64> = None;
        let mut base_undefined = false;
        let mut derivative = |direction: CartesianPoint| {
            let plus = exponential_map(point, scale_point(direction, epsilon))?;
            let minus = exponential_map(point, scale_point(direction, -epsilon))?;
            mesh.move_vertex(site, plus);
            let plus_loss = angle_margin_loss(mesh);
            mesh.move_vertex(site, minus);
            let minus_loss = angle_margin_loss(mesh);
            mesh.move_vertex(site, point);
            match (plus_loss, minus_loss) {
                (Some(plus), Some(minus)) => Some((plus - minus) / (2.0 * epsilon)),
                (plus_loss, minus_loss) => {
                    if base_undefined {
                        return None;
                    }
                    let base = match base_loss {
                        Some(base) => base,
                        None => match angle_margin_loss(mesh) {
                            Some(base) => {
                                base_loss = Some(base);
                                base
                            }
                            None => {
                                base_undefined = true;
                                return None;
                            }
                        },
                    };
                    match (plus_loss, minus_loss) {
                        (Some(plus), None) => Some((plus - base) / epsilon),
                        (None, Some(minus)) => Some((base - minus) / epsilon),
                        _ => None,
                    }
                }
            }
        };
        let d_first = derivative(first)?;
        let d_second = derivative(second)?;
        gradient.push((
            site,
            add_points(scale_point(first, d_first), scale_point(second, d_second)),
        ));
    }
    Some(gradient)
}

fn finite_difference_gradient(
    mesh: &mut MeshState,
    patch: &ElasticPatch,
    phase: ElasticBlockPhase,
    initial_step: f64,
    context: &EnergyContext,
) -> Option<Vec<(usize, CartesianPoint)>> {
    // ponytail: finite differences keep PR29 auditable; replace with analytic
    // patch derivatives only if transition-local profiling shows this dominates.
    let epsilon = finite_difference_step(initial_step);
    // The angle-feasibility energy is the faces' and edges' alone: each
    // vertex's differences read the moved vertex through a position
    // override and leave the mesh alone, so the vertices run in parallel.
    // Each derivative is the same sum as moving the vertex in the mesh
    // gives, bit for bit; the other phases read the mesh's own Voronoi
    // cells or crossing index and stay serial.
    if matches!(phase, ElasticBlockPhase::AngleFeasibility) {
        let mesh: &MeshState = mesh;
        return patch
            .movable_compact_vertices
            .par_iter()
            .map(|&site| {
                let local = context.derivatives.get(&site)?;
                let point = mesh.vertices()[site];
                let [first, second] = tangent_basis(point)?;
                let energy_at = |moved: CartesianPoint| {
                    face_edge_energy(
                        mesh,
                        |vertex| {
                            if vertex == site {
                                moved
                            } else {
                                mesh.vertices()[vertex]
                            }
                        },
                        patch,
                        phase,
                        context,
                        &local.guard_faces,
                        &local.guard_edges,
                    )
                    .filter(|energy| energy.is_finite())
                };
                // Only a one-sided difference needs the base energy: this
                // drops one of the five evaluations per vertex
                // (audit 2026-10-27) with the same fallback semantics.
                let mut base_energy: Option<f64> = None;
                let mut base_undefined = false;
                let mut derivative = |direction: CartesianPoint| {
                    let plus = exponential_map(point, scale_point(direction, epsilon))?;
                    let minus = exponential_map(point, scale_point(direction, -epsilon))?;
                    match (energy_at(plus), energy_at(minus)) {
                        (Some(plus), Some(minus)) => Some((plus - minus) / (2.0 * epsilon)),
                        (plus_energy, minus_energy) => {
                            if base_undefined {
                                return None;
                            }
                            let base = match base_energy {
                                Some(base) => base,
                                None => match energy_at(point) {
                                    Some(base) => {
                                        base_energy = Some(base);
                                        base
                                    }
                                    None => {
                                        base_undefined = true;
                                        return None;
                                    }
                                },
                            };
                            match (plus_energy, minus_energy) {
                                (Some(plus), None) => Some((plus - base) / epsilon),
                                (None, Some(minus)) => Some((base - minus) / epsilon),
                                _ => None,
                            }
                        }
                    }
                };
                let d_first = derivative(first)?;
                let d_second = derivative(second)?;
                Some((
                    site,
                    add_points(scale_point(first, d_first), scale_point(second, d_second)),
                ))
            })
            .collect();
    }
    let crossing_index = if matches!(phase, ElasticBlockPhase::Untangle) {
        Some(EdgeCrossingIndex::new(mesh, &context.guard_edges)?)
    } else {
        None
    };
    serial_finite_difference_gradient(
        mesh,
        patch,
        phase,
        epsilon,
        context,
        crossing_index.as_ref(),
    )
}

/// The gradient one vertex at a time, each moved in the mesh and back.
fn serial_finite_difference_gradient(
    mesh: &mut MeshState,
    patch: &ElasticPatch,
    phase: ElasticBlockPhase,
    epsilon: f64,
    context: &EnergyContext,
    crossing_index: Option<&EdgeCrossingIndex>,
) -> Option<Vec<(usize, CartesianPoint)>> {
    let mut gradient = Vec::with_capacity(patch.movable_compact_vertices.len());
    for &site in &patch.movable_compact_vertices {
        let local = context.derivatives.get(&site)?;
        let point = mesh.vertices()[site];
        let [first, second] = tangent_basis(point)?;
        let energy_at_current = |mesh: &MeshState| {
            elastic_energy_in(
                mesh,
                patch,
                phase,
                context,
                &local.guard_faces,
                &local.guard_edges,
                &local.guard_seeds,
                &local.dual_pairs,
                crossing_index,
            )
        };
        // Lazy base: only one-sided differences need it (audit 2026-10-27);
        // an undefined base still yields no gradient, as before.
        let mut base_energy: Option<f64> = None;
        let mut base_undefined = false;
        let mut derivative = |direction: CartesianPoint| {
            let plus = exponential_map(point, scale_point(direction, epsilon))?;
            let minus = exponential_map(point, scale_point(direction, -epsilon))?;
            mesh.move_vertex(site, plus);
            let plus_energy = energy_at_current(mesh);
            mesh.move_vertex(site, minus);
            let minus_energy = energy_at_current(mesh);
            mesh.move_vertex(site, point);
            match (plus_energy, minus_energy) {
                (Some(plus), Some(minus)) => Some((plus - minus) / (2.0 * epsilon)),
                (plus_energy, minus_energy) => {
                    if base_undefined {
                        return None;
                    }
                    let base = match base_energy {
                        Some(base) => base,
                        None => match energy_at_current(mesh) {
                            Some(base) => {
                                base_energy = Some(base);
                                base
                            }
                            None => {
                                base_undefined = true;
                                return None;
                            }
                        },
                    };
                    match (plus_energy, minus_energy) {
                        (Some(plus), None) => Some((plus - base) / epsilon),
                        (None, Some(minus)) => Some((base - minus) / epsilon),
                        _ => None,
                    }
                }
            }
        };
        let d_first = derivative(first)?;
        let d_second = derivative(second)?;
        gradient.push((
            site,
            add_points(scale_point(first, d_first), scale_point(second, d_second)),
        ));
    }
    Some(gradient)
}

/// The finite-difference step for a relocation step window: a thousandth of
/// the initial step, at most 1e-5 rad. Relative at every scale: the former
/// floor of 1e-7 rad was 2% of a 29 m edge and steered where the solver went
/// (guide 11.110). Coordinates near 1 round at 1e-16, so even a 30 m step's
/// thousandth (5e-12) moves a point a million roundings.
fn finite_difference_step(initial_step: f64) -> f64 {
    (initial_step * 1.0e-3).min(1.0e-5)
}

/// Pairs of a step and the gradient change it caused, the last few the
/// elastic solve accepted in one phase (guide 11.127).
const CURVATURE_PAIRS: usize = 8;

/// The elastic solve's quasi-Newton (L-BFGS) memory. Steepest descent scaled
/// to its largest gradient crawls on a patch of thousands of vertices: the
/// stiffest few set the step for all, and the coarse levels of the 30 m
/// trials ran out of their 256 iterations again and again. The pairs give an
/// inverse-Hessian estimate whose direction the same backtracking search
/// takes, each vertex still moving at most the initial step. Tangent vectors
/// are compared in space; the steps are small enough that the planes they
/// lie in barely turn.
#[derive(Default)]
struct CurvatureMemory {
    /// (step, gradient change, 1 / their inner product), oldest first.
    pairs: std::collections::VecDeque<(Vec<CartesianPoint>, Vec<CartesianPoint>, f64)>,
    /// The phase, gradient and step of the last accepted step.
    last: Option<(ElasticBlockPhase, Vec<CartesianPoint>, Vec<CartesianPoint>)>,
}

impl CurvatureMemory {
    /// The gradient at the start of an iteration: with the last step it
    /// makes a pair, kept when it curves upward. A new phase is a new
    /// energy, and forgets every pair.
    fn observe(&mut self, phase: ElasticBlockPhase, gradient: &[CartesianPoint]) {
        let Some((last_phase, last_gradient, step)) = self.last.take() else {
            return;
        };
        if last_phase != phase || last_gradient.len() != gradient.len() {
            self.pairs.clear();
            return;
        }
        let change = gradient
            .iter()
            .zip(&last_gradient)
            .map(|(now, before)| subtract_points(*now, *before))
            .collect::<Vec<_>>();
        let product = dot_all(&step, &change);
        if product.is_finite() && product > 0.0 {
            self.pairs.push_back((step, change, 1.0 / product));
            while self.pairs.len() > CURVATURE_PAIRS {
                self.pairs.pop_front();
            }
        }
    }

    /// The direction -H g and its largest vertex length, H the pairs'
    /// inverse-Hessian estimate (the two-loop recursion). None when there is
    /// no pair, or the estimate fails to descend -- which also forgets the
    /// pairs.
    fn direction(&mut self, gradient: &[CartesianPoint]) -> Option<(Vec<CartesianPoint>, f64)> {
        let (newest_step, newest_change, _) = self.pairs.back()?;
        let scale = dot_all(newest_step, newest_change) / dot_all(newest_change, newest_change);
        let mut q = gradient.to_vec();
        let mut alphas = Vec::with_capacity(self.pairs.len());
        for (step, change, rho) in self.pairs.iter().rev() {
            let alpha = rho * dot_all(step, &q);
            for (value, delta) in q.iter_mut().zip(change) {
                *value = subtract_points(*value, scale_point(*delta, alpha));
            }
            alphas.push(alpha);
        }
        let mut r = q
            .into_iter()
            .map(|value| scale_point(value, scale))
            .collect::<Vec<_>>();
        for ((step, change, rho), alpha) in self.pairs.iter().zip(alphas.iter().rev()) {
            let beta = rho * dot_all(change, &r);
            for (value, delta) in r.iter_mut().zip(step) {
                *value = add_points(*value, scale_point(*delta, alpha - beta));
            }
        }
        // -r descends when r . g > 0.
        let descent = dot_all(&r, gradient);
        let norm = r.iter().map(|value| magnitude(*value)).fold(0.0, f64::max);
        if !(scale.is_finite()
            && scale > 0.0
            && descent.is_finite()
            && descent > 0.0
            && norm.is_finite()
            && norm > 0.0)
        {
            self.pairs.clear();
            return None;
        }
        Some((
            r.into_iter()
                .map(|value| scale_point(value, -1.0))
                .collect(),
            norm,
        ))
    }

    fn accepted(
        &mut self,
        phase: ElasticBlockPhase,
        gradient: Vec<CartesianPoint>,
        step: Vec<CartesianPoint>,
    ) {
        self.last = Some((phase, gradient, step));
    }
}

fn dot_all(left: &[CartesianPoint], right: &[CartesianPoint]) -> f64 {
    left.iter().zip(right).map(|(a, b)| dot(*a, *b)).sum()
}

fn synchronous_updates(
    mesh: &MeshState,
    gradient: &[(usize, CartesianPoint)],
    scale: f64,
) -> Option<Vec<(usize, CartesianPoint, CartesianPoint)>> {
    gradient
        .iter()
        .map(|&(site, vector)| {
            exponential_map(mesh.vertices()[site], scale_point(vector, scale))
                .map(|point| (site, mesh.vertices()[site], point))
        })
        .collect()
}

pub(super) fn exponential_map(
    point: CartesianPoint,
    tangent_step: CartesianPoint,
) -> Option<CartesianPoint> {
    let radius = magnitude(point);
    if radius <= 0.0 || !radius.is_finite() {
        return None;
    }
    let unit = scale_point(point, 1.0 / radius);
    let tangent_step = add_points(tangent_step, scale_point(unit, -dot(unit, tangent_step)));
    let length = magnitude(tangent_step);
    if !length.is_finite() {
        return None;
    }
    if length == 0.0 {
        return Some(point);
    }
    let direction = scale_point(tangent_step, 1.0 / length);
    Some(scale_point(
        add_points(
            scale_point(unit, length.cos()),
            scale_point(direction, length.sin()),
        ),
        radius,
    ))
}

pub(super) fn tangent_basis(point: CartesianPoint) -> Option<[CartesianPoint; 2]> {
    let unit = normalized_point(point)?;
    let axis = if unit.z.abs() < 0.8 {
        CartesianPoint::new(0.0, 0.0, 1.0)
    } else {
        CartesianPoint::new(1.0, 0.0, 0.0)
    };
    let first = normalized_point(cross(unit, axis))?;
    let second = normalized_point(cross(unit, first))?;
    Some([first, second])
}

pub(super) fn normalized_point(point: CartesianPoint) -> Option<CartesianPoint> {
    let length = magnitude(point);
    (length > 0.0 && length.is_finite()).then(|| scale_point(point, 1.0 / length))
}

pub(super) fn dot(left: CartesianPoint, right: CartesianPoint) -> f64 {
    left.x * right.x + left.y * right.y + left.z * right.z
}

pub(super) fn scale_point(point: CartesianPoint, scale: f64) -> CartesianPoint {
    CartesianPoint::new(point.x * scale, point.y * scale, point.z * scale)
}

pub(super) fn add_points(left: CartesianPoint, right: CartesianPoint) -> CartesianPoint {
    CartesianPoint::new(left.x + right.x, left.y + right.y, left.z + right.z)
}

fn subtract_points(left: CartesianPoint, right: CartesianPoint) -> CartesianPoint {
    CartesianPoint::new(left.x - right.x, left.y - right.y, left.z - right.z)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        coarsen::{
            n6_legacy_mixed_fixture_with_source_levels, solve_full_polygon_merge,
            FullPolygonMergeLimits, FullPolygonMergeOutcome,
        },
        mother_grid::MotherGrid,
    };

    #[test]
    fn w3_trace_scales_split_two_to_one_change_evenly() {
        let scales = (0..=3)
            .map(|trace| w3_trace_scale(1.0, trace))
            .collect::<Vec<_>>();
        let ratio = 2.0f64.powf(-1.0 / 3.0);
        assert!((scales[3] - 0.5).abs() <= 1.0e-15);
        assert!(scales
            .windows(2)
            .all(|pair| (pair[1] / pair[0] - ratio).abs() <= 1.0e-15));
    }

    fn single_movable_patch() -> (MeshState, ElasticPatch, BTreeSet<usize>, EnergyContext) {
        let grid = MotherGrid::generate(4).unwrap();
        let face = grid.mesh.active_triangle_slots().next().unwrap();
        let site = grid.mesh.triangles()[face][0];
        let guard_faces = grid
            .mesh
            .active_triangle_slots()
            .filter(|&face| grid.mesh.triangles()[face].contains(&site))
            .collect::<Vec<_>>();
        let fixed = guard_faces
            .iter()
            .flat_map(|&face| grid.mesh.triangles()[face])
            .filter(|&candidate| candidate != site)
            .collect::<BTreeSet<_>>();
        let patch = ElasticPatch {
            domain_id: GeometryDomainId::CurrentAnnulus,
            topology: TransitionTopologyCandidate {
                component_id: 48,
                topology_id: 1,
                core_parents: Vec::new(),
                custom_transition_triangles: BTreeMap::new(),
                source_triangles: guard_faces
                    .iter()
                    .map(|&face| grid.mesh.triangles()[face])
                    .collect(),
                source_active_vertices: std::iter::once(site)
                    .chain(fixed.iter().copied())
                    .collect(),
                source_degree_forecast: BTreeMap::new(),
            },
            reference_positions: grid.mesh.vertices().to_vec(),
            fixed_compact_vertices: fixed.into_iter().collect(),
            movable_compact_vertices: vec![site],
            guard_faces: guard_faces.clone(),
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        };
        let guard_set = guard_faces.iter().copied().collect::<BTreeSet<_>>();
        let context = EnergyContext::new(&grid.mesh, &patch, AngleContractId::default()).unwrap();
        (grid.mesh, patch, guard_set, context)
    }

    #[test]
    fn an_open_region_repairs_its_interior_and_keeps_its_edge_fixed() {
        let sphere = MotherGrid::generate(4).unwrap();
        let first = sphere.mesh.active_triangle_slots().next().unwrap();
        let centre = sphere.mesh.triangles()[first][0];
        let faces = sphere
            .mesh
            .triangle_fan_from(centre, first)
            .unwrap()
            .into_iter()
            .map(|face| sphere.triangle_addresses[face].unwrap())
            .collect::<Vec<_>>();
        let grid = MotherGrid::generate_faces(4, faces).unwrap();
        let scope = GeometryScope {
            edge_sites: grid.region.as_ref().unwrap().outer_boundary().clone(),
            euler: 1,
        };
        let centre = grid
            .mesh
            .active_vertex_slots()
            .find(|site| !scope.edge_sites.contains(site))
            .unwrap();
        let guard_faces = grid.mesh.active_triangle_slots().collect::<Vec<_>>();
        let guard = guard_faces.iter().copied().collect::<BTreeSet<_>>();
        let certificate = Certificate::internal_for(AngleContractId::DomainQuality38To82V1);
        certificate
            .verify_geometry_within(&grid.mesh, &scope.edge_sites, scope.euler)
            .unwrap();
        let patch = ElasticPatch {
            domain_id: GeometryDomainId::CurrentAnnulus,
            topology: TransitionTopologyCandidate {
                component_id: 49,
                topology_id: 0,
                core_parents: Vec::new(),
                custom_transition_triangles: BTreeMap::new(),
                source_triangles: guard_faces
                    .iter()
                    .map(|&face| grid.mesh.triangles()[face])
                    .collect(),
                source_active_vertices: grid.mesh.active_vertex_slots().collect(),
                source_degree_forecast: BTreeMap::new(),
            },
            reference_positions: grid.mesh.vertices().to_vec(),
            fixed_compact_vertices: scope.edge_sites.iter().copied().collect(),
            movable_compact_vertices: vec![centre],
            guard_faces,
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        };
        assert!(patch
            .fixed_compact_vertices
            .iter()
            .all(|site| scope.edge_sites.contains(site)));
        let context = EnergyContext::new_scoped(
            &grid.mesh,
            &patch,
            AngleContractId::DomainQuality38To82V1,
            Some(&scope),
        )
        .unwrap();
        assert_eq!(context.guard_seeds.len(), 1);
        assert_eq!(context.guard_seeds[0].0, centre);
        assert!(context.degrees_pass);
        assert!(
            dual_energy(&grid.mesh, &context, true)
                .unwrap()
                .hard_feasible
        );
        let slots = (0..grid.mesh.vertices().len())
            .map(|site| grid.mesh.is_vertex_live(site).then_some(site))
            .collect();
        let mut source = HierarchyLeafMesh {
            mesh: grid.mesh,
            triangle_addresses: grid.triangle_addresses,
            source_vertex_slots: slots,
        };
        let neighbour = patch.fixed_compact_vertices[0];
        let shifted = normalized_point(add_points(
            scale_point(source.mesh.vertices()[centre], 0.6),
            scale_point(source.mesh.vertices()[neighbour], 0.4),
        ))
        .unwrap();
        source.mesh.move_vertex(centre, shifted);
        assert!(all_faces_positive(&source.mesh, &guard));
        let phase = energy_phase(&certificate, &source.mesh, &guard, &context);
        assert_eq!(phase, ElasticBlockPhase::AngleFeasibility);
        let (step, _) = relocation_step_window(&source.mesh, &guard).unwrap();
        assert_eq!(
            finite_difference_gradient(&mut source.mesh.clone(), &patch, phase, step, &context)
                .unwrap(),
            full_finite_difference_gradient(
                &mut source.mesh.clone(),
                &patch,
                phase,
                step,
                &context
            )
            .unwrap()
        );
        assert!(matches!(
            certificate.verify_geometry_within(&source.mesh, &scope.edge_sites, scope.euler),
            Err(CertificateError::AngleOutOfRange { .. })
                | Err(CertificateError::CriterionNotCertifiable(_))
        ));
        let outcome = solve_elastic_patch_scoped(
            &source,
            patch.clone(),
            ElasticBlockLimits {
                elastic_iterations: 1_024,
            },
            AngleContractId::DomainQuality38To82V1,
            Some(&scope),
            Some(&guard),
            false,
            &QualityThresholds::default(),
        );
        let ElasticBlockOutcome::Certified(trial) = outcome else {
            panic!("an open region must repair its interior: {outcome:?}");
        };
        assert!(trial.report.elastic_iterations > 0);
        assert!(trial.report.moved_compact_vertices.contains(&centre));
        certificate
            .verify_geometry_within(&trial.mesh.mesh, &scope.edge_sites, scope.euler)
            .unwrap();
        for &site in &scope.edge_sites {
            assert_eq!(
                trial.mesh.mesh.vertices()[site],
                source.mesh.vertices()[site]
            );
        }
        let mut incomplete_scope = scope;
        incomplete_scope.edge_sites.remove(&neighbour);
        assert!(matches!(
            solve_elastic_patch_scoped(
                &source,
                patch,
                ElasticBlockLimits {
                    elastic_iterations: 1_024,
                },
                AngleContractId::DomainQuality38To82V1,
                Some(&incomplete_scope),
                Some(&guard),
                false,
                &QualityThresholds::default(),
            ),
            ElasticBlockOutcome::InvalidPatch { .. }
        ));
    }

    #[test]
    fn open_region_dual_pairs_keep_internal_edges_between_boundary_sites() {
        let base = MotherGrid::generate(2).unwrap();
        let parent = *base.triangle_addresses.iter().flatten().next().unwrap();
        let grid = MotherGrid::generate_faces(
            4,
            crate::mother_grid::region::descendant_faces([parent], 4).unwrap(),
        )
        .unwrap();
        let edge = grid.region.as_ref().unwrap().outer_boundary();
        let faces = grid.mesh.active_triangle_slots().collect::<Vec<_>>();
        assert!(faces.iter().all(|&face| grid.mesh.triangles()[face]
            .iter()
            .all(|site| edge.contains(site))));
        assert_eq!(
            collect_dual_pairs(&grid.mesh, &faces, edge).unwrap().len(),
            3
        );
        assert!(collect_dual_pairs(&grid.mesh, &faces, &BTreeSet::new()).is_err());
    }

    #[test]
    fn prepared_reference_edges_preserve_energy_and_local_gradient() {
        let (mesh, base, _, base_context) = single_movable_patch();
        for mode in [
            ElasticTargetMode::TrialReference,
            ElasticTargetMode::HierarchyEdgeAreaDegree,
        ] {
            for case in 0..4 {
                let mut patch = base.clone();
                patch.target_mode = mode;
                let edge = base_context.guard_edges[0];
                if case == 1 || case == 2 {
                    patch
                        .target_field
                        .target_edge_lengths
                        .insert(edge, if case == 2 { f64::NAN } else { 0.25 });
                }
                if case == 3 {
                    patch.reference_positions[edge.0] = patch.reference_positions[edge.1];
                }
                let mut prepared = patch.clone();
                for &(a, b) in &base_context.guard_edges {
                    prepared
                        .target_field
                        .target_edge_lengths
                        .entry((a, b))
                        .or_insert_with(|| {
                            arc_length_unit_sphere(
                                patch.reference_positions[a],
                                patch.reference_positions[b],
                            )
                        });
                }
                let context =
                    EnergyContext::new(&mesh, &patch, AngleContractId::default()).unwrap();
                let prepared_context =
                    EnergyContext::new(&mesh, &prepared, AngleContractId::default()).unwrap();
                let mut moved = mesh.clone();
                let site = patch.movable_compact_vertices[0];
                let point = exponential_map(
                    mesh.vertices()[site],
                    scale_point(tangent_basis(mesh.vertices()[site]).unwrap()[0], 0.001),
                )
                .unwrap();
                moved.move_vertex(site, point);
                for phase in [
                    ElasticBlockPhase::Untangle,
                    ElasticBlockPhase::AngleFeasibility,
                    ElasticBlockPhase::DelaunayVoronoiFeasibility,
                    ElasticBlockPhase::Interior,
                ] {
                    let expected = elastic_energy(&moved, &prepared, phase, &prepared_context);
                    assert_eq!(elastic_energy(&moved, &patch, phase, &context), expected);
                    if case >= 2 {
                        assert!(expected.is_none());
                    } else if matches!(phase, ElasticBlockPhase::AngleFeasibility) {
                        assert!(expected.is_some());
                    }
                    let expected_gradient = finite_difference_gradient(
                        &mut moved.clone(),
                        &prepared,
                        phase,
                        0.01,
                        &prepared_context,
                    );
                    let mut trial = moved.clone();
                    assert_eq!(
                        finite_difference_gradient(&mut trial, &patch, phase, 0.01, &context),
                        expected_gradient
                    );
                    assert_eq!(trial, moved);
                }
            }
        }
    }

    #[test]
    fn prepared_target_angles_preserve_energy_and_local_gradient() {
        let (mesh, base, _, base_context) = single_movable_patch();
        let degrees = vertex_degrees(&mesh);
        let site = base.movable_compact_vertices[0];
        for mode in [
            ElasticTargetMode::TrialReference,
            ElasticTargetMode::HierarchyEdgeAreaDegree,
        ] {
            for target in [
                None,
                Some(0.75),
                Some(-0.0),
                Some(f64::INFINITY),
                Some(f64::NEG_INFINITY),
                Some(f64::from_bits(0x7ff8_0000_0000_0123)),
            ] {
                let mut patch = base.clone();
                patch.target_mode = mode;
                if let Some(target) = target {
                    patch.target_field.target_angles.insert(site, target);
                }
                let mut prepared = patch.clone();
                for &(vertex, _) in &base_context.guard_seeds {
                    prepared
                        .target_field
                        .target_angles
                        .entry(vertex)
                        .or_insert(std::f64::consts::TAU / degrees[vertex] as f64);
                }
                let context =
                    EnergyContext::new(&mesh, &patch, AngleContractId::default()).unwrap();
                let prepared_context =
                    EnergyContext::new(&mesh, &prepared, AngleContractId::default()).unwrap();
                for &(vertex, _) in &base_context.guard_seeds {
                    assert_eq!(
                        context.target_angles[&vertex].to_bits(),
                        prepared.target_field.target_angles[&vertex].to_bits()
                    );
                }
                let mut moved = mesh.clone();
                moved.move_vertex(
                    site,
                    exponential_map(
                        mesh.vertices()[site],
                        scale_point(tangent_basis(mesh.vertices()[site]).unwrap()[0], 0.001),
                    )
                    .unwrap(),
                );
                for phase in [
                    ElasticBlockPhase::Untangle,
                    ElasticBlockPhase::AngleFeasibility,
                    ElasticBlockPhase::DelaunayVoronoiFeasibility,
                    ElasticBlockPhase::Interior,
                ] {
                    let expected = elastic_energy(&moved, &prepared, phase, &prepared_context);
                    assert_eq!(elastic_energy(&moved, &patch, phase, &context), expected);
                    if matches!(phase, ElasticBlockPhase::AngleFeasibility) {
                        assert_eq!(
                            expected.is_none(),
                            mode.uses_hierarchy_area_degree()
                                && target.is_some_and(|value| !value.is_finite())
                        );
                    }
                    let expected_gradient = finite_difference_gradient(
                        &mut moved.clone(),
                        &prepared,
                        phase,
                        0.01,
                        &prepared_context,
                    );
                    let mut trial = moved.clone();
                    assert_eq!(
                        finite_difference_gradient(&mut trial, &patch, phase, 0.01, &context),
                        expected_gradient
                    );
                    assert_eq!(trial, moved);
                }
            }
        }
    }

    #[test]
    fn energy_context_matches_full_reference_without_global_rebuild() {
        let (mesh, patch, _, context) = single_movable_patch();
        let reference =
            MeshState::from_parts(patch.reference_positions.clone(), mesh.triangles().to_vec())
                .unwrap();
        let all_degrees = vertex_degrees(&mesh);
        for &(site, seed) in &context.guard_seeds {
            assert_eq!(
                context.target_angles[&site],
                std::f64::consts::TAU / all_degrees[site] as f64
            );
            assert_eq!(
                context.reference_dual_areas[&site],
                reference
                    .voronoi_cell_from(site, seed)
                    .unwrap()
                    .area_on_unit_sphere()
            );
        }
        for &site in &patch.movable_compact_vertices {
            let local = &context.derivatives[&site];
            assert_eq!(
                local.guard_faces,
                context
                    .guard_faces
                    .iter()
                    .copied()
                    .filter(|&face| mesh.triangles()[face].contains(&site))
                    .collect::<Vec<_>>()
            );
            assert_eq!(
                local.guard_edges,
                context
                    .guard_edges
                    .iter()
                    .copied()
                    .filter(|&(left, right)| left == site || right == site)
                    .collect::<Vec<_>>()
            );
            let affected = local
                .guard_faces
                .iter()
                .flat_map(|&face| mesh.triangles()[face])
                .collect::<BTreeSet<_>>();
            assert_eq!(
                local.guard_seeds,
                context
                    .guard_seeds
                    .iter()
                    .copied()
                    .filter(|(candidate, _)| affected.contains(candidate))
                    .collect::<Vec<_>>()
            );
            assert_eq!(
                local
                    .dual_pairs
                    .iter()
                    .map(|pair| (pair.face, pair.opposite))
                    .collect::<Vec<_>>(),
                context
                    .dual_pairs
                    .iter()
                    .filter(|pair| {
                        pair.opposite == site || mesh.triangles()[pair.face].contains(&site)
                    })
                    .map(|pair| (pair.face, pair.opposite))
                    .collect::<Vec<_>>()
            );
        }
    }

    #[test]
    fn dual9_matches_finite_difference() {
        let grid = MotherGrid::generate(4).unwrap();
        let face = grid.mesh.active_triangle_slots().next().unwrap();
        let corner = 0;
        let triangle = grid.mesh.triangles()[face];
        let gradient = local_angle_gradient(&grid.mesh, face, corner).unwrap();
        let site = triangle[corner];
        let direction = tangent_basis(grid.mesh.vertices()[site]).unwrap()[0];
        let epsilon = 1.0e-6;
        let mut plus = grid.mesh.clone();
        plus.move_vertex(
            site,
            exponential_map(grid.mesh.vertices()[site], scale_point(direction, epsilon)).unwrap(),
        );
        let mut minus = grid.mesh.clone();
        minus.move_vertex(
            site,
            exponential_map(grid.mesh.vertices()[site], scale_point(direction, -epsilon)).unwrap(),
        );
        let plus_angle = corner_angle_degrees(&plus, triangle, corner).unwrap();
        let minus_angle = corner_angle_degrees(&minus, triangle, corner).unwrap();
        let finite_difference = (plus_angle - minus_angle) / (2.0 * epsilon);
        let dual = dot(gradient.derivative[0], direction);
        assert!((dual - finite_difference).abs() < 1.0e-4);
    }

    #[test]
    fn tangent_projection_is_orthogonal_to_position() {
        let grid = MotherGrid::generate(4).unwrap();
        let face = grid.mesh.active_triangle_slots().next().unwrap();
        let gradient = local_angle_gradient(&grid.mesh, face, 0).unwrap();
        let triangle = grid.mesh.triangles()[face];
        for (offset, derivative) in gradient.derivative.iter().enumerate() {
            let position = normalized_point(grid.mesh.vertices()[triangle[offset]]).unwrap();
            assert!(dot(position, *derivative).abs() < 1.0e-10);
        }
    }

    #[test]
    fn exp_update_stays_on_unit_sphere() {
        let grid = MotherGrid::generate(4).unwrap();
        let site = grid.mesh.active_triangle_slots().next().unwrap();
        let point = grid.mesh.vertices()[grid.mesh.triangles()[site][0]];
        let step = scale_point(tangent_basis(point).unwrap()[0], 0.123);
        let updated = exponential_map(point, step).unwrap();
        assert!((magnitude(updated) - magnitude(point)).abs() < 1.0e-12);
    }

    #[test]
    fn near_degenerate_gradient_is_typed_undefined() {
        let mut grid = MotherGrid::generate(4).unwrap();
        let face = grid.mesh.active_triangle_slots().next().unwrap();
        let triangle = grid.mesh.triangles()[face];
        grid.mesh
            .move_vertex(triangle[1], grid.mesh.vertices()[triangle[0]]);
        assert_eq!(
            local_angle_gradient(&grid.mesh, face, 0),
            Err(LocalGradientStatus::UndefinedNearDegenerate)
        );
    }

    #[test]
    fn predicted_vs_actual_margin_ratio_uses_actual_over_predicted_margin() {
        let ratio = predicted_vs_actual_margin_ratio_from_margins(-8.0, -6.0, 4.0);
        assert_eq!(ratio, Some(0.5));
    }

    #[test]
    fn active_set_keeps_all_violations_and_nearest_64_nonviolations() {
        let mut constraints = Vec::new();
        for face in 0..70 {
            constraints.push(AngleConstraintKey {
                face,
                corner: 0,
                angle_deg: 35.0,
                signed_margin_deg: -((face + 1) as f64),
            });
        }
        for face in 1000..1100 {
            constraints.push(AngleConstraintKey {
                face,
                corner: 1,
                angle_deg: 40.2 + (face - 999) as f64 * 0.001,
                signed_margin_deg: (face - 999) as f64 * 0.001,
            });
        }
        let active = select_active_constraints(constraints).unwrap();
        assert_eq!(
            active.iter().filter(|c| c.signed_margin_deg < 0.0).count(),
            70
        );
        let nonviolating = active
            .iter()
            .filter(|c| c.signed_margin_deg >= 0.0)
            .map(|c| c.face)
            .collect::<Vec<_>>();
        assert_eq!(nonviolating.len(), 64);
        assert_eq!(nonviolating[0], 1000);
        assert_eq!(nonviolating[63], 1063);
    }

    #[test]
    fn max_min_step_improves_worst_margin() {
        let rows = vec![
            ActiveTrustRow {
                coefficients: vec![(0, 1.0), (1, 1.0)],
                constraint: AngleConstraintKey {
                    face: 0,
                    corner: 0,
                    angle_deg: 39.2,
                    signed_margin_deg: -1.0,
                },
            },
            ActiveTrustRow {
                coefficients: vec![(0, 1.0), (1, -1.0)],
                constraint: AngleConstraintKey {
                    face: 1,
                    corner: 0,
                    angle_deg: 38.2,
                    signed_margin_deg: -2.0,
                },
            },
        ];
        let solved = solve_linearized_max_min(&rows, &[], 2, 2.0).unwrap();
        assert!(solved.evidence.achieved_slack_deg > -1.0);
        assert_eq!(solved.evidence.outcome, MaxMinTrustOutcomeKind::Step);
    }

    #[test]
    fn least_squares_can_worsen_worst_margin_fixture() {
        let least_squares_delta: f64 = (1.0 - 90.0) / 10_001.0;
        let before = -1.0_f64.min(-0.9);
        let after = (-1.0 + least_squares_delta).min(-0.9 - 100.0 * least_squares_delta);
        assert!(after < before);
    }

    #[test]
    fn orientation_guard_rejects_bad_step() {
        let rows = vec![ActiveTrustRow {
            coefficients: vec![(0, 1.0), (1, 0.0)],
            constraint: AngleConstraintKey {
                face: 0,
                corner: 0,
                angle_deg: 39.2,
                signed_margin_deg: -1.0,
            },
        }];
        let guards = vec![OrientationGuardRow {
            current: 0.1,
            minimum: 0.01,
            coefficients: vec![(0, -1.0)],
        }];
        let solved = solve_linearized_max_min(&rows, &guards, 2, 1.0).unwrap();
        assert!(solved.delta[0] <= 0.09 + 1.0e-9);
        assert!(
            guards[0].current + dot_sparse(&guards[0].coefficients, &solved.delta) >= 0.01 - 1.0e-9
        );
    }

    #[test]
    fn kkt_stationary_is_not_global_nogo() {
        let rows = vec![ActiveTrustRow {
            coefficients: vec![(0, 0.0), (1, 0.0)],
            constraint: AngleConstraintKey {
                face: 0,
                corner: 0,
                angle_deg: 39.2,
                signed_margin_deg: -1.0,
            },
        }];
        let solved = solve_linearized_max_min(&rows, &[], 2, 1.0).unwrap();
        assert_eq!(
            solved.evidence.outcome,
            MaxMinTrustOutcomeKind::FirstOrderStationary
        );
        assert!(solved.evidence.achieved_slack_deg < 0.0);
    }

    #[test]
    fn active_trust_rejected_step_rolls_back_mesh() {
        let (mesh, patch, guard_faces, context) = single_movable_patch();
        let site = patch.movable_compact_vertices[0];
        let before_vertices = mesh.vertices().to_vec();
        let bad_point = mesh.vertices()[patch.fixed_compact_vertices[0]];
        let step = ActiveTrustStep {
            updates: vec![(site, mesh.vertices()[site], bad_point)],
            predicted_margin_delta: 1.0,
        };
        let mut candidate = mesh.clone();
        let update = apply_active_trust_step(
            &mut candidate,
            ActiveTrustStepContext {
                before: &mesh,
                step_plan: &step,
                patch: &patch,
                energy_context: &context,
                guard_faces: &guard_faces,
                trust_radius: 0.1,
                maximum_radius: 1.0,
            },
        );
        assert!(!update.accepted);
        assert_eq!(candidate.vertices(), before_vertices.as_slice());
    }

    #[test]
    fn orientation_regression_rejects_step() {
        let before = AngleAcceptanceKey {
            negative_orientation_count: 0,
            crossing_count: 0,
            signed_margin_deg: -10.0,
            sum_worst_k_violation: 10.0,
            delaunay_violations: 0,
            invalid_voronoi_cells: 0,
            movement_norm: 0.0,
        };
        let after = AngleAcceptanceKey {
            negative_orientation_count: 1,
            signed_margin_deg: 0.0,
            ..before.clone()
        };
        assert!(!after.is_better_than(&before));
    }

    #[test]
    fn trust_radius_shrinks_on_bad_model() {
        let update = update_trust_radius(0.1, true, 0.05, 1.0);
        assert!(!update.accepted);
        assert!(update.next_radius < 0.1);
    }

    #[test]
    fn trust_radius_expands_on_good_model() {
        let update = update_trust_radius(0.1, true, 0.9, 1.0);
        assert!(update.accepted);
        assert!(update.next_radius > 0.1);
    }

    #[test]
    fn local_finite_difference_matches_the_full_elastic_objective() {
        let grid = MotherGrid::generate(4).unwrap();
        let face = grid.mesh.active_triangle_slots().next().unwrap();
        let [site, neighbour, _] = grid.mesh.triangles()[face];
        let guard_faces = grid
            .mesh
            .active_triangle_slots()
            .filter(|&face| grid.mesh.triangles()[face].contains(&site))
            .collect::<Vec<_>>();
        let fixed = guard_faces
            .iter()
            .flat_map(|&face| grid.mesh.triangles()[face])
            .filter(|&candidate| candidate != site)
            .collect::<BTreeSet<_>>();
        let reference_positions = grid.mesh.vertices().to_vec();
        let patch = ElasticPatch {
            domain_id: GeometryDomainId::CurrentAnnulus,
            topology: TransitionTopologyCandidate {
                component_id: 1,
                topology_id: 1,
                core_parents: Vec::new(),
                custom_transition_triangles: BTreeMap::new(),
                source_triangles: guard_faces
                    .iter()
                    .map(|&face| grid.mesh.triangles()[face])
                    .collect(),
                source_active_vertices: std::iter::once(site)
                    .chain(fixed.iter().copied())
                    .collect(),
                source_degree_forecast: BTreeMap::new(),
            },
            reference_positions: reference_positions.clone(),
            fixed_compact_vertices: fixed.into_iter().collect(),
            movable_compact_vertices: vec![site],
            guard_faces,
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        };
        let mut mesh = grid.mesh;
        mesh.move_vertex(
            site,
            normalized_point(add_points(
                scale_point(reference_positions[site], 0.98),
                scale_point(reference_positions[neighbour], 0.02),
            ))
            .unwrap(),
        );
        let context = EnergyContext::new(&mesh, &patch, AngleContractId::default()).unwrap();
        for phase in [
            ElasticBlockPhase::Untangle,
            ElasticBlockPhase::AngleFeasibility,
        ] {
            let local =
                finite_difference_gradient(&mut mesh.clone(), &patch, phase, 0.01, &context)
                    .unwrap();
            let full =
                full_finite_difference_gradient(&mut mesh.clone(), &patch, phase, 0.01, &context)
                    .unwrap();

            assert_eq!(local.len(), full.len());
            for ((local_site, local), (full_site, full)) in local.into_iter().zip(full) {
                assert_eq!(local_site, full_site);
                for (local, full) in [(local.x, full.x), (local.y, full.y), (local.z, full.z)] {
                    assert!((local - full).abs() <= 1.0e-5 * full.abs().max(1.0));
                }
            }
        }
    }

    /// The angle-feasibility gradient runs its vertices in parallel through
    /// a position override; it must equal moving each vertex in the mesh
    /// one at a time, bit for bit.
    #[test]
    fn parallel_angle_gradient_equals_the_serial_one_bit_for_bit() {
        let grid = MotherGrid::generate(8).unwrap();
        let face = grid.mesh.active_triangle_slots().next().unwrap();
        let centre = grid.mesh.triangles()[face][0];
        let near = |site: usize| {
            arc_length_unit_sphere(grid.mesh.vertices()[site], grid.mesh.vertices()[centre])
        };
        let radius = 3.5 * near(grid.mesh.triangles()[face][1]);
        let movable = grid
            .mesh
            .active_vertex_slots()
            .filter(|&site| near(site) <= radius)
            .collect::<BTreeSet<_>>();
        assert!(movable.len() > 20, "{}", movable.len());
        let guard_faces = grid
            .mesh
            .active_triangle_slots()
            .filter(|&face| {
                grid.mesh.triangles()[face]
                    .iter()
                    .any(|s| movable.contains(s))
            })
            .collect::<Vec<_>>();
        let fixed = guard_faces
            .iter()
            .flat_map(|&face| grid.mesh.triangles()[face])
            .filter(|site| !movable.contains(site))
            .collect::<BTreeSet<_>>();
        let reference_positions = grid.mesh.vertices().to_vec();
        let patch = ElasticPatch {
            domain_id: GeometryDomainId::CurrentAnnulus,
            topology: TransitionTopologyCandidate {
                component_id: 1,
                topology_id: 1,
                core_parents: Vec::new(),
                custom_transition_triangles: BTreeMap::new(),
                source_triangles: guard_faces
                    .iter()
                    .map(|&face| grid.mesh.triangles()[face])
                    .collect(),
                source_active_vertices: movable.iter().chain(&fixed).copied().collect(),
                source_degree_forecast: BTreeMap::new(),
            },
            reference_positions: reference_positions.clone(),
            fixed_compact_vertices: fixed.into_iter().collect(),
            movable_compact_vertices: movable.iter().copied().collect(),
            guard_faces,
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        };
        let mut mesh = grid.mesh;
        for (index, &site) in movable.iter().enumerate() {
            let other = reference_positions[(site + 1 + index) % reference_positions.len()];
            mesh.move_vertex(
                site,
                normalized_point(add_points(
                    scale_point(reference_positions[site], 1.0),
                    scale_point(other, 0.002 * (1.0 + (index % 3) as f64)),
                ))
                .unwrap(),
            );
        }
        let context = EnergyContext::new(&mesh, &patch, AngleContractId::default()).unwrap();
        let phase = ElasticBlockPhase::AngleFeasibility;
        let parallel =
            finite_difference_gradient(&mut mesh.clone(), &patch, phase, 0.01, &context).unwrap();
        let serial = serial_finite_difference_gradient(
            &mut mesh.clone(),
            &patch,
            phase,
            finite_difference_step(0.01),
            &context,
            None,
        )
        .unwrap();
        assert_eq!(parallel.len(), movable.len());
        assert_eq!(parallel.len(), serial.len());
        for ((left_site, left), (right_site, right)) in parallel.into_iter().zip(serial) {
            assert_eq!(left_site, right_site);
            assert_eq!(
                [left.x, left.y, left.z].map(f64::to_bits),
                [right.x, right.y, right.z].map(f64::to_bits)
            );
        }
    }

    /// The faces' and edges' energy as it was written before its terms were
    /// worked out in parallel: one running sum, face by face, edge by edge.
    fn face_edge_energy_oracle(
        mesh: &MeshState,
        patch: &ElasticPatch,
        phase: ElasticBlockPhase,
        context: &EnergyContext,
        guard_faces: &[usize],
        guard_edges: &[(usize, usize)],
    ) -> Option<f64> {
        let mut energy = 0.0;
        let (minimum_angle, maximum_angle) = context.angle_window;
        for &face in guard_faces {
            if !mesh.is_triangle_live(face) {
                return None;
            }
            let triangle = mesh.triangles()[face];
            let points = triangle.map(|site| mesh.vertices()[site]);
            let [Some(a), Some(b), Some(c)] = points.map(normalized_point) else {
                return None;
            };
            let determinant = dot(a, cross(b, c));
            if !determinant.is_finite() {
                return None;
            }
            if matches!(phase, ElasticBlockPhase::Untangle) {
                energy += 1_000_000.0 * (1.0e-10 - determinant).max(0.0).powi(2);
                continue;
            }
            if determinant <= 0.0 {
                return None;
            }
            let angles = spherical_triangle_angles(points)?.map(f64::to_radians);
            for corner in 0..3 {
                let angle = angles[corner];
                let site = triangle[corner];
                let target = *context.target_angles.get(&site)?;
                let below = (minimum_angle - angle).max(0.0);
                let above = (angle - maximum_angle).max(0.0);
                let mut term = 100.0 * (below * below + above * above);
                if let Some((low, high)) = context.preferred_window {
                    let below = (low - angle).max(0.0);
                    let above = (angle - high).max(0.0);
                    term += PREFERRED_WINDOW_WEIGHT * (below * below + above * above);
                }
                energy += term;
                match phase {
                    ElasticBlockPhase::Untangle | ElasticBlockPhase::DelaunayVoronoiFeasibility => {
                    }
                    ElasticBlockPhase::AngleFeasibility => {
                        if patch.target_mode.uses_hierarchy_area_degree() {
                            energy += 0.001 * (angle - target).powi(2);
                        }
                    }
                    ElasticBlockPhase::Interior => {
                        let lower = angle - minimum_angle;
                        let upper = maximum_angle - angle;
                        if lower <= 0.0 || upper <= 0.0 {
                            return None;
                        }
                        energy +=
                            0.2 * (angle - target).powi(2) - 0.001 * (lower.ln() + upper.ln());
                    }
                }
            }
            if matches!(phase, ElasticBlockPhase::Interior) {
                energy -= 0.0001 * determinant.ln();
            }
        }
        let edge_weight = match phase {
            ElasticBlockPhase::Untangle
            | ElasticBlockPhase::AngleFeasibility
            | ElasticBlockPhase::DelaunayVoronoiFeasibility => 0.001,
            ElasticBlockPhase::Interior => 0.01,
        };
        for &(left, right) in guard_edges {
            let length = arc_length_unit_sphere(mesh.vertices()[left], mesh.vertices()[right]);
            let edge = (left.min(right), left.max(right));
            let reference = *context.reference_edge_lengths.get(&edge)?;
            if length <= 0.0 || reference <= 0.0 || !length.is_finite() || !reference.is_finite() {
                return None;
            }
            energy += edge_weight * (length / reference).ln().powi(2);
        }
        Some(energy)
    }

    /// The faces' and edges' energy of a patch large enough for its terms
    /// to be worked out in parallel equals the running sum it replaced, in
    /// every phase, to the bit -- or is absent where that was.
    #[test]
    fn parallel_face_edge_energy_equals_the_running_sum_bit_for_bit() {
        let grid = MotherGrid::generate(32).unwrap();
        let guard_faces = grid.mesh.active_triangle_slots().collect::<Vec<_>>();
        assert!(guard_faces.len() >= PARALLEL_ENERGY_TERMS);
        let movable = grid
            .mesh
            .active_vertex_slots()
            .filter(|site| site % 3 != 0)
            .collect::<Vec<_>>();
        let fixed = grid
            .mesh
            .active_vertex_slots()
            .filter(|site| site % 3 == 0)
            .collect::<Vec<_>>();
        let reference_positions = grid.mesh.vertices().to_vec();
        let patch = ElasticPatch {
            domain_id: GeometryDomainId::CurrentAnnulus,
            topology: TransitionTopologyCandidate {
                component_id: 1,
                topology_id: 1,
                core_parents: Vec::new(),
                custom_transition_triangles: BTreeMap::new(),
                source_triangles: guard_faces
                    .iter()
                    .map(|&face| grid.mesh.triangles()[face])
                    .collect(),
                source_active_vertices: grid.mesh.active_vertex_slots().collect(),
                source_degree_forecast: BTreeMap::new(),
            },
            reference_positions: reference_positions.clone(),
            fixed_compact_vertices: fixed,
            movable_compact_vertices: movable.clone(),
            guard_faces: guard_faces.clone(),
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        };
        let mut mesh = grid.mesh;
        for (index, &site) in movable.iter().enumerate() {
            let other = reference_positions[(site * 7 + 3) % reference_positions.len()];
            mesh.move_vertex(
                site,
                normalized_point(add_points(
                    reference_positions[site],
                    scale_point(other, 0.0005 * (1.0 + (index % 5) as f64)),
                ))
                .unwrap(),
            );
        }
        let context = EnergyContext::new(&mesh, &patch, AngleContractId::default()).unwrap();
        let mut compared = 0;
        for phase in [
            ElasticBlockPhase::Untangle,
            ElasticBlockPhase::AngleFeasibility,
            ElasticBlockPhase::DelaunayVoronoiFeasibility,
            ElasticBlockPhase::Interior,
        ] {
            let parallel = face_edge_energy(
                &mesh,
                |site| mesh.vertices()[site],
                &patch,
                phase,
                &context,
                &context.guard_faces,
                &context.guard_edges,
            );
            let oracle = face_edge_energy_oracle(
                &mesh,
                &patch,
                phase,
                &context,
                &context.guard_faces,
                &context.guard_edges,
            );
            assert_eq!(
                parallel.map(f64::to_bits),
                oracle.map(f64::to_bits),
                "{phase:?}"
            );
            compared += usize::from(oracle.is_some());
        }
        assert!(compared >= 3, "only {compared} phases had an energy");
    }

    /// The phase test as it was before `provably_untangled`: the crossing
    /// scan on every call.
    fn energy_phase_oracle(
        certificate: &Certificate,
        mesh: &MeshState,
        guard_faces: &BTreeSet<usize>,
        context: &EnergyContext,
    ) -> ElasticBlockPhase {
        if !all_faces_positive(mesh, guard_faces)
            || edge_crossing_penalty(mesh, &context.guard_edges) > 1.0e-18
        {
            return ElasticBlockPhase::Untangle;
        }
        if certificate.geometry_penalty_in(mesh, guard_faces) != Some(0.0) {
            return ElasticBlockPhase::AngleFeasibility;
        }
        if !dual_energy(mesh, context, false).is_some_and(|dual| dual.hard_feasible) {
            return ElasticBlockPhase::DelaunayVoronoiFeasibility;
        }
        ElasticBlockPhase::Interior
    }

    /// A disk-shaped patch: the vertices within `rings` edge lengths of a
    /// vertex move, every face touching them is guarded.
    fn disk_patch(subdivision: usize, rings: f64) -> (MeshState, ElasticPatch, Vec<usize>) {
        let grid = MotherGrid::generate(subdivision).unwrap();
        let face = grid.mesh.active_triangle_slots().next().unwrap();
        let centre = grid.mesh.triangles()[face][0];
        let distance = |site: usize| {
            arc_length_unit_sphere(grid.mesh.vertices()[site], grid.mesh.vertices()[centre])
        };
        let radius = rings * distance(grid.mesh.triangles()[face][1]);
        let movable = grid
            .mesh
            .active_vertex_slots()
            .filter(|&site| distance(site) <= radius)
            .collect::<Vec<_>>();
        let movable_set = movable.iter().copied().collect::<BTreeSet<_>>();
        let guard_faces = grid
            .mesh
            .active_triangle_slots()
            .filter(|&face| {
                grid.mesh.triangles()[face]
                    .iter()
                    .any(|site| movable_set.contains(site))
            })
            .collect::<Vec<_>>();
        let fixed = guard_faces
            .iter()
            .flat_map(|&face| grid.mesh.triangles()[face])
            .filter(|site| !movable_set.contains(site))
            .collect::<BTreeSet<_>>();
        let patch = ElasticPatch {
            domain_id: GeometryDomainId::CurrentAnnulus,
            topology: TransitionTopologyCandidate {
                component_id: 1,
                topology_id: 1,
                core_parents: Vec::new(),
                custom_transition_triangles: BTreeMap::new(),
                source_triangles: guard_faces
                    .iter()
                    .map(|&face| grid.mesh.triangles()[face])
                    .collect(),
                source_active_vertices: movable.iter().chain(&fixed).copied().collect(),
                source_degree_forecast: BTreeMap::new(),
            },
            reference_positions: grid.mesh.vertices().to_vec(),
            fixed_compact_vertices: fixed.into_iter().collect(),
            movable_compact_vertices: movable.clone(),
            guard_faces,
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        };
        (grid.mesh, patch, movable)
    }

    /// The phase test skips the crossing scan only where the patch is
    /// provably untangled: on a patch moved a little, by a lot, and every
    /// amount between -- folds and inverted faces included -- it names the
    /// same phase as the scan on every call, and the scan finds nothing
    /// wherever the proof holds.
    #[test]
    fn the_untangled_proof_never_changes_the_phase() {
        let (mesh, patch, movable) = disk_patch(16, 3.5);
        let certificate = Certificate::internal();
        let guard_faces = patch.guard_faces.iter().copied().collect::<BTreeSet<_>>();
        let edge = arc_length_unit_sphere(mesh.vertices()[movable[0]], mesh.vertices()[movable[1]]);
        let mut state = 0x2545_f491_4f6c_dd1du64;
        let mut random = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let (mut proved, mut scanned, mut tangled) = (0, 0, 0);
        for trial in 0..60 {
            let amplitude = edge * [0.02, 0.1, 0.3, 0.6, 1.0, 1.6][trial % 6];
            let mut moved = mesh.clone();
            for &site in &movable {
                let point = moved.vertices()[site];
                let shifted = CartesianPoint::new(
                    point.x + amplitude * random(),
                    point.y + amplitude * random(),
                    point.z + amplitude * random(),
                );
                moved.move_vertex(site, normalized_point(shifted).unwrap());
            }
            let context = EnergyContext::new(&moved, &patch, AngleContractId::default()).unwrap();
            let phase = energy_phase(&certificate, &moved, &guard_faces, &context);
            assert_eq!(
                phase,
                energy_phase_oracle(&certificate, &moved, &guard_faces, &context),
                "trial {trial}"
            );
            if all_faces_positive(&moved, &guard_faces) && provably_untangled(&moved, &context) {
                proved += 1;
                assert_eq!(edge_crossing_penalty(&moved, &context.guard_edges), 0.0);
            } else {
                scanned += 1;
            }
            tangled += usize::from(phase == ElasticBlockPhase::Untangle);
        }
        assert!(
            proved > 0 && scanned > 0 && tangled > 0,
            "{proved} {scanned} {tangled}"
        );
    }

    /// The solve's two region tests -- the certificate window each step, the
    /// interior window in the phase test -- run their angles in parallel with
    /// the degrees known from the start. On a patch moved by every amount
    /// from a little to a lot they agree with the penalty sums they replace,
    /// both ways.
    #[test]
    fn parallel_region_tests_agree_with_the_penalty_sums() {
        let (mesh, patch, movable) = disk_patch(16, 3.5);
        let certificate = Certificate::internal();
        let guard_faces = patch.guard_faces.iter().copied().collect::<BTreeSet<_>>();
        let edge = arc_length_unit_sphere(mesh.vertices()[movable[0]], mesh.vertices()[movable[1]]);
        let mut state = 0x9e37_79b9_7f4a_7c15u64;
        let mut random = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let mut outcomes = BTreeSet::new();
        for trial in 0..60 {
            let amplitude = edge * [0.0, 0.01, 0.03, 0.06, 0.1, 0.3][trial % 6];
            let mut moved = mesh.clone();
            for &site in &movable {
                let point = moved.vertices()[site];
                let shifted = CartesianPoint::new(
                    point.x + amplitude * random(),
                    point.y + amplitude * random(),
                    point.z + amplitude * random(),
                );
                moved.move_vertex(site, normalized_point(shifted).unwrap());
            }
            let context = EnergyContext::new(&moved, &patch, AngleContractId::default()).unwrap();
            let window = certificate.geometry_region_passes(&moved, &guard_faces);
            let interior = certificate.geometry_penalty_in(&moved, &guard_faces) == Some(0.0);
            assert_eq!(
                certificate.geometry_region_passes_with(
                    &moved,
                    &context.guard_faces,
                    context.degrees_pass
                ),
                window,
                "trial {trial}"
            );
            assert_eq!(
                certificate.geometry_interior_passes_with(
                    &moved,
                    &context.guard_faces,
                    context.degrees_pass
                ),
                interior,
                "trial {trial}"
            );
            outcomes.insert((window, interior));
        }
        assert!(
            outcomes.contains(&(true, true)) && outcomes.contains(&(false, false)),
            "{outcomes:?}"
        );
    }

    /// The angle penalty pushes corners into the window the phase test reads
    /// with its full weight, and into the contract's preferred window, where
    /// it has one, with a tenth of it. On a patch moved by every amount from
    /// none to a lot:
    /// - under the 40-80 contract it vanishes exactly when the interior
    ///   window holds;
    /// - under the 38-82 contract, exactly when the narrowed preferred window
    ///   does; and wherever the certificate's interior window holds, it is at
    ///   most a tenth of what the 40-80 window charges: corners between 38.4
    ///   and 40.4 degrees are still pushed, but no longer held.
    #[test]
    fn the_angle_penalty_follows_the_contract() {
        let (mesh, patch, movable) = disk_patch(16, 3.5);
        let legacy = Certificate::internal();
        let domain = Certificate::internal_for(AngleContractId::DomainQuality38To82V1);
        // [40, 80], which `geometry_interior_passes_with` narrows as the
        // context narrows the preferred window.
        let preferred = Certificate {
            min_angle_degrees: 40.0,
            max_angle_degrees: 80.0,
        };
        let edge = arc_length_unit_sphere(mesh.vertices()[movable[0]], mesh.vertices()[movable[1]]);
        let mut state = 0x6a09_e667_f3bc_c908u64;
        let mut random = || {
            state ^= state << 13;
            state ^= state >> 7;
            state ^= state << 17;
            (state >> 11) as f64 / (1u64 << 53) as f64 - 0.5
        };
        let penalty = |moved: &MeshState, context: &EnergyContext| {
            context
                .guard_faces
                .iter()
                .map(|&face| {
                    let (terms, count) = face_energy_terms(
                        moved,
                        &|site| moved.vertices()[site],
                        &patch,
                        ElasticBlockPhase::AngleFeasibility,
                        context,
                        face,
                    )
                    .unwrap();
                    terms[..count].iter().sum::<f64>()
                })
                .sum::<f64>()
        };
        let mut cases = BTreeSet::new();
        for trial in 0..60 {
            let amplitude = edge * [0.0, 0.03, 0.06, 0.1, 0.2, 0.3][trial % 6];
            let mut moved = mesh.clone();
            for &site in &movable {
                let point = moved.vertices()[site];
                let shifted = CartesianPoint::new(
                    point.x + amplitude * random(),
                    point.y + amplitude * random(),
                    point.z + amplitude * random(),
                );
                moved.move_vertex(site, normalized_point(shifted).unwrap());
            }
            let legacy_context =
                EnergyContext::new(&moved, &patch, AngleContractId::LegacyStrict40To80).unwrap();
            let domain_context =
                EnergyContext::new(&moved, &patch, AngleContractId::DomainQuality38To82V1).unwrap();
            let (faces, degrees) = (&legacy_context.guard_faces, legacy_context.degrees_pass);
            let legacy_penalty = penalty(&moved, &legacy_context);
            let domain_penalty = penalty(&moved, &domain_context);
            assert_eq!(
                legacy_penalty == 0.0,
                legacy.geometry_interior_passes_with(&moved, faces, degrees),
                "trial {trial}"
            );
            assert_eq!(
                domain_penalty == 0.0,
                preferred.geometry_interior_passes_with(&moved, faces, degrees),
                "trial {trial}"
            );
            let domain_interior = domain.geometry_interior_passes_with(&moved, faces, degrees);
            if domain_interior {
                assert!(
                    domain_penalty <= 0.1 * legacy_penalty * (1.0 + 1.0e-12),
                    "trial {trial}: {domain_penalty} against {legacy_penalty}"
                );
            }
            cases.insert((
                legacy_penalty == 0.0,
                domain_interior,
                domain_penalty == 0.0,
            ));
        }
        assert!(
            cases.contains(&(true, true, true))
                && cases.contains(&(false, true, false))
                && cases.contains(&(false, false, false)),
            "{cases:?}"
        );
    }

    /// No proof for a patch whose fixed boundary crosses itself, or whose
    /// movable vertex has an open fan.
    #[test]
    fn the_untangled_proof_needs_a_simple_fixed_boundary_and_closed_movable_fans() {
        let (mesh, patch, movable) = disk_patch(16, 2.5);
        assert!(
            EnergyContext::new(&mesh, &patch, AngleContractId::default())
                .unwrap()
                .fans
                .is_some()
        );

        let mut crossed = mesh.clone();
        let boundary = patch.fixed_compact_vertices.clone();
        let (a, b) = (boundary[0], boundary[boundary.len() / 2]);
        let (pa, pb) = (crossed.vertices()[a], crossed.vertices()[b]);
        crossed.move_vertex(a, pb);
        crossed.move_vertex(b, pa);
        assert!(
            EnergyContext::new(&crossed, &patch, AngleContractId::default())
                .unwrap()
                .fans
                .is_none()
        );

        let mut open = patch.clone();
        let dropped = open
            .guard_faces
            .iter()
            .position(|&face| mesh.triangles()[face].contains(&movable[0]))
            .unwrap();
        open.guard_faces.remove(dropped);
        assert!(EnergyContext::new(&mesh, &open, AngleContractId::default())
            .map_or(true, |context| context.fans.is_none()));
    }

    #[test]
    fn median_averages_even_sample_middle_values() {
        let mut odd = [3.0, 1.0, 2.0];
        assert_eq!(median(&mut odd), Some(2.0));
        let mut even = [4.0, 1.0, 2.0, 10.0];
        assert_eq!(median(&mut even), Some(3.0));
    }

    #[test]
    fn mother_level_area_samples_each_active_vertex_once() {
        let grid = MotherGrid::generate(4).unwrap();
        let source_levels = grid
            .mesh
            .vertices()
            .iter()
            .enumerate()
            .map(|(site, _)| grid.mesh.is_vertex_live(site).then_some(0))
            .collect::<Vec<_>>();
        let samples = mother_level_voronoi_areas(&grid.mesh, &source_levels);
        let mut unique_areas = samples[&0].clone();
        assert_eq!(unique_areas.len(), grid.mesh.active_vertex_slots().count());
        assert!((unique_areas.iter().sum::<f64>() - 4.0 * std::f64::consts::PI).abs() < 1.0e-10);
        let expected_unique = median(&mut unique_areas).unwrap();
        let metrics = mother_level_metrics(&grid.mesh, &source_levels).unwrap();
        assert!((metrics[&0].median_voronoi_area - expected_unique).abs() < 1.0e-15);
    }

    #[test]
    fn hierarchy_area_targets_override_invalid_reference_dual_areas() {
        let grid = MotherGrid::generate(4).unwrap();
        let face = grid.mesh.active_triangle_slots().next().unwrap();
        let triangle = grid.mesh.triangles()[face];
        let site = triangle[0];
        let target_area = 0.123;
        let patch = ElasticPatch {
            domain_id: GeometryDomainId::CurrentAnnulus,
            topology: TransitionTopologyCandidate {
                component_id: 46,
                topology_id: 0,
                core_parents: Vec::new(),
                custom_transition_triangles: BTreeMap::new(),
                source_triangles: vec![triangle],
                source_active_vertices: triangle.to_vec(),
                source_degree_forecast: BTreeMap::new(),
            },
            reference_positions: vec![
                CartesianPoint::new(0.0, 0.0, 0.0);
                grid.mesh.vertices().len()
            ],
            fixed_compact_vertices: vec![triangle[1], triangle[2]],
            movable_compact_vertices: vec![site],
            guard_faces: vec![face],
            target_mode: ElasticTargetMode::HierarchyEdgeAreaDegree,
            target_field: ElasticTargetField {
                target_cell_areas: BTreeMap::from([(site, target_area)]),
                ..Default::default()
            },
        };
        let context = EnergyContext::new(&grid.mesh, &patch, AngleContractId::default()).unwrap();
        assert_eq!(context.reference_dual_areas[&site], Some(target_area));
    }

    #[test]
    fn angle_margin_objective_sorts_worst_constraints_stably() {
        let grid = MotherGrid::generate(4).unwrap();
        let faces = grid
            .mesh
            .active_triangle_slots()
            .take(4)
            .collect::<Vec<_>>();
        let objective = angle_margin_objective(&grid.mesh, faces.iter().copied()).unwrap();
        assert_eq!(
            objective.signed_margin_deg,
            objective.worst_constraints[0].signed_margin_deg
        );
        for window in objective.worst_constraints.windows(2) {
            let left = &window[0];
            let right = &window[1];
            assert!(
                left.signed_margin_deg < right.signed_margin_deg
                    || (left.signed_margin_deg == right.signed_margin_deg
                        && (left.face, left.corner) <= (right.face, right.corner))
            );
        }
    }

    #[test]
    fn angle_acceptance_rejects_signed_margin_regression() {
        let before = AngleAcceptanceKey {
            negative_orientation_count: 0,
            crossing_count: 0,
            signed_margin_deg: -1.0,
            sum_worst_k_violation: 1.0,
            delaunay_violations: 0,
            invalid_voronoi_cells: 0,
            movement_norm: 0.0,
        };
        let lower_energy_but_worse_margin = AngleAcceptanceKey {
            signed_margin_deg: -2.0,
            sum_worst_k_violation: 0.0,
            movement_norm: 0.0,
            ..before.clone()
        };
        assert!(!lower_energy_but_worse_margin.is_better_than(&before));
    }

    #[test]
    fn angle_acceptance_uses_truthful_dual_counts_after_margin_terms() {
        let before = AngleAcceptanceKey {
            negative_orientation_count: 0,
            crossing_count: 0,
            signed_margin_deg: -1.0,
            sum_worst_k_violation: 1.0,
            delaunay_violations: 0,
            invalid_voronoi_cells: 0,
            movement_norm: 0.0,
        };
        let worse_delaunay = AngleAcceptanceKey {
            delaunay_violations: 1,
            ..before.clone()
        };
        assert!(!worse_delaunay.is_better_than(&before));
        let worse_voronoi = AngleAcceptanceKey {
            invalid_voronoi_cells: 1,
            ..before.clone()
        };
        assert!(!worse_voronoi.is_better_than(&before));
        let better_margin_worse_later_counts = AngleAcceptanceKey {
            signed_margin_deg: -0.9,
            delaunay_violations: 10,
            invalid_voronoi_cells: 10,
            ..before.clone()
        };
        assert!(better_margin_worse_later_counts.is_better_than(&before));
    }

    #[test]
    fn ring_scale_interpolation_responds_to_scale_and_distance() {
        let grid = MotherGrid::generate(4).unwrap();
        let face = grid.mesh.active_triangle_slots().next().unwrap();
        let [movable, fixed_a, fixed_b] = grid.mesh.triangles()[face];
        let guard_faces = vec![face];
        let mut target_scales = BTreeMap::from([(fixed_a, 2.0), (fixed_b, 0.5), (movable, 1.0)]);
        let patch = ElasticPatch {
            domain_id: GeometryDomainId::CurrentAnnulus,
            topology: TransitionTopologyCandidate {
                component_id: 47,
                topology_id: 0,
                core_parents: Vec::new(),
                custom_transition_triangles: BTreeMap::new(),
                source_triangles: vec![grid.mesh.triangles()[face]],
                source_active_vertices: vec![movable, fixed_a, fixed_b],
                source_degree_forecast: BTreeMap::new(),
            },
            reference_positions: grid.mesh.vertices().to_vec(),
            fixed_compact_vertices: vec![fixed_a, fixed_b],
            movable_compact_vertices: vec![movable],
            guard_faces,
            target_mode: ElasticTargetMode::HierarchyEdgeAreaDegree,
            target_field: ElasticTargetField {
                target_vertex_scales: target_scales.clone(),
                ..Default::default()
            },
        };
        let mut first = grid.mesh.clone();
        ring_scale_start(&mut first, &patch).unwrap();
        target_scales.insert(fixed_a, 8.0);
        target_scales.insert(fixed_b, 0.25);
        let mut swapped = patch.clone();
        swapped.target_field.target_vertex_scales = target_scales;
        let mut second = grid.mesh.clone();
        ring_scale_start(&mut second, &swapped).unwrap();
        assert_ne!(first.vertices()[movable], grid.mesh.vertices()[movable]);
        assert_ne!(first.vertices()[movable], second.vertices()[movable]);
        assert_eq!(first.vertices()[fixed_a], grid.mesh.vertices()[fixed_a]);
        assert_eq!(first.vertices()[fixed_b], grid.mesh.vertices()[fixed_b]);
    }

    fn frozen_domain_patch(
        domain_id: GeometryDomainId,
    ) -> (MotherGrid, FullPolygonMergeTrial, ElasticPatch) {
        let (source, component, source_levels) =
            n6_legacy_mixed_fixture_with_source_levels().unwrap();
        let outcome = solve_full_polygon_merge(
            &source,
            &component,
            FullPolygonMergeLimits {
                topology_states: 100_000,
            },
        );
        let FullPolygonMergeOutcome::Closed(trial) = outcome else {
            panic!("frozen N6 full-polygon family must close: {outcome:?}");
        };
        let patch = ElasticPatch::from_full_polygon_merge_with_domain(
            &source,
            &component,
            &trial,
            &BTreeSet::new(),
            domain_id,
        )
        .unwrap()
        .with_hierarchy_targets(
            &source,
            &trial.global_trial.mesh,
            &source_levels,
            ElasticTargetMode::HierarchyEdgeAreaDegree,
        )
        .unwrap();
        (source, *trial, patch)
    }

    fn expand_movable_domain_by_rings_reference(
        mesh: &MeshState,
        source_slots: &[Option<usize>],
        base_movable: &BTreeSet<usize>,
        permanent_fixed: &BTreeSet<usize>,
        expansion_rings: usize,
    ) -> BTreeSet<usize> {
        let mut movable = base_movable
            .iter()
            .copied()
            .filter(|site| !permanent_fixed.contains(site))
            .filter(|&site| source_slots.get(site).and_then(|slot| *slot).is_some())
            .collect::<BTreeSet<_>>();
        for _ in 0..expansion_rings {
            let mut next = movable.clone();
            for edge in mesh
                .active_triangle_slots()
                .flat_map(|face| local_triangle_edges(mesh.triangles()[face]))
            {
                for (left, right) in [(edge.0, edge.1), (edge.1, edge.0)] {
                    if movable.contains(&left)
                        && !permanent_fixed.contains(&right)
                        && source_slots.get(right).and_then(|slot| *slot).is_some()
                    {
                        next.insert(right);
                    }
                }
            }
            if next == movable {
                break;
            }
            movable = next;
        }
        movable
    }

    #[test]
    fn dense_ring_membership_matches_tree_scan() {
        for subdivision in [2, 4, 8] {
            let source = MotherGrid::generate(subdivision).unwrap();
            let mesh = &source.mesh;
            let mut slots = (0..mesh.vertices().len())
                .map(|site| mesh.is_vertex_live(site).then_some(site))
                .collect::<Vec<_>>();
            // Missing source mappings and out-of-mesh source slots keep their old semantics.
            slots[3] = None;
            slots.push(Some(usize::MAX));
            for base in [
                BTreeSet::new(),
                BTreeSet::from([2, 3, 7]),
                BTreeSet::from([mesh.vertices().len(), usize::MAX]),
                mesh.active_vertex_slots().collect(),
            ] {
                for fixed in [BTreeSet::new(), BTreeSet::from([2, 4, 9])] {
                    for rings in 0..=3 {
                        assert_eq!(
                            expand_movable_domain_by_rings(mesh, &slots, &base, &fixed, rings),
                            expand_movable_domain_by_rings_reference(
                                mesh, &slots, &base, &fixed, rings
                            ),
                            "subdivision={subdivision}, rings={rings}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn domain_sets_are_nested() {
        let (_, _, current) = frozen_domain_patch(GeometryDomainId::CurrentAnnulus);
        let (_, _, plus_one) = frozen_domain_patch(GeometryDomainId::PlusOneOrdinaryRing);
        let (_, _, plus_two) = frozen_domain_patch(GeometryDomainId::PlusTwoOrdinaryRings);
        let current_set = current
            .movable_compact_vertices
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        let plus_one_set = plus_one
            .movable_compact_vertices
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        let plus_two_set = plus_two
            .movable_compact_vertices
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        assert!(current_set.is_subset(&plus_one_set));
        assert!(plus_one_set.is_subset(&plus_two_set));
        assert!(current_set.len() < plus_one_set.len());
        assert!(plus_one_set.len() < plus_two_set.len());
    }

    #[test]
    fn global_exact_patch_domains_are_nested_and_keep_anchors_fixed() {
        let (source, component, _) = n6_legacy_mixed_fixture_with_source_levels().unwrap();
        let FullPolygonMergeOutcome::Closed(trial) = solve_full_polygon_merge(
            &source,
            &component,
            FullPolygonMergeLimits {
                topology_states: 100_000,
            },
        ) else {
            panic!("frozen N6 full-polygon family must close")
        };
        let make = |domain| {
            ElasticPatch::from_global_exact_merge_with_domain(
                &source,
                &component,
                &trial.global_trial,
                &BTreeSet::new(),
                domain,
            )
            .unwrap()
        };
        let current = make(GeometryDomainId::CurrentAnnulus);
        let plus_one = make(GeometryDomainId::PlusOneOrdinaryRing);
        let plus_two = make(GeometryDomainId::PlusTwoOrdinaryRings);
        let movable = |patch: &ElasticPatch| {
            patch
                .movable_compact_vertices
                .iter()
                .copied()
                .collect::<BTreeSet<_>>()
        };
        assert!(movable(&current).is_subset(&movable(&plus_one)));
        assert!(movable(&plus_one).is_subset(&movable(&plus_two)));
        let source_slots = &trial.global_trial.mesh.source_vertex_slots;
        let plus_two_sources = plus_two
            .movable_compact_vertices
            .iter()
            .filter_map(|&site| source_slots[site])
            .collect::<BTreeSet<_>>();
        for (source_slot, address) in source.addresses.iter().enumerate() {
            if matches!(address, Some(VertexAddress::IcosahedronVertex(_))) {
                assert!(!plus_two_sources.contains(&source_slot));
            }
        }
    }

    #[test]
    fn current_annulus_matches_legacy_wrapper_and_fixture_counts() {
        let (source, component, _) = n6_legacy_mixed_fixture_with_source_levels().unwrap();
        let outcome = solve_full_polygon_merge(
            &source,
            &component,
            FullPolygonMergeLimits {
                topology_states: 100_000,
            },
        );
        let FullPolygonMergeOutcome::Closed(trial) = outcome else {
            panic!("frozen N6 full-polygon family must close: {outcome:?}");
        };
        let legacy =
            ElasticPatch::from_full_polygon_merge(&source, &component, &trial, &BTreeSet::new())
                .unwrap();
        let explicit = ElasticPatch::from_full_polygon_merge_with_domain(
            &source,
            &component,
            &trial,
            &BTreeSet::new(),
            GeometryDomainId::CurrentAnnulus,
        )
        .unwrap();
        assert_eq!(
            legacy.movable_compact_vertices,
            explicit.movable_compact_vertices
        );
        assert_eq!(
            legacy.fixed_compact_vertices,
            explicit.fixed_compact_vertices
        );
        assert_eq!(legacy.guard_faces, explicit.guard_faces);
        assert_eq!(
            legacy.topology.source_active_vertices,
            explicit.topology.source_active_vertices
        );
        assert_eq!(explicit.movable_compact_vertices.len(), 40);
        assert_eq!(explicit.fixed_compact_vertices.len(), 40);
        assert_eq!(explicit.guard_faces.len(), 122);
        let source_slots = &trial.global_trial.mesh.source_vertex_slots;
        let guard_sources = explicit
            .guard_faces
            .iter()
            .flat_map(|&face| trial.global_trial.mesh.mesh.triangles()[face])
            .filter_map(|site| source_slots[site])
            .collect::<BTreeSet<_>>();
        assert_eq!(guard_sources.len(), 80);
    }

    #[test]
    fn plus_one_releases_all_current_frontier_ordinary_sources() {
        let (source, trial, current) = frozen_domain_patch(GeometryDomainId::CurrentAnnulus);
        let (_, _, plus_one) = frozen_domain_patch(GeometryDomainId::PlusOneOrdinaryRing);
        let source_slots = &trial.global_trial.mesh.source_vertex_slots;
        let current_movable = current
            .movable_compact_vertices
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        let current_frontier = current
            .fixed_compact_vertices
            .iter()
            .copied()
            .filter(|site| source_slots[*site].is_some())
            .filter(|site| {
                trial
                    .global_trial
                    .mesh
                    .mesh
                    .active_triangle_slots()
                    .flat_map(|face| {
                        local_triangle_edges(trial.global_trial.mesh.mesh.triangles()[face])
                    })
                    .any(|edge| {
                        (edge.0 == *site && current_movable.contains(&edge.1))
                            || (edge.1 == *site && current_movable.contains(&edge.0))
                    })
            })
            .filter(|site| {
                !matches!(
                    source.addresses[source_slots[*site].unwrap()],
                    Some(VertexAddress::IcosahedronVertex(_))
                )
            })
            .collect::<BTreeSet<_>>();
        let plus_one_movable = plus_one
            .movable_compact_vertices
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        assert!(current_frontier.is_subset(&plus_one_movable));
        assert!(!current_frontier.is_empty());
    }

    #[test]
    fn fixed_anchors_remain_fixed_across_domain_ladder() {
        let (source, trial, plus_two) = frozen_domain_patch(GeometryDomainId::PlusTwoOrdinaryRings);
        let source_slots = &trial.global_trial.mesh.source_vertex_slots;
        let movable_sources = plus_two
            .movable_compact_vertices
            .iter()
            .filter_map(|&site| source_slots[site])
            .collect::<BTreeSet<_>>();
        for (source_slot, address) in source.addresses.iter().enumerate() {
            if matches!(address, Some(VertexAddress::IcosahedronVertex(_))) {
                assert!(!movable_sources.contains(&source_slot));
            }
        }
    }

    #[test]
    fn physical_fixed_sources_remain_fixed_across_domain_ladder() {
        let (source, component, _source_levels) =
            n6_legacy_mixed_fixture_with_source_levels().unwrap();
        let outcome = solve_full_polygon_merge(
            &source,
            &component,
            FullPolygonMergeLimits {
                topology_states: 100_000,
            },
        );
        let FullPolygonMergeOutcome::Closed(trial) = outcome else {
            panic!("frozen N6 full-polygon family must close: {outcome:?}");
        };
        let current_patch = ElasticPatch::from_full_polygon_merge_with_domain(
            &source,
            &component,
            &trial,
            &BTreeSet::new(),
            GeometryDomainId::CurrentAnnulus,
        )
        .unwrap();
        let source_slots = &trial.global_trial.mesh.source_vertex_slots;
        let physical_source = current_patch
            .movable_compact_vertices
            .iter()
            .filter_map(|&site| source_slots[site].map(|source_slot| (site, source_slot)))
            .find(|&(_site, source_slot)| {
                !matches!(
                    source.addresses[source_slot],
                    Some(VertexAddress::IcosahedronVertex(_))
                )
            })
            .map(|(_site, source_slot)| source_slot)
            .unwrap();
        let patch = ElasticPatch::from_full_polygon_merge_with_domain(
            &source,
            &component,
            &trial,
            &BTreeSet::from([physical_source]),
            GeometryDomainId::PlusTwoOrdinaryRings,
        )
        .unwrap();
        let movable_sources = patch
            .movable_compact_vertices
            .iter()
            .filter_map(|&site| source_slots[site])
            .collect::<BTreeSet<_>>();
        assert!(!movable_sources.contains(&physical_source));
    }

    #[test]
    fn frozen_geometry_starts_move_movable_vertices_and_keep_fixed_vertices() {
        let (source, component, source_levels) =
            n6_legacy_mixed_fixture_with_source_levels().unwrap();
        let outcome = solve_full_polygon_merge(
            &source,
            &component,
            FullPolygonMergeLimits {
                topology_states: 100_000,
            },
        );
        let FullPolygonMergeOutcome::Closed(trial) = outcome else {
            panic!("frozen N6 full-polygon family must close: {outcome:?}");
        };
        let patch =
            ElasticPatch::from_full_polygon_merge(&source, &component, &trial, &BTreeSet::new())
                .unwrap()
                .with_hierarchy_targets(
                    &source,
                    &trial.global_trial.mesh,
                    &source_levels,
                    ElasticTargetMode::HierarchyEdgeAreaDegree,
                )
                .unwrap();
        for start in [
            GeometryStartId::HierarchySpringEquilibrium,
            GeometryStartId::RingScaleInterpolation,
            GeometryStartId::DegreeAngleEquilibrium,
            GeometryStartId::SignedNormalPlus,
            GeometryStartId::SignedNormalMinus,
        ] {
            let mut left = trial.global_trial.mesh.mesh.clone();
            let mut right = trial.global_trial.mesh.mesh.clone();
            apply_geometry_start(&mut left, &patch, start).unwrap();
            apply_geometry_start(&mut right, &patch, start).unwrap();
            assert_eq!(left.vertices(), right.vertices());
            assert!(
                patch
                    .movable_compact_vertices
                    .iter()
                    .any(|&site| left.vertices()[site]
                        != trial.global_trial.mesh.mesh.vertices()[site]),
                "{start:?} must move at least one movable vertex"
            );
            for &site in &patch.fixed_compact_vertices {
                assert_eq!(
                    left.vertices()[site],
                    trial.global_trial.mesh.mesh.vertices()[site]
                );
            }
        }
    }

    #[test]
    fn angle_phase_energy_does_not_require_defined_dual() {
        let grid = MotherGrid::generate(4).unwrap();
        let face = grid.mesh.active_triangle_slots().next().unwrap();
        let triangle = grid.mesh.triangles()[face];
        let patch = ElasticPatch {
            domain_id: GeometryDomainId::CurrentAnnulus,
            topology: TransitionTopologyCandidate {
                component_id: 44,
                topology_id: 1,
                core_parents: Vec::new(),
                custom_transition_triangles: BTreeMap::new(),
                source_triangles: vec![triangle],
                source_active_vertices: triangle.to_vec(),
                source_degree_forecast: BTreeMap::new(),
            },
            reference_positions: grid.mesh.vertices().to_vec(),
            fixed_compact_vertices: vec![triangle[1], triangle[2]],
            movable_compact_vertices: vec![triangle[0]],
            guard_faces: vec![face],
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        };
        let context = EnergyContext {
            reference_edge_lengths: [(triangle[0], triangle[1]), (triangle[1], triangle[2])]
                .into_iter()
                .map(|(a, b)| {
                    (
                        (a.min(b), a.max(b)),
                        arc_length_unit_sphere(grid.mesh.vertices()[a], grid.mesh.vertices()[b]),
                    )
                })
                .collect(),
            target_angles: vertex_degrees(&grid.mesh)
                .into_iter()
                .enumerate()
                .map(|(site, degree)| (site, std::f64::consts::TAU / degree as f64))
                .collect(),
            edge_sites: BTreeSet::new(),
            guard_edges: vec![(triangle[0], triangle[1]), (triangle[1], triangle[2])],
            guard_faces: vec![face],
            guard_seeds: vec![(usize::MAX, usize::MAX)],
            dual_pairs: vec![DualPair {
                face: usize::MAX,
                opposite: usize::MAX,
            }],
            derivatives: BTreeMap::new(),
            reference_dual_areas: BTreeMap::new(),
            fans: None,
            degrees_pass: false,
            angle_window: (
                (40.2 + GEOMETRY_INTERIOR_MARGIN_DEGREES).to_radians(),
                (79.8 - GEOMETRY_INTERIOR_MARGIN_DEGREES).to_radians(),
            ),
            preferred_window: None,
        };
        assert!(elastic_energy(
            &grid.mesh,
            &patch,
            ElasticBlockPhase::AngleFeasibility,
            &context,
        )
        .is_some());
    }

    #[test]
    fn negative_geometry_reaches_untangle_phase() {
        let (source, patch) = inverted_elastic_fixture();
        let context = EnergyContext::new(&source.mesh, &patch, AngleContractId::default()).unwrap();
        assert_eq!(
            initial_elastic_phase(&source, &patch).unwrap(),
            ElasticBlockPhase::Untangle
        );
        assert!(
            elastic_energy(&source.mesh, &patch, ElasticBlockPhase::Untangle, &context).is_some()
        );
    }

    #[test]
    fn negative_orientation_is_not_rejected_as_topology_no_go() {
        let (source, patch) = inverted_elastic_fixture();
        assert!(matches!(
            solve_elastic_patch(
                &source,
                patch,
                ElasticBlockLimits {
                    elastic_iterations: 0,
                },
            ),
            ElasticBlockOutcome::SearchBudgetExhausted { .. }
        ));
    }

    #[test]
    fn angle_range_active_is_the_serial_scan() {
        let grid = crate::MotherGrid::generate(8).unwrap();
        assert_eq!(
            angle_range_active(&grid.mesh),
            angle_range(&grid.mesh, grid.mesh.active_triangle_slots()),
        );
    }

    /// A failure hands the state it stopped on to the witness by value: the
    /// fields the old clone-based path reported are the same, and the
    /// diagnostics that no production caller reads stay unset unless asked
    /// for (audit 2026-10-27).
    #[test]
    fn a_failed_solve_moves_its_state_into_the_witness() {
        let (source, patch) = inverted_elastic_fixture();
        let outcome = solve_elastic_patch(
            &source,
            patch.clone(),
            ElasticBlockLimits {
                elastic_iterations: 0,
            },
        );
        let ElasticBlockOutcome::SearchBudgetExhausted {
            reason,
            global_angle_degrees,
            diagnostics,
            witness,
            ..
        } = outcome
        else {
            panic!("zero elastic iterations must spend the budget: {outcome:?}");
        };
        assert!(!reason.is_empty());
        if std::env::var_os("EARTHMESH_CMRC_FAILURE_DIAGNOSTICS").is_none() {
            assert!(diagnostics.is_none());
        }
        // Zero iterations stop before the search starts, so the state in the
        // witness is the fixture's source mesh.
        assert_eq!(witness.mesh.mesh, source.mesh);
        assert_eq!(witness.patch, patch);
        assert_eq!(global_angle_degrees, angle_range_active(&witness.mesh.mesh),);
    }

    #[test]
    fn repairable_negative_fixture_leaves_untangle_phase() {
        let (source, patch) = inverted_elastic_fixture();
        match solve_elastic_patch(
            &source,
            patch,
            ElasticBlockLimits {
                elastic_iterations: 64,
            },
        ) {
            ElasticBlockOutcome::Certified(_) => {}
            ElasticBlockOutcome::ElasticNoImprovement { final_phase, .. }
            | ElasticBlockOutcome::SearchBudgetExhausted { final_phase, .. } => {
                assert_ne!(final_phase, ElasticBlockPhase::Untangle)
            }
            other => panic!("repairable negative fixture should enter elastic search: {other:?}"),
        }
    }

    #[test]
    fn cber_does_not_change_topology() {
        let (source, patch) = inverted_elastic_fixture();
        let triangles = source.mesh.triangles().to_vec();
        let neighbours = source.mesh.neighbours().to_vec();
        let outcome = solve_elastic_patch(
            &source,
            patch,
            ElasticBlockLimits {
                elastic_iterations: 1,
            },
        );
        if let ElasticBlockOutcome::Certified(trial) = outcome {
            assert_eq!(trial.mesh.mesh.triangles(), triangles);
            assert_eq!(trial.mesh.mesh.neighbours(), neighbours);
        }
        assert_eq!(source.mesh.triangles(), triangles);
        assert_eq!(source.mesh.neighbours(), neighbours);
    }

    #[test]
    fn untangle_energy_penalizes_crossing_edges() {
        let n = |x, y, z| normalized_point(CartesianPoint::new(x, y, z)).unwrap();
        let mesh = MeshState::from_parts(
            vec![
                CartesianPoint::new(0.0, 0.0, 0.0),
                CartesianPoint::new(0.0, 0.0, 0.0),
                n(1.0, 0.0, 0.0),
                n(0.0, 1.0, 0.0),
                n(0.7, 0.7, -1.0),
                n(0.7, 0.7, 1.0),
            ],
            vec![[0, 0, 0], [0, 0, 0], [2, 3, 4], [2, 3, 5]],
        )
        .unwrap();
        let edges = [(2, 3), (4, 5)];
        assert_eq!(
            edge_crossing_penalty(&mesh, &edges),
            edge_crossing_penalty_quadratic(&mesh, &edges)
        );
        assert!(edge_crossing_penalty(&mesh, &edges) > 0.0);
    }

    #[test]
    fn crossing_queries_preserve_order_after_reuse_and_rollover() {
        let grid = MotherGrid::generate(8).unwrap();
        let edges = guard_edges_for_faces(
            &grid.mesh,
            &grid.mesh.active_triangle_slots().collect::<Vec<_>>(),
        );
        let index = EdgeCrossingIndex::new(&grid.mesh, &edges).unwrap();
        let mut reused = EdgeCrossingQuery::new(edges.len());
        // Nonzero prior marks must never hide candidates, including at rollover.
        for generation in [0, 17, u32::MAX - 1] {
            reused.generation = generation;
            reused.seen.fill(generation);
            for &cap in index.caps.iter().step_by(7) {
                let mut fresh = EdgeCrossingQuery::new(edges.len());
                fresh.fill(&index.index, cap);
                reused.fill(&index.index, cap);
                assert_eq!(reused.candidates, fresh.candidates);
            }
        }
        for threads in [1, 2, 4] {
            let pool = rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap();
            pool.install(|| {
                let check = || {
                    let index = EdgeCrossingIndex::new(&grid.mesh, &edges).unwrap();
                    for _ in 0..3 {
                        assert_eq!(
                            index.total_penalty(&grid.mesh, &edges).to_bits(),
                            0.0_f64.to_bits()
                        );
                    }
                    assert_eq!(edge_crossing_penalty(&grid.mesh, &[]), 0.0);
                    untangle_energy_penalizes_crossing_edges();
                };
                rayon::join(check, check);
            });
        }
    }

    fn inverted_elastic_fixture() -> (HierarchyLeafMesh, ElasticPatch) {
        let grid = MotherGrid::generate(8).unwrap();
        let seed = grid.mesh.active_triangle_slots().next().unwrap();
        let site = grid.mesh.triangles()[seed][0];
        let guard_faces = grid
            .mesh
            .active_triangle_slots()
            .filter(|&face| grid.mesh.triangles()[face].contains(&site))
            .collect::<Vec<_>>();
        let fixed_compact_vertices = guard_faces
            .iter()
            .flat_map(|&face| grid.mesh.triangles()[face])
            .filter(|&candidate| candidate != site)
            .collect::<BTreeSet<_>>();
        let patch = ElasticPatch {
            domain_id: GeometryDomainId::CurrentAnnulus,
            topology: TransitionTopologyCandidate {
                component_id: 43,
                topology_id: 0,
                core_parents: Vec::new(),
                custom_transition_triangles: BTreeMap::new(),
                source_triangles: guard_faces
                    .iter()
                    .map(|&face| grid.mesh.triangles()[face])
                    .collect(),
                source_active_vertices: std::iter::once(site)
                    .chain(fixed_compact_vertices.iter().copied())
                    .collect(),
                source_degree_forecast: BTreeMap::new(),
            },
            reference_positions: grid.mesh.vertices().to_vec(),
            fixed_compact_vertices: fixed_compact_vertices.into_iter().collect(),
            movable_compact_vertices: vec![site],
            guard_faces,
            target_mode: ElasticTargetMode::TrialReference,
            target_field: ElasticTargetField::default(),
        };
        let mut source = HierarchyLeafMesh {
            mesh: grid.mesh,
            triangle_addresses: grid.triangle_addresses,
            source_vertex_slots: (0..patch.reference_positions.len())
                .map(|site| (site >= 2).then_some(site))
                .collect(),
        };
        let face = patch.guard_faces[0];
        let triangle = source.mesh.triangles()[face];
        let [u, v] = triangle
            .into_iter()
            .filter(|&candidate| candidate != site)
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let flipped = normalized_point(add_points(
            scale_point(
                cross(source.mesh.vertices()[u], source.mesh.vertices()[v]),
                -1.0,
            ),
            scale_point(
                add_points(source.mesh.vertices()[u], source.mesh.vertices()[v]),
                0.05,
            ),
        ))
        .unwrap();
        source.mesh.move_vertex(site, flipped);
        let guard_faces = patch.guard_faces.iter().copied().collect::<BTreeSet<_>>();
        assert!(!all_faces_positive(&source.mesh, &guard_faces));
        (source, patch)
    }

    fn full_finite_difference_gradient(
        mesh: &mut MeshState,
        patch: &ElasticPatch,
        phase: ElasticBlockPhase,
        initial_step: f64,
        context: &EnergyContext,
    ) -> Option<Vec<(usize, CartesianPoint)>> {
        let epsilon = finite_difference_step(initial_step);
        patch
            .movable_compact_vertices
            .iter()
            .copied()
            .map(|site| {
                let point = mesh.vertices()[site];
                let [first, second] = tangent_basis(point)?;
                let mut derivative = |direction: CartesianPoint| {
                    let plus = exponential_map(point, scale_point(direction, epsilon))?;
                    let minus = exponential_map(point, scale_point(direction, -epsilon))?;
                    mesh.move_vertex(site, plus);
                    let plus_energy = elastic_energy(mesh, patch, phase, context);
                    mesh.move_vertex(site, minus);
                    let minus_energy = elastic_energy(mesh, patch, phase, context);
                    mesh.move_vertex(site, point);
                    Some((plus_energy? - minus_energy?) / (2.0 * epsilon))
                };
                let d_first = derivative(first)?;
                let d_second = derivative(second)?;
                Some((
                    site,
                    add_points(scale_point(first, d_first), scale_point(second, d_second)),
                ))
            })
            .collect()
    }
}
