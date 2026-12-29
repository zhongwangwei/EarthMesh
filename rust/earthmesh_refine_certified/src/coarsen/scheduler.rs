use super::{
    angle_atlas::validate_spatial_context,
    component_transaction::{solve_component_transaction_at_level, CommitCertification},
    dual_repair::{DualRepairMode, DualRepairOptions},
    plan_hierarchy_components_from_parent_requirements, ComponentRollbackReport,
    ComponentTransactionLimits, ComponentTransactionOutcome, ComponentTransactionState,
    DomainQualityRejectReason, ExplicitParentRequirement, HierarchyComponent, RegionComponent,
    SpatialFaceContext,
};
use crate::{
    certificate::{AngleContractId, Certificate},
    fingerprint::mesh_fingerprint,
    mother_grid::{mother_cell_count, MotherGrid, TriangleAddress},
    outcome::FinalCertificationEvidence,
    remap::{ConservativeRemap, VoronoiRemapSource},
    requirement::{certify_final_cell_requirements_with_remap, SourceLevelField},
};
use earthmesh_mesh::MeshState;
use earthmesh_quality::{domain::QualityZone, QualityThresholds};
use rayon::prelude::*;
use std::{
    collections::{BTreeMap, BTreeSet},
    fmt::Write,
    time::Instant,
};

type ComponentQualityGate<'a> = dyn FnMut(&HierarchyComponent, &ComponentTransactionState) -> Option<DomainQualityRejectReason>
    + 'a;

#[derive(Debug, Clone, PartialEq)]
pub struct CoarseningPriority {
    pub maximum_quality_priority: f64,
    pub mean_quality_priority: f64,
    pub minimum_distance_to_target: f64,
    /// Transition descendants in the target or its protected boundary band.
    pub transition_target_overlap: usize,
    pub compression_gain: usize,
    pub estimated_quality_risk: f64,
    pub stable_component_key: String,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub struct CoarseningScheduleStats {
    pub components_considered: usize,
    pub components_committed: usize,
    pub components_rejected_for_global_hard: usize,
    pub components_rejected_for_target_quality: usize,
}

impl CoarseningScheduleStats {
    fn consider(&mut self) {
        self.components_considered = self.components_considered.saturating_add(1);
    }

    fn commit(&mut self) {
        self.components_committed = self.components_committed.saturating_add(1);
    }

    fn reject(&mut self, rejection: DomainQualityRejectReason) {
        match rejection {
            DomainQualityRejectReason::HardCertificateFailed
            | DomainQualityRejectReason::InvalidScore
            | DomainQualityRejectReason::GlobalHardViolation
            | DomainQualityRejectReason::RequirementResidual
            | DomainQualityRejectReason::TopologyResidual
            | DomainQualityRejectReason::DualResidual
            | DomainQualityRejectReason::RemapResidual => {
                self.components_rejected_for_global_hard =
                    self.components_rejected_for_global_hard.saturating_add(1);
            }
            DomainQualityRejectReason::ExportDamage(_)
            | DomainQualityRejectReason::NotStrictImprovement => {
                self.components_rejected_for_target_quality = self
                    .components_rejected_for_target_quality
                    .saturating_add(1);
            }
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElasticCmrcConfig {
    pub angle_contract: AngleContractId,
    pub max_level: usize,
    pub max_adjacent_level_delta: usize,
    pub initial_transition_rings: usize,
    pub maximum_transition_rings: usize,
    pub topology_states_per_component: usize,
    pub elastic_iterations_per_topology: usize,
    pub interval_boxes_per_component: usize,
    pub total_transition_states: usize,
    pub allow_safe_fallback: bool,
    /// After a candidate fails at a face, widen the transition there before
    /// the search goes on (guide 11.122). Off, the search goes on in its own
    /// order, which does not depend on where a candidate failed -- what the
    /// scale-invariance test compares across scales.
    pub retry_at_failure: bool,
    pub dual_repair: DualRepairOptions,
    pub quality_thresholds: QualityThresholds,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ComponentOutcomeKind {
    Certified,
    RejectedForQuality,
    NoTopology,
    ElasticNoImprovement,
    SearchBudgetExhausted,
    RequiresWiderHalo,
    NotCertifiable,
    PromotedToFine,
}

impl ComponentOutcomeKind {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Certified => "certified",
            Self::RejectedForQuality => "rejected_for_quality",
            Self::NoTopology => "no_topology",
            Self::ElasticNoImprovement => "elastic_no_improvement",
            Self::SearchBudgetExhausted => "search_budget_exhausted",
            Self::RequiresWiderHalo => "requires_wider_halo",
            Self::NotCertifiable => "not_certifiable",
            Self::PromotedToFine => "promoted_to_fine",
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ElasticComponentRecord {
    pub component_id: u64,
    pub source_level: usize,
    pub target_level: usize,
    pub parent_count: usize,
    pub core_parent_count: usize,
    pub transition_parent_count: usize,
    pub core_vertices_removed: usize,
    pub topology_states: usize,
    pub elastic_iterations: usize,
    pub interval_boxes: usize,
    pub transition_ring_width: usize,
    pub outcome: ComponentOutcomeKind,
    pub reason: Option<String>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ElasticLevelReport {
    pub source_level: usize,
    pub target_level: usize,
    pub components_total: usize,
    pub components_committed: usize,
    pub components_promoted: usize,
    pub components_exhausted: usize,
    pub components_rejected_for_global_hard: usize,
    pub components_rejected_for_target_quality: usize,
    pub delivered_histogram: BTreeMap<usize, usize>,
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ElasticCmrcReport {
    pub initial_faces: usize,
    pub final_faces: usize,
    pub initial_vertices: usize,
    pub final_vertices: usize,
    pub requested_histogram: BTreeMap<usize, usize>,
    pub delivered_histogram: BTreeMap<usize, usize>,
    pub components_total: usize,
    pub components_committed: usize,
    pub components_promoted: usize,
    pub components_exhausted: usize,
    pub components_rejected_for_global_hard: usize,
    pub components_rejected_for_target_quality: usize,
    pub total_topology_states: usize,
    pub total_elastic_iterations: usize,
    pub total_interval_boxes: usize,
    pub core_vertices_removed: usize,
    pub search_complete: bool,
    pub levels: Vec<ElasticLevelReport>,
    pub components: Vec<ElasticComponentRecord>,
}

#[derive(Debug, Clone, PartialEq)]
pub struct ElasticCmrcResult {
    pub state: ComponentTransactionState,
    pub report: ElasticCmrcReport,
    /// The remap from the source mother to `state`'s mesh, certified at the
    /// end of the last level that committed a component; `None` when
    /// nothing was committed.
    pub final_remap: Option<ConservativeRemap>,
}

#[derive(Debug, Clone, PartialEq)]
pub enum ElasticCmrcOutcome {
    Completed(Box<ElasticCmrcResult>),
    NotCertifiable { reason: String },
    InvalidInput { reason: String },
}

/// Reorder an existing component family from low-priority exterior work toward
/// the protected target. The component set is unchanged.
pub fn sort_components_outside_in(
    source: &MotherGrid,
    components: &mut [HierarchyComponent],
    face_context: &BTreeMap<usize, SpatialFaceContext>,
) -> Result<Vec<CoarseningPriority>, String> {
    if components.is_empty() {
        return Ok(Vec::new());
    }
    let coarse_n = components[0]
        .parents
        .first()
        .ok_or_else(|| "outside-in component has no parents".to_string())?
        .n;
    let mut owners = BTreeMap::new();
    let mut transition_parents = Vec::with_capacity(components.len());
    for (component_index, component) in components.iter().enumerate() {
        if component.parents.is_empty()
            || component.parents.iter().any(|parent| parent.n != coarse_n)
        {
            return Err("outside-in components must have non-empty parents at one level".into());
        }
        for &parent in &component.parents {
            if owners.insert(parent, component_index).is_some() {
                return Err(format!("outside-in parent {parent:?} has multiple owners"));
            }
        }
        let transitions = component
            .transition_parents
            .iter()
            .copied()
            .collect::<BTreeSet<_>>();
        if transitions
            .iter()
            .any(|parent| parent.n != coarse_n || !component.parents.contains(parent))
        {
            return Err(format!(
                "outside-in component {:?} has an invalid transition parent",
                component.parents
            ));
        }
        transition_parents.push(transitions);
    }

    #[derive(Clone, Copy)]
    struct Aggregate {
        maximum: f64,
        sum: f64,
        samples: usize,
        minimum_distance: f64,
        protected_transition_overlap: usize,
    }
    let mut aggregates = vec![
        Aggregate {
            maximum: 0.0,
            sum: 0.0,
            samples: 0,
            minimum_distance: f64::INFINITY,
            protected_transition_overlap: 0,
        };
        components.len()
    ];
    for face in source.mesh.active_triangle_slots() {
        let context = face_context
            .get(&face)
            .ok_or_else(|| format!("outside-in scheduler is missing context for face {face}"))?;
        validate_spatial_context(face, context)?;
        let mut parent = source
            .triangle_addresses
            .get(face)
            .copied()
            .flatten()
            .ok_or_else(|| format!("outside-in source face {face} has no hierarchy address"))?;
        while parent.n > coarse_n {
            parent = parent.parent_2_to_1().ok_or_else(|| {
                format!("outside-in face {face} cannot reach parent level {coarse_n}")
            })?;
        }
        if parent.n != coarse_n {
            return Err(format!(
                "outside-in face {face} subdivision {} is below component subdivision {coarse_n}",
                parent.n
            ));
        }
        let Some(&component_index) = owners.get(&parent) else {
            continue;
        };
        let aggregate = &mut aggregates[component_index];
        aggregate.maximum = aggregate.maximum.max(context.quality.maximum_priority);
        aggregate.sum += context.quality.mean_priority;
        aggregate.samples += 1;
        aggregate.minimum_distance = aggregate
            .minimum_distance
            .min(context.quality.minimum_distance_to_target);
        if transition_parents[component_index].contains(&parent)
            && matches!(
                context.quality.zone,
                QualityZone::TargetCore | QualityZone::BoundaryProtection
            )
        {
            aggregate.protected_transition_overlap += 1;
        }
    }

    let mut ranked = components
        .iter()
        .cloned()
        .zip(aggregates)
        .map(|(component, aggregate)| {
            if aggregate.samples == 0 {
                return Err(format!(
                    "outside-in component {:?} has no source descendants",
                    component.parents
                ));
            }
            let mean = aggregate.sum / aggregate.samples as f64;
            let priority = CoarseningPriority {
                maximum_quality_priority: aggregate.maximum,
                mean_quality_priority: mean,
                minimum_distance_to_target: aggregate.minimum_distance,
                transition_target_overlap: aggregate.protected_transition_overlap,
                compression_gain: component.parents.len().saturating_mul(3),
                estimated_quality_risk: mean,
                stable_component_key: stable_component_key(&component),
            };
            Ok((component, priority))
        })
        .collect::<Result<Vec<_>, String>>()?;
    ranked.sort_by(|left, right| compare_coarsening_priority(&left.1, &right.1));
    for (slot, (component, _)) in components.iter_mut().zip(&ranked) {
        *slot = component.clone();
    }
    Ok(ranked.into_iter().map(|(_, priority)| priority).collect())
}

fn compare_coarsening_priority(
    left: &CoarseningPriority,
    right: &CoarseningPriority,
) -> std::cmp::Ordering {
    left.maximum_quality_priority
        .total_cmp(&right.maximum_quality_priority)
        .then_with(|| {
            right
                .minimum_distance_to_target
                .total_cmp(&left.minimum_distance_to_target)
        })
        .then_with(|| {
            left.transition_target_overlap
                .cmp(&right.transition_target_overlap)
        })
        .then_with(|| right.compression_gain.cmp(&left.compression_gain))
        .then_with(|| {
            left.estimated_quality_risk
                .total_cmp(&right.estimated_quality_risk)
        })
        .then_with(|| left.stable_component_key.cmp(&right.stable_component_key))
}

fn stable_component_key(component: &HierarchyComponent) -> String {
    let mut key = String::new();
    for parent in &component.parents {
        let orientation = match parent.orientation {
            crate::mother_grid::TriangleOrientation::Up => 'u',
            crate::mother_grid::TriangleOrientation::Down => 'd',
        };
        write!(
            key,
            "{:02}/{}/{}/{}/{};",
            parent.base_face, parent.n, parent.i, parent.j, orientation
        )
        .expect("writing to String cannot fail");
    }
    key
}

pub fn run_elastic_component_epochs(
    grid: MotherGrid,
    source_mesh: &MeshState,
    source_levels: &SourceLevelField,
    required_levels: &[usize],
    config: &ElasticCmrcConfig,
) -> ElasticCmrcOutcome {
    run_elastic_component_epochs_ref(&grid, source_mesh, source_levels, required_levels, config)
}

pub fn run_elastic_component_epochs_ref(
    grid: &MotherGrid,
    source_mesh: &MeshState,
    source_levels: &SourceLevelField,
    required_levels: &[usize],
    config: &ElasticCmrcConfig,
) -> ElasticCmrcOutcome {
    run_elastic_component_epochs_impl(
        grid,
        source_mesh,
        source_levels,
        required_levels,
        None,
        None,
        config,
        None,
    )
}

/// A run on a built region (design B1): the base faces built at the finest
/// level (R and its frame F), the settled blocks, and the scope of the
/// region's transactions. Settled parents coarsen with the component that
/// reaches them and are counted, never built.
pub struct RegionEpochs {
    pub built_bases: BTreeSet<TriangleAddress>,
    pub settled: super::SettledRegion,
    pub scope: super::RegionScope,
}

/// `run_elastic_component_epochs` on a built region: `grid` is the finest
/// mother built over `region.built_bases`; `source_mesh`, `source_levels` and
/// `required_levels` describe its cells. Counts, histograms and component
/// records include the settled region as the whole sphere's would.
pub fn run_region_component_epochs(
    grid: &MotherGrid,
    source_mesh: &MeshState,
    source_levels: &SourceLevelField,
    required_levels: &[usize],
    config: &ElasticCmrcConfig,
    region: &RegionEpochs,
) -> ElasticCmrcOutcome {
    run_elastic_component_epochs_impl(
        grid,
        source_mesh,
        source_levels,
        required_levels,
        None,
        None,
        config,
        Some(region),
    )
}

pub fn run_elastic_component_epochs_with_quality_context<F>(
    grid: MotherGrid,
    source_mesh: &MeshState,
    source_levels: &SourceLevelField,
    required_levels: &[usize],
    face_context: &BTreeMap<usize, SpatialFaceContext>,
    mut quality_gate: F,
    config: &ElasticCmrcConfig,
) -> ElasticCmrcOutcome
where
    F: FnMut(&HierarchyComponent, &ComponentTransactionState) -> Option<DomainQualityRejectReason>,
{
    run_elastic_component_epochs_impl(
        &grid,
        source_mesh,
        source_levels,
        required_levels,
        Some(face_context),
        Some(&mut quality_gate),
        config,
        None,
    )
}

#[allow(clippy::too_many_arguments)]
fn run_elastic_component_epochs_impl(
    grid: &MotherGrid,
    source_mesh: &MeshState,
    source_levels: &SourceLevelField,
    required_levels: &[usize],
    face_context: Option<&BTreeMap<usize, SpatialFaceContext>>,
    mut quality_gate: Option<&mut ComponentQualityGate<'_>>,
    config: &ElasticCmrcConfig,
    region: Option<&RegionEpochs>,
) -> ElasticCmrcOutcome {
    if let Err(reason) = validate_inputs(grid, source_mesh, source_levels, required_levels, config)
    {
        return ElasticCmrcOutcome::InvalidInput { reason };
    }
    if region.is_some() && (grid.region.is_none() || face_context.is_some()) {
        return ElasticCmrcOutcome::InvalidInput {
            reason: "a region run needs a built region and no spatial context".into(),
        };
    }
    let mut state = match ComponentTransactionState::new(grid, config.max_level) {
        Ok(state) => state,
        Err(reason) => return ElasticCmrcOutcome::InvalidInput { reason },
    };
    let dual_repair = config.dual_repair.resolve_with_env();
    let source_remap = match &grid.region {
        Some(built) if region.is_some() => {
            VoronoiRemapSource::new_region(&grid.mesh, built.outer_boundary())
        }
        _ => VoronoiRemapSource::new(&grid.mesh),
    };
    // Whether any component committed: the remap the delivery needs is
    // made once, after the last level, when one did (guide 11.145).
    let mut committed_any = false;
    // The settled region: its finest interior vertices, counted, and its
    // current level (it coarsens with the component that reaches it).
    let settled_vertices =
        |n: usize| region.map_or(0, |region| region.settled.interior_vertices_at_level(n));
    let settled_faces = |n: usize| region.map_or(0, |region| region.settled.faces_at_level(n));
    let mut settled_level = config.max_level;
    let initial_faces = grid.mesh.triangle_count() + settled_faces(grid.subdivision);
    let initial_vertices = grid.mesh.vertex_count() + settled_vertices(grid.subdivision);
    let mut remaining_topology_states = config.total_transition_states;
    let mut next_component_id = 0u64;
    // The level field's own sites, which `validate_inputs` matched with the
    // grid's: each component's preflight then sees the very same list.
    let source_active_sites = source_levels.active_sites();
    let mut report = ElasticCmrcReport {
        initial_faces,
        final_faces: initial_faces,
        initial_vertices,
        final_vertices: initial_vertices,
        requested_histogram: with_settled(
            histogram(
                grid.mesh
                    .active_vertex_slots()
                    .map(|site| required_levels[site]),
            ),
            0,
            settled_vertices(grid.subdivision),
        ),
        delivered_histogram: with_settled(
            histogram(state.target_levels().unwrap().levels().iter().copied()),
            config.max_level,
            settled_vertices(grid.subdivision),
        ),
        components_total: 0,
        components_committed: 0,
        components_promoted: 0,
        components_exhausted: 0,
        components_rejected_for_global_hard: 0,
        components_rejected_for_target_quality: 0,
        total_topology_states: 0,
        total_elastic_iterations: 0,
        total_interval_boxes: 0,
        core_vertices_removed: 0,
        search_complete: true,
        levels: Vec::new(),
        components: Vec::new(),
    };

    for source_level in (1..=config.max_level).rev() {
        let timing_enabled = std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
        let level_started = Instant::now();
        let target_level = source_level - 1;
        let shift = config.max_level - source_level;
        let fine_n = grid.subdivision >> shift;
        let owned_level_grid;
        let level_grid = if fine_n == grid.subdivision {
            grid
        } else {
            let generated = match region {
                None => MotherGrid::generate(fine_n),
                Some(region) => crate::mother_grid::region::descendant_faces(
                    region.built_bases.iter().copied(),
                    fine_n,
                )
                .and_then(|faces| MotherGrid::generate_faces(fine_n, faces)),
            };
            owned_level_grid = match generated {
                Ok(grid) => grid,
                Err(reason) => return ElasticCmrcOutcome::InvalidInput { reason },
            };
            &owned_level_grid
        };
        // An empty settled region -- the built region closed round the
        // sphere -- has no level to keep.
        if region.is_some_and(|region| !region.settled.is_empty()) && settled_level != source_level
        {
            return ElasticCmrcOutcome::NotCertifiable {
                reason: format!(
                    "the settled region stayed at level {settled_level}: the component that \
                     reaches it did not coarsen, and a built region cannot represent a settled \
                     face finer than the base"
                ),
            };
        }
        let level_source_slots = match state.level_source_slots(grid, level_grid) {
            Ok(slots) => slots,
            Err(reason) => return ElasticCmrcOutcome::InvalidInput { reason },
        };
        let requirements = match region {
            None => explicit_parent_requirements(grid, &state, level_grid, required_levels),
            Some(_) => region_parent_requirements(grid, &state, level_grid, required_levels),
        };
        let requirements = match requirements {
            Ok(requirements) => requirements,
            Err(reason) => return ElasticCmrcOutcome::InvalidInput { reason },
        };
        let components = match region {
            None => {
                let mut plan = match plan_hierarchy_components_from_parent_requirements(
                    level_grid,
                    &requirements,
                    target_level,
                    config.initial_transition_rings,
                ) {
                    Ok(plan) => plan,
                    Err(reason) => return ElasticCmrcOutcome::InvalidInput { reason },
                };
                if let Some(face_context) = face_context {
                    if let Err(reason) =
                        sort_components_outside_in(grid, &mut plan.components, face_context)
                    {
                        return ElasticCmrcOutcome::InvalidInput { reason };
                    }
                } else {
                    sort_components(
                        &mut plan.components,
                        &plan.parent_requirements,
                        target_level,
                    );
                }
                plan.components
                    .into_iter()
                    .map(|component| RegionComponent {
                        component,
                        implicit: None,
                    })
                    .collect::<Vec<_>>()
            }
            Some(region) => {
                let mut plan = match super::plan_region_components(
                    level_grid,
                    &requirements,
                    &region.settled,
                    target_level,
                    config.initial_transition_rings,
                ) {
                    Ok(plan) => plan,
                    Err(reason) => return ElasticCmrcOutcome::InvalidInput { reason },
                };
                super::sort_region_components(
                    &mut plan.components,
                    &plan.parent_requirements,
                    target_level,
                );
                plan.components
            }
        };
        let components_total = components.len();
        let mut transition_components_remaining = components
            .iter()
            .filter(|component| !component.component.transition_parents.is_empty())
            .count();
        let mut committed = 0usize;
        let mut promoted = 0usize;
        let mut exhausted = 0usize;
        let mut quality_stats = CoarseningScheduleStats::default();
        let planning_elapsed = level_started.elapsed();
        let components_started = Instant::now();

        for RegionComponent {
            mut component,
            implicit,
        } in components
        {
            let (parent_count, core_parent_count) = (
                component.parents.len() + implicit.as_ref().map_or(0, |core| core.parents),
                component.core_parents.len() + implicit.as_ref().map_or(0, |core| core.parents),
            );
            // Settled vertices strictly inside the region drop out when the
            // component that reaches them condenses its core.
            let implicit_vertices_removed = implicit.as_ref().map_or(0, |_| {
                settled_vertices(fine_n) - settled_vertices(fine_n / 2)
            });
            component.id = next_component_id;
            next_component_id = next_component_id.saturating_add(1);
            if quality_gate.is_some() {
                quality_stats.consider();
            }
            let topology_states = if component.transition_parents.is_empty() {
                0
            } else {
                let fair_share =
                    remaining_topology_states.div_ceil(transition_components_remaining);
                transition_components_remaining -= 1;
                config.topology_states_per_component.min(fair_share)
            };
            let limits = ComponentTransactionLimits {
                topology_states,
                elastic_iterations: config.elastic_iterations_per_topology,
                interval_boxes: config.interval_boxes_per_component,
                halo_expansions: config
                    .maximum_transition_rings
                    .saturating_sub(config.initial_transition_rings),
                retry_at_failure: config.retry_at_failure,
            };
            let before_quality_state = quality_gate.is_some().then(|| state.clone());
            let outcome = solve_component_transaction_at_level(
                grid,
                &source_remap,
                source_levels,
                &mut state,
                level_grid,
                source_active_sites,
                &level_source_slots,
                &component,
                target_level,
                config.max_adjacent_level_delta,
                limits,
                config.angle_contract,
                region.map(|region| &region.scope),
                // Each commit certifies what it changed; the level is
                // certified whole below (guide 11.143).
                CommitCertification::Changed,
                dual_repair,
                &config.quality_thresholds,
            );
            let mut component_record = match outcome {
                ComponentTransactionOutcome::Certified(commit) => {
                    // A gate reads the whole mesh, which a commit built in a
                    // window leaves to be rebuilt (guide 11.146).
                    if quality_gate.is_some() {
                        if let Err(reason) = state.refresh(grid) {
                            return ElasticCmrcOutcome::InvalidInput { reason };
                        }
                    }
                    let rejection = quality_gate
                        .as_mut()
                        .and_then(|gate| gate(&component, &state));
                    if let Some(rejection) = rejection {
                        state = before_quality_state.expect("quality gate snapshots the state");
                        quality_stats.reject(rejection);
                        ElasticComponentRecord {
                            component_id: component.id,
                            source_level,
                            target_level,
                            parent_count: component.parents.len(),
                            core_parent_count: component.core_parents.len(),
                            transition_parent_count: component.transition_parents.len(),
                            core_vertices_removed: 0,
                            topology_states: commit.topology_states,
                            elastic_iterations: commit.elastic_iterations,
                            interval_boxes: commit.interval_boxes,
                            transition_ring_width: config.initial_transition_rings
                                + commit.halo_expansions,
                            outcome: ComponentOutcomeKind::RejectedForQuality,
                            reason: Some(format!("{rejection:?}")),
                        }
                    } else {
                        if quality_gate.is_some() {
                            quality_stats.commit();
                        }
                        committed += 1;
                        report.components_committed += 1;
                        report.core_vertices_removed +=
                            commit.core_vertices_removed + implicit_vertices_removed;
                        if implicit.is_some() {
                            settled_level = target_level;
                        }
                        report.total_topology_states += commit.topology_states;
                        report.total_elastic_iterations += commit.elastic_iterations;
                        report.total_interval_boxes += commit.interval_boxes;
                        remaining_topology_states =
                            remaining_topology_states.saturating_sub(commit.topology_states);
                        ElasticComponentRecord {
                            component_id: component.id,
                            source_level,
                            target_level,
                            parent_count: component.parents.len(),
                            core_parent_count: component.core_parents.len(),
                            transition_parent_count: component.transition_parents.len(),
                            core_vertices_removed: commit.core_vertices_removed
                                + implicit_vertices_removed,
                            topology_states: commit.topology_states,
                            elastic_iterations: commit.elastic_iterations,
                            interval_boxes: commit.interval_boxes,
                            transition_ring_width: config.initial_transition_rings
                                + commit.halo_expansions,
                            outcome: ComponentOutcomeKind::Certified,
                            reason: None,
                        }
                    }
                }
                ComponentTransactionOutcome::InvalidInput(rollback) => {
                    return ElasticCmrcOutcome::InvalidInput {
                        reason: format!(
                            "component {} at {source_level}->{target_level}: {}",
                            component.id, rollback.reason
                        ),
                    };
                }
                ComponentTransactionOutcome::NoTopology(rollback) => rollback_record(
                    &component,
                    source_level,
                    target_level,
                    config.initial_transition_rings,
                    ComponentOutcomeKind::NoTopology,
                    rollback,
                ),
                ComponentTransactionOutcome::ElasticNoImprovement(rollback) => rollback_record(
                    &component,
                    source_level,
                    target_level,
                    config.initial_transition_rings,
                    ComponentOutcomeKind::ElasticNoImprovement,
                    rollback,
                ),
                ComponentTransactionOutcome::SearchBudgetExhausted(rollback) => {
                    exhausted += 1;
                    report.components_exhausted += 1;
                    report.search_complete = false;
                    rollback_record(
                        &component,
                        source_level,
                        target_level,
                        config.initial_transition_rings,
                        ComponentOutcomeKind::SearchBudgetExhausted,
                        rollback,
                    )
                }
                ComponentTransactionOutcome::RequiresWiderHalo(rollback) => rollback_record(
                    &component,
                    source_level,
                    target_level,
                    config.initial_transition_rings,
                    ComponentOutcomeKind::RequiresWiderHalo,
                    rollback,
                ),
                ComponentTransactionOutcome::NotCertifiable(rollback) => rollback_record(
                    &component,
                    source_level,
                    target_level,
                    config.initial_transition_rings,
                    ComponentOutcomeKind::NotCertifiable,
                    rollback,
                ),
            };
            // Settled parents belong to the component as listed ones do.
            component_record.parent_count = parent_count;
            component_record.core_parent_count = core_parent_count;
            if component_record.outcome != ComponentOutcomeKind::Certified {
                // The settled region cannot be delivered at an uncoarsened level,
                // including when this is the final epoch.
                if implicit.is_some() {
                    return ElasticCmrcOutcome::NotCertifiable {
                        reason: format!(
                            "component {} at {source_level}->{target_level}: outcome={}; {}; \
                             settled region stayed at level {settled_level}; \
                             cannot deliver a settled face finer than the base",
                            component_record.component_id,
                            component_record.outcome.as_str(),
                            component_record
                                .reason
                                .as_deref()
                                .unwrap_or("no failure reason"),
                        ),
                    };
                }
                promoted += 1;
                report.components_promoted += 1;
                report.total_topology_states += component_record.topology_states;
                report.total_elastic_iterations += component_record.elastic_iterations;
                report.total_interval_boxes += component_record.interval_boxes;
                remaining_topology_states =
                    remaining_topology_states.saturating_sub(component_record.topology_states);
            }
            report.components.push(component_record);
        }
        let components_elapsed = components_started.elapsed();
        let certification_started = Instant::now();
        report.components_total += components_total;
        report.components_rejected_for_global_hard +=
            quality_stats.components_rejected_for_global_hard;
        report.components_rejected_for_target_quality +=
            quality_stats.components_rejected_for_target_quality;
        // Every commit certified only the faces and cells it changed, so the
        // level's geometry is certified whole here, once (guide 11.143);
        // commits built in windows left the whole mesh to be rebuilt, once,
        // now (guide 11.146).
        if let Err(reason) = state.refresh(grid) {
            return ElasticCmrcOutcome::InvalidInput { reason };
        }
        if let Err(reason) = certify_stage_geometry(
            grid,
            &state,
            config.angle_contract,
            region.map(|region| &region.scope),
        ) {
            return ElasticCmrcOutcome::NotCertifiable {
                reason: format!("stage {source_level}->{target_level}: {reason}"),
            };
        }
        committed_any |= committed > 0;
        let certification_elapsed = certification_started.elapsed();
        if timing_enabled {
            eprintln!(
                "earthmesh_cli: cmrc_timing phase=elastic_level source_level={source_level} target_level={target_level} planning_ms={} components_ms={} certification_ms={} total_ms={}{}",
                planning_elapsed.as_millis(),
                components_elapsed.as_millis(),
                certification_elapsed.as_millis(),
                level_started.elapsed().as_millis(),
                crate::construction::format_cmrc_memory_suffix()
            );
        }
        let delivered_histogram = match state.target_levels() {
            Ok(levels) => with_settled(
                histogram(levels.levels().iter().copied()),
                settled_level,
                settled_vertices(grid.subdivision >> (config.max_level - settled_level)),
            ),
            Err(reason) => return ElasticCmrcOutcome::InvalidInput { reason },
        };
        report.levels.push(ElasticLevelReport {
            source_level,
            target_level,
            components_total,
            components_committed: committed,
            components_promoted: promoted,
            components_exhausted: exhausted,
            components_rejected_for_global_hard: quality_stats.components_rejected_for_global_hard,
            components_rejected_for_target_quality: quality_stats
                .components_rejected_for_target_quality,
            delivered_histogram: delivered_histogram.clone(),
        });
        report.delivered_histogram = delivered_histogram;
    }

    let mut post_repair_remap: Option<ConservativeRemap> = None;
    if committed_any && dual_repair.mode == DualRepairMode::WholeMeshCoupled {
        let timing_enabled = std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
        let edge_sites = region
            .map(|region| region.scope.geometry_scope(grid, state.mesh()).edge_sites)
            .unwrap_or_default();
        let mut working_mesh = state.mesh().mesh.clone();
        let pre_repair_mesh = working_mesh.clone();
        let n_verts = working_mesh.vertices().len();
        let mut site_cell_id: Vec<Option<usize>> = vec![None; n_verts];
        let mut site_delivered_level: Vec<Option<usize>> = vec![None; n_verts];
        let mut site_certifies: Vec<bool> = vec![false; n_verts];
        {
            let source_slots = &state.mesh().source_vertex_slots;
            let delivered = state.source_delivered_levels();
            for (id, site) in working_mesh.active_vertex_slots().enumerate() {
                site_cell_id[site] = Some(id);
                site_delivered_level[site] = source_slots
                    .get(site)
                    .copied()
                    .flatten()
                    .and_then(|source| delivered.get(source).copied().flatten());
                site_certifies[site] =
                    region.is_none_or(|region| region.scope.certifies(state.mesh(), site));
            }
        }
        // Build fixed_sites:
        // - Always freeze edge_sites.
        // - For regional/on-demand builds, freeze non-certified frame sites and sites
        //   sharing a triangle with any edge_site so the frame border stays exact.
        // - Keep only deep-core max_level sites (> MAX_LEVEL_TRANSITION_RINGS hops from
        //   any coarser site) frozen; allow the outer max_level transition halo to ease
        //   gradually into coarser levels while certify_local enforces delivered >= required.
        let mut hard_fixed_sites = edge_sites.clone();
        let mut fixed_sites = BTreeSet::new();
        {
            let mut vertex_neighbors: Vec<Vec<usize>> = vec![Vec::new(); n_verts];
            for face in working_mesh.active_triangle_slots() {
                let tri = working_mesh.triangles()[face];
                let touches_edge = tri.iter().any(|v| edge_sites.contains(v));
                if region.is_some() && touches_edge {
                    for &v in &tri {
                        hard_fixed_sites.insert(v);
                    }
                }
                for &a in &tri {
                    for &b in &tri {
                        if a != b {
                            vertex_neighbors[a].push(b);
                        }
                    }
                }
            }
            if region.is_some() {
                for site in working_mesh.active_vertex_slots() {
                    if !site_certifies[site] {
                        hard_fixed_sites.insert(site);
                    }
                }
            }
            fixed_sites.extend(hard_fixed_sites.iter().copied());
            let seeds: Vec<usize> = working_mesh
                .active_vertex_slots()
                .filter(|&site| {
                    site_delivered_level[site].is_some_and(|lvl| lvl < config.max_level)
                })
                .collect();
            let dist = super::dual_repair::weighted_transition_distances(
                &vertex_neighbors,
                &site_delivered_level,
                seeds,
                super::dual_repair::MAX_WEIGHTED_BAND_DISTANCE,
            );
            for site in working_mesh.active_vertex_slots() {
                if !edge_sites.contains(&site)
                    && site_delivered_level[site] == Some(config.max_level)
                    && dist[site] > super::dual_repair::MAX_WEIGHTED_BAND_DISTANCE
                {
                    fixed_sites.insert(site);
                }
            }
        }
        let whole_cells = region.map_or_else(
            || working_mesh.active_vertex_slots().count(),
            |region| region.scope.whole_cells(),
        );
        let adj_limit = super::dual_repair::effective_adj_ratio_limit(
            super::dual_repair::max_adjacent_resolution_ratio(&working_mesh, &edge_sites),
            &config.quality_thresholds,
        );
        let internal_cert = Certificate::internal_for(config.angle_contract);
        let final_cert = Certificate::final_delivery_for(config.angle_contract);
        let mut certify_local = |candidate: &MeshState,
                                 changed_faces: &[usize]|
         -> Result<(), String> {
            if changed_faces.is_empty() {
                return Ok(());
            }
            let face_set: BTreeSet<usize> = changed_faces.iter().copied().collect();
            internal_cert
                .verify_geometry_region_within(candidate, &face_set, &edge_sites)
                .map_err(|error| format!("internal geometry: {error:?}"))?;
            final_cert
                .verify_geometry_region_within(candidate, &face_set, &edge_sites)
                .map_err(|error| format!("final geometry: {error:?}"))?;
            let sites = candidate.sites_touching(&face_set);
            let mut cells = Vec::new();
            let mut ids = Vec::new();
            for (site, seed_face) in sites {
                if site_certifies.get(site).copied().unwrap_or(false) {
                    if let Some(id) = site_cell_id.get(site).copied().flatten() {
                        cells.push((site, seed_face));
                        ids.push(id);
                    }
                }
            }
            if !cells.is_empty() {
                let remap = source_remap.remap_sites_to(candidate, &cells, ids, whole_cells)?;
                let cert =
                    remap.certify_spherical_overlap(source_levels.levels().len(), whole_cells);
                if !cert.is_certified() {
                    return Err(format!(
                        "Voronoi overlap remap failed certification: negative={}, bad_rows={}, bad_lineage={}, constant_error={}, area_error={}, tolerance={}",
                        cert.negative_weights(),
                        cert.bad_row_sums(),
                        cert.bad_lineage_rows(),
                        cert.constant_closure_error(),
                        cert.global_area_closure_error(),
                        cert.closure_tolerance(),
                    ));
                }
                for (row, &(site, _)) in remap.rows().iter().zip(&cells) {
                    let (required, _) =
                        crate::requirement::row_required_level(row, source_levels.levels())
                            .map_err(|reason| reason.to_string())?;
                    if site_delivered_level[site].is_none_or(|delivered| delivered < required) {
                        return Err(format!(
                            "site {site} delivered level {:?} < required {required}",
                            site_delivered_level[site]
                        ));
                    }
                }
            }
            Ok(())
        };
        let pre_summary = super::dual_repair::dual_quality_summary(
            &working_mesh,
            &edge_sites,
            &config.quality_thresholds,
        );
        let mut accepted = 0usize;
        let mut best_attempt: Option<((usize, i64), usize, earthmesh_mesh::MeshState)> = None;
        let attempts = [
            (4usize, 25usize, 15usize, true, 1.0_f64),
            (2, 20, 12, true, 0.6),
            (1, 40, 20, false, 1.0),
            (0, 0, 0, false, 1.0),
        ];
        for (attempt_idx, &(macro_cycles, spring_iters, cvt_iters, allow_flips, step_scale)) in
            attempts.iter().enumerate()
        {
            if attempt_idx > 0 {
                working_mesh = pre_repair_mesh.clone();
            }
            let (stage_a_moves, stage_a_flips) =
                super::dual_repair::relax_transition_zones_whole_mesh(
                    &mut working_mesh,
                    &edge_sites,
                    &fixed_sites,
                    &site_delivered_level,
                    config.angle_contract,
                    macro_cycles,
                    spring_iters,
                    cvt_iters,
                    allow_flips,
                    step_scale,
                    timing_enabled,
                    &mut certify_local,
                );
            let mut stage_b_thresholds = config.quality_thresholds;
            if stage_a_moves > 0 || stage_a_flips > 0 {
                if let Some(stage_a_adj) =
                    super::dual_repair::max_adjacent_resolution_ratio(&working_mesh, &edge_sites)
                {
                    stage_b_thresholds.max_adjacent_resolution_ratio_warn = (stage_a_adj + 0.015)
                        .min(config.quality_thresholds.max_adjacent_resolution_ratio_warn);
                }
            }
            let stage_b_moves = if stage_a_moves > 0 || stage_a_flips > 0 {
                super::dual_repair::repair_dual_edges_post_relaxation_with_hard_fixed(
                    &mut working_mesh,
                    &edge_sites,
                    &fixed_sites,
                    &hard_fixed_sites,
                    config.angle_contract,
                    &stage_b_thresholds,
                    timing_enabled,
                    &mut certify_local,
                )
            } else {
                super::dual_repair::repair_dual_edges_whole_mesh_with_hard_fixed(
                    &mut working_mesh,
                    &edge_sites,
                    &fixed_sites,
                    &hard_fixed_sites,
                    config.angle_contract,
                    &stage_b_thresholds,
                    timing_enabled,
                    &mut certify_local,
                )
            };
            let stage_c_adj_cap =
                super::dual_repair::max_adjacent_resolution_ratio(&working_mesh, &edge_sites)
                    .map_or(adj_limit, |a| a.min(adj_limit));
            let stage_c_moves = super::dual_repair::polish_cvt_strict_whole_mesh(
                &mut working_mesh,
                &edge_sites,
                &fixed_sites,
                &site_delivered_level,
                config.angle_contract,
                &config.quality_thresholds,
                stage_c_adj_cap,
                timing_enabled,
                &mut certify_local,
            );
            let post_summary = super::dual_repair::dual_quality_summary(
                &working_mesh,
                &edge_sites,
                &config.quality_thresholds,
            );
            let is_relaxed = macro_cycles > 0 && (spring_iters > 0 || cvt_iters > 0 || allow_flips);
            let (non_regressing, zero_warnings, rank_key) = match (pre_summary, post_summary) {
                (Some(pre), Some(post)) => {
                    let total_w = post.ratio_warnings + post.cv_warnings + post.adj_warnings;
                    let nr = post.ratio_warnings <= pre.ratio_warnings
                        && post.cv_warnings <= pre.cv_warnings
                        && post.adj_warnings <= pre.adj_warnings
                        && post.max_adj <= adj_limit;
                    let zw = total_w == 0 && post.max_adj <= adj_limit;
                    (nr, zw, (total_w, (post.max_adj * 1.0e6).round() as i64))
                }
                _ => (false, false, (usize::MAX, i64::MAX)),
            };
            let short_circuit = if is_relaxed {
                zero_warnings
            } else {
                non_regressing
            };
            if timing_enabled {
                eprintln!(
                    "earthmesh_cli: cmrc_detail phase=post_epoch_relax_attempt idx={attempt_idx} \
                     cycles={macro_cycles} spring={spring_iters} cvt={cvt_iters} flips={stage_a_flips} scale={step_scale:.2} \
                     moves=({stage_a_moves},{stage_b_moves},{stage_c_moves}) \
                     non_regressing={non_regressing} zero_warnings={zero_warnings} \
                     pre={pre_summary:?} post={post_summary:?}"
                );
            }
            if non_regressing
                && best_attempt
                    .as_ref()
                    .is_none_or(|(best_key, _, _)| rank_key < *best_key)
            {
                best_attempt = Some((
                    rank_key,
                    stage_a_moves + stage_a_flips + stage_b_moves + stage_c_moves,
                    working_mesh.clone(),
                ));
            }
            if short_circuit {
                if let Some((_, best_moves, best_mesh)) = best_attempt.take() {
                    working_mesh = best_mesh;
                    accepted = best_moves;
                } else {
                    accepted = stage_a_moves + stage_a_flips + stage_b_moves + stage_c_moves;
                }
                break;
            }
            if attempt_idx + 1 == attempts.len() {
                if let Some((_, best_moves, best_mesh)) = best_attempt.take() {
                    working_mesh = best_mesh;
                    accepted = best_moves;
                } else {
                    working_mesh = pre_repair_mesh.clone();
                    accepted = 0;
                }
            }
        }
        if accepted > 0 {
            if let Err(reason) = state.sync_mesh_state(&working_mesh) {
                return ElasticCmrcOutcome::InvalidInput { reason };
            }
            let adj_ok =
                super::dual_repair::max_adjacent_resolution_ratio(&working_mesh, &edge_sites)
                    .is_some_and(|adj_ratio| adj_ratio <= adj_limit);
            let global_result = if adj_ok {
                certify_stage_geometry(
                    grid,
                    &state,
                    config.angle_contract,
                    region.map(|region| &region.scope),
                )
                .and_then(|()| {
                    certify_stage_cells(
                        grid,
                        &source_remap,
                        source_levels,
                        &state,
                        config.max_adjacent_level_delta,
                        region.map(|region| &region.scope),
                    )
                })
            } else {
                Err(format!(
                    "adjacent resolution ratio exceeds limit {adj_limit:.4}"
                ))
            };
            match global_result {
                Ok(remap) => {
                    post_repair_remap = Some(remap);
                }
                Err(reason) => {
                    if timing_enabled {
                        eprintln!(
                            "earthmesh_cli: cmrc_detail phase=post_epoch_dual_repair_global_rejected reason={reason}"
                        );
                    }
                    if let Err(sync_err) = state.sync_mesh_state(&pre_repair_mesh) {
                        return ElasticCmrcOutcome::InvalidInput { reason: sync_err };
                    }
                }
            }
        }
    }

    // The remap the delivery needs, from the source mother to the mesh the
    // levels left, and the requirements of every cell: each commit
    // certified the rows and requirements of the cells it changed, and the
    // whole remap is made and certified here, once (guide 11.145). Nothing
    // committed leaves every cell its own.
    let final_remap = if let Some(remap) = post_repair_remap {
        Some(remap)
    } else if committed_any {
        let started = Instant::now();
        let remap = match certify_stage_cells(
            grid,
            &source_remap,
            source_levels,
            &state,
            config.max_adjacent_level_delta,
            region.map(|region| &region.scope),
        ) {
            Ok(remap) => remap,
            Err(reason) => {
                return ElasticCmrcOutcome::NotCertifiable {
                    reason: format!("after the last level: {reason}"),
                };
            }
        };
        if std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1") {
            eprintln!(
                "earthmesh_cli: cmrc_timing phase=elastic_final_cells elapsed_ms={}{}",
                started.elapsed().as_millis(),
                crate::construction::format_cmrc_memory_suffix()
            );
        }
        Some(remap)
    } else {
        None
    };
    let settled_n = grid.subdivision >> (config.max_level - settled_level);
    report.final_faces = state.mesh().mesh.triangle_count() + settled_faces(settled_n);
    report.final_vertices = state.mesh().mesh.vertex_count() + settled_vertices(settled_n);
    ElasticCmrcOutcome::Completed(Box::new(ElasticCmrcResult {
        state,
        report,
        final_remap,
    }))
}

fn validate_inputs(
    grid: &MotherGrid,
    source_mesh: &MeshState,
    source_levels: &SourceLevelField,
    required_levels: &[usize],
    config: &ElasticCmrcConfig,
) -> Result<(), String> {
    if mesh_fingerprint(&grid.mesh) != mesh_fingerprint(source_mesh) {
        return Err("CMRC grid and source mesh fingerprints differ".into());
    }
    if source_levels.active_sites()
        != grid
            .mesh
            .active_vertex_slots()
            .collect::<Vec<_>>()
            .as_slice()
    {
        return Err("source level field does not match the source grid".into());
    }
    if required_levels.len() != grid.mesh.vertices().len() {
        return Err("required level slots must match source vertices".into());
    }
    if config.maximum_transition_rings < config.initial_transition_rings {
        return Err("maximum transition rings must not be smaller than initial rings".into());
    }
    let factor = 1usize
        .checked_shl(config.max_level as u32)
        .ok_or_else(|| "CMRC maximum level overflows hierarchy scale".to_string())?;
    if !grid.subdivision.is_multiple_of(factor) {
        return Err(format!(
            "source subdivision {} is not divisible by 2^{}",
            grid.subdivision, config.max_level
        ));
    }
    Ok(())
}

fn explicit_parent_requirements(
    source: &MotherGrid,
    state: &ComponentTransactionState,
    level_grid: &MotherGrid,
    required_levels: &[usize],
) -> Result<Vec<ExplicitParentRequirement>, String> {
    let coarse_n = level_grid.subdivision / 2;
    let parent_count =
        mother_cell_count(coarse_n).ok_or_else(|| "hierarchy parent count overflow".to_string())?;
    let mut requirements = vec![None; parent_count];
    for child in level_grid.triangle_addresses.iter().flatten().copied() {
        let parent = child
            .parent_2_to_1()
            .ok_or_else(|| format!("level child {child:?} has no parent"))?;
        let dense = parent.dense_index(coarse_n)?;
        if requirements[dense].is_some() {
            continue;
        }
        let children = parent
            .children_2_to_1()
            .ok_or_else(|| format!("invalid hierarchy parent {parent:?}"))?;
        let available = children
            .iter()
            .all(|child| state.leaf_set().leaves.contains(child));
        let mut maximum_required_level = 0usize;
        visit_source_descendant_faces(source, parent, &mut |face| {
            for site in source.mesh.triangles()[face] {
                maximum_required_level = maximum_required_level.max(
                    *required_levels
                        .get(site)
                        .ok_or_else(|| format!("source site {site} has no required level"))?,
                );
            }
            Ok(())
        })?;
        requirements[dense] = Some(ExplicitParentRequirement {
            parent,
            maximum_required_level,
            available,
        });
    }
    requirements
        .into_iter()
        .enumerate()
        .map(|(dense, requirement)| {
            requirement.ok_or_else(|| format!("hierarchy parent slot {dense} was not populated"))
        })
        .collect()
}

/// `explicit_parent_requirements` for a built region: the parents of the
/// built level grid, in address order (the whole sphere's dense order).
fn region_parent_requirements(
    source: &MotherGrid,
    state: &ComponentTransactionState,
    level_grid: &MotherGrid,
    required_levels: &[usize],
) -> Result<Vec<ExplicitParentRequirement>, String> {
    let mut parents = level_grid
        .triangle_addresses
        .iter()
        .flatten()
        .map(|&child| {
            child
                .parent_2_to_1()
                .ok_or_else(|| format!("level child {child:?} has no parent"))
        })
        .collect::<Result<Vec<_>, String>>()?;
    parents.par_sort_unstable();
    parents.dedup();
    let leaves = &state.leaf_set().leaves;
    parents
        .into_par_iter()
        .map(|parent| {
            let children = parent
                .children_2_to_1()
                .ok_or_else(|| format!("invalid hierarchy parent {parent:?}"))?;
            let available = children.iter().all(|child| leaves.contains(child));
            let mut maximum_required_level = 0usize;
            visit_source_descendant_faces(source, parent, &mut |face| {
                for site in source.mesh.triangles()[face] {
                    maximum_required_level = maximum_required_level.max(
                        *required_levels
                            .get(site)
                            .ok_or_else(|| format!("source site {site} has no required level"))?,
                    );
                }
                Ok(())
            })?;
            Ok(ExplicitParentRequirement {
                parent,
                maximum_required_level,
                available,
            })
        })
        .collect()
}

/// `histogram` plus `count` settled cells at `level`.
fn with_settled(
    mut histogram: BTreeMap<usize, usize>,
    level: usize,
    count: usize,
) -> BTreeMap<usize, usize> {
    if count > 0 {
        *histogram.entry(level).or_default() += count;
    }
    histogram
}

fn visit_source_descendant_faces(
    source: &MotherGrid,
    address: TriangleAddress,
    visit: &mut impl FnMut(usize) -> Result<(), String>,
) -> Result<(), String> {
    // A region may have built this face at a coarser level (design B1g).
    if let Some(face) = source
        .region
        .as_ref()
        .and_then(|region| region.face_slot(address))
    {
        return visit(face);
    }
    if address.n == source.subdivision {
        let face = match &source.region {
            Some(_) => return Err(format!("source face {address:?} is outside the region")),
            None => address
                .dense_index(source.subdivision)?
                .checked_add(2)
                .ok_or_else(|| format!("source face slot overflow for {address:?}"))?,
        };
        return visit(face);
    }
    if address.n == 0
        || address.n > source.subdivision
        || !source.subdivision.is_multiple_of(address.n)
        || !(source.subdivision / address.n).is_power_of_two()
    {
        return Err(format!(
            "hierarchy address {address:?} is not an ancestor of source subdivision {}",
            source.subdivision
        ));
    }
    for child in address
        .children_2_to_1()
        .ok_or_else(|| format!("invalid hierarchy address {address:?}"))?
    {
        visit_source_descendant_faces(source, child, visit)?;
    }
    Ok(())
}

#[cfg(test)]
pub(super) fn sort_components_for_test(
    components: &mut [HierarchyComponent],
    requirements: &[super::ParentRequirement],
    coarse_level: usize,
) {
    sort_components(components, requirements, coarse_level);
}

fn sort_components(
    components: &mut [HierarchyComponent],
    requirements: &[super::ParentRequirement],
    coarse_level: usize,
) {
    let coarse_n = components
        .iter()
        .flat_map(|component| component.parents.first())
        .map(|parent| parent.n)
        .next()
        .unwrap_or(1);
    let margin = |component: &HierarchyComponent| {
        let maximum = component
            .parents
            .iter()
            .filter_map(|parent| parent.dense_index(coarse_n).ok())
            .filter_map(|dense| requirements.get(dense))
            .map(|requirement| requirement.maximum_required_level)
            .max()
            .unwrap_or(coarse_level);
        coarse_level.saturating_sub(maximum)
    };
    components.sort_by(|left, right| {
        right
            .core_parents
            .len()
            .cmp(&left.core_parents.len())
            .then_with(|| left.boundary_edges.len().cmp(&right.boundary_edges.len()))
            .then_with(|| {
                right
                    .transition_parents
                    .is_empty()
                    .cmp(&left.transition_parents.is_empty())
            })
            .then_with(|| {
                left.transition_parents
                    .len()
                    .cmp(&right.transition_parents.len())
            })
            .then_with(|| margin(right).cmp(&margin(left)))
            .then_with(|| left.parents.cmp(&right.parents))
    });
}

fn rollback_record(
    component: &HierarchyComponent,
    source_level: usize,
    target_level: usize,
    initial_transition_rings: usize,
    outcome: ComponentOutcomeKind,
    rollback: ComponentRollbackReport,
) -> ElasticComponentRecord {
    ElasticComponentRecord {
        component_id: component.id,
        source_level,
        target_level,
        parent_count: component.parents.len(),
        core_parent_count: component.core_parents.len(),
        transition_parent_count: component.transition_parents.len(),
        core_vertices_removed: 0,
        topology_states: rollback.topology_states,
        elastic_iterations: rollback.elastic_iterations,
        interval_boxes: rollback.interval_boxes,
        transition_ring_width: initial_transition_rings + rollback.halo_expansions,
        outcome,
        reason: Some(format!("stage={:?}: {}", rollback.stage, rollback.reason)),
    }
}

/// A level's geometry, certified whole: the internal and the final-delivery
/// certificate, on the whole sphere or the built region.
fn certify_stage_geometry(
    source: &MotherGrid,
    state: &ComponentTransactionState,
    angle_contract: AngleContractId,
    scope: Option<&super::RegionScope>,
) -> Result<(), String> {
    let geometry_scope = scope.map(|scope| scope.geometry_scope(source, state.mesh()));
    let internal = Certificate::internal_for(angle_contract);
    let final_delivery = Certificate::final_delivery_for(angle_contract);
    internal.verify_geometry_pair(
        &final_delivery,
        &state.mesh().mesh,
        geometry_scope
            .as_ref()
            .map(|region| (&region.edge_sites, region.euler)),
    )
}

/// The remap from the source mother to the state's mesh and every cell's
/// requirements, certified whole; the remap.
fn certify_stage_cells(
    source: &MotherGrid,
    source_remap: &VoronoiRemapSource<'_>,
    source_levels: &SourceLevelField,
    state: &ComponentTransactionState,
    max_adjacent_level_delta: usize,
    scope: Option<&super::RegionScope>,
) -> Result<ConservativeRemap, String> {
    let target_levels = state.target_levels()?;
    let remap = match scope {
        None => source_remap.remap_to(&state.mesh().mesh)?,
        Some(scope) => source_remap.remap_region_to(
            &state.mesh().mesh,
            |site| scope.certifies(state.mesh(), site),
            scope.whole_cells(),
        )?,
    };
    let final_cells = certify_final_cell_requirements_with_remap(
        &source.mesh,
        source_levels,
        &state.mesh().mesh,
        &target_levels,
        max_adjacent_level_delta,
        &remap,
    )
    .map_err(|error| format!("final cells: {error:?}"))?;
    let remap_certificate =
        remap.certify_spherical_overlap(source_levels.levels().len(), target_levels.levels().len());
    FinalCertificationEvidence::from_final_cells(&final_cells, remap_certificate)
        .map_err(|reason| format!("remap: {reason}"))?;
    Ok(remap)
}

fn histogram(levels: impl IntoIterator<Item = usize>) -> BTreeMap<usize, usize> {
    let mut histogram = BTreeMap::new();
    for level in levels {
        *histogram.entry(level).or_default() += 1;
    }
    histogram
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mother_grid::TriangleAddress;

    fn parent(source: &MotherGrid, base_face: u8) -> TriangleAddress {
        source
            .triangle_addresses
            .iter()
            .flatten()
            .copied()
            .find(|address| address.base_face == base_face)
            .and_then(TriangleAddress::parent_2_to_1)
            .unwrap()
    }

    fn component(id: u64, parent: TriangleAddress) -> HierarchyComponent {
        HierarchyComponent {
            id,
            parents: vec![parent],
            boundary_edges: Vec::new(),
            core_parents: Vec::new(),
            transition_parents: vec![parent],
        }
    }

    fn context(
        source: &MotherGrid,
        target: TriangleAddress,
        boundary: TriangleAddress,
    ) -> BTreeMap<usize, SpatialFaceContext> {
        source
            .mesh
            .active_triangle_slots()
            .map(|face| {
                let mut item = SpatialFaceContext::default();
                let parent = source.triangle_addresses[face]
                    .unwrap()
                    .parent_2_to_1()
                    .unwrap();
                if parent == target {
                    item.quality.zone = QualityZone::TargetCore;
                    item.quality.maximum_priority = 1.0;
                    item.quality.mean_priority = 1.0;
                    item.quality.minimum_distance_to_target = 0.0;
                } else if parent == boundary {
                    item.quality.zone = QualityZone::BoundaryProtection;
                    item.quality.maximum_priority = 1.0;
                    item.quality.mean_priority = 1.0;
                    item.quality.minimum_distance_to_target = 1.0;
                } else {
                    item.quality.zone = QualityZone::DeepExterior;
                    item.quality.maximum_priority = 0.0;
                    item.quality.mean_priority = 0.0;
                    item.quality.minimum_distance_to_target = 10.0;
                }
                (face, item)
            })
            .collect()
    }

    fn parent_neighbours(grid: &MotherGrid, parent: TriangleAddress) -> BTreeSet<TriangleAddress> {
        let children = parent
            .children_2_to_1()
            .unwrap()
            .into_iter()
            .collect::<BTreeSet<_>>();
        grid.mesh
            .active_triangle_slots()
            .filter(|&face| {
                grid.triangle_addresses[face].is_some_and(|child| children.contains(&child))
            })
            .flat_map(|face| grid.mesh.neighbours()[face])
            .filter_map(|face| {
                grid.triangle_addresses[face].and_then(TriangleAddress::parent_2_to_1)
            })
            .filter(|&other| other != parent)
            .collect()
    }

    fn parent_ball(
        grid: &MotherGrid,
        center: TriangleAddress,
        rings: usize,
    ) -> BTreeSet<TriangleAddress> {
        let mut ball = BTreeSet::from([center]);
        let mut frontier = ball.clone();
        for _ in 0..rings {
            let next = frontier
                .iter()
                .flat_map(|&parent| parent_neighbours(grid, parent))
                .filter(|parent| !ball.contains(parent))
                .collect::<BTreeSet<_>>();
            ball.extend(next.iter().copied());
            frontier = next;
        }
        ball
    }

    fn lower_patch_requirements(
        grid: &MotherGrid,
        parents: &BTreeSet<TriangleAddress>,
        required: &mut [usize],
    ) {
        for face in grid.mesh.active_triangle_slots() {
            if grid.triangle_addresses[face]
                .and_then(TriangleAddress::parent_2_to_1)
                .is_some_and(|parent| parents.contains(&parent))
            {
                for site in grid.mesh.triangles()[face] {
                    required[site] = 2;
                }
            }
        }
    }

    #[test]
    fn outside_component_runs_before_target_component() {
        let source = MotherGrid::generate(2).unwrap();
        let target = parent(&source, 0);
        let boundary = parent(&source, 1);
        let outside = parent(&source, 10);
        let mut components = vec![
            component(0, target),
            component(1, boundary),
            component(2, outside),
        ];
        let family = components
            .iter()
            .map(|component| component.parents.clone())
            .collect::<BTreeSet<_>>();

        let priorities = sort_components_outside_in(
            &source,
            &mut components,
            &context(&source, target, boundary),
        )
        .unwrap();

        assert_eq!(
            components.iter().map(|item| item.id).collect::<Vec<_>>(),
            [2, 1, 0]
        );
        assert_eq!(priorities[0].maximum_quality_priority, 0.0);
        assert_eq!(priorities[1].transition_target_overlap, 4);
        assert_eq!(priorities[2].transition_target_overlap, 4);
        assert_eq!(
            components
                .iter()
                .map(|component| component.parents.clone())
                .collect::<BTreeSet<_>>(),
            family
        );
    }

    #[test]
    fn stable_order_independent_of_input_iteration() {
        let source = MotherGrid::generate(2).unwrap();
        let target = parent(&source, 0);
        let boundary = parent(&source, 1);
        let outside = parent(&source, 10);
        let face_context = context(&source, target, boundary);
        let mut forward = vec![
            component(0, target),
            component(1, boundary),
            component(2, outside),
        ];
        let mut reverse = forward.iter().cloned().rev().collect::<Vec<_>>();

        sort_components_outside_in(&source, &mut forward, &face_context).unwrap();
        sort_components_outside_in(&source, &mut reverse, &face_context).unwrap();

        assert_eq!(forward, reverse);
    }

    #[test]
    fn hard_component_does_not_starve_other_components() {
        let mut stats = CoarseningScheduleStats::default();
        stats.consider();
        stats.reject(DomainQualityRejectReason::GlobalHardViolation);
        stats.consider();
        stats.commit();
        stats.consider();
        stats.reject(DomainQualityRejectReason::NotStrictImprovement);

        assert_eq!(stats.components_considered, 3);
        assert_eq!(stats.components_committed, 1);
        assert_eq!(stats.components_rejected_for_global_hard, 1);
        assert_eq!(stats.components_rejected_for_target_quality, 1);
    }

    #[test]
    fn epoch_runner_uses_outside_in_order_without_changing_family() {
        let source = MotherGrid::generate(8).unwrap();
        let coarse = MotherGrid::generate(4).unwrap();
        let target_center = coarse
            .triangle_addresses
            .iter()
            .flatten()
            .copied()
            .find(|address| address.base_face == 0)
            .unwrap();
        let outside_center = coarse
            .triangle_addresses
            .iter()
            .flatten()
            .copied()
            .find(|address| address.base_face == 10)
            .unwrap();
        let target_patch = parent_ball(&source, target_center, 2);
        let outside_patch = parent_ball(&source, outside_center, 1);
        assert!(target_patch.is_disjoint(&outside_patch));

        let mut required = vec![3; source.mesh.vertices().len()];
        lower_patch_requirements(&source, &target_patch, &mut required);
        lower_patch_requirements(&source, &outside_patch, &mut required);
        let source_levels = SourceLevelField::from_active_voronoi_cells(
            &source.mesh,
            source
                .mesh
                .active_vertex_slots()
                .map(|site| required[site])
                .collect(),
        )
        .unwrap();
        let face_context = source
            .mesh
            .active_triangle_slots()
            .map(|face| {
                let mut item = SpatialFaceContext::default();
                let parent = source.triangle_addresses[face]
                    .unwrap()
                    .parent_2_to_1()
                    .unwrap();
                if target_patch.contains(&parent) {
                    item.quality.zone = QualityZone::TargetCore;
                    item.quality.maximum_priority = 1.0;
                    item.quality.mean_priority = 1.0;
                    item.quality.minimum_distance_to_target = 0.0;
                } else {
                    item.quality.zone = QualityZone::DeepExterior;
                    item.quality.maximum_priority = 0.0;
                    item.quality.mean_priority = 0.0;
                    item.quality.minimum_distance_to_target = 10.0;
                }
                (face, item)
            })
            .collect::<BTreeMap<_, _>>();
        let config = ElasticCmrcConfig {
            angle_contract: AngleContractId::LegacyStrict40To80,
            max_level: 3,
            max_adjacent_level_delta: 1,
            initial_transition_rings: 1,
            maximum_transition_rings: 1,
            topology_states_per_component: 1,
            elastic_iterations_per_topology: 0,
            interval_boxes_per_component: 100_000,
            total_transition_states: 2,
            allow_safe_fallback: false,
            retry_at_failure: true,
            dual_repair: DualRepairOptions::off(),
            quality_thresholds: QualityThresholds::default(),
        };

        let state = ComponentTransactionState::new(&source, config.max_level).unwrap();
        let requirements =
            explicit_parent_requirements(&source, &state, &source, &required).unwrap();
        let mut plan = plan_hierarchy_components_from_parent_requirements(
            &source,
            &requirements,
            2,
            config.initial_transition_rings,
        )
        .unwrap();
        assert_eq!(plan.components.len(), 2);
        let mut legacy = plan.components.clone();
        sort_components(&mut legacy, &plan.parent_requirements, 2);
        let priorities =
            sort_components_outside_in(&source, &mut plan.components, &face_context).unwrap();
        let expected_counts = plan
            .components
            .iter()
            .map(|component| component.parents.len())
            .collect::<Vec<_>>();
        assert_eq!(priorities[0].maximum_quality_priority, 0.0);
        assert_eq!(priorities[1].maximum_quality_priority, 1.0);
        assert_ne!(legacy, plan.components);

        let outcome = run_elastic_component_epochs_with_quality_context(
            source.clone(),
            &source.mesh,
            &source_levels,
            &required,
            &face_context,
            |_, _| None,
            &config,
        );
        let ElasticCmrcOutcome::Completed(result) = outcome else {
            panic!("outside-in epoch runner must complete: {outcome:?}")
        };
        assert_eq!(
            result
                .report
                .components
                .iter()
                .take(2)
                .map(|component| component.parent_count)
                .collect::<Vec<_>>(),
            expected_counts
        );
    }

    #[test]
    fn quality_gate_rejection_is_reported_and_rolls_back() {
        let source = MotherGrid::generate(2).unwrap();
        let required = vec![0; source.mesh.vertices().len()];
        let source_levels = SourceLevelField::from_active_voronoi_cells(
            &source.mesh,
            source.mesh.active_vertex_slots().map(|_| 0).collect(),
        )
        .unwrap();
        let face_context = source
            .mesh
            .active_triangle_slots()
            .map(|face| {
                let mut item = SpatialFaceContext::default();
                item.quality.zone = QualityZone::DeepExterior;
                item.quality.maximum_priority = 0.0;
                item.quality.mean_priority = 0.0;
                item.quality.minimum_distance_to_target = 10.0;
                (face, item)
            })
            .collect::<BTreeMap<_, _>>();
        let config = ElasticCmrcConfig {
            angle_contract: AngleContractId::LegacyStrict40To80,
            max_level: 1,
            max_adjacent_level_delta: 1,
            initial_transition_rings: 1,
            maximum_transition_rings: 1,
            topology_states_per_component: 1,
            elastic_iterations_per_topology: 0,
            interval_boxes_per_component: 100_000,
            total_transition_states: 1,
            allow_safe_fallback: false,
            retry_at_failure: true,
            dual_repair: DualRepairOptions::off(),
            quality_thresholds: QualityThresholds::default(),
        };

        let outcome = run_elastic_component_epochs_with_quality_context(
            source.clone(),
            &source.mesh,
            &source_levels,
            &required,
            &face_context,
            |_, _| Some(DomainQualityRejectReason::GlobalHardViolation),
            &config,
        );
        let ElasticCmrcOutcome::Completed(result) = outcome else {
            panic!("quality rejection must preserve a publishable state: {outcome:?}")
        };

        assert_eq!(result.report.components_total, 1);
        assert_eq!(result.report.components_committed, 0);
        assert_eq!(result.report.components_rejected_for_global_hard, 1);
        assert_eq!(result.report.components_rejected_for_target_quality, 0);
        assert_eq!(
            result.report.components[0].outcome,
            ComponentOutcomeKind::RejectedForQuality
        );
        assert_eq!(
            result.report.components[0].outcome.as_str(),
            "rejected_for_quality"
        );
        assert_eq!(result.state.mesh().mesh, source.mesh);
    }
}
