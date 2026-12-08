use std::collections::{BTreeMap, BTreeSet};

use earthmesh_quality::QualityThresholds;
use earthmesh_refine_certified::{
    coarsen::{
        run_elastic_component_epochs, ComponentOutcomeKind, DualRepairOptions, ElasticCmrcConfig,
        ElasticCmrcOutcome,
    },
    AngleContractId, MotherGrid, SourceLevelField, TriangleAddress,
};

fn source_levels(grid: &MotherGrid, levels_by_site: &[usize]) -> SourceLevelField {
    SourceLevelField::from_active_voronoi_cells(
        &grid.mesh,
        grid.mesh
            .active_vertex_slots()
            .map(|site| levels_by_site[site])
            .collect(),
    )
    .unwrap()
}

fn full_config(max_level: usize) -> ElasticCmrcConfig {
    ElasticCmrcConfig {
        angle_contract: AngleContractId::LegacyStrict40To80,
        max_level,
        max_adjacent_level_delta: 1,
        initial_transition_rings: 1,
        maximum_transition_rings: 3,
        topology_states_per_component: 10_000,
        elastic_iterations_per_topology: 256,
        interval_boxes_per_component: 100_000,
        total_transition_states: 100_000,
        allow_safe_fallback: false,
        retry_at_failure: true,
        dual_repair: DualRepairOptions::off(),
        quality_thresholds: QualityThresholds::default(),
    }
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
        .filter_map(|face| grid.triangle_addresses[face].and_then(TriangleAddress::parent_2_to_1))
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
    level: usize,
    required: &mut [usize],
) {
    for face in grid.mesh.active_triangle_slots() {
        if grid.triangle_addresses[face]
            .and_then(TriangleAddress::parent_2_to_1)
            .is_some_and(|parent| parents.contains(&parent))
        {
            for site in grid.mesh.triangles()[face] {
                required[site] = level;
            }
        }
    }
}

#[test]
fn uniform_requirement_runs_exactly_three_to_two_to_one_to_zero() {
    let source = MotherGrid::generate(8).unwrap();
    let required = vec![0; source.mesh.vertices().len()];
    let levels = source_levels(&source, &required);

    let outcome = run_elastic_component_epochs(
        source.clone(),
        &source.mesh,
        &levels,
        &required,
        &full_config(3),
    );
    let ElasticCmrcOutcome::Completed(result) = outcome else {
        panic!("the exact hierarchy must complete: {outcome:?}")
    };

    assert_eq!(
        result
            .report
            .levels
            .iter()
            .map(|level| (level.source_level, level.target_level))
            .collect::<Vec<_>>(),
        [(3, 2), (2, 1), (1, 0)]
    );
    assert!(result
        .report
        .levels
        .iter()
        .all(|level| level.components_committed == 1));
    assert_eq!(result.report.components_committed, 3);
    assert_eq!(result.report.components_promoted, 0);
    assert_eq!(result.report.total_topology_states, 0);
    assert_eq!(result.report.final_faces, 20);
    assert_eq!(result.report.final_vertices, 12);
    assert_eq!(result.report.delivered_histogram, BTreeMap::from([(0, 12)]));
    assert_eq!(
        result.state.mesh().mesh,
        MotherGrid::generate(1).unwrap().mesh
    );
}

#[test]
fn global_topology_budget_is_shared_across_same_level_components() {
    // Patches inside two base faces, clear of their corners: a transition
    // round an icosahedron vertex has its own rules (guide 11.148).
    let source = MotherGrid::generate(16).unwrap();
    let coarse = MotherGrid::generate(8).unwrap();
    let centers = [0, 10].map(|base_face| {
        coarse
            .triangle_addresses
            .iter()
            .flatten()
            .copied()
            .find(|address| address.base_face == base_face && address.i == 3 && address.j == 2)
            .unwrap()
    });
    let patches = centers.map(|center| parent_ball(&source, center, 2));
    assert!(patches[0].is_disjoint(&patches[1]));

    let mut required = vec![4; source.mesh.vertices().len()];
    for patch in &patches {
        lower_patch_requirements(&source, patch, 3, &mut required);
    }
    let levels = source_levels(&source, &required);
    let mut config = full_config(4);
    config.topology_states_per_component = 10;
    config.total_transition_states = 2;
    config.elastic_iterations_per_topology = 0;

    let outcome =
        run_elastic_component_epochs(source.clone(), &source.mesh, &levels, &required, &config);
    let ElasticCmrcOutcome::Completed(result) = outcome else {
        panic!("bounded component scheduling must complete: {outcome:?}")
    };

    assert_eq!(result.report.levels[0].components_total, 2);
    assert_eq!(result.report.total_topology_states, 2);
    assert_eq!(result.report.components.len(), 2);
    assert!(result
        .report
        .components
        .iter()
        .all(|component| component.topology_states == 1));
    assert!(result
        .report
        .components
        .iter()
        .all(|component| { component.outcome == ComponentOutcomeKind::SearchBudgetExhausted }));
}

#[test]
fn coupled_dual_repair_config_certifies_mixed_coarsening_with_thresholds() {
    let source = MotherGrid::generate(8).unwrap();
    let coarse = MotherGrid::generate(4).unwrap();
    let center = coarse
        .triangle_addresses
        .iter()
        .flatten()
        .copied()
        .find(|address| address.base_face == 0 && address.i == 1 && address.j == 1)
        .unwrap();
    let patch = parent_ball(&source, center, 1);

    let mut required = vec![0; source.mesh.vertices().len()];
    for face in source.mesh.active_triangle_slots() {
        if source.triangle_addresses[face]
            .and_then(TriangleAddress::parent_2_to_1)
            .is_some_and(|parent| patch.contains(&parent))
        {
            for site in source.mesh.triangles()[face] {
                required[site] = 3;
            }
        }
    }
    let levels = source_levels(&source, &required);

    let mut off_cfg = full_config(3);
    off_cfg.angle_contract = AngleContractId::DomainQuality38To82V1;
    let ElasticCmrcOutcome::Completed(off_result) =
        run_elastic_component_epochs(source.clone(), &source.mesh, &levels, &required, &off_cfg)
    else {
        panic!("off config must complete");
    };

    let custom_thresholds = QualityThresholds {
        aspect_ratio_warn: 3.5,
        cell_edge_cv_warn: 0.34,
        max_adjacent_resolution_ratio_warn: 1.98,
        angle_deviation_warn_deg: 30.0,
        ..QualityThresholds::default()
    };
    let mut coupled_cfg = off_cfg;
    coupled_cfg.dual_repair = DualRepairOptions::coupled();
    coupled_cfg.quality_thresholds = custom_thresholds;
    let ElasticCmrcOutcome::Completed(coupled_result) = run_elastic_component_epochs(
        source.clone(),
        &source.mesh,
        &levels,
        &required,
        &coupled_cfg,
    ) else {
        panic!("coupled config must complete");
    };

    assert_eq!(
        coupled_result.report.delivered_histogram,
        off_result.report.delivered_histogram
    );
    assert!(coupled_result.final_remap.is_some());

    let mesh = &coupled_result.state.mesh().mesh;
    let (mut max_ratio, mut max_cv) = (0.0_f64, 0.0_f64);
    for site in mesh.active_vertex_slots() {
        let cell = mesh.voronoi_cell(site).unwrap();
        let mut shortest = f64::INFINITY;
        let mut longest = 0.0_f64;
        let mut sum = 0.0;
        let mut sq = 0.0;
        for (&a, &b) in cell.corners.iter().zip(cell.corners.iter().cycle().skip(1)) {
            let len = earthmesh_mesh::arc_length_unit_sphere(a, b);
            shortest = shortest.min(len);
            longest = longest.max(len);
            sum += len;
            sq += len * len;
        }
        let n = cell.corners.len() as f64;
        let mean = sum / n;
        let cv = (sq / n - mean * mean).max(0.0).sqrt() / mean;
        max_ratio = max_ratio.max(longest / shortest);
        max_cv = max_cv.max(cv);
    }
    assert!(
        max_ratio <= custom_thresholds.aspect_ratio_warn
            && max_cv <= custom_thresholds.cell_edge_cv_warn,
        "coupled repair with custom thresholds left warning: max_ratio={max_ratio}, max_cv={max_cv}"
    );
}
