use std::{
    fs,
    path::{Path, PathBuf},
    time::Instant,
};

use earthmesh_project::{MeshCellKind, ProjectConfig};
use rayon::prelude::*;

/// Which mesh survives comparison of an AutoRefine candidate with its baseline.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum AutoRefineCandidateSelection {
    Baseline,
    Candidate,
}

/// Central candidate classifier shared by the normal CLI and Hydro loops.
/// Keeping this decision in one place prevents either loop from accidentally
/// accepting an equal or regressing candidate.
pub fn select_auto_refine_candidate(
    baseline: &earthmesh_quality::MeshQualityReport,
    candidate: &earthmesh_quality::MeshQualityReport,
) -> AutoRefineCandidateSelection {
    if candidate.is_strict_improvement_over(baseline) {
        AutoRefineCandidateSelection::Candidate
    } else {
        AutoRefineCandidateSelection::Baseline
    }
}

/// Durable record of why an AutoRefine candidate was selected or rejected.
pub struct AutoRefineDecision<'a> {
    pub pass: u8,
    pub decision: &'a str,
    pub reason: &'a str,
    pub regressions: &'a [earthmesh_quality::QualityMetricRegression],
    pub baseline_gridfile: Option<&'a Path>,
    pub candidate_gridfile: &'a Path,
    pub selected_gridfile: &'a Path,
    pub baseline_quality_report: Option<&'a Path>,
    pub candidate_quality_report: &'a Path,
    pub selected_quality_report: &'a Path,
    pub baseline_verdict: Option<earthmesh_quality::QualityLevel>,
    pub candidate_verdict: earthmesh_quality::QualityLevel,
    pub selected_verdict: earthmesh_quality::QualityLevel,
}

/// Write the machine-readable selection decision next to its quality report.
pub fn write_auto_refine_decision(
    out_dir: &Path,
    decision: &AutoRefineDecision<'_>,
) -> Result<PathBuf, String> {
    fn optional_path(path: Option<&Path>) -> String {
        path.map(|path| {
            format!(
                "\"{}\"",
                crate::json_escape_string(&path.display().to_string())
            )
        })
        .unwrap_or_else(|| "null".to_string())
    }
    fn optional_verdict(verdict: Option<earthmesh_quality::QualityLevel>) -> String {
        verdict
            .map(|verdict| format!("\"{}\"", verdict.as_str()))
            .unwrap_or_else(|| "null".to_string())
    }
    fn regressions_json(items: &[earthmesh_quality::QualityMetricRegression]) -> String {
        if items.is_empty() {
            return "[]".to_string();
        }
        let rows = items
            .iter()
            .map(|item| {
                format!(
                    "    {{\"metric\": \"{}\", \"preferred\": \"{}\", \"baseline\": {}, \"candidate\": {}, \"delta\": {}}}",
                    crate::json_escape_string(&item.metric),
                    item.preference.as_str(),
                    crate::json_number(item.baseline),
                    crate::json_number(item.candidate),
                    crate::json_number(item.delta()),
                )
            })
            .collect::<Vec<_>>()
            .join(",\n");
        format!("[\n{rows}\n  ]")
    }

    fs::create_dir_all(out_dir).map_err(|error| {
        format!(
            "auto_refine create decision directory {}: {error}",
            out_dir.display()
        )
    })?;
    let path = out_dir.join("auto_refine_decision.json");
    fs::write(
        &path,
        format!(
            "{{\n  \"schema_version\": 1,\n  \"kind\": \"earthmesh_auto_refine_decision\",\n  \"pass\": {},\n  \"decision\": \"{}\",\n  \"reason\": \"{}\",\n  \"regressions\": {},\n  \"baseline_gridfile\": {},\n  \"candidate_gridfile\": \"{}\",\n  \"selected_gridfile\": \"{}\",\n  \"baseline_quality_report\": {},\n  \"candidate_quality_report\": \"{}\",\n  \"selected_quality_report\": \"{}\",\n  \"baseline_verdict\": {},\n  \"candidate_verdict\": \"{}\",\n  \"selected_verdict\": \"{}\"\n}}\n",
            decision.pass,
            crate::json_escape_string(decision.decision),
            crate::json_escape_string(decision.reason),
            regressions_json(decision.regressions),
            optional_path(decision.baseline_gridfile),
            crate::json_escape_string(&decision.candidate_gridfile.display().to_string()),
            crate::json_escape_string(&decision.selected_gridfile.display().to_string()),
            optional_path(decision.baseline_quality_report),
            crate::json_escape_string(&decision.candidate_quality_report.display().to_string()),
            crate::json_escape_string(&decision.selected_quality_report.display().to_string()),
            optional_verdict(decision.baseline_verdict),
            decision.candidate_verdict.as_str(),
            decision.selected_verdict.as_str(),
        ),
    )
    .map_err(|error| format!("auto_refine write {}: {error}", path.display()))?;
    Ok(path)
}

/// Compute and persist the quality report for a Project-produced gridfile.
///
/// Unlike standalone `--mesh-quality`, this carries the Project topology
/// context. CLI and GUI orchestration must use this entry point so Block and
/// AutoRefine observe the same verdict.
pub fn write_project_quality_report(
    project: &ProjectConfig,
    gridfile: &Path,
    out_dir: &Path,
) -> Result<earthmesh_quality::MeshQualityReport, String> {
    write_project_quality_report_with_namelist(project, gridfile, out_dir, None)
}

/// Project-independent final admission parameters.
///
/// Model/project delivery paths derive this from their public requirements, but
/// legacy producers can use the same final contract without fabricating a
/// [`ProjectConfig`].
#[derive(Clone, Copy, Debug)]
pub struct FinalAdmissionSpec {
    pub cell_kind: MeshCellKind,
    /// A land-surface mesh: its isolated cells are islands, which a land
    /// model runs as it runs any other cell, so they pass.
    pub land_surface: bool,
    pub expected_euler_characteristic: Option<isize>,
    pub thresholds: earthmesh_quality::QualityThresholds,
    pub repair_level_cap: Option<u8>,
}

fn project_final_admission_spec(project: &ProjectConfig) -> Result<FinalAdmissionSpec, String> {
    let target_nxp = project.try_lower()?.mkgrd.requested_nxp();
    let repair_level_cap = earthmesh_project::auto_refine_level_cap(target_nxp);
    Ok(FinalAdmissionSpec {
        cell_kind: project.target.cell,
        land_surface: project.target.kind == earthmesh_project::MeshDomainKind::Land,
        expected_euler_characteristic: project.expected_euler_characteristic(),
        thresholds: earthmesh_quality::QualityThresholds {
            min_angle_warn_deg: project.quality.min_angle_deg,
            min_angle_fail_deg: project
                .quality
                .min_angle_deg
                .min(earthmesh_quality::QualityThresholds::default().min_angle_fail_deg),
            repair_batch_limit: project.quality.auto_refine_batch_cells,
            repair_level_cap: Some(u32::from(repair_level_cap)),
            ..earthmesh_quality::QualityThresholds::default()
        },
        repair_level_cap: Some(repair_level_cap),
    })
}

/// Project quality with the engine namelist describing the complete target
/// field for `gridfile`. Incremental adapters carry the union of original
/// Project demands and new absolute targets in that same namelist.
pub fn write_project_quality_report_with_namelist(
    project: &ProjectConfig,
    gridfile: &Path,
    out_dir: &Path,
    target_namelist: Option<&Path>,
) -> Result<earthmesh_quality::MeshQualityReport, String> {
    let spec = project_final_admission_spec(project)?;
    write_quality_report_impl(&spec, gridfile, gridfile, out_dir, target_namelist, false)
        .map(|(report, _)| report)
}

/// Final admission for a selected gridfile, after algorithm selection and
/// before model delivery. Unlike candidate diagnostics, this audits stored HEX
/// rings without repair/reordering. Structural validity and physical cell/domain
/// contracts are hard final contracts, independent of Project policy.
pub fn admit_final_gridfile(
    spec: &FinalAdmissionSpec,
    gridfile: &Path,
    out_dir: &Path,
    target_namelist: Option<&Path>,
) -> Result<earthmesh_quality::MeshQualityReport, String> {
    write_quality_report_impl(spec, gridfile, gridfile, out_dir, target_namelist, true)
        .map(|(report, _)| report)
}

pub(crate) fn admit_staged_final_gridfile(
    spec: &FinalAdmissionSpec,
    staged: &Path,
    published: &Path,
    out_dir: &Path,
) -> Result<earthmesh_quality::MeshQualityReport, String> {
    write_quality_report_impl(spec, staged, published, out_dir, None, true)
        .map(|(report, _)| report)
}

pub(crate) fn admit_staged_final_gridfile_with_points(
    spec: &FinalAdmissionSpec,
    staged: &Path,
    published: &Path,
    out_dir: &Path,
) -> Result<
    (
        earthmesh_quality::MeshQualityReport,
        crate::GridfileMeshPoints,
    ),
    String,
> {
    write_quality_report_impl(spec, staged, published, out_dir, None, true)
}

/// Final Project admission, after AutoRefine/hydro selection and before model delivery.
/// Unlike candidate diagnostics, this audits stored HEX rings without repair/reordering.
/// Structural validity and the physical cell/domain contracts cannot be waived by Warn.
pub fn admit_project_final_gridfile(
    project: &ProjectConfig,
    gridfile: &Path,
    out_dir: &Path,
    target_namelist: Option<&Path>,
) -> Result<earthmesh_quality::MeshQualityReport, String> {
    let spec = project_final_admission_spec(project)?;
    let report = admit_final_gridfile(&spec, gridfile, out_dir, target_namelist)?;
    enforce_project_quality_policy(project.quality.on_violation, report.verdict)?;
    Ok(report)
}

pub fn enforce_project_quality_policy(
    policy: earthmesh_project::ViolationPolicy,
    verdict: earthmesh_quality::QualityLevel,
) -> Result<(), String> {
    if policy != earthmesh_project::ViolationPolicy::Warn
        && verdict == earthmesh_quality::QualityLevel::Fail
    {
        return Err(format!(
            "project quality gate failed (verdict=fail, on_violation={})",
            policy.as_str()
        ));
    }
    Ok(())
}

#[inline]
fn splitmix64(mut x: u64) -> u64 {
    x = x.wrapping_add(0x9e3779b97f4a7c15);
    x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
    x ^ (x >> 31)
}

fn canonical_cell_footprint(
    cell: usize,
    polygon_vertices: &[usize],
    vertices: &[earthmesh_geometry::Point],
    cell_kind: MeshCellKind,
) -> Result<(usize, [[u64; 2]; 7], u64), String> {
    let edges = polygon_vertices.len();
    let valid = match cell_kind {
        MeshCellKind::Hex => (5..=7).contains(&edges),
        MeshCellKind::Tri => edges == 3,
    };
    if !valid {
        return Err(format!(
            "physical {cell_kind:?} cell {cell} has {edges} edges; HEX requires 5..=7, TRI requires 3",
        ));
    }
    let mut ring = [[0_u64; 2]; 7];
    for (key, &vertex) in ring.iter_mut().zip(polygon_vertices) {
        let point = vertices
            .get(vertex)
            .ok_or_else(|| format!("physical cell {cell} references invalid vertex {vertex}"))?;
        if !point.x.is_finite() || !point.y.is_finite() {
            return Err(format!(
                "physical cell {cell} has non-finite vertex {vertex}"
            ));
        }
        let lon = if point.y.abs() == 90.0 {
            0.0
        } else if (-180.0..180.0).contains(&point.x) {
            point.x
        } else {
            let wrapped = point.x % 360.0;
            if wrapped >= 180.0 {
                wrapped - 360.0
            } else if wrapped < -180.0 {
                wrapped + 360.0
            } else {
                wrapped
            }
        };
        *key = [
            if lon == 0.0 { 0 } else { lon.to_bits() },
            if point.y == 0.0 { 0 } else { point.y.to_bits() },
        ];
    }
    let min_vertex = ring[..edges].iter().copied().min().unwrap_or([0, 0]);
    let mut canonical = ring;
    let mut canonical_init = false;
    for start in 0..edges {
        if ring[start] != min_vertex {
            continue;
        }
        for reverse in [false, true] {
            let mut candidate = [[0_u64; 2]; 7];
            for (offset, key) in candidate.iter_mut().take(edges).enumerate() {
                let index = if reverse {
                    (start + edges - offset) % edges
                } else {
                    (start + offset) % edges
                };
                *key = ring[index];
            }
            if !canonical_init || candidate < canonical {
                canonical = candidate;
                canonical_init = true;
            }
        }
    }
    let mut h = splitmix64(edges as u64);
    for pair in &canonical[..edges] {
        h = splitmix64(h ^ pair[0]);
        h = splitmix64(h ^ pair[1]);
    }
    Ok((edges, canonical, h))
}

fn verify_unique_cell_footprints<T: Copy + Ord + Send + Sync>(
    spec: &FinalAdmissionSpec,
    input: &earthmesh_quality::QualityMeshInput,
    to_usize: fn(T) -> usize,
    from_usize: fn(usize) -> T,
) -> Result<(), String> {
    let mut footprints: Vec<(u64, T)> = input
        .cells
        .par_iter()
        .enumerate()
        .map(|(cell, polygon)| {
            canonical_cell_footprint(cell, &polygon.vertices, &input.vertices, spec.cell_kind)
                .map(|(_, _, h)| (h, from_usize(cell)))
        })
        .collect::<Result<Vec<_>, String>>()?;
    footprints.par_sort_unstable_by_key(|&(h, cell)| (h, cell));
    let mut i = 0usize;
    while i < footprints.len() {
        let h = footprints[i].0;
        let mut j = i + 1;
        while j < footprints.len() && footprints[j].0 == h {
            j += 1;
        }
        if j - i > 1 {
            let mut seen = Vec::with_capacity(j - i);
            for &(_, cell_id) in &footprints[i..j] {
                let cell = to_usize(cell_id);
                let (edges, canonical, _) = canonical_cell_footprint(
                    cell,
                    &input.cells[cell].vertices,
                    &input.vertices,
                    spec.cell_kind,
                )?;
                if let Some(&(_, _, previous)) = seen
                    .iter()
                    .find(|&&(e, ref c, _)| e == edges && *c == canonical)
                {
                    return Err(format!(
                        "duplicate physical {:?} cells {previous} and {cell}",
                        spec.cell_kind
                    ));
                }
                seen.push((edges, canonical, cell));
            }
        }
        i = j;
    }
    Ok(())
}

fn final_mesh_contract(
    spec: &FinalAdmissionSpec,
    input: &earthmesh_quality::QualityMeshInput,
    report: &earthmesh_quality::MeshQualityReport,
) -> Result<(), String> {
    if input.cells.len() <= u32::MAX as usize {
        verify_unique_cell_footprints::<u32>(spec, input, |c| c as usize, |c| c as u32)?;
    } else {
        verify_unique_cell_footprints::<usize>(spec, input, |c| c, |c| c)?;
    }
    let topology = &report.topology;
    if spec.expected_euler_characteristic == Some(2)
        && (topology.euler_characteristic != 2
            || topology.boundary_edge_count != 0
            || topology.connected_component_count != 1)
    {
        return Err(format!(
            "global Earth/atmosphere requires one closed sphere: Euler={}, boundary_edges={}, components={}",
            topology.euler_characteristic, topology.boundary_edge_count,
            topology.connected_component_count
        ));
    }
    if let Some(issue) = report
        .topology_issues
        .iter()
        .find(|issue| issue.severity == earthmesh_quality::topology::Severity::Fail)
    {
        return Err(format!("{}: {}", issue.issue_type.as_str(), issue.message));
    }
    let geometry = &report.geometry;
    for (name, count) in [
        ("self_intersection_count", geometry.self_intersection_count),
        ("invalid_polygon_count", geometry.invalid_polygon_count),
        ("zero_area_cell_count", geometry.zero_area_cell_count),
        (
            "negative_area_cell_count",
            geometry.negative_area_cell_count,
        ),
        ("non_finite_cell_count", geometry.non_finite_cell_count),
    ] {
        if count != 0 {
            return Err(format!("{name}={count}"));
        }
    }
    Ok(())
}

fn write_quality_report_impl(
    spec: &FinalAdmissionSpec,
    gridfile: &Path,
    report_gridfile: &Path,
    out_dir: &Path,
    target_namelist: Option<&Path>,
    final_admission: bool,
) -> Result<
    (
        earthmesh_quality::MeshQualityReport,
        crate::GridfileMeshPoints,
    ),
    String,
> {
    let timing_enabled =
        final_admission && std::env::var("EARTHMESH_CMRC_TIMING").as_deref() == Ok("1");
    let mut phase_started = Instant::now();
    let needs_cell_neighbors = target_namelist.is_some()
        || gridfile.parent().is_some_and(|dir| {
            dir.join(crate::refinement_demand::nest::ADAPTIVE_REFINEMENT_FILE)
                .is_file()
        });
    let mesh = crate::grid_quality_pipeline::read_gridfile_mesh_points(gridfile)
        .map_err(|err| format!("project quality read {}: {err}", gridfile.display()))?;
    if timing_enabled {
        eprintln!(
            "earthmesh_cli: cmrc_timing phase=admission_read elapsed_ms={}{}",
            phase_started.elapsed().as_millis(),
            earthmesh_delivery::format_cmrc_memory_suffix()
        );
        phase_started = Instant::now();
    }
    let mut input = if needs_cell_neighbors {
        match spec.cell_kind {
            MeshCellKind::Hex if final_admission => {
                crate::grid_quality_pipeline::quality_input_from_gridfile_hex_native(&mesh)
            }
            MeshCellKind::Hex => {
                crate::grid_quality_pipeline::quality_input_from_gridfile_hex(&mesh)
            }
            MeshCellKind::Tri => crate::grid_quality_pipeline::quality_input_from_gridfile(&mesh),
        }
    } else {
        match spec.cell_kind {
            MeshCellKind::Hex if final_admission => {
                crate::grid_quality_pipeline::quality_input_from_gridfile_hex_native_without_neighbors(&mesh)
            }
            MeshCellKind::Hex => {
                crate::grid_quality_pipeline::quality_input_from_gridfile_hex_without_neighbors(&mesh)
            }
            MeshCellKind::Tri => {
                crate::grid_quality_pipeline::quality_input_from_gridfile_without_neighbors(&mesh)
            }
        }
    }
    .map_err(|err| format!("project quality validate {}: {err}", gridfile.display()))?;
    let mut winding_convention = "not_applicable";
    if final_admission {
        // Native producers use both winding conventions. Convert the whole mesh
        // to quality's CCW convention, never reorder/repair individual rings.
        // A shared edge traversed in the same direction stays so under this
        // global reversal; mixed winding and self-intersections remain visible.
        let winding = input.cells.iter().find_map(|cell| {
            let ring = cell
                .vertices
                .iter()
                .map(|&v| input.vertices[v])
                .collect::<Vec<_>>();
            earthmesh_geometry::try_spherical_polygon_area(&ring)
                .ok()
                .map(|area| area.winding)
        });
        winding_convention = match winding {
            Some(earthmesh_geometry::SphericalWinding::Clockwise) => "clockwise_reversed",
            Some(_) => "counter_clockwise",
            None => "unresolved",
        };
        if winding == Some(earthmesh_geometry::SphericalWinding::Clockwise) {
            input
                .cells
                .par_iter_mut()
                .for_each(|cell| cell.vertices.reverse());
        }
    }
    if timing_enabled {
        eprintln!(
            "earthmesh_cli: cmrc_timing phase=admission_build_input elapsed_ms={}{}",
            phase_started.elapsed().as_millis(),
            earthmesh_delivery::format_cmrc_memory_suffix()
        );
        phase_started = Instant::now();
    }
    let target_namelist_text = target_namelist
        .map(|path| {
            fs::read_to_string(path)
                .map_err(|err| format!("project quality read {}: {err}", path.display()))
        })
        .transpose()?;
    let mut effective_thresholds = spec.thresholds;
    let boundary_wall_vertices = if spec.cell_kind == MeshCellKind::Tri {
        crate::obc_boundary_io::read_gridfile_boundary_wall_mask(gridfile, input.vertices.len())
            .map_err(|err| format!("read boundary wall mask: {err}"))?
    } else {
        None
    };
    if boundary_wall_vertices.is_some() {
        effective_thresholds
            .boundary_triangle_angle_window_deg
            .get_or_insert(earthmesh_quality::BOUNDARY_SNAPPED_TRIANGLE_ANGLE_WINDOW_DEG);
    }
    let mut report = earthmesh_quality::compute_with_options(
        &input,
        &effective_thresholds,
        earthmesh_quality::QualityComputationOptions {
            expected_euler_characteristic: spec.expected_euler_characteristic,
            derive_neighbors_from_edges: !needs_cell_neighbors,
            boundary_wall_vertices,
        },
    );
    if timing_enabled {
        eprintln!(
            "earthmesh_cli: cmrc_timing phase=admission_quality_compute elapsed_ms={}{}",
            phase_started.elapsed().as_millis(),
            earthmesh_delivery::format_cmrc_memory_suffix()
        );
        phase_started = Instant::now();
    }
    if spec.expected_euler_characteristic.is_none() {
        // Disconnected islands (including complete single-cell islands) are
        // legitimate in regional/surface-masked products. Keep the diagnostics,
        // but do not apply the standalone validator's connected-mesh contract.
        use earthmesh_quality::{
            topology::{Severity, TopologyIssueType},
            QualityLevel,
        };
        let island = |issue: &earthmesh_quality::topology::TopologyIssue| {
            matches!(
                issue.issue_type,
                TopologyIssueType::DisconnectedMesh | TopologyIssueType::OrphanCell
            )
        };
        if spec.land_surface {
            // A land mesh carved from a land mask has islands, one cell each at
            // coarse resolution; a land model runs them like any other cell,
            // so every island-bearing land mesh read "warn" for being right.
            // The count stays on the gate.
            report.topology_issues.retain(|issue| !island(issue));
        }
        for issue in &mut report.topology_issues {
            if island(issue) {
                issue.severity = Severity::Warn;
                issue
                    .message
                    .push_str(" (allowed components in regional/masked Project domain)");
            }
        }
        for gate in &mut report.gates {
            if gate.metric == "orphan_cell_count" && gate.value > 0.0 {
                if spec.land_surface {
                    gate.level = QualityLevel::Pass;
                    gate.detail = "isolated cells of a land mesh are islands".to_string();
                } else {
                    gate.level = QualityLevel::Warn;
                    gate.detail =
                        "complete isolated cells are allowed in regional/masked Project domains"
                            .to_string();
                }
            }
        }
        report.verdict = report
            .gates
            .iter()
            .map(|gate| gate.level)
            .chain(
                report
                    .topology_issues
                    .iter()
                    .map(|issue| match issue.severity {
                        Severity::Fail => QualityLevel::Fail,
                        Severity::Warn => QualityLevel::Warn,
                    }),
            )
            .fold(QualityLevel::Pass, |worst, level| {
                if level.is_worse_than(worst) {
                    level
                } else {
                    worst
                }
            });
    }
    report.mesh_name = report_gridfile.display().to_string();
    let cell_view = match spec.cell_kind {
        MeshCellKind::Hex => "hex",
        MeshCellKind::Tri => "tri",
    };
    report.cell_view = cell_view.to_string();
    if let Some(namelist) = target_namelist_text {
        let recorded_g = crate::hfield_gridfile_context::read_hfield_gridfile_g(gridfile)
            .map_err(|err| format!("project quality read h-field gradation: {err}"))?;
        crate::grid_quality_pipeline::attach_hfield_diagnostics_from_namelist_with_g(
            &mut report,
            &input,
            &mesh,
            cell_view,
            &namelist,
            recorded_g,
        )
        .map_err(|err| format!("project quality attach h-field diagnostics: {err}"))?;
    }
    // A run refines one way or the other; this artifact follows the gridfile,
    // not the optional target namelist.
    crate::grid_quality_pipeline::attach_adaptive_diagnostics_from_gridfile_path(
        &mut report,
        &input,
        &mesh,
        cell_view,
        gridfile,
    )
    .map_err(|err| format!("project quality attach point+radius diagnostics: {err}"))?;
    let admission = if final_admission {
        let admission = final_mesh_contract(spec, &input, &report);
        if timing_enabled {
            eprintln!(
                "earthmesh_cli: cmrc_timing phase=admission_contract elapsed_ms={}{}",
                phase_started.elapsed().as_millis(),
                earthmesh_delivery::format_cmrc_memory_suffix()
            );
        }
        report.gates.push(earthmesh_quality::GateResult {
            metric: "final_mesh_admission".to_string(),
            value: f64::from(admission.is_err()),
            level: if admission.is_ok() {
                earthmesh_quality::QualityLevel::Pass
            } else {
                report.verdict = earthmesh_quality::QualityLevel::Fail;
                earthmesh_quality::QualityLevel::Fail
            },
            detail: format!(
                "{}; native_winding={winding_convention}",
                admission.as_ref().err().map(String::as_str).unwrap_or(
                    "stored physical cells satisfy the Project cell and domain contracts"
                )
            ),
        });
        admission
    } else {
        Ok(())
    };
    earthmesh_quality::io::write_all(&report, out_dir)
        .map_err(|err| format!("project quality write report: {err}"))?;
    let repair_plan_path = out_dir.join("quality_repair_plan.json");
    if let Some(repair_level_cap) = spec.repair_level_cap {
        fs::write(
            &repair_plan_path,
            earthmesh_quality::io::to_quality_repair_plan_json_capped(&report, repair_level_cap),
        )
        .map_err(|err| format!("project quality write capped repair plan: {err}"))?;
    } else if repair_plan_path.exists() {
        fs::remove_file(&repair_plan_path).map_err(|err| {
            format!(
                "final admission remove non-capped repair plan {}: {err}",
                repair_plan_path.display()
            )
        })?;
    }
    admission.map_err(|reason| {
        format!(
            "final mesh admission failed for {}: {reason}; report={}",
            report_gridfile.display(),
            out_dir.join("quality_summary.json").display()
        )
    })?;
    Ok((report, mesh))
}

#[cfg(test)]
mod tests {
    use super::*;
    use earthmesh_geometry::Point;
    use earthmesh_quality::{QualityCell, QualityMeshInput, QualityThresholds};
    use std::time::{SystemTime, UNIX_EPOCH};

    fn baseline_quality() -> earthmesh_quality::MeshQualityReport {
        earthmesh_quality::compute(
            &QualityMeshInput {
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
            },
            &QualityThresholds::default(),
        )
    }

    fn write_canonical_tri_gridfile(path: &Path) {
        let state = earthmesh_mesh::gridinit_voronoi_state_canonical(1, 0, 1.0, 0.25, 100).unwrap();
        let mesh = crate::mesh_conversion_gridfile_state::gridfile_mesh_from_one_based_state(
            &state.grid,
            &state.tabs,
        )
        .unwrap();
        crate::unstructured_mesh_io::write_unstructured_mesh_netcdf(path, &mesh).unwrap();
    }

    #[test]
    fn final_contract_rejects_duplicate_physical_cells_but_allows_split_vertices_and_islands() {
        use earthmesh_quality::topology::{Severity, TopologyIssueType};

        for (kind, ring) in [
            (
                MeshCellKind::Tri,
                vec![
                    Point::new(0.0, 0.0),
                    Point::new(2.0, 0.0),
                    Point::new(0.0, 2.0),
                ],
            ),
            (
                MeshCellKind::Hex,
                vec![
                    Point::new(0.0, 0.0),
                    Point::new(2.0, 0.0),
                    Point::new(3.0, 1.0),
                    Point::new(2.0, 2.0),
                    Point::new(0.0, 2.0),
                    Point::new(-1.0, 1.0),
                ],
            ),
        ] {
            let n = ring.len();
            let spec = FinalAdmissionSpec {
                cell_kind: kind,
                land_surface: false,
                expected_euler_characteristic: None,
                thresholds: QualityThresholds::default(),
                repair_level_cap: None,
            };
            let check = |input: &QualityMeshInput| {
                let mut report = earthmesh_quality::compute(input, &spec.thresholds);
                // Match regional final admission's permission for disconnected islands.
                for issue in &mut report.topology_issues {
                    if matches!(
                        issue.issue_type,
                        TopologyIssueType::DisconnectedMesh | TopologyIssueType::OrphanCell
                    ) {
                        issue.severity = Severity::Warn;
                    }
                }
                final_mesh_contract(&spec, input, &report)
            };
            let mut input = QualityMeshInput {
                vertices: ring.iter().chain(&ring).copied().collect(),
                cells: vec![
                    QualityCell {
                        vertices: (0..n).collect(),
                        refine_level: None,
                        neighbors: vec![],
                        center: None,
                    },
                    QualityCell {
                        vertices: (n..2 * n).collect(),
                        refine_level: None,
                        neighbors: vec![],
                        center: None,
                    },
                ],
            };
            // Separate IDs must not hide a duplicate; cyclic ordering does not matter.
            input.cells[1].vertices.rotate_left(1);
            assert!(check(&input).unwrap_err().contains("duplicate physical"));
            input.cells[1].vertices.reverse();
            assert!(check(&input).unwrap_err().contains("duplicate physical"));
            input.cells[1].vertices.reverse();
            // Longitude aliases (including -180/+180) and signed zero are
            // identical locations, without a tolerance that merges nearby cells.
            for (point, original) in input.vertices[..n].iter_mut().zip(&ring) {
                *point = Point::new(original.x - 180.0, original.y);
            }
            for (point, original) in input.vertices[n..].iter_mut().zip(&ring) {
                *point = Point::new(
                    original.x + 180.0,
                    if original.y == 0.0 { -0.0 } else { original.y },
                );
            }
            assert!(check(&input).unwrap_err().contains("duplicate physical"));
            // Adding 180 before wrapping rounds this non-integer alias to -180.
            let x = -179.99999999999997;
            input.vertices[0].x = x;
            input.vertices[n].x = x + 360.0;
            for (point, original) in input.vertices[1..n].iter_mut().zip(&ring[1..]) {
                *point = *original;
            }
            for (point, original) in input.vertices[n + 1..].iter_mut().zip(&ring[1..]) {
                *point = *original;
            }
            assert!(check(&input).unwrap_err().contains("duplicate physical"));
            input.vertices[..n].copy_from_slice(&ring);
            input.vertices[n..].copy_from_slice(&ring);
            // Two genuinely separate islands remain admissible.
            for point in &mut input.vertices[n..] {
                point.x += 10.0;
            }
            assert!(check(&input).is_ok());
            // Reflect through the common edge and reverse winding: touching polygons
            // have duplicated boundary coordinates/IDs, but different footprints.
            for (point, original) in input.vertices[n..].iter_mut().zip(&ring) {
                *point = Point::new(original.x, -original.y);
            }
            input.cells[1].vertices.reverse();
            assert!(check(&input).is_ok());
            let report = earthmesh_quality::compute(&input, &spec.thresholds);
            let vertex = input.cells[1].vertices[0];
            input.cells[1].vertices[0] = usize::MAX;
            assert!(final_mesh_contract(&spec, &input, &report)
                .unwrap_err()
                .contains("invalid vertex"));
            input.cells[1].vertices[0] = vertex;
            input.vertices[vertex].x = f64::NAN;
            assert!(final_mesh_contract(&spec, &input, &report)
                .unwrap_err()
                .contains("non-finite vertex"));
        }
    }

    #[test]
    fn staged_final_admission_reads_staged_but_reports_published_mesh_name() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_staged_final_admission_{}_{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap_or_default()
                .as_nanos()
        ));
        fs::create_dir_all(&root).unwrap();
        let staged = root.join("staged/final.nc4.tmp");
        let published = root.join("published/final.nc4");
        let out = root.join("quality");
        fs::create_dir_all(staged.parent().unwrap()).unwrap();
        write_canonical_tri_gridfile(&staged);

        let report = admit_staged_final_gridfile(
            &FinalAdmissionSpec {
                cell_kind: MeshCellKind::Tri,
                land_surface: false,
                expected_euler_characteristic: None,
                thresholds: earthmesh_quality::QualityThresholds::default(),
                repair_level_cap: None,
            },
            &staged,
            &published,
            &out,
        )
        .unwrap();

        assert_eq!(report.mesh_name, published.display().to_string());
        let summary = fs::read_to_string(out.join("quality_summary.json")).unwrap();
        assert!(summary.contains(&published.display().to_string()));
        assert!(
            !summary.contains(&staged.display().to_string()),
            "quality report must expose the final published path, not the staged path"
        );
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn final_admission_reads_adaptive_sidecar_beside_gridfile_not_namelist() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_adaptive_final_admission_{}_{}",
            std::process::id(),
            SystemTime::now()
                .duration_since(UNIX_EPOCH)
                .unwrap_or_default()
                .as_nanos()
        ));
        let gridfile = root.join("result/gridfile.nc4");
        let namelist = root.join("run/project.nml");
        let out = root.join("quality");
        fs::create_dir_all(gridfile.parent().unwrap()).unwrap();
        fs::create_dir_all(namelist.parent().unwrap()).unwrap();
        write_canonical_tri_gridfile(&gridfile);
        fs::write(&namelist, "&quality\n/\n").unwrap();
        fs::write(
            gridfile.parent().unwrap().join("adaptive_refinement.json"),
            r#"{"enabled":true,"max_level":3,"base_m":1000,"coastline":false,"passes":[{"level":3,"circles":[{"lon":0,"lat":0,"radius_m":30000000}]}]}"#,
        )
        .unwrap();

        let spec = FinalAdmissionSpec {
            cell_kind: MeshCellKind::Tri,
            land_surface: false,
            expected_euler_characteristic: None,
            thresholds: earthmesh_quality::QualityThresholds::default(),
            repair_level_cap: None,
        };
        let report = admit_final_gridfile(&spec, &gridfile, &out, Some(&namelist)).unwrap();
        assert!(
            report.adaptive.as_ref().is_some_and(|diagnostics| {
                diagnostics.circle_count == 1 && !diagnostics.actual_refine_levels_recorded
            }),
            "final admission must inspect the adaptive artifact next to the selected gridfile"
        );
        // The fixture records no actual levels, so the gate reads the target
        // side only and says why, instead of warning on every cell.
        assert!(report.gates.iter().any(|gate| {
            gate.metric == "adaptive_missing_level_count"
                && gate.level == earthmesh_quality::QualityLevel::Pass
                && gate.detail.contains("not measured")
        }));
        let without_namelist = admit_final_gridfile(&spec, &gridfile, &out, None).unwrap();
        assert_eq!(without_namelist.adaptive, report.adaptive);
        let _ = fs::remove_dir_all(root);
    }

    #[test]
    fn candidate_selection_keeps_baseline_for_equal_or_regressing_meshes() {
        let baseline = baseline_quality();
        assert_eq!(
            select_auto_refine_candidate(&baseline, &baseline),
            AutoRefineCandidateSelection::Baseline
        );

        let mut regressing = baseline.clone();
        regressing.geometry.cell_edge_length_cv.max += 0.01;
        assert_eq!(
            select_auto_refine_candidate(&baseline, &regressing),
            AutoRefineCandidateSelection::Baseline
        );
    }

    #[test]
    fn candidate_selection_accepts_only_strict_improvement() {
        let baseline = baseline_quality();
        let mut improved = baseline.clone();
        improved.geometry.aspect_ratio.max *= 0.9;
        assert_eq!(
            select_auto_refine_candidate(&baseline, &improved),
            AutoRefineCandidateSelection::Candidate
        );

        let mut failed = baseline;
        failed.verdict = earthmesh_quality::QualityLevel::Fail;
        failed
            .gates
            .iter_mut()
            .find(|gate| gate.metric == "aspect_ratio_max")
            .unwrap()
            .level = earthmesh_quality::QualityLevel::Fail;
        let mut warned = failed.clone();
        warned.verdict = earthmesh_quality::QualityLevel::Warn;
        warned
            .gates
            .iter_mut()
            .find(|gate| gate.metric == "aspect_ratio_max")
            .unwrap()
            .level = earthmesh_quality::QualityLevel::Warn;
        assert_eq!(
            select_auto_refine_candidate(&failed, &warned),
            AutoRefineCandidateSelection::Candidate
        );
    }

    #[test]
    fn decision_manifest_records_candidate_and_selected_meshes() {
        let nonce = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos();
        let root = std::env::temp_dir().join(format!(
            "earthmesh_auto_refine_decision_{}_{}",
            std::process::id(),
            nonce
        ));
        let baseline = root.join("baseline/gridfile.grid");
        let candidate = root.join("candidate/gridfile.grid");
        let baseline_quality = root.join("reports/baseline/quality_summary.json");
        let candidate_quality = root.join("reports/candidate/quality_summary.json");
        let regressions = [earthmesh_quality::QualityMetricRegression {
            metric: "aspect_ratio.max".to_string(),
            preference: earthmesh_quality::QualityMetricPreference::Lower,
            baseline: 3.0,
            candidate: 3.5,
        }];
        let path = write_auto_refine_decision(
            &root,
            &AutoRefineDecision {
                pass: 2,
                decision: "rejected",
                reason: "candidate regressed",
                regressions: &regressions,
                baseline_gridfile: Some(&baseline),
                candidate_gridfile: &candidate,
                selected_gridfile: &baseline,
                baseline_quality_report: Some(&baseline_quality),
                candidate_quality_report: &candidate_quality,
                selected_quality_report: &baseline_quality,
                baseline_verdict: Some(earthmesh_quality::QualityLevel::Warn),
                candidate_verdict: earthmesh_quality::QualityLevel::Fail,
                selected_verdict: earthmesh_quality::QualityLevel::Warn,
            },
        )
        .expect("write decision manifest");

        let json = fs::read_to_string(path).expect("read decision manifest");
        assert!(json.contains("\"schema_version\": 1"));
        assert!(json.contains("\"decision\": \"rejected\""));
        assert!(json.contains(&format!(
            "\"candidate_gridfile\": \"{}\"",
            candidate.display()
        )));
        assert!(json.contains(&format!(
            "\"selected_gridfile\": \"{}\"",
            baseline.display()
        )));
        assert!(json.contains(&format!(
            "\"candidate_quality_report\": \"{}\"",
            candidate_quality.display()
        )));
        assert!(json.contains(&format!(
            "\"selected_quality_report\": \"{}\"",
            baseline_quality.display()
        )));
        assert!(json.contains("\"candidate_verdict\": \"fail\""));
        assert!(json.contains(
            "{\"metric\": \"aspect_ratio.max\", \"preferred\": \"lower\", \"baseline\": 3, \"candidate\": 3.5, \"delta\": 0.5}"
        ));
        let _ = fs::remove_dir_all(root);
    }
}
