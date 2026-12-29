use std::fs;
use std::path::PathBuf;

use crate::cli_args::usage;

/// `--mesh-quality <gridfile.nc4> [out_dir] [quality.nml] [--kind tri|hex] [--land-surface]`:
/// read a gridfile, build the selected cell-view quality input, and write
/// quality_summary.json /.csv, worst_cells.geojson and quality_report.md. The
/// optional third arg is a namelist whose `&quality` block configures the gate
/// thresholds and the on-violation policy; with `on_violation = 'block'` a Fail
/// verdict exits non-zero (CI gate). Absent ⇒ default thresholds, warn-only
/// (unchanged compatibility behavior).
pub(crate) fn run_mesh_quality(args: impl Iterator<Item = String>) -> Result<(), String> {
    // Optional `--kind tri|hex` selects the cell view: hex/atmos (MPAS) meshes are
    // measured as their W-cell hexagons (≈120° angles); tri/FVCOM meshes as the M
    // triangles. Default tri for backward compatibility. The rest stays positional:
    // <gridfile> [out_dir] [quality.nml].
    let mut kind = String::from("tri");
    let mut land_surface = false;
    let mut positional: Vec<String> = Vec::new();
    let mut args = args;
    while let Some(a) = args.next() {
        if a == "--kind" {
            kind = args
                .next()
                .ok_or_else(|| usage("--kind needs a value (tri|hex)"))?;
        } else if a == "--land-surface" {
            land_surface = true;
        } else if a.starts_with('-') {
            return Err(usage(&format!("unknown --mesh-quality option `{a}`")));
        } else {
            positional.push(a);
        }
    }
    let gridfile = PathBuf::from(
        positional
            .first()
            .ok_or_else(|| usage("--mesh-quality needs a gridfile path"))?,
    );
    if positional.len() > 3 {
        return Err(usage("--mesh-quality accepts at most 3 positional args"));
    }
    let out_dir = positional.get(1).map(PathBuf::from).unwrap_or_else(|| {
        gridfile
            .parent()
            .map(|p| p.to_path_buf())
            .unwrap_or_else(|| PathBuf::from("."))
    });
    let quality_cfg_path = positional.get(2).map(PathBuf::from);
    let kind = parse_quality_kind(&kind)?;

    let mesh = earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(&gridfile)
        .map_err(|e| format!("read gridfile {}: {e}", gridfile.display()))?;
    let input = if kind == "hex" {
        earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile_hex(&mesh)
    } else {
        earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile(&mesh)
    }
    .map_err(|e| format!("validate gridfile {} for quality: {e}", gridfile.display()))?;

    // Optional &quality block → thresholds + policy; absent ⇒ defaults + warn.
    let quality_cfg_text = match &quality_cfg_path {
        Some(p) => Some(
            fs::read_to_string(p)
                .map_err(|e| format!("read quality config {}: {e}", p.display()))?,
        ),
        None => None,
    };
    let (mut thresholds, on_violation) = match &quality_cfg_text {
        Some(p) => {
            let q = earthmesh_core::QualityNamelist::from_quality_namelist(p)?;
            (
                earthmesh_cli::quality_thresholds_from_namelist(&q),
                q.on_violation,
            )
        }
        None => (
            earthmesh_quality::QualityThresholds::default(),
            "warn".to_string(),
        ),
    };
    let boundary_wall_vertices = if kind == "tri" {
        earthmesh_cli::obc_boundary_io::read_gridfile_boundary_wall_mask(
            &gridfile,
            input.vertices.len(),
        )
        .map_err(|err| format!("read boundary wall mask: {err}"))?
    } else {
        None
    };
    if boundary_wall_vertices.is_some() {
        thresholds
            .boundary_triangle_angle_window_deg
            .get_or_insert(earthmesh_quality::BOUNDARY_SNAPPED_TRIANGLE_ANGLE_WINDOW_DEG);
    }
    if on_violation.eq_ignore_ascii_case("auto_refine") {
        return Err(
            "on_violation=auto_refine requires `mkgrd.x --project <project.yaml>` so EarthMesh can change refinement and rerun; standalone --mesh-quality is read-only"
                .to_string(),
        );
    }

    let mut report = earthmesh_quality::compute_with_options(
        &input,
        &thresholds,
        earthmesh_quality::QualityComputationOptions {
            boundary_wall_vertices,
            ..Default::default()
        },
    );
    if land_surface {
        apply_land_surface_island_policy(&mut report);
    }
    report.mesh_name = gridfile.display().to_string();
    report.cell_view = kind.to_string();
    if let Some(text) = &quality_cfg_text {
        let attached =
            earthmesh_cli::grid_quality_pipeline::attach_hfield_diagnostics_from_namelist_with_g(
                &mut report,
                &input,
                &mesh,
                kind,
                text,
                earthmesh_cli::hfield_gridfile_context::read_hfield_gridfile_g(&gridfile)
                    .map_err(|e| format!("read h-field gradation: {e}"))?,
            )
            .map_err(|e| format!("attach h-field diagnostics: {e}"))?;
        if attached {
            println!("mesh_quality_hfield=1");
        }
    }
    // A run refines one way or the other, so at most one of these attaches.
    let attached =
        earthmesh_cli::grid_quality_pipeline::attach_adaptive_diagnostics_from_gridfile_path(
            &mut report,
            &input,
            &mesh,
            kind,
            &gridfile,
        )
        .map_err(|e| format!("attach point+radius diagnostics: {e}"))?;
    if attached {
        println!("mesh_quality_adaptive=1");
    }
    let written = earthmesh_quality::io::write_all(&report, &out_dir)
        .map_err(|e| format!("write quality report to {}: {e}", out_dir.display()))?;
    println!("mesh_quality_kind={kind}");
    if land_surface {
        println!("mesh_quality_land_surface=1");
    }
    println!("mesh_quality_verdict={}", report.verdict.as_str());
    println!("mesh_quality_cells={}", report.geometry.cell_count);
    println!(
        "mesh_quality_min_angle_deg={}",
        report.geometry.min_angle_deg
    );
    println!(
        "mesh_quality_edge_cv_max={}",
        report.geometry.cell_edge_length_cv.max
    );
    println!(
        "mesh_quality_angle_deviation_deg_max={}",
        report.geometry.angle_deviation_deg.max
    );
    println!(
        "mesh_quality_triangle_eta_local_min={}",
        report.geometry.triangle_eta.min
    );
    println!(
        "mesh_quality_triangle_nsr_local_min={}",
        report.geometry.triangle_nsr.min
    );
    println!(
        "mesh_quality_cell_sides=tri:{} quad:{} pent:{} hex:{} hept:{} other:{}",
        report.topology.triangle_cell_count,
        report.topology.quadrilateral_cell_count,
        report.topology.pentagon_cell_count,
        report.topology.hexagon_cell_count,
        report.topology.heptagon_cell_count,
        report.topology.other_polygon_cell_count
    );
    for path in &written {
        println!("mesh_quality_output={}", path.display());
    }
    // on_violation = block ⇒ a Fail verdict aborts with a non-zero exit code.
    if report.verdict.as_str() == "fail" && on_violation.eq_ignore_ascii_case("block") {
        return Err(format!(
            "quality gate failed (verdict=fail, on_violation=block); reports in {}",
            out_dir.display()
        ));
    }
    Ok(())
}

fn parse_quality_kind(kind: &str) -> Result<&'static str, String> {
    match kind.trim() {
        "tri" => Ok("tri"),
        "hex" => Ok("hex"),
        other => Err(usage(&format!(
            "--kind must be `tri` or `hex`, got `{other}`"
        ))),
    }
}

fn apply_land_surface_island_policy(report: &mut earthmesh_quality::MeshQualityReport) {
    use earthmesh_quality::{
        topology::{Severity, TopologyIssueType},
        QualityLevel,
    };
    report.topology_issues.retain(|issue| {
        !matches!(
            issue.issue_type,
            TopologyIssueType::DisconnectedMesh | TopologyIssueType::OrphanCell
        )
    });
    for gate in &mut report.gates {
        if gate.metric == "orphan_cell_count" && gate.value > 0.0 {
            gate.level = QualityLevel::Pass;
            gate.detail = "isolated cells of a land mesh are islands".to_string();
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
