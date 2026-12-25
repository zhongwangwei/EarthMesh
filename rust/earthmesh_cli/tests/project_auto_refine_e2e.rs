mod support;

use std::fs;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::sync::atomic::{AtomicU64, Ordering};
use std::time::{SystemTime, UNIX_EPOCH};

static ROOT_SEQUENCE: AtomicU64 = AtomicU64::new(0);

fn temp_root() -> PathBuf {
    // `as_nanos` reports whole microseconds on macOS, and the harness starts
    // these tests within the same microsecond, so pid+time alone handed two
    // tests the same directory: one test's write tore the other's read, and
    // whichever finished first deleted the other's outputs. The counter makes
    // the name unique within the process; pid+time still separates runs.
    let nonce = SystemTime::now()
        .duration_since(UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let sequence = ROOT_SEQUENCE.fetch_add(1, Ordering::Relaxed);
    std::env::temp_dir().join(format!(
        "earthmesh_project_auto_refine_e2e_{}_{}_{}",
        std::process::id(),
        nonce,
        sequence
    ))
}

fn find_named(root: &Path, name: &str, found: &mut Vec<PathBuf>) {
    let Ok(entries) = fs::read_dir(root) else {
        return;
    };
    for entry in entries.flatten() {
        let path = entry.path();
        if path.is_dir() {
            find_named(&path, name, found);
        } else if path.file_name().and_then(|value| value.to_str()) == Some(name) {
            found.push(path);
        }
    }
}

fn json_usize(text: &str, key: &str) -> usize {
    let marker = format!("\"{key}\":");
    let tail = text
        .split_once(&marker)
        .unwrap_or_else(|| panic!("missing {marker} in quality report"))
        .1
        .trim_start();
    tail.chars()
        .take_while(char::is_ascii_digit)
        .collect::<String>()
        .parse()
        .unwrap_or_else(|error| panic!("parse {key} from {tail:?}: {error}"))
}

fn json_f64(text: &str, key: &str) -> f64 {
    let marker = format!("\"{key}\":");
    let tail = text
        .split_once(&marker)
        .unwrap_or_else(|| panic!("missing {marker} in quality report"))
        .1
        .trim_start();
    tail.chars()
        .take_while(|ch| ch.is_ascii_digit() || matches!(ch, '-' | '+' | '.' | 'e' | 'E'))
        .collect::<String>()
        .parse()
        .unwrap_or_else(|error| panic!("parse {key} from {tail:?}: {error}"))
}

fn json_string(text: &str, key: &str) -> String {
    let marker = format!("\"{key}\": \"");
    text.split_once(&marker)
        .unwrap_or_else(|| panic!("missing {marker} in decision manifest"))
        .1
        .split_once('"')
        .unwrap_or_else(|| panic!("unterminated {key} in decision manifest"))
        .0
        .to_string()
}

fn json_stat_max(text: &str, key: &str) -> f64 {
    let marker = format!("\"{key}\":");
    let tail = text
        .split_once(&marker)
        .unwrap_or_else(|| panic!("missing {marker} in quality report"))
        .1;
    json_f64(tail, "max")
}

#[test]
fn project_cli_accepts_candidate_when_guarded_quality_strictly_improves() {
    let root = temp_root();
    fs::create_dir_all(&root).unwrap();
    let project_path = root.join("project.yaml");
    let example_path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/projects/auto_refine.yaml");
    // Asserts h-field diagnostics reached the report from the real engine
    // namelist, and the h-field is opt-in now that point+radius is the default.
    let project = fs::read_to_string(&example_path)
        .unwrap_or_else(|error| panic!("read {}: {error}", example_path.display()))
        .replace(
            "refinement:\n",
            "refinement:\n  hfield:\n    enabled: true\n",
        );
    // Isolate quality selection from the pending regional/refined MPAS context.
    let project = project.replace("model_format: Mpas", "model_format: CoLM");
    // Evened out, the example's hex cells pass outright and AutoRefine has
    // nothing to do; this exercises the repair and its selection.
    let project = project.replace("expert:\n", "expert:\n  hex_cell_evening: false\n");
    fs::write(&project_path, project).unwrap();
    // Use the lightly relaxed 1-iteration legacy spring baseline rather than
    // the converged default primal-dual mother grid so pass-2 Method-C repair
    // strictly improves all guarded quality metrics.
    let output = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&root)
            .env("EARTHMESH_UNIFORM_OPTIMIZER", "legacy_spring")
            .args([
                "--project",
                project_path.to_str().unwrap(),
                "--max-tris",
                "100000",
                "--quiet",
            ]),
    )
    .expect("run Project AutoRefine CLI");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "stderr:\n{stderr}");
    assert!(
        stderr.contains("auto_refine applying") && stderr.contains("pass 2"),
        "the complete CLI path must execute a local quality-repair retry:\n{stderr}"
    );
    let mut adapters = Vec::new();
    find_named(&root, "adapter.nml", &mut adapters);
    let adapter = adapters
        .iter()
        .find(|path| {
            path.to_string_lossy()
                .contains("quality_auto_refine/pass_2")
        })
        .unwrap_or_else(|| panic!("missing pass-2 adapter under {}", root.display()));
    let adapter_text = fs::read_to_string(adapter).unwrap();
    assert!(
        earthmesh_core::EarthmeshConfig::from_mkgrd_namelist(&adapter_text)
            .unwrap()
            .defer_model_exports
    );
    assert!(adapter_text.contains("RL%refine_spc = .TRUE."));
    assert!(adapter_text.contains("hfield_target_levels_json"));
    let mut quality_reports = Vec::new();
    find_named(&root, "quality_summary.json", &mut quality_reports);
    assert!(
        quality_reports.len() >= 2,
        "expected quality reports before and after repair, found {quality_reports:?}"
    );
    let initial_report = quality_reports
        .iter()
        .find(|path| !path.to_string_lossy().contains("quality_auto_refine"))
        .expect("initial quality report");
    let pass_2_report = quality_reports
        .iter()
        .find(|path| {
            path.to_string_lossy()
                .contains("quality_auto_refine/pass_2")
        })
        .expect("pass-2 quality report");
    let initial_quality = fs::read_to_string(initial_report).unwrap();
    let pass_2_quality = fs::read_to_string(pass_2_report).unwrap();
    for (label, quality) in [
        ("baseline", initial_quality.as_str()),
        ("pass-2 candidate", pass_2_quality.as_str()),
    ] {
        assert!(
            quality.contains("\"hfield\": {\"enabled\":true"),
            "{label} AutoRefine quality must include diagnostics from its actual engine namelist: {quality}"
        );
        assert_eq!(
            json_usize(quality, "target_above_actual_count"),
            0,
            "{label} must satisfy the complete original-plus-repair HField demand"
        );
    }
    assert!(
        json_usize(&pass_2_quality, "cell_count") > json_usize(&initial_quality, "cell_count"),
        "local repair must refine the measured mesh"
    );
    // The baseline failed on a hex sliver (aspect 27.7) behind a 97-degree
    // triangle; the angle contract now holds hex grids' triangles in the
    // window too, so it starts at warn and the repair still has to beat it.
    assert!(
        initial_quality.contains("\"verdict\": \"warn\"")
            && pass_2_quality.contains("\"verdict\": \"warn\""),
        "the baseline is warn once its triangles are in the window, and the candidate stays warn"
    );
    assert!(
        json_stat_max(&pass_2_quality, "aspect_ratio")
            < json_stat_max(&initial_quality, "aspect_ratio")
            && json_stat_max(&pass_2_quality, "cell_edge_length_cv")
                < json_stat_max(&initial_quality, "cell_edge_length_cv"),
        "the pass-2 candidate must improve both guarded shape maxima"
    );
    assert_eq!(
        json_usize(&pass_2_quality, "non_manifold_vertex_fan_count"),
        0,
        "a single connected repair target must not introduce a non-manifold vertex fan"
    );

    let mut repair_plans = Vec::new();
    find_named(&root, "quality_repair_plan.json", &mut repair_plans);
    let initial_plan = repair_plans
        .iter()
        .find(|path| !path.to_string_lossy().contains("quality_auto_refine"))
        .expect("initial repair plan");
    assert!(
        fs::read_to_string(initial_plan)
            .unwrap()
            .contains("\"total_cells\": 1"),
        "AutoRefine must make one attributable local change per default pass"
    );

    let mut decisions = Vec::new();
    find_named(&root, "auto_refine_decision.json", &mut decisions);
    let decision = decisions
        .iter()
        .find(|path| {
            path.to_string_lossy()
                .contains("quality_auto_refine/pass_2")
        })
        .expect("pass-2 selection decision");
    let decision = fs::read_to_string(decision).unwrap();
    assert!(decision.contains("\"schema_version\": 1"));
    assert!(decision.contains("\"decision\": \"accepted\""));
    assert!(decision.contains("\"baseline_verdict\": \"warn\""));
    assert!(decision.contains("\"candidate_verdict\": \"warn\""));
    assert!(decision.contains("\"selected_verdict\": \"warn\""));
    assert!(decision.contains("\"regressions\": []"));
    for key in [
        "baseline_quality_report",
        "candidate_quality_report",
        "selected_quality_report",
    ] {
        let path = PathBuf::from(json_string(&decision, key));
        let path = if path.is_absolute() {
            path
        } else {
            root.join(path)
        };
        assert!(path.is_file(), "{key} does not exist: {}", path.display());
    }
    let _ = fs::remove_dir_all(root);
}

#[test]
fn project_block_quality_delivers_regional_hfield_mpas_after_admission() {
    let root = temp_root();
    fs::create_dir_all(&root).unwrap();
    let project_path = root.join("project.yaml");
    let example_path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/projects/auto_refine.yaml");
    let project = fs::read_to_string(&example_path)
        .unwrap_or_else(|error| panic!("read {}: {error}", example_path.display()))
        // These exercise the h-field's own gates, and the h-field is opt-in now.
        .replace(
            "refinement:\n",
            "refinement:\n  hfield:\n    enabled: true\n",
        )
        .replace("!Nxp 40", "!Nxp 9")
        .replace("on_violation: AutoRefine", "on_violation: Block");
    fs::write(&project_path, project).unwrap();

    let output = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&root)
            .args([
                "--project",
                project_path.to_str().unwrap(),
                "--max-tris",
                "100000",
                "--quiet",
            ]),
    )
    .expect("run Project Block CLI");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "regional HField MPAS: {stderr}");
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        stdout.contains("project_final_quality="),
        "final admission must precede delivery"
    );
    let field = |prefix: &str| {
        stdout
            .lines()
            .find_map(|line| line.strip_prefix(prefix))
            .unwrap_or_else(|| panic!("missing {prefix}: {stdout}"))
    };
    assert!(
        stdout.find("project_final_quality=").unwrap() < stdout.find("mpas_mesh_input=").unwrap()
    );
    assert!(Path::new(field("mpas_parent_gridfile=")).is_file());
    assert!(Path::new(field("mpas_graph_info=")).is_file());
    let mpas = netcdf::open(field("mpas_mesh_input=")).unwrap();
    assert_eq!(
        mpas.attribute("earthmesh_mpas_cellwidth_source")
            .unwrap()
            .value()
            .unwrap(),
        netcdf::AttributeValue::Str("method_c_hfield_quantized_w_demand_v1".into())
    );
    let density = mpas
        .variable("meshDensity")
        .unwrap()
        .get_values::<f64, _>(..)
        .unwrap();
    assert!(!density.is_empty());
    assert!(density
        .iter()
        .all(|value| value.is_finite() && *value > 0.0 && *value <= 1.0));
    drop(mpas);
    let mut quality_reports = Vec::new();
    find_named(&root, "quality_summary.json", &mut quality_reports);
    let quality = fs::read_to_string(
        quality_reports
            .iter()
            .find(|path| !path.to_string_lossy().contains("quality_auto_refine"))
            .expect("Block quality report"),
    )
    .unwrap();
    assert!(
        quality.contains("\"hfield\": {\"enabled\":true"),
        "Block quality must include HField diagnostics and gates: {quality}"
    );

    let _ = fs::remove_dir_all(root);
}

#[test]
fn project_cli_rejects_a_real_refined_candidate_when_guarded_quality_regresses() {
    let root = temp_root();
    fs::create_dir_all(&root).unwrap();
    let project_path = root.join("project.yaml");
    let example_path =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/projects/auto_refine.yaml");
    let example = fs::read_to_string(&example_path).unwrap_or_else(|error| {
        panic!("read {}: {error}", example_path.display());
    });
    assert!(example.contains("  niter: 1"));
    assert!(example.contains("  niter_refine: 1"));
    let project = example
        .replace(
            "refinement:\n",
            "refinement:\n  hfield:\n    enabled: true\n",
        )
        .replace("  niter: 1", "  niter: 20")
        .replace("  niter_refine: 1", "  niter_refine: 20");
    // Isolate quality selection from the pending regional/refined MPAS context.
    let project = project.replace("model_format: Mpas", "model_format: CoLM");
    // As in the acceptance test: without it the baseline passes and no
    // candidate is ever made.
    let project = project.replace("expert:\n", "expert:\n  hex_cell_evening: false\n");
    fs::write(&project_path, project).unwrap();

    let output = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&root)
            .args([
                "--project",
                project_path.to_str().unwrap(),
                "--max-tris",
                "100000",
                "--quiet",
            ]),
    )
    .expect("run Project AutoRefine rejection CLI");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "stderr:\n{stderr}");
    assert!(
        stderr.contains("auto_refine applying") && stderr.contains("auto_refine rejected pass 2"),
        "the complete CLI path must generate and reject a real candidate:\n{stderr}"
    );

    let mut decisions = Vec::new();
    find_named(&root, "auto_refine_decision.json", &mut decisions);
    let decision_path = decisions
        .iter()
        .find(|path| {
            path.to_string_lossy()
                .contains("quality_auto_refine/pass_2")
        })
        .expect("pass-2 rejection decision");
    let decision = fs::read_to_string(decision_path).unwrap();
    let decision_json: serde_json::Value = serde_json::from_str(&decision)
        .unwrap_or_else(|error| panic!("parse auto_refine_decision.json: {error}\n{decision}"));
    assert_eq!(decision_json["schema_version"].as_u64(), Some(1));
    assert_eq!(decision_json["decision"].as_str(), Some("rejected"));
    assert_eq!(decision_json["baseline_verdict"].as_str(), Some("warn"));
    assert_eq!(decision_json["candidate_verdict"].as_str(), Some("warn"));
    assert_eq!(decision_json["selected_verdict"].as_str(), Some("warn"));
    let regressions = decision_json["regressions"]
        .as_array()
        .unwrap_or_else(|| panic!("rejection manifest missing regressions array:\n{decision}"));
    assert!(
        !regressions.is_empty(),
        "rejection manifest must record at least one guarded regression:\n{decision}"
    );
    for entry in regressions {
        let metric = entry["metric"]
            .as_str()
            .filter(|value| !value.is_empty())
            .unwrap_or_else(|| panic!("regression missing metric name:\n{decision}"));
        let preferred = entry["preferred"].as_str().unwrap_or_else(|| {
            panic!("regression {metric} missing preferred direction:\n{decision}")
        });
        let baseline = entry["baseline"]
            .as_f64()
            .filter(|value| value.is_finite())
            .unwrap_or_else(|| panic!("regression {metric} missing finite baseline:\n{decision}"));
        let candidate = entry["candidate"]
            .as_f64()
            .filter(|value| value.is_finite())
            .unwrap_or_else(|| panic!("regression {metric} missing finite candidate:\n{decision}"));
        let delta = entry["delta"]
            .as_f64()
            .filter(|value| value.is_finite())
            .unwrap_or_else(|| panic!("regression {metric} missing finite delta:\n{decision}"));
        match preferred {
            "lower" => assert!(
                delta > 0.0 && candidate > baseline,
                "regression {metric} preferred lower but did not increase:\n{decision}"
            ),
            "higher" => assert!(
                delta < 0.0 && candidate < baseline,
                "regression {metric} preferred higher but did not decrease:\n{decision}"
            ),
            other => panic!("unexpected preferred direction {other} for {metric}:\n{decision}"),
        }
    }

    let baseline_gridfile = json_string(&decision, "baseline_gridfile");
    let candidate_gridfile = json_string(&decision, "candidate_gridfile");
    let selected_gridfile = json_string(&decision, "selected_gridfile");
    assert_eq!(selected_gridfile, baseline_gridfile);
    assert_ne!(selected_gridfile, candidate_gridfile);
    let stdout = String::from_utf8_lossy(&output.stdout);
    let final_report = stdout
        .lines()
        .find_map(|line| line.strip_prefix("project_final_quality="))
        .expect("selected final admission report");
    let final_quality = fs::read_to_string(final_report).unwrap();
    assert_eq!(json_string(&final_quality, "mesh_name"), selected_gridfile);
    let delivery_path = stdout
        .lines()
        .find_map(|line| line.strip_prefix("project_delivery_report="))
        .unwrap();
    let delivery: serde_json::Value =
        serde_json::from_slice(&fs::read(delivery_path).unwrap()).unwrap();
    assert_eq!(delivery["gridfile"], selected_gridfile);
    assert_ne!(delivery["gridfile"], candidate_gridfile);
    assert_eq!(delivery["final_quality"]["report"], final_report);
    assert_eq!(
        stdout
            .lines()
            .find_map(|line| line.strip_prefix("project_final_gridfile=")),
        Some(selected_gridfile.as_str())
    );

    assert!(final_quality.contains("final_mesh_admission"));

    for path in [&baseline_gridfile, &candidate_gridfile, &selected_gridfile] {
        assert!(
            root.join(path).is_file(),
            "missing gridfile {}",
            root.join(path).display()
        );
    }

    let baseline_report = json_string(&decision, "baseline_quality_report");
    let candidate_report = json_string(&decision, "candidate_quality_report");
    let selected_report = json_string(&decision, "selected_quality_report");
    assert_eq!(selected_report, baseline_report);
    assert_ne!(selected_report, candidate_report);
    let baseline_quality = fs::read_to_string(root.join(&baseline_report)).unwrap();
    let candidate_quality = fs::read_to_string(root.join(&candidate_report)).unwrap();
    assert!(
        json_usize(&candidate_quality, "cell_count") > json_usize(&baseline_quality, "cell_count"),
        "the rejected candidate must be a genuinely refined engine output"
    );
    let guarded_shape_regressed = json_stat_max(&candidate_quality, "aspect_ratio")
        > json_stat_max(&baseline_quality, "aspect_ratio")
        || json_stat_max(&candidate_quality, "cell_edge_length_cv")
            > json_stat_max(&baseline_quality, "cell_edge_length_cv")
        || json_stat_max(&candidate_quality, "angle_deviation_deg")
            > json_stat_max(&baseline_quality, "angle_deviation_deg")
        || json_f64(&candidate_quality, "min_angle_deg")
            < json_f64(&baseline_quality, "min_angle_deg");
    assert!(
        guarded_shape_regressed,
        "a natural guarded-metric regression must explain the rejection"
    );
    assert_eq!(
        fs::read_to_string(root.join(selected_report)).unwrap(),
        baseline_quality,
        "the selected quality artifact must remain the baseline report"
    );

    let _ = fs::remove_dir_all(root);
}

#[test]
fn project_cli_repairs_a_global_uniform_baseline_from_any_working_directory() {
    let root = temp_root();
    fs::create_dir_all(&root).unwrap();
    let project_path = root.join("project.yaml");
    let quickstart = fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/projects/quickstart.yaml"),
    )
    .unwrap();
    let project = quickstart
        .replace("min_angle_deg: 25.0", "min_angle_deg: 120.0")
        .replace("on_violation: Warn", "on_violation: AutoRefine")
        .replace("expert: {}", "expert:\n  niter: 1\n  niter_refine: 1");
    fs::write(&project_path, project).unwrap();

    let output = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(env!("CARGO_MANIFEST_DIR"))
            .args(["--project", project_path.to_str().unwrap(), "--quiet"]),
    )
    .expect("run global uniform AutoRefine project");
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "stderr:\n{stderr}");
    assert!(
        stderr.contains("auto_refine quality=warn level=0")
            && stderr.contains("auto_refine applying 1 local quality targets at pass 1"),
        "pass-zero uniform baseline must produce a pass-one local repair:\n{stderr}"
    );
    let mut decisions = Vec::new();
    find_named(&root, "auto_refine_decision.json", &mut decisions);
    assert!(decisions.iter().any(|path| path
        .to_string_lossy()
        .contains("quality_auto_refine/pass_1")));

    let stdout = String::from_utf8_lossy(&output.stdout);
    let final_mesh = stdout
        .lines()
        .find_map(|line| line.strip_prefix("mpas_mesh_input="))
        .expect("selected base mesh with native widths must receive final MPAS delivery");
    assert!(Path::new(final_mesh).is_file());
    let _ = fs::remove_dir_all(root);
}

fn project_field<'a>(stdout: &'a str, prefix: &str) -> &'a str {
    stdout
        .lines()
        .find_map(|line| line.strip_prefix(prefix))
        .unwrap_or_else(|| panic!("missing {prefix}: {stdout}"))
}

fn scalar_attr_f64(path: &Path, name: &str) -> f64 {
    match netcdf::open(path)
        .unwrap()
        .attribute(name)
        .unwrap()
        .value()
        .unwrap()
    {
        netcdf::AttributeValue::Double(value) => value,
        other => panic!("{name} has unexpected value {other:?}"),
    }
}

fn scalar_attr_string(path: &Path, name: &str) -> String {
    match netcdf::open(path)
        .unwrap()
        .attribute(name)
        .unwrap()
        .value()
        .unwrap()
    {
        netcdf::AttributeValue::Str(value) => value,
        other => panic!("{name} has unexpected value {other:?}"),
    }
}

fn adaptive_region_project(
    backend: earthmesh_project::RefinementBackend,
) -> earthmesh_project::ProjectConfig {
    use earthmesh_project::{
        AdaptiveRefinementRecipe, DomainConfig, MeshCellKind, MeshDomainKind, MeshIntentPreset,
        MethodCAlgorithm, ModelFormat, ProjectConfig, RegionShape, ResolutionSpec,
        SpecifiedCircleRefinement, SpecifiedCircleRefinements, ViolationPolicy,
    };

    let mut project = ProjectConfig::scaffold(
        "adaptive_region_project",
        MeshIntentPreset::Custom,
        DomainConfig::Regional {
            shape: RegionShape::Bbox {
                w: -150.0,
                e: -60.0,
                s: -50.0,
                n: 50.0,
            },
            sea_ratio: None,
        },
        ResolutionSpec::Nxp(21),
    );
    project.target.kind = MeshDomainKind::Atmosphere;
    project.target.cell = MeshCellKind::Hex;
    project.target.model_format = ModelFormat::Mpas;
    project.refinement.enabled = true;
    project.refinement.threshold_enabled = false;
    project.refinement.max_passes = 1;
    project.refinement.backend = backend;
    project.refinement.method_c.algorithm = MethodCAlgorithm::Canonical;
    project.refinement.specified_circle =
        Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
            lon: 114.0,
            lat: 22.0,
            radius_km: 400.0,
        }));
    project.refinement.adaptive = Some(AdaptiveRefinementRecipe {
        enabled: true,
        max_level: 1,
        base_m: Some(400_000.0),
        coastline: false,
    });
    project.quality.on_violation = ViolationPolicy::Warn;
    project.expert.niter = Some(1);
    project.expert.niter_refine = Some(1);
    project.expert.openmp = Some(1);
    project
}

#[test]
fn project_adaptive_region_delivers_regional_mpas_with_parent_context() {
    for (label, backend) in [
        ("method_c", earthmesh_project::RefinementBackend::MethodC),
        ("red_green", earthmesh_project::RefinementBackend::RedGreen),
    ] {
        let root = temp_root();
        fs::create_dir_all(&root).unwrap();
        let project_path = root.join(format!("{label}.yaml"));
        fs::write(
            &project_path,
            adaptive_region_project(backend)
                .to_yaml()
                .expect("project yaml"),
        )
        .unwrap();

        let output = support::output(
            Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
                .current_dir(&root)
                .args([
                    "--project",
                    project_path.to_str().unwrap(),
                    "--max-tris",
                    "200000",
                    "--quiet",
                ]),
        )
        .unwrap_or_else(|error| panic!("run {label} Project CLI: {error}"));
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{label} stderr:\n{stderr}");
        let stdout = String::from_utf8_lossy(&output.stdout);
        assert!(
            stdout.find("project_final_quality=").unwrap()
                < stdout.find("mpas_mesh_input=").unwrap(),
            "{label} final admission must precede MPAS delivery:\n{stdout}"
        );
        let parent = Path::new(project_field(&stdout, "mpas_parent_gridfile="));
        let final_quality = Path::new(project_field(&stdout, "project_final_quality="));
        let mpas_path = Path::new(project_field(&stdout, "mpas_mesh_input="));
        assert!(
            parent.is_file(),
            "{label} parent missing: {}",
            parent.display()
        );
        assert!(
            final_quality.is_file(),
            "{label} final quality missing: {}",
            final_quality.display()
        );
        let selected_native = PathBuf::from(json_string(
            &fs::read_to_string(final_quality).unwrap(),
            "mesh_name",
        ));
        let selected_native = if selected_native.is_absolute() {
            selected_native
        } else {
            root.join(selected_native)
        };
        assert!(
            selected_native.is_file(),
            "{label} native missing: {}",
            selected_native.display()
        );
        assert!(
            mpas_path.is_file(),
            "{label} MPAS missing: {}",
            mpas_path.display()
        );
        assert!(Path::new(project_field(&stdout, "mpas_graph_info=")).is_file());

        for gridfile in [parent, selected_native.as_path()] {
            let context =
                earthmesh_cli::mpas_gridfile_context::read_mpas_gridfile_context(gridfile)
                    .unwrap()
                    .unwrap();
            assert_eq!(context.source, "adaptive_region_pass_w_demand_v1");
            assert_eq!(context.density_reference_width_km, 200.0);
            assert_eq!(context.base_nxp, 21);
        }

        assert_eq!(
            scalar_attr_string(mpas_path, "earthmesh_mpas_cellwidth_source"),
            "adaptive_region_pass_w_demand_v1"
        );
        assert_eq!(
            scalar_attr_f64(mpas_path, "earthmesh_mpas_density_reference_width_km"),
            200.0
        );
        let file = netcdf::open(mpas_path).unwrap();
        let density = file
            .variable("meshDensity")
            .unwrap()
            .get_values::<f64, _>(..)
            .unwrap();
        assert!(!density.is_empty(), "{label} density missing");
        assert!(
            density
                .iter()
                .all(|value| (*value - 1.0 / 16.0).abs() < 1.0e-12),
            "{label} regional crop should remove finest W samples: {density:?}"
        );
        assert_eq!(
            file.attribute("mesh_spec").unwrap().value().unwrap(),
            netcdf::AttributeValue::Str("1.0".into())
        );
        drop(file);
        let _ = fs::remove_dir_all(root);
    }
}

fn lepp_resolved_project() -> earthmesh_project::ProjectConfig {
    use earthmesh_project::{
        AdaptiveRefinementRecipe, DomainConfig, MeshCellKind, MeshDomainKind, MeshIntentPreset,
        MethodCAlgorithm, ModelFormat, ProjectConfig, RegionShape, ResolutionSpec,
        SpecifiedBboxRefinement, ViolationPolicy,
    };

    let mut project = ProjectConfig::scaffold(
        "lepp_resolved_project",
        MeshIntentPreset::Custom,
        DomainConfig::Regional {
            shape: RegionShape::Bbox {
                w: -150.0,
                e: -60.0,
                s: -50.0,
                n: 50.0,
            },
            sea_ratio: None,
        },
        ResolutionSpec::Nxp(6),
    );
    project.target.kind = MeshDomainKind::Atmosphere;
    project.target.cell = MeshCellKind::Hex;
    project.target.model_format = ModelFormat::Mpas;
    project.refinement.enabled = true;
    project.refinement.threshold_enabled = false;
    project.refinement.max_passes = 1;
    project.refinement.backend = earthmesh_project::RefinementBackend::MethodC;
    project.refinement.method_c.algorithm = MethodCAlgorithm::LeppDelaunay;
    project.refinement.method_c.max_cycles = 1;
    project.refinement.method_c.maximum_insertions_per_cycle = 2;
    project.refinement.method_c.maximum_neighbor_size_ratio = 10.0;
    project.refinement.specified_bbox = Some(SpecifiedBboxRefinement {
        w: -180.0,
        e: 180.0,
        s: -90.0,
        n: 90.0,
    });
    project.refinement.adaptive = Some(AdaptiveRefinementRecipe {
        enabled: true,
        max_level: 0,
        base_m: None,
        coastline: false,
    });
    project.quality.on_violation = ViolationPolicy::Warn;
    project.expert.niter = Some(1);
    project.expert.niter_refine = Some(1);
    project.expert.max_iter_spc = Some(1);
    project.expert.max_iter_cal = Some(0);
    project.expert.num_rc = Some(1);
    project.expert.spring_global_type = Some(1);
    project.expert.spring_regional_type = Some(0);
    project.expert.halo = Some(vec![4, 4, 3, 0, 0, 0, 0, 0, 0]);
    project.expert.max_transition_row = Some(vec![4, 4, 3, 0, 0, 0, 0, 0, 0]);
    project.expert.openmp = Some(1);
    project
}

#[test]
fn project_lepp_resolved_region_delivers_mpas_after_selected_admission() {
    let root = temp_root();
    fs::create_dir_all(&root).unwrap();
    let project_path = root.join("lepp_inserting.yaml");
    fs::write(
        &project_path,
        lepp_resolved_project().to_yaml().expect("project yaml"),
    )
    .unwrap();

    let output = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&root)
            .args([
                "--project",
                project_path.to_str().unwrap(),
                "--max-tris",
                "200000",
                "--quiet",
            ]),
    )
    .expect("run inserting LEPP Project CLI");
    let stderr = String::from_utf8_lossy(&output.stderr);
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(output.status.success(), "{stderr}\n{stdout}");
    let mesh = Path::new(project_field(&stdout, "mpas_mesh_input="));
    let graph = Path::new(project_field(&stdout, "mpas_graph_info="));
    assert!(mesh.is_file() && graph.is_file());

    let final_quality = Path::new(project_field(&stdout, "project_final_quality="));
    let quality: serde_json::Value =
        serde_json::from_slice(&fs::read(final_quality).unwrap()).unwrap();
    assert_eq!(quality["verdict"], "pass");
    assert_eq!(quality["topology"]["misoriented_shared_edge_count"], 0);

    let mut reports = Vec::new();
    find_named(&root, "method_c_lepp_report.json", &mut reports);
    let report_path = reports
        .first()
        .unwrap_or_else(|| panic!("missing method_c_lepp_report.json under {}", root.display()));
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(report_path).unwrap()).unwrap();
    assert_eq!(report["lepp_paths"]["committed"].as_u64(), Some(2));
    let reference_km = report["resolved_targets"]
        .as_array()
        .expect("resolved targets")
        .iter()
        .map(|target| target["resolved_target_edge_m"].as_f64().unwrap() / 1000.0)
        .fold(f64::INFINITY, f64::min);

    let selected = Path::new(
        report["output"]
            .as_str()
            .expect("LEPP report records selected native output"),
    );
    assert_eq!(quality["mesh_name"], report["output"]);
    assert!(
        selected.is_file(),
        "LEPP selected missing: {}",
        selected.display()
    );
    let context = earthmesh_cli::mpas_gridfile_context::read_mpas_gridfile_context(selected)
        .unwrap()
        .expect("LEPP selected must carry true resolved-demand context");
    assert_eq!(context.source, "lepp_resolved_region_w_demand_v1");
    assert_eq!(context.base_nxp, 6);
    assert!((context.density_reference_width_km - reference_km).abs() < 1.0e-9);
    assert_eq!(
        scalar_attr_string(mesh, "earthmesh_mpas_cellwidth_source"),
        context.source.as_str()
    );
    assert!(
        (scalar_attr_f64(mesh, "earthmesh_mpas_density_reference_width_km") - reference_km).abs()
            < 1.0e-9
    );
    let file = netcdf::open(mesh).unwrap();
    let degrees = file
        .variable("nEdgesOnCell")
        .unwrap()
        .get_values::<i32, _>(..)
        .unwrap();
    assert!(!degrees.is_empty() && degrees.iter().all(|n| (5..=7).contains(n)));
    drop(file);
    let _ = fs::remove_dir_all(root);
}
