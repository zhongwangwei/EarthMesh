use std::fs;
use std::io::Write;
use std::path::PathBuf;
use std::process::{Command, Stdio};
use std::sync::atomic::{AtomicU64, Ordering};

use earthmesh_project::{
    CertifiedMode, ModelFormat, MpasNetcdfFormat, ProjectConfig, RefinementBackend, ResolutionSpec,
    SpecifiedCircleRefinements,
};

static COUNTER: AtomicU64 = AtomicU64::new(0);

fn temp_dir(label: &str) -> PathBuf {
    let id = COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!(
        "earthmesh_cli_wizard_{label}_{}_{}",
        std::process::id(),
        id
    ));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).expect("create isolated temp dir");
    dir
}

fn run_cli_with_stdin(args: &[&str], cwd: &PathBuf, input: &str) -> std::process::Output {
    let mut child = Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
        .args(args)
        .current_dir(cwd)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn earthmesh_cli");
    if let Some(mut stdin) = child.stdin.take() {
        stdin
            .write_all(input.as_bytes())
            .expect("write wizard stdin");
    }
    child.wait_with_output().expect("wait for earthmesh_cli")
}

fn list_entries(dir: &PathBuf) -> Vec<String> {
    let mut names: Vec<String> = fs::read_dir(dir)
        .expect("read dir")
        .flatten()
        .map(|entry| entry.file_name().to_string_lossy().into_owned())
        .collect();
    names.sort();
    names
}

#[test]
fn no_args_non_tty_preserves_legacy_exit_2() {
    let cwd = temp_dir("no_args");
    let output = run_cli_with_stdin(&[], &cwd, "");
    assert_eq!(output.status.code(), Some(2));
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        stderr.contains("missing command or mkgrd namelist path"),
        "unexpected stderr: {stderr}"
    );
    assert!(list_entries(&cwd).is_empty());
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn wizard_exit_models_and_hydro_back_leave_cwd_untouched() {
    let cwd = temp_dir("menu_ro");
    // [5] models -> [6] hydro -> [0] back -> [0] exit
    let output = run_cli_with_stdin(&["wizard"], &cwd, "5\n6\n0\n0\n");
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8_lossy(&output.stdout);
    for expected in [
        "EarthMesh Guided CLI",
        "CoLM",
        "ICON",
        "MPAS",
        "FVCOM",
        "Hydro / Coast Submenu",
    ] {
        assert!(
            stdout.contains(expected),
            "expected '{expected}' in stdout:\n{stdout}"
        );
    }
    assert!(
        list_entries(&cwd).is_empty(),
        "read-only menu actions must not mutate cwd: {:?}",
        list_entries(&cwd)
    );
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn init_wizard_creates_valid_icon_cvsm_yaml_and_check_passes() {
    let cwd = temp_dir("init_icon");
    // Step 0: "" (Scratch)
    // Step 1: name, output
    // Step 2: 2 (ICON)
    // Step 3: 1 (Global)
    // Step 4: "" (Atmosphere; cell locked to Tri)
    // Step 6: 2 (Nxp), 32
    // Step 7: 1 (CVSM)
    // Step 7b: 2 (Conformal Stretch)
    // Step 7c: 1 (Circle), 113.5, 22.5, 800, n (no more circles)
    // Step 7d: n (no threshold layers)
    // Step 7e: 2 (max_passes)
    // Step 9: y (save)
    // Post-save: 1 (Exit)
    let input = [
        "",
        "icon_stretch_demo",
        "icon_stretch_demo.yaml",
        "2",
        "1",
        "",
        "2",
        "32",
        "1",
        "2",
        "1",
        "113.5",
        "22.5",
        "800",
        "n",
        "n",
        "2",
        "y",
        "1",
    ]
    .join("\n")
        + "\n";

    let output = run_cli_with_stdin(&["init"], &cwd, &input);
    assert!(
        output.status.success(),
        "stderr: {}\nstdout: {}",
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(&output.stdout)
    );
    assert_eq!(
        list_entries(&cwd),
        vec!["icon_stretch_demo.yaml".to_string()]
    );

    let yaml = fs::read_to_string(cwd.join("icon_stretch_demo.yaml")).expect("read yaml");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("valid ICON CVSM project YAML");
    assert_eq!(cfg.target.model_format, ModelFormat::Icon);
    assert_eq!(cfg.refinement.backend, RefinementBackend::Cvsm);
    assert_eq!(cfg.refinement.cvsm.allow_heptagons, Some(false));
    assert!(cfg.refinement.cvsm.allow_far_side_coarsening);
    assert_eq!(cfg.refinement.max_passes, 2);

    let check = run_cli_with_stdin(&["check", "icon_stretch_demo.yaml"], &cwd, "");
    assert!(
        check.status.success(),
        "check stderr: {}\nstdout: {}",
        String::from_utf8_lossy(&check.stderr),
        String::from_utf8_lossy(&check.stdout)
    );
    let check_out = String::from_utf8_lossy(&check.stdout);
    assert!(check_out.contains("validate() passed"), "{check_out}");
    assert!(check_out.contains("lower() passed"), "{check_out}");
    assert_eq!(
        list_entries(&cwd),
        vec!["icon_stretch_demo.yaml".to_string()],
        "check must not write run_manifest.json"
    );
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn init_wizard_creates_valid_mpas_cdf5_adaptive_cvsm_yaml() {
    let cwd = temp_dir("init_mpas");
    // Step 0: "" (Scratch)
    // Step 1: name, output
    // Step 2: 3 (MPAS)
    // Step 3: 1 (Global)
    // Step 4: "" (Atmosphere; cell locked to Hex)
    // Step 6: 1 (ApproxKm), 120
    // Step 7: 1 (CVSM)
    // Step 7b: 4 (Adaptive SCVT)
    // Step 7c: 2 (Bbox), 105, 122, 18, 30
    // Step 7d: n (no threshold layers)
    // Step 7e: 3 (max_passes)
    // Step 8: 1 (cdf5)
    // Step 9: y (save)
    // Post-save: 1 (Exit)
    let input = [
        "",
        "mpas_cdf5_demo",
        "mpas_cdf5_demo.yaml",
        "3",
        "1",
        "",
        "1",
        "120",
        "1",
        "4",
        "2",
        "105",
        "122",
        "18",
        "30",
        "n",
        "3",
        "1",
        "y",
        "1",
    ]
    .join("\n")
        + "\n";

    let output = run_cli_with_stdin(&["init"], &cwd, &input);
    assert!(
        output.status.success(),
        "stderr: {}\nstdout: {}",
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(&output.stdout)
    );
    let yaml = fs::read_to_string(cwd.join("mpas_cdf5_demo.yaml")).expect("read yaml");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("valid MPAS CDF-5 CVSM project YAML");
    assert_eq!(cfg.target.model_format, ModelFormat::Mpas);
    assert_eq!(
        cfg.delivery.mpas_netcdf_format,
        Some(MpasNetcdfFormat::Cdf5)
    );
    assert_eq!(cfg.refinement.backend, RefinementBackend::Cvsm);
    assert_eq!(cfg.refinement.cvsm.allow_heptagons, Some(true));
    assert!(!cfg.refinement.cvsm.allow_far_side_coarsening);
    assert!(cfg.refinement.specified_bbox.is_some());
    assert_eq!(cfg.refinement.max_passes, 3);
    assert_eq!(list_entries(&cwd), vec!["mpas_cdf5_demo.yaml".to_string()]);
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn init_wizard_back_navigation_preserves_state_and_bad_input_does_not_overwrite_default() {
    let cwd = temp_dir("init_back");
    let input = [
        "", // Step 0: Scratch
        "back_demo",
        "back_demo.yaml",
        "99",         // invalid choice: must NOT overwrite default (Mpas)
        "b",          // back to Step 1
        "",           // keep back_demo
        "",           // keep back_demo.yaml
        "",           // keep default Mpas
        "",           // keep default Global
        "",           // keep default Atmosphere
        "",           // keep default ApproxKm
        "notanumber", // invalid float: must NOT overwrite default (240.0)
        "",           // keep default 240.0
        "",           // keep default CVSM
        "1",          // Uniform optimized sphere (skips 7c/7d/7e)
        "1",          // cdf5
        "y",          // save
        "1",          // Exit
    ]
    .join("\n")
        + "\n";

    let output = run_cli_with_stdin(&["init"], &cwd, &input);
    assert!(
        output.status.success(),
        "stderr: {}\nstdout: {}",
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(&output.stdout)
    );
    let yaml = fs::read_to_string(cwd.join("back_demo.yaml")).expect("read yaml");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("valid yaml after backtrack");
    assert_eq!(cfg.metadata.name, "back_demo");
    assert_eq!(cfg.target.model_format, ModelFormat::Mpas);
    assert_eq!(cfg.target.resolution, ResolutionSpec::ApproxKm(240.0));
    assert!(cfg.refinement.cvsm.uniform_only);
    assert_eq!(list_entries(&cwd), vec!["back_demo.yaml".to_string()]);
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn init_wizard_multi_circle_and_multi_threshold_cvsm_yaml_validates_and_lowers() {
    let cwd = temp_dir("init_multi");
    let input = [
        "", // Step 0: Scratch
        "multi_cvsm_demo",
        "multi_cvsm_demo.yaml",
        "3", // MPAS
        "1", // Global
        "",  // Atmosphere (Hex locked)
        "1", // ApproxKm
        "120",
        "1", // CVSM
        "4", // Adaptive SCVT
        "1", // Focus: Circle(s)
        "113.5",
        "22.5",
        "600",
        "y", // Add another circle
        "120.0",
        "31.0",
        "500",
        "n", // Done adding circles
        "y", // Configure threshold / hydro
        "1", // Add continuous layer
        "1", // LAI
        "input/lai.nc",
        "2", // Mean only
        "1.5",
        "1", // Add continuous layer
        "2", // Slope -> slope_avg
        "input/slope_avg.nc",
        "3", // Std only
        "3.0",
        "2", // Configure LandType criteria
        "input/landtype_usgs_update.nc",
        "y", // Enable landcover
        "10",
        "y", // Enable sea_ratio
        "0.08",
        "",  // Done with threshold layers
        "3", // max_passes
        "1", // cdf5
        "y", // Save
        "1", // Exit
    ]
    .join("\n")
        + "\n";

    let output = run_cli_with_stdin(&["init"], &cwd, &input);
    assert!(
        output.status.success(),
        "stderr: {}\nstdout: {}",
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(&output.stdout)
    );
    let yaml = fs::read_to_string(cwd.join("multi_cvsm_demo.yaml")).expect("read yaml");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("valid multi-circle/threshold YAML");
    cfg.validate().expect("validate()");
    let _ = cfg.lower();

    match &cfg.refinement.specified_circle {
        Some(SpecifiedCircleRefinements::Many(circles)) => assert_eq!(circles.len(), 2),
        other => panic!("expected 2 circles, got {other:?}"),
    }
    assert!(cfg.refinement.threshold_enabled);
    assert_eq!(cfg.refinement.max_passes, 3);
    assert_eq!(
        cfg.delivery.mpas_netcdf_format,
        Some(MpasNetcdfFormat::Cdf5)
    );
    let crit_ids: Vec<(&str, bool)> = cfg
        .refinement
        .threshold_criteria
        .iter()
        .map(|c| (c.id.as_str(), c.enabled))
        .collect();
    assert!(crit_ids.contains(&("lai_mean", true)), "{crit_ids:?}");
    assert!(crit_ids.contains(&("lai_std", false)), "{crit_ids:?}");
    assert!(
        crit_ids.contains(&("slope_avg_mean", false)),
        "{crit_ids:?}"
    );
    assert!(crit_ids.contains(&("slope_avg_std", true)), "{crit_ids:?}");
    assert!(crit_ids.contains(&("landcover", true)), "{crit_ids:?}");
    assert!(crit_ids.contains(&("sea_ratio", true)), "{crit_ids:?}");

    let check = run_cli_with_stdin(&["check", "multi_cvsm_demo.yaml"], &cwd, "");
    assert!(
        check.status.success(),
        "check stderr: {}\nstdout: {}",
        String::from_utf8_lossy(&check.stderr),
        String::from_utf8_lossy(&check.stdout)
    );
    assert_eq!(list_entries(&cwd), vec!["multi_cvsm_demo.yaml".to_string()]);
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn init_wizard_regional_merit_hydro_threshold_only_validates() {
    let cwd = temp_dir("init_hydro");
    let input = [
        "", // Step 0: Scratch
        "hydro_cvsm_demo",
        "hydro_cvsm_demo.yaml",
        "1", // CoLM
        "2", // Regional
        "1", // Bbox
        "100",
        "125",
        "15",
        "35",
        "n", // No sea_ratio override
        "",  // Default Land for CoLM
        "1", // Hex
        "",  // Default LandType path
        "1", // ApproxKm
        "60",
        "1",                 // CVSM
        "4",                 // Adaptive SCVT
        "3",                 // Focus: None (threshold/hydro only)
        "y",                 // Configure threshold / hydro
        "3",                 // Configure MERIT-Hydro
        "input/MERIT_Hydro", // merit_root
        "",                  // no cama_root
        "250",               // river_width_threshold_m
        "",                  // default upstream area
        "30",                // coast_buffer_km
        "",                  // Done with threshold layers
        "2",                 // max_passes
        "24",                // CoLM pixels_per_degree
        "y",                 // Save
        "1",                 // Exit
    ]
    .join("\n")
        + "\n";

    let output = run_cli_with_stdin(&["init"], &cwd, &input);
    assert!(
        output.status.success(),
        "stderr: {}\nstdout: {}",
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(&output.stdout)
    );
    let yaml = fs::read_to_string(cwd.join("hydro_cvsm_demo.yaml")).expect("read yaml");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("valid regional hydro CVSM YAML");
    assert_eq!(cfg.target.model_format, ModelFormat::CoLM);
    assert!(cfg.refinement.specified_circle.is_none());
    assert!(cfg.refinement.specified_bbox.is_none());
    assert!(cfg.hydro_coast.is_some());
    let plan = cfg
        .hydro_execution_plan()
        .expect("hydro_execution_plan")
        .expect("Some(plan)");
    assert_eq!(plan.river_width_threshold_m, 250.0);
    assert_eq!(plan.coast_buffer_km, 30.0);

    let check = run_cli_with_stdin(&["check", "hydro_cvsm_demo.yaml"], &cwd, "");
    assert!(
        check.status.success(),
        "check stderr: {}\nstdout: {}",
        String::from_utf8_lossy(&check.stderr),
        String::from_utf8_lossy(&check.stdout)
    );
    assert_eq!(list_entries(&cwd), vec!["hydro_cvsm_demo.yaml".to_string()]);
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn init_wizard_clone_existing_yaml_preserves_circle_chain_and_expert_overrides() {
    let cwd = temp_dir("init_clone");
    let src =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/projects/circle_chain.yaml");
    let src_bytes = fs::read(&src).expect("read source circle_chain.yaml");
    let src_str = src.display().to_string();

    let input = [
        "",  // Step 1: keep circle_chain_example_copy
        "",  // Step 1: keep circle_chain_example_copy.yaml
        "",  // Step 2: keep MPAS
        "",  // Step 3: keep Regional
        "",  // Step 3b: keep Bbox
        "",  // w
        "",  // e
        "",  // s
        "",  // n
        "",  // keep sea_ratio choice
        "",  // Step 4: keep Atmosphere (Hex locked)
        "",  // Step 6: keep Nxp
        "",  // keep 40
        "1", // Step 7: switch to CVSM
        "4", // Step 7b: Adaptive SCVT
        "",  // Step 7c: keep Circle(s)
        "",  // Step 7c: keep existing 3 circles
        "",  // Step 7d: keep threshold_enabled = false
        "",  // Step 7e: keep max_passes = 1
        "1", // Step 8: cdf5
        "y", // Step 9: Save
        "1", // Post-save: Exit
    ]
    .join("\n")
        + "\n";

    let output = run_cli_with_stdin(&["init", "--from", &src_str], &cwd, &input);
    assert!(
        output.status.success(),
        "stderr: {}\nstdout: {}",
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(&output.stdout)
    );
    assert_eq!(
        list_entries(&cwd),
        vec!["circle_chain_example_copy.yaml".to_string()],
        "cloning must not write run_manifest.json"
    );
    assert_eq!(
        fs::read(&src).unwrap(),
        src_bytes,
        "source YAML must stay untouched"
    );

    let yaml = fs::read_to_string(cwd.join("circle_chain_example_copy.yaml")).expect("read copy");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("valid cloned YAML");
    assert_eq!(cfg.metadata.name, "circle_chain_example_copy");
    assert_eq!(cfg.refinement.backend, RefinementBackend::Cvsm);
    assert_eq!(cfg.expert.niter, Some(1));
    assert_eq!(cfg.expert.niter_refine, Some(1));
    match &cfg.refinement.specified_circle {
        Some(SpecifiedCircleRefinements::Many(circles)) => assert_eq!(circles.len(), 3),
        other => panic!("expected 3 cloned circles, got {other:?}"),
    }
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn run_wizard_dry_run_back_stays_dry_run_and_writes_no_files() {
    let cwd = temp_dir("run_dry");
    let src =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/projects/quickstart.yaml");
    let dst = cwd.join("quickstart.yaml");
    fs::copy(&src, &dst).expect("copy quickstart.yaml");

    // Step 1: Enter (default Dry-run)
    // Step 2: b (back to Step 1)
    // Step 1: Enter (must STILL be Dry-run!)
    // Step 2: Enter (Keep project setting)
    // Step 4: y (preview lowered namelist)
    let input = "\nb\n\n\ny\n";
    let output = run_cli_with_stdin(&["run", "quickstart.yaml"], &cwd, input);
    assert!(
        output.status.success(),
        "stderr: {}\nstdout: {}",
        String::from_utf8_lossy(&output.stderr),
        String::from_utf8_lossy(&output.stdout)
    );
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        stdout.contains("Lowered Namelist Preview (dry-run)"),
        "{stdout}"
    );
    assert!(
        stdout.contains("Dry-run completed; zero files were written."),
        "{stdout}"
    );
    assert_eq!(
        list_entries(&cwd),
        vec!["quickstart.yaml".to_string()],
        "dry-run must not write run_manifest.json or any mesh file"
    );
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn models_command_lists_all_six_model_specs_without_mutating_cwd() {
    let cwd = temp_dir("models");
    let output = run_cli_with_stdin(&["models"], &cwd, "");
    assert!(
        output.status.success(),
        "stderr: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    let stdout = String::from_utf8_lossy(&output.stdout);
    for expected in [
        "CoLM",
        "ICON",
        "MPAS",
        "MPAS-Ocean",
        "MPAS-Simple",
        "FVCOM",
        "HarmonicDualOrthogonal",
        "PoleAligned",
    ] {
        assert!(
            stdout.contains(expected),
            "missing '{expected}' in:\n{stdout}"
        );
    }
    assert!(list_entries(&cwd).is_empty());
    let _ = fs::remove_dir_all(cwd);
}

const ICON_STRETCH: &str = "schema_version: 3.0.0
metadata: {name: icon}
domain: Global
target: {kind: Atmosphere, cell: Tri, resolution: !Nxp 32, model_format: Icon}
refinement:
  enabled: true
  backend: Cvsm
  max_passes: 2
  specified_circle: {lon: 113.5, lat: 22.5, radius_km: 800}
  cvsm: {allow_far_side_coarsening: true}
";

fn clone_with_defaults(cwd: &PathBuf, source: &str, dest: &str) -> ProjectConfig {
    clone_with_input(
        cwd,
        &["init", "--from", source],
        dest,
        &format!("\n{dest}\n"),
    )
}

fn clone_with_input(cwd: &PathBuf, args: &[&str], dest: &str, answers: &str) -> ProjectConfig {
    let output = run_cli_with_stdin(args, cwd, &format!("{answers}{}", "\n".repeat(32)));
    assert!(
        output.status.success() && cwd.join(dest).is_file(),
        "stdout: {}\nstderr: {}",
        String::from_utf8_lossy(&output.stdout),
        String::from_utf8_lossy(&output.stderr)
    );
    ProjectConfig::from_yaml(&fs::read_to_string(cwd.join(dest)).unwrap()).unwrap()
}

#[test]
fn clone_preserves_disabled_refinement_and_its_dormant_sources() {
    let cwd = temp_dir("clone_disabled");
    let source = "schema_version: 3.0.0
metadata: {name: disabled}
domain: Global
target: {kind: Atmosphere, cell: Hex, resolution: !Nxp 16, model_format: Mpas}
data_layers:
  - {id: saved_sst, role: !Threshold Sst, path: demo.nc, enabled: true}
refinement:
  enabled: false
  max_passes: 0
  threshold_enabled: true
  specified_circle: {lon: 114, lat: 22, radius_km: 600}
";
    fs::write(cwd.join("source.yaml"), source).unwrap();
    let original = ProjectConfig::from_yaml(source).unwrap();
    let copy = clone_with_defaults(&cwd, "source.yaml", "copy.yaml");
    assert_eq!(copy.refinement, original.refinement);
    assert_eq!(copy.data_layers, original.data_layers);
    assert!(!copy.try_lower().unwrap().mkgrd.refine);
    fs::remove_dir_all(cwd).unwrap();
}

#[test]
fn clone_preserves_refinement_routes_and_threshold_window() {
    let cwd = temp_dir("clone_routes");
    for backend in ["RedGreen", "Stretch", "MethodC", "IconNest"] {
        let (cell, model) = if backend == "IconNest" {
            ("Tri", "Icon")
        } else {
            ("Hex", "Mpas")
        };
        for route in [
            "hfield: {g: 0.1, max_level: 3, base_m: 120000, nlon: 720, nlat: 360}",
            "adaptive: {max_level: 2, base_m: 145000}",
        ] {
            let source = format!(
                "schema_version: 3.0.0
metadata: {{name: source}}
domain: Global
target: {{kind: Atmosphere, cell: {cell}, resolution: !Nxp 32, model_format: {model}}}
refinement:
  enabled: true
  backend: {backend}
  max_passes: 3
  specified_circle: {{lon: 113.5, lat: 22.5, radius_km: 800}}
  threshold_region: !Bbox {{w: 100, e: 120, s: 20, n: 40}}
  {route}
"
            );
            fs::write(cwd.join("source.yaml"), &source).unwrap();
            let original = ProjectConfig::from_yaml(&source).unwrap();
            let copy = clone_with_defaults(&cwd, "source.yaml", "copy.yaml");
            assert_eq!(copy.refinement, original.refinement);
            let before = original.try_lower().unwrap();
            let after = copy.try_lower().unwrap();
            assert_eq!(after.hfield, before.hfield);
            assert_eq!(after.adaptive, before.adaptive);
            fs::remove_file(cwd.join("copy.yaml")).unwrap();
        }
    }
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn clone_preserves_valid_global_cmrc_modes() {
    let cwd = temp_dir("clone_cmrc");
    let mut project = ProjectConfig::from_yaml(ICON_STRETCH).unwrap();
    project.refinement.backend = RefinementBackend::Certified;
    for (model, mode) in [
        (ModelFormat::Icon, CertifiedMode::SafeMotherOnly),
        (ModelFormat::Mpas, CertifiedMode::StretchedMother),
        (ModelFormat::Mpas, CertifiedMode::EquidistributedMother),
    ] {
        project.target.model_format = model;
        project.target.cell = model.spec().required_cell.unwrap();
        project.refinement.certified.mode = mode;
        project.validate().unwrap();
        fs::write(cwd.join("base.yaml"), project.to_yaml().unwrap()).unwrap();
        let copy = clone_with_defaults(&cwd, "base.yaml", &format!("{mode:?}.yaml"));
        assert_eq!(copy.refinement.backend, RefinementBackend::Certified);
        assert_eq!(copy.try_lower().unwrap().certified.mode, mode);
    }
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn clone_preserves_auto_heptagons_and_icon_stretch() {
    let cwd = temp_dir("clone_icon");
    fs::write(cwd.join("icon.yaml"), ICON_STRETCH).unwrap();
    let copy = clone_with_defaults(&cwd, "icon.yaml", "copy.yaml");
    let cvsm = copy.try_lower().unwrap().cvsm;
    assert_eq!(cvsm.allow_heptagons, None);
    assert!(cvsm.allow_far_side_coarsening);
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn clone_preserves_explicit_default_and_inherited_threshold_axes() {
    let cwd = temp_dir("clone_lai");
    let source = "schema_version: 3.0.0
metadata: {name: lai}
domain: Global
target: {kind: Atmosphere, cell: Hex, resolution: !Nxp 32, model_format: Mpas}
data_layers:
  - {id: lai, role: !Threshold Lai, path: lai.nc, enabled: true, threshold_value: 99}
refinement:
  enabled: true
  backend: Cvsm
  max_passes: 2
  threshold_enabled: true
  threshold_criteria: [{id: lai_mean, enabled: true, value: null}]
";
    fs::write(cwd.join("lai.yaml"), source).unwrap();
    let copy = clone_with_defaults(&cwd, "lai.yaml", "copy.yaml");
    let original = ProjectConfig::from_yaml(source)
        .unwrap()
        .try_lower()
        .unwrap();
    assert_eq!(&original.refine.th_onelayer_lnd[..2], &[1.0, 99.0]);
    assert_eq!(
        copy.try_lower().unwrap().refine.th_onelayer_lnd,
        original.refine.th_onelayer_lnd
    );
    let _ = fs::remove_dir_all(cwd);
}

const COUPLED: &str = "schema_version: 3.0.0
metadata: {name: coupled}
domain: Global
target: {kind: Coupled, cell: Hex, resolution: !Nxp 16, model_format: CoLM}
data_layers:
  - {id: landtype, role: LandType, path: land.nc, enabled: true}
coupling: {identify_river_mouth: true, cama_root: cama}
";

#[test]
fn clone_rebases_river_mouth_directory_and_check_reports_if_missing() {
    let cwd = temp_dir("clone_coupled");
    fs::create_dir_all(cwd.join("source/cama")).unwrap();
    fs::write(cwd.join("source/land.nc"), []).unwrap();
    fs::write(cwd.join("source/base.yaml"), COUPLED).unwrap();
    let copy = clone_with_defaults(&cwd, "source/base.yaml", "dest/copy.yaml");
    assert_eq!(copy.data_layers[0].path, "../source/land.nc");
    assert_eq!(
        copy.coupling.unwrap().cama_root.as_deref(),
        Some("../source/cama")
    );
    let check = || {
        let out = run_cli_with_stdin(&["check", "dest/copy.yaml"], &cwd, "");
        assert!(out.status.success());
        String::from_utf8(out.stdout).unwrap()
    };
    assert!(check().contains("All enabled referenced files exist."));
    fs::remove_dir(cwd.join("source/cama")).unwrap();
    let missing = check();
    assert!(missing.contains("coupling cama_root missing"), "{missing}");
    assert!(!missing.contains("All enabled referenced files exist."));
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn clone_distinguishes_edited_and_inherited_paths_with_the_same_name() {
    let cwd = temp_dir("clone_edited_path");
    fs::create_dir_all(cwd.join("source/cama")).unwrap();
    fs::write(cwd.join("source/base.yaml"), COUPLED).unwrap();
    fs::write(cwd.join("source/land.nc"), b"original").unwrap();
    fs::write(cwd.join("land.nc"), b"replacement").unwrap();
    // Keep model, domain, kind and cell, then enter a path relative to the working directory.
    let copy = clone_with_input(
        &cwd,
        &["init", "--from", "source/base.yaml"],
        "dest/copy.yaml",
        "\ndest/copy.yaml\n\n\n\n\nland.nc\n",
    );
    assert_eq!(copy.data_layers[0].path, "../land.nc");
    assert_eq!(
        copy.coupling.unwrap().cama_root.as_deref(),
        Some("../source/cama")
    );
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn interactive_clone_uses_working_directory_for_new_landtype_default() {
    let cwd = temp_dir("clone_default_path");
    fs::create_dir_all(cwd.join("source")).unwrap();
    fs::write(
        cwd.join("source/base.yaml"),
        "schema_version: 3.0.0
metadata: {name: test}
domain: Global
target: {kind: Atmosphere, cell: Hex, resolution: !Nxp 16, model_format: CoLM}
",
    )
    .unwrap();
    // Clone interactively, change Atmosphere to Land and accept the new LandType path.
    let copy = clone_with_input(
        &cwd,
        &["init"],
        "dest/copy.yaml",
        "3\nsource/base.yaml\n\ndest/copy.yaml\n\n\n3\n",
    );
    assert_eq!(copy.data_layers[0].path, "../input/landtype_usgs_update.nc");
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn clone_preserves_optional_colm_delivery() {
    let cwd = temp_dir("clone_colm");
    fs::write(cwd.join("base.yaml"), COUPLED).unwrap();
    let copy = clone_with_defaults(&cwd, "base.yaml", "copy.yaml");
    assert!(copy.delivery.colm_mesh.is_none());
    let enabled = format!("{COUPLED}delivery: {{colm_mesh: {{pixels_per_degree: 480}}}}\n");
    fs::write(cwd.join("enabled.yaml"), enabled).unwrap();
    let copy = clone_with_defaults(&cwd, "enabled.yaml", "active.yaml");
    assert_eq!(copy.delivery.colm_mesh.unwrap().pixels_per_degree, 480);
    let _ = fs::remove_dir_all(cwd);
}

#[test]
fn run_clears_mpas_format_when_switching_projects() {
    let cwd = temp_dir("run_switch");
    let src =
        PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/projects/quickstart.yaml");
    fs::copy(src, cwd.join("a.yaml")).unwrap();
    fs::write(cwd.join("b.yaml"), ICON_STRETCH).unwrap();
    // Set CDF-5 for MPAS, return to the picker, then select ICON.
    let output = run_cli_with_stdin(&["run"], &cwd, "1\n1\n2\nb\nb\nb\nb.yaml\n1\ny\n");
    let stdout = String::from_utf8_lossy(&output.stdout);
    assert!(
        output.status.success(),
        "{stdout}\n{}",
        String::from_utf8_lossy(&output.stderr)
    );
    let last_summary = stdout.rsplit_once("Run Summary").unwrap().1;
    assert!(last_summary.contains("Dry-run completed"), "{last_summary}");
    assert!(!last_summary.contains("mpas_format"), "{last_summary}");
    let _ = fs::remove_dir_all(cwd);
}
