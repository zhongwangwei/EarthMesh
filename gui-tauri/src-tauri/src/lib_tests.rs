use super::*;
use earthmesh_project::{
    default_mask_sea_ratio, CloseBoundaryMode, CloseMaskFormat, CoupledMeshConfig, DomainConfig,
    HydroCoastConfig, MeshDomainKind, MeshIntentPreset, ModelFormat, ProjectConfig,
    ProjectDataLayer, ProjectLayerRole, RegionShape, ResolutionSpec, SpecifiedCloseRefinement,
    ThresholdCriterionConfig, ThresholdField, ViolationPolicy, DEFAULT_MIN_ANGLE_DEG,
    INTENT_PRESETS, METHOD_C_MAX_AUTO_REFINE_LEVEL, METHOD_C_MIN_BASE_NXP,
};
use std::{
    env, fs, io,
    path::{Path, PathBuf},
    process::{self, Child, Command, Stdio},
    sync::{Arc, Mutex},
    thread,
    time::{Duration, Instant},
};

static RUN_STATE_TEST_LOCK: Mutex<()> = Mutex::new(());

/// A real child that stays alive until the test kills and reaps it. The run-state
/// tests use a genuine `Child` instead of a fake PID so the kill path is
/// exercised against an owned handle (audit A19: signal identity, never a PID).
fn spawn_test_sleeper() -> Child {
    #[cfg(unix)]
    let mut command = {
        let mut command = Command::new("sh");
        command.arg("-c").arg("exec sleep 60");
        command
    };
    #[cfg(windows)]
    let mut command = {
        let mut command = Command::new("cmd");
        command.arg("/C").arg("ping -n 60 127.0.0.1 >NUL");
        command
    };
    command
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn synthetic sleeper")
}

/// Kill and reap a test child that was not released through `RUN_STATE`.
fn reap_test_child(child: &Arc<Mutex<Child>>) -> process::ExitStatus {
    let mut child = child.lock().expect("lock test child");
    let _ = child.kill();
    child.wait().expect("reap test child")
}

#[test]
fn gui_run_state_rejects_overlap_and_ignores_stale_pid_cleanup() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    let first = mesh_process::begin_run().expect("reserve first run");
    let first_id = first.id();
    assert!(mesh_process::begin_run()
        .unwrap_err()
        .contains("already starting"));
    let first_child = Arc::new(Mutex::new(spawn_test_sleeper()));
    let first_pid = first_child.lock().expect("lock first child").id();
    mesh_process::record_running_child(first_id, Arc::clone(&first_child))
        .expect("record first child");
    assert!(mesh_process::begin_run()
        .unwrap_err()
        .contains(&format!("PID {first_pid}")));
    let rejected_child = Arc::new(Mutex::new(spawn_test_sleeper()));
    assert!(
        mesh_process::record_running_child(first_id, Arc::clone(&rejected_child))
            .unwrap_err()
            .contains(&format!("PID {first_pid}"))
    );
    mesh_process::clear_running_child(first_id, first_pid.wrapping_add(1));
    assert_eq!(mesh_process::running_child_pid(), Some(first_pid));
    mesh_process::clear_running_child(first_id, first_pid);
    drop(first);

    let second = mesh_process::begin_run().expect("reserve second run");
    let second_id = second.id();
    let second_child = Arc::new(Mutex::new(spawn_test_sleeper()));
    let second_pid = second_child.lock().expect("lock second child").id();
    mesh_process::record_running_child(second_id, Arc::clone(&second_child))
        .expect("record second child");
    mesh_process::clear_running_child(first_id, first_pid);
    assert_eq!(mesh_process::running_child_pid(), Some(second_pid));
    mesh_process::clear_running_child(second_id, second_pid);
    drop(second);
    assert_eq!(mesh_process::running_child_pid(), None);
    reap_test_child(&first_child);
    reap_test_child(&rejected_child);
    reap_test_child(&second_child);
}

#[test]
fn gui_cancel_before_spawn_rejects_late_child_and_releases_run() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    let run = mesh_process::begin_run().expect("reserve run");
    assert!(mesh_process::kill_run().expect("cancel pending run"));
    let child = Arc::new(Mutex::new(spawn_test_sleeper()));
    assert!(
        mesh_process::record_running_child(run.id(), Arc::clone(&child))
            .unwrap_err()
            .contains("cancelled")
    );
    reap_test_child(&child);
    drop(run);
    let next = mesh_process::begin_run().expect("start after cancellation");
    drop(next);
}

#[test]
fn exit_stop_is_a_noop_when_no_mesh_run_is_active() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    // Quitting Studio with nothing running must be harmless: the exit handler is
    // best-effort and must report "nothing to stop" without panicking.
    assert!(!mesh_process::stop_running_child_on_exit());
    assert_eq!(mesh_process::running_child_pid(), None);
    // `ExitRequested` and `Exit` both call the stop; the second event must be an
    // equally silent no-op.
    assert!(!mesh_process::stop_running_child_on_exit());
}

#[test]
fn exit_stop_cancels_a_run_that_has_not_spawned_its_child() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    let run = mesh_process::begin_run().expect("reserve run");
    assert!(mesh_process::stop_running_child_on_exit());
    // The child must not be allowed to start after the exit stop cancelled the run.
    let child = Arc::new(Mutex::new(spawn_test_sleeper()));
    assert!(
        mesh_process::record_running_child(run.id(), Arc::clone(&child))
            .unwrap_err()
            .contains("cancelled")
    );
    reap_test_child(&child);
    drop(run);
    // The cancelled run released its slot, so a later exit event is a no-op.
    assert!(!mesh_process::stop_running_child_on_exit());
}

#[test]
fn kill_run_terminates_a_live_engine_child() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    let run = mesh_process::begin_run().expect("reserve run");
    let child = Arc::new(Mutex::new(spawn_test_sleeper()));
    let pid = child.lock().expect("lock child").id();
    mesh_process::record_running_child(run.id(), Arc::clone(&child)).expect("record child");
    assert!(mesh_process::kill_run().expect("kill a live run"));
    // The owner reaps through the same handle the wait loop uses.
    assert!(
        !reap_test_child(&child).success(),
        "a killed child must not report a successful exit"
    );
    mesh_process::clear_running_child(run.id(), pid);
    drop(run);
    assert_eq!(mesh_process::running_child_pid(), None);
    assert!(!mesh_process::kill_run().expect("no run after release"));
}

#[test]
fn kill_run_after_capture_finishes_is_a_clean_noop() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    let run = mesh_process::begin_run().expect("reserve run");
    let child = spawn_test_sidecar("done", "", 0);
    let (ok, code, _) = mesh_runner::capture_mesh_child_with_logger(child, run.id(), |_| {})
        .expect("capture finished sidecar");
    assert!(ok);
    assert_eq!(code, Some(0));
    // The wait loop deregistered the reaped child, so the slot holds no handle.
    assert_eq!(mesh_process::running_child_pid(), None);
    drop(run);
    // With the run released there is nothing left for Stop/exit to cancel.
    assert!(!mesh_process::kill_run().expect("no run to cancel"));
}

#[test]
fn gui_run_directories_are_unique_even_under_an_explicit_output_base() {
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_unique_runs_{}_{}",
        process::id(),
        nonce
    ));
    let output_base = root.join("chosen-output");
    let cfg = circle_project("same project");
    let chosen = output_base.to_string_lossy().into_owned();

    let first = mesh_runner::project_run_dir(&cfg, Some(chosen.clone())).expect("first run dir");
    let second = mesh_runner::project_run_dir(&cfg, Some(chosen)).expect("second run dir");

    assert_ne!(first, second);
    let canonical_base = fs::canonicalize(&output_base).unwrap();
    assert!(first.starts_with(&canonical_base));
    assert!(second.starts_with(&canonical_base));
    assert!(first.is_dir() && second.is_dir());
    let _ = fs::remove_dir_all(root);
}

#[test]
fn staged_engine_paths_are_process_specific_and_published_from_a_temp_copy() {
    let first_source = Path::new("/tmp/earthmesh-engine-one");
    let second_source = Path::new("/tmp/earthmesh-engine-two");
    assert_ne!(
        engine::staged_engine_path(first_source, 101),
        engine::staged_engine_path(first_source, 202)
    );
    assert_ne!(
        engine::staged_engine_path(first_source, 101),
        engine::staged_engine_path(second_source, 101),
        "different source binaries must never share a staged cache path"
    );
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_engine_stage_{}_{}",
        process::id(),
        nonce
    ));
    fs::create_dir_all(&root).unwrap();
    let source = root.join("source-engine");
    let destination = root.join("staged-engine");
    fs::write(&source, b"new-engine").unwrap();
    fs::write(&destination, b"old-engine").unwrap();

    engine::stage_engine_copy(&source, &destination).expect("publish engine copy");

    assert_eq!(fs::read(&destination).unwrap(), b"new-engine");
    assert!(fs::read_dir(&root).unwrap().all(|entry| {
        !entry
            .unwrap()
            .file_name()
            .to_string_lossy()
            .contains(".tmp-")
    }));
    let _ = fs::remove_dir_all(root);
}

#[cfg(unix)]
#[test]
fn engine_discovery_rejects_silent_zero_exit_stubs() {
    use std::os::unix::fs::PermissionsExt;

    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_engine_probe_{}_{}",
        process::id(),
        nonce
    ));
    fs::create_dir_all(&root).unwrap();
    let stub = root.join("silent-stub");
    let compatible = root.join("compatible-engine");
    fs::write(&stub, "#!/bin/sh\nexit 0\n").unwrap();
    fs::write(
        &compatible,
        format!(
            "#!/bin/sh\nif [ \"$1\" = \"--version\" ]; then printf '%s\\n' '{}'; else printf '%s\\n' 'earthmesh-studio-engine/5'; fi\n",
            env!("CARGO_PKG_VERSION"),
        ),
    )
    .unwrap();
    fs::set_permissions(&stub, fs::Permissions::from_mode(0o755)).unwrap();
    fs::set_permissions(&compatible, fs::Permissions::from_mode(0o755)).unwrap();

    assert!(!engine::engine_candidate_is_compatible(&stub));
    assert!(engine::engine_candidate_is_compatible(&compatible));
    // Matching package versions are insufficient: the old sidecar cannot parse
    // the CoLM delivery schema even though it reports the same alpha version as the new GUI.
    fs::write(
        &compatible,
        format!(
            "#!/bin/sh\nif [ \"$1\" = \"--version\" ]; then printf '%s\\n' '{}'; else printf '%s\\n' 'earthmesh-studio-engine/4'; fi\n",
            env!("CARGO_PKG_VERSION"),
        ),
    )
    .unwrap();
    match engine::inspect_engine_candidate(&compatible) {
        engine::EngineCandidate::Unusable(reason) => {
            assert!(reason.contains("earthmesh-studio-engine/5"));
            assert!(reason.contains("earthmesh-studio-engine/4"));
        }
        _ => panic!("same-version sidecar without CoLM delivery schema support must be rejected"),
    }
    let _ = fs::remove_dir_all(root);
}

#[test]
fn a_stale_engine_is_named_in_the_failure_rather_than_reported_as_missing() {
    // A build left over from before a version bump is a real file that reports
    // a real version, and discovery turns it down. Saying "nothing was found"
    // sends the user to rebuild the tree they just rebuilt -- the binary is
    // there, it is simply the wrong one, and only the message can say so.
    use std::os::unix::fs::PermissionsExt;

    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_engine_reason_{}_{}",
        process::id(),
        nonce
    ));
    fs::create_dir_all(&root).unwrap();

    let stale = root.join("stale-engine");
    fs::write(&stale, "#!/bin/sh\nprintf '%s\\n' '0.0.1-ancient'\n").unwrap();
    fs::set_permissions(&stale, fs::Permissions::from_mode(0o755)).unwrap();
    let broken = root.join("broken-engine");
    fs::write(&broken, "#!/bin/sh\nexit 3\n").unwrap();
    fs::set_permissions(&broken, fs::Permissions::from_mode(0o755)).unwrap();

    match engine::inspect_engine_candidate(&stale) {
        engine::EngineCandidate::WrongVersion(version) => assert_eq!(version, "0.0.1-ancient"),
        _ => panic!("a stale build must be reported as a version mismatch"),
    }
    assert!(matches!(
        engine::inspect_engine_candidate(&broken),
        engine::EngineCandidate::Unusable(_)
    ));
    assert!(matches!(
        engine::inspect_engine_candidate(&root.join("not-there")),
        engine::EngineCandidate::Absent
    ));

    let message = engine::engine_not_found_message(&[
        (
            stale.clone(),
            engine::EngineCandidate::WrongVersion("0.0.1-ancient".to_string()),
        ),
        (
            broken.clone(),
            engine::EngineCandidate::Unusable("--version exited 3".to_string()),
        ),
    ]);
    assert!(message.contains(&stale.display().to_string()), "{message}");
    assert!(message.contains("0.0.1-ancient"), "{message}");
    assert!(message.contains(&broken.display().to_string()), "{message}");
    assert!(message.contains(env!("CARGO_PKG_VERSION")), "{message}");

    // With nothing to report, the message must not claim candidates it never saw.
    let empty = engine::engine_not_found_message(&[]);
    assert!(empty.contains("no candidate was present"), "{empty}");

    let _ = fs::remove_dir_all(root);
}

#[test]
fn successful_project_runs_require_an_existing_reported_gridfile() {
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_gridfile_contract_{}_{}",
        process::id(),
        nonce
    ));
    fs::create_dir_all(&root).unwrap();

    let missing = mesh_runner::require_project_gridfile(&root, None).unwrap_err();
    assert!(missing.contains("exited with code 0"));
    assert!(mesh_runner::require_project_gridfile(&root, Some("missing.nc4")).is_err());

    fs::write(root.join("grid.nc4"), b"grid").unwrap();
    let resolved = mesh_runner::require_project_gridfile(&root, Some("grid.nc4")).unwrap();
    assert_eq!(
        PathBuf::from(resolved),
        root.join("grid.nc4").canonicalize().unwrap()
    );
    let _ = fs::remove_dir_all(root);
}

#[test]
fn gui_loads_the_certificate_matching_the_reported_gridfile_outcome() {
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_certificate_{}_{}",
        process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos()
    ));
    fs::create_dir_all(&root).unwrap();
    fs::write(
        root.join("certified_certificate.json"),
        br#"{"product_outcome":"certified_adaptive"}"#,
    )
    .unwrap();
    fs::write(
        root.join("certified_safe_fallback_certificate.json"),
        br#"{"product_outcome":"certified_safe_fallback"}"#,
    )
    .unwrap();

    let adaptive = mesh_runner::read_certified_bundle_for_gridfile(
        root.join("gridfile_NXP0080_tri_oceanmesh.nc4")
            .to_str()
            .unwrap(),
    )
    .unwrap();
    let fallback = mesh_runner::read_certified_bundle_for_gridfile(
        root.join("gridfile_NXP0080_tri_oceanmesh_certified_safe_fallback.nc4")
            .to_str()
            .unwrap(),
    )
    .unwrap();

    assert_eq!(
        adaptive["certificate"]["product_outcome"],
        "certified_adaptive"
    );
    assert_eq!(
        fallback["certificate"]["product_outcome"],
        "certified_safe_fallback"
    );
    let _ = fs::remove_dir_all(root);
}

#[test]
fn bundled_engine_directory_precedes_a_stale_repository_build() {
    let repo = Path::new("/repo");
    let executable =
        Path::new("/Applications/EarthMesh Studio.app/Contents/MacOS/earthmesh_studio");
    let roots = engine::engine_search_roots(repo, Some(executable));

    assert_eq!(
        roots.first().map(PathBuf::as_path),
        Some(Path::new(
            "/Applications/EarthMesh Studio.app/Contents/MacOS"
        ))
    );
    assert_eq!(roots.get(1).map(PathBuf::as_path), Some(repo));
    assert!(engine::prefers_adjacent_engine(executable, repo));
    assert!(engine::prefers_adjacent_engine(
        Path::new("/repo/gui-tauri/src-tauri/target/debug/bundle/macos/EarthMesh Studio.app/Contents/MacOS/earthmesh_studio"),
        repo
    ));
    assert!(!engine::prefers_adjacent_engine(
        Path::new("/repo/target/debug/earthmesh_studio"),
        repo
    ));
}

#[test]
fn source_checkout_discovers_only_staged_tauri_sidecars() {
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_sidecars_{}_{}",
        process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos()
    ));
    let binaries = root.join("gui-tauri/src-tauri/binaries");
    fs::create_dir_all(&binaries).unwrap();
    fs::write(binaries.join("earthmesh_cli-test-target"), b"release").unwrap();
    fs::write(binaries.join("unrelated"), b"debug").unwrap();

    assert_eq!(
        engine::source_sidecar_candidates(&root),
        vec![binaries.join("earthmesh_cli-test-target")]
    );
    let _ = fs::remove_dir_all(root);
}

#[test]
fn gui_scans_valid_auto_refine_decisions_and_keeps_malformed_artifacts_nonfatal() {
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_auto_refine_scan_{}_{}",
        process::id(),
        nonce
    ));
    let pass_two = root.join("quality_auto_refine/pass_2");
    let pass_three = root.join("quality_auto_refine/pass_3");
    fs::create_dir_all(&pass_two).unwrap();
    fs::create_dir_all(&pass_three).unwrap();
    fs::write(
        pass_two.join("auto_refine_decision.json"),
        r#"{
          "schema_version": 1,
          "kind": "earthmesh_auto_refine_decision",
          "pass": 2,
          "decision": "rejected",
          "reason": "candidate regressed",
          "regressions": [{"metric":"aspect_ratio.max","preferred":"lower","baseline":3.0,"candidate":3.5,"delta":0.5}],
          "baseline_gridfile": "/tmp/base.grid",
          "candidate_gridfile": "/tmp/candidate.grid",
          "selected_gridfile": "/tmp/base.grid",
          "baseline_quality_report": "/tmp/base/quality_summary.json",
          "candidate_quality_report": "/tmp/candidate/quality_summary.json",
          "selected_quality_report": "/tmp/base/quality_summary.json",
          "baseline_verdict": "warn",
          "candidate_verdict": "fail",
          "selected_verdict": "warn"
        }"#,
    )
    .unwrap();
    fs::write(
        pass_three.join("auto_refine_decision.json"),
        "{not valid json",
    )
    .unwrap();

    let scan = auto_refine::scan_auto_refine_decisions(&root);
    assert_eq!(scan.decisions.len(), 1);
    assert_eq!(scan.warnings.len(), 1);
    let decision = &scan.decisions[0];
    assert_eq!(decision.schema_version, Some(1));
    assert_eq!(decision.pass, 2);
    assert_eq!(decision.decision, "rejected");
    assert_eq!(decision.regressions[0].metric, "aspect_ratio.max");
    assert_eq!(decision.regressions[0].delta, Some(0.5));
    assert!(decision
        .artifact_path
        .ends_with("auto_refine_decision.json"));
    assert!(scan.warnings[0].contains("parse"));
    let _ = fs::remove_dir_all(root);
}

#[test]
fn gui_accepts_legacy_auto_refine_decisions_and_rejects_future_schema_versions() {
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_auto_refine_schema_{}_{}",
        process::id(),
        nonce
    ));
    let legacy = root.join("quality_auto_refine/pass_1");
    let future = root.join("quality_auto_refine/pass_2");
    fs::create_dir_all(&legacy).unwrap();
    fs::create_dir_all(&future).unwrap();
    fs::write(
        legacy.join("auto_refine_decision.json"),
        r#"{
          "kind": "earthmesh_auto_refine_decision",
          "pass": 1,
          "decision": "complete",
          "reason": "quality gates passed",
          "regressions": [],
          "baseline_gridfile": null,
          "candidate_gridfile": "/tmp/current.grid",
          "selected_gridfile": "/tmp/current.grid",
          "baseline_quality_report": null,
          "candidate_quality_report": "/tmp/quality_summary.json",
          "selected_quality_report": "/tmp/quality_summary.json",
          "baseline_verdict": null,
          "candidate_verdict": "pass",
          "selected_verdict": "pass"
        }"#,
    )
    .unwrap();
    // Version inspection must happen before typed decoding: a future artifact
    // may legitimately omit or reshape fields required by the v1 DTO.
    fs::write(
        future.join("auto_refine_decision.json"),
        r#"{"schema_version":2,"kind":"earthmesh_auto_refine_decision"}"#,
    )
    .unwrap();

    let scan = auto_refine::scan_auto_refine_decisions(&root);
    assert_eq!(scan.decisions.len(), 1);
    assert_eq!(scan.decisions[0].pass, 1);
    assert_eq!(scan.decisions[0].schema_version, None);
    assert!(scan
        .warnings
        .iter()
        .any(|warning| warning.contains("legacy AutoRefine decision")));
    assert!(scan
        .warnings
        .iter()
        .any(|warning| warning.contains("unsupported AutoRefine decision schema_version 2")));
    let _ = fs::remove_dir_all(root);
}

#[test]
fn gui_stages_relative_hydro_root_as_an_absolute_project_input() {
    let mut cfg = ProjectConfig::from_yaml(&hydrology_yaml("hydro_root")).expect("project");
    cfg.hydro_coast = Some(HydroCoastConfig {
        merit_root: "fixtures/merit".to_string(),
        cama_root: Some("fixtures/cama".to_string()),
        merit_stride: 1,
        r3_width_m: 300.0,
        r2_width_m: 50.0,
        r3_upa_km2: 50_000.0,
        r2_upa_km2: 5_000.0,
        river_refinement_enabled: true,
        river_width_refinement_enabled: true,
        river_upstream_area_refinement_enabled: true,
        river_width_threshold_m: None,
        river_upstream_area_threshold_km2: None,
        coast_refinement_enabled: true,
        coast_buffer_km: 50.0,
        coast_land_refinement_enabled: true,
        coast_ocean_refinement_enabled: true,
    });
    mesh_runner::absolutize_gui_project_inputs(&mut cfg).expect("absolute hydro root");
    let hydro = cfg.hydro_coast.unwrap();
    let root = Path::new(&hydro.merit_root).to_path_buf();
    assert!(root.is_absolute());
    assert!(root.ends_with("fixtures/merit"));
    let cama_root = Path::new(hydro.cama_root.as_deref().unwrap());
    assert!(cama_root.is_absolute());
    assert!(cama_root.ends_with("fixtures/cama"));
}

#[test]
fn gui_absolutizes_every_project_file_before_staging_it_in_the_run_directory() {
    let mut cfg = circle_project("all_relative_inputs");
    cfg.data_layers[0].path = "fixtures/layer.nc".to_string();
    cfg.domain = DomainConfig::Regional {
        shape: RegionShape::Shapefile {
            path: "fixtures/domain.shp".to_string(),
        },
        sea_ratio: None,
    };
    cfg.refinement.specified_close = Some(SpecifiedCloseRefinement {
        path: "fixtures/refine.txt".to_string(),
        boundary: CloseBoundaryMode::Polyline,
    });
    cfg.refinement.threshold_region = Some(RegionShape::Close {
        path: "fixtures/threshold-region.nml".to_string(),
        format: CloseMaskFormat::Nml,
        boundary: CloseBoundaryMode::Polyline,
    });
    cfg.hydro_coast = Some(HydroCoastConfig {
        merit_root: "fixtures/merit".to_string(),
        cama_root: Some("fixtures/hydro-cama".to_string()),
        merit_stride: 1,
        r3_width_m: 300.0,
        r2_width_m: 50.0,
        r3_upa_km2: 50_000.0,
        r2_upa_km2: 5_000.0,
        river_refinement_enabled: true,
        river_width_refinement_enabled: true,
        river_upstream_area_refinement_enabled: true,
        river_width_threshold_m: None,
        river_upstream_area_threshold_km2: None,
        coast_refinement_enabled: true,
        coast_buffer_km: 50.0,
        coast_land_refinement_enabled: true,
        coast_ocean_refinement_enabled: true,
    });
    cfg.coupling = Some(CoupledMeshConfig {
        cama_root: Some("fixtures/coupling-cama".to_string()),
        ..CoupledMeshConfig::default()
    });

    mesh_runner::absolutize_gui_project_inputs(&mut cfg).expect("absolute project inputs");

    assert!(Path::new(&cfg.data_layers[0].path).is_absolute());
    let DomainConfig::Regional {
        shape: RegionShape::Shapefile { path },
        ..
    } = &cfg.domain
    else {
        panic!("shapefile domain");
    };
    assert!(Path::new(path).is_absolute());
    assert!(Path::new(&cfg.refinement.specified_close.unwrap().path).is_absolute());
    let Some(RegionShape::Close { path, .. }) = &cfg.refinement.threshold_region else {
        panic!("close threshold region");
    };
    assert!(Path::new(path).is_absolute());
    assert!(Path::new(path).ends_with("fixtures/threshold-region.nml"));
    let hydro = cfg.hydro_coast.unwrap();
    assert!(Path::new(&hydro.merit_root).is_absolute());
    assert!(Path::new(hydro.cama_root.as_deref().unwrap()).is_absolute());
    assert!(Path::new(cfg.coupling.unwrap().cama_root.as_deref().unwrap()).is_absolute());
}

#[test]
fn gui_resolves_preset_inputs_from_the_nearest_working_directory_ancestor() {
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_ancestor_input_{}_{}",
        process::id(),
        nonce
    ));
    let cwd = root.join("gui-tauri/src-tauri");
    let landtype = root.join("input/landtype_igbp_update.nc");
    fs::create_dir_all(&cwd).unwrap();
    fs::create_dir_all(landtype.parent().unwrap()).unwrap();
    fs::write(&landtype, b"fixture").unwrap();

    let resolved =
        mesh_runner::resolve_gui_input_path(Path::new("input/landtype_igbp_update.nc"), &cwd);
    assert_eq!(resolved, landtype);
    let stale_absolute = cwd.join("input/landtype_igbp_update.nc");
    let unchanged = mesh_runner::resolve_gui_input_path(&stale_absolute, &cwd);
    assert_eq!(unchanged, stale_absolute);
    let _ = fs::remove_dir_all(root);
}

#[test]
fn bundled_gui_resolves_preset_inputs_when_finder_cwd_is_root() {
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_bundled_input_{}_{}",
        process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos()
    ));
    let landtype = root.join("input/landtype_igbp_update.nc");
    fs::create_dir_all(landtype.parent().unwrap()).unwrap();
    fs::write(&landtype, b"fixture").unwrap();

    let resolved = mesh_runner::resolve_gui_input_path_from(
        Path::new("input/landtype_igbp_update.nc"),
        Path::new("/"),
        &root,
    );

    assert_eq!(resolved, landtype);
    let _ = fs::remove_dir_all(root);
}

#[test]
fn opened_project_paths_are_bound_to_the_project_directory() {
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap_or_default()
        .as_nanos();
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_opened_paths_{}_{}",
        process::id(),
        nonce
    ));
    let project_dir = root.join("projects");
    fs::create_dir_all(&project_dir).unwrap();
    let absolute_missing = root.join("missing/refine.txt");
    let mut cfg = circle_project("opened_paths");
    cfg.data_layers[0].path = "data/layer.nc".to_string();
    cfg.refinement.specified_close = Some(SpecifiedCloseRefinement {
        path: absolute_missing.to_string_lossy().into_owned(),
        boundary: CloseBoundaryMode::Polyline,
    });
    cfg.refinement.threshold_region = Some(RegionShape::Shapefile {
        path: "threshold/region.shp".to_string(),
    });
    let project_path = project_dir.join("project.yaml");
    fs::write(&project_path, cfg.to_yaml().unwrap()).unwrap();

    let opened = read_project(project_path.to_string_lossy().into_owned()).expect("open project");
    let opened_cfg = ProjectConfig::from_yaml(&opened.yaml).expect("opened yaml");
    assert_eq!(
        Path::new(&opened_cfg.data_layers[0].path),
        project_dir.join("data/layer.nc")
    );
    assert_eq!(
        Path::new(&opened_cfg.refinement.specified_close.unwrap().path),
        absolute_missing
    );
    let Some(RegionShape::Shapefile { path }) = &opened_cfg.refinement.threshold_region else {
        panic!("shapefile threshold region");
    };
    assert_eq!(Path::new(path), project_dir.join("threshold/region.shp"));
    let _ = fs::remove_dir_all(root);
}

#[test]
fn saved_project_reopens_with_the_same_inputs_as_run() {
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_saved_inputs_{}_{}",
        process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos()
    ));
    fs::create_dir_all(&root).unwrap();
    let mut cfg = circle_project("saved_inputs");
    let boundary = "input/Ocean/Ocean_ChinaSea_boundary.nml";
    let refinement = "input/Ocean/refine_spc_close01.nml";
    cfg.domain = DomainConfig::Regional {
        shape: RegionShape::Close {
            path: boundary.to_string(),
            format: earthmesh_project::CloseMaskFormat::Nml,
            boundary: CloseBoundaryMode::Polyline,
        },
        sea_ratio: None,
    };
    cfg.refinement.specified_close = Some(SpecifiedCloseRefinement {
        path: refinement.to_string(),
        boundary: CloseBoundaryMode::Polyline,
    });
    let mut run_cfg = cfg.clone();
    mesh_runner::absolutize_gui_project_inputs(&mut run_cfg).unwrap();
    let project_path = root.join("saved.yaml");
    fs::write(
        &project_path,
        file_commands::saved_project_yaml(&cfg.to_yaml().unwrap()).unwrap(),
    )
    .unwrap();
    let opened = read_project(project_path.to_string_lossy().into_owned()).unwrap();
    let opened_cfg = ProjectConfig::from_yaml(&opened.yaml).unwrap();
    assert_eq!(opened_cfg.domain, run_cfg.domain);
    assert_eq!(
        opened_cfg.refinement.specified_close,
        run_cfg.refinement.specified_close
    );
    let _ = fs::remove_dir_all(root);
}

#[test]
fn kill_run_of_a_reaped_handle_is_ok_and_never_signals_a_recycled_pid() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    let run = mesh_process::begin_run().expect("reserve run");
    let child = Arc::new(Mutex::new(spawn_test_sidecar("", "", 0)));
    let pid = child.lock().expect("lock child").id();
    mesh_process::record_running_child(run.id(), Arc::clone(&child)).expect("record child");
    // Reap exactly as the wait loop does — while holding the child mutex — but
    // skip deregistration, reproducing the instant before `clear_running_child`
    // when the PID has just been released for reuse. SIGKILL to a recycled PID
    // here is the audit A19 race.
    {
        let mut handle = child.lock().expect("lock child");
        assert!(handle.wait().expect("reap child").success());
    }
    // The kill path checks the handle's exit state before signalling, so it must
    // report success without touching the now-free PID.
    assert!(mesh_process::kill_run().expect("kill of a reaped child is a no-op"));
    assert_eq!(mesh_process::running_child_pid(), Some(pid));
    mesh_process::clear_running_child(run.id(), pid);
    assert_eq!(mesh_process::running_child_pid(), None);
    // A cancelled run still refuses a late child, as before.
    let late_child = Arc::new(Mutex::new(spawn_test_sleeper()));
    assert!(
        mesh_process::record_running_child(run.id(), Arc::clone(&late_child))
            .unwrap_err()
            .contains("cancelled")
    );
    reap_test_child(&late_child);
    drop(run);
}

#[test]
fn gui_keeps_empty_optional_input_paths_empty() {
    let mut path = String::new();
    mesh_runner::absolutize_input_path(&mut path, Path::new("/tmp"));
    assert!(path.is_empty());
}

#[test]
fn parses_quality_summary_fields() {
    let json = r#"{
        "verdict": "warn",
        "cell_view": "hex",
        "geometry": { "cell_count": 1200, "vertex_count": 640, "edge_count": 1830, "min_angle_deg": 22.5 },
        "topology": {
            "triangle_cell_count": 1200,
            "pentagon_cell_count": 2,
            "hexagon_cell_count": 1188,
            "heptagon_cell_count": 3
        },
        "gates": [
            { "metric": "min_angle_deg", "value": 22.5, "level": "warn", "detail": "adjacent sqrt(area) ratio > 2" },
            { "metric": "aspect_ratio", "value": 2.0, "level": "pass" },
            { "metric": "not_available", "value": null, "level": "pass" }
        ]
    }"#;
    let q = quality::parse_quality_summary(json, Path::new("/no/such/dir")).unwrap();
    assert_eq!(q.verdict, "warn");
    assert_eq!(q.cell_view, "hex");
    assert_eq!(q.cell_count, 1200);
    assert_eq!(q.vertex_count, 640);
    assert_eq!(q.min_angle_deg, Some(22.5));
    assert_eq!(q.max_angle_deg, None);
    assert!(q.compactness.is_none());
    assert_eq!(q.gates.len(), 3);
    assert_eq!(q.gates[0].level, "warn");
    assert_eq!(q.gates[0].detail, "adjacent sqrt(area) ratio > 2");
    // The frontend receives the parsed gates serialized back out, so the detail
    // must survive the DTO hop too, not just deserialization.
    let wire = serde_json::to_value(&q.gates[0]).unwrap();
    assert_eq!(wire["detail"], "adjacent sqrt(area) ratio > 2");
    assert_eq!(q.gates[2].value, None);
    assert!(q.gates[1].detail.is_empty());
    assert!(q.cell_sides.contains(&("triangle".to_string(), 1200)));
    assert!(q.cell_sides.contains(&("pentagon".to_string(), 2)));
    assert!(q.cell_sides.contains(&("hexagon".to_string(), 1188)));
    assert!(q.report_path.is_none());
}

#[test]
fn quality_summary_rejects_missing_or_unknown_verdict() {
    let missing = r#"{
        "cell_view": "hex",
        "geometry": { "cell_count": 1, "vertex_count": 2, "edge_count": 3 },
        "topology": {},
        "gates": []
    }"#;
    assert!(
        quality::parse_quality_summary(missing, Path::new("/unused"))
            .unwrap_err()
            .contains("verdict")
    );

    let unknown = r#"{
        "verdict": "unknown",
        "cell_view": "hex",
        "geometry": { "cell_count": 1, "vertex_count": 2, "edge_count": 3 },
        "topology": {},
        "gates": []
    }"#;
    assert!(
        quality::parse_quality_summary(unknown, Path::new("/unused"))
            .unwrap_err()
            .contains("verdict")
    );
}

#[test]
fn quality_summary_rejects_missing_required_geometry_counts() {
    let json = r#"{
        "verdict": "pass",
        "cell_view": "hex",
        "geometry": { "cell_count": 1, "vertex_count": 2 },
        "topology": {},
        "gates": []
    }"#;
    assert!(quality::parse_quality_summary(json, Path::new("/unused"))
        .unwrap_err()
        .contains("edge_count"));

    let missing_gate_value = r#"{
        "verdict": "pass",
        "cell_view": "hex",
        "geometry": { "cell_count": 1, "vertex_count": 2, "edge_count": 3 },
        "topology": {},
        "gates": [{ "metric": "min_angle_deg", "level": "pass" }]
    }"#;
    assert!(
        quality::parse_quality_summary(missing_gate_value, Path::new("/unused"))
            .unwrap_err()
            .contains("value")
    );
}

struct FailingReader;

impl io::Read for FailingReader {
    fn read(&mut self, _buf: &mut [u8]) -> io::Result<usize> {
        Err(io::Error::other("synthetic read failure"))
    }
}

#[test]
fn child_output_read_and_join_failures_are_not_silenced() {
    let read_error =
        mesh_runner::read_child_lines(io::BufReader::new(FailingReader), "stdout", |_| Ok(()))
            .unwrap_err();
    assert!(read_error.contains("stdout"));
    assert!(read_error.contains("synthetic read failure"));

    let join_error = mesh_runner::join_output_thread(
        thread::spawn(|| -> Result<(), String> { panic!("synthetic panic") }),
        "stderr",
    )
    .unwrap_err();
    assert!(join_error.contains("stderr"));
    assert!(join_error.contains("panicked"));
}

fn spawn_test_sidecar(stdout: &str, stderr: &str, code: i32) -> Child {
    #[cfg(unix)]
    let mut command = {
        let mut command = Command::new("sh");
        command
            .arg("-c")
            .arg("printf '%s\\n' \"$1\"; printf '%s\\n' \"$2\" >&2; exit \"$3\"")
            .arg("earthmesh-test-sidecar")
            .arg(stdout)
            .arg(stderr)
            .arg(code.to_string());
        command
    };
    #[cfg(windows)]
    let mut command = {
        let mut command = Command::new("cmd");
        command.arg("/C").arg(format!(
            "echo {stdout} & echo {stderr} 1>&2 & exit /B {code}"
        ));
        command
    };
    command
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn synthetic sidecar")
}

#[test]
fn sidecar_success_reports_exit_and_gridfile() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    let run = mesh_process::begin_run().expect("reserve run");
    let logs = Arc::new(Mutex::new(Vec::new()));
    let captured = Arc::clone(&logs);
    let child = spawn_test_sidecar(
        "gridfile=/tmp/base.nc\nproject_final_gridfile=/tmp/gui-success.nc\nproject_hydro_final_gridfile=/tmp/intermediate.nc\ngridfile=/tmp/rejected.nc",
        "sidecar warning",
        0,
    );

    let (ok, code, gridfile) =
        mesh_runner::capture_mesh_child_with_logger(child, run.id(), move |line| {
            captured.lock().unwrap().push(line)
        })
        .expect("capture successful sidecar");

    assert!(ok);
    assert_eq!(code, Some(0));
    assert_eq!(gridfile.gridfile.as_deref(), Some("/tmp/gui-success.nc"));
    assert!(logs
        .lock()
        .unwrap()
        .iter()
        .any(|line| line == "— exited with 0"));
}

#[test]
fn sidecar_nonzero_exit_is_a_completed_failed_result() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    let run = mesh_process::begin_run().expect("reserve run");
    let logs = Arc::new(Mutex::new(Vec::new()));
    let captured = Arc::clone(&logs);
    let child = spawn_test_sidecar("no grid", "synthetic failure", 7);

    let (ok, code, gridfile) =
        mesh_runner::capture_mesh_child_with_logger(child, run.id(), move |line| {
            captured.lock().unwrap().push(line)
        })
        .expect("capture nonzero sidecar");

    assert!(!ok);
    assert_eq!(code, Some(7));
    assert_eq!(gridfile.gridfile, None);
    let logs = logs.lock().unwrap();
    assert!(logs.iter().any(|line| line == "[stderr] synthetic failure"));
    assert!(logs.iter().any(|line| line == "— exited with 7"));
}

/// The production Stop-button flow: a run is owned by a waiting thread while the
/// GUI kills it. The wait loop must reap the killed child and clear the slot, and
/// the kill must go through the stored handle (audit A19).
#[cfg(unix)]
#[test]
fn kill_run_during_capture_terminates_the_engine_child() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    let run = mesh_process::begin_run().expect("reserve run");
    let logs = Arc::new(Mutex::new(Vec::new()));
    let captured = Arc::clone(&logs);
    let child = spawn_test_sleeper();
    let capture = thread::spawn(move || {
        mesh_runner::capture_mesh_child_with_logger(child, run.id(), move |line| {
            captured.lock().expect("lock logs").push(line)
        })
    });

    let deadline = Instant::now() + Duration::from_secs(10);
    while mesh_process::running_child_pid().is_none() {
        assert!(
            Instant::now() < deadline,
            "sleeper child was not registered before the deadline"
        );
        thread::sleep(Duration::from_millis(5));
    }
    assert!(mesh_process::kill_run().expect("kill a running child"));

    let (ok, code, _) = capture
        .join()
        .expect("join capture thread")
        .expect("capture killed child");
    assert!(!ok);
    assert_eq!(
        code, None,
        "a killed child reports a signal, not an exit code"
    );
    assert_eq!(mesh_process::running_child_pid(), None);
    // The lease is dropped inside the capture thread, so the slot is gone.
    assert!(!mesh_process::kill_run().expect("no run after release"));
    // The capture reports the signal-terminated exit, not a success code.
    assert!(logs
        .lock()
        .expect("lock logs")
        .iter()
        .any(|line| line == "— exited with signal"));
}

#[test]
fn project_capabilities_expose_authoritative_runtime_limits() {
    let capabilities = project_capabilities().expect("project capabilities");
    assert_eq!(
        capabilities.intent_ids,
        INTENT_PRESETS
            .iter()
            .map(|intent| intent.id().to_string())
            .collect::<Vec<_>>()
    );
    assert_eq!(capabilities.default_sea_ratio, default_mask_sea_ratio());
    assert_eq!(capabilities.default_min_angle_deg, DEFAULT_MIN_ANGLE_DEG);
    assert_eq!(capabilities.method_c_min_base_nxp, METHOD_C_MIN_BASE_NXP);
    assert_eq!(
        capabilities.method_c_max_refinement_level,
        METHOD_C_MAX_AUTO_REFINE_LEVEL
    );
    assert_eq!(capabilities.default_openmp, 16);
    assert_eq!(capabilities.default_niter, 5000);
    assert_eq!(capabilities.default_surface_refine_spring_iterations, 2000);
    assert_eq!(
        capabilities.default_atmosphere_refine_spring_iterations,
        5000
    );
    assert_eq!(capabilities.default_beta, 1.2);
    assert_eq!(capabilities.default_relax, 0.04);
    assert_eq!(capabilities.default_hfield_g, 0.2);
    assert_eq!(capabilities.method_c_defaults, Default::default());
    assert_eq!(capabilities.certified_defaults, Default::default());
    assert_eq!(
        capabilities.certified_defaults.mode,
        earthmesh_project::CertifiedMode::ReverseCoarsening
    );
    assert_eq!(
        capabilities.certified_defaults.angle_contract,
        earthmesh_project::CertifiedAngleContract::DomainQuality38To82V1
    );
    assert_eq!(
        capabilities.method_c_spring_nxp1_km,
        earthmesh_project::METHOD_C_SPRING_NXP1_KM
    );
    assert_eq!(
        capabilities.km_per_degree_equator,
        earthmesh_project::KM_PER_DEGREE_EQUATOR
    );
    assert_eq!(capabilities.target_presets.len(), INTENT_PRESETS.len());
    let atmosphere = capabilities
        .target_presets
        .iter()
        .find(|preset| preset.intent == "AtmosphereMpas")
        .expect("atmosphere target preset");
    assert_eq!(atmosphere.kind, "atmosphere");
    assert_eq!(atmosphere.cell, "hex");
    assert_eq!(atmosphere.model_format, "MPAS");
    // Compatibility now says what a model delivers, not which target kinds may
    // choose it: every model stays selectable and a pairing with no specialized
    // writer still gets the canonical gridfile.
    let compatibility = |model: &str| {
        capabilities
            .target_compatibility
            .iter()
            .find(|entry| entry.model_format == model)
            .unwrap_or_else(|| panic!("{model} compatibility"))
            .specialized_cells
            .clone()
    };
    assert_eq!(compatibility("MPAS"), vec!["hex".to_string()]);
    assert_eq!(compatibility("MPAS-Ocean"), vec!["hex".to_string()]);
    assert_eq!(compatibility("ICON"), vec!["tri".to_string()]);
    assert_eq!(compatibility("FVCOM"), vec!["tri".to_string()]);
    assert_eq!(
        compatibility("CoLM"),
        vec!["tri".to_string(), "hex".to_string()]
    );
}

#[test]
fn mesh_analysis_workspaces_are_unique() {
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_analysis_{}_{}",
        process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos()
    ));
    fs::create_dir_all(&root).unwrap();
    let first = mesh_outputs::create_unique_analysis_dir(&root, "quality").unwrap();
    let second = mesh_outputs::create_unique_analysis_dir(&root, "quality").unwrap();
    assert_ne!(first, second);
    assert!(first.is_dir() && second.is_dir());
    let _ = fs::remove_dir_all(root);
}

#[test]
fn mesh_kind_rejects_invalid_values() {
    assert_eq!(mesh_outputs::checked_mesh_kind(None).unwrap(), "hex");
    assert_eq!(mesh_outputs::checked_mesh_kind(Some("tri")).unwrap(), "tri");
    assert_eq!(mesh_outputs::checked_mesh_kind(Some("hex")).unwrap(), "hex");
    assert!(mesh_outputs::checked_mesh_kind(Some("")).is_err());
    assert!(mesh_outputs::checked_mesh_kind(Some("square"))
        .unwrap_err()
        .contains("mesh kind must be tri or hex"));
    match mesh_quality(
        "missing.nc".to_string(),
        Some("square".to_string()),
        Some(25.0),
        Some("warn".to_string()),
        None,
    ) {
        Err(e) => assert!(e.contains("mesh kind must be tri or hex")),
        Ok(_) => panic!("invalid mesh_quality kind should fail"),
    }
    match mesh_cell_polygons(
        "missing.nc".to_string(),
        "square".to_string(),
        None,
        None,
        None,
        None,
    ) {
        Err(e) => assert!(e.contains("mesh kind must be tri or hex")),
        Ok(_) => panic!("invalid mesh_cell_polygons kind should fail"),
    }
    match mesh_outputs::mesh_merit_cells(
        "missing.nc".to_string(),
        "square".to_string(),
        "missing-merit".to_string(),
        0.0,
        1.0,
        0.0,
        1.0,
        None,
        None,
        None,
        50.0,
        5_000.0,
        300.0,
        50_000.0,
    ) {
        Err(e) => assert!(e.contains("mesh kind must be tri or hex")),
        Ok(_) => panic!("invalid mesh_merit_cells kind should fail"),
    }
}

#[test]
fn map_preview_cell_limit_bounds_ipc_payloads() {
    assert_eq!(mesh_outputs::map_preview_cell_limit(None), 50_000);
    assert_eq!(mesh_outputs::map_preview_cell_limit(Some(12_345)), 12_345);
    assert_eq!(mesh_outputs::map_preview_cell_limit(Some(100_000)), 50_000);
}

#[test]
fn map_preview_reader_rejects_payloads_past_the_byte_limit() {
    let path = env::temp_dir().join(format!("earthmesh_gui_preview_{}.json", process::id()));
    fs::write(&path, b"12345").unwrap();
    assert_eq!(
        mesh_outputs::read_preview_geojson(&path, 5).unwrap(),
        "12345"
    );
    assert!(mesh_outputs::read_preview_geojson(&path, 4)
        .unwrap_err()
        .contains("exceeds IPC limit"));
    let _ = fs::remove_file(path);
}

#[test]
fn explicit_missing_landtype_file_is_not_silently_replaced_by_merit_surface_data() {
    let root = env::temp_dir().join(format!(
        "earthmesh_gui_missing_landtype_{}_{}",
        process::id(),
        std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap_or_default()
            .as_nanos()
    ));
    let merit_root = root.join("merit");
    let gridfile = root.join("mesh.nc");
    let missing_landtype = root.join("missing-landtype.nc");
    fs::create_dir_all(&merit_root).unwrap();
    fs::write(&gridfile, b"grid fixture").unwrap();

    let error = mesh_outputs::mesh_merit_cells(
        gridfile.to_string_lossy().into_owned(),
        "hex".to_string(),
        merit_root.to_string_lossy().into_owned(),
        112.0,
        115.0,
        21.0,
        24.0,
        None,
        None,
        Some(missing_landtype.to_string_lossy().into_owned()),
        50.0,
        5_000.0,
        300.0,
        50_000.0,
    )
    .expect_err("an explicit missing landtype file must fail before MERIT fallback");

    assert!(error.contains("landtype file not found"), "{error}");
    assert!(error.contains("missing-landtype.nc"), "{error}");
    let _ = fs::remove_dir_all(root);
}

#[test]
fn merit_map_rejects_unordered_custom_thresholds_before_running_the_engine() {
    let error = mesh_outputs::mesh_merit_cells(
        "missing.nc".into(),
        "hex".into(),
        "missing-merit".into(),
        112.0,
        115.0,
        21.0,
        24.0,
        None,
        None,
        None,
        300.0,
        5_000.0,
        50.0,
        50_000.0,
    )
    .unwrap_err();
    assert!(error.contains("ordered R3 >= R2"), "{error}");
}

#[test]
fn gui_quality_measurement_keeps_threshold_without_blocking_reports() {
    let block = mesh_outputs::quality_namelist_for_gui(27.5, "block").unwrap();
    assert!(block.contains("NL%min_angle_warn_deg = 27.5"));
    assert!(block.contains("NL%on_violation = 'warn'"));

    let auto = mesh_outputs::quality_namelist_for_gui(31.0, "auto_refine").unwrap();
    assert!(auto.contains("NL%min_angle_warn_deg = 31"));
    assert!(auto.contains("NL%on_violation = 'warn'"));
    let low = mesh_outputs::quality_namelist_for_gui(2.0, "warn").unwrap();
    assert!(low.contains("NL%min_angle_fail_deg = 2"));
    assert!(mesh_outputs::quality_namelist_for_gui(180.0, "warn").is_err());
    assert!(mesh_outputs::quality_namelist_for_gui(25.0, "unknown").is_err());
}

#[test]
fn every_quality_policy_is_preserved_for_the_shared_project_cli() {
    for policy in [
        ViolationPolicy::Warn,
        ViolationPolicy::Block,
        ViolationPolicy::AutoRefine,
    ] {
        let mut cfg = circle_project("backend_shared_project_cli");
        cfg.quality.on_violation = policy;
        let yaml = mesh_runner::project_cli_yaml(&cfg).unwrap();
        let staged = ProjectConfig::from_yaml(&yaml).unwrap();
        assert_eq!(staged.quality.on_violation, policy);
    }

    let project_path = Path::new("/tmp/earthmesh-project.yaml");
    let run_dir = Path::new("/tmp/earthmesh-run");
    let command = mesh_runner::project_cli_command("mkgrd.x", project_path, run_dir);
    let args = command
        .get_args()
        .map(|argument| argument.to_string_lossy().into_owned())
        .collect::<Vec<_>>();
    assert_eq!(args, ["--project", "/tmp/earthmesh-project.yaml"]);
    assert_eq!(command.get_current_dir(), Some(run_dir));
}
fn preset_yaml(name: &str, intent: MeshIntentPreset) -> String {
    scaffold_project(
        name.to_string(),
        intent.id().to_string(),
        Some(40),
        None,
        None,
    )
    .expect("scaffold project")
}

#[test]
fn new_gui_projects_enable_auto_refine_by_default() {
    let yaml = preset_yaml("auto_refine_default", MeshIntentPreset::MeritHydroCoast);
    let project = ProjectConfig::from_yaml(&yaml).unwrap();
    assert_eq!(project.quality.on_violation, ViolationPolicy::AutoRefine);
    assert!(!project.refinement.enabled);
    assert!(!project.refinement.threshold_enabled);
    assert_eq!(project.refinement.max_passes, 0);
}

#[test]
fn every_gui_intent_exposes_the_full_disabled_threshold_catalog() {
    let mut expected_thresholds = list_criteria()
        .into_iter()
        .filter(|criterion| matches!(criterion.statistic.as_str(), "mean" | "std"))
        .map(|criterion| criterion.source_stem)
        .collect::<Vec<_>>();
    expected_thresholds.sort_unstable();
    expected_thresholds.dedup();

    for intent in INTENT_PRESETS {
        let summary = project_summary(preset_yaml("all_thresholds", *intent)).expect("summary");
        let thresholds = summary
            .layers
            .iter()
            .filter(|layer| layer.role_kind == "threshold")
            .collect::<Vec<_>>();
        let mut actual_thresholds = thresholds
            .iter()
            .map(|layer| layer.id.as_str())
            .collect::<Vec<_>>();
        actual_thresholds.sort_unstable();

        assert_eq!(actual_thresholds, expected_thresholds, "{}", intent.id());
        assert!(
            thresholds.iter().all(|layer| {
                !layer.enabled && layer.path.is_empty() && layer.threshold_value.is_none()
            }),
            "{} threshold defaults",
            intent.id()
        );

        assert_eq!(
            summary
                .layers
                .iter()
                .filter(|layer| layer.role_kind != "threshold")
                .count(),
            3,
            "{}",
            intent.id()
        );
        for (role, enabled, path) in [
            ("landcover", true, "input/landtype_igbp_update.nc"),
            ("merit", false, ""),
            ("cama", false, ""),
        ] {
            let layer = summary
                .layers
                .iter()
                .find(|layer| layer.role_kind == role)
                .unwrap_or_else(|| panic!("{} {role}", intent.id()));
            assert_eq!(layer.enabled, enabled, "{} {role}", intent.id());
            assert_eq!(layer.path, path, "{} {role}", intent.id());
            assert_eq!(layer.threshold_value, None, "{} {role}", intent.id());
        }
    }

    let yaml = set_layer_path(
        preset_yaml("atmosphere_lai", MeshIntentPreset::AtmosphereMpas),
        "lai".to_string(),
        "/data/lai.nc".to_string(),
        true,
    )
    .expect("atmosphere should accept a land threshold");
    let atmosphere = ProjectConfig::from_yaml(&yaml).expect("parse atmosphere threshold");
    assert!(atmosphere
        .data_layers
        .iter()
        .any(|layer| layer.id == "lai" && layer.enabled));
}

#[test]
fn gui_target_profile_is_editable_with_the_backend_compatibility_matrix() {
    let yaml = preset_yaml("editable_target", MeshIntentPreset::AtmosphereMpas);
    let yaml = set_project_target(yaml, "atmosphere".to_string(), "MPAS-Simple".to_string())
        .expect("MPAS-Simple atmosphere target");
    let summary = project_summary(yaml.clone()).expect("target summary");
    assert_eq!(summary.target_kind, "atmosphere");
    assert_eq!(summary.model_format, "MPAS-Simple");

    // Every pairing is accepted now: the canonical gridfile is written either
    // way, and a combination with no specialized writer simply delivers no
    // model-specific file. What it costs is reported, not refused.
    let yaml = set_project_target(yaml, "ocean".to_string(), "CoLM".to_string())
        .expect("every model stays selectable");
    let summary = project_summary(yaml).expect("target summary");
    assert_eq!(summary.target_kind, "ocean");
    assert_eq!(summary.model_format, "CoLM");
}

#[test]
fn colm_mesh_delivery_defaults_off_and_setter_persists() {
    let yaml = preset_yaml("colm_mesh_delivery", MeshIntentPreset::Custom);
    let summary = project_summary(yaml.clone()).expect("summary");
    assert!(!summary.colm_mesh_enabled);
    assert_eq!(summary.colm_mesh_pixels_per_degree, None);

    let yaml = set_colm_mesh_delivery(yaml, true, Some(240)).expect("enable colm mesh");
    let summary = project_summary(yaml.clone()).expect("summary enabled");
    assert!(summary.colm_mesh_enabled);
    assert_eq!(summary.colm_mesh_pixels_per_degree, Some(240));
    assert!(yaml.contains("colm_mesh"));
    assert!(yaml.contains("pixels_per_degree: 240"));

    let yaml = set_colm_mesh_delivery(yaml, false, None).expect("disable colm mesh");
    let summary = project_summary(yaml).expect("summary disabled");
    assert!(!summary.colm_mesh_enabled);
    assert_eq!(summary.colm_mesh_pixels_per_degree, None);
}

#[test]
fn colm_mesh_delivery_is_preserved_and_rejected_for_non_colm_targets() {
    let base = set_colm_mesh_delivery(
        preset_yaml("colm_mesh_preserve", MeshIntentPreset::Custom),
        true,
        Some(120),
    )
    .expect("base colm delivery");
    let edited = preset_yaml("colm_mesh_preserve", MeshIntentPreset::Custom);
    let preserved =
        preserve_unexposed_project_fields(base.clone(), edited, false).expect("preserve delivery");
    let summary = project_summary(preserved).expect("summary");
    assert!(summary.colm_mesh_enabled);
    assert_eq!(summary.colm_mesh_pixels_per_degree, Some(120));

    let non_colm = set_project_target(base, "ocean".to_string(), "FVCOM".to_string())
        .expect("switching away from CoLM clears delivery");
    let summary = project_summary(non_colm).expect("non-colm summary");
    assert_eq!(summary.model_format, "FVCOM");
    assert!(!summary.colm_mesh_enabled);
}

#[test]
fn mpas_netcdf_format_defaults_none_persists_cdf5_and_clears_off_mpas() {
    let yaml = set_project_target(
        preset_yaml("mpas_cdf5_delivery", MeshIntentPreset::AtmosphereMpas),
        "atmosphere".to_string(),
        "MPAS".to_string(),
    )
    .expect("mpas target");
    let summary = project_summary(yaml.clone()).expect("summary default");
    assert_eq!(summary.mpas_netcdf_format, None);

    let cdf5 = set_mpas_netcdf_format(yaml.clone(), Some("cdf5".to_string())).expect("set cdf5");
    let summary = project_summary(cdf5.clone()).expect("summary cdf5");
    assert_eq!(summary.mpas_netcdf_format.as_deref(), Some("cdf5"));
    assert!(cdf5.contains("mpas_netcdf_format"));

    let nc4 = set_mpas_netcdf_format(cdf5.clone(), Some("netcdf4".to_string())).expect("set nc4");
    assert_eq!(
        project_summary(nc4.clone())
            .expect("summary nc4")
            .mpas_netcdf_format
            .as_deref(),
        Some("netcdf4")
    );

    let cleared = set_mpas_netcdf_format(nc4, None).expect("clear format");
    assert_eq!(
        project_summary(cleared)
            .expect("summary cleared")
            .mpas_netcdf_format,
        None
    );

    assert!(set_mpas_netcdf_format(yaml, Some("hdf4".to_string())).is_err());

    let non_mpas_target = set_project_target(
        preset_yaml("mpas_cdf5_non_mpas", MeshIntentPreset::Custom),
        "atmosphere".to_string(),
        "ICON".to_string(),
    )
    .expect("icon target");
    assert!(set_mpas_netcdf_format(non_mpas_target, Some("cdf5".to_string())).is_err());

    let switched = set_project_target(cdf5, "ocean".to_string(), "FVCOM".to_string())
        .expect("switching away from MPAS clears mpas_netcdf_format");
    let summary = project_summary(switched).expect("switched summary");
    assert_eq!(summary.model_format, "FVCOM");
    assert_eq!(summary.mpas_netcdf_format, None);
}

#[test]
fn target_migration_preserves_common_layers_and_only_drops_incompatible_hidden_state() {
    let yaml = preset_yaml("migration_base", MeshIntentPreset::MeritHydroCoast);
    let yaml = set_domain_bbox(yaml, 108.0, 120.0, 18.0, 26.0, None).unwrap();
    let yaml = set_layer_path(yaml, "merit".into(), "/data/merit".into(), true).unwrap();
    let mut base = ProjectConfig::from_yaml(&yaml).expect("base project");
    base.coupling = Some(CoupledMeshConfig::default());
    base.data_layers.push(ProjectDataLayer {
        id: "custom_lai".to_string(),
        role: ProjectLayerRole::Threshold(ThresholdField::Lai),
        path: "/data/custom_lai.nc".to_string(),
        enabled: false,
        threshold_value: Some(2.5),
    });
    base.refinement
        .threshold_criteria
        .push(ThresholdCriterionConfig {
            id: "lai_std".to_string(),
            enabled: false,
            value: Some(3.5),
        });
    base.refinement.threshold_region = Some(RegionShape::Close {
        path: "/data/hidden_threshold_region.nml".to_string(),
        format: CloseMaskFormat::Nml,
        boundary: CloseBoundaryMode::Polyline,
    });
    base.refinement.threshold_enabled = false;
    base.quality.min_angle_deg = 31.0;
    base.validate().expect("valid migration base");

    let global_atmosphere = ProjectConfig::scaffold(
        "global_atmosphere",
        MeshIntentPreset::AtmosphereMpas,
        DomainConfig::Global,
        ResolutionSpec::Nxp(80),
    );
    let migrated = preserve_unexposed_project_fields(
        base.to_yaml().unwrap(),
        global_atmosphere.to_yaml().unwrap(),
        false,
    )
    .expect("drop incompatible hidden state");
    let migrated = ProjectConfig::from_yaml(&migrated).unwrap();
    assert!(migrated.hydro_coast.is_none());
    assert!(migrated.coupling.is_none());
    assert_eq!(
        migrated.refinement.threshold_criteria,
        base.refinement.threshold_criteria
    );
    assert_eq!(
        migrated.refinement.threshold_region,
        base.refinement.threshold_region
    );
    // Studio cannot edit the kept region, so the summary must name it.
    assert_eq!(
        project_summary(migrated.to_yaml().unwrap())
            .expect("summary")
            .threshold_region
            .as_deref(),
        Some("/data/hidden_threshold_region.nml")
    );
    assert!(!migrated.refinement.threshold_enabled);
    assert!(migrated
        .data_layers
        .iter()
        .any(|layer| layer.id == "custom_lai" && layer.threshold_value == Some(2.5)));

    let regional_coupled = ProjectConfig::scaffold(
        "regional_coupled",
        MeshIntentPreset::LandOceanCoupled,
        DomainConfig::Regional {
            shape: RegionShape::Bbox {
                w: 108.0,
                e: 120.0,
                s: 18.0,
                n: 26.0,
            },
            sea_ratio: Some(0.5),
        },
        ResolutionSpec::Nxp(80),
    );
    let compatible = preserve_unexposed_project_fields(
        base.to_yaml().unwrap(),
        regional_coupled.to_yaml().unwrap(),
        false,
    )
    .expect("preserve compatible hidden state");
    let compatible = ProjectConfig::from_yaml(&compatible).unwrap();
    assert!(compatible.hydro_coast.is_some());
    assert!(compatible.coupling.is_some());
    assert_eq!(
        compatible.refinement.threshold_criteria,
        base.refinement.threshold_criteria
    );
    assert_eq!(
        compatible.refinement.threshold_region,
        base.refinement.threshold_region
    );
    assert!(!compatible.refinement.threshold_enabled);
    assert_eq!(compatible.target.kind, MeshDomainKind::Coupled);
    assert_eq!(compatible.target.model_format, ModelFormat::CoLM);
}

fn hydrology_yaml(name: &str) -> String {
    preset_yaml(name, MeshIntentPreset::HydrologyLand)
}
fn circle_project(name: &str) -> ProjectConfig {
    ProjectConfig::scaffold(
        name,
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Regional {
            shape: RegionShape::Circle {
                lon: 113.0,
                lat: 22.5,
                radius_km: 100.0,
            },
            sea_ratio: None,
        },
        ResolutionSpec::Nxp(40),
    )
}
#[test]
fn set_domain_bbox_accepts_antimeridian_and_rejects_invalid_coordinates() {
    let yaml = hydrology_yaml("bbox_test");
    let yaml = set_domain_bbox(yaml, 170.0, -170.0, 21.5, 23.5, None).expect("antimeridian bbox");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.bbox, Some([170.0, -170.0, 21.5, 23.5]));

    for (w, e, s, n, expected) in [
        (112.0, 112.0, 21.5, 23.5, "bbox west and east must differ"),
        (112.0, 115.0, 21.5, 21.5, "bbox south must be < north"),
        (
            f64::NAN,
            115.0,
            21.5,
            23.5,
            "bbox coordinates must be finite",
        ),
        (
            181.0,
            115.0,
            21.5,
            23.5,
            "bbox longitudes must be between -180 and 180",
        ),
        (
            112.0,
            115.0,
            -91.0,
            23.5,
            "bbox latitudes must be between -90 and 90",
        ),
    ] {
        let err = set_domain_bbox(hydrology_yaml("bbox_test"), w, e, s, n, None).unwrap_err();
        assert!(err.contains(expected), "{err}");
    }
}
#[test]
fn set_domain_bbox_rejects_invalid_sea_ratio() {
    let yaml = preset_yaml("sea_ratio_test", MeshIntentPreset::CoastalOcean);
    let err = set_domain_bbox(yaml, 112.0, 115.0, 21.5, 23.5, Some(1.5)).unwrap_err();
    assert!(err.contains("domain sea_ratio must be between 0 and 1"));
}

#[test]
fn domain_setters_roundtrip_fractional_sea_ratio_without_quantizing() {
    for (label, yaml) in [
        (
            "bbox",
            set_domain_bbox(
                hydrology_yaml("bbox_ratio"),
                112.0,
                115.0,
                21.5,
                23.5,
                Some(0.125),
            )
            .expect("bbox ratio"),
        ),
        (
            "circle",
            set_domain_circle(
                hydrology_yaml("circle_ratio"),
                113.0,
                22.0,
                100.0,
                Some(0.125),
            )
            .expect("circle ratio"),
        ),
        (
            "shapefile",
            set_domain_shapefile(
                hydrology_yaml("shapefile_ratio"),
                "input/watershed.shp".to_string(),
                Some(0.125),
            )
            .expect("shapefile ratio"),
        ),
        (
            "close",
            set_domain_close(
                hydrology_yaml("close_ratio"),
                "input/domain.nc".to_string(),
                "netcdf".to_string(),
                Some(0.125),
            )
            .expect("close ratio"),
        ),
    ] {
        let summary = project_summary(validate_project(yaml).expect("canonical yaml"))
            .unwrap_or_else(|err| panic!("{label}: {err}"));
        assert_eq!(summary.sea_ratio, Some(0.125), "{label}");
    }
}

#[test]
fn set_domain_close_rejects_format_extension_mismatch() {
    let err = set_domain_close(
        hydrology_yaml("close_format_mismatch"),
        "input/ocean-domain.nml".to_string(),
        "netcdf".to_string(),
        Some(0.375),
    )
    .expect_err("close domain format must match the selected path extension");
    assert!(
        err.contains("close domain path extension does not match its format"),
        "{err}"
    );
}

#[test]
fn set_domain_circle_sets_regional_circle_default_sea_ratio_and_clears_lepp() {
    let mut cfg = ProjectConfig::scaffold(
        "circle_domain",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Global,
        ResolutionSpec::Nxp(80),
    );
    cfg.refinement.enabled = true;
    cfg.refinement.max_passes = 1;
    cfg.refinement.specified_circle = Some(earthmesh_project::SpecifiedCircleRefinements::One(
        earthmesh_project::SpecifiedCircleRefinement {
            lon: 113.0,
            lat: 22.0,
            radius_km: 80.0,
        },
    ));
    cfg.quality.lepp_post_quality = Some(earthmesh_project::LeppPostQualityConfig {
        maximum_insertions: 77,
        maximum_edge_km: None,
    });
    let yaml = set_domain_circle(cfg.to_yaml().unwrap(), 113.5, 22.25, 150.0, None)
        .expect("set circle domain");
    let updated = ProjectConfig::from_yaml(&yaml).expect("valid circle yaml");
    assert!(updated.quality.lepp_post_quality.is_none());
    assert!(matches!(
        updated.domain,
        DomainConfig::Regional {
            shape: RegionShape::Circle {
                lon: 113.5,
                lat: 22.25,
                radius_km: 150.0,
            },
            sea_ratio: Some(ratio),
        } if ratio == default_mask_sea_ratio()
    ));
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.domain, "regional");
    assert_eq!(summary.domain_shape, "circle");
    assert_eq!(summary.circle, Some([113.5, 22.25, 150.0]));
    assert_eq!(summary.bbox, None);
    assert_eq!(summary.sea_ratio, Some(default_mask_sea_ratio()));
}

#[test]
fn set_domain_circle_accepts_explicit_sea_ratio_and_global_switch_clears_shape() {
    let yaml = hydrology_yaml("circle_switch");
    let yaml = set_domain_circle(yaml, -60.0, 10.0, 500.0, Some(0.3)).expect("set circle domain");
    let summary = project_summary(yaml.clone()).expect("circle summary");
    assert_eq!(summary.circle, Some([-60.0, 10.0, 500.0]));
    assert_eq!(summary.sea_ratio, Some(0.3));

    let global = set_domain_global(yaml).expect("set global");
    let summary = project_summary(global).expect("global summary");
    assert_eq!(summary.domain, "global");
    assert_eq!(summary.domain_shape, "global");
    assert_eq!(summary.circle, None);
    assert_eq!(summary.sea_ratio, None);
}

#[test]
fn set_domain_circle_rejects_invalid_values() {
    for (lon, lat, radius_km, expected) in [
        (
            f64::NAN,
            22.0,
            100.0,
            "circle coordinates and radius must be finite",
        ),
        (
            181.0,
            22.0,
            100.0,
            "circle longitude must be between -180 and 180",
        ),
        (
            113.0,
            -91.0,
            100.0,
            "circle latitude must be between -90 and 90",
        ),
        (113.0, 22.0, 0.0, "circle radius_km must be > 0"),
        (113.0, 22.0, 11_000.0, "circle radius_km must be <="),
    ] {
        let err = set_domain_circle(hydrology_yaml("invalid_circle"), lon, lat, radius_km, None)
            .unwrap_err();
        assert!(err.contains(expected), "{err}");
    }
}

#[test]
fn set_domain_circle_rejects_invalid_sea_ratio() {
    let yaml = preset_yaml("circle_sea_ratio_test", MeshIntentPreset::CoastalOcean);
    let err = set_domain_circle(yaml, 112.0, 21.5, 100.0, Some(f64::INFINITY)).unwrap_err();
    assert!(err.contains("domain sea_ratio must be finite"));
    let yaml = preset_yaml("circle_sea_ratio_test", MeshIntentPreset::CoastalOcean);
    let err = set_domain_circle(yaml, 112.0, 21.5, 100.0, Some(-0.1)).unwrap_err();
    assert!(err.contains("domain sea_ratio must be between 0 and 1"));
}

#[test]
fn project_summary_reports_regional_sea_ratio() {
    let yaml = preset_yaml("sea_ratio_test", MeshIntentPreset::CoastalOcean);
    let yaml = set_domain_bbox(yaml, 112.0, 115.0, 21.5, 23.5, Some(0.25)).expect("set bbox");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.sea_ratio, Some(0.25));
}
#[test]
fn set_domain_bbox_uses_engine_default_sea_ratio_when_ui_omits_it() {
    let yaml = preset_yaml("default_sea_ratio_test", MeshIntentPreset::CoastalOcean);
    let yaml = set_domain_bbox(yaml, 112.0, 115.0, 21.5, 23.5, None).expect("set bbox");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.sea_ratio, Some(default_mask_sea_ratio()));
}
#[test]
fn project_summary_reports_approx_km_resolution() {
    let yaml = scaffold_project(
        "km_test".to_string(),
        "HydrologyLand".to_string(),
        None,
        Some(100.0),
        None,
    )
    .expect("scaffold project");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.nxp, None);
    assert_eq!(summary.approx_km, Some(100.0));
    assert_eq!(summary.effective_nxp, 81);
}

#[test]
fn project_summary_reports_approx_degree_resolution() {
    let yaml = scaffold_project(
        "degree_test".to_string(),
        "HydrologyLand".to_string(),
        None,
        None,
        Some(100.0 / earthmesh_project::KM_PER_DEGREE_EQUATOR),
    )
    .expect("scaffold project");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.nxp, None);
    assert_eq!(summary.approx_km, None);
    assert_eq!(
        summary.approx_degree,
        Some(100.0 / earthmesh_project::KM_PER_DEGREE_EQUATOR)
    );
    assert_eq!(summary.effective_nxp, 81);
}

#[test]
fn scaffold_project_defaults_to_method_c_100km_nxp() {
    let yaml = scaffold_project(
        "default_resolution".to_string(),
        "HydrologyLand".to_string(),
        None,
        None,
        None,
    )
    .expect("scaffold project");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.nxp, Some(80));
    assert_eq!(summary.effective_nxp, 81);
}

#[test]
fn project_summary_reports_target_cell_and_model_format() {
    let yaml = preset_yaml("ocean_test", MeshIntentPreset::CoastalOcean);
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.cell, "tri");
    assert_eq!(summary.quality_mode, "tri-strict");
    assert_eq!(summary.model_format, "FVCOM");
    let landcover = summary
        .layers
        .iter()
        .find(|layer| layer.id == "landcover")
        .expect("landcover layer");
    assert_eq!(landcover.role_kind, "landcover");
    assert_eq!(landcover.role, "land type");
    let threshold = summary
        .layers
        .iter()
        .find(|layer| layer.role_kind == "threshold")
        .expect("threshold layer");
    assert!(threshold.role.starts_with("threshold · "));
}
#[test]
fn project_summary_reports_hidden_regional_shape() {
    let cfg = circle_project("circle_test");
    let summary = project_summary(cfg.to_yaml().expect("yaml")).expect("summary");
    assert_eq!(summary.domain, "regional");
    assert_eq!(summary.domain_shape, "circle");
    assert_eq!(summary.bbox, None);
    assert_eq!(summary.circle, Some([113.0, 22.5, 100.0]));
    assert_eq!(summary.sea_ratio, None);
}

#[test]
fn validate_project_preserves_circle_domain_and_unexposed_fields() {
    let mut cfg = circle_project("circle_preserve");
    cfg.expert.openmp = Some(3);
    let yaml = validate_project(cfg.to_yaml().unwrap()).expect("validate circle project");
    let reopened = ProjectConfig::from_yaml(&yaml).expect("valid yaml");
    assert_eq!(reopened.domain, cfg.domain);
    assert_eq!(reopened.expert.openmp, Some(3));
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.circle, Some([113.0, 22.5, 100.0]));
}

#[test]
fn set_domain_shapefile_reports_watershed_path() {
    let yaml = hydrology_yaml("watershed_test");
    let yaml = set_domain_shapefile(yaml, "input/watershed.shp".to_string(), Some(0.4))
        .expect("set watershed shapefile");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.domain, "regional");
    assert_eq!(summary.domain_shape, "shapefile");
    assert_eq!(
        summary.watershed_path.as_deref(),
        Some("input/watershed.shp")
    );
    assert_eq!(summary.sea_ratio, Some(0.4));
}

#[test]
fn set_domain_close_reports_mask_source() {
    let yaml = hydrology_yaml("close_test");
    let yaml = set_domain_close(
        yaml,
        "input/Ocean/Ocean_ChinaSea_boundary.nml".to_string(),
        "nml".to_string(),
        Some(0.3),
    )
    .expect("set close domain");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.domain_shape, "close");
    assert_eq!(summary.close_format, Some("nml".to_string()));
    assert_eq!(
        summary.watershed_path,
        Some("input/Ocean/Ocean_ChinaSea_boundary.nml".to_string())
    );
    assert_eq!(summary.sea_ratio, Some(0.3));
}

#[test]
fn shapefile_boundary_geojson_returns_polygon_outline() {
    let root = env::temp_dir().join(format!("earthmesh_studio_shp_geojson_{}", process::id()));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).expect("create root");
    let shp = root.join("watershed.shp");
    write_test_polygon_shp(&shp, &[(0.0, 0.0), (4.0, 0.0), (4.0, 4.0), (0.0, 4.0)]);

    let geojson =
        mesh_runner::shapefile_boundary_geojson(shp.to_string_lossy().into_owned()).unwrap();
    assert_eq!(geojson["type"], "FeatureCollection");
    let features = geojson["features"].as_array().expect("features");
    assert_eq!(features.len(), 1);
    assert_eq!(features[0]["geometry"]["type"], "Polygon");
    assert_eq!(
        features[0]["geometry"]["coordinates"][0]
            .as_array()
            .expect("outer ring")
            .len(),
        5
    );

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn shapefile_boundary_uses_prj_to_convert_web_mercator() {
    let root = env::temp_dir().join(format!("earthmesh_studio_shp_crs_{}", process::id()));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).expect("create root");
    let shp = root.join("projected.shp");
    write_test_polygon_shp(
        &shp,
        &[
            (0.0, 0.0),
            (111_319.490_793, 0.0),
            (111_319.490_793, 111_325.142_866),
            (0.0, 111_325.142_866),
        ],
    );
    assert!(
        mesh_runner::shapefile_boundary_geojson(shp.to_string_lossy().into_owned())
            .unwrap_err()
            .contains(".prj")
    );
    fs::write(
        shp.with_extension("prj"),
        r#"PROJCS["WGS_1984_Web_Mercator_Auxiliary_Sphere"]"#,
    )
    .expect("write prj");

    let geojson =
        mesh_runner::shapefile_boundary_geojson(shp.to_string_lossy().into_owned()).unwrap();
    let ring = geojson["features"][0]["geometry"]["coordinates"][0]
        .as_array()
        .unwrap();
    assert!((ring[2][0].as_f64().unwrap() - 1.0).abs() < 1e-6);
    assert!((ring[2][1].as_f64().unwrap() - 1.0).abs() < 1e-6);
}

fn write_test_polygon_shp(path: &Path, ring: &[(f64, f64)]) {
    let mut points = ring.to_vec();
    points.push(ring[0]);
    let content_bytes = 44 + 4 + points.len() * 16;
    let file_bytes = 100 + 8 + content_bytes;
    let mut out = Vec::with_capacity(file_bytes);

    out.extend(9994_i32.to_be_bytes());
    out.extend([0_u8; 20]);
    out.extend(((file_bytes / 2) as i32).to_be_bytes());
    out.extend(1000_i32.to_le_bytes());
    out.extend(5_i32.to_le_bytes());
    for value in [0.0_f64, 0.0, 4.0, 4.0, 0.0, 0.0, 0.0, 0.0] {
        out.extend(value.to_le_bytes());
    }

    out.extend(1_i32.to_be_bytes());
    out.extend(((content_bytes / 2) as i32).to_be_bytes());
    out.extend(5_i32.to_le_bytes());
    for value in [0.0_f64, 0.0, 4.0, 4.0] {
        out.extend(value.to_le_bytes());
    }
    out.extend(1_i32.to_le_bytes());
    out.extend((points.len() as i32).to_le_bytes());
    out.extend(0_i32.to_le_bytes());
    for (x, y) in points {
        out.extend(x.to_le_bytes());
        out.extend(y.to_le_bytes());
    }
    fs::write(path, out).expect("write test shp");
}
#[test]
fn scaffold_project_rejects_invalid_approx_km() {
    let err = scaffold_project(
        "bad_km".to_string(),
        "HydrologyLand".to_string(),
        None,
        Some(0.0),
        None,
    )
    .unwrap_err();
    assert!(err.contains("target resolution ApproxKm must be > 0"));
    let err = scaffold_project(
        "bad_nxp".to_string(),
        "HydrologyLand".to_string(),
        Some(0),
        None,
        None,
    )
    .unwrap_err();
    assert!(err.contains("target resolution Nxp must be > 0"));
    let err = scaffold_project(
        "bad_intent".to_string(),
        "TypoHydrologyLand".to_string(),
        Some(40),
        None,
        None,
    )
    .unwrap_err();
    assert!(err.contains("unknown mesh intent 'TypoHydrologyLand'"));
}
#[test]
fn set_project_metadata_writes_visible_project_fields() {
    let yaml = hydrology_yaml("old");
    let yaml = set_project_metadata(
        yaml,
        "new".to_string(),
        vec![" Alice ".to_string(), "".to_string()],
        "saved from UI".to_string(),
    )
    .expect("set metadata");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.name, "new");
    assert_eq!(summary.authors, vec!["Alice"]);
    assert_eq!(summary.description, "saved from UI");
}

#[test]
fn set_target_cell_updates_project_cell_shape() {
    let yaml = hydrology_yaml("cell_shape");
    let yaml = set_target_cell(yaml, "tri".to_string()).expect("set cell");
    let summary = project_summary(yaml.clone()).expect("summary");
    assert_eq!(summary.cell, "tri");
    assert_eq!(summary.quality_mode, "tri-strict");
    let yaml = set_target_cell(yaml, "hex".to_string()).expect("set hex cell");
    let summary = project_summary(yaml.clone()).expect("summary");
    assert_eq!(summary.cell, "hex");
    assert_eq!(summary.quality_mode, "hex-cgrid");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("yaml");
    assert_eq!(cfg.target.cell, earthmesh_project::MeshCellKind::Hex);
    assert!(set_target_cell(yaml, "square".to_string()).is_err());
}

#[test]
fn set_expert_updates_custom_overrides() {
    let yaml = hydrology_yaml("expert");
    let yaml = set_expert(
        yaml,
        Some(80),
        Some(4),
        Some(200),
        Some(120),
        Some(2),
        Some(3),
        Some(vec![4, 4, 3]),
        Some(vec![5, 4, 3]),
        Some("linear".to_string()),
        Some(1),
        Some(2),
        Some(0),
        Some(1),
        Some(1.123_456_789_012_3),
        Some(0.031_234_567_890_123),
        Some(true),
        Some(true),
    )
    .expect("set expert");
    let summary = project_summary(yaml.clone()).expect("summary");
    assert_eq!(summary.expert_nxp, Some(80));
    assert_eq!(summary.expert_openmp, Some(4));
    assert_eq!(summary.expert_niter, Some(200));
    assert_eq!(summary.expert_niter_refine, Some(120));
    assert_eq!(summary.expert_max_iter_spc, Some(2));
    assert_eq!(summary.expert_max_iter_cal, Some(3));
    assert_eq!(summary.expert_halo, Some(vec![4, 4, 3]));
    assert_eq!(summary.expert_max_transition_row, Some(vec![5, 4, 3]));
    assert_eq!(summary.expert_set_dis_type, Some("linear".to_string()));
    assert_eq!(summary.expert_num_rc, Some(1));
    assert_eq!(summary.expert_vertex_pretect_layers, Some(2));
    assert_eq!(summary.expert_spring_global_type, Some(0));
    assert_eq!(summary.expert_spring_regional_type, Some(1));
    assert_eq!(summary.expert_beta, Some(1.123_456_789_012_3));
    assert_eq!(summary.expert_relax, Some(0.031_234_567_890_123));
    assert_eq!(summary.expert_weak_concav_eliminate, Some(true));
    assert!(set_expert(
        yaml,
        None,
        None,
        Some(0),
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
    )
    .is_err());
}

#[test]
fn opened_hidden_expert_overrides_survive_the_gui_compose_command_sequence() {
    let mut opened = ProjectConfig::from_yaml(&hydrology_yaml("hidden_expert_roundtrip")).unwrap();
    opened.expert.nxp = Some(96);
    opened.expert.openmp = Some(3);
    opened.expert.niter = Some(321);
    opened.expert.niter_refine = Some(87);
    opened.expert.max_iter_spc = Some(2);
    opened.expert.max_iter_cal = Some(4);
    opened.expert.halo = Some(vec![7, 5, 3]);
    opened.expert.max_transition_row = Some(vec![8, 6, 4]);
    opened.expert.set_dis_type = Some("nonlinear2".to_string());
    opened.expert.num_rc = Some(2);
    opened.expert.vertex_pretect_layers = Some(3);
    opened.expert.spring_global_type = Some(0);
    opened.expert.spring_regional_type = Some(2);
    opened.expert.beta = Some(1.17);
    opened.expert.relax = Some(0.027);
    opened.expert.weak_concav_eliminate = Some(false);
    opened.validate().expect("valid opened expert overrides");
    let expected = opened.expert.clone();

    let fresh = ProjectConfig::scaffold(
        "hidden_expert_roundtrip",
        opened.target.intent,
        opened.domain.clone(),
        opened.target.resolution,
    );
    let preserved = preserve_unexposed_project_fields(
        opened.to_yaml().unwrap(),
        fresh.to_yaml().unwrap(),
        false,
    )
    .unwrap();
    let summary = project_summary(preserved.clone()).unwrap();
    let recomposed = set_expert(
        preserved,
        summary.expert_nxp,
        summary.expert_openmp,
        summary.expert_niter,
        summary.expert_niter_refine,
        summary.expert_max_iter_spc,
        summary.expert_max_iter_cal,
        summary.expert_halo,
        summary.expert_max_transition_row,
        summary.expert_set_dis_type,
        summary.expert_num_rc,
        summary.expert_vertex_pretect_layers,
        summary.expert_spring_global_type,
        summary.expert_spring_regional_type,
        summary.expert_beta,
        summary.expert_relax,
        summary.expert_weak_concav_eliminate,
        summary.expert_isolated_ocean,
    )
    .unwrap();
    let recomposed = ProjectConfig::from_yaml(&recomposed).unwrap();
    assert_eq!(recomposed.expert, expected);

    // `save_project` canonicalizes via from_yaml -> to_yaml before writing.
    // Replaying that exact serialization boundary must not alter hidden fields.
    let saved = recomposed.to_yaml().unwrap();
    let reopened = ProjectConfig::from_yaml(&saved).unwrap();
    assert_eq!(reopened.expert, expected);
}

#[test]
fn close_boundary_command_updates_domain_and_round_trips_through_summary() {
    let yaml = preset_yaml("close_boundary_domain", MeshIntentPreset::CoastalOcean);
    let yaml = set_domain_close(
        yaml,
        "./masks/domain_close.nml".to_string(),
        "nml".to_string(),
        None,
    )
    .expect("set close domain");
    let yaml = set_close_boundary(
        yaml,
        "domain".to_string(),
        "spherical_chaikin".to_string(),
        Some(2),
        None,
        None,
        Some(0.25),
    )
    .expect("set close boundary");

    let cfg = ProjectConfig::from_yaml(&yaml).expect("project");
    let DomainConfig::Regional {
        shape: RegionShape::Close { boundary, .. },
        ..
    } = &cfg.domain
    else {
        panic!("expected close domain");
    };
    assert_eq!(
        boundary,
        &CloseBoundaryMode::SphericalChaikin {
            iterations: 2,
            max_segment_angle_deg: 0.25,
        }
    );
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.domain_close_boundary, Some(boundary.clone()));
}

#[test]
fn close_boundary_command_updates_specified_close_cap() {
    let yaml = preset_yaml("close_boundary_refine", MeshIntentPreset::CoastalOcean);
    let yaml = set_specified_refinement(
        yaml,
        true,
        Some("close".to_string()),
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        Some("./masks/refine_close.nml".to_string()),
        None,
    )
    .expect("set specified close");
    let yaml = set_close_boundary(
        yaml,
        "specified".to_string(),
        "enclosing_cap".to_string(),
        None,
        Some(20.0),
        Some(80.0),
        Some(0.25),
    )
    .expect("set specified cap");

    let summary = project_summary(yaml).expect("summary");
    assert_eq!(
        summary.specified_refine_close_boundary,
        Some(CloseBoundaryMode::EnclosingCap {
            margin_km: 20.0,
            max_radius_deg: 80.0,
            max_segment_angle_deg: 0.25,
        })
    );
}

#[test]
fn a_circle_chain_is_visible_in_the_summary() {
    let yaml = hydrology_yaml("chain_summary");
    let yaml = set_specified_refinement(
        yaml,
        true,
        Some("radius".to_string()),
        Some(113.5),
        Some(22.0),
        Some(80.0),
        None,
        None,
        None,
        None,
        None,
        None,
    )
    .expect("seed one circle");
    // Grow it into a chain the way a project file or the CLI would.
    let mut cfg = earthmesh_project::ProjectConfig::from_yaml(&yaml).expect("parse");
    cfg.refinement.specified_circle =
        Some(earthmesh_project::SpecifiedCircleRefinements::Many(vec![
            earthmesh_project::SpecifiedCircleRefinement {
                lon: 113.5,
                lat: 22.0,
                radius_km: 80.0,
            },
            earthmesh_project::SpecifiedCircleRefinement {
                lon: 115.0,
                lat: 22.6,
                radius_km: 80.0,
            },
        ]));
    let chained = cfg.to_yaml().expect("chain yaml");

    let summary = project_summary(chained.clone()).expect("summary");
    assert!(summary.specified_refine_enabled);
    assert_eq!(summary.specified_refine_circle_count, 2);
    assert_eq!(summary.specified_refine_lon, Some(113.5));

    // Open -> save/run sends the unchanged visible head back through the one-circle
    // command; that must keep the hidden tail.
    let saved = set_specified_refinement(
        chained.clone(),
        true,
        Some("radius".to_string()),
        Some(113.5),
        Some(22.0),
        Some(80.0),
        None,
        None,
        None,
        None,
        None,
        None,
    )
    .expect("unchanged chain head preserves the chain");
    let saved = ProjectConfig::from_yaml(&saved).expect("saved yaml");
    assert_eq!(
        saved
            .refinement
            .specified_circle
            .as_ref()
            .unwrap()
            .as_slice()
            .len(),
        2
    );

    // The single-circle control must not silently drop the second member.
    let error = set_specified_refinement(
        chained,
        true,
        Some("radius".to_string()),
        Some(120.0),
        Some(20.0),
        Some(50.0),
        None,
        None,
        None,
        None,
        None,
        None,
    )
    .expect_err("editing a chain through the single-circle control must fail");
    assert!(error.contains("chain of 2 circles"), "got {error}");
}

#[test]
fn set_specified_refinement_updates_project() {
    let yaml = hydrology_yaml("specified_refine");
    let yaml = set_specified_refinement(
        yaml,
        true,
        Some("radius".to_string()),
        Some(113.5),
        Some(22.0),
        Some(80.0),
        None,
        None,
        None,
        None,
        None,
        None,
    )
    .expect("set specified refinement");
    let summary = project_summary(yaml.clone()).expect("summary");
    assert!(summary.specified_refine_enabled);
    assert_eq!(summary.specified_refine_kind, "radius");
    assert_eq!(summary.specified_refine_lon, Some(113.5));
    assert_eq!(summary.specified_refine_lat, Some(22.0));
    assert_eq!(summary.specified_refine_radius_km, Some(80.0));
    assert_eq!(summary.specified_refine_circle_count, 1);
    assert!(set_specified_refinement(
        yaml,
        true,
        Some("radius".to_string()),
        Some(181.0),
        Some(22.0),
        Some(80.0),
        None,
        None,
        None,
        None,
        None,
        None,
    )
    .is_err());
}

#[test]
fn specified_refinement_does_not_replace_missing_geometry_with_defaults() {
    let yaml = hydrology_yaml("specified_missing_geometry");
    let circle = set_specified_refinement(
        yaml.clone(),
        true,
        Some("radius".to_string()),
        None,
        Some(22.0),
        Some(80.0),
        None,
        None,
        None,
        None,
        None,
        None,
    )
    .expect_err("missing circle longitude must not become zero");
    assert!(circle.contains("longitude is required"), "{circle}");

    let bbox = set_specified_refinement(
        yaml,
        true,
        Some("bbox".to_string()),
        None,
        None,
        None,
        None,
        Some(115.0),
        Some(21.0),
        Some(24.0),
        None,
        None,
    )
    .expect_err("missing bbox west longitude must not become zero");
    assert!(bbox.contains("west longitude is required"), "{bbox}");
}

#[test]
fn set_specified_refinement_accepts_bbox_region() {
    let yaml = hydrology_yaml("specified_refine_bbox");
    let yaml = set_specified_refinement(
        yaml,
        true,
        Some("bbox".to_string()),
        None,
        None,
        None,
        Some(112.0),
        Some(115.0),
        Some(21.0),
        Some(24.0),
        None,
        None,
    )
    .expect("set specified bbox refinement");
    let summary = project_summary(yaml.clone()).expect("summary");
    assert!(summary.specified_refine_enabled);
    assert_eq!(summary.specified_refine_kind, "bbox");
    assert_eq!(
        summary.specified_refine_bbox,
        Some([112.0, 115.0, 21.0, 24.0])
    );
    let antimeridian = set_specified_refinement(
        yaml,
        true,
        Some("bbox".to_string()),
        None,
        None,
        None,
        Some(170.0),
        Some(-170.0),
        Some(21.0),
        Some(24.0),
        None,
        None,
    )
    .expect("set antimeridian specified bbox refinement");
    let summary = project_summary(antimeridian).expect("summary");
    assert_eq!(
        summary.specified_refine_bbox,
        Some([170.0, -170.0, 21.0, 24.0])
    );
}

#[test]
fn point_radius_is_the_default_route_and_the_h_field_is_opt_in() {
    // The panel has to say which backend the run will actually use. Reporting
    // the h-field's defaults for a project that never asked for it would
    // describe settings the run ignores.
    let mut base = circle_project("route_default");
    base.refinement.enabled = true;
    base.refinement.max_passes = 1;
    base.refinement.specified_circle = Some(earthmesh_project::SpecifiedCircleRefinements::One(
        earthmesh_project::SpecifiedCircleRefinement {
            lon: 113.0,
            lat: 22.0,
            radius_km: 80.0,
        },
    ));
    let yaml = base.to_yaml().expect("yaml");
    let summary = project_summary(yaml.clone()).expect("summary");
    assert!(!summary.hfield_enabled);
    assert!(summary.adaptive_enabled);
    assert!(
        !summary.adaptive_coastline,
        "the coast is chased only when asked"
    );
    let lowered = ProjectConfig::from_yaml(&yaml).expect("yaml").lower();
    let nml = lowered.to_namelist();
    assert!(nml.contains("&adaptive"), "{nml}");
    assert!(!nml.contains("&hfield"), "{nml}");

    // Asking for the h-field moves the run onto it, and the panel follows.
    let mut project = ProjectConfig::from_yaml(&yaml).expect("yaml");
    project.refinement.hfield = Some(earthmesh_project::HfieldRefinementRecipe::default());
    let with_hfield = project.to_yaml().expect("yaml");
    let summary = project_summary(with_hfield.clone()).expect("summary");
    assert!(summary.hfield_enabled);
    assert!(!summary.adaptive_enabled);
    let nml = ProjectConfig::from_yaml(&with_hfield)
        .expect("yaml")
        .lower()
        .to_namelist();
    assert!(nml.contains("&hfield"), "{nml}");
    assert!(!nml.contains("&adaptive"), "{nml}");

    let yaml =
        set_hfield_refinement(with_hfield, false, None, None, None).expect("discrete hfield off");
    let summary = project_summary(yaml.clone()).expect("summary");
    assert!(!summary.hfield_enabled);
    let lowered = ProjectConfig::from_yaml(&yaml).expect("yaml").lower();
    assert!(!lowered.to_namelist().contains("&hfield"));
}

#[test]
fn hfield_origin_survives_opened_project_compose_and_canonical_save() {
    let mut base = circle_project("opened_hfield_origin");
    base.refinement.hfield = Some(earthmesh_project::HfieldRefinementRecipe {
        enabled: true,
        g: 0.15,
        max_level: 3,
        base_m: Some(12_000.0),
        origin_lon: Some(123.5),
        origin_lat: Some(-31.25),
        nlon: Some(1440),
        nlat: Some(720),
    });
    base.refinement.adaptive = Some(earthmesh_project::AdaptiveRefinementRecipe {
        enabled: true,
        max_level: 2,
        base_m: Some(9_000.0),
        coastline: false,
    });
    base.refinement.method_c = earthmesh_project::MethodCRefinementRecipe {
        max_cycles: 123,
        ..Default::default()
    };
    let edited = ProjectConfig::scaffold(
        "edited_hfield_origin",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Global,
        ResolutionSpec::Nxp(80),
    );

    let composed = preserve_unexposed_project_fields(
        base.to_yaml().expect("base yaml"),
        edited.to_yaml().expect("edited yaml"),
        true,
    )
    .expect("preserve hidden h-field origin");
    let composed = set_hfield_refinement(composed, true, Some(0.25), Some(4), Some(10_000.0))
        .expect("apply visible h-field edits");
    let saved = validate_project(composed).expect("canonical save serialization");
    let recipe = ProjectConfig::from_yaml(&saved)
        .expect("saved yaml")
        .refinement
        .hfield
        .expect("h-field recipe");

    assert_eq!(recipe.g, 0.25);
    assert_eq!(recipe.max_level, 4);
    assert_eq!(recipe.base_m, Some(10_000.0));
    assert_eq!(recipe.origin_lon, Some(123.5));
    assert_eq!(recipe.origin_lat, Some(-31.25));
    assert_eq!(recipe.nlon, Some(1440));
    assert_eq!(recipe.nlat, Some(720));
    let saved = ProjectConfig::from_yaml(&saved).expect("saved yaml");
    assert_eq!(saved.refinement.adaptive.unwrap().base_m, Some(9_000.0));
    assert_eq!(saved.refinement.method_c.max_cycles, 123);
}

#[test]
fn hidden_lepp_post_quality_survives_compatible_open_compose_only() {
    let mut base = ProjectConfig::scaffold(
        "opened_lepp_quality",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Global,
        ResolutionSpec::Nxp(80),
    );
    base.refinement.enabled = true;
    base.refinement.max_passes = 1;
    base.refinement.threshold_enabled = false;
    base.refinement.specified_circle = Some(earthmesh_project::SpecifiedCircleRefinements::One(
        earthmesh_project::SpecifiedCircleRefinement {
            lon: 113.0,
            lat: 22.0,
            radius_km: 80.0,
        },
    ));
    base.refinement.backend = earthmesh_project::RefinementBackend::MethodC;
    base.quality.lepp_post_quality = Some(earthmesh_project::LeppPostQualityConfig {
        maximum_insertions: 77,
        maximum_edge_km: Some(42.0),
    });
    let base_yaml = base.to_yaml().expect("base yaml");
    let edited = ProjectConfig::scaffold(
        "edited_lepp_quality",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Global,
        ResolutionSpec::Nxp(80),
    );

    let yaml = preserve_unexposed_project_fields(
        base_yaml.clone(),
        edited.to_yaml().expect("edited yaml"),
        true,
    )
    .expect("preserve project fields");
    let yaml = set_refinement(yaml, true, false, 1).expect("set visible refinement");
    let yaml = set_adaptive_refinement(yaml, true, Some(1), Some(false)).expect("adaptive route");
    let yaml = set_hfield_refinement(yaml, false, None, None, None).expect("h-field off");
    let yaml = set_refinement_backend(yaml, "method_c".to_string()).expect("method-c backend");
    let yaml = preserve_unexposed_quality_fields(base_yaml, yaml).expect("preserve hidden lepp");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("valid composed yaml");
    assert_eq!(
        cfg.quality.lepp_post_quality.unwrap().maximum_insertions,
        77
    );
}

#[test]
fn an_opened_domain_export_policy_survives_a_save_while_it_stays_valid() {
    let mut base = ProjectConfig::scaffold(
        "opened_domain_export",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Global,
        ResolutionSpec::Nxp(80),
    );
    base.refinement.backend = earthmesh_project::RefinementBackend::Certified;
    base.quality.quality_policy = earthmesh_project::QualityPolicy::DomainExport;
    base.quality.spatial_quality_domain = Some(earthmesh_project::SpatialQualityDomain {
        spec: earthmesh_project::SpatialQualityDomainSpec::Region {
            source: earthmesh_project::DomainSource {
                content_sha256: "ab".repeat(32),
                variable: Some("land_fraction".into()),
                classification: Some("fraction_ge_0_5".into()),
                part_sha256: vec!["cd".repeat(32)],
                has_holes: false,
                crosses_antimeridian: false,
                includes_north_pole: false,
                includes_south_pole: false,
            },
            boundary_protection: earthmesh_project::DistanceSpec::GraphRings(2),
            export_halo: earthmesh_project::DistanceSpec::GraphRings(3),
        },
        critical_features: Vec::new(),
        working_halo: earthmesh_project::DistanceSpec::GraphRings(5),
    });
    base.validate().expect("the opened project is valid");
    let base_yaml = base.to_yaml().expect("base yaml");

    // Studio composes from a scaffold, so the policy comes back as the default.
    let mut composed = base.clone();
    composed.quality.quality_policy = earthmesh_project::QualityPolicy::default();
    composed.quality.spatial_quality_domain = None;
    let yaml = preserve_unexposed_quality_fields(base_yaml.clone(), composed.to_yaml().unwrap())
        .expect("preserve");
    assert_eq!(
        ProjectConfig::from_yaml(&yaml)
            .unwrap()
            .quality
            .quality_policy,
        earthmesh_project::QualityPolicy::DomainExport
    );

    // Leaving the certified backend makes domain_export invalid: not restored.
    let mut switched = composed.clone();
    switched.refinement.backend = earthmesh_project::RefinementBackend::MethodC;
    let yaml = preserve_unexposed_quality_fields(base_yaml, switched.to_yaml().unwrap())
        .expect("preserve");
    assert_eq!(
        ProjectConfig::from_yaml(&yaml)
            .unwrap()
            .quality
            .quality_policy,
        earthmesh_project::QualityPolicy::default()
    );
}

#[test]
fn incompatible_visible_choices_drop_hidden_lepp_post_quality() {
    let mut base = ProjectConfig::scaffold(
        "opened_lepp_quality_drop",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Global,
        ResolutionSpec::Nxp(80),
    );
    base.refinement.enabled = true;
    base.refinement.max_passes = 1;
    base.refinement.specified_circle = Some(earthmesh_project::SpecifiedCircleRefinements::One(
        earthmesh_project::SpecifiedCircleRefinement {
            lon: 113.0,
            lat: 22.0,
            radius_km: 80.0,
        },
    ));
    base.quality.lepp_post_quality = Some(earthmesh_project::LeppPostQualityConfig {
        maximum_insertions: 77,
        maximum_edge_km: None,
    });
    let yaml = base.to_yaml().expect("base yaml");

    let regional = set_domain_bbox(yaml.clone(), 112.0, 115.0, 21.0, 24.0, None)
        .expect("regional domain drops incompatible hidden LEPP repair");
    assert!(ProjectConfig::from_yaml(&regional)
        .unwrap()
        .quality
        .lepp_post_quality
        .is_none());

    let red_green = set_refinement_backend(yaml, "red_green".to_string())
        .expect("red-green backend drops incompatible hidden LEPP repair");
    assert!(ProjectConfig::from_yaml(&red_green)
        .unwrap()
        .quality
        .lepp_post_quality
        .is_none());

    let disabled = set_refinement(base.to_yaml().unwrap(), false, false, 0)
        .expect("disabling refinement drops incompatible hidden LEPP repair");
    assert!(ProjectConfig::from_yaml(&disabled)
        .unwrap()
        .quality
        .lepp_post_quality
        .is_none());
}

#[test]
fn set_hfield_refinement_rejects_invalid_explicit_base_size() {
    for invalid in [0.0, -1.0, f64::NAN, f64::INFINITY] {
        let error = set_hfield_refinement(
            hydrology_yaml("invalid_hfield_base"),
            true,
            None,
            None,
            Some(invalid),
        )
        .expect_err("invalid explicit base_m must not be converted to automatic sizing");
        assert!(error.contains("h-field base_m must be positive"), "{error}");
    }
}

#[test]
fn set_specified_refinement_accepts_close_shapefile() {
    let yaml = set_specified_refinement(
        hydrology_yaml("specified_refine_close"),
        true,
        Some("close".to_string()),
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        Some("input/region.shp".to_string()),
        None,
    )
    .expect("set specified close shapefile");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(
        summary.specified_refine_path,
        Some("input/region.shp".to_string())
    );
}

#[test]
fn preserve_unexposed_project_fields_keeps_supported_hidden_opened_config() {
    let mut base = circle_project("opened");
    base.metadata.authors = vec!["EarthMesh team".to_string()];
    base.metadata.description = "advanced settings".to_string();
    base.target.kind = earthmesh_project::MeshDomainKind::Ocean;
    base.target.cell = earthmesh_project::MeshCellKind::Tri;
    base.target.model_format = earthmesh_project::ModelFormat::Fvcom;
    base.refinement.enabled = false;
    base.refinement.max_passes = 0;
    base.expert.openmp = Some(8);
    base.data_layers.push(earthmesh_project::ProjectDataLayer {
        id: "custom_threshold".to_string(),
        role: ProjectLayerRole::Threshold(earthmesh_project::ThresholdField::Lai),
        path: String::new(),
        enabled: false,
        threshold_value: None,
    });
    let mut edited = ProjectConfig::scaffold(
        "edited",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Global,
        ResolutionSpec::Nxp(80),
    );
    edited.refinement.enabled = false;
    edited.refinement.max_passes = 0;
    let merged = preserve_unexposed_project_fields(
        base.to_yaml().expect("base yaml"),
        edited.to_yaml().expect("edited yaml"),
        true,
    )
    .expect("preserve hidden fields");
    let merged = ProjectConfig::from_yaml(&merged).expect("merged yaml");
    assert_eq!(merged.metadata.name, "edited");
    assert_eq!(merged.target.resolution, ResolutionSpec::Nxp(80));
    assert_eq!(merged.target.cell, earthmesh_project::MeshCellKind::Tri);
    assert_eq!(
        merged.target.model_format,
        earthmesh_project::ModelFormat::Fvcom
    );
    assert_eq!(merged.expert.openmp, Some(8));
    assert!(merged.hydro_coast.is_none());
    assert!(merged.coupling.is_none());
    assert!(matches!(
        merged.domain,
        DomainConfig::Regional {
            shape: RegionShape::Circle { .. },
            ..
        }
    ));
    assert!(merged
        .data_layers
        .iter()
        .any(|layer| layer.id == "custom_threshold"));
}

fn active_threshold_region_opened_yaml(name: &str) -> String {
    let yaml = set_layer_path(
        hydrology_yaml(name),
        "lai".to_string(),
        "/opened/lai.nc".to_string(),
        true,
    )
    .expect("opened LAI threshold source");
    let yaml = set_threshold_criterion(yaml, "lai_std".to_string(), true, Some(7.5))
        .expect("opened LAI std criterion");
    let mut cfg = ProjectConfig::from_yaml(&yaml).expect("opened threshold project");
    cfg.refinement.threshold_region = Some(RegionShape::Close {
        path: "hidden/active_threshold_region.nml".to_string(),
        format: CloseMaskFormat::Nml,
        boundary: CloseBoundaryMode::Polyline,
    });
    let yaml = cfg.to_yaml().expect("dormant threshold region yaml");
    let yaml = set_refinement_backend(yaml, "certified".to_string()).expect("opened CMRC backend");
    let yaml = set_refinement(yaml, true, true, 1).expect("opened active threshold region");
    ProjectConfig::from_yaml(&yaml)
        .expect("active threshold region base")
        .to_yaml()
        .expect("active threshold region yaml")
}

fn preserved_active_threshold_region_compose_base(name: &str) -> String {
    let opened_yaml = active_threshold_region_opened_yaml(name);
    let scaffold = ProjectConfig::scaffold(
        name,
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Regional {
            shape: RegionShape::Bbox {
                w: 108.0,
                e: 120.0,
                s: 18.0,
                n: 26.0,
            },
            sea_ratio: None,
        },
        ResolutionSpec::Nxp(40),
    );
    let yaml = preserve_unexposed_project_fields(
        opened_yaml,
        scaffold.to_yaml().expect("scaffold yaml"),
        false,
    )
    .expect("preserve active threshold region while dormant");
    set_layer_path(yaml, "lai".to_string(), "/opened/lai.nc".to_string(), true)
        .expect("replay visible LAI source")
}

#[test]
fn active_threshold_region_replays_through_cmrc_backend_before_enable() {
    let yaml = preserved_active_threshold_region_compose_base("active_region_cmrc_replay");
    assert!(
        set_refinement(yaml.clone(), true, true, 1).is_err(),
        "the former enable-before-route order must not bypass admission"
    );
    let yaml = set_adaptive_refinement(yaml, false, None, None).expect("adaptive off");
    let yaml = set_hfield_refinement(yaml, false, None, None, None).expect("h-field off");
    let yaml = set_refinement_backend(yaml, "certified".to_string()).expect("CMRC backend");
    let yaml = set_refinement(yaml, true, true, 1).expect("activate threshold region");
    let saved = validate_project(yaml).expect("canonical save serialization");
    let cfg = ProjectConfig::from_yaml(&saved).expect("saved yaml");

    assert_eq!(
        cfg.refinement.backend,
        earthmesh_project::RefinementBackend::Certified
    );
    assert!(cfg.refinement.enabled);
    assert!(cfg.refinement.threshold_enabled);
    assert!(matches!(
        cfg.refinement.threshold_region,
        Some(RegionShape::Close { .. })
    ));
    assert!(cfg
        .refinement
        .threshold_criteria
        .iter()
        .any(|criterion| criterion.id == "lai_std" && criterion.enabled));
}

#[test]
fn active_threshold_region_replays_through_canonical_method_c_hfield_before_enable() {
    let yaml = preserved_active_threshold_region_compose_base("active_region_hfield_replay");
    let yaml = set_adaptive_refinement(yaml, false, None, None).expect("adaptive off");
    let yaml = set_hfield_refinement(yaml, true, Some(0.25), Some(4), Some(10_000.0))
        .expect("h-field route before activation");
    let yaml = set_refinement_backend(yaml, "method_c".to_string()).expect("canonical Method-C");
    let yaml = set_refinement(yaml, true, true, 1).expect("activate threshold region");
    let saved = validate_project(yaml).expect("canonical save serialization");
    let cfg = ProjectConfig::from_yaml(&saved).expect("saved yaml");

    assert_eq!(
        cfg.refinement.backend,
        earthmesh_project::RefinementBackend::MethodC
    );
    assert_eq!(
        cfg.refinement.method_c.algorithm,
        earthmesh_project::MethodCAlgorithm::Canonical
    );
    assert!(cfg
        .refinement
        .hfield
        .as_ref()
        .is_some_and(|hfield| hfield.enabled));
    assert!(cfg.refinement.enabled);
    assert!(cfg.refinement.threshold_enabled);
    assert!(matches!(
        cfg.refinement.threshold_region,
        Some(RegionShape::Close { .. })
    ));
}

#[test]
fn active_threshold_region_replays_through_adaptive_backends_before_enable() {
    for (name, backend, expected_backend, expected_algorithm) in [
        (
            "red_green",
            "red_green",
            earthmesh_project::RefinementBackend::RedGreen,
            earthmesh_project::MethodCAlgorithm::Canonical,
        ),
        (
            "lepp_delaunay",
            "lepp_delaunay",
            earthmesh_project::RefinementBackend::MethodC,
            earthmesh_project::MethodCAlgorithm::LeppDelaunay,
        ),
    ] {
        let yaml = preserved_active_threshold_region_compose_base(&format!(
            "active_region_{name}_adaptive_replay"
        ));
        let yaml = set_adaptive_refinement(yaml, true, Some(2), Some(true))
            .unwrap_or_else(|error| panic!("{name}: adaptive route before activation: {error}"));
        let yaml = set_hfield_refinement(yaml, false, None, None, None)
            .unwrap_or_else(|error| panic!("{name}: h-field off replay: {error}"));
        let yaml = set_refinement_backend(yaml, backend.to_string())
            .unwrap_or_else(|error| panic!("{name}: backend before activation: {error}"));
        let yaml = set_refinement(yaml, true, true, 1)
            .unwrap_or_else(|error| panic!("{name}: activate threshold region: {error}"));
        let saved = validate_project(yaml)
            .unwrap_or_else(|error| panic!("{name}: canonical save serialization: {error}"));
        let cfg = ProjectConfig::from_yaml(&saved).expect("saved yaml");

        assert_eq!(cfg.refinement.backend, expected_backend, "{name}");
        assert_eq!(
            cfg.refinement.method_c.algorithm, expected_algorithm,
            "{name}"
        );
        assert!(
            cfg.refinement
                .adaptive
                .as_ref()
                .is_some_and(|adaptive| adaptive.enabled),
            "{name}: adaptive route should remain enabled"
        );
        assert!(
            cfg.refinement
                .hfield
                .as_ref()
                .is_none_or(|hfield| !hfield.enabled),
            "{name}: h-field must stay inactive for adaptive replay"
        );
        assert!(cfg.refinement.enabled, "{name}");
        assert!(cfg.refinement.threshold_enabled, "{name}");
        assert!(matches!(
            cfg.refinement.threshold_region,
            Some(RegionShape::Close { .. })
        ));
    }
}

#[test]
fn active_threshold_region_rejects_adaptive_backends_when_adaptive_is_off() {
    for backend in ["red_green", "lepp_delaunay"] {
        let yaml = preserved_active_threshold_region_compose_base(&format!(
            "active_region_{backend}_adaptive_off_replay"
        ));
        let yaml = set_adaptive_refinement(yaml, false, None, None)
            .unwrap_or_else(|error| panic!("{backend}: adaptive off replay: {error}"));
        let yaml = set_hfield_refinement(yaml, false, None, None, None)
            .unwrap_or_else(|error| panic!("{backend}: h-field off replay: {error}"));
        let yaml = set_refinement_backend(yaml, backend.to_string())
            .unwrap_or_else(|error| panic!("{backend}: backend before activation: {error}"));
        let error = set_refinement(yaml, true, true, 1)
            .expect_err("activation must reject adaptive backend with adaptive off");

        assert!(
            error.contains("refinement.threshold_region"),
            "{backend}: {error}"
        );
        assert!(error.contains("adaptive"), "{backend}: {error}");
    }
}

#[test]
fn dormant_threshold_region_survives_gui_compose_visible_edit_and_save() {
    let mut opened = circle_project("hidden_threshold_region_roundtrip");
    opened.refinement.threshold_enabled = false;
    opened.refinement.threshold_region = Some(RegionShape::Close {
        path: "hidden/threshold_region.nml".to_string(),
        format: CloseMaskFormat::Nml,
        boundary: CloseBoundaryMode::Polyline,
    });
    opened
        .refinement
        .threshold_criteria
        .push(ThresholdCriterionConfig {
            id: "lai_std".to_string(),
            enabled: false,
            value: Some(1.25),
        });
    opened.expert.openmp = Some(2);
    opened
        .validate()
        .expect("dormant threshold region is valid");

    let visible_edit = set_domain_bbox(
        ProjectConfig::scaffold(
            "hidden_threshold_region_roundtrip",
            opened.target.intent,
            opened.domain.clone(),
            opened.target.resolution,
        )
        .to_yaml()
        .unwrap(),
        108.0,
        120.0,
        18.0,
        26.0,
        None,
    )
    .expect("visible bbox edit");
    let composed =
        preserve_unexposed_project_fields(opened.to_yaml().unwrap(), visible_edit, false)
            .expect("compose preserves hidden threshold region");
    let recomposed = set_refinement(composed, false, false, 0).expect("visible refinement edit");
    let saved = validate_project(recomposed).expect("canonical save serialization");
    let reopened = ProjectConfig::from_yaml(&saved).expect("saved yaml");

    assert_eq!(
        reopened.refinement.threshold_region,
        opened.refinement.threshold_region
    );
    assert!(!reopened.refinement.threshold_enabled);
    assert_eq!(
        reopened.refinement.threshold_criteria,
        opened.refinement.threshold_criteria
    );
    assert_eq!(reopened.expert.openmp, Some(2));
    let DomainConfig::Regional {
        shape: RegionShape::Bbox { w, e, s, n },
        ..
    } = reopened.domain
    else {
        panic!("visible bbox edit must win over hidden opened circle");
    };
    assert_eq!((w, e, s, n), (108.0, 120.0, 18.0, 26.0));
}

#[test]
fn hidden_circle_round_trip_preserves_hydro_config_after_global_scaffold() {
    let mut base = circle_project("opened");
    base.hydro_coast = Some(
        serde_json::from_value(serde_json::json!({"merit_root": "/data/merit"}))
            .expect("hydro config"),
    );
    let edited = ProjectConfig::scaffold(
        "saved",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Global,
        ResolutionSpec::Nxp(80),
    );
    let merged = preserve_unexposed_project_fields(
        base.to_yaml().expect("base yaml"),
        edited.to_yaml().expect("scaffold yaml"),
        true,
    )
    .expect("preserve hidden circle");
    let merged = ProjectConfig::from_yaml(&merged).expect("merged yaml");
    assert!(matches!(
        merged.domain,
        DomainConfig::Regional {
            shape: RegionShape::Circle { .. },
            ..
        }
    ));
    assert_eq!(merged.hydro_coast.unwrap().merit_root, "/data/merit");
}

#[test]
fn preserve_unexposed_project_fields_keeps_user_bbox_edit_over_hidden_circle() {
    let base = circle_project("opened");
    let edited = ProjectConfig::scaffold(
        "edited",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Regional {
            shape: RegionShape::Bbox {
                w: 108.0,
                e: 120.0,
                s: 18.0,
                n: 26.0,
            },
            sea_ratio: Some(0.25),
        },
        ResolutionSpec::Nxp(80),
    );
    let merged = preserve_unexposed_project_fields(
        base.to_yaml().expect("base yaml"),
        edited.to_yaml().expect("edited yaml"),
        true,
    )
    .expect("preserve hidden fields");
    let merged = ProjectConfig::from_yaml(&merged).expect("merged yaml");
    assert!(matches!(
        merged.domain,
        DomainConfig::Regional {
            shape: RegionShape::Bbox { .. },
            sea_ratio: Some(0.25),
        }
    ));
}
#[test]
fn preserve_unexposed_project_fields_allows_global_override_of_hidden_circle() {
    let base = circle_project("opened");
    let edited = ProjectConfig::scaffold(
        "edited",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Global,
        ResolutionSpec::Nxp(80),
    );
    let merged = preserve_unexposed_project_fields(
        base.to_yaml().expect("base yaml"),
        edited.to_yaml().expect("edited yaml"),
        false,
    )
    .expect("preserve hidden fields");
    let merged = ProjectConfig::from_yaml(&merged).expect("merged yaml");
    assert!(matches!(merged.domain, DomainConfig::Global));
}
#[test]
fn set_layer_path_rejects_enabled_empty_path() {
    let yaml = set_refinement(hydrology_yaml("layer_test"), false, true, 0)
        .expect("disable refinement before removing its last source");
    let err = set_layer_path(yaml.clone(), "lai".to_string(), "".to_string(), true).unwrap_err();
    assert!(err.contains("data layer 'lai' is enabled but has no path"));
    let yaml = set_layer_path(yaml, "lai".to_string(), "".to_string(), false)
        .expect("disabled empty path is allowed");
    assert!(yaml.contains("enabled: false"));
}

#[test]
fn switching_threshold_sources_in_both_directions_is_atomic() {
    let mut cfg = ProjectConfig::from_yaml(&hydrology_yaml("exclusive_threshold_source")).unwrap();
    cfg.data_layers.push(ProjectDataLayer {
        id: "custom_lai".to_string(),
        role: ProjectLayerRole::Threshold(ThresholdField::Lai),
        path: "/old/custom_lai.nc".to_string(),
        enabled: false,
        threshold_value: Some(2.0),
    });
    let yaml = set_layer_path(
        cfg.to_yaml().unwrap(),
        "lai".to_string(),
        "/data/canonical_lai.nc".to_string(),
        true,
    )
    .unwrap();
    let yaml = set_layer_path(
        yaml,
        "custom_lai".to_string(),
        "/data/custom_lai.nc".to_string(),
        true,
    )
    .expect("custom source replaces canonical source atomically");
    let cfg = ProjectConfig::from_yaml(&yaml).unwrap();
    assert!(
        !cfg.data_layers
            .iter()
            .find(|l| l.id == "lai")
            .unwrap()
            .enabled
    );
    assert!(
        cfg.data_layers
            .iter()
            .find(|l| l.id == "custom_lai")
            .unwrap()
            .enabled
    );
    let summary = project_summary(yaml).unwrap();
    assert_eq!(
        summary
            .threshold_criteria
            .iter()
            .find(|criterion| criterion.id == "lai_mean")
            .unwrap()
            .source_id,
        "custom_lai"
    );

    let yaml = set_layer_path(
        cfg.to_yaml().unwrap(),
        "lai".to_string(),
        "/data/canonical_lai-v2.nc".to_string(),
        true,
    )
    .expect("canonical source replaces custom source atomically");
    let cfg = ProjectConfig::from_yaml(&yaml).unwrap();
    assert!(
        cfg.data_layers
            .iter()
            .find(|l| l.id == "lai")
            .unwrap()
            .enabled
    );
    assert!(
        !cfg.data_layers
            .iter()
            .find(|l| l.id == "custom_lai")
            .unwrap()
            .enabled
    );
    let summary = project_summary(yaml).unwrap();
    assert_eq!(
        summary
            .threshold_criteria
            .iter()
            .find(|criterion| criterion.id == "lai_mean")
            .unwrap()
            .source_id,
        "lai"
    );
}

#[test]
fn switching_landtype_sources_in_both_directions_keeps_one_mask_source() {
    let mut cfg = ProjectConfig::from_yaml(&hydrology_yaml("exclusive_landtype_source")).unwrap();
    cfg.data_layers.push(ProjectDataLayer {
        id: "custom_landcover".to_string(),
        role: ProjectLayerRole::LandType,
        path: "/old/custom_landcover.nc".to_string(),
        enabled: false,
        threshold_value: None,
    });

    let yaml = set_layer_path(
        cfg.to_yaml().unwrap(),
        "custom_landcover".to_string(),
        "/data/custom_landcover.nc".to_string(),
        true,
    )
    .expect("custom LandType source replaces canonical source atomically");
    let cfg = ProjectConfig::from_yaml(&yaml).unwrap();
    assert_eq!(
        cfg.data_layers
            .iter()
            .filter(|layer| layer.role == ProjectLayerRole::LandType && layer.enabled)
            .map(|layer| layer.id.as_str())
            .collect::<Vec<_>>(),
        vec!["custom_landcover"]
    );
    assert_eq!(
        cfg.effective_landcover_criterion().unwrap().source_layer_id,
        "custom_landcover"
    );

    let yaml = set_layer_path(
        cfg.to_yaml().unwrap(),
        "landcover".to_string(),
        "/data/canonical_landcover.nc".to_string(),
        true,
    )
    .expect("canonical LandType source replaces custom source atomically");
    let cfg = ProjectConfig::from_yaml(&yaml).unwrap();
    assert_eq!(
        cfg.data_layers
            .iter()
            .filter(|layer| layer.role == ProjectLayerRole::LandType && layer.enabled)
            .map(|layer| layer.id.as_str())
            .collect::<Vec<_>>(),
        vec!["landcover"]
    );
    assert_eq!(
        cfg.effective_landcover_criterion().unwrap().source_layer_id,
        "landcover"
    );
}

#[test]
fn opened_sources_survive_gui_compose_without_activating_preset_defaults() {
    for intent in [
        MeshIntentPreset::AtmosphereMpas,
        MeshIntentPreset::HydrologyLand,
        MeshIntentPreset::CoastalOcean,
    ] {
        let scaffold = ProjectConfig::scaffold(
            "opened_sources",
            intent,
            DomainConfig::Global,
            ResolutionSpec::Nxp(80),
        );
        for mut sources in [
            vec![],
            vec![ProjectDataLayer {
                id: "landcover".into(),
                role: ProjectLayerRole::LandType,
                path: String::new(),
                enabled: false,
                threshold_value: Some(4.0),
            }],
            vec![ProjectDataLayer {
                // IDs do not determine source roles; opened schema fields do.
                id: "landcover".into(),
                role: ProjectLayerRole::Threshold(ThresholdField::Lai),
                path: "/opened/lai.nc".into(),
                enabled: true,
                threshold_value: Some(2.5),
            }],
        ] {
            let mut opened = scaffold.clone();
            if intent != MeshIntentPreset::AtmosphereMpas {
                sources.push(ProjectDataLayer {
                    id: "custom_landcover".into(),
                    role: ProjectLayerRole::LandType,
                    path: "/opened/landcover.nc".into(),
                    enabled: true,
                    threshold_value: None,
                });
            }
            opened.data_layers = sources.clone();
            opened.validate().expect("valid opened project fixture");
            let yaml = preserve_unexposed_project_fields(
                opened.to_yaml().unwrap(),
                scaffold.to_yaml().unwrap(),
                false,
            )
            .expect("preserve opened sources");
            let saved = validate_project(yaml).unwrap();
            let restored = ProjectConfig::from_yaml(&saved).unwrap();
            for source in &sources {
                assert_eq!(
                    restored
                        .data_layers
                        .iter()
                        .find(|layer| layer.id == source.id),
                    Some(source),
                    "opened source changed for {intent:?}"
                );
            }
            for slot in &restored.data_layers {
                if !sources.iter().any(|source| source.id == slot.id) {
                    assert!(
                        !slot.enabled,
                        "unexpected active source: {intent:?} {slot:?}"
                    );
                    assert!(slot.path.is_empty(), "unexpected preset path: {slot:?}");
                }
            }
            let reopened = preserve_unexposed_project_fields(
                saved.clone(),
                scaffold.to_yaml().unwrap(),
                false,
            )
            .unwrap();
            assert_eq!(
                ProjectConfig::from_yaml(&reopened).unwrap().data_layers,
                restored.data_layers,
                "save/reopen must not change source configuration"
            );

            // Missing preset slots remain available for an explicit source edit.
            let edited = set_layer_path(saved, "lai".into(), "/new/lai.nc".into(), true)
                .expect("explicitly enable a previously absent source");
            let edited = ProjectConfig::from_yaml(&edited).unwrap();
            let lai = edited
                .data_layers
                .iter()
                .find(|layer| layer.id == "lai")
                .unwrap();
            assert!(lai.enabled);
            assert_eq!(lai.path, "/new/lai.nc");
            assert_eq!(
                edited
                    .data_layers
                    .iter()
                    .filter(|layer| {
                        layer.enabled
                            && layer.role == ProjectLayerRole::Threshold(ThresholdField::Lai)
                    })
                    .count(),
                1
            );
        }
    }
}

#[test]
fn opened_custom_landtype_source_survives_gui_compose_roundtrip() {
    let mut opened =
        ProjectConfig::from_yaml(&hydrology_yaml("custom_landtype_roundtrip")).unwrap();
    let canonical = opened
        .data_layers
        .iter_mut()
        .find(|layer| layer.id == "landcover")
        .unwrap();
    canonical.enabled = false;
    let canonical_path = canonical.path.clone();
    opened.data_layers.push(ProjectDataLayer {
        id: "custom_landcover".to_string(),
        role: ProjectLayerRole::LandType,
        path: "/data/custom_landcover.nc".to_string(),
        enabled: true,
        threshold_value: None,
    });
    opened
        .validate()
        .expect("valid opened custom LandType source");

    let scaffold = ProjectConfig::scaffold(
        "custom_landtype_roundtrip",
        opened.target.intent,
        opened.domain.clone(),
        opened.target.resolution,
    );
    let yaml = preserve_unexposed_project_fields(
        opened.to_yaml().unwrap(),
        scaffold.to_yaml().unwrap(),
        false,
    )
    .expect("preserve custom source before visible layer edits replay");

    // `composeYaml` replays enabled sources before disabled siblings.
    let yaml = set_layer_path(
        yaml,
        "custom_landcover".to_string(),
        "/data/custom_landcover.nc".to_string(),
        true,
    )
    .unwrap();
    let yaml = set_layer_path(yaml, "landcover".to_string(), canonical_path, false).unwrap();
    let saved = validate_project(yaml).expect("canonical save serialization");
    let reopened = ProjectConfig::from_yaml(&saved).unwrap();

    assert_eq!(
        reopened
            .data_layers
            .iter()
            .filter(|layer| layer.role == ProjectLayerRole::LandType && layer.enabled)
            .map(|layer| layer.id.as_str())
            .collect::<Vec<_>>(),
        vec!["custom_landcover"]
    );
    assert_eq!(
        reopened
            .effective_landcover_criterion()
            .unwrap()
            .source_layer_id,
        "custom_landcover"
    );
}

#[test]
fn merit_layer_enables_the_project_hydro_plan() {
    let yaml = preset_yaml("merit_hydro", MeshIntentPreset::MeritHydroCoast);
    let yaml = set_domain_bbox(yaml, 112.0, 115.0, 21.0, 24.0, None).expect("regional domain");
    let yaml = set_layer_path(
        yaml,
        "merit".to_string(),
        "/data/merit-new".to_string(),
        true,
    )
    .expect("set MERIT root");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("updated project");
    assert_eq!(
        cfg.hydro_execution_plan()
            .expect("hydro plan")
            .expect("enabled hydro plan")
            .merit_root,
        "/data/merit-new"
    );
}

#[test]
fn merit_layer_edit_keeps_hidden_hydro_options() {
    let mut base = ProjectConfig::scaffold(
        "opened_merit",
        MeshIntentPreset::MeritHydroCoast,
        DomainConfig::Regional {
            shape: RegionShape::Bbox {
                w: 112.0,
                e: 115.0,
                s: 21.0,
                n: 24.0,
            },
            sea_ratio: None,
        },
        ResolutionSpec::Nxp(40),
    );
    base.hydro_coast = Some(HydroCoastConfig {
        merit_root: "/data/merit-old".to_string(),
        cama_root: Some("/data/cama".to_string()),
        merit_stride: 1,
        r3_width_m: 450.0,
        r2_width_m: 75.0,
        r3_upa_km2: 60_000.0,
        r2_upa_km2: 6_000.0,
        river_refinement_enabled: true,
        river_width_refinement_enabled: true,
        river_upstream_area_refinement_enabled: true,
        river_width_threshold_m: None,
        river_upstream_area_threshold_km2: None,
        coast_refinement_enabled: false,
        coast_buffer_km: 25.0,
        coast_land_refinement_enabled: true,
        coast_ocean_refinement_enabled: false,
    });
    let edited = ProjectConfig::scaffold(
        "opened_merit",
        MeshIntentPreset::MeritHydroCoast,
        base.domain.clone(),
        ResolutionSpec::Nxp(40),
    );
    let yaml = preserve_unexposed_project_fields(
        base.to_yaml().expect("base yaml"),
        edited.to_yaml().expect("edited yaml"),
        false,
    )
    .expect("preserve hidden hydro options");
    let yaml = set_layer_path(
        yaml,
        "merit".to_string(),
        "/data/merit-new".to_string(),
        true,
    )
    .expect("update visible MERIT root");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("updated project");
    let hydro = cfg.hydro_coast.expect("hydro config");
    assert_eq!(hydro.merit_root, "/data/merit-new");
    assert_eq!(hydro.cama_root.as_deref(), Some("/data/cama"));
    assert_eq!(hydro.r3_width_m, 450.0);
    assert_eq!(hydro.r2_width_m, 75.0);
    assert_eq!(hydro.r3_upa_km2, 60_000.0);
    assert_eq!(hydro.r2_upa_km2, 6_000.0);
    assert!(hydro.river_refinement_enabled);
    assert!(hydro.river_width_refinement_enabled);
    assert!(hydro.river_upstream_area_refinement_enabled);
    assert!(!hydro.coast_refinement_enabled);
    assert_eq!(hydro.coast_buffer_km, 25.0);
    assert!(hydro.coast_land_refinement_enabled);
    assert!(!hydro.coast_ocean_refinement_enabled);
}

#[test]
fn hydro_refinement_is_configurable_for_any_regional_target() {
    let yaml = preset_yaml("regional_atmos_hydro", MeshIntentPreset::AtmosphereMpas);
    let yaml = set_domain_bbox(yaml, 112.0, 115.0, 21.0, 24.0, None).unwrap();
    let yaml = set_layer_path(yaml, "merit".into(), "/data/merit".into(), true).unwrap();
    let yaml =
        set_hydro_refinement(yaml, true, false, true, 75.0, true, false, 400.0, 80_000.0).unwrap();
    let yaml = set_refinement(yaml, true, true, 3).unwrap();
    let summary = project_summary(yaml.clone()).unwrap();
    assert!(summary.hydro_river_refine_enabled);
    assert!(summary.hydro_river_width_refine_enabled);
    assert!(!summary.hydro_river_upstream_area_refine_enabled);
    assert!(summary.hydro_coast_refine_enabled);
    assert_eq!(summary.hydro_coast_buffer_km, Some(75.0));
    assert!(summary.hydro_coast_land_refine_enabled);
    assert!(!summary.hydro_coast_ocean_refine_enabled);
    assert_eq!(summary.hydro_river_width_threshold_m, Some(400.0));
    assert_eq!(
        summary.hydro_river_upstream_area_threshold_km2,
        Some(80_000.0)
    );
    let project =
        ProjectConfig::from_yaml(&yaml).expect("MERIT refinement works for regional atmosphere");
    let hydro = project.hydro_coast.unwrap();
    assert_eq!(hydro.r2_width_m, 50.0);
    assert_eq!(hydro.r3_width_m, 300.0);
    assert_eq!(hydro.r2_upa_km2, 5_000.0);
    assert_eq!(hydro.r3_upa_km2, 50_000.0);
    assert_eq!(hydro.river_width_threshold_m, Some(400.0));
    assert_eq!(hydro.river_upstream_area_threshold_km2, Some(80_000.0));
}

#[test]
fn autofill_data_layers_from_folder_matches_v2_source_data_names() {
    let root = env::temp_dir().join(format!("earthmesh_studio_source_data_{}", process::id()));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).expect("temp root");
    fs::write(root.join("landtype_usgs_update.nc"), b"land").expect("landtype");
    fs::write(root.join("LAI_BNU_161.nc"), b"lai").expect("lai");
    fs::write(root.join("k_s.nc"), b"ks").expect("ks");
    fs::write(root.join("k_solids.nc"), b"k_solids").expect("k_solids");
    fs::write(root.join("tkdry.nc"), b"tkdry").expect("tkdry");
    fs::write(root.join("tksatf.nc"), b"tksatf").expect("tksatf");
    fs::write(root.join("tksatu.nc"), b"tksatu").expect("tksatu");
    fs::write(root.join("slope_avg.nc"), b"slope").expect("slope");
    fs::write(root.join("dem.nc"), b"dem").expect("dem");
    fs::write(root.join("slope_max.nc"), b"slope_max").expect("slope_max");

    let yaml = preset_yaml("source_data", MeshIntentPreset::CarbonLand);
    let yaml = autofill_data_layers_from_folder(yaml, root.to_string_lossy().into_owned())
        .expect("autofill source_data");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("parse yaml");

    let land = cfg
        .data_layers
        .iter()
        .find(|layer| matches!(layer.role, ProjectLayerRole::LandType))
        .expect("land layer");
    assert!(land.enabled);
    assert!(land.path.ends_with("landtype_usgs_update.nc"));

    let lai = cfg
        .data_layers
        .iter()
        .find(|layer| layer.id == "lai")
        .expect("lai layer");
    assert!(lai.enabled);
    assert!(lai.path.ends_with("LAI_BNU_161.nc"));

    let ks = cfg
        .data_layers
        .iter()
        .find(|layer| layer.id == "k_s")
        .expect("k_s layer");
    assert!(ks.enabled);
    assert!(ks.path.ends_with("k_s.nc"));
    for id in [
        "k_solids",
        "tkdry",
        "tksatf",
        "tksatu",
        "slope_avg",
        "dem",
        "slope_max",
    ] {
        let layer = cfg
            .data_layers
            .iter()
            .find(|layer| layer.id == id)
            .unwrap_or_else(|| panic!("{id} layer"));
        assert!(layer.enabled, "{id} should be enabled");
        assert!(
            layer.path.ends_with(&format!("{id}.nc")),
            "{id}: {}",
            layer.path
        );
    }

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn autofill_keeps_user_selected_custom_threshold_and_landtype_sources_exclusive() {
    let root = env::temp_dir().join(format!(
        "earthmesh_studio_custom_source_data_{}",
        process::id()
    ));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    fs::write(root.join("lai.nc"), b"lai").unwrap();
    fs::write(root.join("landtype_igbp_update.nc"), b"landcover").unwrap();

    let mut cfg = ProjectConfig::from_yaml(&preset_yaml(
        "custom_source_autofill",
        MeshIntentPreset::CarbonLand,
    ))
    .unwrap();
    cfg.data_layers.push(ProjectDataLayer {
        id: "custom_lai".to_string(),
        role: ProjectLayerRole::Threshold(ThresholdField::Lai),
        path: "/old/custom_lai.nc".to_string(),
        enabled: true,
        threshold_value: None,
    });
    cfg.data_layers
        .iter_mut()
        .find(|layer| layer.id == "landcover")
        .unwrap()
        .enabled = false;
    cfg.data_layers.push(ProjectDataLayer {
        id: "custom_landcover".to_string(),
        role: ProjectLayerRole::LandType,
        path: "/old/custom_landcover.nc".to_string(),
        enabled: true,
        threshold_value: None,
    });
    cfg.validate().unwrap();

    let yaml = autofill_data_layers_from_folder(
        cfg.to_yaml().unwrap(),
        root.to_string_lossy().into_owned(),
    )
    .expect("autofill preserves the selected source id");
    let cfg = ProjectConfig::from_yaml(&yaml).unwrap();
    let canonical = cfg
        .data_layers
        .iter()
        .find(|layer| layer.id == "lai")
        .unwrap();
    let custom = cfg
        .data_layers
        .iter()
        .find(|layer| layer.id == "custom_lai")
        .unwrap();
    assert!(!canonical.enabled);
    assert!(custom.enabled);
    assert!(custom.path.ends_with("lai.nc"));
    let canonical_landcover = cfg
        .data_layers
        .iter()
        .find(|layer| layer.id == "landcover")
        .unwrap();
    let custom_landcover = cfg
        .data_layers
        .iter()
        .find(|layer| layer.id == "custom_landcover")
        .unwrap();
    assert!(!canonical_landcover.enabled);
    assert!(custom_landcover.enabled);
    assert!(custom_landcover.path.ends_with("landtype_igbp_update.nc"));
    let _ = fs::remove_dir_all(&root);
}

#[test]
fn set_threshold_value_updates_threshold_layer() {
    let yaml = hydrology_yaml("threshold_value");
    let yaml =
        set_threshold_value(yaml, "slope_avg".to_string(), Some(7.5)).expect("set threshold");
    let yaml =
        set_threshold_value(yaml, "landcover".to_string(), Some(8.0)).expect("set landcover");
    let cfg = ProjectConfig::from_yaml(&yaml).expect("parse yaml");
    let slope = cfg
        .data_layers
        .iter()
        .find(|layer| layer.id == "slope_avg")
        .expect("slope layer");
    assert_eq!(slope.threshold_value, Some(7.5));
    let landcover = cfg
        .data_layers
        .iter()
        .find(|layer| layer.id == "landcover")
        .expect("landcover layer");
    assert_eq!(landcover.threshold_value, Some(8.0));
    let err = set_threshold_value(yaml, "merit".to_string(), Some(1.0)).unwrap_err();
    assert!(err.contains("is not a refinement layer"));
}

#[test]
fn gui_threshold_catalog_expands_each_continuous_source_into_mean_and_std_rows() {
    let criteria = list_criteria();
    assert_eq!(
        criteria.len(),
        earthmesh_project::criterion_catalog().len() * 2 + 2
    );
    let landcover = criteria
        .iter()
        .find(|criterion| criterion.id == "landcover")
        .expect("single categorical landcover criterion");
    assert_eq!(landcover.source_stem, "landcover");
    assert_eq!(landcover.statistic, "categorical");
    let sea_ratio = criteria
        .iter()
        .find(|criterion| criterion.id == "sea_ratio")
        .unwrap();
    assert_eq!(sea_ratio.source_stem, landcover.source_stem);
    assert_eq!(sea_ratio.statistic, "fraction");
    assert_eq!(sea_ratio.label, "Land/sea distribution");
    assert_eq!(sea_ratio.default_value, 0.05);
    assert_eq!((sea_ratio.range_min, sea_ratio.range_max), (0.0, 0.5));
    let mean = criteria
        .iter()
        .find(|criterion| criterion.id == "lai_mean")
        .expect("LAI mean criterion");
    let std = criteria
        .iter()
        .find(|criterion| criterion.id == "lai_std")
        .expect("LAI std criterion");
    assert_eq!(mean.source_stem, "lai");
    assert_eq!(mean.statistic, "mean");
    assert_eq!(std.source_stem, "lai");
    assert_eq!(std.statistic, "std");
}

#[test]
fn gui_threshold_criteria_edit_independent_axes_without_duplicating_the_source_path() {
    let yaml = set_layer_path(
        hydrology_yaml("criterion_axes"),
        "lai".to_string(),
        "/data/lai.nc".to_string(),
        true,
    )
    .unwrap();
    let legacy = set_threshold_value(yaml, "lai".to_string(), Some(4.5)).unwrap();
    let summary = project_summary(legacy.clone()).unwrap();
    let legacy_mean = summary
        .threshold_criteria
        .iter()
        .find(|criterion| criterion.id == "lai_mean")
        .unwrap();
    let legacy_std = summary
        .threshold_criteria
        .iter()
        .find(|criterion| criterion.id == "lai_std")
        .unwrap();
    assert!(legacy_mean.enabled && legacy_std.enabled);
    assert_eq!(legacy_mean.value, 4.5);
    assert_eq!(legacy_std.value, 4.5);

    let yaml = set_threshold_criterion(legacy, "lai_mean".to_string(), false, Some(2.5)).unwrap();
    let yaml = set_threshold_criterion(yaml, "lai_std".to_string(), true, Some(7.5)).unwrap();
    let summary = project_summary(yaml.clone()).unwrap();
    let mean = summary
        .threshold_criteria
        .iter()
        .find(|criterion| criterion.id == "lai_mean")
        .unwrap();
    let std = summary
        .threshold_criteria
        .iter()
        .find(|criterion| criterion.id == "lai_std")
        .unwrap();
    assert!(!mean.enabled);
    assert_eq!(mean.value, 2.5);
    assert!(std.enabled);
    assert_eq!(std.value, 7.5);

    let yaml = set_threshold_criterion(yaml, "lai_mean".to_string(), true, None).unwrap();
    let summary = project_summary(yaml.clone()).unwrap();
    let mean = summary
        .threshold_criteria
        .iter()
        .find(|criterion| criterion.id == "lai_mean")
        .unwrap();
    let std = summary
        .threshold_criteria
        .iter()
        .find(|criterion| criterion.id == "lai_std")
        .unwrap();
    let default_mean = list_criteria()
        .into_iter()
        .find(|criterion| criterion.id == "lai_mean")
        .unwrap()
        .default_value;
    assert!(mean.enabled);
    assert_eq!(mean.value, default_mean, "blank restores the mean default");
    assert_eq!(std.value, 7.5, "blanking mean does not change std");

    let cfg = ProjectConfig::from_yaml(&yaml).unwrap();
    let sources = cfg
        .data_layers
        .iter()
        .filter(|layer| layer.id == "lai")
        .collect::<Vec<_>>();
    assert_eq!(sources.len(), 1);
    assert_eq!(sources[0].path, "/data/lai.nc");
    assert_eq!(cfg.refinement.threshold_criteria.len(), 2);
}

#[test]
fn gui_threshold_criterion_uses_the_role_when_a_source_has_a_custom_layer_id() {
    let mut cfg = ProjectConfig::from_yaml(&hydrology_yaml("custom_criterion_source")).unwrap();
    let source = cfg
        .data_layers
        .iter_mut()
        .find(|layer| layer.id == "lai")
        .unwrap();
    source.id = "custom_lai".to_string();
    source.path = "/data/custom_lai.nc".to_string();
    source.enabled = true;

    let yaml = set_threshold_criterion(
        cfg.to_yaml().unwrap(),
        "lai_std".to_string(),
        false,
        Some(6.5),
    )
    .expect("custom-id LAI source is selected by role");
    let summary = project_summary(yaml).unwrap();
    let criterion = summary
        .threshold_criteria
        .iter()
        .find(|criterion| criterion.id == "lai_std")
        .unwrap();
    assert_eq!(criterion.source_id, "custom_lai");
    assert!(!criterion.enabled);
    assert_eq!(criterion.value, 6.5);
}

#[test]
fn landcover_refinement_toggle_is_independent_from_the_mask_source() {
    let yaml = hydrology_yaml("landcover_criterion");
    let initial = project_summary(yaml.clone()).unwrap();
    let layer = initial
        .layers
        .iter()
        .find(|layer| layer.role_kind == "landcover")
        .unwrap();
    let criterion = initial
        .threshold_criteria
        .iter()
        .find(|criterion| criterion.id == "landcover")
        .unwrap();
    assert!(
        layer.enabled,
        "landcover remains available as the mask source"
    );
    assert!(
        !criterion.enabled,
        "mask-only projects do not refine by class count"
    );

    let yaml = set_threshold_criterion(yaml, "landcover".to_string(), true, Some(9.0)).unwrap();
    let enabled = project_summary(yaml.clone()).unwrap();
    assert!(
        enabled
            .layers
            .iter()
            .find(|layer| layer.role_kind == "landcover")
            .unwrap()
            .enabled
    );
    let criterion = enabled
        .threshold_criteria
        .iter()
        .find(|criterion| criterion.id == "landcover")
        .unwrap();
    assert!(criterion.enabled);
    assert_eq!(criterion.value, 9.0);

    let yaml = set_threshold_criterion(yaml, "landcover".to_string(), false, Some(9.0)).unwrap();
    let disabled = project_summary(yaml).unwrap();
    assert!(
        disabled
            .layers
            .iter()
            .find(|layer| layer.role_kind == "landcover")
            .unwrap()
            .enabled
    );
    assert!(
        !disabled
            .threshold_criteria
            .iter()
            .find(|criterion| criterion.id == "landcover")
            .unwrap()
            .enabled
    );
}

#[test]
fn sea_ratio_criterion_roundtrips_independently_through_gui_commands() {
    let yaml = hydrology_yaml("sea_ratio_criterion");
    let initial = project_summary(yaml.clone()).unwrap();
    let criterion = initial
        .threshold_criteria
        .iter()
        .find(|c| c.id == "sea_ratio")
        .unwrap();
    assert!(!criterion.enabled);
    assert_eq!(criterion.value, 0.05);
    assert_eq!(criterion.source_id, "landcover");
    for invalid in [-0.01, 0.5, 1.0, f64::NAN, f64::INFINITY] {
        assert!(
            set_threshold_criterion(yaml.clone(), "sea_ratio".into(), true, Some(invalid)).is_err()
        );
    }
    let yaml = set_threshold_criterion(yaml, "landcover".into(), false, Some(9.0)).unwrap();
    let yaml = set_threshold_criterion(yaml, "sea_ratio".into(), true, Some(0.1)).unwrap();
    let yaml = set_refinement(yaml, true, true, 1).unwrap();
    let saved = validate_project(yaml).unwrap();
    let cfg = ProjectConfig::from_yaml(&saved).unwrap();
    let lowered = cfg.try_lower().unwrap();
    assert!(lowered.refine.refine_cal && lowered.refine.refine_sea_ratio);
    assert!(!lowered.refine.refine_num_landtypes);
    assert_eq!(lowered.refine.th_sea_ratio, [0.1, 0.9]);
    let summary = project_summary(saved.clone()).unwrap();
    let criterion = summary
        .threshold_criteria
        .iter()
        .find(|c| c.id == "sea_ratio")
        .unwrap();
    assert!(criterion.enabled && criterion.source_enabled);
    assert_eq!(criterion.value, 0.1);
    let reset = set_threshold_criterion(saved.clone(), "sea_ratio".into(), true, None).unwrap();
    assert_eq!(
        ProjectConfig::from_yaml(&reset)
            .unwrap()
            .lower()
            .refine
            .th_sea_ratio,
        [0.05, 0.95]
    );
    let saved = set_refinement(saved, false, true, 0).unwrap();
    let disabled = set_threshold_criterion(saved, "sea_ratio".into(), false, Some(0.1)).unwrap();
    let disabled = ProjectConfig::from_yaml(&disabled).unwrap();
    assert!(!disabled.lower().refine.refine_sea_ratio);
    assert!(
        disabled
            .data_layers
            .iter()
            .find(|l| l.id == "landcover")
            .unwrap()
            .enabled
    );
}

#[test]
fn set_quality_rejects_invalid_min_angle() {
    let yaml = hydrology_yaml("quality_test");
    let err = set_quality(yaml, 0.0, "warn".to_string(), 1).unwrap_err();
    assert!(err.contains("quality min_angle_deg must be > 0"));
}

#[test]
fn set_quality_accepts_auto_refine_policy() {
    let yaml = circle_project("quality_auto_refine_test")
        .to_yaml()
        .expect("regional project yaml");
    let yaml = set_quality(yaml, 25.0, "auto_refine".to_string(), 3).unwrap();
    let summary = project_summary(yaml).unwrap();

    assert_eq!(summary.on_violation, "auto_refine");
    assert_eq!(summary.auto_refine_batch_cells, 3);

    let global = set_quality(
        hydrology_yaml("quality_auto_refine_global"),
        25.0,
        "auto_refine".to_string(),
        1,
    )
    .expect("global AutoRefine");
    assert_eq!(project_summary(global).unwrap().on_violation, "auto_refine");
}

#[test]
fn set_quality_rejects_an_empty_auto_refine_batch() {
    let err = set_quality(
        hydrology_yaml("quality_empty_batch"),
        25.0,
        "warn".to_string(),
        0,
    )
    .unwrap_err();
    assert!(err.contains("auto_refine_batch_cells must be > 0"));
}

#[test]
fn refinement_commands_preserve_requested_depth_before_cli_quality_projection() {
    let mut base = circle_project("requested_depth");
    base.refinement.specified_close = Some(SpecifiedCloseRefinement {
        path: "/opened/refine.nml".into(),
        boundary: CloseBoundaryMode::Polyline,
    });
    for algorithm in ["method_c", "red_green", "lepp_delaunay", "certified"] {
        for policy in [ViolationPolicy::Warn, ViolationPolicy::AutoRefine] {
            base.quality.on_violation = policy;
            let yaml = set_refinement_backend(base.to_yaml().unwrap(), algorithm.into()).unwrap();
            for passes in [3, METHOD_C_MAX_AUTO_REFINE_LEVEL] {
                let edited = set_refinement(yaml.clone(), true, false, passes).unwrap();
                assert_eq!(project_summary(edited.clone()).unwrap().max_passes, passes);
                let lowered = ProjectConfig::from_yaml(&edited)
                    .unwrap()
                    .try_lower()
                    .unwrap();
                assert_eq!(lowered.refine.max_iter_spc, i32::from(passes));
            }
        }
    }
}

#[test]
fn set_refinement_rejects_too_many_passes() {
    let yaml = hydrology_yaml("refine_test");
    let err = set_refinement(yaml, true, true, 6).unwrap_err();
    assert!(err.contains("refinement max_passes must be <= 5"));
}
#[test]
fn set_refinement_rejects_zero_passes_when_enabled() {
    let yaml = hydrology_yaml("refine_test");
    let err = set_refinement(yaml, true, true, 0).unwrap_err();
    assert!(err.contains("refinement max_passes must be > 0"));
}
#[test]
fn set_refinement_allows_zero_passes_when_disabled() {
    let yaml = hydrology_yaml("refine_test");
    let yaml =
        set_refinement(yaml, false, true, 8).expect("disabled refinement ignores pass count");
    let summary = project_summary(yaml).expect("summary");
    assert!(!summary.refine_enabled);
    assert_eq!(summary.max_passes, 0);
}

#[test]
fn set_refinement_persists_the_independent_threshold_switch() {
    let yaml = hydrology_yaml("threshold_master_switch");
    let yaml = set_refinement(yaml, false, false, 0).expect("disable threshold refinement");
    let summary = project_summary(yaml).expect("summary");
    assert!(!summary.refine_enabled);
    assert!(!summary.threshold_refine_enabled);
}

#[test]
fn mesh_merit_bbox_accepts_antimeridian_and_rejects_invalid_ranges() {
    assert!(mesh_outputs::validate_merit_mesh_bbox(170.0, -170.0, -10.0, 10.0).is_ok());
    for bbox in [
        [170.0, 170.0, -10.0, 10.0],
        [-181.0, 170.0, -10.0, 10.0],
        [170.0, -170.0, -91.0, 10.0],
        [170.0, -170.0, 10.0, 10.0],
    ] {
        let [w, e, s, n] = bbox;
        assert!(mesh_outputs::validate_merit_mesh_bbox(w, e, s, n)
            .unwrap_err()
            .contains("invalid MERIT-Hydro mesh bbox"));
    }
}

#[test]
fn list_criteria_reports_frontend_fields() {
    let criteria = list_criteria();
    let slope = criteria
        .iter()
        .find(|c| c.id == "slope_avg_mean")
        .expect("slope");
    assert_eq!(slope.label, "Slope mean");
    assert_eq!(slope.source_stem, "slope_avg");
    assert_eq!(slope.statistic, "mean");
    assert_eq!(slope.unit, "deg");
    assert_eq!(slope.default_value, 5.0);
    assert_eq!(slope.range_min, 0.0);
    assert_eq!(slope.range_max, 45.0);
    assert_eq!(slope.physical_process, "orographic / runoff routing");
    let dem = criteria
        .iter()
        .find(|c| c.id == "dem_std")
        .expect("dem std");
    assert_eq!(dem.label, "DEM std");
    assert_eq!(dem.unit, "m");
    assert_eq!(dem.default_value, 500.0);
}

fn one_pixel_png() -> Vec<u8> {
    vec![
        137, 80, 78, 71, 13, 10, 26, 10, // signature
        0, 0, 0, 13, b'I', b'H', b'D', b'R', // IHDR header
        0, 0, 0, 1, 0, 0, 0, 1, // 1 x 1
        8, 6, 0, 0, 0, 31, 21, 196, 137, // IHDR data + CRC
        0, 0, 0, 0, b'I', b'E', b'N', b'D', 174, 66, 96, 130, // IEND
    ]
}

#[test]
fn png_payload_validation_rejects_invalid_structure() {
    assert!(validate_png_bytes(&[]).unwrap_err().contains("invalid PNG"));
    assert!(validate_png_bytes(b"not a png")
        .unwrap_err()
        .contains("invalid PNG"));

    let mut image = one_pixel_png();
    assert!(validate_png_bytes(&image).is_ok());

    image[16..20].copy_from_slice(&0_u32.to_be_bytes());
    assert!(validate_png_bytes(&image)
        .unwrap_err()
        .contains("dimensions"));

    let mut image = one_pixel_png();
    *image.last_mut().expect("PNG fixture") = 0;
    assert!(validate_png_bytes(&image).unwrap_err().contains("IEND"));

    let oversized = vec![0; 64 * 1024 * 1024 + 1];
    assert!(validate_png_bytes(&oversized)
        .unwrap_err()
        .contains("64 MiB limit"));
}

#[test]
fn png_output_does_not_overwrite_an_unconfirmed_normalized_path() {
    let nonce = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = env::temp_dir().join(format!("earthmesh-png-save-{}-{nonce}", process::id()));
    fs::create_dir(&dir).unwrap();
    let output = dir.join("map.png");
    fs::write(&output, b"existing image").unwrap();
    for selected in [dir.join("map.jpg"), dir.join("map")] {
        let error = write_png_output(&selected, b"replacement image").unwrap_err();
        assert_eq!(error.kind(), io::ErrorKind::AlreadyExists);
        assert_eq!(fs::read(&output).unwrap(), b"existing image");
        assert!(!selected.exists());
    }
    write_png_output(&output, b"confirmed replacement").unwrap();
    assert_eq!(fs::read(&output).unwrap(), b"confirmed replacement");
    for name in ["new.jpg", "extensionless"] {
        let selected = dir.join(name);
        write_png_output(&selected, b"new image").unwrap();
        assert_eq!(
            fs::read(ensure_png_extension(selected.clone())).unwrap(),
            b"new image"
        );
        assert!(!selected.exists());
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn png_output_path_enforces_png_extension() {
    assert_eq!(
        ensure_png_extension(PathBuf::from("/tmp/map")),
        PathBuf::from("/tmp/map.png")
    );
    assert_eq!(
        ensure_png_extension(PathBuf::from("/tmp/map.jpg")),
        PathBuf::from("/tmp/map.png")
    );
    assert_eq!(
        ensure_png_extension(PathBuf::from("/tmp/map.PNG")),
        PathBuf::from("/tmp/map.PNG")
    );
}

#[test]
fn the_summary_says_what_a_target_and_model_pairing_delivers() {
    // Every pairing is accepted, so the panel has to state the cost instead of
    // the validator refusing it. Without this the user picks a model with no
    // writer for their cell shape and finds out only by inspecting the outputs.
    let yaml = preset_yaml("delivery_status", MeshIntentPreset::AtmosphereMpas);

    let hex_mpas = project_summary(yaml.clone()).expect("summary");
    assert_eq!(hex_mpas.cell, "hex");
    assert_eq!(hex_mpas.model_format, "MPAS");
    assert_eq!(hex_mpas.delivery_status, "full");
    assert_eq!(hex_mpas.delivery_skipped_reason, None);

    // ICON needs triangles, so a hex mesh gets the canonical gridfile only --
    // and is told why.
    let icon = set_project_target(yaml.clone(), "atmosphere".to_string(), "ICON".to_string())
        .expect("ICON stays selectable");
    let summary = project_summary(icon).expect("summary");
    assert_eq!(summary.model_format, "ICON");
    assert_eq!(summary.delivery_status, "grid_only");
    assert!(
        summary
            .delivery_skipped_reason
            .as_deref()
            .is_some_and(|reason| reason.contains("triangular")),
        "{:?}",
        summary.delivery_skipped_reason
    );

    // MPAS-Ocean is a hex writer, so the same hex mesh delivers in full.
    let ocean = set_project_target(yaml, "ocean".to_string(), "MPAS-Ocean".to_string())
        .expect("MPAS-Ocean stays selectable");
    let summary = project_summary(ocean).expect("summary");
    assert_eq!(summary.model_format, "MPAS-Ocean");
    assert_eq!(summary.delivery_status, "full");
}

/// The GUI can select every retained mesh-refinement algorithm.
#[test]
fn every_refinement_algorithm_is_selectable_from_a_project() {
    let base = circle_project("backend selection").to_yaml().expect("yaml");
    for (name, backend, method_c_algorithm) in [
        (
            "method_c",
            earthmesh_project::RefinementBackend::MethodC,
            earthmesh_project::MethodCAlgorithm::Canonical,
        ),
        (
            "lepp_delaunay",
            earthmesh_project::RefinementBackend::MethodC,
            earthmesh_project::MethodCAlgorithm::LeppDelaunay,
        ),
        (
            "red_green",
            earthmesh_project::RefinementBackend::RedGreen,
            earthmesh_project::MethodCAlgorithm::Canonical,
        ),
        (
            "certified",
            earthmesh_project::RefinementBackend::Certified,
            earthmesh_project::MethodCAlgorithm::Canonical,
        ),
    ] {
        let yaml = crate::project_edits::set_refinement_backend(base.clone(), name.to_string())
            .unwrap_or_else(|error| panic!("{name} should be selectable: {error}"));
        let parsed = ProjectConfig::from_yaml(&yaml).expect("round trip");
        assert_eq!(parsed.refinement.backend, backend, "{name}");
        assert_eq!(
            parsed.refinement.method_c.algorithm, method_c_algorithm,
            "{name}"
        );
        assert_eq!(
            project_summary(yaml).expect("summary").refinement_algorithm,
            name
        );
    }
    let error = crate::project_edits::set_refinement_backend(base, "not_a_backend".to_string())
        .expect_err("an unknown name is not a backend");
    assert!(error.contains("unknown refinement algorithm"));
    assert!(error.contains("certified"));
}

#[test]
fn algorithm_specific_controls_round_trip_through_the_gui_commands() {
    let base = circle_project("algorithm controls")
        .to_yaml()
        .expect("yaml");
    let lepp =
        crate::project_edits::set_refinement_backend(base.clone(), "lepp_delaunay".to_string())
            .expect("LEPP algorithm");
    let lepp = crate::project_edits::set_method_c_algorithm_options(
        lepp, 3, 1.1, 1.5, 9_000, 800, 700, false, 20.0,
    )
    .expect("LEPP options");
    let summary = project_summary(lepp).expect("LEPP summary");
    assert_eq!(summary.refinement_algorithm, "lepp_delaunay");
    assert_eq!(summary.method_c_lepp_max_cycles, 3);
    assert_eq!(summary.method_c_lepp_target_size_tolerance, 1.1);
    assert_eq!(summary.method_c_lepp_maximum_neighbor_size_ratio, 1.5);
    assert_eq!(summary.method_c_lepp_maximum_vertices, 9_000);
    assert_eq!(summary.method_c_lepp_maximum_insertions_per_cycle, 800);
    assert_eq!(summary.method_c_lepp_maximum_path_length, 700);
    assert!(!summary.method_c_lepp_stop_at_source_resolution);
    assert_eq!(summary.method_c_lepp_minimum_triangle_angle_deg, 20.0);
}

#[test]
fn certified_controls_round_trip_through_the_gui_commands() {
    let base = circle_project("CMRC controls").to_yaml().expect("yaml");
    let yaml = crate::project_edits::set_refinement_backend(base, "certified".to_string())
        .expect("CMRC backend");
    let defaults = project_summary(yaml.clone()).expect("default CMRC summary");
    assert_eq!(defaults.certified_mode, "reverse_coarsening");
    assert_eq!(
        defaults.certified_angle_contract,
        "domain_quality_38_to_82_v1"
    );
    assert_eq!(defaults.certified_dual_repair, "coupled");
    assert_eq!(defaults.certified_dual_topology_lookahead, None);
    let yaml = crate::project_edits::set_certified_options(
        yaml,
        "reverse_coarsening".to_string(),
        "coupled".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        4,
        900_000,
        5,
        12_000,
        Some("off".to_string()),
        None,
    )
    .expect("CMRC options");
    let summary = project_summary(yaml.clone()).expect("summary");
    assert_eq!(summary.refinement_algorithm, "certified");
    assert_eq!(summary.certified_mode, "reverse_coarsening");
    assert_eq!(summary.certified_delivery, "coupled");
    assert_eq!(
        summary.certified_angle_contract,
        "domain_quality_38_to_82_v1"
    );
    assert_eq!(summary.certified_maximum_level, 4);
    assert_eq!(summary.certified_maximum_cells, 900_000);
    assert_eq!(summary.certified_gradation_rings_per_level, 5);
    assert_eq!(summary.certified_search_budget, 12_000);
    assert_eq!(summary.certified_dual_repair, "off");
    assert_eq!(summary.certified_dual_topology_lookahead, None);
    assert!(yaml.contains("dual_repair: off"), "{yaml}");

    let yaml = crate::project_edits::set_certified_options(
        yaml,
        "reverse_coarsening".to_string(),
        "coupled".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        4,
        900_000,
        5,
        12_000,
        Some("coupled".to_string()),
        Some(false),
    )
    .expect("CMRC options override lookahead");
    let summary = project_summary(yaml.clone()).expect("summary");
    assert_eq!(summary.certified_dual_repair, "coupled");
    assert_eq!(summary.certified_dual_topology_lookahead, Some(false));

    let error = crate::project_edits::set_certified_options(
        yaml,
        "reverse_coarsening".to_string(),
        "coupled".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        4,
        900_000,
        5,
        12_000,
        Some("bogus".to_string()),
        None,
    )
    .expect_err("invalid dual_repair rejected");
    assert!(error.contains("unknown certified dual_repair"), "{error}");
}

#[test]
fn certified_delivery_cell_mismatch_is_rejected_by_gui_commands() {
    let base = circle_project("CMRC delivery cell guard")
        .to_yaml()
        .expect("yaml");
    let inactive =
        crate::project_edits::set_refinement_backend(base.clone(), "certified".to_string())
            .expect("CMRC backend");
    let inactive_tri = crate::project_edits::set_certified_options(
        inactive,
        "reverse_coarsening".to_string(),
        "tri".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        4,
        900_000,
        5,
        12_000,
        None,
        None,
    )
    .expect("inactive CMRC recipe remains editable and dormant");
    let dormant = ProjectConfig::from_yaml(&inactive_tri).expect("inactive certified yaml");
    assert_eq!(
        dormant.refinement.certified.delivery,
        earthmesh_project::CertifiedDeliveryMode::Tri
    );

    let active = set_specified_refinement(
        base,
        true,
        Some("radius".to_string()),
        Some(113.0),
        Some(22.5),
        Some(100.0),
        None,
        None,
        None,
        None,
        None,
        None,
    )
    .expect("specified refinement");
    let active = set_refinement(active, true, false, 3).expect("enable refinement");
    let active = crate::project_edits::set_refinement_backend(active, "certified".to_string())
        .expect("active CMRC backend");
    let error = crate::project_edits::set_certified_options(
        active.clone(),
        "reverse_coarsening".to_string(),
        "tri".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        4,
        900_000,
        5,
        12_000,
        None,
        None,
    )
    .expect_err("TRI delivery does not match the HEX target");
    assert!(
        error.contains("CMRC delivery must match target.cell unless delivery=coupled"),
        "{error}"
    );
    let original = ProjectConfig::from_yaml(&active).expect("original certified yaml");
    assert_eq!(
        original.refinement.certified.delivery,
        earthmesh_project::CertifiedDeliveryMode::Coupled
    );

    let hex_delivery = crate::project_edits::set_certified_options(
        active,
        "reverse_coarsening".to_string(),
        "hex".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        4,
        900_000,
        5,
        12_000,
        None,
        None,
    )
    .expect("HEX delivery matches the HEX target");
    let error = crate::project_edits::set_target_cell(hex_delivery, "tri".to_string())
        .expect_err("switching the target cell would make CMRC delivery stale");
    assert!(
        error.contains("CMRC delivery must match target.cell unless delivery=coupled"),
        "{error}"
    );
}

/// CMRC's merge criteria (guide 11.111) through the Studio commands: set,
/// kept by a later options edit, refused where the engine would refuse them,
/// and without them refinement needs a source.
#[test]
fn certified_merge_criteria_round_trip_through_the_gui_commands() {
    let base = circle_project("CMRC merge").to_yaml().expect("yaml");
    let yaml = crate::project_edits::set_refinement_backend(base, "certified".to_string())
        .expect("CMRC backend");
    let options = |yaml: String, mode: &str| {
        crate::project_edits::set_certified_options(
            yaml,
            mode.to_string(),
            "coupled".to_string(),
            "domain_quality_38_to_82_v1".to_string(),
            8,
            10_000_000,
            3,
            100_000,
            None,
            None,
        )
    };
    let yaml = options(yaml, "reverse_coarsening").expect("reverse coarsening");
    // NXP 40 is a 200 km base: 50 km is two levels below it.
    let merge = earthmesh_project::CertifiedMergeRecipe {
        finest_m: 50_000.0,
        minimum_samples: 4,
        criteria: vec![earthmesh_project::CertifiedMergeCriterion {
            path: "/data/merit".to_string(),
            variable: "elv".to_string(),
            statistic: earthmesh_project::CertifiedMergeStatistic::Std,
            threshold: 5.0,
        }],
    };
    let yaml = crate::project_edits::set_certified_merge(yaml, Some(merge.clone()))
        .expect("merge criteria");
    let yaml = set_refinement(yaml, true, false, 1).expect("merge criteria are a source");
    let summary = project_summary(yaml.clone()).expect("summary");
    assert_eq!(summary.certified_merge.as_ref(), Some(&merge));

    let kept = project_summary(options(yaml.clone(), "reverse_coarsening").expect("options edit"))
        .expect("summary");
    assert_eq!(kept.certified_merge.as_ref(), Some(&merge));

    // A regional run is built as its region (guide 11.116): the modes that
    // move a closed sphere's vertices are refused for it.
    let error = options(yaml.clone(), "stretched_mother").expect_err("closed sphere on a region");
    assert!(error.contains("reverse_coarsening"), "{error}");
    let error = options(yaml.clone(), "density_scvt").expect_err("density_scvt on a region");
    assert!(error.contains("reverse_coarsening"), "{error}");
    let error = crate::project_edits::set_certified_merge(yaml, None)
        .expect_err("refinement on with no source");
    assert!(error.contains("no refinement source"), "{error}");
}

#[test]
fn density_scvt_mode_roundtrips_for_global_mpas() {
    let yaml = preset_yaml("scvt_global", MeshIntentPreset::AtmosphereMpas);
    let yaml = set_project_target(yaml, "atmosphere".to_string(), "mpas".to_string())
        .expect("atmosphere MPAS target");
    let yaml = set_target_cell(yaml, "hex".to_string()).expect("hex target");
    let yaml = set_refinement_backend(yaml, "certified".to_string()).expect("certified backend");
    let yaml = set_certified_options(
        yaml,
        "density_scvt".to_string(),
        "coupled".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        8,
        10_000_000,
        5,
        100_000,
        None,
        None,
    )
    .expect("density_scvt options");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.certified_mode, "density_scvt");
}

#[test]
fn cvsm_backend_roundtrips_for_global_mpas_icon_and_regional() {
    let mpas_yaml = preset_yaml("cvsm_mpas", MeshIntentPreset::AtmosphereMpas);
    let mpas_yaml = set_project_target(mpas_yaml, "atmosphere".to_string(), "mpas".to_string())
        .expect("atmosphere MPAS target");
    let mpas_yaml = set_target_cell(mpas_yaml, "hex".to_string()).expect("hex target");
    let mpas_yaml = set_refinement_backend(mpas_yaml, "cvsm".to_string()).expect("cvsm backend");
    let mpas_yaml = set_cvsm_options(
        mpas_yaml,
        false,
        None,
        false,
        "coupled".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        8,
        10_000_000,
        5,
    )
    .expect("MPAS CVSM options");
    let summary = project_summary(mpas_yaml.clone()).expect("summary");
    assert_eq!(summary.refinement_backend, "cvsm");
    assert_eq!(summary.refinement_algorithm, "cvsm");
    assert_eq!(summary.cvsm_allow_heptagons, None);
    assert!(!summary.cvsm_uniform_only);
    assert!(!summary.cvsm_allow_far_side_coarsening);

    // Conformal stretch (zero heptagons + far-side coarsening allowed).
    let stretch_yaml = set_cvsm_options(
        mpas_yaml,
        false,
        Some(false),
        true,
        "coupled".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        8,
        10_000_000,
        5,
    )
    .expect("MPAS CVSM conformal stretch");
    let stretch_summary = project_summary(stretch_yaml).expect("summary");
    assert_eq!(stretch_summary.cvsm_allow_heptagons, Some(false));
    assert!(stretch_summary.cvsm_allow_far_side_coarsening);

    // Global ICON accepts CVSM auto / false and rejects true.
    let icon_yaml = preset_yaml("cvsm_icon", MeshIntentPreset::AtmosphereMpas);
    let icon_yaml = set_project_target(icon_yaml, "atmosphere".to_string(), "icon".to_string())
        .expect("atmosphere ICON target");
    let icon_yaml = set_target_cell(icon_yaml, "tri".to_string()).expect("tri target");
    let icon_yaml = set_refinement_backend(icon_yaml, "cvsm".to_string()).expect("cvsm backend");
    let icon_yaml = set_cvsm_options(
        icon_yaml,
        false,
        Some(false),
        true,
        "tri".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        8,
        10_000_000,
        5,
    )
    .expect("ICON CVSM conformal stretch");
    assert_eq!(
        project_summary(icon_yaml.clone())
            .expect("summary")
            .refinement_backend,
        "cvsm"
    );
    assert!(set_cvsm_options(
        icon_yaml,
        false,
        Some(true),
        false,
        "tri".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        8,
        10_000_000,
        5,
    )
    .is_err());

    // Regional cut-out (Route A) accepted for MPAS atmosphere bbox.
    let reg_yaml = preset_yaml("cvsm_reg", MeshIntentPreset::AtmosphereMpas);
    let reg_yaml = set_domain_bbox(reg_yaml, 100.0, 130.0, 15.0, 40.0, None).expect("bbox");
    let reg_yaml = set_project_target(reg_yaml, "atmosphere".to_string(), "mpas".to_string())
        .expect("atmosphere MPAS target");
    let reg_yaml = set_target_cell(reg_yaml, "hex".to_string()).expect("hex target");
    let reg_yaml = set_refinement_backend(reg_yaml, "cvsm".to_string()).expect("cvsm backend");
    let reg_yaml = set_cvsm_options(
        reg_yaml,
        false,
        None,
        false,
        "coupled".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        8,
        10_000_000,
        5,
    )
    .expect("regional MPAS CVSM cut-out");
    assert_eq!(
        project_summary(reg_yaml)
            .expect("summary")
            .refinement_backend,
        "cvsm"
    );
}

fn active_ocean_project_yaml(name: &str) -> String {
    let yaml = preset_yaml(name, MeshIntentPreset::CoastalOcean);
    let yaml = set_project_target(yaml, "ocean".to_string(), "fvcom".to_string())
        .expect("ocean FVCOM target");
    let yaml = set_target_cell(yaml, "tri".to_string()).expect("tri target");
    let yaml = set_specified_refinement(
        yaml,
        true,
        Some("bbox".to_string()),
        None,
        None,
        None,
        Some(100.0),
        Some(160.0),
        Some(0.0),
        Some(50.0),
        None,
        None,
    )
    .expect("specified bbox refinement");
    set_refinement(yaml, true, true, 1).expect("active refinement")
}

#[test]
fn certified_regional_ocean_admission_reaches_gui_edit_commands() {
    let bbox = set_domain_bbox(
        active_ocean_project_yaml("cmrc_ocean_bbox_backend"),
        100.0,
        160.0,
        0.0,
        50.0,
        None,
    )
    .expect("bbox before CMRC");
    let certified_bbox = set_refinement_backend(bbox, "certified".to_string())
        .expect("single bbox TRI ocean route is supported");
    let bbox_summary = project_summary(certified_bbox.clone()).expect("bbox summary");
    assert_eq!(bbox_summary.domain_shape, "bbox");
    assert_eq!(bbox_summary.refinement_algorithm, "certified");
    let bbox_target_error = set_target_cell(certified_bbox.clone(), "hex".to_string())
        .expect_err("switching active CMRC ocean bbox TRI to HEX must fail");
    assert!(
        bbox_target_error.contains("CMRC regional ocean delivery supports only TRI"),
        "{bbox_target_error}"
    );
    let still_bbox_tri = ProjectConfig::from_yaml(&certified_bbox).expect("original bbox yaml");
    assert_eq!(
        still_bbox_tri.target.cell,
        earthmesh_project::MeshCellKind::Tri
    );

    let close = set_domain_close(
        active_ocean_project_yaml("cmrc_ocean_close_supported"),
        "./masks/domain_close.nml".to_string(),
        "nml".to_string(),
        None,
    )
    .expect("close domain");
    let certified = set_refinement_backend(close, "certified".to_string())
        .expect("single close TRI ocean route is supported");
    let summary = project_summary(certified.clone()).expect("summary");
    assert_eq!(summary.domain_shape, "close");
    assert_eq!(summary.refinement_algorithm, "certified");

    let circle = set_domain_circle(certified.clone(), 130.0, 25.0, 1_000.0, None)
        .expect("switching active CMRC ocean TRI close to circle is supported");
    let circle_summary = project_summary(circle.clone()).expect("circle summary");
    assert_eq!(circle_summary.domain_shape, "circle");
    assert_eq!(circle_summary.refinement_algorithm, "certified");

    let target_error = set_target_cell(certified.clone(), "hex".to_string())
        .expect_err("switching active CMRC ocean TRI to HEX must fail");
    assert!(
        target_error.contains("CMRC regional ocean delivery supports only TRI"),
        "{target_error}"
    );
    let still_tri = ProjectConfig::from_yaml(&certified).expect("original certified yaml");
    assert_eq!(still_tri.target.cell, earthmesh_project::MeshCellKind::Tri);
}

/// Opt-in boundary smoke; runs the real CLI, not external model solvers.
/// See scripts/check_gui_delivery_e2e.py for WebView transport/render verification.
#[test]
#[ignore = "requires EARTHMESH_GUI_E2E_ENGINE and EARTHMESH_GUI_E2E_OUTPUT with land.nc4/ocean.nc4 fixtures"]
fn gui_real_project_delivery_land_atmosphere_ocean() {
    use earthmesh_project::{ColmMeshDeliveryConfig, MeshCellKind, RefinementBackend};
    let _guard = RUN_STATE_TEST_LOCK.lock().unwrap();
    let engine = env::var("EARTHMESH_GUI_E2E_ENGINE").expect("absolute CLI binary path");
    let analysis_engine =
        env::var("EARTHMESH_MKGRD").expect("set EARTHMESH_MKGRD to the same CLI for GUI analysis");
    assert_eq!(
        fs::canonicalize(&analysis_engine).unwrap(),
        fs::canonicalize(&engine).unwrap()
    );
    let root = PathBuf::from(env::var("EARTHMESH_GUI_E2E_OUTPUT").expect("artifact directory"));
    let mut records = Vec::new();
    for (name, kind, cell, format, colm, backend, circle_domain) in [
        (
            "land_tri",
            MeshDomainKind::Land,
            MeshCellKind::Tri,
            ModelFormat::CoLM,
            true,
            RefinementBackend::Certified,
            false,
        ),
        (
            "land_hex",
            MeshDomainKind::Land,
            MeshCellKind::Hex,
            ModelFormat::CoLM,
            true,
            RefinementBackend::MethodC,
            false,
        ),
        (
            "land_native",
            MeshDomainKind::Land,
            MeshCellKind::Tri,
            ModelFormat::CoLM,
            false,
            RefinementBackend::RedGreen,
            false,
        ),
        (
            "atmosphere",
            MeshDomainKind::Atmosphere,
            MeshCellKind::Hex,
            ModelFormat::Mpas,
            false,
            RefinementBackend::Certified,
            false,
        ),
        (
            "regional_circle_grid_only",
            MeshDomainKind::Atmosphere,
            MeshCellKind::Tri,
            ModelFormat::Mpas,
            false,
            RefinementBackend::MethodC,
            true,
        ),
        (
            "ocean",
            MeshDomainKind::Ocean,
            MeshCellKind::Tri,
            ModelFormat::Fvcom,
            false,
            RefinementBackend::Certified,
            false,
        ),
        (
            "ocean_snapped",
            MeshDomainKind::Ocean,
            MeshCellKind::Tri,
            ModelFormat::Fvcom,
            false,
            RefinementBackend::Cvsm,
            true,
        ),
        (
            "grid_only",
            MeshDomainKind::Atmosphere,
            MeshCellKind::Tri,
            ModelFormat::Mpas,
            false,
            RefinementBackend::MethodC,
            false,
        ),
    ] {
        let mut cfg = ProjectConfig::scaffold(
            name,
            MeshIntentPreset::Custom,
            DomainConfig::Global,
            ResolutionSpec::Nxp(3),
        );
        cfg.target.kind = kind;
        cfg.target.cell = cell;
        cfg.target.model_format = format;
        cfg.refinement.enabled = false;
        cfg.refinement.backend = backend;
        cfg.refinement.threshold_enabled = false;
        cfg.data_layers.clear();
        cfg.expert.niter = Some(1);
        cfg.quality.on_violation = ViolationPolicy::Warn;
        if kind == MeshDomainKind::Land || kind == MeshDomainKind::Ocean {
            cfg.data_layers.push(ProjectDataLayer {
                id: "landtype".into(),
                role: ProjectLayerRole::LandType,
                path: root
                    .join(if kind == MeshDomainKind::Land {
                        "land.nc4"
                    } else {
                        "ocean.nc4"
                    })
                    .display()
                    .to_string(),
                enabled: true,
                threshold_value: None,
            });
        }
        let snapped = name == "ocean_snapped";
        if snapped {
            cfg.target.resolution = ResolutionSpec::Nxp(32);
            cfg.refinement.enabled = true;
            cfg.refinement.cvsm.uniform_only = true;
            cfg.domain = DomainConfig::Regional {
                shape: RegionShape::Circle {
                    lon: 114.0,
                    lat: 18.0,
                    radius_km: 1400.0,
                },
                sea_ratio: None,
            };
        } else if circle_domain {
            cfg.domain = DomainConfig::Regional {
                shape: RegionShape::Circle {
                    lon: 113.0,
                    lat: 22.0,
                    // NXP=3 is intentionally coarse for this real-engine smoke;
                    // use a broad circle so the regional mask keeps cells.
                    radius_km: 8_000.0,
                },
                sea_ratio: Some(default_mask_sea_ratio()),
            };
        } else if kind == MeshDomainKind::Ocean {
            let close = root.join("ocean-domain.nml");
            fs::write(
                &close,
                "close_num=4\nclose_refine=0\n100 0\n160 0\n160 50\n100 50\n",
            )
            .unwrap();
            cfg.domain = DomainConfig::Regional {
                shape: RegionShape::Close {
                    path: close.display().to_string(),
                    format: CloseMaskFormat::Nml,
                    boundary: CloseBoundaryMode::Polyline,
                },
                sea_ratio: None,
            };
        }
        if colm {
            cfg.delivery.colm_mesh = Some(ColmMeshDeliveryConfig {
                pixels_per_degree: 1,
            });
        }
        let dir = mesh_runner::project_run_dir(&cfg, Some(root.join(name).display().to_string()))
            .unwrap();
        let yaml = cfg.to_yaml().unwrap();
        fs::write(dir.join("project.yaml"), &yaml).unwrap();
        let run = mesh_process::begin_run().unwrap();
        let mut command =
            mesh_runner::project_cli_command(&engine, &dir.join("project.yaml"), &dir);
        if snapped {
            command.env("EARTHMESH_BOUNDARY_SNAP", "1");
        }
        let child = command
            .stdout(Stdio::piped())
            .stderr(Stdio::piped())
            .spawn()
            .unwrap();
        let logs = Arc::new(Mutex::new(Vec::new()));
        let capture = Arc::clone(&logs);
        let (ok, code, output) =
            mesh_runner::capture_mesh_child_with_logger(child, run.id(), move |line| {
                capture.lock().unwrap().push(line)
            })
            .unwrap();
        fs::write(dir.join("gui.log"), logs.lock().unwrap().join("\n")).unwrap();
        assert!(ok, "{name}: {}", dir.join("gui.log").display());
        let gridfile =
            mesh_runner::require_project_gridfile(&dir, output.gridfile.as_deref()).unwrap();
        let delivery = crate::project_delivery::read_project_delivery(
            &cfg,
            &dir,
            Some(&gridfile),
            output.delivery_report.as_deref(),
            ok,
        )
        .unwrap()
        .unwrap();
        assert_eq!(
            delivery["report"]["model_delivery_status"],
            if name == "land_native" || name == "grid_only" || name == "regional_circle_grid_only" {
                "native_only"
            } else {
                "model_delivered"
            }
        );
        let quality: serde_json::Value = serde_json::from_slice(
            &fs::read(
                delivery["report"]["final_quality"]["report"]
                    .as_str()
                    .unwrap(),
            )
            .unwrap(),
        )
        .unwrap();
        assert_eq!(quality["mesh_name"], gridfile);
        if snapped {
            let min = quality["geometry"]["min_angle_deg"].as_f64().unwrap();
            assert!((cfg.quality.min_angle_deg..38.0).contains(&min), "{min}");
            assert_eq!(quality["verdict"], "pass");
        }
        assert_eq!(delivery["quality"]["verdict"], quality["verdict"]);
        assert_eq!(
            delivery["quality"]["cell_count"],
            quality["geometry"]["cell_count"]
        );
        assert_eq!(
            delivery["quality"]["min_angle_deg"],
            quality["geometry"]["min_angle_deg"]
        );
        let selected = Path::new(&gridfile);
        let final_quality_path = Path::new(
            delivery["report"]["final_quality"]["report"]
                .as_str()
                .unwrap(),
        );
        let report_path = Path::new(delivery["report_path"].as_str().unwrap());
        let originals =
            [selected, final_quality_path, report_path].map(|path| fs::read(path).unwrap());
        let view = if cell == MeshCellKind::Tri {
            "tri"
        } else {
            "hex"
        };
        let gui_quality = mesh_outputs::mesh_quality(
            gridfile.clone(),
            Some(view.into()),
            Some(cfg.quality.min_angle_deg),
            Some("warn".into()),
            None,
        )
        .unwrap();
        let gui_quality = serde_json::to_value(gui_quality).unwrap();
        assert_eq!(gui_quality["cell_count"], quality["geometry"]["cell_count"]);
        assert_eq!(gui_quality["cell_view"], view);
        assert_eq!(
            gui_quality["min_angle_deg"],
            quality["geometry"]["min_angle_deg"]
        );
        assert_eq!(
            gui_quality["max_angle_deg"],
            quality["geometry"]["max_angle_deg"]
        );
        let preview = mesh_outputs::mesh_cell_polygons(
            gridfile.clone(),
            view.into(),
            Some(0),
            Some(50000),
            Some(1),
            None,
        )
        .unwrap();
        let preview: serde_json::Value = serde_json::from_str(&preview).unwrap();
        assert_eq!(
            preview["features"].as_array().unwrap().len() as u64,
            gui_quality["cell_count"].as_u64().unwrap()
        );
        for (path, original) in [selected, final_quality_path, report_path]
            .into_iter()
            .zip(originals)
        {
            assert_eq!(
                fs::read(path).unwrap(),
                original,
                "GUI analysis modified {}",
                path.display()
            );
        }
        let certified = mesh_runner::read_certified_bundle_for_gridfile(&gridfile);
        records.push(serde_json::json!({"name":name,"summary": project_summary(yaml).unwrap(), "quality":quality,"gui_quality":gui_quality,"preview":preview,
            "result":dto::RunResult {ok, code, cell: cell.engine_str().to_string(), outdir:dir.display().to_string(), gridfile:Some(gridfile), delivery:Some(delivery), certified, auto_refine_decisions:Vec::new()}}));
    }
    fs::write(
        root.join("gui-records.json"),
        serde_json::to_vec_pretty(
            &serde_json::json!({"capabilities":project_capabilities().unwrap(),"cases":records}),
        )
        .unwrap(),
    )
    .unwrap();
}

#[test]
fn cvsm_max_passes_l6_roundtrips_through_tauri_commands() {
    let yaml = preset_yaml("cvsm_l6", MeshIntentPreset::AtmosphereMpas);
    let yaml = set_project_target(yaml, "atmosphere".to_string(), "mpas".to_string())
        .expect("atmosphere MPAS target");
    let yaml = set_target_cell(yaml, "hex".to_string()).expect("hex target");
    let yaml = set_specified_refinement(
        yaml,
        true,
        Some("radius".to_string()),
        Some(113.5),
        Some(22.5),
        Some(600.0),
        None,
        None,
        None,
        None,
        None,
        None,
    )
    .expect("specified circle");
    let yaml = set_refinement_backend(yaml, "cvsm".to_string()).expect("cvsm backend");
    let yaml = set_cvsm_options(
        yaml,
        false,
        Some(true),
        false,
        "coupled".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        8,
        10_000_000,
        3,
    )
    .expect("cvsm options");
    let yaml = set_refinement(yaml, true, false, 6).expect("cvsm L6 max_passes");
    let summary = project_summary(yaml).expect("summary");
    assert_eq!(summary.refinement_backend, "cvsm");
    assert_eq!(summary.max_passes, 6);
    assert_eq!(summary.cvsm_maximum_level, 8);
}

#[test]
#[ignore = "requires built earthmesh_cli binary (set EARTHMESH_TEST_CLI_BIN or build earthmesh_cli)"]
fn cvsm_mpas_cdf5_real_sidecar_run_emits_cdf5_mesh_and_certificate() {
    let _guard = RUN_STATE_TEST_LOCK.lock().expect("lock run-state test");
    let repo_root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let sidecar = env::var_os("EARTHMESH_TEST_CLI_BIN")
        .map(PathBuf::from)
        .or_else(|| {
            engine::source_sidecar_candidates(&repo_root)
                .into_iter()
                .chain([
                    repo_root.join("target/release/earthmesh_cli"),
                    repo_root.join("target/debug/earthmesh_cli"),
                ])
                .find(|p| p.is_file())
        })
        .expect("earthmesh_cli binary missing; set EARTHMESH_TEST_CLI_BIN or build earthmesh_cli")
        .canonicalize()
        .expect("resolve the selected CLI sidecar");

    let root = std::env::temp_dir().join(format!(
        "earthmesh_gui_cvsm_cdf5_e2e_{}",
        std::process::id()
    ));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).expect("create isolated e2e dir");

    let yaml = scaffold_project(
        "gui_cvsm_cdf5_n16".to_string(),
        "AtmosphereMpas".to_string(),
        Some(16),
        None,
        None,
    )
    .expect("scaffold n16");
    let yaml = set_project_target(yaml, "atmosphere".to_string(), "mpas".to_string())
        .expect("mpas target");
    let yaml = set_target_cell(yaml, "hex".to_string()).expect("hex");
    let yaml = set_mpas_netcdf_format(yaml, Some("cdf5".to_string())).expect("cdf5 format");
    let yaml = set_refinement_backend(yaml, "cvsm".to_string()).expect("cvsm backend");
    let yaml = set_cvsm_options(
        yaml,
        true,
        None,
        false,
        "coupled".to_string(),
        "domain_quality_38_to_82_v1".to_string(),
        8,
        10_000_000,
        3,
    )
    .expect("cvsm uniform options");
    let yaml = set_refinement(yaml, true, false, 0).expect("enable uniform cvsm");
    let yaml_path = root.join("project.yaml");
    fs::write(&yaml_path, &yaml).expect("write project.yaml");

    let run = mesh_process::begin_run().expect("reserve run");
    let logs = Arc::new(Mutex::new(Vec::new()));
    let captured = Arc::clone(&logs);
    let child = Command::new(&sidecar)
        .arg("--project")
        .arg(&yaml_path)
        .current_dir(&root)
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()
        .expect("spawn staged sidecar");
    let (ok, code, reported) =
        mesh_runner::capture_mesh_child_with_logger(child, run.id(), move |line| {
            captured.lock().unwrap().push(line)
        })
        .expect("capture sidecar");
    assert!(
        ok && code == Some(0),
        "sidecar failed (code={code:?}): {}",
        logs.lock().unwrap().join("\n")
    );
    let gridfile = reported
        .gridfile
        .expect("sidecar must report final gridfile");
    assert!(
        Path::new(&gridfile).is_file(),
        "reported gridfile missing: {gridfile}"
    );
    let bundle = mesh_runner::read_certified_bundle_for_gridfile(&gridfile)
        .expect("CVSM certified bundle must load");
    assert_eq!(bundle["certificate"]["backend"], "cvsm");
    assert_eq!(bundle["certificate"]["mode"], "uniform");
    assert_eq!(bundle["certificate"]["coarsening_strategy"], "cvsm_uniform");
    assert_eq!(
        bundle["certificate"]["product_outcome"],
        "certified_adaptive"
    );
    // NXP=16 icosahedral sphere: 10 * 16^2 + 2 = 2562 primal vertices.
    assert_eq!(bundle["certificate"]["geometry"]["vertices"], 2562);

    let delivery = crate::project_delivery::read_project_delivery(
        &ProjectConfig::from_yaml(&yaml).unwrap(),
        &root,
        Some(&gridfile),
        reported.delivery_report.as_deref(),
        ok,
    )
    .expect("Studio must accept the selected CLI delivery")
    .expect("CLI must report its project delivery");
    let mesh_nc = Path::new(
        delivery["report"]["model_artifacts"]["mpas_mesh_input"]
            .as_str()
            .expect("MPAS CDF-5 mesh.nc must be delivered"),
    );
    let magic = fs::read(mesh_nc).expect("read mesh.nc");
    assert!(
        magic.starts_with(b"CDF\x05"),
        "expected CDF-5 magic header in {}, got {:?}",
        mesh_nc.display(),
        &magic[..magic.len().min(8)]
    );
    let _ = fs::remove_dir_all(root);
}

#[test]
fn preserve_unexposed_project_fields_keeps_cvsm_backend_for_high_max_passes() {
    let mut base = ProjectConfig::scaffold(
        "cvsm_high_passes",
        MeshIntentPreset::AtmosphereMpas,
        DomainConfig::Global,
        ResolutionSpec::Nxp(16),
    );
    base.refinement.enabled = false;
    base.refinement.max_passes = 0;
    base.refinement.backend = earthmesh_project::RefinementBackend::Cvsm;
    base.refinement.cvsm.maximum_level = 8;
    base.expert.max_iter_spc = Some(8);
    let base_yaml = base.to_yaml().expect("base cvsm yaml must serialize");

    let scaffold = ProjectConfig::scaffold(
        "cvsm_high_passes",
        MeshIntentPreset::AtmosphereMpas,
        DomainConfig::Global,
        ResolutionSpec::Nxp(16),
    );
    let scaffold_yaml = scaffold.to_yaml().expect("scaffold yaml");
    let merged =
        preserve_unexposed_project_fields(base_yaml, scaffold_yaml, false).expect("preserve ok");
    let parsed = ProjectConfig::from_yaml(&merged).expect("merged yaml parses");
    assert_eq!(
        parsed.refinement.backend,
        earthmesh_project::RefinementBackend::Cvsm
    );
    assert_eq!(parsed.expert.max_iter_spc, Some(8));
}

#[test]
fn project_summary_handles_domain_export_policy() {
    let mut cfg = ProjectConfig::scaffold(
        "domain_export_summary",
        MeshIntentPreset::AtmosphereMpas,
        DomainConfig::Regional {
            shape: earthmesh_project::RegionShape::Bbox {
                w: 110.0,
                e: 120.0,
                s: 20.0,
                n: 30.0,
            },
            sea_ratio: None,
        },
        ResolutionSpec::Nxp(40),
    );
    cfg.refinement.backend = earthmesh_project::RefinementBackend::Certified;
    cfg.quality.quality_policy = earthmesh_project::QualityPolicy::DomainExport;
    cfg.quality.spatial_quality_domain = Some(earthmesh_project::SpatialQualityDomain {
        spec: earthmesh_project::SpatialQualityDomainSpec::Global,
        critical_features: Vec::new(),
        working_halo: earthmesh_project::DistanceSpec::GraphRings(0),
    });
    let yaml = cfg.to_yaml().expect("domain export yaml");
    let summary = project_summary(yaml).expect("project_summary must succeed on DomainExport");
    assert_eq!(summary.nxp, Some(40));
    assert!(summary.effective_nxp > 0);
}

#[test]
fn preserve_unexposed_project_fields_drops_incompatible_delivery_on_model_switch() {
    let mut base = ProjectConfig::scaffold(
        "mpas_cdf5_to_colm",
        MeshIntentPreset::Custom,
        DomainConfig::Global,
        ResolutionSpec::Nxp(16),
    );
    base.target.kind = MeshDomainKind::Atmosphere;
    base.target.cell = earthmesh_project::MeshCellKind::Hex;
    base.target.model_format = ModelFormat::Mpas;
    base.delivery.mpas_netcdf_format = Some(earthmesh_project::MpasNetcdfFormat::Cdf5);
    base.refinement.enabled = false;
    base.refinement.max_passes = 0;

    let mut colm_scaffold = ProjectConfig::scaffold(
        "mpas_cdf5_to_colm",
        MeshIntentPreset::HydrologyLand,
        DomainConfig::Global,
        ResolutionSpec::Nxp(16),
    );
    colm_scaffold.target.kind = MeshDomainKind::Land;
    colm_scaffold.target.cell = earthmesh_project::MeshCellKind::Hex;
    colm_scaffold.target.model_format = ModelFormat::CoLM;
    colm_scaffold.refinement.enabled = false;
    colm_scaffold.refinement.max_passes = 0;

    let merged = preserve_unexposed_project_fields(
        base.to_yaml().expect("base yaml"),
        colm_scaffold.to_yaml().expect("colm yaml"),
        false,
    )
    .expect("switching MPAS CDF-5 to CoLM must not fail on stale mpas_netcdf_format");
    let parsed = ProjectConfig::from_yaml(&merged).expect("merged yaml parses");
    assert_eq!(parsed.target.model_format, ModelFormat::CoLM);
    assert!(parsed.delivery.mpas_netcdf_format.is_none());
}

#[test]
fn set_specified_refinement_preserves_dormant_geometry_when_requested() {
    let mut cfg = ProjectConfig::scaffold(
        "dormant_circle",
        MeshIntentPreset::AtmosphereMpas,
        DomainConfig::Global,
        ResolutionSpec::Nxp(16),
    );
    cfg.refinement.enabled = false;
    cfg.refinement.max_passes = 0;
    cfg.refinement.specified_circle = Some(earthmesh_project::SpecifiedCircleRefinements::One(
        earthmesh_project::SpecifiedCircleRefinement {
            lon: 114.0,
            lat: 22.0,
            radius_km: 600.0,
        },
    ));
    let yaml = cfg.to_yaml().expect("yaml");
    let kept = set_specified_refinement(
        yaml,
        false,
        Some("radius".to_string()),
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        None,
        Some(true),
    )
    .expect("preserve dormant circle");
    let parsed = ProjectConfig::from_yaml(&kept).expect("parse kept");
    assert!(!parsed.refinement.enabled);
    assert!(parsed.refinement.specified_circle.is_some());
}
