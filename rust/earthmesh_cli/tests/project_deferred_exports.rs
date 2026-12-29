mod support;

use earthmesh_project::{
    CloseBoundaryMode, CloseMaskFormat, DomainConfig, MeshCellKind, MeshDomainKind,
    MeshIntentPreset, ModelFormat, ProjectConfig, ProjectDataLayer, ProjectLayerRole,
    RefinementBackend, RegionShape, ResolutionSpec, ViolationPolicy,
};
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};

fn root(name: &str) -> PathBuf {
    let path = std::env::temp_dir().join(format!("project_deferred_{name}_{}", std::process::id()));
    if path.exists() {
        fs::remove_dir_all(&path).unwrap();
    }
    fs::create_dir_all(&path).unwrap();
    path
}

fn files(root: &Path) -> Vec<PathBuf> {
    let mut pending = vec![root.to_path_buf()];
    let mut files = Vec::new();
    while let Some(dir) = pending.pop() {
        for entry in fs::read_dir(dir).unwrap() {
            let path = entry.unwrap().path();
            if path.is_dir() {
                pending.push(path);
            } else {
                files.push(path);
            }
        }
    }
    files.sort();
    files
}

fn field<'a>(stdout: &'a str, key: &str) -> &'a str {
    stdout
        .lines()
        .find_map(|line| line.strip_prefix(key))
        .unwrap_or_else(|| panic!("missing {key}: {stdout}"))
}

fn run(root: &Path, project: &ProjectConfig) -> std::process::Output {
    let path = root.join("project.yaml");
    fs::write(&path, project.to_yaml().unwrap()).unwrap();
    support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(root)
            .arg("--project")
            .arg(&path)
            .args(["--max-tris", "100000", "--quiet"]),
    )
    .unwrap()
}

fn project() -> ProjectConfig {
    let mut p = ProjectConfig::scaffold(
        "deferred_exports",
        MeshIntentPreset::Custom,
        DomainConfig::Global,
        ResolutionSpec::Nxp(3),
    );
    p.target.kind = MeshDomainKind::Atmosphere;
    p.target.cell = MeshCellKind::Hex;
    p.target.model_format = ModelFormat::Mpas;
    p.refinement.backend = RefinementBackend::Certified;
    p.refinement.enabled = false;
    p.quality.on_violation = ViolationPolicy::Warn;
    p.data_layers.clear();
    p.expert.niter = Some(1);
    p
}

#[test]
fn project_cmrc_mpas_only_publishes_the_selected_final_model_bundle() {
    let root = root("cmrc_mpas");
    let output = run(&root, &project());
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(output.status.success(), "{stdout}\n{stderr}");
    let mesh = Path::new(field(&stdout, "mpas_mesh_input="));
    let graph = Path::new(field(&stdout, "mpas_graph_info="));
    assert!(mesh.is_file() && graph.is_file());
    assert!(
        stdout.find("project_final_quality=").unwrap() < stdout.find("mpas_mesh_input=").unwrap()
    );
    let paths = files(&root);
    assert_compiled_target(&paths, "MPAS");
    assert_deferred_manifest(&paths);
    let early = paths
        .into_iter()
        .filter(|p| {
            p.file_name()
                .unwrap()
                .to_string_lossy()
                .starts_with("MPASOUT_")
        })
        .collect::<Vec<_>>();
    assert!(
        early.is_empty(),
        "pre-admission MPAS artifacts remain: {early:?}\n{stdout}\n{stderr}"
    );
    fs::remove_dir_all(root).unwrap();
}

fn assert_compiled_target(paths: &[PathBuf], format: &str) {
    let nml = paths
        .iter()
        .find(|p| p.file_name().unwrap() == "project.nml")
        .unwrap();
    let config =
        earthmesh_core::EarthmeshConfig::from_mkgrd_namelist(&fs::read_to_string(nml).unwrap())
            .unwrap();
    assert!(config.defer_model_exports);
    assert_eq!(config.output_format, format);
}

fn assert_deferred_manifest(paths: &[PathBuf]) {
    let manifest = paths
        .iter()
        .filter(|p| p.to_string_lossy().ends_with("_manifest.json"))
        .map(|p| serde_json::from_slice::<serde_json::Value>(&fs::read(p).unwrap()).unwrap())
        .find(|m| m["backend"] == "certified")
        .unwrap();
    for key in ["mpas", "mpas_graph_info", "fvcom_2dm"] {
        assert!(manifest[key].is_null(), "{key}: {manifest}");
    }
    for key in ["gridfile", "certificate", "resources", "ready"] {
        assert!(
            Path::new(manifest[key].as_str().unwrap()).is_file(),
            "{key}: {manifest}"
        );
    }
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(manifest["resources"].as_str().unwrap()).unwrap())
            .unwrap();
    assert!(resources["mpas"].is_null());
    for key in ["mpas", "mpas_graph_info", "fvcom_2dm"] {
        assert!(
            resources["artifact_bytes"][key].is_null(),
            "{key}: {resources}"
        );
    }
}

#[test]
fn project_ocean_defers_cmrc_and_gridinit_fvcom_until_selected_final_delivery() {
    let root = root("regional");
    let landtype = root.join("landtype.nc4");
    let mut f = earthmesh_cli::create_netcdf_quiet(&landtype).unwrap();
    // The Project CLI validates the real 120/degree source dimensions. Write
    // compressed ocean values explicitly; missing/fill values are not ocean.
    f.add_dimension("longitude", 43_200).unwrap();
    f.add_dimension("latitude", 21_600).unwrap();
    let mut land = f
        .add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap();
    land.set_chunking(&[360, 180]).unwrap();
    land.set_compression(1, true).unwrap();
    let stripe = vec![0_i8; 360 * 21_600];
    for lon in (0..43_200).step_by(360) {
        land.put_values(&stripe, (lon..lon + 360, ..)).unwrap();
    }
    f.close().unwrap();
    let close = root.join("domain.nml");
    fs::write(
        &close,
        "close_num=4\nclose_refine=0\n100 0\n160 0\n160 50\n100 50\n",
    )
    .unwrap();
    for backend in [RefinementBackend::Certified, RefinementBackend::MethodC] {
        for format in [ModelFormat::Fvcom, ModelFormat::Mpas] {
            let case = root.join(format!("{backend:?}_{format:?}"));
            fs::create_dir(&case).unwrap();
            let mut p = project();
            p.target.kind = MeshDomainKind::Ocean;
            p.target.cell = MeshCellKind::Tri;
            p.target.model_format = format;
            p.refinement.backend = backend;
            p.domain = DomainConfig::Regional {
                shape: RegionShape::Close {
                    path: close.display().to_string(),
                    format: CloseMaskFormat::Nml,
                    boundary: CloseBoundaryMode::Polyline,
                },
                sea_ratio: None,
            };
            p.data_layers = vec![ProjectDataLayer {
                id: "landtype".into(),
                role: ProjectLayerRole::LandType,
                path: landtype.display().to_string(),
                enabled: true,
                threshold_value: None,
            }];
            let output = run(&case, &p);
            let stdout = String::from_utf8_lossy(&output.stdout);
            let stderr = String::from_utf8_lossy(&output.stderr);
            assert!(
                output.status.success(),
                "{backend:?}/{format:?}: {stdout}\n{stderr}"
            );
            let paths = files(&case);
            assert_compiled_target(
                &paths,
                if format == ModelFormat::Fvcom {
                    "FVCOM"
                } else {
                    "MPAS"
                },
            );
            if backend == RefinementBackend::Certified {
                assert_deferred_manifest(&paths);
            }
            let models: Vec<_> = paths
                .iter()
                .filter(|p| p.extension().is_some_and(|e| e == "2dm"))
                .collect();
            if format == ModelFormat::Fvcom {
                assert_eq!(models.len(), 1, "premature FVCOM: {models:?}");
                let delivered = Path::new(field(&stdout, "fvcom_mesh_input="));
                assert_eq!(
                    models[0].canonicalize().unwrap(),
                    delivered.canonicalize().unwrap()
                );
                assert!(
                    stdout.find("project_final_quality=").unwrap()
                        < stdout.find("fvcom_mesh_input=").unwrap()
                );
                let native_quality: serde_json::Value = serde_json::from_slice(
                    &fs::read(field(&stdout, "project_final_quality=")).unwrap(),
                )
                .unwrap();
                let native = Path::new(native_quality["mesh_name"].as_str().unwrap());
                let context =
                    earthmesh_cli::obc_boundary_io::read_gridfile_obc_order(native).unwrap();
                assert!(context.is_some(), "regional native mesh lost OBC context");
            } else {
                assert!(
                    models.is_empty(),
                    "grid-only target leaked FVCOM: {models:?}"
                );
                assert!(!stdout.contains("mpas_mesh_input="));
            }
        }
    }
    fs::remove_dir_all(root).unwrap();
}

#[test]
fn project_hfield_block_keeps_diagnostics_without_model_artifacts() {
    let root = root("blocked");
    let text = fs::read_to_string(
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/projects/auto_refine.yaml"),
    )
    .unwrap()
    .replace(
        "refinement:\n",
        "refinement:\n  hfield:\n    enabled: true\n    max_level: 2\n    base_m: 1000.0\n",
    )
    .replace("!Nxp 40", "!Nxp 9")
    .replace("max_passes: 1", "max_passes: 2")
    .replace("on_violation: AutoRefine", "on_violation: Block");
    let output = run(&root, &ProjectConfig::from_yaml(&text).unwrap());
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(!output.status.success(), "{stdout}\n{stderr}");
    assert!(
        stderr.contains("h-field") || stderr.contains("project quality gate failed"),
        "{stderr}"
    );
    assert!(!stdout.contains("mpas_mesh_input="));
    assert!(!stdout.contains("project_delivery_report="));
    assert!(!stdout.contains("project_model_delivery_status="));
    let paths = files(&root);
    assert!(!paths
        .iter()
        .any(|p| p.file_name().unwrap() == "project_delivery.json"));
    // This HField failure occurs before final-quality artifacts are written;
    // the existing failure cleanup keeps the run manifest and stderr diagnostic.
    let manifest: serde_json::Value =
        serde_json::from_slice(&fs::read(root.join("run_manifest.json")).unwrap()).unwrap();
    assert_eq!(manifest["status"], "failed");
    assert!(!manifest["warnings"].as_array().unwrap().is_empty());
    assert!(!paths.iter().any(|p| {
        let name = p.file_name().unwrap().to_string_lossy();
        name.starts_with("MPASOUT_")
            || name == "mesh.nc4"
            || name == "mesh.nc"
            || name == "graph.info"
    }));
    fs::remove_dir_all(root).unwrap();
}

#[test]
fn project_delivery_outcome_distinguishes_model_artifacts_from_native_only() {
    let root = root("outcome");
    for format in [
        ModelFormat::CoLM,
        ModelFormat::Mpas,
        ModelFormat::MpasOcean,
        ModelFormat::MpasSimple,
        ModelFormat::Icon,
        ModelFormat::Fvcom,
    ] {
        for cell in [MeshCellKind::Tri, MeshCellKind::Hex] {
            for colm_enabled in [false, true] {
                if colm_enabled && format != ModelFormat::CoLM {
                    continue;
                }
                let case = root.join(format!("{format:?}_{cell:?}_{colm_enabled}"));
                fs::create_dir(&case).unwrap();
                let mut p = project();
                p.target.kind = MeshDomainKind::Earth;
                p.target.model_format = format;
                p.target.cell = cell;
                p.refinement.backend = RefinementBackend::MethodC;
                if colm_enabled {
                    p.delivery.colm_mesh = Some(earthmesh_project::ColmMeshDeliveryConfig {
                        pixels_per_degree: 1,
                    });
                }
                let output = run(&case, &p);
                let stdout = String::from_utf8_lossy(&output.stdout);
                let stderr = String::from_utf8_lossy(&output.stderr);
                assert!(
                    output.status.success(),
                    "{format:?}/{cell:?}: {stdout}\n{stderr}"
                );
                let path = Path::new(field(&stdout, "project_delivery_report="));
                let delivery: serde_json::Value =
                    serde_json::from_slice(&fs::read(path).unwrap()).unwrap();
                assert_eq!(delivery["kind"], "earthmesh_project_delivery");
                assert_eq!(delivery["schema_version"], 1);
                let quality_path = Path::new(field(&stdout, "project_final_quality="));
                assert_eq!(path.parent(), quality_path.parent());
                let quality: serde_json::Value =
                    serde_json::from_slice(&fs::read(quality_path).unwrap()).unwrap();
                assert_eq!(delivery["gridfile"], quality["mesh_name"]);
                assert_eq!(
                    delivery["gridfile"],
                    field(&stdout, "project_final_gridfile=")
                );
                assert!(Path::new(delivery["gridfile"].as_str().unwrap()).is_file());
                assert_eq!(
                    delivery["final_quality"]["report"],
                    quality_path.to_str().unwrap()
                );
                assert_eq!(
                    delivery["final_quality"]["verdict"],
                    field(&stdout, "project_final_quality_verdict=")
                );
                let target = earthmesh_project::ProjectTargetTriple::from(&p.target);
                assert_eq!(delivery["target"], serde_json::to_value(target).unwrap());
                assert_eq!(
                    delivery["capability"],
                    serde_json::to_value(target.output_delivery()).unwrap()
                );
                let expected: &[&str] = match (format, cell, colm_enabled) {
                    (ModelFormat::CoLM, _, true) => &["colm_mesh_input"],
                    (ModelFormat::Icon, MeshCellKind::Tri, _) => &["icon_mesh_input"],
                    (ModelFormat::Fvcom, MeshCellKind::Tri, _) => {
                        &["fvcom_mesh_input", "fvcom_grd", "fvcom_obc"]
                    }
                    (ModelFormat::MpasSimple, MeshCellKind::Hex, _) => &["mpas_mesh_input"],
                    (ModelFormat::Mpas | ModelFormat::MpasOcean, MeshCellKind::Hex, _) => {
                        &["mpas_mesh_input", "mpas_graph_info"]
                    }
                    _ => &[],
                };
                let artifacts = delivery["model_artifacts"].as_object().unwrap();
                assert_eq!(artifacts.len(), expected.len());
                let status = if expected.is_empty() {
                    "native_only"
                } else {
                    "model_delivered"
                };
                assert_eq!(delivery["model_delivery_status"], status);
                assert_eq!(field(&stdout, "project_model_delivery_status="), status);
                if expected.is_empty() {
                    let reason = delivery["skipped_reason"].as_str().unwrap();
                    if let Some(expected) = target.skipped_adapter_reason() {
                        assert_eq!(reason, expected);
                    } else {
                        assert_eq!(reason, "CoLM mesh raster delivery is not configured");
                    }
                } else {
                    assert!(delivery["skipped_reason"].is_null());
                }
                for key in expected {
                    let value = artifacts[*key].as_str().unwrap();
                    assert!(Path::new(value).is_file());
                    assert_eq!(value, field(&stdout, &format!("{key}=")));
                    assert!(
                        stdout.find(&format!("{key}=")).unwrap()
                            < stdout.find("project_delivery_report=").unwrap()
                    );
                }
                let manifest: serde_json::Value =
                    serde_json::from_slice(&fs::read(case.join("run_manifest.json")).unwrap())
                        .unwrap();
                assert_eq!(manifest["status"], "completed");
            }
        }
    }
    fs::remove_dir_all(root).unwrap();
}

#[test]
fn project_regional_bbox_ocean_redgreen_and_cmrc_deliver_fvcom_with_obc() {
    let root = root("regional_bbox_fvcom");
    let landtype = root.join("landtype.nc4");
    let mut f = earthmesh_cli::create_netcdf_quiet(&landtype).unwrap();
    f.add_dimension("longitude", 43_200).unwrap();
    f.add_dimension("latitude", 21_600).unwrap();
    let mut land = f
        .add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap();
    land.set_chunking(&[360, 180]).unwrap();
    land.set_compression(1, true).unwrap();
    let stripe = vec![0_i8; 360 * 21_600];
    for lon in (0..43_200).step_by(360) {
        land.put_values(&stripe, (lon..lon + 360, ..)).unwrap();
    }
    f.close().unwrap();

    let bbox = RegionShape::Bbox {
        w: 100.0,
        e: 160.0,
        s: 0.0,
        n: 50.0,
    };
    let circle = RegionShape::Circle {
        lon: 130.0,
        lat: 25.0,
        radius_km: 1_800.0,
    };

    for (label, backend, refine, shape) in [
        (
            "redgreen_refined",
            RefinementBackend::RedGreen,
            true,
            bbox.clone(),
        ),
        (
            "cmrc_base",
            RefinementBackend::Certified,
            false,
            bbox.clone(),
        ),
        (
            "cmrc_refined",
            RefinementBackend::Certified,
            true,
            bbox.clone(),
        ),
        (
            "cmrc_circle_refined",
            RefinementBackend::Certified,
            true,
            circle,
        ),
        ("method_c_base", RefinementBackend::MethodC, false, bbox),
    ] {
        let case = root.join(label);
        fs::create_dir(&case).unwrap();
        let mut p = project();
        p.target.kind = MeshDomainKind::Ocean;
        p.target.cell = MeshCellKind::Tri;
        p.target.resolution = ResolutionSpec::Nxp(10);
        p.target.model_format = ModelFormat::Fvcom;
        p.refinement.backend = backend;
        p.refinement.enabled = refine;
        if refine {
            p.refinement.max_passes = 1;
            p.refinement.specified_circle =
                Some(earthmesh_project::SpecifiedCircleRefinements::One(
                    earthmesh_project::SpecifiedCircleRefinement {
                        lon: 130.0,
                        lat: 25.0,
                        radius_km: 600.0,
                    },
                ));
            p.expert.niter_refine = Some(1);
        }
        p.domain = DomainConfig::Regional {
            shape,
            sea_ratio: None,
        };
        p.data_layers = vec![ProjectDataLayer {
            id: "landtype".into(),
            role: ProjectLayerRole::LandType,
            path: landtype.display().to_string(),
            enabled: true,
            threshold_value: None,
        }];
        let output = run(&case, &p);
        let stdout = String::from_utf8_lossy(&output.stdout);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(output.status.success(), "{label}: {stdout}\n{stderr}");
        let delivered = Path::new(field(&stdout, "fvcom_mesh_input="));
        assert!(
            delivered.is_file(),
            "{label}: missing {}",
            delivered.display()
        );
        let text = fs::read_to_string(delivered).unwrap();
        assert!(text.starts_with("MESH2D"), "{label}: invalid 2dm header");
        assert!(
            stdout.contains("fvcom_boundary_status=open_chains_preserved"),
            "{label}: expected open_chains_preserved:\n{stdout}\n{stderr}"
        );
        assert!(
            text.contains("\nNS "),
            "{label}: expected NS open-boundary records in .2dm:\n{text}"
        );
        let native_quality: serde_json::Value =
            serde_json::from_slice(&fs::read(field(&stdout, "project_final_quality=")).unwrap())
                .unwrap();
        let native = Path::new(native_quality["mesh_name"].as_str().unwrap());
        let obc = earthmesh_cli::obc_boundary_io::read_gridfile_obc_order(native).unwrap();
        assert!(
            obc.is_some(),
            "{label}: regional Bbox ocean native gridfile missing OBC"
        );
    }

    // Mixed land+ocean regional bbox (land=1 on west 100..125, ocean=0 on east 125..160)
    // must classify open-ocean boundary nodes as OBC and coastal land-adjacent nodes as IBC.
    let mixed_landtype = root.join("mixed_landtype.nc4");
    let mut mf = earthmesh_cli::create_netcdf_quiet(&mixed_landtype).unwrap();
    mf.add_dimension("longitude", 43_200).unwrap();
    mf.add_dimension("latitude", 21_600).unwrap();
    let mut mland = mf
        .add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap();
    mland.set_chunking(&[360, 180]).unwrap();
    mland.set_compression(1, true).unwrap();
    let ocean_stripe = vec![0_i8; 360 * 21_600];
    let land_stripe = vec![1_i8; 360 * 21_600];
    for lon in (0..43_200).step_by(360) {
        let deg_lon = -180.0 + (lon as f64) / 120.0;
        let data = if deg_lon < 125.0 {
            &land_stripe
        } else {
            &ocean_stripe
        };
        mland.put_values(data, (lon..lon + 360, ..)).unwrap();
    }
    mf.close().unwrap();

    let mixed_case = root.join("cmrc_mixed_coast_obc");
    fs::create_dir(&mixed_case).unwrap();
    let mut mp = project();
    mp.target.kind = MeshDomainKind::Ocean;
    mp.target.cell = MeshCellKind::Tri;
    mp.target.resolution = ResolutionSpec::Nxp(12);
    mp.target.model_format = ModelFormat::Fvcom;
    mp.refinement.backend = RefinementBackend::Certified;
    mp.refinement.enabled = false;
    mp.domain = DomainConfig::Regional {
        shape: RegionShape::Bbox {
            w: 100.0,
            e: 160.0,
            s: 0.0,
            n: 50.0,
        },
        sea_ratio: None,
    };
    mp.data_layers = vec![ProjectDataLayer {
        id: "landtype".into(),
        role: ProjectLayerRole::LandType,
        path: mixed_landtype.display().to_string(),
        enabled: true,
        threshold_value: None,
    }];
    let m_out = run(&mixed_case, &mp);
    let m_stdout = String::from_utf8_lossy(&m_out.stdout);
    let m_stderr = String::from_utf8_lossy(&m_out.stderr);
    assert!(m_out.status.success(), "mixed: {m_stdout}\n{m_stderr}");
    assert!(
        m_stdout.contains("fvcom_boundary_status=open_chains_preserved"),
        "mixed: expected open_chains_preserved:\n{m_stdout}\n{m_stderr}"
    );
    let m_quality: serde_json::Value =
        serde_json::from_slice(&fs::read(field(&m_stdout, "project_final_quality=")).unwrap())
            .unwrap();
    let m_native = Path::new(m_quality["mesh_name"].as_str().unwrap());
    let m_obc = earthmesh_cli::obc_boundary_io::read_gridfile_obc_order(m_native)
        .unwrap()
        .expect("mixed OBC order");
    let obc_nodes = m_obc.iter().filter(|&&id| id > 1).count();
    let total_bdy_edges = m_quality["topology"]["boundary_edge_count"]
        .as_u64()
        .unwrap() as usize;
    assert!(
        obc_nodes > 0 && obc_nodes < total_bdy_edges,
        "mixed coast must separate OBC from IBC: obc_nodes={obc_nodes}, total_bdy_edges={total_bdy_edges}"
    );

    fs::remove_dir_all(root).unwrap();
}
