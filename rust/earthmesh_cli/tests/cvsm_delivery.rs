mod support;

use earthmesh_project::{
    CertifiedDeliveryMode, DomainConfig, MeshCellKind, MeshDomainKind, MeshIntentPreset,
    ModelFormat, MpasNetcdfFormat, ProjectConfig, ProjectDataLayer, ProjectLayerRole,
    RefinementBackend, RegionShape, ResolutionSpec, SpecifiedCircleRefinement,
    SpecifiedCircleRefinements, ThresholdCriterionConfig, ThresholdField, ViolationPolicy,
};
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};

fn root(name: &str) -> PathBuf {
    let root = std::env::temp_dir().join(format!("cvsm_delivery_{name}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    root
}

fn run_project(root: &Path, project: &ProjectConfig, name: &str) -> std::process::Output {
    let path = root.join(format!("{name}.yaml"));
    fs::write(&path, project.to_yaml().unwrap()).unwrap();
    support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(root)
            .args([
                "--project",
                path.to_str().unwrap(),
                "--max-tris",
                "200000",
                "--quiet",
            ]),
    )
    .unwrap_or_else(|error| panic!("run Project CLI: {error}"))
}

fn find_files(dir: &Path, pred: &dyn Fn(&Path) -> bool, out: &mut Vec<PathBuf>) {
    let Ok(entries) = fs::read_dir(dir) else {
        return;
    };
    for entry in entries.flatten() {
        let p = entry.path();
        if p.is_dir() {
            find_files(&p, pred, out);
        } else if pred(&p) {
            out.push(p);
        }
    }
}

fn load_certificate(dir: &Path) -> serde_json::Value {
    let mut certs = Vec::new();
    find_files(
        dir,
        &|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n == "certified_certificate.json")
        },
        &mut certs,
    );
    assert!(
        !certs.is_empty(),
        "expected certified_certificate.json under {}",
        dir.display()
    );
    certs.sort();
    serde_json::from_str(&fs::read_to_string(&certs[0]).unwrap()).unwrap()
}

fn assert_no_cmrc_leak(stderr: &str) {
    assert!(
        !stderr.to_ascii_lowercase().contains("cmrc"),
        "unexpected CMRC leak in CVSM stderr:\n{stderr}"
    );
}

fn assert_cdf5_magic(path: &Path) {
    let bytes = fs::read(path).unwrap();
    assert!(
        bytes.starts_with(b"CDF\x05"),
        "expected CDF-5 magic in {}, got {:?}",
        path.display(),
        &bytes[..bytes.len().min(4)]
    );
}

fn base_cvsm_project(
    name: &str,
    domain: DomainConfig,
    kind: MeshDomainKind,
    model_format: ModelFormat,
    cell: MeshCellKind,
    nxp: i32,
) -> ProjectConfig {
    let mut p = ProjectConfig::scaffold(name, MeshIntentPreset::Custom, domain, ResolutionSpec::Nxp(nxp));
    p.target.kind = kind;
    p.target.model_format = model_format;
    p.target.cell = cell;
    p.quality.on_violation = ViolationPolicy::Warn;
    p.refinement.enabled = true;
    p.refinement.backend = RefinementBackend::Cvsm;
    p.refinement.threshold_enabled = false;
    p.refinement.cvsm.delivery = match cell {
        MeshCellKind::Tri => CertifiedDeliveryMode::Tri,
        MeshCellKind::Hex => CertifiedDeliveryMode::Coupled,
    };
    p
}

#[test]
fn cvsm_uniform_mpas_cdf5_delivers_zero_defect_without_refinement_source() {
    let dir = root("uniform_mpas");
    let mut p = base_cvsm_project(
        "cvsm_uniform_mpas",
        DomainConfig::Global,
        MeshDomainKind::Atmosphere,
        ModelFormat::Mpas,
        MeshCellKind::Hex,
        8,
    );
    p.refinement.max_passes = 0;
    p.refinement.specified_circle = None;
    p.refinement.specified_bbox = None;
    p.refinement.specified_close = None;
    p.refinement.cvsm.uniform_only = true;
    p.delivery.mpas_netcdf_format = Some(MpasNetcdfFormat::Cdf5);

    let out = run_project(&dir, &p, "uniform_mpas");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "uniform");
    assert_eq!(cert["coarsening_strategy"], "cvsm_uniform");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    assert_eq!(cert["geometry"]["vertices"], 642);
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);

    let mut mpas_files = Vec::new();
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n == "mesh.nc")
        },
        &mut mpas_files,
    );
    assert!(!mpas_files.is_empty(), "expected MPAS mesh.nc under {}", dir.display());
    for f in &mpas_files {
        assert_cdf5_magic(f);
    }
}

#[test]
fn cvsm_conformal_stretch_icon_certifies_fixed_cell_count_and_delivers_icon() {
    let dir = root("stretch_icon");
    let mut p = base_cvsm_project(
        "cvsm_stretch_icon",
        DomainConfig::Global,
        MeshDomainKind::Atmosphere,
        ModelFormat::Icon,
        MeshCellKind::Tri,
        16,
    );
    p.refinement.max_passes = 1;
    p.refinement.specified_circle = Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
        lon: 115.0,
        lat: 30.0,
        radius_km: 800.0,
    }));
    p.refinement.cvsm.allow_heptagons = Some(false);
    p.refinement.cvsm.allow_far_side_coarsening = true;

    let out = run_project(&dir, &p, "stretch_icon");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "conformal_stretch");
    assert_eq!(cert["coarsening_strategy"], "cvsm_conformal_stretch");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    assert_eq!(cert["geometry"]["vertices"], 2562);
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);

    let mut icon_files = Vec::new();
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with("ICON_") && n.ends_with(".nc4"))
        },
        &mut icon_files,
    );
    assert!(!icon_files.is_empty(), "expected ICON .nc4 under {}", dir.display());
}

#[test]
fn cvsm_zero_defect_icon_full_coverage_delivers_icon() {
    let dir = root("zerodefect_icon");
    let mut p = base_cvsm_project(
        "cvsm_zerodefect_icon",
        DomainConfig::Global,
        MeshDomainKind::Atmosphere,
        ModelFormat::Icon,
        MeshCellKind::Tri,
        8,
    );
    p.refinement.max_passes = 2;
    p.refinement.specified_circle = Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
        lon: 115.0,
        lat: 30.0,
        radius_km: 800.0,
    }));
    p.refinement.cvsm.allow_heptagons = None;
    p.refinement.cvsm.allow_far_side_coarsening = false;

    let out = run_project(&dir, &p, "zerodefect_icon");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "zero_defect_certified");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);

    let mut icon_files = Vec::new();
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with("ICON_") && n.ends_with(".nc4"))
        },
        &mut icon_files,
    );
    assert!(!icon_files.is_empty(), "expected ICON .nc4 under {}", dir.display());
}

#[test]
fn cvsm_density_scvt_multi_region_mpas_delivers_cdf5_and_graph_info() {
    let dir = root("dscvt_mpas");
    let mut p = base_cvsm_project(
        "cvsm_dscvt_mpas",
        DomainConfig::Global,
        MeshDomainKind::Atmosphere,
        ModelFormat::Mpas,
        MeshCellKind::Hex,
        16,
    );
    p.refinement.max_passes = 1;
    p.refinement.specified_circle = Some(SpecifiedCircleRefinements::Many(vec![
        SpecifiedCircleRefinement {
            lon: 115.0,
            lat: 30.0,
            radius_km: 1800.0,
        },
        SpecifiedCircleRefinement {
            lon: -60.0,
            lat: -20.0,
            radius_km: 1800.0,
        },
    ]));
    p.refinement.cvsm.allow_heptagons = None;
    p.refinement.cvsm.gradation_rings_per_level = 5;
    p.delivery.mpas_netcdf_format = Some(MpasNetcdfFormat::Cdf5);

    let out = run_project(&dir, &p, "dscvt_mpas");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "density_scvt");
    assert_eq!(cert["coarsening_strategy"], "density_scvt");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);

    let mut mpas_files = Vec::new();
    let mut graph_files = Vec::new();
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n == "mesh.nc")
        },
        &mut mpas_files,
    );
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.contains("graph.info"))
        },
        &mut graph_files,
    );
    assert!(!mpas_files.is_empty(), "expected MPAS mesh.nc under {}", dir.display());
    assert!(!graph_files.is_empty(), "expected graph.info under {}", dir.display());
    for f in &mpas_files {
        assert_cdf5_magic(f);
    }
}

#[test]
fn cvsm_regional_cutout_lam_delivers_parent_and_regional_mpas_and_colm() {
    let dir = root("regional_cutout");
    let bbox = DomainConfig::Regional {
        shape: RegionShape::Bbox {
            w: 100.0,
            e: 130.0,
            s: 15.0,
            n: 40.0,
        },
        sea_ratio: None,
    };

    // Regional MPAS Hex cut-out
    let mut mpas = base_cvsm_project(
        "cvsm_reg_mpas",
        bbox.clone(),
        MeshDomainKind::Atmosphere,
        ModelFormat::Mpas,
        MeshCellKind::Hex,
        16,
    );
    mpas.refinement.max_passes = 1;
    mpas.refinement.specified_circle = Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
        lon: 115.0,
        lat: 27.5,
        radius_km: 800.0,
    }));
    mpas.refinement.cvsm.gradation_rings_per_level = 5;

    let out = run_project(&dir, &mpas, "reg_mpas");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "MPAS stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "density_scvt");
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);

    let mut parents = Vec::new();
    let mut reg_grids = Vec::new();
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.ends_with("_global_parent.nc4"))
        },
        &mut parents,
    );
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with("gridfile_") && n.ends_with("_atmosmesh.nc4"))
        },
        &mut reg_grids,
    );
    assert!(!parents.is_empty(), "expected global parent gridfile under {}", dir.display());
    assert!(!reg_grids.is_empty(), "expected cut-out regional gridfile under {}", dir.display());

    // Regional CoLM Hex cut-out (no OBC required)
    let dir_colm = root("regional_cutout_colm");
    let mut colm = base_cvsm_project(
        "cvsm_reg_colm",
        bbox,
        MeshDomainKind::Earth,
        ModelFormat::CoLM,
        MeshCellKind::Hex,
        16,
    );
    colm.refinement.max_passes = 1;
    colm.refinement.specified_circle = Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
        lon: 115.0,
        lat: 27.5,
        radius_km: 800.0,
    }));
    colm.refinement.cvsm.gradation_rings_per_level = 5;

    let out_c = run_project(&dir_colm, &colm, "reg_colm");
    let stderr_c = String::from_utf8_lossy(&out_c.stderr);
    let stdout_c = String::from_utf8_lossy(&out_c.stdout);
    assert!(out_c.status.success(), "CoLM stdout:\n{stdout_c}\nstderr:\n{stderr_c}");
    assert_no_cmrc_leak(&stderr_c);

    let cert_c = load_certificate(&dir_colm);
    assert_eq!(cert_c["backend"], "cvsm");
    assert_eq!(cert_c["mode"], "density_scvt");
    assert_eq!(cert_c["physical_residuals"], 0);
}

#[test]
fn cvsm_fail_closed_guardrails_reject_unreachable_stretch_and_certified_merge() {
    // 1. Two antipodal circles cannot be served by single-focus conformal stretch.
    let dir = root("guardrail_stretch");
    let mut p = base_cvsm_project(
        "cvsm_bad_stretch",
        DomainConfig::Global,
        MeshDomainKind::Atmosphere,
        ModelFormat::Mpas,
        MeshCellKind::Hex,
        16,
    );
    p.refinement.max_passes = 1;
    p.refinement.specified_circle = Some(SpecifiedCircleRefinements::Many(vec![
        SpecifiedCircleRefinement {
            lon: 115.0,
            lat: 30.0,
            radius_km: 1800.0,
        },
        SpecifiedCircleRefinement {
            lon: -60.0,
            lat: -20.0,
            radius_km: 1800.0,
        },
    ]));
    p.refinement.cvsm.allow_heptagons = Some(false);
    p.refinement.cvsm.allow_far_side_coarsening = true;

    let out = run_project(&dir, &p, "bad_stretch");
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "unreachable conformal stretch must fail");
    assert!(
        stderr.contains("CVSM certified conformal stretch"),
        "unexpected stderr:\n{stderr}"
    );
    assert_no_cmrc_leak(&stderr);

    // 2. Raw namelist combining CVSM with &certified_merge must fail closed.
    let dir2 = root("guardrail_merge");
    let nml = dir2.join("bad_merge.nml");
    fs::write(
        &nml,
        format!(
            "&mkgrd\n  NL%EXPNME = 'cvsm_bad_merge'\n  NL%base_dir = '{}/'\n  NL%mesh_type = 'atmosmesh'\n  NL%mode_grid = 'hex'\n  NL%mode_file = 'none'\n  NL%mode_file_description = 'none'\n  NL%NXP = 8\n  NL%refine = .TRUE.\n  NL%refine_backend = 'cvsm'\n  NL%gridnum_perdegree = 120\n  NL%landtype_file = 'none'\n  NL%mask_domain_global = .FALSE.\n  NL%mask_domain_type = 'bbox'\n  NL%mask_domain_fprefix = '{}/bbox.nml'\n  NL%mask_patch_on = .FALSE.\n  NL%output_format = 'MPAS'\n/\n&cvsm\n  NL%uniform_only = .FALSE.\n  NL%allow_heptagons = 'auto'\n  NL%delivery = 'coupled'\n/\n&certified_merge\n  NL%finest_m = 100000\n  NL%minimum_samples = 4\n  NL%layer_file(1) = '/tmp/dummy.nc'\n  NL%layer_variable(1) = 'elv'\n  NL%statistic(1) = 'std'\n  NL%threshold(1) = 5.0\n/\n",
            dir2.display(),
            dir2.display()
        ),
    )
    .unwrap();
    fs::write(dir2.join("bbox.nml"), "bbox_num = 1\nbbox_refine = 0\n100.0 120.0 35.0 20.0\n").unwrap();

    let out2 = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir2)
            .args([nml.to_str().unwrap(), "--quiet"]),
    )
    .unwrap();
    let stderr2 = String::from_utf8_lossy(&out2.stderr);
    assert!(!out2.status.success(), "CVSM + &certified_merge must fail");
    assert!(
        stderr2.contains("CVSM does not use &certified_merge"),
        "unexpected stderr:\n{stderr2}"
    );
}

fn write_f64_grid(
    path: &Path,
    var_name: &str,
    nlon: usize,
    nlat: usize,
    value_at: impl Fn(usize, usize, f64, f64) -> f64,
) {
    let mut file = earthmesh_cli::create_netcdf_quiet(path).unwrap();
    file.add_dimension("longitude", nlon).unwrap();
    file.add_dimension("latitude", nlat).unwrap();
    let mut values = Vec::with_capacity(nlon * nlat);
    for i in 0..nlon {
        let lon = -180.0 + (i as f64 + 0.5) * (360.0 / nlon as f64);
        for j in 0..nlat {
            let lat = 90.0 - (j as f64 + 0.5) * (180.0 / nlat as f64);
            values.push(value_at(i, j, lon, lat));
        }
    }
    file.add_variable::<f64>(var_name, &["longitude", "latitude"])
        .unwrap()
        .put_values(&values, (.., ..))
        .unwrap();
}

fn write_i8_landtype(
    path: &Path,
    nlon: usize,
    nlat: usize,
    value_at: impl Fn(usize, usize, f64, f64) -> i8,
) {
    let mut file = earthmesh_cli::create_netcdf_quiet(path).unwrap();
    file.add_dimension("longitude", nlon).unwrap();
    file.add_dimension("latitude", nlat).unwrap();
    let mut values = Vec::with_capacity(nlon * nlat);
    for i in 0..nlon {
        let lon = -180.0 + (i as f64 + 0.5) * (360.0 / nlon as f64);
        for j in 0..nlat {
            let lat = 90.0 - (j as f64 + 0.5) * (180.0 / nlat as f64);
            values.push(value_at(i, j, lon, lat));
        }
    }
    file.add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap()
        .put_values(&values, (.., ..))
        .unwrap();
}

fn find_delivered_gridfile(dir: &Path) -> PathBuf {
    let mut grids = Vec::new();
    find_files(
        dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with("gridfile_") && n.ends_with(".nc4") && !n.ends_with("_global_parent.nc4"))
        },
        &mut grids,
    );
    assert!(
        !grids.is_empty(),
        "expected delivered gridfile_*.nc4 under {}",
        dir.display()
    );
    grids.sort();
    grids[0].clone()
}

fn great_circle_km(lon1: f64, lat1: f64, lon2: f64, lat2: f64) -> f64 {
    let (p1, p2) = (lat1.to_radians(), lat2.to_radians());
    let dp = (lat2 - lat1).to_radians();
    let dl = (lon2 - lon1).to_radians();
    let a = (dp * 0.5).sin().powi(2) + p1.cos() * p2.cos() * (dl * 0.5).sin().powi(2);
    2.0 * 6371.0 * a.sqrt().min(1.0).asin()
}

fn local_spacing_km(mesh: &earthmesh_cli::unstructured_mesh_support::UnstructuredMesh, lon: f64, lat: f64) -> f64 {
    // Average nearest-neighbor spacing of the 8 vertices closest to (lon, lat).
    let mut ranked: Vec<(f64, usize)> = mesh
        .w_points
        .iter()
        .enumerate()
        .map(|(idx, p)| (great_circle_km(lon, lat, p.lon, p.lat), idx))
        .collect();
    ranked.sort_by(|a, b| a.0.total_cmp(&b.0));
    let k = ranked.len().min(8);
    let mut sum = 0.0;
    for &(_, idx) in &ranked[..k] {
        let p = &mesh.w_points[idx];
        let mut best = f64::INFINITY;
        for (j, q) in mesh.w_points.iter().enumerate() {
            if j == idx {
                continue;
            }
            let d = great_circle_km(p.lon, p.lat, q.lon, q.lat);
            if d < best {
                best = d;
            }
        }
        sum += best;
    }
    sum / k as f64
}

fn criterion_hit_bins(cert: &serde_json::Value, name: &str) -> usize {
    let entries = cert["requirement_layers"]["threshold_sources"]["criteria"]
        .as_array()
        .unwrap_or_else(|| panic!("missing threshold_sources.criteria in cert:\n{cert}"));
    entries
        .iter()
        .filter(|e| e["criterion"].as_str() == Some(name))
        .map(|e| e["projected_hit_bins"].as_u64().unwrap_or(0) as usize)
        .sum()
}

#[test]
fn cvsm_threshold_continuous_lai_and_window_delivers_mixed_adaptive() {
    let dir_scoped = root("threshold_lai_scoped");
    let dir_unscoped = root("threshold_lai_unscoped");
    let lai_path = dir_scoped.join("lai.nc");
    write_f64_grid(&lai_path, "lai", 72, 36, |_, _, lon, lat| {
        let spot_a = (-15.0..=15.0).contains(&lon) && (-15.0..=15.0).contains(&lat);
        let spot_b = (110.0..=135.0).contains(&lon) && (20.0..=40.0).contains(&lat);
        if spot_a || spot_b { 10.0 } else { 0.0 }
    });
    fs::copy(&lai_path, dir_unscoped.join("lai.nc")).unwrap();

    let make_project = |lai_file: &Path, window: Option<RegionShape>| {
        let mut p = base_cvsm_project(
            "cvsm_threshold_lai",
            DomainConfig::Global,
            MeshDomainKind::Earth,
            ModelFormat::CoLM,
            MeshCellKind::Hex,
            16,
        );
        p.data_layers = vec![ProjectDataLayer {
            id: "lai".into(),
            role: ProjectLayerRole::Threshold(ThresholdField::Lai),
            path: lai_file.to_string_lossy().into_owned(),
            enabled: true,
            threshold_value: Some(2.0),
        }];
        p.refinement.max_passes = 1;
        p.refinement.threshold_enabled = true;
        p.refinement.threshold_region = window;
        p.refinement.threshold_criteria = vec![
            ThresholdCriterionConfig {
                id: "lai_mean".into(),
                enabled: true,
                value: Some(2.0),
            },
            ThresholdCriterionConfig {
                id: "lai_std".into(),
                enabled: false,
                value: Some(2.0),
            },
        ];
        p.refinement.cvsm.gradation_rings_per_level = 5;
        p
    };

    let scoped_p = make_project(
        &lai_path,
        Some(RegionShape::Bbox {
            w: -25.0,
            e: 25.0,
            s: -25.0,
            n: 25.0,
        }),
    );
    let out = run_project(&dir_scoped, &scoped_p, "lai_scoped");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "scoped stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir_scoped);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "density_scvt");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    assert_eq!(cert["delivered_level_min"], 0);
    assert_eq!(cert["delivered_level_max"], 1);
    assert_eq!(cert["adaptivity_fulfillment"]["mixed_levels_delivered"], true);
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);
    assert!(
        criterion_hit_bins(&cert, "lai_mean") > 0,
        "expected lai_mean hits in cert:\n{}",
        cert["requirement_layers"]["threshold_sources"]
    );

    let scoped_mesh =
        earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(find_delivered_gridfile(&dir_scoped))
            .unwrap();
    let d_spot_a = local_spacing_km(&scoped_mesh, 0.0, 0.0);
    let d_spot_b = local_spacing_km(&scoped_mesh, 122.5, 30.0);
    assert!(
        d_spot_a < d_spot_b * 0.72,
        "expected spot A ({d_spot_a:.1} km) refined relative to masked spot B ({d_spot_b:.1} km)"
    );

    // Unscoped control must refine both spots and therefore deliver strictly more L1 cells.
    let unscoped_p = make_project(&dir_unscoped.join("lai.nc"), None);
    let out_u = run_project(&dir_unscoped, &unscoped_p, "lai_unscoped");
    assert!(
        out_u.status.success(),
        "unscoped stderr:\n{}",
        String::from_utf8_lossy(&out_u.stderr)
    );
    let cert_u = load_certificate(&dir_unscoped);
    let scoped_l1 = cert["adaptivity_fulfillment"]["delivered_histogram"]["1"]
        .as_u64()
        .unwrap_or(0);
    let unscoped_l1 = cert_u["adaptivity_fulfillment"]["delivered_histogram"]["1"]
        .as_u64()
        .unwrap_or(0);
    let unscoped_mesh =
        earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(find_delivered_gridfile(&dir_unscoped))
            .unwrap();
    let d_spot_b_unscoped = local_spacing_km(&unscoped_mesh, 122.5, 30.0);
    assert!(
        scoped_l1 < unscoped_l1,
        "expected threshold_region to filter out Spot B: scoped_l1={scoped_l1}, unscoped_l1={unscoped_l1}"
    );
    assert!(
        d_spot_b_unscoped < d_spot_b * 0.92,
        "expected unscoped spot B ({d_spot_b_unscoped:.1} km) refined vs masked spot B ({d_spot_b:.1} km)"
    );
}

#[test]
fn cvsm_threshold_mixed_cal_plus_spc_delivers_multi_level_adaptive() {
    let dir = root("threshold_mixed_cal_spc");
    let lai_path = dir.join("lai.nc");
    write_f64_grid(&lai_path, "lai", 72, 36, |_, _, lon, lat| {
        if (-15.0..=15.0).contains(&lon) && (-15.0..=15.0).contains(&lat) {
            10.0
        } else {
            0.0
        }
    });

    let mut p = base_cvsm_project(
        "cvsm_mixed_cal_spc",
        DomainConfig::Global,
        MeshDomainKind::Earth,
        ModelFormat::CoLM,
        MeshCellKind::Hex,
        16,
    );
    p.data_layers = vec![ProjectDataLayer {
        id: "lai".into(),
        role: ProjectLayerRole::Threshold(ThresholdField::Lai),
        path: lai_path.to_string_lossy().into_owned(),
        enabled: true,
        threshold_value: Some(2.0),
    }];
    p.refinement.max_passes = 2;
    p.refinement.threshold_enabled = true;
    p.refinement.threshold_criteria = vec![
        ThresholdCriterionConfig {
            id: "lai_mean".into(),
            enabled: true,
            value: Some(2.0),
        },
        ThresholdCriterionConfig {
            id: "lai_std".into(),
            enabled: false,
            value: Some(2.0),
        },
    ];
    p.refinement.specified_circle = Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
        lon: 120.0,
        lat: 30.0,
        radius_km: 1200.0,
    }));
    p.refinement.cvsm.gradation_rings_per_level = 5;

    let out = run_project(&dir, &p, "mixed_cal_spc");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "density_scvt");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    let delivered_min = cert["delivered_level_min"].as_u64().unwrap();
    assert!(
        delivered_min <= 1,
        "expected coarse background level <= 1, got {delivered_min}"
    );
    assert_eq!(cert["delivered_level_max"], 2);
    assert_eq!(cert["adaptivity_fulfillment"]["mixed_levels_delivered"], true);
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);
    assert!(
        criterion_hit_bins(&cert, "lai_mean") > 0,
        "expected lai_mean hits in cert:\n{}",
        cert["requirement_layers"]["threshold_sources"]
    );
}

#[test]
fn cvsm_multi_threshold_independent_axes_and_sources_delivers_union_adaptive() {
    let dir = root("multi_threshold_union");
    let lai_path = dir.join("lai.nc");
    let slope_path = dir.join("slope_avg.nc");
    let landtype_path = dir.join("landtype.nc");

    // 144x72 (2.5 deg) synthetic layers with 4 spatially disjoint hotspots.
    write_f64_grid(&lai_path, "lai", 144, 72, |i, j, lon, lat| {
        if (-75.0..=-55.0).contains(&lon) && (-10.0..=10.0).contains(&lat) {
            // Hotspot 1: flat plateau triggers lai_mean (> 5.0) only.
            8.0
        } else if (55.0..=75.0).contains(&lon) && (-10.0..=10.0).contains(&lat) {
            // Hotspot 2: checkerboard triggers lai_std (> 3.5) only (mean ~ 4.5 <= 5.0).
            if (i + j) % 2 == 0 { 0.0 } else { 9.0 }
        } else {
            0.0
        }
    });
    write_f64_grid(&slope_path, "slope_avg", 144, 72, |i, j, lon, lat| {
        if (-10.0..=10.0).contains(&lon) && (25.0..=45.0).contains(&lat) {
            // Hotspot 3: rough checkerboard triggers slope_avg_std (> 4.0); slope_mean disabled.
            if (i + j) % 2 == 0 { 0.0 } else { 20.0 }
        } else {
            0.0
        }
    });
    write_i8_landtype(&landtype_path, 144, 72, |i, j, lon, lat| {
        if (140.0..=160.0).contains(&lon) && (-35.0..=-15.0).contains(&lat) {
            // Hotspot 4 (2.5 deg resolution, 2x2 periodic): every overlapping 3 deg support
            // bin sees ocean (0) plus 3 distinct land classes (2, 3, 4), triggering both
            // sea_ratio (> 0.15) and landcover (> 2).
            match (i % 2, j % 2) {
                (0, 0) => 0,
                (1, 0) => 2,
                (0, 1) => 3,
                _ => 4,
            }
        } else {
            1
        }
    });

    let mut p = base_cvsm_project(
        "cvsm_multi_threshold_union",
        DomainConfig::Global,
        MeshDomainKind::Earth,
        ModelFormat::CoLM,
        MeshCellKind::Hex,
        24,
    );
    p.data_layers = vec![
        ProjectDataLayer {
            id: "landtype".into(),
            role: ProjectLayerRole::LandType,
            path: landtype_path.to_string_lossy().into_owned(),
            enabled: true,
            threshold_value: None,
        },
        ProjectDataLayer {
            id: "lai".into(),
            role: ProjectLayerRole::Threshold(ThresholdField::Lai),
            path: lai_path.to_string_lossy().into_owned(),
            enabled: true,
            threshold_value: Some(5.0),
        },
        ProjectDataLayer {
            id: "slope".into(),
            role: ProjectLayerRole::Threshold(ThresholdField::Slope),
            path: slope_path.to_string_lossy().into_owned(),
            enabled: true,
            threshold_value: Some(4.0),
        },
    ];
    p.refinement.max_passes = 1;
    p.refinement.threshold_enabled = true;
    p.refinement.threshold_criteria = vec![
        ThresholdCriterionConfig {
            id: "lai_mean".into(),
            enabled: true,
            value: Some(5.0),
        },
        ThresholdCriterionConfig {
            id: "lai_std".into(),
            enabled: true,
            value: Some(3.5),
        },
        ThresholdCriterionConfig {
            id: "slope_avg_mean".into(),
            enabled: false,
            value: Some(99.0),
        },
        ThresholdCriterionConfig {
            id: "slope_avg_std".into(),
            enabled: true,
            value: Some(4.0),
        },
        // `read_landtype_support` excludes `maxlc` (class 4 here), leaving classes {2, 3}
        // inside Hotspot 4 (2 > 1 fires) and {1} outside (1 <= 1 stays quiet).
        ThresholdCriterionConfig {
            id: "landcover".into(),
            enabled: true,
            value: Some(1.0),
        },
        ThresholdCriterionConfig {
            id: "sea_ratio".into(),
            enabled: true,
            value: Some(0.15),
        },
    ];
    p.refinement.cvsm.gradation_rings_per_level = 5;

    let out = run_project(&dir, &p, "multi_threshold_union");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "density_scvt");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    assert_eq!(cert["delivered_level_min"], 0);
    assert_eq!(cert["delivered_level_max"], 1);
    assert_eq!(cert["adaptivity_fulfillment"]["mixed_levels_delivered"], true);
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);

    for expected in ["lai_mean", "lai_std", "slope_avg_std", "landcover", "sea_ratio"] {
        let hits = criterion_hit_bins(&cert, expected);
        assert!(
            hits > 0,
            "expected positive hits for '{expected}', got 0; criteria:\n{}",
            cert["requirement_layers"]["threshold_sources"]["criteria"]
        );
    }

    let mesh =
        earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(find_delivered_gridfile(&dir))
            .unwrap();
    let d_bg = local_spacing_km(&mesh, 0.0, -60.0);
    for (label, lon, lat) in [
        ("lai_mean", -65.0, 0.0),
        ("lai_std", 65.0, 0.0),
        ("slope_avg_std", 0.0, 35.0),
        ("sea_ratio+landcover", 150.0, -25.0),
    ] {
        let d_spot = local_spacing_km(&mesh, lon, lat);
        assert!(
            d_spot < d_bg * 0.92,
            "expected hotspot {label} at ({lon},{lat}) ({d_spot:.1} km) < 0.92 * background ({d_bg:.1} km)"
        );
    }
}

fn write_two_layer_ks(
    path: &Path,
    nlon: usize,
    nlat: usize,
    value_at: impl Fn(usize, usize, f64, f64) -> (f64, f64),
) {
    let mut file = earthmesh_cli::create_netcdf_quiet(path).unwrap();
    file.add_dimension("longitude", nlon).unwrap();
    file.add_dimension("latitude", nlat).unwrap();
    let mut l1 = Vec::with_capacity(nlon * nlat);
    let mut l2 = Vec::with_capacity(nlon * nlat);
    for i in 0..nlon {
        let lon = -180.0 + (i as f64 + 0.5) * (360.0 / nlon as f64);
        for j in 0..nlat {
            let lat = 90.0 - (j as f64 + 0.5) * (180.0 / nlat as f64);
            let (v1, v2) = value_at(i, j, lon, lat);
            l1.push(v1);
            l2.push(v2);
        }
    }
    file.add_variable::<f64>("k_s_l1", &["longitude", "latitude"])
        .unwrap()
        .put_values(&l1, (.., ..))
        .unwrap();
    file.add_variable::<f64>("k_s_l2", &["longitude", "latitude"])
        .unwrap()
        .put_values(&l2, (.., ..))
        .unwrap();
}

fn criterion_hit_bins_at_level(cert: &serde_json::Value, name: &str, level: u64) -> usize {
    let entries = cert["requirement_layers"]["threshold_sources"]["criteria"]
        .as_array()
        .unwrap_or_else(|| panic!("missing threshold_sources.criteria in cert:\n{cert}"));
    entries
        .iter()
        .filter(|e| {
            e["criterion"].as_str() == Some(name) && e["target_level"].as_u64() == Some(level)
        })
        .map(|e| e["projected_hit_bins"].as_u64().unwrap_or(0) as usize)
        .sum()
}

#[test]
fn cvsm_multi_threshold_multilevel_cascaded_delivers_l0_to_l2_adaptive() {
    let dir = root("multi_threshold_l2_cascaded");
    let lai_path = dir.join("lai.nc");
    let slope_path = dir.join("slope_avg.nc");
    let ks_path = dir.join("k_s.nc");

    // 360x180 (1 deg) synthetic fields so both L1 and L2 support bins see >= 4 pixels.
    write_f64_grid(&lai_path, "lai", 360, 180, |i, j, lon, lat| {
        if (-75.0..=-55.0).contains(&lon) && (-10.0..=10.0).contains(&lat) {
            8.0
        } else if (55.0..=75.0).contains(&lon) && (-10.0..=10.0).contains(&lat) {
            if (i + j) % 2 == 0 { 0.0 } else { 9.0 }
        } else {
            0.0
        }
    });
    write_f64_grid(&slope_path, "slope_avg", 360, 180, |i, j, lon, lat| {
        if (-10.0..=10.0).contains(&lon) && (25.0..=45.0).contains(&lat) {
            if (i + j) % 2 == 0 { 0.0 } else { 20.0 }
        } else {
            0.0
        }
    });
    write_two_layer_ks(&ks_path, 360, 180, |i, j, lon, lat| {
        if (135.0..=150.0).contains(&lon) && (-30.0..=-18.0).contains(&lat) {
            (15.0, 15.0)
        } else if (150.0..=165.0).contains(&lon) && (-30.0..=-18.0).contains(&lat) {
            if (i + j) % 2 == 0 { (0.0, 0.0) } else { (16.0, 18.0) }
        } else {
            (0.0, 0.0)
        }
    });

    let mut p = base_cvsm_project(
        "cvsm_multi_threshold_l2",
        DomainConfig::Global,
        MeshDomainKind::Earth,
        ModelFormat::CoLM,
        MeshCellKind::Hex,
        16,
    );
    p.data_layers = vec![
        ProjectDataLayer {
            id: "lai".into(),
            role: ProjectLayerRole::Threshold(ThresholdField::Lai),
            path: lai_path.to_string_lossy().into_owned(),
            enabled: true,
            threshold_value: Some(5.0),
        },
        ProjectDataLayer {
            id: "slope".into(),
            role: ProjectLayerRole::Threshold(ThresholdField::Slope),
            path: slope_path.to_string_lossy().into_owned(),
            enabled: true,
            threshold_value: Some(4.0),
        },
        ProjectDataLayer {
            id: "k_s".into(),
            role: ProjectLayerRole::Threshold(ThresholdField::Ks),
            path: ks_path.to_string_lossy().into_owned(),
            enabled: true,
            threshold_value: Some(8.0),
        },
    ];
    p.refinement.max_passes = 2;
    p.refinement.threshold_enabled = true;
    p.refinement.threshold_criteria = vec![
        ThresholdCriterionConfig {
            id: "lai_mean".into(),
            enabled: true,
            value: Some(5.0),
        },
        ThresholdCriterionConfig {
            id: "lai_std".into(),
            enabled: true,
            value: Some(3.5),
        },
        ThresholdCriterionConfig {
            id: "slope_avg_mean".into(),
            enabled: false,
            value: Some(99.0),
        },
        ThresholdCriterionConfig {
            id: "slope_avg_std".into(),
            enabled: true,
            value: Some(4.0),
        },
        ThresholdCriterionConfig {
            id: "k_s_mean".into(),
            enabled: true,
            value: Some(8.0),
        },
        ThresholdCriterionConfig {
            id: "k_s_std".into(),
            enabled: true,
            value: Some(4.0),
        },
    ];
    p.refinement.cvsm.gradation_rings_per_level = 5;

    let out = run_project(&dir, &p, "multi_threshold_l2_cascaded");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "density_scvt");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    let delivered_min = cert["delivered_level_min"].as_u64().unwrap();
    assert!(
        delivered_min <= 1,
        "expected coarse background level <= 1, got {delivered_min}"
    );
    assert_eq!(cert["delivered_level_max"], 2);
    assert_eq!(cert["adaptivity_fulfillment"]["mixed_levels_delivered"], true);
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);

    for expected in [
        "lai_mean",
        "lai_std",
        "slope_avg_std",
        "k_s_l1_mean",
        "k_s_l1_std",
        "k_s_l2_mean",
        "k_s_l2_std",
    ] {
        for level in [1_u64, 2_u64] {
            let hits = criterion_hit_bins_at_level(&cert, expected, level);
            assert!(
                hits > 0,
                "expected positive hits for '{expected}' at L{level}, got 0; criteria:\n{}",
                cert["requirement_layers"]["threshold_sources"]["criteria"]
            );
        }
    }

    let grid_path = find_delivered_gridfile(&dir);
    let ds = netcdf::open(&grid_path).unwrap();
    let glonw = ds.variable("GLONW").unwrap().get_values::<f64, _>(..).unwrap();
    let glatw = ds.variable("GLATW").unwrap().get_values::<f64, _>(..).unwrap();
    let wlvl = ds
        .variable("earthmesh_w_refine_level")
        .unwrap()
        .get_values::<i32, _>(..)
        .unwrap();
    let nearest_level = |lon: f64, lat: f64| -> i32 {
        let mut best_d = f64::INFINITY;
        let mut best_l = -1;
        for i in 1..glonw.len() {
            let d = great_circle_km(lon, lat, glonw[i], glatw[i]);
            if d < best_d {
                best_d = d;
                best_l = wlvl[i];
            }
        }
        best_l
    };
    for (label, lon, lat) in [
        ("lai_mean", -65.0, 0.0),
        ("lai_std", 65.0, 0.0),
        ("slope_avg_std", 0.0, 35.0),
        ("k_s_l1/l2", 150.0, -24.0),
    ] {
        let lvl = nearest_level(lon, lat);
        assert_eq!(
            lvl, 2,
            "expected hotspot {label} at ({lon},{lat}) to reach L2, got L{lvl}"
        );
    }
    let bg_lvl = nearest_level(0.0, -60.0);
    assert!(
        bg_lvl <= 1,
        "expected background (0,-60) strictly coarser than L2 hotspots, got L{bg_lvl}"
    );
}

#[test]
fn cvsm_deep_l6_arbitrary_max_passes_delivers_certified_64x_mesh() {
    let dir = root("deep_l6_64x");
    let mut p = base_cvsm_project(
        "cvsm_deep_l6",
        DomainConfig::Global,
        MeshDomainKind::Earth,
        ModelFormat::CoLM,
        MeshCellKind::Hex,
        8,
    );
    p.refinement.max_passes = 6;
    p.refinement.cvsm.maximum_level = 8;
    p.refinement.cvsm.gradation_rings_per_level = 5;
    p.refinement.specified_circle = Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
        lon: 115.0,
        lat: 30.0,
        radius_km: 150.0,
    }));

    let out = run_project(&dir, &p, "deep_l6");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "density_scvt");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    assert_eq!(cert["delivered_level_max"], 6);
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);
}

#[test]
fn cvsm_hydro_coast_plus_multi_threshold_delivers_combined_adaptive() {
    let dir = root("hydro_plus_multi_threshold");
    let landtype_path = dir.join("landtype.nc");
    let cells_geojson = dir.join("hydro_cells.geojson");
    let levels_json = dir.join("hydro_levels.json");
    let nml_path = dir.join("cvsm_hydro_threshold.nml");

    // 360x180 (1 deg) synthetic landtype so L2 support bins at NXP=16 see >= 4 pixels.
    // Threshold hotspot at (140..160E, -35..-15S): triggers both landcover (> 1) and sea_ratio (> 0.15).
    write_i8_landtype(&landtype_path, 360, 180, |i, j, lon, lat| {
        if (140.0..=160.0).contains(&lon) && (-35.0..=-15.0).contains(&lat) {
            match (i % 2, j % 2) {
                (0, 0) => 0,
                (1, 0) => 2,
                (0, 1) => 3,
                _ => 4,
            }
        } else {
            1
        }
    });

    // Synthetic hydro/coast polygon hotspot far away at (-75..-55W, 15..30N), target level 2.
    fs::write(
        &cells_geojson,
        r#"{"type":"FeatureCollection","features":[{"type":"Feature","properties":{"cell_id":"1","center_lon":-65.0,"center_lat":22.5},"geometry":{"type":"Polygon","coordinates":[[[-75.0,15.0],[-55.0,15.0],[-55.0,30.0],[-75.0,30.0],[-75.0,15.0]]]}}]}"#,
    )
    .unwrap();
    fs::write(
        &levels_json,
        r#"{"kind":"earthmesh_refinement_plan","total_cells":1,"cells_refined":1,"max_level":2,"cells":[{"cell":0,"target_level":2}]}"#,
    )
    .unwrap();

    fs::write(
        &nml_path,
        format!(
            "&mkgrd\n  NL%EXPNME = 'cvsm_hydro_threshold'\n  NL%base_dir = '{}/'\n  NL%mesh_type = 'earthmesh'\n  NL%mode_grid = 'hex'\n  NL%mode_file = 'none'\n  NL%mode_file_description = 'none'\n  NL%NXP = 16\n  NL%refine = .TRUE.\n  NL%refine_backend = 'cvsm'\n  NL%gridnum_perdegree = 120\n  NL%landtype_file = '{}'\n  NL%mask_domain_global = .TRUE.\n  NL%mask_patch_on = .FALSE.\n  NL%output_format = 'CoLM'\n/\n&mkrefine\n  RL%Istransition = .TRUE.\n  RL%SpringGlobal_type = 0\n  RL%SpringRegional_type = 0\n  RL%refine_spc = .FALSE.\n  RL%refine_cal = .TRUE.\n  RL%max_iter_cal = 2\n  RL%refine_num_landtypes = .TRUE.\n  RL%th_num_landtypes = 1\n  RL%refine_sea_ratio = .TRUE.\n  RL%th_sea_ratio = 0.15, 0.85\n/\n&hfield\n  NL%hfield_on = .TRUE.\n  NL%hfield_g = 0.2\n  NL%hfield_max_level = 2\n  NL%hfield_nlon = 360\n  NL%hfield_nlat = 180\n  NL%hfield_target_cells_geojson = '{}'\n  NL%hfield_target_levels_json = '{}'\n/\n&cvsm\n  NL%uniform_only = .FALSE.\n  NL%allow_heptagons = 'auto'\n  NL%delivery = 'coupled'\n  NL%gradation_rings_per_level = 5\n/\n",
            dir.display(),
            landtype_path.display(),
            cells_geojson.display(),
            levels_json.display(),
        ),
    )
    .unwrap();

    let out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .args([nml_path.to_str().unwrap(), "--max-tris", "200000", "--quiet"]),
    )
    .unwrap_or_else(|error| panic!("run hydro+threshold CLI: {error}"));
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "density_scvt");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    assert_eq!(cert["delivered_level_min"], 0);
    assert_eq!(cert["delivered_level_max"], 2);
    assert_eq!(cert["adaptivity_fulfillment"]["mixed_levels_delivered"], true);
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);

    for expected in ["landcover", "sea_ratio"] {
        let hits = criterion_hit_bins(&cert, expected);
        assert!(
            hits > 0,
            "expected positive hits for '{expected}', got 0; criteria:\n{}",
            cert["requirement_layers"]["threshold_sources"]["criteria"]
        );
    }

    let grid_path = find_delivered_gridfile(&dir);
    let ds = netcdf::open(&grid_path).unwrap();
    let glonw = ds.variable("GLONW").unwrap().get_values::<f64, _>(..).unwrap();
    let glatw = ds.variable("GLATW").unwrap().get_values::<f64, _>(..).unwrap();
    let wlvl = ds
        .variable("earthmesh_w_refine_level")
        .unwrap()
        .get_values::<i32, _>(..)
        .unwrap();
    let nearest_level = |lon: f64, lat: f64| -> i32 {
        let mut best_d = f64::INFINITY;
        let mut best_l = -1;
        for i in 1..glonw.len() {
            let d = great_circle_km(lon, lat, glonw[i], glatw[i]);
            if d < best_d {
                best_d = d;
                best_l = wlvl[i];
            }
        }
        best_l
    };
    let hydro_lvl = nearest_level(-65.0, 22.5);
    let thresh_lvl = nearest_level(150.0, -25.0);
    let bg_lvl = nearest_level(0.0, -60.0);
    assert_eq!(hydro_lvl, 2, "hydro hotspot should reach L2, got L{hydro_lvl}");
    assert_eq!(thresh_lvl, 2, "threshold hotspot should reach L2, got L{thresh_lvl}");
    assert!(bg_lvl <= 1, "background should stay strictly coarser, got L{bg_lvl}");
}
