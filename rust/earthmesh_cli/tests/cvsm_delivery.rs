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

fn load_quality_summary(dir: &Path) -> serde_json::Value {
    let mut files = Vec::new();
    find_files(
        dir,
        &|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n == "quality_summary.json")
        },
        &mut files,
    );
    assert!(
        !files.is_empty(),
        "expected quality_summary.json under {}",
        dir.display()
    );
    files.sort();
    serde_json::from_str(&fs::read_to_string(&files[0]).unwrap()).unwrap()
}

fn assert_no_soft_warnings(label: &str, dir: &Path) {
    let q = load_quality_summary(dir);
    let cv_max = q["geometry"]["cell_edge_length_cv"]["max"]
        .as_f64()
        .expect("cell_edge_length_cv.max");
    let isolated = q["topology"]["isolated_refined_cell_count"]
        .as_u64()
        .expect("isolated_refined_cell_count");
    eprintln!("[soft_check] {label}: cell_edge_length_cv.max={cv_max:.6}, isolated_refined_cell_count={isolated}");
    assert!(
        cv_max <= 0.35,
        "{label}: cell_edge_length_cv.max={cv_max:.6} exceeded soft threshold 0.35"
    );
    assert_eq!(
        isolated, 0,
        "{label}: expected isolated_refined_cell_count == 0, got {isolated}"
    );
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
    let mut p = ProjectConfig::scaffold(
        name,
        MeshIntentPreset::Custom,
        domain,
        ResolutionSpec::Nxp(nxp),
    );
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
    assert!(
        !mpas_files.is_empty(),
        "expected MPAS mesh.nc under {}",
        dir.display()
    );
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
    p.refinement.specified_circle =
        Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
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
    assert!(
        !icon_files.is_empty(),
        "expected ICON .nc4 under {}",
        dir.display()
    );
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
    p.refinement.specified_circle =
        Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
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
    assert!(
        !icon_files.is_empty(),
        "expected ICON .nc4 under {}",
        dir.display()
    );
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
    assert!(
        !mpas_files.is_empty(),
        "expected MPAS mesh.nc under {}",
        dir.display()
    );
    assert!(
        !graph_files.is_empty(),
        "expected graph.info under {}",
        dir.display()
    );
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
    mpas.refinement.specified_circle =
        Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
            lon: 115.0,
            lat: 27.5,
            radius_km: 800.0,
        }));
    mpas.refinement.cvsm.gradation_rings_per_level = 5;

    let out = run_project(&dir, &mpas, "reg_mpas");
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(
        out.status.success(),
        "MPAS stdout:\n{stdout}\nstderr:\n{stderr}"
    );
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
    assert!(
        !parents.is_empty(),
        "expected global parent gridfile under {}",
        dir.display()
    );
    assert!(
        !reg_grids.is_empty(),
        "expected cut-out regional gridfile under {}",
        dir.display()
    );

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
    colm.refinement.specified_circle =
        Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
            lon: 115.0,
            lat: 27.5,
            radius_km: 800.0,
        }));
    colm.refinement.cvsm.gradation_rings_per_level = 5;

    let out_c = run_project(&dir_colm, &colm, "reg_colm");
    let stderr_c = String::from_utf8_lossy(&out_c.stderr);
    let stdout_c = String::from_utf8_lossy(&out_c.stdout);
    assert!(
        out_c.status.success(),
        "CoLM stdout:\n{stdout_c}\nstderr:\n{stderr_c}"
    );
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
    assert!(
        !out.status.success(),
        "unreachable conformal stretch must fail"
    );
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
    fs::write(
        dir2.join("bbox.nml"),
        "bbox_num = 1\nbbox_refine = 0\n100.0 120.0 35.0 20.0\n",
    )
    .unwrap();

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
            f.file_name().and_then(|n| n.to_str()).is_some_and(|n| {
                n.starts_with("gridfile_")
                    && n.ends_with(".nc4")
                    && !n.ends_with("_global_parent.nc4")
            })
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

fn local_spacing_km(
    mesh: &earthmesh_cli::unstructured_mesh_support::UnstructuredMesh,
    lon: f64,
    lat: f64,
) -> f64 {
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
        if spot_a || spot_b {
            10.0
        } else {
            0.0
        }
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
    assert!(
        out.status.success(),
        "scoped stdout:\n{stdout}\nstderr:\n{stderr}"
    );
    assert_no_cmrc_leak(&stderr);

    let cert = load_certificate(&dir_scoped);
    assert_eq!(cert["backend"], "cvsm");
    assert_eq!(cert["mode"], "density_scvt");
    assert_eq!(cert["product_outcome"], "certified_adaptive");
    assert_eq!(cert["delivered_level_min"], 0);
    assert_eq!(cert["delivered_level_max"], 1);
    assert_eq!(
        cert["adaptivity_fulfillment"]["mixed_levels_delivered"],
        true
    );
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);
    assert!(
        criterion_hit_bins(&cert, "lai_mean") > 0,
        "expected lai_mean hits in cert:\n{}",
        cert["requirement_layers"]["threshold_sources"]
    );

    let scoped_mesh = earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(
        find_delivered_gridfile(&dir_scoped),
    )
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
    let unscoped_mesh = earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(
        find_delivered_gridfile(&dir_unscoped),
    )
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
    p.refinement.specified_circle =
        Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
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
    assert_eq!(
        cert["adaptivity_fulfillment"]["mixed_levels_delivered"],
        true
    );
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
            if (i + j) % 2 == 0 {
                0.0
            } else {
                9.0
            }
        } else {
            0.0
        }
    });
    write_f64_grid(&slope_path, "slope_avg", 144, 72, |i, j, lon, lat| {
        if (-10.0..=10.0).contains(&lon) && (25.0..=45.0).contains(&lat) {
            // Hotspot 3: rough checkerboard triggers slope_avg_std (> 4.0); slope_mean disabled.
            if (i + j) % 2 == 0 {
                0.0
            } else {
                20.0
            }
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
    assert_eq!(
        cert["adaptivity_fulfillment"]["mixed_levels_delivered"],
        true
    );
    assert_eq!(cert["physical_residuals"], 0);
    assert_eq!(cert["balance_residuals"], 0);

    for expected in [
        "lai_mean",
        "lai_std",
        "slope_avg_std",
        "landcover",
        "sea_ratio",
    ] {
        let hits = criterion_hit_bins(&cert, expected);
        assert!(
            hits > 0,
            "expected positive hits for '{expected}', got 0; criteria:\n{}",
            cert["requirement_layers"]["threshold_sources"]["criteria"]
        );
    }

    let mesh = earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(
        find_delivered_gridfile(&dir),
    )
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
    assert_no_soft_warnings("multi_threshold_independent_axes", &dir);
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
            if (i + j) % 2 == 0 {
                0.0
            } else {
                9.0
            }
        } else {
            0.0
        }
    });
    write_f64_grid(&slope_path, "slope_avg", 360, 180, |i, j, lon, lat| {
        if (-10.0..=10.0).contains(&lon) && (25.0..=45.0).contains(&lat) {
            if (i + j) % 2 == 0 {
                0.0
            } else {
                20.0
            }
        } else {
            0.0
        }
    });
    write_two_layer_ks(&ks_path, 360, 180, |i, j, lon, lat| {
        if (135.0..=150.0).contains(&lon) && (-30.0..=-18.0).contains(&lat) {
            (15.0, 15.0)
        } else if (150.0..=165.0).contains(&lon) && (-30.0..=-18.0).contains(&lat) {
            if (i + j) % 2 == 0 {
                (0.0, 0.0)
            } else {
                (16.0, 18.0)
            }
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
    assert_eq!(
        cert["adaptivity_fulfillment"]["mixed_levels_delivered"],
        true
    );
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
    let glonw = ds
        .variable("GLONW")
        .unwrap()
        .get_values::<f64, _>(..)
        .unwrap();
    let glatw = ds
        .variable("GLATW")
        .unwrap()
        .get_values::<f64, _>(..)
        .unwrap();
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
    assert_no_soft_warnings("multi_threshold_l2_cascaded", &dir);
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
    p.refinement.specified_circle =
        Some(SpecifiedCircleRefinements::One(SpecifiedCircleRefinement {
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
            .args([
                nml_path.to_str().unwrap(),
                "--max-tris",
                "200000",
                "--quiet",
            ]),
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
    assert_eq!(
        cert["adaptivity_fulfillment"]["mixed_levels_delivered"],
        true
    );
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
    let glonw = ds
        .variable("GLONW")
        .unwrap()
        .get_values::<f64, _>(..)
        .unwrap();
    let glatw = ds
        .variable("GLATW")
        .unwrap()
        .get_values::<f64, _>(..)
        .unwrap();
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
    assert_eq!(
        hydro_lvl, 2,
        "hydro hotspot should reach L2, got L{hydro_lvl}"
    );
    assert_eq!(
        thresh_lvl, 2,
        "threshold hotspot should reach L2, got L{thresh_lvl}"
    );
    assert!(
        bg_lvl <= 1,
        "background should stay strictly coarser, got L{bg_lvl}"
    );
    assert_no_soft_warnings("hydro_coast_plus_multi_threshold", &dir);
}

#[test]
fn cvsm_regional_mpas_ocean_circle_delivers_valid_cdf5_subset() {
    let dir = root("regional_mpas_ocean_circle");
    let landtype_path = dir.join("ocean.nc");
    write_i8_landtype(&landtype_path, 360, 180, |_, _, _, _| 0);

    // Confirm ProjectConfig validation permits CVSM Regional HEX MpasOcean.
    let circle = DomainConfig::Regional {
        shape: RegionShape::Circle {
            lon: 140.0,
            lat: 10.0,
            radius_km: 1_800.0,
        },
        sea_ratio: None,
    };
    let mut p = base_cvsm_project(
        "cvsm_mpas_ocean_circle",
        circle,
        MeshDomainKind::Ocean,
        ModelFormat::MpasOcean,
        MeshCellKind::Hex,
        16,
    );
    p.data_layers = vec![ProjectDataLayer {
        id: "landcover".into(),
        role: ProjectLayerRole::LandType,
        path: landtype_path.to_string_lossy().into_owned(),
        enabled: true,
        threshold_value: None,
    }];
    p.refinement.max_passes = 0;
    p.refinement.cvsm.uniform_only = true;
    p.delivery.mpas_netcdf_format = Some(MpasNetcdfFormat::Cdf5);
    p.validate()
        .expect("CVSM regional HEX MpasOcean project must validate");

    // Execute full CLI pipeline via direct namelist using the synthetic 1-deg ocean raster.
    let nml_path = dir.join("mpas_ocean_circle.nml");
    fs::write(
        &nml_path,
        format!(
            "&mkgrd\n  NL%EXPNME = 'cvsm_mpas_ocean_circle'\n  NL%base_dir = '{}/'\n  NL%mesh_type = 'oceanmesh'\n  NL%mode_grid = 'hex'\n  NL%mode_file = 'none'\n  NL%mode_file_description = 'none'\n  NL%NXP = 16\n  NL%refine = .TRUE.\n  NL%refine_backend = 'cvsm'\n  NL%gridnum_perdegree = 120\n  NL%landtype_file = '{}'\n  NL%mask_domain_global = .FALSE.\n  NL%mask_domain_type = 'circle'\n  NL%mask_domain_fprefix = 'inline:circle:lon=140,lat=10,radius_km=1800'\n  NL%mask_patch_on = .FALSE.\n  NL%output_format = 'MPAS-Ocean'\n  NL%mpas_netcdf_format = 'cdf5'\n/\n&cvsm\n  NL%uniform_only = .TRUE.\n  NL%allow_heptagons = 'auto'\n  NL%delivery = 'coupled'\n/\n",
            dir.display(),
            landtype_path.display(),
        ),
    )
    .unwrap();
    let out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .args([
                nml_path.to_str().unwrap(),
                "--max-tris",
                "200000",
                "--quiet",
            ]),
    )
    .unwrap_or_else(|error| panic!("run MPAS-Ocean circle CLI: {error}"));
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let grid_path = find_delivered_gridfile(&dir);
    let q_dir = dir.join("quality_check");
    let q_out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .args([
                "--mesh-quality",
                grid_path.to_str().unwrap(),
                q_dir.to_str().unwrap(),
                "--kind",
                "hex",
            ]),
    )
    .unwrap();
    assert!(
        q_out.status.success(),
        "quality stderr:\n{}",
        String::from_utf8_lossy(&q_out.stderr)
    );
    let q: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(q_dir.join("quality_summary.json")).unwrap())
            .unwrap();
    assert_ne!(q["verdict"], "fail", "quality_summary={q}");

    let mut mpas_meshes = Vec::new();
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n == "mesh.nc")
        },
        &mut mpas_meshes,
    );
    assert!(
        !mpas_meshes.is_empty(),
        "expected mesh.nc under {}",
        dir.display()
    );
    assert_cdf5_magic(&mpas_meshes[0]);

    let mut graphs = Vec::new();
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n == "graph.info")
        },
        &mut graphs,
    );
    assert!(
        !graphs.is_empty(),
        "expected graph.info under {}",
        dir.display()
    );
}

fn run_fvcom_circle(nxp: i32, radius: i32) -> (PathBuf, std::process::Output) {
    let dir = root(&format!("regional_fvcom_circle_{nxp}_{radius}"));
    let landtype_path = dir.join("ocean.nc");
    write_i8_landtype(&landtype_path, 360, 180, |_, _, _, _| 0);

    let circle = DomainConfig::Regional {
        shape: RegionShape::Circle {
            lon: 114.0,
            lat: 18.0,
            radius_km: f64::from(radius),
        },
        sea_ratio: None,
    };
    let mut p = base_cvsm_project(
        "cvsm_fvcom_circle",
        circle,
        MeshDomainKind::Ocean,
        ModelFormat::Fvcom,
        MeshCellKind::Tri,
        nxp,
    );
    p.data_layers = vec![ProjectDataLayer {
        id: "landcover".into(),
        role: ProjectLayerRole::LandType,
        path: landtype_path.to_string_lossy().into_owned(),
        enabled: true,
        threshold_value: None,
    }];
    p.refinement.max_passes = 0;
    p.refinement.cvsm.uniform_only = true;
    p.validate()
        .expect("CVSM regional TRI FVCOM project must validate");

    let nml_path = dir.join("fvcom_circle.nml");
    fs::write(
        &nml_path,
        format!(
            "&mkgrd\n  NL%EXPNME = 'cvsm_fvcom_circle'\n  NL%base_dir = '{}/'\n  NL%mesh_type = 'oceanmesh'\n  NL%mode_grid = 'tri'\n  NL%mode_file = 'none'\n  NL%mode_file_description = 'none'\n  NL%NXP = {nxp}\n  NL%refine = .TRUE.\n  NL%refine_backend = 'cvsm'\n  NL%gridnum_perdegree = 120\n  NL%landtype_file = '{}'\n  NL%mask_domain_global = .FALSE.\n  NL%mask_domain_type = 'circle'\n  NL%mask_domain_fprefix = 'inline:circle:lon=114,lat=18,radius_km={radius}'\n  NL%mask_patch_on = .FALSE.\n  NL%output_format = 'FVCOM'\n/\n&cvsm\n  NL%uniform_only = .TRUE.\n  NL%allow_heptagons = 'auto'\n  NL%delivery = 'tri'\n/\n",
            dir.display(),
            landtype_path.display(),
        ),
    )
    .unwrap();
    let out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .env("EARTHMESH_BOUNDARY_SNAP", "1")
            .env("RAYON_NUM_THREADS", "4")
            .args([
                nml_path.to_str().unwrap(),
                "--max-tris",
                "200000",
                "--quiet",
            ]),
    )
    .unwrap_or_else(|error| panic!("run FVCOM circle CLI: {error}"));
    (dir, out)
}

fn assert_fvcom_wall_certificate(dir: &Path, radius: f64) {
    let grid = find_delivered_gridfile(dir);
    let points = earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(&grid).unwrap();
    let rows = earthmesh_cli::obc_boundary_io::read_gridfile_boundary_wall_snapped_w_rows(&grid)
        .unwrap()
        .unwrap();
    assert!(!rows.is_empty());
    for row in &rows {
        let r = great_circle_km(114., 18., points.w_lon[*row], points.w_lat[*row])
            * earthmesh_geometry::EARTH_RADIUS_KM
            / 6371.;
        assert!((r - radius).abs() < 1.0e-3, "row {row} is off wall: {r} km");
    }
    let certificate = load_certificate(dir);
    let geometry = &certificate["published_domain_geometry"];
    let walls = &geometry["wall"];
    let interior = &geometry["interior"];
    assert_eq!(geometry["contract_pass"], true);
    assert_eq!(walls["contract_pass"], true);
    assert_eq!(walls["contract_maximum_deg"], 91.5);
    assert_eq!(interior["contract_maximum_deg"], 82.0);
    assert_eq!(
        walls["cells"].as_u64().unwrap() + interior["cells"].as_u64().unwrap(),
        geometry["cells"]
    );
    let input =
        earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile_without_neighbors(
            &points,
        )
        .unwrap();
    assert!(walls["cells"].as_u64().unwrap() > 0);
    for (is_wall, tier) in [(false, interior), (true, walls)] {
        let cells: Vec<_> = input
            .cells
            .iter()
            .filter(|c| c.vertices.iter().any(|v| rows.contains(v)) == is_wall)
            .cloned()
            .collect();
        assert_eq!(tier["cells"], cells.len());
        if cells.is_empty() {
            continue;
        }
        let stats =
            earthmesh_quality::audit_domain_publication(&earthmesh_quality::QualityMeshInput {
                vertices: input.vertices.clone(),
                cells,
            });
        assert!((stats.min_angle_deg - tier["minimum_angle_deg"].as_f64().unwrap()).abs() < 1e-9);
        assert!((stats.max_angle_deg - tier["maximum_angle_deg"].as_f64().unwrap()).abs() < 1e-9);
        assert!(stats.min_angle_deg >= tier["contract_minimum_deg"].as_f64().unwrap());
        assert!(stats.max_angle_deg <= tier["contract_maximum_deg"].as_f64().unwrap());
    }
}

#[test]
fn cvsm_regional_fvcom_moved_without_flips_keeps_parent_lineage() {
    let (dir, out) = run_fvcom_circle(8, 1000);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(out.status.success(), "{stderr}");
    assert!(stderr.contains("flipped=0"), "{stderr}");
    assert_eq!(
        load_certificate(&dir)["published_grid_topology_modified"],
        false
    );
    assert_fvcom_wall_certificate(&dir, 1000.);
}

#[test]
fn cvsm_regional_fvcom_partial_wall_never_relaxes_off_wall_cells() {
    let (dir, out) = run_fvcom_circle(16, 1200);
    assert!(
        out.status.success(),
        "{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert_fvcom_wall_certificate(&dir, 1200.);
    let geometry = &load_certificate(&dir)["published_domain_geometry"];
    assert!(geometry["interior"]["cells"].as_u64().unwrap() > 0);
}

#[test]
fn cvsm_regional_fvcom_circle_snaps_boundary_and_passes_quality_gate() {
    let (dir, out) = run_fvcom_circle(32, 1400);
    let stderr = String::from_utf8_lossy(&out.stderr);
    let stdout = String::from_utf8_lossy(&out.stdout);
    assert!(out.status.success(), "stdout:\n{stdout}\nstderr:\n{stderr}");
    assert_no_cmrc_leak(&stderr);

    let grid_path = find_delivered_gridfile(&dir);
    assert!(
        earthmesh_cli::obc_boundary_io::read_gridfile_boundary_wall_snapped(&grid_path).unwrap(),
        "expected earthmesh_boundary_wall_snapped=1 on {}",
        grid_path.display()
    );

    assert_fvcom_wall_certificate(&dir, 1400.);
    let q_dir = dir.join("quality_check");
    let q_out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .args([
                "--mesh-quality",
                grid_path.to_str().unwrap(),
                q_dir.to_str().unwrap(),
                "--kind",
                "tri",
            ]),
    )
    .unwrap();
    assert!(
        q_out.status.success(),
        "quality stderr:\n{}",
        String::from_utf8_lossy(&q_out.stderr)
    );
    let q: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(q_dir.join("quality_summary.json")).unwrap())
            .unwrap();
    assert_eq!(q["verdict"], "pass", "quality_summary={q}");

    let mut grd_files = Vec::new();
    let mut obc_files = Vec::new();
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with("FVCOM_") && n.ends_with("_grd.dat"))
        },
        &mut grd_files,
    );
    find_files(
        &dir,
        &|f| {
            f.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n.starts_with("FVCOM_") && n.ends_with("_obc.dat"))
        },
        &mut obc_files,
    );
    assert!(!grd_files.is_empty(), "expected FVCOM *_grd.dat");
    assert!(!obc_files.is_empty(), "expected FVCOM *_obc.dat");
}

#[test]
fn cvsm_regional_fvcom_legacy_candidates_and_invalid_rows_get_no_exemption() {
    use earthmesh_cli::obc_boundary_io::{
        read_gridfile_boundary_wall_mask, write_gridfile_boundary_wall_snapped_w_rows,
    };
    let dir = root("legacy_wall");
    let path = dir.join("mesh.nc4");
    let mut file = netcdf::create(&path).unwrap();
    file.add_attribute("earthmesh_boundary_wall_snapped", 1_i32)
        .unwrap();
    file.add_attribute("earthmesh_boundary_wall_snapped_w_rows", vec![2_i32, 3])
        .unwrap();
    file.close().unwrap();
    assert_eq!(read_gridfile_boundary_wall_mask(&path, 4).unwrap(), None);
    write_gridfile_boundary_wall_snapped_w_rows(&path, &[2]).unwrap();
    assert_eq!(
        read_gridfile_boundary_wall_mask(&path, 4).unwrap(),
        Some(vec![false, false, true, false])
    );
    assert!(read_gridfile_boundary_wall_mask(&path, 2).is_err());
}

#[test]
fn cvsm_regional_explicit_circle_never_silently_delivers_level_zero() {
    let make_nml = |name: &str, nlon: usize, nlat: usize| {
        format!(
            "&mkgrd\n NL%EXPNME='{name}'\n NL%base_dir='./'\n NL%NXP=16\n NL%mesh_type='atmosmesh'\n NL%mode_grid='hex'\n NL%mode_file='none'\n NL%mode_file_description='none'\n NL%output_format='MPAS'\n NL%refine=.true.\n NL%refine_backend='cvsm'\n NL%gridnum_perdegree=120\n NL%landtype_file='none'\n NL%mask_domain_global=.false.\n NL%mask_domain_type='bbox'\n NL%mask_domain_fprefix='inline:bbox:w=-20,e=20,s=-20,n=20'\n NL%mask_patch_on=.false.\n/\n&mkrefine\n RL%Istransition=.true.\n RL%SpringGlobal_type=0\n RL%SpringRegional_type=1\n RL%refine_spc=.true.\n RL%refine_cal=.false.\n RL%max_iter_spc=1\n RL%mask_refine_spc_type='circle'\n RL%mask_refine_spc_fprefix='inline:circle:lon=0,lat=0,radius_km=300'\n/\n&hfield\n NL%hfield_on=.true.\n NL%hfield_nlon={nlon}\n NL%hfield_nlat={nlat}\n/\n&cvsm\n NL%uniform_only=.false.\n NL%delivery='coupled'\n/\n"
        )
    };
    let dir = root("regional_unsampled_circle");
    for (name, nlon, nlat) in [("coarse", 4, 2), ("midsize", 72, 36)] {
        let nml = dir.join(format!("{name}.nml"));
        fs::write(&nml, make_nml(name, nlon, nlat)).unwrap();
        let out = support::output(
            Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
                .current_dir(&dir)
                .env("RAYON_NUM_THREADS", "4")
                .args([nml.to_str().unwrap(), "--max-tris", "200000", "--quiet"]),
        )
        .unwrap();
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert!(
            !out.status.success(),
            "{name} ({nlon}x{nlat}) must fail instead of delivering L0"
        );
        assert!(
            stderr.contains("CriterionNotCertifiable"),
            "{name} stderr={stderr}"
        );
        assert!(!dir.join(format!("{name}/result/certified_ready")).exists());
    }

    let fine = dir.join("fine.nml");
    fs::write(&fine, make_nml("fine", 360, 180)).unwrap();
    let out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .env("RAYON_NUM_THREADS", "4")
            .args([fine.to_str().unwrap(), "--max-tris", "200000", "--quiet"]),
    )
    .unwrap();
    assert!(
        out.status.success(),
        "fine stderr:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let cert = load_certificate(&dir.join("fine"));
    assert_eq!(cert["delivered_level_max"], 1);
    assert_eq!(cert["physical_residuals"], 0);
}

fn coupled_namelist(dir: &Path, land_path: &Path, nxp: usize) -> PathBuf {
    let nml = dir.join("coupled.nml");
    fs::write(
        &nml,
        format!(
            "&mkgrd\n  NL%EXPNME = 'cvsm_loc'\n  NL%base_dir = './'\n  NL%mesh_type = 'LOCmesh'\n  NL%mode_grid = 'hex'\n  NL%mode_file = 'none'\n  NL%mode_file_description = 'none'\n  NL%NXP = {nxp}\n  NL%refine = .TRUE.\n  NL%refine_backend = 'cvsm'\n  NL%gridnum_perdegree = 120\n  NL%landtype_file = '{}'\n  NL%mask_domain_global = .TRUE.\n  NL%mask_patch_on = .FALSE.\n  NL%output_format = 'CoLM'\n  NL%coupling_identify_coastline = .TRUE.\n/\n&cvsm\n  NL%uniform_only = .TRUE.\n  NL%delivery = 'coupled'\n/\n",
            land_path.display()
        ),
    )
    .unwrap();
    nml
}

#[test]
fn coupled_loc_api_publishes_one_complete_generation_or_preserves_the_previous_one() {
    let dir = root("coupled_loc_direct");
    let run = |nxp, land_columns| {
        let land_path = dir.join(format!("land-{land_columns}.nc"));
        write_i8_landtype(&land_path, 360, 180, |i, _, _, _| {
            i8::from(i < land_columns)
        });
        let input = coupled_namelist(&dir, &land_path, nxp);
        earthmesh_cli::run_refine_pipeline_namelist(&input, &dir, 10_000, Some(1))
    };
    let snapshot = || {
        let mut files = std::collections::BTreeMap::new();
        for sub in ["result", "standard"] {
            let folder = dir.join("cvsm_loc").join(sub);
            if folder.exists() {
                for entry in fs::read_dir(folder).unwrap() {
                    let path = entry.unwrap().path();
                    files.insert(path.clone(), fs::read(&path).unwrap());
                }
            }
        }
        files
    };

    // All ocean cannot produce a land mesh, even on the first run.
    assert!(run(8, 0).unwrap_err().to_string().contains("landmesh"));
    assert!(snapshot().is_empty());

    let success = run(8, 180).unwrap();
    let certified = success.certified_run.unwrap();
    assert!(certified.ready_marker.is_file());
    let kept = success.landtype_masked_cells.unwrap();
    assert!(kept > 0);
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(certified.resources).unwrap()).unwrap();
    assert_eq!(resources["landtype_masked_cells"], kept);
    assert_eq!(resources["landtype_kept_cells"], kept);
    let coupled = success.coupled_outputs.unwrap();
    let manifest: serde_json::Value =
        serde_json::from_slice(&fs::read(&coupled.manifest).unwrap()).unwrap();
    for (key, path) in [
        ("coupling_quality_json", &coupled.coupling_quality),
        ("coupling_netcdf", &coupled.coupling_netcdf.output),
    ] {
        assert!(path.is_file());
        assert_eq!(manifest["products"][key], path.to_str().unwrap());
    }
    let file = netcdf::open(&coupled.coupling_netcdf.output).unwrap();
    let manifest_path: String = file
        .attribute("delivery_manifest")
        .unwrap()
        .value()
        .unwrap()
        .try_into()
        .unwrap();
    assert_eq!(Path::new(&manifest_path), coupled.manifest);
    drop(file);

    // Fail after producing the new land mesh. Keep the old marker AND all
    // the bytes it certifies, without leaking any of the new NXP's files.
    let before = snapshot();
    assert!(run(9, 360).unwrap_err().to_string().contains("oceanmesh"));
    assert_eq!(snapshot(), before);

    // A conflict at the very last coupling destination must roll back the
    // main generation as well, including its readiness marker.
    let blocked = dir.join("cvsm_loc/standard/CoLM_gridfile_NXP0009_hex_manifest.json");
    fs::create_dir(&blocked).unwrap();
    let error = run(9, 180).unwrap_err();
    assert!(
        error
            .to_string()
            .contains("atomic artifact publication failed"),
        "{error}"
    );
    fs::remove_dir(&blocked).unwrap();
    assert_eq!(snapshot(), before);
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn cvsm_global_coupled_loc_delivers_submeshes_and_colm_outputs() {
    let dir = root("global_coupled_loc");
    let land_path = dir.join("land.nc");
    write_i8_landtype(
        &land_path,
        360,
        180,
        |i, _, _, _| if i < 180 { 1 } else { 0 },
    );

    let nml = coupled_namelist(&dir, &land_path, 8);
    let out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .env("RAYON_NUM_THREADS", "4")
            .args([nml.to_str().unwrap(), "--max-tris", "10000", "--quiet"]),
    )
    .unwrap();
    assert!(
        out.status.success(),
        "coupled nml stderr:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let nml_dir = dir.join("cvsm_loc");
    assert!(nml_dir.join("result/gridfile_NXP0008_hex.nc4").exists());
    assert!(nml_dir
        .join("result/gridfile_NXP0008_hex_landmesh.nc4")
        .exists());
    assert!(nml_dir
        .join("result/gridfile_NXP0008_hex_oceanmesh.nc4")
        .exists());
    for suffix in ["cells.csv", "coupling.nc4", "quality.json", "manifest.json"] {
        assert!(
            nml_dir
                .join(format!("standard/CoLM_gridfile_NXP0008_hex_{suffix}"))
                .exists(),
            "missing coupled artifact {suffix}"
        );
    }

    // For the --project Coupled test, build a real 120/deg NetCDF-4 raster with
    // fill=0 (ocean) and a 40x40 degree land block (value=1) so both land and
    // ocean cells are populated while keeping the fixture tiny and fast.
    let land120_path = dir.join("land120.nc");
    {
        let mut file = netcdf::create(&land120_path).unwrap();
        file.add_dimension("lon", 43_200).unwrap();
        file.add_dimension("lat", 21_600).unwrap();
        let mut var = file
            .add_variable::<i8>("landtype", &["lon", "lat"])
            .unwrap();
        var.set_compression(1, true).unwrap();
        var.set_chunking(&[2400, 2400]).unwrap();
        var.set_fill_value(0_i8).unwrap();
        let land_block = vec![1_i8; 2400 * 2400];
        var.put_values(&land_block, (18_000..20_400, 9_600..12_000))
            .unwrap();
        file.close().unwrap();
    }
    let mut project = base_cvsm_project(
        "cvsm_coupled_proj",
        DomainConfig::Global,
        MeshDomainKind::Coupled,
        ModelFormat::CoLM,
        MeshCellKind::Hex,
        8,
    );
    project.data_layers = vec![ProjectDataLayer {
        id: "landcover".into(),
        role: ProjectLayerRole::LandType,
        path: land120_path.to_string_lossy().into_owned(),
        enabled: true,
        threshold_value: None,
    }];
    project.refinement.max_passes = 0;
    project.refinement.cvsm.uniform_only = true;
    project.coupling = Some(earthmesh_project::CoupledMeshConfig {
        identify_coastline: true,
        ..earthmesh_project::CoupledMeshConfig::default()
    });
    let proj_path = dir.join("coupled.yaml");
    fs::write(&proj_path, project.to_yaml().unwrap()).unwrap();
    let out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .env("RAYON_NUM_THREADS", "4")
            .args([
                "--project",
                proj_path.to_str().unwrap(),
                "--max-tris",
                "10000",
                "--quiet",
            ]),
    )
    .unwrap();
    assert!(
        out.status.success(),
        "coupled project stderr:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    let mut delivery_files = Vec::new();
    find_files(
        &dir,
        &|p| {
            p.file_name()
                .and_then(|n| n.to_str())
                .is_some_and(|n| n == "project_delivery.json")
        },
        &mut delivery_files,
    );
    assert!(!delivery_files.is_empty());
    let delivery: serde_json::Value =
        serde_json::from_str(&fs::read_to_string(&delivery_files[0]).unwrap()).unwrap();
    assert_eq!(delivery["model_delivery_status"], "model_delivered");
    for key in [
        "coupled_land_gridfile",
        "coupled_ocean_gridfile",
        "colm_coupling_csv",
        "colm_coupling_netcdf",
        "colm_coupling_quality",
        "colm_coupling_manifest",
    ] {
        assert!(
            delivery["model_artifacts"].get(key).is_some(),
            "missing {key} in {delivery}"
        );
    }
}

#[test]
fn cvsm_regional_ocean_icon_exports_without_disabling_snap_env() {
    let dir = root("regional_ocean_icon");
    let ocean = dir.join("ocean.nc");
    write_i8_landtype(&ocean, 360, 180, |_, _, _, _| 0);
    let nml = dir.join("icon.nml");
    fs::write(
        &nml,
        format!(
            "&mkgrd\n NL%EXPNME='icon_snap'\n NL%base_dir='./'\n NL%NXP=8\n NL%mesh_type='oceanmesh'\n NL%mode_grid='tri'\n NL%mode_file='none'\n NL%mode_file_description='none'\n NL%output_format='ICON'\n NL%refine=.true.\n NL%refine_backend='cvsm'\n NL%gridnum_perdegree=120\n NL%landtype_file='{}'\n NL%mask_domain_global=.false.\n NL%mask_domain_type='circle'\n NL%mask_domain_fprefix='inline:circle:lon=114,lat=18,radius_km=1000'\n NL%mask_patch_on=.false.\n/\n&cvsm\n NL%uniform_only=.true.\n NL%delivery='tri'\n/\n",
            ocean.display()
        ),
    )
    .unwrap();
    let out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .env_remove("EARTHMESH_BOUNDARY_SNAP")
            .env("RAYON_NUM_THREADS", "4")
            .args([nml.to_str().unwrap(), "--max-tris", "200000", "--quiet"]),
    )
    .unwrap();
    assert!(
        out.status.success(),
        "icon stderr:\n{}",
        String::from_utf8_lossy(&out.stderr)
    );
    assert!(dir
        .join("icon_snap/result/standard/ICON_gridfile_NXP0008_tri_oceanmesh.nc4")
        .exists());
}

#[test]
fn cvsm_project_default_budget_honors_maximum_cells_and_explicit_max_tris() {
    let dir = root("project_default_budget");
    let land = dir.join("land.nc");
    write_i8_landtype(&land, 360, 180, |_, _, _, _| 1);

    let mut project = base_cvsm_project(
        "cvsm_budget_check",
        DomainConfig::Global,
        MeshDomainKind::Atmosphere,
        ModelFormat::Mpas,
        MeshCellKind::Hex,
        40,
    );
    project.data_layers = vec![ProjectDataLayer {
        id: "landcover".into(),
        role: ProjectLayerRole::LandType,
        path: land.to_string_lossy().into_owned(),
        enabled: true,
        threshold_value: None,
    }];
    project.refinement.max_passes = 1;
    project.refinement.specified_bbox = Some(earthmesh_project::SpecifiedBboxRefinement {
        w: -179.99,
        e: 179.99,
        s: -89.99,
        n: 89.99,
    });
    project.refinement.cvsm.maximum_cells = 140_000;
    let proj_path = dir.join("budget.yaml");
    fs::write(&proj_path, project.to_yaml().unwrap()).unwrap();

    // Without --max-tris, project default budget must honor cvsm.maximum_cells (140000 -> 70002),
    // NOT truncate to 20*40^2*4 = 128000 -> 64002.
    let out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .env("RAYON_NUM_THREADS", "4")
            .args(["--project", proj_path.to_str().unwrap(), "--quiet"]),
    )
    .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "expected budget error");
    assert!(
        stderr.contains("exceeding budget 70002"),
        "expected budget 70002 from cvsm.maximum_cells, got: {stderr}"
    );

    // Explicit --max-tris still caps a larger configured cvsm.maximum_cells.
    project.refinement.cvsm.maximum_cells = 10_000_000;
    let proj_capped = dir.join("budget_capped.yaml");
    fs::write(&proj_capped, project.to_yaml().unwrap()).unwrap();
    let out = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&dir)
            .env("RAYON_NUM_THREADS", "4")
            .args([
                "--project",
                proj_capped.to_str().unwrap(),
                "--max-tris",
                "140000",
                "--quiet",
            ]),
    )
    .unwrap();
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert!(!out.status.success(), "expected explicit --max-tris cap");
    assert!(
        stderr.contains("exceeding budget 70002"),
        "expected explicit --max-tris budget 70002, got: {stderr}"
    );
}
