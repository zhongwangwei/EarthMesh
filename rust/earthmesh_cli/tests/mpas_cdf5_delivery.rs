mod support;

use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};

use earthmesh_cli::{
    mpas_gridfile_context::{MpasGridfileContext, MpasWidthSource},
    mpas_gridfile_writers::write_mpas_from_final_gridfile_with_format,
    unstructured_mesh_support::{GridfileMetadataSlices, UnstructuredMesh},
};
use earthmesh_project::{
    DomainConfig, MeshCellKind, MeshDomainKind, MeshIntentPreset, ModelFormat, MpasNetcdfFormat,
    ProjectConfig, ResolutionSpec, ViolationPolicy,
};

fn temp_root(name: &str) -> PathBuf {
    let root =
        std::env::temp_dir().join(format!("earthmesh_mpas_cdf5_{name}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&root);
    fs::create_dir_all(&root).unwrap();
    root
}

fn canonical_voronoi_fixture_mesh() -> UnstructuredMesh {
    let state = earthmesh_mesh::gridinit_voronoi_state_canonical(1, 0, 1.0, 0.25, 100)
        .expect("gridinit voronoi state");
    earthmesh_cli::mesh_conversion_gridfile_state::gridfile_mesh_from_one_based_state(
        &state.grid,
        &state.tabs,
    )
    .expect("one-based gridinit fixture to unstructured mesh")
}

fn write_fixture_gridfile(path: &Path) {
    let mesh = canonical_voronoi_fixture_mesh();
    let context = MpasGridfileContext::from_producer(
        &mesh,
        vec![480.0; mesh.w_points.len()],
        1,
        1,
        MpasWidthSource::GridinitUniformBase,
    )
    .expect("mpas context");
    let m_lineage = (0..mesh.m_points.len() as i64).collect::<Vec<_>>();
    let w_lineage = (0..mesh.w_points.len() as i64).collect::<Vec<_>>();
    earthmesh_cli::unstructured_mesh_io::write_unstructured_mesh_netcdf_with_metadata(
        path,
        &mesh,
        GridfileMetadataSlices {
            mpas: Some(&context),
            m_lineage: Some(&m_lineage),
            w_lineage: Some(&w_lineage),
            ..GridfileMetadataSlices::default()
        },
    )
    .expect("write fixture gridfile");
}

fn assert_cdf5_magic(path: &Path) {
    let bytes = fs::read(path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    assert!(
        bytes.starts_with(b"CDF\x05"),
        "expected CDF-5 header in {}, got {:?}",
        path.display(),
        &bytes[..bytes.len().min(4)]
    );
}

fn assert_netcdf4_magic(path: &Path) {
    let bytes = fs::read(path).unwrap_or_else(|e| panic!("read {}: {e}", path.display()));
    assert!(
        bytes.starts_with(b"\x89HDF"),
        "expected NetCDF-4/HDF5 header in {}, got {:?}",
        path.display(),
        &bytes[..bytes.len().min(4)]
    );
}

fn assert_mpas_kite_area_conservation(path: &Path) {
    let file = netcdf::open(path).unwrap_or_else(|e| panic!("open {}: {e}", path.display()));
    let n_cells = file.dimension_len("nCells").expect("nCells dim");
    let n_vertices = file.dimension_len("nVertices").expect("nVertices dim");
    let cov: Vec<i32> = file
        .variable("cellsOnVertex")
        .expect("cellsOnVertex")
        .get_values(..)
        .expect("read cellsOnVertex");
    let kites: Vec<f64> = file
        .variable("kiteAreasOnVertex")
        .expect("kiteAreasOnVertex")
        .get_values(..)
        .expect("read kiteAreasOnVertex");
    let area_cell: Vec<f64> = file
        .variable("areaCell")
        .expect("areaCell")
        .get_values(..)
        .expect("read areaCell");
    let area_tri: Vec<f64> = file
        .variable("areaTriangle")
        .expect("areaTriangle")
        .get_values(..)
        .expect("read areaTriangle");
    assert_eq!(cov.len(), n_vertices * 3);
    assert_eq!(kites.len(), n_vertices * 3);
    assert_eq!(area_cell.len(), n_cells);
    assert_eq!(area_tri.len(), n_vertices);

    let mut sum_by_cell = vec![0.0_f64; n_cells];
    let mut max_tri_rel = 0.0_f64;
    for v in 0..n_vertices {
        let base = v * 3;
        let tri_sum = kites[base] + kites[base + 1] + kites[base + 2];
        max_tri_rel = max_tri_rel.max((tri_sum - area_tri[v]).abs() / area_tri[v].max(1.0e-30));
        for slot in 0..3 {
            let cid = cov[base + slot];
            assert!(
                cid >= 1 && (cid as usize) <= n_cells,
                "invalid cellsOnVertex[{v},{slot}]={cid} in {}",
                path.display()
            );
            sum_by_cell[cid as usize - 1] += kites[base + slot];
        }
    }
    let mut max_cell_rel = 0.0_f64;
    for c in 0..n_cells {
        max_cell_rel =
            max_cell_rel.max((sum_by_cell[c] - area_cell[c]).abs() / area_cell[c].max(1.0e-30));
    }
    assert!(
        max_tri_rel < 1.0e-9,
        "{}: max vertex kite-sum rel err {max_tri_rel:.3e} >= 1e-9",
        path.display()
    );
    assert!(
        max_cell_rel < 1.0e-9,
        "{}: max cell kite-sum rel err {max_cell_rel:.3e} >= 1e-9",
        path.display()
    );
}

fn assert_mpas_angle_edge_exact(path: &Path) {
    let file = netcdf::open(path).unwrap_or_else(|e| panic!("open {}: {e}", path.display()));
    let n_cells = file.dimension_len("nCells").expect("nCells dim");
    let n_edges = file.dimension_len("nEdges").expect("nEdges dim");
    let xc: Vec<f64> = file
        .variable("xCell")
        .expect("xCell")
        .get_values(..)
        .unwrap();
    let yc: Vec<f64> = file
        .variable("yCell")
        .expect("yCell")
        .get_values(..)
        .unwrap();
    let zc: Vec<f64> = file
        .variable("zCell")
        .expect("zCell")
        .get_values(..)
        .unwrap();
    let xe: Vec<f64> = file
        .variable("xEdge")
        .expect("xEdge")
        .get_values(..)
        .unwrap();
    let ye: Vec<f64> = file
        .variable("yEdge")
        .expect("yEdge")
        .get_values(..)
        .unwrap();
    let ze: Vec<f64> = file
        .variable("zEdge")
        .expect("zEdge")
        .get_values(..)
        .unwrap();
    let lat_e: Vec<f64> = file
        .variable("latEdge")
        .expect("latEdge")
        .get_values(..)
        .unwrap();
    let lon_e: Vec<f64> = file
        .variable("lonEdge")
        .expect("lonEdge")
        .get_values(..)
        .unwrap();
    let coe: Vec<i32> = file
        .variable("cellsOnEdge")
        .expect("cellsOnEdge")
        .get_values(..)
        .unwrap();
    let angle_edge: Vec<f64> = file
        .variable("angleEdge")
        .expect("angleEdge")
        .get_values(..)
        .unwrap();

    let norm = |v: [f64; 3]| -> [f64; 3] {
        let m = (v[0] * v[0] + v[1] * v[1] + v[2] * v[2]).sqrt();
        [v[0] / m, v[1] / m, v[2] / m]
    };
    let dot3 = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];

    let mut max_err = 0.0_f64;
    let mut worst_edge = 0usize;
    for i in 0..n_edges {
        let c1 = coe[2 * i] as usize - 1;
        let c2 = coe[2 * i + 1] as usize - 1;
        assert!(c1 < n_cells && c2 < n_cells);
        let p1 = norm([xc[c1], yc[c1], zc[c1]]);
        let p2 = norm([xc[c2], yc[c2], zc[c2]]);
        let e = norm([xe[i], ye[i], ze[i]]);
        let dc = [p2[0] - p1[0], p2[1] - p1[1], p2[2] - p1[2]];
        let proj = dot3(dc, e);
        let n_hat = norm([
            dc[0] - proj * e[0],
            dc[1] - proj * e[1],
            dc[2] - proj * e[2],
        ]);
        let lat = lat_e[i];
        let lon = lon_e[i];
        let east = [-lon.sin(), lon.cos(), 0.0];
        let north = [-lat.sin() * lon.cos(), -lat.sin() * lon.sin(), lat.cos()];
        let ref_ang = dot3(n_hat, north).atan2(dot3(n_hat, east));
        let mut diff = (angle_edge[i] - ref_ang) % (2.0 * std::f64::consts::PI);
        if diff > std::f64::consts::PI {
            diff -= 2.0 * std::f64::consts::PI;
        }
        if diff < -std::f64::consts::PI {
            diff += 2.0 * std::f64::consts::PI;
        }
        if diff.abs() > max_err {
            max_err = diff.abs();
            worst_edge = i;
        }
    }
    assert!(
        max_err < 1.0e-10,
        "{}: max angleEdge error {max_err:.3e} rad at edge {worst_edge} (lat={:.3} deg) >= 1e-10",
        path.display(),
        lat_e[worst_edge].to_degrees()
    );
}

fn stdout_value(stdout: &str, key: &str) -> Option<String> {
    stdout
        .lines()
        .find_map(|line| line.strip_prefix(key).map(|value| value.trim().to_string()))
}

fn mpas_project(name: &str, format: Option<MpasNetcdfFormat>) -> ProjectConfig {
    let mut project = ProjectConfig::scaffold(
        name,
        MeshIntentPreset::AtmosphereMpas,
        DomainConfig::Global,
        ResolutionSpec::Nxp(4),
    );
    project.target.kind = MeshDomainKind::Atmosphere;
    project.target.cell = MeshCellKind::Hex;
    project.target.model_format = ModelFormat::Mpas;
    project.data_layers.clear();
    project.refinement.enabled = false;
    project.refinement.max_passes = 0;
    project.quality.on_violation = ViolationPolicy::Warn;
    project.expert.openmp = Some(1);
    project.expert.niter = Some(1);
    project.delivery.mpas_netcdf_format = format;
    project
}

#[test]
fn final_mpas_writer_never_cleans_up_its_input_as_a_stale_sibling() {
    let root = temp_root("stale_input");
    for container in [MpasNetcdfFormat::Cdf5, MpasNetcdfFormat::Netcdf4] {
        let out = root.join(container.file_extension());
        fs::create_dir(&out).unwrap();
        let input = out.join(container.alternate_mesh_filename());
        write_fixture_gridfile(&input);
        let bytes = fs::read(&input).unwrap();
        let target = out.join(container.final_mesh_filename());
        fs::write(&target, b"old mesh").unwrap();
        fs::write(out.join("graph.info"), b"old graph").unwrap();

        let err = write_mpas_from_final_gridfile_with_format(
            &input,
            &out,
            ModelFormat::MpasSimple,
            container,
        )
        .unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput);
        assert_eq!(fs::read(&input).unwrap(), bytes);
        assert_eq!(fs::read(&target).unwrap(), b"old mesh");
        assert_eq!(fs::read(out.join("graph.info")).unwrap(), b"old graph");
    }
    let _ = fs::remove_dir_all(&root);
}

#[cfg(unix)]
#[test]
fn final_mpas_writer_rejects_stale_sibling_aliases_of_parent_and_selection() {
    use earthmesh_cli::mpas_gridfile_writers::write_mpas_from_final_gridfile_with_parent_and_format;

    let root = temp_root("stale_alias");
    let parent = root.join("parent.nc4");
    let selected = root.join("selected.nc4");
    write_fixture_gridfile(&parent);
    fs::copy(&parent, &selected).unwrap();
    let bytes = fs::read(&parent).unwrap();
    for source in [&parent, &selected] {
        let stale = root.join("mesh.nc4");
        fs::hard_link(source, &stale).unwrap();
        let err = write_mpas_from_final_gridfile_with_parent_and_format(
            &selected,
            &parent,
            &root,
            ModelFormat::Mpas,
            MpasNetcdfFormat::Cdf5,
        )
        .unwrap_err();
        assert_eq!(err.kind(), std::io::ErrorKind::InvalidInput, "{err}");
        assert_eq!(fs::read(&stale).unwrap(), bytes);
        assert_eq!(fs::read(source).unwrap(), bytes);
        assert!(!root.join("mesh.nc").exists());
        assert!(!root.join("graph.info").exists());
        fs::remove_file(stale).unwrap();
    }
    let _ = fs::remove_dir_all(&root);
}

#[test]
fn final_mpas_writer_alternates_cdf5_and_netcdf4_and_cleans_stale_sibling() {
    let root = temp_root("alternate");
    let gridfile = root.join("gridfile.nc4");
    write_fixture_gridfile(&gridfile);
    let out = root.join("MPAS_out");
    fs::create_dir_all(&out).unwrap();

    let (cdf5_mesh, cdf5_graph) = write_mpas_from_final_gridfile_with_format(
        &gridfile,
        &out,
        ModelFormat::Mpas,
        MpasNetcdfFormat::Cdf5,
    )
    .expect("write cdf5");
    assert_eq!(cdf5_mesh, out.join("mesh.nc"));
    assert_eq!(cdf5_graph, Some(out.join("graph.info")));
    assert_cdf5_magic(&cdf5_mesh);
    assert!(!out.join("mesh.nc4").exists());

    let (nc4_mesh, nc4_graph) = write_mpas_from_final_gridfile_with_format(
        &gridfile,
        &out,
        ModelFormat::Mpas,
        MpasNetcdfFormat::Netcdf4,
    )
    .expect("write netcdf4");
    assert_eq!(nc4_mesh, out.join("mesh.nc4"));
    assert_eq!(nc4_graph, Some(out.join("graph.info")));
    assert_netcdf4_magic(&nc4_mesh);
    assert!(
        !out.join("mesh.nc").exists(),
        "stale mesh.nc must be removed when switching back to Netcdf4"
    );

    let (cdf5_again, _) = write_mpas_from_final_gridfile_with_format(
        &gridfile,
        &out,
        ModelFormat::Mpas,
        MpasNetcdfFormat::Cdf5,
    )
    .expect("write cdf5 again");
    assert_eq!(cdf5_again, out.join("mesh.nc"));
    assert_cdf5_magic(&cdf5_again);
    assert!(
        !out.join("mesh.nc4").exists(),
        "stale mesh.nc4 must be removed when switching to Cdf5"
    );

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn cli_project_cdf5_delivery_writes_cdf5_mesh() {
    let root = temp_root("project");
    let yaml_path = root.join("project.yaml");
    let project = mpas_project("proj_cdf5", Some(MpasNetcdfFormat::Cdf5));
    fs::write(&yaml_path, project.to_yaml().unwrap()).unwrap();

    let output = support::output(
        Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"))
            .current_dir(&root)
            .args(["--project", yaml_path.to_str().unwrap(), "--quiet"]),
    )
    .expect("run earthmesh_cli --project");
    let stdout = String::from_utf8_lossy(&output.stdout);
    let stderr = String::from_utf8_lossy(&output.stderr);
    assert!(
        output.status.success(),
        "project cdf5 failed\nstdout:\n{stdout}\nstderr:\n{stderr}"
    );
    let mesh = PathBuf::from(stdout_value(&stdout, "mpas_mesh_input=").expect("mpas_mesh_input"));
    assert_eq!(mesh.file_name().and_then(|s| s.to_str()), Some("mesh.nc"));
    assert_cdf5_magic(&mesh);
    assert_mpas_kite_area_conservation(&mesh);
    assert_mpas_angle_edge_exact(&mesh);
    let _ = fs::remove_dir_all(&root);
}

#[test]
fn cli_standalone_cmrc_namelist_and_flag_override_write_cdf5() {
    let root = temp_root("cmrc");
    let cases_dir = root.join("cases");
    let circle_prefix = PathBuf::from(env!("CARGO_MANIFEST_DIR"))
        .join("../../input")
        .canonicalize()
        .expect("input dir")
        .join("refine_spc_circle");

    for (name, use_cli_flag) in [("nml_cdf5", false), ("flag_cdf5", true)] {
        let format_line = if use_cli_flag {
            ""
        } else {
            "  NL%mpas_netcdf_format = 'cdf5'\n"
        };
        let nml = format!(
            "&mkgrd\n\
               NL%EXPNME = '{name}'\n\
               NL%base_dir = '{}/'\n\
               NL%mesh_type = 'atmosmesh'\n\
               NL%mode_grid = 'hex'\n\
               NL%mode_file = 'none'\n\
               NL%mode_file_description = 'none'\n\
               NL%NXP = 8\n\
               NL%refine = .TRUE.\n\
               NL%refine_backend = 'certified'\n\
               NL%gridnum_perdegree = 120\n\
               NL%openmp = 1\n\
               NL%landtype_file = 'none'\n\
               NL%mask_domain_global = .TRUE.\n\
               NL%mask_patch_on = .FALSE.\n\
               NL%output_format = 'MPAS'\n\
             {format_line}/\n\
             &mkrefine\n\
               RL%Istransition = .TRUE.\n\
               RL%refine_spc = .TRUE.\n\
               RL%max_iter_spc = 2\n\
               RL%mask_refine_spc_type = 'circle'\n\
               RL%mask_refine_spc_fprefix = '{}'\n\
               RL%refine_cal = .FALSE.\n\
               RL%SpringGlobal_type = 0\n\
               RL%SpringRegional_type = 0\n\
             /\n\
             &certified\n\
               NL%mode = 'reverse_coarsening'\n\
               NL%delivery = 'coupled'\n\
               NL%angle_contract = 'domain_quality_38_to_82_v1'\n\
               NL%maximum_level = 8\n\
               NL%maximum_cells = 50000\n\
               NL%gradation_rings_per_level = 3\n\
               NL%search_budget = 1000\n\
             /\n",
            cases_dir.display(),
            circle_prefix.display()
        );
        let nml_path = root.join(format!("{name}.nml"));
        fs::write(&nml_path, nml).unwrap();

        let mut cmd = Command::new(env!("CARGO_BIN_EXE_earthmesh_cli"));
        cmd.arg(&nml_path).arg("--quiet");
        if use_cli_flag {
            cmd.args(["--mpas-format", "cdf5"]);
        }
        let output = support::output(&mut cmd).expect("run standalone cmrc");
        let stdout = String::from_utf8_lossy(&output.stdout);
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(
            output.status.success(),
            "{name} failed\nstdout:\n{stdout}\nstderr:\n{stderr}"
        );
        let mesh = cases_dir
            .join(name)
            .join("result/standard/MPAS_gridfile_NXP0008_hex/mesh.nc");
        assert!(mesh.is_file(), "expected {} to exist", mesh.display());
        assert_cdf5_magic(&mesh);
        assert_mpas_kite_area_conservation(&mesh);
        assert_mpas_angle_edge_exact(&mesh);
        assert!(!cases_dir
            .join(name)
            .join("result/standard/MPAS_gridfile_NXP0008_hex/mesh.nc4")
            .exists());
    }

    let _ = fs::remove_dir_all(&root);
}

#[test]
fn cli_rejects_invalid_mpas_format_and_non_mpas_project() {
    let root = temp_root("reject");
    let mpas_yaml = root.join("mpas.yaml");
    fs::write(&mpas_yaml, mpas_project("mpas_ok", None).to_yaml().unwrap()).unwrap();

    let bad_fmt = support::output(Command::new(env!("CARGO_BIN_EXE_earthmesh_cli")).args([
        "--project",
        mpas_yaml.to_str().unwrap(),
        "--mpas-format",
        "hdf4",
    ]))
    .expect("run invalid format");
    assert!(!bad_fmt.status.success());
    let stderr = String::from_utf8_lossy(&bad_fmt.stderr);
    assert!(
        stderr.contains("unsupported mpas_netcdf_format"),
        "unexpected stderr:\n{stderr}"
    );

    let mut icon = ProjectConfig::scaffold(
        "icon_non_mpas",
        MeshIntentPreset::Custom,
        DomainConfig::Global,
        ResolutionSpec::Nxp(4),
    );
    icon.target.kind = MeshDomainKind::Atmosphere;
    icon.target.cell = MeshCellKind::Tri;
    icon.target.model_format = ModelFormat::Icon;
    icon.data_layers.clear();
    icon.refinement.enabled = false;
    let icon_yaml = root.join("icon.yaml");
    fs::write(&icon_yaml, icon.to_yaml().unwrap()).unwrap();

    let non_mpas = support::output(Command::new(env!("CARGO_BIN_EXE_earthmesh_cli")).args([
        "--project",
        icon_yaml.to_str().unwrap(),
        "--mpas-format",
        "cdf5",
    ]))
    .expect("run non-mpas project with --mpas-format cdf5");
    assert!(!non_mpas.status.success());
    let stderr = String::from_utf8_lossy(&non_mpas.stderr);
    assert!(
        stderr.contains("--mpas-format requires an MPAS target"),
        "unexpected stderr:\n{stderr}"
    );

    let _ = fs::remove_dir_all(&root);
}
