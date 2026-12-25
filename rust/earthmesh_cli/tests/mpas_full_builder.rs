#[test]
fn mpas_full_builder_composes_geometry_payload_and_writer() {
    let root = std::env::temp_dir().join(format!(
        "earthmesh_cli_mpas_full_builder_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).expect("create temp root");
    let mesh = closed_fixture_mesh();
    let cellwidth = vec![100.0; mesh.w_points.len()];

    let mpas =
        earthmesh_cli::mpas_unstructured_mesh_builders::build_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, 9, 3)
            .expect("build full MPAS mesh payload");

    // The source has two sentinels; the payload keeps one, never a ghost cell.
    assert_eq!(mpas.x_cell.len(), mesh.w_points.len() - 1);
    assert_eq!(mpas.x_vertex.len(), mesh.m_points.len() - 1);
    assert!(mpas.x_edge.len() > 2);
    assert_eq!(mpas.n_edges_on_cell[2], 3);
    assert_eq!(mpas.vertices_on_cell[2].len(), 10);
    assert!(mpas.vertices_on_cell[2][0] >= 1);
    assert!(mpas.cells_on_vertex[2].iter().all(|id| *id >= 0));
    assert!(mpas.area_cell[2] > 0.0);
    assert!(mpas.area_triangle[2] > 0.0);
    assert_eq!(mpas.kite_areas_on_vertex[2].len(), 3);
    assert_eq!(mpas.edges_on_edge[2].len(), 20);
    assert_eq!(mpas.weights_on_edge[2].len(), 20);
    assert!(mpas.nominal_min_dc > 0.0);

    // Every closed cell's accumulated kiteAreasOnVertex (indexed by cellsOnVertex)
    // must match areaCell, and each vertex's kites must sum to areaTriangle.
    let mut kite_sum_by_cell = vec![0.0_f64; mpas.area_cell.len()];
    for v in 1..mpas.cells_on_vertex.len() {
        let tri_sum: f64 = mpas.kite_areas_on_vertex[v].iter().sum();
        let tri_rel = (tri_sum - mpas.area_triangle[v]).abs() / mpas.area_triangle[v].max(1.0e-30);
        assert!(
            tri_rel < 1.0e-9,
            "vertex {v} kite sum {tri_sum} != areaTriangle {} (rel={tri_rel})",
            mpas.area_triangle[v]
        );
        for slot in 0..3 {
            let cell_id = mpas.cells_on_vertex[v][slot];
            if cell_id > 0 {
                // `cells_on_vertex` stores 1-based file ids; payload row 0 is the single placeholder.
                let row = cell_id as usize;
                kite_sum_by_cell[row] += mpas.kite_areas_on_vertex[v][slot];
            }
        }
    }
    for c in 1..mpas.area_cell.len() {
        let rel = (kite_sum_by_cell[c] - mpas.area_cell[c]).abs() / mpas.area_cell[c].max(1.0e-30);
        assert!(
            rel < 1.0e-9,
            "cell {c} kite sum {} != areaCell {} (rel={rel})",
            kite_sum_by_cell[c],
            mpas.area_cell[c]
        );
    }

    let output = root.join("MPASOUT_NXP0009_global.nc4");
    let report =
        earthmesh_cli::write_mpas_mesh_netcdf(&output, &mpas).expect("write full MPAS mesh");
    assert_eq!(report.n_cells, mesh.w_points.len() - 2);
    assert_eq!(report.n_vertices, mesh.m_points.len() - 2);
    assert_eq!(report.output, output);

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn mpas_full_builder_restores_canonical_single_placeholder_payload_shape() {
    let root = std::env::temp_dir().join(format!(
        "earthmesh_cli_mpas_full_canonical_placeholder_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(&root).expect("create temp root");
    let mesh = canonical_single_placeholder_fixture_mesh();
    let cellwidth = vec![100.0; mesh.w_points.len()];

    let mpas =
        earthmesh_cli::mpas_unstructured_mesh_builders::build_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, 9, 3)
            .expect("build MPAS from Canonical single-placeholder mesh");
    assert_eq!(mpas.x_cell.len(), mesh.w_points.len());
    assert_eq!(mpas.x_vertex.len(), mesh.m_points.len());

    let output = root.join("MPASOUT_NXP0009_global.nc4");
    let report =
        earthmesh_cli::write_mpas_mesh_netcdf(&output, &mpas).expect("write full MPAS mesh");
    assert_eq!(report.n_cells, mesh.w_points.len() - 1);
    assert_eq!(report.n_vertices, mesh.m_points.len() - 1);

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn mpas_full_builder_rejects_bad_cellwidth_length() {
    let mesh = closed_fixture_mesh();
    let err =
        earthmesh_cli::mpas_unstructured_mesh_builders::build_mpas_mesh_from_unstructured_one_based(&mesh, &[100.0], 9, 3)
            .expect_err("bad cellwidth rejected");
    assert!(err.to_string().contains("cellwidth length"));
}

fn canonical_single_placeholder_fixture_mesh(
) -> earthmesh_cli::unstructured_mesh_support::UnstructuredMesh {
    let compatibility = closed_fixture_mesh();
    earthmesh_cli::unstructured_mesh_support::UnstructuredMesh {
        m_points: std::iter::once(compatibility.m_points[0])
            .chain(compatibility.m_points[2..].iter().copied())
            .collect(),
        w_points: std::iter::once(compatibility.w_points[0])
            .chain(compatibility.w_points[2..].iter().copied())
            .collect(),
        m_to_w: std::iter::once([1, 1, 1])
            .chain(compatibility.m_to_w[2..].iter().copied())
            .collect(),
        w_to_m: std::iter::once(vec![1])
            .chain(compatibility.w_to_m[2..].iter().cloned())
            .collect(),
        n_w_to_m: std::iter::once(0)
            .chain(compatibility.n_w_to_m[2..].iter().copied())
            .collect(),
    }
}

fn closed_fixture_mesh() -> earthmesh_cli::unstructured_mesh_support::UnstructuredMesh {
    // Regular spherical tetrahedron (all four primal faces strictly non-inverted;
    // each dual vertex sits at the antipode of the opposite cell center).
    const TET_LAT: f64 = 35.264_389_682_754_654;
    earthmesh_cli::unstructured_mesh_support::UnstructuredMesh {
        m_points: vec![
            earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 },
            earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 },
            earthmesh_cli::coordinate_types::LonLatPoint {
                lon: 45.0,
                lat: -TET_LAT,
            },
            earthmesh_cli::coordinate_types::LonLatPoint {
                lon: -45.0,
                lat: TET_LAT,
            },
            earthmesh_cli::coordinate_types::LonLatPoint {
                lon: 135.0,
                lat: TET_LAT,
            },
            earthmesh_cli::coordinate_types::LonLatPoint {
                lon: -135.0,
                lat: -TET_LAT,
            },
        ],
        w_points: vec![
            earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 },
            earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 },
            earthmesh_cli::coordinate_types::LonLatPoint {
                lon: 45.0,
                lat: TET_LAT,
            },
            earthmesh_cli::coordinate_types::LonLatPoint {
                lon: -45.0,
                lat: -TET_LAT,
            },
            earthmesh_cli::coordinate_types::LonLatPoint {
                lon: 135.0,
                lat: -TET_LAT,
            },
            earthmesh_cli::coordinate_types::LonLatPoint {
                lon: -135.0,
                lat: TET_LAT,
            },
        ],
        m_to_w: vec![
            [1, 1, 1],
            [1, 1, 1],
            [2, 3, 4],
            [2, 3, 5],
            [2, 4, 5],
            [3, 4, 5],
        ],
        w_to_m: vec![
            vec![1],
            vec![1],
            vec![2, 3, 4],
            vec![2, 3, 5],
            vec![2, 4, 5],
            vec![3, 4, 5],
        ],
        n_w_to_m: vec![1, 1, 3, 3, 3, 3],
    }
}

#[test]
fn mpas_full_file_pipeline_reads_inputs_and_writes_mesh_plus_graph() {
    let root = std::env::temp_dir().join(format!(
        "earthmesh_cli_mpas_full_pipeline_{}",
        std::process::id()
    ));
    let _ = std::fs::remove_dir_all(&root);
    std::fs::create_dir_all(root.join("result")).expect("create result root");
    let gridfile = root.join("result/gridfile_NXP0009_hex.nc4");
    let cellwidth_file = root.join("result/cellwidth_NXP0009_global.nc4");
    let mesh_output = root.join("result/MPASOUT_NXP0009_global.nc4");
    let graph_output = root.join("result/MPASOUT_NXP0009_global.graph.info");
    let mesh = closed_fixture_mesh();
    earthmesh_cli::unstructured_mesh_io::write_unstructured_mesh_netcdf(&gridfile, &mesh)
        .expect("write gridfile");
    earthmesh_cli::mesh_metric_writers::write_cellwidth_netcdf(
        &cellwidth_file,
        &earthmesh_cli::mesh_metric_writers::CellwidthMesh {
            cell_points: mesh.w_points.clone(),
            cellwidth: vec![100.0; mesh.w_points.len()],
        },
    )
    .expect("write cellwidth");

    let report = earthmesh_cli::gridfile_output_writers::write_mpas_mesh_from_netcdf_inputs(
        &gridfile,
        &cellwidth_file,
        &mesh_output,
        &graph_output,
        9,
        3,
    )
    .expect("write full MPAS from file inputs");

    assert_eq!(report.mesh.output, mesh_output);
    assert_eq!(report.graph_info.output, graph_output);
    assert!(report.graph_info.n_cells_written > 0);
    assert!(std::fs::read_to_string(&report.graph_info.output)
        .expect("read graph")
        .starts_with("         "));

    let _ = std::fs::remove_dir_all(&root);
}

#[test]
fn mpas_full_builder_nominal_min_dc_uses_canonical_integer_nxp_division() {
    let mesh = closed_fixture_mesh();
    let cellwidth = vec![100.0; mesh.w_points.len()];

    let mpas =
        earthmesh_cli::mpas_unstructured_mesh_builders::build_mpas_mesh_from_unstructured_one_based(&mesh, &cellwidth, 112, 4)
            .expect("build MPAS with non-divisible NXP");

    let expected =
        (7680 / 112 / 2_usize.pow(3)) as f64 / earthmesh_core::EARTH_RADIUS_METERS * 1000.0;
    assert_eq!(mpas.nominal_min_dc, expected);
}

#[test]
fn mpas_full_builder_nominal_min_dc_uses_float_fallback_for_sub_km_subdivisions() {
    let mesh = closed_fixture_mesh();
    let cellwidth = vec![1.0; mesh.w_points.len()];

    for (nxp, step) in [(1024, 4), (512, 5), (2048, 4)] {
        let mpas =
            earthmesh_cli::mpas_unstructured_mesh_builders::build_mpas_mesh_from_unstructured_one_based(
                &mesh, &cellwidth, nxp, step,
            )
            .expect("build MPAS for sub-km subdivision");

        let expected = (7680.0 / (nxp as f64 * 2.0_f64.powi((step - 1) as i32)))
            / earthmesh_core::EARTH_RADIUS_METERS
            * 1000.0;
        assert!(mpas.nominal_min_dc.is_finite() && mpas.nominal_min_dc > 0.0);
        assert_eq!(mpas.nominal_min_dc, expected);
    }
}
