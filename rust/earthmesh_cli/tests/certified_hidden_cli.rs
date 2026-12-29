#[path = "support/triangles.rs"]
mod triangles;

use std::{
    collections::{BTreeMap, BTreeSet},
    fs,
    path::PathBuf,
};

fn temp_root(name: &str) -> PathBuf {
    let path = std::env::temp_dir().join(format!("earthmesh_cmrc_{name}_{}", std::process::id()));
    let _ = fs::remove_dir_all(&path);
    fs::create_dir_all(&path).unwrap();
    path
}

fn namelist(root: &std::path::Path, case: &str, n: usize, maximum_cells: usize) -> String {
    format!(
        "&mkgrd\n  NL%EXPNME='{case}'\n  NL%base_dir='{}/'\n  NL%NXP={n}\n  \
         NL%mesh_type='earthmesh'\n  NL%mode_grid='hex'\n  NL%output_format='CoLM'\n  \
         NL%mode_file='none'\n  NL%mode_file_description='none'\n  NL%refine=.true.\n  \
         NL%refine_backend='certified'\n  NL%mask_domain_global=.true.\n  \
         NL%landtype_file='none'\n/\n\
         &certified\n  NL%mode='safe_mother_only'\n  NL%delivery='coupled'\n  \
         NL%maximum_level=2\n  NL%maximum_cells={maximum_cells}\n  \
         NL%gradation_rings_per_level=3\n  NL%search_budget=100\n/\n",
        root.display()
    )
}

fn write_landtype(path: &std::path::Path) {
    let mut file = earthmesh_cli::create_netcdf_quiet(path).unwrap();
    file.add_dimension("longitude", 360).unwrap();
    file.add_dimension("latitude", 180).unwrap();
    let mut values = (0..360 * 180)
        .map(|index| if index % 2 == 0 { 1_i8 } else { 2_i8 })
        .collect::<Vec<_>>();
    values[0] = 3;
    file.add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap()
        .put_values(&values, (.., ..))
        .unwrap();
}

fn write_land_and_ocean(path: &std::path::Path) {
    let mut file = earthmesh_cli::create_netcdf_quiet(path).unwrap();
    file.add_dimension("longitude", 360).unwrap();
    file.add_dimension("latitude", 180).unwrap();
    let values = (0..360 * 180)
        .map(|index| if index % 2 == 0 { 0_i8 } else { 1_i8 })
        .collect::<Vec<_>>();
    file.add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap()
        .put_values(&values, (.., ..))
        .unwrap();
}

fn write_all_ocean(path: &std::path::Path) {
    let mut file = earthmesh_cli::create_netcdf_quiet(path).unwrap();
    file.add_dimension("longitude", 360).unwrap();
    file.add_dimension("latitude", 180).unwrap();
    let values = vec![0_i8; 360 * 180];
    file.add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap()
        .put_values(&values, (.., ..))
        .unwrap();
}

fn write_close_domain(path: &std::path::Path) {
    fs::write(
        path,
        "close_num = 4\nclose_refine = 0\n100.0 0.0\n160.0 0.0\n160.0 50.0\n100.0 50.0\n",
    )
    .unwrap();
}

fn has_two_placeholders(points: &[earthmesh_cli::coordinate_types::LonLatPoint]) -> bool {
    points.len() > 1
        && points[0].lon == 0.0
        && points[0].lat == 0.0
        && points[1].lon == 0.0
        && points[1].lat == 0.0
}

fn row_for_canonical_id(canonical_id: i64, rows: usize, two_placeholders: bool) -> Option<usize> {
    if canonical_id <= 0 {
        return None;
    }
    let row = if two_placeholders {
        canonical_id as usize
    } else {
        canonical_id as usize - 1
    };
    (row < rows).then_some(row)
}

fn assert_regional_triangles_are_whole_global_subset(
    regional: &earthmesh_cli::unstructured_mesh_support::UnstructuredMesh,
    lineages: &earthmesh_cli::unstructured_mesh_support::MethodCGridfileLineages,
    global: &earthmesh_cli::unstructured_mesh_support::UnstructuredMesh,
) {
    let global_m_two = has_two_placeholders(&global.m_points);
    let global_w_two = has_two_placeholders(&global.w_points);
    let regional_w_two = has_two_placeholders(&regional.w_points);
    let first_m = if has_two_placeholders(&regional.m_points) {
        2
    } else {
        1
    };
    assert_eq!(lineages.m.len(), regional.m_points.len());
    assert_eq!(lineages.w.len(), regional.w_points.len());
    let mut checked = 0usize;
    for (m_row, triangle) in regional.m_to_w.iter().enumerate().skip(first_m) {
        let source_m_id = lineages.m[m_row];
        assert!(
            source_m_id >= 2,
            "physical triangle {m_row} lost its lineage"
        );
        let global_m_row = row_for_canonical_id(source_m_id, global.m_points.len(), global_m_two)
            .expect("every physical triangle has a valid global source");
        let source_triangle = global.m_to_w[global_m_row];
        let mapped_vertices = triangle.map(|w_id| {
            let row = row_for_canonical_id(w_id as i64, regional.w_points.len(), regional_w_two)
                .expect("regional vertex row");
            assert!(
                lineages.w[row] >= 2,
                "physical vertex {row} lost its lineage"
            );
            i32::try_from(lineages.w[row]).expect("global vertex ID fits canonical format")
        });
        assert_eq!(mapped_vertices, source_triangle);
        assert_eq!(regional.m_points[m_row], global.m_points[global_m_row]);
        for (&regional_w_id, &global_w_id) in triangle.iter().zip(source_triangle.iter()) {
            let regional_w_row = row_for_canonical_id(
                regional_w_id as i64,
                regional.w_points.len(),
                regional_w_two,
            )
            .expect("regional W row");
            let global_w_row =
                row_for_canonical_id(global_w_id as i64, global.w_points.len(), global_w_two)
                    .expect("global W row");
            assert_eq!(
                regional.w_points[regional_w_row],
                global.w_points[global_w_row]
            );
        }
        checked += 1;
    }
    assert!(checked > 0);
    assert_eq!(checked, regional.m_to_w.len() - first_m);
}

const CMRC_REGIONAL_SUPPORT_ERROR: &str = "CMRC regional publication supports {earthmesh,atmos,atmosmesh,landmesh}/{hex,tri} with bbox, circle or close regions, or oceanmesh/tri with a single bbox, circle or close region only";

fn regional_land_namelist(
    root: &std::path::Path,
    case: &str,
    landtype: &std::path::Path,
    mode_grid: &str,
    domain_kind: &str,
    domain_source: &str,
) -> String {
    namelist(root, case, 6, 1_000)
        .replace("NL%mesh_type='earthmesh'", "NL%mesh_type='landmesh'")
        .replace(
            "NL%mode_grid='hex'",
            &format!("NL%mode_grid='{mode_grid}'"),
        )
        .replace(
            "NL%landtype_file='none'",
            &format!("NL%landtype_file='{}'", landtype.display()),
        )
        .replace(
            "NL%mask_domain_global=.true.",
            &format!(
                "NL%mask_domain_global=.false.\n  NL%mask_domain_type='{domain_kind}'\n  NL%mask_domain_fprefix='{domain_source}'"
            ),
        )
}

fn regional_unmasked_namelist(
    root: &std::path::Path,
    case: &str,
    mesh_type: &str,
    mode_grid: &str,
    output_format: &str,
    domain_kind: &str,
    domain_source: &str,
) -> String {
    namelist(root, case, 6, 1_000)
        .replace(
            "NL%mesh_type='earthmesh'",
            &format!("NL%mesh_type='{mesh_type}'"),
        )
        .replace(
            "NL%mode_grid='hex'",
            &format!("NL%mode_grid='{mode_grid}'"),
        )
        .replace(
            "NL%output_format='CoLM'",
            &format!("NL%output_format='{output_format}'"),
        )
        .replace(
            "NL%delivery='coupled'",
            if mode_grid == "tri" {
                "NL%delivery='tri'"
            } else {
                "NL%delivery='hex'"
            },
        )
        .replace(
            "NL%mask_domain_global=.true.",
            &format!(
                "NL%mask_domain_global=.false.\n  NL%mask_domain_type='{domain_kind}'\n  NL%mask_domain_fprefix='{domain_source}'"
            ),
        )
}

fn regional_any_namelist(
    root: &std::path::Path,
    case: &str,
    landtype: Option<&std::path::Path>,
    mesh_type: &str,
    mode_grid: &str,
    domain_file: &std::path::Path,
) -> String {
    let text = if let Some(landtype) = landtype {
        regional_land_namelist(
            root,
            case,
            landtype,
            mode_grid,
            "bbox",
            &domain_file.display().to_string(),
        )
    } else {
        regional_unmasked_namelist(
            root,
            case,
            mesh_type,
            mode_grid,
            "CoLM",
            "bbox",
            &domain_file.display().to_string(),
        )
    };
    text.replace(
        "NL%mesh_type='landmesh'",
        &format!("NL%mesh_type='{mesh_type}'"),
    )
}

fn write_bbox_domain(path: &std::path::Path, boxes: &[(f64, f64, f64, f64)]) {
    let mut contents = format!("bbox_num = {}\nbbox_refine = 0\n", boxes.len());
    for &(west, east, south, north) in boxes {
        contents.push_str(&format!("{west} {east} {north} {south}\n"));
    }
    fs::write(path, contents).unwrap();
}

fn snapshot_result_dir(result_dir: &std::path::Path) -> Vec<(PathBuf, Vec<u8>)> {
    fs::read_dir(result_dir)
        .unwrap()
        .map(|entry| {
            let path = entry.unwrap().path();
            let bytes = fs::read(&path).unwrap();
            (path, bytes)
        })
        .collect()
}

fn assert_snapshot_unchanged(snapshot: &[(PathBuf, Vec<u8>)]) {
    for (path, bytes) in snapshot {
        assert_eq!(
            fs::read(path).unwrap(),
            *bytes,
            "changed {}",
            path.display()
        );
    }
    if let Some((first, _)) = snapshot.first() {
        assert_eq!(
            fs::read_dir(first.parent().unwrap()).unwrap().count(),
            snapshot.len()
        );
    }
}

/// The parent a regional delivery's lineage names: the built region, never
/// a sphere assembled around it (guide 11.116).
fn parent_mesh(
    run: &earthmesh_cli::mkgrd_run_types::RefinePipelineRunReport,
) -> earthmesh_cli::unstructured_mesh_support::UnstructuredMesh {
    earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(
        run.refinement_parent_gridfile(),
    )
    .unwrap()
}

/// A regional parent is the built region's final mesh: one piece, open at
/// the frame's far edge. Returns its cell count.
fn assert_parent_gridfile_is_the_built_region(
    parent_path: &std::path::Path,
    expected_lbx_points: usize,
    mode_grid: &str,
) -> usize {
    assert!(parent_path
        .file_name()
        .unwrap()
        .to_string_lossy()
        .ends_with("_regional_parent.nc4"));
    let parent_points =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(parent_path).unwrap();
    assert_eq!(expected_lbx_points, parent_points.w_lon.len());
    let parent_input = if mode_grid == "hex" {
        earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile_hex_native(&parent_points)
            .unwrap()
    } else {
        earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile(&parent_points).unwrap()
    };
    assert!(earthmesh_quality::topology::boundary_topology(&parent_input).edge_count > 0);
    assert_eq!(
        earthmesh_quality::topology::connected_component_count(&parent_input),
        1
    );
    parent_input.cells.len()
}

fn inline_value(source: &str, key: &str) -> f64 {
    source
        .split(':')
        .next_back()
        .unwrap()
        .split(',')
        .find_map(|field| {
            let (name, value) = field.split_once('=')?;
            (name == key).then(|| value.parse::<f64>().unwrap())
        })
        .unwrap_or_else(|| panic!("missing {key} in {source}"))
}

fn normalize_lon_degrees(lon: f64) -> f64 {
    ((lon + 180.0).rem_euclid(360.0)) - 180.0
}

fn assert_point_in_inline_domain(lon: f64, lat: f64, domain_kind: &str, domain_source: &str) {
    let inside = match domain_kind {
        "bbox" => {
            let west = inline_value(domain_source, "w");
            let east = inline_value(domain_source, "e");
            let south = inline_value(domain_source, "s");
            let north = inline_value(domain_source, "n");
            let (south, north) = (south.min(north), south.max(north));
            let full_longitude = (east - west).abs() >= 360.0 - 1.0e-12;
            let west = normalize_lon_degrees(west);
            let east = normalize_lon_degrees(east);
            let lon = normalize_lon_degrees(lon);
            let in_lon = if full_longitude {
                true
            } else if west <= east {
                lon >= west && lon <= east
            } else {
                lon >= west || lon <= east
            };
            lat >= south && lat <= north && in_lon
        }
        "circle" => {
            let center_lon = inline_value(domain_source, "lon");
            let center_lat = inline_value(domain_source, "lat");
            let radius_km = inline_value(domain_source, "radius_km");
            let (la1, la2) = (center_lat.to_radians(), lat.to_radians());
            let dlat = (lat - center_lat).to_radians();
            let dlon =
                (normalize_lon_degrees(lon) - normalize_lon_degrees(center_lon)).to_radians();
            let a = (dlat / 2.0).sin().powi(2) + la1.cos() * la2.cos() * (dlon / 2.0).sin().powi(2);
            let distance_km = 2.0 * 6371.0 * a.sqrt().asin();
            distance_km <= radius_km + 1.0e-9
        }
        "close" => {
            let values = fs::read_to_string(domain_source)
                .unwrap()
                .lines()
                .filter_map(|line| {
                    let parts = line
                        .split_whitespace()
                        .filter_map(|part| part.parse::<f64>().ok())
                        .collect::<Vec<_>>();
                    if parts.len() == 2 {
                        Some((parts[0], parts[1]))
                    } else {
                        None
                    }
                })
                .collect::<Vec<_>>();
            let (west, east) = values
                .iter()
                .map(|(lon, _)| *lon)
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), lon| {
                    (min.min(lon), max.max(lon))
                });
            let (south, north) = values
                .iter()
                .map(|(_, lat)| *lat)
                .fold((f64::INFINITY, f64::NEG_INFINITY), |(min, max), lat| {
                    (min.min(lat), max.max(lat))
                });
            lon >= west && lon <= east && lat >= south && lat <= north + 5.0
        }
        other => panic!("unsupported inline domain kind {other}"),
    };
    assert!(
        inside,
        "published point ({lon}, {lat}) outside {domain_source}"
    );
}

fn same_cycle_i64(left: &[i64], right: &[i64]) -> bool {
    left.len() == right.len()
        && !left.is_empty()
        && (0..right.len()).any(|offset| {
            left.iter()
                .enumerate()
                .all(|(index, value)| *value == right[(index + offset) % right.len()])
        })
}

fn assert_regional_hex_cells_are_whole_global_subset(
    regional: &earthmesh_cli::unstructured_mesh_support::UnstructuredMesh,
    lineages: &earthmesh_cli::unstructured_mesh_support::MethodCGridfileLineages,
    global: &earthmesh_cli::unstructured_mesh_support::UnstructuredMesh,
) {
    let global_m_two = has_two_placeholders(&global.m_points);
    let global_w_two = has_two_placeholders(&global.w_points);
    let regional_m_two = has_two_placeholders(&regional.m_points);
    let first_w = if has_two_placeholders(&regional.w_points) {
        2
    } else {
        1
    };
    assert_eq!(lineages.m.len(), regional.m_points.len());
    assert_eq!(lineages.w.len(), regional.w_points.len());
    let mut checked = 0usize;
    for (w_row, corners) in regional.w_to_m.iter().enumerate().skip(first_w) {
        let n = usize::try_from(regional.n_w_to_m[w_row]).unwrap();
        if n == 0 {
            continue;
        }
        let source_w_id = lineages.w[w_row];
        assert!(source_w_id >= 2, "physical hex {w_row} lost its lineage");
        let global_w_row = row_for_canonical_id(source_w_id, global.w_points.len(), global_w_two)
            .expect("every physical hex has a valid global source");
        assert_eq!(regional.w_points[w_row], global.w_points[global_w_row]);
        let mapped_corners = corners
            .iter()
            .take(n)
            .map(|&m_id| {
                let row =
                    row_for_canonical_id(m_id as i64, regional.m_points.len(), regional_m_two)
                        .expect("regional M row");
                assert!(
                    lineages.m[row] >= 2,
                    "physical corner {row} lost its lineage"
                );
                lineages.m[row]
            })
            .collect::<Vec<_>>();
        let source_corners = global.w_to_m[global_w_row]
            .iter()
            .take(usize::try_from(global.n_w_to_m[global_w_row]).unwrap())
            .map(|&m_id| {
                row_for_canonical_id(m_id as i64, global.m_points.len(), global_m_two)
                    .expect("global M row");
                i64::from(m_id)
            })
            .collect::<Vec<_>>();
        assert!(
            same_cycle_i64(&mapped_corners, &source_corners),
            "regional hex {w_row} corners {mapped_corners:?} are not a cyclic copy of global {source_corners:?}"
        );
        checked += 1;
    }
    assert!(checked > 0);
}

/// The published cells by where they are -- the W site of a HEX cell, the
/// circumcentre of a triangle: each regional run's parent numbers its own
/// rows (guide 11.116), so cells cut from different runs compare by place.
fn published_cell_positions(gridfile: &std::path::Path, mode_grid: &str) -> BTreeSet<(u64, u64)> {
    let grid = earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(gridfile).unwrap();
    let lineages =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_cell_lineages(gridfile).unwrap();
    let (lon, lat, ids) = if mode_grid == "tri" {
        (&grid.m_lon, &grid.m_lat, &lineages.m)
    } else {
        (&grid.w_lon, &grid.w_lat, &lineages.w)
    };
    lon.iter()
        .zip(lat)
        .zip(ids)
        .filter(|(_, &id)| id >= 2)
        .map(|((lon, lat), _)| (lon.to_bits(), lat.to_bits()))
        .collect()
}

fn assert_published_centers_inside_domain(
    gridfile: &std::path::Path,
    mode_grid: &str,
    domain_kind: &str,
    domain_source: &str,
) {
    let grid = earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(gridfile).unwrap();
    let mut checked = 0usize;
    if mode_grid == "hex" {
        for ((&lon, &lat), &count) in grid.w_lon.iter().zip(&grid.w_lat).zip(&grid.n_w) {
            if count >= 3 {
                assert_point_in_inline_domain(lon, lat, domain_kind, domain_source);
                checked += 1;
            }
        }
    } else {
        let lineages =
            earthmesh_cli::grid_quality_pipeline::read_gridfile_cell_lineages(gridfile).unwrap();
        for ((&lon, &lat), &source_m) in grid.m_lon.iter().zip(&grid.m_lat).zip(&lineages.m) {
            if source_m >= 2 {
                assert_point_in_inline_domain(lon, lat, domain_kind, domain_source);
                checked += 1;
            }
        }
        let input =
            earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile(&grid).unwrap();
        for cell in &input.cells {
            for &vertex in &cell.vertices {
                let point = input.vertices[vertex];
                assert_point_in_inline_domain(point.x, point.y, domain_kind, domain_source);
            }
        }
    }
    assert!(
        checked > 0,
        "{gridfile:?} contains no physical {mode_grid} centers"
    );
}

fn landtype_namelist(root: &std::path::Path, case: &str, landtype: &std::path::Path) -> String {
    format!(
        "&mkgrd\n  NL%EXPNME='{case}'\n  NL%base_dir='{}/'\n  NL%NXP=3\n  \
         NL%mesh_type='landmesh'\n  NL%mode_grid='hex'\n  NL%output_format='CoLM'\n  \
         NL%mode_file='none'\n  NL%mode_file_description='none'\n  NL%refine=.true.\n  \
         NL%refine_backend='certified'\n  NL%mask_domain_global=.true.\n  \
         NL%landtype_file='{}'\n/\n\
         &mkrefine\n  RL%Istransition=.true.\n  RL%SpringGlobal_type=0\n  \
         RL%SpringRegional_type=0\n  RL%refine_spc=.false.\n  RL%refine_cal=.true.\n  \
         RL%max_iter_cal=1\n  RL%mask_refine_cal_type='bbox'\n  \
         RL%mask_refine_cal_fprefix='none'\n  RL%refine_num_landtypes=.true.\n  \
         RL%th_num_landtypes=1\n/\n\
         &certified\n  NL%mode='safe_mother_only'\n  NL%delivery='coupled'\n  \
         NL%maximum_level=1\n  NL%maximum_cells=1000\n  \
         NL%gradation_rings_per_level=3\n  NL%search_budget=100\n/\n",
        root.display(),
        landtype.display()
    )
}

fn specified_circle_namelist(
    root: &std::path::Path,
    case: &str,
    prefix: &std::path::Path,
) -> String {
    format!(
        "&mkgrd\n  NL%EXPNME='{case}'\n  NL%base_dir='{}/'\n  NL%NXP=3\n  \
         NL%mesh_type='earthmesh'\n  NL%mode_grid='hex'\n  NL%output_format='CoLM'\n  \
         NL%mode_file='none'\n  NL%mode_file_description='none'\n  NL%refine=.true.\n  \
         NL%refine_backend='certified'\n  NL%mask_domain_global=.true.\n  \
         NL%landtype_file='none'\n/\n\
         &mkrefine\n  RL%Istransition=.true.\n  RL%SpringGlobal_type=0\n  \
         RL%SpringRegional_type=0\n  RL%refine_spc=.true.\n  RL%refine_cal=.false.\n  \
         RL%max_iter_spc=1\n  RL%mask_refine_spc_type='circle'\n  \
         RL%mask_refine_spc_fprefix='{}'\n/\n\
         &certified\n  NL%mode='safe_mother_only'\n  NL%delivery='coupled'\n  \
         NL%maximum_level=1\n  NL%maximum_cells=1000\n  \
         NL%gradation_rings_per_level=3\n  NL%search_budget=100\n/\n",
        root.display(),
        prefix.display()
    )
}

fn read_f64(file: &netcdf::File, name: &str) -> Vec<f64> {
    file.variable(name)
        .unwrap_or_else(|| panic!("missing variable {name}"))
        .get_values::<f64, _>(..)
        .unwrap_or_else(|err| panic!("read {name}: {err}"))
}

fn assert_mpas_unit_sphere(path: &std::path::Path) {
    let file = netcdf::open(path).expect("open MPAS mesh");
    let radius: f64 = file
        .attribute("sphere_radius")
        .expect("sphere_radius")
        .value()
        .expect("read sphere_radius")
        .try_into()
        .expect("f64 attr");
    assert_eq!(radius, 1.0);
    assert!(read_f64(&file, "xCell")
        .iter()
        .all(|value| value.abs() <= 1.0 + 1.0e-12));
}

fn assert_graph_header_matches_mesh(graph: &std::path::Path, mesh: &std::path::Path) {
    let file = netcdf::open(mesh).expect("open MPAS mesh");
    let n_cells = file.dimension("nCells").expect("nCells").len();
    let cells_on_edge = file
        .variable("cellsOnEdge")
        .expect("cellsOnEdge")
        .get_values::<i32, _>(..)
        .expect("read cellsOnEdge");
    let interior_edges = cells_on_edge
        .as_chunks::<2>()
        .0
        .iter()
        .filter(|edge| edge[0] > 0 && edge[1] > 0)
        .count();
    let graph_text = fs::read_to_string(graph).expect("read graph.info");
    let header = graph_text.lines().next().expect("graph header");
    let values = header
        .split_whitespace()
        .map(|value| value.parse::<usize>().expect("graph header usize"))
        .collect::<Vec<_>>();
    assert_eq!(values, vec![n_cells, interior_edges]);
}

fn artifact_bytes(paths: &[&std::path::Path]) -> BTreeMap<PathBuf, Vec<u8>> {
    paths
        .iter()
        .map(|path| {
            (
                (*path).to_path_buf(),
                fs::read(path).expect("read artifact"),
            )
        })
        .collect()
}

fn assert_artifacts_unchanged(before: &BTreeMap<PathBuf, Vec<u8>>) {
    for (path, bytes) in before {
        assert_eq!(
            &fs::read(path).expect("read restored artifact"),
            bytes,
            "{path:?}"
        );
    }
}

fn assert_no_cmrc_temporaries(result: &std::path::Path) {
    for entry in fs::read_dir(result).expect("read result dir") {
        let name = entry
            .expect("entry")
            .file_name()
            .to_string_lossy()
            .to_string();
        assert!(
            !name.contains("cmrc-tmp") && !name.contains("cmrc-backup"),
            "left temporary artifact {name}"
        );
    }
}

#[test]
fn safe_mother_publishes_only_after_all_hard_gates_pass() {
    let root = temp_root("success");
    let case = "certified_success";
    let path = root.join("cmrc.nml");
    fs::write(&path, namelist(&root, case, 3, 1_000)).unwrap();

    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let certified = run.certified_run.as_ref().expect("CMRC record");
    assert!(run.gridinit.is_none());
    // The realized sizes are measured by the shared tail, as for every backend.
    assert!(
        run.finest_cell_km > 0.0 && run.coarsest_cell_km >= run.finest_cell_km,
        "finest={} coarsest={}",
        run.finest_cell_km,
        run.coarsest_cell_km
    );
    assert_eq!(certified.mother_subdivision, 3);
    assert_eq!(certified.mother_cells, 180);
    assert_eq!(certified.physical_residuals, 0);
    assert_eq!(certified.balance_residuals, 0);
    assert_eq!(certified.topology_errors, 0);
    assert_eq!(certified.dual_errors, 0);
    assert_eq!(certified.remap_closure_errors, 0);
    assert!(run.output.output.exists());
    assert!(certified.remap.as_ref().is_some_and(|path| path.exists()));
    assert!(certified.pre_export_remap.is_none());
    assert!(certified.certificate.exists());
    assert!(certified.manifest.exists());
    assert!(certified.resources.exists());
    assert!(certified.ready_marker.exists());
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.resources).unwrap()).unwrap();
    assert_eq!(
        resources["requirement_layers"]["policy"],
        "effective_raster_remains_hard"
    );
    assert_eq!(
        resources["requirement_layers"]["raw_source_raster"]["histogram"],
        serde_json::json!({"0": 8})
    );
    assert!(resources["requirement_layers"]["threshold_sources"].is_null());
    assert_eq!(
        resources["requirement_layers"]["graph_scheduling_target"]["status"],
        "not_applied"
    );
    assert_eq!(resources["remap_rows"], 92);
    assert_eq!(resources["remap_entries"], 92);
    assert!(resources["artifact_bytes"]["gridfile"].as_u64().unwrap() > 0);
    assert!(resources["peak_memory_bytes"].is_null());
    assert_eq!(
        fs::read_to_string(&certified.ready_marker).unwrap(),
        "certified_adaptive\n"
    );
}

#[test]
fn certified_atmos_mpas_safe_mother_leaves_the_model_files_to_the_shared_writer() {
    let root = temp_root("atmos_mpas_safe");
    let case = "atmos_mpas_safe";
    let path = root.join("cmrc.nml");
    let contents = namelist(&root, case, 3, 1_000)
        .replace("NL%mesh_type='earthmesh'", "NL%mesh_type='atmosmesh'")
        .replace("NL%output_format='CoLM'", "NL%output_format='MPAS'")
        .replace("NL%delivery='coupled'", "NL%delivery='hex'");
    fs::write(&path, contents).unwrap();

    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let certified = run.certified_run.unwrap();
    let result = root.join(case).join("result");
    // CMRC publishes the gridfile with its MPAS widths; the MPAS files are
    // written from it by the shared delivery, as for every backend.
    assert!(!result.join("MPASOUT_NXP0003_global.nc4").exists());
    let manifest: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.manifest).unwrap()).unwrap();
    assert!(manifest.get("mpas").is_none(), "{manifest}");
    let context =
        earthmesh_cli::mpas_gridfile_context::read_mpas_gridfile_context(&run.output.output)
            .unwrap()
            .expect("CMRC gridfile carries its MPAS widths");
    assert_eq!(context.source, "cmrc_delivered_w_levels");
    let (mpas, graph) = earthmesh_cli::mpas_gridfile_writers::write_mpas_from_final_gridfile(
        &run.output.output,
        root.join("mpas"),
        earthmesh_project::ModelFormat::Mpas,
    )
    .unwrap();
    let graph = graph.expect("full MPAS writes graph.info");
    assert_mpas_unit_sphere(&mpas);
    assert_graph_header_matches_mesh(&graph, &mpas);
    let file = netcdf::open(&mpas).expect("open MPAS mesh");
    let density = read_f64(&file, "meshDensity");
    assert_eq!(density.len(), file.dimension("nCells").unwrap().len());
    assert!(density.iter().all(|value| *value == 1.0));
}

#[test]
fn certified_atmos_mpas_adaptive_density_uses_delivered_refinement_levels() {
    let root = temp_root("atmos_mpas_adaptive");
    let sources = root.join("sources");
    fs::create_dir_all(&sources).unwrap();
    let prefix = sources.join("hotspot");
    earthmesh_cli::circle_close_mask_io::write_circle_mask_netcdf(
        sources.join("hotspot_001.nc4"),
        &earthmesh_cli::circle_close_mask_io::CircleMask {
            refine_degree: 1,
            points: vec![earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 }],
            radius_km: vec![800.0],
        },
    )
    .unwrap();
    let path = root.join("cmrc.nml");
    let namelist = specified_circle_namelist(&root, "atmos_mpas_adaptive", &prefix)
        .replace("NL%mesh_type='earthmesh'", "NL%mesh_type='atmosmesh'")
        .replace("NL%output_format='CoLM'", "NL%output_format='MPAS'")
        .replace("safe_mother_only", "reverse_coarsening")
        .replace("NL%delivery='coupled'", "NL%delivery='hex'")
        .replace(
            "NL%delivery='hex'",
            "NL%delivery='hex'\n  NL%angle_contract='domain_quality_38_to_82_v1'",
        )
        .replace("NL%search_budget=100", "NL%search_budget=4000");
    fs::write(&path, namelist).unwrap();

    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let certified = run.certified_run.unwrap();
    assert!(certified.fulfillment.mixed_levels_delivered);
    // The MPAS mesh comes from the shared writer, from CMRC's gridfile.
    let (mpas, _) = earthmesh_cli::mpas_gridfile_writers::write_mpas_from_final_gridfile(
        &run.output.output,
        root.join("mpas"),
        earthmesh_project::ModelFormat::Mpas,
    )
    .unwrap();
    let file = netcdf::open(&mpas).expect("open MPAS mesh");
    let density = read_f64(&file, "meshDensity");
    assert!(density
        .iter()
        .all(|value| value.is_finite() && *value > 0.0));
    assert!(density.iter().any(|value| (*value - 1.0).abs() < 1.0e-12));
    assert!(density
        .iter()
        .any(|value| (*value - 0.0625).abs() < 1.0e-12));
    assert!(
        density
            .iter()
            .any(|value| (*value - density[0]).abs() > 1.0e-12),
        "adaptive CMRC MPAS must not synthesize all-one meshDensity"
    );
    let native = netcdf::open(&run.output.output).unwrap();
    let widths = read_f64(&native, "earthmesh_w_cellwidth_km");
    assert_eq!(widths.len(), native.dimension("lbx_points").unwrap().len());
    let gridfile =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(&run.output.output)
            .unwrap();
    let context =
        earthmesh_cli::mpas_gridfile_context::read_mpas_gridfile_context(&run.output.output)
            .unwrap()
            .unwrap();
    let physical =
        earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile_hex_native(&gridfile)
            .unwrap();
    let orientation = earthmesh_quality::topology::MeshTopologyValidator::new(&physical)
        .validate_shared_edge_orientation();
    assert!(
        orientation.is_empty(),
        "native CMRC must preserve certified cyclic fans: {orientation:?}"
    );
    assert_eq!((context.base_nxp, context.step), (3, 2));
    assert_eq!(context.source, "cmrc_delivered_w_levels");
    assert_eq!(context.cellwidth_km, widths);
    for (&width, &level) in widths.iter().zip(&gridfile.w_refine_level) {
        assert_eq!(width, (7680.0 / 3.0) / 2_f64.powi(level));
    }
    let native_mesh =
        earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(&run.output.output)
            .unwrap();
    let rebuilt = earthmesh_cli::mpas_unstructured_mesh_builders::build_mpas_mesh_from_unstructured_one_based(
        &native_mesh, &context.cellwidth_km, context.base_nxp, context.step,
    ).unwrap();
    assert_eq!(
        &rebuilt.mesh_density[rebuilt.mesh_density.len() - density.len()..],
        density
    );
    assert_eq!(
        rebuilt.nominal_min_dc,
        (7680 / 3 / 2) as f64 / earthmesh_core::EARTH_RADIUS_METERS * 1000.0
    );
    assert_eq!(context.density_reference_width_km, 1280.0);
    assert_eq!(
        read_f64(&file, "nominalMinDc"),
        vec![rebuilt.nominal_min_dc]
    );
    let placeholder_rows = gridfile.w_refine_level.len() - density.len();
    assert!(placeholder_rows <= 2);
    for (level, actual) in gridfile.w_refine_level[placeholder_rows..]
        .iter()
        .zip(density)
    {
        let expected = 0.0625_f64.powi(1 - level);
        assert!(
            (actual - expected).abs() < 1.0e-12,
            "level {level} density {actual} expected {expected}"
        );
    }
}

#[test]
fn certified_publication_failure_restores_prior_complete_bundle() {
    let root = temp_root("atmos_mpas_rollback");
    let case = "atmos_mpas_rollback";
    let path = root.join("cmrc.nml");
    let contents = namelist(&root, case, 3, 1_000)
        .replace("NL%mesh_type='earthmesh'", "NL%mesh_type='atmosmesh'")
        .replace("NL%output_format='CoLM'", "NL%output_format='MPAS'")
        .replace("NL%delivery='coupled'", "NL%delivery='hex'");
    fs::write(&path, contents).unwrap();

    let first = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect("initial complete CMRC bundle");
    let certified = first.certified_run.unwrap();
    let result = root.join(case).join("result");
    let grid = first.output.output;
    let remap = certified
        .remap
        .clone()
        .expect("a global CMRC run publishes its remap");
    let ready = certified.ready_marker;
    let before = artifact_bytes(&[
        grid.as_path(),
        certified.certificate.as_path(),
        certified.manifest.as_path(),
        certified.resources.as_path(),
        ready.as_path(),
    ]);

    fs::remove_file(&remap).unwrap();
    fs::create_dir(&remap).unwrap();
    let error = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect_err("directory at the remap path must make publication fail");
    assert!(error
        .to_string()
        .contains("CMRC atomic artifact publication failed"));
    fs::remove_dir(&remap).unwrap();
    assert_artifacts_unchanged(&before);
    assert_no_cmrc_temporaries(&result);
}

#[test]
fn budget_failure_leaves_no_formal_gridfile_or_ready_marker() {
    let root = temp_root("budget_failure");
    let case = "certified_budget_failure";
    let path = root.join("cmrc.nml");
    fs::write(&path, namelist(&root, case, 3, 10)).unwrap();

    let error = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect_err("budget must fail closed");
    assert!(error.to_string().contains("CellBudgetInsufficient"));
    let result = root.join(case).join("result");
    assert!(!result.join("gridfile_NXP0003_hex.nc4").exists());
    assert!(!result.join("certified_ready").exists());
}

#[test]
fn a_mother_off_the_old_table_delivers_and_reverse_mode_is_bounded_and_certified() {
    // n = 5 was never in the curated table; its own proof admits it now.
    let root = temp_root("off_table");
    let path = root.join("off_table.nml");
    fs::write(&path, namelist(&root, "off_table_n5", 5, 1_000)).unwrap();
    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect("a mother admitted by its proof delivers");
    let certified = run.certified_run.unwrap();
    assert_eq!(certified.mother_subdivision, 5);
    assert!(root
        .join("off_table_n5/result/gridfile_NXP0005_hex.nc4")
        .exists());

    let reverse = namelist(&root, "reverse_exhausted", 3, 1_000)
        .replace("safe_mother_only", "reverse_coarsening");
    fs::write(&path, reverse).unwrap();
    let exhausted = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect_err("zero coarsening progress must not publish ordinary success");
    assert!(exhausted.to_string().contains("CompressionIncomplete"));
    let exhausted_result = root.join("reverse_exhausted/result");
    assert!(!exhausted_result.join("gridfile_NXP0003_hex.nc4").exists());
    assert!(!exhausted_result.join("certified_ready").exists());

    let reverse = namelist(&root, "reverse_complete", 3, 1_000)
        .replace("safe_mother_only", "reverse_coarsening")
        .replace("NL%search_budget=100", "NL%search_budget=200");
    fs::write(&path, reverse).unwrap();
    let completed = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect("complete hierarchy epoch must deliver");
    let completed = completed.certified_run.unwrap();
    assert!(!completed.search_budget_exhausted);
    assert_eq!(completed.initial_mother_subdivision, 6);
    assert_eq!(completed.mother_subdivision, 3);
    assert_eq!(completed.initial_mother_cells, 720);
    assert_eq!(completed.mother_cells, 180);
    assert_eq!(completed.product_outcome, "certified_adaptive");
    assert_eq!(completed.fulfillment.components_committed, 180);
    assert_eq!(completed.attempted_patches, 180);
    assert_eq!(completed.accepted_patches, 180);
    assert!(completed.removed_vertices > 0);
    let remap = fs::read_to_string(completed.remap.as_ref().unwrap()).unwrap();
    let targets = remap
        .lines()
        .skip(1)
        .map(|line| line.split(',').next().unwrap().parse::<usize>().unwrap())
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(targets, (0..92).collect());
}

#[test]
fn a_moved_mother_that_cannot_serve_is_coarsened_where_a_heptagon_may_stand() {
    // Two circles on opposite sides: one Schmidt focus serves only one. A CoLM
    // grid may hold 5/7 pairs, so the safe mother is coarsened where the
    // demand allows rather than delivered whole; an ICON delivery keeps it
    // whole (project_icon_delivery).
    let root = temp_root("moved_mother_fallback");
    let sources = root.join("sources");
    fs::create_dir_all(&sources).unwrap();
    let prefix = sources.join("far_pair");
    earthmesh_cli::circle_close_mask_io::write_circle_mask_netcdf(
        sources.join("far_pair_001.nc4"),
        &earthmesh_cli::circle_close_mask_io::CircleMask {
            refine_degree: 1,
            points: vec![
                earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 },
                earthmesh_cli::coordinate_types::LonLatPoint {
                    lon: 180.0,
                    lat: 0.0,
                },
            ],
            radius_km: vec![800.0, 800.0],
        },
    )
    .unwrap();
    let path = root.join("cmrc.nml");
    // NXP 3 is too coarse for this: the circles' transition rings cover the
    // sphere and no complete patch is left to coarsen. Under the strict 40-80
    // contract the coarsening finds no legal state at all; 38-82 is the
    // default now.
    fs::write(
        &path,
        specified_circle_namelist(&root, "moved_fallback", &prefix)
            .replace("NL%NXP=3", "NL%NXP=12")
            .replace("NL%maximum_cells=1000", "NL%maximum_cells=100000")
            .replace("safe_mother_only", "stretched_mother"),
    )
    .unwrap();
    let certified = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 100_000, None)
        .unwrap()
        .certified_run
        .unwrap();
    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
    assert_eq!(certificate["mode"], "stretched_mother");
    assert_eq!(
        certificate["product_outcome"], "certified_adaptive",
        "{certificate}"
    );
    assert!(
        !matches!(
            certificate["coarsening_strategy"].as_str(),
            Some("schmidt_stretch" | "equidistribution" | "none")
        ),
        "{certificate}"
    );
    assert_eq!(certificate["delivered_level_min"], 0, "{certificate}");
    assert_eq!(certificate["delivered_level_max"], 1, "{certificate}");
    assert_eq!(certificate["physical_residuals"], 0, "{certificate}");
}

/// A regional run is built as its region and published as it (guides 11.109,
/// 11.116): nothing outside the built region is built or assembled, yet every
/// delivered cell is the global run's -- same sites, corners and level -- and
/// so is its remap row, weight for weight. The certificate says what the
/// region covers.
#[test]
fn a_regional_run_delivers_the_global_runs_cells() {
    let root = temp_root("regional_publication");
    let sources = root.join("sources");
    fs::create_dir_all(&sources).unwrap();
    let prefix = sources.join("hotspot");
    earthmesh_cli::circle_close_mask_io::write_circle_mask_netcdf(
        sources.join("hotspot_001.nc4"),
        &earthmesh_cli::circle_close_mask_io::CircleMask {
            refine_degree: 1,
            points: vec![earthmesh_cli::coordinate_types::LonLatPoint {
                lon: 12.0,
                lat: 8.0,
            }],
            radius_km: vec![500.0],
        },
    )
    .unwrap();
    let mut results = Vec::new();
    for (name, domain) in [
        ("global", None),
        (
            "regional",
            Some(
                "NL%mask_domain_global=.false.\n  NL%mask_domain_type='bbox'\n  \
                 NL%mask_domain_fprefix='inline:bbox:w=0,e=25,s=-5,n=20'",
            ),
        ),
    ] {
        let base = root.join(name);
        fs::create_dir_all(&base).unwrap();
        let path = base.join("cmrc.nml");
        let mut namelist = specified_circle_namelist(&base, "regional", &prefix)
            .replace("NL%NXP=3", "NL%NXP=16")
            .replace("NL%maximum_cells=1000", "NL%maximum_cells=100000")
            .replace("safe_mother_only", "reverse_coarsening");
        if let Some(domain) = domain {
            namelist = namelist.replace("NL%mask_domain_global=.true.", domain);
        }
        fs::write(&path, namelist).unwrap();
        let certified = earthmesh_cli::run_refine_pipeline_namelist(&path, &base, 100_000, None)
            .unwrap()
            .certified_run
            .unwrap();
        assert_eq!(certified.product_outcome, "certified_adaptive");
        results.push(certified);
    }
    let result_dir = |certified: &earthmesh_cli::mkgrd_run_types::CertifiedRunRecord| {
        certified.certificate.parent().unwrap().to_path_buf()
    };
    let (global_dir, regional_dir) = (result_dir(&results[0]), result_dir(&results[1]));
    let gridfile = |dir: &std::path::Path| {
        fs::read_dir(dir)
            .unwrap()
            .map(|entry| entry.unwrap().file_name().into_string().unwrap())
            .find(|name| name.starts_with("gridfile_") && !name.contains("parent"))
            .unwrap()
    };
    let (global_grid, regional_grid) = (gridfile(&global_dir), gridfile(&regional_dir));
    let stem = regional_grid.trim_end_matches(".nc4");
    assert!(regional_dir
        .join(format!("{stem}_regional_parent.nc4"))
        .is_file());
    assert!(!regional_dir
        .join(format!("{stem}_global_parent.nc4"))
        .exists());

    use earthmesh_cli::grid_quality_pipeline::{
        read_gridfile_cell_lineages, read_gridfile_mesh_points,
    };
    let (global, regional) = (
        read_gridfile_mesh_points(global_dir.join(&global_grid)).unwrap(),
        read_gridfile_mesh_points(regional_dir.join(&regional_grid)).unwrap(),
    );
    // Rows are compared by what they hold, not where they sit: each file
    // chooses its own placeholder layout.
    use earthmesh_cli::unstructured_mesh_support::{
        gridfile_m_row_layout, gridfile_w_row_layout, GridfileMeshPoints,
    };
    let site =
        |mesh: &GridfileMeshPoints, w: usize| (mesh.w_lon[w].to_bits(), mesh.w_lat[w].to_bits());
    let corners = |mesh: &GridfileMeshPoints, w: usize| {
        let m_layout = gridfile_m_row_layout(mesh);
        let start = w * mesh.w_to_m_width;
        mesh.w_to_m[start..start + mesh.n_w[w] as usize]
            .iter()
            .map(|&id| {
                let m = m_layout
                    .physical_row_for_canonical_id(id, mesh.m_lon.len())
                    .expect("corner id");
                (mesh.m_lon[m].to_bits(), mesh.m_lat[m].to_bits())
            })
            .collect::<BTreeSet<_>>()
    };
    let global_layout = gridfile_w_row_layout(&global);
    let global_row = (global_layout.first_physical_row..global.w_lon.len())
        .map(|w| (site(&global, w), w))
        .collect::<BTreeMap<_, _>>();

    let rows = |path: &std::path::Path| {
        let text = fs::read_to_string(path).unwrap();
        let mut rows = BTreeMap::<usize, BTreeMap<usize, String>>::new();
        for line in text.lines().skip(1) {
            let mut fields = line.split(',');
            let target = fields.next().unwrap().parse::<usize>().unwrap();
            let source = fields.next().unwrap().parse::<usize>().unwrap();
            rows.entry(target)
                .or_default()
                .insert(source, fields.next().unwrap().to_owned());
        }
        rows
    };
    let global_rows = rows(results[0].remap.as_ref().unwrap());
    let regional_rows = rows(results[1].pre_export_remap.as_ref().unwrap());
    assert!(regional_rows.len() < global_rows.len());
    let lineage = read_gridfile_cell_lineages(regional_dir.join(&regional_grid))
        .unwrap()
        .w;
    let mut delivered = 0;
    for (w, &r) in lineage.iter().enumerate() {
        if r <= 1 {
            continue;
        }
        delivered += 1;
        let g = *global_row
            .get(&site(&regional, w))
            .unwrap_or_else(|| panic!("delivered cell {w} is not a global cell"));
        assert_eq!(corners(&regional, w), corners(&global, g), "cell {w}");
        assert_eq!(
            regional.w_refine_level[w], global.w_refine_level[g],
            "cell {w}"
        );
        // Remap targets are canonical ids less the two reserved ones.
        let global_target = global_layout.canonical_id_for_physical_row(g).unwrap() as usize - 2;
        let row = regional_rows.get(&(r as usize - 2));
        assert!(row.is_some(), "delivered cell {w} has no remap row");
        assert_eq!(
            row,
            global_rows.get(&global_target),
            "remap row of cell {w}"
        );
    }
    assert!(delivered > 0);
    assert_eq!(
        delivered,
        regional.w_lon.len() - gridfile_w_row_layout(&regional).first_physical_row
    );

    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(&results[1].certificate).unwrap()).unwrap();
    assert_eq!(certificate["geometry_scope"], "pre_export_region");
    assert_eq!(certificate["remap_scope"], "pre_export_region_voronoi");
    let region = &certificate["region"];
    assert_eq!(region["scope"], "built_region_open_mesh");
    assert_eq!(
        region["certified_cells"].as_u64().unwrap() as usize,
        regional_rows.len()
    );
    assert!(region["settled_base_faces"].as_u64().unwrap() > 0);
    let global_certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(&results[0].certificate).unwrap()).unwrap();
    assert!(global_certificate["region"].is_null());

    // The regional parent is open at its far edge; the MPAS mesh delivered
    // from it is the closed sphere's, number for number, on every cell, edge
    // and vertex it holds -- matched by position, compared bit for bit.
    let format = earthmesh_project::ModelFormat::Mpas;
    let (global_mpas, _) = earthmesh_cli::mpas_gridfile_writers::write_mpas_from_final_gridfile(
        global_dir.join(&global_grid),
        &global_dir,
        format,
    )
    .unwrap();
    let mpas_dir = root.join("regional_mpas");
    fs::create_dir_all(&mpas_dir).unwrap();
    let (regional_mpas, _) =
        earthmesh_cli::mpas_gridfile_writers::write_mpas_from_final_gridfile_with_parent(
            regional_dir.join(&regional_grid),
            regional_dir.join(format!("{stem}_regional_parent.nc4")),
            &mpas_dir,
            format,
        )
        .unwrap();
    let (global_mpas, regional_mpas) = (
        netcdf::open(&global_mpas).unwrap(),
        netcdf::open(&regional_mpas).unwrap(),
    );
    // Each element's values, keyed by its position: the scalars, and the rows
    // whose order follows the mesh's numbering (kites, weights), sorted. A row
    // reaches past the delivered cells where the regional subset drops an
    // edge, so rows are compared where every cell around is delivered.
    type Keyed = BTreeMap<(u64, u64, u64), (Vec<u64>, Vec<u64>, bool)>;
    let keyed = |file: &netcdf::File,
                 element: &str,
                 scalars: &[&str],
                 rows: &[(&str, Option<&str>)],
                 around: &str|
     -> Keyed {
        let at = |axis: &str| read_f64(file, &format!("{axis}{element}"));
        let (x, y, z) = (at("x"), at("y"), at("z"));
        let scalars = scalars
            .iter()
            .map(|name| read_f64(file, name))
            .collect::<Vec<_>>();
        let rows = rows
            .iter()
            .map(|(name, count)| {
                let var = file.variable(name).unwrap();
                let width = var.dimensions()[1].len();
                let values = var.get_values::<f64, _>(..).unwrap();
                let counts = count.map(|count| {
                    file.variable(count)
                        .unwrap()
                        .get_values::<i32, _>(..)
                        .unwrap()
                });
                (values, width, counts)
            })
            .collect::<Vec<_>>();
        let around_var = file.variable(around).unwrap();
        let around_width = around_var.dimensions()[1].len();
        let around = around_var.get_values::<i32, _>(..).unwrap();
        (0..x.len())
            .map(|index| {
                let scalar_values = scalars
                    .iter()
                    .map(|values| values[index].to_bits())
                    .collect::<Vec<_>>();
                let mut row_values = Vec::new();
                for (values, width, counts) in &rows {
                    let used = counts
                        .as_ref()
                        .map_or(*width, |counts| counts[index] as usize);
                    let mut row = values[index * width..index * width + used].to_vec();
                    row.sort_by(f64::total_cmp);
                    row_values.extend(row.iter().map(|value| value.to_bits()));
                }
                let whole = around[index * around_width..(index + 1) * around_width]
                    .iter()
                    .all(|&cell| cell > 0);
                (
                    (x[index].to_bits(), y[index].to_bits(), z[index].to_bits()),
                    (scalar_values, row_values, whole),
                )
            })
            .collect()
    };
    for (element, scalars, rows, around) in [
        ("Cell", vec!["areaCell"], vec![], "cellsOnCell"),
        (
            "Edge",
            vec!["dcEdge", "dvEdge", "angleEdge"],
            vec![("weightsOnEdge", Some("nEdgesOnEdge"))],
            "cellsOnEdge",
        ),
        (
            "Vertex",
            vec!["areaTriangle"],
            vec![("kiteAreasOnVertex", None)],
            "cellsOnVertex",
        ),
    ] {
        let global = keyed(&global_mpas, element, &scalars, &rows, around);
        let regional = keyed(&regional_mpas, element, &scalars, &rows, around);
        assert!(!regional.is_empty());
        let mut whole_rows = 0;
        for (position, (scalar_values, row_values, whole)) in &regional {
            let (global_scalars, global_rows, _) = global
                .get(position)
                .unwrap_or_else(|| panic!("{element} at {position:?} is not the sphere's"));
            assert_eq!(
                scalar_values, global_scalars,
                "{element} at {position:?} differs from the closed sphere's"
            );
            if *whole && element != "Cell" {
                whole_rows += 1;
                assert_eq!(
                    row_values, global_rows,
                    "{element} rows at {position:?} differ from the closed sphere's"
                );
            }
        }
        assert!(
            element == "Cell" || whole_rows > 0,
            "{element}: no whole rows"
        );
    }
}

/// A regional run whose region reaches round the sphere settles nothing: the
/// region is the closed sphere, still built and published as the region --
/// never handed to another route (guide 11.116).
#[test]
fn a_region_that_reaches_round_the_sphere_is_published_as_the_region() {
    let root = temp_root("closed_region");
    let sources = root.join("sources");
    fs::create_dir_all(&sources).unwrap();
    let prefix = sources.join("hotspot");
    earthmesh_cli::circle_close_mask_io::write_circle_mask_netcdf(
        sources.join("hotspot_001.nc4"),
        &earthmesh_cli::circle_close_mask_io::CircleMask {
            refine_degree: 2,
            points: vec![earthmesh_cli::coordinate_types::LonLatPoint {
                lon: 12.0,
                lat: 8.0,
            }],
            radius_km: vec![1500.0],
        },
    )
    .unwrap();
    let path = root.join("cmrc.nml");
    fs::write(
        &path,
        specified_circle_namelist(&root, "closed_region", &prefix)
            .replace("RL%max_iter_spc=1", "RL%max_iter_spc=2")
            .replace("NL%maximum_level=1", "NL%maximum_level=2")
            .replace("NL%maximum_cells=1000", "NL%maximum_cells=100000")
            .replace("safe_mother_only", "reverse_coarsening")
            .replace(
                "NL%mask_domain_global=.true.",
                "NL%mask_domain_global=.false.\n  NL%mask_domain_type='bbox'\n  \
                 NL%mask_domain_fprefix='inline:bbox:w=-60,e=80,s=-50,n=60'",
            ),
    )
    .unwrap();
    let certified = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 100_000, None)
        .unwrap()
        .certified_run
        .unwrap();
    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
    assert_eq!(certificate["geometry_scope"], "pre_export_region");
    let region = &certificate["region"];
    assert_eq!(region["settled_base_faces"], 0, "{region}");
    assert_eq!(region["scope"], "built_region_closed_sphere");
    assert_eq!(region["outer_boundary_sites"], 0);
    assert_eq!(
        region["built_finest_mother_cells"],
        region["whole_finest_mother_cells"]
    );
}

/// What a region cannot be built from is refused, not built over the whole
/// sphere (guide 11.116): the two modes that move a closed sphere's vertices,
/// for a global ICON grid. The safe mother is the same lattice over the
/// region alone, and is built so.
#[test]
fn a_regional_run_refuses_what_only_a_closed_sphere_can_take() {
    let root = temp_root("regional_refusals");
    let sources = root.join("sources");
    fs::create_dir_all(&sources).unwrap();
    let prefix = sources.join("hotspot");
    earthmesh_cli::circle_close_mask_io::write_circle_mask_netcdf(
        sources.join("hotspot_001.nc4"),
        &earthmesh_cli::circle_close_mask_io::CircleMask {
            refine_degree: 1,
            points: vec![earthmesh_cli::coordinate_types::LonLatPoint {
                lon: 12.0,
                lat: 8.0,
            }],
            radius_km: vec![500.0],
        },
    )
    .unwrap();
    for mode in ["stretched_mother", "equidistributed_mother"] {
        let base = root.join(mode);
        fs::create_dir_all(&base).unwrap();
        let path = base.join("cmrc.nml");
        fs::write(
            &path,
            specified_circle_namelist(&base, "refused", &prefix)
                .replace("NL%NXP=3", "NL%NXP=16")
                .replace("NL%maximum_cells=1000", "NL%maximum_cells=100000")
                .replace("safe_mother_only", mode)
                .replace(
                    "NL%mask_domain_global=.true.",
                    "NL%mask_domain_global=.false.\n  NL%mask_domain_type='bbox'\n  \
                     NL%mask_domain_fprefix='inline:bbox:w=0,e=25,s=-5,n=20'",
                ),
        )
        .unwrap();
        let error = earthmesh_cli::run_refine_pipeline_namelist(&path, &base, 100_000, None)
            .expect_err("a closed-sphere mode on a region");
        assert!(
            error.to_string().contains("builds a closed global sphere"),
            "{mode}: {error}"
        );
        assert!(
            !base.join("result").exists()
                || fs::read_dir(base.join("result"))
                    .unwrap()
                    .all(|entry| !entry
                        .unwrap()
                        .file_name()
                        .to_string_lossy()
                        .starts_with("gridfile_")),
            "{mode} published a grid"
        );
    }
}

#[test]
fn mixed_uniform_delivery_fails_closed_or_uses_an_explicitly_named_safe_fallback() {
    let root = temp_root("mixed_fulfillment");
    let sources = root.join("sources");
    fs::create_dir_all(&sources).unwrap();
    let prefix = sources.join("hotspot");
    earthmesh_cli::circle_close_mask_io::write_circle_mask_netcdf(
        sources.join("hotspot_001.nc4"),
        &earthmesh_cli::circle_close_mask_io::CircleMask {
            refine_degree: 1,
            points: vec![earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 }],
            radius_km: vec![800.0],
        },
    )
    .unwrap();

    // No transition on a sphere this coarse keeps the legacy 40-80 degree
    // window, whatever the search budget: the mixed request cannot be met.
    // (A budget of one state used to do it, while the state the search
    // built first left an icosahedron vertex at degree 6; guide 11.148.)
    let path = root.join("cmrc.nml");
    let reverse = specified_circle_namelist(&root, "mixed_incomplete", &prefix)
        .replace("safe_mother_only", "reverse_coarsening")
        .replace(
            "NL%search_budget=100",
            "NL%angle_contract='legacy_strict_40_to_80'\n  NL%search_budget=100",
        );
    fs::write(&path, reverse).unwrap();
    let error = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect_err("mixed request with uniform delivery must fail closed");
    assert!(error.to_string().contains("CompressionIncomplete"));
    let incomplete = root.join("mixed_incomplete/result");
    for artifact in [
        "gridfile_NXP0003_hex.nc4",
        "certified_remap.csv",
        "certified_certificate.json",
        "certified_manifest.json",
        "certified_resources.json",
        "certified_ready",
    ] {
        assert!(!incomplete.join(artifact).exists(), "unexpected {artifact}");
    }

    fs::write(
        &path,
        specified_circle_namelist(&root, "mixed_safe_fallback", &prefix)
            .replace("NL%mesh_type='earthmesh'", "NL%mesh_type='atmosmesh'")
            .replace("NL%output_format='CoLM'", "NL%output_format='MPAS'")
            .replace("NL%delivery='coupled'", "NL%delivery='hex'"),
    )
    .unwrap();
    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect("safe_mother_only explicitly permits a labeled safe fallback");
    let certified = run.certified_run.unwrap();
    assert_eq!(certified.product_outcome, "certified_safe_fallback");
    assert!(certified
        .safe_fallback_reason
        .as_deref()
        .unwrap()
        .contains("mixed levels"));
    assert!(certified.fulfillment.mixed_levels_requested);
    assert!(!certified.fulfillment.mixed_levels_delivered);
    assert_eq!(
        run.output.output.file_name().unwrap().to_str().unwrap(),
        "gridfile_NXP0003_hex_certified_safe_fallback.nc4"
    );
    assert!(
        earthmesh_cli::mpas_gridfile_context::read_mpas_gridfile_context(&run.output.output)
            .unwrap()
            .is_some(),
        "the fallback gridfile carries its MPAS widths for the shared writer"
    );
    assert_eq!(
        fs::read_to_string(&certified.ready_marker).unwrap(),
        "certified_safe_fallback\n"
    );
    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
    assert_eq!(certificate["product_outcome"], "certified_safe_fallback");
    assert_eq!(
        certificate["adaptivity_fulfillment"]["mixed_levels_delivered"],
        false
    );
    assert!(!root
        .join("mixed_safe_fallback/result/gridfile_NXP0003_hex.nc4")
        .exists());
}

#[test]
fn safe_mother_consumes_landtype_requirements_before_certifying() {
    let root = temp_root("landtype_requirement");
    let landtype = root.join("landtype.nc");
    write_landtype(&landtype);
    let path = root.join("cmrc.nml");
    fs::write(
        &path,
        landtype_namelist(&root, "landtype_requirement", &landtype)
            .replace("landmesh", "earthmesh"),
    )
    .unwrap();

    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let certified = run.certified_run.as_ref().unwrap();
    assert_eq!(certified.chosen_level, 1);
    assert_eq!(certified.mother_subdivision, 6);
    assert_eq!(certified.physical_residuals, 0);

    let missing_case = "missing_landtype";
    fs::write(
        &path,
        landtype_namelist(&root, missing_case, &root.join("missing.nc"))
            .replace("landmesh", "earthmesh"),
    )
    .unwrap();
    assert!(earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).is_err());
    assert!(!root
        .join(missing_case)
        .join("result/gridfile_NXP0003_hex.nc4")
        .exists());
    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
    let layers = &certificate["requirement_layers"];
    assert_eq!(
        layers["raw_source_raster"]["status"],
        "unavailable_threshold_or_hydro"
    );
    assert!(layers["raw_source_raster"]["histogram"].is_null());
    assert!(layers["effective_source_raster"]["raised_samples_over_raw"].is_null());
    assert_eq!(layers["policy"], "effective_raster_remains_hard");
    assert_eq!(
        layers["threshold_sources"]["scope"],
        "threshold_only_before_gradient"
    );
    assert!(layers["threshold_sources"]["criteria"].is_array());
    assert!(layers["threshold_sources"]["raw_threshold_histogram"].is_object());
    assert!(layers["threshold_sources"]["composition_timing_ms"].is_null());
    assert!(!layers["threshold_sources"]
        .to_string()
        .contains("composition_timing_ms"));
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.resources).unwrap()).unwrap();
    assert_eq!(layers, &resources["requirement_layers"]);
}

#[test]
fn certified_ocean_output_is_masked_and_boundary_checked() {
    let root = temp_root("ocean_mask_gate");
    let landtype = root.join("landtype.nc");
    write_land_and_ocean(&landtype);
    let path = root.join("cmrc.nml");
    let case = "ocean_mask_gate";
    let namelist = landtype_namelist(&root, case, &landtype)
        .replace("landmesh", "oceanmesh")
        // Only the largest water body, as a project lowers an ocean mesh
        // (`isolated_ocean`); a namelist that leaves it out keeps every body.
        .replace(
            "mode_grid='hex'",
            "mode_grid='tri'\n  NL%isolated_ocean=.true.",
        )
        .replace("output_format='CoLM'", "output_format='FVCOM'");
    fs::write(&path, namelist).unwrap();
    let result_dir = root.join(case).join("result");
    fs::create_dir_all(&result_dir).unwrap();
    let stale_remap = result_dir.join("certified_remap.csv");
    fs::write(&stale_remap, "stale final-domain remap").unwrap();

    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let kept = run.landtype_masked_cells.expect("masked ocean cell count");
    assert!(kept > 0);
    assert!(kept < run.certified_run.as_ref().unwrap().mother_cells);
    assert_eq!(
        run.output.output.file_name().unwrap().to_str().unwrap(),
        "gridfile_NXP0003_tri_oceanmesh.nc4"
    );
    let certified = run.certified_run.unwrap();
    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(certified.certificate).unwrap()).unwrap();
    assert_eq!(certificate["geometry_scope"], "pre_export_closed_sphere");
    assert_eq!(certificate["published_grid_is_certified_face_subset"], true);
    assert_eq!(certificate["published_grid_remap_available"], false);
    assert_eq!(
        certificate["published_domain_geometry"]["contract_pass"],
        true
    );
    assert!(
        certificate["published_domain_geometry"]["minimum_angle_deg"]
            .as_f64()
            .is_some_and(|angle| angle >= 40.0)
    );
    assert!(
        certificate["published_domain_geometry"]["maximum_angle_deg"]
            .as_f64()
            .is_some_and(|angle| angle <= 80.0)
    );
    assert_eq!(
        certificate["remap_scope"],
        "pre_export_closed_sphere_voronoi"
    );
    let manifest: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.manifest).unwrap()).unwrap();
    assert!(manifest["remap"].is_null());
    assert!(certified.remap.is_none());
    let pre_export_remap = certified.pre_export_remap.as_ref().unwrap();
    assert_eq!(
        manifest["pre_export_remap"],
        pre_export_remap.display().to_string()
    );
    assert!(pre_export_remap.exists());
    assert!(!stale_remap.exists());
    let gridfile =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(&run.output.output)
            .unwrap();
    assert_eq!(gridfile.w_refine_level.len(), gridfile.w_lon.len());
    assert_eq!(gridfile.m_refine_level.len(), gridfile.m_lon.len());
    let quality_input =
        earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile(&gridfile).unwrap();
    let hard_issues = earthmesh_quality::topology::MeshTopologyValidator::new(&quality_input)
        .validate_all()
        .into_iter()
        .filter(|issue| issue.severity == earthmesh_quality::topology::Severity::Fail)
        .collect::<Vec<_>>();
    assert!(
        hard_issues.is_empty(),
        "published CMRC ocean topology issues: {hard_issues:?}"
    );
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(certified.resources).unwrap()).unwrap();
    assert_eq!(resources["landtype_masked_cells"], kept);
    assert_eq!(
        resources["published_domain_quality_topology"]["connected_components"],
        1
    );
    assert_eq!(
        resources["published_domain_geometry"]["contract_pass"],
        true
    );
    assert_eq!(
        resources["published_domain_topology"]["violations"],
        serde_json::json!([])
    );
    assert!(
        resources["published_domain_topology"]["boundary_loops"]
            .as_u64()
            .unwrap()
            > 0
    );
}

#[test]
fn certified_global_hex_masks_audit_the_published_dual_view() {
    let root = temp_root("global_hex_masks");
    let landtype = root.join("landtype.nc");
    let mut landtype_file = earthmesh_cli::create_netcdf_quiet(&landtype).unwrap();
    landtype_file.add_dimension("longitude", 360).unwrap();
    landtype_file.add_dimension("latitude", 180).unwrap();
    let values = (0..360 * 180)
        .map(|index| if index / 180 < 180 { 1_i8 } else { 0_i8 })
        .collect::<Vec<_>>();
    landtype_file
        .add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap()
        .put_values(&values, (.., ..))
        .unwrap();
    drop(landtype_file);
    for mesh_type in ["landmesh", "oceanmesh"] {
        let case = format!("global_hex_{mesh_type}");
        let path = root.join(format!("{case}.nml"));
        fs::write(
            &path,
            landtype_namelist(&root, &case, &landtype).replace("landmesh", mesh_type),
        )
        .unwrap();

        let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
            .expect("global masked Hex must be audited in its dual-cell view");
        let certificate: serde_json::Value = serde_json::from_slice(
            &fs::read(&run.certified_run.as_ref().unwrap().certificate).unwrap(),
        )
        .unwrap();
        let published = &certificate["published_domain_geometry"];
        assert_eq!(published["cell_view"], "hex");
        assert!(published["cells"].as_u64().is_some_and(|count| count > 0));
        assert!(published["minimum_angle_deg"].as_f64().is_some());
        assert!(published["maximum_angle_deg"].as_f64().is_some());
        assert!(published["contract_pass"].is_null());
        assert_eq!(certificate["geometry_scope"], "pre_export_closed_sphere");
        assert_eq!(
            certificate["published_grid_is_certified_face_subset"],
            false
        );
    }
}

#[test]
fn certified_ocean_reports_declared_region_centers_removed_by_final_mask() {
    let root = temp_root("ocean_demand_mask_loss");
    let landtype = root.join("landtype.nc");
    let mut file = earthmesh_cli::create_netcdf_quiet(&landtype).unwrap();
    file.add_dimension("longitude", 360).unwrap();
    file.add_dimension("latitude", 180).unwrap();
    let values = (0..360 * 180)
        .map(|index| {
            let lon = (index / 180) as f64 - 179.5;
            let lat = 89.5 - (index % 180) as f64;
            if lon < 0.0 || (lon - 100.0).powi(2) + lat.powi(2) < 25.0_f64.powi(2) {
                0_i8
            } else {
                1_i8
            }
        })
        .collect::<Vec<_>>();
    file.add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap()
        .put_values(&values, (.., ..))
        .unwrap();
    drop(file);
    let circle = root.join("circle.nml");
    fs::write(
        &circle,
        "circle_num = 1\ncircle_refine = 1\n100.0 0.0 800.0\n",
    )
    .unwrap();
    let path = root.join("cmrc.nml");
    let contents = specified_circle_namelist(&root, "ocean_demand_mask_loss", &circle)
        .replace("mesh_type='earthmesh'", "mesh_type='oceanmesh'")
        // Only the largest water body, as a project lowers an ocean mesh
        // (`isolated_ocean`); a namelist that leaves it out keeps every body.
        .replace(
            "mode_grid='hex'",
            "mode_grid='tri'\n  NL%isolated_ocean=.true.",
        )
        .replace(
            "landtype_file='none'",
            &format!("landtype_file='{}'", landtype.display()),
        );
    fs::write(&path, contents).unwrap();

    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let certificate: serde_json::Value = serde_json::from_slice(
        &fs::read(&run.certified_run.as_ref().unwrap().certificate).unwrap(),
    )
    .unwrap();
    let retention = &certificate["published_refinement_region_centers"];
    let requested = retention["requested"].as_u64().unwrap();
    let retained = retention["retained"].as_u64().unwrap();
    let dropped = retention["dropped"].as_u64().unwrap();
    assert!(requested > 0 && dropped > 0);
    assert_eq!(retained + dropped, requested);
    assert_eq!(certificate["geometry_scope"], "pre_export_closed_sphere");
    assert_eq!(
        certificate["physical_balance_domain_scope"],
        "pre_export_closed_sphere"
    );
    assert_eq!(certificate["physical_residuals"], 0);
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(&run.certified_run.as_ref().unwrap().resources).unwrap())
            .unwrap();
    assert_eq!(resources["published_refinement_region_centers"], *retention);
}

#[test]
fn certified_regional_hex_reports_declared_region_centers_removed_by_mask() {
    let root = temp_root("regional_hex_demand_mask_loss");
    let landtype = root.join("landtype.nc");
    let mut file = earthmesh_cli::create_netcdf_quiet(&landtype).unwrap();
    file.add_dimension("longitude", 360).unwrap();
    file.add_dimension("latitude", 180).unwrap();
    let values = (0..360 * 180)
        .map(|index| {
            let lon = (index / 180) as f64 - 179.5;
            let lat = 89.5 - (index % 180) as f64;
            if (lon - 100.0).powi(2) + lat.powi(2) < 15.0_f64.powi(2) {
                0_i8
            } else {
                1_i8
            }
        })
        .collect::<Vec<_>>();
    file.add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap()
        .put_values(&values, (.., ..))
        .unwrap();
    drop(file);
    let circle = root.join("circle.nml");
    fs::write(
        &circle,
        "circle_num = 1\ncircle_refine = 1\n100.0 0.0 800.0\n",
    )
    .unwrap();
    let path = root.join("cmrc.nml");
    let contents = specified_circle_namelist(&root, "regional_hex_demand_mask_loss", &circle)
        .replace("mesh_type='earthmesh'", "mesh_type='landmesh'")
        .replace(
            "landtype_file='none'",
            &format!("landtype_file='{}'", landtype.display()),
        )
        .replace(
            "mask_domain_global=.true.",
            "mask_domain_global=.false.\nNL%mask_domain_type='bbox'\nNL%mask_domain_fprefix='inline:bbox:w=60,e=140,s=-40,n=40'",
        );
    fs::write(&path, contents).unwrap();

    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let certified = run.certified_run.unwrap();
    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
    let retention = &certificate["published_refinement_region_centers"];
    assert!(retention["requested"]
        .as_u64()
        .is_some_and(|count| count > 0));
    assert_eq!(retention["retained"], 0);
    assert_eq!(retention["dropped"], retention["requested"]);
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.resources).unwrap()).unwrap();
    assert_eq!(resources["published_refinement_region_centers"], *retention);
}

#[test]
fn certified_refine_false_uses_uniform_level_zero_safe_mother() {
    let root = temp_root("refine_false_uniform");
    let path = root.join("cmrc.nml");
    let contents = format!(
        "{}\n&mkrefine\n  RL%refine_cal=.true.\n  RL%mask_refine_cal_type='not_a_real_criterion'\n/\n&hfield\n  NL%hfield_gr=0.15\n/\n",
        namelist(&root, "refine_false_uniform", 3, 1_000)
            .replace("NL%refine=.true.", "NL%refine=.false.")
            .replace("NL%mode='safe_mother_only'", "NL%mode='reverse_coarsening'")
    );
    fs::write(&path, contents).unwrap();

    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let certified = run.certified_run.unwrap();
    assert_eq!(certified.mode, "safe_mother_only");
    assert_eq!(certified.chosen_level, 0);
    assert_eq!(certified.delivered_level, 0);
    assert_eq!(certified.initial_mother_subdivision, 3);
    assert_eq!(certified.mother_subdivision, 3);
    assert_eq!(certified.attempted_patches, 0);
    assert_eq!(certified.removed_faces, 0);
}

/// Land types 1 and 2 side by side west of the meridian, type 1 alone east of
/// it; one cell of type 3, the largest class, which the land-type reader sets
/// aside as ice.
fn write_landtype_mixed_in_the_west(path: &std::path::Path) {
    let mut file = earthmesh_cli::create_netcdf_quiet(path).unwrap();
    file.add_dimension("longitude", 360).unwrap();
    file.add_dimension("latitude", 180).unwrap();
    let mut values = (0..360 * 180)
        .map(|index| {
            let (i, j) = (index / 180, index % 180);
            if i < 180 && (i + j) % 2 == 0 {
                2_i8
            } else {
                1_i8
            }
        })
        .collect::<Vec<_>>();
    values[0] = 3;
    file.add_variable::<i8>("landtype", &["longitude", "latitude"])
        .unwrap()
        .put_values(&values, (.., ..))
        .unwrap();
}

#[test]
fn a_regional_requirement_ignores_demand_outside_the_domain() {
    let root = temp_root("regional_requirement_scope");
    let landtype = root.join("landtype.nc");
    write_landtype_mixed_in_the_west(&landtype);
    let path = root.join("cmrc.nml");

    // Over the globe the land-type count asks for level 1 in the west.
    fs::write(&path, landtype_namelist(&root, "scope_global", &landtype)).unwrap();
    let global = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .unwrap()
        .certified_run
        .unwrap();
    assert_eq!(global.chosen_level, 1);

    // A domain in the east asks nothing: the level-0 mother, not a level-1
    // mother chosen by the west.
    let regional = landtype_namelist(&root, "scope_regional", &landtype)
        .replace(
            "NL%mask_domain_global=.true.",
            "NL%mask_domain_global=.false.",
        )
        .replace(
            "NL%landtype_file=",
            "NL%mask_domain_type='bbox'\n  \
             NL%mask_domain_fprefix='inline:bbox:w=30,e=150,s=-45,n=45'\n  NL%landtype_file=",
        );
    fs::write(&path, regional).unwrap();
    let certified = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .unwrap()
        .certified_run
        .unwrap();
    assert_eq!(certified.chosen_level, 0);
    assert_eq!(certified.delivered_level, 0);
    assert_eq!(certified.mode, "safe_mother_only");
    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
    assert_eq!(
        certificate["requirement_layers"]["requirement_scope"],
        "regional_domain"
    );
}

#[test]
fn certified_close_ocean_publishes_regional_fvcom_after_global_certificate() {
    let root = temp_root("regional_ocean");
    let landtype = root.join("landtype.nc");
    write_all_ocean(&landtype);
    let close = root.join("domain.nml");
    write_close_domain(&close);
    let path = root.join("cmrc.nml");
    let regional_namelist = landtype_namelist(&root, "regional_ocean", &landtype)
        .replace("landmesh", "oceanmesh")
        .replace("mode_grid='hex'", "mode_grid='tri'")
        .replace("output_format='CoLM'", "output_format='FVCOM'")
        .replace(
            "NL%mask_domain_global=.true.",
            "NL%mask_domain_global=.false.",
        )
        .replace(
            "NL%landtype_file=",
            &format!(
                "NL%mask_domain_type='close'\n  NL%mask_domain_fprefix='{}'\n  NL%landtype_file=",
                close.display()
            ),
        );
    fs::write(&path, regional_namelist).unwrap();
    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let gridfile =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(&run.output.output)
            .unwrap();
    assert_eq!(gridfile.m_refine_level.len(), gridfile.m_lon.len());
    assert_eq!(gridfile.w_refine_level.len(), gridfile.w_lon.len());
    assert!(gridfile.m_refine_level.iter().all(|level| *level >= 0));
    assert!(gridfile.w_refine_level.iter().all(|level| *level >= 0));
    let context =
        earthmesh_cli::mpas_gridfile_context::read_mpas_gridfile_context(&run.output.output)
            .unwrap()
            .unwrap();
    assert_eq!(context.cellwidth_km.len(), gridfile.w_lon.len());
    assert_eq!(context.base_nxp, 3);
    for (&width, &level) in context.cellwidth_km.iter().zip(&gridfile.w_refine_level) {
        assert_eq!(width, (7680.0 / 3.0) / 2_f64.powi(level));
    }

    let lineages =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_cell_lineages(&run.output.output)
            .unwrap();
    assert_eq!(lineages.m.len(), gridfile.m_lon.len());
    assert_eq!(lineages.w.len(), gridfile.w_lon.len());
    assert!(lineages.m.iter().any(|lineage| *lineage > 1));
    assert!(lineages.w.iter().any(|lineage| *lineage > 1));
    assert!(lineages.m.iter().all(|lineage| *lineage >= 0));
    assert!(lineages.w.iter().all(|lineage| *lineage >= 0));
    let regional_mesh =
        earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(&run.output.output)
            .unwrap();
    assert_regional_triangles_are_whole_global_subset(
        &regional_mesh,
        &lineages,
        &parent_mesh(&run),
    );
    let certified = run.certified_run.unwrap();
    assert_eq!(certified.topology_errors, 0);
    assert!(certified.remap.is_none());
    assert!(certified
        .pre_export_remap
        .as_ref()
        .is_some_and(|p| p.exists()));
    assert_eq!(
        run.output.output.file_name().unwrap().to_str().unwrap(),
        "gridfile_NXP0003_tri_oceanmesh.nc4"
    );
    // FVCOM is the shared delivery's, written from the published gridfile
    // (below); CMRC no longer writes its own.
    assert!(!root.join("regional_ocean/result/fvcom.2dm").exists());
    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(certified.certificate).unwrap()).unwrap();
    assert_eq!(certificate["geometry_scope"], "pre_export_region");
    assert_eq!(certificate["published_grid_is_certified_face_subset"], true);
    assert_eq!(
        certificate["published_grid_lineage_scope"],
        "pre_export_region_canonical_ids"
    );
    assert!(
        certificate["published_domain_geometry"]["cells"]
            .as_u64()
            .unwrap()
            < certified.mother_cells as u64
    );
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(certified.resources).unwrap()).unwrap();
    assert_eq!(
        resources["published_domain_topology"]["violations"],
        serde_json::json!([])
    );
    // CMRC already removed its temporary domain directory: the published native
    // gridfile must carry the exact OBC needed by delayed Project delivery.
    let obc = earthmesh_cli::obc_boundary_io::read_gridfile_obc_order(&run.output.output)
        .unwrap()
        .expect("published CMRC OBC context");
    assert!(!obc.is_empty());
    assert_eq!(obc[0], 1);
    let delayed_path = root.join("delayed_fvcom.2dm");
    let delayed = earthmesh_cli::regional_gridfile_writers::write_fvcom_from_final_gridfile(
        &run.output.output,
        &delayed_path,
    )
    .unwrap();
    assert_eq!(
        delayed.triangles as u64,
        certificate["published_domain_geometry"]["cells"]
            .as_u64()
            .unwrap()
    );
    assert!(delayed.nodes > 0);
    // This synthetic ocean close domain has a real open-ocean edge on its
    // regional boundary; verify the delayed FVCOM .2dm preserves that NS chain.
    assert_eq!(delayed.boundary_segments, 1);
    let delayed_text = fs::read_to_string(&delayed_path).unwrap();
    assert!(
        delayed_text.contains("\nNS "),
        "delayed FVCOM .2dm missing NS open-boundary records:\n{delayed_text}"
    );

    assert!(
        resources["published_domain_topology"]["boundary_loops"]
            .as_u64()
            .unwrap()
            > 0
    );
    assert_eq!(
        resources["landtype_masked_cells"],
        certificate["published_domain_geometry"]["cells"]
    );
}

#[test]
fn certified_close_land_triangles_preserve_global_faces_and_publication_guards() {
    let root = temp_root("regional_land_tri_colm");
    let landtype = root.join("landtype.nc");
    write_landtype(&landtype);
    let close = root.join("domain.nml");
    write_close_domain(&close);
    let global_path = root.join("global.nml");
    let global_contents =
        namelist(&root, "land_tri_global", 6, 1_000).replace("mode_grid='hex'", "mode_grid='tri'");
    fs::write(&global_path, &global_contents).unwrap();
    let global_run =
        earthmesh_cli::run_refine_pipeline_namelist(&global_path, &root, 1_000, None).unwrap();
    let global = earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(
        &global_run.output.output,
    )
    .unwrap();
    let path = root.join("regional.nml");
    let regional_contents = global_contents
        .replace("EXPNME='land_tri_global'", "EXPNME='land_tri_regional'")
        .replace("mesh_type='earthmesh'", "mesh_type='landmesh'")
        .replace("NL%landtype_file='none'", &format!("NL%landtype_file='{}'", landtype.display()))
        .replace("NL%mask_domain_global=.true.", &format!(
            "NL%mask_domain_global=.false.\n  NL%mask_domain_type='close'\n  NL%mask_domain_fprefix='{}'", close.display()));
    fs::write(&path, regional_contents).unwrap();
    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect("regional CoLM land triangles must use a real close-domain carve");
    assert_eq!(
        run.output.output.file_name().unwrap(),
        "gridfile_NXP0006_tri_landmesh.nc4"
    );
    let regional =
        earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(&run.output.output)
            .unwrap();
    let lineages =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_cell_lineages(&run.output.output)
            .unwrap();
    assert_regional_triangles_are_whole_global_subset(&regional, &lineages, &parent_mesh(&run));
    assert!(regional.m_points.len() < global.m_points.len());
    for point in regional
        .m_points
        .iter()
        .skip(2)
        .chain(regional.w_points.iter().skip(2))
    {
        assert!((100.0..=160.0).contains(&point.lon) && (0.0..=55.0).contains(&point.lat));
    }
    let certified = run.certified_run.unwrap();
    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
    assert_eq!(certificate["geometry_scope"], "pre_export_region");
    assert_eq!(certificate["published_grid_is_certified_face_subset"], true);
    assert_eq!(certificate["published_domain_geometry"]["cell_view"], "tri");
    assert_eq!(
        certificate["published_domain_geometry"]["contract_pass"],
        true
    );
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.resources).unwrap()).unwrap();
    assert_eq!(
        resources["published_domain_topology"]["violations"],
        serde_json::json!([])
    );
    assert!(
        resources["published_domain_topology"]["boundary_loops"]
            .as_u64()
            .unwrap()
            > 0
    );
    assert!(certified.ready_marker.exists());
    assert!(certified.remap.is_none());
    // A land island can be a single whole triangle; retain it and its warning.
    write_all_ocean(&landtype);
    let centre = regional.m_points[2];
    let lon = (centre.lon + 179.5).round().rem_euclid(360.0) as usize;
    let lat = (89.5 - centre.lat).round().clamp(0.0, 179.0) as usize;
    {
        let mut file = netcdf::append(&landtype).unwrap();
        file.variable_mut("landtype")
            .unwrap()
            .put_value(1_i8, [lon, lat])
            .unwrap();
        file.close().unwrap();
    }
    let island = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect("a one-cell land island must remain a warning, not a publication failure");
    let island_mesh =
        earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(&island.output.output)
            .unwrap();
    let island_lineages =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_cell_lineages(&island.output.output)
            .unwrap();
    assert_regional_triangles_are_whole_global_subset(
        &island_mesh,
        &island_lineages,
        &parent_mesh(&island),
    );
    let island_resources: serde_json::Value =
        serde_json::from_slice(&fs::read(&island.certified_run.unwrap().resources).unwrap())
            .unwrap();
    assert_eq!(island_resources["published_domain_geometry"]["cells"], 1);
    assert_eq!(
        island_resources["published_domain_geometry"]["contract_pass"],
        true
    );
    assert_eq!(
        island_resources["published_domain_topology"]["violations"],
        serde_json::json!([])
    );
    assert_eq!(
        island_resources["published_domain_topology"]["boundary_loops"],
        1
    );
    assert_eq!(island_resources["published_domain_topology"]["euler"], 1);
    assert!(
        island_resources["published_domain_quality_topology"]["issues"]
            .as_array()
            .unwrap()
            .iter()
            .any(|issue| issue["type"] == "orphan_cell" && issue["severity"] == "warn")
    );
    let result_dir = run.output.output.parent().unwrap();
    let before = fs::read_dir(result_dir)
        .unwrap()
        .map(|entry| {
            let path = entry.unwrap().path();
            let bytes = fs::read(&path).unwrap();
            (path, bytes)
        })
        .collect::<Vec<_>>();
    write_all_ocean(&landtype);
    assert!(earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).is_err());
    for (path, bytes) in &before {
        assert_eq!(fs::read(path).unwrap(), *bytes);
    }
    assert_eq!(fs::read_dir(result_dir).unwrap().count(), before.len());
}

#[test]
fn certified_regional_land_triangles_keep_vertex_touching_islands() {
    let root = temp_root("regional_land_tri_pinch");
    // Sample the actual regional carve, independent of the global optimizer's orientation.
    let bbox = "inline:bbox:w=60,e=140,s=-40,n=40";
    let reference_path = root.join("reference.nml");
    fs::write(
        &reference_path,
        regional_unmasked_namelist(
            &root,
            "reference_tri_pinch",
            "earthmesh",
            "tri",
            "CoLM",
            "bbox",
            bbox,
        ),
    )
    .unwrap();
    let reference_run =
        earthmesh_cli::run_refine_pipeline_namelist(&reference_path, &root, 1_000, None).unwrap();
    let reference = earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(
        &reference_run.output.output,
    )
    .unwrap();
    let rows = triangles::vertex_touching_pair(&reference.m_to_w);

    let landtype = root.join("landtype.nc");
    write_all_ocean(&landtype);
    {
        let mut file = netcdf::append(&landtype).unwrap();
        let mut variable = file.variable_mut("landtype").unwrap();
        for row in rows {
            let center = reference.m_points[row];
            let lon = (center.lon + 179.5).round().rem_euclid(360.0) as usize;
            let lat = (89.5 - center.lat).round().clamp(0.0, 179.0) as usize;
            variable.put_value(1_i8, [lon, lat]).unwrap();
        }
    }
    let regional_path = root.join("regional.nml");
    fs::write(
        &regional_path,
        regional_land_namelist(&root, "regional_tri_pinch", &landtype, "tri", "bbox", bbox),
    )
    .unwrap();
    let run = earthmesh_cli::run_refine_pipeline_namelist(&regional_path, &root, 1_000, None)
        .expect("regional land triangle fans may split a shared W vertex");
    let regional =
        earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(&run.output.output)
            .unwrap();
    let lineages =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_cell_lineages(&run.output.output)
            .unwrap();
    assert_regional_triangles_are_whole_global_subset(&regional, &lineages, &parent_mesh(&run));
    assert_eq!(regional.m_to_w.len() - 2, 2);
    for row in rows {
        assert!(regional.m_points[2..].contains(&reference.m_points[row]));
    }
    assert!(lineages.w.iter().skip(2).collect::<BTreeSet<_>>().len() < lineages.w.len() - 2);
    let parent_path = run.refinement_parent_gridfile().to_path_buf();
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(run.certified_run.unwrap().resources).unwrap()).unwrap();
    assert_eq!(
        resources["published_domain_topology"]["violations"],
        serde_json::json!([])
    );
    let icon_path = root.join("split_icon.nc4");
    let error = earthmesh_cli::write_icon_from_final_gridfile_with_parent(
        &run.output.output,
        &parent_path,
        &icon_path,
        6,
    )
    .expect_err("ICON must not merge the two distinct boundary vertices");
    assert_eq!(error.kind(), std::io::ErrorKind::Unsupported, "{error}");
    assert!(error.to_string().contains("split vertices"), "{error}");
    assert!(!icon_path.exists());

    let delivery_path = root.join("regional_delivery.nml");
    fs::write(
        &delivery_path,
        regional_land_namelist(
            &root,
            "regional_tri_pinch_delivery",
            &landtype,
            "tri",
            "bbox",
            bbox,
        )
        .replace("output_format='CoLM'", "output_format='ICON'"),
    )
    .unwrap();
    earthmesh_cli::run_refine_pipeline_with_delivery(&delivery_path, &root, 1_000, None, true)
        .expect("unsupported ICON adapter must retain native final delivery");
    let marker = root
        .join("regional_tri_pinch_delivery/result/final_quality/refinement/legacy_delivery.json");
    let delivery: serde_json::Value = serde_json::from_slice(&fs::read(marker).unwrap()).unwrap();
    assert_eq!(delivery["model_delivery_status"], "native_only");
    assert!(delivery["skipped_reason"]
        .as_str()
        .unwrap()
        .contains("cannot represent"));
}

#[test]
fn certified_close_land_publishes_whole_dual_cells_independently_of_model_format() {
    for format in ["CoLM", "MPAS", "MPAS-Ocean", "MPAS-Simple"] {
        let root = temp_root("regional_land_colm");
        let landtype = root.join("landtype.nc");
        write_landtype(&landtype);
        let close = root.join("domain.nml");
        write_close_domain(&close);
        let path = root.join("cmrc.nml");
        let contents = namelist(&root, "regional_land_colm", 6, 1_000)
        .replace("mesh_type='earthmesh'", "mesh_type='landmesh'")
        .replace("NL%landtype_file='none'", &format!("NL%landtype_file='{}'", landtype.display()))
        .replace("NL%mask_domain_global=.true.", &format!(
            "NL%mask_domain_global=.false.\n  NL%mask_domain_type='close'\n  NL%mask_domain_fprefix='{}'", close.display()));
        fs::write(
            &path,
            contents.replace("output_format='CoLM'", &format!("output_format='{format}'")),
        )
        .unwrap();
        let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
        let grid =
            earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(&run.output.output)
                .unwrap();
        let input =
            earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile_hex_native(&grid)
                .unwrap();
        assert!(!input.cells.is_empty());
        assert!(input.cells.len() < 362);
        for ((&lon, &lat), &count) in grid.w_lon.iter().zip(&grid.w_lat).zip(&grid.n_w) {
            if count >= 3 {
                // The northern close edge is a great-circle arc, not a latitude parallel.
                assert!((100.0..=160.0).contains(&lon) && (0.0..=55.0).contains(&lat));
            }
        }
        let geometry = earthmesh_quality::compute(&input, &Default::default()).geometry;
        assert_eq!(geometry.negative_area_cell_count, 0);
        assert_eq!(geometry.invalid_polygon_count, 0);
        assert!(geometry.min_angle_deg.is_finite() && geometry.max_angle_deg.is_finite());
        let parent = run
            .raw_output
            .as_ref()
            .expect("durable same-run regional parent");
        assert_eq!(run.refinement_parent_gridfile(), parent.output);
        let parent_path = parent.output.clone();
        let parent_points =
            earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(&parent_path).unwrap();
        assert_eq!(parent.lbx_points, parent_points.w_lon.len());
        let parent_input =
            earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile_hex_native(
                &parent_points,
            )
            .unwrap();
        // The parent is the built region, open at the frame's far edge.
        assert!(earthmesh_quality::topology::boundary_topology(&parent_input).edge_count > 0);
        assert_eq!(
            earthmesh_quality::topology::connected_component_count(&parent_input),
            1
        );
        let run = run.certified_run.unwrap();
        let cert: serde_json::Value =
            serde_json::from_slice(&fs::read(run.certificate).unwrap()).unwrap();
        assert_eq!(cert["geometry_scope"], "pre_export_region");
        assert_eq!(cert["published_grid_is_certified_face_subset"], false);
        assert_eq!(cert["published_grid_is_certified_dual_cell_subset"], true);
        assert_eq!(
            cert["published_domain_geometry"]["whole_cell_lineage_verified"],
            true
        );
        assert_eq!(cert["published_domain_geometry"]["cell_view"], "hex");
        assert_eq!(cert["published_grid_remap_available"], false);
        assert!(run.remap.is_none());
        let resources: serde_json::Value =
            serde_json::from_slice(&fs::read(run.resources).unwrap()).unwrap();
        assert_eq!(
            resources["published_domain_topology"]["violations"],
            serde_json::json!([])
        );
        assert!(
            resources["published_domain_topology"]["boundary_loops"]
                .as_u64()
                .unwrap()
                > 0
        );
        let manifest: serde_json::Value =
            serde_json::from_slice(&fs::read(run.manifest).unwrap()).unwrap();
        assert!(std::path::Path::new(manifest["ready"].as_str().unwrap()).exists());
        assert_eq!(
            manifest["regional_parent_gridfile"],
            parent_path.display().to_string()
        );
        // A subsequent empty land selection must not damage the previous ready bundle.
        let result_dir = root.join("regional_land_colm/result");
        let before = fs::read_dir(&result_dir)
            .unwrap()
            .map(|entry| {
                let path = entry.unwrap().path();
                let bytes = fs::read(&path).unwrap();
                (path, bytes)
            })
            .collect::<Vec<_>>();
        // A blocked retained-parent target must roll back the entire ready bundle.
        let backup = root.join("parent.backup");
        fs::rename(&parent_path, &backup).unwrap();
        fs::create_dir(&parent_path).unwrap();
        assert!(earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).is_err());
        for (entry, bytes) in &before {
            if entry != &parent_path {
                assert_eq!(fs::read(entry).unwrap(), *bytes);
            }
        }
        fs::remove_dir(&parent_path).unwrap();
        fs::rename(backup, &parent_path).unwrap();
        write_all_ocean(&landtype);
        assert!(earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).is_err());
        for (path, bytes) in &before {
            assert_eq!(fs::read(path).unwrap(), *bytes);
        }
        assert_eq!(fs::read_dir(&result_dir).unwrap().count(), before.len());
    }
}

#[test]
fn certified_regional_land_bbox_circle_and_wrapped_bbox_publish_scoped_tri_hex() {
    let root = temp_root("regional_land_shapes");
    let landtype = root.join("landtype.nc");
    write_landtype(&landtype);

    let mut global_meshes = BTreeMap::new();
    for mode_grid in ["tri", "hex"] {
        let path = root.join(format!("global_{mode_grid}.nml"));
        let contents = namelist(
            &root,
            &format!("regional_land_shapes_global_{mode_grid}"),
            6,
            1_000,
        )
        .replace("NL%mode_grid='hex'", &format!("NL%mode_grid='{mode_grid}'"));
        fs::write(&path, contents).unwrap();
        let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
        let mesh =
            earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(&run.output.output)
                .unwrap();
        global_meshes.insert(mode_grid, mesh);
    }

    let shapes = [
        (
            "bbox",
            "bbox",
            "inline:bbox:w=100,e=160,s=0,n=50".to_string(),
        ),
        (
            "circle",
            "circle",
            "inline:circle:lon=130,lat=25,radius_km=2500".to_string(),
        ),
        (
            "wrapped_bbox",
            "bbox",
            "inline:bbox:w=120,e=-120,s=-60,n=60".to_string(),
        ),
    ];
    let mut preservation_cases: Vec<(String, PathBuf, String, Vec<(PathBuf, Vec<u8>)>)> =
        Vec::new();

    for (shape_name, domain_kind, domain_source) in shapes {
        for mode_grid in ["tri", "hex"] {
            let case = format!("regional_land_{shape_name}_{mode_grid}");
            let path = root.join(format!("{case}.nml"));
            let contents = regional_land_namelist(
                &root,
                &case,
                &landtype,
                mode_grid,
                domain_kind,
                &domain_source,
            );
            fs::write(&path, &contents).unwrap();
            let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
                .unwrap_or_else(|error| {
                    panic!("{case} should publish scoped regional land: {error}")
                });
            let parent = run
                .raw_output
                .as_ref()
                .expect("regional CMRC publication must retain a durable global parent");
            assert_eq!(run.refinement_parent_gridfile(), parent.output);
            let parent_cell_count = assert_parent_gridfile_is_the_built_region(
                &parent.output,
                parent.lbx_points,
                mode_grid,
            );
            let certified = run.certified_run.as_ref().expect("CMRC record");
            assert!(certified.ready_marker.exists());
            assert!(certified.remap.is_none());
            assert!(certified
                .pre_export_remap
                .as_ref()
                .is_some_and(|path| path.exists()));
            let certificate: serde_json::Value =
                serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
            assert_eq!(certificate["geometry_scope"], "pre_export_region");
            assert_eq!(certificate["published_grid_remap_available"], false);
            assert_eq!(
                certificate["published_domain_geometry"]["cell_view"],
                mode_grid
            );
            if mode_grid == "tri" {
                assert_eq!(
                    certificate["published_domain_geometry"]["contract_pass"],
                    true
                );
            } else {
                assert_eq!(
                    certificate["published_domain_geometry"]["geometry_pass"],
                    true
                );
            }
            let resources: serde_json::Value =
                serde_json::from_slice(&fs::read(&certified.resources).unwrap()).unwrap();
            assert_eq!(
                resources["published_domain_topology"]["violations"],
                serde_json::json!([])
            );
            assert!(
                resources["published_domain_geometry"]["cells"]
                    .as_u64()
                    .unwrap()
                    > 0,
                "{case} selected no cells"
            );
            assert!(
                resources["published_domain_geometry"]["cells"]
                    .as_u64()
                    .unwrap()
                    < parent_cell_count as u64,
                "{case} must be a proper regional subset of {parent_cell_count} parent {mode_grid} cells"
            );
            assert_published_centers_inside_domain(
                &run.output.output,
                mode_grid,
                domain_kind,
                &domain_source,
            );

            if mode_grid == "tri" {
                assert_eq!(certificate["published_grid_is_certified_face_subset"], true);
                assert_eq!(
                    certificate["published_grid_is_certified_dual_cell_subset"],
                    false
                );
                let regional = earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(
                    &run.output.output,
                )
                .unwrap();
                let lineages = earthmesh_cli::grid_quality_pipeline::read_gridfile_cell_lineages(
                    &run.output.output,
                )
                .unwrap();
                assert_regional_triangles_are_whole_global_subset(
                    &regional,
                    &lineages,
                    &parent_mesh(&run),
                );
            } else {
                assert_eq!(
                    certificate["published_grid_is_certified_dual_cell_subset"],
                    true
                );
                assert_eq!(
                    certificate["published_domain_geometry"]["whole_cell_lineage_verified"],
                    true
                );
                let grid = earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(
                    &run.output.output,
                )
                .unwrap();
                let physical_counts = grid
                    .n_w
                    .iter()
                    .copied()
                    .filter(|count| *count > 0)
                    .collect::<Vec<_>>();
                assert!(!physical_counts.is_empty());
                assert!(
                    physical_counts.iter().all(|count| (5..=7).contains(count)),
                    "{case} published HEX cells outside 5..=7: {physical_counts:?}"
                );
            }

            if matches!(shape_name, "bbox" | "circle") && mode_grid == "hex" {
                let result_dir = run.output.output.parent().unwrap().to_path_buf();
                preservation_cases.push((
                    shape_name.to_string(),
                    path.clone(),
                    contents.clone(),
                    snapshot_result_dir(&result_dir),
                ));
            }
        }
    }

    assert_eq!(preservation_cases.len(), 2);
    for (shape_name, path, original_contents, snapshot) in &preservation_cases {
        let tiny = match shape_name.as_str() {
            "bbox" => original_contents.replace(
                "inline:bbox:w=100,e=160,s=0,n=50",
                "inline:bbox:w=130,e=130.001,s=25,n=25.001",
            ),
            "circle" => original_contents.replace(
                "inline:circle:lon=130,lat=25,radius_km=2500",
                "inline:circle:lon=130,lat=25,radius_km=0.001",
            ),
            other => panic!("unexpected preservation case {other}"),
        };
        fs::write(path, tiny).unwrap();
        assert!(
            earthmesh_cli::run_refine_pipeline_namelist(path, &root, 1_000, None).is_err(),
            "tiny {shape_name} regional land selection must fail closed"
        );
        assert_snapshot_unchanged(snapshot);
        fs::write(path, original_contents).unwrap();
    }

    write_all_ocean(&landtype);
    for (shape_name, path, _, snapshot) in &preservation_cases {
        assert!(
            earthmesh_cli::run_refine_pipeline_namelist(path, &root, 1_000, None).is_err(),
            "all-ocean {shape_name} regional land selection must fail closed"
        );
        assert_snapshot_unchanged(snapshot);
    }
}

#[test]
fn certified_regional_unmasked_bbox_circle_close_publish_scoped_tri_hex() {
    let root = temp_root("regional_unmasked_shapes");
    let close = root.join("domain.nml");
    write_close_domain(&close);
    let shapes = [
        (
            "bbox",
            "bbox",
            "inline:bbox:w=100,e=160,s=0,n=50".to_string(),
        ),
        (
            "circle",
            "circle",
            "inline:circle:lon=130,lat=25,radius_km=2500".to_string(),
        ),
        ("close", "close", close.display().to_string()),
    ];
    let targets = [
        ("earthmesh", "tri", "CoLM"),
        ("earthmesh", "hex", "CoLM"),
        ("atmosmesh", "tri", "CoLM"),
        ("atmosmesh", "hex", "MPAS"),
    ];
    let mut rollback_case: Option<(PathBuf, String, Vec<(PathBuf, Vec<u8>)>)> = None;

    for (shape_name, domain_kind, domain_source) in shapes {
        for (mesh_type, mode_grid, output_format) in targets {
            let case = format!("regional_unmasked_{mesh_type}_{shape_name}_{mode_grid}");
            let path = root.join(format!("{case}.nml"));
            let contents = regional_unmasked_namelist(
                &root,
                &case,
                mesh_type,
                mode_grid,
                output_format,
                domain_kind,
                &domain_source,
            );
            fs::write(&path, &contents).unwrap();
            let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
                .unwrap_or_else(|error| {
                    panic!("{case} should publish scoped unmasked regional mesh: {error}")
                });
            let parent = run
                .raw_output
                .as_ref()
                .expect("regional CMRC publication must retain a durable global parent");
            assert_eq!(run.refinement_parent_gridfile(), parent.output);
            let parent_cell_count = assert_parent_gridfile_is_the_built_region(
                &parent.output,
                parent.lbx_points,
                mode_grid,
            );
            let certified = run.certified_run.as_ref().expect("CMRC record");
            assert!(certified.ready_marker.exists());
            assert!(certified.remap.is_none());
            assert!(certified
                .pre_export_remap
                .as_ref()
                .is_some_and(|path| path.exists()));
            let certificate: serde_json::Value =
                serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
            assert_eq!(certificate["geometry_scope"], "pre_export_region");
            assert_eq!(certificate["published_grid_remap_available"], false);
            assert_eq!(
                certificate["published_domain_geometry"]["cell_view"],
                mode_grid
            );
            let resources: serde_json::Value =
                serde_json::from_slice(&fs::read(&certified.resources).unwrap()).unwrap();
            assert!(resources["landtype_masked_cells"].is_null());
            assert!(resources["landtype_kept_cells"].is_null());
            assert_eq!(resources["remap_scope"], "pre_export_region_voronoi");
            assert_eq!(resources["published_grid_remap_available"], false);
            assert_eq!(
                resources["published_domain_topology"]["violations"],
                serde_json::json!([])
            );
            let selected_cells = resources["published_domain_geometry"]["cells"]
                .as_u64()
                .unwrap();
            assert!(selected_cells > 0, "{case} selected no cells");
            assert!(
                selected_cells < parent_cell_count as u64,
                "{case} must be a proper regional subset of {parent_cell_count} parent {mode_grid} cells"
            );
            assert_published_centers_inside_domain(
                &run.output.output,
                mode_grid,
                domain_kind,
                &domain_source,
            );
            let manifest: serde_json::Value =
                serde_json::from_slice(&fs::read(&certified.manifest).unwrap()).unwrap();
            assert_eq!(
                manifest["regional_parent_gridfile"],
                parent.output.display().to_string()
            );
            assert!(manifest["remap"].is_null());
            assert_eq!(
                manifest["pre_export_remap"],
                certified
                    .pre_export_remap
                    .as_ref()
                    .unwrap()
                    .display()
                    .to_string()
            );

            let regional = earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(
                &run.output.output,
            )
            .unwrap();
            let global =
                earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(&parent.output)
                    .unwrap();
            let lineages = earthmesh_cli::grid_quality_pipeline::read_gridfile_cell_lineages(
                &run.output.output,
            )
            .unwrap();
            if mode_grid == "tri" {
                assert_eq!(certificate["published_grid_is_certified_face_subset"], true);
                assert_eq!(
                    certificate["published_grid_is_certified_dual_cell_subset"],
                    false
                );
                assert_eq!(
                    certificate["published_domain_geometry"]["contract_pass"],
                    true
                );
                assert_regional_triangles_are_whole_global_subset(&regional, &lineages, &global);
            } else {
                assert_eq!(
                    certificate["published_grid_is_certified_face_subset"],
                    false
                );
                assert_eq!(
                    certificate["published_grid_is_certified_dual_cell_subset"],
                    true
                );
                assert_eq!(
                    certificate["published_domain_geometry"]["geometry_pass"],
                    true
                );
                assert_eq!(
                    certificate["published_domain_geometry"]["whole_cell_lineage_verified"],
                    true
                );
                assert_regional_hex_cells_are_whole_global_subset(&regional, &lineages, &global);
                let grid = earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(
                    &run.output.output,
                )
                .unwrap();
                let context = earthmesh_cli::mpas_gridfile_context::read_mpas_gridfile_context(
                    &run.output.output,
                )
                .unwrap()
                .expect("regional HEX output must retain MPAS width context");
                assert_eq!(context.cellwidth_km.len(), grid.w_lon.len());
                assert_eq!(context.base_nxp, 6);
            }

            let result_dir = run.output.output.parent().unwrap();
            let legacy_global_mpas = result_dir.join("MPASOUT_NXP0006_global.nc4");
            if mesh_type == "atmosmesh" && mode_grid == "hex" {
                assert!(!legacy_global_mpas.exists());
                if let Some(mpas) = resources["mpas"].as_object() {
                    let mesh = PathBuf::from(mpas["mesh"].as_str().unwrap());
                    let graph = PathBuf::from(mpas["graph_info"].as_str().unwrap());
                    assert!(mesh.exists(), "{case} MPAS mesh missing");
                    assert!(graph.exists(), "{case} MPAS graph missing");
                    assert!(
                        !mesh
                            .file_name()
                            .unwrap()
                            .to_string_lossy()
                            .contains("_global"),
                        "{case} must not label a regional MPAS artifact as global"
                    );
                    assert_mpas_unit_sphere(&mesh);
                    assert_graph_header_matches_mesh(&graph, &mesh);
                }
            } else {
                assert!(resources["mpas"].is_null());
                assert!(!legacy_global_mpas.exists());
            }

            if rollback_case.is_none()
                && mesh_type == "earthmesh"
                && mode_grid == "hex"
                && shape_name == "bbox"
            {
                rollback_case = Some((
                    path.clone(),
                    contents.clone(),
                    snapshot_result_dir(result_dir),
                ));
            }
        }
    }

    let (path, original_contents, snapshot) = rollback_case.expect("earth hex bbox rollback case");
    fs::write(
        &path,
        original_contents.replace(
            "inline:bbox:w=100,e=160,s=0,n=50",
            "inline:bbox:w=130,e=130.001,s=25,n=25.001",
        ),
    )
    .unwrap();
    assert!(
        earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).is_err(),
        "empty unmasked regional selection must fail closed"
    );
    assert_snapshot_unchanged(&snapshot);
}

#[test]
fn certified_regional_any_bbox_unions_publish_deduped_whole_cells() {
    let root = temp_root("regional_any_bbox");
    let landtype = root.join("landtype.nc");
    write_landtype(&landtype);
    let boxes = BTreeMap::from([
        ("west", (100.0, 140.0, 0.0, 35.0)),
        ("east", (145.0, 175.0, 10.0, 45.0)),
        ("overlap", (120.0, 160.0, 15.0, 50.0)),
    ]);
    for (name, bbox) in &boxes {
        write_bbox_domain(&root.join(format!("{name}.nml")), &[*bbox]);
    }
    let union_specs = [
        ("disjoint", vec!["west", "east"]),
        ("overlap", vec!["west", "overlap"]),
        ("duplicate", vec!["west", "west"]),
        ("reordered", vec!["east", "west"]),
    ];
    let targets = [
        ("earthmesh", "tri", None),
        ("earthmesh", "hex", None),
        ("atmosmesh", "tri", None),
        ("atmosmesh", "hex", None),
        ("landmesh", "tri", Some(landtype.as_path())),
        ("landmesh", "hex", Some(landtype.as_path())),
    ];
    let mut rollback_case: Option<(PathBuf, PathBuf, Vec<(PathBuf, Vec<u8>)>)> = None;

    for (mesh_type, mode_grid, landtype) in targets {
        let mut single_ids = BTreeMap::new();
        for name in boxes.keys() {
            let case = format!("regional_any_{mesh_type}_{mode_grid}_single_{name}");
            let path = root.join(format!("{case}.nml"));
            let domain = root.join(format!("{name}.nml"));
            fs::write(
                &path,
                regional_any_namelist(&root, &case, landtype, mesh_type, mode_grid, &domain),
            )
            .unwrap();
            let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
                .unwrap_or_else(|error| panic!("{case} single member should publish: {error}"));
            assert!(
                run.certified_run.as_ref().unwrap().ready_marker.exists(),
                "{case} missing ready marker"
            );
            single_ids.insert(
                *name,
                published_cell_positions(&run.output.output, mode_grid),
            );
        }

        let mut disjoint_ids: Option<BTreeSet<(u64, u64)>> = None;
        for (variant, members) in &union_specs {
            let case = format!("regional_any_{mesh_type}_{mode_grid}_{variant}");
            let domain = root.join(format!("{case}_bbox.nml"));
            let bboxes = members
                .iter()
                .map(|name| *boxes.get(name).unwrap())
                .collect::<Vec<_>>();
            write_bbox_domain(&domain, &bboxes);
            let path = root.join(format!("{case}.nml"));
            let contents =
                regional_any_namelist(&root, &case, landtype, mesh_type, mode_grid, &domain);
            fs::write(&path, &contents).unwrap();
            let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
                .unwrap_or_else(|error| panic!("{case} union should publish: {error}"));
            let parent = run
                .raw_output
                .as_ref()
                .expect("regional union must retain a durable regional parent");
            let parent_cell_count = assert_parent_gridfile_is_the_built_region(
                &parent.output,
                parent.lbx_points,
                mode_grid,
            );
            let certified = run.certified_run.as_ref().expect("CMRC record");
            assert!(certified.ready_marker.exists());
            assert!(certified.remap.is_none());
            assert!(certified
                .pre_export_remap
                .as_ref()
                .is_some_and(|path| path.exists()));
            let certificate: serde_json::Value =
                serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
            let resources: serde_json::Value =
                serde_json::from_slice(&fs::read(&certified.resources).unwrap()).unwrap();
            assert_eq!(certificate["geometry_scope"], "pre_export_region");
            assert_eq!(resources["remap_scope"], "pre_export_region_voronoi");
            assert_eq!(
                resources["published_domain_geometry"]["cell_view"],
                mode_grid
            );
            let selected_cells = resources["published_domain_geometry"]["cells"]
                .as_u64()
                .unwrap();
            assert!(selected_cells > 0, "{case} selected no cells");
            assert!(
                selected_cells < parent_cell_count as u64,
                "{case} must be a proper regional subset"
            );
            let expected = members
                .iter()
                .flat_map(|name| single_ids.get(name).unwrap().iter().copied())
                .collect::<BTreeSet<_>>();
            let actual = published_cell_positions(&run.output.output, mode_grid);
            assert_eq!(
                actual.len() as u64,
                selected_cells,
                "{case} published two cells at one place"
            );
            assert_eq!(
                actual, expected,
                "{case} must publish exactly the de-duplicated union of separately cropped members"
            );
            let regional = earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(
                &run.output.output,
            )
            .unwrap();
            let global =
                earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(&parent.output)
                    .unwrap();
            let lineages = earthmesh_cli::grid_quality_pipeline::read_gridfile_cell_lineages(
                &run.output.output,
            )
            .unwrap();
            if mode_grid == "tri" {
                assert_eq!(certificate["published_grid_is_certified_face_subset"], true);
                assert_eq!(
                    certificate["published_grid_is_certified_dual_cell_subset"],
                    false
                );
                assert_regional_triangles_are_whole_global_subset(&regional, &lineages, &global);
            } else {
                assert_eq!(
                    certificate["published_grid_is_certified_face_subset"],
                    false
                );
                assert_eq!(
                    certificate["published_grid_is_certified_dual_cell_subset"],
                    true
                );
                assert_eq!(
                    certificate["published_domain_geometry"]["whole_cell_lineage_verified"],
                    true
                );
                assert_regional_hex_cells_are_whole_global_subset(&regional, &lineages, &global);
                let grid = earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(
                    &run.output.output,
                )
                .unwrap();
                let physical_counts = grid
                    .n_w
                    .iter()
                    .copied()
                    .filter(|count| *count > 0)
                    .collect::<Vec<_>>();
                assert!(
                    physical_counts.iter().all(|count| (5..=7).contains(count)),
                    "{case} published HEX cells outside 5..=7: {physical_counts:?}"
                );
            }
            if *variant == "disjoint" {
                disjoint_ids = Some(actual.clone());
            } else if *variant == "reordered" {
                assert_eq!(
                    &actual,
                    disjoint_ids
                        .as_ref()
                        .expect("disjoint case runs before reordered"),
                    "{case} changed disjoint union order"
                );
            }
            if rollback_case.is_none() && mesh_type == "earthmesh" && mode_grid == "hex" {
                rollback_case = Some((
                    path.clone(),
                    domain.clone(),
                    snapshot_result_dir(run.output.output.parent().unwrap()),
                ));
            }
        }
    }

    let (path, domain, snapshot) = rollback_case.expect("earth hex union rollback case");
    write_bbox_domain(
        &domain,
        &[
            (130.0, 130.001, 25.0, 25.001),
            (130.0, 130.001, 25.0, 25.001),
        ],
    );
    assert!(
        earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).is_err(),
        "empty regional union must fail closed"
    );
    assert_snapshot_unchanged(&snapshot);
}

#[test]
fn certified_regional_ocean_any_remains_rejected_without_publication() {
    let root = temp_root("regional_ocean_any_reject");
    let landtype = root.join("ocean.nc");
    write_all_ocean(&landtype);
    let domain = root.join("two_domains.nml");
    write_bbox_domain(
        &domain,
        &[(100.0, 130.0, 0.0, 30.0), (140.0, 160.0, 20.0, 50.0)],
    );
    let path = root.join("cmrc.nml");
    let contents = namelist(&root, "regional_ocean_any_reject", 6, 1_000)
        .replace("NL%mesh_type='earthmesh'", "NL%mesh_type='oceanmesh'")
        .replace("NL%mode_grid='hex'", "NL%mode_grid='tri'")
        .replace("NL%output_format='CoLM'", "NL%output_format='FVCOM'")
        .replace(
            "NL%landtype_file='none'",
            &format!("NL%landtype_file='{}'", landtype.display()),
        )
        .replace(
            "NL%mask_domain_global=.true.",
            &format!(
                "NL%mask_domain_global=.false.\n  NL%mask_domain_type='bbox'\n  NL%mask_domain_fprefix='{}'",
                domain.display()
            ),
        );
    fs::write(&path, contents).unwrap();

    let error = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect_err("ocean Any must remain fail-closed");
    assert_eq!(error.kind(), std::io::ErrorKind::Unsupported);
    assert!(error.to_string().contains(CMRC_REGIONAL_SUPPORT_ERROR));
    let result = root.join("regional_ocean_any_reject/result");
    assert!(!result.join("certified_ready").exists());
    assert!(!result.join("gridfile_NXP0006_tri_oceanmesh.nc4").exists());
}

#[test]
fn reverse_mode_publishes_a_dqx_mixed_level_mesh() {
    let root = temp_root("mixed_reverse");
    let sources = root.join("sources");
    fs::create_dir_all(&sources).unwrap();
    let prefix = sources.join("hotspot");
    earthmesh_cli::circle_close_mask_io::write_circle_mask_netcdf(
        sources.join("hotspot_001.nc4"),
        &earthmesh_cli::circle_close_mask_io::CircleMask {
            refine_degree: 1,
            points: vec![earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 }],
            radius_km: vec![800.0],
        },
    )
    .unwrap();
    let path = root.join("cmrc.nml");
    let namelist = specified_circle_namelist(&root, "mixed_reverse", &prefix)
        .replace("safe_mother_only", "reverse_coarsening")
        .replace(
            "NL%delivery='coupled'",
            "NL%delivery='coupled'\n  NL%angle_contract='domain_quality_38_to_82_v1'",
        )
        .replace("NL%search_budget=100", "NL%search_budget=4000");
    fs::write(&path, namelist).unwrap();

    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let certified = run.certified_run.unwrap();
    assert_eq!(certified.initial_mother_subdivision, 6);
    assert_eq!(certified.mother_subdivision, 6);
    assert_eq!(certified.initial_mother_cells, 720);
    assert!(certified.mother_cells < certified.initial_mother_cells);
    assert!(certified.removed_vertices > 0);
    assert!(certified.removed_faces > 0);
    assert!(certified.fulfillment.mixed_levels_delivered);
    assert!(certified.fulfillment.components_committed > 0);
    assert_eq!(certified.topology_errors, 0);
    assert_eq!(certified.dual_errors, 0);
    assert_eq!(certified.physical_residuals, 0);
    assert_eq!(certified.balance_residuals, 0);
    assert_eq!(certified.remap_closure_errors, 0);

    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(certified.certificate).unwrap()).unwrap();
    assert_eq!(
        certificate["coarsening_strategy"],
        "elastic_component_epochs"
    );
    assert_eq!(certificate["angle_contract"], "domain_quality_38_to_82_v1");
    assert_eq!(
        certificate["dqx_execution_status"],
        "geometry_contract_only"
    );
    assert!(certificate["geometry"]["minimum_angle_deg"]
        .as_f64()
        .is_some_and(|angle| angle >= 38.0));
    assert!(certificate["geometry"]["maximum_angle_deg"]
        .as_f64()
        .is_some_and(|angle| angle <= 82.0));
    let resources: serde_json::Value =
        serde_json::from_slice(&fs::read(certified.resources).unwrap()).unwrap();
    let layers = &certificate["requirement_layers"];
    assert_eq!(*layers, resources["requirement_layers"]);
    assert_eq!(layers["raw_source_raster"]["status"], "available");
    assert_eq!(
        layers["graph_scheduling_target"]["histogram"],
        certificate["elastic_component_epochs"]["requested_histogram"]
    );
    assert_eq!(
        layers["graph_scheduling_target"]["gradation_rings_per_level"],
        3
    );
    let count = |hist: &serde_json::Value| {
        hist.as_object()
            .unwrap()
            .values()
            .map(|v| v.as_u64().unwrap())
            .sum::<u64>()
    };
    assert_eq!(
        count(&layers["effective_source_raster"]["histogram"]),
        720 * 360
    );
    assert_eq!(count(&layers["raw_source_raster"]["histogram"]), 720 * 360);
    assert_eq!(
        count(&layers["graph_scheduling_target"]["histogram"]),
        certificate["elastic_component_epochs"]["aggregate"]["initial_vertices"]
            .as_u64()
            .unwrap()
    );
    assert_eq!(certificate["delivered_level_min"], 0);
    assert_eq!(certificate["delivered_level_max"], 1);
    assert!(
        certificate["elastic_component_epochs"]["aggregate"]["components_committed"]
            .as_u64()
            .unwrap()
            > 0
    );
    assert!(certificate["coarsening"]["removed_faces"]
        .as_u64()
        .is_some_and(|removed| removed > 0));
    assert_eq!(
        certificate["physical_balance_scope"],
        "final_voronoi_cells_exact_raster_overlap"
    );
    let gridfile =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(&run.output.output)
            .unwrap();
    assert_eq!(gridfile.w_refine_level.len(), gridfile.w_lon.len());
    assert_eq!(gridfile.m_refine_level.len(), gridfile.m_lon.len());
    assert!(gridfile.w_refine_level.contains(&0));
    assert!(gridfile.w_refine_level.contains(&1));
}

#[test]
fn mixed_reverse_coarsening_with_namelist_dual_repair_coupled_certifies() {
    let root = temp_root("mixed_reverse_dual_coupled");
    let sources = root.join("sources");
    fs::create_dir_all(&sources).unwrap();
    let prefix = sources.join("hotspot");
    earthmesh_cli::circle_close_mask_io::write_circle_mask_netcdf(
        sources.join("hotspot_001.nc4"),
        &earthmesh_cli::circle_close_mask_io::CircleMask {
            refine_degree: 1,
            points: vec![earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 }],
            radius_km: vec![800.0],
        },
    )
    .unwrap();
    let path = root.join("cmrc.nml");
    let custom_quality = "\n&quality\n  NL%aspect_ratio_warn = 3.5\n  NL%cell_edge_cv_warn = 0.32\n  NL%max_adjacent_resolution_ratio_warn = 1.98\n  NL%angle_deviation_warn_deg = 30.0\n/\n";
    let namelist = format!(
        "{}{}",
        specified_circle_namelist(&root, "mixed_reverse_dual_coupled", &prefix)
            .replace("safe_mother_only", "reverse_coarsening")
            .replace(
                "NL%delivery='coupled'",
                "NL%delivery='coupled'\n  NL%angle_contract='domain_quality_38_to_82_v1'\n  NL%dual_repair='coupled'",
            )
            .replace("NL%search_budget=100", "NL%search_budget=4000"),
        custom_quality
    );
    fs::write(&path, namelist).unwrap();

    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let certified = run.certified_run.unwrap();
    assert!(certified.fulfillment.mixed_levels_delivered);
    assert!(certified.fulfillment.components_committed > 0);
    assert_eq!(certified.topology_errors, 0);
    assert_eq!(certified.dual_errors, 0);
    assert_eq!(certified.physical_residuals, 0);
    assert_eq!(certified.balance_residuals, 0);
    assert_eq!(certified.remap_closure_errors, 0);

    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(&certified.certificate).unwrap()).unwrap();
    assert_eq!(certificate["dual_repair"]["mode"], "coupled");
    assert_eq!(certificate["dual_repair"]["topology_lookahead"], true);

    let gridfile =
        earthmesh_cli::grid_quality_pipeline::read_gridfile_mesh_points(&run.output.output)
            .unwrap();
    let hex_input =
        earthmesh_cli::grid_quality_pipeline::quality_input_from_gridfile_hex_native(&gridfile)
            .unwrap();
    let thresholds = earthmesh_quality::QualityThresholds {
        aspect_ratio_warn: 3.5,
        cell_edge_cv_warn: 0.32,
        max_adjacent_resolution_ratio_warn: 1.98,
        angle_deviation_warn_deg: 30.0,
        ..earthmesh_quality::QualityThresholds::default()
    };
    let report = earthmesh_quality::compute(&hex_input, &thresholds);
    assert!(
        report.geometry.aspect_ratio.max <= thresholds.aspect_ratio_warn,
        "aspect_ratio_max={} exceeds {}",
        report.geometry.aspect_ratio.max,
        thresholds.aspect_ratio_warn
    );
    assert!(
        report.geometry.cell_edge_length_cv.max <= thresholds.cell_edge_cv_warn,
        "cell_edge_length_cv_max={} exceeds {}",
        report.geometry.cell_edge_length_cv.max,
        thresholds.cell_edge_cv_warn
    );
}

#[test]
fn close_requirement_sources_are_order_invariant_and_artifact_deterministic() {
    let root = temp_root("close_sources");
    let sources = root.join("sources");
    fs::create_dir_all(&sources).unwrap();
    let points = [
        earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 },
        earthmesh_cli::coordinate_types::LonLatPoint { lon: 5.0, lat: 0.0 },
    ];
    for (name, points) in [("forward", points), ("reverse", [points[1], points[0]])] {
        let prefix = sources.join(name);
        earthmesh_cli::circle_close_mask_io::write_circle_mask_netcdf(
            sources.join(format!("{name}_001.nc4")),
            &earthmesh_cli::circle_close_mask_io::CircleMask {
                refine_degree: 1,
                points: points.to_vec(),
                radius_km: vec![800.0; points.len()],
            },
        )
        .unwrap();
        let path = root.join(format!("{name}.nml"));
        fs::write(&path, specified_circle_namelist(&root, name, &prefix)).unwrap();
        let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
        let certified = run.certified_run.unwrap();
        assert_eq!(certified.chosen_level, 1);
        assert_eq!(certified.physical_residuals, 0);
        assert_eq!(certified.balance_residuals, 0);
    }
    let forward = root.join("forward/result");
    let reverse = root.join("reverse/result");
    assert_eq!(
        fs::read(forward.join("certified_safe_fallback_certificate.json")).unwrap(),
        fs::read(reverse.join("certified_safe_fallback_certificate.json")).unwrap()
    );
    assert_eq!(
        fs::read(forward.join("certified_safe_fallback_remap.csv")).unwrap(),
        fs::read(reverse.join("certified_safe_fallback_remap.csv")).unwrap()
    );
}

#[test]
fn reverse_mode_rejects_a_specified_circle_missed_by_hfield_samples() {
    let root = temp_root("sub_raster_specified_circle");
    let circles =
        std::path::Path::new("inline:circles:lon=90,lat=0,radius_km=800;lon=0,lat=0,radius_km=1");
    let path = root.join("cmrc.nml");
    fs::write(
        &path,
        specified_circle_namelist(&root, "sub_raster_specified_circle", circles)
            .replace("safe_mother_only", "reverse_coarsening"),
    )
    .unwrap();

    let error = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None)
        .expect_err("a second, unsampled circle must not be certified by the first");
    assert!(
        error.to_string().contains("CriterionNotCertifiable")
            && error.to_string().contains("HField sample centers"),
        "{error}"
    );
    assert!(!root
        .join("sub_raster_specified_circle/result/certified_ready")
        .exists());

    fs::write(
        &path,
        specified_circle_namelist(&root, "sub_raster_specified_circle", circles),
    )
    .unwrap();
    let safe = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    assert!(safe.certified_run.unwrap().ready_marker.exists());
}

#[test]
fn tri_hex_and_coupled_delivery_share_one_certified_primal_dual_mesh() {
    let root = temp_root("delivery_modes");
    let mut artifacts = Vec::new();
    let mut mesh_counts = Vec::new();
    for (case, mode_grid, delivery) in [
        ("delivery_tri", "tri", "tri"),
        ("delivery_hex", "hex", "hex"),
        ("delivery_coupled", "hex", "coupled"),
    ] {
        let contents = namelist(&root, case, 3, 1_000)
            .replace("NL%mode_grid='hex'", &format!("NL%mode_grid='{mode_grid}'"))
            .replace(
                "NL%delivery='coupled'",
                &format!("NL%delivery='{delivery}'"),
            );
        let path = root.join(format!("{case}.nml"));
        fs::write(&path, contents).unwrap();
        let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
        let certified = run.certified_run.unwrap();
        let mesh =
            earthmesh_cli::unstructured_mesh_io::read_unstructured_mesh_netcdf(&run.output.output)
                .unwrap();
        mesh_counts.push((mesh.m_points.len(), mesh.w_points.len()));
        let manifest: serde_json::Value =
            serde_json::from_slice(&fs::read(&certified.manifest).unwrap()).unwrap();
        assert_eq!(manifest["delivery"], delivery);
        artifacts.push((
            fs::read(certified.certificate).unwrap(),
            fs::read(certified.remap.unwrap()).unwrap(),
        ));
    }
    assert!(artifacts
        .windows(2)
        .all(|pair| pair[0].0 == pair[1].0 && pair[0].1 == pair[1].1));
    assert!(mesh_counts.windows(2).all(|pair| pair[0] == pair[1]));
}

#[test]
fn certified_regional_unimplemented_views_and_boundaries_fail_closed() {
    let root = temp_root("regional_unsupported");
    let landtype = root.join("ocean.nc");
    write_all_ocean(&landtype);
    let close = root.join("domain.nml");
    write_close_domain(&close);
    for (case, view, kind, source) in [
        ("hex_close", "hex", "close", close.display().to_string()),
        (
            "hex_bbox",
            "hex",
            "bbox",
            "inline:bbox:w=100,e=160,s=0,n=50".to_string(),
        ),
    ] {
        let path = root.join(format!("{case}.nml"));
        let contents = namelist(&root, case, 3, 1_000)
            .replace("NL%mesh_type='earthmesh'", "NL%mesh_type='oceanmesh'")
            .replace("NL%mode_grid='hex'", &format!("NL%mode_grid='{view}'"))
            .replace("NL%output_format='CoLM'", "NL%output_format='FVCOM'")
            .replace("NL%mask_domain_global=.true.", &format!("NL%mask_domain_global=.false.\nNL%mask_domain_type='{kind}'\nNL%mask_domain_fprefix='{source}'"))
            .replace("NL%landtype_file='none'", &format!("NL%landtype_file='{}'", landtype.display()));
        fs::write(&path, contents).unwrap();
        let error =
            earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap_err();
        assert_eq!(error.kind(), std::io::ErrorKind::Unsupported);
        assert!(error.to_string().contains(CMRC_REGIONAL_SUPPORT_ERROR));
        assert!(!root.join(case).join("result/certified_ready").exists());
    }
}

#[test]
fn certified_subraster_requirement_reports_the_conservative_bound_separately() {
    let root = temp_root("subraster_layers");
    let prefix = root.join("tiny");
    let landtype = root.join("ocean.nc");
    write_all_ocean(&landtype);
    earthmesh_cli::circle_close_mask_io::write_circle_mask_netcdf(
        root.join("tiny_001.nc4"),
        &earthmesh_cli::circle_close_mask_io::CircleMask {
            refine_degree: 1,
            points: vec![earthmesh_cli::coordinate_types::LonLatPoint { lon: 0.0, lat: 0.0 }],
            radius_km: vec![0.001],
        },
    )
    .unwrap();
    let path = root.join("cmrc.nml");
    // Exercise both region loaders; neither may call the fallback an expanded footprint.
    for calculated in [false, true] {
        let mut text = specified_circle_namelist(&root, "subraster_layers", &prefix);
        if calculated {
            text = text
                .replace("RL%refine_cal=.false.", "")
                .replace("refine_spc", "refine_cal")
                .replace("max_iter_spc", "max_iter_cal")
                .replace(
                    "RL%max_iter_cal=1",
                    "RL%max_iter_cal=1\n RL%refine_num_landtypes=.true.\n RL%th_num_landtypes=100",
                )
                .replace(
                    "NL%landtype_file='none'",
                    &format!("NL%landtype_file='{}'", landtype.display()),
                );
        }
        fs::write(&path, text).unwrap();
        let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
        let certified = run.certified_run.unwrap();
        let certificate: serde_json::Value =
            serde_json::from_slice(&fs::read(certified.certificate).unwrap()).unwrap();
        let layers = &certificate["requirement_layers"];
        assert_eq!(
            layers["raw_source_raster"]["histogram"],
            if calculated {
                serde_json::Value::Null
            } else {
                serde_json::json!({"0": 259200})
            }
        );
        assert_eq!(
            layers["effective_source_raster"]["histogram"],
            serde_json::json!({"1": 259200})
        );
        assert_eq!(
            layers["effective_source_raster"]["conservative_global_bound"],
            true
        );
        assert_eq!(
            layers["effective_source_raster"]["raised_samples_over_raw"],
            if calculated {
                serde_json::Value::Null
            } else {
                serde_json::json!(259200)
            }
        );
        assert_eq!(certified.physical_residuals, 0);
        assert_eq!(certified.chosen_level, 1);
    }
}

#[test]
fn certified_hydro_requirement_does_not_publish_partial_raw_provenance() {
    let root = temp_root("hydro_layers");
    let cells = root.join("cells.geojson");
    let levels = root.join("levels.json");
    fs::write(&cells, r#"{"type":"FeatureCollection","features":[{"type":"Feature","properties":{"center_lon":0,"center_lat":0},"geometry":{"type":"Polygon","coordinates":[[[-2,-2],[2,-2],[2,2],[-2,2],[-2,-2]]]}}]}"#).unwrap();
    fs::write(&levels, r#"{"kind":"earthmesh_refinement_plan","total_cells":1,"cells":[{"cell":0,"target_level":1}]}"#).unwrap();
    let path = root.join("cmrc.nml");
    fs::write(&path, format!(
        "{}\n&hfield\n NL%hfield_nlon=36\n NL%hfield_nlat=18\n NL%hfield_target_cells_geojson='{}'\n NL%hfield_target_levels_json='{}'\n/\n",
        namelist(&root, "hydro_layers", 3, 1_000), cells.display(), levels.display(),
    )).unwrap();
    let run = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 1_000, None).unwrap();
    let certified = run.certified_run.unwrap();
    let certificate: serde_json::Value =
        serde_json::from_slice(&fs::read(certified.certificate).unwrap()).unwrap();
    let layers = &certificate["requirement_layers"];
    assert_eq!(
        layers["raw_source_raster"]["status"],
        "unavailable_threshold_or_hydro"
    );
    assert!(layers["raw_source_raster"]["histogram"].is_null());
    assert!(layers["effective_source_raster"]["raised_samples_over_raw"].is_null());
    assert_eq!(layers["policy"], "effective_raster_remains_hard");
    assert_eq!(certified.physical_residuals, 0);
    assert_eq!(certified.chosen_level, 1);
}

#[test]
fn non_method_c_backends_reject_active_lepp_owners_before_generation() {
    for backend in ["certified", "red_green"] {
        for (owner, section) in [
            (
                "adaptive_hybrid",
                "&method_c\n NL%algorithm='lepp_delaunay'\n/\n",
            ),
            (
                "post_quality",
                "&quality\n NL%lepp_post_quality=.true.\n/\n",
            ),
        ] {
            let case = format!("wrong_owner_{backend}_{owner}");
            let root = temp_root(&case);
            let path = root.join("input.nml");
            let input = namelist(&root, &case, 1, 1_000).replace(
                "NL%refine_backend='certified'",
                &format!("NL%refine_backend='{backend}'"),
            );
            fs::write(&path, format!("{input}{section}")).unwrap();
            let error = earthmesh_cli::run_refine_pipeline_namelist(&path, &root, 10_000, None)
                .expect_err("active LEPP cannot be silently ignored by another backend");
            assert!(
                error
                    .to_string()
                    .contains("requires NL%refine_backend='method_c'"),
                "{case}: {error}"
            );
            assert_eq!(
                fs::read_dir(&root).unwrap().count(),
                1,
                "{case}: reject before workspace/grid generation"
            );
            fs::remove_dir_all(root).unwrap();
        }
    }
}
