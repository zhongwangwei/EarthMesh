use earthmesh_mesh::LonLatDegrees;
use earthmesh_refine_redgreen::get_sort_new_one_based;

fn ll(lon: f64, lat: f64) -> LonLatDegrees {
    LonLatDegrees::new(lon, lat)
}

#[test]
fn get_sort_new_walks_adjacent_triangles_from_first_degree_one_entry() {
    let num_dbx = 2;
    let n_triangles_on_cell = vec![0, 0, 3];
    let mut cells_on_triangle = vec![[0, 0, 0]; 6];
    cells_on_triangle[3] = [10, 11, 12];
    cells_on_triangle[4] = [12, 11, 13];
    cells_on_triangle[5] = [13, 11, 14];
    let mut triangle_points = vec![ll(0.0, 0.0); 6];
    triangle_points[5] = ll(0.0, 0.0);
    triangle_points[4] = ll(0.0, 1.0);
    triangle_points[3] = ll(1.0, 0.0);
    let mut triangles_on_cell = vec![vec![], vec![], vec![5, 3, 4]];

    get_sort_new_one_based(
        num_dbx,
        &n_triangles_on_cell,
        &cells_on_triangle,
        &triangle_points,
        &mut triangles_on_cell,
    )
    .expect("sort adjacent triangles like GetSortNew");

    assert_eq!(triangles_on_cell[2], vec![5, 4, 3]);
}

#[test]
fn get_sort_new_appends_unreachable_triangles_like_canonical_warning_fallback() {
    let num_dbx = 2;
    let n_triangles_on_cell = vec![0, 0, 3];
    let mut cells_on_triangle = vec![[0, 0, 0]; 7];
    cells_on_triangle[3] = [10, 11, 12];
    cells_on_triangle[4] = [12, 11, 13];
    cells_on_triangle[6] = [20, 21, 22];
    let mut triangle_points = vec![ll(0.0, 0.0); 7];
    triangle_points[3] = ll(0.0, 0.0);
    triangle_points[4] = ll(0.0, 1.0);
    triangle_points[6] = ll(1.0, 0.0);
    let mut triangles_on_cell = vec![vec![], vec![], vec![3, 4, 6]];

    get_sort_new_one_based(
        num_dbx,
        &n_triangles_on_cell,
        &cells_on_triangle,
        &triangle_points,
        &mut triangles_on_cell,
    )
    .expect("disconnected fallback preserves remaining input order");

    assert_eq!(triangles_on_cell[2], vec![3, 4, 6]);
}

#[test]
fn get_sort_new_reverses_clockwise_area_to_counterclockwise_order() {
    let num_dbx = 2;
    let n_triangles_on_cell = vec![0, 0, 3];
    let mut cells_on_triangle = vec![[0, 0, 0]; 6];
    cells_on_triangle[3] = [10, 11, 12];
    cells_on_triangle[4] = [12, 11, 13];
    cells_on_triangle[5] = [13, 11, 14];
    let mut triangle_points = vec![ll(0.0, 0.0); 6];
    triangle_points[3] = ll(0.0, 0.0);
    triangle_points[4] = ll(1.0, 0.0);
    triangle_points[5] = ll(0.0, 1.0);
    let mut triangles_on_cell = vec![vec![], vec![], vec![3, 4, 5]];

    get_sort_new_one_based(
        num_dbx,
        &n_triangles_on_cell,
        &cells_on_triangle,
        &triangle_points,
        &mut triangles_on_cell,
    )
    .expect("clockwise order is reversed");

    assert_eq!(triangles_on_cell[2], vec![5, 4, 3]);
}

#[test]
fn get_sort_new_maintains_uniform_winding_at_north_and_south_poles() {
    // Compare North Pole (cell 2) and South Pole (cell 3) pentagons both initially
    // ordered CCW in longitude (eastward around North Pole: 0 -> 72 -> 144 -> -144 -> -72;
    // eastward around South Pole: 0 -> 72 -> ... is CW viewed from outside!).
    let num_dbx = 3;
    let n_triangles_on_cell = vec![0, 0, 5, 5];
    let mut cells_on_triangle = vec![[0, 0, 0]; 12];
    for i in 0..5 {
        let next = (i + 1) % 5;
        cells_on_triangle[2 + i] = [2, 10 + i, 10 + next];
        cells_on_triangle[7 + i] = [3, 20 + i, 20 + next];
    }
    let mut triangle_points = vec![ll(0.0, 0.0); 12];
    let lons = [0.0, 72.0, 144.0, -144.0, -72.0];
    for (i, &lon) in lons.iter().enumerate() {
        triangle_points[2 + i] = ll(lon, 85.0);
        triangle_points[7 + i] = ll(lon, -85.0);
    }
    let mut triangles_on_cell = vec![vec![], vec![], vec![2, 3, 4, 5, 6], vec![7, 8, 9, 10, 11]];

    get_sort_new_one_based(
        num_dbx,
        &n_triangles_on_cell,
        &cells_on_triangle,
        &triangle_points,
        &mut triangles_on_cell,
    )
    .expect("sort North and South pole rings");

    // North Pole input 0->72->144->-144->-72 is CCW -> must be reversed to CW [2, 6, 5, 4, 3].
    // South Pole input 0->72->144->-144->-72 is already CW -> must stay [7, 8, 9, 10, 11].
    let signed_area = |ring: &[usize]| {
        let xyz = ring
            .iter()
            .map(|&t| earthmesh_mesh::lonlat_degrees_to_unit_xyz(triangle_points[t]))
            .collect::<Vec<_>>();
        earthmesh_mesh::spherical_polygon_signed_area_unit(&xyz).unwrap()
    };
    let north_area = signed_area(&triangles_on_cell[2]);
    let south_area = signed_area(&triangles_on_cell[3]);
    assert!(
        north_area < 0.0 && south_area < 0.0,
        "North ({north_area}) and South ({south_area}) poles must share the same CW winding"
    );
}
