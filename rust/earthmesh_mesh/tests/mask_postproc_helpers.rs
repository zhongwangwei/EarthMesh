use earthmesh_mesh::{
    boundary_closed_curves_one_based, boundary_connection_one_based,
    classify_boundary_orders_one_based, extract_unique_vertices_one_based,
    fill_vertex_only_ocean_contacts_one_based, finalize_mask_postproc_data_one_based,
    reindex_final_center_vertices_one_based, remove_isolated_ocean_one_based,
    renew_mask_postproc_data_one_based, renew_mask_postproc_domain_triangles_one_based,
    renew_mask_postproc_opposite_domain_triangles_one_based, sort_and_reindex_vertices,
    widen_narrow_waterway_one_based,
};

#[test]
fn extract_unique_vertices_preserves_canonical_placeholder_and_first_seen_order() {
    let center_neighbors = vec![
        vec![1, 1, 1, 1],
        vec![1, 1, 1, 1],
        vec![4, 2, 5, 1],
        vec![2, 4, 6, 1],
        vec![6, 5, 4, 1],
    ];
    let neighbor_counts = vec![0, 0, 3, 3, 2];

    let unique = extract_unique_vertices_one_based(&center_neighbors, &neighbor_counts, 8)
        .expect("extract unique vertices");

    assert_eq!(unique, vec![1, 4, 2, 5, 6]);
}

#[test]
fn sort_and_reindex_vertices_builds_canonical_old_to_new_mapping() {
    let unique = vec![1, 4, 2, 5, 6];

    let reindexed = sort_and_reindex_vertices(&unique, 8).expect("sort and reindex");

    assert_eq!(reindexed.sorted_vertices, vec![1, 2, 4, 5, 6]);
    assert_eq!(reindexed.vertex_mapping[1], 1);
    assert_eq!(reindexed.vertex_mapping[2], 2);
    assert_eq!(reindexed.vertex_mapping[4], 3);
    assert_eq!(reindexed.vertex_mapping[5], 4);
    assert_eq!(reindexed.vertex_mapping[6], 5);
    assert_eq!(reindexed.vertex_mapping[3], 0);
}

#[test]
fn reindex_final_center_vertices_applies_sorted_vertex_mapping_like_mask_postproc() {
    let center_neighbors_final = vec![
        vec![1, 1, 1, 1],
        vec![1, 1, 1, 1],
        vec![4, 2, 5, 99],
        vec![6, 5, 4, 88],
    ];
    let center_neighbor_counts_final = vec![0, 0, 3, 2];
    let vertex_mapping = vec![0, 1, 2, 0, 3, 4, 5];

    let reindexed = reindex_final_center_vertices_one_based(
        &center_neighbors_final,
        &center_neighbor_counts_final,
        &vertex_mapping,
    )
    .expect("reindex final center vertices");

    assert_eq!(reindexed[0], vec![1, 1, 1, 1]);
    assert_eq!(reindexed[1], vec![1, 1, 1, 1]);
    assert_eq!(reindexed[2], vec![3, 2, 4, 99]);
    assert_eq!(reindexed[3], vec![5, 4, 4, 88]);
}

#[test]
fn reindex_final_center_vertices_rejects_unmapped_or_out_of_range_vertices() {
    let center_neighbors_final = vec![vec![1, 1, 1], vec![1, 1, 1], vec![4, 3, 5]];
    let center_neighbor_counts_final = vec![0, 0, 3];
    let vertex_mapping = vec![0, 1, 2, 0, 3, 4];

    let err = reindex_final_center_vertices_one_based(
        &center_neighbors_final,
        &center_neighbor_counts_final,
        &vertex_mapping,
    )
    .expect_err("unmapped vertex rejected");
    assert!(err.to_string().contains("unmapped"));
}

#[test]
fn data_renew_compacts_active_centers_but_keeps_original_center_ids_for_vertices() {
    let active_centers = vec![false, false, true, false, true];
    let center_neighbors = vec![
        vec![1, 1, 1],
        vec![1, 1, 1],
        vec![2, 3, 4],
        vec![4, 5, 6],
        vec![2, 6, 5],
    ];
    let center_neighbor_counts = vec![0, 0, 3, 3, 3];

    let renewed = renew_mask_postproc_data_one_based(
        "tri",
        &active_centers,
        &center_neighbors,
        &center_neighbor_counts,
        6,
    )
    .expect("renew data");

    assert_eq!(renewed.points_next, 3);
    assert_eq!(renewed.bounds_next, 6);
    assert_eq!(renewed.center_neighbors_next[1], vec![1, 1, 1]);
    assert_eq!(renewed.center_neighbors_next[2], vec![2, 3, 4]);
    assert_eq!(renewed.center_neighbors_next[3], vec![2, 6, 5]);
    assert_eq!(renewed.center_neighbor_counts_next, vec![0, 0, 3, 3]);
    assert_eq!(renewed.vertex_neighbor_counts_next[2], 2);
    assert_eq!(renewed.vertex_neighbors_next[2][0..2], [2, 4]);
    assert_eq!(renewed.vertex_neighbor_counts_next[3], 1);
    assert_eq!(renewed.vertex_neighbors_next[3][0], 2);
    assert_eq!(renewed.vertex_neighbor_counts_next[5], 1);
    assert_eq!(renewed.vertex_neighbors_next[5][0], 4);
}

#[test]
fn data_finial_compacts_centers_and_vertices_using_compact_center_ids() {
    let active_centers = vec![false, false, true, false, true];
    let center_coordinates = vec![
        [0.0, 0.0],
        [10.0, 10.0],
        [20.0, 20.5],
        [30.0, 30.5],
        [40.0, 40.5],
    ];
    let vertex_coordinates = vec![
        [0.0, 0.0],
        [1.0, 1.0],
        [2.0, 2.5],
        [3.0, 3.5],
        [4.0, 4.5],
        [5.0, 5.5],
        [6.0, 6.5],
    ];
    let center_neighbors = vec![
        vec![1, 1, 1],
        vec![1, 1, 1],
        vec![2, 3, 4],
        vec![4, 5, 6],
        vec![2, 6, 5],
    ];
    let center_neighbor_counts = vec![0, 0, 3, 3, 3];

    let final_data = finalize_mask_postproc_data_one_based(
        "tri",
        &active_centers,
        &center_coordinates,
        &vertex_coordinates,
        &center_neighbors,
        &center_neighbor_counts,
        6,
    )
    .expect("finalize data");

    assert_eq!(final_data.points_final, 3);
    assert_eq!(final_data.bounds_final, 6);
    assert_eq!(final_data.center_coordinates_final[1], [0.0, 0.0]);
    assert_eq!(final_data.center_coordinates_final[2], [20.0, 20.5]);
    assert_eq!(final_data.center_coordinates_final[3], [40.0, 40.5]);
    assert_eq!(final_data.vertex_coordinates_final[1], [0.0, 0.0]);
    assert_eq!(final_data.vertex_coordinates_final[2], [2.0, 2.5]);
    assert_eq!(final_data.vertex_coordinates_final[3], [3.0, 3.5]);
    assert_eq!(final_data.vertex_coordinates_final[4], [4.0, 4.5]);
    assert_eq!(final_data.vertex_coordinates_final[5], [5.0, 5.5]);
    assert_eq!(final_data.vertex_coordinates_final[6], [6.0, 6.5]);
    assert_eq!(final_data.center_neighbors_final[2], vec![2, 3, 4]);
    assert_eq!(final_data.center_neighbors_final[3], vec![2, 6, 5]);
    assert_eq!(final_data.center_neighbor_counts_final, vec![0, 0, 3, 3]);
    assert_eq!(
        final_data.vertex_neighbor_counts_final,
        vec![0, 0, 2, 1, 1, 1, 1]
    );
    assert_eq!(final_data.vertex_neighbors_final[2][0..2], [2, 3]);
    assert_eq!(final_data.vertex_neighbors_final[3][0], 2);
    assert_eq!(final_data.vertex_neighbors_final[5][0], 3);
}

#[test]
fn domain_triangle_renew_deletes_solid_boundary_triangles_and_refills_one_missing_vertex() {
    let mut is_in_domain = vec![0, -1, 1, 1, 1, -1, -1];
    let original_vertex_neighbors = vec![
        vec![1, 1, 1, 1, 1, 1, 1],
        vec![1, 1, 1, 1, 1, 1, 1],
        vec![2, 3, 4, 1, 1, 1, 1],
        vec![2, 4, 6, 1, 1, 1, 1],
        vec![2, 3, 4, 6, 1, 1, 1],
        vec![5, 6, 1, 1, 1, 1, 1],
    ];
    let renewed_vertex_neighbors = vec![
        vec![1, 1, 1, 1, 1, 1, 1],
        vec![1, 1, 1, 1, 1, 1, 1],
        vec![2, 1, 1, 1, 1, 1, 1],
        vec![2, 1, 1, 1, 1, 1, 1],
        vec![2, 1, 1, 1, 1, 1, 1],
        vec![5, 1, 1, 1, 1, 1, 1],
    ];
    let original_counts = vec![0, 0, 3, 3, 4, 2];
    let renewed_counts = vec![0, 0, 1, 1, 1, 1];
    let mut points_new = 4;

    renew_mask_postproc_domain_triangles_one_based(
        &mut is_in_domain,
        &original_vertex_neighbors,
        &renewed_vertex_neighbors,
        &original_counts,
        &renewed_counts,
        &mut points_new,
    )
    .expect("renew domain triangles");

    assert_eq!(is_in_domain, vec![0, -1, -1, 1, 1, 1, 1]);
    assert_eq!(points_new, 4);
}

#[test]
fn domain_triangle_renew_marks_removed_open_ocean_corner_as_outside_not_land() {
    let mut is_in_domain = vec![0, -1, 1, 1, 0, 0, 0];
    let original_vertex_neighbors = vec![
        vec![1, 1, 1, 1, 1, 1, 1],
        vec![1, 1, 1, 1, 1, 1, 1],
        vec![2, 4, 5, 1, 1, 1, 1],
        vec![2, 5, 6, 1, 1, 1, 1],
        vec![2, 3, 4, 6, 1, 1, 1],
    ];
    let renewed_vertex_neighbors = vec![
        vec![1, 1, 1, 1, 1, 1, 1],
        vec![1, 1, 1, 1, 1, 1, 1],
        vec![2, 1, 1, 1, 1, 1, 1],
        vec![2, 1, 1, 1, 1, 1, 1],
        vec![2, 3, 1, 1, 1, 1, 1],
    ];
    let original_counts = vec![0, 0, 3, 3, 4];
    let renewed_counts = vec![0, 0, 1, 1, 2];
    let mut points_new = 3;

    renew_mask_postproc_domain_triangles_one_based(
        &mut is_in_domain,
        &original_vertex_neighbors,
        &renewed_vertex_neighbors,
        &original_counts,
        &renewed_counts,
        &mut points_new,
    )
    .expect("renew open-ocean corner triangle");

    // Cell 2 only touches active (1) and outside-domain (0) neighbors, never land (-1).
    assert_eq!(is_in_domain[2], 0);
    assert_eq!(is_in_domain[3], 1);
    assert_eq!(points_new, 2);
}

#[test]
fn opposite_domain_triangle_renew_refills_two_opposed_missing_triangles() {
    let mut is_in_domain = vec![0, -1, -1, 1, 1, -1, 1, 1];
    let vertex_neighbors = vec![
        vec![1, 1, 1, 1, 1, 1],
        vec![1, 1, 1, 1, 1, 1],
        vec![2, 3, 4, 5, 6, 7],
    ];
    let original_counts = vec![0, 0, 6];
    let renewed_counts = vec![0, 0, 4];
    let mut points_new = 5;

    renew_mask_postproc_opposite_domain_triangles_one_based(
        &mut is_in_domain,
        &vertex_neighbors,
        &original_counts,
        &renewed_counts,
        &mut points_new,
    )
    .expect("renew opposite domain triangles");

    assert_eq!(is_in_domain, vec![0, -1, 1, 1, 1, 1, 1, 1]);
    assert_eq!(points_new, 7);
}

#[test]
fn narrow_waterway_widen_activates_cells_around_duplicate_boundary_neighbor() {
    let mut is_in_domain = vec![0, -1, 1, 1, 1, 1, -1, -1, -1, -1, -1];
    let vertex_neighbors = vec![
        vec![1, 1, 1],
        vec![1, 1, 1],
        vec![1, 1, 1],
        vec![1, 1, 1],
        vec![1, 1, 1],
        vec![9, 10, 1],
        vec![1, 1, 1],
        vec![1, 1, 1],
    ];
    let center_neighbors_new = vec![
        vec![1, 1, 1],
        vec![1, 1, 1],
        vec![3, 5, 1],
        vec![3, 5, 1],
        vec![3, 6, 1],
        vec![3, 7, 1],
    ];
    let vertex_neighbor_counts = vec![0, 0, 0, 3, 0, 3, 3, 3];
    let vertex_neighbor_counts_new = vec![0, 0, 0, 1, 0, 1, 1, 1];
    let center_neighbor_counts_new = vec![0, 0, 2, 2, 2, 2];

    widen_narrow_waterway_one_based(
        &mut is_in_domain,
        &vertex_neighbors,
        &center_neighbors_new,
        &vertex_neighbor_counts,
        &vertex_neighbor_counts_new,
        &center_neighbor_counts_new,
    )
    .expect("widen narrow waterway");

    assert_eq!(is_in_domain[9], 1);
    assert_eq!(is_in_domain[10], 1);
}

#[test]
fn vertex_only_ocean_contact_fill_activates_separated_vertex_fans() {
    let mut is_in_domain = vec![0, -1, 1, -1, -1, 1, -1, -1];
    let vertex_neighbors = vec![vec![1; 6], vec![1; 6], vec![2, 3, 4, 5, 6, 7]];
    let vertex_neighbor_counts = vec![0, 0, 6];

    let activated = fill_vertex_only_ocean_contacts_one_based(
        &mut is_in_domain,
        &vertex_neighbors,
        &vertex_neighbor_counts,
    )
    .expect("fill vertex-only contact");

    assert_eq!(activated, 4);
    assert_eq!(is_in_domain, vec![0, -1, 1, 1, 1, 1, 1, 1]);
}

#[test]
fn vertex_only_ocean_contact_fill_leaves_contiguous_cyclic_fan() {
    let mut is_in_domain = vec![0, -1, 1, 1, -1, -1, -1, 1];
    let vertex_neighbors = vec![vec![1; 6], vec![1; 6], vec![2, 3, 4, 5, 6, 7]];
    let vertex_neighbor_counts = vec![0, 0, 6];

    let activated = fill_vertex_only_ocean_contacts_one_based(
        &mut is_in_domain,
        &vertex_neighbors,
        &vertex_neighbor_counts,
    )
    .expect("contiguous cyclic fan");

    assert_eq!(activated, 0);
    assert_eq!(is_in_domain, vec![0, -1, 1, 1, -1, -1, -1, 1]);
}

#[test]
fn boundary_closed_curves_preserve_canonical_walk_order_and_longest_metadata() {
    let boundary_order = vec![1, 10, 11, 12, 20, 21, 22, 23];
    let mut boundary_neighbors = vec![vec![1, 1]; 24];
    boundary_neighbors[10] = vec![11, 12];
    boundary_neighbors[11] = vec![12, 10];
    boundary_neighbors[12] = vec![10, 11];
    boundary_neighbors[20] = vec![21, 23];
    boundary_neighbors[21] = vec![22, 20];
    boundary_neighbors[22] = vec![23, 21];
    boundary_neighbors[23] = vec![20, 22];

    let curves = boundary_closed_curves_one_based(&boundary_order, &boundary_neighbors)
        .expect("closed curves");

    assert_eq!(curves.num_closed_curve, 2);
    // Corrected two-slot tracking: curve 1 (3 raw points, +1 compatibility offset)
    // is the true second-longest; the compatibility logic reported 1 here.
    assert_eq!(curves.num_bdy_long, [5, 4, 2]);
    assert_eq!(curves.close_curves[1], vec![10, 11, 12]);
    assert_eq!(curves.close_curves[2], vec![20, 21, 22, 23]);
    assert_eq!(curves.n_close_curve, vec![0, 3, 4]);
}

#[test]
fn boundary_connection_builds_boundary_graph_and_closed_curve_from_center_edges() {
    let center_neighbors_new = vec![
        vec![1, 1],
        vec![1, 1],
        vec![10, 11],
        vec![11, 12],
        vec![12, 13],
        vec![13, 10],
    ];
    let center_neighbor_counts_new = vec![0, 0, 2, 2, 2, 2];
    let mut vertex_neighbor_counts = vec![0; 14];
    let mut vertex_neighbor_counts_new = vec![0; 14];
    for vertex_id in 10..=13 {
        vertex_neighbor_counts[vertex_id] = 3;
        vertex_neighbor_counts_new[vertex_id] = 1;
    }

    let boundary = boundary_connection_one_based(
        &center_neighbors_new,
        &center_neighbor_counts_new,
        &vertex_neighbor_counts,
        &vertex_neighbor_counts_new,
    )
    .expect("boundary connection");

    assert_eq!(boundary.bdy_num_in, 5);
    assert_eq!(boundary.boundary_order, vec![1, 10, 11, 12, 13]);
    assert_eq!(boundary.boundary_neighbors[10], vec![11, 13]);
    assert_eq!(boundary.boundary_neighbors[11], vec![10, 12]);
    assert_eq!(boundary.curves.num_closed_curve, 1);
    assert_eq!(boundary.curves.num_bdy_long, [5, 1, 1]);
    assert_eq!(boundary.curves.close_curves[1], vec![10, 11, 12, 13]);
}

#[test]
fn isolated_ocean_removal_keeps_longest_boundary_and_removes_smaller_ocean_curve() {
    let center_neighbors_new = vec![
        vec![1, 1, 1],
        vec![1, 1, 1],
        vec![10, 11, 1],
        vec![11, 12, 1],
        vec![12, 13, 1],
        vec![13, 10, 1],
        vec![20, 21, 1],
        vec![21, 22, 1],
        vec![22, 20, 1],
    ];
    let center_neighbor_counts_new = vec![0, 0, 2, 2, 2, 2, 2, 2, 2];
    let mut vertex_neighbor_counts = vec![0; 23];
    let mut vertex_neighbor_counts_new = vec![0; 23];
    for vertex_id in 10..=13 {
        vertex_neighbor_counts[vertex_id] = 3;
        vertex_neighbor_counts_new[vertex_id] = 1;
    }
    for vertex_id in 20..=22 {
        vertex_neighbor_counts[vertex_id] = 3;
        vertex_neighbor_counts_new[vertex_id] = 1;
    }
    let boundary = boundary_connection_one_based(
        &center_neighbors_new,
        &center_neighbor_counts_new,
        &vertex_neighbor_counts,
        &vertex_neighbor_counts_new,
    )
    .expect("boundary connection");

    let mut is_in_domain = vec![-1; 31];
    is_in_domain[30] = 1;
    let mut center_neighbors = vec![vec![1, 1, 1]; 31];
    center_neighbors[30] = vec![20, 21, 22];
    let mut center_neighbor_counts = vec![0; 31];
    center_neighbor_counts[30] = 3;
    let mut vertex_neighbors_new = vec![vec![1]; 23];
    for vertex_id in 20..=22 {
        vertex_neighbors_new[vertex_id] = vec![30];
    }

    let renewed = remove_isolated_ocean_one_based(
        &mut is_in_domain,
        &center_neighbors,
        &center_neighbor_counts,
        &vertex_neighbors_new,
        &vertex_neighbor_counts,
        &mut vertex_neighbor_counts_new,
        &boundary,
    )
    .expect("remove isolated ocean");

    assert_eq!(renewed.bdy_long_order[1..5], [10, 11, 12, 13]);
    assert_eq!(renewed.removed_curve_ids, vec![2]);
    assert_eq!(is_in_domain[30], -1);
    assert_eq!(vertex_neighbor_counts_new[20], 0);
    assert_eq!(vertex_neighbor_counts_new[21], 0);
    assert_eq!(vertex_neighbor_counts_new[22], 0);
}

#[test]
fn boundary_classification_maps_vertices_and_converts_singleton_obc_to_ibc() {
    let num_bdy_long = [5, 1, 1];
    let bdy_long_order = vec![1, 10, 11, 12, 13];
    let vertex_neighbors = vec![
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![],
        vec![2, 6],
        vec![3, 7],
        vec![4, 6],
        vec![5, 6],
    ];
    let vertex_neighbor_counts = vec![0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 2, 2, 2];
    let mut vertex_mapping = vec![0; 14];
    vertex_mapping[10] = 110;
    vertex_mapping[11] = 111;
    vertex_mapping[12] = 112;
    vertex_mapping[13] = 113;
    let mut is_in_domain = vec![0; 8];
    is_in_domain[2] = -1;
    is_in_domain[3] = 1;
    is_in_domain[4] = -1;
    is_in_domain[5] = -1;
    is_in_domain[6] = 1;
    is_in_domain[7] = 0; // outside regional domain (open ocean)

    let classified = classify_boundary_orders_one_based(
        num_bdy_long,
        &bdy_long_order,
        &vertex_neighbors,
        &vertex_neighbor_counts,
        &vertex_mapping,
        &is_in_domain,
    )
    .expect("classify boundary");

    assert_eq!(classified.bdy_order, vec![1, 110, 111, 112, 113]);
    assert_eq!(classified.obc_order, vec![1, 1, 1, 1, 1]);
    assert_eq!(classified.ibc_order, vec![1, 110, 111, 112, 113]);
    assert_eq!(classified.rotation_start, None);
}

#[test]
fn boundary_connection_collects_multiple_boundary_edges_from_one_polygon() {
    // A single square cell 2 with vertices [2, 3, 4, 5] where all 4 vertices
    // sit on the boundary (original count 4 != new count 1): all 4 edges must
    // be recorded so every vertex has degree 2 and closes into a single loop.
    let center_neighbors_new = vec![vec![], vec![], vec![2, 3, 4, 5]];
    let center_neighbor_counts_new = vec![0, 0, 4];
    let vertex_neighbor_counts = vec![0, 0, 4, 4, 4, 4];
    let vertex_neighbor_counts_new = vec![0, 0, 1, 1, 1, 1];

    let connection = boundary_connection_one_based(
        &center_neighbors_new,
        &center_neighbor_counts_new,
        &vertex_neighbor_counts,
        &vertex_neighbor_counts_new,
    )
    .expect("single polygon with 4 boundary edges must close");

    assert_eq!(connection.bdy_num_in, 5);
    for vertex in 2..=5 {
        assert_eq!(connection.boundary_neighbors[vertex].len(), 2);
    }
}

#[test]
fn boundary_classification_rotates_prefix_without_reversing_it() {
    // Seam-wrapped open vertices [10, 11] + closed [12, 13] + open [14]:
    // first_ibc = 3 (index of 12), so rotating after index 2 joins [14, 10, 11]
    // into one unbroken OBC chain at the tail without reversing the prefix:
    // [1, 12, 13, 14, 10, 11].
    let num_bdy_long = [6, 1, 1];
    let bdy_long_order = vec![1, 10, 11, 12, 13, 14];
    let mut vertex_neighbors = vec![vec![]; 15];
    let mut vertex_neighbor_counts = vec![0; 15];
    let mut vertex_mapping = vec![0; 15];
    for v in 10..=14 {
        vertex_mapping[v] = v;
        vertex_neighbor_counts[v] = 2;
    }
    // 10, 11, 14 touch active ocean (1) and outside-domain open ocean (0) -> OBC
    vertex_neighbors[10] = vec![2, 3];
    vertex_neighbors[11] = vec![2, 3];
    vertex_neighbors[14] = vec![2, 3];
    // 12, 13 touch land (-1) -> IBC
    vertex_neighbors[12] = vec![2, 4];
    vertex_neighbors[13] = vec![2, 5];
    let is_in_domain = vec![0, 0, 1, 0, -1, -1];

    let wrapped = classify_boundary_orders_one_based(
        num_bdy_long,
        &bdy_long_order,
        &vertex_neighbors,
        &vertex_neighbor_counts,
        &vertex_mapping,
        &is_in_domain,
    )
    .expect("classify wrapped boundary");

    assert_eq!(wrapped.rotation_start, Some(3));
    assert_eq!(wrapped.bdy_order, vec![1, 12, 13, 14, 10, 11]);
    assert_eq!(wrapped.obc_order, vec![1, 1, 1, 14, 10, 11]);
    assert_eq!(wrapped.ibc_order, vec![1, 12, 13, 1, 1, 1]);

    // An already contiguous unwrapped chain [1, 10(obc), 11(obc), 12(obc), 13(ibc), 14(ibc)]
    // must NOT be split by seam rotation.
    vertex_neighbors[12] = vec![2, 3];
    vertex_neighbors[14] = vec![2, 5];
    let unwrapped = classify_boundary_orders_one_based(
        num_bdy_long,
        &bdy_long_order,
        &vertex_neighbors,
        &vertex_neighbor_counts,
        &vertex_mapping,
        &is_in_domain,
    )
    .expect("classify unwrapped boundary");

    assert_eq!(unwrapped.rotation_start, None);
    assert_eq!(unwrapped.bdy_order, vec![1, 10, 11, 12, 13, 14]);
    assert_eq!(unwrapped.obc_order, vec![1, 10, 11, 12, 1, 1]);
    assert_eq!(unwrapped.ibc_order, vec![1, 1, 1, 1, 13, 14]);
}

#[test]
fn two_adjacent_triangles_share_interior_edge_without_corrupting_boundary_or_waterway() {
    // Two active triangles sharing chord 2-4, with every vertex still on the
    // domain boundary (original count > new count). Edge 2-4 is an interior
    // ocean edge used twice and must be ignored by both boundary connection and
    // narrow-waterway widening.
    let center_neighbors_new = vec![vec![], vec![], vec![2, 3, 4], vec![2, 4, 5]];
    let center_neighbor_counts_new = vec![0, 0, 3, 3];
    let vertex_neighbor_counts = vec![0, 0, 4, 4, 4, 4];
    let vertex_neighbor_counts_new = vec![0, 0, 2, 1, 2, 1];

    let connection = boundary_connection_one_based(
        &center_neighbors_new,
        &center_neighbor_counts_new,
        &vertex_neighbor_counts,
        &vertex_neighbor_counts_new,
    )
    .expect("shared interior chord must not create degree-4 boundary vertices");

    assert_eq!(connection.bdy_num_in, 5);
    assert_eq!(connection.curves.num_closed_curve, 1);
    for vertex in 2..=5 {
        assert_eq!(connection.boundary_neighbors[vertex].len(), 2);
    }

    // Also verify widen_narrow_waterway does not misread chord 2-4 as a
    // duplicated boundary connection and activate inactive faces 4 and 5.
    let mut is_in_domain = vec![0, -1, 1, 1, -1, -1];
    let mut vertex_neighbors = vec![vec![1; 4]; 6];
    vertex_neighbors[2] = vec![2, 3, 4, 5];
    vertex_neighbors[4] = vec![2, 3, 4, 5];

    widen_narrow_waterway_one_based(
        &mut is_in_domain,
        &vertex_neighbors,
        &center_neighbors_new,
        &vertex_neighbor_counts,
        &vertex_neighbor_counts_new,
        &center_neighbor_counts_new,
    )
    .expect("shared interior chord must not trigger waterway widening");

    assert_eq!(is_in_domain[4], -1);
    assert_eq!(is_in_domain[5], -1);
}

#[test]
fn tri_production_pipeline_widens_one_edge_strait_between_interior_basins() {
    // Embed two 6-triangle basins centered at interior vertices (2,2) and (4,3)
    // on a 7x6 planar triangulation so they meet across the single strait edge
    // (3,2)-(3,3), then run the production pre-steps and waterway widening.
    let nx = 7usize;
    let ny = 6usize;
    let vid = |i: usize, j: usize| 2 + j * nx + i;
    let mut center_neighbors = vec![vec![1, 1, 1]; 2];
    let mut center_neighbor_counts = vec![0usize, 0];
    let mut lower_id = vec![vec![0usize; ny - 1]; nx - 1];
    let mut upper_id = vec![vec![0usize; ny - 1]; nx - 1];
    for j in 0..(ny - 1) {
        for i in 0..(nx - 1) {
            lower_id[i][j] = center_neighbors.len();
            center_neighbors.push(vec![vid(i, j), vid(i + 1, j), vid(i + 1, j + 1)]);
            center_neighbor_counts.push(3);

            upper_id[i][j] = center_neighbors.len();
            center_neighbors.push(vec![vid(i, j), vid(i + 1, j + 1), vid(i, j + 1)]);
            center_neighbor_counts.push(3);
        }
    }

    let ustr_points = center_neighbors.len();
    let ustr_bounds = 2 + nx * ny - 1;
    let mut vertex_neighbors = vec![vec![1; 6]; ustr_bounds + 1];
    let mut vertex_neighbor_counts = vec![0usize; ustr_bounds + 1];
    for j in 1..(ny - 1) {
        for i in 1..(nx - 1) {
            let v = vid(i, j);
            vertex_neighbors[v] = vec![
                lower_id[i][j],
                upper_id[i][j],
                lower_id[i - 1][j],
                upper_id[i - 1][j - 1],
                lower_id[i - 1][j - 1],
                upper_id[i][j - 1],
            ];
            vertex_neighbor_counts[v] = 6;
        }
    }

    let mut is_in_domain = vec![-1_i32; ustr_points];
    is_in_domain[0] = 0;
    for center_id in [
        // West basin wheel around (2,2)
        lower_id[2][2],
        upper_id[2][2],
        lower_id[1][2],
        upper_id[1][1],
        lower_id[1][1],
        upper_id[2][1],
        // East basin wheel around (4,3)
        lower_id[4][3],
        upper_id[4][3],
        lower_id[3][3],
        upper_id[3][2],
        lower_id[3][2],
        upper_id[4][2],
    ] {
        is_in_domain[center_id] = 1;
    }

    let renew_from_domain = |mask: &[i32]| {
        let active: Vec<bool> = mask.iter().map(|&v| v == 1).collect();
        renew_mask_postproc_data_one_based(
            "tri",
            &active,
            &center_neighbors,
            &center_neighbor_counts,
            ustr_bounds,
        )
        .expect("renew tri mask data")
    };

    let mut renewed = renew_from_domain(&is_in_domain);
    assert_eq!(renewed.points_next, 13); // 1 placeholder + 12 active faces

    let mut points_new = isize::try_from(renewed.points_next).unwrap();
    renew_mask_postproc_domain_triangles_one_based(
        &mut is_in_domain,
        &vertex_neighbors,
        &renewed.vertex_neighbors_next,
        &vertex_neighbor_counts,
        &renewed.vertex_neighbor_counts_next,
        &mut points_new,
    )
    .expect("renew domain triangles");
    is_in_domain[0] = 0;
    is_in_domain[1] = -1;
    renewed = renew_from_domain(&is_in_domain);

    let mut points_new = isize::try_from(renewed.points_next).unwrap();
    renew_mask_postproc_opposite_domain_triangles_one_based(
        &mut is_in_domain,
        &vertex_neighbors,
        &vertex_neighbor_counts,
        &renewed.vertex_neighbor_counts_next,
        &mut points_new,
    )
    .expect("renew opposite triangles");
    is_in_domain[0] = 0;
    is_in_domain[1] = -1;
    renewed = renew_from_domain(&is_in_domain);
    assert_eq!(renewed.points_next, 13);

    widen_narrow_waterway_one_based(
        &mut is_in_domain,
        &vertex_neighbors,
        &renewed.center_neighbors_next,
        &vertex_neighbor_counts,
        &renewed.vertex_neighbor_counts_next,
        &renewed.center_neighbor_counts_next,
    )
    .expect("widen one-edge tri strait");
    is_in_domain[0] = 0;
    is_in_domain[1] = -1;

    fill_vertex_only_ocean_contacts_one_based(
        &mut is_in_domain,
        &vertex_neighbors,
        &vertex_neighbor_counts,
    )
    .expect("fill vertex-only ocean contacts");
    is_in_domain[0] = 0;
    is_in_domain[1] = -1;
    renewed = renew_from_domain(&is_in_domain);

    assert_eq!(
        renewed.points_next, 17,
        "widen_narrow_waterway must expand the 1-edge strait from 12 to 16 active faces (points_next = 17)"
    );
    let boundary = boundary_connection_one_based(
        &renewed.center_neighbors_next,
        &renewed.center_neighbor_counts_next,
        &vertex_neighbor_counts,
        &renewed.vertex_neighbor_counts_next,
    )
    .expect("widened tri domain must have a valid closed boundary");
    assert_eq!(boundary.curves.num_closed_curve, 1);
}

#[test]
fn boundary_connection_closes_open_regional_outer_boundary_vertices_without_missing_edges() {
    // Open regional 2-triangle mesh (vertices 2..=5): triangle 2=(2,3,4) is kept,
    // triangle 3=(3,5,4) is masked out. Vertex 2 sits on the pre-existing open
    // boundary and loses zero triangles (new=1 == orig=1), yet lies on uses=1
    // exterior edges (2,3) and (4,2).
    let center_neighbors_new = vec![vec![1, 1, 1], vec![1, 1, 1], vec![2, 3, 4], vec![1, 1, 1]];
    let center_neighbor_counts_new = vec![0, 0, 3, 0];
    let vertex_neighbor_counts = vec![0, 0, 1, 2, 2, 1];
    let vertex_neighbor_counts_new = vec![0, 0, 1, 1, 1, 0];

    let boundary = boundary_connection_one_based(
        &center_neighbors_new,
        &center_neighbor_counts_new,
        &vertex_neighbor_counts,
        &vertex_neighbor_counts_new,
    )
    .expect("open regional boundary must keep uses==1 edges at outer vertex 2");

    assert_eq!(boundary.bdy_num_in, 4);
    assert_eq!(boundary.curves.num_closed_curve, 1);
    assert_eq!(boundary.curves.n_close_curve[1], 3);
    let mut ring = boundary.curves.close_curves[1].clone();
    ring.sort_unstable();
    assert_eq!(ring, vec![2, 3, 4]);
}
