//! Subsetting a global MPAS mesh to a region must re-index connectivity
//! topologically consistently: dropped cells/edges/vertices collapse to the
//! MPAS `0` no-neighbour marker, a once-interior edge on the new boundary keeps
//! one real cell and clears its TRiSK stencil (`n_edges_on_edge`,
//! `edges_on_edge`, `weights_on_edge`) to zero, a surviving interior edge
//! compacts surviving stencil neighbours and updates `n_edges_on_edge`,
//! and per-cell/vertex/edge geometry is copied verbatim for the kept rows.

use earthmesh_cli::{mpas_mesh_types::MpasMesh, mpas_topology::subset_mpas_mesh};

/// Two triangular cells sharing edge `e1`. Index 0 is the placeholder row.
/// Cells 1,2 share vertices 1,2 (edge e1) and have unique vertices 3,4.
fn two_cell_global() -> MpasMesh {
    MpasMesh {
        // distinguishable dummy geometry so gather() can be checked by value
        lat_cell: vec![0.0, 11.0, 22.0],
        lon_cell: vec![0.0, 11.0, 22.0],
        x_cell: vec![0.0, 11.0, 22.0],
        y_cell: vec![0.0, 11.0, 22.0],
        z_cell: vec![0.0, 11.0, 22.0],
        lat_vertex: vec![0.0, 101.0, 102.0, 103.0, 104.0],
        lon_vertex: vec![0.0, 101.0, 102.0, 103.0, 104.0],
        x_vertex: vec![0.0, 101.0, 102.0, 103.0, 104.0],
        y_vertex: vec![0.0, 101.0, 102.0, 103.0, 104.0],
        z_vertex: vec![0.0, 101.0, 102.0, 103.0, 104.0],
        lat_edge: vec![0.0, 201.0, 202.0, 203.0, 204.0, 205.0],
        lon_edge: vec![0.0, 201.0, 202.0, 203.0, 204.0, 205.0],
        x_edge: vec![0.0, 201.0, 202.0, 203.0, 204.0, 205.0],
        y_edge: vec![0.0, 201.0, 202.0, 203.0, 204.0, 205.0],
        z_edge: vec![0.0, 201.0, 202.0, 203.0, 204.0, 205.0],
        n_edges_on_cell: vec![0, 3, 3],
        cells_on_cell: vec![vec![0, 0, 0], vec![2, 0, 0], vec![1, 0, 0]],
        vertices_on_cell: vec![vec![0, 0, 0], vec![1, 2, 3], vec![1, 2, 4]],
        edges_on_cell: vec![vec![0, 0, 0], vec![1, 2, 3], vec![1, 4, 5]],
        // cellsOnVertex / edgesOnVertex per vertex (idx 0 placeholder, 1..4)
        cells_on_vertex: vec![
            vec![0, 0, 0],
            vec![1, 2, 0],
            vec![1, 2, 0],
            vec![1, 0, 0],
            vec![2, 0, 0],
        ],
        edges_on_vertex: vec![
            vec![0, 0, 0],
            vec![1, 2, 4],
            vec![1, 3, 5],
            vec![2, 3, 0],
            vec![4, 5, 0],
        ],
        // per edge (idx 0 placeholder, 1..5)
        cells_on_edge: vec![[0, 0], [1, 2], [1, 0], [1, 0], [2, 0], [2, 0]],
        vertices_on_edge: vec![[0, 0], [1, 2], [1, 3], [2, 3], [1, 4], [2, 4]],
        n_edges_on_edge: vec![0, 4, 0, 0, 0, 0],
        edges_on_edge: vec![vec![], vec![2, 3, 4, 5], vec![], vec![], vec![], vec![]],
        area_cell: vec![0.0, 1.1, 2.2],
        area_triangle: vec![0.0, 1.0, 2.0, 3.0, 4.0],
        kite_areas_on_vertex: vec![
            vec![0.0; 3],
            vec![1.0; 3],
            vec![2.0; 3],
            vec![3.0; 3],
            vec![4.0; 3],
        ],
        dv_edge: vec![0.0, 21.0, 22.0, 23.0, 24.0, 25.0],
        dc_edge: vec![0.0, 31.0, 32.0, 33.0, 34.0, 35.0],
        angle_edge: vec![0.0, 0.1, 0.2, 0.3, 0.4, 0.5],
        weights_on_edge: vec![
            vec![],
            vec![0.1, 0.2, 0.3, 0.4],
            vec![],
            vec![],
            vec![],
            vec![],
        ],
        mesh_density: vec![0.0, 1.0, 1.0],
        nominal_min_dc: 0.5,
        error_segment: vec![0.0, 0.0, 0.0, 0.0, 0.0, 0.0],
    }
}

#[test]
fn keeping_one_cell_collapses_dropped_canonicals_to_zero() {
    let g = two_cell_global();
    // keep cell 1, drop cell 2
    let keep = vec![false, true, false];
    let r = subset_mpas_mesh(&g, &keep).expect("subset");

    // 1 cell, 3 vertices (1,2,3 — v4 only touched cell 2), 3 edges (1,2,3).
    assert_eq!(r.lat_cell.len() - 1, 1);
    assert_eq!(r.lat_vertex.len() - 1, 3);
    assert_eq!(r.lat_edge.len() - 1, 3);

    // Geometry copied verbatim for kept rows.
    assert_eq!(r.lat_cell, vec![0.0, 11.0]);
    assert_eq!(r.lat_vertex, vec![0.0, 101.0, 102.0, 103.0]);
    assert_eq!(r.lat_edge, vec![0.0, 201.0, 202.0, 203.0]);
    assert_eq!(r.area_cell, vec![0.0, 1.1]);

    // Cell 1's only neighbour (cell 2) is gone → all-boundary cellsOnCell.
    assert_eq!(r.cells_on_cell[1], vec![0, 0, 0]);

    // The once-interior shared edge e1 keeps its real cell, the other → 0.
    assert_eq!(r.cells_on_edge[1], [1, 0]);
    // Newly-boundary edges clear their TRiSK stencil to 0, matching
    // compute_compact_edge_weights_row / set_weights_on_edge_one_based.
    assert_eq!(r.n_edges_on_edge[1], 0);
    assert_eq!(r.edges_on_edge[1], vec![0, 0, 0, 0]);
    assert_eq!(r.weights_on_edge[1], vec![0.0, 0.0, 0.0, 0.0]);

    // Boundary vertex: cellsOnVertex maps dropped cell 2 → 0.
    assert_eq!(r.cells_on_vertex[1], vec![1, 0, 0]);
    // Vertex 1's edge e4 (dropped) → 0.
    assert_eq!(r.edges_on_vertex[1], vec![1, 2, 0]);

    // Every connectivity id is within the new index range.
    let (nc, nv, ne) = (r.lat_cell.len(), r.lat_vertex.len(), r.lat_edge.len());
    for row in &r.cells_on_cell {
        for &x in row {
            assert!(x >= 0 && (x as usize) < nc);
        }
    }
    for row in &r.vertices_on_cell {
        for &x in row {
            assert!(x >= 0 && (x as usize) < nv);
        }
    }
    for &[a, b] in &r.cells_on_edge {
        assert!(a >= 0 && (a as usize) < nc && b >= 0 && (b as usize) < nc);
    }

    // cellsOnEdge ↔ edgesOnCell agreement for kept cells.
    for e in 1..ne {
        for &c in &r.cells_on_edge[e] {
            if c > 0 {
                assert!(r.edges_on_cell[c as usize].contains(&(e as i32)));
            }
        }
    }
}

#[test]
fn ordered_subset_preserves_requested_rows_and_rejects_bad_ids() {
    let g = two_cell_global();
    let subset = earthmesh_cli::mpas_topology::subset_mpas_mesh_in_cell_order(&g, &[2, 1]).unwrap();
    assert_eq!(subset.lat_cell, vec![0.0, 22.0, 11.0]);
    assert_eq!(subset.area_cell, vec![0.0, 2.2, 1.1]);
    assert_eq!(subset.cells_on_edge[1], [2, 1]);
    assert_eq!(subset.cells_on_cell[1], vec![2, 0, 0]);
    for ids in [&[0][..], &[3], &[1, 1]] {
        assert!(earthmesh_cli::mpas_topology::subset_mpas_mesh_in_cell_order(&g, ids).is_err());
    }
}

#[test]
fn interior_edge_compacts_surviving_stencil_and_updates_count() {
    let mut g = two_cell_global();
    // Append a 3rd cell (dropped) and a 6th edge owned only by cell 3 (dropped).
    g.lat_cell.push(33.0);
    g.lon_cell.push(33.0);
    g.x_cell.push(33.0);
    g.y_cell.push(33.0);
    g.z_cell.push(33.0);
    g.n_edges_on_cell.push(1);
    g.cells_on_cell.push(vec![0, 0, 0]);
    g.vertices_on_cell.push(vec![1, 4, 0]);
    g.edges_on_cell.push(vec![6, 0, 0]);
    g.area_cell.push(3.3);
    g.mesh_density.push(1.0);

    g.lat_edge.push(206.0);
    g.lon_edge.push(206.0);
    g.x_edge.push(206.0);
    g.y_edge.push(206.0);
    g.z_edge.push(206.0);
    g.cells_on_edge.push([3, 0]);
    g.vertices_on_edge.push([1, 4]);
    g.n_edges_on_edge.push(0);
    g.edges_on_edge.push(vec![]);
    g.dv_edge.push(26.0);
    g.dc_edge.push(36.0);
    g.angle_edge.push(0.6);
    g.weights_on_edge.push(vec![]);
    g.error_segment.push(0.0);

    // Interior edge e1 mixes dropped (6) and surviving (2, 4) stencil edges.
    g.n_edges_on_edge[1] = 4;
    g.edges_on_edge[1] = vec![6, 2, 6, 4];
    g.weights_on_edge[1] = vec![0.9, 0.1, 0.8, 0.3];

    let r = subset_mpas_mesh(&g, &[false, true, true, false]).expect("subset");
    assert_eq!(r.cells_on_edge[1], [1, 2]);
    assert_eq!(r.n_edges_on_edge[1], 2);
    assert_eq!(r.edges_on_edge[1], vec![2, 4, 0, 0]);
    assert_eq!(r.weights_on_edge[1], vec![0.1, 0.3, 0.0, 0.0]);
}
