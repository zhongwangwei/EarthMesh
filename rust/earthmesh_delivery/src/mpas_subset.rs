use crate::{CompactMpasMesh, MpasMesh};
use rayon::prelude::*;
use std::io;

/// Subset a global [`MpasMesh`] to the cells selected by `keep_cell`, producing
/// a topologically-consistent regional (limited-area) MPAS mesh.
pub fn subset_mpas_mesh(global: &MpasMesh, keep_cell: &[bool]) -> io::Result<MpasMesh> {
    let nc = global.lat_cell.len();
    if keep_cell.len() != nc {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "keep_cell length {} must equal nCells rows {nc}",
                keep_cell.len()
            ),
        ));
    }

    let cells = (1..nc).filter(|&c| keep_cell[c]).collect::<Vec<_>>();
    subset_mpas_mesh_in_cell_order(global, &cells)
}

struct SubsetMaps {
    new_cell: Vec<usize>,
    new_vertex: Vec<usize>,
    new_edge: Vec<usize>,
    kept_cells: Vec<usize>,
    kept_vertices: Vec<usize>,
    kept_edges: Vec<usize>,
}

fn compute_subset_maps<R: AsRef<[i32]>>(
    nc: usize,
    nv: usize,
    ne: usize,
    cells_on_vertex: &[R],
    cells_on_edge: &[[i32; 2]],
    cells: &[usize],
) -> io::Result<SubsetMaps> {
    let mut new_cell = vec![0usize; nc];
    for (i, &c) in cells.iter().enumerate() {
        if c == 0 || c >= nc || new_cell[c] != 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "selected MPAS cells must be unique physical parent indices",
            ));
        }
        new_cell[c] = i + 1;
    }
    let kept_cells = cells.to_vec();
    let mut new_vertex = vec![0usize; nv];
    let mut kept_vertices = Vec::new();
    for v in 1..nv {
        if cells_on_vertex[v]
            .as_ref()
            .iter()
            .any(|&c| c > 0 && new_cell[c as usize] != 0)
        {
            new_vertex[v] = kept_vertices.len() + 1;
            kept_vertices.push(v);
        }
    }
    let mut new_edge = vec![0usize; ne];
    let mut kept_edges = Vec::new();
    for e in 1..ne {
        if cells_on_edge[e]
            .iter()
            .any(|&c| c > 0 && new_cell[c as usize] != 0)
        {
            new_edge[e] = kept_edges.len() + 1;
            kept_edges.push(e);
        }
    }
    Ok(SubsetMaps {
        new_cell,
        new_vertex,
        new_edge,
        kept_cells,
        kept_vertices,
        kept_edges,
    })
}

#[inline]
fn remap_id(v: i32, map: &[usize]) -> i32 {
    if v <= 0 {
        0
    } else {
        map[v as usize] as i32
    }
}

fn gather_f64_par(src: &[f64], kept: &[usize]) -> Vec<f64> {
    let mut out = Vec::with_capacity(kept.len() + 1);
    out.push(src[0]);
    out.par_extend(kept.par_iter().map(|&i| src[i]));
    out
}

fn gather_i32_par(src: &[i32], kept: &[usize]) -> Vec<i32> {
    let mut out = Vec::with_capacity(kept.len() + 1);
    out.push(src[0]);
    out.par_extend(kept.par_iter().map(|&i| src[i]));
    out
}

fn remap_i32_rows_par(src: &[Vec<i32>], kept: &[usize], map: &[usize]) -> Vec<Vec<i32>> {
    let mut out = Vec::with_capacity(kept.len() + 1);
    out.push(src[0].clone());
    out.par_extend(kept.par_iter().map(|&idx| {
        src[idx]
            .iter()
            .map(|&x| remap_id(x, map))
            .collect::<Vec<_>>()
    }));
    out
}

fn gather_f64_rows_par(src: &[Vec<f64>], kept: &[usize]) -> Vec<Vec<f64>> {
    let mut out = Vec::with_capacity(kept.len() + 1);
    out.push(src[0].clone());
    out.par_extend(kept.par_iter().map(|&idx| src[idx].clone()));
    out
}

fn remap_i32_pairs_par(src: &[[i32; 2]], kept: &[usize], map: &[usize]) -> Vec<[i32; 2]> {
    let mut out = Vec::with_capacity(kept.len() + 1);
    out.push(src[0]);
    out.par_extend(
        kept.par_iter()
            .map(|&idx| [remap_id(src[idx][0], map), remap_id(src[idx][1], map)]),
    );
    out
}

fn remap_edges_and_weights_par(
    src_edges: &[Vec<i32>],
    src_weights: &[Vec<f64>],
    kept: &[usize],
    new_edge: &[usize],
) -> (Vec<Vec<i32>>, Vec<Vec<f64>>) {
    let mut edges_on_edge = Vec::with_capacity(kept.len() + 1);
    let mut weights_on_edge = Vec::with_capacity(kept.len() + 1);
    edges_on_edge.push(src_edges[0].clone());
    weights_on_edge.push(src_weights[0].clone());
    let pairs: Vec<(Vec<i32>, Vec<f64>)> = kept
        .par_iter()
        .map(|&e| {
            let eoe: Vec<i32> = src_edges[e]
                .iter()
                .map(|&x| remap_id(x, new_edge))
                .collect();
            let woe: Vec<f64> = src_weights[e]
                .iter()
                .zip(eoe.iter())
                .map(|(&w, &edge)| if edge == 0 { 0.0 } else { w })
                .collect();
            (eoe, woe)
        })
        .collect();
    for (eoe, woe) in pairs {
        edges_on_edge.push(eoe);
        weights_on_edge.push(woe);
    }
    (edges_on_edge, weights_on_edge)
}

/// Preserve the supplied physical cell order while reindexing regional connectivity.
/// As with the mask adapter, `global` must be a valid one-based MPAS mesh.
pub fn subset_mpas_mesh_in_cell_order(global: &MpasMesh, cells: &[usize]) -> io::Result<MpasMesh> {
    let maps = compute_subset_maps(
        global.lat_cell.len(),
        global.lat_vertex.len(),
        global.lat_edge.len(),
        &global.cells_on_vertex,
        &global.cells_on_edge,
        cells,
    )?;

    let (edges_on_edge, weights_on_edge) = remap_edges_and_weights_par(
        &global.edges_on_edge,
        &global.weights_on_edge,
        &maps.kept_edges,
        &maps.new_edge,
    );

    Ok(MpasMesh {
        lat_cell: gather_f64_par(&global.lat_cell, &maps.kept_cells),
        lon_cell: gather_f64_par(&global.lon_cell, &maps.kept_cells),
        x_cell: gather_f64_par(&global.x_cell, &maps.kept_cells),
        y_cell: gather_f64_par(&global.y_cell, &maps.kept_cells),
        z_cell: gather_f64_par(&global.z_cell, &maps.kept_cells),
        lat_vertex: gather_f64_par(&global.lat_vertex, &maps.kept_vertices),
        lon_vertex: gather_f64_par(&global.lon_vertex, &maps.kept_vertices),
        x_vertex: gather_f64_par(&global.x_vertex, &maps.kept_vertices),
        y_vertex: gather_f64_par(&global.y_vertex, &maps.kept_vertices),
        z_vertex: gather_f64_par(&global.z_vertex, &maps.kept_vertices),
        lat_edge: gather_f64_par(&global.lat_edge, &maps.kept_edges),
        lon_edge: gather_f64_par(&global.lon_edge, &maps.kept_edges),
        x_edge: gather_f64_par(&global.x_edge, &maps.kept_edges),
        y_edge: gather_f64_par(&global.y_edge, &maps.kept_edges),
        z_edge: gather_f64_par(&global.z_edge, &maps.kept_edges),
        n_edges_on_cell: gather_i32_par(&global.n_edges_on_cell, &maps.kept_cells),
        cells_on_cell: remap_i32_rows_par(&global.cells_on_cell, &maps.kept_cells, &maps.new_cell),
        vertices_on_cell: remap_i32_rows_par(
            &global.vertices_on_cell,
            &maps.kept_cells,
            &maps.new_vertex,
        ),
        edges_on_cell: remap_i32_rows_par(&global.edges_on_cell, &maps.kept_cells, &maps.new_edge),
        cells_on_vertex: remap_i32_rows_par(
            &global.cells_on_vertex,
            &maps.kept_vertices,
            &maps.new_cell,
        ),
        edges_on_vertex: remap_i32_rows_par(
            &global.edges_on_vertex,
            &maps.kept_vertices,
            &maps.new_edge,
        ),
        cells_on_edge: remap_i32_pairs_par(&global.cells_on_edge, &maps.kept_edges, &maps.new_cell),
        vertices_on_edge: remap_i32_pairs_par(
            &global.vertices_on_edge,
            &maps.kept_edges,
            &maps.new_vertex,
        ),
        n_edges_on_edge: gather_i32_par(&global.n_edges_on_edge, &maps.kept_edges),
        edges_on_edge,
        area_cell: gather_f64_par(&global.area_cell, &maps.kept_cells),
        area_triangle: gather_f64_par(&global.area_triangle, &maps.kept_vertices),
        kite_areas_on_vertex: gather_f64_rows_par(
            &global.kite_areas_on_vertex,
            &maps.kept_vertices,
        ),
        dv_edge: gather_f64_par(&global.dv_edge, &maps.kept_edges),
        dc_edge: gather_f64_par(&global.dc_edge, &maps.kept_edges),
        angle_edge: gather_f64_par(&global.angle_edge, &maps.kept_edges),
        weights_on_edge,
        mesh_density: gather_f64_par(&global.mesh_density, &maps.kept_cells),
        nominal_min_dc: global.nominal_min_dc,
        error_segment: gather_f64_par(&global.error_segment, &maps.kept_edges),
    })
}

/// Owned variant that releases each field of `global` immediately after subsetting it.
#[cfg(test)]
pub(crate) fn subset_mpas_mesh_in_cell_order_owned(
    global: MpasMesh,
    cells: &[usize],
) -> io::Result<MpasMesh> {
    let maps = compute_subset_maps(
        global.lat_cell.len(),
        global.lat_vertex.len(),
        global.lat_edge.len(),
        &global.cells_on_vertex,
        &global.cells_on_edge,
        cells,
    )?;

    let MpasMesh {
        lat_cell: g_lat_cell,
        lon_cell: g_lon_cell,
        x_cell: g_x_cell,
        y_cell: g_y_cell,
        z_cell: g_z_cell,
        lat_vertex: g_lat_vertex,
        lon_vertex: g_lon_vertex,
        x_vertex: g_x_vertex,
        y_vertex: g_y_vertex,
        z_vertex: g_z_vertex,
        lat_edge: g_lat_edge,
        lon_edge: g_lon_edge,
        x_edge: g_x_edge,
        y_edge: g_y_edge,
        z_edge: g_z_edge,
        n_edges_on_cell: g_n_edges_on_cell,
        cells_on_cell: g_cells_on_cell,
        vertices_on_cell: g_vertices_on_cell,
        edges_on_cell: g_edges_on_cell,
        cells_on_vertex: g_cells_on_vertex,
        edges_on_vertex: g_edges_on_vertex,
        cells_on_edge: g_cells_on_edge,
        vertices_on_edge: g_vertices_on_edge,
        n_edges_on_edge: g_n_edges_on_edge,
        edges_on_edge: g_edges_on_edge,
        area_cell: g_area_cell,
        area_triangle: g_area_triangle,
        kite_areas_on_vertex: g_kite_areas_on_vertex,
        dv_edge: g_dv_edge,
        dc_edge: g_dc_edge,
        angle_edge: g_angle_edge,
        weights_on_edge: g_weights_on_edge,
        mesh_density: g_mesh_density,
        nominal_min_dc,
        error_segment: g_error_segment,
    } = global;

    let (edges_on_edge, weights_on_edge) = remap_edges_and_weights_par(
        &g_edges_on_edge,
        &g_weights_on_edge,
        &maps.kept_edges,
        &maps.new_edge,
    );
    drop(g_edges_on_edge);
    drop(g_weights_on_edge);

    let cells_on_cell = remap_i32_rows_par(&g_cells_on_cell, &maps.kept_cells, &maps.new_cell);
    drop(g_cells_on_cell);
    let vertices_on_cell =
        remap_i32_rows_par(&g_vertices_on_cell, &maps.kept_cells, &maps.new_vertex);
    drop(g_vertices_on_cell);
    let edges_on_cell = remap_i32_rows_par(&g_edges_on_cell, &maps.kept_cells, &maps.new_edge);
    drop(g_edges_on_cell);
    let cells_on_vertex =
        remap_i32_rows_par(&g_cells_on_vertex, &maps.kept_vertices, &maps.new_cell);
    drop(g_cells_on_vertex);
    let edges_on_vertex =
        remap_i32_rows_par(&g_edges_on_vertex, &maps.kept_vertices, &maps.new_edge);
    drop(g_edges_on_vertex);
    let cells_on_edge = remap_i32_pairs_par(&g_cells_on_edge, &maps.kept_edges, &maps.new_cell);
    drop(g_cells_on_edge);
    let vertices_on_edge =
        remap_i32_pairs_par(&g_vertices_on_edge, &maps.kept_edges, &maps.new_vertex);
    drop(g_vertices_on_edge);

    let kite_areas_on_vertex = gather_f64_rows_par(&g_kite_areas_on_vertex, &maps.kept_vertices);
    drop(g_kite_areas_on_vertex);

    let lat_cell = gather_f64_par(&g_lat_cell, &maps.kept_cells);
    drop(g_lat_cell);
    let lon_cell = gather_f64_par(&g_lon_cell, &maps.kept_cells);
    drop(g_lon_cell);
    let x_cell = gather_f64_par(&g_x_cell, &maps.kept_cells);
    drop(g_x_cell);
    let y_cell = gather_f64_par(&g_y_cell, &maps.kept_cells);
    drop(g_y_cell);
    let z_cell = gather_f64_par(&g_z_cell, &maps.kept_cells);
    drop(g_z_cell);

    let lat_vertex = gather_f64_par(&g_lat_vertex, &maps.kept_vertices);
    drop(g_lat_vertex);
    let lon_vertex = gather_f64_par(&g_lon_vertex, &maps.kept_vertices);
    drop(g_lon_vertex);
    let x_vertex = gather_f64_par(&g_x_vertex, &maps.kept_vertices);
    drop(g_x_vertex);
    let y_vertex = gather_f64_par(&g_y_vertex, &maps.kept_vertices);
    drop(g_y_vertex);
    let z_vertex = gather_f64_par(&g_z_vertex, &maps.kept_vertices);
    drop(g_z_vertex);

    let lat_edge = gather_f64_par(&g_lat_edge, &maps.kept_edges);
    drop(g_lat_edge);
    let lon_edge = gather_f64_par(&g_lon_edge, &maps.kept_edges);
    drop(g_lon_edge);
    let x_edge = gather_f64_par(&g_x_edge, &maps.kept_edges);
    drop(g_x_edge);
    let y_edge = gather_f64_par(&g_y_edge, &maps.kept_edges);
    drop(g_y_edge);
    let z_edge = gather_f64_par(&g_z_edge, &maps.kept_edges);
    drop(g_z_edge);

    let n_edges_on_cell = gather_i32_par(&g_n_edges_on_cell, &maps.kept_cells);
    drop(g_n_edges_on_cell);
    let n_edges_on_edge = gather_i32_par(&g_n_edges_on_edge, &maps.kept_edges);
    drop(g_n_edges_on_edge);
    let area_cell = gather_f64_par(&g_area_cell, &maps.kept_cells);
    drop(g_area_cell);
    let area_triangle = gather_f64_par(&g_area_triangle, &maps.kept_vertices);
    drop(g_area_triangle);
    let dv_edge = gather_f64_par(&g_dv_edge, &maps.kept_edges);
    drop(g_dv_edge);
    let dc_edge = gather_f64_par(&g_dc_edge, &maps.kept_edges);
    drop(g_dc_edge);
    let angle_edge = gather_f64_par(&g_angle_edge, &maps.kept_edges);
    drop(g_angle_edge);
    let mesh_density = gather_f64_par(&g_mesh_density, &maps.kept_cells);
    drop(g_mesh_density);
    let error_segment = gather_f64_par(&g_error_segment, &maps.kept_edges);
    drop(g_error_segment);

    Ok(MpasMesh {
        lat_cell,
        lon_cell,
        x_cell,
        y_cell,
        z_cell,
        lat_vertex,
        lon_vertex,
        x_vertex,
        y_vertex,
        z_vertex,
        lat_edge,
        lon_edge,
        x_edge,
        y_edge,
        z_edge,
        n_edges_on_cell,
        cells_on_cell,
        vertices_on_cell,
        edges_on_cell,
        cells_on_vertex,
        edges_on_vertex,
        cells_on_edge,
        vertices_on_edge,
        n_edges_on_edge,
        edges_on_edge,
        area_cell,
        area_triangle,
        kite_areas_on_vertex,
        dv_edge,
        dc_edge,
        angle_edge,
        weights_on_edge,
        mesh_density,
        nominal_min_dc,
        error_segment,
    })
}

fn remap_i32_fixed_par<const W: usize>(
    src: &[[i32; W]],
    kept: &[usize],
    map: &[usize],
) -> Vec<[i32; W]> {
    let mut out = Vec::with_capacity(kept.len() + 1);
    out.push(src[0]);
    out.par_extend(
        kept.par_iter()
            .map(|&idx| src[idx].map(|x| remap_id(x, map))),
    );
    out
}

fn gather_f64_fixed_par<const W: usize>(src: &[[f64; W]], kept: &[usize]) -> Vec<[f64; W]> {
    let mut out = Vec::with_capacity(kept.len() + 1);
    out.push(src[0]);
    out.par_extend(kept.par_iter().map(|&idx| src[idx]));
    out
}

fn remap_edges_and_weights_fixed_par(
    src_edges: &[[i32; 20]],
    src_weights: &[[f64; 20]],
    kept: &[usize],
    new_edge: &[usize],
) -> (Vec<[i32; 20]>, Vec<[f64; 20]>) {
    let mut edges_on_edge = Vec::with_capacity(kept.len() + 1);
    let mut weights_on_edge = Vec::with_capacity(kept.len() + 1);
    edges_on_edge.push(src_edges[0]);
    weights_on_edge.push(src_weights[0]);
    let (mapped_edges, mapped_weights): (Vec<[i32; 20]>, Vec<[f64; 20]>) = kept
        .par_iter()
        .map(|&e| {
            let eoe = src_edges[e].map(|x| remap_id(x, new_edge));
            let mut woe = src_weights[e];
            for slot in 0..20 {
                if eoe[slot] == 0 {
                    woe[slot] = 0.0;
                }
            }
            (eoe, woe)
        })
        .unzip();
    edges_on_edge.extend(mapped_edges);
    weights_on_edge.extend(mapped_weights);
    (edges_on_edge, weights_on_edge)
}

/// Owned fixed-width subsetting variant that frees each parent field immediately after remapping.
pub(crate) fn subset_compact_mpas_mesh_in_cell_order_owned(
    global: CompactMpasMesh,
    cells: &[usize],
) -> io::Result<CompactMpasMesh> {
    let maps = compute_subset_maps(
        global.lat_cell.len(),
        global.lat_vertex.len(),
        global.lat_edge.len(),
        &global.cells_on_vertex,
        &global.cells_on_edge,
        cells,
    )?;

    let CompactMpasMesh {
        lat_cell: g_lat_cell,
        lon_cell: g_lon_cell,
        x_cell: g_x_cell,
        y_cell: g_y_cell,
        z_cell: g_z_cell,
        lat_vertex: g_lat_vertex,
        lon_vertex: g_lon_vertex,
        x_vertex: g_x_vertex,
        y_vertex: g_y_vertex,
        z_vertex: g_z_vertex,
        lat_edge: g_lat_edge,
        lon_edge: g_lon_edge,
        x_edge: g_x_edge,
        y_edge: g_y_edge,
        z_edge: g_z_edge,
        n_edges_on_cell: g_n_edges_on_cell,
        cells_on_cell: g_cells_on_cell,
        vertices_on_cell: g_vertices_on_cell,
        edges_on_cell: g_edges_on_cell,
        cells_on_vertex: g_cells_on_vertex,
        edges_on_vertex: g_edges_on_vertex,
        cells_on_edge: g_cells_on_edge,
        vertices_on_edge: g_vertices_on_edge,
        n_edges_on_edge: g_n_edges_on_edge,
        edges_on_edge: g_edges_on_edge,
        area_cell: g_area_cell,
        area_triangle: g_area_triangle,
        kite_areas_on_vertex: g_kite_areas_on_vertex,
        dv_edge: g_dv_edge,
        dc_edge: g_dc_edge,
        angle_edge: g_angle_edge,
        weights_on_edge: g_weights_on_edge,
        mesh_density: g_mesh_density,
        nominal_min_dc,
        error_segment: g_error_segment,
    } = global;

    let (edges_on_edge, weights_on_edge) = remap_edges_and_weights_fixed_par(
        &g_edges_on_edge,
        &g_weights_on_edge,
        &maps.kept_edges,
        &maps.new_edge,
    );
    drop(g_edges_on_edge);
    drop(g_weights_on_edge);

    let cells_on_cell = remap_i32_fixed_par(&g_cells_on_cell, &maps.kept_cells, &maps.new_cell);
    drop(g_cells_on_cell);
    let vertices_on_cell =
        remap_i32_fixed_par(&g_vertices_on_cell, &maps.kept_cells, &maps.new_vertex);
    drop(g_vertices_on_cell);
    let edges_on_cell = remap_i32_fixed_par(&g_edges_on_cell, &maps.kept_cells, &maps.new_edge);
    drop(g_edges_on_cell);
    let cells_on_vertex =
        remap_i32_fixed_par(&g_cells_on_vertex, &maps.kept_vertices, &maps.new_cell);
    drop(g_cells_on_vertex);
    let edges_on_vertex =
        remap_i32_fixed_par(&g_edges_on_vertex, &maps.kept_vertices, &maps.new_edge);
    drop(g_edges_on_vertex);
    let cells_on_edge = remap_i32_pairs_par(&g_cells_on_edge, &maps.kept_edges, &maps.new_cell);
    drop(g_cells_on_edge);
    let vertices_on_edge =
        remap_i32_pairs_par(&g_vertices_on_edge, &maps.kept_edges, &maps.new_vertex);
    drop(g_vertices_on_edge);

    let kite_areas_on_vertex = gather_f64_fixed_par(&g_kite_areas_on_vertex, &maps.kept_vertices);
    drop(g_kite_areas_on_vertex);

    let lat_cell = gather_f64_par(&g_lat_cell, &maps.kept_cells);
    drop(g_lat_cell);
    let lon_cell = gather_f64_par(&g_lon_cell, &maps.kept_cells);
    drop(g_lon_cell);
    let x_cell = gather_f64_par(&g_x_cell, &maps.kept_cells);
    drop(g_x_cell);
    let y_cell = gather_f64_par(&g_y_cell, &maps.kept_cells);
    drop(g_y_cell);
    let z_cell = gather_f64_par(&g_z_cell, &maps.kept_cells);
    drop(g_z_cell);

    let lat_vertex = gather_f64_par(&g_lat_vertex, &maps.kept_vertices);
    drop(g_lat_vertex);
    let lon_vertex = gather_f64_par(&g_lon_vertex, &maps.kept_vertices);
    drop(g_lon_vertex);
    let x_vertex = gather_f64_par(&g_x_vertex, &maps.kept_vertices);
    drop(g_x_vertex);
    let y_vertex = gather_f64_par(&g_y_vertex, &maps.kept_vertices);
    drop(g_y_vertex);
    let z_vertex = gather_f64_par(&g_z_vertex, &maps.kept_vertices);
    drop(g_z_vertex);

    let lat_edge = gather_f64_par(&g_lat_edge, &maps.kept_edges);
    drop(g_lat_edge);
    let lon_edge = gather_f64_par(&g_lon_edge, &maps.kept_edges);
    drop(g_lon_edge);
    let x_edge = gather_f64_par(&g_x_edge, &maps.kept_edges);
    drop(g_x_edge);
    let y_edge = gather_f64_par(&g_y_edge, &maps.kept_edges);
    drop(g_y_edge);
    let z_edge = gather_f64_par(&g_z_edge, &maps.kept_edges);
    drop(g_z_edge);

    let n_edges_on_cell = gather_i32_par(&g_n_edges_on_cell, &maps.kept_cells);
    drop(g_n_edges_on_cell);
    let n_edges_on_edge = gather_i32_par(&g_n_edges_on_edge, &maps.kept_edges);
    drop(g_n_edges_on_edge);
    let area_cell = gather_f64_par(&g_area_cell, &maps.kept_cells);
    drop(g_area_cell);
    let area_triangle = gather_f64_par(&g_area_triangle, &maps.kept_vertices);
    drop(g_area_triangle);
    let dv_edge = gather_f64_par(&g_dv_edge, &maps.kept_edges);
    drop(g_dv_edge);
    let dc_edge = gather_f64_par(&g_dc_edge, &maps.kept_edges);
    drop(g_dc_edge);
    let angle_edge = gather_f64_par(&g_angle_edge, &maps.kept_edges);
    drop(g_angle_edge);
    let mesh_density = gather_f64_par(&g_mesh_density, &maps.kept_cells);
    drop(g_mesh_density);
    let error_segment = gather_f64_par(&g_error_segment, &maps.kept_edges);
    drop(g_error_segment);

    Ok(CompactMpasMesh {
        lat_cell,
        lon_cell,
        x_cell,
        y_cell,
        z_cell,
        lat_vertex,
        lon_vertex,
        x_vertex,
        y_vertex,
        z_vertex,
        lat_edge,
        lon_edge,
        x_edge,
        y_edge,
        z_edge,
        n_edges_on_cell,
        cells_on_cell,
        vertices_on_cell,
        edges_on_cell,
        cells_on_vertex,
        edges_on_vertex,
        cells_on_edge,
        vertices_on_edge,
        n_edges_on_edge,
        edges_on_edge,
        area_cell,
        area_triangle,
        kite_areas_on_vertex,
        dv_edge,
        dc_edge,
        angle_edge,
        weights_on_edge,
        mesh_density,
        nominal_min_dc,
        error_segment,
    })
}
