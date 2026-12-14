use std::io;

use rayon::prelude::*;

use crate::UnstructuredMesh;

pub fn cells_on_triangle_one_based_from_mesh(
    mesh: &UnstructuredMesh,
) -> io::Result<Vec<[usize; 3]>> {
    mesh.m_to_w
        .par_iter()
        .enumerate()
        .map(|(row_idx, row)| {
            let mut out = [0usize; 3];
            for (slot, value) in row.iter().copied().enumerate() {
                if value < 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("m_to_w row {row_idx} slot {slot} has negative cell id {value}"),
                    ));
                }
                let value = value as usize;
                if value >= mesh.w_points.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "m_to_w row {row_idx} canonicals cell id {value}, but only {} cell rows exist",
                            mesh.w_points.len()
                        ),
                    ));
                }
                out[slot] = value;
            }
            Ok(out)
        })
        .collect()
}

pub fn triangles_on_cell_one_based_from_mesh(
    mesh: &UnstructuredMesh,
) -> io::Result<Vec<Vec<usize>>> {
    mesh.w_to_m
        .par_iter()
        .enumerate()
        .map(|(row_idx, row)| {
            let mut out = Vec::with_capacity(row.len());
            for (slot, value) in row.iter().copied().enumerate() {
                if value < 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "w_to_m row {row_idx} slot {slot} has negative triangle id {value}"
                        ),
                    ));
                }
                let value = value as usize;
                if value >= mesh.m_points.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "w_to_m row {row_idx} canonicals triangle id {value}, but only {} triangle rows exist",
                            mesh.m_points.len()
                        ),
                    ));
                }
                out.push(value);
            }
            Ok(out)
        })
        .collect()
}

pub(crate) fn triangles_on_cell_fixed10_one_based_from_mesh(
    mesh: &UnstructuredMesh,
) -> io::Result<Vec<[u32; 10]>> {
    mesh.w_to_m
        .par_iter()
        .enumerate()
        .map(|(row_idx, row)| {
            if row.len() > 10 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "w_to_m row {row_idx} width {} exceeds MPAS maxEdges 10",
                        row.len()
                    ),
                ));
            }
            let mut out = [0u32; 10];
            for (slot, value) in row.iter().copied().enumerate() {
                if value < 0 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "w_to_m row {row_idx} slot {slot} has negative triangle id {value}"
                        ),
                    ));
                }
                let value_usize = value as usize;
                if value_usize >= mesh.m_points.len() {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "w_to_m row {row_idx} canonicals triangle id {value}, but only {} triangle rows exist",
                            mesh.m_points.len()
                        ),
                    ));
                }
                out[slot] = value as u32;
            }
            Ok(out)
        })
        .collect()
}

pub fn n_edges_on_cell_usize_from_mesh(mesh: &UnstructuredMesh) -> io::Result<Vec<usize>> {
    mesh.n_w_to_m
        .par_iter()
        .enumerate()
        .map(|(idx, value)| {
            if *value < 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("n_w_to_m row {idx} has negative edge count {value}"),
                ));
            }
            Ok(*value as usize)
        })
        .collect()
}
