use super::*;
use crate::mesh_incidence_ring::{
    method_c_face_incident_edges_for_m, order_method_c_m_ring_from_incidence,
};
use rayon::prelude::*;

fn dedup_tri_vertices(im: [usize; 3]) -> ([usize; 3], usize) {
    let mut uniq = im;
    if uniq[0] > uniq[1] {
        uniq.swap(0, 1);
    }
    if uniq[1] > uniq[2] {
        uniq.swap(1, 2);
    }
    if uniq[0] > uniq[1] {
        uniq.swap(0, 1);
    }
    let mut len = 1usize;
    if uniq[1] != uniq[0] {
        uniq[len] = uniq[1];
        len += 1;
    }
    if uniq[2] != uniq[len - 1] {
        uniq[len] = uniq[2];
        len += 1;
    }
    (uniq, len)
}

pub(crate) fn derive_method_c_m_neighbors_from_incidence(
    nmd: usize,
    u_edges: &[IcosahedronUEdge],
    w_faces: &[IcosahedronWFace],
) -> io::Result<Vec<IcosahedronMPointNeighbors>> {
    let mut inc_counts = vec![0u32; nmd + 1];
    let mut inc_total = 0usize;
    for face in w_faces.iter().skip(2) {
        let (uniq, ulen) = dedup_tri_vertices(face.im);
        for &im in &uniq[..ulen] {
            require_method_c_id("W face M vertex", im, nmd)?;
        }
        if ulen < 2 {
            continue;
        }
        for &im in &uniq[..ulen] {
            inc_counts[im] += 1;
            inc_total += 1;
        }
    }

    let mut inc_offsets = vec![0usize; nmd + 2];
    for im in 0..=nmd {
        inc_offsets[im + 1] = inc_offsets[im] + inc_counts[im] as usize;
    }
    let mut inc_cursor = inc_offsets[..nmd + 1].to_vec();
    let mut inc_w = vec![0usize; inc_total];
    for (iw, face) in w_faces.iter().enumerate().skip(2) {
        let (uniq, ulen) = dedup_tri_vertices(face.im);
        if ulen < 2 {
            continue;
        }
        for &im in &uniq[..ulen] {
            let slot = inc_cursor[im];
            inc_w[slot] = iw;
            inc_cursor[im] = slot + 1;
        }
    }

    let mut m_neighbors = vec![IcosahedronMPointNeighbors::default(); nmd + 1];
    if nmd >= 2 {
        m_neighbors[2..=nmd]
            .par_iter_mut()
            .enumerate()
            .try_for_each(|(offset, out)| -> io::Result<()> {
                let im = offset + 2;
                let w_slice = &inc_w[inc_offsets[im]..inc_offsets[im + 1]];
                if w_slice.is_empty() {
                    return Ok(());
                }
                let mut w_stack = [0usize; 16];
                let mut w_heap = Vec::new();
                let w_list: &[usize] = if w_slice.len() <= 16 {
                    w_stack[..w_slice.len()].copy_from_slice(w_slice);
                    w_stack[..w_slice.len()].sort_unstable();
                    let mut n = 0usize;
                    for i in 0..w_slice.len() {
                        if n == 0 || w_stack[i] != w_stack[n - 1] {
                            w_stack[n] = w_stack[i];
                            n += 1;
                        }
                    }
                    &w_stack[..n]
                } else {
                    w_heap.extend_from_slice(w_slice);
                    w_heap.sort_unstable();
                    w_heap.dedup();
                    &w_heap
                };

                if !(3..=7).contains(&w_list.len()) {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "M point {im} has unsupported Method-C incident face count {}",
                            w_list.len()
                        ),
                    ));
                }

                let mut valid_w_stack = [0usize; 16];
                let mut valid_w_len = 0usize;
                let mut valid_w_heap = Vec::new();
                let mut use_heap_hits = false;
                let mut edge_hits_stack = [(0usize, 0usize); 24];
                let mut edge_hits_len = 0usize;
                let mut edge_hits_map = BTreeMap::<usize, usize>::new();

                for &iw in w_list {
                    let Ok(incident) = method_c_face_incident_edges_for_m(im, iw, u_edges, w_faces)
                    else {
                        continue;
                    };
                    if valid_w_heap.is_empty() && valid_w_len < valid_w_stack.len() {
                        valid_w_stack[valid_w_len] = iw;
                        valid_w_len += 1;
                    } else {
                        if valid_w_heap.is_empty() {
                            valid_w_heap.extend_from_slice(&valid_w_stack[..valid_w_len]);
                        }
                        valid_w_heap.push(iw);
                    }
                    for iu in incident {
                        if !use_heap_hits {
                            if let Some(entry) =
                                edge_hits_stack[..edge_hits_len].iter_mut().find(|e| e.0 == iu)
                            {
                                entry.1 += 1;
                            } else if edge_hits_len < edge_hits_stack.len() {
                                edge_hits_stack[edge_hits_len] = (iu, 1);
                                edge_hits_len += 1;
                            } else {
                                for &(k, v) in &edge_hits_stack[..edge_hits_len] {
                                    edge_hits_map.insert(k, v);
                                }
                                *edge_hits_map.entry(iu).or_insert(0) += 1;
                                use_heap_hits = true;
                            }
                        } else {
                            *edge_hits_map.entry(iu).or_insert(0) += 1;
                        }
                    }
                }

                let valid_w_list: &[usize] = if valid_w_heap.is_empty() {
                    &valid_w_stack[..valid_w_len]
                } else {
                    &valid_w_heap
                };
                if valid_w_list.len() < 3 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "M point {im} has too few incident W faces after filtering malformed ring entries: {}",
                            valid_w_list.len()
                        ),
                    ));
                }

                let mut u_stack = [0usize; 16];
                let mut u_len = 0usize;
                let mut u_heap = Vec::new();
                if !use_heap_hits {
                    for &(iu, hits) in &edge_hits_stack[..edge_hits_len] {
                        if hits >= 2 {
                            if u_heap.is_empty() && u_len < u_stack.len() {
                                u_stack[u_len] = iu;
                                u_len += 1;
                            } else {
                                if u_heap.is_empty() {
                                    u_heap.extend_from_slice(&u_stack[..u_len]);
                                }
                                u_heap.push(iu);
                            }
                        }
                    }
                } else {
                    for (iu, hits) in edge_hits_map {
                        if hits >= 2 {
                            u_heap.push(iu);
                        }
                    }
                }
                let u_list: &[usize] = if u_heap.is_empty() {
                    u_stack[..u_len].sort_unstable();
                    let mut n = 0usize;
                    for i in 0..u_len {
                        if n == 0 || u_stack[i] != u_stack[n - 1] {
                            u_stack[n] = u_stack[i];
                            n += 1;
                        }
                    }
                    &u_stack[..n]
                } else {
                    u_heap.sort_unstable();
                    u_heap.dedup();
                    &u_heap
                };

                if !(3..=7).contains(&u_list.len()) {
                    let edge_vertices = u_list
                        .iter()
                        .map(|&iu| (iu, u_edges[iu].im, u_edges[iu].iw))
                        .collect::<Vec<_>>();
                    let face_vertices = w_list
                        .iter()
                        .map(|&iw| (iw, w_faces[iw].im))
                        .collect::<Vec<_>>();
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!(
                            "M point {im} has unsupported Method-C incidence: {} U edges {:?}, {} W faces {:?}",
                            u_list.len(),
                            edge_vertices,
                            w_list.len(),
                            face_vertices
                        ),
                    ));
                }

                let (ordered_u, ordered_w) =
                    order_method_c_m_ring_from_incidence(im, u_list, valid_w_list, u_edges, w_faces)?;
                let mut neighbor = IcosahedronMPointNeighbors {
                    npoly: ordered_u.len(),
                    ..IcosahedronMPointNeighbors::default()
                };
                for (slot, (&iu, &iw)) in ordered_u.iter().zip(ordered_w.iter()).enumerate() {
                    neighbor.iu[slot] = iu;
                    neighbor.iw[slot] = iw;
                }
                *out = neighbor;
                Ok(())
            })?;
    }

    Ok(m_neighbors)
}
