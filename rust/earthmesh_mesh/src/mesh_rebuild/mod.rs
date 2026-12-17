use super::*;
use crate::mesh_rebuild_seeds::{
    assign_method_c_triangle_seed_w_ids, insert_or_attach_method_c_edge,
};
use rayon::prelude::*;

#[derive(Clone, Copy, Default)]
struct RebuildHalfEdge {
    lo: usize,
    hi: usize,
    ordinal: usize,
    iw: usize,
    slot: usize,
    from: usize,
    to: usize,
}

#[derive(Clone, Copy)]
struct RebuildUniqueEdge {
    first_ordinal: usize,
    from: usize,
    to: usize,
    iw0: usize,
    slot0: usize,
    iw1: usize,
    slot1: usize,
}

pub(crate) fn method_c_mesh_from_triangle_seeds(
    nmd: usize,
    impent: [usize; 12],
    m_points: Vec<CartesianPoint>,
    face_seeds: &[MethodCTriangleSeed],
) -> io::Result<TriangularMesh> {
    require_method_c_len("m_points", m_points.len(), nmd + 1)?;

    let face_iw = assign_method_c_triangle_seed_w_ids(face_seeds)?;
    let nwd = face_iw.iter().copied().max().unwrap_or(1);
    let reserved_u_ids = face_seeds
        .iter()
        .flat_map(|seed| seed.target_iu)
        .filter(|&iu| iu > 1)
        .collect::<BTreeSet<_>>();

    let (mut u_edges, mut w_faces) = if reserved_u_ids.is_empty() {
        (0..face_seeds.len()).into_par_iter().try_for_each(|idx| {
            require_unique_active_triplet(
                "Method-C W seed M vertices",
                face_iw[idx],
                face_seeds[idx].im,
                nmd,
            )
        })?;

        let mut w_faces = vec![IcosahedronWFace::default(); nwd + 1];
        for (&iw, seed) in face_iw.iter().zip(face_seeds.iter()) {
            w_faces[iw] = IcosahedronWFace {
                npoly: 3,
                im: seed.im,
                mrlw: seed.mrlw.max(1),
                mrlw_orig: seed.mrlw_orig.max(1),
                ngr: seed.ngr.max(1),
                mrow: seed.mrow,
                ..IcosahedronWFace::default()
            };
        }

        let mut half_edges = vec![RebuildHalfEdge::default(); face_seeds.len() * 3];
        half_edges
            .par_chunks_mut(3)
            .enumerate()
            .for_each(|(idx, out)| {
                let iw = face_iw[idx];
                let im = face_seeds[idx].im;
                let directed_sides = [(im[2], im[1]), (im[0], im[2]), (im[1], im[0])];
                for (slot, (from, to)) in directed_sides.into_iter().enumerate() {
                    let (lo, hi) = method_c_edge_key(from, to);
                    out[slot] = RebuildHalfEdge {
                        lo,
                        hi,
                        ordinal: idx * 3 + slot,
                        iw,
                        slot,
                        from,
                        to,
                    };
                }
            });

        half_edges.par_sort_unstable_by_key(|h| (h.lo, h.hi, h.ordinal));

        let mut unique_edges = Vec::with_capacity(half_edges.len() / 2 + 1);
        let mut i = 0usize;
        while i < half_edges.len() {
            let key = (half_edges[i].lo, half_edges[i].hi);
            let mut end = i + 1;
            while end < half_edges.len() && (half_edges[end].lo, half_edges[end].hi) == key {
                end += 1;
            }
            let run_len = end - i;
            if run_len == 1 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("U edge is not shared by two W faces for {:?}", key),
                ));
            }
            let first = half_edges[i];
            let second = half_edges[i + 1];
            if run_len > 2 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "W face {} attaches to an edge with more than two adjacent W faces",
                        half_edges[i + 2].iw
                    ),
                ));
            }
            if !(first.from == second.to && first.to == second.from) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "W face {} shares U edge with inconsistent orientation [{}, {}]",
                        second.iw, second.from, second.to
                    ),
                ));
            }
            unique_edges.push(RebuildUniqueEdge {
                first_ordinal: first.ordinal,
                from: first.from,
                to: first.to,
                iw0: first.iw,
                slot0: first.slot,
                iw1: second.iw,
                slot1: second.slot,
            });
            i = end;
        }

        unique_edges.par_sort_unstable_by_key(|e| e.first_ordinal);

        let nud = unique_edges.len() + 1;
        let mut u_edges = vec![IcosahedronUEdge::default(); nud + 1];
        u_edges[2..]
            .par_iter_mut()
            .zip(unique_edges.par_iter())
            .for_each(|(edge, u)| {
                *edge = IcosahedronUEdge {
                    im: [u.from, u.to],
                    iw: [u.iw0, u.iw1, 1, 1, 1, 1],
                    mrlu: 1,
                    ..IcosahedronUEdge::default()
                };
            });
        for (idx, u) in unique_edges.iter().enumerate() {
            let iu = idx + 2;
            w_faces[u.iw0].iu[u.slot0] = iu;
            w_faces[u.iw1].iu[u.slot1] = iu;
        }
        (u_edges, w_faces)
    } else {
        let mut u_edges = vec![IcosahedronUEdge::default(); 2];
        let mut w_faces = vec![IcosahedronWFace::default(); nwd + 1];
        let mut edge_by_key = BTreeMap::<(usize, usize), usize>::new();
        let mut occupied_u_ids = BTreeSet::<usize>::new();
        let mut next_auto_iu = 2usize;

        for (&iw, seed) in face_iw.iter().zip(face_seeds.iter()) {
            require_unique_active_triplet("Method-C W seed M vertices", iw, seed.im, nmd)?;

            let mut face = IcosahedronWFace {
                npoly: 3,
                im: seed.im,
                mrlw: seed.mrlw.max(1),
                mrlw_orig: seed.mrlw_orig.max(1),
                ngr: seed.ngr.max(1),
                mrow: seed.mrow,
                ..IcosahedronWFace::default()
            };

            let directed_sides = [
                (seed.im[2], seed.im[1]),
                (seed.im[0], seed.im[2]),
                (seed.im[1], seed.im[0]),
            ];
            for (slot, (from, to)) in directed_sides.into_iter().enumerate() {
                let iu = insert_or_attach_method_c_edge(
                    &mut u_edges,
                    &mut edge_by_key,
                    &reserved_u_ids,
                    &mut occupied_u_ids,
                    &mut next_auto_iu,
                    iw,
                    from,
                    to,
                    face.iu[slot],
                    seed.target_iu[slot],
                )?;
                face.iu[slot] = iu;
            }

            w_faces[iw] = face;
        }
        (u_edges, w_faces)
    };

    let nud = u_edges.len() - 1;
    for iu in 2..=nud {
        let edge = u_edges[iu];
        if edge.iw[0] <= 1 || edge.iw[1] <= 1 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("U edge {iu} is not shared by two W faces"),
            ));
        }
    }

    fill_method_c_w_face_neighbors_from_edges(&mut u_edges, &mut w_faces)?;
    let mut connectivity = IcosahedronDiamondConnectivity { u_edges, w_faces };
    derive_icosahedron_u_neighbors_canonical(&mut connectivity).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            "failed to derive Method-C U-edge neighbors from rebuilt triangle mesh",
        )
    })?;
    let m_neighbors = derive_method_c_m_neighbors_from_incidence(
        nmd,
        &m_points,
        &connectivity.u_edges,
        &connectivity.w_faces,
    )?;
    let m_metadata = derive_method_c_m_metadata_from_w_faces(nmd, &connectivity.w_faces)?;

    let mesh = TriangularMesh {
        nmd,
        nud,
        nwd,
        impent,
        m_points,
        m_metadata,
        u_edges: connectivity.u_edges,
        w_faces: connectivity.w_faces,
        m_neighbors,
        m_prognostic: method_c_identity_prognostic_map(nmd),
        u_prognostic: method_c_identity_prognostic_map(nud),
        w_prognostic: method_c_identity_prognostic_map(nwd),
        // Rebuilt from external tables, so there is no earlier mesh to descend
        // from: every row is its own ancestor until a refinement pass says
        // otherwise.
        w_lineage: (0..=nwd).collect(),
        m_lineage: (0..=nmd).collect(),
    };
    mesh.validate_topology()?;
    Ok(mesh)
}
