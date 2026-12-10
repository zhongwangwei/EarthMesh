use std::io;

use super::*;
use rayon::prelude::*;

pub(crate) fn fill_method_c_w_face_neighbors_from_edges(
    u_edges: &mut [IcosahedronUEdge],
    w_faces: &mut [IcosahedronWFace],
) -> io::Result<()> {
    let nwd = w_faces.len().saturating_sub(1);
    if nwd < 2 {
        return Ok(());
    }
    w_faces[2..=nwd]
        .par_iter_mut()
        .enumerate()
        .try_for_each(|(offset, face)| -> io::Result<()> {
            let iw = offset + 2;
            for slot in 0..3 {
                let iu = face.iu[slot];
                let edge = u_edges[iu];
                let other_iw = if edge.iw[0] == iw {
                    edge.iw[1]
                } else if edge.iw[1] == iw {
                    edge.iw[0]
                } else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("W face {iw} edge slot {slot} points at U edge {iu}, but edge does not point back"),
                    ));
                };
                require_method_c_id("Method-C W neighbor face", other_iw, nwd)?;
                face.iw[slot] = other_iw;
            }
            Ok(())
        })?;

    let inner_iw: Vec<[usize; 3]> = w_faces
        .par_iter()
        .map(|f| [f.iw[0], f.iw[1], f.iw[2]])
        .collect();
    w_faces[2..=nwd].par_iter_mut().enumerate().try_for_each(
        |(offset, face)| -> io::Result<()> {
            let iw = offset + 2;
            let [iw1, iw2, iw3] = inner_iw[iw];
            require_method_c_id("Method-C W inner neighbor", iw1, nwd)?;
            require_method_c_id("Method-C W inner neighbor", iw2, nwd)?;
            require_method_c_id("Method-C W inner neighbor", iw3, nwd)?;

            let pair1 = tri_neighbors_outer_w_pair(iw, inner_iw[iw1]);
            let pair2 = tri_neighbors_outer_w_pair(iw, inner_iw[iw2]);
            let pair3 = tri_neighbors_outer_w_pair(iw, inner_iw[iw3]);

            face.iw[3] = pair1[0];
            face.iw[4] = pair1[1];
            face.iw[5] = pair2[0];
            face.iw[6] = pair2[1];
            face.iw[7] = pair3[0];
            face.iw[8] = pair3[1];
            Ok(())
        },
    )?;

    Ok(())
}
