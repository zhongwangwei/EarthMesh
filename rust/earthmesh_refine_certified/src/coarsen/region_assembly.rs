//! The whole sphere from a built region (on-demand reverse coarsening,
//! design B1f in `docs/certified_mesh/on_demand_reverse_coarsening.md`).
//!
//! A region run leaves the coarsened region R and its frame F in its state and
//! the settled base faces S at the level they coarsened to. The whole sphere is
//! those faces together, and it must be the mesh the whole-sphere run ends
//! with: vertices numbered by their finest slot (the order of their origins),
//! leaf faces in address order with their corners in source order, the
//! transition triangles after them -- what `rebuild_from_leaf_set` builds.

use super::{ComponentTransactionState, SettledRegion};
use crate::mother_grid::region::descendant_faces;
use crate::mother_grid::{
    push_oriented, vertex_origin, MotherGrid, TriangleAddress, TriangleOrientation, VertexOrigin,
};
use earthmesh_mesh::{orientation_on_sphere, CartesianPoint, MeshState, Sign};
use rayon::prelude::*;
use std::collections::{BTreeSet, HashMap};

/// The whole sphere's final mesh.
#[derive(Debug, Clone, PartialEq)]
pub struct AssembledSphere {
    pub mesh: MeshState,
    /// Origin of each vertex slot (the reserved slots have none).
    pub origins: Vec<Option<VertexOrigin>>,
    /// Delivered level of each active vertex, in slot order.
    pub delivered_levels: Vec<usize>,
}

/// The corner `corner` of the leaf `leaf` as `source_corner_site` finds it:
/// down the corner's children to the finest level, then that face's corner in
/// the order `generate` stores it.
fn finest_corner_origin_on(
    mut leaf: TriangleAddress,
    corner: usize,
    finest_n: usize,
    base: &[CartesianPoint; 12],
) -> Result<VertexOrigin, String> {
    while leaf.n < finest_n {
        let children = leaf
            .children_2_to_1()
            .ok_or_else(|| format!("invalid hierarchy leaf {leaf:?}"))?;
        let child = match (leaf.orientation, corner) {
            (TriangleOrientation::Up, corner) => corner,
            (TriangleOrientation::Down, 0) => 0,
            (TriangleOrientation::Down, 1) => 2,
            (TriangleOrientation::Down, _) => 1,
        };
        leaf = children[child];
    }
    let lattice_corners = crate::mother_grid::region::face_lattice_corners(leaf);
    let mut corners = [VertexOrigin {
        face: 0,
        i: 0,
        j: 0,
    }; 3];
    for (slot, (i, j)) in corners.iter_mut().zip(lattice_corners) {
        *slot = vertex_origin(finest_n, leaf.base_face, i, j)?;
    }
    let positions = [
        crate::mother_grid::region::origin_position_on(finest_n, corners[0], base)?,
        crate::mother_grid::region::origin_position_on(finest_n, corners[1], base)?,
        crate::mother_grid::region::origin_position_on(finest_n, corners[2], base)?,
    ];
    // `generate` stores the face through `push_oriented`, which swaps the last
    // two corners of a negatively oriented face.
    let mut order = [0usize, 1, 2];
    match orientation_on_sphere(positions[0], positions[1], positions[2]) {
        Ok(Sign::Positive) => {}
        Ok(Sign::Negative) => order.swap(1, 2),
        Ok(Sign::Zero) => return Err("degenerate mother-grid triangle".into()),
        Err(error) => return Err(error.to_string()),
    }
    Ok(corners[order[corner]])
}

fn finest_face_corners_on(
    face: TriangleAddress,
    finest_n: usize,
    base: &[CartesianPoint; 12],
) -> Result<[VertexOrigin; 3], String> {
    Ok([
        finest_corner_origin_on(face, 0, finest_n, base)?,
        finest_corner_origin_on(face, 1, finest_n, base)?,
        finest_corner_origin_on(face, 2, finest_n, base)?,
    ])
}

fn finest_face_corners(
    face: TriangleAddress,
    finest_n: usize,
) -> Result<[VertexOrigin; 3], String> {
    let base = crate::mother_grid::icosahedron_vertices();
    finest_face_corners_on(face, finest_n, &base)
}

/// The whole sphere from a region run's final `state` over `source` (the
/// finest mother built over R and F), with the settled base faces at
/// `settled_n` and their cells at `settled_level`.
pub fn assemble_region_sphere(
    source: &MotherGrid,
    state: &ComponentTransactionState,
    settled: &SettledRegion,
    settled_n: usize,
    settled_level: usize,
) -> Result<AssembledSphere, String> {
    let settled_faces = descendant_faces(settled.listed_faces()?.iter().copied(), settled_n)?;
    assemble_region_sphere_stream(source, state, settled_level, settled_faces.len(), || {
        Ok(settled_faces.iter().copied())
    })
}

/// The whole sphere from a region run's final `state` over `source`, deriving
/// the settled faces by complement against `built_bases` without listing all
/// settled base faces up front.
pub fn assemble_region_sphere_with_built(
    source: &MotherGrid,
    state: &ComponentTransactionState,
    built_bases: &BTreeSet<TriangleAddress>,
    base_subdivision: usize,
    settled_n: usize,
    settled_level: usize,
) -> Result<AssembledSphere, String> {
    if base_subdivision == 0
        || settled_n < base_subdivision
        || !settled_n.is_multiple_of(base_subdivision)
    {
        return Err(format!(
            "invalid settled subdivision {settled_n} for base {base_subdivision}"
        ));
    }
    let ratio = settled_n / base_subdivision;
    let whole_base_faces = 20usize
        .checked_mul(base_subdivision)
        .and_then(|faces| faces.checked_mul(base_subdivision))
        .ok_or_else(|| "base face count overflows".to_string())?;
    let settled_base_count = whole_base_faces.saturating_sub(built_bases.len());
    let settled_count_hint = settled_base_count.saturating_mul(ratio.saturating_mul(ratio));
    if settled_n == base_subdivision {
        return assemble_region_sphere_parallel_base(
            source,
            state,
            built_bases,
            base_subdivision,
            settled_level,
            settled_count_hint,
        );
    }
    let settled_faces = descendant_faces(
        super::region_plan::faces_in_order(base_subdivision)
            .filter(|face| !built_bases.contains(face)),
        settled_n,
    )?;
    assemble_region_sphere_stream(source, state, settled_level, settled_faces.len(), || {
        Ok(settled_faces.iter().copied())
    })
}

fn assemble_region_sphere_stream<'a, I>(
    source: &MotherGrid,
    state: &ComponentTransactionState,
    settled_level: usize,
    settled_count_hint: usize,
    settled_iter: impl Fn() -> Result<I, String>,
) -> Result<AssembledSphere, String>
where
    I: Iterator<Item = TriangleAddress> + 'a,
{
    let region = source
        .region
        .as_ref()
        .ok_or_else(|| "the sphere is assembled from a built region".to_string())?;
    let finest_n = source.subdivision;
    let mesh = state.mesh();

    // Vertices by origin: the region's, at their final positions, then the
    // settled faces' corners, at their lattice positions.
    let vertex_hint = mesh.mesh.vertex_count() + settled_count_hint / 2 + 16;
    let mut vertices = HashMap::<VertexOrigin, (CartesianPoint, usize)>::with_capacity(vertex_hint);
    for compact in mesh.mesh.active_vertex_slots() {
        let slot = mesh.source_vertex_slots[compact]
            .ok_or_else(|| format!("compact vertex {compact} has no source slot"))?;
        let origin = region
            .origin(slot)
            .ok_or_else(|| format!("source slot {slot} has no origin"))?;
        let level = state.source_delivered_levels()[slot]
            .ok_or_else(|| format!("source slot {slot} has no delivered level"))?;
        vertices.insert(origin, (mesh.mesh.vertices()[compact], level));
    }
    for face in settled_iter()? {
        for origin in finest_face_corners(face, finest_n)? {
            if let std::collections::hash_map::Entry::Vacant(entry) = vertices.entry(origin) {
                entry.insert((
                    crate::mother_grid::region::origin_position(finest_n, origin)?,
                    settled_level,
                ));
            }
        }
    }

    let mut ordered_vertices = vertices.into_iter().collect::<Vec<_>>();
    ordered_vertices.sort_unstable_by_key(|(origin, _)| *origin);

    let mut slot_of = HashMap::with_capacity(ordered_vertices.len());
    let mut lattice = Vec::with_capacity(ordered_vertices.len() + 2);
    let mut positions = Vec::with_capacity(ordered_vertices.len() + 2);
    let mut origins = Vec::with_capacity(ordered_vertices.len() + 2);
    let mut delivered_levels = Vec::with_capacity(ordered_vertices.len());
    lattice.resize(2, CartesianPoint::new(0.0, 0.0, 0.0));
    positions.resize(2, CartesianPoint::new(0.0, 0.0, 0.0));
    origins.resize(2, None);
    for (origin, (position, level)) in ordered_vertices {
        slot_of.insert(origin, lattice.len());
        lattice.push(crate::mother_grid::region::origin_position(
            finest_n, origin,
        )?);
        positions.push(position);
        origins.push(Some(origin));
        delivered_levels.push(level);
    }

    // Leaves in address order, oriented at their lattice positions as the
    // rebuild orients them; then the transition triangles.
    let mut region_leaves = Vec::with_capacity(mesh.mesh.triangle_count());
    for face in mesh.mesh.active_triangle_slots() {
        if let Some(address) = mesh.triangle_addresses[face] {
            region_leaves.push(address);
        }
    }
    region_leaves.sort_unstable();

    let transition_count: usize = state
        .custom_transition_triangles()
        .values()
        .map(Vec::len)
        .sum();
    let mut triangles =
        Vec::with_capacity(region_leaves.len() + settled_count_hint + transition_count + 2);
    triangles.resize(2, [1usize; 3]);

    let mut settled_stream = settled_iter()?.peekable();
    let mut region_idx = 0usize;
    while region_idx < region_leaves.len() || settled_stream.peek().is_some() {
        let take_region = match (region_leaves.get(region_idx), settled_stream.peek()) {
            (Some(region_leaf), Some(settled_leaf)) => region_leaf <= settled_leaf,
            (Some(_), None) => true,
            (None, Some(_)) => false,
            (None, None) => unreachable!(),
        };
        if take_region {
            let leaf = region_leaves[region_idx];
            region_idx += 1;
            let mut corners = [0usize; 3];
            for (corner, slot) in corners.iter_mut().enumerate() {
                let fine = super::core_condensation::source_corner_site(source, leaf, corner)?;
                *slot = slot_of[&region
                    .origin(fine)
                    .ok_or_else(|| format!("source slot {fine} has no origin"))?];
            }
            push_oriented(&mut triangles, &lattice, corners)?;
        } else {
            let leaf = settled_stream.next().expect("checked peek");
            let corners = finest_face_corners(leaf, finest_n)?.map(|origin| slot_of[&origin]);
            push_oriented(&mut triangles, &lattice, corners)?;
        }
    }
    for triangles_of_parent in state.custom_transition_triangles().values() {
        for &triangle in triangles_of_parent {
            let mut corners = [0usize; 3];
            for (corner, slot) in corners.iter_mut().zip(triangle) {
                *corner = slot_of[&region
                    .origin(slot)
                    .ok_or_else(|| format!("source slot {slot} has no origin"))?];
            }
            push_oriented(&mut triangles, &lattice, corners)?;
        }
    }
    let mesh = MeshState::from_parts(positions, triangles).map_err(|errors| {
        errors
            .into_iter()
            .map(|error| error.to_string())
            .collect::<Vec<_>>()
            .join("; ")
    })?;
    Ok(AssembledSphere {
        mesh,
        origins,
        delivered_levels,
    })
}

fn base_face_settled_in_order<'a>(
    base_face: u8,
    n: usize,
    built_bases: &'a BTreeSet<TriangleAddress>,
) -> impl Iterator<Item = TriangleAddress> + 'a {
    (0..n).flat_map(move |i| {
        (0..n - i).flat_map(move |j| {
            [TriangleOrientation::Up, TriangleOrientation::Down]
                .into_iter()
                .filter(move |&orientation| orientation == TriangleOrientation::Up || i + j + 1 < n)
                .map(move |orientation| TriangleAddress {
                    base_face,
                    i,
                    j,
                    n,
                    orientation,
                })
                .filter(move |face| !built_bases.contains(face))
        })
    })
}

#[inline]
fn tri_bitmap_index(base_subdivision: usize, bi: usize, bj: usize) -> usize {
    bi * (2 * (base_subdivision + 1) - bi + 1) / 2 + bj
}

fn assemble_region_sphere_parallel_base(
    source: &MotherGrid,
    state: &ComponentTransactionState,
    built_bases: &BTreeSet<TriangleAddress>,
    base_subdivision: usize,
    settled_level: usize,
    settled_count_hint: usize,
) -> Result<AssembledSphere, String> {
    let region = source
        .region
        .as_ref()
        .ok_or_else(|| "the sphere is assembled from a built region".to_string())?;
    let finest_n = source.subdivision;
    let mesh = state.mesh();
    let ico_base = crate::mother_grid::icosahedron_vertices();

    let mut region_overrides =
        HashMap::<VertexOrigin, (CartesianPoint, usize)>::with_capacity(mesh.mesh.vertex_count());
    for compact in mesh.mesh.active_vertex_slots() {
        let slot = mesh.source_vertex_slots[compact]
            .ok_or_else(|| format!("compact vertex {compact} has no source slot"))?;
        let origin = region
            .origin(slot)
            .ok_or_else(|| format!("source slot {slot} has no origin"))?;
        let level = state.source_delivered_levels()[slot]
            .ok_or_else(|| format!("source slot {slot} has no delivered level"))?;
        region_overrides.insert(origin, (mesh.mesh.vertices()[compact], level));
    }

    let use_bitmap = base_subdivision > 0 && finest_n.is_multiple_of(base_subdivision);
    let scale = if use_bitmap {
        finest_n / base_subdivision
    } else {
        1
    };
    let bitmap_len = if use_bitmap {
        (base_subdivision + 1) * (base_subdivision + 2) / 2
    } else {
        0
    };

    let face_origins = (0..20u8)
        .into_par_iter()
        .map(|base_face| -> Result<Vec<VertexOrigin>, String> {
            let mut grid_seen = vec![0u8; bitmap_len];
            let mut extra = Vec::<VertexOrigin>::new();
            for face in base_face_settled_in_order(base_face, base_subdivision, built_bases) {
                for origin in finest_face_corners_on(face, finest_n, &ico_base)? {
                    if use_bitmap
                        && origin.face == base_face
                        && origin.i.is_multiple_of(scale)
                        && origin.j.is_multiple_of(scale)
                    {
                        let bi = origin.i / scale;
                        let bj = origin.j / scale;
                        if bi <= base_subdivision && bj <= base_subdivision - bi {
                            grid_seen[tri_bitmap_index(base_subdivision, bi, bj)] = 1;
                            continue;
                        }
                    }
                    extra.push(origin);
                }
            }
            let mut local = Vec::with_capacity(extra.len() + settled_count_hint / 40 + 64);
            if use_bitmap {
                let mut idx = 0usize;
                for bi in 0..=base_subdivision {
                    for bj in 0..=(base_subdivision - bi) {
                        if grid_seen[idx] != 0 {
                            local.push(VertexOrigin {
                                face: base_face,
                                i: bi * scale,
                                j: bj * scale,
                            });
                        }
                        idx += 1;
                    }
                }
            }
            extra.sort_unstable();
            extra.dedup();
            local.extend(extra);
            Ok(local)
        })
        .collect::<Result<Vec<_>, String>>()?;

    let total_raw: usize =
        face_origins.iter().map(Vec::len).sum::<usize>() + region_overrides.len();
    let mut ordered_origins = Vec::with_capacity(total_raw);
    for local in face_origins {
        ordered_origins.extend(local);
    }
    ordered_origins.extend(region_overrides.keys().copied());
    ordered_origins.par_sort_unstable();
    ordered_origins.dedup();

    let built_verts = ordered_origins
        .par_iter()
        .map(
            |&origin| -> Result<(CartesianPoint, CartesianPoint, usize), String> {
                let lat =
                    crate::mother_grid::region::origin_position_on(finest_n, origin, &ico_base)?;
                let (pos, lvl) = region_overrides
                    .get(&origin)
                    .copied()
                    .unwrap_or((lat, settled_level));
                Ok((lat, pos, lvl))
            },
        )
        .collect::<Result<Vec<_>, String>>()?;
    drop(region_overrides);

    let zero_pt = CartesianPoint::new(0.0, 0.0, 0.0);
    let mut lattice = vec![zero_pt; 2];
    lattice.par_extend(built_verts.par_iter().map(|&(lat, _, _)| lat));
    let mut positions = vec![zero_pt; 2];
    positions.par_extend(built_verts.par_iter().map(|&(_, pos, _)| pos));
    let mut origins = vec![None; 2];
    origins.par_extend(ordered_origins.par_iter().map(|&o| Some(o)));
    let delivered_levels: Vec<usize> = built_verts.par_iter().map(|&(_, _, lvl)| lvl).collect();
    drop(built_verts);

    let stride = finest_n + 1;
    let num_buckets = 20 * stride;
    let row_offsets: Vec<usize> = (0..=num_buckets)
        .into_par_iter()
        .map(|bucket| {
            ordered_origins.partition_point(|o| (o.face as usize) * stride + o.i < bucket)
        })
        .collect();
    let slot_of = |origin: VertexOrigin| -> Result<usize, String> {
        let bucket = (origin.face as usize) * stride + origin.i;
        let start = row_offsets[bucket];
        let end = row_offsets[bucket + 1];
        ordered_origins[start..end]
            .binary_search_by_key(&origin.j, |o| o.j)
            .map(|idx| start + idx + 2)
            .map_err(|_| format!("assembled vertex origin {origin:?} missing from index"))
    };

    let mut region_leaves = Vec::with_capacity(mesh.mesh.triangle_count());
    for face in mesh.mesh.active_triangle_slots() {
        if let Some(address) = mesh.triangle_addresses[face] {
            region_leaves.push(address);
        }
    }
    region_leaves.par_sort_unstable();

    let mut face_ranges = [(0usize, 0usize); 20];
    {
        let mut cursor = 0usize;
        for (base_face, range) in face_ranges.iter_mut().enumerate() {
            let start = cursor;
            while cursor < region_leaves.len() && region_leaves[cursor].base_face == base_face as u8
            {
                cursor += 1;
            }
            *range = (start, cursor);
        }
    }

    let face_triangles = (0..20u8)
        .into_par_iter()
        .map(|base_face| -> Result<Vec<[usize; 3]>, String> {
            let (start, end) = face_ranges[base_face as usize];
            let local_leaves = &region_leaves[start..end];
            let mut local_tris = Vec::with_capacity(local_leaves.len() + settled_count_hint / 20);
            let mut settled_stream =
                base_face_settled_in_order(base_face, base_subdivision, built_bases).peekable();
            let mut region_idx = 0usize;
            while region_idx < local_leaves.len() || settled_stream.peek().is_some() {
                let take_region = match (local_leaves.get(region_idx), settled_stream.peek()) {
                    (Some(region_leaf), Some(settled_leaf)) => region_leaf <= settled_leaf,
                    (Some(_), None) => true,
                    (None, Some(_)) => false,
                    (None, None) => unreachable!(),
                };
                if take_region {
                    let leaf = local_leaves[region_idx];
                    region_idx += 1;
                    let mut corners = [0usize; 3];
                    for (corner, slot) in corners.iter_mut().enumerate() {
                        let fine =
                            super::core_condensation::source_corner_site(source, leaf, corner)?;
                        let origin = region
                            .origin(fine)
                            .ok_or_else(|| format!("source slot {fine} has no origin"))?;
                        *slot = slot_of(origin)?;
                    }
                    push_oriented(&mut local_tris, &lattice, corners)?;
                } else {
                    let leaf = settled_stream.next().expect("checked peek");
                    let raw = finest_face_corners_on(leaf, finest_n, &ico_base)?;
                    let corners = [slot_of(raw[0])?, slot_of(raw[1])?, slot_of(raw[2])?];
                    push_oriented(&mut local_tris, &lattice, corners)?;
                }
            }
            Ok(local_tris)
        })
        .collect::<Result<Vec<_>, String>>()?;

    let total_leaf_tris: usize = face_triangles.iter().map(Vec::len).sum();
    let transition_count: usize = state
        .custom_transition_triangles()
        .values()
        .map(Vec::len)
        .sum();
    let mut triangles = Vec::with_capacity(total_leaf_tris + transition_count + 2);
    triangles.resize(2 + total_leaf_tris, [1usize; 3]);
    {
        let mut rest = &mut triangles[2..];
        let mut dst_slices = Vec::with_capacity(face_triangles.len());
        for face_tris in &face_triangles {
            let (head, tail) = rest.split_at_mut(face_tris.len());
            dst_slices.push(head);
            rest = tail;
        }
        dst_slices
            .into_par_iter()
            .zip(face_triangles.into_par_iter())
            .for_each(|(dst, src)| dst.copy_from_slice(&src));
    }
    for triangles_of_parent in state.custom_transition_triangles().values() {
        for &triangle in triangles_of_parent {
            let mut corners = [0usize; 3];
            for (corner, slot) in corners.iter_mut().zip(triangle) {
                let origin = region
                    .origin(slot)
                    .ok_or_else(|| format!("source slot {slot} has no origin"))?;
                *corner = slot_of(origin)?;
            }
            push_oriented(&mut triangles, &lattice, corners)?;
        }
    }
    drop(ordered_origins);
    drop(row_offsets);
    drop(lattice);
    let mesh = MeshState::from_parts(positions, triangles).map_err(|errors| {
        errors
            .into_iter()
            .map(|error| error.to_string())
            .collect::<Vec<_>>()
            .join("; ")
    })?;
    Ok(AssembledSphere {
        mesh,
        origins,
        delivered_levels,
    })
}

#[cfg(test)]
mod tests {
    use super::tri_bitmap_index;

    #[test]
    fn tri_bitmap_index_is_bijective_over_triangular_lattice() {
        for b in [1usize, 4, 16, 64] {
            let total = (b + 1) * (b + 2) / 2;
            let mut seq = 0usize;
            for bi in 0..=b {
                for bj in 0..=(b - bi) {
                    assert_eq!(tri_bitmap_index(b, bi, bj), seq);
                    seq += 1;
                }
            }
            assert_eq!(seq, total);
        }
    }
}
