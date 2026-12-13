use super::*;
use rayon::prelude::*;
use std::collections::HashMap;
use std::sync::atomic::{AtomicU32, Ordering};

/// Result of pruning a masked domain down to its largest edge-connected piece.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct LargestComponentRetention {
    /// Edge-connected components the carved domain started out with.
    pub component_count: usize,
    /// Cell count of the component that was kept.
    pub retained_cell_count: usize,
    /// Canonical ids of the cells dropped from the domain, ascending.
    pub removed_cell_ids: Vec<usize>,
    /// How many of the dropped cells came from splitting non-manifold vertex fans.
    pub non_manifold_removed_cell_count: usize,
    /// Cells dropped with a component that held demanded ground but was not the
    /// largest. A named water body that the domain simply does not reach.
    pub demanded_component_removed_cell_count: usize,
    /// Demanded cells dropped anyway because they were left alone.
    ///
    /// Demand keeps a component whatever its size, but it cannot make a lone
    /// cell usable: with no edge neighbour it exchanges nothing with the rest
    /// of the mesh, and the `orphan_cell` gate rejects it. Such a cell goes,
    /// and this is how many did, so a run can say the region it named came out
    /// too thin to keep rather than lose it in silence.
    pub demanded_isolated_removed_cell_count: usize,
}

/// Keep only the largest edge-connected component of the masked domain.
///
/// A land/sea carve marks cells purely by their own centre sample, so a coastal
/// domain routinely ends up with cells that touch the main body at a single
/// vertex, or not at all — narrow bays and river mouths whose water channel is
/// thinner than one cell. Those pieces fail the `orphan_cell`,
/// `disconnected_mesh`, and `non_manifold_vertex_fan` topology gates, and no
/// amount of refinement repairs them (finer cells resolve *more* small bays).
///
/// Two cells are adjacent here when they share **two** vertices, i.e. a full
/// edge — the same adjacency the quality checker uses, so vertex-only contacts
/// do not hold a piece in the domain. Ties on component size are broken by the
/// smallest canonical cell id so the retained mesh is deterministic.
///
/// Pinch points are handled too: a vertex where the water body touches itself at
/// a single point leaves two incident-cell fans that share no edge, which the
/// `non_manifold_vertex_fan` gate rejects even when both fans reach the main body
/// some other way. Each such vertex keeps only its largest fan. Fan splitting and
/// component selection run alternately until the domain stops changing, since
/// either one can expose new work for the other.
///
/// `is_in_domain` uses the Canonical 1-based convention: entries equal to `1`
/// are in-domain, and dropped cells are set to `-1`, matching
/// [`remove_isolated_ocean_one_based`](super::remove_isolated_ocean_one_based).
pub fn retain_largest_edge_connected_component_one_based(
    is_in_domain: &mut [i32],
    center_neighbors: &[Vec<usize>],
    center_neighbor_counts: &[usize],
    vertex_neighbors: &[Vec<usize>],
    vertex_neighbor_counts: &[usize],
) -> io::Result<LargestComponentRetention> {
    retain_edge_connected_components_with_hard_demand_one_based(
        is_in_domain,
        center_neighbors,
        center_neighbor_counts,
        vertex_neighbors,
        vertex_neighbor_counts,
        &[],
    )
}

/// As [`retain_largest_edge_connected_component_one_based`], with the cells a
/// run named outright as `hard_demand`.
///
/// Only the largest component survives, demanded or not: demand once bought a
/// smaller water body a reprieve, and a global coastal run kept 1 + 49 of 229
/// components and failed `disconnected_mesh` (see the selection pass). What
/// demand does now is decide which fan survives a pinch, before size does, and
/// count the demanded cells that were given up, so a region the user named does
/// not disappear without a word.
///
/// `hard_demand` is indexed by one-based centre id and may be shorter than the
/// domain or empty; anything it does not cover is simply not demanded.
pub fn retain_edge_connected_components_with_hard_demand_one_based(
    is_in_domain: &mut [i32],
    center_neighbors: &[Vec<usize>],
    center_neighbor_counts: &[usize],
    vertex_neighbors: &[Vec<usize>],
    vertex_neighbor_counts: &[usize],
    hard_demand: &[bool],
) -> io::Result<LargestComponentRetention> {
    if center_neighbor_counts.len() < center_neighbors.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "center_neighbor_counts must cover center_neighbors",
        ));
    }
    if vertex_neighbor_counts.len() < vertex_neighbors.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "vertex_neighbor_counts must cover vertex_neighbors",
        ));
    }

    let mut removed_cell_ids: BTreeSet<usize> = BTreeSet::new();
    let mut non_manifold_removed_cell_count = 0usize;
    let mut demanded_isolated_removed_cell_count = 0usize;
    let mut demanded_component_removed_cell_count = 0usize;
    // Reported as the domain's own component count, so it stays a diagnostic of
    // what the carve produced rather than of what pruning converged to.
    let mut initial_component_count = None;
    // Each pass removes at least one cell or terminates, so this converges.
    let latest = loop {
        // Component selection goes first so the reported count is the carve's
        // own, before any fan pruning has reshaped the domain.
        let pass_removed = retain_largest_component_pass_one_based(
            is_in_domain,
            center_neighbors,
            center_neighbor_counts,
            vertex_neighbors,
            vertex_neighbor_counts,
            hard_demand,
        )?;
        removed_cell_ids.extend(pass_removed.removed_cell_ids.iter().copied());
        initial_component_count.get_or_insert(pass_removed.component_count);

        let fan_removed = split_non_manifold_vertex_fans_one_based(
            is_in_domain,
            center_neighbors,
            center_neighbor_counts,
            vertex_neighbors,
            vertex_neighbor_counts,
            hard_demand,
        )?;
        demanded_isolated_removed_cell_count += pass_removed.demanded_isolated_removed_cell_count;
        // Accumulated across passes like its sibling: the last pass runs on a
        // domain the earlier ones already pruned, so reading the count from it
        // reports zero however much was given up.
        demanded_component_removed_cell_count += pass_removed.demanded_component_removed_cell_count;
        non_manifold_removed_cell_count += fan_removed.len();
        removed_cell_ids.extend(fan_removed.iter().copied());

        // `retain_largest_component_pass_one_based` leaves only one edge-connected
        // component. If fan splitting removed nothing, a second pass is guaranteed
        // to find the exact same component with zero changes.
        if fan_removed.is_empty() {
            break pass_removed;
        }
    };

    Ok(LargestComponentRetention {
        component_count: initial_component_count.unwrap_or(latest.component_count),
        retained_cell_count: latest.retained_cell_count,
        removed_cell_ids: removed_cell_ids.into_iter().collect(),
        non_manifold_removed_cell_count,
        demanded_isolated_removed_cell_count,
        demanded_component_removed_cell_count,
    })
}

#[inline]
fn find_root(parent: &[AtomicU32], mut x: u32) -> u32 {
    loop {
        let p = parent[x as usize].load(Ordering::Relaxed);
        if p == x {
            return x;
        }
        let gp = parent[p as usize].load(Ordering::Relaxed);
        if gp != p {
            let _ = parent[x as usize].compare_exchange_weak(
                p,
                gp,
                Ordering::Relaxed,
                Ordering::Relaxed,
            );
        }
        x = gp;
    }
}

#[inline]
fn union_min(parent: &[AtomicU32], mut a: u32, mut b: u32) {
    loop {
        a = find_root(parent, a);
        b = find_root(parent, b);
        if a == b {
            return;
        }
        let (lo, hi) = if a < b { (a, b) } else { (b, a) };
        if parent[hi as usize]
            .compare_exchange_weak(hi, lo, Ordering::Release, Ordering::Relaxed)
            .is_ok()
        {
            return;
        }
    }
}

/// One largest-component selection pass; see the wrapper for the full contract.
fn retain_largest_component_pass_one_based(
    is_in_domain: &mut [i32],
    center_neighbors: &[Vec<usize>],
    center_neighbor_counts: &[usize],
    vertex_neighbors: &[Vec<usize>],
    vertex_neighbor_counts: &[usize],
    hard_demand: &[bool],
) -> io::Result<LargestComponentRetention> {
    let domain_cells: Vec<usize> = (0..is_in_domain.len())
        .filter(|&cell_id| is_in_domain[cell_id] == 1)
        .collect();
    if domain_cells.is_empty() {
        return Ok(LargestComponentRetention {
            component_count: 0,
            retained_cell_count: 0,
            removed_cell_ids: Vec::new(),
            non_manifold_removed_cell_count: 0,
            demanded_isolated_removed_cell_count: 0,
            demanded_component_removed_cell_count: 0,
        });
    }

    if is_in_domain.len() <= u32::MAX as usize {
        let parent: Vec<AtomicU32> = (0..is_in_domain.len())
            .into_par_iter()
            .map(|i| AtomicU32::new(i as u32))
            .collect();
        domain_cells
            .par_chunks(4096)
            .try_for_each(|chunk| -> io::Result<()> {
                let mut neighbor_buf = Vec::new();
                for &cell_id in chunk {
                    edge_neighbors_into_one_based(
                        cell_id,
                        is_in_domain,
                        center_neighbors,
                        center_neighbor_counts,
                        vertex_neighbors,
                        vertex_neighbor_counts,
                        &mut neighbor_buf,
                    )?;
                    for &neighbor in &neighbor_buf {
                        union_min(&parent, cell_id as u32, neighbor as u32);
                    }
                }
                Ok(())
            })?;

        let roots: Vec<u32> = domain_cells
            .par_iter()
            .map(|&cell_id| find_root(&parent, cell_id as u32))
            .collect();
        let component_stats: HashMap<u32, (usize, bool)> = domain_cells
            .par_chunks(16_384)
            .zip(roots.par_chunks(16_384))
            .fold(
                HashMap::<u32, (usize, bool)>::new,
                |mut acc, (cells, chunk_roots)| {
                    for (&cell_id, &root) in cells.iter().zip(chunk_roots.iter()) {
                        let demanded = hard_demand.get(cell_id).copied().unwrap_or(false);
                        let entry = acc.entry(root).or_insert((0, false));
                        entry.0 += 1;
                        entry.1 |= demanded;
                    }
                    acc
                },
            )
            .reduce(HashMap::new, |mut left, right| {
                for (root, (size, demanded)) in right {
                    let entry = left.entry(root).or_insert((0, false));
                    entry.0 += size;
                    entry.1 |= demanded;
                }
                left
            });

        // Largest component wins; the smallest canonical cell id breaks ties
        // because each component root is strictly its minimum `cell_id`.
        let retained_root = component_stats
            .iter()
            .max_by_key(|(&root, &(size, _))| (size, std::cmp::Reverse(root)))
            .map(|(&root, _)| root)
            .expect("non-empty domain yields at least one component");

        let mut removed_cell_ids = Vec::new();
        let mut retained_cell_count = 0usize;
        let mut demanded_isolated_removed_cell_count = 0usize;
        let mut demanded_component_removed_cell_count = 0usize;
        for (&cell_id, &root) in domain_cells.iter().zip(roots.iter()) {
            if root == retained_root {
                retained_cell_count += 1;
            } else {
                let (size, demanded) = component_stats[&root];
                if demanded && size < 2 {
                    demanded_isolated_removed_cell_count += 1;
                } else if demanded {
                    demanded_component_removed_cell_count += 1;
                }
                is_in_domain[cell_id] = -1;
                removed_cell_ids.push(cell_id);
            }
        }

        return Ok(LargestComponentRetention {
            component_count: component_stats.len(),
            retained_cell_count,
            removed_cell_ids,
            non_manifold_removed_cell_count: 0,
            demanded_isolated_removed_cell_count,
            demanded_component_removed_cell_count,
        });
    }

    let mut component_of = vec![usize::MAX; is_in_domain.len()];
    let mut component_sizes: Vec<usize> = Vec::new();
    let mut neighbor_buf = Vec::new();
    let mut queue = Vec::new();
    for &seed in &domain_cells {
        if component_of[seed] != usize::MAX {
            continue;
        }
        let component_id = component_sizes.len();
        let mut size = 0usize;
        queue.push(seed);
        component_of[seed] = component_id;
        while let Some(cell_id) = queue.pop() {
            size += 1;
            edge_neighbors_into_one_based(
                cell_id,
                is_in_domain,
                center_neighbors,
                center_neighbor_counts,
                vertex_neighbors,
                vertex_neighbor_counts,
                &mut neighbor_buf,
            )?;
            for &neighbor in &neighbor_buf {
                if component_of[neighbor] != usize::MAX {
                    continue;
                }
                component_of[neighbor] = component_id;
                queue.push(neighbor);
            }
        }
        component_sizes.push(size);
    }

    // Largest component wins; the smallest seed id breaks ties because
    // `domain_cells` is ascending and component ids are handed out in that order.
    let retained_component = component_sizes
        .iter()
        .enumerate()
        .max_by_key(|(component_id, size)| (**size, std::cmp::Reverse(*component_id)))
        .map(|(component_id, _)| component_id)
        .expect("non-empty domain yields at least one component");

    let demanded = |cell_id: usize| hard_demand.get(cell_id).copied().unwrap_or(false);
    let mut component_has_demand = vec![false; component_sizes.len()];
    for &cell_id in &domain_cells {
        if demanded(cell_id) {
            component_has_demand[component_of[cell_id]] = true;
        }
    }

    let mut removed_cell_ids = Vec::new();
    let mut retained_cell_count = 0usize;
    let mut demanded_isolated_removed_cell_count = 0usize;
    let mut demanded_component_removed_cell_count = 0usize;
    for &cell_id in &domain_cells {
        let component_id = component_of[cell_id];
        // Only the largest component survives. Demand used to buy a smaller one
        // a reprieve as long as it had two cells, which kept the water bodies a
        // project named -- and produced a domain in fifty pieces: a global
        // coastal run kept 1 + 49 of 229 components and failed
        // `disconnected_mesh` while every other gate passed. A model that wants
        // one connected domain cannot use that, so the reprieve is gone.
        //
        // What is left is the reporting. Dropping a water body somebody asked
        // for is a real loss, and the counts below are what keeps it from
        // reading as success.
        let alone = component_sizes[component_id] < 2;
        let demanded = component_has_demand[component_id];
        if component_id == retained_component {
            retained_cell_count += 1;
        } else {
            if demanded && alone {
                demanded_isolated_removed_cell_count += 1;
            } else if demanded {
                demanded_component_removed_cell_count += 1;
            }
            is_in_domain[cell_id] = -1;
            removed_cell_ids.push(cell_id);
        }
    }

    Ok(LargestComponentRetention {
        component_count: component_sizes.len(),
        retained_cell_count,
        removed_cell_ids,
        non_manifold_removed_cell_count: 0,
        demanded_isolated_removed_cell_count,
        demanded_component_removed_cell_count,
    })
}

fn vertices_slice_of<'a>(
    cell_id: usize,
    center_neighbors: &'a [Vec<usize>],
    center_neighbor_counts: &[usize],
) -> io::Result<&'a [usize]> {
    let row = center_neighbors.get(cell_id).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("center {cell_id} missing neighbor row"),
        )
    })?;
    let count = center_neighbor_counts[cell_id];
    if count > row.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("center {cell_id} neighbor count exceeds row width"),
        ));
    }
    Ok(&row[..count])
}

#[inline]
fn cells_share_edge(row_a: &[usize], row_b: &[usize]) -> bool {
    let mut shared = 0usize;
    for (idx, &v) in row_a.iter().enumerate() {
        if row_a[..idx].contains(&v) {
            continue;
        }
        if row_b.contains(&v) {
            shared += 1;
            if shared >= 2 {
                return true;
            }
        }
    }
    false
}

fn incident_cells_for_vertex<'a>(
    vertex_id: usize,
    is_in_domain: &[i32],
    vertex_neighbors: &[Vec<usize>],
    vertex_neighbor_counts: &[usize],
    stack: &'a mut [usize; 16],
    heap: &'a mut Vec<usize>,
) -> io::Result<&'a [usize]> {
    let center_row = &vertex_neighbors[vertex_id];
    let center_count = vertex_neighbor_counts[vertex_id];
    if center_count > center_row.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("vertex {vertex_id} center count exceeds row width"),
        ));
    }
    if center_count <= stack.len() {
        let mut len = 0usize;
        for &cell_id in center_row.iter().take(center_count) {
            if cell_id < is_in_domain.len() && is_in_domain[cell_id] == 1 {
                stack[len] = cell_id;
                len += 1;
            }
        }
        Ok(&stack[..len])
    } else {
        heap.clear();
        for &cell_id in center_row.iter().take(center_count) {
            if cell_id < is_in_domain.len() && is_in_domain[cell_id] == 1 {
                heap.push(cell_id);
            }
        }
        Ok(heap.as_slice())
    }
}

fn vertex_has_multiple_fans(
    vertex_id: usize,
    is_in_domain: &[i32],
    center_neighbors: &[Vec<usize>],
    center_neighbor_counts: &[usize],
    vertex_neighbors: &[Vec<usize>],
    vertex_neighbor_counts: &[usize],
) -> io::Result<bool> {
    let mut stack = [0usize; 16];
    let mut heap = Vec::new();
    let incident = incident_cells_for_vertex(
        vertex_id,
        is_in_domain,
        vertex_neighbors,
        vertex_neighbor_counts,
        &mut stack,
        &mut heap,
    )?;
    if incident.len() < 2 {
        return Ok(false);
    }

    let n = incident.len();
    let mut fan_stack = [usize::MAX; 16];
    let mut fan_heap = Vec::new();
    let fan_of: &mut [usize] = if n <= 16 {
        &mut fan_stack[..n]
    } else {
        fan_heap.resize(n, usize::MAX);
        &mut fan_heap
    };

    let mut row_cache_stack: [&[usize]; 16] = [&[]; 16];
    let mut row_cache_heap: Vec<&[usize]> = Vec::new();
    let rows: &mut [&[usize]] = if n <= 16 {
        &mut row_cache_stack[..n]
    } else {
        row_cache_heap.resize(n, &[]);
        &mut row_cache_heap
    };
    rows[0] = vertices_slice_of(incident[0], center_neighbors, center_neighbor_counts)?;
    let mut row_loaded = [false; 16];
    let mut row_loaded_heap = Vec::new();
    let loaded: &mut [bool] = if n <= 16 {
        &mut row_loaded[..n]
    } else {
        row_loaded_heap.resize(n, false);
        &mut row_loaded_heap
    };
    loaded[0] = true;

    let mut queue_stack = [0usize; 16];
    let mut queue_heap = Vec::new();
    let mut q_len = 1usize;
    queue_stack[0] = 0;
    fan_of[0] = 0;
    let mut visited = 0usize;

    while let Some(idx) = if n <= 16 {
        if q_len == 0 {
            None
        } else {
            q_len -= 1;
            Some(queue_stack[q_len])
        }
    } else {
        queue_heap.pop()
    } {
        visited += 1;
        let row_a = rows[idx];
        for other in 0..n {
            if fan_of[other] != usize::MAX {
                continue;
            }
            if !loaded[other] {
                rows[other] =
                    vertices_slice_of(incident[other], center_neighbors, center_neighbor_counts)?;
                loaded[other] = true;
            }
            if cells_share_edge(row_a, rows[other]) {
                fan_of[other] = 0;
                if n <= 16 {
                    queue_stack[q_len] = other;
                    q_len += 1;
                } else {
                    queue_heap.push(other);
                }
            }
        }
    }
    if visited == n {
        return Ok(false);
    }
    // Validate remaining incident cell rows before reporting multiple fans.
    for other in 1..n {
        if !loaded[other] {
            let _ = vertices_slice_of(incident[other], center_neighbors, center_neighbor_counts)?;
        }
    }
    Ok(true)
}

/// Drop the smaller incident-cell fans at every non-manifold in-domain vertex.
///
/// A vertex is non-manifold when its in-domain cells fall into more than one
/// edge-connected fan — the mesh pinches to a point there. Keeping the largest
/// fan is what makes the pinch go away; component selection alone cannot, since
/// the fans often rejoin elsewhere. Returns the dropped cell ids, ascending.
fn split_non_manifold_vertex_fans_one_based(
    is_in_domain: &mut [i32],
    center_neighbors: &[Vec<usize>],
    center_neighbor_counts: &[usize],
    vertex_neighbors: &[Vec<usize>],
    vertex_neighbor_counts: &[usize],
    hard_demand: &[bool],
) -> io::Result<Vec<usize>> {
    let mut worklist: BTreeSet<usize> = (0..vertex_neighbors.len())
        .into_par_iter()
        .filter_map(|vertex_id| {
            match vertex_has_multiple_fans(
                vertex_id,
                is_in_domain,
                center_neighbors,
                center_neighbor_counts,
                vertex_neighbors,
                vertex_neighbor_counts,
            ) {
                Ok(true) => Some(Ok(vertex_id)),
                Ok(false) => None,
                Err(err) => Some(Err(err)),
            }
        })
        .collect::<io::Result<BTreeSet<usize>>>()?;

    let mut removed_cell_ids = BTreeSet::new();
    let mut stack = [0usize; 16];
    let mut heap = Vec::new();
    while let Some(vertex_id) = worklist.pop_first() {
        let incident = incident_cells_for_vertex(
            vertex_id,
            is_in_domain,
            vertex_neighbors,
            vertex_neighbor_counts,
            &mut stack,
            &mut heap,
        )?;
        if incident.len() < 2 {
            continue;
        }

        // Fans are edge-connected runs within the cells incident to this vertex.
        let n = incident.len();
        let mut fan_of = vec![usize::MAX; n];
        let mut fans: Vec<Vec<usize>> = Vec::new();
        let mut cell_rows: Vec<&[usize]> = Vec::with_capacity(n);
        for &cell_id in incident {
            cell_rows.push(vertices_slice_of(
                cell_id,
                center_neighbors,
                center_neighbor_counts,
            )?);
        }
        for start in 0..n {
            if fan_of[start] != usize::MAX {
                continue;
            }
            let fan_id = fans.len();
            let mut members = Vec::new();
            let mut queue = vec![start];
            fan_of[start] = fan_id;
            while let Some(idx) = queue.pop() {
                members.push(incident[idx]);
                let cell_vertices = cell_rows[idx];
                for other in 0..n {
                    if other == idx || fan_of[other] != usize::MAX {
                        continue;
                    }
                    if cells_share_edge(cell_vertices, cell_rows[other]) {
                        fan_of[other] = fan_id;
                        queue.push(other);
                    }
                }
            }
            fans.push(members);
        }
        if fans.len() < 2 {
            continue;
        }

        // Only one fan can survive a pinch, so demand decides which before size
        // does. Choosing purely by size would delete the cells the component
        // pass had just protected -- the caller promises a demanded region
        // survives, and this runs inside the same loop.
        let kept_fan = fans
            .iter()
            .enumerate()
            .max_by_key(|(fan_id, members)| {
                let demanded = members
                    .iter()
                    .filter(|&&cell_id| hard_demand.get(cell_id).copied().unwrap_or(false))
                    .count();
                (demanded, members.len(), std::cmp::Reverse(*fan_id))
            })
            .map(|(fan_id, _)| fan_id)
            .expect("at least two fans");
        for (fan_id, members) in fans.iter().enumerate() {
            if fan_id == kept_fan {
                continue;
            }
            for &cell_id in members {
                is_in_domain[cell_id] = -1;
                removed_cell_ids.insert(cell_id);
                let count = center_neighbor_counts[cell_id];
                for &u in center_neighbors[cell_id].iter().take(count) {
                    if u > vertex_id && u < vertex_neighbors.len() {
                        worklist.insert(u);
                    }
                }
            }
        }
    }
    Ok(removed_cell_ids.into_iter().collect())
}

/// In-domain cells sharing a full edge (two vertices) with `cell_id`.
fn edge_neighbors_into_one_based(
    cell_id: usize,
    is_in_domain: &[i32],
    center_neighbors: &[Vec<usize>],
    center_neighbor_counts: &[usize],
    vertex_neighbors: &[Vec<usize>],
    vertex_neighbor_counts: &[usize],
    out: &mut Vec<usize>,
) -> io::Result<()> {
    out.clear();
    let vertex_row = center_neighbors.get(cell_id).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("center {cell_id} missing neighbor row"),
        )
    })?;
    let vertex_count = center_neighbor_counts[cell_id];
    if vertex_count > vertex_row.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("center {cell_id} neighbor count exceeds row width"),
        ));
    }

    let mut counts_stack = [(0usize, 0u8); 32];
    let mut counts_len = 0usize;
    let mut counts_heap: Vec<(usize, u8)> = Vec::new();
    for &vertex_id in vertex_row.iter().take(vertex_count) {
        require_vertex_count(vertex_id, vertex_neighbor_counts)?;
        let center_row = vertex_neighbors.get(vertex_id).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("vertex {vertex_id} missing vertex_neighbors row"),
            )
        })?;
        let center_count = vertex_neighbor_counts[vertex_id];
        if center_count > center_row.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("vertex {vertex_id} center count exceeds row width"),
            ));
        }
        for &other_cell_id in center_row.iter().take(center_count) {
            if other_cell_id == cell_id {
                continue;
            }
            if other_cell_id >= is_in_domain.len() {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!(
                        "vertex {vertex_id} canonicals center {other_cell_id}, outside is_in_domain"
                    ),
                ));
            }
            if is_in_domain[other_cell_id] != 1 {
                continue;
            }
            if counts_heap.is_empty() {
                if let Some(slot) = counts_stack[..counts_len]
                    .iter_mut()
                    .find(|(id, _)| *id == other_cell_id)
                {
                    slot.1 = slot.1.saturating_add(1);
                } else if counts_len < counts_stack.len() {
                    counts_stack[counts_len] = (other_cell_id, 1);
                    counts_len += 1;
                } else {
                    counts_heap.extend_from_slice(&counts_stack[..counts_len]);
                    counts_heap.push((other_cell_id, 1));
                }
            } else if let Some(slot) = counts_heap.iter_mut().find(|(id, _)| *id == other_cell_id) {
                slot.1 = slot.1.saturating_add(1);
            } else {
                counts_heap.push((other_cell_id, 1));
            }
        }
    }

    if counts_heap.is_empty() {
        for &(other_cell_id, shared) in &counts_stack[..counts_len] {
            if shared >= 2 {
                out.push(other_cell_id);
            }
        }
    } else {
        for &(other_cell_id, shared) in &counts_heap {
            if shared >= 2 {
                out.push(other_cell_id);
            }
        }
    }
    Ok(())
}
