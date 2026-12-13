//! Topology validator + light repair hooks for EarthMesh v3.
//!
//! The validator turns the mesh connectivity into structured [`TopologyIssue`]s
//! (type / severity / ids / message / suggested fix). Repair hooks operate **only on
//! refinement target levels** (a `Vec<u32>` + neighbor lists) — they never rewrite the
//! mesh structure, so they are a stable entry point for future repair without the
//! large topology-surgery this MVP deliberately avoids. Catastrophic connectivity is
//! `Severity::Fail`; refinement/transition degradation is `Severity::Warn`.

use crate::QualityMeshInput;
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet, VecDeque};
use std::sync::atomic::{AtomicBool, AtomicU32, AtomicU64, AtomicU8, AtomicUsize, Ordering};

/// Per-category cap so a broken mesh cannot emit unbounded issues.
pub const MAX_ISSUES_PER_TYPE: usize = 100;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Severity {
    /// Catastrophic invalid connectivity — the mesh cannot be trusted.
    Fail,
    /// Quality degradation — usable but suspicious / repairable.
    Warn,
}

impl Severity {
    pub fn as_str(&self) -> &'static str {
        match self {
            Severity::Fail => "fail",
            Severity::Warn => "warn",
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum TopologyIssueType {
    InvalidVertexIndex,
    InvalidCellIndex,
    CellVertexIncidence,
    DuplicateEdge,
    DanglingEdge,
    MisorientedSharedEdge,
    NeighborDegreeMismatch,
    OrphanCell,
    NonreciprocalNeighbor,
    AbnormalPolygonEdgeCount,
    InvalidRefinementLevel,
    TransitionDiscontinuity,
    DisconnectedMesh,
    NonManifoldVertexFan,
    BoundaryVertexDegree,
    EulerCharacteristicMismatch,
}

impl TopologyIssueType {
    pub fn as_str(&self) -> &'static str {
        match self {
            TopologyIssueType::InvalidVertexIndex => "invalid_vertex_index",
            TopologyIssueType::InvalidCellIndex => "invalid_cell_index",
            TopologyIssueType::CellVertexIncidence => "cell_vertex_incidence",
            TopologyIssueType::DuplicateEdge => "duplicate_edge",
            TopologyIssueType::DanglingEdge => "dangling_edge",
            TopologyIssueType::MisorientedSharedEdge => "misoriented_shared_edge",
            TopologyIssueType::NeighborDegreeMismatch => "neighbor_degree_mismatch",
            TopologyIssueType::OrphanCell => "orphan_cell",
            TopologyIssueType::NonreciprocalNeighbor => "nonreciprocal_neighbor",
            TopologyIssueType::AbnormalPolygonEdgeCount => "abnormal_polygon_edge_count",
            TopologyIssueType::InvalidRefinementLevel => "invalid_refinement_level",
            TopologyIssueType::TransitionDiscontinuity => "transition_discontinuity",
            TopologyIssueType::DisconnectedMesh => "disconnected_mesh",
            TopologyIssueType::NonManifoldVertexFan => "non_manifold_vertex_fan",
            TopologyIssueType::BoundaryVertexDegree => "boundary_vertex_degree",
            TopologyIssueType::EulerCharacteristicMismatch => "euler_characteristic_mismatch",
        }
    }
    /// Connectivity errors are catastrophic (Fail); refinement issues degrade (Warn).
    pub fn default_severity(&self) -> Severity {
        use TopologyIssueType::*;
        match self {
            TransitionDiscontinuity => Severity::Warn,
            _ => Severity::Fail,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) struct EdgeEntry {
    pub v0: u32,
    pub v1: u32,
    pub first_cell: u32,
    pub second_cell: u32,
    count_and_dir: u32,
    pub overflow_start: u32,
}

impl EdgeEntry {
    const SAME_DIRECTION_BIT: u32 = 1 << 31;
    const COUNT_MASK: u32 = Self::SAME_DIRECTION_BIT - 1;

    #[inline]
    pub fn new(
        v0: u32,
        v1: u32,
        count: u32,
        first_cell: u32,
        second_cell: u32,
        same_direction: bool,
        overflow_start: u32,
    ) -> Self {
        debug_assert!(count <= Self::COUNT_MASK);
        Self {
            v0,
            v1,
            first_cell,
            second_cell,
            count_and_dir: (count & Self::COUNT_MASK)
                | if same_direction {
                    Self::SAME_DIRECTION_BIT
                } else {
                    0
                },
            overflow_start,
        }
    }

    #[inline]
    pub fn count(&self) -> u32 {
        self.count_and_dir & Self::COUNT_MASK
    }

    #[inline]
    pub fn same_direction(&self) -> bool {
        (self.count_and_dir & Self::SAME_DIRECTION_BIT) != 0
    }
}

/// Compact sorted edge table with per-`v0` CSR offsets, replacing heap-heavy
/// `BTreeMap<(usize, usize), Vec<usize>>` and `BTreeMap<EdgeKey, Vec<DirectedEdgeUse>>`.
pub(crate) struct CompactEdgeTable {
    pub edges: Vec<EdgeEntry>,
    pub overflow_cells: Vec<u32>,
    pub v0_offsets: Vec<usize>,
}

impl CompactEdgeTable {
    pub fn build(mesh: &QualityMeshInput) -> Self {
        let nv = mesh.vertices.len();
        let nc = mesh.cells.len();
        if nv == 0 || nc == 0 {
            return Self {
                edges: Vec::new(),
                overflow_cells: Vec::new(),
                v0_offsets: vec![0usize; nv + 1],
            };
        }
        assert!(
            nv <= u32::MAX as usize && nc < (1usize << 31),
            "CompactEdgeTable exceeds u32 index capacity (nv={nv}, nc={nc})"
        );

        let v0_half_counts: Vec<AtomicU32> = (0..nv).map(|_| AtomicU32::new(0)).collect();
        mesh.cells.par_chunks(1024).for_each(|chunk| {
            for cell in chunk {
                let m = cell.vertices.len();
                for k in 0..m {
                    let a = cell.vertices[k];
                    let b = cell.vertices[(k + 1) % m];
                    if a < nv && b < nv && a != b {
                        v0_half_counts[a.min(b)].fetch_add(1, Ordering::Relaxed);
                    }
                }
            }
        });
        let mut v0_half_offsets = Vec::with_capacity(nv + 1);
        v0_half_offsets.push(0usize);
        let mut total_uses = 0usize;
        for count in &v0_half_counts {
            total_uses += count.load(Ordering::Relaxed) as usize;
            v0_half_offsets.push(total_uses);
        }
        drop(v0_half_counts);

        let v0_cursors: Vec<AtomicUsize> = v0_half_offsets[..nv]
            .iter()
            .map(|&off| AtomicUsize::new(off))
            .collect();
        let mut uses: Vec<AtomicU64> = (0..total_uses).map(|_| AtomicU64::new(0)).collect();
        mesh.cells
            .par_chunks(1024)
            .enumerate()
            .for_each(|(chunk_idx, chunk)| {
                let base_ci = chunk_idx * 1024;
                for (offset, cell) in chunk.iter().enumerate() {
                    let ci = (base_ci + offset) as u64;
                    let m = cell.vertices.len();
                    for k in 0..m {
                        let a = cell.vertices[k];
                        let b = cell.vertices[(k + 1) % m];
                        if a < nv && b < nv && a != b {
                            let (v0, v1) = edge_key(a, b);
                            let slot = v0_cursors[v0].fetch_add(1, Ordering::Relaxed);
                            let packed = ((v1 as u64) << 32) | (ci << 1) | u64::from(a <= b);
                            uses[slot].store(packed, Ordering::Relaxed);
                        }
                    }
                }
            });
        drop(v0_cursors);

        const VERTEX_BUCKET_CHUNK: usize = 4096;
        struct BucketSlice<'a> {
            v_start: usize,
            base_offset: usize,
            data: &'a mut [AtomicU64],
        }
        let mut v0_edge_counts = vec![0u32; nv];
        let has_overflow = AtomicBool::new(false);
        {
            let mut slices = Vec::with_capacity(nv.div_ceil(VERTEX_BUCKET_CHUNK));
            let mut rest = uses.as_mut_slice();
            let mut prev_offset = 0usize;
            for v_start in (0..nv).step_by(VERTEX_BUCKET_CHUNK) {
                let v_end = (v_start + VERTEX_BUCKET_CHUNK).min(nv);
                let end_offset = v0_half_offsets[v_end];
                let (head, tail) = rest.split_at_mut(end_offset - prev_offset);
                slices.push(BucketSlice {
                    v_start,
                    base_offset: prev_offset,
                    data: head,
                });
                rest = tail;
                prev_offset = end_offset;
            }
            slices
                .into_par_iter()
                .zip(v0_edge_counts.par_chunks_mut(VERTEX_BUCKET_CHUNK))
                .for_each(|(slice, counts_chunk)| {
                    let mut local_overflow = false;
                    for (local_v, count_out) in counts_chunk.iter_mut().enumerate() {
                        let v0 = slice.v_start + local_v;
                        let start = v0_half_offsets[v0] - slice.base_offset;
                        let end = v0_half_offsets[v0 + 1] - slice.base_offset;
                        let bucket = &mut slice.data[start..end];
                        if bucket.len() > 1 {
                            if bucket.len() <= 32 {
                                for i in 1..bucket.len() {
                                    let x = bucket[i].load(Ordering::Relaxed);
                                    let mut j = i;
                                    while j > 0 {
                                        let prev = bucket[j - 1].load(Ordering::Relaxed);
                                        if prev <= x {
                                            break;
                                        }
                                        *bucket[j].get_mut() = prev;
                                        j -= 1;
                                    }
                                    *bucket[j].get_mut() = x;
                                }
                            } else {
                                bucket.sort_unstable_by(|a, b| {
                                    a.load(Ordering::Relaxed).cmp(&b.load(Ordering::Relaxed))
                                });
                            }
                        }
                        let mut uniq = 0u32;
                        let mut i = 0usize;
                        while i < bucket.len() {
                            let v1 = (*bucket[i].get_mut() >> 32) as u32;
                            let mut run_end = i + 1;
                            while run_end < bucket.len()
                                && (*bucket[run_end].get_mut() >> 32) as u32 == v1
                            {
                                run_end += 1;
                            }
                            if run_end - i > 2 {
                                local_overflow = true;
                            }
                            uniq += 1;
                            i = run_end;
                        }
                        *count_out = uniq;
                    }
                    if local_overflow {
                        has_overflow.store(true, Ordering::Relaxed);
                    }
                });
        }

        let mut v0_offsets = Vec::with_capacity(nv + 1);
        v0_offsets.push(0usize);
        let mut total_edges = 0usize;
        for &c in &v0_edge_counts {
            total_edges += c as usize;
            v0_offsets.push(total_edges);
        }
        drop(v0_edge_counts);

        let mut edges = Vec::new();
        let mut overflow_cells = Vec::new();
        if !has_overflow.load(Ordering::Relaxed) {
            edges.resize(total_edges, EdgeEntry::new(0, 0, 0, 0, 0, false, 0));
            let mut out_slices = Vec::with_capacity(nv.div_ceil(VERTEX_BUCKET_CHUNK));
            let mut rest = edges.as_mut_slice();
            let mut prev_edge = 0usize;
            for v_start in (0..nv).step_by(VERTEX_BUCKET_CHUNK) {
                let v_end = (v_start + VERTEX_BUCKET_CHUNK).min(nv);
                let end_edge = v0_offsets[v_end];
                let (head, tail) = rest.split_at_mut(end_edge - prev_edge);
                out_slices.push((v_start, prev_edge, head));
                rest = tail;
                prev_edge = end_edge;
            }
            out_slices
                .into_par_iter()
                .for_each(|(v_start, base_edge, out)| {
                    let v_end = (v_start + VERTEX_BUCKET_CHUNK).min(nv);
                    let mut out_idx = v0_offsets[v_start] - base_edge;
                    for v0 in v_start..v_end {
                        let bucket = &uses[v0_half_offsets[v0]..v0_half_offsets[v0 + 1]];
                        let mut i = 0usize;
                        while i < bucket.len() {
                            let u0 = bucket[i].load(Ordering::Relaxed);
                            let v1 = (u0 >> 32) as u32;
                            let first_meta = u0 as u32;
                            let first_cell = first_meta >> 1;
                            let first_forward = (first_meta & 1) != 0;
                            if i + 1 < bucket.len()
                                && (bucket[i + 1].load(Ordering::Relaxed) >> 32) as u32 == v1
                            {
                                let second_meta = bucket[i + 1].load(Ordering::Relaxed) as u32;
                                let second_cell = second_meta >> 1;
                                let same_direction = first_forward == ((second_meta & 1) != 0);
                                out[out_idx] = EdgeEntry::new(
                                    v0 as u32,
                                    v1,
                                    2,
                                    first_cell,
                                    second_cell,
                                    same_direction,
                                    0,
                                );
                                out_idx += 1;
                                i += 2;
                            } else {
                                out[out_idx] =
                                    EdgeEntry::new(v0 as u32, v1, 1, first_cell, 0, false, 0);
                                out_idx += 1;
                                i += 1;
                            }
                        }
                    }
                });
        } else {
            edges.reserve_exact(total_edges);
            for v0 in 0..nv {
                let bucket = &uses[v0_half_offsets[v0]..v0_half_offsets[v0 + 1]];
                let mut i = 0usize;
                while i < bucket.len() {
                    let u0 = bucket[i].load(Ordering::Relaxed);
                    let v1 = (u0 >> 32) as u32;
                    let mut end = i + 1;
                    while end < bucket.len()
                        && (bucket[end].load(Ordering::Relaxed) >> 32) as u32 == v1
                    {
                        end += 1;
                    }
                    let count = end - i;
                    let first_meta = u0 as u32;
                    let first_cell = first_meta >> 1;
                    let first_forward = (first_meta & 1) != 0;
                    let second_meta = if count >= 2 {
                        bucket[i + 1].load(Ordering::Relaxed) as u32
                    } else {
                        0
                    };
                    let second_cell = second_meta >> 1;
                    let same_direction = count == 2 && first_forward == ((second_meta & 1) != 0);
                    let overflow_start = if count > 2 {
                        let start = u32::try_from(overflow_cells.len())
                            .expect("CompactEdgeTable overflow_cells exceeds u32");
                        overflow_cells.extend(
                            bucket[i..end]
                                .iter()
                                .map(|u| (u.load(Ordering::Relaxed) as u32) >> 1),
                        );
                        start
                    } else {
                        0
                    };
                    edges.push(EdgeEntry::new(
                        v0 as u32,
                        v1,
                        count as u32,
                        first_cell,
                        second_cell,
                        same_direction,
                        overflow_start,
                    ));
                    i = end;
                }
            }
        }
        drop(uses);
        drop(v0_half_offsets);

        Self {
            edges,
            overflow_cells,
            v0_offsets,
        }
    }

    #[inline]
    pub fn len(&self) -> usize {
        self.edges.len()
    }

    #[inline]
    pub fn get(&self, a: usize, b: usize) -> Option<&EdgeEntry> {
        let (lo, hi) = edge_key(a, b);
        if lo + 1 >= self.v0_offsets.len() {
            return None;
        }
        let hi = u32::try_from(hi).ok()?;
        let slice = &self.edges[self.v0_offsets[lo]..self.v0_offsets[lo + 1]];
        if slice.len() <= 16 {
            slice.iter().find(|e| e.v1 == hi)
        } else {
            slice
                .binary_search_by_key(&hi, |e| e.v1)
                .ok()
                .map(|idx| &slice[idx])
        }
    }

    #[inline]
    pub fn entry_cells<'a>(
        &'a self,
        entry: &'a EdgeEntry,
        inline_buf: &'a mut [u32; 2],
    ) -> &'a [u32] {
        match entry.count() {
            0 => &[],
            1 => {
                inline_buf[0] = entry.first_cell;
                &inline_buf[..1]
            }
            2 => {
                inline_buf[0] = entry.first_cell;
                inline_buf[1] = entry.second_cell;
                &inline_buf[..2]
            }
            n => {
                let start = entry.overflow_start as usize;
                &self.overflow_cells[start..start + n as usize]
            }
        }
    }

    #[inline]
    pub fn entry_has_other_cell(&self, entry: &EdgeEntry, ci: usize) -> bool {
        let ci = ci as u32;
        match entry.count() {
            0 => false,
            1 => entry.first_cell != ci,
            2 => entry.first_cell != ci || entry.second_cell != ci,
            _ => {
                let mut tmp = [0u32; 2];
                self.entry_cells(entry, &mut tmp).iter().any(|&o| o != ci)
            }
        }
    }

    #[inline]
    pub fn entry_single_other_cell(&self, entry: &EdgeEntry, ci: usize) -> Option<usize> {
        if entry.count() != 2 {
            return None;
        }
        let ci = ci as u32;
        if entry.first_cell != ci {
            Some(entry.first_cell as usize)
        } else if entry.second_cell != ci {
            Some(entry.second_cell as usize)
        } else {
            None
        }
    }
}

pub(crate) struct PrecomputedTopology {
    pub boundary: BoundaryTopology,
    pub euler: isize,
    pub components: usize,
    pub non_manifold_fans: Vec<(usize, usize)>,
}

impl PrecomputedTopology {
    pub fn compute(mesh: &QualityMeshInput, edges: &CompactEdgeTable) -> Self {
        Self {
            boundary: boundary_topology_from_edges(edges),
            euler: euler_characteristic_from_edges(mesh, edges),
            components: connected_component_count_from_edges(mesh, edges),
            non_manifold_fans: non_manifold_vertex_fans_from_edges(mesh, edges),
        }
    }
}

fn cell_has_at_least_3_distinct_valid(cell: &crate::QualityCell, nv: usize) -> bool {
    if cell.vertices.len() < 3 {
        return false;
    }
    if cell.vertices.len() <= 16 {
        let mut uniq = [usize::MAX; 16];
        let mut count = 0usize;
        for &v in &cell.vertices {
            if v < nv && !uniq[..count].contains(&v) {
                uniq[count] = v;
                count += 1;
                if count >= 3 {
                    return true;
                }
            }
        }
        false
    } else {
        cell.vertices
            .iter()
            .copied()
            .filter(|&v| v < nv)
            .collect::<BTreeSet<_>>()
            .len()
            >= 3
    }
}

fn cell_has_all_distinct_valid(cell: &crate::QualityCell, nv: usize) -> bool {
    let m = cell.vertices.len();
    if m < 3 {
        return false;
    }
    if m <= 16 {
        let mut uniq = [usize::MAX; 16];
        for (i, &v) in cell.vertices.iter().enumerate() {
            if v >= nv || uniq[..i].contains(&v) {
                return false;
            }
            uniq[i] = v;
        }
        true
    } else {
        let distinct = cell.vertices.iter().copied().collect::<BTreeSet<_>>();
        distinct.len() == m && distinct.iter().all(|&v| v < nv)
    }
}

/// Single-pass topology summary for callers that need both scalar metrics and
/// full validator issues without rebuilding the edge table.
#[derive(Clone, Debug)]
pub struct TopologyAuditSummary {
    pub boundary_edge_count: usize,
    pub boundary_loop_count: usize,
    pub boundary_vertex_degree_violation_count: usize,
    pub euler: isize,
    pub genus_zero_euler_expectation: Option<isize>,
    pub components: usize,
    pub issues: Vec<TopologyIssue>,
}

/// Same as [`audit_topology_summary`], deriving cell-neighbor continuity from
/// shared edges rather than comparing against pre-populated `cell.neighbors`.
pub fn audit_topology_summary_derived_neighbors(mesh: &QualityMeshInput) -> TopologyAuditSummary {
    audit_topology_summary_inner(mesh, true, false)
}

/// Lightweight topology summary checking only boundary vertex degrees and
/// genus-zero Euler expectation (skipping unused neighbor/orphan/transition scans).
pub fn audit_boundary_and_euler_summary(mesh: &QualityMeshInput) -> TopologyAuditSummary {
    audit_topology_summary_inner(mesh, true, true)
}

pub fn audit_topology_summary(mesh: &QualityMeshInput) -> TopologyAuditSummary {
    audit_topology_summary_inner(mesh, false, false)
}

fn audit_topology_summary_inner(
    mesh: &QualityMeshInput,
    derived_neighbors_only: bool,
    boundary_and_euler_only: bool,
) -> TopologyAuditSummary {
    let edges = CompactEdgeTable::build(mesh);
    let pre = PrecomputedTopology::compute(mesh, &edges);
    let validator = MeshTopologyValidator::new(mesh);
    let issues = if boundary_and_euler_only {
        validator.validate_boundary_contract_from_precomputed(&edges, &pre)
    } else if derived_neighbors_only {
        validator.validate_derived_topology_from_precomputed(&edges, &pre)
    } else {
        validator.validate_all_from_precomputed(&edges, &pre)
    };
    let nv = mesh.vertices.len();
    let genus_zero_euler_expectation = if !mesh.cells.is_empty()
        && pre.boundary.invalid_vertex_degrees.is_empty()
        && !mesh
            .cells
            .par_iter()
            .any(|cell| !cell_has_all_distinct_valid(cell, nv))
        && !edges.edges.par_iter().any(|e| e.count() > 2)
        && pre.non_manifold_fans.is_empty()
    {
        isize::try_from(pre.boundary.loops.len())
            .ok()
            .map(|loops| 2 * pre.components as isize - loops)
    } else {
        None
    };
    TopologyAuditSummary {
        boundary_edge_count: pre.boundary.edge_count,
        boundary_loop_count: pre.boundary.loops.len(),
        boundary_vertex_degree_violation_count: pre.boundary.invalid_vertex_degrees.len(),
        euler: pre.euler,
        genus_zero_euler_expectation,
        components: pre.components,
        issues,
    }
}

/// Boundary graph derived from edges with exactly one incident cell.
///
/// Each loop is an open vertex ring (the first vertex is not repeated), starts
/// at its smallest vertex id, and is deterministic. Components containing a
/// vertex whose boundary degree is not two are reported but not emitted as
/// loops.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct BoundaryTopology {
    pub edge_count: usize,
    pub loops: Vec<Vec<usize>>,
    pub invalid_vertex_degrees: Vec<(usize, usize)>,
}

pub fn boundary_topology(mesh: &QualityMeshInput) -> BoundaryTopology {
    boundary_topology_from_edges(&CompactEdgeTable::build(mesh))
}

pub(crate) fn boundary_topology_from_edges(edges: &CompactEdgeTable) -> BoundaryTopology {
    let boundary_edges = edges
        .edges
        .par_iter()
        .filter_map(|e| (e.count() == 1).then_some((e.v0 as usize, e.v1 as usize)))
        .collect::<Vec<_>>();
    let mut adjacency = BTreeMap::<usize, Vec<usize>>::new();
    for &(a, b) in &boundary_edges {
        adjacency.entry(a).or_default().push(b);
        adjacency.entry(b).or_default().push(a);
    }
    for neighbors in adjacency.values_mut() {
        neighbors.sort_unstable();
        neighbors.dedup();
    }

    let invalid_vertex_degrees = adjacency
        .iter()
        .filter_map(|(&vertex, neighbors)| {
            (neighbors.len() != 2).then_some((vertex, neighbors.len()))
        })
        .collect::<Vec<_>>();
    let mut loops = Vec::new();
    let mut seen = BTreeSet::new();
    for &start in adjacency.keys() {
        if seen.contains(&start) {
            continue;
        }
        let mut component = BTreeSet::from([start]);
        let mut queue = VecDeque::from([start]);
        while let Some(vertex) = queue.pop_front() {
            for &next in &adjacency[&vertex] {
                if component.insert(next) {
                    queue.push_back(next);
                }
            }
        }
        seen.extend(component.iter().copied());
        if component.iter().any(|vertex| adjacency[vertex].len() != 2) {
            continue;
        }

        let mut ring = Vec::with_capacity(component.len());
        let mut ring_vertices = BTreeSet::new();
        let mut previous = None;
        let mut current = start;
        loop {
            if !ring_vertices.insert(current) {
                ring.clear();
                break;
            }
            ring.push(current);
            let neighbors = &adjacency[&current];
            let next = neighbors
                .iter()
                .copied()
                .find(|candidate| Some(*candidate) != previous)
                .unwrap_or(neighbors[0]);
            if next == start {
                break;
            }
            previous = Some(current);
            current = next;
        }
        if ring.len() == component.len() {
            loops.push(ring);
        }
    }

    BoundaryTopology {
        edge_count: boundary_edges.len(),
        loops,
        invalid_vertex_degrees,
    }
}

/// Expected Euler characteristic for a manifold genus-zero spherical domain.
///
/// Returns `None` when invalid rings, non-manifold edges/fans, or an open
/// boundary make the boundary count insufficient. For `C` cell components and
/// `B` closed boundary loops, `χ = 2*C - B`; a global closed sphere is therefore
/// `χ = 2`.
pub fn genus_zero_euler_expectation(
    mesh: &QualityMeshInput,
    boundary: &BoundaryTopology,
) -> Option<isize> {
    genus_zero_euler_expectation_from_edges(mesh, boundary, &CompactEdgeTable::build(mesh))
}

fn genus_zero_euler_expectation_from_edges(
    mesh: &QualityMeshInput,
    boundary: &BoundaryTopology,
    edges: &CompactEdgeTable,
) -> Option<isize> {
    if mesh.cells.is_empty()
        || !boundary.invalid_vertex_degrees.is_empty()
        || mesh
            .cells
            .par_iter()
            .any(|cell| !cell_has_all_distinct_valid(cell, mesh.vertices.len()))
        || edges.edges.par_iter().any(|e| e.count() > 2)
        || !non_manifold_vertex_fans_from_edges(mesh, edges).is_empty()
    {
        return None;
    }
    Some(
        2 * connected_component_count_from_edges(mesh, edges) as isize
            - isize::try_from(boundary.loops.len()).ok()?,
    )
}

/// Euler characteristic of the represented cell complex (`used vertices - edges + cells`).
///
/// This is informational because the expected value depends on whether the mesh is
/// global, regional, holed, or disconnected.
pub fn euler_characteristic(mesh: &QualityMeshInput) -> isize {
    euler_characteristic_from_edges(mesh, &CompactEdgeTable::build(mesh))
}

pub(crate) fn euler_characteristic_from_edges(
    mesh: &QualityMeshInput,
    edges: &CompactEdgeTable,
) -> isize {
    let nv = mesh.vertices.len();
    let used: Vec<AtomicU8> = (0..nv).map(|_| AtomicU8::new(0)).collect();
    let valid_cells: usize = mesh
        .cells
        .par_chunks(1024)
        .map(|chunk| {
            let mut local_valid = 0usize;
            for cell in chunk {
                if !cell_has_at_least_3_distinct_valid(cell, nv) {
                    continue;
                }
                local_valid += 1;
                for &v in &cell.vertices {
                    if v < nv {
                        used[v].store(1, Ordering::Relaxed);
                    }
                }
            }
            local_valid
        })
        .sum();
    let used_vertices = used
        .par_iter()
        .filter(|flag| flag.load(Ordering::Relaxed) != 0)
        .count() as isize;
    used_vertices - edges.len() as isize + valid_cells as isize
}

/// Number of edge-connected cell components. Cells touching only at a vertex are
/// deliberately separate: such a vertex is a non-manifold fan junction.
pub fn connected_component_count(mesh: &QualityMeshInput) -> usize {
    connected_component_count_from_edges(mesh, &CompactEdgeTable::build(mesh))
}

pub(crate) fn connected_component_count_from_edges(
    mesh: &QualityMeshInput,
    edges: &CompactEdgeTable,
) -> usize {
    let nc = mesh.cells.len();
    if nc == 0 {
        return 0;
    }
    if nc > u32::MAX as usize {
        return connected_component_count_from_edges_sequential(nc, edges);
    }
    let parent: Vec<AtomicU32> = (0..nc as u32).map(AtomicU32::new).collect();
    #[inline]
    fn find(parent: &[AtomicU32], mut x: u32) -> u32 {
        loop {
            let p = parent[x as usize].load(Ordering::Relaxed);
            if p == x {
                return x;
            }
            let gp = parent[p as usize].load(Ordering::Relaxed);
            if gp != p {
                let _ = parent[x as usize].compare_exchange(
                    p,
                    gp,
                    Ordering::Relaxed,
                    Ordering::Relaxed,
                );
            }
            x = p;
        }
    }
    #[inline]
    fn union(parent: &[AtomicU32], mut a: u32, mut b: u32) {
        loop {
            a = find(parent, a);
            b = find(parent, b);
            if a == b {
                return;
            }
            let (hi, lo) = if a > b { (a, b) } else { (b, a) };
            if parent[hi as usize]
                .compare_exchange(hi, lo, Ordering::Relaxed, Ordering::Relaxed)
                .is_ok()
            {
                return;
            }
        }
    }

    edges.edges.par_chunks(4096).for_each(|chunk| {
        for e in chunk {
            match e.count() {
                0 | 1 => {}
                2 => union(&parent, e.first_cell, e.second_cell),
                n => {
                    let start = e.overflow_start as usize;
                    let cells = &edges.overflow_cells[start..start + n as usize];
                    let head = cells[0];
                    for &other in &cells[1..] {
                        union(&parent, head, other);
                    }
                }
            }
        }
    });

    (0..nc)
        .into_par_iter()
        .filter(|&i| parent[i].load(Ordering::Relaxed) == i as u32)
        .count()
}

fn connected_component_count_from_edges_sequential(nc: usize, edges: &CompactEdgeTable) -> usize {
    let mut parent: Vec<u32> = (0..nc as u32).collect();
    let mut rank = vec![0u8; nc];
    #[inline]
    fn find(parent: &mut [u32], mut x: u32) -> u32 {
        while parent[x as usize] != x {
            let p = parent[x as usize];
            parent[x as usize] = parent[p as usize];
            x = p;
        }
        x
    }
    #[inline]
    fn union(parent: &mut [u32], rank: &mut [u8], a: u32, b: u32, components: &mut usize) {
        let ra = find(parent, a);
        let rb = find(parent, b);
        if ra == rb {
            return;
        }
        let (ra_i, rb_i) = (ra as usize, rb as usize);
        if rank[ra_i] < rank[rb_i] {
            parent[ra_i] = rb;
        } else if rank[ra_i] > rank[rb_i] {
            parent[rb_i] = ra;
        } else {
            parent[rb_i] = ra;
            rank[ra_i] += 1;
        }
        *components -= 1;
    }

    let mut components = nc;
    for e in &edges.edges {
        match e.count() {
            0 | 1 => {}
            2 => union(
                &mut parent,
                &mut rank,
                e.first_cell,
                e.second_cell,
                &mut components,
            ),
            n => {
                let start = e.overflow_start as usize;
                let cells = &edges.overflow_cells[start..start + n as usize];
                let head = cells[0];
                for &other in &cells[1..] {
                    union(&mut parent, &mut rank, head, other, &mut components);
                }
            }
        }
    }
    components
}

fn non_manifold_vertex_fans(mesh: &QualityMeshInput) -> Vec<(usize, usize)> {
    non_manifold_vertex_fans_from_edges(mesh, &CompactEdgeTable::build(mesh))
}

pub(crate) fn non_manifold_vertex_fans_from_edges(
    mesh: &QualityMeshInput,
    edges: &CompactEdgeTable,
) -> Vec<(usize, usize)> {
    let nv = mesh.vertices.len();
    if nv == 0 || mesh.cells.is_empty() {
        return Vec::new();
    }

    let inc_counts: Vec<AtomicU32> = (0..nv).map(|_| AtomicU32::new(0)).collect();
    let inc_total: usize = mesh
        .cells
        .par_chunks(1024)
        .map(|chunk| {
            let mut local_total = 0usize;
            for cell in chunk {
                if cell.vertices.len() <= 16 {
                    let mut uniq = [usize::MAX; 16];
                    let mut n = 0usize;
                    for &v in &cell.vertices {
                        if v < nv && !uniq[..n].contains(&v) {
                            uniq[n] = v;
                            n += 1;
                            inc_counts[v].fetch_add(1, Ordering::Relaxed);
                            local_total += 1;
                        }
                    }
                } else {
                    let distinct = cell
                        .vertices
                        .iter()
                        .copied()
                        .filter(|&v| v < nv)
                        .collect::<BTreeSet<_>>();
                    for v in distinct {
                        inc_counts[v].fetch_add(1, Ordering::Relaxed);
                        local_total += 1;
                    }
                }
            }
            local_total
        })
        .sum();
    let mut inc_offsets = vec![0usize; nv + 1];
    for v in 0..nv {
        inc_offsets[v + 1] = inc_offsets[v] + inc_counts[v].load(Ordering::Relaxed) as usize;
    }
    drop(inc_counts);

    let inc_cursors: Vec<AtomicUsize> = inc_offsets[..nv]
        .iter()
        .map(|&off| AtomicUsize::new(off))
        .collect();
    let inc_cells: Vec<AtomicU32> = (0..inc_total).map(|_| AtomicU32::new(0)).collect();
    mesh.cells
        .par_chunks(1024)
        .enumerate()
        .for_each(|(chunk_idx, chunk)| {
            let base_ci = chunk_idx * 1024;
            for (offset, cell) in chunk.iter().enumerate() {
                let ci = (base_ci + offset) as u32;
                if cell.vertices.len() <= 16 {
                    let mut uniq = [usize::MAX; 16];
                    let mut n = 0usize;
                    for &v in &cell.vertices {
                        if v < nv && !uniq[..n].contains(&v) {
                            uniq[n] = v;
                            n += 1;
                            let slot = inc_cursors[v].fetch_add(1, Ordering::Relaxed);
                            inc_cells[slot].store(ci, Ordering::Relaxed);
                        }
                    }
                } else {
                    let distinct = cell
                        .vertices
                        .iter()
                        .copied()
                        .filter(|&v| v < nv)
                        .collect::<BTreeSet<_>>();
                    for v in distinct {
                        let slot = inc_cursors[v].fetch_add(1, Ordering::Relaxed);
                        inc_cells[slot].store(ci, Ordering::Relaxed);
                    }
                }
            }
        });
    drop(inc_cursors);

    let conn_counts: Vec<AtomicU32> = (0..nv).map(|_| AtomicU32::new(0)).collect();
    let conn_total: usize = edges
        .edges
        .par_chunks(4096)
        .map(|chunk| {
            let mut local_total = 0usize;
            for e in chunk {
                let count = e.count();
                if count >= 2 {
                    let c = count as usize;
                    let pairs = c * (c - 1) / 2;
                    conn_counts[e.v0 as usize].fetch_add(pairs as u32, Ordering::Relaxed);
                    conn_counts[e.v1 as usize].fetch_add(pairs as u32, Ordering::Relaxed);
                    local_total += pairs * 2;
                }
            }
            local_total
        })
        .sum();
    let mut conn_offsets = vec![0usize; nv + 1];
    for v in 0..nv {
        conn_offsets[v + 1] = conn_offsets[v] + conn_counts[v].load(Ordering::Relaxed) as usize;
    }
    drop(conn_counts);

    let conn_cursors: Vec<AtomicUsize> = conn_offsets[..nv]
        .iter()
        .map(|&off| AtomicUsize::new(off))
        .collect();
    let conn_pairs: Vec<AtomicU64> = (0..conn_total).map(|_| AtomicU64::new(0)).collect();
    edges.edges.par_chunks(4096).for_each(|chunk| {
        for e in chunk {
            match e.count() {
                0 | 1 => {}
                2 => {
                    let packed = ((e.first_cell as u64) << 32) | (e.second_cell as u64);
                    let sa = conn_cursors[e.v0 as usize].fetch_add(1, Ordering::Relaxed);
                    conn_pairs[sa].store(packed, Ordering::Relaxed);
                    let sb = conn_cursors[e.v1 as usize].fetch_add(1, Ordering::Relaxed);
                    conn_pairs[sb].store(packed, Ordering::Relaxed);
                }
                n => {
                    let start = e.overflow_start as usize;
                    let slice = &edges.overflow_cells[start..start + n as usize];
                    for (index, &left) in slice.iter().enumerate() {
                        for &right in &slice[index + 1..] {
                            let packed = ((left as u64) << 32) | (right as u64);
                            let sa = conn_cursors[e.v0 as usize].fetch_add(1, Ordering::Relaxed);
                            conn_pairs[sa].store(packed, Ordering::Relaxed);
                            let sb = conn_cursors[e.v1 as usize].fetch_add(1, Ordering::Relaxed);
                            conn_pairs[sb].store(packed, Ordering::Relaxed);
                        }
                    }
                }
            }
        }
    });
    drop(conn_cursors);

    (0..nv)
        .into_par_iter()
        .filter_map(|vertex| {
            let cells = &inc_cells[inc_offsets[vertex]..inc_offsets[vertex + 1]];
            if cells.len() <= 1 {
                return None;
            }
            let conns = &conn_pairs[conn_offsets[vertex]..conn_offsets[vertex + 1]];
            let start = cells
                .iter()
                .map(|c| c.load(Ordering::Relaxed))
                .min()
                .unwrap();
            if cells.len() <= 16 {
                let mut seen = [0u32; 16];
                let mut seen_len = 1usize;
                seen[0] = start;
                let mut q_head = 0usize;
                while q_head < seen_len {
                    let ci = seen[q_head];
                    q_head += 1;
                    for pair in conns {
                        let packed = pair.load(Ordering::Relaxed);
                        let left = (packed >> 32) as u32;
                        let right = packed as u32;
                        let next = if left == ci {
                            right
                        } else if right == ci {
                            left
                        } else {
                            continue;
                        };
                        if !seen[..seen_len].contains(&next) && seen_len < 16 {
                            seen[seen_len] = next;
                            seen_len += 1;
                        }
                    }
                }
                (seen_len != cells.len()).then_some((vertex, start as usize))
            } else {
                let mut seen = BTreeSet::from([start]);
                let mut queue = VecDeque::from([start]);
                while let Some(ci) = queue.pop_front() {
                    for pair in conns {
                        let packed = pair.load(Ordering::Relaxed);
                        let left = (packed >> 32) as u32;
                        let right = packed as u32;
                        let next = if left == ci {
                            right
                        } else if right == ci {
                            left
                        } else {
                            continue;
                        };
                        if seen.insert(next) {
                            queue.push_back(next);
                        }
                    }
                }
                (seen.len() != cells.len()).then_some((vertex, start as usize))
            }
        })
        .collect()
}

pub fn non_manifold_vertex_fan_count(mesh: &QualityMeshInput) -> usize {
    non_manifold_vertex_fans(mesh).len()
}

/// One structured topology problem.
#[derive(Clone, Debug)]
pub struct TopologyIssue {
    pub issue_type: TopologyIssueType,
    pub severity: Severity,
    pub cell_id: Option<usize>,
    pub edge_id: Option<(usize, usize)>,
    pub vertex_id: Option<usize>,
    pub message: String,
    pub suggested_fix: String,
}

impl TopologyIssue {
    fn new(
        issue_type: TopologyIssueType,
        cell_id: Option<usize>,
        edge_id: Option<(usize, usize)>,
        vertex_id: Option<usize>,
        message: impl Into<String>,
        suggested_fix: impl Into<String>,
    ) -> Self {
        Self {
            issue_type,
            severity: issue_type.default_severity(),
            cell_id,
            edge_id,
            vertex_id,
            message: message.into(),
            suggested_fix: suggested_fix.into(),
        }
    }
}

fn edge_key(a: usize, b: usize) -> (usize, usize) {
    if a <= b {
        (a, b)
    } else {
        (b, a)
    }
}

fn push_capped(out: &mut Vec<TopologyIssue>, start: usize, issue: TopologyIssue) {
    if out.len() - start < MAX_ISSUES_PER_TYPE {
        out.push(issue);
    }
}

/// Stateless validator over a [`QualityMeshInput`].
pub struct MeshTopologyValidator<'a> {
    pub mesh: &'a QualityMeshInput,
    /// Max adjacent refinement-level jump tolerated before a transition warning.
    pub max_adjacent_level_jump: u32,
}

impl<'a> MeshTopologyValidator<'a> {
    pub fn new(mesh: &'a QualityMeshInput) -> Self {
        Self {
            mesh,
            max_adjacent_level_jump: 1,
        }
    }

    fn nv(&self) -> usize {
        self.mesh.vertices.len()
    }
    fn nc(&self) -> usize {
        self.mesh.cells.len()
    }

    pub fn validate_indices(&self) -> Vec<TopologyIssue> {
        let nv = self.nv();
        let nc = self.nc();
        let bad_cells: Vec<usize> = (0..nc)
            .into_par_iter()
            .filter(|&ci| {
                let cell = &self.mesh.cells[ci];
                cell.vertices.iter().any(|&v| v >= nv) || cell.neighbors.iter().any(|&n| n >= nc)
            })
            .collect();
        let mut issues = Vec::new();
        let mut bad_vertex_count = 0usize;
        for ci in bad_cells {
            let cell = &self.mesh.cells[ci];
            for &v in &cell.vertices {
                if v >= nv && bad_vertex_count < MAX_ISSUES_PER_TYPE {
                    bad_vertex_count += 1;
                    issues.push(TopologyIssue::new(
                        TopologyIssueType::InvalidVertexIndex,
                        Some(ci),
                        None,
                        Some(v),
                        format!("cell {ci} uses vertex {v} (>= {nv})"),
                        "drop the cell or remap to a valid vertex index",
                    ));
                }
            }
            for &n in &cell.neighbors {
                if n >= nc {
                    issues.push(TopologyIssue::new(
                        TopologyIssueType::InvalidCellIndex,
                        Some(ci),
                        None,
                        None,
                        format!("cell {ci} lists neighbor {n} (>= {nc})"),
                        "drop the stale neighbor id",
                    ));
                }
            }
        }
        issues
    }

    /// Degenerate / out-of-range edges (broken connectivity).
    pub fn validate_edges(&self) -> Vec<TopologyIssue> {
        self.validate_dangling_edges()
    }

    pub fn validate_dangling_edges(&self) -> Vec<TopologyIssue> {
        let nv = self.nv();
        let bad_cells: Vec<usize> = (0..self.nc())
            .into_par_iter()
            .filter(|&ci| {
                let cell = &self.mesh.cells[ci];
                let m = cell.vertices.len();
                (0..m).any(|k| {
                    let a = cell.vertices[k];
                    let b = cell.vertices[(k + 1) % m];
                    a >= nv || b >= nv || a == b
                })
            })
            .collect();
        let mut issues = Vec::new();
        for ci in bad_cells {
            if issues.len() >= MAX_ISSUES_PER_TYPE {
                break;
            }
            let cell = &self.mesh.cells[ci];
            let m = cell.vertices.len();
            for k in 0..m {
                let a = cell.vertices[k];
                let b = cell.vertices[(k + 1) % m];
                if a >= nv || b >= nv || a == b {
                    push_capped(
                        &mut issues,
                        0,
                        TopologyIssue::new(
                            TopologyIssueType::DanglingEdge,
                            Some(ci),
                            Some((a, b)),
                            None,
                            format!("cell {ci} has a degenerate/out-of-range edge ({a},{b})"),
                            "drop the degenerate edge / fix the ring",
                        ),
                    );
                }
            }
        }
        issues
    }

    pub fn validate_duplicate_edges(&self) -> Vec<TopologyIssue> {
        self.validate_duplicate_edges_from_edges(&CompactEdgeTable::build(self.mesh))
    }

    fn validate_duplicate_edges_from_edges(&self, edges: &CompactEdgeTable) -> Vec<TopologyIssue> {
        let mut issues = Vec::new();
        for e in &edges.edges {
            if e.count() > 2 {
                let mut tmp = [0u32; 2];
                let cells = edges.entry_cells(e, &mut tmp);
                let edge = (e.v0 as usize, e.v1 as usize);
                push_capped(
                    &mut issues,
                    0,
                    TopologyIssue::new(
                        TopologyIssueType::DuplicateEdge,
                        cells.first().map(|&c| c as usize),
                        Some(edge),
                        None,
                        format!(
                            "edge {edge:?} shared by {} cells (non-manifold)",
                            cells.len()
                        ),
                        "split / rebuild the non-manifold edge",
                    ),
                );
                if issues.len() >= MAX_ISSUES_PER_TYPE {
                    break;
                }
            }
        }
        issues
    }

    pub fn validate_shared_edge_orientation(&self) -> Vec<TopologyIssue> {
        self.validate_shared_edge_orientation_from_edges(&CompactEdgeTable::build(self.mesh))
    }

    fn validate_shared_edge_orientation_from_edges(
        &self,
        edges: &CompactEdgeTable,
    ) -> Vec<TopologyIssue> {
        let mut issues = Vec::new();
        for e in &edges.edges {
            if e.same_direction() {
                let edge = (e.v0 as usize, e.v1 as usize);
                push_capped(
                    &mut issues,
                    0,
                    TopologyIssue::new(
                        TopologyIssueType::MisorientedSharedEdge,
                        Some(e.first_cell as usize),
                        Some(edge),
                        None,
                        format!(
                            "edge {edge:?} has the same direction in cells {} and {}",
                            e.first_cell, e.second_cell
                        ),
                        "rewind one incident cell so shared edges are opposite",
                    ),
                );
                if issues.len() >= MAX_ISSUES_PER_TYPE {
                    break;
                }
            }
        }
        issues
    }

    pub fn validate_closed_cell_neighbors(&self) -> Vec<TopologyIssue> {
        self.validate_closed_cell_neighbors_from_edges(&CompactEdgeTable::build(self.mesh))
    }

    fn validate_closed_cell_neighbors_from_edges(
        &self,
        edges: &CompactEdgeTable,
    ) -> Vec<TopologyIssue> {
        let nc = self.nc();
        let bad_cells: Vec<usize> = (0..nc)
            .into_par_iter()
            .filter(|&ci| {
                let cell = &self.mesh.cells[ci];
                let m = cell.vertices.len();
                if m < 3 {
                    return false;
                }
                if m <= 16 {
                    let mut derived = [0usize; 16];
                    let mut dlen = 0usize;
                    for k in 0..m {
                        let a = cell.vertices[k];
                        let b = cell.vertices[(k + 1) % m];
                        let Some(entry) = edges.get(a, b) else {
                            return false;
                        };
                        let Some(other) = edges.entry_single_other_cell(entry, ci) else {
                            return false;
                        };
                        if !derived[..dlen].contains(&other) {
                            derived[dlen] = other;
                            dlen += 1;
                        }
                    }
                    derived[..dlen].sort_unstable();
                    if cell.neighbors.len() <= 16 {
                        let mut declared = [0usize; 16];
                        let mut nlen = 0usize;
                        for &nb in &cell.neighbors {
                            if nb < nc && nb != ci {
                                declared[nlen] = nb;
                                nlen += 1;
                            }
                        }
                        declared[..nlen].sort_unstable();
                        // Fast dedup compare
                        let mut dedup_len = 0usize;
                        for i in 0..nlen {
                            if dedup_len == 0 || declared[i] != declared[dedup_len - 1] {
                                declared[dedup_len] = declared[i];
                                dedup_len += 1;
                            }
                        }
                        return declared[..dedup_len] != derived[..dlen];
                    }
                }
                let mut derived = Vec::with_capacity(m);
                for k in 0..m {
                    let a = cell.vertices[k];
                    let b = cell.vertices[(k + 1) % m];
                    let Some(entry) = edges.get(a, b) else {
                        return false;
                    };
                    let Some(other) = edges.entry_single_other_cell(entry, ci) else {
                        return false;
                    };
                    if !derived.contains(&other) {
                        derived.push(other);
                    }
                }
                derived.sort_unstable();
                let mut declared: Vec<usize> = cell
                    .neighbors
                    .iter()
                    .copied()
                    .filter(|&nb| nb < nc && nb != ci)
                    .collect();
                declared.sort_unstable();
                declared.dedup();
                declared != derived
            })
            .collect();

        let mut issues = Vec::new();
        for ci in bad_cells.into_iter().take(MAX_ISSUES_PER_TYPE) {
            let cell = &self.mesh.cells[ci];
            let m = cell.vertices.len();
            let mut derived = Vec::with_capacity(m);
            for k in 0..m {
                let a = cell.vertices[k];
                let b = cell.vertices[(k + 1) % m];
                if let Some(entry) = edges.get(a, b) {
                    if let Some(other) = edges.entry_single_other_cell(entry, ci) {
                        if !derived.contains(&other) {
                            derived.push(other);
                        }
                    }
                }
            }
            derived.sort_unstable();
            let mut declared: Vec<usize> = cell
                .neighbors
                .iter()
                .copied()
                .filter(|&nb| nb < nc && nb != ci)
                .collect();
            declared.sort_unstable();
            declared.dedup();
            push_capped(
                &mut issues,
                0,
                TopologyIssue::new(
                    TopologyIssueType::NeighborDegreeMismatch,
                    Some(ci),
                    None,
                    None,
                    format!(
                        "cell {ci} declares neighbors {declared:?} but edge topology gives {derived:?}"
                    ),
                    "derive neighbors from shared edges or fix the stale neighbor list",
                ),
            );
        }
        issues
    }

    pub fn validate_neighbors(&self) -> Vec<TopologyIssue> {
        let nc = self.nc();
        let bad_cells: Vec<usize> = (0..nc)
            .into_par_iter()
            .filter(|&ci| {
                self.mesh.cells[ci]
                    .neighbors
                    .iter()
                    .any(|&nb| nb < nc && !self.mesh.cells[nb].neighbors.contains(&ci))
            })
            .collect();
        let mut issues = Vec::new();
        for ci in bad_cells {
            if issues.len() >= MAX_ISSUES_PER_TYPE {
                break;
            }
            for &nb in &self.mesh.cells[ci].neighbors {
                if nb < nc && !self.mesh.cells[nb].neighbors.contains(&ci) {
                    push_capped(
                        &mut issues,
                        0,
                        TopologyIssue::new(
                            TopologyIssueType::NonreciprocalNeighbor,
                            Some(ci),
                            None,
                            None,
                            format!(
                                "cell {ci} lists {nb} as neighbor but {nb} does not reciprocate"
                            ),
                            "make adjacency symmetric (add ci to cell nb's neighbors)",
                        ),
                    );
                }
            }
        }
        issues
    }

    /// Each cell must canonical at least 3 distinct, in-range vertices.
    pub fn validate_cell_vertex_incidence(&self) -> Vec<TopologyIssue> {
        let nv = self.nv();
        let bad_cells: Vec<usize> = (0..self.nc())
            .into_par_iter()
            .filter(|&ci| !cell_has_at_least_3_distinct_valid(&self.mesh.cells[ci], nv))
            .collect();
        let mut issues = Vec::new();
        for ci in bad_cells.into_iter().take(MAX_ISSUES_PER_TYPE) {
            let mut distinct = Vec::new();
            for &v in &self.mesh.cells[ci].vertices {
                if v < nv && !distinct.contains(&v) {
                    distinct.push(v);
                }
            }
            push_capped(
                &mut issues,
                0,
                TopologyIssue::new(
                    TopologyIssueType::CellVertexIncidence,
                    Some(ci),
                    None,
                    None,
                    format!(
                        "cell {ci} has only {} distinct valid vertices",
                        distinct.len()
                    ),
                    "drop the degenerate cell",
                ),
            );
        }
        issues
    }

    pub fn validate_polygon_edge_counts(&self) -> Vec<TopologyIssue> {
        let bad_cells: Vec<usize> = (0..self.nc())
            .into_par_iter()
            .filter(|&ci| self.mesh.cells[ci].vertices.len() < 3)
            .collect();
        let mut issues = Vec::new();
        for ci in bad_cells.into_iter().take(MAX_ISSUES_PER_TYPE) {
            let cell = &self.mesh.cells[ci];
            push_capped(
                &mut issues,
                0,
                TopologyIssue::new(
                    TopologyIssueType::AbnormalPolygonEdgeCount,
                    Some(ci),
                    None,
                    None,
                    format!("cell {ci} has {} edges (< 3)", cell.vertices.len()),
                    "drop or rebuild the polygon",
                ),
            );
        }
        issues
    }

    pub fn validate_orphan_cells(&self) -> Vec<TopologyIssue> {
        self.validate_orphan_cells_from_edges(&CompactEdgeTable::build(self.mesh))
    }

    fn validate_orphan_cells_from_edges(&self, edges: &CompactEdgeTable) -> Vec<TopologyIssue> {
        let nv = self.nv();
        let bad_cells: Vec<usize> = (0..self.nc())
            .into_par_iter()
            .filter(|&ci| {
                let cell = &self.mesh.cells[ci];
                let m = cell.vertices.len();
                if m < 3 {
                    return false;
                }
                !(0..m).any(|k| {
                    let a = cell.vertices[k];
                    let b = cell.vertices[(k + 1) % m];
                    a < nv
                        && b < nv
                        && a != b
                        && edges
                            .get(a, b)
                            .is_some_and(|e| edges.entry_has_other_cell(e, ci))
                })
            })
            .collect();
        let mut issues = Vec::new();
        for ci in bad_cells.into_iter().take(MAX_ISSUES_PER_TYPE) {
            push_capped(
                &mut issues,
                0,
                TopologyIssue::new(
                    TopologyIssueType::OrphanCell,
                    Some(ci),
                    None,
                    None,
                    format!("cell {ci} shares no edge with any other cell"),
                    "reconnect or drop the isolated cell",
                ),
            );
        }
        issues
    }

    /// Refinement levels must be consistent (all cells carry a level, or none do).
    pub fn validate_refinement_levels(&self) -> Vec<TopologyIssue> {
        let with = self
            .mesh
            .cells
            .par_iter()
            .filter(|c| c.refine_level.is_some())
            .count();
        let mut issues = Vec::new();
        if with != 0 && with != self.nc() {
            issues.push(TopologyIssue::new(
                TopologyIssueType::InvalidRefinementLevel,
                None,
                None,
                None,
                format!(
                    "{with}/{} cells carry a refine_level (inconsistent)",
                    self.nc()
                ),
                "assign a level to every cell or none",
            ));
        }
        issues
    }

    pub fn validate_transition_continuity(&self) -> Vec<TopologyIssue> {
        let max_jump = self.max_adjacent_level_jump;
        let bad_cells: Vec<usize> = (0..self.nc())
            .into_par_iter()
            .filter(|&ci| {
                let cell = &self.mesh.cells[ci];
                let Some(la) = cell.refine_level else {
                    return false;
                };
                cell.neighbors.iter().any(|&nb| {
                    self.mesh
                        .cells
                        .get(nb)
                        .and_then(|o| o.refine_level)
                        .is_some_and(|lb| la.abs_diff(lb) > max_jump)
                })
            })
            .collect();
        let mut issues = Vec::new();
        for ci in bad_cells {
            if issues.len() >= MAX_ISSUES_PER_TYPE {
                break;
            }
            let Some(la) = self.mesh.cells[ci].refine_level else {
                continue;
            };
            for &nb in &self.mesh.cells[ci].neighbors {
                let Some(lb) = self.mesh.cells.get(nb).and_then(|o| o.refine_level) else {
                    continue;
                };
                if la.abs_diff(lb) > max_jump {
                    push_capped(
                        &mut issues,
                        0,
                        TopologyIssue::new(
                            TopologyIssueType::TransitionDiscontinuity,
                            Some(ci),
                            None,
                            None,
                            format!(
                                "cells {ci}/{nb} differ by {} refinement levels (> {max_jump})",
                                la.abs_diff(lb)
                            ),
                            "insert transition cells or smooth target levels",
                        ),
                    );
                }
            }
        }
        issues
    }

    pub(crate) fn validate_transition_continuity_from_edges(
        &self,
        edges: &CompactEdgeTable,
    ) -> Vec<TopologyIssue> {
        let max_jump = self.max_adjacent_level_jump;
        let has_discontinuity = edges.edges.par_iter().any(|entry| {
            if entry.count() < 2 {
                return false;
            }
            let mut tmp = [0u32; 2];
            let cells = edges.entry_cells(entry, &mut tmp);
            for (idx, &a) in cells.iter().enumerate() {
                let Some(la) = self.mesh.cells.get(a as usize).and_then(|c| c.refine_level) else {
                    continue;
                };
                for &b in &cells[idx + 1..] {
                    if a == b {
                        continue;
                    }
                    if self
                        .mesh
                        .cells
                        .get(b as usize)
                        .and_then(|c| c.refine_level)
                        .is_some_and(|lb| la.abs_diff(lb) > max_jump)
                    {
                        return true;
                    }
                }
            }
            false
        });
        if !has_discontinuity {
            return Vec::new();
        }
        let mut issues = Vec::new();
        for ci in 0..self.nc() {
            if issues.len() >= MAX_ISSUES_PER_TYPE {
                break;
            }
            let cell = &self.mesh.cells[ci];
            let Some(la) = cell.refine_level else {
                continue;
            };
            let m = cell.vertices.len();
            let mut neighbors = Vec::with_capacity(m);
            for k in 0..m {
                let a = cell.vertices[k];
                let b = cell.vertices[(k + 1) % m];
                if let Some(entry) = edges.get(a, b) {
                    let mut tmp = [0u32; 2];
                    for &other in edges.entry_cells(entry, &mut tmp) {
                        let nb = other as usize;
                        if nb != ci && !neighbors.contains(&nb) {
                            neighbors.push(nb);
                        }
                    }
                }
            }
            neighbors.sort_unstable();
            for nb in neighbors {
                let Some(lb) = self.mesh.cells.get(nb).and_then(|o| o.refine_level) else {
                    continue;
                };
                if la.abs_diff(lb) > max_jump {
                    push_capped(
                        &mut issues,
                        0,
                        TopologyIssue::new(
                            TopologyIssueType::TransitionDiscontinuity,
                            Some(ci),
                            None,
                            None,
                            format!(
                                "cells {ci}/{nb} differ by {} refinement levels (> {max_jump})",
                                la.abs_diff(lb)
                            ),
                            "insert transition cells or smooth target levels",
                        ),
                    );
                }
            }
        }
        issues
    }

    pub fn validate_connected_components(&self) -> Vec<TopologyIssue> {
        let edges = CompactEdgeTable::build(self.mesh);
        self.validate_connected_components_count(connected_component_count_from_edges(
            self.mesh, &edges,
        ))
    }

    fn validate_connected_components_count(&self, count: usize) -> Vec<TopologyIssue> {
        if count <= 1 {
            return Vec::new();
        }
        vec![TopologyIssue::new(
            TopologyIssueType::DisconnectedMesh,
            None,
            None,
            None,
            format!("mesh contains {count} edge-connected cell components"),
            "connect the components or export them as separate meshes",
        )]
    }

    pub fn validate_non_manifold_vertex_fans(&self) -> Vec<TopologyIssue> {
        let edges = CompactEdgeTable::build(self.mesh);
        self.validate_non_manifold_vertex_fans_list(&non_manifold_vertex_fans_from_edges(
            self.mesh, &edges,
        ))
    }

    fn validate_non_manifold_vertex_fans_list(
        &self,
        fans: &[(usize, usize)],
    ) -> Vec<TopologyIssue> {
        fans.iter()
            .copied()
            .take(MAX_ISSUES_PER_TYPE)
            .map(|(vertex, cell)| {
                TopologyIssue::new(
                    TopologyIssueType::NonManifoldVertexFan,
                    Some(cell),
                    None,
                    Some(vertex),
                    format!("vertex {vertex} has multiple disconnected incident-cell fans"),
                    "split the vertex so each incident-cell fan has its own vertex id",
                )
            })
            .collect()
    }

    pub fn validate_boundary_loops(&self) -> Vec<TopologyIssue> {
        self.boundary_degree_issues(&boundary_topology(self.mesh))
    }

    fn boundary_degree_issues(&self, boundary: &BoundaryTopology) -> Vec<TopologyIssue> {
        boundary
            .invalid_vertex_degrees
            .iter()
            .copied()
            .take(MAX_ISSUES_PER_TYPE)
            .map(|(vertex, degree)| {
                TopologyIssue::new(
                    TopologyIssueType::BoundaryVertexDegree,
                    None,
                    None,
                    Some(vertex),
                    format!("boundary vertex {vertex} has degree {degree}, expected 2"),
                    "close the boundary chain or split the boundary junction",
                )
            })
            .collect()
    }

    pub fn validate_genus_zero_euler(&self) -> Vec<TopologyIssue> {
        let edges = CompactEdgeTable::build(self.mesh);
        let boundary = boundary_topology_from_edges(&edges);
        self.genus_zero_euler_issues(&boundary, &edges)
    }

    fn genus_zero_euler_issues(
        &self,
        boundary: &BoundaryTopology,
        edges: &CompactEdgeTable,
    ) -> Vec<TopologyIssue> {
        let Some(expected) = genus_zero_euler_expectation_from_edges(self.mesh, boundary, edges)
        else {
            return Vec::new();
        };
        let actual = euler_characteristic_from_edges(self.mesh, edges);
        if actual == expected {
            return Vec::new();
        }
        vec![TopologyIssue::new(
            TopologyIssueType::EulerCharacteristicMismatch,
            None,
            None,
            None,
            format!(
                "Euler characteristic {actual} differs from genus-zero boundary expectation {expected} (components={}, boundary_loops={})",
                connected_component_count_from_edges(self.mesh, edges),
                boundary.loops.len()
            ),
            "repair missing/duplicate cells or boundary connectivity",
        )]
    }

    pub fn validate_boundary_contract(&self) -> Vec<TopologyIssue> {
        self.validate_boundary_contract_from_edges(&CompactEdgeTable::build(self.mesh))
    }

    fn validate_boundary_contract_from_edges(
        &self,
        edges: &CompactEdgeTable,
    ) -> Vec<TopologyIssue> {
        let pre = PrecomputedTopology::compute(self.mesh, edges);
        self.validate_boundary_contract_from_precomputed(edges, &pre)
    }

    fn validate_boundary_contract_from_precomputed(
        &self,
        edges: &CompactEdgeTable,
        pre: &PrecomputedTopology,
    ) -> Vec<TopologyIssue> {
        let mut issues = self.boundary_degree_issues(&pre.boundary);
        if !self.mesh.cells.is_empty()
            && pre.boundary.invalid_vertex_degrees.is_empty()
            && !self
                .mesh
                .cells
                .par_iter()
                .any(|cell| !cell_has_all_distinct_valid(cell, self.nv()))
            && !edges.edges.par_iter().any(|e| e.count() > 2)
            && pre.non_manifold_fans.is_empty()
        {
            if let Ok(loops) = isize::try_from(pre.boundary.loops.len()) {
                let expected = 2 * pre.components as isize - loops;
                if pre.euler != expected {
                    issues.push(TopologyIssue::new(
                        TopologyIssueType::EulerCharacteristicMismatch,
                        None,
                        None,
                        None,
                        format!(
                            "Euler characteristic {} differs from genus-zero boundary expectation {expected} (components={}, boundary_loops={})",
                            pre.euler,
                            pre.components,
                            pre.boundary.loops.len()
                        ),
                        "repair missing/duplicate cells or boundary connectivity",
                    ));
                }
            }
        }
        issues
    }

    /// Run every validator. Issues are capped per type ([`MAX_ISSUES_PER_TYPE`]).
    pub fn validate_all(&self) -> Vec<TopologyIssue> {
        let edges = CompactEdgeTable::build(self.mesh);
        let pre = PrecomputedTopology::compute(self.mesh, &edges);
        self.validate_all_from_precomputed(&edges, &pre)
    }

    pub(crate) fn validate_all_from_precomputed(
        &self,
        edges: &CompactEdgeTable,
        pre: &PrecomputedTopology,
    ) -> Vec<TopologyIssue> {
        let mut all = Vec::new();
        all.extend(self.validate_indices());
        all.extend(self.validate_dangling_edges());
        all.extend(self.validate_duplicate_edges_from_edges(edges));
        all.extend(self.validate_shared_edge_orientation_from_edges(edges));
        all.extend(self.validate_closed_cell_neighbors_from_edges(edges));
        all.extend(self.validate_neighbors());
        all.extend(self.validate_cell_vertex_incidence());
        all.extend(self.validate_polygon_edge_counts());
        all.extend(self.validate_orphan_cells_from_edges(edges));
        all.extend(self.validate_refinement_levels());
        all.extend(self.validate_transition_continuity());
        all.extend(self.validate_connected_components_count(pre.components));
        all.extend(self.validate_non_manifold_vertex_fans_list(&pre.non_manifold_fans));
        all.extend(self.validate_boundary_contract_from_precomputed(edges, pre));
        all
    }

    pub(crate) fn validate_derived_topology_from_precomputed(
        &self,
        edges: &CompactEdgeTable,
        pre: &PrecomputedTopology,
    ) -> Vec<TopologyIssue> {
        let mut all = Vec::new();
        all.extend(self.validate_indices());
        all.extend(self.validate_dangling_edges());
        all.extend(self.validate_duplicate_edges_from_edges(edges));
        all.extend(self.validate_shared_edge_orientation_from_edges(edges));
        all.extend(self.validate_cell_vertex_incidence());
        all.extend(self.validate_polygon_edge_counts());
        all.extend(self.validate_orphan_cells_from_edges(edges));
        all.extend(self.validate_refinement_levels());
        all.extend(self.validate_transition_continuity_from_edges(edges));
        all.extend(self.validate_connected_components_count(pre.components));
        all.extend(self.validate_non_manifold_vertex_fans_list(&pre.non_manifold_fans));
        all.extend(self.validate_boundary_contract_from_precomputed(edges, pre));
        all
    }
}

/// Worst severity among issues mapped to a coarse pass/warn/fail string.
pub fn worst_severity(issues: &[TopologyIssue]) -> Option<Severity> {
    if issues.iter().any(|i| i.severity == Severity::Fail) {
        Some(Severity::Fail)
    } else if issues.iter().any(|i| i.severity == Severity::Warn) {
        Some(Severity::Warn)
    } else {
        None
    }
}

// ---------------------------------------------------------------------------
// Repair hooks — operate on refinement target levels only (no mesh-structure rewrite).
// ---------------------------------------------------------------------------

/// What a repair pass changed; serialize with [`RepairReport::to_json`] / `to_md`.
#[derive(Clone, Debug, Default)]
pub struct RepairReport {
    /// `(action, cells_changed)` per hook.
    pub actions: Vec<(String, usize)>,
    /// Issues that level-repair cannot fix (catastrophic connectivity).
    pub unrepairable: Vec<TopologyIssue>,
}

impl RepairReport {
    pub fn total_changed(&self) -> usize {
        self.actions.iter().map(|(_, n)| n).sum()
    }

    pub fn to_json(&self) -> String {
        let mut s = String::from("{\n  \"kind\": \"earthmesh_repair_report\",\n  \"actions\": [\n");
        for (i, (a, n)) in self.actions.iter().enumerate() {
            let comma = if i + 1 < self.actions.len() { "," } else { "" };
            s.push_str(&format!(
                "    {{\"action\": \"{a}\", \"cells_changed\": {n}}}{comma}\n"
            ));
        }
        s.push_str(&format!(
            "  ],\n  \"total_changed\": {},\n  \"unrepairable_count\": {}\n}}\n",
            self.total_changed(),
            self.unrepairable.len()
        ));
        s
    }

    pub fn to_md(&self) -> String {
        let mut s = String::from("## Repair report\n\n");
        for (a, n) in &self.actions {
            s.push_str(&format!("- {a}: {n} cell(s) changed\n"));
        }
        s.push_str(&format!("\n- total changed: {}\n", self.total_changed()));
        if !self.unrepairable.is_empty() {
            s.push_str(&format!(
                "- **unrepairable (catastrophic): {}**\n",
                self.unrepairable.len()
            ));
            for issue in &self.unrepairable {
                s.push_str(&format!(
                    "  - {}: {}\n",
                    issue.issue_type.as_str(),
                    issue.message
                ));
            }
        }
        s
    }
}

/// Downgrade refined cells whose every neighbor is strictly coarser (isolated refinement).
/// Returns the number of cells changed.
pub fn remove_isolated_refined_cells(levels: &mut [u32], neighbors: &[Vec<usize>]) -> usize {
    let snapshot = levels.to_vec();
    let mut changed = 0;
    for ci in 0..levels.len() {
        let la = snapshot[ci];
        let nbs = neighbors.get(ci).map(|v| v.as_slice()).unwrap_or(&[]);
        if la > 0
            && !nbs.is_empty()
            && nbs
                .iter()
                .all(|&nb| snapshot.get(nb).copied().map(|lb| lb < la).unwrap_or(false))
        {
            let max_nb = nbs
                .iter()
                .filter_map(|&nb| snapshot.get(nb).copied())
                .max()
                .unwrap_or(0);
            levels[ci] = max_nb;
            changed += 1;
        }
    }
    changed
}

/// One smoothing pass: clamp each level to `max(neighbor) + 1`. Returns cells changed.
pub fn smooth_target_levels(levels: &mut [u32], neighbors: &[Vec<usize>]) -> usize {
    let snapshot = levels.to_vec();
    let mut changed = 0;
    for ci in 0..levels.len() {
        let nbs = neighbors.get(ci).map(|v| v.as_slice()).unwrap_or(&[]);
        if let Some(max_nb) = nbs.iter().filter_map(|&nb| snapshot.get(nb).copied()).max() {
            let cap = max_nb + 1;
            if snapshot[ci] > cap {
                levels[ci] = cap;
                changed += 1;
            }
        }
    }
    changed
}

/// Iteratively lower levels so no adjacent pair differs by more than `max_jump`.
/// Returns cells changed.
pub fn enforce_max_adjacent_level_jump(
    levels: &mut [u32],
    neighbors: &[Vec<usize>],
    max_jump: u32,
) -> usize {
    let mut changed = 0;
    let mut iterations = 0;
    loop {
        let snapshot = levels.to_vec();
        let mut any = false;
        for ci in 0..levels.len() {
            let nbs = neighbors.get(ci).map(|v| v.as_slice()).unwrap_or(&[]);
            let min_nb = nbs.iter().filter_map(|&nb| snapshot.get(nb).copied()).min();
            if let Some(min_nb) = min_nb {
                if snapshot[ci] > min_nb + max_jump {
                    levels[ci] = min_nb + max_jump;
                    changed += 1;
                    any = true;
                }
            }
        }
        iterations += 1;
        if !any || iterations > levels.len() + 1 {
            break;
        }
    }
    changed
}

/// Issues that level-repair cannot fix (broken connectivity needs mesh surgery).
pub fn mark_unrepairable(issues: &[TopologyIssue]) -> Vec<TopologyIssue> {
    use TopologyIssueType::*;
    issues
        .iter()
        .filter(|i| {
            matches!(
                i.issue_type,
                InvalidVertexIndex
                    | InvalidCellIndex
                    | CellVertexIncidence
                    | DuplicateEdge
                    | DanglingEdge
                    | OrphanCell
                    | NonreciprocalNeighbor
                    | AbnormalPolygonEdgeCount
                    | DisconnectedMesh
                    | NonManifoldVertexFan
                    | BoundaryVertexDegree
                    | EulerCharacteristicMismatch
            )
        })
        .cloned()
        .collect()
}

/// Apply the level-repair hooks in order and emit a [`RepairReport`]. Mutates `levels`.
pub fn run_repair_hooks(
    levels: &mut [u32],
    neighbors: &[Vec<usize>],
    issues: &[TopologyIssue],
    max_jump: u32,
) -> RepairReport {
    let mut report = RepairReport::default();
    let n = remove_isolated_refined_cells(levels, neighbors);
    report
        .actions
        .push(("remove_isolated_refined_cells".to_string(), n));
    let n = smooth_target_levels(levels, neighbors);
    report.actions.push(("smooth_target_levels".to_string(), n));
    let n = enforce_max_adjacent_level_jump(levels, neighbors, max_jump);
    report
        .actions
        .push(("enforce_max_adjacent_level_jump".to_string(), n));
    report.unrepairable = mark_unrepairable(issues);
    report
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{QualityCell, QualityMeshInput};
    use earthmesh_geometry::Point;

    fn two_square_mesh() -> QualityMeshInput {
        QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(1.0, 1.0),
                Point::new(0.0, 1.0),
                Point::new(2.0, 0.0),
                Point::new(2.0, 1.0),
            ],
            cells: vec![
                QualityCell {
                    vertices: vec![0, 1, 2, 3],
                    refine_level: Some(0),
                    neighbors: vec![1],
                },
                QualityCell {
                    vertices: vec![1, 4, 5, 2],
                    refine_level: Some(0),
                    neighbors: vec![0],
                },
            ],
        }
    }

    fn square_ring_mesh() -> QualityMeshInput {
        let vertices = (0..4)
            .flat_map(|y| (0..4).map(move |x| Point::new(f64::from(x), f64::from(y))))
            .collect();
        let vertex = |x: usize, y: usize| y * 4 + x;
        let cells = (0..3)
            .flat_map(|y| {
                (0..3).filter_map(move |x| {
                    (x != 1 || y != 1).then_some(QualityCell {
                        vertices: vec![
                            vertex(x, y),
                            vertex(x + 1, y),
                            vertex(x + 1, y + 1),
                            vertex(x, y + 1),
                        ],
                        refine_level: Some(0),
                        neighbors: Vec::new(),
                    })
                })
            })
            .collect();
        QualityMeshInput { vertices, cells }
    }

    fn two_component_mesh() -> QualityMeshInput {
        let left = two_square_mesh();
        let mut vertices = left.vertices.clone();
        vertices.extend(
            left.vertices
                .iter()
                .map(|point| Point::new(point.x + 4.0, point.y)),
        );
        let offset = left.vertices.len();
        let mut cells = left.cells.clone();
        cells.extend(left.cells.iter().cloned().map(|mut cell| {
            cell.vertices
                .iter_mut()
                .for_each(|vertex| *vertex += offset);
            cell.neighbors
                .iter_mut()
                .for_each(|neighbor| *neighbor += 2);
            cell
        }));
        QualityMeshInput { vertices, cells }
    }

    #[test]
    fn computed_topology_matches_standalone_helpers() {
        let mut cases = vec![two_square_mesh(), square_ring_mesh(), two_component_mesh()];
        for ring in [vec![0, 1, 2, 99], vec![0, 1, 1, 2], vec![0, 1], vec![]] {
            let mut mesh = two_square_mesh();
            mesh.cells[0].vertices = ring;
            cases.push(mesh);
        }
        let mut duplicate = two_square_mesh();
        duplicate.cells.push(duplicate.cells[0].clone());
        cases.push(duplicate);
        let mut empty = two_square_mesh();
        empty.cells.clear();
        cases.push(empty);

        let mut reversed = two_square_mesh();
        reversed.cells[1].vertices.reverse();
        reversed.cells[0].neighbors.push(99);
        reversed.cells[1].refine_level = Some(3);
        cases.push(reversed);
        let mut capped = two_square_mesh();
        capped.cells = vec![capped.cells[0].clone(); MAX_ISSUES_PER_TYPE + 2];
        cases.push(capped);

        for mesh in cases {
            let validator = MeshTopologyValidator::new(&mesh);
            let standalone_issues = [
                validator.validate_indices(),
                validator.validate_dangling_edges(),
                validator.validate_duplicate_edges(),
                validator.validate_shared_edge_orientation(),
                validator.validate_closed_cell_neighbors(),
                validator.validate_neighbors(),
                validator.validate_cell_vertex_incidence(),
                validator.validate_polygon_edge_counts(),
                validator.validate_orphan_cells(),
                validator.validate_refinement_levels(),
                validator.validate_transition_continuity(),
                validator.validate_connected_components(),
                validator.validate_non_manifold_vertex_fans(),
                validator.validate_boundary_contract(),
            ]
            .concat();
            assert_eq!(
                format!("{:?}", validator.validate_all()),
                format!("{standalone_issues:?}")
            );
            let report = crate::compute(&mesh, &crate::QualityThresholds::default());
            let boundary = boundary_topology(&mesh);
            assert_eq!(report.topology.boundary_edge_count, boundary.edge_count);
            assert_eq!(report.topology.boundary_loop_count, boundary.loops.len());
            assert_eq!(
                report.topology.boundary_vertex_degree_violation_count,
                boundary.invalid_vertex_degrees.len()
            );
            assert_eq!(
                report.topology.euler_characteristic,
                euler_characteristic(&mesh)
            );
            assert_eq!(
                report.topology.connected_component_count,
                connected_component_count(&mesh)
            );
            assert_eq!(
                report.topology.non_manifold_vertex_fan_count,
                non_manifold_vertex_fan_count(&mesh)
            );
            assert_eq!(
                format!("{:?}", report.topology_issues),
                format!("{:?}", MeshTopologyValidator::new(&mesh).validate_all())
            );
        }
    }

    #[test]
    fn boundary_contract_enumerates_region_hole_and_multipart_loops() {
        let cases = [
            (two_square_mesh(), 1, 1, 1),
            (square_ring_mesh(), 1, 2, 0),
            (two_component_mesh(), 2, 2, 2),
        ];

        for (mesh, components, loops, expected_euler) in cases {
            let boundary = boundary_topology(&mesh);
            assert!(boundary.invalid_vertex_degrees.is_empty());
            assert_eq!(boundary.loops.len(), loops);
            assert_eq!(connected_component_count(&mesh), components);
            assert_eq!(
                genus_zero_euler_expectation(&mesh, &boundary),
                Some(expected_euler)
            );
            assert_eq!(euler_characteristic(&mesh), expected_euler);
        }
    }

    #[test]
    fn boundary_contract_keeps_closed_sphere_euler_two() {
        let mesh = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(0.0, 1.0),
                Point::new(-1.0, -1.0),
            ],
            cells: vec![
                QualityCell {
                    vertices: vec![0, 2, 1],
                    ..QualityCell::default()
                },
                QualityCell {
                    vertices: vec![0, 1, 3],
                    ..QualityCell::default()
                },
                QualityCell {
                    vertices: vec![1, 2, 3],
                    ..QualityCell::default()
                },
                QualityCell {
                    vertices: vec![2, 0, 3],
                    ..QualityCell::default()
                },
            ],
        };

        let boundary = boundary_topology(&mesh);
        assert_eq!(boundary.edge_count, 0);
        assert!(boundary.loops.is_empty());
        assert_eq!(genus_zero_euler_expectation(&mesh, &boundary), Some(2));
        assert_eq!(euler_characteristic(&mesh), 2);
    }

    #[test]
    fn boundary_contract_rejects_non_spherical_closed_genus() {
        let vertex = |x: usize, y: usize| (y % 3) * 3 + (x % 3);
        let mesh = QualityMeshInput {
            vertices: (0..3)
                .flat_map(|y| (0..3).map(move |x| Point::new(x as f64, y as f64)))
                .collect(),
            cells: (0..3)
                .flat_map(|y| {
                    (0..3).map(move |x| QualityCell {
                        vertices: vec![
                            vertex(x, y),
                            vertex(x + 1, y),
                            vertex(x + 1, y + 1),
                            vertex(x, y + 1),
                        ],
                        ..QualityCell::default()
                    })
                })
                .collect(),
        };

        let boundary = boundary_topology(&mesh);
        assert_eq!(boundary.edge_count, 0);
        assert_eq!(euler_characteristic(&mesh), 0);
        assert_eq!(genus_zero_euler_expectation(&mesh, &boundary), Some(2));
        assert!(MeshTopologyValidator::new(&mesh)
            .validate_genus_zero_euler()
            .iter()
            .any(|issue| {
                issue.issue_type == TopologyIssueType::EulerCharacteristicMismatch
                    && issue.severity == Severity::Fail
            }));
    }

    #[test]
    fn boundary_contract_rejects_open_chain_and_vertex_junction() {
        let open = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(0.0, 1.0),
            ],
            cells: vec![QualityCell {
                vertices: vec![0, 1, 2, 99],
                ..QualityCell::default()
            }],
        };
        let open_boundary = boundary_topology(&open);
        assert_eq!(open_boundary.invalid_vertex_degrees, vec![(0, 1), (2, 1)]);
        assert_eq!(genus_zero_euler_expectation(&open, &open_boundary), None);
        assert!(MeshTopologyValidator::new(&open)
            .validate_boundary_loops()
            .iter()
            .all(|issue| issue.issue_type == TopologyIssueType::BoundaryVertexDegree));

        let junction = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(0.0, 1.0),
                Point::new(-1.0, 0.0),
                Point::new(0.0, -1.0),
            ],
            cells: vec![
                QualityCell {
                    vertices: vec![0, 1, 2],
                    ..QualityCell::default()
                },
                QualityCell {
                    vertices: vec![0, 3, 4],
                    ..QualityCell::default()
                },
            ],
        };
        let junction_boundary = boundary_topology(&junction);
        assert_eq!(junction_boundary.invalid_vertex_degrees, vec![(0, 4)]);
        assert_eq!(
            genus_zero_euler_expectation(&junction, &junction_boundary),
            None
        );
    }

    #[test]
    fn valid_mesh_has_no_issues() {
        let m = two_square_mesh();
        let v = MeshTopologyValidator::new(&m);
        assert!(v.validate_all().is_empty());
        assert_eq!(worst_severity(&v.validate_all()), None);
    }

    #[test]
    fn invalid_vertex_index_detected_as_fail() {
        let mut m = two_square_mesh();
        m.cells[0].vertices = vec![0, 1, 2, 99];
        let issues = MeshTopologyValidator::new(&m).validate_indices();
        assert!(issues
            .iter()
            .any(|i| i.issue_type == TopologyIssueType::InvalidVertexIndex
                && i.severity == Severity::Fail
                && i.vertex_id == Some(99)));
    }

    #[test]
    fn duplicate_edge_detected() {
        let m = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(0.5, 1.0),
                Point::new(0.5, -1.0),
                Point::new(0.5, 2.0),
            ],
            cells: vec![
                QualityCell {
                    vertices: vec![0, 1, 2],
                    refine_level: Some(0),
                    neighbors: vec![],
                },
                QualityCell {
                    vertices: vec![0, 1, 3],
                    refine_level: Some(0),
                    neighbors: vec![],
                },
                QualityCell {
                    vertices: vec![0, 1, 4],
                    refine_level: Some(0),
                    neighbors: vec![],
                },
            ],
        };
        let issues = MeshTopologyValidator::new(&m).validate_duplicate_edges();
        assert!(issues
            .iter()
            .any(|i| i.issue_type == TopologyIssueType::DuplicateEdge));
    }

    #[test]
    fn nonreciprocal_neighbor_detected() {
        let mut m = two_square_mesh();
        m.cells[1].neighbors = vec![];
        let issues = MeshTopologyValidator::new(&m).validate_neighbors();
        assert!(issues
            .iter()
            .any(|i| i.issue_type == TopologyIssueType::NonreciprocalNeighbor));
    }

    #[test]
    fn isolated_refined_cell_repaired_and_reported() {
        // cell 1 is refined (level 2) but its only neighbor (0) is coarser (level 0).
        let mut levels = vec![0u32, 2u32];
        let neighbors = vec![vec![1usize], vec![0usize]];
        let removed = remove_isolated_refined_cells(&mut levels, &neighbors);
        assert_eq!(removed, 1);
        assert_eq!(levels[1], 0);
    }

    #[test]
    fn level_jump_too_large_warns_and_enforced() {
        let mut m = two_square_mesh();
        m.cells[0].refine_level = Some(0);
        m.cells[1].refine_level = Some(3);
        let issues = MeshTopologyValidator::new(&m).validate_transition_continuity();
        assert!(issues.iter().any(
            |i| i.issue_type == TopologyIssueType::TransitionDiscontinuity
                && i.severity == Severity::Warn
        ));

        let mut levels = vec![0u32, 3u32];
        let neighbors = vec![vec![1usize], vec![0usize]];
        let changed = enforce_max_adjacent_level_jump(&mut levels, &neighbors, 1);
        assert!(changed >= 1);
        assert!(levels[0].abs_diff(levels[1]) <= 1);
    }

    #[test]
    fn repair_hook_emits_report() {
        let mut levels = vec![0u32, 3u32, 0u32];
        let neighbors = vec![vec![1usize], vec![0usize, 2usize], vec![1usize]];
        let issues = vec![TopologyIssue::new(
            TopologyIssueType::InvalidVertexIndex,
            Some(0),
            None,
            Some(99),
            "x",
            "y",
        )];
        let report = run_repair_hooks(&mut levels, &neighbors, &issues, 1);
        assert_eq!(report.actions.len(), 3);
        assert_eq!(report.unrepairable.len(), 1); // invalid index not level-repairable
        let json = report.to_json();
        assert!(json.contains("earthmesh_repair_report"));
        assert!(json.contains("enforce_max_adjacent_level_jump"));
        assert!(report.to_md().contains("Repair report"));
    }

    #[test]
    fn compact_edge_table_matches_manifold_boundary_nonmanifold_and_fan_cases() {
        let two = two_square_mesh();
        let table = CompactEdgeTable::build(&two);
        assert_eq!(table.len(), 7);
        let shared = table.get(1, 2).expect("shared edge");
        assert_eq!(shared.count(), 2);
        assert!(!shared.same_direction());
        let mut reversed = two.clone();
        reversed.cells[1].vertices.reverse();
        let rev_table = CompactEdgeTable::build(&reversed);
        assert!(rev_table.get(1, 2).expect("shared edge").same_direction());
        let boundary = boundary_topology_from_edges(&table);
        assert_eq!(boundary.edge_count, 6);
        assert_eq!(boundary.loops.len(), 1);
        assert_eq!(connected_component_count_from_edges(&two, &table), 1);

        let nonmanifold = QualityMeshInput {
            vertices: vec![
                Point::new(0.0, 0.0),
                Point::new(1.0, 0.0),
                Point::new(0.5, 1.0),
                Point::new(0.5, -1.0),
                Point::new(0.5, 2.0),
            ],
            cells: vec![
                QualityCell {
                    vertices: vec![0, 1, 2],
                    refine_level: Some(0),
                    neighbors: vec![],
                },
                QualityCell {
                    vertices: vec![0, 1, 3],
                    refine_level: Some(0),
                    neighbors: vec![],
                },
                QualityCell {
                    vertices: vec![0, 1, 4],
                    refine_level: Some(0),
                    neighbors: vec![],
                },
            ],
        };
        let nm_table = CompactEdgeTable::build(&nonmanifold);
        let tri_edge = nm_table.get(0, 1).expect("edge 0-1");
        assert_eq!(tri_edge.count(), 3);
        let mut buf = [0u32; 2];
        assert_eq!(nm_table.entry_cells(tri_edge, &mut buf), &[0u32, 1, 2]);
        assert!(MeshTopologyValidator::new(&nonmanifold)
            .validate_all()
            .iter()
            .any(|i| i.issue_type == TopologyIssueType::DuplicateEdge));
    }
}
