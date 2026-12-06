//! Plan ICON nested domains over a global triangle grid.
//!
//! A closed ICON grid cannot be refined in place: every local refinement adds
//! degree-5/degree-7 vertex pairs and ICON allows at most six edges per vertex
//! (guide 11.76). ICON's own answer is nesting: the global grid stays as it
//! is, and each finer region is a separate grid whose triangles are the
//! parent's triangles split 1->4. Every grid in the set is then a plain
//! bisection of its parent, so no vertex exceeds degree six.
//!
//! What ICON requires of a nest (read from the ICON source; guide 11.86):
//! - it is made of whole parent triangles, each split into exactly four;
//! - its lateral boundary rows are flagged at least `nudge_zone_width + 4`
//!   (12 by default) deep -- the ICON grid generator flags 14;
//! - sibling nests share no parent triangle.
//!
//! The planner only decides geometry and topology. Numbering, metrics and the
//! file format belong to the ICON writer.

use std::collections::{BTreeMap, VecDeque};

pub use earthmesh_mesh::{IconNestDomain, NestVertexOrigin};

/// A unit vector.
type P = [f64; 3];

#[derive(Clone, Copy, Debug)]
pub struct IconNestOptions {
    /// Boundary rows ICON indexes in a nest (`bdy_indexing_depth`); a child
    /// is never placed within this many rows of its parent's boundary.
    pub boundary_depth: u32,
    /// Rows of a nest's boundary zone -- lateral interpolation plus nudging --
    /// kept clear of the demand the nest serves.
    pub boundary_zone: u32,
    /// Most domains ICON accepts, the global one included (`max_dom`).
    pub max_domains: usize,
}

impl Default for IconNestOptions {
    fn default() -> Self {
        Self {
            boundary_depth: 14,
            boundary_zone: 12,
            max_domains: 10,
        }
    }
}

fn unit(a: P) -> P {
    let n = (a[0] * a[0] + a[1] * a[1] + a[2] * a[2]).sqrt();
    [a[0] / n, a[1] / n, a[2] / n]
}

fn dot(a: P, b: P) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

fn cross(a: P, b: P) -> P {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn point_in_spherical_triangle(points: &[P], tri: [usize; 3], p: P) -> bool {
    let [a, b, c] = tri.map(|i| points[i]);
    [(a, b, c), (b, c, a), (c, a, b)]
        .into_iter()
        .all(|(u, w, opp)| {
            let normal = cross(u, w);
            let norm = dot(normal, normal).sqrt();
            if norm <= 0.0 {
                return false;
            }
            let sign = if dot(normal, opp) >= 0.0 { 1.0 } else { -1.0 };
            dot(normal, p) * (sign / norm) >= -1.0e-11
        })
}

fn deepest_depth_covering_point(
    domains: &[IconNestDomain],
    children_of: &[Vec<Vec<(usize, usize)>>],
    d_idx: usize,
    tri_idx: usize,
    point: P,
) -> u32 {
    let children = &children_of[d_idx][tri_idx];
    if children.len() != 4 {
        return domains[d_idx].depth;
    }
    let mut best = None;
    for &(child_d, child_t) in children {
        let child_domain = &domains[child_d];
        if point_in_spherical_triangle(&child_domain.points, child_domain.triangles[child_t], point)
        {
            let depth = deepest_depth_covering_point(domains, children_of, child_d, child_t, point);
            best = Some(best.map_or(depth, |current: u32| current.max(depth)));
        }
    }
    if let Some(depth) = best {
        return depth;
    }
    if let Some(&(child_d, child_t)) = children.iter().max_by(|&&(da, ta), &&(db, tb)| {
        let ca = centroid(&domains[da].points, domains[da].triangles[ta]);
        let cb = centroid(&domains[db].points, domains[db].triangles[tb]);
        dot(ca, point)
            .partial_cmp(&dot(cb, point))
            .unwrap_or(std::cmp::Ordering::Equal)
    }) {
        return deepest_depth_covering_point(domains, children_of, child_d, child_t, point);
    }
    domains[d_idx].depth
}

fn centroid(points: &[P], t: [usize; 3]) -> P {
    let [a, b, c] = t.map(|i| points[i]);
    unit([a[0] + b[0] + c[0], a[1] + b[1] + c[1], a[2] + b[2] + c[2]])
}

/// The target level of a triangle: the deepest of its centroid and corners,
/// so a demand smaller than the triangle is not stepped over.
fn triangle_target(points: &[P], t: [usize; 3], target: &impl Fn(P) -> u32) -> u32 {
    t.iter()
        .map(|&i| target(points[i]))
        .chain(std::iter::once(target(centroid(points, t))))
        .max()
        .unwrap_or(0)
}

/// Triangles incident to each vertex.
fn vertex_triangles(point_count: usize, triangles: &[[usize; 3]]) -> Vec<Vec<usize>> {
    let mut incident = vec![Vec::new(); point_count];
    for (t, tri) in triangles.iter().enumerate() {
        for &v in tri {
            incident[v].push(t);
        }
    }
    incident
}

/// Add every triangle sharing a vertex with `region`, `rows` times, keeping
/// only triangles `allowed` admits.
fn dilate(
    region: &mut [bool],
    rows: u32,
    triangles: &[[usize; 3]],
    incident: &[Vec<usize>],
    allowed: &[bool],
) {
    for _ in 0..rows {
        let grown = region
            .iter()
            .enumerate()
            .filter(|(_, &inside)| inside)
            .flat_map(|(t, _)| {
                triangles[t]
                    .iter()
                    .flat_map(|&v| incident[v].iter().copied())
            })
            .filter(|&n| allowed[n] && !region[n])
            .collect::<Vec<_>>();
        if grown.is_empty() {
            return;
        }
        for t in grown {
            region[t] = true;
        }
    }
}

/// Components of the triangles in `region`, two triangles joined when they
/// share a vertex.
fn components(
    region: &[bool],
    triangles: &[[usize; 3]],
    incident: &[Vec<usize>],
) -> Vec<Vec<usize>> {
    let mut label = vec![usize::MAX; region.len()];
    let mut out = Vec::new();
    for seed in 0..region.len() {
        if !region[seed] || label[seed] != usize::MAX {
            continue;
        }
        let id = out.len();
        let mut members = vec![seed];
        label[seed] = id;
        let mut queue = VecDeque::from([seed]);
        while let Some(t) = queue.pop_front() {
            for &v in &triangles[t] {
                for &n in &incident[v] {
                    if region[n] && label[n] == usize::MAX {
                        label[n] = id;
                        members.push(n);
                        queue.push_back(n);
                    }
                }
            }
        }
        members.sort_unstable();
        out.push(members);
    }
    out
}

/// Fill holes: every part of the complement that is not the largest one is
/// enclosed by the region and joins it (restricted to `allowed`).
fn fill_holes(
    region: &mut [bool],
    triangles: &[[usize; 3]],
    incident: &[Vec<usize>],
    allowed: &[bool],
) {
    let outside = region.iter().map(|inside| !inside).collect::<Vec<_>>();
    let mut parts = components(&outside, triangles, incident);
    if parts.len() < 2 {
        return;
    }
    parts.sort_by_key(|part| std::cmp::Reverse(part.len()));
    for part in parts.into_iter().skip(1) {
        if part.iter().all(|&t| allowed[t]) {
            for t in part {
                region[t] = true;
            }
        }
    }
}

/// Close pinched vertices: where the region's triangles around a vertex fall
/// into more than one fan, the boundary would touch itself there. Take the
/// whole fan instead, so every boundary vertex has one run of triangles.
/// Return `Err(vertex)` if any vertex remains pinched on the region boundary
/// (typically because expanding its fan would enter `allowed == false`).
fn close_pinches(
    region: &mut [bool],
    triangles: &[[usize; 3]],
    incident: &[Vec<usize>],
    allowed: &[bool],
) -> Result<(), usize> {
    loop {
        let mut added = false;
        for (v, around) in incident.iter().enumerate() {
            let inside = around.iter().filter(|&&t| region[t]).count();
            if inside == 0 || inside == around.len() {
                continue;
            }
            if fan_runs(v, around, triangles, region) > 1 && around.iter().all(|&t| allowed[t]) {
                for &t in around {
                    region[t] = true;
                }
                added = true;
            }
        }
        if !added {
            for (v, around) in incident.iter().enumerate() {
                let inside = around.iter().filter(|&&t| region[t]).count();
                if inside > 0 && inside < around.len() && fan_runs(v, around, triangles, region) > 1
                {
                    return Err(v);
                }
            }
            return Ok(());
        }
    }
}

/// Runs of consecutive region triangles around `v`, walking its fan through
/// shared edges.
fn fan_runs(v: usize, around: &[usize], triangles: &[[usize; 3]], region: &[bool]) -> usize {
    // Two triangles of the fan are consecutive when they share an edge at v.
    let others = |t: usize| {
        let tri = triangles[t];
        let k = tri
            .iter()
            .position(|&x| x == v)
            .expect("incident triangle holds v");
        [tri[(k + 1) % 3], tri[(k + 2) % 3]]
    };
    let inside = around
        .iter()
        .copied()
        .filter(|&t| region[t])
        .collect::<Vec<_>>();
    let mut seen = vec![false; inside.len()];
    let mut runs = 0;
    for start in 0..inside.len() {
        if seen[start] {
            continue;
        }
        runs += 1;
        seen[start] = true;
        let mut stack = vec![start];
        while let Some(i) = stack.pop() {
            let [a, b] = others(inside[i]);
            for (j, &u) in inside.iter().enumerate() {
                if !seen[j] {
                    let [c, d] = others(u);
                    if a == c || a == d || b == c || b == d {
                        seen[j] = true;
                        stack.push(j);
                    }
                }
            }
        }
    }
    runs
}

/// Vertex rows from the lateral boundary (1 on it) and the cell rows they give.
fn boundary_rows(point_count: usize, triangles: &[[usize; 3]]) -> (Vec<u32>, Vec<u32>) {
    let mut edge_uses = BTreeMap::<(usize, usize), u32>::new();
    let mut neighbours = vec![Vec::new(); point_count];
    for tri in triangles {
        for k in 0..3 {
            let (a, b) = (tri[k], tri[(k + 1) % 3]);
            *edge_uses.entry((a.min(b), a.max(b))).or_default() += 1;
            neighbours[a].push(b);
        }
    }
    let mut row = vec![u32::MAX; point_count];
    let mut queue = VecDeque::new();
    for (&(a, b), &uses) in &edge_uses {
        if uses == 1 {
            for v in [a, b] {
                if row[v] == u32::MAX {
                    row[v] = 1;
                    queue.push_back(v);
                }
            }
        }
    }
    while let Some(v) = queue.pop_front() {
        for &n in &neighbours[v] {
            if row[n] == u32::MAX {
                row[n] = row[v] + 1;
                queue.push_back(n);
            }
        }
    }
    let cells = triangles
        .iter()
        .map(|tri| tri.iter().map(|&v| row[v]).min().unwrap_or(u32::MAX))
        .collect();
    (row, cells)
}

/// Split the parent triangles `members` of `parent` 1->4 into a nest.
fn bisect(parent: &IconNestDomain, members: &[usize], id: usize) -> IconNestDomain {
    let mut points = Vec::new();
    let mut origin = Vec::new();
    let mut kept = BTreeMap::<usize, usize>::new();
    let mut mids = BTreeMap::<(usize, usize), usize>::new();
    let mut triangles = Vec::with_capacity(members.len() * 4);
    let mut parent_triangle = Vec::with_capacity(members.len() * 4);
    for &t in members {
        let [a, b, c] = parent.triangles[t];
        let mut vertex = |v: usize, points: &mut Vec<P>, origin: &mut Vec<NestVertexOrigin>| {
            *kept.entry(v).or_insert_with(|| {
                points.push(parent.points[v]);
                origin.push(NestVertexOrigin::Parent(v));
                points.len() - 1
            })
        };
        let (a2, b2, c2) = (
            vertex(a, &mut points, &mut origin),
            vertex(b, &mut points, &mut origin),
            vertex(c, &mut points, &mut origin),
        );
        let mut mid =
            |u: usize, w: usize, points: &mut Vec<P>, origin: &mut Vec<NestVertexOrigin>| {
                let key = (u.min(w), u.max(w));
                *mids.entry(key).or_insert_with(|| {
                    let (p, q) = (parent.points[u], parent.points[w]);
                    points.push(unit([p[0] + q[0], p[1] + q[1], p[2] + q[2]]));
                    origin.push(NestVertexOrigin::Midpoint(key.0, key.1));
                    points.len() - 1
                })
            };
        let ab = mid(a, b, &mut points, &mut origin);
        let bc = mid(b, c, &mut points, &mut origin);
        let ca = mid(c, a, &mut points, &mut origin);
        for tri in [[a2, ab, ca], [ab, b2, bc], [ca, bc, c2], [ab, bc, ca]] {
            triangles.push(tri);
            parent_triangle.push(t);
        }
    }
    let (vertex_row, cell_row) = boundary_rows(points.len(), &triangles);
    IconNestDomain {
        id,
        parent: parent.id,
        depth: parent.depth + 1,
        points,
        triangles,
        parent_triangle,
        vertex_origin: origin,
        vertex_row,
        cell_row,
    }
}

/// Rows of margin, in the rows of the domain a level-`level` nest is cut
/// from, that keep the level's demand clear of the nest's boundary zone and
/// leave room for the deeper nests inside it.
fn margin_rows(level: u32, deepest: u32, options: &IconNestOptions) -> u32 {
    // Child rows the demand of this level must sit inside the nest.
    let child_rows = if level >= deepest {
        options.boundary_zone.max(options.boundary_depth)
    } else {
        options.boundary_depth + margin_rows(level + 1, deepest, options)
    };
    child_rows.div_ceil(2)
}

/// The first parent triangle whose local refinement demand (or partial child
/// split) is not served by its immediate child domain level.
///
/// Domain ids are 1-based and a parent is always emitted before its children,
/// so a chain of `parent_triangle` indexes maps every nest triangle back to
/// exactly one global root triangle (`domains[0]`, guide 11.86).
///
/// Checking each parent triangle at depth `d` against its 4 children at
/// depth `d + 1` ensures every locally demanded triangle reaches its target
/// depth without falsely requiring non-demanded sibling subtriangles inside a
/// coarse global triangle to refine as deeply.
/// Returns `(global_triangle, deepest_covered_level, demanded_level)`.
fn first_uncovered_demand(
    domains: &[IconNestDomain],
    target: impl Fn(P) -> u32,
) -> Option<(usize, u32, u32)> {
    let global = domains.first()?;
    let mut roots: Vec<Vec<usize>> = Vec::with_capacity(domains.len());
    roots.push((0..global.triangles.len()).collect());

    let mut children_of: Vec<Vec<Vec<(usize, usize)>>> = domains
        .iter()
        .map(|domain| vec![Vec::new(); domain.triangles.len()])
        .collect();

    for (child_d_idx, domain) in domains.iter().enumerate().skip(1) {
        let own = domain
            .parent
            .checked_sub(1)
            .and_then(|parent_index| {
                let parent_roots = roots.get(parent_index)?;
                let parent_children = children_of.get_mut(parent_index)?;
                Some(
                    domain
                        .parent_triangle
                        .iter()
                        .enumerate()
                        .filter_map(|(child_tri_idx, &triangle)| {
                            if let Some(children) = parent_children.get_mut(triangle) {
                                children.push((child_d_idx, child_tri_idx));
                            }
                            parent_roots.get(triangle).copied()
                        })
                        .collect::<Vec<_>>(),
                )
            })
            .unwrap_or_default();
        roots.push(own);
    }

    let mut order: Vec<usize> = (0..domains.len()).collect();
    order.sort_by_key(|&idx| (domains[idx].depth, idx));

    for d_idx in order {
        let domain = &domains[d_idx];
        for (tri_idx, &tri) in domain.triangles.iter().enumerate() {
            let children = children_of[d_idx][tri_idx].len();
            let sample_wants = [
                domain.points[tri[0]],
                domain.points[tri[1]],
                domain.points[tri[2]],
                centroid(&domain.points, tri),
            ]
            .map(|sample| (sample, target(sample)));
            let wanted = sample_wants
                .iter()
                .map(|&(_, level)| level)
                .max()
                .unwrap_or(0);
            if wanted > domain.depth && children != 4 {
                let root_tri = roots[d_idx][tri_idx];
                return Some((root_tri, domain.depth, wanted));
            }
            if children == 4 {
                for (sample, sample_wanted) in sample_wants {
                    if sample_wanted > domain.depth {
                        let reached = deepest_depth_covering_point(
                            domains,
                            &children_of,
                            d_idx,
                            tri_idx,
                            sample,
                        );
                        if reached < sample_wanted {
                            let root_tri = roots[d_idx][tri_idx];
                            return Some((root_tri, reached, sample_wanted));
                        }
                    }
                }
            }
            if children > 0 && children < 4 {
                let root_tri = roots[d_idx][tri_idx];
                let root_wanted =
                    triangle_target(&global.points, global.triangles[root_tri], &target);
                return Some((
                    root_tri,
                    domain.depth,
                    wanted.max(root_wanted).max(domain.depth + 1),
                ));
            }
        }
    }
    None
}

/// Plan the global domain plus nests serving `target` (a level per point).
///
/// Nest level `k` holds every triangle of its parent whose target is at
/// least `k`, widened by `margin_rows`, kept outside the parent's own
/// boundary indexing depth, with holes and pinched vertices closed. Each
/// vertex-connected part is its own sibling nest.
///
/// The plan is refused if any demanded triangle is not covered by a nest deep
/// enough for its target: a valid file that silently serves less than the
/// demand is the failure mode this postcondition exists to prevent.
pub fn plan_icon_nests(
    points: Vec<P>,
    triangles: Vec<[usize; 3]>,
    target: impl Fn(P) -> u32,
    options: &IconNestOptions,
) -> Result<Vec<IconNestDomain>, String> {
    let deepest = triangles
        .iter()
        .map(|&t| triangle_target(&points, t, &target))
        .max()
        .unwrap_or(0);
    let global = IconNestDomain {
        id: 1,
        parent: 0,
        depth: 0,
        vertex_origin: vec![NestVertexOrigin::Base; points.len()],
        vertex_row: vec![u32::MAX; points.len()],
        cell_row: vec![u32::MAX; triangles.len()],
        parent_triangle: Vec::new(),
        points,
        triangles,
    };
    let mut domains = vec![global];
    let mut frontier = vec![0usize];
    for level in 1..=deepest {
        let margin = margin_rows(level, deepest, options);
        let mut next = Vec::new();
        for &index in &frontier {
            let parent = &domains[index];
            let incident = vertex_triangles(parent.points.len(), &parent.triangles);
            // A nest is never cut within its parent's boundary indexing depth.
            let allowed = parent
                .cell_row
                .iter()
                .map(|&row| row > options.boundary_depth)
                .collect::<Vec<_>>();
            let mut region = parent
                .triangles
                .iter()
                .enumerate()
                .map(|(t, &tri)| {
                    allowed[t] && triangle_target(&parent.points, tri, &target) >= level
                })
                .collect::<Vec<_>>();
            if !region.iter().any(|&inside| inside) {
                continue;
            }
            dilate(&mut region, margin, &parent.triangles, &incident, &allowed);
            fill_holes(&mut region, &parent.triangles, &incident, &allowed);
            if let Err(vertex) = close_pinches(&mut region, &parent.triangles, &incident, &allowed)
            {
                return Err(format!(
                    "ICON nest at level {level} from domain {} leaves a pinched boundary at vertex \
                     {vertex} adjacent to its parent boundary indexing depth (boundary_depth {})",
                    parent.id, options.boundary_depth
                ));
            }
            for members in components(&region, &parent.triangles, &incident) {
                let id = domains.len() + next.len() + 1;
                next.push(bisect(&domains[index], &members, id));
            }
        }
        if next.is_empty() {
            break;
        }
        if domains.len() + next.len() > options.max_domains {
            return Err(format!(
                "ICON nesting needs {} domains by level {level}, more than ICON's {} (max_dom); \
                 merge nearby demands or lower the deepest level",
                domains.len() + next.len(),
                options.max_domains
            ));
        }
        frontier = (domains.len()..domains.len() + next.len()).collect();
        for nest in &next {
            let deepest_row = nest.cell_row.iter().copied().max().unwrap_or(0);
            if deepest_row < options.boundary_zone {
                return Err(format!(
                    "ICON nest {} (level {level}) is only {deepest_row} cell rows deep; ICON needs {} \
                     for its boundary zone -- its parent leaves too little interior around the demand",
                    nest.id, options.boundary_zone
                ));
            }
        }
        domains.extend(next);
    }
    if let Some((triangle, reached, wanted)) = first_uncovered_demand(&domains, &target) {
        return Err(format!(
            "ICON nesting leaves demanded triangles uncovered: global triangle {triangle} asks \
             level {wanted} but the planned nests only reach level {reached}; the demand lies \
             inside a parent boundary band (boundary_depth {}) or the margins are too small for \
             this geometry -- move or merge the demand, or lower the requested level",
            options.boundary_depth
        ));
    }
    Ok(domains)
}

#[cfg(test)]
mod tests;
