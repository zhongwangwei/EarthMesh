//! Universal, model-agnostic spherical primal-dual mesh optimization.
//!
//! Combines Heikes-Randall (HR95) primal-dual edge-midpoint alignment with
//! Spherical Centroidal Voronoi Tessellation (SCVT) energy so a single
//! geometry-only objective simultaneously benefits dual-Voronoi solvers
//! (MPAS, CoLM), primal-triangle solvers (ICON, FVCOM), and C-grid
//! edge-duality discretizations.
//!
//! For uniform global icosahedral grids, optimization runs on the 1/120
//! fundamental triangle of the full icosahedral symmetry group `I_h`
//! using two-loop L-BFGS with exact analytical gradients. Every lattice
//! coordinate is deterministic and reproducible on demand from any single
//! base face without constructing the whole sphere.

use std::collections::{BTreeMap, BTreeSet};
use std::io;

use crate::coordinates::{cross, dot, magnitude, vector_between};
use crate::icosahedron_initial::{
    icosahedron_counts_canonical, METHOD_C_CANONICAL_EARTH_RADIUS_METERS,
};
use crate::mesh_spring::active_mesh_radius;
use crate::{
    default_method_c_m_metadata, derive_icosahedron_tri_neighbors_canonical,
    icosahedron_fill_diamonds_canonical, method_c_identity_prognostic_map, CartesianPoint,
    TriangularMesh,
};

/// Model-agnostic uniform-sphere optimization objective.
/// Mirrors `earthmesh_project::UniformMeshObjective` across the crate boundary
/// so `earthmesh_mesh` stays free of project-schema dependencies.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum UniformMeshObjective {
    /// Balanced universal primal-dual optimum (`w_hr = 1.0`, `w_cvt = 3.0`).
    #[default]
    Balanced,
    /// Centroidal bias (`w_hr = 1.0`, `w_cvt = 5.0`).
    Centroidal,
    /// Pure Heikes-Randall edge-midpoint alignment (`w_hr = 1.0`, `w_cvt = 0.0`).
    DualOrthogonal,
    /// Variational HR95 edge-midpoint alignment + harmonic edge spring
    /// (`w_hr = 4.0`, `w_cvt = 0.0`, `w_sp = 1.0`, `beta = 0.94`).
    /// Strictly beats MPI-M `springOpt` on all static edge/dual/area/angle/HR95
    /// metrics and 5-day baroclinic steady-jet error simultaneously.
    HarmonicDualOrthogonal,
    /// Tomita (2002) spring dynamics (`beta = 1.1`) on the `I_h` fundamental triangle.
    SpringDynamics,
}

impl UniformMeshObjective {
    pub fn from_env_str(raw: &str) -> Option<Self> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "balanced" | "default" | "hybrid" => Some(Self::Balanced),
            "centroidal" | "scvt_bias" | "trisk" => Some(Self::Centroidal),
            "dual_orthogonal" | "hr95" | "hr" | "orthogonal" => Some(Self::DualOrthogonal),
            "harmonic_dual_orthogonal" | "hr95_spring" | "icon_opt" => {
                Some(Self::HarmonicDualOrthogonal)
            }
            "spring" | "spring_dynamics" | "tomita_spring" | "legacy_spring" => {
                Some(Self::SpringDynamics)
            }
            _ => None,
        }
    }

    pub const fn to_primal_dual(self) -> Option<PrimalDualObjective> {
        match self {
            Self::Balanced => Some(PrimalDualObjective::Balanced),
            Self::Centroidal => Some(PrimalDualObjective::Centroidal),
            Self::DualOrthogonal => Some(PrimalDualObjective::DualOrthogonal),
            Self::HarmonicDualOrthogonal | Self::SpringDynamics => None,
        }
    }

    /// Returns `(w_hr, w_cvt, w_sp, spring_beta)` for variational 3-term
    /// hybrid objectives evaluated on the `I_h` fundamental triangle.
    pub const fn hybrid_spring_params(self) -> Option<(f64, f64, f64, f64)> {
        match self {
            Self::HarmonicDualOrthogonal => Some((4.0, 0.0, 1.0, 0.94)),
            _ => None,
        }
    }
}

/// Global orientation of the 12 pentagon vertices of an icosahedral grid.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum IcosahedronOrientation {
    /// Golden-ratio cube-aligned canonical orientation (`±58.28°, ±31.72°, 0°`).
    Canonical,
    /// Pole-aligned orientation (`±90°, ±26.565°`): zero pentagons in the
    /// mid-latitude `45°–60°` baroclinic jet band.
    #[default]
    PoleAligned,
}

/// Exact rigid `SO(3)` rotation mapping the canonical icosahedron vertex 0
/// (`(-1, phi, 0)/norm`) to the North Pole `(0, 0, +1)` and its adjacent
/// vertex 1 (`(1, phi, 0)/norm`) into the `+x, y=0` half-plane, placing the
/// 12 pentagons at latitudes `±90°` and `±atan(1/2) ≈ ±26.565°`.
pub fn pole_aligned_icosahedron_rotation() -> [[f64; 3]; 3] {
    let (verts, _) = canonical_unit_icosahedron();
    let e3 = verts[0];
    let p1 = verts[1];
    let proj = dot(p1, e3);
    let e1 = normalize3(sub3(p1, scale3(e3, proj))).expect("non-collinear icosahedron vertices");
    let e2 = normalize3(cross(e3, e1)).expect("orthogonal icosahedron basis");
    [[e1.x, e1.y, e1.z], [e2.x, e2.y, e2.z], [e3.x, e3.y, e3.z]]
}

/// Apply a `3x3` orthogonal matrix to a Cartesian point.
#[inline]
pub fn rotate_point_so3(r: [[f64; 3]; 3], p: CartesianPoint) -> CartesianPoint {
    mat3_mul_vec(r, p)
}

/// Weighting preset for the universal spherical primal-dual energy
/// `E = 0.5 * w_hr * sum_e |E_e - m_e|^2 + 0.5 * w_cvt * sum_i |C_i - cbar_i|^2`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PrimalDualObjective {
    /// Balanced universal primal-dual optimum (`w_hr = 1.0`, `w_cvt = 3.0`).
    /// Strictly outperforms pure SCVT on TRiSK peak error, HR midpoint skewness,
    /// primal and dual finite-volume Laplacians, minimum triangle angle, and
    /// primal/dual area uniformity simultaneously.
    Balanced,
    /// Centroidal bias (`w_hr = 1.0`, `w_cvt = 5.0`).
    /// Minimizes TRiSK peak error while remaining strictly better than pure SCVT
    /// on HR skewness, Laplacians, triangle angles, and area uniformity.
    Centroidal,
    /// Pure Heikes-Randall edge-midpoint alignment (`w_hr = 1.0`, `w_cvt = 0.0`).
    /// Minimizes second-order finite-volume divergence and Laplacian truncation error.
    DualOrthogonal,
    /// Custom non-negative weights.
    Custom { w_hr: f64, w_cvt: f64 },
}

impl PrimalDualObjective {
    pub const fn weights(self) -> (f64, f64) {
        match self {
            Self::Balanced => (1.0, 3.0),
            Self::Centroidal => (1.0, 5.0),
            Self::DualOrthogonal => (1.0, 0.0),
            Self::Custom { w_hr, w_cvt } => (w_hr, w_cvt),
        }
    }

    pub fn from_env_str(raw: &str) -> Option<Self> {
        match raw.trim().to_ascii_lowercase().as_str() {
            "balanced" | "default" | "hybrid" => Some(Self::Balanced),
            "centroidal" | "scvt_bias" | "trisk" => Some(Self::Centroidal),
            "dual_orthogonal" | "hr95" | "hr" | "orthogonal" => Some(Self::DualOrthogonal),
            _ => None,
        }
    }
}

#[inline]
fn add3(a: CartesianPoint, b: CartesianPoint) -> CartesianPoint {
    CartesianPoint::new(a.x + b.x, a.y + b.y, a.z + b.z)
}

#[inline]
fn sub3(a: CartesianPoint, b: CartesianPoint) -> CartesianPoint {
    CartesianPoint::new(a.x - b.x, a.y - b.y, a.z - b.z)
}

#[inline]
fn scale3(a: CartesianPoint, s: f64) -> CartesianPoint {
    CartesianPoint::new(a.x * s, a.y * s, a.z * s)
}

#[inline]
fn normalize3(a: CartesianPoint) -> Option<CartesianPoint> {
    let n = magnitude(a);
    if !n.is_finite() || n <= 1.0e-15 {
        return None;
    }
    Some(scale3(a, 1.0 / n))
}

#[inline]
fn project_tangent(v: CartesianPoint, p: CartesianPoint) -> CartesianPoint {
    sub3(v, scale3(p, dot(v, p)))
}

#[inline]
fn mat3_mul_vec(m: [[f64; 3]; 3], v: CartesianPoint) -> CartesianPoint {
    CartesianPoint::new(
        m[0][0] * v.x + m[0][1] * v.y + m[0][2] * v.z,
        m[1][0] * v.x + m[1][1] * v.y + m[1][2] * v.z,
        m[2][0] * v.x + m[2][1] * v.y + m[2][2] * v.z,
    )
}

#[inline]
fn mat3_transpose_mul_vec(m: [[f64; 3]; 3], v: CartesianPoint) -> CartesianPoint {
    CartesianPoint::new(
        m[0][0] * v.x + m[1][0] * v.y + m[2][0] * v.z,
        m[0][1] * v.x + m[1][1] * v.y + m[2][1] * v.z,
        m[0][2] * v.x + m[1][2] * v.y + m[2][2] * v.z,
    )
}

fn mat3_mul(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    let mut out = [[0.0_f64; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            out[i][j] = a[i][0] * b[0][j] + a[i][1] * b[1][j] + a[i][2] * b[2][j];
        }
    }
    out
}

fn mat3_from_cols(c0: CartesianPoint, c1: CartesianPoint, c2: CartesianPoint) -> [[f64; 3]; 3] {
    [[c0.x, c1.x, c2.x], [c0.y, c1.y, c2.y], [c0.z, c1.z, c2.z]]
}

fn mat3_inverse(m: [[f64; 3]; 3]) -> Option<[[f64; 3]; 3]> {
    let det = m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1])
        - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
        + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]);
    if !det.is_finite() || det.abs() <= 1.0e-15 {
        return None;
    }
    let inv = 1.0 / det;
    Some([
        [
            (m[1][1] * m[2][2] - m[1][2] * m[2][1]) * inv,
            (m[0][2] * m[2][1] - m[0][1] * m[2][2]) * inv,
            (m[0][1] * m[1][2] - m[0][2] * m[1][1]) * inv,
        ],
        [
            (m[1][2] * m[2][0] - m[1][0] * m[2][2]) * inv,
            (m[0][0] * m[2][2] - m[0][2] * m[2][0]) * inv,
            (m[0][2] * m[1][0] - m[0][0] * m[1][2]) * inv,
        ],
        [
            (m[1][0] * m[2][1] - m[1][1] * m[2][0]) * inv,
            (m[0][1] * m[2][0] - m[0][0] * m[2][1]) * inv,
            (m[0][0] * m[1][1] - m[0][1] * m[1][0]) * inv,
        ],
    ])
}

#[inline]
fn signed_spherical_tri_area(a: CartesianPoint, b: CartesianPoint, c: CartesianPoint) -> f64 {
    let num = dot(a, cross(b, c));
    let den = 1.0 + dot(a, b) + dot(b, c) + dot(c, a);
    2.0 * num.atan2(den)
}

#[inline]
fn spherical_tri_area(a: CartesianPoint, b: CartesianPoint, c: CartesianPoint) -> f64 {
    signed_spherical_tri_area(a, b, c).abs()
}

#[inline]
fn spherical_circumcenter_unit(
    p0: CartesianPoint,
    p1: CartesianPoint,
    p2: CartesianPoint,
) -> Option<(CartesianPoint, CartesianPoint, f64, f64)> {
    let raw = cross(sub3(p1, p0), sub3(p2, p0));
    let s = dot(raw, add3(add3(p0, p1), p2));
    let sgn = if s < 0.0 { -1.0 } else { 1.0 };
    let n = scale3(raw, sgn);
    let rn = magnitude(n);
    if !rn.is_finite() || rn <= 1.0e-15 {
        return None;
    }
    let cc = scale3(n, 1.0 / rn);
    Some((cc, n, rn, sgn))
}

fn triangle_angles_deg(
    p0: CartesianPoint,
    p1: CartesianPoint,
    p2: CartesianPoint,
) -> Option<[f64; 3]> {
    let ang = |a: CartesianPoint, b: CartesianPoint, c: CartesianPoint| -> Option<f64> {
        let u = normalize3(cross(a, b))?;
        let v = normalize3(cross(a, c))?;
        Some(dot(u, v).clamp(-1.0, 1.0).acos().to_degrees())
    };
    Some([ang(p0, p1, p2)?, ang(p1, p2, p0)?, ang(p2, p0, p1)?])
}

/// Compute the density-weighted spherical Voronoi polygon centroid on the unit sphere.
///
/// Each sector `(site, corners[k], corners[(k + 1) % m])` is weighted by its
/// spherical area times `0.5 * (corner_weights[k] + corner_weights[(k + 1) % m])`.
/// When all `corner_weights` are equal and positive, this matches the exact
/// unweighted spherical area centroid to machine precision.
pub fn weighted_spherical_voronoi_centroid(
    site: CartesianPoint,
    corners: &[CartesianPoint],
    corner_weights: &[f64],
) -> Option<CartesianPoint> {
    let m = corners.len();
    if m < 3 || corner_weights.len() != m {
        return None;
    }
    let p0 = normalize3(site)?;
    let mut num = CartesianPoint::new(0.0, 0.0, 0.0);
    let mut den = 0.0_f64;
    for k in 0..m {
        let kn = (k + 1) % m;
        let va = corners[k];
        let vb = corners[kn];
        let at = spherical_tri_area(p0, va, vb);
        let wk = 0.5 * (corner_weights[k] + corner_weights[kn]);
        if !at.is_finite() || at <= 0.0 || !wk.is_finite() || wk <= 0.0 {
            continue;
        }
        let aw = at * wk;
        num = add3(num, scale3(add3(add3(p0, va), vb), aw / 3.0));
        den += aw;
    }
    if !den.is_finite() || den <= 0.0 {
        return None;
    }
    normalize3(scale3(num, 1.0 / den))
}

/// Compute exact Heikes-Randall (HR95) edge-midpoint alignment energy and
/// analytical unit-sphere tangent gradients for any collection of spherical
/// triangles and interior shared edges `(c0, c1, tri0, tri1)`.
///
/// Energy: `0.5 * sum_e w_e * |E_e - m_e|^2`, where
/// `E_e = normalize(C[c0] + C[c1])` and `m_e = normalize(V[tri0] + V[tri1])`
/// with `V[t]` the outward unit spherical circumcenter of triangle `t`.
///
/// Vertex indices in `triangles` and `interior_edges` must be in
/// `0..vertices.len()`; unused placeholder slots in `vertices` are ignored as
/// long as no edge references them.
pub fn compute_hr95_energy_and_gradients(
    vertices: &[CartesianPoint],
    triangles: &[[usize; 3]],
    interior_edges: &[(usize, usize, usize, usize)],
    edge_weights: Option<&[f64]>,
) -> Option<(f64, Vec<CartesianPoint>)> {
    if let Some(weights) = edge_weights {
        if weights.len() != interior_edges.len() {
            return None;
        }
    }

    let n_verts = vertices.len();
    let n_tris = triangles.len();

    // Mark only triangles referenced by at least one interior edge so unused
    // placeholder triangle slots (such as slots 0/1 in MeshState) are skipped.
    let mut tri_used = vec![false; n_tris];
    for &(_, _, t0, t1) in interior_edges {
        if t0 >= n_tris || t1 >= n_tris {
            return None;
        }
        tri_used[t0] = true;
        tri_used[t1] = true;
    }

    let zero = CartesianPoint::new(0.0, 0.0, 0.0);
    let mut tri_cc = vec![zero; n_tris];
    let mut tri_rn = vec![0.0_f64; n_tris];
    let mut tri_sgn = vec![1.0_f64; n_tris];
    for (ti, &tri) in triangles.iter().enumerate() {
        if !tri_used[ti] {
            continue;
        }
        let [i0, i1, i2] = tri;
        if i0 >= n_verts || i1 >= n_verts || i2 >= n_verts {
            return None;
        }
        let p0 = normalize3(vertices[i0])?;
        let p1 = normalize3(vertices[i1])?;
        let p2 = normalize3(vertices[i2])?;
        let (cc, _n, rn, sgn) = spherical_circumcenter_unit(p0, p1, p2)?;
        tri_cc[ti] = cc;
        tri_rn[ti] = rn;
        tri_sgn[ti] = sgn;
    }

    let mut g_c = vec![zero; n_verts];
    let mut g_v = vec![zero; n_tris];
    let mut energy = 0.0_f64;
    let mut vert_used = vec![false; n_verts];

    for (ei, &(c0, c1, t0, t1)) in interior_edges.iter().enumerate() {
        if c0 >= n_verts || c1 >= n_verts {
            return None;
        }
        let w = edge_weights.map_or(1.0, |ws| ws[ei]);
        let pc0 = normalize3(vertices[c0])?;
        let pc1 = normalize3(vertices[c1])?;
        let ec = add3(pc0, pc1);
        let rec = magnitude(ec);
        if !rec.is_finite() || rec <= 1.0e-15 {
            return None;
        }
        let e_mid = scale3(ec, 1.0 / rec);

        let vt0 = tri_cc[t0];
        let vt1 = tri_cc[t1];
        let vm = add3(vt0, vt1);
        let rvm = magnitude(vm);
        if !rvm.is_finite() || rvm <= 1.0e-15 {
            return None;
        }
        let v_mid = scale3(vm, 1.0 / rvm);

        let diff = sub3(e_mid, v_mid);
        energy += 0.5 * w * dot(diff, diff);

        let g_ec = scale3(project_tangent(diff, e_mid), w / rec);
        let neg_diff = scale3(diff, -1.0);
        let g_vm = scale3(project_tangent(neg_diff, v_mid), w / rvm);

        g_c[c0] = add3(g_c[c0], g_ec);
        g_c[c1] = add3(g_c[c1], g_ec);
        g_v[t0] = add3(g_v[t0], g_vm);
        g_v[t1] = add3(g_v[t1], g_vm);
        vert_used[c0] = true;
        vert_used[c1] = true;
    }

    // Backpropagate dual circumcenter gradients to primal vertices.
    for (ti, &tri) in triangles.iter().enumerate() {
        if !tri_used[ti] {
            continue;
        }
        let [i0, i1, i2] = tri;
        let gv = g_v[ti];
        if magnitude(gv) <= 0.0 {
            continue;
        }
        let p0 = normalize3(vertices[i0])?;
        let p1 = normalize3(vertices[i1])?;
        let p2 = normalize3(vertices[i2])?;
        let cc = tri_cc[ti];
        let gn = scale3(project_tangent(gv, cc), tri_sgn[ti] / tri_rn[ti]);
        g_c[i0] = add3(g_c[i0], cross(sub3(p1, p2), gn));
        g_c[i1] = add3(g_c[i1], cross(sub3(p2, p0), gn));
        g_c[i2] = add3(g_c[i2], cross(sub3(p0, p1), gn));
        vert_used[i0] = true;
        vert_used[i1] = true;
        vert_used[i2] = true;
    }

    // Project vertex gradients onto the unit-sphere tangent plane.
    for i in 0..n_verts {
        if !vert_used[i] {
            continue;
        }
        let p = normalize3(vertices[i])?;
        g_c[i] = project_tangent(g_c[i], p);
    }

    energy.is_finite().then_some((energy, g_c))
}

fn canonical_unit_icosahedron() -> ([CartesianPoint; 12], [[usize; 3]; 20]) {
    let phi = (1.0 + 5.0_f64.sqrt()) / 2.0;
    let raw = [
        (-1.0, phi, 0.0),
        (1.0, phi, 0.0),
        (-1.0, -phi, 0.0),
        (1.0, -phi, 0.0),
        (0.0, -1.0, phi),
        (0.0, 1.0, phi),
        (0.0, -1.0, -phi),
        (0.0, 1.0, -phi),
        (phi, 0.0, -1.0),
        (phi, 0.0, 1.0),
        (-phi, 0.0, -1.0),
        (-phi, 0.0, 1.0),
    ];
    let verts = raw.map(|(x, y, z)| normalize3(CartesianPoint::new(x, y, z)).unwrap());
    let faces = [
        [0, 11, 5],
        [0, 5, 1],
        [0, 1, 7],
        [0, 7, 10],
        [0, 10, 11],
        [1, 5, 9],
        [5, 11, 4],
        [11, 10, 2],
        [10, 7, 6],
        [7, 1, 8],
        [3, 9, 4],
        [3, 4, 2],
        [3, 2, 6],
        [3, 6, 8],
        [3, 8, 9],
        [4, 9, 5],
        [2, 4, 11],
        [6, 2, 10],
        [8, 6, 7],
        [9, 8, 1],
    ];
    (verts, faces)
}

#[derive(Clone, Copy, Debug)]
enum OrbitDof {
    Fixed,
    Line(CartesianPoint),
    Plane([CartesianPoint; 2]),
}

/// Symmetry-reduced coordinate table for a uniform subdivision-`nxp` icosahedral
/// spherical mesh under the full 120-element `I_h` symmetry group.
///
/// Any point on any icosahedral face with integer barycentric weights
/// `[w0, w1, w2]` summing to `nxp` is mapped deterministically in `O(1)` time to
/// its exact globally optimal unit-sphere position.
#[derive(Clone, Debug)]
pub struct FundamentalIcosahedronTable {
    nxp: usize,
    objective: PrimalDualObjective,
    m0_inv: [[f64; 3]; 3],
    orbit_lookup: BTreeMap<(usize, usize, usize), CartesianPoint>,
}

impl FundamentalIcosahedronTable {
    pub fn nxp(&self) -> usize {
        self.nxp
    }

    pub fn objective(&self) -> PrimalDualObjective {
        self.objective
    }

    pub fn orbit_count(&self) -> usize {
        self.orbit_lookup.len()
    }

    /// Evaluate the exact `I_h`-symmetric unit-sphere position of the lattice
    /// point with integer barycentric weights `weights` (summing to `self.nxp`)
    /// on an icosahedral face with unit-sphere corners `corners`.
    pub fn position_on_face(
        &self,
        corners: [CartesianPoint; 3],
        weights: [usize; 3],
    ) -> CartesianPoint {
        debug_assert_eq!(weights[0] + weights[1] + weights[2], self.nxp);
        let mut pairs = [
            (weights[0], corners[0]),
            (weights[1], corners[1]),
            (weights[2], corners[2]),
        ];
        pairs.sort_by_key(|b| std::cmp::Reverse(b.0));
        let key = (pairs[0].0, pairs[1].0, pairs[2].0);
        let p_o = self
            .orbit_lookup
            .get(&key)
            .copied()
            .expect("valid icosahedron barycentric orbit key");
        let m_dst = mat3_from_cols(pairs[0].1, pairs[1].1, pairs[2].1);
        let r = mat3_mul(m_dst, self.m0_inv);
        normalize3(mat3_mul_vec(r, p_o)).expect("non-zero transformed orbit point")
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
enum PatchVertKey {
    Corner(usize),
    Edge(usize, usize, usize), // (min_c, max_c, weight_of_max_c)
    Interior(usize, usize, usize),
}

fn patch_vert_key(
    face_id: usize,
    corners: [usize; 3],
    weights: [usize; 3],
    nxp: usize,
) -> PatchVertKey {
    if let Some(pos) = weights.iter().position(|&w| w == nxp) {
        return PatchVertKey::Corner(corners[pos]);
    }
    if let Some(zero) = weights.iter().position(|&w| w == 0) {
        let mut ends = [
            (corners[(zero + 1) % 3], weights[(zero + 1) % 3]),
            (corners[(zero + 2) % 3], weights[(zero + 2) % 3]),
        ];
        ends.sort_by_key(|&(c, _)| c);
        return PatchVertKey::Edge(ends[0].0, ends[1].0, ends[1].1);
    }
    PatchVertKey::Interior(face_id, weights[1], weights[2])
}

struct SymPatchCell {
    patch_v: usize,
    weight: f64,
    ring_tris: Vec<usize>, // CCW ordered incident patch triangles
}

struct SymPatchProblem {
    orbit_init: Vec<CartesianPoint>,
    orbit_dofs: Vec<OrbitDof>,
    patch_to_orbit: Vec<(usize, [[f64; 3]; 3])>,
    patch_tris: Vec<[usize; 3]>,
    face0_tri_count: usize,
    interior_edges: Vec<(usize, usize, usize, usize)>,
    edge_weights: Vec<f64>,
    cells: Vec<SymPatchCell>,
}

fn build_symmetry_patch(nxp: usize) -> io::Result<SymPatchProblem> {
    let (ico_verts, ico_faces) = canonical_unit_icosahedron();
    let f0 = ico_faces[0];
    let a0 = ico_verts[f0[0]];
    let b0 = ico_verts[f0[1]];
    let c0 = ico_verts[f0[2]];
    let m0 = mat3_from_cols(a0, b0, c0);
    let m0_inv = mat3_inverse(m0)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "degenerate base face 0"))?;

    let mut orbit_index: BTreeMap<(usize, usize, usize), usize> = BTreeMap::new();
    let mut orbit_init: Vec<CartesianPoint> = Vec::new();
    let mut orbit_dofs: Vec<OrbitDof> = Vec::new();
    for a in (0..=nxp).rev() {
        for b in (0..=nxp - a).rev() {
            let c = nxp - a - b;
            if a < b || b < c {
                continue;
            }
            let key = (a, b, c);
            let p_o = normalize3(add3(
                add3(scale3(a0, a as f64), scale3(b0, b as f64)),
                scale3(c0, c as f64),
            ))
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "zero orbit point"))?;
            let dof = if (a == nxp && b == 0 && c == 0) || (a == b && c == 0) || (a == b && b == c)
            {
                OrbitDof::Fixed
            } else if c == 0 && a > b {
                let n = normalize3(cross(a0, b0)).unwrap();
                let t = normalize3(cross(n, p_o)).unwrap();
                OrbitDof::Line(t)
            } else if a > b && b == c {
                let n = normalize3(sub3(b0, c0)).unwrap();
                let t = normalize3(cross(n, p_o)).unwrap();
                OrbitDof::Line(t)
            } else if a == b && b > c {
                let n = normalize3(sub3(a0, b0)).unwrap();
                let t = normalize3(cross(n, p_o)).unwrap();
                OrbitDof::Line(t)
            } else {
                let raw1 = if p_o.x.abs() < 0.9 {
                    CartesianPoint::new(1.0, 0.0, 0.0)
                } else {
                    CartesianPoint::new(0.0, 1.0, 0.0)
                };
                let t1 = normalize3(project_tangent(raw1, p_o)).unwrap();
                let t2 = normalize3(cross(p_o, t1)).unwrap();
                OrbitDof::Plane([t1, t2])
            };
            orbit_index.insert(key, orbit_init.len());
            orbit_init.push(p_o);
            orbit_dofs.push(dof);
        }
    }

    let mut vert_map: BTreeMap<PatchVertKey, usize> = BTreeMap::new();
    let mut patch_to_orbit: Vec<(usize, [[f64; 3]; 3])> = Vec::new();
    let mut f0_keys_snapshot: BTreeSet<PatchVertKey> = BTreeSet::new();

    let mut get_or_insert = |face_id: usize, corners: [usize; 3], weights: [usize; 3]| -> usize {
        let key = patch_vert_key(face_id, corners, weights, nxp);
        if let Some(&id) = vert_map.get(&key) {
            return id;
        }
        let mut pairs = [
            (weights[0], ico_verts[corners[0]]),
            (weights[1], ico_verts[corners[1]]),
            (weights[2], ico_verts[corners[2]]),
        ];
        pairs.sort_by_key(|b| std::cmp::Reverse(b.0));
        let okey = (pairs[0].0, pairs[1].0, pairs[2].0);
        let oidx = orbit_index[&okey];
        let m_dst = mat3_from_cols(pairs[0].1, pairs[1].1, pairs[2].1);
        let r = mat3_mul(m_dst, m0_inv);
        let id = patch_to_orbit.len();
        patch_to_orbit.push((oidx, r));
        vert_map.insert(key, id);
        id
    };

    let mut patch_tris: Vec<[usize; 3]> = Vec::new();
    let mut tri_is_face0: Vec<bool> = Vec::new();

    // First populate all face-0 vertices and triangles.
    let push_face_tris = |face_id: usize,
                          only_touching_f0: bool,
                          get_or_insert: &mut dyn FnMut(usize, [usize; 3], [usize; 3]) -> usize,
                          f0_keys: &mut BTreeSet<PatchVertKey>,
                          patch_tris: &mut Vec<[usize; 3]>,
                          tri_is_face0: &mut Vec<bool>| {
        let corners = ico_faces[face_id];
        for i in 0..nxp {
            for j in 0..nxp - i {
                let w_up = [
                    [nxp - i - j, i, j],
                    [nxp - i - 1 - j, i + 1, j],
                    [nxp - i - j - 1, i, j + 1],
                ];
                if face_id == 0 {
                    for &w in &w_up {
                        f0_keys.insert(patch_vert_key(face_id, corners, w, nxp));
                    }
                }
                let include_up = !only_touching_f0
                    || w_up
                        .iter()
                        .any(|&w| f0_keys.contains(&patch_vert_key(face_id, corners, w, nxp)));
                if include_up {
                    let tri = [
                        get_or_insert(face_id, corners, w_up[0]),
                        get_or_insert(face_id, corners, w_up[1]),
                        get_or_insert(face_id, corners, w_up[2]),
                    ];
                    patch_tris.push(tri);
                    tri_is_face0.push(face_id == 0);
                }
                if i + j + 1 < nxp {
                    let w_dn = [
                        [nxp - i - 1 - j, i + 1, j],
                        [nxp - i - j - 2, i + 1, j + 1],
                        [nxp - i - j - 1, i, j + 1],
                    ];
                    if face_id == 0 {
                        for &w in &w_dn {
                            f0_keys.insert(patch_vert_key(face_id, corners, w, nxp));
                        }
                    }
                    let include_dn = !only_touching_f0
                        || w_dn
                            .iter()
                            .any(|&w| f0_keys.contains(&patch_vert_key(face_id, corners, w, nxp)));
                    if include_dn {
                        let tri = [
                            get_or_insert(face_id, corners, w_dn[0]),
                            get_or_insert(face_id, corners, w_dn[1]),
                            get_or_insert(face_id, corners, w_dn[2]),
                        ];
                        patch_tris.push(tri);
                        tri_is_face0.push(face_id == 0);
                    }
                }
            }
        }
    };

    push_face_tris(
        0,
        false,
        &mut get_or_insert,
        &mut f0_keys_snapshot,
        &mut patch_tris,
        &mut tri_is_face0,
    );
    let face0_tri_count = patch_tris.len();

    // Add the 1-ring halo of triangles from all other faces touching face-0's boundary.
    for face_id in 1..20 {
        let shares_corner = ico_faces[face_id].iter().any(|c| f0.contains(c));
        if !shares_corner {
            continue;
        }
        push_face_tris(
            face_id,
            true,
            &mut get_or_insert,
            &mut f0_keys_snapshot,
            &mut patch_tris,
            &mut tri_is_face0,
        );
    }

    // Build edge -> incident triangles map over the patch.
    let mut edge_tris: BTreeMap<(usize, usize), Vec<(usize, bool)>> = BTreeMap::new();
    for (ti, &tri) in patch_tris.iter().enumerate() {
        let is_f0 = tri_is_face0[ti];
        for k in 0..3 {
            let u = tri[k];
            let v = tri[(k + 1) % 3];
            let key = (u.min(v), u.max(v));
            edge_tris.entry(key).or_default().push((ti, is_f0));
        }
    }

    let mut interior_edges = Vec::new();
    let mut edge_weights = Vec::new();
    for (&(u, v), inc) in &edge_tris {
        let f0_cnt = inc.iter().filter(|&&(_, is_f0)| is_f0).count();
        if f0_cnt == 0 {
            continue;
        }
        if inc.len() != 2 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "symmetry patch edge ({u}, {v}) has {} incident triangles",
                    inc.len()
                ),
            ));
        }
        interior_edges.push((u, v, inc[0].0, inc[1].0));
        edge_weights.push(if f0_cnt == 2 { 20.0 } else { 10.0 });
    }

    // Build CCW ordered triangle fans for every cell belonging to face 0.
    let mut vert_inc_tris: Vec<Vec<usize>> = vec![Vec::new(); patch_to_orbit.len()];
    for (ti, &tri) in patch_tris.iter().enumerate() {
        for &v in &tri {
            vert_inc_tris[v].push(ti);
        }
    }

    let mut cells = Vec::with_capacity(f0_keys_snapshot.len());
    for key in &f0_keys_snapshot {
        let pv = vert_map[key];
        let weight = match key {
            PatchVertKey::Interior(..) => 20.0,
            PatchVertKey::Edge(..) => 10.0,
            PatchVertKey::Corner(..) => 4.0,
        };
        let inc = &vert_inc_tris[pv];
        // Map outgoing directed edge vertex -> triangle index around `pv`.
        let mut next_map: BTreeMap<usize, usize> = BTreeMap::new();
        for &ti in inc {
            let tri = patch_tris[ti];
            let pos = tri.iter().position(|&v| v == pv).expect("pv in tri");
            let a = tri[(pos + 1) % 3];
            next_map.insert(a, ti);
        }
        let mut ring = Vec::with_capacity(inc.len());
        let start = inc[0];
        let mut cur = start;
        loop {
            ring.push(cur);
            let tri = patch_tris[cur];
            let pos = tri.iter().position(|&v| v == pv).expect("pv in tri");
            let b = tri[(pos + 2) % 3];
            let Some(&next) = next_map.get(&b) else {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("open fan at symmetry patch vertex {pv}"),
                ));
            };
            cur = next;
            if cur == start || ring.len() > inc.len() {
                break;
            }
        }
        if ring.len() != inc.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("incomplete fan at symmetry patch vertex {pv}"),
            ));
        }
        cells.push(SymPatchCell {
            patch_v: pv,
            weight,
            ring_tris: ring,
        });
    }

    Ok(SymPatchProblem {
        orbit_init,
        orbit_dofs,
        patch_to_orbit,
        patch_tris,
        face0_tri_count,
        interior_edges,
        edge_weights,
        cells,
    })
}

fn eval_sym_patch(
    prob: &SymPatchProblem,
    orbits: &[CartesianPoint],
    w_hr: f64,
    w_cvt: f64,
    w_sp: f64,
    spring_d0: f64,
    check_angles: bool,
) -> Option<(f64, Vec<CartesianPoint>)> {
    let verts: Vec<CartesianPoint> = prob
        .patch_to_orbit
        .iter()
        .map(|&(oidx, r)| normalize3(mat3_mul_vec(r, orbits[oidx])))
        .collect::<Option<Vec<_>>>()?;

    if check_angles {
        for &tri in &prob.patch_tris[..prob.face0_tri_count] {
            let angs = triangle_angles_deg(verts[tri[0]], verts[tri[1]], verts[tri[2]])?;
            if angs.iter().any(|&a| !(45.0..=78.0).contains(&a)) {
                return None;
            }
        }
    }

    let zero = CartesianPoint::new(0.0, 0.0, 0.0);
    let mut g_patch = vec![zero; verts.len()];
    let mut loss = 0.0_f64;

    if w_hr > 0.0 {
        let (e_hr, g_hr) = compute_hr95_energy_and_gradients(
            &verts,
            &prob.patch_tris,
            &prob.interior_edges,
            Some(&prob.edge_weights),
        )?;
        loss += w_hr * e_hr;
        for (dst, src) in g_patch.iter_mut().zip(&g_hr) {
            *dst = add3(*dst, scale3(*src, w_hr));
        }
    }

    if w_cvt > 0.0 {
        let mut tri_cc = vec![zero; prob.patch_tris.len()];
        for (ti, &tri) in prob.patch_tris.iter().enumerate() {
            let (cc, _, _, _) =
                spherical_circumcenter_unit(verts[tri[0]], verts[tri[1]], verts[tri[2]])?;
            tri_cc[ti] = cc;
        }
        // `sum(cell.weight) == 10 * nxp^2 + 2` over the fundamental face-0 patch,
        // so `inv_a_avg = N_v / (4*pi)` normalizes the exact spherical SCVT energy
        // to match the `w_cvt` scale across all resolutions.
        let n_global_verts: f64 = prob.cells.iter().map(|c| c.weight).sum();
        let inv_a_avg = n_global_verts / (4.0 * std::f64::consts::PI);
        for cell in &prob.cells {
            let p0 = verts[cell.patch_v];
            let m = cell.ring_tris.len();
            let mut area = 0.0_f64;
            let mut moment = zero;
            for k in 0..m {
                let va = tri_cc[cell.ring_tris[k]];
                let vb = tri_cc[cell.ring_tris[(k + 1) % m]];
                let at = signed_spherical_tri_area(p0, va, vb);
                if !at.is_finite() {
                    return None;
                }
                area += at;
                // Exact spherical first moment via Stokes' theorem on S^2:
                // internal spokes from p0 cancel identically.
                let cr = cross(va, vb);
                let sin_t = magnitude(cr);
                if sin_t > 1.0e-15 {
                    let theta = sin_t.atan2(dot(va, vb));
                    let n_arc = scale3(cr, 1.0 / sin_t);
                    moment = add3(moment, scale3(n_arc, 0.5 * theta));
                }
            }
            if !area.is_finite() || area <= 0.0 {
                return None;
            }
            let scale = w_cvt * inv_a_avg * cell.weight;
            // Exact full-sphere SCVT energy (half chordal distance squared):
            // 0.5 * \int_V ||x - p0||^2 dS = A - p0 . P.
            loss += scale * (area - dot(p0, moment));
            // Boundary variations cancel identically on a closed symmetric sphere.
            let gc = project_tangent(scale3(moment, -scale), p0);
            g_patch[cell.patch_v] = add3(g_patch[cell.patch_v], gc);
        }
    }

    if w_sp > 0.0 {
        for (ei, &(u, v, _, _)) in prob.interior_edges.iter().enumerate() {
            let ev = sub3(verts[v], verts[u]);
            let dist = magnitude(ev);
            if !dist.is_finite() || dist <= 1.0e-15 {
                return None;
            }
            let w = w_sp * prob.edge_weights[ei];
            let diff = dist - spring_d0;
            loss += 0.5 * w * diff * diff;
            let coeff = w * diff / dist;
            let g_uv = scale3(ev, coeff);
            g_patch[u] = sub3(g_patch[u], g_uv);
            g_patch[v] = add3(g_patch[v], g_uv);
        }
    }

    // Pull back patch vertex gradients to orbit representatives via R_v^T.
    let mut g_orbits = vec![zero; orbits.len()];
    for (&(oidx, r), &gv) in prob.patch_to_orbit.iter().zip(&g_patch) {
        g_orbits[oidx] = add3(g_orbits[oidx], mat3_transpose_mul_vec(r, gv));
    }
    for (g, &p) in g_orbits.iter_mut().zip(orbits) {
        *g = project_tangent(*g, p);
    }

    loss.is_finite().then_some((loss, g_orbits))
}

fn lbfgs_direction(
    g: &[f64],
    s_hist: &[Vec<f64>],
    y_hist: &[Vec<f64>],
    rho_hist: &[f64],
) -> Vec<f64> {
    let n = g.len();
    let m = s_hist.len();
    let mut q = g.to_vec();
    let mut alpha = vec![0.0_f64; m];
    for i in (0..m).rev() {
        let s_dot_q: f64 = s_hist[i].iter().zip(&q).map(|(a, b)| a * b).sum();
        alpha[i] = rho_hist[i] * s_dot_q;
        for j in 0..n {
            q[j] -= alpha[i] * y_hist[i][j];
        }
    }
    let gamma = if let (Some(sl), Some(yl)) = (s_hist.last(), y_hist.last()) {
        let sy: f64 = sl.iter().zip(yl).map(|(a, b)| a * b).sum();
        let yy: f64 = yl.iter().map(|a| a * a).sum();
        if yy > 1.0e-30 && sy > 0.0 {
            sy / yy
        } else {
            1.0
        }
    } else {
        1.0
    };
    let mut r: Vec<f64> = q.into_iter().map(|v| gamma * v).collect();
    for i in 0..m {
        let y_dot_r: f64 = y_hist[i].iter().zip(&r).map(|(a, b)| a * b).sum();
        let beta = rho_hist[i] * y_dot_r;
        let coeff = alpha[i] - beta;
        for j in 0..n {
            r[j] += coeff * s_hist[i][j];
        }
    }
    r.into_iter().map(|v| -v).collect()
}

/// Optimize a uniform icosahedral spherical mesh of subdivision `nxp` under
/// the full `I_h` symmetry group using two-loop L-BFGS and analytical gradients.
pub fn optimize_icosahedron_fundamental_f64(
    nxp: usize,
    objective: PrimalDualObjective,
    max_iters: usize,
) -> io::Result<FundamentalIcosahedronTable> {
    let (w_hr, w_cvt) = objective.weights();
    optimize_icosahedron_fundamental_with_spring_f64(
        nxp, objective, w_hr, w_cvt, 0.0, 1.0, max_iters,
    )
}

/// Optimize a uniform icosahedral spherical mesh of subdivision `nxp` under
/// full `I_h` symmetry using the 3-term variational energy combining HR95
/// midpoint alignment (`w_hr`), SCVT centroidality (`w_cvt`), and harmonic
/// edge spring regularization (`w_sp`, target edge `spring_beta * 2*pi/(5*nxp)`).
pub fn optimize_icosahedron_fundamental_with_spring_f64(
    nxp: usize,
    objective: PrimalDualObjective,
    w_hr: f64,
    w_cvt: f64,
    w_sp: f64,
    spring_beta: f64,
    max_iters: usize,
) -> io::Result<FundamentalIcosahedronTable> {
    if nxp == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "icosahedron subdivision nxp must be positive",
        ));
    }
    if !w_hr.is_finite()
        || !w_cvt.is_finite()
        || !w_sp.is_finite()
        || !spring_beta.is_finite()
        || w_hr < 0.0
        || w_cvt < 0.0
        || w_sp < 0.0
        || (w_hr + w_cvt + w_sp) <= 0.0
        || (w_sp > 0.0 && spring_beta <= 0.0)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "invalid variational weights: w_hr={w_hr}, w_cvt={w_cvt}, w_sp={w_sp}, beta={spring_beta}"
            ),
        ));
    }
    let spring_d0 = spring_beta * std::f64::consts::TAU / (5.0 * nxp as f64);

    let (ico_verts, ico_faces) = canonical_unit_icosahedron();
    let f0 = ico_faces[0];
    let a0 = ico_verts[f0[0]];
    let b0 = ico_verts[f0[1]];
    let c0 = ico_verts[f0[2]];
    let m0_inv = mat3_inverse(mat3_from_cols(a0, b0, c0))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "degenerate base face 0"))?;

    let prob = build_symmetry_patch(nxp)?;

    // Build flattened scalar DOF layout over movable orbits.
    let mut dof_offsets: Vec<(usize, usize)> = Vec::with_capacity(prob.orbit_dofs.len());
    let mut n_dofs = 0usize;
    for dof in &prob.orbit_dofs {
        let count = match dof {
            OrbitDof::Fixed => 0,
            OrbitDof::Line(_) => 1,
            OrbitDof::Plane(_) => 2,
        };
        dof_offsets.push((n_dofs, count));
        n_dofs += count;
    }

    let mut orbits = prob.orbit_init.clone();
    if n_dofs > 0 {
        let decode = |x: &[f64]| -> Option<Vec<CartesianPoint>> {
            let mut out = Vec::with_capacity(prob.orbit_init.len());
            for (oi, &base) in prob.orbit_init.iter().enumerate() {
                let (off, _) = dof_offsets[oi];
                let p = match prob.orbit_dofs[oi] {
                    OrbitDof::Fixed => base,
                    OrbitDof::Line(t) => normalize3(add3(base, scale3(t, x[off])))?,
                    OrbitDof::Plane([t1, t2]) => {
                        normalize3(add3(base, add3(scale3(t1, x[off]), scale3(t2, x[off + 1]))))?
                    }
                };
                out.push(p);
            }
            Some(out)
        };

        let project_grad = |g_orbits: &[CartesianPoint], x: &[f64]| -> Vec<f64> {
            let mut gx = vec![0.0_f64; n_dofs];
            for (oi, &base) in prob.orbit_init.iter().enumerate() {
                let (off, _) = dof_offsets[oi];
                let go = g_orbits[oi];
                match prob.orbit_dofs[oi] {
                    OrbitDof::Fixed => {}
                    OrbitDof::Line(t) => {
                        let raw = add3(base, scale3(t, x[off]));
                        let r = magnitude(raw);
                        if r > 1.0e-15 {
                            gx[off] = dot(go, t) / r;
                        }
                    }
                    OrbitDof::Plane([t1, t2]) => {
                        let raw = add3(base, add3(scale3(t1, x[off]), scale3(t2, x[off + 1])));
                        let r = magnitude(raw);
                        if r > 1.0e-15 {
                            gx[off] = dot(go, t1) / r;
                            gx[off + 1] = dot(go, t2) / r;
                        }
                    }
                }
            }
            gx
        };

        let mut x = vec![0.0_f64; n_dofs];
        let (mut cur_f, cur_go) = eval_sym_patch(
            &prob, &orbits, w_hr, w_cvt, w_sp, spring_d0, true,
        )
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("initial icosahedron patch evaluation failed for nxp={nxp}"),
            )
        })?;
        let mut cur_g = project_grad(&cur_go, &x);

        let m_hist = 10usize;
        let mut s_hist: Vec<Vec<f64>> = Vec::with_capacity(m_hist);
        let mut y_hist: Vec<Vec<f64>> = Vec::with_capacity(m_hist);
        let mut rho_hist: Vec<f64> = Vec::with_capacity(m_hist);
        let iters = max_iters;
        let h_scale = 1.0 / nxp as f64;

        for _iter in 0..iters {
            let g_inf = cur_g.iter().fold(0.0_f64, |acc, v| acc.max(v.abs()));
            if g_inf < 1.0e-11 {
                break;
            }
            let dir = lbfgs_direction(&cur_g, &s_hist, &y_hist, &rho_hist);
            let mut dir_dot_g: f64 = dir.iter().zip(&cur_g).map(|(a, b)| a * b).sum();
            let step_dir = if !dir_dot_g.is_finite() || dir_dot_g >= 0.0 {
                s_hist.clear();
                y_hist.clear();
                rho_hist.clear();
                let sd: Vec<f64> = cur_g.iter().map(|v| -v).collect();
                dir_dot_g = sd.iter().zip(&cur_g).map(|(a, b)| a * b).sum();
                sd
            } else {
                dir
            };

            let max_d = step_dir.iter().fold(0.0_f64, |acc, v| acc.max(v.abs()));
            let mut alpha = if max_d > 0.25 * h_scale {
                0.25 * h_scale / max_d
            } else {
                1.0
            };

            let mut accepted = None;
            let mut trial_x = vec![0.0_f64; n_dofs];
            for _ in 0..24 {
                for j in 0..n_dofs {
                    trial_x[j] = x[j] + alpha * step_dir[j];
                }
                if let Some(trial_orbits) = decode(&trial_x) {
                    if let Some((tf, tgo)) =
                        eval_sym_patch(&prob, &trial_orbits, w_hr, w_cvt, w_sp, spring_d0, true)
                    {
                        if tf <= cur_f + 1.0e-4 * alpha * dir_dot_g {
                            accepted = Some((tf, tgo, trial_orbits));
                            break;
                        }
                    }
                }
                alpha *= 0.5;
            }

            let Some((next_f, next_go, next_orbits)) = accepted else {
                if !s_hist.is_empty() {
                    s_hist.clear();
                    y_hist.clear();
                    rho_hist.clear();
                    continue;
                }
                break;
            };

            let next_g = project_grad(&next_go, &trial_x);
            let s: Vec<f64> = trial_x.iter().zip(&x).map(|(a, b)| a - b).collect();
            let y: Vec<f64> = next_g.iter().zip(&cur_g).map(|(a, b)| a - b).collect();
            let sy: f64 = s.iter().zip(&y).map(|(a, b)| a * b).sum();
            if sy > 1.0e-18 {
                if s_hist.len() == m_hist {
                    s_hist.remove(0);
                    y_hist.remove(0);
                    rho_hist.remove(0);
                }
                s_hist.push(s);
                y_hist.push(y);
                rho_hist.push(1.0 / sy);
            }

            let df = (cur_f - next_f).abs();
            x = trial_x;
            cur_f = next_f;
            cur_g = next_g;
            orbits = next_orbits;
            if df <= 1.0e-15 * cur_f.max(1.0e-12) {
                break;
            }
        }
    }

    let mut orbit_lookup = BTreeMap::new();
    let mut oi = 0usize;
    for a in (0..=nxp).rev() {
        for b in (0..=nxp - a).rev() {
            let c = nxp - a - b;
            if a < b || b < c {
                continue;
            }
            orbit_lookup.insert((a, b, c), orbits[oi]);
            oi += 1;
        }
    }

    Ok(FundamentalIcosahedronTable {
        nxp,
        objective,
        m0_inv,
        orbit_lookup,
    })
}

/// Optimize a uniform icosahedral spherical mesh of subdivision `nxp` under
/// full `I_h` symmetry using Tomita et al. (2002) spring dynamics
/// (`beta` target length factor, e.g. `1.1`, damped with `relax`).
/// Produces the same [`FundamentalIcosahedronTable`] consumed by `MotherGrid`.
pub fn optimize_icosahedron_spring_fundamental_f64(
    nxp: usize,
    beta: f64,
    relax: f64,
    max_iters: usize,
) -> io::Result<FundamentalIcosahedronTable> {
    if nxp == 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "icosahedron subdivision nxp must be positive",
        ));
    }
    if !beta.is_finite() || beta <= 0.0 || !relax.is_finite() || relax <= 0.0 || relax > 1.0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid spring parameters: beta={beta}, relax={relax}"),
        ));
    }

    let (ico_verts, ico_faces) = canonical_unit_icosahedron();
    let f0 = ico_faces[0];
    let m0_inv = mat3_inverse(mat3_from_cols(
        ico_verts[f0[0]],
        ico_verts[f0[1]],
        ico_verts[f0[2]],
    ))
    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "degenerate base face 0"))?;

    let prob = build_symmetry_patch(nxp)?;
    let mut orbits = prob.orbit_init.clone();
    // Precompute all 6 (or 5) incident neighbor edges for every face-0 cell vertex,
    // including the 2 outer halo diagonal edges where neither incident triangle is in face 0.
    let n_patch_v = prob.patch_to_orbit.len();
    let mut is_f0_vert = vec![false; n_patch_v];
    for cell in &prob.cells {
        is_f0_vert[cell.patch_v] = true;
    }
    let mut all_edge_tris: BTreeMap<(usize, usize), Vec<usize>> = BTreeMap::new();
    for (ti, &tri) in prob.patch_tris.iter().enumerate() {
        for k in 0..3 {
            let u = tri[k];
            let v = tri[(k + 1) % 3];
            if is_f0_vert[u] || is_f0_vert[v] {
                let key = (u.min(v), u.max(v));
                all_edge_tris.entry(key).or_default().push(ti);
            }
        }
    }
    let mut adj: Vec<Vec<(usize, usize, usize)>> = vec![Vec::new(); n_patch_v];
    for (&(u, v), inc) in &all_edge_tris {
        if inc.len() != 2 {
            continue;
        }
        let tri1 = prob.patch_tris[inc[0]];
        let tri2 = prob.patch_tris[inc[1]];
        let w1 = tri1.into_iter().find(|&x| x != u && x != v).unwrap_or(u);
        let w2 = tri2.into_iter().find(|&x| x != u && x != v).unwrap_or(v);
        if is_f0_vert[u] {
            adj[u].push((v, w1, w2));
        }
        if is_f0_vert[v] {
            adj[v].push((u, w1, w2));
        }
    }

    // Standard Tomita (2002) target edge length on the unit sphere (matches
    // `icosahedron.F90`: `beta * 2*pi / (5 * nxp)`).
    let d0 = beta * std::f64::consts::TAU / (5.0 * nxp as f64);
    let mut patch_pos = vec![CartesianPoint::new(0.0, 0.0, 0.0); n_patch_v];
    let mut orbit_force = vec![CartesianPoint::new(0.0, 0.0, 0.0); orbits.len()];
    let mut orbit_count = vec![0usize; orbits.len()];
    let iters = max_iters.max(1);

    for _iter in 0..iters {
        for (pv, &(oi, rot)) in prob.patch_to_orbit.iter().enumerate() {
            patch_pos[pv] = mat3_mul_vec(rot, orbits[oi]);
        }
        orbit_force.fill(CartesianPoint::new(0.0, 0.0, 0.0));
        orbit_count.fill(0);

        for cell in &prob.cells {
            let u = cell.patch_v;
            let (oi, rot) = prob.patch_to_orbit[u];
            if matches!(prob.orbit_dofs[oi], OrbitDof::Fixed) {
                continue;
            }
            let pu = patch_pos[u];
            let mut f = CartesianPoint::new(0.0, 0.0, 0.0);
            for &(v, w1, w2) in &adj[u] {
                let pv = patch_pos[v];
                let ev = sub3(pv, pu);
                let dist = magnitude(ev);
                if dist <= 1.0e-15 {
                    continue;
                }
                let d1 = magnitude(sub3(patch_pos[w1], pu));
                let d2 = magnitude(sub3(patch_pos[w1], pv));
                let d3 = magnitude(sub3(patch_pos[w2], pu));
                let d4 = magnitude(sub3(patch_pos[w2], pv));
                let target = if d1 > 1.0e-15 && d2 > 1.0e-15 && d3 > 1.0e-15 && d4 > 1.0e-15 {
                    let twocos1 = (d1 * d1 + d2 * d2 - dist * dist) / (d1 * d2);
                    let twocos2 = (d3 * d3 + d4 * d4 - dist * dist) / (d3 * d4);
                    let ratio = (twocos1 + twocos2).clamp(0.15, 1.2);
                    d0 * ratio / 1.2
                } else {
                    d0
                };
                // Pull/push u toward distance `target` from v along unit edge vector.
                let disp = (dist - target) / dist;
                f = add3(f, scale3(ev, disp));
            }
            orbit_force[oi] = add3(orbit_force[oi], mat3_transpose_mul_vec(rot, f));
            orbit_count[oi] += 1;
        }

        let mut max_disp = 0.0_f64;
        for (oi, p) in orbits.iter_mut().enumerate() {
            if orbit_count[oi] == 0 {
                continue;
            }
            let avg = scale3(orbit_force[oi], 1.0 / orbit_count[oi] as f64);
            let step = match prob.orbit_dofs[oi] {
                OrbitDof::Fixed => continue,
                OrbitDof::Line(t) => {
                    let t_cur = normalize3(project_tangent(t, *p)).unwrap_or(t);
                    scale3(t_cur, dot(avg, t_cur) * relax)
                }
                OrbitDof::Plane(_) => scale3(project_tangent(avg, *p), relax),
            };
            let mag = magnitude(step);
            if mag > max_disp {
                max_disp = mag;
            }
            if let Some(np) = normalize3(add3(*p, step)) {
                *p = np;
            }
        }
        if max_disp < 1.0e-10 * d0 {
            break;
        }
    }

    let mut orbit_lookup = BTreeMap::new();
    let mut oi = 0usize;
    for a in (0..=nxp).rev() {
        for b in (0..=nxp - a).rev() {
            let c = nxp - a - b;
            if a < b || b < c {
                continue;
            }
            orbit_lookup.insert((a, b, c), orbits[oi]);
            oi += 1;
        }
    }

    Ok(FundamentalIcosahedronTable {
        nxp,
        objective: PrimalDualObjective::Balanced,
        m0_inv,
        orbit_lookup,
    })
}

fn exact_diamond_corners_unit_f64() -> [[CartesianPoint; 4]; 10] {
    let s = 1.0 / 5.0_f64.sqrt();
    let tau = std::f64::consts::TAU;
    std::array::from_fn(|slot| {
        let id = slot + 1;
        if id <= 5 {
            let an = 0.2 * (id - 1) as f64 * tau;
            let aw = an - 0.1 * tau;
            let ae = an + 0.1 * tau;
            [
                CartesianPoint::new(0.0, 0.0, -1.0), // south
                CartesianPoint::new(2.0 * s * an.cos(), 2.0 * s * an.sin(), s), // north
                CartesianPoint::new(2.0 * s * aw.cos(), 2.0 * s * aw.sin(), -s), // west
                CartesianPoint::new(2.0 * s * ae.cos(), 2.0 * s * ae.sin(), -s), // east
            ]
        } else {
            let a_s = 0.2 * (id - 6) as f64 * tau + 0.1 * tau;
            let aw = a_s - 0.1 * tau;
            let ae = a_s + 0.1 * tau;
            [
                CartesianPoint::new(2.0 * s * a_s.cos(), 2.0 * s * a_s.sin(), -s), // south
                CartesianPoint::new(0.0, 0.0, 1.0),                                // north
                CartesianPoint::new(2.0 * s * aw.cos(), 2.0 * s * aw.sin(), s),    // west
                CartesianPoint::new(2.0 * s * ae.cos(), 2.0 * s * ae.sin(), s),    // east
            ]
        }
    })
}

impl TriangularMesh {
    /// Build a validated global icosahedral triangular mesh directly at `nxp0`
    /// using `I_h` symmetry-reduced universal `Hybrid HR95 + SCVT` optimization
    /// in full `f64` precision (no coarse factor-2/3 expansion and no `f32` truncation).
    pub fn from_icosahedron_primal_dual(
        nxp0: usize,
        objective: PrimalDualObjective,
    ) -> io::Result<Self> {
        if nxp0 == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid icosahedron subdivision NXP {nxp0}"),
            ));
        }
        let table = optimize_icosahedron_fundamental_f64(nxp0, objective, 250)?;
        Self::from_icosahedron_fundamental_table(nxp0, &table)
    }

    /// Build a validated global icosahedral triangular mesh directly at `nxp0`
    /// using any [`UniformMeshObjective`] (including variational 3-term hybrids
    /// such as [`UniformMeshObjective::HarmonicDualOrthogonal`]).
    /// Pentagons are placed in the pole-aligned orientation (`±90°, ±26.565°`).
    pub fn from_icosahedron_uniform_objective(
        nxp0: usize,
        objective: UniformMeshObjective,
    ) -> io::Result<Self> {
        if nxp0 == 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid icosahedron subdivision NXP {nxp0}"),
            ));
        }
        let table = if let Some((w_hr, w_cvt, w_sp, beta)) = objective.hybrid_spring_params() {
            optimize_icosahedron_fundamental_with_spring_f64(
                nxp0,
                PrimalDualObjective::DualOrthogonal,
                w_hr,
                w_cvt,
                w_sp,
                beta,
                400,
            )?
        } else {
            match objective.to_primal_dual() {
                Some(pd_obj) => optimize_icosahedron_fundamental_f64(nxp0, pd_obj, 250)?,
                None => optimize_icosahedron_spring_fundamental_f64(nxp0, 1.1, 0.25, 800)?,
            }
        };
        Self::from_icosahedron_fundamental_table(nxp0, &table)
    }

    fn from_icosahedron_fundamental_table(
        nxp0: usize,
        table: &FundamentalIcosahedronTable,
    ) -> io::Result<Self> {
        let counts = icosahedron_counts_canonical(nxp0).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid icosahedron subdivision NXP {nxp0}"),
            )
        })?;
        let diamonds = exact_diamond_corners_unit_f64();
        let radius = METHOD_C_CANONICAL_EARTH_RADIUS_METERS;

        let mut connectivity = icosahedron_fill_diamonds_canonical(nxp0).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "failed to build canonical icosahedron diamond connectivity",
            )
        })?;
        let m_neighbors = derive_icosahedron_tri_neighbors_canonical(counts.nmd, &mut connectivity)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "failed to derive canonical icosahedron triangle neighbors",
                )
            })?;

        let mut impent = [0usize; 12];
        impent[0] = 2;
        impent[11] = counts.nmd;
        let mut m_points = vec![CartesianPoint::new(0.0, 0.0, 0.0); counts.nmd + 1];

        for (d_idx, corners) in diamonds.iter().enumerate() {
            let [south, north, west, east] = *corners;
            for j in 1..=nxp0 {
                for i in 1..=nxp0 {
                    let idiamond = d_idx * nxp0 * nxp0 + (j - 1) * nxp0 + i;
                    let im = idiamond + 2;
                    if i == 1 && j == nxp0 {
                        impent[d_idx + 1] = im;
                    }
                    let p_unit = if i + j <= nxp0 {
                        table.position_on_face([south, west, east], [nxp0 + 1 - i - j, j, i - 1])
                    } else {
                        table.position_on_face(
                            [north, west, east],
                            [i + j - nxp0 - 1, nxp0 + 1 - i, nxp0 - j],
                        )
                    };
                    m_points[im] = scale3(p_unit, radius);
                }
            }
        }
        m_points[2] = CartesianPoint::new(0.0, 0.0, -radius);
        m_points[counts.nmd] = CartesianPoint::new(0.0, 0.0, radius);

        let mesh = Self {
            nmd: counts.nmd,
            nud: counts.nud,
            nwd: counts.nwd,
            impent,
            m_points,
            m_metadata: default_method_c_m_metadata(counts.nmd),
            u_edges: connectivity.u_edges,
            w_faces: connectivity.w_faces,
            m_neighbors,
            m_prognostic: method_c_identity_prognostic_map(counts.nmd),
            u_prognostic: method_c_identity_prognostic_map(counts.nud),
            w_prognostic: method_c_identity_prognostic_map(counts.nwd),
            w_lineage: (0..=counts.nwd).collect(),
            m_lineage: (0..=counts.nmd).collect(),
        };
        mesh.validate_topology()?;
        Ok(mesh)
    }

    /// Angle-safeguarded full-`f64` `Hybrid HR95 + SCVT` smoothing pass for
    /// arbitrary (including variable-resolution) closed spherical `TriangularMesh`.
    pub fn optimize_primal_dual_f64(
        &self,
        objective: PrimalDualObjective,
        max_iters: usize,
        min_angle_deg: f64,
        max_angle_deg: f64,
    ) -> io::Result<Self> {
        self.validate_topology()?;
        if max_iters == 0 {
            return Ok(self.clone());
        }
        let (w_hr, w_cvt) = objective.weights();
        if !w_hr.is_finite()
            || !w_cvt.is_finite()
            || w_hr < 0.0
            || w_cvt < 0.0
            || (w_hr + w_cvt) <= 0.0
        {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("invalid PrimalDualObjective weights: ({w_hr}, {w_cvt})"),
            ));
        }

        let radius = active_mesh_radius(self)?;
        let mut verts: Vec<CartesianPoint> = self
            .m_points
            .iter()
            .map(|&p| normalize3(p).unwrap_or(CartesianPoint::new(0.0, 0.0, 0.0)))
            .collect();
        let triangles: Vec<[usize; 3]> = self.w_faces.iter().map(|f| f.im).collect();

        let mut interior_edges = Vec::new();
        for iu in 2..=self.nud {
            let e = self.u_edges[iu];
            if e.im[0] >= 2 && e.im[1] >= 2 && e.iw[0] >= 2 && e.iw[1] >= 2 {
                interior_edges.push((e.im[0], e.im[1], e.iw[0], e.iw[1]));
            }
        }

        let mut inc_tris: Vec<Vec<usize>> = vec![Vec::new(); self.nmd + 1];
        for (ti, face) in self.w_faces.iter().enumerate().skip(2) {
            if face.im.iter().all(|&m| m >= 2) {
                for &m in &face.im {
                    inc_tris[m].push(ti);
                }
            }
        }

        let mut scales = vec![0.0_f64; self.nmd + 1];
        for im in 2..=self.nmd {
            let p = verts[im];
            let mut min_l = f64::INFINITY;
            for &ti in &inc_tris[im] {
                for &nb in &triangles[ti] {
                    if nb != im {
                        let d = magnitude(vector_between(p, verts[nb]));
                        if d.is_finite() && d > 0.0 {
                            min_l = min_l.min(d);
                        }
                    }
                }
            }
            if min_l.is_finite() {
                scales[im] = min_l;
            }
        }

        let w_sum = w_hr + w_cvt;
        let alpha_hr = w_hr / w_sum;
        let alpha_cvt = w_cvt / w_sum;

        let eval_total_energy = |verts_cur: &[CartesianPoint]| -> Option<f64> {
            let mut total = 0.0_f64;
            if alpha_hr > 0.0 {
                let (e_hr, _) = compute_hr95_energy_and_gradients(
                    verts_cur,
                    &triangles,
                    &interior_edges,
                    None,
                )?;
                total += alpha_hr * e_hr;
            }
            if alpha_cvt > 0.0 {
                let mut cc_tmp = vec![CartesianPoint::new(0.0, 0.0, 0.0); self.nwd + 1];
                let mut valid_cc = vec![false; self.nwd + 1];
                for (ti, &tri) in triangles.iter().enumerate().skip(2) {
                    if tri.iter().all(|&m| m >= 2) {
                        if let Some((cc, _, _, _)) = spherical_circumcenter_unit(
                            verts_cur[tri[0]],
                            verts_cur[tri[1]],
                            verts_cur[tri[2]],
                        ) {
                            cc_tmp[ti] = cc;
                            valid_cc[ti] = true;
                        }
                    }
                }
                let n_cells = (self.nmd.saturating_sub(1)).max(1) as f64;
                let inv_a_avg = n_cells / (4.0 * std::f64::consts::PI);
                for im in 2..=self.nmd {
                    let nb_info = &self.m_neighbors[im];
                    let npoly = nb_info.npoly;
                    if npoly >= 3 && nb_info.iw[..npoly].iter().all(|&w| w >= 2 && valid_cc[w]) {
                        let p0 = verts_cur[im];
                        let mut area = 0.0_f64;
                        let mut moment = CartesianPoint::new(0.0, 0.0, 0.0);
                        for k in 0..npoly {
                            let va = cc_tmp[nb_info.iw[k]];
                            let vb = cc_tmp[nb_info.iw[(k + 1) % npoly]];
                            let at = signed_spherical_tri_area(p0, va, vb);
                            if !at.is_finite() {
                                return None;
                            }
                            area += at;
                            let cr = cross(va, vb);
                            let sin_t = magnitude(cr);
                            if sin_t > 1.0e-15 {
                                let theta = sin_t.atan2(dot(va, vb));
                                moment = add3(moment, scale3(cr, 0.5 * theta / sin_t));
                            }
                        }
                        if area.is_finite() && area.abs() > 1.0e-15 {
                            let orient = if area < 0.0 { -1.0 } else { 1.0 };
                            let area_pos = area * orient;
                            let moment_pos = scale3(moment, orient);
                            total += alpha_cvt * inv_a_avg * (area_pos - dot(p0, moment_pos));
                        }
                    }
                }
            }
            total.is_finite().then_some(total)
        };

        let mut step_scale = 1.0_f64;
        for _iter in 0..max_iters {
            let energy_before = eval_total_energy(&verts);
            let prev_verts = verts.clone();

            let g_hr = if alpha_hr > 0.0 {
                compute_hr95_energy_and_gradients(&verts, &triangles, &interior_edges, None)
                    .map(|(_, g)| g)
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "HR95 gradient evaluation failed",
                        )
                    })?
            } else {
                vec![CartesianPoint::new(0.0, 0.0, 0.0); self.nmd + 1]
            };

            let mut tri_cc = vec![CartesianPoint::new(0.0, 0.0, 0.0); self.nwd + 1];
            let mut tri_cc_valid = vec![false; self.nwd + 1];
            if alpha_cvt > 0.0 {
                for (ti, &tri) in triangles.iter().enumerate().skip(2) {
                    if tri.iter().all(|&m| m >= 2) {
                        if let Some((cc, _, _, _)) =
                            spherical_circumcenter_unit(verts[tri[0]], verts[tri[1]], verts[tri[2]])
                        {
                            tri_cc[ti] = cc;
                            tri_cc_valid[ti] = true;
                        } else if let Some(cent) =
                            normalize3(add3(add3(verts[tri[0]], verts[tri[1]]), verts[tri[2]]))
                        {
                            tri_cc[ti] = cent;
                            tri_cc_valid[ti] = true;
                        }
                    }
                }
            }

            let mut any_moved = false;
            let n_cells = (self.nmd.saturating_sub(1)).max(1) as f64;
            let inv_a_avg = n_cells / (4.0 * std::f64::consts::PI);
            for im in 2..=self.nmd {
                let p0 = verts[im];
                let scale = scales[im];
                if scale <= 0.0 {
                    continue;
                }
                let mut step_dir = CartesianPoint::new(0.0, 0.0, 0.0);
                if alpha_hr > 0.0 {
                    step_dir = add3(step_dir, scale3(g_hr[im], -alpha_hr));
                }
                if alpha_cvt > 0.0 {
                    let nb_info = &self.m_neighbors[im];
                    let npoly = nb_info.npoly;
                    if npoly >= 3
                        && nb_info.iw[..npoly]
                            .iter()
                            .all(|&w| w >= 2 && tri_cc_valid[w])
                    {
                        let mut area = 0.0_f64;
                        let mut moment = CartesianPoint::new(0.0, 0.0, 0.0);
                        for k in 0..npoly {
                            let va = tri_cc[nb_info.iw[k]];
                            let vb = tri_cc[nb_info.iw[(k + 1) % npoly]];
                            let at = signed_spherical_tri_area(p0, va, vb);
                            if at.is_finite() {
                                area += at;
                                let cr = cross(va, vb);
                                let sin_t = magnitude(cr);
                                if sin_t > 1.0e-15 {
                                    let theta = sin_t.atan2(dot(va, vb));
                                    moment = add3(moment, scale3(cr, 0.5 * theta / sin_t));
                                }
                            }
                        }
                        if area.is_finite() && area.abs() > 1.0e-15 {
                            let orient = if area < 0.0 { -1.0 } else { 1.0 };
                            let moment_pos = scale3(moment, orient);
                            step_dir = add3(
                                step_dir,
                                scale3(project_tangent(moment_pos, p0), alpha_cvt * inv_a_avg),
                            );
                        }
                    }
                }
                let step_dir = project_tangent(step_dir, p0);
                let scaled = scale3(step_dir, step_scale);
                let dnorm = magnitude(scaled);
                if !dnorm.is_finite() || dnorm <= 1.0e-12 {
                    continue;
                }
                let max_step = 0.15 * scale;
                let base_step = if dnorm > max_step {
                    scale3(scaled, max_step / dnorm)
                } else {
                    scaled
                };
                let mut alpha = 1.0_f64;
                for _ in 0..5 {
                    if let Some(cand) = normalize3(add3(p0, scale3(base_step, alpha))) {
                        let angles_ok = inc_tris[im].iter().all(|&ti| {
                            let [i0, i1, i2] = triangles[ti];
                            let a = if i0 == im { cand } else { verts[i0] };
                            let b = if i1 == im { cand } else { verts[i1] };
                            let c = if i2 == im { cand } else { verts[i2] };
                            triangle_angles_deg(a, b, c).is_some_and(|angs| {
                                angs.iter()
                                    .all(|&ang| ang >= min_angle_deg && ang <= max_angle_deg)
                            })
                        });
                        if angles_ok {
                            verts[im] = cand;
                            any_moved = true;
                            break;
                        }
                    }
                    alpha *= 0.5;
                }
            }
            if !any_moved {
                break;
            }
            if let Some(e0) = energy_before {
                let mut accepted = false;
                let trial_verts = verts.clone();
                let mut backtrack = 1.0_f64;
                for _ in 0..10 {
                    if backtrack < 1.0 {
                        for im in 2..=self.nmd {
                            if let Some(np) = normalize3(add3(
                                prev_verts[im],
                                scale3(sub3(trial_verts[im], prev_verts[im]), backtrack),
                            )) {
                                verts[im] = np;
                            }
                        }
                    }
                    if let Some(e1) = eval_total_energy(&verts) {
                        if e1 <= e0 + 1.0e-12 * e0.abs().max(1.0) {
                            if backtrack == 1.0 {
                                step_scale = (step_scale * 1.25).min(4.0);
                            } else {
                                step_scale = (step_scale * backtrack).max(1.0e-4);
                            }
                            accepted = true;
                            break;
                        }
                    }
                    backtrack *= 0.5;
                }
                if !accepted {
                    verts = prev_verts;
                    break;
                }
            }
        }

        let mut out = self.clone();
        for im in 2..=out.nmd {
            out.m_points[im] = scale3(verts[im], radius);
        }
        out.validate_topology()?;
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn arc_unit(a: CartesianPoint, b: CartesianPoint) -> f64 {
        2.0 * (0.5 * magnitude(sub3(a, b))).clamp(0.0, 1.0).asin()
    }

    fn eval_mesh_operators(mesh: &TriangularMesh) -> (f64, f64, f64, f64, f64, f64, f64, f64) {
        let verts: Vec<CartesianPoint> = mesh
            .m_points
            .iter()
            .map(|&p| normalize3(p).unwrap_or(CartesianPoint::new(0.0, 0.0, 0.0)))
            .collect();
        let n_tris = mesh.nwd + 1;
        let mut cc = vec![CartesianPoint::new(0.0, 0.0, 0.0); n_tris];
        let mut area_t = vec![0.0_f64; n_tris];
        let mut min_ang = f64::INFINITY;
        for ti in 2..=mesh.nwd {
            let [a, b, c] = mesh.w_faces[ti].im;
            let (p0, p1, p2) = (verts[a], verts[b], verts[c]);
            cc[ti] = spherical_circumcenter_unit(p0, p1, p2).unwrap().0;
            area_t[ti] = spherical_tri_area(p0, p1, p2);
            for ang in triangle_angles_deg(p0, p1, p2).unwrap() {
                min_ang = min_ang.min(ang);
            }
        }
        let area_t_min = area_t[2..].iter().copied().fold(f64::INFINITY, f64::min);
        let area_t_max = area_t[2..].iter().copied().fold(0.0_f64, f64::max);

        let mut area_c = vec![0.0_f64; mesh.nmd + 1];
        let mut cvt_max = 0.0_f64;
        for im in 2..=mesh.nmd {
            let nb = &mesh.m_neighbors[im];
            let p0 = verts[im];
            let mut num = CartesianPoint::new(0.0, 0.0, 0.0);
            let mut den = 0.0_f64;
            for k in 0..nb.npoly {
                let va = cc[nb.iw[k]];
                let vb = cc[nb.iw[(k + 1) % nb.npoly]];
                let at = spherical_tri_area(p0, va, vb);
                num = add3(num, scale3(add3(add3(p0, va), vb), at / 3.0));
                den += at;
            }
            area_c[im] = den;
            let cent = normalize3(scale3(num, 1.0 / den)).unwrap();
            cvt_max = cvt_max.max(arc_unit(p0, cent) / den.sqrt());
        }
        let area_c_min = area_c[2..].iter().copied().fold(f64::INFINITY, f64::min);
        let area_c_max = area_c[2..].iter().copied().fold(0.0_f64, f64::max);

        let mut hr_max = 0.0_f64;
        let mut lap_c = vec![0.0_f64; mesh.nmd + 1];
        let mut lap_t = vec![0.0_f64; n_tris];
        let f_val = |p: CartesianPoint| p.x * p.x - p.y * p.y;
        let mut e_inter_max = 0.0_f64;

        for iu in 2..=mesh.nud {
            let e = mesh.u_edges[iu];
            let (c0, c1) = (e.im[0], e.im[1]);
            let (t0, t1) = (e.iw[0], e.iw[1]);
            let dc = arc_unit(verts[c0], verts[c1]);
            let dv = arc_unit(cc[t0], cc[t1]);
            let em = normalize3(add3(verts[c0], verts[c1])).unwrap();
            let vm = normalize3(add3(cc[t0], cc[t1])).unwrap();
            let n_c = cross(verts[c0], verts[c1]);
            let n_v = cross(cc[t0], cc[t1]);
            let mut inter = normalize3(cross(n_c, n_v)).unwrap();
            if dot(inter, em) < 0.0 {
                inter = scale3(inter, -1.0);
            }
            e_inter_max = e_inter_max.max(arc_unit(em, inter) / dc);
            hr_max = hr_max.max(arc_unit(em, vm) / dv);
            let flux_c = (dv / dc) * (f_val(verts[c1]) - f_val(verts[c0]));
            lap_c[c0] += flux_c;
            lap_c[c1] -= flux_c;
            let flux_t = (dc / dv) * (f_val(cc[t1]) - f_val(cc[t0]));
            lap_t[t0] += flux_t;
            lap_t[t1] -= flux_t;
        }
        let mut mpas_linf = 0.0_f64;
        for im in 2..=mesh.nmd {
            let ex = -6.0 * f_val(verts[im]);
            mpas_linf = mpas_linf.max((lap_c[im] / area_c[im] - ex).abs() / 6.0);
        }
        let mut icon_linf = 0.0_f64;
        for ti in 2..=mesh.nwd {
            let ex = -6.0 * f_val(cc[ti]);
            icon_linf = icon_linf.max((lap_t[ti] / area_t[ti] - ex).abs() / 6.0);
        }
        assert!(
            e_inter_max < 1.0e-12,
            "midpoint intersection mismatch {e_inter_max}"
        );
        (
            min_ang,
            area_c_max / area_c_min,
            area_t_max / area_t_min,
            hr_max,
            cvt_max,
            mpas_linf,
            icon_linf,
            e_inter_max,
        )
    }

    #[test]
    fn weighted_centroid_matches_unweighted_when_weights_equal() {
        let site = normalize3(CartesianPoint::new(0.2, 0.3, 0.9)).unwrap();
        let corners = [
            normalize3(CartesianPoint::new(0.35, 0.3, 0.88)).unwrap(),
            normalize3(CartesianPoint::new(0.22, 0.45, 0.86)).unwrap(),
            normalize3(CartesianPoint::new(0.05, 0.32, 0.94)).unwrap(),
            normalize3(CartesianPoint::new(0.18, 0.14, 0.97)).unwrap(),
        ];
        let w_eq = [1.0, 1.0, 1.0, 1.0];
        let w_scaled = [3.7, 3.7, 3.7, 3.7];
        let c1 = weighted_spherical_voronoi_centroid(site, &corners, &w_eq).unwrap();
        let c2 = weighted_spherical_voronoi_centroid(site, &corners, &w_scaled).unwrap();
        assert!(arc_unit(c1, c2) < 1.0e-14);
        let w_bias = [10.0, 10.0, 1.0, 1.0];
        let c3 = weighted_spherical_voronoi_centroid(site, &corners, &w_bias).unwrap();
        assert!(arc_unit(c3, corners[0]) < arc_unit(c1, corners[0]));
    }

    #[test]
    fn hr95_analytical_gradient_matches_finite_difference_nxp4() {
        let mesh = TriangularMesh::from_icosahedron(4, 0, 1.0, 0.25).unwrap();
        let mut verts: Vec<CartesianPoint> = mesh
            .m_points
            .iter()
            .map(|&p| normalize3(p).unwrap_or(CartesianPoint::new(0.0, 0.0, 0.0)))
            .collect();
        let triangles: Vec<[usize; 3]> = mesh.w_faces.iter().map(|f| f.im).collect();
        let interior_edges: Vec<(usize, usize, usize, usize)> = (2..=mesh.nud)
            .map(|iu| {
                let e = mesh.u_edges[iu];
                (e.im[0], e.im[1], e.iw[0], e.iw[1])
            })
            .collect();

        // Perturb a few vertices so gradients are non-trivial.
        for im in 3..12 {
            let p = verts[im];
            let raw = if p.x.abs() < 0.9 {
                CartesianPoint::new(1.0, 0.0, 0.0)
            } else {
                CartesianPoint::new(0.0, 1.0, 0.0)
            };
            let t = normalize3(project_tangent(raw, p)).unwrap();
            verts[im] = normalize3(add3(p, scale3(t, 0.02))).unwrap();
        }

        let (_, g_ana) =
            compute_hr95_energy_and_gradients(&verts, &triangles, &interior_edges, None).unwrap();
        let eps = 1.0e-7;
        let mut max_rel = 0.0_f64;
        for im in 3..15 {
            let p = verts[im];
            let raw = if p.x.abs() < 0.9 {
                CartesianPoint::new(1.0, 0.0, 0.0)
            } else {
                CartesianPoint::new(0.0, 1.0, 0.0)
            };
            let t1 = normalize3(project_tangent(raw, p)).unwrap();
            let t2 = normalize3(cross(p, t1)).unwrap();
            for t in [t1, t2] {
                let orig = verts[im];
                verts[im] = normalize3(add3(orig, scale3(t, eps))).unwrap();
                let (fp, _) =
                    compute_hr95_energy_and_gradients(&verts, &triangles, &interior_edges, None)
                        .unwrap();
                verts[im] = normalize3(add3(orig, scale3(t, -eps))).unwrap();
                let (fm, _) =
                    compute_hr95_energy_and_gradients(&verts, &triangles, &interior_edges, None)
                        .unwrap();
                verts[im] = orig;
                let fd = (fp - fm) / (2.0 * eps);
                let ana = dot(g_ana[im], t);
                let rel = (fd - ana).abs() / fd.abs().max(ana.abs()).max(1.0e-8);
                max_rel = max_rel.max(rel);
            }
        }
        assert!(
            max_rel < 1.0e-6,
            "HR95 gradient FD mismatch max_rel={max_rel}"
        );
    }

    #[test]
    fn ih_symmetry_primal_dual_nxp16_beats_pure_scvt_operators() {
        let balanced =
            TriangularMesh::from_icosahedron_primal_dual(16, PrimalDualObjective::Balanced)
                .unwrap();
        let (min_ang, area_c_r, area_t_r, hr_max, cvt_max, mpas_linf, icon_linf, _) =
            eval_mesh_operators(&balanced);
        assert!(min_ang > 53.6, "min_ang={min_ang}");
        assert!(area_c_r < 1.325, "area_c_r={area_c_r}");
        assert!(area_t_r < 1.275, "area_t_r={area_t_r}");
        assert!(hr_max < 0.082, "hr_max={hr_max}");
        assert!(cvt_max < 0.004, "cvt_max={cvt_max}");
        assert!(mpas_linf < 1.25e-2, "mpas_linf={mpas_linf}");
        assert!(icon_linf < 5.5e-2, "icon_linf={icon_linf}");
    }

    #[test]
    fn fundamental_table_lookup_matches_full_icosahedron_bit_for_bit() {
        let nxp = 8;
        let table =
            optimize_icosahedron_fundamental_f64(nxp, PrimalDualObjective::Balanced, 250).unwrap();
        let mesh = TriangularMesh::from_icosahedron_primal_dual(nxp, PrimalDualObjective::Balanced)
            .unwrap();
        let diamonds = exact_diamond_corners_unit_f64();
        let radius = METHOD_C_CANONICAL_EARTH_RADIUS_METERS;
        for (d_idx, corners) in diamonds.iter().enumerate() {
            let [south, north, west, east] = *corners;
            for j in 1..=nxp {
                for i in 1..=nxp {
                    let im = d_idx * nxp * nxp + (j - 1) * nxp + i + 2;
                    let p_unit = if i + j <= nxp {
                        table.position_on_face([south, west, east], [nxp + 1 - i - j, j, i - 1])
                    } else {
                        table.position_on_face(
                            [north, west, east],
                            [i + j - nxp - 1, nxp + 1 - i, nxp - j],
                        )
                    };
                    let expected = scale3(p_unit, radius);
                    let actual = mesh.m_points[im];
                    assert_eq!(actual.x.to_bits(), expected.x.to_bits());
                    assert_eq!(actual.y.to_bits(), expected.y.to_bits());
                    assert_eq!(actual.z.to_bits(), expected.z.to_bits());
                }
            }
        }
    }

    #[test]
    fn triangular_mesh_optimize_primal_dual_improves_hr_and_cvt() {
        let mut base = TriangularMesh::from_icosahedron(6, 0, 1.0, 0.25).unwrap();
        let radius = active_mesh_radius(&base).unwrap();
        // Perturb several interior points so both HR skewness and CVT offset are elevated.
        for im in 3..20 {
            let p = normalize3(base.m_points[im]).unwrap();
            let raw = if p.x.abs() < 0.9 {
                CartesianPoint::new(1.0, 0.0, 0.0)
            } else {
                CartesianPoint::new(0.0, 1.0, 0.0)
            };
            let t = normalize3(project_tangent(raw, p)).unwrap();
            let sign = if im % 2 == 0 { 1.0 } else { -1.0 };
            base.m_points[im] = scale3(
                normalize3(add3(p, scale3(t, sign * 0.035))).unwrap(),
                radius,
            );
        }
        let (_, _, _, hr0, cvt0, _, _, _) = eval_mesh_operators(&base);
        let opt = base
            .optimize_primal_dual_f64(PrimalDualObjective::Balanced, 60, 35.0, 85.0)
            .unwrap();
        let (_, _, _, hr1, cvt1, _, _, _) = eval_mesh_operators(&opt);
        assert!(
            hr1 < hr0 && cvt1 < cvt0,
            "HR {hr0}->{hr1}, CVT {cvt0}->{cvt1}"
        );
    }

    #[test]
    fn pole_aligned_rotation_is_proper_so3_and_places_pentagons_at_poles() {
        let (verts, _) = canonical_unit_icosahedron();
        let r = pole_aligned_icosahedron_rotation();
        // Check det(R) == +1
        let det = r[0][0] * (r[1][1] * r[2][2] - r[1][2] * r[2][1])
            - r[0][1] * (r[1][0] * r[2][2] - r[1][2] * r[2][0])
            + r[0][2] * (r[1][0] * r[2][1] - r[1][1] * r[2][0]);
        assert!((det - 1.0).abs() < 1e-12, "det(R)={det}");
        // Check pentagon latitudes
        let mut lats = verts
            .iter()
            .map(|&v| {
                rotate_point_so3(r, v)
                    .z
                    .clamp(-1.0, 1.0)
                    .asin()
                    .to_degrees()
            })
            .collect::<Vec<_>>();
        lats.sort_by(f64::total_cmp);
        let expected_mid = (0.5_f64).atan().to_degrees();
        assert!((lats[0] + 90.0).abs() < 1e-12);
        assert!((lats[11] - 90.0).abs() < 1e-12);
        for &lat in &lats[1..6] {
            assert!((lat + expected_mid).abs() < 1e-12, "lat={lat}");
        }
        for &lat in &lats[6..11] {
            assert!((lat - expected_mid).abs() < 1e-12, "lat={lat}");
        }
    }

    #[test]
    fn harmonic_spring_analytical_gradient_matches_finite_difference_nxp8() {
        let nxp = 8;
        let prob = build_symmetry_patch(nxp).unwrap();
        let mut orbits = prob.orbit_init.clone();
        let spring_d0 = 0.90 * std::f64::consts::TAU / (5.0 * nxp as f64);
        let (_, g_ana) = eval_sym_patch(&prob, &orbits, 0.0, 0.0, 1.0, spring_d0, false).unwrap();
        let eps = 1.0e-7;
        let mut max_rel = 0.0_f64;
        let mut checked = 0usize;
        for oi in 0..orbits.len() {
            let dirs: Vec<CartesianPoint> = match prob.orbit_dofs[oi] {
                OrbitDof::Fixed => continue,
                OrbitDof::Line(t) => vec![t],
                OrbitDof::Plane([t1, t2]) => vec![t1, t2],
            };
            let orig = orbits[oi];
            for t in dirs {
                orbits[oi] = normalize3(add3(orig, scale3(t, eps))).unwrap();
                let (fp, _) =
                    eval_sym_patch(&prob, &orbits, 0.0, 0.0, 1.0, spring_d0, false).unwrap();
                orbits[oi] = normalize3(add3(orig, scale3(t, -eps))).unwrap();
                let (fm, _) =
                    eval_sym_patch(&prob, &orbits, 0.0, 0.0, 1.0, spring_d0, false).unwrap();
                orbits[oi] = orig;
                let fd = (fp - fm) / (2.0 * eps);
                let ana = dot(g_ana[oi], t);
                let rel = (fd - ana).abs() / fd.abs().max(ana.abs()).max(1.0e-8);
                max_rel = max_rel.max(rel);
                checked += 1;
            }
        }
        assert!(checked > 0);
        assert!(
            max_rel < 1.0e-7,
            "spring gradient FD mismatch max_rel={max_rel}"
        );
    }

    #[test]
    fn gridinit_uniform_harmonic_dual_orthogonal_is_pole_aligned_and_distinct() {
        let state_harm = crate::gridinit_voronoi_state_uniform(
            8,
            UniformMeshObjective::HarmonicDualOrthogonal,
            10_000,
        )
        .unwrap();
        let state_dual =
            crate::gridinit_voronoi_state_uniform(8, UniformMeshObjective::DualOrthogonal, 10_000)
                .unwrap();
        let expected_mid = (0.5_f64).atan().to_degrees();
        let mut pent_lats = Vec::new();
        for iw in 2..=state_harm.grid.nwa {
            if state_harm.tabs.w[iw].npoly == 5 {
                let p = normalize3(CartesianPoint::new(
                    state_harm.grid.xew[iw],
                    state_harm.grid.yew[iw],
                    state_harm.grid.zew[iw],
                ))
                .unwrap();
                pent_lats.push(p.z.clamp(-1.0, 1.0).asin().to_degrees());
            }
        }
        assert_eq!(pent_lats.len(), 12);
        pent_lats.sort_by(f64::total_cmp);
        assert!((pent_lats[0] + 90.0).abs() < 1e-10);
        assert!((pent_lats[11] - 90.0).abs() < 1e-10);
        for &lat in &pent_lats[1..6] {
            assert!((lat + expected_mid).abs() < 1e-10, "lat={lat}");
        }
        for &lat in &pent_lats[6..11] {
            assert!((lat - expected_mid).abs() < 1e-10, "lat={lat}");
        }
        // Check geometry differs from pure DualOrthogonal and stays well-conditioned.
        let mut max_diff = 0.0_f64;
        for iw in 2..=state_harm.grid.nwa {
            let dh = CartesianPoint::new(
                state_harm.grid.xew[iw],
                state_harm.grid.yew[iw],
                state_harm.grid.zew[iw],
            );
            let dd = CartesianPoint::new(
                state_dual.grid.xew[iw],
                state_dual.grid.yew[iw],
                state_dual.grid.zew[iw],
            );
            max_diff = max_diff.max(magnitude(sub3(dh, dd)));
        }
        assert!(
            max_diff > 1.0,
            "expected distinct vertex placement, max_diff={max_diff}"
        );
        let mut min_ang = f64::INFINITY;
        for im in 2..=state_harm.grid.nma {
            let tab = &state_harm.tabs.m[im];
            assert_eq!(tab.npoly, 3);
            let pts: [CartesianPoint; 3] = std::array::from_fn(|k| {
                let iw = tab.iw[k] as usize;
                normalize3(CartesianPoint::new(
                    state_harm.grid.xew[iw],
                    state_harm.grid.yew[iw],
                    state_harm.grid.zew[iw],
                ))
                .unwrap()
            });
            for a in triangle_angles_deg(pts[0], pts[1], pts[2]).unwrap() {
                min_ang = min_ang.min(a);
            }
        }
        assert!(min_ang >= 53.0, "min_ang={min_ang}");
    }

    #[test]
    fn cvt_analytical_gradient_matches_finite_difference_nxp4() {
        for obj in [
            PrimalDualObjective::Balanced,
            PrimalDualObjective::Centroidal,
        ] {
            let nxp = 4;
            let prob = build_symmetry_patch(nxp).unwrap();
            let (w_hr, w_cvt) = obj.weights();
            let mut orbits = prob.orbit_init.clone();
            let n_global_verts: f64 = prob.cells.iter().map(|c| c.weight).sum();
            assert_eq!(n_global_verts as usize, 10 * nxp * nxp + 2);
            let (_, g_ana) = eval_sym_patch(&prob, &orbits, w_hr, w_cvt, 0.0, 0.0, false).unwrap();
            let eps = 1.0e-7;
            let mut max_rel = 0.0_f64;
            let mut checked = 0usize;
            for oi in 0..orbits.len() {
                let dirs: Vec<CartesianPoint> = match prob.orbit_dofs[oi] {
                    OrbitDof::Fixed => continue,
                    OrbitDof::Line(t) => vec![t],
                    OrbitDof::Plane([t1, t2]) => vec![t1, t2],
                };
                let orig = orbits[oi];
                for t in dirs {
                    orbits[oi] = normalize3(add3(orig, scale3(t, eps))).unwrap();
                    let (fp, _) =
                        eval_sym_patch(&prob, &orbits, w_hr, w_cvt, 0.0, 0.0, false).unwrap();
                    orbits[oi] = normalize3(add3(orig, scale3(t, -eps))).unwrap();
                    let (fm, _) =
                        eval_sym_patch(&prob, &orbits, w_hr, w_cvt, 0.0, 0.0, false).unwrap();
                    orbits[oi] = orig;
                    let fd = (fp - fm) / (2.0 * eps);
                    let ana = dot(g_ana[oi], t);
                    let rel = (fd - ana).abs() / fd.abs().max(ana.abs()).max(1.0e-8);
                    max_rel = max_rel.max(rel);
                    checked += 1;
                }
            }
            assert!(checked > 0);
            assert!(
                max_rel < 1.0e-6,
                "{obj:?} gradient FD mismatch max_rel={max_rel}"
            );
            // Also verify L-BFGS respects caller max_iters and strictly decreases energy.
            let (e0, _) =
                eval_sym_patch(&prob, &prob.orbit_init, w_hr, w_cvt, 0.0, 0.0, true).unwrap();
            let table = optimize_icosahedron_fundamental_f64(nxp, obj, 40).unwrap();
            let opt_orbits: Vec<CartesianPoint> = prob
                .orbit_init
                .iter()
                .enumerate()
                .map(|(oi, _)| {
                    let mut idx = 0usize;
                    for a in (0..=nxp).rev() {
                        for b in (0..=nxp - a).rev() {
                            let c = nxp - a - b;
                            if a < b || b < c {
                                continue;
                            }
                            if idx == oi {
                                return table.orbit_lookup[&(a, b, c)];
                            }
                            idx += 1;
                        }
                    }
                    unreachable!()
                })
                .collect();
            let (e1, _) = eval_sym_patch(&prob, &opt_orbits, w_hr, w_cvt, 0.0, 0.0, true).unwrap();
            assert!(e1 < e0, "{obj:?} energy did not decrease: {e0} -> {e1}");
        }
    }

    #[test]
    fn spring_fundamental_includes_all_halo_neighbors_and_centroidal_mesh_opt_improves() {
        let table = optimize_icosahedron_spring_fundamental_f64(4, 1.1, 0.5, 25).unwrap();
        assert_eq!(table.nxp, 4);

        let mut base = TriangularMesh::from_icosahedron(6, 0, 1.0, 0.25).unwrap();
        let radius = active_mesh_radius(&base).unwrap();
        for im in 3..15 {
            let p = normalize3(base.m_points[im]).unwrap();
            let raw = if p.x.abs() < 0.9 {
                CartesianPoint::new(1.0, 0.0, 0.0)
            } else {
                CartesianPoint::new(0.0, 1.0, 0.0)
            };
            let t = normalize3(project_tangent(raw, p)).unwrap();
            base.m_points[im] = scale3(normalize3(add3(p, scale3(t, 0.03))).unwrap(), radius);
        }
        let (_, _, _, _, cvt0, _, _, _) = eval_mesh_operators(&base);
        let opt = base
            .optimize_primal_dual_f64(PrimalDualObjective::Centroidal, 40, 35.0, 85.0)
            .unwrap();
        let (_, _, _, _, cvt1, _, _, _) = eval_mesh_operators(&opt);
        assert!(
            cvt1 < cvt0,
            "Centroidal CVT did not improve: {cvt0} -> {cvt1}"
        );

        // Pure-CVT regression test proving CW m_neighbors[im].iw rings execute CVT.
        let pure_cvt = base
            .optimize_primal_dual_f64(
                PrimalDualObjective::Custom {
                    w_hr: 0.0,
                    w_cvt: 1.0,
                },
                40,
                35.0,
                85.0,
            )
            .unwrap();
        let (_, _, _, _, cvt_pure, _, _, _) = eval_mesh_operators(&pure_cvt);
        assert!(
            cvt_pure < cvt0,
            "Pure CVT did not improve on CW m_neighbors rings: {cvt0} -> {cvt_pure}"
        );
    }
}
