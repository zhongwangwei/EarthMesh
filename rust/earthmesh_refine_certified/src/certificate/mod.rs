pub mod interval;

use crate::{mother_grid::MotherGrid, outcome::FinalCertificationEvidence};
use earthmesh_mesh::{
    in_circle_on_sphere, magnitude, orientation_on_sphere, CartesianPoint, MeshState, Sign,
    MESH_STATE_FIRST_ID,
};
use interval::{next_down, next_up, Interval};
use rayon::prelude::*;
use std::collections::{BTreeMap, BTreeSet};
use std::sync::atomic::{AtomicU32, AtomicUsize, Ordering};

pub(crate) const GEOMETRY_INTERIOR_MARGIN_DEGREES: f64 = 0.2;
pub const CERTIFICATE_SCHEMA_VERSION: u32 = 2;
const PARALLEL_AUDIT_CHUNK_SIZE: usize = 4096;

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub enum AngleContractId {
    #[default]
    LegacyStrict40To80,
    DomainQuality38To82V1,
}

impl AngleContractId {
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::LegacyStrict40To80 => "legacy_strict_40_to_80",
            Self::DomainQuality38To82V1 => "domain_quality_38_to_82_v1",
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AngleWindow {
    pub minimum_degrees: f64,
    pub maximum_degrees: f64,
}

impl AngleWindow {
    pub fn contains_range(self, minimum_degrees: f64, maximum_degrees: f64) -> bool {
        minimum_degrees <= maximum_degrees
            && minimum_degrees >= self.minimum_degrees
            && maximum_degrees <= self.maximum_degrees
    }
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct AngleContract {
    pub id: AngleContractId,
    pub internal: AngleWindow,
    pub final_delivery: AngleWindow,
    pub preferred: Option<AngleWindow>,
}

impl AngleContract {
    pub const fn for_id(id: AngleContractId) -> Self {
        match id {
            AngleContractId::LegacyStrict40To80 => Self {
                id,
                internal: AngleWindow {
                    minimum_degrees: 40.2,
                    maximum_degrees: 79.8,
                },
                final_delivery: AngleWindow {
                    minimum_degrees: 40.0,
                    maximum_degrees: 80.0,
                },
                preferred: None,
            },
            AngleContractId::DomainQuality38To82V1 => Self {
                id,
                internal: AngleWindow {
                    minimum_degrees: 38.2,
                    maximum_degrees: 81.8,
                },
                final_delivery: AngleWindow {
                    minimum_degrees: 38.0,
                    maximum_degrees: 82.0,
                },
                preferred: Some(AngleWindow {
                    minimum_degrees: 40.0,
                    maximum_degrees: 80.0,
                }),
            },
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct Certificate {
    pub min_angle_degrees: f64,
    pub max_angle_degrees: f64,
}

impl Certificate {
    pub fn final_delivery() -> Self {
        Self::final_delivery_for(AngleContractId::default())
    }

    pub fn internal() -> Self {
        Self::internal_for(AngleContractId::default())
    }

    pub fn final_delivery_for(id: AngleContractId) -> Self {
        Self::from_window(AngleContract::for_id(id).final_delivery)
    }

    pub fn internal_for(id: AngleContractId) -> Self {
        Self::from_window(AngleContract::for_id(id).internal)
    }

    pub fn angle_contract_id(&self) -> Result<AngleContractId, CertificateError> {
        match (self.min_angle_degrees, self.max_angle_degrees) {
            (40.0, 80.0) | (40.2, 79.8) => Ok(AngleContractId::LegacyStrict40To80),
            (38.0, 82.0) | (38.2, 81.8) => Ok(AngleContractId::DomainQuality38To82V1),
            _ => Err(CertificateError::CriterionNotCertifiable(format!(
                "no registered angle contract for [{}, {}] degrees",
                self.min_angle_degrees, self.max_angle_degrees
            ))),
        }
    }

    fn from_window(window: AngleWindow) -> Self {
        Self {
            min_angle_degrees: window.minimum_degrees,
            max_angle_degrees: window.maximum_degrees,
        }
    }

    pub fn verify_mother_grid(
        &self,
        grid: &MotherGrid,
    ) -> Result<GeometryCertificateReport, CertificateError> {
        let angle_contract_id = self.angle_contract_id()?;
        let angle_gate = MotherAngleGate::verify(grid.subdivision, &grid.mesh, self)?;
        verify_face_orientations(&grid.mesh)?;
        let topology = topology(&grid.mesh);
        check_topology(&topology)?;
        let delaunay_violations = delaunay_violations(&grid.mesh)?;
        if delaunay_violations != 0 {
            return Err(CertificateError::Delaunay(delaunay_violations));
        }
        let dual = verify_dual(&grid.mesh)?;
        let report = GeometryCertificateReport {
            schema_version: CERTIFICATE_SCHEMA_VERSION,
            angle_contract_id,
            vertices: topology.vertices,
            edges: topology.edges,
            faces: topology.faces,
            euler: topology.euler,
            charge: topology.charge,
            min_angle_degrees: angle_gate.observed_min_degrees,
            max_angle_degrees: angle_gate.observed_max_degrees,
            angle_gate: Some(angle_gate),
            open_edges: topology.open_edges,
            topology_errors: topology_error_count(&topology),
            degree_outside_window: topology.bad_degrees.len(),
            delaunay_violations,
            voronoi_cells: dual.cells,
            voronoi_invalid_cells: dual.invalid_cells,
            voronoi_reciprocal_errors: dual.reciprocal_errors,
        };
        report.require_geometry_gates()?;
        Ok(report)
    }

    pub fn verify_geometry(
        &self,
        mesh: &MeshState,
    ) -> Result<GeometryCertificateReport, CertificateError> {
        let angle_contract_id = self.angle_contract_id()?;
        let bounds = interval_angle_bounds(self)?;
        let vertices = mesh.vertices();
        let triangles = mesh.triangles();
        let neighbours_table = mesh.neighbours();
        let degrees: Vec<AtomicU32> = (0..vertices.len())
            .into_par_iter()
            .map(|_| AtomicU32::new(0))
            .collect();
        let seeds: Vec<AtomicUsize> = (0..vertices.len())
            .into_par_iter()
            .map(|_| AtomicUsize::new(usize::MAX))
            .collect();
        let mut circumcentres = vec![CartesianPoint::new(0.0, 0.0, 0.0); triangles.len()];
        let mut circumcentre_status = vec![0u8; triangles.len()];

        let chunks: Vec<FusedTriangleAuditChunk> = triangles
            .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
            .zip(circumcentres.par_chunks_mut(PARALLEL_AUDIT_CHUNK_SIZE))
            .zip(circumcentre_status.par_chunks_mut(PARALLEL_AUDIT_CHUNK_SIZE))
            .enumerate()
            .map(|(chunk_idx, ((chunk, cc_chunk), st_chunk))| {
                let start = chunk_idx * PARALLEL_AUDIT_CHUNK_SIZE;
                let mut interval_err = None;
                let mut degenerate_err = None;
                let mut min_cos = f64::INFINITY;
                let mut max_cos = f64::NEG_INFINITY;
                let mut any_angle = false;
                let mut orientation_predicate_err = None;
                let mut orientation_errors = 0usize;
                let mut local_faces = 0usize;
                let mut local_edges = 0usize;
                let mut local_open = 0usize;
                let mut delaunay_predicate_err = None;
                let mut local_delaunay = 0usize;

                for (offset, &corners) in chunk.iter().enumerate() {
                    let triangle = start + offset;
                    if triangle < MESH_STATE_FIRST_ID || !mesh.is_triangle_live(triangle) {
                        continue;
                    }
                    let points = corners.map(|site| vertices[site]);
                    if let Err(err) =
                        prove_triangle_angle_window_points(triangle, points, self, bounds)
                    {
                        interval_err = Some(err);
                        break;
                    }
                    let barycentre = CartesianPoint::new(
                        (points[0].x + points[1].x + points[2].x) / 3.0,
                        (points[0].y + points[1].y + points[2].y) / 3.0,
                        (points[0].z + points[1].z + points[2].z) / 3.0,
                    );
                    if let Some(center) =
                        earthmesh_mesh::spherical_circumcenter_from_barycenter(barycentre, points)
                    {
                        let equidistant_bad = !circumcentre_is_equidistant(center, points);
                        let norm = magnitude(center);
                        if norm > 0.0 {
                            cc_chunk[offset] = CartesianPoint::new(
                                center.x / norm,
                                center.y / norm,
                                center.z / norm,
                            );
                            st_chunk[offset] = u8::from(equidistant_bad);
                        } else {
                            st_chunk[offset] = if equidistant_bad { 4 } else { 3 };
                        }
                    } else {
                        st_chunk[offset] = 2;
                    }
                    if degenerate_err.is_none() {
                        match spherical_triangle_angle_cosines(points) {
                            Some(cosines) => {
                                any_angle = true;
                                for cos in cosines {
                                    min_cos = min_cos.min(cos);
                                    max_cos = max_cos.max(cos);
                                }
                            }
                            None => {
                                degenerate_err =
                                    Some(CertificateError::DegenerateTriangle { triangle });
                            }
                        }
                    }
                    if orientation_predicate_err.is_none() {
                        match orientation_on_sphere(points[0], points[1], points[2]) {
                            Ok(Sign::Positive) => {}
                            Ok(Sign::Negative | Sign::Zero) => orientation_errors += 1,
                            Err(e) => {
                                orientation_predicate_err =
                                    Some(CertificateError::GeometricPredicate(e.to_string()));
                            }
                        }
                    }
                    local_faces += 1;
                    let neighbours = neighbours_table[triangle];
                    for (corner, u) in corners.into_iter().enumerate() {
                        degrees[u].fetch_add(1, Ordering::Relaxed);
                        seeds[u].fetch_min(triangle, Ordering::Relaxed);
                        let other = neighbours[corner];
                        if other == 0 {
                            local_open += 1;
                            local_edges += 1;
                        } else if triangle < other {
                            local_edges += 1;
                        }
                        if delaunay_predicate_err.is_none() && other != 0 && triangle <= other {
                            let edge = [corners[(corner + 1) % 3], corners[(corner + 2) % 3]];
                            if let Some(d) =
                                triangles[other].iter().copied().find(|v| !edge.contains(v))
                            {
                                match in_circle_on_sphere(
                                    points[0],
                                    points[1],
                                    points[2],
                                    vertices[d],
                                ) {
                                    Ok(Sign::Positive) => local_delaunay += 1,
                                    Ok(Sign::Negative | Sign::Zero) => {}
                                    Err(e) => {
                                        delaunay_predicate_err = Some(
                                            CertificateError::GeometricPredicate(e.to_string()),
                                        );
                                    }
                                }
                            }
                        }
                    }
                }

                FusedTriangleAuditChunk {
                    interval_err,
                    degenerate_err,
                    min_cos,
                    max_cos,
                    any_angle,
                    orientation_predicate_err,
                    orientation_errors,
                    faces: local_faces,
                    edges: local_edges,
                    open_edges: local_open,
                    delaunay_predicate_err,
                    delaunay_violations: local_delaunay,
                }
            })
            .collect();

        let mut degenerate_err = None;
        let mut min_cos = f64::INFINITY;
        let mut max_cos = f64::NEG_INFINITY;
        let mut any_angle = false;
        let mut orientation_predicate_err = None;
        let mut orientation_errors = 0usize;
        let mut faces = 0usize;
        let mut edges = 0usize;
        let mut open_edges = 0usize;
        let mut delaunay_predicate_err = None;
        let mut delaunay_violations = 0usize;

        for chunk in chunks {
            if let Some(err) = chunk.interval_err {
                return Err(err);
            }
            if degenerate_err.is_none() {
                degenerate_err = chunk.degenerate_err;
            }
            if chunk.any_angle {
                any_angle = true;
                min_cos = min_cos.min(chunk.min_cos);
                max_cos = max_cos.max(chunk.max_cos);
            }
            if orientation_predicate_err.is_none() {
                orientation_predicate_err = chunk.orientation_predicate_err;
            }
            orientation_errors += chunk.orientation_errors;
            faces += chunk.faces;
            edges += chunk.edges;
            open_edges += chunk.open_edges;
            if delaunay_predicate_err.is_none() {
                delaunay_predicate_err = chunk.delaunay_predicate_err;
            }
            delaunay_violations += chunk.delaunay_violations;
        }

        if let Some(err) = degenerate_err {
            return Err(err);
        }
        let angles = if any_angle {
            AngleSummary {
                min: max_cos.acos().to_degrees(),
                max: min_cos.acos().to_degrees(),
            }
        } else {
            AngleSummary {
                min: f64::INFINITY,
                max: f64::NEG_INFINITY,
            }
        };
        if angles.min < self.min_angle_degrees || angles.max > self.max_angle_degrees {
            return Err(CertificateError::AngleOutOfRange {
                min_angle: angles.min,
                max_angle: angles.max,
            });
        }
        if let Some(err) = orientation_predicate_err {
            return Err(err);
        }
        if orientation_errors > 0 {
            return Err(CertificateError::GeometryGateResiduals(orientation_errors));
        }
        let topology = topology_from_degrees(mesh, &degrees, faces, edges, open_edges);
        check_topology(&topology)?;
        if let Some(err) = delaunay_predicate_err {
            return Err(err);
        }
        if delaunay_violations != 0 {
            return Err(CertificateError::Delaunay(delaunay_violations));
        }
        let dual =
            verify_dual_with_precomputed(mesh, &seeds, &circumcentres, &circumcentre_status)?;
        let report = GeometryCertificateReport {
            schema_version: CERTIFICATE_SCHEMA_VERSION,
            angle_contract_id,
            vertices: topology.vertices,
            edges: topology.edges,
            faces: topology.faces,
            euler: topology.euler,
            charge: topology.charge,
            min_angle_degrees: angles.min,
            max_angle_degrees: angles.max,
            angle_gate: None,
            open_edges: topology.open_edges,
            topology_errors: topology_error_count(&topology),
            degree_outside_window: topology.bad_degrees.len(),
            delaunay_violations,
            voronoi_cells: dual.cells,
            voronoi_invalid_cells: dual.invalid_cells,
            voronoi_reciprocal_errors: dual.reciprocal_errors,
        };
        report.require_geometry_gates()?;
        Ok(report)
    }

    /// `verify_geometry` for the mesh of a built region, open along the
    /// region's edge: `edge_sites` are the vertices there, whose fans are
    /// open and whose cells are settled by construction. Every face is proved
    /// as on the sphere; open edges must lie on the edge; the Euler
    /// characteristic must be the region's own; degrees and Voronoi cells are
    /// checked at every other vertex. Counts and the charge describe the
    /// region; the gates read `open_edges` as edges open inside it and
    /// `topology_errors` as a changed Euler characteristic.
    pub fn verify_geometry_within(
        &self,
        mesh: &MeshState,
        edge_sites: &BTreeSet<usize>,
        expected_euler: isize,
    ) -> Result<GeometryCertificateReport, CertificateError> {
        let angle_contract_id = self.angle_contract_id()?;
        prove_angle_window_with_outward_intervals(mesh, self)?;
        let angles = fast_angle_filter(mesh)?;
        if angles.min < self.min_angle_degrees || angles.max > self.max_angle_degrees {
            return Err(CertificateError::AngleOutOfRange {
                min_angle: angles.min,
                max_angle: angles.max,
            });
        }
        verify_face_orientations(mesh)?;
        let mut topology = topology(mesh);
        let n_verts = mesh.vertices().len();
        let mut is_edge = vec![false; n_verts];
        for &site in edge_sites {
            if site < n_verts {
                is_edge[site] = true;
            }
        }
        let inside_open_edges: usize = mesh
            .triangles()
            .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
            .enumerate()
            .map(|(chunk, triangles)| {
                let start = chunk * PARALLEL_AUDIT_CHUNK_SIZE;
                let mut count = 0usize;
                for (offset, &corners) in triangles.iter().enumerate() {
                    let triangle = start + offset;
                    if !mesh.is_triangle_live(triangle) {
                        continue;
                    }
                    for (corner, &other) in mesh.neighbours()[triangle].iter().enumerate() {
                        if other == 0 {
                            let a = corners[(corner + 1) % 3];
                            let b = corners[(corner + 2) % 3];
                            if !(is_edge.get(a).copied().unwrap_or(false)
                                && is_edge.get(b).copied().unwrap_or(false))
                            {
                                count += 1;
                            }
                        }
                    }
                }
                count
            })
            .sum();
        if inside_open_edges != 0 {
            return Err(CertificateError::OpenEdges(inside_open_edges));
        }
        if topology.euler != expected_euler {
            return Err(CertificateError::Euler(topology.euler));
        }
        topology
            .bad_degrees
            .retain(|(vertex, _)| !is_edge.get(*vertex).copied().unwrap_or(false));
        if let Some((vertex, degree)) = topology.bad_degrees.first().copied() {
            return Err(CertificateError::Degree { vertex, degree });
        }
        let delaunay_violations = delaunay_violations(mesh)?;
        if delaunay_violations != 0 {
            return Err(CertificateError::Delaunay(delaunay_violations));
        }
        let mut seeds = vec![None; n_verts];
        for triangle in mesh.active_triangle_slots() {
            for site in mesh.triangles()[triangle] {
                if !is_edge[site] {
                    seeds[site].get_or_insert(triangle);
                }
            }
        }
        let dual = verify_dual_within(mesh, &seeds)?;
        let report = GeometryCertificateReport {
            schema_version: CERTIFICATE_SCHEMA_VERSION,
            angle_contract_id,
            vertices: topology.vertices,
            edges: topology.edges,
            faces: topology.faces,
            euler: topology.euler,
            charge: topology.charge,
            min_angle_degrees: angles.min,
            max_angle_degrees: angles.max,
            angle_gate: None,
            open_edges: inside_open_edges,
            topology_errors: 0,
            degree_outside_window: topology.bad_degrees.len(),
            delaunay_violations,
            voronoi_cells: dual.cells,
            voronoi_invalid_cells: dual.invalid_cells,
            voronoi_reciprocal_errors: dual.reciprocal_errors,
        };
        report.require_geometry_gates()?;
        Ok(report)
    }

    /// Verifies `self` (internal geometry) once and reuses its topology,
    /// orientation, Delaunay, and dual checks to also verify `secondary`
    /// (final delivery) angle bounds on `mesh`.
    pub(crate) fn verify_geometry_pair(
        &self,
        secondary: &Certificate,
        mesh: &MeshState,
        within: Option<(&BTreeSet<usize>, isize)>,
    ) -> Result<(), String> {
        let report = match within {
            None => self.verify_geometry(mesh),
            Some((edge_sites, expected_euler)) => {
                self.verify_geometry_within(mesh, edge_sites, expected_euler)
            }
        }
        .map_err(|error| format!("internal geometry: {error:?}"))?;

        secondary
            .angle_contract_id()
            .and_then(|_| {
                prove_angle_window_with_outward_intervals(mesh, secondary)?;
                if report.min_angle_degrees < secondary.min_angle_degrees
                    || report.max_angle_degrees > secondary.max_angle_degrees
                {
                    return Err(CertificateError::AngleOutOfRange {
                        min_angle: report.min_angle_degrees,
                        max_angle: report.max_angle_degrees,
                    });
                }
                Ok(())
            })
            .map_err(|error| format!("final geometry: {error:?}"))
    }

    pub fn verify_geometry_region(
        &self,
        mesh: &MeshState,
        faces: &BTreeSet<usize>,
    ) -> Result<GeometryRegionCertificateReport, CertificateError> {
        self.verify_geometry_region_within(mesh, faces, &BTreeSet::new())
    }

    /// The same face proofs on an open region: only known edge sites skip
    /// closed-fan and dual-cell checks. Their incident edges remain audited.
    pub(crate) fn verify_geometry_region_within(
        &self,
        mesh: &MeshState,
        faces: &BTreeSet<usize>,
        edge_sites: &BTreeSet<usize>,
    ) -> Result<GeometryRegionCertificateReport, CertificateError> {
        if faces.is_empty() {
            return Err(CertificateError::CriterionNotCertifiable(
                "geometry region is empty".to_string(),
            ));
        }
        if let Some(&face) = faces.iter().find(|&&face| !mesh.is_triangle_live(face)) {
            return Err(CertificateError::CriterionNotCertifiable(format!(
                "geometry region contains inactive face {face}"
            )));
        }

        let interval_boxes = prove_angle_window_for_triangles(mesh, self, faces.iter().copied())?;
        let angles = angle_filter_for_triangles(mesh, faces.iter().copied())?;
        if angles.min < self.min_angle_degrees || angles.max > self.max_angle_degrees {
            return Err(CertificateError::AngleOutOfRange {
                min_angle: angles.min,
                max_angle: angles.max,
            });
        }

        let mut orientation_errors = 0;
        for &face in faces {
            let [a, b, c] = mesh.triangles()[face].map(|site| mesh.vertices()[site]);
            match orientation_on_sphere(a, b, c) {
                Ok(Sign::Positive) => {}
                Ok(Sign::Negative | Sign::Zero) => orientation_errors += 1,
                Err(e) => return Err(CertificateError::GeometricPredicate(e.to_string())),
            }
        }

        let mut sites = mesh.sites_touching(faces);
        let all_sites = sites.len();
        if !edge_sites.is_empty() {
            sites.retain(|site, _| !edge_sites.contains(site));
        }
        let degree_outside_window = local_degree_errors(mesh, &sites)?;
        // Open fans cannot drive the local edge walk, including edges whose
        // two ends both lie on the region boundary.
        let delaunay_violations = if sites.len() == all_sites {
            local_delaunay_violations(mesh, &sites)?
        } else {
            delaunay_violations(mesh)?
        };
        let dual = verify_dual_sites(mesh, &sites)?;
        let report = GeometryRegionCertificateReport {
            faces: faces.len(),
            sites: sites.len(),
            edges: local_incident_edges(mesh, &sites)?.len(),
            interval_boxes,
            min_angle_degrees: angles.min,
            max_angle_degrees: angles.max,
            orientation_errors,
            degree_outside_window,
            delaunay_violations,
            voronoi_cells: dual.cells,
            voronoi_invalid_cells: dual.invalid_cells,
            voronoi_reciprocal_errors: dual.reciprocal_errors,
        };
        report.require_geometry_gates()?;
        Ok(report)
    }

    pub(crate) fn geometry_region_passes(&self, mesh: &MeshState, faces: &BTreeSet<usize>) -> bool {
        self.geometry_penalty_for_region(
            mesh,
            faces,
            self.min_angle_degrees,
            self.max_angle_degrees,
            None,
        ) == Some(0.0)
    }

    pub(crate) fn geometry_region_passes_within(
        &self,
        mesh: &MeshState,
        faces: &BTreeSet<usize>,
        edge_sites: &BTreeSet<usize>,
    ) -> bool {
        self.geometry_penalty_for_region(
            mesh,
            faces,
            self.min_angle_degrees,
            self.max_angle_degrees,
            Some(edge_sites),
        ) == Some(0.0)
    }

    pub(crate) fn geometry_penalty_in(
        &self,
        mesh: &MeshState,
        faces: &BTreeSet<usize>,
    ) -> Option<f64> {
        self.geometry_penalty_for_region(
            mesh,
            faces,
            self.min_angle_degrees + GEOMETRY_INTERIOR_MARGIN_DEGREES,
            self.max_angle_degrees - GEOMETRY_INTERIOR_MARGIN_DEGREES,
            None,
        )
    }

    /// `geometry_region_passes` for an elastic solve's guard faces, whose
    /// degree half (`region_degrees_pass`) is known: degrees are topology,
    /// fixed while the solve moves vertices. The angle half runs in parallel.
    pub(crate) fn geometry_region_passes_with(
        &self,
        mesh: &MeshState,
        faces: &[usize],
        degrees_pass: bool,
    ) -> bool {
        degrees_pass
            && region_angles_pass(mesh, faces, self.min_angle_degrees, self.max_angle_degrees)
    }

    /// Whether `geometry_penalty_in` comes out exactly zero, likewise.
    pub(crate) fn geometry_interior_passes_with(
        &self,
        mesh: &MeshState,
        faces: &[usize],
        degrees_pass: bool,
    ) -> bool {
        degrees_pass
            && region_angles_pass(
                mesh,
                faces,
                self.min_angle_degrees + GEOMETRY_INTERIOR_MARGIN_DEGREES,
                self.max_angle_degrees - GEOMETRY_INTERIOR_MARGIN_DEGREES,
            )
    }

    fn geometry_penalty_for_region(
        &self,
        mesh: &MeshState,
        faces: &BTreeSet<usize>,
        minimum_angle: f64,
        maximum_angle: f64,
        edge_sites: Option<&BTreeSet<usize>>,
    ) -> Option<f64> {
        let mut penalty = 0.0;
        let mut seeds = Vec::with_capacity(faces.len().saturating_mul(3));
        for &triangle in faces {
            if !mesh.is_triangle_live(triangle) {
                continue;
            }
            let corners = mesh.triangles()[triangle];
            for vertex in corners {
                seeds.push((vertex, triangle));
            }
            for angle in spherical_triangle_angles(corners.map(|vertex| mesh.vertices()[vertex]))? {
                let violation = (minimum_angle - angle)
                    .max(0.0)
                    .max((angle - maximum_angle).max(0.0));
                penalty += violation * violation;
            }
        }
        seeds.sort_unstable_by_key(|&(site, _)| site);
        seeds.dedup_by_key(|(site, _)| *site);
        for (site, seed) in seeds {
            if edge_sites.is_some_and(|edge| edge.contains(&site)) {
                continue;
            }
            let degree = mesh.triangle_fan_from(site, seed).ok()?.len();
            let violation = 5usize.saturating_sub(degree).max(degree.saturating_sub(7));
            penalty += 10_000.0 * (violation * violation) as f64;
        }
        Some(penalty)
    }
}

/// Whether the angle terms of `Certificate::geometry_penalty_for_region`
/// over `faces` sum to exactly zero: every live face's angles found, and
/// each angle's squared violation of the window zero. A sum of non-negative
/// terms is zero exactly when every term is, so the faces are tested in
/// parallel, each with the expression the sum adds.
fn region_angles_pass(mesh: &MeshState, faces: &[usize], minimum: f64, maximum: f64) -> bool {
    faces.par_iter().all(|&face| {
        !mesh.is_triangle_live(face)
            || spherical_triangle_angles(
                mesh.triangles()[face].map(|vertex| mesh.vertices()[vertex]),
            )
            .is_some_and(|angles| {
                angles.iter().all(|&angle| {
                    let violation = (minimum - angle).max(0.0).max((angle - maximum).max(0.0));
                    violation * violation == 0.0
                })
            })
    })
}

/// Whether the degree terms of `Certificate::geometry_penalty_for_region`
/// over `faces` sum to exactly zero: every vertex of a live face has a
/// closed fan (`triangle_fan_from`, whatever face it starts from) of five
/// to seven triangles, except at known regional edge sites. Topology alone.
pub(crate) fn region_degrees_pass(
    mesh: &MeshState,
    faces: &[usize],
    edge_sites: &BTreeSet<usize>,
) -> bool {
    let mut seeds = BTreeMap::<usize, usize>::new();
    for &face in faces {
        if mesh.is_triangle_live(face) {
            for vertex in mesh.triangles()[face] {
                seeds.entry(vertex).or_insert(face);
            }
        }
    }
    seeds.into_par_iter().all(|(site, seed)| {
        edge_sites.contains(&site)
            || mesh
                .triangle_fan_from(site, seed)
                .is_ok_and(|fan| (5..=7).contains(&fan.len()))
    })
}

#[derive(Debug, Clone, PartialEq)]
pub struct AngleGateReport {
    pub subdivision: usize,
    /// Diagnostic only; the proof does not depend on these scanned extrema.
    pub observed_min_degrees: f64,
    pub observed_max_degrees: f64,
    pub proof_method: &'static str,
}

/// A mother is admitted by its proof alone. Until 2026-10 a curated table of
/// 25 subdivisions stood in front of it, grown by need from 11; the same
/// certificates pass every n from 1 to 200 and every one sampled up to 1000,
/// at 54.0-72.0 degrees, so the table only turned away mothers that were
/// never tried -- NXP 32 among them (guide 11.100).
struct MotherAngleGate;

impl MotherAngleGate {
    fn verify(
        n: usize,
        mesh: &MeshState,
        certificate: &Certificate,
    ) -> Result<AngleGateReport, CertificateError> {
        prove_angle_window_with_outward_intervals(mesh, certificate)?;
        let angles = fast_angle_filter(mesh)?;
        let report = AngleGateReport {
            subdivision: n,
            observed_min_degrees: angles.min,
            observed_max_degrees: angles.max,
            proof_method: "runtime outward interval threshold proof",
        };
        Ok(report)
    }
}

#[derive(Clone, Copy)]
struct IntervalPoint {
    x: Interval,
    y: Interval,
    z: Interval,
}

impl IntervalPoint {
    fn exact(point: CartesianPoint) -> Self {
        Self {
            x: Interval::point(point.x),
            y: Interval::point(point.y),
            z: Interval::point(point.z),
        }
    }

    fn scaled(self, scale: Interval) -> Self {
        Self {
            x: self.x.mul_out(scale),
            y: self.y.mul_out(scale),
            z: self.z.mul_out(scale),
        }
    }

    fn sub(self, rhs: Self) -> Self {
        Self {
            x: self.x.sub_out(rhs.x),
            y: self.y.sub_out(rhs.y),
            z: self.z.sub_out(rhs.z),
        }
    }

    fn dot(self, rhs: Self) -> Interval {
        self.x
            .mul_out(rhs.x)
            .add_out(self.y.mul_out(rhs.y))
            .add_out(self.z.mul_out(rhs.z))
    }
}

fn prove_angle_window_with_outward_intervals(
    mesh: &MeshState,
    certificate: &Certificate,
) -> Result<(), CertificateError> {
    let bounds = interval_angle_bounds(certificate)?;
    let chunks: Vec<Result<(), CertificateError>> = mesh
        .triangles()
        .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
        .enumerate()
        .map(|(chunk, triangles)| {
            let start = chunk * PARALLEL_AUDIT_CHUNK_SIZE;
            for offset in 0..triangles.len() {
                let triangle = start + offset;
                if mesh.is_triangle_live(triangle) {
                    prove_triangle_angle_window(mesh, triangle, certificate, bounds)?;
                }
            }
            Ok(())
        })
        .collect();
    // Indexed collection plus ordered error propagation preserves the serial
    // contract: the lowest failing triangle/corner is still reported.
    for chunk in chunks {
        chunk?;
    }
    Ok(())
}

fn prove_angle_window_for_triangles(
    mesh: &MeshState,
    certificate: &Certificate,
    triangles: impl IntoIterator<Item = usize>,
) -> Result<usize, CertificateError> {
    // Decimal constants are deliberately inside/outside the true cosine
    // values, respectively. This avoids relying on libm trigonometric
    // rounding inside the proof; only IEEE-754 +,-,* and nextafter widening
    // participate in the interval comparisons.
    let bounds = interval_angle_bounds(certificate)?;
    let mut interval_boxes = 0;
    for triangle in triangles {
        prove_triangle_angle_window(mesh, triangle, certificate, bounds)?;
        interval_boxes += 3;
    }
    Ok(interval_boxes)
}

#[derive(Clone, Copy)]
struct IntervalAngleBounds {
    min_cos_sq_lower: f64,
    max_cos_sq_upper: f64,
}

fn interval_angle_bounds(
    certificate: &Certificate,
) -> Result<IntervalAngleBounds, CertificateError> {
    let (min_angle_cos_lower, max_angle_cos_upper) = outward_interval_thresholds(certificate)?;
    Ok(IntervalAngleBounds {
        min_cos_sq_lower: next_down(min_angle_cos_lower * min_angle_cos_lower),
        max_cos_sq_upper: next_up(max_angle_cos_upper * max_angle_cos_upper),
    })
}

fn prove_triangle_angle_window(
    mesh: &MeshState,
    triangle: usize,
    certificate: &Certificate,
    bounds: IntervalAngleBounds,
) -> Result<(), CertificateError> {
    let corners = mesh.triangles()[triangle].map(|site| mesh.vertices()[site]);
    prove_triangle_angle_window_points(triangle, corners, certificate, bounds)
}

fn prove_triangle_angle_window_points(
    triangle: usize,
    corners: [CartesianPoint; 3],
    certificate: &Certificate,
    bounds: IntervalAngleBounds,
) -> Result<(), CertificateError> {
    for corner in 0..3 {
        let a = IntervalPoint::exact(corners[corner]);
        let b = IntervalPoint::exact(corners[(corner + 1) % 3]);
        let c = IntervalPoint::exact(corners[(corner + 2) % 3]);
        let aa = a.dot(a);
        let tangent_b = b.scaled(aa).sub(a.scaled(a.dot(b)));
        let tangent_c = c.scaled(aa).sub(a.scaled(a.dot(c)));
        let dot = tangent_b.dot(tangent_c);
        let norm_b_sq = tangent_b.dot(tangent_b);
        let norm_c_sq = tangent_c.dot(tangent_c);
        if dot.lo <= 0.0 || norm_b_sq.lo <= 0.0 || norm_c_sq.lo <= 0.0 {
            return Err(CertificateError::CriterionNotCertifiable(format!(
                "triangle {triangle} corner {corner} has an interval crossing a degenerate or non-acute angle"
            )));
        }
        let dot_sq_lower = next_down(dot.lo * dot.lo);
        let dot_sq_upper = next_up(dot.hi * dot.hi);
        let norms_lower = next_down(norm_b_sq.lo * norm_c_sq.lo);
        let norms_upper = next_up(norm_b_sq.hi * norm_c_sq.hi);
        let minimum_angle_rhs = next_down(bounds.min_cos_sq_lower * norms_lower);
        let maximum_angle_rhs = next_up(bounds.max_cos_sq_upper * norms_upper);
        if dot_sq_upper > minimum_angle_rhs || dot_sq_lower < maximum_angle_rhs {
            return Err(CertificateError::CriterionNotCertifiable(format!(
                "triangle {triangle} corner {corner} interval cannot prove the [{}, {}] degree window",
                certificate.min_angle_degrees, certificate.max_angle_degrees
            )));
        }
    }
    Ok(())
}

fn outward_interval_thresholds(certificate: &Certificate) -> Result<(f64, f64), CertificateError> {
    match (certificate.min_angle_degrees, certificate.max_angle_degrees) {
        (40.0, 80.0) => Ok((0.766_044_443_118, 0.173_648_177_667)),
        (40.2, 79.8) => Ok((0.763_796_028_634, 0.177_084_740_320)),
        (38.0, 82.0) => Ok((0.788_010_753_606, 0.139_173_100_961)),
        (38.2, 81.8) => Ok((0.785_856_893_175, 0.142_628_933_706)),
        _ => Err(CertificateError::CriterionNotCertifiable(format!(
            "no outward interval threshold constants for [{}, {}] degrees",
            certificate.min_angle_degrees, certificate.max_angle_degrees
        ))),
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct GeometryRegionCertificateReport {
    pub faces: usize,
    pub sites: usize,
    pub edges: usize,
    pub interval_boxes: usize,
    pub min_angle_degrees: f64,
    pub max_angle_degrees: f64,
    pub orientation_errors: usize,
    pub degree_outside_window: usize,
    pub delaunay_violations: usize,
    pub voronoi_cells: usize,
    pub voronoi_invalid_cells: usize,
    pub voronoi_reciprocal_errors: usize,
}

impl GeometryRegionCertificateReport {
    pub fn require_geometry_gates(&self) -> Result<(), CertificateError> {
        let failed = self.orientation_errors
            + self.degree_outside_window
            + self.delaunay_violations
            + self.voronoi_invalid_cells
            + self.voronoi_reciprocal_errors;
        if failed == 0 {
            Ok(())
        } else {
            Err(CertificateError::GeometryGateResiduals(failed))
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct GeometryCertificateReport {
    pub schema_version: u32,
    pub angle_contract_id: AngleContractId,
    pub vertices: usize,
    pub edges: usize,
    pub faces: usize,
    pub euler: isize,
    pub charge: isize,
    pub min_angle_degrees: f64,
    pub max_angle_degrees: f64,
    pub angle_gate: Option<AngleGateReport>,
    pub open_edges: usize,
    pub topology_errors: usize,
    pub degree_outside_window: usize,
    pub delaunay_violations: usize,
    pub voronoi_cells: usize,
    pub voronoi_invalid_cells: usize,
    pub voronoi_reciprocal_errors: usize,
}

impl GeometryCertificateReport {
    pub fn into_final(
        self,
        evidence: FinalCertificationEvidence,
    ) -> Result<FinalCertificateReport, CertificateError> {
        let report = FinalCertificateReport {
            geometry: self,
            physical_residuals: evidence.physical_residuals,
            balance_residuals: evidence.balance_residuals,
            remap_closure_errors: evidence.remap_closure_errors,
        };
        report.require_final_gates()?;
        Ok(report)
    }

    pub fn require_geometry_gates(&self) -> Result<(), CertificateError> {
        let failed = self.open_edges
            + self.topology_errors
            + self.degree_outside_window
            + self.delaunay_violations
            + self.voronoi_invalid_cells
            + self.voronoi_reciprocal_errors;
        if failed == 0 {
            Ok(())
        } else {
            Err(CertificateError::GeometryGateResiduals(failed))
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub struct FinalCertificateReport {
    pub geometry: GeometryCertificateReport,
    pub physical_residuals: usize,
    pub balance_residuals: usize,
    pub remap_closure_errors: usize,
}

impl FinalCertificateReport {
    pub fn require_final_gates(&self) -> Result<(), CertificateError> {
        self.geometry.require_geometry_gates()?;
        let failed = self.physical_residuals + self.balance_residuals + self.remap_closure_errors;
        if failed == 0 {
            Ok(())
        } else {
            Err(CertificateError::FinalGateResiduals(failed))
        }
    }
}

pub type CertificateReport = GeometryCertificateReport;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PhysicalCertificate {
    residuals: usize,
}

impl PhysicalCertificate {
    pub fn certify_uniform_level(
        required_levels: &[usize],
        delivered_level: usize,
    ) -> Result<Self, CertificateError> {
        let residuals = required_levels
            .iter()
            .filter(|&&required| delivered_level < required)
            .count();
        if residuals == 0 {
            Ok(Self { residuals })
        } else {
            Err(CertificateError::PhysicalResiduals(residuals))
        }
    }

    pub fn residuals(&self) -> usize {
        self.residuals
    }

    pub fn from_final_cells(
        report: &crate::requirement::FinalCellRequirementReport,
    ) -> Result<Self, CertificateError> {
        let residuals = report.physical_residuals();
        if residuals == 0 {
            Ok(Self { residuals })
        } else {
            Err(CertificateError::PhysicalResiduals(residuals))
        }
    }
}

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct BalanceCertificate {
    residuals: usize,
}

impl BalanceCertificate {
    pub fn certify_levels_cover_envelope(
        delivered_levels: &[usize],
        envelope: &[usize],
    ) -> Result<Self, CertificateError> {
        if delivered_levels.len() != envelope.len() {
            return Err(CertificateError::BalanceResiduals(
                delivered_levels.len().abs_diff(envelope.len()),
            ));
        }
        let residuals = delivered_levels
            .iter()
            .zip(envelope)
            .filter(|&(&delivered, &required)| delivered < required)
            .count();
        if residuals == 0 {
            Ok(Self { residuals })
        } else {
            Err(CertificateError::BalanceResiduals(residuals))
        }
    }

    pub fn residuals(&self) -> usize {
        self.residuals
    }

    pub fn from_final_cells(
        report: &crate::requirement::FinalCellRequirementReport,
    ) -> Result<Self, CertificateError> {
        let residuals = report.balance_residuals();
        if residuals == 0 {
            Ok(Self { residuals })
        } else {
            Err(CertificateError::BalanceResiduals(residuals))
        }
    }
}

#[derive(Debug, Clone, PartialEq)]
pub enum CertificateError {
    DegenerateTriangle { triangle: usize },
    AngleOutOfRange { min_angle: f64, max_angle: f64 },
    CriterionNotCertifiable(String),
    GeometryGateResiduals(usize),
    FinalGateResiduals(usize),
    PhysicalResiduals(usize),
    BalanceResiduals(usize),
    RemapRows { expected: usize, actual: usize },
    EvidenceMeshMismatch,
    OpenEdges(usize),
    Euler(isize),
    Charge(isize),
    Degree { vertex: usize, degree: usize },
    Delaunay(usize),
    GeometricPredicate(String),
    Dual(String),
}

impl std::fmt::Display for CertificateError {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        match self {
            Self::DegenerateTriangle { triangle } => write!(f, "triangle {triangle} is degenerate"),
            Self::AngleOutOfRange {
                min_angle,
                max_angle,
            } => write!(
                f,
                "triangle angles [{min_angle}, {max_angle}] are outside the certificate window"
            ),
            Self::CriterionNotCertifiable(reason) => f.write_str(reason),
            Self::GeometryGateResiduals(n) => write!(f, "geometry certificate has {n} residuals"),
            Self::FinalGateResiduals(n) => {
                write!(f, "final certificate has {n} hard-gate residuals")
            }
            Self::PhysicalResiduals(n) => write!(f, "physical certificate has {n} residuals"),
            Self::BalanceResiduals(n) => write!(f, "balance certificate has {n} residuals"),
            Self::RemapRows { expected, actual } => write!(
                f,
                "remap has {actual} target rows, but the certified Voronoi mesh has {expected} cells"
            ),
            Self::EvidenceMeshMismatch => {
                f.write_str("final-cell/remap evidence targets a different mesh")
            }
            Self::OpenEdges(n) => write!(f, "mesh has {n} open directed edges"),
            Self::Euler(v) => write!(f, "Euler characteristic is {v}, not 2"),
            Self::Charge(v) => write!(f, "degree charge is {v}, not 12"),
            Self::Degree { vertex, degree } => {
                write!(f, "vertex {vertex} has degree {degree}, outside 5..=7")
            }
            Self::Delaunay(n) => write!(f, "mesh has {n} spherical Delaunay violations"),
            Self::GeometricPredicate(e) | Self::Dual(e) => f.write_str(e),
        }
    }
}
impl std::error::Error for CertificateError {}

struct FusedTriangleAuditChunk {
    interval_err: Option<CertificateError>,
    degenerate_err: Option<CertificateError>,
    min_cos: f64,
    max_cos: f64,
    any_angle: bool,
    orientation_predicate_err: Option<CertificateError>,
    orientation_errors: usize,
    faces: usize,
    edges: usize,
    open_edges: usize,
    delaunay_predicate_err: Option<CertificateError>,
    delaunay_violations: usize,
}

struct Topology {
    vertices: usize,
    edges: usize,
    faces: usize,
    euler: isize,
    charge: isize,
    open_edges: usize,
    bad_degrees: Vec<(usize, usize)>,
}

fn check_topology(topology: &Topology) -> Result<(), CertificateError> {
    if topology.open_edges != 0 {
        return Err(CertificateError::OpenEdges(topology.open_edges));
    }
    if topology.euler != 2 {
        return Err(CertificateError::Euler(topology.euler));
    }
    if topology.charge != 12 {
        return Err(CertificateError::Charge(topology.charge));
    }
    if let Some((vertex, degree)) = topology.bad_degrees.first().copied() {
        return Err(CertificateError::Degree { vertex, degree });
    }
    Ok(())
}

fn topology_error_count(topology: &Topology) -> usize {
    usize::from(topology.open_edges != 0 || topology.euler != 2 || topology.charge != 12)
}

fn topology(mesh: &MeshState) -> Topology {
    let degrees: Vec<AtomicU32> = (0..mesh.vertices().len())
        .into_par_iter()
        .map(|_| AtomicU32::new(0))
        .collect();
    let (faces, edge_count, open_edges) = mesh
        .triangles()
        .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
        .enumerate()
        .map(|(chunk_idx, chunk)| {
            let base = chunk_idx * PARALLEL_AUDIT_CHUNK_SIZE;
            let mut local_faces = 0usize;
            let mut local_edges = 0usize;
            let mut local_open = 0usize;
            for (offset, &[a, b, c]) in chunk.iter().enumerate() {
                let triangle = base + offset;
                if triangle < MESH_STATE_FIRST_ID || !mesh.is_triangle_live(triangle) {
                    continue;
                }
                local_faces += 1;
                let neighbours = mesh.neighbours()[triangle];
                for (corner, u) in [a, b, c].into_iter().enumerate() {
                    degrees[u].fetch_add(1, Ordering::Relaxed);
                    let other = neighbours[corner];
                    if other == 0 {
                        local_open += 1;
                        local_edges += 1;
                    } else if triangle < other {
                        local_edges += 1;
                    }
                }
            }
            (local_faces, local_edges, local_open)
        })
        .reduce(
            || (0usize, 0usize, 0usize),
            |acc, item| (acc.0 + item.0, acc.1 + item.1, acc.2 + item.2),
        );
    topology_from_degrees(mesh, &degrees, faces, edge_count, open_edges)
}

fn topology_from_degrees(
    mesh: &MeshState,
    degrees: &[AtomicU32],
    faces: usize,
    edge_count: usize,
    open_edges: usize,
) -> Topology {
    let degree_chunks: Vec<(isize, Vec<(usize, usize)>)> = degrees
        .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
        .enumerate()
        .map(|(chunk_idx, chunk)| {
            let base = chunk_idx * PARALLEL_AUDIT_CHUNK_SIZE;
            let mut local_charge = 0isize;
            let mut local_bad = Vec::new();
            for (offset, cell_deg) in chunk.iter().enumerate() {
                let d = cell_deg.load(Ordering::Relaxed) as usize;
                if d != 0 {
                    local_charge += 6isize - d as isize;
                    if !(5..=7).contains(&d) {
                        local_bad.push((base + offset, d));
                    }
                }
            }
            (local_charge, local_bad)
        })
        .collect();
    let mut charge = 0isize;
    let mut bad_degrees = Vec::new();
    for (local_charge, local_bad) in degree_chunks {
        charge += local_charge;
        bad_degrees.extend(local_bad);
    }

    let vertices = mesh.vertex_count();
    Topology {
        vertices,
        edges: edge_count,
        faces,
        euler: vertices as isize - edge_count as isize + faces as isize,
        charge,
        open_edges,
        bad_degrees,
    }
}

#[derive(Clone, Copy)]
struct AngleSummary {
    min: f64,
    max: f64,
}

fn fast_angle_filter(mesh: &MeshState) -> Result<AngleSummary, CertificateError> {
    let chunks: Vec<Result<AngleSummary, CertificateError>> = mesh
        .triangles()
        .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
        .enumerate()
        .map(|(chunk, triangles)| {
            angle_summary_for_range(mesh, chunk * PARALLEL_AUDIT_CHUNK_SIZE, triangles.len())
        })
        .collect();
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    for chunk in chunks {
        let chunk = chunk?;
        min = min.min(chunk.min);
        max = max.max(chunk.max);
    }
    Ok(AngleSummary { min, max })
}

fn angle_summary_for_range(
    mesh: &MeshState,
    start: usize,
    len: usize,
) -> Result<AngleSummary, CertificateError> {
    let mut min_cos = f64::INFINITY;
    let mut max_cos = f64::NEG_INFINITY;
    let mut any = false;
    for triangle in start..start + len {
        if !mesh.is_triangle_live(triangle) {
            continue;
        }
        let corners = mesh.triangles()[triangle];
        let cosines = spherical_triangle_angle_cosines(corners.map(|v| mesh.vertices()[v]))
            .ok_or(CertificateError::DegenerateTriangle { triangle })?;
        any = true;
        for cos in cosines {
            min_cos = min_cos.min(cos);
            max_cos = max_cos.max(cos);
        }
    }
    if any {
        Ok(AngleSummary {
            min: max_cos.acos().to_degrees(),
            max: min_cos.acos().to_degrees(),
        })
    } else {
        Ok(AngleSummary {
            min: f64::INFINITY,
            max: f64::NEG_INFINITY,
        })
    }
}

fn angle_filter_for_triangles(
    mesh: &MeshState,
    triangles: impl IntoIterator<Item = usize>,
) -> Result<AngleSummary, CertificateError> {
    let mut min = f64::INFINITY;
    let mut max = f64::NEG_INFINITY;
    for triangle in triangles {
        let corners = mesh.triangles()[triangle];
        let angles = spherical_triangle_angles(corners.map(|v| mesh.vertices()[v]))
            .ok_or(CertificateError::DegenerateTriangle { triangle })?;
        for angle in angles {
            min = min.min(angle);
            max = max.max(angle);
        }
    }
    Ok(AngleSummary { min, max })
}

fn local_degree_errors(
    mesh: &MeshState,
    sites: &BTreeMap<usize, usize>,
) -> Result<usize, CertificateError> {
    let mut errors = 0;
    for (&site, &seed) in sites {
        let degree = mesh
            .triangle_fan_from(site, seed)
            .map_err(|e| CertificateError::Dual(e.to_string()))?
            .len();
        if !(5..=7).contains(&degree) {
            errors += 1;
        }
    }
    Ok(errors)
}

fn local_incident_edges(
    mesh: &MeshState,
    sites: &BTreeMap<usize, usize>,
) -> Result<BTreeSet<(usize, usize)>, CertificateError> {
    let mut edges = BTreeSet::new();
    for (&site, &seed) in sites {
        for triangle in mesh
            .triangle_fan_from(site, seed)
            .map_err(|e| CertificateError::Dual(e.to_string()))?
        {
            for &other in &mesh.triangles()[triangle] {
                if other != site {
                    edges.insert(if site < other {
                        (site, other)
                    } else {
                        (other, site)
                    });
                }
            }
        }
    }
    Ok(edges)
}

fn local_delaunay_violations(
    mesh: &MeshState,
    sites: &BTreeMap<usize, usize>,
) -> Result<usize, CertificateError> {
    let mut checked = BTreeSet::new();
    let mut violations = 0;
    for (&site, &seed) in sites {
        for triangle in mesh
            .triangle_fan_from(site, seed)
            .map_err(|e| CertificateError::Dual(e.to_string()))?
        {
            let tri = mesh.triangles()[triangle];
            for corner in 0..3 {
                let other = mesh.neighbours()[triangle][corner];
                if other == 0 || !mesh.is_triangle_live(other) {
                    continue;
                }
                let edge = [tri[(corner + 1) % 3], tri[(corner + 2) % 3]];
                if !edge.contains(&site) {
                    continue;
                }
                let key = if edge[0] < edge[1] {
                    (edge[0], edge[1])
                } else {
                    (edge[1], edge[0])
                };
                if !checked.insert(key) {
                    continue;
                }
                let opposite = mesh.triangles()[other]
                    .iter()
                    .copied()
                    .find(|v| !edge.contains(v));
                if let Some(d) = opposite {
                    match in_circle_on_sphere(
                        mesh.vertices()[tri[0]],
                        mesh.vertices()[tri[1]],
                        mesh.vertices()[tri[2]],
                        mesh.vertices()[d],
                    ) {
                        Ok(Sign::Positive) => violations += 1,
                        Ok(Sign::Negative | Sign::Zero) => {}
                        Err(e) => return Err(CertificateError::GeometricPredicate(e.to_string())),
                    }
                }
            }
        }
    }
    Ok(violations)
}

fn verify_dual_sites(
    mesh: &MeshState,
    sites: &BTreeMap<usize, usize>,
) -> Result<DualReport, CertificateError> {
    let mut invalid_cells = 0;
    let mut reciprocal_errors = 0;
    for (&site, &seed) in sites {
        let (invalid, reciprocal) = audit_dual_site(mesh, site, seed)?;
        invalid_cells += invalid;
        reciprocal_errors += reciprocal;
    }
    if invalid_cells != 0 || reciprocal_errors != 0 {
        return Err(CertificateError::Dual(format!(
            "invalid Voronoi cells={invalid_cells}, reciprocal errors={reciprocal_errors}"
        )));
    }
    Ok(DualReport {
        cells: sites.len(),
        invalid_cells,
        reciprocal_errors,
    })
}

fn audit_dual_site(
    mesh: &MeshState,
    site: usize,
    seed: usize,
) -> Result<(usize, usize), CertificateError> {
    let cell = mesh
        .voronoi_cell_from(site, seed)
        .map_err(|e| CertificateError::Dual(e.to_string()))?;
    let invalid = usize::from(
        !(5..=7).contains(&cell.degree())
            || cell.area_on_unit_sphere().unwrap_or(0.0) <= 0.0
            || !voronoi_cell_is_convex_and_contains_site(mesh, &cell),
    );
    let mut reciprocal = 0usize;
    for (&triangle, &center) in cell.triangles.iter().zip(&cell.corners) {
        if !mesh.triangles()[triangle].contains(&site) {
            reciprocal += 1;
        }
        let corners = mesh.triangles()[triangle].map(|p| mesh.vertices()[p]);
        if !circumcentre_is_equidistant(center, corners) {
            reciprocal += 1;
        }
    }
    Ok((invalid, reciprocal))
}

fn delaunay_violations(mesh: &MeshState) -> Result<usize, CertificateError> {
    let chunks: Vec<Result<usize, CertificateError>> = mesh
        .triangles()
        .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
        .enumerate()
        .map(|(chunk, triangles)| {
            delaunay_violations_for_range(mesh, chunk * PARALLEL_AUDIT_CHUNK_SIZE, triangles.len())
        })
        .collect();
    let mut violations = 0;
    for chunk in chunks {
        violations += chunk?;
    }
    Ok(violations)
}

fn delaunay_violations_for_range(
    mesh: &MeshState,
    start: usize,
    len: usize,
) -> Result<usize, CertificateError> {
    let mut violations = 0;
    for triangle in start..start + len {
        if !mesh.is_triangle_live(triangle) {
            continue;
        }
        let tri = mesh.triangles()[triangle];
        for corner in 0..3 {
            let other = mesh.neighbours()[triangle][corner];
            if other == 0 || triangle > other {
                continue;
            }
            let edge = [tri[(corner + 1) % 3], tri[(corner + 2) % 3]];
            let opposite = mesh.triangles()[other]
                .iter()
                .copied()
                .find(|v| !edge.contains(v));
            if let Some(d) = opposite {
                match in_circle_on_sphere(
                    mesh.vertices()[tri[0]],
                    mesh.vertices()[tri[1]],
                    mesh.vertices()[tri[2]],
                    mesh.vertices()[d],
                ) {
                    Ok(Sign::Positive) => violations += 1,
                    Ok(Sign::Negative | Sign::Zero) => {}
                    Err(e) => return Err(CertificateError::GeometricPredicate(e.to_string())),
                }
            }
        }
    }
    Ok(violations)
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
struct DualReport {
    cells: usize,
    invalid_cells: usize,
    reciprocal_errors: usize,
}

fn verify_dual(mesh: &MeshState) -> Result<DualReport, CertificateError> {
    let seeds: Vec<AtomicUsize> = (0..mesh.vertices().len())
        .into_par_iter()
        .map(|_| AtomicUsize::new(usize::MAX))
        .collect();
    mesh.triangles()
        .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
        .enumerate()
        .for_each(|(chunk_idx, chunk)| {
            let base = chunk_idx * PARALLEL_AUDIT_CHUNK_SIZE;
            for (offset, &sites) in chunk.iter().enumerate() {
                let triangle = base + offset;
                if triangle < MESH_STATE_FIRST_ID || !mesh.is_triangle_live(triangle) {
                    continue;
                }
                for site in sites {
                    seeds[site].fetch_min(triangle, Ordering::Relaxed);
                }
            }
        });

    verify_dual_with_seeds(mesh, &seeds)
}

fn verify_dual_with_precomputed(
    mesh: &MeshState,
    seeds: &[AtomicUsize],
    circumcentres: &[CartesianPoint],
    circumcentre_status: &[u8],
) -> Result<DualReport, CertificateError> {
    let chunks: Vec<Result<DualReport, CertificateError>> = mesh
        .vertices()
        .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
        .enumerate()
        .map(|(chunk, vertices)| {
            let start = chunk * PARALLEL_AUDIT_CHUNK_SIZE;
            let mut report = DualReport::default();
            let mut triangles = Vec::with_capacity(8);
            let mut unit_corners = Vec::with_capacity(8);
            for (offset, seed) in seeds[start..start + vertices.len()].iter().enumerate() {
                let site = start + offset;
                if !mesh.is_vertex_live(site) {
                    continue;
                }
                let seed = seed.load(Ordering::Relaxed);
                if seed == usize::MAX {
                    return Err(CertificateError::Dual(format!(
                        "site {site} is in no triangle"
                    )));
                }
                mesh.triangle_fan_into(site, seed, &mut triangles)
                    .map_err(|e| CertificateError::Dual(e.to_string()))?;
                if let Some((min_pos, _)) = triangles.iter().enumerate().min_by_key(|(_, &t)| t) {
                    triangles.rotate_left(min_pos);
                }
                unit_corners.clear();
                let mut any_zero_norm = false;
                let mut reciprocal = 0usize;
                for &triangle in &triangles {
                    let st = circumcentre_status[triangle];
                    if st == 2 {
                        return Err(CertificateError::Dual(
                            earthmesh_mesh::VoronoiError::CircumcentreUndefined { triangle }
                                .to_string(),
                        ));
                    }
                    if st == 3 || st == 4 {
                        any_zero_norm = true;
                    }
                    unit_corners.push(circumcentres[triangle]);
                    if !mesh.triangles()[triangle].contains(&site) {
                        reciprocal += 1;
                    }
                    if st == 1 || st == 4 {
                        reciprocal += 1;
                    }
                }
                let degree = triangles.len();
                let invalid = usize::from(
                    !(5..=7).contains(&degree)
                        || any_zero_norm
                        || earthmesh_mesh::spherical_cell_area_from_vertices_unit(
                            &unit_corners,
                            degree,
                        )
                        .unwrap_or(0.0)
                            <= 0.0
                        || !voronoi_unit_corners_convex_and_contains_site(
                            mesh.vertices()[site],
                            &unit_corners,
                        ),
                );
                report.cells += 1;
                report.invalid_cells += invalid;
                report.reciprocal_errors += reciprocal;
            }
            Ok(report)
        })
        .collect();
    let mut report = DualReport::default();
    for chunk in chunks {
        let chunk = chunk?;
        report.cells += chunk.cells;
        report.invalid_cells += chunk.invalid_cells;
        report.reciprocal_errors += chunk.reciprocal_errors;
    }
    if report.invalid_cells != 0 || report.reciprocal_errors != 0 {
        return Err(CertificateError::Dual(format!(
            "invalid Voronoi cells={}, reciprocal errors={}",
            report.invalid_cells, report.reciprocal_errors
        )));
    }
    Ok(report)
}

fn verify_dual_with_seeds(
    mesh: &MeshState,
    seeds: &[AtomicUsize],
) -> Result<DualReport, CertificateError> {
    let chunks: Vec<Result<DualReport, CertificateError>> = mesh
        .vertices()
        .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
        .enumerate()
        .map(|(chunk, vertices)| {
            dual_report_for_range_atomic(
                mesh,
                seeds,
                chunk * PARALLEL_AUDIT_CHUNK_SIZE,
                vertices.len(),
            )
        })
        .collect();
    let mut report = DualReport::default();
    for chunk in chunks {
        let chunk = chunk?;
        report.cells += chunk.cells;
        report.invalid_cells += chunk.invalid_cells;
        report.reciprocal_errors += chunk.reciprocal_errors;
    }
    if report.invalid_cells != 0 || report.reciprocal_errors != 0 {
        return Err(CertificateError::Dual(format!(
            "invalid Voronoi cells={}, reciprocal errors={}",
            report.invalid_cells, report.reciprocal_errors
        )));
    }
    Ok(report)
}

fn verify_dual_within(
    mesh: &MeshState,
    seeds: &[Option<usize>],
) -> Result<DualReport, CertificateError> {
    let chunks: Vec<Result<DualReport, CertificateError>> = mesh
        .vertices()
        .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
        .enumerate()
        .map(|(chunk, vertices)| {
            dual_report_for_range_opt(
                mesh,
                seeds,
                chunk * PARALLEL_AUDIT_CHUNK_SIZE,
                vertices.len(),
                true,
            )
        })
        .collect();
    let mut report = DualReport::default();
    for chunk in chunks {
        let chunk = chunk?;
        report.cells += chunk.cells;
        report.invalid_cells += chunk.invalid_cells;
        report.reciprocal_errors += chunk.reciprocal_errors;
    }
    if report.invalid_cells != 0 || report.reciprocal_errors != 0 {
        return Err(CertificateError::Dual(format!(
            "invalid Voronoi cells={}, reciprocal errors={}",
            report.invalid_cells, report.reciprocal_errors
        )));
    }
    Ok(report)
}

#[cfg(test)]
fn dual_report_for_range(
    mesh: &MeshState,
    seeds: &[Option<usize>],
    start: usize,
    len: usize,
) -> Result<DualReport, CertificateError> {
    dual_report_for_range_opt(mesh, seeds, start, len, false)
}

fn dual_report_for_range_atomic(
    mesh: &MeshState,
    seeds: &[AtomicUsize],
    start: usize,
    len: usize,
) -> Result<DualReport, CertificateError> {
    let mut report = DualReport::default();
    for (site, seed) in seeds.iter().enumerate().skip(start).take(len) {
        if !mesh.is_vertex_live(site) {
            continue;
        }
        let seed = seed.load(Ordering::Relaxed);
        if seed == usize::MAX {
            return Err(CertificateError::Dual(format!(
                "site {site} is in no triangle"
            )));
        }
        let (invalid, reciprocal) = audit_dual_site(mesh, site, seed)?;
        report.cells += 1;
        report.invalid_cells += invalid;
        report.reciprocal_errors += reciprocal;
    }
    Ok(report)
}

fn dual_report_for_range_opt(
    mesh: &MeshState,
    seeds: &[Option<usize>],
    start: usize,
    len: usize,
    skip_missing_seed: bool,
) -> Result<DualReport, CertificateError> {
    let mut report = DualReport::default();
    for (site, &seed) in seeds.iter().enumerate().skip(start).take(len) {
        if !mesh.is_vertex_live(site) {
            continue;
        }
        let seed = match seed {
            Some(seed) => seed,
            None if skip_missing_seed => continue,
            None => {
                return Err(CertificateError::Dual(format!(
                    "site {site} is in no triangle"
                )))
            }
        };
        let (invalid, reciprocal) = audit_dual_site(mesh, site, seed)?;
        report.cells += 1;
        report.invalid_cells += invalid;
        report.reciprocal_errors += reciprocal;
    }
    Ok(report)
}

fn voronoi_unit_corners_convex_and_contains_site(
    site_point: CartesianPoint,
    corners: &[CartesianPoint],
) -> bool {
    let norm = magnitude(site_point);
    if norm <= 0.0 {
        return false;
    }
    let site = CartesianPoint::new(
        site_point.x / norm,
        site_point.y / norm,
        site_point.z / norm,
    );
    for index in 0..corners.len() {
        let left = corners[index];
        let right = corners[(index + 1) % corners.len()];
        let normal = CartesianPoint::new(
            left.y * right.z - left.z * right.y,
            left.z * right.x - left.x * right.z,
            left.x * right.y - left.y * right.x,
        );
        let side = normal.x * site.x + normal.y * site.y + normal.z * site.z;
        if side.abs() <= 1.0e-14
            || corners.iter().any(|corner| {
                side.signum() * (normal.x * corner.x + normal.y * corner.y + normal.z * corner.z)
                    < -1.0e-12
            })
        {
            return false;
        }
    }
    true
}

pub(crate) fn voronoi_cell_is_convex_and_contains_site(
    mesh: &MeshState,
    cell: &earthmesh_mesh::VoronoiCell,
) -> bool {
    let normalize = |point: CartesianPoint| {
        let norm = magnitude(point);
        (norm > 0.0).then(|| CartesianPoint::new(point.x / norm, point.y / norm, point.z / norm))
    };
    let Some(site) = normalize(mesh.vertices()[cell.site]) else {
        return false;
    };
    let Some(corners) = cell
        .corners
        .iter()
        .copied()
        .map(normalize)
        .collect::<Option<Vec<_>>>()
    else {
        return false;
    };
    for index in 0..corners.len() {
        let left = corners[index];
        let right = corners[(index + 1) % corners.len()];
        let normal = CartesianPoint::new(
            left.y * right.z - left.z * right.y,
            left.z * right.x - left.x * right.z,
            left.x * right.y - left.y * right.x,
        );
        let side = normal.x * site.x + normal.y * site.y + normal.z * site.z;
        if side.abs() <= 1.0e-14
            || corners.iter().any(|corner| {
                side.signum() * (normal.x * corner.x + normal.y * corner.y + normal.z * corner.z)
                    < -1.0e-12
            })
        {
            return false;
        }
    }
    true
}

/// Whether a Voronoi corner is its triangle's circumcentre: equidistant
/// from the corners to 1e-10, or -- what a small cell allows -- to the
/// rounding of its stored corners. Their radii are off by about epsilon,
/// which moves squared chords by a few epsilon at any scale but chords by
/// epsilon over the chord: 4e-11 at 29 m, where the fixed 1e-10 failed
/// thirty of 718,208 cells (guide 11.110).
fn circumcentre_is_equidistant(
    center: earthmesh_mesh::CartesianPoint,
    corners: [earthmesh_mesh::CartesianPoint; 3],
) -> bool {
    let ds = corners.map(|p| chord(center, p));
    let scale = ds[0].abs().max(ds[1].abs()).max(ds[2].abs()).max(1.0);
    let equal = |left: f64, right: f64| {
        (left - right).abs() <= 1.0e-10 * scale
            || (left * left - right * right).abs() <= 64.0 * f64::EPSILON
    };
    ds[0] > 0.0 && equal(ds[0], ds[1]) && equal(ds[0], ds[2])
}

fn chord(a: earthmesh_mesh::CartesianPoint, b: earthmesh_mesh::CartesianPoint) -> f64 {
    ((a.x - b.x).powi(2) + (a.y - b.y).powi(2) + (a.z - b.z).powi(2)).sqrt()
}

fn spherical_triangle_angle_cosines(p: [earthmesh_mesh::CartesianPoint; 3]) -> Option<[f64; 3]> {
    Some([
        angle_cos_at(p[0], p[1], p[2])?,
        angle_cos_at(p[1], p[2], p[0])?,
        angle_cos_at(p[2], p[0], p[1])?,
    ])
}

pub(crate) fn spherical_triangle_angles(
    p: [earthmesh_mesh::CartesianPoint; 3],
) -> Option<[f64; 3]> {
    Some([
        angle_at(p[0], p[1], p[2])?,
        angle_at(p[1], p[2], p[0])?,
        angle_at(p[2], p[0], p[1])?,
    ])
}

fn angle_cos_at(
    a: earthmesh_mesh::CartesianPoint,
    b: earthmesh_mesh::CartesianPoint,
    c: earthmesh_mesh::CartesianPoint,
) -> Option<f64> {
    let ab = tangent(a, b)?;
    let ac = tangent(a, c)?;
    Some((ab.x * ac.x + ab.y * ac.y + ab.z * ac.z).clamp(-1.0, 1.0))
}

fn angle_at(
    a: earthmesh_mesh::CartesianPoint,
    b: earthmesh_mesh::CartesianPoint,
    c: earthmesh_mesh::CartesianPoint,
) -> Option<f64> {
    angle_cos_at(a, b, c).map(|cos| cos.acos().to_degrees())
}

fn tangent(
    a: earthmesh_mesh::CartesianPoint,
    b: earthmesh_mesh::CartesianPoint,
) -> Option<earthmesh_mesh::CartesianPoint> {
    let dot = a.x * b.x + a.y * b.y + a.z * b.z;
    let t = earthmesh_mesh::CartesianPoint::new(b.x - dot * a.x, b.y - dot * a.y, b.z - dot * a.z);
    let m = magnitude(t);
    (m > 0.0).then(|| earthmesh_mesh::CartesianPoint::new(t.x / m, t.y / m, t.z / m))
}

fn verify_face_orientations(mesh: &MeshState) -> Result<(), CertificateError> {
    let chunks: Vec<Result<usize, CertificateError>> = mesh
        .triangles()
        .par_chunks(PARALLEL_AUDIT_CHUNK_SIZE)
        .enumerate()
        .map(|(chunk, triangles)| {
            let start = chunk * PARALLEL_AUDIT_CHUNK_SIZE;
            let mut orientation_errors = 0usize;
            for (offset, &corners) in triangles.iter().enumerate() {
                let face = start + offset;
                if !mesh.is_triangle_live(face) {
                    continue;
                }
                let [a, b, c] = corners.map(|site| mesh.vertices()[site]);
                match orientation_on_sphere(a, b, c) {
                    Ok(Sign::Positive) => {}
                    Ok(Sign::Negative | Sign::Zero) => orientation_errors += 1,
                    Err(e) => return Err(CertificateError::GeometricPredicate(e.to_string())),
                }
            }
            Ok(orientation_errors)
        })
        .collect();
    let mut orientation_errors = 0usize;
    for chunk in chunks {
        orientation_errors += chunk?;
    }
    if orientation_errors > 0 {
        return Err(CertificateError::GeometryGateResiduals(orientation_errors));
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::mother_grid::{analytic_counts, MotherGrid};

    #[test]
    fn legacy_40_80_unchanged() {
        let contract = AngleContract::for_id(AngleContractId::LegacyStrict40To80);
        assert_eq!(
            contract.internal,
            AngleWindow {
                minimum_degrees: 40.2,
                maximum_degrees: 79.8,
            }
        );
        assert_eq!(
            contract.final_delivery,
            AngleWindow {
                minimum_degrees: 40.0,
                maximum_degrees: 80.0,
            }
        );
        assert_eq!(contract.preferred, None);
        assert_eq!(
            Certificate::internal().angle_contract_id().unwrap(),
            contract.id
        );
        assert_eq!(
            Certificate::final_delivery().angle_contract_id().unwrap(),
            contract.id
        );
    }

    #[test]
    fn dqx_38_82_accepts_39_278_80_721() {
        let range = (39.278_499_430_048, 80.721_500_570_507);
        let legacy = AngleContract::for_id(AngleContractId::LegacyStrict40To80);
        let dqx = AngleContract::for_id(AngleContractId::DomainQuality38To82V1);
        assert!(!legacy.final_delivery.contains_range(range.0, range.1));
        assert!(dqx.final_delivery.contains_range(range.0, range.1));
    }

    #[test]
    fn dqx_rejects_37_999() {
        let dqx = AngleContract::for_id(AngleContractId::DomainQuality38To82V1);
        assert!(!dqx.final_delivery.contains_range(37.999, 80.0));
    }

    #[test]
    fn dqx_rejects_82_001() {
        let dqx = AngleContract::for_id(AngleContractId::DomainQuality38To82V1);
        assert!(!dqx.final_delivery.contains_range(40.0, 82.001));
        assert!(!dqx.final_delivery.contains_range(80.0, 40.0));
    }

    #[test]
    fn internal_margin_is_stricter() {
        for id in [
            AngleContractId::LegacyStrict40To80,
            AngleContractId::DomainQuality38To82V1,
        ] {
            let contract = AngleContract::for_id(id);
            assert!(contract.final_delivery.contains_range(
                contract.internal.minimum_degrees,
                contract.internal.maximum_degrees
            ));
            assert!(!contract.internal.contains_range(
                contract.final_delivery.minimum_degrees,
                contract.final_delivery.maximum_degrees
            ));
        }
    }

    #[test]
    fn interval_constants_are_outward() {
        let registered = [
            Certificate::final_delivery(),
            Certificate::internal(),
            Certificate::final_delivery_for(AngleContractId::DomainQuality38To82V1),
            Certificate::internal_for(AngleContractId::DomainQuality38To82V1),
        ];
        for certificate in registered {
            let (minimum_lower, maximum_upper) = outward_interval_thresholds(&certificate).unwrap();
            assert!(minimum_lower <= certificate.min_angle_degrees.to_radians().cos());
            assert!(maximum_upper >= certificate.max_angle_degrees.to_radians().cos());
        }

        assert_eq!(
            outward_interval_thresholds(&Certificate::final_delivery()).unwrap(),
            (0.766_044_443_118, 0.173_648_177_667)
        );
        assert_eq!(
            outward_interval_thresholds(&Certificate::internal()).unwrap(),
            (0.763_796_028_634, 0.177_084_740_320)
        );
    }

    #[test]
    fn unregistered_thresholds_are_not_certifiable() {
        let certificate = Certificate {
            min_angle_degrees: 39.0,
            max_angle_degrees: 81.0,
        };
        assert!(matches!(
            outward_interval_thresholds(&certificate),
            Err(CertificateError::CriterionNotCertifiable(_))
        ));
    }

    #[test]
    fn tangled_n12_range_still_fails_dqx() {
        let dqx = AngleContract::for_id(AngleContractId::DomainQuality38To82V1);
        assert!(!dqx
            .final_delivery
            .contains_range(1.337_009_876_734, 173.470_265_136_292));
    }

    #[test]
    fn explicit_dqx_report_carries_versioned_contract() {
        let grid = MotherGrid::generate(2).unwrap();
        Certificate::internal_for(AngleContractId::DomainQuality38To82V1)
            .verify_mother_grid(&grid)
            .unwrap();
        let report = Certificate::final_delivery_for(AngleContractId::DomainQuality38To82V1)
            .verify_mother_grid(&grid)
            .unwrap();
        assert_eq!(report.schema_version, CERTIFICATE_SCHEMA_VERSION);
        assert_eq!(
            report.angle_contract_id,
            AngleContractId::DomainQuality38To82V1
        );
    }

    #[test]
    fn final_certificate_accepts_supported_mothers_as_geometry_only() {
        for n in [1, 2, 3, 4, 6, 8, 12] {
            let grid = MotherGrid::generate(n).unwrap();
            let report = Certificate::final_delivery()
                .verify_mother_grid(&grid)
                .unwrap();
            assert_eq!(
                (report.vertices, report.edges, report.faces),
                (10 * n * n + 2, 30 * n * n, 20 * n * n)
            );
            assert_eq!(report.euler, 2);
            assert_eq!(report.charge, 12);
            assert_eq!(report.open_edges, 0);
            assert_eq!(report.delaunay_violations, 0);
            assert_eq!(report.voronoi_cells, report.vertices);
            assert_eq!(report.topology_errors + report.degree_outside_window, 0);
            assert_eq!(report.angle_gate.as_ref().unwrap().subdivision, n);
        }
    }

    #[test]
    fn internal_margin_accepts_required_test_levels() {
        for n in [1, 2, 3, 4, 6, 8, 12, 20, 40, 80, 160] {
            let grid = MotherGrid::generate(n).unwrap();
            Certificate::internal().verify_mother_grid(&grid).unwrap();
        }
    }

    #[test]
    fn linearized_certificate_paths_keep_mother_counts() {
        let n = 20;
        let grid = MotherGrid::generate(n).unwrap();
        let report = Certificate::final_delivery()
            .verify_mother_grid(&grid)
            .unwrap();

        assert_eq!(
            (report.vertices, report.edges, report.faces),
            (10 * n * n + 2, 30 * n * n, 20 * n * n)
        );
        assert_eq!(report.euler, 2);
        assert_eq!(report.charge, 12);
        assert_eq!(report.open_edges, 0);
        assert_eq!(report.delaunay_violations, 0);
        assert_eq!(report.voronoi_cells, report.vertices);
        assert_eq!(report.topology_errors + report.degree_outside_window, 0);
    }

    #[test]
    fn parallel_global_audits_match_serial_ordered_reference() {
        let grid = MotherGrid::generate(12).unwrap();
        let mesh = &grid.mesh;
        let certificate = Certificate::internal();

        let audit = || {
            prove_angle_window_with_outward_intervals(mesh, &certificate).unwrap();
            let angles = fast_angle_filter(mesh).unwrap();
            (
                angles.min.to_bits(),
                angles.max.to_bits(),
                delaunay_violations(mesh).unwrap(),
                verify_dual(mesh).unwrap(),
            )
        };
        let one_thread = rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap()
            .install(audit);
        let four_threads = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap()
            .install(audit);
        assert_eq!(one_thread, four_threads);

        assert_eq!(
            prove_angle_window_for_triangles(mesh, &certificate, mesh.active_triangle_slots())
                .unwrap(),
            mesh.triangle_count() * 3
        );

        let parallel_angles = fast_angle_filter(mesh).unwrap();
        let serial_angles = angle_filter_for_triangles(mesh, mesh.active_triangle_slots()).unwrap();
        assert_eq!(parallel_angles.min.to_bits(), serial_angles.min.to_bits());
        assert_eq!(parallel_angles.max.to_bits(), serial_angles.max.to_bits());
        assert_eq!(
            delaunay_violations(mesh).unwrap(),
            delaunay_violations_for_range(mesh, 0, mesh.triangles().len()).unwrap()
        );

        let mut seeds = vec![None; mesh.vertices().len()];
        for triangle in mesh.active_triangle_slots() {
            for site in mesh.triangles()[triangle] {
                seeds[site].get_or_insert(triangle);
            }
        }
        assert_eq!(
            verify_dual(mesh).unwrap(),
            dual_report_for_range(mesh, &seeds, 0, mesh.vertices().len()).unwrap()
        );
    }

    #[test]
    fn original_atmospheric_hierarchy_satisfies_domain_quality_certificate() {
        for n in [64, 128, 256] {
            let grid = MotherGrid::generate(n).unwrap();
            let report = Certificate::final_delivery_for(AngleContractId::DomainQuality38To82V1)
                .verify_mother_grid(&grid)
                .unwrap();
            assert_eq!(report.angle_gate.unwrap().subdivision, n);
            assert_eq!(
                analytic_counts(n).unwrap(),
                (report.vertices, report.edges, report.faces)
            );
            assert_eq!(report.euler, 2);
            assert_eq!(report.open_edges, 0);
            assert_eq!(report.topology_errors, 0);
            assert_eq!(report.degree_outside_window, 0);
            assert_eq!(report.delaunay_violations, 0);
            assert_eq!(report.voronoi_invalid_cells, 0);
            assert_eq!(report.voronoi_reciprocal_errors, 0);
        }
    }

    #[test]
    fn three_times_power_of_two_mothers_pass_every_contract() {
        for n in [24, 48, 96] {
            let grid = MotherGrid::generate(n).unwrap();
            Certificate::internal().verify_mother_grid(&grid).unwrap();
            for certificate in [
                Certificate::final_delivery(),
                Certificate::final_delivery_for(AngleContractId::DomainQuality38To82V1),
            ] {
                let report = certificate.verify_mother_grid(&grid).unwrap();
                assert_eq!(report.angle_gate.unwrap().subdivision, n);
                assert_eq!(
                    analytic_counts(n).unwrap(),
                    (report.vertices, report.edges, report.faces)
                );
                assert_eq!(report.euler, 2);
                assert_eq!(report.charge, 12);
                assert_eq!(report.open_edges, 0);
                assert_eq!(report.topology_errors, 0);
                assert_eq!(report.degree_outside_window, 0);
                assert_eq!(report.delaunay_violations, 0);
                assert_eq!(report.voronoi_invalid_cells, 0);
                assert_eq!(report.voronoi_reciprocal_errors, 0);
            }
        }
    }

    #[test]
    fn n192_master_case_level_satisfies_domain_quality_certificate() {
        let n = 192;
        let grid = MotherGrid::generate(n).unwrap();
        let report = Certificate::final_delivery_for(AngleContractId::DomainQuality38To82V1)
            .verify_mother_grid(&grid)
            .unwrap();
        assert_eq!(report.angle_gate.unwrap().subdivision, n);
        assert_eq!(
            analytic_counts(n).unwrap(),
            (report.vertices, report.edges, report.faces)
        );
    }

    #[test]
    #[ignore = "release-scale proof; run explicitly before enabling large master ocean cases"]
    fn n384_and_n768_master_case_levels_satisfy_domain_quality_certificate() {
        for n in [384, 768] {
            let grid = MotherGrid::generate(n).unwrap();
            let report = Certificate::final_delivery_for(AngleContractId::DomainQuality38To82V1)
                .verify_mother_grid(&grid)
                .unwrap();
            assert_eq!(report.angle_gate.unwrap().subdivision, n);
            assert_eq!(
                analytic_counts(n).unwrap(),
                (report.vertices, report.edges, report.faces)
            );
        }
    }

    #[test]
    #[ignore = "release-scale proof; run explicitly before enabling original land hierarchy"]
    fn n144_n288_and_n576_land_case_levels_satisfy_domain_quality_certificate() {
        for n in [144, 288, 576] {
            let started = std::time::Instant::now();
            let grid = MotherGrid::generate(n).unwrap();
            let report = Certificate::final_delivery_for(AngleContractId::DomainQuality38To82V1)
                .verify_mother_grid(&grid)
                .unwrap();
            let gate = report.angle_gate.as_ref().unwrap();
            eprintln!(
                "land_mother_proof n={n} vertices={} edges={} faces={} min_angle={:.12} max_angle={:.12} proof={} elapsed_s={:.3}",
                report.vertices,
                report.edges,
                report.faces,
                gate.observed_min_degrees,
                gate.observed_max_degrees,
                gate.proof_method,
                started.elapsed().as_secs_f64()
            );
            assert_eq!(gate.subdivision, n);
            assert_eq!(
                analytic_counts(n).unwrap(),
                (report.vertices, report.edges, report.faces)
            );
            assert_eq!(report.euler, 2);
            assert_eq!(report.open_edges, 0);
            assert_eq!(report.topology_errors, 0);
            assert_eq!(report.degree_outside_window, 0);
            assert_eq!(report.delaunay_violations, 0);
            assert_eq!(report.voronoi_invalid_cells, 0);
            assert_eq!(report.voronoi_reciprocal_errors, 0);
        }
    }

    #[test]
    fn local_region_certificate_accepts_supported_mother_faces() {
        let grid = MotherGrid::generate(2).unwrap();
        let faces = grid.mesh.active_triangle_slots().take(4).collect();
        let report = Certificate::internal()
            .verify_geometry_region(&grid.mesh, &faces)
            .unwrap();

        assert_eq!(report.faces, 4);
        assert_eq!(report.interval_boxes, 12);
        assert_eq!(report.orientation_errors, 0);
        assert_eq!(report.degree_outside_window, 0);
        assert_eq!(report.delaunay_violations, 0);
        assert_eq!(
            report.voronoi_invalid_cells + report.voronoi_reciprocal_errors,
            0
        );
    }

    #[test]
    fn local_open_region_checks_keep_face_proofs_and_interior_cells() {
        let base = MotherGrid::generate(2).unwrap();
        let parent = *base.triangle_addresses.iter().flatten().next().unwrap();
        let certificate = Certificate::internal_for(AngleContractId::DomainQuality38To82V1);
        for fine_n in [4, 8] {
            let grid = MotherGrid::generate_faces(
                fine_n,
                crate::mother_grid::region::descendant_faces([parent], fine_n).unwrap(),
            )
            .unwrap();
            let faces = grid.mesh.active_triangle_slots().collect::<BTreeSet<_>>();
            let edge = grid.region.as_ref().unwrap().outer_boundary();
            let whole = certificate
                .verify_geometry_within(&grid.mesh, edge, 1)
                .unwrap();
            let local = certificate
                .verify_geometry_region_within(&grid.mesh, &faces, edge)
                .unwrap();
            assert!(certificate.geometry_region_passes_within(&grid.mesh, &faces, edge));
            assert_eq!(local.faces, whole.faces);
            assert_eq!(local.interval_boxes, 3 * faces.len());
            assert_eq!(local.min_angle_degrees, whole.min_angle_degrees);
            assert_eq!(local.max_angle_degrees, whole.max_angle_degrees);
            assert_eq!(local.voronoi_cells, whole.voronoi_cells);
            assert_eq!(local.delaunay_violations, whole.delaunay_violations);
            assert!(certificate
                .verify_geometry_region(&grid.mesh, &faces)
                .is_err());

            let mut distorted = grid.mesh.clone();
            let face = *faces.first().unwrap();
            let [left, right, _] = distorted.triangles()[face];
            distorted.move_vertex(left, distorted.vertices()[right]);
            assert!(certificate
                .verify_geometry_region_within(&distorted, &faces, edge)
                .is_err());
            assert!(!certificate.geometry_region_passes_within(&distorted, &faces, edge));
        }
    }

    #[test]
    fn internal_interval_margin_rejects_an_angle_between_40_and_40_2_degrees() {
        let mut mesh = MotherGrid::generate(2).unwrap().mesh;
        let face = mesh.active_triangle_slots().next().unwrap();
        let sites = mesh.triangles()[face];
        let epsilon = 0.1;
        let angle = 40.1_f64.to_radians();
        let normalize = |point: CartesianPoint| {
            let scale = 1.0 / magnitude(point);
            CartesianPoint::new(point.x * scale, point.y * scale, point.z * scale)
        };
        for (site, point) in sites.into_iter().zip([
            CartesianPoint::new(0.0, 0.0, 1.0),
            normalize(CartesianPoint::new(epsilon, 0.0, 1.0)),
            normalize(CartesianPoint::new(
                epsilon * angle.cos(),
                epsilon * angle.sin(),
                1.0,
            )),
        ]) {
            mesh.move_vertex(site, point);
        }

        assert_eq!(
            prove_angle_window_for_triangles(
                &mesh,
                &Certificate::final_delivery(),
                std::iter::once(face),
            )
            .unwrap(),
            3
        );
        assert!(matches!(
            prove_angle_window_for_triangles(
                &mesh,
                &Certificate::internal(),
                std::iter::once(face),
            ),
            Err(CertificateError::CriterionNotCertifiable(_))
        ));
    }

    #[test]
    fn local_region_certificate_rejects_distorted_or_inactive_faces() {
        let grid = MotherGrid::generate(2).unwrap();
        let faces: BTreeSet<_> = grid.mesh.active_triangle_slots().take(1).collect();
        let face = *faces.first().unwrap();
        let mut distorted = grid.mesh.clone();
        let [a, b, _] = distorted.triangles()[face];
        distorted.move_vertex(a, distorted.vertices()[b]);

        assert!(Certificate::final_delivery()
            .verify_geometry_region(&distorted, &faces)
            .is_err());

        let inactive = BTreeSet::from([usize::MAX]);
        assert!(matches!(
            Certificate::final_delivery().verify_geometry_region(&grid.mesh, &inactive),
            Err(CertificateError::CriterionNotCertifiable(_))
        ));
    }

    #[test]
    fn mothers_the_old_table_turned_away_are_admitted_by_their_proof() {
        // Never in the curated table; 32 is where it sent a 240 km global run
        // (NXP 33), only to refuse that run's level 0.
        for n in [5, 32, 145] {
            let grid = MotherGrid::generate(n).unwrap();
            for certificate in [
                Certificate::final_delivery(),
                Certificate::final_delivery_for(AngleContractId::DomainQuality38To82V1),
            ] {
                let report = certificate.verify_mother_grid(&grid).unwrap();
                assert_eq!(report.angle_gate.unwrap().subdivision, n);
                assert_eq!(
                    analytic_counts(n).unwrap(),
                    (report.vertices, report.edges, report.faces)
                );
                assert_eq!((report.euler, report.charge), (2, 12));
                assert_eq!(report.degree_outside_window, 0);
                assert_eq!(report.delaunay_violations, 0);
                assert_eq!(report.voronoi_invalid_cells, 0);
            }
        }
    }

    #[test]
    fn whole_mesh_certificates_reject_inverted_triangles() {
        let grid = MotherGrid::generate(2).unwrap();
        let reversed_triangles = grid
            .mesh
            .triangles()
            .iter()
            .enumerate()
            .map(
                |(slot, &[a, b, c])| {
                    if slot >= 2 {
                        [a, c, b]
                    } else {
                        [a, b, c]
                    }
                },
            )
            .collect::<Vec<_>>();
        let inverted_mesh =
            MeshState::from_parts(grid.mesh.vertices().to_vec(), reversed_triangles).unwrap();
        let mut inverted_mother = grid.clone();
        inverted_mother.mesh = inverted_mesh.clone();
        let cert = Certificate::final_delivery();
        assert_eq!(
            cert.verify_mother_grid(&inverted_mother),
            Err(CertificateError::GeometryGateResiduals(80))
        );
        assert_eq!(
            cert.verify_geometry(&inverted_mesh),
            Err(CertificateError::GeometryGateResiduals(80))
        );
        assert_eq!(
            cert.verify_geometry_within(&inverted_mesh, &BTreeSet::new(), 2),
            Err(CertificateError::GeometryGateResiduals(80))
        );
    }

    #[test]
    fn verify_geometry_pair_and_within_match_region_and_window_gates() {
        let whole = MotherGrid::generate(4).unwrap();
        let internal = Certificate::internal_for(AngleContractId::LegacyStrict40To80);
        let final_cert = Certificate::final_delivery_for(AngleContractId::LegacyStrict40To80);
        assert!(internal
            .verify_geometry_pair(&final_cert, &whole.mesh, None)
            .is_ok());

        let subset = MotherGrid::generate_faces(
            4,
            whole.triangle_addresses.iter().flatten().copied().take(16),
        )
        .unwrap();
        let edge_sites = subset.region.as_ref().unwrap().outer_boundary();
        let faces = subset.mesh.triangle_count();
        let edges = (3 * faces + subset.mesh.open_edge_count()) / 2;
        let euler = subset.mesh.vertex_count() as isize - edges as isize + faces as isize;
        let report = internal
            .verify_geometry_within(&subset.mesh, edge_sites, euler)
            .unwrap();
        assert_eq!(report.faces, faces);
        assert_eq!(report.open_edges, 0);
        assert!(internal
            .verify_geometry_pair(&final_cert, &subset.mesh, Some((edge_sites, euler)))
            .is_ok());

        let tight_secondary = Certificate {
            min_angle_degrees: 59.99,
            max_angle_degrees: 60.01,
        };
        let err = internal
            .verify_geometry_pair(&tight_secondary, &whole.mesh, None)
            .unwrap_err();
        assert!(err.starts_with("final geometry: "), "{err}");
    }

    #[test]
    fn fused_verify_geometry_matches_fast_angle_bits_and_error_precedence() {
        let grid = MotherGrid::generate(5).unwrap();
        let cert = Certificate::final_delivery();
        let report = cert.verify_geometry(&grid.mesh).unwrap();
        let ref_angles = fast_angle_filter(&grid.mesh).unwrap();
        let ref_dual = verify_dual(&grid.mesh).unwrap();
        assert_eq!(report.min_angle_degrees.to_bits(), ref_angles.min.to_bits());
        assert_eq!(report.max_angle_degrees.to_bits(), ref_angles.max.to_bits());
        assert_eq!(report.voronoi_cells, ref_dual.cells);
        assert_eq!(report.voronoi_invalid_cells, ref_dual.invalid_cells);
        assert_eq!(report.voronoi_reciprocal_errors, ref_dual.reciprocal_errors);

        // Precomputed dual audit must agree with `verify_dual` even on a radial-perturbed site.
        let mut radial_vertices = grid.mesh.vertices().to_vec();
        radial_vertices[2].x *= 1.5;
        radial_vertices[2].y *= 1.5;
        radial_vertices[2].z *= 1.5;
        let radial_mesh =
            MeshState::from_parts(radial_vertices, grid.mesh.triangles().to_vec()).unwrap();
        let seeds: Vec<AtomicUsize> = (0..radial_mesh.vertices().len())
            .map(|_| AtomicUsize::new(usize::MAX))
            .collect();
        let mut circumcentres =
            vec![CartesianPoint::new(0.0, 0.0, 0.0); radial_mesh.triangles().len()];
        let mut status = vec![0u8; radial_mesh.triangles().len()];
        for tri in radial_mesh.active_triangle_slots() {
            let corners = radial_mesh.triangles()[tri];
            for s in corners {
                seeds[s].fetch_min(tri, Ordering::Relaxed);
            }
            let pts = corners.map(|s| radial_mesh.vertices()[s]);
            let bary = CartesianPoint::new(
                (pts[0].x + pts[1].x + pts[2].x) / 3.0,
                (pts[0].y + pts[1].y + pts[2].y) / 3.0,
                (pts[0].z + pts[1].z + pts[2].z) / 3.0,
            );
            if let Some(cc) = earthmesh_mesh::spherical_circumcenter_from_barycenter(bary, pts) {
                let eq_bad = !circumcentre_is_equidistant(cc, pts);
                let norm = magnitude(cc);
                if norm > 0.0 {
                    circumcentres[tri] = CartesianPoint::new(cc.x / norm, cc.y / norm, cc.z / norm);
                    status[tri] = u8::from(eq_bad);
                } else {
                    status[tri] = if eq_bad { 4 } else { 3 };
                }
            } else {
                status[tri] = 2;
            }
        }
        assert_eq!(
            verify_dual_with_precomputed(&radial_mesh, &seeds, &circumcentres, &status),
            verify_dual(&radial_mesh)
        );

        // Error precedence: interval/out-of-range check must run before orientation/topology/delaunay.
        let mut inverted_tris = grid.mesh.triangles().to_vec();
        inverted_tris[2] = [
            inverted_tris[2][0],
            inverted_tris[2][2],
            inverted_tris[2][1],
        ];
        let inverted = MeshState::from_parts(grid.mesh.vertices().to_vec(), inverted_tris).unwrap();
        assert_eq!(
            cert.verify_geometry(&inverted),
            Err(CertificateError::GeometryGateResiduals(1))
        );
    }
}
