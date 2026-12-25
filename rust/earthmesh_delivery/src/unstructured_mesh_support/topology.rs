use std::io;

use rayon::prelude::*;

use super::indexing::{
    mesh_canonical_id_for_row, mesh_m_has_two_placeholder_rows, mesh_row_for_canonical_id,
    mesh_w_has_two_placeholder_rows, unstructured_w_row_layout,
};
use super::{UnstructuredMesh, UnstructuredMeshTopologyReport};

pub fn validate_unstructured_mesh(mesh: &UnstructuredMesh) -> io::Result<()> {
    if mesh.m_to_w.len() != mesh.m_points.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "m_to_w length must match m_points length",
        ));
    }
    if mesh.w_to_m.len() != mesh.w_points.len() || mesh.n_w_to_m.len() != mesh.w_points.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "w_to_m and n_w_to_m lengths must match w_points length",
        ));
    }
    if mesh.n_w_to_m.par_iter().any(|&n| n < 0) {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "n_w_to_m values must be non-negative",
        ));
    }
    Ok(())
}

/// Final polygon delivery contract, not a restriction on raw/intermediate W rings.
/// TRI publishes M triangles, so its boundary W fans need not have 5–7 members.
pub fn validate_published_cell_degrees(mesh: &UnstructuredMesh, mode_grid: &str) -> io::Result<()> {
    match mode_grid.trim() {
        "tri" => return Ok(()),
        "hex" => {}
        other => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("unsupported publication mode_grid: {other}"),
            ))
        }
    }
    validate_unstructured_mesh(mesh)?;
    let layout = unstructured_w_row_layout(mesh);
    for row in layout.first_physical_row..mesh.w_points.len() {
        let degree = mesh.n_w_to_m[row];
        if !(5..=7).contains(&degree) || degree as usize > mesh.w_to_m[row].len() {
            return Err(io::Error::new(io::ErrorKind::InvalidData, format!(
                "HEX publication requires 5..=7 edges per physical polygon: W row {row} has degree {degree}, ring width {}",
                mesh.w_to_m[row].len(),
            )));
        }
    }
    Ok(())
}

fn trimmed_w_row_len(row: &[i32]) -> usize {
    row.iter()
        .rposition(|&value| value != 0)
        .map(|idx| idx + 1)
        .unwrap_or(row.len())
}

fn triangle_quality_input(
    mesh: &UnstructuredMesh,
    m_has_two_placeholders: bool,
    w_has_two_placeholders: bool,
) -> io::Result<earthmesh_quality::QualityMeshInput> {
    let start_w_row = if w_has_two_placeholders { 2 } else { 1 }.min(mesh.w_points.len());
    let vertices: Vec<earthmesh_geometry::Point> = mesh.w_points[start_w_row..]
        .par_iter()
        .map(|point| earthmesh_geometry::Point::new(point.lon, point.lat))
        .collect();
    let start_m_row = if m_has_two_placeholders { 2 } else { 1 }.min(mesh.m_to_w.len());
    let cells = mesh.m_to_w[start_m_row..]
        .par_iter()
        .enumerate()
        .map(|(idx, triangle)| {
            let row = start_m_row + idx;
            let mut verts = Vec::with_capacity(triangle.len());
            for &w_id in triangle {
                let w_row =
                    mesh_row_for_canonical_id(w_id, mesh.w_points.len(), w_has_two_placeholders)
                        .ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("triangle row {row} contains invalid W vertex id {w_id}"),
                            )
                        })?;
                if w_row < start_w_row {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("triangle row {row} references placeholder W vertex id {w_id}"),
                    ));
                }
                verts.push(w_row - start_w_row);
            }
            Ok(earthmesh_quality::QualityCell {
                vertices: verts,
                refine_level: None,
                neighbors: Vec::new(),
                center: mesh
                    .m_points
                    .get(row)
                    .map(|pt| earthmesh_geometry::Point::new(pt.lon, pt.lat)),
            })
        })
        .collect::<io::Result<Vec<_>>>()?;
    Ok(earthmesh_quality::QualityMeshInput { vertices, cells })
}

fn triangle_quality_input_from_gridfile_points(
    mesh: &super::GridfileMeshPoints,
    m_has_two_placeholders: bool,
    w_has_two_placeholders: bool,
) -> io::Result<earthmesh_quality::QualityMeshInput> {
    let w_rows = mesh.w_lon.len();
    let start_w_row = if w_has_two_placeholders { 2 } else { 1 }.min(w_rows);
    let vertices: Vec<earthmesh_geometry::Point> = mesh.w_lon[start_w_row..]
        .par_iter()
        .zip(&mesh.w_lat[start_w_row..])
        .map(|(&lon, &lat)| earthmesh_geometry::Point::new(lon, lat))
        .collect();
    let m_rows = mesh.m_lon.len();
    let start_m_row = if m_has_two_placeholders { 2 } else { 1 }.min(m_rows);
    let cells = mesh.m_to_w[start_m_row * 3..]
        .par_chunks_exact(3)
        .enumerate()
        .map(|(idx, triangle)| {
            let row = start_m_row + idx;
            let mut verts = Vec::with_capacity(3);
            for &w_id in triangle {
                let w_row = mesh_row_for_canonical_id(w_id, w_rows, w_has_two_placeholders)
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("triangle row {row} contains invalid W vertex id {w_id}"),
                        )
                    })?;
                if w_row < start_w_row {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("triangle row {row} references placeholder W vertex id {w_id}"),
                    ));
                }
                verts.push(w_row - start_w_row);
            }
            Ok(earthmesh_quality::QualityCell {
                vertices: verts,
                refine_level: None,
                neighbors: Vec::new(),
                center: Some(earthmesh_geometry::Point::new(
                    mesh.m_lon[row],
                    mesh.m_lat[row],
                )),
            })
        })
        .collect::<io::Result<Vec<_>>>()?;
    Ok(earthmesh_quality::QualityMeshInput { vertices, cells })
}

fn gridfile_m_has_two_placeholder_rows(mesh: &super::GridfileMeshPoints) -> bool {
    mesh.m_lon.len() > 2
        && mesh.m_lon[0] == 0.0
        && mesh.m_lat[0] == 0.0
        && mesh.m_lon[1] == 0.0
        && mesh.m_lat[1] == 0.0
        && mesh.m_to_w[0..3].iter().all(|&id| (0..=1).contains(&id))
        && mesh.m_to_w[3..6].iter().all(|&id| (0..=1).contains(&id))
}

fn gridfile_w_has_two_placeholder_rows(mesh: &super::GridfileMeshPoints) -> bool {
    let dimc = mesh.w_to_m_width;
    mesh.w_lon.len() > 2
        && mesh.w_lon[0] == 0.0
        && mesh.w_lat[0] == 0.0
        && mesh.w_lon[1] == 0.0
        && mesh.w_lat[1] == 0.0
        && (0..2).all(|row| {
            let slice = &mesh.w_to_m[row * dimc..(row + 1) * dimc];
            let end = trimmed_w_row_len(slice);
            (0..=1).contains(&mesh.n_w[row]) && slice[..end].iter().all(|&id| (0..=1).contains(&id))
        })
}

/// Validate topology directly on flat [`super::GridfileMeshPoints`] buffers without
/// materializing intermediate `Vec<Vec<i32>>` / `UnstructuredMesh` copies.
pub fn check_gridfile_mesh_points_topology(
    mesh: &super::GridfileMeshPoints,
) -> UnstructuredMeshTopologyReport {
    let m_rows = mesh.m_lon.len();
    let w_rows = mesh.w_lon.len();
    let dimc = mesh.w_to_m_width;
    let mut violations = Vec::new();
    let shape_error = if mesh.m_lat.len() != m_rows {
        Some(format!(
            "GLONM/GLATM lengths differ: {} vs {}",
            m_rows,
            mesh.m_lat.len()
        ))
    } else if mesh.w_lat.len() != w_rows {
        Some(format!(
            "GLONW/GLATW lengths differ: {} vs {}",
            w_rows,
            mesh.w_lat.len()
        ))
    } else if mesh.m_to_w.len() != m_rows.saturating_mul(3) {
        Some(format!(
            "itab_m%iw length {} does not match {m_rows}x3",
            mesh.m_to_w.len()
        ))
    } else if dimc == 0 || mesh.w_to_m.len() != w_rows.saturating_mul(dimc) {
        Some(format!(
            "itab_w%im length {} does not match {w_rows}x{dimc}",
            mesh.w_to_m.len()
        ))
    } else if mesh.n_w.len() != w_rows {
        Some("w_to_m and n_w_to_m lengths must match w_points length".to_string())
    } else if mesh.n_w.iter().any(|&n| n < 0) {
        Some("n_w_to_m values must be non-negative".to_string())
    } else {
        None
    };
    if let Some(err) = shape_error {
        violations.push(err);
        return UnstructuredMeshTopologyReport {
            m_rows,
            w_rows,
            boundary_loop_count: 0,
            boundary_vertex_degree_violation_count: 0,
            euler_characteristic: None,
            expected_euler_characteristic: None,
            violations,
        };
    }

    let m_has_two_placeholders = gridfile_m_has_two_placeholder_rows(mesh);
    let w_has_two_placeholders = gridfile_w_has_two_placeholder_rows(mesh);
    let cap = 80usize;
    let push_violation = |violations: &mut Vec<String>, message: String| {
        if violations.len() < cap {
            violations.push(message);
        }
    };

    for (m_row, msg) in mesh
        .m_to_w
        .par_chunks_exact(3)
        .enumerate()
        .filter_map(|(m_row, tri)| {
            let m_id = mesh_canonical_id_for_row(m_row, m_has_two_placeholders)?;
            let mut local = Vec::new();
            for (slot, &w_id) in tri.iter().enumerate() {
                let Some(w_row) = mesh_row_for_canonical_id(w_id, w_rows, w_has_two_placeholders)
                else {
                    local.push(format!(
                        "m row {m_row} slot {slot} canonicals invalid w id {w_id}"
                    ));
                    continue;
                };
                let count = mesh.n_w.get(w_row).copied().unwrap_or_default().max(0) as usize;
                let w_slice = &mesh.w_to_m[w_row * dimc..(w_row + 1) * dimc];
                let w_len = trimmed_w_row_len(w_slice);
                if count > w_len {
                    local.push(format!(
                        "w row {w_row} n_w_to_m {count} exceeds row width {w_len}"
                    ));
                    continue;
                }
                if m_id > 1 && !w_slice.iter().take(count).any(|&id| id == m_id) {
                    local.push(format!(
                        "m row {m_row} -> w id {w_id}, but w row {w_row} does not list m id {m_id}"
                    ));
                }
            }
            if local.is_empty() {
                None
            } else {
                Some((m_row, local))
            }
        })
        .collect::<Vec<_>>()
    {
        for entry in msg {
            push_violation(&mut violations, entry);
            if violations.len() >= cap {
                break;
            }
        }
        if violations.len() >= cap {
            break;
        }
        let _ = m_row;
    }

    for (w_row, msg) in mesh
        .w_to_m
        .par_chunks_exact(dimc)
        .enumerate()
        .filter_map(|(w_row, raw_ids)| {
            let w_id = mesh_canonical_id_for_row(w_row, w_has_two_placeholders)?;
            let row_len = trimmed_w_row_len(raw_ids);
            let m_ids = &raw_ids[..row_len];
            let count = mesh.n_w[w_row].max(0) as usize;
            let mut local = Vec::new();
            if count > m_ids.len() {
                local.push(format!(
                    "w row {w_row} n_w_to_m {count} exceeds row width {}",
                    m_ids.len()
                ));
                return Some((w_row, local));
            }
            for (slot, &m_id) in m_ids.iter().take(count).enumerate() {
                let Some(m_row) = mesh_row_for_canonical_id(m_id, m_rows, m_has_two_placeholders)
                else {
                    local.push(format!(
                        "w row {w_row} slot {slot} canonicals invalid m id {m_id}"
                    ));
                    continue;
                };
                if w_id > 1 && !mesh.m_to_w[m_row * 3..(m_row + 1) * 3].contains(&w_id) {
                    local.push(format!(
                        "w row {w_row} -> m id {m_id}, but m row {m_row} does not list w id {w_id}"
                    ));
                }
            }
            if local.is_empty() {
                None
            } else {
                Some((w_row, local))
            }
        })
        .collect::<Vec<_>>()
    {
        for entry in msg {
            push_violation(&mut violations, entry);
            if violations.len() >= cap {
                break;
            }
        }
        if violations.len() >= cap {
            break;
        }
        let _ = w_row;
    }

    let mut boundary_loop_count = 0;
    let mut boundary_vertex_degree_violation_count = 0;
    let mut euler_characteristic = None;
    let mut expected_euler_characteristic = None;
    match triangle_quality_input_from_gridfile_points(
        mesh,
        m_has_two_placeholders,
        w_has_two_placeholders,
    ) {
        Ok(input) => {
            let summary = earthmesh_quality::topology::audit_boundary_and_euler_summary(&input);
            boundary_loop_count = summary.boundary_loop_count;
            boundary_vertex_degree_violation_count = summary.boundary_vertex_degree_violation_count;
            euler_characteristic = Some(summary.euler);
            expected_euler_characteristic = summary.genus_zero_euler_expectation;
            for issue in summary.issues {
                if matches!(
                    issue.issue_type,
                    earthmesh_quality::topology::TopologyIssueType::BoundaryVertexDegree
                        | earthmesh_quality::topology::TopologyIssueType::EulerCharacteristicMismatch
                ) {
                    push_violation(
                        &mut violations,
                        format!("{}: {}", issue.issue_type.as_str(), issue.message),
                    );
                }
            }
        }
        Err(error) => push_violation(&mut violations, error.to_string()),
    }

    UnstructuredMeshTopologyReport {
        m_rows,
        w_rows,
        boundary_loop_count,
        boundary_vertex_degree_violation_count,
        euler_characteristic,
        expected_euler_characteristic,
        violations,
    }
}

pub fn check_unstructured_mesh_topology(mesh: &UnstructuredMesh) -> UnstructuredMeshTopologyReport {
    let mut violations = Vec::new();
    if let Err(err) = validate_unstructured_mesh(mesh) {
        violations.push(err.to_string());
        return UnstructuredMeshTopologyReport {
            m_rows: mesh.m_points.len(),
            w_rows: mesh.w_points.len(),
            boundary_loop_count: 0,
            boundary_vertex_degree_violation_count: 0,
            euler_characteristic: None,
            expected_euler_characteristic: None,
            violations,
        };
    }

    let m_rows = mesh.m_points.len();
    let w_rows = mesh.w_points.len();
    let m_has_two_placeholders = mesh_m_has_two_placeholder_rows(mesh);
    let w_has_two_placeholders = mesh_w_has_two_placeholder_rows(mesh);
    let cap = 80usize;
    let push_violation = |violations: &mut Vec<String>, message: String| {
        if violations.len() < cap {
            violations.push(message);
        }
    };

    for (m_row, msg) in (0..mesh.m_to_w.len())
        .into_par_iter()
        .filter_map(|m_row| {
            let m_id = mesh_canonical_id_for_row(m_row, m_has_two_placeholders)?;
            let mut local = Vec::new();
            for (slot, &w_id) in mesh.m_to_w[m_row].iter().enumerate() {
                let Some(w_row) = mesh_row_for_canonical_id(w_id, w_rows, w_has_two_placeholders)
                else {
                    local.push(format!(
                        "m row {m_row} slot {slot} canonicals invalid w id {w_id}"
                    ));
                    continue;
                };
                let count = mesh.n_w_to_m.get(w_row).copied().unwrap_or_default().max(0) as usize;
                if count > mesh.w_to_m[w_row].len() {
                    local.push(format!(
                        "w row {w_row} n_w_to_m {count} exceeds row width {}",
                        mesh.w_to_m[w_row].len()
                    ));
                    continue;
                }
                if m_id > 1 && !mesh.w_to_m[w_row].iter().take(count).any(|&id| id == m_id) {
                    local.push(format!(
                        "m row {m_row} -> w id {w_id}, but w row {w_row} does not list m id {m_id}"
                    ));
                }
            }
            if local.is_empty() {
                None
            } else {
                Some((m_row, local))
            }
        })
        .collect::<Vec<_>>()
    {
        for entry in msg {
            push_violation(&mut violations, entry);
            if violations.len() >= cap {
                break;
            }
        }
        if violations.len() >= cap {
            break;
        }
        let _ = m_row;
    }

    for (w_row, msg) in (0..mesh.w_to_m.len())
        .into_par_iter()
        .filter_map(|w_row| {
            let w_id = mesh_canonical_id_for_row(w_row, w_has_two_placeholders)?;
            let m_ids = &mesh.w_to_m[w_row];
            let count = mesh.n_w_to_m[w_row].max(0) as usize;
            let mut local = Vec::new();
            if count > m_ids.len() {
                local.push(format!(
                    "w row {w_row} n_w_to_m {count} exceeds row width {}",
                    m_ids.len()
                ));
                return Some((w_row, local));
            }
            for (slot, &m_id) in m_ids.iter().take(count).enumerate() {
                let Some(m_row) = mesh_row_for_canonical_id(m_id, m_rows, m_has_two_placeholders)
                else {
                    local.push(format!(
                        "w row {w_row} slot {slot} canonicals invalid m id {m_id}"
                    ));
                    continue;
                };
                if w_id > 1 && !mesh.m_to_w[m_row].contains(&w_id) {
                    local.push(format!(
                        "w row {w_row} -> m id {m_id}, but m row {m_row} does not list w id {w_id}"
                    ));
                }
            }
            if local.is_empty() {
                None
            } else {
                Some((w_row, local))
            }
        })
        .collect::<Vec<_>>()
    {
        for entry in msg {
            push_violation(&mut violations, entry);
            if violations.len() >= cap {
                break;
            }
        }
        if violations.len() >= cap {
            break;
        }
        let _ = w_row;
    }

    let mut boundary_loop_count = 0;
    let mut boundary_vertex_degree_violation_count = 0;
    let mut euler_characteristic = None;
    let mut expected_euler_characteristic = None;
    match triangle_quality_input(mesh, m_has_two_placeholders, w_has_two_placeholders) {
        Ok(input) => {
            let summary = earthmesh_quality::topology::audit_boundary_and_euler_summary(&input);
            boundary_loop_count = summary.boundary_loop_count;
            boundary_vertex_degree_violation_count = summary.boundary_vertex_degree_violation_count;
            euler_characteristic = Some(summary.euler);
            expected_euler_characteristic = summary.genus_zero_euler_expectation;
            for issue in summary.issues {
                if matches!(
                    issue.issue_type,
                    earthmesh_quality::topology::TopologyIssueType::BoundaryVertexDegree
                        | earthmesh_quality::topology::TopologyIssueType::EulerCharacteristicMismatch
                ) {
                    push_violation(
                        &mut violations,
                        format!("{}: {}", issue.issue_type.as_str(), issue.message),
                    );
                }
            }
        }
        Err(error) => push_violation(&mut violations, error.to_string()),
    }

    UnstructuredMeshTopologyReport {
        m_rows,
        w_rows,
        boundary_loop_count,
        boundary_vertex_degree_violation_count,
        euler_characteristic,
        expected_euler_characteristic,
        violations,
    }
}

/// Split coincident triangle fans into separate vertex ids without changing cells.
///
/// Returns the source row for each appended W vertex so optional per-vertex
/// metadata can copy the same value.
pub fn split_non_manifold_triangle_vertex_fans(
    mesh: &mut UnstructuredMesh,
) -> io::Result<Vec<usize>> {
    validate_unstructured_mesh(mesh)?;
    let m_has_two_placeholders = mesh_m_has_two_placeholder_rows(mesh);
    let w_has_two_placeholders = mesh_w_has_two_placeholder_rows(mesh);
    let original_w_rows = mesh.w_points.len();
    let mut duplicate_sources = Vec::new();

    for w_row in 0..original_w_rows {
        let Some(w_id) = mesh_canonical_id_for_row(w_row, w_has_two_placeholders) else {
            continue;
        };
        if w_id <= 1 {
            continue;
        }
        let count = usize::try_from(mesh.n_w_to_m[w_row])
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidInput, "negative n_w_to_m value"))?;
        if count > mesh.w_to_m[w_row].len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("w row {w_row} n_w_to_m exceeds row width"),
            ));
        }
        let mut incident_rows = Vec::new();
        for &m_id in mesh.w_to_m[w_row].iter().take(count) {
            let Some(m_row) =
                mesh_row_for_canonical_id(m_id, mesh.m_points.len(), m_has_two_placeholders)
            else {
                continue;
            };
            if m_id > 1 && !incident_rows.contains(&m_row) {
                incident_rows.push(m_row);
            }
        }
        if incident_rows.len() <= 1 {
            continue;
        }

        let mut assigned = vec![false; incident_rows.len()];
        let mut components = Vec::<Vec<usize>>::new();
        for start in 0..incident_rows.len() {
            if assigned[start] {
                continue;
            }
            assigned[start] = true;
            let mut stack = vec![start];
            let mut component = Vec::new();
            while let Some(index) = stack.pop() {
                let m_row = incident_rows[index];
                component.push(m_row);
                for candidate in 0..incident_rows.len() {
                    if assigned[candidate] {
                        continue;
                    }
                    let candidate_row = incident_rows[candidate];
                    if mesh.m_to_w[m_row].iter().any(|&candidate_w_id| {
                        candidate_w_id != w_id
                            && mesh.m_to_w[candidate_row].contains(&candidate_w_id)
                    }) {
                        assigned[candidate] = true;
                        stack.push(candidate);
                    }
                }
            }
            components.push(component);
        }
        if components.len() <= 1 {
            continue;
        }
        components.sort_by_key(|component| component.iter().copied().min().unwrap_or(usize::MAX));

        for component in components.iter().skip(1) {
            let new_w_row = mesh.w_points.len();
            let new_w_id = mesh_canonical_id_for_row(new_w_row, w_has_two_placeholders)
                .ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "too many W vertices")
                })?;
            mesh.w_points.push(mesh.w_points[w_row]);
            duplicate_sources.push(w_row);
            for &m_row in component {
                let slot = mesh.m_to_w[m_row]
                    .iter()
                    .position(|&candidate| candidate == w_id)
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("m row {m_row} does not contain split W vertex {w_id}"),
                        )
                    })?;
                mesh.m_to_w[m_row][slot] = new_w_id;
            }
        }
    }

    if duplicate_sources.is_empty() {
        return Ok(duplicate_sources);
    }
    rebuild_triangle_vertex_neighbors(mesh, m_has_two_placeholders, w_has_two_placeholders)?;
    validate_unstructured_mesh(mesh)?;
    Ok(duplicate_sources)
}

fn rebuild_triangle_vertex_neighbors(
    mesh: &mut UnstructuredMesh,
    m_has_two_placeholders: bool,
    w_has_two_placeholders: bool,
) -> io::Result<()> {
    let width = unstructured_dimc(mesh);
    let mut w_to_m = vec![vec![1; width]; mesh.w_points.len()];
    let mut n_w_to_m = vec![0i32; mesh.w_points.len()];
    for m_row in 0..mesh.m_to_w.len() {
        let Some(m_id) = mesh_canonical_id_for_row(m_row, m_has_two_placeholders) else {
            continue;
        };
        if m_id <= 1 {
            continue;
        }
        for &w_id in &mesh.m_to_w[m_row] {
            let w_row =
                mesh_row_for_canonical_id(w_id, mesh.w_points.len(), w_has_two_placeholders)
                    .ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("m row {m_row} canonicals invalid W vertex {w_id}"),
                        )
                    })?;
            let slot = usize::try_from(n_w_to_m[w_row]).map_err(|_| {
                io::Error::new(io::ErrorKind::InvalidData, "negative rebuilt W degree")
            })?;
            if slot >= width {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("W vertex {w_id} exceeds neighbor width {width}"),
                ));
            }
            w_to_m[w_row][slot] = m_id;
            n_w_to_m[w_row] += 1;
        }
    }
    for w_row in 0..w_to_m.len() {
        let count = usize::try_from(n_w_to_m[w_row]).unwrap_or(0);
        if count > 0 && count < width {
            let fill = w_to_m[w_row][0];
            w_to_m[w_row][count..].fill(fill);
        }
    }
    mesh.w_to_m = w_to_m;
    mesh.n_w_to_m = n_w_to_m;
    Ok(())
}

pub fn unstructured_dimc(mesh: &UnstructuredMesh) -> usize {
    mesh.n_w_to_m
        .iter()
        .filter_map(|&value| usize::try_from(value).ok())
        .chain(mesh.w_to_m.iter().map(Vec::len))
        .max()
        .unwrap_or(0)
        .max(7)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::LonLatPoint;

    fn two_triangle_disk() -> UnstructuredMesh {
        let point = |lon, lat| LonLatPoint { lon, lat };
        UnstructuredMesh {
            m_points: vec![
                point(0.0, 0.0),
                point(0.0, 0.0),
                point(0.6, 0.3),
                point(0.3, 0.6),
            ],
            w_points: vec![
                point(0.0, 0.0),
                point(0.0, 0.0),
                point(0.0, 0.0),
                point(1.0, 0.0),
                point(1.0, 1.0),
                point(0.0, 1.0),
            ],
            m_to_w: vec![[1, 1, 1], [1, 1, 1], [2, 3, 4], [2, 4, 5]],
            w_to_m: vec![
                vec![1; 7],
                vec![1; 7],
                vec![2, 3, 1, 1, 1, 1, 1],
                vec![2; 7],
                vec![2, 3, 1, 1, 1, 1, 1],
                vec![3; 7],
            ],
            n_w_to_m: vec![0, 0, 2, 1, 2, 1],
        }
    }

    #[test]
    fn final_triangle_adapter_reports_one_closed_boundary_loop() {
        let report = check_unstructured_mesh_topology(&two_triangle_disk());

        assert!(report.is_consistent(), "{:?}", report.violations);
        assert_eq!(report.boundary_loop_count, 1);
        assert_eq!(report.boundary_vertex_degree_violation_count, 0);
        assert_eq!(report.euler_characteristic, Some(1));
        assert_eq!(report.expected_euler_characteristic, Some(1));
    }

    #[test]
    fn compact_disk_keeps_a_physical_vertex_at_the_origin() {
        let mut mesh = two_triangle_disk();
        mesh.m_points.remove(0);
        mesh.w_points.remove(0);
        mesh.m_to_w.remove(0);
        mesh.w_to_m.remove(0);
        mesh.n_w_to_m.remove(0);

        let report = check_unstructured_mesh_topology(&mesh);
        assert!(report.is_consistent(), "{:?}", report.violations);
        assert_eq!(report.boundary_loop_count, 1);
        assert_eq!(report.euler_characteristic, Some(1));
    }

    #[test]
    fn final_triangle_adapter_rejects_boundary_vertex_junction() {
        let point = |lon, lat| LonLatPoint { lon, lat };
        let mesh = UnstructuredMesh {
            m_points: vec![
                point(0.0, 0.0),
                point(0.0, 0.0),
                point(0.3, 0.3),
                point(-0.3, -0.3),
            ],
            w_points: vec![
                point(0.0, 0.0),
                point(0.0, 0.0),
                point(0.0, 0.0),
                point(1.0, 0.0),
                point(0.0, 1.0),
                point(-1.0, 0.0),
                point(0.0, -1.0),
            ],
            m_to_w: vec![[1, 1, 1], [1, 1, 1], [2, 3, 4], [2, 5, 6]],
            w_to_m: vec![
                vec![1; 7],
                vec![1; 7],
                vec![2, 3, 1, 1, 1, 1, 1],
                vec![2; 7],
                vec![2; 7],
                vec![3; 7],
                vec![3; 7],
            ],
            n_w_to_m: vec![0, 0, 2, 1, 1, 1, 1],
        };

        let report = check_unstructured_mesh_topology(&mesh);

        assert!(!report.is_consistent());
        assert_eq!(report.boundary_vertex_degree_violation_count, 1);
        assert!(report
            .violations
            .iter()
            .any(|violation| violation.contains("boundary_vertex_degree")));
    }

    #[test]
    fn split_vertex_fans_preserves_cells_and_rebuilds_reverse_neighbors() {
        let point = |lon, lat| LonLatPoint { lon, lat };
        let mut mesh = UnstructuredMesh {
            m_points: vec![
                point(0.0, 0.0),
                point(0.0, 0.0),
                point(0.0, 1.0),
                point(0.0, -1.0),
            ],
            w_points: vec![
                point(0.0, 0.0),
                point(0.0, 0.0),
                point(0.0, 0.0),
                point(1.0, 0.0),
                point(0.0, 1.0),
                point(-1.0, 0.0),
                point(0.0, -1.0),
            ],
            m_to_w: vec![[1, 1, 1], [1, 1, 1], [2, 3, 4], [2, 5, 6]],
            w_to_m: vec![
                vec![1; 7],
                vec![1; 7],
                vec![2, 3, 1, 1, 1, 1, 1],
                vec![2; 7],
                vec![2; 7],
                vec![3; 7],
                vec![3; 7],
            ],
            n_w_to_m: vec![0, 0, 2, 1, 1, 1, 1],
        };

        let sources = split_non_manifold_triangle_vertex_fans(&mut mesh).unwrap();

        assert_eq!(sources, vec![2]);
        assert_eq!(mesh.m_points.len(), 4);
        assert_eq!(mesh.w_points.len(), 8);
        assert_ne!(mesh.m_to_w[2][0], mesh.m_to_w[3][0]);
        assert!(check_unstructured_mesh_topology(&mesh).is_consistent());
    }

    #[test]
    fn check_gridfile_mesh_points_topology_matches_unstructured_mesh_checker() {
        use crate::GridfileMeshPoints;

        let make_points = |one_placeholder: bool| {
            let offset = if one_placeholder { 1 } else { 0 };
            let m_len = if one_placeholder { 3 } else { 4 };
            let w_len = if one_placeholder { 5 } else { 6 };
            let mut m_lon = vec![0.0; m_len];
            let mut m_lat = vec![0.0; m_len];
            m_lon[2 - offset] = 0.6;
            m_lat[2 - offset] = 0.3;
            m_lon[3 - offset] = 0.3;
            m_lat[3 - offset] = 0.6;
            let mut w_lon = vec![0.0; w_len];
            let mut w_lat = vec![0.0; w_len];
            w_lon[3 - offset] = 1.0;
            w_lat[3 - offset] = 0.0;
            w_lon[4 - offset] = 1.0;
            w_lat[4 - offset] = 1.0;
            w_lon[5 - offset] = 0.0;
            w_lat[5 - offset] = 1.0;
            let mut m_to_w = if one_placeholder {
                vec![1, 1, 1, 2, 3, 4, 2, 4, 5]
            } else {
                vec![1, 1, 1, 1, 1, 1, 2, 3, 4, 2, 4, 5]
            };
            let _ = &mut m_to_w;
            let mut w_to_m = vec![1i32; w_len * 7];
            let mut n_w = vec![0i32; w_len];
            let put = |w_to_m: &mut [i32], n_w: &mut [i32], row: usize, vals: &[i32]| {
                n_w[row] = vals.len() as i32;
                for (i, &v) in vals.iter().enumerate() {
                    w_to_m[row * 7 + i] = v;
                }
            };
            put(&mut w_to_m, &mut n_w, 2 - offset, &[2, 3]);
            put(&mut w_to_m, &mut n_w, 3 - offset, &[2]);
            put(&mut w_to_m, &mut n_w, 4 - offset, &[2, 3]);
            put(&mut w_to_m, &mut n_w, 5 - offset, &[3]);
            GridfileMeshPoints {
                m_lon,
                m_lat,
                w_lon,
                w_lat,
                m_to_w,
                m_refine_level: Vec::new(),
                m_refine_level_orig: Vec::new(),
                m_ngr: Vec::new(),
                w_to_m,
                w_to_m_width: 7,
                n_w,
                w_refine_level: Vec::new(),
                w_refine_level_orig: Vec::new(),
                w_ngr: Vec::new(),
            }
        };

        for one_placeholder in [false, true] {
            let points = make_points(one_placeholder);
            let umesh =
                crate::mpas_gridfile_writers::unstructured_mesh_from_gridfile_points_borrowed(
                    &points,
                )
                .unwrap();
            let expected = check_unstructured_mesh_topology(&umesh);
            let actual = check_gridfile_mesh_points_topology(&points);
            assert_eq!(actual.m_rows, expected.m_rows);
            assert_eq!(actual.w_rows, expected.w_rows);
            assert_eq!(actual.boundary_loop_count, expected.boundary_loop_count);
            assert_eq!(
                actual.boundary_vertex_degree_violation_count,
                expected.boundary_vertex_degree_violation_count
            );
            assert_eq!(actual.euler_characteristic, expected.euler_characteristic);
            assert_eq!(
                actual.expected_euler_characteristic,
                expected.expected_euler_characteristic
            );
            assert_eq!(actual.violations, expected.violations);
        }

        // Non-manifold pinch (two triangles sharing only W vertex 2)
        let pinched = GridfileMeshPoints {
            m_lon: vec![0.0, 0.0, 0.3, -0.3],
            m_lat: vec![0.0, 0.0, 0.3, -0.3],
            w_lon: vec![0.0, 0.0, 0.0, 1.0, 0.0, -1.0, 0.0],
            w_lat: vec![0.0, 0.0, 0.0, 0.0, 1.0, 0.0, -1.0],
            m_to_w: vec![1, 1, 1, 1, 1, 1, 2, 3, 4, 2, 5, 6],
            m_refine_level: Vec::new(),
            m_refine_level_orig: Vec::new(),
            m_ngr: Vec::new(),
            w_to_m: vec![
                1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 3, 1, 1, 1, 1, 1, 2, 1, 1, 1, 1, 1, 1,
                2, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1, 3, 1, 1, 1, 1, 1, 1,
            ],
            w_to_m_width: 7,
            n_w: vec![0, 0, 2, 1, 1, 1, 1],
            w_refine_level: Vec::new(),
            w_refine_level_orig: Vec::new(),
            w_ngr: Vec::new(),
        };
        let umesh_pinched =
            crate::mpas_gridfile_writers::unstructured_mesh_from_gridfile_points_borrowed(&pinched)
                .unwrap();
        let expected_p = check_unstructured_mesh_topology(&umesh_pinched);
        let actual_p = check_gridfile_mesh_points_topology(&pinched);
        assert_eq!(actual_p.violations, expected_p.violations);
        assert_eq!(
            actual_p.boundary_vertex_degree_violation_count,
            expected_p.boundary_vertex_degree_violation_count
        );
    }
}
