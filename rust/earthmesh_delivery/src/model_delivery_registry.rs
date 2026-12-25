//! Unified, declarative model-delivery adapter registry.
//!
//! Adding a new earth-system model requires:
//! 1. Adding one [`earthmesh_project::ModelSpec`] entry in `earthmesh_project`.
//! 2. Implementing [`ModelDeliveryAdapter`] and registering it in
//!    [`ModelDeliveryRegistry::default_registry`].
//!
//! Both the refined pipeline and the Project CLI dispatch through this single
//! registry so no per-model `match` chains are duplicated across callers.

use std::{
    collections::BTreeMap,
    fs, io,
    path::{Path, PathBuf},
};

use earthmesh_project::{MeshCellKind, ModelFormat, MpasNetcdfFormat};
use earthmesh_quality::MeshQualityReport;

/// Whether a missing precondition (e.g., absent OBC on a bounded mesh or
/// absent MPAS width context) causes a graceful skip or a hard error.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ModelDeliveryPolicy {
    /// Used by the native-first refine pipeline: skip gracefully when optional
    /// producer metadata is absent or an adapter cannot represent the mesh.
    LenientPipeline,
    /// Used by explicit Project delivery: surface missing OBC/width context as
    /// errors while still skipping unsupported cell kinds or `Unsupported` errors.
    StrictProject,
}

/// Complete, model-agnostic input handed to a [`ModelDeliveryAdapter`].
pub struct ModelDeliveryRequest<'a> {
    pub gridfile: &'a Path,
    pub parent: Option<&'a Path>,
    pub quality: &'a MeshQualityReport,
    pub format: ModelFormat,
    pub cell: MeshCellKind,
    pub nxp: Option<usize>,
    pub mpas_netcdf_format: MpasNetcdfFormat,
    pub admitted_points: Option<crate::GridfileMeshPoints>,
    pub parent_topology_verified: bool,
    pub defer_model_exports: bool,
    pub policy: ModelDeliveryPolicy,
}

/// Result of dispatching a [`ModelDeliveryRequest`] through the registry.
#[derive(Debug, Default)]
pub struct ModelDeliveryOutcome {
    pub artifacts: BTreeMap<&'static str, PathBuf>,
    pub skip_reason: Option<String>,
    pub summary_kv: Vec<(&'static str, String)>,
}

/// Thin adapter translating an admitted native gridfile into one model's files.
pub trait ModelDeliveryAdapter: Send + Sync {
    fn formats(&self) -> &'static [ModelFormat];
    fn deliver(&self, request: ModelDeliveryRequest<'_>) -> io::Result<ModelDeliveryOutcome>;
}

/// Registry mapping [`ModelFormat`] values to their [`ModelDeliveryAdapter`].
#[derive(Default)]
pub struct ModelDeliveryRegistry {
    adapters: Vec<Box<dyn ModelDeliveryAdapter>>,
}

impl ModelDeliveryRegistry {
    pub fn new() -> Self {
        Self {
            adapters: Vec::new(),
        }
    }

    pub fn register(&mut self, adapter: Box<dyn ModelDeliveryAdapter>) {
        self.adapters.push(adapter);
    }

    pub fn adapter_for(&self, format: ModelFormat) -> Option<&dyn ModelDeliveryAdapter> {
        self.adapters
            .iter()
            .find(|adapter| adapter.formats().contains(&format))
            .map(|adapter| adapter.as_ref())
    }

    pub fn default_registry() -> Self {
        let mut registry = Self::new();
        registry.register(Box::new(MpasDeliveryAdapter));
        registry.register(Box::new(IconDeliveryAdapter));
        registry.register(Box::new(FvcomDeliveryAdapter));
        registry.register(Box::new(ColmDeliveryAdapter));
        registry
    }

    pub fn deliver(&self, request: ModelDeliveryRequest<'_>) -> io::Result<ModelDeliveryOutcome> {
        if request.defer_model_exports {
            return Ok(ModelDeliveryOutcome {
                skip_reason: Some(
                    "Model exports deferred; native final admission still completed".to_string(),
                ),
                ..ModelDeliveryOutcome::default()
            });
        }
        let spec = request.format.spec();
        if let Some(required_cell) = spec.required_cell {
            if request.cell != required_cell {
                return Ok(ModelDeliveryOutcome {
                    skip_reason: spec.unsupported_cell_reason.map(str::to_string),
                    ..ModelDeliveryOutcome::default()
                });
            }
        }
        let adapter = self.adapter_for(request.format).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::Unsupported,
                format!("no delivery adapter registered for {}", spec.canonical_name),
            )
        })?;
        adapter.deliver(request)
    }
}

fn standard_dir(gridfile: &Path) -> PathBuf {
    gridfile
        .parent()
        .unwrap_or_else(|| Path::new("."))
        .join("standard")
}

fn gridfile_stem(gridfile: &Path) -> String {
    gridfile
        .file_stem()
        .and_then(|stem| stem.to_str())
        .unwrap_or("gridfile")
        .to_string()
}

fn standard_output_dir(gridfile: &Path, prefix: &str) -> io::Result<PathBuf> {
    let output = standard_dir(gridfile).join(format!("{prefix}_{}", gridfile_stem(gridfile)));
    fs::create_dir_all(&output)?;
    Ok(output)
}

fn standard_output_file(gridfile: &Path, prefix: &str, extension: &str) -> io::Result<PathBuf> {
    let output = standard_dir(gridfile).join(format!(
        "{prefix}_{}.{}",
        gridfile_stem(gridfile),
        extension
    ));
    if let Some(parent) = output.parent() {
        fs::create_dir_all(parent)?;
    }
    Ok(output)
}

fn regional_parent<'a>(request: &ModelDeliveryRequest<'a>) -> Option<&'a Path> {
    if request.quality.topology.boundary_edge_count > 0 {
        request
            .parent
            .filter(|candidate| *candidate != request.gridfile)
    } else {
        None
    }
}

struct MpasDeliveryAdapter;

impl ModelDeliveryAdapter for MpasDeliveryAdapter {
    fn formats(&self) -> &'static [ModelFormat] {
        &[
            ModelFormat::Mpas,
            ModelFormat::MpasOcean,
            ModelFormat::MpasSimple,
        ]
    }

    fn deliver(&self, request: ModelDeliveryRequest<'_>) -> io::Result<ModelDeliveryOutcome> {
        let regional = request.quality.topology.boundary_edge_count > 0;
        let parent = regional_parent(&request);
        if request.policy == ModelDeliveryPolicy::LenientPipeline {
            if crate::mpas_gridfile_context::read_mpas_gridfile_context(request.gridfile)?.is_none()
            {
                return Ok(ModelDeliveryOutcome {
                    skip_reason: Some(
                        "MPAS model export skipped because the selected native gridfile has no persisted MPAS width context"
                            .to_string(),
                    ),
                    ..ModelDeliveryOutcome::default()
                });
            }
            if regional && parent.is_none() {
                return Ok(ModelDeliveryOutcome {
                    skip_reason: Some(
                        "MPAS regional model export skipped because no closed parent gridfile was provided"
                            .to_string(),
                    ),
                    ..ModelDeliveryOutcome::default()
                });
            }
            if let Some(parent_path) = parent {
                if crate::mpas_gridfile_context::read_mpas_gridfile_context(parent_path)?.is_none()
                {
                    return Ok(ModelDeliveryOutcome {
                        skip_reason: Some(
                            "MPAS regional model export skipped because the parent gridfile has no persisted MPAS width context"
                                .to_string(),
                        ),
                        ..ModelDeliveryOutcome::default()
                    });
                }
            }
        }

        let spec = request.format.spec();
        let output = standard_output_dir(request.gridfile, spec.output_prefix)?;
        let quality = request.quality;
        let topology_verified = quality.topology.boundary_edge_count == 0
            && quality.topology.euler_characteristic == 2
            && quality.topology.connected_component_count == 1
            && !quality
                .topology_issues
                .iter()
                .any(|issue| issue.severity == earthmesh_quality::topology::Severity::Fail);
        let selected_topology_verified = quality.geometry.cell_count > 0
            && quality.topology.boundary_vertex_degree_violation_count == 0
            && quality.topology.invalid_vertex_index_count == 0
            && quality.topology.invalid_cell_index_count == 0
            && quality.topology.duplicate_edge_count == 0
            && quality.topology.non_manifold_vertex_fan_count == 0
            && isize::try_from(quality.topology.boundary_loop_count)
                .ok()
                .is_some_and(|loops| {
                    2 * quality.topology.connected_component_count as isize - loops
                        == quality.topology.euler_characteristic
                })
            && !quality.topology_issues.iter().any(|issue| {
                issue.severity == earthmesh_quality::topology::Severity::Fail
                    && !matches!(
                        issue.issue_type,
                        earthmesh_quality::topology::TopologyIssueType::DisconnectedMesh
                            | earthmesh_quality::topology::TopologyIssueType::OrphanCell
                    )
            });

        let (mesh, graph) = match (parent, request.admitted_points) {
            (Some(parent_path), Some(points)) => {
                crate::mpas_gridfile_writers::write_mpas_from_admitted_gridfile_with_verified_parent_and_format(
                    request.gridfile,
                    parent_path,
                    &output,
                    request.format,
                    request.mpas_netcdf_format,
                    points,
                    request.parent_topology_verified,
                    selected_topology_verified,
                )?
            }
            (Some(parent_path), None) => {
                crate::mpas_gridfile_writers::write_mpas_from_final_gridfile_with_parent_and_format(
                    request.gridfile,
                    parent_path,
                    &output,
                    request.format,
                    request.mpas_netcdf_format,
                )?
            }
            (None, Some(points)) => {
                crate::mpas_gridfile_writers::write_mpas_from_admitted_gridfile_with_format(
                    request.gridfile,
                    &output,
                    request.format,
                    request.mpas_netcdf_format,
                    points,
                    topology_verified,
                )?
            }
            (None, None) => crate::mpas_gridfile_writers::write_mpas_from_final_gridfile_with_format(
                request.gridfile,
                &output,
                request.format,
                request.mpas_netcdf_format,
            )?,
        };

        let mut outcome = ModelDeliveryOutcome::default();
        if let Some(parent_path) = parent {
            outcome
                .summary_kv
                .push(("mpas_parent_gridfile", parent_path.display().to_string()));
        }
        outcome
            .summary_kv
            .push(("mpas_mesh_input", mesh.display().to_string()));
        outcome.artifacts.insert(spec.primary_artifact_key, mesh);
        if let Some(graph) = graph {
            outcome
                .summary_kv
                .push(("mpas_graph_info", graph.display().to_string()));
            outcome.artifacts.insert("mpas_graph_info", graph);
        }
        Ok(outcome)
    }
}

struct IconDeliveryAdapter;

impl ModelDeliveryAdapter for IconDeliveryAdapter {
    fn formats(&self) -> &'static [ModelFormat] {
        &[ModelFormat::Icon]
    }

    fn deliver(&self, request: ModelDeliveryRequest<'_>) -> io::Result<ModelDeliveryOutcome> {
        let regional = request.quality.topology.boundary_edge_count > 0;
        let parent = regional_parent(&request);
        if request.policy == ModelDeliveryPolicy::LenientPipeline && regional && parent.is_none() {
            return Ok(ModelDeliveryOutcome {
                skip_reason: Some(
                    "ICON regional model export skipped because no closed parent gridfile was provided"
                        .to_string(),
                ),
                ..ModelDeliveryOutcome::default()
            });
        }
        let nxp = request
            .nxp
            .filter(|&nxp| nxp > 0)
            .ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    "ICON model export requires a positive NXP",
                )
            })?;
        let spec = request.format.spec();
        let output = standard_output_file(
            request.gridfile,
            spec.output_prefix,
            spec.file_extension.unwrap_or("nc4"),
        )?;
        let report = match parent {
            Some(parent_path) => crate::write_icon_from_final_gridfile_with_parent(
                request.gridfile,
                parent_path,
                &output,
                nxp,
            ),
            None => crate::write_icon_from_final_gridfile(request.gridfile, &output, nxp),
        };
        let report = match report {
            Ok(report) => report,
            Err(error) if error.kind() == io::ErrorKind::Unsupported => {
                let reason = match request.policy {
                    ModelDeliveryPolicy::LenientPipeline => {
                        "ICON model export skipped because its adapter cannot represent the selected native grid"
                            .to_string()
                    }
                    ModelDeliveryPolicy::StrictProject => format!("ICON adapter skipped: {error}"),
                };
                return Ok(ModelDeliveryOutcome {
                    skip_reason: Some(reason),
                    ..ModelDeliveryOutcome::default()
                });
            }
            Err(error) => return Err(error),
        };

        let mut outcome = ModelDeliveryOutcome::default();
        if let Some(parent_path) = parent {
            outcome
                .summary_kv
                .push(("icon_parent_gridfile", parent_path.display().to_string()));
        }
        outcome
            .summary_kv
            .push(("icon_mesh_input", report.output.display().to_string()));
        outcome.summary_kv.push((
            "icon_stats",
            format!(
                "icon_cells={} icon_vertices={} icon_edges={} icon_global_grid={}",
                report.cells, report.vertices, report.edges, report.global_grid
            ),
        ));
        outcome
            .artifacts
            .insert(spec.primary_artifact_key, report.output);
        Ok(outcome)
    }
}

struct FvcomDeliveryAdapter;

impl ModelDeliveryAdapter for FvcomDeliveryAdapter {
    fn formats(&self) -> &'static [ModelFormat] {
        &[ModelFormat::Fvcom]
    }

    fn deliver(&self, request: ModelDeliveryRequest<'_>) -> io::Result<ModelDeliveryOutcome> {
        if request.policy == ModelDeliveryPolicy::LenientPipeline
            && request.quality.topology.boundary_edge_count > 0
            && crate::obc_boundary_io::read_gridfile_obc_order(request.gridfile)?.is_none()
        {
            return Ok(ModelDeliveryOutcome {
                skip_reason: Some(
                    "FVCOM model export skipped because a bounded TRI mesh needs embedded OBC context"
                        .to_string(),
                ),
                ..ModelDeliveryOutcome::default()
            });
        }
        let spec = request.format.spec();
        let output = standard_output_file(
            request.gridfile,
            spec.output_prefix,
            spec.file_extension.unwrap_or("2dm"),
        )?;
        let report = crate::write_fvcom_from_final_gridfile(request.gridfile, &output)?;
        let native_dat = crate::write_fvcom_native_dat_from_2dm(&report.output)?;
        let boundary_status = if request.quality.topology.boundary_edge_count == 0 {
            "closed_mesh"
        } else if report.boundary_segments > 0 {
            "open_chains_preserved"
        } else {
            "no_open_chains_classified"
        };

        let mut outcome = ModelDeliveryOutcome::default();
        outcome
            .summary_kv
            .push(("fvcom_boundary_status", boundary_status.to_string()));
        outcome
            .summary_kv
            .push(("fvcom_mesh_input", report.output.display().to_string()));
        outcome.summary_kv.push((
            "fvcom_grd",
            native_dat.grd_output.display().to_string(),
        ));
        outcome.summary_kv.push((
            "fvcom_obc",
            native_dat.obc_output.display().to_string(),
        ));
        outcome.summary_kv.push((
            "fvcom_stats",
            format!(
                "fvcom_triangles={} fvcom_nodes={} fvcom_boundary_segments={} fvcom_obc_nodes={}",
                report.triangles, report.nodes, report.boundary_segments, native_dat.obc_nodes
            ),
        ));
        outcome
            .artifacts
            .insert(spec.primary_artifact_key, report.output);
        outcome
            .artifacts
            .insert("fvcom_grd", native_dat.grd_output);
        outcome
            .artifacts
            .insert("fvcom_obc", native_dat.obc_output);
        Ok(outcome)
    }
}

struct ColmDeliveryAdapter;

impl ModelDeliveryAdapter for ColmDeliveryAdapter {
    fn formats(&self) -> &'static [ModelFormat] {
        &[ModelFormat::CoLM]
    }

    fn deliver(&self, _request: ModelDeliveryRequest<'_>) -> io::Result<ModelDeliveryOutcome> {
        Ok(ModelDeliveryOutcome {
            skip_reason: Some(
                "CoLM standalone refined delivery has no raster delivery specification; native grid and coupling metadata only"
                    .to_string(),
            ),
            ..ModelDeliveryOutcome::default()
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn empty_quality() -> MeshQualityReport {
        use earthmesh_quality::{GeometryMetrics, QualityLevel, TopologyMetrics};
        MeshQualityReport {
            mesh_name: String::new(),
            cell_view: "hex".to_string(),
            tool_version: String::new(),
            geometry: GeometryMetrics::default(),
            topology: TopologyMetrics::default(),
            refine_level_groups: Vec::new(),
            hfield: None,
            adaptive: None,
            gates: Vec::new(),
            worst_cells: Vec::new(),
            repair_cells: Vec::new(),
            topology_issues: Vec::new(),
            operators: earthmesh_quality::operators::UniversalOperatorMetrics::default(),
            verdict: QualityLevel::Pass,
        }
    }

    #[test]
    fn default_registry_covers_every_model_format() {
        let registry = ModelDeliveryRegistry::default_registry();
        for &format in ModelFormat::ALL {
            assert!(
                registry.adapter_for(format).is_some(),
                "missing adapter for {:?}",
                format
            );
        }
    }

    #[test]
    fn registry_enforces_defer_and_cell_kind_from_model_spec() {
        let registry = ModelDeliveryRegistry::default_registry();
        let q = empty_quality();
        let deferred = registry
            .deliver(ModelDeliveryRequest {
                gridfile: Path::new("/no/such/native.nc4"),
                parent: None,
                quality: &q,
                format: ModelFormat::Mpas,
                cell: MeshCellKind::Hex,
                nxp: Some(4),
                mpas_netcdf_format: MpasNetcdfFormat::Netcdf4,
                admitted_points: None,
                parent_topology_verified: false,
                defer_model_exports: true,
                policy: ModelDeliveryPolicy::LenientPipeline,
            })
            .unwrap();
        assert!(deferred.artifacts.is_empty());
        assert_eq!(
            deferred.skip_reason.as_deref(),
            Some("Model exports deferred; native final admission still completed")
        );

        let wrong_cell = registry
            .deliver(ModelDeliveryRequest {
                gridfile: Path::new("/no/such/native.nc4"),
                parent: None,
                quality: &q,
                format: ModelFormat::Mpas,
                cell: MeshCellKind::Tri,
                nxp: Some(4),
                mpas_netcdf_format: MpasNetcdfFormat::Netcdf4,
                admitted_points: None,
                parent_topology_verified: false,
                defer_model_exports: false,
                policy: ModelDeliveryPolicy::StrictProject,
            })
            .unwrap();
        assert!(wrong_cell.artifacts.is_empty());
        assert_eq!(
            wrong_cell.skip_reason.as_deref(),
            Some("MPAS specialized export requires hexagonal cells")
        );
    }
}
