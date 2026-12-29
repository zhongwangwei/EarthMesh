//! Model-format delivery for standalone refined final grids.
//!
//! The raw refine pipeline stays native-first.  This helper delegates all
//! model-format exports to the unified [`earthmesh_delivery::ModelDeliveryRegistry`]
//! after the native gridfile has passed shared spherical final admission.

use std::{
    collections::BTreeMap,
    io,
    path::{Path, PathBuf},
};

use earthmesh_core::EarthmeshConfig;
use earthmesh_delivery::{ModelDeliveryPolicy, ModelDeliveryRegistry, ModelDeliveryRequest};
use earthmesh_project::{MeshCellKind, MeshDomainKind, ModelFormat, MpasNetcdfFormat};
use earthmesh_quality::MeshQualityReport;

pub(super) fn write_available_models(
    config: &EarthmeshConfig,
    gridfile: &Path,
    parent: Option<&Path>,
    quality: &MeshQualityReport,
    admitted_points: Option<crate::GridfileMeshPoints>,
    parent_topology_verified: bool,
) -> io::Result<(BTreeMap<&'static str, PathBuf>, Option<String>)> {
    if legacy_unset(config.output_format.trim()) {
        return Ok((
            BTreeMap::new(),
            Some(
                "No model output_format was requested; native final admission still completed"
                    .to_string(),
            ),
        ));
    }
    let _ = domain_kind(config.mesh_type.trim())?;
    let cell = cell_kind(config.mode_grid.trim())?;
    let format = ModelFormat::parse_str(&config.output_format).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "unsupported output_format for refined model delivery: {}",
                config.output_format.trim()
            ),
        )
    })?;
    let mpas_netcdf_format = MpasNetcdfFormat::parse_str(&config.mpas_netcdf_format)
        .map_err(|msg| io::Error::new(io::ErrorKind::InvalidInput, msg))?;
    let nxp = usize::try_from(config.nxp).ok().filter(|&n| n > 0);

    let outcome = ModelDeliveryRegistry::default_registry().deliver(ModelDeliveryRequest {
        gridfile,
        parent,
        quality,
        format,
        cell,
        nxp,
        mpas_netcdf_format,
        admitted_points,
        parent_topology_verified,
        defer_model_exports: config.defer_model_exports,
        policy: ModelDeliveryPolicy::LenientPipeline,
    })?;
    Ok((outcome.artifacts, outcome.skip_reason))
}

fn domain_kind(value: &str) -> io::Result<MeshDomainKind> {
    match value {
        "landmesh" => Ok(MeshDomainKind::Land),
        "oceanmesh" => Ok(MeshDomainKind::Ocean),
        "atmos" | "atmosmesh" => Ok(MeshDomainKind::Atmosphere),
        "LOCmesh" => Ok(MeshDomainKind::Coupled),
        "earthmesh" => Ok(MeshDomainKind::Earth),
        other => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("unsupported mesh_type for refined model delivery: {other}"),
        )),
    }
}

fn cell_kind(value: &str) -> io::Result<MeshCellKind> {
    match value {
        "" | "/tmp" | "hex" => Ok(MeshCellKind::Hex),
        "tri" => Ok(MeshCellKind::Tri),
        other => Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("unsupported mode_grid for refined model delivery: {other}"),
        )),
    }
}

fn legacy_unset(value: &str) -> bool {
    matches!(value, "" | "/tmp")
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fs;

    fn config(mode_grid: &str, output_format: &str) -> EarthmeshConfig {
        EarthmeshConfig {
            mesh_type: "atmosmesh".to_string(),
            mode_grid: mode_grid.to_string(),
            output_format: output_format.to_string(),
            nxp: 3,
            ..EarthmeshConfig::default()
        }
    }

    fn quality(boundary_edges: usize) -> MeshQualityReport {
        use earthmesh_quality::{GeometryMetrics, QualityLevel, TopologyMetrics};
        MeshQualityReport {
            mesh_name: String::new(),
            cell_view: "hex".to_string(),
            tool_version: String::new(),
            geometry: GeometryMetrics::default(),
            topology: TopologyMetrics {
                boundary_edge_count: boundary_edges,
                ..TopologyMetrics::default()
            },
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
    fn legacy_atmos_alias_and_unset_grid_defaults_are_native_only_when_format_unset() {
        let mut config = config("/tmp", "/tmp");
        config.mesh_type = "atmos".to_string();
        let (artifacts, reason) = write_available_models(
            &config,
            Path::new("/no/such/native.nc4"),
            None,
            &quality(0),
            None,
            false,
        )
        .unwrap();
        assert!(artifacts.is_empty());
        assert_eq!(
            reason.as_deref(),
            Some("No model output_format was requested; native final admission still completed")
        );
        assert_eq!(
            domain_kind(config.mesh_type.trim()).unwrap(),
            MeshDomainKind::Atmosphere
        );
        assert_eq!(
            cell_kind(config.mode_grid.trim()).unwrap(),
            MeshCellKind::Hex
        );
    }

    #[test]
    fn defer_model_exports_returns_native_only_reason_without_touching_gridfile() {
        let mut config = config("hex", "MPAS");
        config.defer_model_exports = true;
        let (artifacts, reason) = write_available_models(
            &config,
            Path::new("/no/such/native.nc4"),
            None,
            &quality(0),
            None,
            false,
        )
        .unwrap();
        assert!(artifacts.is_empty());
        assert_eq!(
            reason.as_deref(),
            Some("Model exports deferred; native final admission still completed")
        );
    }

    #[test]
    fn unsupported_target_uses_project_capability_registry_reason() {
        let (artifacts, reason) = write_available_models(
            &config("tri", "MPAS"),
            Path::new("/no/such/native.nc4"),
            None,
            &quality(0),
            None,
            false,
        )
        .unwrap();
        assert!(artifacts.is_empty());
        assert_eq!(
            reason.as_deref(),
            Some("MPAS specialized export requires hexagonal cells")
        );
    }

    #[test]
    fn mpas_missing_context_is_native_only_not_uniform_guess() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh-refine-model-delivery-missing-context-{}",
            std::process::id()
        ));
        let _ = fs::remove_dir_all(&root);
        fs::create_dir_all(&root).unwrap();
        let gridfile = root.join("native.nc4");
        netcdf::create(&gridfile).unwrap().close().unwrap();
        let (artifacts, reason) = write_available_models(
            &config("hex", "MPAS"),
            &gridfile,
            None,
            &quality(0),
            None,
            false,
        )
        .unwrap();
        assert!(artifacts.is_empty());
        assert_eq!(
            reason.as_deref(),
            Some("MPAS model export skipped because the selected native gridfile has no persisted MPAS width context")
        );
        assert!(!root.join("standard").exists());
        fs::remove_dir_all(root).unwrap();
    }
}
