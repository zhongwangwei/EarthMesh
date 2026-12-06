//! Read the CLI completion record, never infer delivery from directory contents.

use earthmesh_project::{ModelFormat, ProjectConfig, ProjectTargetTriple};
use serde_json::{json, Value};
use std::{
    fs,
    path::{Path, PathBuf},
};

fn scoped_file(root: &Path, value: Option<&str>) -> Result<PathBuf, String> {
    let value = value
        .filter(|s| !s.trim().is_empty())
        .ok_or("Project delivery is missing an artifact path")?;
    let path = root
        .join(value)
        .canonicalize()
        .map_err(|e| format!("Project delivery artifact {value}: {e}"))?;
    if !path.starts_with(root) || !path.is_file() {
        return Err(format!(
            "Project delivery artifact is not a file within this run: {}",
            path.display()
        ));
    }
    Ok(path)
}

fn read_json(path: &Path) -> Result<Value, String> {
    let bytes = fs::read(path).map_err(|e| format!("read {}: {e}", path.display()))?;
    serde_json::from_slice(&bytes)
        .map_err(|e| format!("invalid Project delivery JSON {}: {e}", path.display()))
}

pub(crate) fn read_project_delivery(
    cfg: &ProjectConfig,
    run_dir: &Path,
    final_gridfile: Option<&str>,
    reported: Option<&str>,
    ok: bool,
) -> Result<Option<Value>, String> {
    // Old engines can complete a native mesh without reporting actual model delivery.
    let Some(reported) = reported.filter(|_| ok) else {
        return Ok(None);
    };
    let root = run_dir
        .canonicalize()
        .map_err(|e| format!("resolve run directory: {e}"))?;
    let path = scoped_file(&root, Some(reported))?;
    let mut report = read_json(&path)?;
    let target = ProjectTargetTriple::from(&cfg.target);
    if report["schema_version"] != 1
        || report["kind"] != "earthmesh_project_delivery"
        || report["target"] != json!(target)
        || report["capability"] != json!(target.output_delivery())
    {
        return Err("Project delivery schema or configured target does not match this run".into());
    }
    let gridfile = scoped_file(&root, report["gridfile"].as_str())?;
    if gridfile != scoped_file(&root, final_gridfile)? {
        return Err("Project delivery does not reference the selected final gridfile".into());
    }
    let quality_path = scoped_file(&root, report["final_quality"]["report"].as_str())?;
    let quality = read_json(&quality_path)?;
    if quality["kind"] != "earthmesh_mesh_quality"
        || !matches!(quality["verdict"].as_str(), Some("pass" | "warn" | "fail"))
        || quality["verdict"] != report["final_quality"]["verdict"]
        || scoped_file(&root, quality["mesh_name"].as_str())? != gridfile
    {
        return Err(
            "Project delivery final quality does not match the selected mesh/verdict".into(),
        );
    }
    let adapter_skipped = cfg.target.model_format == ModelFormat::Icon
        && cfg.target.cell == earthmesh_project::MeshCellKind::Tri
        && report["model_delivery_status"] == "native_only"
        && report["skipped_reason"]
            .as_str()
            .and_then(|reason| reason.strip_prefix("ICON adapter skipped: "))
            .is_some_and(|reason| !reason.trim().is_empty());
    let native_only = target.skipped_adapter_reason().is_some()
        || (cfg.target.model_format == ModelFormat::CoLM && cfg.delivery.colm_mesh.is_none())
        || adapter_skipped;
    let expected_status = if native_only {
        "native_only"
    } else {
        "model_delivered"
    };
    if report["model_delivery_status"] != expected_status
        || (native_only
            && report["skipped_reason"]
                .as_str()
                .is_none_or(|s| s.trim().is_empty()))
        || (!native_only && !report["skipped_reason"].is_null())
    {
        return Err("Project delivery status/reason conflicts with the configured delivery".into());
    }
    let artifacts = report["model_artifacts"]
        .as_object_mut()
        .ok_or("Project delivery model_artifacts must be an object")?;
    let expected: &[&str] = if native_only {
        &[]
    } else {
        match cfg.target.model_format {
            ModelFormat::CoLM => &["colm_mesh_input"],
            ModelFormat::Icon => &["icon_mesh_input"],
            ModelFormat::Fvcom => &["fvcom_mesh_input"],
            ModelFormat::MpasSimple => &["mpas_mesh_input"],
            ModelFormat::Mpas | ModelFormat::MpasOcean => &["mpas_mesh_input", "mpas_graph_info"],
        }
    };
    // A nested ICON run adds its nests, their grid_nml and a summary to the
    // global grid every ICON delivery has. Both when refinement is disabled and
    // when an enabled IconNest run finds no demand above base, CLI delivers a
    // uniform ICON grid (`icon_mesh_input` only), so require nest metadata only
    // when nest artifacts are actually present.
    let icon_nest_allowed = !native_only
        && cfg.target.model_format == ModelFormat::Icon
        && cfg.refinement.backend == earthmesh_project::RefinementBackend::IconNest;
    let is_nest_key = |key: &str| {
        key == "icon_grid_nml"
            || key == "icon_nest_summary"
            || key
                .strip_prefix("icon_nest_dom")
                .is_some_and(|n| n.len() == 2 && n.bytes().all(|b| b.is_ascii_digit()))
    };
    let extra = |key: &str| icon_nest_allowed && is_nest_key(key);
    let has_nest_artifacts = artifacts.keys().any(|key| is_nest_key(key));
    let nested = has_nest_artifacts;
    let core = artifacts.keys().filter(|key| !extra(key)).count();
    if core != expected.len()
        || expected.iter().any(|key| !artifacts.contains_key(*key))
        || (nested
            && !(artifacts.contains_key("icon_grid_nml")
                && artifacts.contains_key("icon_nest_summary")))
    {
        return Err("Project delivery artifact keys conflict with its target/status".into());
    }
    for value in artifacts.values_mut() {
        *value = json!(scoped_file(&root, value.as_str())?);
    }
    report["gridfile"] = json!(gridfile);
    report["final_quality"]["report"] = json!(quality_path);
    Ok(Some(json!({ "report_path": path, "report": report })))
}

#[cfg(test)]
mod tests {
    use super::*;
    use earthmesh_project::{DomainConfig, MeshIntentPreset, ResolutionSpec};

    #[test]
    fn delivery_record_requires_current_selected_mesh_quality_status_and_scoped_files() {
        let root = std::env::temp_dir().join(format!("gui_delivery_{}", std::process::id()));
        fs::create_dir(&root).unwrap();
        let root = root.canonicalize().unwrap();
        let mut cfg = ProjectConfig::scaffold(
            "delivery",
            MeshIntentPreset::Custom,
            DomainConfig::Global,
            ResolutionSpec::Nxp(3),
        );
        cfg.target.model_format = ModelFormat::CoLM;
        fs::write(root.join("native.nc4"), "native").unwrap();
        fs::write(root.join("other.nc4"), "other").unwrap();
        let quality =
            json!({"kind":"earthmesh_mesh_quality", "mesh_name":"native.nc4", "verdict":"warn"});
        fs::write(root.join("quality.json"), quality.to_string()).unwrap();
        let report = json!({"schema_version":1,"kind":"earthmesh_project_delivery",
            "target":ProjectTargetTriple::from(&cfg.target),"capability":"full","gridfile":"native.nc4",
            "final_quality":{"report":"quality.json","verdict":"warn"},
            "model_delivery_status":"native_only","model_artifacts":{},"skipped_reason":"CoLM mesh raster delivery is not configured"});
        let read = |document: &Value, final_gridfile, ok| {
            fs::write(root.join("delivery.json"), document.to_string()).unwrap();
            read_project_delivery(&cfg, &root, final_gridfile, Some("delivery.json"), ok)
        };
        let bundle = read(&report, Some("native.nc4"), true).unwrap().unwrap();
        assert_eq!(bundle["report"]["gridfile"], json!(root.join("native.nc4")));
        assert!(
            read_project_delivery(&cfg, &root, Some("native.nc4"), None, true)
                .unwrap()
                .is_none()
        );
        assert!(read(&report, Some("native.nc4"), false).unwrap().is_none());
        assert!(read(&report, None, true).is_err());
        assert!(read(&report, Some("other.nc4"), true).is_err());
        for (pointer, value) in [
            ("/schema_version", json!(2)),
            ("/kind", json!("unknown")),
            ("/target/kind", json!("wrong")),
            ("/capability", json!("grid_only")),
            ("/gridfile", json!("missing.nc4")),
            ("/final_quality/report", json!(".")),
            ("/final_quality/verdict", json!("pass")),
            ("/model_delivery_status", json!("model_delivered")),
            ("/model_artifacts", json!({"stale":"other.nc4"})),
            ("/skipped_reason", Value::Null),
        ] {
            let mut invalid = report.clone();
            *invalid.pointer_mut(pointer).unwrap() = value;
            assert!(
                read(&invalid, Some("native.nc4"), true).is_err(),
                "{pointer}"
            );
        }
        let mut wrong_quality = quality.clone();
        wrong_quality["mesh_name"] = json!("other.nc4");
        fs::write(root.join("quality.json"), wrong_quality.to_string()).unwrap();
        assert!(read(&report, Some("native.nc4"), true).is_err());
        assert!(scoped_file(&root, root.parent().unwrap().to_str()).is_err());
        #[cfg(unix)]
        {
            std::os::unix::fs::symlink(std::env::current_exe().unwrap(), root.join("escape"))
                .unwrap();
            assert!(scoped_file(&root, Some("escape")).is_err());
        }
        fs::write(root.join("quality.json"), quality.to_string()).unwrap();
        let mut icon_cfg = cfg.clone();
        icon_cfg.target.cell = earthmesh_project::MeshCellKind::Tri;
        icon_cfg.target.model_format = ModelFormat::Icon;
        let read_icon = |document: &Value| {
            fs::write(root.join("delivery.json"), document.to_string()).unwrap();
            read_project_delivery(
                &icon_cfg,
                &root,
                Some("native.nc4"),
                Some("delivery.json"),
                true,
            )
        };
        // A nested ICON run delivers its nests, grid_nml and summary beside
        // the global grid; only an IconNest project may carry them.
        fs::write(root.join("nest.nc"), "nest").unwrap();
        fs::write(root.join("grid_nml.txt"), "nml").unwrap();
        fs::write(root.join("summary.json"), "{}").unwrap();
        let mut nested = report.clone();
        nested["target"] = json!(ProjectTargetTriple::from(&icon_cfg.target));
        nested["model_delivery_status"] = json!("model_delivered");
        nested["skipped_reason"] = Value::Null;
        nested["model_artifacts"] = json!({"icon_mesh_input":"other.nc4",
            "icon_nest_dom02":"nest.nc","icon_grid_nml":"grid_nml.txt",
            "icon_nest_summary":"summary.json"});
        assert!(read_icon(&nested).is_err(), "extra keys without IconNest");
        let mut nest_cfg = icon_cfg.clone();
        nest_cfg.refinement.backend = earthmesh_project::RefinementBackend::IconNest;
        nest_cfg.refinement.enabled = true;
        let read_nest = |document: &Value| {
            fs::write(root.join("delivery.json"), document.to_string()).unwrap();
            read_project_delivery(
                &nest_cfg,
                &root,
                Some("native.nc4"),
                Some("delivery.json"),
                true,
            )
        };
        assert!(read_nest(&nested).unwrap().is_some());
        let mut no_nml = nested.clone();
        no_nml["model_artifacts"]
            .as_object_mut()
            .unwrap()
            .remove("icon_grid_nml");
        assert!(
            read_nest(&no_nml).is_err(),
            "a nest set without its grid_nml"
        );
        let mut uniform_icon = report.clone();
        uniform_icon["target"] = json!(ProjectTargetTriple::from(&icon_cfg.target));
        uniform_icon["model_delivery_status"] = json!("model_delivered");
        uniform_icon["skipped_reason"] = Value::Null;
        uniform_icon["model_artifacts"] = json!({"icon_mesh_input":"other.nc4"});
        assert!(
            read_nest(&uniform_icon).unwrap().is_some(),
            "enabled IconNest run with no demand above base delivering uniform ICON must succeed"
        );
        let mut disabled_nest_cfg = nest_cfg.clone();
        disabled_nest_cfg.refinement.enabled = false;
        fs::write(root.join("delivery.json"), uniform_icon.to_string()).unwrap();
        assert!(
            read_project_delivery(
                &disabled_nest_cfg,
                &root,
                Some("native.nc4"),
                Some("delivery.json"),
                true,
            )
            .unwrap()
            .is_some(),
            "uniform ICON run with IconNest backend and refinement disabled must succeed"
        );
        let mut junk = nested.clone();
        junk["model_artifacts"]["icon_nest_domxx"] = json!("nest.nc");
        assert!(read_nest(&junk).is_err(), "an unknown extra key");
        let mut adapter_limited = report.clone();
        adapter_limited["target"] = json!(ProjectTargetTriple::from(&icon_cfg.target));
        adapter_limited["skipped_reason"] =
            json!("ICON adapter skipped: ICON regional adapter cannot represent split vertices");
        assert!(read_icon(&adapter_limited).is_ok());
        let mut invalid_skip = adapter_limited.clone();
        invalid_skip["skipped_reason"] = json!("unclassified failure");
        assert!(read_icon(&invalid_skip).is_err());
        invalid_skip["skipped_reason"] = Value::Null;
        assert!(read_icon(&invalid_skip).is_err());
        cfg.target.cell = earthmesh_project::MeshCellKind::Hex;
        cfg.target.model_format = ModelFormat::Mpas;
        let mut delivered = report.clone();
        delivered["target"] = json!(ProjectTargetTriple::from(&cfg.target));
        delivered["model_delivery_status"] = json!("model_delivered");
        delivered["skipped_reason"] = Value::Null;
        delivered["model_artifacts"] =
            json!({"mpas_mesh_input":"other.nc4", "mpas_graph_info":"graph.info"});
        fs::write(root.join("graph.info"), "graph").unwrap();
        fs::write(root.join("delivery.json"), delivered.to_string()).unwrap();
        assert!(read_project_delivery(
            &cfg,
            &root,
            Some("native.nc4"),
            Some("delivery.json"),
            true
        )
        .unwrap()
        .is_some());
        for artifacts in [
            json!({"junk":"native.nc4"}),
            json!({"mpas_graph_info":"graph.info"}),
            json!({"mpas_mesh_input":"missing.nc4", "mpas_graph_info":"graph.info"}),
            json!({"mpas_mesh_input":1, "mpas_graph_info":"graph.info"}),
            json!({"mpas_mesh_input":"other.nc4", "mpas_graph_info":"graph.info", "extra":"native.nc4"}),
        ] {
            delivered["model_artifacts"] = artifacts;
            fs::write(root.join("delivery.json"), delivered.to_string()).unwrap();
            assert!(read_project_delivery(
                &cfg,
                &root,
                Some("native.nc4"),
                Some("delivery.json"),
                true
            )
            .is_err());
        }
        fs::remove_dir_all(root).unwrap();
    }
}
