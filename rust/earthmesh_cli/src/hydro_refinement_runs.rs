//! Rerunning the refine pipeline against a hydro target field.
//!
//! `hydro_refinement_adapter` turns a hydro plan into a target field; this
//! writes the namelist that asks for it and runs the pipeline again. That
//! second half is orchestration, so it lives with the pipeline in the CLI
//! rather than with the field in the input layer.

use std::fs;
use std::io;
use std::path::{Path, PathBuf};

use earthmesh_core::{EarthmeshConfig, RefineConfig};
use earthmesh_hfield::EARTH_RADIUS_METERS;

use crate::hydro_refinement_adapter::*;
use crate::{HfieldRefineOptions, RefinePipelineRunReport};

fn invalid(message: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidInput, message.into())
}

#[derive(Clone, Debug)]
pub struct HydroRefinementAdapterReport {
    pub adapter_namelist: PathBuf,
    pub target: HydroTargetFieldSummary,
    pub pipeline: RefinePipelineRunReport,
}

impl HydroRefinementAdapterReport {
    /// Final production gridfile written by the Method-C rerun.
    pub fn final_gridfile(&self) -> &Path {
        &self.pipeline.output.output
    }
}

pub fn run_hydro_refinement_adapter(
    source_namelist: impl AsRef<Path>,
    initial_gridfile: impl AsRef<Path>,
    cells_geojson: impl AsRef<Path>,
    target_levels_json: impl AsRef<Path>,
    adapter_namelist: impl AsRef<Path>,
    workdir: impl AsRef<Path>,
    max_tris: usize,
    source_gridnum_perdegree: Option<usize>,
) -> io::Result<HydroRefinementAdapterReport> {
    run_refinement_adapter_with_controls(
        source_namelist,
        initial_gridfile,
        cells_geojson,
        target_levels_json,
        adapter_namelist,
        workdir,
        max_tris,
        source_gridnum_perdegree,
        None,
        None,
        false,
    )
}

/// Execute one quality-driven local refinement with enough spring relaxation
/// to judge the resulting cell shapes rather than an under-relaxed transition.
/// Unspecified iteration counts remain unspecified so Method-C keeps its
/// canonical 5000-atmosphere / 2000-surface policy.
pub fn run_quality_refinement_adapter(
    source_namelist: impl AsRef<Path>,
    initial_gridfile: impl AsRef<Path>,
    cells_geojson: impl AsRef<Path>,
    target_levels_json: impl AsRef<Path>,
    adapter_namelist: impl AsRef<Path>,
    workdir: impl AsRef<Path>,
    max_tris: usize,
    source_gridnum_perdegree: Option<usize>,
) -> io::Result<HydroRefinementAdapterReport> {
    const MIN_QUALITY_REPAIR_SPRING_ITERATIONS: i32 = 20;
    run_refinement_adapter_with_controls(
        source_namelist,
        initial_gridfile,
        cells_geojson,
        target_levels_json,
        adapter_namelist,
        workdir,
        max_tris,
        source_gridnum_perdegree,
        None,
        Some(MIN_QUALITY_REPAIR_SPRING_ITERATIONS),
        true,
    )
}

/// Execute the hydro adapter while optionally tightening (never loosening) the
/// source HField gradation. The closed-loop quality gate uses this for one
/// bounded physical retry when a deep refinement transition is too abrupt.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_hydro_refinement_adapter_with_gradation_cap(
    source_namelist: impl AsRef<Path>,
    initial_gridfile: impl AsRef<Path>,
    cells_geojson: impl AsRef<Path>,
    target_levels_json: impl AsRef<Path>,
    adapter_namelist: impl AsRef<Path>,
    workdir: impl AsRef<Path>,
    max_tris: usize,
    source_gridnum_perdegree: Option<usize>,
    hfield_g_cap: Option<f64>,
) -> io::Result<HydroRefinementAdapterReport> {
    run_refinement_adapter_with_controls(
        source_namelist,
        initial_gridfile,
        cells_geojson,
        target_levels_json,
        adapter_namelist,
        workdir,
        max_tris,
        source_gridnum_perdegree,
        hfield_g_cap,
        None,
        false,
    )
}

#[allow(clippy::too_many_arguments)]
fn run_refinement_adapter_with_controls(
    source_namelist: impl AsRef<Path>,
    initial_gridfile: impl AsRef<Path>,
    cells_geojson: impl AsRef<Path>,
    target_levels_json: impl AsRef<Path>,
    adapter_namelist: impl AsRef<Path>,
    workdir: impl AsRef<Path>,
    max_tris: usize,
    source_gridnum_perdegree: Option<usize>,
    hfield_g_cap: Option<f64>,
    min_spring_iterations: Option<i32>,
    require_configured_method_c: bool,
) -> io::Result<HydroRefinementAdapterReport> {
    let source = fs::read_to_string(source_namelist.as_ref())?;
    let initial_gridfile = fs::canonicalize(initial_gridfile.as_ref())?;
    let mut config = EarthmeshConfig::from_mkgrd_namelist(&source)
        .map_err(|error| invalid(format!("hydro adapter parse mkgrd: {error}")))?;
    let mut refine = if config.refine && source.to_ascii_lowercase().contains("&mkrefine") {
        RefineConfig::from_mkrefine_namelist_with_external_field(
            &source,
            &config.mesh_type,
            &config.mode_grid,
            true,
        )
        .map_err(|error| invalid(format!("hydro adapter parse mkrefine: {error}")))?
    } else {
        RefineConfig::default()
    };
    apply_minimum_spring_iterations(&mut refine, min_spring_iterations);
    if config.mask_restart {
        return Err(invalid(
            "hydro refinement adapter cannot run through a mask_restart namelist",
        ));
    }
    let adapter_namelist = adapter_namelist.as_ref();
    let isolated_engine_root = adapter_namelist
        .parent()
        .unwrap_or_else(|| Path::new("."))
        .join("engine");
    fs::create_dir_all(&isolated_engine_root)?;
    config.base_dir = format!("{}/", isolated_engine_root.display());
    config.experiment_name = "hydro_refined".to_string();
    // The plan was measured on this exact parent mesh. Rebuilding a new coarse
    // grid from NXP/niter invalidates cell identity and degrades the far field.
    config.mode_file = initial_gridfile.display().to_string();
    config.mode_file_description = "EarthMesh".to_string();
    let configured_backend = config.refine_backend.trim().to_ascii_lowercase();
    let is_cvsm = configured_backend == "cvsm";
    let backend_conflict = !configured_backend.is_empty()
        && configured_backend != "method_c"
        && (require_configured_method_c
            || (!is_cvsm
                && (config.refine
                    || matches!(
                        configured_backend.as_str(),
                        "stretch" | "icon_nest" | "certified"
                    ))));
    if backend_conflict {
        return Err(invalid(format!(
            "local quality/hydro refinement adapter requires method_c backend; refusing to switch configured backend '{configured_backend}'"
        )));
    }
    let cvsm_block = if is_cvsm {
        let cvsm_opts = crate::certified_options::read_cvsm_options(&source)?;
        if cvsm_opts.uniform_only {
            return Err(invalid(
                "hydro refinement adapter cannot refine a uniform_only CVSM project",
            ));
        }
        config.refine_backend = "cvsm".to_string();
        config.refine = true;
        config.mode_file = "none".to_string();
        config.mode_file_description = "none".to_string();
        Some((
            cvsm_opts.maximum_level.clamp(1, 20),
            crate::certified_options::format_cvsm_namelist_section(&cvsm_opts),
        ))
    } else {
        config.refine_backend = "method_c".to_string();
        config.refine = true;
        None
    };
    if config.mode_grid.trim() != "tri" {
        refine.is_transition = true;
    }
    if config.mask_domain_global {
        refine.spring_global_type = 1;
        refine.spring_regional_type = 0;
    } else {
        refine.spring_global_type = 0;
        refine.spring_regional_type = 1;
    }

    let old_hfield = crate::hfield_refine::read_hfield_refine_options(&source)?;
    let source_g = old_hfield.as_ref().map_or(0.2, |options| options.g);
    let g = hfield_g_cap.map_or(source_g, |cap| source_g.min(cap));
    let base_m = old_hfield.as_ref().and_then(|options| options.base_m);
    let effective_base_m = base_m.unwrap_or_else(|| {
        2.0 * std::f64::consts::PI * EARTH_RADIUS_METERS / (5.0 * f64::from(config.nxp))
    });
    let explicit_raster_shape = old_hfield
        .as_ref()
        .is_some_and(|options| options.explicit_raster_shape);
    let mut nlon = old_hfield.as_ref().map_or(720, |options| options.nlon);
    let mut nlat = old_hfield.as_ref().map_or(360, |options| options.nlat);
    let origin_lines = old_hfield
        .as_ref()
        .and_then(|options| options.geographic_origin)
        .map(|(lon, lat)| {
            format!("  NL%hfield_origin_lon = {lon}\n  NL%hfield_origin_lat = {lat}\n")
        })
        .unwrap_or_default();
    let max_cap = cvsm_block.as_ref().map_or(5usize, |(ml, _)| *ml);
    let max_cap_u8 = max_cap.clamp(1, 20) as u8;
    let mut cells_geojson = fs::canonicalize(cells_geojson.as_ref())?;
    let mut target_levels_json = fs::canonicalize(target_levels_json.as_ref())?;
    if let Some((old_cells, old_levels)) = old_hfield
        .as_ref()
        .and_then(HfieldRefineOptions::hydro_target_paths)
    {
        let old_cells = fs::canonicalize(old_cells)?;
        let old_levels = fs::canonicalize(old_levels)?;
        if (old_cells.as_path(), old_levels.as_path())
            != (cells_geojson.as_path(), target_levels_json.as_path())
        {
            (cells_geojson, target_levels_json) = combine_target_sources_with_cap(
                &old_cells,
                &old_levels,
                &cells_geojson,
                &target_levels_json,
                &adapter_namelist
                    .parent()
                    .unwrap_or_else(|| Path::new("."))
                    .join("composed_hfield_inputs"),
                max_cap_u8,
            )?;
            cells_geojson = fs::canonicalize(cells_geojson)?;
            target_levels_json = fs::canonicalize(target_levels_json)?;
        }
    }
    let engine_max_level = |level: usize| {
        level
            .max(
                old_hfield
                    .as_ref()
                    .and_then(|options| options.max_level)
                    .unwrap_or(0),
            )
            .max(refine.max_iter_spc.max(0) as usize)
            .max(refine.max_iter_cal.max(0) as usize)
            .clamp(1, max_cap)
    };
    if is_cvsm && !explicit_raster_shape {
        // Pick the final shape from the composed plan before rasterizing any cells.
        let inputs = HfieldRefineOptions {
            target_cells_geojson: Some(cells_geojson.display().to_string()),
            target_levels_json: Some(target_levels_json.display().to_string()),
            ..Default::default()
        };
        let level = hydro_target_max_level_with_cap(&inputs, max_cap_u8)?;
        (nlon, nlat) = crate::hfield_refine::default_cvsm_hfield_shape(
            effective_base_m,
            engine_max_level(level),
        );
    }
    let target = load_hydro_target_field_with_cap(
        &cells_geojson,
        &target_levels_json,
        effective_base_m,
        g,
        nlon,
        nlat,
        max_cap_u8,
    )?
    .summary;
    let engine_max_level = engine_max_level(usize::from(target.max_level));
    let base_line = base_m
        .map(|value| format!("  NL%hfield_base_m = {value}\n"))
        .unwrap_or_default();
    let shape_lines = if explicit_raster_shape || !is_cvsm {
        format!("  NL%hfield_nlon = {nlon}\n  NL%hfield_nlat = {nlat}\n")
    } else {
        String::new()
    };
    let hfield = format!(
        "&hfield\n  NL%hfield_on = .true.\n  NL%hfield_g = {g}\n  NL%hfield_max_level = {}\n{base_line}{origin_lines}{shape_lines}  NL%hfield_target_cells_geojson = {}\n  NL%hfield_target_levels_json = {}\n/\n",
        engine_max_level,
        quote_path(&cells_geojson)?,
        quote_path(&target_levels_json)?,
    );
    let cvsm_section = cvsm_block
        .map(|(_, s)| format!("\n{s}\n"))
        .unwrap_or_default();
    // Target levels are absolute, so replaying realized sources is idempotent.
    // Keeping them enabled also covers cells moved across an original target
    // boundary by the repair pass's spring relaxation.
    let text = format!(
        "{}\n{}\n{}{}",
        config.to_mkgrd_namelist(),
        refine.to_mkrefine_namelist(),
        hfield,
        cvsm_section,
    );
    crate::ensure_parent_dir(adapter_namelist)?;
    fs::write(adapter_namelist, text)?;
    let pipeline = crate::run_refine_pipeline_namelist(
        adapter_namelist,
        workdir,
        max_tris,
        source_gridnum_perdegree,
    )?;
    Ok(HydroRefinementAdapterReport {
        adapter_namelist: adapter_namelist.to_path_buf(),
        target,
        pipeline,
    })
}

fn apply_minimum_spring_iterations(refine: &mut RefineConfig, minimum: Option<i32>) {
    if let Some(minimum) = minimum.filter(|_| refine.niter_refine_specified) {
        refine.niter_refine = refine.niter_refine.max(minimum);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn quality_repair_enforces_a_minimum_spring_budget_without_reducing_overrides() {
        let mut canonical = RefineConfig::default();
        apply_minimum_spring_iterations(&mut canonical, Some(20));
        assert!(!canonical.niter_refine_specified);
        assert_eq!(
            crate::refinement_spring_iterations(&canonical, true).unwrap(),
            5000
        );
        assert_eq!(
            crate::refinement_spring_iterations(&canonical, false).unwrap(),
            2000
        );

        let mut under_relaxed = RefineConfig {
            niter_refine: 1,
            niter_refine_specified: true,
            ..RefineConfig::default()
        };
        apply_minimum_spring_iterations(&mut under_relaxed, Some(20));
        assert_eq!(under_relaxed.niter_refine, 20);
        assert!(under_relaxed.niter_refine_specified);

        let mut expert = RefineConfig {
            niter_refine: 40,
            niter_refine_specified: true,
            ..RefineConfig::default()
        };
        apply_minimum_spring_iterations(&mut expert, Some(20));
        assert_eq!(expert.niter_refine, 40);
    }

    #[test]
    fn quality_refinement_adapter_refuses_non_method_c_backends() {
        let root = std::env::temp_dir().join(format!(
            "earthmesh_hydro_adapter_backend_{}",
            std::process::id()
        ));
        let _ = std::fs::remove_dir_all(&root);
        std::fs::create_dir_all(&root).unwrap();
        let gridfile = root.join("parent.nc4");
        std::fs::write(&gridfile, b"").unwrap();
        let cells = root.join("cells.geojson");
        std::fs::write(&cells, b"{}").unwrap();
        let levels = root.join("levels.json");
        std::fs::write(&levels, b"{}").unwrap();

        for backend in ["stretch", "icon_nest", "cvsm"] {
            let nml = root.join(format!("{backend}.nml"));
            let cfg = EarthmeshConfig {
                experiment_name: format!("test_{backend}"),
                nxp: 4,
                base_dir: format!("{}/", root.display()),
                mesh_type: "earthmesh".to_string(),
                refine_backend: backend.to_string(),
                mode_grid: "tri".to_string(),
                output_format: "ICON".to_string(),
                mask_domain_global: true,
                ..EarthmeshConfig::default()
            };
            std::fs::write(&nml, cfg.to_mkgrd_namelist()).unwrap();
            let err = run_quality_refinement_adapter(
                &nml,
                &gridfile,
                &cells,
                &levels,
                root.join("adapter.nml"),
                &root,
                1000,
                None,
            )
            .unwrap_err();
            assert!(
                err.to_string()
                    .contains("refusing to switch configured backend"),
                "{backend}: {err}"
            );
        }
        let _ = std::fs::remove_dir_all(&root);
    }

    #[test]
    fn format_cvsm_namelist_section_round_trips_inline_and_commented_blocks() {
        for raw in [
            "&cvsm NL%uniform_only = .false., NL%allow_heptagons = 'auto', NL%maximum_level = 7, NL%maximum_cells = 500, NL%gradation_rings_per_level = 4 /\n",
            "&cvsm\n  NL%uniform_only = .false.\n  NL%allow_heptagons = .false.\n  NL%allow_far_side_coarsening = .true.\n  NL%delivery = 'tri'\n  NL%maximum_level = 9\n  NL%maximum_cells = 12345\n/ ! end\n",
        ] {
            let parsed = crate::certified_options::read_cvsm_options(raw).expect("parse input");
            let formatted = crate::certified_options::format_cvsm_namelist_section(&parsed);
            let reparsed =
                crate::certified_options::read_cvsm_options(&formatted).expect("parse formatted");
            assert_eq!(parsed.uniform_only, reparsed.uniform_only);
            assert_eq!(parsed.allow_heptagons, reparsed.allow_heptagons);
            assert_eq!(
                parsed.allow_far_side_coarsening,
                reparsed.allow_far_side_coarsening
            );
            assert_eq!(parsed.maximum_level, reparsed.maximum_level);
            assert_eq!(parsed.maximum_cells, reparsed.maximum_cells);
            assert_eq!(
                parsed.gradation_rings_per_level,
                reparsed.gradation_rings_per_level
            );
        }
    }
}
