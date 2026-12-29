use std::env;
use std::io::{self, IsTerminal};

use super::cli_args::usage;
use super::cli_colm_netcdf::{run_colm_coupling_csv_to_netcdf, run_colm_mesh_from_gridfile};
use super::cli_hydro_close::{
    run_hydro_close_mask_nmls, run_hydro_close_recipe, run_hydro_composite_close_mask_nmls,
};
use super::cli_hydro_export::{run_cama_reach_export, run_merit_hydro_geojson};
use super::cli_hydro_workflow::{
    run_coastal_band_geojson, run_colm_coupling_from_intersections, run_coupling_quality_from_mesh,
    run_gridfile_cell_polygons, run_hydro_cell_intersections, run_hydro_complete_cell_mask,
    run_hydro_delivery_manifest, run_hydro_mesh_qa, run_hydro_refinement_eval,
    run_hydro_sweep_rank, run_hydro_sweep_recipes, run_hydro_workflow, run_landtype_cell_mask,
    run_mpas_cell_polygons, run_plan_refinement_from_hydro,
};
use super::cli_mkgrd_run::{run_cmrc_merge_preview, run_mkgrd_or_project};
use super::cli_project_hydro::run_project_hydro_postprocess;
use super::cli_project_quality::run_project_quality;
use super::cli_quality::run_mesh_quality;
use super::cli_wizard::{
    run_guided_check, run_guided_hydro, run_guided_init, run_guided_main_menu, run_guided_models,
    run_guided_quality, run_guided_run,
};

/// Returns `Ok(true)` when a real batch execution ran (so `main` records a
/// `run_manifest.json`), or `Ok(false)` for informational, dry-run, or
/// cancelled wizard invocations.
pub(crate) fn run_cli_command() -> Result<bool, String> {
    let mut args = env::args().skip(1);
    let Some(first) = args.next() else {
        if io::stdin().is_terminal() && io::stdout().is_terminal() {
            return run_guided_main_menu();
        }
        return Err(usage("missing command or mkgrd namelist path"));
    };
    if first == "-V" || first == "--version" {
        println!("{}", env!("CARGO_PKG_VERSION"));
        return Ok(false);
    }
    if first == "--studio-protocol" {
        // v3 adds the independent LandType-derived `sea_ratio` project
        // criterion; v5 CMRC's merge criteria and `--cmrc-merge-preview`.
        println!("earthmesh-studio-engine/5");
        return Ok(false);
    }
    if first == "-h" || first == "--help" {
        println!("{}", usage(""));
        return Ok(false);
    }
    if matches!(first.as_str(), "wizard" | "--wizard" | "menu" | "--menu") {
        if let Some(extra) = args.next() {
            return Err(format!("unexpected argument for {first}: {extra}"));
        }
        return run_guided_main_menu();
    }
    if matches!(first.as_str(), "init" | "--init") {
        return run_guided_init(args);
    }
    if matches!(first.as_str(), "check" | "--check") {
        return run_guided_check(args);
    }
    if matches!(first.as_str(), "run" | "--run") {
        return run_guided_run(args);
    }
    if matches!(first.as_str(), "quality" | "--quality") {
        return run_guided_quality(args);
    }
    if matches!(first.as_str(), "models" | "--models") {
        if let Some(extra) = args.next() {
            return Err(format!("unexpected argument for {first}: {extra}"));
        }
        return run_guided_models();
    }
    if first == "hydro" {
        if let Some(extra) = args.next() {
            return Err(format!("unexpected argument for hydro: {extra}"));
        }
        return run_guided_hydro();
    }
    if first == "--cama-reach-jsonl" || first == "--cama-reach-geojson" {
        return run_cama_reach_export(&first, args).map(|()| true);
    }
    if first == "--merit-hydro-geojson" {
        return run_merit_hydro_geojson(args).map(|()| true);
    }
    if first == "--hydro-close-recipe" {
        return run_hydro_close_recipe(args).map(|()| true);
    }
    if first == "--hydro-close-mask-nmls" {
        return run_hydro_close_mask_nmls(args).map(|()| true);
    }
    if first == "--hydro-composite-close-mask-nmls" {
        return run_hydro_composite_close_mask_nmls(args).map(|()| true);
    }
    if first == "--colm-mesh-from-gridfile" {
        return run_colm_mesh_from_gridfile(args).map(|()| true);
    }
    if first == "--colm-coupling-csv-to-netcdf" {
        return run_colm_coupling_csv_to_netcdf(args).map(|()| true);
    }
    if first == "--colm-coupling-from-intersections" {
        return run_colm_coupling_from_intersections(args).map(|()| true);
    }
    if first == "--hydro-mesh-qa" {
        return run_hydro_mesh_qa(args).map(|()| true);
    }
    if first == "--hydro-refinement-eval" {
        return run_hydro_refinement_eval(args).map(|()| true);
    }
    if first == "--hydro-sweep-recipes" {
        return run_hydro_sweep_recipes(args).map(|()| true);
    }
    if first == "--hydro-sweep-rank" {
        return run_hydro_sweep_rank(args).map(|()| true);
    }
    if first == "--hydro-delivery-manifest" {
        return run_hydro_delivery_manifest(args).map(|()| true);
    }
    if first == "--hydro-cell-intersections" {
        return run_hydro_cell_intersections(args).map(|()| true);
    }
    if first == "--hydro-complete-cell-mask" {
        return run_hydro_complete_cell_mask(args).map(|()| true);
    }
    if first == "--coastal-band-geojson" {
        return run_coastal_band_geojson(args).map(|()| true);
    }
    if first == "--mpas-cell-polygons" {
        return run_mpas_cell_polygons(args).map(|()| true);
    }
    if first == "--gridfile-cell-polygons" {
        return run_gridfile_cell_polygons(args).map(|()| true);
    }
    if first == "--landtype-cell-mask" {
        return run_landtype_cell_mask(args).map(|()| true);
    }
    if first == "--coupling-quality-from-mesh" {
        return run_coupling_quality_from_mesh(args).map(|()| true);
    }
    if first == "--plan-refinement-from-hydro" {
        return run_plan_refinement_from_hydro(args).map(|()| true);
    }
    if first == "--hydro-workflow" {
        return run_hydro_workflow(args).map(|()| true);
    }
    if first == "--mesh-quality" {
        return run_mesh_quality(args).map(|()| true);
    }
    if first == "--project-hydro-postprocess" {
        return run_project_hydro_postprocess(args).map(|()| true);
    }
    if first == "--project-quality" {
        return run_project_quality(args).map(|()| true);
    }
    if first == "--cmrc-merge-preview" {
        return run_cmrc_merge_preview(args).map(|()| false);
    }
    run_mkgrd_or_project(first, args).map(|()| true)
}
