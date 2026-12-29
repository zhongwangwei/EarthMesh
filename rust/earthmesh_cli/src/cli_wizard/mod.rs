mod actions;
mod init_wizard;
mod menu;
mod prompt;

use std::io::{self, BufRead, BufReader, IsTerminal, Write};
use std::path::PathBuf;

use earthmesh_project::MpasNetcdfFormat;

use super::cli_hydro_export::{run_cama_reach_export, run_merit_hydro_geojson};
use super::cli_hydro_workflow::run_hydro_workflow;
use super::cli_mkgrd_run::run_mkgrd_or_project;
use super::cli_project_quality::run_project_quality;
use super::cli_quality::run_mesh_quality;

use prompt::{PromptError, TerminalIo};

/// Action returned by the pure interactive wizard flows so dispatch remains
/// cleanly separated and unit-testable without spawning real mesh runs.
#[derive(Debug, Clone, PartialEq)]
pub(crate) enum WizardAction {
    RunProject {
        path: PathBuf,
        quiet: bool,
        mpas_format: Option<MpasNetcdfFormat>,
        max_tris: Option<usize>,
    },
    MeshQuality {
        gridfile: PathBuf,
        out_dir: PathBuf,
        kind: String,
        land_surface: bool,
    },
    ProjectQuality {
        project_path: PathBuf,
        gridfile: PathBuf,
        out_dir: PathBuf,
    },
    MeritHydroGeojson {
        merit_root: PathBuf,
        out_dir: PathBuf,
        bbox: [f64; 4],
    },
    CamaReachGeojson {
        map_dir: PathBuf,
        out_file: PathBuf,
        bbox: [f64; 4],
        target_dx_km: f64,
    },
    HydroWorkflow {
        cells_geojson: PathBuf,
        corridors_geojson: PathBuf,
        out_dir: PathBuf,
        classes: String,
        max_level: usize,
    },
}

fn map_prompt_err(err: PromptError) -> Result<Option<WizardAction>, String> {
    match err {
        PromptError::Back | PromptError::Cancelled => Ok(None),
        PromptError::Io(msg) => Err(msg),
    }
}

fn with_stdio<T>(f: impl FnOnce(&mut TerminalIo<BufReader<io::Stdin>, io::Stdout>) -> T) -> T {
    let is_tty = io::stdin().is_terminal() && io::stdout().is_terminal();
    let mut term = TerminalIo::new(BufReader::new(io::stdin()), io::stdout(), is_tty);
    f(&mut term)
}

fn execute_action(action: WizardAction) -> Result<bool, String> {
    let exe = std::env::args()
        .next()
        .unwrap_or_else(|| "earthmesh_cli".to_string());
    let started = crate::cli_runtime::now_epoch_secs();
    let (effective_argv, action_result): (Vec<String>, Result<(), String>) = match action {
        WizardAction::RunProject {
            path,
            quiet,
            mpas_format,
            max_tris,
        } => {
            let mut argv = vec![path.display().to_string()];
            if quiet {
                argv.push("--quiet".to_string());
            }
            if let Some(fmt) = mpas_format {
                argv.push("--mpas-format".to_string());
                argv.push(fmt.engine_str().to_string());
            }
            if let Some(limit) = max_tris {
                argv.push("--max-tris".to_string());
                argv.push(limit.to_string());
            }
            let mut full = vec![exe, "--project".to_string()];
            full.extend(argv.iter().cloned());
            let res = run_mkgrd_or_project("--project".to_string(), argv.into_iter());
            (full, res)
        }
        WizardAction::MeshQuality {
            gridfile,
            out_dir,
            kind,
            land_surface,
        } => {
            let mut argv = vec![
                gridfile.display().to_string(),
                out_dir.display().to_string(),
                "--kind".to_string(),
                kind,
            ];
            if land_surface {
                argv.push("--land-surface".to_string());
            }
            let mut full = vec![exe, "--mesh-quality".to_string()];
            full.extend(argv.iter().cloned());
            let res = run_mesh_quality(argv.into_iter());
            (full, res)
        }
        WizardAction::ProjectQuality {
            project_path,
            gridfile,
            out_dir,
        } => {
            let argv = vec![
                project_path.display().to_string(),
                gridfile.display().to_string(),
                out_dir.display().to_string(),
            ];
            let mut full = vec![exe, "--project-quality".to_string()];
            full.extend(argv.iter().cloned());
            let res = run_project_quality(argv.into_iter());
            (full, res)
        }
        WizardAction::MeritHydroGeojson {
            merit_root,
            out_dir,
            bbox,
        } => {
            let argv = vec![
                merit_root.display().to_string(),
                out_dir.display().to_string(),
                "--bbox".to_string(),
                bbox[0].to_string(),
                bbox[1].to_string(),
                bbox[2].to_string(),
                bbox[3].to_string(),
                "--stride".to_string(),
                "1".to_string(),
            ];
            let mut full = vec![exe, "--merit-hydro-geojson".to_string()];
            full.extend(argv.iter().cloned());
            let res = run_merit_hydro_geojson(argv.into_iter());
            (full, res)
        }
        WizardAction::CamaReachGeojson {
            map_dir,
            out_file,
            bbox,
            target_dx_km,
        } => {
            let argv = vec![
                map_dir.display().to_string(),
                out_file.display().to_string(),
                "--bbox".to_string(),
                bbox[0].to_string(),
                bbox[1].to_string(),
                bbox[2].to_string(),
                bbox[3].to_string(),
                "--target-dx-km".to_string(),
                target_dx_km.to_string(),
            ];
            let mut full = vec![exe, "--cama-reach-geojson".to_string()];
            full.extend(argv.iter().cloned());
            let res = run_cama_reach_export("--cama-reach-geojson", argv.into_iter());
            (full, res)
        }
        WizardAction::HydroWorkflow {
            cells_geojson,
            corridors_geojson,
            out_dir,
            classes,
            max_level,
        } => {
            let argv = vec![
                cells_geojson.display().to_string(),
                corridors_geojson.display().to_string(),
                out_dir.display().to_string(),
                "--classes".to_string(),
                classes,
                "--max-level".to_string(),
                max_level.to_string(),
            ];
            let mut full = vec![exe, "--hydro-workflow".to_string()];
            full.extend(argv.iter().cloned());
            let res = run_hydro_workflow(argv.into_iter());
            (full, res)
        }
    };
    crate::cli_runtime::write_cli_run_manifest(&effective_argv, started, &action_result);
    action_result.map(|()| true)
}

pub(crate) fn run_guided_main_menu() -> Result<bool, String> {
    let action = with_stdio(menu::run_main_menu).or_else(map_prompt_err)?;
    match action {
        Some(action) => execute_action(action),
        None => Ok(false),
    }
}

pub(crate) fn run_guided_init(mut args: impl Iterator<Item = String>) -> Result<bool, String> {
    let mut initial_template: Option<PathBuf> = None;
    while let Some(arg) = args.next() {
        if arg == "--from" {
            let path = args
                .next()
                .ok_or_else(|| "init --from requires a project YAML/JSON path".to_string())?;
            if initial_template.is_some() {
                return Err("init accepts at most one template path".to_string());
            }
            initial_template = Some(PathBuf::from(path));
        } else if arg.starts_with('-') {
            return Err(format!("unknown init option: {arg}"));
        } else if initial_template.is_none() {
            initial_template = Some(PathBuf::from(arg));
        } else {
            return Err(format!("unexpected extra argument for init: {arg}"));
        }
    }
    let action = with_stdio(|io| init_wizard::run_init_wizard(io, initial_template))
        .or_else(map_prompt_err)?;
    match action {
        Some(action) => execute_action(action),
        None => Ok(false),
    }
}

pub(crate) fn run_guided_check(mut args: impl Iterator<Item = String>) -> Result<bool, String> {
    let mut initial = None;
    for arg in args.by_ref() {
        if arg == "-h" || arg == "--help" {
            println!("usage: earthmesh_cli check [project.yaml]");
            return Ok(false);
        }
        if arg.starts_with('-') {
            return Err(format!("unknown check option: {arg}"));
        }
        if initial.is_some() {
            return Err(format!("unexpected extra argument for check: {arg}"));
        }
        initial = Some(PathBuf::from(arg));
    }
    let ok = with_stdio(|io| actions::run_guided_check(io, initial)).map_err(|err| match err {
        PromptError::Back | PromptError::Cancelled => String::new(),
        PromptError::Io(msg) => msg,
    });
    match ok {
        Ok(true) => Ok(false),
        Ok(false) => Err("project preflight check failed".to_string()),
        Err(msg) if msg.is_empty() => Ok(false),
        Err(msg) => Err(msg),
    }
}

pub(crate) fn run_guided_run(mut args: impl Iterator<Item = String>) -> Result<bool, String> {
    let mut initial = None;
    for arg in args.by_ref() {
        if arg == "-h" || arg == "--help" {
            println!("usage: earthmesh_cli run [project.yaml]");
            return Ok(false);
        }
        if arg.starts_with('-') {
            return Err(format!("unknown run option: {arg}"));
        }
        if initial.is_some() {
            return Err(format!("unexpected extra argument for run: {arg}"));
        }
        initial = Some(PathBuf::from(arg));
    }
    let action = with_stdio(|io| actions::run_guided_run(io, initial)).or_else(map_prompt_err)?;
    match action {
        Some(action) => execute_action(action),
        None => Ok(false),
    }
}

pub(crate) fn run_guided_quality(mut args: impl Iterator<Item = String>) -> Result<bool, String> {
    let mut initial = None;
    for arg in args.by_ref() {
        if arg == "-h" || arg == "--help" {
            println!("usage: earthmesh_cli quality [gridfile]");
            return Ok(false);
        }
        if arg.starts_with('-') {
            return Err(format!("unknown quality option: {arg}"));
        }
        if initial.is_some() {
            return Err(format!("unexpected extra argument for quality: {arg}"));
        }
        initial = Some(PathBuf::from(arg));
    }
    let action =
        with_stdio(|io| actions::run_guided_quality(io, initial)).or_else(map_prompt_err)?;
    match action {
        Some(action) => execute_action(action),
        None => Ok(false),
    }
}

pub(crate) fn run_guided_models() -> Result<bool, String> {
    with_stdio(actions::run_guided_models).map_err(|err| match err {
        PromptError::Back | PromptError::Cancelled => String::new(),
        PromptError::Io(msg) => msg,
    })?;
    Ok(false)
}

pub(crate) fn run_guided_hydro() -> Result<bool, String> {
    let action = with_stdio(actions::run_guided_hydro).or_else(map_prompt_err)?;
    match action {
        Some(action) => execute_action(action),
        None => Ok(false),
    }
}

#[allow(dead_code)]
pub(crate) fn run_main_menu_with_io<R: BufRead, W: Write>(
    reader: R,
    writer: W,
    is_tty: bool,
) -> Result<Option<WizardAction>, String> {
    let mut io = TerminalIo::new(reader, writer, is_tty);
    menu::run_main_menu(&mut io).or_else(map_prompt_err)
}

#[allow(dead_code)]
pub(crate) fn run_init_with_io<R: BufRead, W: Write>(
    reader: R,
    writer: W,
    is_tty: bool,
) -> Result<Option<WizardAction>, String> {
    let mut io = TerminalIo::new(reader, writer, is_tty);
    init_wizard::run_init_wizard(&mut io, None).or_else(map_prompt_err)
}
