use std::env;
use std::process::ExitCode;

mod cli_args;
mod cli_colm_netcdf;
mod cli_dispatch;
mod cli_heap;
mod cli_hydro_close;
mod cli_hydro_export;
mod cli_hydro_workflow;
mod cli_mkgrd_output;
mod cli_mkgrd_run;
mod cli_project_hydro;
mod cli_project_quality;
mod cli_quality;
mod cli_runtime;
mod cli_wizard;

use cli_dispatch::run_cli_command;
use cli_runtime::{now_epoch_secs, write_cli_run_manifest};

fn main() -> ExitCode {
    cli_heap::turn_off_large_block_cache();
    let started = now_epoch_secs();
    let argv = env::args().collect::<Vec<_>>();
    // Informational invocations have no run to reproduce and must not mutate
    // the caller's working directory.
    let first = argv.get(1).map(String::as_str);
    let is_informational = matches!(
        first,
        Some("-h")
            | Some("--help")
            | Some("-V")
            | Some("--version")
            | Some("--studio-protocol")
            // A query: it reads the layers and prints, and leaves nothing.
            | Some("--cmrc-merge-preview")
            | Some("models")
            | Some("--models")
            | Some("check")
            | Some("--check")
    );
    let is_guided = matches!(
        first,
        None | Some("wizard")
            | Some("--wizard")
            | Some("menu")
            | Some("--menu")
            | Some("init")
            | Some("--init")
            | Some("run")
            | Some("--run")
            | Some("quality")
            | Some("--quality")
            | Some("hydro")
    );
    let result = run_cli_command();
    // Guided executions write their own manifest inside `execute_action` with
    // the expanded effective argv/input_config on both success and failure.
    let should_write_manifest = !is_informational && !is_guided;
    if should_write_manifest {
        let manifest_result = result.as_ref().map(|_| ()).map_err(Clone::clone);
        write_cli_run_manifest(&argv, started, &manifest_result);
    }
    match result {
        Ok(_) => ExitCode::SUCCESS,
        Err(err) => {
            eprintln!("earthmesh_cli: {err}");
            ExitCode::from(2)
        }
    }
}
