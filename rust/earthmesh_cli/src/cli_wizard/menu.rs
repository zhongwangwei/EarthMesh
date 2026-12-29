use std::io::{BufRead, Write};

use super::actions::{
    run_guided_check, run_guided_hydro, run_guided_models, run_guided_quality, run_guided_run,
};
use super::init_wizard::run_init_wizard;
use super::prompt::{PromptError, TerminalIo};
use super::WizardAction;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum MainMenuItem {
    Init,
    Check,
    Run,
    Quality,
    Models,
    Hydro,
}

pub(super) fn run_main_menu<R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
) -> Result<Option<WizardAction>, PromptError> {
    let items = [
        (
            MainMenuItem::Init,
            "Create a new project YAML",
            "earthmesh_cli init",
        ),
        (
            MainMenuItem::Check,
            "Validate a project file",
            "earthmesh_cli check",
        ),
        (
            MainMenuItem::Run,
            "Run or dry-run a project",
            "earthmesh_cli run",
        ),
        (
            MainMenuItem::Quality,
            "Inspect mesh quality report",
            "earthmesh_cli quality",
        ),
        (
            MainMenuItem::Models,
            "List supported model specs",
            "earthmesh_cli models",
        ),
        (
            MainMenuItem::Hydro,
            "Hydro / coast tools",
            "earthmesh_cli hydro",
        ),
    ];

    loop {
        io.writeln("")?;
        io.banner(
            "EarthMesh Guided CLI",
            &format!(
                "v{} · Select an action or use the direct command shown on the right.",
                env!("CARGO_PKG_VERSION")
            ),
        )?;
        for (idx, (_, label, cmd)) in items.iter().enumerate() {
            io.writeln(&format!(
                "  {} {:<28} {}",
                io.cyan(&format!("[{}]", idx + 1)),
                label,
                io.dim(cmd)
            ))?;
        }
        io.writeln(&format!("  {} Exit", io.cyan("[0]")))?;

        let selected = match io.prompt_menu_choice("Choose an action", items.len(), true) {
            Ok(0) | Err(PromptError::Back | PromptError::Cancelled) => return Ok(None),
            Ok(n) => items[n - 1].0,
            Err(err) => return Err(err),
        };

        let outcome = match selected {
            MainMenuItem::Init => run_init_wizard(io, None)?,
            MainMenuItem::Check => {
                match run_guided_check(io, None) {
                    Ok(_) | Err(PromptError::Back) => {}
                    Err(err) => return Err(err),
                }
                None
            }
            MainMenuItem::Run => run_guided_run(io, None)?,
            MainMenuItem::Quality => run_guided_quality(io, None)?,
            MainMenuItem::Models => {
                run_guided_models(io)?;
                None
            }
            MainMenuItem::Hydro => run_guided_hydro(io)?,
        };
        if let Some(action) = outcome {
            return Ok(Some(action));
        }
    }
}
