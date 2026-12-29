use std::env;
use std::io::{BufRead, Write};

pub(super) const MAX_NON_TTY_RETRIES: usize = 5;

#[derive(Debug, Clone, PartialEq, Eq)]
pub(super) enum PromptError {
    Back,
    Cancelled,
    Io(String),
}

pub(super) struct ChoiceOption<'a, T> {
    pub value: T,
    pub label: &'a str,
    pub detail: &'a str,
    pub command_hint: &'a str,
}

impl<'a, T> ChoiceOption<'a, T> {
    pub const fn new(value: T, label: &'a str, detail: &'a str) -> Self {
        Self {
            value,
            label,
            detail,
            command_hint: "",
        }
    }

    pub const fn with_command(
        value: T,
        label: &'a str,
        detail: &'a str,
        command_hint: &'a str,
    ) -> Self {
        Self {
            value,
            label,
            detail,
            command_hint,
        }
    }
}

pub(super) struct TerminalIo<R, W> {
    reader: R,
    writer: W,
    pub is_tty: bool,
    pub ansi: bool,
}

impl<R: BufRead, W: Write> TerminalIo<R, W> {
    pub fn new(reader: R, writer: W, is_tty: bool) -> Self {
        let no_color = env::var_os("NO_COLOR").is_some_and(|v| !v.is_empty());
        Self {
            reader,
            writer,
            is_tty,
            ansi: is_tty && !no_color,
        }
    }

    fn style(&self, code: &str, text: &str) -> String {
        if self.ansi {
            format!("\x1b[{code}m{text}\x1b[0m")
        } else {
            text.to_string()
        }
    }

    pub fn bold(&self, text: &str) -> String {
        self.style("1", text)
    }

    pub fn cyan(&self, text: &str) -> String {
        self.style("36", text)
    }

    pub fn green(&self, text: &str) -> String {
        self.style("32", text)
    }

    pub fn yellow(&self, text: &str) -> String {
        self.style("33", text)
    }

    pub fn red(&self, text: &str) -> String {
        self.style("31", text)
    }

    pub fn dim(&self, text: &str) -> String {
        self.style("2", text)
    }

    pub fn writeln(&mut self, line: &str) -> Result<(), PromptError> {
        writeln!(self.writer, "{line}").map_err(|err| PromptError::Io(err.to_string()))?;
        self.writer
            .flush()
            .map_err(|err| PromptError::Io(err.to_string()))
    }

    pub fn write_inline(&mut self, text: &str) -> Result<(), PromptError> {
        write!(self.writer, "{text}").map_err(|err| PromptError::Io(err.to_string()))?;
        self.writer
            .flush()
            .map_err(|err| PromptError::Io(err.to_string()))
    }

    pub fn banner(&mut self, title: &str, subtitle: &str) -> Result<(), PromptError> {
        let bar = "────────────────────────────────────────────────────────────────";
        self.writeln(&self.cyan(bar))?;
        self.writeln(&format!("  {}", self.bold(title)))?;
        if !subtitle.is_empty() {
            self.writeln(&format!("  {}", self.dim(subtitle)))?;
        }
        self.writeln(&self.cyan(bar))
    }

    pub fn section(&mut self, title: &str) -> Result<(), PromptError> {
        self.writeln("")?;
        self.writeln(&self.bold(&self.cyan(&format!("▸ {title}"))))
    }

    pub fn hint(&mut self, text: &str) -> Result<(), PromptError> {
        self.writeln(&format!("  {}", self.dim(text)))
    }

    pub fn info(&mut self, text: &str) -> Result<(), PromptError> {
        self.writeln(&format!("  {text}"))
    }

    pub fn ok(&mut self, text: &str) -> Result<(), PromptError> {
        self.writeln(&format!("  {} {text}", self.green("[ok]")))
    }

    pub fn warn(&mut self, text: &str) -> Result<(), PromptError> {
        self.writeln(&format!("  {} {text}", self.yellow("[warn]")))
    }

    pub fn error(&mut self, text: &str) -> Result<(), PromptError> {
        self.writeln(&format!("  {} {text}", self.red("[error]")))
    }

    pub fn kv_row(&mut self, key: &str, value: &str) -> Result<(), PromptError> {
        self.writeln(&format!("  {:<22} {value}", self.dim(key)))
    }

    pub fn navigation_hint(
        &mut self,
        allow_back: bool,
        free_text: bool,
    ) -> Result<(), PromptError> {
        let text = match (allow_back, free_text) {
            (true, true) => "Enter = keep default · back = previous · quit = cancel",
            (true, false) => "Enter = keep default · b/back = previous · q/quit = cancel",
            (false, true) => "Enter = keep default · quit = cancel",
            (false, false) => "Enter = keep default · q/quit = cancel",
        };
        self.hint(text)
    }

    fn read_trimmed_line(&mut self, prompt: &str) -> Result<String, PromptError> {
        self.write_inline(prompt)?;
        let mut buf = String::new();
        let bytes = self
            .reader
            .read_line(&mut buf)
            .map_err(|err| PromptError::Io(err.to_string()))?;
        if bytes == 0 {
            self.writeln("")?;
            return Err(PromptError::Cancelled);
        }
        Ok(buf.trim().to_string())
    }

    /// Prompt for free-form text. Only full words `back` / `quit` trigger
    /// navigation so single-letter names or paths are never swallowed.
    pub fn prompt_line(
        &mut self,
        label: &str,
        default: Option<&str>,
        allow_back: bool,
        allow_empty: bool,
        validate: impl Fn(&str) -> Result<(), String>,
    ) -> Result<String, PromptError> {
        let mut attempts = 0usize;
        loop {
            let prompt = match default {
                Some(def) if !def.is_empty() => format!("  {label} [{def}]: "),
                _ => format!("  {label}: "),
            };
            let raw = self.read_trimmed_line(&prompt)?;
            let lower = raw.to_ascii_lowercase();
            if lower == "quit" {
                return Err(PromptError::Cancelled);
            }
            if allow_back && lower == "back" {
                return Err(PromptError::Back);
            }
            let candidate = if raw.is_empty() {
                default.unwrap_or("").to_string()
            } else {
                raw
            };
            if candidate.is_empty() && !allow_empty {
                self.error("Value cannot be empty.")?;
            } else {
                match validate(&candidate) {
                    Ok(()) => return Ok(candidate),
                    Err(msg) => self.error(&msg)?,
                }
            }
            attempts += 1;
            if !self.is_tty && attempts >= MAX_NON_TTY_RETRIES {
                return Err(PromptError::Io(format!(
                    "too many invalid inputs for '{label}' (limit {MAX_NON_TTY_RETRIES})"
                )));
            }
        }
    }

    pub fn prompt_choice<T: Copy>(
        &mut self,
        label: &str,
        options: &[ChoiceOption<'_, T>],
        default_index: usize,
        allow_back: bool,
    ) -> Result<T, PromptError> {
        if options.is_empty() {
            return Err(PromptError::Io(format!("no options for '{label}'")));
        }
        let default_index = default_index.min(options.len() - 1);
        self.writeln("")?;
        self.writeln(&format!("  {}", self.bold(label)))?;
        for (idx, opt) in options.iter().enumerate() {
            let marker = if idx == default_index {
                self.green("*")
            } else {
                " ".to_string()
            };
            let num = format!("[{}]", idx + 1);
            let cmd = if opt.command_hint.is_empty() {
                String::new()
            } else {
                format!("  {}", self.dim(opt.command_hint))
            };
            if opt.detail.is_empty() {
                self.writeln(&format!(
                    "  {marker} {} {}{cmd}",
                    self.cyan(&num),
                    opt.label
                ))?;
            } else {
                self.writeln(&format!(
                    "  {marker} {} {} — {}{cmd}",
                    self.cyan(&num),
                    opt.label,
                    self.dim(opt.detail)
                ))?;
            }
        }
        let mut attempts = 0usize;
        let prompt = format!(
            "  Select [1-{}] (default {}): ",
            options.len(),
            default_index + 1
        );
        loop {
            let raw = self.read_trimmed_line(&prompt)?;
            let lower = raw.to_ascii_lowercase();
            if lower == "q" || lower == "quit" {
                return Err(PromptError::Cancelled);
            }
            if allow_back && (lower == "b" || lower == "back") {
                return Err(PromptError::Back);
            }
            if raw.is_empty() {
                return Ok(options[default_index].value);
            }
            if let Ok(num) = raw.parse::<usize>() {
                if (1..=options.len()).contains(&num) {
                    return Ok(options[num - 1].value);
                }
            }
            // Also accept exact case-insensitive label match for convenience.
            if let Some(opt) = options
                .iter()
                .find(|opt| opt.label.eq_ignore_ascii_case(&raw))
            {
                return Ok(opt.value);
            }
            self.error(&format!("Enter a number from 1 to {}.", options.len()))?;
            attempts += 1;
            if !self.is_tty && attempts >= MAX_NON_TTY_RETRIES {
                return Err(PromptError::Io(format!(
                    "too many invalid inputs for '{label}' (limit {MAX_NON_TTY_RETRIES})"
                )));
            }
        }
    }

    pub fn prompt_usize(
        &mut self,
        label: &str,
        default: Option<usize>,
        min: usize,
        max: usize,
        allow_back: bool,
    ) -> Result<usize, PromptError> {
        let mut attempts = 0usize;
        let prompt = match default {
            Some(def) => format!("  {label} [{min}..={max}, default {def}]: "),
            None => format!("  {label} [{min}..={max}]: "),
        };
        loop {
            let raw = self.read_trimmed_line(&prompt)?;
            let lower = raw.to_ascii_lowercase();
            if lower == "q" || lower == "quit" {
                return Err(PromptError::Cancelled);
            }
            if allow_back && (lower == "b" || lower == "back") {
                return Err(PromptError::Back);
            }
            let value = if raw.is_empty() {
                match default {
                    Some(def) => Ok(def),
                    None => Err("Enter an integer value.".to_string()),
                }
            } else {
                raw.parse::<usize>()
                    .map_err(|_| format!("'{raw}' is not a valid non-negative integer."))
            };
            match value {
                Ok(v) if (min..=max).contains(&v) => return Ok(v),
                Ok(v) => self.error(&format!("Value {v} must be in {min}..={max}."))?,
                Err(msg) => self.error(&msg)?,
            }
            attempts += 1;
            if !self.is_tty && attempts >= MAX_NON_TTY_RETRIES {
                return Err(PromptError::Io(format!(
                    "too many invalid inputs for '{label}' (limit {MAX_NON_TTY_RETRIES})"
                )));
            }
        }
    }

    pub fn prompt_f64(
        &mut self,
        label: &str,
        default: Option<f64>,
        allow_back: bool,
        validate: impl Fn(f64) -> Result<(), String>,
    ) -> Result<f64, PromptError> {
        let mut attempts = 0usize;
        let prompt = match default {
            Some(def) => format!("  {label} [{def}]: "),
            None => format!("  {label}: "),
        };
        loop {
            let raw = self.read_trimmed_line(&prompt)?;
            let lower = raw.to_ascii_lowercase();
            if lower == "q" || lower == "quit" {
                return Err(PromptError::Cancelled);
            }
            if allow_back && (lower == "b" || lower == "back") {
                return Err(PromptError::Back);
            }
            let parsed = if raw.is_empty() {
                match default {
                    Some(def) => Ok(def),
                    None => Err("Enter a finite number.".to_string()),
                }
            } else {
                raw.parse::<f64>()
                    .ok()
                    .filter(|v| v.is_finite())
                    .ok_or_else(|| format!("'{raw}' is not a finite number."))
            };
            match parsed {
                Ok(v) => match validate(v) {
                    Ok(()) => return Ok(v),
                    Err(msg) => self.error(&msg)?,
                },
                Err(msg) => self.error(&msg)?,
            }
            attempts += 1;
            if !self.is_tty && attempts >= MAX_NON_TTY_RETRIES {
                return Err(PromptError::Io(format!(
                    "too many invalid inputs for '{label}' (limit {MAX_NON_TTY_RETRIES})"
                )));
            }
        }
    }

    pub fn prompt_confirm(
        &mut self,
        label: &str,
        default: bool,
        allow_back: bool,
    ) -> Result<bool, PromptError> {
        let mut attempts = 0usize;
        let hint = if default { "Y/n" } else { "y/N" };
        let prompt = format!("  {label} [{hint}]: ");
        loop {
            let raw = self.read_trimmed_line(&prompt)?;
            let lower = raw.to_ascii_lowercase();
            if lower == "q" || lower == "quit" {
                return Err(PromptError::Cancelled);
            }
            if allow_back && (lower == "b" || lower == "back") {
                return Err(PromptError::Back);
            }
            match lower.as_str() {
                "" => return Ok(default),
                "y" | "yes" => return Ok(true),
                "n" | "no" => return Ok(false),
                _ => self.error("Enter y or n.")?,
            }
            attempts += 1;
            if !self.is_tty && attempts >= MAX_NON_TTY_RETRIES {
                return Err(PromptError::Io(format!(
                    "too many invalid inputs for '{label}' (limit {MAX_NON_TTY_RETRIES})"
                )));
            }
        }
    }

    /// Reads a raw menu selection for root/submenu screens where `0`, `b`,
    /// `back`, `q`, `quit`, or EOF can return cleanly.
    pub fn prompt_menu_choice(
        &mut self,
        prompt_label: &str,
        max_item: usize,
        allow_zero: bool,
    ) -> Result<usize, PromptError> {
        let mut attempts = 0usize;
        let min = if allow_zero { 0 } else { 1 };
        let prompt = format!("  {prompt_label} [{min}-{max_item}]: ");
        loop {
            let raw = self.read_trimmed_line(&prompt)?;
            let lower = raw.to_ascii_lowercase();
            if lower == "q" || lower == "quit" {
                return Err(PromptError::Cancelled);
            }
            if lower == "b" || lower == "back" {
                return Err(PromptError::Back);
            }
            if raw.is_empty() && allow_zero {
                return Ok(0);
            }
            if let Ok(num) = raw.parse::<usize>() {
                if (min..=max_item).contains(&num) {
                    return Ok(num);
                }
            }
            self.error(&format!("Enter a number from {min} to {max_item}."))?;
            attempts += 1;
            if !self.is_tty && attempts >= MAX_NON_TTY_RETRIES {
                return Err(PromptError::Io(format!(
                    "too many invalid menu inputs (limit {MAX_NON_TTY_RETRIES})"
                )));
            }
        }
    }
}

pub(super) struct WizardStep<S, R, W> {
    pub when: fn(&S) -> bool,
    pub run: fn(&mut TerminalIo<R, W>, &mut S, bool) -> Result<(), PromptError>,
}

/// Runs a sequence of conditional steps supporting forward skipping and
/// backtracking across skipped steps without losing draft state.
pub(super) fn prompt_steps<S, R: BufRead, W: Write>(
    io: &mut TerminalIo<R, W>,
    state: &mut S,
    steps: &[WizardStep<S, R, W>],
) -> Result<(), PromptError> {
    let mut visited: Vec<usize> = Vec::new();
    let mut index = 0usize;
    while index < steps.len() {
        if !(steps[index].when)(state) {
            index += 1;
            continue;
        }
        let allow_back = !visited.is_empty();
        match (steps[index].run)(io, state, allow_back) {
            Ok(()) => {
                visited.push(index);
                index += 1;
            }
            Err(PromptError::Back) => {
                if let Some(prev) = visited.pop() {
                    index = prev;
                } else {
                    return Err(PromptError::Back);
                }
            }
            Err(err) => return Err(err),
        }
    }
    Ok(())
}
