use crate::{canonical_quote, namelist_assignments, parse_canonical_string};

/// A NetCDF criterion field that calculated refinement reads from
/// `threshold_dir/<file_stem>.nc`. The stem is the **authoritative engine name**
/// (`earthmesh_cli` `AREA_JUDGE_*_NAMES`); keep this in lock-step with it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ThresholdVar {
    Lai,
    Slope,
    Dem,
    SlopeMax,
    Ks,
    KSolids,
    Tkdry,
    Tksatf,
    Tksatu,
    Sst,
    Ssh,
    Eke,
    SeaSlope,
    Typhoon,
}

impl ThresholdVar {
    /// Engine file stem (`dem.nc` still carries source var `topo`).
    pub fn file_stem(self) -> &'static str {
        match self {
            ThresholdVar::Lai => "lai",
            ThresholdVar::Slope => "slope_avg",
            ThresholdVar::Dem => "dem",
            ThresholdVar::SlopeMax => "slope_max",
            ThresholdVar::Ks => "k_s",
            ThresholdVar::KSolids => "k_solids",
            ThresholdVar::Tkdry => "tkdry",
            ThresholdVar::Tksatf => "tksatf",
            ThresholdVar::Tksatu => "tksatu",
            ThresholdVar::Sst => "sst",
            ThresholdVar::Ssh => "ssh",
            ThresholdVar::Eke => "eke",
            ThresholdVar::SeaSlope => "sea_slope",
            ThresholdVar::Typhoon => "typhoon",
        }
    }

    /// Two-layer fields expose NetCDF vars `<stem>_l1` / `<stem>_l2`.
    pub fn is_two_layer(self) -> bool {
        matches!(
            self,
            ThresholdVar::Ks
                | ThresholdVar::KSolids
                | ThresholdVar::Tkdry
                | ThresholdVar::Tksatf
                | ThresholdVar::Tksatu
        )
    }

    pub fn from_stem(s: &str) -> Option<ThresholdVar> {
        Some(match s {
            "lai" => ThresholdVar::Lai,
            "slope_avg" => ThresholdVar::Slope,
            "dem" => ThresholdVar::Dem,
            "slope_max" => ThresholdVar::SlopeMax,
            "k_s" => ThresholdVar::Ks,
            "k_solids" => ThresholdVar::KSolids,
            "tkdry" => ThresholdVar::Tkdry,
            "tksatf" => ThresholdVar::Tksatf,
            "tksatu" => ThresholdVar::Tksatu,
            "sst" => ThresholdVar::Sst,
            "ssh" => ThresholdVar::Ssh,
            "eke" => ThresholdVar::Eke,
            "sea_slope" => ThresholdVar::SeaSlope,
            "typhoon" => ThresholdVar::Typhoon,
            _ => return None,
        })
    }
}

/// Which engine input a data layer feeds once a project is lowered.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DataLayerRole {
    /// -> `EarthmeshConfig.landtype_file` (sea/land + landtype).
    LandType,
    /// -> `threshold_dir/<stem>.nc` + the matching `refine_*` switch.
    ThresholdField(ThresholdVar),
    /// -> MERIT-Hydro workflow root.
    MeritHydroRoot,
    /// -> CaMa reach data.
    CamaReach,
}

impl DataLayerRole {
    pub fn to_token(self) -> String {
        match self {
            DataLayerRole::LandType => "landtype".to_string(),
            DataLayerRole::ThresholdField(v) => format!("threshold:{}", v.file_stem()),
            DataLayerRole::MeritHydroRoot => "merit_hydro".to_string(),
            DataLayerRole::CamaReach => "cama_reach".to_string(),
        }
    }

    pub fn from_token(s: &str) -> Option<DataLayerRole> {
        if let Some(stem) = s.strip_prefix("threshold:") {
            return ThresholdVar::from_stem(stem).map(DataLayerRole::ThresholdField);
        }
        Some(match s {
            "landtype" => DataLayerRole::LandType,
            "merit_hydro" => DataLayerRole::MeritHydroRoot,
            "cama_reach" => DataLayerRole::CamaReach,
            _ => return None,
        })
    }
}

/// One declarative input layer (the GUI step-3 data-layer manager). Lowered to
/// the engine inputs implied by `role`. **Additive**: carried in an optional
/// `&datalayers` block that existing parsers ignore.
#[derive(Clone, Debug, PartialEq)]
pub struct DataLayerConfig {
    pub id: String,
    pub role: DataLayerRole,
    pub path: String,
    pub var: Option<String>,
    pub enabled: bool,
    pub required: bool,
    /// Independent continuous-threshold statistic switches. Legacy six-field
    /// tokens omit these values and therefore enable both axes.
    pub mean_enabled: bool,
    pub std_enabled: bool,
    /// Categorical LandType refinement is independent from using the same file
    /// as the land/sea mask. Ignored for continuous threshold roles.
    pub categorical_enabled: bool,
}

/// The `&datalayers` block: an ordered list of [`DataLayerConfig`].
#[derive(Clone, Debug, Default, PartialEq)]
pub struct DataLayersNamelist {
    pub layers: Vec<DataLayerConfig>,
}

impl DataLayersNamelist {
    /// Parse a `&datalayers` block. Each layer is one
    /// `NL%layer = 'id|role|path|var|enabled|required|mean_enabled|std_enabled|categorical_enabled'`
    /// line (parsed literally for backward compatibility) or a percent-escaped
    /// `NL%layer_v2 = ...` line (emitted when any text field contains `|`,
    /// `\r`, or `\n`). The final three fields are optional for compatibility.
    /// Legacy records do not implicitly enable categorical LandType refinement.
    /// Lenient: malformed or unknown-role lines are skipped; an absent block
    /// yields an empty list.
    pub fn from_datalayers_namelist(input: &str) -> Self {
        let mut layers = Vec::new();
        for assignment in namelist_assignments(input, "datalayers").unwrap_or_default() {
            let escaped = if assignment.field.eq_ignore_ascii_case("layer") {
                false
            } else if assignment.field.eq_ignore_ascii_case("layer_v2") {
                true
            } else {
                continue;
            };
            let token = parse_canonical_string(&assignment.value);
            if let Some(layer) = parse_data_layer_token(&token, escaped) {
                layers.push(layer);
            }
        }
        DataLayersNamelist { layers }
    }

    /// Serialize to a `&datalayers` block; round-trips through the parser.
    pub fn to_datalayers_namelist(&self) -> String {
        let mut out = String::from("&datalayers\n");
        for l in &self.layers {
            let escaped = needs_datalayer_escaping(l);
            let field = if escaped { "NL%layer_v2" } else { "NL%layer" };
            out.push_str(&format!(
                "  {field} = {}\n",
                canonical_quote(&data_layer_token(l, escaped))
            ));
        }
        out.push_str("/\n");
        out
    }
}

fn needs_datalayer_escaping(l: &DataLayerConfig) -> bool {
    let has_reserved = |s: &str| s.contains('|') || s.contains('\r') || s.contains('\n');
    has_reserved(&l.id) || has_reserved(&l.path) || l.var.as_deref().is_some_and(has_reserved)
}

fn escape_datalayer_field(s: &str) -> String {
    let mut out = String::with_capacity(s.len());
    for ch in s.chars() {
        match ch {
            '%' => out.push_str("%25"),
            '|' => out.push_str("%7C"),
            '\r' => out.push_str("%0D"),
            '\n' => out.push_str("%0A"),
            _ => out.push(ch),
        }
    }
    out
}

fn unescape_datalayer_field(s: &str) -> String {
    if !s.contains('%') {
        return s.to_string();
    }
    let bytes = s.as_bytes();
    let mut out = String::with_capacity(s.len());
    let mut i = 0;
    while i < bytes.len() {
        if bytes[i] == b'%' && i + 2 < bytes.len() {
            match &bytes[i + 1..i + 3] {
                b"25" => {
                    out.push('%');
                    i += 3;
                    continue;
                }
                b"7C" | b"7c" => {
                    out.push('|');
                    i += 3;
                    continue;
                }
                b"0D" | b"0d" => {
                    out.push('\r');
                    i += 3;
                    continue;
                }
                b"0A" | b"0a" => {
                    out.push('\n');
                    i += 3;
                    continue;
                }
                _ => {}
            }
        }
        let ch = s[i..].chars().next().expect("valid utf8 boundary");
        out.push(ch);
        i += ch.len_utf8();
    }
    out
}

fn data_layer_token(l: &DataLayerConfig, escaped: bool) -> String {
    let encode = |s: &str| {
        if escaped {
            escape_datalayer_field(s)
        } else {
            s.to_string()
        }
    };
    format!(
        "{}|{}|{}|{}|{}|{}|{}|{}|{}",
        encode(&l.id),
        l.role.to_token(),
        encode(&l.path),
        encode(l.var.as_deref().unwrap_or("")),
        if l.enabled { "T" } else { "F" },
        if l.required { "T" } else { "F" },
        if l.mean_enabled { "T" } else { "F" },
        if l.std_enabled { "T" } else { "F" },
        if l.categorical_enabled { "T" } else { "F" },
    )
}

fn parse_data_layer_token(s: &str, escaped: bool) -> Option<DataLayerConfig> {
    let p: Vec<&str> = s.split('|').collect();
    if p.len() < 6 {
        return None;
    }
    let role = DataLayerRole::from_token(p[1])?;
    let truthy =
        |x: &str| x.eq_ignore_ascii_case("t") || x == "1" || x.eq_ignore_ascii_case("true");
    let decode = |raw: &str| {
        if escaped {
            unescape_datalayer_field(raw)
        } else {
            raw.to_string()
        }
    };
    let var = decode(p[3]);
    Some(DataLayerConfig {
        id: decode(p[0]),
        role,
        path: decode(p[2]),
        var: if var.is_empty() { None } else { Some(var) },
        enabled: truthy(p[4]),
        required: truthy(p[5]),
        mean_enabled: p.get(6).is_none_or(|value| truthy(value)),
        std_enabled: p.get(7).is_none_or(|value| truthy(value)),
        categorical_enabled: p.get(8).is_some_and(|value| truthy(value)),
    })
}
