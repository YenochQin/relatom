//! Read only the current application's table. The validated packet is shared
//! with Fortran and MPI. No path resolution or numerical work happens here.
use anyhow::{Context, Result, bail, ensure};
use std::ffi::{CStr, c_char};
use toml::{Table, Value};

fn valid_state(s: &str) -> bool {
    (1..=127).contains(&s.len())
        && !s
            .bytes()
            .any(|c| c <= 32 || c == 127 || b"./\\".contains(&c))
}

// Keys are schema literals or 1-based array indices. Each pair is delimited
// by NUL, which cannot appear in a validated string. Arrays carry their count.
#[derive(Default)]
struct Packet(String);
impl Packet {
    fn put(&mut self, key: &str, value: impl ToString) {
        self.0.push_str(key);
        self.0.push('\0');
        self.0.push_str(&value.to_string());
        self.0.push('\0');
    }
}

struct Fields<'a> {
    data: Table,
    // Reporting defaults must not change key presence, validation or solver branches.
    report: Table,
    prefix: String,
    out: &'a mut Packet,
}
impl Fields<'_> {
    fn finish(&self) -> Result<()> {
        if let Some(k) = self.data.keys().next() {
            bail!("{}{k}: unknown or incompatible key", self.prefix)
        }
        Ok(())
    }
    fn has(&self, key: &str) -> bool {
        self.data.contains_key(key)
    }
    fn required(&self, key: &str) -> Result<()> {
        ensure!(self.has(key), "{}{key}: required", self.prefix);
        Ok(())
    }
    fn field(&mut self, key: &str) -> Option<Value> {
        self.data.remove(key)
    }
    fn default_for_report(&mut self, key: &str, value: impl Into<Value>) {
        self.report.entry(key).or_insert_with(|| value.into());
    }
    fn emit(&mut self, key: &str, v: impl ToString) {
        self.out.put(&format!("{}{key}", self.prefix), v)
    }
    fn flag(&mut self, key: &str, default: bool) -> Result<bool> {
        let Some(v) = self.field(key) else {
            self.default_for_report(key, default);
            return Ok(default);
        };
        let x = v
            .as_bool()
            .with_context(|| format!("{}{key}: expected boolean", self.prefix))?;
        self.emit(key, x);
        Ok(x)
    }
    fn int(&mut self, key: &str, lo: i64, hi: i64) -> Result<()> {
        if let Some(v) = self.field(key) {
            let x = v
                .as_integer()
                .filter(|x| (lo..=hi).contains(x))
                .with_context(|| format!("{}{key}: expected integer in {lo}..{hi}", self.prefix))?;
            self.emit(key, x);
        }
        Ok(())
    }
    fn real(&mut self, key: &str) -> Result<Option<f64>> {
        let Some(v) = self.field(key) else {
            return Ok(None);
        };
        let x =
            number(&v).with_context(|| format!("{}{key}: expected finite real", self.prefix))?;
        self.emit(key, format!("{x:e}"));
        Ok(Some(x))
    }
    fn positive(&mut self, key: &str) -> Result<()> {
        ensure!(
            !self.real(key)?.is_some_and(|x| x <= 0.),
            "{}{key}: must be positive",
            self.prefix
        );
        Ok(())
    }
    fn text(&mut self, key: &str, default: &str) -> Result<String> {
        let Some(v) = self.field(key) else {
            if !default.is_empty() {
                self.default_for_report(key, default);
            }
            return Ok(default.to_owned());
        };
        let s = v
            .as_str()
            .with_context(|| format!("{}{key}: expected string", self.prefix))?;
        ensure!(
            valid_text(s)
                && (!s.trim().is_empty()
                    || (matches!(key, "new_add_wfn" | "varied_orbitals") && s.is_empty())),
            "{}{key}: empty string, control character or trailing blank",
            self.prefix
        );
        self.emit(key, s);
        Ok(s.to_owned())
    }
    fn choice(&mut self, key: &str, default: &str, choices: &[&str]) -> Result<String> {
        let s = self.text(key, default)?;
        ensure!(
            choices.contains(&s.as_str()),
            "{}{key}: expected one of {choices:?}",
            self.prefix
        );
        Ok(s)
    }
    fn array(&mut self, key: &str) -> Result<Vec<Value>> {
        let Some(v) = self.field(key) else {
            return Ok(vec![]);
        };
        let Value::Array(a) = v else {
            bail!("{}{key}: expected array", self.prefix)
        };
        self.emit(key, a.len());
        Ok(a)
    }
    fn strings(&mut self, key: &str, empty: bool) -> Result<Vec<String>> {
        let mut result = Vec::new();
        for (i, v) in self.array(key)?.iter().enumerate() {
            let k = format!("{key}.{}", i + 1);
            let s = v
                .as_str()
                .filter(|s| valid_text(s) && (empty || !s.trim().is_empty()))
                .with_context(|| format!("{}{k}: invalid string", self.prefix))?;
            self.emit(&k, s);
            result.push(s.to_owned());
        }
        Ok(result)
    }
    fn numbers(&mut self, key: &str) -> Result<Vec<f64>> {
        let mut result = Vec::new();
        for (i, v) in self.array(key)?.iter().enumerate() {
            let k = format!("{key}.{}", i + 1);
            let x =
                number(v).with_context(|| format!("{}{k}: expected finite real", self.prefix))?;
            self.emit(&k, format!("{x:e}"));
            result.push(x);
        }
        Ok(result)
    }
    fn nested(
        &mut self,
        key: &str,
        v: Value,
        read: impl FnOnce(&mut Fields) -> Result<()>,
    ) -> Result<()> {
        let Value::Table(data) = v else {
            bail!("{}{key}: expected table", self.prefix)
        };
        let mut sub = Fields {
            report: data.clone(),
            data,
            prefix: format!("{}{key}.", self.prefix),
            out: self.out,
        };
        read(&mut sub)?;
        sub.finish()?;
        // Nested paths use the same one-based indices as the packet fields.
        if let Some((array, index)) = key.split_once('.') {
            let i = index.parse::<usize>()?;
            let entry = self
                .report
                .get_mut(array)
                .and_then(Value::as_array_mut)
                .and_then(|items| items.get_mut(i - 1))
                .context("missing nested configuration")?;
            *entry = Value::Table(sub.report);
        } else {
            self.report.insert(key.to_owned(), Value::Table(sub.report));
        }
        Ok(())
    }
    fn settings(&mut self, custom: bool) -> Result<()> {
        if self.has("default_settings") {
            ensure!(
                !self.flag("default_settings", true)? || !custom,
                "default_settings: true conflicts with custom settings"
            );
        } else {
            self.default_for_report("default_settings", !custom);
            self.emit("default_settings", !custom)
        }
        Ok(())
    }
    fn source(&mut self) -> Result<()> {
        self.required("source")?;
        self.choice("source", "", &["ci", "mcdhf"])?;
        Ok(())
    }
    fn grid(&mut self, limit: i32) -> Result<bool> {
        let mut custom = self.has("speed_of_light_au");
        self.positive("speed_of_light_au")?;
        if let Some(v) = self.field("grid") {
            custom |= v.as_table().is_some_and(|t| !t.is_empty());
            self.nested("grid", v, |g| {
                g.positive("radial_grid_scale")?;
                g.positive("transformed_grid_step")?;
                ensure!(
                    g.real("asymptotic_grid_step")?.unwrap_or(0.) >= 0.,
                    "grid.asymptotic_grid_step: negative"
                );
                g.int("radial_point_count", 3, limit.into())
            })?;
        }
        Ok(custom)
    }
    fn estimate(&mut self, revision: bool, max_path: usize) -> Result<()> {
        if revision {
            self.required("orbitals")?;
            self.text("orbitals", "")?;
        }
        let parent = self.text("previous_wfn", "")?;
        ensure!(
            !parent.ends_with(".w"),
            "{}previous_wfn: Use a .wfn file",
            self.prefix
        );
        ensure!(
            parent.len() <= max_path,
            "{}previous_wfn: path too long",
            self.prefix
        );
        if parent.is_empty() {
            self.required("new_add_method")?;
        } else {
            self.text("previous_orb", "*")?;
        }
        if self.has("new_add_method") {
            let method = self.choice(
                "new_add_method",
                "",
                &["file", "thomas-fermi", "hydrogenic", "shifted-hydrogenic"],
            )?;
            self.text("new_add_orb", "*")?;
            let file = self.text("new_add_wfn", "")?;
            ensure!(
                !file.ends_with(".w"),
                "{}new_add_wfn: Use a .wfn file",
                self.prefix
            );
            ensure!(
                file.len() <= max_path && (method == "file") == !file.is_empty(),
                "{}new_add_wfn: invalid path for {method}",
                self.prefix
            );
            if method == "shifted-hydrogenic" {
                self.required("z_shift")?;
                self.real("z_shift")?;
            }
            let hydrogenic = method.ends_with("hydrogenic");
            let fallback = if hydrogenic {
                false
            } else {
                self.flag("allow_hydrogenic_fallback", false)?
            };
            if revision && (hydrogenic || fallback) {
                if hydrogenic && parent.is_empty() {
                    self.required("screening_constants")?;
                }
                self.numbers("screening_constants")?;
            }
        }
        Ok(())
    }
    fn levels(&mut self, skip: bool) -> Result<usize> {
        self.required("levels_by_block")?;
        let mut count = 0usize;
        for (i, s) in self.strings("levels_by_block", skip)?.iter().enumerate() {
            if skip && s.is_empty() {
                continue;
            }
            let before = count;
            for token in s.split([',', ' ']).filter(|s| !s.is_empty()) {
                let (a, b) = token.split_once('-').unwrap_or((token, token));
                let root = |v: &str| {
                    v.parse::<i32>()
                        .ok()
                        .filter(|n| {
                            *n > 0 && v.bytes().all(|b| b.is_ascii_digit()) && v.len() <= 10
                        })
                        .with_context(|| format!("levels_by_block.{}: invalid index {v}", i + 1))
                };
                let (a, b) = (root(a)?, root(b)?);
                ensure!(b >= a, "levels_by_block.{}: descending range", i + 1);
                count += (b - a + 1) as usize;
            }
            ensure!(count > before, "levels_by_block.{}: empty selection", i + 1);
        }
        ensure!(
            count > 0 && count <= i32::MAX as usize,
            "levels_by_block: invalid selection size"
        );
        Ok(count)
    }
    fn scf(&mut self, custom: bool, mpi: bool) -> Result<()> {
        let n = self.levels(false)?;
        let policy = [
            "multiplier_policy",
            "orbital_damping",
            "extra_updates",
            "radial_protection",
        ];
        let show_policy = policy.iter().any(|key| self.has(key));
        let show_stopping = self.has("stopping_mode");
        if self.choice(
            "level_weighting",
            "standard",
            &["standard", "equal", "user"],
        )? == "user"
            && n > 1
        {
            let w = self.numbers("level_weights")?;
            let sum = w.iter().sum::<f64>();
            ensure!(
                w.len() == n
                    && w.iter().all(|x| *x > 0.)
                    && sum.is_finite()
                    && sum.recip().is_finite(),
                "level_weights: expected {n} positive weights with finite sum"
            );
        }
        // An explicit empty selection freezes the entire basis. Omission is still an error.
        self.required("varied_orbitals")?;
        self.text("varied_orbitals", "")?;
        self.strings("spectroscopic_orbitals", false)?;
        self.default_for_report("spectroscopic_orbitals", Value::Array(vec![]));
        self.int("max_iterations", 1, i32::MAX.into())?;
        self.default_for_report("max_iterations", 100);
        self.choice("multiplier_policy", "smooth", &["smooth", "hybrid", "sum"])?;
        let d = self.text("orbital_damping", "adaptive")?;
        ensure!(
            ["adaptive", "relative", "consecutive"].contains(&d.as_str())
                || d.len() <= 32
                    && d.strip_prefix("fixed=")
                        .is_some_and(|v| v.bytes().all(|c| c.is_ascii_digit() || c == b'.')
                            && v.parse::<f64>().is_ok_and(|w| (0.0..1.0).contains(&w))),
            "orbital_damping: invalid policy"
        );
        if self
            .data
            .get("extra_updates")
            .is_some_and(Value::is_integer)
        {
            self.int("extra_updates", 0, (i32::MAX - 1).into())?;
        } else {
            self.choice("extra_updates", "scaled", &["scaled", "extended"])?;
        }
        self.choice("radial_protection", "standard", &["standard", "guarded"])?;
        if self.has("correlation_phase") {
            self.choice("correlation_phase", "", &["overlap", "origin"])?;
        }
        let detailed = self.flag("detailed_scf", false)?;
        self.choice(
            "stopping_mode",
            "joint",
            &["legacy", "joint", "joint2", "fixed"],
        )?;
        if mpi {
            self.int("spin_angular_read_batch", 1, 262144)?;
            self.flag("spin_angular_trace", false)?;
            self.flag("spin_angular_verify", false)?;
        }
        if !show_stopping && !detailed {
            self.report.remove("stopping_mode");
        }
        if !show_policy {
            for key in policy {
                self.report.remove(key);
            }
        }
        if n == 1 {
            self.report.remove("level_weighting");
        }
        // Explicit copies of fixed defaults do not require the radial menu.
        let custom = custom
            || self.data.iter().any(|(k, v)| match k.as_str() {
                "default_settings" => false,
                "minimum_radial_solver_iterations" => v.as_integer() != Some(3),
                "orthogonalization_order" => v.as_integer() != Some(1),
                "enforce_orbital_orthogonality" => v.as_bool() != Some(true),
                "relative_extremum_cutoff" => number(v) != Some(0.05),
                "mixing_damping_factors" => match v.as_array() {
                    Some(a) => a.iter().any(|x| number(x) != Some(0.)),
                    None => number(v) != Some(0.),
                },
                "radial_methods" => !v
                    .as_array()
                    .is_some_and(|a| a.iter().all(|x| x.as_str() == Some(""))),
                _ => true,
            });
        self.positive("working_tolerance")?;
        self.positive("relative_extremum_cutoff")?;
        if self.has("radial_methods") {
            ensure!(
                self.strings("radial_methods", true)?.len() == 4,
                "radial_methods: expected four strings"
            );
        }
        self.text("suppress_radial_inversion", "")?;
        if let Some(x) = self.real("orbital_damping_factor")? {
            ensure!(
                x.abs() > 0. && x.abs() < 1.,
                "orbital_damping_factor: require 0 < abs(x) < 1"
            );
            self.text("damping_orbitals", "*")?;
        }
        let key = "mixing_damping_factors";
        if self.data.get(key).is_some_and(Value::is_array) {
            ensure!(self.numbers(key)?.len() == n, "{key}: expected {n} entries");
        } else if self.has(key) {
            self.real(key)?;
            self.emit("scalar_mixing", true);
        }
        self.int(
            "orbital_updates_per_scf_iteration",
            0,
            (i32::MAX - 1).into(),
        )?;
        self.int("minimum_radial_solver_iterations", 1, i32::MAX.into())?;
        self.flag("enforce_orbital_orthogonality", true)?;
        self.int("orthogonalization_order", 1, 2)?;
        self.default_for_report("minimum_radial_solver_iterations", 3);
        self.default_for_report("orthogonalization_order", 1);
        self.default_for_report("relative_extremum_cutoff", 0.05);
        self.default_for_report("mixing_damping_factors", 0.0);
        self.default_for_report("orbital_damping_factor", 0.0);
        self.settings(custom)
    }
    fn ci(&mut self) -> Result<()> {
        self.levels(false)?;
        self.required("self_energy")?;
        let se = self.flag("self_energy", false)?;
        let restart = self.flag("restart", false)?;
        self.settings(restart || self.has("speed_of_light_au"))?;
        if !restart {
            self.positive("speed_of_light_au")?;
            let zf = self.flag("zero_first", false)?;
            self.required("breit")?;
            self.flag("breit", false)?;
            self.real("transverse_photon_frequency_scale")?;
            self.default_for_report("transverse_photon_frequency_scale", 1.0);
            self.required("vacuum_polarization")?;
            for k in [
                "vacuum_polarization",
                "normal_mass_shift",
                "specific_mass_shift",
            ] {
                self.flag(k, false)?;
            }
            if se {
                self.required("self_energy_max_n")?;
                self.int("self_energy_max_n", 0, 8)?;
            }
            ensure!(
                !self.flag("save_matrix_source", false)? || !zf,
                "save_matrix_source: incompatible with zero_first"
            );
            if !zf {
                let matrix = self.text("reuse_matrix", "")?;
                let mapping = self.text("angular_map", "")?;
                ensure!(
                    mapping.is_empty() || matrix.is_empty(),
                    "angular_map and reuse_matrix are mutually exclusive"
                );
                let source = self.choice("angular_source", "auto", &["auto", "off", "explicit"])?;
                ensure!(
                    source != "off" || mapping.is_empty(),
                    "angular_map requires angular_source"
                );
                if source == "explicit" {
                    self.required("angular_source_path")?;
                    self.text("angular_source_path", "")?;
                }
                let policy = self.choice("shared_cache", "read", &["off", "read", "read_write"])?;
                if policy != "off" {
                    self.choice(
                        "shared_cache_parts",
                        "pairs",
                        &["pairs", "radial", "angular", "all"],
                    )?;
                }
                if policy != "off" || source != "off" {
                    self.text("shared_cache_root", "")?;
                }
                if policy == "read_write" {
                    self.int("shared_cache_max_bytes", 0, i64::MAX)?;
                }
            }
        }
        Ok(())
    }
    fn jj(&mut self) -> Result<()> {
        self.source()?;
        self.flag("serial", false)?;
        self.flag("post_serial", false)?;
        self.flag("unique_labeling", true)?;
        let all = self.flag("all_levels", true)?;
        if !all {
            self.levels(true)?;
        }
        let omitted = self.real("max_omitted_percent")?.unwrap_or(1.);
        self.default_for_report("max_omitted_percent", omitted);
        ensure!(omitted >= 0., "max_omitted_percent: negative");
        let mut custom = !all || omitted != 1.;
        if omitted > 0. {
            custom |= self.real("coefficient_threshold")?.unwrap_or(0.005) != 0.005;
            self.default_for_report("coefficient_threshold", 0.005);
            custom |= self.flag("write_csf_list", false)?;
            custom |= self.flag("write_ls_expansion", false)?;
        }
        custom |= self.real("reporting_weight_threshold")?.unwrap_or(0.001) != 0.001;
        custom |= self
            .data
            .get("d_shell_label_convention")
            .and_then(Value::as_integer)
            == Some(0);
        self.int("d_shell_label_convention", 0, 1)?;
        self.default_for_report("d_shell_label_convention", 1);
        self.default_for_report("reporting_weight_threshold", 0.001);
        self.settings(custom)
    }
    fn pair(&mut self, key: &str) -> Result<()> {
        self.source()?;
        ensure!(
            valid_state(&self.text(key, "")?),
            "{key}: required valid state name"
        );
        Ok(())
    }
    fn transition(&mut self, app: &str, limit: i32) -> Result<()> {
        self.pair("final_state")?;
        let mut custom = self.grid(limit)?;
        custom |= !self.flag("dump_angular_data", true)?;
        if app == "transition" {
            self.required("multipoles")?;
            let m = self.strings("multipoles", false)?;
            ensure!(
                !m.is_empty()
                    && m.iter()
                        .all(|s| matches!(s.as_bytes(), [b'E' | b'M', b'1'..=b'9'])),
                "multipoles: expected E1..E9 or M1..M9"
            );
            for op in ["M1", "E2"] {
                if m.iter().any(|x| x == op) {
                    self.flag(&format!("{}_different_j", op.to_lowercase()), false)?;
                }
            }
        } else if self.has("initial_two_j") || self.has("final_two_j") {
            for k in ["initial_two_j", "final_two_j"] {
                self.required(k)?;
                for (i, v) in self.array(k)?.iter().enumerate() {
                    let n = v
                        .as_integer()
                        .filter(|&x| x >= 0 && x < i32::MAX.into())
                        .with_context(|| format!("{k}: expected nonnegative 2J"))?;
                    self.emit(&format!("{k}.{}", i + 1), n);
                }
            }
        }
        self.settings(custom)
    }
    fn line_shift(&mut self) -> Result<()> {
        self.pair("lower_state")?;
        self.required("fitted_factors")?;
        self.flag("fitted_factors", false)?;
        let mode = self.choice("report_mode", "both", &["both", "para", "ener"])?;
        let units = self.choice("units", "GHz", &["GHz", "MHz", "meV"])?;
        let relativistic = self.flag("relativistic_mass", true)?;
        let model = mode != "para" && self.flag("radial_moments", false)?;
        self.settings(mode != "both" || units != "GHz" || !relativistic || model)?;
        if mode != "para" {
            if model {
                for k in ["isotope_1", "isotope_2"] {
                    let a = self.numbers(k)?;
                    ensure!(
                        a.len() == 6 && a[0] > 0.,
                        "{k}: expected six parameters starting with positive mass"
                    );
                }
            } else {
                for k in ["mass_1_u", "mass_2_u"] {
                    self.required(k)?;
                    self.positive(k)?;
                }
                self.required("delta_r2_fm2")?;
                self.real("delta_r2_fm2")?;
            }
        }
        Ok(())
    }
    fn merge(&mut self, capacity: i32) -> Result<()> {
        let mode = self.choice("mode", "", &["select", "merge", "inspect", "verify"])?;
        let mut keys = vec!["report_dir"];
        match mode.as_str() {
            "select" => keys.extend(["input", "map", "output"]),
            "verify" => keys.extend(["input", "header", "descriptor"]),
            _ => {
                keys.push("base");
                if mode == "merge" {
                    keys.extend(["header", "output"]);
                } else {
                    self.text("header", "")?;
                }
                let sources = self.array("sources")?;
                ensure!(
                    !sources.is_empty() && sources.len() <= capacity as usize,
                    "sources: expected 1..{capacity} entries"
                );
                for (i, v) in sources.into_iter().enumerate() {
                    self.nested(&format!("sources.{}", i + 1), v, |s| {
                        for k in ["path", "map"] {
                            s.required(k)?;
                            s.text(k, "")?;
                        }
                        Ok(())
                    })?;
                }
            }
        }
        for k in keys {
            self.required(k)?;
            self.text(k, "")?;
        }
        Ok(())
    }
    fn check(&mut self, app: &str, mpi: bool, grid: i32, capacity: i32, path: usize) -> Result<()> {
        if matches!(app, "mcdhf" | "ci-solver") {
            self.choice("davidson_profile", "default", &["default", "compact"])?;
        }
        match app {
            "spin-angular" => {
                self.int("window_power", 1, 23)?;
                if self.flag("write_ci_order", false)? {
                    ensure!(
                        !self
                            .data
                            .get("zero_first")
                            .and_then(Value::as_bool)
                            .unwrap_or(false),
                        "write_ci_order requires full interaction"
                    );
                    self.text("shared_cache_root", "")?;
                    self.int("shared_cache_max_bytes", 0, i64::MAX)?;
                }
                self.default_for_report("window_power", 20);
                let zf = self.flag("zero_first", false)?;
                ensure!(
                    !self.flag("reuse", false)? || (mpi && !zf),
                    "reuse: requires MPI without zero_first"
                );
                if !mpi {
                    self.int("reuse_cache_mib", 0, 4096)?;
                    self.default_for_report("reuse_cache_mib", 0);
                }
                self.text("csf_descriptors", "")?;
                self.text("header", "")?;
            }
            "wfn-estimator" => {
                let custom = self.grid(grid)?;
                self.text("header", "")?;
                self.estimate(false, path)?;
                let rev = self.array("revisions")?;
                self.settings(custom || !rev.is_empty())?;
                for (i, v) in rev.into_iter().enumerate() {
                    self.nested(&format!("revisions.{}", i + 1), v, |s| {
                        s.estimate(true, path)
                    })?;
                }
            }
            "mcdhf" => {
                self.choice("density_mode", "block", &["block", "direct"])?;
                self.choice(
                    "potential_index",
                    "both",
                    &["scan", "lookup", "bitmap", "both"],
                )?;
                let custom = self.grid(grid)?;
                self.scf(custom, mpi)?;
            }
            "ci-solver" => self.ci()?,
            "jj2lsj" => self.jj()?,
            "hyperfine" | "isotope" | "gj" | "radial-density" => {
                self.source()?;
                if mpi {
                    ensure!(
                        self.flag("default_settings", true)?,
                        "default_settings: MPI supports only true"
                    );
                } else {
                    let custom = self.grid(grid)? || self.has("first_order_csf_cutoff");
                    self.int("first_order_csf_cutoff", 0, i32::MAX.into())?;
                    self.settings(custom)?;
                }
                if app == "isotope" {
                    self.flag("higher_order_field_shift", false)?;
                    self.flag("save_angular_cache", false)?;
                    if mpi {
                        self.choice("index_method", "d1", &["d1", "d2"])?;
                        self.choice("index_budget", "legacy", &["legacy", "shared"])?;
                    }
                }
                if app == "radial-density" {
                    self.int("order", 1, 2)?;
                    self.default_for_report("order", 2);
                }
            }
            "biorthtransform" | "transition" => {
                if app == "transition" {
                    self.int("batch_size", 0, i64::from(i32::MAX) / 6)?;
                    self.default_for_report("batch_size", 8192);
                } else {
                    self.int("batch_size", 1, i32::MAX.into())?;
                    self.default_for_report("batch_size", 4096);
                    self.choice("budget", "legacy", &["legacy", "coordinated"])?;
                }
                self.transition(app, grid)?;
            }
            "isotope-line-shift" => self.line_shift()?,
            "wavefunction-quality" => {
                self.choice("mode", "inspect", &["inspect"])?;
                for k in ["input_dir", "output_dir"] {
                    self.required(k)?;
                    self.text(k, "")?;
                }
            }
            "wfn-merge" => self.merge(capacity)?,
            "nucleus" => {
                for k in [
                    "nuclear_charge",
                    "nuclear_mass_u",
                    "nuclear_spin",
                    "nuclear_magnetic_dipole_moment",
                    "nuclear_electric_quadrupole_moment",
                ] {
                    self.required(k)?;
                    let x = self.real(k)?.unwrap_or(0.);
                    match k {
                        "nuclear_charge" => ensure!(x > 0., "{k}: must be positive"),
                        "nuclear_mass_u" | "nuclear_spin" => {
                            ensure!(x >= 0., "{k}: must be nonnegative")
                        }
                        _ => (),
                    }
                }
                self.required("nuclear_mass_number")?;
                let mass = self.real("nuclear_mass_number")?.unwrap_or(0.);
                ensure!(
                    mass >= 0. && mass.fract() == 0.,
                    "nuclear_mass_number: expected nonnegative integer"
                );
                if mass > 0. {
                    for k in ["fermi_diffuseness_fm", "fermi_half_density_radius_fm"] {
                        self.required(k)?;
                        self.positive(k)?;
                    }
                }
            }
            _ => bail!("unsupported application"),
        }
        self.finish()
    }
}
// Display the options relevant to this calculation, independently of the solver packet.
// In particular, a hidden default must not affect key presence or option validation.
fn write_report(packet: &mut Packet, mut t: Table, app: &str, mpi: bool) {
    let flag = |key: &str| t.get(key).and_then(Value::as_bool).unwrap_or(false);
    let custom = !flag("default_settings");
    let restart = flag("restart");
    let zero_first = flag("zero_first");
    let breit = flag("breit");
    if app == "spin-angular" && (!mpi || zero_first) {
        t.remove("reuse");
    }
    if app == "ci-solver" {
        if !custom {
            t.remove("restart");
            if !mpi && !zero_first {
                t.remove("zero_first");
            }
        }
        if !breit {
            t.remove("transverse_photon_frequency_scale");
        }
    }
    // Keep runtime-dependent entries in the same group as their overrides.
    // Empty slots are filled after initialization and skipped in --check-config.
    let radial = [
        "speed_of_light_au",
        "grid.radial_grid_scale",
        "grid.transformed_grid_step",
        "grid.asymptotic_grid_step",
        "grid.radial_point_count",
        "working_tolerance",
    ];
    if let Some(Value::Table(grid)) = t.remove("grid") {
        for (name, value) in grid {
            t.insert(format!("grid.{name}"), value);
        }
    }
    let mut group = |keys: &[&str]| {
        let mut first = true;
        for &key in keys {
            let value = t.remove(key);
            let runtime = custom
                && (radial.contains(&key)
                    || matches!(
                        key,
                        "radial_methods"
                            | "suppress_radial_inversion"
                            | "orbital_updates_per_scf_iteration"
                    ));
            if value.is_none() && !runtime {
                continue;
            }
            if first {
                packet.put("$group", "");
                first = false;
            }
            packet.put(
                &format!("$report.{key}"),
                value.as_ref().map(display_value).unwrap_or_default(),
            );
        }
    };
    match app {
        "spin-angular" => {
            group(&["zero_first", "reuse"]);
        }
        "mcdhf" => {
            group(&[
                "default_settings",
                "levels_by_block",
                "level_weighting",
                "level_weights",
            ]);
            group(&[
                "varied_orbitals",
                "spectroscopic_orbitals",
                "max_iterations",
            ]);
            group(&[
                "multiplier_policy",
                "orbital_damping",
                "extra_updates",
                "radial_protection",
            ]);
            group(&["stopping_mode", "correlation_phase"]);
            if custom {
                group(&radial);
                group(&[
                    "relative_extremum_cutoff",
                    "radial_methods",
                    "suppress_radial_inversion",
                    "orbital_damping_factor",
                    "damping_orbitals",
                    "mixing_damping_factors",
                ]);
                group(&[
                    "orbital_updates_per_scf_iteration",
                    "minimum_radial_solver_iterations",
                    "enforce_orbital_orthogonality",
                    "orthogonalization_order",
                ]);
            }
        }
        "ci-solver" => {
            group(&[
                "default_settings",
                "restart",
                "zero_first",
                "levels_by_block",
            ]);
            if custom && !restart {
                group(&["speed_of_light_au"]);
            }
            group(&[
                "breit",
                "transverse_photon_frequency_scale",
                "vacuum_polarization",
                "normal_mass_shift",
                "specific_mass_shift",
                "self_energy",
                "self_energy_max_n",
            ]);
        }
        "wfn-estimator" => {
            group(&["default_settings"]);
            group(&[
                "previous_wfn",
                "previous_orb",
                "new_add_method",
                "new_add_orb",
                "new_add_wfn",
                "z_shift",
                "allow_hydrogenic_fallback",
                "revisions",
            ]);
            if custom {
                group(&radial);
            }
        }
        "jj2lsj" => {
            group(&["source", "unique_labeling", "default_settings"]);
            if custom {
                group(&[
                    "all_levels",
                    "levels_by_block",
                    "max_omitted_percent",
                    "coefficient_threshold",
                    "reporting_weight_threshold",
                    "write_csf_list",
                    "write_ls_expansion",
                    "d_shell_label_convention",
                ]);
            }
        }
        "gj" | "hyperfine" | "isotope" | "radial-density" => {
            group(&[
                "default_settings",
                "source",
                "order",
                "higher_order_field_shift",
                "save_angular_cache",
            ]);
            if custom {
                group(&radial);
                group(&["first_order_csf_cutoff"]);
            }
        }
        "transition" | "biorthtransform" => {
            group(&[
                "default_settings",
                "source",
                "final_state",
                "initial_two_j",
                "final_two_j",
                "multipoles",
                "m1_different_j",
                "e2_different_j",
            ]);
            if custom {
                group(&["dump_angular_data"]);
                group(&radial);
            }
        }
        "isotope-line-shift" => {
            group(&[
                "default_settings",
                "source",
                "lower_state",
                "fitted_factors",
            ]);
            if custom {
                group(&[
                    "report_mode",
                    "units",
                    "relativistic_mass",
                    "radial_moments",
                ]);
            }
            group(&[
                "mass_1_u",
                "mass_2_u",
                "delta_r2_fm2",
                "isotope_1",
                "isotope_2",
            ]);
        }
        "nucleus" => group(&[
            "nuclear_charge",
            "nuclear_mass_number",
            "fermi_diffuseness_fm",
            "fermi_half_density_radius_fm",
            "nuclear_mass_u",
            "nuclear_spin",
            "nuclear_magnetic_dipole_moment",
            "nuclear_electric_quadrupole_moment",
        ]),
        "wavefunction-quality" => group(&["input_dir", "output_dir"]),
        "wfn-merge" => group(&[
            "mode",
            "base",
            "input",
            "sources",
            "map",
            "header",
            "descriptor",
            "output",
            "report_dir",
        ]),
        _ => unreachable!("validated application"),
    }
}

// Twelve significant digits for terminal display only, including nested arrays.
fn display_real(x: f64) -> String {
    let rounded = format!("{x:.11e}");
    let (digits, exponent) = rounded.split_once('e').unwrap();
    let exponent: i32 = exponent.parse().unwrap();
    if !(-4..12).contains(&exponent) {
        return format!(
            "{}e{exponent}",
            digits.trim_end_matches('0').trim_end_matches('.')
        );
    }
    let value = rounded.parse::<f64>().unwrap();
    format!("{value:?}")
}

fn display_value(value: &Value) -> String {
    match value {
        Value::Float(x) => display_real(*x),
        Value::Array(items) => format!(
            "[{}]",
            items
                .iter()
                .map(display_value)
                .collect::<Vec<_>>()
                .join(", ")
        ),
        Value::Table(t) => format!(
            "{{ {} }}",
            t.iter()
                .map(|(key, v)| format!("{key} = {}", display_value(v)))
                .collect::<Vec<_>>()
                .join(", ")
        ),
        _ => value.to_string(),
    }
}

// SAFETY: Fortran provides 32 writable bytes, more than the longest finite f64 display.
#[unsafe(no_mangle)]
unsafe extern "C" fn relatom_config_real(x: f64, buffer: *mut u8) {
    let text = if x.is_finite() {
        display_real(x)
    } else {
        x.to_string()
    };
    let output = unsafe { std::slice::from_raw_parts_mut(buffer, 32) };
    output.fill(b' ');
    output[..text.len()].copy_from_slice(text.as_bytes());
}

fn number(v: &Value) -> Option<f64> {
    v.as_float()
        .or_else(|| v.as_integer().map(|n| n as f64))
        .filter(|x| x.is_finite())
}
fn valid_text(s: &str) -> bool {
    !s.chars().any(char::is_control) && !s.ends_with(' ')
}

fn parse(
    input: &str,
    app: &str,
    mpi: bool,
    grid: i32,
    capacity: i32,
    path: usize,
) -> Result<String> {
    // Only a diagnostic executable may request auxiliary output. Both
    // variants read and report exactly the same application table.
    let instrumented = app.ends_with("_diag");
    let app = app.strip_suffix("_diag").unwrap_or(app);
    let mut root = toml::from_str::<Table>(input)?;
    let state = root
        .get("conf")
        .and_then(Value::as_str)
        .context("conf: required top-level string")?;
    ensure!(valid_state(state), "conf={state:?}: invalid state name");
    let mut packet = Packet::default();
    packet.put("conf", state);
    let context = format!("conf={state} {app}");
    let Some(Value::Table(data)) = root.remove(app) else {
        bail!("{context}: required table")
    };
    // All ranks receive the same root in the configuration packet, before chdir.
    if mpi || root.contains_key("mpi_tmp") {
        let scratch = root
            .get("mpi_tmp")
            .and_then(Value::as_str)
            .with_context(|| format!("{context}: mpi_tmp: required top-level string"))?;
        ensure!(
            valid_text(scratch) && !scratch.trim().is_empty(),
            "{context}: mpi_tmp: empty path, control character or trailing blank"
        );
        ensure!(
            scratch.len() <= path,
            "{context}: mpi_tmp: path is too long: {} bytes, capacity {path}",
            scratch.len()
        );
        if mpi {
            packet.put("mpi_tmp", scratch);
        }
    }
    for key in [
        "header",
        "csf_descriptors",
        "reuse_matrix",
        "angular_map",
        "angular_source_path",
        "shared_cache_root",
    ] {
        if let Some(Value::String(filename)) = data.get(key) {
            ensure!(filename.len() <= path, "{context}.{key}: path too long");
        }
    }
    let diagnostic_output = ["detailed_scf", "spin_angular_trace", "spin_angular_verify"]
        .iter()
        .any(|key| data.get(*key).and_then(Value::as_bool) == Some(true));
    let mut fields = Fields {
        report: data.clone(),
        data,
        prefix: String::new(),
        out: &mut packet,
    };
    fields
        .check(app, mpi, grid, capacity, path)
        .map_err(|e| anyhow::anyhow!("{context}.{e:#}"))?;
    write_report(fields.out, fields.report, app, mpi);
    ensure!(
        instrumented || !diagnostic_output,
        "{context}: diagnostic output requires {app}{}_diag",
        if mpi { "_mpi" } else { "" }
    );
    ensure!(
        packet.0.len() <= i32::MAX as usize,
        "{context}: configuration too large"
    );
    Ok(packet.0)
}

// SAFETY: the caller supplies two NUL-terminated strings. The receiver copies
// the borrowed packet before returning. No Rust allocation crosses the ABI.
#[unsafe(no_mangle)]
unsafe extern "C" fn relatom_read_config(
    file: *const c_char,
    app: *const c_char,
    mpi: i32,
    grid: i32,
    capacity: i32,
    path: i32,
    receive: extern "C" fn(*const u8, i32),
) -> i32 {
    let result = std::panic::catch_unwind(|| -> Result<()> {
        let file = unsafe { CStr::from_ptr(file) }.to_str()?;
        let app = unsafe { CStr::from_ptr(app) }.to_str()?;
        let input = std::fs::read_to_string(file).with_context(|| format!("cannot read {file}"))?;
        let packet = parse(&input, app, mpi != 0, grid, capacity, path as usize)?;
        receive(packet.as_ptr(), packet.len() as i32);
        Ok(())
    });
    match result {
        Ok(Ok(())) => 0,
        Ok(Err(e)) => {
            eprintln!("Error [config] {e:#}");
            2
        }
        Err(_) => 2,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn read(app: &str, fields: &str) -> Result<String> {
        parse(
            &format!("conf='example'\nmpi_tmp='.'\n[{app}]\n{fields}"),
            app,
            true,
            590,
            127,
            1024,
        )
    }

    #[test]
    fn scope_and_identity() {
        let base = "[hyperfine]\nsource='ci'\n[isotope]\nsource=false";
        assert!(
            parse(
                &format!("conf='{}'\nmpi_tmp='.'\n{base}", "a".repeat(127)),
                "hyperfine",
                true,
                590,
                127,
                1024
            )
            .is_ok()
        );
        for state in ["", "a b", "a.b", "a/b", "a\\b", &"a".repeat(128)] {
            assert!(
                parse(
                    &format!("conf='{state}'\nmpi_tmp='.'\n{base}"),
                    "hyperfine",
                    true,
                    590,
                    127,
                    1024
                )
                .is_err()
            );
        }
        assert!(parse(base, "hyperfine", true, 590, 127, 1024).is_err());
        assert!(parse("conf='a'", "hyperfine", true, 590, 127, 1024).is_err());
        let error = read("hyperfine", "source='ci'\nconf='b'")
            .unwrap_err()
            .to_string();
        assert!(error.contains("conf=example hyperfine.conf"), "{error}");
    }
    #[test]
    fn mpi_tmp_belongs_to_the_launch_configuration() {
        let read = |root: &str, mpi: bool| {
            let text = format!("conf='case'\n{root}\n[spin-angular]\n");
            parse(&text, "spin-angular", mpi, 590, 127, 1024)
        };
        assert!(read("", false).is_ok());
        for root in [
            "",
            "mpi_tmp=1",
            "mpi_tmp=''",
            "mpi_tmp='   '",
            "mpi_tmp=\"a\\nb\"",
            "mpi_tmp='x '",
        ] {
            assert!(
                read(root, true)
                    .unwrap_err()
                    .to_string()
                    .contains("mpi_tmp")
            );
        }
        let path = format!("{}ab", "长".repeat(340));
        let field = format!("mpi_tmp='{path}cd'");
        assert!(
            read(&field, true)
                .unwrap()
                .contains(&format!("mpi_tmp\0{path}cd\0"))
        );
        assert!(read(&field, false).is_ok());
        assert!(read(&format!("mpi_tmp='{path}cde'"), true).is_err());
        assert!(read("mpi_tmp=\"/tmp path/it's literal\"", true).is_ok());
    }

    #[test]
    fn compact_display() {
        assert_eq!(display_real(0.05), "0.05");
        assert_eq!(display_real(0.0), "0.0");
        assert_eq!(display_real(137.035_999_139), "137.035999139");
        assert_eq!(display_real(1.5625000000000009e-8), "1.5625e-8");
        assert_eq!(display_real(-7.142857142857142e-8), "-7.14285714286e-8");
        assert_eq!(display_real(1e-12), "1e-12");
        let packet = read("mcdhf", "levels_by_block=['1']\nvaried_orbitals='1s'").unwrap();
        for key in [
            "level_weighting",
            "working_tolerance",
            "multiplier_policy",
            "spin_angular_trace",
            "debug",
        ] {
            assert!(!packet.contains(&format!("$report.{key}\0")));
        }
    }
    #[test]
    fn conditional_settings() {
        let keys = |app, text: &str| {
            read(app, text)
                .unwrap()
                .split('\0')
                .filter_map(|key| key.strip_prefix("$report."))
                .map(String::from)
                .collect::<Vec<_>>()
        };
        let single = "levels_by_block=['1']\nvaried_orbitals=''";
        assert_eq!(
            keys("mcdhf", single),
            [
                "default_settings",
                "levels_by_block",
                "varied_orbitals",
                "spectroscopic_orbitals",
                "max_iterations"
            ]
        );
        assert_eq!(keys("spin-angular", "zero_first=true"), ["zero_first"]);
        assert_eq!(keys("spin-angular", ""), ["zero_first", "reuse"]);
        let cold = "levels_by_block=['1']\nbreit=false\nvacuum_polarization=false\nself_energy=false\nsave_matrix_source=true";
        assert_eq!(
            keys("ci-solver", cold),
            [
                "default_settings",
                "zero_first",
                "levels_by_block",
                "breit",
                "vacuum_polarization",
                "normal_mass_shift",
                "specific_mass_shift",
                "self_energy"
            ]
        );
        let restart = "levels_by_block=['1']\nrestart=true\nself_energy=true";
        assert_eq!(
            keys("ci-solver", restart),
            [
                "default_settings",
                "restart",
                "levels_by_block",
                "self_energy"
            ]
        );
        let multi = "levels_by_block=['1-2']\nvaried_orbitals='1s'\nradial_protection='guarded'";
        assert_eq!(
            keys("mcdhf", multi),
            [
                "default_settings",
                "levels_by_block",
                "level_weighting",
                "varied_orbitals",
                "spectroscopic_orbitals",
                "max_iterations",
                "multiplier_policy",
                "orbital_damping",
                "extra_updates",
                "radial_protection"
            ]
        );
    }
    #[test]
    fn report_defaults_do_not_activate_options() {
        let packet = read("mcdhf", "levels_by_block=['1']\nvaried_orbitals='1s'").unwrap();
        assert!(packet.contains("$report.max_iterations\x00100\0"));
        assert!(packet.contains("$report.default_settings\0true\0"));
        assert!(!packet.contains("\0max_iterations\0"));
        assert!(!packet.contains("\0orbital_damping_factor\0"));
        assert!(!packet.contains("scalar_mixing"));
        let packet = read("wfn-estimator", "previous_wfn='a.wfn'\n[[wfn-estimator.revisions]]\norbitals='2s'\nnew_add_method='thomas-fermi'").unwrap();
        assert!(packet.contains("new_add_orb = \"*\""));
    }
    #[test]
    fn calculation_and_diagnostic_settings() {
        let input = "conf='case'\nmpi_tmp='.'\n[mcdhf]\nlevels_by_block=['1']\nvaried_orbitals='1s'\nstopping_mode='fixed'\n";
        let ordinary = parse(input, "mcdhf", false, 590, 127, 1024).unwrap();
        assert!(ordinary.contains("stopping_mode\0fixed\0"));
        let detail = format!("{input}detailed_scf=true\n");
        assert!(
            parse(&detail, "mcdhf", false, 590, 127, 1024)
                .unwrap_err()
                .to_string()
                .contains("mcdhf_diag")
        );
        assert!(parse(&detail, "mcdhf_diag", false, 590, 127, 1024).is_ok());
        let cache = "conf='case'\nmpi_tmp='.'\n[spin-angular]\nreuse_cache_mib=4096\n";
        assert!(parse(cache, "spin-angular", false, 590, 127, 1024).is_ok());
        assert!(parse(cache, "spin-angular", true, 590, 127, 1024).is_err());
        for invalid in [
            "window_power=0",
            "window_power=24",
            "reuse_cache_mib=-1",
            "reuse_cache_mib=4097",
        ] {
            assert!(
                parse(
                    &format!("conf='case'\nmpi_tmp='.'\n[spin-angular]\n{invalid}"),
                    "spin-angular",
                    false,
                    590,
                    127,
                    1024
                )
                .is_err()
            );
        }
    }

    #[test]
    fn incompatible_options() {
        for (app, fields, key) in [
            ("spin-angular", "zero_first=true\nreuse=true", "reuse"),
            ("spin-angular", "reuse=1", "reuse"),
            (
                "isotope",
                "source='ci'\ndefault_settings=false",
                "default_settings",
            ),
            ("isotope", "source='auto'", "source"),
            (
                "jj2lsj",
                "source='ci'\nall_levels=false\nlevels_by_block=['']",
                "levels_by_block",
            ),
            (
                "jj2lsj",
                "source='ci'\nmax_omitted_percent=0.0\nwrite_csf_list=true",
                "write_csf_list",
            ),
            ("wfn-estimator", "previous_wfn='old.w'", "previous_wfn"),
            (
                "wfn-estimator",
                "new_add_method='file'\nnew_add_wfn='old.w'",
                "new_add_wfn",
            ),
            ("wfn-estimator", "new_add_method='file'", "new_add_wfn"),
            (
                "wfn-estimator",
                "new_add_method='hydrogenic'\nz_shift=1.0",
                "z_shift",
            ),
            (
                "wfn-estimator",
                "new_add_method='shifted-hydrogenic'",
                "z_shift",
            ),
            (
                "wfn-estimator",
                "previous_wfn='a.wfn'\n[[wfn-estimator.revisions]]\norbitals='4s'",
                "revisions.1.new_add_method",
            ),
            (
                "wfn-estimator",
                "new_add_method='thomas-fermi'\ngrid.bad=1",
                "grid.bad",
            ),
            (
                "wfn-estimator",
                "new_add_method='thomas-fermi'\ngrid.radial_point_count=591",
                "grid.radial_point_count",
            ),
            (
                "ci-solver",
                "restart=true\nlevels_by_block=['1']\nself_energy=true\nbreit=true",
                "breit",
            ),
            (
                "ci-solver",
                "levels_by_block=['1']\nself_energy=true\nbreit=true\nvacuum_polarization=true",
                "self_energy_max_n",
            ),
            (
                "transition",
                "source='ci'\nfinal_state='a'\nmultipoles=['E0']",
                "multipoles",
            ),
            (
                "wfn-merge",
                "mode='merge'\nsources=[{path='a'}]",
                "sources.1.map",
            ),
        ] {
            let message = read(app, fields).unwrap_err().to_string();
            assert!(
                message.contains(&format!("conf=example {app}.{key}")),
                "{message}"
            );
        }
    }
    #[test]
    fn retired_debug_keys_are_rejected_even_by_diagnostic_tools() {
        for (app, fields, flag) in [
            ("wfn-estimator", "new_add_method='thomas-fermi'", "tfpot"),
            (
                "mcdhf",
                "levels_by_block=['1']\nvaried_orbitals='1s'",
                "fndblk",
            ),
            (
                "transition",
                "source='ci'\nfinal_state='lower'\nmultipoles=['E1']",
                "bessel",
            ),
            ("hyperfine", "source='ci'", "machine_constants"),
            ("gj", "source='ci'", "machine_constants"),
            ("isotope", "source='ci'", "v_coefficients"),
            ("radial-density", "source='ci'", "v_coefficients"),
        ] {
            let input = format!("conf='test'\nmpi_tmp='.'\n[{app}]\n{fields}\n");
            for name in [app.to_owned(), format!("{app}_diag")] {
                for mpi in [false, true] {
                    if mpi && app == "wfn-estimator" {
                        continue;
                    }
                    let check = |s: &str| parse(s, &name, mpi, 590, 127, 1024);
                    check(&input).unwrap();
                    for setting in [
                        "debug=[]",
                        &format!("debug=['{flag}']"),
                        "debug_file='old.dbg'",
                    ] {
                        let error = check(&format!("{input}{setting}")).unwrap_err();
                        let key = setting.split_once('=').unwrap().0;
                        assert!(
                            format!("{error:#}").contains(&format!("{app}.{key}: unknown")),
                            "{name}: {error:#}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn scf_validation() {
        let base = "levels_by_block=['1-3,5','2']\nvaried_orbitals='4p,4s'\n";
        for fields in [
            "level_weighting='user'\nlevel_weights=[2.0]",
            "mixing_damping_factors=[0.5]",
            "stopping_mode='invalid'",
            "default_settings=true\ngrid.transformed_grid_step=0.04",
            "orbital_damping='fixed=1'",
            "spin_angular_read_batch=262145",
            "speed_of_light_au=nan",
            "working_tolerance=inf",
            "extra_updates=-1",
            "max_iterations=1.0",
            "orbital_damping_factor=0.0",
            "radial_methods=['']",
        ] {
            assert!(
                read("mcdhf", &format!("{base}{fields}")).is_err(),
                "{fields}"
            );
        }
        let packet = read(
            "mcdhf",
            &format!(
                "{base}default_settings=true\nstopping_mode='joint2'\ncorrelation_phase='overlap'"
            ),
        )
        .unwrap();
        assert!(packet.contains("correlation_phase\0overlap\0"));
        read("mcdhf",&format!("{base}default_settings=true\northogonalization_order=1\nminimum_radial_solver_iterations=3")).unwrap();
        let packet = read("mcdhf", base).unwrap();
        assert!(!packet.contains("correlation_phase"));
        assert!(packet.contains("default_settings\0true\0"));
    }
    #[test]
    fn projection_and_restart() {
        let fields = read("wfn-estimator", "previous_wfn='source.wfn'").unwrap();
        assert!(!fields.contains("new_add_method"));
        let fields = read(
            "ci-solver",
            "restart=true\nlevels_by_block=['1']\nself_energy=false",
        )
        .unwrap();
        assert!(fields.contains("default_settings\0false\0"));
        assert!(!fields.contains("breit"));
    }
}
