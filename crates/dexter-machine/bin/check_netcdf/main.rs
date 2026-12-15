//! See [`Args`] doc comment.

#![expect(clippy::wildcard_imports, reason = "bin")]
#![expect(clippy::missing_docs_in_private_items, reason = "bin")]
#![expect(clippy::min_ident_chars, reason = "verbosity")]

mod util;

use clap::Parser;
use clap_verbosity_flag::Verbosity;
use clap_verbosity_flag::log::Level;
use colored::Colorize;
use ndarray::Array1;
use std::{path::PathBuf, process::ExitCode, time::Instant};

use dexter_common::Interpolation1dType::Linear;
use dexter_common::Interpolation2dType::Bilinear;
use dexter_machine::extract::netcdf_fields::*;
use dexter_machine::*;
use report::*;
use style::*;
use util::*;

use clap::builder::styling::{AnsiColor, Effects, Style, Styles};

/// NOTE: must be up-to-date with Cargo.toml.
const VERSION: semver::Version = semver::Version::new(0, 0, 3);

/// Colors and emojis.
mod style {
    use super::*;

    pub(crate) const ST_NOP: Style = AnsiColor::White.on_default();
    pub(crate) const ST_OK: Style = AnsiColor::Green.on_default().effects(Effects::BOLD);
    pub(crate) const ST_WARN: Style = AnsiColor::Yellow.on_default().effects(Effects::BOLD);
    pub(crate) const ST_DEBUG: Style = AnsiColor::Blue.on_default().effects(Effects::BOLD);
    pub(crate) const ST_HEADER: Style = AnsiColor::Green.on_default().effects(Effects::BOLD);
    pub(crate) const ST_USAGE: Style = AnsiColor::Green.on_default().effects(Effects::BOLD);
    pub(crate) const ST_LITERAL: Style = AnsiColor::Cyan.on_default().effects(Effects::BOLD);
    pub(crate) const ST_PLACEHOLDER: Style = AnsiColor::Cyan.on_default();
    pub(crate) const ST_ERROR: Style = AnsiColor::Red.on_default().effects(Effects::BOLD);
    pub(crate) const ST_VALID: Style = AnsiColor::Cyan.on_default().effects(Effects::BOLD);
    pub(crate) const ST_INVALID: Style = AnsiColor::Yellow.on_default().effects(Effects::BOLD);

    /// Cargo's color style
    /// [source](https://github.com/crate-ci/clap-cargo/blob/master/src/style.rs).
    pub(crate) const CARGO_STYLING: Styles = Styles::styled()
        .header(ST_HEADER)
        .usage(ST_USAGE)
        .literal(ST_LITERAL)
        .placeholder(ST_PLACEHOLDER)
        .error(ST_ERROR)
        .valid(ST_VALID)
        .invalid(ST_INVALID);

    pub(crate) const OK: &str = "✅";
    pub(crate) const WARN: &str = "⚠️ ";
    pub(crate) const ERROR: &str = "❌";
    pub(crate) const DEBUG: &str = "⚙️";
    pub(crate) const FILE: &str = "💾";
    pub(crate) const SUCCESS: &str = "👌";
    pub(crate) const LENGTH: &str = "📏";
    pub(crate) const PATCH: &str = "🩹";
    pub(crate) const SHAPE: &str = "𝄜";
    pub(crate) const AXIS: &str = "✚";
    pub(crate) const FIRST: &str = "➡️ ";
    pub(crate) const LAST: &str = "🔚";
    pub(crate) const MONOTONICITY: &str = "📈";
    pub(crate) const SIGN: &str = "➕";
    pub(crate) const BUILD: &str = "╰┈➤";
}

/// Reporting helper types.
mod report {
    use super::*;

    #[derive(Default)]
    pub(crate) enum ReportStatus {
        Ok,
        #[default]
        Err,
    }

    #[derive(Default)]
    pub(crate) struct Report {
        pub(crate) version: ReportStatus,
        pub(crate) baxis: ReportStatus,
        pub(crate) raxis: ReportStatus,
        pub(crate) zaxis: ReportStatus,
        pub(crate) theta: ReportStatus,
        pub(crate) psit_norm: ReportStatus,
        pub(crate) psip_norm: ReportStatus,
        pub(crate) q: ReportStatus,
        pub(crate) g_norm: ReportStatus,
        pub(crate) i_norm: ReportStatus,
        pub(crate) b_norm: ReportStatus,
        pub(crate) rlab: ReportStatus,
        pub(crate) zlab: ReportStatus,
    }

    impl std::fmt::Display for ReportStatus {
        fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            let string = match self {
                Self::Ok => ok(&"OK"),
                Self::Err => error(&"ER"),
            };
            write!(f, "{string}")
        }
    }

    impl std::fmt::Display for Report {
        fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
            writeln!(f, "\t\t{:^12}:  {} ", "Version", self.version)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_BAXIS, self.baxis)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_RAXIS, self.raxis)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_ZAXIS, self.zaxis)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_THETA, self.theta)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_PSIT_NORM, self.psit_norm)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_PSIP_NORM, self.psip_norm)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_Q, self.q)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_G_NORM, self.g_norm)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_I_NORM, self.i_norm)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_B_NORM, self.b_norm)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_RLAB, self.rlab)?;
            writeln!(f, "\t\t{:^12}:  {} ", NC_ZLAB, self.zlab)?;
            Ok(())
        }
    }
}

/// A tool to check the validity of the netCDF file.
///
/// This program first attempts to extract all fields from the netCDF file and prints the results.
/// Then it attempts to build the `Geometry`, `Qfactor` and `Bfield` objects. If the
/// builds succeed, then the files should work with all routines.
#[derive(clap::Parser, Debug)]
#[clap(long_about, styles = style::CARGO_STYLING)]
struct Args {
    path: PathBuf,
    #[command(flatten)]
    verbosity: Verbosity,

    #[arg(skip)]
    v: bool,
    #[arg(skip)]
    vv: bool,
}

fn main() -> ExitCode {
    let mut args = Args::parse();

    // This is abuse
    args.v = args.verbosity.is_present();
    args.vv = matches!(args.verbosity.log_level(), Some(Level::Info));

    run(&args)
}

fn run(args: &Args) -> ExitCode {
    let mut report = Report::default();
    let start = Instant::now();

    println!(
        "\n{}",
        "========================= File ==========================".on_purple()
    );

    let file = match try_open_file(args) {
        Some(file) => {
            if let Ok(path) = std::path::absolute(&args.path) {
                println!("{} File: {}", emoji(&FILE), ok(&format!("{path:?}")))
            }
            file
        }
        None => return ExitCode::FAILURE,
    };

    match extract::version(&file) {
        Ok(version) => {
            let version_str = version.to_string();
            if version == VERSION {
                report.version = ReportStatus::Ok;
                println!("{} Found netCDF version: {}", emoji(&OK), ok(&version_str));
            } else {
                println!(
                    concat!("{} Found netCDF version: {}", " - current version: {}",),
                    emoji(&ERROR),
                    error(&version_str),
                    ok(&VERSION.to_string())
                );
            };
        }
        Err(err) => {
            let msg = format!(
                "{} '{}' unavailable ({})",
                emoji(&WARN),
                warn(&"version"),
                warn(&err),
            );
            eprintln!("{} ", msg.yellow()); // continue
        }
    };

    print!("\nLegend:");
    println!(
        "\t{}:        missing required field / hard error",
        error(&"red")
    );
    println!(
        "\t{}:     missing optional field / warning",
        warn(&"yellow")
    );
    println!(
        "\t{}/{}:  additional information",
        blue(&"blue"),
        "cyan".cyan()
    );
    println!("\t{}:      field OK", ok(&"green"));

    println!(
        "\n{}",
        "====================== Attributes =======================".on_blue()
    );

    let attrs = [NC_DESCRIPTION, NC_DATE, NC_SCRIPT, NC_FLUX];
    for attr in attrs {
        match extract::attribute(&file, attr) {
            Ok(string) => {
                println!(
                    "{} Found '{}' attribute:\n\t  value = '{}'",
                    emoji(&OK),
                    ok(&attr),
                    string
                )
            }
            Err(err) => eprintln!(
                "{} '{}' attribute unavailable ({})",
                emoji(&WARN),
                warn(&attr),
                warn(&err)
            ),
        }
    }

    println!(
        "\n{}",
        "=================== Scalar quantities ===================".on_blue()
    );

    let needed_scalars = [NC_BAXIS, NC_RAXIS, NC_ZAXIS, NC_RGEO];
    for scalar in needed_scalars {
        match extract::scalar::<f64>(&file, scalar) {
            Ok(value) => {
                println!(
                    "{} Found '{}' scalar: value = {:.9} [S.I]",
                    emoji(&OK),
                    ok(&scalar),
                    value
                )
            }
            Err(err) => eprintln!(
                "{} '{}' scalar unavailable ({})",
                emoji(&ERROR),
                error(&scalar),
                error(&err)
            ),
        };
    }

    let optional_scalars = [];
    for scalar in optional_scalars {
        match extract::scalar::<f64>(&file, scalar) {
            Ok(value) => {
                println!(
                    "{} Found '{}' scalar: value = {:.9} [S.I]",
                    emoji(&ST_OK),
                    ok(&scalar),
                    value
                )
            }
            Err(err) => eprintln!(
                "{} '{}' scalar unavailable ({})",
                emoji(&WARN),
                warn(&scalar),
                warn(&err)
            ),
        };
    }

    println!(
        "\n{}",
        "====================== Coordinates =======================".on_blue()
    );

    try_extract_1d(&file, args, NC_THETA);

    let (mut psit_exists, mut psip_exists) = (false, false);
    try_extract_flux(&file, args, NC_PSIT_NORM, &mut psit_exists);
    try_extract_flux(&file, args, NC_PSIP_NORM, &mut psip_exists);
    if !(psit_exists || psip_exists) {
        eprintln!(
            "{}  {}",
            emoji(&ERROR),
            error(&"no flux coordinate was found"),
        );
    }

    println!(
        "\n{}",
        "======================== Qfactor ========================".on_blue()
    );

    try_extract_1d(&file, args, NC_Q);

    println!(
        "\n{}",
        "======================== Currents =======================".on_blue()
    );

    try_extract_1d(&file, args, NC_G_NORM);
    try_extract_1d(&file, args, NC_I_NORM);

    println!(
        "\n{}",
        "======================== Bfield =========================".on_blue()
    );

    try_extract_2d(&file, args, NC_B_NORM);

    println!(
        "\n{}",
        "==================== R-Z Coordinates ====================".on_blue()
    );

    try_extract_2d(&file, args, NC_RLAB);
    try_extract_2d(&file, args, NC_ZLAB);

    // ===================================================================================================

    println!(
        "\n{}",
        "======================== Builds =========================".on_green()
    );

    match NcGeometryBuilder::new(&args.path, Linear, Bilinear).build() {
        Ok(geometry) => {
            println!(
                "{} {}: builds successfully {SUCCESS}",
                emoji(&BUILD),
                ok(&"Geometry")
            );
            report.baxis = ReportStatus::Ok;
            report.raxis = ReportStatus::Ok;
            report.zaxis = ReportStatus::Ok;
            if args.v {
                println!("{geometry:#?}")
            }
            println!(
                "      {} (raxis = {:.6})",
                blue(&"R axis patch"),
                geometry.raxis()
            );
            print_2d(&geometry.rlab_array(), args, &blue(&"unreachable"));
            println!(
                "      {} (zaxis = {:.6})",
                blue(&"Z axis patch"),
                geometry.zaxis()
            );
            print_2d(&geometry.zlab_array(), args, &blue(&"unreachable"));
            match geometry.r_values() {
                Some(r_values) => {
                    println!("      Found '{}':", NC_R.cyan());
                    let array = Array1::from_vec(r_values.to_vec());
                    print_1d(&array.view(), args, NC_R)
                }
                None => {
                    println!("      No '{}' found", NC_R.cyan());
                }
            }
            if geometry.rlab_array().is_all_nan() {
                report.rlab = ReportStatus::Ok
            }
            if geometry.zlab_array().is_all_nan() {
                report.zlab = ReportStatus::Ok
            }
        }
        Err(err) => eprintln!(
            "{} {}:  build failed ({})",
            emoji(&ERROR),
            error(&"Geometry"),
            error(&err)
        ),
    }
    match NcQfactorBuilder::new(&args.path, Linear).build() {
        Ok(qfactor) => {
            println!(
                "{} {}: builds successfully {SUCCESS}",
                emoji(&BUILD),
                ok(&"Qfactor")
            );
            if args.v {
                println!("{qfactor:#?}")
            }
            if psit_exists {
                println!("      Calculated '{}':", NC_PSIP_NORM.cyan());
                let array = Array1::from(qfactor.psip_values().to_vec());
                print_1d(&array.view(), args, NC_PSIP_NORM);
            }
            if psip_exists {
                println!("      Calculated '{}':", NC_PSIT_NORM.cyan());
                let array = Array1::from(qfactor.psit_values().to_vec());
                print_1d(&array.view(), args, NC_PSIT_NORM);
            }
            use FluxCoordinateState::*;
            match qfactor.psit_state() {
                Good | Bad => report.psit_norm = ReportStatus::Ok,
                NoValues => (),
            }
            match qfactor.psip_state() {
                Good | Bad => report.psip_norm = ReportStatus::Ok,
                NoValues => (),
            }
            if qfactor.q_values().iter().all(|v| v.is_finite()) {
                report.q = ReportStatus::Ok
            }
        }
        Err(err) => eprintln!(
            "{} {}:  build failed ({})",
            emoji(&ERROR),
            error(&"Qfactor"),
            error(&err)
        ),
    }

    match NcBfieldBuilder::new(&args.path, Linear, Bilinear).build() {
        Ok(bfield) => {
            println!(
                "{} {}: builds successfully {SUCCESS}",
                emoji(&BUILD),
                ok(&"Bfield")
            );
            println!("\t{}", blue(&"B axis patch"));
            print_2d(&bfield.b_array(), args, &blue(&"Axis"));
            if args.v {
                println!("{bfield:#?}")
            }
            if bfield.theta_array_padded().iter().all(|v| v.is_finite()) {
                report.theta = ReportStatus::Ok
            }
            if bfield.g_values().iter().all(|v| v.is_finite()) {
                report.g_norm = ReportStatus::Ok
            }
            if bfield.i_values().iter().all(|v| v.is_finite()) {
                report.i_norm = ReportStatus::Ok
            }
            if bfield.b_array_padded().is_all_nan() {
                report.b_norm = ReportStatus::Ok
            }
        }
        Err(err) => eprintln!(
            "{} {}:  build failed ({})",
            emoji(&ERROR),
            error(&"Bfield"),
            error(&err)
        ),
    }

    println!(
        "\n{}",
        "======================== Report =========================".on_magenta()
    );

    println!("{}: {:?}", blue(&"Duration"), start.elapsed());
    println!("{report}");

    ExitCode::SUCCESS
}

// ===============================================================================================

fn try_open_file(args: &Args) -> Option<extract::NcFile> {
    if !args.path.exists() {
        let msg = format!("{:?}: No such file or directory", args.path);
        eprintln!("{}", msg.red());
        return None;
    }
    if args.path.is_dir() {
        let msg = format!("{:?}: Is a directory", args.path);
        eprintln!("{}", msg.red());
        return None;
    }

    match extract::open(&args.path) {
        Ok(file) => Some(file),
        Err(NcError::FileOpenError { path, err }) => {
            let msg = format!("Error opening {path:?}: {err}");
            eprintln!("{}", msg.red());
            None
        }
        _ => unreachable!(),
    }
}

fn try_extract_flux(file: &netcdf::File, args: &Args, field: &str, exists: &mut bool) {
    match extract::array_1d::<f64>(file, field) {
        Ok(array) => {
            *exists = true;
            println!("{} Found '{}' values:", emoji(&OK), ok(&field));
            print_1d(&array.view(), args, field);
            if array[0] == 0.0 {
                println!("\t{} no axis patch needed", emoji(&PATCH))
            } else {
                println!("\t{} {} needs patching", emoji(&PATCH), blue(&"Axis"))
            }
        }
        Err(err) => eprintln!(
            "{} '{}' field unavailable: ({})",
            emoji(&WARN),
            warn(&field),
            warn(&err)
        ),
    };
}

fn try_extract_1d(file: &netcdf::File, args: &Args, field: &str) {
    match extract::array_1d::<f64>(file, field) {
        Ok(array) => {
            println!("{} Found '{}' 1D array:", emoji(&OK), ok(&field));
            print_1d(&array.view(), args, field);
        }
        Err(err) => eprintln!(
            "{} '{}' field unavailable ({})",
            emoji(&ERROR),
            error(&field),
            error(&err)
        ),
    }
}

fn try_extract_2d(file: &netcdf::File, args: &Args, field: &str) {
    match extract::array_2d::<f64>(file, field) {
        Ok(array) => {
            println!("{} Found '{}' 2D array:", emoji(&OK), ok(&field));
            print_2d(&array.view(), args, field);
        }
        Err(err) => eprintln!(
            "{} '{}' field unavailable ({})",
            emoji(&ERROR),
            error(&field),
            error(&err)
        ),
    }
}

fn emoji(input: &dyn std::fmt::Display) -> String {
    format!("{ST_NOP}{input}{ST_NOP}")
}

fn ok(input: &dyn std::fmt::Display) -> String {
    format!("{ST_OK}{input}{ST_NOP}")
}

fn warn(input: &dyn std::fmt::Display) -> String {
    format!("{ST_WARN}{input}{ST_NOP}")
}

fn error(input: &dyn std::fmt::Display) -> String {
    format!("{ST_ERROR}{input}{ST_NOP}")
}

fn blue(input: &dyn std::fmt::Display) -> String {
    format!("{ST_DEBUG}{input}{ST_NOP}")
}

#[cfg(test)]
mod test {
    use super::*;

    #[test]
    fn check_test_netcdfs() {
        let paths = [
            PathBuf::from(extract::TEST_NETCDF_PATH),
            PathBuf::from(extract::TOROIDAL_TEST_NETCDF_PATH),
            PathBuf::from(extract::POLOIDAL_TEST_NETCDF_PATH),
        ];
        for path in paths {
            let args = Args {
                path,
                verbosity: Verbosity::default(),
                v: true,
                vv: true,
            };
            match run(&args) {
                ExitCode::SUCCESS => (),
                _ => panic!("'run' returned error exit code"),
            }
        }
    }
}
