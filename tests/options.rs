// SPDX-License-Identifier: Apache-2.0
//! Compare the typed options with the C settings.
#![expect(clippy::unwrap_used, reason = "Tests use known-valid cases")]
use osqp::{AdaptiveRho, Case, Error, Settings, SettingsValues, SolverOptions, read_case, setup};
use std::{fs, num::NonZeroU32, path::Path};

fn count(value: i64) -> u32 {
    u32::try_from(value).unwrap()
}

/// Write valid C settings as options.
fn typed(values: &SettingsValues) -> SolverOptions {
    let interval = NonZeroU32::new(count(values.adaptive_rho_interval));
    let mut options = SolverOptions::default();
    options.scaling = count(values.scaling);
    options.rho = values.rho;
    options.rho_is_vec = values.rho_is_vec == 1;
    options.adaptive_rho = match values.adaptive_rho {
        0 => AdaptiveRho::Off,
        1 => AdaptiveRho::Iterations { interval },
        _ => AdaptiveRho::KktError {
            interval,
            fraction: values.adaptive_rho_fraction,
        },
    };
    options.adaptive_rho_tolerance = values.adaptive_rho_tolerance;
    options.sigma = values.sigma;
    options.alpha = values.alpha;
    options.max_iter = count(values.max_iter);
    options.eps_abs = values.eps_abs;
    options.eps_rel = values.eps_rel;
    options.eps_prim_inf = values.eps_prim_inf;
    options.eps_dual_inf = values.eps_dual_inf;
    options.check_termination = NonZeroU32::new(count(values.check_termination));
    options.check_dualgap = values.check_dualgap == 1;
    options.scaled_termination = values.scaled_termination == 1;
    options.warm_starting = values.warm_starting == 1;
    options.polishing = values.polishing == 1;
    options.delta = values.delta;
    options.polish_refine_iter = count(values.polish_refine_iter);
    options.allocate_solution = values.allocate_solution == 1;
    options
}

/// Solve twice, so that a warm start counts too. Debug text keeps every bit of a finite number.
fn answers(case: &Case, settings: Settings) -> Vec<String> {
    let mut solver = match setup(case.problem().unwrap(), settings) {
        Ok(solver) => solver,
        Err(error) => return vec![error.to_string()],
    };
    (0..2)
        .map(|_| {
            let info = solver.solve().map_err(|error| error.to_string());
            format!("{info:?} {:?}", solver.get_solution())
        })
        .collect()
}

#[test]
fn options_give_the_answer_of_the_c_settings_on_every_frozen_case() {
    let corpus = Path::new(env!("CARGO_MANIFEST_DIR")).join("reference/corpus");
    let (mut solved, mut rejected) = (0_usize, 0_usize);
    for entry in fs::read_dir(corpus).unwrap() {
        let path = entry.unwrap().path();
        let case = read_case(&path).unwrap();
        let settings = Settings::new(case.settings.clone());
        let (Ok(settings), Ok(_)) = (settings, case.problem()) else {
            rejected += 1;
            continue;
        };
        let options = typed(&case.settings).settings().unwrap();
        assert_eq!(
            answers(&case, settings),
            answers(&case, options),
            "{}",
            path.display()
        );
        solved += 1;
    }
    println!("{solved} equal cases, {rejected} rejected by the C rules");
    assert!(solved > 300);
}

#[test]
fn defaults_are_the_c_defaults() {
    let values = SettingsValues::from(&SolverOptions::default());
    assert_eq!(values, SettingsValues::default());
}

#[test]
fn each_option_reaches_its_c_setting() {
    // Every value differs from its default and from the others of its type.
    let mut values = SettingsValues::default();
    values.scaling = 3;
    values.rho = 0.2;
    values.rho_is_vec = 0;
    values.adaptive_rho = 3;
    values.adaptive_rho_interval = 7;
    values.adaptive_rho_fraction = 0.3;
    values.adaptive_rho_tolerance = 6.0;
    values.sigma = 1e-5;
    values.alpha = 1.5;
    values.max_iter = 40;
    values.eps_abs = 1e-7;
    values.eps_rel = 1e-8;
    values.eps_prim_inf = 1e-9;
    values.eps_dual_inf = 1e-10;
    values.check_termination = 11;
    values.check_dualgap = 0;
    values.scaled_termination = 1;
    values.warm_starting = 0;
    values.polishing = 1;
    values.delta = 1e-11;
    values.polish_refine_iter = 5;
    values.allocate_solution = 0;
    assert_eq!(SettingsValues::from(&typed(&values)), values);

    // The fraction counts only with the KKT error rule.
    values.adaptive_rho_fraction = SettingsValues::default().adaptive_rho_fraction;
    values.adaptive_rho = 1;
    assert_eq!(SettingsValues::from(&typed(&values)), values);
    values.adaptive_rho = 0;
    values.adaptive_rho_interval = 0;
    values.check_termination = 0;
    assert_eq!(SettingsValues::from(&typed(&values)), values);
}

#[test]
fn values_outside_their_range_are_named() {
    let field = |change: fn(&mut SolverOptions)| {
        let mut options = SolverOptions::default();
        change(&mut options);
        match options.settings() {
            Err(Error::Setting { field, .. }) => field,
            other => {
                assert!(other.is_err(), "accepted");
                "another error"
            }
        }
    };
    assert_eq!(field(|options| options.max_iter = 0), "max_iter");
    assert_eq!(field(|options| options.rho = f64::NAN), "rho");
    let fraction = |options: &mut SolverOptions| {
        options.adaptive_rho = AdaptiveRho::KktError {
            interval: None,
            fraction: 0.0,
        };
    };
    assert_eq!(field(fraction), "adaptive_rho_fraction");
}
