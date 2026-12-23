// SPDX-License-Identifier: Apache-2.0
//! Check settings, matrices, and case-reader errors.
#![expect(clippy::unwrap_used, reason = "Tests parse known-valid case text")]
#![expect(
    clippy::indexing_slicing,
    reason = "Tests read known fields from parsed cases"
)]
use osqp::{Call, Case, CscMatrix, Error, Problem, Settings, SettingsValues, Triangle, read_case};

const CASE: &str =
    "OSQP_REFERENCE_V1\n2 1\nP 2\n0 0 1\n1 1 1\nq\n1 0\nA 1\n0 0 1\nl\n0\nu\n1\nsettings 0\n";

#[test]
fn every_settings_range_returns_its_field_error() {
    macro_rules! rejected {
        ($field:ident, $($value:expr),+ $(,)?) => { $(
            let mut values = SettingsValues::default();
            values.$field = $value;
            let error = Settings::new(values).unwrap_err();
            assert!(matches!(error, Error::Setting { field, .. } if field == stringify!($field)), "{error}");
            assert!(error.to_string().contains("Solver settings validation."));
        )+ };
    }
    rejected!(linsys_solver, 0, 2, -1, i64::MAX);
    rejected!(allocate_solution, -1, 2);
    rejected!(verbose, -1, 2);
    rejected!(profiler_level, -1, 3);
    rejected!(warm_starting, -1, 2);
    rejected!(scaling, -1);
    rejected!(polishing, -1, 2);
    rejected!(rho, 0.0, -1.0, f64::NAN, f64::INFINITY);
    rejected!(rho_is_vec, -1, 2);
    rejected!(sigma, 0.0, -1.0, f64::NAN);
    rejected!(alpha, 0.0, -1.0, 2.0, 3.0, f64::NAN);
    rejected!(cg_max_iter, 0, -1);
    rejected!(cg_tol_reduction, 0, -1);
    rejected!(cg_tol_fraction, 0.0, -1.0, 1.0, 2.0, f64::NAN);
    rejected!(adaptive_rho, -1, 2, 4);
    rejected!(adaptive_rho_interval, -1);
    rejected!(adaptive_rho_fraction, 0.0, -1.0, f64::NAN);
    rejected!(adaptive_rho_tolerance, 0.0, 0.999, f64::NAN);
    rejected!(max_iter, 0, -1);
    rejected!(eps_abs, -1.0, f64::NAN);
    rejected!(eps_rel, -1.0, f64::NAN);
    rejected!(eps_prim_inf, 0.0, -1.0, f64::NAN);
    rejected!(eps_dual_inf, 0.0, -1.0, f64::NAN);
    rejected!(scaled_termination, -1, 2);
    rejected!(check_termination, -1);
    rejected!(check_dualgap, -1, 2);
    rejected!(time_limit, 0.0, -1.0, f64::NAN);
    rejected!(delta, 0.0, -1.0, f64::NAN);
    rejected!(polish_refine_iter, -1);
    let mut values = SettingsValues::default();
    values.eps_abs = 0.0;
    values.eps_rel = 0.0;
    assert!(matches!(
        Settings::new(values),
        Err(Error::Setting {
            field: "eps_rel",
            reason: "at least one of eps_abs and eps_rel must be positive"
        })
    ));
}

#[test]
fn settings_accept_source_boundaries_and_keep_all_defaults() {
    let defaults = SettingsValues::default();
    assert_eq!(Settings::default().values(), &defaults);
    assert_eq!(Settings::new(defaults.clone()).unwrap().values(), &defaults);
    let mut values = defaults;
    values.device = -1;
    values.cg_precond = -1;
    values.allocate_solution = 0;
    values.verbose = 0;
    values.profiler_level = 2;
    values.warm_starting = 0;
    values.scaling = 0;
    values.polishing = 1;
    values.rho_is_vec = 0;
    values.rho = f64::from_bits(1);
    values.sigma = f64::MAX;
    values.cg_max_iter = 1;
    values.cg_tol_reduction = 1;
    values.adaptive_rho = 3;
    values.adaptive_rho_interval = 0;
    values.adaptive_rho_fraction = f64::MIN_POSITIVE;
    values.adaptive_rho_tolerance = 1.0;
    values.max_iter = 1;
    values.eps_abs = -0.0;
    values.scaled_termination = 1;
    values.check_termination = 0;
    values.check_dualgap = 0;
    values.polish_refine_iter = 0;
    assert!(Settings::new(values.clone()).is_ok());
    values.eps_abs = 1e-3;
    values.eps_rel = 0.0;
    values.adaptive_rho = 0;
    assert!(Settings::new(values).is_ok());
}

#[test]
fn parser_returns_typed_errors_and_keeps_rejected_setup_inputs() {
    let missing = std::env::temp_dir().join(format!("osqp-missing-case-{}", std::process::id()));
    assert!(matches!(read_case(missing), Err(Error::Io(_))));
    for text in [
        CASE.replace("\nq\n", "\nbad\n"),
        CASE.replace("settings 0", "settings 1\nunknown 0"),
        CASE.replace("settings 0", "settings 1\nmax_iter 1.5"),
        CASE.replace("2 1", "0 1"),
        format!("{CASE}extra"),
        CASE.replace("0 0 1", "0 0 NaN"),
    ] {
        let error = text.parse::<Case>().unwrap_err();
        assert_ne!(error.to_string(), "");
    }
    let row = CASE.replacen("0 0 1", "2 0 1", 1);
    assert!(matches!(row.parse::<Case>(), Err(Error::IndexRange)));
    let order = CASE.replacen("0 0 1\n1 1 1", "1 1 1\n0 0 1", 1);
    assert!(matches!(order.parse::<Case>(), Err(Error::EntryOrder)));
    let lower = CASE.replacen("0 0 1", "1 0 1", 1);
    assert!(matches!(lower.parse::<Case>(), Err(Error::LowerTriangle)));
    let bounds = CASE.replace("l\n0", "l\n2").parse::<Case>().unwrap();
    let error = bounds.problem().unwrap_err();
    assert!(matches!(error, Error::Bounds { index: 0, .. }));
    assert!(
        error.to_string().contains(
            "Problem data validation. Lower bound at index 0 is greater than upper bound"
        )
    );
    let settings = CASE
        .replace("settings 0", "settings 1\nrho -1")
        .parse::<Case>()
        .unwrap();
    assert!(matches!(
        Settings::new(settings.settings),
        Err(Error::Setting { field: "rho", .. })
    ));
}

#[test]
fn parser_checks_call_lines_targets_and_patterns() {
    let text = format!(
        "{CASE}calls 6\nwarm_start xy 1 2 3\nupdate_data_vec q 3 4\nupdate_data_mat P 2 0 0 2 1 1 2\nupdate_settings 2 rho -1 max_iter 0\nupdate_rho -1\ncold_start\n"
    );
    let parsed: Case = text.parse().unwrap();
    let calls = parsed.calls.unwrap();
    assert_eq!(calls.len(), 6);
    assert!(
        matches!(&calls[0], Call::WarmStart { x: Some(x), y: Some(y) } if x == &[1.0, 2.0] && y == &[3.0])
    );
    assert!(matches!(&calls[4], Call::UpdateRho(rho) if rho.to_bits() == (-1.0_f64).to_bits()));
    for bad in [
        "cold_start extra",
        "update_rho",
        "warm_start z",
        "warm_start x 1",
        "update_data_vec z 0",
        "update_data_mat P 0",
        "update_data_mat P 2 0 0 1 0 1 1",
        "update_settings 1 bogus 0",
        "update_settings 1 max_iter 1.5",
        "bogus",
        "update_rho Infinity",
    ] {
        assert!(
            format!("{CASE}calls 1\n{bad}\n").parse::<Case>().is_err(),
            "{bad}"
        );
    }
    assert!(
        format!("{CASE}calls 2\ncold_start\n")
            .parse::<Case>()
            .is_err()
    );
    assert!(
        format!("{CASE}calls 1\ncold_start\nextra\n")
            .parse::<Case>()
            .is_err()
    );
    assert_eq!(
        format!("{CASE}calls 0\n").parse::<Case>().unwrap().calls,
        Some(vec![])
    );
}

#[test]
fn problem_rejects_shapes_nonfinite_vectors_and_lower_triangle() {
    let case: Case = CASE.parse().unwrap();
    assert!(matches!(
        Problem::new(
            case.p.clone(),
            vec![],
            case.a.clone(),
            case.l.clone(),
            case.u.clone()
        ),
        Err(Error::Shape { .. })
    ));
    for (q, l, u) in [
        (vec![f64::NAN, 0.0], vec![0.0], vec![1.0]),
        (vec![0.0; 2], vec![f64::NEG_INFINITY], vec![1.0]),
        (vec![0.0; 2], vec![0.0], vec![f64::INFINITY]),
    ] {
        assert!(matches!(
            Problem::new(case.p.clone(), q, case.a.clone(), l, u),
            Err(Error::NonFinite { .. })
        ));
    }
    let p = CscMatrix::from_triplets(2, 2, &[(1, 0, 1.0)], Triangle::Full).unwrap();
    assert!(matches!(
        Problem::new(p, case.q, case.a, case.l, case.u),
        Err(Error::LowerTriangle)
    ));
}

#[test]
fn parsing_is_bit_identical_across_threads() {
    let input = CASE.replace("q\n1 0", "q\n-0 4.9406564584124654e-324");
    let expected: Case = input.parse().unwrap();
    let bits: Vec<_> = expected.q.iter().map(|v| v.to_bits()).collect();
    assert_eq!(bits, vec![(-0.0_f64).to_bits(), 1]);
    std::thread::scope(|scope| {
        let workers: Vec<_> = (0..2)
            .map(|_| {
                scope.spawn(|| {
                    let case: Case = input.parse().unwrap();
                    let triplets = case.p.to_triplets();
                    let p = CscMatrix::from_triplets(2, 2, &triplets, Triangle::Upper).unwrap();
                    assert_eq!(
                        p.values().iter().map(|v| v.to_bits()).collect::<Vec<_>>(),
                        expected
                            .p
                            .values()
                            .iter()
                            .map(|v| v.to_bits())
                            .collect::<Vec<_>>()
                    );
                    case.q.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
                })
            })
            .collect();
        for worker in workers {
            assert_eq!(worker.join().unwrap(), bits);
        }
    });
}

#[test]
fn each_column_pointer_rule_rejects_alone() {
    for (rule, cols, col_ptr) in [
        ("length", 2, vec![0, 1]),
        ("first", 1, vec![1, 1]),
        ("last", 1, vec![0, 0]),
        ("order", 2, vec![0, 2, 1]),
    ] {
        let result = CscMatrix::new(1, cols, col_ptr, vec![0], vec![1.0], Triangle::Full);
        assert!(matches!(result, Err(Error::ColumnPointers)), "{rule}");
    }
}
