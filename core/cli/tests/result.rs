//! The limits of the completeness check of a result. The texts are invented.

use phsh_cli::result::complete;
use phsh_job::EnergiesV1;

/// 70.125, 70.458 and 70.791 eV.
const PLAN: EnergiesV1 = EnergiesV1 { start: 70.125, step: 0.333, count: 3, vr: -8.0 };
const HEAD: &str = "#en 3 70.125000 70.800000 0.333000\n#bn 2\n#bi 0 0.000000 0.000000 0\n#bi 1 -1.000000 0.500000 1\n";
const DATA: &str = "70.12 1.0e-03 0.000000e+00\n70.46 1.0e-03 2.0e-03\n70.79 1.0e-03 2.0e-03\n";

fn check(text: &str) -> Result<(), String> {
    complete(text.as_bytes(), &PLAN)
}

#[test]
fn energies_are_compared_with_two_decimals() {
    let good = format!("{HEAD}{DATA}");
    assert_eq!(check(&good), Ok(()));
    // both neighbours of 70.125 with two decimals
    assert_eq!(check(&good.replace("70.12 ", "70.13 ")), Ok(()));
    assert!(check(&good.replace("70.12 ", "70.11 ")).unwrap_err().contains("where the plan has"));
    assert!(check(&good.replace("70.79 ", "70.80 ")).is_err());
}

#[test]
fn only_the_energies_of_the_plan() {
    let more = check(&format!("{HEAD}{DATA}71.12 1.0 2.0\n")).unwrap_err();
    assert!(more.contains("above the last energy of the plan, 70.79 eV"), "{more}");
    assert!(!more.contains("half of es") && !more.contains("Set ef"), "advice without proof: {more}");
    let less = check(&format!("{HEAD}{DATA}").replace("70.79 1.0e-03 2.0e-03\n", "")).unwrap_err();
    assert_eq!(less, "2 energies, the plan has 3");
}

#[test]
fn malformed_results() {
    let good = format!("{HEAD}{DATA}");
    for (from, to) in [
        ("2.0e-03\n70.79", "inf\n70.79"),
        ("2.0e-03\n70.79", "1e999\n70.79"),
        ("2.0e-03\n70.79", "-nan\n70.79"),
        ("70.46 ", "nan "),
        ("#bn 2", "#bn 0"),
        ("#bn 2", "#bn 3"),
        ("#bn 2", "#bn 2\n#bn 2"),
        ("#bi 1 ", "#bi 0 "),
        ("-1.000000 0.500000 1", "-1.000000 0.500000"),
        ("70.46", "\n70.46"),
    ] {
        let text = good.replacen(from, to, 1);
        assert_ne!(text, good, "{from}");
        assert!(check(&text).is_err(), "{from} -> {to:?}");
    }
    // two results which were joined
    assert!(check(&format!("{good}{good}")).is_err());
    assert!(complete(b"#bn 2\n\xff\n", &PLAN).is_err());
    assert!(check(good.trim_end()).is_err());
}

#[test]
fn the_line_en_agrees_with_the_plan() {
    let good = format!("{HEAD}{DATA}");
    for (from, to) in [
        ("#en 3 ", "#en 4 "),
        ("70.125000", "70.120000"),
        // an upper limit below the last energy, and one which another step would fit under
        ("70.800000", "70.700000"),
        ("70.800000", "71.200000"),
        ("70.800000", "nan"),
        ("0.333000", "0.334000"),
        (" 0.333000", ""),
        ("#en 3", "#en 3 70.125000 70.800000 0.333000\n#en 3"),
    ] {
        let error = check(&good.replacen(from, to, 1)).expect_err(to);
        assert!(error.contains("#en"), "{to}: {error}");
    }
    let (line, rest) = HEAD.split_once('\n').unwrap();
    assert!(check(&format!("{rest}{DATA}{line}\n")).is_err(), "#en behind the data");
    // a file without the line is judged by its data
    assert_eq!(check(&format!("{rest}{DATA}")), Ok(()));
}

#[test]
fn a_step_which_two_decimals_cannot_show_is_refused() {
    let grid = |step| EnergiesV1 { start: 70.0, step, ..PLAN };
    let rows = |a: &str, b: &str, c: &str| format!("#bn 1\n#bi 0 0 0 0\n{a} 1.0\n{b} 1.0\n{c} 1.0\n");
    // 70.000, 70.004 and 70.008 eV: one row written twice looks like two energies
    for (step, text) in [(0.004, rows("70.00", "70.00", "70.01")), (0.01, rows("70.00", "70.01", "70.02"))] {
        let error = complete(text.as_bytes(), &grid(step)).expect_err("fine grid");
        assert!(error.contains("two decimals"), "{error}");
    }
    assert_eq!(complete(rows("70.00", "70.01", "70.02").as_bytes(), &grid(0.0101)), Ok(()));
    assert!(complete(rows("70.00", "70.00", "70.02").as_bytes(), &grid(0.0101)).is_err());
}
