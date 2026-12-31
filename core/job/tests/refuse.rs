//! One small request for each refusal. The free atoms of the elements 1 to 103 are always made, so no
//! request gives the stage `atom`.
mod common;

use common::*;
use phsh_job::*;

/// One bulk atom and one atom on it, sealed by hand: the input is checked before the constant.
fn good() -> RequestV1 {
    let a = [[2.5, 0.0, 0.0], [0.0, 2.5, 0.0], [0.0, 0.0, -2.5]];
    let mut r = request(a, vec![site("B", 13, [0.0; 3], 1.1)], vec![site("O", 8, [0.0, 0.0, 2.2], 0.8)]);
    r.constant = Some(-0.5);
    r
}

fn run(r: &RequestV1) -> FailureV1 {
    match seal(&RequestV1 { constant: None, ..r.clone() }) {
        Err(failure) => failure,
        Ok(sealed) => prepare(&sealed).and_then(|job| job.evaluate(&positions(r))).unwrap_err(),
    }
}

fn expect(failure: FailureV1, code: &str, stage: &str, ids: &[&str]) {
    assert_eq!((failure.code, failure.stage), (code, stage), "{failure:?}");
    assert_eq!(failure.ids, ids, "{failure:?}");
    assert_eq!(failure.forbidden(), (code, stage) == ("overlap", "slab"), "{failure:?}");
}

#[test]
fn input() {
    type Change = fn(&mut RequestV1);
    let cases: [(&str, &[&str], Change); 33] = [
        ("position", &[], |r| r.a[2][0] = 1e12),
        ("cell", &[], |r| r.a[0][0] = 1e-200),
        ("cell", &[], |r| r.a[2][2] = -1e-300),
        ("not_finite", &[], |r| r.a[0][0] = f64::NAN),
        ("not_finite", &[], |r| r.energies.vr = f64::INFINITY),
        ("not_finite", &[], |r| r.constant = Some(f64::NAN)),
        ("not_finite", &["O0"], |r| r.overlayer[0].radius = f64::NAN),
        ("cell", &[], |r| r.a[0][2] = 0.1),
        ("cell", &[], |r| r.a[1] = [5.0, 0.0, 0.0]),
        ("cell", &[], |r| r.a[2][2] = 0.0),
        ("superstructure", &[], |r| r.superstructure = [[2, 4], [1, 2]]),
        ("count", &[], |r| r.bulk.clear()),
        ("count", &[], |r| r.overlayer.clear()),
        ("count", &[], |r| r.repeats = 0),
        ("count", &[], |r| r.repeats = 600),
        ("count", &[], |r| r.superstructure = [[i32::MIN, i32::MAX], [i32::MIN, i32::MIN]]),
        ("label", &["B0"], |r| r.bulk[0].label = "a b".into()),
        ("label", &["O0"], |r| r.overlayer[0].label = "x".repeat(25)),
        ("element", &["O0"], |r| r.overlayer[0].z = 104),
        ("radius", &["B0"], |r| r.bulk[0].radius = 0.0),
        ("radius", &["O0"], |r| r.overlayer[0].radius = 5.001),
        ("position", &["O0"], |r| r.overlayer[0].position[2] = 100.001),
        ("energies", &[], |r| r.energies.step = 0.0),
        ("energies", &[], |r| r.energies.start = -1.0),
        ("energies", &[], |r| r.energies.count = 1),
        ("energies", &[], |r| r.energies.count = 1001),
        ("energies", &[], |r| r.energies.vr = 30.0),
        ("l_max", &[], |r| r.l_max = 0),
        ("l_max", &[], |r| r.l_max = 101),
        ("not_sealed", &[], |r| r.constant = None),
        ("constant", &[], |_| ()),
        // the first one in the order of the table, not the first row
        ("label", &["O0"], |r| (r.bulk[0].radius, r.overlayer[0].label) = (0.0, String::new())),
        ("cell", &[], |r| (r.a[2][2], r.l_max) = (1.0, 0)),
    ];
    for (code, ids, change) in cases {
        let mut r = good();
        change(&mut r);
        expect(prepare(&r).unwrap_err(), code, "input", ids);
    }
}

#[test]
fn trial() {
    let job = prepare(&seal(&RequestV1 { constant: None, ..good() }).unwrap()).unwrap();
    type Case = (&'static str, &'static str, &'static [&'static str], &'static [[f64; 3]]);
    let cases: [Case; 5] = [
        ("not_finite", "input", &["O0"], &[[0.0, f64::NAN, 2.2]]),
        ("count", "input", &[], &[[0.0, 0.0, 2.2], [0.0, 0.0, 4.0]]),
        ("position", "input", &["O0"], &[[101.0, 0.0, 2.2]]),
        ("overlap", "slab", &["O0", "B0"], &[[0.0, 0.0, 1.5]]),
        // the same place as a bulk atom
        ("overlap", "slab", &["O0", "B0"], &[[0.0, 0.0, 0.0]]),
    ];
    for (code, stage, ids, trial) in cases {
        expect(job.evaluate(trial).unwrap_err(), code, stage, ids);
    }
    assert!(job.evaluate(&[[0.0, 0.0, 2.2]]).is_ok(), "a refusal keeps nothing");
}

#[test]
fn bulk_and_phases() {
    let mut r = good();
    r.bulk[0].radius = 1.3;
    expect(run(&r), "overlap", "bulk", &["B0"]);
    let mut r = good();
    r.bulk[0].radius = 1e-7;
    let failure = run(&r);
    assert!(failure.core.is_some());
    expect(failure, "core", "bulk", &["B0"]);
    let mut r = good();
    r.energies.start = 1e13;
    expect(run(&r), "core", "phase", &["B0"]);
    let mut r = good();
    (r.bulk[0].z, r.overlayer[0].z) = (82, 82);
    (r.overlayer[0].radius, r.overlayer[0].position[2]) = (1.1, 2.4);
    (r.energies.start, r.energies.step) = (20.0, 2.0);
    expect(run(&r), "coherence", "phase", &["B0"]);
    let mut r = good();
    (r.energies.start, r.energies.step) = (310.0, 300.0);
    expect(run(&r), "step", "phase", &["B0"]);
}
