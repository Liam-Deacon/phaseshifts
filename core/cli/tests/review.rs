//! What an independent review found: one result claimed twice, an incomplete result, a record which
//! harms a file, a plan which was edited, and vectors and numbers which the plan did not bind. A small
//! script stands in for the LEED program. The old result after wrong arguments is in `arguments.rs`.
#![cfg(unix)]

mod common;

use std::process::Output;
use std::time::Duration;

use common::{ok, program, text, Folder, FCC, GOOD, PHSH};
use phsh_cli::cleed::{read_bulk, read_overlayer};
use phsh_cli::plan::{read, write};
use phsh_job::{EnergiesV1, RequestV1, SiteV1};

fn setup(name: &str) -> Folder {
    let folder = Folder::new(name);
    folder.surface(&FCC, 2.133);
    program(&folder, "good", GOOD);
    folder.write("p.par", &FCC.over_at(2.083));
    folder
}

fn command(folder: &Folder, leed: &str, record: Option<&str>) -> std::process::Command {
    let mut command = folder.command(PHSH);
    command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", folder.path(leed));
    if let Some(record) = record {
        command.env("PHSH_RECORD", folder.path(record));
    }
    command
}

const RUN: [&str; 6] = ["-b", "p.bul", "-i", "p.par", "-o", "p.res"];

fn run(folder: &Folder, leed: &str, record: Option<&str>) -> Output {
    command(folder, leed, record).args(RUN).output().unwrap()
}

#[track_caller]
fn code(output: &Output, code: i32, message: &str) {
    let error = text(&output.stderr);
    assert_eq!(output.status.code(), Some(code), "{error}");
    assert!(error.contains(message), "{error}");
}

#[test]
fn one_result_is_claimed_once() {
    let folder = setup("claim");
    std::fs::create_dir(folder.path("p.res.phsh")).unwrap();
    folder.write("p.res", "result of another run");
    // what a stopped run left can be the only copy of its result: keep it, never only delete it
    folder.write("p.res.phsh/result", "staged");
    let out = run(&folder, "good", None);
    for part in ["move the folder", "to another name, do not just delete it"] {
        code(&out, 5, part);
    }
    assert_eq!(folder.read("p.res"), "result of another run");
    assert_eq!(folder.read("p.res.phsh/result"), "staged");
    std::fs::rename(folder.path("p.res.phsh"), folder.path("p.res.phsh.stopped")).unwrap();

    // a failed LEED program: no old result and no folder
    program(&folder, "bad", "exit 7");
    code(&run(&folder, "bad", None), 7, "failed");
    assert!(!folder.path("p.res").exists() && !folder.path("p.res.phsh").exists());

    // the first run waits in its LEED program, a second one for the same result is refused
    program(
        &folder,
        "slow",
        &format!(
            "touch \"$0.on\"; n=0; while [ ! -e \"$0.go\" ] && [ $n -lt 100 ]; do sleep 0.1; n=$((n+1)); done; {GOOD}"
        ),
    );
    let mut first = command(&folder, "slow", None).args(RUN).spawn().unwrap();
    while !folder.path("slow.on").exists() {
        assert!(first.try_wait().unwrap().is_none(), "the first run ended before its LEED program");
        std::thread::sleep(Duration::from_millis(20));
    }
    let second = run(&folder, "good", None);
    folder.write("slow.go", "");
    assert!(first.wait().unwrap().success());
    code(&second, 5, "another run");
    assert!(folder.read("p.res").starts_with("#bn 1"));
    assert!(!folder.path("p.res.phsh").exists(), "the folder is left");
}

#[test]
fn a_result_which_is_not_complete() {
    let folder = setup("complete");
    for (name, change) in [
        ("other text", "echo 'partial result from another calculation' > \"$6\""),
        ("last energy missing", "sed '/^190.00 /d' \"$6\" > t; mv t \"$6\""),
        ("one energy too much", "echo '194.00 1.0e-03' >> \"$6\""),
        ("other energy", "sed 's/^74.00 /74.01 /' \"$6\" > t; mv t \"$6\""),
        ("energies in other order", "sed 's/^74.00 /XX /; s/^78.00 /74.00 /; s/^XX /78.00 /' \"$6\" > t; mv t \"$6\""),
        ("a beam missing", "sed 's/^74.00 .*/74.00/' \"$6\" > t; mv t \"$6\""),
        ("a number too much", "sed 's/^74.00 .*/74.00 1.0 2.0/' \"$6\" > t; mv t \"$6\""),
        ("not finite", "sed 's/^74.00 .*/74.00 nan/' \"$6\" > t; mv t \"$6\""),
        ("half a number", "sed 's/^74.00 .*/74.00 1.0e/' \"$6\" > t; mv t \"$6\""),
        ("cut in the last line", "printf '#x' >> \"$6\""),
        ("no number of beams", "sed '/^#bn/d' \"$6\" > t; mv t \"$6\""),
        ("a beam line missing", "sed '/^#bi/d' \"$6\" > t; mv t \"$6\""),
    ] {
        program(&folder, "leed", &format!("{GOOD}; {change}"));
        folder.write("p.res", "old result");
        let out = run(&folder, "leed", None);
        let error = text(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{name}: {error}");
        assert!(error.contains("not complete"), "{name}: {error}");
        assert!(!folder.path("p.res").exists(), "{name}: a file at -o");
    }
}

#[test]
fn record_must_not_harm_a_file() {
    let folder = setup("alias");
    let plan = folder.read("plan.json");
    std::os::unix::fs::symlink("plan.json", folder.path("soft")).unwrap();
    std::fs::hard_link(folder.path("p.bul"), folder.path("hard")).unwrap();
    for record in ["p.bul", "p.par", "plan.json", "soft", "hard", "./p.res", "p.res.phsh/record"] {
        let out = run(&folder, "good", Some(record));
        code(&out, 2, "PHSH_RECORD");
        assert_eq!((folder.read("p.bul"), folder.read("plan.json")), (FCC.bulk.to_string(), plan.clone()), "{record}");
        assert_eq!(folder.read("p.par"), FCC.over_at(2.083), "{record}");
        assert!(!folder.path("p.res").exists(), "{record}: a file at -o");
        assert!(!folder.path("p.res.phsh").exists(), "{record}: the folder is left");
    }
    // the old result and the record are one file: nothing is touched
    ok(&run(&folder, "good", Some("record")));
    let old = folder.read("record");
    std::fs::hard_link(folder.path("record"), folder.path("p.res.2")).unwrap();
    let out = command(&folder, "good", Some("record")).args(["-b", "p.bul", "-i", "p.par", "-o", "p.res.2"]).output();
    code(&out.unwrap(), 2, "PHSH_RECORD");
    assert_eq!(folder.read("p.res.2"), old);
}

#[test]
fn record_of_our_own_kind() {
    let folder = setup("lines");
    ok(&run(&folder, "good", Some("record")));
    ok(&run(&folder, "good", Some("record")));
    let record = folder.read("record");
    let lines: Vec<&str> = record.lines().collect();
    assert!(record.ends_with('\n') && lines.len() == 2, "{record}");
    for (i, line) in lines.iter().enumerate() {
        assert!(line.starts_with("{\"phsh_record\": 1, "), "{line}");
        assert_eq!(serde_json::from_str::<serde_json::Value>(line).unwrap()["number"], i + 1);
    }
    std::os::unix::fs::symlink("record", folder.path("link")).unwrap();
    std::fs::create_dir(folder.path("directory")).unwrap();
    folder.write("foreign", "my notes\n");
    folder.write("cut", &record[..record.len() - 20]);
    for name in ["link", "directory", "foreign", "cut"] {
        folder.write("p.res", "old result");
        code(&run(&folder, "good", Some(name)), 5, "record");
        assert!(!folder.path("p.res").exists(), "{name}: a file at -o");
    }
    assert_eq!(folder.read("foreign"), "my notes\n");
    assert_eq!(folder.read("cut"), record[..record.len() - 20]);
    assert_eq!(folder.read("record"), record);
    // a record which the LEED program makes unusable: no result
    program(&folder, "spoil", &format!("{GOOD}; echo notes > {}", folder.path("late").display()));
    code(&run(&folder, "spoil", Some("late")), 5, "record");
    assert!(!folder.path("p.res").exists(), "a file at -o");
}

#[test]
fn every_number_of_the_plan() {
    let folder = setup("numbers");
    let plan = folder.read("plan.json");
    let line = |key: &str| {
        let line = plan.lines().find(|l| l.trim_start().starts_with(&format!("\"{key}\""))).unwrap();
        line.to_string()
    };
    let changed = |from: &str, to: String| {
        assert!(plan.contains(from), "{from}");
        plan.replacen(from, &to, 1)
    };
    let number = |key: &str| line(key).split(':').nth(1).unwrap().trim().trim_end_matches(',').to_string();
    let wrap = |key: &str| {
        let value: u64 = number(key).parse().unwrap();
        changed(&line(key), line(key).replace(&value.to_string(), &(value + (1 << 32)).to_string()))
    };
    // the shortest decimal of the next float above the sealed one
    let constant: f64 = number("constant_hartree").parse().unwrap();
    let next = f64::from_bits(constant.to_bits() + 1);
    // in the sealed plan the decimal and the hexadecimal constant are the same bits
    assert_eq!(read(&plan).unwrap().constant.unwrap().to_bits(), constant.to_bits());
    let mut accepted = Vec::new();
    for (name, edited) in [
        ("a zero with a sign", changed("  0.0,", "  -0.0,".into())),
        ("repeats which wrap", wrap("repeats")),
        ("a superstructure which wraps", changed("[\n    [\n      1,", "[\n    [\n      4294967297,".into())),
        ("a decimal constant one bit off", changed(&number("constant_hartree"), format!("{next:?}"))),
        ("a depth with the same repeats", changed("\"depth_A\": 20.0", "\"depth_A\": 21.0".into())),
        ("z which wraps", wrap("z")),
        ("count which wraps", wrap("count")),
        ("l_max which wraps", wrap("l_max")),
        ("another decimal constant", changed(&line("constant_hartree"), "  \"constant_hartree\": 123.0,".into())),
        ("another depth", changed("\"depth_A\": 20.0", "\"depth_A\": 30.0".into())),
        ("a new field", changed("{", "{\n  \"charge\": 1,".into())),
        ("a new field of an atom", changed("\"label\"", "\"charge\": 1, \"label\"".into())),
        ("a field twice", changed("{", "{\n  \"repeats\": 99,".into())),
        ("a fourth vector", changed("\"a\": [", "\"a\": [\n    [1.0, 0.0, 0.0],".into())),
    ] {
        folder.write("plan.json", &edited);
        let out = run(&folder, "good", None);
        if out.status.code() != Some(3) {
            accepted.push(format!("{name}: {:?} {}", out.status.code(), text(&out.stderr)));
        }
    }
    assert!(accepted.is_empty(), "not refused: {accepted:#?}");
    folder.write("plan.json", &plan);
    ok(&run(&folder, "good", None));
}

/// Invented numbers which are hard to print: the file must give back each bit, or `read` refuses it.
#[test]
fn a_plan_comes_back_bit_for_bit() {
    let site = |position| SiteV1 { label: "A".into(), z: u32::MAX, position, radius: 5e-324 };
    let request = RequestV1 {
        a: [[0.1 + 0.2, -0.0, 1e23], [f64::MAX, f64::MIN_POSITIVE, 1.0 / 3.0], [9007199254740993.0, 1e-7, -6.099]],
        superstructure: [[i32::MIN, i32::MAX], [0, -1]],
        repeats: u32::MAX,
        bulk: vec![site([-0.0, 2.225073858507201e-308, -1e-300])],
        overlayer: vec![],
        energies: EnergiesV1 { start: 70.0, step: 0.1, count: u32::MAX, vr: -8.0 },
        l_max: u32::MAX,
        constant: Some(-0.7000000000000001),
    };
    let plan = write(&request, 20.000000000000004);
    let back = read(&plan).unwrap_or_else(|e| panic!("{}", e.message));
    // the text of a float shows each bit, also the sign of zero
    assert_eq!(format!("{back:?}"), format!("{request:?}"));
    // not as seal wrote it, also where no number changes
    assert_eq!(read(&plan.replace('\n', "\r\n")).unwrap_err().code, 3);
}

/// a1 = (4, 0), a2 = (-2, 3.5): an oblique cell. b1 = (2 + d) a1 + e a2.
fn oblique(d: f64, e: f64) -> String {
    let b1 = [(2.0 + d) * 4.0 - e * 2.0, e * 3.5];
    format!("a1: 4 0\na2: -2 3.5\na3: 0 0 -3\nb1: {} {}\nb2: 2 3.5\npb: A 0 0 0\nei: 50\nef: 90\nlm: 4\n", b1[0], b1[1])
}

#[test]
fn superstructure_vectors() {
    // the coefficients of a1 and a2 are whole to 0.001, as CLEED takes it
    for (d, e) in [(0.0009, 0.0), (-0.0009, 0.0), (0.0, 0.0009), (0.0, -0.0009)] {
        let bulk = read_bulk(oblique(d, e)).unwrap_or_else(|x| panic!("{d} {e}: {}", x.message));
        assert_eq!(bulk.superstructure, [[2, 0], [1, 1]]);
    }
    for (d, e) in [(0.0011, 0.0), (-0.0011, 0.0), (0.0, 0.0011), (0.0, -0.0011)] {
        assert_eq!(read_bulk(oblique(d, e)).unwrap_err().code, 3, "{d} {e}");
    }
    // a trial must have the vectors of the plan, bit for bit
    let folder = setup("vectors");
    let with = |b1: &str| FCC.bulk.replace("m1: 1. 0.\n", &format!("m1: 1. 0.\nb1: {b1}\nb2: 1.2450 2.1564\n"));
    folder.write("p.bul", &with("1.2450 -2.1564"));
    ok(&folder.phsh(&["seal", "--atoms", "atoms.json", "-b", "p.bul", "-i", "p.inp", "-o", "plan.json"]));
    ok(&run(&folder, "good", None));
    folder.write("p.bul", &with("1.24590 -2.1564"));
    code(&run(&folder, "good", None), 3, "other input than the plan: b1, b2");
    folder.write("p.bul", FCC.bulk);
    code(&run(&folder, "good", None), 3, "other input than the plan: b1, b2");
}

#[test]
fn malformed_numbers() {
    let base = "a1: 1 0\na2: 0 1\na3: 0 0 -2\npb: A 0 0 0\nei: 50\nef: 90\nlm: 4\n";
    for line in ["a1: 1 0", "a1: 1 0 # z", "a1: 1 0 ! z", "a2: 0 1 ;z", "a2: 0 1 0. and text"] {
        read_bulk(format!("{base}{line}\n")).unwrap_or_else(|x| panic!("{line}: {}", x.message));
    }
    for line in ["vr: -8.0 eV", "vr: -8 # 5", "vr: -8 !5", "vr: -8 eV ;5"] {
        read_bulk(format!("{base}{line}\n")).unwrap_or_else(|x| panic!("{line}: {}", x.message));
    }
    for line in [
        "a1: 2.87 0 1.d-4",
        "a2: 0 1 x",
        "a1: 1 0 inf",
        "a1: 1 0 0,1",
        "vr: -8 -99",
        "vr: -8 eV 5",
        "vr: -8 1.d-4",
        "vr: -8 .5",
        "vr: -8 inf",
        "ei: 1.d2",
        "ef:",
    ] {
        let error = read_bulk(format!("{base}{line}\n")).unwrap_err();
        assert_eq!(error.code, 2, "{line}: {}", error.message);
        let found = error.message.contains("bulk file, line 8") && error.message.contains(line);
        assert!(found, "{line}: {}", error.message);
    }
    let error = read_overlayer("# c\npo: A 0 0 1.d0\n").unwrap_err();
    assert!(error.message.contains("overlayer file, line 2") && error.message.contains("1.d0"), "{}", error.message);
}
