//! What one evaluation does when something goes wrong: the exit code, no file at `-o` and no folder
//! left. A small script stands in for the LEED program.
#![cfg(unix)]

mod common;

use std::os::unix::fs::PermissionsExt;
use std::process::Output;

use common::{ok, seen, text, Folder, FCC, GOOD, PHSH};

fn program(folder: &Folder, name: &str, body: &str) {
    let path = folder.write(name, &format!("#!/bin/sh\n{body}\n"));
    std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o755)).unwrap();
}

fn setup(name: &str) -> Folder {
    let folder = Folder::new(name);
    folder.surface(&FCC, 2.133);
    program(&folder, "good", GOOD);
    folder.write("p.par", &FCC.over_at(2.083));
    folder
}

/// One evaluation with an old result at `-o`.
fn run(folder: &Folder, leed: &str, args: &[&str]) -> Output {
    folder.write("p.res", "old result");
    let mut command = folder.command(PHSH);
    command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", folder.path(leed));
    command.args(["-b", "p.bul", "-i", "p.par", "-o", "p.res"]).args(args).output().unwrap()
}

#[track_caller]
fn fails(folder: &Folder, out: Output, code: i32, message: &str) {
    let error = text(&out.stderr);
    assert_eq!(out.status.code(), Some(code), "{error}");
    assert!(error.contains(message), "{error}");
    assert!(!folder.path("p.res").exists(), "a file at -o");
    assert_eq!(folder.names().iter().filter(|n| n.ends_with(".phsh")).count(), 0, "a folder is left");
}

#[test]
fn success() {
    let folder = setup("success");
    ok(&run(&folder, "good", &[]));
    let result = seen(&folder.read("p.res"));
    // only the names are changed, positions as printed
    let over = FCC.over_at(2.083).replace("Cu_TOP", "O0");
    let bulk = FCC.names[..3].iter().fold(FCC.bulk.to_string(), |t, (from, to)| t.replace(from, to));
    assert!(result.starts_with(&format!("{over}{bulk}")), "{result}");
    assert!(result.contains("B0.phs\nB1.phs\nB2.phs\nO0.phs\nbulk\nresult\nsurface\n"), "{result}");
    ok(&folder.phsh(&["run", "plan.json", "-o", "run", "-i", "p.par"]));
    assert!(result.ends_with(&folder.read("run/O0.phs")));
    assert_eq!(folder.names().iter().filter(|n| n.ends_with(".phsh")).count(), 0);
    // csearch may write another angle of incidence into its copy, and "cleed" may stand first
    folder.write("p.bsr", &FCC.bulk.replace("it: 0.", "it: 0.000000"));
    let mut command = folder.command(PHSH);
    command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", "./good");
    let out = command.args(["cleed", "-o", "p.res", "-i", "p.par", "-b", "p.bsr", "--backend", "core"]).output();
    ok(&out.unwrap());
}

#[test]
fn leed_program() {
    let folder = setup("leed");
    program(&folder, "six", "echo half > \"$6\"; exit 6");
    fails(&folder, run(&folder, "six", &[]), 4, "the LEED program failed (exit status: 6)");
    program(&folder, "seven", "echo half > \"$6\"; echo from-the-program >&2; exit 7");
    fails(&folder, run(&folder, "seven", &[]), 7, "from-the-program");
    program(&folder, "nothing", "exit 0");
    fails(&folder, run(&folder, "nothing", &[]), 1, "no result");
    program(&folder, "empty", ": > \"$6\"");
    fails(&folder, run(&folder, "empty", &[]), 1, "no result");
    program(&folder, "killed", "kill -9 $$");
    fails(&folder, run(&folder, "killed", &[]), 4, "failed");
    fails(&folder, run(&folder, "not-there", &[]), 127, "cannot start");
    folder.write("not-executable", "");
    fails(&folder, run(&folder, "not-executable", &[]), 126, "cannot start");
}

#[test]
fn full_disk() {
    let folder = setup("full");
    folder.write("p.res", "old result");
    // no file may grow: every write fails as on a full disk
    let mut command = folder.command("/bin/sh");
    command.args(["-c", "trap '' XFSZ; ulimit -f 0; exec \"$0\" -b p.bul -i p.par -o p.res", PHSH]);
    command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", folder.path("good"));
    fails(&folder, command.output().unwrap(), 5, "cannot write");
}

#[test]
fn not_the_plan() {
    let folder = setup("plan");
    let plan = folder.read("plan.json");
    let line = plan.lines().find(|l| l.contains("\"constant_hex\"")).unwrap();
    let hex = line.split('"').nth(3).unwrap();
    let other = format!("{:016x}", u64::from_str_radix(hex, 16).unwrap() ^ 1);
    folder.write("plan.json", &plan.replace(hex, &other));
    fails(&folder, run(&folder, "good", &[]), 3, "changed after phsh seal");
    // also in a plan with a new hash the job refuses the constant
    let mut sealed = phsh_cli::plan::read(&plan).unwrap();
    sealed.constant = sealed.constant.map(|c| f64::from_bits(c.to_bits() ^ 1));
    folder.write("plan.json", &phsh_cli::plan::write(&sealed, 20.0));
    fails(&folder, run(&folder, "good", &[]), 3, "constant");
    folder.write("plan.json", &plan);
    ok(&run(&folder, "good", &[]));

    for (from, to, field) in [
        ("vr: -8.00", "vr: -8.01", "vr"),
        ("lm: 8", "lm: 9", "lm"),
        ("es: 4.", "es: 5.", "es"),
        ("-6.0990", "-6.1000", "a3"),
        ("-2.0330", "-2.0340", "pb atom B1"),
    ] {
        folder.write("p.bul", &FCC.bulk.replace(from, to));
        fails(&folder, run(&folder, "good", &[]), 3, &format!("other input than the plan: {field}"));
    }
    folder.write("p.bul", FCC.bulk);
    folder.write("p.par", &FCC.over_at(2.083).replace("Cu_TOP", "Cu_OTHER"));
    fails(&folder, run(&folder, "good", &[]), 3, "name of po atom O0");
    folder.write("p.bul", &FCC.bulk.replace("vr: -8.00", "vr: rundgren -12 -0.09 -84 16"));
    fails(&folder, run(&folder, "good", &[]), 3, "rundgren");
}

#[test]
fn structure() {
    let folder = setup("overlap");
    folder.write("p.par", &FCC.over_at(0.9));
    let out = run(&folder, "good", &[]);
    let error = text(&out.stderr);
    // one line with a fixed form for a program
    assert!(error.starts_with("phsh: forbidden: overlap O0 B") && error.lines().count() == 1, "{error}");
    fails(&folder, out, 6, "forbidden");
    // seal refuses a start structure which overlaps
    let out = folder.phsh(&["seal", "--atoms", "atoms.json", "-b", "p.bul", "-i", "p.par", "-o", "new.json"]);
    assert_eq!(out.status.code(), Some(6));
    assert!(!folder.path("new.json").exists());
}

#[test]
fn not_supported() {
    let folder = setup("options");
    for (args, message) in [
        (vec!["-a", "cluster.i"], "phsh.py"),
        (vec!["--backend", "eeasisss"], "phsh.py"),
        (vec!["--atoms", "atoms.json"], "phsh.py"),
        (vec!["more"], "phsh.py"),
    ] {
        // wrong arguments: nothing shows that the file at -o is ours, it stays and is not current
        let out = run(&folder, "good", &args);
        let error = text(&out.stderr);
        assert_eq!(out.status.code(), Some(3), "{error}");
        assert!(error.contains(message) && error.contains("NOT CURRENT"), "{error}");
        assert_eq!(folder.read("p.res"), "old result", "{args:?}");
    }
    folder.write("p.bul", "cluster input of phsh.py\n");
    fails(&folder, run(&folder, "good", &[]), 3, "not supported");
    let out = folder.phsh(&["fetch-eeasisss"]);
    assert_eq!(out.status.code(), Some(3));
    assert!(text(&out.stderr).contains("phsh.py"));
    folder.write("atoms.json", &FCC.atoms.replace("\"radius_A\":1.17", "\"radius_A\":1.17,\"charge\":1"));
    folder.write("p.bul", FCC.bulk);
    let out = folder.phsh(&["seal", "--atoms", "atoms.json", "-b", "p.bul", "-i", "p.inp", "-o", "new.json"]);
    assert_eq!(out.status.code(), Some(3));
    assert!(text(&out.stderr).contains("charges are not supported"), "{}", text(&out.stderr));
}

#[test]
fn command_line_and_environment() {
    let folder = setup("environment");
    // an input as -o stays as it is
    let mut command = folder.command(PHSH);
    command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", folder.path("good"));
    let out = command.args(["-b", "p.bul", "-i", "p.par", "-o", "./p.par"]).output().unwrap();
    assert_eq!(out.status.code(), Some(2));
    assert_eq!(folder.read("p.par"), FCC.over_at(2.083));
    for (variables, code) in [(["PHASESHIFTS_LEED"], 2), (["PHSH_PLAN"], 127)] {
        folder.write("p.res", "old result");
        let mut command = folder.command(PHSH);
        for name in variables {
            command.env(name, folder.path(if name == "PHSH_PLAN" { "plan.json" } else { "good" }));
        }
        let out = command.args(["-b", "p.bul", "-i", "p.par", "-o", "p.res"]).output().unwrap();
        fails(&folder, out, code, "not set");
    }
    std::fs::remove_file(folder.path("p.par")).unwrap();
    fails(&folder, run(&folder, "good", &[]), 2, "cannot read");
    assert_eq!(folder.phsh(&[]).status.code(), Some(2));
    for args in [["-b", "p.bul"], ["-i", "cluster.i"]] {
        let out = folder.phsh(&args);
        assert_eq!(out.status.code(), Some(3));
        assert!(text(&out.stderr).contains("phsh.py"));
    }
}

#[test]
fn record_and_two_at_the_same_time() {
    let folder = setup("record");
    // each program waits until the other one has started
    program(&folder, "meet", &format!("touch \"$0.$$\"; n=0; while [ $(ls \"$0\".* | wc -l) -lt 2 ] && [ $n -lt 600 ]; do sleep 0.1; n=$((n+1)); done; {GOOD}"));
    folder.write("q.par", &FCC.over_at(2.033));
    let start = |input: &str, output: &str| {
        let mut command = folder.command(PHSH);
        command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", folder.path("meet"));
        command.env("PHSH_RECORD", folder.path("record.jsonl"));
        command.args(["-b", "p.bul", "-i", input, "-o", output]).spawn().unwrap()
    };
    let (mut first, mut second) = (start("p.par", "p.res"), start("q.par", "q.res"));
    assert!(first.wait().unwrap().success() && second.wait().unwrap().success());
    assert!(folder.read("p.res").contains(" 2.0830 "));
    assert!(folder.read("q.res").contains(" 2.0330 "));
    assert_eq!(folder.names().iter().filter(|n| n.ends_with(".phsh")).count(), 0);

    let record = folder.read("record.jsonl");
    let lines: Vec<serde_json::Value> = record.lines().map(|l| serde_json::from_str(l).unwrap()).collect();
    assert_eq!(lines.len(), 2);
    for line in &lines {
        let height = line["positions"][0][2].as_f64().unwrap();
        let result = if height == 2.083 { "p.res" } else { "q.res" };
        assert_eq!(line["result_sha256"], phsh_cli::sha256(folder.read(result).as_bytes()));
        let table = seen(&folder.read(result));
        let table = &table[table.find("Hartree").map(|i| table[..i].rfind('\n').unwrap() + 1).unwrap()..];
        assert_eq!(line["tables_sha256"]["O0"], phsh_cli::sha256(table.as_bytes()));
        // the start of the plan is 0.05 or 0.1 A higher than the trial
        let change = &line["largest_change"];
        let rad = change["rad"].as_f64().unwrap();
        assert!(rad > 1e-4 && rad < 0.1, "{change}");
        assert_eq!(change["atom"], "O0");
        let energy = change["energy_eV"].as_f64().unwrap();
        assert!((65.9..194.1).contains(&energy), "{change}");
        assert!(line["number"].as_u64().is_some() && line["seconds"].as_f64().unwrap() > 0.0);
        assert_eq!(line["request_sha256"].as_str().unwrap().len(), 64);
        assert_eq!(line["response_sha256"].as_str().unwrap().len(), 64);
    }
    // a record which cannot be written is an error, and then there is no result
    let mut command = folder.command(PHSH);
    command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", folder.path("good"));
    command.env("PHSH_RECORD", folder.path("no/such/record"));
    let out = command.args(["-b", "p.bul", "-i", "p.par", "-o", "p.res"]).output().unwrap();
    fails(&folder, out, 5, "cannot write");
}
