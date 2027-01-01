//! Warnings of the core in `phsh`: in words once for `seal` and `run`, as numbers in the record for each trial,
//! and code 4 if the slab is not like the bulk. A small script stands in for the LEED program.
#![cfg(unix)]

mod common;

use std::process::Output;

use common::{ok, program, text, Folder, Surface, FCC, GOOD, PHSH};
use serde_json::{json, Value};

/// An invented crystal with small spheres. The core warns of empty space in the bulk, and in the slab only
/// if the last atom is far above it.
const OPEN: Surface = Surface {
    bulk: "a1: 3.5356 0. 0.\na2: 0. 3.5356 0.\na3: 0. 0. -5.\nvr: -8.00\nvi: 4.00\n\
           pb: Li_BULK 0. 0. 0. dr1 0.05\npb: Li_BULK 1.7678 1.7678 -2.5 dr1 0.05\n\
           ei: 70.\nef: 190.1\nes: 4.\nit: 0.\nip: 0.\nep: 1.e-2\nlm: 2\n",
    over: "a1: 3.5356 0. 0.\na2: 0. 3.5356 0.\npo: Li_TOP 1.7678 1.7678 HEIGHT dr1 0.05\nzr: 1.20 9.00\nsz: 1\n",
    atoms: r#"{"v":1,"atoms":{"Li_BULK":{"element":"Li","radius_A":0.2},"Li_TOP":{"element":"Li","radius_A":0.2}}}"#,
    height: 2.5,
    names: &[],
    beams: &[],
};

const EMPTY: &str = "there is much empty space";

/// The lines of standard error, each cut before the words of the core.
fn warnings(output: &Output) -> Vec<String> {
    let error = text(&output.stderr);
    error.lines().map(|l| l.split(EMPTY).next().unwrap_or("").to_string()).collect()
}

fn evaluate(folder: &Folder) -> Output {
    folder.write("p.res", "old result");
    let mut command = folder.command(PHSH);
    command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", folder.path("good"));
    command.env("PHSH_RECORD", folder.path("record"));
    command.args(["-b", "p.bul", "-i", "p.par", "-o", "p.res"]).output().unwrap()
}

#[test]
fn words_once_and_numbers_for_each_trial() {
    let folder = Folder::new("warnings");
    folder.write("p.bul", OPEN.bulk);
    folder.write("atoms.json", OPEN.atoms);
    folder.write("p.inp", &OPEN.over_at(2.5));
    program(&folder, "good", GOOD);
    let seal = folder.phsh(&["seal", "--atoms", "atoms.json", "-b", "p.bul", "-i", "p.inp", "-o", "plan.json"]);
    ok(&seal);
    assert_eq!(warnings(&seal), ["phsh: warning: bulk: "]);
    for height in [2.6, 9.0] {
        folder.write("p.par", &OPEN.over_at(height));
        let trial = evaluate(&folder);
        ok(&trial);
        assert_eq!(text(&trial.stderr), "", "a search starts thousands of these");
    }
    let record = folder.read("record");
    let lines: Vec<Value> = record.lines().map(|l| serde_json::from_str(l).unwrap()).collect();
    assert_eq!(lines[0]["warnings"], json!({"bulk": 8, "slab": 0}));
    assert_eq!(lines[1]["warnings"], json!({"bulk": 8, "slab": 8}));
    let run = folder.phsh(&["run", "plan.json", "-o", "new", "-i", "p.par"]);
    ok(&run);
    assert_eq!(warnings(&run), ["phsh: warning: bulk: ", "phsh: warning: slab: "]);

    // `check` reads a folder from before the warnings, without the last 8 bytes, and no other length
    ok(&folder.phsh(&["check", "new"]));
    let bytes = std::fs::read(folder.path("new/response.bin")).unwrap();
    let record = folder.read("new/record.json");
    for (cut, code) in [(8, 0), (4, 4), (16, 4)] {
        let old = &bytes[..bytes.len() - cut];
        std::fs::write(folder.path("new/response.bin"), old).unwrap();
        folder.write("new/record.json", &record.replace(&phsh_cli::sha256(&bytes), &phsh_cli::sha256(old)));
        let check = folder.phsh(&["check", "new"]);
        assert_eq!(check.status.code(), Some(code), "{cut} bytes less: {}", text(&check.stderr));
    }
}

#[test]
fn a_thin_slab_is_a_failure_and_not_forbidden() {
    let folder = Folder::new("thin");
    folder.surface(&FCC, 2.133);
    program(&folder, "good", GOOD);
    folder.write("p.par", &FCC.over_at(2.083));
    let fails = |out: Output| {
        let error = text(&out.stderr);
        assert_eq!(out.status.code(), Some(4), "{error}");
        assert!(error.starts_with("phsh: slab ") && error.contains("fewer than two layers"), "{error}");
        assert!(!error.contains("forbidden") && !error.contains("warning:"), "{error}");
    };
    // one repeat of the bulk below the overlayer: seal writes no plan
    folder.write("thin.json", &FCC.atoms.replace("\"v\":1,", "\"v\":1,\"depth_A\":6.0,"));
    fails(folder.phsh(&["seal", "--atoms", "thin.json", "-b", "p.bul", "-i", "p.inp", "-o", "thin-plan.json"]));
    assert!(!folder.path("thin-plan.json").exists());
    // the same in a trial, with a plan which seal would not write: no result and no line
    let mut sealed = phsh_cli::plan::read(&folder.read("plan.json")).unwrap();
    sealed.repeats = 1;
    folder.write("plan.json", &phsh_cli::plan::write(&sealed, 6.0));
    fails(evaluate(&folder));
    assert!(!folder.path("p.res").exists() && !folder.path("p.res.phsh").exists() && !folder.path("record").exists());
    fails(folder.phsh(&["run", "plan.json", "-o", "new"]));
    assert!(!folder.path("new").exists());
}
