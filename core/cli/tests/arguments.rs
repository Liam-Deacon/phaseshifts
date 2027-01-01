//! Wrong arguments: no file is removed or changed, since nothing shows that the file at `-o` is an old result
//! of `phsh`. The error says that the file is not current. All files are synthetic.
#![cfg(unix)]

mod common;

use std::process::Command;

use common::{ok, program, text, Folder, FCC, GOOD, PHSH};

const RUN: [&str; 6] = ["-b", "p.bul", "-i", "p.par", "-o", "p.res"];

fn setup(name: &str) -> Folder {
    let folder = Folder::new(name);
    folder.surface(&FCC, 2.133);
    program(&folder, "good", GOOD);
    folder.write("p.par", &FCC.over_at(2.083));
    folder.write("p.res", "old result");
    folder.write("other.res", "#bn 1\nlooks like a result");
    folder
}

fn command(folder: &Folder) -> Command {
    let mut command = folder.command(PHSH);
    command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", folder.path("good"));
    command
}

/// All names of the folder, with the bytes of those which can be read.
fn state(folder: &Folder) -> Vec<(String, Vec<u8>)> {
    let bytes = |name: &str| std::fs::read(folder.path(name)).unwrap_or_default();
    folder.names().into_iter().map(|name| (name.clone(), bytes(&name))).collect()
}

/// The run ends with `code`, says `why` and that `-o` is not current, and changes nothing in the folder.
#[track_caller]
fn keeps(folder: &Folder, mut command: Command, args: &[&str], code: i32, why: &str) {
    let before = state(folder);
    let out = command.args(args).output().unwrap();
    let error = text(&out.stderr);
    assert_eq!(state(folder), before, "{args:?}: {error}");
    assert_eq!(out.status.code(), Some(code), "{args:?}: {error}");
    assert!(error.contains(why), "{args:?}: {error}");
    assert!(error.contains("NOT CURRENT") && error.contains("do not use it"), "{args:?}: {error}");
}

#[test]
fn wrong_arguments_keep_every_file() {
    let folder = setup("arguments");
    folder.write("--unknown", "a file with the name of an option");
    for (args, code, why) in [
        (&["-o", "p.res"][..], 3, "needs -b, -i and -o"),
        (&["-o", "p.res", "-b"], 2, "-b needs a value"),
        (&["-o", "p.res", "--backend"], 2, "--backend needs a value"),
        (&["-o", "p.res", "-o"], 2, "-o needs a value"),
        (&["-i", "p.par", "-o", "p.res"], 3, "needs -b, -i and -o"),
        (&["-o", "p.res", "--unknown"], 3, "option --unknown"),
        (&["p.inp", "-o", "p.res"], 3, "the command p.inp"),
        (&["cleed", "-o", "p.res", "--atoms", "atoms.json"], 3, "needs -b, -i and -o"),
    ] {
        keeps(&folder, command(&folder), args, code, why);
    }
    for (more, why) in [
        (&["more"][..], "more"),
        (&["seal"], "seal"),
        (&["run", "plan.json"], "run"),
        (&["--unknown"], "--unknown"),
        (&["--atoms", "atoms.json"], "--atoms"),
        (&["--backend", "eeasisss"], "--backend eeasisss"),
    ] {
        keeps(&folder, command(&folder), &[&RUN[..], more].concat(), 3, why);
    }
    // complete calls in which it is not clear which file is the result
    for (args, why) in [
        (&["-b", "p.bul", "-i", "p.par", "-o", "p.res", "-o", "other.res"][..], "two different values of -o"),
        (&["-b", "-o", "-i", "p.par", "-o", "p.res"], "-o stands where the value of -b belongs"),
        (&["-b", "p.bul", "-i", "p.par", "-o", "--unknown"], "the value of -o begins with -"),
    ] {
        keeps(&folder, command(&folder), args, 2, why);
    }
}

#[test]
fn a_well_formed_call_keeps_what_it_cannot_remove() {
    let folder = setup("named");
    for out in ["p.par", "plan.json", "good"] {
        keeps(&folder, command(&folder), &["-b", "p.bul", "-i", "p.par", "-o", out], 2, "also an input");
    }
    // the first -i is not read, but its file is named as an input
    let twice = ["-b", "p.bul", "-i", "other.res", "-i", "p.par", "-o", "other.res"];
    keeps(&folder, command(&folder), &twice, 2, "also an input");
    let mut with_record = command(&folder);
    with_record.env("PHSH_RECORD", folder.path("p.res"));
    keeps(&folder, with_record, &RUN, 2, "PHSH_RECORD");
    std::fs::create_dir(folder.path("dir.res")).unwrap();
    keeps(&folder, command(&folder), &["-b", "p.bul", "-i", "p.par", "-o", "dir.res"], 5, "cannot remove");
    std::fs::create_dir(folder.path("p.res.phsh")).unwrap();
    keeps(&folder, command(&folder), &RUN, 5, "another run");
}

#[test]
fn seal_run_and_check_are_ordinary_file_names() {
    let folder = setup("words");
    for [bulk, over, out] in [["seal", "run", "check"], ["run", "check", "seal"], ["check", "seal", "run"]] {
        folder.write(bulk, FCC.bulk);
        folder.write(over, &FCC.over_at(2.083));
        folder.write(out, "old result");
        let args = ["-b", bulk, "-i", over, "-o", out];
        ok(&command(&folder).args(args).output().unwrap());
        assert!(folder.read(out).starts_with("#bn 1"), "{args:?}");
    }
    // a well-formed call which fails has removed the old result, as before
    folder.write("p.res", "old result");
    program(&folder, "bad", "exit 7");
    let out = command(&folder).env("PHASESHIFTS_LEED", folder.path("bad")).args(RUN).output().unwrap();
    assert_eq!(out.status.code(), Some(7));
    assert!(!folder.path("p.res").exists() && !text(&out.stderr).contains("NOT CURRENT"));
}
