//! The record of `PHSH_RECORD` when it is damaged, shared by runs at the same time or an input.
//! A small script stands in for the LEED program.
#![cfg(unix)]

mod common;

use std::process::{Command, Output, Stdio};

use common::{ok, program, text, Folder, FCC, GOOD, PHSH};

fn setup(name: &str) -> Folder {
    let folder = Folder::new(name);
    folder.surface(&FCC, 2.133);
    program(&folder, "good", GOOD);
    folder.write("p.par", &FCC.over_at(2.083));
    folder
}

fn command(folder: &Folder, leed: &str, record: &str, out: &str) -> Command {
    let mut command = folder.command(PHSH);
    command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", folder.path(leed));
    command.env("PHSH_RECORD", folder.path(record)).args(["-b", "p.bul", "-i", "p.par", "-o", out]);
    command
}

fn run(folder: &Folder, leed: &str, record: &str) -> Output {
    command(folder, leed, record, "p.res").output().unwrap()
}

#[track_caller]
fn refused(folder: &Folder, output: &Output, code: i32, message: &str) {
    let error = text(&output.stderr);
    assert_eq!(output.status.code(), Some(code), "{error}");
    assert!(error.contains(message), "{error}");
    assert!(!folder.path("p.res").exists(), "a file at -o");
    assert!(!folder.path("p.res.phsh").exists(), "the folder is left");
}

fn numbers(record: &str) -> Vec<u64> {
    let line = |l| serde_json::from_str::<serde_json::Value>(l).unwrap()["number"].as_u64().unwrap();
    record.lines().map(line).collect()
}

fn lines(count: u64) -> String {
    (1..=count).map(|n| format!("{{\"phsh_record\": 1, \"number\": {n}}}\n")).collect()
}

#[test]
fn a_damaged_record_is_not_changed() {
    let folder = setup("damaged");
    // refused before the LEED program runs
    program(&folder, "mark", &format!("touch '{}'; {GOOD}", folder.path("ran").display()));
    let two = lines(2);
    let first = lines(1);
    for (name, record) in [
        ("a number twice", format!("{first}{first}").into_bytes()),
        ("a number is missing", two.replace("\"number\": 2", "\"number\": 3").into_bytes()),
        ("a bad line in the middle", format!("{first}{{\"phsh_record\": 1, \n{two}").into_bytes()),
        ("another version", two.replace("\"phsh_record\": 1", "\"phsh_record\": 2").into_bytes()),
        ("an empty line", format!("{two}\n").into_bytes()),
        ("no last newline", two.trim_end().as_bytes().to_vec()),
        ("not text", [two.as_bytes(), b"\xff\n"].concat()),
    ] {
        std::fs::write(folder.path("record"), &record).unwrap();
        folder.write("p.res", "old result");
        refused(&folder, &run(&folder, "mark", "record"), 5, "record");
        assert!(!folder.path("ran").exists(), "{name}: the LEED program ran");
        assert_eq!(std::fs::read(folder.path("record")).unwrap(), record, "{name}");
    }
    // a second name of one file: the two names would not share a lock
    folder.write("record", &two);
    std::fs::hard_link(folder.path("record"), folder.path("again")).unwrap();
    refused(&folder, &run(&folder, "good", "again"), 5, "record");
    assert_eq!(folder.read("record"), two);
    // an existing file must begin with our first line
    folder.write("empty", "");
    refused(&folder, &run(&folder, "good", "empty"), 5, "it is empty");
    assert_eq!(folder.read("empty"), "");
    // how to recover from a write which did not finish
    folder.write("cut", two.trim_end());
    refused(&folder, &run(&folder, "good", "cut"), 5, "keep a copy");
}

#[test]
fn an_input_as_record_leaves_no_old_result() {
    let folder = setup("input");
    folder.write("p.res", "old result");
    refused(&folder, &run(&folder, "good", "p.bul"), 2, "PHSH_RECORD");
    assert_eq!(folder.read("p.bul"), FCC.bulk);
}

#[test]
fn runs_at_once_get_different_numbers() {
    const RUNS: u64 = 6;
    const OLD: u64 = 4000;
    let folder = setup("at-once");
    // all runs leave their LEED program together
    let here = folder.0.display();
    let wait = format!(
        "touch '{here}'/at.$$; n=0; while [ $(ls '{here}'/at.* | wc -l) -lt {RUNS} ] && [ $n -lt 200 ]; do \
         sleep 0.05; n=$((n+1)); done; {GOOD}"
    );
    program(&folder, "wait", &wait);
    for round in 0..3 {
        folder.write("record", &lines(OLD));
        for name in folder.names().iter().filter(|n| n.starts_with("at.")) {
            std::fs::remove_file(folder.path(name)).unwrap();
        }
        let spawn = |i| {
            let mut command = command(&folder, "wait", "record", &format!("{i}.res"));
            command.stderr(Stdio::piped()).stdout(Stdio::null()).spawn().unwrap()
        };
        let running: Vec<_> = (0..RUNS).map(spawn).collect();
        for child in running {
            ok(&child.wait_with_output().unwrap());
        }
        assert_eq!(numbers(&folder.read("record")), (1..=OLD + RUNS).collect::<Vec<_>>(), "round {round}");
        assert!(!folder.path("record.lock").exists());
    }
}

#[test]
fn a_locked_record() {
    let folder = setup("locked");
    let lock = folder.path("record.lock");
    // left by a stopped run: refused with the way out, and left as it is
    folder.write("record", &lines(1));
    std::fs::create_dir(&lock).unwrap();
    folder.write("p.res", "old result");
    refused(&folder, &run(&folder, "good", "record"), 5, "remove the folder");
    assert!(lock.is_dir());
    assert_eq!(folder.read("record"), lines(1));
    std::fs::remove_dir(&lock).unwrap();
    // taken while the LEED program runs: no result
    program(&folder, "lock", &format!("{GOOD}; mkdir '{}'", lock.display()));
    refused(&folder, &run(&folder, "lock", "record"), 5, "remove the folder");
    assert_eq!(folder.read("record"), lines(1));
    std::fs::remove_dir(&lock).unwrap();
    // taken for a short time: the run waits
    let held = format!("{GOOD}; mkdir '{0}'; (sleep 1; rmdir '{0}') >/dev/null 2>&1 &", lock.display());
    program(&folder, "held", &held);
    ok(&run(&folder, "held", "record"));
    assert_eq!(numbers(&folder.read("record")), [1, 2]);
}

#[test]
fn the_line_is_written_before_the_result() {
    let folder = setup("order");
    // a folder at -o lets the last step fail
    let out = folder.path("p.res");
    program(&folder, "block", &format!("{GOOD}; mkdir '{0}'; : > '{0}/x'", out.display()));
    let output = run(&folder, "block", "record");
    let error = text(&output.stderr);
    assert_eq!(output.status.code(), Some(5), "{error}");
    assert!(error.contains("line 1 of the record has no result"), "{error}");
    assert_eq!(numbers(&folder.read("record")), [1]);
    assert!(out.is_dir() && !folder.path("p.res.phsh").exists());
}

#[test]
fn a_record_replaced_during_the_run() {
    let folder = setup("replaced");
    let (record, bulk) = (folder.path("record"), folder.path("p.bul"));
    for link in ["ln -s", "ln"] {
        folder.write("record", &lines(1));
        let swap = format!("{GOOD}; rm '{0}'; {link} '{1}' '{0}'", record.display(), bulk.display());
        program(&folder, "swap", &swap);
        let output = run(&folder, "swap", "record");
        assert!(matches!(output.status.code(), Some(2 | 5)), "{link}: {}", text(&output.stderr));
        assert!(!folder.path("p.res").exists(), "{link}: a file at -o");
        assert_eq!(folder.read("p.bul"), FCC.bulk, "{link}");
        std::fs::remove_file(&record).unwrap();
    }
}
