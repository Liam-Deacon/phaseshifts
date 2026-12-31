//! `phsh` with the real CLEED programs. Needs `CLEED_BIN`, the folder of `cleed_nsym`, `csearch`
//! and `crfac`, else it is skipped. The "measured" curves are calculated here by CLEED itself.
#![cfg(unix)]

mod common;

use std::os::unix::fs::PermissionsExt;
use std::path::{Path, PathBuf};

use common::{ok, text, Folder, Surface, BCC, FCC, PHSH};

/// A result without the line with the time of the calculation.
fn curves(folder: &Folder, name: &str) -> String {
    folder.read(name).lines().filter(|l| !l.starts_with("#ts ")).map(|l| format!("{l}\n")).collect()
}

/// `cleed_nsym` started by this test itself, with tables of `phsh run` for the height.
fn direct(folder: &Folder, bin: &Path, s: &Surface, height: f64, out: &str) -> String {
    folder.write("direct.par", &s.over_at(height));
    let tables = format!("{out}.tables");
    ok(&folder.phsh(&["run", "plan.json", "-o", &tables, "-i", "direct.par"]));
    let renamed = |text: String| s.names.iter().fold(text, |t, (from, to)| t.replace(from, to));
    folder.write("direct.bul", &renamed(s.bulk.into()));
    folder.write("direct.par", &renamed(s.over_at(height)));
    let mut command = folder.command(bin.join("cleed_nsym"));
    command.env("CLEED_PHASE", folder.path(&tables));
    let output = command.args(["-b", "direct.bul", "-i", "direct.par", "-o", out]).output().unwrap();
    ok(&output);
    assert!(!text(&output.stderr).contains("phase shifts missing"), "{}", text(&output.stderr));
    curves(folder, out)
}

fn through_phsh(folder: &Folder, bin: &Path, s: &Surface, height: f64, out: &str) -> String {
    folder.write("p.par", &s.over_at(height));
    let mut command = folder.command(PHSH);
    command.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", bin.join("cleed_nsym"));
    let output = command.args(["-b", "p.bul", "-i", "p.par", "-o", out]).output().unwrap();
    ok(&output);
    assert!(!text(&output.stderr).contains("phase shifts missing"), "{}", text(&output.stderr));
    curves(folder, out)
}

/// The files of the measured curves and the control file, from a result of CLEED.
fn measured(folder: &Folder, s: &Surface, result: &str) {
    let beams: Vec<(i32, i32)> = result
        .lines()
        .filter_map(|l| l.strip_prefix("#bi "))
        .map(|l| {
            let w: Vec<f64> = l.split_whitespace().map(|w| w.parse().unwrap()).collect();
            (w[1] as i32, w[2] as i32)
        })
        .collect();
    let mut control = String::new();
    for (n, beam) in s.beams.iter().enumerate() {
        let column = 1 + beams.iter().position(|b| b == beam).unwrap();
        let curve: String = result
            .lines()
            .filter(|l| !l.starts_with('#'))
            .map(|l| {
                let w: Vec<&str> = l.split_whitespace().collect();
                format!("{} {}\n", w[0], w[column])
            })
            .collect();
        folder.write(&format!("beam{n}.txt"), &curve);
        control += &format!("ef=beam{n}.txt:ti=({}.00,{}.00):id={:02}:wt=1.\n", beam.0, beam.1, n + 1);
    }
    folder.write("p.ctr", &control);
}

fn chain(name: &str, s: &Surface, bin: &Path) {
    let folder = Folder::new(name);
    let (a, b) = (s.height, s.height + 0.1);
    folder.surface(s, b);

    // trials A, B, A: each the same as cleed_nsym alone with the tables of that structure
    let direct_a = direct(&folder, bin, s, a, "direct_a.res");
    let direct_b = direct(&folder, bin, s, b, "direct_b.res");
    assert_ne!(direct_a, direct_b);
    for (height, expected, out) in [(a, &direct_a, "1.res"), (b, &direct_b, "2.res"), (a, &direct_a, "3.res")] {
        assert_eq!(&through_phsh(&folder, bin, s, height, out), expected, "{name} {out}");
    }
    // cleed_nsym alone gives the same after phsh, and phsh is not started for it
    let again = direct(&folder, bin, s, a, "again.res");
    assert_eq!(again, direct_a);

    // a real search which starts 0.1 A away from A
    measured(&folder, s, &direct_a);
    folder.write("p.inp", &s.over_at(b));
    let count = folder.write(
        "count.sh",
        &format!("#!/bin/sh\necho x >> '{}'\nexec '{PHSH}' \"$@\"\n", folder.path("starts").display()),
    );
    std::fs::set_permissions(&count, std::fs::Permissions::from_mode(0o755)).unwrap();
    let mut search = folder.command(bin.join("csearch"));
    search.env("CSEARCH_LEED", &count).env("CSEARCH_RFAC", bin.join("crfac"));
    search.env("PHSH_PLAN", folder.path("plan.json")).env("PHASESHIFTS_LEED", bin.join("cleed_nsym"));
    search.env("PHSH_RECORD", folder.path("record.jsonl")).env("CLEED_PHASE", folder.path("no-fixed-tables"));
    let output = search.args(["-i", "p.inp"]).output().unwrap();
    ok(&output);

    let best = folder.read("p.pmin");
    let atom = best.lines().find(|l| l.starts_with("po:")).unwrap();
    let height: f64 = atom.split_whitespace().nth(4).unwrap().parse().unwrap();
    let (starts, record) = (folder.read("starts").lines().count(), folder.read("record.jsonl"));
    println!("{name}: found {height} for {a}, {starts} evaluations");
    assert!((height - a).abs() <= 0.005, "{name}: found {height}, A is {a}");
    assert!(starts >= 5);
    assert_eq!(record.lines().count(), starts);
    let largest = record.lines().map(|l| serde_json::from_str::<serde_json::Value>(l).unwrap());
    let largest = largest.map(|l| l["largest_change"]["rad"].as_f64().unwrap()).fold(0.0, f64::max);
    println!("{name}: largest change of a phase against the start in the search {largest:.4} rad");
}

fn bin() -> Option<PathBuf> {
    let bin = std::env::var_os("CLEED_BIN").map(PathBuf::from);
    if bin.is_none() {
        eprintln!("SKIPPED: chain needs CLEED_BIN, the folder with cleed_nsym, csearch and crfac");
    }
    bin
}

#[test]
fn fcc_copper_on_nickel() {
    if let Some(bin) = bin() {
        chain("fcc", &FCC, &bin);
    }
}

#[test]
fn bcc_sulphur_on_iron() {
    if let Some(bin) = bin() {
        chain("bcc", &BCC, &bin);
    }
}
