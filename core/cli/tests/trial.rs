//! `trial`, the middle of one evaluation without files and processes, against what `phsh` gives its LEED program
//! and writes into its record. A small script stands in for the LEED program.
#![cfg(unix)]

mod common;

use common::{ok, program, text, Folder, FCC, GOOD, PHSH};
use phsh_cli::trial::trial;
use serde_json::{json, Value};

fn evaluate(folder: &Folder, leed: &str) -> std::process::Output {
    let mut command = folder.command(PHSH);
    command.args(["-b", "p.bul", "-i", "p.par", "-o", "p.res"]).env("PHSH_PLAN", "plan.json");
    command.env("PHASESHIFTS_LEED", folder.path(leed)).env("PHSH_RECORD", "record").output().unwrap()
}

#[test]
fn the_same_bytes_as_the_program() {
    let folder = Folder::new("trial");
    folder.surface(&FCC, 2.133);
    folder.write("p.par", &FCC.over_at(2.083));
    // keeps all which the LEED program gets
    std::fs::create_dir(folder.path("seen")).unwrap();
    let seen = folder.path("seen");
    program(&folder, "keep", &format!("cp \"$2\" \"$4\" \"$CLEED_PHASE\"/*.phs '{}'\n{GOOD}", seen.display()));
    let (plan, bulk, over) = (folder.read("plan.json"), folder.read("p.bul"), folder.read("p.par"));

    let made = trial(&plan, bulk.as_bytes(), over.as_bytes()).unwrap();
    let numbers = made.numbers().unwrap();

    ok(&evaluate(&folder, "keep"));
    let names: Vec<&str> = made.tables.iter().map(|(name, _)| name.as_str()).collect();
    assert_eq!(names, ["B0", "B1", "B2", "O0"]);
    for (name, table) in &made.tables {
        assert_eq!(&folder.read(&format!("seen/{name}.phs")), table, "{name}");
    }
    assert_eq!(folder.read("seen/bulk").as_bytes(), made.bulk);
    assert_eq!(folder.read("seen/surface").as_bytes(), made.surface);
    assert!(folder.read("seen/bulk").contains("pb: B2 ") && folder.read("seen/surface").contains("po: O0 "));

    // the line of the record is these numbers, the hash of the result and the time
    let mut line: Value = serde_json::from_str(folder.read("record").lines().last().unwrap()).unwrap();
    let line = line.as_object_mut().unwrap();
    assert!(line.remove("seconds").is_some());
    assert_eq!(line.remove("result_sha256"), Some(json!(phsh_cli::sha256(folder.read("p.res").as_bytes()))));
    line.remove("phsh_record");
    for key in numbers.as_object().unwrap().keys() {
        assert_eq!(line.remove(key).as_ref(), Some(&numbers[key]), "{key}");
    }
    let keys: Vec<&String> = numbers.as_object().unwrap().keys().collect();
    let want = ["largest_change", "positions", "request_sha256", "response_sha256", "tables_sha256", "warnings"];
    assert_eq!(keys, want);
    assert!(line.keys().all(|key| !key.ends_with("sha256") && key != "positions"), "{line:?}");

    // a position is kept as the file has it, also the sign of a zero
    let atop = FCC.over_at(2.5).replace("Cu_TOP 1.2450 0.7188", "Cu_TOP -0.0 -0.0");
    let positions = trial(&plan, bulk.as_bytes(), atop.as_bytes()).unwrap().numbers().unwrap()["positions"].to_string();
    assert_eq!(positions, "[[-0.0,-0.0,2.5]]");
}

#[test]
fn the_same_failures_as_the_program() {
    let folder = Folder::new("trial-fails");
    folder.surface(&FCC, 2.133);
    program(&folder, "good", GOOD);
    let plan = folder.read("plan.json");
    let mut thin = phsh_cli::plan::read(&plan).unwrap();
    thin.repeats = 1;
    for (plan, over, code, part) in [
        ("{", FCC.over_at(2.083), 2, "plan:"),
        (&plan.replacen("\"l_max\": 8", "\"l_max\": 9", 1), FCC.over_at(2.083), 3, "was changed"),
        (&plan, FCC.over_at(2.083).replace("Cu_TOP", "Ag_TOP"), 3, "name of po atom O0"),
        (&plan, FCC.over_at(0.2), 6, "forbidden: "),
        (&phsh_cli::plan::write(&thin, 6.0), FCC.over_at(2.083), 4, "fewer than two layers"),
    ] {
        let error = trial(plan, FCC.bulk.as_bytes(), over.as_bytes()).err().expect(part);
        assert_eq!(error.code, code, "{}", error.message);
        assert!(error.message.contains(part), "{}", error.message);
        folder.write("plan.json", plan);
        folder.write("p.par", &over);
        let out = evaluate(&folder, "good");
        assert_eq!((out.status.code(), text(&out.stderr)), (Some(code), format!("{}\n", error.message)));
        assert!(!folder.path("p.res").exists() && !folder.path("record").exists());
    }
}

/// A check of the text, not a proof: the four modules of `trial` name no such part of `std`, and of this
/// crate only each other and the names below, none of which touches anything. `phsh_job`, the core and
/// other crates are not looked at.
#[test]
fn no_files_processes_variables_or_clock() {
    const ALLOWED: [&str; 8] = ["cleed", "plan", "tables", "sha256", "unsupported", "Error", "VERSION", "CORE_VERSION"];
    let sources = [
        include_str!("../src/trial.rs"),
        include_str!("../src/plan.rs"),
        include_str!("../src/cleed.rs"),
        include_str!("../src/tables.rs"),
    ];
    for source in sources {
        let code: Vec<&str> = source.lines().filter(|l| !l.trim_start().starts_with("//")).collect();
        let code = code.join("\n");
        for word in ["std::fs", "std::process", "std::env", "std::time", "std::{", "Instant", "SystemTime", "super::"] {
            assert!(!code.contains(word), "{word}");
        }
        for path in code.split("crate::").skip(1) {
            let names = match path.strip_prefix('{') {
                Some(group) => group.split('}').next(),
                None => path.split(|c: char| !c.is_alphanumeric() && c != '_').next(),
            };
            for name in names.unwrap_or("").split(',').map(str::trim).filter(|n| !n.is_empty()) {
                assert!(ALLOWED.contains(&name), "crate::{name}");
            }
        }
    }
}
