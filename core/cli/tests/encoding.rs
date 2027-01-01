//! Bytes which are not ASCII in CLEED's files and in the plan. Only ASCII is syntax, an atom name is ASCII,
//! the plan is UTF-8 and all other bytes reach the LEED program as they were.
#![cfg(unix)]

mod common;

use std::process::Output;

use common::{ok, program, text, Folder, FCC, GOOD, PHSH};

/// `text` with the first `old` replaced by any bytes.
fn with(text: &str, old: &str, new: &[u8]) -> Vec<u8> {
    let (head, tail) = text.split_once(old).unwrap_or_else(|| panic!("no {old}"));
    [head.as_bytes(), new, tail.as_bytes()].concat()
}

fn put(folder: &Folder, name: &str, bytes: &[u8]) {
    std::fs::write(folder.path(name), bytes).unwrap();
}

fn seal(folder: &Folder) -> Output {
    folder.phsh(&["seal", "--atoms", "atoms.json", "-b", "p.bul", "-i", "p.inp", "-o", "plan.json"])
}

fn evaluate(folder: &Folder, leed: &str) -> Output {
    let mut command = folder.command(PHSH);
    command.args(["-b", "p.bul", "-i", "p.par", "-o", "p.res"]).env("PHSH_PLAN", "plan.json");
    command.env("PHASESHIFTS_LEED", folder.path(leed)).env("PHSH_RECORD", "record").output().unwrap()
}

#[track_caller]
fn refused(out: Output, code: i32, parts: &[&str]) {
    let error = text(&out.stderr);
    assert_eq!(out.status.code(), Some(code), "{error}");
    assert!(parts.iter().all(|part| error.contains(part)), "{parts:?} not in {error}");
}

#[test]
fn a_name_which_is_not_ascii_is_refused_before_sealing() {
    let folder = Folder::new("names");
    // atoms.json has the names, in UTF-8
    let atoms = FCC.atoms.replace("\"Cu_TOP\":", "\"Ni_é\":{\"element\":\"Ni\",\"radius_A\":1.15},\"Cu_TOP\":");
    folder.write("atoms.json", &atoms);
    // UTF-8, Latin-1, a byte which is in no UTF-8 text, and a no-break space of both encodings
    let names: [&[u8]; 5] = ["Ni_é".as_bytes(), b"Ni_\xe9", b"Ni_\xff", "Ni\u{a0}".as_bytes(), b"Ni_BULK\xa0"];
    let over = FCC.over_at(2.133);
    for name in names {
        put(&folder, "p.bul", &with(FCC.bulk, "Ni_BULK", name));
        put(&folder, "p.inp", over.as_bytes());
        refused(seal(&folder), 3, &["bulk file, line ", "not ASCII", "letters, digits or _"]);
        put(&folder, "p.bul", FCC.bulk.as_bytes());
        put(&folder, "p.inp", &with(&over, "Cu_TOP", name));
        refused(seal(&folder), 3, &["overlayer file, line ", "not ASCII"]);
        assert!(!folder.path("plan.json").exists());
    }
}

#[test]
fn other_bytes_are_not_syntax() {
    let folder = Folder::new("hidden");
    folder.surface(&FCC, 2.133);
    program(&folder, "good", GOOD);
    std::fs::remove_file(folder.path("plan.json")).unwrap();
    let over = FCC.over_at(2.133);
    // before a keyword: no-break space and next line as single bytes, and a byte order mark
    let marks: [&[u8]; 4] = [b"\xa0", b"\x85", "\u{a0}".as_bytes(), "\u{feff}".as_bytes()];
    for mark in marks {
        for (file, original, key) in [("p.bul", FCC.bulk, "pb:"), ("p.bul", FCC.bulk, "a1:"), ("p.inp", &over, "po:")] {
            put(&folder, "p.bul", FCC.bulk.as_bytes());
            put(&folder, "p.inp", over.as_bytes());
            put(&folder, file, &with(original, key, &[mark, key.as_bytes()].concat()));
            refused(seal(&folder), 2, &["not ASCII in or before a keyword"]);
        }
    }
    // the white space of C does part words
    let atoms = phsh_cli::cleed::read_overlayer("\x0c po:\x0bA\x0c1\t2\r3").unwrap();
    assert_eq!((atoms[0].name.as_str(), atoms[0].position), ("A", [1.0, 2.0, 3.0]));
    // such a byte does not part two words
    put(&folder, "p.bul", &with(FCC.bulk, "-2.0330 dr3", b"-2.0330\xa0dr3"));
    put(&folder, "p.inp", over.as_bytes());
    refused(seal(&folder), 2, &["a number is missing or not complete"]);
    assert!(!folder.path("plan.json").exists());

    // the same in a trial: no result and no line
    put(&folder, "p.bul", FCC.bulk.as_bytes());
    ok(&seal(&folder));
    put(&folder, "p.par", &with(&FCC.over_at(2.083), "po:", b"\xa0po:"));
    refused(evaluate(&folder, "good"), 2, &["overlayer file, line ", "not ASCII in or before a keyword"]);
    assert!(!folder.path("p.res").exists() && !folder.path("record").exists());
}

#[test]
fn comments_reach_the_leed_program_byte_for_byte() {
    let folder = Folder::new("comments");
    folder.write("atoms.json", FCC.atoms);
    // no UTF-8, then UTF-8 with bytes which are white space as single characters (a0 in à, 85 in Å)
    let odd: &[u8] = b"\xff\xfe\x80\x85\xa0 \xc3\xa0 \xc3\x85 \xcf\x80";
    let bulk = with(FCC.bulk, "c: Ni(111)", &[b"c: ", odd, b"\r\n# ", odd, b"\n#\xa0pb: x"].concat());
    let bulk = [bulk.as_slice(), b"note: ", odd, b"\n# no end of line ", odd].concat();
    let over = with(&FCC.over_at(2.133), "0.032 0.032 0.032", &[b"0.032 0.032 0.032 ! ".as_slice(), odd].concat());
    put(&folder, "p.bul", &bulk);
    put(&folder, "p.inp", &over);
    put(&folder, "p.par", &over);
    ok(&seal(&folder));
    assert!(folder.read("plan.json").is_ascii());
    std::fs::create_dir(folder.path("seen")).unwrap();
    // without the comment lines of GOOD, which repeat the inputs: a result must be text
    let result = GOOD.split("; (").next().unwrap();
    program(&folder, "keep", &format!("cp \"$2\" \"$4\" '{}'\n{result}", folder.path("seen").display()));
    ok(&evaluate(&folder, "keep"));

    // only the names differ
    let renamed = |bytes: &[u8], name: &[u8], new: &[&str]| {
        let (mut out, mut rest) = (Vec::new(), bytes);
        for new in new {
            let at = rest.windows(name.len()).position(|w| w == name).unwrap();
            out.extend_from_slice(&rest[..at]);
            out.extend_from_slice(new.as_bytes());
            rest = &rest[at + name.len()..];
        }
        [out.as_slice(), rest].concat()
    };
    let seen = |name: &str| std::fs::read(folder.path(&format!("seen/{name}"))).unwrap();
    assert_eq!(seen("bulk"), renamed(&bulk, b"Ni_BULK", &["B0", "B1", "B2"]));
    assert_eq!(seen("surface"), renamed(&over, b"Cu_TOP", &["O0"]));
}

#[test]
fn the_plan_is_utf8() {
    let folder = Folder::new("plan-bytes");
    folder.surface(&FCC, 2.133);
    program(&folder, "good", GOOD);
    folder.write("p.par", &FCC.over_at(2.083));
    let plan = folder.read("plan.json");

    // a plan made by hand with such a name is read back as written, and the job refuses the name
    let mut sealed = phsh_cli::plan::read(&plan).unwrap();
    sealed.bulk[0].label = "Ni_é".into();
    folder.write("plan.json", &phsh_cli::plan::write(&sealed, 20.0));
    refused(folder.phsh(&["run", "plan.json", "-o", "new"]), 3, &["label", "a label needs 1 to 24"]);

    put(&folder, "plan.json", &with(&plan, "Ni_BULK", b"Ni_BUL\xff"));
    refused(folder.phsh(&["run", "plan.json", "-o", "new"]), 2, &["it is not UTF-8"]);
    refused(evaluate(&folder, "good"), 2, &["it is not UTF-8"]);
    assert!(!folder.path("new").exists() && !folder.path("p.res").exists() && !folder.path("record").exists());
}
