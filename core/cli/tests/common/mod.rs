//! Two invented surfaces and the start of `phsh` for the tests. Nothing here is a measurement.
#![allow(dead_code)] // each test file uses a part

use std::path::{Path, PathBuf};
use std::process::{Command, Output};

pub const PHSH: &str = env!("CARGO_BIN_EXE_phsh");

/// An invented surface: CLEED's two files with `HEIGHT` for the height of the one overlayer atom.
pub struct Surface {
    pub bulk: &'static str,
    pub over: &'static str,
    pub atoms: &'static str,
    /// Height of the "measured" structure A in Å. B and the start of a search are 0.1 Å higher.
    pub height: f64,
    /// The names in the files and the names of their tables.
    pub names: &'static [(&'static str, &'static str)],
    /// The beams of the measured curves.
    pub beams: &'static [(i32, i32)],
}

impl Surface {
    pub fn over_at(&self, height: f64) -> String {
        self.over.replace("HEIGHT", &format!("{height:.4}"))
    }
}

pub const FCC: Surface = Surface {
    bulk: "# invented, not a measured surface\nc: Ni(111)\na1: 1.2450 -2.1564 0.0000\na2: 1.2450 2.1564 0.0000\n\
           a3: 0.0000 0.0000 -6.0990\nm1: 1. 0.\nm2: 0. 1.\nvr: -8.00\nvi: 4.00\n\
           pb: Ni_BULK 0.0000 0.0000 0.0000 dr3 0.025 0.025 0.025\n\
           pb: Ni_BULK 1.2450 -0.7188 -2.0330 dr3 0.025 0.025 0.025\n\
           pb: Ni_BULK 1.2450 0.7188 -4.0660 dr3 0.025 0.025 0.025\n\
           ei: 70.\nef: 190.1\nes: 4.\nit: 0.\nip: 0.\nep: 1.e-2\nlm: 8\n",
    over: "a1: 1.2450 -2.1564 0.0000\na2: 1.2450 2.1564 0.0000\nm1: 1. 0.\nm2: 0. 1.\n\
           po: Cu_TOP 1.2450 0.7188 HEIGHT dr3 0.032 0.032 0.032\nzr: 1.60 3.00\nsz: 1\nsr: 3 0.0 0.0\n",
    atoms: r#"{"v":1,"atoms":{"Ni_BULK":{"element":"Ni","radius_A":1.15},"Cu_TOP":{"element":"Cu","radius_A":1.17}}}"#,
    height: 2.033,
    names: &[
        ("Ni_BULK 0.0000", "B0 0.0000"),
        ("Ni_BULK 1.2450 -", "B1 1.2450 -"),
        ("Ni_BULK 1.2450 0", "B2 1.2450 0"),
        ("Cu_TOP", "O0"),
    ],
    beams: &[(1, 0), (0, 1), (1, 1)],
};

pub const BCC: Surface = Surface {
    bulk: "# invented, not a measured surface\nc: Fe(100)\na1: 2.8700 0.0000 0.0000\na2: 0.0000 2.8700 0.0000\n\
           a3: 0.0000 0.0000 -2.8700\nvr: -8.00\nvi: 4.00\n\
           pb: Fe_BULK 0.0000 0.0000 0.0000 dr1 0.05\npb: Fe_BULK 1.4350 1.4350 -1.4350 dr1 0.05\n\
           ei: 80.\nef: 192.1\nes: 4.\nit: 0.\nip: 0.\nep: 1.e-2\nlm: 7\n",
    over: "a1: 2.8700 0.0000 0.0000\na2: 0.0000 2.8700 0.0000\n\
           po: S_HOLLOW 1.4350 1.4350 HEIGHT dr1 0.08\nzr: 1.20 2.40\nsz: 1\n",
    atoms: r#"{"v":1,"atoms":{"Fe_BULK":{"element":"Fe","radius_A":1.2},"S_HOLLOW":{"element":"S","radius_A":1.0}}}"#,
    height: 1.6,
    names: &[("Fe_BULK 0.0000", "B0 0.0000"), ("Fe_BULK 1.4350", "B1 1.4350"), ("S_HOLLOW", "O0")],
    beams: &[(1, 0), (1, 1), (2, 0)],
};

/// A stand-in for the LEED program: a complete result for [`FCC`] (31 energies, one beam), and as comment
/// lines the file of `-i`, the one of `-b`, the names of the tables and the table of the overlayer atom.
pub const GOOD: &str = "echo '#bn 1' > \"$6\"; echo '#bi 0 0 0 0' >> \"$6\"; i=0; while [ $i -lt 31 ]; do \
    echo \"$((70+4*i)).00 1.000000e-03\" >> \"$6\"; i=$((i+1)); done; \
    (cat \"$4\" \"$2\"; LC_ALL=C ls \"$CLEED_PHASE\"; cat \"$CLEED_PHASE/O0.phs\") | sed 's/^/#/' >> \"$6\"";

/// What [`GOOD`] saw: the comment lines behind its header and data.
pub fn seen(result: &str) -> String {
    let comments = result.lines().filter_map(|l| l.strip_prefix('#'));
    comments.skip(2).map(|l| format!("{l}\n")).collect()
}

/// Writes an executable shell script.
#[cfg(unix)]
pub fn program(folder: &Folder, name: &str, body: &str) {
    use std::os::unix::fs::PermissionsExt;
    let path = folder.write(name, &format!("#!/bin/sh\n{body}\n"));
    std::fs::set_permissions(path, std::fs::Permissions::from_mode(0o755)).unwrap();
}

/// An empty folder which is removed at the end, also after a failed test.
pub struct Folder(pub PathBuf);

impl Folder {
    pub fn new(name: &str) -> Self {
        let path = std::env::temp_dir().join(format!("phsh-test-{name}-{}", std::process::id()));
        let _ = std::fs::remove_dir_all(&path);
        std::fs::create_dir_all(&path).unwrap();
        Folder(path.canonicalize().unwrap())
    }

    pub fn path(&self, name: &str) -> PathBuf {
        self.0.join(name)
    }

    pub fn write(&self, name: &str, text: &str) -> PathBuf {
        std::fs::write(self.path(name), text).unwrap();
        self.path(name)
    }

    pub fn read(&self, name: &str) -> String {
        std::fs::read_to_string(self.path(name)).unwrap_or_else(|e| panic!("{name}: {e}"))
    }

    pub fn names(&self) -> Vec<String> {
        let entries = std::fs::read_dir(&self.0).unwrap();
        let mut names: Vec<String> = entries.map(|e| e.unwrap().file_name().into_string().unwrap()).collect();
        names.sort();
        names
    }

    /// `p.bul`, `p.inp`, `atoms.json` and the plan of a surface at its start height.
    pub fn surface(&self, s: &Surface, start: f64) {
        self.write("p.bul", s.bulk);
        self.write("p.inp", &s.over_at(start));
        self.write("atoms.json", s.atoms);
        ok(&self.phsh(&["seal", "--atoms", "atoms.json", "-b", "p.bul", "-i", "p.inp", "-o", "plan.json"]));
    }

    /// `phsh` in this folder, without any of its variables from outside.
    pub fn command(&self, program: impl AsRef<Path>) -> Command {
        let mut command = Command::new(program.as_ref());
        command.current_dir(&self.0);
        for name in ["PHSH_PLAN", "PHASESHIFTS_LEED", "PHSH_RECORD", "CLEED_PHASE"] {
            command.env_remove(name);
        }
        command
    }

    pub fn phsh(&self, args: &[&str]) -> Output {
        self.command(PHSH).args(args).output().unwrap()
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

pub fn text(bytes: &[u8]) -> String {
    String::from_utf8_lossy(bytes).into_owned()
}

#[track_caller]
pub fn ok(output: &Output) {
    assert!(output.status.success(), "{}\n{}", output.status, text(&output.stderr));
}
