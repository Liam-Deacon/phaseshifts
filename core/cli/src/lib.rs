//! `phsh`: phase shifts for each trial structure of a CLEED search. The calculation is in the crate
//! `phsh-job`. Here are the files, the hashes, the start of the LEED program and the exit codes.

pub mod check;
pub mod cleed;
pub mod eval;
pub mod plan;
pub mod record;
pub mod result;
pub mod tables;
pub mod trial;

use std::fmt::Write as _;
use std::path::Path;

use phsh_job::FailureV1;
use sha2::{Digest, Sha256};

/// The version of the core which this program is built with.
pub const CORE_VERSION: &str = "2.0.0";

/// The line of `phsh --version`. `phsh.py` cannot print it.
pub const VERSION: &str = "phsh 0.1.0 (Rust program), phaseshifts-core 2.0.0";

/// Why `phsh` ends, with its exit code.
///
/// 2 the command line or a file cannot be read, 3 not supported or not the plan, 4 the calculation
/// failed, 5 a file could not be written, 6 a forbidden structure, 126 and 127 the LEED program
/// cannot be started or is missing. Other codes are those of the LEED program.
#[derive(Debug)]
pub struct Error {
    /// The exit code.
    pub code: i32,
    /// The line for standard error.
    pub message: String,
}

impl Error {
    /// An error with its exit code.
    pub fn new(code: i32, message: impl Into<String>) -> Self {
        Error { code, message: format!("phsh: {}", message.into()) }
    }
}

/// Exit code 3.
pub fn unsupported(what: impl std::fmt::Display) -> Error {
    Error::new(3, format!("not supported: {what}"))
}

impl From<FailureV1> for Error {
    fn from(f: FailureV1) -> Self {
        let ids = f.ids.join(" ");
        if f.forbidden() {
            // one line with a fixed form, for programs
            return Error::new(6, format!("forbidden: {} {ids}", f.code));
        }
        let code = if f.stage == "input" { 3 } else { 4 };
        Error::new(code, format!("{} {} {ids}: {}", f.stage, f.code, f.message))
    }
}

/// SHA-256 as 64 hexadecimal digits.
pub fn sha256(bytes: &[u8]) -> String {
    let mut out = String::new();
    for b in Sha256::digest(bytes) {
        let _ = write!(out, "{b:02x}");
    }
    out
}

/// The bytes of a file.
pub fn read_file(path: &Path) -> Result<Vec<u8>, Error> {
    std::fs::read(path).map_err(|e| Error::new(2, format!("cannot read {}: {e}", path.display())))
}

/// The text of a file which must be UTF-8, such as the plan.
pub fn read_text(path: &Path) -> Result<String, Error> {
    let cannot = |_| Error::new(2, format!("cannot read {}: it is not UTF-8", path.display()));
    String::from_utf8(read_file(path)?).map_err(cannot)
}

/// Writes a new file.
pub fn write_file(path: &Path, bytes: &[u8]) -> Result<(), Error> {
    std::fs::write(path, bytes).map_err(|e| Error::new(5, format!("cannot write {}: {e}", path.display())))
}
