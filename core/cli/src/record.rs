//! The record of `PHSH_RECORD`: one line of JSON for each evaluation, numbered from 1.
//!
//! A run reads and writes the record only while it holds the folder `<record>.lock`, so that two runs
//! cannot take one number. `phsh` never repairs, shortens or removes a record.
//!
//! The line of a run is written before its result is moved to `-o`. These are two files and not one
//! step: if the move fails, or the run is stopped in between, a line has no result. A failed move names
//! the line, and the folder `<out>.phsh` is removed with the result in it. A run which is stopped between
//! the two can leave that folder: then the SHA-256 of `result` in it is the `result_sha256` of the line.
//! `core/CHANGELOG.md` has the steps for the other moments of a stop.
//!
//! Assumed: a Unix system, a local disk, and no other writer than `phsh` runs. The lock does not stop
//! an editor or another program. Nothing is flushed to the disk, so a power cut can lose lines.

use std::fmt::Display;
use std::io::{Read as _, Write as _};
use std::path::{Path, PathBuf};
use std::time::Duration;

use serde_json::Value;

use crate::Error;

/// The start of each line: our format and its version.
const LINE: &str = "{\"phsh_record\": 1, ";

/// The real path, also for a file which does not exist yet.
fn place(path: &Path) -> Option<PathBuf> {
    path.canonicalize().ok().or_else(|| {
        let path = std::path::absolute(path).ok()?;
        Some(path.parent()?.canonicalize().ok()?.join(path.file_name()?))
    })
}

/// Whether two paths are one file, also through a link or another spelling.
pub fn same_file(a: &Path, b: &Path) -> bool {
    #[cfg(unix)]
    {
        use std::os::unix::fs::MetadataExt;
        let id = |path| std::fs::metadata(path).ok().map(|m| (m.dev(), m.ino()));
        if let (Some(a), Some(b)) = (id(a), id(b)) {
            return a == b;
        }
    }
    place(a).is_some_and(|a| Some(a) == place(b))
}

/// Exit code 2, for a record which is a file of this run.
pub fn alias() -> Error {
    Error::new(2, "the file of PHSH_RECORD is also the result, an input or the plan, or in the private folder")
}

/// Refuses a record which is one of `inputs` or lies in the private `folder` of the run.
pub fn apart(record: &Path, inputs: &[&Path], folder: &Path) -> Result<(), Error> {
    let inside = place(record).is_some_and(|p| p.ancestors().any(|a| same_file(a, folder)));
    if inside || inputs.iter().any(|input| same_file(record, input)) {
        return Err(alias());
    }
    Ok(())
}

fn cannot(record: &Path, why: impl Display) -> Error {
    Error::new(5, format!("cannot write the record {}: {why}", record.display()))
}

/// The folder `<record>.lock`. Dropping it removes it.
struct Lock(PathBuf);

impl Lock {
    /// Waits up to about 5 seconds for a run which holds the record. Code 5 after that.
    fn new(record: &Path) -> Result<Self, Error> {
        let mut path = place(record).ok_or_else(|| cannot(record, "its folder does not exist"))?.into_os_string();
        path.push(".lock");
        let path = PathBuf::from(path);
        for _ in 0..500 {
            match std::fs::create_dir(&path) {
                Ok(()) => return Ok(Lock(path)),
                Err(e) if e.kind() == std::io::ErrorKind::AlreadyExists => {
                    std::thread::sleep(Duration::from_millis(10));
                }
                Err(e) => return Err(cannot(record, e)),
            }
        }
        let why = "another run holds it, or one was stopped: when no phsh runs, remove the folder";
        Err(cannot(record, format!("{why} {}", path.display())))
    }
}

impl Drop for Lock {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir(&self.0);
    }
}

/// Code 5 unless `record` still names the open file `held`, a regular file with one name.
#[cfg(unix)]
fn held_by_name(record: &Path, held: &std::fs::File) -> Result<(), Error> {
    use std::os::unix::fs::MetadataExt;
    let open = held.metadata().map_err(|e| cannot(record, e))?;
    let name = std::fs::symlink_metadata(record).map_err(|e| cannot(record, e))?;
    if !name.is_file() {
        return Err(cannot(record, "it is not a regular file"));
    }
    // the lock is beside one name, another name of the file would have another lock
    if name.nlink() > 1 {
        return Err(cannot(record, "it has a second name, a hard link"));
    }
    if (name.dev(), name.ino()) != (open.dev(), open.ino()) {
        return Err(cannot(record, "another file took its name while it was used"));
    }
    Ok(())
}

/// Never reached: [`add`] refuses every record on such a system.
#[cfg(not(unix))]
fn held_by_name(_: &Path, _: &std::fs::File) -> Result<(), Error> {
    Ok(())
}

/// The number of lines of a record, if all are ours, complete and numbered from 1.
fn count(bytes: &[u8]) -> Result<u64, String> {
    const KEPT: &str = "phsh does not change it: move it away or name another file in PHSH_RECORD";
    let text = std::str::from_utf8(bytes).map_err(|_| format!("it is not text. {KEPT}"))?;
    if !text.is_empty() && !text.ends_with('\n') {
        let why = "its last line is not complete, a write did not finish";
        return Err(format!("{why}. When no phsh runs, keep a copy, then remove that line or move the file away"));
    }
    let mut count = 0;
    for line in text.split_terminator('\n') {
        count += 1;
        let value = line.starts_with(LINE).then(|| serde_json::from_str::<Value>(line).ok()).flatten();
        if value.and_then(|v| v["number"].as_u64()) != Some(count) {
            return Err(format!("line {count} is not line {count} of a record of phsh. {KEPT}"));
        }
    }
    Ok(count)
}

/// Checks the record and, with a `line` (a JSON object), adds it with the next number. Returns the number
/// of lines. A record which does not exist has none. An existing record must begin with our first line,
/// so an empty file is refused. Code 2 if it is one of `inputs`. Code 5 if it is not a record of `phsh`,
/// its name changes, or another run holds it. A write which fails can leave an incomplete line or an
/// empty new file, which the next run refuses.
pub fn add(record: &Path, inputs: &[&Path], line: Option<Value>) -> Result<u64, Error> {
    if !cfg!(unix) {
        return Err(cannot(record, "on this system phsh cannot tell whether two names are one file"));
    }
    let _lock = Lock::new(record)?;
    // look before the file is opened: to open a pipe or a device can block or act
    let existed = match std::fs::symlink_metadata(record) {
        Ok(kind) if kind.is_file() => true,
        Ok(_) => return Err(cannot(record, "it is not a regular file")),
        Err(e) if e.kind() == std::io::ErrorKind::NotFound => false,
        Err(e) => return Err(cannot(record, e)),
    };
    if !existed && line.is_none() {
        return Ok(0);
    }
    let mut options = std::fs::OpenOptions::new();
    let file = options.read(true).append(true).create(line.is_some()).open(record);
    let mut file = file.map_err(|e| cannot(record, e))?;
    held_by_name(record, &file)?;
    if inputs.iter().any(|input| same_file(record, input)) {
        return Err(alias());
    }
    let mut bytes = Vec::new();
    file.read_to_end(&mut bytes).map_err(|e| cannot(record, e))?;
    if existed && bytes.is_empty() {
        return Err(cannot(record, "it is empty. When no phsh runs, remove it, then phsh starts a new one"));
    }
    let count = count(&bytes).map_err(|why| cannot(record, why))?;
    let Some(mut line) = line else { return Ok(count) };
    line["number"] = (count + 1).into();
    // one write of the whole line
    let text = format!("{LINE}{}\n", &line.to_string()[1..]);
    file.write_all(text.as_bytes()).map_err(|e| cannot(record, format!("the line may be written in part: {e}")))?;
    held_by_name(record, &file)?;
    Ok(count + 1)
}

#[cfg(all(test, unix))]
mod tests {
    use super::held_by_name;

    #[test]
    fn another_file_under_the_name_is_seen() {
        let folder = std::env::temp_dir().join(format!("phsh-test-held-{}", std::process::id()));
        std::fs::create_dir_all(&folder).unwrap();
        let (record, other) = (folder.join("record"), folder.join("other"));
        std::fs::write(&record, "one").unwrap();
        std::fs::write(&other, "two").unwrap();
        let held = std::fs::File::open(&record).unwrap();
        assert!(held_by_name(&record, &held).is_ok());
        std::fs::rename(&other, &record).unwrap();
        let error = held_by_name(&record, &held).unwrap_err();
        std::fs::remove_dir_all(&folder).unwrap();
        assert!(error.code == 5 && error.message.contains("took its name"), "{}", error.message);
    }
}
