//! One evaluation of a search: tables for the positions of the trial, then the LEED program.

use std::ffi::OsString;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::Instant;

use crate::{read_file, read_text, record, result, sha256, trial, write_file, Error};

/// The environment of one evaluation.
pub struct Settings {
    /// `PHSH_PLAN`, the file of `phsh seal`.
    pub plan: PathBuf,
    /// `PHASESHIFTS_LEED`, the LEED program.
    pub leed: OsString,
    /// `PHSH_RECORD`, a file which gets one line of JSON for each evaluation.
    pub record: Option<PathBuf>,
}

/// The private folder `<out>.phsh` of one evaluation, which only the owner can read. Only one run can
/// make it, so it is also the claim on the result. Dropping it removes it with all files.
pub struct Claim(PathBuf);

impl Claim {
    /// Makes the folder beside the result `out`. Call it before the old result is removed. Code 5 if
    /// the folder exists or cannot be made.
    pub fn new(out: &Path) -> Result<Self, Error> {
        let cannot = |e| Error::new(5, format!("cannot make a folder for {}: {e}", out.display()));
        let mut path = std::path::absolute(out).map_err(cannot)?.into_os_string();
        path.push(".phsh");
        let path = PathBuf::from(path);
        let mut builder = std::fs::DirBuilder::new();
        #[cfg(unix)]
        std::os::unix::fs::DirBuilderExt::mode(&mut builder, 0o700);
        builder.create(&path).map_err(|e| match e.kind() {
            std::io::ErrorKind::AlreadyExists => Error::new(
                5,
                format!(
                    "another run works on this result, or one was stopped. When no phsh and no LEED program of it \
                     runs, move the folder {} to another name, do not just delete it: it can hold the result of a \
                     line in the record",
                    path.display()
                ),
            ),
            _ => cannot(e),
        })?;
        Ok(Claim(path))
    }
}

impl Drop for Claim {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// Writes each table into a folder as `<name>.phs`.
pub fn write_tables(tables: &[(String, String)], folder: &Path) -> Result<(), Error> {
    tables.iter().try_for_each(|(name, table)| write_file(&folder.join(format!("{name}.phs")), table.as_bytes()))
}

/// Removes the old result. After an error there must be no file which a search could take for the
/// result of this trial. A file which is also an input, the plan or the LEED program is not touched.
pub fn remove_old(out: &Path, inputs: &[&Path]) -> Result<(), Error> {
    if inputs.iter().any(|p| *p == out || record::same_file(p, out)) {
        return Err(Error::new(2, "the file of -o is also an input, the plan or the LEED program"));
    }
    match std::fs::remove_file(out) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
            Err(Error::new(5, format!("cannot remove the old {}: {e}", out.display())))
        }
        _ => Ok(()),
    }
}

/// One evaluation: the files of `-b` and `-i`, the result of the LEED program at `-o`. The caller
/// makes the `claim` on `out`, then calls [`remove_old`], and holds the claim until this returns.
pub fn evaluate(
    bulk_file: &Path,
    over_file: &Path,
    out: &Path,
    settings: &Settings,
    claim: &Claim,
) -> Result<(), Error> {
    let time = Instant::now();
    // a record which cannot be used is refused before the LEED program runs
    if let Some(record) = &settings.record {
        record::apart(record, &[bulk_file, over_file, &settings.plan], &claim.0)?;
        record::add(record, &[bulk_file, over_file, &settings.plan], None)?;
    }
    let (bulk, over) = (read_file(bulk_file)?, read_file(over_file)?);
    let trial = trial::trial(&read_text(&settings.plan)?, &bulk, &over)?;

    let dir = &claim.0;
    write_tables(&trial.tables, dir)?;
    write_file(&dir.join("bulk"), &trial.bulk)?;
    write_file(&dir.join("surface"), &trial.surface)?;
    let result = dir.join("result");
    // a relative program is meant from the folder of the caller, not from the private one
    let mut leed = PathBuf::from(&settings.leed);
    if leed.components().count() > 1 {
        leed = std::path::absolute(&leed).map_err(|e| Error::new(127, e.to_string()))?;
    }
    let status = Command::new(&leed)
        .arg("-b")
        .arg(dir.join("bulk"))
        .arg("-i")
        .arg(dir.join("surface"))
        .arg("-o")
        .arg(&result)
        .current_dir(dir)
        .env("CLEED_PHASE", dir)
        .status()
        .map_err(|e| {
            let code = if e.kind() == std::io::ErrorKind::NotFound { 127 } else { 126 };
            Error::new(code, format!("cannot start {}: {e}", leed.display()))
        })?;
    if !status.success() {
        // Exit 6 is reserved for a geometry forbidden by phsh, not a failed LEED calculation.
        let code = match status.code() {
            Some(6) | None => 4,
            Some(code) => code,
        };
        return Err(Error::new(code, format!("the LEED program failed ({status})")));
    }
    let bytes = std::fs::read(&result).ok().filter(|b| !b.is_empty());
    let bytes = bytes.ok_or_else(|| Error::new(1, "the LEED program ended with 0 but wrote no result"))?;
    result::complete(&bytes, trial.energies()).map_err(|why| {
        Error::new(1, format!("the result of the LEED program is not complete or not as planned: {why}"))
    })?;
    // the numbers need one more evaluation, only for the record
    let line = match &settings.record {
        Some(_) => {
            let mut line = trial.numbers()?;
            line["result_sha256"] = sha256(&bytes).into();
            Some(line)
        }
        None => None,
    };
    // the line first: a record which cannot be written leaves no result
    let mut number = None;
    if let (Some(record), Some(mut line)) = (&settings.record, line) {
        line["seconds"] = time.elapsed().as_secs_f64().into();
        number = Some(record::add(record, &[bulk_file, over_file, &settings.plan], Some(line))?);
        // a new record can be the file of -o in another spelling
        if record::same_file(record, out) {
            return Err(record::alias());
        }
    }
    std::fs::rename(&result, out).map_err(|e| {
        let left = number.map(|n| format!(", so line {n} of the record has no result")).unwrap_or_default();
        Error::new(5, format!("cannot write {}: {e}{left}", out.display()))
    })?;
    Ok(())
}
