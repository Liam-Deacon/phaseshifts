//! One evaluation of a search: tables for the positions of the trial, then the LEED program.

use std::ffi::OsString;
use std::io::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{Instant, SystemTime, UNIX_EPOCH};

use phsh_job::{encode_request, encode_response, prepare, ResponseV1, HARTREE_EV};
use serde_json::json;

use crate::{cleed, plan, read_file, sha256, tables, write_bytes, write_file, Error};

/// The environment of one evaluation.
pub struct Settings {
    /// `PHSH_PLAN`, the file of `phsh seal`.
    pub plan: PathBuf,
    /// `PHASESHIFTS_LEED`, the LEED program.
    pub leed: OsString,
    /// `PHSH_RECORD`, a file which gets one line of JSON for each evaluation.
    pub record: Option<PathBuf>,
}

/// A new folder which only the owner can read. It is removed with all files when it is dropped.
struct Folder(PathBuf);

impl Folder {
    fn new(beside: &Path) -> Result<Self, Error> {
        let parent = beside.parent().filter(|p| !p.as_os_str().is_empty()).unwrap_or(Path::new("."));
        let nanos = SystemTime::now().duration_since(UNIX_EPOCH).map_or(0, |d| d.as_nanos());
        let cannot = |e| Error::new(5, format!("cannot make a folder in {}: {e}", parent.display()));
        let path = parent.canonicalize().map_err(cannot)?.join(format!(".phsh-{}-{nanos}", std::process::id()));
        let mut builder = std::fs::DirBuilder::new();
        #[cfg(unix)]
        std::os::unix::fs::DirBuilderExt::mode(&mut builder, 0o700);
        builder.create(&path).map_err(cannot)?;
        Ok(Folder(path))
    }
}

impl Drop for Folder {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// The largest change of a phase from `start` to `trial`, without steps of π: rad, atom, l and the
/// energy against the vacuum in eV.
fn largest_change(start: &ResponseV1, trial: &ResponseV1) -> serde_json::Value {
    let columns = trial.request.l_max as usize + 1;
    let (mut largest, mut at) = (0.0, (0, 0));
    for (site, (a, b)) in start.sites.iter().zip(&trial.sites).enumerate() {
        for (i, (p, q)) in a.phases.iter().zip(&b.phases).enumerate() {
            let d = q.mean - p.mean;
            let d = (d - std::f64::consts::PI * (d / std::f64::consts::PI).round()).abs();
            if d > largest {
                (largest, at) = (d, (site, i));
            }
        }
    }
    let energy = trial.energies[at.1 / columns] * HARTREE_EV + trial.request.energies.vr;
    json!({"rad": largest, "atom": tables::names(trial)[at.0], "l": at.1 % columns, "energy_eV": energy})
}

/// Writes all tables of a response into a folder and returns their names and SHA-256.
pub fn write_tables(response: &ResponseV1, folder: &Path) -> Result<serde_json::Map<String, serde_json::Value>, Error> {
    let mut hashes = serde_json::Map::new();
    for (site, name) in tables::names(response).iter().enumerate() {
        let table = tables::of(response, site)?;
        write_file(&folder.join(format!("{name}.phs")), table.as_bytes())?;
        hashes.insert(name.clone(), sha256(table.as_bytes()).into());
    }
    Ok(hashes)
}

fn add_line(record: &Path, mut line: serde_json::Value) -> Result<(), Error> {
    let cannot = |e| Error::new(5, format!("cannot write {}: {e}", record.display()));
    let old = std::fs::read_to_string(record).unwrap_or_default();
    line["number"] = (old.lines().count() + 1).into();
    let mut file = std::fs::OpenOptions::new().create(true).append(true).open(record).map_err(cannot)?;
    // one write, so that lines of two processes do not mix
    file.write_all(format!("{line}\n").as_bytes()).map_err(cannot)
}

/// Removes the old result. After an error there must be no file which a search could take for the
/// result of this trial. A file which is also an input is not touched.
pub fn remove_old(out: &Path, inputs: &[&Path]) -> Result<(), Error> {
    let real = |p: &Path| p.canonicalize().ok();
    if inputs.iter().any(|p| *p == out || (real(p).is_some() && real(p) == real(out))) {
        return Err(Error::new(2, "the file of -o is also an input"));
    }
    match std::fs::remove_file(out) {
        Err(e) if e.kind() != std::io::ErrorKind::NotFound => {
            Err(Error::new(5, format!("cannot remove the old {}: {e}", out.display())))
        }
        _ => Ok(()),
    }
}

/// One evaluation: the files of `-b` and `-i`, the result of the LEED program at `-o`. The caller
/// calls [`remove_old`] first.
pub fn evaluate(bulk_file: &Path, over_file: &Path, out: &Path, settings: &Settings) -> Result<(), Error> {
    let time = Instant::now();
    let (bulk_text, over_text) = (read_file(bulk_file)?, read_file(over_file)?);
    let sealed = plan::read(&read_file(&settings.plan)?)?;
    let bulk = cleed::read_bulk(&bulk_text)?;
    let overlayer = cleed::read_overlayer(&over_text)?;
    if let Some(field) = plan::differs(&sealed, &bulk, &overlayer) {
        return Err(Error::new(3, format!("other input than the plan: {field}")));
    }
    let positions: Vec<[f64; 3]> = overlayer.iter().map(|a| a.position).collect();
    let prepared = prepare(&sealed)?;
    let response = prepared.evaluate(&positions)?;

    let folder = Folder::new(out)?;
    let dir = &folder.0;
    let hashes = write_tables(&response, dir)?;
    write_file(&dir.join("bulk"), &write_bytes(&cleed::rename(&bulk_text, "pb", 'B')))?;
    write_file(&dir.join("surface"), &write_bytes(&cleed::rename(&over_text, "po", 'O')))?;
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
        // no code: stopped by a signal
        return Err(Error::new(status.code().unwrap_or(4), format!("the LEED program failed ({status})")));
    }
    let bytes = std::fs::read(&result).ok().filter(|b| !b.is_empty());
    let bytes = bytes.ok_or_else(|| Error::new(1, "the LEED program ended with 0 but wrote no result"))?;
    // the change against the start needs one more evaluation, only for the record
    let line = match &settings.record {
        Some(_) => {
            let start: Vec<[f64; 3]> = sealed.overlayer.iter().map(|s| s.position).collect();
            Some(json!({
                "positions": positions,
                "request_sha256": sha256(&encode_request(&response.request)),
                "response_sha256": sha256(&encode_response(&response)),
                "tables_sha256": hashes,
                "result_sha256": sha256(&bytes),
                "largest_change": largest_change(&prepared.evaluate(&start)?, &response),
            }))
        }
        None => None,
    };
    std::fs::rename(&result, out).map_err(|e| Error::new(5, format!("cannot write {}: {e}", out.display())))?;
    drop(folder);
    if let (Some(record), Some(mut line)) = (&settings.record, line) {
        line["seconds"] = time.elapsed().as_secs_f64().into();
        add_line(record, line).inspect_err(|_| {
            let _ = std::fs::remove_file(out);
        })?;
    }
    Ok(())
}
