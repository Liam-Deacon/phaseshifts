//! `phsh seal`, `phsh run` and `phsh check`: the commands without a LEED program.

use std::path::Path;

use phsh_job::{encode_request, encode_response, prepare, seal as seal_request, RequestV1, ResponseV1, Warning};
use serde_json::{json, Value};

use crate::eval::write_tables;
use crate::{cleed, plan, read_file, read_text, sha256, tables, write_file, Error, CORE_VERSION, VERSION};

/// The warnings of the core for people, one line for each. A search does not print them, its record has the
/// numbers.
fn print_warnings(response: &ResponseV1) {
    for (part, sum) in [("bulk", response.bulk_warnings), ("slab", response.slab_warnings)] {
        for warning in Warning::ALL.iter().filter(|w| sum & **w as u32 != 0) {
            eprintln!("phsh: warning: {part}: {warning}");
        }
    }
}

/// Reads `atoms.json` and CLEED's files and writes the plan. The start structure is evaluated once,
/// so that a structure which no trial could calculate is refused here.
pub fn seal(atoms: &Path, bulk_file: &Path, over_file: &Path, out: &Path) -> Result<(), Error> {
    let atoms =
        std::fs::read_to_string(atoms).map_err(|e| Error::new(2, format!("cannot read {}: {e}", atoms.display())))?;
    let bulk = cleed::read_bulk(&read_file(bulk_file)?)?;
    let overlayer = cleed::read_overlayer(&read_file(over_file)?)?;
    let (request, depth) = plan::request(&atoms, &bulk, &overlayer)?;
    let sealed = seal_request(&request)?;
    let start: Vec<[f64; 3]> = sealed.overlayer.iter().map(|s| s.position).collect();
    let response = prepare(&sealed)?.evaluate(&start)?;
    print_warnings(&response);
    // an lm: which no table could have is refused here too
    tables::of(&response, 0)?;
    write_file(out, plan::write_with(&sealed, depth, bulk.vectors).as_bytes())
}

/// The positions of a trial: those of the file of `-i`, or the start positions of the plan.
fn positions(sealed: &RequestV1, over_file: Option<&Path>) -> Result<Vec<[f64; 3]>, Error> {
    let Some(file) = over_file else {
        return Ok(sealed.overlayer.iter().map(|s| s.position).collect());
    };
    let atoms = cleed::read_overlayer(&read_file(file)?)?;
    let names = atoms.iter().map(|a| &a.name);
    if !names.eq(sealed.overlayer.iter().map(|s| &s.label)) {
        return Err(Error::new(3, "other input than the plan: po atoms"));
    }
    Ok(atoms.iter().map(|a| a.position).collect())
}

/// Writes the tables, `request.bin`, `response.bin` and `record.json` into a new folder.
pub fn run(plan_file: &Path, over_file: Option<&Path>, out: &Path) -> Result<(), Error> {
    let sealed = plan::read(&read_text(plan_file)?)?;
    let response = prepare(&sealed)?.evaluate(&positions(&sealed, over_file)?)?;
    print_warnings(&response);
    std::fs::create_dir(out).map_err(|e| Error::new(5, format!("cannot make {}: {e}", out.display())))?;
    let write = || {
        let (request, answer) = (encode_request(&response.request), encode_response(&response));
        write_file(&out.join("request.bin"), &request)?;
        write_file(&out.join("response.bin"), &answer)?;
        let tables = tables::all(&response)?;
        write_tables(&tables, out)?;
        let record = json!({
            "program": VERSION,
            "core": CORE_VERSION,
            "request_sha256": sha256(&request),
            "response_sha256": sha256(&answer),
            "tables_sha256": tables::hashes(&tables),
        });
        write_file(&out.join("record.json"), format!("{record:#}\n").as_bytes())
    };
    write().inspect_err(|_: &Error| {
        let _ = std::fs::remove_dir_all(out);
    })
}

/// Takes the next `n` bytes.
fn take<'a>(bytes: &mut &'a [u8], n: usize) -> Option<&'a [u8]> {
    let (head, tail) = bytes.split_at_checked(n)?;
    *bytes = tail;
    Some(head)
}

fn int(bytes: &mut &[u8]) -> Option<usize> {
    Some(u32::from_be_bytes(take(bytes, 4)?.try_into().ok()?) as usize)
}

/// The bits of `n` floats.
fn floats(bytes: &mut &[u8], n: usize) -> Option<Vec<u64>> {
    let all = take(bytes, n.checked_mul(8)?)?;
    Some(all.chunks(8).map(|c| u64::from_be_bytes(c.try_into().unwrap_or_default())).collect())
}

/// The request of a response, the bits of its energies and, for each row, of its mean phases.
type Decoded<'a> = (&'a [u8], Vec<u64>, Vec<Vec<u64>>);

/// The layout is in the documentation of `phsh-job`.
fn decode(mut b: &[u8]) -> Option<Decoded<'_>> {
    let b = &mut b;
    if take(b, 4)? != b"PSR1" {
        return None;
    }
    let length = int(b)?;
    let request = take(b, length)?;
    take(b, 8)?; // the constant, which the request has too
    let count = int(b)?;
    let energies = floats(b, count)?;
    let mut rows = Vec::new();
    for _ in 0..int(b)? {
        take(b, 24)?; // step, coherence, error
        let count = int(b)?;
        // up, down, mean, coherence, error, mesh_error
        rows.push(floats(b, count.checked_mul(6)?)?.chunks(6).map(|p| p[2]).collect());
    }
    // the warnings of the bulk and the slab, which a file from before them does not have
    matches!(b.len(), 0 | 8).then_some((request, energies, rows))
}

/// Reads the tables of a folder of [`run`] again and compares them with `response.bin`, and all
/// files with the SHA-256 of `record.json`.
pub fn check(dir: &Path) -> Result<(), Error> {
    let file = |name: &str| {
        let path = dir.join(name);
        std::fs::read(&path).map_err(|e| Error::new(2, format!("cannot read {}: {e}", path.display())))
    };
    let bad = |what: &str| Error::new(4, format!("check failed: {what}"));
    let record: Value = serde_json::from_slice(&file("record.json")?).map_err(|_| bad("record.json"))?;
    let (request, response) = (file("request.bin")?, file("response.bin")?);
    for (name, bytes) in [("request", &request), ("response", &response)] {
        if record[format!("{name}_sha256")] != sha256(bytes) {
            return Err(bad(&format!("{name}.bin")));
        }
    }
    let (echo, energies, rows) = decode(&response).ok_or_else(|| bad("response.bin"))?;
    if echo != request {
        return Err(bad("the request in response.bin is not request.bin"));
    }
    let hashes = record["tables_sha256"].as_object().filter(|h| h.len() == rows.len());
    let hashes = hashes.ok_or_else(|| bad("the number of tables in record.json"))?;
    // the rows of a response are the bulk rows, then the overlayer rows
    let bulk = hashes.keys().filter(|name| name.starts_with('B')).count();
    for (i, row) in rows.iter().enumerate() {
        let name = if i < bulk { format!("B{i}") } else { format!("O{}", i - bulk) };
        let table = file(&format!("{name}.phs"))?;
        let numbers = |bits: &[u64]| bits.iter().map(|x| f64::from_bits(*x)).collect::<Vec<_>>();
        let same = hashes.get(&name).is_some_and(|hash| *hash == sha256(&table))
            && table == tables::text(&numbers(&energies), &numbers(row))?.into_bytes();
        if !same {
            return Err(bad(&format!("{name}.phs")));
        }
    }
    Ok(())
}
