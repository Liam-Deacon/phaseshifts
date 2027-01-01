//! The middle of one evaluation: the plan and CLEED's files in, tables, files and numbers out. `phsh` and the web page use it. Nothing
//! here, and nothing which it calls, touches files, processes, variables or a clock.

use phsh_job::{encode_request, encode_response, prepare, EnergiesV1, PreparedV1, ResponseV1, HARTREE_EV};
use serde_json::{json, Value};

use crate::{cleed, plan, sha256, tables, Error};

/// What the LEED program needs for one trial.
pub struct Trial {
    /// Name and text of each table, `B0`, ..., then `O0`, ... The file of a table is `<name>.phs`.
    pub tables: Vec<(String, String)>,
    /// The bytes of `-b`, with the names of the tables.
    pub bulk: Vec<u8>,
    /// The bytes of `-i`, with the names of the tables.
    pub surface: Vec<u8>,
    positions: Vec<[f64; 3]>,
    prepared: PreparedV1,
    response: ResponseV1,
}

/// One trial. `plan` is the text of the plan file, which is UTF-8. `bulk` and `overlayer` are the bytes of
/// the files of `-b` and `-i` as they are, see [`crate::cleed`]. A caller must not decode them.
pub fn trial(plan: &str, bulk: &[u8], overlayer: &[u8]) -> Result<Trial, Error> {
    let (sealed, given) = (plan::read(plan)?, plan::vectors(plan)?);
    let read = cleed::read_bulk(bulk)?;
    let atoms = cleed::read_overlayer(overlayer)?;
    if let Some(field) = plan::differs(&sealed, given, &read, &atoms) {
        return Err(Error::new(3, format!("other input than the plan: {field}")));
    }
    let positions: Vec<[f64; 3]> = atoms.iter().map(|a| a.position).collect();
    let prepared = prepare(&sealed)?;
    let response = prepared.evaluate(&positions)?;
    Ok(Trial {
        tables: tables::all(&response)?,
        bulk: cleed::rename(bulk, "pb", 'B'),
        surface: cleed::rename(overlayer, "po", 'O'),
        positions,
        prepared,
        response,
    })
}

impl Trial {
    /// The energies of the plan, which the result of the LEED program must have, see
    /// [`crate::result::complete`].
    pub fn energies(&self) -> &EnergiesV1 {
        &self.prepared.request().energies
    }

    /// The numbers of the line of the record, all but the hash of the result and the time. The largest
    /// change is against the start, so this costs one more evaluation.
    pub fn numbers(&self) -> Result<Value, Error> {
        let start: Vec<[f64; 3]> = self.prepared.request().overlayer.iter().map(|s| s.position).collect();
        Ok(json!({
            "positions": self.positions,
            "request_sha256": sha256(&encode_request(&self.response.request)),
            "response_sha256": sha256(&encode_response(&self.response)),
            "tables_sha256": tables::hashes(&self.tables),
            "largest_change": largest_change(&self.prepared.evaluate(&start)?, &self.response),
            // the sums of the numbers of the core, 0 without a warning
            "warnings": {"bulk": self.response.bulk_warnings, "slab": self.response.slab_warnings},
        }))
    }
}

/// The largest change of a phase from `start` to `trial`, without steps of π: rad, atom, l and the
/// energy against the vacuum in eV.
fn largest_change(start: &ResponseV1, trial: &ResponseV1) -> Value {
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
