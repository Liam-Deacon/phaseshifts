//! CLEED's phase shift files, one for each row of the request: `B0.phs`, ..., `O0.phs`, ...

use phsh_job::ResponseV1;

use crate::{sha256, unsupported, Error};

/// CLEED reads so many characters of a line. It sets the phases of the rest to 0 with a warning
/// and goes on, so no line may be longer.
const LINE: usize = 255;

/// The names of the tables, `B0`, `B1`, ... for the bulk rows and `O0`, ... for the overlayer rows,
/// in the order of the sites of a response.
pub fn names(response: &ResponseV1) -> Vec<String> {
    let r = &response.request;
    let bulk = (0..r.bulk.len()).map(|i| format!("B{i}"));
    bulk.chain((0..r.overlayer.len()).map(|i| format!("O{i}"))).collect()
}

/// The phase shifts (rad) of one energy. With 17 significant digits, so that they are read back bit
/// for bit, if the line is short enough (up to l = 9). Else with as many decimals as fit.
fn line(phases: &[f64]) -> Option<String> {
    let join = |one: &dyn Fn(&f64) -> String| phases.iter().map(one).collect::<Vec<_>>().join(" ");
    let exact = join(&|p| format!("{p:.16e}"));
    if exact.len() <= LINE {
        return Some(exact);
    }
    // fewer than 4 decimals are not offered
    (4..=16).rev().map(|d| join(&|p| format!("{p:.d$}"))).find(|l| l.len() <= LINE)
}

/// The text of one table: energies inside the crystal (Hartree) and, for each energy, the phase
/// shifts (rad) for l = 0 to the largest l. `phases` has all l of the first energy, then of the
/// second one, and so on. No date.
pub fn text(energies: &[f64], phases: &[f64]) -> Result<String, Error> {
    let columns = (phases.len() / energies.len().max(1)).max(1);
    let mut out = format!("{} {} Hartree\n", energies.len(), columns - 1);
    for (energy, phases) in energies.iter().zip(phases.chunks(columns)) {
        let line = line(phases).ok_or_else(|| unsupported("lm: too large for a line of a CLEED table"))?;
        out.push_str(&format!("{energy:.16e}\n{line}\n"));
    }
    Ok(out)
}

/// The table of one site of a response, see [`text`].
pub fn of(response: &ResponseV1, site: usize) -> Result<String, Error> {
    let means: Vec<f64> = response.sites[site].phases.iter().map(|p| p.mean).collect();
    text(&response.energies, &means)
}

/// The name and the table of each site, in the order of [`names`].
pub fn all(response: &ResponseV1) -> Result<Vec<(String, String)>, Error> {
    names(response).into_iter().enumerate().map(|(site, name)| Ok((name, of(response, site)?))).collect()
}

/// The names of tables with their SHA-256.
pub fn hashes(tables: &[(String, String)]) -> serde_json::Map<String, serde_json::Value> {
    tables.iter().map(|(name, table)| (name.clone(), sha256(table.as_bytes()).into())).collect()
}
