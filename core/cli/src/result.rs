//! Is the result of the LEED program complete? The format is the one of the manual page `*.res`.
//!
//! Of the beams only the shape of the list is checked: as many lines `#bi` as `#bn` says, numbered
//! from 0, with numbers for h, k and the set. The plan has no list of beams, so a result with other
//! beams than the intended ones is accepted.

use phsh_job::EnergiesV1;

/// Energies are printed with two decimals: half of the last digit in eV, and room for rounding.
const PRINTED_EV: f64 = 0.005 + 1e-6;

/// Checks the bytes of a result: one line `#bn` and its lines `#bi`, then one line for each energy of
/// the plan (eV), in order, with one finite intensity for each beam. A line `#en`, if there is one,
/// must agree with the plan. The step of the plan must be above 0.01 eV, else one printed energy
/// could stand for two of the plan. The error says what is wrong.
pub fn complete(bytes: &[u8], plan: &EnergiesV1) -> Result<(), String> {
    if plan.step <= 2.0 * PRINTED_EV {
        return Err(format!(
            "es: {} eV: energies are printed with two decimals, so a step of 0.01 eV or less cannot be checked",
            plan.step
        ));
    }
    let text = std::str::from_utf8(bytes).map_err(|_| "it is not text")?;
    if !text.ends_with('\n') {
        return Err("the last line is cut".into());
    }
    let finite = |s: &str| s.parse::<f64>().ok().filter(|x| x.is_finite());
    let at = |i: u32| plan.start + f64::from(i) * plan.step;
    let last = at(plan.count.saturating_sub(1));
    let (mut en, mut beams, mut listed, mut found) = (None, None, 0_usize, 0_u32);
    for (number, line) in (1..).zip(text.lines()) {
        let bad = |what: String| Err(format!("line {number}: {what}"));
        let mut words = line.split_whitespace();
        match words.next() {
            Some("#en") => {
                let values: Option<Vec<f64>> = words.map(finite).collect();
                let four = values.and_then(|v| <[f64; 4]>::try_from(v).ok());
                if en.is_some() || found > 0 || four.is_none() {
                    return bad("only one line #en n ei ef es is allowed, above the data".into());
                }
                en = four;
            }
            Some("#bn") => {
                let n = words.next().and_then(|s| s.parse::<usize>().ok()).filter(|n| *n > 0);
                if beams.is_some() || found > 0 || n.is_none() || words.next().is_some() {
                    return bad("one line #bn with the number of beams is needed, above the data".into());
                }
                beams = n;
            }
            Some("#bi") => {
                let w: Vec<&str> = words.collect();
                let fits = matches!(w[..], [i, h, k, set] if i.parse() == Ok(listed)
                    && finite(h).is_some() && finite(k).is_some() && set.parse::<u32>().is_ok());
                if found > 0 || !fits {
                    return bad(format!("not the line #bi of beam {listed}"));
                }
                listed += 1;
            }
            Some(word) if word.starts_with('#') => {}
            first => {
                if beams != Some(listed) {
                    return bad("data without #bn and one line #bi for each of its beams".into());
                }
                let Some(energy) = first.and_then(finite) else { return bad("no energy".into()) };
                if (energy - at(found)).abs() > PRINTED_EV {
                    return bad(format!("{energy:.2} eV where the plan has {:.2} eV", at(found)));
                }
                if found == plan.count {
                    // seen with cleed_nsym. Its limit is not documented, so no tolerance and no advice
                    return bad(format!(
                        "{energy:.2} eV is above the last energy of the plan, {last:.2} eV. cleed_nsym can write \
                         an energy above ef: if ef: is just below a step. phsh does not accept such a result"
                    ));
                }
                let values: Vec<Option<f64>> = words.map(finite).collect();
                if values.len() != listed || values.contains(&None) {
                    return bad(format!("not one finite number for each of the {listed} beams"));
                }
                found += 1;
            }
        }
    }
    if found != plan.count {
        return Err(format!("{found} energies, the plan has {}", plan.count));
    }
    if let Some([n, ei, ef, es]) = en {
        // printed with six decimals. ef is the upper limit, so one more step lies above it
        let near = |a: f64, b: f64| (a - b).abs() <= 1e-6;
        let limit = last - 1e-6 * (1.0 + plan.step) <= ef && ef < at(plan.count);
        if n != f64::from(plan.count) || !near(ei, plan.start) || !near(es, plan.step) || !limit {
            return Err(format!(
                "the line #en {n} {ei} {ef} {es} does not agree with the plan: {} energies from {} eV, step {} eV",
                plan.count, plan.start, plan.step
            ));
        }
    }
    Ok(())
}
