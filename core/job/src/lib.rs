//! Phase shifts for one surface, calculated from the positions of its atoms.
//!
//! [`seal`] fixes the constant between the spheres of the bulk crystal, [`prepare`] makes what all
//! trials share, and [`PreparedV1::evaluate`] gives one table for each atom row of one trial. The
//! rows are the ones of `bulk`, then the ones of `overlayer`. A trial gets all its tables or a
//! [`FailureV1`].
//!
//! # Warnings of the core
//!
//! Three numbers of [`Warning`] stop the calculation, with the stage `bulk` or `slab`: `SlabNotBulk` with the
//! code `slab_not_bulk`, `ThinSlab` with `thin_slab` and `InnerError` with `inner_error`. With several of them
//! the code is the first one in this order, and the message has all. They are failures, never
//! [`FailureV1::forbidden`]. All other numbers are in [`ResponseV1::bulk_warnings`] and
//! [`ResponseV1::slab_warnings`], and nothing is printed.
//!
//! # Units and calculation
//!
//! A [`RequestV1`] has lengths in Å and energies in eV against the vacuum, with [`HARTREE_EV`] and
//! [`BOHR_ANGSTROM`]. Results are in Hartree and radian. The free atoms are neutral, with the
//! defaults of `phaseshifts-core`. The slab has the overlayer atoms and `repeats` copies of the
//! bulk along a3, and no overlapping spheres. Its potential zero is the constant of the bulk.
//! Bulk rows have the phases of the bulk potential, overlayer rows the ones of the slab. The
//! energies inside are E - vr, with one more energy below and one above. The wave number outside of
//! a sphere is sqrt(2E).
//!
//! # Bytes
//!
//! Integers are u32 or i32 and floats binary64, all big-endian. Text and lists start with their
//! length as u32. -0.0 in a request is written as 0.0, the results keep their bits.
//!
//! | Bytes of a request | Content |
//! |---|---|
//! | 4 | `PSQ1` |
//! | 9 floats | a1, a2, a3 |
//! | 4 i32 | m11, m12, m21, m22 |
//! | u32 | repeats |
//! | list of sites | bulk. A site is label (text), z (u32), position (3 floats), radius (float) |
//! | list of sites | overlayer |
//! | 2 floats, u32, float | start, step, count, vr |
//! | u32 | l_max |
//! | 1 byte | 0 without a constant, 1 with it |
//! | float, only after 1 | constant |
//!
//! | Bytes of a response | Content |
//! |---|---|
//! | 4 | `PSR1` |
//! | u32 and so many bytes | the request with the positions of this trial |
//! | float | constant |
//! | list of floats | energies inside |
//! | list of rows | A row is step, coherence, error (floats) and a list of phases |
//! | 6 floats for each phase | up, down, mean, coherence, error, mesh_error |
//! | 2 u32 | sums of the numbers of [`Warning`] for the bulk and for the slab |
//!
//! Responses from before 1st January 2027 have the same `PSR1` and end before the last two numbers. All
//! other bytes are at the same places. A reader knows the old form by its end behind the rows, then the
//! warnings are not known, which is not the same as 0. An old reader which wants the end there refuses the
//! new form.

#![warn(missing_docs)]
#![allow(clippy::neg_cmp_op_on_partial_ord)] // written so that NaN is an error

use phaseshifts::{crystal, free_atom, make_continuous, phases, Atom, AtomOptions, Crystal, CrystalOptions};
use phaseshifts::{Error, Fault, Options, Site, L_LIMIT};
use std::collections::BTreeSet;

pub use phaseshifts::{Phase, Warning};

/// eV in one Hartree, as in CLEED.
pub const HARTREE_EV: f64 = 27.2113962;
/// Å in one Bohr, as in CLEED.
pub const BOHR_ANGSTROM: f64 = 0.529177249;

/// The most atoms of a slab.
const ATOMS: u128 = 600;

/// One surface. Lengths in Å, energies in eV against the vacuum.
#[derive(Clone, Debug, PartialEq)]
pub struct RequestV1 {
    /// a1 and a2 in the surface plane (z = 0) and a3 into the bulk (z < 0, x and y are free), in Å.
    pub a: [[f64; 3]; 3],
    /// b1 = m11 a1 + m12 a2 and b2 = m21 a1 + m22 a2 of the overlayer, without unit.
    pub superstructure: [[i32; 2]; 2],
    /// Number of copies of the bulk atoms along a3 below the overlayer.
    pub repeats: u32,
    /// The atoms of one bulk cell.
    pub bulk: Vec<SiteV1>,
    /// The atoms of one cell of the superstructure above the bulk.
    pub overlayer: Vec<SiteV1>,
    /// Energies of the tables in eV.
    pub energies: EnergiesV1,
    /// Highest angular momentum of the tables.
    pub l_max: u32,
    /// Constant between the spheres of the bulk in Hartree, None before [`seal`].
    pub constant: Option<f64>,
}

/// One atom row.
#[derive(Clone, Debug, PartialEq)]
pub struct SiteV1 {
    /// 1 to 24 ASCII letters, digits or `_`. Rows with the same label stay separate.
    pub label: String,
    /// Nuclear charge, 1 to 103.
    pub z: u32,
    /// Cartesian coordinates in Å.
    pub position: [f64; 3],
    /// Muffin-tin radius in Å, above 0 and at most 5.
    pub radius: f64,
}

/// Energies `start`, `start + step` and so on, in eV against the vacuum.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct EnergiesV1 {
    /// First energy in eV, above 0.
    pub start: f64,
    /// Difference of two energies in eV, above 0.
    pub step: f64,
    /// Number of energies, 2 to 1000.
    pub count: u32,
    /// Real part of the inner potential in eV. The energy inside is E - vr.
    pub vr: f64,
}

/// The tables of one trial.
#[derive(Clone, Debug, PartialEq)]
pub struct ResponseV1 {
    /// The request with the positions of this trial (Å and eV).
    pub request: RequestV1,
    /// Constant between the spheres of the bulk in Hartree.
    pub constant: f64,
    /// Energies inside in Hartree, one more below and one above the requested ones.
    pub energies: Vec<f64>,
    /// The rows of `bulk`, then the ones of `overlayer`.
    pub sites: Vec<SiteResultV1>,
    /// Sum of the numbers of [`Warning`] for the bulk crystal, 0 without a warning. Without unit.
    pub bulk_warnings: u32,
    /// The same sum for the slab of this trial. Without unit.
    pub slab_warnings: u32,
}

/// The table of one atom row.
#[derive(Clone, Debug, PartialEq)]
pub struct SiteResultV1 {
    /// Largest change of a phase between two energies in rad, below π/4.
    pub step: f64,
    /// Smallest coherence of the two spins (without unit), at least 0.99.
    pub coherence: f64,
    /// Largest estimate of an error in rad, of [`Phase::error`] and [`Phase::mesh_error`].
    pub error: f64,
    /// Phases in rad. Energy number i and l are at index i (l_max + 1) + l.
    pub phases: Vec<Phase>,
}

/// Why there are no tables.
#[derive(Clone, Debug, PartialEq)]
pub struct FailureV1 {
    /// The reason, for programs.
    pub code: &'static str,
    /// `input`, `bulk`, `slab`, `atom` or `phase`.
    pub stage: &'static str,
    /// The rows which it is about, `B0` for the first bulk row and `O0` for the first overlayer row.
    pub ids: Vec<String>,
    /// Number of the error of the core, if there is one.
    pub core: Option<i32>,
    /// For people, no program reads it.
    pub message: String,
}

impl FailureV1 {
    /// True if the spheres of this trial overlap: the structure is not allowed, nothing went wrong.
    /// Without unit.
    pub fn forbidden(&self) -> bool {
        (self.code, self.stage) == ("overlap", "slab")
    }
}

fn refuse(code: &'static str, ids: Vec<String>, message: impl Into<String>) -> FailureV1 {
    FailureV1 { code, stage: "input", ids, core: None, message: message.into() }
}

fn core_error(stage: &'static str, ids: Vec<String>, error: Error) -> FailureV1 {
    FailureV1 { code: "core", stage, ids, core: Some(error as i32), message: error.to_string() }
}

/// A fault of [`crystal`]. `id` names a site of the list which was given to it.
fn crystal_fault(stage: &'static str, fault: Fault, id: impl Fn(usize) -> String) -> FailureV1 {
    let overlap = matches!(fault.error, Error::Overlap | Error::SamePlace);
    let mut ids = vec![];
    // for other errors these numbers are not sites
    if overlap || fault.error == Error::SphereRadius {
        ids.extend(fault.which.iter().filter(|i| **i >= 0).map(|i| id(*i as usize)));
        ids.dedup();
    }
    let code = if overlap { "overlap" } else { "core" };
    FailureV1 { code, stage, ids, core: Some(fault.error as i32), message: fault.to_string() }
}

/// The warnings which stop a calculation, and their codes.
const STOP: [(Warning, &str); 3] =
    [(Warning::SlabNotBulk, "slab_not_bulk"), (Warning::ThinSlab, "thin_slab"), (Warning::InnerError, "inner_error")];

/// The sum of the warnings of a crystal, if none of [`STOP`] is in it.
fn warnings(stage: &'static str, sum: i32) -> Result<u32, FailureV1> {
    let stop: Vec<_> = STOP.iter().filter(|(warning, _)| sum & *warning as i32 != 0).collect();
    let Some((_, code)) = stop.first() else { return Ok(sum as u32) };
    let message = stop.iter().map(|(warning, _)| warning.to_string()).collect::<Vec<_>>().join("; ");
    Err(FailureV1 { code, stage, ids: vec![], core: None, message })
}

/// All rows with their names.
fn rows(r: &RequestV1) -> impl Iterator<Item = (String, &SiteV1)> {
    let name = |letter: char| move |(i, site)| (format!("{letter}{i}"), site);
    r.bulk.iter().enumerate().map(name('B')).chain(r.overlayer.iter().enumerate().map(name('O')))
}

fn determinant(m: [[i32; 2]; 2]) -> i128 {
    let [[a, b], [c, d]] = m.map(|row| row.map(i128::from));
    a * d - b * c
}

/// All checks of the input which need no calculation, in the order of the codes.
fn check(r: &RequestV1) -> Result<(), FailureV1> {
    let finite = |x: &[f64]| x.iter().all(|x| x.is_finite());
    let bad_rows = |code, message: &str, bad: &dyn Fn(&SiteV1) -> bool| match rows(r).find(|(_, s)| bad(s)) {
        Some((id, _)) => Err(refuse(code, vec![id], message)),
        None => Ok(()),
    };
    let fail = |bad: bool, code, message: &str| if bad { Err(refuse(code, vec![], message)) } else { Ok(()) };
    let EnergiesV1 { start, step, count, vr } = r.energies;
    let all = [r.a[0], r.a[1], r.a[2], [start, step, vr]].concat();
    fail(!(finite(&all) && r.constant.map_or(true, f64::is_finite)), "not_finite", "a number is not finite")?;
    bad_rows("not_finite", "a number is not finite", &|s| !(finite(&s.position) && s.radius.is_finite()))?;
    let [a1, a2, a3] = r.a;
    let area = a1[0] * a2[1] - a1[1] * a2[0];
    // Far below any crystal. With a1 = 1e-200 Å the core did not come to an end. The limit of the depth is a precaution.
    let cell = a1[2] != 0.0 || a2[2] != 0.0 || !(area.abs() >= 0.1) || !(a3[2] <= -0.1);
    fail(cell, "cell", "a1 and a2 need z = 0 and an area of at least 0.1 Å², a3 needs z at most -0.1 Å")?;
    let det = determinant(r.superstructure);
    fail(det == 0, "superstructure", "the determinant of the superstructure is 0")?;
    let copies = (r.repeats as u128 * r.bulk.len() as u128).saturating_mul(det.unsigned_abs());
    let atoms = copies.saturating_add(r.overlayer.len() as u128);
    let none = r.bulk.is_empty() || r.overlayer.is_empty() || r.repeats == 0;
    fail(none || atoms > ATOMS, "count", "needs bulk and overlayer atoms and repeats, at most 600 atoms in the slab")?;
    let letter = |c: u8| c.is_ascii_alphanumeric() || c == b'_';
    bad_rows("label", "a label needs 1 to 24 letters, digits or _", &|s| {
        !((1..=24).contains(&s.label.len()) && s.label.bytes().all(letter))
    })?;
    bad_rows("element", "z must be 1 to 103", &|s| !(1..=103).contains(&s.z))?;
    bad_rows("radius", "a radius must be above 0 and at most 5 Å", &|s| !(s.radius > 0.0 && s.radius <= 5.0))?;
    bad_rows("position", "a coordinate is beyond 100 Å", &|s| s.position.iter().any(|x| x.abs() > 100.0))?;
    fail(r.a.iter().flatten().any(|x| x.abs() > 100.0), "position", "a cell vector has a part beyond 100 Å")?;
    let energies =
        step > 0.0 && start > 0.0 && (2..=1000).contains(&count) && inside(&r.energies).iter().all(|e| *e > 0.0);
    fail(!energies, "energies", "needs start and step above 0, 2 to 1000 energies and all energies inside above 0")?;
    fail(!(1..=L_LIMIT).contains(&(r.l_max as usize)), "l_max", "l_max must be 1 to 100")
}

/// Energies inside in Hartree, added up as CLEED does it, with one more below and one above.
fn inside(energies: &EnergiesV1) -> Vec<f64> {
    let (step, vr) = (energies.step / HARTREE_EV, energies.vr / HARTREE_EV);
    let mut energy = energies.start / HARTREE_EV;
    let mut list = vec![energy - step - vr];
    for _ in 0..=energies.count {
        list.push(energy - vr);
        energy += step;
    }
    list
}

fn bohr(v: [f64; 3]) -> [f64; 3] {
    v.map(|x| x / BOHR_ANGSTROM)
}

fn muffin_tin(z: &[u32], site: &SiteV1, position: [f64; 3]) -> Site {
    let kind = z.iter().position(|z| *z == site.z).unwrap_or(0) as u32;
    Site { position: bohr(position), radius: site.radius / BOHR_ANGSTROM, kind }
}

/// Free atoms and the bulk crystal of a request which passed [`check`].
struct Bulk {
    /// The request with 0.0 for -0.0, so that its bytes give the same bits again.
    request: RequestV1,
    z: Vec<u32>,
    atoms: Vec<Atom>,
    crystal: Crystal,
    warnings: u32,
}

fn bulk(request: &RequestV1) -> Result<Bulk, FailureV1> {
    let mut request = request.clone();
    let positions = request.bulk.iter_mut().chain(&mut request.overlayer).map(|s| &mut s.position);
    request.a.iter_mut().chain(positions).flatten().for_each(|x| *x += 0.0);
    request.energies.vr += 0.0;

    let (mut z, mut atoms) = (vec![], vec![]);
    for (_, site) in rows(&request) {
        if z.contains(&site.z) {
            continue;
        }
        let atom = free_atom(site.z, 0.0, None, &AtomOptions::default()).and_then(|atom| atom.atom());
        atoms.push(atom.map_err(|fault| {
            let ids = rows(&request).filter(|(_, s)| s.z == site.z).map(|(id, _)| id).collect();
            core_error("atom", ids, fault.error)
        })?);
        z.push(site.z);
    }
    let sites: Vec<Site> = request.bulk.iter().map(|s| muffin_tin(&z, s, s.position)).collect();
    let crystal = crystal(&atoms, &request.a.map(bohr), &sites, &CrystalOptions::default(), None)
        .map_err(|fault| crystal_fault("bulk", fault, |i| format!("B{i}")))?;
    let warnings = warnings("bulk", crystal.summary.warnings)?;
    Ok(Bulk { request, z, atoms, crystal, warnings })
}

/// A sealed constant must have the bits of the calculated one.
fn same_constant(request: &RequestV1, crystal: &Crystal) -> Result<(), FailureV1> {
    match request.constant {
        Some(c) if c.to_bits() != crystal.summary.constant.to_bits() => {
            Err(refuse("constant", vec![], "the constant is not the one of this bulk"))
        }
        _ => Ok(()),
    }
}

/// The request with the constant between the spheres of its bulk crystal in Hartree. A constant
/// which is already there must have the same bits.
pub fn seal(request: &RequestV1) -> Result<RequestV1, FailureV1> {
    check(request)?;
    let Bulk { mut request, crystal, .. } = bulk(request)?;
    same_constant(&request, &crystal)?;
    request.constant = Some(crystal.summary.constant);
    Ok(request)
}

/// What all trials of one surface share. Nothing changes it.
#[derive(Debug)]
pub struct PreparedV1 {
    bulk: Crystal,
    bulk_warnings: u32,
    request: RequestV1,
    z: Vec<u32>,
    atoms: Vec<Atom>,
    /// The (i, j) of all copies i a1 + j a2 in one cell of the superstructure.
    copies: Vec<[f64; 2]>,
    /// Energies inside in Hartree.
    energies: Vec<f64>,
    /// Tables of the bulk rows.
    rows: Vec<SiteResultV1>,
}

/// The (i, j) for which i a1 + j a2 is in the cell of the superstructure, |det m| of them, in
/// increasing order. |det m| is at most 600.
fn copies(m: [[i32; 2]; 2]) -> Vec<[f64; 2]> {
    let [[a, b], [c, d]] = m.map(|row| row.map(i128::from));
    let (sign, n) = (determinant(m).signum(), determinant(m).abs());
    let mut found = BTreeSet::new();
    // n a1 and n a2 are vectors of the superstructure, so these give all copies
    for i in 0..n {
        for j in 0..n {
            // (i, j) = (s, t) m. Take away the whole parts of s and t.
            let (s, t) = (((i * d - j * c) * sign).div_euclid(n), ((j * a - i * b) * sign).div_euclid(n));
            found.insert((i - s * a - t * c, j - s * b - t * d));
        }
    }
    found.into_iter().map(|(i, j)| [i as f64, j as f64]).collect()
}

/// Makes what all trials share. The request must be sealed, see [`seal`], and its constant in
/// Hartree must have the bits of the calculated one. The positions of its overlayer are not used
/// for a calculation here.
pub fn prepare(request: &RequestV1) -> Result<PreparedV1, FailureV1> {
    check(request)?;
    if request.constant.is_none() {
        return Err(refuse("not_sealed", vec![], "the request has no constant, seal it first"));
    }
    let Bulk { request, z, atoms, crystal, warnings } = bulk(request)?;
    same_constant(&request, &crystal)?;
    let energies = inside(&request.energies);
    let rows = (0..request.bulk.len())
        .map(|i| table(&crystal, i, &energies, request.l_max, format!("B{i}")))
        .collect::<Result<_, _>>()?;
    let copies = copies(request.superstructure);
    Ok(PreparedV1 { bulk: crystal, bulk_warnings: warnings, request, z, atoms, copies, energies, rows })
}

/// Phases of one sphere.
fn table(crystal: &Crystal, site: usize, energies: &[f64], l_max: u32, id: String) -> Result<SiteResultV1, FailureV1> {
    let failed = |error| core_error("phase", vec![id.clone()], error);
    let l_max = l_max as usize;
    let options = Options { relativistic_outside: false, ..Options::default() };
    let potential = crystal.potential(site).map_err(failed)?;
    let mut phases = phases(&potential, energies, l_max, &options).map_err(failed)?;
    let step = make_continuous(&mut phases, energies, l_max).map_err(failed)?;
    let coherence = phases.iter().map(|p| p.coherence).fold(1.0, f64::min);
    let error = phases.iter().map(|p| p.error.max(p.mesh_error)).fold(0.0, f64::max);
    let bad = |code, message| FailureV1 { code, stage: "phase", ids: vec![id.clone()], core: None, message };
    if !(coherence >= 0.99) {
        return Err(bad("coherence", format!("the two spins differ too much, coherence {coherence}")));
    }
    if !(step < std::f64::consts::FRAC_PI_4) {
        return Err(bad("step", format!("a phase changes by {step} rad between two energies, use a smaller step")));
    }
    Ok(SiteResultV1 { step, coherence, error, phases })
}

impl PreparedV1 {
    /// The sealed request, with lengths in Å and energies in eV.
    pub fn request(&self) -> &RequestV1 {
        &self.request
    }

    /// The tables of one trial. `overlayer` has the position of each overlayer row in Å, in the
    /// order of the request. Nothing is kept from one call to the next one.
    pub fn evaluate(&self, overlayer: &[[f64; 3]]) -> Result<ResponseV1, FailureV1> {
        let po = self.request.overlayer.len();
        if let Some(i) = overlayer.iter().position(|p| !p.iter().all(|x| x.is_finite())) {
            return Err(refuse("not_finite", vec![format!("O{i}")], "a number is not finite"));
        }
        if overlayer.len() != po {
            return Err(refuse("count", vec![], "one position for each overlayer row"));
        }
        let mut request = self.request.clone();
        for (site, position) in request.overlayer.iter_mut().zip(overlayer) {
            site.position = position.map(|x| x + 0.0);
        }
        check(&request)?;

        let [a1, a2, a3] = request.a;
        let mut sites: Vec<Site> = request.overlayer.iter().map(|s| muffin_tin(&self.z, s, s.position)).collect();
        for k in 0..request.repeats {
            for site in &request.bulk {
                for [i, j] in &self.copies {
                    let shifted = |x| site.position[x] + k as f64 * a3[x] + i * a1[x] + j * a2[x];
                    sites.push(muffin_tin(&self.z, site, std::array::from_fn(shifted)));
                }
            }
        }
        let cell =
            request.superstructure.map(|[m, n]| bohr(std::array::from_fn(|x| m as f64 * a1[x] + n as f64 * a2[x])));
        let name = |n: usize| match n.checked_sub(po) {
            None => format!("O{n}"),
            Some(n) => format!("B{}", n / self.copies.len() % request.bulk.len()),
        };
        let slab = crystal(&self.atoms, &cell, &sites, &CrystalOptions::default(), Some(&self.bulk))
            .map_err(|fault| crystal_fault("slab", fault, name))?;
        let slab_warnings = warnings("slab", slab.summary.warnings)?;
        let mut tables = self.rows.clone();
        for i in 0..po {
            tables.push(table(&slab, i, &self.energies, request.l_max, format!("O{i}"))?);
        }
        let constant = self.bulk.summary.constant;
        let (energies, bulk_warnings) = (self.energies.clone(), self.bulk_warnings);
        Ok(ResponseV1 { request, constant, energies, sites: tables, bulk_warnings, slab_warnings })
    }
}

fn int(out: &mut Vec<u8>, x: u32) {
    out.extend(x.to_be_bytes());
}

fn floats(out: &mut Vec<u8>, x: &[f64]) {
    x.iter().for_each(|x| out.extend(x.to_be_bytes()));
}

/// The canonical bytes of a request (Å, eV, Hartree), see "Bytes" above.
pub fn encode_request(r: &RequestV1) -> Vec<u8> {
    let input = |out: &mut Vec<u8>, x: &[f64]| x.iter().for_each(|x| floats(out, &[x + 0.0]));
    let mut out = b"PSQ1".to_vec();
    r.a.iter().for_each(|a| input(&mut out, a));
    r.superstructure.iter().flatten().for_each(|m| out.extend(m.to_be_bytes()));
    int(&mut out, r.repeats);
    for list in [&r.bulk, &r.overlayer] {
        int(&mut out, list.len() as u32);
        for site in list {
            int(&mut out, site.label.len() as u32);
            out.extend(site.label.bytes());
            int(&mut out, site.z);
            input(&mut out, &site.position);
            input(&mut out, &[site.radius]);
        }
    }
    input(&mut out, &[r.energies.start, r.energies.step]);
    int(&mut out, r.energies.count);
    input(&mut out, &[r.energies.vr]);
    int(&mut out, r.l_max);
    out.push(r.constant.is_some() as u8);
    if let Some(constant) = r.constant {
        input(&mut out, &[constant]);
    }
    out
}

/// The canonical bytes of a response (Å, eV, Hartree, rad), see "Bytes" above.
pub fn encode_response(r: &ResponseV1) -> Vec<u8> {
    let mut out = b"PSR1".to_vec();
    let request = encode_request(&r.request);
    int(&mut out, request.len() as u32);
    out.extend(request);
    floats(&mut out, &[r.constant]);
    int(&mut out, r.energies.len() as u32);
    floats(&mut out, &r.energies);
    int(&mut out, r.sites.len() as u32);
    for site in &r.sites {
        floats(&mut out, &[site.step, site.coherence, site.error]);
        int(&mut out, site.phases.len() as u32);
        for p in &site.phases {
            floats(&mut out, &[p.up, p.down, p.mean, p.coherence, p.error, p.mesh_error]);
        }
    }
    int(&mut out, r.bulk_warnings);
    int(&mut out, r.slab_warnings);
    out
}

#[cfg(test)]
mod tests {
    use super::{warnings, Warning};

    /// Only the way from the number to the code. No input is known for which the core gives `InnerError`
    /// here, so this does not show that it can happen.
    #[test]
    fn inner_error_has_its_own_code() {
        for stage in ["bulk", "slab"] {
            let failure = warnings(stage, Warning::InnerError as i32 | Warning::EmptySpace as i32).unwrap_err();
            assert_eq!((failure.code, failure.stage, failure.core), ("inner_error", stage, None));
            assert!(!failure.forbidden() && failure.message == Warning::InnerError.to_string());
        }
    }
}
