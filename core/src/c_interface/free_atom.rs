//! Free atoms for C and WebAssembly, see include/phaseshifts.h.

use super::crystal::CFault;
use super::{status, usable, BAD_POINTER};
use crate::{configuration, free_atom, AtomModel, AtomOptions, AtomSummary, Error, Fault, Level, Shell};

/// `phaseshifts_free_atom_options` in the header.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CAtomOptions {
    exchange: f64,
    speed_of_light: f64,
    step: f64,
    sphere_charge: f64,
    sphere_radius: f64,
    model: i32,
    max_iterations: i32,
}

fn defaults() -> CAtomOptions {
    let given = AtomOptions::default();
    CAtomOptions {
        exchange: given.exchange,
        speed_of_light: given.speed_of_light,
        step: given.step,
        sphere_charge: 0.0,
        sphere_radius: 0.0,
        model: given.model as i32,
        max_iterations: given.max_iterations as i32,
    }
}

/// # Safety
/// `options` must point to one writable `phaseshifts_free_atom_options` or be null.
#[no_mangle]
pub unsafe extern "C" fn phaseshifts_free_atom_defaults(options: *mut CAtomOptions) {
    if usable(options, 1) {
        options.write(defaults());
    }
}

/// # Safety
/// `shells` must have room for `PHASESHIFTS_SHELLS` or be null.
#[no_mangle]
pub unsafe extern "C" fn phaseshifts_configuration(z: i32, charge: i32, shells: *mut Shell) -> i32 {
    let list = configuration(z.max(0) as u32, charge).unwrap_or_default();
    if usable(shells, list.len()) {
        list.iter().enumerate().for_each(|(i, shell)| shells.add(i).write(*shell));
    }
    list.len() as i32
}

/// # Safety
/// All pointers must be valid for the lengths given in the header. `fault` can be null.
#[no_mangle]
pub unsafe extern "C" fn phaseshifts_free_atom(
    z: i32,
    charge: f64,
    shells: *const Shell,
    shell_count: usize,
    options: *const CAtomOptions,
    summary: *mut AtomSummary,
    levels: *mut Level,
    r: *mut f64,
    density: *mut f64,
    points: usize,
    fault: *mut CFault,
) -> i32 {
    // no details of an earlier call may stay
    let details = |f: Fault| CFault { value: f.value, first: f.which[0], second: f.which[1] };
    if usable(fault, 1) {
        fault.write(details(Error::NoResult.into()));
    }
    let given = shells.is_null() || usable(shells, shell_count);
    let space = usable(summary, 1) && usable(levels, 1) && usable(r, points) && usable(density, points);
    if !(given && space && options.is_aligned() && fault.is_aligned()) {
        return BAD_POINTER;
    }
    let shells = (!shells.is_null()).then(|| std::slice::from_raw_parts(shells, shell_count));
    let o = if options.is_null() { defaults() } else { *options };
    let models = [AtomModel::Relativistic, AtomModel::Local, AtomModel::ExchangeOnly, AtomModel::HartreeFock];
    let Some(model) = models.into_iter().find(|model| *model as i32 == o.model) else {
        return Error::AtomOptions as i32;
    };
    let options = AtomOptions {
        model,
        exchange: o.exchange,
        sphere: (o.sphere_charge != 0.0).then_some((o.sphere_charge, o.sphere_radius)),
        speed_of_light: o.speed_of_light,
        step: o.step,
        max_iterations: o.max_iterations.max(0) as usize,
    };
    status(|| {
        let result = free_atom(z.max(0) as u32, charge, shells, &options).and_then(|atom| {
            summary.write(atom.summary);
            let needed = atom.r.len();
            (needed <= points).then_some(atom).ok_or(Fault::new(Error::Length, needed as f64))
        });
        let atom = result.map_err(|problem| {
            if !fault.is_null() {
                fault.write(details(problem));
            }
            problem.error
        })?;
        levels.copy_from_nonoverlapping(atom.levels.as_ptr(), atom.levels.len());
        r.copy_from_nonoverlapping(atom.r.as_ptr(), atom.r.len());
        density.copy_from_nonoverlapping(atom.density.as_ptr(), atom.r.len());
        Ok(())
    })
}
