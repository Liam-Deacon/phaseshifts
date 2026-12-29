//! Functions for C and WebAssembly, see include/phaseshifts.h. Each function which can fail
//! returns a status code. Rust panics do not leave these functions.

mod crystal;
mod free_atom;

use crate::{error, for_each_phase, make_continuous, Error, Options, Phase, Potential};
use std::ffi::c_char;
use std::panic::{catch_unwind, AssertUnwindSafe};

const BAD_POINTER: i32 = 12;
const INTERNAL: i32 = 13;
/// `PHASESHIFTS_INTERFACE` in the header. A new number for each change of its structures or functions.
const INTERFACE: i32 = 3;

#[no_mangle]
pub extern "C" fn phaseshifts_interface() -> i32 {
    INTERFACE
}

/// `phaseshifts_options` in the header.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct COptions {
    speed_of_light: f64,
    tolerance: f64,
    relativistic_outside: i32,
    extend_potential: i32,
}

fn usable<T>(pointer: *const T, length: usize) -> bool {
    !pointer.is_null() && pointer.is_aligned() && length <= isize::MAX as usize / size_of::<T>()
}

/// Number of phases for all energies and l, if it is not too large.
fn count(energy_count: usize, l_max: usize) -> Option<usize> {
    l_max.checked_add(1)?.checked_mul(energy_count)
}

fn defaults() -> COptions {
    let Options { speed_of_light, relativistic_outside, tolerance } = Options::default();
    COptions { speed_of_light, tolerance, relativistic_outside: relativistic_outside as i32, extend_potential: 0 }
}

/// # Safety
/// `options` must point to one writable `phaseshifts_options` or be null.
#[no_mangle]
pub unsafe extern "C" fn phaseshifts_defaults(options: *mut COptions) {
    if usable(options, 1) {
        options.write(defaults());
    }
}

/// # Safety
/// The arrays must have the lengths given in the header. `options` can be null.
#[no_mangle]
pub unsafe extern "C" fn phaseshifts_solve(
    r: *const f64,
    v: *const f64,
    points: usize,
    charge: f64,
    radius: f64,
    energies: *const f64,
    energy_count: usize,
    l_max: usize,
    options: *const COptions,
    result: *mut Phase,
) -> i32 {
    let lengths = usable(r, points) && usable(v, points) && usable(energies, energy_count);
    let space = count(energy_count, l_max).is_some_and(|n| usable(result, n));
    if !(lengths && space && options.is_aligned()) {
        return BAD_POINTER;
    }
    let (r, v) = (std::slice::from_raw_parts(r, points), std::slice::from_raw_parts(v, points));
    let energies = std::slice::from_raw_parts(energies, energy_count);
    let given = if options.is_null() { defaults() } else { *options };
    let options = Options {
        speed_of_light: given.speed_of_light,
        tolerance: given.tolerance,
        relativistic_outside: given.relativistic_outside != 0,
    };
    let mut next = result;
    status(|| {
        let potential = Potential::new(r, v, charge, radius, given.extend_potential != 0)?;
        for_each_phase(&potential, energies, l_max, &options, |phase| {
            next.write(phase);
            next = next.add(1);
        })
    })
}

/// Status code of a calculation. A panic does not leave it, except in WebAssembly.
fn status(calculate: impl FnOnce() -> Result<(), Error>) -> i32 {
    match catch_unwind(AssertUnwindSafe(calculate)) {
        Ok(Ok(())) => 0,
        Ok(Err(e)) => e as i32,
        Err(_) => INTERNAL,
    }
}

/// # Safety
/// `table` must hold `energy_count` * (`l_max` + 1) results. `largest_change` can be null.
#[no_mangle]
pub unsafe extern "C" fn phaseshifts_make_continuous(
    table: *mut Phase,
    energies: *const f64,
    energy_count: usize,
    l_max: usize,
    largest_change: *mut f64,
) -> i32 {
    let values = match count(energy_count, l_max) {
        Some(n) if usable(table, n) && usable(energies, energy_count) && largest_change.is_aligned() => n,
        _ => return BAD_POINTER,
    };
    let (table, energies) =
        (std::slice::from_raw_parts_mut(table, values), std::slice::from_raw_parts(energies, energy_count));
    status(|| {
        let change = make_continuous(table, energies, l_max)?;
        if !largest_change.is_null() {
            largest_change.write(change);
        }
        Ok(())
    })
}

/// Text for a status code. It is static and must not be freed.
#[no_mangle]
pub extern "C" fn phaseshifts_message(status: i32) -> *const c_char {
    error::text(status).as_ptr().cast()
}

/// Memory for the arrays in WebAssembly, aligned for f64. Null if there is not enough.
#[cfg(target_arch = "wasm32")]
#[no_mangle]
pub extern "C" fn phaseshifts_alloc(bytes: usize) -> *mut u8 {
    match std::alloc::Layout::from_size_align(bytes.max(1), 8) {
        Ok(layout) => unsafe { std::alloc::alloc(layout) },
        Err(_) => std::ptr::null_mut(),
    }
}

/// # Safety
/// `pointer` and `bytes` must come from one call of `phaseshifts_alloc`.
#[cfg(target_arch = "wasm32")]
#[no_mangle]
pub unsafe extern "C" fn phaseshifts_free(pointer: *mut u8, bytes: usize) {
    if !pointer.is_null() {
        std::alloc::dealloc(pointer, std::alloc::Layout::from_size_align_unchecked(bytes.max(1), 8));
    }
}
