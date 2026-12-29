//! The potential of a crystal for C and WebAssembly, see include/phaseshifts.h.

use super::{status, usable, BAD_POINTER};
use crate::crystal::calculate;
use crate::{error, Atom, Constant, CrystalOptions, Error, Fault, Site, SlabConstant, Sphere, Summary};
use std::ffi::c_char;

/// `phaseshifts_atom` in the header.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CAtom {
    r: *const f64,
    density: *const f64,
    points: usize,
    charge: f64,
    electrons: f64,
}

/// `phaseshifts_crystal_options` in the header.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CCrystalOptions {
    exchange: f64,
    first_radius: f64,
    max_error: f64,
    points: i32,
    constant: i32,
    slab: i32,
    allow_overlap: i32,
}

/// `phaseshifts_fault` in the header.
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CFault {
    pub(super) value: f64,
    pub(super) first: i32,
    pub(super) second: i32,
}

/// Input of [`phaseshifts_crystal`].
#[repr(C)]
#[derive(Clone, Copy)]
pub struct CCrystal {
    atoms: *const CAtom,
    atom_count: usize,
    cell: *const [f64; 3],
    vector_count: usize,
    sites: *const Site,
    site_count: usize,
    options: *const CCrystalOptions,
    bulk: *const Summary,
    bulk_spheres: *const Sphere,
}

fn defaults() -> CCrystalOptions {
    let CrystalOptions { exchange, points, first_radius, max_error, .. } = CrystalOptions::default();
    CCrystalOptions { exchange, first_radius, max_error, points: points as i32, constant: 0, slab: 0, allow_overlap: 0 }
}

fn options(given: &CCrystalOptions) -> Result<CrystalOptions, Error> {
    Ok(CrystalOptions {
        exchange: given.exchange,
        points: usize::try_from(given.points).map_err(|_| Error::CrystalOptions)?,
        first_radius: given.first_radius,
        max_error: given.max_error,
        constant: match given.constant {
            0 => Constant::Mean,
            1 => Constant::MeanDensity,
            _ => return Err(Error::CrystalOptions),
        },
        slab: match given.slab {
            0 => SlabConstant::Bulk,
            1 => SlabConstant::Planes,
            _ => return Err(Error::CrystalOptions),
        },
        allow_overlap: given.allow_overlap != 0,
    })
}

/// # Safety
/// `options` must point to one writable `phaseshifts_crystal_options` or be null.
#[no_mangle]
pub unsafe extern "C" fn phaseshifts_crystal_defaults(options: *mut CCrystalOptions) {
    if usable(options, 1) {
        options.write(defaults());
    }
}

/// # Safety
/// All pointers must be valid for the lengths given in the header. `fault` can be null.
#[no_mangle]
pub unsafe extern "C" fn phaseshifts_crystal(
    input: *const CCrystal,
    summary: *mut Summary,
    spheres: *mut Sphere,
    curves: *mut f64,
    curves_length: usize,
    fault: *mut CFault,
) -> i32 {
    // no details of an earlier call may stay
    if usable(fault, 1) {
        fault.write(CFault { value: 0.0, first: -1, second: -1 });
    }
    if !(usable(input, 1) && fault.is_aligned()) {
        return BAD_POINTER;
    }
    let input = *input;
    let sites = input.site_count;
    let bulk = usable(input.bulk, 1);
    let lengths = usable(input.atoms, input.atom_count)
        && usable(input.cell, input.vector_count)
        && usable(input.sites, sites)
        && usable(summary, 1)
        && usable(spheres, sites)
        && usable(curves, curves_length)
        && input.options.is_aligned()
        && (bulk || input.bulk.is_null());
    if !lengths {
        return BAD_POINTER;
    }
    let given = std::slice::from_raw_parts(input.atoms, input.atom_count);
    if !given.iter().all(|a| usable(a.r, a.points) && usable(a.density, a.points)) {
        return BAD_POINTER;
    }
    let bulk = if bulk {
        let summary = *input.bulk;
        let count = usize::try_from(summary.sites).unwrap_or(usize::MAX);
        if !usable(input.bulk_spheres, count) {
            return BAD_POINTER;
        }
        // copies, because the results can be written to the same place
        Some((summary, std::slice::from_raw_parts(input.bulk_spheres, count).to_vec()))
    } else {
        None
    };
    let cell = std::slice::from_raw_parts(input.cell, input.vector_count);
    let sites = std::slice::from_raw_parts(input.sites, sites);
    let c_options = if input.options.is_null() { defaults() } else { *input.options };
    let mut problem = Fault::from(Error::NoResult);
    let result = status(|| {
        let calculate = || -> Result<(), Fault> {
            let options = options(&c_options)?;
            if options.points.checked_mul(4).and_then(|n| n.checked_mul(sites.len())) != Some(curves_length) {
                return Err(Error::Length.into());
            }
            let mut atoms = Vec::with_capacity(given.len());
            for (i, a) in given.iter().enumerate() {
                let (r, density) =
                    (std::slice::from_raw_parts(a.r, a.points), std::slice::from_raw_parts(a.density, a.points));
                atoms.push(Atom::new(r, density, a.charge, a.electrons).map_err(|fault| fault.at(i, None))?);
            }
            let curves = std::slice::from_raw_parts_mut(curves, curves_length);
            let bulk = bulk.as_ref().map(|(s, b)| (s, &b[..]));
            let (values, list, _) = calculate(&atoms, cell, sites, &options, bulk, || Ok(curves))?;
            summary.write(values);
            list.into_iter().enumerate().for_each(|(i, sphere)| spheres.add(i).write(sphere));
            Ok(())
        };
        calculate().map_err(|fault| {
            problem = fault;
            fault.error
        })
    });
    if result != 0 && !fault.is_null() {
        fault.write(CFault { value: problem.value, first: problem.which[0], second: problem.which[1] });
    }
    result
}

/// Text for one of the numbers in `warnings`. It is static and must not be freed.
#[no_mangle]
pub extern "C" fn phaseshifts_warning(number: i32) -> *const c_char {
    error::warning_text(number).as_ptr().cast()
}
