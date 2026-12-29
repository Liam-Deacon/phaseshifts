//! Free atoms, muffin-tin potentials of crystals and surfaces, and the phase shifts of their atoms for
//! low-energy electron diffraction (LEED), from the radial Dirac equation.
//!
//! ```
//! use phaseshifts_core::{crystal, free_atom, phases, AtomOptions, CrystalOptions, Options, Site};
//! // Density of a free copper atom: ground state, neutral
//! let copper = free_atom(29, 0.0, None, &AtomOptions::default())?.atom()?;
//!
//! // Face-centred cubic crystal with one atom, lengths in Bohr, radius 0 = the default radius
//! let half = 0.5 * 3.615 / 0.529177210544;
//! let cell = [[0.0, half, half], [half, 0.0, half], [half, half, 0.0]];
//! let site = Site { position: [0.0; 3], radius: 0.0, kind: 0 };
//! let result = crystal(&[copper], &cell, &[site], &CrystalOptions::default(), None)?;
//! result.warnings().for_each(|warning| println!("warning: {warning}"));
//!
//! // Phases for an electron with 100 eV in the vacuum
//! let energy = result.energy(100.0 / 27.211386245981);
//! let table = phases(&result.potential(0)?, &[energy], 6, &Options::default())?;
//! println!("l = 2: {:.6} rad", table[2].mean);
//! # assert!(result.warnings().count() == 0 && table[0].mean.abs() > 0.1);
//! # Ok::<(), Box<dyn std::error::Error>>(())
//! ```
//!
//! [`free_atom()`] makes the densities, [`crystal()`] the potentials and [`phases`] the phases. Each can be
//! used alone: [`Atom::new`] takes the density of another program too.
//!
//! # Conventions of the free atoms
//!
//! * There is one density only: n(r), summed over both spins and averaged over all directions, in
//!   electrons per cubic Bohr. [`FreeAtom`] contains it and [`Atom::new`] takes it.
//! * The charge is the nuclear charge minus the number of electrons. Energies are without the rest energy.
//! * The model and its numbers are in [`AtomOptions`]. See docs/details.md for the defaults.
//!
//! # Conventions of the potential
//!
//! * Bohr, Hartree, electrons per cubic Bohr. The potential energy of an electron, attraction is
//!   negative, the vacuum is 0. [`Curves::v`] is relative to [`Summary::constant`].
//! * The energy in the crystal is the energy in the vacuum minus this constant. This is the only
//!   shift, see [`Crystal::energy`].
//! * There is no result if the estimated numerical error is above [`CrystalOptions::max_error`].
//!   A [`Warning`] is the sign of a probable mistake in the input. See docs/details.md for both.
//!
//! # Conventions of the phases
//!
//! * Units: Bohr, Hartree, radian. Energies are counted from the muffin-tin zero, without the
//!   rest energy, and must be larger than 0.
//! * Outside of the radius R the potential is 0. The wave there is
//!   r (cos(delta) j_l(kr) - sin(delta) y_l(kr)), so an attractive potential gives delta > 0
//!   while delta is small.
//! * Wave number outside: k = sqrt(2E + E^2/c^2) by default. With `relativistic_outside: false`
//!   it is k = sqrt(2E), and P and its slope just outside of R, where V = 0, are matched to a
//!   wave of the Schroedinger equation. The slope just inside is different if V(R) is not 0.
//!   With this option a sphere without a potential has small phases which are not 0.
//! * Speed of light: 137.035999177 (CODATA 2022), can be changed.
//! * R must exceed the first mesh radius and normally cannot exceed the last. All mesh points are used for
//!   the interpolation, also the ones beyond R. They must belong to the same smooth curve: with
//!   zeros beyond R the last interval is wrong. `mesh_error` shows this.
//!
//! # Mean of the two spins
//!
//! For each l there is one phase for j = l + 1/2 (`up`, kappa = -l-1) and one for j = l - 1/2
//! (`down`, kappa = l). For l = 0 only `up` exists and `down` is a copy of it. A phase is only
//! defined up to multiples of pi: `up` is between -pi/2 and pi/2, and `down` is the value nearest
//! to `up`, so that nobody averages two values which are almost pi apart.
//!
//! A program without spin puts one phase d into t = sin(d) exp(i d). It should get the average
//! of t over both spins, which is (S - 1)/(2i) with
//!
//! ```text
//! S = ((l + 1) exp(2i up) + l exp(2i down))/(2l + 1) = coherence exp(2i mean)
//! ```
//!
//! This defines `mean` and `coherence`. Multiples of pi in `up` or `down` have no influence. S is
//! never 0, so `mean` is a continuous function of the energy except for multiples of pi, also in
//! a resonance. It is written on the branch nearest to `up`. For small differences it is the
//! usual ((l + 1) up + l down)/(2l + 1).
//!
//! `coherence` is 1 if both phases are equal and at least 1/(2l + 1). If it is clearly smaller
//! than 1 no single real phase gives the average of t. A program which can should then use the
//! two phases, or S itself.
//!
//! # Errors of the phases
//!
//! `error` limits the numerical error of both phases and the mean (neglected terms and
//! rounding, first order). `mesh_error` estimates the effect of the interpolation between the
//! mesh points on them. It is usually much larger. It comes from the comparison with two splines
//! through half of the points, so it contains the effect of rounded values too. It is typically
//! 10 to 100 times larger than the real effect. It can be too small, mostly if a wave of the
//! potential has less than about 4 mesh points, or if R is beyond the last one.

#![warn(missing_docs)]
#![allow(clippy::neg_cmp_op_on_partial_ord)] // written so that NaN is an error

#[cfg(doctest)]
#[doc = include_str!("../README.md")]
#[doc = include_str!("../docs/details.md")] // Run the full copper example too.
struct Readme;

#[cfg(test)]
extern crate self as phaseshifts_core; // the test files use the public name

mod atom;
mod bessel;
mod bound;
mod c_interface;
mod cell;
mod configuration;
mod crystal;
mod dirac;
mod error;
mod ewald;
mod exchange;
mod free_atom;
mod gauss;
mod lattice;
mod mesh;
mod potential;
mod setup;
mod spline;
#[cfg(test)]
mod tests;

pub use atom::Atom;
pub use configuration::{configuration, Shell};
pub use crystal::{crystal, Constant, Crystal, CrystalOptions, Curves, Site, SlabConstant, Sphere, Summary, Warning};
pub use error::{Error, Fault};
pub use exchange::exchange;
pub use free_atom::{free_atom, AtomModel, AtomOptions, AtomSummary, FreeAtom, Level};
pub use potential::Potential;

use std::f64::consts::PI;

/// Highest l which can be calculated.
pub const L_LIMIT: usize = 100;

/// Controls exterior wave matching and the relative series tolerance for one scattering calculation.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    /// Speed of light in Hartree units. A very large value gives the result without relativity.
    pub speed_of_light: f64,
    /// Use k = sqrt(2E + E^2/c^2) outside of the sphere, otherwise k = sqrt(2E).
    pub relativistic_outside: bool,
    /// Size of the neglected terms in one step, relative to the largest term. 1e-15 to 1e-3.
    pub tolerance: f64,
}

impl Default for Options {
    fn default() -> Self {
        Options { speed_of_light: 137.035999177, relativistic_outside: true, tolerance: 1e-13 }
    }
}

/// Phases in radian for one energy and one l.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Phase {
    /// j = l + 1/2
    pub up: f64,
    /// j = l - 1/2, the value nearest to `up`, equal to `up` for l = 0
    pub down: f64,
    /// Half of the angle of S, the average of exp(2i phase) over both spins.
    pub mean: f64,
    /// Absolute value of S, 1 for equal phases.
    pub coherence: f64,
    /// Limit of the numerical error of the three phases, without the interpolation.
    pub error: f64,
    /// Estimated effect of the interpolation between the mesh points on the three phases.
    pub mesh_error: f64,
}

/// Phases for all energies (Hartree) and l = 0 to `l_max`.
/// Energy number i and l are at index i (l_max + 1) + l of the result.
pub fn phases(potential: &Potential, energies: &[f64], l_max: usize, options: &Options) -> Result<Vec<Phase>, Error> {
    let mut table = Vec::new();
    for_each_phase(potential, energies, l_max, options, |phase| table.push(phase))?;
    Ok(table)
}

fn for_each_phase(
    potential: &Potential,
    energies: &[f64],
    l_max: usize,
    options: &Options,
    mut store: impl FnMut(Phase),
) -> Result<(), Error> {
    let Options { speed_of_light: c, relativistic_outside, tolerance } = *options;
    if !(c.is_finite() && c > potential.charge.abs()) {
        return Err(Error::SpeedOfLight);
    }
    if !(1e-15..=1e-3).contains(&tolerance) {
        return Err(Error::Tolerance);
    }
    if l_max > L_LIMIT {
        return Err(Error::TooManyL);
    }
    if !energies.iter().all(|e| e.is_finite() && *e > 0.0) {
        return Err(Error::Energy);
    }

    for &energy in energies {
        let k = if relativistic_outside { (energy * (2.0 + energy / c / c)).sqrt() } else { (2.0 * energy).sqrt() };
        let x = k * potential.radius;
        if !(x > 0.0 && x < 1e4) {
            return Err(Error::EnergyRange);
        }
        let (j, y) = bessel::spherical(x, l_max + 1).ok_or(Error::EnergyRange)?;

        // Phase between -pi/2 and pi/2 and its two errors, for one spin.
        let one = |kappa: f64| -> Result<[f64; 3], Error> {
            let inside = dirac::integrate(potential, energy, kappa, c, tolerance).ok_or(Error::NoResult)?;
            // r P' = -kappa P + G just outside, where V = 0
            let to_g = potential.radius * (energy + 2.0 * c * c) / c;
            let g = to_g * inside.q;
            let size = inside.p.abs() + g.abs();
            let (p, g) = (inside.p / size, g / size);
            // l' = l + 1 for kappa < 0 and l - 1 for kappa > 0
            let (l, other, sign) = if kappa < 0.0 {
                (-kappa as usize - 1, -kappa as usize, 1.0)
            } else {
                (kappa as usize, kappa as usize - 1, -1.0)
            };
            let sin = x * j[other] * p + sign * j[l] * g;
            let cos = x * y[other] * p + sign * y[l] * g;
            let phase = libm::atan(sin / cos);
            let to_phase = to_g / (size * size) / (x * (sin * sin + cos * cos));
            let error = inside.error * to_phase + 4.0 * f64::EPSILON * (1.0 + x);
            let result = [phase, error, inside.mesh_error * to_phase];
            result.iter().all(|x| x.is_finite()).then_some(result).ok_or(Error::NoResult)
        };
        for l in 0..=l_max {
            let up = one(-(l as f64) - 1.0)?;
            let down = if l == 0 { up } else { one(l as f64)? };
            store(average(l as f64, up, down));
        }
    }
    Ok(())
}

/// Both spins together. (2l + 1) S exp(-2i up) = l + 1 + l exp(2i (down - up)) has a real part
/// above 0, so its angle needs no choice of a branch.
fn average(l: f64, up: [f64; 3], down: [f64; 3]) -> Phase {
    let angle = 2.0 * (down[0] - up[0]);
    let (sin, cos) = (libm::sin(angle), libm::cos(angle));
    let (re, im) = (l + 1.0 + l * cos, l * sin);
    let square = re * re + im * im;
    // derivatives of the mean, which can be larger than 1 where S is small
    let (by_up, by_down) = ((l + 1.0) * re / square, l * (l + (l + 1.0) * cos).abs() / square);
    let largest = |i: usize| up[i].max(down[i]).max(by_up * up[i] + by_down * down[i]);
    Phase {
        up: up[0],
        down: nearest(down[0], up[0]),
        mean: up[0] + 0.5 * libm::atan(im / re),
        coherence: square.sqrt() / (2.0 * l + 1.0),
        error: largest(1),
        mesh_error: largest(2),
    }
}

/// Add multiples of pi to `up`, `down` and `mean` of a table from [`phases`], to each of the
/// three curves separately, so that they change by at most pi/2 from one energy to the next one.
/// The curves start with the values at the first energy. The energies must increase.
///
/// Returns the largest change between two energies which is left. The energies must be close
/// enough together: if it is not much smaller than pi/2 the result is not reliable, and a
/// resonance which is completely between two energies cannot be seen.
pub fn make_continuous(table: &mut [Phase], energies: &[f64], l_max: usize) -> Result<f64, Error> {
    let columns = l_max.saturating_add(1);
    if energies.len().checked_mul(columns) != Some(table.len()) {
        return Err(Error::Length);
    }
    if !energies.windows(2).all(|e| e[0] < e[1]) {
        return Err(Error::Energy);
    }
    let mut largest: f64 = 0.0;
    for i in columns..table.len() {
        let before = table[i - columns];
        let now = &mut table[i];
        for (x, target) in [(&mut now.up, before.up), (&mut now.down, before.down), (&mut now.mean, before.mean)] {
            *x = nearest(*x, target);
            largest = largest.max((*x - target).abs());
        }
    }
    Ok(largest)
}

/// `phase` plus a multiple of pi, so that it is as near as possible to `target`.
fn nearest(phase: f64, target: f64) -> f64 {
    phase + PI * ((target - phase) / PI + 0.5).floor()
}
