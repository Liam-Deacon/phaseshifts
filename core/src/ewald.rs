//! Electrostatic potential of point charges in a lattice with three or two dimensions, with the
//! sums of Ewald. Three dimensions: the mean over the cell is zero. Two dimensions: the values
//! far above and far below the slab are zero, or opposite if the slab has a dipole.

use crate::lattice::{dot, length, plus, Lattice, Vector};
use std::f64::consts::PI;

pub(crate) struct Ewald {
    lattice: Lattice,
    charges: Vec<(Vector, f64)>,
    /// The charges are divided into Gaussians of this inverse width and the rest.
    split: f64,
    /// Half of the wave vectors (the others are the same with a minus sign), and their factors.
    waves: Vec<(Vector, f64)>,
}

/// Neglected terms are smaller than erfc(6.5) = 4e-20, relative to a charge.
const RANGE: f64 = 6.5;

impl Ewald {
    /// `width` changes the split, the result must not depend on it. 1 is fast.
    pub fn new(lattice: &Lattice, charges: Vec<(Vector, f64)>, width: f64) -> Self {
        let size = if lattice.periodic == 3 { libm::cbrt(lattice.volume) } else { lattice.volume.sqrt() };
        let split = width * PI.sqrt() / size;
        let mut waves = vec![];
        lattice.waves().each([0.0; 3], 2.0 * RANGE * split, |k, length| {
            if k.into_iter().find(|x| *x != 0.0).is_some_and(|x| x > 0.0) {
                waves.push((
                    k,
                    if lattice.periodic == 3 {
                        let q = length / (2.0 * split);
                        8.0 * PI / lattice.volume * libm::exp(-q * q) / (length * length)
                    } else {
                        2.0 * PI / lattice.volume / length
                    },
                ));
            }
        });
        Ewald { lattice: lattice.clone(), charges, split, waves }
    }

    /// Potential at the place x. A charge at x itself is left out.
    pub fn at(&self, x: Vector) -> f64 {
        let split = self.split;
        let mut sum = 0.0;
        for &(place, charge) in &self.charges {
            if charge == 0.0 {
                continue;
            }
            let from = plus(x, -1.0, place);
            let mut part = 0.0;
            self.lattice.each(from, RANGE / split, |_, d| {
                part += if d > 1e-6 { libm::erfc(split * d) / d } else { -2.0 * split / PI.sqrt() };
            });
            if self.lattice.periodic == 3 {
                part += self.waves.iter().map(|(k, factor)| factor * libm::cos(dot(*k, from))).sum::<f64>();
            } else {
                let z = dot(from, self.lattice.vectors[2]);
                for (k, factor) in &self.waves {
                    let size = length(*k);
                    part += factor * libm::cos(dot(*k, from)) * (decay(size, z, split) + decay(size, -z, split));
                }
                let zs = z * split;
                part -= 2.0 * PI.sqrt() / self.lattice.volume
                    * (libm::exp(-zs * zs) / split + PI.sqrt() * z * libm::erf(zs));
            }
            sum += charge * part;
        }
        sum
    }
}

/// exp(k z) erfc(k/(2 split) + split z). If the argument of erfc is above 26 the product is
/// smaller than exp(-26^2/2), and the exponential function alone could be too large for a number.
fn decay(k: f64, z: f64, split: f64) -> f64 {
    let argument = k / (2.0 * split) + split * z;
    if argument > 26.0 {
        return 0.0;
    }
    libm::exp(k * z) * libm::erfc(argument)
}
