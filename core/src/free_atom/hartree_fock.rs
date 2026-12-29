//! Hartree-Fock for a free atom: exact exchange instead of the local one. The energy is the mean over
//! all states of the configuration without relativity, with u = (P, Q) from the Dirac equation.
//! The numbers of the equations are the ones of the specification, see PROVENANCE.md.

use super::{mix, solve, Level, Run, Setting};
use crate::bound::{dot, gamma, square, Field, Green};
use crate::error::Fault;
use crate::mesh::Mesh;
use crate::{Error, Shell};

/// Smallest distance of a trial energy from a level, as a part of it, and smallest pivot.
const POLE: f64 = 1e-5;
const PIVOT: f64 = 1e-12;
/// Largest change of all orbitals in the last iteration, and of the levels for a light atom.
const TOLERANCE: f64 = 1e-9;

/// A shell with less missing electrons than the first number is full, with more than the second it has a hole.
/// Below the second one the error of a level was up to 2.5 times the estimated one (1s of U), above it at most 0.9.
const HOLE: [f64; 2] = [1e-4, 0.1];

type Orbital = Vec<[f64; 2]>;

/// Refuses configurations without a known number of pairs of electrons, see [`seen`], or where the last
/// electrons are not in one level only: two shells with a fraction, two partly filled shells with the same l.
/// Also a shell which is neither full nor has a hole: with d missing electrons a rotation of it with a full one
/// changes the energy so little that it can stop too early, or it is left out.
pub(super) fn check(shells: &[Shell]) -> Result<(), Fault> {
    let fraction = |a: &Shell| a.electrons.fract() != 0.0;
    let partly = |a: &&Shell| a.electrons > 0.0 && a.electrons < (4 * a.l + 2) as f64;
    let open: Vec<&Shell> = shells.iter().filter(partly).collect();
    for (i, a) in open.iter().enumerate() {
        let missing = (4 * a.l + 2) as f64 - a.electrons;
        let slow = missing > HOLE[0] + 1e-9 && missing < HOLE[1] - 1e-9;
        if slow || open[..i].iter().any(|b| a.l == b.l || (fraction(a) && fraction(b))) {
            return Err(Fault::from(Error::OpenShells).at(a.n as usize, Some(a.l as usize)));
        }
    }
    Ok(())
}

/// The square of the 3j symbol (j_a k j_b; 1/2 0 -1/2) from the sum of Racah (4), with a = j_a + 1/2 and
/// b = j_b + 1/2.
fn angular(a: i32, k: i32, b: i32) -> f64 {
    let factorial = |n: i32| (1..=n).map(f64::from).product::<f64>();
    let term = |s: i32| {
        let numbers = [s, a - b + k - s, a - 1 - s, k - s, b - k + s, b - a + s];
        let sign = if s % 2 == 0 { 1.0 } else { -1.0 };
        if numbers.iter().any(|n| *n < 0) {
            0.0
        } else {
            sign / numbers.map(factorial).iter().product::<f64>()
        }
    };
    let sum: f64 = (0..=k).map(term).sum();
    let triangle = factorial(a - b + k) * factorial(a + b - 1 - k) * factorial(b - a + k) / factorial(a + b + k);
    triangle * [a, a - 1, k, k, b, b - 1].map(factorial).iter().product::<f64>() * sum * sum
}

/// All k of the exchange between two levels, with [`angular`].
fn multipoles(a: &Level, b: &Level) -> impl Iterator<Item = (i32, f64)> {
    let (first, second) = (a.two_j.div_ceil(2) as i32, b.two_j.div_ceil(2) as i32);
    let parity = (a.l + b.l) as i32;
    ((first - second).abs()..first + second)
        .filter(move |k| (parity + k) % 2 == 0)
        .map(move |k| (k, angular(first, k, second)))
}

/// How many electrons of b an electron of a sees (5). A shell with m + x electrons is the mean of
/// atoms with m and with m + 1 of them.
fn seen(a: &Level, b: &Level) -> f64 {
    if (a.n, a.l) != (b.n, b.l) {
        return b.electrons;
    }
    let [electrons, places] = a.shell();
    let m = electrons.floor();
    (b.two_j + 1) as f64 * m * (m - 1.0 + 2.0 * (electrons - m)) / (electrons * (places - 1.0))
}

/// Y^k of (3) for the density `rho`, which is proportional to r^power near the nucleus.
fn screening(mesh: &Mesh, k: i32, power: f64, rho: &[f64]) -> Vec<f64> {
    let r = &mesh.r;
    let high: Vec<f64> = r.iter().map(|r| (0..k).fold(1.0, |product, _| product * r)).collect();
    let inside = mesh.running(|i| rho[i] * high[i]);
    let outside = mesh.outside(|i| rho[i] / (high[i] * r[i]));
    let start = rho[0] * high[0] * r[0] / (power + k as f64 + 1.0);
    (0..r.len()).map(|i| (start + inside[i]) / high[i] + outside[i] * high[i] * r[i]).collect()
}

/// Adds a multiple of another orbital, the factor can be different at each point.
fn add(orbital: &mut Orbital, other: &Orbital, factor: impl Fn(usize) -> f64) {
    for (i, (a, b)) in orbital.iter_mut().zip(other).enumerate() {
        let factor = factor(i);
        *a = [a[0] + factor * b[0], a[1] + factor * b[1]];
    }
}

impl Run<'_> {
    /// For each level x_a, which takes the place of x (6), and the source X_a (7).
    fn interactions(&self) -> (Vec<Vec<f64>>, Vec<Orbital>) {
        let (r, count) = (&self.mesh.r, self.levels.len());
        let mut local = vec![vec![0.0; r.len()]; count];
        let mut source = vec![vec![[0.0; 2]; r.len()]; count];
        for (i, a) in self.levels.iter().enumerate() {
            for (j, b) in self.levels[..=i].iter().enumerate() {
                let (first, second) = (&self.orbitals[i], &self.orbitals[j]);
                let rho: Vec<f64> = first.iter().zip(second).map(|(a, b)| dot(*a, *b)).collect();
                let y = |k| screening(&self.mesh, k, self.power(a.kappa()) + self.power(b.kappa()), &rho);
                let mut exchange = vec![0.0; r.len()];
                for (k, factor) in multipoles(a, b) {
                    exchange.iter_mut().zip(y(k)).for_each(|(sum, y)| *sum += factor * y);
                }
                if i == j {
                    let all = y(0);
                    for (x, other) in local.iter_mut().zip(&self.levels) {
                        let number = seen(other, a);
                        x.iter_mut().zip(&all).for_each(|(x, y)| *x += number * y);
                    }
                    let number = seen(a, a);
                    local[i].iter_mut().zip(&exchange).for_each(|(x, y)| *x -= number * y);
                } else {
                    let (one, two) = (seen(a, b), seen(b, a));
                    add(&mut source[i], second, |t| one * exchange[t] / r[t]);
                    add(&mut source[j], first, |t| two * exchange[t] / r[t]);
                }
            }
        }
        (local, source)
    }

    fn power(&self, kappa: f64) -> f64 {
        gamma(kappa, self.setting.z, self.setting.c)
    }

    /// Integral of u v for two orbitals with this kappa.
    fn overlap(&self, kappa: f64, u: &Orbital, v: &Orbital) -> f64 {
        self.mesh.integral(2.0 * self.power(kappa), |i| dot(u[i], v[i]))
    }

    /// The other levels with the kappa of level i and with a smaller n, or a larger one.
    fn partners(&self, i: usize, larger: bool) -> Vec<usize> {
        let a = &self.levels[i];
        let partner = |b: &Level| b.kappa() == a.kappa() && if larger { b.n > a.n } else { b.n < a.n };
        (0..self.levels.len()).filter(|j| partner(&self.levels[*j])).collect()
    }

    /// Indices of the levels from the smallest n to the largest.
    fn order(&self) -> Vec<usize> {
        let mut order: Vec<usize> = (0..self.levels.len()).collect();
        order.sort_by_key(|i| self.levels[*i].n);
        order
    }

    /// Makes the integrals of all orbitals 1, and orbitals with the same kappa orthogonal.
    fn orthonormal(&mut self) {
        for i in self.order() {
            let kappa = self.levels[i].kappa();
            let mut u = std::mem::take(&mut self.orbitals[i]);
            for j in self.partners(i, false) {
                let part = self.overlap(kappa, &u, &self.orbitals[j]);
                add(&mut u, &self.orbitals[j], |_| -part);
            }
            let size = self.overlap(kappa, &u, &u).sqrt();
            u.iter_mut().flatten().for_each(|x| *x /= size);
            self.orbitals[i] = u;
        }
    }

    /// The levels after the start: the mean energy with the exact exchange in the orbitals of the start.
    pub(super) fn first_levels(&mut self) {
        let (local, source) = self.interactions();
        for (i, u) in self.orbitals.iter().enumerate() {
            let x = |t: usize| local[i][t] - self.x[t].min(self.cut);
            let change = |t: usize| square(u[t]) * x(t) / self.mesh.r[t] - dot(u[t], source[i][t]);
            self.levels[i].energy += self.mesh.integral(2.0 * self.power(self.levels[i].kappa()), change);
        }
    }

    /// New orbitals from the old ones, and their multipliers (section 3.2 of the specification). The multiplier
    /// of a level with itself is its energy.
    fn improve(&self, local: &[Vec<f64>], source: &[Orbital]) -> Result<(Vec<Orbital>, Vec<Vec<f64>>), Fault> {
        let Setting { z, electrons, c, sphere, .. } = *self.setting;
        let count = self.levels.len();
        let (mut orbitals, mut multipliers) = (vec![vec![]; count], vec![vec![0.0; count]; count]);
        for i in self.order().into_iter().rev() {
            let a = self.levels[i];
            let field = Field::new(&self.mesh, &local[i], z, c, sphere);
            let mut right = source[i].clone();
            for j in self.partners(i, true).into_iter().filter(|j| !(a.is_full() && self.levels[*j].is_full())) {
                let factor = self.levels[j].electrons * multipliers[j][i] / a.electrons;
                add(&mut right, &self.orbitals[j], |_| factor);
            }
            let inner = [self.partners(i, false), vec![i]].concat();
            // An electron of an atom always sees at least this charge, so its level is below the one of hydrogen
            let part = ((z - electrons + 1e-9).floor() + 1.0) / a.n as f64;
            let highest = if part > 0.0 { -0.5 * part * part } else { -0.01 };
            let (mut energy, mut tries) = (a.energy.min(highest), 0);
            let fault = |error| Fault::from(error).at(a.n as usize, Some(a.l as usize));
            let factors = loop {
                let green = field.green(energy, a.l, a.kappa()).map_err(fault)?;
                if let Some((orbital, factors)) = self.orbital(&green, i, &inner, &right) {
                    orbitals[i] = orbital;
                    break factors;
                }
                if tries == 3 {
                    return Err(fault(Error::NoResult));
                }
                (energy, tries) = (1.01 * energy, tries + 1);
            };
            inner.iter().zip(&factors).for_each(|(j, factor)| multipliers[i][*j] = *factor);
            multipliers[i][i] += energy;
        }
        Ok((orbitals, multipliers))
    }

    /// The orbital i = G right + sum of factor G u over the orbitals u of `inner`, with the overlap 1 with its
    /// old one and 0 with the others. None if the energy is too near to a level or gives no such factors.
    fn orbital(&self, green: &Green, i: usize, inner: &[usize], right: &Orbital) -> Option<(Orbital, Vec<f64>)> {
        if !(green.distance >= POLE) {
            return None;
        }
        let overlap = |u: &Orbital, v: &Orbital| self.overlap(self.levels[i].kappa(), u, v);
        let mut orbital = green.apply(right);
        let parts: Vec<Orbital> = inner.iter().map(|j| green.apply(&self.orbitals[*j])).collect();
        let sizes: Vec<f64> = parts.iter().map(|part| overlap(part, part).sqrt()).collect();
        let row = |j: &usize| -> Vec<f64> {
            let old = &self.orbitals[*j];
            let wanted = if *j == i { 1.0 } else { 0.0 };
            let row = parts.iter().zip(&sizes).map(|(part, size)| overlap(old, part) / size);
            row.chain([wanted - overlap(old, &orbital)]).collect()
        };
        let mut rows: Vec<Vec<f64>> = inner.iter().map(row).collect();
        if !(solve(&mut rows, true) >= PIVOT) {
            return None;
        }
        let factors: Vec<f64> = rows.iter().zip(&sizes).map(|(row, size)| row[inner.len()] / size).collect();
        parts.iter().zip(&factors).for_each(|(part, factor)| add(&mut orbital, part, |_| *factor));
        Some((orbital, factors))
    }

    /// Repeats until the orbitals do not change, with a `part` of each change and the method of Anderson.
    pub(super) fn hartree_fock(&mut self, part: f64, iterations: usize) -> Result<(), Fault> {
        self.orthonormal();
        // with these weights a sum of products is the integral, times the electrons of each level
        let mut weights: Vec<f64> = vec![];
        for level in &self.levels {
            weights.extend(self.mesh.r.iter().flat_map(|r| [level.electrons * self.mesh.step * r; 2]));
        }
        let flat = |u: &[Orbital]| -> Vec<f64> { u.iter().flatten().flatten().copied().collect() };
        let (mut history, mut unbound, mut size) = (vec![], 0, 0.0);
        for i in 1..=iterations {
            self.iterations += 1;
            let (local, source) = self.interactions();
            let (orbitals, multipliers) = self.improve(&local, &source)?;
            let mut x = flat(&self.orbitals);
            let change: Vec<f64> = flat(&orbitals).iter().zip(&x).map(|(new, old)| new - old).collect();
            size = change.iter().zip(&weights).map(|(x, weight)| weight * x * x).sum::<f64>().sqrt();
            if !size.is_finite() {
                return Err(Error::NoResult.into());
            }
            let mut moved = 0.0_f64;
            for (i, level) in self.levels.iter_mut().enumerate() {
                moved = moved.max((multipliers[i][i] - level.energy).abs());
                level.energy = multipliers[i][i];
            }
            let done = size < TOLERANCE && moved < TOLERANCE * (0.01 * self.setting.z * self.setting.z).max(1.0);
            let highest = self.levels.iter().max_by(|a, b| a.energy.total_cmp(&b.energy));
            let highest = highest.filter(|level| level.energy >= 0.0);
            unbound = if i > 15 && highest.is_some() { unbound + 1 } else { 0 };
            if let Some(level) = highest.filter(|_| done || unbound == 10) {
                return Err(Fault::from(Error::NotBound).at(level.n as usize, Some(level.l as usize)));
            }
            if done {
                let right = |(a, u): (&Level, &Orbital)| zeros(u) == a.n - a.l - 1;
                let right = self.levels.iter().zip(&self.orbitals).all(right);
                self.average(&local, &source);
                return right.then_some(()).ok_or(Fault::new(Error::NotConverged, size));
            }
            mix(&mut x, &mut history, change, part, |i| weights[i]);
            history.truncate(6);
            self.orbitals.iter_mut().flatten().flatten().zip(x).for_each(|(u, x)| *u = x);
            self.orthonormal();
        }
        Err(Fault::new(Error::NotConverged, size))
    }

    /// Another start: r of the levels of the last shell is multiplied with these numbers, for j = l - 1/2 and
    /// for l + 1/2.
    pub(super) fn stretch(&mut self, factors: [f64; 2]) {
        let last = self.levels.iter().max_by(|a, b| a.energy.total_cmp(&b.energy)).map(|a| (a.n, a.l));
        for (level, u) in self.levels.iter().zip(&mut self.orbitals).filter(|(a, _)| Some((a.n, a.l)) == last) {
            let factor = factors[(level.two_j > 2 * level.l) as usize];
            let shift = (libm::log(factor) / self.mesh.step).round() as isize;
            let value = |i: usize| u.get(i.saturating_add_signed(-shift)).copied().unwrap_or_default();
            *u = (0..u.len()).map(value).collect();
        }
    }

    /// The density, and x and the exchange energy as means over the electrons at each point. With them
    /// the energies are the same sums as in the local density: (10) and the virial theorem.
    fn average(&mut self, local: &[Vec<f64>], source: &[Orbital]) {
        self.set_density(1.0);
        let mean = |t: usize| {
            let level = |(i, a): (usize, &Level)| {
                let u = self.orbitals[i][t];
                a.electrons * (square(u) * local[i][t] - self.mesh.r[t] * dot(u, source[i][t]))
            };
            let sum: f64 = self.levels.iter().enumerate().map(level).sum();
            if self.density[t] > 0.0 {
                sum / self.density[t]
            } else {
                0.0
            }
        };
        self.x = (0..self.mesh.r.len()).map(mean).collect();
        let values = self.mesh.r.iter().zip(self.x.iter().zip(&self.coulomb));
        let exchange = values.map(|(r, (x, coulomb))| 0.5 * (x - coulomb) / r);
        self.gas = exchange.map(|energy| [energy, energy * 4.0 / 3.0]).collect();
    }
}

/// Zeros of P between the nucleus and its largest value. The exchange can make more of them farther outside.
fn zeros(u: &Orbital) -> u32 {
    let largest = (0..u.len()).max_by(|i, j| u[*i][0].abs().total_cmp(&u[*j][0].abs())).unwrap_or(0);
    u[..=largest].windows(2).filter(|u| u[0][0] * u[1][0] < 0.0).count() as u32
}

#[cfg(test)]
#[path = "../tests/hartree_fock.rs"]
mod tests;
