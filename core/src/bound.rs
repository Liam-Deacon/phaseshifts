//! One bound level of a free atom: the solution of the radial Dirac equation of dirac.rs which vanishes
//! at r = 0 and far away. The energy E < 0 does not contain the rest energy.

use crate::dirac::{origin_series, taylor_series};
use crate::mesh::Mesh;
use crate::spline::{shift, spline, Cubic};
use crate::Error;

const TOLERANCE: f64 = 1e-16;
/// A level ends where it is exp(-42) times smaller than at its last turning point.
const FAR: f64 = 42.0;

/// Potential of an atom on a mesh.
pub(crate) struct Field<'a> {
    mesh: &'a Mesh,
    charge: f64,
    c: f64,
    /// r V at each point, and its slope without the part of the sphere.
    u: Vec<f64>,
    pub slope: Vec<f64>,
    /// From the nucleus to the first point, and from each point to the next one, outward and inward.
    first: Step,
    outward: Vec<Step>,
    inward: Vec<Step>,
    /// Smallest value of V + Z/r, or 0.
    lowest: f64,
}

/// From r to r + length, with r V/c as a polynomial of the part of the length.
struct Step {
    r: f64,
    length: f64,
    u: Cubic,
}

impl Step {
    fn new(r: f64, length: f64, u: Cubic, c: f64) -> Self {
        let square = length * length;
        Step { r, length, u: [u[0] / c, u[1] * length / c, u[2] * square / c, u[3] * square * length / c] }
    }

    /// Factors of the series for `energy` = E/c + 2c or E/c.
    fn factors(&self, energy: f64) -> [f64; 4] {
        [self.r * energy - self.u[0], self.length * energy - self.u[1], -self.u[2], -self.u[3]]
    }

    fn take(&self, [p, q]: [f64; 2], [upper, lower]: [f64; 2], kappa: f64) -> Option<[f64; 2]> {
        let (up, low) = (self.factors(upper), self.factors(lower));
        let sums = taylor_series(p, q, self.length / self.r, &up, &low, kappa, TOLERANCE)?;
        Some([sums.p, sums.q])
    }
}

/// sqrt(kappa^2 - (Z/c)^2): near the nucleus P and Q are proportional to this power of r.
pub(crate) fn gamma(kappa: f64, charge: f64, c: f64) -> f64 {
    ((kappa.abs() - charge / c) * (kappa.abs() + charge / c)).sqrt()
}

impl<'a> Field<'a> {
    /// `x`: r V + Z at each point, without the Watson sphere. The sphere (charge, radius) adds
    /// -charge/max(r, radius), which is exact here: linear or constant in each interval.
    pub fn new(mesh: &'a Mesh, x: &[f64], charge: f64, c: f64, (sphere, radius): (f64, f64)) -> Self {
        let (r, last) = (&mesh.r, mesh.r.len() - 1);
        let knots: Vec<f64> = [0.0].iter().chain(r).copied().collect();
        let values: Vec<f64> = [0.0].iter().chain(x).map(|x| x - charge).collect();
        let mut pieces = spline(&knots, &values);
        pieces.push(shift(pieces[last], r[last] - r[last - 1]));
        let slope = pieces[1..].iter().map(|piece| piece[1]).collect();
        for (i, piece) in pieces.iter_mut().enumerate() {
            let inside = i <= mesh.sphere;
            piece[0] -= if inside { sphere * knots[i] / radius } else { sphere };
            piece[1] -= if inside { sphere / radius } else { 0.0 };
        }
        let u: Vec<f64> = pieces[1..].iter().map(|piece| piece[0]).collect();
        let lowest = u.iter().zip(r).map(|(u, r)| (u + charge) / r).fold(0.0, f64::min);
        let steps = || r.windows(2).map(|r| (r[0], r[1], r[1] - r[0])).zip(&pieces[1..]);
        let outward = steps().map(|((r, _, length), piece)| Step::new(r, length, *piece, c)).collect();
        let inward = steps().map(|((_, r, length), piece)| Step::new(r, -length, shift(*piece, length), c)).collect();
        Field { mesh, charge, c, u, slope, first: Step::new(0.0, r[0], pieces[0], c), outward, inward, lowest }
    }

    /// Energy of the level n, l, kappa. `orbital` gets P and Q, the integral of P^2 + Q^2 is 1.
    /// `guess`: the energy in a similar potential, or 0.
    pub fn level(&self, [n, l]: [u32; 2], kappa: f64, guess: f64, orbital: &mut [[f64; 2]]) -> Result<f64, Error> {
        // Lower limit: the level of a point charge plus the lowest value of the other part of the potential
        let x = self.charge / self.c / (n as f64 - kappa.abs() + gamma(kappa, self.charge, self.c));
        let square = 1.0 + x * x;
        let point = -self.c * self.c * x * x / (square + square.sqrt());
        let (mut low, mut high) = (1.001 * (point + self.lowest) - 1e-3, -1e-7);
        let mut energy = guess;
        for _ in 0..200 {
            if !(high - low > -1e-13 * low) {
                break;
            }
            if !(low < energy && energy < high) {
                energy = -(low * high).sqrt();
            }
            let change = self.trial(energy, [n, l], kappa, orbital).ok_or(Error::NoResult)?;
            if change.abs() < 1e-11 * -energy {
                return Ok(energy + change);
            }
            *(if change > 0.0 { &mut low } else { &mut high }) = energy;
            energy += change;
        }
        // no such level, or only one which is too large for the mesh
        let r = &self.mesh.r;
        let near_end = r.iter().position(|x| *x > 0.9 * r[r.len() - 1]).unwrap_or(0);
        Err(if self.allowed(l, high, near_end) { Error::LongTail } else { Error::NotBound })
    }

    /// The kinetic energy at a point is positive, with (l + 1/2)^2 for l (l + 1).
    fn allowed(&self, l: u32, energy: f64, i: usize) -> bool {
        let (l, r) = (l as f64 + 0.5, self.mesh.r[i]);
        l * l < 2.0 * r * (r * energy - self.u[i])
    }

    /// Solutions from both ends for one energy, joined at the first point beyond the last turning point.
    /// The result is the correction of the energy, or infinite if the number of zeros is wrong. Their
    /// number up to this point must be n - l - 1, and it grows with the energy.
    fn trial(&self, energy: f64, [n, l]: [u32; 2], kappa: f64, orbital: &mut [[f64; 2]]) -> Option<f64> {
        let (c, last) = (self.c, self.mesh.r.len() - 1);
        let energies = [energy / c + 2.0 * c, energy / c];
        let Some(turn) = (0..=last).rev().find(|i| self.allowed(l, energy, *i)) else {
            return Some(f64::INFINITY);
        };
        let middle = turn + 1;
        if middle >= last {
            return Some(f64::NEG_INFINITY);
        }
        self.solve_outward(energies, kappa, &mut orbital[..=middle])?;
        let zeros = orbital[..=middle].windows(2).filter(|u| u[0][0] * u[1][0] < 0.0).count() as u32;
        if zeros != n - l - 1 {
            return Some(if zeros < n - l - 1 { f64::INFINITY } else { f64::NEG_INFINITY });
        }
        let end = self.end(energies, kappa, middle, FAR);
        let [p, q] = orbital[middle];
        self.solve_inward(energies, kappa, middle, &mut orbital[..=end])?;
        let scale = p / orbital[middle][0];
        orbital[middle..=end].iter_mut().flatten().for_each(|x| *x *= scale);
        let step = q - orbital[middle][1];
        orbital[end + 1..].fill([0.0; 2]);
        let norm = self.mesh.integral(2.0 * gamma(kappa, self.charge, c), |i| square(orbital[i]));
        orbital.iter_mut().flatten().for_each(|x| *x /= norm.sqrt());
        Some(c * p * step / norm)
    }

    /// The solution which is regular at the nucleus.
    fn solve_outward(&self, energies: [f64; 2], kappa: f64, orbital: &mut [[f64; 2]]) -> Option<()> {
        let [up, low] = energies.map(|energy| self.first.factors(energy));
        let start = origin_series(self.charge, self.c, &up, &low, kappa, TOLERANCE)?;
        orbital[0] = [start.p, start.q];
        for i in 0..orbital.len() - 1 {
            orbital[i + 1] = self.outward[i].take(orbital[i], energies, kappa)?;
        }
        Some(())
    }

    /// The solution which vanishes far away, from the last point of `orbital` to the point `first`.
    fn solve_inward(&self, energies: [f64; 2], kappa: f64, first: usize, orbital: &mut [[f64; 2]]) -> Option<()> {
        let end = orbital.len() - 1;
        let [decay, factor] = self.decay(energies, kappa, end);
        orbital[end] = [1e-30, 1e-30 * (kappa - decay.max(0.01 * self.mesh.r[end])) / factor];
        for i in (first..end).rev() {
            orbital[i] = self.inward[i].take(orbital[i + 1], energies, kappa)?;
        }
        Some(())
    }

    /// Far away P falls as r^(-decay), from the equations with constant factors. The second value is the
    /// first of these factors.
    fn decay(&self, energies: [f64; 2], kappa: f64, i: usize) -> [f64; 2] {
        let [up, low] = energies.map(|energy| self.mesh.r[i] * energy - self.u[i] / self.c);
        [(kappa * kappa - up * low).max(0.0).sqrt(), up]
    }

    /// The point where P is exp(-far) times smaller than at the point `middle`, or the last one.
    fn end(&self, energies: [f64; 2], kappa: f64, middle: usize, far: f64) -> usize {
        let r = &self.mesh.r;
        let (mut end, mut fallen) = (middle, 0.0);
        while end < r.len() - 1 && fallen < far {
            fallen += self.decay(energies, kappa, end)[0] * (r[end + 1] / r[end] - 1.0);
            end += 1;
        }
        end
    }

    /// The inverse of H - `energy` for any energy below 0 which is not a level, (11) and (12) of the
    /// specification of Hartree-Fock.
    pub fn green(&self, energy: f64, l: u32, kappa: f64) -> Result<Green<'a>, Error> {
        let (r, last) = (&self.mesh.r, self.mesh.r.len() - 1);
        let energies = [energy / self.c + 2.0 * self.c, energy / self.c];
        // without a turning point the kinetic energy times r^2 is largest there
        let kinetic = |i: &usize| r[*i] * (r[*i] * energy - self.u[*i]);
        let turn = (0..=last).rev().find(|i| self.allowed(l, energy, *i));
        let turn = turn.or_else(|| (0..last).max_by(|i, j| kinetic(i).total_cmp(&kinetic(j)))).unwrap_or(last);
        if turn + 1 >= last {
            return Err(Error::LongTail);
        }
        // Beyond the end the solutions change by more than exp(2.25) in one step, too much for `Mesh::running`
        let end = self.end(energies, kappa, turn + 1, (2.25 / self.mesh.step).min(180.0));
        let mut solutions = [vec![[0.0; 2]; r.len()], vec![[0.0; 2]; r.len()]];
        self.solve_outward(energies, kappa, &mut solutions[0][..=end]).ok_or(Error::NoResult)?;
        self.solve_inward(energies, kappa, 0, &mut solutions[1][..=end]).ok_or(Error::NoResult)?;
        for solution in &mut solutions {
            let size = square(solution[turn + 1]).sqrt();
            solution.iter_mut().flatten().for_each(|x| *x /= size);
        }
        let [[p, q], [p_far, q_far]] = [&solutions[0], &solutions[1]].map(|solution| solution[turn + 1]);
        let w = self.c * (p * q_far - q * p_far);
        let power = 2.0 * gamma(kappa, self.charge, self.c);
        let slope = self.mesh.integral(0.0, |i| dot(solutions[0][i], solutions[1][i]));
        Ok(Green { mesh: self.mesh, solutions, w, power, distance: (w / (energy * slope)).abs() })
    }
}

/// The inverse of H - E for one E.
pub(crate) struct Green<'a> {
    mesh: &'a Mesh,
    /// From the nucleus and from outside, w = c (P1 Q2 - Q1 P2) is the same at each point.
    solutions: [Vec<[f64; 2]>; 2],
    w: f64,
    power: f64,
    /// Distance from E to the next level as a part of E (13).
    pub distance: f64,
}

impl Green<'_> {
    /// The solution of (H - E) u = source.
    pub fn apply(&self, source: &[[f64; 2]]) -> Vec<[f64; 2]> {
        let [near, far] = &self.solutions;
        let inside = self.mesh.running(|i| dot(near[i], source[i]));
        let outside = self.mesh.outside(|i| dot(far[i], source[i]));
        let start = dot(near[0], source[0]) * self.mesh.r[0] / (self.power + 1.0);
        let value = |i: usize, k: usize| -(near[i][k] * outside[i] + far[i][k] * (start + inside[i])) / self.w;
        (0..source.len()).map(|i| [value(i, 0), value(i, 1)]).collect()
    }
}

pub(crate) fn dot(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}

/// P^2 + Q^2
pub(crate) fn square([p, q]: [f64; 2]) -> f64 {
    p * p + q * q
}
