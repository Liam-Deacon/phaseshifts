//! Regular solution of the radial Dirac equation from r = 0 to the muffin-tin radius.
//!
//! In Hartree units, with P = r g, Q = r f, U = r V and the energy E without the rest energy:
//!
//! ```text
//! r P' = -kappa P + (r (E + 2 c^2) - U)/c Q
//! r Q' =  kappa Q - (r E - U)/c P
//! ```
//!
//! U is a cubic polynomial in each piece of the mesh. So P and Q are power series with a
//! short recurrence: multiplied by r^gamma around r = 0, and Taylor series everywhere else.
//! The number of terms follows from the tolerance.
//!
//! Errors: for two solutions of the same equation P1 Q2 - Q1 P2 does not depend on r. A small
//! error (dP, dQ) made anywhere therefore changes the phase in proportion to P dQ - Q dP at
//! this place, and the sum of the absolute values limits the change of the phase. A change dV
//! of the potential adds the integral of |dV| (P^2 + Q^2)/c in the same way.

use crate::potential::Potential;
use crate::spline::{shift, Cubic};

const MAX_TERMS: usize = 60;
/// Steps in addition to one per mesh interval. Enough for 20000 radians inside of the sphere.
const MAX_STEPS: usize = 20_000;
/// Rounding error of one step, relative to the largest term of the series.
const ROUNDING: f64 = 4.0 * f64::EPSILON;

pub(crate) struct Solution {
    pub p: f64,
    pub q: f64,
    /// Sum of |P dQ| + |Q dP| for the neglected terms and rounding.
    pub error: f64,
    /// The same for the estimated error of the interpolated potential.
    pub mesh_error: f64,
}

/// `None` if the series does not converge or a number is too large.
pub(crate) fn integrate(potential: &Potential, energy: f64, kappa: f64, c: f64, tolerance: f64) -> Option<Solution> {
    let upper = (energy + 2.0 * c * c) / c; // factor of r Q in the first equation
    let lower = energy / c; // factor of r P in the second equation
    let mut steps = 0;
    let mut y = Solution { p: 0.0, q: 0.0, error: 0.0, mesh_error: 0.0 };

    for piece in &potential.pieces {
        let mut r = piece.start;
        while r < piece.end {
            // U/c around r
            let s = r - piece.start;
            let a = shift(piece.u, s).map(|x| x / c);
            // Longest step: a part of the distance to r = 0, and a part of the wave length.
            let limit = if r == 0.0 {
                1.0 / (2.0 * c * a[0].abs() + (2.0 * c * (lower + a[1].abs())).sqrt())
            } else {
                let rate = (kappa * kappa + ((r * upper - a[0]) * (r * lower - a[0])).abs()).sqrt();
                r * (2.0 / rate).min(0.25)
            };
            let parts = ((piece.end - r) / limit).ceil();
            let mut next = if parts == 1.0 { piece.end } else { r + (piece.end - r) / parts };
            let (h, sum, ratio) = loop {
                let h = next - r; // exact, in contrast to the length before it was added
                steps += 1;
                if !(h > 0.0) || steps > MAX_STEPS + potential.pieces.len() {
                    return None;
                }
                let up = [(r * upper - a[0]), (upper - a[1]) * h, -a[2] * h * h, -a[3] * h * h * h];
                let low = [(r * lower - a[0]), (lower - a[1]) * h, -a[2] * h * h, -a[3] * h * h * h];
                let sum = if r == 0.0 {
                    origin_series(potential.charge, c, &up, &low, kappa, tolerance)
                } else {
                    taylor_series(y.p, y.q, h / r, &up, &low, kappa, tolerance)
                };
                if let Some(sum) = sum {
                    // The neglected terms are smaller than the last ones by about this ratio.
                    let strength = dot(&up.map(f64::abs), &[1.0; 4]) * dot(&low.map(f64::abs), &[1.0; 4]);
                    let ratio = if r == 0.0 {
                        strength.sqrt().max(1.0) / sum.terms
                    } else {
                        h / r * (1.0 + (kappa * kappa + strength).sqrt() / sum.terms)
                    };
                    break (h, sum, ratio);
                }
                next = r + 0.5 * h;
            };
            let tail = 2.0 * ratio.min(1.0);
            let (p_max, q_max) = (sum.p_max.max(sum.p.abs()), sum.q_max.max(sum.q.abs()));
            y.error += p_max * (tail * sum.q_last + ROUNDING * q_max) + q_max * (tail * sum.p_last + ROUNDING * p_max);
            let density = 0.5 * (y.p * y.p + y.q * y.q + sum.p * sum.p + sum.q * sum.q);
            let du = |x: f64| piece.difference.iter().map(|d| shift(*d, x)[0].abs()).fold(0.0, f64::max);
            y.mesh_error += (du(s) + 4.0 * du(s + 0.5 * h) + du(s + h)) / 6.0 / next * density * h / c;
            (y.p, y.q) = (sum.p, sum.q);
            if y.p.abs().max(y.q.abs()) > 1e60 {
                y.p *= 1e-60;
                y.q *= 1e-60;
                y.error *= 1e-120;
                y.mesh_error *= 1e-120;
            }
            r = next;
        }
    }
    (y.p.is_finite() && y.q.is_finite()).then_some(y)
}

/// Sums of both series, their largest terms, and the largest one of the last four terms.
#[derive(Default)]
pub struct Sums {
    pub p: f64,
    pub q: f64,
    p_max: f64,
    q_max: f64,
    p_last: f64,
    q_last: f64,
    terms: f64,
    small: i32,
}

impl Sums {
    /// Add one term to each. True after four terms in sequence below the tolerance: a new term
    /// depends on the four before it, so all others are small too. Fewer are not enough, for
    /// example if the potential has only even powers of r.
    fn add(&mut self, p: f64, q: f64, tolerance: f64) -> bool {
        self.p += p;
        self.q += q;
        self.terms += 1.0;
        self.p_max = self.p_max.max(p.abs());
        self.q_max = self.q_max.max(q.abs());
        if p.abs() <= tolerance * self.p_max && q.abs() <= tolerance * self.q_max {
            self.small += 1;
            self.p_last = self.p_last.max(p.abs());
            self.q_last = self.q_last.max(q.abs());
        } else {
            (self.small, self.p_last, self.q_last) = (0, 0.0, 0.0);
        }
        self.small == 4
    }
}

/// P and Q at r + h from their values at r > 0. With t = (r' - r)/h the terms follow from
/// (n + 1) p[n+1] = h/r (-(kappa + n) p[n] + sum_j up[j] q[n-j]), and the same for q.
pub fn taylor_series(p: f64, q: f64, step: f64, up: &Cubic, low: &Cubic, kappa: f64, tolerance: f64) -> Option<Sums> {
    let mut sums = Sums::default();
    sums.add(p, q, tolerance);
    let (mut p, mut q) = ([p, 0.0, 0.0, 0.0], [q, 0.0, 0.0, 0.0]);
    for n in (0..MAX_TERMS).map(|n| n as f64) {
        let factor = step / (n + 1.0);
        let p_next = factor * (dot(up, &q) - (kappa + n) * p[0]);
        let q_next = factor * ((kappa - n) * q[0] - dot(low, &p));
        p = [p_next, p[0], p[1], p[2]];
        q = [q_next, q[0], q[1], q[2]];
        if sums.add(p_next, q_next, tolerance) {
            return Some(sums);
        }
    }
    None
}

/// P and Q at h, without the common factor h^gamma, from the series
/// P = r^gamma sum p[n] r^n with gamma = sqrt(kappa^2 - (Z/c)^2). It is valid for a
/// potential which is finite at r = 0 too (Z = 0, gamma = |kappa|).
pub fn origin_series(z: f64, c: f64, up: &[f64; 4], low: &[f64; 4], kappa: f64, tolerance: f64) -> Option<Sums> {
    let a0 = -z / c;
    let gamma = ((kappa.abs() * c - z.abs()) * (kappa.abs() * c + z.abs())).sqrt() / c; // exact also for Z near c
    let (p0, q0) = if kappa < 0.0 { (1.0, a0 / (gamma - kappa)) } else { (-a0 / (gamma + kappa), 1.0) };
    let mut sums = Sums::default();
    sums.add(p0, q0, tolerance);
    let (mut p, mut q) = ([p0, 0.0, 0.0], [q0, 0.0, 0.0]);
    for n in (1..=MAX_TERMS).map(|n| n as f64) {
        let right_p = up[1] * q[0] + up[2] * q[1] + up[3] * q[2];
        let right_q = -(low[1] * p[0] + low[2] * p[1] + low[3] * p[2]);
        let determinant = n * (2.0 * gamma + n);
        let p_next = ((gamma + n - kappa) * right_p - a0 * right_q) / determinant;
        let q_next = ((gamma + n + kappa) * right_q + a0 * right_p) / determinant;
        p = [p_next, p[0], p[1]];
        q = [q_next, q[0], q[1]];
        if sums.add(p_next, q_next, tolerance) {
            return Some(sums);
        }
    }
    None
}

fn dot(a: &[f64; 4], b: &[f64; 4]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2] + a[3] * b[3]
}
