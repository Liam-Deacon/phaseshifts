//! Model atoms with closed formulas for the tests of the crystal potential (no real atoms), and
//! tables of them. The functions come from libm and not from the system, and `powi` is not used,
//! so that these inputs of the tests have the same bits on all systems.
#![allow(dead_code)] // each test file needs only a part
use phaseshifts_core::Atom;
use std::f64::consts::PI;

/// Density as a sum of c r^p exp(-b r), or one Gaussian c exp(-b r^2).
#[derive(Clone)]
pub struct Model {
    pub charge: f64,
    pub electrons: f64,
    pub terms: Vec<(f64, i32, f64)>,
    pub gaussian: bool,
}

/// x^n for n >= 0. The result of `powi` depends on the system.
fn power(x: f64, n: i32) -> f64 {
    (0..n).map(|_| x).product()
}

/// Electrons in shells (number, p, zeta) with the density of r^(2p - 2) exp(-2 zeta r).
pub fn shells(charge: f64, shells: &[(f64, i32, f64)]) -> Model {
    let factorial = |n: i32| (1..=n).map(f64::from).product::<f64>();
    let term = |&(n, p, z): &(f64, i32, f64)| {
        (n * power(2.0 * z, 2 * p + 1) / (4.0 * PI * factorial(2 * p)), 2 * p - 2, 2.0 * z)
    };
    let electrons = shells.iter().map(|s| s.0).sum();
    Model { charge, electrons, terms: shells.iter().map(term).collect(), gaussian: false }
}

/// E(Z, gamma) of the specification.
pub fn e(charge: f64, gamma: f64) -> Model {
    ion(charge, charge, gamma)
}

pub fn ion(charge: f64, electrons: f64, gamma: f64) -> Model {
    shells(charge, &[(electrons, 1, gamma / 2.0)])
}

/// G(N, beta) of the specification.
pub fn g(electrons: f64, beta: f64) -> Model {
    let terms = vec![(electrons * libm::pow(beta / PI, 1.5), 0, beta)];
    Model { charge: electrons, electrons, terms, gaussian: true }
}

/// M13 of the specification.
pub fn m13() -> Model {
    shells(13.0, &[(2.0, 1, 12.7), (8.0, 2, 4.425), (3.0, 3, 3.5 / 3.0)])
}

/// A heavy atom with 79 electrons in six shells.
pub fn m79() -> Model {
    shells(79.0, &[(2.0, 1, 78.0), (8.0, 2, 37.0), (18.0, 3, 20.0), (32.0, 4, 11.5), (18.0, 5, 6.0), (1.0, 6, 1.9)])
}

pub fn logarithmic(first: f64, step: f64, last: f64) -> Vec<f64> {
    let n = (libm::log(last / first) / step).ceil() as i32;
    (0..=n).map(|i| first * libm::exp(step * i as f64)).collect()
}

impl Model {
    pub fn density(&self, r: f64) -> f64 {
        let exponent = |b: f64| if self.gaussian { -b * r * r } else { -b * r };
        self.terms.iter().map(|(c, p, b)| c * power(r, *p) * libm::exp(exponent(*b))).sum()
    }

    /// J_k(x), only for shells: integral of t^(p + 1) exp(-b t) (t - x)^k/k!.
    pub fn j(&self, k: i32, x: f64) -> f64 {
        assert!(!self.gaussian);
        let part = |&(c, p, b): &(f64, i32, f64)| {
            // (t - x + x)^(p + 1) with the binomial formula
            let mut sum = 0.0;
            for i in 0..=p + 1 {
                let binomial = (0..i).map(|m| f64::from(p + 1 - m) / f64::from(m + 1)).product::<f64>();
                let factorials = (k + 1..=k + i).map(f64::from).product::<f64>();
                sum += binomial * power(x, p + 1 - i) * factorials / power(b, k + i + 1);
            }
            c * libm::exp(-b * x) * sum
        };
        self.terms.iter().map(part).sum()
    }

    pub fn potential(&self, r: f64) -> f64 {
        -4.0 * PI * self.j(1, r) / r - (self.charge - self.electrons) / r
    }

    /// Atom of the program from a table on a logarithmic mesh which starts at 1e-6.
    pub fn atom(&self, step: f64, last: f64) -> Atom {
        self.on(&logarithmic(1e-6, step, last))
    }

    pub fn on(&self, r: &[f64]) -> Atom {
        let density: Vec<f64> = r.iter().map(|r| self.density(*r)).collect();
        Atom::new(r, &density, self.charge, self.electrons).unwrap()
    }
}
