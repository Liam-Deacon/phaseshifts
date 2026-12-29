//! Gauss-Legendre quadrature between 0 and 1.

use std::f64::consts::PI;

/// Points and weights. A rule with n points is exact for polynomials up to the power 2 n - 1.
pub(crate) type Rule = Vec<(f64, f64)>;

/// Zeros of the Legendre polynomial P_n with Newton's method, weights 2/((1 - x^2) P_n'(x)^2) on
/// the range -1 to 1 (DLMF 3.5).
pub(crate) fn gauss(points: usize) -> Rule {
    let n = points as f64;
    let mut rule = Vec::with_capacity(points);
    for i in 0..points {
        let mut x = -libm::cos(PI * (i as f64 + 0.75) / (n + 0.5));
        let mut slope = 0.0;
        for _ in 0..10 {
            let (mut before, mut now) = (1.0, x);
            for k in 2..=points {
                let k = k as f64;
                (before, now) = (now, ((2.0 * k - 1.0) * x * now - (k - 1.0) * before) / k);
            }
            slope = n * (x * now - before) / (x * x - 1.0);
            x -= now / slope;
        }
        rule.push((0.5 * (1.0 + x), 1.0 / ((1.0 - x * x) * slope * slope)));
    }
    rule
}
