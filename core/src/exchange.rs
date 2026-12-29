//! Exchange and correlation in a free electron gas, in Hartree. Exchange: W. Kohn and L. J. Sham, Phys.
//! Rev. 140, A1133 (1965), equations 2.17 to 2.19.

use std::f64::consts::PI;

/// Local exchange potential -3/2 alpha (3 n/pi)^(1/3) for the density n in electrons per cubic
/// Bohr. alpha = 2/3 is the value for the fastest electrons of the gas (Kohn and Sham), alpha = 1
/// the mean over all of them (Slater).
pub fn exchange(alpha: f64, density: f64) -> f64 {
    -1.5 * alpha * libm::cbrt(3.0 * density / PI)
}

/// The same for electrons with the speed of light c: energy for each electron, and potential.
/// A. H. MacDonald and S. H. Vosko, J. Phys. C 12, 2977 (1979).
pub(crate) fn relativistic_exchange(alpha: f64, density: f64, c: f64) -> [f64; 2] {
    let potential = exchange(alpha, density);
    let b = libm::cbrt(3.0 * PI * PI * density) / c;
    let eta = (1.0 + b * b).sqrt();
    // (b eta - arsinh b)/b^2, for small b the first terms of its series
    let a = if b < 0.02 {
        b * (2.0 / 3.0 + b * b * (-1.0 / 5.0 + b * b * 3.0 / 28.0))
    } else {
        (b * eta - libm::asinh(b)) / (b * b)
    };
    [0.75 * potential * (1.0 - 1.5 * a * a), potential * (1.0 - 1.5 * b * a / eta)]
}

/// Correlation without spin: energy e for each electron, and potential e - x/6 de/dx with
/// x = (3/(4 pi n))^(1/6). S. H. Vosko, L. Wilk, M. Nusair, Can. J. Phys. 58, 1200 (1980).
pub(crate) fn correlation(density: f64) -> [f64; 2] {
    if !(density >= 1e-25) {
        return [0.0; 2];
    }
    const X0: f64 = -0.10498;
    const B: f64 = 3.72744;
    const C: f64 = 12.9352;
    let x = libm::cbrt(3.0 / (4.0 * PI * density)).sqrt();
    let square = |x: f64| x * x + B * x + C;
    let (q, y) = ((4.0 * C - B * B).sqrt(), 2.0 * x + B);
    let part = |x0: f64| {
        let factor = 2.0 * (B + 2.0 * x0);
        let energy = libm::log((x - x0) * (x - x0) / square(x)) + factor / q * libm::atan(q / y);
        [energy, 2.0 / (x - x0) - y / square(x) - 2.0 * factor / (q * q + y * y)]
    };
    let (first, second, weight) = (part(0.0), part(X0), B * X0 / square(X0));
    let [energy, slope] = [0, 1].map(|i| 0.0310907 * (first[i] - weight * second[i]));
    [energy, energy - x / 6.0 * slope]
}
