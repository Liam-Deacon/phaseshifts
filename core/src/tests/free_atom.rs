//! Tests of single parts of the free atom. The numbers A1 to A16 are from step3.md.
use crate::bound::{square, Field};
use crate::exchange::{correlation, relativistic_exchange};
use crate::mesh::Mesh;
use crate::{configuration, free_atom, AtomModel, AtomOptions, Error, Shell};
use std::f64::consts::PI;

const LIGHT: f64 = 137.035999177;

fn close(name: &str, value: f64, expected: f64, tolerance: f64) {
    println!("{name}: {value:.12}, difference {:.1e}", value - expected);
    assert!((value - expected).abs() <= tolerance, "{name}: {value:.15} instead of {expected:.15}");
}

fn shell(n: u32, l: u32, electrons: f64) -> Shell {
    Shell { n, l, electrons }
}

/// Level and orbital of a point charge, with the last two numbers of the call for a sphere.
fn point(z: f64, c: f64, n: u32, l: u32, kappa: f64, sphere: (f64, f64)) -> (Mesh, f64, Vec<[f64; 2]>) {
    let mesh = Mesh::new(1e-6 / z, 0.0125, 200.0, (sphere.0 != 0.0).then_some(sphere.1));
    let mut orbital = vec![[0.0; 2]; mesh.r.len()];
    let energy = Field::new(&mesh, &vec![0.0; mesh.r.len()], z, c, sphere).level([n, l], kappa, 0.0, &mut orbital);
    (mesh, energy.unwrap(), orbital)
}

#[test]
fn a1_levels_of_a_point_charge() {
    for (z, n, l, kappa, expected) in [
        (1.0, 1, 0, -1.0, -0.5000066566),
        (1.0, 2, 1, -2.0, -0.1250004160),
        (79.0, 1, 0, -1.0, -3434.5867743071),
        (79.0, 2, 1, -2.0, -797.0395483291),
        (79.0, 3, 2, -3.0, -349.9835613054),
        (92.0, 1, 0, -1.0, -4861.1979032174),
        (92.0, 4, 3, -4.0, -266.3894469171),
        (92.0, 7, 0, -1.0, -92.4407865281),
        (103.0, 1, 0, -1.0, -6392.5502915604),
    ] {
        let energy = point(z, LIGHT, n, l, kappa, (0.0, 1.0)).1;
        close(&format!("A1 Z = {z}, n = {n}, l = {l}"), energy, expected, 1e-10 + 1e-13 * expected.abs());
    }
    // all levels up to n = 7: the exact formula, and the same energy for both levels with the same |kappa|
    let mut worst = 0.0_f64;
    for (z, n) in [29.0, 79.0, 92.0].into_iter().flat_map(|z| (1..=7).map(move |n| (z, n))) {
        for l in 0..n.min(4) {
            for kappa in [-(l as f64) - 1.0, l as f64].into_iter().filter(|kappa| *kappa != 0.0) {
                let gamma = (kappa * kappa - z * z / LIGHT / LIGHT).sqrt();
                let x: f64 = z / LIGHT / (n as f64 - kappa.abs() + gamma);
                let exact = -LIGHT * LIGHT * x * x / (1.0 + x * x + (1.0 + x * x).sqrt());
                worst = worst.max((point(z, LIGHT, n, l, kappa, (0.0, 1.0)).1 / exact - 1.0).abs());
            }
        }
    }
    println!("A1 levels up to n = 7, largest relative error {worst:.1e}");
    assert!(worst < 1e-12);
    close("without relativity", point(29.0, 1e9, 3, 1, 1.0, (0.0, 1.0)).1, -0.5 * 29.0 * 29.0 / 9.0, 1e-9);
}

/// Orbitals with closed formulas: 1s for Z = 1 and 79, and 2p without relativity.
#[test]
fn orbitals_of_a_point_charge() {
    for z in [1.0, 79.0] {
        let (mesh, _, orbital) = point(z, LIGHT, 1, 0, -1.0, (0.0, 1.0));
        let gamma = (1.0 - z * z / LIGHT / LIGHT).sqrt();
        let factor = (2.0 * z).powf(2.0 * gamma + 1.0) / libm::tgamma(2.0 * gamma + 1.0);
        let worst = (0..mesh.r.len()).filter(|i| mesh.r[*i] < 12.0 / z).map(|i| {
            let exact = factor * mesh.r[i].powf(2.0 * gamma) * (-2.0 * z * mesh.r[i]).exp();
            (square(orbital[i]) / exact - 1.0).abs()
        });
        let worst = worst.fold(0.0, f64::max);
        println!("1s for Z = {z}: largest relative error of the density {worst:.1e}");
        assert!(worst < 1e-10);
    }
    // the logarithmic decay of the density of 2p is exactly 1 - 2/r (A16)
    let (mesh, _, orbital) = point(1.0, 1e9, 2, 1, -2.0, (0.0, 1.0));
    let log = |i: usize| (square(orbital[i]) / mesh.r[i] / mesh.r[i]).ln();
    let i = mesh.r.iter().position(|r| *r > 15.0).unwrap();
    let (h, r) = (mesh.step, mesh.r[i]);
    let slope = (8.0 * (log(i + 1) - log(i - 1)) - log(i + 2) + log(i - 2)) / (12.0 * h) / r;
    close("A16 decay of 2p", -slope, 1.0 - 2.0 / r, 1e-6);
}

/// A sphere with a radius much larger than the atom moves a level by -Q/R, and one with a very small radius
/// is a part of the nucleus.
#[test]
fn level_in_a_sphere() {
    close("1s in a large sphere", point(8.0, 1e9, 1, 0, -1.0, (2.0, 20.0)).1, -32.0 - 0.1, 1e-9);
    close("1s with a sphere in the nucleus", point(8.0, 1e9, 1, 0, -1.0, (2.0, 1e-5)).1, -50.0, 1e-6);
}

#[test]
fn a4_exchange_and_correlation() {
    let density = |r_s: f64| 3.0 / (4.0 * PI * r_s * r_s * r_s);
    let [energy, potential] = correlation(density(1.0));
    close("A4 correlation energy", energy, -0.060018686, 1e-9);
    close("A4 correlation potential", potential, -0.067816210, 1e-9);
    for (r_s, energy, potential) in [(0.1, -4.643789847, -6.121898426), (1.0, -0.518124079, -0.678583471)] {
        let (x, c) = (relativistic_exchange(2.0 / 3.0, density(r_s), LIGHT), correlation(density(r_s)));
        close("A4 energy", x[0] + c[0], energy, 1e-9);
        close("A4 potential", x[1] + c[1], potential, 1e-9);
    }
    for (b, energy, potential) in
        [(0.1, 0.993373061, 0.990079320), (1.0, 0.574122341, 0.434837860), (3.0, -0.088965775, -0.212478369)]
    {
        let n = b * b * b / (3.0 * PI * PI);
        let ([e, v], [e0, v0]) = (relativistic_exchange(1.0, n, 1.0), relativistic_exchange(1.0, n, f64::INFINITY));
        close("A4 factor of the energy", e / e0, energy, 1e-9);
        close("A4 factor of the potential", v / v0, potential, 1e-9);
        assert_eq!(v0, crate::exchange(1.0, n));
    }
    // the potential is the derivative of n e(n), also at both sides of the limit for the series
    for n in [1e-6, 1e-2, 1.0, 1.9e-7 * LIGHT.powi(3), 3.4e-7 * LIGHT.powi(3), 1e6] {
        let all = |n: f64| n * (relativistic_exchange(0.7, n, LIGHT)[0] + correlation(n)[0]);
        let h = 1e-3 * n;
        let slope = (8.0 * (all(n + h) - all(n - h)) - all(n + 2.0 * h) + all(n - 2.0 * h)) / (12.0 * h);
        let potential = relativistic_exchange(0.7, n, LIGHT)[1] + correlation(n)[1];
        close(&format!("derivative at n = {n:.1e}"), potential / slope, 1.0, 1e-9);
    }
    assert_eq!((correlation(0.0), correlation(1e-26)), ([0.0; 2], [0.0; 2]));
}

/// Both integrals against closed formulas, for a function like the density of an electron.
#[test]
fn integrals_over_the_mesh() {
    let mesh = Mesh::new(1e-6, 0.0125, 60.0, Some(2.0));
    assert!((mesh.r[mesh.sphere] - 2.0).abs() < 1e-14 && mesh.sphere % 2 == 0 && mesh.r.len() % 2 == 1);
    assert!((mesh.half().r[mesh.half().sphere] - 2.0).abs() < 1e-14);
    assert!(mesh.r[0] <= 1e-6 && mesh.step <= 0.0125);
    // the end is not moved by the rounding of the number of points
    for (step, last, sphere) in [(0.05, 200.0, None), (0.05, 200.0, Some(50.0)), (0.0125, 60.0, Some(2.0))] {
        let end = *Mesh::new(1e-6, step, last, sphere).r.last().unwrap();
        close("end of the mesh", end / last, 1.0, 1e-13);
    }
    let f = |i: usize| mesh.r[i] * mesh.r[i] * (-mesh.r[i]).exp();
    close("integral", mesh.integral(2.0, f), 2.0, 1e-14);
    // with a part below the first point which counts
    let root = |i: usize| (-mesh.r[i]).exp() / mesh.r[i].sqrt();
    close("integral with a root", mesh.integral(-0.5, root), PI.sqrt(), 2e-8);
    let running = mesh.running(f);
    let exact = |r: f64| 2.0 - (2.0 + r * (2.0 + r)) * (-r).exp();
    let worst = mesh.r.iter().zip(&running).map(|(r, x)| (exact(*r) - x).abs()).fold(0.0, f64::max);
    println!("running integral: largest error {worst:.1e}");
    assert!(worst < 1e-13);
}

/// A part of an electron more is bound, a whole one is not with the default model, but with the exchange of
/// Slater. With another start the last level of I- was missing in the first iteration.
#[test]
fn a13_negative_ions_without_a_sphere() {
    let shells = |z: u32, more: f64| {
        let mut shells = configuration(z, 0).unwrap();
        shells.last_mut().unwrap().electrons += more;
        shells
    };
    for (z, more, total, highest) in
        [(9, 0.5, -99.303685657, -0.15734), (9, 0.8, -99.331094, -0.02763), (17, 0.9, -460.026561, -0.02250)]
    {
        let atom = free_atom(z, -more, Some(&shells(z, more)), &AtomOptions::default()).unwrap();
        close("A13 total energy", atom.summary.total, total, 1e-6);
        // the density has the right number of electrons before `Atom` scales it
        assert!(atom.atom().unwrap().missing.abs() < 1e-11);
        close("A13 highest level", atom.levels.last().unwrap().energy, highest, 1e-5);
    }
    let local = AtomOptions { model: AtomModel::Local, ..AtomOptions::default() };
    let coarse = AtomOptions { step: 0.05, ..AtomOptions::default() };
    for (z, charge, level) in [(1, -1.0, [1, 0]), (8, -2.0, [2, 1]), (9, -1.0, [2, 1]), (17, -1.0, [3, 1])] {
        for options in [AtomOptions::default(), local, coarse] {
            let fault = free_atom(z, charge, None, &options).unwrap_err();
            assert_eq!((fault.error, fault.which), (Error::NegativeIon, level));
            assert!(fault.to_string().contains("this model does not hold") && fault.to_string().contains("Watson"));
        }
    }
    let slater = AtomOptions { model: AtomModel::ExchangeOnly, exchange: 1.0, ..AtomOptions::default() };
    for (z, highest) in [(9, -0.031016), (17, -0.057637), (53, -0.04740)] {
        let atom = free_atom(z, -1.0, None, &slater).unwrap();
        close("highest level with alpha = 1", atom.levels.last().unwrap().energy, highest, 1e-5);
    }
}

/// The table of the configurations: known entries, and all numbers of electrons (A20).
#[test]
fn a20_configurations() {
    let nickel = [(1, 0, 2.0), (2, 0, 2.0), (2, 1, 6.0), (3, 0, 2.0), (3, 1, 6.0), (3, 2, 8.0), (4, 0, 2.0)];
    assert_eq!(configuration(28, 0).unwrap(), nickel.map(|(n, l, f)| shell(n, l, f)));
    let last = |z, charge| *configuration(z, charge).unwrap().last().unwrap();
    assert_eq!((last(79, 1), last(26, 2), last(82, 2)), (shell(5, 2, 10.0), shell(3, 2, 6.0), shell(6, 0, 2.0)));
    assert_eq!((last(65, 3), last(72, 0), last(9, -1)), (shell(4, 3, 8.0), shell(6, 0, 2.0), shell(2, 1, 6.0)));
    let mut count = 0;
    for (z, charge) in (0..=110).flat_map(|z| (-3..=8).map(move |charge| (z, charge))) {
        let Some(shells) = configuration(z, charge) else { continue };
        let electrons: f64 = shells.iter().map(|shell| shell.electrons).sum();
        assert_eq!(electrons, z as f64 - charge as f64, "Z = {z}, charge {charge}");
        assert!(shells.iter().all(|s| s.l < s.n && s.electrons <= (4 * s.l + 2) as f64));
        assert!(shells.iter().enumerate().all(|(i, a)| shells[..i].iter().all(|b| (a.n, a.l) != (b.n, b.l))));
        count += 1;
    }
    assert_eq!(count, 103 + 91 + 9);
}
