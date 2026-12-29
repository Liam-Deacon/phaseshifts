//! Tests of single parts of Hartree-Fock. The numbers B1 to B12 are from step3b.md, see PROVENANCE.md.
//! V97: L. Visscher and K. G. Dyall, At. Data Nucl. Data Tables 67, 207 (1997), tables III and IV, point
//! charge, https://www.few.vu.nl/~visscher/FiniteNuclei/FiniteNuclei.htm
use super::*;
use crate::free_atom::levels;
use crate::{configuration, AtomModel, AtomOptions, Shell};

fn close(name: &str, value: f64, expected: f64, tolerance: f64) {
    println!("{name}: {value:.12}, difference {:.1e}", value - expected);
    assert!((value - expected).abs() <= tolerance, "{name}: {value:.15} instead of {expected:.15}");
}

fn shell(n: u32, l: u32, electrons: f64) -> Shell {
    Shell { n, l, electrons }
}

/// A calculation which has not begun.
fn run(z: f64, shells: &[Shell], options: &AtomOptions, end: f64) -> Run<'static> {
    let electrons = shells.iter().map(|shell| shell.electrons).sum();
    let setting = Setting {
        exact: true,
        z,
        electrons,
        exchange: 0.8,
        part: 1.0,
        last: (z - electrons + 1.0).max(1.0),
        few: [1e-10, 1e-8],
        c: options.speed_of_light,
        sphere: (0.0, 1.0),
        options: Box::leak(Box::new(*options)),
    };
    let mesh = Mesh::new(1e-6 / z, options.step, end, None);
    Run::new(Box::leak(Box::new(setting)), mesh, &levels(shells, electrons).unwrap())
}

fn converged(z: f64, shells: &[Shell], options: &AtomOptions) -> Run<'static> {
    let mut run = run(z, shells, options, 60.0);
    run.attempt(false).unwrap();
    run
}

/// Orbital of a point charge without other electrons.
fn point(run: &Run, n: u32, l: u32, kappa: f64) -> (f64, Orbital) {
    let mut orbital = vec![[0.0; 2]; run.mesh.r.len()];
    let field = Field::new(&run.mesh, &vec![0.0; run.mesh.r.len()], run.setting.z, run.setting.c, (0.0, 1.0));
    (field.level([n, l], kappa, 0.0, &mut orbital).unwrap(), orbital)
}

/// E_2, the energy of the electrons with each other, for the orbitals as they are.
fn interaction(run: &mut Run) -> f64 {
    let (local, source) = run.interactions();
    run.average(&local, &source);
    let summary = run.energies().0;
    summary.hartree + summary.exchange_correlation
}

fn options() -> AtomOptions {
    AtomOptions { model: AtomModel::HartreeFock, ..AtomOptions::default() }
}

#[test]
fn b1_angular_coefficients() {
    // twice j_a, k, twice j_b: exact numbers, also from tables of the 3j symbol
    for (a, k, b, expected) in [
        (1, 0, 1, 1.0 / 2.0),
        (1, 1, 3, 1.0 / 6.0),
        (3, 2, 3, 1.0 / 20.0),
        (3, 1, 5, 1.0 / 10.0),
        (5, 3, 7, 1.0 / 42.0),
        (5, 4, 5, 1.0 / 63.0),
        (7, 6, 7, 25.0 / 3432.0),
    ] {
        close(&format!("B1 {a}/2 {k} {b}/2"), angular((a + 1) / 2, k, (b + 1) / 2), expected, 1e-15);
    }
    // the sum of (2k + 1) times the square is 1/2 for the even k and for the odd k
    for (a, b) in (1..=4_i32).flat_map(|a| (1..=4).map(move |b| (a, b))) {
        for parity in 0..2 {
            let all = (a.abs_diff(b) as i32..a + b).filter(|k| k % 2 == parity);
            close("B1 sum", all.map(|k| (2 * k + 1) as f64 * angular(a, k, b)).sum(), 0.5, 1e-13);
        }
    }
}

#[test]
fn numbers_of_pairs() {
    // an electron sees all others but not itself: N - 1 of them, for each level and whole numbers
    for (z, charge) in [(1, 0), (8, 0), (29, 0), (92, 0), (57, -1)] {
        let mut shells = configuration(z, charge.max(0)).unwrap();
        if charge < 0 {
            shells.push(shell(4, 3, 1.0));
        }
        let count: f64 = shells.iter().map(|shell| shell.electrons).sum();
        let levels = levels(&shells, count).unwrap();
        for a in &levels {
            let itself = seen(a, a) * multipoles(a, a).next().unwrap().1;
            let all: f64 = levels.iter().map(|b| seen(a, b)).sum();
            close("electrons seen", all - itself, count - 1.0, 1e-13 * count);
        }
    }
}

/// B7: with the same orbitals the energy of 2p3.5 is the mean of 2p3 and 2p4, and so for the others. Half an
/// electron alone has no other one.
#[test]
fn b7_a_fraction_is_a_mean_of_atoms() {
    let core = |shells: &[Shell], last: Shell| [shells, &[last]].concat();
    let (oxygen, titanium) = ([shell(1, 0, 2.0), shell(2, 0, 2.0)], configuration(18, 0).unwrap());
    for (z, shells, n, l, whole, part) in [(8.0, &oxygen[..], 2, 1, 3.0, 0.5), (22.0, &titanium, 3, 2, 2.0, 0.3)] {
        let rough = AtomOptions { step: 0.025, ..options() };
        let start = converged(z, &core(shells, shell(n, l, whole + 1.0)), &rough);
        let energy = |electrons| {
            let mut run = run(z, &core(shells, shell(n, l, electrons)), &rough, 60.0);
            run.orbitals = start.orbitals.clone();
            interaction(&mut run)
        };
        let mean = (1.0 - part) * energy(whole) + part * energy(whole + 1.0);
        close(&format!("B7 Z = {z}"), energy(whole + part), mean, 1e-12 * mean);
    }
    let mut half = converged(1.0, &[shell(1, 0, 0.5)], &options());
    assert_eq!(interaction(&mut half), 0.0);
}

/// The solution for a source which is a level itself is u/(E_level - E).
#[test]
fn green_function_of_a_level() {
    let run = run(1.0, &[shell(1, 0, 1.0)], &options(), 200.0);
    let field = Field::new(&run.mesh, &vec![0.0; run.mesh.r.len()], 1.0, run.setting.c, (0.0, 1.0));
    for (n, l, kappa) in [(1, 0, -1.0), (2, 0, -1.0), (2, 1, 1.0), (3, 2, -3.0)] {
        let (level, orbital) = point(&run, n, l, kappa);
        let green = field.green(1.3 * level, l, kappa).unwrap();
        let factor = -0.3 * level;
        let result = green.apply(&orbital);
        let size = |u: &Orbital| run.overlap(kappa, u, u).sqrt();
        let mut difference = result.clone();
        add(&mut difference, &orbital, |_| -1.0 / factor);
        close("green function, relative error", size(&difference) * factor, 0.0, 3e-10);
        // at a level there is no such function, and the test sees it
        assert!(field.green(level, l, kappa).unwrap().distance < 1e-9);
        let near = field.green(1.0001 * level, l, kappa).unwrap().distance;
        close("distance to the level as a part of the energy", near, 1e-4, 3e-6);
    }
}

/// B8: small rotations of 1s and 3s of sodium. The slope of the total energy must be 0. The part of one
/// electron is known from the multiplier, the other one comes from differences of the energy E_2.
#[test]
fn b8_rotation_of_two_orbitals() {
    let sodium = configuration(11, 0).unwrap();
    let mut run = converged(11.0, &sodium, &options());
    let (inner, outer) = (0, run.levels.len() - 1);
    let (local, source) = run.interactions();
    let multipliers = run.improve(&local, &source).unwrap().1;
    let [a, b] = [inner, outer].map(|i| run.orbitals[i].clone());
    let mut force = source[outer].clone();
    add(&mut force, &b, |t| -local[outer][t] / run.mesh.r[t]);
    let one = multipliers[outer][inner] + run.overlap(-1.0, &a, &force);
    let mut energy = |t: f64| {
        let turned = |u: &Orbital, v: &Orbital, t: f64| -> Orbital {
            u.iter().zip(v).map(|(u, v)| [0, 1].map(|k| t.cos() * u[k] + t.sin() * v[k])).collect()
        };
        (run.orbitals[inner], run.orbitals[outer]) = (turned(&a, &b, t), turned(&b, &a, -t));
        interaction(&mut run)
    };
    let t = 1e-3;
    let slope = (8.0 * (energy(t) - energy(-t)) - energy(2.0 * t) + energy(-2.0 * t)) / (12.0 * t);
    let electrons = sodium[0].electrons - 1.0;
    close("B8 slope of the energy", slope + 2.0 * electrons * one, 0.0, 1e-7);
    assert!(slope.abs() > 0.1); // not a sum of two zeros
}

/// B3 in V97: levels, and mean radii which are not in the result of `free_atom`.
#[test]
fn b3_levels_and_radii() {
    let light = AtomOptions { speed_of_light: 137.0359895, ..options() };
    let mut gold = configuration(79, 0).unwrap();
    let count = gold.len();
    (gold[count - 2].electrons, gold[count - 1].electrons) = (9.0, 2.0);
    assert!((gold[count - 2].l, gold[count - 1].n) == (2, 6));
    for (z, shells, n, two_j, energy, radius) in [
        (28.0, configuration(28, 0).unwrap(), 3, 5, -0.67562469, 0.97537914),
        (28.0, configuration(28, 0).unwrap(), 4, 1, -0.28153029, 3.0121020),
        (79.0, gold.clone(), 5, 5, -0.53253444, 1.5604081),
        (79.0, gold, 6, 1, -0.31896864, 2.9147603),
    ] {
        let run = converged(z, &shells, &light);
        let i = run.levels.iter().position(|level| level.n == n && level.two_j == two_j).unwrap();
        let mean = run.mesh.integral(2.0, |t| run.mesh.r[t] * square(run.orbitals[i][t]));
        close(&format!("B3 Z = {z}, level {n}, {two_j}/2"), run.levels[i].energy, energy, 2e-8);
        close(&format!("B3 Z = {z}, radius {n}, {two_j}/2"), mean, radius, 2e-7 * radius);
    }
}

/// B11: for the sum of 1s and 2s of hydrogen the mean of both energies is no pole, but there is no solution
/// with the overlap 1. Only the pivot shows it.
#[test]
fn b11_energy_without_overlap() {
    let mut run = run(1.0, &[shell(1, 0, 1.0)], &options(), 60.0);
    let ((one, a), (two, b)) = (point(&run, 1, 0, -1.0), point(&run, 2, 0, -1.0));
    let nothing = vec![[0.0; 2]; a.len()];
    run.orbitals[0] = a;
    add(&mut run.orbitals[0], &b, |_| 1.0);
    run.orthonormal();
    let zero = vec![0.0; run.mesh.r.len()];
    let field = Field::new(&run.mesh, &zero, 1.0, run.setting.c, (0.0, 1.0));
    let result = |energy: f64| {
        let green = field.green(energy, 0, -1.0).unwrap();
        (green.distance, run.orbital(&green, 0, &[0], &nothing))
    };
    let (distance, orbital) = result(0.5 * (one + two));
    println!("B11 distance {distance}");
    assert!(distance > 0.03 && orbital.is_none());
    // the next energy is good, and the orbital has the overlap 1
    let next = result(0.505 * (one + two)).1.unwrap().0;
    close("B11 overlap", run.overlap(-1.0, &next, &run.orbitals[0]), 1.0, 1e-12);
}

/// B12: an orbital with the zeros of 8f is no 5f, and zeros outside of the largest value do not count.
#[test]
fn b12_count_of_zeros() {
    let run = run(92.0, &[shell(5, 3, 1.0)], &options(), 60.0);
    assert_eq!(zeros(&point(&run, 8, 3, -4.0).1), 4);
    let mut orbital = point(&run, 5, 3, -4.0).1;
    assert_eq!(zeros(&orbital), 1);
    let largest = (0..orbital.len()).max_by(|i, j| orbital[*i][0].abs().total_cmp(&orbital[*j][0].abs())).unwrap();
    orbital[largest + 40..largest + 80].iter_mut().flatten().for_each(|x| *x = -*x);
    assert_eq!(zeros(&orbital), 1);
}

/// Another order of the shells is the same atom.
#[test]
fn order_of_the_shells() {
    let mut shells = configuration(13, 0).unwrap();
    let first = converged(13.0, &shells, &options());
    shells.reverse();
    let second = converged(13.0, &shells, &options());
    let count = first.levels.len();
    for (i, level) in second.levels.iter().enumerate() {
        let same = first.levels.iter().find(|other| (other.n, other.l, other.two_j) == (level.n, level.l, level.two_j));
        close(&format!("level {i} of {count}"), level.energy, same.unwrap().energy, 1e-9);
    }
}
