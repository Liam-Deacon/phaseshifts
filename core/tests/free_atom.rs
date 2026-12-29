//! Free atoms and ions. A1 to A20 are the checks of the specification (A1, A4, A13 and A20 are in src/tests).
//! Values marked NIST: Kotochigova, Levine, Shirley, Stiles, Clark, Atomic Reference Data for Electronic
//! Structure Calculations, https://www.nist.gov/pml/atomic-reference-data-electronic-structure-calculations.
//! All others come from a separate solver of the author in Python, which is not in this repository.
use phaseshifts_core::{
    configuration, crystal, free_atom, phases, AtomModel, AtomOptions, CrystalOptions, Error, FreeAtom, Options, Shell,
    Site,
};
use std::f64::consts::PI;

fn default() -> AtomOptions {
    AtomOptions::default()
}

fn neutral(z: u32, options: AtomOptions) -> FreeAtom {
    free_atom(z, 0.0, None, &options).unwrap()
}

fn shell(n: u32, l: u32, electrons: f64) -> Shell {
    Shell { n, l, electrons }
}

fn highest(atom: &FreeAtom) -> f64 {
    atom.levels.iter().map(|level| level.energy).fold(f64::NEG_INFINITY, f64::max)
}

fn close(name: &str, value: f64, expected: f64, tolerance: f64) {
    println!("{name}: {value:.9}, difference {:.1e}", value - expected);
    assert!((value - expected).abs() <= tolerance, "{name}: {value:.12} instead of {expected:.12}");
}

/// NIST used another speed of light. Its values have 6 decimals and errors up to 2e-6.
#[test]
fn a2_a3_single_values_of_nist() {
    let nist = AtomOptions { speed_of_light: 137.0359895, ..default() };
    let light = AtomOptions { speed_of_light: 1e30, model: AtomModel::Local, ..default() };
    for (z, options, total, level, energy) in [
        (1, nist, -0.445668, 0, -0.233463),
        (10, nist, -128.336403, 0, -30.314393),
        (29, nist, -1650.910397, 9, -0.178039),
        (79, nist, -18998.624707, 0, -2942.788882),
        (29, light, -1637.785861, 9, -0.172056),
    ] {
        let atom = neutral(z, options);
        close(&format!("NIST Z = {z}, total"), atom.summary.total, total, 1.5e-6);
        close(&format!("NIST Z = {z}, a level"), atom.levels[level].energy, energy, 1.5e-6);
    }
    // 8 decimals: O. Certik, J. E. Pask, J. Vackar, https://arxiv.org/abs/1209.1752, both for uranium
    let fine = |options| neutral(92, AtomOptions { step: 0.00625, ..options }).summary.total;
    close("A3 uranium", fine(nist), -28001.13232548, 2e-7);
    close("A3 uranium without relativity", fine(light), -25658.41788885, 2e-7);
}

#[test]
fn a5_other_models() {
    let exchange = |exchange| AtomOptions { exchange, model: AtomModel::ExchangeOnly, ..default() };
    for (z, options, total, energy) in [
        (29, default(), -1650.9103951, -0.1780388),
        (29, exchange(0.7), -1652.8852307, -0.1503331),
        (29, exchange(2.0 / 3.0), -1649.7652180, f64::NAN),
        (79, default(), -18998.6245123, -0.2225473),
        (79, exchange(0.7), -19046.6063452, -0.1940685),
    ] {
        let atom = neutral(z, options);
        close(&format!("A5 Z = {z}, total"), atom.summary.total, total, 2e-7);
        if energy.is_finite() {
            close(&format!("A5 Z = {z}, highest level"), highest(&atom), energy, 1e-7);
        }
    }
}

#[test]
fn parts_of_the_energy_of_gold() {
    let gold = neutral(79, default()).summary;
    close("kinetic", gold.kinetic, 21747.1923034, 3e-6);
    close("nuclear", gold.nuclear, -47833.1956472, 3e-6);
    close("hartree", gold.hartree, 7402.7633865, 3e-6);
    close("exchange and correlation", gold.exchange_correlation, -315.3845550, 1e-7);
    close("sum of r^2", gold.square_radius, 60.1357171, 1e-6);
}

/// Plutonium did not converge with one of the rules for the first steps which were tried.
#[test]
fn a6_plutonium_and_lawrencium() {
    for (z, step, total, energy, tolerance) in [
        (94, 0.0125, -29603.864941, -0.063815, 1e-6),
        (94, 0.025, -29603.864927, -0.063815, 1e-6),
        (103, 0.0125, -37661.528730, -0.063851, 1e-6),
    ] {
        let atom = neutral(z, AtomOptions { step, ..default() });
        close(&format!("A6 Z = {z}, {} iterations", atom.summary.iterations), atom.summary.total, total, tolerance);
        close("A6 highest level", highest(&atom), energy, 1e-6);
        assert!(atom.summary.iterations < 30);
    }
}

/// With the first steps in the memory of the mixing this level was "not bound".
#[test]
fn first_steps_are_forgotten() {
    let atom = free_atom(14, 0.0, Some(&[shell(4, 3, 14.0)]), &default()).unwrap();
    close("Si 4f14, total", atom.summary.total, -38.130874105, 1e-7);
    close("Si 4f14, level", highest(&atom), -0.0215385, 1e-7);
}

/// Far from a ground state a level can be missing for a moment. Then a slower second attempt is made.
#[test]
fn second_attempt() {
    let mut shells = configuration(40, 0).unwrap();
    shells.retain(|shell| shell.n < 5);
    shells.extend([shell(4, 3, 6.0), shell(6, 0, 2.0)]);
    let zirconium: Vec<_> = shells.into_iter().filter(|shell| (shell.n, shell.l) != (4, 1)).collect();
    let atom = free_atom(40, 0.0, Some(&zirconium), &AtomOptions { step: 0.05, ..default() }).unwrap();
    println!("second attempt: {} iterations, {:e}", atom.summary.iterations, atom.summary.virial);
    assert!(atom.summary.iterations > 30);
}

/// A7, A8, A14: the virial theorem, the order of the error, and its estimate, without and with a sphere.
#[test]
fn a8_the_estimate_covers_the_error() {
    let ion = |z, radius| {
        move |step| {
            let options = AtomOptions { sphere: Some((2.0, radius)), step, ..default() };
            free_atom(z, -2.0, None, &options).unwrap()
        }
    };
    let (oxygen, wide) = (ion(8, 2.28), ion(8, 2.65));
    let yttrium = |step| neutral(39, AtomOptions { step, ..default() });
    let lead = |step| neutral(82, AtomOptions { step, ..default() });
    let boron = |step| neutral(5, AtomOptions { step, ..default() });
    let all: [(&str, &dyn Fn(f64) -> FreeAtom); 5] =
        [("B", &boron), ("Y", &yttrium), ("Pb", &lead), ("O2- 2.28", &oxygen), ("O2- 2.65", &wide)];
    for (name, atom) in all {
        let FreeAtom { summary: best, levels, .. } = atom(0.00625);
        let mut last = f64::NAN;
        for step in [0.05, 0.025, 0.0125] {
            let FreeAtom { summary: now, levels: other, .. } = atom(step);
            let level = other.iter().zip(&levels).map(|(a, b)| (a.energy - b.energy).abs()).fold(0.0, f64::max);
            println!("{name}, step {step}: error of the levels {level:.2e}, estimate {:.2e}", now.level_error);
            assert!(level <= now.level_error);
            let error = (now.total - best.total).abs();
            println!("{name}, step {step}: error {error:.2e}, estimate {:.2e}", now.total_error);
            println!(
                "    virial {:.1e}, error of r^2 {:.1e}",
                now.virial,
                now.square_radius / best.square_radius - 1.0
            );
            assert!(error <= now.total_error + 1e-10 * best.total.abs().max(1.0));
            assert!(last.is_nan() || error < 1e-8 || (last / error - 16.0).abs() < 1.5);
            assert!(now.virial.abs() < 1e-8 + 1e-9 * best.charge.powi(2) * (step / 0.0125).powi(4));
            last = error;
        }
    }
    // for this excited atom the change with every second point is 10 times too small, but not the virial
    let shells = [shell(1, 0, 1.0), shell(3, 0, 1.0)];
    let helium = |step| free_atom(2, 0.0, Some(&shells), &AtomOptions { step, ..default() }).unwrap().summary;
    let (now, best) = (helium(0.03), helium(0.00625));
    println!("He 1s 3s: error {:.2e}, estimate {:.2e}", now.total - best.total, now.total_error);
    assert!((now.total - best.total).abs() <= now.total_error);
    let (a, b) = (oxygen(0.0125), wide(0.0125));
    close("A14 O2- 2.28, total", a.summary.total, -74.288750075, 2e-8);
    close("A14 O2- 2.28, energy of the sphere", a.summary.sphere, -8.530199, 1e-6);
    close("A14 O2- 2.28, highest level", highest(&a), -0.254468, 1e-6);
    close("A14 O2- 2.28, sum of r^2", a.summary.square_radius, 23.68933, 1e-5);
    close("A14 O2- 2.65, total", b.summary.total, -74.337867, 1e-6);
    close("A14 O2- 2.65, sum of r^2", b.summary.square_radius, 26.2826, 1e-4);
    let parts = a.summary.kinetic + a.summary.nuclear + a.summary.hartree + a.summary.exchange_correlation;
    close("sum of the parts", parts, a.summary.total, 1e-10);
}

/// The density at both ends of the table, from the equations for one electron there.
#[test]
fn a15_a16_near_the_nucleus_and_far_away() {
    let slope = |atom: &FreeAtom, r: f64| {
        let i = atom.r.iter().position(|x| *x > r).unwrap();
        let log = |i: usize| atom.density[i].ln();
        let step = (atom.r[i + 1] / atom.r[i]).ln();
        (atom.r[i], (8.0 * (log(i + 1) - log(i - 1)) - log(i + 2) + log(i - 2)) / 12.0 / step)
    };
    let gold = neutral(79, default());
    let gamma = (1.0 - (79.0 / 137.035999177_f64).powi(2)).sqrt();
    let (r, near) = slope(&gold, 1e-4 / 79.0);
    close("A15 gold near the nucleus", near, 2.0 * gamma - 2.0 - 2.0 * 79.0 * r, 1e-5);
    let magnesium = free_atom(12, 2.0, None, &default()).unwrap();
    for (atom, charge, r, tolerance) in [
        (neutral(1, default()), 0.0, 18.0, 1e-3),
        (neutral(28, default()), 0.0, 20.0, 2e-3),
        (magnesium, 2.0, 6.0, 0.05),
    ] {
        let energy = highest(&atom);
        let light = 137.035999177_f64.powi(2);
        let decay = (-2.0 * energy - energy * energy / light).sqrt();
        let (r, far) = slope(&atom, r);
        let expected = 2.0 * decay + (2.0 - 2.0 * charge * (1.0 + energy / light) / decay) / r;
        close(&format!("A16 Z = {} far away", atom.summary.charge), -far / r, expected, tolerance);
    }
}

/// Every table ends where fewer than 1e-10 electrons are outside, also if the usual mesh is too short.
#[test]
fn end_of_the_table() {
    let hydrogen = |a, b| free_atom(1, 1.0 - a - b, Some(&[shell(1, 0, a), shell(2, 0, b)]), &default());
    let atom = hydrogen(0.98, 0.02).unwrap();
    close("last radius of H 1s0.98 2s0.02", *atom.r.last().unwrap(), 91.0, 1.5);
    assert_eq!((atom.summary.points as usize, atom.summary.levels), (atom.r.len(), 2));
    close("last radius of H", *neutral(1, default()).r.last().unwrap(), 18.5, 0.5);
    let few = hydrogen(1e-6, 0.0).unwrap();
    assert_eq!(few.levels.len(), 1);
    close("1s with 1e-6 electrons", few.levels[0].energy, -0.500, 0.01);
    assert!(few.atom().is_ok() && *few.r.last().unwrap() > 12.0); // 1e-10 of the electrons, not of one
    for atom in [&atom, &few] {
        assert!(atom.density.iter().all(|n| *n > 0.0) && atom.r.windows(2).all(|r| r[0] < r[1]));
    }
    let wide = free_atom(2, 0.0, Some(&[shell(1, 0, 1.9), shell(4, 3, 0.1)]), &default()).unwrap();
    close("4f of He 1s1.9 4f0.1", highest(&wide), -0.0036804, 1e-7);
    close("last radius", *wide.r.last().unwrap(), 187.0, 2.0);
    // 8s of a hydrogen atom ends at the largest radius, and a small part of an electron without the repulsion
    // of the others is still larger. The step does not change this limit.
    for step in [0.0125, 0.03, 0.05] {
        let options = AtomOptions { step, ..default() };
        let atom = free_atom(1, 0.0, Some(&[shell(8, 0, 1.0)]), &options).unwrap();
        close("last radius of H 8s", *atom.r.last().unwrap(), 200.0, 1e-9);
        close("total energy of H 8s", atom.summary.total, -0.0096118760, 1e-9);
        let fault = free_atom(1, 0.99, Some(&[shell(8, 0, 0.01)]), &options).unwrap_err();
        println!("{fault}");
        assert_eq!(fault.error, Error::LongTail);
    }
    // this negative ion is bound, but too large. The error does not say that the model cannot hold it
    let fault = free_atom(1, -0.3, Some(&[shell(8, 0, 1.3)]), &default()).unwrap_err();
    assert_eq!(fault.error, Error::LongTail);
}

/// Excited atoms with nodes outside of all other electrons. There the interpolation of ln n between the
/// points is poor, and so are the integrals of the exchange potential. The step is made smaller until
/// the density which the crystal gets has the right number of electrons and the right r^2.
#[test]
fn nodes_in_the_outer_density() {
    let first = |z: u32, n| {
        let mut shells = configuration(z, 0).unwrap();
        shells.last_mut().unwrap().electrons -= 1.0;
        shells.push(shell(n, 0, 1.0));
        (z, shells, 0.0125, f64::NAN)
    };
    let mut cases = vec![
        (2, vec![shell(8, 0, 2.0)], 0.042, f64::NAN),
        (2, vec![shell(5, 0, 2.0)], 0.0125, -0.1349219537),
        (1, vec![shell(6, 0, 1.0)], 0.0125, -0.0164734686),
        (1, vec![shell(7, 0, 1.0)], 0.0125, -0.0123519360),
        (2, vec![shell(1, 0, 1.0), shell(8, 0, 1.0)], 0.05, -1.8717341996),
    ];
    cases.extend([2, 4, 5, 6, 7].map(|z| first(z, 8)));
    for (z, shells, step, total) in cases {
        let result = free_atom(z, 0.0, Some(&shells), &AtomOptions { step, ..default() }).unwrap();
        let atom = result.atom().unwrap();
        let mut sums = [0.0; 2];
        for r in result.r.windows(2) {
            for i in 0..20 {
                let at = r[0] + (i as f64 + 0.5) / 20.0 * (r[1] - r[0]);
                let electrons = 4.0 * PI * at * at * atom.density(at) * (r[1] - r[0]) / 20.0;
                sums = [sums[0] + electrons, sums[1] + electrons * at * at];
            }
        }
        println!("Z = {z}, {} points", result.r.len());
        close("electrons", sums[0] / z as f64, 1.0, 1.1e-5);
        close("sum of r^2", sums[1] / result.summary.square_radius, 1.0, 1.1e-5);
        if total.is_finite() {
            close("total energy", result.summary.total, total, 5e-9);
        }
    }
}

/// A result of the last possible iteration belongs to one potential, as every other one: its energy was
/// wrong by much more than the estimate when the potential was mixed once more.
#[test]
fn last_iteration() {
    let run = |step, max_iterations| neutral(92, AtomOptions { step, max_iterations, ..default() }).summary;
    let (best, last) = (run(0.002, 100), run(0.002, 16));
    assert!(last.iterations == 16 && best.iterations > 16);
    close("uranium after 16 iterations", last.total, best.total, best.total_error);
}

/// The electrons stay in their shells: a hole in 2p of copper is not filled.
#[test]
fn hole_in_an_inner_shell() {
    let ground = neutral(29, default());
    let mut shells = configuration(29, 0).unwrap();
    shells.iter_mut().find(|shell| (shell.n, shell.l) == (2, 1)).unwrap().electrons = 5.0;
    let hole = free_atom(29, 1.0, Some(&shells), &default()).unwrap();
    let electrons: f64 = hole.levels.iter().filter(|x| (x.n, x.l) == (2, 1)).map(|x| x.electrons).sum();
    close("electrons in 2p", electrons, 5.0, 1e-14);
    // the measured energies of 2p3/2 and 2p1/2 are 932.6 and 952.5 eV below the Fermi level of the metal
    let energy = 27.211386 * (hole.summary.total - ground.summary.total);
    println!("energy of the hole in 2p: {energy:.1} eV");
    assert!(energy > 932.0 && energy < 960.0);
}

/// Every wrong input is an error with a text which says what to do.
#[test]
fn wrong_input_gives_errors() {
    let copper = configuration(29, 0).unwrap();
    let fails = |z, charge, shells: Option<&[Shell]>, options: AtomOptions, error: Error, which: [i32; 2]| {
        let fault = free_atom(z, charge, shells, &options).unwrap_err();
        println!("{fault}");
        assert_eq!((fault.error, fault.which), (error, which));
    };
    let none = [-1, -1];
    for z in [0, 104, u32::MAX] {
        fails(z, 0.0, None, default(), Error::NuclearCharge, none);
    }
    for charge in [1.5, 3.0, 29.0, 1e300] {
        fails(29, charge, None, default(), Error::NoConfiguration, none);
    }
    for charge in [1.0, 0.5] {
        fails(29, charge, Some(&copper), default(), Error::ElectronCount, none);
    }
    for charge in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        fails(29, charge, None, default(), Error::ElectronCount, none);
        fails(29, charge, Some(&copper), default(), Error::ElectronCount, none);
    }
    fails(1, 1.0, Some(&[]), default(), Error::ElectronCount, none);
    fails(1, 1.0, Some(&[shell(1, 0, 0.0)]), default(), Error::ElectronCount, none);
    for charge in [-1.0, -0.1, -1e-6] {
        fails(8, charge, None, default(), Error::NoConfiguration, none);
    }
    let sphere = |charge, radius| AtomOptions { sphere: Some((charge, radius)), ..default() };
    fails(8, -2.0, None, sphere(0.1, 2.28), Error::NegativeIon, [2, 1]);
    for charge in [0.0, 1.0] {
        fails(29, charge, None, sphere(2.0, 2.28), Error::WatsonSphere, none);
    }
    assert!(Error::WatsonSphere.to_string().contains("only for negative ions"));
    for wrong in [shell(0, 0, 1.0), shell(9, 0, 1.0), shell(2, 2, 1.0), shell(5, 4, 1.0), shell(2, 0, 2.1)] {
        fails(3, 0.0, Some(&[shell(1, 0, 2.0), wrong]), default(), Error::Shell, [1, -1]);
    }
    for electrons in [-0.1, f64::NAN, f64::INFINITY] {
        fails(3, 0.0, Some(&[shell(1, 0, electrons)]), default(), Error::Shell, [0, -1]);
    }
    let twice = [shell(2, 0, 1.0), shell(1, 0, 1.0), shell(2, 0, 1.0)];
    fails(3, 0.0, Some(&twice), default(), Error::Shell, [2, 0]);
    let bad = [
        AtomOptions { exchange: -0.1, ..default() },
        AtomOptions { exchange: f64::NAN, ..default() },
        AtomOptions { step: 0.001, ..default() },
        AtomOptions { step: 0.06, ..default() },
        AtomOptions { max_iterations: 0, ..default() },
        sphere(0.0, 2.0),
        sphere(-1.0, 2.0),
        sphere(2.0, 0.0),
        sphere(2.0, -2.0),
        sphere(2.0, f64::NAN),
        sphere(f64::INFINITY, 2.0),
    ];
    for options in bad {
        fails(29, 0.0, None, options, Error::AtomOptions, none);
    }
    // the limit is 31.9. With the charge 1 and 1.000001, 2s was taken for 1s
    for speed_of_light in [0.0, 29.0, 29.0001, 31.899, -137.0, f64::NAN, f64::INFINITY] {
        fails(29, 0.0, None, AtomOptions { speed_of_light, ..default() }, Error::SpeedOfLight, none);
    }
    // possible input without a result
    fails(29, 0.0, None, AtomOptions { max_iterations: 2, ..default() }, Error::NotConverged, none);
    let inner = [shell(1, 0, 2.0), shell(2, 0, 2.0), shell(2, 1, 6.0), shell(3, 0, 2.0), shell(3, 1, 2.0)];
    let zinc: Vec<_> = inner.into_iter().chain([shell(4, 0, 2.0), shell(4, 3, 14.0)]).collect();
    fails(30, 0.0, Some(&zinc), default(), Error::NotBound, [4, 3]);
    assert!(
        Error::NegativeIon.to_string().contains("neutral atom") && Error::NotBound.to_string().contains("no proof")
    );
    assert!(configuration(29, 3).is_none() && configuration(200, 0).is_none() && configuration(8, i32::MIN).is_none());
}

/// Random shells and options: a result which passed its own tests, or an error, never a panic.
#[test]
fn random_configurations() {
    let mut state = 0x9e3779b97f4a7c15_u64;
    let mut unit = move || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        (state >> 11) as f64 / (1_u64 << 53) as f64
    };
    let (mut good, mut bad) = (0, 0);
    for case in 0..80 {
        let z = 1 + (103.0 * unit()) as u32;
        let mut shells = configuration(z, 0).unwrap();
        // take electrons away and put a part of them into another shell, or add some for a negative ion
        let negative = case % 5 == 0;
        if negative {
            let last = shells.last_mut().unwrap();
            last.electrons += ((4 * last.l + 2) as f64 - last.electrons).min(2.0) * unit();
        }
        for _ in 0..if negative { 0 } else { 2 } {
            let from = shells.len() - 1 - ((3.0 * unit()) as usize).min(shells.len() - 1);
            let part = shells[from].electrons * unit();
            shells[from].electrons -= part;
            let (n, l) = (shells[from].n + 1, (3.0 * unit()) as u32);
            if case % 2 == 0 && n <= 8 && l < n && shells.iter().all(|shell| (shell.n, shell.l) != (n, l)) {
                shells.push(shell(n, l, part.min(2.0)));
            }
        }
        let charge = z as f64 - shells.iter().map(|shell| shell.electrons).sum::<f64>();
        let sphere = (charge < 0.0).then(|| (1.0 + unit(), 1.0 + 4.0 * unit()));
        match free_atom(z, charge, Some(&shells), &AtomOptions { step: 0.05, sphere, ..default() }) {
            Ok(atom) => {
                good += 1;
                assert!(atom.atom().is_ok() && atom.density.iter().all(|n| n.is_finite() && *n > 0.0));
                assert!((atom.summary.electrons - (z as f64 - charge)).abs() < 1e-9);
            }
            Err(fault) => {
                bad += 1;
                println!("Z = {z}, charge {charge:.3}: {fault}");
                assert!(matches!(fault.error, Error::NotBound | Error::NotConverged | Error::LongTail));
            }
        }
    }
    println!("{good} results, {bad} errors");
    assert!(good > 70);
}

fn fcc(half: f64) -> [[f64; 3]; 3] {
    [[0.0, half, half], [half, 0.0, half], [half, half, 0.0]]
}

fn site(x: f64, kind: usize) -> Site {
    Site { position: [x, 0.0, 0.0], radius: 0.0, kind: kind as _ }
}

/// Differences up to multiples of pi.
fn difference(a: f64, b: f64) -> f64 {
    (a - b - PI * ((a - b) / PI).round()).abs()
}

/// The accuracy which counts: half of the step changes no phase of copper and gold by more than 1e-4 rad.
#[test]
fn half_of_the_step_changes_no_phase() {
    let energies: Vec<f64> = (0..=95).map(|i| 0.5 + 0.1 * i as f64).collect();
    for (z, half) in [(29, 3.4157), (79, 3.8535)] {
        let table = |step| {
            let atom = neutral(z, AtomOptions { step, ..default() }).atom().unwrap();
            let crystal = crystal(&[atom], &fcc(half), &[site(0.0, 0)], &CrystalOptions::default(), None).unwrap();
            phases(&crystal.potential(0).unwrap(), &energies, 8, &Options::default()).unwrap()
        };
        let (a, b) = (table(0.0125), table(0.00625));
        let change = a.iter().zip(&b).flat_map(|(a, b)| [difference(a.up, b.up), difference(a.down, b.down)]);
        let largest = change.fold(0.0, f64::max);
        println!("Z = {z}: half of the step changes the phases by at most {largest:.1e} rad");
        assert!(largest < 1e-4);
        assert!(largest < 1e-7); // reached today
    }
}

/// The whole way for Cu and NaCl: element, free atom, crystal, phases. The numbers were made with the
/// densities of the separate Python solver, for the mean phases with l = 0 to 3.
#[test]
fn from_the_element_to_the_phases() {
    let check = |elements: &[u32], half, constant, expected: &[(usize, f64, [f64; 4])]| {
        let atoms: Vec<_> = elements.iter().map(|z| neutral(*z, default()).atom().unwrap()).collect();
        let sites: Vec<_> = (0..elements.len()).map(|i| site(half * i as f64, i)).collect();
        let crystal = crystal(&atoms, &fcc(half), &sites, &CrystalOptions::default(), None).unwrap();
        close("constant", crystal.summary.constant, constant, 2e-7);
        assert_eq!(crystal.warnings().count(), 0);
        for (i, energy, expected) in expected {
            let table = phases(&crystal.potential(*i).unwrap(), &[*energy], 3, &Options::default()).unwrap();
            for (phase, expected) in table.iter().zip(expected) {
                close(&format!("site {i}, {energy} Hartree"), phase.mean, *expected, 5e-7);
            }
        }
    };
    let copper = [
        (0, 1.0, [-0.61861036, 0.02277759, -0.19102529, 0.04613398]),
        (0, 5.0, [1.24295125, -0.80571956, -0.10523770, 0.87004320]),
    ];
    check(&[29], 3.4157, -0.4859196623, &copper);
    let salt = [
        (0, 1.0, [-1.00115285, -0.17401843, 0.38955368, 0.06221173]),
        (0, 5.0, [1.05768008, -0.70410793, 1.01842179, 0.47273857]),
        (1, 1.0, [0.84490428, -1.46401866, -1.47527796, 0.11795383]),
        (1, 5.0, [-0.47702063, 0.77199575, -1.11483587, 1.00318171]),
    ];
    check(&[11, 17], 5.329, -0.3080480122, &salt);
}

/// Another order of the shells is the same atom, to the last bit.
#[test]
fn order_of_the_shells() {
    for model in [AtomModel::Relativistic, AtomModel::Local, AtomModel::ExchangeOnly, AtomModel::HartreeFock] {
        for (z, charge, sphere) in [(8, -2, Some((2.0, 3.0))), (26, 0, None), (57, 0, None)] {
            let mut shells = configuration((z as i32 - charge.min(0)) as u32, 0).unwrap();
            let run = |shells: &[Shell]| {
                let options = AtomOptions { model, sphere, step: 0.025, ..default() };
                format!("{:?}", free_atom(z, charge as f64, Some(shells), &options).unwrap())
            };
            let first = run(&shells);
            shells.reverse();
            assert!(run(&shells) == first, "{z} {model:?}");
            shells.rotate_left(1);
            assert!(run(&shells) == first, "{z} {model:?}");
        }
    }
}

/// One electron with nearly the smallest speed of light, 1.1 Z: the energies are c^2 (g - 1) and, for the nucleus,
/// -Z^2 / g with g = sqrt(1 - Z^2 / c^2). With 1.0001 Z the second one was wrong by 1.4e-6.
#[test]
fn smallest_speed_of_light() {
    for z in [1_u32, 29, 103] {
        let c = 1.1001 * z as f64;
        let options = AtomOptions { model: AtomModel::HartreeFock, speed_of_light: c, ..default() };
        let atom = free_atom(z, z as f64 - 1.0, Some(&[shell(1, 0, 1.0)]), &options).unwrap().summary;
        let (square, g) = ((z * z) as f64, (1.0 - (z as f64 / c) * (z as f64 / c)).sqrt());
        close("energy, relative", atom.total * (1.0 + g) / -square, 1.0, 1e-13);
        close("energy of the nucleus, relative", atom.nuclear * g / -square, 1.0, 1e-9);
    }
}

/// The sum of the electrons is at the limit of the check, and its last digit depends on the order.
#[test]
fn sum_of_the_electrons_in_any_order() {
    let mut shells = [shell(1, 0, 2.0), shell(2, 0, 2.0), shell(2, 1, 0.87000000487)];
    for model in [AtomModel::Relativistic, AtomModel::HartreeFock] {
        let run =
            |shells: &[Shell]| format!("{:?}", free_atom(5, 0.13, Some(shells), &AtomOptions { model, ..default() }));
        let first = run(&shells);
        shells.reverse();
        assert!(run(&shells) == first, "{model:?}");
    }
    // clearly below and above the limit of 1e-9
    for (error, good) in [(0.9e-9, true), (1.1e-9, false)] {
        shells = [shell(2, 1, 0.87 + 4.87 * error), shell(2, 0, 2.0), shell(1, 0, 2.0)];
        assert_eq!(free_atom(5, 0.13, Some(&shells), &default()).is_ok(), good);
    }
}

/// The local models calculate the electrons beyond the mesh as before Hartree-Fock was added: another formula
/// ended the mesh of this charged atom earlier, and a result which people have used would change.
#[test]
fn end_of_the_mesh_with_a_fraction_of_an_electron() {
    let atom = free_atom(1, 0.028, Some(&[shell(3, 2, 0.972)]), &default()).unwrap();
    assert_eq!(atom.summary.points, 1436);
    close("H 3d", atom.summary.total, -0.055222585254336785, 1e-15);
}

/// Slower, about 10 s: `cargo test --release --test free_atom -- --ignored`. All 103 atoms and 91 ions of the
/// table converge, at two steps, and with half of the step the total energy changes by what was estimated.
#[test]
#[ignore]
fn all_atoms_and_ions_of_the_table() {
    let part = |part: usize| {
        let mut most = (0, 0);
        let mut count = 0;
        for (z, charge) in (1..=103).flat_map(|z| (0..=6).map(move |charge| (z, charge))) {
            if (z as usize + charge) % 4 != part || configuration(z, charge as i32).is_none() {
                continue;
            }
            count += 1;
            let run = |step| free_atom(z, charge as f64, None, &AtomOptions { step, ..default() });
            let [a, b] = [0.025, 0.0125].map(|step| run(step).unwrap_or_else(|x| panic!("{z} {charge}: {x}")).summary);
            let (change, estimate) = ((a.total - b.total).abs(), a.total_error);
            assert!(change < 1.02 * estimate + 1e-10 * b.total.abs(), "{z} {charge}: {change:e} {estimate:e}");
            most = most.max((a.iterations.max(b.iterations), z));
        }
        (count, most)
    };
    let results: Vec<_> = std::thread::scope(|scope| {
        let threads: Vec<_> = (0..4).map(|i| scope.spawn(move || part(i))).collect();
        threads.into_iter().map(|thread| thread.join().unwrap()).collect()
    });
    println!("number of atoms, and (most iterations, nuclear charge): {results:?}");
    assert_eq!(results.iter().map(|(count, _)| count).sum::<i32>(), 194);
    assert!(results.iter().all(|(_, most)| most.0 <= 25));
}
