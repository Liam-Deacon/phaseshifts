//! Hartree-Fock for free atoms and ions. The numbers B2 to B11 are from the specification step3b.md, see
//! PROVENANCE.md, the other ones of this list are in src/tests/hartree_fock.rs. Published values:
//! V97: L. Visscher and K. G. Dyall, At. Data Nucl. Data Tables 67, 207 (1997), table II, point charge,
//! https://www.few.vu.nl/~visscher/FiniteNuclei/FiniteNuclei.htm
//! L19: S. Lehtola, https://arxiv.org/abs/1810.11651, table 5.
//! Values marked "own" come from a separate program of the author in Python, which is not in this repository.
use phaseshifts_core::{
    configuration, crystal, free_atom, phases, AtomModel, AtomOptions, CrystalOptions, Error, Fault, FreeAtom, Options,
    Shell, Site,
};
use std::f64::consts::PI;

fn options() -> AtomOptions {
    AtomOptions { model: AtomModel::HartreeFock, ..AtomOptions::default() }
}

fn shell(n: u32, l: u32, electrons: f64) -> Shell {
    Shell { n, l, electrons }
}

/// The ground state of a noble gas and more shells.
fn with(z: u32, more: &[Shell]) -> Vec<Shell> {
    [&configuration(z, 0).unwrap(), more].concat()
}

fn atom(z: u32, shells: &[Shell], options: &AtomOptions) -> Result<FreeAtom, Fault> {
    let electrons: f64 = shells.iter().map(|shell| shell.electrons).sum();
    free_atom(z, z as f64 - electrons, Some(shells), options)
}

fn highest(atom: &FreeAtom) -> f64 {
    atom.levels.iter().map(|level| level.energy).fold(f64::NEG_INFINITY, f64::max)
}

fn close(name: &str, value: f64, expected: f64, tolerance: f64) {
    println!("{name}: {value:.10}, difference {:.1e}", value - expected);
    assert!((value - expected).abs() <= tolerance, "{name}: {value:.12} instead of {expected:.12}");
}

/// Open s, p, d and f shells: only the right angular coefficients and numbers of pairs give these energies.
#[test]
fn b2_total_energies_of_v97() {
    let light = AtomOptions { speed_of_light: 137.0359895, ..options() };
    let lanthanum = with(54, &[shell(4, 3, 1.0), shell(6, 0, 2.0)]);
    for (z, shells, energy) in [
        (2, None, -2.861813342),
        (8, None, -74.82499983259),
        (11, None, -162.0781504602),
        (24, None, -1049.598848995),
        (28, None, -1519.311628691),
        (29, None, -1653.462456669),
        (57, Some(&lanthanum[..]), -8493.922653169),
        (79, None, -19039.84441515),
        (92, None, -28070.13624794),
    ] {
        let atom = free_atom(z, 0.0, shells, &light).unwrap();
        close(&format!("B2 Z = {z}"), atom.summary.total, energy, 6e-11 * -energy + 1e-9);
    }
}

/// Negative ions without a sphere and without relativity.
#[test]
fn b4_negative_ions_of_l19() {
    let light = AtomOptions { speed_of_light: 1e8, ..options() };
    for (z, energy) in [(1, -0.487929734), (9, -99.459453913), (17, -459.576925268)] {
        close(&format!("B4 Z = {z}"), free_atom(z, -1.0, None, &light).unwrap().summary.total, energy, 2e-8);
    }
}

/// One electron does not act on itself: the exact levels of the nucleus. The first trial energy is a level.
#[test]
fn b5_one_electron() {
    let c = options().speed_of_light;
    for (z, n, l) in [(1, 1, 0), (79, 1, 0), (92, 4, 3), (2, 2, 0), (30, 3, 1)] {
        let atom = atom(z, &[shell(n, l, 1.0)], &options()).unwrap();
        let mut sum = 0.0;
        for level in &atom.levels {
            let (kappa, charge) = (0.5 * (level.two_j + 1) as f64, z as f64 / c);
            let x = charge / (n as f64 - kappa + (kappa * kappa - charge * charge).sqrt());
            let exact = -c * c * x * x / (1.0 + x * x + (1.0 + x * x).sqrt());
            close(&format!("B5 Z = {z}, n = {n}, {}/2", level.two_j), level.energy, exact, 1e-11 * -exact);
            sum += level.electrons * exact;
        }
        close("B5 total energy", atom.summary.total, sum, 1e-7);
        // the exchange is only the correction of the own density
        close("B5 exchange", atom.summary.exchange_correlation, -atom.summary.hartree, 1e-9 * atom.summary.hartree);
    }
}

#[test]
fn b6_shells_which_are_refused() {
    let refused = |z, shells: &[Shell], n, l| {
        let fault = atom(z, shells, &options()).unwrap_err();
        assert_eq!((fault.error, fault.which), (Error::OpenShells, [n, l]), "{shells:?}");
        atom(z, shells, &AtomOptions::default()).unwrap(); // the local density takes all
    };
    refused(1, &[shell(1, 0, 0.5), shell(2, 0, 0.5)], 2, 0);
    refused(29, &with(18, &[shell(3, 2, 9.5), shell(4, 0, 1.5)]), 4, 0);
    refused(4, &[shell(1, 0, 2.0), shell(2, 0, 1.0), shell(3, 0, 1.0)], 3, 0);
    // The part of 3d5/2 differs from the one of nine electrons by less than 1e-9, the shell does not
    refused(29, &with(18, &[shell(3, 2, 8.999999999), shell(4, 0, 1.5)]), 4, 0);
    // one shell with a fraction and another open one with whole numbers
    let half = atom(29, &with(18, &[shell(3, 2, 9.5), shell(4, 0, 1.0)]), &options()).unwrap();
    assert!(half.summary.total < -1653.0);
    // a difference which is only rounding is no fraction
    let oxygen = |electrons| {
        let shells = [shell(1, 0, 2.0), shell(2, 0, 2.0), shell(2, 1, electrons)];
        free_atom(8, 0.0, Some(&shells), &options()).unwrap().summary
    };
    assert_eq!(oxygen(4.0 - 4e-10), oxygen(4.0));
}

/// O2- in a sphere with the charge 2 and the radius 2.28 Bohr, and Cl- with 1 and 3.05. Energies: own.
#[test]
fn b9_ions_in_a_sphere() {
    let sphere = |sphere, step| AtomOptions { sphere: Some(sphere), step, ..options() };
    let oxygen = free_atom(8, -2.0, None, &sphere((2.0, 2.28), 0.025)).unwrap().summary;
    close("B9 virial theorem", oxygen.virial, 0.0, 2e-7);
    close("O2-", oxygen.total, -74.4073896, 1e-7);
    let chlorine = free_atom(17, -1.0, None, &sphere((1.0, 3.05), 0.0125)).unwrap().summary;
    close("Cl-", chlorine.total, -461.0267763, 1e-7);
    // a sphere with less charge than the ion can be enough, or not. Level: own
    let weak = free_atom(8, -2.0, None, &sphere((1.0, 2.28), 0.0125)).unwrap();
    close("O2- in a weak sphere", highest(&weak), -0.10472, 1e-5);
    assert_eq!(free_atom(8, -2.0, None, &sphere((0.5, 2.28), 0.0125)).unwrap_err().error, Error::NegativeIon);
}

/// The coarse mesh has at most the step 0.05, there the range of the integrals is short enough.
#[test]
fn b10_largest_step() {
    for (z, change) in [(29, 1.2e-6), (79, 1.2e-5)] {
        let [rough, fine] =
            [0.025, 0.0125].map(|step| free_atom(z, 0.0, None, &AtomOptions { step, ..options() }).unwrap());
        let levels = rough.levels.iter().zip(&fine.levels).map(|(a, b)| (a.energy - b.energy).abs());
        let (rough, fine) = (rough.summary, fine.summary);
        close(&format!("B10 Z = {z}"), rough.total, fine.total, change);
        assert!((rough.total - fine.total).abs() < rough.total_error && rough.total_error < 3.0 * change);
        // the estimate for the levels is about right, not only large enough
        let ratio = levels.fold(0.0, f64::max) / rough.level_error;
        println!("B10 Z = {z}: change of a level over its estimate {ratio:.3}");
        assert!((0.2..1.2).contains(&ratio));
    }
    let fault = free_atom(29, 0.0, None, &AtomOptions { step: 0.03, ..options() }).unwrap_err();
    assert_eq!(fault.error, Error::AtomOptions);
}

#[test]
fn b11_not_bound_or_too_large() {
    let failed = |result: Result<FreeAtom, Fault>| result.unwrap_err();
    let fault = failed(free_atom(8, -2.0, None, &options()));
    assert_eq!((fault.error, fault.which), (Error::NegativeIon, [2, 1]));
    let fault = failed(free_atom(8, 0.0, None, &AtomOptions { sphere: Some((1.0, 2.28)), ..options() }));
    assert_eq!(fault.error, Error::WatsonSphere);
    // longer meshes, energies: own. Without relativity they are -1/50 and -1/72
    let hydrogen = |n| atom(1, &[shell(n, 0, 1.0)], &options());
    for (n, energy, end) in [(5, -0.0200001811, 60.0), (6, -0.0138889967, 96.0)] {
        let atom = hydrogen(n).unwrap();
        close(&format!("B11 H {n}s"), atom.summary.total, energy, 1e-10);
        assert!(atom.r[atom.r.len() - 1] > end);
    }
    let fault = failed(hydrogen(8));
    assert!(fault.error == Error::LongTail && fault.value > 5e-6 && fault.value < 2e-5, "{fault:?}");
    // K- has 1e-7 electrons beyond 60 Bohr. Level: own
    let potassium = atom(19, &with(18, &[shell(4, 0, 2.0)]), &options()).unwrap();
    assert!((-0.0145..=-0.0088).contains(&highest(&potassium)) && potassium.r[potassium.r.len() - 1] > 60.0);
}

/// The 5d electron of K falls into 4d, with one zero instead of two. The own program in Python finds the same.
#[test]
fn b12_another_orbital_is_no_result() {
    let fault = atom(19, &with(18, &[shell(5, 2, 1.0)]), &options()).unwrap_err();
    assert!(fault.error == Error::NotConverged && fault.value < 1e-9, "{fault:?}");
}

/// In a wide sphere 2p1/2 can be far outside and 2p3/2 not, or both the same. The order of the shells has chosen
/// one of these solutions without a message: the sum of r^2 was 68.6 or 41.9 for O2- and the radius 6 (found in a
/// review). Above 5 Bohr the other starts do not find every second solution, so there is no result.
#[test]
fn several_solutions_in_a_wide_sphere() {
    let ion = |z, electrons, sphere, step| {
        let mut shells = configuration(electrons, 0).unwrap();
        let run = |shells: &[Shell]| atom(z, shells, &AtomOptions { sphere: Some(sphere), step, ..options() });
        let result = run(&shells);
        shells.rotate_left(1);
        assert_eq!(format!("{result:?}"), format!("{:?}", run(&shells)));
        result
    };
    let refused = |z, sphere, step| assert_eq!(ion(z, 10, sphere, step).unwrap_err().error, Error::WatsonSphere);
    for step in [0.025, 0.0125, 0.00625] {
        refused(8, (1.0, 4.5), step);
    }
    refused(8, (1.0, 5.0), 0.025);
    refused(7, (3.0, 4.75), 0.025);
    refused(7, (3.0, 5.0), 0.025);
    // the limit. A review showed that these solutions with the radii 6.5 and 6 are not even stable
    refused(8, (2.0, 6.5), 0.0125);
    refused(7, (3.0, 6.0), 0.0125);
    refused(8, (2.0, 5.001), 0.025);
    assert!(ion(8, 10, (2.0, 5.0), 0.025).is_ok());
    let local = AtomOptions { model: AtomModel::Relativistic, sphere: Some((2.0, 5.001)), ..options() };
    assert!(atom(8, &configuration(10, 0).unwrap(), &local).is_ok());
    for (z, electrons, charge) in [(1, 2, 1.0), (7, 10, 3.0), (8, 10, 2.0), (9, 10, 1.0), (16, 18, 2.0), (17, 18, 1.0)]
    {
        for radius in [1.5, 2.25, 3.0, 4.0] {
            let result = ion(z, electrons, (charge, radius), 0.025);
            assert!(result.is_ok(), "{z} {radius}: {result:?}");
        }
    }
}

/// The largest spheres of 20 crystals (rounded up): Te2- in Rb2Te, S2- in K2S, O2- in Rb2O, N3- in LaN, I- in CsI.
/// They need a result, and it must be the same with another step.
#[test]
fn spheres_of_real_crystals() {
    for (z, electrons, sphere) in
        [(52, 54, (2.0, 4.3)), (16, 18, (2.0, 3.7)), (8, 10, (2.0, 3.4)), (7, 10, (3.0, 2.9)), (53, 54, (1.0, 4.3))]
    {
        let shells = configuration(electrons, 0).unwrap();
        let size = |step| {
            let result = atom(z, &shells, &AtomOptions { sphere: Some(sphere), step, ..options() });
            result.unwrap_or_else(|fault| panic!("{z}: {fault}")).summary.square_radius
        };
        let size = [0.0125, 0.025].map(size);
        close(&format!("Z = {z}, sum of r^2, relative"), size[1] / size[0], 1.0, 1e-6);
    }
}

/// Shells which are nearly full. The 1s level of beryllium with 1e-7 electrons less: calculation of a reviewer with
/// another method, -4.733498088. The rotation of 1s and 2s was too slow to be found, and in xenon it stopped too
/// early. So a shell is full, or it misses at least 0.1 electrons.
#[test]
fn nearly_full_shells() {
    let run = |missing| atom(4, &[shell(1, 0, 2.0 - missing), shell(2, 0, 2.0)], &options());
    let level = |missing| run(missing).unwrap().levels[0].energy;
    close("Be 1s", level(1e-7), -4.733498088, 2e-9);
    close("Be 1s, 1e-4 missing", level(0.99e-4), level(0.0) + 0.99e-3 * (level(0.1) - level(0.0)), 1e-5);
    let refused = |z, shells: &[Shell], n: i32, l: i32| {
        let fault = atom(z, shells, &options()).unwrap_err();
        assert_eq!((fault.error, fault.which), (Error::OpenShells, [n, l]));
    };
    for missing in [1.01e-4, 1e-3, 0.0999] {
        refused(4, &[shell(1, 0, 2.0 - missing), shell(2, 0, 2.0)], 1, 0);
    }
    let mut xenon = configuration(54, 0).unwrap();
    xenon[1].electrons = 1.999899999;
    refused(54, &xenon, 2, 0);
    // the difference to 6 is a little less than 0.1
    assert!(atom(10, &[shell(1, 0, 2.0), shell(2, 0, 2.0), shell(2, 1, 5.9)], &options()).is_ok());
}

/// The factor of the local exchange is not used, also not for the start.
#[test]
fn factor_of_the_local_exchange() {
    let summary = |exchange| free_atom(6, 0.0, None, &AtomOptions { exchange, ..options() }).unwrap().summary;
    assert_eq!(summary(0.0), summary(1.5));
}

/// The first try has too few iterations, the second one with half of each change is enough.
#[test]
fn second_attempt() {
    let run = |max_iterations| free_atom(10, 0.0, None, &AtomOptions { max_iterations, ..options() });
    close("neon", run(8).unwrap().summary.total, run(100).unwrap().summary.total, 1e-7);
    let fault = run(3).unwrap_err();
    assert!(fault.error == Error::NotConverged && fault.value > 1e-9 && fault.value < 1.0, "{fault:?}");
}

/// Energy, highest level, mean radius of an electron, sum of r^2, and the density at 0.1 Bohr: own.
#[test]
fn reference_values() {
    for (z, charge, energy, level, radius, square, density) in [
        (2, 0.0, -2.8618133, -0.9179907, 0.9272233, 2.369438, 2.421543),
        (8, 0.0, -74.8249998, -0.6153730, 0.9540017, 11.261218, 64.29482),
        (10, 0.0, -128.6919695, -0.8482668, 0.7886652, 9.364625, 86.76327),
        (11, 0.0, -162.0781504, -0.1823377, 0.9847875, 27.095891, 96.33735),
        (19, 0.0, -601.5268114, -0.1480292, 1.0211811, 50.944326, 138.6208),
        (28, 0.0, -1519.3116268, -0.2815303, 0.7805787, 37.242239, 225.9814),
        (29, 0.0, -1653.4624545, -0.2447758, 0.7237396, 31.752679, 241.8667),
        (79, 0.0, -19039.8442143, -0.2919349, 0.5813386, 59.946373, 927.295),
        (92, 0.0, -28070.1357979, -0.1829182, 0.6426898, 109.173312, 1304.75),
        (17, -1.0, -461.0330616, -0.1479909, 1.0475917, 38.380433, 129.9992),
    ] {
        let atom = free_atom(z, charge, None, &options()).unwrap();
        let name = |what| format!("Z = {z}, {what}");
        close(&name("energy"), atom.summary.total, energy, 1e-7);
        close(&name("level"), highest(&atom), level, 6e-8);
        close(&name("r^2"), atom.summary.square_radius, square, 1e-6);
        let step = (atom.r[1] / atom.r[0]).ln();
        let sum: f64 = atom.r.iter().zip(&atom.density).map(|(r, n)| 4.0 * PI * r.powi(4) * n * step).sum();
        close(&name("radius"), sum / atom.summary.electrons, radius, 1e-7);
        // cubic polynomial of ln r through 4 points
        let first = atom.r.iter().position(|r| *r > 0.1).unwrap() - 2;
        let x = (0.1 / atom.r[first]).ln() / step;
        let factor =
            |i: usize| (0..4).filter(|k| *k != i).map(|k| (x - k as f64) / (i as f64 - k as f64)).product::<f64>();
        let at: f64 = (0..4).map(|i| factor(i) * atom.density[first + i]).sum();
        close(&name("density at 0.1"), at, density, 1e-6 * density);
    }
}

/// Through the crystal: the largest difference to the phases with the local density for l up to 8. The values
/// are the ones of the README. They come from the own program with the crystal of this one.
#[test]
fn change_of_the_phases_of_copper() {
    let half = 0.5 * 3.615 / 0.529177210544;
    let cell = [[0.0, half, half], [half, 0.0, half], [half, half, 0.0]];
    let sites = [Site { position: [0.0; 3], radius: 0.0, kind: 0 }];
    let table = |options: &AtomOptions| {
        let copper = free_atom(29, 0.0, None, options).unwrap().atom().unwrap();
        let result = crystal(&[copper], &cell, &sites, &CrystalOptions::default(), None).unwrap();
        phases(&result.potential(0).unwrap(), &[1.0, 2.0, 4.0, 8.0, 14.0], 8, &Options::default()).unwrap()
    };
    let (local, exact) = (table(&AtomOptions::default()), table(&options()));
    for (i, expected) in [0.0613, 0.0532, 0.0431, 0.0421, 0.0314].into_iter().enumerate() {
        let change = |k: usize| {
            let change = local[k].mean - exact[k].mean;
            (change - PI * (change / PI).round()).abs()
        };
        close("change of a phase", (9 * i..9 * i + 9).map(change).fold(0.0, f64::max), expected, 6e-5);
    }
}

/// Slower, about 30 s: `cargo test --release --test hartree_fock -- --ignored`. All 103 atoms and 96 ions of
/// the table converge, at two steps, and only the ions with the charge -2 are not bound.
#[test]
#[ignore]
fn all_atoms_and_ions_of_the_table() {
    let part = |part: i32| {
        let (mut most, mut largest, mut level, mut count, mut unbound) = (0, 0.0_f64, 0.0_f64, 0, vec![]);
        for (z, charge) in (1..=103).flat_map(|z| (-3..=6).map(move |charge| (z, charge))) {
            if (z as i32 + charge + 3) % 4 != part || configuration(z, charge).is_none() {
                continue;
            }
            let run = |step| free_atom(z, charge as f64, None, &AtomOptions { step, ..options() });
            match [0.025, 0.0125].map(run) {
                [Ok(rough), Ok(fine)] => {
                    let (a, b) = (rough.summary, fine.summary);
                    let change = (a.total - b.total).abs();
                    most = most.max(a.iterations.max(b.iterations));
                    largest = largest.max(change / a.total_error);
                    let levels = rough.levels.iter().zip(&fine.levels).map(|(a, b)| (a.energy - b.energy).abs());
                    // differences below 1e-10 are only rounding
                    level = level.max((levels.fold(0.0, f64::max) - 1e-10) / a.level_error);
                    count += 1;
                    assert!(change < 1.02 * a.total_error + 1e-10 * -b.total, "{z} {charge}: {change:e} {a:?}");
                }
                [Err(a), Err(b)] if a.error == Error::NegativeIon && b.error == a.error => unbound.push((z, charge)),
                [a, b] => panic!("{z} {charge}: {:?} {:?}", a.err(), b.err()),
            }
        }
        assert!((0.5..1.2).contains(&level));
        (count, most, largest, level, unbound)
    };
    let results: Vec<_> = std::thread::scope(|scope| {
        let threads: Vec<_> = (0..4).map(|i| scope.spawn(move || part(i))).collect();
        threads.into_iter().map(|thread| thread.join().unwrap()).collect()
    });
    println!("number, most iterations, change of energy and levels over their estimates, not bound: {results:?}");
    assert_eq!(results.iter().map(|result| result.0).sum::<i32>(), 199);
    let mut unbound: Vec<_> = results.iter().flat_map(|result| result.4.clone()).collect();
    unbound.sort();
    assert_eq!(unbound, [(8, -2), (16, -2), (34, -2), (52, -2)]);
}
