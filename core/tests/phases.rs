//! Run with `cargo test -- --nocapture` to see the largest error of each test.
mod common;

use common::{read, Case};
use phaseshifts_core::{make_continuous, phases, Error, Options, Phase, Potential};
use std::f64::consts::PI;

const EV: f64 = 1.0 / 27.211386;

/// Difference of two phases without multiples of pi.
fn apart(a: f64, b: f64) -> f64 {
    let d = a - b;
    (d - PI * (d / PI).round()).abs()
}

fn options(c: f64) -> Options {
    Options { speed_of_light: c, ..Options::default() }
}

fn solve(case: &Case, options: &Options) -> Vec<Phase> {
    let potential = Potential::new(&case.r, &case.v, case.charge, case.radius, false).unwrap();
    phases(&potential, &case.energies, case.l_max, options).unwrap()
}

/// Largest difference to the reference, and largest reported error.
fn compare(name: &str) -> (f64, f64) {
    let case = read(name);
    let table = solve(&case, &options(case.c));
    assert_eq!(table.len(), case.expected.len());
    let (mut worst, mut reported) = (0.0_f64, 0.0_f64);
    for (got, expected) in table.iter().zip(&case.expected) {
        worst = worst.max(apart(got.up, expected[0])).max(apart(got.down, expected[1]));
        reported = reported.max(got.error);
    }
    println!(
        "{name}: {} phases, largest difference {worst:.1e} rad, reported numerical error {reported:.1e}",
        2 * table.len()
    );
    (worst, reported)
}

fn logarithmic(first: f64, step: f64, last: f64) -> Vec<f64> {
    let n = ((last / first).ln() / step).ceil() as i32;
    (0..=n).map(|i| first * (step * i as f64).exp()).collect()
}

fn screened(charge: f64, r: &[f64]) -> Vec<f64> {
    let a = 0.8853 / charge.cbrt();
    r.iter().map(|r| -charge / r * (-r / a).exp()).collect()
}

#[test]
fn no_potential_gives_no_phase() {
    let energies: Vec<f64> = [1.0, 3.0, 10.0, 30.0, 100.0, 200.0, 300.0, 600.0, 1000.0].map(|e| e * EV).to_vec();
    let mut worst = 0.0_f64;
    for radius in [0.8, 1.5, 2.3, 3.1, 5.0] {
        for r in [logarithmic(1e-4, 0.03, 5.0), (1..=300).map(|i| i as f64 / 60.0).collect()] {
            let potential = Potential::new(&r, &vec![0.0; r.len()], 0.0, radius, true).unwrap();
            for phase in phases(&potential, &energies, 20, &Options::default()).unwrap() {
                worst = worst.max(phase.up.abs()).max(phase.down.abs());
                assert!(phase.mean.abs() <= phase.error && phase.mesh_error == 0.0);
            }
        }
    }
    println!("no potential: largest phase {worst:.1e}");
    assert!(worst < 1e-10);
}

#[test]
fn constant_potential_agrees_with_closed_formula() {
    for name in ["well", "barrier", "well_relativistic", "barrier_relativistic", "well_very_relativistic"] {
        let (worst, reported) = compare(name);
        assert!(worst < 1e-9, "{name}: {worst:e}");
        assert!(worst < reported, "{name}: {worst:e} is larger than the reported {reported:e}");
    }
}

#[test]
fn coulomb_potential_agrees_with_closed_formula() {
    for name in ["coulomb_z29", "coulomb_z79", "coulomb_positron", "coulomb_limit"] {
        let (worst, reported) = compare(name);
        assert!(worst < 1e-9 && worst < reported, "{name}: {worst:e}, reported {reported:e}");
    }
}

/// The series of an even potential have pairs of terms which are 0 or small between large ones.
#[test]
fn polynomial_potential_agrees_with_power_series() {
    for name in ["polynomial_even", "polynomial"] {
        let (worst, reported) = compare(name);
        assert!(worst < 1e-13 && worst < reported, "{name}: {worst:e}, reported {reported:e}");
    }
}

#[test]
fn very_high_energies_and_extreme_numbers() {
    let r: Vec<f64> = (1..=8).map(|i| i as f64 / 8.0).collect();
    let free = Potential::new(&r, &[0.0; 8], 0.0, 1.0, false).unwrap();
    for energy in [1e4, 1e5, 1e6] {
        let table = phases(&free, &[energy], 8, &Options::default()).unwrap();
        let largest = table.iter().map(|p| p.up.abs().max(p.down.abs())).fold(0.0, f64::max);
        println!("no potential, {energy:e} Hartree: largest phase {largest:.1e}, reported {:.1e}", table[0].error);
        assert!(largest < 0.1 * table[0].error && table[0].error < 1e-9);
    }
    // units which are far away from all atoms: finite numbers or an error
    let r = logarithmic(1e-4, 0.03, 2.0);
    let v: Vec<f64> = r.iter().map(|r| -(-r).exp() * (3.0 * r).cos()).collect();
    for power in (-300..=300).step_by(20) {
        let scale = 10f64.powi(power);
        let (long, weak): (Vec<f64>, Vec<f64>) =
            (r.iter().map(|r| r * scale).collect(), v.iter().map(|v| v / scale / scale).collect());
        let scaled = Potential::new(&long, &weak, 0.0, 1.3 * scale, false)
            .and_then(|p| phases(&p, &[1.0 / scale / scale], 3, &options(137.0)));
        let fast = Potential::new(&r, &v, 0.0, 1.3, false).and_then(|p| phases(&p, &[1.0], 3, &options(scale)));
        for phase in [scaled, fast].into_iter().flatten().flatten() {
            assert!(
                [phase.up, phase.down, phase.mean, phase.coherence, phase.error, phase.mesh_error]
                    .iter()
                    .all(|x| x.is_finite()),
                "1e{power}: {phase:?}"
            );
        }
    }
    // here only the estimate of the error is not finite
    let r: Vec<f64> = (1..=12).map(|i| 0.1e60 * i as f64).collect();
    let v: Vec<f64> = r.iter().map(|r| -1e-200 * (1.0 + (r / 1e60).powi(2))).collect();
    let weak = Potential::new(&r, &v, 0.0, 1.1e60, false).unwrap();
    assert_eq!(phases(&weak, &[1e-200], 3, &options(1e100)), Err(Error::NoResult));
}

#[test]
fn screened_coulomb_agrees_with_power_series() {
    for name in ["z8", "z29", "z79"] {
        let (worst, _) = compare(name);
        assert!(worst < 1e-6, "{name}: {worst:e}");
    }
}

#[test]
fn smaller_tolerance_changes_less_than_reported_error() {
    for name in ["z8", "z29", "z79", "well", "barrier", "well_very_relativistic"] {
        let case = read(name);
        let best = solve(&case, &Options { tolerance: 1e-15, ..options(case.c) });
        for tolerance in [1e-3, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-13, 1e-14] {
            let table = solve(&case, &Options { tolerance, ..options(case.c) });
            let (mut change, mut reported, mut ratio) = (0.0_f64, 0.0_f64, 0.0_f64);
            for (a, b) in table.iter().zip(&best) {
                let d = apart(a.up, b.up).max(apart(a.down, b.down)).max(apart(a.mean, b.mean));
                change = change.max(d);
                reported = reported.max(a.error);
                ratio = ratio.max(d / a.error);
            }
            println!("{name}, tolerance {tolerance:.0e}: change {change:.1e}, reported {reported:.1e}, largest ratio {ratio:.2}");
            assert!(ratio < 1.0);
        }
    }
}

#[test]
fn other_meshes_agree_within_mesh_error() {
    let energies: Vec<f64> = (1..=12).map(|i| 50.0 * EV * i as f64).collect();
    for charge in [8.0, 29.0, 79.0] {
        let on = |r: &[f64]| {
            let potential = Potential::new(r, &screened(charge, r), charge, 2.5, false).unwrap();
            phases(&potential, &energies, 12, &Options::default()).unwrap()
        };
        let fine = on(&logarithmic(1e-4, 0.002, 2.6));
        let linear: Vec<f64> = (1..=2600).map(|i| i as f64 / 1000.0).collect();
        let square: Vec<f64> = (1..=500).map(|i| 2.6 * (i as f64 / 500.0).powi(2)).collect();
        // steps which are doubled three times
        let mut doubled = vec![0.001];
        while doubled[doubled.len() - 1] < 2.6 {
            let step = 0.001 * f64::from(1 << (doubled.len() / 100).min(4));
            doubled.push(doubled[doubled.len() - 1] + step);
        }
        for (name, r) in [
            ("logarithmic 0.0625", logarithmic(1e-4, 0.0625, 2.6)),
            ("logarithmic 0.03", logarithmic(1e-4, 0.03, 2.6)),
            ("logarithmic 0.01", logarithmic(1e-5, 0.01, 2.6)),
            ("linear 0.001", linear),
            ("square 500", square),
            ("doubled steps", doubled),
        ] {
            let (mut change, mut reported, mut ratio) = (0.0_f64, 0.0_f64, 0.0_f64);
            for (a, b) in on(&r).iter().zip(&fine) {
                let d = apart(a.up, b.up).max(apart(a.down, b.down));
                change = change.max(d);
                reported = reported.max(a.mesh_error);
                ratio = ratio.max(d / (a.mesh_error + a.error + b.mesh_error + b.error));
            }
            println!("Z = {charge}, {name} ({} points): change {change:.1e}, reported {reported:.1e}, largest ratio {ratio:.2}", r.len());
            assert!(ratio < 1.0);
        }
    }
}

#[test]
fn rounded_potential_values_are_part_of_the_mesh_error() {
    let case = read("z29");
    let exact = solve(&case, &options(case.c));
    let v = case.r.iter().zip(&case.v).map(|(r, v)| (r * v * 1e5).round() / 1e5 / r).collect();
    let rounded = solve(&Case { v, ..case }, &options(case.c));
    let (mut change, mut reported) = (0.0_f64, 0.0_f64);
    for (a, b) in rounded.iter().zip(&exact) {
        let d = apart(a.up, b.up).max(apart(a.down, b.down));
        change = change.max(d);
        reported = reported.max(a.mesh_error);
        // Single phases can be a little above, where the rounded values are all equal.
        assert!(d < 1.5 * a.mesh_error);
    }
    println!("r V rounded to 5 decimals: change {change:.1e}, reported {reported:.1e}");
    assert!(change > 1e-8 && change < reported);
}

#[test]
fn radius_and_mesh_end() {
    let energies = [0.3, 2.0, 9.0];
    let mesh = |last: f64| -> Vec<f64> { (1..=100).map(|i| last * i as f64 / 100.0).collect() };
    let well = |last: f64, radius: f64, extend| {
        let potential = Potential::new(&mesh(last), &[-1.3; 100], 0.0, radius, extend).unwrap();
        phases(&potential, &energies, 10, &Options::default()).unwrap()
    };
    let same = |a: &[Phase], b: &[Phase]| {
        a.iter().zip(b).map(|(a, b)| apart(a.up, b.up).max(apart(a.down, b.down))).fold(0.0, f64::max)
    };
    let at_2 = well(2.0, 2.0, false);
    // the well continues to the radius, or is cut there
    assert!(same(&at_2, &well(1.99, 2.0, true)) < 1e-12);
    assert!(same(&at_2, &well(2.7, 2.0, false)) < 1e-12);
    assert!(same(&at_2, &well(2.7, 2.7, false)) > 1e-2);
}

#[test]
fn values_beyond_the_radius_belong_to_the_curve() {
    let r = logarithmic(1e-4, 0.03, 3.0);
    let v = screened(29.0, &r).iter().map(|v| v - 0.4).collect::<Vec<_>>();
    let zeros = r.iter().zip(&v).map(|(r, v)| if *r < 2.5 { *v } else { 0.0 }).collect::<Vec<_>>();
    let on = |v: &[f64]| {
        phases(&Potential::new(&r, v, 29.0, 2.5, false).unwrap(), &[1.0, 5.0, 15.0], 8, &Options::default()).unwrap()
    };
    let (mut change, mut ratio) = (0.0_f64, 0.0_f64);
    for (a, b) in on(&v).iter().zip(&on(&zeros)) {
        change = change.max(apart(a.up, b.up));
        ratio = ratio.max(apart(a.up, b.up) / b.mesh_error);
    }
    println!("zeros beyond the radius: change {change:.1e}, largest ratio to mesh_error {ratio:.2}");
    assert!(change > 1e-4 && ratio < 1.0);
}

#[test]
fn wave_number_without_relativity_outside() {
    // l = 0 without potential: P = sin(K r) inside with the relativistic K, outside k = sqrt(2E)
    let r = logarithmic(1e-3, 0.05, 2.5);
    let potential = Potential::new(&r, &vec![0.0; r.len()], 0.0, 2.0, false).unwrap();
    let energies = [1.0, 5.0, 20.0];
    let c = 30.0;
    let table = phases(&potential, &energies, 0, &Options { relativistic_outside: false, ..options(c) }).unwrap();
    for (energy, phase) in energies.iter().zip(&table) {
        let (inside, k) = ((2.0 * energy + energy * energy / (c * c)).sqrt(), (2.0 * energy).sqrt());
        let expected = (k / inside * (inside * 2.0).tan()).atan() - k * 2.0;
        assert!(expected.abs() > 1e-4 && apart(phase.up, expected) < 1e-12);
    }
}

/// sin(d) exp(i d) as real and imaginary part, what a program without spin uses.
fn t(phase: f64) -> [f64; 2] {
    [phase.sin() * phase.cos(), phase.sin() * phase.sin()]
}

/// Largest difference between the average of t over the spins and (S - 1)/(2i).
fn identity(l: usize, p: &Phase) -> f64 {
    let (l, a, b) = (l as f64, t(p.up), t(p.down));
    let average = [0, 1].map(|i| ((l + 1.0) * a[i] + l * b[i]) / (2.0 * l + 1.0));
    let (sin, cos) = (2.0 * p.mean).sin_cos();
    let from_mean = [0.5 * p.coherence * sin, 0.5 * (1.0 - p.coherence * cos)];
    (average[0] - from_mean[0]).abs().max((average[1] - from_mean[1]).abs())
}

/// Phases of a well with resonances which are at different energies for the two spins.
fn resonances() -> (Vec<f64>, usize, Vec<Phase>) {
    let case = read("well_very_relativistic");
    let energies: Vec<f64> = (1..=4000).map(|i| 0.002 * i as f64).collect();
    let potential = Potential::new(&case.r, &case.v, 0.0, case.radius, false).unwrap();
    let table = phases(&potential, &energies, 6, &options(case.c)).unwrap();
    (energies, 6, table)
}

#[test]
fn mean_gives_the_average_amplitude_of_both_spins() {
    let (_, l_max, table) = resonances();
    let (mut worst, mut jump, mut least) = (0.0_f64, 0.0_f64, 1.0_f64);
    for (i, p) in table.iter().enumerate() {
        let l = i % (l_max + 1);
        worst = worst.max(identity(l, p));
        least = least.min(p.coherence);
        assert!(
            p.up.abs() <= PI / 2.0 && (p.down - p.up).abs() <= PI / 2.0 + 1e-15 && (p.mean - p.up).abs() < PI / 4.0
        );
        assert!(p.coherence <= 1.0 + 1e-15 && p.coherence >= 1.0 / (2 * l + 1) as f64 - 1e-15);
        assert!(l > 0 || p.up == p.down && p.up == p.mean && p.coherence == 1.0);
        if i > l_max {
            jump = jump.max(apart(p.mean, table[i - l_max - 1].mean));
        }
    }
    println!("average of t against mean and coherence: {worst:.1e}, smallest coherence {least:.2}, largest step of the mean {jump:.2} (without pi)");
    assert!(worst < 1e-14 && least < 0.5 && jump < 0.1);
    // the usual mean for small differences
    let gold = read("z79");
    let mut third_order = 0.0_f64;
    for (i, p) in solve(&gold, &options(gold.c)).iter().enumerate() {
        let (l, difference) = ((i % (gold.l_max + 1)) as f64, p.down - p.up);
        if difference.abs() < 0.3 {
            let usual = ((l + 1.0) * p.up + l * p.down) / (2.0 * l + 1.0);
            third_order = third_order.max((p.mean - usual).abs() / (difference.abs().powi(3) + 1e-13));
        }
    }
    println!("mean - usual mean = {third_order:.3} (up - down)^3 at most");
    assert!(third_order < 0.1);
}

#[test]
fn continuous_curves() {
    let (energies, l_max, table) = resonances();
    let mut smooth = table.clone();
    let largest = make_continuous(&mut smooth, &energies, l_max).unwrap();
    let step = |table: &[Phase], x: fn(&Phase) -> f64| {
        (l_max + 1..table.len()).map(|i| (x(&table[i]) - x(&table[i - l_max - 1])).abs()).fold(0.0, f64::max)
    };
    println!("continuous: largest change {largest:.2}");
    assert!(step(&table, |p| p.up) > 3.0 && largest < 0.7);
    assert_eq!(largest, step(&smooth, |p| p.up).max(step(&smooth, |p| p.down)).max(step(&smooth, |p| p.mean)));
    for (i, (a, b)) in table.iter().zip(&smooth).enumerate() {
        for (x, y) in [(a.up, b.up), (a.down, b.down), (a.mean, b.mean)] {
            assert!(((y - x) / PI - ((y - x) / PI).round()).abs() < 1e-14);
        }
        assert!(identity(i % (l_max + 1), b) < 1e-13 && a.coherence == b.coherence && a.error == b.error);
    }
    let backwards: Vec<f64> = energies.iter().rev().copied().collect();
    assert_eq!(make_continuous(&mut smooth, &backwards, l_max), Err(Error::Energy));
    assert_eq!(make_continuous(&mut smooth, &vec![1.0; 4000], l_max), Err(Error::Energy));
    assert_eq!(make_continuous(&mut smooth, &energies[1..], l_max), Err(Error::Length));
    assert_eq!(make_continuous(&mut smooth, &energies, usize::MAX), Err(Error::Length));
    assert_eq!(make_continuous(&mut [], &[], 3), Ok(0.0));
}

#[test]
fn wrong_charge_or_unit_is_found_without_false_alarm() {
    // a charge wrong by 1, and Rydberg instead of Hartree
    for (first, z) in [1e-4, 1e-3, 1e-2].into_iter().flat_map(|first| (1..=100).map(move |z| (first, z))) {
        let r = logarithmic(first, 0.03, 2.5);
        let z = f64::from(z);
        let v = screened(z, &r);
        let twice: Vec<f64> = v.iter().map(|v| 2.0 * v).collect();
        let new = |v: &[f64], z: f64| Potential::new(&r, v, z, 2.4, false).err();
        assert_eq!(
            [new(&v, z), new(&v, z + 1.0), new(&v, z - 1.0), new(&twice, z)],
            [None, Some(Error::Charge), Some(Error::Charge), Some(Error::Charge)]
        );
    }
    // smooth potentials with a finite value at the origin on coarse meshes
    for points in [7, 12, 30] {
        let r: Vec<f64> = (1..=points).map(|i| 2.5 * i as f64 / points as f64).collect();
        for i in 0..200 {
            let (depth, wave) = (0.5 * i as f64 - 50.0, 0.037 * (i * 37 % 100) as f64 * points as f64 / 25.0);
            let v: Vec<f64> = r.iter().map(|r| depth * (wave * r).cos()).collect();
            assert!(Potential::new(&r, &v, 0.0, 2.5, false).is_ok(), "{points} points, {depth} cos({wave} r)");
        }
    }
}

#[test]
fn wrong_input_gives_errors() {
    let r: Vec<f64> = (1..=50).map(|i| 0.05 * i as f64).collect();
    let v = screened(8.0, &r);
    let new = |r: &[f64], v: &[f64], charge, radius| Potential::new(r, v, charge, radius, false).err();
    let with = |list: &[f64], i: usize, x: f64| {
        let mut list = list.to_vec();
        list[i] = x;
        list
    };
    assert_eq!(new(&r, &v, 8.0, 2.5), None);
    assert_eq!(new(&[], &[], 0.0, 1.0), Some(Error::Length));
    assert_eq!(new(&r[..6], &v[..6], 8.0, 0.2), Some(Error::Length));
    assert_eq!(new(&r, &v[..49], 8.0, 2.0), Some(Error::Length));
    for bad in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        assert_eq!(new(&with(&r, 7, bad), &v, 8.0, 2.0), Some(Error::NotFinite));
        assert_eq!(new(&r, &with(&v, 9, bad), 8.0, 2.0), Some(Error::NotFinite));
        assert_eq!(new(&r, &v, bad, 2.0), Some(Error::Charge));
        assert_eq!(new(&r, &v, 8.0, bad), Some(Error::Radius));
    }
    assert_eq!(new(&with(&r, 4, r[3]), &v, 8.0, 2.0), Some(Error::MeshNotIncreasing));
    assert_eq!(new(&with(&r, 4, 0.01), &v, 8.0, 2.0), Some(Error::MeshNotIncreasing));
    assert_eq!(new(&with(&r, 0, 0.0), &v, 8.0, 2.0), Some(Error::MeshNotIncreasing));
    assert_eq!(new(&with(&r, 0, -0.1), &v, 8.0, 2.0), Some(Error::MeshNotIncreasing));
    for radius in [2.6, 0.05, 0.01, 0.0, -1.0] {
        assert_eq!(new(&r, &v, 8.0, radius), Some(Error::Radius));
    }
    assert_eq!(Potential::new(&r, &v, 8.0, 2.6, true).err(), Some(Error::Radius));
    assert_eq!(new(&r, &v, 0.0, 2.0), Some(Error::Charge));
    assert_eq!(new(&r, &v, 9.0, 2.0), Some(Error::Charge));
    assert_eq!(new(&r, &v.iter().map(|v| 2.0 * v).collect::<Vec<_>>(), 8.0, 2.0), Some(Error::Charge));

    let good = Potential::new(&r, &v, 8.0, 2.5, false).unwrap();
    let run = |energies: &[f64], l_max, options: &Options| phases(&good, energies, l_max, options).err();
    let normal = Options::default();
    assert_eq!(run(&[1.0], 100, &normal), None);
    assert_eq!(run(&[], 5, &normal), None);
    for bad in [0.0, -0.0, -1.0, f64::NAN, f64::INFINITY] {
        assert_eq!(run(&[1.0, 2.0, bad], 5, &normal), Some(Error::Energy));
        assert_eq!(run(&[1.0], 5, &options(bad)), Some(Error::SpeedOfLight));
        assert_eq!(run(&[1.0], 5, &Options { tolerance: bad, ..normal }), Some(Error::Tolerance));
    }
    assert_eq!(run(&[1.0], 5, &options(7.9)), Some(Error::SpeedOfLight));
    assert_eq!(run(&[1.0], 101, &normal), Some(Error::TooManyL));
    assert_eq!(run(&[1.0, 1e-30], 20, &normal), Some(Error::EnergyRange));
    assert_eq!(run(&[1e12], 20, &normal), Some(Error::EnergyRange));
    // finite numbers, but no result is possible
    let start = std::time::Instant::now();
    for strong in [1e12, 1e100, 1e300] {
        let wall = Potential::new(&r, &vec![strong; 50], 0.0, 2.0, false).unwrap();
        assert_eq!(phases(&wall, &[1.0], 2, &normal).err(), Some(Error::NoResult));
    }
    assert!(start.elapsed().as_secs() < 5);
    assert!(Error::MeshNotIncreasing.to_string().ends_with("(leave out a point at r = 0)"));
}
