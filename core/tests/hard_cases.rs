//! Crystals and slabs which are difficult for the program, and symmetry of slabs and ions.
//! `cargo test --test hard_cases -- --nocapture` shows all numbers.
mod models;

use models::{e, g, ion, logarithmic, m13, m79, shells, Model};
use phaseshifts_core::{crystal, exchange, Atom, Crystal, CrystalOptions, Error, Fault, Site, SlabConstant, Warning};
use std::f64::consts::PI;

type Vector = [f64; 3];

fn site(position: Vector, radius: f64, kind: u32) -> Site {
    Site { position, radius, kind }
}

fn with(max_error: f64) -> CrystalOptions {
    CrystalOptions { max_error, ..CrystalOptions::default() }
}

fn planes(max_error: f64) -> CrystalOptions {
    CrystalOptions { slab: SlabConstant::Planes, ..with(max_error) }
}

fn close(name: &str, value: f64, expected: f64, tolerance: f64) {
    println!("{name}: {value:.12}, difference {:.1e}", value - expected);
    assert!((value - expected).abs() <= tolerance, "{name}: {value:.15} instead of {expected:.15}");
}

fn has(crystal: &Crystal, warning: Warning) -> bool {
    crystal.summary.warnings & warning as i32 != 0
}

/// Largest difference of r V(r) of two spheres with the same radii.
fn difference(a: &Crystal, i: usize, b: &Crystal, j: usize) -> f64 {
    let (a, b) = (a.curves(i), b.curves(j));
    let change = |k: usize| a.r[k] * (a.v[k] - b.v[k]).abs() + (a.r[k] - b.r[k]).abs();
    (0..a.r.len()).map(change).fold(0.0, f64::max)
}

/// Largest differences of the first potential of two crystals with their constants: at all radii, and
/// beyond 0.5 Bohr. Both estimates must be larger.
fn within_the_estimates(name: &str, result: &Crystal, right: &Crystal) -> [f64; 2] {
    let constant = (result.summary.mean - right.summary.mean).abs();
    let from = |from: f64| {
        let spheres = 0..right.spheres.len();
        let part = |i: usize| {
            let (a, b) = (result.curves(i), right.curves(i));
            (0..a.r.len()).filter(move |k| a.r[*k] >= from).map(move |k| (a.v[k] - b.v[k]).abs())
        };
        spheres.flat_map(part).fold(constant, f64::max)
    };
    let (real, s) = ([from(0.0), from(0.5)], &result.summary);
    println!(
        "{name}: estimated errors {:.1e} and {:.1e} beyond 0.5 Bohr, real errors {:.1e} and {:.1e}",
        s.inner_error, s.error, real[0], real[1]
    );
    assert!(real[0] <= s.inner_error && real[1] <= s.error, "{name}: the estimate is too small");
    assert_eq!(has(result, Warning::InnerError), s.inner_error > 1e-2);
    real
}

fn fcc(a: f64) -> [Vector; 3] {
    let a = a / 2.0;
    [[0.0, a, a], [a, 0.0, a], [a, a, 0.0]]
}

fn sc(a: f64) -> [Vector; 3] {
    [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]]
}

fn empty() -> Atom {
    let r = logarithmic(1e-3, 0.1, 5.0);
    Atom::new(&r, &vec![0.0; r.len()], 0.0, 0.0).unwrap()
}

/// Three spheres of which each covers a part of the others' common surface: for some faces of
/// the cells the foot of the perpendicular is outside of the face.
#[test]
fn t18_three_overlapping_spheres() {
    let cell = [[5.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]];
    let sites = [site([0.0; 3], 1.0, 0), site([1.6, 0.0, 0.0], 1.0, 0), site([0.8, 0.7, 0.0], 1.0, 0)];
    for (max_error, tolerance) in [(1e-5, 1e-5), (1e-9, 1e-9)] {
        let options = CrystalOptions { allow_overlap: true, ..with(max_error) };
        let result = crystal(&[empty()], &cell, &sites, &options, None).unwrap();
        close("T18 volume", result.summary.volume, 34.800047021065, tolerance);
    }
}

/// T22: hydrogen in a cell 20 x 20 x 100. The next neighbours after the first ones are far away.
#[test]
fn t22_cell_with_much_empty_space() {
    let cell = [[20.0, 0.0, 0.0], [0.0, 20.0, 0.0], [0.0, 0.0, 100.0]];
    let result = crystal(&[e(1.0, 2.0).atom(0.0025, 40.0)], &cell, &[site([0.0; 3], 10.0, 0)], &with(1e-6), None);
    let result = result.unwrap();
    close("T22 volume", result.summary.volume, 40_000.0 - 4000.0 * PI / 3.0, 1e-9);
    close("T22 V_x(R)", exchange(2.0 / 3.0, result.spheres[0].density), -0.000870398217, 1e-10);
    assert!(result.summary.check_error < 1e-6 && has(&result, Warning::EmptySpace));
}

/// Long flat cells. Their constant has no meaning with so much vacuum, there is a warning.
#[test]
fn long_flat_cells() {
    let atom = [m13().atom(0.0125, 30.0)];
    for length in [20.0, 40.0, 100.0] {
        let cell = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, length]];
        let skew = [[5.0, 0.0, 0.0], [-15.0, 5.0, 0.0], [35.0, -20.0, length]];
        let result = crystal(&atom, &cell, &[site([0.0; 3], 0.0, 0)], &with(1e-5), None).unwrap();
        let other = crystal(&atom, &skew, &[site([1.0, 2.0, 3.0], 0.0, 0)], &with(1e-5), None).unwrap();
        println!("length {length}: V_I {:.7}, error {:.1e}", result.summary.mean, result.summary.error);
        assert!(has(&result, Warning::EmptySpace));
        assert!((other.summary.mean - result.summary.mean).abs() < 1e-10);
        assert!(difference(&result, 0, &other, 0) < 1e-10);
    }
    // the sphere of an atom in a slab does not know about the box
    let layer = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0]];
    let layer = crystal(&atom, &layer, &[site([0.0; 3], 0.0, 0)], &planes(1e-5), None).unwrap();
    let cell = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0], [0.0, 0.0, 100.0]];
    let boxed = crystal(&atom, &cell, &[site([0.0; 3], 0.0, 0)], &with(1e-5), None).unwrap();
    close("Coulomb potential, layer in a box", boxed.spheres[0].coulomb, layer.spheres[0].coulomb, 1e-7);
}

/// Layers of hexagons with a large distance, in two descriptions.
#[test]
fn hexagonal_layers() {
    let (a, h) = (4.6, 4.6 * 0.75_f64.sqrt());
    let atom = [e(6.0, 3.0).atom(0.0125, 25.0)];
    let sites = |x: f64| {
        let third = |i: f64, z: f64| [x + a / 2.0 * i, h / 3.0 * i, z];
        [[x, 0.0, 0.0], third(1.0, 0.0), [x, 0.0, 6.35], third(2.0, 6.35)].map(|p| site(p, 0.0, 0))
    };
    let flat = [[a, 0.0, 0.0], [-a / 2.0, h, 0.0], [0.0, 0.0, 12.7]];
    let skew = [[a, 0.0, 0.0], [1.5 * a, h, 0.0], [7.0 * a, 2.0 * h, 12.7]];
    let first = crystal(&atom, &flat, &sites(0.0), &with(1e-6), None).unwrap();
    let second = crystal(&atom, &skew, &sites(-3.0 * a), &with(1e-6), None).unwrap();
    assert_eq!(first.spheres.iter().map(|s| s.same_as).collect::<Vec<_>>(), [0, 1, 0, 1]);
    println!("two kinds of places: steps {:.8} and {:.8}", first.spheres[0].step, first.spheres[1].step);
    for i in 0..4 {
        assert!(difference(&first, i, &second, i) < 1e-10);
    }
    assert!((first.summary.mean - second.summary.mean).abs() < 1e-10);
}

#[test]
fn atoms_at_the_border_of_the_cell() {
    let atoms = [m13().atom(0.0125, 30.0), e(4.0, 2.6).atom(0.0125, 20.0)];
    let a = 6.5;
    let run = |sites: &[Site]| crystal(&atoms, &sc(a), sites, &with(1e-5), None);
    let middle = run(&[site([0.0; 3], 0.0, 0), site([a / 2.0; 3], 0.0, 1)]).unwrap();
    for (corner, other) in [([a, 0.0, 0.0], [a / 2.0; 3]), ([a, a, a], [1.5 * a, -0.5 * a, 100.5 * a])] {
        let border = run(&[site(corner, 0.0, 0), site(other, 0.0, 1)]).unwrap();
        assert!((border.summary.mean - middle.summary.mean).abs() < 1e-11);
        assert!((0..2).all(|i| difference(&border, i, &middle, i) < 1e-11));
    }
    // the same atom on two opposite sides of the cell
    let fault = run(&[site([0.0; 3], 0.0, 0), site([a / 2.0; 3], 0.0, 1), site([0.0, a, a], 0.0, 0)]).unwrap_err();
    assert_eq!((fault.error, fault.which), (Error::SamePlace, [0, 2]));
}

/// Hydrogen next to an atom with 79 electrons, with radii from the potentials and from the user.
#[test]
fn very_different_atoms_and_radii() {
    let atoms = |step| [m79().atom(step, 25.0), e(1.0, 2.0).atom(step, 25.0)];
    let (coarse, fine) = (atoms(0.025), atoms(0.00625));
    let places = [[0.0; 3], [4.5, 0.0, 0.0]];
    for radii in [[0.0, 0.0], [3.1, 0.3], [0.4, 3.1]] {
        let sites = [site(places[0], radii[0], 0), site(places[1], radii[1], 1)];
        let a = crystal(&coarse, &fcc(9.0), &sites, &with(1e-4), None).unwrap();
        let b = crystal(&fine, &fcc(9.0), &sites, &with(3e-7), None).unwrap();
        let worst =
            (a.summary.mean - b.summary.mean).abs().max((a.summary.mean_density - b.summary.mean_density).abs());
        println!(
            "radii {:.4} {:.4}: V_I {:.8}, estimated error {:.1e}, change {worst:.1e}, two ways {:.1e}",
            a.spheres[0].radius, a.spheres[1].radius, a.summary.mean, a.summary.error, b.summary.check_error
        );
        assert!(worst < a.summary.error && a.summary.error < 5e-5 && b.summary.check_error < 1e-7);
        assert!((0..2).all(|i| a.curves(i).r[0] == 1e-5 && a.curves(i).r[599] == a.spheres[i].radius));
        let (Some(first), charge) = (b.curves(1).v.first(), b.curves(0)) else { unreachable!() };
        assert!((first * 1e-5 + 1.0).abs() < 1e-4 && (charge.v[0] * 1e-5 + 79.0).abs() < 1e-2);
    }
}

fn difference_of(name: &str, reference: &Crystal, result: Result<Crystal, Fault>) {
    match result {
        Err(fault) => println!("{name}: refused, {fault}"),
        Ok(result) => {
            within_the_estimates(name, &result, reference);
        }
    }
}

/// T17: the estimated error is larger than the real one, for many kinds of bad input. With the
/// normal limit most of them are refused.
#[test]
fn t17_the_estimate_covers_the_error() {
    let atoms = [m13(), e(8.0, 3.0), m79()];
    let on = |r: Vec<f64>| -> Result<Vec<Atom>, Fault> {
        let table = |m: &Model| r.iter().map(|r| m.density(*r)).collect::<Vec<_>>();
        atoms.iter().map(|m| Atom::new(&r, &table(m), m.charge, m.electrons)).collect()
    };
    let crystals: [(&str, Vec<Vector>, Vec<Site>, bool); 4] = [
        ("fcc", fcc(7.65).to_vec(), vec![site([0.0; 3], 0.0, 0)], false),
        ("oxide", fcc(8.0).to_vec(), vec![site([0.0; 3], 0.0, 0), site([4.0, 0.0, 0.0], 0.0, 1)], false),
        ("heavy, open", sc(6.2).to_vec(), vec![site([0.0; 3], 2.4, 2)], false),
        ("layer", fcc(7.65)[..2].to_vec(), vec![site([0.0; 3], 0.0, 0), site([1.9, 1.9, 3.0], 0.0, 1)], true),
    ];
    for (name, cell, sites, slab) in crystals {
        let mut sites = sites;
        let run_from = |first_radius, sites: &[Site], first, step, last, max_error| {
            let options = CrystalOptions { first_radius, ..if slab { planes(max_error) } else { with(max_error) } };
            crystal(&on(logarithmic(first, step, last))?, &cell, sites, &options, None)
        };
        let run = |sites: &[Site], first, step, last, max_error| run_from(1e-5, sites, first, step, last, max_error);
        let reference = run(&sites, 1e-6, 0.0025, 30.0, 1e-8).unwrap();
        // the estimate is about the potentials for given radii, not about default radii
        sites.iter_mut().zip(&reference.spheres).for_each(|(site, sphere)| site.radius = sphere.radius);
        for step in [0.1, 0.05, 0.025, 0.0125] {
            difference_of(&format!("{name}, step {step}"), &reference, run(&sites, 1e-6, step, 30.0, 1.0));
        }
        for last in [9.0, 12.0, 16.0] {
            difference_of(&format!("{name}, table to {last}"), &reference, run(&sites, 1e-6, 0.0125, last, 1.0));
        }
        for first in [1e-2, 1e-3, 1e-4, 1e-5] {
            let from = |table, step, max_error| run_from(first, &sites, table, step, 30.0, max_error);
            let reference = from(1e-6, 0.0025, 1e-8).unwrap();
            difference_of(&format!("{name}, table from {first:.0e}"), &reference, from(first, 0.0125, 1.0));
        }
    }
}

/// Tables with few digits: the exchange potential takes a third of the relative error of the
/// density at each point (second review, the estimate was up to 14 times too small).
#[test]
fn rounded_tables() {
    let be = shells(4.0, &[(2.0, 1, 3.7), (2.0, 2, 0.975)]);
    let hcp = vec![[4.33, 0.0, 0.0], [-2.165, 3.75, 0.0], [0.0, 0.0, 6.77]];
    let two = vec![site([0.0; 3], 2.1, 0), site([2.165, 1.25, 3.385], 2.1, 0)];
    let one = |radius| vec![site([0.0; 3], radius, 0)];
    for (name, model, cell, sites) in [
        ("Be", be, hcp, two),
        ("H", e(1.0, 2.0), sc(8.0).to_vec(), one(2.0)),
        ("M13", m13(), fcc(7.65).to_vec(), one(0.0)),
        ("M79", m79(), fcc(7.65).to_vec(), one(0.0)),
    ] {
        let run = |step, digits: usize, exchange| {
            let r = logarithmic(1e-6, step, 30.0);
            let value = |r: &f64| format!("{:.*e}", digits - 1, model.density(*r)).parse().unwrap();
            let atom = Atom::new(&r, &r.iter().map(value).collect::<Vec<f64>>(), model.charge, model.electrons);
            crystal(&[atom.unwrap()], &cell, &sites, &CrystalOptions { exchange, ..with(1.0) }, None).unwrap()
        };
        // also without exchange: the Coulomb potential alone
        for exchange in [2.0 / 3.0, 0.0] {
            let right = run(0.004, 17, exchange);
            let digits = [4, 5, 6, 7, 17];
            let coarse = [(0.05, 17), (0.1, 17), (0.2, 17)];
            for (step, digits) in
                [0.008, 0.0125, 0.02, 0.025].iter().flat_map(|s| digits.map(|d| (*s, d))).chain(coarse)
            {
                let name = format!("{name}, exchange {exchange:.1}, step {step}, {digits} digits");
                within_the_estimates(&name, &run(step, digits, exchange), &right);
            }
        }
    }
}

/// Mistakes in the radii are found before the calculation, not after minutes.
#[test]
fn radii_are_checked_first() {
    // an empty sphere at the distance 3.825 which is larger than this, and one which leaves too little
    let atoms = [m13().atom(0.0125, 25.0), empty()];
    let (n, a) = (6, 7.65);
    let mut sites: Vec<Site> = (0..4 * n * n * n)
        .map(|i| {
            let [x, y, z] = [i / 4 % n, i / 4 / n % n, i / 4 / n / n].map(|k| k as f64 * a);
            let [u, v, w] = [[0.0, 0.0, 0.0], [0.0, 0.5, 0.5], [0.5, 0.0, 0.5], [0.5, 0.5, 0.0]][i % 4];
            site([x + u * a, y + v * a, z + w * a], 0.0, 0)
        })
        .collect();
    let last = sites.len();
    for (radius, second) in [(4.0, last as i32), (3.825, last as i32), (3.825 - 1e-6, -1)] {
        sites.push(site([0.5 * a, 0.0, 0.0], radius, 1));
        let start = std::time::Instant::now();
        let fault = crystal(&atoms, &sc(n as f64 * a), &sites, &with(1e-4), None).unwrap_err();
        println!("{fault}, sites {:?}, {:.1} s", fault.which, start.elapsed().as_secs_f64());
        assert_eq!((fault.error, fault.which[1]), (Error::SphereRadius, second));
        assert!(start.elapsed().as_secs_f64() < 5.0);
        sites.pop();
    }
}

/// Tables which end too early are refused. With a late start the potential is only wrong near the
/// nucleus, `inner_error` shows it.
#[test]
fn incomplete_tables() {
    let one = |model: &Model, first: f64, last: f64, a: f64, radius: f64| {
        let r = logarithmic(first, 0.0125, last);
        let density: Vec<f64> = r.iter().map(|r| model.density(*r)).collect();
        let atom = Atom::new(&r, &density, model.charge, model.electrons)?;
        let options = CrystalOptions { first_radius: first.max(1e-5), ..with(1e-5) };
        crystal(&[atom], &fcc(a), &[site([0.0; 3], radius, 0)], &options, None)
    };
    let heavy = shells(79.0, &[(2.0, 1, 79.0), (77.0, 1, 1.0)]);
    let light = e(1.0, 2.0);
    for (name, model, first, a) in [("T23 Z = 79 from 1e-4", &heavy, 1e-4, 7.7), ("T23 H from 0.03", &light, 0.03, 6.0)]
    {
        let result = one(model, first, 30.0, a, 0.0).unwrap().summary;
        println!("{name}: {:.1e} near the nucleus, {:.1e} beyond 0.5 Bohr", result.inner_error, result.error);
        assert!(result.inner_error > 1e-5 && result.error < 1e-5);
    }
    let fault = one(&m13(), 1e-6, 9.0, 7.65, 0.0).unwrap_err();
    println!("M13 to 9: {fault}");
    assert_eq!(fault.error, Error::TableAccuracy);
    assert_eq!(one(&m13(), 1e-6, 2.0, 7.65, 0.0).unwrap_err().error, Error::TableEnd);
    assert_eq!(one(&m13(), 1e-6, 5.0, 7.65, 0.0).unwrap_err().error, Error::Electrons);
    assert!(one(&heavy, 1e-5, 30.0, 7.7, 0.0).is_ok() && one(&light, 3e-3, 25.0, 6.0, 0.0).is_ok());
}

/// The formulas for a slab of ions: closed for the Coulomb potential, and the shift to the bulk.
#[test]
fn t19_t20_slabs_of_ions() {
    let atoms = [ion(12.0, 10.0, 6.0).atom(0.0025, 14.0), ion(9.0, 10.0, 4.0).atom(0.0025, 14.0)];
    let cell = [[5.0, 0.0, 0.0], [0.0, 5.0, 0.0]];
    let sites = [site([0.0; 3], 1.9, 0), site([2.5, 2.5, 2.2], 2.1, 1), site([2.5, 2.5, -2.2], 2.1, 1)];
    let layer = crystal(&atoms, &cell, &sites, &planes(1e-7), None).unwrap();
    close("T19 V_C,I", layer.summary.coulomb, -0.254283424787, 1e-9);
    close("T19 dipole", layer.summary.dipole, 0.0, 1e-14);

    // T20 with real densities: +1, -2, +1 at the heights -2, 0, 2 with the period 6
    let atoms = [ion(3.0, 2.0, 6.0).atom(0.005, 14.0), ion(8.0, 10.0, 6.0).atom(0.005, 14.0)];
    let unit = |k: usize| {
        let z = 6.0 * k as f64;
        [site([0.0, 0.0, z - 2.0], 0.8, 0), site([0.0, 0.0, z], 1.2, 1), site([0.0, 0.0, z + 2.0], 0.8, 0)]
    };
    let bulk = crystal(&atoms, &sc(6.0), &unit(0), &with(1e-6), None).unwrap();
    let run = |sites: &[Site], bulk: &Crystal| crystal(&atoms, &sc(6.0)[..2], sites, &with(1e-6), Some(bulk));
    // one repeat without the next plane
    let fault = run(&unit(0), &bulk).unwrap_err();
    assert_eq!((fault.error, fault.value), (Error::BulkCell, 6.0));
    for repeats in [2, 3, 5, 7] {
        let sites_of = |count: usize| (0..count).flat_map(unit).collect::<Vec<Site>>();
        let sites = sites_of(repeats);
        let slab = run(&sites, &bulk).unwrap();
        let shift = slab.summary.mean - bulk.summary.mean;
        close(&format!("T20 shift of the bulk constant, {repeats} repeats"), shift, PI * 16.0 / 216.0, 1e-12);
        println!("   difference between the ions {:.1e}", slab.summary.slab_error);
        assert!(repeats == 3 || has(&slab, Warning::SlabNotBulk) == (repeats == 2));
        // a larger cell of the same bulk, for which two repeats of the small one are not enough
        let long =
            crystal(&atoms, &[[6.0, 0.0, 0.0], [0.0, 6.0, 0.0], [0.0, 0.0, 12.0]], &sites_of(2), &with(1e-6), None);
        match run(&sites, &long.unwrap()) {
            Ok(same) => assert!(repeats > 2 && (same.summary.mean - slab.summary.mean).abs() < 1e-9),
            Err(fault) => assert_eq!((repeats, fault.error, fault.value), (2, Error::BulkCell, 12.0)),
        }
        if repeats == 7 {
            assert!((0..3).all(|i| difference(&slab, 9 + i, &bulk, i) < 1e-7));
        }
    }
}

/// Ions with a net charge or a dipole.
#[test]
fn charged_cells_are_refused() {
    let atoms = [ion(11.0, 10.0, 6.0).atom(0.0125, 14.0), ion(17.0, 18.0, 4.0).atom(0.0125, 16.0)];
    let one = crystal(&atoms, &fcc(10.0), &[site([0.0; 3], 2.0, 0)], &with(1e-5), None).unwrap_err();
    assert_eq!((one.error, one.value), (Error::ChargedCell, 1.0));
    let cell = [[7.0, 0.0, 0.0], [0.0, 7.0, 0.0]];
    let polar = |height: f64| [site([0.0; 3], 2.0, 0), site([3.5, 3.5, height], 2.5, 1)];
    let fault = crystal(&atoms, &cell, &polar(1.0), &planes(1e-5), None).unwrap_err();
    assert_eq!(fault.error, Error::Dipole);
    assert!((fault.value.abs() - 4.0 * PI / 49.0).abs() < 1e-12);
    let small = crystal(&atoms, &cell, &polar(0.1), &planes(1e-5), None).unwrap();
    assert!(has(&small, Warning::Dipole) && (small.summary.dipole.abs() - 0.4 * PI / 49.0).abs() < 1e-12);
}

/// T21: equal ions get half of the distance. The potential of an ion alone is not monotonic.
#[test]
fn t21_radii_of_ions() {
    let atoms = [ion(1.0, 2.0, 2.0).atom(0.0125, 20.0), ion(4.0, 2.0, 5.0).atom(0.0125, 20.0)];
    let sites = [site([0.0; 3], 0.0, 0), site([6.0, 0.0, 0.0], 0.0, 0), site([3.0, 5.0, 0.0], 0.0, 1)];
    let cell = [[12.0, 0.0, 0.0], [0.0, 10.0, 0.0], [0.0, 0.0, 9.0]];
    let result = crystal(&atoms, &cell, &sites, &with(1e-3), None).unwrap();
    close("T21 radius of the anion", result.spheres[0].radius, 3.0, 1e-9);
}

/// The same slab with another cell, origin, order, direction and supercell.
#[test]
fn symmetry_of_slabs() {
    let neutral = [m13().atom(0.0125, 30.0), e(8.0, 3.0).atom(0.0125, 25.0)];
    let ions = [ion(12.0, 10.0, 6.0).atom(0.0125, 14.0), ion(8.0, 10.0, 4.0).atom(0.0125, 14.0)];
    let cell = [[5.6, 0.0, 0.0], [0.7, 6.3, 0.0]];
    // two layers of both atoms and an atom of each kind above
    let places = [
        ([0.0, 0.0, 0.0], 0),
        ([2.9, 3.2, 0.2], 1),
        ([0.3, 0.2, -4.4], 1),
        ([3.1, 3.0, -4.2], 0),
        ([1.4, 1.6, 3.6], 1),
        ([4.4, 4.6, 3.9], 0),
    ];
    let sites: Vec<Site> = places.map(|(p, kind)| site(p, 0.0, kind)).to_vec();
    let combine =
        |m: [Vector; 3], p: Vector| -> Vector { std::array::from_fn(|k| (0..3).map(|i| p[i] * m[i][k]).sum::<f64>()) };
    let ((s, c), (t, d)) = (0.6_f64.sin_cos(), 2.3_f64.sin_cos());
    let turn = [[c, s, 0.0], [-s * d, c * d, t], [s * t, -c * t, d]];
    let move_by = |p: Vector, i: f64, j: f64| [p[0] + 5.6 * i + 0.7 * j, p[1] + 6.3 * j, p[2]];
    let turned: Vec<Site> = sites.iter().map(|x| site(combine(turn, x.position), 0.0, x.kind)).collect();
    let turned_cell = cell.map(|v| combine(turn, v));
    let moved: Vec<Site> = (0..6)
        .rev()
        .map(|i| {
            let [x, y, z] = move_by(sites[i].position, i as f64 - 2.0, 3.0 - i as f64);
            site([x + 0.4, y - 7.0, z + 55.0], 0.0, sites[i].kind)
        })
        .collect();
    let double: Vec<Site> = (0..12)
        .map(|i| {
            let x = sites[i % 6];
            site(move_by(x.position, (i / 6) as f64, 0.0), 0.0, x.kind)
        })
        .collect();
    let skew = [[5.6 * 4.0 + 0.7, 6.3, 0.0], [5.6 * 3.0 + 0.7, 6.3, 0.0]];
    let mirror: Vec<Site> =
        sites.iter().map(|x| site([x.position[0], x.position[1], -x.position[2]], 0.0, x.kind)).collect();
    for (name, atoms) in [("neutral atoms", &neutral), ("ions", &ions)] {
        // the ionic slab has a dipole of its own, so the atoms above are left out
        let count = if name == "ions" { 4 } else { 6 };
        let run = |cell: &[Vector], sites: &[Site]| crystal(atoms, cell, sites, &planes(1e-4), None);
        let sites = &sites[..count];
        let reference = match run(&cell, sites) {
            Ok(result) => result,
            Err(fault) => panic!("{name}: {fault}"),
        };
        println!("{name}: V_I {:.8}, warnings {}", reference.summary.mean, reference.summary.warnings);
        let filter = |all: &[Site]| -> (Vec<Site>, Vec<usize>) {
            let order: Vec<usize> = (0..all.len()).filter(|i| all.len() != 12 || i % 6 < count).collect();
            (order.iter().map(|i| all[*i]).collect(), order.iter().map(|i| i % 6).collect())
        };
        let all = [
            ("rotated", turned_cell, turned[..count].to_vec(), (0..count).collect::<Vec<_>>()),
            ("moved and reversed", cell, moved[6 - count..].to_vec(), (0..count).rev().collect()),
            ("skew cell", skew, sites.to_vec(), (0..count).collect()),
            ("mirror image", cell, mirror[..count].to_vec(), (0..count).collect()),
            ("two cells", [[11.2, 0.0, 0.0], cell[1]], filter(&double).0, filter(&double).1),
        ];
        for (change, cell, list, order) in all {
            let other = run(&cell, &list).unwrap();
            let worst =
                order.iter().enumerate().map(|(k, i)| difference(&other, k, &reference, *i)).fold(0.0, f64::max);
            let constant = (other.summary.mean - reference.summary.mean).abs();
            println!("   {change}: r V {worst:.1e}, V_I {constant:.1e}");
            assert!(worst < 1e-8 && constant < 1e-8, "{name}, {change}");
        }
    }
}

/// An atom far above the surface: the slab below is not changed, the constant neither.
#[test]
fn atom_far_above_the_surface() {
    let atoms = [m13().atom(0.0125, 30.0), e(8.0, 3.0).atom(0.0125, 25.0)];
    let a = 7.65;
    let bulk = crystal(&atoms, &fcc(a), &[site([0.0; 3], 0.0, 0)], &with(1e-5), None).unwrap();
    let radius = bulk.spheres[0].radius;
    let s = a / 2.0_f64.sqrt();
    let cell = [[s, 0.0, 0.0], [0.0, s, 0.0]];
    let mut sites: Vec<Site> = (0..5)
        .map(|k| {
            let x = if k % 2 == 1 { s / 2.0 } else { 0.0 };
            site([x, x, a / 2.0 * k as f64], radius, 0)
        })
        .collect();
    let clean = crystal(&atoms, &cell, &sites, &with(1e-5), Some(&bulk)).unwrap();
    for height in [5.0, 40.0, 1000.0] {
        sites.push(site([0.0, 0.0, 2.0 * a + height], 1.6, 1));
        let result = crystal(&atoms, &cell, &sites, &with(1e-5), Some(&bulk)).unwrap();
        assert_eq!(result.summary.constant, bulk.summary.constant);
        let change = (0..5).map(|i| difference(&result, i, &clean, i)).fold(0.0, f64::max);
        println!(
            "atom {height} above the surface: change of the slab {change:.1e}, step {:.6}",
            result.spheres[5].step
        );
        if height > 30.0 {
            assert!(change < 1e-9 && has(&result, Warning::EmptySpace));
            // The mean between the planes would contain the vacuum. This is too much space to
            // integrate, or there are two warnings.
            match crystal(&atoms, &cell, &sites, &planes(1.0), None) {
                Ok(result) => {
                    assert!(has(&result, Warning::EmptySpace) && has(&result, Warning::PlanesOfThickSlab))
                }
                Err(fault) => assert_eq!((height, fault.error), (1000.0, Error::TooManyNeighbours)),
            }
        }
        sites.pop();
    }
    // another atom, or another radius, does not belong to this bulk
    sites[2].radius = 2.5;
    let fault = crystal(&atoms, &cell, &sites, &with(1e-5), Some(&bulk)).unwrap_err();
    assert_eq!((fault.error, fault.which), (Error::Bulk, [2, -1]));
    assert_eq!(crystal(&atoms, &cell, &sites, &with(1e-5), None).unwrap_err().error, Error::Bulk);
}

/// Mistakes of the input (T15 and section 4 of the specification).
#[test]
fn t15_mistakes_are_found() {
    let (model, r) = (m13(), logarithmic(1e-6, 0.0125, 30.0));
    let table = |f: &dyn Fn(f64) -> f64| r.iter().map(|r| f(*r)).collect::<Vec<_>>();
    let new = |r: &[f64], density: &[f64]| Atom::new(r, density, 13.0, 13.0);
    let right = table(&|r| model.density(r));
    let angstrom: Vec<f64> = r.iter().map(|r| 0.529177210544 * r).collect();
    let fault = new(&angstrom, &right).unwrap_err();
    close("T15 radii in Angstrom", fault.value, 1.926401245217, 1e-6);
    assert_eq!(fault.error, Error::ElectronsAngstrom);
    let inverse = table(&|r| model.density(r) / 0.529177210544_f64.powi(3));
    assert_eq!(new(&r, &inverse).unwrap_err().error, Error::ElectronsAngstrom);
    let radial = table(&|r| 4.0 * PI * r * r * model.density(r));
    let fault = new(&r, &radial).unwrap_err();
    close("T15 table of 4 pi r^2 n", fault.value, 426.736309143954, 1e-3);
    assert_eq!(fault.error, Error::ElectronsRadial);
    let fault = new(&r, &table(&|r| r * r * model.density(r))).unwrap_err();
    close("T15 table of r^2 n", fault.value, 33.958596498526, 1e-4);
    assert_eq!(fault.error, Error::ElectronsRadial);
    assert_eq!(new(&r, &table(&|r| 1.02 * model.density(r))).unwrap_err().error, Error::Electrons);
    let mut negative = right.clone();
    negative[100] = -1.0;
    assert_eq!(new(&r, &negative).unwrap_err().error, Error::Density);
    let mut not_finite = right.clone();
    not_finite[3] = f64::NAN;
    assert_eq!(new(&r, &not_finite).unwrap_err().error, Error::NotFinite);
    let mut order = r.clone();
    order.swap(5, 6);
    assert_eq!(new(&order, &right).unwrap_err().error, Error::MeshNotIncreasing);
    assert_eq!(new(&r[1..], &right).unwrap_err().error, Error::Length);
    assert_eq!(new(&r[..400], &right[..400]).unwrap_err().error, Error::TableEnd);
    assert_eq!(Atom::new(&r, &right, f64::NAN, 13.0).unwrap_err().error, Error::Electrons);
    assert_eq!(Atom::new(&r, &vec![0.0; r.len()], 13.0, 13.0).unwrap_err().error, Error::Density);

    let atoms = [model.atom(0.0125, 30.0), empty()];
    let run = |cell: &[Vector], sites: &[Site]| crystal(&atoms, cell, sites, &with(1e-5), None);
    let origin = [site([0.0; 3], 0.0, 0)];
    let result = crystal(&atoms, &fcc(4.05), &origin, &with(1e-3), None).unwrap();
    close("T15 lattice in Angstrom", result.summary.coulomb, -3.279177424988, 1e-6);
    assert!(has(&result, Warning::DeepConstant));
    let dense = crystal(&atoms, &fcc(1.9), &origin, &with(1.0), None).unwrap();
    assert!(has(&dense, Warning::ShortDistance));
    let flat = [[1.0, 0.0, 0.0], [0.0, 1.0, 0.0], [1.0, 1.0, 0.0]];
    for (cell, sites, error) in [
        (&flat[..], &origin[..], Error::Cell),
        (&flat[..1], &origin[..], Error::Cell),
        (&[[f64::INFINITY; 3]; 3][..], &origin[..], Error::Cell),
        (&fcc(7.65)[..], &[], Error::Site),
        (&fcc(7.65)[..], &[site([0.0; 3], 0.0, 2)], Error::Site),
        (&fcc(7.65)[..], &[site([f64::NAN; 3], 0.0, 0)], Error::Site),
        (&fcc(7.65)[..], &[site([0.0; 3], -1.0, 0)], Error::SphereRadius),
        (&fcc(7.65)[..], &[site([0.0; 3], 0.0, 0), site([3.825, 0.0, 0.0], 0.0, 1)], Error::SphereRadius),
        (&fcc(7.65)[..], &[site([0.0; 3], 0.0, 0), site([3.825, 0.0, 0.0], 2.0, 0)], Error::Overlap),
        (&fcc(7.65)[..], &[site([0.0; 3], 2.8, 0)], Error::Overlap),
        (&fcc(1e-3)[..], &origin[..], Error::SamePlace),
    ] {
        let fault = run(cell, sites).unwrap_err();
        println!("{fault}");
        assert_eq!(fault.error, error);
    }
    // a sphere which contains the centre of another atom is refused in any case
    let options = CrystalOptions { allow_overlap: true, ..with(1e-3) };
    let inside = [site([0.0; 3], 3.9, 0), site([3.825, 0.0, 0.0], 0.5, 1)];
    assert_eq!(crystal(&atoms, &fcc(7.65), &inside, &options, None).unwrap_err().error, Error::Overlap);
    // an empty sphere with a radius is a normal site
    let result = run(&fcc(7.65), &[origin[0], site([3.825, 0.0, 0.0], 1.1, 1)]).unwrap();
    assert!(result.spheres[1].charge == 0.0 && result.curves(1).v[0].abs() < 1.0);
    for options in [
        CrystalOptions { exchange: f64::NAN, ..with(1e-5) },
        CrystalOptions { points: 6, ..with(1e-5) },
        CrystalOptions { first_radius: 0.0, ..with(1e-5) },
        CrystalOptions { max_error: 0.0, ..with(1e-5) },
        CrystalOptions { points: usize::MAX, ..with(1e-5) },
    ] {
        assert_eq!(crystal(&atoms, &fcc(7.65), &origin, &options, None).unwrap_err().error, Error::CrystalOptions);
    }
    // a Gaussian has no exponential tail, but the table must fall
    assert!(Atom::new(&r, &r.iter().map(|r| g(2.0, 0.5).density(*r)).collect::<Vec<_>>(), 2.0, 2.0).is_ok());
}

/// Too few or too many electrons: the density is scaled and there is a warning. An error in the
/// scale would give a charged crystal.
#[test]
fn number_of_electrons() {
    let (model, r) = (m13(), logarithmic(1e-6, 0.0125, 30.0));
    let run = |factor: f64, max_error| {
        let density: Vec<f64> = r.iter().map(|r| factor * model.density(*r)).collect();
        let atom = Atom::new(&r, &density, 13.0, 13.0)?;
        crystal(&[atom], &fcc(7.65), &[site([0.0; 3], 0.0, 0)], &with(max_error), None)
    };
    let right = run(1.0, 1e-2).unwrap();
    for factor in [0.9998, 1.0002] {
        let result = run(factor, 1e-2).unwrap();
        assert!(has(&result, Warning::Electrons) && !has(&right, Warning::Electrons));
        assert!((result.summary.mean - right.summary.mean).abs() < 1e-12 && difference(&result, 0, &right, 0) < 1e-12);
        // the estimate contains the electrons which were missing, so the normal limit refuses them
        assert_eq!(run(factor, 1e-5).unwrap_err().error, Error::TableAccuracy);
    }
}

/// Electrons which are missing at one place are added everywhere. The estimate contains this if
/// they are not missing near the nucleus.
#[test]
fn missing_electrons() {
    for (name, model, a) in [("M13", m13(), 7.65), ("M79", m79(), 7.7)] {
        let r = logarithmic(1e-6, 0.0125, 30.0);
        let clean: Vec<f64> = r.iter().map(|r| model.density(*r)).collect();
        let run = |density: &[f64]| {
            let atom = Atom::new(&r, density, model.charge, model.electrons).unwrap();
            crystal(&[atom], &fcc(a), &[site([0.0; 3], 0.0, 0)], &with(1.0), None).unwrap()
        };
        let right = run(&clean);
        for number in [5e-4, 1.5e-3] {
            for place in [0.5, 1.0, 3.0, 5.0] {
                let shape = |(r, n): (&f64, &f64)| n * (-4.0 * (r / place).ln().powi(2)).exp();
                let shape: Vec<f64> = r.iter().zip(&clean).map(shape).collect();
                let part = |i: usize| {
                    2.0 * PI * (r[i] - r[i - 1]) * (shape[i] * r[i].powi(2) + shape[i - 1] * r[i - 1].powi(2))
                };
                let all: f64 = (1..r.len()).map(part).sum();
                let density: Vec<f64> = clean.iter().zip(&shape).map(|(n, s)| n - s * number / all).collect();
                let x = run(&density);
                within_the_estimates(&format!("{name}, {number:e} missing at {place}"), &x, &right);
                // the potential of the missing electrons at 0.5 Bohr is at most twice their number
                assert!(x.summary.error < 2.0 * number + 1e-5);
                assert_eq!(has(&x, Warning::Electrons), number > 1e-3);
            }
        }
    }
}

/// Radii in Angstrom and electrons per cubic Angstrom give the right number of electrons.
#[test]
fn tables_completely_in_angstrom() {
    let angstrom = 0.529177210544_f64;
    let hydrogen = shells(1.0, &[(1.0, 1, 1.0)]);
    for (name, model) in [("H", &hydrogen), ("M13", &m13()), ("M79", &m79())] {
        for (scale, wrong) in [(1.0, false), (angstrom, true), (1.0 / angstrom, true)] {
            let r = logarithmic(1e-6, 0.0125, 25.0);
            let density: Vec<f64> = r.iter().map(|r| model.density(*r) / scale.powi(3)).collect();
            let r: Vec<f64> = r.iter().map(|r| r * scale).collect();
            let atom = Atom::new(&r, &density, model.charge, model.electrons).unwrap();
            let result = crystal(&[atom], &fcc(8.0), &[site([0.0; 3], 0.0, 0)], &with(1e-2), None).unwrap();
            assert_eq!(has(&result, Warning::AtomSize), wrong, "{name}, factor {scale}");
        }
    }
}

/// A bulk result which was made with another exchange, or with another radius for one of the
/// kinds of atoms, has another constant.
#[test]
fn bulk_must_have_the_same_exchange_and_radii() {
    let atoms = [m13(), shells(8.0, &[(2.0, 1, 7.66), (6.0, 2, 2.25)])].map(|model| model.atom(0.0125, 25.0));
    let run = |radius: f64, exchange, bulk: Option<&Crystal>| {
        let layers = if bulk.is_some() { 7 } else { 2 };
        let sites: Vec<Site> = (0..layers)
            .map(|i| {
                let x = 3.0 * (i % 2) as f64;
                site([x, x, 3.0 * i as f64], [2.6, radius][i % 2], (i % 2) as u32)
            })
            .collect();
        let cell = &[[6.0, 0.0, 0.0], [0.0, 6.0, 0.0], [0.0, 0.0, 6.0]][..if bulk.is_some() { 2 } else { 3 }];
        crystal(&atoms, cell, &sites, &CrystalOptions { exchange, ..with(1e-5) }, bulk)
    };
    let bulk = run(1.8, 0.7, None).unwrap();
    assert!(run(1.8, 0.7, Some(&bulk)).unwrap().summary.slab_error < 1e-3);
    assert_eq!(run(1.8, 0.8, Some(&bulk)).unwrap_err().error, Error::Bulk);
    assert_eq!(run(2.0, 0.7, Some(&bulk)).unwrap_err().error, Error::Bulk);
    // one kind of the bulk is missing in the slab, or in its list of atoms
    let cell = [[6.0, 0.0, 0.0], [0.0, 6.0, 0.0]];
    let options = CrystalOptions { exchange: 0.7, ..with(1e-5) };
    for atoms in [&atoms[..], &atoms[..1]] {
        let layer = crystal(atoms, &cell, &[site([0.0; 3], 2.6, 0)], &options, Some(&bulk));
        assert_eq!(layer.unwrap_err().error, Error::Bulk);
    }
}

/// A slab in a crystal cell with a vacuum has a wrong constant. The warning must come, but not for
/// an open crystal.
#[test]
fn hidden_vacuum() {
    let atoms =
        [m13().atom(0.0125, 30.0), shells(14.0, &[(2.0, 1, 13.6), (8.0, 2, 4.9), (4.0, 3, 1.5)]).atom(0.0125, 25.0)];
    let s = 7.65 / 2.0_f64.sqrt();
    let sites: Vec<Site> =
        (0..6).map(|k| site([0.5 * s * (k % 2) as f64, 0.5 * s * (k % 2) as f64, 3.825 * k as f64], 2.7, 0)).collect();
    for (vacuum, warning) in [(0.0, false), (8.0, true), (12.0, true)] {
        let cell = [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, 22.95 + vacuum]];
        let result = crystal(&atoms, &cell, &sites, &with(1e-5), None).unwrap();
        println!("vacuum of {vacuum} Bohr: V_I {:.4}", result.summary.constant);
        assert_eq!(has(&result, Warning::EmptySpace), warning);
    }
    let diamond = [site([0.0; 3], 0.0, 1), site([2.565; 3], 0.0, 1)];
    let result = crystal(&atoms, &fcc(10.26), &diamond, &with(1e-5), None).unwrap();
    assert_eq!(result.summary.warnings, 0);
}

/// Atoms on aluminium, distances and layers as in the second review.
fn on_aluminium(layers: usize, above: &[Site], radius: f64) -> Crystal {
    turned_aluminium(layers, above, radius, [0, 1])
}

/// With the two vectors of the slab in this order.
fn turned_aluminium(layers: usize, above: &[Site], radius: f64, order: [usize; 2]) -> Crystal {
    let atoms = [
        shells(13.0, &[(2.0, 1, 12.7), (8.0, 2, 4.425), (3.0, 3, 1.1667)]).atom(0.025, 30.0),
        shells(12.0, &[(2.0, 1, 11.7), (8.0, 2, 3.925)]).atom(0.025, 20.0),
        shells(8.0, &[(2.0, 1, 7.7), (8.0, 2, 1.925)]).atom(0.025, 25.0),
        shells(8.0, &[(2.0, 1, 7.7), (6.0, 2, 2.275)]).atom(0.025, 25.0),
    ];
    let bulk = crystal(&atoms, &fcc(7.65), &[site([0.0; 3], radius, 0)], &with(1e-4), None).unwrap();
    close("bulk aluminium", bulk.summary.mean, -0.546551, 1e-6);
    let shift = |i: usize| 2.7047 * (i % 2) as f64;
    let mut sites: Vec<Site> = (0..layers).map(|i| site([shift(i), shift(i), -3.825 * i as f64], radius, 0)).collect();
    sites.extend_from_slice(above);
    let cell = order.map(|i| [[5.4094, 0.0, 0.0], [0.0, 5.4094, 0.0]][i]);
    crystal(&atoms, &cell, &sites, &with(1e-4), Some(&bulk)).unwrap()
}

/// Neutral atoms and neutral planes of ions on a metal do not move its zero, however far they are
/// (second review, 1.16 eV wrong without a warning).
#[test]
fn ions_on_a_neutral_substrate() {
    let r = 2.704683;
    let pair = |z| [site([0.0, 0.0, z], 1.2, 1), site([2.7047, 2.7047, z], 1.6, 2)];
    let oxygen = [site([0.0, 0.0, 14.0], 1.6, 3)];
    for (name, layers, above) in [
        ("3 layers, ions at 6", 3, &pair(6.0)[..]),
        ("4 layers, ions at 6", 4, &pair(6.0)[..]),
        ("5 layers, ions at 14", 5, &pair(14.0)[..]),
        ("5 layers, neutral atom at 14", 5, &oxygen[..]),
        ("5 layers", 5, &[]),
    ] {
        let slab = on_aluminium(layers, above, r);
        println!("   {name}: slab error {:.1e}, gap {:.2}", slab.summary.slab_error, slab.summary.gap);
        close(name, slab.summary.mean, -0.546551, 1e-6);
        // the atom in the middle of 3 layers misses more neighbours than 1e-3 Hartree
        assert_eq!([has(&slab, Warning::SlabNotBulk), has(&slab, Warning::ThinSlab)], [layers == 3; 2]);
    }
    // Two planes of charge above and below have a dipole each. The potential of the metal then
    // differs from the vacuum by 4 pi Q d/area.
    let ion = |x: f64, z: f64, r, kind| site([x, x, z], r, kind);
    let both = [ion(0.0, 5.0, 1.2, 1), ion(2.7047, 6.0, 1.6, 2), ion(0.0, -12.65, 1.2, 1), ion(2.7047, -13.65, 1.6, 2)];
    let slab = on_aluminium(3, &both, r);
    close("dipoles on both sides", slab.summary.mean + 0.546551, -4.0 * PI * 2.0 / 5.4094_f64.powi(2), 1e-6);
    println!("   slab error {:.1e}", slab.summary.slab_error);
    assert!(slab.summary.slab_error < 2e-3);
    close("no dipole", slab.summary.dipole, 0.0, 1e-12);
    // One plane of charges like a capacitor: magnesium (+2) at 5 and oxygen (-2) above it at 5.05. An
    // electron above the slab is nearer to the negative side, so its potential energy is higher by
    // 4 pi Q d/area (second look, finding 6).
    for (sign, vectors) in [(1.0, [0, 1]), (-1.0, [1, 0])] {
        let one = [ion(0.0, 5.0, 1.2, 1), ion(2.7047, 5.05, 1.6, 2)];
        let slab = turned_aluminium(5, &one, r, vectors);
        close("dipole", slab.summary.dipole, sign * 4.0 * PI * 2.0 * 0.05 / 5.4094_f64.powi(2), 1e-9);
        assert!(has(&slab, Warning::Dipole));
        // the zero is in the middle between both sides
        close("shift", slab.summary.mean + 0.546551, -sign * 0.5 * slab.summary.dipole, 1e-6);
    }
}

/// Slabs of ions cut from the primitive cell of the bulk in other directions. The atoms deep inside
/// have the potential of the bulk plus the shift, which comes from another formula (two- against
/// three-dimensional sums).
#[test]
fn ions_in_all_orientations() {
    let fluorite = [ion(20.0, 18.0, 5.0).atom(0.0125, 14.0), ion(9.0, 10.0, 5.0).atom(0.0125, 14.0)];
    let salt = [ion(12.0, 10.0, 6.0).atom(0.0125, 14.0), ion(8.0, 10.0, 5.0).atom(0.0125, 14.0)];
    let h = 5.0;
    let cell = fcc(2.0 * h);
    let cube = [[0.0; 3], [0.0, h, h], [h, 0.0, h], [h, h, 0.0]];
    // atoms of the cell with the places in it, and vectors with the plane to cut
    let calcium = vec![(vec![[0.0; 3]], 2.1, 0), (vec![[h / 2.0; 3], [-h / 2.0; 3]], 2.0, 1)];
    let magnesium = vec![(vec![[0.0; 3]], 2.0, 0), (vec![[h; 3]], 2.6, 1)];
    let (one, two) = ([h, -h, 0.0], [0.0, h, -h]);
    // F-Ca-F with F at +-h/(2 sqrt 3): 2 pi/volume times the sum of Q z^2
    let fluoride = -PI / (6.0 * h);
    let double = [2.0 * h, -h, -h];
    for (name, atoms, basis, vectors, normal, from, to, expected) in [
        ("CaF2 (111)", &fluorite, &calcium, [one, two], [1.0; 3], -2.0 * h - 3.0, 6.0 * h + 3.0, fluoride),
        ("CaF2 (111), exchanged", &fluorite, &calcium, [two, one], [1.0; 3], -2.0 * h - 3.0, 6.0 * h + 3.0, fluoride),
        (
            "CaF2 (111), larger cell",
            &fluorite,
            &calcium,
            [double, two],
            [1.0; 3],
            -2.0 * h - 3.0,
            6.0 * h + 3.0,
            fluoride,
        ),
        ("CaF2 (110)", &fluorite, &calcium, [one, [0.0, 0.0, 2.0 * h]], [1.0, 1.0, 0.0], -4.1 * h, 4.1 * h, 0.0),
        ("MgO (100)", &salt, &magnesium, [[0.0, h, h], [0.0, h, -h]], [1.0, 0.0, 0.0], -3.1 * h, 3.1 * h, 0.0),
        ("MgO (110)", &salt, &magnesium, [one, [0.0, 0.0, 2.0 * h]], [1.0, 1.0, 0.0], -5.1 * h, 5.1 * h, 0.0),
    ] {
        let places: Vec<Site> = basis.iter().flat_map(|(at, r, kind)| at.iter().map(|p| site(*p, *r, *kind))).collect();
        let bulk = crystal(atoms, &cell, &places, &with(1e-5), None).unwrap();
        // all atoms between two planes, each only once for the vectors of the slab
        let lattice = |v: [f64; 3]| {
            let [a, b] = vectors;
            let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
            let (aa, ab, bb) = (dot(a, a), dot(a, b), dot(b, b));
            let det = aa * bb - ab * ab;
            [(bb * dot(v, a) - ab * dot(v, b)) / det, (aa * dot(v, b) - ab * dot(v, a)) / det]
        };
        let mut sites: Vec<Site> = vec![];
        for n in 0..17_i32.pow(3) {
            let k = [n % 17 - 8, n / 17 % 17 - 8, n / 289 - 8].map(f64::from);
            for (place, corner) in places.iter().flat_map(|p| cube.iter().map(move |c| (p, c))) {
                let x = [0, 1, 2].map(|i| place.position[i] + corner[i] + 2.0 * h * k[i]);
                let height: f64 = (0..3).map(|i| x[i] * normal[i]).sum();
                let inside = lattice(x).iter().all(|part| (-1e-6..1.0 - 1e-6).contains(part));
                if height > from && height < to && inside {
                    sites.push(site(x, place.radius, place.kind));
                }
            }
        }
        // the usual cube with four times as many atoms, in which the vectors of the slab are not all
        // lattice vectors
        let corners = |p: &Site| {
            let p = *p;
            cube.map(|c| Site { position: [0, 1, 2].map(|k| p.position[k] + c[k]), ..p })
        };
        let mut cells: Vec<Site> = places.iter().flat_map(corners).collect();
        let whole = crystal(atoms, &sc(2.0 * h), &cells, &with(1e-5), None).unwrap();
        close("cube", whole.summary.mean, bulk.summary.mean, 1e-9);
        let slab = crystal(atoms, &vectors, &sites, &with(1e-5), Some(&whole)).unwrap();
        close(name, slab.summary.mean - whole.summary.mean, expected, 1e-9);
        // if one of its atoms is at another place, the crystal is not the same
        cells[1].position[0] += 0.1;
        let other = crystal(atoms, &sc(2.0 * h), &cells, &with(1e-4), None).unwrap();
        let fault = crystal(atoms, &vectors, &sites, &with(1e-4), Some(&other)).unwrap_err();
        assert!(fault.error == Error::BulkCell && fault.value > 0.0);

        let slab = crystal(atoms, &vectors, &sites, &with(1e-5), Some(&bulk)).unwrap();
        let shift = slab.summary.mean - bulk.summary.mean;
        println!("{name}: {} atoms, shift {shift:.6}, slab error {:.1e}", sites.len(), slab.summary.slab_error);
        assert!(slab.summary.slab_error < 1e-3 && !has(&slab, Warning::SlabNotBulk));
        close(name, shift, expected, 1e-9);
        // the places of the slab with three digits in Angstrom
        let round = |x: f64| ((x + 1.234) * 0.529177210544 * 1e3).round() / 1e3 / 0.529177210544;
        sites.iter_mut().for_each(|s| s.position = s.position.map(round));
        let slab = crystal(atoms, &vectors, &sites, &with(1e-5), Some(&bulk)).unwrap();
        close("   three digits", slab.summary.mean - bulk.summary.mean, expected, 5e-4);
    }
    // the bulk turned by 45 degrees does not fit to the slab
    let turned = [[5.0 * 2.0_f64.sqrt(), 0.0, 0.0], [0.0, 5.0 * 2.0_f64.sqrt(), 0.0]];
    let places = [site([0.0; 3], 2.0, 0), site([h; 3], 2.6, 1)];
    let bulk = crystal(&salt, &cell, &places, &with(1e-5), None).unwrap();
    let k = h / 2.0_f64.sqrt();
    let layer = [site([0.0; 3], 2.0, 0), site([k, k, 0.0], 2.6, 1)];
    let fault = crystal(&salt, &turned, &layer, &with(1e-5), Some(&bulk)).unwrap_err();
    assert_eq!((fault.error, fault.value), (Error::BulkCell, 0.0));
}

/// Finding 2: each plane is neutral, so the vacuum of the slab is the zero of the bulk. The missing
/// neutral neighbours at the surface are an error of the thin slab and not a shift.
#[test]
fn neutral_planes_of_ions_have_no_shift() {
    let atoms = [ion(3.0, 2.0, 5.0).atom(0.0125, 23.0), ion(1.0, 2.0, 1.0).atom(0.0125, 46.0)];
    let cell = [[3.0, 3.0, 0.0], [3.0, -3.0, 0.0], [0.0, 0.0, 3.0]];
    let layer = |k: i32| [site([0.0, 0.0, 3.0 * k as f64], 1.5, 0), site([3.0, 0.0, 3.0 * k as f64], 1.5, 1)];
    let bulk = crystal(&atoms, &cell, &layer(0), &with(1e-5), None).unwrap();
    close("neutral planes, bulk", bulk.summary.mean, -1.089037535, 1e-6);
    for (repeats, error) in [(3, 2.6e-2), (5, 1.3e-2), (11, 3.4e-6)] {
        for back in [false, true] {
            let mut sites: Vec<Site> = (0..repeats).flat_map(|k| layer(k - repeats / 2)).collect();
            if back {
                sites.reverse();
            }
            let slab = crystal(&atoms, &cell[..2], &sites, &with(1e-5), Some(&bulk)).unwrap();
            close(&format!("neutral planes, {repeats} repeats"), slab.summary.mean, bulk.summary.mean, 1e-12);
            println!("   slab error {:.1e}", slab.summary.slab_error);
            // from the second layer below the surface, the deepest one alone gives 1.5e-3 for 5 repeats
            assert!((slab.summary.slab_error / error - 1.0).abs() < 0.1);
            assert_eq!(has(&slab, Warning::SlabNotBulk), repeats < 11);
        }
    }
}

/// Magnesium oxide with the layers at 4 i in the order of the second look: square of 2 t, t = 8^(1/2).
fn oxide_atoms() -> [Atom; 4] {
    [
        shells(12.0, &[(2.0, 1, 11.7), (8.0, 2, 3.925)]).atom(0.025, 25.0),
        shells(8.0, &[(2.0, 1, 7.7), (8.0, 2, 1.925)]).atom(0.025, 25.0),
        shells(3.0, &[(2.0, 1, 2.7)]).atom(0.025, 25.0),
        shells(9.0, &[(2.0, 1, 8.7), (8.0, 2, 2.55)]).atom(0.025, 25.0),
    ]
}

/// One layer of it, with the oxygen moved by `up`.
fn oxide_layer(i: i32, up: f64) -> [Site; 2] {
    let (t, z) = (8.0_f64.sqrt(), 4.0 * i as f64);
    let (a, b) = if i % 2 == 0 { (0.0, t) } else { (t, 0.0) };
    [site([a, a, z], 1.6, 0), site([b, b, z + up], 1.9, 1)]
}

/// The bulk of `count` layers. One is enough, with a third vector which is not along the normal.
fn oxide_bulk(atoms: &[Atom], count: i32) -> Crystal {
    let t = 8.0_f64.sqrt();
    let side = if count % 2 == 0 { 0.0 } else { t };
    let cell = [[2.0 * t, 0.0, 0.0], [0.0, 2.0 * t, 0.0], [side, side, 4.0 * count as f64]];
    let sites: Vec<Site> = (0..count).flat_map(|i| oxide_layer(i, 0.0)).collect();
    crystal(atoms, &cell, &sites, &with(1e-4), None).unwrap()
}

/// A slab of ions must contain a complete, undisturbed repeat of the cell of the bulk. Its atoms, and
/// not the outer ones, give the zero (second look, findings 1 and 2: up to 1.3 eV wrong without a
/// warning).
#[test]
fn slabs_of_ions_contain_the_bulk() {
    let atoms = oxide_atoms();
    let t = 8.0_f64.sqrt();
    let square = [[2.0 * t, 0.0, 0.0], [0.0, 2.0 * t, 0.0]];
    let [one, two, seven] = [1, 2, 7].map(|count| oxide_bulk(&atoms, count));
    assert!((one.summary.mean - seven.summary.mean).abs() < 1e-9);
    let slab = |sites: &[Site], bulk| crystal(&atoms, &square, sites, &with(1e-4), Some(bulk));
    // The oxygen of both surfaces is farther outside by d: two layers of dipoles
    let outside = |i: i32, d: f64| if i.abs() == 4 { d * i.signum() as f64 } else { 0.0 };
    let relaxed = |d: f64| (-4..=4).flat_map(|i| oxide_layer(i, outside(i, d))).collect::<Vec<Site>>();
    for d in [0.0, 0.008, 0.021, 0.5] {
        for (name, bulk, accepted) in
            [("one layer", &one, true), ("two layers", &two, true), ("seven", &seven, d < 0.01)]
        {
            match slab(&relaxed(d), bulk) {
                Ok(slab) => {
                    assert!(accepted);
                    let shift = slab.summary.mean - bulk.summary.mean;
                    close(&format!("oxygen {d} outside, bulk of {name}"), shift, -PI * d / 4.0, 1e-12);
                    assert_eq!(slab.summary.warnings, 0);
                }
                Err(fault) => {
                    println!("oxygen {d} outside, bulk of {name}: {fault}");
                    assert!(!accepted && fault.error == Error::BulkCell && (fault.value - 28.0).abs() < 1e-9);
                }
            }
        }
    }
    // seven layers are one repeat of seven without the next plane
    let sites: Vec<Site> = (-3..=3).flat_map(|i| oxide_layer(i, 0.0)).collect();
    assert_eq!(slab(&sites, &seven).unwrap_err().error, Error::BulkCell);
    // Planes of lithium and fluorine far above and below five layers
    let far = |side: f64| [site([t, t, 13.8 * side], 1.2, 2), site([0.0, 0.0, 14.8 * side], 1.6, 3)];
    let film: Vec<Site> = (-2..=2).flat_map(|i| oxide_layer(i, 0.0)).chain(far(1.0)).chain(far(-1.0)).collect();
    let result = slab(&film, &one).unwrap();
    close("lithium fluoride far away", result.summary.mean - one.summary.mean, -PI / 8.0, 1e-12);
    assert_eq!(slab(&film, &seven).unwrap_err().error, Error::BulkCell);
    // The repeat which is nearest to the middle counts, not the first one in the list
    let film: Vec<Site> = [-6, 6].into_iter().flat_map(|i| oxide_layer(i, 0.0)).chain(film).collect();
    close("another layer outside", slab(&film, &one).unwrap().summary.mean - one.summary.mean, -PI / 8.0, 1e-12);
    // The oxygen of both layers in the middle is nearer to the middle, only the outer layers are like the
    // bulk. The middle must be like it.
    let film = [0.0, 0.0, -0.5, 0.5, 0.0, 0.0].into_iter().zip(-2..);
    let film: Vec<Site> = film.flat_map(|(d, i)| oxide_layer(i, -d)).collect();
    assert_eq!(slab(&film, &one).unwrap_err().error, Error::BulkCell);
    // Finding 2 of the third look, for ions: the oxygen of two bulks has another radius in each second
    // layer, and the one of the slab only in one layer which is not in the middle
    let other = |i: i32| oxide_layer(i, 0.0).map(|s| if s.kind == 1 { Site { radius: 1.8, ..s } } else { s });
    let cell = [square[0], square[1], [0.0, 0.0, 8.0]];
    let both: Vec<Site> = oxide_layer(0, 0.0).into_iter().chain(other(1)).collect();
    let both = crystal(&atoms, &cell, &both, &with(1e-4), None).unwrap();
    let film = |special: &[i32]| -> Vec<Site> {
        (-4..=4).flat_map(|i| if special.contains(&i) { other(i) } else { oxide_layer(i, 0.0) }).collect()
    };
    assert_eq!(slab(&film(&[-1, 1]), &both).unwrap().summary.warnings, 0);
    assert_eq!(slab(&film(&[3]), &both).unwrap_err().error, Error::BulkCell);

    // No repeat: an atom is missing in each layer of a larger cell, another atom is in between, or the
    // slab is made of other layers
    let large = [[4.0 * t, 0.0, 0.0], [0.0, 2.0 * t, 0.0]];
    let double = |s: Site| [s, Site { position: [s.position[0] + 2.0 * t, s.position[1], s.position[2]], ..s }];
    let layers = |range: std::ops::RangeInclusive<i32>| range.flat_map(|i| oxide_layer(i, 0.0)).flat_map(double);
    let whole: Vec<Site> = layers(-2..=2).collect();
    let run = |sites: &[Site]| crystal(&atoms, &large, sites, &with(1e-4), Some(&one));
    close("larger surface cell", run(&whole).unwrap().summary.mean - one.summary.mean, 0.0, 1e-12);
    // one atom of each layer is at another place in the plane
    let moved = |(i, s): (usize, &Site)| {
        let [x, y, z] = s.position;
        Site { position: [if i % 4 == 1 { x + 0.3 } else { x }, y, z], ..*s }
    };
    let moved: Vec<Site> = whole.iter().enumerate().map(moved).collect();
    assert_eq!(run(&moved).unwrap_err().error, Error::BulkCell);
    // both ions of a pair are missing in each layer
    let holes: Vec<Site> =
        whole.iter().enumerate().filter(|(i, _)| i % 4 != 1 && i % 4 != 3).map(|(_, s)| *s).collect();
    assert_eq!(run(&holes).unwrap_err().error, Error::BulkCell);
    let foreign = Atom::new(&logarithmic(1e-3, 0.1, 5.0), &vec![0.0; 87], 0.0, 0.0).unwrap();
    let atoms: Vec<Atom> = atoms.iter().cloned().chain([foreign]).collect();
    let mut sites: Vec<Site> = (-2..=2).flat_map(|i| oxide_layer(i, 0.0)).collect();
    sites.extend((-2..=2).map(|i| site([t, 0.0, 4.0 * i as f64], 0.5, 4)));
    let fault = crystal(&atoms, &square, &sites, &with(1e-4), Some(&one)).unwrap_err();
    assert_eq!((fault.error, fault.value), (Error::BulkCell, 4.0));
}

/// Finding 2 of the second look: a cell with three planes of ions and two more atoms, and the middle of
/// its atoms is not the middle of the repeat.
#[test]
fn one_repeat_with_other_atoms() {
    let atoms = [
        shells(3.0, &[(2.0, 1, 2.7)]).atom(0.0125, 25.0),
        shells(8.0, &[(2.0, 1, 7.7), (8.0, 2, 1.925)]).atom(0.0125, 25.0),
        e(1.0, 2.0).atom(0.0125, 25.0),
    ];
    let cell = [[8.0, 0.0, 0.0], [0.0, 8.0, 0.0], [0.0, 0.0, 9.0]];
    let unit = |k: i32| {
        let z = 9.0 * k as f64;
        [([0.0, 0.0, z], 0), ([4.0, 4.0, z + 3.0], 1), ([0.0, 0.0, z + 6.0], 0), ([4.0, 0.0, z], 2), ([0.0, 4.0, z], 2)]
            .map(|(p, kind)| site(p, 1.4, kind))
    };
    let bulk = crystal(&atoms, &cell, &unit(0), &with(1e-4), None).unwrap();
    let slab = |repeats| {
        let sites: Vec<Site> = (0..repeats).flat_map(unit).collect();
        crystal(&atoms, &cell[..2], &sites, &with(1e-4), Some(&bulk))
    };
    for repeats in [2, 3] {
        close(&format!("{repeats} repeats"), slab(repeats).unwrap().summary.mean - bulk.summary.mean, PI / 16.0, 1e-12);
    }
    assert_eq!(slab(1).unwrap_err().error, Error::BulkCell);
}

/// Third look, finding 1: a repeat of one layer says nothing about the third vector. The next plane above
/// or below it must fit too.
#[test]
fn the_plane_after_the_repeat_must_fit() {
    let atoms = oxide_atoms();
    let layer = |i: i32| {
        let [x, z] = [1.25 * i as f64, 4.0 * i as f64];
        [site([x, x, z], 1.2, 2), site([x + 2.5, x + 2.5, z], 1.6, 3)]
    };
    let bulk = |count: i32, last: f64| {
        let [x, z] = [1.25 * count as f64, 4.0 * (count - 1) as f64 + last];
        let sites: Vec<Site> = (0..count).flat_map(layer).collect();
        crystal(&atoms, &[sc(5.0)[0], sc(5.0)[1], [x, x, z]], &sites, &with(1e-4), None).unwrap()
    };
    let slab = |layers: &[i32], bulk: &Crystal| {
        let sites: Vec<Site> = layers.iter().flat_map(|i| layer(*i)).collect();
        crystal(&atoms, &sc(5.0)[..2], &sites, &with(1e-4), Some(bulk))
    };
    for count in [1, 2] {
        let (right, wrong) = (bulk(count, 4.0), bulk(count, 5.5));
        close("lithium fluoride", right.summary.mean, -0.227318, 1e-6);
        // the last one has only one more plane on one side
        for layers in [&[-3, -2, -1, 0, 1, 2, 3][..], &[0, 1, 2], &[-7, 0, 1, 2], &[0, 1, 2, 9]] {
            close("   slab", slab(layers, &right).unwrap().summary.mean, right.summary.mean, 1e-12);
            let fault = slab(layers, &wrong).unwrap_err();
            assert_eq!((fault.error, fault.value), (Error::BulkCell, 4.0 * count as f64 + 1.5));
        }
        let repeat: Vec<i32> = (0..count).collect();
        assert_eq!(slab(&repeat, &right).unwrap_err().error, Error::BulkCell);
        // each second plane is missing
        assert_eq!(slab(&[0, 2, 4], &right).unwrap_err().error, Error::BulkCell);
    }
}

/// Third look, finding 3: the order of the atoms has no influence, also if each of them is a little away
/// from its place in the bulk.
#[test]
fn order_of_displaced_ions() {
    let atoms = oxide_atoms();
    let t = 8.0_f64.sqrt();
    let square = [[2.0 * t, 0.0, 0.0], [0.0, 2.0 * t, 0.0]];
    let options = CrystalOptions { points: 9, ..with(1e-3) };
    // Without a common shift the first two atoms are 0.016 Bohr nearer than in the bulk
    let shifts =
        [[0.008, 0.0, 0.0], [-0.008, 0.0, 0.0], [0.0, 0.004, 0.0], [-0.008, 0.0, 0.0], [0.0; 3], [0.0, 0.0, 0.009]];
    let sites: Vec<Site> = (0..3)
        .flat_map(|i| oxide_layer(i, 0.0))
        .zip(shifts)
        .map(|(s, d)| Site { position: [0, 1, 2].map(|k| s.position[k] + d[k]), ..s })
        .collect();
    let mut results = vec![];
    for turned in [false, true] {
        let mut cell = oxide_layer(0, 0.0).to_vec();
        if turned {
            cell.reverse();
        }
        let vectors = [square[0], square[1], [t, t, 4.0]];
        let bulk = crystal(&atoms, &vectors, &cell, &with(1e-3), None).unwrap();
        // the magnesium is 0.013 Bohr away from the common places, in both directions
        let mut far: Vec<Site> = (0..3).flat_map(|i| oxide_layer(i, 0.0)).collect();
        (0..3).for_each(|i| far[2 * i].position[0] += [-0.013, 0.013, -0.013][i]);
        let fault = crystal(&atoms, &square, &far, &options, Some(&bulk)).unwrap_err();
        assert_eq!(fault.error, Error::BulkCell);
        for mut number in 0..720 {
            let mut left = sites.clone();
            let mut order = vec![];
            while !left.is_empty() {
                order.push(left.remove(number % left.len()));
                number /= left.len() + 1;
            }
            let slab = crystal(&atoms, &square, &order, &options, Some(&bulk)).unwrap();
            results.push(slab.summary.mean - bulk.summary.mean);
        }
    }
    let [low, high] = [f64::min, f64::max].map(|f| results.iter().copied().fold(results[0], f));
    close("1440 orders of six ions", high, low, 1e-12);
    // the mean of the interior: the oxygen at the top is 0.009 Bohr farther outside
    close("   shift", low, -PI / 8.0 * 0.009, 1e-12);

    // planes of charges, so that the heights in the undisturbed bulk count. The distances are a
    // little too large, so not every repeat is found from each atom
    let atoms = [ion(3.0, 2.0, 6.0).atom(0.0125, 14.0), ion(8.0, 10.0, 6.0).atom(0.0125, 14.0)];
    let unit = |k: i32| {
        [(-2.0, 0.7, 0), (0.0, 1.2, 1), (2.0, 0.7, 0)].map(|(z, r, kind)| site([0.0, 0.0, z + 6.0 * k as f64], r, kind))
    };
    let bulk = crystal(&atoms, &sc(6.0), &unit(0), &with(1e-3), None).unwrap();
    let mut sites: Vec<Site> = (0..3).flat_map(unit).collect();
    // One ion near the middle is 0.008 Bohr higher, all others are at their places
    sites[5].position[2] += 0.008;
    let slab = crystal(&atoms, &sc(6.0)[..2], &sites, &options, Some(&bulk)).unwrap();
    close("one ion higher", slab.summary.mean - bulk.summary.mean, PI * (16.0 / 216.0 + 0.008 / 18.0), 1e-12);
    sites[5].position[2] -= 0.008;
    sites.iter_mut().enumerate().for_each(|(i, s)| s.position[2] += 0.0045 * i as f64);
    let mut results = vec![];
    for step in [1, 2, 4, 5, 7, 8] {
        for start in 0..9 {
            let order: Vec<Site> = (0..9).map(|i| sites[(start + step * i) % 9]).collect();
            let slab = crystal(&atoms, &sc(6.0)[..2], &order, &options, Some(&bulk)).unwrap();
            results.push(slab.summary.mean - bulk.summary.mean);
        }
    }
    let [low, high] = [f64::min, f64::max].map(|f| results.iter().copied().fold(results[0], f));
    println!("shift {low:.6}, without displacements {:.6}", PI * 16.0 / 216.0);
    close("54 orders of nine ions", high, low, 1e-12);
}

/// Third look, finding 2: each radius of the bulk must be in the layers which are compared.
#[test]
fn radii_of_the_bulk_are_in_the_middle_of_the_slab() {
    let atoms = [shells(13.0, &[(2.0, 1, 12.7), (8.0, 2, 4.425), (3.0, 3, 1.1667)]).atom(0.025, 30.0)];
    let r = 7.65 / 8.0_f64.sqrt();
    let place = |i: i32, radius| site([r * (i % 2) as f64, r * (i % 2) as f64, 3.825 * i as f64], radius, 0);
    let layers = |radii: &[f64]| -> Vec<Site> { radii.iter().enumerate().map(|(i, r)| place(i as i32, *r)).collect() };
    let vectors = |last| [[2.0 * r, 0.0, 0.0], [0.0, 2.0 * r, 0.0], last];
    let bulk = |radii: &[f64]| {
        let side = r * (radii.len() % 2) as f64;
        let cell = vectors([side, side, 3.825 * radii.len() as f64]);
        crystal(&atoms, &cell, &layers(radii), &with(1e-4), None).unwrap()
    };
    let slab = |radii: &[f64], bulk: &Crystal| {
        crystal(&atoms, &vectors([0.0; 3])[..2], &layers(radii), &with(1e-4), Some(bulk))
    };
    let (mixed, same) = (bulk(&[r, 1.5]), bulk(&[r]));
    for other in [6, 7] {
        let mut radii = [r; 9];
        radii[other] = 1.5;
        assert_eq!(slab(&radii, &mixed).unwrap_err().error, Error::Bulk);
        assert_eq!(slab(&radii, &same).unwrap().summary.warnings, 0);
    }
    // two layers are only surface
    assert_eq!(slab(&[r, r], &same).unwrap_err().error, Error::Bulk);
    // More different layers than the ones which are compared, but a complete repeat of them
    let five = [r, 2.6, 2.5, 2.4, 2.3];
    let radii: Vec<f64> = five.into_iter().cycle().take(9).collect();
    let bulk = bulk(&five);
    let result = slab(&radii, &bulk).unwrap();
    close("five radii", result.summary.mean, bulk.summary.mean, 1e-12);
    assert_eq!(result.summary.warnings, 0);
    let mut wrong = radii.clone();
    wrong[7] = r;
    assert_eq!(slab(&wrong[3..], &bulk).unwrap_err().error, Error::Bulk);
}

/// Finding 3 of the second look: a bulk with other radii or another lattice constant, which passed
/// because the surface or the Coulomb part alone agreed with it.
#[test]
fn wrong_bulk_without_ions() {
    let atoms = [shells(13.0, &[(2.0, 1, 12.7), (8.0, 2, 4.425), (3.0, 3, 1.1667)]).atom(0.025, 30.0)];
    let r = 7.65 / 8.0_f64.sqrt();
    let square = [[2.0 * r, 0.0, 0.0], [0.0, 2.0 * r, 0.0], [0.0, 0.0, 7.65]];
    let place = |i: i32, radius| site([r * (i % 2) as f64, r * (i % 2) as f64, 3.825 * i as f64], radius, 0);
    let mixed = crystal(&atoms, &square, &[place(0, r), place(1, 1.5)], &with(1e-4), None).unwrap();
    close("bulk with two radii", mixed.summary.mean, -0.655117, 1e-6);
    let layers = |radii: &[f64]| -> Vec<Site> { radii.iter().enumerate().map(|(i, r)| place(i as i32, *r)).collect() };
    let run = |radii: &[f64]| crystal(&atoms, &square[..2], &layers(radii), &with(1e-4), Some(&mixed));
    // the second radius only at the surface, also if another atom is above it
    assert_eq!(run(&[r, r, r, r, 1.5]).unwrap_err().error, Error::Bulk);
    assert_eq!(run(&[1.5, r, r, r, r]).unwrap_err().error, Error::Bulk);
    assert_eq!(run(&[r, 1.5, r, 1.5, r, 1.5]).unwrap().summary.warnings, 0);

    let hydrogen = [e(1.0, 2.0).atom(0.0125, 30.0)];
    let bulk = |c: f64| {
        let cell = [[5.5, 0.0, 0.0], [0.0, 5.5, 0.0], [0.0, 0.0, c]];
        crystal(&hydrogen, &cell, &[site([0.0; 3], 2.75, 0)], &with(1e-5), None).unwrap()
    };
    let (good, wrong) = (bulk(5.5), bulk(7.5));
    close("hydrogen, wrong bulk", wrong.summary.mean, -0.077048, 1e-6);
    for (count, bulk, warnings) in [(3, &good, 512), (3, &wrong, 512 + 64), (5, &good, 0), (5, &wrong, 64)] {
        let sites: Vec<Site> = (0..count).map(|i| site([0.0, 0.0, 5.5 * i as f64], 2.75, 0)).collect();
        let slab = crystal(&hydrogen, &sc(5.5)[..2], &sites, &with(1e-5), Some(bulk)).unwrap();
        println!("{count} layers of hydrogen: slab error {:.6}", slab.summary.slab_error);
        assert_eq!(slab.summary.warnings, warnings);
    }
}

/// The gap of a slab does not depend on the order of the atoms (second look, finding 5).
#[test]
fn gap_of_a_slab() {
    let atoms = oxide_atoms();
    let bulk = oxide_bulk(&atoms, 1);
    let t = 8.0_f64.sqrt();
    let far = oxide_layer(4, 0.0).map(|s| Site { position: [s.position[0], s.position[1], 21.3], ..s });
    let mut sites: Vec<Site> = (-3..=3).flat_map(|i| oxide_layer(i, 0.0)).chain(far).collect();
    for _ in 0..2 {
        let slab =
            crystal(&atoms, &[[2.0 * t, 0.0, 0.0], [0.0, 2.0 * t, 0.0]], &sites, &with(1e-4), Some(&bulk)).unwrap();
        close("gap", slab.summary.gap, 2.75, 1e-12);
        assert!(!has(&slab, Warning::EmptySpace));
        sites.swap(12, 13);
    }
}

/// Finding 3: a density which is unknown at the first radius has a wrong exchange there.
#[test]
fn table_must_begin_before_the_result() {
    let run = |table, first_radius| {
        let atom = e(1.0, 2.0).on(&logarithmic(table, 0.0125, 23.0));
        crystal(&[atom], &sc(4.0), &[site([0.0; 3], 1.0, 0)], &CrystalOptions { first_radius, ..with(1e-5) }, None)
    };
    let late = run(0.015, 0.01).map(|result| result.curves(0).v[0]);
    let right = run(1e-6, 0.01).unwrap();
    close("V(0.01)", right.curves(0).v[0], -99.404487727, 1e-6);
    let fault = late.expect_err("the table starts too late");
    assert_eq!((fault.which, fault.value), ([0, -1], 0.015));
    assert!(run(1e-3, 1e-3).is_ok());
}

/// Finding 4: radii which are equal, zero, or give infinite numbers.
#[test]
fn radii_of_the_result_must_increase() {
    let atom = e(1.0, 2.0).atom(0.0125, 23.0);
    let r: Vec<f64> = [1e-310, 1e-300].into_iter().chain(logarithmic(1e-6, 0.0125, 23.0)).collect();
    let deep = e(1.0, 2.0).on(&r);
    for (atom, first_radius) in [(&deep, 1e-310), (&atom, 2.4999999999999996), (&atom, 2.5), (&atom, 3.0)] {
        let options = CrystalOptions { first_radius, ..with(1e-3) };
        let result = crystal(std::slice::from_ref(atom), &sc(5.0), &[site([0.0; 3], 2.5, 0)], &options, None);
        assert!(result.is_err(), "first radius {first_radius:e}");
    }
}

/// Noise which is the same at every second point, so that both interpolations are smooth, and single
/// values far outside which rise at every second point (second look, finding 4).
#[test]
fn noise_at_every_second_point() {
    let (model, r) = (e(1.0, 2.0), logarithmic(1e-6, 0.0125, 30.0));
    let clean: Vec<f64> = r.iter().map(|r| model.density(*r)).collect();
    let run = |density: &[f64], max_error| {
        let atom = Atom::new(&r, density, 1.0, 1.0)?;
        crystal(&[atom], &sc(5.0), &[site([0.0; 3], 2.0, 0)], &with(max_error), None)
    };
    let right = run(&clean, 1e-5).unwrap();
    // in the sphere, near the nucleus, and only between the spheres
    for (from, to, most) in [(0.6, 1.2, 2e-4), (0.05, 0.1, 2e-4), (2.05, 3.0, 5e-3)] {
        let wave = |i: usize| {
            let part = (r[i] / from).ln() / f64::ln(to / from);
            let size = if (0.0..1.0).contains(&part) { most * (PI * part).sin().powi(2) } else { 0.0 };
            clean[i] * (1.0 + if i % 2 == 0 { size } else { -0.4 * size })
        };
        let noisy: Vec<f64> = (0..r.len()).map(wave).collect();
        let result = run(&noisy, 1.0).unwrap();
        let [all, outside] = within_the_estimates(&format!("noise from {from} to {to}"), &result, &right);
        assert!(all > 1e-5 && (outside > 1e-5) == (from > 0.5) && result.summary.table_error >= outside);
        // the normal limit is about the part beyond 0.5 Bohr
        assert_eq!(run(&noisy, 1e-5).is_ok(), from < 0.5);
    }
    for place in [1366, 1367] {
        let mut density = clean.clone();
        (density[place], density[1376]) = (1e-17, 1e-18);
        density[1377..].fill(0.0);
        let result = run(&density, 1e-5).unwrap();
        within_the_estimates("rising values far outside", &result, &right);
        println!("   table to {:.2}", result.spheres[0].table_end);
    }
}

/// Tables of programs for free atoms have noise with both signs, and zeros, far outside.
#[test]
fn noise_far_outside_of_the_atom() {
    let (model, r) = (m13(), logarithmic(1e-6, 0.0125, 110.0));
    let clean: Vec<f64> = r.iter().map(|r| model.density(*r)).collect();
    let run = |density: &[f64]| {
        let atom = Atom::new(&r, density, 13.0, 13.0)?;
        crystal(&[atom], &fcc(7.65), &[site([0.0; 3], 0.0, 0)], &with(1e-5), None)
    };
    let right = run(&clean).unwrap();
    for size in [1e-16, 1e-13, 1e-11, 1e-8] {
        // noise of 4 pi r^2 n with a simple generator of random numbers
        let mut seed = 7_u64;
        let mut noise = || {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            size * ((seed >> 11) as f64 / (1_u64 << 52) as f64 - 1.0)
        };
        let density: Vec<f64> =
            r.iter().zip(&clean).map(|(r, n)| n + noise() / (4.0 * PI * r.max(1.0).powi(2))).collect();
        let result = run(&density).unwrap();
        let change = difference(&result, 0, &right, 0) + (result.summary.mean - right.summary.mean).abs();
        println!("noise {size:e}: error {:.1e}, change {change:.1e}", result.summary.error);
        assert!(change < result.summary.error);
        // electrons in the noise, times the mean of 1/r in the atom, or their potential at 0.5 Bohr
        let number = 90.0 * 0.4 * size;
        assert!(result.summary.inner_error > 2.0 * number && result.summary.ends_error > 1.5 * number);
    }
    // A value which is not positive ends the table if fewer than 1e-5 electrons are beyond. The
    // estimate contains these electrons. Further inside it is an error.
    for (radius, accepted) in [(20.0, true), (12.0, true), (9.0, false), (0.5, false)] {
        for value in [0.0, -1e-15] {
            let mut density = clean.clone();
            let place = r.iter().position(|r| *r > radius).unwrap();
            density[place] = value;
            match run(&density) {
                Ok(result) => {
                    let change = difference(&result, 0, &right, 0) + (result.summary.mean - right.summary.mean).abs();
                    println!("{value} at {radius}: error {:.1e}, change {change:.1e}", result.summary.error);
                    assert!(accepted && change < result.summary.error && result.spheres[0].table_end == r[place - 1]);
                }
                Err(fault) => assert!(!accepted && fault.error == Error::Density),
            }
        }
    }
}

/// The layers of a crystal with one much larger distance: a slab in a box. The constant is then 2 to
/// 5 eV wrong. Also if the outermost layers are relaxed by 10 %.
#[test]
fn vacuum_between_equal_layers() {
    let atom = m13().atom(0.0125, 25.0);
    let s = 7.65 / 2.0_f64.sqrt();
    for (layers, vacuum, relaxed) in [
        (6, 0.0, 1.0),
        (6, 2.0, 1.0),
        (6, 4.0, 1.0),
        (6, 0.0, 0.9),
        (6, 3.0, 0.9),
        (6, 6.0, 0.9),
        // too few layers for the rule, but the gap is above 3 Bohr
        (3, 6.0, 1.0),
    ] {
        let mut height = 0.0;
        let mut sites = vec![];
        for k in 0..layers {
            let x = 0.5 * s * (k % 2) as f64;
            sites.push(site([x, x, height], 2.4, 0));
            height += 3.825 * if k == 0 || k == 4 { relaxed } else { 1.0 };
        }
        let cell = [[s, 0.0, 0.0], [0.0, s, 0.0], [0.0, 0.0, height + vacuum]];
        let result = crystal(std::slice::from_ref(&atom), &cell, &sites, &with(1e-5), None).unwrap();
        println!("vacuum of {vacuum} Bohr, {relaxed}: V_I {:.4}, gap {:.2}", result.summary.mean, result.summary.gap);
        assert_eq!(has(&result, Warning::EmptySpace), vacuum > 0.0);
    }
}

/// No false alarm, also for layered crystals: their gap belongs to the crystal. Lattice constants
/// in Angstrom, positions in parts of the lattice vectors.
#[test]
fn crystals_without_vacuum() {
    let hexagonal = |a: f64, c: f64| [[a, 0.0, 0.0], [-0.5 * a, a * 0.75_f64.sqrt(), 0.0], [0.0, 0.0, c]];
    let (t, u, zero) = (1.0 / 3.0, 2.0 / 3.0, [0.0; 3]);
    let selenide = |z: f64| [[0.0, 0.0, z], [u, t, z + t], [t, u, z + u]];
    let (y, z) = (0.1017, 0.0806);
    let phosphorus = [[0.0, y, z], [0.0, -y, -z], [0.0, 0.5 - y, 0.5 + z], [0.0, 0.5 + y, 0.5 - z]];
    let atoms = [e(6.0, 2.2).atom(0.025, 25.0)];
    for (name, cell, parts) in [
        ("Ni", fcc(3.52), vec![zero]),
        ("Si", fcc(5.431), vec![zero, [0.25; 3]]),
        ("MgO", fcc(4.21), vec![zero, [0.5; 3]]),
        ("Zn", hexagonal(2.665, 4.947), vec![zero, [t, u, 0.5]]),
        ("graphite", hexagonal(2.461, 6.708), vec![zero, [t, u, 0.0], [0.0, 0.0, 0.5], [u, t, 0.5]]),
        (
            "MoS2",
            hexagonal(3.16, 12.294),
            vec![[t, u, 0.25], [u, t, 0.75], [t, u, 0.621], [u, t, 0.379], [u, t, 0.121], [t, u, 0.879]],
        ),
        ("Bi2Se3", hexagonal(4.138, 28.64), [0.0, 0.4008, -0.4008, 0.2117, -0.2117].map(selenide).concat()),
        (
            "black phosphorus",
            [[3.3136, 0.0, 0.0], [0.0, 10.478, 0.0], [0.0, 0.0, 4.3763]],
            phosphorus.iter().flat_map(|p| [*p, [p[0] + 0.5, p[1] + 0.5, p[2]]]).collect(),
        ),
    ] {
        let mut cell = cell.map(|v| v.map(|x| x / 0.529177210544));
        for count in [1, 4] {
            if count * parts.len() > 32 {
                continue;
            }
            let place = |p: &Vector, k: usize| {
                site([0, 1, 2].map(|x| p[0] * cell[0][x] + p[1] * cell[1][x] + (p[2] + k as f64) * cell[2][x]), 0.0, 0)
            };
            let sites: Vec<Site> =
                (0..count).flat_map(|k| parts.iter().map(move |p| (p, k))).map(|(p, k)| place(p, k)).collect();
            cell[2] = cell[2].map(|x| x * count as f64);
            let options = CrystalOptions { points: 20, ..with(1.0) };
            let result = crystal(&atoms, &cell, &sites, &options, None).unwrap();
            println!("{name}, {count} cells: gap {:.2}", result.summary.gap);
            assert!(!has(&result, Warning::EmptySpace));
        }
    }
}

/// The number of atoms has no fixed limit. 27 * 27 cells of a slab give the potentials of one cell.
#[test]
fn more_than_2000_atoms() {
    let atom = [g(6.0, 0.8).atom(0.025, 8.0)];
    let options = CrystalOptions { points: 25, ..with(1e-3) };
    let bulk = crystal(&atom, &sc(5.0), &[site([0.0; 3], 2.4, 0)], &options, None).unwrap();
    let slab = |n: usize| {
        let place = |i: usize| [i % n, i / n % n, i / (n * n)].map(|k| 5.0 * k as f64);
        let sites: Vec<Site> = (0..3 * n * n).map(|i| site(place(i), 2.4, 0)).collect();
        crystal(&atom, &sc(5.0 * n as f64)[..2], &sites, &options, Some(&bulk)).unwrap()
    };
    let (small, large) = (slab(1), slab(27));
    let change = (0..2187).map(|i| difference(&large, i, &small, i / 729)).fold(0.0, f64::max);
    println!("2187 atoms, estimated error {:.1e}, difference {change:.1e}", large.summary.error);
    assert!(change < 1e-9 && large.spheres.iter().enumerate().all(|(i, s)| s.same_as as usize <= i / 729 * 729));
}
