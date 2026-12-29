//! Tests of single formulas of the crystal potential. The numbers T1 to T17 are from step2.md.
use super::models::{e, g, m13, m79, shells, Model};
use crate::cell::{power_cell, Plane};
use crate::crystal::{CrystalOptions, Site};
use crate::ewald::Ewald;
use crate::gauss::gauss;
use crate::lattice::{dot, length, plus, times, Lattice, Vector};
use crate::setup::{Region, Setup, View};
use crate::spline::{shift, spline};
use crate::Atom;
use std::f64::consts::PI;

pub fn cubic(a: f64) -> [Vector; 3] {
    [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]]
}

pub fn fcc(a: f64) -> [Vector; 3] {
    let a = a / 2.0;
    [[0.0, a, a], [a, 0.0, a], [a, a, 0.0]]
}

fn bcc(a: f64) -> [Vector; 3] {
    let a = a / 2.0;
    [[-a, a, a], [a, -a, a], [a, a, -a]]
}

fn close(name: &str, value: f64, expected: f64, tolerance: f64) {
    println!("{name}: {value:.12}, difference {:.1e}", value - expected);
    assert!((value - expected).abs() <= tolerance, "{name}: {value:.15} instead of {expected:.15}");
}

#[test]
fn gauss_rules_are_exact_for_polynomials() {
    let mut worst = 0.0_f64;
    for points in 1..=34 {
        for power in 0..2 * points {
            let sum: f64 = gauss(points).iter().map(|(x, w)| w * x.powi(power as i32)).sum();
            worst = worst.max((sum * (power + 1) as f64 - 1.0).abs());
        }
    }
    println!("Gauss rules: largest relative error {worst:.1e}");
    assert!(worst < 1e-13);
}

/// Both conditions at the ends of the spline are exact for a cubic polynomial.
#[test]
fn spline_of_a_cubic_polynomial() {
    let t = [0.0, 0.3, 1.0, 1.2, 2.1, 2.5, 3.3, 3.4];
    let f = |x: f64| 1.0 - 2.0 * x + 0.5 * x * x + 0.7 * x * x * x;
    for (i, part) in spline(&t, &t.map(f)).into_iter().enumerate() {
        for s in [0.0, 0.3, 0.6, 1.0].map(|x| x * (t[i + 1] - t[i])) {
            assert!((shift(part, s)[0] - f(t[i] + s)).abs() < 1e-13, "interval {i}");
        }
    }
}

/// The integrals J_k of a table against the closed formulas, inside of the table and beyond.
#[test]
fn integrals_of_the_table() {
    for (name, model) in [("E(2,3)", e(2.0, 3.0)), ("M13", m13()), ("M79", m79())] {
        let atom = model.atom(0.0025, 30.0);
        let mut worst = [0.0_f64; 5];
        for i in 0..400 {
            let r = if i == 0 { 0.0 } else { 1e-7 * (3e8_f64).powf(i as f64 / 400.0) };
            let j = atom.table.j::<5>(r);
            for k in 0..5 {
                let scale = model.j(k as i32, 0.0);
                worst[k] = worst[k].max((j[k] - model.j(k as i32, r)).abs() / scale);
            }
        }
        println!(
            "{name}: J_0 to J_4, largest error relative to r = 0: {:.1e}",
            worst.iter().fold(0.0, |a: f64, b| a.max(*b))
        );
        assert!(worst.iter().all(|x| *x < 1e-10));
    }
    // the tail is exact for a single exponential function, and is most of the integrals from 8.9 on
    let model = shells(2.0, &[(2.0, 1, 1.5)]);
    let atom = model.atom(0.0025, 9.0);
    for r in [8.0, 8.9, 9.5, 12.0, 20.0] {
        for (k, j) in atom.table.j::<5>(r).into_iter().enumerate() {
            assert!((j / model.j(k as i32, r) - 1.0).abs() < 1e-6, "J_{k}({r})");
        }
    }
}

fn averages(model: &Model, atom: &Atom, r: f64, d: f64) -> [f64; 2] {
    // average over the angle in many small steps, only from the closed formulas
    let rule = gauss(20);
    let parts = 400;
    let mut sum = [0.0; 2];
    for i in 0..parts {
        for (x, w) in &rule {
            let s = d - r + 2.0 * r * (i as f64 + x) / parts as f64;
            let v = if model.gaussian { atom.table.potential(s) } else { model.potential(s) };
            sum[0] += w * s * v * r / d / r / parts as f64;
            sum[1] += w * s * model.density(s) / d / parts as f64;
        }
    }
    sum
}

#[test]
fn t2_average_of_a_neighbour() {
    let rule = gauss(8);
    let relative = |a: [f64; 2], b: [f64; 2]| (a[0] / b[0] - 1.0).abs().max((a[1] / b[1] - 1.0).abs());
    for (name, model, expected) in [
        ("E(2,3)", e(2.0, 3.0), [-7.743175430e-5, 4.489327887e-5]),
        ("G(2,0.5)", g(2.0, 0.5), [-3.206619487e-4, 2.231772534e-4]),
    ] {
        let atom = model.atom(0.001, 14.0);
        let error = relative(atom.table.average(2.5, 5.0, &rule), expected);
        println!("T2 {name}, d = 5, r = 2.5: relative error {error:.1e}");
        assert!(error < 1e-9);
        for r in [1e-6, 0.001, 0.1, 0.2499, 0.2501, 1.0, 2.5, 4.9] {
            let error = relative(atom.table.average(r, 5.0, &rule), averages(&model, &atom, r, 5.0));
            assert!(error < 1e-8, "{name} r = {r}: {error:e}");
        }
    }
    // far away the average of an exponential function is larger by sinh(gamma r)/(gamma r)
    let model = e(2.0, 3.0);
    let mesh: Vec<f64> =
        (1..=21_000).map(|i| 0.01 * i as f64).map(|x| if x < 1.0 { 0.01 * (x * 4.62).exp() } else { x }).collect();
    let atom = Atom::new(&mesh, &mesh.iter().map(|r| model.density(*r)).collect::<Vec<_>>(), 2.0, 2.0).unwrap();
    for (d, expected) in [(20.0, 3.227152137), (80.0, 3.311256766), (200.0, 3.328077692)] {
        close(&format!("T2 ratio at d = {d}"), atom.table.average(1.0, d, &rule)[1] / model.density(d), expected, 2e-6);
    }
    // a deep shell which ends just at the sphere (case of the review)
    let model = e(2.0, 158.0);
    let atom = model.atom(0.001, 5.0);
    let [v, n] = atom.table.average(2.98, 3.0, &rule);
    close("E(2,158), d = 3, r = 2.98: density", n, 0.124109, 1e-6);
    let expected = averages(&model, &atom, 2.98, 3.0);
    assert!(relative([v, n], expected) < 1e-7);
}

/// Integral over a sphere in closed form against the integral of the averages.
#[test]
fn integrals_over_spheres() {
    let (atom, rule, fine) = (m13().atom(0.0025, 30.0), gauss(8), gauss(30));
    for (r, d) in [(2.7, 0.0), (2.7, 5.4), (0.3, 2.0), (1.9, 2.0), (4.0, 12.0)] {
        let mut sum = [0.0; 2];
        for i in 0..20 {
            for (x, w) in &fine {
                let s = r * (i as f64 + x) / 20.0;
                let value = if d == 0.0 { atom.table.both(s) } else { atom.table.average(s, d, &rule) };
                sum = [0, 1].map(|k| sum[k] + w * r / 20.0 * 4.0 * PI * s * s * value[k]);
            }
        }
        let closed = atom.table.sphere(r, d);
        println!(
            "sphere {r} at the distance {d}: {closed:?}, differences {:.1e} {:.1e}",
            closed[0] - sum[0],
            closed[1] - sum[1]
        );
        assert!([0, 1].iter().all(|k| (closed[*k] - sum[*k]).abs() < 1e-9 * (1.0 + sum[*k].abs())));
    }
}

/// T4: volume and a plane wave between touching spheres.
#[test]
fn t4_empty_lattice() {
    let third = 3.0_f64.sqrt();
    for (name, cell, radius, part) in [
        ("sc", cubic(5.0), 2.5, 1.0 - PI / 6.0),
        ("fcc", fcc(5.0), 5.0 / 8.0_f64.sqrt(), 1.0 - PI / (3.0 * 2.0_f64.sqrt())),
        ("bcc", bcc(5.0), 5.0 * third / 4.0, 1.0 - PI * third / 8.0),
    ] {
        let lattice = Lattice::new(&cell).unwrap();
        let mut planes: Vec<Plane> = vec![];
        lattice.each([0.0; 3], 20.0, |v, d| {
            if d > 1e-6 {
                planes.push((times(1.0 / d, v), 0.5 * d))
            }
        });
        let (pyramids, _) = power_cell(&mut planes, 15.0);
        let mut wave = [0.0; 3];
        lattice.waves().each([0.0; 3], 2.0 * PI / 5.0 * 1.8, |k, d| {
            if d > 1e-6 {
                wave = k
            }
        });
        let rule = gauss(16);
        let (mut volume, mut sum) = (0.0, 0.0);
        for pyramid in &pyramids {
            let (part, [value]) = pyramid.outside(radius, &rule, &mut |p| [libm::cos(dot(wave, p))]);
            volume += part;
            sum += value;
        }
        let x = length(wave) * radius;
        let sphere = 4.0 * PI * radius * radius * radius * (x.sin() - x * x.cos()) / (x * x * x);
        println!("{name}: {} triangles", pyramids.len());
        close(&format!("T4 {name}, volume between the spheres"), volume / lattice.volume, part, 1e-12);
        close(&format!("T4 {name}, plane wave"), sum, -sphere, 1e-11);
    }
}

fn site(position: Vector, radius: f64, kind: u32) -> Site {
    Site { position, radius, kind }
}

/// T3 and T5: mean over the cell, and the two ways to the mean between the spheres.
#[test]
fn t3_mean_over_the_cell() {
    let atoms = [g(2.0, 0.5).atom(0.0025, 14.0)];
    let options = CrystalOptions { max_error: 1e-10, ..CrystalOptions::default() };
    let setup = Setup::new(&atoms, &cubic(5.0), &[site([0.0; 3], 2.5, 0)], &options).unwrap();
    let cells = setup.cells(Region::Crystal).unwrap();
    let view = View { coarse: false, cutoff: 18.0 };
    let between = setup.between(view, &cells, Some(1e-12)).unwrap();
    let sphere: f64 = setup.shells(0, 18.0).iter().map(|s| s.count * atoms[0].table.sphere(2.5, s.distance)[0]).sum();
    let all = between.coulomb * between.volume + sphere + atoms[0].table.sphere(2.5, 0.0)[0];
    close("T3 mean of the Coulomb potential", all / 125.0, -0.100530964915, 1e-11);
    println!("T5: formula 9 against formula 11: {:.1e}", between.check);
    assert!(between.check < 1e-11);
}

/// Formula 9 against the integral over the cells with the potential of the ions at each point.
#[test]
fn ions_formula_against_integral() {
    let ion = |z, n, gamma| super::models::ion(z, n, gamma).atom(0.005, 14.0);
    let salt = [ion(11.0, 10.0, 6.0), ion(17.0, 18.0, 4.0)];
    let layer = [ion(5.0, 4.0, 5.0), ion(8.0, 10.0, 4.0)];
    let options = CrystalOptions { max_error: 1e-7, ..CrystalOptions::default() };
    let crystal: (&[Atom], &[Vector], Vec<Site>) =
        (&salt, &fcc(10.0), vec![site([0.0; 3], 2.2, 0), site([5.0, 0.0, 0.0], 2.8, 1)]);
    let square = [[6.0, 0.0, 0.0], [0.0, 6.0, 0.0]];
    let three = vec![site([0.0, 0.0, -2.0], 1.2, 0), site([3.0, 2.0, 0.0], 1.9, 1), site([1.0, 0.0, 2.0], 1.2, 0)];
    let slab: (&[Atom], &[Vector], Vec<Site>) = (&layer, &square, three);
    for (name, (atoms, cell, sites)) in [("T9 rock salt", crystal), ("three layers of ions", slab)] {
        let mut setup = Setup::new(atoms, cell, &sites, &options).unwrap();
        setup.add_ions().unwrap();
        let view = View { coarse: false, cutoff: 14.0 };
        let region = if cell.len() == 3 { Region::Crystal } else { Region::Planes };
        let cells = setup.cells(region).unwrap();
        let exact = setup.between(view, &cells, Some(1e-7)).unwrap();
        // the formulas without an integral in three dimensions are only used without overlap
        setup.overlap = true;
        let integral = setup.between(view, &cells, Some(1e-7)).unwrap();
        println!("{name}: volume {:.1e}", integral.volume - exact.volume);
        assert!((integral.volume - exact.volume).abs() < 1e-7);
        close(&format!("{name}, Coulomb potential between the spheres"), integral.coulomb, exact.coulomb, 1e-8);
        close(&format!("{name}, density between the spheres"), integral.density, exact.density, 1e-8);
        if cell.len() == 3 {
            close("T9 Coulomb potential", exact.coulomb, -0.020413983721, 1e-9);
        }
    }
}

#[test]
fn t9_ewald_sums() {
    let salt = Lattice::new(&fcc(10.0)).unwrap();
    let charges = vec![([0.0; 3], 1.0), ([5.0, 0.0, 0.0], -1.0)];
    let madelung = 1.747564594633;
    // Dirichlet's beta(1/2) and zeta(1/2)
    let layer = 1.615542626713;
    let diagonal = Lattice::new(&[[1.0, 1.0, 0.0], [1.0, -1.0, 0.0]]).unwrap();
    for width in [0.7, 1.0, 1.6] {
        let sum = Ewald::new(&salt, charges.clone(), width);
        close("T9 potential at the cation, distance 1", 5.0 * sum.at([0.0; 3]), -madelung, 1e-12);
        close("T9 potential at the anion", 5.0 * sum.at([15.0, 10.0, 0.0]), madelung, 1e-12);
        let sum = Ewald::new(&diagonal, vec![([0.0; 3], 1.0), ([1.0, 0.0, 0.0], -1.0)], width);
        close("T9 square layer", sum.at([0.0; 3]), -layer, 1e-12);
    }
    // a layer against the sum over a large part of it, at a height where it converges fast
    let polar = Lattice::new(&[[2.0, 0.0, 0.0], [0.3, 2.2, 0.0]]).unwrap();
    let charges = vec![([0.0; 3], 1.0), ([0.3, 0.2, 1.1], -2.0), ([0.6, 0.4, 2.2], 1.0)];
    let place = [0.4, 0.9, 1.7];
    let mut direct = 0.0;
    for (at, charge) in &charges {
        // the quadrupole field of the layers falls like 1/R^3 in the sum, so the rest like 1/R
        polar.each(plus(place, -1.0, *at), 1500.0, |_, d| direct += charge / d * smooth(d / 1500.0));
    }
    let value = |width| Ewald::new(&polar, charges.clone(), width).at(place);
    close("two splits of the charges", value(1.0), value(1.7), 1e-12);
    close("Ewald in two dimensions against a direct sum", value(1.0), direct, 1e-5);
    // thick slabs: exp(k z) alone would be too large for a number
    let thick = Lattice::new(&[[1.0, 0.0, 0.0], [0.0, 1.0, 0.0]]).unwrap();
    let charges = vec![([0.0; 3], 1.0), ([0.5, 0.5, 0.0], -1.0), ([0.0, 0.0, 300.0], -1.0), ([0.5, 0.5, 300.0], 1.0)];
    let far = Ewald::new(&thick, charges, 1.0);
    let near = Ewald::new(&thick, vec![([0.0; 3], 1.0), ([0.5, 0.5, 0.0], -1.0)], 1.0);
    close("layers at a distance of 300", far.at([0.0; 3]), near.at([0.0; 3]), 1e-11);
    // 4 zeta(1/2) beta(1/2) + 240 pi: here k |z| goes up to 754
    let two = Ewald::new(&thick, vec![([0.0; 3], 1.0), ([0.0, 0.0, 120.0], -1.0)], 1.0);
    close("T24 two charged layers", two.at([0.0; 3]), 750.081971941548, 1e-11);
}

/// T19 and T20: potentials at the ions of slabs.
#[test]
fn t19_t20_ions_of_slabs() {
    let square = |a: f64| Lattice::new(&[[a, 0.0, 0.0], [0.0, a, 0.0]]).unwrap();
    let charges = vec![([0.0; 3], 2.0), ([2.5, 2.5, 2.2], -1.0), ([2.5, 2.5, -2.2], -1.0)];
    let layer = Ewald::new(&square(5.0), charges, 1.0);
    close("T19 potential at the cation", layer.at([0.0; 3]), -0.376577453983, 1e-11);
    close("T19 potential at the anion", layer.at([2.5, 2.5, 2.2]), 0.698953018158, 1e-11);
    let unit = [([0.0, 0.0, -2.0], 1.0), ([0.0; 3], -2.0), ([0.0, 0.0, 2.0], 1.0)];
    let bulk = Ewald::new(&Lattice::new(&cubic(6.0)).unwrap(), unit.to_vec(), 1.0);
    for repeats in [1, 3, 7] {
        let at = |i: usize| unit.map(|(p, q)| (plus(p, 6.0 * i as f64, [0.0, 0.0, 1.0]), q));
        let slab = Ewald::new(&square(6.0), (0..repeats).flat_map(at).collect(), 1.0);
        let shift = at(repeats / 2).map(|(p, _)| bulk.at(p) - slab.at(p));
        println!("T20 {repeats} repeats: {shift:.9?}");
        let expected = if repeats == 1 { [0.331175, 0.250810, 0.331175] } else { [PI * 16.0 / 216.0; 3] };
        let tolerance = [1e-6, 2e-4, 1e-9][repeats / 3];
        assert!(shift.iter().zip(expected).all(|(x, y)| (x - y).abs() < tolerance));
    }
}

/// 1 inside and 0 at the end, with continuous derivatives.
fn smooth(x: f64) -> f64 {
    if x < 1.0 {
        (-1.0 / (1.0 - x * x) + 1.0).exp()
    } else {
        0.0
    }
}

/// The search finds the same points as a much too large box.
#[test]
fn all_lattice_points_of_skew_cells() {
    let cells: [&[Vector]; 4] = [
        &[[5.6, 0.0, 0.0], [1.3, 6.4, 0.0], [-0.9, 1.1, 7.3]],
        &[[3.0, 0.0, 0.0], [31.0, 2.5, 0.0], [-22.0, 17.0, 4.0]],
        &[[3.0, 0.1, 0.2], [0.0, 3.3, 0.0], [1.0, 2.0, 60.0]],
        &[[4.0, 0.0, 1.0], [13.0, 3.0, 0.5]],
    ];
    for cell in cells {
        let lattice = Lattice::new(cell).unwrap();
        for place in [[0.0; 3], [1.7, -0.3, 2.2], [20.0, 3.0, 8.0]] {
            let (mut found, mut count, mut nearest) = (0, 0, f64::INFINITY);
            lattice.each(place, 11.0, |v, d| {
                assert!((length(v) - d).abs() < 1e-12);
                found += 1;
                nearest = nearest.min(d);
            });
            let third = if cell.len() == 3 { -30..=30 } else { 0..=0 };
            for (i, j) in (-500..=500).flat_map(|i| (-60..=60).map(move |j| (i, j))) {
                for k in third.clone() {
                    let mut v = plus(plus(place, i as f64, cell[0]), j as f64, cell[1]);
                    if let Some(c) = cell.get(2) {
                        v = plus(v, k as f64, *c);
                    }
                    count += (length(v) < 11.0) as i32;
                }
            }
            assert_eq!(found, count, "{cell:?} {place:?}");
            if found > 0 && place != [0.0; 3] {
                assert!((lattice.nearest(place, true) - nearest).abs() < 1e-12);
            }
        }
    }
    // the second vector minus ten times the first one
    let shortest = 7.25_f64.sqrt();
    assert!((Lattice::new(cells[1]).unwrap().nearest([0.0; 3], false) - shortest).abs() < 1e-12);
    // hexagonal: the nearest image is one lattice vector away, though both coordinates are 0.45
    let height = 0.75_f64.sqrt();
    let hexagonal = Lattice::new(&[[1.0, 0.0, 0.0], [0.5, height, 0.0]]).unwrap();
    let nearest = length([0.675 - 1.0, 0.45 * height, 0.0]);
    assert!((hexagonal.nearest([0.675, 0.45 * height, 0.0], true) - nearest).abs() < 1e-12);
}
