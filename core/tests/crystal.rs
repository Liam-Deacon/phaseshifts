//! Potential of crystals and slabs against the numbers of the specification step2.md (T1 to T17)
//! and against other descriptions of the same crystal. `cargo test --test crystal -- --nocapture`
//! shows all differences.
mod models;

use models::{e, g, ion, logarithmic, m13, m79};
use phaseshifts_core::{
    crystal, exchange, phases, Atom, Constant, Crystal, CrystalOptions, Error, Options, Potential, Site, SlabConstant,
    Warning,
};
use std::f64::consts::PI;

const STEP: f64 = 0.0025;

/// With these tables of the tests all errors are far below the last digit of the specification.
fn precise() -> CrystalOptions {
    CrystalOptions { max_error: 1e-9, ..CrystalOptions::default() }
}

fn site(position: [f64; 3], radius: f64, kind: u32) -> Site {
    Site { position, radius, kind }
}

fn sc(a: f64) -> [[f64; 3]; 3] {
    [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, a]]
}

fn fcc(a: f64) -> [[f64; 3]; 3] {
    let a = a / 2.0;
    [[0.0, a, a], [a, 0.0, a], [a, a, 0.0]]
}

fn close(name: &str, value: f64, expected: f64, tolerance: f64) {
    println!("{name}: {value:.12}, difference {:.1e}", value - expected);
    assert!((value - expected).abs() <= tolerance, "{name}: {value:.15} instead of {expected:.15}");
}

fn has(crystal: &Crystal, warning: Warning) -> bool {
    crystal.summary.warnings & warning as i32 != 0
}

/// Averages of the Coulomb potential and the density at one radius of a site.
fn at(r: f64, atoms: &[Atom], cell: &[[f64; 3]], sites: &[Site], place: usize) -> [f64; 2] {
    let options = CrystalOptions { first_radius: r, points: 7, ..precise() };
    let curves = crystal(atoms, cell, sites, &options, None).unwrap();
    [curves.curves(place).coulomb[0], curves.curves(place).density[0]]
}

#[test]
fn t1_single_atoms() {
    let atom = e(2.0, 3.0).atom(STEP, 14.0);
    close("T1 v(0.5)", atom.potential(0.5), -1.561911121039, 1e-11);
    close("T1 v + V_x at 1", atom.potential(1.0) + exchange(2.0 / 3.0, atom.density(1.0)), -0.716398381599, 1e-11);
    let slater = atom.potential(1.0) + exchange(1.0, atom.density(1.0));
    close("T1 v + V_x at 1, alpha = 1", slater, -0.950129901479, 1e-11);
    let mut worst = 0.0_f64;
    for model in [e(11.0, 5.0), m13(), m79(), ion(11.0, 10.0, 6.0), ion(17.0, 18.0, 4.0)] {
        let atom = model.atom(STEP, 25.0);
        for i in 0..200 {
            let r = 1e-7 * 4e8_f64.powf(i as f64 / 199.0);
            worst = worst.max((atom.potential(r) - model.potential(r)).abs() / (1.0 + model.charge / r));
            assert!((atom.density(r) / model.density(r) - 1.0).abs() < 1e-3 || model.density(r) < 1e-20);
        }
        assert!((1e-7 * atom.potential(1e-7) / model.charge + 1.0).abs() < 1e-5);
    }
    println!("T1 potentials of five atoms, largest difference relative to 1 + Z/r: {worst:.1e}");
    assert!(worst < 1e-10);
}

#[test]
fn t3_t5_gaussian_lattice() {
    let atoms = [g(2.0, 0.5).atom(STEP, 14.0)];
    let sites = [site([0.0; 3], 2.5, 0)];
    let [v, n] = at(1.0, &atoms, &sc(5.0), &sites, 0);
    close("T3 V_C(1)", v, -0.634638164309, 1e-10);
    close("T3 n(1)", n, 0.077047233380, 1e-11);
    let result = crystal(&atoms, &sc(5.0), &sites, &precise(), None).unwrap();
    close("T3 V_C(R)", result.spheres[0].coulomb, -0.011860100302, 1e-10);
    close("T3 n(R)", result.spheres[0].density, 0.006919746022, 1e-11);
    let s = result.summary;
    close("T5 V_C,I", s.coulomb, -0.004061172487, 1e-10);
    close("T5 n_I", s.density, 0.002815352543, 1e-11);
    close("T5 mean V_x", s.mean - s.coulomb, -0.130070347563, 1e-10);
    close("T5 V_x of the mean density", s.mean_density - s.coulomb, -0.139049059558, 1e-10);
}

fn t6(cell: &[[f64; 3]], sites: &[Site], options: &CrystalOptions) -> Crystal {
    crystal(&[m13().atom(STEP, 30.0)], cell, sites, options, None).unwrap()
}

#[test]
fn t6_close_packed_crystal() {
    let result = t6(&fcc(7.65), &[site([0.0; 3], 0.0, 0)], &precise());
    let s = result.summary;
    close("T6 radius", result.spheres[0].radius, 2.704683438039, 1e-12);
    close("T6 V_C,I", s.coulomb, -0.253708984162, 1e-10);
    close("T6 n_I", s.density, 0.026346511899, 1e-11);
    close("T6 mean V_x", s.mean - s.coulomb, -0.292873816902, 1e-10);
    close("T6 V_I, definition A", s.mean, -0.546582801064, 1e-10);
    close("T6 V_I, definition B", s.mean_density, -0.546729594917, 1e-10);
    close("T6 step", result.spheres[0].step, -0.042926122126, 1e-10);
    close("T6 n(R)", result.spheres[0].density, 0.027701679462, 1e-11);
    let atoms = [m13().atom(STEP, 30.0)];
    for (r, v, n) in [
        (0.01, -1255.9970977937, 1.0116701018e3),
        (0.1, -94.7875800041, 1.0879273191e2),
        (0.5, -7.3157208281, 4.3219659240),
        (1.0, -1.9372187324, 2.2423487655e-1),
        (2.0, -0.4999507378, 2.9144984330e-2),
    ] {
        let [coulomb, density] = at(r, &atoms, &fcc(7.65), &[site([0.0; 3], 0.0, 0)], 0);
        close(&format!("T6 V_C({r})"), coulomb, v, 2e-10);
        close(&format!("T6 n({r})"), density, n, 1e-9 * n);
    }
    assert_eq!((s.warnings, s.sites, result.spheres[0].same_as), (0, 1, 0));
    // the other options
    let b = t6(&fcc(7.65), &[site([0.0; 3], 0.0, 0)], &CrystalOptions { constant: Constant::MeanDensity, ..precise() });
    assert_eq!((b.summary.mean, b.summary.mean_density), (s.mean, s.mean_density));
    assert_eq!(b.summary.constant, s.mean_density);
    let (a, b, change) = (result.curves(0), b.curves(0), s.mean - s.mean_density);
    for i in 0..600 {
        assert!(
            (a.v[i] - (a.coulomb[i] + exchange(2.0 / 3.0, a.density[i]) - s.mean)).abs() < 1e-14 * a.v[i].abs() + 1e-15
        );
        assert!((a.v[i] + change - b.v[i]).abs() < 1e-14 * a.v[i].abs() + 1e-14);
    }
}

/// T7: the same crystal with other cells, origins, orders of the atoms and directions.
#[test]
fn t7_other_descriptions_of_the_same_crystal() {
    let a = 7.65;
    let reference = t6(&fcc(a), &[site([0.0; 3], 0.0, 0)], &precise());
    let combine = |m: [[f64; 3]; 3], cell: [[f64; 3]; 3]| {
        m.map(|row| std::array::from_fn(|k| (0..3).map(|i| row[i] * cell[i][k]).sum::<f64>()))
    };
    let skew = combine([[1.0, 0.0, 0.0], [3.0, 1.0, 0.0], [-2.0, 4.0, 1.0]], fcc(a));
    let origin = [0.31, -2.2, 9.7];
    let corners = [[0.5, 0.0, 0.5], [0.0, 0.0, 0.0], [0.5, 0.5, 0.0], [0.0, 0.5, 0.5]];
    let four: Vec<Site> = corners.iter().map(|p| site([0, 1, 2].map(|k| p[k] * a + origin[k]), 0.0, 0)).collect();
    let twice = fcc(2.0 * a);
    let eight: Vec<Site> = (0..8)
        .map(|i| {
            let part = [i & 1, i >> 1 & 1, i >> 2].map(f64::from);
            let moved = [(i * 5 % 4) - 1, (i * 3 % 5) - 2, (i * 7 % 3) - 1].map(f64::from);
            site(combine([[0.0; 3], [0.0; 3], [0, 1, 2].map(|k| 0.5 * part[k] + moved[k])], twice)[2], 0.0, 0)
        })
        .collect();
    let (sin, cos) = 0.7_f64.sin_cos();
    let first = [[cos, sin, 0.0], [-sin, cos, 0.0], [0.0, 0.0, 1.0]];
    let (sin, cos) = 1.9_f64.sin_cos();
    let rotated = combine(combine(fcc(a), first), [[1.0, 0.0, 0.0], [0.0, cos, sin], [0.0, -sin, cos]]);
    let mirrored = fcc(a).map(|[x, y, z]| [-x, y, z]);
    let one = vec![site(origin, 0.0, 0)];
    for (name, cell, sites) in [
        ("skew cell", skew, one.clone()),
        ("cubic cell with 4 atoms", sc(a), four),
        ("8 atoms, moved by lattice vectors", twice, eight),
        ("rotated", rotated, one.clone()),
        ("mirror image", mirrored, one),
    ] {
        let other = t6(&cell, &sites, &precise());
        let mut worst = 0.0_f64;
        for i in 0..sites.len() {
            let (x, y) = (reference.curves(0), other.curves(i));
            for k in 0..600 {
                worst = worst.max((x.r[k] - y.r[k]).abs()).max((x.v[k] - y.v[k]).abs() * x.r[k]);
                worst = worst.max((x.density[k] - y.density[k]).abs() / (1.0 + x.density[k]));
            }
            assert_eq!(other.spheres[i].same_as, 0);
        }
        let constant = (other.summary.mean - reference.summary.mean).abs();
        let b = (other.summary.mean_density - reference.summary.mean_density).abs();
        println!("T7 {name}: r V and n {worst:.1e}, V_I {constant:.1e}");
        assert!(worst < 1e-12 && constant < 1e-12 && b < 1e-13);
        assert_eq!(other.summary.cutoff, reference.summary.cutoff);
    }
}

#[test]
fn t8_two_kinds_of_atoms() {
    let atoms = [e(11.0, 5.0).atom(STEP, 14.0), e(4.0, 2.6).atom(STEP, 20.0)];
    let sites = [site([0.0; 3], 0.0, 0), site([3.0; 3], 0.0, 1)];
    let result = crystal(&atoms, &sc(6.0), &sites, &precise(), None).unwrap();
    let s = result.summary;
    close("T8 first radius", result.spheres[0].radius, 1.992535103788, 1e-10);
    close("T8 second radius", result.spheres[1].radius, 3.0, 1e-14);
    close("T8 V_C,I", s.coulomb, -0.001816240731, 1e-10);
    close("T8 n_I", s.density, 0.001098981064, 1e-11);
    close("T8 mean V_x", s.mean - s.coulomb, -0.098728235884, 1e-10);
    close("T8 first V_C(R)", result.spheres[0].coulomb, -0.0023686157, 1e-10);
    close("T8 second V_C(R)", result.spheres[1].coulomb, -0.0033134621, 1e-10);
    let [v, n] = at(1.0, &atoms, &sc(6.0), &sites, 1);
    close("T8 second V_C(1)", v, -0.6833307864, 1e-10);
    close("T8 second n(1)", n, 2.0777256853e-1, 1e-10);

    // the atoms exchanged and moved by lattice vectors
    let other = [site([-3.0, 9.0, 3.0], 0.0, 1), site([6.0, 0.0, -12.0], 0.0, 0)];
    let other = crystal(&atoms, &sc(6.0), &other, &precise(), None).unwrap();
    assert!((other.summary.mean - s.mean).abs() < 1e-13);
    assert!((other.spheres[1].step - result.spheres[0].step).abs() < 1e-13);
}

fn triclinic() -> ([[f64; 3]; 3], Vec<Site>, Vec<Atom>) {
    let cell = [[5.6, 0.0, 0.0], [1.3, 6.4, 0.0], [-0.9, 1.1, 7.3]];
    let place = |p: [f64; 3]| [0, 1, 2].map(|k| p[0] * cell[0][k] + p[1] * cell[1][k] + p[2] * cell[2][k]);
    let sites =
        vec![site([0.0; 3], 0.0, 0), site(place([0.45, 0.40, 0.50]), 0.0, 1), site(place([0.15, 0.52, 0.10]), 0.0, 2)];
    (cell, sites, [(11.0, 5.0), (4.0, 2.6), (6.0, 3.4)].map(|(z, gamma)| e(z, gamma).atom(STEP, 20.0)).to_vec())
}

#[test]
fn t8b_triclinic_cell() {
    let (cell, sites, atoms) = triclinic();
    let result = crystal(&atoms, &cell, &sites, &precise(), None).unwrap();
    for (sphere, radius) in result.spheres.iter().zip([1.349498887, 1.685402264, 1.475116681]) {
        close("T8b radius", sphere.radius, radius, 1e-9);
    }
    let s = result.summary;
    close("T8b V_C,I", s.coulomb, -0.014122833593, 1e-10);
    close("T8b n_I", s.density, 0.008303599097, 1e-11);
    close("T8b mean V_x", s.mean - s.coulomb, -0.165232731, 1e-9);
    // a cell with other vectors and all atoms in other cells
    let [a, b, c] = cell;
    let sum = |x: [f64; 3], f: f64, y: [f64; 3]| [0, 1, 2].map(|k| x[k] + f * y[k]);
    let skew = [sum(a, 1.0, b), sum(b, -2.0, sum(a, 1.0, b)), sum(c, 3.0, a)];
    let moved: Vec<Site> = (0..3)
        .rev()
        .map(|i| {
            let s = sites[i];
            site(sum(sum(s.position, i as f64 - 3.0, b), 2.0, c), 0.0, s.kind)
        })
        .collect();
    let other = crystal(&atoms, &skew, &moved, &precise(), None).unwrap();
    for i in 0..3 {
        assert!((other.spheres[2 - i].step - result.spheres[i].step).abs() < 1e-12);
    }
    assert!((other.summary.mean - s.mean).abs() < 1e-12 && (other.summary.volume - s.volume).abs() < 1e-11);
}

#[test]
fn t9_rock_salt() {
    let atoms = [ion(11.0, 10.0, 6.0).atom(STEP, 14.0), ion(17.0, 18.0, 4.0).atom(STEP, 16.0)];
    let sites = [site([0.0; 3], 2.2, 0), site([5.0, 0.0, 0.0], 2.8, 1)];
    let result = crystal(&atoms, &fcc(10.0), &sites, &precise(), None).unwrap();
    close("T9 V_C,I", result.summary.coulomb, -0.020413983721, 1e-10);
    for (i, expected) in [(0, -0.301277512433), (1, 0.218587614159)] {
        let [v, _] = at(1.5, &atoms, &fcc(10.0), &sites, i);
        close("T9 V_C(1.5) - V_C,I", v - result.summary.coulomb, expected, 2e-10);
        let curves = result.curves(i);
        close("T9 r V at the first radius", curves.r[0] * curves.v[0], -result.spheres[i].charge, 1e-3);
    }
    // moving everything changes nothing
    let moved = [site([1.0, 2.0, 3.0], 2.2, 0), site([1.0, 7.0, 3.0], 2.8, 1)];
    let moved = crystal(&atoms, &fcc(10.0), &moved, &precise(), None).unwrap();
    assert!((moved.summary.mean - result.summary.mean).abs() < 1e-12);
    assert!((moved.spheres[0].step - result.spheres[0].step).abs() < 1e-12);
}

fn layers(a: f64, distance: f64, count: usize, shifted: bool, radius: f64) -> ([[f64; 3]; 2], Vec<Site>) {
    let place = |k: usize| {
        let x = if shifted && k % 2 == 1 { a / 2.0 } else { 0.0 };
        site([x, x, distance * k as f64], radius, 0)
    };
    ([[a, 0.0, 0.0], [0.0, a, 0.0]], (0..count).map(place).collect())
}

#[test]
fn t10_simple_cubic_slab() {
    let atoms = [g(2.0, 0.5).atom(STEP, 14.0)];
    let bulk = crystal(&atoms, &sc(5.0), &[site([0.0; 3], 2.5, 0)], &precise(), None).unwrap();
    close("T10 bulk", bulk.summary.mean, -0.134131520050, 1e-10);
    let slab = |count, constant| {
        let (cell, sites) = layers(5.0, 5.0, count, false, 0.0);
        crystal(&atoms, &cell, &sites, &CrystalOptions { slab: constant, ..precise() }, Some(&bulk))
    };
    for (count, expected) in [(1, -0.129366556751), (2, -0.131749038), (3, -0.132543198951), (5, -0.133178527)] {
        let result = slab(count, SlabConstant::Planes).unwrap();
        close(&format!("T10 S3, {count} layers"), result.summary.mean, expected, 6e-10);
        assert_eq!(has(&result, Warning::PlanesOfThickSlab), count > 1);
    }
    let result = slab(5, SlabConstant::Bulk).unwrap();
    close("T10 V_C(R) at the surface", result.spheres[0].coulomb, -0.011539, 1e-6);
    close("T10 V_C(R) in the middle", result.spheres[2].coulomb, -0.011860100302, 1e-10);
    assert!(result.summary.mean == bulk.summary.mean && result.summary.slab_error < 1e-10);
    assert_eq!(result.spheres.iter().map(|s| s.same_as).collect::<Vec<_>>(), [0, 1, 1, 1, 0]);
    // the inner sphere is the one of the bulk
    let (a, b) = (bulk.curves(0), result.curves(2));
    let worst = (0..600).map(|k| a.r[k] * (a.v[k] - b.v[k]).abs()).fold(0.0, f64::max);
    println!("T10 middle of the slab against the bulk: r V {worst:.1e}");
    assert!(worst < 1e-10);
}

#[test]
fn t10b_close_packed_slab() {
    let atoms = [m13().atom(STEP, 30.0)];
    let a = 7.65;
    let bulk = crystal(&atoms, &fcc(a), &[site([0.0; 3], 0.0, 0)], &precise(), None).unwrap();
    let slab = |count, constant| {
        let (cell, sites) = layers(a / 2.0_f64.sqrt(), a / 2.0, count, true, 0.0);
        crystal(&atoms, &cell, &sites, &CrystalOptions { slab: constant, ..precise() }, Some(&bulk))
    };
    for (count, planes) in [(1, -0.344409), (3, -0.433110), (5, -0.467516)] {
        close(
            &format!("T10b S3, {count} layers"),
            slab(count, SlabConstant::Planes).unwrap().summary.mean,
            planes,
            1e-6,
        );
    }
    let s = slab(5, SlabConstant::Bulk).unwrap();
    close("T10b V_C(R) at the surface", s.spheres[0].coulomb, -0.245942, 1e-6);
    close(
        "T10b Coulomb difference of the surface atom",
        s.spheres[0].coulomb - bulk.spheres[0].coulomb,
        0.045606,
        1e-6,
    );
    close("T10b the same with exchange", s.spheres[0].step - bulk.spheres[0].step, 0.065316, 1e-6);
    assert_eq!(s.summary.warnings, 0);
    // The atom in the middle of three layers has two layers less than in the bulk. This is not the
    // Coulomb part alone, 0.000766 (second look, finding 3), and one layer cannot be compared with another one.
    let three = slab(3, SlabConstant::Bulk).unwrap();
    close("T10b potential in the middle of 3 layers", three.summary.slab_error, 0.001310, 1e-6);
    assert!(has(&three, Warning::SlabNotBulk) && has(&three, Warning::ThinSlab));
    // Without an atom below the surface nothing shows that the bulk is the right one.
    for count in [1, 2] {
        assert_eq!(slab(count, SlabConstant::Bulk).unwrap_err().error, Error::Bulk);
    }
}

/// T11: a density which is almost constant, and almost no spheres. Both limits of the exchange.
/// Exchange energy of an electron with the wave number k in a gas with the density n. It is
/// -2 kF/pi F(k/kF) with F(x) = 1/2 + (1 - x^2)/(4 x) ln|(1 + x)/(1 - x)|.
fn exchange_for_wave_number(k: f64, density: f64) -> f64 {
    let fermi = (3.0 * PI * PI * density).cbrt();
    if fermi == 0.0 {
        return 0.0;
    }
    let x = (k / fermi).abs();
    // F(x) = 1 - S(x^2) for x < 1 and S(1/x^2) for x > 1, S(z) = sum of z^m/(4 m^2 - 1)
    let series = |z: f64| {
        let (mut power, mut sum) = (1.0, 0.0);
        for m in 1..=12 {
            power *= z;
            sum += power / (4 * m * m - 1) as f64;
        }
        sum
    };
    let f = if x < 0.1 {
        1.0 - series(x * x)
    } else if x > 10.0 {
        series(1.0 / (x * x))
    } else if x == 1.0 {
        0.5
    } else {
        0.5 + (1.0 - x * x) / (4.0 * x) * ((1.0 + x) / (1.0 - x)).abs().ln()
    };
    -2.0 * fermi / PI * f
}

#[test]
fn t11_exchange() {
    let atoms = [g(2.0, 0.09).atom(STEP, 30.0)];
    let options = CrystalOptions { max_error: 1e-8, first_radius: 1e-5, ..precise() };
    let result = crystal(&atoms, &sc(5.0), &[site([0.0; 3], 0.01, 0)], &options, None).unwrap();
    let mean = result.summary.mean - result.summary.coulomb;
    close("T11 mean V_x", mean, -0.248114574650, 1e-8);
    close("T11 mean V_x, formula of second order", mean, -0.248114570241, 1.5e-8);

    let n: f64 = 0.03;
    let fermi = (3.0 * PI * PI * n).cbrt();
    close("T11 V_x = Sigma_x(k_F)", exchange(2.0 / 3.0, n), -0.305983174195, 1e-12);
    close("Sigma_x at k_F", exchange_for_wave_number(fermi, n), -fermi / PI, 1e-14);
    close("Sigma_x at k = 0", exchange_for_wave_number(0.0, n), -2.0 * fermi / PI, 1e-15);
    close("T11 Sigma_x(4)", exchange_for_wave_number(4.0, n), -0.011920530143, 1e-12);
    close(
        "fast electrons, Sigma_x k^2/(2 pi n)",
        exchange_for_wave_number(1e6, n) * 1e12 / (2.0 * PI * n),
        -1.0,
        1e-11,
    );
    assert!(exchange(1.0, 0.0) == 0.0 && exchange_for_wave_number(1.0, 0.0) == 0.0);
    for x in [0.1, 1.0, 10.0] {
        let [below, above] = [x * (1.0 - 1e-9), x * (1.0 + 1e-9)].map(|x| exchange_for_wave_number(x * fermi, n));
        assert!((below - above).abs() < 1e-7, "jump at {x}: {below} {above}");
    }
    // Slater: the average over all electrons of the gas
    let steps = 20_000;
    let mean = (0..steps)
        .map(|i| {
            let x = (i as f64 + 0.5) / steps as f64;
            3.0 * x * x / steps as f64 * exchange_for_wave_number(x * fermi, n)
        })
        .sum::<f64>();
    close("average over the gas", mean, exchange(1.0, n), 1e-8);
}

fn empty() -> Atom {
    Atom::new(&logarithmic(1e-3, 0.1, 5.0), &vec![0.0; 87], 0.0, 0.0).unwrap()
}

/// Volume which two spheres have in common.
fn lens(a: f64, b: f64, d: f64) -> f64 {
    PI * (a + b - d).powi(2) * (d * d + 2.0 * d * (a + b) - 3.0 * (a - b).powi(2)) / (12.0 * d)
}

#[test]
fn t12_overlapping_spheres() {
    let ball = |r: f64| 4.0 * PI / 3.0 * r.powi(3);
    let a = 2.5;
    let bcc = [[-a, a, a], [a, -a, a], [a, a, -a]];
    let radius = 1.12 * 5.0 * 3.0_f64.sqrt() / 4.0;
    let options = CrystalOptions { allow_overlap: true, max_error: 1e-8, ..CrystalOptions::default() };
    let run =
        |cell: &[[f64; 3]], sites: &[Site], options: &CrystalOptions| crystal(&[empty()], cell, sites, options, None);
    let result = run(&bcc, &[site([0.0; 3], radius, 0)], &options).unwrap();
    close("T12 bcc, 12 % too large", result.summary.volume, 6.741993744076, 1e-10);
    assert!(has(&result, Warning::Overlap));
    let two = [site([0.0; 3], 2.2, 0), site([3.0; 3], 3.15, 0)];
    let result = run(&sc(6.0), &two, &options).unwrap();
    let exact = 216.0 - ball(2.2) - ball(3.15) + 8.0 * lens(2.2, 3.15, 27.0_f64.sqrt()) + 3.0 * lens(3.15, 3.15, 6.0);
    close("T12 CsCl, two radii", result.summary.volume, exact, 1e-8);
    let fault = run(&sc(6.0), &two, &CrystalOptions { allow_overlap: false, ..options }).unwrap_err();
    assert!(fault.error == Error::Overlap && (fault.value - (5.35 - 27.0_f64.sqrt())).abs() < 1e-12);
    assert_eq!(fault.which, [0, 1]);

    // T16: the constant for other radii of crystal T6. With overlap the numbers are from
    // check_step2.py with 24 points instead of 8.
    for (factor, mean, step) in [
        (0.8, -0.600216383, -0.124676351),
        (0.9, -0.573971852, -0.062989604),
        (1.05, -0.52836921005, -0.04989552413),
        (1.1, -0.50819173010, -0.06607045321),
        (1.15, -0.48249015885, -0.09434928343),
    ] {
        let sites = [site([0.0; 3], factor * 7.65 / 8.0_f64.sqrt(), 0)];
        let result = t6(&fcc(7.65), &sites, &CrystalOptions { allow_overlap: true, max_error: 1e-7, ..precise() });
        close(&format!("T16 V_I, radius {factor}"), result.summary.mean, mean, 1e-9);
        close(&format!("T16 step, radius {factor}"), result.spheres[0].step, step, 1e-9);
    }
}

/// From the crystal to the phases. The other way to the same phases: the potential from closed
/// formulas and the constant of the specification, on another mesh.
#[test]
fn phases_of_a_crystal() {
    let model = m13();
    let result = t6(&fcc(7.65), &[site([0.0; 3], 0.0, 0)], &CrystalOptions::default());
    let radius = 7.65 / 8.0_f64.sqrt();
    let mut neighbours = vec![];
    for (i, j, k) in (-6..=6).flat_map(|i| (-6..=6).flat_map(move |j| (-6..=6).map(move |k| (i, j, k)))) {
        let d = 7.65 / 2.0 * f64::from(i * i + j * j + k * k).sqrt();
        if (i + j + k) % 2 == 0 && d > 0.0 && d < 20.0 {
            neighbours.push(d);
        }
    }
    let potential = |r: f64| {
        let (mut v, mut n) = (model.potential(r), model.density(r));
        for d in &neighbours {
            v -= 4.0 * PI * (model.j(2, d - r) - model.j(2, d + r)) / (2.0 * r * d);
            n += (model.j(0, d - r) - model.j(0, d + r)) / (2.0 * r * d);
        }
        v - (3.0 * n / PI).cbrt() + 0.546582801064
    };
    let mesh: Vec<f64> = (1..=900).map(|i| 1.02 * radius * (i as f64 / 900.0).powf(2.5)).collect();
    let v: Vec<f64> = mesh.iter().map(|r| potential(*r)).collect();
    let direct = Potential::new(&mesh, &v, 13.0, radius, false).unwrap();
    let inside = result.potential(0).unwrap();
    // T25: 100 eV in the vacuum are 114.8733 eV above the constant
    let ev = 27.211386246;
    close("T25 energy above the constant in eV", ev * result.energy(100.0 / ev), 114.8733, 1e-4);
    let energies = [20.0, 100.0, 600.0].map(|e| result.energy(e / ev));
    let (a, b) =
        (phases(&inside, &energies, 8, &Options::default()), phases(&direct, &energies, 8, &Options::default()));
    let mut worst = 0.0_f64;
    for (a, b) in a.unwrap().iter().zip(&b.unwrap()) {
        let change = (a.up - b.up).abs().max((a.down - b.down).abs());
        worst = worst.max(change);
        assert!(change < a.mesh_error + b.mesh_error + 1e-6, "{a:?} {b:?}");
    }
    println!("phases at 20, 100 and 600 eV, l = 0 to 8, two ways: largest difference {worst:.1e} rad");
    assert!(worst < 1e-6);

    // wrong units or signs do not pass
    let curves = result.curves(0);
    for factor in [2.0, 0.5, -1.0, 27.211386] {
        let wrong: Vec<f64> = curves.v.iter().map(|v| factor * v).collect();
        assert_eq!(Potential::new(curves.r, &wrong, 13.0, radius, false).unwrap_err(), Error::Charge);
    }
}

/// Ions, atoms with other atoms, empty spheres and heavy atoms are all accepted by the solver.
#[test]
fn all_kinds_of_spheres_have_phases() {
    let empty = Atom::new(&[1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0], &[0.0; 7], 0.0, 0.0).unwrap();
    let atoms = [ion(11.0, 10.0, 6.0).atom(0.0125, 14.0), ion(17.0, 18.0, 4.0).atom(0.0125, 16.0), empty];
    let sites = [site([0.0; 3], 2.2, 0), site([5.0, 0.0, 0.0], 2.8, 1), site([2.5; 3], 1.5, 2)];
    let salt = crystal(&atoms, &fcc(10.0), &sites, &CrystalOptions::default(), None).unwrap();
    let heavy = [m79().atom(0.0125, 25.0), models::shells(1.0, &[(1.0, 1, 1.0)]).atom(0.0125, 25.0)];
    let sites = [site([0.0; 3], 0.0, 0), site([4.5, 0.0, 0.0], 0.0, 1)];
    let heavy = crystal(&heavy, &fcc(9.0), &sites, &CrystalOptions::default(), None).unwrap();
    for result in [salt, heavy] {
        for (i, sphere) in result.spheres.iter().enumerate() {
            let table = phases(&result.potential(i).unwrap(), &[1.0, 4.0], 6, &Options::default()).unwrap();
            let mesh_error = table.iter().map(|p| p.mesh_error).fold(0.0, f64::max);
            println!("Z = {}: l = 0 at 4 Hartree {:.6}, mesh error {mesh_error:.1e}", sphere.charge, table[7].up);
            assert!(mesh_error < 1e-4);
        }
    }
}
