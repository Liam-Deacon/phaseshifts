//! Is `mesh_error` honest? Random smooth potentials on random meshes, compared with the same
//! potential on a very fine mesh. Prints the distribution of real error / reported error.
use phaseshifts_core::{phases, Options, Potential};
use std::f64::consts::PI;

struct Random(u64);

impl Random {
    /// xorshift generator
    fn between(&mut self, low: f64, high: f64) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        low + (high - low) * (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

/// Largest error of both phases for one l: real, and reported by the coarse mesh. `None` if the
/// first radius is so large that the mesh is refused.
fn errors(r: &[f64], v: &dyn Fn(f64) -> f64, charge: f64, radius: f64, energy: f64, l: usize) -> Option<[f64; 2]> {
    let on = |r: &[f64]| {
        let v: Vec<f64> = r.iter().map(|r| v(*r)).collect();
        let potential = Potential::new(r, &v, charge, radius, true).ok()?;
        Some(phases(&potential, &[energy], l, &Options::default()).unwrap()[l])
    };
    let fine: Vec<f64> = (1..=2500).map(|i| radius * (i as f64 / 2500.0).powf(1.5)).collect();
    let (coarse, exact) = (on(r)?, on(&fine)?);
    let apart = |d: f64| (d - PI * (d / PI).round()).abs();
    Some([apart(coarse.up - exact.up).max(apart(coarse.down - exact.down)), coarse.mesh_error + coarse.error])
}

/// 200 sums of two cosines and 200 screened Coulomb potentials. `resolved`: the shortest wave
/// of the cosines has at least about 4 mesh points. Returns the sorted ratios.
fn ratios(fewest: usize, most: usize, resolved: bool) -> Vec<f64> {
    let mut random = Random(77 + most as u64);
    let mut ratios = vec![];
    while ratios.len() < 400 {
        let n = random.between(fewest as f64, most as f64 + 1.0) as usize;
        let kind = random.between(0.0, 4.0) as usize;
        let last = 2.5;
        let r: Vec<f64> = (0..n)
            .map(|k| match (kind, k as f64, n as f64) {
                (0, k, n) => 0.001 + (last - 0.001) * k / (n - 1.0),
                (1, k, n) => last * (k + 1.0) / n,
                (2, k, n) => last * ((k + 1.0) / n).powi(2),
                (_, k, n) => last * 0.02_f64.powf(1.0 - k / (n - 1.0)),
            })
            .collect();
        let inner = r[random.between(0.3 * n as f64, n as f64) as usize];
        let radius = match random.between(0.0, 10.0) as usize {
            0..=3 => last,
            4 | 5 => random.between(r[n / 2], last),
            6 | 7 => inner * (1.0 + 1e-15), // the last piece is extremely short
            _ => last + (last - r[n - 2]) * random.between(0.0, 1.0),
        };
        let (a, b, f, g) =
            (random.between(-4.0, 4.0), random.between(-4.0, 4.0), random.between(0.0, 4.0), random.between(0.0, 4.0));
        let (z, size, shift) = (random.between(1.0, 30.0), random.between(0.3, 1.5), random.between(-1.0, 1.0));
        let (energy, l) = (0.3 * 33_f64.powf(random.between(0.0, 1.0)), random.between(0.0, 9.0) as usize);
        let widest = r.windows(2).map(|r| r[1] - r[0]).fold(0.0, f64::max);
        let result = if ratios.len() % 2 == 0 {
            if resolved && f.max(g) * widest > 1.5 {
                continue;
            }
            errors(&r, &|r| a * (f * r).cos() + b * (g * r).cos(), 0.0, radius, energy, l)
        } else {
            errors(&r, &|r| -z / r * (-r / size).exp() + shift, z, radius, energy, l)
        };
        if let Some([real, reported]) = result {
            ratios.push(real / reported);
        }
    }
    ratios.sort_by(f64::total_cmp);
    ratios
}

#[test]
fn distribution_for_random_smooth_potentials() {
    for resolved in [false, true] {
        println!(
            "{} real error/mesh_error: median, 90 %, 98 %, largest, part above 1",
            if resolved { "at least 4 points for each wave," } else { "any wave," }
        );
        for (fewest, most) in [(7, 10), (11, 16), (17, 40), (41, 150)] {
            let x = ratios(fewest, most, resolved);
            let above = x.iter().filter(|x| **x > 1.0).count() as f64 / x.len() as f64;
            let [median, most_90, most_98, largest] = [200, 360, 392, 399].map(|i| x[i]);
            println!(
                "  {fewest:2} to {most:3} points: {median:.3} {most_90:.2} {most_98:.2} {largest:.2} {:.1} %",
                100.0 * above
            );
            if resolved {
                assert!(above < 0.02 && largest < 3.0 && median > 0.015);
            }
        }
    }
}

#[test]
fn single_cases_from_the_review() {
    let line = |n: usize, last: f64| -> Vec<f64> {
        (0..n).map(|k| 0.001 + (last - 0.001) * k as f64 / (n - 1) as f64).collect()
    };
    let cube: Vec<f64> = (1..=8).map(|k| 0.25 * k as f64).collect();
    let cases = [
        (
            "two cosines",
            errors(&line(7, 2.5), &|r| -3.413 * (1.981 * r).cos() - 2.596 * (1.717 * r).cos(), 0.0, 2.5, 2.672678, 6),
        ),
        ("r^3, R at the first point", errors(&cube, &|r| r * r * r, 0.0, 0.25000000000000006, 1.0, 0)),
        ("beyond the mesh", errors(&line(12, 2.3), &|r| 3.0 * (3.0 * r).cos(), 0.0, 2.5, 1.47, 6)),
    ];
    for (name, result) in cases {
        let [real, reported] = result.unwrap();
        println!("{name}: real {real:.1e}, reported {reported:.1e}");
        assert!(real < reported && reported < 200.0 * real);
    }
}
