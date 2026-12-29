//! Random meshes, charges, potentials and energies, one third of them without physical sense:
//! there is an error or finite numbers, and the reported numerical error is large enough.
use phaseshifts_core::{phases, Options, Potential};
use std::collections::BTreeMap;
use std::f64::consts::PI;

struct Random(u64);

impl Random {
    /// 0 to 1, xorshift generator
    fn unit(&mut self) -> f64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
    fn between(&mut self, low: f64, high: f64) -> f64 {
        low * (high / low).powf(self.unit())
    }
}

#[test]
fn random_input_gives_finite_numbers_or_errors() {
    let mut random = Random(0x1234567);
    let (mut good, mut errors, mut worst) = (0, BTreeMap::new(), 0.0_f64);
    for case in 0..800 {
        let wild = case % 3 == 0;
        let points = 7 + (300.0 * random.unit()) as usize;
        let (kind, step) = (case % 7, random.between(0.001, 0.5));
        let mut r = vec![random.between(1e-7, 0.3)];
        while r.len() < points {
            let last = r[r.len() - 1];
            r.push(match kind {
                0..=2 => last * (1.0 + step),
                3 | 4 => last + 0.1 * step,
                _ => last + random.between(1e-6, 0.1),
            });
        }
        let charge = if random.unit() < 0.3 { 0.0 } else { (240.0 * random.unit() - 120.0).round() };
        let (a, depth) = (random.between(0.05, 2.0), random.between(1e-3, if wild { 1e15 } else { 50.0 }));
        let constant = depth * (random.unit() - 0.5);
        let mut noise = || if wild { (random.unit() - 0.5) * random.between(1e-9, 1e9) } else { 0.0 };
        let v: Vec<f64> = r.iter().map(|r| -charge / r * (-r / a).exp() + constant + noise()).collect();
        let radius = r[0] + (r[points - 1] - r[0]) * 1.02 * random.unit();
        let (low, high, highest_l) = if wild { (1e-12, 1e6, 100.0) } else { (1e-3, 60.0, 25.0) };
        let energies = [random.between(low, high), random.between(low, high)];
        let l_max = (highest_l * random.unit()) as usize;

        let solve = |tolerance| {
            let potential = Potential::new(&r, &v, charge, radius, true)?;
            phases(&potential, &energies, l_max, &Options { tolerance, ..Options::default() })
        };
        match (solve(1e-9), solve(1e-13)) {
            (Ok(rough), Ok(exact)) => {
                good += 1;
                for (a, b) in rough.iter().zip(&exact) {
                    let numbers = [a.up, a.down, a.mean, a.coherence, a.error, a.mesh_error];
                    assert!(numbers.iter().all(|x| x.is_finite()), "case {case}: {a:?}");
                    // the limit is only of first order
                    if a.error < 0.1 {
                        for (x, y) in [(a.up, b.up), (a.down, b.down), (a.mean, b.mean)] {
                            let change = (x - y - PI * ((x - y) / PI).round()).abs();
                            worst = worst.max(change / (a.error + b.error));
                        }
                    }
                }
            }
            (Err(e), _) | (_, Err(e)) => *errors.entry(e as i32).or_insert(0) += 1,
        }
    }
    println!("random input: {good} with result, status codes {errors:?}, largest ratio of change and reported error {worst:.2}");
    assert!(good > 400 && errors.len() >= 4);
    assert!(worst < 1.0);
}
