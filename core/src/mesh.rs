//! Radii with equal steps of ln r for a free atom, and integrals over them.

#[derive(Clone)]
pub(crate) struct Mesh {
    pub r: Vec<f64>,
    /// Step of ln r.
    pub step: f64,
    /// Index of the radius of the Watson sphere, which is always a point of the mesh.
    pub sphere: usize,
}

/// Integral of the polynomial through 8 equidistant points over the interval in their middle.
const WEIGHTS: [f64; 4] = [-191.0 / 120960.0, 1879.0 / 120960.0, -9531.0 / 120960.0, 68323.0 / 120960.0];

impl Mesh {
    /// Radii from `first` or a little less to `last`, `step` or a little less apart. The number of intervals up
    /// to the sphere and to the end is even, so that [`half`](Self::half) has the same sphere and ends.
    pub fn new(first: f64, step: f64, last: f64, sphere: Option<f64>) -> Self {
        let intervals = |length: f64, step: f64| 2.0 * (length / (2.0 * step)).ceil();
        let radius = sphere.unwrap_or(first);
        let length = libm::log(last / radius);
        let above = intervals(length, step);
        let step = length / above;
        let below = intervals(libm::log(radius / first), step);
        let r = (0..=(below + above) as usize).map(|i| radius * libm::exp(step * (i as f64 - below))).collect();
        Mesh { r, step, sphere: below as usize }
    }

    /// Every second point.
    pub fn half(&self) -> Self {
        Mesh { r: self.r.iter().step_by(2).copied().collect(), step: 2.0 * self.step, sphere: self.sphere / 2 }
    }

    /// Integral of f over r from 0 to the end. f is proportional to r^power below the first point and
    /// vanishes smoothly at the end, so the plain sum has an error smaller than any power of the step.
    pub fn integral(&self, power: f64, f: impl Fn(usize) -> f64) -> f64 {
        let sum: f64 = self.r.iter().enumerate().map(|(i, r)| f(i) * r).sum();
        let first = f(0) * self.r[0];
        self.step * (sum - 0.5 * first) + first / (power + 1.0)
    }

    /// Integral of f over r from the first point to each point.
    pub fn running(&self, f: impl Fn(usize) -> f64) -> Vec<f64> {
        running(&self.r.iter().enumerate().map(|(i, r)| f(i) * r * self.step).collect::<Vec<f64>>())
    }

    /// Integral of f over r from each point to the last one, added from outside.
    pub fn outside(&self, f: impl Fn(usize) -> f64) -> Vec<f64> {
        let values = self.r.iter().enumerate().rev().map(|(i, r)| f(i) * r * self.step);
        let mut sums = running(&values.collect::<Vec<f64>>());
        sums.reverse();
        sums
    }
}

/// Integral from the first value to each value w, with the distance 1 between them.
fn running(w: &[f64]) -> Vec<f64> {
    let mut sum = 0.0;
    let interval = |i: usize| {
        if i >= 4 && i + 3 < w.len() {
            (0..4).map(|k| WEIGHTS[k] * (w[i - 4 + k] + w[i + 3 - k])).sum()
        } else {
            0.5 * (w[i.max(1) - 1] + w[i])
        }
    };
    let add = |i| {
        sum += if i == 0 { 0.0 } else { interval(i) };
        sum
    };
    (0..w.len()).map(add).collect()
}
