//! Density and Coulomb potential of a free atom from a table, and their averages over spheres
//! around other places.
//!
//! Everything follows from the integrals
//!
//! ```text
//! J_k(x) = integral from x to infinity of t (t - x)^k/k! n(t) dt,   J_k' = -J_(k-1)
//! ```
//!
//! v(r) = -4 pi J_1(r)/r is the potential energy of an electron in the neutral atom. The average
//! of a function f over a sphere with the radius r whose centre is at the distance d is
//! (F(d - r) - F(d + r))/(2 r d) with F' = -s f(s). So F is J_0 for n and -4 pi J_2 for v.

use crate::error::Fault;
use crate::exchange::exchange;
use crate::gauss::Rule;
use crate::spline::{spline, Cubic};
use crate::Error;
use std::f64::consts::PI;

const FOUR_PI: f64 = 4.0 * PI;
/// Moments: integrals of t^m n for m = 1 to 5.
const MOMENTS: usize = 5;
const BOHR_IN_ANGSTROM: f64 = 0.529177210544;
/// Largest number of electrons which can be cut off at the end of a table because of its noise.
const NOISE: f64 = 1e-5;

/// A kind of free atom: nuclear charge, number of electrons and spherical density.
#[derive(Clone, Debug)]
pub struct Atom {
    pub(crate) charge: f64,
    pub(crate) electrons: f64,
    pub(crate) table: Table,
    /// The same from every second point of the table, to estimate the error.
    pub(crate) coarse: Table,
    /// Electrons which were missing in the table before it was scaled.
    pub(crate) missing: f64,
    /// Electrons, counted with absolute values, in the end of the table which was not used.
    pub(crate) cut: f64,
    /// Possible error of the potential in Hartree, because the density is taken as constant below
    /// the first radius.
    pub(crate) core: f64,
}

#[derive(Clone, Debug, Default)]
pub(crate) struct Table {
    /// Knots ln r.
    x: Vec<f64>,
    pieces: Vec<Interval>,
    /// Last knot at or before equal steps of ln r, to find an interval.
    start: Vec<u32>,
    pub first: f64,
    pub last: f64,
    /// Density below the first and at the last radius, and decay beyond: n exp(-decay (r - last)).
    inner: f64,
    outer: f64,
    decay: f64,
}

/// Functions of s = ln r - x between two knots.
#[derive(Clone, Copy, Debug)]
struct Interval {
    /// ln n
    log: Cubic,
    /// Integral of t^m n from x to infinity, and the coefficients of what must be subtracted.
    moments: [[f64; 5]; MOMENTS],
}

impl Atom {
    /// `r`: at least 7 radii in Bohr, larger than 0 and increasing, for example logarithmic with
    /// steps of 0.0125. `density`: electrons per cubic Bohr, not multiplied with r^2 or
    /// 4 pi r^2. `charge`: nuclear charge. `electrons`: number of electrons, equal to the charge
    /// for a neutral atom. The density is scaled to exactly this number.
    ///
    /// Programs for free atoms write noise far outside. The table ends before the first value
    /// which is not positive, and where the density falls (also with every second point), if not more
    /// than 1e-5 electrons are beyond.
    /// An empty sphere has the charge 0, no electrons and zeros as density.
    pub fn new(r: &[f64], density: &[f64], charge: f64, electrons: f64) -> Result<Self, Fault> {
        if r.len() < 7 || density.len() != r.len() {
            return Err(Error::Length.into());
        }
        if !r.iter().chain(density).all(|x| x.is_finite()) {
            return Err(Error::NotFinite.into());
        }
        if !(r[0] > 0.0 && r.windows(2).all(|r| r[0] < r[1])) {
            return Err(Error::MeshNotIncreasing.into());
        }
        if !(charge.is_finite() && charge >= 0.0 && electrons.is_finite() && electrons >= 0.0) {
            return Err(Error::Electrons.into());
        }
        if electrons == 0.0 && density.iter().all(|n| *n == 0.0) {
            let empty = Table::default();
            return Ok(Atom {
                charge,
                electrons,
                table: empty.clone(),
                coarse: empty,
                missing: 0.0,
                cut: 0.0,
                core: 0.0,
            });
        }
        let shell = |i: usize| FOUR_PI * r[i] * r[i] * density[i].abs() * (r[i] - r[i.max(1) - 1]);
        let mut end = density.iter().position(|n| !(*n > 0.0)).unwrap_or(r.len());
        let mut cut: f64 = (end..r.len()).map(shell).sum();
        let falls = |end: usize| {
            let (r, density) = (&r[..end], &density[..end]);
            decay(r, density).is_some() && decay(&every_second(r), &every_second(density)).is_some()
        };
        while end > 7 && cut + shell(end - 1) <= NOISE && !falls(end) {
            end -= 1;
            cut += shell(end);
        }
        if end < 7 || !(cut <= NOISE) {
            return Err(Error::Density.into());
        }
        let (r, density) = (&r[..end], &density[..end]);
        let mut table = Table::new(r, density)?;
        let counted = FOUR_PI * table.j::<2>(0.0)[1];
        if !((counted - electrons).abs() <= 1e-2) {
            return Err(Fault::new(wrong_number(r, density, counted, electrons), counted));
        }
        if electrons == 0.0 {
            return Err(Fault::new(Error::Electrons, counted));
        }
        let mut coarse = Table::new(&every_second(r), &every_second(density))?;
        coarse.scale(electrons / (FOUR_PI * coarse.j::<2>(0.0)[1]));
        table.scale(electrons / counted);

        // A linear change of n below the first radius changes the potential by this.
        let inside = FOUR_PI / 3.0 * r[0] * r[0] * r[0] * density[0];
        let core = 0.5 * inside * (libm::log(density[1] / density[0]) / (r[1] - r[0])).abs();
        Ok(Atom { charge, electrons, table, coarse, missing: electrons - counted, cut, core })
    }

    /// Density of the free atom at the distance r > 0.
    pub fn density(&self, r: f64) -> f64 {
        self.table.density(r)
    }

    /// Potential energy of an electron in the Coulomb potential of the free atom or ion.
    pub fn potential(&self, r: f64) -> f64 {
        self.table.potential(r) - (self.charge - self.electrons) / r
    }

    /// Largest change of the potential beyond the radius `from`, because the density was scaled to the
    /// right number of electrons: the lost ones may have been far outside. The potential of the added
    /// ones falls with the radius.
    pub(crate) fn scaled(&self, from: f64) -> f64 {
        let all = if from > 0.0 {
            self.electrons / from + self.table.potential(from)
        } else {
            FOUR_PI * self.table.j::<1>(0.0)[0]
        };
        (self.missing.abs() + self.cut) * all / self.electrons.max(1e-300)
    }

    /// Effect of the rounding of the table on the potential between two radii. It is largest in the
    /// exchange part, and with a small alpha the Coulomb part changes less than with 2/3. Every second
    /// point is compared with the interpolation of its neighbours. The difference of a smooth
    /// interpolation changes evenly from point to point, the one of rounded values does not, and its
    /// jumps are larger than itself.
    pub(crate) fn rounding(&self, alpha: f64, from: f64, to: f64) -> f64 {
        let alpha = alpha.max(2.0 / 3.0);
        let radii = self.table.x.iter().skip(1).step_by(2).map(|x| libm::exp(*x));
        let change = |r| exchange(alpha, self.table.density(r)) - exchange(alpha, self.coarse.density(r));
        let changes: Vec<f64> = radii.filter(|r| (from..=to).contains(r)).map(change).collect();
        let jumps = changes.windows(3).map(|x| x[0] - 2.0 * x[1] + x[2]);
        changes.iter().copied().chain(jumps).map(f64::abs).fold(0.0, f64::max)
    }

    /// Potential of the electrons at the nucleus, divided by its value in the statistical model
    /// of the atom. 0.55 (H) to 0.95 for atoms and ions, and 1/0.529 times more if radii and density
    /// are both in Angstrom, which does not change the number of electrons.
    pub(crate) fn compactness(&self) -> f64 {
        let nucleus = self.charge.max(1.0);
        FOUR_PI * self.table.j::<1>(0.0)[0] / (1.7937 * nucleus * libm::cbrt(nucleus))
    }
}

/// Decay of the density at the end of a table, from the last tenth of the radius, if it falls.
fn decay(r: &[f64], density: &[f64]) -> Option<f64> {
    let n = r.len();
    let before = r.iter().rposition(|x| *x <= 0.9 * r[n - 1]).unwrap_or(0).min(n - 2);
    let decay = libm::log(density[before] / density[n - 1]) / (r[n - 1] - r[before]);
    (decay * r[n - 1] > 1.0).then_some(decay)
}

/// The first of each two values, and the last one.
fn every_second(x: &[f64]) -> Vec<f64> {
    x.iter().enumerate().filter(|(i, _)| i % 2 == 0 || i + 1 == x.len()).map(|(_, x)| *x).collect()
}

/// The usual mistakes which change the number of electrons by a known factor.
fn wrong_number(r: &[f64], density: &[f64], counted: f64, electrons: f64) -> Error {
    let near = |x: f64| (x / electrons - 1.0).abs() < 0.02;
    let cube = BOHR_IN_ANGSTROM * BOHR_IN_ANGSTROM * BOHR_IN_ANGSTROM;
    if near(counted / cube) || near(counted * cube) {
        return Error::ElectronsAngstrom;
    }
    // the integral of the values themselves, for a table of 4 pi r^2 n or r^2 n
    let radial: f64 = (1..r.len()).map(|i| 0.5 * (density[i] + density[i - 1]) * (r[i] - r[i - 1])).sum();
    if near(radial) || near(FOUR_PI * radial) {
        return Error::ElectronsRadial;
    }
    Error::Electrons
}

impl Table {
    fn new(r: &[f64], density: &[f64]) -> Result<Self, Fault> {
        let n = r.len();
        let x: Vec<f64> = r.iter().map(|r| libm::log(*r)).collect();
        if !x.windows(2).all(|x| x[0] < x[1]) {
            return Err(Error::MeshNotIncreasing.into());
        }
        let (first, last, inner, outer) = (r[0], r[n - 1], density[0], density[n - 1]);
        let decay = decay(r, density).ok_or(Error::TableEnd)?;
        // Integral of t^m exp(-decay (t - last)) from the last radius to infinity.
        let mut tail = outer / decay;
        let mut power = density.to_vec();
        let log: Vec<f64> = density.iter().map(|n| libm::log(*n)).collect();
        let mut pieces: Vec<Interval> =
            spline(&x, &log).into_iter().map(|log| Interval { log, moments: [[0.0; 5]; MOMENTS] }).collect();
        let mut end = 1.0;
        #[allow(clippy::needless_range_loop)] // m is the inner index of the moments
        for m in 0..MOMENTS {
            end *= last;
            tail = (outer * end + (m + 1) as f64 * tail) / decay;
            power.iter_mut().zip(r).for_each(|(p, r)| *p *= if m == 0 { r * r } else { *r }); // r^(m + 2) n
            let mut sum = tail;
            for (i, [a, b, c, d]) in spline(&x, &power).into_iter().enumerate().rev() {
                let part = [a, b / 2.0, c / 3.0, d / 4.0];
                sum += cubic(part, x[i + 1] - x[i]) * (x[i + 1] - x[i]);
                pieces[i].moments[m] = [sum, part[0], part[1], part[2], part[3]];
            }
        }
        let mut start = vec![0; n];
        let mut i = 0;
        for (k, start) in start.iter_mut().enumerate() {
            while i + 2 < n && x[i + 1] <= x[0] + (x[n - 1] - x[0]) * k as f64 / n as f64 {
                i += 1;
            }
            *start = i as u32;
        }
        Ok(Table { x, pieces, start, first, last, inner, outer, decay })
    }

    fn scale(&mut self, factor: f64) {
        self.inner *= factor;
        self.outer *= factor;
        for piece in &mut self.pieces {
            piece.log[0] += libm::log(factor);
            piece.moments.iter_mut().flatten().for_each(|x| *x *= factor);
        }
    }

    /// Interval of ln r and the distance to its first knot, for r between the ends of the table.
    fn find(&self, r: f64) -> (&Interval, f64) {
        let x = libm::log(r);
        let n = self.x.len();
        let guess = (x - self.x[0]) / (self.x[n - 1] - self.x[0]) * n as f64;
        let mut i = self.start[(guess as usize).min(n - 1)] as usize;
        while i > 0 && self.x[i] > x {
            i -= 1;
        }
        while i + 2 < n && self.x[i + 1] <= x {
            i += 1;
        }
        (&self.pieces[i], x - self.x[i])
    }

    pub fn density(&self, r: f64) -> f64 {
        if self.x.is_empty() {
            0.0
        } else if r <= self.first {
            self.inner
        } else if r >= self.last {
            self.outer * libm::exp(-self.decay * (r - self.last))
        } else {
            let (piece, s) = self.find(r);
            libm::exp(cubic(piece.log, s))
        }
    }

    /// Derivative of ln n.
    fn log_slope(&self, r: f64) -> f64 {
        if self.x.is_empty() || r <= self.first {
            0.0
        } else if r >= self.last {
            -self.decay
        } else {
            let (Interval { log: [_, b, c, d], .. }, s) = self.find(r);
            (b + s * (2.0 * c + s * 3.0 * d)) / r
        }
    }

    /// Potential of the neutral atom, without a net charge.
    pub fn potential(&self, r: f64) -> f64 {
        -FOUR_PI * self.j::<2>(r)[1] / r
    }

    /// Potential of the neutral atom and density, for r > 0.
    pub fn both(&self, r: f64) -> [f64; 2] {
        if self.x.is_empty() || r <= self.first || r >= self.last {
            return [self.potential(r), self.density(r)];
        }
        let (piece, s) = self.find(r);
        let [first, second] = [0, 1].map(|m| {
            let [sum, a, b, c, d] = piece.moments[m];
            sum - s * cubic([a, b, c, d], s)
        });
        [-FOUR_PI * (second - r * first) / r, libm::exp(cubic(piece.log, s))]
    }

    /// J_0 to J_(K - 1), K is at most 5.
    pub fn j<const K: usize>(&self, r: f64) -> [f64; K] {
        let mut j = [0.0; K];
        if self.x.is_empty() {
            return j;
        }
        if r >= self.last {
            let mut factor = self.outer * libm::exp(-self.decay * (r - self.last)) / self.decay;
            for (k, j) in j.iter_mut().enumerate() {
                *j = factor * (r + (k + 1) as f64 / self.decay);
                factor /= self.decay;
            }
            return j;
        }
        let mut moments = [0.0; K];
        if r <= self.first {
            let (mut outside, mut inside) = (self.first, r);
            for (m, moment) in moments.iter_mut().enumerate() {
                outside *= self.first;
                inside *= r;
                *moment = self.pieces[0].moments[m][0] + self.inner * (outside - inside) / (m + 2) as f64;
            }
        } else {
            let (piece, s) = self.find(r);
            for (moment, [sum, a, b, c, d]) in moments.iter_mut().zip(piece.moments) {
                *moment = sum - s * cubic([a, b, c, d], s);
            }
        }
        let mut factorial = 1.0;
        for k in 0..K {
            // (t - r)^k/k! as a sum of powers of t
            factorial *= k.max(1) as f64;
            let mut factor = 1.0 / factorial;
            for i in 0..=k {
                j[k] += factor * moments[k - i];
                factor *= -r * (k - i) as f64 / (i + 1) as f64;
            }
        }
        j
    }

    /// Averages of the potential and the density over a sphere with the radius r, if the atom is
    /// at the distance d > r from its centre.
    pub fn average(&self, r: f64, d: f64, rule: &Rule) -> [f64; 2] {
        if r > NEAR * d {
            let ([n1, _, v1], [n2, _, v2]) = (self.j::<3>(d - r), self.j::<3>(d + r));
            return [-FOUR_PI * (v1 - v2) / (2.0 * r * d), (n1 - n2) / (2.0 * r * d)];
        }
        // Without a difference of almost equal numbers: average of (s/d) f(s) over s = d - r to
        // d + r. If f changes by many powers of ten in this range, it is too small to matter.
        let mut sum = [0.0; 2];
        for (x, weight) in rule {
            let s = d + r * (2.0 * x - 1.0);
            let [v, n] = self.both(s);
            sum[0] += weight * s / d * v;
            sum[1] += weight * s / d * n;
        }
        sum
    }

    /// Integrals of the potential and the density over a sphere with the radius r, if the atom is
    /// at the distance d > r from its centre, or at its centre (d = 0).
    pub fn sphere(&self, r: f64, d: f64) -> [f64; 2] {
        // F, G and H with G' = -F and H' = -G
        let functions = |x| {
            let [f, g, h, k, l] = self.j::<5>(x);
            [[-FOUR_PI * h, -FOUR_PI * k, -FOUR_PI * l], [f, g, h]]
        };
        if d == 0.0 {
            let (centre, surface) = (functions(0.0), functions(r));
            return [0, 1].map(|i| FOUR_PI * (centre[i][1] - surface[i][1] - r * surface[i][0]));
        }
        let (near, far) = (functions(d - r), functions(d + r));
        [0, 1].map(|i| 2.0 * PI / d * (r * (near[i][1] + far[i][1]) - near[i][2] + far[i][2]))
    }

    /// J_0(0), J_2(0) and J_3(0) of the part beyond the last radius, and the density there.
    pub fn tail(&self) -> [f64; 4] {
        if self.x.is_empty() {
            return [0.0; 4];
        }
        let mut moment = self.outer / self.decay;
        let mut end = 1.0;
        let moments = [1.0, 2.0, 3.0, 4.0].map(|m| {
            end *= self.last;
            moment = (self.outer * end + m * moment) / self.decay;
            moment
        });
        [moments[0], moments[2] / 2.0, moments[3] / 6.0, self.outer]
    }
}

/// Potential and density of a neutral atom on equal steps of r, for the very many points between
/// the spheres. Cubic polynomials with the right values and slopes at both ends of each step.
pub(crate) struct Grid {
    start: f64,
    /// Zero from here on.
    end: f64,
    steps_per_bohr: f64,
    steps: Vec<[Cubic; 2]>,
}

impl Grid {
    pub fn new(table: &Table, start: f64, end: f64) -> Self {
        let step = (1.0 / 256.0_f64).min(start / 300.0).max((end - start) / 2e5);
        let count = ((end - start) / step).ceil() as usize + 1;
        let at = |i: usize| {
            let r = start + step * i as f64;
            let ([v, n], [j0, j1]) = (table.both(r), table.j::<2>(r));
            [[v, FOUR_PI * (j0 + j1 / r) / r * step], [n, n * table.log_slope(r) * step]]
        };
        let mut before = at(0);
        let mut steps = Vec::with_capacity(count);
        for i in 1..=count {
            let next = at(i);
            steps.push([0, 1].map(|k| {
                let ([a, slope_a], [b, slope_b]) = (before[k], next[k]);
                [a, slope_a, 3.0 * (b - a) - 2.0 * slope_a - slope_b, 2.0 * (a - b) + slope_a + slope_b]
            }));
            before = next;
        }
        Grid { start, end, steps_per_bohr: 1.0 / step, steps }
    }

    pub fn both(&self, r: f64) -> [f64; 2] {
        if r >= self.end {
            return [0.0; 2];
        }
        let x = (r - self.start) * self.steps_per_bohr;
        let i = (x as usize).min(self.steps.len() - 1);
        self.steps[i].map(|step| cubic(step, x - i as f64))
    }
}

/// Below this ratio of radius and distance the average is integrated with 8 points.
const NEAR: f64 = 0.05;

fn cubic([a, b, c, d]: Cubic, s: f64) -> f64 {
    a + s * (b + s * (c + s * d))
}
