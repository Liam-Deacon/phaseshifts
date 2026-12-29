use crate::spline::{shift, spline, Cubic};
use crate::Error;

/// Potential inside one muffin-tin sphere.
///
/// r V(r) is interpolated with a cubic spline in r. The value -charge at r = 0 is an
/// additional knot, so the range between the origin and the first mesh point needs no
/// other assumption. A constant potential and a pure Coulomb potential are exact.
#[derive(Clone, Debug)]
pub struct Potential {
    pub(crate) pieces: Vec<Piece>,
    pub(crate) radius: f64,
    pub(crate) charge: f64,
}

/// r V(r) as a polynomial of r - start, for start <= r <= end.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Piece {
    pub start: f64,
    pub end: f64,
    pub u: Cubic,
    /// Differences to two splines with half of the points, a measure of the interpolation error.
    pub difference: [Cubic; 2],
}

impl Potential {
    /// `r`: at least 7 radii in Bohr, larger than 0 and increasing, any spacing. `v`: V(r) in
    /// Hartree, relative to the muffin-tin zero, attractive = negative. `charge`: the nuclear
    /// charge Z with V -> -Z/r at the origin, or 0 for a potential which is finite there.
    /// `radius`: the muffin-tin radius in Bohr. Outside of it the potential is 0.
    /// `extend`: allow a radius beyond the last mesh point, by at most the length of the last
    /// mesh interval, and continue the last piece of the spline to it.
    pub fn new(r: &[f64], v: &[f64], charge: f64, radius: f64, extend: bool) -> Result<Self, Error> {
        let n = r.len();
        if n < 7 || v.len() != n {
            return Err(Error::Length);
        }
        let mut t = vec![0.0; n + 1];
        let mut u = vec![-charge; n + 1];
        for i in 0..n {
            t[i + 1] = r[i];
            u[i + 1] = r[i] * v[i];
            if !(r[i].is_finite() && u[i + 1].is_finite()) {
                return Err(Error::NotFinite);
            }
            if r[i] <= t[i] {
                return Err(Error::MeshNotIncreasing);
            }
        }
        // A line through the first two points must meet -charge at r = 0. The curvature of the
        // first three points tells how exact this is.
        let slope = (u[2] - u[1]) / (t[2] - t[1]);
        let bend = ((u[3] - u[2]) / (t[3] - t[2]) - slope) / (t[3] - t[1]) * t[1] * t[2];
        if !((u[1] - t[1] * slope + charge).abs() <= 0.3 + 4.0 * bend.abs()) {
            return Err(Error::Charge);
        }
        let last = r[n - 1];
        let beyond = radius > last * (1.0 + 1e-12);
        if !(radius > r[0]) || beyond && !(extend && radius - last <= (last - r[n - 2]) * (1.0 + 1e-9)) {
            return Err(Error::Radius);
        }

        let mut pieces = pieces(&t, &u);
        for (k, first) in [n % 2, 1 - n % 2].into_iter().enumerate() {
            // every second knot, and in addition both ends
            let some =
                |x: &[f64]| (0..=n).filter(|i| i % 2 == first || *i == 0 || *i == n).map(|i| x[i]).collect::<Vec<_>>();
            let coarse = self::pieces(&some(&t), &some(&u));
            let mut around = coarse.iter();
            let mut other = coarse[0];
            for piece in &mut pieces {
                while other.end <= piece.start {
                    other = *around.next().unwrap_or(&other);
                }
                let there = shift(other.u, piece.start - other.start);
                piece.difference[k] = std::array::from_fn(|i| piece.u[i] - there[i]);
            }
        }
        if beyond {
            // The error grows fast here, the factor 3 is from experience with random potentials.
            let Piece { start, u, difference, .. } = pieces[n - 1];
            let around = |x| shift(x, last - start);
            let difference = difference.map(|d| around(d).map(|x| 3.0 * x));
            pieces.push(Piece { start: last, end: radius, u: around(u), difference });
        }
        pieces.retain(|p| p.start < radius);
        if let Some(p) = pieces.last_mut() {
            p.end = radius;
        }
        Ok(Potential { pieces, radius, charge })
    }
}

fn pieces(t: &[f64], u: &[f64]) -> Vec<Piece> {
    let piece = |(i, u)| Piece { start: t[i], end: t[i + 1], u, difference: [[0.0; 4]; 2] };
    spline(t, u).into_iter().enumerate().map(piece).collect()
}
