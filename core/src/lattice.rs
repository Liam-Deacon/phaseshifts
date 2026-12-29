//! Vectors, the lattice of a crystal or slab, and all its points near a place.

use crate::Error;

pub(crate) type Vector = [f64; 3];

pub(crate) fn dot(a: Vector, b: Vector) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}

pub(crate) fn cross(a: Vector, b: Vector) -> Vector {
    [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]
}

pub(crate) fn length(a: Vector) -> f64 {
    dot(a, a).sqrt()
}

/// a + f b
pub(crate) fn plus(a: Vector, f: f64, b: Vector) -> Vector {
    [a[0] + f * b[0], a[1] + f * b[1], a[2] + f * b[2]]
}

pub(crate) fn times(f: f64, a: Vector) -> Vector {
    a.map(|x| f * x)
}

#[derive(Clone, Debug)]
pub(crate) struct Lattice {
    /// Short vectors of the same lattice as the input. For a slab the third one is the unit
    /// vector normal to the surface.
    pub vectors: [Vector; 3],
    /// vectors[i] . dual[j] = 1 for i = j, otherwise 0
    pub dual: [Vector; 3],
    /// 3 for a crystal, 2 for a slab
    pub periodic: usize,
    /// Volume of the cell, for a slab its area.
    pub volume: f64,
}

impl Lattice {
    pub fn new(cell: &[Vector]) -> Result<Self, Error> {
        let periodic = cell.len();
        if !(periodic == 2 || periodic == 3) || !cell.iter().flatten().all(|x| x.is_finite()) {
            return Err(Error::Cell);
        }
        let mut vectors = [[0.0; 3]; 3];
        vectors[..periodic].copy_from_slice(cell);
        // Skew cells: subtract multiples of the other vectors as long as this makes a vector shorter.
        for step in 0.. {
            let mut changed = false;
            for (i, j) in [(0, 1), (1, 0), (0, 2), (2, 0), (1, 2), (2, 1)] {
                if i < periodic && j < periodic {
                    let ratio = dot(vectors[i], vectors[j]) / dot(vectors[j], vectors[j]);
                    if ratio.abs() > 0.5 + 1e-9 {
                        vectors[i] = plus(vectors[i], -ratio.round(), vectors[j]);
                        changed = true;
                    }
                }
            }
            if !changed {
                break;
            }
            if step == 1000 {
                return Err(Error::Cell);
            }
        }
        if periodic == 2 {
            let normal = cross(vectors[0], vectors[1]);
            vectors[2] = times(1.0 / length(normal), normal);
        }
        let volume = dot(vectors[0], cross(vectors[1], vectors[2]));
        if !(volume.abs() > 1e-6 * vectors.iter().map(|v| length(*v)).product::<f64>() && volume.is_finite()) {
            return Err(Error::Cell);
        }
        let dual = [0, 1, 2].map(|i| times(1.0 / volume, cross(vectors[(i + 1) % 3], vectors[(i + 2) % 3])));
        Ok(Lattice { vectors, dual, periodic, volume: volume.abs() })
    }

    /// Lattice of the wave vectors.
    pub fn waves(&self) -> Self {
        let two_pi = 2.0 * std::f64::consts::PI;
        Lattice {
            vectors: self.dual.map(|v| times(two_pi, v)),
            dual: self.vectors.map(|v| times(1.0 / two_pi, v)),
            periodic: self.periodic,
            volume: 1.0 / self.volume, // without 2 pi, not used
        }
    }

    /// Number of lattice points which [`each`](Self::each) has to try.
    pub fn count(&self, distance: f64) -> f64 {
        self.dual[..self.periodic].iter().map(|v| 2.0 * distance * length(*v) + 1.0).product()
    }

    /// Calls `found` with place + T and its length for all lattice vectors T for which this
    /// length is smaller than `distance`. Correct for each cell: the coordinate of a vector along
    /// a cell vector is at most its length divided by the distance of the lattice planes.
    pub fn each(&self, place: Vector, distance: f64, mut found: impl FnMut(Vector, f64)) {
        let range = |i: usize| {
            if i >= self.periodic {
                return (0, 0);
            }
            let (middle, half) = (-dot(place, self.dual[i]), distance * length(self.dual[i]));
            ((middle - half).ceil() as i64, (middle + half).floor() as i64)
        };
        let [(from0, to0), (from1, to1), (from2, to2)] = [range(0), range(1), range(2)];
        for i in from0..=to0 {
            for j in from1..=to1 {
                for k in from2..=to2 {
                    let lattice = plus(times(i as f64, self.vectors[0]), j as f64, self.vectors[1]);
                    let vector = plus(place, 1.0, plus(lattice, k as f64, self.vectors[2]));
                    let d = length(vector);
                    if d < distance {
                        found(vector, d);
                    }
                }
            }
        }
    }

    /// The shortest of the vectors place + T, without zero itself if `other` is false.
    pub fn nearest(&self, place: Vector, other: bool) -> f64 {
        let mut inside = place;
        for i in 0..self.periodic {
            inside = plus(inside, -dot(inside, self.dual[i]).round(), self.vectors[i]);
        }
        // one candidate, the search finds all shorter ones
        let shortest = |v: &[Vector]| v.iter().map(|v| length(*v)).fold(f64::INFINITY, f64::min);
        let limit = if other { length(inside) } else { shortest(&self.vectors[..self.periodic]) };
        let mut nearest = limit;
        self.each(inside, limit * (1.0 + 1e-9) + 1e-9, |_, d| {
            if other || d > 1e-6 * limit {
                nearest = nearest.min(d);
            }
        });
        nearest
    }
}
