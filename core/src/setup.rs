//! Sums over the neighbours, and mean values between the spheres, for one crystal or slab.

use crate::atom::{Atom, Grid, Table};
use crate::cell::{power_cell, Pyramid};
use crate::crystal::{CrystalOptions, Site, Sphere, Summary};
use crate::error::Fault;
use crate::ewald::Ewald;
use crate::exchange::exchange;
use crate::gauss::{gauss, Rule};
use crate::lattice::{dot, length, plus, times, Lattice, Vector};
use crate::Error;
use std::collections::VecDeque;
use std::f64::consts::PI;

const FOUR_PI: f64 = 4.0 * PI;
/// Radii (as parts of the sphere radius) at which the error is estimated.
const SAMPLES: [f64; 6] = [0.01, 0.03, 0.1, 0.3, 0.6, 1.0];
/// Largest distance in Bohr of an atom of a slab from its place in the bulk, for numbers with three
/// digits in Angstrom.
const TOLERANCE: f64 = 0.01;
/// Largest number of additional pyramids for one cell.
const DIVISIONS: usize = 500;

/// Which table and which neighbours are used.
#[derive(Clone, Copy)]
pub(crate) struct View {
    pub coarse: bool,
    pub cutoff: f64,
}

pub(crate) struct Place {
    position: Vector,
    pub kind: usize,
    pub radius: f64,
    /// Position along the normal of a slab.
    height: f64,
}

/// Atoms of one kind at the same distance.
pub(crate) struct Shell {
    pub distance: f64,
    kind: usize,
    pub count: f64,
}

pub(crate) struct Ions {
    ewald: Ewald,
    charges: Vec<f64>,
    /// Potential energy of an electron at each site in the field of all other ions.
    shift: Vec<f64>,
}

pub(crate) struct Setup<'a> {
    atoms: &'a [Atom],
    pub lattice: Lattice,
    pub places: Vec<Place>,
    pub ions: Option<Ions>,
    /// Potential energy of an electron above a slab of ions minus the one below.
    pub dipole: f64,
    alpha: f64,
    /// Some spheres overlap.
    pub overlap: bool,
    /// Shortest distance of two atoms.
    pub shortest: f64,
    rule: Rule,
}

/// Space over which the constant is averaged.
#[derive(Clone, Copy, PartialEq)]
pub(crate) enum Region {
    Crystal,
    /// Between the planes which touch the outermost spheres of a slab.
    Planes,
}

pub(crate) struct Cells {
    region: Region,
    list: Vec<(usize, Vec<Pyramid>)>,
    /// Volume with the spheres.
    volume: f64,
    /// Largest distance of a point from the nearest sphere.
    pub gap: f64,
}

/// Mean values between the spheres.
pub(crate) struct Between {
    pub coulomb: f64,
    pub density: f64,
    pub exchange: f64,
    pub volume: f64,
    /// Change with more points.
    pub change: f64,
    /// Difference between the formula with and the one without an integral in three dimensions.
    pub check: f64,
}

/// How a slab contains its bulk.
pub(crate) struct Fit {
    /// What must be added to the constant of the bulk.
    pub shift: f64,
    /// Sites to compare with the bulk.
    deepest: Vec<usize>,
    /// Number of layers below the surface.
    pub layers: usize,
}

impl<'a> Setup<'a> {
    pub fn new(atoms: &'a [Atom], cell: &[Vector], sites: &[Site], options: &CrystalOptions) -> Result<Self, Fault> {
        let lattice = Lattice::new(cell)?;
        if sites.is_empty() || sites.len() > i32::MAX as usize {
            return Err(Error::Site.into());
        }
        // The cell around an atom has about 50 pyramids, everything else is much smaller.
        memory(sites.len(), 20_000)?;
        let mut places = vec![];
        for (i, site) in sites.iter().enumerate() {
            if !site.position.iter().all(|x| x.is_finite()) || site.kind as usize >= atoms.len() {
                return Err(Fault::from(Error::Site).at(i, None));
            }
            let height = if lattice.periodic == 2 { dot(site.position, lattice.vectors[2]) } else { 0.0 };
            places.push(Place { position: site.position, kind: site.kind as usize, radius: site.radius, height });
        }
        // Distance of an atom from the nearest image of another one, or of itself. It is calculated again
        // each time, because a table of all pairs would be too large for many atoms.
        let n = places.len();
        let distance = |i: usize, j: usize| {
            let (i, j) = (i.max(j), i.min(j));
            lattice.nearest(plus(sites[j].position, -1.0, sites[i].position), i != j)
        };
        let mut shortest = f64::INFINITY;
        for i in 0..n {
            for j in 0..=i {
                let d = distance(i, j);
                if !(d >= 0.1) {
                    return Err(Fault::new(Error::SamePlace, d).at(j, Some(i)));
                }
                shortest = shortest.min(d);
            }
        }
        for i in 0..n {
            let atom = &atoms[places[i].kind];
            if !(places[i].radius >= 0.0 && places[i].radius.is_finite())
                || sites[i].radius == 0.0 && atom.electrons == 0.0
            {
                return Err(Fault::new(Error::SphereRadius, sites[i].radius).at(i, None));
            }
            if sites[i].radius == 0.0 {
                // An empty sphere which is too large leaves no space.
                let limit = |j: usize| {
                    let (other, d) = (&atoms[places[j].kind], distance(i, j));
                    if other.electrons > 0.0 {
                        crossing(&atom.table, &other.table, d)
                    } else {
                        d - sites[j].radius
                    }
                };
                let (radius, j) = (0..n).map(|j| (limit(j), j)).min_by(|a, b| a.0.total_cmp(&b.0)).unwrap_or_default();
                if !(radius > 0.0) {
                    return Err(Fault::new(Error::SphereRadius, radius).at(i, Some(j)));
                }
                places[i].radius = radius;
            }
        }
        let mut overlap = false;
        for i in 0..n {
            for j in 0..=i {
                let (a, b, d) = (places[i].radius, places[j].radius, distance(i, j));
                if a + b > d * (1.0 + 1e-9) {
                    overlap = true;
                    // The averages are only correct if no other nucleus is in the sphere.
                    if !(options.allow_overlap && a < d && b < d) {
                        return Err(Fault::new(Error::Overlap, a + b - d).at(j, Some(i)));
                    }
                }
            }
        }
        Ok(Setup {
            atoms,
            lattice,
            places,
            ions: None,
            dipole: 0.0,
            alpha: options.exchange,
            overlap,
            shortest,
            rule: gauss(8),
        })
    }

    fn charge(&self, kind: usize) -> f64 {
        self.atoms[kind].charge - self.atoms[kind].electrons
    }

    /// Prepares the potential of the net charges.
    pub fn add_ions(&mut self) -> Result<(), Fault> {
        let charges: Vec<f64> = self.places.iter().map(|place| self.charge(place.kind)).collect();
        if charges.iter().all(|charge| *charge == 0.0) {
            return Ok(());
        }
        let sum: f64 = charges.iter().sum();
        if !(sum.abs() < 1e-6) {
            return Err(Fault::new(Error::ChargedCell, sum));
        }
        if self.lattice.periodic == 2 {
            let moment: f64 = self.places.iter().zip(&charges).map(|(place, charge)| place.height * charge).sum();
            self.dipole = 0.0 - FOUR_PI * moment / self.lattice.volume;
            if self.dipole.abs() > 0.1 {
                return Err(Fault::new(Error::Dipole, self.dipole));
            }
        }
        let list: Vec<(Vector, f64)> = self.places.iter().map(|p| p.position).zip(charges.iter().copied()).collect();
        let ewald = Ewald::new(&self.lattice, list, 1.0);
        // 1/r of another ion is harmonic in the sphere, so its average is the value at the centre.
        let shift = self.places.iter().map(|place| -ewald.at(place.position)).collect();
        self.ions = Some(Ions { ewald, shift, charges });
        Ok(())
    }

    fn table(&self, kind: usize, coarse: bool) -> &Table {
        let atom = &self.atoms[kind];
        if coarse {
            &atom.coarse
        } else {
            &atom.table
        }
    }

    /// Neighbours of a site up to a distance, the far ones first.
    pub fn shells(&self, i: usize, cutoff: f64) -> Vec<Shell> {
        let mut all = vec![];
        for place in self.places.iter().filter(|p| self.atoms[p.kind].electrons > 0.0) {
            self.lattice.each(plus(place.position, -1.0, self.places[i].position), cutoff, |_, d| {
                if d > 1e-6 {
                    all.push((place.kind, d));
                }
            });
        }
        all.sort_by(|a, b| a.0.cmp(&b.0).then(b.1.total_cmp(&a.1)));
        let mut shells: Vec<Shell> = vec![];
        for (kind, distance) in all {
            match shells.last_mut() {
                Some(shell) if shell.kind == kind && shell.distance - distance < 1e-9 => shell.count += 1.0,
                _ => shells.push(Shell { distance, kind, count: 1.0 }),
            }
        }
        shells.sort_by(|a, b| b.distance.total_cmp(&a.distance));
        shells
    }

    /// Averages of the Coulomb potential and the density over the sphere with the radius r
    /// around a site.
    pub fn average(&self, i: usize, shells: &[Shell], coarse: bool, r: f64) -> [f64; 2] {
        let mut sum = [0.0; 2];
        for shell in shells {
            let value = self.table(shell.kind, coarse).average(r, shell.distance, &self.rule);
            sum = [0, 1].map(|k| sum[k] + shell.count * value[k]);
        }
        if let Some(ions) = &self.ions {
            sum[0] += ions.shift[i] - ions.charges[i] / r;
        }
        let own = self.table(self.places[i].kind, coarse).both(r);
        [sum[0] + own[0], sum[1] + own[1]]
    }

    /// Cutoff for which the neighbours beyond it have an effect below `allowed` on the Coulomb and
    /// exchange potential at the radius of each sphere, and this effect. The atoms beyond are
    /// replaced by their mean density, and a few of them may be just at the cutoff.
    pub fn cutoff(&self, allowed: f64) -> Result<(f64, f64), Fault> {
        let largest = self.places.iter().map(|p| p.radius).fold(0.0, f64::max);
        let start = largest + 5.0;
        self.check_count(start)?;
        let density: Vec<f64> = (0..self.places.len())
            .map(|i| self.average(i, &self.shells(i, start), false, self.places[i].radius)[1])
            .collect();
        let mut cutoff = start;
        while cutoff < 200.0 {
            let rest = |(place, density): (&Place, &f64)| {
                let r = place.radius;
                let mut sum = [0.0; 2];
                for other in &self.places {
                    let table = &self.atoms[other.kind].table;
                    let ([_, n1, n2, v1, v2], [_, m1, m2, w1, w2]) =
                        (table.j::<5>(cutoff - r), table.j::<5>(cutoff + r));
                    let beyond = |g: f64, h: f64, g_far: f64, h_far: f64| {
                        if self.lattice.periodic == 3 {
                            2.0 * PI / (r * self.lattice.volume) * (cutoff * (g - g_far) + h - h_far)
                        } else {
                            PI / (r * self.lattice.volume) * (g - g_far)
                        }
                    };
                    let single = table.average(r, cutoff, &self.rule);
                    sum[0] += FOUR_PI * beyond(v1, v2, w1, w2) + 12.0 * single[0].abs();
                    sum[1] += beyond(n1, n2, m1, m2) + 12.0 * single[1];
                }
                sum[0] + exchange(self.alpha, *density) - exchange(self.alpha, density + sum[1])
            };
            let rest = self.places.iter().zip(&density).map(rest).fold(0.0, f64::max);
            if rest < allowed {
                self.check_count(cutoff + 2.0 * largest)?;
                return Ok((cutoff, rest));
            }
            cutoff += 1.0;
        }
        Err(Error::TooManyNeighbours.into())
    }

    fn check_count(&self, distance: f64) -> Result<(), Fault> {
        let count = self.lattice.count(distance) * self.places.len() as f64;
        if count < 3e6 {
            memory(count as usize, 200) // the largest list of them, while it grows
        } else {
            Err(Fault::new(Error::TooManyNeighbours, count))
        }
    }

    /// A larger cutoff which includes at least one more neighbour of each site.
    pub fn more_neighbours(&self, cutoff: f64) -> f64 {
        let count = |i: usize, cutoff| self.shells(i, cutoff).iter().map(|s| s.count).sum::<f64>();
        let mut more = cutoff + 4.0;
        for i in 0..self.places.len() {
            let before = count(i, cutoff);
            while self.places.iter().any(|p| self.atoms[p.kind].electrons > 0.0) && count(i, more) == before {
                more *= 1.2;
            }
        }
        more
    }

    /// Lowest and highest point of all spheres of a slab.
    fn limits(&self) -> (f64, f64) {
        let low = self.places.iter().map(|p| p.height - p.radius).fold(f64::INFINITY, f64::min);
        (low, self.places.iter().map(|p| p.height + p.radius).fold(f64::NEG_INFINITY, f64::max))
    }

    /// Lowest height of each layer of some kinds of atoms, from below. Atoms of one layer differ by
    /// less than 0.1 Bohr from the next one.
    pub fn layers(&self, kinds: impl Fn(usize) -> bool) -> Vec<f64> {
        let mut heights: Vec<f64> = self.places.iter().filter(|p| kinds(p.kind)).map(|p| p.height).collect();
        heights.sort_by(f64::total_cmp);
        let mut below = f64::NEG_INFINITY;
        heights.retain(|height| height - std::mem::replace(&mut below, *height) >= 0.1);
        heights
    }

    /// The atoms of a crystal are in at least four layers with equal distances and one distance
    /// which is much larger, as in a slab with a vacuum. Looks at the lattice planes with indices up to 2.
    pub fn hidden_vacuum(&self) -> bool {
        let index = |k: i32| [k / 25 - 2, k / 5 % 5 - 2, k % 5 - 2];
        self.lattice.periodic == 3
            && (63..125).map(index).filter(|n| n.iter().fold(0, |a, b| gcd(a, *b as i64)) == 1).any(|n| {
                let [a, b, c] = self.lattice.dual;
                let wave = plus(plus(times(n[0] as f64, a), n[1] as f64, b), n[2] as f64, c);
                let distance = 1.0 / length(wave);
                let part = |place: &Place| dot(place.position, wave).rem_euclid(1.0);
                let mut parts: Vec<f64> = self.places.iter().map(part).collect();
                parts.sort_by(f64::total_cmp);
                parts.push(parts[0] + 1.0);
                // atoms of one layer differ by less than 0.1 Bohr
                let steps = parts.windows(2).map(|x| (x[1] - x[0]) * distance);
                let mut steps: Vec<f64> = steps.filter(|step| *step > 0.1).collect();
                steps.sort_by(f64::total_cmp);
                let Some(largest) = steps.pop() else { return false };
                let usual = steps.get(steps.len() / 2).copied().unwrap_or(0.0);
                steps.len() >= 3
                    && steps.iter().all(|step| (step - usual).abs() < 0.15 * usual)
                    && largest > (1.4 * usual).max(usual + 1.5)
            })
    }

    /// Largest distance along the normal of a slab in which there is no part of a sphere.
    pub fn gap(&self) -> f64 {
        let mut spheres: Vec<[f64; 2]> =
            self.places.iter().map(|p| [p.height - p.radius, p.height + p.radius]).collect();
        spheres.sort_by(|a, b| a[0].total_cmp(&b[0]));
        let (mut top, mut gap) = (spheres[0][1], 0.0_f64);
        for [low, high] in spheres {
            gap = gap.max(low - top);
            top = top.max(high);
        }
        gap
    }

    /// Finds the bulk crystal in a slab. The constant of the bulk only fits if the slab has the same
    /// exchange, and atoms of the same kinds with the same radii in its middle.
    pub fn fit(&self, from: &Summary, bulk: &[Sphere]) -> Result<Fit, Fault> {
        let good = |b: &Sphere| {
            (b.step + from.constant - self.at_radius(b)).abs() < 1e-9
                && (0..self.places.len()).any(|i| self.equal(i, b))
        };
        if bulk.is_empty() || from.cell[2] == [0.0; 3] || !bulk.iter().all(good) {
            return Err(Error::Bulk.into());
        }
        // The layers of the kinds of atoms which are in the bulk. The lowest and the highest one are the
        // surface. Other atoms can only be on it.
        let height = |i: &usize| self.places[*i].height;
        let in_bulk = |kind: usize| bulk.iter().any(|b| b.kind as usize == kind);
        let layers = self.layers(in_bulk);
        let below_surface = |i: &usize| layers.len() > 2 && (layers[1]..layers[layers.len() - 1]).contains(&height(i));
        // the median, which a few atoms far away do not move out of the slab
        let mut inner: Vec<usize> = (0..self.places.len()).filter(|i| in_bulk(self.places[*i].kind)).collect();
        inner.sort_by(|i, j| height(i).total_cmp(&height(j)));
        let middle = 0.5 * (height(&inner[(inner.len() - 1) / 2]) + height(&inner[inner.len() / 2]));

        // The two deepest layers of each kind, without the surface if there is a deeper one
        let depth = |i: &usize| (height(i) - middle).abs();
        let mut deepest = vec![];
        for kind in 0..self.atoms.len() {
            let sites = || inner.iter().copied().filter(|i| self.places[*i].kind == kind);
            let first = sites().map(|i| depth(&i)).fold(f64::INFINITY, f64::min) + 0.1;
            let next = sites().filter(below_surface).map(|i| depth(&i)).filter(|d| *d > first);
            let next = next.fold(f64::INFINITY, f64::min) + 0.1;
            deepest.extend(sites().filter(|i| depth(i) < first || below_surface(i) && depth(i) < next));
        }
        // Each atom of the bulk must be among them. Without ions a complete repeat is as good, in a
        // crystal with many different layers.
        let (period, repeat) = if bulk.iter().any(|b| self.charge(b.kind as usize) != 0.0) {
            self.repeat(&from.cell, bulk, middle)?
        } else if bulk.iter().all(|b| deepest.iter().any(|i| below_surface(i) && self.equal(*i, b)))
            || layers.len() > 2 && self.repeat(&from.cell, bulk, middle).is_ok()
        {
            (1.0, vec![])
        } else {
            return Err(Error::Bulk.into());
        };
        if let Some(i) = deepest.iter().find(|i| !bulk.iter().any(|b| self.equal(**i, b))) {
            return Err(Fault::from(Error::Bulk).at(*i, None));
        }
        let shift = self.vacuum(middle, period, &repeat);
        Ok(Fit { shift, deepest, layers: layers.len().saturating_sub(2) })
    }

    /// The site is the same kind of atom with the same radius.
    fn equal(&self, i: usize, b: &Sphere) -> bool {
        let Place { kind, radius, .. } = self.places[i];
        kind as i32 == b.kind && self.atoms[kind].charge == b.charge && (radius - b.radius).abs() < 1e-6
    }

    /// Potential at the radius with the exchange of this calculation.
    fn at_radius(&self, sphere: &Sphere) -> f64 {
        sphere.coulomb + exchange(self.alpha, sphere.density)
    }

    /// Largest difference of the potential at the radius between the deepest atoms of a slab and the
    /// ones of the bulk with the most similar density.
    pub fn difference(&self, spheres: &[Sphere], bulk: &[Sphere], fit: &Fit) -> f64 {
        let difference = |i: &usize| {
            let distance = |b: &&Sphere| (b.density - spheres[*i].density).abs();
            let same = bulk.iter().filter(|b| self.equal(*i, b)).min_by(|a, b| distance(a).total_cmp(&distance(b)));
            same.map_or(f64::INFINITY, |b| (self.at_radius(&spheres[*i]) - self.at_radius(b) - fit.shift).abs())
        };
        fit.deepest.iter().map(difference).fold(0.0, f64::max)
    }

    /// Difference of the zeros of a slab and its bulk: the potential of the net charges at the height
    /// `middle` in the slab, minus the one at this height in the bulk, where the mean is 0. `repeat` has
    /// the heights in the undisturbed bulk and the sites of one repeat of it around `middle`.
    ///
    /// The mean over a plane is 2 pi/area times the sum of Q |z - z_a|, and in a neutral crystal with the
    /// period L minus the sum of Q L (x - 1/2)^2, where x is the part of (z_a - z)/L after the point.
    /// Outside of a repeat this gives equation 16 of the specification, the second moment.
    fn vacuum(&self, middle: f64, period: f64, repeat: &[(f64, usize)]) -> f64 {
        let Some(ions) = &self.ions else { return 0.0 };
        let slab = self.places.iter().zip(&ions.charges).map(|(place, charge)| charge * (place.height - middle).abs());
        let bulk = repeat.iter().map(|(height, i)| {
            let part = (height - middle) / period;
            let part = part - part.floor() - 0.5;
            ions.charges[*i] * period * part * part
        });
        2.0 * PI / self.lattice.volume * (slab.sum::<f64>() + bulk.sum::<f64>())
    }

    /// The complete repeat of the bulk around the height `middle` in a slab: the period after which the
    /// bulk repeats itself along the normal, and for each of its atoms the height in the undisturbed bulk
    /// and the site. The next plane above or below it must also fit, because a repeat of one plane says
    /// nothing about the period. After a common shift each atom can be up to 0.01 Bohr away from its place.
    fn repeat(&self, cell: &[Vector; 3], bulk: &[Sphere], middle: f64) -> Result<(f64, Vec<(f64, usize)>), Fault> {
        let lattice = Lattice::new(cell)?;
        // Vectors of the slab as whole numbers of the ones of the bulk. The usual cube of a face centred
        // crystal is larger than needed, then this is only possible for some copies of the slab. The
        // greatest common divisor of their cross product is the number of cells of the bulk in one repeat.
        let (mut n, mut copies) = ([[0_i64; 3]; 2], [1; 2]);
        for (k, vector) in self.lattice.vectors[..2].iter().enumerate() {
            let parts = lattice.dual.map(|dual| dot(*vector, dual));
            let whole = |copies: &i64| {
                parts.iter().map(|part| part * *copies as f64).all(|part| (part - part.round()).abs() < 1e-3)
            };
            copies[k] = (1..=6).find(whole).ok_or(Error::BulkCell)?;
            n[k] = parts.map(|part| (part * copies[k] as f64).round() as i64);
        }
        let [[a, b, c], [d, e, f]] = n;
        let cells = [b * f - c * e, c * d - a * f, a * e - b * d].into_iter().fold(0, gcd);
        let all = copies[0] * copies[1];
        let period = cells as f64 * lattice.volume / (all as f64 * self.lattice.volume);
        // more than all atoms of the slab are never found
        let most = self.places.len() as u64 * all as u64 + 1;
        let count = (cells as u64).saturating_mul(bulk.len() as u64).clamp(1, most) as usize;
        let normal = self.lattice.vectors[2];

        let mut best: Option<(f64, Vec<(f64, usize)>)> = None;
        // Each site can be the first one of the bulk. This gives the places of all others.
        for first in (0..self.places.len()).filter(|i| self.equal(*i, &bulk[0])) {
            let origin = plus(self.places[first].position, -1.0, bulk[0].position);
            // the height in the bulk, the distance from this place, and the site, or None for a copy
            let mut found = vec![];
            for (i, copy) in (0..self.places.len()).flat_map(|i| (0..all).map(move |copy| (i, copy))) {
                let position = plus(self.places[i].position, (copy % copies[0]) as f64, self.lattice.vectors[0]);
                let position = plus(position, (copy / copies[0]) as f64, self.lattice.vectors[1]);
                for b in bulk.iter().filter(|b| self.equal(i, b)) {
                    let mut away = plus(plus(position, -1.0, b.position), -1.0, origin);
                    for (vector, dual) in lattice.vectors.into_iter().zip(lattice.dual) {
                        away = plus(away, -dot(away, dual).round(), vector);
                    }
                    if length(away) < 2.0 * TOLERANCE {
                        found.push((self.places[i].height - dot(away, normal), away, (copy == 0).then_some(i)));
                        break;
                    }
                }
            }
            found.sort_by(|a, b| a.0.total_cmp(&b.0));
            for start in 0..found.len() {
                // One period of the bulk has exactly `count` atoms. The next plane is the first one again.
                let plane = found[start..].iter().take_while(|x| x.0 < found[start].0 + 0.1).count();
                let Some(part) = found.get(start..start + count + plane) else { break };
                let again = |k: usize| (part[count + k].0 - part[k].0 - period).abs() < TOLERANCE;
                if part[count - 1].0 - part[0].0 > period - 2.0 * TOLERANCE || !(0..plane).all(again) {
                    continue;
                }
                // The common shift: the middle between the smallest and the largest one
                let shift = [0, 1, 2].map(|k| {
                    let ends = part.iter().fold([f64::MAX, f64::MIN], |[a, b], x| [a.min(x.1[k]), b.max(x.1[k])]);
                    0.5 * (ends[0] + ends[1])
                });
                let (low, high) = (part[0].0 + dot(shift, normal), part[part.len() - 1].0 + dot(shift, normal));
                let between = |p: &&Place| p.height > low - TOLERANCE && p.height < high + TOLERANCE;
                if !(low - TOLERANCE..high + TOLERANCE).contains(&middle)
                    || !part.iter().all(|x| length(plus(x.1, -1.0, shift)) < TOLERANCE)
                    || self.places.iter().filter(between).count() * all as usize != part.len()
                {
                    continue;
                }
                // Along the normal most atoms, and not the displaced ones, give the heights in the bulk.
                let mut up: Vec<f64> = part.iter().map(|x| dot(x.1, normal)).collect();
                up.sort_by(f64::total_cmp);
                let up = up[up.len() / 2];
                // The nearest one, and the upper one of two which are equally near
                let away = (0.5 * (low + high) - middle - 1e-6).abs();
                if !best.as_ref().is_some_and(|best| best.0 <= away) {
                    best = Some((away, part[..count].iter().filter_map(|x| Some((x.0 + up, x.2?))).collect()));
                }
            }
        }
        let (_, repeat) = best.ok_or(Fault::new(Error::BulkCell, period))?;
        Ok((period, repeat))
    }

    /// Cells of the atoms in a region.
    pub fn cells(&self, region: Region) -> Result<Cells, Fault> {
        let slab = self.lattice.periodic == 2;
        let largest = self.places.iter().map(|p| p.radius).fold(0.0, f64::max);
        let (low, high) = if slab { self.limits() } else { (0.0, 0.0) };
        // No point of a cell is farther from the atom, because of the images of the atom itself.
        let half = 0.5 * self.lattice.vectors[..self.lattice.periodic].iter().map(|v| length(*v)).sum::<f64>();
        let size = length([half, high - low, 0.0]);
        let (mut list, mut gap, mut filled) = (vec![], 0.0_f64, 0.0);
        for (i, place) in self.places.iter().enumerate() {
            // The planes of atoms beyond this distance do not reach the cell.
            let limit = size + (size * size + (largest - place.radius) * (largest + place.radius)).sqrt() + 1e-6;
            self.check_count(limit)?;
            let mut planes = vec![];
            for other in &self.places {
                self.lattice.each(plus(other.position, -1.0, place.position), limit, |v, d| {
                    if d > 1e-6 {
                        planes.push((
                            times(1.0 / d, v),
                            0.5 * (d + (place.radius - other.radius) * (place.radius + other.radius) / d),
                        ));
                    }
                });
            }
            if slab {
                let normal = self.lattice.vectors[2];
                planes.extend([(normal, high - place.height), (times(-1.0, normal), place.height - low)]);
            }
            let (pyramids, farthest) = power_cell(&mut planes, size + 1.0);
            gap = gap.max(farthest - place.radius);
            filled += pyramids.iter().map(Pyramid::volume).sum::<f64>();
            list.push((i, pyramids));
        }
        let volume = match region {
            Region::Crystal => self.lattice.volume,
            Region::Planes => self.lattice.volume * (high - low),
        };
        if !((filled / volume - 1.0).abs() < 1e-9) {
            return Err(Fault::new(Error::Geometry, filled / volume));
        }
        Ok(Cells { region, list, volume, gap })
    }

    /// Mean values between the spheres. Without a `goal` with only 4 points in each direction,
    /// otherwise with so many that 4 more points change the mean by less than about the goal.
    pub fn between(&self, view: View, cells: &Cells, goal: Option<f64>) -> Result<Between, Fault> {
        let exact = !self.overlap;
        let orders: &[usize] = if goal.is_some() { &[6, 10, 14, 18, 22, 26] } else { &[4] };
        let rules: Vec<Rule> = orders.iter().map(|n| gauss(*n)).collect();
        // No point is nearer to an atom than the radius of its sphere.
        let grid = |kind: usize| {
            let radii = self.places.iter().filter(|p| p.kind == kind).map(|p| p.radius);
            let smallest = radii.fold(view.cutoff, f64::min);
            Grid::new(self.table(kind, view.coarse), 0.999 * smallest, view.cutoff)
        };
        let grids: Vec<Grid> = (0..self.atoms.len()).map(grid).collect();
        let mut volume = 0.0;
        let (mut sums, mut changes) = ([0.0; 3], [0.0; 3]);
        for (i, pyramids) in &cells.list {
            let place = &self.places[*i];
            let farthest = cells.gap + place.radius;
            let mut near = vec![];
            for other in self.places.iter().filter(|p| self.atoms[p.kind].electrons > 0.0) {
                let table = &grids[other.kind];
                self.lattice.each(plus(other.position, -1.0, place.position), view.cutoff + farthest, |v, _| {
                    near.push((v, table))
                });
            }
            // Pyramids which need more points than the last rule has are divided, but not without limit.
            let (mut queue, mut divisions) = (VecDeque::from(pyramids.clone()), 0);
            while let Some(pyramid) = queue.pop_front() {
                let (centre, size) = pyramid.around(place.radius);
                let near: Vec<_> =
                    near.iter().filter(|(v, _)| length(plus(*v, -1.0, centre)) < view.cutoff + size).collect();
                let mut values = |p: Vector| {
                    let mut sum = [0.0; 2];
                    for (v, table) in &near {
                        let [v, n] = table.both(length(plus(p, -1.0, *v)));
                        sum = [sum[0] + v, sum[1] + n];
                    }
                    if let (Some(ions), false) = (&self.ions, exact) {
                        sum[0] -= ions.ewald.at(plus(place.position, 1.0, p));
                    }
                    [sum[0], sum[1], exchange(self.alpha, sum[1])]
                };
                let (mut part, mut result) = pyramid.outside(place.radius, &rules[0], &mut values);
                let mut change = [0.0; 3];
                let mut good = goal.is_none();
                for rule in &rules[1..] {
                    let (next_part, next) = pyramid.outside(place.radius, rule, &mut values);
                    change = [0, 1, 2].map(|k| (next[k] - result[k]).abs());
                    if !exact {
                        // the mean is divided by this volume, so count its error like 1 Hartree
                        change[0] += (next_part - part).abs();
                    }
                    (part, result) = (next_part, next);
                    good = change[0] + change[2] <= goal.unwrap_or(0.0) * pyramid.volume();
                    if good {
                        break;
                    }
                }
                if !good && divisions < DIVISIONS {
                    divisions += 1;
                    queue.extend(pyramid.halves());
                    continue;
                }
                volume += part;
                sums = [0, 1, 2].map(|k| sums[k] + result[k]);
                changes = [0, 1, 2].map(|k| changes[k] + change[k]);
            }
        }
        let [coulomb, density, mean_exchange] = sums.map(|sum| sum / volume);
        let changes = changes.map(|change| change / volume);
        let to_exchange = |a: f64, b: f64| (exchange(self.alpha, a) - exchange(self.alpha, b)).abs();
        if !exact {
            let change = changes[0] + changes[2] + to_exchange(density, density + changes[1]);
            return Ok(Between { coulomb, density, exchange: mean_exchange, volume, change, check: 0.0 });
        }
        // Without an integral in three dimensions: all atoms minus the spheres
        let (total, ionic) = self.total(view, cells);
        let volume =
            cells.volume - self.places.iter().map(|p| FOUR_PI / 3.0 * p.radius * p.radius * p.radius).sum::<f64>();
        let [exact_coulomb, exact_density] = total.map(|x| x / volume);
        Ok(Between {
            coulomb: exact_coulomb + ionic / volume,
            density: exact_density,
            exchange: mean_exchange,
            volume,
            change: changes[2],
            check: (coulomb - exact_coulomb).abs() + to_exchange(density, exact_density),
        })
    }

    /// Integrals of the potential of the neutral atoms and of the density over the space between
    /// the spheres, and the integral of the potential of the net charges.
    fn total(&self, view: View, cells: &Cells) -> ([f64; 2], f64) {
        let (low, high) = self.limits();
        let (mut sum, mut ionic) = ([0.0; 2], 0.0);
        for (i, place) in self.places.iter().enumerate() {
            let table = self.table(place.kind, view.coarse);
            let [_, n, _, v] = table.j::<4>(0.0);
            if cells.region == Region::Crystal {
                sum = [sum[0] - FOUR_PI * FOUR_PI * v, sum[1] + FOUR_PI * n];
            } else {
                // A plane at the distance z from the atom has the mean 2 pi F(z)/area.
                for z in [high - place.height, place.height - low] {
                    let [_, n_z, _, v_z] = table.j::<4>(z);
                    sum = [sum[0] - 2.0 * PI * FOUR_PI * (v - v_z), sum[1] + 2.0 * PI * (n - n_z)];
                    // and for a charge 2 pi Q z/area
                    ionic += self.ions.as_ref().map_or(0.0, |ions| PI * ions.charges[i] * z * z);
                }
            }
            for shell in
                self.shells(i, view.cutoff).iter().chain([&Shell { distance: 0.0, kind: place.kind, count: 1.0 }])
            {
                let inside = self.table(shell.kind, view.coarse).sphere(place.radius, shell.distance);
                sum = [0, 1].map(|k| sum[k] - shell.count * inside[k]);
            }
            if let Some(ions) = &self.ions {
                let r = place.radius;
                ionic -= FOUR_PI / 3.0 * r * r * r * ions.shift[i] - 2.0 * PI * ions.charges[i] * r * r;
            }
        }
        (sum, ionic)
    }

    /// Constants and potentials at a few radii, to see the effect of a change. Each with its radius,
    /// infinity for the constants and the last radius, which count everywhere.
    pub fn sample(&self, view: View, cells: Option<&Cells>) -> Result<Vec<(f64, f64)>, Fault> {
        let mut values = vec![];
        let mut constant = 0.0;
        if let Some(cells) = cells {
            let between = self.between(view, cells, None)?;
            constant = between.coulomb + between.exchange;
            let other = between.coulomb + exchange(self.alpha, between.density);
            values.extend([constant, other].map(|value| (f64::INFINITY, value)));
        }
        for (i, place) in self.places.iter().enumerate() {
            let shells = self.shells(i, view.cutoff);
            for part in SAMPLES {
                let [coulomb, density] = self.average(i, &shells, view.coarse, part * place.radius);
                let r = if part < 1.0 { part * place.radius } else { f64::INFINITY };
                values.push((r, coulomb + exchange(self.alpha, density) - constant));
            }
        }
        Ok(values)
    }

    /// Possible effect of what the tables do not contain on the potential beyond the radius `from`.
    pub fn ends(&self, spheres: &[Sphere], from: f64) -> f64 {
        let (mut mean, mut single) = (0.0, 0.0_f64);
        for (place, sphere) in self.places.iter().zip(spheres) {
            let atom = &self.atoms[place.kind];
            let [j0, j2, j3, outer] = atom.table.tail();
            let per_volume = if self.lattice.periodic == 3 { FOUR_PI * j3 } else { 2.0 * PI * j2 };
            mean += FOUR_PI * per_volume / self.lattice.volume;
            let tail = exchange(self.alpha, sphere.density) - exchange(self.alpha, sphere.density + 12.0 * outer);
            // The change below the first radius moves a few electrons, their potential falls with 1/r.
            let core = atom.core * (atom.table.first / from).min(1.0);
            single = single.max(FOUR_PI * j0 + tail + core + atom.scaled(from));
        }
        mean + single
    }
}

/// An error if there is not enough memory for `count` things of some bytes. Without this question
/// before, the program would stop when it needs them.
pub(crate) fn memory(count: usize, bytes: usize) -> Result<(), Fault> {
    let mut all: Vec<u8> = vec![];
    let enough = all.try_reserve_exact(count.saturating_mul(bytes)).is_ok();
    std::hint::black_box(&all); // a compiler can remove memory which is not used
    if enough {
        Ok(())
    } else {
        Err(Fault::new(Error::Memory, count as f64 * bytes as f64))
    }
}

fn gcd(a: i64, b: i64) -> i64 {
    if b == 0 {
        a.abs()
    } else {
        gcd(b, a % b)
    }
}

/// Distance from the first atom at which the potentials of two neutral atoms at the distance d
/// are equal. The first one rises and the second one falls along the line between them.
fn crossing(first: &Table, second: &Table, d: f64) -> f64 {
    let (mut low, mut high) = (0.0, d);
    loop {
        let middle = 0.5 * (low + high);
        if middle <= low || middle >= high {
            return low;
        }
        let difference = first.potential(middle) - second.potential(d - middle);
        if difference == 0.0 {
            return middle;
        } else if difference < 0.0 {
            low = middle;
        } else {
            high = middle;
        }
    }
}
