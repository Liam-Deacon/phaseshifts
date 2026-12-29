//! Muffin-tin potential of a crystal or a slab: the sum of the densities and Coulomb potentials
//! of free atoms, averaged over spheres around each atom, with local exchange, relative to a
//! constant between the spheres. Bohr and Hartree, attractive = negative.

use crate::atom::Atom;
use crate::error::Fault;
use crate::exchange::exchange;
use crate::lattice::Vector;
use crate::setup::{memory, Place, Region, Setup, View};
use crate::{Error, Potential};

/// The limit for the error is about radii beyond this one. Nearer to the nucleus an electron is so fast
/// that the phases depend much less on the potential.
const OUTSIDE: f64 = 0.5;

/// One atom of the cell.
#[repr(C)]
#[derive(Clone, Copy, Debug)]
pub struct Site {
    /// Cartesian coordinates in Bohr.
    pub position: [f64; 3],
    /// Muffin-tin radius in Bohr, or 0: then the Coulomb potentials of the free atoms are equal
    /// where two spheres would touch, and equal atoms share their distance equally.
    pub radius: f64,
    /// Index in the list of atoms.
    pub kind: u32,
}

/// The exchange part of the constant between the spheres.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Constant {
    /// A: mean of the exchange potential of the local density.
    Mean,
    /// B: exchange potential of the mean density.
    MeanDensity,
}

/// Where the constant of a slab comes from. The space with the vacuum is never averaged.
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum SlabConstant {
    /// S1: from the result for the bulk crystal with the same atoms and radii, which must also be in
    /// the middle of the slab. With ions it must contain a complete repeat of the bulk and one more plane.
    Bulk,
    /// S3: mean between the planes which touch the outermost spheres. For a single layer. For
    /// a thicker slab the error falls only like 1/(number of layers).
    Planes,
}

/// Sampling, energy reference and error thresholds used to build the spherical potentials.
#[derive(Clone, Copy, Debug)]
pub struct CrystalOptions {
    /// Exchange factor alpha. Usually 2/3 (Kohn and Sham) to 1 (Slater), accepted from 0 to 1.5.
    pub exchange: f64,
    /// Number of radii for each sphere, with equal steps of ln r.
    pub points: usize,
    /// First output point in Bohr. It must be positive, within each density table and below every sphere radius.
    pub first_radius: f64,
    /// Largest allowed estimate of the numerical error, [`Summary::error`], in Hartree.
    pub max_error: f64,
    /// How to average exchange between spheres. This choice changes the energy zero in Hartree.
    pub constant: Constant,
    /// Source of the slab energy zero. The bulk option requires a matching crystal.
    pub slab: SlabConstant,
    /// Accept spheres which overlap. Multiple scattering treats them only approximately.
    pub allow_overlap: bool,
}

impl Default for CrystalOptions {
    fn default() -> Self {
        CrystalOptions {
            exchange: 2.0 / 3.0,
            points: 600,
            first_radius: 1e-5,
            max_error: 1e-5,
            constant: Constant::Mean,
            slab: SlabConstant::Bulk,
            allow_overlap: false,
        }
    }
}

impl CrystalOptions {
    fn check(&self) -> Result<(), Error> {
        let good = (0.0..=1.5).contains(&self.exchange)
            && (7..=1_000_000).contains(&self.points)
            && self.first_radius > 0.0
            && (1e-12..=1.0).contains(&self.max_error);
        if good {
            Ok(())
        } else {
            Err(Error::CrystalOptions)
        }
    }
}

/// Values for the whole crystal or slab, in Hartree and Bohr.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Summary {
    /// The constant between the spheres which was subtracted, `mean` or `mean_density`.
    pub constant: f64,
    /// Definition A: mean of the Coulomb and exchange potential between the spheres.
    pub mean: f64,
    /// Definition B: mean Coulomb potential, and exchange potential of the mean density.
    pub mean_density: f64,
    /// Mean Coulomb potential between the spheres.
    pub coulomb: f64,
    /// Mean density between the spheres.
    pub density: f64,
    /// Volume between the spheres of the cell. 0 for a slab with the constant of the bulk.
    pub volume: f64,
    /// All neighbours up to this distance are included.
    pub cutoff: f64,
    /// Estimate of the numerical error of the constant and of all potentials beyond 0.5 Bohr: the sum
    /// of the next five.
    pub error: f64,
    /// Change with every second point of the density tables, and effect of their rounding.
    pub table_error: f64,
    /// Change with more neighbours, and estimate of the rest.
    pub cutoff_error: f64,
    /// Change of the integral between the spheres with more points.
    pub integral_error: f64,
    /// Difference of two different calculations of the mean values.
    pub check_error: f64,
    /// Effect of missing electrons, of the range below the first radius and beyond the last one.
    pub ends_error: f64,
    /// The same estimate for all radii. The phases depend much less on the potential near the nucleus.
    pub inner_error: f64,
    /// Only for a slab with the constant of the bulk, not a part of `error`: the largest difference of
    /// the potential at the radius between the atoms of the two deepest layers (the deepest one if the
    /// next one is the surface) and the bulk.
    pub slab_error: f64,
    /// Potential of an electron above a slab of ions minus the one below. Above is the side to which
    /// the cross product of both lattice vectors points, so their order changes the sign.
    pub dipole: f64,
    /// No place between the spheres is farther than this from the nearest sphere. The largest distance
    /// can be a little smaller. For a slab with the constant of the bulk half of the largest distance
    /// along the normal without spheres.
    pub gap: f64,
    /// The lattice vectors of the input, for a slab the third one is 0.
    pub cell: [[f64; 3]; 3],
    /// Sum of the numbers in [`Warning`].
    pub warnings: i32,
    /// Number of sites per cell, including repeated kinds. Use it to size the sphere array.
    pub sites: i32,
}

/// Values for one sphere.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Sphere {
    /// As in the input.
    pub position: [f64; 3],
    /// Scattering boundary in Bohr after automatic radii have been resolved.
    pub radius: f64,
    /// Nuclear charge, for the solver of the phase shifts.
    pub charge: f64,
    /// Potential at the radius, relative to the constant.
    pub step: f64,
    /// Mean Coulomb potential at the radius in Hartree before subtracting the constant.
    pub coulomb: f64,
    /// Spherical mean electron density at the boundary in electrons per cubic Bohr.
    pub density: f64,
    /// Last radius of the density table which was used, see [`Atom::new`].
    pub table_end: f64,
    /// Zero-based index into the input atom list. Sites of one kind may scatter differently.
    pub kind: i32,
    /// First site of the same kind with the same potential within 1e-8, or the site itself.
    pub same_as: i32,
}

/// Signs of a mistake in the input which does not stop the calculation.
#[repr(i32)]
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum Warning {
    /// Rescaling changed the integrated count by more than 0.001 electrons. Check units and table ends.
    Electrons = 1,
    /// Two centres are closer than 1.4 Bohr. Check the lattice unit.
    ShortDistance = 2,
    /// The mean potential between spheres is below -1.2 Hartree, even if the chosen
    /// reference uses the mean density. Check distances and conversion to Bohr.
    DeepConstant = 4,
    /// A large gap suggests vacuum was included in a bulk average. Use two vectors for a slab.
    EmptySpace = 8,
    /// The density is unusually compact or diffuse. Check the radial unit and volume factor.
    AtomSize = 16,
    /// The vacuum energies differ by more than 1e-6 Hartree. Check the two terminations.
    Dipole = 32,
    /// The interior potential differs from bulk by more than 0.001 Hartree. Add layers or check the structure.
    SlabNotBulk = 64,
    /// Averaging between outer planes converges slowly for several layers. Supply a matching bulk.
    PlanesOfThickSlab = 128,
    /// The requested spheres intersect. Multiple scattering then needs an overlap approximation.
    Overlap = 256,
    /// Fewer than two interior layers remain. Agreement with the bulk may be misleading.
    ThinSlab = 512,
    /// The inner potential error estimate exceeds 0.01 Hartree. Check density resolution near the nucleus.
    InnerError = 1024,
}

impl Warning {
    /// All individual warning bits. A single calculation can set several at once.
    pub const ALL: [Warning; 11] = [
        Warning::Electrons,
        Warning::ShortDistance,
        Warning::DeepConstant,
        Warning::EmptySpace,
        Warning::AtomSize,
        Warning::Dipole,
        Warning::SlabNotBulk,
        Warning::PlanesOfThickSlab,
        Warning::Overlap,
        Warning::ThinSlab,
        Warning::InnerError,
    ];
}

/// Potentials of all spheres of a crystal or slab.
#[derive(Clone, Debug)]
pub struct Crystal {
    /// Cell geometry, energy zero in Hartree, error estimates and warning bits for the whole calculation.
    pub summary: Summary,
    /// In the order of the sites.
    pub spheres: Vec<Sphere>,
    curves: Vec<f64>,
    points: usize,
}

/// Radii and values inside one sphere. The last radius is the muffin-tin radius.
#[derive(Clone, Copy, Debug)]
pub struct Curves<'a> {
    /// Increasing radii in Bohr ending at the scattering boundary. Never prepend a zero for the phase solver.
    pub r: &'a [f64],
    /// Potential energy of an electron relative to the constant between the spheres.
    pub v: &'a [f64],
    /// Its Coulomb part, before the constant is subtracted.
    pub coulomb: &'a [f64],
    /// Density averaged over each spherical shell, in electrons per cubic Bohr.
    pub density: &'a [f64],
}

impl Crystal {
    /// Iterate over all active checks. A result with no warnings can still use the wrong units.
    pub fn warnings(&self) -> impl Iterator<Item = Warning> + '_ {
        Warning::ALL.into_iter().filter(|warning| self.summary.warnings & *warning as i32 != 0)
    }

    /// Borrow the radial tables for a zero-based site. Panics if the index is outside the site list.
    pub fn curves(&self, site: usize) -> Curves<'_> {
        let part = |k: usize| &self.curves[(4 * site + k) * self.points..][..self.points];
        Curves { r: part(0), v: part(1), coulomb: part(2), density: part(3) }
    }

    /// Energy for [`phases`](crate::phases), counted from the constant between the spheres, of an
    /// electron with the energy `vacuum` far away from the crystal, both in Hartree. This is the
    /// only shift between both energies, it must be made once.
    pub fn energy(&self, vacuum: f64) -> f64 {
        vacuum - self.summary.constant
    }

    /// The potential of one sphere for [`phases`](crate::phases): both use Bohr and Hartree with
    /// attraction negative, so nothing is converted. For the energies see [`energy`](Self::energy).
    pub fn potential(&self, site: usize) -> Result<Potential, Error> {
        let (Curves { r, v, .. }, sphere) = (self.curves(site), &self.spheres[site]);
        Potential::new(r, v, sphere.charge, sphere.radius, false)
    }
}

/// Potential of a crystal (`cell` with three vectors) or a slab (two vectors, no periodicity in
/// the direction normal to both). `bulk`: the result for the bulk crystal, needed for a slab with
/// [`SlabConstant::Bulk`]. The same kinds of atoms must have the same indices there.
pub fn crystal(
    atoms: &[Atom],
    cell: &[[f64; 3]],
    sites: &[Site],
    options: &CrystalOptions,
    bulk: Option<&Crystal>,
) -> Result<Crystal, Fault> {
    let points = options.points;
    let curves = || {
        memory(sites.len(), 32 * points)?;
        Ok(vec![0.0; 4 * points * sites.len()])
    };
    let bulk = bulk.map(|b| (&b.summary, &b.spheres[..]));
    let (summary, spheres, curves) = calculate(atoms, cell, sites, options, bulk, curves)?;
    Ok(Crystal { summary, spheres, curves, points })
}

/// `curves` gives the place for r, v, the Coulomb part and the density, `options.points` values each, for each
/// site. It is called after the checks of the atoms and sites, because it can need much memory.
pub(crate) fn calculate<T: AsMut<[f64]>>(
    atoms: &[Atom],
    cell: &[Vector],
    sites: &[Site],
    options: &CrystalOptions,
    bulk: Option<(&Summary, &[Sphere])>,
    curves: impl FnOnce() -> Result<T, Fault>,
) -> Result<(Summary, Vec<Sphere>, T), Fault> {
    options.check()?;
    let CrystalOptions { exchange: alpha, points, first_radius, max_error, .. } = *options;
    let mut warnings = 0;
    let mut warn = |warning: Warning, condition: bool| warnings |= if condition { warning as i32 } else { 0 };
    let mut setup = Setup::new(atoms, cell, sites, options)?;
    let slab = setup.lattice.periodic == 2;
    warn(Warning::ShortDistance, setup.shortest < 1.4);
    warn(Warning::Overlap, setup.overlap);
    for place in &setup.places {
        let atom = &atoms[place.kind];
        if atom.table.first > first_radius * (1.0 + 1e-9) {
            return Err(Fault::new(Error::TableStart, atom.table.first).at(place.kind, None));
        }
        warn(Warning::Electrons, atom.missing.abs() > 1e-3);
        let size = atom.compactness();
        warn(Warning::AtomSize, atom.electrons > 0.0 && !(0.53..=1.04).contains(&size));
    }

    let mut summary = Summary { sites: sites.len() as i32, ..Summary::default() };
    summary.cell[..cell.len()].copy_from_slice(cell);
    setup.add_ions()?;
    summary.dipole = setup.dipole;
    warn(Warning::Dipole, summary.dipole.abs() > 1e-6);

    // The radii of the result, from the first one to the one of the sphere
    let mut place = curves()?;
    let curves = place.as_mut();
    for (i, (place, r)) in setup.places.iter().zip(curves.chunks_exact_mut(4 * points)).enumerate() {
        let radius = place.radius;
        if !(radius > first_radius) {
            return Err(Fault::new(Error::SphereRadius, radius).at(i, None));
        }
        let step = libm::log(radius / first_radius) / (points - 1) as f64;
        let r = &mut r[..points];
        r.iter_mut().rev().enumerate().for_each(|(k, r)| *r = radius * libm::exp(-step * k as f64));
        (r[0], r[points - 1]) = (first_radius, radius);
        if !r.windows(2).all(|r| r[0] < r[1]) {
            return Err(Fault::from(Error::CrystalOptions).at(i, None));
        }
    }

    // A slab with the constant of the bulk. Mistakes are found here, before the long part.
    let bulk = match bulk {
        _ if !slab || options.slab == SlabConstant::Planes => None,
        None => return Err(Error::Bulk.into()),
        Some((from, bulk)) => Some((from, bulk, setup.fit(from, bulk)?)),
    };

    let (cutoff, rest) = setup.cutoff((1e-3 * max_error).min(1e-7))?;
    summary.cutoff = cutoff;
    let view = View { coarse: false, cutoff };

    // The constant between the spheres
    let region = if slab { Region::Planes } else { Region::Crystal };
    let cells = if bulk.is_none() { Some(setup.cells(region)?) } else { None };
    let goal = Some((max_error / 20.0).min(1e-5));
    let between = cells.as_ref().map(|cells| setup.between(view, cells, goal)).transpose()?;
    if let Some(between) = &between {
        summary.coulomb = between.coulomb;
        summary.density = between.density;
        summary.volume = between.volume;
        summary.mean = between.coulomb + between.exchange;
        summary.mean_density = between.coulomb + exchange(alpha, between.density);
        summary.integral_error = between.change;
        summary.check_error = between.check;
    }
    // The averages around each atom
    let mut spheres = vec![];
    for (i, (place, curves)) in setup.places.iter().zip(curves.chunks_exact_mut(4 * points)).enumerate() {
        let (kind, shells) = (place.kind, setup.shells(i, cutoff));
        for k in 0..points {
            let r = curves[k];
            let [coulomb, density] = setup.average(i, &shells, false, r);
            if !(coulomb.is_finite() && density.is_finite()) {
                return Err(Fault::from(Error::CrystalOptions).at(i, None));
            }
            for (part, value) in [coulomb + exchange(alpha, density), coulomb, density].into_iter().enumerate() {
                curves[(part + 1) * points + k] = value;
            }
        }
        let [coulomb, density] = [curves[3 * points - 1], curves[4 * points - 1]];
        spheres.push(Sphere {
            position: sites[i].position,
            radius: place.radius,
            charge: atoms[kind].charge,
            coulomb,
            density,
            table_end: atoms[kind].table.last,
            kind: kind as i32,
            ..Sphere::default()
        });
    }

    if let Some((from, bulk, fit)) = &bulk {
        // Both zeros are the same for neutral atoms. For ions they differ by a constant.
        let shift = fit.shift;
        summary = Summary {
            coulomb: from.coulomb + shift,
            density: from.density,
            mean: from.mean + shift,
            mean_density: from.mean_density + shift,
            slab_error: setup.difference(&spheres, bulk, fit),
            integral_error: from.error,
            ..summary
        };
        warn(Warning::SlabNotBulk, summary.slab_error > 1e-3);
        warn(Warning::ThinSlab, fit.layers < 2);
    }
    summary.constant = if options.constant == Constant::Mean { summary.mean } else { summary.mean_density };
    warn(Warning::DeepConstant, summary.mean < -1.2);
    // 1 to 2.2 Bohr in crystals, 2.8 in graphite
    summary.gap = cells.as_ref().map_or(0.0, |cells| cells.gap).max(0.5 * setup.gap());
    warn(Warning::EmptySpace, summary.gap > 3.0 || setup.hidden_vacuum());
    warn(Warning::PlanesOfThickSlab, slab && bulk.is_none() && setup.layers(|_| true).len() > 1);

    for (i, curves) in curves.chunks_exact_mut(4 * points).enumerate() {
        let v = &mut curves[points..2 * points];
        v.iter_mut().for_each(|v| *v -= summary.constant);
        spheres[i].step = v[points - 1];
    }
    for i in 0..spheres.len() {
        let v = |i: usize| &curves[(4 * i + 1) * points..][..points];
        let same = |j: &usize| {
            let (a, b) = (&spheres[i], &spheres[*j]);
            let near = |(x, y): (&f64, &f64)| (x - y).abs() <= 1e-8 * x.abs().max(1.0);
            a.kind == b.kind && (a.radius - b.radius).abs() <= 1e-8 && v(i).iter().zip(v(*j)).all(near)
        };
        spheres[i].same_as = (0..i).find(same).unwrap_or(i) as i32;
    }

    // Estimate of the numerical error, beyond a radius of each sphere and everywhere
    let now = setup.sample(view, cells.as_ref())?;
    let coarse = setup.sample(View { coarse: true, cutoff }, cells.as_ref())?;
    let more = setup.sample(View { coarse: false, cutoff: setup.more_neighbours(cutoff) }, cells.as_ref())?;
    let estimate = |from: f64| {
        let change = |other: &[(f64, f64)]| {
            let pairs = now.iter().zip(other).filter(|((r, _), _)| *r >= from);
            pairs.map(|((_, a), (_, b))| (a - b).abs()).fold(0.0, f64::max)
        };
        let rounding = |p: &Place| atoms[p.kind].rounding(alpha, from.max(first_radius).min(0.9 * p.radius), p.radius);
        let table_error = change(&coarse) + setup.places.iter().map(rounding).fold(0.0, f64::max);
        let (cutoff_error, ends_error) = (rest + change(&more), setup.ends(&spheres, from));
        let error = table_error + cutoff_error + summary.integral_error + summary.check_error + ends_error;
        Summary { error, table_error, cutoff_error, ends_error, ..summary }
    };
    summary = Summary { inner_error: estimate(0.0).error, ..estimate(OUTSIDE) };
    warn(Warning::InnerError, summary.inner_error > 1e-2);
    summary.warnings = warnings;
    if !(summary.error <= max_error) {
        let table = summary.table_error + summary.ends_error > 0.5 * summary.error;
        return Err(Fault::new(if table { Error::TableAccuracy } else { Error::Accuracy }, summary.error));
    }
    Ok((summary, spheres, place))
}
