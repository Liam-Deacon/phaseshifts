//! Electron density of a free atom or ion: each electron moves in the potential of the nucleus and of
//! the mean density of all electrons, with local exchange and correlation. Bohr and Hartree.
//!
//! D(r) = 4 pi r^2 n(r) is the sum of P^2 + Q^2 over all electrons, and x = r V + Z the part of r V from
//! the electrons. x is the unknown: the density of the levels in x must give the same x again. Hartree-Fock
//! begins with such a density, see hartree_fock.rs.

use crate::atom::Atom;
use crate::bound::{gamma, square, Field};
use crate::configuration::{configuration, Shell};
use crate::error::Fault;
use crate::exchange::{correlation, relativistic_exchange};
use crate::gauss::gauss;
use crate::mesh::Mesh;
use crate::Error;
use std::f64::consts::PI;

mod hartree_fock;

/// Largest number of electrons which can be neglected far away, for an atom with at least one, and the
/// same for the largest mesh. The number is only an estimate.
const FEW: [f64; 2] = [1e-10, 1e-8];
/// Largest change of x in the last iteration. In very large shells rounding can hide the last digit, so
/// the second value is for the largest number of iterations.
const TOLERANCE: [f64; 2] = [1e-10, 1e-9];
/// The same for the start of Hartree-Fock.
const START: [f64; 2] = [1e-2, f64::INFINITY];
/// Other starts of Hartree-Fock for an ion in a sphere: r of the last shell is multiplied with these numbers, for
/// j = l - 1/2 and for l + 1/2. In a wide sphere both can have very different orbitals. Then there are several
/// solutions, and small details of the start choose one of them.
const OTHER_STARTS: [[f64; 2]; 2] = [[1.5, 0.8], [1.5, 0.7]];
/// Largest radius of a sphere with Hartree-Fock. In wider ones the other starts did not find every second solution.
const WIDE: f64 = 5.0;
/// End of the mesh in Bohr. It is moved up to the second value if electrons are beyond.
const END: [f64; 2] = [60.0, 200.0];
const STEPS: std::ops::RangeInclusive<f64> = 0.002..=0.05;
/// Largest relative error of the number of electrons and of the sum of r^2 with the interpolation for the
/// crystal. The exchange potential changes by a third of it, so by less than the 1e-5 Hartree which
/// `CrystalOptions` allow. Ground states have at most 2.5e-7, with the largest step.
const INTERPOLATION: f64 = 1e-5;

/// Exchange and correlation of the electrons of a free atom. The numbers are the ones of the C interface.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
#[non_exhaustive]
pub enum AtomModel {
    /// Local density: exchange of a relativistic electron gas, correlation of Vosko, Wilk and Nusair.
    Relativistic = 0,
    /// The same with the exchange of an electron gas without relativity.
    Local = 1,
    /// This exchange without correlation (X-alpha).
    ExchangeOnly = 2,
    /// Exact exchange in the free atom, relativistic, mean over all states of the configuration. No
    /// correlation and no Breit interaction, and `exchange` is not used. It changes only the density of the
    /// free atom, the exchange of the scattered electron is in [`CrystalOptions`](crate::CrystalOptions). It is
    /// another model and not a better one in every case, so compare both. The guide in docs/details.md says how large the
    /// difference is. Free H-, F-, Cl-, Br- and I- are bound, O2- is not and needs a sphere.
    HartreeFock = 3,
}

/// Free atom model and controls for the radial mesh and iteration. Invalid ranges stop the calculation.
#[derive(Clone, Copy, Debug)]
pub struct AtomOptions {
    /// Treatment of exchange and correlation within the atom. It does not set crystal exchange.
    pub model: AtomModel,
    /// Factor alpha of the local exchange, 0 to 1.5: 2/3 (Kohn and Sham), 1 (Slater). Not for Hartree-Fock.
    pub exchange: f64,
    /// Watson sphere: a positive charge and a radius in Bohr. Only for negative ions, it holds their electrons.
    /// With Hartree-Fock the radius is at most 5, because wider spheres can have several solutions. Crystals need
    /// about 2 to 4.3.
    pub sphere: Option<(f64, f64)>,
    /// In Hartree units, at least 1.1 times the nuclear charge. A very large value gives the result without
    /// relativity.
    pub speed_of_light: f64,
    /// Largest step of ln r, 0.002 to 0.05, for Hartree-Fock to 0.025. The real one is a little smaller, so
    /// that it fits to the end of the mesh, or up to a third smaller, so that it fits to a sphere too. A result
    /// which does not pass its tests is calculated again with half of it. This happens if a node of the
    /// density lies outside of all other electrons, never for a ground state.
    pub step: f64,
    /// Iteration limit from 1 to 10000. Reaching it without consistency gives an error instead of a density.
    pub max_iterations: usize,
}

impl Default for AtomOptions {
    fn default() -> Self {
        AtomOptions {
            model: AtomModel::Relativistic,
            exchange: 2.0 / 3.0,
            sphere: None,
            speed_of_light: 137.035999177,
            step: 0.0125,
            max_iterations: 100,
        }
    }
}

/// One level of a free atom, in the order of [`configuration`] and not of your shells. The electrons of a shell are
/// spread over j in the ratio 2j + 1.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Level {
    /// Principal quantum number of the occupied shell, starting at 1.
    pub n: u32,
    /// Orbital angular momentum index, from 0 for s to 3 for f.
    pub l: u32,
    /// 2 j
    pub two_j: u32,
    /// Electron count in this level. Splitting a shell across j can give fractional values.
    pub electrons: f64,
    /// Level energy in Hartree without rest energy. It is not a measured ionisation energy.
    pub energy: f64,
}

/// Values for the whole atom, in Hartree and Bohr.
#[repr(C)]
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct AtomSummary {
    /// Nuclear charge.
    pub charge: f64,
    /// Number of electrons, equal to nuclear charge minus ionic charge.
    pub electrons: f64,
    /// Total energy without the rest energy and without `sphere`, the sum of the next four.
    pub total: f64,
    /// Kinetic energy in Hartree, excluding rest energy.
    pub kinetic: f64,
    /// Attraction to the point nucleus in Hartree. A finite nuclear size is outside this model.
    pub nuclear: f64,
    /// Direct electrostatic energy of electron pairs in Hartree.
    pub hartree: f64,
    /// Exchange and correlation energy in Hartree. Hartree-Fock omits correlation.
    pub exchange_correlation: f64,
    /// Energy of the electrons in the potential of the Watson sphere.
    pub sphere: f64,
    /// Sum of r^2 over all electrons.
    pub square_radius: f64,
    /// Difference of both sides of the virial theorem, only 0 for the right density.
    pub virial: f64,
    /// Estimated numerical error of the total energy: 1/14 of the change with every second point, or
    /// `virial` if it is larger. It is no limit, docs/details.md says what was measured.
    pub total_error: f64,
    /// The largest error of a level in the same way, but without `virial`. For excited atoms the real error was
    /// up to 118 times larger, but at most 1.1e-6 Hartree (with the default step).
    pub level_error: f64,
    /// Iterations used to reach consistency. Convergence alone does not prove the solution is unique.
    pub iterations: i32,
    /// Number of samples in each radial array.
    pub points: i32,
    /// Number of occupied levels, counting each distinct j separately.
    pub levels: i32,
}

/// A free atom: the density n(r) in electrons per cubic Bohr, as [`Atom::new`] takes it.
#[derive(Clone, Debug)]
pub struct FreeAtom {
    /// Particle counts, energy balance and numerical checks. The error estimates do not include model choice.
    pub summary: AtomSummary,
    /// Occupied levels in table order. Match by quantum numbers rather than the input row.
    pub levels: Vec<Level>,
    /// Increasing positive sample radii in Bohr. Use these same points with the density.
    pub r: Vec<f64>,
    /// Spherical density of both spins in electrons per cubic Bohr, without the radial volume factor.
    pub density: Vec<f64>,
}

impl FreeAtom {
    /// The atom for [`crystal`](crate::crystal()).
    pub fn atom(&self) -> Result<Atom, Fault> {
        Atom::new(&self.r, &self.density, self.summary.charge, self.summary.electrons)
    }
}

/// Density and energies of the atom with the nuclear charge `z` (1 to 103) and `z - charge` electrons.
/// `shells`: how many electrons are in each shell, from 0 to 2(2l + 1), also fractions. They stay there, so
/// a hole in an inner shell stays too. None: the defaults from [`configuration`].
pub fn free_atom(z: u32, charge: f64, shells: Option<&[Shell]>, options: &AtomOptions) -> Result<FreeAtom, Fault> {
    let AtomOptions { exchange, step, speed_of_light: c, max_iterations, .. } = *options;
    let (sphere, radius) = options.sphere.unwrap_or((0.0, 1.0));
    if !(1..=103).contains(&z) {
        return Err(Fault::new(Error::NuclearCharge, z as f64));
    }
    // nearer to Z the integrals over the density at the nucleus are not accurate
    if !(c.is_finite() && c >= 1.1 * z as f64) {
        return Err(Error::SpeedOfLight.into());
    }
    let good = (0.0..=1.5).contains(&exchange)
        && STEPS.contains(&step)
        && (step <= 0.025 || options.model != AtomModel::HartreeFock) // the coarse mesh has at most 0.05
        && (1..=10_000).contains(&max_iterations)
        && (0.0..=10.0).contains(&sphere)
        && (0.5..=50.0).contains(&radius)
        && (options.sphere.is_none() || sphere > 0.0);
    if !good {
        return Err(Error::AtomOptions.into());
    }
    if !charge.is_finite() {
        return Err(Error::ElectronCount.into());
    }
    if options.sphere.is_some() && (charge >= 0.0 || options.model == AtomModel::HartreeFock && radius > WIDE) {
        return Err(Error::WatsonSphere.into());
    }
    let table = if charge == (charge as i32) as f64 { configuration(z, charge as i32) } else { None };
    let shells = shells.or(table.as_deref()).ok_or(Fault::new(Error::NoConfiguration, charge))?;
    let exact = options.model == AtomModel::HartreeFock;
    let rounded = |shell: &Shell| Shell { electrons: whole(shell.electrons), ..*shell };
    let shells: Vec<Shell> = if exact { shells.iter().map(rounded).collect() } else { shells.to_vec() };
    let electrons = z as f64 - charge;
    let setting = Setting {
        exact,
        z: z as f64,
        electrons,
        // Hartree-Fock starts with this exchange, and with a neutral atom for a negative ion
        exchange: if exact { 0.8 } else { exchange },
        part: if exact { ((z as f64 + sphere) / electrons).min(1.0) } else { 1.0 },
        last: (charge + 1.0).max(1.0),
        few: FEW.map(|few| few * electrons.min(1.0)),
        c: options.speed_of_light.min(1e9), // larger ones would only lose digits
        sphere: options.sphere.unwrap_or((0.0, 1.0)),
        options,
    };
    let levels = levels(&shells, electrons)?;
    if exact {
        hartree_fock::check(&shells)?;
    }
    let mut step = step;
    loop {
        match calculate(&setting, &levels, step) {
            Err(fault) if fault.error == Error::SelfTest && step > *STEPS.start() => {
                step = (0.5 * step).max(*STEPS.start());
            }
            Err(fault) if charge < 0.0 && fault.error == Error::NotBound => {
                return Err(Fault { error: Error::NegativeIon, ..fault });
            }
            result => return result,
        }
    }
}

fn calculate(setting: &Setting, levels: &[Level], step: f64) -> Result<FreeAtom, Fault> {
    let options = setting.options;
    let mut end = END[0];
    let run = loop {
        let mesh = Mesh::new(1e-6 / setting.z, step, end, options.sphere.map(|sphere| sphere.1));
        let few = setting.few[(end == END[1]) as usize];
        let attempt = |run: &mut Run, second| {
            let result = run.attempt(second);
            // Hartree-Fock can fail only because the mesh is too short
            if setting.exact && end < END[1] && result.is_err() {
                run.beyond(few).and(result)
            } else {
                result
            }
        };
        let mut run = Run::new(setting, mesh, levels);
        let mut result = attempt(&mut run, false);
        let last = |error| error == Error::LongTail || (setting.exact && error == Error::NotBound);
        if matches!(result, Err(fault) if !last(fault.error)) {
            run = Run::new(setting, run.mesh, levels);
            result = attempt(&mut run, true);
        }
        match result.and_then(|()| run.beyond(few)) {
            Err(fault) if fault.error == Error::LongTail && end < END[1] => end = (1.6 * end).min(END[1]),
            result => break result.map(|()| run)?,
        }
    };
    if let (true, Some((_, radius))) = (setting.exact, options.sphere) {
        let size = run.energies().0.square_radius;
        let mut first = Run::new(setting, Mesh::new(1e-6 / setting.z, 0.025, END[1], Some(radius)), levels);
        let begun = first.converge(0.4, 6, 20, START);
        for start in OTHER_STARTS {
            let mut other = first.clone();
            other.stretch(start);
            other.first_levels();
            let done = begun.and_then(|()| other.hartree_fock(0.5, options.max_iterations * 5 / 2));
            if done.is_err() || (other.energies().0.square_radius / size - 1.0).abs() > 1e-5 {
                return Err(Error::WatsonSphere.into());
            }
        }
    }
    let mut coarse = Run::new(setting, run.mesh.half(), &run.levels);
    if setting.exact {
        coarse.orbitals = run.orbitals.iter().map(|u| u.iter().step_by(2).copied().collect()).collect();
        coarse.hartree_fock(1.0, options.max_iterations)?;
    } else {
        coarse.x = run.x.iter().step_by(2).copied().collect();
        coarse.attempt(false)?;
    }
    run.result(&coarse)
}

/// The levels of the shells which are not empty.
fn levels(shells: &[Shell], electrons: f64) -> Result<Vec<Level>, Fault> {
    for (i, &Shell { n, l, electrons }) in shells.iter().enumerate() {
        let fits = (1..=8).contains(&n) && l < n.min(4) && (0.0..=(4 * l + 2) as f64).contains(&electrons);
        let before = shells[..i].iter().position(|shell| (shell.n, shell.l) == (n, l));
        if !fits || before.is_some() {
            return Err(Fault::new(Error::Shell, electrons).at(i, before));
        }
    }
    // Rounding depends on the order, and a result must not: the order of `configuration`
    let mut shells = shells.to_vec();
    shells.sort_by_key(|shell| (shell.n + shell.l.saturating_sub(1), [2, 3, 1, 0][shell.l as usize]));
    let sum = shells.iter().fold(0.0, |sum, shell| sum + shell.electrons);
    if !(electrons > 0.0 && (sum - electrons).abs() <= 1e-9 * electrons) {
        return Err(Fault::new(Error::ElectronCount, sum));
    }
    let mut levels = vec![];
    for Shell { n, l, electrons } in shells {
        for (two_j, places) in [((2 * l).max(1) - 1, 2 * l), (2 * l + 1, 2 * l + 2)] {
            let electrons = electrons * places as f64 / (4 * l + 2) as f64;
            if electrons > 0.0 {
                levels.push(Level { n, l, two_j, electrons, energy: 0.0 });
            }
        }
    }
    Ok(levels)
}

struct Setting<'a> {
    /// The model is Hartree-Fock.
    exact: bool,
    z: f64,
    electrons: f64,
    /// Factor of the local exchange, and of the density which makes the potential.
    exchange: f64,
    part: f64,
    /// Charge which the last electron sees far away.
    last: f64,
    /// Numbers of electrons which can be neglected.
    few: [f64; 2],
    c: f64,
    sphere: (f64, f64),
    options: &'a AtomOptions,
}

/// The calculation on one mesh.
#[derive(Clone)]
struct Run<'a> {
    setting: &'a Setting<'a>,
    mesh: Mesh,
    levels: Vec<Level>,
    /// P and Q of each level.
    orbitals: Vec<Vec<[f64; 2]>>,
    x: Vec<f64>,
    /// The levels belong to the smaller one of x and this value.
    cut: f64,
    /// D, r times the Coulomb potential of the electrons, energy and potential of exchange and correlation.
    density: Vec<f64>,
    coulomb: Vec<f64>,
    gas: Vec<[f64; 2]>,
    iterations: i32,
}

impl<'a> Run<'a> {
    /// Starts with the potential of the statistical model of an atom in the form of Moliere, and the charge
    /// `last` far away. With this start no level was missing for a moment in any atom of the table.
    fn new(setting: &'a Setting, mesh: Mesh, levels: &[Level]) -> Self {
        let start = |r: &f64| {
            let part = |a: f64, b: f64| a * libm::exp(-b * r * libm::cbrt(setting.z) / 0.88534);
            (setting.z - setting.last) * (1.0 - part(0.1, 6.0) - part(0.55, 1.2) - part(0.35, 0.3))
        };
        Run {
            setting,
            x: mesh.r.iter().map(start).collect(),
            orbitals: vec![vec![[0.0; 2]; mesh.r.len()]; levels.len()],
            mesh,
            levels: levels.to_vec(),
            cut: f64::INFINITY,
            density: vec![],
            coulomb: vec![],
            gas: vec![],
            iterations: 0,
        }
    }

    /// Levels in the potential x.
    fn solve(&mut self) -> Result<(), Fault> {
        let Setting { z, c, sphere, .. } = *self.setting;
        let x: Vec<f64> = self.x.iter().map(|x| x.min(self.cut)).collect();
        let field = Field::new(&self.mesh, &x, z, c, sphere);
        for (level, orbital) in self.levels.iter_mut().zip(&mut self.orbitals) {
            let Level { n, l, energy, .. } = *level;
            let fault = |error| Fault::from(error).at(n as usize, Some(l as usize));
            level.energy = field.level([n, l], level.kappa(), energy, orbital).map_err(fault)?;
        }
        Ok(())
    }

    /// Density of the levels times a factor, and its Coulomb potential.
    fn set_density(&mut self, factor: f64) {
        let r = &self.mesh.r;
        let mut density = vec![0.0; r.len()];
        for (level, orbital) in self.levels.iter().zip(&self.orbitals) {
            density.iter_mut().zip(orbital).for_each(|(d, o)| *d += factor * level.electrons * square(*o));
        }
        let inside = self.mesh.running(|i| density[i]);
        let outside = self.mesh.running(|i| density[i] / r[i]);
        let start = density[0] * r[0] / (2.0 * gamma(1.0, self.setting.z, self.setting.c) + 1.0);
        let all = outside[r.len() - 1];
        self.coulomb = (0..r.len()).map(|i| start + inside[i] + r[i] * (all - outside[i])).collect();
        self.density = density;
    }

    /// Density of the levels, and the change of x which it makes.
    fn change(&mut self) -> Vec<f64> {
        self.set_density(self.setting.part);
        let (r, options) = (&self.mesh.r, self.setting.options);
        let light = matches!(options.model, AtomModel::Relativistic | AtomModel::HartreeFock);
        let light = if light { self.setting.c } else { f64::INFINITY };
        let gas = |(r, d): (&f64, &f64)| {
            let n = d / (4.0 * PI * r * r);
            let exchange = relativistic_exchange(self.setting.exchange, n, light);
            let correlation = if options.model == AtomModel::ExchangeOnly { [0.0; 2] } else { correlation(n) };
            [exchange[0] + correlation[0], exchange[1] + correlation[1]]
        };
        self.gas = r.iter().zip(&self.density).map(gas).collect();
        (0..r.len()).map(|i| self.coulomb[i] + r[i] * self.gas[i][1] - self.x[i]).collect()
    }

    /// The whole calculation from the start of `new`, the second try with smaller steps.
    fn attempt(&mut self, second: bool) -> Result<(), Fault> {
        let most = self.setting.options.max_iterations;
        let iterations = if second { most * 5 / 2 } else { most };
        if self.setting.exact {
            self.converge(0.4, 6, 20, START)?;
            self.first_levels();
            return self.hartree_fock(if second { 0.5 } else { 1.0 }, iterations);
        }
        let (part, memory) = if second { (0.3, 0) } else { (0.4, 6) };
        self.converge(part, memory, iterations, TOLERANCE)
    }

    /// Repeats until x does not change, with a `part` of each change and the method of Anderson for the last
    /// `memory` steps (D. G. Anderson, J. ACM 12, 547 (1965)). At the end levels and density belong to x.
    fn converge(&mut self, part: f64, memory: usize, iterations: usize, enough: [f64; 2]) -> Result<(), Fault> {
        let mut history: Vec<[Vec<f64>; 2]> = vec![];
        let mut largest = f64::INFINITY;
        for i in 1..=iterations {
            self.iterations += 1;
            let mut solved = self.solve();
            if self.setting.exact && matches!(solved, Err(fault) if fault.error == Error::NotBound) {
                // Each electron sees at least one charge from now on, so that every level exists
                self.cut = (self.setting.z.min(self.setting.electrons) - 1.0).max(0.0);
                solved = self.solve();
            }
            solved?;
            let change = self.change();
            let before = largest;
            largest = change.iter().map(|x| x.abs()).fold(0.0, f64::max);
            if !change.iter().sum::<f64>().is_finite() {
                return Err(Error::NoResult.into());
            }
            if largest < enough[0] || (i == iterations && largest < enough[1]) {
                return Ok(());
            }
            // the steps far from the solution do not help near to it
            if largest < 1.0 && before >= 1.0 {
                history.clear();
            }
            let r = &self.mesh.r;
            mix(&mut self.x, &mut history, change, part, |i| r[i] / (r[i] + 1e-3));
            history.truncate(memory);
        }
        Err(Fault::new(Error::NotConverged, largest))
    }

    /// The electrons beyond the end of the mesh.
    fn beyond(&self, few: f64) -> Result<(), Fault> {
        let (r, end) = (&self.mesh.r, self.mesh.r.len() - 1);
        let sum = |f: &dyn Fn(&Level, &[[f64; 2]]) -> f64| -> f64 {
            self.levels.iter().zip(&self.orbitals).map(|(level, u)| f(level, u)).sum()
        };
        let beyond = if self.setting.exact {
            // The density goes on falling as between the last two points (14). Far away it is only rounding,
            // so the length is at most the last radius
            let density = |i: usize| sum(&|level, u| level.electrons * square(u[i]));
            let slope = libm::log(density(end - 1) / density(end)) / (r[end] - r[end - 1]);
            density(end) / slope.max(1.0 / r[end])
        } else {
            // The density of a level falls as exp(-2 sqrt(-2E) r)
            sum(&|level, u| level.electrons * square(u[end]) / (-8.0 * level.energy).sqrt())
        };
        (beyond <= few).then_some(()).ok_or(Fault::new(Error::LongTail, beyond))
    }

    /// Energies, and the largest error in the virial theorem of a single level.
    fn energies(&self) -> (AtomSummary, f64) {
        let (Mesh { r, sphere: at, .. }, density) = (&self.mesh, &self.density);
        let Setting { z, c, electrons, sphere: (charge, radius), .. } = *self.setting;
        let field = Field::new(&self.mesh, &self.x, z, c, (0.0, 1.0));
        let power = 2.0 * gamma(1.0, z, c);
        let all = |f: &dyn Fn(usize) -> f64| self.mesh.integral(power, |i| density[i] * f(i));
        // The potential -charge/max(r, radius) has a kink. So this energy is calculated as the one of the
        // sphere in the potential of the electrons, and the other integrals end or begin at the kink.
        let sphere = 0.0 - charge * self.coulomb[*at] / r[*at];
        let outside = self.mesh.running(|i| density[i] / r[i]);
        let push = charge * (outside[r.len() - 1] - outside[*at]);
        let (mut band, mut small, mut worst) = (0.0, 0.0, 0.0_f64);
        for (level, orbital) in self.levels.iter().zip(&self.orbitals) {
            let power = 2.0 * gamma(level.kappa(), z, c);
            let own = 2.0 * c * c * self.mesh.integral(power, |i| orbital[i][1] * orbital[i][1]);
            // the theorem for one level is not true in Hartree-Fock
            if !self.setting.exact {
                let force = self.mesh.integral(power, |i| field.slope[i] * square(orbital[i]));
                let pull = charge / radius * self.mesh.running(|i| square(orbital[i]))[*at];
                worst = worst.max((force - pull - own - level.energy).abs());
            }
            band += level.electrons * level.energy;
            small += level.electrons * own;
        }
        let nuclear = -z * self.mesh.integral(power - 1.0, |i| density[i] / r[i]);
        let hartree = 0.5 * all(&|i| self.coulomb[i] / r[i]);
        let exchange_correlation = all(&|i| self.gas[i][0]);
        // x made the levels, so the attraction of the nucleus cancels exactly
        let total = band - all(&|i| self.x[i] / r[i]) - sphere + hartree + exchange_correlation;
        let kinetic = total - hartree - exchange_correlation - nuclear;
        let gas = 3.0 * all(&|i| self.gas[i][0] - self.gas[i][1]);
        let summary = AtomSummary {
            charge: z,
            electrons,
            total,
            kinetic,
            nuclear,
            hartree,
            exchange_correlation,
            sphere,
            square_radius: all(&|i| r[i] * r[i]),
            virial: kinetic + small + nuclear + hartree - gas - push,
            iterations: self.iterations,
            ..AtomSummary::default()
        };
        (summary, worst)
    }

    /// The table for the crystal, after tests of the result. `coarse`: the same with every second point.
    fn result(self, coarse: &Run) -> Result<FreeAtom, Fault> {
        let (&Setting { z, electrons, few, .. }, all) = (self.setting, &self.mesh.r);
        let ((mut summary, worst), (other, _)) = (self.energies(), coarse.energies());
        let total_error = (summary.total - other.total).abs() / 14.0;
        summary.total_error = total_error.max(summary.virial.abs());
        let changes = self.levels.iter().zip(&coarse.levels).map(|(a, b)| (a.energy - b.energy).abs());
        summary.level_error = changes.fold(0.0, f64::max) / 14.0;

        let inside = self.mesh.running(|i| self.density[i]);
        let end = inside.iter().position(|x| *x > inside[all.len() - 1] - few[0]).unwrap_or(all.len() - 1);
        let r = all[..=end].to_vec();
        let density: Vec<f64> = r.iter().zip(&self.density).map(|(r, d)| d / (4.0 * PI * r * r)).collect();
        let bad = |test: usize, value: f64| Fault::new(Error::SelfTest, value).at(test, None);
        let atom = Atom::new(&r, &density, z, electrons).map_err(|_| bad(0, 0.0))?;
        // Electrons and sum of r^2 with the interpolation for the crystal. Another function than n could have
        // the right number of electrons only by chance.
        let mut sums = [0.0; 2];
        let rule = gauss(3);
        for (r, (part, weight)) in r.windows(2).flat_map(|r| rule.iter().map(move |point| (r, point))) {
            let (length, at) = (r[1] - r[0], r[0] + part * (r[1] - r[0]));
            let electrons = 4.0 * PI * at * at * atom.density(at) * weight * length;
            sums = [sums[0] + electrons, sums[1] + electrons * at * at];
        }
        let least = 1e-6 * (1e-3 * z * z).max(1.0);
        let energy = least + 100.0 * total_error;
        // For Hartree-Fock the change with the coarse mesh instead of `worst`. It falls as the step to the power 4
        let ratio = (self.mesh.step / 0.0125).max(1.0);
        let change = (total_error, ratio * ratio * ratio * ratio * least);
        let levels = if self.setting.exact { change } else { (worst, energy) };
        let missing = atom.missing / electrons;
        let tests = [
            (missing, INTERPOLATION),
            (sums[0] * (1.0 - missing) / electrons - 1.0, INTERPOLATION),
            (sums[1] / summary.square_radius - 1.0, INTERPOLATION),
            levels,
            (summary.virial, energy),
        ];
        for (i, (value, allowed)) in tests.into_iter().enumerate() {
            if !(value.abs() <= allowed) {
                return Err(bad(i + 1, value));
            }
        }
        (summary.points, summary.levels) = (r.len() as i32, self.levels.len() as i32);
        Ok(FreeAtom { summary, levels: self.levels, r, density })
    }
}

/// The next x. The weights t of the steps before make the square of the mean change as small as possible,
/// with a `weight` for each point.
fn mix(x: &mut Vec<f64>, history: &mut Vec<[Vec<f64>; 2]>, change: Vec<f64>, part: f64, weight: impl Fn(usize) -> f64) {
    let count = history.len();
    let product =
        |a: &[f64], b: &[f64]| -> f64 { a.iter().zip(b).enumerate().map(|(i, (a, b))| weight(i) * a * b).sum() };
    let minus = |old: &[f64]| -> Vec<f64> { change.iter().zip(old).map(|(a, b)| a - b).collect() };
    let steps: Vec<Vec<f64>> = history.iter().map(|[_, old]| minus(old)).collect();
    let row = |a: &Vec<f64>| -> Vec<f64> { steps.iter().chain([&change]).map(|b| product(a, b)).collect() };
    let mut rows: Vec<Vec<f64>> = steps.iter().map(row).collect();
    let trace: f64 = (0..count).map(|i| rows[i][i]).sum();
    (0..count).for_each(|i| rows[i][i] += 1e-12 * trace / count as f64);
    solve(&mut rows, false); // the matrix is positive
    let mut next: Vec<f64> = x.iter().zip(&change).map(|(x, change)| x + part * change).collect();
    for ([old, _], (step, row)) in history.iter().zip(steps.iter().zip(&rows)) {
        for (i, next) in next.iter_mut().enumerate() {
            *next += row[count] * (old[i] - x[i] - part * step[i]);
        }
    }
    history.insert(0, [std::mem::replace(x, next), change]);
}

/// Gauss-Jordan elimination, with an exchange of rows if the matrix is not positive. The last column becomes
/// the solution. The result is the smallest pivot.
fn solve(rows: &mut [Vec<f64>], exchange: bool) -> f64 {
    let mut smallest = f64::INFINITY;
    for i in 0..rows.len() {
        let largest = (i..rows.len()).max_by(|a, b| rows[*a][i].abs().total_cmp(&rows[*b][i].abs()));
        rows.swap(i, largest.filter(|_| exchange).unwrap_or(i));
        smallest = smallest.min(rows[i][i].abs());
        let pivot: Vec<f64> = rows[i].iter().map(|x| x / rows[i][i]).collect();
        for row in rows.iter_mut() {
            let factor = row[i];
            row.iter_mut().zip(&pivot).for_each(|(x, p)| *x -= factor * p);
        }
        rows[i] = pivot;
    }
    smallest
}

/// Removes a difference from a whole number which is only rounding, as in 0.1 + 0.2.
fn whole(electrons: f64) -> f64 {
    let whole = electrons.round();
    if (electrons - whole).abs() < 1e-9 {
        whole
    } else {
        electrons
    }
}

impl Level {
    /// Electrons and places in the whole shell n, l.
    fn shell(&self) -> [f64; 2] {
        let places = (4 * self.l + 2) as f64;
        [whole(self.electrons * places / (self.two_j + 1) as f64), places]
    }

    /// The shell is full, or nearly, see [`hartree_fock::check`]. Without the rotation the levels are wrong by up to
    /// about 50 d^2 Hartree (U 1s).
    fn is_full(&self) -> bool {
        self.shell()[1] - self.shell()[0] < 1e-3
    }

    /// -(l + 1) for j = l + 1/2, l for j = l - 1/2
    fn kappa(&self) -> f64 {
        let j = 0.5 * self.two_j as f64;
        (self.l as f64 - j) * (2.0 * j + 1.0)
    }
}
