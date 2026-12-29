//! Crystals for the comparison of Rust, C and WebAssembly. Rust writes them once as text, and all
//! programs read this text: a list of numbers, see `Input::write`.
#[path = "../models/mod.rs"]
mod models;

use models::{ion, logarithmic, m13, m79, Model};
use phaseshifts_core::{
    crystal, Atom, Constant, Crystal, CrystalOptions, Fault, Options, Potential, Site, SlabConstant,
};

pub struct Input {
    /// Radii, density, charge and electrons.
    pub atoms: Vec<(Vec<f64>, Vec<f64>, f64, f64)>,
    pub cell: Vec<[f64; 3]>,
    pub sites: Vec<Site>,
    pub options: CrystalOptions,
    /// The crystal before in the list is the bulk of this one.
    pub bulk_before: bool,
}

fn table(model: &Model, last: f64) -> (Vec<f64>, Vec<f64>, f64, f64) {
    let r = logarithmic(1e-6, 0.0125, last);
    let density = r.iter().map(|r| model.density(*r)).collect();
    (r, density, model.charge, model.electrons)
}

fn site(position: [f64; 3], radius: f64, kind: u32) -> Site {
    Site { position, radius, kind }
}

pub fn fcc(a: f64) -> Vec<[f64; 3]> {
    let a = a / 2.0;
    vec![[0.0, a, a], [a, 0.0, a], [a, a, 0.0]]
}

pub fn all() -> Vec<(&'static str, Input)> {
    let neutral = || vec![table(&m13(), 30.0), table(&m79(), 25.0)];
    let ions = || vec![table(&ion(12.0, 10.0, 6.0), 14.0), table(&ion(8.0, 9.0, 4.0), 14.0)];
    let one = vec![site([0.0; 3], 0.0, 0)];
    let normal = CrystalOptions { points: 200, ..CrystalOptions::default() };
    let (a, s) = (7.65, 7.65 / 2.0_f64.sqrt());
    let mut slab: Vec<Site> = (0..5)
        .map(|k| site([k as f64 * s / 2.0, k as f64 * s / 2.0, k as f64 * a / 2.0], a / 8.0_f64.sqrt(), 0))
        .collect();
    slab.push(site([0.2, 0.1, 2.0 * a + 5.2], 2.4, 1));
    let square = vec![[s, 0.0, 0.0], [0.0, s, 0.0]];
    let overlap = CrystalOptions { constant: Constant::MeanDensity, allow_overlap: true, max_error: 1e-4, ..normal };
    let triclinic = vec![[5.6, 0.0, 0.0], [1.3, 6.4, 0.0], [-0.9, 1.1, 7.3]];
    let two = vec![site([0.0; 3], 0.0, 0), site([3.0, 3.5, 3.6], 0.0, 1)];
    let oxide = vec![site([0.0; 3], 1.9, 0), site([2.5, 2.5, 2.2], 2.1, 1), site([2.5, 2.5, -2.2], 2.1, 1)];
    let layer = CrystalOptions { slab: SlabConstant::Planes, ..normal };
    // charges +1, -2, +1 and three repeats of them
    let charges = || vec![table(&ion(3.0, 2.0, 6.0), 14.0), table(&ion(8.0, 10.0, 6.0), 14.0)];
    let repeat = |k: i32| {
        [(-2.0, 0.8, 0), (0.0, 1.2, 1), (2.0, 0.8, 0)].map(|(z, r, kind)| site([0.0, 0.0, z + 6.0 * k as f64], r, kind))
    };
    let cube = vec![[6.0, 0.0, 0.0], [0.0, 6.0, 0.0], [0.0, 0.0, 6.0]];
    let input = |atoms, cell, sites, options, bulk_before| Input { atoms, cell, sites, options, bulk_before };
    vec![
        ("fcc", input(neutral(), fcc(a), one.clone(), normal, false)),
        ("slab", input(neutral(), square.clone(), slab.clone(), normal, true)),
        ("overlap", input(neutral(), fcc(a), vec![site([0.0; 3], 2.9, 0)], overlap, false)),
        ("triclinic", input(neutral(), triclinic, two, normal, false)),
        ("charged", input(ions(), fcc(a), one, normal, false)),
        ("ions", input(ions(), vec![[5.0, 0.0, 0.0], [0.0, 5.0, 0.0]], oxide, layer, false)),
        ("repeat", input(charges(), cube.clone(), repeat(0).to_vec(), normal, false)),
        ("stack", input(charges(), cube[..2].to_vec(), (0..3).flat_map(repeat).collect(), normal, true)),
    ]
}

impl Input {
    /// Numbers of atoms, vectors, sites; for each atom the number of points, both charges, radii,
    /// densities; vectors; sites; options; 1 or 0 for `bulk_before`.
    pub fn write(&self) -> String {
        let o = &self.options;
        let mut x = vec![self.atoms.len() as f64, self.cell.len() as f64, self.sites.len() as f64];
        for (r, density, charge, electrons) in &self.atoms {
            x.extend([r.len() as f64, *charge, *electrons]);
            x.extend(r.iter().chain(density));
        }
        x.extend(self.cell.iter().flatten());
        self.sites.iter().for_each(|s| x.extend(s.position.iter().copied().chain([s.radius, s.kind as f64])));
        x.extend([o.exchange, o.first_radius, o.max_error, o.points as f64]);
        let choices = [o.constant == Constant::MeanDensity, o.slab == SlabConstant::Planes];
        x.extend(choices.into_iter().chain([o.allow_overlap, self.bulk_before]).map(|x| x as i32 as f64));
        x.iter().map(|x| format!("{x:?}\n")).collect()
    }

    /// Reads what `write` has written.
    pub fn read(text: &str) -> Input {
        let mut numbers = text.split_whitespace().map(|x| x.parse::<f64>().unwrap());
        let mut take = |n: usize| -> Vec<f64> { (0..n).map(|_| numbers.next().unwrap()).collect() };
        let head = take(3);
        let atom = |_| {
            let x = take(3);
            (take(x[0] as usize), take(x[0] as usize), x[1], x[2])
        };
        let atoms = (0..head[0] as usize).map(atom).collect();
        let cell = (0..head[1] as usize).map(|_| take(3).try_into().unwrap()).collect();
        let sites =
            (0..head[2] as usize).map(|_| take(5)).map(|x| site([x[0], x[1], x[2]], x[3], x[4] as u32)).collect();
        let x = take(8);
        let options = CrystalOptions {
            exchange: x[0],
            first_radius: x[1],
            max_error: x[2],
            points: x[3] as usize,
            constant: if x[4] == 0.0 { Constant::Mean } else { Constant::MeanDensity },
            slab: if x[5] == 0.0 { SlabConstant::Bulk } else { SlabConstant::Planes },
            allow_overlap: x[6] != 0.0,
        };
        Input { atoms, cell, sites, options, bulk_before: x[7] != 0.0 }
    }

    pub fn crystal(&self, before: Option<&Crystal>) -> Result<Crystal, Fault> {
        let atoms: Result<Vec<Atom>, Fault> = self
            .atoms
            .iter()
            .map(|(r, density, charge, electrons)| Atom::new(r, density, *charge, *electrons))
            .collect();
        crystal(&atoms?, &self.cell, &self.sites, &self.options, before.filter(|_| self.bulk_before))
    }
}

/// All results of one crystal as lines with the bits of the numbers, and the phases of the last
/// site at two energies.
pub fn bits(name: &str, result: &Result<Crystal, Fault>) -> String {
    let hex = |x: &[f64]| x.iter().map(|x| format!(" {:016x}", x.to_bits())).collect::<String>();
    let crystal = match result {
        Err(e) => {
            return format!("{name} status {} {} {}{}\n", e.error as i32, e.which[0], e.which[1], hex(&[e.value]))
        }
        Ok(crystal) => crystal,
    };
    let s = &crystal.summary;
    let numbers = [s.constant, s.mean, s.mean_density, s.coulomb, s.density, s.volume, s.cutoff, s.error];
    let errors = [s.table_error, s.cutoff_error, s.integral_error, s.check_error, s.ends_error, s.inner_error];
    let more = [s.slab_error, s.dipole, s.gap];
    let all = hex(&numbers) + &hex(&errors) + &hex(&more) + &hex(s.cell.as_flattened());
    let mut text = format!("{name}{all} {} {}\n", s.warnings, s.sites);
    for (i, s) in crystal.spheres.iter().enumerate() {
        let sphere = hex(&s.position) + &hex(&[s.radius, s.charge, s.step, s.coulomb, s.density, s.table_end]);
        text += &format!("{name}{sphere} {} {}\n", s.kind, s.same_as);
        let c = crystal.curves(i);
        for k in 0..c.r.len() {
            text += &format!("{name}{}\n", hex(&[c.r[k], c.v[k], c.coulomb[k], c.density[k]]));
        }
    }
    let last = crystal.spheres.len() - 1;
    let potential: Potential = crystal.potential(last).unwrap();
    let energies = [crystal.energy(1.0), crystal.energy(4.0)];
    let table = phaseshifts_core::phases(&potential, &energies, 4, &Options::default()).unwrap();
    for p in table {
        text += &format!("{name}{}\n", hex(&[p.up, p.down, p.mean, p.coherence, p.error, p.mesh_error]));
    }
    text
}
