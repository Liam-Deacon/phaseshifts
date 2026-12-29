//! Prints the exact bits of all phases of the reference files, for tests/interfaces/check.sh.
//! `write folder` writes the input of some crystals to a folder, `crystals folder names...` reads
//! it and prints the bits of the results. `atoms file` does the same for free atoms, one in each line of
//! the file. With the argument `time` it measures the time per phase instead.
#[path = "../tests/common/mod.rs"]
mod common;
#[path = "../tests/common/crystals.rs"]
mod crystals;

use phaseshifts_core::{
    configuration, free_atom, make_continuous, phases, AtomModel, AtomOptions, Fault, FreeAtom, Options, Potential,
    Shell,
};

fn main() {
    let arguments: Vec<String> = std::env::args().skip(1).collect();
    match arguments[0].as_str() {
        "time" => return time(),
        "write" => {
            for (name, input) in crystals::all() {
                std::fs::write(format!("{}/{name}.txt", arguments[1]), input.write()).unwrap();
            }
            return;
        }
        "crystals" => return print_crystals(&arguments[1], &arguments[2..]),
        "atoms" => return print_atoms(&arguments[1]),
        _ => {}
    }
    for name in arguments {
        let case = common::read(&name);
        let options = Options { speed_of_light: case.c, ..Options::default() };
        let potential = Potential::new(&case.r, &case.v, case.charge, case.radius, false).unwrap();
        let mut table = phases(&potential, &case.energies, case.l_max, &options).unwrap();
        let separate = table.clone();
        make_continuous(&mut table, &case.energies, case.l_max).unwrap();
        for p in separate.iter().chain(&table) {
            let bits =
                [p.up, p.down, p.mean, p.coherence, p.error, p.mesh_error].map(|x| format!("{:016x}", x.to_bits()));
            println!("{name} {}", bits.join(" "));
        }
    }
}

fn print_crystals(folder: &str, names: &[String]) {
    let mut before = None;
    for name in names {
        let text = std::fs::read_to_string(format!("{folder}/{name}.txt")).unwrap();
        let result = crystals::Input::read(&text).crystal(before.as_ref());
        print!("{}", crystals::bits(name, &result));
        before = result.ok();
    }
}

/// The shells of all atoms and ions of the table, and the free atoms of the file (see its first line).
fn print_atoms(file: &str) {
    for (z, charge) in (0..=104).flat_map(|z| (-2..=7).map(move |charge| (z, charge))) {
        let shells = configuration(z, charge).unwrap_or_default();
        let text: String = shells.iter().map(|s| format!(" {} {} {}", s.n, s.l, s.electrons)).collect();
        println!("shells {z} {charge}{text}");
    }
    let models = [AtomModel::Relativistic, AtomModel::Local, AtomModel::ExchangeOnly, AtomModel::HartreeFock];
    for line in std::fs::read_to_string(file).unwrap().lines().skip(1) {
        let (name, numbers) = line.split_once(' ').unwrap();
        let x: Vec<f64> = numbers.split_whitespace().map(|x| x.parse().unwrap()).collect();
        let options = AtomOptions {
            exchange: x[2],
            speed_of_light: x[3],
            step: x[4],
            sphere: (x[5] != 0.0).then_some((x[5], x[6])),
            model: models[x[7] as usize],
            max_iterations: x[8] as usize,
        };
        let shells: Vec<Shell> =
            x[9..].chunks(3).map(|x| Shell { n: x[0] as u32, l: x[1] as u32, electrons: x[2] }).collect();
        let shells = (!shells.is_empty()).then_some(shells);
        print!("{}", atom_bits(name, free_atom(x[0] as u32, x[1], shells.as_deref(), &options)));
    }
}

fn atom_bits(name: &str, result: Result<FreeAtom, Fault>) -> String {
    let hex = |x: &[f64]| x.iter().map(|x| format!(" {:016x}", x.to_bits())).collect::<String>();
    let atom = match result {
        Err(e) => {
            return format!("{name} status {} {} {}{}\n", e.error as i32, e.which[0], e.which[1], hex(&[e.value]))
        }
        Ok(atom) => atom,
    };
    let s = &atom.summary;
    let energies = [s.charge, s.electrons, s.total, s.kinetic, s.nuclear, s.hartree, s.exchange_correlation, s.sphere];
    let others = [s.square_radius, s.virial, s.total_error, s.level_error];
    let mut text = format!("{name}{}{} {} {} {}\n", hex(&energies), hex(&others), s.iterations, s.points, s.levels);
    for level in &atom.levels {
        let numbers = hex(&[level.electrons, level.energy]);
        text += &format!("{name} {} {} {}{numbers}\n", level.n, level.l, level.two_j);
    }
    for (r, n) in atom.r.iter().zip(&atom.density) {
        text += &format!("{name}{}\n", hex(&[*r, *n]));
    }
    text
}

/// 100 energies from 20 to 600 eV, l = 0 to 10, on 312 points of a logarithmic mesh, and four free atoms
/// with the default model and with Hartree-Fock.
fn time() {
    let case = common::read("z29");
    let every_second = |x: &[f64]| x.iter().step_by(2).copied().collect::<Vec<_>>();
    let (r, v) = (every_second(&case.r), every_second(&case.v));
    let energies: Vec<f64> = (0..100).map(|i| (20.0 + 580.0 * i as f64 / 99.0) / 27.211386).collect();
    let mut best = f64::INFINITY;
    for _ in 0..20 {
        let start = std::time::Instant::now();
        let potential = Potential::new(&r, &v, 29.0, case.radius, false).unwrap();
        std::hint::black_box(phases(&potential, &energies, 10, &Options::default()).unwrap());
        best = best.min(start.elapsed().as_secs_f64());
    }
    println!(
        "native: {:.1} ms for 100 energies and l = 0 to 10, {:.1} us for each of the 2100 phases",
        best * 1e3,
        best / 2100.0 * 1e6
    );
    for (name, z) in [("H", 1), ("Cu", 29), ("Au", 79), ("U", 92)] {
        let [local, exact] = [AtomModel::Relativistic, AtomModel::HartreeFock].map(|model| {
            let options = AtomOptions { model, ..AtomOptions::default() };
            let run = || {
                let start = std::time::Instant::now();
                std::hint::black_box(free_atom(z, 0.0, None, &options).unwrap());
                start.elapsed().as_secs_f64() * 1e3
            };
            (0..10).map(|_| run()).fold(f64::INFINITY, f64::min)
        });
        println!(
            "native: {local:.0} ms for the free atom {name}, {exact:.0} ms with Hartree-Fock, both with their errors"
        );
    }
}
