//! Requests for the tests, and the expected numbers from direct calls of the core.
#![allow(dead_code)] // each test file uses a part

use phaseshifts::{crystal, free_atom, make_continuous, phases, AtomOptions, CrystalOptions, Options, Phase, Site};
use phsh_job::{prepare, seal, EnergiesV1, RequestV1, ResponseV1, SiteV1, BOHR_ANGSTROM, HARTREE_EV};

pub const ONE: [[i32; 2]; 2] = [[1, 0], [0, 1]];
/// Z, position in Å, radius in Å
pub type Atom = (u32, [f64; 3], f64);

pub fn site(label: &str, z: u32, position: [f64; 3], radius: f64) -> SiteV1 {
    SiteV1 { label: label.into(), z, position, radius }
}

pub fn request(a: [[f64; 3]; 3], bulk: Vec<SiteV1>, overlayer: Vec<SiteV1>) -> RequestV1 {
    let energies = EnergiesV1 { start: 40.0, step: 10.0, count: 4, vr: -9.0 };
    RequestV1 { a, superstructure: ONE, repeats: 4, bulk, overlayer, energies, l_max: 4, constant: None }
}

pub fn positions(request: &RequestV1) -> Vec<[f64; 3]> {
    request.overlayer.iter().map(|s| s.position).collect()
}

/// The job prepares the request and then stops, because the interior of the slab is not the bulk.
pub fn stops_as_slab_not_bulk(what: &str, r: &RequestV1) {
    let job = prepare(&seal(r).unwrap()).unwrap();
    let failure = job.evaluate(&positions(r)).expect_err(what);
    assert_eq!((failure.code, failure.stage, failure.core), ("slab_not_bulk", "slab", None), "{what}: {failure:?}");
    assert!(failure.ids.is_empty() && !failure.forbidden(), "{what}: {failure:?}");
}

/// Constant, and the tables of the first `rows` of `bulk` and of `slab`, cold and without the job.
/// `cell` has a1, a2, a3 and `over` b1, b2, all in Å.
pub fn direct(
    r: &RequestV1,
    cell: [[f64; 3]; 3],
    bulk: &[Atom],
    over: [[f64; 3]; 2],
    slab: &[Atom],
    overlayer_rows: usize,
) -> (f64, Vec<Vec<Phase>>) {
    let mut z: Vec<u32> = bulk.iter().chain(slab).map(|a| a.0).collect();
    z.sort_unstable();
    z.dedup();
    let atom = |z: &u32| free_atom(*z, 0.0, None, &AtomOptions::default()).unwrap().atom().unwrap();
    let atoms: Vec<_> = z.iter().map(atom).collect();
    let bohr = |v: [f64; 3]| v.map(|x| x / BOHR_ANGSTROM);
    let sites = |list: &[Atom]| -> Vec<Site> {
        let kind = |a: &Atom| z.iter().position(|z| *z == a.0).unwrap() as u32;
        list.iter().map(|a| Site { position: bohr(a.1), radius: a.2 / BOHR_ANGSTROM, kind: kind(a) }).collect()
    };
    let options = CrystalOptions::default();
    let deep = crystal(&atoms, &cell.map(bohr), &sites(bulk), &options, None).unwrap();
    let top = crystal(&atoms, &over.map(bohr), &sites(slab), &options, Some(&deep)).unwrap();

    let e = r.energies;
    let (step, vr) = (e.step / HARTREE_EV, e.vr / HARTREE_EV);
    let mut energy = e.start / HARTREE_EV;
    let mut inside = vec![energy - step - vr];
    for _ in 0..=e.count {
        inside.push(energy - vr);
        energy += step;
    }
    let l_max = r.l_max as usize;
    let options = Options { relativistic_outside: false, ..Options::default() };
    let table = |crystal: &phaseshifts::Crystal, i: usize| {
        let mut table = phases(&crystal.potential(i).unwrap(), &inside, l_max, &options).unwrap();
        make_continuous(&mut table, &inside, l_max).unwrap();
        table
    };
    let rows = (0..bulk.len()).map(|i| table(&deep, i)).chain((0..overlayer_rows).map(|i| table(&top, i)));
    (deep.summary.constant, rows.collect())
}

pub fn bits(table: &[Phase]) -> Vec<[u64; 6]> {
    table.iter().map(|p| [p.up, p.down, p.mean, p.coherence, p.error, p.mesh_error].map(f64::to_bits)).collect()
}

pub fn same_bits(response: &ResponseV1, expected: &(f64, Vec<Vec<Phase>>)) {
    assert_eq!(response.constant.to_bits(), expected.0.to_bits(), "constant");
    assert_eq!(response.sites.len(), expected.1.len(), "rows");
    for (row, (site, table)) in response.sites.iter().zip(&expected.1).enumerate() {
        assert!(bits(&site.phases) == bits(table), "different phases in row {row}");
    }
}

/// Largest difference of up, down and mean between two tables.
pub fn difference(a: &[Phase], b: &[Phase]) -> f64 {
    assert_eq!(a.len(), b.len());
    let each = |(a, b): (&Phase, &Phase)| [a.up - b.up, a.down - b.down, a.mean - b.mean].map(f64::abs);
    a.iter().zip(b).flat_map(each).fold(0.0, f64::max)
}
