//! The same surface written in another way has the same phases.
mod common;

use common::*;
use phsh_job::{prepare, seal, Phase, RequestV1};

const LIMIT: f64 = 1e-9; // rad

fn surface(superstructure: [[i32; 2]; 2], overlayer: &[[f64; 3]]) -> RequestV1 {
    let a = [[2.9, 0.0, 0.0], [0.9, 2.7, 0.0], [0.7, 0.5, -2.4]];
    let bulk = vec![site("Al", 13, [0.0; 3], 1.05), site("Ni", 28, [2.25, 1.6, -1.2], 1.0)];
    let mut r = request(a, bulk, overlayer.iter().map(|p| site("O", 8, *p, 0.8)).collect());
    r.superstructure = superstructure;
    r.repeats = 5;
    r
}

fn tables(r: &RequestV1) -> Vec<Vec<Phase>> {
    let job = prepare(&seal(r).unwrap()).unwrap();
    job.evaluate(&positions(r)).unwrap().sites.into_iter().map(|s| s.phases).collect()
}

fn check(what: &str, a: &[Vec<Phase>], b: &[Vec<Phase>]) {
    assert_eq!(a.len(), b.len());
    let largest = a.iter().zip(b).map(|(a, b)| difference(a, b)).fold(0.0, f64::max);
    println!("{what}: {largest:.3e} rad");
    assert!(largest < LIMIT, "{what}: {largest:.3e} rad");
}

const P: [f64; 3] = [0.5, 0.3, 2.2];
/// P + a1
const Q: [f64; 3] = [3.4, 0.3, 2.2];

/// The cell, then a cell twice as large with two atoms.
fn larger_cell() -> [RequestV1; 2] {
    [surface(ONE, &[P]), surface([[2, 0], [0, 1]], &[P, Q])]
}

/// The first description, then the overlayer moved, another basis and a left-handed one.
fn moved_and_other_basis() -> [RequestV1; 4] {
    [
        surface([[2, 1], [-1, 1]], &[P]),
        surface([[2, 1], [-1, 1]], &[Q]),
        // b2' = b1 + b2
        surface([[2, 1], [1, 2]], &[P]),
        // left-handed: b1 and b2 exchanged
        surface([[-1, 1], [2, 1]], &[P]),
    ]
}

/// The cell, then `vr` and the start both 1 eV higher.
fn shifted_energies() -> [RequestV1; 2] {
    let mut shifted = surface(ONE, &[P]);
    shifted.energies.vr += 1.0;
    shifted.energies.start += 1.0;
    [surface(ONE, &[P]), shifted]
}

/// Each of the requests stops with 4 repeats.
fn each_stops(what: &str, requests: impl IntoIterator<Item = RequestV1>) {
    for (i, mut r) in requests.into_iter().enumerate() {
        r.repeats = 4;
        stops_as_slab_not_bulk(&format!("{what}, request {i}"), &r);
    }
}

#[test]
fn larger_cell_with_two_equal_atoms() {
    let [mut small, large] = larger_cell().map(|r| tables(&r));
    small.push(small[2].clone());
    check("2x1", &large, &small);
}

#[test]
fn overlayer_moved_and_other_basis() {
    let [first, moved, basis, exchanged] = moved_and_other_basis().map(|r| tables(&r));
    check("moved by a1", &moved, &first);
    check("other basis", &basis, &first);
    check("exchanged", &exchanged, &first);
}

#[test]
fn inner_potential_and_start_together() {
    let [first, shifted] = shifted_energies().map(|r| tables(&r));
    check("vr and start", &shifted, &first);
}

#[test]
fn larger_cell_stops_with_4_repeats() {
    each_stops("larger cell", larger_cell());
}

#[test]
fn moved_and_other_basis_stop_with_4_repeats() {
    each_stops("moved and other basis", moved_and_other_basis());
}

#[test]
fn shifted_energies_stop_with_4_repeats() {
    each_stops("shifted energies", shifted_energies());
}
