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

#[test]
fn larger_cell_with_two_equal_atoms() {
    let mut small = tables(&surface(ONE, &[P]));
    small.push(small[2].clone());
    check("2x1", &tables(&surface([[2, 0], [0, 1]], &[P, Q])), &small);
}

#[test]
fn overlayer_moved_and_other_basis() {
    let first = tables(&surface([[2, 1], [-1, 1]], &[P]));
    check("moved by a1", &tables(&surface([[2, 1], [-1, 1]], &[Q])), &first);
    // b2' = b1 + b2
    check("other basis", &tables(&surface([[2, 1], [1, 2]], &[P])), &first);
    // left-handed: b1 and b2 exchanged
    check("exchanged", &tables(&surface([[-1, 1], [2, 1]], &[P])), &first);
}

#[test]
fn inner_potential_and_start_together() {
    let mut r = surface(ONE, &[P]);
    let first = tables(&r);
    r.energies.vr += 1.0;
    r.energies.start += 1.0;
    check("vr and start", &tables(&r), &first);
}
