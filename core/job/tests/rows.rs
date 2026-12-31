//! Two atoms with the same label and Z at two heights have their own tables.
mod common;

use common::*;
use phsh_job::{prepare, seal};

#[test]
fn equal_labels_have_their_own_tables() {
    let a = [[2.90, 0.0, 0.0], [0.0, 2.70, 0.0], [0.0, 0.0, -2.54]];
    let overlayer = vec![site("Al", 13, [0.0, 0.0, 2.54], 1.15), site("Al", 13, [0.0, 0.0, 5.3], 1.15)];
    let mut r = request(a, vec![site("Al", 13, [0.0; 3], 1.15)], overlayer);
    r.repeats = 3;
    let job = prepare(&seal(&r).unwrap()).unwrap();
    let response = job.evaluate(&positions(&r)).unwrap();
    assert!(difference(&response.sites[1].phases, &response.sites[2].phases) > 1e-4);
    let slab: Vec<Atom> = [2.54, 5.3, 0.0, -2.54, -5.08].iter().map(|z| (13, [0.0, 0.0, *z], 1.15)).collect();
    same_bits(&response, &direct(&r, a, &[(13, [0.0; 3], 1.15)], [a[0], a[1]], &slab, 2));
}
