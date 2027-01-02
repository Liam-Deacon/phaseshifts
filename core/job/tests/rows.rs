//! Two atoms with the same label and Z at two heights have their own tables.
mod common;

use common::*;
use phsh_job::{prepare, seal, RequestV1};

const A: [[f64; 3]; 3] = [[2.90, 0.0, 0.0], [0.0, 2.70, 0.0], [0.0, 0.0, -2.54]];

fn surface(repeats: u32) -> RequestV1 {
    let overlayer = vec![site("Al", 13, [0.0, 0.0, 2.54], 1.15), site("Al", 13, [0.0, 0.0, 5.3], 1.15)];
    let mut r = request(A, vec![site("Al", 13, [0.0; 3], 1.15)], overlayer);
    r.repeats = repeats;
    r
}

#[test]
fn equal_labels_have_their_own_tables() {
    let r = surface(5);
    let job = prepare(&seal(&r).unwrap()).unwrap();
    let response = job.evaluate(&positions(&r)).unwrap();
    assert!(difference(&response.sites[1].phases, &response.sites[2].phases) > 1e-4);
    let z = [2.54, 5.3, 0.0, -2.54, -5.08, -7.62, -10.16];
    let slab: Vec<Atom> = z.iter().map(|z| (13, [0.0, 0.0, *z], 1.15)).collect();
    same_bits(&response, &direct(&r, A, &[(13, [0.0; 3], 1.15)], [A[0], A[1]], &slab, 2));
}

#[test]
fn three_repeats_stop() {
    stops_as_slab_not_bulk("3 repeats", &surface(3));
}
