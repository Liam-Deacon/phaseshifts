//! A column of three elements with four radii on three edges. Trials A, B, one millionth away, A.
mod common;

use common::*;
use phsh_job::{prepare, seal};

#[test]
fn each_trial_equals_a_cold_calculation() {
    let a = [[2.90, 0.0, 0.0], [0.0, 2.70, 0.0], [0.0, 0.0, -2.54]];
    let overlayer = vec![
        site("Al", 13, [0.0, 0.0, 2.54], 1.16),
        site("Ni", 28, [0.0, 0.0, 4.95], 1.10),
        site("O", 8, [0.0, 0.0, 6.95], 0.80),
    ];
    let mut r = request(a, vec![site("Al", 13, [0.0; 3], 1.15)], overlayer);
    r.repeats = 3;
    let start = std::time::Instant::now();
    let job = prepare(&seal(&r).unwrap()).unwrap();
    println!("seal and prepare {:?}", start.elapsed());
    let start = std::time::Instant::now();
    job.evaluate(&positions(&r)).unwrap();
    println!("evaluate {:?}", start.elapsed());
    for z in [6.95, 6.99, 6.950001, 6.95] {
        let trial = [[0.0, 0.0, 2.54], [0.0, 0.0, 4.95], [0.0, 0.0, z]];
        let response = job.evaluate(&trial).unwrap();
        assert_eq!(response.request.overlayer[2].position[2], z);
        let slab = [
            (13, [0.0, 0.0, 2.54], 1.16),
            (28, [0.0, 0.0, 4.95], 1.10),
            (8, [0.0, 0.0, z], 0.80),
            (13, [0.0, 0.0, 0.0], 1.15),
            (13, [0.0, 0.0, -2.54], 1.15),
            (13, [0.0, 0.0, -5.08], 1.15),
        ];
        same_bits(&response, &direct(&r, a, &[(13, [0.0; 3], 1.15)], [a[0], a[1]], &slab, 3));
    }
}
