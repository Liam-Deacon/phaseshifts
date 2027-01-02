//! Oblique cell, a3 with a sideways part, two bulk atoms, a superstructure with determinant 3.
mod common;

use common::*;
use phsh_job::{prepare, seal, RequestV1};
use std::time::Instant;

const A: [[f64; 3]; 3] = [[2.9, 0.0, 0.0], [0.9, 2.7, 0.0], [0.7, 0.5, -2.4]];

fn surface() -> RequestV1 {
    let bulk = vec![site("Al", 13, [0.0; 3], 1.05), site("Ni", 28, [2.25, 1.6, -1.2], 1.0)];
    let overlayer = vec![site("O", 8, [0.5, 0.3, 2.2], 0.8), site("Al2", 13, [3.0, 1.9, 2.4], 1.1)];
    let mut r = request(A, bulk, overlayer);
    r.superstructure = [[2, 1], [-1, 1]];
    r.repeats = 6;
    r
}

/// b1 = 2 a1 + a2, b2 = -a1 + a2. All (i, j) of a wide range with i a1 + j a2 inside of the cell.
fn expected(r: &RequestV1, repeats: u32) -> (f64, Vec<Vec<phsh_job::Phase>>) {
    let mut inside = vec![];
    for i in -10..10 {
        for j in -10..10 {
            // (i, j) = s (2, 1) + t (-1, 1)
            let (s, t) = ((i + j) as f64 / 3.0, (2 * j - i) as f64 / 3.0);
            if (0.0..1.0).contains(&s) && (0.0..1.0).contains(&t) {
                inside.push((i as f64, j as f64));
            }
        }
    }
    assert_eq!(inside.len(), 3);
    let atom = |s: &phsh_job::SiteV1| (s.z, s.position, s.radius);
    let mut slab: Vec<Atom> = r.overlayer.iter().map(atom).collect();
    for k in 0..repeats {
        for b in &r.bulk {
            for &(i, j) in &inside {
                let p = std::array::from_fn(|x| b.position[x] + k as f64 * A[2][x] + i * A[0][x] + j * A[1][x]);
                slab.push((b.z, p, b.radius));
            }
        }
    }
    let over = [std::array::from_fn(|x| 2.0 * A[0][x] + A[1][x]), std::array::from_fn(|x| -A[0][x] + A[1][x])];
    direct(r, A, &r.bulk.iter().map(atom).collect::<Vec<_>>(), over, &slab, 2)
}

#[test]
fn equals_direct_calls() {
    let r = surface();
    let start = Instant::now();
    let job = prepare(&seal(&r).unwrap()).unwrap();
    println!("seal and prepare {:?}", start.elapsed());
    let start = Instant::now();
    let response = job.evaluate(&positions(&r)).unwrap();
    println!("evaluate {:?}", start.elapsed());
    same_bits(&response, &expected(&r, 6));
}

#[test]
fn four_repeats_stop() {
    let mut r = surface();
    r.repeats = 4;
    stops_as_slab_not_bulk("4 repeats", &r);
}

/// A measurement without a limit: run with `-- --ignored --nocapture`.
#[test]
#[ignore]
fn depth_of_the_slab() {
    let mut r = surface();
    // one repeat of this bulk is 2.4 Å deep
    let tables = [9, 17].map(|repeats| {
        r.repeats = repeats;
        let job = prepare(&seal(&r).unwrap()).unwrap();
        job.evaluate(&positions(&r)).unwrap().sites
    });
    for (row, (shallow, deep)) in tables[0].iter().zip(&tables[1]).enumerate() {
        println!("row {row}: 21.6 to 40.8 Å changes {:.3e} rad", difference(&shallow.phases, &deep.phases));
    }
}
