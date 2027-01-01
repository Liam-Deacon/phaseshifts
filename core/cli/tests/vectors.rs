//! `b1:` and `b2:`: an orthogonal cell at the limit of the manual, and a trial or a plan with other
//! vectors. The surfaces are invented.
#![cfg(unix)]

mod common;

use common::{ok, Folder, FCC};
use phsh_cli::cleed::{read_bulk, read_overlayer};
use phsh_cli::plan::{differs, read, vectors, write};
use serde_json::{json, Value};

/// a1 = (4, 0), a2 = (0, 3.5): a right angle. b1 = (2 + d) a1 + e a2.
fn orthogonal(d: f64, e: f64) -> String {
    let (x, y) = ((2.0 + d) * 4.0, e * 3.5);
    format!("a1: 4 0\na2: 0 3.5\na3: 0 0 -3\nb1: {x} {y}\nb2: 4 3.5\npb: A 0 0 0\nei: 50\nef: 90\nlm: 4\n")
}

#[test]
fn orthogonal_cell_at_the_limit() {
    for (d, e) in [(0.0009, 0.0), (-0.0009, 0.0), (0.0, 0.0009), (0.0, -0.0009)] {
        let bulk = read_bulk(orthogonal(d, e)).unwrap_or_else(|x| panic!("{d} {e}: {}", x.message));
        assert_eq!(bulk.superstructure, [[2, 0], [1, 1]]);
    }
    for (d, e) in [(0.0011, 0.0), (-0.0011, 0.0), (0.0, 0.0011), (0.0, -0.0011)] {
        assert_eq!(read_bulk(orthogonal(d, e)).unwrap_err().code, 3, "{d} {e}");
    }
}

#[test]
fn the_plan_has_the_vectors_bit_for_bit() {
    let folder = Folder::new("vectors-plan");
    folder.surface(&FCC, 2.133);
    // from m1: and m2: the plan has no new field
    let plain = folder.read("plan.json");
    assert_eq!(vectors(&plain).unwrap(), None);
    assert_eq!(write(&read(&plain).unwrap(), 20.0), plain);

    // one bit above 2.1564: a number with many digits
    let next = f64::from_bits(2.1564f64.to_bits() + 1);
    let with = |y: f64| {
        let lines = format!("m1: 1. 0.\nb1: 1.2450 -2.1564\nb2: 1.2450 {y}\n");
        FCC.bulk.replace("m1: 1. 0.\n", &lines)
    };
    folder.write("p.bul", &with(next));
    ok(&folder.phsh(&["seal", "--atoms", "atoms.json", "-b", "p.bul", "-i", "p.inp", "-o", "plan.json"]));
    let plan = folder.read("plan.json");
    let request = read(&plan).unwrap();
    let given = vectors(&plan).unwrap();
    assert_eq!(given.unwrap()[1][1].to_bits(), next.to_bits());

    let over = read_overlayer(folder.read("p.inp")).unwrap();
    let trial = |y: f64| read_bulk(with(y)).unwrap();
    assert_eq!(differs(&request, given, &trial(next), &over), None);
    assert_eq!(differs(&request, given, &trial(2.1564), &over).as_deref(), Some("b1, b2"));
    // a plan from m1: and m2: does not take a trial with b1: and b2:
    let matrix = read(&plain).unwrap();
    assert_eq!(differs(&matrix, None, &trial(2.1564), &over).as_deref(), Some("b1, b2"));
    // nor one with another matrix
    let other = read_bulk(FCC.bulk.replace("m1: 1. 0.", "m1: 2. 0.")).unwrap();
    assert_eq!(differs(&matrix, None, &other, &over).as_deref(), Some("superstructure"));

    // the vectors are under the hash
    let original: Value = serde_json::from_str(&plan).unwrap();
    for changed in [Some(json!([[1.245, -2.1564], [1.245, 2.1564]])), Some(Value::Null), None] {
        let mut edited = original.clone();
        match &changed {
            Some(value) => edited["b1_b2_A"] = value.clone(),
            None => assert!(edited.as_object_mut().unwrap().remove("b1_b2_A").is_some()),
        }
        assert_eq!(read(&format!("{edited:#}\n")).unwrap_err().code, 3, "{changed:?}");
    }
}
