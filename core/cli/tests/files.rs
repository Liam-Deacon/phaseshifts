//! CLEED's files as its manual describes them. The expected numbers are written here.

use phsh_cli::cleed::{read_bulk, read_overlayer, rename, Atom, Bulk};

const ONE: [[i32; 2]; 2] = [[1, 0], [0, 1]];

fn atom(name: &str, x: f64, y: f64, z: f64) -> Atom {
    Atom { name: name.into(), position: [x, y, z] }
}

/// Capital letters, tabs, comments, text behind values, a positive vr, b1: and b2:, a3 upwards.
const RULES: &str = "# pb: Not_this 0 0 0\n  c: pb: nor_this 0 0 0\n\tA1:\t4.0 0.0 0.0\nA2: -2.0 3.5 # z is optional\n\
    a3: -1.0 -2.0 6.0\nm1: 7 0\nm2: 0 7\nB1: 8.0 0.0\nb2: 2.0 3.5\nVR: 9.5 eV\nEI: 50.\nef: 79\nLm: 6\n\
    PB:\tX 0.5 1.5 -0.25\tdr1 0.1\npb:Y 1 2 -3 text behind\nzz: 3\nei 70\n";

#[test]
fn rules_of_the_manual() {
    let bulk = read_bulk(RULES).unwrap();
    let expected = Bulk {
        a: [[4.0, 0.0, 0.0], [-2.0, 3.5, 0.0], [1.0, 2.0, -6.0]],
        // b1 = 2 a1, b2 = a1 + a2, and they come before m1 and m2
        superstructure: [[2, 0], [1, 1]],
        vectors: Some([[8.0, 0.0], [2.0, 3.5]]),
        atoms: vec![atom("X", 0.5, 1.5, -0.25), atom("Y", 1.0, 2.0, -3.0)],
        vr: -9.5,
        start: 50.0,
        step: 4.0,
        count: 8, // 50, 54, ..., 78
        l_max: 6,
    };
    assert_eq!(bulk, expected);
    let over = "PO:\tO_1 1.0 2.0 3.0 dr3 0.1 0.1 0.1\n# po: no 0 0 0\nrm: O_1 1.0\n po: O_2 -1 -2 4.5\n";
    let atoms = read_overlayer(over).unwrap();
    assert_eq!(atoms, [atom("O_1", 1.0, 2.0, 3.0), atom("O_2", -1.0, -2.0, 4.5)]);
    assert_eq!(rename(b"po:  Ab 1 2 3\n# po: c\n\tPO:d 1 2 3", "po", 'O'), b"po:  O0 1 2 3\n# po: c\n\tPO:O1 1 2 3");
}

#[test]
fn refused() {
    let base = "a1: 1 0\na2: 0 1\na3: 0 0 -2\npb: A 0 0 0\nei: 50\nef: 90\nlm: 4\n";
    assert_eq!(read_bulk(base).unwrap().count, 11);
    for (line, code) in [
        ("vr: rundgren -12 -0.1 -84 16", 3),
        ("pb: A*0.5+B*0.5 0 0 -1", 3),
        ("pb: vacancy*1 0 0 -1", 3),
        ("pb: A 0 0 -2.5", 3), // deeper than a3, CLEED leaves it out
        ("b1: 1 0", 3),
        ("m1: 1.5 0", 3),
        ("es: 0", 3),
        ("ef: 50", 3),
        ("lm: 0", 3),
        ("ei: 7O", 2),
        ("vr: inf", 2),
    ] {
        let error = read_bulk(format!("{base}{line}\n")).unwrap_err();
        assert_eq!(error.code, code, "{line}: {}", error.message);
    }
    assert_eq!(read_overlayer("po: A*1 0 0 1\n").unwrap_err().code, 3);
}

/// Five of CLEED's own examples. They are not part of this repository.
#[test]
fn examples_of_cleed() {
    let Some(folder) = std::env::var_os("CLEED_EXAMPLES").map(std::path::PathBuf::from) else {
        eprintln!("SKIPPED: examples_of_cleed needs CLEED_EXAMPLES, the folder examples of CLEED");
        return;
    };
    let read = |name: &str| std::fs::read_to_string(folder.join(name)).unwrap();
    let bulk = |name: &str| read_bulk(read(name)).unwrap();

    let nicu = bulk("models/nicu/Ni111_Cu.bul");
    assert_eq!(nicu.a, [[1.245, -2.1564, 0.0], [1.245, 2.1564, 0.0], [0.0, 0.0, -6.099]]);
    assert_eq!(
        (nicu.superstructure, nicu.vr, nicu.start, nicu.step, nicu.count, nicu.l_max),
        (ONE, -8.0, 70.0, 4.0, 108, 9)
    );
    assert_eq!(nicu.atoms.len(), 3);
    assert_eq!(nicu.atoms[2], atom("Ni_BVH", 1.245, 0.7188, -4.066));
    let over = read_overlayer(read("models/nicu/Ni111_Cu.inp")).unwrap();
    assert_eq!(over[0], atom("Cu_BVH", 0.0, 0.0, 6.09));
    assert_eq!(over.len(), 3);

    // m1: and m2:, several pb:
    let nio = bulk("models/nio/Ni111_2x2O.bul");
    assert_eq!((nio.superstructure, nio.count, nio.l_max), ([[2, 0], [0, 2]], 58, 7));
    assert_eq!(nio.atoms[1], atom("Ni_Wakoh_cs", 1.245, -0.7188, -2.033));
    // a matrix which is not diagonal
    let ru = bulk("models/rubenz/r7hcp.bul");
    assert_eq!((ru.superstructure, ru.vr, ru.start, ru.atoms.len()), ([[3, 2], [1, 3]], -13.0, 30.0, 2));
    // a3 with a sideways part
    let fe = bulk("measured/fe2o3/surface.bul");
    assert_eq!(fe.a[2], [2.51774, -2.3362, -3.68229]);
    assert_eq!((fe.atoms.len(), fe.count, fe.l_max), (10, 81, 10));
    assert_eq!(fe.atoms[9], atom("O_bulk", 3.0077, 1.81132, -2.24917));
    let si = bulk("models/sier/Si111_Er_r1.bul");
    assert_eq!(si.a[2], [0.0, 2.2126649, -3.1291807]);
    assert_eq!((si.atoms.len(), si.vr, si.count), (2, -10.0, 51));
}
