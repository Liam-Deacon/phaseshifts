//! Warnings of the core: three of them stop the calculation, the numbers of the others are at the end of the
//! bytes. For each input here, an invented crystal, the core itself sets the warning.
mod common;

use common::*;
use phaseshifts::Warning::{self, *};
use phsh_job::*;

/// fcc(100) with the cube edge `a` and one more atom of the same element in the hollow. Lengths in Å.
fn fcc(z: u32, a: f64, radius: f64, height: f64, repeats: u32) -> RequestV1 {
    let (h, d) = (a / 2.0, a / 2.0_f64.sqrt());
    let mut r = request(
        [[d, 0.0, 0.0], [0.0, d, 0.0], [0.0, 0.0, -a]],
        vec![site("A", z, [0.0; 3], radius), site("A", z, [d / 2.0, d / 2.0, -h], radius)],
        vec![site("T", z, [d / 2.0, d / 2.0, height], radius)],
    );
    r.repeats = repeats;
    r
}

/// One Al atom in a cube and something on it.
fn cube(a: f64, repeats: u32, overlayer: Vec<SiteV1>) -> RequestV1 {
    let cell = [[a, 0.0, 0.0], [0.0, a, 0.0], [0.0, 0.0, -a]];
    let mut r = request(cell, vec![site("A", 13, [0.0; 3], 1.1)], overlayer);
    r.repeats = repeats;
    r
}

fn run(mut r: RequestV1) -> Result<ResponseV1, FailureV1> {
    (r.energies.count, r.l_max) = (2, 1);
    prepare(&seal(&r)?)?.evaluate(&positions(&r))
}

#[test]
fn a_slab_which_is_not_the_bulk_stops() {
    let oxygen = vec![site("O", 8, [0.0, 0.0, 2.2], 0.8)];
    let cases: [(RequestV1, &str, &[Warning]); 3] = [
        (fcc(29, 3.6, 1.2, 1.8, 1), "slab_not_bulk", &[SlabNotBulk, ThinSlab]),
        (fcc(29, 3.6, 1.2, 1.8, 2), "slab_not_bulk", &[SlabNotBulk]),
        (cube(3.2, 3, oxygen), "thin_slab", &[ThinSlab]),
    ];
    for (r, code, warnings) in cases {
        let failure = run(r).expect_err(code);
        assert_eq!((failure.code, failure.stage, failure.core), (code, "slab", None), "{failure:?}");
        assert!(failure.ids.is_empty() && !failure.forbidden(), "{failure:?}");
        let message: Vec<String> = warnings.iter().map(Warning::to_string).collect();
        assert_eq!(failure.message, message.join("; "));
    }
    // one repeat more than in the second case
    assert!(run(fcc(29, 3.6, 1.2, 1.8, 3)).is_ok());
}

#[test]
fn numbers_at_the_end_of_the_bytes() {
    // 0.73 Å are 1.38 Bohr, the limit is 1.4. The centre of the cube is a √3/2 - 1.1 Å from the sphere: 2.83 Bohr
    // for 3.0 Å and 3.16 Bohr for 3.2 Å, the limit of empty space is 3.
    let pair = || vec![site("H", 1, [0.0, 0.0, 2.2], 0.3), site("H", 1, [0.0, 0.0, 2.93], 0.3)];
    let cases: [(&str, RequestV1, &[Warning], &[Warning]); 6] = [
        ("none", fcc(29, 3.6, 1.2, 1.8, 4), &[], &[]),
        ("bulk only", fcc(3, 5.0, 0.2, 2.5, 4), &[EmptySpace], &[]),
        ("slab only", fcc(29, 3.6, 1.0, 6.0, 4), &[], &[EmptySpace]),
        ("several", fcc(1, 5.0, 0.2, 2.5, 4), &[EmptySpace, AtomSize], &[AtomSize]),
        ("a short distance", cube(3.0, 4, pair()), &[], &[ShortDistance, AtomSize]),
        ("the same in a wider cube", cube(3.2, 4, pair()), &[EmptySpace], &[ShortDistance, AtomSize]),
    ];
    for (name, r, bulk, slab) in cases {
        let bytes = encode_response(&run(r).unwrap());
        let sum = |list: &[Warning]| list.iter().map(|w| *w as u32).sum::<u32>().to_be_bytes();
        assert_eq!(bytes[bytes.len() - 8..], [sum(bulk), sum(slab)].concat(), "{name}");
    }
}
