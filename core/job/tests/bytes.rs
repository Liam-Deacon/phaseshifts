//! The canonical bytes, written here by hand from the table in the crate documentation.
mod common;

use common::*;
use phsh_job::*;

fn small() -> RequestV1 {
    let a = [[2.5, -0.0, 0.0], [0.0, 2.5, 0.0], [0.0, 0.0, -2.5]];
    let mut r = request(a, vec![site("B", 13, [0.0, -0.0, 0.0], 1.1)], vec![site("O_1", 8, [0.0, 0.0, 2.0], 0.8)]);
    r.superstructure = [[2, -1], [0, 1]];
    r
}

fn by_hand(constant: Option<f64>) -> Vec<u8> {
    let mut b = b"PSQ1".to_vec();
    let int = |b: &mut Vec<u8>, x: i32| b.extend(x.to_be_bytes());
    let float = |b: &mut Vec<u8>, x: f64| b.extend(x.to_be_bytes());
    [2.5, 0.0, 0.0, 0.0, 2.5, 0.0, 0.0, 0.0, -2.5].iter().for_each(|x| float(&mut b, *x));
    [2, -1, 0, 1].iter().for_each(|x| int(&mut b, *x));
    int(&mut b, 4); // repeats
    for (label, z, position, radius) in [("B", 13, [0.0, 0.0, 0.0], 1.1), ("O_1", 8, [0.0, 0.0, 2.0], 0.8)] {
        int(&mut b, 1); // one row
        int(&mut b, label.len() as i32);
        b.extend(label.bytes());
        int(&mut b, z);
        position.iter().for_each(|x| float(&mut b, *x));
        float(&mut b, radius);
    }
    float(&mut b, 40.0);
    float(&mut b, 10.0);
    int(&mut b, 4); // count
    float(&mut b, -9.0);
    int(&mut b, 4); // l_max
    match constant {
        None => b.push(0),
        Some(c) => {
            b.push(1);
            float(&mut b, c);
        }
    }
    b
}

#[test]
fn request_and_response_by_hand() {
    let mut r = small();
    assert_eq!(encode_request(&r), by_hand(None));
    r.constant = Some(-0.5);
    assert_eq!(encode_request(&r), by_hand(Some(-0.5)));

    let phase = Phase { up: 1.0, down: 2.0, mean: 3.0, coherence: 4.0, error: 5.0, mesh_error: -0.0 };
    let site = SiteResultV1 { step: 0.25, coherence: 0.999, error: 1e-7, phases: vec![phase] };
    let (energies, sites) = (vec![1.5, 2.5], vec![site]);
    let response = ResponseV1 { request: r, constant: -0.5, energies, sites, bulk_warnings: 24, slab_warnings: 0x102 };
    let mut b = b"PSR1".to_vec();
    let request = by_hand(Some(-0.5));
    b.extend((request.len() as u32).to_be_bytes());
    b.extend(request);
    b.extend((-0.5_f64).to_be_bytes());
    b.extend(2_u32.to_be_bytes());
    [1.5_f64, 2.5].iter().for_each(|x| b.extend(x.to_be_bytes()));
    b.extend(1_u32.to_be_bytes()); // sites
    [0.25_f64, 0.999, 1e-7].iter().for_each(|x| b.extend(x.to_be_bytes()));
    b.extend(1_u32.to_be_bytes()); // phases
                                   // the bits of the solver stay, also -0.0
    [1.0_f64, 2.0, 3.0, 4.0, 5.0, -0.0].iter().for_each(|x| b.extend(x.to_be_bytes()));
    b.extend([0, 0, 0, 24, 0, 0, 1, 2]); // warnings of the bulk, then of the slab
    assert_eq!(encode_response(&response), b);
}

#[test]
fn each_field_changes_the_bytes() {
    type Change = fn(&mut RequestV1);
    let changes: [Change; 14] = [
        |r| r.a[0][1] = 0.5,
        |r| r.a[2][0] = 0.5,
        |r| r.superstructure[1][0] = 1,
        |r| r.repeats = 5,
        |r| r.bulk[0].label = "C".into(),
        |r| r.bulk[0].z = 14,
        |r| r.overlayer[0].position[1] = 0.1,
        |r| r.overlayer[0].radius = 0.9,
        |r| r.energies.start = 41.0,
        |r| r.energies.step = 11.0,
        |r| r.energies.count = 5,
        |r| r.energies.vr = -8.0,
        |r| r.l_max = 5,
        |r| r.constant = Some(0.0),
    ];
    let before = encode_request(&small());
    for (i, change) in changes.iter().enumerate() {
        let mut r = small();
        change(&mut r);
        assert_ne!(encode_request(&r), before, "change {i}");
    }
}

#[test]
fn one_bit_of_the_constant() {
    let mut r = small();
    r.superstructure = ONE;
    let sealed = seal(&r).unwrap();
    assert_eq!(prepare(&sealed).unwrap().request(), &sealed);
    assert_eq!(seal(&sealed).unwrap(), sealed);
    let mut changed = sealed.clone();
    changed.constant = Some(f64::from_bits(sealed.constant.unwrap().to_bits() ^ 1));
    assert_eq!(prepare(&changed).unwrap_err().code, "constant");
    assert_eq!(seal(&changed).unwrap_err().code, "constant");
}

#[test]
fn minus_zero_is_zero() {
    let mut r = small();
    r.superstructure = ONE;
    let job = prepare(&seal(&r).unwrap()).unwrap();
    assert!(job.request().a[0][1].is_sign_positive() && job.request().bulk[0].position[1].is_sign_positive());
    let response = job.evaluate(&[[-0.0, 0.0, 2.0]]).unwrap();
    assert!(response.request.overlayer[0].position[0].is_sign_positive());
}
