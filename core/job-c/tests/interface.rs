//! The C functions: the reader of a request, the statuses, the pointers and the bytes of a failure.

use phsh_job::{encode_request, encode_response, prepare, seal, EnergiesV1, RequestV1, SiteV1};
use phsh_job_c::*;
use std::ptr::{null, null_mut};

fn request() -> RequestV1 {
    let site = |label: &str, z, height| SiteV1 { label: label.into(), z, position: [0.0, 0.0, height], radius: 1.1 };
    RequestV1 {
        a: [[2.9, 0.0, 0.0], [0.0, 2.7, 0.0], [0.0, 0.0, -2.5]],
        superstructure: [[1, 0], [0, 1]],
        repeats: 4,
        bulk: vec![site("Al", 13, 0.0)],
        overlayer: vec![site("Ni", 28, 2.5)],
        energies: EnergiesV1 { start: 40.0, step: 10.0, count: 2, vr: -9.0 },
        l_max: 2,
        constant: None,
    }
}

/// The bytes behind `pointer`, which is freed.
fn take(pointer: *mut Vec<u8>) -> Vec<u8> {
    assert!(!pointer.is_null());
    unsafe {
        let bytes = std::slice::from_raw_parts(phsh_job_data(pointer), phsh_job_length(pointer)).to_vec();
        phsh_job_free_bytes(pointer);
        bytes
    }
}

fn sealed(bytes: &[u8]) -> (i32, *mut Vec<u8>) {
    let mut result = std::ptr::dangling_mut::<Vec<u8>>(); // must be overwritten in every case
    let status = unsafe { phsh_job_seal(bytes.as_ptr(), bytes.len(), &mut result) };
    (status, result)
}

#[test]
fn seal_prepare_and_evaluate_give_the_bytes_of_the_job() {
    assert_eq!(phsh_job_interface(), 2);
    let expected = seal(&request()).unwrap();
    let (status, result) = sealed(&encode_request(&request()));
    assert_eq!(status, 0);
    let bytes = take(result);
    assert_eq!(bytes, encode_request(&expected));

    let (mut prepared, mut failure) = (null_mut(), std::ptr::dangling_mut::<Vec<u8>>());
    let status = unsafe { phsh_job_prepare(bytes.as_ptr(), bytes.len(), &mut prepared, &mut failure) };
    if status != 0 {
        panic!("{status} {}", String::from_utf8_lossy(&take(failure)));
    }
    assert!(failure.is_null() && !prepared.is_null());
    let job = prepare(&expected).unwrap();
    for height in [2.5, 2.6] {
        let positions = [0.0, 0.0, height];
        let mut result = null_mut();
        let status = unsafe { phsh_job_evaluate(prepared, positions.as_ptr(), 1, &mut result) };
        if status != 0 {
            panic!("{status} {}", String::from_utf8_lossy(&take(result)));
        }
        assert!(take(result) == encode_response(&job.evaluate(&[positions]).unwrap()), "height {height}");
    }
    unsafe { phsh_job_free_prepared(prepared) };
}

fn text(out: &mut Vec<u8>, text: &str) {
    out.extend((text.len() as u32).to_be_bytes());
    out.extend(text.bytes());
}

#[test]
fn a_failure_has_these_bytes() {
    let mut r = request();
    r.overlayer[0].position[2] = 0.5;
    let job = prepare(&seal(&r).unwrap()).unwrap();
    let failure = job.evaluate(&[[0.0, 0.0, 0.5]]).unwrap_err();
    assert!(failure.forbidden() && failure.core.is_some() && !failure.ids.is_empty());
    let mut expected = b"PSF1".to_vec();
    text(&mut expected, "overlap");
    text(&mut expected, "slab");
    expected.extend((failure.ids.len() as u32).to_be_bytes());
    failure.ids.iter().for_each(|id| text(&mut expected, id));
    expected.push(1);
    expected.extend(failure.core.unwrap().to_be_bytes());
    text(&mut expected, &failure.message);
    expected.push(1);

    let bytes = encode_request(job.request());
    let (mut prepared, mut none) = (null_mut(), null_mut());
    assert_eq!(unsafe { phsh_job_prepare(bytes.as_ptr(), bytes.len(), &mut prepared, &mut none) }, 0);
    let mut result = null_mut();
    let positions = [0.0, 0.0, 0.5];
    assert_eq!(unsafe { phsh_job_evaluate(prepared, positions.as_ptr(), 1, &mut result) }, 1);
    assert_eq!(take(result), expected);
    unsafe { phsh_job_free_prepared(prepared) };

    // without a core number, without ids, not forbidden
    let unsealed = encode_request(&request());
    let (mut prepared, mut result) = (std::ptr::dangling_mut(), null_mut());
    assert_eq!(unsafe { phsh_job_prepare(unsealed.as_ptr(), unsealed.len(), &mut prepared, &mut result) }, 1);
    assert!(prepared.is_null());
    let mut expected = b"PSF1".to_vec();
    text(&mut expected, "not_sealed");
    text(&mut expected, "input");
    expected.extend([0; 5]);
    text(&mut expected, "the request has no constant, seal it first");
    expected.push(0);
    assert_eq!(take(result), expected);
}

#[test]
fn the_reader_is_strict() {
    let mut r = request();
    r.constant = Some(-0.5);
    let good = encode_request(&r);
    assert_eq!(read_request(&good), Some(r.clone()));
    let refused = |bytes: &[u8], what: &str| {
        assert_eq!(read_request(bytes), None, "{what}");
        assert_eq!(sealed(bytes), (2, null_mut()), "{what}");
    };
    for length in 0..good.len() {
        refused(&good[..length], &format!("cut at {length}"));
    }
    refused(&[&good[..], &[0]].concat(), "one byte more");
    let changed = |at: usize, new: &[u8]| {
        let mut bytes = good.clone();
        bytes[at..at + new.len()].copy_from_slice(new);
        bytes
    };
    refused(&changed(0, b"PSR1"), "another name");
    refused(&changed(good.len() - 9, &[2]), "flag 2");
    let mut unsealed = encode_request(&request());
    *unsealed.last_mut().unwrap() = 2;
    refused(&unsealed, "flag 2 at the end");
    // 4 name, 72 cell, 16 superstructure, 4 repeats, then the number of bulk atoms and the length of a label
    refused(&changed(96, &[0xff; 4]), "atoms");
    refused(&changed(100, &[0xff; 4]), "length of a label");
    refused(&changed(104, &[0xff]), "not UTF-8");
    // a size which the job refuses is not the business of the reader
    r.l_max = u32::MAX;
    assert_eq!(read_request(&encode_request(&r)), Some(r));
}

#[test]
fn wrong_pointers() {
    let bytes = encode_request(&seal(&request()).unwrap());
    let (request, length) = (bytes.as_ptr(), bytes.len());
    let (mut prepared, mut result) = (null_mut(), null_mut());
    unsafe {
        assert_eq!(phsh_job_seal(request, length, null_mut()), 3);
        assert_eq!(phsh_job_seal(null(), length, &mut result), 3);
        assert_eq!(phsh_job_seal(request, usize::MAX, &mut result), 3);
        assert_eq!(phsh_job_prepare(request, length, null_mut(), &mut result), 3);
        assert_eq!(phsh_job_prepare(request, length, &mut prepared, null_mut()), 3);
        assert_eq!(phsh_job_prepare(null(), length, &mut prepared, &mut result), 3);
        assert_eq!(phsh_job_prepare(request, length, &mut prepared, &mut result), 0);
        let positions = [0.0, 0.0, 2.5, 0.0];
        let at = positions.as_ptr();
        assert_eq!(phsh_job_evaluate(null(), at, 1, &mut result), 3);
        assert_eq!(phsh_job_evaluate(prepared, null(), 1, &mut result), 3);
        assert_eq!(phsh_job_evaluate(prepared, at.cast::<u8>().add(1).cast(), 1, &mut result), 3);
        assert_eq!(phsh_job_evaluate(prepared, at, usize::MAX / 8, &mut result), 3);
        assert_eq!(phsh_job_evaluate(prepared, at, 1, null_mut()), 3);
        assert!(result.is_null());
        // a wrong number of atoms is a failure of the job
        assert_eq!(phsh_job_evaluate(prepared, at, 0, &mut result), 1);
        assert_eq!(&take(result)[4..13], b"\0\0\0\x05count");
        assert!(phsh_job_data(null()).is_null());
        assert_eq!(phsh_job_length(null()), 0);
        phsh_job_free_bytes(null_mut());
        phsh_job_free_prepared(null_mut());
        phsh_job_free_prepared(prepared);
    }
}
