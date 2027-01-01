//! The number of the interface and the bytes `PSR1` which belong to it. Invented numbers, no calculation.

use phsh_job::{encode_response, EnergiesV1, Phase, RequestV1, ResponseV1, SiteResultV1, SiteV1};
use phsh_job_c::phsh_job_interface;

#[test]
fn the_header_has_the_number_of_the_library() {
    assert_eq!(phsh_job_interface(), 2);
    let line = format!("#define PHSH_JOB_INTERFACE {}\n", phsh_job_interface());
    assert!(include_str!("../include/phsh_job.h").contains(&line));
}

/// psr1.hex was written from the description in the header, not by the job. input.test.mjs reads it too.
#[test]
fn the_tables_of_interface_2_have_these_bytes() {
    let site = |label: &str, z, height| SiteV1 { label: label.into(), z, position: [0.0, 0.0, height], radius: 1.1 };
    let request = RequestV1 {
        a: [[2.9, 0.0, 0.0], [0.0, 2.7, 0.0], [0.0, 0.0, -2.5]],
        superstructure: [[2, 1], [-1, 3]],
        repeats: 3,
        bulk: vec![site("Al", 13, 0.0)],
        overlayer: vec![site("Ni", 28, 2.5)],
        energies: EnergiesV1 { start: 40.0, step: 10.0, count: 2, vr: -9.0 },
        l_max: 0,
        constant: Some(-0.5),
    };
    let phase = Phase { up: 1.0, down: 2.0, mean: 3.0, coherence: 4.0, error: 5.0, mesh_error: 6.0 };
    let row = SiteResultV1 { step: 0.125, coherence: 0.25, error: 0.375, phases: vec![phase] };
    let response = ResponseV1 {
        request,
        constant: -0.5,
        energies: vec![1.5, 2.5],
        sites: vec![row],
        bulk_warnings: 24,
        slab_warnings: 258,
    };
    let golden: String = include_str!("psr1.hex").split_whitespace().collect();
    let bytes: String = encode_response(&response).iter().map(|b| format!("{b:02x}")).collect();
    assert_eq!(bytes, golden);
}
