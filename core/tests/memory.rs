//! A computer which gives at most 1 GB at once. Real ones differ: macOS grants 80 TB, others refuse much less.
use phaseshifts_core::{crystal, Atom, CrystalOptions, Error, Fault, Site};
use std::alloc::{GlobalAlloc, Layout, System};

struct Small;

// SAFETY: everything comes from the allocator of the system, or is refused, which is allowed.
unsafe impl GlobalAlloc for Small {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        if layout.size() > 1_000_000_000 {
            return std::ptr::null_mut();
        }
        System.alloc(layout)
    }
    unsafe fn dealloc(&self, start: *mut u8, layout: Layout) {
        System.dealloc(start, layout)
    }
}

#[global_allocator]
static MEMORY: Small = Small;

/// Empty spheres in one row, with 32 MB for the result of each.
fn row(count: usize, distance: f64) -> Fault {
    let r: Vec<f64> = (0..100).map(|k| 1e-4 * (0.1 * k as f64).exp()).collect();
    let empty = Atom::new(&r, &[0.0; 100], 0.0, 0.0).unwrap();
    let sites: Vec<Site> =
        (0..count).map(|i| Site { position: [distance * i as f64, 0.0, 0.0], radius: 0.4, kind: 0 }).collect();
    let cell = [[count as f64, 0.0, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]];
    let options = CrystalOptions { points: 1_000_000, ..CrystalOptions::default() };
    crystal(&[empty], &cell, &sites, &options, None).map(|_| ()).unwrap_err()
}

#[test]
fn missing_memory_is_an_error() {
    let results = row(40, 1.0);
    assert_eq!((results.error, results.value), (Error::Memory, 40.0 * 32e6));
    let calculation = row(100_000, 0.0); // asked before the slow comparison of all pairs
    assert_eq!((calculation.error, calculation.value), (Error::Memory, 100_000.0 * 20e3));
}

#[test]
fn wrong_places_are_found_before_the_memory_for_the_results() {
    let fault = row(10_000, 0.0); // 320 GB
    assert_eq!((fault.error, fault.which), (Error::SamePlace, [0, 1]));
}
