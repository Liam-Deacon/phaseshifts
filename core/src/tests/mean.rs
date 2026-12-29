use crate::average;

/// The errors of the mean follow from the errors of both phases, also where S is small.
#[test]
fn error_of_the_mean_is_its_first_order_change() {
    let small = 1e-6;
    let mut largest: f64 = 0.0;
    for l in 1..=4 {
        for i in 0..100 {
            let (l, up, down) = (l as f64, 0.3, 0.3 + 0.0314 * i as f64);
            let mean = |a: f64, b: f64| average(l, [a, 0.0, 0.0], [b, 0.0, 0.0]).mean;
            let change = |a: f64, b: f64| (mean(up + a, down + b) - mean(up - a, down - b)).abs() / 2.0;
            // only one phase has an error, then both with the worst sign
            for (a, b) in [(small, 0.0), (0.0, small), (small, 3.0 * small)] {
                let result = average(l, [up, a, 2.0 * a], [down, b, 2.0 * b]);
                let expected = change(a, b).max(change(a, -b)).max(a).max(b);
                assert!((result.error / expected - 1.0).abs() < 1e-3, "l = {l}, {i}: {} {expected}", result.error);
                assert_eq!(result.mesh_error, 2.0 * result.error);
                largest = largest.max(result.error / a.max(b));
            }
        }
    }
    println!("largest error of the mean / error of a phase: {largest:.1}");
    assert!(largest > 3.0);
}
