/// Spherical Bessel functions j_l(x) and y_l(x) for l = 0 to `top` (DLMF 10.47 to 10.51).
///
/// y is calculated upwards and j downwards, the stable directions of the recurrence
/// f(l-1) + f(l+1) = (2l+1)/x f(l). `None` if y is too large for a floating-point number.
pub(crate) fn spherical(x: f64, top: usize) -> Option<(Vec<f64>, Vec<f64>)> {
    let (sin, cos) = (libm::sin(x), libm::cos(x));
    let mut y = vec![-cos / x; top + 1];
    let (mut before, mut now) = (sin / x, -cos / x);
    for l in 0..top {
        (before, now) = (now, (2 * l + 1) as f64 / x * now - before);
        y[l + 1] = now;
    }

    // Start so far above max(l, x) that the arbitrary start values have no influence.
    let turning = (top as f64).max(x);
    let start = (turning + 5.0 * turning.sqrt()) as usize + 20;
    let mut j = vec![0.0; top + 1];
    let (mut above, mut now) = (0.0, 1e-200);
    let mut j1 = 0.0;
    for l in (0..start).rev() {
        (above, now) = (now, (2 * l + 3) as f64 / x * now - above);
        if now.abs() > 1e200 {
            above *= 1e-200;
            now *= 1e-200;
            j.iter_mut().for_each(|f| *f *= 1e-200);
        }
        if l <= top {
            j[l] = now;
        }
        if l == 0 {
            j1 = above;
        }
    }
    // Known values: j_0 = sin x/x and j_1 = sin x/x^2 - cos x/x. Never both are near 0.
    let known0 = sin / x;
    let known1 = (sin / x - cos) / x;
    let factor = if known0.abs() >= known1.abs() { known0 / now } else { known1 / j1 };
    j.iter_mut().for_each(|f| *f *= factor);
    y[top].is_finite().then_some((j, y))
}
