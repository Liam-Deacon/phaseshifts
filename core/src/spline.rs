//! Cubic splines, for the potential of step 1 and the density tables of step 2.

/// Coefficients of 1, s, s^2 and s^3.
pub(crate) type Cubic = [f64; 4];

/// The same polynomial around the point s.
pub(crate) fn shift([a, b, c, d]: Cubic, s: f64) -> Cubic {
    [a + s * (b + s * (c + s * d)), b + s * (2.0 * c + s * 3.0 * d), c + s * 3.0 * d, d]
}

/// Cubic spline through at least 4 knots. The unknowns m are the second derivatives. Ends: the
/// third derivative of the first piece is the one of the cubic through the first four knots, and
/// the last two pieces are one cubic ("not a knot").
pub(crate) fn spline(t: &[f64], u: &[f64]) -> Vec<Cubic> {
    let n = t.len() - 1; // number of pieces
    let h: Vec<f64> = (0..n).map(|i| t[i + 1] - t[i]).collect();
    let slope: Vec<f64> = (0..n).map(|i| (u[i + 1] - u[i]) / h[i]).collect();
    let bend = |i: usize| (slope[i + 1] - slope[i]) / (h[i + 1] + h[i]);
    let first = 6.0 * (bend(1) - bend(0)) / (t[3] - t[0]);
    let ratio = h[n - 1] / h[n - 2];

    let mut m = vec![0.0; n + 1];
    let mut upper = vec![0.0; n + 1];
    for i in 1..n {
        let (mut below, mut diagonal, mut right) = (h[i - 1], 2.0 * (h[i - 1] + h[i]), 6.0 * (slope[i] - slope[i - 1]));
        if i == 1 {
            below = 0.0;
            diagonal += h[0];
            right += h[0] * h[0] * first;
        }
        if i == n - 1 {
            below -= h[i] * ratio;
            diagonal += h[i] * (1.0 + ratio);
        }
        let pivot = diagonal - below * upper[i - 1];
        upper[i] = h[i] / pivot;
        m[i] = (right - below * m[i - 1]) / pivot;
    }
    for i in (1..n - 1).rev() {
        m[i] -= upper[i] * m[i + 1];
    }
    m[0] = m[1] - h[0] * first;
    m[n] = m[n - 1] + ratio * (m[n - 1] - m[n - 2]);

    let coefficients =
        |i: usize| [u[i], slope[i] - h[i] * (2.0 * m[i] + m[i + 1]) / 6.0, m[i] / 2.0, (m[i + 1] - m[i]) / h[i] / 6.0];
    (0..n).map(coefficients).collect()
}
