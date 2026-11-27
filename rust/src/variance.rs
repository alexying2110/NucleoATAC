//! Variance of a weighted multinomial sum.
//!
//! If `X ~ Multinomial(r, p)` and `S = sum_i v_i X_i`, then
//! `Var(S) = r * (sum_i p_i v_i^2 - (sum_i p_i v_i)^2)`.
//!
//! The original NucleoATAC Cython (`multinomial_cov.pyx`) evaluated this with an
//! O(n^2) double loop over all pairs `(i, j >= i)`. `n` is the V-plot size
//! (146 x 121 = 17 666 cells by default), so each call costs ~156 M multiply-adds
//! and dominates the runtime of `nucleoatac nuc`.
//!
//! Two implementations are provided:
//! * [`variance_exact`] reproduces the original accumulation order term by term, so the
//!   result is bit-identical to the Cython version (needed for the byte-identical gate);
//! * [`variance_fast`] is the O(n) closed form. It differs from the exact version only by
//!   floating-point rounding (relative error ~1e-12 in practice).

/// Bit-exact port of `calculateCov(p, v, r)` from `multinomial_cov.pyx`.
///
/// The accumulation order is identical to the original:
/// for each `i`, first the diagonal term `p_i (1 - p_i) v_i^2`, then the
/// off-diagonal terms `p_i p_j (-2) v_i v_j` for `j > i`, left-to-right.
/// The products are also evaluated in the same association order.
///
/// Note: the original left its accumulator uninitialised (C undefined behaviour);
/// we start from 0.0, which is what the original produced in practice (see BUGS.md).
pub fn variance_exact(p: &[f64], v: &[f64], r: i64) -> f64 {
    assert_eq!(p.len(), v.len(), "p and v must be same shape");
    let n = p.len();
    let mut value = 0.0_f64;
    for i in 0..n {
        let pi = p[i];
        let vi = v[i];
        // diagonal: p[i] * (1 - p[i]) * v[i]**2
        value += pi * (1.0 - pi) * (vi * vi);
        // off-diagonal: ((((p[i] * p[j]) * -2.0) * v[i]) * v[j])
        for j in (i + 1)..n {
            value += pi * p[j] * -2.0 * vi * v[j];
        }
    }
    value * (r as f64)
}

/// O(n) closed form: `r * (sum p v^2 - (sum p v)^2)`.
pub fn variance_fast(p: &[f64], v: &[f64], r: i64) -> f64 {
    assert_eq!(p.len(), v.len(), "p and v must be same shape");
    let mut s1 = 0.0_f64;
    let mut s2 = 0.0_f64;
    for (&pi, &vi) in p.iter().zip(v) {
        let pv = pi * vi;
        s1 += pv;
        s2 += pv * vi;
    }
    (s2 - s1 * s1) * (r as f64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn exact_matches_closed_form() {
        let p = [0.1, 0.2, 0.3, 0.4];
        let v = [1.0, -2.0, 0.5, 3.0];
        let a = variance_exact(&p, &v, 7);
        let b = variance_fast(&p, &v, 7);
        assert!((a - b).abs() < 1e-12 * a.abs().max(1.0), "{a} vs {b}");
    }

    #[test]
    fn degenerate_single_cell_has_zero_variance() {
        assert_eq!(variance_exact(&[1.0], &[5.0], 10), 0.0);
        assert_eq!(variance_fast(&[1.0], &[5.0], 10), 0.0);
    }
}
