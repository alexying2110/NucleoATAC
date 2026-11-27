//! Summation that reproduces numpy's `np.sum` for float64 bit-for-bit.
//!
//! numpy reduces contiguous float64 data with a blocked pairwise algorithm
//! (`pairwise_sum_DOUBLE` in numpy/_core/src/umath/loops_utils.h.src):
//! * `n < 8`: plain left-to-right sum starting from 0;
//! * `n <= 128`: eight interleaved accumulators, combined as
//!   `((r0+r1)+(r2+r3))+((r4+r5)+(r6+r7))`, then the `n % 8` tail added in order;
//! * otherwise split at `n/2` rounded down to a multiple of 8 and recurse.
//!
//! Matching this order lets the Rust kernels produce exactly the same floats as the
//! numpy code they replace, so outputs stay comparable byte for byte.

const BLOCK: usize = 128;

/// `np.sum(a)` for a contiguous float64 slice.
pub fn pairwise_sum(a: &[f64]) -> f64 {
    let n = a.len();
    if n < 8 {
        let mut res = 0.0;
        for &x in a {
            res += x;
        }
        res
    } else if n <= BLOCK {
        let mut r = [0.0_f64; 8];
        r.copy_from_slice(&a[..8]);
        let full = n - (n % 8);
        let mut i = 8;
        while i < full {
            for j in 0..8 {
                r[j] += a[i + j];
            }
            i += 8;
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for &x in &a[full..] {
            res += x;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        pairwise_sum(&a[..n2]) + pairwise_sum(&a[n2..])
    }
}

/// `np.sum(a)` where `a` is a length-`n` vector that is zero except at the sorted,
/// distinct indices `idx` (values `vals`).
///
/// Adding an exact zero never changes a float sum, so we can skip the zero terms and
/// still follow numpy's pairwise tree exactly; cost is O(nnz + log n) instead of O(n).
/// (The only representable difference is the sign of an all-zero result, which callers
/// here never depend on.)
pub fn pairwise_sum_sparse(n: usize, idx: &[usize], vals: &[f64]) -> f64 {
    debug_assert_eq!(idx.len(), vals.len());
    sparse_rec(0, n, idx, vals)
}

/// Sum over the global index range `[lo, lo + n)`; `idx`/`vals` are the nonzeros in it.
fn sparse_rec(lo: usize, n: usize, idx: &[usize], vals: &[f64]) -> f64 {
    if idx.is_empty() {
        return 0.0;
    }
    if n < 8 {
        let mut res = 0.0;
        for &v in vals {
            res += v;
        }
        res
    } else if n <= BLOCK {
        let full = lo + n - (n % 8);
        let mut r = [0.0_f64; 8];
        let mut res_tail = Vec::new();
        for (&i, &v) in idx.iter().zip(vals) {
            if i < full {
                r[(i - lo) % 8] += v;
            } else {
                res_tail.push(v);
            }
        }
        let mut res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
        for v in res_tail {
            res += v;
        }
        res
    } else {
        let mut n2 = n / 2;
        n2 -= n2 % 8;
        let split = idx.partition_point(|&i| i < lo + n2);
        sparse_rec(lo, n2, &idx[..split], &vals[..split])
            + sparse_rec(lo + n2, n - n2, &idx[split..], &vals[split..])
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn lcg(seed: &mut u64) -> f64 {
        *seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        ((*seed >> 11) as f64 / (1u64 << 53) as f64 - 0.5) * 1e3
    }

    #[test]
    fn sparse_equals_dense() {
        let mut s = 42;
        for n in [1usize, 5, 8, 9, 64, 121, 128, 129, 251, 1000] {
            let mut dense = vec![0.0; n];
            let mut idx = vec![];
            let mut vals = vec![];
            for i in 0..n {
                if lcg(&mut s) > 300.0 {
                    let v = lcg(&mut s);
                    dense[i] = v;
                    idx.push(i);
                    vals.push(v);
                }
            }
            let a = pairwise_sum(&dense);
            let b = pairwise_sum_sparse(n, &idx, &vals);
            assert!(a == b || (a == 0.0 && b == 0.0), "n={n}: {a} vs {b}");
        }
    }
}
