//! Nucleosome occupancy by maximum likelihood (the `nucleoatac occ` hot loop).
//!
//! For every `step`-th position of a region, the fragment-size histogram in a window of
//! `2*flank+1` bp is modelled as a mixture
//! `alpha * nucleosomal + (1 - alpha) * nucleosome-free` (both reweighted by the local
//! Tn5 sequence bias). `alpha` is chosen from a fixed grid by maximum likelihood, with a
//! likelihood-ratio confidence interval.
//!
//! This is a line-by-line port of `OccupancyTrack.calculateOccupancyMLE` and
//! `calculateOccupancy` from Occupancy.py. All sums follow numpy's pairwise order
//! (see [`crate::npsum`]), so the arithmetic matches the numpy original; the only
//! intended difference is speed (log is only evaluated where the window has reads).

use crate::npsum::{pairwise_sum, pairwise_sum_sparse};

/// Inputs shared by all windows of one region.
pub struct OccParams<'a> {
    /// Normalised nucleosomal fragment-size distribution (length `nsizes`).
    pub nuc_probs: &'a [f64],
    /// Normalised nucleosome-free fragment-size distribution (length `nsizes`).
    pub nfr_probs: &'a [f64],
    /// Grid of occupancy values (`np.linspace(0, 1, 101)` in the original).
    pub alphas: &'a [f64],
    /// Chi-square cutoff for the confidence interval.
    pub cutoff: f64,
}

/// Output tracks; positions that were never estimated stay NaN.
pub struct OccTrack {
    pub occ: Vec<f64>,
    pub lower: Vec<f64>,
    pub upper: Vec<f64>,
}

/// A row-major matrix view: `nrow` fragment sizes x `ncol` genomic positions.
pub struct MatView<'a> {
    pub data: &'a [f64],
    pub nrow: usize,
    pub ncol: usize,
}

impl MatView<'_> {
    fn row(&self, r: usize) -> &[f64] {
        &self.data[r * self.ncol..(r + 1) * self.ncol]
    }
}

/// Port of `calculateOccupancy(inserts, bias, params)`; returns `(occ, lower, upper)`.
///
/// `inserts` is the per-size read count in the window and `bias` the per-size summed
/// bias. Only sizes with `inserts > 0` contribute to the log-likelihood (0 * finite = 0),
/// which is exact as long as no mixture probability is 0 — checked, with a dense fallback.
pub fn occupancy_mle(inserts: &[f64], bias: &[f64], p: &OccParams) -> (f64, f64, f64) {
    let n = inserts.len();
    let nuc: Vec<f64> = p.nuc_probs.iter().zip(bias).map(|(a, b)| a * b).collect();
    let nuc_sum = pairwise_sum(&nuc);
    let nuc: Vec<f64> = nuc.iter().map(|x| x / nuc_sum).collect();
    let nfr: Vec<f64> = p.nfr_probs.iter().zip(bias).map(|(a, b)| a * b).collect();
    let nfr_sum = pairwise_sum(&nfr);
    let nfr: Vec<f64> = nfr.iter().map(|x| x / nfr_sum).collect();

    // A zero (or non-finite) probability anywhere would make 0 * log(0) = NaN in the
    // original, poisoning the whole log-likelihood; only the dense path reproduces that.
    let degenerate = nuc.iter().chain(&nfr).any(|x| !(x.is_finite() && *x > 0.0));
    let idx: Vec<usize> = (0..n).filter(|&s| inserts[s] != 0.0).collect();

    let mut logliks = Vec::with_capacity(p.alphas.len());
    let mut terms = vec![0.0; if degenerate { n } else { idx.len() }];
    for &alpha in p.alphas {
        let beta = 1.0 - alpha;
        let ll = if degenerate {
            for s in 0..n {
                terms[s] = (alpha * nuc[s] + beta * nfr[s]).ln() * inserts[s];
            }
            pairwise_sum(&terms)
        } else {
            for (t, &s) in terms.iter_mut().zip(&idx) {
                *t = (alpha * nuc[s] + beta * nfr[s]).ln() * inserts[s];
            }
            pairwise_sum_sparse(n, &idx, &terms)
        };
        logliks.push(if ll.is_nan() { f64::NEG_INFINITY } else { ll });
    }

    // np.argmax: first index of the maximum.
    let mut best = 0;
    for (j, &l) in logliks.iter().enumerate() {
        if l > logliks[best] {
            best = j;
        }
    }
    let max_ll = logliks[best];
    let inside: Vec<usize> = (0..logliks.len())
        .filter(|&j| 2.0 * (max_ll - logliks[j]) < p.cutoff)
        .collect();
    let lo = *inside.first().expect("ratio of the maximum itself is 0 < cutoff");
    let hi = *inside.last().unwrap();
    (p.alphas[best], p.alphas[lo], p.alphas[hi])
}

/// Port of `OccupancyTrack.calculateOccupancyMLE`.
///
/// * `mat`/`bias_mat`: fragment-count and bias matrices (rows = sizes `0..upper`);
/// * `mat_off`/`bias_off`: column of the track's first base in each matrix;
/// * `len`: track length; windows are centred every `step` bases starting at `halfstep`
///   and each estimate is copied to the `step` bases around its centre.
#[allow(clippy::too_many_arguments)]
pub fn occupancy_track(
    mat: &MatView,
    mat_off: usize,
    bias_mat: &MatView,
    bias_off: usize,
    len: usize,
    step: usize,
    halfstep: usize,
    flank: usize,
    p: &OccParams,
) -> OccTrack {
    let nsizes = mat.nrow;
    let win = 2 * flank + 1;
    let mut out = OccTrack {
        occ: vec![f64::NAN; len],
        lower: vec![f64::NAN; len],
        upper: vec![f64::NAN; len],
    };
    let mut inserts = vec![0.0; nsizes];
    let mut bias = vec![0.0; nsizes];
    let mut i = halfstep;
    while i < len {
        let c0 = mat_off + i - flank;
        let mut any = false;
        for r in 0..nsizes {
            // np.sum(mat.get(...), axis=1): pairwise over the window columns.
            inserts[r] = pairwise_sum(&mat.row(r)[c0..c0 + win]);
            any |= inserts[r] > 0.0;
        }
        if any {
            let b0 = bias_off + i - flank;
            for r in 0..nsizes {
                bias[r] = pairwise_sum(&bias_mat.row(r)[b0..b0 + win]);
            }
            let (o, l, u) = occupancy_mle(&inserts, &bias, p);
            let left = i - halfstep;
            let right = (i + halfstep + 1).min(len);
            out.occ[left..right].fill(o);
            out.lower[left..right].fill(l);
            out.upper[left..right].fill(u);
        }
        i += step;
    }
    out
}
