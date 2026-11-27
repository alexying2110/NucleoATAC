//! Python bindings (PyO3) for NucleoATAC's native kernels.
//!
//! Python stays the front end; only numerically heavy inner loops live here.

use numpy::{IntoPyArray, PyArray1, PyReadonlyArray1, PyReadonlyArray2, PyUntypedArrayMethods};
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

pub mod npsum;
pub mod occupancy;
pub mod variance;

/// Variance of `sum v_i X_i` with `X ~ Multinomial(r, p)`.
///
/// `exact=True` reproduces the original O(n^2) Cython accumulation bit-for-bit;
/// `exact=False` uses the O(n) closed form.
#[pyfunction]
#[pyo3(signature = (p, v, r, exact = true))]
fn multinomial_variance(
    py: Python<'_>,
    p: PyReadonlyArray1<'_, f64>,
    v: PyReadonlyArray1<'_, f64>,
    r: i64,
    exact: bool,
) -> PyResult<f64> {
    let p = p.as_slice()?;
    let v = v.as_slice()?;
    if p.len() != v.len() {
        return Err(PyValueError::new_err("p and v must be same shape"));
    }
    Ok(py.allow_threads(|| {
        if exact {
            variance::variance_exact(p, v, r)
        } else {
            variance::variance_fast(p, v, r)
        }
    }))
}

/// Occupancy MLE track for one region (port of `OccupancyTrack.calculateOccupancyMLE`).
///
/// Returns `(occ, lower, upper)` arrays of length `length` (NaN where not estimated).
#[pyfunction]
#[pyo3(signature = (mat, mat_off, bias_mat, bias_off, length, step, halfstep, flank,
                    nuc_probs, nfr_probs, alphas, cutoff))]
#[allow(clippy::too_many_arguments, clippy::type_complexity)]
fn occupancy_track<'py>(
    py: Python<'py>,
    mat: PyReadonlyArray2<'py, f64>,
    mat_off: usize,
    bias_mat: PyReadonlyArray2<'py, f64>,
    bias_off: usize,
    length: usize,
    step: usize,
    halfstep: usize,
    flank: usize,
    nuc_probs: PyReadonlyArray1<'py, f64>,
    nfr_probs: PyReadonlyArray1<'py, f64>,
    alphas: PyReadonlyArray1<'py, f64>,
    cutoff: f64,
) -> PyResult<(Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>, Bound<'py, PyArray1<f64>>)> {
    let (mshape, bshape) = (mat.shape().to_vec(), bias_mat.shape().to_vec());
    let m = occupancy::MatView { data: mat.as_slice()?, nrow: mshape[0], ncol: mshape[1] };
    let b = occupancy::MatView { data: bias_mat.as_slice()?, nrow: bshape[0], ncol: bshape[1] };
    if m.nrow != b.nrow || nuc_probs.len() != m.nrow || nfr_probs.len() != m.nrow {
        return Err(PyValueError::new_err("matrix rows and probability vectors must match"));
    }
    if step == 0 {
        return Err(PyValueError::new_err("step must be positive"));
    }
    // every window [i - flank, i + flank] must lie inside both matrices
    let last = length.saturating_sub(1);
    if mat_off < flank
        || bias_off < flank
        || mat_off + last + flank + 1 > m.ncol
        || bias_off + last + flank + 1 > b.ncol
    {
        return Err(PyValueError::new_err("insufficient flanking columns for occupancy windows"));
    }
    let params = occupancy::OccParams {
        nuc_probs: nuc_probs.as_slice()?,
        nfr_probs: nfr_probs.as_slice()?,
        alphas: alphas.as_slice()?,
        cutoff,
    };
    let t = py.allow_threads(|| {
        occupancy::occupancy_track(&m, mat_off, &b, bias_off, length, step, halfstep, flank, &params)
    });
    Ok((t.occ.into_pyarray(py), t.lower.into_pyarray(py), t.upper.into_pyarray(py)))
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(multinomial_variance, m)?)?;
    m.add_function(wrap_pyfunction!(occupancy_track, m)?)?;
    Ok(())
}
