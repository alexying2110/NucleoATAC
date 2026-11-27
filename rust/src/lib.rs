//! Python bindings (PyO3) for NucleoATAC's native kernels.
//!
//! Python stays the front end; only numerically heavy inner loops live here.

use numpy::PyReadonlyArray1;
use pyo3::exceptions::PyValueError;
use pyo3::prelude::*;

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

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_function(wrap_pyfunction!(multinomial_variance, m)?)?;
    Ok(())
}
