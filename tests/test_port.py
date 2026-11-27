"""Tests for the Python 3 port: equivalence of the fast paths with the original code."""
import numpy as np
import pytest
from scipy import optimize

from nucleoatac_native import multinomial_variance
from pyatac.utils import py2str


def test_py2str_matches_python2_float_str():
    assert py2str(0.1 + 0.2) == '0.3'            # py2: %.12g
    assert py2str(5.0) == '5.0'
    assert py2str(-3.0) == '-3.0'
    assert py2str(1e16) == '1e+16'
    assert py2str(float('nan')) == 'nan'
    assert py2str(np.float64(0.1) + np.float64(0.2)) == '0.30000000000000004'  # numpy keeps repr
    assert py2str(7) == '7'


def _variance_reference(p, v, r):
    """Original Cython loop (with the accumulator initialised to 0)."""
    value = 0.0
    for i in range(len(p)):
        for j in range(i, len(p)):
            if i == j:
                value += p[i] * (1 - p[i]) * v[i] ** 2
            else:
                value += p[i] * p[j] * -2 * v[i] * v[j]
    return value * r


def test_variance_exact_is_bit_identical_and_fast_is_close():
    rng = np.random.default_rng(0)
    p = rng.random(200); p /= p.sum()
    v = rng.normal(size=200)
    ref = _variance_reference(p, v, 9)
    assert multinomial_variance(p, v, 9, exact=True) == ref
    assert multinomial_variance(p, v, 9, exact=False) == pytest.approx(ref, rel=1e-12)


def test_bias_matrix_gather_equals_convolution():
    from pyatac.chunkmat2d import BiasMat2D
    from pyatac.tracks import Track
    for upper, lower in [(251, 0), (250, 0), (251, 105)]:
        rng = np.random.default_rng(1)
        n = 500
        bt = Track('c', 0, n + upper + 2, vals=rng.normal(-3, 1, n + upper + 2), log=True)
        m = BiasMat2D('c', upper, n, lower, upper)
        m.makeBiasMat(bt)
        off = upper // 2
        bias = bt.get(m.start - off, m.end + off)
        pat = np.zeros((upper - lower, upper + (upper - 1) % 2)); mid = upper // 2
        for i in range(lower, upper):
            pat[i - lower, mid + (i - 1) // 2] = 1
            pat[i - lower, mid - (i // 2)] = 1
        ref = np.array([np.exp(np.convolve(bias, pat[i], mode='valid')) for i in range(upper - lower)])
        assert np.array_equal(ref, m.mat)


def test_vectorised_brute_grid_matches_scipy_brute():
    from scipy.special import gamma
    from nucleoatac.Occupancy import _gamma_grid_sse
    rng = np.random.default_rng(2)
    x = np.arange(30, 115)
    y = np.abs(rng.normal(0.01, 0.003, len(x)))
    pr = ((0.01, 10), (0.01, 150), (0.01, 1))

    def gamma_fit(X, o, p):
        k, theta, a = p
        xm = X - o
        res = np.zeros(len(xm))
        nz = xm >= 0 if k >= 1 else xm > 0
        res[nz] = a * xm[nz] ** (k - 1) * np.exp(-xm[nz] / theta) / (theta ** k * gamma(k))
        return res
    f = lambda p: np.sum((gamma_fit(x, 20, p) - y) ** 2)
    ref = optimize.brute(f, pr, full_output=True, finish=None)
    J, _ = _gamma_grid_sse(x, 20, y, pr)
    assert np.array_equal(J, ref[3])


def test_occupancy_kernel_matches_numpy_reference():
    from nucleoatac.Occupancy import OccupancyTrack, OccupancyCalcParams
    from pyatac.chunkmat2d import ChunkMat2D
    from pyatac.fragmentsizes import FragmentSizes
    rng = np.random.default_rng(3)
    upper, flank, L = 251, 60, 400

    class Dist:
        nuc_fit = FragmentSizes(0, upper, vals=rng.random(upper) + 0.01)
        nfr_fit = FragmentSizes(0, upper, vals=rng.random(upper) + 0.01)

    class P:
        pass
    params = P()
    params.upper, params.flank, params.step, params.halfstep = upper, flank, 5, 2
    params.occ_calc_params = OccupancyCalcParams(0, upper, Dist(), ci=0.9)
    mat = ChunkMat2D('c', 1000 - flank, 1000 + L + flank, 0, upper)
    mat.mat = (rng.random(mat.mat.shape) < 0.002).astype(float)
    bias = ChunkMat2D('c', 1000 - flank, 1000 + L + flank, 0, upper)
    bias.mat = rng.random(bias.mat.shape)
    a, b = OccupancyTrack('c', 1000, 1000 + L), OccupancyTrack('c', 1000, 1000 + L)
    a.calculateOccupancyMLE(mat, bias, params)
    b.calculateOccupancyMLE_py(mat, bias, params)
    for x, y in [(a.vals, b.vals), (a.lower_bound, b.lower_bound), (a.upper_bound, b.upper_bound)]:
        np.testing.assert_array_equal(x, y)


def test_rowwise_fft_correlation_matches_scipy():
    from scipy import signal
    from pyatac.utils import correlate_rows_valid
    rng = np.random.default_rng(4)
    m = rng.poisson(0.05, (146, 700)).astype(float)
    v = rng.random((146, 121))
    ref = signal.correlate(m, v, mode='valid')[0]
    np.testing.assert_allclose(correlate_rows_valid(m, v), ref, rtol=1e-12, atol=1e-12 * np.abs(ref).max())
