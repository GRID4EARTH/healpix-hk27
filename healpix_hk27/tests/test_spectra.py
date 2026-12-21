import numpy as np
import pytest

from healpix_hk27.spectra import area_mean_rel_diff, compare, cross_cl, ell_of, lmax_of, summary


def random_alm(lmax, rng, slope=2.0):
    ell = ell_of(lmax)
    cl = 1.0 / (1.0 + ell) ** slope
    a = (rng.standard_normal(ell.size) + 1j * rng.standard_normal(ell.size)) * np.sqrt(cl / 2)
    a[: lmax + 1] = a[: lmax + 1].real * np.sqrt(2)  # m = 0 is real
    return a


def test_lmax_of():
    assert lmax_of(ell_of(17).size) == 17
    with pytest.raises(ValueError):
        lmax_of(11)  # not a triangular number


def test_cross_cl_matches_a_direct_sum():
    rng = np.random.default_rng(1)
    lmax = 12
    a, b = random_alm(lmax, rng), random_alm(lmax, rng)
    got = cross_cl(a, b)
    want = np.zeros(lmax + 1)
    i = 0
    for m in range(lmax + 1):
        for ell in range(m, lmax + 1):
            term = (a[i] * np.conj(b[i])).real
            want[ell] += term if m == 0 else 2 * term
            i += 1
    want /= 2 * np.arange(lmax + 1) + 1
    np.testing.assert_allclose(got, want, rtol=1e-13)


def test_residual_is_src_plus_dst_minus_twice_cross():
    rng = np.random.default_rng(2)
    a = random_alm(30, rng)
    b = 0.9 * a + 0.1 * random_alm(30, rng)
    sp = compare(a, b)
    np.testing.assert_allclose(sp.res, sp.src + sp.dst - 2 * sp.cross, rtol=1e-10, atol=1e-16)


def test_identical_fields():
    a = random_alm(40, np.random.default_rng(3))
    sp = compare(a, a)
    np.testing.assert_allclose(sp.transfer[1:], 1.0)
    np.testing.assert_allclose(sp.coherence[1:], 1.0)
    assert np.all(sp.res == 0)
    s = summary(sp, bands=((1, 20), (21, 40)))
    assert s["res_over_src_total"] == 0
    assert [b["transfer"] for b in s["bands"]] == pytest.approx([1.0, 1.0])


def test_a_beam_shows_as_transfer():
    lmax = 60
    a = random_alm(lmax, np.random.default_rng(4))
    beam = np.exp(-0.5 * ell_of(lmax) * (ell_of(lmax) + 1) * np.radians(2.0) ** 2)
    sp = compare(a, a * beam)
    want = np.exp(-0.5 * np.arange(lmax + 1) * (np.arange(lmax + 1) + 1) * np.radians(2.0) ** 2)
    np.testing.assert_allclose(sp.transfer[1:], want[1:], rtol=1e-12)
    # a pure smoothing keeps the coherence at 1
    np.testing.assert_allclose(sp.coherence[1:], 1.0, rtol=1e-12)


def test_area_mean_rel_diff_weights_and_nan():
    y = np.array([1.0, 3.0, np.nan])
    w = np.array([3.0, 1.0, 5.0])
    src, dst, rel = area_mean_rel_diff(y, w, None, np.array([1.5, np.nan, 1.5]))
    assert src == pytest.approx(1.5)
    assert dst == pytest.approx(1.5)
    assert rel == pytest.approx(0.0)


def test_area_mean_rel_diff_given_source_mean_and_zero():
    _, _, rel = area_mean_rel_diff(None, None, 2.0, np.array([2.2, 2.2]))
    assert rel == pytest.approx(0.1)
    assert area_mean_rel_diff(None, None, 0.0, np.zeros(3))[2] is None
