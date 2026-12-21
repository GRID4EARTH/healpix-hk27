"""The chain on two real grids: a band-limited field sampled on a Gaussian
grid and on the HEALPix cell centres (WGS84) gives the same coefficients."""

import numpy as np
import pytest

from healpix_hk27.spectra import compare, ell_of

torch = pytest.importorskip("torch")
healpix_analyse = pytest.importorskip("healpix_analyse")


def gaussian_grid(nlat):
    x, _ = np.polynomial.legendre.leggauss(nlat)
    lat = np.degrees(np.arcsin(x))
    lon = np.arange(2 * nlat) * 180.0 / nlat
    LAT, LON = np.meshgrid(lat, lon, indexing="ij")
    return LAT.ravel(), LON.ravel()


@pytest.mark.parametrize("level,lmax", [(4, 24)])
def test_same_field_on_two_grids(level, lmax):
    from healpix_analyse import RingSHT

    rng = np.random.default_rng(0)
    ell = ell_of(lmax)
    a = (rng.standard_normal(ell.size) + 1j * rng.standard_normal(ell.size)) / (1 + ell)
    a[: lmax + 1] = a[: lmax + 1].real
    lat, lon = gaussian_grid(lmax + 2)
    grid = RingSHT.from_latlon(lat, lon, lmax, quadrature="gauss_legendre")
    hp = RingSHT.healpix(level, lmax, ellipsoid="WGS84", nest=True)
    a_t = torch.as_tensor(a)
    a_src = grid.map2alm(grid.alm2map(a_t)).numpy()
    a_dst = hp.map2alm(hp.alm2map(a_t), n_iter=5).numpy()
    sp = compare(a_src, a_dst)
    np.testing.assert_allclose(sp.transfer[1:], 1.0, atol=1e-6)
    assert sp.res[1:].sum() / sp.src[1:].sum() < 1e-10
