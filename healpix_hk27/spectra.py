"""Angular power spectra of a source field and of its HEALPix version.

Both fields are expanded on the same spherical harmonic basis (orthonormal
harmonics, complex coefficients ``a_lm`` for ``m >= 0`` in m-major order, the
layout of :mod:`healpix_analyse`). From the two sets of coefficients:

``src``
    auto-spectrum of the source, ``C_l = sum_m |a_lm|^2 / (2l + 1)``
``dst``
    auto-spectrum of the HEALPix map
``cross``
    cross-spectrum, ``sum_m Re(a_lm b_lm*) / (2l + 1)``
``res``
    spectrum of the difference ``a - b`` (source minus HEALPix), equal to
    ``src + dst - 2 cross``

The two grids never need to be the same: the difference is taken between
coefficients, not between maps.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

#: multipole bands used by :func:`summary` (inclusive), for lmax 639
DEFAULT_BANDS: tuple[tuple[int, int], ...] = (
    (1, 50),
    (51, 200),
    (201, 400),
    (401, 500),
    (501, 639),
)


def ell_of(lmax: int) -> np.ndarray:
    """Multipole ``l`` of each coefficient of an m-major set up to ``lmax``."""
    return np.concatenate([np.arange(m, lmax + 1) for m in range(lmax + 1)])


def lmax_of(n_coefficients: int) -> int:
    """``lmax`` of an m-major triangular set of ``n_coefficients``."""
    lmax = int(round((np.sqrt(8 * n_coefficients + 1) - 3) / 2))
    if (lmax + 1) * (lmax + 2) // 2 != n_coefficients:
        raise ValueError(f"{n_coefficients} coefficients are not a triangular set")
    return lmax


def cross_cl(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    """Cross-spectrum of two sets of coefficients, ``C_l`` for ``l = 0..lmax``.

    The ``m > 0`` terms count twice: they stand for ``m`` and ``-m`` of a real
    field.
    """
    a, b = np.asarray(a), np.asarray(b)
    if a.shape != b.shape:
        raise ValueError(f"shapes differ: {a.shape} and {b.shape}")
    lmax = lmax_of(a.shape[-1])
    ell = ell_of(lmax)
    m = np.concatenate([np.full(lmax - mm + 1, mm) for mm in range(lmax + 1)])
    weight = np.where(m == 0, 1.0, 2.0)
    prod = (a * np.conj(b)).real * weight
    return np.bincount(ell, weights=prod, minlength=lmax + 1) / (2 * np.arange(lmax + 1) + 1)


@dataclass
class Spectra:
    """The four spectra of a source / HEALPix pair, ``l = 0..lmax``."""

    src: np.ndarray
    dst: np.ndarray
    cross: np.ndarray
    res: np.ndarray
    meta: dict = field(default_factory=dict)

    @property
    def lmax(self) -> int:
        return self.src.size - 1

    @property
    def transfer(self) -> np.ndarray:
        """``cross / src``: 1 where the HEALPix map keeps the source."""
        with np.errstate(invalid="ignore", divide="ignore"):
            return self.cross / self.src

    @property
    def coherence(self) -> np.ndarray:
        """``cross / sqrt(src dst)``: 1 where the two differ only by a scale."""
        with np.errstate(invalid="ignore", divide="ignore"):
            return self.cross / np.sqrt(self.src * self.dst)

    @property
    def residual_ratio(self) -> np.ndarray:
        """``res / src``: the share of the source power that is lost or added."""
        with np.errstate(invalid="ignore", divide="ignore"):
            return self.res / self.src

    def as_dict(self) -> dict[str, np.ndarray]:
        return {"src": self.src, "dst": self.dst, "cross": self.cross, "res": self.res}


def area_mean_rel_diff(
    src_values: np.ndarray,
    src_weights: np.ndarray | None,
    src_mean: float | None,
    cells: np.ndarray,
) -> tuple[float, float, float | None]:
    """Global means of a source field and of its HEALPix map, and their relative difference.

    The source mean is ``src_mean`` if given (e.g. from a spectral field), else
    the mean of ``src_values`` weighted by ``src_weights`` (the cell areas of
    the source grid). The HEALPix mean is the plain mean of the cells, which
    have equal areas. NaN are left out on both sides.

    Use this, not ``monopole_rel_diff``, to check that a mean is kept: the
    ``l = 0`` coefficient of a ring analysis at WGS84 latitudes is not the
    equal-weight mean of the cells, and differs from it by up to about 0.7 %
    for fields concentrated at high or low latitudes.
    """
    if src_mean is None:
        y = np.asarray(src_values, float)
        w = np.asarray(src_weights, float)
        ok = np.isfinite(y)
        src_mean = float((y[ok] * w[ok]).sum() / w[ok].sum())
    dst_mean = float(np.nanmean(np.asarray(cells, float)))
    rel = (dst_mean / src_mean - 1.0) if src_mean != 0 else None
    return float(src_mean), dst_mean, rel


def compare(a_src: np.ndarray, a_dst: np.ndarray, **meta) -> Spectra:
    """The four spectra of the coefficients of a source and of its HEALPix map."""
    a_src, a_dst = np.asarray(a_src), np.asarray(a_dst)
    diff = a_src - a_dst
    return Spectra(
        src=cross_cl(a_src, a_src),
        dst=cross_cl(a_dst, a_dst),
        cross=cross_cl(a_src, a_dst),
        res=cross_cl(diff, diff),
        meta=dict(meta),
    )


def summary(sp: Spectra, bands=DEFAULT_BANDS) -> dict:
    """Figures of merit of a comparison, by band of multipoles.

    ``res_over_src_total``
        residual power over source power, ``l >= 1``, each ``l`` weighted by
        its ``2l + 1`` modes: the relative variance of the difference map
        (without its mean)
    ``monopole_rel_diff``
        relative difference of the ``l = 0`` coefficients. It is not the
        change of the global mean on WGS84 HEALPix cells: see
        :func:`area_mean_rel_diff`
    per band: ``transfer`` and ``res_over_src`` (power-weighted), and the
    smallest ``coherence``
    """
    ell = np.arange(sp.lmax + 1)
    w = 2 * ell + 1
    src0 = np.sqrt(max(sp.src[0], 0.0))
    out = {
        "res_over_src_total": float((sp.res * w)[1:].sum() / (sp.src * w)[1:].sum()),
        "monopole_rel_diff": (
            float((np.sqrt(max(sp.dst[0], 0.0)) - src0) / src0) if src0 > 0 else None
        ),
        "bands": [],
    }
    coh = sp.coherence
    for lo, hi in bands:
        hi = min(hi, sp.lmax)
        if lo > hi:
            continue
        sl = slice(lo, hi + 1)
        src = sp.src[sl]
        ok = src > 0
        out["bands"].append(
            {
                "l": [lo, hi],
                "transfer": float(np.sum(sp.cross[sl] * w[sl]) / np.sum(src * w[sl])),
                "coherence_min": float(np.nanmin(coh[sl][ok])) if ok.any() else None,
                "res_over_src": float(np.sum(sp.res[sl] * w[sl]) / np.sum(src * w[sl])),
            }
        )
    return out
