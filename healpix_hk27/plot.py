"""Figure of a comparison: the three spectra, then transfer and coherence."""

from __future__ import annotations

import numpy as np

from healpix_hk27.spectra import Spectra

COLORS = {"src": "#1f4e8c", "cross": "#c2571a", "res": "#6b6b6b"}


def plot_spectra(sp: Spectra, title: str = "", fig=None):
    """Two panels sharing the multipole axis.

    Top: source spectrum, cross-spectrum (where positive) and residual
    spectrum, log-log. Bottom: transfer ``cross / src``, coherence and
    ``res / src``.
    """
    import matplotlib.pyplot as plt

    if fig is None:
        fig = plt.figure(figsize=(7.5, 7))
    ax, bx = fig.subplots(2, 1, sharex=True, height_ratios=(3, 2))
    ell = np.arange(1, sp.lmax + 1)
    ax.loglog(ell, sp.src[1:], color=COLORS["src"], lw=1.6, label="source")
    cross = np.where(sp.cross[1:] > 0, sp.cross[1:], np.nan)
    ax.loglog(ell, cross, color=COLORS["cross"], lw=1.2, ls="--", label="cross source × HEALPix")
    ax.loglog(ell, sp.res[1:], color=COLORS["res"], lw=1.2, label="residual (source − HEALPix)")
    ax.set_ylabel(r"$C_\ell$")
    if title:
        ax.set_title(title, fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    ax.grid(True, which="major", color="#e5e5e5", lw=0.6)

    bx.semilogx(ell, sp.transfer[1:], color=COLORS["cross"], lw=1.2, label="transfer")
    bx.semilogx(ell, sp.coherence[1:], color=COLORS["src"], lw=1.2, label="coherence")
    bx.semilogx(ell, sp.residual_ratio[1:], color=COLORS["res"], lw=1.0, label="residual / source")
    bx.axhline(1, color="#999999", lw=0.6)
    bx.set_ylim(-0.05, 1.25)
    bx.set_xlabel(r"$\ell$")
    bx.legend(fontsize=8, frameon=False, loc="lower left")
    bx.grid(True, which="major", color="#e5e5e5", lw=0.6)
    fig.tight_layout()
    return fig
