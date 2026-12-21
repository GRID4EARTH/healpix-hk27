"""Damping (lam) and conservative tests of the ERA5 HK27 PSF fit (report, sections 7.1 and 7.4).

Re-runs the PSF of the conversion on critical fields at 00 UTC with
lam = 0, 1e-3 and 1e-2, and compares each result with the ERA5 source
(spectra, l = 0, fit residual at the source points, CG iterations). With
``--conservative`` every fit keeps the integral, as ``psf_conservative``.

    python damping.py GRIB_DIR OUT.json [--conservative]
"""

import json
import sys
import time
import warnings

import numpy as np
import scipy.sparse as sps
import torch

from healpix_hk27.era5 import N_ITER_HEALPIX, ERA5Checker, zero_fill
from healpix_hk27.spectra import compare, summary
from healpix_hk27.store import TileSet

warnings.filterwarnings("ignore")
GRIB, OUT = sys.argv[1], sys.argv[2]
CONSERVATIVE = "--conservative" in sys.argv
CASES = [
    ("cl", 50), ("cli", 50), ("qr", 500), ("clw", 850), ("hydro_weq_snow_box", None),
    ("pr", None), ("sic", None), ("to_surface", None), ("hus", 850),
]  # fmt: skip
LAMS = (0.0, 1e-3, 1e-2)

t0 = time.time()
ck = ERA5Checker(TileSet(), date="2024-09-03", hours=(0, 12), grib_dir=GRIB)
src = ck.source
res = {}
for name, p in CASES:
    var = ck.variable(name)
    li = None if p is None else src.pressure_levels.index(p)
    y = src._source_values(name, ck._valid(0), li).astype(float)
    a_src, _ = ck.source_alm(name, 0, li)
    src._psf(y[None].astype(np.float32), {"clip": None, "method": "psf"})  # builds the plan
    op = src._plans["psf"]
    if not hasattr(op, "_kernel"):  # source points x cells, as scipy CSR
        M = op.MT
        op._kernel = sps.csr_matrix(
            (M.values().double().numpy(), M.col_indices().numpy(), M.crow_indices().numpy()),
            shape=tuple(M.shape),
        ).T.tocsr()
    G = op._kernel
    ok = np.isfinite(y)
    sd = np.nanstd(y)
    key = name + ("" if p is None else f"_{p}hPa")
    res[key] = {"method": var["method"], "clip": var["clip"]}
    for lam in LAMS:
        conservative = CONSERVATIVE or var["method"] == "psf_conservative"
        r = op.resample(
            y[None], lam=lam, clip=var["clip"], conservative=conservative, return_info=True
        )
        x = np.full(12 * 4**8, np.nan)
        x[np.asarray(r.cell_ids).astype(int)] = np.asarray(r.cell_data[0], float)
        xf, _ = zero_fill(x)
        a_dst = ck.healpix.map2alm(torch.as_tensor(xf), n_iter=N_ITER_HEALPIX).numpy()
        s = summary(compare(a_src, a_dst))
        # fit check: the kernel applied to the valid cells, renormalised, at the source points
        v = np.isfinite(x).astype(float)
        wsum, wall = G @ v, G @ np.ones_like(v)
        yhat = (G @ xf) / np.maximum(wsum, 1e-12) * wall
        e = np.abs(yhat - np.nan_to_num(y))[ok & (wsum > 0.5 * wall)] / sd
        d = {
            "mean_l0_rel": float(a_dst[0].real / a_src[0].real - 1),
            "bands": [(b["l"], b["transfer"], b["coherence_min"]) for b in s["bands"]],
            "fit_p50": float(np.percentile(e, 50)),
            "fit_p99": float(np.percentile(e, 99)),
            "cg_iterations": int(np.max(np.asarray(r.cg_niters))),
        }
        if name == "sic":
            st = np.asarray(ck.tiles.field("sic", 0, None), float)
            inside = np.isfinite(x) & np.isfinite(st) & (st > 0.15) & (st < 0.85)
            d["pinned_in_ice"] = int(np.sum(inside & ((x <= 0) | (x >= 1))))
            d["max_diff_store"] = float(np.nanmax(np.abs(x - st)))
        res[key][str(lam)] = d
        print(key, lam, json.dumps(d), f"{time.time() - t0:.0f}s", flush=True)
json.dump(res, open(OUT, "w"), indent=1)
