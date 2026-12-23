"""Coast checks of the masked ERA5 HK27 PSF fields (to_surface, sic).

    python coast.py DATE GRIB_DIR OUT.json

Statistics by distance to the coast, at 00 UTC. GRIB_DIR holds the files of the
conversion (24 hours).
"""

import json
import sys
import time

import healpix_geo
import numpy as np
import scipy.sparse as sps
from scipy.spatial import cKDTree

from healpix_hk27.era5 import ERA5Checker
from healpix_hk27.store import TileSet

DATE, GRIB, OUT = sys.argv[1:4]
R_KM = 6371.0
BINS = [-200, -100, -50, -25, 0, 25, 50, 100, 200, 400, 1e9]
t0 = time.time()


def log(*a):
    print(f"[{time.time() - t0:6.0f} s]", *a, flush=True)


def xyz(lon, lat):
    lo, la = np.radians(lon), np.radians(lat)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)


def signed_distance(points, ocean_pts, land_pts, is_ocean):
    """km to the other class: > 0 in the ocean, < 0 on land."""
    d = np.empty(len(points))
    d[is_ocean] = cKDTree(land_pts).query(points[is_ocean], workers=-1)[0]
    d[~is_ocean] = -cKDTree(ocean_pts).query(points[~is_ocean], workers=-1)[0]
    return d * R_KM  # chord ~ angle at these distances


def by_bin(d, values, fn):
    """``fn`` of the values in each bin of distance, None where there are none."""
    out = []
    for lo, hi in zip(BINS[:-1], BINS[1:], strict=True):
        m = (d >= lo) & (d < hi) & np.isfinite(values)
        out.append(fn(values[m]) if m.any() else None)
    return out


def percentiles(a):
    return [float(v) for v in np.percentile(np.abs(a), (50, 90, 99))]


def mean(a):
    return float(np.mean(a))


ck = ERA5Checker(TileSet(), date=DATE, hours=(0,), grib_dir=GRIB, grib_hours=range(24))
src = ck.source
lon_s, lat_s = (np.asarray(a, float) for a in src.lonlat())
p_src = xyz(lon_s, lat_s)
level = 8
cells = np.arange(12 * 4**level, dtype=np.uint64)
lon_c, lat_c = healpix_geo.nested.healpix_to_lonlat(cells, level, ellipsoid="WGS84")
lon_c, lat_c = np.asarray(lon_c, float), np.asarray(lat_c, float)
p_cell = xyz(lon_c, lat_c)
tree_src = cKDTree(p_src)
nearest_src = tree_src.query(p_cell, workers=-1)[1]
log("geometry", len(lon_s), "source points", len(cells), "cells")

edges = [[a, b if b < 1e8 else None] for a, b in zip(BINS[:-1], BINS[1:], strict=True)]
results = {"date": DATE, "bins_km": edges}
for name in ("to_surface", "sic"):
    var = src.table[name]
    y = np.asarray(src._source_values(name, ck._valid(0), None), float)
    ocean = np.isfinite(y)
    d_src = signed_distance(p_src, p_src[ocean], p_src[~ocean], ocean)
    cell_ocean = ocean[nearest_src]
    d_cell = signed_distance(p_cell, p_src[ocean], p_src[~ocean], cell_ocean)
    log(name, "source ocean fraction", ocean.mean())

    x_store = np.asarray(ck.cells(name, 0, None), float)
    x_new, diag = src._psf(y[None].astype(np.float32), var)
    x_new = x_new[0].astype(float)
    same_mask = bool(np.array_equal(np.isfinite(x_new), np.isfinite(x_store)))
    both = np.isfinite(x_new) & np.isfinite(x_store)
    repro = float(np.max(np.abs(x_new[both] - x_store[both]))) if both.any() else None
    log(name, "reconverted: same mask", same_mask, "max |diff|", repro)

    op = src._plans["psf"]
    M = op.MT  # cells x source points
    kernel = sps.csr_matrix(
        (M.values().double().numpy(), M.col_indices().numpy(), M.crow_indices().numpy()),
        shape=tuple(M.shape),
    ).T.tocsr()
    v = np.isfinite(x_store).astype(float)
    weight, full = kernel @ v, kernel @ np.ones_like(v)
    y_hat = (kernel @ np.nan_to_num(x_store)) / np.maximum(weight, 1e-12) * full
    sd = float(np.nanstd(y))
    fit = np.where(weight > 0.5 * full, y_hat - y, np.nan)

    near = x_store - y[nearest_src]
    lo_loc = np.full(len(cells), np.nan)
    hi_loc = np.full(len(cells), np.nan)
    nb = tree_src.query_ball_point(p_cell, r=50.0 / R_KM, workers=-1)
    for i, js in enumerate(nb):
        yy = y[js]
        yy = yy[np.isfinite(yy)]
        if yy.size:
            lo_loc[i], hi_loc[i] = yy.min(), yy.max()
    tol = 1e-6 * sd
    over = (
        np.isfinite(x_store)
        & np.isfinite(lo_loc)
        & ((x_store < lo_loc - tol) | (x_store > hi_loc + tol))
    )
    excess = np.where(
        x_store > hi_loc, x_store - hi_loc, np.where(x_store < lo_loc, lo_loc - x_store, 0.0)
    )

    results[name] = {
        "method": var["method"],
        "source_std": sd,
        "source_ocean_fraction": mean(ocean),
        "healpix_valid_fraction": mean(np.isfinite(x_store)),
        "reconverted_same_mask": same_mask,
        "reconverted_max_abs_diff": repro,
        "valued_land_cells": by_bin(
            d_cell, np.where(cell_ocean, np.nan, np.isfinite(x_store)), mean
        ),
        "valid_ocean_cells": by_bin(
            d_cell, np.where(cell_ocean, np.isfinite(x_store), np.nan), mean
        ),
        "fit_residual_pct_over_std": by_bin(d_src, fit / sd, percentiles),
        "cell_minus_nearest_pct_over_std": by_bin(d_cell, near / sd, percentiles),
        "overshoot_fraction": by_bin(d_cell, over.astype(float), mean),
        "overshoot_p99_over_std": by_bin(
            d_cell[over], excess[over] / sd, lambda a: float(np.percentile(a, 99))
        ),
    }
    log(name, json.dumps(results[name]))
with open(OUT, "w") as f:
    json.dump(results, f, indent=1)
log("COASTDONE")
