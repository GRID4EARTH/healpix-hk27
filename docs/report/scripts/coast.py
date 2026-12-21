"""Coast checks of the masked ERA5 HK27 PSF fields (to_surface, sic) on the hub.

Writes /tmp/hk27qa/coast/{name}.json (statistics by distance to the coast) and
{name}_region_*.json (cell and source values of a few coastal regions).
"""

import json
import sys
import time
from pathlib import Path

import healpix_geo
import numpy as np
import torch
from scipy.spatial import cKDTree

from healpix_hk27.era5 import ERA5Checker
from healpix_hk27.store import TileSet

OUT = Path("/tmp/hk27qa/coast")
OUT.mkdir(exist_ok=True)
R_KM = 6371.0
BINS = [-200, -100, -50, -25, 0, 25, 50, 100, 200, 400, 1e9]
REGIONS = {  # lon_min, lon_max, lat_min, lat_max
    "aegean": (20.0, 30.0, 34.0, 41.5),
    "norway": (2.0, 16.0, 57.0, 66.0),
    "indonesia": (114.0, 128.0, -10.0, 0.0),
    "gulf_stream": (-82.0, -66.0, 28.0, 42.0),
}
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
    out = []
    for lo, hi in zip(BINS[:-1], BINS[1:], strict=True):
        m = (d >= lo) & (d < hi)
        out.append(
            {
                "km": [lo, hi if hi < 1e8 else None],
                "n": int(m.sum()),
                "value": fn(values[m]) if m.any() else None,
            }
        )
    return out


ck = ERA5Checker(TileSet(), date="2024-09-03", hours=(0, 12), grib_dir="/tmp/hk27qa/grib")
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

for name in sys.argv[1:] or ["to_surface", "sic"]:
    var = src.table[name]
    y = np.asarray(src._source_values(name, ck._valid(0), None), float)
    ocean = np.isfinite(y)
    d_src = signed_distance(p_src, p_src[ocean], p_src[~ocean], ocean)
    cell_ocean = ocean[nearest_src]
    d_cell = signed_distance(p_cell, p_src[ocean], p_src[~ocean], cell_ocean)
    log(name, "source ocean fraction", ocean.mean())

    x_store = np.asarray(ck.tiles.field(name, 0), float)
    x_new, diag = src._psf(y[None].astype(np.float32), var)
    x_new = x_new[0].astype(float)
    same_mask = bool(np.array_equal(np.isfinite(x_new), np.isfinite(x_store)))
    both = np.isfinite(x_new) & np.isfinite(x_store)
    repro = float(np.max(np.abs(x_new[both] - x_store[both]))) if both.any() else None
    log(name, "reconverted: same mask", same_mask, "max |diff|", repro)

    op = src._plans["psf"]
    MT = op.MT.coalesce().to(torch.float64)  # cells -> samples
    ids = np.asarray(op.cell_ids if hasattr(op, "cell_ids") else cells).astype(np.int64)
    xv = x_store[ids]
    valid_c = np.isfinite(xv)
    xc = torch.as_tensor(np.where(valid_c, xv, 0.0))
    vc = torch.as_tensor(valid_c.astype(float))
    one = torch.ones_like(vc)

    def apply(a):
        a = a[None] if a.ndim == 1 else a
        return (
            torch.sparse.mm(MT.t(), a.t()).t()[0]
            if MT.shape[0] == a.shape[1]
            else torch.sparse.mm(MT, a.t()).t()[0]
        ).numpy()

    y_hat = apply(xc) / np.maximum(apply(vc), 1e-300) * apply(one)
    sd = float(np.nanstd(y))
    fit = y_hat - y
    rms = lambda a: float(np.sqrt(np.nanmean(a**2)))  # noqa: E731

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

    res = {
        "name": name,
        "method": var["method"],
        "clip": var.get("clip"),
        "units": var.get("units"),
        "source_std": sd,
        "source_ocean_fraction": float(ocean.mean()),
        "healpix_valid_fraction": float(np.isfinite(x_store).mean()),
        "reconverted_same_mask": same_mask,
        "reconverted_max_abs_diff": repro,
        "fit_rms_over_std_open": rms(fit[d_src > 400]) / sd,
        "coverage_ocean_cells": by_bin(d_cell, np.isfinite(x_store), lambda a: float(a.mean())),
        "fit_residual_rms_over_std": by_bin(d_src, fit, lambda a: rms(a) / sd),
        "cell_minus_nearest_rms_over_std": by_bin(d_cell, near, lambda a: rms(a) / sd),
        "overshoot_fraction": by_bin(d_cell, over.astype(float), lambda a: float(np.mean(a))),
        "overshoot_p99_over_std": by_bin(
            d_cell[over], excess[over], lambda a: float(np.percentile(a, 99)) / sd
        ),
    }
    (OUT / f"{name}.json").write_text(json.dumps(res, indent=1))
    log(name, "fit rms/std open", res["fit_rms_over_std_open"])

    for reg, (a, b, c, e) in REGIONS.items():
        ms = (lon_s % 360 >= a % 360) & (lon_s % 360 <= b % 360) & (lat_s >= c) & (lat_s <= e)
        mc = (lon_c % 360 >= a % 360) & (lon_c % 360 <= b % 360) & (lat_c >= c) & (lat_c <= e)
        rnd = lambda v, k: [
            None if not np.isfinite(t) else round(float(t), k) for t in v
        ]  # noqa: E731
        (OUT / f"{name}_region_{reg}.json").write_text(
            json.dumps(
                {
                    "box": [a, b, c, e],
                    "src": {
                        "lon": rnd(lon_s[ms], 3),
                        "lat": rnd(lat_s[ms], 3),
                        "y": rnd(y[ms], 4),
                        "fit": rnd(fit[ms], 4),
                    },
                    "cell": {
                        "lon": rnd(lon_c[mc], 3),
                        "lat": rnd(lat_c[mc], 3),
                        "x": rnd(x_store[mc], 4),
                        "near": rnd(near[mc], 4),
                        "over": [int(t) for t in over[mc]],
                    },
                }
            )
        )
    log(name, "regions written")
log("COASTDONE")
