"""Checks of the CAMS HK27 week that the spectra do not make.

    python cams_week.py GRIB_ROOT PART N_PARTS OUT.json

For each variable, over the 768 tiles, 7 days, 8 times and every level:

- ``means``: the global mean of HEALPix against that of the CAMS source, over
  the standard deviation of the source;
- ``daily``: each daily mean against the mean of the 8 maps of its day;
- ``converged``: the attribute ``resampling:converged`` of the tiles.

GRIB_ROOT holds one folder per day (YYYYMMDD) with the files of the conversion.
"""

import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from healpix_hk27.cams import CAMSChecker, cams_tiles

DAYS = [f"2024-09-{d:02d}" for d in range(1, 8)]
HOURS = tuple(range(0, 24, 3))
t0 = time.time()
root, part, n_parts, path = sys.argv[1:]
tiles = cams_tiles(threads=16)
checkers = [
    CAMSChecker(tiles, date=d, hours=HOURS, grib_dir=f"{root}/{d.replace('-', '')}") for d in DAYS
]
src = checkers[0].source
area = np.asarray(src._gauss_area())
area = area / area.sum()


def read(tau, name):
    """``(time, level, cell)`` of the whole sphere, and the convergence flags."""

    def one(tile):
        a = tiles.array(tau, name, tile)
        return a[:], a.attrs.get("resampling:converged")

    with ThreadPoolExecutor(16) as ex:
        got = list(ex.map(one, range(768)))
    x = np.concatenate([g[0] for g in got], axis=-1)
    return (x if x.ndim == 3 else x[:, None]), {g[1] for g in got}


out = {}
for name in sorted(src.names)[int(part) :: int(n_parts)]:
    x, flags = read("PT3H", name)
    d, flags_d = read("P1D", name)
    pressure = src.table[name]["levels"] == "pressure"
    plan = [(i, checkers[0].store_level(i)) for i in range(22)] if pressure else [(None, 0)]
    rows, empty = {}, 0
    for i, k in plan:
        worst = dict(mean=0.0, overshoot=0.0)
        for j, ck in enumerate(checkers):
            for h, hour in enumerate(HOURS):
                y = np.asarray(ck.source._source_values(name, ck._valid(hour), i), float)
                z = x[8 * j + h, k].astype(float)
                m = float((y * area).sum())
                sd = float(np.sqrt(((y - m) ** 2 * area).sum()))
                empty += int(np.isnan(z).sum())
                worst["mean"] = max(worst["mean"], abs(float(z.mean()) - m) / sd)
                over = max(float(z.max()) - y.max(), y.min() - float(z.min()), 0.0) / sd
                worst["overshoot"] = max(worst["overshoot"], over)
        m8 = x[:, k].astype(float).reshape(7, 8, -1).mean(1)
        e = d[:, k].astype(float) - m8
        sd = float(m8.std())
        worst["daily_rms"] = float(np.sqrt((e**2).mean())) / sd
        worst["daily_max"] = float(np.abs(e).max()) / sd
        worst["daily_cells_over_10pct"] = int((np.abs(e) > 0.1 * sd).sum())
        rows["surface" if i is None else f"{src.pressure_levels[i]:g}hPa"] = worst
    out[name] = {
        "method": src.table[name]["method"],
        "converged": sorted(str(f) for f in flags | flags_d),
        "empty_cells": empty,
        "levels": rows,
    }
    print(name, f"{time.time() - t0:.0f} s", flush=True)
    with open(path, "w") as f:
        json.dump(out, f, indent=1)
print("WEEKDONE", flush=True)
