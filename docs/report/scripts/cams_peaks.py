"""Peaks of the CAMS HK27 week: the largest value on HEALPix against the source.

    python cams_peaks.py GRIB_ROOT OUT.json

For the 10 aerosol optical depths and ozone at 900 hPa, at the 56 times: the
ratio of the global maxima, the cells above the maximum of the source, and the
part of the global mean that these cells hold above it.
"""

import json
import sys
from concurrent.futures import ThreadPoolExecutor

import numpy as np

from healpix_hk27.cams import CAMSChecker, cams_tiles

HOURS = tuple(range(0, 24, 3))
root, path = sys.argv[1:]
tiles = cams_tiles(threads=32)
days = [
    CAMSChecker(tiles, date=f"2024-09-{d:02d}", hours=HOURS, grib_dir=f"{root}/202409{d:02d}")
    for d in range(1, 8)
]
src = days[0].source
todo = [(n, None) for n in sorted(src.names) if "aod" in n]
todo.append(("o3", src.pressure_levels.index(900)))
out = {}
for name, i in todo:
    k = days[0].store_level(i)

    def one(t, name=name, k=k):
        a = tiles.array("PT3H", name, t)
        return a[:] if k is None else a[:, k]

    with ThreadPoolExecutor(32) as ex:
        x = np.concatenate(list(ex.map(one, range(768))), axis=-1).astype(float)
    ratio, above, excess = [], [], []
    for j, ck in enumerate(days):
        for h, hour in enumerate(HOURS):
            y = np.asarray(ck.source._source_values(name, ck._valid(hour), i), float)
            z = x[8 * j + h]
            ratio.append((float(z.max() / y.max()), float(y.max()), float(z.max())))
            above.append(int((z > y.max()).sum()))
            excess.append(float(np.clip(z - y.max(), 0, None).sum() / z.sum()))
    worst = max(ratio)
    out[name if i is None else f"{name}_900hPa"] = {
        "ratio_worst": worst[0],
        "source_max_there": worst[1],
        "healpix_max_there": worst[2],
        "ratio_median": float(np.median([r[0] for r in ratio])),
        "cells_above_source_max": max(above),
        "share_of_the_mean": max(excess),
    }
    print(name, "done", flush=True)
with open(path, "w") as f:
    json.dump(out, f, indent=1)
print("PEAKSDONE", flush=True)
