"""Checks of the ERA5 HK27 week that the spectra do not make (report, sections 7 and 8).

    python week.py means DATE GRIB_DIR OUT.json
    python week.py daily PART N_PARTS OUT.json
    python week.py flagged DATE GRIB_DIR DIAGNOSTICS.json PART N_PARTS OUT.json

``means``: global means of the hydrometeors, store against ERA5, at the 25
pressure levels, 00 and 12 UTC. ``daily``: each daily mean against the mean of
the 24 hourly maps of its day, on 12 tiles; the hourly means (rain, fluxes) have
the stamps 01 to 24, so the last day is left out for them. ``flagged``: the
hourly fits of the day that the run flagged as not converged (its diagnostics, ``{date: {"PT1H/var[level]": {}}}``), solved again in double precision with up to 40 passes
of the bounds, at 00 and 12 UTC. GRIB_DIR holds the files of the conversion.
"""

import json
import sys
import time
import warnings

import numpy as np

from healpix_hk27.era5 import ERA5Checker
from healpix_hk27.store import TileSet

HYDRO = ("cl", "cli", "clw", "qr", "qs")
HOURS = (0, 12)
TILES = range(10, 768, 64)
t0 = time.time()


def checker(date, grib):
    return ERA5Checker(TileSet(), date=date, hours=HOURS, grib_dir=grib, grib_hours=range(24))


def means(date, grib):
    ck, out = checker(date, grib), {}
    area = np.asarray(ck.source._gauss_area())
    for name in HYDRO:
        for i, p in enumerate(ck.source.pressure_levels):
            for hour in HOURS:
                y = np.asarray(ck.source._source_values(name, ck._valid(hour), i), float)
                x = ck.cells(name, hour, i)
                out[f"{name}_{p:g}hPa_{hour:02d}h"] = {
                    "source": float((y * area).sum() / area.sum()),
                    "healpix": float(x.mean()),
                    "source_max": float(y.max()),
                    "healpix_max": float(x.max()),
                }
        print(name, f"{time.time() - t0:.0f} s", flush=True)
    return out


def daily(part, n_parts):
    tiles, out = TileSet(), {}
    names = sorted(set(tiles.variables("PT1H")) & set(tiles.variables("P1D")))
    for name in names[int(part) :: int(n_parts)]:
        # a mean over the hour that ends at the stamp: the day has the stamps 01 to 24
        shift = int(tiles.variables("PT1H")[name]["cell_methods"] != "time: point")
        s2 = d2 = n = 0.0
        worst = 0.0
        for tile in TILES:
            h = np.asarray(tiles.array("PT1H", name, tile)[:], float)
            d = np.asarray(tiles.array("P1D", name, tile)[:], float)
            d = d[: d.shape[0] - shift]
            h = h[shift : shift + 24 * d.shape[0]]
            m = h.reshape(d.shape[0], 24, *h.shape[1:]).mean(1)
            assert np.array_equal(np.isfinite(m), np.isfinite(d)), (name, tile)
            e = np.nan_to_num(d - m)
            d2, s2, n = d2 + (e**2).sum(), s2 + (np.nan_to_num(m) ** 2).sum(), n + e.size
            worst = max(worst, float(np.abs(e).max()))
        out[name] = {
            "method": tiles.variables("PT1H")[name]["resampling:method"],
            "hours": "01-24" if shift else "00-23",
            "days": d.shape[0],
            "rms_diff_over_rms": float(np.sqrt(d2 / s2)) if s2 else None,
            "max_abs_diff": worst,
        }
        print(name, out[name], f"{time.time() - t0:.0f} s", flush=True)
    return out


def flagged(date, grib, diagnostics, part, n_parts):
    import torch
    from healpix_convert.converters.era5_hk27 import PSF_CONSERVATIVE, PSF_LAM, PSF_THRESHOLD
    from healpix_resample import PSFResampler

    torch.set_num_threads(2)
    ck, out = checker(date, grib), {}
    with open(diagnostics) as f:
        diag = json.load(f)[date]
    todo = []
    for key, d in sorted(diag.items()):
        tau, _, field = key.partition("/")
        if tau == "PT1H" and d.get("converged") is False:
            name, _, i = field.rstrip("]").partition("[")
            todo.append((name, int(i) if i else None))
    lon, lat = ck.source.lonlat()
    op = PSFResampler(
        lon_deg=lon, lat_deg=lat, level=8, threshold=PSF_THRESHOLD, ellipsoid="WGS84",
        area=ck.source._gauss_area(), verbose=False, dtype=torch.float64,
    )  # fmt: skip
    for name, i in todo[int(part) :: int(n_parts)]:
        var = ck.variable(name)
        y = np.stack([ck.source._source_values(name, ck._valid(h), i) for h in HOURS]).astype(float)
        if not y.any():
            continue
        with warnings.catch_warnings(record=True) as w:
            warnings.simplefilter("always")
            r = op.resample(
                y, lam=PSF_LAM, clip=var["clip"], conservative=PSF_CONSERVATIVE[var["method"]],
                max_outer=40, return_info=True,
            )  # fmt: skip
        x = np.full((len(HOURS), ck.tiles.n_cells), np.nan)
        x[:, np.asarray(r.cell_ids).astype(int)] = np.asarray(r.cell_data)
        ref = np.stack([ck.cells(name, h, i) for h in HOURS])
        d = np.abs(x - ref)
        key = name if i is None else f"{name}_{ck.source.pressure_levels[i]:g}hPa"
        out[key] = {
            "converged_float64": not any("Convergence" in q.category.__name__ for q in w),
            "rms_diff": float(np.sqrt(np.nanmean(d**2))),
            "max_abs_diff": float(np.nanmax(d)),
            "max_field": float(np.nanmax(ref)),
        }
        print(key, out[key], f"{time.time() - t0:.0f} s", flush=True)
    return out


mode, *args, path = sys.argv[1:]
result = {"means": means, "daily": daily, "flagged": flagged}[mode](*args)
with open(path, "w") as f:
    json.dump(result, f, indent=1)
print("WEEKDONE", mode, flush=True)
