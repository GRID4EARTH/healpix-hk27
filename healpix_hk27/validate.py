"""Run the spectral check on every ERA5 or CAMS HK27 variable and write a report.

::

    python -m healpix_hk27.validate --grib-dir /tmp/grib --out report/ \\
        [--product era5|cams] [--date 2024-09-01] [--hours 0 12] [--variables tas,hus,...] [--download]

For each check it writes ``KEY.npz`` (the four spectra), ``KEY.png`` (the
figure) and one line in ``results.json``. A run that stops can be started
again: checks already in ``results.json`` are skipped.
"""

from __future__ import annotations

import argparse
import json
import time
from pathlib import Path

import numpy as np

from healpix_hk27.cams import CAMSChecker, cams_tiles
from healpix_hk27.era5 import ERA5Checker
from healpix_hk27.spectra import DEFAULT_BANDS, summary
from healpix_hk27.store import TileSet


def record(check, out: Path, results: dict, bands=DEFAULT_BANDS) -> dict:
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    from healpix_hk27.plot import plot_spectra

    s = summary(check.spectra, bands)
    s.update(
        variable=check.variable, method=check.method, hour=check.hour, level=check.level,
        masked_source=check.masked_source, masked_healpix=check.masked_healpix,
    )  # fmt: skip
    if check.mean_rel_diff is not None:
        s["mean_rel_diff"] = check.mean_rel_diff
    results[check.key] = s
    np.savez_compressed(out / f"{check.key}.npz", **check.spectra.as_dict())
    masked = max(check.masked_source, check.masked_healpix)
    title = (
        f"{check.key}  [{check.method}" + (f", masked {100 * masked:.0f}%" if masked else "") + "]"
    )
    fig = plot_spectra(check.spectra, title)
    fig.savefig(out / f"{check.key}.png", dpi=110)
    plt.close(fig)
    return s


def main(argv=None) -> None:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--product", choices=("era5", "cams"), default="era5")
    ap.add_argument("--grib-dir", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--date", default="2024-09-01")
    ap.add_argument("--hours", type=int, nargs="+", default=[0, 12])
    ap.add_argument(
        "--full-day-grib",
        action="store_true",
        help="the GRIB files hold the 24 hours, as those of the conversion",
    )
    ap.add_argument("--variables", default=None, help="comma-separated, default all")
    ap.add_argument("--download", action="store_true", help="fetch missing GRIB from CDS or ADS")
    args = ap.parse_args(argv)

    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    res_path = out / "results.json"
    results = json.loads(res_path.read_text()) if res_path.exists() else {}
    if args.product == "cams":
        checker = CAMSChecker(
            cams_tiles(), date=args.date, hours=args.hours, grib_dir=args.grib_dir
        )
    else:
        checker = ERA5Checker(
            TileSet(),
            date=args.date,
            hours=args.hours,
            grib_dir=args.grib_dir,
            grib_hours=range(24) if args.full_day_grib else None,
        )
    if args.download:
        checker.download()
    variables = None if args.variables is None else args.variables.split(",")
    t0 = time.time()
    for kind, name, hour, level in checker.plan(variables):
        label = level[0]
        stem = f"{name}{'_' + label if label else ''}_{hour:02d}h"
        keys = (
            [stem]
            if kind == "scalar"
            else [stem.replace(name, f"{name}_E", 1), stem.replace(name, f"{name}_B", 1)]
        )
        if all(k in results for k in keys):
            continue
        try:
            checks = (
                [checker.check_scalar(name, hour, level)]
                if kind == "scalar"
                else checker.check_vector(name, hour, level)
            )
        except Exception as err:  # report and go on
            for k in keys:
                results[k] = {"error": f"{type(err).__name__}: {err}"}
            res_path.write_text(json.dumps(results, indent=1))
            print(f"{stem:34s} ERROR {type(err).__name__}: {err}", flush=True)
            continue
        for check in checks:
            s = record(check, out, results, checker.bands)
            b = s["bands"]
            print(
                f"{check.key:34s} res/src={s['res_over_src_total']:.2e}  "
                f"T[1-50]={b[0]['transfer']:.4f}  "
                f"T[{b[3]['l'][0]}-{b[3]['l'][1]}]={b[3]['transfer']:.3f}  "
                f"({time.time() - t0:.0f} s)",
                flush=True,
            )
        res_path.write_text(json.dumps(results, indent=1))
    print("done", flush=True)


if __name__ == "__main__":
    main()
