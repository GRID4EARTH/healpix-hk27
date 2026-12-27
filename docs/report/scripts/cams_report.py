"""Figures and tables of the CAMS HK27 week (docs/report/cams).

    python cams_report.py RUN_DIR REPORT_DIR

RUN_DIR holds one folder per day (YYYY-MM-DD), the output of
``healpix_hk27.validate --product cams``, and week0.json, week1.json, ...,
the output of ``cams_week.py``.
"""

import json
import shutil
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

RUN, REP = Path(sys.argv[1]), Path(sys.argv[2])
for sub in ("figures", "results", "data"):
    (REP / sub).mkdir(parents=True, exist_ok=True)
CRED = "Contains modified Copernicus Atmosphere Monitoring Service information (2024)."
FIELDS = ("tas_00h", "wind_10m_B_00h", "hus_850hPa_00h", "aod550_00h", "duaod550_00h", "prw_00h")
METHODS = {
    "sht": "#1f4e8c",
    "sht_spin1": "#4a8fd4",
    "psf": "#c2571a",
    "psf_conservative": "#8a6d00",
}

DAYS = sorted(p.name for p in RUN.glob("2024-??-??") if (p / "results.json").exists())
for key in FIELDS:
    shutil.copy(RUN / DAYS[0] / f"{key}.png", REP / "figures" / f"{key}.png")

# ── spectra ─────────────────────────────────────────────────────────────────
curves, rows = {m: ([], []) for m in METHODS}, {}
n_checks = n_errors = 0
for day in DAYS:
    results = json.loads((RUN / day / "results.json").read_text())
    lines = ",\n".join(f"{json.dumps(k)}: {json.dumps(v)}" for k, v in results.items())
    (REP / "results" / f"{day}.json").write_text("{\n" + lines + "\n}\n", newline="\n")
    for key, v in results.items():
        n_checks += 1
        if "error" in v:
            n_errors += 1
            continue
        z = np.load(RUN / day / f"{key}.npz")
        curves[v["method"]][0].append(z["cross"][1:] / z["src"][1:])
        curves[v["method"]][1].append(z["cross"][1:] / np.sqrt(z["src"][1:] * z["dst"][1:]))
        name = "wind_10m (E, B)" if key.startswith("wind_10m") else v["variable"]
        rows.setdefault(name, []).append(v)

fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
for m, (t, coh) in curves.items():
    if t:
        ell = np.arange(1, len(t[0]) + 1)
        ax[0].semilogx(ell, np.median(t, 0), color=METHODS[m], label=f"{m} ({len(t)} spectra)")
        ax[1].semilogx(ell, np.median(coh, 0), color=METHODS[m], label=m)
ax[0].set_ylabel("transfer")
ax[1].set_ylabel("coherence")
ax[0].legend(frameon=False, fontsize=8)
for a in ax:
    a.set_xlabel("ℓ")
    a.grid(True, color="#e5e5e5", lw=0.6)
    a.spines[["top", "right"]].set_visible(False)
fig.suptitle(f"CAMS EAC4 HK27, {DAYS[0]} to {DAYS[-1]}: median over the fields", fontsize=10)
fig.text(0.99, 0.005, CRED, ha="right", va="bottom", fontsize=6, color="#6b6b6b")
fig.tight_layout()
fig.savefig(REP / "figures" / "transfer_by_method.png", dpi=110)

# ── means, daily fields ─────────────────────────────────────────────────────
week = {}
for p in sorted(RUN.glob("week*.json")):
    week.update(json.loads(p.read_text()))
(REP / "data" / "week.json").write_text(json.dumps(week, indent=1) + "\n", newline="\n")

table = [
    "| Variable | Method | Residual / source (worst) | Transfer l 1–50 | l 101–150 | l 201–255 | Min. coherence l ≤ 100 | Global mean, worst change / std | Daily − mean of 8, worst rms / std |",
    "| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |",
]
order = list(METHODS)
for name, vs in sorted(rows.items(), key=lambda kv: (order.index(kv[1][0]["method"]), kv[0])):
    b = [v["bands"] for v in vs]
    parts = ["uas", "vas"] if name.startswith("wind_10m") else [name]
    lev = [x for p in parts for x in week[p]["levels"].values()]
    table.append(
        f"| `{name}` | {vs[0]['method']} | {max(v['res_over_src_total'] for v in vs):.1e} | "
        f"{np.median([x[0]['transfer'] for x in b]):.3f} | {np.median([x[2]['transfer'] for x in b]):.3f} | "
        f"{np.median([x[4]['transfer'] for x in b]):.3f} | "
        f"{min(min(x[0]['coherence_min'], x[1]['coherence_min']) for x in b):.4f} | "
        f"{max(x['mean'] for x in lev):.1e} | {max(x['daily_rms'] for x in lev):.1e} |"
    )
(REP / "variables.md").write_text(
    "# CAMS HK27, every variable: summary\n\n"
    "CAMS EAC4 on HEALPix level 7 against its source, 2024-09-01 to 07; see [the report](README.md).\n\n"
    "- **Residual, transfer, coherence:** 00 and 12 UTC, levels 850, 500, 200 and 50 hPa.\n"
    "- **Global mean, daily fields:** the 8 times of each day, the 22 levels of EAC4; the worst value.\n\n"
    + "\n".join(table) + "\n",
    encoding="utf-8", newline="\n",
)  # fmt: skip
print("checks", n_checks, "errors", n_errors, "variables", len(rows))
print("not converged", [k for k, v in week.items() if "False" in v["converged"]])
print("empty cells", sum(v["empty_cells"] for v in week.values()))
