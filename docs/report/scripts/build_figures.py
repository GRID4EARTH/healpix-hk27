"""Figures and the variable table of the ERA5 HK27 week (healpix-hk27 report).

    python build_figures.py RUN_DIR REPORT_DIR

RUN_DIR holds one folder per day (YYYY-MM-DD), the output of
``healpix_hk27.validate``, and coast_era5.json, the output of coast.py.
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
FIG = REP / "figures"
FIG.mkdir(parents=True, exist_ok=True)

BLUE, ORANGE, GREY, LIGHT, OCHRE, GREEN = (
    "#1f4e8c",
    "#c2571a",
    "#6b6b6b",
    "#4a8fd4",
    "#8a6d00",
    "#2e8b57",
)
plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.color": "#e5e5e5",
        "grid.linewidth": 0.6,
    }
)
CRED = "Contains modified Copernicus Climate Change Service information (2024)."


def save(fig, name, era5=False):
    if era5:
        fig.text(0.99, 0.005, CRED, ha="right", va="bottom", fontsize=6, color=GREY)
    fig.savefig(FIG / name, dpi=110)
    plt.close(fig)
    print("wrote", name)


# ── 1. ERA5 coasts ──────────────────────────────────────────────────────────
c = json.loads((RUN / "coast_era5.json").read_text())
labels = [f"{lo}–{hi}" if hi is not None else f"> {lo}" for lo, hi in c["bins_km"]]
x = np.arange(len(labels))
fig, ax = plt.subplots(2, 2, figsize=(10, 6.4))
a = ax[0, 0]
sst = c["to_surface"]
a.bar(
    x - 0.2,
    [np.nan if v is None else v for v in sst["valid_ocean_cells"]],
    0.4,
    color=BLUE,
    label="ocean cells with a value",
)
a.bar(
    x + 0.2,
    [np.nan if (v is None or i > 3) else v for i, v in enumerate(sst["valued_land_cells"])],
    0.4,
    color=ORANGE,
    label="land cells with a value",
)
a.set_title("a. Coverage (SST and sea ice share the mask)")
a.set_ylabel("fraction of the cells")
a.legend(frameon=False, fontsize=8)
a = ax[0, 1]
for name, col in (("to_surface", BLUE), ("sic", ORANGE)):
    r = c[name]
    p = np.array([[np.nan] * 3 if v is None else v for v in r["fit_residual_pct_over_std"]])
    p[p <= 0] = np.nan
    a.semilogy(x, p[:, 1], "o-", color=col, label=f"{name}: 90th percentile")
    a.semilogy(x, p[:, 2], "s--", color=col, ms=4, label=f"{name}: 99th percentile")
a.set_title("b. Fit check at the source points")
a.set_ylabel("|G x − y| / std of the source")
a.legend(frameon=False, fontsize=7)
a = ax[1, 0]
p = np.array([[np.nan] * 3 if v is None else v for v in sst["cell_minus_nearest_pct_over_std"]])
for i, (lab, col) in enumerate(
    (("median", LIGHT), ("90th percentile", BLUE), ("99th percentile", GREY))
):
    a.plot(x, p[:, i], "o-", color=col, label=lab)
a.set_title("c. SST: cell value − nearest source point")
a.set_ylabel("|x − y| / std of the source")
a.legend(frameon=False, fontsize=8)
a = ax[1, 1]
for name, col in (("to_surface", BLUE), ("sic", ORANGE)):
    a.plot(x, c[name]["overshoot_fraction"], "o-", color=col, label=name)
a.set_title("d. Cells outside the local source range (50 km)")
a.set_ylabel("fraction of the cells")
a.legend(frameon=False, fontsize=8)
for a in ax.ravel():
    a.set_xticks(x, labels, rotation=40, fontsize=7)
    a.axvline(3.5, color=GREY, lw=0.8, ls=":")
for a in ax[1]:
    a.set_xlabel("distance to the coast, km (< 0: land)")
fig.suptitle(f"ERA5 HK27, {c['date']} 00 UTC: masked PSF fields near the coast", fontsize=10)
fig.tight_layout()
save(fig, "coast_era5.png", era5=True)

# ── 2. figures of single fields, from the first day ─────────────────────────
DAYS = sorted(p.name for p in RUN.glob("2024-??-??") if (p / "results.json").exists())
FIELDS = (
    "tas_00h", "pres_msl_00h", "wind_E_500hPa_00h", "wind_B_500hPa_00h", "wind_10m_B_00h",
    "hus_850hPa_00h", "huss_00h", "pr_00h", "sic_00h", "to_surface_00h", "cl_500hPa_00h",
    "hydro_weq_snow_box_00h", "rsdt_00h",
)  # fmt: skip
for key in FIELDS:
    shutil.copy(RUN / DAYS[0] / f"{key}.png", FIG / f"{key}.png")

# ── 3. median transfer and coherence by method, over the week ───────────────
METHODS = {
    "sht": BLUE,
    "sht_spin1": LIGHT,
    "psf": ORANGE,
    "psf_scale": GREEN,
    "psf_conservative": OCHRE,
}
results, curves = {}, {m: ([], []) for m in METHODS}
for day in DAYS:
    results[day] = json.loads((RUN / day / "results.json").read_text())
    for key, v in results[day].items():
        if "error" in v or not np.isfinite(v["res_over_src_total"] or np.nan):
            continue
        if max(v["masked_source"], v["masked_healpix"]) or key.startswith("rsdt"):
            continue
        z = np.load(RUN / day / f"{key}.npz")
        curves[v["method"]][0].append(z["cross"][1:] / z["src"][1:])
        curves[v["method"]][1].append(z["cross"][1:] / np.sqrt(z["src"][1:] * z["dst"][1:]))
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
fig.suptitle(f"ERA5 HK27, {DAYS[0]} to {DAYS[-1]}: median over the unmasked fields", fontsize=10)
fig.tight_layout()
save(fig, "transfer_by_method.png", era5=True)

(REP / "results").mkdir(exist_ok=True)
for day, r in results.items():
    lines = ",\n".join(f"{json.dumps(k)}: {json.dumps(v)}" for k, v in r.items())
    (REP / "results" / f"{day}.json").write_text("{\n" + lines + "\n}\n")

# ── 4. the variable table ───────────────────────────────────────────────────
rows = {}
for k, v in ((k, v) for r in results.values() for k, v in r.items()):
    if "error" in v:
        continue
    parts = k.rsplit("_", 1)[0].split("_")
    lev = ""
    if parts[-1].endswith("hPa") or parts[-1].startswith("soil"):
        lev = parts.pop()
    if parts[-1] in ("E", "B"):
        parts[-1] = "(E, B)"
    elif len(parts) > 1 and parts[1] in ("E", "B"):
        parts[1] = "(E, B)"
    name = "_".join(p for p in parts if p != "(E, B)") + (" (E, B)" if "(E, B)" in parts else "")
    rows.setdefault(
        name,
        {
            "method": v["method"],
            "levels": set(),
            "res": [],
            "t1": [],
            "t3": [],
            "t4": [],
            "coh": [],
            "mono": [],
            "empty": 0,
            "masked": 0.0,
        },
    )
    r = rows[name]
    if lev:
        r["levels"].add(lev)
    if not np.isfinite(v["res_over_src_total"] or np.nan):
        r["empty"] += 1
        continue
    b = {tuple(x["l"]): x for x in v["bands"]}
    r["res"].append(v["res_over_src_total"])
    r["t1"].append(b[(1, 50)]["transfer"])
    r["t3"].append(b[(201, 400)]["transfer"])
    r["t4"].append(b[(401, 500)]["transfer"])
    r["coh"].append(min(b[(1, 50)]["coherence_min"], b[(51, 200)]["coherence_min"]))
    mean_rel = v.get("mean_rel_diff")
    if mean_rel is not None:
        r["mono"].append(mean_rel)
    r["masked"] = max(r["masked"], v.get("masked_source") or v.get("masked") or 0)

order = list(METHODS)
lines = [
    "| Variable | Method | Levels | Residual / source (worst) | Transfer l 1–50 | l 201–400 | l 401–500 | Min. coherence l ≤ 200 | Global mean, worst rel. change | Note |",
    "| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |",
]
LEVORD = {"850hPa": 0, "500hPa": 1, "200hPa": 2, "50hPa": 3, "soil0": 4, "soil3": 5}
for name, r in sorted(rows.items(), key=lambda kv: (order.index(kv[1]["method"]), kv[0])):
    levels = ", ".join(sorted(r["levels"], key=lambda s_: LEVORD.get(s_, 9)))
    note = []
    if r["masked"]:
        note.append(f"masked {100 * r['masked']:.0f} %")
    if r["empty"]:
        note.append(f"{r['empty']} empty (zero everywhere)")
    if not r["res"]:
        lines.append(
            f"| `{name}` | {r['method']} | {levels} | – | – | – | – | – | – | {'; '.join(note)} |"
        )
        continue
    mono = max(r["mono"], key=abs) if r["mono"] else None
    coh = min(r["coh"])
    if name in ("rsdt",):
        note.append("power only at l ≤ 6: coherence meaningless")
    if name == "w":
        note.append("mean ≈ 0: relative change meaningless")
    if mono is not None and abs(mono) > 2e-2 and name not in ("w",):
        note.append("**mean changed**")
    lines.append(
        f"| `{name}` | {r['method']} | {levels} | {max(r['res']):.1e} | {np.median(r['t1']):.3f} | {np.median(r['t3']):.3f} | "
        f"{np.median(r['t4']):.3f} | {coh:.4f} | {'–' if (mono is None or 'E, B' in name) else f'{100 * mono:+.2g} %'} | {'; '.join(note)} |"
    )
(REP / "variables.md").write_text(
    "# Every variable: summary\n\n"
    "ERA5 HK27 on HEALPix level 8 against its ERA5 source, 2024-09-01 to 07 at 00 and 12 UTC (14 times); see [the report](README.md) for the method and the reading.\n\n"
    "- **Residual / source:** the worst value over times and levels; the power of source − HEALPix over the power of the source, for l = 1 to 639.\n"
    "- **Transfer:** the median over times and levels, in each band of l.\n"
    "- **Coherence:** the minimum over l ≤ 200, times and levels.\n"
    "- **Global mean:** the relative change of the area-weighted global mean with the largest magnitude (Gauss weights on the source, equal-area cells on HEALPix; see section 7.2 of the report). Vector pairs have none.\n"
    "- Wind (`wind`, `wind_10m`) and surface stress (`surface_stress`) are vector pairs, checked in E and B.\n\n"
    + "\n".join(lines)
    + "\n",
    encoding="utf-8",
)
print("wrote variables.md with", len(rows), "variables")
