"""Figures and the variable table of the healpix-hk27 report.

    python build_figures.py QA_DIR REPORT_DIR

QA_DIR holds the JSON files of docs/report/data and out_currents/, the output
of currents.py and currents_damped.py.
"""

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

QA, REP = Path(sys.argv[1]), Path(sys.argv[2])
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
c = json.loads((QA / "coast_era5.json").read_text())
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
fig.suptitle("ERA5 HK27, 2024-09-03 00 UTC: masked PSF fields near the coast", fontsize=10)
fig.tight_layout()
save(fig, "coast_era5.png", era5=True)

# ── 2. currents ─────────────────────────────────────────────────────────────
cur = json.loads((QA / "out_currents" / "currents.json").read_text())
z = np.load(QA / "out_currents" / "currents_maps.npz")
rms = cur["rms_speed_ocean"]
lat, d, ocean = z["lat"].astype(float), z["d"].astype(float), z["ocean"]
lon = (z["lon"].astype(float) + 180) % 360 - 180
ut, vt = z["u_t"].astype(float), z["v_t"].astype(float)
M = {
    "vector PSF, lam = 0 (as ERA5 HK27)": (z["vu"], z["vv"], ORANGE, "-"),
    "PSF per component, lam = 0": (z["cu"], z["cv"], OCHRE, "--"),
    "vector PSF, lam = 0.01": (z["du"], z["dv"], GREEN, "-"),
}
err = {
    k: np.hypot(u.astype(float) - ut, v.astype(float) - vt) / rms for k, (u, v, _, _) in M.items()
}
SHT = "spin-1 SHT of the zero-filled field"
sht_err_bins = cur["methods"]["sht_spin1_zero_filled"]["err_rms"]

bins = [-200, -100, -50, -25, 0, 25, 50, 100, 200, 400, 1e9]
lab2 = [f"{lo}–{hi}" if hi < 1e8 else f"> {lo}" for lo, hi in zip(bins[:-1], bins[1:])]
xb = np.arange(len(lab2))
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8))
a = ax[0]
for k, (_, _, col, ls) in M.items():
    e = err[k]
    vals = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        m = (d >= lo) & (d < hi) & np.isfinite(e)
        vals.append(np.sqrt(np.mean(e[m] ** 2)) if m.sum() > 20 else np.nan)
    a.plot(xb, vals, "o" + ls, color=col, label=k)
a.plot(xb, [np.nan if v is None else v for v in sht_err_bins], "o-", color=BLUE, label=SHT)
a.set_yscale("log")
a.set_ylabel("rms |V − V_true| / rms speed")
a.set_title("a. Error by distance to the coast")
a.legend(frameon=False, fontsize=7)
a = ax[1]
cv = cur["methods"]["psf_vector"]
a.bar(
    xb - 0.2,
    [np.nan if v is None else v for v in cv["coverage_ocean"]],
    0.4,
    color=BLUE,
    label="ocean cells with a value",
)
a.bar(
    xb + 0.2,
    [np.nan if v is None else v for v in cv["valued_land"]],
    0.4,
    color=ORANGE,
    label="land cells with a value",
)
a.set_title("b. Coverage of the vector PSF")
a.set_ylabel("fraction of the cells")
a.legend(frameon=False, fontsize=8)
for a in ax:
    a.set_xticks(xb, lab2, rotation=40, fontsize=7)
    a.axvline(3.5, color=GREY, lw=0.8, ls=":")
    a.set_xlabel("distance to the coast, km (< 0: land)")
fig.suptitle(
    "Synthetic current on a 0.25° grid with a real coastline, to HEALPix level 8", fontsize=10
)
fig.tight_layout()
save(fig, "currents_coast.png")

edges = np.array(
    [
        0,
        10,
        20,
        30,
        36,
        39,
        40.5,
        41.2,
        41.6,
        42.2,
        43,
        45,
        50,
        55,
        60,
        65,
        70,
        75,
        80,
        85,
        88,
        89.3,
        90,
    ]
)
mid = 0.5 * (edges[:-1] + edges[1:])
fig, ax = plt.subplots(1, 2, figsize=(10, 4.2))
a = ax[0]
for k, (_, _, col, ls) in M.items():
    e = err[k]
    vals = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (np.abs(lat) >= lo) & (np.abs(lat) < hi) & np.isfinite(e) & (d > 200)
        vals.append(np.sqrt(np.mean(e[m] ** 2)) if m.sum() > 10 else np.nan)
    a.plot(mid, vals, "o" + ls, color=col, ms=3, label=k)
a.axvline(np.degrees(np.arcsin(2 / 3)), color=GREY, lw=0.8, ls=":")
a.text(np.degrees(np.arcsin(2 / 3)) + 1.0, 0.33, "HEALPix\npolar caps", fontsize=7, color=GREY)
a.set_xlabel("|latitude|, degrees")
a.set_ylabel("rms |V − V_true| / rms speed")
a.set_title("a. Synthetic current, 0.25° grid\nopen ocean, > 200 km from land")
a.legend(frameon=False, fontsize=7)
e5 = json.loads((QA / "era5_lam.json").read_text())
ee = np.array(e5["edges"], float)
a = ax[1]
for lam, col in (("0.0", ORANGE), ("0.001", OCHRE), ("0.01", GREEN), ("0.1", BLUE)):
    a.step(
        ee,
        e5[lam] + [e5[lam][-1]],
        where="post",
        color=col,
        label=f"lam = {float(lam):g} ({e5[lam + '_cg']} CG iterations)",
    )
a.axvline(np.degrees(np.arcsin(2 / 3)), color=GREY, lw=0.8, ls=":")
a.set_xlabel("|latitude|, degrees")
a.set_ylabel("rms (x − truth) / std")
a.set_title("b. Synthetic scalar on the ERA5 N320 grid\nPSF plan of the ERA5 HK27 conversion")
a.legend(frameon=False, fontsize=7)
fig.tight_layout()
save(fig, "psf_latitude.png")

s = np.load(QA / "out_currents" / "currents_spectra.npz")
lb = np.unique(np.round(np.logspace(0, np.log10(640), 36)).astype(int))
lc = np.sqrt(lb[:-1] * lb[1:])


def band(a):
    return np.array([a[lo:hi].sum() for lo, hi in zip(lb[:-1], lb[1:])])


fig, ax = plt.subplots(2, 2, figsize=(10, 5.6), sharex=True)
SPM = {
    "psf_vector": ("vector PSF, lam = 0", ORANGE, "-"),
    "psf_components": ("PSF per component, lam = 0", OCHRE, "--"),
    "psf_vector_lam0.01": ("vector PSF, lam = 0.01", GREEN, "-"),
    "sht_spin1_zero_filled": (SHT, BLUE, "-"),
}
for j, p in enumerate("EB"):
    for key, (lab, col, ls) in SPM.items():
        t = band(s[f"truth_{p}_common2"] if key == "psf_vector_lam0.01" else s[f"truth_{p}"])
        ax[0, j].semilogx(lc, band(s[f"{key}_{p}_cross"]) / t, ls, color=col, label=lab)
        ax[1, j].loglog(lc, band(s[f"{key}_{p}_res"]) / t, ls, color=col, label=lab)
    ax[0, j].axhline(1, color=GREY, lw=0.6)
    ax[0, j].set_title(f"{p} part ({'divergent' if p == 'E' else 'rotational'})")
    ax[1, j].set_xlabel("ℓ")
ax[0, 0].set_ylabel("transfer C_x / C_true")
ax[1, 0].set_ylabel("residual / true power")
ax[0, 0].legend(frameon=False, fontsize=7)
fig.suptitle("Synthetic current: spin-1 pseudo-spectra on the common ocean mask", fontsize=10)
fig.tight_layout()
save(fig, "currents_spectra.png")


def region_map(box, name, title, panels):
    a0, a1, b0, b1 = box
    m = (lon >= a0) & (lon <= a1) & (lat >= b0) & (lat <= b1)
    S = 9000.0 / max((a1 - a0) * np.cos(np.radians(0.5 * (b0 + b1))), b1 - b0) ** 2
    fig, axs = plt.subplots(1, len(panels), figsize=(3.6 * len(panels), 3.6), sharey=True)
    for a, (lab, kind) in zip(axs, panels, strict=True):
        a.set_facecolor("#d9d9d9")
        if kind == "truth":
            val = np.hypot(ut, vt)[m]
            val = np.where(ocean[m], val, np.nan)
            sc = a.scatter(lon[m], lat[m], c=val, s=S, marker="s", cmap="Blues", vmin=0, vmax=0.8)
            q = m & ocean & (np.arange(lat.size) % 7 == 0)
            a.quiver(lon[q], lat[q], ut[q], vt[q], scale=12, width=0.003, color=ORANGE)
            fig.colorbar(sc, ax=a, shrink=0.8, label="speed, m/s")
        else:
            e = err[kind] if kind in err else None
            sc = a.scatter(lon[m], lat[m], c=e[m], s=S, marker="s", cmap="magma", vmin=0, vmax=1)
            fig.colorbar(sc, ax=a, shrink=0.8, label="|V − V_true| / rms speed")
        a.set_title(lab, fontsize=8)
        a.set_xlim(a0, a1)
        a.set_ylim(b0, b1)
        a.grid(False)
    fig.suptitle(title, fontsize=10)
    fig.tight_layout()
    save(fig, name)


region_map(
    (3, 16, 57, 66),
    "currents_map_norway.png",
    "Synthetic current off Norway (grey: land or no value)",
    [
        ("true current", "truth"),
        ("vector PSF, lam = 0", "vector PSF, lam = 0 (as ERA5 HK27)"),
        ("vector PSF, lam = 0.01", "vector PSF, lam = 0.01"),
    ],
)
region_map(
    (-175, -150, 36, 50),
    "currents_map_pacific.png",
    "Synthetic current, North Pacific across 41.8° N",
    [
        ("vector PSF, lam = 0", "vector PSF, lam = 0 (as ERA5 HK27)"),
        ("vector PSF, lam = 0.01", "vector PSF, lam = 0.01"),
    ],
)

# ── 3. critical cases (binned spectra) ──────────────────────────────────────
cs = json.loads((QA / "critical_spectra.json").read_text())
edges_l = np.array(cs["edges"])
lmid = np.sqrt(edges_l[:-1] * (edges_l[1:] - 1).clip(1))
CRIT = {
    "cl_50hPa_00h": "cl at 50 hPa [psf]: the global mean rises by 28 %",
    "hydro_weq_snow_box_00h": "hydro_weq_snow_box [psf_conservative]: the mean is 0.8 % low",
    "rsdt_00h": "rsdt [psf_conservative]: no power beyond l ≈ 6",
    "sic_00h": "sic [psf, masked, bounded]",
    "to_surface_00h": "to_surface (SST) [psf, masked]",
    "hus_850hPa_00h": "hus at 850 hPa [psf]: the typical PSF field",
}
for key, title in CRIT.items():
    r = {k: np.array(v, float) for k, v in cs[key].items()}
    fig, (a, b) = plt.subplots(
        2, 1, figsize=(6.5, 5.6), sharex=True, gridspec_kw={"height_ratios": [3, 2]}
    )
    a.loglog(lmid, r["src"][1:], color=BLUE, lw=1.6, label="source")
    a.loglog(
        lmid, np.abs(r["cross"][1:]), "--", color=ORANGE, lw=1.2, label="|cross source × HEALPix|"
    )
    a.loglog(lmid, r["res"][1:], color=GREY, lw=1.2, label="residual (source − HEALPix)")
    a.plot([0.7], [r["src"][0]], "o", color=BLUE, ms=5)
    a.plot([0.7], [r["dst"][0]], "x", color=ORANGE, ms=7, label="l = 0: source (o), HEALPix (x)")
    a.set_ylabel("C_ℓ (band mean)")
    a.legend(frameon=False, fontsize=7)
    a.set_title(title, fontsize=9)
    with np.errstate(invalid="ignore", divide="ignore"):
        b.semilogx(lmid, r["cross"][1:] / r["src"][1:], color=ORANGE, label="transfer C_x / C_src")
        b.semilogx(
            lmid,
            r["cross"][1:] / np.sqrt(r["src"][1:] * r["dst"][1:]),
            color=BLUE,
            label="coherence",
        )
    b.axhline(1, color=GREY, lw=0.6)
    b.set_ylim(-0.6 if key == "rsdt_00h" else 0.5, 2.0)
    b.set_xlabel("ℓ")
    b.legend(frameon=False, fontsize=7)
    fig.tight_layout()
    save(fig, f"critical_{key}.png", era5=True)

# ── 4. the variable table ───────────────────────────────────────────────────
res = json.loads((REP / "results.json").read_text())
means_path = REP / "data" / "means.json"
MEANS = json.loads(means_path.read_text()) if means_path.exists() else {}
rows = {}
for k, v in res.items():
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
    if v["res_over_src_total"] is None:
        r["empty"] += 1
        continue
    b = {tuple(x["l"]): x for x in v["bands"]}
    r["res"].append(v["res_over_src_total"])
    r["t1"].append(b[(1, 50)]["transfer"])
    r["t3"].append(b[(201, 400)]["transfer"])
    r["t4"].append(b[(401, 500)]["transfer"])
    r["coh"].append(min(b[(1, 50)]["coherence_min"], b[(51, 200)]["coherence_min"]))
    mean_rel = v.get("mean_rel_diff", MEANS.get(k, {}).get("mean_rel_diff"))
    if mean_rel is not None:
        r["mono"].append(mean_rel)
    r["masked"] = max(r["masked"], v.get("masked_source") or v.get("masked") or 0)

order = ["sht", "sht_spin1", "psf", "psf_conservative"]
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
    "ERA5 HK27 on HEALPix level 8 against its ERA5 source, 2024-09-03 at 00 and 12 UTC; see [the report](README.md) for the method and the reading.\n\n"
    "- **Residual / source:** the worst value over hours and levels; the power of source − HEALPix over the power of the source, for l = 1 to 639.\n"
    "- **Transfer:** the median over hours and levels, in each band of l.\n"
    "- **Coherence:** the minimum over l ≤ 200, hours and levels.\n"
    "- **Global mean:** the relative change of the area-weighted global mean with the largest magnitude (Gauss weights on the source, equal-area cells on HEALPix; see section 7.2 of the report). Vector pairs have none.\n"
    "- Wind (`wind`, `wind_10m`) and surface stress (`surface_stress`) are vector pairs, checked in E and B.\n\n"
    + "\n".join(lines)
    + "\n",
    encoding="utf-8",
)
print("wrote variables.md with", len(rows), "variables")
