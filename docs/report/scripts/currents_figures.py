"""Figures of the synthetic currents (report, section 6).

    python currents_figures.py QA_DIR REPORT_DIR

QA_DIR holds era5_lam.json (docs/report/data) and out_currents/, the output of
currents.py and currents_damped.py.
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


cur = json.loads((QA / "out_currents" / "currents.json").read_text())
z = np.load(QA / "out_currents" / "currents_maps.npz")
rms = cur["rms_speed_ocean"]
lat, d, ocean = z["lat"].astype(float), z["d"].astype(float), z["ocean"]
lon = (z["lon"].astype(float) + 180) % 360 - 180
ut, vt = z["u_t"].astype(float), z["v_t"].astype(float)
M = {
    "vector PSF, lam = 0": (z["vu"], z["vv"], ORANGE, "-"),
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
a.set_title("b. Synthetic scalar on the ERA5 N320 grid\nPSF plan of the conversion")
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
        ("vector PSF, lam = 0", "vector PSF, lam = 0"),
        ("vector PSF, lam = 0.01", "vector PSF, lam = 0.01"),
    ],
)
region_map(
    (-175, -150, 36, 50),
    "currents_map_pacific.png",
    "Synthetic current, North Pacific across 41.8° N",
    [
        ("vector PSF, lam = 0", "vector PSF, lam = 0"),
        ("vector PSF, lam = 0.01", "vector PSF, lam = 0.01"),
    ],
)
