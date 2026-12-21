"""Masked vector test: a synthetic ocean current on a 0.25 deg grid, masked by a
real coastline, put on HEALPix level 8 (WGS84) three ways, against the exact
field at the cell centres.

    python currents.py OUTDIR
"""

import json
import sys
import time
from pathlib import Path

import healpix_geo
import numpy as np
import torch
from global_land_mask import globe
from healpix_analyse import RingSHT
from healpix_resample import PSFResampler
from scipy.spatial import cKDTree

OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)
LMAX, LEVEL, R_KM = 639, 8, 6371.0
BINS = [-200, -100, -50, -25, 0, 25, 50, 100, 200, 400, 1e9]
REGIONS = {
    "norway": (2.0, 16.0, 57.0, 66.0),
    "aegean": (20.0, 30.0, 34.0, 41.5),
    "indonesia": (114.0, 128.0, -10.0, 0.0),
    "svalbard": (0.0, 40.0, 74.0, 84.0),
}
t0 = time.time()
torch.set_num_threads(16)


def log(*a):
    print(f"[{time.time() - t0:6.0f} s]", *a, flush=True)


def xyz(lon, lat):
    lo, la = np.radians(lon), np.radians(lat)
    return np.stack([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)], -1)


def signed_distance(points, ref_pts, ref_ocean, is_ocean):
    d = np.empty(len(points))
    d[is_ocean] = cKDTree(ref_pts[~ref_ocean]).query(points[is_ocean], workers=-1)[0]
    d[~is_ocean] = -cKDTree(ref_pts[ref_ocean]).query(points[~is_ocean], workers=-1)[0]
    return d * R_KM


def lon180(lon):
    return (np.asarray(lon) + 180.0) % 360.0 - 180.0


# ── the exact field ─────────────────────────────────────────────────────────
rng = np.random.default_rng(2024)
ell = np.concatenate([np.arange(m, LMAX + 1) for m in range(LMAX + 1)])
m_of = np.concatenate([np.full(LMAX + 1 - m, m) for m in range(LMAX + 1)])
cl_b = np.where(ell > 0, 1.0 / (1.0 + (ell / 60.0) ** 4), 0.0)  # flat to l~60, then l^-4
cl_e = 0.05 * cl_b  # mostly rotational, as geostrophic currents


def draw(cl):
    a = (rng.standard_normal(ell.size) + 1j * rng.standard_normal(ell.size)) * np.sqrt(cl / 2)
    a[m_of == 0] = a[m_of == 0].real * np.sqrt(2)
    return torch.as_tensor(a)


E, B = draw(cl_e), draw(cl_b)

# source: regular 0.25 deg grid, cell centres
lat1 = np.arange(720) * 0.25 - 89.875
lon1 = np.arange(1440) * 0.25 + 0.125
LAT, LON = np.meshgrid(lat1, lon1, indexing="ij")
lat_s, lon_s = LAT.ravel(), LON.ravel()
grid = RingSHT.from_latlon(lat_s, lon_s, LMAX)
u_s, v_s = (t.numpy() for t in grid.alm2map_spin(E, B))
scale = 0.3 / np.sqrt(np.mean(u_s**2 + v_s**2))  # rms speed 0.3 m/s
E, B = E * scale, B * scale
u_s, v_s = u_s * scale, v_s * scale
ocean_s = globe.is_ocean(lat_s, lon180(lon_s))
u_m, v_m = np.where(ocean_s, u_s, np.nan), np.where(ocean_s, v_s, np.nan)
log("source", lat_s.size, "points, ocean", ocean_s.mean())

# target: HEALPix level 8, WGS84 cell centres
hp = RingSHT.healpix(LEVEL, LMAX, ellipsoid="WGS84", nest=True)
cells = np.arange(12 * 4**LEVEL, dtype=np.uint64)
lon_c, lat_c = (
    np.asarray(a, float)
    for a in healpix_geo.nested.healpix_to_lonlat(cells, LEVEL, ellipsoid="WGS84")
)
u_t, v_t = (t.numpy() for t in hp.alm2map_spin(E, B))
ocean_c = globe.is_ocean(lat_c, lon180(lon_c))
p_s, p_c = xyz(lon_s, lat_s), xyz(lon_c, lat_c)
d_c = signed_distance(p_c, p_s, ocean_s, ocean_c)
log("truth on HEALPix; ocean cells", ocean_c.mean())

# ── the three methods ───────────────────────────────────────────────────────
area = np.cos(np.radians(lat_s)) * np.radians(0.25) ** 2
op = PSFResampler(
    lon_deg=lon_s,
    lat_deg=lat_s,
    level=LEVEL,
    threshold=0.5,
    ellipsoid="WGS84",
    area=area,
    verbose=False,
)
log("PSF plan")


def full(ids, vals):
    out = np.full(cells.size, np.nan)
    out[np.asarray(ids).astype(np.int64)] = np.asarray(vals, float)
    return out


rv = op.resample_vector(u_m, v_m, lam=0.0, return_coverage=True)
maps = {"psf_vector": (full(rv.cell_ids, rv.u), full(rv.cell_ids, rv.v))}
radial = full(rv.cell_ids, rv.radial)
coverage = full(rv.cell_ids, rv.valid_weight_fraction)
log("vector PSF, cells above input speed:", int(np.asarray(rv.n_speed_above_input)))

rs = op.resample(np.stack([u_m, v_m]), lam=0.0)
maps["psf_components"] = (full(rs.cell_ids, rs.cell_data[0]), full(rs.cell_ids, rs.cell_data[1]))
log("component PSF")

e0, b0 = grid.map2alm_spin(
    torch.as_tensor(np.nan_to_num(u_m)), torch.as_tensor(np.nan_to_num(v_m)), n_iter=3
)
us, vs = (t.numpy() for t in hp.alm2map_spin(e0, b0))
maps["sht_spin1_zero_filled"] = (np.where(ocean_c, us, np.nan), np.where(ocean_c, vs, np.nan))
log("spin-1 SHT of the zero-filled field")

# maps for the figures (scripts/build_figures.py)
np.savez_compressed(
    OUT / "currents_maps.npz",
    lon=lon_c.astype(np.float32),
    lat=lat_c.astype(np.float32),
    ocean=ocean_c,
    d=d_c.astype(np.float32),
    u_t=u_t.astype(np.float32),
    v_t=v_t.astype(np.float32),
    coverage=coverage.astype(np.float32),
    vu=maps["psf_vector"][0].astype(np.float32),
    vv=maps["psf_vector"][1].astype(np.float32),
    cu=maps["psf_components"][0].astype(np.float32),
    cv=maps["psf_components"][1].astype(np.float32),
)
np.savez_compressed(
    OUT / "currents_source.npz",
    lon=lon_s.astype(np.float32),
    lat=lat_s.astype(np.float32),
    ocean=ocean_s,
    u=u_s.astype(np.float32),
    v=v_s.astype(np.float32),
)

# ── diagnostics ─────────────────────────────────────────────────────────────
rms_true = float(np.sqrt(np.mean((u_t**2 + v_t**2)[ocean_c])))
res = {"rms_speed_ocean": rms_true, "lmax": LMAX, "level": LEVEL, "methods": {}}
lat_bins = [-90, -80, -70, -60, -40, -20, 0, 20, 40, 60, 70, 80, 85, 90]
for name, (u, v) in maps.items():
    err = np.hypot(u - u_t, v - v_t) / rms_true
    valid = np.isfinite(u)
    r = {
        "bins_km": [],
        "coverage_ocean": [],
        "valued_land": [],
        "err_rms": [],
        "err_p99": [],
        "speed_ratio_p99": [],
    }
    for lo, hi in zip(BINS[:-1], BINS[1:], strict=True):
        m = (d_c >= lo) & (d_c < hi)
        mv = m & valid
        r["bins_km"].append([lo, None if hi > 1e8 else hi])
        r["coverage_ocean"].append(
            float(valid[m & ocean_c].mean()) if (m & ocean_c).any() else None
        )
        r["valued_land"].append(float(valid[m & ~ocean_c].mean()) if (m & ~ocean_c).any() else None)
        r["err_rms"].append(float(np.sqrt(np.mean(err[mv] ** 2))) if mv.any() else None)
        r["err_p99"].append(float(np.percentile(err[mv], 99)) if mv.any() else None)
        sp = np.hypot(u, v)[mv] / np.maximum(np.hypot(u_t, v_t)[mv], 1e-3)
        r["speed_ratio_p99"].append(float(np.percentile(sp, 99)) if mv.any() else None)
    open_ = valid & (d_c > 200)
    r["err_by_lat"] = []
    for lo, hi in zip(lat_bins[:-1], lat_bins[1:], strict=True):
        m = open_ & (lat_c >= lo) & (lat_c < hi)
        r["err_by_lat"].append(
            {
                "lat": [lo, hi],
                "n": int(m.sum()),
                "rms": float(np.sqrt(np.mean(err[m] ** 2))) if m.any() else None,
            }
        )
    res["methods"][name] = r
    log(name, "open-ocean rms error", float(np.sqrt(np.mean(err[open_] ** 2))))
res["radial_rms_over_rms_speed"] = float(np.sqrt(np.nanmean(radial**2)) / rms_true)
res["coverage_fraction_hist"] = np.histogram(
    coverage[np.isfinite(coverage)], bins=10, range=(0, 1)
)[0].tolist()

# spin-1 pseudo-spectra on one common mask
common = ocean_c & np.all([np.isfinite(u) for u, _ in maps.values()], axis=0)
spec = {}
te, tb = hp.map2alm_spin(
    torch.as_tensor(np.where(common, u_t, 0.0)),
    torch.as_tensor(np.where(common, v_t, 0.0)),
    n_iter=3,
)


def cl(a, b):
    a, b = np.asarray(a), np.asarray(b)
    w = np.where(m_of == 0, 1.0, 2.0)
    return np.bincount(ell, weights=w * (a * b.conj()).real, minlength=LMAX + 1) / (
        2 * np.arange(LMAX + 1) + 1
    )


spec["truth_E"], spec["truth_B"] = cl(te, te), cl(tb, tb)
for name, (u, v) in maps.items():
    me, mb = hp.map2alm_spin(
        torch.as_tensor(np.where(common, u, 0.0)),
        torch.as_tensor(np.where(common, v, 0.0)),
        n_iter=3,
    )
    for part, a, t in (("E", me, te), ("B", mb, tb)):
        spec[f"{name}_{part}_dst"] = cl(a, a)
        spec[f"{name}_{part}_cross"] = cl(a, t)
        spec[f"{name}_{part}_res"] = cl(
            np.asarray(a) - np.asarray(t), np.asarray(a) - np.asarray(t)
        )
np.savez_compressed(OUT / "currents_spectra.npz", **spec)
res["common_mask_fraction"] = float(common.mean())
(OUT / "currents.json").write_text(json.dumps(res, indent=1))
log("spectra")

# regions, for the maps
for reg, (a, b, c, e) in REGIONS.items():
    m = (lon180(lon_c) >= a) & (lon180(lon_c) <= b) & (lat_c >= c) & (lat_c <= e)
    ms = (lon180(lon_s) >= a) & (lon180(lon_s) <= b) & (lat_s >= c) & (lat_s <= e)
    arr = {
        "lon": lon180(lon_c[m]),
        "lat": lat_c[m],
        "u_t": u_t[m],
        "v_t": v_t[m],
        "ocean": ocean_c[m],
        "d": d_c[m],
        "src_lon": lon180(lon_s[ms]),
        "src_lat": lat_s[ms],
        "src_ocean": ocean_s[ms],
    }
    for name, (u, v) in maps.items():
        arr[f"{name}_u"], arr[f"{name}_v"] = u[m], v[m]
    np.savez_compressed(OUT / f"currents_region_{reg}.npz", **arr)
log("CURRENTSDONE")
