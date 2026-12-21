"""The vector PSF of scripts/currents.py with a damping lam = 0.01: maps and spin-1 spectra.

Run after currents.py, in the same folder:

    python currents_damped.py
"""

import numpy as np, warnings, torch

warnings.filterwarnings("ignore")
from healpix_resample import PSFResampler
from healpix_analyse import RingSHT

s = np.load("out_currents/currents_source.npz")
z = dict(np.load("out_currents/currents_maps.npz"))
area = np.cos(np.radians(s["lat"].astype(float))) * np.radians(0.25) ** 2
op = PSFResampler(
    lon_deg=s["lon"].astype(float),
    lat_deg=s["lat"].astype(float),
    level=8,
    threshold=0.5,
    ellipsoid="WGS84",
    area=area,
    verbose=False,
)
u = np.where(s["ocean"], s["u"], np.nan).astype(float)
v = np.where(s["ocean"], s["v"], np.nan).astype(float)
r = op.resample_vector(u, v, lam=0.01)
ids = np.asarray(r.cell_ids).astype(int)
for k, a in (("du", r.u), ("dv", r.v)):
    x = np.full(z["u_t"].size, np.nan, np.float32)
    x[ids] = np.asarray(a, np.float32)
    z[k] = x
print(
    "cg",
    int(np.asarray(r.cg_niters).max()),
    "above input speed",
    int(np.asarray(r.n_speed_above_input)),
)
# spin-1 spectra of the damped result on the same common mask as before
hp = RingSHT.healpix(8, 639, ellipsoid="WGS84", nest=True)
common = z["ocean"] & np.isfinite(z["vu"]) & np.isfinite(z["cu"]) & np.isfinite(z["du"])
LMAX = 639
ell = np.concatenate([np.arange(m, LMAX + 1) for m in range(LMAX + 1)])
m_of = np.concatenate([np.full(LMAX + 1 - m, m) for m in range(LMAX + 1)])


def cl(a, b):
    a, b = np.asarray(a), np.asarray(b)
    w = np.where(m_of == 0, 1.0, 2.0)
    return np.bincount(ell, weights=w * (a * b.conj()).real, minlength=LMAX + 1) / (
        2 * np.arange(LMAX + 1) + 1
    )


sp = dict(np.load("out_currents/currents_spectra.npz"))
te, tb = hp.map2alm_spin(
    torch.as_tensor(np.where(common, z["u_t"], 0.0).astype(float)),
    torch.as_tensor(np.where(common, z["v_t"], 0.0).astype(float)),
    n_iter=3,
)
me, mb = hp.map2alm_spin(
    torch.as_tensor(np.where(common, z["du"], 0.0).astype(float)),
    torch.as_tensor(np.where(common, z["dv"], 0.0).astype(float)),
    n_iter=3,
)
for p, a, t in (("E", me, te), ("B", mb, tb)):
    sp[f"psf_vector_lam0.01_{p}_dst"] = cl(a, a)
    sp[f"psf_vector_lam0.01_{p}_cross"] = cl(a, t)
    d = np.asarray(a) - np.asarray(t)
    sp[f"psf_vector_lam0.01_{p}_res"] = cl(d, d)
    sp[f"truth_{p}_common2"] = cl(t, t)
np.savez_compressed("out_currents/currents_spectra.npz", **sp)
np.savez_compressed("out_currents/currents_maps.npz", **z)
print("LAMVECDONE")
