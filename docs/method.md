# How the HEALPix fields are checked against their source

This page explains what the spectral check measures and how to read its
figures. The notebooks in [`notebooks/`](../notebooks) run it.

## The question

The HK27 fields are written on HEALPix: ERA5 at level 8 (`nside` 256,
786,432 cells of about 25 km), with the cell centres placed at the
**geodetic latitude of WGS84**. ERA5 itself comes on the N320 reduced
Gaussian grid (about 31 km) or as T639 spherical harmonic coefficients.

A user of the HEALPix data wants to know, for each variable: which scales of
the source are kept, which are lost, and whether anything that is not in the
source was added.

## The method

Both fields are expanded on the same spherical harmonic basis, up to
`lmax = 639` (the truncation of ERA5):

- **the source**, `a_lm`:
  - for a field on the N320 grid, a ring analysis on that grid (Gauss-Legendre
    weights, iterated);
  - for a field archived as T639 coefficients, those coefficients.
- **the HEALPix map**, `b_lm`: a ring analysis on the HEALPix rings, at the
  WGS84 latitude of the cell centres. HEALPix has no exact quadrature, so the
  analysis is iterated three times (the scheme of `healpy.map2alm(iter=3)`).

The two grids differ, but the coefficients share one basis. The four spectra
are therefore computed from the coefficients, without regridding either map:

| Spectrum | Formula                                    | Meaning                                      |
| -------- | ------------------------------------------ | -------------------------------------------- |
| source   | `C_src(l) = Σ_m \|a_lm\|² / (2l+1)`        | the power of the source at each scale        |
| HEALPix  | `C_dst(l) = Σ_m \|b_lm\|² / (2l+1)`        | the power of the HEALPix map at each scale   |
| cross    | `C_x(l) = Σ_m Re(a_lm b_lm*) / (2l+1)`     | the power the two have in common             |
| residual | `C_res(l) = Σ_m \|a_lm − b_lm\|² / (2l+1)` | the power of the difference source − HEALPix |

Note that `C_res = C_src + C_dst − 2 C_x`.

Two ratios summarise them:

- **transfer** `C_x / C_src`: 1 where the HEALPix map keeps the source.
  - Below 1, the scale is smoothed.
  - Above 1, the map adds power that is correlated with the source.
- **coherence** `C_x / √(C_src C_dst)`: 1 where the two differ only by a scale
  factor. Below 1, the difference is not a smoothing: noise, displacement, or
  artefacts.

### Vector fields

The wind, `ua`/`va` and `uas`/`vas`, and the surface stress `tauu`/`tauv` are
written as east and north components. A vector field is not two independent
scalars: near the poles the east and north directions turn quickly.

These pairs are therefore checked in **spin 1**. The pair is split into:

- an **E** (curl-free, "divergent") part;
- a **B** (divergence-free, "rotational") part.

Each part gets the same four spectra. For the pressure-level wind, the source
E and B come straight from the vorticity and divergence that ERA5 archives as
T639 coefficients.

### Masked fields

Some fields exist only over the sea or over land: sea ice, soil, and others.
Their missing values are set to zero on each grid, so the spectra are those
of the masked fields ("pseudo-spectra"). The source and HEALPix masks are
sampled on different grids, so the residual of such a field also contains the
difference of the two masks along coastlines. The masked fraction is given
with each result.

## What to expect, by resampling method

Each variable carries its method in the attribute `resampling:method`.

| Method             | How the field was made                                                                                                       | What the check should show                                                                                                           |
| ------------------ | ---------------------------------------------------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------------------------------------ |
| `sht`, `sht_spin1` | analysis of the source to `lmax = 639`, then synthesis at the HEALPix cell centres                                           | transfer 1 and residual close to zero at every scale: this checks the conversion itself (ring geometry, truncation, WGS84 latitudes) |
| `psf`              | a least-squares fit of cell values (healpix-resample `PSFResampler`), bounded to the physical range of the variable (`clip`) | transfer 1 at large scales, **rising above 1** towards the cell size, with coherence close to 1 (see below)                          |
| `psf_scale`        | the bounded `psf` fit, scaled to the exact global mean                                                                       | the same as `psf`, with the area-weighted global mean kept                                                                           |
| `psf_conservative` | the same, keeping the integral of the field                                                                                  | the same as `psf`, with the area-weighted global mean kept                                                                           |

### Why the PSF fields have a transfer above 1 at small scales

The PSF fit does not sample the source at the cell centres. It looks for the
cell values `x` that, once spread back onto the source points by a Gaussian
kernel `G`, best reproduce the source `y`: it minimises `|G x − y|²` with a
damping term.

Since `G` smooths, the solution `x` is partly **deconvolved**. Its small
scales are raised by about the inverse of the kernel window, as far as the
damping allows. The cell values are therefore not point values of the field:
they are the coefficients of a Gaussian-kernel representation of it.

In the spectra this shows as:

- **a transfer above 1** that grows with `l`: about 1.3 at `l` 400–500 in
  the ERA5 week, close for every `psf` variable, whatever its spectrum;
- **a coherence that stays close to 1**: what is added is the source itself,
  sharpened, not noise.

What this means in practice:

- **Means over regions of a few cells or more** are not affected.
- **Single-cell values** carry more small-scale variance than the source.
- **Spread with the kernel `G`**, the cell values give back the source.

## Limits

- Only the hourly fields (`PT1H`) are checked against ERA5, at a few hours of
  the day. The report compares the daily means (`P1D`) with them.
- Pressure-level fields are checked at 850, 500, 200 and 50 hPa; soil fields
  at the first and last layers.
- Beyond `l ≈ 640` neither grid holds the field: nothing is said about those
  scales.
