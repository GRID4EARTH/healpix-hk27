# Report: ERA5 HK27 on HEALPix, 2024-09-03

This report checks the ERA5 HK27 trial at HEALPix level 8 against its ERA5
source, with the method of [`docs/method.md`](../method.md).

- **Data:** `s3://grid4earth/public/trials/jmdelouis-2026-12-14-era5-hk27/`,
  hourly fields (`PT1H`).
- **Hours:** 00 and 12 UTC.
- **Levels:** pressure levels 850, 500, 200 and 50 hPa; soil layers 1 and 4.
- **Size:** 186 spectra, none failed.
  - 162 are of scalar fields.
  - 24 are of vector pairs: 12 pairs, each with an E and a B part.
  - 12 hydrometeor fields (`cl`, `cli`, `clw`, `qr`, `qs` at 50 or 200 hPa)
    are zero everywhere, in ERA5 and on HEALPix alike. They have no spectrum.
- **Files:** every number is in [`results.json`](results.json).

## Summary

| Method             | Spectra | Residual / source power  | Median transfer at l = 100, 300, 450, 600 | Median coherence at the same l |
| ------------------ | ------: | ------------------------ | ----------------------------------------- | ------------------------------ |
| `sht`              |      40 | ≤ 7e-8                   | 1.000, 1.000, 1.000, 1.000                | 1.000, 1.000, 1.000, 1.000     |
| `sht_spin1`        |      24 | ≤ 3e-9                   | 1.000, 1.000, 1.000, 1.000                | 1.000, 1.000, 1.000, 1.000     |
| `psf`              |      70 | median 5e-3, 90 % < 2e-2 | 1.018, 1.155, 1.305, 1.318                | 0.9999, 0.997, 0.984, 0.923    |
| `psf_conservative` |      40 | median 4e-3, 90 % < 2e-2 | 1.018, 1.159, 1.332, 1.369                | 1.000, 0.999, 0.992, 0.953     |

![Median transfer and coherence by method](transfer_by_method.png)

The medians leave out the 4 spectra of fields with a mask. The `psf` count in
the legend (78) includes the 12 fields that are zero everywhere, which have no
curve.

## What this means for users

1. **Harmonic methods (`sht`, `sht_spin1`).** These variables are the ERA5
   field, exactly, up to its truncation (`l = 639`). This covers temperature,
   pressure, geopotential, vertical velocity, density, ozone column, and the
   wind and surface stress as vectors. The residual is at the level of
   rounding, at every scale and every level, for E and B alike. This also
   validates the geometry of the product: rings, WGS84 latitudes, and the
   east/north frame of the vector components.

2. **PSF methods (`psf`, `psf_conservative`).** These variables keep the
   large scales: transfer 1.00 to 1.02 below `l ≈ 100`, i.e. scales above
   about 200 km. Towards the cell size, their transfer rises to about 1.3.
   The fit **sharpens** the field: it deconvolves its Gaussian kernel (see
   [the method](../method.md#why-the-psf-fields-have-a-transfer-above-1-at-small-scales)).
   - The coherence stays above 0.98 up to `l = 450`. What is added is the
     source itself, sharpened, not noise.
   - Means over a few cells are reliable.
   - Single-cell values carry more small-scale variance than ERA5. For `huss`,
     the power at `l` 400–500 is 1.8 times that of the source, while the
     total variance changes by only 1e-4.

3. **Global means of sparse positive fields with `psf`.** The bounded,
   non-conservative fit raises the global mean of fields that are zero almost
   everywhere. Where the deconvolution would go negative, the bound cuts it
   off.

   | Field                 | Relative change of the global mean |
   | --------------------- | ---------------------------------: |
   | `cl` at 50 hPa        |                              +28 % |
   | `cli` at 50 hPa       |                              +15 % |
   | `qr` at 500 hPa       |                         +6 to +8 % |
   | `clw` at 500, 850 hPa |                               +1 % |
   | `qr` at 850 hPa       |                             +0.8 % |

   At 50 hPa these fields are nearly zero. Integrals of hydrometeors over the
   globe or over large regions should be read with this bias in mind.

4. **Global means with `psf_conservative`.** They are kept to 3e-3 or better,
   except `hydro_weq_snow_box`, which is 0.8 % low at both hours.

## Fields where a number looks wrong but is not

- **`w`:** its global mean is close to zero, so the relative difference of the
  mean, 6e-4 at 50 hPa, is meaningless.
- **`rsdt`** (incident solar radiation at the top of the atmosphere):
  99.985 % of its power is at `l ≤ 6`, and 618 of its 639 multipoles hold less
  than 1e-8 of the peak. Its minimum coherence per band is therefore taken at
  multipoles without power; it is negative and meaningless. Its residual is 1e-6 of
  its power.

## Figures

The figure of one field shows four things:

- **top:** the source, cross and residual spectra;
- **bottom:** the transfer, the coherence and the residual / source ratio.

| Field                                            | Method             |
| ------------------------------------------------ | ------------------ |
| [`tas` 00 UTC](tas_00h.png)                      | `sht`              |
| [`pres_msl` 00 UTC](pres_msl_00h.png)            | `sht`              |
| [wind at 500 hPa, E part](wind_E_500hPa_00h.png) | `sht_spin1`        |
| [wind at 500 hPa, B part](wind_B_500hPa_00h.png) | `sht_spin1`        |
| [10 m wind, B part](wind_10m_B_00h.png)          | `sht_spin1`        |
| [`huss` 00 UTC](huss_00h.png)                    | `psf`              |
| [`hus` 850 hPa](hus_850hPa_00h.png)              | `psf`              |
| [`sic` 00 UTC](sic_00h.png)                      | `psf`, masked      |
| [`pr` 00 UTC](pr_00h.png)                        | `psf_conservative` |

## How it was made

- **Command:** `python -m healpix_hk27.validate --hours 0 12`.
- **Machine:** the GRID4EARTH JupyterHub (16 cores), about 15 s per spectrum.
- **Code:**
  - healpix-analyse 2026.12.3;
  - healpix-convert at commit `cce412b` (the code of the conversion);
  - ERA5 from the Copernicus Climate Data Store.

Contains modified Copernicus Climate Change Service information (2024).
