# Report: CAMS EAC4 HK27 on HEALPix, 2024-09-01 to 07

This report checks one week of CAMS EAC4 HK27 at HEALPix level 7 against its
CAMS source. The method is that of the [ERA5 report](../README.md), which also
explains how to read the figures.

- **Data:** `s3://grid4earth/public/trials/jmdelouis-2026-12-26-cams-hk27-week/`,
  a trial, not a versioned production
  ([run](https://github.com/GRID4EARTH/project-guidelines/issues/98)). See it in
  [Gridlook](https://grid4earth.eu/gridlook-preview/#icechunk+https://data.grid4earth.eu/trials/jmdelouis-2026-12-26-cams-hk27-week/converted-mosaic/reanalysis-cams-eac4-hk27/p2026-12-01/CAMS_EAC4_HK27_20240901_20240907.icechunk/PT3H::varname=5/tas::dimIndices_time=0).
- **Source:** EAC4 on the N128 reduced Gaussian grid (about 80 km), T255.
- **Fields:** 21 variables, every 3 hours and daily; 22 of the 25 HK27 pressure
  levels. 750, 875 and 975 hPa are not in EAC4 and are empty in the stores.

## 1. Summary

| Check                                                       | Extent                                     | Result                                                          |
| ----------------------------------------------------------- | ------------------------------------------ | --------------------------------------------------------------- |
| Empty cells                                                 | every tile, time, variable and EAC4 level  | none                                                            |
| PSF fits flagged as not converged                           | every PSF variable, 3-hourly and daily     | none                                                            |
| Spectra against the source                                  | 462: 00 and 12 UTC, 850, 500, 200, 50 hPa  | none failed; see section 2                                      |
| Global mean against the source                              | every time and EAC4 level                  | within 0.4 % of the standard deviation of the field             |
| Daily mean against the mean of its 8 maps, cell by cell     | every day and EAC4 level                   | rms difference below 0.5 % of the standard deviation            |

Points to watch:

- the PSF fields are **sharper** than the source, so their local peaks can
  exceed the source maximum (section 3);
- in a few cells, the daily mean of ozone near the surface is not the mean of
  the 3-hourly fields (section 4).

## 2. Spectra

| Method             | Spectra | Variables                                       | Transfer (median), `l` 1–50 / 101–150 / 151–200 / 201–255 |
| ------------------ | ------: | ----------------------------------------------- | --------------------------------------------------------- |
| `sht`              |     154 | `tas`, `pres_msl`, `o3vi`, `ta`, `rho`          | 1.000 / 1.000 / 1.000 / 1.000                             |
| `sht_spin1`        |      28 | 10 m wind (E and B)                             | 1.000 / 1.000 / 1.000 / 1.000                             |
| `psf`              |     266 | `huss`, `hus`, `o3`, the 10 aerosol optical depths | 1.001 / 1.063 / 1.097 / 1.062                          |
| `psf_conservative` |      14 | `prw`                                           | 1.001 / 1.063 / 1.093 / 1.057                             |

![Median transfer and coherence by method](figures/transfer_by_method.png)

- The harmonic fields are the CAMS fields up to T255: the residual is at most
  5e-9 of the power of the source.
- The PSF fields keep the large scales and sharpen the small ones by 6 to 10 %,
  as for ERA5 but less. The residual is at most 3e-4 of the power of the source.
- The coherence stays above 0.99 up to `l = 100`. It falls at `l > 150` for
  `hus` and `o3` in the stratosphere (0.51 at worst, `hus` at 50 hPa), where
  these fields are smooth: these scales hold about 1e-5 of their power.

| [`hus` at 850 hPa](figures/hus_850hPa_00h.png) | [`aod550`](figures/aod550_00h.png) | [`prw`](figures/prw_00h.png) |
| ---------------------------------------------- | ---------------------------------- | ---------------------------- |
| ![hus](figures/hus_850hPa_00h.png)             | ![aod550](figures/aod550_00h.png)  | ![prw](figures/prw_00h.png)  |

[Every variable](variables.md).

## 3. Peaks of the aerosols and of ozone

The largest value of the HEALPix map against that of the source, over the 56
times:

| Field             | Ratio, median | Ratio, worst | Source → HEALPix, there |
| ----------------- | ------------: | -----------: | ----------------------- |
| `aod469`          |          1.03 |         1.12 | 4.84 → 5.45             |
| `aod550`          |          1.03 |         1.13 | 3.99 → 4.48             |
| `aod670`          |          1.04 |         1.13 | 3.01 → 3.39             |
| `aod865`          |          1.04 |         1.14 | 3.14 → 3.59             |
| `aod1240`         |          1.05 |         1.14 | 3.17 → 3.62             |
| `bcaod550`        |          1.05 |         1.20 | 0.716 → 0.858           |
| `duaod550`        |          1.05 |         1.14 | 2.84 → 3.25             |
| `omaod550`        |          1.03 |         1.09 | 5.20 → 5.67             |
| `ssaod550`        |          1.03 |         1.12 | 0.665 → 0.744           |
| `suaod550`        |          1.10 |         1.17 | 2.13 → 2.49             |
| `o3` at 900 hPa   |          1.07 |         1.25 | 4.85e-7 → 6.07e-7       |

At most 11 cells of 196 608 are above the source maximum, and what they hold
above it is less than 3e-4 of the global mean. This is the deconvolution of the
PSF, not a gain or loss of mass. To compare maxima with CAMS, smooth the
HEALPix field first.

## 4. Daily means

The daily mean is resampled from the mean of the 8 source fields. The fits
have bounds, so the result is not exactly the mean of the 8 maps. The largest
rms difference is 0.47 % of the standard deviation (`o3` at 950 hPa). There,
494 of 1.4 million cell-days differ by more than 10 % of it. For the aerosols,
at most 76 do; for the harmonic fields, none.

## 5. Limits

- One week of one season. The spectra use two times a day and four levels.
- The source fields are compared after the reading by the code of the
  conversion: an error in that reading would not show here.
- The PSF fits were not solved again in double precision, as none was flagged.

## How it was made

healpix-convert `56e4153`, with the GRIB files of the conversion:

```bash
python -m healpix_hk27.validate --product cams --date 2024-09-01 --hours 0 12 --grib-dir GRIB/20240901 --out RUN/2024-09-01   # each day
python docs/report/scripts/cams_week.py GRIB 0 1 RUN/week0.json
python docs/report/scripts/cams_peaks.py GRIB docs/report/cams/data/peaks.json
python docs/report/scripts/cams_report.py RUN docs/report/cams
```

Results: [`results/`](results) (spectra, one file per day) and [`data/`](data)
(means, daily fields, peaks).

Contains modified Copernicus Atmosphere Monitoring Service information (2024).
