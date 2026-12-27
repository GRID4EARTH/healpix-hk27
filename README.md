# healpix-hk27

Tools and validation for the **HK27 data on HEALPix** produced by GRID4EARTH.

The first product is **ERA5 at HEALPix level 8**: `nside` 256, about 25 km
cells, cell centres at the WGS84 geodetic latitude. It holds about 60
variables, hourly and daily, on 25 pressure levels.

The second is **CAMS EAC4 at HEALPix level 7** (about 50 km cells): 21
variables, aerosols and ozone included, every 3 hours and daily.

This package lets a user of these data check, variable by variable, how the
HEALPix fields compare with the ERA5 fields they were made from.

- [`docs/method.md`](docs/method.md) explains the method and how to read its
  figures.
- [`docs/report`](docs/report) gives the results for the week 2024-09-01 to 07: a
  [table of every variable](docs/report/variables.md), the coasts, masked
  vectors, the global means and the daily fields.
- [`docs/report/cams`](docs/report/cams) gives the results for CAMS, for the same
  week.
- The [notebooks](notebooks) run the checks.

## Viewing the data

The ERA5 HK27 week (2024-09-01 to 07, hourly fields) opens in **Gridlook**, a web
viewer for HEALPix data:

<https://grid4earth.eu/gridlook-preview/#icechunk+https://data.grid4earth.eu/trials/jmdelouis-2026-12-22-era5-hk27-week/converted-mosaic/reanalysis-era5-hk27/p2026-12-01/ERA5_HK27_20240901_20240907.icechunk/PT1H>

- Gridlook reads the global mosaic of the trial, which holds HEALPix levels
  3 to 8.
- Pick the variable and the level in the menu.
- The mosaic is a trial under `public/trials/`, not a versioned production:
  its address may change.

## What is checked

For each variable, the source field and the HEALPix map are expanded on the
same spherical harmonic basis (to `l = 639`, the ERA5 truncation). Four
spectra are compared:

- the source spectrum;
- the HEALPix spectrum;
- their **cross-spectrum**;
- the spectrum of the **residual** source − HEALPix.

These give, scale by scale, what is kept (**transfer**), what is lost or
added (**residual**), and whether the differences are a mere smoothing
(**coherence**). Wind and surface stress are checked as vectors, in spin 1
(E and B parts).

## Notebooks

The notebooks have no outputs. To read the results without running them, open
the [report](docs/report).

| Notebook                                                     | What it shows                                                                      | Needs                                                                                      |
| ------------------------------------------------------------ | ---------------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------ |
| [`01-method.ipynb`](notebooks/01-method.ipynb)               | the four spectra on synthetic fields: an exact copy, a smoothed copy, a noisy copy | `pip install "healpix-hk27[sht]"`, any machine                                             |
| [`02-scalar-field.ipynb`](notebooks/02-scalar-field.ipynb)   | ERA5 `tas`, `hus` and `pr`: HEALPix against the source                             | the `era5` extra, ERA5 GRIB files (CDS account)                                            |
| [`03-vector-field.ipynb`](notebooks/03-vector-field.ipynb)   | the 10 m wind and the 500 hPa wind, E and B                                        | as above                                                                                   |
| [`04-all-variables.ipynb`](notebooks/04-all-variables.ipynb) | the results for every variable, by resampling method                               | a report from `healpix_hk27.validate` (the one in [`docs/report`](docs/report) by default) |

## Installation

```bash
# the spectra only
pip install "healpix-hk27[sht] @ git+https://github.com/GRID4EARTH/healpix-hk27"
# the full check against ERA5
pip install torch --index-url https://download.pytorch.org/whl/cpu
pip install "healpix-hk27[era5] @ git+https://github.com/GRID4EARTH/healpix-hk27"
```

The `era5` extra reads the ERA5 source with the same code as the conversion
(healpix-convert, at the commit used for the trial). The GRIB files come from
the Copernicus Climate Data Store: you need a CDS account and a
`~/.cdsapirc`.

## Running the check on every variable

```bash
python -m healpix_hk27.validate --date 2024-09-01 --hours 0 12 --grib-dir grib --out report --download
```

The command writes, for each variable, level and hour:

- one figure (`KEY.png`);
- the spectra (`KEY.npz`);
- one entry in `results.json`.

On a 16-core machine it takes about 15 s per field.

For CAMS, install the `cams` extra instead of `era5` and add `--product cams`.

## Data and licence

- The code is under the Apache License 2.0.
- ERA5 is produced by ECMWF for the Copernicus Climate Change Service (C3S),
  under the
  [Licence to use Copernicus Products](https://cds.climate.copernicus.eu/licences/licence-to-use-copernicus-products).
  The HEALPix fields and the figures in this repository contain modified
  Copernicus Climate Change Service information (2024).
- The HEALPix ERA5 stores checked here are a **trial**, for 2024-09-01 to 07, under
  `s3://grid4earth/public/trials/`; they are not a versioned production.
