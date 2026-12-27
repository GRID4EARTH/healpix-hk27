# Changelog

## Unreleased

- `healpix_hk27.spectra`:
  - source, HEALPix, cross and residual spectra of two sets of `a_lm` on the same basis;
  - transfer and coherence;
  - a summary by band of multipoles.
- `healpix_hk27.store.TileSet`: full-sphere maps from the 768 tile stores of a HEALPix product.
- `healpix_hk27.era5.ERA5Checker`:
  - the ERA5 HK27 HEALPix fields against their ERA5 source, read with the code of the conversion;
  - scalar fields;
  - vector pairs in spin 1 (E and B).
- `python -m healpix_hk27.validate`: the check of every variable, as a report (figures, spectra, `results.json`).
- Method page and four validation notebooks: method, scalar fields, vector fields, all variables (#1).
- `ERA5Checker.means` and `Check.mean_rel_diff`: the change of the area-weighted global mean, in `results.json` as `mean_rel_diff`; the `l = 0` coefficient is not the mean of WGS84 cells (#7).
- Validation report in `docs/report` on the ERA5 HK27 week 2024-09-01 to 07: spectra of every variable, coasts, a masked-vector test, global means, daily fields, fits flagged as not converged (#13).
- `TileSet` and `ERA5Checker` read the week by default. `TileSet.time_index` finds a time on the store's axis; `ERA5Checker(grib_hours=...)` and `validate --full-day-grib` read the 24-hour GRIB files of the conversion (#13).
- `healpix_hk27.cams.CAMSChecker` and `validate --product cams`: the same check for CAMS EAC4 HK27, with a report on the week 2024-09-01 to 07 in `docs/report/cams` (#17).
