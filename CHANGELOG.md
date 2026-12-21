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
- The notebooks run on the JupyterHub, with outputs, in `docs/report/notebooks`; a Gridlook link to the trial (#3).
- `ERA5Checker.means` and `Check.mean_rel_diff`: the change of the area-weighted global mean, in `results.json` as `mean_rel_diff`; the `l = 0` coefficient is not the mean of WGS84 cells (#7).
- Report: snow water is not biased; bounded fits not reproducible with healpix-resample 2026.12.1; damping and conservative tests; action plan (#7).
- Report: the trial's bounded fields are `lam = 0.03` fits from the retry of healpix-convert `b069176` (#11), not a healpix-resample regression; section 7.4 and the action plan corrected (#9).
- Full validation report in `docs/report`: a table of every variable, figures per conversion method, the coasts of the masked fields, a masked-vector test of the PSF resampler, and the critical cases (#5).
