# Every variable: summary

ERA5 HK27 on HEALPix level 8 against its ERA5 source, 2024-09-03 at 00 and 12 UTC; see [the report](README.md) for the method and the reading.

- **Residual / source:** the worst value over hours and levels; the power of source − HEALPix over the power of the source, for l = 1 to 639.
- **Transfer:** the median over hours and levels, in each band of l.
- **Coherence:** the minimum over l ≤ 200, hours and levels.
- **Global mean:** the relative change of the area-weighted global mean with the largest magnitude (Gauss weights on the source, equal-area cells on HEALPix; see section 7.2 of the report). Vector pairs have none.
- Wind (`wind`, `wind_10m`) and surface stress (`surface_stress`) are vector pairs, checked in E and B.

| Variable | Method | Levels | Residual / source (worst) | Transfer l 1–50 | l 201–400 | l 401–500 | Min. coherence l ≤ 200 | Global mean, worst rel. change | Note |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `gpsm` | sht | 850hPa, 500hPa, 200hPa, 50hPa | 3.8e-09 | 1.000 | 1.000 | 1.000 | 1.0000 | -0.064 % |  |
| `o3vi` | sht |  | 5.4e-10 | 1.000 | 1.000 | 1.000 | 1.0000 | +0.018 % |  |
| `pres_msl` | sht |  | 6.6e-08 | 1.000 | 1.000 | 1.000 | 1.0000 | -0.002 % |  |
| `rho` | sht | 850hPa, 500hPa, 200hPa, 50hPa | 1.1e-08 | 1.000 | 1.000 | 1.000 | 1.0000 | +0.014 % |  |
| `ta` | sht | 850hPa, 500hPa, 200hPa, 50hPa | 1.1e-08 | 1.000 | 1.000 | 1.000 | 1.0000 | -0.013 % |  |
| `tas` | sht |  | 3.0e-09 | 1.000 | 1.000 | 1.000 | 1.0000 | -0.016 % |  |
| `ts` | sht |  | 2.8e-09 | 1.000 | 1.000 | 1.000 | 1.0000 | -0.017 % |  |
| `w` | sht | 850hPa, 500hPa, 200hPa, 50hPa | 1.6e-09 | 1.000 | 1.000 | 1.000 | 1.0000 | +14 % | mean ≈ 0: relative change meaningless |
| `surface_stress (E, B)` | sht_spin1 |  | 2.7e-09 | 1.000 | 1.000 | 1.000 | 1.0000 | – |  |
| `wind (E, B)` | sht_spin1 | 850hPa, 500hPa, 200hPa, 50hPa | 4.4e-10 | 1.000 | 1.000 | 1.000 | 1.0000 | – |  |
| `wind_10m (E, B)` | sht_spin1 |  | 7.3e-11 | 1.000 | 1.000 | 1.000 | 1.0000 | – |  |
| `cl` | psf | 850hPa, 500hPa, 200hPa, 50hPa | 2.8e-01 | 1.001 | 1.106 | 1.234 | 0.9636 | +29 % | 1 empty (zero everywhere); **mean changed** |
| `cli` | psf | 850hPa, 500hPa, 200hPa, 50hPa | 6.8e-02 | 1.003 | 1.137 | 1.303 | 0.9915 | +15 % | 1 empty (zero everywhere); **mean changed** |
| `clt` | psf |  | 5.4e-03 | 0.999 | 1.116 | 1.260 | 0.9990 | -0.03 % |  |
| `clw` | psf | 850hPa, 500hPa, 200hPa, 50hPa | 2.0e-02 | 1.007 | 1.132 | 1.280 | 0.9976 | +1.2 % | 4 empty (zero everywhere) |
| `hus` | psf | 850hPa, 500hPa, 200hPa, 50hPa | 4.6e-04 | 1.000 | 1.127 | 1.331 | 0.9993 | -0.21 % |  |
| `huss` | psf |  | 3.0e-04 | 1.000 | 1.144 | 1.340 | 0.9999 | -0.18 % |  |
| `hydro_fract_snow_box` | psf |  | 2.8e-03 | 1.000 | 0.964 | 0.907 | 0.9960 | +1 % |  |
| `hydro_wtr_rootzone_box` | psf |  | 9.3e-03 | 1.002 | 1.116 | 1.263 | 0.9979 | +0.71 % |  |
| `hydro_wtr_soil_sl_box` | psf | soil0, soil3 | 9.3e-03 | 1.002 | 1.115 | 1.258 | 0.9978 | +0.74 % |  |
| `o3` | psf | 850hPa, 500hPa, 200hPa, 50hPa | 5.9e-04 | 1.000 | 1.120 | 1.334 | 0.9997 | +0.25 % |  |
| `pheno_fract_fcp_box` | psf |  | 2.4e-03 | 0.999 | 1.013 | 1.016 | 0.9970 | +0.053 % |  |
| `pheno_lai_ta_box` | psf |  | 5.8e-03 | 1.002 | 1.111 | 1.247 | 0.9984 | +0.49 % |  |
| `qr` | psf | 850hPa, 500hPa, 200hPa, 50hPa | 4.4e-02 | 1.021 | 1.133 | 1.243 | 0.9979 | +7.3 % | 4 empty (zero everywhere); **mean changed** |
| `qs` | psf | 850hPa, 500hPa, 200hPa, 50hPa | 8.5e-03 | 1.002 | 1.128 | 1.319 | 0.9995 | +0.84 % | 2 empty (zero everywhere) |
| `sic` | psf |  | 2.6e-03 | 1.000 | 0.969 | 0.835 | 0.9864 | +0.74 % | masked 29 % |
| `sit` | psf |  | 1.0e-02 | 1.001 | 1.165 | 1.379 | 0.9995 | -0.00092 % |  |
| `sse_t_soil_sl_box` | psf | soil0, soil3 | 3.5e-03 | 1.000 | 1.161 | 1.399 | 0.9981 | -0.017 % |  |
| `to_surface` | psf |  | 6.5e-03 | 1.001 | 0.926 | 0.803 | 0.9842 | -0.011 % | masked 29 % |
| `clivi` | psf_conservative |  | 3.9e-03 | 1.001 | 1.132 | 1.325 | 0.9999 | +3.2e-06 % |  |
| `cllvi` | psf_conservative |  | 1.0e-02 | 1.001 | 1.141 | 1.329 | 0.9997 | +6.5e-06 % |  |
| `evspsbl` | psf_conservative |  | 2.8e-03 | 1.000 | 1.147 | 1.348 | 0.9998 | +1.7e-05 % |  |
| `hfls` | psf_conservative |  | 2.8e-03 | 1.000 | 1.147 | 1.348 | 0.9998 | -5.8e-06 % |  |
| `hfss` | psf_conservative |  | 5.2e-03 | 1.000 | 1.149 | 1.350 | 0.9998 | +1.5e-05 % |  |
| `hydro_drainage_box` | psf_conservative |  | 9.1e-02 | 1.046 | 1.162 | 1.190 | 0.9947 | -1e-05 % |  |
| `hydro_runoff_box` | psf_conservative |  | 7.1e-02 | 1.038 | 1.131 | 1.197 | 0.9954 | -1.4e-05 % |  |
| `hydro_weq_snow_box` | psf_conservative |  | 4.4e-03 | 0.988 | 1.085 | 1.190 | 0.9963 | +4.7e-06 % |  |
| `pr` | psf_conservative |  | 1.7e-02 | 1.004 | 1.135 | 1.279 | 0.9993 | +1.6e-05 % |  |
| `prlr` | psf_conservative |  | 1.2e-02 | 1.003 | 1.135 | 1.301 | 0.9998 | +7.8e-06 % |  |
| `prw` | psf_conservative |  | 1.3e-04 | 1.000 | 1.137 | 1.335 | 0.9999 | +3.2e-06 % |  |
| `qrvi` | psf_conservative |  | 1.3e-02 | 1.003 | 1.133 | 1.306 | 0.9999 | +1.2e-05 % |  |
| `qsvi` | psf_conservative |  | 4.5e-03 | 1.001 | 1.125 | 1.319 | 1.0000 | -1.6e-06 % |  |
| `rlds` | psf_conservative |  | 1.2e-04 | 1.000 | 1.119 | 1.332 | 0.9999 | +3.3e-06 % |  |
| `rlus` | psf_conservative |  | 5.0e-04 | 1.000 | 1.146 | 1.348 | 0.9998 | +1.2e-05 % |  |
| `rlut` | psf_conservative |  | 2.2e-04 | 1.000 | 1.114 | 1.324 | 0.9999 | +3.8e-06 % |  |
| `rsds` | psf_conservative |  | 7.2e-05 | 1.001 | 1.115 | 1.311 | 0.9999 | +8.3e-06 % |  |
| `rsdt` | psf_conservative |  | 1.3e-06 | 1.001 | 0.919 | 1.106 | -0.5127 | -5e-06 % | power only at l ≤ 6: coherence meaningless |
| `rsus` | psf_conservative |  | 3.7e-03 | 1.000 | 1.142 | 1.319 | 0.9993 | +1.8e-05 % |  |
| `rsut` | psf_conservative |  | 3.9e-04 | 1.000 | 1.118 | 1.331 | 0.9999 | +1.3e-05 % |  |
