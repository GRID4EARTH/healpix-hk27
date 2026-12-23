# Every variable: summary

ERA5 HK27 on HEALPix level 8 against its ERA5 source, 2024-09-01 to 07 at 00 and 12 UTC (14 times); see [the report](README.md) for the method and the reading.

- **Residual / source:** the worst value over times and levels; the power of source − HEALPix over the power of the source, for l = 1 to 639.
- **Transfer:** the median over times and levels, in each band of l.
- **Coherence:** the minimum over l ≤ 200, times and levels.
- **Global mean:** the relative change of the area-weighted global mean with the largest magnitude (Gauss weights on the source, equal-area cells on HEALPix; see section 7.2 of the report). Vector pairs have none.
- Wind (`wind`, `wind_10m`) and surface stress (`surface_stress`) are vector pairs, checked in E and B.

| Variable | Method | Levels | Residual / source (worst) | Transfer l 1–50 | l 201–400 | l 401–500 | Min. coherence l ≤ 200 | Global mean, worst rel. change | Note |
| --- | --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | --- |
| `gpsm` | sht | 850hPa, 500hPa, 200hPa, 50hPa | 3.8e-09 | 1.000 | 1.000 | 1.000 | 1.0000 | -0.066 % |  |
| `o3vi` | sht |  | 5.7e-10 | 1.000 | 1.000 | 1.000 | 1.0000 | +0.018 % |  |
| `pres_msl` | sht |  | 6.6e-08 | 1.000 | 1.000 | 1.000 | 1.0000 | -0.0022 % |  |
| `rho` | sht | 850hPa, 500hPa, 200hPa, 50hPa | 1.1e-08 | 1.000 | 1.000 | 1.000 | 1.0000 | +0.015 % |  |
| `ta` | sht | 850hPa, 500hPa, 200hPa, 50hPa | 1.1e-08 | 1.000 | 1.000 | 1.000 | 1.0000 | -0.014 % |  |
| `tas` | sht |  | 3.1e-09 | 1.000 | 1.000 | 1.000 | 1.0000 | -0.016 % |  |
| `ts` | sht |  | 2.8e-09 | 1.000 | 1.000 | 1.000 | 1.0000 | -0.017 % |  |
| `w` | sht | 850hPa, 500hPa, 200hPa, 50hPa | 1.7e-09 | 1.000 | 1.000 | 1.000 | 1.0000 | +55 % | mean ≈ 0: relative change meaningless |
| `surface_stress (E, B)` | sht_spin1 |  | 2.9e-09 | 1.000 | 1.000 | 1.000 | 1.0000 | – |  |
| `wind (E, B)` | sht_spin1 | 850hPa, 500hPa, 200hPa, 50hPa | 4.5e-10 | 1.000 | 1.000 | 1.000 | 1.0000 | – |  |
| `wind_10m (E, B)` | sht_spin1 |  | 8.8e-11 | 1.000 | 1.000 | 1.000 | 1.0000 | – |  |
| `clt` | psf |  | 5.4e-03 | 0.999 | 1.114 | 1.255 | 0.9990 | -0.053 % |  |
| `hus` | psf | 850hPa, 500hPa, 200hPa, 50hPa | 4.9e-04 | 1.000 | 1.128 | 1.330 | 0.9984 | -0.22 % |  |
| `huss` | psf |  | 3.2e-04 | 1.000 | 1.144 | 1.338 | 0.9998 | -0.18 % |  |
| `hydro_fract_snow_box` | psf |  | 2.8e-03 | 1.000 | 0.964 | 0.907 | 0.9959 | +1 % |  |
| `hydro_wtr_rootzone_box` | psf |  | 9.3e-03 | 1.002 | 1.116 | 1.263 | 0.9979 | +0.71 % |  |
| `hydro_wtr_soil_sl_box` | psf | soil0, soil3 | 9.3e-03 | 1.002 | 1.115 | 1.258 | 0.9978 | +0.75 % |  |
| `o3` | psf | 850hPa, 500hPa, 200hPa, 50hPa | 6.6e-04 | 1.000 | 1.120 | 1.332 | 0.9996 | +0.26 % |  |
| `pheno_fract_fcp_box` | psf |  | 2.4e-03 | 0.999 | 1.013 | 1.016 | 0.9970 | +0.053 % |  |
| `pheno_lai_ta_box` | psf |  | 5.8e-03 | 1.002 | 1.111 | 1.247 | 0.9984 | +0.49 % |  |
| `sic` | psf |  | 2.6e-03 | 1.000 | 0.967 | 0.835 | 0.9853 | +0.75 % | masked 29 % |
| `sit` | psf |  | 3.2e-03 | 1.000 | 1.151 | 1.347 | 0.9996 | -0.001 % |  |
| `sse_t_soil_sl_box` | psf | soil0, soil3 | 3.7e-04 | 1.000 | 1.150 | 1.354 | 0.9997 | -0.017 % |  |
| `to_surface` | psf |  | 6.5e-03 | 1.001 | 0.926 | 0.803 | 0.9842 | -0.011 % | masked 29 % |
| `cl` | psf_scale | 850hPa, 500hPa, 200hPa, 50hPa | 1.6e-01 | 0.996 | 1.106 | 1.233 | 0.9636 | -6.2e-05 % | 8 empty (zero everywhere) |
| `cli` | psf_scale | 850hPa, 500hPa, 200hPa, 50hPa | 1.4e-01 | 0.994 | 1.126 | 1.294 | 0.9851 | +2.4e-05 % | 8 empty (zero everywhere) |
| `clw` | psf_scale | 850hPa, 500hPa, 200hPa, 50hPa | 1.9e-02 | 0.997 | 1.122 | 1.270 | 0.9945 | +2.2e-05 % | 28 empty (zero everywhere) |
| `qr` | psf_scale | 850hPa, 500hPa, 200hPa, 50hPa | 6.3e-02 | 0.997 | 1.123 | 1.276 | 0.9952 | +2.5e-05 % | 28 empty (zero everywhere) |
| `qs` | psf_scale | 850hPa, 500hPa, 200hPa, 50hPa | 4.6e-02 | 1.002 | 1.126 | 1.317 | 0.9839 | +2e-05 % | 12 empty (zero everywhere) |
| `clivi` | psf_conservative |  | 4.6e-03 | 1.001 | 1.130 | 1.323 | 0.9998 | +2e-05 % |  |
| `cllvi` | psf_conservative |  | 1.1e-02 | 1.001 | 1.142 | 1.331 | 0.9997 | +2.2e-05 % |  |
| `evspsbl` | psf_conservative |  | 3.1e-03 | 1.000 | 1.147 | 1.346 | 0.9998 | +2.4e-05 % |  |
| `hfls` | psf_conservative |  | 3.1e-03 | 1.000 | 1.147 | 1.346 | 0.9998 | +1.7e-05 % |  |
| `hfss` | psf_conservative |  | 5.7e-03 | 1.000 | 1.149 | 1.350 | 0.9998 | -2e-05 % |  |
| `hydro_drainage_box` | psf_conservative |  | 9.1e-02 | 1.034 | 1.155 | 1.191 | 0.9901 | +1.4e-05 % |  |
| `hydro_runoff_box` | psf_conservative |  | 7.5e-02 | 1.041 | 1.133 | 1.185 | 0.9929 | +2.7e-05 % |  |
| `hydro_weq_snow_box` | psf_conservative |  | 4.4e-03 | 0.988 | 1.085 | 1.190 | 0.9963 | +1.9e-05 % |  |
| `pr` | psf_conservative |  | 2.1e-02 | 1.004 | 1.137 | 1.270 | 0.9988 | +2.1e-05 % |  |
| `prlr` | psf_conservative |  | 1.5e-02 | 1.002 | 1.136 | 1.298 | 0.9997 | +1.7e-05 % |  |
| `prw` | psf_conservative |  | 1.4e-04 | 1.000 | 1.137 | 1.334 | 0.9998 | +1.5e-05 % |  |
| `qrvi` | psf_conservative |  | 1.4e-02 | 1.003 | 1.134 | 1.307 | 0.9999 | +1.7e-05 % |  |
| `qsvi` | psf_conservative |  | 6.0e-03 | 1.002 | 1.128 | 1.324 | 0.9999 | +2.1e-05 % |  |
| `rlds` | psf_conservative |  | 1.2e-04 | 1.000 | 1.119 | 1.333 | 0.9998 | +1.7e-05 % |  |
| `rlus` | psf_conservative |  | 5.0e-04 | 1.000 | 1.146 | 1.348 | 0.9998 | +1.6e-05 % |  |
| `rlut` | psf_conservative |  | 2.2e-04 | 1.000 | 1.114 | 1.326 | 0.9999 | +1.6e-05 % |  |
| `rsds` | psf_conservative |  | 8.2e-05 | 1.001 | 1.115 | 1.309 | 0.9999 | +2.2e-05 % |  |
| `rsdt` | psf_conservative |  | 1.4e-06 | 1.001 | 0.912 | 1.129 | -0.6122 | +2.4e-05 % | power only at l ≤ 6: coherence meaningless |
| `rsus` | psf_conservative |  | 4.1e-03 | 1.000 | 1.140 | 1.323 | 0.9992 | +2.7e-05 % |  |
| `rsut` | psf_conservative |  | 3.9e-04 | 1.000 | 1.117 | 1.333 | 0.9999 | +1.9e-05 % |  |
