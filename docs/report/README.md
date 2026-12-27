# Report: ERA5 HK27 on HEALPix, 2024-09-01 to 07

This report checks one week of ERA5 HK27 at HEALPix level 8 against its ERA5
source. It answers four questions for the users of these data:

1. Does each HEALPix field carry the information of its ERA5 source, at every
   scale? (Sections 2 to 4, one per conversion method.)
2. Is the conversion right near the coasts, where masked fields (sea surface
   temperature, sea ice) stop? (Section 5.)
3. What does the PSF resampler do with a masked vector field, such as an
   ocean current? (Section 6, a test where the exact answer is known.)
4. Are the global means kept, and do the daily fields agree with the hourly
   ones? (Section 7.)

The same checks for CAMS are in [`cams/`](cams/README.md).

Section 8 gives the limits of this report. The table of
[every variable](variables.md) gives the numbers for each one.

- **Data:** `s3://grid4earth/public/trials/jmdelouis-2026-12-22-era5-hk27-week/`,
  a trial, not a versioned production. See the hourly fields in
  [Gridlook](https://grid4earth.eu/gridlook-preview/#icechunk+https://data.grid4earth.eu/trials/jmdelouis-2026-12-22-era5-hk27-week/converted-mosaic/reanalysis-era5-hk27/p2026-12-01/ERA5_HK27_20240901_20240907.icechunk/PT1H).
- **Times:** the seven days, at 00 and 12 UTC.
- **Levels:** pressure levels 850, 500, 200 and 50 hPa; soil layers 1 and 4.
- **Size:** 1302 spectra, none failed.
  - 1134 are of scalar fields.
  - 168 are of vector pairs, each with an E and a B part.
  - 84 are of hydrometeor fields that are zero everywhere, in ERA5 and on
    HEALPix alike. They have no curve.
- **Method:** [`docs/method.md`](../method.md).
- **Files:**
  - every number of the spectra, one file per day: [`results/`](results);
  - the per-variable table: [`variables.md`](variables.md);
  - the notebooks: [`notebooks/`](../../notebooks);
  - the scripts of sections 5 to 7: [`scripts/`](scripts), and their
    results: [`data/`](data).

## 1. Summary

| Method             | What it is                                       | Fields checked                                                               | Result                                                                                                  |
| ------------------ | ------------------------------------------------ | ---------------------------------------------------------------------------- | ------------------------------------------------------------------------------------------------------- |
| `sht`              | spherical harmonic transform, scalar             | 280 spectra: temperature, pressure, geopotential, `w`, density, ozone column | **Exact.** Residual ≤ 7e-8 of the source power, at every scale.                                         |
| `sht_spin1`        | spin-1 transform, vectors                        | 168 spectra (E and B): wind at 4 levels, 10 m wind, surface stress           | **Exact,** in E and B. Residual ≤ 3e-9.                                                                 |
| `psf`              | point-spread-function fit, optionally bounded    | 294 spectra: humidity, cloud cover, soil, sea ice, SST                       | **Same large scales, sharpened small scales.** Median transfer 1.02 at `l` 51–200, 1.33 at `l` 401–500. |
| `psf_scale`        | bounded PSF fit, scaled to the exact global mean | 280 spectra (84 of empty fields): `cl`, `cli`, `clw`, `qr`, `qs`             | As `psf`; global means kept to 1e-6.                                                                    |
| `psf_conservative` | PSF fit that keeps the integral                  | 280 spectra: precipitation, fluxes, radiation, runoff, snow                  | As `psf`; global means kept to 3e-7.                                                                    |

![Median transfer and coherence by method](figures/transfer_by_method.png)

The medians leave out the masked and the empty fields, and `rsdt`
(section 7.4).

**In short:**

- The harmonic fields are the ERA5 fields, exactly, up to their truncation
  (`l = 639`).
- The PSF fields keep every scale above about 200 km and **sharpen** the
  smaller ones. This is what the PSF is for: it inverts the smoothing of its
  kernel, so it gives back small-scale structure that a simple interpolation
  smooths away. It is not an error of the conversion (section 4).
- At the coasts, masked fields are solved correctly (section 5).
- The global means of the hydrometeors are kept to 1e-6 at all 25 levels
  (section 7.1).
- Points to watch:
  - in a single cell, the daily mean of a bounded field (clouds,
    precipitation, runoff) is not exactly the mean of its 24 hourly fields
    (section 7.2);
  - some fits of the clouds and hydrometeors carry
    `resampling:converged = false`. Solving them again in double precision
    changes the values by about 1e-4 or less, except in a few cells (section 7.3).

## How to read the figures

The figure of one field has two panels.

- **Top:** three power spectra against the multipole `l` (scale ≈ 20 000 km /
  `l`):
  - the source spectrum (ERA5);
  - the cross spectrum of the source and the HEALPix field;
  - the residual spectrum (source − HEALPix).
- **Bottom:**
  - **transfer** = cross / source. 1 means the scale is kept, above 1 that it
    is amplified;
  - **coherence** = cross / √(source × HEALPix). 1 means the HEALPix field is
    the source at that scale, up to a factor. Below 1 means part of it is
    unrelated to the source;
  - **residual / source.**

A sharpened field has a transfer above 1 and a coherence close to 1. A noisy
field has a coherence below 1.

## 2. `sht`: scalar fields by harmonic transform

The source field is analysed on its reduced Gaussian grid (N320) and
synthesised at the HEALPix cell centres. Nothing is lost: the residual stays at
rounding level at every scale, level and time.

| [`tas`, 00 UTC](figures/tas_00h.png) | [`pres_msl`, 00 UTC](figures/pres_msl_00h.png) |
| ------------------------------------ | ---------------------------------------------- |
| ![tas](figures/tas_00h.png)          | ![pres_msl](figures/pres_msl_00h.png)          |

This also checks the geometry of the product: the rings, the WGS84 latitudes,
and the order of the cells.

## 3. `sht_spin1`: vector fields by spin-1 transform

The wind and the surface stress are transformed as vectors, not as two
scalars. Their E part (divergent) and B part (rotational) are both exact, at
every level. This checks the east/north frame of the vector components on
HEALPix.

| [wind at 500 hPa, E](figures/wind_E_500hPa_00h.png) | [wind at 500 hPa, B](figures/wind_B_500hPa_00h.png) | [10 m wind, B](figures/wind_10m_B_00h.png) |
| --------------------------------------------------- | --------------------------------------------------- | ------------------------------------------ |
| ![E](figures/wind_E_500hPa_00h.png)                 | ![B](figures/wind_B_500hPa_00h.png)                 | ![10 m B](figures/wind_10m_B_00h.png)      |

## 4. `psf`, `psf_scale` and `psf_conservative`: the PSF sharpens the field

The PSF resampler finds the cell values `x` whose kernel-smoothed image `G x`
best matches the source samples `y`. The N320 grid has 542 080 points, and
HEALPix level 8 has 786 432 cells. The fit has more unknowns than data, and
inverts the smoothing of `G`. The result is a deconvolved field: sharper than
the source at the scale of the cells. All the fits of the week use the damping
`lam = 0.03`, recorded in the attribute `resampling:lam` of each array.

### 4.1 The spectra show sharpening, not noise

| [`hus` at 850 hPa](figures/hus_850hPa_00h.png) | [`cl` at 500 hPa](figures/cl_500hPa_00h.png) | [`pr`, conservative](figures/pr_00h.png) |
| ---------------------------------------------- | -------------------------------------------- | ---------------------------------------- |
| ![hus](figures/hus_850hPa_00h.png)             | ![cl](figures/cl_500hPa_00h.png)             | ![pr](figures/pr_00h.png)                |

- At `l ≤ 50`, the median transfer is 1.00; at `l` 51–200, 1.02.
- At `l` 401–500, it rises to 1.28 (`psf_scale`) to 1.33 (`psf`): the small
  scales are amplified.
- The coherence stays high: its median over the fields of the lowest value in
  the band is 0.97 to 0.98 at `l` 401–500, and about 0.90 beyond `l = 500`.
  What is added is the source's own structure, sharpened.

For users this means:

- means over a few cells, or over regions, are as reliable as ERA5 itself;
- single cells carry more small-scale variance than ERA5. Do not read a
  sharper front or a narrower maximum as information that ERA5 did not have;
- spectra of PSF fields beyond `l ≈ 300` describe the PSF, not the
  atmosphere.

### 4.2 The fit itself is right

The added structure is expected, so a spectrum cannot prove that the fit is
right. The check is the fit itself: take the cells of the product, apply the
kernel of the conversion to them, and compare with the source at the source
points. Beyond 400 km from the coast, the sea surface temperature (section 5)
is matched to 2e-4 of its standard deviation in the median, and to 3e-3 at the
99th percentile.

Converting the sea surface temperature and the sea ice of 2024-09-01 00 UTC
again gives the values of the store, with no difference at all.

## 5. Coasts: masked fields

The sea surface temperature (`to_surface`) and sea ice (`sic`) exist only over
the ocean, about 71 % of the source points. The conversion leaves out the
masked points, and a cell gets a value only if at least half of its kernel
weight is on valid points (`min_valid_weight = 0.5`). The figure shows the
statistics against the distance from the cell centre to the coast (negative
on land), for 2024-09-01 00 UTC.

![Coast statistics](figures/coast_era5.png)

- **a. Coverage.**
  - Ocean cells 0–25 km from land: 90.5 % have a value. Beyond 25 km: 100 %.
  - Land cells 0–25 km from the sea: 11 % have a value. Beyond 25 km on land:
    none. The coast moves by at most one cell, and the global ocean fraction is
    the same as in ERA5 (71.1 % against 71.0 %).
- **b. Fit check** (section 4.2): the 99th percentile of the SST residual is
  9e-3 of the standard deviation at 50–100 km from the coast, and falls to
  3e-3 beyond 400 km. At 25–50 km it is 0.03: some cells that the solve used
  are then removed by the coverage threshold, so the kernels of the points
  next to them lose part of their weight.
- **c. Cell − nearest source point:** 0.011 of the standard deviation in the
  median at the coast, against 0.003 beyond 400 km. The cell is a fit, not a
  copy of its nearest point, and the field changes faster near the coast.
- **d. Values outside the local source range:** this is the sharpening seen
  on a map.
  - For SST, 42 % of the ocean cells 0–25 km from the coast, and 16 % of those
    beyond 400 km, are outside the minimum–maximum of the source points within
    50 km.
  - The excess is small: 0.11 of the standard deviation at the 99th
    percentile at the coast, 0.03 beyond 400 km.
  - Sea ice is bounded to [0, 1], so its range is cut at the bounds, and only
    0.3–2 % of its cells are outside the local range.

**Conclusion:** the conversion of the masked fields is right up to the
coast. At the coast, the published cells lose one cell of ocean (10 % of the
first 25 km), and gain one cell of land (11 % of the first 25 km).

## 6. Masked vectors: a synthetic ocean current

The conversion transforms its vector fields (wind, stress) with `sht_spin1`, which
needs a field everywhere. An ocean current exists only on the ocean, so a
spectral transform cannot be used without filling the land. The PSF resampler
has a vector mode, `PSFResampler.resample_vector`, made for this case. Its
result is checked here against a field whose exact value at every cell is
known.

- **Field:** a random, mostly rotational current (B power 20 times the E
  power), with a flat spectrum up to `l ≈ 60` and `l^-4` beyond, cut at
  `l = 639`. The rms speed is 0.3 m/s.
- **Source:** a regular 0.25° grid (1 036 800 points), masked by a real
  coastline (`global-land-mask`).
- **Target:** HEALPix level 8, WGS84. The truth at each cell centre comes from
  the exact spin-1 synthesis.
- **Methods compared:**
  - the vector PSF (`resample_vector`), with no damping (`lam = 0`);
  - the PSF of the two components as scalars, `lam = 0`;
  - the vector PSF with a small damping, `lam = 0.01`;
  - for reference, the spin-1 transform of the field with zeros on land.
- **Code:** healpix-resample 2026.12.1, healpix-analyse 2026.12.3;
  [`scripts/currents.py`](scripts/currents.py). This test does not use the
  ERA5 data.

### 6.1 At the coast

![Currents by distance to the coast](figures/currents_coast.png)

- **Coverage:** 78.5 % of the ocean cells 0–25 km from land get a value, and
  24 % of the land cells 0–25 km from the sea. No cell further inland gets a
  value.
- **The spectral transform fails at the coast:** zeros on land are a step,
  and its error is 0.41 of the rms speed in the first 25 km. It is 0.1 at
  25–50 km, and 0.005 far from land.
- **The PSF handles the coast:**
  - with `lam = 0`, the error is 0.34 in the first 25 km, against 0.2 in the
    open ocean;
  - with `lam = 0.01`, it is 0.08 in the first 25 km and 0.07 in the open
    ocean. The coast barely shows.
- The vector and the per-component PSF have the same error to 1 %. The
  vector mode also returns the radial part that it removed: its rms is 0.7 %
  of the rms speed.

![Currents off Norway](figures/currents_map_norway.png)

### 6.2 Away from the coast: damping matters

With `lam = 0`, the error stays near 0.2 of the rms speed even far from land.
It depends on latitude, and jumps at 41.8°, the edge of the HEALPix polar
caps.

![Error by latitude](figures/psf_latitude.png)

![The North Pacific across 41.8° N](figures/currents_map_pacific.png)

- **What it is:** stripes along the HEALPix rings, strongest in the polar caps.
  Without damping, the conjugate gradient stops at its limit of 100 iterations
  without reaching its tolerance. The directions it has not resolved are those
  the data do not constrain, which are the stripes.
- **Damping removes it:** with `lam = 0.01`, the gradient converges in about
  50 iterations, the error drops to 0.07–0.08 and is flat in latitude.
  - What remains is the difference between a cell value and a point value; it
    shrinks to 0.055 with `lam = 0.1`.
- **On the ERA5 grid:** the same test, with a synthetic scalar on the N320
  points and the PSF plan of the conversion (right panel), shows the same
  pattern.
  - With `lam = 0`: 0.1–0.2 below 55°, rising to 0.6 at 85–88° and 1.1 at the
    pole.
  - With `lam = 0.01`: 0.08–0.10 everywhere.
- **In the real ERA5 fields** the effect is far smaller, because they have
  little power at small scales: for `hus` at 850 hPa, the difference between
  the PSF field and the exact harmonic synthesis is 5 % of its standard
  deviation in the tropics and 0.3 % at the poles. The synthetic field has much
  more small-scale power than ERA5. It is a stress test.

![Spin-1 spectra of the currents](figures/currents_spectra.png)

- **Spectra:** the transfer of the PSF rises to 1.12 (E) and 1.55 (B) at
  `l` 500–640, as for the ERA5 fields. This is the sharpening, and the damped
  PSF (`lam = 0.01`) keeps it: its transfer is the same.
- What the damping removes is the part unrelated to the field: the residual is
  2 to 20 times lower at every scale. Beyond `l ≈ 200`, the residual of every
  method grows, because the 0.25° source does not resolve these scales near the
  equator.

**Conclusions for masked vectors:**

- `resample_vector` is the right tool for currents: it keeps the coast
  without the ringing of a spectral transform, and it gives the same answer as
  the component PSF while also guaranteeing a field tangent to the sphere.
- Use a small damping (`lam` of 1e-3 to 1e-2). It keeps the sharpening, makes
  the fit converge, and removes the stripes that the undamped fit leaves,
  mostly in the polar caps. The ERA5 week uses `lam = 0.03` for all its PSF
  fits.

## 7. Means, daily fields and special cases

### 7.1 Global means

The means are area-weighted: Gauss weights on the source, the plain mean of
the equal-area cells on HEALPix. The `l = 0` coefficient of a ring analysis at
WGS84 latitudes is not this mean, and is not used here.

| Method             | Largest relative change of the global mean, 14 times |
| ------------------ | ---------------------------------------------------: |
| `psf_conservative` |                                                 3e-7 |
| `psf_scale`        |                                                 1e-6 |
| `sht`              |                           7e-4 (`w` left out, § 7.4) |
| `psf`              |                                                 1e-2 |

- **Hydrometeors** (`psf_scale`): `cl`, `cli`, `clw`, `qr` and `qs` were
  checked at the 25 pressure levels, 1750 fields. The 1240 fields that are not
  empty keep their mean to 1e-6 (median below 1e-7). The 510 fields that are zero in
  ERA5 are zero on HEALPix. ([`data/hydrometeor_means.json`](data/hydrometeor_means.json))
- **`psf`, not conservative:** the fields found mostly at high latitudes
  change by +0.5 to +1 %: snow fraction +1.0 %, soil water and sea ice
  +0.75 %, leaf area index +0.5 %. This is expected, and not a defect. The
  conversion places the ERA5 latitudes on the WGS84 ellipsoid, where a cap
  poleward of 60° covers 0.73 % more of the surface than on a sphere. A field
  that keeps its values at each latitude weighs 0.7 % more there. The humidity
  (`hus`, `huss`), mostly tropical, changes by −0.2 % for the same reason.

### 7.2 Daily means against hourly fields

Each daily field (`P1D`) covers the day from 00 to 24 UTC. It was compared with
the mean of its 24 hourly fields, on 12 tiles, for the 50 variables that have
both ([`data/daily.json`](data/daily.json)). The masks are the same everywhere.

- **34 variables are values at the hour:** their day has the stamps 00 to 23.
  All seven days are compared.
- **16 variables are means over the hour that ends at the stamp** (rain,
  evaporation, heat and radiation fluxes, surface stress, runoff): their day has
  the stamps 01 to 24. The hour 24 of the last day is not in the hourly fields
  of this week, so six days are compared.

The result:

- **The fits without active bounds agree:** for 28 variables, the difference
  is 3e-6 of the field or less (rms). For 7 more (humidity, soil water,
  radiation), it is 6e-4 or less.
- **The bounded fits differ in single cells.** The daily field is one fit of
  the daily mean of ERA5. The bounds (no negative rain, cloud cover of at
  most 1) act on fewer cells there than hour by hour.

| Variable                                 | Daily − mean of the hours, rms / rms of the field |
| ---------------------------------------- | ------------------------------------------------: |
| `hydro_runoff_box`, `hydro_drainage_box` |                                        13 %, 10 % |
| `clw`, `cl`                              |                                      5.9 %, 4.7 % |
| `prlr`, `pr`                             |                                      3.2 %, 2.6 % |
| `qr`, `qrvi`, `cllvi`                    |                               3.1 %, 2.6 %, 2.1 % |
| `cli`, `clt`, `qs`                       |                               1.8 %, 1.7 %, 1.1 % |
| `qsvi`, `clivi`, `sic`                   |                               0.8 %, 0.5 %, 0.4 % |

The global means are not affected for `psf_scale` and `psf_conservative`. The
difference of one cell can be large: up to 0.4 for the cloud cover. For the
budget of one cell over a day, use the hourly fields.

### 7.3 Fits flagged as not converged

The attribute `resampling:converged` is `false` for `cl`, `cli`, `clt`, `qr`
and `qs`: at least one of their fits, over the week and the levels, did not
meet the convergence test. The run flagged 18 to 22 of its 738 fields each day.

Every flagged hourly fit was solved again in double precision, at 00 and
12 UTC, with four times more passes of the bounds
([`data/flagged.json`](data/flagged.json)). That makes 118 fits that are not
empty: 109 of `cl`, 7 of `clt` and 2 of `cli`.

- 63 of them then meet the test; the others still miss it.
- For 116 of them, no cell changes by more than 2e-4 of the maximum of the
  field.
- For the other two, the change is local: 6 neighbouring cells of `clt` on
  2024-09-01, by up to 0.10, and 11 cells of `cl` at 975 hPa on 2024-09-02, by
  up to 0.04. There, ERA5 itself jumps between 0.2 and 1 from one point to the
  next.

The flag means that a strict test was missed, not that the values are wrong:
these fields can be used.

### 7.4 Numbers that look wrong but are not

| [`cl` at 50 hPa](figures/cl_50hPa_00h.png) | [`rsdt`](figures/rsdt_00h.png) |
| ------------------------------------------ | ------------------------------ |
| ![cl](figures/cl_50hPa_00h.png)            | ![rsdt](figures/rsdt_00h.png)  |

- **`cl` at 50 hPa** has the largest residual of the week: 16 % of its power,
  with a coherence of 0.96 at `l ≤ 200`. The field is empty at 8 of the 14
  times, and almost empty at the others. Its mean is kept.
- **`rsdt`** (incident solar radiation at the top of the atmosphere): almost
  all its power is at `l ≤ 6`. Its coherence beyond is meaningless, and can be
  negative.
- **`w`:** its global mean is close to zero, so the relative change of the
  mean is meaningless; its spectra are exact.
- **Masked fields** (`sic`, `to_surface`): beyond `l ≈ 200`, the edge of the
  mask dominates the spectra of both grids, and their transfer falls below 1.
- **Empty fields:** 84 hydrometeor fields are zero everywhere at the levels
  checked. This is ERA5, not the conversion.

## 8. Limits

- One week of September. The checks do not cover the seasons, in particular
  sea ice at its maximum in the north.
- The spectra are global, for hourly fields, at two hours of the day. A
  regional defect of small area weighs little in them; section 5 addresses the
  coast for this reason, on one field in time.
- The daily fields are checked against the hourly ones, on 12 of the 768
  tiles, and not directly against ERA5.
- The currents of section 6 are synthetic, on a regular 0.25° grid. Real ocean
  products have other grids and much less power at the smallest scales.

## How it was made

- **Data:** healpix-pipeline `d403adc`, healpix-convert `de0834b` (`1d3d991`
  for the daily means of the 16 variables of section 7.2), healpix-resample
  `723ccec`, healpix-analyse `8d41dd0`; run announcement:
  [project-guidelines#95](https://github.com/GRID4EARTH/project-guidelines/issues/95).
- **Spectra:** `python -m healpix_hk27.validate --date DATE --hours 0 12`, on
  the GRID4EARTH JupyterHub, with the same code versions.
- **Coasts:** [`scripts/coast.py`](scripts/coast.py).
- **Means, daily fields, flagged fits:** [`scripts/week.py`](scripts/week.py).
- **Currents:** [`scripts/currents.py`](scripts/currents.py),
  [`scripts/currents_damped.py`](scripts/currents_damped.py) and
  [`scripts/currents_figures.py`](scripts/currents_figures.py).
- **Figures and the variable table:**
  [`scripts/build_figures.py`](scripts/build_figures.py).
- **Source:** ERA5 from the Copernicus Climate Data Store.

Contains modified Copernicus Climate Change Service information (2024).
