# Report: ERA5 HK27 on HEALPix, 2024-09-03

This report checks the ERA5 HK27 trial at HEALPix level 8 against its ERA5
source. It answers three questions for the users of these data:

1. Does each HEALPix field carry the information of its ERA5 source, at every
   scale? (Sections 2 to 4, one per conversion method.)
2. Is the conversion right near the coasts, where masked fields (sea surface
   temperature, sea ice) stop? (Section 5.)
3. What does the PSF resampler do with a masked vector field, such as an
   ocean current? (Section 6, a test where the exact answer is known.)

Section 7 lists the critical cases, and section 8 the limits of this report.
The table of [every variable](variables.md) gives the numbers for each one.

- **Data:** `s3://grid4earth/public/trials/jmdelouis-2026-12-14-era5-hk27/`,
  hourly fields (`PT1H`). See them in
  [Gridlook](https://grid4earth.eu/gridlook-preview/#icechunk+https://data.grid4earth.eu/trials/jmdelouis-2026-12-14-era5-hk27/converted-mosaic/reanalysis-era5-hk27/p2026-12-01/ERA5_HK27_20240903_20240903.icechunk/PT1H).
- **Hours:** 00 and 12 UTC.
- **Levels:** pressure levels 850, 500, 200 and 50 hPa; soil layers 1 and 4.
- **Size:** 186 spectra, none failed.
  - 162 are of scalar fields.
  - 24 are of vector pairs: 12 pairs, each with an E and a B part.
  - 12 hydrometeor fields (`cl`, `cli`, `clw`, `qr`, `qs` at 50 or 200 hPa)
    are zero everywhere, in ERA5 and on HEALPix alike. They have no spectrum.
- **Method:** [`docs/method.md`](../method.md).
- **Files:**
  - every number of the spectra: [`results.json`](results.json);
  - the per-variable table: [`variables.md`](variables.md);
  - the notebooks, with their outputs: [`notebooks/`](notebooks);
  - the scripts of sections 5 to 7: [`scripts/`](scripts), and their
    results: [`data/`](data).

## 1. Summary

| Method             | What it is                                    | Variables                                                                           | Result                                                                                                                       |
| ------------------ | --------------------------------------------- | ----------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------------------------------------- |
| `sht`              | spherical harmonic transform, scalar          | 40 spectra: temperature, pressure, geopotential, `w`, density, ozone column         | **Exact.** Residual ≤ 7e-8 of the source power, at every scale.                                                              |
| `sht_spin1`        | spin-1 transform, vectors                     | 24 spectra (E and B): wind at 4 levels, 10 m wind, surface stress                   | **Exact,** in E and B. Residual ≤ 3e-9.                                                                                      |
| `psf`              | point-spread-function fit, optionally bounded | 82 spectra (12 of empty fields): humidity, clouds, hydrometeors, soil, sea ice, SST | **Same large scales, sharpened small scales.** Transfer 1.02 at l = 100, 1.3 at l = 450–600; coherence ≥ 0.98 up to l = 450. |
| `psf_conservative` | PSF fit that keeps the integral               | 40 spectra: precipitation, fluxes, radiation, runoff, snow                          | As `psf`; global means kept to 3e-3, except snow water (−0.8 %).                                                             |

![Median transfer and coherence by method](transfer_by_method.png)

The medians leave out the 4 spectra of masked fields. The `psf` count in the
legend (78) includes the 12 fields that are zero everywhere, which have no
curve.

**In short:**

- The harmonic fields are the ERA5 fields, exactly, up to their truncation
  (`l = 639`).
- The PSF fields keep every scale above about 200 km and **sharpen** the
  smaller ones. This is what the PSF is for: it inverts the smoothing of its
  kernel, so it gives back small-scale structure that a simple interpolation
  smooths away. The added structure is the source's own, made sharper. It is
  not an error of the conversion (section 4).
- At the coasts, masked fields are solved correctly: the fit matches the
  source to 3e-3 of its standard deviation beyond 25 km from land
  (section 5).
- Points to watch:
  - global means of sparse fields with `psf` (+28 % for `cl` at 50 hPa);
  - snow water, 0.8 % low;
  - near the poles, and with the undamped fit used by the trial, the PSF
    leaves ring-aligned stripes of small amplitude (section 6);
  - the bounded fit of sea ice cannot be reproduced with the current release
    of healpix-resample (section 7.4).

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
rounding level at every scale and level.

| [`tas`, 00 UTC](tas_00h.png) | [`pres_msl`, 00 UTC](pres_msl_00h.png) |
| ---------------------------- | -------------------------------------- |
| ![tas](tas_00h.png)          | ![pres_msl](pres_msl_00h.png)          |

This also checks the geometry of the product: the rings, the WGS84 latitudes,
and the order of the cells.

## 3. `sht_spin1`: vector fields by spin-1 transform

The wind and the surface stress are transformed as vectors, not as two
scalars. Their E part (divergent) and B part (rotational) are both exact, at
every level. This checks the east/north frame of the vector components on
HEALPix.

| [wind at 500 hPa, E](wind_E_500hPa_00h.png) | [wind at 500 hPa, B](wind_B_500hPa_00h.png) | [10 m wind, B](wind_10m_B_00h.png) |
| ------------------------------------------- | ------------------------------------------- | ---------------------------------- |
| ![E](wind_E_500hPa_00h.png)                 | ![B](wind_B_500hPa_00h.png)                 | ![10 m B](wind_10m_B_00h.png)      |

## 4. `psf` and `psf_conservative`: the PSF sharpens the field

The PSF resampler finds the cell values `x` whose kernel-smoothed image `G x`
best matches the source samples `y`. The N320 grid has 542 080 points, and
HEALPix level 8 has 786 432 cells. The fit has more unknowns than data, and
inverts the smoothing of `G`. The result is a deconvolved field: sharper than
the source at the scale of the cells.

### 4.1 The spectra show sharpening, not noise

| [`hus` at 850 hPa](hus_850hPa_00h.png) | [`huss`](huss_00h.png) | [`pr`, conservative](pr_00h.png) |
| -------------------------------------- | ---------------------- | -------------------------------- |
| ![hus](hus_850hPa_00h.png)             | ![huss](huss_00h.png)  | ![pr](pr_00h.png)                |

- Below `l ≈ 100` (scales above 200 km), the transfer is 1.00 to 1.02.
- From `l = 300` to `l = 600`, it rises to 1.15–1.35: the small scales are
  amplified.
- The coherence stays above 0.98 up to `l = 450`, and is about 0.92 at
  `l = 600`. What is added is the source's own structure, sharpened.
- For `huss`, the power at `l` 400–500 is 1.8 times that of the source, while
  the total variance changes by only 1e-4.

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
points. Beyond 50 km from the coast, the sea surface temperature (section 5)
is matched to 3e-5 of its standard deviation in the median, and to 2e-3 to
3e-3 at the 99th percentile. Re-running the conversion with the current
healpix-resample gives the same cells to 4e-4 K.

## 5. Coasts: masked fields

The sea surface temperature (`to_surface`) and sea ice (`sic`) exist only over
the ocean, about 71 % of the source points. The conversion leaves out the
masked points, and a cell gets a value only if at least half of its kernel
weight is on valid points (`min_valid_weight = 0.5`). The figure shows the
statistics against the distance from the cell centre to the coast (negative
on land).

![Coast statistics](figures/coast_era5.png)

- **a. Coverage.**
  - Ocean cells 0–25 km from land: 90.5 % have a value. Beyond 25 km: 100 %.
  - Land cells 0–25 km from the sea: 11 % have a value. Beyond 25 km on land:
    none. The coast moves by at most one cell, and the global ocean fraction is
    the same as in ERA5 (71.1 % against 71.0 %).
- **b. Fit check** (section 4.2): beyond 50 km, the 99th percentile of the
  fit residual is 2e-3 to 3.5e-3 of the standard deviation, as in the open
  ocean. In the 25–50 km band, it is 0.076.
  - This rise comes from cells that the solve computed but the coverage
    threshold then removed: the kernels of the points next to them lose part of
    their weight.
  - With every solved cell kept, the 99th percentile at 25–50 km is 6e-4. The
    solve is right at the coast. Only the choice of which cells to publish
    shows.
- **c. Cell − nearest source point:** 0.013 of the standard deviation in the
  median at the coast, against 0.005 in the open ocean. The cell is a fit, not
  a copy of its nearest point. Near the coast the field changes faster, so the
  difference is larger, but it stays below 0.16 at the 99th percentile, as in
  the open ocean (0.09–0.15).
- **d. Values outside the local source range:** this is the sharpening seen
  on a map.
  - For SST, 45 % of the coastal cells and 24 % of the open-ocean cells are
    outside the minimum–maximum of the source points within 50 km.
  - The excess is small: 0.15–0.2 of the standard deviation at the 99th
    percentile.
  - Sea ice is bounded to [0, 1], so its range is cut at the bounds, and only
    1–2 % of its cells are outside the local range.

**Conclusion:** the conversion of the masked fields is right up to the
coast. At the coast, the published cells lose one cell of ocean (10 % of the
first 25 km), and gain one cell of land (11 % of the first 25 km).

## 6. Masked vectors: a synthetic ocean current

The trial transformed its vector fields (wind, stress) with `sht_spin1`, which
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
  - the vector PSF (`resample_vector`), with no damping (`lam = 0`), as the
    trial;
  - the PSF of the two components as scalars, `lam = 0`;
  - the vector PSF with a small damping, `lam = 0.01`;
  - for reference, the spin-1 transform of the field with zeros on land.
- **Code:** healpix-resample 2026.12.1, healpix-analyse 2026.12.3;
  [`scripts/currents.py`](scripts/currents.py).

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
  mostly in the polar caps.

## 7. Critical cases

### 7.1 Global means of sparse fields with `psf`

| [`cl` at 50 hPa](figures/critical_cl_50hPa_00h.png) | [`hus` at 850 hPa, a typical PSF field](figures/critical_hus_850hPa_00h.png) |
| --------------------------------------------------- | ---------------------------------------------------------------------------- |
| ![cl](figures/critical_cl_50hPa_00h.png)            | ![hus](figures/critical_hus_850hPa_00h.png)                                  |

The bounded, non-conservative fit raises the global mean of fields that are
zero almost everywhere. Where the deconvolution would go negative, the bound
cuts it off, and what it cuts is only on one side.

| Field                 | Relative change of the global mean |
| --------------------- | ---------------------------------: |
| `cl` at 50 hPa        |                              +28 % |
| `cli` at 50 hPa       |                              +15 % |
| `qr` at 500 hPa       |                         +6 to +8 % |
| `clw` at 500, 850 hPa |                               +1 % |
| `qr` at 850 hPa       |                             +0.8 % |

At 50 hPa these fields are nearly zero. For `cl` at 50 hPa, the power of the
HEALPix field is 1.6 times that of the source at every scale, and the
coherence is above 0.95 up to `l ≈ 300`: it is the same field, made larger. Integrals of
hydrometeors over the globe or large regions should be read with this bias in
mind. It is tracked in
[GRID4EARTH/healpix-convert#182](https://github.com/GRID4EARTH/healpix-convert/issues/182).

### 7.2 Snow water (`hydro_weq_snow_box`)

![Snow water](figures/critical_hydro_weq_snow_box_00h.png)

It is converted with `psf_conservative`, but its global mean is 0.8 % low at
both hours. The deficit is at the largest scales (`l ≤ 10`). It is also
tracked in healpix-convert#182.

### 7.3 Numbers that look wrong but are not

- **`rsdt`** (incident solar radiation at the top of the atmosphere):
  99.985 % of its power is at `l ≤ 6`. Its multipoles beyond hold less than
  1e-8 of the peak, so its coherence there is meaningless, and can be
  negative. Its residual is 1e-6 of its power.

  ![rsdt](figures/critical_rsdt_00h.png)

- **`w`:** its global mean is close to zero, so the relative change of the
  mean (6e-4 at 50 hPa) is meaningless.

### 7.4 Sea ice: the bounded fit is not unique

| [`sic`](figures/critical_sic_00h.png) | [`to_surface`](figures/critical_to_surface_00h.png) |
| ------------------------------------- | --------------------------------------------------- |
| ![sic](figures/critical_sic_00h.png)  | ![SST](figures/critical_to_surface_00h.png)         |

The sea ice of the trial is good. Its spectrum is kept with a coherence of
0.9997 at `l ≤ 50` and 0.986 up to `l = 200`; beyond, the edge of the mask
dominates the spectra of both fields, as for the SST. Its fit residual at the
source points is 1.1e-2 at the 99th percentile. But re-running its conversion with the current release of
healpix-resample (2026.12.1) does not give the same cells:

|                                        | Trial store (healpix-resample `f9f141b`) | Release 2026.12.1 |
| -------------------------------------- | ---------------------------------------: | ----------------: |
| Fit residual, median                   |                                   1.8e-4 |            1.1e-4 |
| Fit residual, 90th percentile          |                                   1.3e-3 |            6.6e-3 |
| Fit residual, 99th percentile          |                                    0.011 |              0.14 |
| Cells at exactly 0 or 1 inside the ice |                                       51 |             2 760 |
| Cell-to-cell roughness                 |                                    0.032 |             0.131 |

- 23 826 cells differ by more than 1e-3, and 517 by more than 0.5.
- Two runs of the release give the same result, so it is not random.
- The fit has more unknowns than data, no damping, and bounds. Its solution
  is not unique, and the result depends on the path of the solver.
- The trial's store is the smooth one. The release oscillates between the
  bounds.
- The SST, which has no bounds, is reproduced to 4e-4 K.

For users, the trial's sea ice can be used. For producers, a reconversion of
`sic` with the current release would be worse. The fix is the damping of
section 6 (`lam > 0` makes the solution unique), or a change to
healpix-resample.

### 7.5 Empty fields

12 hydrometeor fields are zero everywhere at 50 and 200 hPa, in ERA5 and on
HEALPix alike. This is ERA5, not the conversion.

## 8. Limits

- One day (2024-09-03), two hours. The checks do not cover the seasons, in
  particular sea ice at its minimum or maximum.
- The spectra are global. A regional defect of small area weighs little in
  them; sections 5 and 6 address the coast for this reason.
- The checks of sections 5 to 7 use healpix-resample 2026.12.1. The trial was
  made with an earlier commit (`f9f141b`). For the SST the two agree, and for
  sea ice they do not (section 7.4).
- The currents of section 6 are synthetic, on a regular 0.25° grid. Real ocean
  products have other grids and much less power at the smallest scales.

## How it was made

- **Spectra:** `python -m healpix_hk27.validate --hours 0 12`, on the
  GRID4EARTH JupyterHub (16 cores), about 15 s per spectrum.
- **Coasts:** [`scripts/coast.py`](scripts/coast.py), on the JupyterHub, with
  the code of the conversion.
- **Currents:** [`scripts/currents.py`](scripts/currents.py), on a laptop
  (CPU), about 15 min.
- **Figures and the variable table:**
  [`scripts/build_figures.py`](scripts/build_figures.py).
- **Code:**
  - healpix-analyse 2026.12.3; healpix-resample 2026.12.1;
  - healpix-convert at commit `cce412b` (the code of the conversion);
  - ERA5 from the Copernicus Climate Data Store.

Contains modified Copernicus Climate Change Service information (2024).
