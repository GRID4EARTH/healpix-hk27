"""Spectral check of the ERA5 HK27 HEALPix fields against their ERA5 source.

The source is read with the code that made the conversion
(``healpix_convert.converters.era5_hk27``, extra ``era5``): same GRIB
requests, same formulas for derived fields, same truncation. The source
coefficients are

- for a field on the N320 reduced Gaussian grid: a ring analysis on that grid
  (Gauss-Legendre weights, iterated as in the conversion);
- for a field archived as T639 spherical harmonics: those coefficients;
- for the pressure-level wind: the E and B coefficients from the archived
  vorticity and divergence;
- for a surface vector pair (``uas``/``vas``, ``tauu``/``tauv``): a spin-1
  analysis of the two components on the grid.

The HEALPix map is analysed on its own rings, at the WGS84 geodetic latitude
of the cell centres (the grid the trial declares), with ``n_iter``
iterations. NaN (sea ice, soil, land or sea only fields) are set to zero on
each grid: the spectra are then pseudo-spectra of the masked fields, and
:class:`Check` records the masked fractions.
"""

from __future__ import annotations

from dataclasses import dataclass
from datetime import UTC, datetime, timedelta
from pathlib import Path

import numpy as np

from healpix_hk27.spectra import DEFAULT_BANDS, Spectra, area_mean_rel_diff, compare

LMAX = 639
LEVEL = 8
#: iterations of the HEALPix analysis (no exact quadrature on HEALPix)
N_ITER_HEALPIX = 3
#: radius of the IFS sphere, metres
IFS_RADIUS = 6_371_229.0
ALL_HOURS = tuple(range(24))


def source_class():
    """``ERA5HK27Source`` restricted to chosen hours of the day."""
    from healpix_convert.converters.era5_hk27 import ERA5HK27Source

    class HoursSource(ERA5HK27Source):
        """ERA5HK27Source for some hours only (``hours_of_day``)."""

        def __init__(self, *args, hours_of_day=ALL_HOURS, **kwargs):
            self.hours_of_day = tuple(int(h) for h in hours_of_day)
            super().__init__(*args, **kwargs)

        @property
        def hours(self):
            start = datetime(self.day.year, self.day.month, self.day.day, tzinfo=UTC)
            return [start + timedelta(hours=h) for h in self.hours_of_day]

        def requests(self):
            out = super().requests()
            times = "/".join(f"{h:02d}:00:00" for h in self.hours_of_day)
            for request in out.values():
                if request.get("type") == "an":
                    request["time"] = times
            return out

    return HoursSource


def _np(x) -> np.ndarray:
    import torch

    return x.detach().cpu().numpy() if torch.is_tensor(x) else np.asarray(x)


def zero_fill(x: np.ndarray) -> tuple[np.ndarray, float]:
    """NaN set to 0, and the fraction of NaN."""
    bad = ~np.isfinite(x)
    return np.where(bad, 0.0, x), float(bad.mean())


@dataclass
class Check:
    """One comparison: which field, and its spectra."""

    key: str
    variable: str
    method: str
    hour: int
    level: str | None
    spectra: Spectra
    masked_source: float = 0.0
    masked_healpix: float = 0.0
    #: relative change of the global mean, area-weighted (scalar fields only)
    mean_rel_diff: float | None = None


class ERA5Checker:
    """Compare the HEALPix maps of a :class:`~healpix_hk27.store.TileSet`
    with the ERA5 source of the same day.

    Parameters
    ----------
    tiles : the HEALPix product (:class:`~healpix_hk27.store.TileSet`)
    date : the day, ``YYYY-MM-DD``
    hours : hours of the day to check
    grib_dir : where the GRIB files are, or are downloaded to
    grib_hours : hours held by the GRIB files (default: ``hours``); give all
        24 to read the files of the conversion itself
    access : ``"cds"`` or ``"mars"`` (see healpix-convert)
    lmax : truncation (639, that of the conversion)
    """

    #: time scale of the fields checked
    tau = "PT1H"
    #: multipole bands of the summary
    bands = DEFAULT_BANDS

    def __init__(
        self,
        tiles,
        date: str = "2024-09-01",
        hours=(0, 12),
        grib_dir: str | Path = "grib",
        access: str = "cds",
        lmax: int = LMAX,
        grib_hours=None,
    ):
        self.tiles = tiles
        self.hours = tuple(hours)
        self.lmax = lmax
        self.source = source_class()(
            date=date,
            local_dir=Path(grib_dir),
            access=access,
            hours_of_day=self.hours if grib_hours is None else grib_hours,
        )
        self._grid = None
        self._healpix = None

    # ── plans ────────────────────────────────────────────────────────────
    @property
    def grid(self):
        """Ring plan of the source grid (N320)."""
        if self._grid is None:
            from healpix_analyse import RingSHT

            lon, lat = self.source.lonlat()
            self._grid = RingSHT.from_latlon(
                lat, lon, self.lmax, quadrature="gauss_legendre", cache_tables=True
            )
        return self._grid

    @property
    def healpix(self):
        """Ring plan of the HEALPix cell centres, WGS84."""
        if self._healpix is None:
            from healpix_analyse import RingSHT

            self._healpix = RingSHT.healpix(
                self.tiles.level, self.lmax, ellipsoid="WGS84", nest=True, cache_tables=True
            )
        return self._healpix

    def download(self):
        """Fetch the GRIB files of the chosen hours (if missing)."""
        return self.source.download()

    # ── what can be checked ──────────────────────────────────────────────
    def variable(self, name: str) -> dict:
        return self.source.table[name]

    def levels(self, name: str, pressure_levels=(850, 500, 200, 50), soil_layers=(0, 3)):
        """``[(label, index)]`` of the levels to check for ``name``."""
        var = self.variable(name)
        if var["levels"] == "pressure":
            return [(f"{p}hPa", self.source.pressure_levels.index(p)) for p in pressure_levels]
        if var["levels"] == "soil":
            return [(f"soil{i}", i) for i in soil_layers]
        return [(None, None)]

    def _valid(self, hour: int) -> datetime:
        d = self.source.day
        return datetime(d.year, d.month, d.day, hour, tzinfo=UTC)

    def cells(self, name: str, hour: int, level_index: int | None) -> np.ndarray:
        """The HEALPix map of the store at ``hour`` of the day."""
        t = self.tiles.time_index(self._valid(hour), self.tau)
        return self.tiles.field(name, t, level_index, self.tau)

    # ── coefficients ─────────────────────────────────────────────────────
    def source_alm(self, name: str, hour: int, level_index: int | None):
        """Coefficients of a scalar source field, and its masked fraction."""
        import torch
        from healpix_convert.converters import era5_hk27 as conv

        var = self.variable(name)
        spectral = var["formula"] is None and var["sources"][0]["repr"] == "sh"
        values = self.source._source_values(name, self._valid(hour), level_index)
        if spectral:
            alm = conv._truncate(torch.as_tensor(conv.ecmwf_to_alm(values)), self.lmax)
            return _np(alm), 0.0
        x, frac = zero_fill(values)
        return _np(self.grid.map2alm(torch.as_tensor(x), n_iter=conv.RING_N_ITER)), frac

    def source_alm_vector(self, u_name: str, v_name: str, hour: int, level_index):
        """E and B coefficients of a source vector pair."""
        import torch
        from healpix_analyse import curl_div_to_eb
        from healpix_convert.converters import era5_hk27 as conv

        var = self.variable(u_name)
        valid = self._valid(hour)
        if var["vector_source"] == "vo_d":
            level = self.source.pressure_levels[level_index]
            vo_src, d_src = var["sources"]
            alm_vo = conv._truncate(
                torch.as_tensor(conv.ecmwf_to_alm(self.source._read(vo_src, valid, level))),
                self.lmax,
            )
            alm_d = conv._truncate(
                torch.as_tensor(conv.ecmwf_to_alm(self.source._read(d_src, valid, level))),
                self.lmax,
            )
            e, b = curl_div_to_eb(alm_curl=alm_vo, alm_div=alm_d, radius=IFS_RADIUS)
        else:
            u = self.source._source_values(u_name, valid, level_index)
            v = self.source._source_values(v_name, valid, level_index)
            e, b = self.grid.map2alm_spin(
                torch.as_tensor(u), torch.as_tensor(v), n_iter=conv.RING_N_ITER
            )
        return _np(e), _np(b)

    def healpix_alm(self, name: str, hour: int, level_index, cells=None):
        """Coefficients of a HEALPix field (read from the store unless ``cells``
        is given), and its masked fraction."""
        import torch

        if cells is None:
            cells = self.cells(name, hour, level_index)
        x, frac = zero_fill(cells)
        return _np(self.healpix.map2alm(torch.as_tensor(x), n_iter=N_ITER_HEALPIX)), frac

    def means(self, name: str, hour: int, level_index, cells=None):
        """Area-weighted global means of the source and HEALPix fields, and
        their relative difference (see :func:`~healpix_hk27.spectra.area_mean_rel_diff`)."""
        import torch
        from healpix_convert.converters import era5_hk27 as conv

        var = self.variable(name)
        values = self.source._source_values(name, self._valid(hour), level_index)
        src_mean = None
        if var["formula"] is None and var["sources"][0]["repr"] == "sh":
            alm = conv._truncate(torch.as_tensor(conv.ecmwf_to_alm(values)), self.lmax)
            src_mean = float(_np(alm)[0].real / np.sqrt(4 * np.pi))
        if cells is None:
            cells = self.cells(name, hour, level_index)
        weights = None if src_mean is not None else np.asarray(self.source._gauss_area())
        return area_mean_rel_diff(values, weights, src_mean, cells)

    def healpix_alm_vector(self, u_name: str, v_name: str, hour: int, level_index):
        import torch

        u = self.cells(u_name, hour, level_index)
        v = self.cells(v_name, hour, level_index)
        e, b = self.healpix.map2alm_spin(
            torch.as_tensor(u), torch.as_tensor(v), n_iter=N_ITER_HEALPIX
        )
        return _np(e), _np(b)

    # ── checks ───────────────────────────────────────────────────────────
    def check_scalar(self, name: str, hour: int, level: tuple = (None, None)) -> Check:
        label, index = level
        a_src, f_src = self.source_alm(name, hour, index)
        cells = self.cells(name, hour, index)
        a_dst, f_dst = self.healpix_alm(name, hour, index, cells=cells)
        *_, mean_rel = self.means(name, hour, index, cells=cells)
        key = f"{name}{'_' + label if label else ''}_{hour:02d}h"
        return Check(
            key, name, self.variable(name)["method"], hour, label,
            compare(a_src, a_dst), f_src, f_dst, mean_rel,
        )  # fmt: skip

    def check_vector(self, pair: str, hour: int, level: tuple = (None, None)) -> list[Check]:
        from healpix_convert.settings import era5_hk27 as hk

        u_name, v_name = hk.vector_pairs(self.source.table)[pair]
        label, index = level
        src_e, src_b = self.source_alm_vector(u_name, v_name, hour, index)
        dst_e, dst_b = self.healpix_alm_vector(u_name, v_name, hour, index)
        out = []
        for part, a_src, a_dst in (("E", src_e, dst_e), ("B", src_b, dst_b)):
            key = f"{pair}_{part}{'_' + label if label else ''}_{hour:02d}h"
            out.append(
                Check(key, f"{u_name}/{v_name} {part}", self.variable(u_name)["method"],
                      hour, label, compare(a_src, a_dst))
            )  # fmt: skip
        return out

    def plan(self, variables=None, **levels):
        """``[("scalar"|"vector", name or pair, hour, level)]`` of every check,
        for the variables written at the time scale ``tau``."""
        from healpix_convert.settings import era5_hk27 as hk

        names = self.source.names if variables is None else list(variables)
        pairs = {u: p for p, (u, _) in hk.vector_pairs(self.source.table).items()}
        v_of = {v for _, v in hk.vector_pairs(self.source.table).values()}
        out = []
        for name in names:
            var = self.variable(name)
            if self.tau not in self.source._taus(var) or name in v_of:
                continue
            for level in self.levels(name, **levels):
                for hour in self.hours:
                    if name in pairs:
                        out.append(("vector", pairs[name], hour, level))
                    else:
                        out.append(("scalar", name, hour, level))
        return out
