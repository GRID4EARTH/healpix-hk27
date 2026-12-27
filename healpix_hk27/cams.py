"""Spectral check of the CAMS EAC4 HK27 HEALPix fields against their CAMS source.

The same check as :mod:`healpix_hk27.era5`, with the source of
``healpix_convert.converters.cams_hk27``: the N128 reduced Gaussian grid
(about 80 km), T255, HEALPix level 7, every 3 hours. Every CAMS field is
archived on the grid, so every source spectrum is a ring analysis.

EAC4 has 22 of the 25 HK27 pressure levels. The store holds the 25, with
750, 875 and 975 hPa empty: :meth:`CAMSChecker.cells` finds the level in the
store by its pressure, not by its index in the source.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from healpix_hk27.era5 import ERA5Checker

#: the CAMS HK27 trial week, 2024-09-01 to 07 (public, not a versioned production)
CAMS_HK27_TRIAL = (
    "grid4earth/public/trials/jmdelouis-2026-12-26-cams-hk27-week/"
    "converted/reanalysis-cams-eac4-hk27/p2026-12-01"
)
CAMS_HK27_STEM = "CAMS_EAC4_HK27_20240901_20240907_L3_C{}.zarr"
LMAX = 255
LEVEL = 7
#: multipole bands of the summary, up to T255
BANDS = ((1, 50), (51, 100), (101, 150), (151, 200), (201, 255))


def cams_tiles(**kwargs):
    """The tiles of the CAMS HK27 trial week."""
    from healpix_hk27.store import TileSet

    return TileSet(CAMS_HK27_TRIAL, CAMS_HK27_STEM, level=LEVEL, **kwargs)


class CAMSChecker(ERA5Checker):
    """Compare the HEALPix maps of a :class:`~healpix_hk27.store.TileSet`
    with the CAMS EAC4 source of the same day.

    Parameters as :class:`~healpix_hk27.era5.ERA5Checker`. ``grib_dir`` holds
    the two files of the day (surface and pressure levels, 8 times), those of
    the conversion.
    """

    tau = "PT3H"
    bands = BANDS

    def __init__(
        self,
        tiles,
        date: str = "2024-09-01",
        hours=(0, 12),
        grib_dir: str | Path = "grib",
        lmax: int = LMAX,
    ):
        from healpix_convert.converters.cams_hk27 import CAMSHK27Source

        self.tiles = tiles
        self.hours = tuple(hours)
        self.lmax = lmax
        self.source = CAMSHK27Source(date=date, local_dir=Path(grib_dir), lmax=lmax)
        self._grid = None
        self._healpix = None
        self._store_levels = None

    def store_level(self, level_index: int | None) -> int | None:
        """Index on the store's pressure axis of a level of the source."""
        if level_index is None:
            return None
        if self._store_levels is None:
            self._store_levels = self.tiles.coordinate(self.tau, "pressure_level")
        p = self.source.pressure_levels[level_index]
        hit = np.flatnonzero(self._store_levels == p)
        if hit.size != 1:
            raise KeyError(f"{p} hPa is not in the store")
        return int(hit[0])

    def cells(self, name: str, hour: int, level_index: int | None) -> np.ndarray:
        """The HEALPix map of the store at ``hour`` of the day."""
        return super().cells(name, hour, self.store_level(level_index))
