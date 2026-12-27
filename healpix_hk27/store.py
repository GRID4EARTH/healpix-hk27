"""Read full HEALPix maps from the tiled HK27 stores.

An HK27 trial week is written as 768 Zarr stores, one per HEALPix level-3
cell (``..._L3_C{0..767}.zarr``). Each holds the cells of its parent (1,024 for ERA5 at
level 8, 256 for CAMS at level 7), in nested order, under ``{tau}/{level}/{variable}``, with the
``cell_ids`` of those cells. :class:`TileSet` puts the tiles together into
one full-sphere map.
"""

from __future__ import annotations

import os
from concurrent.futures import ThreadPoolExecutor
from datetime import UTC, datetime

import numpy as np

#: endpoint of the grid4earth bucket
ENDPOINT = "https://s3.gra.io.cloud.ovh.net"

#: the ERA5 HK27 trial week, 2024-09-01 to 07 (public, not a versioned production)
ERA5_HK27_TRIAL = (
    "grid4earth/public/trials/jmdelouis-2026-12-22-era5-hk27-week/"
    "converted/reanalysis-era5-hk27/p2026-12-01"
)
ERA5_HK27_STEM = "ERA5_HK27_20240901_20240907_L3_C{}.zarr"


def default_storage_options() -> dict:
    """Keys from ``S3_ACCESS_KEY`` / ``S3_SECRET_KEY`` when set (the
    JupyterHub), anonymous access otherwise (the ``public/`` prefix)."""
    opts: dict = {"client_kwargs": {"endpoint_url": ENDPOINT}}
    if os.environ.get("S3_ACCESS_KEY") and os.environ.get("S3_SECRET_KEY"):
        opts.update(key=os.environ["S3_ACCESS_KEY"], secret=os.environ["S3_SECRET_KEY"])
    else:
        opts["anon"] = True
    return opts


class TileSet:
    """The tile stores of one HEALPix product, read as full-sphere maps.

    Parameters
    ----------
    root : bucket path of the folder holding the tiles (no ``s3://``)
    stem : file name of a tile, with ``{}`` for the parent cell number
    parent_level : level of the tiles (3: 768 tiles)
    level : level of the data inside the tiles
    storage_options : passed to ``s3fs.S3FileSystem``
    """

    def __init__(
        self,
        root: str = ERA5_HK27_TRIAL,
        stem: str = ERA5_HK27_STEM,
        parent_level: int = 3,
        level: int = 8,
        storage_options: dict | None = None,
        threads: int = 32,
    ):
        import s3fs

        opts = default_storage_options() if storage_options is None else storage_options
        self.fs = s3fs.S3FileSystem(asynchronous=True, **opts)
        self.root, self.stem = root.removeprefix("s3://"), stem
        self.n_tiles = 12 * 4**parent_level
        self.level = level
        self.n_cells = 12 * 4**level
        self.threads = threads
        self._groups: dict[int, object] = {}
        self._times: dict[str, np.ndarray] = {}

    def group(self, tile: int):
        """The root group of one tile store."""
        import zarr
        from zarr.storage import FsspecStore

        if tile not in self._groups:
            store = FsspecStore(
                self.fs, path=f"{self.root}/{self.stem.format(tile)}", read_only=True
            )
            self._groups[tile] = zarr.open_group(store, mode="r")
        return self._groups[tile]

    def array(self, tau: str, name: str, tile: int = 0):
        return self.group(tile)[f"{tau}/{self.level}/{name}"]

    def variables(self, tau: str = "PT1H") -> dict[str, dict]:
        """``{name: attributes}`` of the data variables of one time scale."""
        g = self.group(0)[f"{tau}/{self.level}"]
        skip = {"cell_ids", "time", "time_bnds", "pressure_level", "soil_layer", "crs"}
        return {k: dict(a.attrs) for k, a in g.arrays() if k not in skip}

    def coordinate(self, tau: str, name: str) -> np.ndarray:
        return np.asarray(self.array(tau, name)[:])

    def time_index(self, valid: datetime, tau: str = "PT1H") -> int:
        """Index of a UTC time on the ``time`` axis of one time scale.

        The start of the day for the daily means (``P1D``).
        """
        if tau not in self._times:
            units = self.array(tau, "time").attrs["units"]
            if not units.startswith("seconds since 1970-01-01"):
                raise ValueError(f"time units not supported: {units!r}")
            self._times[tau] = self.coordinate(tau, "time").astype(np.int64)
        if valid.tzinfo is None:
            valid = valid.replace(tzinfo=UTC)
        hit = np.flatnonzero(self._times[tau] == int(valid.timestamp()))
        if hit.size != 1:
            raise KeyError(f"{valid:%Y-%m-%dT%H:%MZ} is not in the store ({tau})")
        return int(hit[0])

    def field(
        self, name: str, t_index: int, lev_index: int | None = None, tau: str = "PT1H"
    ) -> np.ndarray:
        """One full-sphere map, float64, nested order, NaN where masked."""
        out = np.full(self.n_cells, np.nan)

        def one(tile):
            g = self.group(tile)[f"{tau}/{self.level}"]
            ids = np.asarray(g["cell_ids"][:], dtype=np.int64)
            a = g[name]
            v = a[t_index, lev_index, :] if lev_index is not None else a[t_index, :]
            return ids, np.asarray(v, dtype=np.float64)

        with ThreadPoolExecutor(self.threads) as ex:
            for ids, v in ex.map(one, range(self.n_tiles)):
                out[ids] = v
        return out
