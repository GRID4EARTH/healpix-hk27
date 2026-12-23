"""The time axis of the tile stores."""

from datetime import UTC, datetime

import numpy as np
import pytest

from healpix_hk27.store import TileSet


class Array:
    def __init__(self, values, units):
        self.values, self.attrs = values, {"units": units}


def tiles(units="seconds since 1970-01-01T00:00:00Z"):
    t = TileSet.__new__(TileSet)
    t._times = {}
    t0 = int(datetime(2024, 9, 1, tzinfo=UTC).timestamp())
    axes = {"PT1H": t0 + 3600 * np.arange(168), "P1D": t0 + 86400 * np.arange(7)}
    t.array = lambda tau, name, tile=0: Array(axes[tau], units)
    t.coordinate = lambda tau, name: axes[tau]
    return t


def test_time_index_counts_the_days():
    assert tiles().time_index(datetime(2024, 9, 3, 12, tzinfo=UTC)) == 60
    assert tiles().time_index(datetime(2024, 9, 3, 12)) == 60
    assert tiles().time_index(datetime(2024, 9, 3, tzinfo=UTC), "P1D") == 2


def test_time_index_refuses_a_time_outside_the_store():
    with pytest.raises(KeyError):
        tiles().time_index(datetime(2024, 9, 8, tzinfo=UTC))
    with pytest.raises(ValueError):
        tiles("hours since 1970-01-01").time_index(datetime(2024, 9, 1, tzinfo=UTC))
