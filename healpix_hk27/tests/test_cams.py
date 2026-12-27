"""The levels and times of the CAMS check."""

from datetime import date
from types import SimpleNamespace

import numpy as np
import pytest

from healpix_hk27.cams import BANDS, LMAX, CAMSChecker

STORE = np.array([700, 750, 800, 850, 875, 900])
SOURCE = [700, 800, 850, 900]


class Tiles:
    """A store whose map is its (time, level) index."""

    def coordinate(self, tau, name):
        assert (tau, name) == ("PT3H", "pressure_level")
        return STORE

    def time_index(self, valid, tau):
        assert tau == "PT3H"
        return valid.hour // 3

    def field(self, name, t_index, lev_index, tau):
        return t_index, lev_index, tau


def checker():
    ck = CAMSChecker.__new__(CAMSChecker)
    ck.tiles, ck._store_levels = Tiles(), None
    ck.source = SimpleNamespace(day=date(2024, 9, 1), pressure_levels=SOURCE)
    return ck


def test_the_store_level_is_found_by_its_pressure():
    ck = checker()
    for i, p in enumerate(SOURCE):
        assert STORE[ck.store_level(i)] == p
    assert ck.cells("ta", 12, 2) == (4, 3, "PT3H")
    assert ck.cells("tas", 3, None) == (1, None, "PT3H")


def test_a_level_absent_from_the_store_is_refused():
    ck = checker()
    ck.source.pressure_levels = [500]
    with pytest.raises(KeyError):
        ck.store_level(0)


def test_the_bands_cover_every_multipole_once():
    ell = [x for lo, hi in BANDS for x in range(lo, hi + 1)]
    assert ell == list(range(1, LMAX + 1))
