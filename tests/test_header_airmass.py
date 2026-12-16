"""Validate each exposure independently, including bad FITS sentinels (#1345)."""
from types import SimpleNamespace

import numpy as np
import pytest

from exotic import exotic as reduction


def read(header):
    return reduction.air_mass(header, 120., -12., 31.68, -110.88, 1268., 2459000.5)


def test_valid_airmass_has_priority():
    assert read({'AIRMASS': '1.2', 'TELALT': 30}) == 1.2
    assert read({'AIRMASS': 1, 'TELALT': 'bad'}) == 1


@pytest.mark.parametrize('bad', [-1, 0, .8, np.nan, np.inf, 'bad', None, ''])
def test_invalid_airmass_uses_valid_altitude(bad):
    assert read({'AIRMASS': bad, 'TELALT': '30'}) == pytest.approx(2)


@pytest.mark.parametrize('bad', [-1, 0, 90.1, np.nan, np.inf, 'bad', None, ''])
def test_bad_altitude_recalculates_only_the_affected_frame(bad, monkeypatch):
    calls = []

    def transform(self, frame):
        calls.append(frame)
        return SimpleNamespace(secz=1.57)

    monkeypatch.setattr(reduction.SkyCoord, 'transform_to', transform)
    assert reduction.air_mass({'AIRMASS': -1, 'TELALT': bad}, 120., -12., '31.68',
                              '-110.88', 1268., 2459000.5) == 1.57
    assert read({'TELALT': 90}) == pytest.approx(1)
    assert len(calls) == 1
