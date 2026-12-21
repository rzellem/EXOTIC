"""Validate each exposure independently, including bad FITS sentinels (#1345)."""
from types import SimpleNamespace

import numpy as np
import pytest

from exotic import exotic as reduction


def read(header, **kwargs):
    return reduction.air_mass(header, 120., -12., 31.68, -110.88, 1268., 2459000.5, **kwargs)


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


def test_repeated_bad_airmass_warns_once_but_uses_each_altitude(monkeypatch):
    messages = []
    monkeypatch.setattr(reduction, 'log_info', lambda text, warn: messages.append((text, warn)))
    warned = set()
    values = [read({'AIRMASS': -1, 'TELALT': alt}, warned_keys=warned)
              for alt in [30, 90] * 50]
    assert values == pytest.approx([2., 1.] * 50)
    assert len(messages) == 1
    assert 'AIRMASS=-1' in messages[0][0] and messages[0][1]


def test_bad_keys_warn_independently_and_reset_for_the_next_run(monkeypatch):
    messages = []
    monkeypatch.setattr(reduction, 'log_info', lambda text, warn: messages.append(text))
    monkeypatch.setattr(reduction.SkyCoord, 'transform_to', lambda *_: SimpleNamespace(secz=1.57))
    for _ in range(2):
        warned = set()
        assert read({'AIRMASS': 1.3, 'TELALT': -1}, warned_keys=warned) == 1.3
        assert read({'TELALT': 30}, warned_keys=warned) == pytest.approx(2.)
        assert read({'AIRMASS': -1, 'TELALT': 0}, warned_keys=warned) == 1.57
        assert read({'AIRMASS': 'bad', 'TELALT': 91}, warned_keys=warned) == 1.57
        assert read({'AIRMASS': 1.1}, warned_keys=warned) == 1.1
    assert len(messages) == 4
    assert all('AIRMASS=-1' in m for m in messages[::2])
    assert all('TELALT=0' in m for m in messages[1::2])
