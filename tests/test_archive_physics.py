"""Archive values must survive missing fields in other columns (#1396)."""
import json
from unittest.mock import Mock

import numpy as np
import pandas as pd
import pytest
from astropy import constants as const
from astropy import units as u

from exotic import exotic as reduction
from exotic.api.nea import NASAExoplanetArchive
from exotic.exotic import update_coordinates_with_proper_motion


def parameters(**fields):
    row = dict(pl_name='Test b', hostname='Test', pl_orbper=1.6,
               st_mass=.2, st_rad=.3, pl_ratdor=8.0, pl_ratror=.15,
               pl_ratrorerr1=.005, pl_ratrorerr2=-.005)
    archive = NASAExoplanetArchive('Test b')
    archive._get_params({**row, **fields})
    return archive.pl_dict


@pytest.mark.parametrize('depth', [0., -1., None, np.nan, np.inf])
def test_invalid_depth_uses_published_radius_ratio(depth):
    with np.errstate(all='raise'):
        result = parameters(pl_trandep=depth, pl_trandeperr1=0., pl_trandeperr2=0.,
                            pl_radj=0., st_rad=0.)
    assert result['rprs'] == pytest.approx(.15)
    assert result['rprsUnc'] == pytest.approx(.005)


def test_positive_depth_in_percent_keeps_precedence():
    result = parameters(pl_trandep=1., pl_trandeperr1=.1, pl_trandeperr2=-.1)
    assert result['rprs'] == pytest.approx(.1)
    assert result['rprsUnc'] == pytest.approx(.005)


def test_null_cache_values_and_one_sided_uncertainty():
    result = parameters(pl_orbeccen=None, pl_orblper=None, pl_ratdorerr1=None, pl_ratdorerr2=-.2)
    assert result['ecc'] == result['omega'] == 0.
    assert result['aRsUnc'] == pytest.approx(.2)


def test_radii_without_errors_give_ratio_but_no_fake_precision():
    result = parameters(pl_trandep=0, pl_ratror=None, pl_radj=1., st_rad=1.)
    assert result['rprs'] == pytest.approx(const.R_jup.value / const.R_sun.value)
    assert np.isnan(result['rprsUnc'])


@pytest.mark.parametrize('value', [None, 0., .5, np.nan, np.inf])
def test_scaled_separation_uses_host_mass(value):
    expected = (const.GM_sun * .2 * (1.6 * u.day)**2 / (4*np.pi**2))**(1/3) / (.3 * const.R_sun)
    assert parameters(pl_ratdor=value)['aRs'] == pytest.approx(expected.decompose().value, rel=1e-5)


@pytest.mark.parametrize('field', ['st_rad', 'pl_orbper', 'st_mass'])
def test_missing_kepler_inputs_do_not_imply_a_solar_mass(field):
    assert np.isnan(parameters(pl_ratdor=None, **{field: 0.})['aRs'])


@pytest.mark.parametrize('field', ['dist', 'pm_ra', 'pm_dec'])
@pytest.mark.parametrize('bad', [None, np.nan, np.inf])
def test_invalid_motion_metadata_leaves_coordinates_usable(field, bad):
    row = dict(ra=291.7, dec=48., dist=10., pm_ra=200., pm_dec=20.)
    row[field] = bad
    assert update_coordinates_with_proper_motion(row, 2460500.5) == (291.7, 48.)


def test_zero_motion_in_one_axis_is_valid():
    row = dict(ra=291.7, dec=48., dist=10., pm_ra=0., pm_dec=500.)
    _, dec = update_coordinates_with_proper_motion(row, 2460500.5)
    assert (dec-48.)*3600 == pytest.approx(12.26, abs=.05)


def test_missing_motion_is_not_a_measured_zero_in_archive_cache(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    archive = NASAExoplanetArchive("Test b")
    frame = pd.DataFrame([dict(pl_name="Test b", hostname="Test", sy_dist=10., sy_pmra=np.nan,
                               sy_pmdec=12., pl_orbper=1.6, st_rad=.3, st_mass=.2,
                               pl_ratdor=np.nan, pl_trandep=np.nan, pl_ratror=.15)])
    monkeypatch.setattr(archive, "planet_names", lambda **kwargs: None)
    monkeypatch.setattr(archive, "_tap_query", lambda *args, **kwargs: frame.copy())
    out = tmp_path / "observations.json"
    archive._new_scrape(filename=out)
    record = json.loads(out.read_text())[0]
    assert record["sy_pmra"] is None
    archive._get_params(record)
    assert archive.pl_dict["aRs"] == pytest.approx(11.22, abs=.01)
    assert archive.pl_dict["rprs"] == pytest.approx(.15)


def test_review_requests_a_number_instead_of_offering_nan(monkeypatch):
    archive = dict(ra=10., dec=20., pName='Test b', sName='Test', aRs=np.nan)
    answers = Mock(side_effect=['nan', 'inf', '0', '0.5', '9.2'])
    monkeypatch.setattr('builtins.input', answers)
    chosen = reduction.get_planetary_parameters(False, dict(archive, aRs=None), archive)
    assert chosen['aRs'] == 9.2
    assert all('a/Rs' in call.args[0] for call in answers.call_args_list)


def test_review_keeps_valid_input_when_archive_separation_is_missing(monkeypatch):
    archive = dict(ra=10., dec=20., pName='Test b', sName='Test', aRs=np.nan)
    monkeypatch.setattr('builtins.input', lambda _: pytest.fail('Valid input already supplied'))
    chosen = reduction.get_planetary_parameters(False, dict(archive, aRs=9.2), archive)
    assert chosen['aRs'] == 9.2


def test_direct_preliminary_fit_rejects_nan_separation(monkeypatch):
    monkeypatch.setattr(reduction, 'lc_fitter', lambda *_a, **_k: pytest.fail('Invalid prior reached fit'))
    row = parameters(pl_ratdor=None, st_mass=None)
    times = np.array([2459998.99, 2459999.01])
    with pytest.raises(ValueError, match='a/Rs'):
        reduction.fit_lightcurve(times, np.ones(2), np.ones(2), np.ones(2), [.2, .1, .1, .1],
                                 row, jd_times=times)
