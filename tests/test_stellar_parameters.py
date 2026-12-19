import pytest
import requests

from exotic import inputs


def host(**values):
    planet = dict(ra='08:00:00', dec='-20:00:00', pName='Example b', sName='Example',
                  teff=5200, teffUncPos=0, teffUncNeg=0, logg=4.4, loggUncPos=0, loggUncNeg=0)
    return {**planet, **values}


def mock_nextastro(monkeypatch, payload):
    calls = []

    def post(url, *, json, timeout):
        assert url == inputs.NEXTASTRO_CANDIDATE_ENDPOINT
        calls.append(json['parameters'])
        if isinstance(payload, Exception):
            raise payload
        response = requests.Response()
        response.status_code = 200
        response.json = lambda: payload
        return response

    monkeypatch.setattr(inputs.requests, 'post', post)
    return calls


@pytest.mark.parametrize('payload', [
    requests.Timeout('offline'), ValueError('bad JSON'), {}, {'parameters': {}},
    {'parameters': {'teffUncPos': 200, 'teffUncNeg': 200, 'loggUncPos': .5, 'loggUncNeg': .5},
     'sources': {key: {'kind': 'approximation'} for key in inputs.STELLAR_FIELDS}},
])
def test_default_error_bars_and_warnings_for_each_side(monkeypatch, payload, capsys):
    calls = mock_nextastro(monkeypatch, payload)
    planet = host(teffUncNeg=None, loggUncPos=float('nan'), loggUncNeg='0')
    inputs.repair_stellar_parameters(planet, {}, report=inputs.log_info)
    assert len(calls) == 1
    assert planet == host(teffUncPos=100, teffUncNeg=-100, loggUncPos=.1, loggUncNeg=-.1)
    output = capsys.readouterr().out
    for key, value in [('teffUncPos', '+100 K'), ('teffUncNeg', '-100 K'),
                       ('loggUncPos', '+0.1 dex'), ('loggUncNeg', '-0.1 dex')]:
        assert f'Warning: {key} is missing or zero. Using {value} (EXOTIC default)' in output


def test_recover_stellar_values_and_asymmetric_errors_only(monkeypatch, capsys):
    fields = dict(teff=5012, teffUncPos=65, teffUncNeg=44,
                  logg=4.31, loggUncPos=.08, loggUncNeg=.04)
    calls = mock_nextastro(monkeypatch, {
        'parameters': {**fields, 'inc': 88, 'met': .15, 'midT': 200},
        'sources': {key: {'kind': 'gaia', 'reference': 'Gaia DR4 source 42'} for key in fields},
    })
    planet = host(teff=0, logg=None, teffUncPos=50, met=0, midT=100)
    del planet['loggUncNeg']
    inputs.repair_stellar_parameters(planet, {}, report=inputs.log_info)
    assert calls == [dict(ra=pytest.approx(120), dec=pytest.approx(-20), pName='Example b', teffUncPos=50)]
    assert planet == host(teff=5012, teffUncPos=50, teffUncNeg=-44,
                          logg=4.31, loggUncPos=.08, loggUncNeg=-.04, met=0, midT=100)
    output = capsys.readouterr().out
    assert 'Using 5012 K (Gaia DR4 source 42)' in output
    assert 'Using -0.04 dex (Gaia DR4 source 42)' in output
    assert 'teffUncPos' not in output
    inputs.repair_stellar_parameters(planet, {}, report=inputs.log_info)
    assert len(calls) == 1
    assert not capsys.readouterr().out


def test_partial_catalogue_keeps_supplied_side_and_defaults_only_unresolved_fields(monkeypatch):
    calls = mock_nextastro(monkeypatch, {
        'parameters': dict(teff=6100, teffUncPos=0, teffUncNeg=71, loggUncPos=None, loggUncNeg=.5),
        'sources': {'teffUncPos': {'kind': 'catalogue'}, 'teffUncNeg': {'kind': 'catalogue'},
                    'loggUncNeg': {'kind': 'approximation'}},
    })
    planet = host(loggUncPos=.07)
    inputs.repair_stellar_parameters(planet, {}, report=inputs.log_info)
    assert calls[0]['teff'] == 5200
    assert calls[0]['logg'] == 4.4
    assert planet == host(teffUncPos=100, teffUncNeg=-71, loggUncPos=.07, loggUncNeg=-.1)


def test_missing_centres_use_only_host_measurements_in_normal_reduction(monkeypatch, capsys):
    calls = mock_nextastro(monkeypatch, {
        'parameters': {'teff': 5500, 'logg': 4.3},
        'sources': {'teff': {'kind': 'approximation'}, 'logg': {'kind': 'catalogue'}},
    })
    planet = {'pName': 'Example b'}
    inputs.repair_stellar_parameters(planet, {}, report=inputs.log_info)
    assert calls == [{'pName': 'Example b'}]
    assert planet['logg'] == 4.3 and 'teff' not in planet
    assert 'No host-star measurement available for teff' in capsys.readouterr().out


def test_no_coordinates_or_name_still_applies_defaults(monkeypatch):
    calls = mock_nextastro(monkeypatch, {})
    planet = {'teff': 5500, 'logg': 4.0, 'loggUncNeg': -.06}
    inputs.repair_stellar_parameters(planet, {}, report=inputs.log_info)
    assert not calls
    assert planet == dict(teff=5500, logg=4.0, loggUncPos=.1, loggUncNeg=-.06,
                          teffUncPos=100, teffUncNeg=-100)


@pytest.mark.parametrize('failed', [False, True])
def test_candidate_lookup_runs_once_and_does_not_use_setup_error_widths(monkeypatch, failed):
    calls = mock_nextastro(monkeypatch, requests.Timeout('offline') if failed else {
        'parameters': dict(teffUncPos=71, teffUncNeg=200, logg=4.3, loggUncPos=.5, loggUncNeg=.5),
        'sources': {'teffUncPos': {'kind': 'catalogue'}, 'teffUncNeg': {'kind': 'approximation'},
                    'logg': {'kind': 'gaia'}, 'loggUncPos': {'kind': 'approximation'},
                    'loggUncNeg': {'kind': 'approximation'}},
    })
    info = {}
    planet = host(logg=0, met=0, ecc=0)
    inputs.populate_missing_candidate_parameters(planet, info, non_interactive_run=True)
    inputs.repair_stellar_parameters(planet, info, report=inputs.log_info)
    assert len(calls) == 1
    assert calls[0]['logg'] is None and calls[0]['teffUncPos'] is None
    assert calls[0]['met'] == calls[0]['ecc'] == 0
    assert planet == host(logg=0 if failed else 4.3, teffUncPos=100 if failed else 71,
                          teffUncNeg=-100, loggUncPos=.1, loggUncNeg=-.1, met=0, ecc=0)
    if not failed:
        estimates = info['candidate_parameter_estimates']
        assert estimates['parameters']['teffUncNeg'] == -100
        assert estimates['sources']['teffUncNeg']['reference'] == 'EXOTIC default'
        assert estimates['sources']['teffUncPos']['kind'] == 'catalogue'


def test_decline_or_disable_still_uses_defaults_without_lookup(monkeypatch):
    calls = mock_nextastro(monkeypatch, {})
    monkeypatch.setattr(inputs, 'user_input', lambda *args, **kwargs: 'n')
    for info in ({}, {'use_nextastro_candidate_estimator': False}):
        planet = host()
        if not info:
            inputs.populate_missing_candidate_parameters(planet, info)
        inputs.repair_stellar_parameters(planet, info, report=inputs.log_info)
        assert planet == host(teffUncPos=100, teffUncNeg=-100, loggUncPos=.1, loggUncNeg=-.1)
    assert not calls
