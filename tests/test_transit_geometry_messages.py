"""Plain-language statements about a transit's shape, separate from the detection QC."""
import json
from types import SimpleNamespace

import pytest

from exotic.output_files import OutputFiles
from exotic.transit_depth import transit_geometry_messages
from tests.test_output_files import DummyFit


WEAK = {'available': True, 'meets_target': False, 'ingress_fractional_uncertainty': 1.006,
        'target_fractional_uncertainty': 0.10}
PRIOR = {'mean': 86.656, 'sigma': 0.1}


def summaries(b_limit, rprs, inc_error=0.1):
    return {'b': {'upper_limit_95': b_limit}, 'rprs': {'median': rprs},
            'inc': {'median': 86.65, 'error_minus': inc_error, 'error_plus': inc_error}}


def make_fit(information=None, prior=None, posterior=None):
    return SimpleNamespace(pre_ultranest_geometry_information=information, inclination_prior=prior,
                           posterior_summaries=posterior)


def test_note_says_the_inclination_repeats_the_input():
    note, warning = transit_geometry_messages(make_fit(WEAK, PRIOR, summaries(0.644, 0.147)))
    assert 'uncertainty over 100% of their length; 10% or less is needed' in note
    assert 'mostly repeats the input' in note
    assert 'QC does not test the shape' in note
    assert warning is None


@pytest.mark.parametrize('prior', [{'mean': 86.6, 'sigma': 0.1},
                                   {'mean': 86.6, 'sigma_lower': 0.05, 'sigma_upper': 0.15}])
@pytest.mark.parametrize('inc_error, repeats', [(0.1, True), (0.051, True), (0.049, False)])
def test_repeating_the_input_is_measured_not_assumed(prior, inc_error, repeats):
    note, _ = transit_geometry_messages(make_fit(WEAK, prior, summaries(0.644, 0.147, inc_error)))
    assert 'from the input parameters' in note
    assert ('mostly repeats the input' in note) is repeats


def test_no_claim_about_the_interval_without_a_posterior():
    note, _ = transit_geometry_messages(make_fit(WEAK, PRIOR))
    assert 'from the input parameters' in note and 'repeats' not in note


def test_note_without_an_inclination_prior_does_not_claim_one():
    note, _ = transit_geometry_messages(make_fit(WEAK, None, summaries(0.644, 0.147)))
    assert 'input' not in note
    assert 'only loosely constrained' in note


def test_partial_transit_using_the_input_inclination_is_explained_even_when_timed_well():
    note, _ = transit_geometry_messages(make_fit({**WEAK, 'meets_target': True}, PRIOR, summaries(0.3, 0.1)))
    assert 'from the input parameters' in note and 'does not time ingress' not in note


@pytest.mark.parametrize('information', [
    None, {}, {'available': False, 'meets_target': None}, {**WEAK, 'meets_target': None},
    {'available': False, 'meets_target': False},
    {**WEAK, 'meets_target': True, 'ingress_fractional_uncertainty': 0.05},
])
def test_no_note_when_the_shape_was_measured_or_not_assessed(information):
    assert transit_geometry_messages(make_fit(information, None, summaries(0.3, 0.1))) == (None, None)


@pytest.mark.parametrize('precision, text', [
    (184728.43, 'over 100%'), (0.55, 'about 55%'), (0.104, 'about 10.4%'), (0.05, None), (None, None),
])
def test_uncertainty_is_readable_and_never_contradicts_the_target(precision, text):
    note, _ = transit_geometry_messages(make_fit({**WEAK, 'ingress_fractional_uncertainty': precision}))
    assert 'does not time ingress' in note
    assert text in note if text else '%' not in note


@pytest.mark.parametrize('b_limit, rprs, expected', [
    (0.881, 0.167, True), (0.80, 0.167, False), (0.90, 0.099, False), (0.90, 0.101, True),
])
def test_grazing_warning_depends_on_impact_parameter_and_planet_size(b_limit, rprs, expected):
    _, warning = transit_geometry_messages(make_fit(posterior=summaries(b_limit, rprs)))
    assert bool(warning) is expected
    if expected:
        assert 'median Rp/R*' in warning
        assert f'{b_limit:.2f} (95% limit)' in warning and f'{rprs:.3f}' in warning


@pytest.mark.parametrize('posterior', [None, {}, {'b': {'upper_limit_95': 1.1}}, {'rprs': {'median': 0.5}},
                                       summaries(float('nan'), 0.1)])
def test_no_grazing_warning_without_both_fitted_values(posterior):
    assert transit_geometry_messages(make_fit(posterior=posterior)) == (None, None)


@pytest.mark.parametrize('weak', [True, False])
def test_final_params_carry_the_messages_only_when_they_apply(tmp_path, weak):
    fit = DummyFit()
    if weak:
        fit.pre_ultranest_geometry_information = WEAK
        fit.inclination_prior = PRIOR
        side = {'median': 0.8, 'error_minus': 0.05, 'error_plus': 0.05, 'upper_limit_95': 0.881, 'lower_limit_95': 0.7}
        fit.posterior_summaries = {'b': side, 'rprs': {**side, 'median': 0.167}, 'inc': {**side, 'median': 86.0}}
    (tmp_path / 'working_artifacts').mkdir()
    OutputFiles(fit, {'pName': 'WASP-67 b'}, {'save': str(tmp_path), 'date': '2020-01-01'},
                [0.083]).final_planetary_params(phot_opt=False, vsp_params=[])
    path = next((tmp_path / 'working_artifacts').glob('FinalParams_*.json'))
    params = json.loads(path.read_text(encoding='utf-8'))['FINAL PLANETARY PARAMETERS']
    if weak:
        assert (params['Transit geometry note'], params['Transit geometry warning']) == transit_geometry_messages(fit)
        assert params['Transit geometry warning']
    else:
        assert not [key for key in params if key.startswith('Transit geometry')]
