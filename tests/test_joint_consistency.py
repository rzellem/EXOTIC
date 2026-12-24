"""Exercise the joint likelihood and its plotting products without a long sampler run."""
from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np
import pytest

from exotic.api import elca, joint_fitter as jf


def transit(time, prior):
    phase = jf.get_phase(time, prior['per'], prior['tmid'])
    return 1 - prior['rprs']**2 * (np.abs(phase) < 0.01)


@pytest.fixture
def fit(monkeypatch):
    prior = dict(per=3.5, tmid=2450000., mstar=1., mplanet=1., rstar=1., inc=89.,
                 ecc=0., omega=90., rprs=0.1, rv_linear=0., rv_quad=0., a2=0.)
    rv = [dict(time=np.array([1., 2.]), vel=np.array([-1., 1.]),
               velerr=np.ones(2), priors=prior.copy(), name='RV')]
    nights = []
    for n in range(2):
        time = prior['tmid'] + n * prior['per'] + np.linspace(-0.1, 0.1, 40)
        flux = transit(time, prior) + np.tile([-0.01, 0.01], 20)
        nights.append(dict(time=time, flux=flux, ferr=np.full(40, 0.01),
                           airmass=np.linspace(1., 2., 40), priors=prior.copy(), name=str(n)))
    eph = dict(tmid=np.array([[2450000.01, 0.01]]), historic=np.empty((0, 2)),
               emid=np.empty((0, 2)), noise=0.,
               prior=dict(tmid=[2450000.], per=[3.5], emid=[2450001.75]))
    state = SimpleNamespace()

    class Sampler:
        def __init__(self, keys, loglike, transform):
            state.keys, state.loglike, state.transform = keys, loglike, transform

        def run(self, **kwargs):
            point = np.array([state.values[k] for k in state.keys])
            state.score = state.loglike(point)
            # Correlated nightly depths. Their mean is uncertain by 0.002.
            delta = np.array([0.001 if k == 'local_1_rprs' else 0.003 for k in state.keys])
            return dict(maximum_likelihood=dict(point=point),
                        posterior=dict(median=point, stdev=delta, errlo=point-delta, errup=point+delta),
                        samples=np.array([point-delta, point+delta]))

    monkeypatch.setattr(jf, 'ReactiveNestedSampler', Sampler, raising=False)
    monkeypatch.setattr(jf, 'run_reactive_sampler', lambda sampler, **kw: sampler.run(), raising=False)
    monkeypatch.setattr(jf, 'rv_model', lambda time, p: np.zeros_like(time))
    monkeypatch.setattr(jf, 'eclipse_mid_time', lambda *args: 2450001.75)
    monkeypatch.setattr(jf, 'transit', transit)
    monkeypatch.setattr(elca, 'transit', transit)
    monkeypatch.setattr(jf.joint_fitter, 'mc_extras', lambda self: None)

    def run(locals_=False, timing=True, individual=False, trend=False):
        state.values = dict(prior, local_0_jit=7., local_1_rprs=0.11, local_2_rprs=0.15,
                            local_1_a2=-0.03, local_2_a2=0.05)
        bounds = dict(per=[3., 4.], tmid=[2449999., 2450001.], inc=[80., 90.])
        rv_bounds = [dict(jit=[0., 10.]) if locals_ else {}]
        lc_bounds = [dict(rprs=[0.05, 0.2]) if locals_ else {} for _ in nights]
        if trend:
            for b in lc_bounds:
                b['a2'] = [-0.1, 0.1]
        state.fit = jf.joint_fitter(nights, lc_bounds, rv, rv_bounds, bounds,
                                    eph if timing else None, individual_fit=individual)
        return state
    return run


@pytest.mark.parametrize('timing', [False, True])
def test_each_measurement_contributes_once(fit, timing):
    result = fit(timing=timing)
    # Two unit RV residuals, 80 unit flux residuals and optionally one timing residual.
    assert result.score == pytest.approx(-0.5 * (2 + 80 + int(timing)))


def test_rv_parameters_precede_nightly_parameters(fit):
    result = fit(locals_=True)
    result.loglike(np.array([result.values[k] for k in result.keys]))
    assert [lc['priors']['rprs'] for lc in result.fit.lc_data] == [0.11, 0.15]


def test_nightly_radii_are_summarized_using_joint_draws(fit):
    model = fit(locals_=True).fit
    assert model.parameters['rprs'] == pytest.approx(0.13)
    assert model.parameters_median['rprs'] == pytest.approx(0.13)
    assert model.errors['rprs'] == pytest.approx(0.002)


def test_same_airmass_model_in_likelihood_and_residuals(fit):
    result = fit(trend=True)
    score_flat = result.loglike(np.array([result.values[k] if 'a2' not in k else 0. for k in result.keys]))
    assert score_flat > result.score
    chi2 = sum(np.sum((lc['residuals']/lc['ferr'])**2) for lc in result.fit.lc_data)
    assert result.score == pytest.approx(-0.5 * (2 + chi2 + 1))
    np.testing.assert_allclose(result.fit.detrended, np.concatenate([lc['detrend'] for lc in result.fit.lc_data]))


def test_individual_fits_do_not_set_the_shared_inclination(fit, monkeypatch):
    estimates = iter([89., 82.])
    monkeypatch.setattr(jf, 'lc_fitter', lambda *a: SimpleNamespace(
        parameters={'inc': next(estimates)}, errors={'inc': 0.01}))
    result = fit(individual=True)
    assert result.transform(np.full(len(result.keys), 0.5))[result.keys.index('inc')] == 85.


def test_folded_phase_and_individual_best_fits(fit):
    model = fit(locals_=True).fit
    for lc in model.lc_data:
        expected = (lc['time'] - 2450000.)/3.5
        np.testing.assert_allclose(lc['phase'], expected - np.round(expected), atol=1e-10)
        np.testing.assert_allclose(lc['plot_time_range'], [lc['time'].min(), lc['time'].max()])
        np.testing.assert_allclose(lc['transit_upsample'], transit(lc['time_upsample'], lc['priors']))
    np.testing.assert_allclose(model.phase, np.concatenate([lc['phase'] for lc in model.lc_data]))
    fig, _ = model.plot_bestfit(phase_limits='none', show_individual_fits=True)
    plt.close(fig)
