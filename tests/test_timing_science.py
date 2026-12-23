"""Regression tests for transit timing estimates, in days throughout."""
from statistics import NormalDist

import matplotlib.pyplot as plt
from matplotlib.axes import Axes
import numpy as np
import pytest

from exotic.api import ephemeris as eph, nested_linear_fitter as legacy


FITTERS = [
    (eph.ephemeris_fitter, 'P', 'T0', False),
    (eph.decay_fitter, 'P', 'T0', True),
    (legacy.linear_fitter, 'm', 'b', False),
    (legacy.non_linear_fitter, 'P', 't0', True),
]


@pytest.mark.parametrize('cls,period,mid,decay', FITTERS)
def test_bounds_follow_parameter_names(monkeypatch, cls, period, mid, decay):
    module = eph if cls.__module__ == eph.__name__ else legacy
    bounds = {mid: [99., 101.], period: [1.9, 2.1]}
    if decay:
        bounds = {'dPdN': [-0.01, 0.01], **bounds}
    epochs = np.arange(11.)
    times = 100 + 2 * epochs

    class Sampler:
        def __init__(self, keys, loglike, transform, **kwargs):
            point = transform(np.full(len(keys), 0.5))
            assert loglike(point) == pytest.approx(0.)
            if kwargs.get('vectorized'):
                np.testing.assert_allclose(loglike(np.stack([point, point])), [0., 0.])
            self.point = point

        def run(self, **kwargs):
            p = self.point
            return dict(maximum_likelihood=dict(point=p), posterior=dict(
                stdev=np.full(len(p), 0.01), errlo=p-0.01, errup=p+0.01))

    monkeypatch.setattr(module, 'ReactiveNestedSampler', Sampler, raising=False)
    monkeypatch.setattr(module, 'run_reactive_sampler', lambda sampler, **kw: sampler.run(), raising=False)
    fit = cls(times, np.full(11, 0.001), bounds=bounds, prior={}, verbose=False)
    np.testing.assert_allclose(fit.residuals, 0.)


@pytest.mark.parametrize('cls,period,mid,decay', FITTERS)
@pytest.mark.parametrize('sigma', [1, 2])
def test_oc_bands_retain_the_joint_timing_distribution(monkeypatch, cls, period, mid, decay, sigma):
    fit = cls.__new__(cls)
    fit.epochs = np.arange(11.)
    fit.data = 100. + 2. * fit.epochs
    fit.residuals = np.zeros(11)
    fit.dataerr = np.full(11, 0.001)
    fit.labels = None
    fit.parameters = {period: 2., mid: 100.}
    fit.errors = {period: 0.001, mid: 0.005}
    fit.prior = {period: [2., 0.], mid: [100.01, 0.002]}
    normal = NormalDist()
    z = np.array([normal.inv_cdf((i + 0.5) / 4001) for i in range(4001)])
    # All draws cross at epoch five. Drawing independent marginals loses that waist.
    samples = [2. + 0.001*z, 100. - 0.005*z]
    if decay:
        fit.parameters['dPdN'] = 0.0001
        fit.errors['dPdN'] = 0.
        samples.append(np.full_like(z, 0.0001))
    fit.results = {'samples': np.column_stack(samples)}
    bands = []
    monkeypatch.setattr(Axes, 'fill_between',
                        lambda ax, x, low, high, **kw: bands.append((x, low, high)))
    fig, _ = fit.plot_oc(show_2sigma=(sigma == 2))
    plt.close(fig)
    (x, low, high), (_, prior_low, prior_high) = bands
    center = 0.5 * 0.0001 * x**2 if decay else np.zeros_like(x)
    width = sigma * np.abs(x - 5) * 0.001
    np.testing.assert_allclose((high - low)/2880., width, rtol=0.005, atol=1e-10)
    np.testing.assert_allclose((high + low)/2880., center, atol=1e-10)
    np.testing.assert_allclose((prior_high - prior_low)/2880., sigma * 0.002, atol=1e-10)
    np.testing.assert_allclose((prior_high + prior_low)/2880., 0.01, atol=1e-10)


def make_series(cls):
    fit = cls.__new__(cls)
    n = fit.epochs = np.arange(401.)
    fit.dataerr = np.full_like(n, 0.1/1440)
    fit.data = 2450000. + n*2 + (5*np.sin(2*np.pi*n/25) + 3*np.cos(2*np.pi*n/80))/1440
    return fit


@pytest.mark.parametrize('cls', [eph.ephemeris_fitter, legacy.linear_fitter])
def test_second_search_removes_first_signal_and_recovers_both_amplitudes(cls):
    fit = make_series(cls)
    options = dict(minper=15., maxper=100., maxper2=100.)
    if cls is eph.ephemeris_fitter:
        options['minper2'] = 15.
    fig, axes = fit.plot_periodogram(**options)
    plt.close(fig)
    np.testing.assert_allclose(fit.best_periods, [25., 80.], rtol=0.01)
    np.testing.assert_allclose(fit.amplitudes*1440, [5., 3.], atol=0.05)
    phase, curve = axes[3].lines[-1].get_data()
    np.testing.assert_allclose(curve, 3*np.cos(2*np.pi*phase), atol=0.05)
    amplitudes = fit.amplitudes.copy()
    fig, _ = fit.plot_periodogram(**options)
    plt.close(fig)
    np.testing.assert_array_equal(fit.amplitudes, amplitudes)


def test_invalid_second_search_range_is_actionable():
    fit = make_series(eph.ephemeris_fitter)
    with pytest.raises(ValueError, match='period'):
        fit.plot_periodogram(minper2=50., maxper2=20.)


@pytest.mark.parametrize('weak', [0, 1])
def test_each_peak_is_compared_with_its_own_false_alarm_level(monkeypatch, weak):
    from exotic.api import _timing

    # Both peaks have power 0.4. Only one falls short of its own threshold.
    spectra = iter((np.array([p]), np.array([.4]), p, .5 if i == weak else .3)
                   for i, p in enumerate((25., 80.)))
    monkeypatch.setattr(_timing, '_spectrum', lambda *args: next(spectra))
    fig, axes = make_series(eph.ephemeris_fitter).plot_periodogram()
    plt.close(fig)
    labels = [line.get_label() for line in axes[0].lines if line.get_label().startswith('Period ')]
    assert ['below 1% FAP threshold' in label for label in labels] == [weak == 0, weak == 1]
