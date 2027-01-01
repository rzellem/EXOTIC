"""The out-of-transit line must not replace the fitted airmass term, which is curved in time."""
import types
import numpy as np
import pytest

from exotic import exotic as reduction
from exotic.api.elca import lc_fitter, transit
from exotic.output_files import aavso_undetrended_flux_series, out_of_transit_baseline_model

PRIOR = dict(rprs=0.12, per=2.15, ars=6.0, ecc=0., inc=88.5, omega=0., tmid=2460000.5,
             u0=0.5, u1=-0.1, u2=0.4, u3=-0.2, a0=1., a1=1., a2=0.)


@pytest.mark.parametrize('a2', [-0.05, -0.02, 0.05])
def test_detrended_depth_keeps_curved_airmass_signal_out(a2):
    time = PRIOR['tmid'] + np.arange(-0.107, 0.107, 90. / 86400.)
    airmass = 1.02 + 20. * (time - PRIOR['tmid'])**2  # meridian passage at mid-transit
    flux = transit(time, PRIOR) * np.exp(a2 * (airmass - airmass.mean()))
    error = np.full(time.shape, 0.002)
    bounds = {'rprs': [0.05, 0.2], 'tmid': [PRIOR['tmid'] - 0.03, PRIOR['tmid'] + 0.03]}
    first = lc_fitter(time, flux, error, airmass, PRIOR, {**bounds, 'a0': [0.9, 1.1], 'a2': [-1, 1]}, mode='lm')

    result = reduction.detrend_flux_on_out_of_transit_baseline(
        time, flux, error, first, prior=PRIOR, airmass=airmass)
    assert result['applied']
    final = lc_fitter(time, result['flux'], result['unc'], airmass, PRIOR, bounds,
                      mode='lm', fixed_flux_baseline=True)
    assert final.parameters['rprs'] == pytest.approx(PRIOR['rprs'], rel=2e-3)

    # The AAVSO columns must still reproduce the measured flux.
    reduction.annotate_out_of_transit_baseline_detrending(
        final, True, slope=result['slope'], intercept=result['intercept'],
        reference_time_bjd_tdb=result['reference_time_bjd_tdb'],
        a2=result['a2'], airmass_reference=result['airmass_reference'])
    model = out_of_transit_baseline_model(final)
    np.testing.assert_allclose(aavso_undetrended_flux_series(final, model)[0], flux, rtol=1e-12)


def test_quick_look_oot_detrending_preserves_depth_with_curved_airmass():
    time = PRIOR['tmid'] + np.arange(-0.107, 0.107, 90. / 86400.)
    airmass = 1.02 + 20. * (time - PRIOR['tmid'])**2
    flux = transit(time, PRIOR) * np.exp(-0.05 * (airmass - airmass.mean()))
    error = np.full(time.shape, 0.002)
    bounds = {
        'rprs': [0.05, 0.2],
        'tmid': [PRIOR['tmid'] - 0.03, PRIOR['tmid'] + 0.03],
        'a0': [0.9, 1.1],
        'a2': [-1.0, 1.0],
    }

    fit, _, _ = reduction.fit_quick_look_lightcurve_least_squares(
        time, flux, error, airmass, dict(PRIOR), bounds, detrend_on_outoftransit_baseline=True
    )

    assert fit.oot_baseline_detrending_applied is True
    assert fit.parameters['rprs'] == pytest.approx(PRIOR['rprs'], rel=2e-3)


def test_restricted_baseline_plot_uses_excluded_point_airmass():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    a2 = -0.05
    time = PRIOR['tmid'] + np.arange(-0.107, 0.107, 90. / 86400.)
    airmass = 1.02 + 20. * (time - PRIOR['tmid'])**2
    ref_airmass = float(np.mean(airmass))
    flux = transit(time, PRIOR) * np.exp(a2 * (airmass - ref_airmass))
    error = np.full(time.shape, 0.002)
    bounds = {'rprs': [0.05, 0.2], 'tmid': [PRIOR['tmid'] - 0.03, PRIOR['tmid'] + 0.03]}
    fit = lc_fitter(time, transit(time, PRIOR), error, airmass, PRIOR, bounds,
                    mode='lm', fixed_flux_baseline=True)
    reduction.annotate_out_of_transit_baseline_detrending(
        fit, True, slope=0.0, intercept=1.0,
        reference_time_bjd_tdb=PRIOR['tmid'], a2=a2, airmass_reference=ref_airmass)

    outside_time = np.array([PRIOR['tmid'] - 0.18, PRIOR['tmid'] + 0.18])
    outside_airmass = np.array([1.70, 1.70])
    outside_flux = np.exp(a2 * (outside_airmass - ref_airmass))
    fit.restricted_baseline_points = {
        'times': outside_time,
        'flux': outside_flux,
        'unc': np.full(outside_time.shape, 0.002),
        'airmass': outside_airmass,
        'point_count': outside_time.size,
        'rejected_times': np.array([]),
        'rejected_flux': np.array([]),
        'rejected_unc': np.array([]),
        'rejected_airmass': np.array([]),
        'rejected_point_count': 0,
    }

    fig, (ax_lc, ax_res) = plt.subplots(2, 1)
    try:
        fit._plot_restricted_baseline_points(ax_lc, ax_res, phase=False)
        plotted_y = ax_lc.lines[0].get_ydata()
        np.testing.assert_allclose(plotted_y, np.ones_like(outside_flux), rtol=1e-12)
    finally:
        plt.close(fig)


def test_oot_detrending_falls_back_to_linear_when_tmid_outside_expected_window(monkeypatch):
    """A runaway first fit (e.g. Tmid 224 min off with a2=0.17) must not lock in a2."""
    messages = []
    monkeypatch.setattr(reduction, 'log_info', lambda msg, **kw: messages.append(str(msg)))

    time = PRIOR['tmid'] + np.arange(-0.18, 0.25, 120. / 86400.)
    airmass = 1.05 + 8. * (time - PRIOR['tmid'])**2
    flux = transit(time, PRIOR) * (1.0 + 0.01 * (time - PRIOR['tmid']))
    error = np.full(time.shape, 0.002)

    bad_tmid = PRIOR['tmid'] + 224.0 / 1440.0
    bad_prior = dict(PRIOR, tmid=bad_tmid)
    bad_fit = types.SimpleNamespace(
        transit=transit(time, bad_prior),
        parameters={'tmid': bad_tmid, 'a2': 0.17},
        errors={'a2': 0.01},
    )

    result = reduction.detrend_flux_on_out_of_transit_baseline(
        time, flux, error, bad_fit, prior=PRIOR, airmass=airmass
    )
    assert result['applied'] is True
    assert result['a2'] == 0.0
    assert result['airmass_reference'] == 0.0
    expected_linear = result['intercept'] + result['slope'] * (time - result['reference_time_bjd_tdb'])
    np.testing.assert_allclose(result['baseline'], expected_linear, rtol=1e-12)
    assert any('linear-only' in msg for msg in messages)


@pytest.mark.parametrize(
    'a2,a2_err',
    [
        (0.02, 0.01),    # 2 sigma <= 3 sigma
        (-0.03, 0.01),   # boundary 3.0 sigma (requires strictly > 3 sigma)
        (0.05, None),    # missing uncertainty
        (0.05, 0.0),     # non-positive uncertainty
    ],
)
def test_oot_detrending_falls_back_to_linear_when_a2_consistent_with_zero(monkeypatch, a2, a2_err):
    messages = []
    monkeypatch.setattr(reduction, 'log_info', lambda msg, **kw: messages.append(str(msg)))

    time = PRIOR['tmid'] + np.arange(-0.107, 0.107, 90. / 86400.)
    airmass = 1.02 + 20. * (time - PRIOR['tmid'])**2
    flux = transit(time, PRIOR) * (1.0 + 0.01 * (time - PRIOR['tmid']))
    error = np.full(time.shape, 0.002)

    errors = {} if a2_err is None else {'a2': a2_err}
    noisy_fit = types.SimpleNamespace(
        transit=transit(time, PRIOR),
        parameters={'tmid': PRIOR['tmid'], 'a2': a2},
        errors=errors,
    )

    result = reduction.detrend_flux_on_out_of_transit_baseline(
        time, flux, error, noisy_fit, prior=PRIOR, airmass=airmass
    )
    assert result['applied'] is True
    assert result['a2'] == 0.0
    assert result['airmass_reference'] == 0.0
    expected_linear = result['intercept'] + result['slope'] * (time - result['reference_time_bjd_tdb'])
    np.testing.assert_allclose(result['baseline'], expected_linear, rtol=1e-12)
    assert any('linear-only' in msg for msg in messages)


def test_fast_refit_uses_ephemeris_window_not_previous_fit_tmid(monkeypatch):
    """refit_selected_fast_comparison_on_full_lightcurve must check previous_fit Tmid against p_dict."""
    time = PRIOR['tmid'] + np.arange(-0.18, 0.25, 120. / 86400.)
    airmass = 1.05 + 8. * (time - PRIOR['tmid'])**2
    flux = transit(time, PRIOR)
    unc = np.full(time.shape, 0.002)

    bad_tmid = PRIOR['tmid'] + 224.0 / 1440.0
    previous_fit = types.SimpleNamespace(
        fast_ultranest_binning_applied=True,
        transit=transit(time, dict(PRIOR, tmid=bad_tmid)),
        parameters={**PRIOR, 'tmid': bad_tmid, 'a0': 1.0, 'a1': 1.0, 'a2': 0.17},
        errors={'a0': 0.01, 'a1': 0.01, 'a2': 0.01, 'rprs': 0.005, 'tmid': 0.005, 'ars': 0.1},
        bounds={
            'rprs': [0.05, 0.2],
            'tmid': [PRIOR['tmid'] - 0.2, PRIOR['tmid'] + 0.2],
            'ars': [5.0, 7.0],
            'inc': [85.0, 90.0],
            'a0': [0.9, 1.1],
            'a2': [-1.0, 1.0],
        },
    )
    selected_result = {
        'fit': previous_fit,
        'good_times': time,
        'good_flux': flux,
        'good_unc': unc,
        'good_airmass': airmass,
        'good_jd_times': time,
        'fast_fit_bounds': previous_fit.bounds,
    }
    p_dict = {
        'midT': PRIOR['tmid'],
        'midTUnc': 0.001,
        'pPer': PRIOR['per'],
        'pPerUnc': 1e-6,
        'rprs': PRIOR['rprs'],
        'aRs': PRIOR['ars'],
        'inc': PRIOR['inc'],
        'ecc': PRIOR['ecc'],
        'omega': PRIOR['omega'],
    }

    def fake_run_nested(call_times, call_flux, call_unc, call_airmass, call_prior, call_bounds, **kwargs):
        return types.SimpleNamespace(
            time=np.asarray(call_times, dtype=float),
            data=np.asarray(call_flux, dtype=float),
            dataerr=np.asarray(call_unc, dtype=float),
            airmass=np.asarray(call_airmass, dtype=float),
            transit=transit(call_times, PRIOR),
            parameters=dict(call_prior),
            errors={'rprs': 0.001, 'tmid': 0.001, 'a0': 0.001, 'a1': 0.001, 'a2': 0.0},
            residuals=np.zeros_like(call_flux),
            bounds=dict(call_bounds),
            transit_qc_status='pass',
        )

    monkeypatch.setattr(reduction, 'run_nested_lightcurve_fit_with_rprs_posterior_retry', fake_run_nested)
    monkeypatch.setattr(reduction, 'selected_final_live_point_target', lambda *args, **kwargs: (200, None))

    returned, _, _ = reduction.refit_selected_fast_comparison_on_full_lightcurve(
        selected_result,
        p_dict,
        detrend_on_outoftransit_baseline=True,
        run_final_residual_rejection=False,
    )
    assert returned is not None
    assert returned.oot_baseline_detrending_applied is True
    assert returned.oot_baseline_a2 == 0.0
    assert returned.oot_baseline_airmass_reference == 0.0
