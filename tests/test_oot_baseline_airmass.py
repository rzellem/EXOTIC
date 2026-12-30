"""The out-of-transit line must not replace the fitted airmass term, which is curved in time."""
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
