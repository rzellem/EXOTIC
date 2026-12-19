from types import SimpleNamespace

import matplotlib.pyplot as plt
import numpy as np

from exotic.api.elca import lc_fitter, transit
from exotic.exotic import (
    apply_comparison_star_off_frame_summary, comparison_star_off_frame_summary,
    fit_profiled_flat_null_model, psf_quality_mask_for_key, select_pier_flip_photometry,
)
from exotic.pier_flip import (
    find_pier_flips, normalize_pier_side, pier_flip_midpoints, select_photometry_frames,
)
from exotic.plots import mark_pier_flips


def test_pier_flip_uses_known_header_sides_and_preserves_axis_limits():
    flips = find_pier_flips([
        (2461375.03338068, normalize_pier_side('Look West')),
        (2461375.0325, normalize_pier_side('Undefined')),
        (2461375.03199967, normalize_pier_side('Look East')),
    ])
    assert flips == [{
        'before_bjd_tdb': 2461375.03199967,
        'after_bjd_tdb': 2461375.03338068,
        'from_pier_side': 'West',
        'to_pier_side': 'East',
    }]
    assert not find_pier_flips([(1, None), (2, 'West'), (3, None)])
    fit = SimpleNamespace(
        pier_flips=flips, parameters={'per': 1.9551, 'tmid': 2461375.01278},
        time_upsample=np.linspace(2461374.97, 2461375.08, 100),
    )
    fig, axis = plt.subplots()
    try:
        axis.set_xlim(-0.04, 0.04)
        dots = axis.plot([0.01, 0.02], [0.0, 0.01], 'k.')[0]
        mark_pier_flips(axis, fit)
        assert axis.get_xlim() == (-0.04, 0.04)
        assert list(dots.get_xdata()) == [0.01, 0.02]
        assert axis.texts[0].get_text() == 'Pier flip'
        assert 0.01 < axis.lines[-1].get_xdata()[0] < 0.011
    finally:
        plt.close(fig)


def test_off_frame_flags_stay_with_retained_exposures_across_pier_flip():
    times = 2461375.0 + np.arange(51) / 7200
    flips = find_pier_flips([(times[24], 'West'), (times[25], 'East')])
    rows = np.tile([250., 250., 100., 1.2, 1.2, 0., 100.], (times.size, 1))
    psf_data = dict(target=rows, comp1=rows.copy())
    off_frame = np.zeros(times.size, dtype=bool)
    off_frame[[4, 17, 45]] = True
    summary = comparison_star_off_frame_summary(
        psf_data, ['comp1'], (500, 650), flagged_frame_map={'comp1': off_frame}, skip_rejection=True,
    )
    apply_comparison_star_off_frame_summary(psf_data, summary)

    # Drop one flagged exposure and one unflagged exposure, both inside the series.
    goodmask = np.ones(times.size, dtype=bool)
    goodmask[[4, 34]] = False
    times = times[goodmask]
    psf_data = select_photometry_frames(psf_data, goodmask)
    expected = off_frame[goodmask]
    np.testing.assert_array_equal(psf_quality_mask_for_key(psf_data, 'comp1', len(times)), ~expected)

    measurements, sides = select_pier_flip_photometry(
        times, np.ones_like(times), flips, psf_data, None, None, None, [(250, 250)], 1.2,
        psf_flux_data={'target': rows[goodmask], 'comp1': rows[goodmask]}, psf_noise_data={},
        overexposed={}, use_psf=True, use_aperture=False,
        exact=True, use_ensemble=False, allow_partial=False, skip_low_coverage=False, gain=1,
    )
    assert [side['measurement_count'] for side in sides] == [23, 24]
    np.testing.assert_array_equal(np.isnan(measurements['reference']), expected)


def test_pier_sides_keep_one_reference_with_separate_apertures():
    rng = np.random.default_rng(32)
    times = 2461375.0 + np.arange(738) / 7200
    split = len(times) // 2
    flips = find_pier_flips([(times[split - 1], 'West'), (times[split], 'East')])
    target = np.full(times.size, 5e4)
    comp1 = np.stack([
        target * (1 + rng.normal(0, np.repeat([0.001, 0.02], split))),
        target * (1 + rng.normal(0, np.repeat([0.02, 0.002], split))),
    ], axis=1)
    comp2 = target[:, None] * (0.7 + rng.normal(0, 0.012, (len(times), 2)))
    rows = np.tile([250, 250, 100, 1.2, 1.2, 0, 100], (len(times), 1))
    centroids = dict(target=rows, comp1=rows.copy(), comp2=rows.copy())
    photometry = {key: value[:, :, None] for key, value in
                  dict(target=np.repeat(target[:, None], 2, axis=1), comp1=comp1, comp2=comp2).items()}
    photometry.update({f'{key}_unc': np.sqrt(value) for key, value in photometry.copy().items()})
    measurements, sides = select_pier_flip_photometry(
        times, np.ones_like(times), flips, centroids, photometry, [2.0, 3.0], [6.0],
        [(244, 244), (265, 265)], 1.2, psf_flux_data={}, psf_noise_data={},
        overexposed={}, use_psf=False, use_aperture=True, exact=False, use_ensemble=False,
        allow_partial=False, skip_low_coverage=False, gain=1,
    )
    assert [side['comparison_keys'] for side in sides] == [['comp1'], ['comp1']]
    assert [side['aperture_pixels'] for side in sides] == [2.0, 3.0]
    np.testing.assert_equal(measurements['reference'][:split], comp1[:split, 0])
    np.testing.assert_equal(measurements['reference'][split:], comp1[split:, 1])

    _, ensemble_sides = select_pier_flip_photometry(
        times, np.ones_like(times), flips, centroids, photometry, [2.0, 3.0], [6.0],
        [(244, 244), (265, 265)], 1.2, psf_flux_data={}, psf_noise_data={},
        overexposed={}, use_psf=False, use_aperture=True, exact=True, use_ensemble=True,
        ensemble_keys=['comp1', 'comp2'], allow_partial=False, skip_low_coverage=False, gain=1,
    )
    assert [side['comparison_keys'] for side in ensemble_sides] == [['comp1', 'comp2']] * 2


def test_joint_transit_profiles_two_levels_and_fits_one_depth():
    times = np.linspace(2461374.91, 2461375.10, 738)
    flips = find_pier_flips([(times[368], 'West'), (times[369], 'East')])
    prior = dict(tmid=2461375.01278, per=1.9551, rprs=0.16, ars=7.51, inc=84.88,
                 ecc=0.009, omega=44.0, u0=0.3, u1=0.2, u2=0.1, u3=0.05, a2=0.0)
    observed = transit(times, prior) * np.repeat([0.8, 1.17], 369)
    prior['rprs'] = 0.13
    prior['_pier_flip_midpoints'] = pier_flip_midpoints(flips)
    errors = np.full_like(times, 0.002)
    fit = lc_fitter(times, observed, errors, np.ones_like(times), prior,
                    {'rprs': (0.09, 0.24), 'a0': (0.6, 1.4)}, mode='lm', verbose=False)
    np.testing.assert_allclose(fit.pier_side_flux_baselines, [0.8, 1.17], atol=1e-6)
    np.testing.assert_allclose(fit.parameters['rprs'], 0.16, atol=1e-6)
    np.testing.assert_allclose(fit.detrended, fit.transit, atol=1e-6)
    flat = fit_profiled_flat_null_model(
        observed, errors, np.ones_like(times), groups=fit.pier_side_groups,
    )
    assert flat['param_count'] == 2
    assert flat['chi2'] > fit.chi2
