
"""Integration tests for PSF fit diagnostics."""

import csv
from unittest.mock import patch

import numpy as np
import pytest
from exotic import exotic as ex
from exotic.plate_status import PlateStatus


def make_star(kind, seed=42, diameter=60, center=150.3):
    """Generate a synthetic Gaussian or annular star."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:301, 0:301]

    cx, cy = center, center
    background = 500.0

    if kind == "gaussian":
        signal = (
            1500 * np.exp(
                -((xx - cx)**2 + (yy - cy)**2) / (2 * 3**2)
            ) + background
        )
    else:
        radius = np.hypot(xx - cx, yy - cy)
        mask = (
            (radius <= diameter / 2) & (radius >= 0.35 * diameter / 2)
        ).astype(float)

        signal = 2e6 * mask / mask.sum() + background

    return rng.normal(signal, np.sqrt(signal))


def test_gaussian_has_no_warning():
    image = make_star("gaussian")

    with patch.object(ex.plateStatus, "unreliablePSFFitWarning") as warning:
        parameters = ex.fit_centroid(
            image, [150, 150], 0, box=45
        )

    assert parameters.shape == (7,)
    warning.assert_not_called()


def test_annular_star_triggers_warning():
    image = make_star("annular")

    with patch.object(ex.plateStatus, "unreliablePSFFitWarning") as warning:
        parameters = ex.fit_centroid(
            image, [150, 150], 0, box=45
        )

    assert parameters.shape == (7,)
    warning.assert_called_once()


def test_diagnostics_do_not_change_fit_results():
    image = make_star("annular")

    # Run with diagnostic calculation disabled
    # without changing the fitting algorithm.
    with patch.object(
        ex, "diagnose_psf_parameters",
        return_value=[]
    ):
        baseline = ex.fit_centroid(
            image, [150, 150], 0, box=45
        )

    # Run with the real diagnostic enabled
    with patch.object(ex.plateStatus, "unreliablePSFFitWarning"):
        with_diagnostics = ex.fit_centroid(
            image, [150, 150], 0, box=45
        )

    np.testing.assert_allclose(
        baseline,
        with_diagnostics,
        rtol=0,
        atol=1e-10
    )


@pytest.mark.parametrize("diameter", [24, 32, 36, 44, 60])
def test_large_annular_stars_trigger_warnings(diameter):
    """Detect defocused stars too large for the default fitting window."""
    image = make_star("annular", diameter=diameter)

    with patch.object(ex.plateStatus, "unreliablePSFFitWarning") as warning:
        ex.fit_centroid(image, [150, 150], 0)

    warning.assert_called_once()


def test_sigma_at_wbom_width_limit_triggers_warning():
    """A width at the largest value EXOTIC accepts is a fit stopped by its bound."""
    row = [150, 150, 1000, ex.PSF_FIT_MAX_SIGMA_PIXELS, 5, 0, 500]

    with patch.object(ex.plateStatus, "unreliablePSFFitWarning") as warning:
        ex._warn_if_psf_shape_unreliable(0, [150, 150], row)

    warning.assert_called_once_with(0, 150, 150, ["Sigma near upper bound"])


def test_alignment_warnings_reach_the_plate_status_csv(tmp_path):
    """Reductions record warnings during alignment and replay them afterwards."""
    messages = []
    status = PlateStatus(lambda message, **kwargs: messages.append(message))
    status.initializeFilenames(["image001.fits"])
    status.initializeComparisonStarCount(1)
    image = make_star("annular", diameter=36)
    image[:, 200:] = make_star("gaussian", center=250.3)[:, 200:]
    coordinates = [[150, 150], [250, 250]]

    candidate = ex._fit_alignment_candidate_psfs(image, coordinates, False, False)
    with patch.object(ex, "plateStatus", status):
        ex._replay_parallel_alignment_warnings("image001.fits", candidate["warnings"])

    output = tmp_path / "plate_status.csv"
    status.writePlateStatus(str(output))
    with output.open(newline="") as file:
        header, row = list(csv.reader(file))
    flags = dict(zip(header, row))
    assert flags["unreliable_psf_target"] == "True"
    assert flags["unreliable_psf_comp1"] == "False"
    assert "The PSF fit for Target star looks unreliable" in messages[0]


def psf_row(sigma):
    return np.array([150.3, 150.3, 1500, sigma, sigma, 0, 500], dtype=float)


@pytest.mark.parametrize("sigma, warns", [(3.0, False), (8.0, True), (np.nan, True)])
def test_fast_mode_checks_the_fitted_shape(sigma, warns):
    image = make_star("gaussian")

    with patch.object(ex.plateStatus, "unreliablePSFFitWarning") as warning, \
            patch.object(ex, "_fit_seed_anchored_psf", return_value=psf_row(sigma)):
        ex.fit_centroid(image, [150, 150], 0, fast_mode=True)

    assert warning.called == warns


def test_rejected_fit_does_not_warn_when_another_fit_is_used():
    """The wide fit of a defocused star is rejected; a good second fit is used."""
    image = make_star("annular", diameter=36)

    with patch.object(ex.plateStatus, "unreliablePSFFitWarning") as warning, \
            patch.object(ex, "_fit_seed_anchored_psf", return_value=psf_row(3.0)):
        parameters = ex.fit_centroid(image, [150, 150], 0)

    assert parameters[3] == 3.0
    warning.assert_not_called()


def test_solver_failure_on_a_bright_star_triggers_warning():
    image = make_star("gaussian")

    with patch.object(ex.plateStatus, "unreliablePSFFitWarning") as warning, \
            patch.object(ex.plateStatus, "lowFluxAmplitudeWarning") as low_flux, \
            patch.object(ex, "_fit_bounded_photometry_psf", side_effect=ValueError("no fit")):
        parameters = ex.fit_centroid(image, [150, 150], 0)

    assert np.isnan(parameters[3])
    warning.assert_called_once()
    low_flux.assert_not_called()


def test_solver_failure_on_blank_sky_is_reported_once():
    image = np.random.default_rng(1).normal(500, 20, (301, 301))

    with patch.object(ex.plateStatus, "unreliablePSFFitWarning") as warning, \
            patch.object(ex.plateStatus, "lowFluxAmplitudeWarning") as low_flux, \
            patch.object(ex, "_fit_bounded_photometry_psf", side_effect=ValueError("no fit")):
        ex.fit_centroid(image, [150, 150], 0)

    low_flux.assert_called_once()
    warning.assert_not_called()


def test_probing_a_position_does_not_warn():
    """Checking the entered pixel against the WCS must not flag the target star."""
    image = make_star("annular", diameter=36)

    with patch.object(ex.plateStatus, "unreliablePSFFitWarning") as warning:
        ex.get_psf_fit_row(image, 150, 150)

    warning.assert_not_called()
