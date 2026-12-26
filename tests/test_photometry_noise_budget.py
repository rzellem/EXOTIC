"""Check the detector-noise contribution to measured photometric uncertainties."""

import numpy as np
import pytest
from astropy.io.fits import Header

from exotic import exotic as runtime


@pytest.mark.parametrize(
    "detector_metadata",
    [
        {"read_noise_electrons": 10.0},
        {"dark_current_electrons_per_second_per_pixel": 10.0},
    ],
    ids=["read", "dark"],
)
def test_measured_scatter_already_contains_detector_noise(detector_metadata):
    # N=25, M=100, g=2, t=10. Both detector terms give 25 ADU²/pixel.
    budget = runtime.compute_photometry_noise_budget(
        0.0, 5.0, 25.0, 100.0, exposure_s=10.0,
        noise_config={"gain_e_per_adu": 2.0, **detector_metadata},
    )
    expected_variance = 25 * 25 + (np.pi / 2) * 25**2 * 25 / 100
    assert budget["total"] ** 2 == pytest.approx(expected_variance)
    assert budget["sky_aperture"] ** 2 == pytest.approx(625.0)
    assert budget["sky_estimate"] ** 2 == pytest.approx(expected_variance - 625.0)
    assert budget["read"] == budget["dark"] == 0.0


@pytest.mark.parametrize("sky_sigma, sky_pixels", [(np.nan, 0), (0.0, 0), (0.0, 100)])
def test_detector_metadata_is_used_without_positive_scatter(sky_sigma, sky_pixels):
    budget = runtime.compute_photometry_noise_budget(
        100.0, sky_sigma, 25.0, sky_pixels, exposure_s=10.0,
        noise_config={
            "gain_e_per_adu": 2.0,
            "read_noise_electrons": 10.0,
            "dark_current_electrons_per_second_per_pixel": 10.0,
        },
    )
    assert budget["source"] ** 2 == pytest.approx(50.0)
    assert budget["total"] ** 2 == pytest.approx(50.0 + 625.0 + 625.0)
    assert budget["read"] == pytest.approx(25.0)
    assert budget["dark"] == pytest.approx(25.0)


@pytest.fixture
def image_and_configs():
    y, x = np.indices((51, 51))
    frame = 100.0 + 7.0 * (2 * ((x + y) % 2) - 1)
    frame[25, 25] += 600.0
    header = Header({"EGAIN": 2.0, "RDNOISE": 12.0, "DARKCURR": 2.0})
    return (
        frame,
        runtime.noise_budget_config_from_info({}, Header({"EGAIN": 2.0})),
        runtime.noise_budget_config_from_info({}, header),
    )


@pytest.mark.parametrize("backend", ["python", "cpp"])
@pytest.mark.parametrize("fast", [False, True], ids=["exact", "center"])
def test_same_aperture_pixels_have_same_error_with_detector_metadata(
    monkeypatch, image_and_configs, backend, fast,
):
    monkeypatch.setattr(runtime, "_PHOTOMETRY_BACKEND", backend)
    frame, config_without, config_with = image_and_configs

    def grid(config):
        return runtime.compute_star_aperture_grid(
            frame, 0, 25, 25, [4.5], [6.0], fast_mode=fast,
            sigma_hint=1.5, noise_config=config, exposure_s=10.0, return_noise=True,
        )

    flux_without, sky_without, budget_without = grid(config_without)
    flux_with, sky_with, budget_with = grid(config_with)
    np.testing.assert_array_equal(flux_with, flux_without)
    np.testing.assert_array_equal(sky_with, sky_without)
    assert budget_with["sky_aperture"].item() > 0
    assert budget_with["total"].item() == pytest.approx(budget_without["total"].item())


@pytest.mark.parametrize("backend", ["python", "cpp"])
def test_aperture_without_annulus_keeps_read_and_dark(monkeypatch, image_and_configs, backend):
    monkeypatch.setattr(runtime, "_PHOTOMETRY_BACKEND", backend)
    frame, _, config = image_and_configs
    _, _, budget = runtime.compute_star_aperture_grid(
        frame, 0, 25, 25, [4.5], [0.0], fast_mode=True,
        noise_config=config, exposure_s=10.0, return_noise=True,
    )
    y, x = np.indices(frame.shape)
    n_pixels = np.count_nonzero((x - 25)**2 + (y - 25)**2 < 4.5**2)
    assert budget["sky_aperture"].item() == budget["sky_estimate"].item() == 0.0
    assert budget["read"].item() ** 2 == pytest.approx(n_pixels * (12 / 2) ** 2)
    assert budget["dark"].item() ** 2 == pytest.approx(n_pixels * 2 * 10 / 2**2)


@pytest.mark.parametrize("backend", ["python", "cpp"])
def test_same_psf_annulus_has_same_error_with_detector_metadata(monkeypatch, image_and_configs, backend):
    monkeypatch.setattr(runtime, "_PHOTOMETRY_BACKEND", backend)
    frame, config_without, config_with = image_and_configs
    row = [25.0, 25.0, 100.0, 1.5, 1.8, 0.0, 100.0]
    without_metadata = runtime.compute_psf_noise_budget_for_row(
        frame, row, 0, noise_config=config_without, exposure_s=10.0,
    )
    with_metadata = runtime.compute_psf_noise_budget_for_row(
        frame, row, 0, noise_config=config_with, exposure_s=10.0,
    )
    assert with_metadata["sky_aperture"] > 0
    assert with_metadata["read"] == with_metadata["dark"] == 0.0
    assert with_metadata["total"] == pytest.approx(without_metadata["total"])
