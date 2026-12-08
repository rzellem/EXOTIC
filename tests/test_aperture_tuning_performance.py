import numpy as np
import pytest
from astropy.io import fits

import exotic.exotic as exotic_module


@pytest.mark.parametrize("sigma", [1.3, 6.0])
def test_fixed_aperture_scale_uses_sample_median_including_broad_stars(sigma):
    rows = np.zeros((5, 7), dtype=float)
    rows[:, 3:5] = np.array([4.8918, sigma, sigma, sigma, np.nan])[:, None]
    psf_data = {"target": rows}

    scale = exotic_module.representative_aperture_sigma_from_psf_data(psf_data, range(5))

    assert scale == pytest.approx(sigma)
    assert exotic_module.ANNULUS_SIGMA_MAX * scale == pytest.approx(15.0 * sigma)


def test_fixed_aperture_scale_respects_comparison_only_estimation():
    target = np.zeros((3, 7), dtype=float)
    comp1 = target.copy()
    comp2 = target.copy()
    target[:, 3:5] = 7.0
    comp1[:, 3:5] = np.array([1.0, 1.2, 1.4])[:, None]
    comp2[:, 3:5] = np.array([1.2, 1.4, 1.6])[:, None]

    scale = exotic_module.representative_aperture_sigma_from_psf_data(
        {"target": target, "comp1": comp1, "comp2": comp2},
        range(3), comparison_indices=(0, 1),
    )

    assert scale == pytest.approx(1.3)


@pytest.mark.parametrize(("sigma", "expected_min", "expected_max", "expected_count"), [
    (0.5, 3.0, 3.0, 1),
    (1.0, 3.0, 4.71, 5),
    (3.0, 3.5325, 14.13, 5),
])
def test_fixed_coarse_and_refined_grids_respect_minimum_pixel_radius(
        sigma, expected_min, expected_max, expected_count):
    apertures = exotic_module.coarse_aperture_sigma_grid(sigma)
    radii = apertures * sigma
    assert len(radii) == expected_count
    assert radii[0] == pytest.approx(expected_min)
    assert radii[-1] == pytest.approx(expected_max)

    refined, _, _, _ = exotic_module.auto_tune_aperture_sigma_grid(
        apertures, np.array([8.0]), {}, 0, np.array([]), fixed_reference_sigma=sigma,
    )
    assert refined[0] * sigma >= expected_min - 1e-12
    assert refined[-1] * sigma <= expected_max + 1e-12
    if expected_count == 1:
        np.testing.assert_allclose(refined * sigma, [3.0])


def test_evenly_spaced_aperture_tuning_indices_span_full_sequence():
    indices = exotic_module.evenly_spaced_aperture_tuning_indices(524, max_frames=24)

    assert len(indices) == 24
    assert indices[0] == 0
    assert indices[-1] == 523
    assert np.all(np.diff(indices) >= 22)
    assert np.all(np.diff(indices) <= 23)


def test_centered_numpy_cutout_uses_local_slice_coordinates():
    image = np.arange(100, dtype=float).reshape(10, 10)

    cutout, local_x, local_y = exotic_module.centered_numpy_cutout(
        image,
        xc=5.25,
        yc=4.75,
        radius=2.0,
    )

    np.testing.assert_array_equal(cutout, image[2:8, 3:9])
    assert local_x == 2.25
    assert local_y == 2.75


def test_memmap_cutouts_require_identity_frame_processing():
    empty = np.empty((0, 0))

    assert exotic_module.can_memmap_aperture_tuning_cutouts(
        generalDark=empty,
        generalBias=empty,
        generalFlat=empty,
        demosaic_fmt=None,
        bad_pixel_reference=None,
    )
    assert not exotic_module.can_memmap_aperture_tuning_cutouts(
        generalDark=np.ones((2, 2)),
    )
    assert not exotic_module.can_memmap_aperture_tuning_cutouts(
        demosaic_fmt="RGGB",
    )
    assert not exotic_module.can_memmap_aperture_tuning_cutouts(
        bad_pixel_reference={"coord_x": np.array([1]), "coord_y": np.array([1])},
    )


def test_fits_header_memmap_guard_rejects_scaled_images():
    assert exotic_module.fits_header_supports_memmap({"BITPIX": -32})
    assert not exotic_module.fits_header_supports_memmap({"BSCALE": 2.0})
    assert not exotic_module.fits_header_supports_memmap({"BZERO": 32768})


def test_missing_first_image_is_lazy_loaded_for_multiprocess_fov_plot(monkeypatch):
    expected = np.arange(16, dtype=float).reshape(4, 4)
    captured = {}

    def fake_load(file_name, *args, **kwargs):
        captured["file_name"] = file_name
        captured["bad_pixel_reference"] = kwargs["bad_pixel_reference"]
        return expected

    monkeypatch.setattr(exotic_module, "load_calibrated_reduction_image", fake_load)

    retained = exotic_module.ensure_first_reduction_image_for_fov(
        None,
        "first.fits",
        None,
        None,
        None,
        None,
        None,
        None,
        bad_pixel_reference="bad-pixel-map",
    )

    assert retained is expected
    assert captured == {
        "file_name": "first.fits",
        "bad_pixel_reference": "bad-pixel-map",
    }


def test_alignment_worker_memmap_path_skips_full_frame_calibration(tmp_path, monkeypatch):
    frame_path = tmp_path / "frame.fits"
    expected = np.arange(100, dtype=np.float32).reshape(10, 10)
    fits.PrimaryHDU(expected).writeto(frame_path)
    empty = np.empty((0, 0))
    exotic_module._ALIGNMENT_POOL_CONTEXT = {
        "generalDark": empty,
        "generalBias": empty,
        "generalFlat": empty,
        "demosaic_fmt": None,
        "demosaic_out": None,
        "demosaic_mult": None,
        "bad_pixel_reference": None,
    }
    monkeypatch.setattr(
        exotic_module,
        "apply_cals",
        lambda *_args, **_kwargs: (_ for _ in ()).throw(
            AssertionError("identity memmap path must not calibrate the full image")
        ),
    )

    header, image = exotic_module._load_alignment_worker_frame(str(frame_path))

    assert header["NAXIS1"] == 10
    np.testing.assert_array_equal(image[2:5, 3:7], expected[2:5, 3:7])


def test_aperture_tuning_cutout_grid_matches_direct_local_measurement():
    y, x = np.indices((41, 41), dtype=float)
    image = 100.0 + 5000.0 * np.exp(-((x - 20.2) ** 2 + (y - 19.8) ** 2) / (2.0 * 2.0 ** 2))
    frame = {
        "frame_sigma": 2.0,
        "stars": {
            "comp1": {
                "data": image,
                "xc": 20.2,
                "yc": 19.8,
                "sigma": 2.0,
            }
        },
    }
    apertures = np.array([2.5, 3.0])
    annuli = np.array([6.0, 8.0])

    result = exotic_module.populate_aperture_tuning_data_from_cutouts(
        [frame],
        apertures,
        annuli,
        comparison_indices=(0,),
        adaptive_apertures=True,
        reference_sigma=2.0,
    )
    expected_flux, expected_bg = exotic_module.compute_star_aperture_grid(
        image,
        1,
        20.2,
        19.8,
        apertures * 2.0,
        annuli * 2.0,
        sigma_hint=2.0,
    )

    np.testing.assert_allclose(result["comp1"][0], expected_flux)
    np.testing.assert_allclose(result["comp1_bg"][0], expected_bg)


@pytest.mark.parametrize("processing", ["memmap", "scaled_fits", "dark_and_repair"])
def test_aperture_tuning_flags_only_affected_star_from_raw_pixels(tmp_path, processing):
    positions = [(15, 20), (35, 20)]
    paths = []
    for i in range(2):
        dtype = np.uint16 if processing == "scaled_fits" else float
        pixels = np.full((41, 51), 200, dtype=dtype)
        for j, (x, y) in enumerate(positions):
            pixels[y, x] = 950 if i == j else 900
        path = tmp_path / f"frame{i}.fits"
        fits.writeto(path, pixels, fits.Header({"EXPTIME": 1.0}))
        paths.append(path)

    psf = {
        f"comp{i + 1}": np.tile([x, y, 750, 1.0, 1.0, 200, 0], (2, 1))
        for i, (x, y) in enumerate(positions)
    }
    dark = repair = None
    if processing == "dark_and_repair":
        dark = np.full((41, 51), 100.0)
        defects = np.zeros(dark.shape, dtype=bool)
        for x, y in positions:
            defects[y, x] = True
        repair = {"mask": defects, "detect_low": False}
    frames, _, saturated = exotic_module.build_aperture_tuning_cutouts(
        paths, [0, 1], psf, [0, 1], False, 1.0, generalDark=dark,
        bad_pixel_reference=repair, reject_overexposed=True, overexposure_threshold=900.0,
    )
    if repair is not None:
        assert np.max(frames[0]["stars"]["comp1"]["data"]) < 900.0
    np.testing.assert_array_equal(saturated["comp1"], [True, False])
    np.testing.assert_array_equal(saturated["comp2"], [False, True])
    data = exotic_module.populate_aperture_tuning_data_from_cutouts(
        frames, [3.0], [0.0], [0, 1], False, 1.0,
    )
    for i in range(len(frames)):
        exotic_module.apply_overexposure_masks_to_aperture_frame(data, i, False, saturated)
    np.testing.assert_array_equal(np.isfinite(data["comp1"][:, 0, 0]), [False, True])
    np.testing.assert_array_equal(np.isfinite(data["comp2"][:, 0, 0]), [True, False])


def test_image_process_pool_uses_spawn_context_on_windows(monkeypatch):
    captured = {}

    class FakeProcessPool:
        def __init__(self, *args, **kwargs):
            captured["args"] = args
            captured["kwargs"] = kwargs

    fake_context = object()
    monkeypatch.setattr(exotic_module.sys, "platform", "win32")
    monkeypatch.setattr(exotic_module.multiprocessing, "get_context", lambda mode: fake_context)
    monkeypatch.setattr(exotic_module, "_ProcessPoolExecutor", FakeProcessPool)

    executor = exotic_module.ImageProcessPoolExecutor(max_workers=3)

    assert isinstance(executor, FakeProcessPool)
    assert captured["kwargs"]["max_workers"] == 3
    assert captured["kwargs"]["mp_context"] is fake_context
