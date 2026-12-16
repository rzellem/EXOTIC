
"""Integration tests for PSF fit diagnostics."""

import numpy as np
from unittest.mock import patch
from exotic import exotic as ex


def make_star(kind, seed=42):
    """Generate a synthetic Gaussian or annular star."""
    rng = np.random.default_rng(seed)
    yy, xx = np.mgrid[0:301, 0:301]

    cx, cy = 150.3, 150.3
    background = 500.0

    if kind == "gaussian":
        signal = (
            1500 * np.exp(
                -((xx - cx)**2 + (yy - cy)**2) / (2 * 10**2)
            ) + background
        )
    else:
        radius = np.hypot(xx - cx, yy - cy)
        mask = (
            (radius <= 30) & (radius >= 0.35 * 30)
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
    assert warning.call_count >= 1
    assert "Sigma near upper bound" in str(
        warning.call_args
    )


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



def test_large_annular_stars_trigger_warnings():
    """Detect suspicious fits for large defocused stars."""
    rng = np.random.default_rng(1)
    yy, xx = np.mgrid[0:301, 0:301]
    center = 150.3

    for radius in (8, 12, 18, 25, 30):
        distance = np.hypot(
            xx - center, yy - center
        )

        mask = (
            (distance <= radius)
            & (distance >= 0.35 * radius)
        ).astype(float)

        signal = 2e6 * mask / mask.sum() + 500
        image = rng.normal(
            signal, np.sqrt(signal)
        )

        with patch.object(
            ex.plateStatus,
            "unreliablePSFFitWarning"
        ) as warning:
            ex.fit_centroid(
                image, [150, 150], 0, box=15
            )

        # Large annular stars reproduce the issue.
        if radius in (18, 25, 30):
            assert warning.called, (
                f"No warning for diameter "
                f"{2 * radius} pixels"
            )
