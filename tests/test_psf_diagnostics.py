
"""Unit tests for PSF parameter diagnostics."""

import numpy as np
from exotic.psf_diagnostics import diagnose_psf_parameters


LOWER = [0, 0, 0, 0.5, 0.5, -0.785, 0]
UPPER = [100, 100, 1e7, 20, 20, 0.785, 5000]


def test_valid_parameters():
    """Valid parameters should not trigger warnings."""
    p = [50, 50, 1500, 5, 5, 0, 500]

    warnings = diagnose_psf_parameters(
        p, LOWER, UPPER
    )

    assert warnings == []


def test_sigma_lower_bound():
    """Detect sigma at lower optimization bound."""
    p = [50, 50, 1000, 0.5, 5, 0, 500]

    warnings = diagnose_psf_parameters(
        p, LOWER, UPPER
    )

    assert "Sigma near lower bound" in warnings


def test_sigma_upper_bound():
    """Detect sigma at upper optimization bound."""
    p = [50, 50, 1000, 20, 20, 0, 500]

    warnings = diagnose_psf_parameters(
        p, LOWER, UPPER
    )

    assert "Sigma near upper bound" in warnings


def test_zero_amplitude():
    """Detect nearly zero Gaussian amplitude."""
    p = [50, 50, 0, 5, 5, 0, 500]

    warnings = diagnose_psf_parameters(
        p, LOWER, UPPER
    )

    assert "Near-zero or negative amplitude" in warnings


def test_invalid_parameters():
    """Detect non-finite PSF parameters."""
    p = [np.nan, 50, 1000, 5, 5, 0, 500]

    warnings = diagnose_psf_parameters(
        p, LOWER, UPPER
    )

    assert "Invalid PSF parameters" in warnings


def test_custom_sigma_bounds():
    """The diagnostic must respect supplied optimizer bounds."""
    lower = [0, 0, 0, 2, 2, -0.785, 0]
    upper = [100, 100, 1e7, 12, 12, 0.785, 5000]
    p = [50, 50, 1000, 12, 5, 0, 500]

    warnings = diagnose_psf_parameters(
        p, lower, upper
    )

    assert "Sigma near upper bound" in warnings


def test_invalid_bounds_shape():
    """Bounds with an invalid shape must raise ValueError."""
    import pytest

    p = [50, 50, 1000, 5, 5, 0, 500]

    with pytest.raises(ValueError):
        diagnose_psf_parameters(
            p, [0, 0], UPPER
        )
