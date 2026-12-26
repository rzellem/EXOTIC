"""Parameter-based diagnostics for potentially unreliable PSF fits."""

import numpy as np


def diagnose_psf_parameters(parameters, lower_bounds, upper_bounds,
                            tolerance=0.01):
    """Return warnings for suspicious Gaussian PSF parameters.

    Parameters
    ----------
    parameters : array-like
        Seven fitted PSF parameters.
    lower_bounds, upper_bounds : array-like
        Bounds used by the fitting optimizer.
    tolerance : float
        Absolute tolerance for detecting parameters near bounds.

    Returns
    -------
    list of str
        Descriptions of potentially unreliable fit parameters.
    """
    p = np.asarray(parameters, dtype=float)
    lower = np.asarray(lower_bounds, dtype=float)
    upper = np.asarray(upper_bounds, dtype=float)

    if p.shape != (7,) or not np.all(np.isfinite(p)):
        return ["Invalid PSF parameters"]

    if lower.shape != (7,) or upper.shape != (7,):
        raise ValueError("PSF bounds must contain seven values")

    warnings = []

    if p[2] <= 1e-6:
        warnings.append("Near-zero or negative amplitude")

    if np.any(p[3:5] <= lower[3:5] + tolerance):
        warnings.append("Sigma near lower bound")

    if np.any(p[3:5] >= upper[3:5] - tolerance):
        warnings.append("Sigma near upper bound")

    return warnings
