"""Shared timing diagnostics. All mid-times must use one time standard, in days."""

from statistics import NormalDist

import matplotlib.pyplot as plt
import numpy as np


def _oc_quantiles(fit, epochs, keys, levels):
    """Project joint, equal-weight UltraNest draws relative to the linear ephemeris."""
    samples = np.asarray(fit.results['samples'])
    periods = samples[:, 0] - fit.parameters[keys[0]]
    offsets = samples[:, 1] - fit.parameters[keys[1]]
    # Limit the temporary array when the posterior contains many draws.
    bands = np.empty((len(levels), len(epochs)))
    for start in range(0, len(epochs), 32):
        chunk = slice(start, start + 32)
        x = epochs[chunk, None]
        oc = offsets + x * periods
        if len(keys) == 3:
            oc += 0.5 * x**2 * samples[:, 2]
        bands[:, chunk] = np.quantile(oc, levels, axis=1)
    return bands * 1440.


def _prior_quantiles(fit, epochs, keys, levels):
    """The input prior supplies independent (value, uncertainty) pairs."""
    p, t = keys[:2]
    period, period_err = fit.prior[p]
    t0, t0_err = fit.prior[t]
    # Align the same transits, including priors quoted at another reference epoch.
    x = epochs + np.rint((fit.parameters[t] - t0) / period)
    offset = (t0 - fit.parameters[t]) + x * period - epochs * fit.parameters[p]
    variance = t0_err**2 + (x * period_err)**2
    if len(keys) == 3:
        decay, decay_err = fit.prior.get(keys[2], (0., 0.))
        offset += 0.5 * x**2 * decay
        variance += (0.5 * x**2 * decay_err)**2
    normal = NormalDist()
    z = np.array([normal.inv_cdf(q) for q in levels])
    return (offset + z[:, None] * np.sqrt(variance)) * 1440.


def plot_timing_bands(ax, fit, epochs, keys, show_2sigma, prior_name, ylim):
    sigma = 2 if show_2sigma else 1
    normal = NormalDist()
    levels = [normal.cdf(-sigma), normal.cdf(sigma), 0.01, 0.99]
    low, high, lower, upper = _oc_quantiles(fit, epochs, keys, levels)
    label = rf'($\pm$ {sigma}$\sigma$)'
    ax.fill_between(epochs, low, high, alpha=0.2, color='k', label='Uncertainty ' + label)
    limits = np.array([lower.min(), upper.max()])
    if ylim == 'diff':
        ax.set_ylim(limits)
    if fit.prior:
        low, high, lower, upper = _prior_quantiles(fit, epochs, keys, levels)
        ax.fill_between(epochs, low, high, alpha=0.1, color='r', label=f'{prior_name} {label}')
        prior_limits = np.array([lower.min(), upper.max()])
        if ylim == 'prior':
            ax.set_ylim(prior_limits)
        elif ylim == 'average':
            ax.set_ylim((limits + prior_limits) / 2)

    period = fit.parameters[keys[0]]
    ax2 = ax.twiny()
    ax2.set_xlim(ax.get_xlim())
    ticks = ax.get_xticks()
    ax2.set_xticks(ticks)
    ax2.set_xticklabels(np.round(ticks * period, 1))
    ax2.set_xlim(ax.get_xlim())
    ax2.set_xlabel(f"Days from {fit.parameters[keys[1]]:.1f} (input time scale)", fontsize=14)


def _spectrum(epochs, residuals, errors, minimum, maximum):
    from astropy.timeseries import LombScargle

    if not 0 < minimum < maximum or not np.isfinite(maximum):
        raise ValueError("Expected a finite period range with 0 < minimum < maximum")
    ls = LombScargle(epochs, residuals, dy=errors)
    limits = dict(minimum_frequency=1. / maximum, maximum_frequency=1. / minimum)
    freq, power = ls.autopower(**limits, samples_per_peak=20)
    valid = np.isfinite(power) & (freq > 0)
    if not valid.any():
        raise ValueError("No finite periodogram powers in the requested period range")
    periods, power = 1. / freq[valid], power[valid]
    peak = periods[np.argmax(power)]
    threshold = ls.false_alarm_level(0.01, method='davies', **limits)
    return periods, power, peak, threshold


def _basis(x, *periods):
    columns = [np.ones_like(x), x]
    for period in periods:
        angle = 2 * np.pi * x / period
        columns.extend([np.sin(angle), np.cos(angle)])
    return np.column_stack(columns)


def _plot_component(ax, fit, result, period, columns, color):
    """Fold one component after subtracting the remaining terms of the same fit."""
    phase = np.linspace(0., 1., 1000)
    basis = _basis(phase, 1.)[:, 2:]
    curve = basis @ result.params[columns]
    # The inverse-variance WLS weights use known timing uncertainties.
    covariance = result.normalized_cov_params[columns, columns]
    variance = np.sum((basis @ covariance) * basis, axis=1)
    std = np.sqrt(np.maximum(0., variance))
    for sigma, alpha in [(1, 0.3), (3, 0.1)]:
        ax.fill_between(phase, (curve - sigma*std)*1440, (curve + sigma*std)*1440,
                        color=color, alpha=alpha, label=f'{sigma}-sigma region')
    isolated = result.resid + result.model.exog[:, columns] @ result.params[columns]
    ax.errorbar(fit.epochs / period % 1, isolated * 1440, yerr=fit.dataerr * 1440,
                ls='none', marker='.', color='black', label='Data minus other terms')
    ax.plot(phase, curve * 1440, color=color)
    ax.set_xlabel(f'Phase (period {period:.2f} epochs)')
    ax.set_ylabel('O-C [min]')


def plot_periodogram(fit, minper, maxper, minper2, maxper2):
    """Search sequentially, then fit both Fourier components and the ephemeris together."""
    import statsmodels.api as sm

    x = fit.epochs
    span = np.ptp(x)
    if span <= 0:
        raise ValueError("A period search needs more than one distinct epoch")
    minper = minper or max(3., 2. * np.diff(np.sort(x)).min())
    maxper = maxper or 3. * span
    # Center absolute dates to avoid losing precision in small timing residuals.
    times = fit.data - np.mean(fit.data)
    weights = 1. / fit.dataerr**2
    linear = sm.WLS(times, _basis(x), weights=weights).fit()
    fit.periods, fit.power, first, threshold = _spectrum(
        x, linear.resid, fit.dataerr, minper, maxper)
    single = sm.WLS(times, _basis(x, first), weights=weights).fit()
    maxper2 = maxper2 or 2. * span
    if not minper2:
        minper2 = 2.1 * first if 2.1 * first < maxper2 else minper
    periods2, power2, second, threshold2 = _spectrum(
        x, single.resid, fit.dataerr, minper2, maxper2)
    joint = sm.WLS(times, _basis(x, first, second), weights=weights).fit()
    fit.best_periods = np.array([first, second])
    # Preserve the public order (sin1, cos1, sin2, cos2, residual offset).
    fit.coeffs = np.r_[joint.params[2:], joint.params[0] - linear.params[0]]
    fit.amplitudes = np.hypot(fit.coeffs[:4:2], fit.coeffs[1:4:2])

    fig, ax = plt.subplots(4, figsize=(10, 14))
    ax[0].set_title('Lomb-Scargle Periodogram')
    for periods, power, peak, level, color, label in [
            (fit.periods, fit.power, first, threshold, 'red', 'Linear residuals'),
            (periods2, power2, second, threshold2, 'teal', 'Data - Fourier Fit 1')]:
        ax[0].semilogx(periods, power, color=color, label=label)
        peak_label = f'Period {peak:.2f} epochs'
        if np.max(power) < level:
            peak_label += ' (below 1% FAP threshold)'
        ax[0].axvline(peak, color=color, alpha=0.75, label=peak_label)
        ax[0].axhline(level, color=color, ls='--', label=f'1% FAP ({level:.2f})')
    ax[0].set_xlabel('Period [epoch]')
    ax[0].set_ylabel('Power')

    grid = np.linspace(x.min(), x.max(), 1000)
    ax[1].errorbar(x, linear.resid * 1440, yerr=fit.dataerr * 1440,
                   ls='none', marker='.', color='black', label='Data')
    reference = _basis(grid) @ linear.params
    for result, periods, color, label in [
            (linear, (), 'black', 'Linear'),
            (single, (first,), 'red', 'Fourier Fit 1'),
            (joint, (first, second), 'teal', 'Fourier Fit 2')]:
        curve = _basis(grid, *periods) @ result.params - reference
        ax[1].plot(grid, curve * 1440, color=color, label=f'{label} (BIC {result.bic:.2f})')
    ax[1].set_xlabel('Epoch')
    ax[1].set_ylabel('O-C [min]')
    _plot_component(ax[2], fit, joint, first, slice(2, 4), 'red')
    _plot_component(ax[3], fit, joint, second, slice(4, 6), 'teal')
    for panel in ax:
        panel.grid(True, ls='--')
        panel.legend(loc='best')
    return fig, ax
