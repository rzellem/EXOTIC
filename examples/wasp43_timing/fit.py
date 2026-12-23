"""A single-event timing check using EXOTIC's exposure-integrated Claret model."""

from functools import lru_cache

import numpy as np

from exotic.api.limbdarkfast_cpp import claret_transit

DAY = 86400.0
# ExoClock IV, release D. Use this only to locate events and report O-C.
T0 = 2457650.409087
PERIOD = 0.813474057
SHIFTS = np.arange(-900, 901, 2, dtype=float)


@lru_cache(None)
def template(exposure, linear, ars):
    # Quadratic (linear, 0.20) written in the four-coefficient Claret basis.
    params = dict(
        per=PERIOD,
        tmid=0.0,
        rprs=0.1594,
        ars=ars,
        inc=82.11,
        ecc=0.0,
        omega=90.0,
        u0=0.0,
        u1=linear + 0.40,
        u2=0.0,
        u3=-0.20,
        _exposure_time_days=exposure / DAY,
    )
    t = np.arange(-3600.0, 3601.0)
    model = claret_transit(t / DAY, params, samples=11, tolerance=0.0)
    return t, np.log(model)


class Profile:
    """Profile out the baseline and transit amplitude at each trial midpoint."""

    def __init__(self, t, exposure, linear, ars=4.867, trend=None):
        self.t = np.asarray(t)
        if self.t.ndim != 1 or len(t) < 12 or not np.isfinite(t).all() or np.any(np.diff(t) <= 0):
            raise ValueError("Require ordered, finite observation times")
        ramp = self.t / 3600 if trend is None else trend
        self.design = np.column_stack((np.ones(len(t)), ramp))
        q = np.linalg.qr(self.design, mode="reduced")[0]
        # Interpolate a single native model at each of the trial midpoints.
        self.model = np.interp(self.t[None, :] - SHIFTS[:, None], *template(exposure, linear, ars))
        centered = self.model - (self.model @ q) @ q.T
        self.norm = np.linalg.norm(centered, axis=1)
        if self.norm.min() < 1.0e-6:
            raise ValueError("Missing transit coverage")
        # Projecting the template away from both baseline columns gives the
        # reduction in squared residuals as a squared dot product.
        self.projection = centered / self.norm[:, None]

    def scan(self, curves):
        y = np.atleast_2d(curves)
        if y.ndim != 2 or y.shape[1] != len(self.t) or not np.all(np.isfinite(y)):
            raise ValueError("Require one finite log flux for every exposure")
        power = np.maximum(y @ self.projection.T, 0.0) ** 2
        return power.argmax(axis=1), power

    def measure(self, y, seed=43, repeats=1000):
        y = np.asarray(y)
        if y.ndim != 1:
            raise ValueError("Expected a single light curve")
        indices, power = self.scan(y)
        i = indices[0]
        amp = np.sqrt(power[0, i]) / self.norm[i]
        signal = self.model[i] * amp
        base = self.design @ np.linalg.lstsq(self.design, y - signal, rcond=None)[0]
        fit = base + signal
        resid = y - fit
        variance = resid @ resid / (len(y) - 4)
        allowed = np.flatnonzero(power[0, i] - power[0] <= variance)
        if allowed[0] == 0 or allowed[-1] == len(SHIFTS) - 1 or np.any(np.diff(allowed) != 1):
            raise ValueError("Unbounded or disconnected timing interval")
        stats = dict(
            offset_s=SHIFTS[i],
            scatter_pct=100 * np.std(resid, ddof=1),
            depth_pct=100 * (1.0 - np.exp(signal.min())),
            profile_s=(SHIFTS[1] - SHIFTS[0]) / 2 + max(abs(SHIFTS[allowed] - SHIFTS[i])),
        )
        rng = np.random.default_rng(seed)
        errors = [stats["profile_s"]]
        for minutes in (5, 10, 20):
            size = min(len(y), max(1, round(minutes * 60 / np.median(np.diff(self.t)))))
            starts = rng.integers(0, len(y) - size + 1, (repeats, int(np.ceil(len(y) / size))))
            pick = (starts[:, :, None] + np.arange(size)).reshape(repeats, -1)[:, : len(y)]
            simulated = fit + resid[pick] * np.sqrt(len(y) / (len(y) - 4))
            j, _ = self.scan(simulated)
            error = np.quantile(abs(SHIFTS[j] - SHIFTS[i]), 0.6827)
            stats[f"block{minutes}_s"] = error
            errors.append(error)
        stats["error_s"] = max(errors)
        # A separate stress test preserves the full residual sequence, but
        # joins the ends artificially. These shifts are not independent draws.
        rotations = fit + np.stack([np.roll(resid, k) for k in range(len(y))])
        rotated, _ = self.scan(rotations)
        shifts = abs(SHIFTS[rotated] - SHIFTS[i])
        stats["rotations_within_30"] = int(np.count_nonzero(shifts <= 30))
        stats["rotation_p95_s"] = np.quantile(shifts, 0.95)
        return stats
