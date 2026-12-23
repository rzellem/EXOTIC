"""Independent single-event fits from TESS target pixels, without PDCSAP."""

import numpy as np
from astropy.io import fits

from .fit import DAY, PERIOD, T0, Profile

PRODUCTS = {
    9: "tess2019058134432-s0009-0000000036734222-0139-s_tp.fits",
    35: "tess2021039152502-s0035-0000000036734222-0205-s_tp.fits",
    62: "tess2023043185947-s0062-0000000036734222-0254-s_tp.fits",
    89: "tess2025042113628-s0089-0000000036734222-0286-s_tp.fits",
    100: "tess2026033082000-s0100-0000000036734222-0302-s_tp.fits",
}


def read(path, sector):
    with fits.open(path) as hdus:
        primary = hdus[0].header
        h = hdus["PIXELS"].header
        if (
            primary["TICID"] != 36734222
            or primary["SECTOR"] != sector
            or h["TIMESYS"] != "TDB"
            or h["TIMEREF"] != "SOLARSYSTEM"
            or h["TIMEPIXR"] != 0.5
            or abs(h["TIMEDEL"] * DAY - 120) > 0.01
        ):
            raise ValueError("Unexpected target or TESS clock")
        data = hdus["PIXELS"].data
        # FLUX is already background subtracted. TIME is already barycentric.
        aperture = (hdus["APERTURE"].data & 2) != 0
        if not np.any(aperture):
            raise ValueError("No optimal aperture")
        t = data["TIME"] + h["BJDREFI"] + h["BJDREFF"]
        flux = data["FLUX"][:, aperture].sum(axis=1, dtype=float)
        good = (data["QUALITY"] == 0) & np.isfinite(t + flux) & (flux > 0)
        return t[good], flux[good]


def covered(x):
    # ExoClock duration 1.23 h. Require both baselines and check gaps up to
    # each edge even when no measurements fall exactly at contact.
    half = 2214.0
    inside = x[np.abs(x) <= half]
    return (
        min(sum(x < -half), sum(x > half)) >= 15
        and len(inside) >= 30
        and np.max(np.diff(np.r_[-half, inside, half])) <= 365
    )


def events(directory):
    for sector, name in PRODUCTS.items():
        t, flux = read(directory / name, sector)
        for epoch in range(int(np.ceil((t.min() - T0) / PERIOD)), int((t.max() - T0) / PERIOD) + 1):
            pred = T0 + epoch * PERIOD
            offset = (t - pred) * DAY
            use = abs(offset) < 2214 + 3600
            x = offset[use]
            row = dict(sector=sector, epoch=epoch, n=len(x), predicted_bjd=pred)
            if not covered(x):
                yield dict(row, status="coverage")
                continue
            y = np.log(flux[use] / np.median(flux[use]))
            result = Profile(x, 120, 0.30).measure(y, seed=epoch, repeats=400)
            yield dict(row, status="measured", **result)
