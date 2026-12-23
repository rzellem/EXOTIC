"""Offline checks for the WASP-43 b pixel example. No archive or catalogue calls."""

import numpy as np
import pytest
from astropy.io import fits

from examples.wasp43_timing import lco, tess
from examples.wasp43_timing.fit import Profile, template


def test_timing_recovers_both_signs_with_free_slope():
    t = np.arange(-5500.0, 5501.0, 63.0)
    fit = Profile(t, 60, 0.40)
    for shift in (-183.0, 117.0):
        flux = np.interp(t - shift, *template(60, 0.40, 4.867)) * 0.95 + 0.03 + 0.000002 * t
        result = fit.measure(flux, repeats=40)
        assert abs(result["offset_s"] - shift) <= 2
        assert 2.4 < result["depth_pct"] < 3
        assert result["error_s"] >= result["profile_s"]
        assert result["rotations_within_30"] == len(t)
        assert result["rotation_p95_s"] <= 2


def test_timing_has_no_forced_midpoint():
    t = np.arange(-5500.0, 5501.0, 63.0)
    profile = Profile(t, 60, 0.4)
    with pytest.raises(ValueError, match="Unbounded"):
        profile.measure(np.zeros_like(t))
    with pytest.raises(ValueError, match="ordered"):
        Profile(t[::-1], 60, 0.4)
    with pytest.raises(ValueError, match="finite"):
        profile.measure(np.full_like(t, np.nan))


def test_reject_partial_or_gapped_events():
    times = np.arange(-5700.0, 5701.0, 120.0)
    assert tess.covered(times)
    assert not tess.covered(times[times < 2100])
    assert not tess.covered(times[abs(times + 1850) > 320])


def test_lco_unique_matches_and_one_based_centers():
    ra, dec = np.array(list(lco.STARS.values())).T
    index = np.arange(len(ra))
    data = dict(ra=ra.copy(), dec=dec, xwin=index + 1.0, ywin=index + 6.0, flag=index * 0)
    x, y = lco.locate(data)
    np.testing.assert_equal(x, index)
    np.testing.assert_equal(y, index + 5)
    data["ra"][0] += 1.0
    with pytest.raises(ValueError, match="match"):
        lco.locate(data)


def test_lco_sky_subtraction_and_mask():
    from types import SimpleNamespace

    ra, dec = np.array(list(lco.STARS.values())).T
    i = np.arange(len(ra))
    x, y = 30 + 60 * (i % 4), 30 + 60 * (i // 4)
    catalog = dict(ra=ra, dec=dec, xwin=x + 1, ywin=y + 1, flag=0 * i)
    science = np.full((250, 250), 100.0)
    science[y, x] += 1000 + i
    mask = np.zeros_like(science, dtype=bool)
    header = dict(
        SITEID="lsc",
        INSTRUME="sq34",
        FILTER="rp",
        TIMESYS="UTC",
        EXPTIME=60.0,
        REQNUM="4131248",
        RLEVEL=91,
        WCSERR=0,
        L1STATBI=1,
        L1STATDA=1,
        L1STATFL=1,
        SATURATE=46200.0,
    )
    hdus = dict(
        CAT=SimpleNamespace(data=catalog),
        SCI=SimpleNamespace(data=science, header=header),
        BPM=SimpleNamespace(data=mask),
    )
    counts, _ = lco.extract(hdus)
    for values in counts:
        np.testing.assert_allclose(values, 1000 + i)
    mask[y[0], x[0]] = True
    with pytest.raises(ValueError, match="Masked"):
        lco.extract(hdus)


def test_tess_mask_and_barycentric_time(tmp_path):
    primary = fits.PrimaryHDU()
    primary.header.update(TICID=36734222, SECTOR=100)
    columns = [
        fits.Column(name="TIME", format="D", array=[1.0, 2.0, 3.0]),
        fits.Column(name="QUALITY", format="J", array=[0, 1, 0]),
        fits.Column(
            name="FLUX",
            format="4E",
            dim="(2,2)",
            array=[[1, 2, 3, 4], [5, 6, 7, 8], [9, 10, np.nan, 12]],
        ),
    ]
    pixels = fits.BinTableHDU.from_columns(columns, name="PIXELS")
    pixels.header.update(
        TIMESYS="TDB",
        TIMEREF="SOLARSYSTEM",
        TIMEPIXR=0.5,
        TIMEDEL=120 / 86400,
        BJDREFI=2457000,
        BJDREFF=0.0,
    )
    aperture = fits.ImageHDU(np.array([[33, 43], [43, 37]]), name="APERTURE")
    path = tmp_path / "test.fits"
    fits.HDUList([primary, pixels, aperture]).writeto(path)
    time, flux = tess.read(path, 100)
    np.testing.assert_equal(time, [2457001.0])
    np.testing.assert_equal(flux, [5.0])
    with pytest.raises(ValueError, match="target"):
        tess.read(path, 89)
