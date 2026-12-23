"""Extract a fixed, full public WASP-43 b observation from LCO request 4131248."""

import numpy as np
from astropy import units as u
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers

# Gaia DR3 at the date of observation, degrees. Target, six references, then
# independent checks. Reference selection uses no transit fit or expected depth.
STARS = {
    "3767805209112436736": (154.9080602, -9.8065560),
    "3767803731644238080": (154.7819513, -9.8743271),
    "3768178394526564352": (155.1077707, -9.7820343),
    "3768198559397739008": (154.8483734, -9.6071555),
    "3767804491853336192": (154.8768277, -9.8495028),
    "3768202549422565760": (155.0139195, -9.5710865),
    "3767815796207264128": (154.7311013, -9.8501026),
    "3768129431899623424": (155.1015117, -9.8686688),
    "3767815654472900864": (154.6797715, -9.8496941),
    "3768193718969813888": (154.8895655, -9.6962323),
    "3768183239249603968": (155.0905009, -9.6724696),
    "3767751779719278208": (155.0206898, -10.0101122),
    "3767800059447134592": (154.9657952, -9.9341470),
}
RADII = (10, 8, 12)
NAMES = [f"lsc0m476-sq34-20260311-{i:04d}-e91.fits.fz" for i in range(122, 301)]


def locate(catalog):
    ra, dec = np.array(list(STARS.values())).T
    distance = 3600 * np.hypot(
        (catalog["ra"][:, None] - ra) * np.cos(np.deg2rad(dec)), catalog["dec"][:, None] - dec
    )
    matches = distance < 1.0
    if not (matches.sum(axis=0) == 1).all() or np.any(matches.sum(axis=1) > 1):
        raise ValueError("Missing or ambiguous catalogue match")
    idx = matches.argmax(axis=0)
    if np.any(catalog["flag"][idx] != 0):
        raise ValueError("Flagged source")
    # BANZAI CAT uses one-based FITS pixel coordinates.
    return catalog["xwin"][idx] - 1.0, catalog["ywin"][idx] - 1.0


def extract(hdus):
    header = hdus["SCI"].header
    expected = {
        "SITEID": "lsc",
        "INSTRUME": "sq34",
        "FILTER": "rp",
        "TIMESYS": "UTC",
        "EXPTIME": 60.0,
        "REQNUM": "4131248",
        "RLEVEL": 91,
        "WCSERR": 0,
        "L1STATBI": 1,
        "L1STATDA": 1,
        "L1STATFL": 1,
    }
    if any(header.get(k) != v for k, v in expected.items()):
        raise ValueError("Unexpected observing or calibration metadata")
    x, y = locate(hdus["CAT"].data)
    if not (
        np.all(np.isfinite(x + y)) and min(x.min(), y.min()) >= 25 and max(x.max(), y.max()) < 2375
    ):
        raise ValueError("Aperture crosses the detector edge")
    dy, dx = np.mgrid[-25:26, -25:26].reshape(2, -1)
    rows = np.rint(y).astype(int)[:, None] + dy
    cols = np.rint(x).astype(int)[:, None] + dx
    r2 = (rows - y[:, None]) ** 2 + (cols - x[:, None]) ** 2
    flux = hdus["SCI"].data[rows, cols].astype(float)
    bad = (hdus["BPM"].data[rows, cols] != 0) | ~np.isfinite(flux) | (flux >= header["SATURATE"])
    if np.any(bad & (r2 < 13**2)):
        raise ValueError("Masked or saturated source pixel")
    annulus = (r2 >= 16**2) & (r2 <= 24**2) & ~bad
    sky = np.where(annulus, flux, np.nan)
    for _ in range(3):
        med = np.nanmedian(sky, axis=1, keepdims=True)
        sigma = 1.4826 * np.nanmedian(abs(sky - med), axis=1, keepdims=True)
        sky = np.where(abs(sky - med) <= 3 * sigma, sky, np.nan)
    if np.min(np.sum(np.isfinite(sky), axis=1)) < 500:
        raise ValueError("Insufficient sky")
    clean = np.where(bad, 0.0, flux - np.nanmean(sky, axis=1, keepdims=True))
    # Linear fractional weights only at the outer boundary of the aperture.
    radius = np.sqrt(r2)
    counts = np.array([(clean * np.clip(r + 0.5 - radius, 0, 1)).sum(axis=1) for r in RADII])
    if not np.all(np.isfinite(counts) & (counts > 0)):
        raise ValueError("Invalid aperture measurement")
    return counts, header


def read(directory):
    flux, utc, start, stop, mjd, airmass = [], [], [], [], [], []
    for name in NAMES:
        with fits.open(directory / name) as hdus:
            counts, h = extract(hdus)
            start.append("2026-03-12T" + h["UTSTART"])
            flux.append(counts)
            utc.append(h["DATE-OBS"])
            stop.append("2026-03-12T" + h["UTSTOP"])
            mjd.append(h["MJD-OBS"])
            airmass.append(h["AIRMASS"])
    site = EarthLocation.from_geodetic(-70.804655 * u.deg, -30.1677035 * u.deg, 2201 * u.m)
    times = Time(utc, format="isot", scale="utc", location=site)
    # MJD-OBS is 0.05 to 1.03 s earlier on this camera. Use the start
    # confirmed by both UTSTART and the recorded shutter interval.
    shutter = Time(start, format="isot", scale="utc")
    duration = (Time(stop, format="isot", scale="utc") - shutter).sec
    if (
        np.any(abs((times - shutter).sec) > 0.002)
        or np.any(abs(duration - 60.0) > 0.002)
        or np.any(abs(times.mjd - mjd) * 86400 > 1.1)
        or np.any(np.diff(times.jd) <= 0)
    ):
        raise ValueError("Inconsistent LCO time stamps")
    mid = times + 30 * u.s
    with iers.conf.set_temp("auto_download", False):
        target = SkyCoord(*next(iter(STARS.values())), unit="deg")
        bjd = (mid.tdb + mid.light_travel_time(target)).jd
    return bjd, np.array(flux), np.array(airmass)
