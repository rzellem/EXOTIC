"""Run from the checkout with python -m examples.wasp43_timing.run --help."""

import argparse
import csv
import hashlib
from pathlib import Path
from urllib.parse import urlsplit

import numpy as np

from . import lco, tess
from .fit import DAY, PERIOD, SHIFTS, T0, Profile, template

LCO_DIGEST = "234fc6d90abf1b632037cd347d20e5d82a716fa810c8cbce4d5788006896f180"


def fetch(directory, dataset):
    """Explicit opt-in. Resolve expiring LCO links in memory and keep downloads resumable."""
    import requests

    with requests.Session() as session:
        missing = set(lco.NAMES if dataset == "LCO" else tess.PRODUCTS.values())
        missing = {name for name in missing if not (directory / name).exists()}
        if not missing:
            return
        directory.mkdir(parents=True, exist_ok=True)
        if dataset == "TESS":
            urls = {
                name: f"https://archive.stsci.edu/missions/tess/tid/s{s:04d}/0000/0000/3673/4222/{name}"
                for s, name in tess.PRODUCTS.items()
            }
        else:
            urls = {}
            for offset in (0, 100):
                response = session.get(
                    "https://archive-api.lco.global/frames/",
                    params=dict(request_id=4131248, reduction_level=91, limit=100, offset=offset),
                    timeout=90,
                )
                response.raise_for_status()
                for item in response.json()["results"]:
                    if item["request_id"] == 4131248 and item["reduction_level"] == 91:
                        urls[item["filename"]] = item["url"]
        if not missing.issubset(urls):
            raise ValueError("Incomplete archive listing")
        for name in sorted(missing):
            if urlsplit(urls[name]).scheme != "https":
                raise ValueError("Expected an HTTPS download")
            response = session.get(urls[name], timeout=120)
            response.raise_for_status()
            data = response.content
            if not data.startswith(b"SIMPLE") or len(data) % 2880:
                raise ValueError("Incomplete FITS download")
            with (directory / name).open("xb") as f:
                f.write(data)


def save(path, rows):
    keys = list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w", newline="", encoding="utf8") as f:
        writer = csv.DictWriter(f, keys)
        writer.writeheader()
        writer.writerows(rows)


def ground(directory, out):
    digest = hashlib.sha256()
    for name in lco.NAMES:
        digest.update(hashlib.sha256((directory / name).read_bytes()).digest())
    if digest.hexdigest() != LCO_DIGEST:
        raise ValueError("LCO inputs have changed. Check the data release.")
    bjd, flux, airmass = lco.read(directory)
    pred = T0 + 4255 * PERIOD
    t = (bjd - pred) * DAY
    primary = Profile(t, 60, 0.40)
    refs = list(range(1, 7))
    ids = list(lco.STARS)

    def curve(star=0, arm=0, indices=refs):
        relative = flux[:, arm, star] / flux[:, arm, indices].sum(axis=1)
        return np.log(relative / np.median(relative))

    y = curve()
    save(
        out / "light_curve.csv",
        [
            dict(frame=name, bjd_tdb=time, relative_flux=np.exp(value), airmass=am)
            for name, time, value, am in zip(lco.NAMES, bjd, y, airmass, strict=True)
        ],
    )
    fits = []

    def run(label, values=y, profile=primary, repeats=1000):
        result = profile.measure(values, repeats=repeats)
        fits.append(dict(case=label, n=len(t), mid_bjd_tdb=pred + result["offset_s"] / DAY, **result))

    run("primary")
    run("more resamples", repeats=10000)
    for arm, radius in enumerate(lco.RADII[1:], 1):
        run(f"radius {radius}", curve(arm=arm))
    for j in refs:
        run("omit " + ids[j], curve(indices=[i for i in refs if i != j]))
        run("only " + ids[j], curve(indices=[j]))
    run("airmass", profile=Profile(t, 60, 0.40, trend=airmass))
    run("alternate shape", profile=Profile(t, 60, 0.55, ars=4.89))
    # Illustrative sensitivity grid. Do not select a shape by its reported precision.
    for linear in (0.20, 0.40, 0.60):
        for scale in (4.81, 4.867, 4.92):
            run(f"u={linear} a/Rs={scale}", profile=Profile(t, 60, linear, ars=scale))
    save(out / "fits.csv", fits)

    # Place transits into separate stars after photometry. Offsets reuse the
    # same noise, so keep the individual stars identifiable in the results.
    shifts = np.arange(-420, 421, 60)
    dips = np.interp(t[None, :] - shifts[:, None], *template(60, 0.55, 4.89))
    checks = []
    for j in range(7, len(ids)):
        control = curve(star=j)
        index, power = primary.scan(control)
        k = index[0]
        scale = np.sqrt(power[0, k]) / primary.norm[k]
        null_pct = 100 * (1 - np.exp(scale * primary.model[k].min()))
        recovered, _ = primary.scan(control + dips)
        for true, at in zip(shifts, recovered, strict=True):
            checks.append(
                dict(
                    gaia_dr3=ids[j],
                    null_depth_pct=null_pct,
                    injected_s=true,
                    recovered_s=SHIFTS[at],
                    error_s=SHIFTS[at] - true,
                )
            )
    save(out / "controls.csv", checks)
    print(
        f"LCO midpoint {fits[0]['mid_bjd_tdb']:.8f} BJD_TDB, estimated +/- {fits[0]['error_s']:.0f} s"
    )
    errors = [r["error_s"] for r in fits if r["case"].startswith("u=")]
    print(f"Estimated uncertainty across the shape grid: {min(errors):.0f} to {max(errors):.0f} s")


def main():
    parser = argparse.ArgumentParser(prog="wasp43_timing", description=__doc__)
    parser.add_argument("dataset", choices=("LCO", "TESS"))
    parser.add_argument("--data", type=Path, required=True, help="Directory for the FITS files")
    parser.add_argument("--out", type=Path, default=Path("tmp/wasp43"))
    parser.add_argument("--download", action="store_true", help="Fetch missing public FITS files")
    args = parser.parse_args()
    try:
        if args.download:
            fetch(args.data, args.dataset)
    except Exception as exc:
        # Archive redirects may contain temporary signed query strings.
        raise SystemExit(f"Download failed ({type(exc).__name__}). Retry to resume.") from None
    try:
        args.out.mkdir(parents=True, exist_ok=True)
        if args.dataset == "LCO":
            ground(args.data, args.out)
        else:
            rows = list(tess.events(args.data))
            save(args.out / "tess.csv", rows)
            for sector in tess.PRODUCTS:
                sample = [r for r in rows if r["sector"] == sector and r["status"] == "measured"]
                print(
                    f"TESS sector {sector}, {len(sample)} measured, "
                    f"{sum(r['error_s'] <= 30 for r in sample)} with estimated uncertainty <=30 s"
                )
    except (OSError, ValueError, RuntimeError, KeyError) as exc:
        raise SystemExit(
            f"Check input files, output directory and native model ({type(exc).__name__})."
        ) from None


if __name__ == "__main__":
    main()
