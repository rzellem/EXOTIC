# Single-transit timing from WASP-43 b images

How well can one night constrain a transit midpoint? With **179 public Las Cumbres Observatory (LCO) exposures** from 2026-03-12 UTC, a six-star comparison gave **2461111.74138472 BJD TDB with an estimated uncertainty of 28 seconds**. The fitted time is 16 seconds later than the [ExoClock IV](https://doi.org/10.3847/1538-4365/ae3238) prediction.

The 28 seconds describe precision conditional on the transit model and noise tests below. **Varying the assumed shape gave estimates from 26 to 36 s.** The true midpoint is unknown. Agreement with an ephemeris alone cannot establish absolute accuracy.

This example uses EXOTIC's native, exposure-integrated [Claret transit model](../../exotic/api/limbdarkfast_cpp.py) with an explicit aperture extraction and timing fit. It runs independently of the complete reduction and UltraNest. It illustrates the comparison choice discussed in [#1429](https://github.com/rzellem/EXOTIC/issues/1429). The LCO pixels are calibrated floats, so these results do not measure the integer-sky effect in [#1453](https://github.com/rzellem/EXOTIC/issues/1453).

## Reproduce

Run from the root of an installed source checkout with the native backend available. Each command works independently. Downloading the LCO sequence takes about 2.4 GB and the five TESS files about 232 MB. The example reads public data without credentials. Omit `--download` for offline use with the original filenames.

```console
python -m examples.wasp43_timing.run LCO --data tmp/wasp43/lco --download
python -m examples.wasp43_timing.run TESS --data tmp/wasp43/tess --download
python -m pytest -q tests/test_wasp43_timing_example.py
```

Outputs go to `tmp/wasp43` or a directory supplied with `--out`. The LCO run writes `light_curve.csv`, `fits.csv` and `controls.csv`. The TESS run writes `tess.csv` with each orbit and its coverage decision. Treat Gaia IDs as strings. The LCO example checks an aggregate digest of the exact inputs and stops if they change.

## What changed the ground result?

The [LCO sequence](https://archive-api.lco.global/frames/?request_id=4131248&reduction_level=91&limit=100) is request 4131248, program LCOEPO2018A-009, Cerro Tololo 0.4 m, instrument sq34, filter rp. The observing-night label is March 11. All 179 exposures were taken March 12 UTC. With 60 s exposures and a median spacing of 62.74 s, there were 55 points before, 70 during and 54 after the predicted transit. No target points were clipped.

| Reduction | Fitted minus predicted (s) | Timing uncertainty (s) |
|---|---:|---:|
| Six references, 10 px aperture | +16 | 28 |
| Same fit, 10,000 resamples per block size | +16 | 26 |
| Radius 8 px / 12 px | +16 / +20 | 28 / 30 |
| Drop each reference in turn | +12 to +24 | 26 to 30 |
| Each reference alone | −28 to +32 | 28 to 38 |
| Replace time slope with airmass | +16 | 28 |
| Change limb darkening and orbital scale | +22 | 28 |
| Wider nine-shape sensitivity test | +8 to +26 | 26 to 36 |

The six-star fit had 0.286% residual scatter and a 2.745% fitted dip. The comparison-star sensitivity is separate from the statistical estimate. All reductions use the same exposures. They are one observation.

Two further checks show why a 30 s target needs qualification. In an exploratory grid, vary the linear term of the quadratic limb-darkening law over 0.20, 0.40 and 0.60 and a/R★ over 4.81, 4.867 and 4.92. These are sensitivity cases, without probability weights. Also rotate the primary residual sequence through all offsets, add it back to the model and refit. In 122 of 179 rotations the midpoint stayed within 30 s. The 95th percentile displacement was 52 s. These rotations preserve longer patterns but artificially join the two ends of the night and reuse the same residuals.

As a control, six other stars in the same images had fitted dips below 0.10% before injection. After extraction, insert an alternate-shape transit into each control at 15 offsets from −420 to +420 s. **82 of 90** recoveries were within 30 s. The six median absolute errors were 14, 26, 8, 6, 12 and 10 s. The largest miss was 42 s. Reusing a star at different offsets reuses its noise. This checks the timing fit on real noise without validating every step of image extraction.

## Separate TESS check

Sum the calibrated, background-subtracted `FLUX` pixels in the SPOC optimal aperture (mask bit value 2) for TIC 36734222. Use positive finite sums at quality zero. The two-minute timestamps are already barycentric exposure midpoints. Fit every event independently, without folding. Of 152 predicted centers in the usable time spans, 15 lacked adequate coverage.

| Sector | Measured | Estimated error ≤30 s | Within 30 s of prediction | Median estimated error (s) |
|---|---:|---:|---:|---:|
| 9 | 26 | 26 | 24 | 22 |
| 35 | 24 | 24 | 20 | 21 |
| 62 | 28 | 28 | 26 | 20 |
| 89 | 33 | 33 | 29 | 21 |
| 100 | 26 | 25 | 17 | 20 |

The first three sectors overlap the historical ephemeris data. **Sectors 89 and 100** postdate those data. In these two sectors 58/59 fits had estimated errors ≤30 s, while 46/59 were that close to prediction. RMS observed minus calculated was 23.5 s. This difference includes measurement error, possible transit variations and prediction error. The TESS events are separate from the LCO night.

## Method and limits

- **Calibration and time.** Read [BANZAI](https://lco.global/documentation/data/BANZAIpipeline/) level 91 science images and bad-pixel masks. The [source catalogue](https://lco.global/documentation/data/sep-catalog-headers/) supplies windowed positions for unique matches within one arcsecond of the [Gaia DR3](https://gea.esac.esa.int/archive/) coordinates propagated to the observing date in [lco.py](lco.py). Use DATE-OBS as UTC start, verify UTSTART and UTSTOP, add 30 s once and convert from the observatory to BJD TDB. MJD-OBS was 0.05–1.03 s earlier than DATE-OBS. Absolute shutter synchronization was not independently measured.
- **Photometry.** Match isolated unflagged stars across the sequence. Sum pixels with linear fractional weights at the aperture boundary. Reject masked or saturated cores. Subtract a three-pass clipped mean in a 16–24 px annulus. Divide the target counts by the sum of six fixed references. The same stars and weights are used throughout, including ingress and egress.
- **Timing.** The [ExoClock D catalogue](https://doi.org/10.17605/OSF.IO/WPJTN) gives epoch 2457650.409087 BJD TDB and period 0.813474057 d. Search a flat ±15 min window on a 2 s grid. Fit an intercept, slope and positive transit amplitude in log flux at each time. Use a circular orbit, Rp/R★ 0.1594, a/R★ 4.867, inclination 82.11° and 11 subsamples per integration. Illustrative quadratic coefficients are (0.40, 0.20) for LCO and (0.30, 0.20) for TESS. The alternate shape uses (0.55, 0.20) and a/R★ 4.89.
- **Uncertainty.** Take the largest of the profile interval (Δχ² = 1 after fitting the noise scale, rounded outward by half a grid step) and the 68.27th percentile absolute errors from moving residual blocks of approximately 5, 10 and 20 minutes. Use 1,000 repeats per block length for LCO and 400 for each TESS transit. The primary LCO estimates were 21, 22, 26 and 28 s. The procedure assumes approximately stationary residuals. It does not marginalize over geometry, clock errors or longer-term instrumental trends.
- **Coverage.** For TESS use a 1.23 h duration and an extra hour on each side. Require at least 15 baseline measurements on each side, 30 in transit and no gap over 365 s across the predicted event, including the edges. No cut uses distance from the predicted midpoint.

## Data credits

This work makes use of observations from the Las Cumbres Observatory global telescope network. See [LCO's data terms and acknowledgement](https://lco.global/observatory/acknowledgments/) and [Brown et al. 2013](https://doi.org/10.1086/673168). The public LCO data are subject to CC BY-NC 4.0. The archive images are fetched separately.

This example also uses NASA TESS mission data from [MAST](https://archive.stsci.edu/missions-and-data/tess/). NASA's Science Mission Directorate funds TESS. See [tess.py](tess.py) for the exact target pixel filenames.
