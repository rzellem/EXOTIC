- [Installation and Running](#installation-and-running)
- [Calibration frames in EXOTIC Standard on Colab](#calibration-frames-in-exotic-standard-on-colab)
- [Requirements](#requirements)
- [Sample Data and Outputs](#sample-data-and-outputs)
- [Older GUI walkthrough for the sample data](#how-to-run-exotic-with-the-sample-data-locally-on-your-computer)
- [If you run into any issues with EXOTIC](#if-you-run-into-any-issues-with-exotic)
- [Initializaton File](#initializaton-file)


## Installation and Running

Nested-fitting effort is estimated automatically; users do not need to choose
`max_ncalls`. The initial allowance scales with fit dimensions, live points and
requested effective samples. If it is used, EXOTIC projects the remaining work
from pilot sampling diagnostics, with headroom and the existing API ceiling.
Each comparison candidate shares that allowance across posterior, baseline and
residual refits, and retries cannot repeatedly renew it. Each new fit starts with
at least a full initial allowance; near the ceiling, a refit that is unlikely to
finish is not started. Budget stops retain
the sampled fit and report that convergence may be incomplete; with fewer than
200 effective mid-transit samples, such a fit cannot pass transit QC. Priors and
the comparison-star ranking are unchanged. Reports include the automatic
calculation, requested allowance and actual evaluation count. Advanced callers
can override it with `optional_info.ultranest_max_ncalls` or
`EXOTIC_ULTRANEST_MAX_NCALLS`; `"auto"` explicitly restores automatic estimation.
See the main README for the calculation.

EXOTIC runs on Windows, macOS, and Linux with **Python 3.12 or newer**.
The installation guides include Python 3.14 virtual environments. An existing
supported Python installation can be used; there is no need to replace it just
to install EXOTIC.

For local installation, follow the guide for your operating system:

- [Windows](<regions/English/EXOTIC Installation Instructions for Windows 10.md>)
- [macOS](regions/English/EXOTIC-Installation-Instructions-for-Mac-Users.md)
- [Linux](regions/English/EXOTIC-Installation-Instructions-for-Linux.md)

The [repository README](../README.md) covers Conda installation and
optional MPI support. For cloud use without a local installation, follow its
[Google Colab tutorials](../README.md#google-colab-cloud).

For the Magic branch, use the source download and dependency installation in
the [repository README](../README.md#installation--setup). With your environment
active, run from the extracted EXOTIC folder.

```text
python -m exotic.exotic --help
python -m exotic.exotic --reduce "path/to/inits.json"
```

- **We also recommend that you download our [sample transiting exoplanet dataset](https://github.com/rzellem/EXOTIC_sampledata)** to confirm that EXOTIC is running correctly on the Google Colab Cloud or your own computer.
- How EXOTIC Works
  - [Document](regions/English/How-EXOTIC-Works.pdf)
  - [Video](https://drive.google.com/file/d/1x0kl8WtpEw9wS0JInbjVWvdzuTc9TTvS/view)

- Lastly, we offer these documents [in other languages](regions/).

Outdated installation PDFs, a configuration reference PDF, and the old chatbot
documentation snapshot are preserved in [older_for_review](../older_for_review/README.md).

## Calibration frames in EXOTIC Standard on Colab

Select the folder containing the science images in the notebook. Put each
kind of calibration in its own subfolder. For example, a MicroObservatory
checkout with two science frames and one dark could look like this.

```text
EXOTIC/night/
    light-001.FITS.gz
    light-002.FITS.gz
    darks/
        dark-001.FITS.gz
```

Use `flats/` for flats and `biases/` for biases if you have them. Leave out
folders for missing calibrations. If a checkout uses `cal/`, inspect its FITS
headers first and put only dark exposures in `darks/`. Keep the original
checkout intact. After changing folders, regenerate the initialization file
or update its `Directory of Darks` entry. Use `null` to omit a directory.

In a complete FITS reduction, EXOTIC uses the first science image's
`TELESCOP` card to recognize Annie, Ben, Cecilia, Donald and Ed. Keep each
telescope's science sequence in a separate run. For those telescopes EXOTIC
skips darks with a missing or different telescope label and reports the
skipped files. With no match it continues without dark subtraction. If the
science telescope is missing or unrecognized, check the files manually.

Matching names alone cannot establish detector compatibility. Also check the
camera, binning, exposure time and temperature. For example, use a matching
Cecilia dark for a Cecilia observation even if a Ben dark in the same checkout
has the same exposure length. If no suitable dark is available, inspect the
result carefully before using it for photometry.

On a rerun, EXOTIC can reuse a `MasterDark.fits` or `MasterDark.fits.fz`
beside the science frames. For recognized MicroObservatory telescopes it
checks the master too, falling back to the configured raw darks if the
master has no matching telescope label. Use a clean working copy to avoid
reusing an older master. The individual darks used to identify bad pixels
must also match.

## Requirements
FITS files with a modern header including parameters for UT time, exposure time, WCS coordinations (optional) are required for EXOTIC.

## Sample Data and Outputs
We provide a [sample dataset](https://github.com/rzellem/EXOTIC_sampledata) consisting of 142 `fits` files taken by a 6” telescope of the exoplanet HAT-P-32 b (V-mag = 11.44) observed on December 20, 2017. The telescope used to collect this dataset is part of the [MicroObservatory Robotic Telescope Network](http://microobservatory.org) operated by the Harvard-Smithsonian Center for Astrophysics.

[Sample Data](https://github.com/rzellem/EXOTIC_sampledata/releases/)

A lightcurve from the sample dataset is shown below:

![Lightcurve graph showing relative flux versus phase with error bars and interpolated curve.](https://github.com/rzellem/EXOTIC/raw/main/docs/images/HAT-P-32bExample.png)

A [historical sample run log](../older_for_review/docs/regions/English/example_output.txt)
is preserved for review. It was produced with Python 3.8.3 and shows an older
EXOTIC output format.

```
*********************************************************
FINAL PLANETARY PARAMETERS

              Mid-Transit Time [BJD]: 2458107.714007 +- 0.000856
  Radius Ratio (Planet/Star) [Rp/Rs]: 0.1503 +- 0.0009
 Semi Major Axis/ Star Radius [a/Rs]: 5.146 +- 0.059
               Airmass coefficient 1: 7397.280 +- 19.7116
               Airmass coefficient 2: -0.1161 +- 0.0021
The scatter in the residuals of the lightcurve fit is: 0.5414 %

*********************************************************

```

## How to Run EXOTIC with the Sample Data Locally on your Computer

This walkthrough covers the older GUI. For the Magic branch, use the
[command-line instructions above](#installation-and-running).

1. Download the [Sample Data](https://github.com/rzellem/EXOTIC_sampledata/releases/) and unzip the file.

2. Activate the environment where you installed the older EXOTIC release and
   run `exotic-gui`.

3. Wait for the GUI to open.

![EXOTIC Loading Screen](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_loading.png)

4. After EXOTIC finishes loading, you will see a welcome screen. Click Next to proceed.

  ![EXOTIC Welcome Screen](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_welcome.png)

5. Select how you want to use EXOTIC - either in "Real Time Reduction" (for quickly analyzing your data while simulatenously observing) or in "Complete Reduction" (for analyzing your data after an observing run). Since we already have our sample data on our computer harddrive, we will select "Complete Reduction" and click Next.

![EXOTIC Reduction Mode](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_redmode.png)

6. Select how you want to run EXOTIC: either by starting with raw image files (typically in FITS format or similar) or by starting with pre-reduced data (i.e., data already reduced with other software). Since we want to fully analyze our sample data, which are image files, we will select "Analyze your image files" and click Next.

![EXOTIC Ru Mode](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_runmode.png)

7. Select how you would like to enter information about your observing run (e.g., location, sky conditions, position of the target and comparison star(s) on the detector, etc.). For our sample data run, select "Manually".

![EXOTIC Input Observation Information](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_inputobsinfo.png)

8. Now enter the information about your observing run.
    - Folder with your FITS files - the folder that contains your image files from your observation run; typically, this is a file called "Downloads"
    - Folder to save EXOTIC output - select where you want EXOTIC to write your output, such as final lightcurves and the file you can upload directly to the AAVSO Exoplanet Database
    - Please enter your calibration file information - enter the location of your flats, darks, and biases
        - NOTE: these three calibrations should be in DIFFERENT/SEPARATE folders and should *not* be in the same folder as your observation data
        - If you do not have any of these calibrations, enter `null`
    - AAVSO Observer Code - if you do not have one, leave as N/A
    - Secondary Observer Codes - the AAVSO observer codes of anyone who helped out with your observations; if you do not have one, leave as N/A
    - Observatory Full Title - optional full observatory name; if provided, EXOTIC writes it to the AAVSO header as `OBSNAME`
    - Observation date - the date of your observation in DAY-MONTH-YEAR format
    - Obs. Latitude - the latitude of your observations, where North is denoted with a + and South is denoted with a -
    - Obs. Longitude - the longitude of your observations, where East is denoted with a + and West is denoted with a -
    - Obs. Elevation - the elevation of your observations in meters. Leave this blank if unknown. For FITS reductions, EXOTIC checks the FITS header, then tries Open-Elevation and falls back to NextAstro GLO-90.
    - Camera Type - the type of camera you are using (typically, CCD, DSLR, or CMOS)
    - Pixel Binning - the existing binning of your input pixels; if unbinned, enter 1x1. This field does not rebin the images.
    - `Demosaic Algorithm` selects RGB reconstruction: `bilinear` (default), `malvar2004`, or `menon2007` (`ddfapd` is an alias). Set it beside `Demosaic Format` and `Demosaic Output` in `user_info` or `optional_info`; optional_info takes precedence. Names are case-insensitive. For example, `"Demosaic Format": "RGGB", "Demosaic Algorithm": "menon2007", "Demosaic Output": "green"` reconstructs RGB with Menon2007 and then extracts green. Malvar2004 and Menon2007 retain floating-point values without clipping or integer conversion. Menon2007 uses its default refinement step. All reduction workers use the selected algorithm. `bin2x2`, `green_binned`, `blue_binned`, and `red_binned` bypass RGB reconstruction regardless of this setting. These algorithms are not automatically validated for your photometric dataset.
    - For raw OSC Bayer FITS in a complete reduction, set optional_info `"Demosaic Format": "RGGB"` (or the camera's BGGR/GRBG/GBRG pattern) and `"Demosaic Output": "bin2x2"`. EXOTIC applies bias/dark/flat calibration and configured bad-pixel corrections on the native grid, repairing within the same Bayer phase, then sums R+G1+G2+B into one broadband pixel without interpolation. The output has half the width and height; incomplete edge blocks are discarded. This is a broadband sum, not a green-channel extraction. Choose a filter/passband appropriate to your OSC broadband response.
    - To isolate a channel without interpolation, use `"Demosaic Output": "green_binned"`, `"blue_binned"`, or `"red_binned"`. After native-grid calibration and same-colour bad-pixel repair, each complete 2x2 Bayer block contributes G1+G2 for green, its single B sample for blue, or its single R sample for red. These are sums, not averages. All have half the original width and height and discard incomplete edge blocks. The RGB reconstruction algorithm is ignored. Saturation checks include only the selected channel; saturation and read-noise metadata scale with its number of contributing samples. Supply native-image coordinates and pixel scale: EXOTIC updates geometry, including the selected red/blue sample position (green uses the block centre), and saves calibrated FITS under `working_artifacts/<output>_*` without changing originals or repeating calibration.
    - `bin2x2` writes floating-point calibrated working FITS under `working_artifacts/bin2x2_*` in the output directory, requiring extra disk space. Original FITS are preserved. EXOTIC updates WCS (including SIP), supplied pixel coordinates, pixel scale, and binning metadata, and prevents repeat calibration/repair. Supply coordinates and pixel scale for the original images. A tile containing a saturated native pixel is flagged at the binned saturation limit so it remains rejectable; such flagged values are not usable science flux. Bad-pixel maps and diagnostics remain in native detector coordinates within that working directory.
    - Pixel Scale - how large each pixel is in units of arcseconds per pixel; if you do not know your pixel scale, please enter null and EXOTIC will calculate it for you
    - Filter - select the filter that you used for your observations; if you used a custom filter, please select "N/A" and EXOTIC will ask you for your filter specifics later; if you did not use a filter, please select either select "N/A" and then you will be prompted for wavelength information later or select the filter that most closely corresponds to your camera
    - Observing Notes - enter notes about your observing run, such as weather conditions
    - Plate solve my images - select if you want EXOTIC to calibrate the right ascenscion and declination of your pixels in your image via Astrometry.net; it is recommended that this option is selected
    - Align my images - select this option for EXOTIC to align all of your images to provide better tracking of your stars in your images; it is recommended that this option is selected
    - Target Star X & Y Pixel Position - the pixel location of your target exoplanet host star in [x-position, y-position] format
    - Comparison Star(s) Position - provide either X/Y pixel pairs or RA/Dec pairs, but not both. RA/Dec accepts decimal degrees or sexagesimal strings, requires a usable WCS, and is projected onto the selected reference image before being treated exactly like X/Y input
    - *NOTE:* In the screenshot below, Rob has already entered all of the information for you for the sample data (with the exception that you'll need to point to the correct directory for your FITS files and your EXOTIC Output)
    
    ![EXOTIC Input Observation Information](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_inputobs.png)
    
9. Select how you want to enter your planetary system parameters. For first-time users, it is recommended that you enter these "Manually". Advanced users might want to simply adopt all planetary parameters from the NASA Exoplanet Archive. If you have already input your parameters in a pre-existing initialization file, then please select the last option.

![EXOTIC Input Planetary Parameters](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_inputplanetparams.png)

10. Enter the planetary parameters for your exoplanetary system. You can find this information on a variety of resources, but we recommend you look up your planet on the [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu). Note to users who are reducing the sample HAT-P-32b dataset- Rob has already filled out the system parameters for HAT-P-32b.

![EXOTIC Input Planetary Parameters](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_planetparams.png)

11. EXOTIC will now create an initialization file for you. This file essentially saves all of the answers to the questions and prompts you just filled out- that way, you can just bypass all of these questions the next time you reduce these observations by simply loading in this initialization file. Please select the location on your harddrive where you want to save this file. It will be then named as `inits_MM_DD_YYYY__HH_MM_SS.json` where MM-DD-YYYY is the month, day, and year and HH_MM_SS is the current time.

![EXOTIC Save Initialization File](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_saveinits.png)
    
12. Congratulations! EXOTIC has successfully saved your initialization file! Click "Run EXOTIC" to launch EXOTIC and start analyzing the sample data!

![EXOTIC Initialization File Saved](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_initssaved.png)

13. EXOTIC is now running!

![EXOTIC is now Running! Saved](https://github.com/rzellem/EXOTIC/blob/develop/docs/images/exotic_running.png)

## If you run into any issues with EXOTIC
- Please send a message on our Slack Workspace on the #data-reduction channel to get help from the Exoplanet Watch Community. You can sign up for your own free Slack account by clicking on [this link](https://join.slack.com/t/uol-ets/shared_invite/zt-mvb4ljbo-LRBgpk3uMmUokbs4ge2JlA).

- Alternatively, you can email the Exoplanet Watch team directly at exoplanetwatch@jpl.nasa.gov.


## Initializaton File

Get EXOTIC up and running faster with a json file. Please see the included file ([inits.json](../inits.json)) meant for the [sample data](https://github.com/rzellem/EXOTIC_sampledata). The initialization file has the following fields:

```json
{
    "user_info": {
            "Directory with FITS files": "sample-data/HatP32Dec202017",
            "Directory to Save Plots": "sample-data/",
            "Directory of Flats": null,
            "Directory of Darks": null,
            "Directory of Biases": null,

            "AAVSO Observer Code (N/A if none)": "RTZ",
            "Secondary Observer Codes (N/A if none)": "N/A",
            "Observatory Full Title": "",

            "Observation date": "December 20, 2017",
            "Obs. Latitude": "+31.68",
            "Obs. Longitude": "-110.88",
            "Obs. Elevation (meters)": 2616,
            "Camera Type (CCD or DSLR)": "CCD",
            "Pixel Binning": "1x1",
            "Filter Name (aavso.org/filters)": "V",
            "Observing Notes": "Weather, seeing was nice.",

            "Plate Solution? (y/n)": false,

            "Target Star X & Y Pixel": [424, 286],
            "Comparison Star(s) X & Y Pixel": [[465, 183], [512, 263]],
            "Comparison Star(s) RA & Dec": null
    },
    "planetary_parameters": {
            "Target Star RA": "02:04:10",
            "Target Star Dec": "+46:41:23",
            "Planet Name": "HAT-P-32 b",
            "Host Star Name": "HAT-P-32",
            "Orbital Period (days)": 2.1500082,
            "Orbital Period Uncertainty": 1.3e-07,
            "Published Mid-Transit Time": 2455867.402743,
            "Published Mid-Transit Time Standard": "UNKNOWN",
            "Mid-Transit Time Uncertainty": 4.9e-05,
            "Ratio of Planet to Stellar Radius (Rp/Rs)": 0.14856104152345367,
            "Ratio of Planet to Stellar Radius (Rp/Rs) Uncertainty": 0.004688608636917226,
            "Ratio of Distance to Stellar Radius (a/Rs)": 5.344,
            "Ratio of Distance to Stellar Radius (a/Rs) Uncertainty": 0.04,
            "Orbital Inclination (deg)": 88.98,
            "Orbital Inclination (deg) Uncertainity": 0.68,
            "Orbital Eccentricity (0 if null)": 0.159,
            "Star Effective Temperature (K)": 6001.0,
            "Star Effective Temperature (+) Uncertainty": 88.0,
            "Star Effective Temperature (-) Uncertainty": -88.0,
            "Star Metallicity ([FE/H])": -0.16,
            "Star Metallicity (+) Uncertainty": 0.08,
            "Star Metallicity (-) Uncertainty": -0.08,
            "Star Surface Gravity (log(g))": 4.22,
            "Star Surface Gravity (+) Uncertainty": 0.04,
            "Star Surface Gravity (-) Uncertainty": -0.04
    },
    "optional_info": {
            "Pixel Scale (Ex: 5.21 arcsecs/pixel)": null,
            "Filter Minimum Wavelength (nm)": null,
            "Filter Maximum Wavelength (nm)": null,
            "Fast Aperture Mask (y/n)": false,
            "allow_pixel_alignment_fallback": true,
            "prefer_pixel_values_over_wcs_for_target": false,
            "use_psf_photometry": true,
            "use_aperture_photometry": true,
            "use_aperture_corrections_and_full_image_fwhm": false,
            "use_ensemble_photometry_rather_than_single_comp": false,
            "stellar_variability_only": false,
            "use_ensemble_photometry_for_stellar_variability": true,
            "require_apparent_magnitudes": true,
            "use_exactly_the_comps_provided": false,
            "maximum_number_of_ensemble_comparisons_for_transit": 5,
            "maximum_number_of_ensemble_comparisons_for_stellar_variability": 5,
            "photometer_fortuitous_variables": true,
            "use_single_comparison_for_fortuitous_variables": true,
            "use_nextastro_vsx_cache_first": false,
            "detrend_on_outoftransit_baseline": true,
            "restrict_baseline_to_an_hour": true,
            "use_impactparameter_rather_than_inclination_to_fit": true,
            "skip_low_comparison_coverage_rejection": false,
            "require_comp_star": true
    }
}
```

### Comparison-star mode tags

Put these tags in the top-level `"optional_info"` object. JSON booleans (`true` and `false`) are recommended. Every initialization boolean also accepts numeric `1`/`0` and case-insensitive strings `"y"`/`"n"`, `"yes"`/`"no"`, `"true"`/`"false"`, and `"on"`/`"off"`.

With `"restrict_baseline_to_an_hour": true` (the default), EXOTIC still measures every valid frame but fits only frames from one hour before ingress through one hour after egress. Frames outside that window that survive the ordinary pre-fit sigma/raw-ratio clipping are shown in blue in the `Diagnostics/FullDataFullLightCurve` plot; the canonical `FinalLightCurve` shows the fitted black points, red rejection crosses, and model without the blue baseline overlay. Frames rejected by the ordinary pre-fit clipping passes remain excluded from the fit but are retained as red crosses in both plots for traceability.

For raw-image reductions, bias, dark, and flat calibration frames are combined through temporary disk-backed stacks so full-resolution calibration sets do not need to reside in RAM at once. When calibration frames are supplied, the resulting `MasterBias.fits`, `MasterDark.fits`, and `MasterFlat.fits` products are saved in the run's output directory and copied beside the light-science images with `CALTYPE`, `NINPUT`, and `NCOMBINE` metadata. On later runs, those canonical files are detected automatically (and excluded from the science-image list) and loaded directly, so the raw calibration stacks do not need to be rebuilt. Master filenames are matched case-insensitively, including tile-compressed `.fits.fz` versions (for example, `masterdark.fits.fz` and `masterflat.fits.fz`). If both versions exist, the uncompressed `.fits` master is preferred. A user may also provide either version directly in a calibration input field.

Raw-image reductions prefer per-frame WCS when WCS coverage is consistent across the dataset. With the default `"allow_pixel_alignment_fallback": true`, EXOTIC uses `"bad_wcs_threshold_percent"` to choose the safe path: sparse missing-WCS frames below the threshold are dropped and the retained sequence remains WCS-based; when the missing-WCS fraction reaches or exceeds the threshold, all frames are retained and legacy pixel alignment is available for frames without usable WCS. Set `"allow_pixel_alignment_fallback": false` to require WCS-only processing and drop every frame without celestial WCS. The existing `"Ignore WCS in Header and Do Manual Alignment? (y/n)": "y"` option explicitly enables pixel alignment for the entire run.

Comparison stars may be supplied in `user_info` using either `"Comparison Star(s) X & Y Pixel"` or `"Comparison Star(s) RA & Dec"`. Do not populate both. Supplied X/Y positions are converted to sky coordinates with the reference frame's WCS; during photometry those sky coordinates are projected independently through every retained frame's own WCS header.

| Reduction | Requested comparison mode | `optional_info` settings |
|---|---|---|
| Transit fit | Single comparison star (default) | `"stellar_variability_only": false`, `"require_comp_star": true`, `"use_ensemble_photometry_rather_than_single_comp": false` |
| Transit fit | Comparison-star ensemble | `"stellar_variability_only": false`, `"require_comp_star": true`, `"use_ensemble_photometry_rather_than_single_comp": true`, `"maximum_number_of_ensemble_comparisons_for_transit": 5` |
| Transit or variability run | Exactly the supplied comparison(s) | `"use_exactly_the_comps_provided": true`. Comparisons may be supplied as X/Y or RA/Dec. One supplied comparison is used alone; two or more are all used as one fixed ensemble. Automatic replacement, addition, VSX/stability vetting, ranking, and ensemble-size limiting are bypassed. |
| Transit fit | No comparison star | There is no tag that forces this mode. `"require_comp_star": false` only removes the requirement for a comparison star; it does not force target-only photometry. The current comparison-calibration FITS path still selects a single comparison or an ensemble. |
| Stellar-variability-only run | Single comparison star | `"stellar_variability_only": true`, `"use_ensemble_photometry_for_stellar_variability": false` |
| Stellar-variability-only run | Calibrated comparison-star ensemble (default) | `"stellar_variability_only": true`, `"use_ensemble_photometry_for_stellar_variability": true`, `"maximum_number_of_ensemble_comparisons_for_stellar_variability": 5` |
| Stellar-variability-only run | No comparison star | Not supported for raw-FITS absolute variability photometry; a single calibrated comparison or calibrated ensemble is required. A pre-reduced relative light curve can be supplied without raw comparison-star photometry, but it is not selected by a comparison-mode tag. |

The two ensemble limits are independent. `"maximum_number_of_ensemble_comparisons_for_transit"` caps only the transit-fit ensemble. `"maximum_number_of_ensemble_comparisons_for_stellar_variability"` caps both stellar-variability-only and fortuitous-variable ensembles. Each defaults to `5`, must be an integer of at least `2`, and has no configured upper limit. Increase either value to permit a much larger ensemble; EXOTIC will enlarge automatic candidate discovery for the corresponding ensemble where applicable, then use up to that number of surviving comparisons. Very large ensembles require more photometry work. Stellar-variability and fortuitous-variable ensembles can also retain fewer frames because every selected member must have a usable measurement in a retained frame. Transit and instrumental stellar-variability ensembles combine each frame with inverse-variance weights from the incoming per-star photometry errors and propagate that same weighted uncertainty to the light curve.

Ensemble settings retain a single-comparison fallback when EXOTIC cannot build a usable ensemble, except when `"use_exactly_the_comps_provided"` is true. Exact-comparison mode fails explicitly if the supplied reference cannot be measured; it never silently substitutes or drops a supplied comparison. This makes the same reference star or ensemble reproducible across multiple runs.

Comparison stars may be supplied in `user_info` using either `"Comparison Star(s) X & Y Pixel"` or `"Comparison Star(s) RA & Dec"`. Do not populate both. RA/Dec values may be decimal degrees, such as `[[31.04125, 46.68972]]`, or sexagesimal strings, such as `[["02:04:09.90", "+46:41:23.0"]]`. Sexagesimal values must be quoted because they are JSON strings; forms such as `[[02:04:09.90, +46:41:23.0]]` are not valid JSON. Celestial coordinates require a usable WCS and are projected onto the selected reference image before photometry; after projection they are treated identically to supplied X/Y positions.

Differential-magnitude CSV and plot products are always attempted independently of catalogue calibration. Set `"require_apparent_magnitudes": false` when catalogue-calibrated apparent magnitudes are not required; EXOTIC still writes apparent-magnitude products when calibration is available. Stellar-variability apparent and differential magnitudes use the raw target/reference flux ratio and are explicitly not airmass-corrected, because a real time-dependent stellar signal can be correlated with airmass. Airmass remains in the output as metadata.

Flux-bearing result files retain both magnitude representations. Final-lightcurve and differential-magnitude CSV rows explicitly include the raw, uncorrected differential magnitude and uncertainty alongside the corrected differential magnitude and uncertainty, plus apparent magnitude and uncertainty where applicable (or `na` when no catalogue calibration is available). Transit AAVSO files retain their standard exoplanet columns and add one preserved `#MAGNITUDE-XC` record per data row containing both raw and corrected differential values and the applied correction factor. When weighted linear out-of-transit baseline detrending is applied, `#OUT_OF_TRANSIT_BASELINE-XC` records the formula, BJD_TDB reference time, intercept, and slope; the standard `DIFF` and `ERR` rows are restored to their pre-detrending values and `DETREND_2` carries the correction function, making the operation reversible from the AAVSO file. AID rows retain the standard 15-column Extended format, use original geocentric JD values in `#DATE=JD`, and store raw differential values as plain `NOTES` text in the form `DIFFMAG=...;DIFFERR=...` while `MAG` and `MERR` remain the apparent magnitude measurement. Transit AAVSO files continue to use `#DATE_TYPE=BJD_TDB`. All transit and AID AAVSO files are written in an `AAVSO_Files` subfolder of their corresponding output directory. That folder also receives copies of the final-lightcurve PNG, PDF, and CSV; every FOV finder-chart PNG and PDF; the normal, final, and zoomed triangle plots; the KTMF QC PNG and PDF; and the prior-versus-posterior comparison PNG and PDF. Finder charts label every selected comparison member, including ensembles and comparisons sourced outside AAVSO. This preserves the target-minus-reference measurement needed to apply a revised apparent-magnitude calibration later. Each reduction writes its run log from startup through shutdown to a unique `Diagnostics/EXOTIC_RunLog_<timestamp>_pid<PID>.log`, so separate or midnight-spanning runs do not overwrite or split one another.

For fortuitous VSX variables found during a transit reduction, `"photometer_fortuitous_variables": true` turns their photometry on; `"use_single_comparison_for_fortuitous_variables": true` selects one comparison (the default), while `false` requests an ensemble capped by `"maximum_number_of_ensemble_comparisons_for_stellar_variability"`. Fortuitous-variable differential products remain available when catalogue calibration is unavailable. Fortuitous-variable photometry has no no-comparison mode.

`photometer_fortuitous_variables` defaults to `true` for full FITS reductions with a WCS. EXOTIC searches the field in VSX, retains unsaturated stars whose reference-image source-plus-sky noise estimate implies an internal error below 0.05 mag, and measures each retained variable against one calibrated comparison star by default, or against its own calibrated comparison ensemble when `"use_single_comparison_for_fortuitous_variables"` is `false`. Exported light curves also retain only frames whose final comparison-calibrated internal magnitude error is below 0.05 mag. Each VSX target uses its own frame-level saturation mask: saturation of the exoplanet target does not remove that image from the VSX target's run, while saturated measurements of that VSX target or a reference star are masked only for the affected source and frame. The ensemble's high-side comparison-catalog error sigma clip has a 0.01 mag minimum threshold, so comparison errors at or below 0.01 mag are never rejected by that clip. Every ensemble AAVSO AID file includes an `#ENSEMBLE-COMPARISONS-XC` JSON header listing every selected comparison star with its label, RA, Dec, pixel position, and catalog calibration. Per-star plots, magnitude CSV, and ensemble-selection JSON are written below `variables/optimal_variables/<name>/` when the VSX period is at most 10 days and amplitude is at least 0.3 mag, or below `variables/normal/<name>/` otherwise; each AAVSO AID file is placed in that variable directory's `AAVSO_Files` subfolder. Skipped variables are recorded only in the shared `variables/FortuitousVariables_<date>.json` manifest and do not receive an object directory. Set `"photometer_fortuitous_variables"` to `false` to disable these products.

When fortuitous variables have apparent-magnitude measurements, `variables/AAVSO_Files/` receives both `AID_AAVSO_FortuitousVariables_<date>.txt` with all measured variables and `AID_AAVSO_FortuitousVariables_AUIDOnly_<date>.txt` containing only those with an AUID. Both preserve the existing order: optimal variables first, then increasing reference-image estimated magnitude error, then name. The AUID-only file contains headers and no measurement rows if none of the measured variables has an AUID. The shared manifest records their paths as `combined_aid` and `combined_aid_auid_only`.

`use_nextastro_vsx_cache_first` defaults to `false`. When enabled, fortuitous-variable discovery queries `https://photometry.nextastro.org/vsx_query` first. EXOTIC falls back to AAVSO when the cache fails or returns no objects. Full-schema cache responses supply period and amplitude directly; legacy cache responses are enriched from AAVSO for optimal/normal classification.

Nested transit fits sample impact parameter by default and derive inclination from the joint posterior samples, retaining correlations with a/Rs and any sampled eccentricity parameters. Triangle plots display inclination in degrees by transforming each joint posterior sample; fitting still uses impact parameter. Standard reductions keep eccentricity and argument of periastron fixed to their nominal values, so inclination intervals are conditional on those values. Final parameter reports and posterior comparison plots use medians and asymmetric 68% equal-tail credible intervals. The 95% upper limit on b and 95% lower limit on inclination are also provided, without a cutoff that classifies a transit as central. These intervals use UltraNest's posterior weights or its equally weighted posterior samples. `POSTERIOR UNCERTAINTY REPORTING` in the final JSON and `#POSTERIOR-XC` in AAVSO files retain numerical summaries, best-fit model values, and local fit uncertainty approximations separately. Empirical red-noise adjustments remain separate estimates and do not rescale posterior credible intervals. Standard AAVSO result fields retain their symmetric format for compatibility.

NASA orbital values, errors, limit flags and publication references are retained per source. An eccentricity upper limit explicitly selects an assumed circular nominal orbit (`e=0`) for new reductions. A separate `external_orbital_uncertainty` envelope reports departures across the quoted orbital region, covering all unspecified periastron orientations and retaining joint b/a/R* posterior correlations. It also records approximate duration-preserving a/R* and stellar-density sensitivity. The limit does not supply a best value, a distribution below it, or a hard maximum beyond its quoted confidence region. Measured error regions also produce envelopes, not invented joint probability distributions. Source studies are alternatives and unknown star/planet omega conventions cover both interpretations. Saved fitted values, errors and posterior weights remain unchanged; the envelopes are not marginalised transit credible intervals. Override runs may supply a list in `optional_info.orbital_constraints`, with a source and `ecc`/`omega` objects containing `value`, `kind`, optional asymmetric errors and a paper-verified `confidence_probability`; `omega_convention` may be `planet`, `star`, or `unspecified`.

JSON and AAVSO posterior metadata report full weighted posterior histogram peaks. Uniform bin counts maximise an effective-count weighted adaptation of Knuth's evidence score, searching every integer through the number of distinct positive-weight draws; the effective count is `1/sum(normalised weights squared)`. This Monte Carlo adaptation is explicitly approximate, with objective, search range, selected score and resolution retained. Full-posterior bins and estimates stay fixed when zoomed. Non-geometry parameters additionally have normal approximations (weighted mean and standard deviation). No Gaussian or truncated Gaussian is fitted to b or inclination, which retain asymmetric intervals and one-sided limits. Medians and best joint model values remain separate; Tmid differences are recorded in seconds. Confidence is stated once. Conventional AAVSO Tc remains the fitted transit-model value.

With original likelihood context and joint transit posterior samples, post-fit importance sensitivity evaluates alternative fixed orbits without an optimiser or sampler, retaining the baseline, exposure integration, duration prior and geometry-prior normalisation. Stored fitted values, errors and weights remain unchanged. `ORBITAL RANDOM AND SYSTEMATIC UNCERTAINTY` reports conditional random intervals separately from explored orbital-assumption shifts, including Tmid in seconds. Grid refinement, likelihood replay, effective sample count, largest weight and support expansion are reported as diagnostics; explored extrema are not certified global bounds. An upper limit or marginal errors cannot specify the joint orbital PDF, so the additional orbital random sigma is explicitly unidentified and no envelope is added in quadrature. Optional paired `joint_posterior` samples (`ecc`, `omega_planet_degrees`, optional `weights`) retain external covariance and weights. Their modular conditional-posterior mixture separates within-orbit transit variance, between-orbit random variance and the reference-to-mixture mean shift using total variance. This does not re-fit e or omega. Analytic geometry envelopes remain separate.

FITS timestamps are selected by stored precision and explicit time-standard information. Numeric JD/MJD and ISO dates compete across midpoint, start/end and exposure-offset representations. `TimestampSelection.json` retains candidate values, precision and chosen conversions. Precise DATE-OBS/DATE-END beats rounded MJD-OBS. The estimated resolution is not a clock-calibration uncertainty. Archive reference epochs preserve their time standard and publication; new init files can specify `Published Mid-Transit Time Standard`. The old BJD-UTC key is ambiguous because earlier EXOTIC labelled TDB values with it, so its standard is verified against the matching archive epoch. Conversion to BJD_TDB is performed once; unresolved standards remain explicit diagnostics.

`TIMING REFERENCE AND TIMESTAMP SELECTION` in JSON and `TIMING-XC` in AAVSO report provenance plus a calculated MJD-OBS versus DATE-OBS Tmid comparison. It performs two deterministic fits to identical retained fluxes, errors and model settings with the respective converted timestamp series. Both fitted times and DATE-minus-MJD seconds are recorded alongside optimizer diagnostics. This is a comparison of joint point estimates, not an inferred average timestamp shift or a new posterior-estimator comparison. It leaves the production fit and fixed e/omega unchanged.
