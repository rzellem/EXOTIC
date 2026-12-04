# ########################################################################### #
#    Copyright (c) 2019-2020, California Institute of Technology.
#    All rights reserved.  Based on Government Sponsored Research under
#    contracts NNN12AA01C, NAS7-1407 and/or NAS7-03001.
#
#    Redistribution and use in source and binary forms, with or without
#    modification, are permitted provided that the following conditions
#    are met:
#      1. Redistributions of source code must retain the above copyright
#         notice, this list of conditions and the following disclaimer.
#      2. Redistributions in binary form must reproduce the above copyright
#         notice, this list of conditions and the following disclaimer in
#         the documentation and/or other materials provided with the
#         distribution.
#      3. Neither the name of the California Institute of
#         Technology (Caltech), its operating division the Jet Propulsion
#         Laboratory (JPL), the National Aeronautics and Space
#         Administration (NASA), nor the names of its contributors may be
#         used to endorse or promote products derived from this software
#         without specific prior written permission.
#
#    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS
#    "AS IS" AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT
#    LIMITED TO, THE IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR
#    A PARTICULAR PURPOSE ARE DISCLAIMED. IN NO EVENT SHALL THE CALIFORNIA
#    INSTITUTE OF TECHNOLOGY BE LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL,
#    SPECIAL, EXEMPLARY, OR CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED
#    TO, PROCUREMENT OF SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR
#    PROFITS; OR BUSINESS INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF
#    LIABILITY, WHETHER IN CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING
#    NEGLIGENCE OR OTHERWISE) ARISING IN ANY WAY OUT OF THE USE OF THIS
#    SOFTWARE, EVEN IF ADVISED OF THE POSSIBILITY OF SUCH DAMAGE.
#
# ########################################################################### #
#    EXOplanet Transit Interpretation Code (EXOTIC)
#    # NOTE: See companion file version.py for version info.
# ########################################################################### #
import hashlib
from json import dump, dumps
import math
from numpy import mean, median, std
from pathlib import Path
import re

try:
    from ..utils import (
        aavso_output_directory,
        format_aavso_exoplanet_name,
        format_value_and_uncertainty,
        format_value_with_uncertainty,
        positive_uncertainty_pair,
        round_to_2,
        safe_output_filename,
    )
except ImportError:
    from utils import (
        aavso_output_directory,
        format_aavso_exoplanet_name,
        format_value_and_uncertainty,
        format_value_with_uncertainty,
        positive_uncertainty_pair,
        round_to_2,
        safe_output_filename,
    )
try:
    from .version import __version__
except ImportError:
    from version import __version__
try:
    from ..transit_depth import (
        AREA_DEPTH_LABEL,
        OBSERVABLE_DEPTH_DELTA_LABEL,
        OBSERVABLE_DEPTH_LABEL,
        PRIOR_OBSERVABLE_DEPTH_LABEL,
        fit_transit_depth_summary,
        planet_dict_transit_errors,
        planet_dict_transit_parameters,
    )
except ImportError:
    from exotic.transit_depth import (
        AREA_DEPTH_LABEL,
        OBSERVABLE_DEPTH_DELTA_LABEL,
        OBSERVABLE_DEPTH_LABEL,
        PRIOR_OBSERVABLE_DEPTH_LABEL,
        fit_transit_depth_summary,
        planet_dict_transit_errors,
        planet_dict_transit_parameters,
    )


def _format_depth(value, error):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(value):
        return None
    try:
        error = float(error)
    except (TypeError, ValueError):
        error = math.nan
    if math.isfinite(error) and error >= 0:
        return f"{format_value_with_uncertainty(value, error)} [%]"
    return f"{round_to_2(value)} +/- n/a [%]"


def _depth_final_params(fit, planet_dict=None, limb_darkening=None):
    depth_summary = fit_transit_depth_summary(
        fit,
        prior_parameters=planet_dict_transit_parameters(
            planet_dict,
            limb_darkening=limb_darkening,
            fallback=getattr(fit, 'prior', None),
        ),
        prior_errors=planet_dict_transit_errors(planet_dict, limb_darkening=limb_darkening),
    )
    entries = {}
    for label, value_key, error_key in (
        (AREA_DEPTH_LABEL, 'area_depth', 'area_depth_error'),
        (OBSERVABLE_DEPTH_LABEL, 'observable_depth', 'observable_depth_error'),
        (PRIOR_OBSERVABLE_DEPTH_LABEL, 'prior_observable_depth', 'prior_observable_depth_error'),
        (OBSERVABLE_DEPTH_DELTA_LABEL, 'observable_depth_prior_delta', 'observable_depth_prior_delta_error'),
    ):
        text = _format_depth(depth_summary.get(value_key), depth_summary.get(error_key))
        if text is not None:
            entries[label] = text
    return entries


def _depth_result_entry(value, error):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(value):
        return None
    try:
        error = float(error)
    except (TypeError, ValueError):
        error = math.nan
    if math.isfinite(error) and error >= 0:
        value_text, uncertainty_text = format_value_and_uncertainty(value, error)
    else:
        value_text, uncertainty_text = str(round_to_2(value)), None
    entry = {'value': value_text, 'units': "percent"}
    if uncertainty_text is not None:
        entry['uncertainty'] = uncertainty_text
    return entry


def _result_entry(value, error, units=None):
    value_text, uncertainty_text = format_value_and_uncertainty(value, error)
    entry = {'value': value_text, 'uncertainty': uncertainty_text}
    if units:
        entry['units'] = units
    return entry


class OutputFiles:
    def __init__(self, fit, p_dict, i_dict, planetdir):
        self.fit = fit
        self.p_dict = p_dict
        self.plname = p_dict['pl_name'] 
        self.p_dict['pl_name'] = re.sub(r"[-.]([a-kA-K]|\d{1,2})$", r" \1", self.p_dict['pl_name'], count=1)
        self.i_dict = i_dict
        self.durs = fit.duration_measured
        self.dir = Path(planetdir)
        
    def final_lightcurve(self, phase):
        params_file = self.dir / safe_output_filename(
            "FinalLightCurve",
            self.plname,
            "TESS",
            extension="csv",
        )

        with params_file.open('w') as f:
            f.write(f"# FINAL TIMESERIES OF {self.p_dict['pl_name']}\n")
            f.write("# BJD_TDB,Orbital Phase,Flux,Uncertainty,Model,Airmass\n")

            for bjd, phase, flux, fluxerr, model, am in zip(self.fit.time, phase, self.fit.detrended,
                                                            self.fit.dataerr / self.fit.airmass_model,
                                                            self.fit.transit, self.fit.airmass_model):
                f.write(f"{bjd}, {phase}, {flux}, {fluxerr}, {model}, {am}\n")

    def final_planetary_params(self, phot_opt, comp_star=None, comp_coords=None, min_aper=None, min_annul=None):
        params_file = self.dir / safe_output_filename(
            "FinalParams",
            self.plname,
            "TESS",
            extension="json",
        )

        params_num = {
            "Mid-Transit Time (Tmid)": (
                f"{format_value_with_uncertainty(self.fit.parameters['tmid'], self.fit.errors['tmid'])} "
                "BJD_TDB"
            ),
            "Ratio of Planet to Stellar Radius (Rp/Rs)": format_value_with_uncertainty(
                self.fit.parameters['rprs'], self.fit.errors['rprs']
            ),
            "Semi Major Axis/Star Radius (a/Rs)": (
                f"{format_value_with_uncertainty(self.fit.parameters['ars'], self.fit.errors['ars'])} "
            ),
            "Airmass coefficient 1 (a1)": format_value_with_uncertainty(
                self.fit.parameters['a1'], self.fit.errors['a1']
            ),
            "Airmass coefficient 2 (a2)": format_value_with_uncertainty(
                self.fit.parameters['a2'], self.fit.errors['a2']
            ),
            "Scatter in the residuals of the lightcurve fit is": f"{round_to_2(100. * std(self.fit.residuals / median(self.fit.data)))} %",
        }
        depth_params = _depth_final_params(self.fit, self.p_dict)
        params_num = {
            "Mid-Transit Time (Tmid)": params_num["Mid-Transit Time (Tmid)"],
            "Ratio of Planet to Stellar Radius (Rp/Rs)": params_num["Ratio of Planet to Stellar Radius (Rp/Rs)"],
            **depth_params,
            "Semi Major Axis/Star Radius (a/Rs)": params_num["Semi Major Axis/Star Radius (a/Rs)"],
            "Airmass coefficient 1 (a1)": params_num["Airmass coefficient 1 (a1)"],
            "Airmass coefficient 2 (a2)": params_num["Airmass coefficient 2 (a2)"],
            "Scatter in the residuals of the lightcurve fit is": params_num["Scatter in the residuals of the lightcurve fit is"],
        }

        if phot_opt:
            transit_fit_comp_text = (
                f"#{comp_star} - {comp_coords}"
                if comp_star is not None and min_aper >= 0
                else str(comp_star)
            )
            phot_ext = {
                "Transit Fit Comparison Star": transit_fit_comp_text
            }
            if min_aper == 0:
                phot_ext["Optimal Method"] = "PSF photometry"
            else:
                phot_ext["Optimal Aperture"] = f"{abs(min_aper)}"
                phot_ext["Optimal Annulus"] = f"{min_annul}"
            params_num.update(phot_ext)

        params_num["Transit Duration (day)"] = format_value_with_uncertainty(
            mean(self.durs), std(self.durs)
        )
        final_params = {'FINAL PLANETARY PARAMETERS': params_num}

        with params_file.open('w') as f:
            dump(final_params, f, indent=4)

    def aavso(self, airmasses, ld0, ld1, ld2, ld3, tmidstr):
        priors_dict, filter_dict, results_dict = aavso_dicts(self.p_dict, self.fit, self.i_dict, self.durs,
                                                             ld0, ld1, ld2, ld3)
        gaia_dist = "" if self.p_dict.get('dist') is None else str(self.p_dict.get('dist'))
        gaia_pmra = "" if self.p_dict.get('pm_ra') is None else str(self.p_dict.get('pm_ra'))
        gaia_pmdec = "" if self.p_dict.get('pm_dec') is None else str(self.p_dict.get('pm_dec'))
        gaia_dist_header = f"#GAIADIST={gaia_dist}\n" if gaia_dist else ""
        gaia_pmra_header = f"#GAIAPMRA={gaia_pmra}\n" if gaia_pmra else ""
        gaia_pmdec_header = f"#GAIAPMDEC={gaia_pmdec}\n" if gaia_pmdec else ""

        # Content-address only the small in-memory fit-results dictionary so
        # distinct reductions of the same target/epoch retain distinct reports.
        # Those existing identifiers cannot distinguish changed fit results.
        # Compute once here at report creation; no science file is scanned.
        hash_object = hashlib.sha256(dumps(results_dict).encode())
        hash_id = hash_object.hexdigest()[:32]

        params_file = aavso_output_directory(self.dir) / safe_output_filename(
            tmidstr,
            hash_id,
            self.plname,
            "AAVSO",
            extension="txt",
        )

        with params_file.open('w') as f:
            f.write("#TYPE=EXOPLANET\n"  # fixed
                    f"#OBSCODE=TESS\n"  # UI
                    f"#SECONDARY_OBSCODES=\n"  # UI 
                    f"#SOFTWARE=EXOTIC v{__version__}\n"  # fixed
                    "#DELIM=,\n"  # fixed
                    "#DATE_TYPE=BJD_TDB\n"  # fixed
                    f"#OBSTYPE=CCD\n"
                    f"#STAR_NAME={self.p_dict['hostname']}\n"  # code yields
                    f"#EXOPLANET_NAME={format_aavso_exoplanet_name(self.p_dict['pl_name'])}\n"  # code yields
                    f"#BINNING=1x1\n"  # uhhh i just put One. 
                    f"#EXPOSURE_TIME={self.i_dict.get('exposure', -1)}\n"  # UI 
                    f"{gaia_dist_header}"
                    f"{gaia_pmra_header}"
                    f"{gaia_pmdec_header}"
                    f"#COMP_STAR-XC=null\n"
                    f"#NOTES=TESS Data\n"
                    "#DETREND_PARAMETERS=AIRMASS, AIRMASS CORRECTION FUNCTION\n"  # fixed
                    "#MEASUREMENT_TYPE=Rnflux\n"  # fixed
                    f"#FILTER=I\n" 
                    f"#FILTER-XC={dumps(filter_dict)}\n"
                    f"#PRIORS=Period={format_value_with_uncertainty(self.p_dict['pl_orbper'], self.p_dict['pl_orbpererr1'])}"
                    f",a/R*={format_value_with_uncertainty(self.p_dict['pl_ratdor'], self.p_dict['pl_ratdorerr1'])}"
                    f",inc={format_value_with_uncertainty(self.p_dict['pl_orbincl'], self.p_dict['pl_orbinclerr1'])}"
                    f",ecc={round_to_2(self.p_dict['pl_orbeccen'])}"
                    f",u0={round_to_2(ld0)}"
                    f",u1={round_to_2(ld1)}"
                    f",u2={round_to_2(ld2)}"
                    f",u3={round_to_2(ld3)}\n"
                    f"#PRIORS-XC={dumps(priors_dict)}\n"  # code yields
                    f"#RESULTS=Tc={format_value_with_uncertainty(self.fit.parameters['tmid'], self.fit.errors['tmid'])}"
                    f",Rp/R*={format_value_with_uncertainty(self.fit.parameters['rprs'], self.fit.errors['rprs'])}"
                    f",Am1=0"
                    f",Am2=0\n"
                    f"#RESULTS-XC={dumps(results_dict)}\n")  # code yields

            f.write(
                "# EXOTIC is developed by Exoplanet Watch (exoplanets.nasa.gov/exoplanet-watch/), a citizen science "
                "project managed by NASA's Jet Propulsion Laboratory on behalf of NASA's Universe of Learning. "
                "This work is supported by NASA under award number NNX16AC65A to the "
                "Space Telescope Science Institute.\n"
                "# Use of this data is governed by the AAVSO Data Usage Guidelines: "
                "aavso.org/data-usage-guidelines\n")

            f.write("#DATE,DIFF,ERR,DETREND_1,DETREND_2\n")
            for aavsoC in range(0, len(self.fit.time)):
                # f.write(f"{round(self.fit.time[aavsoC], 8)},{round(self.fit.data[aavsoC] / self.fit.parameters['a1'], 7)},"
                #         f"{round(self.fit.dataerr[aavsoC] / self.fit.parameters['a1'], 7)},{round(airmasses[aavsoC], 7)},"
                #         f"{round(self.fit.airmass_model[aavsoC] / self.fit.parameters['a1'], 7)}\n")
                f.write(f"{round(self.fit.time[aavsoC], 8)},{round(self.fit.data[aavsoC], 7)},"
                        f"{round(self.fit.dataerr[aavsoC], 7)},{0.0},"
                        f"{1.000}\n")

# *********** FOR CSV ************
    def aavso_csv(self, airmasses, ld0, ld1, ld2, ld3,tmidstr):
            priors_dict, filter_dict, results_dict = aavso_dicts(self.p_dict, self.fit, self.i_dict, self.durs,
                                                                ld0, ld1, ld2, ld3)
            gaia_dist = "" if self.p_dict.get('dist') is None else str(self.p_dict.get('dist'))
            gaia_pmra = "" if self.p_dict.get('pm_ra') is None else str(self.p_dict.get('pm_ra'))
            gaia_pmdec = "" if self.p_dict.get('pm_dec') is None else str(self.p_dict.get('pm_dec'))
            gaia_dist_header = f"#GAIADIST={gaia_dist}\n" if gaia_dist else ""
            gaia_pmra_header = f"#GAIAPMRA={gaia_pmra}\n" if gaia_pmra else ""
            gaia_pmdec_header = f"#GAIAPMDEC={gaia_pmdec}\n" if gaia_pmdec else ""

            params_file = aavso_output_directory(self.dir) / safe_output_filename(
                "TESS",
                tmidstr,
                self.p_dict['pl_name'],
                "lightcurve",
                extension="csv",
            )

            with params_file.open('w') as f:
                f.write("#TYPE=EXOPLANET\n"  # fixed
                        f"#OBSCODE=TESS\n"  # UI
                        f"#SECONDARY_OBSCODES=\n"  # UI 
                        f"#SOFTWARE=EXOTIC v{__version__}\n"  # fixed
                        "#DELIM=,\n"  # fixed
                        "#DATE_TYPE=BJD_TDB\n"  # fixed
                        f"#OBSTYPE=CCD\n"
                        f"#STAR_NAME={self.p_dict['hostname']}\n"  # code yields
                        f"#EXOPLANET_NAME={format_aavso_exoplanet_name(self.p_dict['pl_name'])}\n"  # code yields
                        f"#BINNING=1x1\n"  # uhhh i just put One. 
                        f"#EXPOSURE_TIME={self.i_dict.get('exposure', -1)}\n"  # UI 
                        f"{gaia_dist_header}"
                        f"{gaia_pmra_header}"
                        f"{gaia_pmdec_header}"
                        f"#COMP_STAR-XC=null\n"
                        f"#NOTES=TESS Data\n"
                        "#DETREND_PARAMETERS=AIRMASS, AIRMASS CORRECTION FUNCTION\n"  # fixed
                        "#MEASUREMENT_TYPE=Rnflux\n"  # fixed
                        f"#FILTER=I\n" 
                        f"#FILTER-XC={dumps(filter_dict)}\n"
                        f"#PRIORS=Period={format_value_with_uncertainty(self.p_dict['pl_orbper'], self.p_dict['pl_orbpererr1'])}"
                        f",a/R*={format_value_with_uncertainty(self.p_dict['pl_ratdor'], self.p_dict['pl_ratdorerr1'])}"
                        f",inc={format_value_with_uncertainty(self.p_dict['pl_orbincl'], self.p_dict['pl_orbinclerr1'])}"
                        f",ecc={round_to_2(self.p_dict['pl_orbeccen'])}"
                        f",u0={round_to_2(ld0)}"
                        f",u1={round_to_2(ld1)}"
                        f",u2={round_to_2(ld2)}"
                        f",u3={round_to_2(ld3)}\n"
                        f"#PRIORS-XC={dumps(priors_dict)}\n"  # code yields
                        f"#RESULTS=Tc={format_value_with_uncertainty(self.fit.parameters['tmid'], self.fit.errors['tmid'])}"
                        f",Rp/R*={format_value_with_uncertainty(self.fit.parameters['rprs'], self.fit.errors['rprs'])}"
                        f",Am1=0"
                        f",Am2=0\n"
                        f"#RESULTS-XC={dumps(results_dict)}\n")  # code yields

                f.write(
                    "# EXOTIC is developed by Exoplanet Watch (exoplanets.nasa.gov/exoplanet-watch/), a citizen science "
                    "project managed by NASA's Jet Propulsion Laboratory on behalf of NASA's Universe of Learning. "
                    "This work is supported by NASA under award number NNX16AC65A to the "
                    "Space Telescope Science Institute.\n"
                    "# Use of this data is governed by the AAVSO Data Usage Guidelines: "
                    "aavso.org/data-usage-guidelines\n")

                f.write("#DATE,DIFF,ERR,DETREND_1,DETREND_2\n")
                for aavsoC in range(0, len(self.fit.time)):
                    # f.write(f"{round(self.fit.time[aavsoC], 8)},{round(self.fit.data[aavsoC] / self.fit.parameters['a1'], 7)},"
                    #         f"{round(self.fit.dataerr[aavsoC] / self.fit.parameters['a1'], 7)},{round(airmasses[aavsoC], 7)},"
                    #         f"{round(self.fit.airmass_model[aavsoC] / self.fit.parameters['a1'], 7)}\n")
                    f.write(f"{round(self.fit.time[aavsoC], 8)},{round(self.fit.data[aavsoC], 7)},"
                            f"{round(self.fit.dataerr[aavsoC], 7)},{round(airmasses[aavsoC], 7)},"
                            f"{round(self.fit.airmass_model[aavsoC], 7)}\n")


def aavso_dicts(planet_dict, fit, i_dict, durs, ld0, ld1, ld2, ld3):
    priors = {
        'Period': _result_entry(
            planet_dict['pl_orbper'], planet_dict['pl_orbpererr1'], units="days"
        ),
        'a/R*': _result_entry(planet_dict['pl_ratdor'], planet_dict['pl_ratdorerr1']),
        'inc': _result_entry(
            planet_dict['pl_orbincl'], planet_dict['pl_orbinclerr1'], units="degrees"
        ),
        'ecc': {
            'value': str(round_to_2(planet_dict['pl_orbeccen'])),
            'uncertainty': None,
        },
        'u0': {
            'value': str(round_to_2(ld0)),
            'uncertainty': None
        },
        'u1': {
            'value': str(round_to_2(ld1)),
            'uncertainty': None
        },
        'u2': {
            'value': str(round_to_2(ld2)),
            'uncertainty': None
        },
        'u3': {
            'value': str(round_to_2(ld3)),
            'uncertainty': None
        }
    }
    for label, column in (('inc', 'pl_orbincl'), ('Period', 'pl_orbper'), ('a/R*', 'pl_ratdor')):
        sides = positive_uncertainty_pair(planet_dict.get(column + 'err2'), planet_dict.get(column + 'err1'))
        if sides is not None:
            priors[label].update(value=str(planet_dict[column]), uncertainty_lower=sides[0], uncertainty_upper=sides[1])

    filter_type = {
        'name': "I",
        'filter_width': {
            'left_side_wavelength': {
                'value': 600,
                'units': "nm"
            },
            'right_side_wavelength': {
                'value': 1000,
                'units': "nm"
            }
        },
    }

    results = {
        'Tc': _result_entry(fit.parameters['tmid'], fit.errors['tmid'], units="BJD_TDB"),
        'Rp/R*': _result_entry(fit.parameters['rprs'], fit.errors['rprs']),
        'Am1': {
            'value': 0,
            'uncertainty': None
        },
        'Am2': {
            'value': 0,
            'uncertainty': None
        },
        'Duration': _result_entry(mean(durs), std(durs), units="days"),
    }

    # try to add a/Rs if it exists
    if 'ars' in fit.errors:
        results['a/R*'] = _result_entry(fit.parameters['ars'], fit.errors['ars'])

    # check for inclination
    if 'inc' in fit.errors:
        results['inc'] = _result_entry(
            fit.parameters['inc'], fit.errors['inc'], units="degrees"
        )

    limb_darkening = (ld0, ld1, ld2, ld3)
    depth_summary = fit_transit_depth_summary(
        fit,
        prior_parameters=planet_dict_transit_parameters(
            planet_dict,
            limb_darkening=limb_darkening,
            fallback=getattr(fit, 'prior', None),
        ),
        prior_errors=planet_dict_transit_errors(planet_dict, limb_darkening=limb_darkening),
    )
    for label, value_key, error_key in (
        (AREA_DEPTH_LABEL, 'area_depth', 'area_depth_error'),
        (OBSERVABLE_DEPTH_LABEL, 'observable_depth', 'observable_depth_error'),
        (PRIOR_OBSERVABLE_DEPTH_LABEL, 'prior_observable_depth', 'prior_observable_depth_error'),
        (OBSERVABLE_DEPTH_DELTA_LABEL, 'observable_depth_prior_delta', 'observable_depth_prior_delta_error'),
    ):
        entry = _depth_result_entry(depth_summary.get(value_key), depth_summary.get(error_key))
        if entry is not None:
            results[label] = entry

    return priors, filter_type, results
