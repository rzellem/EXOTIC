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
import astropy.constants as const
from astropy.coordinates import SkyCoord
import astropy.units as u
from io import StringIO
import json
import numpy as np
import os
import pandas
import re
import requests
import time
import urllib.parse
from tenacity import RetryError, retry, retry_if_exception_type, stop_after_attempt, \
    wait_exponential
try:
    from orbital_uncertainty import archive_orbital_records, nominal_eccentricity
except ImportError:
    from ..orbital_uncertainty import archive_orbital_records, nominal_eccentricity
try:
    from ..timing import time_standard
except ImportError:
    from timing import time_standard
try:
    from ..utils import positive_uncertainty_pair, TRANSIT_ERROR_FIELDS
except ImportError:
    from utils import positive_uncertainty_pair, TRANSIT_ERROR_FIELDS

# constants
AU = const.au # m
R_SUN = const.R_sun # m
R_JUP = const.R_jup # m

# These columns contain catalogue metadata even when every CSV value is empty.
_ARCHIVE_TEXT_COLUMNS = ('pl_name', 'hostname', 'pl_tsystemref', 'pl_refname', 'pl_pubdate')

# CALCULATED VALUES
G = const.G.to(AU**3 / (const.M_sun * u.day**2))                    # AU^3 /(msun * day^2)
SA = lambda m, p: (G * m * p ** 2. / (4. * np.pi ** 2.)) ** (1. / 3.)  # Keplerian semi-major axis (au)


def result_if_max_retry_count(retry_state):
    pass


def _metadata_text(*values):
    for value in values:
        if value is None or isinstance(value, (float, np.floating)) and not np.isfinite(value):
            continue
        text = str(value).strip()
        if text and text.upper() not in ('NAN', 'NONE', 'NULL', 'UNKNOWN'):
            return text
    return None


def _strip_observation_phase_suffix(name):
    """Remove scheduler phase labels that are not part of a target name."""
    text = str(name or '').strip()
    return re.sub(r'(?:\s+(?:ingress|egress))+\s*$', '', text, flags=re.IGNORECASE).strip()


def _collapse_number_planet_letter_spaces(name):
    """Keep a trailing single planet letter attached to its numeric identifier."""
    return re.sub(r'(?<=\d)\s+(?=[a-z](?:\s|$))', '', str(name or '').strip())


def planet_name_lookup_candidates(name):
    """Return progressively smaller names for tolerant archive matching.

    The exact value is retained first.  Observation-phase suffixes are then
    removed, spaces between a number and a single planet letter are collapsed,
    and finally each contiguous group of remaining space-separated terms is
    offered from longest to shortest.
    """
    candidates = []

    def add(value):
        value = str(value or '').strip()
        if value and value not in candidates:
            candidates.append(value)

    original = str(name or '').strip()
    add(original)
    without_phase = _strip_observation_phase_suffix(original)
    add(without_phase)
    collapsed = _collapse_number_planet_letter_spaces(without_phase)
    add(collapsed)

    parts = collapsed.split()
    for width in range(len(parts) - 1, 0, -1):
        for start in range(0, len(parts) - width + 1):
            add(' '.join(parts[start:start + width]))

    return candidates


class NASAExoplanetArchive:

    def __init__(self, planet=None, candidate=False, non_interactive=False):
        self.planet = planet
        self.candidate = bool(candidate)
        self.pl_dict = None
        self.orbital_constraints = []
        self.non_interactive = bool(non_interactive)

        # CONFIGURATIONS
        self.requests_timeout = 16, 512  # connection timeout, response timeout in secs.

    def planet_info(self, fancy=False):
        # fancy keys matching inits fil
        if fancy:
            coord = SkyCoord(ra=self.pl_dict['ra'] * u.degree, dec=self.pl_dict['dec'] * u.degree)
            rastr = coord.to_string('hmsdms', sep=':').split(' ')[0]
            decstr = coord.to_string('hmsdms', sep=':').split(' ')[1]

            flabels = {
                "Target Star RA": rastr,
                "Target Star Dec": decstr,
                "Planet Name": self.pl_dict['pName'],
                "Host Star Name": self.pl_dict['sName'],
                "Orbital Period (days)": self.pl_dict['pPer'],
                "Orbital Period Uncertainty": self.pl_dict['pPerUnc'],
                "Published Mid-Transit Time": self.pl_dict['midT'],
                "Published Mid-Transit Time Standard": _metadata_text(self.pl_dict.get('midTStandard')) or 'UNKNOWN',
                "Published Mid-Transit Time Reference": _metadata_text(self.pl_dict.get('midTSource')),
                "Mid-Transit Time Uncertainty": self.pl_dict['midTUnc'],
                "Ratio of Planet to Stellar Radius (Rp/Rs)": self.pl_dict['rprs'],
                "Ratio of Planet to Stellar Radius (Rp/Rs) Uncertainty": self.pl_dict['rprsUnc'],
                "Ratio of Distance to Stellar Radius (a/Rs)": self.pl_dict['aRs'],
                "Ratio of Distance to Stellar Radius (a/Rs) Uncertainty": self.pl_dict['aRsUnc'],
                "Orbital Inclination (deg)": self.pl_dict['inc'],
                "Orbital Inclination (deg) Uncertainty": self.pl_dict['incUnc'],
                "Orbital Inclination (deg) (+) Uncertainty": self.pl_dict.get('incUncPos'),
                "Orbital Inclination (deg) (-) Uncertainty": self.pl_dict.get('incUncNeg'),
                "Orbital Eccentricity (0 if null)": self.pl_dict['ecc'],
                "Argument of Periastron (deg)": self.pl_dict['omega'],
                "Star Effective Temperature (K)": self.pl_dict['teff'],
                "Star Effective Temperature (+) Uncertainty": self.pl_dict['teffUncPos'],
                "Star Effective Temperature (-) Uncertainty": self.pl_dict['teffUncNeg'],
                "Star Metallicity ([FE/H])": self.pl_dict['met'],
                "Star Metallicity (+) Uncertainty": self.pl_dict['metUncPos'],
                "Star Metallicity (-) Uncertainty": self.pl_dict['metUncNeg'],
                "Star Surface Gravity (log(g))": self.pl_dict['logg'],
                "Star Surface Gravity (+) Uncertainty": self.pl_dict['loggUncPos'],
                "Star Surface Gravity (-) Uncertainty": self.pl_dict['loggUncNeg'],
                "Star Distance (pc)": self.pl_dict['dist'],
                "Star Proper Motion RA (mas/yr)": self.pl_dict['pm_ra'],
                "Star Proper Motion DEC (mas/yr)": self.pl_dict['pm_dec']
            }
            for key, label in TRANSIT_ERROR_FIELDS.values():
                for suffix, sign in (('Neg', '-'), ('Pos', '+')):
                    value = self.pl_dict.get(key + suffix)
                    if value is not None:
                        flabels[f'{label} ({sign}) Uncertainty'] = value

            return json.dumps(flabels, indent=4)
        else:
            try:
                self.planet, candidate = self._new_scrape(filename="eaConf.json")
            except (RetryError, requests.exceptions.RequestException, ConnectionError):
                print(
                    f"NASA Exoplanet Archive lookup failed for {self.planet}. "
                    "Falling back to the NextAstro NEA cache server.",
                    flush=True,
                )
                if not self._load_params_from_nextastro_cache():
                    raise
                candidate = self.candidate
                catalog = 'candidate' if candidate else 'NASA Exoplanet Archive'
                print(
                    f"Successfully loaded cached {catalog} parameters for {self.planet} "
                    "from the NextAstro NEA cache server!",
                    flush=True,
                )
                return self.planet, candidate, self.pl_dict

            if not candidate:
                with open("eaConf.json", "r") as confirmed:
                    data = json.load(confirmed)
                    planets = [data[i]['pl_name'] for i in range(len(data))]
                    idx = planets.index(self.planet)
                    self._get_params(data[idx])
                    print(f"Successfully found {self.planet} in the NASA Exoplanet Archive!")

            self.candidate = candidate
            return self.planet, candidate, self.pl_dict

    @staticmethod
    def _extract_value_and_errors(payload):
        if not isinstance(payload, dict):
            return payload, None, None

        value = payload.get('value')
        err_plus = payload.get('errPlus')
        err_minus = payload.get('errMinus')
        return value, err_plus, err_minus

    @staticmethod
    def _negative_error(value):
        if value is None:
            return None
        return -abs(value)

    @classmethod
    def _cached_orbit_parameter(cls, params, value_key, uncertainty_key):
        entry = params.get(value_key)
        value, upper, lower = cls._extract_value_and_errors(entry)
        uncertainty = params.get(uncertainty_key) or {}
        if isinstance(uncertainty, dict):
            if upper is None:
                upper = uncertainty.get('errPlus')
            if lower is None:
                lower = uncertainty.get('errMinus')
        limit = entry.get('limitFlag') if isinstance(entry, dict) else None
        if limit is None and isinstance(uncertainty, dict):
            limit = uncertainty.get('limitFlag')
        if limit is None and positive_uncertainty_pair(lower, upper) is not None:
            limit = 0  # Legacy cache supplies measured error bars without a flag.
        return value, upper, lower, limit

    @staticmethod
    def _candidate_name_reason(name):
        if not isinstance(name, str):
            return None

        normalized = name.strip().upper()
        if not normalized:
            return None

        if normalized.startswith('TIC'):
            return "the name starts with 'TIC'"

        if re.search(r'\.\d{2,}$', normalized):
            return "the name ends with a decimal suffix"

        return None

    def _load_params_from_nextastro_cache(self):
        if not self.planet:
            return False

        endpoint = "https://archive.nextastro.org/api/exoplanet_params"
        response = requests.get(
            endpoint,
            params={'name': self.planet},
            timeout=self.requests_timeout
        )
        if response.status_code == 404:
            return False
        response.raise_for_status()
        payload = response.json()
        params = payload.get('params') if isinstance(payload, dict) else None

        if not isinstance(params, dict):
            return False

        period, period_ep, period_em = self._extract_value_and_errors(params.get('orbitalPeriodDays'))
        midt, midt_ep, midt_em = self._extract_value_and_errors(params.get('midTransitTimeDays'))
        rprs, rprs_ep, rprs_em = self._extract_value_and_errors(params.get('rpOverRs'))
        ars, ars_ep, ars_em = self._extract_value_and_errors(params.get('aOverRs'))
        incl, incl_ep, incl_em = self._extract_value_and_errors(params.get('inclinationDeg'))
        ecc, ecc_ep, ecc_em, ecc_limit = self._cached_orbit_parameter(params, 'eccentricity', 'eccentricityUncertainty')
        omega, omega_ep, omega_em, omega_limit = self._cached_orbit_parameter(
            params, 'argPeriastronDeg', 'argPeriastronUncertaintyDeg',
        )
        depth, depth_ep, depth_em = self._extract_value_and_errors(params.get('transitDepth'))
        teff, teff_ep, teff_em = self._extract_value_and_errors(params.get('starTeffK'))
        feh, feh_ep, feh_em = self._extract_value_and_errors(params.get('starFeh'))
        logg, logg_ep, logg_em = self._extract_value_and_errors(params.get('starLogg'))

        mapped_data = {
            'orbital_constraints': params.get('orbitalConstraints'),
            'pl_name': params.get('name', self.planet),
            'hostname': params.get('hostStarName'),
            'ra': params.get('raDeg'),
            'dec': params.get('decDeg'),
            'pl_orbper': period,
            'pl_orbpererr1': period_ep,
            'pl_orbpererr2': self._negative_error(period_em),
            'pl_tranmid': midt,
            'pl_tranmiderr1': midt_ep,
            'pl_tranmiderr2': self._negative_error(midt_em),
            'pl_tsystemref': params.get('midTransitTimeStandard') or (
                params['midTransitTimeDays'].get('timeStandard')
                if isinstance(params.get('midTransitTimeDays'), dict) else None),
            'pl_refname': params.get('midTransitTimeReference'),
            'pl_ratror': rprs,
            'pl_ratrorerr1': rprs_ep,
            'pl_ratrorerr2': self._negative_error(rprs_em),
            'pl_ratdor': ars,
            'pl_ratdorerr1': ars_ep,
            'pl_ratdorerr2': self._negative_error(ars_em),
            'pl_orbincl': incl,
            'pl_orbinclerr1': incl_ep,
            'pl_orbinclerr2': self._negative_error(incl_em),
            'pl_orbeccen': ecc,
            'pl_orbeccenerr1': ecc_ep,
            'pl_orbeccenerr2': self._negative_error(ecc_em),
            'pl_orbeccenlim': ecc_limit,
            'pl_orblper': omega,
            'pl_orblpererr1': omega_ep,
            'pl_orblpererr2': self._negative_error(omega_em),
            'pl_orblperlim': omega_limit,
            'st_teff': teff,
            'st_tefferr1': teff_ep,
            'st_tefferr2': self._negative_error(teff_em),
            'st_met': feh,
            'st_meterr1': feh_ep,
            'st_meterr2': self._negative_error(feh_em),
            'st_logg': logg,
            'st_loggerr1': logg_ep,
            'st_loggerr2': self._negative_error(logg_em),
            'sy_dist': None,
            'sy_pmra': None,
            'sy_pmdec': None,
        }
        if rprs is None and isinstance(params.get('transitDepth'), dict):
            depth_units = params['transitDepth'].get('unit', 'percent')
            scale = {'percent': 1., 'ppt': 0.1, 'fraction': 100.}.get(depth_units)
            if scale is not None and depth is not None:
                mapped_data.update(pl_trandep=depth * scale,
                                   pl_trandeperr1=None if depth_ep is None else depth_ep * scale,
                                   pl_trandeperr2=None if depth_em is None else depth_em * scale)

        self.planet = mapped_data['pl_name']
        self._get_params(mapped_data)
        source = params.get('source') or {}
        self.candidate = isinstance(source, dict) and source.get('table') in ('toi', 'toi_targets')
        return True

    @staticmethod
    def dataframe_to_jsonfile(dataframe, filename):
        jsondata = json.loads(dataframe.to_json(orient='table', index=False))
        with open(filename, "w") as f:
            f.write(json.dumps(jsondata['data'], indent=4))

    def _tap_query(self, base_url, query, dataframe=True):
        # Build the ADQL query string
        adql_query = ' '.join(f"{k} {v}" for k, v in query.items() if k != "format")
        adql_query = adql_query.strip()  # Remove any trailing space

        # URL-encode the entire ADQL query
        encoded_query = urllib.parse.quote(adql_query)

        # Build the full URL with the encoded query
        # Since base_url already ends with 'query=', we append the encoded query directly
        uri_full = f"{base_url}{encoded_query}&format={query.get('format', 'csv')}"

        # Send the request
        response = requests.get(uri_full, timeout=self.requests_timeout)

        # A non-CSV answer is an outage, not data. On 2026-09-17 the archive put
        # a Cloudflare browser challenge in front of TAP/sync (HTTP 403,
        # "cf-mitigated: challenge", an HTML page saying "Just a moment...");
        # parsing that page as CSV produced "'DataFrame' object has no attribute
        # 'pl_name'" three slow retries later, and the NextAstro cache fallback
        # never ran because that is not a RequestException. Raise one, so the
        # existing retry-then-cache path handles it and the message says what
        # actually happened.
        content_type = response.headers.get('content-type', '')
        if response.status_code != 200 or 'text/html' in content_type:
            reason = ("a browser challenge (Cloudflare 'cf-mitigated: challenge')"
                      if response.headers.get('cf-mitigated') == 'challenge' or 'Just a moment' in response.text[:2000]
                      else f"HTTP {response.status_code} with content-type {content_type or 'unknown'}")
            raise requests.exceptions.RequestException(
                f"The NASA Exoplanet Archive API returned {reason} instead of data. The archive itself is "
                "reachable in a browser; its API is temporarily unavailable to scripts. EXOTIC will use cached "
                "parameters if it has them; otherwise enter the planetary parameters in the initialization file "
                "from https://exoplanetarchive.ipac.caltech.edu and run again.")

        if dataframe:
            # All-empty metadata otherwise becomes float64, which pandas 3
            # cannot fill with a later publication's label (e.g. BJD-TDB).
            return pandas.read_csv(
                StringIO(response.text), float_precision='round_trip',
                dtype={column: object for column in _ARCHIVE_TEXT_COLUMNS},
            )
        else:
            return response.text

    def resolve_name(self):
        """Resolve confirmed planets and candidates, preferring NextAstro's cache.

        Retained for existing Colab notebooks and other callers. A successful
        planet_info() lookup is already a resolution and needs no second query.
        Missing fit priors do not make a recognised candidate name invalid.
        """
        if self.pl_dict and self.pl_dict.get('pName') == self.planet:
            return True
        if not self.planet or not self.planet.strip():
            return False

        try:
            if self._load_params_from_nextastro_cache():
                return True
            print(f"{self.planet} is not in the NextAstro cache; checking the NASA confirmed-planet table.")
        except requests.exceptions.RequestException as error:
            print(f"NextAstro name lookup failed for {self.planet}: {error}. "
                  "Checking the NASA confirmed-planet table.")

        uri_ipac_base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query="
        uri_ipac_query = {
            # Table columns: https://exoplanetarchive.ipac.caltech.edu/docs/API_PS_columns.html
            "select": "pl_name,hostname",
            "from": "ps",  # Table name
            "where": "tran_flag = 1",
            "order by": "pl_pubdate desc",
            "format": "csv"
        }

        if self.planet:
            uri_ipac_query["where"] += f" and pl_name = '{self.planet}'"

        default = self._tap_query(uri_ipac_base, uri_ipac_query)

        if len(default) == 0:
            return False
        else:
            return True

    @retry(stop=stop_after_attempt(3),
           wait=wait_exponential(multiplier=1, min=10, max=20),
           retry=(retry_if_exception_type(requests.exceptions.RequestException) |
                  retry_if_exception_type(ConnectionError)),
           retry_error_callback=result_if_max_retry_count)
    def planet_names(self, filename="pl_names.json"):
        uri_ipac_base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query="
        uri_ipac_query = {
            "select": "pl_name",
            "from": "ps",
            "where": "tran_flag = 1 and default_flag = 1",
            "order by": "pl_pubdate desc",
            "format": "csv"
        }
        default = self._tap_query(uri_ipac_base, uri_ipac_query)

        new_index = [re.sub(r'[^a-zA-Z0-9]', '', planet.lower()) for planet in default.pl_name.values]

        planets = dict(zip(new_index, default.pl_name.values))
        with open(filename, "w") as f:
            f.write(json.dumps(planets, indent=4))

    @retry(stop=stop_after_attempt(3),
           wait=wait_exponential(multiplier=1, min=17, max=1024),
           retry=(retry_if_exception_type(requests.exceptions.RequestException) |
                  retry_if_exception_type(ConnectionError)))
    def _new_scrape(self, filename="eaConf.json"):

        # scrape_new()
        uri_ipac_base = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query="
        uri_ipac_query = {
            "select": "pl_name,hostname,tran_flag,pl_massj,pl_radj,pl_radjerr1,pl_radjerr2,"
                      "pl_ratdor,pl_ratdorerr1,pl_ratdorerr2,pl_orbincl,pl_orbinclerr1,pl_orbinclerr2,"
                      "pl_orbper,pl_orbpererr1,pl_orbpererr2,"
                      "pl_orbeccen,pl_orbeccenerr1,pl_orbeccenerr2,pl_orbeccenlim,"
                      "pl_orblper,pl_orblpererr1,pl_orblpererr2,pl_orblperlim,pl_refname,"
                      "pl_tranmid,pl_tranmiderr1,pl_tranmiderr2,pl_tsystemref,"
                      "pl_trandep,pl_trandeperr1,pl_trandeperr2,"
                      "pl_ratror,pl_ratrorerr1,pl_ratrorerr2,"
                      "st_teff,st_tefferr1,st_tefferr2,st_met,st_meterr1,st_meterr2,"
                      "sy_pmra,sy_pmdec,sy_dist,"
                      "st_logg,st_loggerr1,st_loggerr2,st_mass,st_rad,st_raderr1,st_raderr2,ra,dec,pl_pubdate",
            "from": "ps",
            "where": "tran_flag = 1 and default_flag = 1",
            "order by": "pl_pubdate desc",
            "format": "csv"
        }

        if not os.path.exists('pl_names.json') or time.time() - os.path.getmtime('pl_names.json') > 2592000:
            self.planet_names(filename="pl_names.json")
        if os.path.exists('pl_names.json'):
            with open("pl_names.json", "r") as f:
                planets = json.load(f)
                for candidate_name in planet_name_lookup_candidates(self.planet):
                    planet_key = re.sub(r'[^a-zA-Z0-9]', '', candidate_name.lower())
                    planet_exists = planets.get(planet_key, False)
                    if planet_exists:
                        self.planet = planet_exists
                        break

        print(f"\nLooking up {self.planet} on the NASA Exoplanet Archive. Please wait....")

        if self.planet:
            uri_ipac_query["where"] += f" and pl_name = '{self.planet}'"

        default = self._tap_query(uri_ipac_base, uri_ipac_query)

        # fill in missing columns
        uri_ipac_query['where'] = 'tran_flag=1'

        if self.planet:
            uri_ipac_query["where"] += f" and pl_name = '{self.planet}'"

        extra = self._tap_query(uri_ipac_base, uri_ipac_query)

        if len(default) == 0:
            candidate_reason = self._candidate_name_reason(self.planet)
            if candidate_reason:
                print(f"Cannot find target ({self.planet}) in NASA Exoplanet Archive."
                      f"\nAssuming {self.planet} is a planet candidate because {candidate_reason}.")
                return self.planet, True

            if self.non_interactive:
                raise RuntimeError(
                    f"Non-interactive run cancelled: target ({self.planet}) was not found in the NASA "
                    "Exoplanet Archive, so archive coordinates are unavailable. Check the Planet Name "
                    "in the initialization file or provide valid target RA and Dec coordinates."
                )

            self.planet = input(f"Cannot find target ({self.planet}) in NASA Exoplanet Archive."
                                f"\nPlease go to https://exoplanetarchive.ipac.caltech.edu to check naming and"
                                "\nre-enter the planet's name or type 'candidate' if this is a planet candidate: ")
            if self.planet.strip().lower() == 'candidate':
                self.planet = user_input("\nPlease enter candidate planet's name: ", type_=str)
                return self.planet, True
            else:
                return self._new_scrape(filename="eaConf.json")
        else:
            # replaces NEA default with most recent publication
            default.iloc[0] = extra.iloc[0]

            # Preserve orbital constraints before the legacy scalar-value merge.
            # An upper-limit value may remain the historical fixed model value,
            # but it must not become a measurement in uncertainty reporting.
            default['orbital_constraints'] = pandas.Series(
                [archive_orbital_records(extra.loc[extra.pl_name == name].to_dict('records'))
                 for name in default.pl_name], index=default.index, dtype=object,
            )

            # for each planet
            for i in default.pl_name:

                # extract rows for each planet
                ddata = default.loc[default.pl_name == i]
                edata = extra.loc[extra.pl_name == i]

                paired_columns = set()
                for column in ('pl_orbper', 'pl_tranmid', 'pl_ratror', 'pl_trandep', 'pl_ratdor',
                               'pl_orbincl', 'pl_radj', 'st_rad', 'st_teff', 'st_met', 'st_logg'):
                    if column not in edata:
                        continue
                    errors = [column + suffix for suffix in ('err1', 'err2') if column + suffix in edata]
                    paired_columns.update(errors)
                    records = edata.loc[edata[column].notna()]
                    if not records.empty:
                        fields = [column, *errors]
                        paired_columns.update(fields)
                        for field in fields:
                            default.loc[default.pl_name == i, field] = records[field].iloc[0]

                # for each nan column in default
                nans = ddata.isna()
                for k in ddata.keys():
                    if k in paired_columns or k in {'orbital_constraints', 'pl_refname', 'pl_orbeccenerr1', 'pl_orbeccenerr2',
                             'pl_orbeccenlim', 'pl_orblpererr1', 'pl_orblpererr2', 'pl_orblperlim'}:
                        continue
                    if nans[k].iloc[0]:  # if col value is nan
                        if not edata[k].isna().all():  # if replacement data exists
                            # replace with first index
                            default.loc[default.pl_name == i, k] = edata[k][edata[k].notna()].values[0]
                            # TODO could use mean for some variables (not mid-transit)
                            # log_info(i,k,edata[k][edata[k].notna()].values[0])
                        else:
                            if k in _ARCHIVE_TEXT_COLUMNS:
                                # Unknown metadata stays missing, not numeric zero.
                                continue
                            # permanent nans - require manual entry
                            if k == 'pl_orblper':  # omega
                                default.loc[default.pl_name == i, k] = 0
                            elif k == 'pl_ratdor':  # a/R*
                                # Kepler's 3rd law
                                semi = SA(ddata.st_mass.values[0], ddata.pl_orbper.values[0])
                                default.loc[default.pl_name == i, k] = semi * AU / (
                                        ddata.st_rad.values[0] * R_SUN)
                            elif k == 'pl_orbincl':  # inclination
                                default.loc[default.pl_name == i, k] = 90
                            elif k == "pl_orbeccen":  # eccentricity
                                default.loc[default.pl_name == i, k] = 0
                            elif k == "st_met":  # [Fe/H]
                                default.loc[default.pl_name == i, k] = 0
                            else:
                                default.loc[default.pl_name == i, k] = 0

            NASAExoplanetArchive.dataframe_to_jsonfile(default, filename)
            return self.planet, False

    def lookup_ephemeris_time_standard(self, planet, epoch, period=None):
        """Verify a legacy epoch against its publication, not today's default row."""
        safe_name = str(planet or '').replace("'", "''")
        query = {'select': 'pl_tranmid,pl_orbper,pl_tsystemref,pl_refname',
                 'from': 'ps', 'where': f"pl_name = '{safe_name}'", 'format': 'csv'}
        text = self._tap_query('https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=', query, dataframe=False)
        table = pandas.read_csv(StringIO(text), float_precision='round_trip')
        matches = table[table['pl_tranmid'] == float(epoch)]
        if period is not None and 'pl_orbper' in matches:
            paired = matches[matches['pl_orbper'] == float(period)]
            if not paired.empty:
                matches = paired
        normalized = matches['pl_tsystemref'].map(time_standard)
        standards = normalized[normalized != ''].unique()
        if len(standards) != 1:
            return None
        row = matches[normalized == standards[0]].iloc[0]
        return {'midT': float(row['pl_tranmid']), 'midTStandard': _metadata_text(row['pl_tsystemref']),
                'midTSource': _metadata_text(row['pl_refname'])}

    def _get_params(self, data):
        self.orbital_constraints = data.get('orbital_constraints') or archive_orbital_records([data])
        # Initialize variables with default values
        rprs = np.nan
        rprserr = np.nan
        rp = np.nan
        rperr = np.nan
        rs = np.nan
        rserr = np.nan
        ratio_sides = None

        # compute Rp/Rs
        if 'pl_trandep' in data and data['pl_trandep'] is not None:
            rprs = np.sqrt(data['pl_trandep'] / 100.)
            sides = positive_uncertainty_pair(data.get('pl_trandeperr2'), data.get('pl_trandeperr1'))
            if sides is not None and rprs > 0:
                lower, upper = sides
                ratio_sides = (rprs - np.sqrt(max(0., (data['pl_trandep'] - lower) / 100.)),
                               np.sqrt((data['pl_trandep'] + upper) / 100.) - rprs)
                rprserr = np.sqrt(np.prod(sides)) / (200. * rprs)

        elif 'pl_ratror' in data and data['pl_ratror'] is not None:
            rprs = data['pl_ratror']
            if data.get('pl_ratrorerr1') is not None and data.get('pl_ratrorerr2') is not None:
                rprserr = np.sqrt(np.abs(data['pl_ratrorerr1'] * data['pl_ratrorerr2']))
            ratio_sides = positive_uncertainty_pair(data.get('pl_ratrorerr2'), data.get('pl_ratrorerr1'))

        # check if rprs is still 0 or nan
        if np.isnan(rprs) or rprs <= 0.:

            # compute with stellar and planetary radius
            if 'pl_radj' in data and data['pl_radj'] is not None and 'st_rad' in data and data['st_rad'] is not None:
                rp = data['pl_radj'] * R_JUP.value
                rperr = np.sqrt(np.abs(data['pl_radjerr1'] * data['pl_radjerr2'])) * R_JUP.value
                rs = data['st_rad'] * R_SUN.value if 'st_rad' in data and data['st_rad'] is not None else np.nan
                rserr = np.sqrt(np.abs(data['st_raderr1'] * data['st_raderr2'])) * R_SUN.value if 'st_raderr1' in data and data['st_raderr1'] is not None else np.nan
                if not np.isnan(rs) and not np.isnan(rp):
                    rprserr = np.sqrt((rperr / rs) ** 2 + (-rp * rserr / rs ** 2) ** 2)
                    rprs = rp / rs
                    planet_sides = positive_uncertainty_pair(data.get('pl_radjerr2'), data.get('pl_radjerr1'))
                    star_sides = positive_uncertainty_pair(data.get('st_raderr2'), data.get('st_raderr1'))
                    if planet_sides is not None and star_sides is not None:
                        ratio_sides = tuple(np.hypot(dr * R_JUP.value / rs, rp * ds * R_SUN.value / rs**2)
                                            for dr, ds in zip(planet_sides, reversed(star_sides)))

        # compute a/Rs
        if 'pl_ratdor' not in data or data['pl_ratdor'] is None or data['pl_ratdor'] < 1.:
            if 'pl_orbper' in data and data['pl_orbper'] is not None and 'st_rad' in data and data['st_rad'] is not None:
                data['pl_ratdor'] = (data['pl_orbper'] / 365.) ** (2. / 3.) / (data['st_rad'] * R_SUN.to('au')).value
            else:
                print("WARNING: a/Rs could not be calculated due to missing or invalid orbital period or stellar radius.")

        self.pl_dict = {
            'ra': float(data['ra']) if 'ra' in data and data['ra'] is not None else np.nan,
            'dec': float(data['dec']) if 'dec' in data and data['dec'] is not None else np.nan,
            'pName': str(data['pl_name']),
            'sName': str(data['hostname']),
            'pPer': float(data['pl_orbper']) if 'pl_orbper' in data and data['pl_orbper'] is not None else np.nan,
            'pPerUnc': float(np.sqrt(np.abs(data['pl_orbpererr1'] * data['pl_orbpererr2']))) if 'pl_orbpererr1' in data and 'pl_orbpererr2' in data and data['pl_orbpererr1'] is not None and data['pl_orbpererr2'] is not None else np.nan,
            'midT': float(data['pl_tranmid']) if 'pl_tranmid' in data and data['pl_tranmid'] is not None else np.nan,
            'midTUnc': float(np.sqrt(np.abs(data['pl_tranmiderr1'] * data['pl_tranmiderr2']))) if 'pl_tranmiderr1' in data and 'pl_tranmiderr2' in data and data['pl_tranmiderr1'] is not None and data['pl_tranmiderr2'] is not None else np.nan,
            'rprs': float(rprs) if not np.isnan(rprs) else np.nan,
            'rprsUnc': float(rprserr) if not np.isnan(rprserr) else np.nan,
            'aRs': float(data['pl_ratdor']) if 'pl_ratdor' in data and data['pl_ratdor'] is not None else np.nan,
            'aRsUnc': float(np.sqrt(np.abs(data['pl_ratdorerr1'] * data['pl_ratdorerr2']))) if data.get('pl_ratdorerr1') is not None and data.get('pl_ratdorerr2') is not None else 0.1,
            'inc': float(data['pl_orbincl']) if 'pl_orbincl' in data and data['pl_orbincl'] is not None else np.nan,
            'incUnc': float(np.sqrt(np.abs(data['pl_orbinclerr1'] * data['pl_orbinclerr2']))) if 'pl_orbinclerr1' in data and 'pl_orbinclerr2' in data and data['pl_orbinclerr1'] is not None and data['pl_orbinclerr2'] is not None else 0.1,
            'incUncPos': float(data['pl_orbinclerr1']) if data.get('pl_orbinclerr1') is not None else None,
            'incUncNeg': float(data['pl_orbinclerr2']) if data.get('pl_orbinclerr2') is not None else None,
            'omega': float(data.get('pl_orblper') or 0),
            'ecc': float(nominal_eccentricity(data.get('pl_orbeccen') or 0, self.orbital_constraints)),
            'teff': float(data['st_teff']) if 'st_teff' in data and data['st_teff'] is not None else np.nan,
            'teffUncPos': float(data['st_tefferr1']) if 'st_tefferr1' in data and data['st_tefferr1'] is not None else np.nan,
            'teffUncNeg': float(data['st_tefferr2']) if 'st_tefferr2' in data and data['st_tefferr2'] is not None else np.nan,
            'met': float(data['st_met']) if 'st_met' in data and data['st_met'] is not None else np.nan,
            'metUncPos': float(max(0.01, data['st_meterr1'])) if 'st_meterr1' in data and data['st_meterr1'] is not None else 0.01,
            'metUncNeg': float(min(-0.01, data['st_meterr2'])) if 'st_meterr2' in data and data['st_meterr2'] is not None else -0.01,
            'logg': float(data['st_logg']) if 'st_logg' in data and data['st_logg'] is not None else np.nan,
            'loggUncPos': float(data['st_loggerr1']) if 'st_loggerr1' in data and data['st_loggerr1'] is not None else np.nan,
            'loggUncNeg': float(data['st_loggerr2']) if 'st_loggerr2' in data and data['st_loggerr2'] is not None else np.nan,
            'dist': float(data['sy_dist']) if 'sy_dist' in data and data['sy_dist'] is not None else np.nan,
            'pm_dec': float(data['sy_pmdec']) if 'sy_pmdec' in data and data['sy_pmdec'] is not None else np.nan,
            'pm_ra': float(data['sy_pmra']) if 'sy_pmra' in data and data['sy_pmra'] is not None else np.nan,
            'midTStandard': _metadata_text(data.get('pl_tsystemref'), data.get('pl_tranmid_systemref')),
            'midTSource': _metadata_text(data.get('pl_refname'), data.get('pl_tranmid_reflink')),
        }

        if self.pl_dict['aRsUnc'] == 0:
            self.pl_dict['aRsUnc'] = 0.1

        if self.pl_dict['incUnc'] == 0:
            self.pl_dict['incUnc'] = 0.1

        for column, key in (('pl_orbper', 'pPerUnc'), ('pl_tranmid', 'midTUnc'), ('pl_ratdor', 'aRsUnc')):
            for suffix, column_suffix in (('Neg', 'err2'), ('Pos', 'err1')):
                value = data.get(column + column_suffix)
                if value is not None and np.isfinite(value):
                    self.pl_dict[key + suffix] = float(value)
        if ratio_sides is not None:
            self.pl_dict.update(rprsUncNeg=-float(ratio_sides[0]), rprsUncPos=float(ratio_sides[1]))


# temp, need to remove user_input from NEA
def user_input(prompt, type_, values=None):
    while True:
        try:
            result = type_(input(prompt))
            # log.debug(f"{prompt}{result}")
        except ValueError:
            print("Sorry, not a valid datatype.")
            continue
        if type_ == str and values is not None:
            result = result.lower().strip()
            if result not in values:
                print("Sorry, your response was not valid.")
            else:
                return result
        elif type_ == int and values is not None:
            if result not in values:
                print("Sorry, your response was not valid.")
            else:
                return result
        else:
            return result
