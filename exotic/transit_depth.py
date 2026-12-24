import math

import numpy as np

try:
    from .timing import EPHEMERIS_EPOCH_KEYS
    from .posterior import fit_posterior_sample_values, summarize_posterior
    from .utils import parameter_uncertainty_sides, positive_uncertainty_pair
except ImportError:
    from timing import EPHEMERIS_EPOCH_KEYS
    from posterior import fit_posterior_sample_values, summarize_posterior
    from utils import parameter_uncertainty_sides, positive_uncertainty_pair


AREA_DEPTH_LABEL = "Radius-ratio area depth (Rp/R*)^2"
OBSERVABLE_DEPTH_LABEL = "Observable model transit depth"
PRIOR_OBSERVABLE_DEPTH_LABEL = "Prior observable model transit depth"
OBSERVABLE_DEPTH_DELTA_LABEL = "Observable model depth change from prior"

_DEPTH_ERROR_KEYS = ("rprs", "ars", "inc", "ecc", "omega", "u0", "u1", "u2", "u3",
                     "h0", "h1", "h2", "h3")
_REQUIRED_TRANSIT_KEYS = ("rprs", "per", "ars", "inc", "ecc", "omega", "tmid", "u0", "u1", "u2", "u3")


def finite_float(value, default=np.nan):
    try:
        value = float(value)
    except (TypeError, ValueError):
        return default
    return value if np.isfinite(value) else default


def radius_ratio_area_depth_percent(rprs, rprs_error=None):
    rprs = finite_float(rprs)
    if not np.isfinite(rprs) or rprs < 0:
        return np.nan, np.nan

    depth = 100.0 * rprs ** 2
    rprs_error = finite_float(rprs_error)
    if np.isfinite(rprs_error) and rprs_error >= 0:
        return float(depth), float(200.0 * abs(rprs) * rprs_error)
    return float(depth), np.nan


def planet_dict_transit_parameters(planet_dict, limb_darkening=None, fallback=None):
    values = dict(fallback or {})
    planet_dict = planet_dict or {}

    aliases = {
        "rprs": (
            "rprs",
            "pl_ratror",
            "Rp/Rs",
            "Rp/R*",
            "Ratio of Planet to Stellar Radius (Rp/Rs)",
            "Ratio of Planet to Stellar Radius (Rp/R*)",
        ),
        "per": (
            "pPer",
            "pl_orbper",
            "per",
            "period",
            "Orbital Period (days)",
        ),
        "ars": (
            "aRs",
            "pl_ratdor",
            "ars",
            "a/Rs",
            "a/R*",
            "Ratio of Distance to Stellar Radius (a/Rs)",
            "Ratio of Distance to Stellar Radius (a/R*)",
        ),
        "inc": (
            "inc",
            "pl_orbincl",
            "Orbital Inclination (deg)",
        ),
        "ecc": (
            "ecc",
            "pl_orbeccen",
            "Orbital Eccentricity",
            "Orbital Eccentricity (0 if null)",
        ),
        "omega": (
            "omega",
            "pl_orblper",
            "Argument of Periastron (deg)",
        ),
        "tmid": (
            "midT",
            "pl_tranmid",
            "tmid",
            *EPHEMERIS_EPOCH_KEYS,
        ),
    }
    for target, names in aliases.items():
        for name in names:
            if name not in planet_dict:
                continue
            value = finite_float(planet_dict.get(name))
            if np.isfinite(value):
                values[target] = value
                break

    if limb_darkening is not None:
        for index, item in enumerate(limb_darkening):
            if index > 3:
                break
            if isinstance(item, (list, tuple, np.ndarray)):
                value = item[0] if len(item) else np.nan
            else:
                value = item
            value = finite_float(value)
            if np.isfinite(value):
                values[f"u{index}"] = value

    for key in ("u0", "u1", "u2", "u3"):
        values.setdefault(key, 0.0)
    values.setdefault("ecc", 0.0)
    values.setdefault("omega", 0.0)
    values.setdefault("tmid", 0.0)
    return values


def planet_dict_transit_errors(planet_dict, limb_darkening=None, fallback=None):
    errors = dict(fallback or {})
    planet_dict = planet_dict or {}

    aliases = {
        "rprs": (
            "rprsUnc",
            "pl_ratrorerr1",
            "Rp/Rs Uncertainty",
            "Rp/R* Uncertainty",
            "Ratio of Planet to Stellar Radius (Rp/Rs) Uncertainty",
            "Ratio of Planet to Stellar Radius (Rp/R*) Uncertainty",
        ),
        "per": (
            "pPerUnc",
            "pl_orbpererr1",
            "Orbital Period Uncertainty",
        ),
        "ars": (
            "aRsUnc",
            "pl_ratdorerr1",
            "a/Rs Uncertainty",
            "a/R* Uncertainty",
            "Ratio of Distance to Stellar Radius (a/Rs) Uncertainty",
            "Ratio of Distance to Stellar Radius (a/R*) Uncertainty",
        ),
        "inc": (
            "incUnc",
            "pl_orbinclerr1",
            "Orbital Inclination Uncertainty",
            "Orbital Inclination (deg) Uncertainty",
        ),
        "tmid": (
            "midTUnc",
            "pl_tranmiderr1",
            "Mid-Transit Time Uncertainty",
        ),
    }
    for target, names in aliases.items():
        for name in names:
            if name not in planet_dict:
                continue
            value = abs(finite_float(planet_dict.get(name)))
            if np.isfinite(value):
                errors[target] = value
                break

    for target, key, column in (('rprs', 'rprsUnc', 'pl_ratror'), ('ars', 'aRsUnc', 'pl_ratdor'),
                                ('inc', 'incUnc', 'pl_orbincl'), ('per', 'pPerUnc', 'pl_orbper'),
                                ('tmid', 'midTUnc', 'pl_tranmid')):
        sides = parameter_uncertainty_sides(planet_dict, key) or positive_uncertainty_pair(
            planet_dict.get(column + 'err2'), planet_dict.get(column + 'err1'),
        )
        if sides is not None:
            errors[f'{target}_error_sides'] = sides

    if limb_darkening is not None:
        for index, item in enumerate(limb_darkening):
            if index > 3:
                break
            if not isinstance(item, (list, tuple, np.ndarray)) or len(item) < 2:
                continue
            value = abs(finite_float(item[1]))
            if np.isfinite(value):
                errors[f"u{index}"] = value
    return errors


def complete_transit_parameters(parameters):
    # Keep fitted limb darkening and model options alongside normalized aliases.
    values = planet_dict_transit_parameters(parameters, fallback=parameters)
    if "per" not in values and "period" in values:
        values["per"] = values["period"]
    return values


def complete_transit_errors(errors):
    return planet_dict_transit_errors(errors, fallback=errors)


def transit_duration_days(parameters):
    values = complete_transit_parameters(parameters)
    period = finite_float(values.get("per"))
    rprs = finite_float(values.get("rprs"))
    ars = finite_float(values.get("ars"))
    inc = finite_float(values.get("inc"))
    ecc = finite_float(values.get("ecc"), 0.0)
    omega = math.radians(finite_float(values.get("omega"), 0.0))

    if (
        not np.isfinite(period) or period <= 0
        or not np.isfinite(rprs) or rprs < 0
        or not np.isfinite(ars) or ars <= 0
        or not np.isfinite(inc)
        or not np.isfinite(ecc) or ecc < 0 or ecc >= 1
    ):
        return np.nan

    sin_inc = math.sin(math.radians(inc))
    if not np.isfinite(sin_inc) or sin_inc <= 0:
        return np.nan

    denominator = 1.0 + ecc * math.sin(omega)
    if not np.isfinite(denominator) or math.isclose(denominator, 0.0):
        return np.nan

    impact_scale = ars * (1.0 - ecc ** 2) / denominator
    impact_parameter = impact_scale * math.cos(math.radians(inc))
    chord_sq = (1.0 + rprs) ** 2 - impact_parameter ** 2
    if not np.isfinite(chord_sq) or chord_sq <= 0 or impact_scale <= 0:
        return np.nan

    argument = math.sqrt(chord_sq) / (ars * sin_inc)
    argument = float(np.clip(argument, -1.0, 1.0))
    eccentric_speed_factor = math.sqrt(1.0 - ecc ** 2) / denominator
    duration = (period / math.pi) * math.asin(argument) * eccentric_speed_factor
    return float(duration) if np.isfinite(duration) and duration > 0 else np.nan


def impact_parameter(parameters):
    values = complete_transit_parameters(parameters)
    ars = finite_float(values.get("ars"))
    inc = finite_float(values.get("inc"))
    ecc = finite_float(values.get("ecc"), 0.0)
    omega = math.radians(finite_float(values.get("omega"), 0.0))
    if not np.isfinite(ars) or not np.isfinite(inc) or not np.isfinite(ecc):
        return np.nan
    denominator = 1.0 + ecc * math.sin(omega)
    if not np.isfinite(denominator) or math.isclose(denominator, 0.0):
        return np.nan
    return float(ars * (1.0 - ecc ** 2) * math.cos(math.radians(inc)) / denominator)


def transit_geometry_messages(fit):
    """Say in plain words what a fit does and does not show about the transit's shape.

    Returns (note, warning), each a string or None. Neither changes the fit, KTMF or the
    transit detection QC, which asks whether there is a transit, not what shape it has.
    """
    information = getattr(fit, 'pre_ultranest_geometry_information', None) or {}
    summaries = getattr(fit, 'posterior_summaries', None) or {}
    prior = getattr(fit, 'inclination_prior', None) or {}
    weak = bool(information.get('available')) and information.get('meets_target') is False
    sentences = []
    if weak:
        target = finite_float(information.get('target_fractional_uncertainty'), 0.10)
        precision = finite_float(information.get('ingress_fractional_uncertainty'))
        detail = ""
        if precision > target:
            size = "over 100%" if precision > 1.0 else f"about {precision:.0%}" if precision >= 0.2 else f"about {precision:.1%}"
            detail = f" (uncertainty {size} of their length; {target:.0%} or less is needed)"
        sentences.append("This light curve does not time ingress and egress well enough to measure the transit's "
                         f"shape{detail}.")
    if prior:
        sentences.append("The fit used the inclination and uncertainty from the input parameters.")
        inclination = summaries.get('inc') or {}
        fitted = 0.5 * (finite_float(inclination.get('error_minus')) + finite_float(inclination.get('error_plus')))
        supplied = finite_float(prior.get('sigma'), 0.5 * (
            finite_float(prior.get('sigma_lower')) + finite_float(prior.get('sigma_upper'))))
        # Compare widths instead of assuming: a wide input uncertainty can still be narrowed by the data.
        if fitted >= 0.5 * supplied:
            sentences.append("The light curve hardly narrowed that range, so the inclination interval mostly repeats "
                             "the input and is not a new measurement.")
    elif weak:
        sentences.append("The inclination and impact parameter are only loosely constrained.")
    note = None
    if sentences:
        note = " ".join(sentences + ["The transit detection QC does not test the shape."])

    warning = None
    b_limit = finite_float((summaries.get('b') or {}).get('upper_limit_95'))
    rprs = finite_float((summaries.get('rprs') or {}).get('median'))
    if b_limit + rprs > 1.0:
        warning = (f"This fit allows a grazing transit, where the planet never fully crosses onto the star: the impact "
                   f"parameter could be as high as {b_limit:.2f} (95% limit) with a median Rp/R* of {rprs:.3f}. A larger "
                   "planet nearer the star's edge can then look like a smaller one further in, so Rp/R* may be well "
                   "off, even if the transit detection QC is PASS.")
    return note, warning


def geometric_observable_depth_fraction(parameters):
    values = complete_transit_parameters(parameters)
    rprs = finite_float(values.get("rprs"))
    b = abs(impact_parameter(values))
    if not np.isfinite(rprs) or rprs < 0 or not np.isfinite(b):
        return np.nan
    if b >= 1.0 + rprs:
        return 0.0
    if b <= abs(1.0 - rprs):
        return float(min(rprs ** 2, 1.0))
    if b <= 0:
        return float(min(rprs ** 2, 1.0))

    star_radius = 1.0
    planet_radius = rprs
    cos_star = np.clip(
        (b ** 2 + star_radius ** 2 - planet_radius ** 2) / (2.0 * b * star_radius),
        -1.0,
        1.0,
    )
    cos_planet = np.clip(
        (b ** 2 + planet_radius ** 2 - star_radius ** 2) / (2.0 * b * planet_radius),
        -1.0,
        1.0,
    )
    overlap = (
        star_radius ** 2 * math.acos(cos_star)
        + planet_radius ** 2 * math.acos(cos_planet)
        - 0.5 * math.sqrt(
            max(
                0.0,
                (-b + star_radius + planet_radius)
                * (b + star_radius - planet_radius)
                * (b - star_radius + planet_radius)
                * (b + star_radius + planet_radius),
            )
        )
    )
    return float(np.clip(overlap / math.pi, 0.0, 1.0))


def transit_depth_evaluation_times(parameters, sample_count=2000):
    values = complete_transit_parameters(parameters)
    tmid = finite_float(values.get("tmid"), 0.0)
    period = finite_float(values.get("per"))
    duration = transit_duration_days(values)
    if np.isfinite(duration) and duration > 0:
        half_window = duration
    elif np.isfinite(period) and period > 0:
        half_window = min(0.2, 0.1 * period)
    else:
        half_window = 0.2
    half_window = max(float(half_window), 1.0e-4)
    return np.linspace(tmid - half_window, tmid + half_window, int(sample_count))


def _load_transit_model():
    try:
        from .api.elca import transit
    except Exception:
        try:
            from api.elca import transit
        except Exception:
            return None
    return transit


def _depth_fraction_from_model_flux(model_flux):
    try:
        flux = np.asarray(model_flux, dtype=float).reshape(-1)
    except (TypeError, ValueError):
        return np.nan
    finite = flux[np.isfinite(flux)]
    if finite.size == 0:
        return np.nan
    return float(max(0.0, 1.0 - np.nanmin(finite)))


def observable_depth_fraction(parameters, model_flux=None, times=None):
    values = complete_transit_parameters(parameters)
    if not all(np.isfinite(finite_float(values.get(key))) for key in _REQUIRED_TRANSIT_KEYS):
        fallback_depth = _depth_fraction_from_model_flux(model_flux)
        return fallback_depth if np.isfinite(fallback_depth) else geometric_observable_depth_fraction(values)

    geometric_depth = geometric_observable_depth_fraction(values)
    if np.isfinite(geometric_depth) and geometric_depth == 0:
        return 0.0

    transit_model = _load_transit_model()
    if transit_model is not None:
        try:
            if times is None:
                times = transit_depth_evaluation_times(values)
            flux = transit_model(np.asarray(times, dtype=float), values)
            depth = _depth_fraction_from_model_flux(flux)
            if np.isfinite(depth):
                return depth
        except Exception:
            pass

    fallback_depth = _depth_fraction_from_model_flux(model_flux)
    if np.isfinite(fallback_depth):
        return fallback_depth
    return geometric_observable_depth_fraction(values)


def _perturbed_value(key, value):
    value = finite_float(value)
    if not np.isfinite(value):
        return np.nan
    if key in ("rprs", "ars", "per"):
        return max(value, np.finfo(float).eps)
    if key == "ecc":
        return float(np.clip(value, 0.0, 0.999999))
    if key == "inc":
        return float(np.clip(value, 0.0, 180.0))
    return value


def observable_depth_uncertainty_fraction(parameters, errors, *, center_depth=None, return_sides=False):
    values = complete_transit_parameters(parameters)
    errors = complete_transit_errors(errors or {})
    contributions = []
    asymmetric = any(f'{key}_error_sides' in errors for key in _DEPTH_ERROR_KEYS)
    if asymmetric and center_depth is None:
        center_depth = observable_depth_fraction(values)
    for key in _DEPTH_ERROR_KEYS:
        center = finite_float(values.get(key))
        error = abs(finite_float(errors.get(key)))
        sides = errors.get(f'{key}_error_sides')
        if sides is None and np.isfinite(error) and error > 0:
            sides = (error, error)
        if not np.isfinite(center) or sides is None:
            continue

        lower_values = dict(values)
        upper_values = dict(values)
        lower_values[key] = _perturbed_value(key, center - sides[0])
        upper_values[key] = _perturbed_value(key, center + sides[1])
        lower_depth = observable_depth_fraction(lower_values)
        upper_depth = observable_depth_fraction(upper_values)
        if np.isfinite(lower_depth) and np.isfinite(upper_depth):
            if asymmetric and np.isfinite(center_depth):
                contributions.append((max(0., center_depth - min(lower_depth, upper_depth)),
                                      max(0., max(lower_depth, upper_depth) - center_depth)))
            else:
                contributions.append((0.5 * abs(upper_depth - lower_depth),) * 2)

    if not contributions:
        return (np.nan, np.nan) if return_sides else np.nan
    lower, upper = map(float, np.linalg.norm(contributions, axis=0))
    return (lower, upper) if return_sides else (lower + upper) / 2.


def observable_depth_percent(parameters, errors=None, model_flux=None, times=None):
    depth_fraction = observable_depth_fraction(parameters, model_flux=model_flux, times=times)
    if not np.isfinite(depth_fraction):
        return np.nan, np.nan
    error_fraction = observable_depth_uncertainty_fraction(parameters, errors or {}, center_depth=depth_fraction)
    return (
        float(100.0 * depth_fraction),
        float(100.0 * error_fraction) if np.isfinite(error_fraction) else np.nan,
    )


def joint_transit_depth_samples(fit):
    """Evaluate flux loss and area depth on the same physical posterior draws."""
    samples, weights, source = fit_posterior_sample_values(fit)
    if not samples:
        return {}, None, source
    parameters = dict(fit.parameters)
    geometry_keys = [key for key in (*_DEPTH_ERROR_KEYS, 'per') if key in samples]
    count = len(next(iter(samples.values())))
    flux_depth = np.full(count, np.nan)
    for index in range(count):
        if weights is not None and weights[index] <= 0:
            continue
        draw = dict(parameters, **{key: samples[key][index] for key in geometry_keys})
        # Use a relative epoch and the instantaneous model for maximum flux loss.
        draw['tmid'] = 0.0
        times = (np.zeros(1) if draw['ecc'] == 0
                 else transit_depth_evaluation_times(draw, sample_count=65))
        flux_depth[index] = 100.0 * observable_depth_fraction(draw, times=times)
    area = 100.0 * np.square(samples.get('rprs', np.full(count, parameters['rprs'])))
    return {'observable_depth': flux_depth, 'area_depth': area}, weights, source


def joint_transit_depth_posterior(fit):
    if not getattr(fit, 'inclination_prior', None):
        return {}
    results = getattr(fit, 'results', None)
    cached = getattr(fit, '_joint_transit_depth_posterior', None)
    if cached is not None and cached[0] is results:
        return cached[1]
    samples, weights, source = joint_transit_depth_samples(fit)
    summaries = {}
    for key, values in samples.items():
        summary = summarize_posterior(values, weights)
        if summary is not None:
            summaries[key] = dict(summary, sample_source=source, units='percent')
    fit._joint_transit_depth_posterior = results, summaries
    return summaries


def fit_transit_depth_summary(fit, prior_parameters=None, prior_errors=None):
    parameters = dict(getattr(fit, "parameters", {}) or {})
    errors = dict(getattr(fit, "errors", {}) or {})
    model_flux = getattr(fit, "transit_upsample", None)
    times = getattr(fit, "time_upsample", None)

    area_depth, area_error = radius_ratio_area_depth_percent(
        parameters.get("rprs"),
        errors.get("rprs"),
    )
    joint = joint_transit_depth_posterior(fit)
    if 'observable_depth' in joint:
        observable = joint['observable_depth']
        observable_depth = observable['median']
        observable_error = (observable['error_minus'] + observable['error_plus']) / 2
    else:
        observable_depth, observable_error = observable_depth_percent(
            parameters, errors, model_flux=model_flux, times=times,
        )
    if 'area_depth' in joint and 'rprs' in getattr(fit, 'sampled_keys', ()):
        area = joint['area_depth']
        area_depth = area['median']
        area_error = (area['error_minus'] + area['error_plus']) / 2

    if prior_parameters is None:
        prior_parameters = getattr(fit, "prior", None)
    prior_depth = np.nan
    prior_error = np.nan
    prior_error_sides = None
    if prior_parameters:
        if any(f'{key}_error_sides' in (prior_errors or {}) for key in _DEPTH_ERROR_KEYS):
            fraction = observable_depth_fraction(prior_parameters)
            if np.isfinite(fraction):
                prior_depth = 100. * fraction
                prior_error_sides = tuple(100. * width for width in observable_depth_uncertainty_fraction(
                    prior_parameters, prior_errors, center_depth=fraction, return_sides=True,
                ))
                prior_error = sum(prior_error_sides) / 2.
        else:
            prior_depth, prior_error = observable_depth_percent(prior_parameters, prior_errors or {})
        if not np.isfinite(prior_depth):
            prior_values = complete_transit_parameters(prior_parameters)
            prior_errors = complete_transit_errors(prior_errors or {})
            prior_depth, prior_error = radius_ratio_area_depth_percent(
                prior_values.get("rprs"),
                prior_errors.get("rprs"),
            )

    delta = np.nan
    delta_error = np.nan
    if np.isfinite(observable_depth) and np.isfinite(prior_depth):
        delta = float(observable_depth - prior_depth)
        if np.isfinite(observable_error) and np.isfinite(prior_error):
            delta_error = float(np.hypot(observable_error, prior_error))

    return {
        "area_depth": area_depth,
        "area_depth_error": area_error,
        "observable_depth": observable_depth,
        "observable_depth_error": observable_error,
        "prior_observable_depth": prior_depth,
        "prior_observable_depth_error": prior_error,
        **({"prior_observable_depth_error_minus": prior_error_sides[0],
            "prior_observable_depth_error_plus": prior_error_sides[1]} if prior_error_sides is not None else {}),
        "observable_depth_prior_delta": delta,
        "observable_depth_prior_delta_error": delta_error,
    }
