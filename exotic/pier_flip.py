"""Pier-side metadata derived from exposure headers."""

import numpy as np


def normalize_pier_side(value):
    """Return the physical side of the pier, including NextAstro's look labels."""
    return {
        'look east': 'West',
        'look west': 'East',
        'east': 'East',
        'west': 'West',
        'piereast': 'East',
        'pierwest': 'West',
    }.get(str(value).strip().casefold())


def find_pier_flips(exposures):
    """Bracket changes between known sides in observation-time order."""
    previous = None
    flips = []
    known = ((time, side) for time, side in exposures if np.isfinite(time) and side is not None)
    for time, side in sorted(known):
        if previous is not None and time == previous[0]:
            continue
        if previous is not None and side != previous[1]:
            flips.append({
                'before_bjd_tdb': float(previous[0]),
                'after_bjd_tdb': float(time),
                'from_pier_side': previous[1],
                'to_pier_side': side,
            })
        previous = time, side
    return flips


def pier_flip_midpoints(flips):
    return tuple((flip['before_bjd_tdb'] + flip['after_bjd_tdb']) / 2 for flip in flips)


def pier_side_group(times, flip_midpoints):
    """Index each exposure by side, reusing the first group after a second flip."""
    return np.searchsorted(flip_midpoints, times, side='right') % 2


def select_photometry_frames(data, take):
    """Slice every per-frame array together, including comparison off-frame flags."""
    return {key: values[take] for key, values in data.items()}


def photometry_scatter(times, target, comparison):
    """Robust point-to-point fractional scatter, insensitive to baseline and transit level."""
    good = np.isfinite(target) & np.isfinite(comparison) & (target > 0) & (comparison > 0)
    if np.count_nonzero(good) < 3:
        return np.inf
    cadence = np.diff(np.asarray(times)[good])
    differences = np.diff(np.log(target[good] / comparison[good]))
    # Adjacent differences across observing gaps do not measure cadence-scale noise.
    positive_cadence = cadence[cadence > 0]
    if positive_cadence.size:
        differences = differences[(cadence > 0) & (cadence <= 3 * np.median(positive_cadence))]
    if differences.size < 2:
        return np.inf
    return float(1.4826 * np.median(np.abs(differences - np.median(differences))) / np.sqrt(2))
