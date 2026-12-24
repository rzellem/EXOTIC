"""Replay the newest saved EXOTIC transit export in each ExoGauntlet folder."""

from __future__ import annotations

import argparse
from concurrent.futures import ProcessPoolExecutor
import csv
from dataclasses import dataclass
from datetime import datetime
import json
import os
from pathlib import Path
import re
import sys
from time import perf_counter

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from exotic.api.elca import lc_fitter
from exotic.api.hybrid_comparison import json_value
from exotic.exotic import (
    apply_partial_transit_geometry_prior_assumption, apply_pre_ultranest_geometry_information,
    build_expected_transit_coverage_assessment, build_initial_transit_bounds,
    build_single_transit_duration_prior, prepare_ultranest_bounds_with_lm_boundary_scout,
    gaussian_inclination_prior, inclination_prior_label,
)
from exotic.posterior import fit_posterior_sample_values, summarize_posterior
from exotic.transit_depth import joint_transit_depth_samples
from exotic.utils import format_value_and_uncertainty, positive_uncertainty_pair, TRANSIT_ERROR_FIELDS


RUN_STAMP = re.compile(r'\d{8}_\d{6}')
FILENAME = re.compile(r'^AAVSO_.+\.txt$', re.IGNORECASE)
DATE = re.compile(r'\d{4}-\d{2}-\d{2}')
EXCLUDED = {'diagnostics', 'working_artifacts', 'temp', 'variables', 'fortuitous_variables'}
METRICS = {'tmid_sec': 'Tmid relative to old median (s)',
           'flux_depth_ppm': 'Model flux depth (ppm)',
           'area_depth_ppm': r'Area depth $(R_p/R_\star)^2$ (ppm)'}


@dataclass
class Observation:
    folder: str
    export: Path
    target: str
    date: str
    origin: float
    arrays: tuple
    prior: dict
    planet: dict
    exposure: float | None
    fixed_baseline: bool
    baseline_note: str
    inclination_source: str


def find_latest_export(folder):
    """Rank reduction-directory timestamps and use mtime for undated exports."""
    candidates = []
    for location, directories, names in os.walk(folder):
        directories[:] = [name for name in directories if name.casefold() not in EXCLUDED
                          and not re.fullmatch(r'comp\d+', name, flags=re.IGNORECASE)]
        relative = Path(location).relative_to(folder)
        run = next((part for part in reversed(relative.parts) if RUN_STAMP.fullmatch(part)), None)
        in_aavso = any(part.casefold() == 'aavso_files' for part in relative.parts)
        for name in names:
            if not FILENAME.fullmatch(name):
                continue
            path = Path(location) / name
            mtime = path.stat().st_mtime
            stamp = run or datetime.fromtimestamp(mtime).strftime('%Y%m%d_%H%M%S')
            candidates.append((stamp, in_aavso, mtime, str(relative / name), path))
    return max(candidates)[-1] if candidates else None


def numeric(value):
    try:
        val = float(value)
        return val if np.isfinite(val) else None
    except (TypeError, ValueError):
        return None


def header_json(headers, key):
    value = json.loads(headers.get(key) or '{}')
    return value if isinstance(value, dict) else {}


def parameter_entries(headers, key):
    entries = {}
    for item in headers.get(key, '').split(','):
        name, sep, raw = item.partition('=')
        if sep:
            value, _, error = raw.replace('±', '+/-').partition('+/-')
            entries[name.strip()] = (numeric(value), numeric(error))
    for name, record in header_json(headers, key + '-XC').items():
        if isinstance(record, dict) and numeric(record.get('value')) is not None:
            entries[name] = (numeric(record['value']), numeric(record.get('uncertainty')))
    return entries


def target_key(target):
    return re.sub(r'[^a-z0-9]', '', target.casefold())


def read_inits(export, folder, target):
    for parent in export.parents:
        candidates = sorted(parent.glob('*inits*.json'), key=lambda path: (path.name != 'inits.json', path.name))
        for path in candidates:
            try:
                init = json.loads(path.read_text(encoding='utf-8-sig'))
            except ValueError:
                continue
            planet = init.get('planetary_parameters', {})
            name = planet.get('Planet Name') or planet.get('pName')
            if name and target_key(name) == target_key(target):
                return planet, init.get('optional_info', {})
        if parent == folder:
            break
    return {}, {}


def read_observation(folder, export):
    headers, lines = {}, []
    for raw in export.read_text(encoding='utf-8-sig').splitlines():
        line = raw.strip()
        if line.startswith('#'):
            name, sep, value = line[1:].partition('=')
            if sep:
                headers[name.upper()] = value.strip()
        elif line:
            lines.append(line)

    target = headers.get('EXOPLANET_NAME')
    date = headers.get('OBSDATE') or next(iter(DATE.findall(export.name)), '')
    if re.fullmatch(r'\d{8}', date):
        date = datetime.strptime(date, '%Y%m%d').date().isoformat()
    if not target:
        raise ValueError('Export lacks EXOPLANET_NAME.')
    if headers.get('DATE_TYPE') != 'BJD_TDB':
        raise ValueError(f"Unsupported time standard {headers.get('DATE_TYPE')!r}. Expected BJD_TDB.")

    stored_planet, options = read_inits(export, folder, target)
    saved_priors = parameter_entries(headers, 'PRIORS')
    model = header_json(headers, 'POSTERIOR-XC').get('model_values') or {}
    origin = numeric(model.get('tmid'))
    if origin is None:
        origin = parameter_entries(headers, 'RESULTS').get('Tc', (None, None))[0]
    if origin is None:
        raise ValueError('Export lacks the fitted mid-transit epoch.')

    values, errors = {}, {}
    for name, header in [('per', 'Period'), ('ars', 'a/R*'), ('rprs', 'Rp/R*'),
                         ('inc', 'inc'), ('ecc', 'ecc'), *((f'u{i}', f'u{i}') for i in range(4))]:
        values[name], errors[name] = saved_priors.get(header, (None, None))
    inclination_source = 'AAVSO PRIORS'
    records = header_json(headers, 'PRIORS-XC')
    inc_record = records.get('inc') or {}
    if not isinstance(inc_record, dict):
        inc_record = {}
    inclination = dict(inc=values['inc'], incUnc=errors['inc'],
                       incUncNeg=numeric(inc_record.get('uncertainty_lower')),
                       incUncPos=numeric(inc_record.get('uncertainty_upper')))
    export_prior = gaussian_inclination_prior(inclination)
    if export_prior is None or 'sigma' in export_prior:
        inits_inclination = dict(
            inc=numeric(stored_planet.get('Orbital Inclination (deg)', stored_planet.get('inc'))),
            incUnc=numeric(stored_planet.get('Orbital Inclination (deg) Uncertainty', stored_planet.get('incUnc'))),
            incUncNeg=numeric(stored_planet.get('Orbital Inclination (deg) (-) Uncertainty', stored_planet.get('incUncNeg'))),
            incUncPos=numeric(stored_planet.get('Orbital Inclination (deg) (+) Uncertainty', stored_planet.get('incUncPos'))),
        )
        inits_prior = gaussian_inclination_prior(inits_inclination)
        if inits_prior is not None and (export_prior is None or (
            'sigma_lower' in inits_prior and inclination['inc'] in (
                inits_inclination['inc'], numeric(format_value_and_uncertainty(
                    inits_inclination['inc'], inclination['incUnc'])[0]),
            )
        )):
            inclination = inits_inclination
            inclination_source = 'EXOTIC inits'
    values['inc'], errors['inc'] = inclination['inc'], inclination['incUnc']
    if any(value is None for value in values.values()):
        missing = [key for key, value in values.items() if value is None]
        raise ValueError(f"Export lacks required priors: {', '.join(missing)}.")
    if any(values[key] <= 0 for key in ('per', 'ars', 'rprs')):
        raise ValueError('Period, scaled semimajor axis and radius ratio must be positive.')
    if numeric(model.get('ecc')) is not None:
        values['ecc'] = numeric(model['ecc'])
    omega = numeric(model.get('omega'))
    if omega is None:
        omega = saved_priors.get('omega', (None, None))[0]
    if omega is None:
        omega = numeric(stored_planet.get('Argument of Periastron (deg)', stored_planet.get('omega')))
    if omega is None and values['ecc']:
        timing = header_json(headers, 'TIMING-XC').get('calculated_mjd_obs_vs_date_obs_tmid') or {}
        omega = numeric(timing.get('date_obs', {}).get('parameters', {}).get('omega'))
    if omega is None and values['ecc']:
        raise ValueError('An eccentric transit needs a recorded argument of periastron in its export or inits.')
    values.update(omega=0.0 if omega is None else omega, tmid=0.0, a2=0.0)
    if model.get('_limb_darkening_law') == 'hybrid4':
        hybrid = {f'h{i}': numeric(model.get(f'h{i}')) for i in range(4)}
        if any(value is None for value in hybrid.values()):
            raise ValueError('Saved hybrid4 fit lacks its four limb-darkening coefficients.')
        values.update(hybrid, _limb_darkening_law='hybrid4', _hybrid4_backend='cpp')

    delimiter = {'comma': ',', 'tab': '\t', 'space': ' ', 'pipe': '|'}.get(
        headers.get('DELIM', ',').casefold(), headers.get('DELIM', ','))
    rows = []
    for line in lines:
        fields = line.split(delimiter) if delimiter != ' ' else line.split()
        rows.append([(numeric(fields[i]) if i < len(fields) else None) for i in range(5)])
    if not rows:
        raise ValueError('Export has no photometry rows.')
    data = np.asarray(rows, dtype=float)
    if not np.isfinite(data[:, :3]).all() or np.any(data[:, 2] <= 0):
        raise ValueError('Export has missing timestamps, fluxes or positive flux errors.')
    data = data[np.argsort(data[:, 0], kind='stable')]
    if np.ptp(data[:, 0]) == 0:
        raise ValueError('Export has no time span.')
    baseline = header_json(headers, 'OUT_OF_TRANSIT_BASELINE-XC')
    fixed = bool(baseline.get('applied'))
    airmass_labeled = headers.get('DETREND_PARAMETERS', '').upper().startswith('AIRMASS')
    usable_airmass = airmass_labeled and np.all(np.isfinite(data[:,3]) & (data[:,3] > 0))
    if fixed:
        correction = data[:, 4]
        if not np.all(np.isfinite(correction) & (correction > 0)):
            raise ValueError('Export declares a saved linear baseline but lacks its flux corrections.')
        data[:, 1:3] /= correction[:, None]
        baseline_note = 'Saved out-of-transit baseline applied to both fits'
    elif usable_airmass:
        baseline_note = 'Exported airmass used with EXOTIC baseline policy'
    else:
        baseline_note = 'Airmass unavailable; both fits use a constant baseline'
    if not usable_airmass or fixed:
        data[:,3] = 1.0
    exposure = numeric(headers.get('EXPOSURE_TIME'))
    if exposure is None or exposure <= 0:
        exposure = numeric(options.get('Exposure Time (s)'))
    if exposure is not None and exposure <= 0:
        exposure = None
    data[:, 0] -= origin

    planet = dict(values, pPer=values['per'], aRs=values['ars'], pPerUnc=errors['per'],
                  aRsUnc=errors['ars'], rprsUnc=errors['rprs'], **inclination)
    for label, value_key in (('Period', 'pPer'), ('a/R*', 'aRs'), ('Rp/R*', 'rprs')):
        error_key, inits_label = TRANSIT_ERROR_FIELDS[value_key]
        record = records.get(label) or {}
        sides = (positive_uncertainty_pair(record.get('uncertainty_lower'), record.get('uncertainty_upper'))
                 if isinstance(record, dict) else None)
        if sides is None:
            inits_value = numeric(stored_planet.get(
                {'pPer': 'Orbital Period (days)', 'aRs': inits_label, 'rprs': inits_label}[value_key],
                stored_planet.get(value_key),
            ))
            if inits_value is not None and planet[value_key] in (inits_value, numeric(format_value_and_uncertainty(
                    inits_value, planet.get(error_key))[0])):
                sides = positive_uncertainty_pair(stored_planet.get(f'{inits_label} (-) Uncertainty'),
                                                  stored_planet.get(f'{inits_label} (+) Uncertainty'))
        if sides is not None:
            planet.update({error_key + 'Neg': -sides[0], error_key + 'Pos': sides[1]})
    return Observation(folder.name, export, target, date, origin, tuple(data[:, :4].T),
                       values, planet, exposure, fixed, baseline_note, inclination_source)


def replay_pair(obs, seed):
    started = perf_counter()
    times, flux, errors, airmass = obs.arrays
    duration = build_single_transit_duration_prior(obs.planet)
    window = duration['expected_duration']
    if not np.isfinite(window) or window <= 0:
        raise ValueError('Saved orbital parameters do not specify a physical transit duration.')
    bounds = build_initial_transit_bounds(obs.prior, (-window, window), ars_unc=obs.planet['aRsUnc'],
                                         search_restriction_prior=obs.planet)
    if np.ptp(airmass) > 0:
        bounds['a2'] = [-3.0, 3.0]
    initial = dict(obs.prior)
    if obs.fixed_baseline:
        initial['a0'] = 1.0
    coverage = build_expected_transit_coverage_assessment(times, initial, flux, errors, duration_prior=duration)
    prepared, scout_bounds, fixed, partial = apply_partial_transit_geometry_prior_assumption(
        initial, bounds, coverage, flux_values=flux, flux_errors=errors, airmass=airmass,
        search_restriction_prior=obs.planet, force_fit_inclination=False, keep_geometry_free=True)
    fixed_baseline = obs.fixed_baseline and partial['mode'] != 'tmid_baseline_airmass'
    scout_prior, scout_bounds, scout = prepare_ultranest_bounds_with_lm_boundary_scout(
        *obs.arrays, prepared, scout_bounds, exposure_times_seconds=obs.exposure,
        fixed_parameter_errors=fixed, fixed_flux_baseline=fixed_baseline,
        duration_prior=duration, enabled=True, force_fit_inclination=False, log_ultranest_launch=False)
    geometry = scout['geometry_information']
    changed = partial['applied'] or (geometry.get('available') and geometry.get('meets_target') is False)

    new_prior, new_bounds, new_errors, inclination_prior = apply_pre_ultranest_geometry_information(
        scout_prior, scout_bounds, fixed, geometry, obs.planet,
        force_fit_inclination=False, partial_transit=partial['applied'])

    if partial['applied']:
        # The older partial mode fixed the orbital chord and kept its own existing baseline policy.
        old_prior, old_bounds, old_errors, _ = apply_partial_transit_geometry_prior_assumption(
            initial, scout_bounds, coverage, flux_values=flux, flux_errors=errors, airmass=airmass,
            search_restriction_prior=obs.planet, force_fit_inclination=False)
    else:
        old_prior, old_bounds, old_errors = dict(scout_prior), dict(scout_bounds), dict(fixed)
        if changed:
            old_prior['inc'] = initial['inc']
            old_bounds.pop('inc', None)
    settings = dict(mode='ns', duration_prior=duration, exposure_times_seconds=obs.exposure,
                    fixed_flux_baseline=fixed_baseline, verbose=False)
    np.random.seed(seed)
    before = lc_fitter(*obs.arrays, old_prior, old_bounds, fixed_parameter_errors=old_errors, **settings)
    if changed:
        np.random.seed(seed)
        after = lc_fitter(*obs.arrays, new_prior, new_bounds, fixed_parameter_errors=new_errors,
                          inclination_prior=inclination_prior, **settings)
    else:
        after = before
    status = ('Gaussian inclination' if after.inclination_prior else 'Gaussian inclination not applied') \
        if changed else 'same sampling policy'
    return before, after, geometry, coverage, status, perf_counter() - started


def posterior(fit):
    samples, weights, _ = fit_posterior_sample_values(fit)
    if 'tmid' not in samples:
        raise ValueError('Fit did not return a sampled timing posterior.')
    depths, _, _ = joint_transit_depth_samples(fit)
    if 'observable_depth' not in depths:
        raise ValueError('Fit did not return a model-depth posterior.')
    values = dict(tmid_sec=samples['tmid'] * 86400, flux_depth_ppm=depths['observable_depth'] * 10000,
                  area_depth_ppm=depths['area_depth'] * 10000)
    return values, weights, {key: summarize_posterior(array, weights) for key, array in values.items()}


def plot_result(destination, obs, before, after, fit_posteriors, geometry_status):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.ticker import MaxNLocator

    fig = plt.figure(figsize=(11.4, 6.9), layout='constrained')
    gs = fig.add_gridspec(2, 3, height_ratios=[1.7, 1])
    curve = fig.add_subplot(gs[0,:])
    panels = [fig.add_subplot(gs[1,i]) for i in range(3)]
    center = fit_posteriors[0][2]['tmid_sec']['median']
    times, flux, errors, _ = obs.arrays
    grid = np.linspace(times.min(), times.max(), 1200)
    relative = lambda days: (days * 86400 - center) / 60
    colors = ('#4d5b70', '#a22b4c')
    styles = ('--', '-')
    data_label = 'Saved photometry, baseline corrected' if obs.fixed_baseline else 'Saved photometry'
    curve.errorbar(relative(times), flux, yerr=errors, marker='o', linestyle='none', markersize=2.8,
                   color='#647184', ecolor='#a4afbc', alpha=.68, label=data_label)
    old_label = 'Before · legacy fit'
    new_label = f'After · {geometry_status}'
    for fit, label, color, style in zip((before, after), (old_label, new_label), colors, styles):
        model = fit._transit_model(grid, fit.parameters) * fit._build_systematics_model_at(fit.parameters, grid)
        # Draw the dashed legacy curve on top where the two fits coincide.
        curve.plot(relative(grid), model, color=color, linestyle=style, lw=1.7, label=label,
                   zorder=5 if style == '--' else 4)
    curve.set(xlabel='Minutes relative to the before-fit Tmid median', ylabel='Relative flux')
    curve.legend(loc='best', fontsize=8)
    fig.suptitle(f'{obs.target}  ·  {obs.date}  ·  {len(times)} points', fontsize=15, weight='bold')

    for ax, (key, label) in zip(panels, METRICS.items()):
        zero = center if key == 'tmid_sec' else 0
        stats = [item[2][key] for item in fit_posteriors]
        low = min(row['lower_limit_95'] for row in stats) - zero
        high = max(row['upper_limit_95'] for row in stats) - zero
        span = high - low or max(1.0, abs(low) * 0.01)
        bins = np.linspace(low - 0.14 * span, high + 0.14 * span, 36)
        heights = []
        for (values, weights, _), color, style in zip(fit_posteriors, colors, styles):
            arr = values[key] - zero
            weights = np.ones(len(arr)) if weights is None else weights
            finite = np.isfinite(arr) & (weights > 0)
            if np.ptp(arr[finite]) < 1e-8:
                heights.append(None)
            else:
                heights.append(np.histogram(arr[finite], bins, weights=weights[finite]/weights[finite].sum())[0])
        peak = max((float(h.max()) for h in heights if h is not None), default=1.0)
        for idx, (h, stat, color, style) in enumerate(zip(heights, stats, colors, styles)):
            median = stat['median'] - zero
            outline_order = 5 if style == '--' else 4
            if h is None:
                ax.vlines(median, 0, peak*.88, color=color, linestyle=style, zorder=outline_order)
            else:
                ax.stairs(h, bins, fill=True, color=color, alpha=.14, linewidth=0)
                ax.stairs(h, bins, color=color, linestyle=style, linewidth=1.4, zorder=outline_order)
            line_y = -(0.10 + 0.13*idx)*peak
            ax.hlines(line_y, stat['lower']-zero, stat['upper']-zero, color=color, linestyle=style)
            ax.vlines(median, line_y-.035*peak, line_y+.035*peak, color=color)
        if all(h is None for h in heights):
            ax.text(.04,.92,'Fixed in both fits',transform=ax.transAxes,va='top',fontsize=8)
        ax.set(xlim=(bins[0],bins[-1]), ylim=(-.32*peak,1.15*peak), xlabel=label, yticks=[])
        ax.xaxis.set_major_locator(MaxNLocator(4))
    fig.savefig(destination, dpi=145)
    plt.close(fig)


def run_observation(task):
    obs, seed, output = task
    prior = gaussian_inclination_prior(obs.planet)
    row = dict(folder=obs.folder, export=str(obs.export), target=obs.target, date=obs.date,
               points=len(obs.arrays[0]), tmid_reference_bjd_tdb=obs.origin,
               exposure_s=obs.exposure, baseline=obs.baseline_note,
               inclination_deg=obs.planet['inc'], inclination_sigma_deg=obs.planet['incUnc'],
               inclination_source=obs.inclination_source)
    if prior is None:
        return dict(row, status='no saved inclination uncertainty')
    if 'sigma_lower' in prior:
        row.update(inclination_sigma_lower_deg=prior['sigma_lower'], inclination_sigma_upper_deg=prior['sigma_upper'])
    try:
        before, after, geometry, coverage, policy, elapsed = replay_pair(obs, seed)
        summaries = [posterior(before), posterior(after)]
        row.update(status='completed', geometry_policy=policy, seconds=elapsed,
                   ingress_fractional_uncertainty=geometry.get('ingress_fractional_uncertainty'),
                   coverage=coverage['observed_segment'],
                   inclination_prior_applied=bool(after.inclination_prior),
                   duration_prior_before=bool((before.duration_prior or {}).get('applied')),
                   duration_prior_after=bool((after.duration_prior or {}).get('applied')))
        for metric in METRICS:
            old, new = (item[2][metric] for item in summaries)
            row[f'{metric}_median_change'] = new['median'] - old['median']
            for label, stats in [('before', old), ('after', new)]:
                for key in ('median','lower','upper'):
                    row[f'{metric}_{label}_{key}'] = stats[key]
                    if metric == 'tmid_sec':
                        row[f'tmid_bjd_tdb_{label}_{key}'] = obs.origin + stats[key] / 86400
                row[f'{metric}_{label}_width68'] = stats['upper'] - stats['lower']
        destination = output / obs.folder
        destination.mkdir(exist_ok=True)
        plot_result(destination / 'comparison.png', obs, before, after, summaries, policy)
        row['plot'] = str((destination / 'comparison.png').relative_to(output))
        (destination / 'result.json').write_text(json.dumps(json_value(row), indent=2), encoding='utf-8')
    except Exception as exc:
        row.update(status='failed', error=f'{type(exc).__name__}: {exc}')
    return row


def write_csv(path, rows):
    names = list(dict.fromkeys(key for row in rows for key in row))
    temporary = path.with_suffix('.csv.tmp')
    with temporary.open('w', encoding='utf-8', newline='') as handle:
        writer = csv.DictWriter(handle, fieldnames=names)
        writer.writeheader()
        writer.writerows(json_value(rows))
    temporary.replace(path)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path, help='Filesystem path to the user drive ExoGauntlet folder')
    parser.add_argument('--output', type=Path, help='Directory for the summary and individual comparisons')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--list', action='store_true', help='List the selected export for each folder without fitting')
    mode.add_argument('--check-priors', action='store_true', help='Report saved inclination priors without fitting')
    parser.add_argument('--only', action='append', help='Observation folder name to include; repeat for a pilot')
    parser.add_argument('--workers', type=int, default=1, help='Number of concurrent observation replays')
    args = parser.parse_args()
    if not args.root.is_dir():
        parser.error(f'Folder is unavailable: {args.root}')
    if not (args.list or args.check_priors) and args.output is None:
        parser.error('--output is required when fitting.')
    if args.workers < 1:
        parser.error('--workers must be positive.')
    root = args.root.resolve()
    output = args.output.resolve() if args.output else None
    folders = {path.name: path for path in root.iterdir() if path.is_dir() and not path.name.startswith('.')
               and path.resolve() != output}
    if args.only:
        unknown = sorted(set(args.only) - folders.keys())
        if unknown:
            parser.error(f"Observation folders not found: {', '.join(unknown)}")
    observations, rows = [], []
    for name in sorted(set(args.only or folders), key=str.casefold):
        folder = folders[name]
        try:
            path = find_latest_export(folder)
            if args.list:
                print(f"{name}\t{path.relative_to(root) if path else '(no AAVSO transit export)'}")
            elif path:
                observations.append(read_observation(folder, path))
            else:
                rows.append(dict(folder=name, status='no AAVSO transit export'))
        except (OSError, ValueError, KeyError) as exc:
            rows.append(dict(folder=name, status='failed', error=f'{type(exc).__name__}: {exc}'))
            print(f'{name}: {rows[-1]["error"]}', file=sys.stderr)
    if args.list:
        return int(bool(rows))
    available = sum(gaussian_inclination_prior(obs.planet) is not None for obs in observations)
    print(f'Usable saved inclination priors: {available} of {len(observations)} readable exports.', flush=True)
    if args.check_priors:
        for obs in observations:
            prior = gaussian_inclination_prior(obs.planet)
            detail = inclination_prior_label(prior) if prior else 'unavailable'
            print(f'{obs.folder}\t{obs.target}\t{detail}\t{obs.inclination_source}')
        return int(any(row['status'] == 'failed' for row in rows))
    output.mkdir(parents=True, exist_ok=True)
    tasks = [(obs, 20261202, output) for obs in observations]
    results_path = output / 'summary.csv'
    write_csv(results_path, rows)
    if args.workers == 1:
        results = map(run_observation, tasks)
        for row in results:
            rows.append(row)
            print(f"{row['folder']}: {row['status']} {row.get('error', row.get('plot', ''))}", flush=True)
            write_csv(results_path, rows)
    else:
        with ProcessPoolExecutor(max_workers=args.workers) as pool:
            for row in pool.map(run_observation, tasks):
                rows.append(row)
                print(f"{row['folder']}: {row['status']} {row.get('error', row.get('plot', ''))}", flush=True)
                write_csv(results_path, rows)
    print(f'Completed {sum(row["status"] == "completed" for row in rows)} of {len(rows)} folders. {results_path}')
    return int(any(row['status'] == 'failed' for row in rows))


if __name__ == '__main__':
    raise SystemExit(main())

