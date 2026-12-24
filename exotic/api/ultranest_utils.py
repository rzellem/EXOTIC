import gc
import logging
import math
import multiprocessing
import os
import sys
import threading
import time
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager
from contextvars import ContextVar
from functools import wraps

import numpy as np
import psutil


_TRUTHY = {"1", "true", "yes", "on"}
_FALSEY = {"0", "false", "no", "off", "n"}
_AUTO_WORKER_VALUES = {"auto", "all", "available", "cpu", "cpus", "core", "cores"}
DEFAULT_PROGRESS_INTERVAL_SECONDS = 10.0
DEFAULT_MIN_NUM_LIVE_POINTS = 200
DEFAULT_RUN_KWARGS = {
    "min_num_live_points": DEFAULT_MIN_NUM_LIVE_POINTS,
    "min_ess": 200,
    "dlogz": 1.0,
    "dKL": 1.0,
    "frac_remain": 0.05,
    "max_num_improvement_loops": 1,
}
MIN_LIVE_POINTS_ENV_KEYS = (
    "EXOTIC_ULTRANEST_MIN_NUM_LIVE_POINTS",
    "EXOTIC_ULTRANEST_MIN_LIVE_POINTS",
)
ULTRANEST_MAX_NCALLS_ENV = "EXOTIC_ULTRANEST_MAX_NCALLS"
# Computational heuristics, not scientific acceptance thresholds. Calibrate
# once, then project the remaining work from the sampler's measured results.
AUTO_PILOT_CALLS_PER_LIVE_POINT_AND_DIMENSION = 32
AUTO_PROJECTION_HEADROOM = 2.0
MPI_SIZE_ENV_KEYS = (
    "OMPI_COMM_WORLD_SIZE",
    "PMI_SIZE",
    "PMIX_SIZE",
    "MV2_COMM_WORLD_SIZE",
)
MPI_RANK_ENV_KEYS = (
    "OMPI_COMM_WORLD_RANK",
    "PMI_RANK",
    "PMIX_RANK",
    "MV2_COMM_WORLD_RANK",
)
ULTRANEST_WORKER_ENV_KEYS = (
    "EXOTIC_ULTRANEST_WORKERS",
    "NEXTASTRO_EXOTIC_ULTRANEST_WORKERS",
)
ULTRANEST_WORKER_BACKEND_ENV = "EXOTIC_ULTRANEST_WORKER_BACKEND"
ULTRANEST_CPU_GATE_ENV = "EXOTIC_ULTRANEST_CPU_GATE"
ULTRANEST_CPU_THRESHOLD_ENV = "EXOTIC_ULTRANEST_CPU_THRESHOLD"
RESOURCE_WAIT_EVENTS_ENV = "EXOTIC_RESOURCE_WAIT_EVENTS"
DEFAULT_CPU_THRESHOLD_PERCENT = 50.0
CPU_GATE_POLL_SECONDS = 5.0
BYTES_PER_GIB = 1024 ** 3
MIN_AUTO_POINTS_PER_WORKER = 8
MEDIUM_AUTO_POINTS_PER_WORKER = 16
HIGH_AUTO_POINTS_PER_WORKER = 24
MAX_AUTO_POINTS_PER_WORKER = 32
AUTO_POINTS_PER_WORKER_MULTIPLIER = 2
AUTO_DRAW_RAM_FRACTION = 0.005
MIN_AUTO_DRAW_RAM_BUDGET_BYTES = 64 * 1024 ** 2
_PROCESS_LOGLIKE = None
_EVALUATION_BUDGET = ContextVar('exotic_ultranest_evaluation_budget', default=None)
_TK_CLEANUP_CLASSES = ("Image", "Variable")


def _is_enabled(value):
    return str(value).strip().lower() in _TRUTHY


def _is_disabled(value):
    return str(value).strip().lower() in _FALSEY


def _cpu_gate_settings():
    enabled_value = os.environ.get(ULTRANEST_CPU_GATE_ENV, "1").strip().lower()
    if enabled_value in _FALSEY:
        return False, DEFAULT_CPU_THRESHOLD_PERCENT
    if enabled_value not in _TRUTHY | {"y"}:
        raise ValueError(f"{ULTRANEST_CPU_GATE_ENV} must be an on/off boolean.")
    try:
        threshold = float(os.environ.get(
            ULTRANEST_CPU_THRESHOLD_ENV, DEFAULT_CPU_THRESHOLD_PERCENT,
        ))
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{ULTRANEST_CPU_THRESHOLD_ENV} must be a CPU percentage (0-100).") from exc
    if not math.isfinite(threshold) or not 0 <= threshold <= 100:
        raise ValueError(f"{ULTRANEST_CPU_THRESHOLD_ENV} must be a CPU percentage (0-100).")
    return True, threshold


def configure_ultranest_cpu_gate(enabled=None, threshold=None):
    """Apply explicit settings; omitted values inherit environment/defaults."""
    if enabled is not None:
        os.environ[ULTRANEST_CPU_GATE_ENV] = str(enabled)
    if threshold is not None:
        os.environ[ULTRANEST_CPU_THRESHOLD_ENV] = str(threshold)
    settings = _cpu_gate_settings()
    if settings[0]:
        # Prime during startup; preparation supplies the initial sampling
        # interval without pausing the first fit.
        _prime_cpu_usage_counter()
    return settings


def _prime_cpu_usage_counter():
    try:
        psutil.cpu_percent(interval=None)
    except Exception as exc:
        # Do not discard a completed fit if refreshing the counter fails.
        # The next gate still measures CPU usage and reports any failure.
        logging.getLogger(__name__).warning(
            "[ultranest] Could not prime CPU usage counter: %s", exc,
        )


@contextmanager
def _report_runtime_phase(phase):
    """Tell the Archive clock about gates and parallel fits, including quiet fits.

    These flushed events use the host's shared monotonic clock so pipe delivery
    delays do not become processing time. They go to stdout independently of
    the optional progress stream. No science products are opened or inspected.
    """
    report = _is_enabled(os.environ.get(RESOURCE_WAIT_EVENTS_ENV, '0'))
    worker = f'{os.getpid()}:{threading.get_ident()}'
    if report:
        sys.stdout.write(f'[exotic-runtime] {phase}_begin {worker} {time.monotonic():.9f}\n')
        sys.stdout.flush()
    try:
        yield
    finally:
        if report:
            sys.stdout.write(f'[exotic-runtime] {phase}_end {worker} {time.monotonic():.9f}\n')
            sys.stdout.flush()


def _wait_for_cpu_capacity(verbose=True, stream=None):
    enabled, threshold = _cpu_gate_settings()
    if not enabled:
        return
    with _report_runtime_phase('gate'):
        _poll_cpu_capacity(threshold, verbose=verbose, stream=stream)


def _poll_cpu_capacity(threshold, verbose=True, stream=None):
    output_stream = stream if stream is not None else sys.stdout
    waited = False
    while True:
        # Read usage since the previous sample immediately.
        cpu_percent = psutil.cpu_percent(interval=None)
        if not math.isfinite(cpu_percent) or not 0 <= cpu_percent <= 100:
            raise RuntimeError(f"Cannot measure system CPU usage: {cpu_percent!r}.")
        if cpu_percent <= threshold:
            if verbose and waited:
                print(
                    f"[ultranest] CPU gate ready: system CPU {cpu_percent:.1f}% "
                    f"<= {threshold:g}%; starting fit.",
                    file=output_stream, flush=True,
                )
            return
        waited = True
        if verbose:
            print(
                f"[ultranest] Waiting for CPU capacity: system CPU {cpu_percent:.1f}% "
                f"> {threshold:g}%; checking again in {CPU_GATE_POLL_SECONDS:g}s.",
                file=output_stream, flush=True,
            )
        time.sleep(CPU_GATE_POLL_SECONDS)


def _wait_for_sampler_cpu_capacity(sampler, verbose=True, stream=None):
    if not getattr(sampler, "use_mpi", False):
        return _wait_for_cpu_capacity(verbose=verbose, stream=stream)
    # MPI ranks must enter sampling together. Rank zero checks its host and
    # broadcasts any measurement/configuration error so peers cannot hang.
    error = None
    if sampler.mpi_rank == 0:
        try:
            _wait_for_cpu_capacity(verbose=verbose, stream=stream)
        except BaseException as exc:
            sampler.comm.bcast(f"{type(exc).__name__}: {exc}", root=0)
            raise
    error = sampler.comm.bcast(error, root=0)
    if error is not None:
        raise RuntimeError(f"UltraNest CPU gate failed on MPI rank zero: {error}")


def _is_auto_worker_count(value):
    return str(value).strip().lower() in _AUTO_WORKER_VALUES


def _coerce_positive_int(value, default=None):
    try:
        parsed = int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default

    if parsed <= 0:
        return default
    return parsed


def _coerce_int(value, default=None):
    try:
        return int(float(str(value).strip()))
    except (TypeError, ValueError):
        return default


def _configured_mpi_int(env_keys, default=None):
    for env_key in env_keys:
        value = _coerce_int(os.environ.get(env_key), default=None)
        if value is not None:
            return value
    return default


def get_mpi_status():
    """Return basic MPI status without requiring MPI to be installed."""
    env_size = _configured_mpi_int(MPI_SIZE_ENV_KEYS, default=1)
    env_rank = _configured_mpi_int(MPI_RANK_ENV_KEYS, default=0)
    try:
        from mpi4py import MPI

        comm = MPI.COMM_WORLD
        return {
            "available": True,
            "size": int(comm.Get_size()),
            "rank": int(comm.Get_rank()),
            "source": "mpi4py",
            "error": None,
        }
    except Exception as exc:
        return {
            "available": False,
            "size": max(int(env_size or 1), 1),
            "rank": max(int(env_rank or 0), 0),
            "source": "environment",
            "error": str(exc),
        }


def is_mpi_worker_process():
    status = get_mpi_status()
    return status["size"] > 1 and status["rank"] > 0


def _is_colab_runtime():
    return bool(
        os.environ.get("COLAB_RELEASE_TAG")
        or os.environ.get("GOOGLE_COLAB")
        or "google.colab" in sys.modules
    )


def _available_cpu_count():
    process_cpu_count = getattr(os, "process_cpu_count", None)
    if callable(process_cpu_count):
        count = process_cpu_count()
    else:
        count = os.cpu_count()
    return max(_coerce_positive_int(count, default=1), 1)


def _configured_ultranest_workers():
    for env_key in ULTRANEST_WORKER_ENV_KEYS:
        value = os.environ.get(env_key)
        if value in (None, ""):
            continue
        if _is_disabled(value):
            return 1
        if _is_auto_worker_count(value):
            return _available_cpu_count()
        parsed = _coerce_positive_int(value, default=None)
        if parsed is not None:
            return parsed

    return _available_cpu_count()


def _configured_ultranest_worker_backend():
    backend = str(os.environ.get(ULTRANEST_WORKER_BACKEND_ENV, "")).strip().lower()
    if backend in {"process", "processes", "multiprocessing"}:
        return "process"
    if backend in {"thread", "threads", "threading"}:
        return "thread"
    return "none"


def _system_total_memory_bytes():
    if hasattr(os, "sysconf"):
        try:
            page_size = int(os.sysconf("SC_PAGE_SIZE"))
            page_count = int(os.sysconf("SC_PHYS_PAGES"))
            if page_size > 0 and page_count > 0:
                return page_size * page_count
        except (AttributeError, OSError, TypeError, ValueError):
            pass

    if sys.platform.startswith("win"):
        try:
            import ctypes

            class MEMORYSTATUSEX(ctypes.Structure):
                _fields_ = [
                    ("dwLength", ctypes.c_ulong),
                    ("dwMemoryLoad", ctypes.c_ulong),
                    ("ullTotalPhys", ctypes.c_ulonglong),
                    ("ullAvailPhys", ctypes.c_ulonglong),
                    ("ullTotalPageFile", ctypes.c_ulonglong),
                    ("ullAvailPageFile", ctypes.c_ulonglong),
                    ("ullTotalVirtual", ctypes.c_ulonglong),
                    ("ullAvailVirtual", ctypes.c_ulonglong),
                    ("sullAvailExtendedVirtual", ctypes.c_ulonglong),
                ]

            memory_status = MEMORYSTATUSEX()
            memory_status.dwLength = ctypes.sizeof(MEMORYSTATUSEX)
            if ctypes.windll.kernel32.GlobalMemoryStatusEx(ctypes.byref(memory_status)):
                return int(memory_status.ullTotalPhys)
        except Exception:
            pass

    return None


def _auto_points_per_worker(cpu_count, total_memory_bytes):
    if total_memory_bytes is None:
        return MEDIUM_AUTO_POINTS_PER_WORKER * AUTO_POINTS_PER_WORKER_MULTIPLIER

    ram_per_cpu_gib = total_memory_bytes / max(int(cpu_count or 1), 1) / BYTES_PER_GIB
    if ram_per_cpu_gib >= 2.0:
        return MAX_AUTO_POINTS_PER_WORKER * AUTO_POINTS_PER_WORKER_MULTIPLIER
    if ram_per_cpu_gib >= 1.0:
        return HIGH_AUTO_POINTS_PER_WORKER * AUTO_POINTS_PER_WORKER_MULTIPLIER
    if ram_per_cpu_gib >= 0.5:
        return MEDIUM_AUTO_POINTS_PER_WORKER * AUTO_POINTS_PER_WORKER_MULTIPLIER
    return MIN_AUTO_POINTS_PER_WORKER * AUTO_POINTS_PER_WORKER_MULTIPLIER


def _estimate_ultranest_draw_point_bytes(sampler):
    x_dim = _coerce_positive_int(getattr(sampler, "x_dim", None), default=None)
    num_params = _coerce_positive_int(getattr(sampler, "num_params", None), default=None)
    coordinate_count = 16
    if x_dim is not None and num_params is not None:
        coordinate_count = max(16, 3 + x_dim + num_params)

    return max(1024, coordinate_count * np.dtype(float).itemsize * 16)


def _apply_auto_ultranest_draw_sizes(sampler, worker_count):
    worker_count = max(int(worker_count or 1), 1)
    if worker_count <= 1 or getattr(sampler, "draw_multiple", True) is False:
        return None

    current_min = _coerce_positive_int(getattr(sampler, "ndraw_min", None), default=None)
    current_max = _coerce_positive_int(getattr(sampler, "ndraw_max", None), default=None)
    if current_min is None and current_max is None:
        return None
    if current_min is None:
        current_min = 128
    if current_max is None:
        current_max = max(current_min, 65536)
    if current_max < current_min:
        current_max = current_min

    total_memory_bytes = _system_total_memory_bytes()
    cpu_count = _available_cpu_count()
    points_per_worker = _auto_points_per_worker(cpu_count, total_memory_bytes)
    target_min = max(current_min, worker_count * points_per_worker)
    memory_limited_max = current_max

    if total_memory_bytes is not None:
        memory_budget = max(
            int(total_memory_bytes * AUTO_DRAW_RAM_FRACTION),
            MIN_AUTO_DRAW_RAM_BUDGET_BYTES,
        )
        point_bytes = _estimate_ultranest_draw_point_bytes(sampler)
        memory_limited_max = max(current_min, min(current_max, memory_budget // point_bytes))
        target_min = min(target_min, memory_limited_max)

    target_min = int(max(current_min, min(current_max, target_min)))
    target_max = int(max(target_min, min(current_max, memory_limited_max)))
    if target_min == current_min and target_max == current_max:
        return None

    sampler.ndraw_min = target_min
    sampler.ndraw_max = target_max

    ram_gib = None
    if total_memory_bytes is not None:
        ram_gib = total_memory_bytes / BYTES_PER_GIB

    return {
        "ndraw_min": target_min,
        "ndraw_max": target_max,
        "workers": worker_count,
        "cpu_count": cpu_count,
        "ram_gib": ram_gib,
        "points_per_worker": points_per_worker,
    }


def _process_loglike_chunk(chunk):
    if _PROCESS_LOGLIKE is None:
        raise RuntimeError("UltraNest process worker was not initialized.")
    return _PROCESS_LOGLIKE(chunk)


def _noop_tk_destructor(_instance):
    return None


def _suppress_inherited_tk_cleanup():
    """Avoid noisy Tk destructor calls in forked worker processes."""
    tkinter_module = sys.modules.get("tkinter")
    if tkinter_module is None:
        return False

    patched = False
    for class_name in _TK_CLEANUP_CLASSES:
        tk_class = getattr(tkinter_module, class_name, None)
        if tk_class is None or getattr(tk_class, "_exotic_worker_tk_cleanup_suppressed", False):
            continue

        try:
            original_del = getattr(tk_class, "__del__", None)
            if original_del is None:
                continue
            setattr(tk_class, "_exotic_worker_original_del", original_del)
            setattr(tk_class, "__del__", _noop_tk_destructor)
            setattr(tk_class, "_exotic_worker_tk_cleanup_suppressed", True)
            patched = True
        except Exception:
            continue

    return patched


def suppress_inherited_tk_cleanup_in_worker():
    return _suppress_inherited_tk_cleanup()


@contextmanager
def suppress_tk_cleanup_during_process_pool():
    suppress_inherited_tk_cleanup_in_worker()
    restore_gc_after_pool = gc.isenabled()
    if restore_gc_after_pool:
        gc.disable()
    try:
        yield
    finally:
        if restore_gc_after_pool:
            gc.enable()


@contextmanager
def _parallel_vectorized_loglike(sampler, workers=None):
    worker_count = max(int(workers or _configured_ultranest_workers()), 1)
    backend = _configured_ultranest_worker_backend()
    status = get_mpi_status()
    if int(status.get("size") or 1) > 1:
        worker_count = 1

    original_loglike = getattr(sampler, "loglike", None)
    if worker_count <= 1 or backend == "none" or not callable(original_loglike):
        yield 1, "single", None
        return

    pool = None
    executor = None
    process_pool_guard = None
    if backend == "process":
        if not sys.platform.startswith("linux") or _is_colab_runtime():
            yield 1, "single", None
            return
        global _PROCESS_LOGLIKE
        process_pool_guard = suppress_tk_cleanup_during_process_pool()
        process_pool_guard.__enter__()
        _PROCESS_LOGLIKE = original_loglike
        try:
            ctx = multiprocessing.get_context("fork")
            pool = ctx.Pool(processes=worker_count, initializer=suppress_inherited_tk_cleanup_in_worker)
        except Exception:
            _PROCESS_LOGLIKE = None
            process_pool_guard.__exit__(*sys.exc_info())
            raise
    elif backend == "thread":
        executor = ThreadPoolExecutor(max_workers=worker_count, thread_name_prefix="exotic-ultranest")
    else:
        yield 1, "single", None
        return

    def parallel_loglike(params):
        params_array = np.asarray(params)
        if params_array.ndim != 2 or params_array.shape[0] < 2:
            return original_loglike(params)

        chunk_count = min(worker_count, params_array.shape[0])
        chunks = [chunk for chunk in np.array_split(params_array, chunk_count) if len(chunk)]
        if pool is not None:
            results = pool.map(_process_loglike_chunk, chunks)
        else:
            results = list(executor.map(original_loglike, chunks))
        return np.concatenate([np.atleast_1d(result) for result in results])

    sampler.loglike = parallel_loglike
    draw_sizes = _apply_auto_ultranest_draw_sizes(sampler, worker_count)
    try:
        yield worker_count, backend, draw_sizes
    finally:
        sampler.loglike = original_loglike
        if pool is not None:
            try:
                pool.close()
                pool.join()
            finally:
                _PROCESS_LOGLIKE = None
                if process_pool_guard is not None:
                    process_pool_guard.__exit__(None, None, None)
        if executor is not None:
            executor.shutdown(wait=True)


def _configured_min_num_live_points(default=DEFAULT_MIN_NUM_LIVE_POINTS):
    for env_key in MIN_LIVE_POINTS_ENV_KEYS:
        value = _coerce_positive_int(os.environ.get(env_key), default=None)
        if value is not None:
            return value
    return default


def _apply_default_run_kwargs(run_kwargs):
    kwargs = dict(DEFAULT_RUN_KWARGS)
    kwargs["min_num_live_points"] = _configured_min_num_live_points()
    kwargs.update({} if run_kwargs is None else dict(run_kwargs))
    call_limit = configured_ultranest_max_ncalls()
    if call_limit is not None:
        requested_limit = kwargs.get("max_ncalls")
        kwargs["max_ncalls"] = min(call_limit, requested_limit) if requested_limit is not None else call_limit
    return kwargs


def configure_ultranest_max_ncalls(value=None):
    """Use automatic effort estimation unless an explicit ceiling is supplied."""
    if isinstance(value, str) and value.strip().lower() == 'auto':
        os.environ[ULTRANEST_MAX_NCALLS_ENV] = 'auto'
        return None
    if value is not None:
        try:
            numeric = float(value)
            limit = int(numeric)
        except (TypeError, ValueError, OverflowError) as exc:
            raise ValueError("ultranest_max_ncalls must be 'auto' or a positive integer.") from exc
        if isinstance(value, bool) or not math.isfinite(numeric) or limit != numeric or limit <= 0:
            raise ValueError("ultranest_max_ncalls must be 'auto' or a positive integer.")
        os.environ[ULTRANEST_MAX_NCALLS_ENV] = str(limit)
    return configured_ultranest_max_ncalls()


def configured_ultranest_max_ncalls():
    value = os.environ.get(ULTRANEST_MAX_NCALLS_ENV)
    if value is None or not value.strip() or value.strip().lower() == 'auto':
        return None
    try:
        numeric = float(value)
        limit = int(numeric)
    except (TypeError, ValueError, OverflowError) as exc:
        raise ValueError(f"{ULTRANEST_MAX_NCALLS_ENV} must be 'auto' or a positive integer.") from exc
    if not math.isfinite(numeric) or limit != numeric or limit <= 0:
        raise ValueError(f"{ULTRANEST_MAX_NCALLS_ENV} must be 'auto' or a positive integer.")
    return limit


class _EvaluationBudgetExhausted(BaseException):
    """Internal stop signal; numerical-fit recovery must not restart sampling."""


def ultranest_budget_exhausted():
    budget = _EVALUATION_BUDGET.get()
    return budget is not None and budget['limit'] is not None and budget['used'] >= budget['limit']


def ultranest_calls_used():
    """Return the evaluations used so far by the current candidate."""
    budget = _EVALUATION_BUDGET.get()
    return 0 if budget is None else budget['used']


def ultranest_refit_budget_exhausted(needed_calls=None):
    """Return True when the allowance is spent or too small for another refit.

    Near the automatic ceiling, starting a refit that cannot finish would
    replace a converged fit with an unconverged one. ``needed_calls`` is the
    expected cost of the refit; by default, that of the last completed fit.
    """
    budget = _EVALUATION_BUDGET.get()
    return ultranest_budget_exhausted() or (
        budget is not None and _too_few_calls_for_refit(budget, needed_calls)
    )


def ultranest_detrended_refit_budget_exhausted():
    """Like ultranest_refit_budget_exhausted, for a refit with fixed baseline terms.

    It has fewer free parameters than the fit before it and costs much less:
    about a quarter on the night in #1457. Ask for a third.
    """
    budget = _EVALUATION_BUDGET.get()
    return ultranest_refit_budget_exhausted(0 if budget is None else budget.get('last_run', 0) / 3)


def _too_few_calls_for_refit(budget, needed_calls=None):
    if not budget['automatic'] or budget.get('resumed') or budget['limit'] is None:
        return False
    if needed_calls is None:
        needed_calls = budget.get('last_run', 0)
    return budget['estimate']['ceiling'] - budget['used'] < needed_calls


@contextmanager
def _evaluation_budget_context(resume_summary=None):
    budget = _EVALUATION_BUDGET.get()
    token = None
    if budget is None:
        limit = configured_ultranest_max_ncalls()
        budget = {'limit': limit, 'used': 0, 'last_fit': None, 'automatic': limit is None}
        if isinstance(resume_summary, dict) and resume_summary.get('max_ncalls') is not None:
            budget.update({
                'limit': resume_summary['max_ncalls'], 'used': resume_summary['ncall'],
                'automatic': resume_summary.get('mode') == 'automatic',
                'resumed': True,
                'estimate': dict(resume_summary.get('estimate', {})),
            })
        token = _EVALUATION_BUDGET.set(budget)
    try:
        yield budget
    finally:
        if token is not None:
            _EVALUATION_BUDGET.reset(token)


def _budget_summary(budget):
    summary = {
        'max_ncalls': budget['limit'], 'ncall': budget['used'],
        'reached': budget['limit'] is not None and budget['used'] >= budget['limit'],
    }
    if budget['automatic']:
        summary['mode'] = 'automatic'
        summary['estimate'] = dict(budget.get('estimate', {}))
    return summary


def _initialize_automatic_budget(sampler, kwargs, budget, stream=None):
    if not budget['automatic'] or budget['limit'] is not None:
        return
    dimensions = _coerce_positive_int(getattr(sampler, 'x_dim', None), default=None)
    if dimensions is None:
        dimensions = max(len(getattr(sampler, 'paramnames', ())), 1)
    live_points = int(kwargs['min_num_live_points'])
    target_ess = int(kwargs['min_ess'])
    pilot = AUTO_PILOT_CALLS_PER_LIVE_POINT_AND_DIMENSION * max(live_points, target_ess) * (dimensions + 1)
    # Respect the existing API ceiling. APIs without one get a finite ceiling
    # scaled to their own pilot, rather than an unlimited series of extensions.
    ceiling = kwargs.get('max_ncalls')
    ceiling = int(ceiling) if ceiling is not None else 4 * pilot
    budget['limit'] = min(pilot, ceiling)
    budget['estimate'] = {
        'dimensions': dimensions, 'min_num_live_points': live_points,
        'min_ess': target_ess, 'pilot_max_ncalls': budget['limit'],
        'ceiling': ceiling, 'projected': False,
        'dlogz': kwargs['dlogz'], 'dKL': kwargs['dKL'], 'frac_remain': kwargs['frac_remain'],
    }
    if stream is not None:
        print(
            f"[ultranest] Automatic evaluation budget: {budget['limit']} calls initially "
            f"({dimensions} dimensions, {live_points} live points); remaining work will "
            "be estimated from sampling results.", file=stream, flush=True,
        )


def _ensure_starting_allowance(sampler, budget, stream=None):
    """Give each new fit its own starting allowance, within the shared ceiling.

    An earlier fit can finish just under the shared limit. The next one would
    then stop soon after placing its live points, and its unconverged result
    would replace a good fit. Explicit limits and extensions of an already
    sampled fit keep only what is left. A spent allowance is not renewed, and a
    retry that cannot finish below the ceiling is not started.
    """
    if not budget['automatic'] or budget.get('resumed'):
        return
    if budget['used'] == 0 or budget['used'] >= budget['limit']:
        return
    if int(getattr(sampler, 'ncall', 0) or 0) > 0:
        return
    if budget['last_fit'] is not None and _too_few_calls_for_refit(budget):
        # The enclosing scope returns the retained fit.
        raise _EvaluationBudgetExhausted()
    estimate = budget['estimate']
    needed = min(budget['used'] + estimate['pilot_max_ncalls'], estimate['ceiling'])
    if needed <= budget['limit']:
        return
    budget['limit'] = needed
    estimate['refit_allowances'] = estimate.get('refit_allowances', 0) + 1
    if stream is not None:
        print(
            f"[ultranest] Automatic evaluation budget raised to {needed} total calls so that "
            f"this fit has its own starting allowance ({needed - budget['used']} calls).",
            file=stream, flush=True,
        )


def _project_automatic_budget(result, kwargs, budget, stream=None):
    """Project once from a pilot; retries cannot repeatedly renew the projection.

    Tail integration costs approximately N_live * log(tail / target) further
    nested iterations. ESS grows roughly with work; evidence error falls with
    its square root. Use the largest of those estimates and double it for
    headroom. This is an effort estimate, never a convergence certificate.
    """
    estimate = budget.get('estimate', {})
    if not budget['automatic'] or estimate.get('projected') or not isinstance(result, dict):
        return False
    estimate['projected'] = True
    ncall = _read_int(result, 'ncall')
    niter = _read_int(result, 'niter')
    ess = _read_float(result, 'ess')
    error = _read_float(result, 'logzerr')
    tail_error = _read_float(result, 'logzerr_tail')
    values = (ess, error, tail_error)
    if ncall is None or niter is None or any(v is None or not math.isfinite(v) for v in values):
        estimate['reason'] = 'Sampling diagnostics unavailable; retaining the initial allowance.'
        return False
    if ess <= 0 or error < 0 or tail_error < 0:
        estimate['reason'] = 'Sampling diagnostics do not support a remaining-work estimate.'
        return False
    live_points = int(kwargs['min_num_live_points'])
    calls_per_iteration = ncall / max(niter - live_points, 1)
    # UltraNest reports logzerr_tail = log(1 + posterior mass in the live tail).
    tail_fraction = math.expm1(min(tail_error, math.log(2.0)))
    ceiling = estimate['ceiling']
    tail_work = ceiling if kwargs['frac_remain'] == 0 else min(
        ceiling, calls_per_iteration * live_points * max(0.0, math.log(max(tail_fraction, 1e-300) / kwargs['frac_remain'])),
    )
    if tail_fraction == 0:
        tail_work = 0.0
    ess_work = min(ceiling, ncall * max(0.0, kwargs['min_ess'] / ess - 1.0))
    # Zero tolerances request exact integration: keep the existing ceiling,
    # without rejecting the request or dividing by zero in the estimator.
    error_ratio = min(error / kwargs['dlogz'], math.sqrt(1 + ceiling / max(ncall, 1))) if kwargs['dlogz'] else math.inf
    evidence_work = ceiling if not math.isfinite(error_ratio) else ncall * max(0.0, error_ratio ** 2 - 1.0)
    if error == 0:
        evidence_work = 0.0
    additional = math.ceil(AUTO_PROJECTION_HEADROOM * max(tail_work, ess_work, evidence_work))
    previous_limit = budget['limit']
    budget['limit'] = max(previous_limit, min(estimate['ceiling'], budget['used'] + additional))
    estimate.update({
        'pilot_ncall': ncall, 'pilot_niter': niter, 'pilot_ess': ess,
        'pilot_logzerr': error, 'pilot_tail_fraction': tail_fraction,
        'calls_per_nested_iteration': calls_per_iteration,
        'projected_tail_calls': tail_work, 'projected_ess_calls': ess_work,
        'projected_evidence_calls': evidence_work,
        'projection_headroom': AUTO_PROJECTION_HEADROOM,
        'projected_additional_calls': additional,
        'reason': 'Remaining work projected once; the allowance is shared by all candidate refinements.',
    })
    if stream is not None:
        print(
            f"[ultranest] Automatic evaluation budget estimated at {budget['limit']} total calls "
            f"from pilot cost and remaining evidence/sampling targets (tail {tail_fraction:.3g}, "
            f"ESS {ess:.0f}, evidence error {error:.3g}).",
            file=stream, flush=True,
        )
    return budget['limit'] > previous_limit and budget['used'] < budget['limit']


def record_ultranest_fit(fit):
    budget = _EVALUATION_BUDGET.get()
    if budget is not None:
        budget['last_fit'] = fit


def ultranest_budget_scope(function=None, *, retain_fit=False, resume_fit=False):
    """Share an automatically estimated allowance across a candidate's refinements.

    Nested scopes reuse the allowance. A logical fit can retain its last
    sampled result when further parameter retries exhaust that allowance.
    """
    if function is None:
        return lambda target: ultranest_budget_scope(target, retain_fit=retain_fit, resume_fit=resume_fit)

    @wraps(function)
    def bounded(*args, **kwargs):
        fit = (args[0] if args else kwargs.get('fit')) if resume_fit else None
        summary = getattr(fit, 'ultranest_evaluation_budget', None)
        if summary is None and isinstance(getattr(fit, 'results', None), dict):
            summary = fit.results.get('exotic_call_limit', {}).get('automatic_budget')
        with _evaluation_budget_context(resume_summary=summary) as budget:
            return run_bounded(budget, args, kwargs)

    def run_bounded(budget, args, kwargs):
        previous_fit = budget['last_fit']
        if retain_fit:
            budget['last_fit'] = None
        try:
            try:
                result = function(*args, **kwargs)
            except _EvaluationBudgetExhausted:
                if not retain_fit or budget['last_fit'] is None:
                    raise RuntimeError(
                        f"UltraNest evaluation budget exhausted ({budget['used']} calls; "
                        f"limit {budget['limit']}) before a usable fit was available."
                    ) from None
                result = budget['last_fit']
                print(
                    f"[ultranest] Shared evaluation budget exhausted ({budget['used']} calls; "
                    f"limit {budget['limit']}). Retaining the available fit and stopping "
                    "further posterior retries.", flush=True,
                )
            if budget['limit'] is None:
                # Quick Look and failed preparation may never sample at all.
                return result
            summary = _budget_summary(budget)
            if isinstance(result, dict):
                result['ultranest_evaluation_budget'] = summary
                fit = result.get('fit')
            elif isinstance(result, tuple):
                fit = result[0] if result else None
            else:
                fit = result
            if fit is not None:
                fit.ultranest_evaluation_budget = summary
            return result
        finally:
            if retain_fit:
                budget['last_fit'] = previous_fit

    return bounded


def supports_ultranest_live_status(stream=None):
    """Return True only when rich UltraNest status is explicitly enabled."""
    if _is_enabled(os.environ.get("EXOTIC_ULTRANEST_PLAIN_PROGRESS", "")):
        return False
    if not _is_enabled(os.environ.get("EXOTIC_ULTRANEST_RICH_PROGRESS", "")):
        return False

    if stream is None:
        stream = sys.stdout
    if stream is None:
        return False

    isatty = getattr(stream, "isatty", None)
    if not callable(isatty) or not isatty():
        return False

    if _is_enabled(os.environ.get("CI", "")):
        return False

    term = str(os.environ.get("TERM", "")).strip().lower()
    if term == "dumb":
        return False

    return True


def supports_ultranest_simple_status():
    """Return True only when simple UltraNest status is explicitly enabled."""
    return _is_enabled(os.environ.get("EXOTIC_ULTRANEST_PLAIN_PROGRESS", ""))


def _progress_mode(verbose, stream=None):
    if not verbose:
        return "silent"
    if supports_ultranest_live_status(stream=stream):
        return "rich"
    if supports_ultranest_simple_status():
        return "simple"
    return "simple"


@contextmanager
def _mute_ultranest_logging(sampler):
    muted = []
    seen = set()

    sampler_logger = getattr(sampler, "logger", None)
    if isinstance(sampler_logger, logging.Logger):
        muted.append(sampler_logger)
        seen.add(id(sampler_logger))

    for logger in logging.root.manager.loggerDict.values():
        if not isinstance(logger, logging.Logger):
            continue
        if not logger.name.startswith("ultranest"):
            continue
        if id(logger) in seen:
            continue
        muted.append(logger)
        seen.add(id(logger))

    states = [(logger, logger.disabled) for logger in muted]
    try:
        for logger in muted:
            logger.disabled = True
        yield
    finally:
        for logger, disabled in states:
            logger.disabled = disabled


def _traceback_mentions_ultranest_mlfriends(exc, function_name=None):
    traceback = exc.__traceback__
    while traceback is not None:
        filename = str(traceback.tb_frame.f_code.co_filename).replace("\\", "/")
        frame_function = str(traceback.tb_frame.f_code.co_name).rsplit(".", 1)[-1]
        if (
            "ultranest/mlfriends" in filename
            and (function_name is None or frame_function == function_name)
        ):
            return True
        traceback = traceback.tb_next
    return False


def _is_ultranest_degenerate_region_error(exc):
    if isinstance(exc, AssertionError):
        # UltraNest 4.5.0 asserts here when a bootstrap region contains one
        # unique point and its covariance is therefore non-finite.
        return _traceback_mentions_ultranest_mlfriends(exc, "bounding_ellipsoid")

    if not isinstance(exc, ValueError):
        return False

    message = str(exc)
    if "Buffer has wrong number of dimensions" not in message:
        return False
    if "expected 2" not in message or "got 0" not in message:
        return False
    return _traceback_mentions_ultranest_mlfriends(exc)


def _run_sampler_with_degenerate_region_guard(sampler, kwargs):
    budget = _EVALUATION_BUDGET.get()
    before = int(getattr(sampler, 'ncall', 0) or 0)
    result = None
    try:
        result = sampler.run(**kwargs)
        return result
    except (AssertionError, ValueError) as exc:
        if not _is_ultranest_degenerate_region_error(exc):
            raise
        raise np.linalg.LinAlgError(
            "UltraNest failed while building a degenerate sampling region."
        ) from exc
    finally:
        if budget is not None:
            after = getattr(sampler, 'ncall', None)
            result_ncall = _read_int(result, 'ncall') if isinstance(result, dict) else None
            if result_ncall is not None:
                after = max(int(after or 0), result_ncall)
            if after is not None:
                budget['used'] += max(0, int(after) - before)
                budget['last_run'] = int(after)


def _run_sampler_with_automatic_budget(sampler, kwargs, stream=None, sampler_ceiling=None):
    budget = _EVALUATION_BUDGET.get()
    result = _run_sampler_with_degenerate_region_guard(sampler, kwargs)
    ncall = _read_int(result, 'ncall') if isinstance(result, dict) else None
    if ncall is not None and ncall >= kwargs['max_ncalls'] and ultranest_budget_exhausted():
        if _project_automatic_budget(result, kwargs, budget, stream=stream):
            # Continue the same sampler and its existing tree, keeping all
            # samples and the original priors and convergence settings.
            remaining = budget['limit'] - budget['used']
            ceiling = int(getattr(sampler, 'ncall', ncall)) + remaining
            kwargs['max_ncalls'] = min(ceiling, sampler_ceiling) if sampler_ceiling is not None else ceiling
            if ncall < kwargs['max_ncalls']:
                result = _run_sampler_with_degenerate_region_guard(sampler, kwargs)
    return result


def _read_float(mapping, *keys):
    for key in keys:
        if key not in mapping:
            continue
        try:
            return float(mapping[key])
        except (TypeError, ValueError):
            continue
    return None


def _read_int(mapping, *keys):
    for key in keys:
        if key not in mapping:
            continue
        try:
            return int(mapping[key])
        except (TypeError, ValueError):
            continue
    return None


def _extract_info(args, kwargs):
    info = kwargs.get("info")
    if isinstance(info, dict):
        return info
    for item in reversed(args):
        if isinstance(item, dict):
            return item
    return {}


class _UltraNestSimpleProgress:
    def __init__(self, stream=None, interval_seconds=DEFAULT_PROGRESS_INTERVAL_SECONDS, bar_width=28):
        self.stream = stream if stream is not None else sys.stdout
        self.interval_seconds = max(float(interval_seconds), 0.0)
        self.bar_width = max(int(bar_width), 8)
        self.start_time = time.monotonic()
        self.last_emit = self.start_time - self.interval_seconds
        self.iteration = None
        self.evaluations = None
        self.progress = 0.0

    def _write(self, message):
        if self.stream is None:
            return
        self.stream.write(message + "\n")
        self.stream.flush()

    @staticmethod
    def _progress_from_info(info):
        progress = _read_float(info, "progress", "fraction_done")
        if progress is not None:
            if progress > 1.0:
                progress /= 100.0
            return min(max(progress, 0.0), 1.0)

        remainder = _read_float(info, "remainder_fraction", "remaining_fraction", "frac_remain")
        if remainder is not None:
            if remainder > 1.0:
                remainder /= 100.0
            return min(max(1.0 - remainder, 0.0), 1.0)

        logz = _read_float(info, "logz")
        logz_remain = _read_float(info, "logz_remain", "logzremain")
        if logz is None or logz_remain is None or not math.isfinite(logz_remain):
            return None
        if not math.isfinite(logz):
            return 0.0

        delta = logz_remain - logz
        if delta >= 50:
            return 0.0
        if delta <= -50:
            return 1.0
        return 1.0 / (1.0 + math.exp(delta))

    def _elapsed(self):
        total = max(int(time.monotonic() - self.start_time), 0)
        hours, rem = divmod(total, 3600)
        minutes, seconds = divmod(rem, 60)
        if hours:
            return f"{hours:d}:{minutes:02d}:{seconds:02d}"
        return f"{minutes:02d}:{seconds:02d}"

    def _line(self, done=False, state=None):
        fraction = 1.0 if done else min(max(self.progress, 0.0), 1.0)
        filled = int(round(fraction * self.bar_width))
        bar = "#" * filled + "-" * (self.bar_width - filled)
        pct = f"{100.0 * fraction:6.2f}%"
        iteration = "?" if self.iteration is None else str(self.iteration)
        evaluations = "?" if self.evaluations is None else str(self.evaluations)
        state = state or ("done" if done else "running")
        return (
            f"[ultranest] {state} {pct} [{bar}] "
            f"it={iteration} evals={evaluations} elapsed={self._elapsed()}"
        )

    def start(self):
        heartbeat = f"{self.interval_seconds:g}s"
        self._write(f"[ultranest] Using simple progress updates ({heartbeat} heartbeat).")

    def update(self, *args, **kwargs):
        info = _extract_info(args, kwargs)
        if not info:
            return

        progress = self._progress_from_info(info)
        if progress is not None:
            self.progress = progress

        iteration = _read_int(info, "it", "iteration")
        if iteration is not None:
            self.iteration = iteration

        evaluations = _read_int(info, "ncall", "ncalls", "evals")
        if evaluations is not None:
            self.evaluations = evaluations

    def maybe_emit(self, force=False):
        now = time.monotonic()
        if not force and (now - self.last_emit) < self.interval_seconds:
            return
        self.last_emit = now
        self._write(self._line(done=False))

    def finish(self, state="done"):
        self._write(self._line(done=(state == "done"), state=state))


def _record_sampling_call_limit(result, kwargs, stream=None):
    if not isinstance(result, dict):
        return False
    ncall = _read_int(result, "ncall")
    limit = kwargs.get("max_ncalls")
    if ncall is None or limit is None:
        return False
    reached = ncall >= limit
    result['exotic_call_limit'] = {'max_ncalls': int(limit), 'ncall': ncall, 'reached': reached}
    budget = _EVALUATION_BUDGET.get()
    if budget is not None and budget['automatic']:
        result['exotic_call_limit']['automatic_budget'] = _budget_summary(budget)
    if reached and stream is not None:
        spent = budget['used'] if budget is not None else ncall
        shared_limit = budget['limit'] if budget is not None else int(limit)
        print(
            f"[ultranest] Evaluation budget reached ({spent} total calls; shared limit {shared_limit}). "
            "Retaining the sampled result; posterior convergence may be incomplete.",
            file=stream, flush=True,
        )
    return reached


def run_reactive_sampler(
    sampler,
    run_kwargs=None,
    verbose=True,
    stream=None,
    interval_seconds=DEFAULT_PROGRESS_INTERVAL_SECONDS,
):
    """
    Run an UltraNest sampler with simple text progress by default.

    Set EXOTIC_ULTRANEST_RICH_PROGRESS=1 for UltraNest's native status output.
    Use verbose=False to silence all progress updates.
    CPU admission defaults to on at 50%; available capacity starts immediately.
    """
    with _evaluation_budget_context() as budget:
        result = _run_reactive_sampler(
            sampler, run_kwargs, verbose, stream, interval_seconds, budget,
        )
        if _cpu_gate_settings()[0]:
            # Refresh after the workers finish so this fit's CPU work is not
            # mistaken for background load when the next fit is admitted.
            _prime_cpu_usage_counter()
        return result


def _run_reactive_sampler(sampler, run_kwargs, verbose, stream, interval_seconds, budget):
    kwargs = _apply_default_run_kwargs(run_kwargs)
    if getattr(sampler, 'x_dim', None) == 1 and 'region_class' not in kwargs:
        from .ultranest_regions import OneDimensionalRegion

        # Tmid-only partial-transit fits still require a sampled posterior.
        # Use scalar interval geometry: native ellipsoid routines can fail
        # on scalar covariance or zero-distance bootstrap rounds. Apply this
        # on every run, including extensions of an existing sampler.
        kwargs['region_class'] = OneDimensionalRegion
    mode = "silent" if is_mpi_worker_process() else _progress_mode(verbose=verbose, stream=stream)
    output_stream = stream if stream is not None else sys.stdout
    _initialize_automatic_budget(sampler, kwargs, budget, stream=output_stream if mode != 'silent' else None)
    _ensure_starting_allowance(sampler, budget, stream=output_stream if mode != 'silent' else None)
    remaining = budget['limit'] - budget['used']
    if remaining <= 0:
        raise _EvaluationBudgetExhausted()
    ceiling = int(getattr(sampler, 'ncall', 0) or 0) + remaining
    requested_limit = kwargs.get('max_ncalls')
    kwargs['max_ncalls'] = min(ceiling, requested_limit) if requested_limit is not None else ceiling

    _wait_for_sampler_cpu_capacity(sampler, verbose=(mode != "silent"), stream=output_stream)
    with (
        _report_runtime_phase('processing'),
        _parallel_vectorized_loglike(sampler) as (worker_count, worker_backend, draw_sizes),
    ):
        if draw_sizes is not None and mode != "silent":
            memory_label = "unknown RAM"
            if draw_sizes["ram_gib"] is not None:
                memory_label = f"{draw_sizes['ram_gib']:.1f} GiB RAM"
            print(
                "[ultranest] Auto proposal draw sizes: "
                f"ndraw_min={draw_sizes['ndraw_min']}, ndraw_max={draw_sizes['ndraw_max']} "
                f"({draw_sizes['workers']} workers, {draw_sizes['points_per_worker']} points/worker, "
                f"{memory_label}).",
                file=output_stream,
                flush=True,
            )
        if worker_count > 1 and mode != "silent":
            worker_label = "processes" if worker_backend == "process" else "threads"
            print(
                f"[ultranest] Using {worker_count} worker {worker_label} for vectorized likelihood batches.",
                file=output_stream,
                flush=True,
            )

        if mode == "silent":
            kwargs["show_status"] = False
            kwargs["viz_callback"] = False
            with _mute_ultranest_logging(sampler):
                result = _run_sampler_with_automatic_budget(sampler, kwargs, sampler_ceiling=requested_limit)
            _record_sampling_call_limit(result, kwargs)
            return result

        if mode == "rich":
            kwargs.setdefault("show_status", True)
            result = _run_sampler_with_automatic_budget(sampler, kwargs, stream=output_stream, sampler_ceiling=requested_limit)
            _record_sampling_call_limit(result, kwargs, stream=output_stream)
            return result

        progress = _UltraNestSimpleProgress(stream=stream, interval_seconds=interval_seconds)
        upstream_callback = kwargs.get("viz_callback")

        def callback(*args, **callback_kwargs):
            progress.update(*args, **callback_kwargs)
            progress.maybe_emit(force=False)
            if callable(upstream_callback):
                upstream_callback(*args, **callback_kwargs)

        kwargs["show_status"] = False
        kwargs["viz_callback"] = callback

        progress.start()
        state = "failed"
        try:
            with _mute_ultranest_logging(sampler):
                result = _run_sampler_with_automatic_budget(sampler, kwargs, stream=output_stream, sampler_ceiling=requested_limit)
            reached = _record_sampling_call_limit(result, kwargs, stream=output_stream)
            if isinstance(result, dict):
                progress.update(info={"ncall": result.get("ncall", progress.evaluations)})
            state = "stopped" if reached else "done"
        finally:
            progress.finish(state=state)
        return result
