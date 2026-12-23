"""
numba fast path of :func:`~biomass.dynamics.solver.solve_ode` and
:func:`~biomass.dynamics.solver.get_steady_state`.

The model's ``diffeq`` is translated into a numba function (:mod:`.translate`) and integrated
by a compiled port of the integrator scipy would use: LSODA (:mod:`.lsoda`) or BDF
(:mod:`.bdf`). Each integrator is imported, and therefore compiled, only when it is first
used. Each function here returns ``NotImplemented`` whenever the fast path does not apply,
and the caller then runs the original scipy code.
"""

import inspect
import logging
import math
import sys
from collections.abc import Callable
from typing import Optional

import numpy as np
from scipy.integrate._ivp.ivp import OdeResult

from .common import EPS, MESSAGES, SUCCESS
from .translate import TranslatedRHS, TranslationError, translate_diffeq

__all__ = ["solve_ode", "get_steady_state"]

logger = logging.getLogger(__name__)

_SOLVER_OPTIONS = frozenset({"rtol", "atol", "max_step", "first_step"})
# Further options of scipy's ``ode`` integrators. scipy's "lsoda" ignores "method" and
# "with_jacobian", and the LSODA port honors "nsteps". "vode" and "zvode" use all three; the
# BDF port stands in for them only with "method" "bdf", "with_jacobian" true and no "nsteps",
# and then applies the default "nsteps" to its own steps.
_IGNORED_INTEGRATOR_OPTIONS = frozenset({"method", "with_jacobian", "nsteps"})
# Default "nsteps" of scipy's "lsoda", "vode" and "zvode" integrators: the maximum number of
# steps per call, that is, per interval of length dt.
_DEFAULT_NSTEPS = 500


class _Entry:
    """A translated model RHS and whether it has been checked against the Python code."""

    __slots__ = ("translated", "verified")

    def __init__(self, translated: Optional[TranslatedRHS]):
        self.translated = translated
        self.verified = False


# (diffeq function, model class, number of parameters, number of species) -> _Entry
_registry: dict[tuple, _Entry] = {}


def _verify(
    diffeq: Callable, translated: TranslatedRHS, t0: float, y0: np.ndarray, f_params: tuple, p
) -> Optional[bool]:
    """Compare both implementations at ``(t0, y0)``. ``None`` if the Python code fails there."""
    try:
        expected = np.asarray(diffeq(t0, y0.copy(), *f_params), dtype=float)
    except Exception:
        return None
    if expected.shape != y0.shape:
        return None  # scipy reports the shape mismatch
    got = np.full(y0.size, np.nan)
    try:
        translated.rhs(t0, y0.copy(), p, got)
    except Exception:
        return False
    scale = float(np.max(np.abs(expected), initial=0.0))
    return bool(np.allclose(got, expected, rtol=1e-7, atol=1e-10 * scale, equal_nan=True))


def _compiled_rhs(
    diffeq: Callable, t0: float, y0: np.ndarray, x: np.ndarray, f_params: tuple
) -> Optional[tuple[Callable, np.ndarray]]:
    """The compiled RHS of ``diffeq`` and its parameter array, or ``None`` to use scipy."""
    if not inspect.ismethod(diffeq):
        return None
    obj = diffeq.__self__
    key = (diffeq.__func__, type(obj), x.size, y0.size)
    entry = _registry.get(key)
    if entry is None:
        try:
            translated = translate_diffeq(diffeq, x.size)
        except TranslationError as e:
            logger.debug("Using scipy for %s: %s", diffeq.__qualname__, e)
            translated = None
        except Exception:
            # The fast path must never break a simulation that scipy can run.
            logger.debug("Using scipy for %s", diffeq.__qualname__, exc_info=True)
            translated = None
        entry = _registry[key] = _Entry(translated)
    translated = entry.translated
    # The RHS writes n_out derivatives without bounds checks, so their number must be right.
    if translated is None or translated.n_out not in (None, y0.size):
        return None
    p = translated.pack(x, getattr(obj, "perturbation", None))
    if p is None:
        return None
    if not entry.verified:
        ok = _verify(diffeq, translated, t0, y0, f_params, p)
        if ok is None:
            return None
        if not ok:
            logger.warning(
                "The numba translation of %s does not match the Python code; using scipy.",
                diffeq.__qualname__,
            )
            entry.translated = None
            return None
        entry.verified = True
    return translated.rhs, p


def _as_float_vector(values) -> Optional[np.ndarray]:
    """A new writable, contiguous float64 vector (what the compiled integrator accepts)."""
    try:
        if np.iscomplexobj(values):
            return None
        array = np.array(values, dtype=np.float64)
    except (TypeError, ValueError):
        return None
    return array if array.ndim == 1 else None


def _real(value) -> Optional[float]:
    """``value`` as a non-NaN float, or ``None`` if scipy must handle it."""
    try:
        value = float(value)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(value) else value


def _tolerances(rtol, atol, n: int) -> Optional[tuple[float, np.ndarray]]:
    """Tolerances in the form the integrator takes, or ``None`` if scipy must handle them."""
    try:
        rtol = float(rtol)
        atol = np.full(n, float(atol)) if np.ndim(atol) == 0 else _as_float_vector(atol)
    except (TypeError, ValueError):
        return None
    if not 100 * EPS <= rtol < np.inf:
        return None
    if atol is None or atol.size != n or np.any(atol < 0) or not np.all(np.isfinite(atol)):
        return None
    return rtol, atol


def solve_ode(
    diffeq: Callable, y0, t, f_params: tuple, method: str, options: dict
) -> Optional[OdeResult]:
    """LSODA or BDF integration with numba; see :func:`biomass.dynamics.solver.solve_ode`."""
    if method not in ("LSODA", "BDF") or not _SOLVER_OPTIONS.issuperset(options):
        return NotImplemented
    y0 = _as_float_vector(y0)
    x = _as_float_vector(f_params)
    t_eval = _as_float_vector(t)
    if y0 is None or x is None or t_eval is None or t_eval.size == 0:
        return NotImplemented
    if t_eval.size > 1:
        step = np.diff(t_eval)
        if not (np.all(step > 0) or np.all(step < 0)):
            return NotImplemented
    tolerances = _tolerances(options.get("rtol"), options.get("atol"), y0.size)
    if tolerances is None:
        return NotImplemented
    rtol, atol = tolerances
    max_step = _real(options.get("max_step", np.inf))
    first_step = _real(options.get("first_step", 0.0) or 0.0)
    if max_step is None or first_step is None or not max_step > 0:
        return NotImplemented
    if first_step and not 0 < first_step <= abs(t_eval[-1] - t_eval[0]):
        return NotImplemented

    compiled = _compiled_rhs(diffeq, float(t_eval[0]), y0, x, tuple(f_params))
    if compiled is None:
        return NotImplemented
    rhs, p = compiled
    if method == "LSODA":
        from .lsoda import lsoda_solve_ivp as integrate
    else:
        from .bdf import bdf_solve_ivp as integrate
    status, y, counters = integrate(rhs, y0, p, t_eval, rtol, atol, max_step, first_step)
    if status != SUCCESS:
        return None
    nfev, njev, nlu = map(int, counters)
    return OdeResult(
        t=t_eval,
        y=y,
        sol=None,
        t_events=None,
        y_events=None,
        nfev=nfev,
        njev=njev,
        nlu=nlu,
        status=status,
        message=MESSAGES[status],
        success=True,
    )


def get_steady_state(
    diffeq: Callable,
    y0,
    f_params: tuple,
    integrator: str,
    integrator_options: dict,
    dt: float,
    allclose_kws: dict,
    maximum_wait_time: float,
):
    """Integration to steady state with numba: LSODA for the "lsoda" integrator, BDF for
    "vode" and "zvode"; see :func:`biomass.dynamics.solver.get_steady_state`."""
    if integrator not in ("lsoda", "vode", "zvode"):
        return NotImplemented
    if not (_SOLVER_OPTIONS | _IGNORED_INTEGRATOR_OPTIONS).issuperset(integrator_options):
        return NotImplemented
    if integrator in ("vode", "zvode") and (
        integrator_options.get("method", "bdf") != "bdf"
        or not integrator_options.get("with_jacobian", True)
        or "nsteps" in integrator_options
    ):
        return NotImplemented
    if not {"rtol", "atol", "equal_nan"}.issuperset(allclose_kws) or allclose_kws.get(
        "equal_nan", False
    ):
        return NotImplemented
    y0 = _as_float_vector(y0)
    x = _as_float_vector(f_params)
    if y0 is None or x is None:
        return NotImplemented
    tolerances = _tolerances(
        integrator_options.get("rtol"), integrator_options.get("atol"), y0.size
    )
    # scipy's ode integrators read 0 as "no limit" and "choose automatically".
    max_step = _real(integrator_options.get("max_step", 0.0))
    first_step = _real(integrator_options.get("first_step", 0.0))
    ss_rtol = _real(allclose_kws.get("rtol", 1e-05))
    ss_atol = _real(allclose_kws.get("atol", 1e-08))
    dt = _real(dt)
    maximum_wait_time = _real(maximum_wait_time)
    if (
        tolerances is None
        or None in (max_step, first_step, ss_rtol, ss_atol, dt, maximum_wait_time)
        or not 0 < dt < np.inf
    ):
        return NotImplemented
    rtol, atol = tolerances
    nsteps = integrator_options.get("nsteps", _DEFAULT_NSTEPS)
    if integrator == "lsoda":
        # LSODA rejects negative values (scipy then reports a failed integration).
        if (
            max_step < 0
            or first_step < 0
            or isinstance(nsteps, bool)
            or not isinstance(nsteps, (int, np.integer))
            or nsteps < 0
        ):
            return NotImplemented
        nsteps = int(nsteps) or _DEFAULT_NSTEPS
    if max_step <= 0:
        max_step = np.inf

    compiled = _compiled_rhs(diffeq, 0.0, y0, x, tuple(f_params))
    if compiled is None:
        return NotImplemented
    rhs, p = compiled
    if integrator == "lsoda":
        from .lsoda import lsoda_steady_state

        status, y, _ = lsoda_steady_state(
            rhs,
            y0,
            p,
            dt,
            rtol,
            atol,
            max_step,
            first_step,
            nsteps,
            ss_rtol,
            ss_atol,
            maximum_wait_time,
        )
    else:
        from .bdf import bdf_steady_state

        status, y, _ = bdf_steady_state(
            rhs,
            y0,
            p,
            dt,
            rtol,
            atol,
            max_step,
            first_step,
            nsteps,
            ss_rtol,
            ss_atol,
            maximum_wait_time,
        )
    if status != SUCCESS:
        return []
    steady_state = y.tolist()
    for i, val in enumerate(steady_state):
        if math.fabs(val) < sys.float_info.epsilon:
            steady_state[i] = 0.0
    return steady_state
