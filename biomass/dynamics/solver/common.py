"""
Definitions shared by the numba integrators (:mod:`.bdf`, :mod:`.lsoda`) and the model
translator (:mod:`.translate`).

Keeping them here lets each integrator be imported, and therefore compiled, only when it is
used.
"""

import time

import numpy as np
from numba import njit, objmode, types

__all__ = [
    "JIT_OPTIONS",
    "JIT_OPTIONS_WITH_GIL",
    "RHS_SIGNATURE",
    "RHS_TYPE",
    "EPS",
    "SUCCESS",
    "STEP_SIZE_TOO_SMALL",
    "TIMEOUT",
    "TOO_MANY_STEPS",
    "TOO_MUCH_ACCURACY",
    "ILLEGAL_INPUT",
    "ERROR_TEST_FAILED",
    "CONVERGENCE_FAILED",
    "NOT_FINITE",
    "MESSAGES",
    "now",
]

# Options for every numba function of the solver. ``fastmath`` is deliberately off: the
# integrators rely on NaN/Inf semantics (``np.isfinite`` checks, ``inf`` sentinels) to reject
# steps and report failures, which ``nnan``/``ninf`` would remove.
# ``error_model="numpy"`` gives IEEE semantics, as in scipy's C and Fortran code and in model
# code evaluated on numpy floats: dividing by zero gives inf or nan instead of raising
# ZeroDivisionError, and the integrators then reject the step or report a failure.
JIT_OPTIONS = {"cache": True, "nogil": True, "error_model": "numpy"}

# For code that reads the wall clock (:func:`now`, an object-mode block). numba would also
# compile it with ``nogil=True``, taking the GIL back for the block, but warns that object mode
# prevents parallel execution; such code keeps the GIL instead.
JIT_OPTIONS_WITH_GIL = {**JIT_OPTIONS, "nogil": False}

# ``rhs(t, y, p, dydt)``: the model's right-hand side as compiled by :mod:`.translate`. It
# writes into ``dydt``, a work array of the integrator, instead of returning a new array:
# allocating one per call costs as much as the rest of an LSODA step on small models.
RHS_SIGNATURE = types.void(
    types.float64, types.float64[::1], types.float64[::1], types.float64[::1]
)
# The integrators take the RHS as a first-class function, so they are compiled once, cached on
# disk, and reused for every model.
RHS_TYPE = types.FunctionType(RHS_SIGNATURE)

EPS = np.finfo(np.float64).eps

# Status codes returned by the integrators.
SUCCESS = 0
STEP_SIZE_TOO_SMALL = -1
TIMEOUT = -2
# LSODA's error returns (ISTATE = -1, ..., -6 in ODEPACK).
TOO_MANY_STEPS = -3
TOO_MUCH_ACCURACY = -4
ILLEGAL_INPUT = -5
ERROR_TEST_FAILED = -6
CONVERGENCE_FAILED = -7
NOT_FINITE = -8

MESSAGES = {
    SUCCESS: "The solver successfully reached the end of the integration interval.",
    STEP_SIZE_TOO_SMALL: "Required step size is less than spacing between numbers.",
    TIMEOUT: "The maximum waiting time was exceeded before reaching a steady state.",
    TOO_MANY_STEPS: "Excess work done on this call.",
    TOO_MUCH_ACCURACY: "Excess accuracy requested (tolerances too small).",
    ILLEGAL_INPUT: "Illegal input detected (an error weight became zero, "
    "or the integration interval is too short).",
    ERROR_TEST_FAILED: "Repeated error test failures.",
    CONVERGENCE_FAILED: "Repeated convergence failures.",
    NOT_FINITE: "The solution became NaN or infinite.",
}


@njit(**JIT_OPTIONS_WITH_GIL)
def now():
    """Wall-clock time in seconds (``time.perf_counter``)."""
    with objmode(t="float64"):
        t = time.perf_counter()
    return t
