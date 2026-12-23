"""
Numba implementation of the BDF integrator of ``scipy.integrate.solve_ivp``.

This is a line-by-line port of ``scipy.integrate._ivp.bdf.BDF`` (variable order 1-5,
quasi-constant step size, NDF modification) and of the dense finite-difference
Jacobian of ``scipy.integrate._ivp.common.num_jac``, so that the whole integration
loop runs as compiled code instead of one Python call per step.

The right-hand side must be a numba function compiled with :data:`RHS_SIGNATURE`,
i.e. ``rhs(t, y, p) -> dydt`` with ``float64`` scalars and contiguous ``float64`` arrays.
It is passed to the integrators as a first-class function, so they are compiled once,
cached on disk, and reused for every model.
"""

import time

import numpy as np
from numba import njit, objmode, types

__all__ = ["JIT_OPTIONS", "RHS_SIGNATURE", "bdf_solve_ivp", "bdf_steady_state"]

# Options for every numba function of the solver. ``fastmath`` is deliberately off: the
# integrator relies on NaN/Inf semantics (``np.isfinite`` checks in the Newton iteration,
# ``inf`` sentinels) to reject steps and report failures, which ``nnan``/``ninf`` would remove.
JIT_OPTIONS = {"cache": True, "nogil": True}

RHS_SIGNATURE = types.float64[::1](types.float64, types.float64[::1], types.float64[::1])
_RHS = types.FunctionType(RHS_SIGNATURE)

# Status codes returned by the integrators.
SUCCESS = 0
STEP_SIZE_TOO_SMALL = -1
TIMEOUT = -2

MESSAGES = {
    SUCCESS: "The solver successfully reached the end of the integration interval.",
    STEP_SIZE_TOO_SMALL: "Required step size is less than spacing between numbers.",
    TIMEOUT: "The maximum waiting time was exceeded before reaching a steady state.",
}

EPS = np.finfo(np.float64).eps

MAX_ORDER = 5
NEWTON_MAXITER = 4
MIN_FACTOR = 0.2
MAX_FACTOR = 10.0

NUM_JAC_DIFF_REJECT = EPS**0.875
NUM_JAC_DIFF_SMALL = EPS**0.75
NUM_JAC_DIFF_BIG = EPS**0.25
NUM_JAC_MIN_FACTOR = 1e3 * EPS
NUM_JAC_FACTOR_INCREASE = 10.0
NUM_JAC_FACTOR_DECREASE = 0.1

_KAPPA = np.array([0, -0.1850, -1 / 9, -0.0823, -0.0415, 0])
_GAMMA = np.hstack((0, np.cumsum(1 / np.arange(1, MAX_ORDER + 1))))
_ALPHA = (1 - _KAPPA) * _GAMMA
_ERROR_CONST = _KAPPA * _GAMMA + 1 / np.arange(1, MAX_ORDER + 2)

# Indices of the evaluation counters.
_NFEV, _NJEV, _NLU = 0, 1, 2

# Reading the wall clock needs the GIL (object mode), so code that does it keeps the GIL.
_JIT_OPTIONS_WITH_GIL = {**JIT_OPTIONS, "nogil": False}


@njit(**_JIT_OPTIONS_WITH_GIL)
def _now():
    with objmode(t="float64"):
        t = time.perf_counter()
    return t


@njit(**JIT_OPTIONS)
def _scaled_rms(x, scale, coef):
    """RMS norm of ``coef * x / scale``."""
    s = 0.0
    for i in range(x.size):
        v = coef * x[i] / scale[i]
        s += v * v
    return np.sqrt(s / x.size)


@njit(**JIT_OPTIONS)
def _neg_pow(x, k):
    """``x ** (-1 / k)`` with the limits numpy gives for zero and infinity."""
    if x == 0.0:
        return np.inf
    if x == np.inf:
        return 0.0
    return x ** (-1.0 / k)


@njit(**JIT_OPTIONS)
def _abs_argmax(f_new, f):
    """Index and value of the largest ``|f_new - f|``; the first NaN wins, like ``np.argmax``."""
    best = 0
    best_val = abs(f_new[0] - f[0])
    if best_val != best_val:
        return best, best_val
    for i in range(1, f.size):
        v = abs(f_new[i] - f[i])
        if v != v:
            return i, v
        if v > best_val:
            best = i
            best_val = v
    return best, best_val


# ---------------------------------------------------------------------------
# Dense LU decomposition with partial pivoting (LAPACK getrf/getrs semantics)
# ---------------------------------------------------------------------------


@njit(**JIT_OPTIONS)
def _lu_factor(a, piv):
    n = a.shape[0]
    for k in range(n):
        p = k
        amax = abs(a[k, k])
        for i in range(k + 1, n):
            v = abs(a[i, k])
            if v > amax:
                amax = v
                p = i
        piv[k] = p
        if a[p, k] != 0.0:
            if p != k:
                for j in range(n):
                    tmp = a[k, j]
                    a[k, j] = a[p, j]
                    a[p, j] = tmp
            inv = 1.0 / a[k, k]
            for i in range(k + 1, n):
                a[i, k] *= inv
        for i in range(k + 1, n):
            lik = a[i, k]
            if lik != 0.0:
                for j in range(k + 1, n):
                    a[i, j] -= lik * a[k, j]


@njit(**JIT_OPTIONS)
def _lu_solve(lu, piv, b):
    """Solve ``A x = b`` in place, given the factorization from :func:`_lu_factor`."""
    n = b.size
    for k in range(n):
        p = piv[k]
        if p != k:
            tmp = b[k]
            b[k] = b[p]
            b[p] = tmp
    for i in range(n):
        s = b[i]
        for j in range(i):
            s -= lu[i, j] * b[j]
        b[i] = s
    for i in range(n - 1, -1, -1):
        s = b[i]
        for j in range(i + 1, n):
            s -= lu[i, j] * b[j]
        b[i] = s / lu[i, i]


# ---------------------------------------------------------------------------
# Helpers ported from scipy.integrate._ivp
# ---------------------------------------------------------------------------


@njit(**JIT_OPTIONS)
def _num_jac(rhs, p, t, y, f, threshold, factor, jac, y_work):
    """Dense finite-difference Jacobian (``scipy ... common.num_jac``).

    ``jac`` and ``factor`` are updated in place. Returns the number of RHS evaluations.
    """
    n = y.size
    nfev = 0
    y_scale = np.empty(n)
    h = np.empty(n)
    max_diff = np.empty(n)
    scale = np.empty(n)
    for i in range(n):
        f_sign = 1.0 if f[i] >= 0 else -1.0
        y_scale[i] = f_sign * max(threshold[i], abs(y[i]))
        h[i] = (y[i] + factor[i] * y_scale[i]) - y[i]
    for i in range(n):
        while h[i] == 0.0:
            factor[i] *= 10
            h[i] = (y[i] + factor[i] * y_scale[i]) - y[i]

    y_work[:] = y
    for j in range(n):
        y_work[j] = y[j] + h[j]
        f_new = rhs(t, y_work, p)
        nfev += 1
        for i in range(n):
            jac[i, j] = f_new[i] - f[i]
        max_ind, max_diff[j] = _abs_argmax(f_new, f)
        scale[j] = max(abs(f[max_ind]), abs(f_new[max_ind]))

        if max_diff[j] < NUM_JAC_DIFF_REJECT * scale[j]:
            new_factor = NUM_JAC_FACTOR_INCREASE * factor[j]
            h_new = (y[j] + new_factor * y_scale[j]) - y[j]
            y_work[j] = y[j] + h_new
            f_new = rhs(t, y_work, p)
            nfev += 1
            max_ind, max_diff_new = _abs_argmax(f_new, f)
            scale_new = max(abs(f[max_ind]), abs(f_new[max_ind]))
            if max_diff[j] * scale_new < max_diff_new * scale[j]:
                factor[j] = new_factor
                h[j] = h_new
                for i in range(n):
                    jac[i, j] = f_new[i] - f[i]
                scale[j] = scale_new
                max_diff[j] = max_diff_new
        y_work[j] = y[j]

        for i in range(n):
            jac[i, j] /= h[j]

        if max_diff[j] < NUM_JAC_DIFF_SMALL * scale[j]:
            factor[j] *= NUM_JAC_FACTOR_INCREASE
        elif max_diff[j] > NUM_JAC_DIFF_BIG * scale[j]:
            factor[j] *= NUM_JAC_FACTOR_DECREASE
        factor[j] = max(factor[j], NUM_JAC_MIN_FACTOR)
    return nfev


@njit(**JIT_OPTIONS)
def _select_initial_step(rhs, p, t0, y0, t_bound, max_step, f0, direction, rtol, atol):
    """Empirical initial step (``scipy ... common.select_initial_step`` with order 1)."""
    n = y0.size
    interval_length = abs(t_bound - t0)
    if interval_length == 0.0:
        return 0.0
    scale = np.empty(n)
    for i in range(n):
        scale[i] = atol[i] + abs(y0[i]) * rtol
    d0 = _scaled_rms(y0, scale, 1.0)
    d1 = _scaled_rms(f0, scale, 1.0)
    if d0 < 1e-5 or d1 < 1e-5:
        h0 = 1e-6
    else:
        h0 = 0.01 * d0 / d1
    h0 = min(h0, interval_length)
    y1 = y0 + h0 * direction * f0
    f1 = rhs(t0 + h0 * direction, y1, p)
    d2 = _scaled_rms(f1 - f0, scale, 1.0) / h0
    if d1 <= 1e-15 and d2 <= 1e-15:
        h1 = max(1e-6, h0 * 1e-3)
    else:
        h1 = (0.01 / max(d1, d2)) ** 0.5
    return min(100 * h0, h1, interval_length, max_step)


@njit(**JIT_OPTIONS)
def _compute_r(order, factor):
    r = np.zeros((order + 1, order + 1))
    r[0, :] = 1.0
    for i in range(1, order + 1):
        for j in range(1, order + 1):
            r[i, j] = r[i - 1, j] * ((i - 1 - factor * j) / i)
    return r


@njit(**JIT_OPTIONS)
def _change_d(d, order, factor):
    """Change the differences array in place when the step size is changed."""
    r = _compute_r(order, factor)
    u = _compute_r(order, 1.0)
    ru = np.zeros((order + 1, order + 1))
    for i in range(order + 1):
        for j in range(order + 1):
            s = 0.0
            for k in range(order + 1):
                s += r[i, k] * u[k, j]
            ru[i, j] = s
    n = d.shape[1]
    new = np.zeros((order + 1, n))
    for i in range(order + 1):
        for k in range(order + 1):
            c = ru[k, i]
            for col in range(n):
                new[i, col] += c * d[k, col]
    d[: order + 1] = new


@njit(**JIT_OPTIONS)
def _solve_bdf_system(rhs, p, t_new, y_predict, c, psi, lu, piv, scale, tol, y, d, dy):
    """Newton iterations for the BDF algebraic system.

    ``y`` and ``d`` receive the solution and its correction. Returns ``(converged, n_iter, nfev)``.
    """
    n = y.size
    y[:] = y_predict
    d[:] = 0.0
    dy_norm_old = 0.0
    rate = 0.0
    has_old = False
    converged = False
    nfev = 0
    k = 0
    for k in range(NEWTON_MAXITER):
        f = rhs(t_new, y, p)
        nfev += 1
        if not np.all(np.isfinite(f)):
            break
        for i in range(n):
            dy[i] = c * f[i] - psi[i] - d[i]
        _lu_solve(lu, piv, dy)
        dy_norm = _scaled_rms(dy, scale, 1.0)

        if has_old:
            rate = dy_norm / dy_norm_old
            if rate >= 1 or rate ** (NEWTON_MAXITER - k) / (1 - rate) * dy_norm > tol:
                break

        for i in range(n):
            y[i] += dy[i]
            d[i] += dy[i]

        if dy_norm == 0 or (has_old and rate / (1 - rate) * dy_norm < tol):
            converged = True
            break

        dy_norm_old = dy_norm
        has_old = True
    return converged, k + 1, nfev


@njit(**JIT_OPTIONS)
def _bdf_step(
    rhs,
    p,
    t,
    y,
    t_bound,
    direction,
    max_step,
    rtol,
    atol,
    newton_tol,
    h_abs,
    order,
    n_equal_steps,
    lu_valid,
    D,
    J,
    LU,
    piv,
    jac_factor,
    work,
    counters,
):
    """One step of ``scipy.integrate.BDF._step_impl``.

    ``y``, ``D``, ``J``, ``LU``, ``piv``, ``jac_factor`` and ``counters`` are updated in place.
    Returns ``(success, t_new, h_abs, order, n_equal_steps, lu_valid)``.
    """
    n = y.size
    y_predict = work[0]
    scale = work[1]
    psi = work[2]
    y_new = work[3]
    d = work[4]
    dy = work[5]
    y_work = work[6]

    min_step = 10 * abs(np.nextafter(t, direction * np.inf) - t)
    if h_abs > max_step:
        _change_d(D, order, max_step / h_abs)
        h_abs = max_step
        n_equal_steps = 0
    elif h_abs < min_step:
        _change_d(D, order, min_step / h_abs)
        h_abs = min_step
        n_equal_steps = 0

    alpha = _ALPHA
    gamma = _GAMMA
    error_const = _ERROR_CONST

    current_jac = False
    n_iter = 0
    error_norm = 0.0
    t_new = t
    step_accepted = False
    while not step_accepted:
        if h_abs < min_step:
            return False, t, h_abs, order, n_equal_steps, lu_valid

        h = h_abs * direction
        t_new = t + h

        if direction * (t_new - t_bound) > 0:
            t_new = t_bound
            _change_d(D, order, abs(t_new - t) / h_abs)
            n_equal_steps = 0
            lu_valid = False

        h = t_new - t
        h_abs = abs(h)

        for i in range(n):
            s = 0.0
            for k in range(order + 1):
                s += D[k, i]
            y_predict[i] = s
            scale[i] = atol[i] + rtol * abs(s)
            s = 0.0
            for k in range(1, order + 1):
                s += D[k, i] * gamma[k]
            psi[i] = s / alpha[order]

        converged = False
        c = h / alpha[order]
        while not converged:
            if not lu_valid:
                for i in range(n):
                    for j in range(n):
                        LU[i, j] = -c * J[i, j]
                    LU[i, i] += 1.0
                _lu_factor(LU, piv)
                counters[_NLU] += 1
                lu_valid = True

            converged, n_iter, nfev = _solve_bdf_system(
                rhs, p, t_new, y_predict, c, psi, LU, piv, scale, newton_tol, y_new, d, dy
            )
            counters[_NFEV] += nfev

            if not converged:
                if current_jac:
                    break
                f = rhs(t_new, y_predict, p)
                counters[_NFEV] += 1
                counters[_NFEV] += _num_jac(
                    rhs, p, t_new, y_predict, f, atol, jac_factor, J, y_work
                )
                counters[_NJEV] += 1
                lu_valid = False
                current_jac = True

        if not converged:
            factor = 0.5
            h_abs *= factor
            _change_d(D, order, factor)
            n_equal_steps = 0
            lu_valid = False
            continue

        safety = 0.9 * (2 * NEWTON_MAXITER + 1) / (2 * NEWTON_MAXITER + n_iter)

        for i in range(n):
            scale[i] = atol[i] + rtol * abs(y_new[i])
        error_norm = _scaled_rms(d, scale, error_const[order])

        if error_norm > 1:
            factor = max(MIN_FACTOR, safety * error_norm ** (-1 / (order + 1)))
            h_abs *= factor
            _change_d(D, order, factor)
            n_equal_steps = 0
            # As we didn't have problems with convergence, we don't reset LU here.
        else:
            step_accepted = True

    n_equal_steps += 1
    y[:] = y_new

    # Update differences: D^{j + 1} y_n = D^{j} y_n - D^{j} y_{n - 1}.
    for i in range(n):
        D[order + 2, i] = d[i] - D[order + 1, i]
        D[order + 1, i] = d[i]
    for k in range(order, -1, -1):
        for i in range(n):
            D[k, i] += D[k + 1, i]

    if n_equal_steps < order + 1:
        return True, t_new, h_abs, order, n_equal_steps, lu_valid

    if order > 1:
        error_m_norm = _scaled_rms(D[order], scale, error_const[order - 1])
    else:
        error_m_norm = np.inf

    if order < MAX_ORDER:
        error_p_norm = _scaled_rms(D[order + 2], scale, error_const[order + 1])
    else:
        error_p_norm = np.inf

    f_m = _neg_pow(error_m_norm, order)
    f_0 = _neg_pow(error_norm, order + 1)
    f_p = _neg_pow(error_p_norm, order + 2)
    # np.argmax picks the first maximum.
    delta_order = -1
    max_factor = f_m
    if f_0 > max_factor:
        delta_order = 0
        max_factor = f_0
    if f_p > max_factor:
        delta_order = 1
        max_factor = f_p
    order += delta_order

    factor = min(MAX_FACTOR, safety * max_factor)
    h_abs *= factor
    _change_d(D, order, factor)
    n_equal_steps = 0
    lu_valid = False

    return True, t_new, h_abs, order, n_equal_steps, lu_valid


@njit(**JIT_OPTIONS)
def _dense_output(t, h, order, D, t_eval, out, col):
    """Write ``y(t_eval)`` of the current BDF interpolant into ``out[:, col]``."""
    n = D.shape[1]
    x = np.empty(order)
    pk = 1.0
    for k in range(order):
        pk *= (t_eval - (t - h * k)) / (h * (1 + k))
        x[k] = pk
    for i in range(n):
        s = 0.0
        for k in range(order):
            s += D[k + 1, i] * x[k]
        out[i, col] = s + D[0, i]


@njit(**JIT_OPTIONS)
def _initialize(rhs, p, t0, y0, t_bound, direction, max_step, first_step, rtol, atol, counters):
    """Equivalent of ``BDF.__init__``. Returns ``(D, J, jac_factor, h_abs, newton_tol)``."""
    n = y0.size
    f = rhs(t0, y0, p)
    counters[_NFEV] += 1
    if first_step > 0:
        h_abs = first_step
    else:
        h_abs = _select_initial_step(rhs, p, t0, y0, t_bound, max_step, f, direction, rtol, atol)
        counters[_NFEV] += 1
    newton_tol = max(10 * EPS / rtol, min(0.03, rtol**0.5))

    J = np.empty((n, n))
    jac_factor = np.full(n, EPS**0.5)
    f_jac = rhs(t0, y0, p)
    counters[_NFEV] += 1
    counters[_NFEV] += _num_jac(rhs, p, t0, y0, f_jac, atol, jac_factor, J, y0.copy())
    counters[_NJEV] += 1

    D = np.zeros((MAX_ORDER + 3, n))
    for i in range(n):
        D[0, i] = y0[i]
        D[1, i] = f[i] * h_abs * direction
    return D, J, jac_factor, h_abs, newton_tol


@njit(
    types.Tuple((types.int64, types.float64[:, ::1], types.int64[::1]))(
        _RHS,
        types.float64[::1],
        types.float64[::1],
        types.float64[::1],
        types.float64,
        types.float64[::1],
        types.float64,
        types.float64,
    ),
    **JIT_OPTIONS,
)
def bdf_solve_ivp(rhs, y0, p, t_eval, rtol, atol, max_step, first_step):
    """
    Integrate ``dy/dt = rhs(t, y, p)`` from ``t_eval[0]`` to ``t_eval[-1]``.

    Equivalent to ``solve_ivp(fun, (t_eval[0], t_eval[-1]), y0, method="BDF",
    t_eval=t_eval, rtol=rtol, atol=atol, max_step=max_step, first_step=first_step)``.
    ``t_eval`` must be strictly monotonic; ``first_step <= 0`` selects it automatically.

    Returns
    -------
    status : int
        0 on success, -1 if the step size became too small.
    y : ndarray, shape (n, len(t_eval))
        Solution at ``t_eval``; only valid if ``status == 0``.
    counters : ndarray
        Number of RHS evaluations, Jacobian evaluations and LU decompositions.
    """
    n = y0.size
    n_t = t_eval.size
    counters = np.zeros(3, dtype=np.int64)
    out = np.empty((n, n_t))
    t0 = t_eval[0]
    t_bound = t_eval[n_t - 1]
    if t0 == t_bound or n == 0:
        for i in range(n):
            out[i, 0] = y0[i]
        return SUCCESS, out, counters
    direction = 1.0 if t_bound > t0 else -1.0

    y = y0.copy()
    D, J, jac_factor, h_abs, newton_tol = _initialize(
        rhs, p, t0, y, t_bound, direction, max_step, first_step, rtol, atol, counters
    )
    LU = np.empty((n, n))
    piv = np.zeros(n, dtype=np.int64)
    work = np.empty((7, n))
    order = 1
    n_equal_steps = 0
    lu_valid = False

    t = t0
    i_eval = 0
    while True:
        success, t, h_abs, order, n_equal_steps, lu_valid = _bdf_step(
            rhs,
            p,
            t,
            y,
            t_bound,
            direction,
            max_step,
            rtol,
            atol,
            newton_tol,
            h_abs,
            order,
            n_equal_steps,
            lu_valid,
            D,
            J,
            LU,
            piv,
            jac_factor,
            work,
            counters,
        )
        if not success:
            return STEP_SIZE_TOO_SMALL, out, counters
        h = h_abs * direction
        while i_eval < n_t and direction * (t_eval[i_eval] - t) <= 0:
            _dense_output(t, h, order, D, t_eval[i_eval], out, i_eval)
            i_eval += 1
        if direction * (t - t_bound) >= 0:
            return SUCCESS, out, counters


@njit(
    types.Tuple((types.int64, types.float64[::1], types.int64[::1]))(
        _RHS,
        types.float64[::1],
        types.float64[::1],
        types.float64,
        types.float64,
        types.float64[::1],
        types.float64,
        types.float64,
        types.float64,
        types.float64,
        types.float64,
    ),
    **_JIT_OPTIONS_WITH_GIL,
)
def bdf_steady_state(
    rhs, y0, p, dt, rtol, atol, max_step, first_step, ss_rtol, ss_atol, maximum_wait_time
):
    """
    Integrate from ``t = 0`` until two states ``dt`` apart satisfy
    ``np.allclose(y(t + dt), y(t), rtol=ss_rtol, atol=ss_atol)``.

    Returns
    -------
    status : int
        0 on success, -1 if the step size became too small,
        -2 if ``maximum_wait_time`` seconds elapsed first.
    y : ndarray
        The steady state; only valid if ``status == 0``.
    counters : ndarray
        Number of RHS evaluations, Jacobian evaluations and LU decompositions.
    """
    n = y0.size
    counters = np.zeros(3, dtype=np.int64)
    start = _now()
    t0 = 0.0
    t_bound = np.inf
    direction = 1.0

    y = y0.copy()
    D, J, jac_factor, h_abs, newton_tol = _initialize(
        rhs, p, t0, y, t_bound, direction, max_step, first_step, rtol, atol, counters
    )
    LU = np.empty((n, n))
    piv = np.zeros(n, dtype=np.int64)
    work = np.empty((7, n))
    order = 1
    n_equal_steps = 0
    lu_valid = False

    y_prev = y0.copy()
    out = np.empty((n, 1))
    t_check = t0 + dt
    t = t0
    while True:
        success, t, h_abs, order, n_equal_steps, lu_valid = _bdf_step(
            rhs,
            p,
            t,
            y,
            t_bound,
            direction,
            max_step,
            rtol,
            atol,
            newton_tol,
            h_abs,
            order,
            n_equal_steps,
            lu_valid,
            D,
            J,
            LU,
            piv,
            jac_factor,
            work,
            counters,
        )
        if not success:
            return STEP_SIZE_TOO_SMALL, y_prev, counters
        if _now() - start > maximum_wait_time:
            return TIMEOUT, y_prev, counters
        h = h_abs * direction
        while t_check <= t:
            _dense_output(t, h, order, D, t_check, out, 0)
            converged = True
            for i in range(n):
                diff = abs(out[i, 0] - y_prev[i])
                if not diff <= ss_atol + ss_rtol * abs(y_prev[i]):
                    converged = False
                    break
            for i in range(n):
                y_prev[i] = out[i, 0]
            if converged:
                return SUCCESS, y_prev, counters
            t_check += dt
