"""
Numba implementation of LSODA, the default integrator of biomass.

LSODA (Hindmarsh and Petzold, ODEPACK) integrates with Adams methods (orders 1-12) while the
problem is non-stiff, and switches to BDF methods (orders 1-5) with a dense finite-difference
Jacobian while it is stiff. This module ports the C++ translation of LSODA in numbalsoda,
routine by routine against the Fortran original, so that the whole integration runs as
compiled code. It departs from that C++ code where the C++ differs from ODEPACK:

* the LU factorization pivots on the largest entry (the C++ compares pivot candidates after
  truncating them to integers),
* the number of corrector convergence failures is counted, so a step fails after ``MXNCF``
  of them (the C++ increments a pointer instead),
* cutting a step so as not to pass ``tcrit`` keeps a pending method switch (``JSTART = -1``).

It also fails in two cases where scipy's LSODA can step forever:

* ODEPACK only warns when the step size is too small to change ``t`` (``t + h == t``) and
  steps on. Called one step at a time, as ``solve_ivp`` calls it, ``MXSTEP`` never stops it,
  and it can step without moving ``t`` (for instance when the solution blows up in finite
  time). :func:`lsoda_solve_ivp` fails after ``MXHNIL`` such steps instead, as scipy's BDF
  does.
* The error norms ignore NaN, so steps keep being accepted once the solution is NaN or
  infinite. Both drivers fail as soon as it is.

Two drivers reproduce the two ways biomass calls scipy's LSODA:

* :func:`lsoda_solve_ivp` is ``scipy.integrate.solve_ivp(method="LSODA", t_eval=...)``:
  single steps that never pass the end of the interval (``ITASK = 5``), with the output
  interpolated as ``scipy.integrate._ivp.lsoda.LsodaDenseOutput`` does.
* :func:`lsoda_steady_state` is ``scipy.integrate.ode`` with the "lsoda" integrator called
  with ``integrate(t + dt)`` until the state stops changing (``ITASK = 1``).

The right-hand side is a numba function compiled with :data:`~.common.RHS_SIGNATURE`; it
writes the derivatives into work arrays of the integrator (``savf``, and ``acor`` for the
Jacobian), as in ODEPACK.

Array indices of the method coefficients and of the Nordsieck array ``yh`` start at 1, as in
ODEPACK (index 0 is unused), so that orders and array indices are the same numbers.
Component indices start at 0.

This port follows LSODA.cpp from numbalsoda, which is distributed under the MIT License:

    Copyright (c) 2021 Nicholas Wogan
    (LSODA.cpp: Dilawar Singh, from lsoda.c by Heng Li, both under the MIT/X11 License)

    Permission is hereby granted, free of charge, to any person obtaining a copy
    of this software and associated documentation files (the "Software"), to deal
    in the Software without restriction, including without limitation the rights
    to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
    copies of the Software, and to permit persons to whom the Software is
    furnished to do so, subject to the following conditions:

    The above copyright notice and this permission notice shall be included in all
    copies or substantial portions of the Software.

    THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
    IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
    FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
    AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
    LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
    OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
    SOFTWARE.
"""

import math

import numpy as np
from numba import njit, types

from .common import (
    CONVERGENCE_FAILED,
    EPS,
    ERROR_TEST_FAILED,
    ILLEGAL_INPUT,
    JIT_OPTIONS,
    JIT_OPTIONS_WITH_GIL,
    NOT_FINITE,
    RHS_TYPE,
    STEP_SIZE_TOO_SMALL,
    SUCCESS,
    TIMEOUT,
    TOO_MANY_STEPS,
    TOO_MUCH_ACCURACY,
    now,
)

__all__ = ["lsoda_solve_ivp", "lsoda_steady_state"]

ETA = EPS
SQRTETA = math.sqrt(EPS)

# Maximum orders of the Adams (non-stiff) and BDF (stiff) methods; scipy's defaults.
MXORDN = 12
MXORDS = 5
# Fixed LSODA parameters.
CCMAX = 0.3  # relative change in h * el[1] that forces a new Jacobian
MAXCOR = 3  # maximum number of corrector iterations
MSBP = 20  # maximum number of steps between Jacobian evaluations
MXNCF = 10  # maximum number of convergence failures in one step
MXHNIL = 10  # maximum number of steps with t + h == t (ODEPACK's warning limit)
RATIO = 5.0  # step size advantage needed to switch to BDF
# Stability limits of the Adams methods (h times the Lipschitz constant), by order.
SM1 = np.array([0.0, 0.5, 0.575, 0.55, 0.45, 0.35, 0.25, 0.2, 0.15, 0.1, 0.075, 0.05, 0.025])

# Integer state ``iw``, named after the ODEPACK variables.
_NQ = 0  # order of the method for the next step
_L = 1  # NQ + 1
_NQU = 2  # order of the last successful step
_NST = 3  # number of steps
_NFE = 4  # number of RHS evaluations
_NJE = 5  # number of Jacobian evaluations (and LU decompositions)
_JSTART = 6  # how the next step starts: 0 first, 1 continue, -1/-2 after changes
_KFLAG = 7  # result of the last step: 0 success, -1 error test, -2 convergence failure
_IALTH = 8  # steps left before the next step size / order change is considered
_IPUP = 9  # > 0 forces a new Jacobian
_LMAX = 10  # MAXORD + 1
_NSLP = 11  # step number of the last Jacobian evaluation
_MITER = 12  # corrector iteration: 0 functional (Adams), 2 chord with full Jacobian (BDF)
_METH = 13  # method of the next step: 1 Adams, 2 BDF
_MUSED = 14  # method of the last successful step
_ICOUNT = 15  # steps left before the next method switch test
_IRFLAG = 16  # 1 if the last step size was limited by Adams stability
_MAXORD = 17  # maximum order of the current method
_JCUR = 18  # 1 if the Jacobian is current
_IERPJ = 19  # 1 if the iteration matrix is singular
_N_INT = 20

# Real state ``rw``.
_H = 0  # step size of the next step
_HOLD = 1  # step size before the last change
_HU = 2  # step size of the last successful step
_HMIN = 3
_HMXI = 4  # 1 / max_step (0 for no limit)
_RC = 5  # ratio of h * el[1] to its value at the last Jacobian evaluation
_TN = 6  # current time
_PDNORM = 7  # norm of the Jacobian
_CONIT = 8
_CRATE = 9  # estimated convergence rate of the corrector
_RMAX = 10  # maximum factor of a step size increase
_EL0 = 11  # el[1] at the last Jacobian evaluation
_PDEST = 12  # Lipschitz constant estimate of the current step
_PDLAST = 13  # last nonzero Lipschitz constant estimate
_N_REAL = 14


@njit(**JIT_OPTIONS)
def _allocate(n):
    """Integrator state: scalars and work arrays, as a tuple passed to every routine.

    Routines that need only some of the arrays take them by index (``s[0]``, ...): numba
    cannot compile star-unpacking such as ``iw, rw, *_ = s``.
    """
    iw = np.zeros(_N_INT, dtype=np.int64)
    rw = np.zeros(_N_REAL)
    yh = np.zeros((MXORDN + 2, n))  # Nordsieck array: yh[j] is column j = 1, ..., MXORDN + 1
    wm = np.zeros((n, n))  # iteration matrix, column-major: wm[j, i] = P[i, j]
    ewt = np.zeros(n)  # reciprocal error weights
    savf = np.zeros(n)
    acor = np.zeros(n)  # accumulated corrections
    ipvt = np.zeros(n, dtype=np.int64)
    y = np.zeros(n)
    el = np.zeros(MXORDN + 2)
    elco = np.zeros((MXORDN + 1, MXORDN + 2))
    tesco = np.zeros((MXORDN + 1, 4))
    cm1 = np.zeros(MXORDN + 1)
    cm2 = np.zeros(MXORDS + 1)
    return iw, rw, yh, wm, ewt, savf, acor, ipvt, y, el, elco, tesco, cm1, cm2


@njit(**JIT_OPTIONS)
def _counters(iw):
    """Number of RHS evaluations, Jacobian evaluations and LU decompositions."""
    counters = np.empty(3, dtype=np.int64)
    counters[0] = iw[_NFE]
    counters[1] = iw[_NJE]
    counters[2] = iw[_NJE]
    return counters


@njit(**JIT_OPTIONS)
def _finite(s):
    """Whether the current solution (``yh[1]``) is finite."""
    yh = s[2]
    for i in range(yh.shape[1]):
        if not np.isfinite(yh[1, i]):
            return False
    return True


@njit(**JIT_OPTIONS)
def _vmnorm(v, w):
    """Weighted max-norm ``max(|v[i]| * w[i])``."""
    vm = 0.0
    for i in range(v.size):
        x = abs(v[i]) * w[i]
        if x > vm:
            vm = x
    return vm


@njit(**JIT_OPTIONS)
def _fnorm(a, w):
    """Matrix norm consistent with :func:`_vmnorm`, of the column-major matrix ``a``."""
    n = w.size
    an = 0.0
    for i in range(n):
        total = 0.0
        for j in range(n):
            total += abs(a[j, i]) / w[j]
        x = total * w[i]
        if x > an:
            an = x
    return an


@njit(**JIT_OPTIONS)
def _ewset(rtol, atol, ycur, ewt):
    for i in range(ewt.size):
        ewt[i] = rtol * abs(ycur[i]) + atol[i]


@njit(**JIT_OPTIONS)
def _invert_weights(ewt):
    """Replace the error weights by their reciprocals; ``False`` if one is not positive."""
    for i in range(ewt.size):
        if ewt[i] <= 0.0:
            return False
        ewt[i] = 1.0 / ewt[i]
    return True


@njit(**JIT_OPTIONS)
def _dgefa(a, ipvt):
    """LINPACK DGEFA: LU factorization with partial pivoting of the column-major ``a``.

    Returns 0, or ``k + 1`` if the pivot of column ``k`` is zero.
    """
    n = ipvt.size
    info = 0
    for k in range(n - 1):
        col = a[k]
        pivot = k
        amax = abs(col[k])
        for i in range(k + 1, n):
            if abs(col[i]) > amax:
                amax = abs(col[i])
                pivot = i
        ipvt[k] = pivot
        if col[pivot] == 0.0:
            info = k + 1
            continue
        if pivot != k:
            t = col[pivot]
            col[pivot] = col[k]
            col[k] = t
        t = -1.0 / col[k]
        for i in range(k + 1, n):
            col[i] *= t
        for j in range(k + 1, n):
            colj = a[j]
            t = colj[pivot]
            if pivot != k:
                colj[pivot] = colj[k]
                colj[k] = t
            if t != 0.0:
                for i in range(k + 1, n):
                    colj[i] += t * col[i]
    ipvt[n - 1] = n - 1
    if a[n - 1, n - 1] == 0.0:
        info = n
    return info


@njit(**JIT_OPTIONS)
def _dgesl(a, ipvt, b):
    """LINPACK DGESL: solve ``A x = b`` in place, with ``a`` factorized by :func:`_dgefa`."""
    n = ipvt.size
    for k in range(n - 1):
        pivot = ipvt[k]
        t = b[pivot]
        if pivot != k:
            b[pivot] = b[k]
            b[k] = t
        if t != 0.0:
            col = a[k]
            for i in range(k + 1, n):
                b[i] += t * col[i]
    for k in range(n - 1, -1, -1):
        col = a[k]
        b[k] /= col[k]
        t = -b[k]
        if t != 0.0:
            for i in range(k):
                b[i] += t * col[i]


@njit(**JIT_OPTIONS)
def _cfode(meth, elco, tesco):
    """Method coefficients for all orders: Adams if ``meth == 1``, BDF if ``meth == 2``."""
    pc = np.zeros(MXORDN + 1)
    if meth == 1:
        elco[1, 1] = 1.0
        elco[1, 2] = 1.0
        tesco[1, 1] = 0.0
        tesco[1, 2] = 2.0
        tesco[2, 1] = 1.0
        tesco[MXORDN, 3] = 0.0
        pc[1] = 1.0
        rqfac = 1.0
        for nq in range(2, MXORDN + 1):
            # pc holds the coefficients of p(x) = (x + 1) (x + 2) ... (x + nq - 1).
            rq1fac = rqfac
            rqfac = rqfac / nq
            nqm1 = nq - 1
            fnqm1 = float(nqm1)
            nqp1 = nq + 1
            pc[nq] = 0.0
            for i in range(nq, 1, -1):
                pc[i] = pc[i - 1] + fnqm1 * pc[i]
            pc[1] = fnqm1 * pc[1]
            # Integrals of p(x) and x p(x) from -1 to 0.
            pint = pc[1]
            xpin = pc[1] / 2.0
            tsign = 1.0
            for i in range(2, nq + 1):
                tsign = -tsign
                pint += tsign * pc[i] / i
                xpin += tsign * pc[i] / (i + 1)
            elco[nq, 1] = pint * rq1fac
            elco[nq, 2] = 1.0
            for i in range(2, nq + 1):
                elco[nq, i + 1] = rq1fac * pc[i] / i
            agamq = rqfac * xpin
            ragq = 1.0 / agamq
            tesco[nq, 2] = ragq
            if nq < MXORDN:
                tesco[nqp1, 1] = ragq * rqfac / nqp1
            tesco[nqm1, 3] = ragq
        return
    pc[1] = 1.0
    rq1fac = 1.0
    for nq in range(1, MXORDS + 1):
        # pc holds the coefficients of p(x) = (x + 1) (x + 2) ... (x + nq).
        fnq = float(nq)
        nqp1 = nq + 1
        pc[nqp1] = 0.0
        for i in range(nq + 1, 1, -1):
            pc[i] = pc[i - 1] + fnq * pc[i]
        pc[1] *= fnq
        for i in range(1, nqp1 + 1):
            elco[nq, i] = pc[i] / pc[2]
        elco[nq, 2] = 1.0
        tesco[nq, 1] = rq1fac
        tesco[nq, 2] = nqp1 / elco[nq, 1]
        tesco[nq, 3] = (nq + 2) / elco[nq, 1]
        rq1fac /= fnq


@njit(**JIT_OPTIONS)
def _resetcoeff(s):
    """Load ``el`` for the current order and update the related constants."""
    iw, rw, yh, wm, ewt, savf, acor, ipvt, y, el, elco, tesco, cm1, cm2 = s
    nq = iw[_NQ]
    for i in range(1, iw[_L] + 1):
        el[i] = elco[nq, i]
    rw[_RC] = rw[_RC] * el[1] / rw[_EL0]
    rw[_EL0] = el[1]
    rw[_CONIT] = 0.5 / (nq + 2)


@njit(**JIT_OPTIONS)
def _scaleh(rh, pdh, s):
    """Change the step size by the factor ``rh`` (bounded) and rescale ``yh``.

    Returns the factor applied and ``pdh``.
    """
    iw, rw, yh, wm, ewt, savf, acor, ipvt, y, el, elco, tesco, cm1, cm2 = s
    rh = min(rh, rw[_RMAX])
    rh = rh / max(1.0, abs(rw[_H]) * rw[_HMXI] * rh)
    # For Adams, also keep the step size inside the stability region.
    if iw[_METH] == 1:
        iw[_IRFLAG] = 0
        pdh = max(abs(rw[_H]) * rw[_PDLAST], 0.000001)
        if rh * pdh * 1.00001 >= SM1[iw[_NQ]]:
            rh = SM1[iw[_NQ]] / pdh
            iw[_IRFLAG] = 1
    n = yh.shape[1]
    r = 1.0
    for j in range(2, iw[_L] + 1):
        r *= rh
        for i in range(n):
            yh[j, i] *= r
    rw[_H] *= rh
    rw[_RC] *= rh
    iw[_IALTH] = iw[_L]
    return rh, pdh


@njit(**JIT_OPTIONS)
def _predict(nq, yh):
    """Multiply ``yh`` by the Pascal triangle matrix (prediction)."""
    n = yh.shape[1]
    for j in range(nq, 0, -1):
        for i1 in range(j, nq + 1):
            for i in range(n):
                yh[i1, i] += yh[i1 + 1, i]


@njit(**JIT_OPTIONS)
def _retract(nq, yh):
    """Undo :func:`_predict`."""
    n = yh.shape[1]
    for j in range(nq, 0, -1):
        for i1 in range(j, nq + 1):
            for i in range(n):
                yh[i1, i] -= yh[i1 + 1, i]


@njit(**JIT_OPTIONS)
def _prja(rhs, p, s):
    """Evaluate the Jacobian by finite differences and LU-factorize ``P = I - h el[1] J``."""
    iw, rw, yh, wm, ewt, savf, acor, ipvt, y, el, elco, tesco, cm1, cm2 = s
    n = y.size
    iw[_NJE] += 1
    iw[_IERPJ] = 0
    iw[_JCUR] = 1
    h = rw[_H]
    tn = rw[_TN]
    hl0 = h * rw[_EL0]
    fac = _vmnorm(savf, ewt)
    r0 = 1000.0 * abs(h) * ETA * n * fac
    if r0 == 0.0:
        r0 = 1.0
    # As in ODEPACK, acor holds f(t, y + r e_j) (FTEM); the corrector resets it afterwards.
    for j in range(n):
        yj = y[j]
        r = max(SQRTETA * abs(yj), r0 / ewt[j])
        y[j] += r
        fac = -hl0 / r
        rhs(tn, y, p, acor)
        col = wm[j]
        for i in range(n):
            col[i] = (acor[i] - savf[i]) * fac
        y[j] = yj
    iw[_NFE] += n
    rw[_PDNORM] = _fnorm(wm, ewt) / abs(hl0)
    for i in range(n):
        wm[i, i] += 1.0
    if _dgefa(wm, ipvt) != 0:
        iw[_IERPJ] = 1


@njit(**JIT_OPTIONS)
def _corfailure(s, told, ncf, rh):
    """Corrector failure: retract the step. Returns ``(corflag, ncf, rh)``."""
    iw, rw, yh, wm, ewt, savf, acor, ipvt, y, el, elco, tesco, cm1, cm2 = s
    ncf += 1
    rw[_RMAX] = 2.0
    rw[_TN] = told
    _retract(iw[_NQ], yh)
    if abs(rw[_H]) <= rw[_HMIN] * 1.00001 or ncf == MXNCF:
        return 2, ncf, rh
    iw[_IPUP] = iw[_MITER]
    return 1, ncf, 0.25


@njit(**JIT_OPTIONS)
def _correction(rhs, p, s, pnorm, delp, told, ncf, rh):
    """Corrector iteration of one step.

    Returns ``(corflag, del, delp, ncf, rh, m)`` where ``corflag`` is 0 if the corrector
    converged, 1 if the step must be retried with the step size scaled by ``rh``, and 2 if
    the step failed.
    """
    iw, rw, yh, wm, ewt, savf, acor, ipvt, y, el, elco, tesco, cm1, cm2 = s
    n = y.size
    tn = rw[_TN]
    m = 0
    rate = 0.0
    dl = 0.0
    for i in range(n):
        y[i] = yh[1, i]
    rhs(tn, y, p, savf)
    iw[_NFE] += 1
    while True:
        if m == 0:
            if iw[_IPUP] > 0:
                _prja(rhs, p, s)
                iw[_IPUP] = 0
                rw[_RC] = 1.0
                iw[_NSLP] = iw[_NST]
                rw[_CRATE] = 0.7
                if iw[_IERPJ] != 0:
                    corflag, ncf, rh = _corfailure(s, told, ncf, rh)
                    return corflag, dl, delp, ncf, rh, m
            for i in range(n):
                acor[i] = 0.0
        h = rw[_H]
        if iw[_MITER] == 0:
            # Functional iteration (Adams).
            for i in range(n):
                savf[i] = h * savf[i] - yh[2, i]
                y[i] = savf[i] - acor[i]
            dl = _vmnorm(y, ewt)
            for i in range(n):
                y[i] = yh[1, i] + el[1] * savf[i]
                acor[i] = savf[i]
        else:
            # Chord iteration with the LU-factorized iteration matrix (BDF).
            for i in range(n):
                y[i] = h * savf[i] - (yh[2, i] + acor[i])
            _dgesl(wm, ipvt, y)
            dl = _vmnorm(y, ewt)
            for i in range(n):
                acor[i] += y[i]
                y[i] = yh[1, i] + el[1] * acor[i]
        # Converged if the correction is at round-off level; otherwise estimate the
        # convergence rate (at least two iterations for Adams, to estimate the Lipschitz
        # constant).
        if dl <= 100.0 * pnorm * ETA:
            break
        if m != 0 or iw[_METH] != 1:
            if m != 0:
                rm = 1024.0
                if dl <= 1024.0 * delp:
                    rm = dl / delp
                rate = max(rate, rm)
                rw[_CRATE] = max(0.2 * rw[_CRATE], rm)
            dcon = dl * min(1.0, 1.5 * rw[_CRATE]) / (tesco[iw[_NQ], 2] * rw[_CONIT])
            if dcon <= 1.0:
                rw[_PDEST] = max(rw[_PDEST], rate / abs(h * el[1]))
                if rw[_PDEST] != 0.0:
                    rw[_PDLAST] = rw[_PDEST]
                break
        m += 1
        if m == MAXCOR or (m >= 2 and dl > 2.0 * delp):
            if iw[_MITER] == 0 or iw[_JCUR] == 1:
                corflag, ncf, rh = _corfailure(s, told, ncf, rh)
                return corflag, dl, delp, ncf, rh, m
            # Retry with a new Jacobian.
            iw[_IPUP] = iw[_MITER]
            m = 0
            rate = 0.0
            dl = 0.0
            for i in range(n):
                y[i] = yh[1, i]
            rhs(tn, y, p, savf)
            iw[_NFE] += 1
        else:
            delp = dl
            rhs(tn, y, p, savf)
            iw[_NFE] += 1
    return 0, dl, delp, ncf, rh, m


@njit(**JIT_OPTIONS)
def _methodswitch(dsm, pnorm, pdh, rh, s):
    """Consider switching between Adams and BDF. Returns ``(rh, pdh)``.

    A switch sets ``METH``, ``MITER``, ``NQ`` and ``L``; the caller detects it by
    ``METH != MUSED``. With ``MXORDN = 12`` and ``MXORDS = 5`` the order never has to be
    lowered on switching: Adams only switches at orders up to 5, and BDF orders are at
    most 5.
    """
    iw, rw, yh, wm, ewt, savf, acor, ipvt, y, el, elco, tesco, cm1, cm2 = s
    nq = iw[_NQ]
    h = rw[_H]
    exsm = 1.0 / iw[_L]
    if iw[_METH] == 1:
        # Adams: consider switching to BDF.
        if nq > 5:
            return rh, pdh
        if dsm <= 100.0 * pnorm * ETA or rw[_PDEST] == 0.0:
            # The estimates are polluted by round-off: switch only if the step size was
            # limited by stability, doubling it.
            if iw[_IRFLAG] == 0:
                return rh, pdh
            rh2 = 2.0
        else:
            rh1 = 1.0 / (1.2 * dsm**exsm + 0.0000012)
            rh1it = 2.0 * rh1
            pdh = rw[_PDLAST] * abs(h)
            if pdh * rh1 > 0.00001:
                rh1it = SM1[nq] / pdh
            rh1 = min(rh1, rh1it)
            dm2 = dsm * (cm1[nq] / cm2[nq])
            rh2 = 1.0 / (1.2 * dm2**exsm + 0.0000012)
            if rh2 < RATIO * rh1:
                return rh, pdh
        iw[_ICOUNT] = 20
        iw[_METH] = 2
        iw[_MITER] = 2
        rw[_PDLAST] = 0.0
        return rh2, pdh
    # BDF: consider switching to Adams.
    dm1 = dsm * (cm2[nq] / cm1[nq])
    rh1 = 1.0 / (1.2 * dm1**exsm + 0.0000012)
    rh1it = 2.0 * rh1
    pdh = rw[_PDNORM] * abs(h)
    if pdh * rh1 > 0.00001:
        rh1it = SM1[nq] / pdh
    rh1 = min(rh1, rh1it)
    rh2 = 1.0 / (1.2 * dsm**exsm + 0.0000012)
    if rh1 * RATIO < 5.0 * rh2:
        return rh, pdh
    alpha = max(0.001, rh1)
    dm1 *= alpha**exsm
    if dm1 <= 1000.0 * ETA * pnorm:
        return rh, pdh
    iw[_ICOUNT] = 20
    iw[_METH] = 1
    iw[_MITER] = 0
    rw[_PDLAST] = 0.0
    return rh1, pdh


@njit(**JIT_OPTIONS)
def _orderswitch(rhup, dsm, pdh, rh, s):
    """Choose the order and step size factor for the next (or a retried) step.

    Returns ``(orderflag, rh, pdh)``: 0 for no change, 1 to change the step size only,
    2 to change the order (already set in ``NQ`` and ``L``) and the step size.
    """
    iw, rw, yh, wm, ewt, savf, acor, ipvt, y, el, elco, tesco, cm1, cm2 = s
    nq = iw[_NQ]
    l = iw[_L]  # noqa: E741
    kflag = iw[_KFLAG]
    exsm = 1.0 / l
    rhsm = 1.0 / (1.2 * dsm**exsm + 0.0000012)
    rhdn = 0.0
    if nq != 1:
        ddn = _vmnorm(yh[l], ewt) / tesco[nq, 1]
        exdn = 1.0 / nq
        rhdn = 1.0 / (1.3 * ddn**exdn + 0.0000013)
    # For Adams, also limit the factors by the stability region.
    if iw[_METH] == 1:
        pdh = max(abs(rw[_H]) * rw[_PDLAST], 0.000001)
        if l < iw[_LMAX]:
            rhup = min(rhup, SM1[l] / pdh)
        rhsm = min(rhsm, SM1[nq] / pdh)
        if nq > 1:
            rhdn = min(rhdn, SM1[nq - 1] / pdh)
        rw[_PDEST] = 0.0
    if rhsm >= rhup:
        if rhsm >= rhdn:
            newq = nq
            rh = rhsm
        else:
            newq = nq - 1
            rh = rhdn
            if kflag < 0 and rh > 1.0:
                rh = 1.0
    elif rhup <= rhdn:
        newq = nq - 1
        rh = rhdn
        if kflag < 0 and rh > 1.0:
            rh = 1.0
    else:
        rh = rhup
        if rh >= 1.1:
            # Increase the order: one more scaled derivative from the last correction.
            r = el[l] / l
            iw[_NQ] = l
            iw[_L] = l + 1
            n = acor.size
            for i in range(n):
                yh[l + 1, i] = acor[i] * r
            return 2, rh, pdh
        iw[_IALTH] = 3
        return 0, rh, pdh
    # Skip changes below 10 %, unless the Adams step size is limited by stability.
    if iw[_METH] != 1 or rh * pdh * 1.00001 < SM1[newq]:
        if kflag == 0 and rh < 1.1:
            iw[_IALTH] = 3
            return 0, rh, pdh
    if kflag <= -2:
        rh = min(rh, 0.2)
    if newq == nq:
        return 1, rh, pdh
    iw[_NQ] = newq
    iw[_L] = newq + 1
    return 2, rh, pdh


@njit(**JIT_OPTIONS)
def _endstoda(s):
    iw, rw, yh, wm, ewt, savf, acor, ipvt, y, el, elco, tesco, cm1, cm2 = s
    r = 1.0 / tesco[iw[_NQU], 2]
    for i in range(acor.size):
        acor[i] *= r
    rw[_HOLD] = rw[_H]
    iw[_JSTART] = 1


@njit(**JIT_OPTIONS)
def _stoda(rhs, p, s):
    """STODA: one step of the integration, retried until it succeeds or fails (KFLAG)."""
    iw, rw, yh, wm, ewt, savf, acor, ipvt, y, el, elco, tesco, cm1, cm2 = s
    n = y.size
    iw[_KFLAG] = 0
    told = rw[_TN]
    ncf = 0
    iw[_IERPJ] = 0
    iw[_JCUR] = 0
    delp = 0.0
    rh = 0.0
    pdh = 0.0
    jstart = iw[_JSTART]
    if jstart == 0:
        # First step: order 1, and the coefficients of both methods.
        iw[_LMAX] = iw[_MAXORD] + 1
        iw[_NQ] = 1
        iw[_L] = 2
        iw[_IALTH] = 2
        rw[_RMAX] = 10000.0
        rw[_RC] = 0.0
        rw[_EL0] = 1.0
        rw[_CRATE] = 0.7
        rw[_HOLD] = rw[_H]
        iw[_NSLP] = 0
        iw[_IPUP] = iw[_MITER]
        iw[_ICOUNT] = 20
        iw[_IRFLAG] = 0
        rw[_PDEST] = 0.0
        rw[_PDLAST] = 0.0
        _cfode(2, elco, tesco)
        for i in range(1, MXORDS + 1):
            cm2[i] = tesco[i, 2] * elco[i, i + 1]
        _cfode(1, elco, tesco)
        for i in range(1, MXORDN + 1):
            cm1[i] = tesco[i, 2] * elco[i, i + 1]
        _resetcoeff(s)
    elif jstart == -1:
        # After a method switch: new coefficients, and a new Jacobian.
        iw[_IPUP] = iw[_MITER]
        iw[_LMAX] = iw[_MAXORD] + 1
        if iw[_IALTH] == 1:
            iw[_IALTH] = 2
        if iw[_METH] != iw[_MUSED]:
            _cfode(iw[_METH], elco, tesco)
            iw[_IALTH] = iw[_L]
            _resetcoeff(s)
        if rw[_H] != rw[_HOLD]:
            rh = rw[_H] / rw[_HOLD]
            rw[_H] = rw[_HOLD]
            rh, pdh = _scaleh(rh, pdh, s)
    elif jstart == -2:
        # The caller changed the step size.
        if rw[_H] != rw[_HOLD]:
            rh = rw[_H] / rw[_HOLD]
            rw[_H] = rw[_HOLD]
            rh, pdh = _scaleh(rh, pdh, s)

    while True:
        # Predict, then correct; retry with a smaller step while the corrector fails.
        while True:
            if abs(rw[_RC] - 1.0) > CCMAX:
                iw[_IPUP] = iw[_MITER]
            if iw[_NST] >= iw[_NSLP] + MSBP:
                iw[_IPUP] = iw[_MITER]
            rw[_TN] += rw[_H]
            _predict(iw[_NQ], yh)
            pnorm = _vmnorm(yh[1], ewt)
            corflag, dl, delp, ncf, rh, m = _correction(rhs, p, s, pnorm, delp, told, ncf, rh)
            if corflag == 0:
                break
            if corflag == 2:
                iw[_KFLAG] = -2
                rw[_HOLD] = rw[_H]
                iw[_JSTART] = 1
                return
            rh = max(rh, rw[_HMIN] / abs(rw[_H]))
            rh, pdh = _scaleh(rh, pdh, s)

        # The corrector converged: local error test.
        iw[_JCUR] = 0
        nq = iw[_NQ]
        if m == 0:
            dsm = dl / tesco[nq, 2]
        else:
            dsm = _vmnorm(acor, ewt) / tesco[nq, 2]

        if dsm <= 1.0:
            # Successful step: update yh, then consider a method switch, or a change of the
            # step size and order.
            iw[_KFLAG] = 0
            iw[_NST] += 1
            rw[_HU] = rw[_H]
            iw[_NQU] = nq
            iw[_MUSED] = iw[_METH]
            for j in range(1, iw[_L] + 1):
                r = el[j]
                for i in range(n):
                    yh[j, i] += r * acor[i]
            iw[_ICOUNT] -= 1
            if iw[_ICOUNT] < 0:
                rh, pdh = _methodswitch(dsm, pnorm, pdh, rh, s)
                if iw[_METH] != iw[_MUSED]:
                    rh = max(rh, rw[_HMIN] / abs(rw[_H]))
                    rh, pdh = _scaleh(rh, pdh, s)
                    rw[_RMAX] = 10.0
                    _endstoda(s)
                    return
            iw[_IALTH] -= 1
            if iw[_IALTH] == 0:
                rhup = 0.0
                l = iw[_L]  # noqa: E741
                lmax = iw[_LMAX]
                if l != lmax:
                    for i in range(n):
                        savf[i] = acor[i] - yh[lmax, i]
                    dup = _vmnorm(savf, ewt) / tesco[nq, 3]
                    exup = 1.0 / (l + 1)
                    rhup = 1.0 / (1.4 * dup**exup + 0.0000014)
                orderflag, rh, pdh = _orderswitch(rhup, dsm, pdh, rh, s)
                if orderflag == 0:
                    _endstoda(s)
                    return
                if orderflag == 2:
                    _resetcoeff(s)
                rh = max(rh, rw[_HMIN] / abs(rw[_H]))
                rh, pdh = _scaleh(rh, pdh, s)
                rw[_RMAX] = 10.0
                _endstoda(s)
                return
            if iw[_IALTH] > 1 or iw[_L] == iw[_LMAX]:
                _endstoda(s)
                return
            # Save the correction for a possible order increase at the next step.
            lmax = iw[_LMAX]
            for i in range(n):
                yh[lmax, i] = acor[i]
            _endstoda(s)
            return

        # The error test failed: restore yh and retry with a smaller step size (after two
        # or more failures, at most 0.2 times the step size).
        iw[_KFLAG] -= 1
        rw[_TN] = told
        _retract(iw[_NQ], yh)
        rw[_RMAX] = 2.0
        if abs(rw[_H]) <= rw[_HMIN] * 1.00001:
            iw[_KFLAG] = -1
            rw[_HOLD] = rw[_H]
            iw[_JSTART] = 1
            return
        if iw[_KFLAG] > -3:
            orderflag, rh, pdh = _orderswitch(0.0, dsm, pdh, rh, s)
            if orderflag == 0:
                rh = min(rh, 0.2)
            elif orderflag == 2:
                _resetcoeff(s)
            rh = max(rh, rw[_HMIN] / abs(rw[_H]))
            rh, pdh = _scaleh(rh, pdh, s)
            continue
        # Three or more failures: the derivatives in yh are assumed to be wrong. Restart at
        # order 1 from a new derivative, with the step size reduced 10-fold, until the step
        # succeeds, reaches HMIN, or fails ten times.
        if iw[_KFLAG] == -10:
            iw[_KFLAG] = -1
            rw[_HOLD] = rw[_H]
            iw[_JSTART] = 1
            return
        rh = max(rw[_HMIN] / abs(rw[_H]), 0.1)
        rw[_H] *= rh
        for i in range(n):
            y[i] = yh[1, i]
        rhs(rw[_TN], y, p, savf)
        iw[_NFE] += 1
        h = rw[_H]
        for i in range(n):
            yh[2, i] = h * savf[i]
        iw[_IPUP] = iw[_MITER]
        iw[_IALTH] = 5
        if iw[_NQ] != 1:
            iw[_NQ] = 1
            iw[_L] = 2
            _resetcoeff(s)


@njit(**JIT_OPTIONS)
def _start(rhs, p, s, t0, y0, tout, h0, rtol, atol, hmxi):
    """Initial call of LSODA (``ISTATE = 1``): load ``yh`` and choose the first step size.

    ``h0 = 0`` selects the first step size automatically, as for the interval
    ``[t0, tout]``. Returns a status code.
    """
    iw, rw, yh, ewt = s[0], s[1], s[2], s[4]
    f0 = s[5]  # savf, free until the first step
    n = y0.size
    rw[_HMXI] = hmxi
    rw[_HMIN] = 0.0
    rw[_TN] = t0
    iw[_MAXORD] = MXORDN
    iw[_JSTART] = 0
    iw[_NST] = 0
    iw[_NJE] = 0
    rw[_HU] = 0.0
    iw[_NQU] = 0
    iw[_MUSED] = 0
    iw[_MITER] = 0
    iw[_METH] = 1

    rhs(t0, y0, p, f0)
    iw[_NFE] = 1
    for i in range(n):
        yh[1, i] = y0[i]
        yh[2, i] = f0[i]

    iw[_NQ] = 1
    rw[_H] = 1.0
    _ewset(rtol, atol, y0, ewt)
    if not _invert_weights(ewt):
        return ILLEGAL_INPUT

    if h0 == 0.0:
        # h0 ** -2 = 1 / (tol w0 ** 2) + tol ||f(t0, y0)|| ** 2, with w0 = max(|t0|, |tout|)
        # and tol = rtol (or the largest atol / |y0| if rtol is 0), within [100 ETA, 1e-3].
        tdist = abs(tout - t0)
        w0 = max(abs(t0), abs(tout))
        if tdist < 2.0 * ETA * w0:
            return ILLEGAL_INPUT
        tol = rtol
        if tol <= 0.0:
            for i in range(n):
                ayi = abs(y0[i])
                if ayi != 0.0:
                    tol = max(tol, atol[i] / ayi)
        tol = max(tol, 100.0 * ETA)
        tol = min(tol, 0.001)
        total = _vmnorm(f0, ewt)
        total = 1.0 / (tol * w0 * w0) + tol * total * total
        h0 = 1.0 / math.sqrt(total)
        h0 = min(h0, tdist)
        if tout - t0 < 0.0:
            h0 = -h0
    rh = abs(h0) * hmxi
    if rh > 1.0:
        h0 /= rh
    rw[_H] = h0
    for i in range(n):
        yh[2, i] *= h0
    return SUCCESS


@njit(**JIT_OPTIONS)
def _step(rhs, p, s, rtol, atol):
    """One step of LSODA (blocks E and F of the driver). Returns a status code."""
    iw, yh, ewt = s[0], s[2], s[4]
    if iw[_NST] != 0:
        _ewset(rtol, atol, yh[1], ewt)
        if not _invert_weights(ewt):
            return ILLEGAL_INPUT
    if ETA * _vmnorm(yh[1], ewt) > 0.01:
        return TOO_MUCH_ACCURACY
    _stoda(rhs, p, s)
    if iw[_KFLAG] == -1:
        return ERROR_TEST_FAILED
    if iw[_KFLAG] == -2:
        return CONVERGENCE_FAILED
    if iw[_METH] != iw[_MUSED]:
        # A method switch was decided: the next step completes it.
        iw[_MAXORD] = MXORDS if iw[_METH] == 2 else MXORDN
        iw[_JSTART] = -1
    return SUCCESS


@njit(**JIT_OPTIONS)
def _dense_output(t, t_cur, s, out, col):
    """Write ``y(t)`` into ``out[:, col]``, as ``LsodaDenseOutput`` of scipy does.

    The interpolant is the Nordsieck array of the last step's order ``NQU``; if the order
    of the next step is lower, its last column has not been rescaled to the new step size.
    """
    iw, rw, yh = s[0], s[1], s[2]
    order = iw[_NQU]
    h = rw[_H]
    last = 1.0
    if iw[_NQ] < order:
        last = (h / rw[_HU]) ** order
    x = (t - t_cur) / h
    for i in range(yh.shape[1]):
        v = yh[order + 1, i] * last
        for j in range(order, 0, -1):
            v = yh[j, i] + x * v
        out[i, col] = v


@njit(**JIT_OPTIONS)
def _intdy(t, s, dky):
    """INTDY with ``k = 0``: ``y(t)`` from the Nordsieck array, for ``t`` in the last step."""
    iw, rw, yh = s[0], s[1], s[2]
    tn = rw[_TN]
    x = (t - tn) / rw[_H]
    nq = iw[_NQ]
    for i in range(dky.size):
        v = yh[nq + 1, i]
        for j in range(nq, 0, -1):
            v = yh[j, i] + x * v
        dky[i] = v


@njit(
    types.Tuple((types.int64, types.float64[:, ::1], types.int64[::1]))(
        RHS_TYPE,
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
def lsoda_solve_ivp(rhs, y0, p, t_eval, rtol, atol, max_step, first_step):
    """
    Integrate ``dy/dt = rhs(t, y, p)`` from ``t_eval[0]`` to ``t_eval[-1]``.

    Equivalent to ``solve_ivp(fun, (t_eval[0], t_eval[-1]), y0, method="LSODA",
    t_eval=t_eval, rtol=rtol, atol=atol, max_step=max_step, first_step=first_step)``.
    ``t_eval`` must be strictly monotonic; ``first_step <= 0`` selects it automatically.

    Returns
    -------
    status : int
        0 on success, or a negative error code of :mod:`.common`.
    y : ndarray, shape (n, len(t_eval))
        Solution at ``t_eval``; only valid if ``status == 0``.
    counters : ndarray
        Number of RHS evaluations, Jacobian evaluations and LU decompositions.
    """
    n = y0.size
    n_t = t_eval.size
    out = np.empty((n, n_t))
    t0 = t_eval[0]
    t_bound = t_eval[n_t - 1]
    if t0 == t_bound or n == 0:
        for j in range(n_t):
            for i in range(n):
                out[i, j] = y0[i]
        return SUCCESS, out, np.zeros(3, dtype=np.int64)
    direction = 1.0 if t_bound > t0 else -1.0

    s = _allocate(n)
    iw, rw = s[0], s[1]
    hmxi = 0.0 if max_step == np.inf else 1.0 / max_step
    # ITASK = 5: never step past tcrit = t_bound.
    tcrit = t_bound
    h0 = first_step * direction if first_step > 0 else 0.0
    if h0 != 0.0 and (t0 + h0 - tcrit) * h0 > 0.0:
        h0 = tcrit - t0
    status = _start(rhs, p, s, t0, y0, t_bound, h0, rtol, atol, hmxi)
    if status != SUCCESS:
        return status, out, _counters(iw)

    i_eval = 0
    nhnil = 0
    while True:
        if iw[_NST] != 0:
            # Shorten the next step if it would pass tcrit.
            tn = rw[_TN]
            h = rw[_H]
            if (tn + h * (1.0 + 4.0 * ETA) - tcrit) * h > 0.0:
                rw[_H] = (tcrit - tn) * (1.0 - 4.0 * ETA)
                if iw[_JSTART] >= 0:
                    iw[_JSTART] = -2
        # A step that cannot move t: see the module docstring.
        if rw[_TN] + rw[_H] == rw[_TN]:
            nhnil += 1
            if nhnil > MXHNIL:
                return STEP_SIZE_TOO_SMALL, out, _counters(iw)
        status = _step(rhs, p, s, rtol, atol)
        if status != SUCCESS:
            return status, out, _counters(iw)
        if not _finite(s):
            return NOT_FINITE, out, _counters(iw)
        tn = rw[_TN]
        t = tcrit if abs(tn - tcrit) <= 100.0 * ETA * (abs(tn) + abs(rw[_H])) else tn
        while i_eval < n_t and direction * (t_eval[i_eval] - t) <= 0:
            _dense_output(t_eval[i_eval], t, s, out, i_eval)
            i_eval += 1
        if direction * (t - t_bound) >= 0:
            return SUCCESS, out, _counters(iw)


@njit(
    types.Tuple((types.int64, types.float64[::1], types.int64[::1]))(
        RHS_TYPE,
        types.float64[::1],
        types.float64[::1],
        types.float64,
        types.float64,
        types.float64[::1],
        types.float64,
        types.float64,
        types.int64,
        types.float64,
        types.float64,
        types.float64,
    ),
    **JIT_OPTIONS_WITH_GIL,
)
def lsoda_steady_state(
    rhs, y0, p, dt, rtol, atol, max_step, first_step, mxstep, ss_rtol, ss_atol, maximum_wait_time
):
    """
    Integrate from ``t = 0`` until two states ``dt`` apart satisfy
    ``np.allclose(y(t + dt), y(t), rtol=ss_rtol, atol=ss_atol)``.

    Equivalent to calling ``integrate(t + dt)`` of ``scipy.integrate.ode`` with the "lsoda"
    integrator (``rtol``, ``atol``, ``max_step``, ``first_step`` and ``nsteps=mxstep``) until
    the state stops changing. ``max_step = inf`` and ``first_step = 0`` mean no limit and
    automatic selection.

    Returns
    -------
    status : int
        0 on success, -2 if ``maximum_wait_time`` seconds elapsed first, or another negative
        error code of :mod:`.common`.
    y : ndarray
        The steady state; only valid if ``status == 0``.
    counters : ndarray
        Number of RHS evaluations, Jacobian evaluations and LU decompositions.
    """
    n = y0.size
    start = now()
    y_prev = y0.copy()
    if n == 0:
        return SUCCESS, y_prev, np.zeros(3, dtype=np.int64)
    s = _allocate(n)
    iw, rw = s[0], s[1]
    hmxi = 0.0 if max_step == np.inf else 1.0 / max_step
    tout = dt
    status = _start(rhs, p, s, 0.0, y0, tout, max(first_step, 0.0), rtol, atol, hmxi)
    if status != SUCCESS:
        return status, y_prev, _counters(iw)

    y_out = np.empty(n)
    while True:
        # One call of ITASK = 1: step until tout is passed, at most mxstep steps.
        nslast = iw[_NST]
        while (rw[_TN] - tout) * rw[_H] < 0.0:
            if iw[_NST] - nslast >= mxstep:
                return TOO_MANY_STEPS, y_prev, _counters(iw)
            status = _step(rhs, p, s, rtol, atol)
            if status != SUCCESS:
                return status, y_prev, _counters(iw)
            if not _finite(s):
                return NOT_FINITE, y_prev, _counters(iw)
            if now() - start > maximum_wait_time:
                return TIMEOUT, y_prev, _counters(iw)
        _intdy(tout, s, y_out)
        converged = True
        for i in range(n):
            if not abs(y_out[i] - y_prev[i]) <= ss_atol + ss_rtol * abs(y_prev[i]):
                converged = False
                break
        for i in range(n):
            y_prev[i] = y_out[i]
        if converged:
            return SUCCESS, y_prev, _counters(iw)
        tout += dt
