"""Tests of the numba fast path of ``biomass.dynamics.solver``."""

import functools
import os
import subprocess
import sys
import time
from dataclasses import make_dataclass

import numpy as np
import pytest
from numba import njit
from scipy.integrate import solve_ivp

import biomass
from biomass import create_model
from biomass.dynamics.solver import get_steady_state, numba_backend, solve_ode
from biomass.dynamics.solver.bdf import bdf_solve_ivp
from biomass.dynamics.solver.common import RHS_SIGNATURE
from biomass.dynamics.solver.lsoda import lsoda_solve_ivp
from biomass.dynamics.solver.translate import TranslationError, translate_diffeq

TRANSLATABLE_MODELS = [
    "circadian_clock",
    "g1s_transition",
    "insulin_signaling",
    "jak_stat_pathway",
    "mapk_cascade",
    "nfkb_pathway",
    "pan_rtk",
    "prolif_quies",
    "tgfb_smad",
]


@pytest.fixture(scope="module", autouse=True)
def jit_cache_dir(tmp_path_factory):
    """Keep the generated model code out of the user's cache directory."""
    previous = os.environ.get("XDG_CACHE_HOME")
    os.environ["XDG_CACHE_HOME"] = str(tmp_path_factory.mktemp("cache"))
    yield
    if previous is None:
        del os.environ["XDG_CACHE_HOME"]
    else:
        os.environ["XDG_CACHE_HOME"] = previous


# Tolerances of the reference solutions that measure the error of scipy's integration.
_TIGHT = {"rtol": 1e-12, "atol": 1e-14}


def _assert_trajectories_close(actual, desired, rtol, atol, reference=None):
    """Assert ``|actual - desired| <= rtol * max|desired| + atol`` for every species.

    The relative part uses each species' largest value over time; ``atol`` covers species
    near zero, which both integrations only resolve to their absolute tolerance (1e-8).

    With a much more accurate ``reference``, ``10 * max|desired - reference|`` is allowed
    on top: the error of the integration that gave ``desired``. On problems that amplify
    rounding (nfkb_pathway; the jumps of a stiff van der Pol oscillator), rounding that
    differs between platforms (libm, LAPACK, fused multiply-adds) moves either integration
    by as much as its error, so they cannot be expected to agree more closely than that.
    """
    assert actual.shape == desired.shape
    scale = np.max(np.abs(desired), axis=-1, keepdims=True)
    bound = rtol * scale + atol
    if reference is not None:
        bound = bound + 10 * np.max(np.abs(desired - reference), axis=-1, keepdims=True)
    np.testing.assert_array_less(np.abs(actual - desired), np.broadcast_to(bound, desired.shape))


@functools.lru_cache(maxsize=None)
def _accurate_solution(name):
    """Solution of a bundled model by scipy's LSODA with the tolerances ``_TIGHT``."""
    model = create_model(f"biomass.models.{name}")
    args = (model.problem.diffeq, model.ival(), model.problem.t, tuple(model.pval()))
    sol = solve_ode(*args, method="LSODA", options=_TIGHT, jit=False)
    assert sol is not None
    return sol.y


def _solve_with_numba(diffeq, y0, t, f_params, method):
    """Integrate with the numba backend directly, failing if it does not apply."""
    options = {"rtol": 1e-8, "atol": 1e-8}
    sol = numba_backend.solve_ode(diffeq, y0, t, f_params, method, options)
    assert sol is not NotImplemented, "solve_ode would fall back to scipy here"
    assert sol is not None
    return sol


# ---------------------------------------------------------------------------
# A small model written like a biomass model
# ---------------------------------------------------------------------------

C = make_dataclass(
    "Parameters",
    [("kf", int), ("kr", int), ("K", int)],
    namespace={"NAMES": ["kf", "kr", "K"], "NUM": 3},
    frozen=True,
)(kf=0, kr=1, K=2)
V = make_dataclass(
    "Species",
    [("A", int), ("B", int)],
    namespace={"NAMES": ["A", "B"], "NUM": 2},
    frozen=True,
)(A=0, B=1)


class ToyModel:
    def __init__(self):
        self.perturbation = {}

    @staticmethod
    def _saturation(s, k):
        return s / (k + s)

    @staticmethod
    def flux(t, y, x):
        v = {}
        v[1] = x[C.kf] * y[V.A]
        v[2] = x[C.kr] * y[V.B]
        return v

    def diffeq(self, t, y, *x):
        v = self.flux(t, y, x)

        if self.perturbation:
            for i, dv in self.perturbation.items():
                v[i] = v[i] * dv

        dydt = [0] * V.NUM
        dydt[V.A] = -v[1] + v[2] * self._saturation(y[V.B], x[C.K])
        dydt[V.B] = v[1] - v[2] * self._saturation(y[V.B], x[C.K])
        return dydt


class ToyModelReturningArray(ToyModel):
    """ToyModel returning a new array, which the translated RHS copies into its output."""

    def diffeq(self, t, y, *x):
        v = self.flux(t, y, x)
        a = -v[1] + v[2] * self._saturation(y[V.B], x[C.K])
        return np.array([a, -a])


class BlowUp:
    def diffeq(self, t, y, *x):
        dydt = [0] * 1
        dydt[0] = y[0] ** 2
        return dydt


class NaNLater:
    """NaN after t = 0.5 (but not at t = 0, where the translation is checked)."""

    def diffeq(self, t, y, *x):
        dydt = [0] * 1
        dydt[0] = np.sqrt(0.5 - t)
        return dydt


class FastOscillator:
    """y'' = -1e6 y: no steady state, and thousands of steps per unit of time."""

    def diffeq(self, t, y, *x):
        dydt = [0] * 2
        dydt[0] = y[1]
        dydt[1] = -1e6 * y[0]
        return dydt


TOY_PARAMS = (0.3, 0.2, 5.0)
TOY_Y0 = [10.0, 0.0]


# ---------------------------------------------------------------------------
# BDF and LSODA integrators
# ---------------------------------------------------------------------------


@njit(RHS_SIGNATURE)
def _robertson(t, y, p, dydt):
    dydt[0] = -p[0] * y[0] + p[1] * y[1] * y[2]
    dydt[1] = p[0] * y[0] - p[1] * y[1] * y[2] - p[2] * y[1] ** 2
    dydt[2] = p[2] * y[1] ** 2


@njit(RHS_SIGNATURE)
def _forced_decay(t, y, p, dydt):
    for i in range(y.size):
        dydt[i] = -p[0] * y[i] + np.sin(t)


@njit(RHS_SIGNATURE)
def _van_der_pol(t, y, p, dydt):
    dydt[0] = y[1]
    dydt[1] = p[0] * (1 - y[0] ** 2) * y[1] - y[0]


def _scipy_fun(rhs, p):
    """``fun(t, y)`` for scipy from a numba RHS that writes into its last argument."""

    def fun(t, y):
        dydt = np.empty(y.size)
        rhs(t, np.ascontiguousarray(y), p, dydt)
        return dydt

    return fun


@pytest.mark.parametrize(
    "rhs, y0, p, t_eval, rtol, atol",
    [
        (
            _robertson,
            [1.0, 0.0, 0.0],
            [0.04, 1e4, 3e7],
            np.concatenate(([0.0], np.logspace(-5, 5, 100))),
            1e-6,
            1e-10,
        ),
        (_forced_decay, [1.0, 2.0, 3.0], [0.7], np.linspace(0, 50, 501), 1e-8, 1e-8),
        (_forced_decay, [1.0, 2.0, 3.0], [0.7], np.linspace(5, 0, 51), 1e-8, 1e-8),
    ],
    ids=["robertson", "forward", "backward"],
)
def test_bdf_matches_scipy_bdf(rhs, y0, p, t_eval, rtol, atol):
    y0 = np.asarray(y0)
    p = np.asarray(p)
    expected = solve_ivp(
        _scipy_fun(rhs, p),
        (t_eval[0], t_eval[-1]),
        y0,
        method="BDF",
        t_eval=t_eval,
        rtol=rtol,
        atol=atol,
    )
    status, y, counters = bdf_solve_ivp(
        rhs, y0, p, t_eval, rtol, np.full(y0.size, atol), np.inf, 0.0
    )
    assert expected.success and status == 0
    assert counters[1] == expected.njev and counters[2] == expected.nlu
    np.testing.assert_allclose(y, expected.y, rtol=1e-8, atol=atol)


@pytest.mark.parametrize(
    "rhs, y0, p, t_eval, rtol, atol",
    [
        (
            _robertson,
            [1.0, 0.0, 0.0],
            [0.04, 1e4, 3e7],
            np.concatenate(([0.0], np.logspace(-5, 5, 100))),
            1e-8,
            1e-12,
        ),
        (_van_der_pol, [2.0, 0.0], [1000.0], np.linspace(0, 3000, 301), 1e-6, 1e-8),
        (_van_der_pol, [2.0, 0.0], [1.0], np.linspace(0, 20, 201), 1e-8, 1e-8),
        (_forced_decay, [1.0, 2.0, 3.0], [0.7], np.linspace(0, 50, 501), 1e-8, 1e-8),
        (_forced_decay, [1.0, 2.0, 3.0], [0.7], np.linspace(5, 0, 51), 1e-8, 1e-8),
    ],
    ids=["robertson", "van-der-pol-stiff", "van-der-pol", "forward", "backward"],
)
def test_lsoda_matches_scipy_lsoda(rhs, y0, p, t_eval, rtol, atol):
    # The port takes the same steps as scipy's C LSODA when both round alike (checked
    # against scipy's source compiled without fused multiply-add). Compilers that fuse
    # multiply-adds round some operations differently, and the step size selection can
    # amplify that to differences of the order of the tolerances, so compare loosely.
    y0 = np.asarray(y0)
    p = np.asarray(p)
    span = (t_eval[0], t_eval[-1])
    fun = _scipy_fun(rhs, p)
    expected = solve_ivp(fun, span, y0, method="LSODA", t_eval=t_eval, rtol=rtol, atol=atol)
    accurate = solve_ivp(fun, span, y0, method="LSODA", t_eval=t_eval, **_TIGHT)
    status, y, counters = lsoda_solve_ivp(
        rhs, y0, p, t_eval, rtol, np.full(y0.size, atol), np.inf, 0.0
    )
    assert expected.success and status == 0
    # Same work, up to the step sequences diverging after rounding differences.
    assert abs(counters[0] - expected.nfev) <= 0.25 * expected.nfev
    assert abs(counters[1] - expected.njev) <= 0.25 * expected.njev + 2
    _assert_trajectories_close(y, expected.y, 100 * rtol, 100 * atol, accurate.y)


# ---------------------------------------------------------------------------
# Translation of model code
# ---------------------------------------------------------------------------


@pytest.mark.parametrize("name", TRANSLATABLE_MODELS)
def test_translated_rhs_matches_python(name):
    model = create_model(f"biomass.models.{name}")
    x = model.pval()
    translated = translate_diffeq(model.problem.diffeq, len(x))
    rng = np.random.default_rng(0)
    y0 = np.asarray(model.ival(), dtype=float)
    # The derivatives and the fluxes are written into arrays of the caller: no allocation.
    assert translated.n_out == y0.size
    assert "_jit_np.zeros" not in translated.source and "_jit_np.full" not in translated.source
    for trial in range(4):
        y = y0 * (1 + rng.random(y0.size)) + rng.random(y0.size)
        t = float(rng.uniform(0, 100))
        perturbation = {}
        if translated.n_flux > 1 and trial % 2:
            perturbation = {int(rng.integers(1, translated.n_flux)): 1.5}
        model.problem.perturbation = perturbation
        expected = np.asarray(model.problem.diffeq(t, y, *x), dtype=float)
        p = translated.pack(x, perturbation)
        # Twice with the same arrays: nothing may leak from a previous call.
        dydt = np.full(y0.size, np.nan)
        for _ in range(2):
            translated.rhs(t, y, p, dydt)
            np.testing.assert_array_equal(dydt, expected)
    model.problem.perturbation = {}


def test_untranslatable_model_raises():
    model = create_model("biomass.models.Nakakuki_Cell_2010")
    with pytest.raises(TranslationError):
        translate_diffeq(model.problem.diffeq, len(model.pval()))


# ---------------------------------------------------------------------------
# solve_ode / get_steady_state
# ---------------------------------------------------------------------------


# Largest differences from scipy, relative to each species' peak (the rest is covered by an
# absolute 1e-8): rounding only for BDF (largest for prolif_quies, whose Heaviside switch
# amplifies it, at about 4e-8); for LSODA, rounding that the step size selection can amplify
# (see test_lsoda_matches_scipy_lsoda).
_RTOL_VS_SCIPY = {"BDF": 1e-6, "LSODA": 1e-5}


@pytest.mark.parametrize("method", ["LSODA", "BDF"])
@pytest.mark.parametrize("name", TRANSLATABLE_MODELS)
def test_solve_ode_matches_scipy(name, method):
    model = create_model(f"biomass.models.{name}")
    args = (model.problem.diffeq, model.ival(), model.problem.t, tuple(model.pval()))
    expected = solve_ode(*args, method=method, jit=False)
    sol = solve_ode(*args, method=method)
    assert expected is not None and sol is not None
    np.testing.assert_allclose(sol.t, model.problem.t)
    # The public function took the numba path.
    np.testing.assert_array_equal(sol.y, _solve_with_numba(*args, method).y)
    _assert_trajectories_close(
        sol.y, expected.y, _RTOL_VS_SCIPY[method], 1e-8, _accurate_solution(name)
    )


@pytest.mark.parametrize("method", ["LSODA", "BDF"])
def test_solve_ode_with_reaction_perturbation(method):
    model = create_model("biomass.models.mapk_cascade")
    args = (model.problem.diffeq, model.ival(), model.problem.t, tuple(model.pval()))
    unperturbed = _solve_with_numba(*args, method)
    model.problem.perturbation = {1: 1.5, 8: 0.5}
    expected = solve_ode(*args, method=method, jit=False)
    sol = _solve_with_numba(*args, method)
    model.problem.perturbation = {}
    _assert_trajectories_close(sol.y, expected.y, rtol=_RTOL_VS_SCIPY[method], atol=1e-8)
    assert not np.allclose(sol.y, unperturbed.y, rtol=1e-2)


@pytest.mark.parametrize("method", ["LSODA", "BDF"])
def test_toy_model_with_helper_and_perturbation(method):
    toy = ToyModel()
    t = np.linspace(0, 20, 201)
    for perturbation in ({}, {2: 3.0}):
        toy.perturbation = perturbation
        expected = solve_ode(toy.diffeq, TOY_Y0, t, TOY_PARAMS, method=method, jit=False)
        sol = _solve_with_numba(toy.diffeq, TOY_Y0, t, TOY_PARAMS, method)
        _assert_trajectories_close(sol.y, expected.y, rtol=_RTOL_VS_SCIPY[method], atol=1e-8)


@pytest.mark.parametrize("method", ["LSODA", "BDF"])
def test_rhs_returning_a_new_array(method):
    model = ToyModelReturningArray()
    translated = translate_diffeq(model.diffeq, len(TOY_PARAMS))
    assert translated.n_out is None and translated.n_work > 0
    sol = _solve_with_numba(model.diffeq, TOY_Y0, range(50), TOY_PARAMS, method)
    expected = _solve_with_numba(ToyModel().diffeq, TOY_Y0, range(50), TOY_PARAMS, method)
    np.testing.assert_array_equal(sol.y, expected.y)


@pytest.mark.parametrize("options", [{"max_step": 0.5}, {"first_step": 1e-3}])
def test_lsoda_step_options(options):
    toy = ToyModel()
    t = np.linspace(0, 20, 201)
    expected = solve_ode(toy.diffeq, TOY_Y0, t, TOY_PARAMS, options=dict(options), jit=False)
    sol = solve_ode(toy.diffeq, TOY_Y0, t, TOY_PARAMS, options=dict(options))
    _assert_trajectories_close(sol.y, expected.y, rtol=1e-6, atol=1e-8)


def test_get_steady_state_matches_scipy():
    toy = ToyModel()
    # Default integrator "lsoda": the numba LSODA, close to scipy's.
    steady_state = get_steady_state(toy.diffeq, TOY_Y0, TOY_PARAMS)
    assert isinstance(steady_state, list) and len(steady_state) == 2
    expected = get_steady_state(toy.diffeq, TOY_Y0, TOY_PARAMS, jit=False)
    np.testing.assert_allclose(steady_state, expected, rtol=1e-6)
    # Analytic steady state: kf * A = kr * B ** 2 / (K + B) with A + B = 10.
    b = (3 + np.sqrt(129)) / 2
    np.testing.assert_allclose(steady_state, [10 - b, b], rtol=1e-2)
    # "vode": the numba BDF.
    vode = get_steady_state(toy.diffeq, TOY_Y0, TOY_PARAMS, integrator="vode")
    expected = get_steady_state(toy.diffeq, TOY_Y0, TOY_PARAMS, integrator="vode", jit=False)
    np.testing.assert_allclose(vode, expected, rtol=1e-3)


def test_get_steady_state_lsoda_nsteps():
    # As with scipy, LSODA fails when one interval of length dt needs more than nsteps steps.
    toy = ToyModel()
    for jit in (True, False):
        assert (
            get_steady_state(
                toy.diffeq, TOY_Y0, TOY_PARAMS, integrator_options={"nsteps": 1}, jit=jit
            )
            == []
        )
        assert (
            get_steady_state(
                toy.diffeq, TOY_Y0, TOY_PARAMS, integrator_options={"nsteps": 100}, jit=jit
            )
            != []
        )


@pytest.mark.parametrize("integrator", ["lsoda", "vode", "zvode"])
def test_get_steady_state_gives_up_after_nsteps(integrator):
    # As scipy's integrators (default nsteps=500), fail as soon as one interval of length dt
    # needs more than 500 steps, instead of integrating until maximum_wait_time.
    toy = ToyModel()
    get_steady_state(toy.diffeq, TOY_Y0, TOY_PARAMS, integrator=integrator)  # compile first
    oscillator = FastOscillator()
    for jit in (True, False):
        start = time.perf_counter()
        steady_state = get_steady_state(
            oscillator.diffeq, [1.0, 0.0], (), integrator=integrator, maximum_wait_time=60, jit=jit
        )
        assert steady_state == []
        assert time.perf_counter() - start < 30


def test_get_steady_state_timeout():
    toy = ToyModel()
    assert get_steady_state(toy.diffeq, TOY_Y0, TOY_PARAMS, maximum_wait_time=0) == []


@pytest.mark.parametrize("method", ["LSODA", "BDF"])
@pytest.mark.parametrize("model", [BlowUp, NaNLater], ids=["blow-up", "nan"])
def test_failed_integration_returns_none(model, method):
    # scipy's LSODA steps forever on both problems; the numba integrators fail instead.
    assert solve_ode(model().diffeq, [1.0], range(3), (), method=method) is None


@pytest.mark.parametrize("integrator", ["lsoda", "vode"])
def test_get_steady_state_fails_fast_on_nan(integrator):
    toy = ToyModel()
    get_steady_state(toy.diffeq, TOY_Y0, TOY_PARAMS, integrator=integrator)  # compile first
    start = time.perf_counter()
    steady_state = get_steady_state(
        NaNLater().diffeq, [1.0], (), integrator=integrator, maximum_wait_time=60
    )
    assert steady_state == []
    assert time.perf_counter() - start < 30


def test_invalid_time_points_return_none():
    toy = ToyModel()
    assert solve_ode(toy.diffeq, TOY_Y0, [0, 2, 1], TOY_PARAMS) is None


def test_lsoda_does_not_compile_bdf():
    # Each integrator is compiled on first use; LSODA alone must not pull in BDF.
    code = (
        "import sys\n"
        "from biomass import create_model\n"
        "from biomass.dynamics.solver import solve_ode\n"
        "model = create_model('biomass.models.mapk_cascade')\n"
        "args = (model.problem.diffeq, model.ival(), model.problem.t, tuple(model.pval()))\n"
        "assert solve_ode(*args) is not None\n"
        "assert 'biomass.dynamics.solver.lsoda' in sys.modules\n"
        "assert 'biomass.dynamics.solver.bdf' not in sys.modules\n"
    )
    root = os.path.dirname(os.path.dirname(os.path.abspath(biomass.__file__)))
    env = {**os.environ, "PYTHONPATH": os.pathsep.join([root, os.environ.get("PYTHONPATH", "")])}
    subprocess.run([sys.executable, "-c", code], check=True, env=env, timeout=600)


def test_scipy_is_used_when_jit_does_not_apply():
    toy = ToyModel()
    t = range(11)

    def plain_function(t, y, *x):
        return toy.diffeq(t, y, *x)

    for kwargs in (
        {"method": "RK45"},
        {"options": {"min_step": 0.0}},
    ):
        np.testing.assert_array_equal(
            solve_ode(toy.diffeq, TOY_Y0, t, TOY_PARAMS, **kwargs).y,
            solve_ode(toy.diffeq, TOY_Y0, t, TOY_PARAMS, jit=False, **kwargs).y,
        )
    np.testing.assert_array_equal(
        solve_ode(plain_function, TOY_Y0, t, TOY_PARAMS).y,
        solve_ode(plain_function, TOY_Y0, t, TOY_PARAMS, jit=False).y,
    )


def test_complex_inputs_are_left_to_scipy():
    # Casting them to float64 would drop the imaginary parts.
    toy = ToyModel()
    t = np.arange(11.0)
    options = {"rtol": 1e-8, "atol": 1e-8}
    y0 = np.array(TOY_Y0, dtype=complex) + [1e-3j, 0]
    params = tuple(np.array(TOY_PARAMS, dtype=complex) + [0, 1e-3j, 0])
    for method in ("LSODA", "BDF"):
        assert numba_backend.solve_ode(toy.diffeq, y0, t, TOY_PARAMS, method, options) is (
            NotImplemented
        )
        assert numba_backend.solve_ode(toy.diffeq, TOY_Y0, t, params, method, options) is (
            NotImplemented
        )
    for y, x in ((y0, TOY_PARAMS), (TOY_Y0, params)):
        assert (
            numba_backend.get_steady_state(toy.diffeq, y, x, "zvode", options, 1.0, {}, 60.0)
            is NotImplemented
        )


@pytest.mark.parametrize(
    "integrator, options, jit_applies",
    [
        # get_steady_state's defaults for "vode" and "zvode".
        ("vode", {"method": "bdf", "with_jacobian": True}, True),
        ("zvode", {"method": "bdf", "with_jacobian": True}, True),
        # The BDF port does not follow these, so scipy runs them.
        ("vode", {"method": "adams", "with_jacobian": True}, False),
        ("zvode", {"method": "bdf", "with_jacobian": False}, False),
        ("vode", {"method": "bdf", "with_jacobian": True, "nsteps": 1000}, False),
        # scipy's "lsoda" ignores "method" and "with_jacobian".
        ("lsoda", {"method": "adams", "with_jacobian": False}, True),
    ],
)
def test_integrator_options_the_jit_does_not_follow(integrator, options, jit_applies):
    toy = ToyModel()
    options = {"rtol": 1e-8, "atol": 1e-8, **options}
    steady_state = numba_backend.get_steady_state(
        toy.diffeq, TOY_Y0, TOY_PARAMS, integrator, options, 1.0, {"rtol": 1e-3}, 60.0
    )
    assert (steady_state is not NotImplemented) == jit_applies
