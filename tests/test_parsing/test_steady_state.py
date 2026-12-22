import random

import pytest

from biomass.construction.parsing.steady_state import make_rate_callable

from .helpers import evaluate


def _sample_state(model, seed: int = 0):
    rng = random.Random(seed)
    species = {n: rng.uniform(0.5, 3.0) for n in sorted(model.species_names())}
    base_names = {p.base_name for p in model.parameters.values()}
    by_base = {n: rng.uniform(0.2, 3.0) for n in sorted(base_names)}
    by_name = {p.name: by_base[p.base_name] for p in model.parameters.values()}
    return species, by_name, by_base


class TestMakeRateCallable:
    def test_matches_differential_equations(self, build_model):
        model = build_model("A + B <--> AB | kf=2, kr=3\nC + D <--> CD | 1 | fixed C=1")
        species, by_name, by_base = _sample_state(model, seed=0)
        diffeq = make_rate_callable(model)
        values = diffeq(
            0,
            [species[n] for n in model.species_names()],
            *(by_name[p.name] for p in model.parameters.values()),
        )
        fluxes = {r.id: evaluate(r.rate_equation, species, by_base) for r in model.reactions}
        expected = {
            n: evaluate(e, species, by_base, fluxes)
            for n, e in model.differential_equations().items()
        }
        for name, value in expected.items():
            assert dict(zip(model.species_names(), values))[name] == pytest.approx(value)

    def test_fixed_species_derivative_is_zero(self, build_model):
        model = build_model("A + B <--> AB | kf=2, kr=3 | fixed A=1")
        species, by_name, _ = _sample_state(model, seed=0)
        diffeq = make_rate_callable(model)
        values = diffeq(
            0,
            [species[n] for n in model.species_names()],
            *(by_name[p.name] for p in model.parameters.values()),
        )
        assert dict(zip(model.species_names(), values))["A"] == 0.0

    def test_signature_is_diffeq_t_y_x(self, build_model):
        # calc_steady_state relies on the diffeq(t, y, *x) protocol expected by
        # get_steady_state
        model = build_model("A + B <--> AB | kf=2, kr=3\n")
        diffeq = make_rate_callable(model)
        out = diffeq(0.0, [1.0, 2.0, 0.0], 2.0, 3.0)
        assert isinstance(out, list) and len(out) == len(model.species_names())
