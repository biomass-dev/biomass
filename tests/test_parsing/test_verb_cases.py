import pytest

from biomass.construction.parsing import ir
from biomass.construction.parsing.equation_types import EQUATION_REGISTRY
from biomass.construction.parsing.parser import ParseError
from biomass.construction.parsing.reaction_types import _BUILTIN_SPECS

from .helpers import evaluate
from .verb_cases import VERBS, expected_net, expected_odes, expected_rates, random_state

SPECS = {s.name: s for s in _BUILTIN_SPECS}

ALL_CASES = [
    (name, word, case)
    for name, spec in VERBS.items()
    for word in SPECS[name].trigger_tokens
    for case in spec.cases
]
CASE_PARAMS = [pytest.param(n, w, c, id=f"{n}-{w}-{i}") for i, (n, w, c) in enumerate(ALL_CASES)]


def test_cases_covers_all_rules():
    assert set(VERBS) == set(SPECS) - {"catalytic", "state_transition"}


def test_default_equations_exist():
    for s in _BUILTIN_SPECS:
        assert s.default_equation in EQUATION_REGISTRY, s.name


@pytest.mark.parametrize("name,spec", VERBS.items())
def test_default_equation_matches_registry(name, spec):
    assert spec.default_equation == SPECS[name].default_equation


@pytest.mark.parametrize("name,word,case", CASE_PARAMS)
@pytest.mark.filterwarnings("error:.*unrecognized.*:UserWarning")
def test_conversion_invariants(name, word, case, build_model):
    model = build_model(case.text(word))
    rxn = model.reactions[0]
    eq = EQUATION_REGISTRY[SPECS[name].default_equation]

    assert rxn.rule == name
    assert rxn.reactants == case.reactants
    assert rxn.products == case.products
    assert rxn.enzymes == case.enzymes
    assert rxn.repressors == case.repressors
    assert rxn.volumes == case.volumes

    # `reversible` must agree with the presence of a reverse rate (catches reversible MM)
    assert rxn.reversible == (rxn.reverse_rate_equation is not None)
    assert (rxn.reverse_rate_equation is not None) == case.reversible

    # declared parameters == parameters actually used in the equations
    used = set(ir.collect_refs(rxn.forward_rate_equation)["parameters"])
    if rxn.reverse_rate_equation is not None:
        used |= set(ir.collect_refs(rxn.reverse_rate_equation)["parameters"])
    assert used == set(rxn.parameters)

    # and they are of the kind the equation type declares
    base = {model.parameters[p].base_name for p in rxn.parameters}
    assert base <= eq.expected_params


NEGATIVE_PARAMS = [
    pytest.param(word, text, match, id=f"{name}-{word}-{i}")
    for name, spec in VERBS.items()
    for word in SPECS[name].trigger_tokens
    for i, (text, match) in enumerate(spec.negatives)
]


@pytest.mark.filterwarnings("error:.*unrecognized.*:UserWarning")
@pytest.mark.parametrize("word,text,match", NEGATIVE_PARAMS)
def test_negative_cases(word, text, match, build_model):
    with pytest.raises(ParseError, match=match):
        build_model(text.format(v=word))


@pytest.mark.parametrize("name,word,case", CASE_PARAMS)
def test_rate_law_matches_oracle(name, word, case, build_model):
    rxn = build_model(case.text(word)).reactions[0]
    species = sorted(
        set(rxn.reactants) | set(rxn.products) | set(rxn.enzymes) | set(rxn.repressors)
    )
    s, p = random_state(species, seed=0)

    fwd, rev = expected_rates(name, case)
    assert evaluate(rxn.forward_rate_equation, s, p) == pytest.approx(fwd(s, p))
    if rev:
        assert evaluate(rxn.reverse_rate_equation, s, p) == pytest.approx(rev(s, p))

    net = expected_net(name, case)
    assert evaluate(rxn.rate_equation, s, p) == pytest.approx(net(s, p))


@pytest.mark.parametrize("name,word,case", CASE_PARAMS)
def test_odes_match_oracle(name, word, case, build_model):
    model = build_model(case.text(word))
    (rxn,) = model.reactions
    for seed in range(3):
        s, p = random_state(model.species, seed)
        # feed the *oracle* flux so this test isolates stoichiometry/volume
        # handling from rate-law bugs, which the oracle rate tests already cover
        flux = {rxn.id: expected_net(name, case)(s, p)}
        actual = {n: evaluate(e, s, p, flux) for n, e in model.differential_equations().items()}
        assert actual == pytest.approx(expected_odes(name, case)(s, p))


def eval_odes(model, seed):
    s, p = random_state(model.species, seed)
    fluxes = {rxn.id: evaluate(rxn.rate_equation, s, p) for rxn in model.reactions}
    odes = model.differential_equations()
    return {n: evaluate(e, s, p, fluxes) for n, e in odes.items()}


CONSERVING_CASES = [p for p in ALL_CASES if p[2].composition is not None]


@pytest.mark.parametrize("name,word,case", CONSERVING_CASES)
def test_building_blocks_conserved(name, word, case, build_model):
    model = build_model(case.text(word))
    comp = case.composition
    blocks = {b for c in comp.values() for b in c}
    for seed in range(5):
        derivs = eval_odes(model, seed)
        assert set(comp) <= set(derivs)
        for block in blocks:
            total = sum(derivs[n] * comp[n].get(block, 0) for n in comp)
            assert total == pytest.approx(0, abs=1e-12), f"{block} not conserved"


TRANSLOCATE_CASES = [p for p in ALL_CASES if p[0] == "translocate" and p[2].volumes is not None]


@pytest.mark.parametrize("name,word,case", TRANSLOCATE_CASES)
def test_translocate_conserves_amount(name, word, case, build_model):
    model = build_model(case.text(word))
    Va, Vb = case.volumes
    reactant = case.reactants[0]
    product = case.products[0]
    for seed in range(5):
        d = eval_odes(model, seed)
        assert Va * d[reactant] + Vb * d[product] == pytest.approx(0, abs=1e-12)
