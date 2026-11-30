import random
from collections import Counter
from collections.abc import Callable
from dataclasses import dataclass
from math import prod

Rate = Callable[
    [dict[str, float], dict[str, float]], float
]  # (species values, base-name params) -> rate

PARAM_NAMES = ("kf", "kr", "V", "K", "n", "KF", "nF")


def random_state(species: set[str], seed: int) -> tuple[dict[str, float], dict[str, float]]:
    rng = random.Random(seed)
    s = {n: rng.uniform(0.5, 3.0) for n in sorted(species)}
    p = {k: rng.uniform(0.2, 3.0) for k in PARAM_NAMES}
    return s, p


@dataclass(frozen=True)
class Case:
    src: str
    reactants: tuple[str, ...] = ()
    products: tuple[str, ...] = ()
    enzymes: tuple[str, ...] = ()
    repressors: tuple[str, ...] = ()
    reversible: bool = False
    volumes: tuple[float, float] | None = None
    composition: dict[str, dict[str, int]] | None = None
    forward: Rate | None = None
    reverse: Rate | None = None

    def text(self, word: str) -> str:
        return self.src.format(v=word)


@dataclass(frozen=True)
class VerbSpec:
    default_equation: str
    params: tuple[str, ...]
    cases: list[Case]
    negatives: list[tuple[str, str]] = ()


VERBS: dict[str, VerbSpec] = {
    "dimerize": VerbSpec(
        default_equation="mass_action",
        params=("kf", "kr"),
        cases=[
            Case(
                "A {v} <--> A2",
                ("A", "A"),
                ("A2",),
                reversible=True,
                composition={"A": {"A": 1}, "A2": {"A": 2}},
            ),
            Case("A {v} --> A2", ("A", "A"), ("A2",), composition={"A": {"A": 1}, "A2": {"A": 2}}),
        ],
        negatives=[
            ("2 * A {v} <--> A2", "single monomer"),
            ("A + B {v} --> X", "single monomer"),
        ],
    ),
    "bind": VerbSpec(
        default_equation="mass_action",
        params=("kf", "kr"),
        cases=[
            Case(
                "A {v} B <--> AB",
                ("A", "B"),
                ("AB",),
                reversible=True,
                composition={"A": {"A": 1}, "B": {"B": 1}, "AB": {"A": 1, "B": 1}},
            ),
            Case(
                "A {v} B + C --> ABC",
                ("A", "B", "C"),
                ("ABC",),
                composition={
                    "A": {"A": 1},
                    "B": {"B": 1},
                    "C": {"C": 1},
                    "ABC": {"A": 1, "B": 1, "C": 1},
                },
            ),
            Case(
                "A + B {v} C <--> ABC",
                ("A", "B", "C"),
                ("ABC",),
                reversible=True,
                composition={
                    "A": {"A": 1},
                    "B": {"B": 1},
                    "C": {"C": 1},
                    "ABC": {"A": 1, "B": 1, "C": 1},
                },
            ),
        ],
        negatives=[],
    ),
    "dissociate": VerbSpec(
        default_equation="mass_action",
        params=("kf", "kr"),
        cases=[
            Case(
                "AB {v} <--> A + B",
                ("AB",),
                ("A", "B"),
                reversible=True,
                composition={"A": {"A": 1}, "B": {"B": 1}, "AB": {"A": 1, "B": 1}},
            ),
            Case(
                "ABC {v} --> A + B + C",
                ("ABC",),
                ("A", "B", "C"),
                composition={
                    "A": {"A": 1},
                    "B": {"B": 1},
                    "C": {"C": 1},
                    "ABC": {"A": 1, "B": 1, "C": 1},
                },
            ),
        ],
        negatives=[],
    ),
    "phosphorylate": VerbSpec(
        default_equation="michaelis_menten",
        params=("V", "K"),
        cases=[
            Case(
                "E {v} S --> PS",
                ("S",),
                ("PS",),
                enzymes=("E",),
                composition={"S": {"S": 1}, "PS": {"S": 1}},
            )
        ],
        negatives=[("E {v} --> PS", "expected a name")],
    ),
    "dephosphorylate": VerbSpec(
        default_equation="michaelis_menten",
        params=("V", "K"),
        cases=[
            Case(
                "E {v} PS --> S",
                ("PS",),
                ("S",),
                enzymes=("E",),
                composition={"PS": {"S": 1}, "S": {"S": 1}},
            )
        ],
        negatives=[],
    ),
    "is_phosphorylated": VerbSpec(
        default_equation="mass_action",
        params=("kf", "kr"),
        cases=[
            Case("S is {v} --> PS", ("S",), ("PS",), composition={"S": {"S": 1}, "PS": {"S": 1}}),
            Case(
                "S is {v} <--> PS",
                ("S",),
                ("PS",),
                reversible=True,
                composition={"S": {"S": 1}, "PS": {"S": 1}},
            ),
        ],
        negatives=[("A {v} --> B", "missing a required 'is'")],
    ),
    "is_dephosphorylated": VerbSpec(
        default_equation="michaelis_menten",
        params=("V", "K"),
        cases=[
            Case("PS is {v} --> S", ("PS",), ("S",), composition={"PS": {"S": 1}, "S": {"S": 1}}),
        ],
        negatives=[("A {v} --> B", "missing a required 'is'")],
    ),
    "transcribe": VerbSpec(
        default_equation="hill",
        params=("V", "K", "n", "KF", "nF"),
        cases=[
            Case("R {v} M", (), ("M",), enzymes=("R",)),
            Case("R {v} M, repressed by X", (), ("M",), enzymes=("R",), repressors=("X",)),
            Case("TF1 & TF2 {v} M", (), ("M",), enzymes=("TF1", "TF2")),
            Case(
                "TF1 and TF2 {v} M, repressed by X and Y",
                (),
                ("M",),
                enzymes=("TF1", "TF2"),
                repressors=("X", "Y"),
            ),
        ],
        negatives=[],
    ),
    "synthesize": VerbSpec(
        default_equation="mass_action",
        params=("kf",),
        cases=[
            Case("R {v} M", (), ("M",), enzymes=("R",)),
        ],
        negatives=[],
    ),
    "is_synthesized": VerbSpec(
        default_equation="mass_action",
        params=("kf",),
        cases=[
            Case("M is {v}", (), ("M",)),
        ],
        negatives=[("A {v} --> B", "missing a required 'is'")],
    ),
    "degrade": VerbSpec(
        default_equation="mass_action",
        params=("kf",),
        cases=[
            Case("E {v} M", ("M",), (), enzymes=("E",)),
        ],
        negatives=[],
    ),
    "is_degraded": VerbSpec(
        default_equation="mass_action",
        params=("kf",),
        cases=[
            Case("M is {v}", ("M",), ()),
        ],
        negatives=[("A {v} --> B", "missing a required 'is'")],
    ),
    "translocate": VerbSpec(
        default_equation="mass_action",
        params=("kf", "kr"),
        cases=[
            Case("A {v} <--> B", ("A",), ("B",), reversible=True),
            Case("A {v} --> B", ("A",), ("B",)),
            Case(
                "A {v} to C (0.9, 0.1) <--> B", ("A",), ("B",), reversible=True, volumes=(0.9, 0.1)
            ),
            Case("A {v} to C (0.8, 0.3) --> B", ("A",), ("B",), volumes=(0.8, 0.3)),
        ],
        negatives=[("A {v} to N", "expected volume specification or arrow")],
    ),
    "is_translated": VerbSpec(
        default_equation="mass_action",
        params=("kf", "kr"),
        cases=[
            Case("M is {v} --> P", (), ("P",), enzymes=("M",)),
            Case("M is {v} <--> P", (), ("P",), enzymes=("M",), reversible=True),
        ],
        negatives=[("A {v} --> B", "missing a required 'is'")],
    ),
}


def mass_action_forward(case: Case) -> Rate:
    def forward_rate(species: dict[str, float], params: dict[str, float]) -> float:
        return params["kf"] * prod(species[name] for name in case.reactants + case.enzymes)

    return forward_rate


def mass_action_reverse(case: Case) -> Rate:
    def reverse_rate(species: dict[str, float], params: dict[str, float]) -> float:
        return params["kr"] * prod(species[name] for name in case.products)

    return reverse_rate


def michaelis_menten_forward(case: Case) -> Rate:
    def substrate_concentration(species: dict[str, float]) -> float:
        return prod(species[name] for name in case.reactants)

    def forward_rate(species: dict[str, float], params: dict[str, float]) -> float:
        substrate = substrate_concentration(species)
        enzyme_activity = prod(species[name] for name in case.enzymes)
        return params["V"] * enzyme_activity * substrate / (params["K"] + substrate)

    return forward_rate


def hill_forward(case: Case) -> Rate:
    def forward_rate(species: dict[str, float], params: dict[str, float]) -> float:
        enzyme_activity = prod(species[name] for name in case.enzymes) ** params["n"]
        denominator = params["K"] ** params["n"] + enzyme_activity
        if case.repressors:
            repressor_activity = prod(species[name] for name in case.repressors)
            denominator += (repressor_activity / params["KF"]) ** params["nF"]
        return params["V"] * enzyme_activity / denominator

    return forward_rate


ORACLES = {
    "mass_action": (mass_action_forward, mass_action_reverse),
    "michaelis_menten": (michaelis_menten_forward, None),
    "hill": (hill_forward, None),
}


def expected_rates(verb: str, case: Case) -> tuple[Rate, Rate | None]:
    fwd_f, rev_f = ORACLES[VERBS[verb].default_equation]
    fwd = case.forward or fwd_f(case)
    rev = case.reverse or (rev_f(case) if rev_f and case.reversible else None)
    return fwd, rev


def expected_net(verb: str, case: Case) -> Rate:
    fwd, rev = expected_rates(verb, case)
    # mirrors ir.Reaction.rate_equation: only the reverse term is scaled
    scale = case.volumes[1] / case.volumes[0] if case.volumes else 1.0

    def net(s, p):
        return fwd(s, p) - (scale * rev(s, p) if rev else 0.0)

    return net


def expected_odes(verb: str, case: Case) -> Callable[[dict, dict], dict[str, float]]:
    net = expected_net(verb, case)
    pre, post = case.volumes or (1.0, 1.0)
    reactants = Counter(case.reactants)
    products = Counter(case.products)

    def odes(s, p):
        v = net(s, p)
        # reactants lose v per occurrence; products gain v * pre/post per occurrence
        return {x: (products[x] * pre / post - reactants[x]) * v for x in s}

    return odes
