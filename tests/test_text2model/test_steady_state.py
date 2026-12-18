import importlib
import sys

import pytest

from biomass import Text2Model


def _load(tmp_path, text):
    path = tmp_path / "model.txt"
    path.write_text(text, encoding="utf-8")
    return Text2Model(str(path), engine="parse")


def test_binding_conserves_mass(tmp_path):
    t2m = _load(tmp_path, "A + B <--> AB | kf=2, kr=3 | A=1, B=2\n")
    steady_state = t2m.calc_steady_state()
    a, b, ab = (steady_state[t2m.species.index(n)] for n in ("A", "B", "AB"))
    assert a + ab == pytest.approx(1)
    assert b + ab == pytest.approx(2)
    assert 2 * a * b == pytest.approx(3 * ab, rel=1e-2)
    assert [s.initial_value for s in t2m.model.species.values()] == steady_state


def test_constrained_parameters(tmp_path):
    t2m = _load(tmp_path, "A <--> B | kf=2, kr=1 | A=1\nC <--> D | 1 | C=1\n")
    steady_state = t2m.calc_steady_state()
    c, d = (steady_state[t2m.species.index(n)] for n in ("C", "D"))
    assert d / c == pytest.approx(2, rel=1e-2)


def test_fixed_species_keeps_value(tmp_path):
    t2m = _load(tmp_path, "A + B <--> AB | kf=2, kr=3 | fixed A=1, fixed B=2\n")
    ss = t2m.calc_steady_state()
    assert ss[t2m.species.index("A")] == pytest.approx(1)
    assert ss[t2m.species.index("B")] == pytest.approx(2)


def test_raises_when_simulation_fails(tmp_path, monkeypatch):
    import biomass.construction.text2model as m

    monkeypatch.setattr(m, "get_steady_state", lambda *a, **k: [])
    t2m = _load(tmp_path, "A <--> B | kf=2, kr=1 | A=1\n")
    with pytest.raises(RuntimeError, match="non-converged"):
        t2m.calc_steady_state()


def test_requires_parse_engine(tmp_path):
    path = tmp_path / "model.txt"
    path.write_text("A --> B\n", encoding="utf-8")
    with pytest.raises(RuntimeError):
        Text2Model(str(path)).calc_steady_state()


def test_convert_emits_steady_state_as_initial_conditions(tmp_path, monkeypatch):
    t2m = _load(tmp_path, "A + B <--> AB | kf=2, kr=3 | A=1, B=2\n")
    steady_state = t2m.calc_steady_state()

    monkeypatch.chdir(tmp_path)
    t2m.convert(overwrite=True)

    sys.path.insert(0, str(tmp_path))
    try:
        ode = importlib.import_module("model.ode")
        rendered = dict(zip(ode.V.NAMES, ode.initial_values()))
    finally:
        sys.modules.pop("model", None)

    assert len(steady_state) == len(rendered)
    for name, value in zip(t2m.species, steady_state):
        assert rendered[name] == pytest.approx(value)
