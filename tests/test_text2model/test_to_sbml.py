import pytest

from biomass import Text2Model

libsbml = pytest.importorskip("libsbml")

TEXT = """\
A + B <--> AB | kf=2, kr=3
@obs Total: u[A] + u[B]
@sim tspan: [0, 50]
@sim condition c1: init[A] = 1.5
@sim condition c2: init[A] = 2.0
"""


def _load(tmp_path, text=TEXT, engine="parse"):
    path = tmp_path / "model.txt"
    path.write_text(text, encoding="utf-8")
    return Text2Model(str(path), engine=engine)


def test_exports_all_conditions_by_default(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _load(tmp_path).to_sbml("sbml_out")
    assert sorted(p.name for p in (tmp_path / "sbml_out").iterdir()) == ["c1.xml", "c2.xml"]


def test_condition_filter(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _load(tmp_path).to_sbml("sbml_out", conditions=["c2"])
    assert [p.name for p in (tmp_path / "sbml_out").iterdir()] == ["c2.xml"]


def test_unknown_condition_raises_before_writing(tmp_path):
    t2m = _load(tmp_path)
    with pytest.raises(ValueError, match="c3"):
        t2m.to_sbml("sbml_out", conditions=["c1", "c3"])
    assert not (tmp_path / "sbml_out").exists()


def test_no_conditions_writes_single_model_xml(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    _load(tmp_path, "A <--> B | kf=2, kr=1\n").to_sbml("sbml_out")
    assert [p.name for p in (tmp_path / "sbml_out").iterdir()] == ["model.xml"]


def test_requires_parse_engine(tmp_path):
    with pytest.raises(RuntimeError):
        _load(tmp_path, engine="match").to_sbml("sbml_out")


def test_duplicate_formations_rejected(tmp_path):
    t2m = _load(
        tmp_path,
        "A + B <--> AB | kf=2, kr=3\nAB <--> B + A | kf=1, kr=2\n",
    )
    from biomass.construction.matching.thermodynamic_restrictions import DuplicateError

    with pytest.raises(DuplicateError):
        t2m.to_sbml("sbml_out")


def test_reflects_load_params(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    t2m = _load(tmp_path)
    t2m.load_params({"kf1": 3.1415926})
    t2m.to_sbml("sbml_out")
    assert "3.1415926" in (tmp_path / "sbml_out" / "c1.xml").read_text()


def test_reflects_calc_steady_state(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    t2m = _load(tmp_path, "A + B <--> AB | kf=2, kr=3 | A=1, B=2\n")
    t2m.calc_steady_state()
    t2m.to_sbml("sbml_out")
    doc = libsbml.readSBMLFromString((tmp_path / "sbml_out" / "model.xml").read_text())
    model = doc.getModel()
    ab = next(
        model.getSpecies(i)
        for i in range(model.getNumSpecies())
        if model.getSpecies(i).getId() == "AB"
    )
    expected = [s.initial_value for s in t2m.model.species.values()][t2m.species.index("AB")]
    assert ab.getInitialConcentration() == pytest.approx(expected)


def test_valid_sbml(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    t2m = _load(tmp_path)
    t2m.to_sbml("sbml_out")
    doc = libsbml.readSBMLFromString((tmp_path / "sbml_out" / "c1.xml").read_text())
    assert doc.getLevel() == 3 and doc.getVersion() == 2
    assert doc.getNumErrors() == 0
