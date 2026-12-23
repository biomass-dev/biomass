import random
import shutil
import warnings
from pathlib import Path

import pytest

from biomass.construction.parsing import ir
from biomass.construction.parsing.analyzer import analyze
from biomass.construction.parsing.parser import parse
from biomass.construction.parsing.reaction_types import DEFAULT_REGISTRY
from biomass.construction.parsing.render import render_model

from .helpers import CUSTOM_WORD, model_dirname, rand_expr

FIXTURES = Path(__file__).parent / "fixtures"
OLD_FIXTURES = Path(__file__).parents[1] / "test_text2model" / "text_files"


# Anchors both engines convert end-to-end. The rich one (PRIMARY_ANCHOR) is the
# reference for simulation-layer parity (observables/conditions/tspan and the
# full integration); the minimal one checks the core model content. The
# duplicate-binding anchor is rejected by both engines with DuplicateError (a
# thermodynamic-restriction violation).
PARITY_ANCHORS = ["Kholodenko1999_2", "abc"]
PRIMARY_ANCHOR = "Kholodenko1999_2"
DUPLICATE_ANCHOR = "duplicate_binding"


SYNTHETIC_TEXT = """\
A translocates to C (0.9, 0.1) <--> B | kf=1, kr=2
C2 translocates to C (0.9, 0.1) <--> B2 | 1
@obs Total: u[A] + u[B]
@sim tspan: [0, 50]
@sim condition c1: init[A] = 1.5; p[kf1] = 2.5
"""

TRANSIENT_TEXT = """\
A <--> B | kf=1, kr=2 | B=5.0
@obs Total: u[A] + u[B]
@sim tspan: [0, 50]
@sim unperturbed: init[A] = 10.0
@sim condition high_kf: p[kf1] = 2.5
@sim condition high_init: init[A] = 3.0
"""

SMALL_MODEL_TEXT = "A + B <--> AB | kf=2, kr=3\n"


@pytest.fixture(scope="session")
def fixture_text():
    def _read(name: str) -> str:
        return (FIXTURES / name).read_text()

    return _read


@pytest.fixture(scope="session")
def fixtures_dir():
    return FIXTURES


@pytest.fixture(scope="session")
def old_fixtures_dir():
    return OLD_FIXTURES


@pytest.fixture(scope="session")
def build_model():
    def _build(text: str, **parse_kwargs) -> ir.Model:
        return analyze(parse(text, **parse_kwargs))

    return _build


@pytest.fixture
def workdir(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "model.txt").write_text(SMALL_MODEL_TEXT)
    return tmp_path


@pytest.fixture
def write_model(workdir):
    def _write(text: str, name: str = "model.txt"):
        (workdir / name).write_text(text)
        return workdir

    return _write


@pytest.fixture(scope="module", params=PARITY_ANCHORS)
def anchor(request):
    return request.param


@pytest.fixture(scope="module")
def ir_model(anchor):
    return analyze(parse((OLD_FIXTURES / f"{anchor}.txt").read_text()))


@pytest.fixture
def primary_anchor_only(anchor):
    if anchor != PRIMARY_ANCHOR:
        pytest.skip(f"simulation-layer parity is checked on the primary anchor ({PRIMARY_ANCHOR})")


@pytest.fixture(scope="module")
def lang():
    return "python"


@pytest.fixture(scope="module")
def matcher_dir(tmp_path_factory, anchor, lang):
    from biomass.construction import Text2Model

    tmp = tmp_path_factory.mktemp("match")
    src = tmp / f"match_{anchor}.txt"
    shutil.copy(OLD_FIXTURES / f"{anchor}.txt", src)
    Text2Model(str(src), lang=lang).convert()
    return tmp / model_dirname(f"match_{anchor}", lang)


@pytest.fixture(scope="module")
def parser_dir(tmp_path_factory, ir_model, anchor, lang):
    dest = tmp_path_factory.mktemp("parser") / model_dirname(f"parser_{anchor}", lang)
    render_model(ir_model, dest, lang=lang)
    return dest


@pytest.fixture(scope="module")
def synthetic_model(build_model) -> ir.Model:
    return build_model(SYNTHETIC_TEXT)


@pytest.fixture(scope="module")
def transient_model(build_model) -> ir.Model:
    return build_model(TRANSIENT_TEXT)


@pytest.fixture(scope="module")
def transient_matcher_dir(tmp_path_factory, lang):
    from biomass.construction import Text2Model

    tmp = tmp_path_factory.mktemp("match_transient")
    src = tmp / f"transient_{lang}.txt"
    src.write_text(TRANSIENT_TEXT)
    Text2Model(str(src), lang=lang).convert()
    return tmp / model_dirname(f"transient_{lang}", lang)


@pytest.fixture(scope="session")
def load_fixture_model(build_model, fixture_text):
    def _load(name: str) -> ir.Model:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return build_model(fixture_text(name))

    return _load


@pytest.fixture
def duplicate_binding_path() -> Path:
    return OLD_FIXTURES / f"{DUPLICATE_ANCHOR}.txt"


@pytest.fixture(scope="session")
def random_exprs() -> list[ir.Expr]:
    return [rand_expr(random.Random(seed)) for seed in range(2000)]


@pytest.fixture(autouse=True)
def _guard_default_registry():
    before = DEFAULT_REGISTRY.copy()
    yield
    after = DEFAULT_REGISTRY
    error_msg = "DEFAULT_REGISTRY was mutated during a test"
    assert before._parse_fns == after._parse_fns, error_msg
    assert before._word_to_spec == after._word_to_spec, error_msg
    assert before._name_to_spec == after._name_to_spec, error_msg


@pytest.fixture
def registry():
    return DEFAULT_REGISTRY.copy()


@pytest.fixture
def registry_with_custom_word(registry):
    registry.register_word({"dissociate": [CUSTOM_WORD]})
    return registry


@pytest.fixture
def restore_default_registry():
    saved = DEFAULT_REGISTRY.copy()
    yield
    DEFAULT_REGISTRY.restore(saved)
