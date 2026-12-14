import shutil

import pytest

from biomass.construction.parsing.render import render_model

LANGS = ["python", "julia"]
EXTENSION = {"python": ".py", "julia": ".jl"}
EXPECTED_FILES = {
    "python": [
        "__init__.py",
        "ode.py",
        "reaction_network.py",
        "observable.py",
        "search_param.py",
        "problem.py",
        "viz.py",
        "name2idx/__init__.py",
        "name2idx/parameters.py",
        "name2idx/species.py",
    ],
    "julia": [
        "ode.jl",
        "observable.jl",
        "simulation.jl",
        "search_param.jl",
        "experimental_data.jl",
        "problem.jl",
        "name2idx/parameters.jl",
        "name2idx/species.jl",
    ],
}


def test_lang_validation(ir_model, tmp_path):
    with pytest.raises(ValueError, match="lang must be one of"):
        render_model(ir_model, str(tmp_path), lang="r")


@pytest.mark.parametrize("lang", LANGS)
def test_all_files_present(ir_model, tmp_path, lang):
    dest = tmp_path / "model"
    render_model(ir_model, dest, lang=lang)
    for name in EXPECTED_FILES[lang]:
        assert (dest / name).is_file(), f"missing {name}"


@pytest.mark.parametrize("lang", LANGS)
def test_languages_are_not_mixed(ir_model, tmp_path, lang):
    dest = tmp_path / "model"
    render_model(ir_model, dest, lang=lang)
    other = "julia" if lang == "python" else "python"
    other_ext = EXTENSION[other]

    for file in dest.rglob(f"*{other_ext}"):
        assert False, f"unexpected {file.name} in {lang} model"


@pytest.mark.parametrize("lang", LANGS)
class TestDuplicateBinding:
    def test_renderer_raises_duplicate_error(
        self, duplicate_binding_path, tmp_path, lang, build_model
    ):
        from biomass.construction.parsing.thermodynamics import DuplicateError

        model = build_model(duplicate_binding_path.read_text())
        assert len(model.reactions) == 2
        with pytest.raises(DuplicateError, match="Duplicate binding-dissociation"):
            render_model(model, tmp_path / "model", lang=lang)

    def test_prev_renderer_raises_duplicate_error(self, duplicate_binding_path, tmp_path, lang):
        from biomass.construction import Text2Model
        from biomass.construction.matching.thermodynamic_restrictions import (
            DuplicateError,
        )

        src = tmp_path / f"prev_{duplicate_binding_path.stem}.txt"
        shutil.copy(duplicate_binding_path, src)
        with pytest.raises(DuplicateError, match="Duplicate binding-dissociation"):
            Text2Model(str(src), lang=lang).convert()
