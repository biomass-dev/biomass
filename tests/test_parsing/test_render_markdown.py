from pathlib import Path

import pytest

from biomass.construction.parsing.render import render_model

REACTION_HEADER = "|No.|Description|Reactants|Direction|Products|Enzymes|Repressors|Rate law|"
DIFFEQ_HEADER = "|No.|Species|Differential equations|"


def _read(directory: Path) -> str:
    return (directory / "model.md").read_text()


def _table_rows(text: str, header: str) -> list[str]:
    lines = text.splitlines()
    start = lines.index(header)
    rows = []
    for line in lines[start + 2 :]:
        if not line.startswith("|"):
            break
        rows.append(line)
    return rows


def _reaction_rows(text: str) -> list[str]:
    return _table_rows(text, REACTION_HEADER)


def _diffeq_rows(text: str) -> list[str]:
    return _table_rows(text, DIFFEQ_HEADER)


def _column(row: str, index: int) -> str:
    return row.split("|")[index + 1]


@pytest.fixture
def rendered(tmp_path, synthetic_model):
    render_model(synthetic_model, tmp_path / "model", lang="markdown")
    return tmp_path


class TestMarkdownOutputLayout:
    def test_single_file_not_directory(self, tmp_path, synthetic_model):
        dest = tmp_path / "model"
        render_model(synthetic_model, dest, lang="markdown")
        assert (tmp_path / "model.md").is_file()
        assert not dest.is_dir()

    def test_sections_present(self, rendered):
        text = _read(rendered)
        assert "# Model Summary" in text
        assert "## Reactions and Rate Laws" in text
        assert "## Differential Equations" in text
        assert REACTION_HEADER in text
        assert DIFFEQ_HEADER in text

    def test_summary_counts_match_ir(self, rendered, synthetic_model):
        text = _read(rendered)
        assert f"- **Reactions**: {len(synthetic_model.reactions)}" in text
        assert f"- **Species**: {len(synthetic_model.species)}" in text
        assert f"- **Parameters**: {len(synthetic_model.parameters)}" in text

    def test_row_counts_match_ir(self, rendered, synthetic_model):
        text = _read(rendered)
        assert len(_reaction_rows(text)) == len(synthetic_model.reactions)
        assert len(_diffeq_rows(text)) == len(synthetic_model.species)


class TestMarkdownSynthetic:
    def test_rate_laws(self, rendered):
        text = _read(rendered)
        rows = _reaction_rows(text)
        expected = [
            (
                r"|1|translocate|A|<-->|B|||$v_{1} = kf_{1} \cdot [\mathrm{A}] "
                r"- kr_{1} \cdot [\mathrm{B}] \cdot \frac{0.1}{0.9}$|"
            ),
            (
                r"|2|translocate|C2|<-->|B2|||$v_{2} = kf_{2} \cdot [\mathrm{C2}] "
                r"- kr_{2} \cdot [\mathrm{B2}] \cdot \frac{0.1}{0.9}$|"
            ),
        ]
        assert rows == expected, "reaction rows do not match expected"

    def test_diffeqs(self, rendered):
        text = _read(rendered)
        rows = _diffeq_rows(text)
        expected = [
            r"|1|A|$\frac{d[\mathrm{A}]}{dt} = -v_{1}$|",
            r"|2|B|$\frac{d[\mathrm{B}]}{dt} = v_{1} \cdot \frac{0.9}{0.1}$|",
            r"|3|C2|$\frac{d[\mathrm{C2}]}{dt} = -v_{2}$|",
            r"|4|B2|$\frac{d[\mathrm{B2}]}{dt} = v_{2} \cdot \frac{0.9}{0.1}$|",
        ]
        assert rows == expected, "diffeq rows do not match expected"


class TestMarkdownModifier:
    @pytest.fixture
    def rendered(self, tmp_path, build_model):
        text = "E phosphorylates S --> PS\n" "C + D <--> CD\n" "R transcribes M, repressed by I\n"
        render_model(build_model(text), tmp_path / "model", lang="markdown")
        return tmp_path

    def test_rate_laws(self, rendered):
        text = _read(rendered)
        rows = _reaction_rows(text)
        expected = [
            (
                r"|1|phosphorylate|S|-->|PS|E||$v_{1} = \frac{V_{1} \cdot "
                r"[\mathrm{E}] \cdot [\mathrm{S}]}{K_{1} + [\mathrm{S}]}$|"
            ),
            (
                r"|2|bind|C, D|<-->|CD|||$v_{2} = kf_{2} \cdot [\mathrm{C}] "
                r"\cdot [\mathrm{D}] - kr_{2} \cdot [\mathrm{CD}]$|"
            ),
            (
                r"|3|transcribe||-->|M|R|I|$v_{3} = \frac{V_{3} \cdot "
                r"[\mathrm{R}]^{n_{3}}}{K_{3}^{n_{3}} + "
                r"[\mathrm{R}]^{n_{3}} + \frac{[\mathrm{I}]}{KF_{3}}^"
                r"{nF_{3}}}$|"
            ),
        ]
        assert rows == expected, "reaction rows do not match expected"

    def test_diffeqs(self, rendered):
        text = _read(rendered)
        rows = _diffeq_rows(text)
        expected = [
            r"|1|S|$\frac{d[\mathrm{S}]}{dt} = -v_{1}$|",
            r"|2|PS|$\frac{d[\mathrm{PS}]}{dt} = v_{1}$|",
            r"|3|E|$\frac{d[\mathrm{E}]}{dt} = 0.0$|",
            r"|4|C|$\frac{d[\mathrm{C}]}{dt} = -v_{2}$|",
            r"|5|D|$\frac{d[\mathrm{D}]}{dt} = -v_{2}$|",
            r"|6|CD|$\frac{d[\mathrm{CD}]}{dt} = v_{2}$|",
            r"|7|M|$\frac{d[\mathrm{M}]}{dt} = v_{3}$|",
            r"|8|R|$\frac{d[\mathrm{R}]}{dt} = 0.0$|",
            r"|9|I|$\frac{d[\mathrm{I}]}{dt} = 0.0$|",
        ]
        assert rows == expected, "diffeq rows do not match expected"
