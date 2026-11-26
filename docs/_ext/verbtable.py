import sys

from docutils import nodes
from docutils.statemachine import StringList
from sphinx.util.docutils import SphinxDirective
from sphinx.util.nodes import nested_parse_with_titles

from biomass.construction.parsing import analyze, parse
from biomass.construction.parsing.printing import LATEX_ALGEBRA, print_expr
from biomass.construction.parsing.reaction_types import DEFAULT_REGISTRY
from tests.test_parsing.verb_cases import VERBS


def lit(s: str) -> str:
    return f"``{s}``"


def label(name: str) -> str:
    # Labels must be unique across the whole project, so namespace them.
    return f"verb-{name.replace('_', '-')}"


class SmallVerbTable(SphinxDirective):
    has_content = False

    def run(self):
        mod = sys.modules.get(next(iter(VERBS.values())).__class__.__module__)
        if mod is not None and getattr(mod, "__file__", None):
            self.env.note_dependency(mod.__file__)

        lines = [
            ".. list-table::",
            "   :header-rows: 1",
            "   :widths: auto",
            "",
            "   * - Reaction verb",
            "     - Example",
        ]
        for name, spec in VERBS.items():
            canonical = DEFAULT_REGISTRY.get_type(name).trigger_tokens[0]
            example = spec.cases[0].text(canonical)
            lines += [
                f"   * - {name.replace('_', ' ')}",
                f"     - {lit(example)}",
            ]

        container = nodes.container()
        nested_parse_with_titles(
            self.state,
            StringList(lines, source="verbtable"),
            container,
        )
        return container.children


class FallbackTable(SphinxDirective):
    has_content = False

    def run(self):
        fallback_examples = [
            ("catalytic", "A {verb} B --> C"),
            ("state_transition", "A is {verb} --> B"),
        ]

        lines = [
            ".. list-table::",
            "   :header-rows: 1",
            "   :align: center",
            "   :width: 90%",
            "   :widths: auto",
            "",
            "   * - Example",
            "     - Reaction type",
            "     - Reactants",
            "     - Direction",
            "     - Products",
            "     - Enzymes",
            "     - Rate law",
        ]
        for name, example_template in fallback_examples:
            example = example_template.format(verb="oogabooga")
            model = analyze(parse(example))
            rxn = model.reactions[0]
            rate_law = print_expr(rxn.rate_equation, LATEX_ALGEBRA)
            reactants = ", ".join(rxn.reactants)
            direction = "\\leftrightarrow" if rxn.reversible else "\\rightarrow"
            products = ", ".join(rxn.products)
            enzymes = ", ".join(rxn.enzymes)
            repressors = ", ".join(rxn.repressors)


            rate_law = rf".. math:: {rate_law}"
            lines += [
                f"   * - {example_template}",
                f"     - {name}",
                f"     - {reactants}",
                f"     - .. math:: {direction}",
                f"     - {products}",
                f"     - {enzymes}",
                f"     - {rate_law}",
            ]

        container = nodes.container()
        nested_parse_with_titles(
            self.state,
            StringList(lines, source="verbtable"),
            container,
        )
        return container.children


class VerbTable(SphinxDirective):
    has_content = False

    def run(self):
        mod = sys.modules.get(next(iter(VERBS.values())).__class__.__module__)
        if mod is not None and getattr(mod, "__file__", None):
            self.env.note_dependency(mod.__file__)

        lines = [
            ".. list-table::",
            "   :header-rows: 1",
            "   :widths: 25 50 15 10",
            "",
            "   * - Reaction type",
            "     - Example",
            "     - Default rate law",
            "     - Parameters",
        ]
        for name, spec in VERBS.items():
            canonical = DEFAULT_REGISTRY.get_type(name).trigger_tokens[0]
            example = spec.cases[0].text(canonical)
            lines += [
                f"   * - :ref:`{name.replace('_', ' ')} <{label(name)}>`",
                f"     - {example}",
                f"     - {spec.default_equation.replace('_', ' ').capitalize()}",
                f"     - .. math:: {', '.join(spec.params)}",
            ]

        lines.append("")
        for name, spec in VERBS.items():
            trigger_tokens = DEFAULT_REGISTRY.get_type(name).trigger_tokens
            title = f"{name.replace('_', ' ')}"
            lines += [
                f".. _{label(name)}:",
                "",
                title,
                "-" * len(title),
                "",
                f"Synonyms: {', '.join(lit(t) for t in trigger_tokens)}",
                "",
                f"Default rate law: {spec.default_equation.replace('_', ' ')}",
                "",
            ]

            # create example table
            table_lines = [
                ".. list-table::",
                "   :header-rows: 1",
                "   :align: center",
                "   :width: 90%",
                "   :widths: auto",
                "",
                "   * - Example",
                "     - Reactants",
                "     - Direction",
                "     - Products",
                "     - Enzymes",
                "     - Repressors",
                "     - Rate law",
            ]
            for case in spec.cases:
                example = case.text(trigger_tokens[0])
                reactants = ", ".join(case.reactants)
                direction = "\\leftrightarrow" if case.reversible else "\\rightarrow"
                products = ", ".join(case.products)
                enzymes = ", ".join(case.enzymes)
                repressors = ", ".join(case.repressors)

                model = analyze(parse(example))
                rxn = model.reactions[0]
                rate_law = print_expr(rxn.rate_equation, LATEX_ALGEBRA)

                rate_law = rf".. math:: {rate_law}"
                table_lines += [
                    f"   * - {example}",
                    f"     - {reactants}",
                    f"     - .. math:: {direction}",
                    f"     - {products}",
                    f"     - {enzymes}",
                    f"     - {repressors}",
                    f"     - {rate_law}",
                ]

            lines += table_lines

        container = nodes.container()
        nested_parse_with_titles(
            self.state,
            StringList(lines, source="verbtable"),
            container,
        )
        return container.children


def setup(app):
    app.add_directive("small-verb-table", SmallVerbTable)
    app.add_directive("fallback-table", FallbackTable)
    app.add_directive("verb-table", VerbTable)
    return {"parallel_read_safe": True, "version": "0.3"}
