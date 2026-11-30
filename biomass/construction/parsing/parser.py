import ast
import re
import warnings
from dataclasses import dataclass

from .reaction_types import DEFAULT_REGISTRY, ReactionTypeRegistry
from .syntax import (
    Add,
    ConditionConfig,
    ConditionValue,
    Observable,
    Parameter,
    ParamRef,
    Program,
    Reaction,
    Species,
    SpeciesRef,
    TspanConfig,
)

TOKEN_SPEC = [
    ("DOUBLE_ARROW", r"|".join("<" + "-" * i + ">" for i in range(1, 4))),
    ("ARROW", r"|".join("-" * i + ">" for i in range(1, 4))),
    ("NUMBER", r"-?\d+\.?\d*(?:[eE][-+]?\d+)?"),
    ("IDENT", r"[A-Za-z_][A-Za-z0-9_]*"),
    ("LPAREN", r"\("),
    ("RPAREN", r"\)"),
    ("LBRACKET", r"\["),
    ("RBRACKET", r"\]"),
    ("AND", r"&"),
    ("COMMA", r","),
    ("PLUS", r"\+"),
    ("PIPE", r"\|"),
    ("EQUALS", r"="),
    ("STAR", r"\*"),
    ("COLON", r":"),
    ("SEMICOLON", r";"),
    ("AT", r"@"),
    ("SKIP", r"[ \t]+"),
    ("COMMENT", r"\#.*"),
    ("NEWLINE", r"\n"),
]
MASTER_RE = re.compile("|".join(f"(?P<{name}>{pat})" for name, pat in TOKEN_SPEC))

KEYWORDS = {
    "is": "IS",
    "and": "AND",
    "obs": "OBS",
    "sim": "SIM",
    "rxn": "RXN",
    "add": "ADD",
    "syn": "SYN",
    "species": "SPECIES",
    "param": "PARAM",
    "tspan": "TSPAN",
    "unperturbed": "UNPERTURBED",
    "condition": "CONDITION",
    "const": "CONST",
    "fixed": "FIXED",
    "init": "INIT_REF",
    "u": "U_REF",
    "p": "P_REF",
}

PREPOSITIONS = {
    "to",
    "for",
    "from",
    "up",
    "down",
    "in",
    "on",
    "at",
    "off",
    "into",
    "around",
    "among",
    "between",
    "of",
    "over",
    "above",
    "below",
    "under",
    "through",
    "across",
    "along",
    "near",
    "beside",
}

# Keywords that are reference words in specific positions (u[...], p[...],
# init[...]) but are also allowed as ordinary names (species, parameter,
# observable, condition). The reference form is unambiguous because it is
# always followed by '['; in a name position the same word is a plain name.
NAMEABLE_KEYWORDS = ("U_REF", "P_REF", "INIT_REF")

ALLOWED_NODES = (
    ast.Expression,
    ast.BinOp,
    ast.UnaryOp,
    ast.Add,
    ast.Sub,
    ast.Mult,
    ast.Div,
    ast.Pow,
    ast.USub,
    ast.UAdd,
    ast.Constant,
    ast.Name,
    ast.Subscript,
    ast.Load,
)


@dataclass
class Token:
    type: str
    value: str
    line: int
    start: int
    end: int

    def __repr__(self):
        return f"{self.type}({self.value!r})@{self.line}[{self.start}:{self.end}]"


class Lexer:
    def __init__(self, text: str):
        self.text: str = text
        self.pos: int = 0
        self.line: int = 1
        self._peeked_token: Token | None = None

    def next(self) -> Token:
        if self._peeked_token is not None:
            tok = self._peeked_token
            self._peeked_token = None
            return tok
        return self._lex_token()

    def peek(self) -> Token:
        if self._peeked_token is None:
            self._peeked_token = self._lex_token()
        return self._peeked_token

    def _find_line_text_and_point_position(self, start: int, end: int = -1) -> tuple[str, str]:
        line_start = self.text.rfind("\n", 0, start) + 1
        line_end = self.text.find("\n", start)
        if line_end == -1:
            line_end = len(self.text)

        line_text = self.text[line_start:line_end]
        pointer_line = " " * (start - line_start) + "^" * max(1, end - start)
        return line_text, pointer_line

    def _raise_syntax_error(self):
        line_text, pointer_line = self._find_line_text_and_point_position(self.pos)
        pretty_error = f"{'=' * 40} Line {self.line} {'=' * 40}\n{line_text}\n{pointer_line}"

        raise SyntaxError(
            f"Line {self.line}: unexpected character {self.text[self.pos]!r}\n{pretty_error}"
        )

    def _lex_token(self) -> Token:
        if self.pos >= len(self.text):
            return Token("EOF", "", self.line, self.pos, self.pos)

        m = MASTER_RE.match(self.text, self.pos)
        if not m:
            self._raise_syntax_error()
        kind = m.lastgroup
        if kind is None:
            self._raise_syntax_error()

        value = m.group()
        start_pos = self.pos
        self.pos = m.end()
        if kind == "COMMENT":
            # skip tokens until the end of the line
            while self.pos < len(self.text) and self.text[self.pos] != "\n":
                self.pos += 1
            value = self.text[start_pos : self.pos]
            token = Token(kind, value, self.line, start_pos, self.pos)
            return token
        if kind == "SKIP":
            return self._lex_token()
        if kind == "IDENT" and value in PREPOSITIONS:
            return self._lex_token()
        if kind == "IDENT" and value in KEYWORDS:
            kind = KEYWORDS[value]

        token = Token(kind, value, self.line, start_pos, self.pos)
        if kind == "NEWLINE":
            self.line += 1

        return token

    def read_expression(self, stop="\n|"):
        """Read a raw expression from the current position until a stop character.

        The default stop set (newline or ``|``) is used by ``@rxn``/``@obs``
        (the expression runs to the end of the line). ``@sim condition`` values
        pass ``"\n|;"`` so the expression stops at the ``;`` group separator.
        """
        assert self._peeked_token is None, "Cannot read expression while a token is peeked"
        start = self.pos
        while self.pos < len(self.text) and self.text[self.pos] not in stop:
            self.pos += 1

        return self.text[start : self.pos].strip()


class ParseError(SyntaxError):
    pass


class ParseWarning(Warning):
    pass


class Parser:
    def __init__(self, lexer: Lexer, registry: ReactionTypeRegistry = DEFAULT_REGISTRY):
        self.lexer = lexer
        self.registry = registry
        # set when the first @syn directive is seen: the registry is then copied
        # so in-file word registrations don't leak into the caller's registry
        self._syn_active = False
        self.pos = 0

    def _raise_parse_error(self, token: Token, message: str) -> None:
        line_text, pointer_line = self.lexer._find_line_text_and_point_position(
            token.start, token.end
        )
        pretty_error = f"{'=' * 40} Line {token.line} {'=' * 40}\n{line_text}\n{pointer_line}"

        raise ParseError(f"Line {token.line}: {message}\n{pretty_error}")

    def advance(self) -> Token:
        tok = self.lexer.next()
        return tok

    def peek(self) -> Token:
        return self.lexer.peek()

    def check(self, *types: str) -> bool:
        return self.peek().type in types

    def is_ident(self, value: str) -> bool:
        tok = self.peek()
        return tok.type == "IDENT" and tok.value == value

    def expect(self, type_: str) -> Token:
        if not self.check(type_):
            tok = self.peek()
            self._raise_parse_error(tok, f"expected {type_}, got {tok.type} ({tok.value!r})")
        return self.advance()

    def expect_ident(self, value: str) -> Token:
        if not self.is_ident(value):
            tok = self.peek()
            self._raise_parse_error(tok, f"expected '{value}', got {tok.type} ({tok.value!r})")
        return self.advance()

    def check_name(self) -> bool:
        """True if the next token is a name (an IDENT or a nameable keyword)."""
        return self.check("IDENT", *NAMEABLE_KEYWORDS)

    def expect_name(self) -> Token:
        """Consume a name: an IDENT or a nameable keyword (u/p/init)."""
        if not self.check_name():
            tok = self.peek()
            self._raise_parse_error(tok, f"expected a name, got {tok.type} ({tok.value!r})")
        return self.advance()

    def consume_arrow(self) -> bool:
        if self.check("DOUBLE_ARROW"):
            self.advance()
            return True
        self.expect("ARROW")
        return False

    def skip_newlines(self) -> None:
        while self.check("NEWLINE"):
            self.advance()

    def parse_program(self) -> Program:
        prog = Program()
        self.skip_newlines()
        while not self.check("EOF"):
            if self.check("AT"):
                self.parse_annotation(prog)
            elif self.check("COMMENT"):
                self.advance()
            else:
                self.parse_reaction_stmt(prog)
            self.skip_newlines()
        prog.registry = self.registry
        return prog

    def parse_annotation(self, prog: Program) -> None:
        self.expect("AT")
        line = self.lexer.line
        if self.check("OBS"):
            self.advance()
            name = self.expect_name().value
            self.expect("COLON")

            # parse the raw expression for the observable
            raw_expr = self.lexer.read_expression()
            ast_expr = self._parse_raw_expression(raw_expr, line)
            prog.observables.append(Observable(name, raw_expr, ast_expr, line))

        elif self.check("RXN"):
            self.advance()
            subjects = self.parse_species_list()
            reversible = self.consume_arrow()
            rhs = self.parse_species_list()
            self.expect("COLON")
            raw_expr = self.lexer.read_expression()
            ast_expr = self._parse_raw_expression(raw_expr, line)

            rxn = Reaction(
                "user_defined",
                reactants=subjects,
                products=rhs,
                reversible=reversible,
                raw_expression=raw_expr,
                ast_expression=ast_expr,
                line=line,
            )
            self.parse_after_pipe(rxn, prog)
            prog.reactions.append(rxn)

        elif self.check("SIM"):
            self.advance()
            if not self.check("TSPAN", "UNPERTURBED", "CONDITION"):
                tok = self.peek()
                self._raise_parse_error(
                    tok,
                    f"expected 'tspan', 'unperturbed', or 'condition' after '@sim', "
                    f"got {tok.type} ({tok.value!r})",
                )
            config_type = self.advance().type

            if config_type == "TSPAN":
                self.expect("COLON")
                self.expect("LBRACKET")
                values = [int(self.expect("NUMBER").value)]
                self.expect("COMMA")
                values.append(int(self.expect("NUMBER").value))
                self.expect("RBRACKET")

                prog.sim_configs.append(TspanConfig(values, line))

            elif config_type in ("CONDITION", "UNPERTURBED"):
                if config_type == "CONDITION":
                    name = self.expect_name().value
                else:
                    name = "unperturbed"
                self.expect("COLON")
                values = []
                config = ConditionConfig(name, values, line)
                self._parse_condition_group(config)

                while self.check("SEMICOLON"):
                    self.advance()
                    self._parse_condition_group(config)

                prog.sim_configs.append(config)

        elif self.check("ADD"):
            self.advance()
            if self.check("SPECIES"):
                self.advance()
                name = self.expect_name().value
                prog.adds.append(Add("species", name, line))
            elif self.check("PARAM"):
                self.advance()
                name = self.expect_name().value
                prog.adds.append(Add("param", name, line))
            else:
                tok = self.peek()
                self._raise_parse_error(
                    tok,
                    f"unknown add type '{tok.value}'; expected 'species' or 'param'.",
                )

        elif self.check("SYN"):
            syn_tok = self.advance()
            words = [self.expect("IDENT").value]
            while self.check("COMMA"):
                self.advance()
                words.append(self.expect("IDENT").value)
            self.expect("COLON")
            type_name = self.expect("IDENT").value
            try:
                self._register_syn(words, type_name)
            except ValueError as e:
                self._raise_parse_error(syn_tok, f"@syn: {e}")

        else:
            tok = self.peek()
            self._raise_parse_error(tok, f"unknown annotation '@{tok.value}'")

    def _register_syn(self, words: list[str], type_name: str) -> None:
        """Register ``@syn`` words onto an existing reaction type.

        The first ``@syn`` directive copies the registry so the in-file
        registrations don't leak into the caller's registry or
        ``DEFAULT_REGISTRY``; subsequent ``@syn`` directives register into the
        copy. The copy is stored on ``Program.registry`` so ``analyze()`` sees
        the same words.
        """
        if not self._syn_active:
            self.registry = self.registry.copy()
            self._syn_active = True
        self.registry.register_word({type_name: words})

    def parse_species_list(self) -> list[str]:
        # parse `0` as an empty species list
        if self.check("NUMBER") and self.peek().value == "0":
            self.advance()
            return []

        species = self._parse_species_term()
        while self.check("PLUS", "AND"):
            self.advance()
            species.extend(self._parse_species_term())
        return species

    def _parse_species_term(self) -> list[str]:
        # parse a single species term, with an optional leading coefficient
        # (e.g. `2 * A`). A coefficient is a NUMBER followed by STAR; the STAR
        # disambiguates it from a stray number.
        if self.check("NUMBER"):
            # check if coeff is a positive integer
            coeff_str = self.expect("NUMBER").value
            if not coeff_str.isdigit() or int(coeff_str) <= 0:
                tok = self.peek()
                self._raise_parse_error(tok, "a species coefficient must be a positive integer")
            coeff = int(coeff_str)

            self.expect("STAR")
            name = self.expect_name().value
            return [name] * coeff
        name = self.expect_name().value
        return [name]

    def parse_after_pipe(self, rxn: Reaction, prog: Program) -> None:
        if self.check("PIPE"):
            self.advance()
            self._parse_param_section(rxn)

        if self.check("PIPE"):
            self.advance()
            self._parse_initial_condition_section(prog)

    def _parse_param_section(self, rxn: Reaction) -> None:
        if self.check("NUMBER"):
            rxn.param_constrain_line = int(self.expect("NUMBER").value)
            return

        if not self.check("CONST", "IDENT", *NAMEABLE_KEYWORDS):
            return

        const = False
        if self.check("CONST"):
            const = True
            self.advance()
        key = self.expect_name().value
        self.expect("EQUALS")
        value = float(self.expect("NUMBER").value)
        rxn.params[key] = Parameter(key, value, const)

        while self.check("COMMA"):
            self.advance()

            const = False
            if self.check("CONST"):
                const = True
                self.advance()
            key = self.expect_name().value
            self.expect("EQUALS")
            value = float(self.expect("NUMBER").value)
            rxn.params[key] = Parameter(key, value, const)

    def _parse_initial_condition_section(self, prog: Program) -> None:
        if not self.check("FIXED", "IDENT", *NAMEABLE_KEYWORDS):
            return

        line = self.lexer.line

        fixed = False
        if self.check("FIXED"):
            fixed = True
            self.advance()
        name = self.expect_name().value
        self.expect("EQUALS")
        value = float(self.expect("NUMBER").value)
        prog.initial_conditions.append(Species(name, value, fixed, line))

        while self.check("COMMA"):
            self.advance()

            fixed = False
            if self.check("FIXED"):
                fixed = True
                self.advance()
            name = self.expect_name().value
            self.expect("EQUALS")
            value = float(self.expect("NUMBER").value)
            prog.initial_conditions.append(Species(name, value, fixed, line))

    def _parse_condition_group(self, config: ConditionConfig):
        if not self.check("INIT_REF", "P_REF"):
            tok = self.peek()
            self._raise_parse_error(
                tok,
                f"invalid reference; expected 'init': initial condition, "
                f"or 'p': parameter, got {tok.type} ({tok.value!r})\n"
                "Example: `@sim condition my_condition: init[A]=1.0; init[B]=2.0; p[kf]=0.1`",
            )

        ref_type = self.advance().type
        self.expect("LBRACKET")
        ref_name = self.expect_name().value
        self.expect("RBRACKET")
        self.expect("EQUALS")
        raw_expr = self.lexer.read_expression(stop="\n|;")
        if not raw_expr:
            tok = self.peek()
            self._raise_parse_error(tok, "expected a value after '=' in the condition group")
        ast_expr = self._parse_raw_expression(raw_expr, self.lexer.line)

        ref = SpeciesRef(ref_name) if ref_type == "INIT_REF" else ParamRef(ref_name)
        config.values.append(ConditionValue(ref, raw_expr, ast_expr))

    def parse_reaction_stmt(self, prog: Program) -> None:
        line = self.lexer.line
        subjects = self.parse_species_list()

        is_clause = False
        if self.check("IS"):
            self.advance()
            is_clause = True

        spec = self.registry.get(self.peek().value)

        if spec is not None:
            # check if the reaction type requires an 'is' and if it is present
            if spec.requires_is and not is_clause:
                tok = self.peek()
                self._raise_parse_error(
                    tok,
                    f"reaction type '{spec.name}' is missing a required "
                    f"'is' clause; expected 'is {spec.trigger_tokens}'",
                )
            parse_fn = self.registry.get_parse_fn(spec.parse_fn_key)
            rxn = parse_fn(self, subjects, line, spec.name)

        elif self.check("ARROW", "DOUBLE_ARROW"):
            reversible = self.consume_arrow()
            products = self.parse_species_list()
            rxn = self._classify_by_shape(subjects, products, reversible, line)

        elif self.check("IDENT"):
            if is_clause:
                warnings.warn(
                    f"Line {line}: unrecognized 'is' clause verb '{self.peek().value}', "
                    "treating as generic state transition",
                )
                spec = self.registry.get_type("state_transition")
                parse_fn = self.registry.get_parse_fn(spec.parse_fn_key)
            else:
                warnings.warn(
                    f"Line {line}: unrecognized reaction verb '{self.peek().value}', "
                    "treating as generic catalytic reaction",
                )
                spec = self.registry.get_type("catalytic")
                parse_fn = self.registry.get_parse_fn(spec.parse_fn_key)

            rxn = parse_fn(self, subjects, line, spec.name)
        else:
            tok = self.peek()
            self._raise_parse_error(
                tok,
                "expected a reaction verb or arrow after the subject list, "
                f"got {tok.type} ({tok.value!r})",
            )

        self.parse_after_pipe(rxn, prog)
        prog.reactions.append(rxn)

    def _parse_raw_expression(self, raw_expr: str, line: int) -> ast.Expression:
        try:
            tree = ast.parse(raw_expr, mode="eval")
        except SyntaxError as e:
            raise SyntaxError(f"Line {line}: invalid raw expression '{raw_expr}': {e}")
        for node in ast.walk(tree):
            if not isinstance(node, ALLOWED_NODES):
                raise ParseError(
                    f"Line {line}: invalid node {type(node).__name__} "
                    f"in raw expression '{raw_expr}'"
                )

        return tree

    def _classify_by_shape(
        self, reactants: list[str], products: list[str], reversible: bool, line: int
    ) -> Reaction:
        if len(reactants) == 0:
            return Reaction("synthesize", reactants, products, reversible=reversible, line=line)
        if len(products) == 0:
            return Reaction("degrade", reactants, products, reversible=reversible, line=line)
        if len(reactants) >= 2 and len(products) == 1:
            return Reaction("bind", reactants, products, reversible=reversible, line=line)
        if len(reactants) == 1 and len(products) >= 2:
            return Reaction("dissociate", reactants, products, reversible=reversible, line=line)
        return Reaction("state_transition", reactants, products, reversible=reversible, line=line)


def parse(text: str, registry: ReactionTypeRegistry | None = None) -> Program:
    """Parse model text into a ``syntax.Program``.

    Parameters
    ----------
    text : str
        The model text (one reaction or directive per line).
    registry : ReactionTypeRegistry, optional
        The reaction-type registry to use (defaults to the process-wide
        :data:`DEFAULT_REGISTRY`). The parsed ``Program`` carries the registry
        so :func:`analyze` uses the same one.

    Returns
    -------
    syntax.Program
        The parsed program (reactions, observables, simulation configuration,
        and the registry used).
    """
    return Parser(Lexer(text), registry or DEFAULT_REGISTRY).parse_program()
