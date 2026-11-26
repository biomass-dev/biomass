import pytest

from biomass.construction.parsing.parser import KEYWORDS, Lexer, Token


def lex(text: str) -> list[Token]:
    lexer = Lexer(text)
    tokens = []
    while True:
        tok = lexer.next()
        if tok.type == "EOF":
            return tokens
        tokens.append(tok)


def types(text: str) -> list[str]:
    return [tok.type for tok in lex(text)]


def values(text: str) -> list[str]:
    return [tok.value for tok in lex(text)]


class TestTokenization:
    def test_ident_and_number(self):
        assert types("A 1.5") == ["IDENT", "NUMBER"]
        assert values("A 1.5") == ["A", "1.5"]

    def test_ident_with_digits_and_underscore(self):
        assert values("pERKc_x 1e3 -2.5E-4") == ["pERKc_x", "1e3", "-2.5E-4"]

    @pytest.mark.parametrize(
        "arrow, expected",
        [
            ("-->", "ARROW"),
            ("->", "ARROW"),
            ("--->", "ARROW"),
            ("<-->", "DOUBLE_ARROW"),
            ("<->", "DOUBLE_ARROW"),
        ],
    )
    def test_arrows(self, arrow, expected):
        assert types(f"A {arrow} B") == ["IDENT", expected, "IDENT"]

    def test_symbols(self):
        assert types("( ) [ ] & , + | = : ; @") == [
            "LPAREN",
            "RPAREN",
            "LBRACKET",
            "RBRACKET",
            "AND",
            "COMMA",
            "PLUS",
            "PIPE",
            "EQUALS",
            "COLON",
            "SEMICOLON",
            "AT",
        ]

    def test_whitespace_and_newline(self):
        assert types("A \t B\nC") == ["IDENT", "IDENT", "NEWLINE", "IDENT"]

    def test_comment_token_spans_to_end_of_line(self):
        tokens = lex("A # this is a comment\nB")
        assert tokens[0].type == "IDENT"
        assert tokens[1].type == "COMMENT"
        assert tokens[1].value == "# this is a comment"
        assert tokens[2].type == "NEWLINE"
        assert tokens[3].value == "B"

    def test_token_carries_position(self):
        tokens = lex("AB CD")
        assert (tokens[0].line, tokens[0].start, tokens[0].end) == (1, 0, 2)
        assert (tokens[1].line, tokens[1].start, tokens[1].end) == (1, 3, 5)


class TestKeywordsAndPrepositions:
    @pytest.mark.parametrize("word, kind", KEYWORDS.items())
    def test_keywords(self, word, kind):
        assert types(word) == [kind], f"'{word}' should lex as {kind}"

    @pytest.mark.parametrize(
        "prep",
        [
            "to",
            "from",
            "for",
            "in",
            "on",
            "at",
            "off",
            "into",
            "of",
            "up",
            "down",
            "over",
            "under",
            "between",
            "through",
        ],
    )
    def test_prepositions_are_skipped(self, prep):
        assert values(f"A {prep} B") == ["A", "B"], f"'{prep}' should be skipped"

    def test_translocate_sentence(self):
        assert values("Ac translocates from cyto to nucl") == [
            "Ac",
            "translocates",
            "cyto",
            "nucl",
        ]


class TestLineTracking:
    def test_line_numbers_increment(self):
        tokens = lex("A + B\nC + D\nE")
        assert [tok.line for tok in tokens] == [1, 1, 1, 1, 2, 2, 2, 2, 3]

    def test_line_after_comment(self):
        tokens = lex("A # comment\nB")
        assert tokens[-1].line == 2


class TestErrors:
    # The lexer raises plain SyntaxError; the parser raises ParseError.
    def test_invalid_character_raises(self):
        with pytest.raises(SyntaxError, match="unexpected character"):
            lex("A $ B")

    def test_error_message_points_at_line(self):
        with pytest.raises(SyntaxError) as excinfo:
            lex("A + B\nC $ D")
        message = str(excinfo.value)
        assert "Line 2" in message
        assert "C $ D" in message
        assert "^" in message


class TestReadExpression:
    def test_stops_at_newline(self):
        lexer = Lexer("u[A] + p[k]\nB")
        assert lexer.read_expression() == "u[A] + p[k]"

    def test_stops_at_pipe(self):
        lexer = Lexer("u[A] * 2 | kf=1")
        assert lexer.read_expression() == "u[A] * 2"

    def test_stops_at_eof(self):
        lexer = Lexer("u[A]")
        assert lexer.read_expression() == "u[A]"
