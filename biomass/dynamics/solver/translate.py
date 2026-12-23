"""
Translate the right-hand side of a biomass model into a numba-compiled function.

A biomass model computes its right-hand side in ``DifferentialEquation.diffeq``, a method
that uses ``self.flux``, ``self.perturbation`` and the ``C``/``V`` index objects of
``name2idx``; numba cannot compile it as written. This module rewrites the source of
``diffeq`` and of the static methods it calls (``flux``, helpers such as ``_heaviside``):

* ``C.<name>``, ``V.<name>`` and ``NUM`` of the index objects become integer literals;
* a flux dictionary ``v = {}`` becomes a float array, and ``[0] * n`` becomes ``np.zeros(n)``;
* ``self.<static method>(...)`` calls go to compiled copies of those methods;
* the ``if self.perturbation:`` block multiplies the fluxes by factors that are passed
  after the model parameters in the parameter array.

The result is a numba function ``rhs(t, y, p)`` with ``p = [*x, *flux_multipliers]``.
Model code that does anything else either still compiles with numba or raises
:class:`TranslationError`; callers then use the original Python function.
"""

import ast
import hashlib
import inspect
import os
import sys
import tempfile
import textwrap
import types
from collections.abc import Callable, Sequence
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

import numba
import numpy as np
from numba import njit

from .common import JIT_OPTIONS, RHS_SIGNATURE

__all__ = ["TranslationError", "TranslatedRHS", "translate_diffeq"]

# Names used by the generated code; the prefix avoids clashes with model code.
_P = "_jit_p"
_NP = "_jit_np"
_I = "_jit_i"
_RHS = "_jit_rhs"
_HELPER = "_jit_self_{}"
_NJIT = "_jit_njit"
_SIGNATURE = "_jit_signature"
_OPTIONS = "_jit_options"


class TranslationError(Exception):
    """The model code cannot be compiled with numba."""


@dataclass(frozen=True)
class TranslatedRHS:
    """A numba-compiled right-hand side ``rhs(t, y, p)`` and how to build ``p``."""

    rhs: Callable
    n_params: int
    n_flux: int
    has_perturbation: bool
    source: str = field(repr=False)

    def pack(self, x: Sequence[float], perturbation: Optional[dict]) -> Optional[np.ndarray]:
        """Parameter array for :attr:`rhs`, or ``None`` if ``perturbation`` cannot be encoded."""
        p = np.ones(self.n_params + self.n_flux)
        p[: self.n_params] = x
        if self.has_perturbation and perturbation:
            for i, dv in perturbation.items():
                if (
                    isinstance(i, bool)
                    or not isinstance(i, (int, np.integer))
                    or not 0 <= i < self.n_flux
                ):
                    return None
                try:
                    p[self.n_params + i] = dv
                except (TypeError, ValueError):
                    return None
        return p


def _function_def(func: Callable) -> ast.FunctionDef:
    try:
        source = textwrap.dedent(inspect.getsource(func))
    except (OSError, TypeError) as e:
        raise TranslationError(f"source of {func.__qualname__} is not available") from e
    tree = ast.parse(source)
    if len(tree.body) != 1 or not isinstance(tree.body[0], ast.FunctionDef):
        raise TranslationError(f"{func.__qualname__} is not a plain function")
    node = tree.body[0]
    node.decorator_list = []
    node.returns = None
    for arg in node.args.posonlyargs + node.args.args + node.args.kwonlyargs:
        arg.annotation = None
    return node


def _index_objects(node: ast.AST, namespace: dict) -> dict[str, object]:
    """Globals used as ``name.attr`` that look like ``name2idx`` index objects (C, V)."""
    found = {}
    for sub in ast.walk(node):
        if isinstance(sub, ast.Attribute) and isinstance(sub.value, ast.Name):
            name = sub.value.id
            if name in found or name not in namespace:
                continue
            obj = namespace[name]
            if isinstance(getattr(obj, "NAMES", None), (list, tuple)) and isinstance(
                getattr(obj, "NUM", None), int
            ):
                found[name] = obj
    return found


def _is_self_attr(node: ast.AST, self_name: Optional[str], attr: Optional[str] = None) -> bool:
    return (
        self_name is not None
        and isinstance(node, ast.Attribute)
        and isinstance(node.value, ast.Name)
        and node.value.id == self_name
        and (attr is None or node.attr == attr)
    )


def _empty_dict_sizes(node: ast.FunctionDef) -> dict[str, int]:
    """Array sizes for variables initialized with ``{}`` and indexed by integer literals.

    Keys that are only read count too: numba does not check bounds, so the array must
    cover every index used.
    """
    names = {
        target.id
        for sub in ast.walk(node)
        if isinstance(sub, ast.Assign) and isinstance(sub.value, ast.Dict) and not sub.value.keys
        for target in sub.targets
        if isinstance(target, ast.Name)
    }
    sizes = {name: 0 for name in names}
    for sub in ast.walk(node):
        if (
            isinstance(sub, ast.Subscript)
            and isinstance(sub.value, ast.Name)
            and sub.value.id in names
        ):
            key = sub.slice
            if not (
                isinstance(key, ast.Constant)
                and isinstance(key.value, int)
                and not isinstance(key.value, bool)
                and key.value >= 0
            ):
                raise TranslationError(f"'{sub.value.id}' is not indexed by integer literals")
            sizes[sub.value.id] = max(sizes[sub.value.id], key.value + 1)
    return sizes


def _np_call(func: str, *args: ast.expr) -> ast.Call:
    return ast.Call(
        func=ast.Attribute(value=ast.Name(_NP, ast.Load()), attr=func, ctx=ast.Load()),
        args=list(args),
        keywords=[],
    )


class _Rewriter(ast.NodeTransformer):
    def __init__(
        self,
        index_objects: dict[str, object],
        self_name: Optional[str],
        n_params: int = 0,
        n_flux: Optional[int] = None,
    ):
        self.index_objects = index_objects
        self.self_name = self_name
        self.n_params = n_params
        self.n_flux = n_flux
        self.helpers: set[str] = set()
        self.perturbed: Optional[str] = None
        self.dict_sizes: dict[str, int] = {}

    def visit_Attribute(self, node: ast.Attribute) -> ast.AST:
        if isinstance(node.value, ast.Name) and isinstance(node.ctx, ast.Load):
            obj = self.index_objects.get(node.value.id)
            if obj is not None:
                value = getattr(obj, node.attr, None)
                if isinstance(value, int) and not isinstance(value, bool):
                    return ast.copy_location(ast.Constant(value), node)
            if _is_self_attr(node, self.self_name):
                raise TranslationError(f"'{self.self_name}.{node.attr}' cannot be compiled")
        return self.generic_visit(node)

    def visit_Call(self, node: ast.Call) -> ast.AST:
        if _is_self_attr(node.func, self.self_name):
            self.helpers.add(node.func.attr)
            node.func = ast.copy_location(
                ast.Name(_HELPER.format(node.func.attr), ast.Load()), node.func
            )
            node.args = [self.visit(arg) for arg in node.args]
            node.keywords = [self.visit(kw) for kw in node.keywords]
            return node
        return self.generic_visit(node)

    def visit_BinOp(self, node: ast.BinOp) -> ast.AST:
        node = self.generic_visit(node)
        # [c] * n -> np.full(n, c)
        if (
            isinstance(node.op, ast.Mult)
            and isinstance(node.left, ast.List)
            and len(node.left.elts) == 1
            and isinstance(node.left.elts[0], ast.Constant)
            and isinstance(node.left.elts[0].value, (int, float))
            and not isinstance(node.left.elts[0].value, bool)
        ):
            value = float(node.left.elts[0].value)
            if value == 0.0:
                return ast.copy_location(_np_call("zeros", node.right), node)
            return ast.copy_location(_np_call("full", node.right, ast.Constant(value)), node)
        return node

    def visit_Assign(self, node: ast.Assign) -> ast.AST:
        # v = {} -> v = np.zeros(size)
        if (
            isinstance(node.value, ast.Dict)
            and not node.value.keys
            and len(node.targets) == 1
            and isinstance(node.targets[0], ast.Name)
            and node.targets[0].id in self.dict_sizes
        ):
            node.value = ast.copy_location(
                _np_call("zeros", ast.Constant(self.dict_sizes[node.targets[0].id])), node.value
            )
            return node
        return self.generic_visit(node)

    def visit_If(self, node: ast.If) -> ast.AST:
        if not _is_self_attr(node.test, self.self_name, "perturbation"):
            return self.generic_visit(node)
        # if self.perturbation:
        #     for i, dv in self.perturbation.items():
        #         v[i] = v[i] * dv
        if self.n_flux is None:
            raise TranslationError("perturbed fluxes do not come from a static 'flux' method")
        loop = node.body[0] if len(node.body) == 1 else None
        if not (
            not node.orelse
            and isinstance(loop, ast.For)
            and not loop.orelse
            and isinstance(loop.target, ast.Tuple)
            and len(loop.target.elts) == 2
            and all(isinstance(e, ast.Name) for e in loop.target.elts)
            and isinstance(loop.iter, ast.Call)
            and not loop.iter.args
            and not loop.iter.keywords
            and isinstance(loop.iter.func, ast.Attribute)
            and loop.iter.func.attr == "items"
            and _is_self_attr(loop.iter.func.value, self.self_name, "perturbation")
            and len(loop.body) == 1
        ):
            raise TranslationError("unsupported 'self.perturbation' block")
        key, factor = (e.id for e in loop.target.elts)
        stmt = loop.body[0]
        perturbed = None
        if isinstance(stmt, ast.Assign) and len(stmt.targets) == 1:
            target, value = stmt.targets[0], stmt.value
            # ``target`` read back: ``v[i]`` in ``v[i] = v[i] * dv``. ``ctx`` must be given,
            # since Python < 3.13 leaves it out of a node built without it.
            loaded = ast.Subscript(target.value, target.slice, ast.Load())
            if (
                isinstance(value, ast.BinOp)
                and isinstance(value.op, ast.Mult)
                and ast.dump(value.left) == ast.dump(loaded)
                and isinstance(value.right, ast.Name)
                and value.right.id == factor
            ):
                perturbed = target
        elif isinstance(stmt, ast.AugAssign) and isinstance(stmt.op, ast.Mult):
            if isinstance(stmt.value, ast.Name) and stmt.value.id == factor:
                perturbed = stmt.target
        if not (
            isinstance(perturbed, ast.Subscript)
            and isinstance(perturbed.value, ast.Name)
            and isinstance(perturbed.slice, ast.Name)
            and perturbed.slice.id == key
        ):
            raise TranslationError("unsupported 'self.perturbation' block")
        self.perturbed = perturbed.value.id
        # for i in range(n_flux): v[i] = v[i] * p[n_params + i]
        v = perturbed.value.id
        new = ast.parse(
            f"for {_I} in range(min(len({v}), {self.n_flux})):\n"
            f"    {v}[{_I}] = {v}[{_I}] * {_P}[{self.n_params} + {_I}]\n"
        ).body[0]
        return ast.copy_location(new, node)


def _translate_static(name: str, func: Callable) -> ast.FunctionDef:
    node = _function_def(func)
    rewriter = _Rewriter(_index_objects(node, func.__globals__), self_name=None)
    rewriter.dict_sizes = _empty_dict_sizes(node)
    node = rewriter.visit(node)
    node.name = _HELPER.format(name)
    return node


def _returned_dict_size(func: Callable) -> Optional[int]:
    """Size of the flux array returned by ``flux``, if it returns a ``{}`` variable."""
    node = _function_def(func)
    sizes = _empty_dict_sizes(node)
    returned = {
        sub.value.id
        for sub in ast.walk(node)
        if isinstance(sub, ast.Return) and isinstance(sub.value, ast.Name)
    }
    if len(returned) == 1:
        return sizes.get(returned.pop())
    return None


def translate_diffeq(diffeq: Callable, n_params: int) -> TranslatedRHS:
    """
    Compile the bound method ``diffeq(t, y, *x)`` of a biomass model with numba.

    Parameters
    ----------
    diffeq : bound method
        Right-hand side of the model, e.g. ``model.problem.diffeq``.
    n_params : int
        Number of model parameters ``len(x)``.

    Raises
    ------
    TranslationError
        If the code cannot be translated or compiled.
    """
    if not inspect.ismethod(diffeq):
        raise TranslationError("diffeq is not a method of a model object")
    func, obj = diffeq.__func__, diffeq.__self__
    node = _function_def(func)
    args = node.args
    if (
        args.posonlyargs
        or len(args.args) != 3
        or args.vararg is None
        or args.kwonlyargs
        or args.kwarg
        or args.defaults
    ):
        raise TranslationError("diffeq must have the signature diffeq(self, t, y, *x)")
    self_name, t_name, y_name = (a.arg for a in args.args)
    x_name = args.vararg.arg

    flux = inspect.getattr_static(type(obj), "flux", None)
    n_flux = _returned_dict_size(flux.__func__) if isinstance(flux, staticmethod) else None

    rewriter = _Rewriter(_index_objects(node, func.__globals__), self_name, n_params, n_flux)
    rewriter.dict_sizes = _empty_dict_sizes(node)
    node = rewriter.visit(node)

    # def rhs(t, y, p): x = p[:n_params]; ...
    node.name = _RHS
    node.args = ast.arguments(
        posonlyargs=[],
        args=[ast.arg(t_name), ast.arg(y_name), ast.arg(_P)],
        vararg=None,
        kwonlyargs=[],
        kw_defaults=[],
        kwarg=None,
        defaults=[],
    )
    node.body.insert(0, ast.parse(f"{x_name} = {_P}[:{n_params}]").body[0])

    namespace: dict[str, object] = {}
    functions = []
    for name in sorted(rewriter.helpers):
        try:
            attr = inspect.getattr_static(type(obj), name)
        except AttributeError as e:
            raise TranslationError(f"'{self_name}.{name}' is not defined") from e
        if not isinstance(attr, staticmethod):
            raise TranslationError(f"'{self_name}.{name}' is not a static method")
        helper = _translate_static(name, attr.__func__)
        helper.decorator_list = [ast.parse(f"{_NJIT}(**{_OPTIONS})", mode="eval").body]
        functions.append(helper)
        namespace.update(attr.__func__.__globals__)
    namespace.update(func.__globals__)
    node.decorator_list = [ast.parse(f"{_NJIT}({_SIGNATURE}, **{_OPTIONS})", mode="eval").body]
    functions.append(node)

    namespace = {k: v for k, v in namespace.items() if not (k[:2] == "__" == k[-2:])}
    body = "\n\n\n".join(ast.unparse(ast.fix_missing_locations(f)) for f in functions)
    header = [f"# Generated by biomass from {func.__module__}.{func.__qualname__}; do not edit."]
    # Values of the globals used are compiled in, so they must be part of the cache key, and so
    # must the compiler options (numba's own cache key leaves them out).
    header.append(f"# numba options: {JIT_OPTIONS!r}")
    for name, value in _referenced_constants(functions, namespace).items():
        header.append(f"# {name} = {value!r}")
    source = "\n".join(header) + "\n\n\n" + body + "\n"
    namespace.update({_NP: np, _NJIT: njit, _SIGNATURE: RHS_SIGNATURE})
    # A failed compilation can take seconds, so remember it for this version of numba.
    failure = _cache_dir() / f"rhs_{_digest(source)}.numba-{numba.__version__}.failed"
    if failure.is_file():
        raise TranslationError(f"numba could not compile diffeq (see {failure})")
    try:
        try:
            rhs = _load(source, namespace, use_cache=True)
        except Exception:
            # e.g. an unreadable or stale cache entry: compile again without the cache.
            rhs = _load(source, namespace, use_cache=False)
    except Exception as e:
        lines = str(e).strip().splitlines()
        message = f"numba could not compile diffeq: {lines[0] if lines else type(e).__name__}"
        try:
            failure.write_text(f"{message}\n\n{e}\n")
        except OSError:
            pass
        raise TranslationError(message) from e
    return TranslatedRHS(
        rhs=rhs,
        n_params=n_params,
        n_flux=n_flux if rewriter.perturbed is not None else 0,
        has_perturbation=rewriter.perturbed is not None,
        source=source,
    )


def _referenced_constants(functions: list, namespace: dict) -> dict[str, object]:
    constants = {}
    for function in functions:
        for sub in ast.walk(function):
            if isinstance(sub, ast.Name) and isinstance(sub.ctx, ast.Load):
                value = namespace.get(sub.id)
                if isinstance(value, (bool, int, float, complex, str, bytes, tuple)):
                    constants[sub.id] = value
    return dict(sorted(constants.items()))


def _digest(source: str) -> str:
    return hashlib.sha256(source.encode()).hexdigest()[:24]


def _cache_dir() -> Path:
    root = os.environ.get("XDG_CACHE_HOME") or os.path.join(os.path.expanduser("~"), ".cache")
    return Path(root) / "biomass" / "jit"


def _write_source(source: str, digest: str) -> Optional[str]:
    """Store ``source`` in the user cache so numba can cache what is compiled from it."""
    try:
        directory = _cache_dir()
        directory.mkdir(parents=True, exist_ok=True)
        path = directory / f"rhs_{digest}.py"
        # Rewrite only if missing or altered: numba's cache is keyed on the file's mtime.
        if not path.is_file() or path.read_text() != source:
            fd, tmp = tempfile.mkstemp(dir=directory, suffix=".tmp")
            with os.fdopen(fd, "w") as f:
                f.write(source)
            os.replace(tmp, path)
        return str(path)
    except OSError:
        return None


def _load(source: str, namespace: dict, use_cache: bool) -> Callable:
    """Execute the generated module and return its compiled ``rhs``.

    The module is registered in ``sys.modules`` because numba refers to the helper
    functions by module name when it loads compiled code from its cache.
    """
    digest = _digest(source)
    name = f"biomass_jit_rhs_{digest}"
    module = sys.modules.get(name)
    if module is not None:
        return getattr(module, _RHS)
    path = _write_source(source, digest) if use_cache else None
    options = dict(JIT_OPTIONS)
    if path is None:
        options["cache"] = False
    module = types.ModuleType(name)
    module.__dict__.update(namespace)
    module.__dict__[_OPTIONS] = options
    if path is not None:
        module.__file__ = path
    sys.modules[name] = module
    try:
        exec(compile(source, path or f"<{name}>", "exec"), module.__dict__)
    except BaseException:
        del sys.modules[name]
        raise
    return getattr(module, _RHS)
