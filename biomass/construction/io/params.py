import ast
import csv
import os
from pathlib import Path

import numpy as np

ParamsDict = dict[str, float]


def _parse_csv(path: str) -> ParamsDict:
    with open(path, encoding="utf-8-sig", newline="") as f:
        rows = [r for r in csv.reader(f) if r]
    if (
        not rows
        or rows[0][0].strip().lower() != "parameter"
        or rows[0][1].strip().lower() != "value"
    ):
        raise ValueError(
            f"{path}: expected a CSV header 'parameter,value'; "
            "use export_fitted_params() to produce the file from a biomass model directory."
        )
    return {name.strip(): float(value) for name, value in rows[1:]}


def _write_csv(path: str, params: ParamsDict) -> None:
    with open(path, "w", encoding="utf-8-sig", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["parameter", "value"])
        for name, value in params.items():
            writer.writerow([name, value])


def _extract_param_names(path: str) -> list[str]:
    """Extract the NAMES literal from a rendered name2idx/parameters.py."""
    tree = ast.parse(Path(path).read_text(encoding="utf-8"))
    for node in tree.body:
        if isinstance(node, ast.AnnAssign):
            targets = [node.target]
        elif isinstance(node, ast.Assign):
            targets = node.targets
        else:
            continue
        if node.value is None:
            continue

        if any(isinstance(t, ast.Name) and t.id == "NAMES" for t in targets):
            return list(ast.literal_eval(node.value))

    raise ValueError(f"{path}: could not find the NAMES assignment.")


def _extract_idx_params(path: str, names: list[str]) -> list[int]:
    """Extract the estimated-parameter indices from a rendered search_param.py."""
    tree = ast.parse(Path(path).read_text(encoding="utf-8"), filename=path)
    idx_by_name = {name: i for i, name in enumerate(names)}

    for node in ast.walk(tree):
        if isinstance(node, ast.Assign):
            targets = node.targets
        elif isinstance(node, ast.AnnAssign):
            targets = [node.target]
        else:
            continue

        if not any(
            isinstance(t, ast.Attribute)
            and t.attr == "idx_params"
            and isinstance(t.value, ast.Name)
            and t.value.id == "self"
            for t in targets
        ):
            continue

        if not isinstance(node.value, ast.List):
            raise ValueError("idx_params is not a list literal")

        result = []
        for e in node.value.elts:
            if not (
                isinstance(e, ast.Attribute)
                and isinstance(e.value, ast.Name)
                and e.value.id == "C"
                and e.attr in idx_by_name
            ):
                raise ValueError(f"Unexpected element on line {e.lineno}: {ast.dump(e)}")
            result.append(idx_by_name[e.attr])

        if len(result) != len(set(result)):
            raise ValueError("Estimated parameter indices are not unique")
        if len(result) == 0:
            raise ValueError("Model has no estimated parameters")

        return result
    raise ValueError(f"{path}: could not find the idx_params assignment.")


def read_optimized_params(model_dir: str, nth_paramset: int | str) -> dict[str, float]:
    """Read the fitted parameter values from an optimized biomass model directory."""
    out_root = os.path.join(model_dir, "out")
    if nth_paramset == "best":
        fitness = {}
        for name in os.listdir(out_root):
            path = os.path.join(out_root, name, "best_fitness.npy")
            if name.isdigit() and os.path.isfile(path):
                fitness[int(name)] = float(np.load(path))
        if not fitness:
            raise FileNotFoundError(f"No best_fitness.npy found in {out_root}.")
        paramset = min(fitness, key=fitness.get)
    else:
        if not isinstance(nth_paramset, int):
            raise ValueError(f"nth_paramset must be 'best' or an integer, got {nth_paramset}")
        paramset = int(nth_paramset)

    generation = np.load(os.path.join(out_root, str(paramset), "generation.npy"))
    indiv = np.load(os.path.join(out_root, str(paramset), f"fit_param{int(generation)}.npy"))

    # recover parameter names and estimation order from the model directory
    root = os.path.abspath(model_dir)
    parameters_file = os.path.join(root, "name2idx", "parameters.py")
    if not os.path.isfile(parameters_file):
        raise ValueError(
            f"{model_dir}: not a biomass python model directory "
            "(could not find name2idx/parameters.py from convert())."
        )
    names = _extract_param_names(parameters_file)

    search_param_file = os.path.join(root, "search_param.py")
    if not os.path.isfile(search_param_file):
        raise ValueError(
            f"{model_dir}: not a biomass python model directory "
            "(could not find search_param.py from convert())."
        )
    estimated = _extract_idx_params(os.path.join(root, "search_param.py"), names)

    if len(indiv) < len(estimated):
        raise ValueError(
            f"{out_root}/{paramset}: fit_param file has {len(indiv)} entries "
            f"but the model expects {len(estimated)} estimated parameters."
        )

    return {names[i]: float(v) for i, v in zip(estimated, indiv[: len(estimated)])}


def read_params(path: str) -> ParamsDict:
    """
    Read a parameter CSV file with header ``parameter,value``.

    Parameters
    ----------
    path : str
        Path to the CSV file.

    Returns
    -------
    dict[str, float]
        A dictionary of parameter names and values.
    """
    return _parse_csv(path)


def export_fitted_params(
    model_dir: str, savedir: str = ".", nth_paramset: int | str = "best"
) -> str:
    """
    Export fitted parameters from an optimized biomass model directory
    (``<model_dir>/out/<nth_paramset>/fit_param<gen>.npy``) as a CSV file that can be
    loaded with :meth:`~biomass.construction.Text2Model.load_params`.

    Parameters
    ----------
    model_dir : str
        Path to the optimized biomass model directory.
    savedir : str, default="."
        Directory to save the exported CSV file.
    nth_paramset : int | str, default="best"
        Which parameter set to export:

        - ``"best"``: the parameter set with the best fitness score.
        - ``int``: the parameter set with the given index.

    Returns
    -------
    str
        Path of the written ``.csv`` file.

    Notes
    -----
    This function exports a single parameter set as a CSV that can be
    reloaded into a model. To export all parameter sets side-by-side (with
    best fitness values and species initial values) as a comparison report
    from a live model object, use
    :meth:`biomass.result.OptimizationResults.to_csv` instead.
    """
    params = read_optimized_params(model_dir, nth_paramset)
    savepath = os.path.join(savedir, f"fitted_params_{nth_paramset}.csv")
    _write_csv(savepath, params)
    return savepath
