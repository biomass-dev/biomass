import os
import sys

import numpy as np

from biomass import Model, Text2Model, optimize, run_simulation

from .C import BOUNDS, CONDITIONS, EXPERIMENTAL_DATA, INDENT, NORMALIZATION, PPMEK


def _patch_converted_files(model_dir: str) -> None:
    """Patch the converted files to include additional code."""
    with open(os.path.join(model_dir, "ode.py"), mode="r") as f1:
        lines = f1.readlines()
    for line_num, line in enumerate(lines):
        if line.startswith(f"{INDENT}def diffeq(self, t, y, *x):"):
            lines[line_num - 1] = PPMEK
        elif line.startswith(f"{2*INDENT}dydt = [0] * V.NUM"):
            lines[line_num] += CONDITIONS
            break
    else:
        assert False
    with open(os.path.join(model_dir, "ode.py"), mode="w") as f1:
        f1.writelines(lines)

    with open(os.path.join(model_dir, "search_param.py"), mode="r") as f2:
        lines = f2.readlines()
    for line_num, line in enumerate(lines):
        if line.startswith(f"{2*INDENT}search_rgn = convert_scale("):
            lines[line_num - 1] = BOUNDS
            break
    else:
        assert False
    with open(os.path.join(model_dir, "search_param.py"), mode="w") as f2:
        f2.writelines(lines)

    with open(os.path.join(model_dir, "observable.py"), mode="r") as f3:
        lines = f3.readlines()
    for line_num, line in enumerate(lines):
        if line.startswith(f"{2*INDENT}self.normalization: dict = {{}}"):
            lines[line_num] += NORMALIZATION
        elif "y0 = get_steady_state(self.diffeq, y0, tuple(x))" in line:
            lines[line_num] = line.replace(
                "y0 = get_steady_state(self.diffeq, y0, tuple(x))",
                "y0 = get_steady_state(self.diffeq, y0, tuple(x), integrator='vode')",
            )
        elif "sol = solve_ode(self.diffeq, y0, self.t, tuple(x))" in line:
            lines[line_num] = line.replace(
                "sol = solve_ode(self.diffeq, y0, self.t, tuple(x))",
                "sol = solve_ode(self.diffeq, y0, self.t, tuple(x), method='BDF')",
            )
        elif line.startswith(f"{INDENT}def set_data(self)"):
            lines = lines[: line_num + 1]
            lines[line_num] = EXPERIMENTAL_DATA
            break
    else:
        assert False
    with open(os.path.join(model_dir, "observable.py"), mode="w") as f3:
        f3.writelines(lines)


def test_parameter_estimation(sandbox, monkeypatch, workers: int = -1):
    Text2Model(sandbox("fos_model.txt")).convert()
    _patch_converted_files(os.path.join(os.getcwd(), "fos_model"))

    monkeypatch.syspath_prepend(os.getcwd())
    try:
        model = Model("fos_model").create()
        assert len(model.species) == 36
        assert len(model.observables) == 8
        assert len(model.problem.bounds) == 75

        param_idx = 1
        optimize(model, param_idx, optimizer_options={"maxiter": 10, "workers": workers})
        assert os.path.isdir(os.path.join(model.path, "out", str(param_idx)))
        assert run_simulation(model, viz_type=str(param_idx)) is None
        simulation_results = np.load(
            os.path.join(model.path, "simulation_data", "simulations_1.npy")
        )
        assert np.isfinite(simulation_results).all()
        figure_dir = os.path.join(model.path, "figure", "simulation", str(param_idx))
        assert len([f for f in os.listdir(figure_dir) if f.endswith((".pdf", ".png"))]) == len(
            model.observables
        ), ", ".join(os.listdir(figure_dir))
    finally:
        sys.modules.pop("fos_model", None)
