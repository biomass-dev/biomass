import os
import sys

import numpy as np

from biomass import Text2Model, create_model, run_simulation


def test_text2model(sandbox):
    mapk_cascade = Text2Model(sandbox("Kholodenko1999_2.txt"))
    mapk_cascade.convert()
    # test thermodynamic restrictions
    desired = [
        {"10", "11", "12", "9"},
        {"15", "17", "18", "21"},
        {"18", "19", "20", "22"},
        {"18", "19", "20", "22"},
        {"12", "17", "19", "24"},
        {"15", "20", "23", "24"},
        {"12", "21", "22", "23"},
    ]
    actual = [set(restriction) for restriction in mapk_cascade.restrictions]
    for l1 in actual:
        assert l1 in desired
    for l2 in desired:
        assert l2 in actual


def test_run_simulation(sandbox, monkeypatch):
    Text2Model(sandbox("Kholodenko1999_2.txt")).convert()
    monkeypatch.syspath_prepend(os.getcwd())
    try:
        model = create_model("Kholodenko1999_2")
        run_simulation(model)
        simulated_values = np.load(
            os.path.join(model.path, "simulation_data", "simulations_original.npy")
        )
    finally:
        sys.modules.pop("Kholodenko1999_2", None)
    assert np.isfinite(simulated_values).all()
    expected = np.load(os.path.join(os.path.dirname(__file__), "simulations_original_BN.npy"))
    assert np.allclose(simulated_values, expected)
