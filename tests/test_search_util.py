import numpy as np

from biomass.estimation.search_util import convert_scale, initialize_search_param


def test_convert_scale_preserves_search_index_order():
    parameters = ["k1", "k2"]
    species = ["A", "B"]
    param_values = [1.0, 100.0]
    initial_values = [10.0, 1000.0]
    estimated_params = [1, 0]
    estimated_initials = [1, 0]

    search_param = initialize_search_param(
        parameters=parameters,
        species=species,
        param_values=param_values,
        initial_values=initial_values,
        estimated_params=estimated_params,
        estimated_initials=estimated_initials,
    )

    region = np.zeros((2, len(parameters) + len(species)))
    for i, j in enumerate(estimated_params):
        region[0, j] = search_param[i] * 0.1
        region[1, j] = search_param[i] * 10.0
    for i, j in enumerate(estimated_initials):
        region[0, j + len(parameters)] = search_param[i + len(estimated_params)] * 0.5
        region[1, j + len(parameters)] = search_param[i + len(estimated_params)] * 2.0

    bounds = convert_scale(
        region=region,
        parameters=parameters,
        species=species,
        estimated_params=estimated_params,
        estimated_initials=estimated_initials,
    )

    expected = np.log10(
        np.array(
            [
                [10.0, 0.1, 500.0, 5.0],
                [1000.0, 10.0, 2000.0, 20.0],
            ]
        )
    )
    np.testing.assert_allclose(bounds, expected)


def test_convert_scale_empty_selection():
    region = np.zeros((2, 3))
    bounds = convert_scale(
        region=region,
        parameters=["k1", "k2"],
        species=["A"],
        estimated_params=[],
        estimated_initials=[],
    )
    assert bounds.shape == (2, 0)
