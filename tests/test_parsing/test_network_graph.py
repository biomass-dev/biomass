import pytest

from biomass.analysis import network_graph
from biomass.construction import Text2Model


@pytest.fixture
def pgv():
    return pytest.importorskip("pygraphviz")


def edge_set(adj, species):
    return {
        (species[i], species[j])
        for i in range(len(species))
        for j in range(len(species))
        if adj[i, j] > 0
    }


class TestText2ModelAdjacencyMatrix:
    def test_binding_edges(self, workdir):
        tm = Text2Model("model.txt")
        tm.match_engine.create_ode()
        m = tm.adjacency_matrix()
        names = tm.species
        i_ab, i_a, i_b = names.index("AB"), names.index("A"), names.index("B")
        assert m[i_ab, i_a] == 1
        assert m[i_ab, i_b] == 1
        assert m[i_a, i_ab] == 1
        assert m[i_b, i_ab] == 1
        assert m.sum() == 4

    def test_matches_ir_adjacency_matrix(self, write_model, build_model):
        text = "A + B <--> AB\nE phosphorylates S --> PS"
        write_model(text)
        tm = Text2Model("model.txt")
        tm.match_engine.create_ode()
        m_leg = tm.adjacency_matrix()
        legs = edge_set(m_leg, tm.species)

        model = build_model(text)
        m_ir = model.adjacency_matrix()
        names = model.species_names()
        irs = edge_set(m_ir, names)

        assert legs == irs


class TestBuildGraph:
    def test_build_graph_nodes_and_edges(self, pgv):
        import numpy as np

        adj = np.array(
            [
                [0, 0, 0],
                [1, 0, 1],
                [0, 0, 0],
            ]
        )
        species = ["S", "PS", "E"]
        graph = network_graph.build_graph(adj, species)
        assert set(graph.nodes()) == {"S", "PS", "E"}
        edges = {tuple(e) for e in graph.edges()}
        assert edges == {("S", "PS"), ("E", "PS")}

    def test_text2model_graph_uses_build_graph(self, workdir, pgv):
        tm = Text2Model("model.txt")
        tm.match_engine.create_ode()
        graph = tm.graph
        assert set(graph.nodes()) == {"A", "B", "AB"}
        edges = {tuple(e) for e in graph.edges()}
        assert edges == {("A", "AB"), ("B", "AB"), ("AB", "A"), ("AB", "B")}
