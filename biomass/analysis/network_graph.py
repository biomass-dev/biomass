"""Utilities for constructing and visualizing biological network graphs.

This module provides model-independent helpers for:

* building a directed graph from a species list and adjacency matrix,
* exporting a static Graphviz image, and
* creating an interactive HTML network with PyVis.

An adjacency matrix with shape ``(N, N)`` represents interactions between
``N`` species. A positive entry ``adj_matrix[i, j]`` creates the directed edge
``species[j] -> species[i]``. The matrix can be produced by
:meth:`Text2Model.adjacency_matrix` or the parser's
:meth:`~biomass.construction.parsing.ir.Model.adjacency_matrix` method.

Notes
-----
Graph construction and static rendering require PyGraphviz and Graphviz.
Dynamic rendering requires PyVis.
"""

from __future__ import annotations

import os
from typing import List, Literal, Optional

import numpy as np


def build_graph(adj_matrix: np.ndarray, species: List[str]):
    """Build a directed ``pygraphviz.AGraph`` from an adjacency matrix.

    Nodes are the species names; an edge ``species[j] -> species[i]`` is added
    for every ``adj_matrix[i, j] > 0``.
    """
    try:
        import pygraphviz as pgv
    except ImportError:
        print("pygraphviz and graphviz need to be properly installed for graph generation.")
    graph = pgv.AGraph(directed=True)
    graph.add_nodes_from(species)
    for i, row in enumerate(adj_matrix):
        innode = species[i]
        for j, val in enumerate(row):
            if val > 0:
                outnode = species[j]
                graph.add_edge(outnode, innode)
    return graph


def static_plot(
    graph,
    save_dir: str = "",
    file_name: str = "model_graph.png",
    gviz_args: str = "",
    gviz_prog: Literal["neato", "dot", "twopi", "circo", "fdp", "nop"] = "dot",
) -> None:
    """Saves a static image of the network.

    Static image is created using ``pygraphviz``.

    Parameters
    ----------
    graph : pygraphviz.AGraph
        The directed network graph (see :func:`build_graph`).
    save_dir : string
        Name of the directory in which the image will be stored.
    file_name : string
        Name as which the image of the graph will be stored.
    gviz_args : string, optional, default=""
        Used to specify command line options for gviz, see https://graphviz.org/pdf/dot.1.pdf for available options.
    gviz_prog : {"neato", "dot", "twopi", "circo", "fdp", "nop"}, default="dot"
        Layout engine with which the graph will be arranged. For details see https://graphviz.org/docs/layouts/ .

    Raises
    ------
    ValueError
        If something is passed as the gviz_prog that is not a viable layout program.

    Examples
    --------
    >>> model.static_plot("path/to/", "graph.png")
    Creates graph with dot layout and default options.
    >>> model.static_plot("path/to/", "graph.pdf", gviz_prog="-Nshape=box -Nstyle=filled -Nfillcolor="#ffe4c4" -Edir=none")
    Creates graph with dot layout in pdf file format. Nodes will be rectangular and colored bisque, edges will have no arrows indicating direction.

    """
    if gviz_prog not in (
        available_layout := [
            "neato",
            "dot",
            "twopi",
            "circo",
            "fdp",
            "nop",
        ]
    ):
        raise ValueError(
            f"gviz_prog must be one of [{', '.join(available_layout)}], got {gviz_prog}."
        )
    graph.layout(prog=gviz_prog, args=gviz_args)
    graph.draw(os.path.join(save_dir, file_name))


def dynamic_plot(
    graph,
    save_dir: str = ".",
    file_name: str = "network.html",
    show: bool = True,
    annotate_nodes: bool = True,
    show_controls: bool = False,
    which_controls: Optional[List[str]] = None,
) -> None:
    """Saves a dynamic and interactive image of the network graph.
    Graph is read by ``pyvis``. Using ``pyvis`` a dynamic and interactive representation of the biological network
    is created in html format.

    Parameters
    ----------
    graph : pygraphviz.AGraph
        The directed network graph (see :func:`build_graph`).
    show: bool, default=True
        If :obj:`True` the plot will immediately be displayed in the webbrowser.
    annotate_nodes : bool, default=True
        If :obj:`True` nodes will be scaled according to number of edges and hovering over a node will show interaction partners.
    show_controls : bool, default=False
        If :obj:`True` control buttons will be displayed.
    which_controls : List(str), optional, default=None
        Used to specify which control buttons should be displayed. If empty all buttons will be displayed.

    Examples
    --------
    >>> model.dynamic_plot("path/to/", "graph.html")
    Creates graph and shows interactive graph with default options.
    >>> model.dynamic_plot("path/to/", "graph.html", show=False, show_controls=True, which_controls=["physics", "manipulation", "interaction"])
    Creates interactive graph. Controls for physics, manipulation and interaction will be available.
    """
    try:
        from pyvis.network import Network
    except ImportError:
        print("pyvis package is necessary for dynamic graph generation.")
    if os.path.splitext(file_name)[1] != ".html":
        file_name = file_name + ".html"
    network = Network(directed=True)
    network.add_nodes(graph.nodes())
    network.add_edges(graph.edges())
    if not isinstance(show_controls, bool):
        raise TypeError(f"show_controls is type {type(show_controls)}, needs to be boolean")
    if show_controls:
        network.show_buttons(filter_=which_controls)
    if annotate_nodes:
        neighbor_map = network.get_adj_list()
        for node in network.nodes:
            node["title"] = " Neighbors:\n"
            node["title"] += "\n".join(neighbor_map[node["id"]])
            node["value"] = len(neighbor_map[node["id"]])
    if show:
        network.show(os.path.join(save_dir, file_name))
    else:
        network.save_graph(os.path.join(save_dir, file_name))
