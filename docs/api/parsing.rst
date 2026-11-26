The Text2Model parsing pipeline (:py:mod:`biomass.construction.parsing`)
========================================================================

.. automodule:: biomass.construction.parsing

The :doc:`language reference </tutorial/dsl>` describes the text format in detail. The original mechanism exists behind the ``engine="match"`` option (regex/fuzzy matching over :mod:`~biomass.construction.reaction_rules` and :mod:`~biomass.construction.template`) and remains the default; see :ref:`choosing-an-engine`.

.. _parsing-api-reference:

API Reference
-------------

The recommended way to use the pipeline is through the :func:`~biomass.construction.parsing.parse_and_analyze` function:

.. code-block:: python

   from biomass.construction.parsing import parse_and_analyze, ReactionTypeRegistry

   registry = ReactionTypeRegistry()
   registry.register_word({"dissociate": ["releases"]})
   model = parse_and_analyze("my_model.txt", registry)

Converting to BioMASS model
^^^^^^^^^^^^^^^^^^^^^^^^^^^

The :class:`ir.Model<biomass.construction.parsing.ir.Model>` can be converted in to an executable model using the :func:`~biomass.construction.parsing.render_model` function:

.. code-block:: python

   from biomass import create_model, run_simulation
   from biomass.construction.parsing import render_model

   render_model(model, "my_model")  # outputs BioMASS model to my_model/

   # simulate the model with BioMASS
   my_model = create_model("my_model")
   run_simulation(my_model)

The same function can convert the model into other formats based on the value passed to the ``lang`` argument. See :func:`~biomass.construction.parsing.render_model` for details.

Visualizing as graph
^^^^^^^^^^^^^^^^^^^^

It is also possible to visualize the :class:`ir.Model<biomass.construction.parsing.ir.Model>` as a graph (same ``graphviz`` requirements apply, see note in :doc:`/installation`).

.. code-block:: python

   from biomass.analysis.network_graph import build_graph, static_plot, dynamic_plot

   adj = model.adjacency_matrix()
   species = model.species_names()
   graph = build_graph(adj, species)

   static_plot(graph, save_dir="graphs", file_name="my_model.png")
   dynamic_plot(graph, save_dir="graphs", file_name="my_model.html")

The :func:`~biomass.analysis.network_graph.static_plot` and :func:`~biomass.analysis.network_graph.dynamic_plot` accept the same options as :meth:`Text2Model.static_plot<biomass.construction.text2model.Text2Model.static_plot>` and :meth:`Text2Model.dynamic_plot<biomass.construction.text2model.Text2Model.dynamic_plot>`. See :doc:`/tutorial/nfkb` for more details on its options.

Intermediate representation
---------------------------

.. autoclass:: biomass.construction.parsing.ir.Model
   :members:

Parsing
-------

.. autofunction:: biomass.construction.parsing.parse

.. autofunction:: biomass.construction.parsing.analyze

.. autofunction:: biomass.construction.parsing.parse_and_analyze

Reaction types
--------------

The parser maps trigger words (e.g. ``binds``, ``phosphorylates``) to reaction types, and the analyzer maps reaction-type names to rate-equation templates. Both lookups live in a :class:`ReactionTypeRegistry`; the process-wide
:data:`DEFAULT_REGISTRY` is used when no registry is passed to :func:`parse`. New trigger words can be added programmatically with :func:`register_word` (or in-file with the ``@syn`` directive).

.. autoclass:: biomass.construction.parsing.ReactionTypeRegistry
   :members:

.. autoclass:: biomass.construction.parsing.ReactionTypeSpec
   :members:

.. autofunction:: biomass.construction.parsing.register_word

.. autodata:: biomass.construction.parsing.DEFAULT_REGISTRY

Rendering
---------

.. autofunction:: biomass.construction.parsing.render_model

.. note::
   SBML export (``lang="sbml"``) requires the optional ``libsbml`` package (``pip install python-libsbml``); it is not a default dependency.
