Text-to-model conversion (:py:mod:`biomass.construction.text2model`)
--------------------------------------------------------------------

.. autoclass:: biomass.construction.text2model.Text2Model
   :members: convert, to_markdown, to_sbml, load_params, calc_steady_state,
             register_word, model, stoichiometry_matrix,
             species, parameters, reactions, restrictions,
             adjacency_matrix, graph, static_plot, dynamic_plot

.. rubric:: Projected attribute views

.. autoclass:: biomass.construction.text2model.SpeciesNameView
   :members:
   :undoc-members:

.. autoclass:: biomass.construction.text2model.ParameterNameView
   :members:
   :undoc-members:

.. autoclass:: biomass.construction.text2model.ReactionView
   :members:
   :undoc-members:

.. _migrating-text2model:

Migrating the Text2Model API
^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The Text2Model API went through a major restructuring in 0.16.0. Most existing code should keep working, but two arguments have moved and several features are new.

Argument relocation
"""""""""""""""""""

**Language selection**: ``lang`` has moved from the constructor to :meth:`Text2Model.convert <biomass.construction.text2model.Text2Model.convert>`:

.. code-block:: python

   # before (deprecated: raises DeprecationWarning)
   model = Text2Model("my_model.txt", lang="julia")

   # after
   model = Text2Model("my_model.txt")
   model.convert(lang="julia")

**Engine selection**: the ``engine`` keyword moved from :meth:`Text2Model.convert <biomass.construction.text2model.Text2Model.convert>` to the constructor:

.. code-block:: python

   # before (no longer works)
   model = Text2Model("my_model.txt")
   model.convert(engine="parse")

   # after
   model = Text2Model("my_model.txt", engine="parse")  # still defaults to "match"
   model.convert()

``similarity_threshold`` is used by the ``match`` engine only; passing it with ``engine="parse"`` is ignored with a ``UserWarning`` (the parser performs no fuzzy matching).

**Keyword-only constructor**: the constructor is keyword-only; only ``input_txt`` is positional. Everything else must be passed as a keyword argument.

New features
""""""""""""

**Experimental data embedding**: ``convert()`` now accepts ``fitting_data=...`` for embedding experimental data (``parse`` engine only). See :ref:`the relevant note<fitting-data-note>` in :doc:`/tutorial/cfos` for an example.

**Markdown output**: ``num_reactions`` is deprecated on :meth:`Text2Model.to_markdown <biomass.construction.text2model.Text2Model.to_markdown>`; passing it raises a ``DeprecationWarning``; the match engine still truncates based on the value passed while ``engine="parse"`` ignores it. The output layout is now engine-dependent (see the method's documentation).

**New methods**: all ``parse``-engine-only (they raise ``RuntimeError`` with ``engine="match"``):

- :meth:`~biomass.construction.text2model.Text2Model.model` — the parsed intermediate representation (IR); ``convert()`` always renders from its current state.
- :meth:`~biomass.construction.text2model.Text2Model.load_params` — read fitted parameter values (from an optimized model directory, CSV, or a mapping) into the IR.
- :meth:`~biomass.construction.text2model.Text2Model.calc_steady_state` — run the model to steady state and write the converged concentrations back as the species' initial conditions.
- :meth:`~biomass.construction.text2model.Text2Model.to_sbml` — export the model as SBML Level 3 Version 2 documents (experimental; requires ``pip install "biomass[sbml]"``).

**Shared attributes**: the projected attributes :attr:`~biomass.construction.text2model.Text2Model.species`, :attr:`~biomass.construction.text2model.Text2Model.parameters`, :attr:`~biomass.construction.text2model.Text2Model.reactions`, and :attr:`~biomass.construction.text2model.Text2Model.restrictions` now work with both engines; with ``engine="parse"``, ``species``, ``parameters``, and ``reactions`` are list-compatible views over the IR, while ``restrictions`` is computed lazily from the IR and cached.

**Output directories**: ``convert()`` gained a ``savedir`` argument: the model directory (``<name>/``, or ``<name>_jl/`` with ``convert(lang="julia")``) is created inside ``savedir``, which defaults to the current working directory. The ``savedir`` contract is unified across ``convert()``, ``to_markdown()`` (default ``"markdown/"``) and ``to_sbml()`` (default ``"sbml/"``): all three accept ``str | os.PathLike`` (the defaults are relative to the working directory).
