Building models from text: the Text2Model language
==================================================

.. contents::

BioMASS can build an executable model from a description of a biochemical system using the Text2Model syntax, originally introduced by the `Pasmopy project <https://github.com/pasmopy/pasmopy>`_ :cite:p:`imoto2022text`. This page will document the syntax and features of the Text2Model language.


In a Text2Model file, each line describes a single reaction, defining its reactants, products, rate law, and parameters.
It can also configure various aspects of the simulation to be conducted in BioMASS, such as the simulation time span, initial concentrations, and the observables.

A minimal model in Text2Model might look like the following:

.. code-block::
   :linenos:

   A + B <--> AB | kf=2, kr=3 | A=1.0, B=2.0
   AB --> C | kf=1
   C is degraded | kf=0.5

   @obs Total_A: u[A] + u[AB]
   @sim tspan: [0, 100]

After saving this as ``my_model.txt``, it can be converted to an executable model with the following code:

.. code-block:: python

   from biomass import Text2Model

   model = Text2Model("my_model.txt")
   model.convert(engine="parse")  # writes my_model/ (or my_model_jl/ for lang="julia")

.. _choosing-an-engine:

Choosing an engine
------------------

:meth:`Text2Model.convert<biomass.construction.text2model.Text2Model.convert>` accepts an ``engine`` keyword:

- ``engine="match"`` (the default): the original regex/fuzzy-matching implementation.
- ``engine="parse"``: the new parsing pipeline (:mod:`~biomass.construction.parsing`), a lexer + parser over an intermediate representation.

The two engines read slightly different dialects of the text. The changes made in the new engine include:

.. list-table::
   :header-rows: 1
   :widths: 10 45 45

   * - Feature
     - ``match`` (default)
     - ``parse``
   * - Matching
     - Legacy regex/fuzzy matching.
     - Uses explicit parsing; unrecognized verbs fall back to generic reaction types with a warning.
   * - Verb forms
     - Accepts some legacy forms, including ``AB is dissociated into A and B``, ``mRNA is translated into Protein``.
     - Use an explicit arrow for those forms: ``AB is dissociated --> A + B``, ``mRNA is translated --> Protein``.
   * - User-defined reactions (``@rxn``)
     - Constraint references (``|5|``) are supported in the parameter section.
     - Line-number parameter constraints not supported. Reference shared parameters directly in the expression.
   * - Arrow symbols
     - Accepts ``→`` and ``⇄`` as well as ASCII arrows.
     - Accepts only ASCII arrows (``-->`` and ``<-->``).
   * - Empty spiecies for reactants/products
     - Accepts ``∅`` as a synonym for ``0``.
     - Use ``0`` to denote no reactants or products.
   * - Output
     - Supports ``lang="python"`` and ``lang="julia"``, and markdown output with ``to_markdown()``.
     - Adds exporting to single markdown file with ``lang="markdown"``, and experimental ``lang="sbml"`` support.
       See :func:`~biomass.construction.parsing.render_model` for details.

The ``engine`` keyword is otherwise transparent: both write the same model directory (``<name>/`` for Python, ``<name>_jl/`` for Julia) and print the same summary. This page will focus on the features that the new ``parse`` engine supports.

For information on how to use the parser pipeline, please refer to its :ref:`API reference<parsing-api-reference>`

Reaction syntax
---------------

A reaction line has three sections: a section defining the **reaction**, and optional sections defining its **parameters** and **initial conditions**. Each section is separated by a *pipe* symbol (``|``):

.. code-block::

   [reaction section] | [parameter section] | [initial condition section]

Reaction section
^^^^^^^^^^^^^^^^

The reaction section contains a single statement describing a reaction and the model species that are involved:

.. code-block::

   A binds B <--> AB

In this example, ``A`` and ``B`` are the **reactants**, and ``AB`` is the **product** of this reaction. ``binds`` is one of the predefined **verbs** that defines the type of the reaction. The arrow (``<-->``) also denotes that this reaction is **reversible**, which will add the reverse reaction to the ODE automatically when converted.

A reaction can also have **modifiers**. Modifiers are species that are involved in the reaction, but are not consumed nor produced by it:

.. code-block::

   R transcribes M, repressed by I

In this reaction, ``R`` and ``I`` are the enzyme and repressor of the reaction, respectively. They both affect the rate of which ``M`` is produced, but their total amount do not change by this reaction.

Verbs and reaction types
""""""""""""""""""""""""

The parser recognises a fixed set of reaction verbs; each maps to a reaction type with a default rate law. The built-in verbs are:

.. small-verb-table::

Each verb corresponds to a reaction type, which has a default rate equation that will be used when converting to an executable model. See :doc:`/builtin_reactions` to understand how each verb determines the reactant and products, and the default rate equations assigned to the reaction types.

The **translocation** reaction is special: it carries the pre/post compartment volumes in parentheses:

.. code-block::

   A translocates to C (0.9, 0.1) <--> B

The volumes scale the forward and reverse rates (and the ODEs) so that mass is conserved across the compartment boundary.

It is also possible to use the ``@rxn`` syntax to define a reaction with a custom rate law; see the :ref:`user-defined reactions<user-defined-reactions>` section below.

Arrows
""""""

The arrow in the reaction statement can denote the **reversibility** of the reaction: ``-->`` is an irreversible reaction; ``<-->`` is reversible.

Note that some verbs do not have an arrow in its syntax (``R transcribes M``, ``M is synthesized``, ``E degrades M``). These reactions are irreversible in the Text2Model language.

Furthermore, Michaelis Menten and Hill equations do not have a defined reverse rate within BioMASS. If a reversible arrow is provided in a reaction that maps to one of the two rate laws, the pipeline will raise a warning and no reverse rate will be set.

.. _arrow-only-reactions:

Arrow-only reactions
""""""""""""""""""""

You can also define a reaction by listing its reactants and products and connecting them with an arrow to indicate the reversibility:

.. code-block::

   A + B <--> AB
   AB + C --> ABC

You can list multiple species by connecting them with a ``+`` or an ``and``. To define reactions without reactants or products, use a single ``0``:

.. code-block::

   0 --> A         # synthesis of A
   A --> 0         # degradation of A

Arrow-only reactions are classified based on their shape:

- No reactants: ``synthesize``
- No products: ``degrade``
- Two or more reactants and one product: ``bind``
- One reactant and two or more products: ``dissociate``
- Everything else: ``state_transition``

Stoichiometry
"""""""""""""

Coefficients can be written with ``*`` (``2 * A``) or as repeated names (``A + A``, ``A and A``). All the following lines define the exact same reactions:

.. code-block::

   2 * A + B --> AAB
   A + A + B --> AAB
   A and A and B --> AAB
   2 * A binds B --> AAB

.. _user-defined-reactions:

User-defined reactions (``@rxn``)
"""""""""""""""""""""""""""""""""

It is possible to define a reaction with a custom rate law using the ``@rxn`` prefix:

.. code-block::

   @rxn [reactants] --> [products]: [custom rate law]

The definition of the stoichiometry of the reaction must follow the prefix. After a separating ``:``, the rate equation is defined as a mathematical expression over the species and parameters of the reaction. For example:

.. code-block::

   @rxn A --> 0: p[Vdeg] * u[A] * u[B] / (p[Kdeg] + u[A])
   @rxn E + S --> E + P: p[Vmax] * u[E] * u[S] / (p[Km] + u[S])

The rate law may reference species (``u[...]``) or parameters (``p[...]``). These can be either completely new or existing ones that are defined in other reactions. See :ref:`expression-syntax<expression-syntax>` for the supported syntax of expressions.

In the new ``parse`` engine, you cannot use the :ref:`constraint reference<constraint-reference>` syntax to constrain the parameters of a `@rxn` reaction. Instead, you can directly reference the parameters you want to tie to within the equation:

.. code-block::
   :linenos:

   @rxn pERKn --> ERKn: p[V5] * u[pERKn] /  ( p[K5] * (1 + u[ppERKn] / p[K6]) + u[pERKn] )    # defines V5, K5, K6
   @rxn ppERKn --> pERKn: p[V5] * u[ppERKn] /  ( p[K6] * (1 + u[pERKn] / p[K5]) + u[ppERKn] )  # uses the same params

- Stoichiometry is defined using the same syntax as the :ref:`arrow only reactions<arrow-only-reactions>`.
- The arrow in this type of reaction can only be ``-->`` (irreversible); a reversible arrow will raise a warning and the reverse rate will not be set.

Parameter section
^^^^^^^^^^^^^^^^^

The parameter section follows the reaction section, separated by a single ``|``. In the parameter section, you can declare the parameter values of the reaction defined in that line:

.. code-block::

   A binds B <--> AB | kf=2, const kr=3
   E phosphorylates AB --> pAB | V=1.5, K=2.0

- The parameters of a given reaction is determined by the rate equation that will be assigned to it; see :doc:`/builtin_reactions` for the complete list.
- A ``const`` prefix marks a parameter as fixed (not estimated): ``| const kf=1, kr=2``.
- All undeclared parameters will be given the default values of ``1.0``. For example, a binding reaction has default ``kf=1`` and ``kr=1``, so ``A + B <--> AB`` is equivalent to ``A + B <--> AB | kf=1, kr=1``.
- Any unrecognized name in the parameter section raises an error. Use the ``@add`` directive to declare extra parameters (see :ref:`@add <@add>`).

.. _constraint-reference:

Constraint references
"""""""""""""""""""""

You can *tie* the parameters of one reaction to another using a bare line number in the parameter section:

.. code-block::
   :linenos:

   R transcribes M1
   R transcribes M2 |1|    # reaction 2 uses the same parameters as reaction 1

In the case above, we are assuming that the transcription rate of both ``M1`` and ``M2`` by ``R`` are the same. In the executable model, the referencing reaction does not define its own parameter values, and will reuse the referenced reaction's parameters instead.

The reactions are indexed by the line they are defined in. Line numbers are 1-based and count every line of the file (including blank lines and comments), so a comment inserted above a reaction shifts the numbers below it.

The ``parse`` engine introduces some changes to the constraint reference syntax:

- Doesn't support constraining a :ref:`user-defined reaction<user-defined-reactions>`'s parameters with this syntax; directly reference the parameters inside the rate law instead.
- Raises an error on self-references (e.g., ``|1|`` on line 1) or chained references (e.g., ``|1|`` on line 2, and ``|2|`` on line 3). For the latter case, you should reference the original line directly instead.

Initial condition section
^^^^^^^^^^^^^^^^^^^^^^^^^

The initial condition section comes after the parameter section. Here, you can define the initial concentrations of model species:

.. code-block::

   A + B <--> AB | kf=1.0, kr=1.2 | A=1.0, B=2.0
   C + D <--> CD || C=1.0, fixed D=1.5                  # you can skip the parameter section with two pipes


- A ``fixed`` prefix marks a species as held constant: ``| fixed A=1.0``, meaning it's concentration will not change during simulation.
- The section can include any species in the model; limiting the list to the reaction participants is a matter of style.

Directives
----------

Directives lines start with a ``@`` and configure the model and simulation conditions.

``@obs`` — observables
^^^^^^^^^^^^^^^^^^^^^^

.. code-block::
   :linenos:

   @obs Total_A: u[A] + u[AB]
   @obs Phospho: u[PS] * (0.22 / 0.94)

Defines a named observable as an expression over the species (``u[...]``) and parameters (``p[...]``). See :ref:`expression-syntax<expression-syntax>` for the supported syntax of expressions.

``@sim`` — simulation configuration
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block::
   :linenos:

   @sim tspan: [0, 5400]
   @sim unperturbed: p[Ligand] = 0
   @sim condition EGF: p[Ligand] = 1
   @sim condition HRG: p[Ligand] = 2; init[A] = 1.5

.. rubric:: Simulation time span: ``@sim tspan: [t_start, t_end]``

Sets the simulation time span. The values must be integers; floats will be converted to integers internally.

.. rubric:: Unperturbed baseline: ``@sim unperturbed: ...``

Defines the untreated baseline used as the starting point for steady-state relaxation (see :ref:`sensitivity analysis<sensitivity-analysis>`). Its assignments use the same syntax as conditions, but they are applied **once** before the conditions-specific assignments: the model is first relaxed to steady state from this baseline, and every named condition then perturbs from that relaxed state.

.. rubric:: Named conditions: ``@sim condition <name>: ...``

Defines a named perturbation condition. Each condition is a list of assignments separated by ``;``; an assignment sets an initial condition (``init[A] = ...``) or a parameter (``p[kf] = ...``) to a value or expression. Assignments within one condition are applied in order, to a fresh copy of the relaxed baseline state.

.. rubric:: Assignment syntax

The left-hand side must be ``init[species]`` to assign an initial concentration, or ``p[parameter]`` to assign a parameter. The right-hand side is a general expression in which species are referenced as ``u[species]`` and parameters as ``p[parameter]``. For example, ``init[A] = 2 * u[B]`` sets the initial concentration of ``A`` to twice ``B``'s initial concentration. Both are read once, before the simulation; the assignment is not a dynamic constraint that holds throughout the simulation. See :ref:`expression-syntax<expression-syntax>` for the supported syntax of expressions.

An assignment **may not reference its own target** (e.g., ``p[kf] = 2 * p[kf]`` or ``init[A] = u[A] + 1``) and assignments within one condition **must not be cyclic** (e.g., ``p[kf1] = p[kf2]; p[kf2] = p[kf1]``); such assignments are rejected with an error naming the offending references (**parse engine only**). References across different conditions are unrestricted, since each condition is applied to a fresh copy of the relaxed baseline state.

.. _@add:

``@add`` — extra species/parameters
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

.. code-block::
   :linenos:

   @add species ppMEKc
   @add param Ligand

Adds a species or parameter that does not appear in any reaction line (e.g. an input species driven externally, or a free parameter).

``@syn`` — register a new verb in-file (parser engine only)
^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^^

The ``@syn`` directive (short for *synonym*) registers a new trigger word as an alias of an existing reaction type.

.. code-block::
   :linenos:

   @syn releases: dissociate
   ES releases <--> E + P

The example above registers the verb ``releases`` as an alias of the existing ``dissociate`` reaction type for the remainder of this file (see :ref:`custom-verbs`). The declaration must appear before any reaction line that uses the new verb. Note that the ``@syn`` directive does not define a new reaction; it only registers a new reaction verb.

.. _expression-syntax:

Expression syntax
-----------------

The expressions used in ``@rxn`` rate laws, ``@obs`` observables, and ``@sim`` assignment values support numeric literals, references, and
arithmetic. They are **not arbitrary Python expressions**. Supported operators are addition (``+``), subtraction (``-``), multiplication (``*``), division (``/``), exponentiation (``**``), and unary plus and minus. Use parentheses to group operations.

References use square brackets around a bare name:

- ``u[A]`` refers to the current concentration of species ``A``.
- ``p[kf1]`` refers to parameter ``kf1``.

For example:

.. code-block::

   @rxn A --> B: p[Vmax] * u[A] / (p[Km] + u[A])
   @obs total_A: u[A] + u[AB]
   @sim condition low_ligand: p[Ligand] = 0.5 * p[baseline]

In ``@sim`` directives, ``init[species]`` is used on the **left-hand side** to assign an initial concentration; ``p[parameter]`` assigns a parameter. The value on the right-hand side can be a number or a supported arithmetic expression.

Function calls (such as ``sqrt(u[A])``), comparisons, strings, and other Python syntax are not supported. In particular, names inside references must be bare identifiers: write ``u[A]``, not ``u["A"]``. Unsupported expressions raise an error rather than being evaluated as Python code.

Comments
--------

You can add comments and annotations within the file using the ``#`` symbol. Everything after the symbol up to the end of the line will be ignored by the parser:

.. code-block::

   A binds B <--> AB    # this is a comment

   # this is another comment
   E phosphorylates AB --> pAB

Be careful when adding full-line comments to a model description; it can shift all the reaction lines below, breaking references that use the reaction line number (e.g., :ref:`constraint-reference`, or parameter references like ``p[kf5]``).

.. _custom-verbs:

Custom reaction verbs and fallbacks
-----------------------------------

New reaction verbs can be mapped onto existing reaction types in two ways:

- **In-file**, with the ``@syn`` directive (see above). The registration is
  scoped to the file being parsed.
- **Programmatically**, with :meth:`~biomass.construction.text2model.Text2Model.register_word`::

      from biomass import Text2Model

      model = Text2Model("my_model.txt")
      model.register_word({"dissociate": ["releases"]})
      model.convert()

When encountering an unrecognized reaction verb, the new ``parse`` engine falls back to two reaction types based on the shape of the statement:

.. fallback-table::

The parser will raise a warning when it falls back; check for typos when that happens unexpectedly.

A complete example
------------------

.. code-block::
   :linenos:

   @rxn ERKc --> pERKc: p[V1] * u[ERKc] / (p[K1] + u[ERKc]) || ERKc=9.60e2
   @rxn pERKc --> ppERKc: p[V2] * u[pERKc] / (p[K2] + u[pERKc]) | const V2=2.20e-1, const K2=3.50e2
   pERKc translocates to nucleus (0.94, 0.22) <--> pERKn | const kf=1.20e-2, const kr=1.80e-2
   ppERKn transcribes PreduspmRNAn
   PreduspmRNAn translocates to cytoplasm --> duspmRNAc
   duspmRNAc is degraded
   duspmRNAc is translated --> DUSPc
   ppERKc phosphorylates DUSPc --> pDUSPc
   pDUSPc is dephosphorylated --> DUSPc
   DUSPc is degraded | const kf=2.57e-4
   DUSPc translocates to nucleus (0.94, 0.22) <--> DUSPn | const kf=2.20e-4, const kr=1.30e-1
   pDUSPc translocates to nucleus (0.94, 0.22) <--> pDUSPn |11|

   @add species ppMEKc
   @add param Ligand

   @obs Phosphorylated_ERKc: u[pERKc] + u[ppERKc]
   @obs Total_DUSP: u[DUSPc] + u[pDUSPc] + u[DUSPn] + u[pDUSPn]

   @sim tspan: [0, 5400]
   @sim unperturbed: p[Ligand] = 0
   @sim condition EGF: p[Ligand] = 1
   @sim condition HRG: p[Ligand] = 2

The full c-Fos model text (63 reactions) is available in the
`repository <https://github.com/biomass-dev/biomass/blob/master/tests/test_text2model/text_files/fos_model.txt>`_;
see :doc:`/tutorial/cfos` for the downstream parameter-estimation workflow.
