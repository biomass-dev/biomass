Built-in Reaction Types in Text2Model
=====================================

This page documents the built-in reaction types in the *Text2Model* language.

Each reaction type has a default rate law which is used when converting the Text2Model model definition to an executable ODE model. This also determines the reaction parameters that is configurable in the parameter section of the reaction line.

Under the sections for each reaction type, all the verbs that map to the reaction type (**synonyms**) are listed, along with examples of reaction statements and how they are parsed into reactions.

Other than the reaction types listed below, you can also define :ref:`arrow-only reactions<arrow-only-reactions>` and reactions with :ref:`user-defined rate equations<user-defined-reactions>`.

.. note::
   The information on this page is based on the behavior of the new ``parse`` engine of Text2Model.
   For a list of available reactions in the original ``match`` engine, see :doc:`Available reaction rules</api/reaction_rules>`.

.. verb-table::
