"""Regex/fuzzy-matching machinery for the ``engine="match"`` pipeline.

Modules
-------
:mod:`~biomass.construction.matching.reaction_rules`
    Per-line rule detection and ODE construction (``ReactionRules``).
:mod:`~biomass.construction.matching.thermodynamic_restrictions`
    Cyclic-restriction / detailed-balance analysis
    (``ThermodynamicRestrictions``).
:mod:`~biomass.construction.matching.render`
    Template output for both languages (``MatchTemplateRenderer``).
:mod:`~biomass.construction.matching.template`
    Template files copied into generated model directories.
:mod:`~biomass.construction.matching.julia_template`
    Julia template strings.
:mod:`~biomass.construction.matching.engine`
    ``MatchEngine`` — the standalone engine composing the above.
"""
