Installation
============

BioMASS supports Python 3.10 or newer.


PyPI
----

Install BioMASS from PyPI using::

   pip install biomass

.. Note::
    If you wish to use `graph visualization functions <https://biomass-core.readthedocs.io/en/latest/tutorial/nfkb.html>`_, install biomass via ``pip install "biomass[graph]"``.
    In that case you will need to manually install `Graphviz <https://www.graphviz.org>`_ (version 2.42 or later).

    The experimental SBML export feature with :func:`render_model<biomass.construction.parsing.render_model>` requires the optional `libSBML <https://sbml.org/software/libsbml/>`_ package for Python (``python-libsbml``).
    To try it out, install biomass with the ``sbml`` extra: ``pip install "biomass[sbml]"``.

Development version
-------------------

If you want the latest development version, install from GitHub using::

   pip install git+https://github.com/biomass-dev/biomass

