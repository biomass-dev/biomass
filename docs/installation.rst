Installation
============

BioMASS supports Python 3.11 or newer.


PyPI
----

Install BioMASS from PyPI using::

   pip install biomass

.. Note::
    If you wish to use :doc:`graph visualization functions </tutorial/nfkb>`, install biomass via ``pip install "biomass[graph]"``.
    In that case you will need to manually install `Graphviz <https://www.graphviz.org>`_ (version 2.42 or later).

    The experimental SBML export feature (:meth:`Text2Model.to_sbml<biomass.construction.text2model.Text2Model.to_sbml>`) requires the optional `libSBML <https://sbml.org/software/libsbml/>`_ package for Python (``python-libsbml``).
    To try it out, install biomass with the ``sbml`` extra: ``pip install "biomass[sbml]"``.

Development version
-------------------

If you want the latest development version, install from GitHub using::

   pip install git+https://github.com/biomass-dev/biomass

Upgrading from earlier versions
-------------------------------

Version 0.16.0 brought some major changes to the :class:`~biomass.construction.text2model.Text2Model` API: ``lang`` moves from the constructor to :meth:`Text2Model.convert <biomass.construction.text2model.Text2Model.convert>`, and ``engine`` moves into the constructor. ``lang`` keeps working with a ``DeprecationWarning``, ``engine`` must move to the constructor. See :ref:`migrating-text2model` for the full migration guide.
