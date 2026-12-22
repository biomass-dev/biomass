Construction of executable models from text (:py:mod:`biomass.construction`)
============================================================================

The Text2Model class converts texts and sentences on biochemical systems into an executable
mathematical model. It was originally developed in the `pasmopy project <https://github.com/pasmopy/pasmopy>`_ [1]_ [2]_.

**References**

.. [1] Imoto, H., Yamashiro, S. & Okada, M. A text-based computational framework for patient
        -specific modeling for classification of cancers. iScience 25, 103944 (2022).
.. [2] Imoto, H., Yamashiro, S., Murakami, K. & Okada, M. Protocol for stratification of
        triple-negative breast cancer patients using in silico signaling dynamics.
        STAR Protocols 3, 101619 (2022).

.. toctree::
   :maxdepth: 3

   parsing
   thermodynamic_restrictions
   reaction_rules
   text2model
   template

.. _construction-io-reference:

Input/output helpers
--------------------

These helpers read and write the fitted parameters (CSV or optimized-model directory) and fitting data used by :meth:`Text2Model.load_params<biomass.construction.text2model.Text2Model.load_params>` and :meth:`Text2Model.convert(fitting_data=...)<biomass.construction.text2model.Text2Model.convert>` (``engine="parse"`` only).

.. autofunction:: biomass.construction.io.read_params

.. autofunction:: biomass.construction.io.read_optimized_params

.. autofunction:: biomass.construction.io.export_fitted_params

.. autofunction:: biomass.construction.io.read_fitting_data
