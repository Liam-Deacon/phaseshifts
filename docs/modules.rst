.. _api:

===============
phaseshifts API
===============

Package Contents
----------------

This chapter covers the main modules of the phaseshifts and provides some API documentation
for those wishing to incorporate this package into their own projects.

.. automodule:: phaseshifts
    :members:
    :undoc-members:
    :show-inheritance:

Subpackages
-----------
The main sub packages are listed below:
 * :py:mod:`phaseshifts.gui` - includes all the necessary files for the graphical user interface.
 * :py:mod:`phaseshifts.bvh` - fetches and runs the programs of A. Barbieri and M. A. Van Hove.
 * :py:mod:`phaseshifts.lib` - the old names of these functions, for example ``phaseshifts.lib.libphsh``.

Submodules
----------

phaseshifts.bvh
+++++++++++++++

.. automodule:: phaseshifts.bvh
    :members:
    :show-inheritance:

phaseshifts.atorb
+++++++++++++++++

.. automodule:: phaseshifts.atorb
    :members:
    :undoc-members:
    :show-inheritance:

phaseshifts.conphas
+++++++++++++++++++

.. automodule:: phaseshifts.conphas
    :members:
    :undoc-members:
    :show-inheritance:

phaseshifts.core
++++++++++++++++

.. automodule:: phaseshifts.core
    :members: calculate, run, energy_grid, library, LibraryNotInstalled, AtomPhases, Calculation

phaseshifts.dftatom
+++++++++++++++++++

.. automodule:: phaseshifts.dftatom
    :members: read_dftatom, radial_density

phaseshifts.provenance
++++++++++++++++++++++

.. automodule:: phaseshifts.provenance
    :members: cached_phases, phase_key, verify_record, cache_entries

phaseshifts.elements
++++++++++++++++++++

.. automodule:: phaseshifts.elements
    :members: ELEMENTS, ElementsDict, Element, ElementError
    :exclude-members: description, eleconfig_dict, eleshells, exactmass, neutrons, nominalmass
    :undoc-members:
    :show-inheritance:

phaseshifts.leed
++++++++++++++++

.. automodule:: phaseshifts.leed
    :members:
    :undoc-members:
    :show-inheritance:

phaseshifts.model
+++++++++++++++++

.. automodule:: phaseshifts.model
    :members:
    :undoc-members:
    :show-inheritance:

phaseshifts.phsh
++++++++++++++++

.. automodule:: phaseshifts.phsh
    :members:
    :undoc-members:
    :show-inheritance:
