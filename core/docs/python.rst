Python reference
================

Build the atom, the crystal and then the phases. Set the unit when
you pass a physical length or energy to a solver. Returned energies
use Hartree.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
   * - Repeat the example
     - :ref:`100 eV input <copper-input>`
   * - Use my own arrays
     - :doc:`Radial data <tables>`
   * - Handle an exception
     - :doc:`Checks <checks>`

.. automodule:: phaseshifts_core

Use a real number or a NumPy array of real numbers. The functions copy
arrays and reject masked values and complex numbers. Remove units from
other libraries after converting them. The result arrays are read-only.

The three solvers release the Python interpreter lock. Other threads can
run. Do not edit an input array while a solver copies it. Python handles
an interrupt after the call finishes. Split long energy scans into batches.

.. raw:: html

   <details><summary>Check yourself. May another thread edit the input during the call?</summary>
   No. The solver can still be copying it.
   </details>

Free atoms
----------

.. autofunction:: configuration
.. autofunction:: free_atom
.. autoclass:: FreeAtom
   :members:

.. autoclass:: AtomSummary
   :members:

.. autoclass:: Level
   :members:

.. raw:: html

   <details><summary>Check yourself. Should I pass the entire free atom result to crystal?</summary>
   Call its atom method to pass the density table.
   </details>

Crystals and slabs
------------------

.. autoclass:: Atom
.. autoclass:: Site
   :members:

.. autofunction:: crystal
.. autoclass:: Crystal
   :members:

.. autoclass:: Summary
   :members:

.. autoclass:: Sphere
   :members:

.. autoclass:: Curves
   :members:

.. raw:: html

   <details><summary>Check yourself. Is a kind index a site index?</summary>
   No. Several sites can use the same density.
   </details>

Scattering
----------

.. autoclass:: Potential
.. autofunction:: phases
.. autofunction:: make_continuous
.. autoclass:: Phases
   :members:

.. raw:: html

   <details><summary>Check yourself. What is the first angular column?</summary>
   Index 0 is the s wave.
   </details>

Errors and warnings
-------------------

.. autoexception:: PhaseShiftError
.. autoexception:: PhaseShiftWarning

**Common mistakes**

.. list-table::
   :header-rows: 1

   * - Symptom
     - Cause
     - Remedy
   * - TypeError
     - Missing unit
     - Check the signature
   * - IndexError
     - Unknown site
     - Count from zero

Next, :doc:`try copper <notebooks/1_first_phase_shifts>`.
