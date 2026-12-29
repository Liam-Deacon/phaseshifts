Can I trust this result?
========================

A successful run checks numerical consistency. You still need to test
the structure, the physical model and the sampling. Start by checking
one known distance.

.. figure:: notebooks/figures/5.svg
   :alt: The same number in Bohr gives a shorter spacing than in angstroms.

   The same number in Bohr gives a shorter spacing than in angstroms.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
   * - Decode a number
     - :doc:`Status and warning codes <c>`
   * - Try a bad input
     - :doc:`Notebook 5 <notebooks/5_can_I_trust_it>`

Read errors and warnings
------------------------

An exception stops the calculation. A warning leaves a result to
inspect. Python can hide repeated warnings from the same line. Read
``solid.warnings.items()`` after every call to ``crystal``.

.. testcode::

   import phaseshifts_core as ps

   try:
       ps.free_atom(8, -2)
   except ps.PhaseShiftError as error:
       assert error.code == 39
   else:
       raise AssertionError("Expected an unbound ion")

``error.which`` gives indices or quantum numbers when available.
``error.value`` can give the offending value. Look up the numbers in
:doc:`c`. A missing unit gives ``TypeError``. Check shapes and masks
for ``ValueError`` and the site number for ``IndexError``.

.. list-table::
   :header-rows: 1

   * - Signal
     - Check first
   * - Errors 35 to 38
     - Element, shells and electron count. Supply missing configurations.
   * - Errors 39 to 43, 45 or 46
     - Binding, occupations and sphere. Restore default iteration limit.
   * - Error 44
     - Self-test failed after refinement. Save and report the input.
   * - Errors 16 to 18 or warning 1
     - Density units, radial weight and integral
   * - Warnings 2, 4, 8, 16 or 256
     - Distances, constant, empty space, atom size and overlap
   * - Errors 24 to 26, 33 or warnings 32, 64, 128, 512
     - Neutrality, slab vectors, layers, dipole, bulk match and thickness
   * - Errors 29 or 30, warning 1024
     - Five crystal error terms, inner error, units and table precision
   * - Errors 3 to 6 or 10
     - Radii, origin charge, units and positive energies

A diffuse state may extend beyond the available 200 Bohr. See :doc:`models`.
The code rescales densities to the requested count. A correction above
0.001 electrons gives a warning. Rounded :doc:`external tables <tables>`
may need ``max_error_hartree`` near 3e-3.

Inspect radii even without a warning. The copper cell should give
2.41525 Bohr. For a :doc:`slab <surface>`, check the interior too.

.. raw:: html

   <details><summary>Check yourself. Can a plausible constant rule out a unit error?</summary>
   No. Compare the nearest distance with an independent value.
   </details>

Trace the error to a step
-------------------------

1. **Atom.** Halve ``step`` and compare the density and total energy.
   ``total_error_hartree`` and ``level_error_hartree`` are estimates.
   An excited level can be less accurate than the estimate suggests.
2. **Crystal.** Read ``summary.error_hartree``. This covers the constant
   and potentials beyond 0.5 Bohr. Its terms measure table resolution,
   neighbour cutoff, integration, agreement between two averages and
   the table ends. Above ``max_error_hartree`` (default 1e-5) there is
   no result.

   ``inner_error_hartree`` covers all radii and warns above
   0.01 Hartree. Neither covers the atomic model, choice of radii or
   mismatch with the bulk.
3. **Phase.** ``error_rad`` limits the first-order integration and
   rounding error. ``mesh_error_rad`` estimates the effect of fitting
   between points. Repeat with more potential points. A coarse mesh
   can miss a feature completely.

.. raw:: html

   <details><summary>Check yourself. Can I add the crystal and phase estimates?</summary>
   No. Recalculate the phase on a finer potential mesh.
   </details>

Check the spin average and the energy spacing
----------------------------------------------

The total angular momentum index `j` can be `l` + ½ or `l` − ½.
``up_rad`` and ``down_rad`` refer to these two channels. For `l` = 0
only the first exists and the second is a copy. ``coherence`` measures
how well a single phase can represent their average. If it is clearly
below one, retain both phases.

See the :ref:`two arrows for a model resonance <spin-step>`.

A **resonance** is a narrow energy range where the phase changes
rapidly. Sample more densely there. Use :func:`~phaseshifts_core.make_continuous`
on increasing energies without duplicates. Its second result should be much smaller
than π/2.

Halve the energy step and check again. A small step between
samples cannot rule out a missed resonance.

.. raw:: html

   <details><summary>Check yourself. Can a smooth curve still miss a resonance?</summary>
   Yes. A narrow peak can fit between samples.
   </details>

**Common mistakes**

.. list-table::
   :header-rows: 1

   * - Symptom
     - Cause
     - Remedy
   * - Error 39
     - Unbound ion
     - Test neutral atoms
   * - Jump near π
     - Branch change
     - Refine before unwrapping

Next, :doc:`compare measured errors <accuracy>`.
