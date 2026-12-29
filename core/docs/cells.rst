Choose a muffin-tin radius
==========================

A **muffin-tin radius** sets the boundary between a site's spherical
potential and the constant potential between sites. It is a length in
the same unit as the cell. The output radius is always in Bohr.

.. figure:: _static/geometry.svg
   :alt: Equal touching spheres each take half the separation. A slab repeats along its surface, with an adsorbed atom above and bulk layers inside.

   The radius R ends at the sphere boundary. The spacing d runs from
   centre to centre. The slab is a side view.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
   * - Repeat one site
     - :doc:`Copper <notebooks/1_first_phase_shifts>`
   * - Combine kinds
     - :doc:`ZnO and hypothetical CuNi <notebooks/3_compounds_and_alloys>`
   * - Add an adsorbate
     - :doc:`Oxygen on nickel <notebooks/4_surface_with_adsorbed_atom>`

Choose a boundary
-----------------

Leave ``radius=0`` for a first run. Two equal atoms split their distance
equally. For unequal atoms the default uses the point where their free
atom Coulomb potentials agree. The closest constraint wins.

For ions
the code removes the point charge for this construction.

In the :ref:`copper example <radius-model>`, touching spheres give
2.41525 Bohr. At 100 eV the s phase is 1.41012 rad.
Try a smaller radius to test sensitivity. Convert the returned radius
back to the unit of the input sites. Recalculate the constant and the
incident energies as well as the potential.

For every pair, including periodic copies, keep the sum of the radii
at most the distance between centres. Overlap normally stops the run.
``allow_overlap=True`` gives a warning instead. A sphere still cannot
contain another centre. Check how much your conclusion depends on this
choice.

.. raw:: html

   <details><summary>Check yourself. Is half the cube edge always safe?</summary>
   No. The closest copper atoms lie along a face diagonal, less than one edge apart.
   </details>

:doc:`Notebook 2 <notebooks/2_what_changes_the_result>` shows how to
reduce a radius by five per cent and compare the phases.

**Common mistakes**

.. list-table::
   :header-rows: 1

   * - Symptom
     - Cause
     - Remedy
   * - Overlap
     - Wrong distance
     - Check periodic copies
   * - Unexpected radius
     - Unit mismatch
     - Read output in Bohr

Next, :doc:`compare the models <models>`.
