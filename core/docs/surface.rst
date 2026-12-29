Choose a surface model
======================

Compare each layer with the bulk at the same energy. Keep distinct
phases near the exposed surface. For a thick crystal, use bulk phases
below this region.

.. figure:: notebooks/figures/4.svg
   :alt: Oxygen changes the surroundings of the upper nickel layers.

   Oxygen changes the surroundings of the upper nickel layers.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
   * - Check a measured height
     - :ref:`Oxygen on nickel <ref-nickel>`
   * - Decide which tables to keep
     - :doc:`Layer comparison <notebooks/4_surface_with_adsorbed_atom>`

Check the interior
------------------

Check the spacing yourself even if the warning disappears. Atoms with
few electrons can hide a wrong spacing.

You need a surface on either side of the bulk-like interior. Three
layers are the minimum for a single bulk type. One interior layer gives
weak evidence. For an isolated monolayer use ``slab="planes"`` without
a bulk. This averages between the planes touching the outermost spheres.

.. raw:: html

   <details><summary>Check yourself. Does a quiet three-layer calculation establish convergence?</summary>
   No. Increase the thickness and compare the top phases and interior again.
   </details>

If the slab contains ions
-------------------------

Match a full repeat of the bulk and one adjacent plane in the middle.
Keep the same orientation, sites, radii and kinds. After one common
translation each site must be within 0.01 Bohr of its bulk position.
Use a short bulk repeat along the normal if the surface layers move.

A **dipole** here is the difference in electron energy between the two
vacuum sides. The cross product of the two vectors points above the slab.
The code warns above an absolute difference of 1e-6 Hartree and stops
above 0.1 Hartree. Check neutrality and both terminations. For a small
dipole the zero is halfway between the sides.

.. raw:: html

   <details><summary>Check yourself. Can I move all layers independently?</summary>
   The ionic calculation needs a bulk repeat and an adjacent plane in the interior.
   </details>

**Common mistakes**

.. list-table::
   :header-rows: 1

   * - Symptom
     - Cause
     - Remedy
   * - Large dipole
     - Different faces
     - Check both terminations
   * - Lower face differs
     - Stack cut short
     - Use bulk for a thick solid

Next, :doc:`export the tables <notebooks/4_surface_with_adsorbed_atom>`.
