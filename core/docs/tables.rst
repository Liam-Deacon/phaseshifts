Bring your own radial data
==========================

Bring a density to keep the crystal calculation. Bring a potential to
skip straight to scattering. Compare a copy of the copper table with
the original before replacing any values.

.. figure:: notebooks/figures/crystal.svg
   :alt: Scattering needs the radial curve inside each boundary and the constant outside.

   Scattering needs the radial curve inside each boundary and the constant outside.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
   * - Build a crystal
     - ``Atom`` and ``crystal`` below
   * - Use a known field
     - ``Potential`` and ``phases`` below

Start from a density
--------------------

Use this route to keep your own free atoms and build a crystal. A
**mesh** is the list of radii where you know the values. The following
example uses the library's own table so you can check the units before
substituting yours.

.. testcode::

   import numpy as np
   import phaseshifts_core as ps

   source = ps.free_atom(29)
   r = source.r_bohr
   n = source.density_per_bohr3
   atom = ps.Atom(r, n, protons=29, electrons=29, length_unit="bohr")
   a = 3.615 / 2
   cell = [[0, a, a], [a, 0, a], [a, a, 0]]
   solid = ps.crystal([atom], cell, [ps.Site([0, 0, 0], 0)],
                      length_unit="angstrom")
   assert not solid.warnings

Use the density per volume for both spins. If the file contains electrons
per radial interval, divide the radial distribution by :math:`4\pi r^2`.
For lengths in angstroms the density must be electrons per cubic angstrom.
The crystal can use a different length unit from the density table.

Supply at least seven increasing positive radii. Start at or before
``first_radius_bohr``. Aim for a logarithmic spacing of 0.0125 and
less than 1e-7 electrons beyond the end. The code interpolates log
density against log radius. Noise in the tail can truncate the table.
Check ``solid.spheres[0].table_end_bohr`` and :doc:`checks`.

Printed density tables lose digits. A table from another program may
need ``max_error_hartree=3e-3`` in ``crystal`` instead of the default
1e-5 Hartree.

Check the units, electron count and tail first. Ask for
more digits if possible. A higher limit accepts a larger estimated
error. It cannot recover the missing digits.

Record
``solid.summary.error_hartree`` and check how the phases change with
a finer table if one is available.

.. raw:: html

   <details><summary>Check yourself. Does a radius in Bohr imply density per angstrom cubed?</summary>
   Use electrons per cubic Bohr on that mesh. Convert both columns together.
   </details>

Start from a potential
----------------------

Skip both earlier steps if you know the spherical potential energy.
Here is a finite attractive well. Its depth is 0.1 Hartree and its
radius is 2 Bohr. Its energy zero is the exterior potential.

.. testcode::

   r = np.linspace(0.01, 2.1, 211)
   v = np.full_like(r, -0.1)
   well = ps.Potential(r, v, 2, charge=0,
                       length_unit="bohr", energy_unit="hartree")
   table = ps.phases(well, [1, 2], 3, energy_unit="hartree")
   assert np.isfinite(table.mean_rad).all()

Give :math:`V`, not :math:`rV`. Set ``charge=0`` for a finite potential.
If it approaches :math:`-Z/r` in atomic units use nuclear charge `Z`,
even for an ion. The origin check cannot find a unit error in a finite
potential. One Hartree equals two Rydbergs.

Omit zero from the mesh. The sphere radius must exceed the first point.
Keep the curve smooth through the last point even beyond the sphere.
The solver cuts the potential at the boundary after fitting the curve.
By default the last point must reach the boundary.

``extend=True``
allows one extra interval.

.. raw:: html

   <details><summary>Check yourself. Can I fill points beyond the edge with zeros?</summary>
   No. A sudden jump distorts the spline inside the sphere.
   </details>

Check a round trip
------------------

The Coulomb column has no exchange or zero shift. Use ``v_hartree``
for scattering. This reproduces the result of ``solid.potential(0)``.

.. testcode::

   data, site = solid.curves(0), solid.spheres[0]
   copy = ps.Potential(data.r_bohr, data.v_hartree, site.radius_bohr,
                       charge=site.charge, length_unit="bohr", energy_unit="hartree")
   energies = solid.energies_hartree([100], energy_unit="ev")
   def solve(potential):
       return ps.phases(potential, energies, 5, energy_unit="hartree").mean_rad
   assert abs(solve(copy)[0, 0] - 1.410117) < 1e-6
   np.testing.assert_array_equal(solve(copy), solve(solid.potential(0)))

.. raw:: html

   <details><summary>Check yourself. What should the copied copper table give?</summary>
   At 100 eV, the s phase is 1.41012 rad. The two tables should agree exactly.
   </details>

**Common mistakes**

.. list-table::
   :header-rows: 1

   * - Symptom
     - Cause
     - Remedy
   * - Wrong count
     - Radial weight present
     - Divide by 4πr²
   * - Wrong phase
     - Bare Coulomb column
     - Use ``v_hartree``

Next, :doc:`check the estimates <checks>`.
