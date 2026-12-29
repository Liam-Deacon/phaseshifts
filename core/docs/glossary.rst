Glossary
========

A site tells you where an atom sits. A kind selects the electron
density to put there. Each site's neighbours can change the phase
shifts.

.. figure:: _static/geometry.svg
   :alt: A sphere belongs to one site. A slab repeats in two directions.

   A sphere belongs to one site. A slab repeats in two directions.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
   * - Check the energy zero
     - :term:`Inner potential`
   * - Understand a phase
     - :term:`Partial wave`
   * - Convert units
     - :ref:`CODATA <ref-units>`

.. glossary::
   :sorted:

   Adsorbate
      An atom or molecule attached to a surface.

   Bohr
      Atomic unit of length. One Bohr is 0.529177210544 angstrom
      with the conversion used here (:ref:`CODATA 2022 <ref-units>`).

   Bulk
      The repeating solid far enough from either surface that the
      surroundings of an atom no longer change with depth.

   Cell
      A set of sites and translations that generates the structure
      by repetition. Each translation is one row of the input matrix.

   Coherence
      Magnitude of the weighted average of two scattering factors.
      One means that both spin channels give the same scattering phase
      up to multiples of π.

   Configuration
      A list of electron populations in atomic shells.

   Density
      Number of electrons per unit volume. The free atom table
      averages over directions and sums both spins.

   Hartree
      Atomic unit of energy. One Hartree is 27.211386245981 eV or
      two Rydbergs (:ref:`CODATA 2022 <ref-units>`).

   Inner potential
      In LEED, check the sign convention for the real inner potential.
      The library uses the electron potential energy between spheres
      :math:`C`. The kinetic energy inside is :math:`E_{vac}-C`.
      If your calculation adds a positive energy to the vacuum energy,
      use :math:`-C`. The library does not fit an energy dependence or
      an imaginary part for absorption.

   Kind
      Zero-based index of a density table. Two sites can have the
      same kind but different neighbours and different phase shifts.

   LEED
      Low-energy electron diffraction. The pattern of scattered
      electrons carries information about the arrangement of atoms
      near a surface.

   Mesh
      Ordered sample points of a function, usually radii or energies.

   Muffin-tin radius
      Distance from the site centre to the boundary of its spherical
      potential. Beyond that radius the scattering calculation uses the
      constant between spheres. This radius is independent of the
      Watson sphere used for an ion.

   Muffin-tin zero
      The constant potential energy between the scattering spheres.
      Both potential and incident energy must use this reference.

   Partial wave
      Part of a wave with a particular orbital angular momentum index
      `l`. The first four indices correspond to s, p, d and f waves.

   Phase shift
      Angle by which scattering changes a partial wave relative to a
      free wave. Angles that differ by π give the same scattering.

   Resonance
      Rapid change in scattering over a narrow energy range.

   Self-consistency
      Repeating a calculation until the output density reproduces
      the input density within tolerance.

   Site
      One atom position, kind and scattering radius in the cell.

   Slab
      A finite stack of layers repeated parallel to its surface.

   Watson sphere
      A positively charged shell used to confine a negative ion in
      the atomic calculation. It does not set the scattering radius.

Next, :doc:`try the copper example <method>`.
