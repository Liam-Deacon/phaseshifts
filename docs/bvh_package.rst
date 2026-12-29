.. _Van_Hove_Phase_Shift_Package_Guide:

*****************************************
The Barbieri/Van Hove phase shift package
*****************************************

The programs which this package uses are the work of A. Barbieri and M. A. Van Hove, with an atomic program by E. L.
Shirley. Their own guide is the file ``phshift2007.txt`` in the `official archive
<https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html>`_. ``phaseshifts fetch-bvh`` keeps the
archive beside the programs, and this command shows the folder::

  python -m phaseshifts.bvh status

This page is a short description in our own words. It says what is necessary to use the programs through this package, with
``phsh --backend bvh`` or from Python. The default since version 2.0 is the :doc:`library <new_library>`. It reads the same
cluster files.
If you publish results, please cite the authors as they ask for it: *A. Barbieri and M. A. Van Hove, private
communication*.

.. _Van_Hove_Phase_Shift_Package_Guide_Overview:

Overview
========

.. list-table::
   :header-rows: 1
   :widths: 25 20 25 30

   * - Step
     - Function
     - Input
     - Result
   * - 1. Density of the electrons in a free atom, once for each element
     - ``hartfock``
     - ``atorb`` file
     - ``at_*.i``
   * - 2. Potential in the crystal, with a sphere around each atom and one constant value between the spheres
     - ``cavpot``, first for the bulk and then for the slab
     - cluster file, and all densities in one file
     - ``mufftin`` file, muffin-tin zero
   * - 3. Phase shifts of each sphere
     - ``phsh_rel``, ``phsh_cav`` or ``phsh_wil``
     - ``mufftin`` file
     - ``phasout`` file
   * - 4. Phase shifts without jumps by pi, in the format of a LEED program
     - ``phaseshifts.conphas.Conphas``
     - ``phasout``, one file for each atom type
     - ``*.phs`` for CLEED, ``*.cur`` for plots

The command :ref:`phsh` does all of this with ``--backend bvh``. The slab uses the muffin-tin zero of the bulk, so that the energies of both
have the same zero.

``phsh_rel`` solves the Dirac equation and is the default of these three. Use it for heavy atoms. ``phsh_cav`` and ``phsh_wil`` solve
the Schroedinger equation in two different ways, so a comparison of both is a check.

The input of an atom
====================

This is the file ``atorb_Ni.txt`` in ``phaseshifts/examples/input_files``, with fewer levels. Each letter is a command,
and the next line has its values.

.. code-block:: text

   i
   28 1000                        ! atomic number, points of the radial grid
   d
   1                              ! relativistic: 1 yes, 0 no
   x
   0.d0                           ! exchange: 0.d0 Hartree-Fock, 1.d0 LDA, -a X-alpha with the factor a
   a
   0 10 0.5 0.0005 100            ! frozen levels, levels, mixing, tolerance, ech
    1 0 0  -0.5 1     2.00000000  ! quantum numbers n l m -j s, electrons
    ...
   w
   at_Ni.i
   q

:py:meth:`phaseshifts.atorb.Atorb.gen_input` writes this file for an element. All numbers are in atomic units (Bohr
radii and Hartree). A level with l above zero has two lines, for both values of j.

The cluster file
================

There is one file for the bulk and one for the slab. This is ``cluster_Ni.i`` with one of its three atoms:

.. code-block:: text

   Ni(111)
     4.7035                         # a lattice parameter distance in Bohr radii
     0.5000  0.8660  0.0000         # vectors of the unit cell in units of a
     0.5000 -0.8660  0.0000
     0.0000  0.0000  2.4495         # the last one gives the height of the cell
      3                             # groups of equivalent atoms
   Nickel A1                        # element, name tag
      1 28.0000  0.0000  1.7000     # number of these atoms, Z, valence, radius in Bohr radii
     0.0000  0.0000  0.0000         # position in units of a
   ...
      2                             # nform: 2 rel, 1 wil, 0 cav
     0.7200                         # alpha of the exchange
     10                             # nh of the muffin-tin zero

* The valence is 0. A charge gives wrong phase shifts, see :ref:`charged_atoms`.
* The cell is repeated in all three directions. For a surface the slab needs empty space above and below, about 10
  Angstroms.
* The spheres should touch and must not overlap by more than a little. There is a warning above 0.02 Angstroms.
* Each group has one phase shift file. Atoms with different neighbours need different groups and names.
* ``alpha`` is the factor of the exchange potential, about 0.7. K. Schwarz, Phys. Rev. B 5, 2466 (1972) has a table for
  the elements up to Nb.
* ``nh`` is the precision of the muffin-tin zero. 10 is sufficient for most crystals.

:py:meth:`phaseshifts.model.MTZ_model.gen_input` writes this file, and :py:class:`phaseshifts.leed.Converter` makes it
from CLEED files.

The other files
===============

* **Density** (``at_*.i``): the density of the electrons for each radius. For ``cavpot`` the densities of all groups are
  in one file, in the same order.
* **Potential** (``mufftin.d``): for each group the name, a line with the first energy, the step and the last energy in
  eV and with the highest l, a line with the atomic number and the radius, and the potential. The potential must
  reach the radius. In files of older versions it can end up to 3 % before it. Then ``phsh_rel`` gives an error, and
  ``cavpot`` must make the file again.
* **Phase shifts** (``phasout``): for each group a line with the name, a line with the first energy, the step, the number
  of energies and the highest l, and then for each energy the phases in rad for l = 0, 1, 2 and so on. ``phsh_wil`` has
  another order: all groups for one energy, then the next energy.
* ``dataph.d`` has the same phases in columns for a plot.

The programs have some limits. In a cell the official file for step 2 has room for 40 atoms in 10 groups.
``phaseshifts fetch-bvh --with larger-cells`` makes this 1000 atoms in 99 groups. One potential can have at most 250
energies. The highest l depends on the method, and is 12 for ``phsh_rel``. This package checks the limits before a
calculation.
