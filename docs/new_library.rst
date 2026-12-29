.. _new_library:

***********************************
The library, and what is new in 2.0
***********************************

Since version 2.0 ``phsh`` calculates phase shifts with the library ``phaseshifts-core``. It reads the same input files as
version 1 and writes the same formats. It needs no Fortran and none of the :doc:`older programs <fetching_the_programs>`,
and it has no limit of 40 atoms, 250 energies or l = 12. We compared it with the programs of Barbieri and Van Hove, with the
same settings and neutral atoms. The largest difference was 0.0022 rad for five metals and MgO, and 0.0053 rad for four
slabs, see :ref:`new_library_numbers`.

This page is about the library in the command ``phsh``. You can also use it without this command, from Python, Rust, C, C++
and JavaScript. `Its own guide <https://liam-deacon.github.io/phaseshifts/library/>`_ has six lessons, the equations, and `a
calculator which runs in your browser <https://liam-deacon.github.io/phaseshifts/library/try.html>`_. Its source is in the
folder ``core`` of `the repository <https://github.com/Liam-Deacon/phaseshifts/tree/master/core>`_.

.. warning:: Do not mix phase shifts from version 1 and from version 2.0 in one calculation. The default settings are
   different, and also the constant from which the energies count.

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - I want to
     - Go to
   * - go on after version 1, or repeat an old result
     - :ref:`from_version_1`
   * - understand what is on the screen
     - :ref:`new_library_example`
   * - know what an option of version 1 does now
     - :ref:`new_library_options`
   * - know how large the difference is
     - :ref:`new_library_numbers`
   * - calculate an oxide with ions
     - :ref:`new_library_ions`
   * - know what it cannot do
     - :ref:`new_library_limits`

.. _from_version_1:

From version 1 to 2.0
=====================

Your commands and input files still work, but **without** ``--backend`` **you get other numbers now**. The first line on the
screen always says what calculates::

  Backend: core, the library phaseshifts_core 2.0.0. For the numbers of version 1 use --backend bvh. With neutral atoms
  they differed by up to 0.09 rad in our tests, see https://liam-deacon.github.io/phaseshifts/new_library.html#from-version-1

Phase shifts from version 1.0.1 or newer are still good, so you do not have to calculate them again. Only atoms with a
charge were wrong, see :ref:`charged_atoms`.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - I want
     - I type
   * - the numbers of version 1
     - ``phsh --backend bvh`` and the usual options. If you did ``phaseshifts fetch-bvh`` with version 1.0.1 or newer, the
       programs are still there
   * - the library, as near to version 1 as possible
     - ``phsh --atom-model hartree_fock --exchange 0.72 -l 10`` and the usual options
   * - the new default
     - ``phsh`` and the usual options

What you will notice without ``--backend``:

* **Other numbers**, by up to 0.09 rad in our tests. :ref:`new_library_numbers` has the sizes for each of them.
* **More phases.** The highest l is chosen for your energies, and is no longer always 10. In the example of the page
  :doc:`running` it is 15. ``-l 10`` gives as many as before.
* **More files.** Atoms which are only in the bulk file have a file too.
* **No intermediate files.** There are no ``atorb_*.txt``, ``at_*.i`` and ``*_mufftin.d``, also not with ``-t``. Densities
  ``at_*.i`` which are in this folder are not used, and a note says so.
* **Errors for options and settings of the old programs**: ``--atorbs-only``, ``nform`` 0 or 1, and ``phs: c``. The message
  names ``--backend bvh``. No option changes the backend without a word. Only the old option ``--package VHT`` still means
  ``--backend bvh``, and ``--package Rundgren`` means ``--backend eeasisss``.
* **An error for an option which** ``phsh`` **does not know**, for example ``--backed bvh``. The message names the nearest
  option. Version 1 calculated without it, and said so only with ``-v``.
* **The same for JSON and YAML** (``--input``), and if CLEED starts ``phsh.py`` in a search. :ref:`cleed_search` says how to
  keep the old numbers there.

**In Python** nothing changes for the functions which have the old programs in their name or which wrap them:
``phsh.Wrapper``, ``BVHWrapper``, ``phaseshifts.bvh``, ``libphsh``, ``Atorb`` and ``MTZ_model.calculate_MTZ``. Two places have
a new default, ``get_backend(None)`` and a name which ``PhaseshiftFactory`` does not know.

**On a system without the library** there is an error which says what is missing, see :ref:`other_systems`. No other backend
calculates in its place.

.. _new_library_example:

What is on the screen
=====================

This is the example of the page :doc:`running`, one layer of copper on Ni(111)::

  phsh -b Ni111_Cu.bul -s Ni111_Cu.inp -f cleed

After the first line the output has what was calculated::

  Phase shifts with the library phaseshifts_core 2.0.0: atom model relativistic, exchange factor 0.6667
    Cu_top           radius 1.1700 Angstrom
    Ni_metal         radius 1.1500 Angstrom
  Constant between the spheres of the bulk: -17.62 eV. The energies count from it
  Note: 9 atoms of the bulk are below the 3 atoms of the slab file
  Note: lmax is 15. At 600 eV all higher phases are below 0.001 rad (Cu_top needs 14, Ni_metal needs 15)
  Note: Atoms with the name 'Ni_metal' have different neighbours. The file has the phases of the first one. Those of the
  others differ by up to 0.014 rad. To have both, give them different names

The files ``Cu_top.phs`` and ``Ni_metal.phs`` have the usual format. Their first line also says how they were made::

  117 15 neng lmax (calculated by ...) (phaseshifts_core 2.0.0, atom relativistic, exchange 0.6667, radius 2.1732 Bohr)

All files are written at the end, together. If the command fails, the old files stay as they are, and its exit status is not
0.

**Does it matter for LEED?** We calculated 43 I(V) curves for these two files with CLEED, from 70 to 498 eV and with
``lm: 10``. Between the curves with the old and with the new phases the R factor of Pendry is 0.0002 with the same settings
[#same]_, and 0.0046 with the defaults of both. For comparison: with the measured curves of Cu on Ni(111), which CLEED has
in its own example, the R factor is 0.087 with the old phases and 0.086 with the new ones.

.. _new_library_options:

What each option of version 1 does now
======================================

The numbers in the last column are the largest changes from 20 to 300 eV for l = 0 to 10. If the line does not name another
crystal, they are for the crystals in :ref:`new_library_numbers`.

.. list-table::
   :header-rows: 1
   :widths: 26 34 40

   * - Version 1 (``bvh``)
     - Now (``core``)
     - What it changes
   * - Atoms: Hartree-Fock with the Dirac equation
     - ``--atom-model``. Default ``relativistic``. ``hartree_fock`` is as before. Also ``local``, ``exchange_only``
     - Up to 0.06 rad
   * - ``phs: exchange 0.72``, or alpha in a cluster file. Default 0.72
     - The same lines, or ``--exchange``. Default 2/3
     - Up to 0.09 rad
   * - ``-l 10``, at most 12 for ``phsh_rel``
     - ``-l auto`` is the default. ``-l`` 1 to 35, 18 for ViPErLEED
     - The phases above l = 10 reach 0.05 rad at 600 eV for Ni in the example above
   * - ``phs: ... radius``, or the radius in a cluster file
     - The same, with the same defaults
     - Nothing
   * - Charges in ``ox:``, ``phs: ... valence``, names, or cluster files
     - The same signs. The ions are calculated, so there is no warning about wrong phase shifts
     - Up to 1.6 rad, see :ref:`new_library_ions`
   * - A ``.inp`` file is a slab with empty space on both sides
     - The bulk of the ``.bul`` file is below it, as in CLEED
     - 0.06 rad for Cu in the example above, if its two layers of Ni are not in the ``.inp`` file
   * - Atoms which are only in the ``.bul`` file get no phases
     - They get a file too
     -
   * - ``-r``, ``-f``, ``-S``, ``-t``, ``-i``, ``-g``
     - The same
     -
   * - ``nform`` 0 or 1, ``phs: c``, ``--atorbs-only``
     - An error, which names ``--backend bvh``
     - They belong to the old programs
   * - ``--backend-params``, ``--backend-mode``, ``--backend-workdir`` without ``--backend``
     - An error, which names ``--backend eeasisss``
     - They belong to EEASiSSS
   * - ``nh`` in a cluster file, ``at_*.i`` in the folder of ``-t``
     - Not used, with a note
     -

``--atom-model``, ``--exchange``, ``--lmax-tolerance`` and ``-l auto`` with another backend are an error.

.. _new_library_numbers:

How large the differences are
=============================

The table has the largest difference to the backend ``bvh`` from 20 to 300 eV in steps of 5 eV, for l = 0 to 10. The input
is one cluster file with the cubic cell of the crystal, for the bulk and for the slab. MgO has neutral atoms here. This is
the file for Ni. The unit of its lengths is 0.529 Angstroms::

  Ni
    6.6616
    1.0000  0.0000  0.0000
    0.0000  1.0000  0.0000
    0.0000  0.0000  1.0000
     1
  X Ni
     4 28.0000  0.0000  2.3440
    0.0000  0.0000  0.0000
    0.0000  0.5000  0.5000
    0.5000  0.0000  0.5000
    0.5000  0.5000  0.0000
     2
    0.7200
    10

The files for the other crystals differ only in the numbers of the table and in the places of the atoms.

.. list-table::
   :header-rows: 1
   :widths: 13 17 14 18 18 20

   * - Atom
     - Crystal, a in Angstroms
     - Radius in Angstroms
     - Same settings [#same]_, in rad
     - Defaults of both [#defaults]_, in rad
     - Only the exchange factor is changed [#single]_, in rad
   * - Al
     - fcc, 4.0495
     - 1.40
     - 0.0019
     - 0.027
     - 0.033
   * - Ni
     - fcc, 3.524
     - 1.24
     - 0.0017
     - 0.011
     - 0.056
   * - Cu
     - fcc, 3.615
     - 1.27
     - 0.0017
     - 0.018
     - 0.076
   * - W
     - bcc, 3.165
     - 1.36
     - 0.0022
     - 0.038
     - 0.087
   * - Pt
     - fcc, 3.924
     - 1.38
     - 0.0020
     - 0.023
     - 0.059
   * - Mg
     - MgO, 4.212
     - 0.95
     - 0.0013
     - 0.020
     - 0.029
   * - O
     - MgO, 4.212
     - 1.10
     - 0.0015
     - 0.021
     - 0.039

.. [#same] ``--atom-model hartree_fock --exchange 0.72``
.. [#defaults] ``--exchange 0.6667``, because a cluster file always has its own factor, here 0.72. The atom model is
   ``relativistic``.
.. [#single] ``--atom-model hartree_fock`` and the exchange factor 2/3. The other atom model alone has a smaller effect, up
   to 0.060 rad for Cu. Both have opposite signs, so the defaults together change less than one of them.

The next table has slabs with the same settings: ``--atom-model hartree_fock`` and the exchange factor of the file, or
``--exchange 0.72`` for the last one, whose files have none. The first three are in
``phaseshifts/examples/input_files``, and the last one is an example of CLEED. The number is the largest one of all
atoms.

.. list-table::
   :header-rows: 1
   :widths: 46 34 20

   * - Bulk file and slab file
     - Radius in Angstroms
     - Difference in rad
   * - ``cluster_W.i``, ``cluster_W_slab.i``
     - W 0.95
     - 0.0053
   * - ``cluster_Re_bulk.i``, ``cluster_Re_slab.i``
     - Re 1.38
     - 0.0027
   * - ``cluster_Au.i``, ``cluster_Cl_Au2x2.i``
     - Au 0.95, Cl 0.79
     - 0.0018
   * - ``Ni111_2x2O.bul``, ``Ni111_2x2O.inp``
     - Ni 1.15, O 0.73
     - 0.0018

An atom on a surface can change more with the defaults. In the example with ``Ni111_Cu.bul`` and ``Ni111_Cu.inp`` (radii
Cu 1.17 and Ni 1.15 Angstroms) Cu changes by 0.084 rad at 20 eV, and Ni by 0.014 rad. With the same settings
[#same]_ both agree within 0.0020 rad.

To repeat an old calculation, use the settings of the first footnote. Which settings are better for LEED is not decided by
these tables. We did not compare them with experiments, except for the one example above.

What is calculated
==================

The density n(r) of the crystal is the sum of the densities of its free atoms [Mattheiss1964]_. The potential is the
electrostatic one of the nuclei and of this density, and a term for the exchange [Slater1951]_:

.. math::

   V(\mathbf r) = V_{\text{Coulomb}}(\mathbf r) - \frac{3}{2}\,\alpha \left(\frac{3\,n(\mathbf r)}{\pi}\right)^{1/3}

V is in Hartree and n in electrons per cubic Bohr. An electron has a lower energy where V is negative. ``--exchange`` is
α. Slater used 1, and 2/3 follows from the energy of a uniform gas of electrons [Kohn1965]_. In each sphere the mean over
all directions is taken, and between the spheres one constant. All energies in the files count from the constant of the
bulk. The Dirac equation in each sphere then gives the phases for both spins, and the file has their mean.

We checked the equation with the numbers of the library: for a nickel crystal both sides agree within 1e-12 Hartree at
all radii.

.. _new_library_surfaces:

Surfaces
--------

.. image:: _static/surface_on_bulk.svg
   :alt: Version 1 calculates the atoms of the surface file with empty space above and below. The library puts them on
         cells of the bulk file.
   :width: 470

For files of CLEED, YAML and JSON the command puts cells of the bulk below the surface atoms, at least 12 Angstroms and
three cells. A cluster file has its own layers of the bulk, and they are taken as they are. **Give it at least three
layers of the bulk.** With fewer there is a warning, and its lowest atoms have the potential of atoms beside an empty
space.

.. _new_library_lmax:

The highest l
-------------

With ``-l auto`` the highest l is the smallest one for which all higher phases of all atoms are below 0.001 rad at the
highest energy. ``--lmax-tolerance`` changes this number. A given number which leaves out more than 0.01 rad has a
warning, for example::

  lmax 10 is too small for 'Ni_metal'. It leaves out phases of up to 0.0465 rad at 600 eV. For 0.001 rad it must be 15.
  Up to 295 eV 10 is enough

A file for CLEED has at most l = 35, because CLEED reads 255 characters of a line. ViPErLEED reads at most l = 18. If this is
not enough, the command writes the largest table which is possible, and a warning says what is left out. For bcc K with
a = 5.328 Angstroms, the radius 2.22 Angstroms and the exchange factor 0.72 it is::

  The tolerance of 0.001 rad is not reached. ViPErLEED reads at most l = 18, and 'K' needs l = 27. This leaves out phases
  of up to 0.0353 rad at 600 eV. Up to 270 eV 18 is enough

The LEED program has its own highest l (``lm:`` in the ``.bul`` file of CLEED). It must be large enough too.

.. _new_library_ions:

Ions
----

Charges are in the input files as before, for example ``Mg_2+`` and ``O_2-`` in the names. The library calculates the
electrons of the ion. The phases stay near those of the neutral atoms. For MgO they change by 0.04 rad (Mg) and 0.13 rad
(O), with the radii of the first table, the atom model ``relativistic`` and the exchange factor 2/3.

The backend ``bvh`` keeps the density of the neutral atom, and puts the charge of the ion at the nucleus. This changes the
phases of the same file by up to 1.6 rad. They are wrong, and there is a warning, see :ref:`charged_atoms`. We built such
an artificial atom in the library, and it gives the numbers of ``bvh`` within 0.0015 rad.

With the backend ``core`` the screen has the charge of each ion and the text ``calculated as an ion with its own electrons``.
A warning is left for cluster files which are not from this package: the sign of their charges can be the wrong one.

A free O\ :sup:`2-` ion does not exist, the crystal holds its electrons. The library replaces the crystal by a charged
sphere around the ion [Watson1958]_. Its charge is the opposite of the ion, and its potential inside is the one of all
other ions of the crystal at this place. The command calculates the radius and prints it. It is a model, and we did not
compare the phases of ions with experiments.

**Each place has its own radius.** Ions with the same neighbours have the same one. In MgO it is 1.21 Angstroms, and 1.25
Angstroms in the first layer of MgO(100), where a neighbour is missing. This changes the phases of O in this layer by 0.03
rad. The radii of the deeper layers are those of the bulk. Give atoms with different neighbours different names, because a
name has only one file.

From Python
===========

::

  from phaseshifts.core import calculate
  from phaseshifts.leed import Converter

  bulk = Converter.import_CLEED("Ni111_Cu.bul")
  slab = Converter.import_CLEED("Ni111_Cu.inp")
  result = calculate(bulk, slab, [2.0, 4.0, 6.0], first_repeat=0)  # Hartree
  for atom in result.atoms:
      print(atom.name, atom.lmax, atom.phases[0, :3])

``first_repeat=0`` puts the bulk below the slab. See :func:`phaseshifts.core.calculate` for all arguments.
With files it is the same as the command::

  from phaseshifts.backends import get_backend

  backend = get_backend("core")  # or "bvh"
  files = backend.autogen_from_input("Ni111_Cu.bul", "Ni111_Cu.inp", format="cleed", range=(20, 600, 5))

.. _new_library_limits:

What it cannot do
=================

* The potential is not self-consistent. No charge moves between the atoms, except what you give as ions.
* The exchange does not depend on the energy of the electron, as in version 1. For this see :doc:`eeasisss_package`.
* A slab of ions in a cluster file needs a whole cell of the bulk and one plane more in its middle. Otherwise there is an
  error.
* A slab with a dipole of more than 2.7 eV from one side to the other is an error, for example a polar surface of an
  oxide. A smaller dipole has a warning.
* The mean phases have no information on the spin. From Python the library itself gives both.
* We compared it with published values and with version 1, not with other programs for phase shifts and not with experiments.

Large parts of the library, and of version 2.0 of this package, were made with AI tools. `Its sources
<https://github.com/Liam-Deacon/phaseshifts/blob/master/core/PROVENANCE.md>`_ say how the library was written, and what was
not used.

References
==========

.. [Kohn1965] W. Kohn and L. J. Sham, "Self-Consistent Equations Including Exchange and Correlation Effects", Physical
   Review 140, A1133 (1965). https://doi.org/10.1103/PhysRev.140.A1133
.. [Mattheiss1964] L. F. Mattheiss, "Energy Bands for Solid Argon", Physical Review 133, A1399 (1964).
   https://doi.org/10.1103/PhysRev.133.A1399
.. [Slater1951] J. C. Slater, "A Simplification of the Hartree-Fock Method", Physical Review 81, 385 (1951).
   https://doi.org/10.1103/PhysRev.81.385
.. [Watson1958] R. E. Watson, "Analytic Hartree-Fock Solutions for O\ :sup:`=`", Physical Review 111, 1108 (1958).
   https://doi.org/10.1103/PhysRev.111.1108
