.. _EEASiSSS_Phase_Shift_Package_Guide:

********************************
The EEASiSSS phase shift package
********************************

EEASiSSS (Elastic Electron-Atom Scattering in Solids and Surface Slabs) is a program by John Rundgren. It calculates
phase shifts with a potential for the scattered electron which depends on its energy. So its phase shifts are different
from those of the programs of Barbieri and Van Hove. This is another model and not a fault.

EEASiSSS is not a part of this package. There are two versions which you can use, and **they give different numbers**:

.. list-table::
   :header-rows: 1
   :widths: 22 39 39

   * -
     - The version of 2021
     - The version of 2006
   * - Where it is
     - in the supplement of an article with free access
     - in `ViPErLEED <https://www.viperleed.org>`_
   * - Who starts it
     - this package, after ``phaseshifts fetch-eeasisss``
     - ViPErLEED, and this package can start ViPErLEED
   * - Your input
     - one file ``inputX``, see below
     - the files ``POSCAR`` and ``PARAMETERS`` of ViPErLEED
   * - Potential of an atom
     - that of the free atom, shifted so that all spheres have the same value at their radius
     - with the parts of the neighbours
   * - Radii of the spheres
     - the same for all energies
     - another set for each energy
   * - Option
     - ``--backend eeasisss --backend-mode native``
     - ``--backend viperleed``

``--backend eeasisss`` without a mode takes ViPErLEED if it is installed and there is a ``--slab`` file. Otherwise it
takes the version of 2021. The output says which one it was.

For Ni(100), Cu(111), NiO(100) and Ni(100)-c(2x2)-O we compared both versions with the same densities, from 25 to 300 eV
and for l up to 10. With the radii of the old version the phases differ by 0.02 to 0.04 rad (root mean square), and by up
to 0.15 rad. The potential between the spheres differs by 0.2 to 3.5 eV at 50 eV.

With the overlap of 0.3, which the authors recommend for the version of 2021 and which ``write_input`` takes, the
differences are larger: 0.12 to 0.15 rad (root mean square) and up to 0.48 rad. The potential between the spheres is
weaker than in the version of 2006 by 4.1 to 6.7 eV at 50 eV. So do not mix files of both versions in one calculation,
and determine the inner potential again if you change the version or the overlap.

.. _eeasisss_acknowledgement:

Citation
========

For the version of 2021 please cite J. Rundgren, B. E. Sernelius and W. Moritz, J. Phys. Commun. 5, 105012 (2021). For
the version of 2006 cite J. Rundgren, Phys. Rev. B 68, 125405 (2003) and Phys. Rev. B 76, 195441 (2007), and ViPErLEED
as its authors ask for it.

.. _eeasisss_2021:

The version of 2021
===================

Get the program
---------------

The page of the publisher does not allow programs to fetch files, so you save one file yourself. This shows the link and the
steps::

  phaseshifts fetch-eeasisss

This checks the file which you saved, asks, compiles the program and tests it::

  phaseshifts fetch-eeasisss --from FILE

It needs the compiler ``gfortran``. The densities of the atoms come from the programs of
:doc:`Barbieri and Van Hove <fetching_the_programs>`, so you also need ``phaseshifts fetch-bvh``.

The options ``--yes``, ``--without NAME``, ``--uncorrected`` and ``--force``, and the commands ``status``,
``corrections`` and ``remove`` of ``python -m phaseshifts.eeasisss``, are those of :doc:`fetching_the_programs`. The
environment variable ``PHASESHIFTS_EEASISSS_DIR`` names another folder. The author published the program under the GNU
General Public License. It runs in its own process and this package only exchanges files with it.

Calculate
---------

.. code-block:: python

   from phaseshifts import eeasisss

   a = 2.09  # Angstrom, half the lattice constant of NiO
   cell = [(0, a, a), (a, 0, a), (a, a, 0)]
   atoms = [(28, [(0, 0, 0)]), (8, [(a, 0, 0)])]  # for each type: atomic number, positions, and maybe an overlap
   eeasisss.write_input("inputX", cell, atoms, energies=(20, 300, 5), lmax=10, bulk=True)

   result = eeasisss.calculate("inputX", "PHASESHIFTS", "logX")
   for atom in result.atoms:
       print(atom.name, atom.energies.shape, atom.phases.shape)
   print(result.program, result.radii, result.inner_potential)

For a surface use ``bulk=False`` and a cell with some vacuum. The first two vectors are parallel to the surface.
Atoms which are different for the electron, for example in the first and in the second layer, need their own type.

The same from the command line, if you have the input file::

  phsh.py --backend eeasisss --backend-mode native --backend-params inputX

This writes ``PHASESHIFTS`` in the format of ViPErLEED, and the log ``logX`` beside it. With ``--store DIR`` they are in
this folder. With ``--format cleed`` there is one file ``NAME.phs`` for each type of atom, in the folder ``CLEED_PHASE``
if this variable is set. ``--format curve`` gives files for plots. The energies, l and the crystal are in ``inputX``, so
``--slab``, ``--range`` and ``--lmax`` have no effect.

**For ViPErLEED two things must be right. Its log says if it does not take the file, but its results do not:**

* **The energies must start where** ``THEO_ENERGIES`` **starts, and reach higher.** The energies in ``inputX`` count from the Fermi level, as in
  the equation of the authors. ViPErLEED adds the work function of the filament (``FILAMENT_WF``, 2.65 eV for LaB6 and
  4.5 eV for tungsten) to its energies. So for ``THEO_ENERGIES = 20 300 5`` type ``energies=(20, 305, 5)``. With
  ``(20, 300, 5)`` or ``(25, 305, 5)`` ViPErLEED makes new phase shifts with the version of 2006.
* **The types must have the order of ViPErLEED.** It takes the blocks of the file by their position and does not know the
  names. First comes the first element in ``POSCAR``, then the second one, and so on. If ``SITE_DEF`` divides an element,
  its sites come in the order of ``SITE_DEF``, and all other atoms of this element at last. For example, with the
  elements ``Ru Cl`` in ``POSCAR`` and ``SITE_DEF Ru = top 1, second 2`` the order in ``write_input`` is: Ru of the first
  layer, Ru of the second layer, all other Ru, Cl. The command shows the order. It is also in the log and behind the
  numbers in the first line of ``PHASESHIFTS``.
  If you have a source file for each block, ``phaseshifts check-order`` compares them (see :doc:`input_files`).

More about the results:

* The energies in the results are above the potential between the spheres, as in the files of ViPErLEED and CLEED.
* ``result.v0_params`` has the four numbers of ViPErLEED for this potential. They are also in the first line of
  ``PHASESHIFTS``. ``result.inner_potential`` has the exact values. The difference is mostly below 0.1 eV.
* The two phases of the spins are ``spin_up`` and ``spin_down``. ``phases`` is their mean.

The input file is that of the version of 2021. Other versions have other files with the same name, and there is an error
for them. The part ``SEARCH`` at the end is only for the choice of the radii by the program, see below. This package has
no conversion from the input files of the programs of Barbieri and Van Hove.

The radii of the spheres
------------------------

The program shifts the potential in each sphere so that all have the same value at the radius. The shifts are the same
for all atoms if the potentials of the free atoms are equal at the radii. Many sets of radii fulfil this, and they give
other phases: for Ni(100) the change of the overlap from 0 to 0.3 changes them by up to 0.37 rad.

**It is a choice of this package to take the largest radii with one common potential.** The radii grow together until two
neighbours overlap as much as they can, or until one atom has its largest radius. In crystals with large atoms, for
example CsF, BaF2 or SrTiO3, the second one often comes first. Then a larger overlap changes nothing. If the limits allow
no common potential, there is an error with the names of the atoms.

``result.step`` is the largest difference of the potentials at the radii in eV, and it is also in the log. It is zero but
for rounding. If the smallest and the largest radius of every atom are the same, this package takes them as they are, and
there is a warning if the step is above 0.01 eV.

The overlap and the limits of the radii are in ``inputX``, and they are arguments of ``write_input``. The authors
recommend an overlap of 0.3 to begin with, and later the value with the best agreement with the measurement. For three of
their four surfaces this was between 0.2 and 0.4. So ``write_input`` takes 0.3 if you give no other value. Use the same
value for all calculations which you compare.

.. _corrections_of_eeasisss:

The corrections
---------------

We compared the program with answers which do not come from it. The size is the largest one which we saw, your structure
can have another one. As for the other programs, this package has only the place, a check sum and the new characters.

.. list-table::
   :header-rows: 1
   :widths: 14 34 26 26

   * - Name
     - Fault, and who is affected
     - Error of the original, and with the correction
     - Repair
   * - ``self-energy``
     - The potential of exchange and correlation comes from a table. Between its points one of two weights has the wrong
       sign, if the next point is above the value. All crystals.
     - 0.35 eV in the potential between the spheres and 0.030 rad (CsF), then 0.0005 eV and 0.0001 rad
     - two characters
   * - ``radii``
     - The program looks for the radii with random numbers, and many sets fulfil its condition. So each run has other
       radii. All crystals.
     - Cu, two runs with the same input: radii from 1.63 to 3.13 Bohr, 0.60 rad. Then no difference
     - from outside: this package calculates the radii, the program does not change. The largest ones are our choice.
       The neighbours of all atoms of a type count, not only those of the first one

One more change is always made, because the original starts its second part with commands of Windows. Here the first
part stops at this place, and this package starts the second one without a command shell. It also reads the results with
all digits. So it needs none of the tables of the program, which have five decimals. This changes no phase.

.. list-table:: Comparison with other answers, with the corrections
   :header-rows: 1
   :widths: 60 40

   * - Case
     - Largest difference
   * - No potential: all phases are zero
     - 0.000005 rad
   * - Square wells of 0.5 to 4 Ry against the exact formula
     - 0.00001 rad
   * - Screened nuclei of O, Cu, Ag and Au against our own solution of the Dirac equation
     - 0.00001 rad
   * - The same for U, the heaviest element
     - 0.00006 rad
   * - NiO(100) and Ni(100)-c(2x2)-O with all steps (atoms, self-energy, Dirac equation) against our own calculation
     - 0.0001 rad and 0.002 eV
   * - The example of the author, 177 atoms, the untouched program with his densities, against his tables
     - none, all printed digits are the same
   * - The same with our densities
     - 0.0005 rad
   * - The same crystal with another order, origin, cell, or a cell of twice the size
     - 0.00001 rad
   * - NiO, CsF, CaF2, BaF2, BaO, CeO2, UO2, SrTiO3 and O on Ag(111) with an overlap up to 0.8: our radii against the search
       of the program, which must be a smaller set of the same family, and its phases if it gets our radii as limits
     - 0.002 Bohr radii, 0.0001 rad

The program calculates each phase in two ways. This package uses only the first one, and ``result.accuracy`` is the
largest difference to the second one. For crystals of the elements 1 to 92 it was up to 0.023 rad (Ra). There our own
calculation agreed with the first way to 0.00004 rad, so the second one is less exact. There is a warning from 0.05 rad.

The tests in ``tests/eeasisss`` repeat this. They need the supplement: ``PHASESHIFTS_EEASISSS_FILE`` names it.

Not repaired, because it is no fault but a choice of the author: the program smooths the potential of exchange and
correlation along the radius. The article does not mention it. Without it the potential between the spheres changes by
0.1 eV (K) to 1.7 eV (Cl on Ru), and phases at the same energy between the spheres by up to 0.11 rad (W) and 0.135 rad
(Cl on Ru).

Limits
------

Up to 1000 atoms, 999 energies, l from 1 to 20, and the elements 1 to 92. There is a clear error outside of these limits,
for two atoms at one place, and for an atom without a neighbour within 15 Bohr. Comparisons with experiments are not a
part of our tests.

.. _eeasisss_calculation:

The version of 2006 with ViPErLEED
==================================

.. until-release
   1. Install ViPErLEED, in the same environment or in its own one::

        pip install "phaseshifts[viperleed]>=2.0"

.. now

1. Install ViPErLEED, in the same environment or in its own one. Version 2.0 is not out yet, so do it in the folder of a
   checkout (:doc:`installing_phaseshifts`)::

     pip install -e ".[viperleed]"

.. /until-release

2. Get EEASiSSS and the other Fortran programs of ViPErLEED (the package ``viperleed-tensorleed``) as its
   documentation describes. Then set the environment variable ``VIPERLEED_TENSORLEED`` to their folder.
3. Write the two files of ViPErLEED for your surface, ``POSCAR`` and ``PARAMETERS``. The energies (``THEO_ENERGIES``) and
   the highest l (``LMAX``) are in ``PARAMETERS``.
4. Start the calculation::

     phsh.py --backend viperleed --backend-params PARAMETERS --slab POSCAR --format viperleed

The result is the file ``PHASESHIFTS`` in the format of ViPErLEED. With ``--store DIR`` it is in this folder.

* ViPErLEED runs as its own program, only with its first section, which makes the phase shifts. This package copies the
  two input files, and the files ``VIBROCC`` and ``IVBEAMS`` or ``EXPBEAMS.csv`` if they are beside them, into a new
  folder. Your files are not changed.
* If there is no ``VIBROCC`` or no beam file, this package gives values so that ViPErLEED can start. The phase shifts do
  not depend on them.
* The options ``--range``, ``--lmax`` and ``--format`` have no effect, and a file for ``--bulk`` is not used. There is no
  conversion to the format of CLEED.
* If ViPErLEED ends with an error, its message is shown and its folder stays, so that you can look for the reason.
* This was tested with ViPErLEED 0.15.0 and with a small program in place of EEASiSSS. Please compare your first
  results with those of ViPErLEED alone.

.. _eeasisss_overview:

What is different since version 1.0
===================================

The commands ``hf.py`` and ``eeasisss.py`` and the native library of this package are gone, see
:doc:`changes_in_version_1`. The mode ``native`` of the backend uses the program of 2021 which you have installed.
:py:meth:`phaseshifts.atorb.EEASiSSSAtorb.gen_input` still writes the input file for the atoms (``inputA``).

.. _eeasisss_contact:

Contact
=======

For questions about these backends please `open an issue <https://github.com/Liam-Deacon/phaseshifts/issues>`_ here. The
authors of EEASiSSS and ViPErLEED do not support this package.
