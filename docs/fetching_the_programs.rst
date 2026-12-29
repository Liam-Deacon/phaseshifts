.. _fetching_the_programs:

*********************
Fetching the programs
*********************

``phsh --backend bvh`` uses the programs of A. Barbieri and M. A. Van Hove, with an atomic program by E. L. Shirley. This was
the default before version 2.0. Now it is for comparisons with old results, because the :doc:`library <new_library>` needs
none of these programs. EEASiSSS of 2021 needs them too.

They are not a part of this package. One command gets them from the page of the authors, corrects and compiles them on your
computer::

  phaseshifts fetch-bvh

``python -m phaseshifts.bvh fetch`` is the same. Nothing is fetched, compiled or changed without this command. For
EEASiSSS there is another command, see :doc:`eeasisss_package`.

What the command does
=====================

1. It looks for the compiler. If there is none, it says how to install one, and stops.
2. It shows the terms and the list of corrections, and asks. The answer is no if you only press Enter. Without a person
   at the terminal there is no question. If you agree, use ``--yes`` there.
3. It gets the archive ``phshift2007.zip`` from the `page of the authors
   <https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html>`_, and checks its SHA-256 sum before it is opened.
4. It corrects the five programs and compiles them in a new folder which only you can read.
5. It calculates atoms, a crystal and phase shifts with known answers. Only programs with the right numbers replace an
   older installation. If anything fails, everything stays as it was.

The terms in short: the use is free, and each user gets the programs from the authors. Do not share the archive, the
changed files or the programs. Publications must acknowledge the use of the package: *A. Barbieri and M. A. Van Hove,
private communication*. The corrections are ours and not from the authors. They change results, so check important
results in another way too.

.. list-table::
   :header-rows: 1
   :widths: 35 65

   * - Option or command
     - Meaning
   * - ``--from FILE``
     - Use an archive which you have already. Only the official file is accepted. This is also the way if the page of
       the authors does not answer.
   * - ``--yes``
     - You have read the terms and agree.
   * - ``--without NAME``
     - Leave out a correction. This option can be used more than once.
   * - ``--with NAME``
     - Add a change which is off: ``larger-cells`` for more than 40 atoms or 10 types in a cell, or ``precision``. See
       the table of options below.
   * - ``--uncorrected``
     - Compile the untouched programs, only to compare results.
   * - ``--force``
     - Build again, for example after an update of the system.
   * - ``python -m phaseshifts.bvh status``
     - Show the folder, the corrections, the compiler, and the result of the test.
   * - ``python -m phaseshifts.bvh corrections``
     - Show the names of the corrections.
   * - ``python -m phaseshifts.bvh remove``
     - Delete the programs and the archive. Your own files in this folder stay.

The programs are in ``~/Library/Application Support/phaseshifts/bvh`` (macOS), ``~/.local/share/phaseshifts/bvh``
(Linux) or ``%LOCALAPPDATA%\phaseshifts\bvh`` (Windows). The environment variable ``PHASESHIFTS_BVH_DIR`` names another
folder. ``FC`` names the compiler, if it is not ``gfortran``. Only GNU Fortran is supported.

In Python
=========

.. code-block:: python

   from phaseshifts import bvh

   bvh.installed()                        # what is installed, or None
   bvh.fetch(yes=True)                    # the same as the command with --yes
   zero = bvh.cavpot("", 0, "atomic.i", "cluster.i", "mufftin.d")
   for atom in bvh.phsh_rel("mufftin.d"):
       print(atom.name, atom.energies.shape, atom.phases.shape, atom.corrections)

The files ``atomic.i`` and ``cluster.i`` for tungsten are in the folder ``input_files`` of the examples, see
:doc:`running`. :doc:`bvh_package` describes them.

``hartfock``, ``cavpot``, ``phsh_cav``, ``phsh_wil`` and ``phsh_rel`` are also in ``phaseshifts.lib.libphsh`` with the
arguments of the older versions. There the last three return None, as before. Each call starts the program in its own
process and in a temporary folder. The phases are also NumPy arrays: ``phases`` has a row for each energy and a column
for each l. ``phsh_rel`` gives the phases of both spins in ``spin_up`` and ``spin_down``. If a program has no result,
there is a ``ProgramError`` with the reason, and your files stay as they were.

If corrections were left out, each call gives a warning, and all results say it. ``corrections`` has a text like
"uncorrected" or "without sign", also for the numbers which ``hartfock`` and ``cavpot`` return. The files for the
densities, the potentials, the phases, the plots and the log have this text in a title line. Only the file with the
muffin-tin zero has no place for it, because it is one plain number. The
formats ``viperleed`` and ``none`` of ``phsh`` have no place for it either, and then there is a second warning.

The same is done for a density which was calculated without all corrections, or which has no note about ``open-shells``
in its second line. It can be from an older version, see :ref:`old_densities`.

.. _corrections_of_the_programs:

The corrections
===============

Each correction repairs a fault which makes results wrong or stops the program. We compared the untouched programs with
an answer which does not come from them: crystals with an exact potential, sums of Ewald for charged atoms, our own
solutions of the Schroedinger and of the Dirac equation, and values from the literature for atoms. The tests in
``tests/bvh/test_corrections.py`` do this again for each correction. The sizes below are examples. Your structure can
have a smaller or a larger one.

In the files of the programs we change only what cannot be done from outside. This package has none of their lines, only
the place, a check sum and the new characters.

.. list-table:: Changes in the files of the programs
   :header-rows: 1
   :widths: 18 34 28 20

   * - Name
     - Fault, and who is affected
     - Error of the original, and with the correction
     - Repair
   * - ``sign``
     - ``phsh_rel`` makes the parts of a potential attractive which are above the muffin-tin zero. This happens for
       atoms with a large sphere, on a surface and also in a crystal, above all alkali metals.
     - Na on Ni(100) with a radius of 3.0 Bohr: 0.87 rad, then 0.002
     - one operator
   * - ``spin-mean``
     - ``phsh_rel`` takes the mean of the phases of both spins, but these are only known up to a multiple of pi. Near
       pi/2 the mean is wrong. This happens for heavy atoms, often at low energies.
     - Z = 78: 1.4 rad at single energies, then 0.002
     - one call of our own routine
   * - ``neighbour-integral``
     - The integral over the density and the potential of each neighbour has wrong weights at both ends. All crystals.
     - 0.012 to 0.18 Ry in the potential, then 0.0008 to 0.0015
     - one factor and two indices
   * - ``neighbour-shells``
     - Only the first 30 shells of neighbours of an atom are used. Large cells without symmetry.
     - ten types: 0.025 Ry, then 0.0011
     - four array sizes
   * - ``open-shells``
     - In ``hartfock`` each electron of a partly filled shell also repels itself, so the atom is too large. All elements
       which do not have only full shells. This correction is new in version 1.0.1, see :ref:`open_shells`.
     - outer level of Al without relativity: -0.031 Hartree, then -0.2099. The right value is -0.2100. Phases with
       relativity: 0.15 rad for Cr and 0.42 rad for Cr on Ni(100), then 0.002. These are examples, not upper limits, see
       :ref:`faults_1_0_1`
     - one factor at two places, and our own routine for it
   * - ``old-tail``
     - In ``hartfock`` a wave function keeps old values behind its end, also those of another atom in the same input. It
       matters for a heavy nucleus with very few electrons, and for a second atom with fewer points. New in version
       1.0.1, see :ref:`settling`.
     - Z = 80 with 1s\ :sup:`2`: 260 Hartree, then 0.001. H behind U in one input: 0.044 Hartree, then 0. Neutral atoms:
       0.002 Hartree and 0.0003 rad
     - three lines which set them to zero
   * - ``moving-nodes``
     - The calculation of some atoms never ends, because the sign of a wave function beside a node changes in each round.
       With the default input we saw this for U, and with ``old-tail`` also for Ra and Lr. Which atoms it is depends on the
       build and on the mesh. New in version 1.0.1, see :ref:`settling`.
     - no result, then an energy like those of near meshes, which differ by up to 0.045 Hartree
     - one call of our own routine

Two more changes are off, because they are no repair of a wrong result. ``--with NAME`` adds one. The results have no
mark if they are missing.

.. list-table:: Options
   :header-rows: 1
   :widths: 18 34 28 20

   * - Name
     - What it changes
     - Size
     - How
   * - ``larger-cells``
     - The program has space for 40 atoms of 10 types, and overwrites other data in the memory behind them. Without this
       option a larger cell is an error with the command which you need. With it 1000 atoms of 99 types are possible.
     - 80 atoms: 0.0008 Ry. The untouched program has 0.2 Ry, NaN or a crash. Smaller cells do not change at all.
     - two array sizes
   * - ``precision``
     - ``phsh1`` adds hundreds of atoms with single precision. This option uses double precision.
     - only the last digits. ``phsh_rel`` changes by up to 0.0006 rad and ``phsh_cav`` by up to 0.0018. For Ni in a
       crystal like NiO the error of ``phsh_cav`` is 0.0045 rad, and 0.0028 with this option.
     - an option of the compiler

.. list-table:: Corrections from outside, the programs are not changed
   :header-rows: 1
   :widths: 18 34 28 20

   * - Name
     - Fault, and who is affected
     - Error of the original, and with the correction
     - What we do
   * - ``muffin-tin-zero``
     - The mean between the spheres is wrong if a sphere reaches over a side of the cell, if an atom is outside of the
       cell, or if the cell is oblique. ``nh`` = 10 is also too coarse.
     - 0.011 Ry for a simple cell, 0.08 to 0.33 for a sphere over the upper side, 1.8 for a very oblique cell. Then
       below 0.001
     - our own mean over 64 000 points for ``nh`` = 10
   * - ``cell``
     - Atoms are missing around a site if the vectors of the cell are oblique, or if a site is far outside.
     - 0.11 to 0.9 Ry, then 0.001
     - the same crystal with its shortest vectors
   * - ``density``
     - Each atom has up to 0.002 electrons too few or too many on the mesh of the program. Hundreds of neighbours add
       up.
     - 0.0055 Ry for a heavy atom, then 0.0015
     - a density with exactly Z electrons
   * - ``madelung``
     - The sum over the charges of all atoms (valences) is only right for the first type. The arrays end at five types.
       Charged atoms are still wrong after it, see :ref:`charged_atoms`.
     - rock salt: 5.7 Ry for the second type, with eight types without any meaning. Then 0.0014
     - our own sum of Ewald
   * - ``sphere-radius``
     - ``phsh_rel`` ends the sphere at the last point of the potential in the file, not at the muffin-tin radius. The
       points are fixed, so the sphere is up to 3.0 % too small or 4.5 % too large. All elements, except for the few
       radii which are a point.
     - Re with 2.6 Bohr in a slab with its own zero: 0.080 rad at 20 eV. Au, W and Pb with 1.4 to 1.7 Bohr: up to
       0.15 rad. Most other atoms: 0.001 to 0.05 rad. Then below 0.0001, and a resonance is right within 0.0003 eV
     - the mesh of the program moves up by less than one step, so its last point is the radius in the file, and it gets
       the potential at these points. The start of its mesh was also 0.0004 % beside that of ``phsh1``, which moved a
       resonance by 0.001 eV. Four own lines are enough for this, and they only move the mesh for input of this package.
       The table of ``phsh1`` ends before the radius for about a quarter of the atoms. ``cavpot`` adds one point to it,
       with the next value of ``phsh1`` above the radius, so the potential is known up to the radius. A radius behind
       the end of the table in a file is an error. Without the own lines a part of the sphere must be calculated
       outside of the program with a second solution of the Dirac equation
   * - ``radius-on-mesh``
     - ``phsh_cav`` divides by zero if the radius is one of its mesh points, for example 2.0138 or 2.1170.
     - 1.6 rad without an error, then below 0.02 like for a radius beside it
     - a radius which is smaller by 0.000001
   * - ``long-tables``
     - ``phsh_wil`` reads 200 points, so it loses the potential behind 3.158 Bohr radii.
     - 0.012 rad for a radius of 4.0, then 0.003
     - every second point near the nucleus
   * - ``mixing``
     - ``hartfock`` stops too early with a mixing ratio near 1.
     - mean radius of He wrong by 0.5 %, then 0.002 %
     - 0.5 instead of a larger ratio

.. _open_shells:

Open shells
===========

A shell with q electrons has q (q - 1) / 2 pairs, but the program takes q\ :sup:`2` / 2. In a full shell the exchange
removes the electron with itself. In a partly filled one a part of it stays. With the correction all pairs of a shell
with the same n and l have the factor N (q - 1) / (q (N - 1)), where N = 4 l + 2 is the number of places. This is the
average of the configuration, as in the tables of J. B. Mann, LA-3690, Los Alamos (1967).

.. list-table:: Energy of the outer level in Hartree, without relativity
   :header-rows: 1
   :widths: 16 28 28 28

   * - Atom
     - Untouched program
     - With the correction
     - Right value
   * - H, 1s\ :sup:`1`
     - -0.2295
     - -0.5000
     - -0.5000
   * - B, 2p\ :sup:`1`
     - -0.0385
     - -0.3098
     - -0.3099
   * - F, 2p\ :sup:`5`
     - -0.6224
     - -0.7299
     - -0.7300
   * - Al, 3p\ :sup:`1`
     - -0.0312
     - -0.2099
     - -0.2100
   * - Cu, 4s\ :sup:`1`
     - -0.1135
     - -0.2385
     - -0.2385

The right value of H is exact. The others are from C. F. Bunge, J. A. Barrientos and A. V. Bunge, At. Data Nucl. Data
Tables 53, 113 (1993).

- Full shells do not change in any digit.
- Lines for both j, for both spins, or for a part of the electrons are one shell if n and l are the same. It does not
  matter if only one j is given.
- Between whole numbers of electrons the number of pairs is a straight line. One electron or a part of it has no pair.
- Single orbitals, which have at most one electron and j without the minus sign, do not change. The program is right for
  them if each orbital has one whole electron. A part of an electron still repels itself there: H with half an electron
  in each spin has a total energy of -0.358 Hartree, not -0.5. So give a part of an electron with a minus sign before j.
  Then it belongs to the mean of the shell, and this mean is right.
- If a shell has a line with a minus sign or with more than one electron, all of it is a mean. A line without electrons
  changes nothing.
- A calculation with a local exchange (a number behind ``x`` which is not 0) does not change, because this exchange is
  made for a potential which contains the electron itself. EEASiSSS of 2021 uses such densities.

Sc, Y, La, Lu, Hf and many of the lanthanides and actinides had no solution with the default input. They have one now,
and U has one too, see the next section.

.. _settling:

Atoms which do not settle
=========================

``hartfock`` calculates all levels again and again until they change by less than the tolerance. Most atoms need less
than 60 rounds, or about 11 / ratio with a small mixing ratio. Two faults can disturb this, and are corrected since
version 1.0.1:

- ``old-tail``: the values of a wave function behind its end were those of the rounds before. In each round the program
  divided them by the norm, which is below 1 for the level 1s if Z is above about 50. So they grew until they spoiled
  the potential. The program then needed many more rounds, and ended by chance, often with a wrong energy and without a
  message. The last three points of the mesh also had values of the atom before, if this had more points. The commands
  ``v``, ``V`` and ``g`` wrote the d potential of the pseudo atom before, if the new one has no d level.
- ``moving-nodes``: a wave function gets the size of both components of the Dirac equation and the sign of the large
  one, so it jumps at a node. If the node is very near to a point of the mesh, the sign of this point changes the
  exchange, and then the next round has the other sign. This repeats for ever. Without relativity we saw this only with
  a tolerance of 0.000001. Now the point keeps its sign after 100 changes. The density has no signs. For U the energies
  of the two signs differ by 0.01 Hartree, and those with 1000 and 2000 points by 0.04.

**You do not have to calculate neutral atoms again because of these two.** For all elements up to Lr, with 1000 points
and the default tolerance, both together change the energy by at most 0.002 Hartree (Lr) and the density by at most
0.00003 of its peak (Cu, where 0.001 of the 29 electrons are in another place). The phases of Cu change by at most
0.0003 rad, and those of Ni, W and Au by less than 0.000001 rad. ``moving-nodes`` alone changed no digit of any atom
which also ends without it, with several meshes, tolerances and mixing ratios from 0.1 to 0.5. With a smaller ratio the
last digits can change.

**Calculate again in two cases**:

- A heavy nucleus with very few electrons. The energy can be wrong by hundreds of Hartree, also with the default
  tolerance: 1s\ :sup:`2` with Z = 80, 985 points and a mixing ratio of 0.3 had -6609.7 and not -6350.1.
- An input file of your own with several atoms, if one of them has fewer points than an atom before it. H with 500
  points behind U with 1000 points had -0.456 Hartree and not -0.500. ``phsh`` and ``Atorb`` write one file for each
  atom.

If an atom still does not settle, there is an error after 500 rounds (100 / ratio for a ratio below 0.2) and no file.
Then take another number of points, for example 1010 and not 1000: ``ngrid=1010`` for ``Atorb.calculate_Q_density``, or
the second number after the line ``i`` in the input file. A larger tolerance than a very small one can also help.
``phsh`` has no option for this, but it uses a density ``at_*.i`` which is in the folder of ``--tmpdir``.

Limits of the programs
======================

There is an error with the reason and no result for more than 250 energies in ``phsh_rel`` (the program stops there
without a message), for a density which does not belong to the element, for a sphere with another atom inside, for a
level without a solution, for an atom which does not settle, and for a second calculation in the same input file.

A radius which does not belong to the potential in the file is also an error.

.. _not_corrected:

Known and not corrected
=======================

* **Charged atoms give wrong phase shifts**, by up to 1.56 rad for MgO. Calculate with neutral atoms, or with the backend
  ``core``, see the next section.
* Outside of the sphere ``phsh_rel`` uses the wave number of an electron without relativity, as many LEED programs do.
  With the relativistic one a phase differs by up to 0.002 rad at 300 eV.
* The points of ``phsh_rel`` are too far apart for a large sphere at a high energy. The error is 0.002 rad for a radius
  of 4.1 Bohr radii at 600 eV, but 0.013 rad for 3.35 and 0.07 rad for 4.1 at 1500 eV.

.. _charged_atoms:

Charged atoms
=============

**Do not give a charge to an atom** if you calculate with the original programs. If you did, take it out and calculate
again. This is for all versions of this package.

.. list-table::
   :header-rows: 1
   :widths: 30 40 30

   * - You type
     - An atom with a charge
     - On the screen
   * - ``phsh --backend bvh``, the default before version 2.0
     - **Wrong phase shifts**
     - A warning
   * - ``phsh``, or ``phsh --backend core``
     - The ion is calculated with its own electrons, see :ref:`new_library_ions`
     - ``calculated as an ion``
   * - ``phsh --backend eeasisss``
     - The charge is not read, the atom is neutral
     - Nothing

The rest of this section is about the original programs.

An ion has other electrons than the neutral atom: Mg\ :sup:`2+` has 10 electrons around a nucleus with the charge 12.
``cavpot`` (``phsh1``) keeps the 12 electrons of the neutral atom and adds the charge at the nucleus, so the electron of
the LEED experiment meets a nucleus with the charge 14. The correction ``madelung`` calculates this same model for all
atom types. It does not make it a real ion.

- MgO with the charges +2 and -2 against neutral atoms, with this package: the phases change by up to 1.54 rad for Mg and
  1.56 rad for O, on average by 0.44 and 0.43 rad.
- The same crystal with calculated ions, which have their own electrons, against neutral atoms: about 0.03 to 0.2 rad.
  This is from a new program of our own, and it is a model too. O\ :sup:`2-` does not exist alone, so something must keep
  it together. We used a charged sphere with a radius of 2.0 to 3.5 Bohr, and the result depends on this radius.

So neutral atoms are much nearer to calculated ions than this program with charges. The numbers are for l = 0 to 7 from 20 to
300 eV, the lattice constant 7.9583 Bohr, and spheres of 2.00 Bohr (Mg) and 1.95 Bohr (O). We tried no other crystal
with such ions. The backend ``core`` calculates them, with a radius of the sphere for each place, see
:ref:`new_library_ions`.

Each calculation with a charge gives a warning, one for the bulk and the slab together if they have the same charged atoms.
If the charges of a cell do not cancel, there is another warning about this. The results are written, and the exit status is
0. These give a charge:

- a name with a sign in a CLEED file, JSON or YAML: ``O_-2`` or ``O_2-``,
- a line ``ox: O -2``, ``val: O -2`` or ``phs: O valence -2`` in a CLEED file,
- the field ``valence`` in JSON or YAML,
- ``Atom("O", valence=-2)`` in Python. Write ``valence=0`` and not nothing if the radius shall stay, because an atom
  without ``valence`` has another default radius,
- the third number of an atom type in a cluster file. A positive number is a number of additional electrons there, the
  opposite of the usual sign of ions. This is how the program was made, so the files keep it. This package changes the
  sign when it reads or writes them. If a file is not from this package, the warning also names the sign.

If there is no compiler
=======================

=========  ==========================================================
macOS      ``brew install gcc``
Debian     ``sudo apt install gfortran``
Fedora     ``sudo dnf install gcc-gfortran``
Windows    MSYS2 with ``pacman -S mingw-w64-ucrt-x86_64-gcc-fortran``
Conda      ``conda install -c conda-forge gfortran``
=========  ==========================================================

Everything else in this package works without the programs.
