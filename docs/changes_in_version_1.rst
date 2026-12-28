.. _changes_in_version_1:

*****************************************
Changes in version 1, and how to upgrade
*****************************************

Version 1 has right numbers, and it gets the programs of A. Barbieri and M. A. Van Hove from the page of the authors. The
versions 0.1.2-dev to 0.1.9 gave wrong phase shifts, so **calculate all of them again**. This page says what you have to
type now, what broke, and how to compare with an old result.

.. list-table:: Which part is for you?
   :header-rows: 1
   :widths: 45 55

   * - You have
     - Read
   * - a version below 1
     - `I used this, now I type that`_, and then one of the three examples
   * - version 1.0.0
     - :ref:`version_1_0_1`, and type ``phaseshifts fetch-bvh`` again
   * - version 1.0.1
     - nothing. Version 1.1.0 changes no result, see :doc:`changelog`
   * - an old result, and no idea with which version it was made
     - `With which version was a file made?`_
   * - a script which stopped with ``NotOffered``
     - `Names which are not offered any more`_

The short list of all versions is the :doc:`changelog`. The complete list of faults with their sizes is on the page
:doc:`corrected_faults`.

Upgrade in three steps
======================

1. Type this in the environment which has the old version, and please type the number too. Then ``pip`` does not keep the
   old version::

     pip install "phaseshifts>=1.0.1"

   You need Python 3.9 or newer.

2. Get the programs. This needs a Fortran compiler, see :doc:`fetching_the_programs`::

     phaseshifts fetch-bvh

   The command shows the terms of the authors and asks. Then it fetches the official archive, corrects known faults on
   your computer, compiles the programs and tests them.

3. Look at the version::

     phsh --version

   If a command is still the old one, type ``hash -r``, because some shells remember where it was. If there is a warning
   about an old library which was compiled at an import, delete the file with this name. ``pip`` does not know it.

I used this, now I type that
============================

.. list-table::
   :header-rows: 1
   :widths: 38 38 24

   * - I used (0.1.8, 0.1.9)
     - Now
     - Note
   * - ``pip install phaseshifts``
     - the same, and then ``phaseshifts fetch-bvh`` once
     - needs ``gfortran``
   * - ``phsh.py -i slab.inp -b bulk.bul``
     - ``phsh -s slab.inp -b bulk.bul``
     - ``phsh.py`` and ``-i slab.inp`` still work
   * - ``phsh.py ... -r 20 600 1``
     - ``phsh ... -r 20 600 3``, or two runs
     - at most 250 energies
   * - ``phsh.py ... -l 15``
     - ``phsh ... -l 12``
     - 15 ended with an ``IndexError``. Now a message names the limit
   * - The files ``at_*.i`` and ``*_mufftin.d`` in the temporary folder
     - ``phsh ... -t DIR``
     - without ``-t`` they are deleted
   * - ``CSEARCH_LEED``, ``PHASESHIFTS_LEED``, ``CLEED_PHASE``
     - the same
     - see :doc:`scripts`
   * - ``O_-2`` for an ion with two electrons too many
     - the same
     - before, it had two too few. If you wrote ``O_+2`` for this reason, change it back
   * - ``from phaseshifts.phsh import Wrapper``
     - the same
     - ``Wrapper.autogen_from_input`` works now
   * - ``libphsh.hartfock``, ``cavpot``, ``phsh_rel``
     - the same, or ``phaseshifts.bvh``, which also returns the phases
     - an error is a Python exception
   * - ``libphsh.sbfit`` and other inner routines
     - ``bvh.phsh_rel("mufftin.d")`` for the whole calculation
     - the old names give ``NotOffered``
   * - ``model.create_atorbs(output_dir="atoms")``, then ``model.gen_atomic(input_dir=".")``
     - ``model.gen_atomic(input_dir="atoms")``
     - the current folder does not change any more
   * - ``CLEED_validator`` from ``phaseshifts.phsh``
     - ``from phaseshifts.leed import CLEEDInputValidator``
     - the old name in ``phaseshifts.leed`` works, with a hint
   * - The extra ``doc``, to build this documentation
     - ``pip install "phaseshifts[docs]>=1.0.1"``
     - the name has an s now
   * - ``scipy`` or ``periodictable``, because this package installed them
     - ``pip install scipy periodictable``
     - only NumPy is installed now
   * - The wrong numbers, to compare
     - ``phaseshifts fetch-bvh --uncorrected``
     - see `How to repeat an old result`_

.. _worked_examples:

Three examples, before and now
==============================

All three use one layer of Cu on Ni(111). Save these two files, then you can repeat them. The outputs are from real runs
with Python 3.11 on macOS. ``...`` stands for a line which was left out.

.. code-block:: text
   :caption: Ni111_Cu.bul

   a1:       1.2445  -2.1556   0.0000
   a2:       1.2445   2.1556   0.0000
   a3:       0.0000   0.0000  -6.0968
   m1:  1. 0.
   m2:  0. 1.
   pb: Ni_metal  0.0000   0.0000   0.0000  dr3 0.030 0.030 0.030
   pb: Ni_metal  1.2445  -0.7185  -2.0323  dr3 0.030 0.030 0.030
   pb: Ni_metal  1.2445   0.7185  -4.0646  dr3 0.030 0.030 0.030

.. code-block:: text
   :caption: Ni111_Cu.inp

   a1:       1.2445  -2.1556   0.0000
   a2:       1.2445   2.1556   0.0000
   m1:  1. 0.
   m2:  0. 1.
   po: Cu_top    0.0000   0.0000   6.1500  dr3 0.030 0.030 0.030
   po: Ni_metal  1.2445  -0.7185   4.0646  dr3 0.030 0.030 0.030
   po: Ni_metal  1.2445   0.7185   2.0323  dr3 0.030 0.030 0.030

Example 1: the command line
---------------------------

Before, with 0.1.8:

.. code-block:: console

   $ phsh.py -i Ni111_Cu.inp -b Ni111_Cu.bul
   ...
   TypeError: '>' not supported between instances of 'NoneType' and 'int'
   ...
   NameError: name 'DEBUG' is not defined

Now:

.. code-block:: console

   $ phsh -s Ni111_Cu.inp -b Ni111_Cu.bul
   Calculating atomic charge density for Cu...
   Calculating atomic charge density for Ni...
   Calculating bulk muffin-tin potential...
   Bulk MTZ = -1.475512
   ...
   Copying files to '...'
   Cu_top.phs
   Ni_metal.phs

What would the old numbers have been? We went around two errors outside of the calculation in 0.1.8 and 0.1.9, so that it
came to its end, and gave them cluster files with all atoms of the same crystal. These are the phases of Cu at 100 eV in rad:

.. list-table::
   :header-rows: 1
   :widths: 28 12 12 12 12 12 12

   * - Version
     - l = 0
     - 1
     - 2
     - 3
     - 4
     - 5
   * - 0.1.8
     - -0.4468
     - -0.6972
     - -1.4441
     - -1.7873
     - -2.4660
     - -2.6898
   * - 0.1.9, the same input
     - -0.7629
     - -1.0832
     - 0.7895
     - -1.4772
     - -2.0657
     - -2.3752
   * - 1.1.0, ``--uncorrected``
     - -1.7131
     - -0.6972
     - -0.2087
     - 0.4929
     - 0.1016
     - 0.0203
   * - 1.1.0
     - -1.7470
     - -0.7281
     - -0.2472
     - 0.4400
     - 0.0554
     - 0.0006

- 0.1.8 and 0.1.9 calculate in the same way. They differ because the order of the atoms changed from run to run. In the
  second run Cu came after Ni, so it had too few neighbours.
- In the first run only l = 1 is that of the original program, at all energies. All other l have the wrong Bessel
  functions.
- In this example the phases for l = 4 and 5 at 100 eV show it at once. They should be near zero.
- One file of each old run ended at 300 eV and the other one at 600 eV, because the range was used for one atom only.
- For l = 0 to 8 and all energies of the file the root mean square of the difference between 0.1.8 and 1.1.0 is 0.97 rad
  for Cu and 0.94 rad for Ni. Between the untouched programs and 1.1.0 it is 0.027 and 0.013 rad.

Example 2: a Python function
----------------------------

.. code-block:: python

   import os
   from phaseshifts.atorb import Atorb

   result = Atorb.calculate_Q_density(element="Cu", output_dir="atoms")
   print(result, os.path.exists(result), os.path.basename(os.getcwd()))

If you start it in a folder ``work``:

.. code-block:: text

   atoms/at_Cu.i False atoms        # 0.1.8 and 0.1.9: Python is in another folder after it
   atoms/at_Cu.i True work          # now

A script which went back with ``os.chdir("..")`` is in the wrong folder now, so take this line out. Without
``output_dir`` the old versions ended with ``UnboundLocalError: cannot access local variable 'output_dir'``. Now the
file is in the current folder. The numbers in it are others too, because Cu has a partly filled shell, see
:ref:`open_shells`.

Example 3: files of CLEED
-------------------------

The old versions could not read the vectors with Python 3, and used one atom of each type. This is the beginning of the
cluster file which they made from ``Ni111_Cu.bul``, without the comments in it:

.. code-block:: text

   MTZ cluster input file
     0.0000
     0.0000  0.0000     inf
     0.0000  0.0000     inf
     0.0000  0.0000     inf
      1
   Nickel Ni_metal
      1 28.0000  0.0000  2.1739
     0.0000  0.0000  0.0000

And this one is made now, with ``phsh -s Ni111_Cu.inp -b Ni111_Cu.bul -t work`` in the file
``work/Ni111_Cu_bulk.i``:

.. code-block:: text

   MTZ cluster input file
     4.7052                         # a lattice parameter distance in Bohr radii
     0.5000 -0.8660  0.0000         # vectors of the unit cell in units of a
     0.5000  0.8660  0.0000
     0.0000  0.0000 -2.4494         # the last one gives the height of the cell
      1                             # groups of equivalent atoms
   Nickel Ni_metal                  # element, name tag
      3 28.0000  0.0000  2.1739     # number of these atoms, Z, valence, radius in Bohr radii
     0.0000  0.0000  0.0000         # position in units of a
     0.5000 -0.2887 -0.8165         # position in units of a
     0.5000  0.2887 -1.6330         # position in units of a

So look at this file once if you calculate a new structure: it has all atoms, and the numbers of the vectors. You do not
have to change your CLEED files, except for charges, see `Results which are different`_. ``CLEED_PHASE`` works as before:
the results are in this folder.

Old commands and scripts, tried with three versions
===================================================

These are the ways of use in the old documentation. We tried them with Python 3.11 on macOS. We could not try
Python 2.7 on Windows, where they were mostly tested according to the old documentation.

.. list-table::
   :header-rows: 1
   :widths: 31 25 25 19

   * - Command or function
     - 0.1.8
     - 0.1.9
     - 1.1.0
   * - ``phsh.py --help``
     - works
     - the command is not installed, only ``python -m phaseshifts.phsh``
     - works
   * - ``phsh.py -i slab.inp -b bulk.bul``
     - ``NameError: name 'DEBUG' is not defined``
     - the same
     - works
   * - The same with ``-v``, also with cluster files
     - ``NameError: name 'WindowsError' is not defined``
     - the same
     - works
   * - ``phsh.py ... -r 20 300``
     - ``TypeError: 'NoneType' object is not iterable``
     - the same
     - works, with a step of 5 eV
   * - ``phsh.py ... -f curve``
     - ends like the second row
     - the same
     - works
   * - ``phsh.py`` in place of a LEED program, with ``PHASESHIFTS_LEED``
     - ends like the second row. After a repair ``'CSearch' object has no attribute 'set_Model'``
     - the same
     - works, and starts the LEED program
   * - ``phaseshifts phsh -i slab.inp -b bulk.bul``
     - no such command
     - ``argument -i/--slab: expected one argument``
     - works
   * - ``phaseshifts atorb``
     - no such command
     - ``Generated 0 atorb input files``
     - 112 files
   * - ``Wrapper.autogen_from_input(bulk, slab)``
     - ``NameError: name 'VERBOSE' is not defined``
     - the same
     - works
   * - ``Atorb.gen_input("H")``
     - works
     - works
     - works
   * - ``Atorb.calculate_Q_density(element="H")``
     - ``UnboundLocalError``
     - the same
     - works
   * - ``libphsh.hartfock``, ``cavpot``
     - work
     - work
     - work
   * - ``libphsh.phsh_rel``
     - writes its files, and then ``libphsh.error``
     - the same
     - works
   * - ``python -m phaseshifts.phshift2007 --action unzip``
     - no such module
     - ``UnboundLocalError``
     - works

The README of the old versions also named ``Wrapper.autogen_from_inputs``. No version has a function with this name.

How to repeat an old result
===========================

There is no option which brings the wrong numbers back. You can do two things.

**Compare with the untouched programs of the authors.** Compile them in a second folder, so that your right programs stay:

.. code-block:: bash

   export PHASESHIFTS_BVH_DIR="$PWD/uncorrected"
   phaseshifts fetch-bvh --uncorrected
   phsh -s Ni111_Cu.inp -b Ni111_Cu.bul
   unset PHASESHIFTS_BVH_DIR

On Windows use ``set`` in place of ``export``. Each result says what it is. The example gives ``Bulk MTZ = -1.506985``,
which is also the number of 0.1.8 and 0.1.9 for this crystal (-1.506984), and the first line of ``Cu_top.phs`` ends
with ``(not corrected)``. The phases are not those of 0.1.8, because the largest faults were in this package and not in the
original programs.

**Run the old version itself**, in its own environment and only to compare:

.. code-block:: bash

   python3.11 -m venv old-phaseshifts
   old-phaseshifts/bin/pip install phaseshifts==0.1.8 "numpy<2"

The command ``phsh.py`` ends with an error there, see the table above. The functions ``hartfock``, ``cavpot`` and
``phsh_rel`` of ``phaseshifts.lib.libphsh`` write their files. Two runs can give different numbers, because the order of
the atoms is by chance. On a Mac with an Apple processor this needs ``gfortran``, because the library in the archive is
for Intel.

With which version was a file made?
===================================

No result file has the number of the version. These signs help. "Below 1" was checked with 0.1.8 and 0.1.9.

.. list-table::
   :header-rows: 1
   :widths: 25 25 25 25

   * - File, and where to look
     - 1.0.1 and newer
     - 1.0.0
     - Below 1
   * - Density ``at_*.i``, second line
     - ``(phsh0 with open-shells)``
     - no such text
     - no such text
   * - Cluster file which this package wrote, text behind the number of the atoms
     - ``# number of these atoms, Z, ...``
     - the same
     - ``# atoms in unit cell, Z, ...``
   * - ``*_info.txt``, title of the program
     - ``MUFFIN-TIN POTENTIAL PROGRAM?``
     - from the official program too
     - the same without the question mark
   * - ``*_inpdat.txt``, first title
     - ``INPUT DATA``
     - from the official program too
     - ``INPUT data``
   * - Phase shifts ``*.phs`` for CLEED, end of the first line
     - can have ``(not corrected)`` or ``(open-shells not certain: at_Cu.i)``
     - can have ``(not corrected)``
     - only the name and the date
   * - All ``*.phs`` files of one run, number of energies in the first line
     - the same in all files
     - the same in all files
     - with the default range one type has 117 (to 600 eV) and the others have 57 (to 300 eV)
   * - Name of the file on macOS
     - ``Cu_top.phs``
     - ``Cu_top.phs``
     - can be the whole path with ``\``

The first line of a file for CLEED also has the date. Before 27th December 2026 there was no version 1. A file without any of
these signs is not certain, so calculate again.

For your own notes, save the version beside your results:

.. code-block:: bash

   phsh --version > versions.txt
   python -m phaseshifts.bvh status >> versions.txt

The second command lists all corrections which are in your programs.

What stays
==========

* The commands with all options and environment variables. Version 0.1.8 had only ``phsh.py``, and 0.1.9 only
  ``phaseshifts``. Now there are ``phsh``, ``phsh.py`` and ``phaseshifts``.
* All modules of the versions 0.1.8 and 0.1.9 can be imported, and nearly all of their names work as before. The tables
  below have the exceptions.
* The formats of all input files and result files, and the names of the files. Only the log files ``*_info.txt`` and
  ``*_inpdat.txt`` are different. They have the lines of the official program now, so a script which reads a log needs a
  look.
* The pages of this documentation.

The file ``tests/old_interface.txt`` has a list of 507 old names with their arguments. Only for the names which are not
offered any more it can have the word ``value`` in place of the arguments. ``tests/test_compatibility.py`` checks each
of them. ``tests/test_old_commands.py`` runs all options and the scripts from the old documentation.

Without the programs these things work: the import of all modules, ``--help`` and ``--version``, reading and writing
CLEED and cluster files, and the input files for the atoms. A calculation is an error with the text what to type. The
package never fetches or compiles anything by itself.

.. _different_results:

Results which are different
===========================

This is a short list. All sizes are from single examples, and other structures can have larger differences. The page
:doc:`corrected_faults` has all faults.

.. list-table::
   :header-rows: 1
   :widths: 50 20 30

   * - Fault in the older versions
     - Size
     - Affects
   * - ``phsh_rel`` used the wrong Bessel functions for all phases except l = 1
     - up to 1.57 rad
     - all relativistic phase shifts, the default
   * - Too few neighbours for the second and all later atom types
     - depends on the crystal
     - all models with two or more types
   * - Ions had the wrong sign. An atom with the tag ``O_-2`` had two electrons less than neutral oxygen
     - up to 1.57 rad for NiO, on average 0.8 to 1.0 rad
     - all models with charges in the tags or in the lines ``ox:``, ``val:`` and ``phs:``
   * - Only one atom of each type was used in models from CLEED files
     - 0.94 Ry in the muffin-tin zero of Ni(111)
     - all models from ``.bul`` and ``.inp`` files
   * - The energy range was used for the first atom type only
     - other energies than the header says
     - all models with two or more types
   * - The order of the atom types could change from run to run
     - density of another element
     - models with two or more types
   * - ``phsh_wil`` calculated only one energy, and ``phsh_cav`` wrote no phases
     - no usable result
     - ``nform`` 0 and 1

These faults are also in the original programs. ``phaseshifts fetch-bvh`` corrects them, so the results differ from
those of the originals on purpose. :ref:`version_1_0_1` corrects one more:

.. list-table::
   :header-rows: 1
   :widths: 50 20 30

   * - Fault in the original programs
     - Size
     - Affects
   * - The muffin-tin zero depended on the choice of the cell and of the sites
     - 0.046 Ry and 0.03 rad for Cu on Ni(111), 0.091 Ry and 0.07 rad for Re(0001)
     - all models
   * - Wrong weights at the ends of the integral over a neighbour
     - 0.003 to 0.006 rad
     - all models
   * - The charge of the atoms was too small by up to 0.0017 electrons
     - 0.005 to 0.014 rad
     - all models
   * - The sign of a potential above the muffin-tin zero was changed
     - up to 0.87 rad for Na on Ni(100), 0.021 rad for Cu on Ni(111)
     - ``phsh_rel``, atoms with a large sphere, above all alkali metals
   * - The mean of both spins could be made with different branches
     - up to 1.26 rad at a few energies
     - ``phsh_rel`` below 6 eV
   * - The potential of charged atoms was wrong for all types except the first
     - up to 0.59 rad
     - models with valences
   * - The sphere ended at a point of the mesh, 3.0 % below to 4.5 % above the muffin-tin radius
     - 0.001 to 0.05 rad for most atoms, 0.08 rad for a slab of Re with its own zero, up to 0.15 rad for Au, W and Pb
       with small spheres
     - ``phsh_rel``, all elements

If you changed the sign of the charges in your input to get the right ions, change it back. Files with the name
``cluster*.i`` keep the sign of the program, a positive number is the number of added electrons. When this package reads
or writes them, it changes the sign.

Some input which gave ``nan``, an empty file or a wrong number is an error now. Examples are an element without a
solution in the atomic calculation, spheres which overlap completely, a radius which is not a number, and a density of
another element. If a calculation ends with an error, the result files of an earlier run stay as they are. Before,
they could be empty. A result file which cannot be written is an error before the calculation, and then no other result
file changes.

The file ``atorb_<element>.txt`` in the current folder is only written if it is not there. An edited one stays as it is,
and one line on the screen says so. To calculate with your own input for an atom, use
``Atorb.calculate_Q_density(input="atorb_Ni.txt", output_dir="files")``. This writes the density ``files/at_Ni.i``. Then
use ``phsh`` with your usual options and with ``-t files``, and it takes this density.

.. _version_1_0_1:

Version 1.0.1
=============

**Calculate again if one atom of your structure has a partly filled shell**, and its density is from ``phsh0``
(``hartfock``, or the command ``phsh``) with the exchange of Hartree and Fock, which is the default. Calculate all atoms
of the structure again, also those with full shells, because the potential of an atom contains the one of its
neighbours. Pd has only full shells, but in PdH its phases change by 0.03 rad.

In the calculation of an atom each electron of a partly filled shell also repelled itself, so the atom was too large.
This fault is in the original program and in all versions of this package up to 1.0.0. The new correction
``open-shells`` repairs it. See :ref:`open_shells` for the details.

These results do not change: structures in which all atoms have only full shells, such as Mg, Ca, Zn, Pd and the noble
gases, and densities with a local exchange. So EEASiSSS of 2021 is not concerned, because its densities have a local
exchange.

**A structure which is already fitted** often stays as it is. We calculated intensities with the new phases for ten
surfaces and fitted them with the old phases: Cu, Fe, Cr, MgO and NiO (100), O on Ni(100) and Ni(111), Cu and K on
Ni(111), and Na on Ni(100), with 1500 to 2200 eV of data in 5 to 10 beams. With a free inner potential the distances
changed by at most 0.006 Angstrom, and usual error bars are 0.009 to 0.025 Angstrom. The R factor of Pendry at the
minimum was at most 0.027. So a structure of these kinds does not have to be determined again. Look at it again if the
inner potential was not fitted (0.02 Angstrom for Cu(100)), if only low energies were used (0.012 Angstrom for Na with
20 to 160 eV), or if a conclusion depends on less than about 0.01 Angstrom. New calculations should always use the new
densities. We did not test 4d, 5d and 4f metals, semiconductors, molecules, the choice between adsorption sites and
fitted vibrations. All this is only about this fault. The faults which version 1.0 corrected are larger, for example up
to 1.57 rad in the relativistic phases of older versions of this package, and up to 0.87 rad from the sign of the
potential in ``phsh_rel``. For them the advice stays: calculate again, see :ref:`different_results`.

Programs which were built with version 1.0.0 are not used any more. Each calculation stops with a message until you
type this again::

  phaseshifts fetch-bvh

It takes the archive which is already on your computer. If you use the files from
``python -m phaseshifts.phshift2007``, make them again too.

**Delete old densities**, if they are from ``phsh0`` of a version before 1.0.1. ``phsh -t DIR`` uses the files
``at_*.i`` which are in this folder, and ``cavpot`` takes each density which you give. A new file has the note ``(phsh0 with
open-shells)`` in its second line. For a file without this note there is a warning with its name, and the results have
the text ``(open-shells not certain: at_Cu.i)`` in a title line. This is also so if only the density of the bulk is old.
A density from another source, or from the programs of ``phaseshifts.phshift2007``, can stay, but it gets the same text,
because these do not write the note. The formats ``viperleed`` and ``none`` have no place for it. An old potential
(``mufftin.d``) has no such warning, so make it again too. If ``cavpot`` gets the zero of the bulk as a plain number,
for example from a file, the results for the slab do not say that the bulk was old.

**Two more corrections of** ``phsh0`` are no reason to calculate neutral atoms again. The phases of Cu change by at
most 0.0003 rad, and those of Ni, W and Au by less than 0.000001 rad. ``old-tail`` clears old values behind the end of a
wave function. Calculate again if you have a heavy nucleus with very few electrons, where the energy could be wrong by
hundreds of Hartree, or an input file of your own in which an atom has fewer points than an atom before it.
``moving-nodes`` ends the calculation of U and of some other atoms, which had no result before. An atom which still does
not settle is an error after 500 rounds, and the message says what helps. See :ref:`settling`.

The next table has examples for ``open-shells``. **They are not upper limits.** The phases of adsorbed atoms change by
up to 0.4 or 0.5 rad near 20 eV, and by up to about 0.15 rad from 50 eV on. If the spheres of two atoms overlap, it can
be much more: 1.1 rad for Cs atoms with a radius of 4.2 Bohr which are only 3.52 Angstrom apart.

.. list-table:: Change of the phases for l = 0 to 8 and 20 to 300 eV in rad, with relativity
   :header-rows: 1
   :widths: 40 24 12 12 12

   * - Example
     - Radius in Bohr
     - Largest
     - Largest from 50 eV
     - Root mean square
   * - Ti in TiN, 4.24 Angstrom
     - 2.40, N 1.55
     - 0.165
     - 0.063
     - 0.028
   * - Cr, bcc, 2.885 Angstrom
     - 2.34
     - 0.147
     - 0.062
     - 0.027
   * - Eu, bcc, 4.582 Angstrom
     - 3.71
     - 0.082
     - 0.081
     - 0.037
   * - Fe, bcc, 2.866 Angstrom
     - 2.32
     - 0.070
     - 0.057
     - 0.025
   * - O in MgO, 4.212 Angstrom
     - 2.03, Mg 1.88
     - 0.053
     - 0.041
     - 0.017
   * - Ni, fcc, 3.524 Angstrom
     - 2.33
     - 0.033
     - 0.031
     - 0.013
   * - Pd in PdH, 4.09 Angstrom
     - 2.60, H 1.20
     - 0.031
     - 0.031
     - 0.009
   * - Cu, fcc, 3.615 Angstrom
     - 2.39
     - 0.008
     - 0.006
     - 0.003
   * - Al, fcc, 4.05 Angstrom
     - 2.68
     - 0.006
     - 0.005
     - 0.002
   * - Cr on Ni(100), height 1.75 Angstrom
     - 2.30
     - 0.42
     - 0.14
     - 0.070
   * - K on Ni(100), height 2.68 Angstrom
     - 3.70
     - 0.27
     - 0.09
     - 0.038
   * - Rb on Ni(100), height 2.90 Angstrom
     - 3.90
     - 0.25
     - 0.09
     - 0.040
   * - Cs on Ni(100), height 3.00 Angstrom
     - 4.20
     - 0.24
     - 0.10
     - 0.045
   * - C on Ni(100), height 0.20 Angstrom
     - 1.05
     - 0.20
     - 0.07
     - 0.024
   * - Al on Ni(100), height 1.70 Angstrom
     - 2.30
     - 0.11
     - 0.09
     - 0.033
   * - Na on Ni(100), height 2.23 Angstrom
     - 3.00
     - 0.08
     - 0.07
     - 0.027
   * - O on Ni(100), height 0.77 Angstrom
     - 1.30
     - 0.08
     - 0.04
     - 0.018

The largest change is at 20 to 25 eV for most of them. On Ni(100) one atom is in each p(2x2) cell, above the hollow
place on both sides of five layers of Ni with a radius of 2.30 Bohr. No spheres overlap, and the muffin-tin zero is the
one of the bulk. The phases of the Ni atoms at the surface change by 0.03 to 0.07 rad there.

The mean potential between the spheres changes by up to 7 eV, for Al. A LEED program usually fits it. But on a surface
the potential of each atom moves against the one of the bulk, and no fit of one number repairs this.

We compared the new phases with those for densities of our own Hartree-Fock program, which has no line in common with
the original one. They differ by at most 0.006 rad, for Cs on Ni(100), and by at most 0.003 rad for the other examples
which we compared.

Sc, Y, La, Lu, Hf and many of the lanthanides and actinides had no solution with the default input. They have one now.

Names with a change inside
==========================

These have the same name, arguments, results and files as before, but another program does the work.

.. list-table::
   :header-rows: 1
   :widths: 45 55

   * - Name
     - What is new
   * - ``hartfock``, ``cavpot``, ``phsh_cav``, ``phsh_wil``, ``phsh_rel`` in ``phaseshifts.lib.libphsh``
     - They start the programs which ``phaseshifts fetch-bvh`` has installed, each call in its own process. Calls at
       the same time do not disturb each other. An error in the programs is a Python exception. Before, it could end
       Python. ``hartfock`` returns 0, and in 0.1.8 and 0.1.9 it returned None. ``cavpot`` returns the muffin-tin zero.
       For a slab this is the mean of its own, and before it was the one of the bulk again. The three with phase shifts
       return None as before, and those with the same names in ``phaseshifts.bvh`` return the phase shifts.
   * - ``phaseshifts.phshift2007``
     - Its functions copy the files from the installation. Without an installation they start ``fetch-bvh``, which
       asks. In a script, where nobody can answer, this is an error with the command to type. A file with another
       content in the folder is an error, so an edited Fortran file stays.
   * - ``phaseshifts.conphas``
     - Written new. See :ref:`faults_conphas` for the faults of the old module. The texts on the screen are different, for
       example "Jump of +1 pi between 80.0000 and 85.0000 eV removed".
   * - ``--backend viperleed`` and ``--backend eeasisss``
     - They start an installed ViPErLEED as its own program, with files. See :doc:`eeasisss_package`.
   * - ``--backend eeasisss`` without ViPErLEED or without ``--slab``, and
       ``phaseshifts.backends.EEASiSSSBackend(mode="native")``
     - They use EEASiSSS of 2021, after ``phaseshifts fetch-eeasisss``. This is another version than the one in
       ViPErLEED. The older versions of this package had this mode, but it never gave phase shifts. The option
       ``--backend-mode`` is new.
   * - ``phaseshifts.settings.COMPILE_MISSING``
     - It is always ``False``. The environment variables ``PHASESHIFTS_COMPILE_MISSING`` and
       ``PHASESHIFTS_SKIP_COMPILE_ON_IMPORT`` do nothing, because no import compiles anything.
   * - ``phsh`` and ``Wrapper.autogen_from_input`` without a folder for the intermediate files
     - Each run has a new private folder, and deletes it at the end. Before, all runs used the temporary folder of the
       system with the same names. So two runs at the same time could give each other's phase shifts without an error,
       and a density from an earlier run was used again. The returned names are now those of the copies.
   * - ``phsh -t DIR``, ``tmp_dir``
     - The files in the folder are as before. A missing folder is made. Before, it was not used without a message. A
       second run in this folder at the same time stops with an error.
   * - ``phsh -f viperleed``
     - It writes one file ``PHASESHIFTS`` with all atom types, in addition to the single files.
   * - ``Atorb.calculate_Q_density`` and ``MTZ_model.create_atorbs`` with ``output_dir``
     - The current folder of Python stays. Before, it was ``output_dir`` after the call, see `Example 2: a Python
       function`_.
   * - ``Atorb.gen_input`` with a name which is no element
     - It is a ``LookupError`` with the name. Before, it was an ``AttributeError`` of the package ``periodictable``.
   * - ``phsh`` with a wrong input
     - One line on the screen and the exit status 2. Before, it was a traceback and the exit status 1.
   * - Files for people: ``atorb_*.txt``, ``cluster*.i`` and ``*.cur``
     - The numbers have the same places, but the comments behind them have other words. The title of a ``curve`` file has
       only the name of the file, and its lines have no blank at the end.
   * - ``Converter.cleedpy_to_inputs`` without ``tmp_dir``
     - The two files are in a new folder for each call.
   * - ``phsh --atorbs-only``
     - Without ``-t`` the densities are in a new folder, which stays. Its name is on the screen. Without the programs it
       writes the input files of the atoms, says how to get the programs, and has the exit status 2.

Before and now, for the five functions:

.. code-block:: python

   from phaseshifts.lib import libphsh

   # before: this file could be of another version, and an error could end Python
   # now: the same line, and the error is "ProgramsNotInstalled" with the command, or "ProgramError" with the reason
   libphsh.hartfock("atorb_Ni.txt")

.. note:: If the old version could not install its library, it compiled the library at the first import. ``pip`` does not
   know this file and does not delete it. Version 1 does not use it, and gives a warning with its name. Please delete it
   then.

Old names with a hint
=====================

These work, and give a ``DeprecationWarning`` with the new name.

.. list-table::
   :header-rows: 1
   :widths: 50 50

   * - Old name
     - New name
   * - ``phaseshifts.leed.CLEED_validator``
     - ``phaseshifts.leed.CLEEDInputValidator``
   * - ``phaseshifts.leed.CLEED_validator.is_CLEED_file``
     - ``phaseshifts.leed.CLEEDInputValidator.is_cleed_file``
   * - ``phaseshifts.gui.MainWindow.main``
     - ``phaseshifts.gui.__main__.main``
   * - ``phaseshifts.gui.PeriodicTable.main``
     - ``phaseshifts.gui.PeriodicTable.PeriodicTableDialog``
   * - ``phaseshifts.gui.PeriodicTable.determineGuiFrontend``
     - ``qtpy.API_NAME``
   * - ``phaseshifts.gui.PeriodicTable.elements_dict``
     - ``phaseshifts.gui.PeriodicTable.ELEMENTS_DICT``
   * - ``phsh -i slab.inp`` (0.1.8 and 0.1.9)
     - ``phsh -s slab.inp``. The option ``-i`` is for JSON and YAML files since version 1.0.0. A file with the ending
       ``.inp``, ``.pmin`` or ``.i`` still works, with a message.

Before and now:

.. code-block:: python

   # before
   from phaseshifts.leed import CLEED_validator
   CLEED_validator.is_CLEED_file("Ni111_Cu.inp")

   # now
   from phaseshifts.leed import CLEEDInputValidator
   CLEEDInputValidator.is_cleed_file("Ni111_Cu.inp")

Names which are not offered any more
====================================

The modules can still be imported. The use of a name is the error ``NotOffered`` with the reason and with what to do.

.. list-table::
   :header-rows: 1
   :widths: 40 60

   * - Name
     - Reason, and what to do
   * - The other routines and data blocks of ``phaseshifts.lib.libphsh`` (48 in 0.1.8 and 0.1.9), for example ``sbfit``, ``abinitio`` and
       ``mtz``
     - They were inner parts of the programs, and a wrong argument could end Python or overwrite data. Use one of the
       five functions above. We know of no program outside of this package which used them. If you need one, please
       open an issue.
   * - ``phaseshifts.lib.hartfock`` and ``phaseshifts.lib.phsh``
     - These were translations of the programs into Python, which were not complete. Use ``phaseshifts.bvh``.
   * - ``phaseshifts.lib.EEASiSSS``, ``phaseshifts.atorb.eeasisss_hartfock``,
       ``phaseshifts.atorb.EEASiSSSAtorb.calculate_Q_density``, and the calculations of
       ``phaseshifts.wrappers.EEASiSSSWrapper``
     - The library of EEASiSSS is not a part of this package. Use ``phaseshifts.eeasisss.calculate`` with the version of
       2021, or ``--backend viperleed`` with an installed ViPErLEED. See :doc:`eeasisss_package`.
   * - The Fortran build inside of this package: ``_distutils_compat``, ``_f2py_shim``, ``_fortran_lib`` and
       ``helpers`` in ``phaseshifts.lib``, and the names of the compiler options in ``phaseshifts.phshift2007``
     - Nothing is compiled at an installation or an import. ``phaseshifts.bvh.installed()`` has the compiler and
       its options.
   * - ``FORTRAN_LIBS``, ``LIBPHSH_MODULE`` and ``compile_f2py_shared_library`` in ``phaseshifts.lib``
     - The package has no Fortran. Type ``phaseshifts fetch-bvh``.
   * - ``phaseshifts.tools.post_cibuildwheel_check``
     - It checked compiled wheels, and the package has none any more. ``tools/check_archives.py`` in the repository
       checks what is in the archives.
   * - ``phaseshifts.wasm.get_dist_dir``
     - The browser calculator returns with version 2.0. See :doc:`browser_calculator`.
   * - ``ProxyTransport``, ``checkProxySetting`` and ``test`` in ``phaseshifts.contrib.xmlrpc_urllib2_transport``
     - They worked only with Python 2. Use ``xmlrpc.client`` and ``urllib.request`` of Python.

``EEASiSSS``, ``_distutils_compat``, ``_f2py_shim``, ``helpers``, ``post_cibuildwheel_check`` and ``wasm`` were only in the
development version at GitHub, and never in a release.

These names give an ``AttributeError`` without a hint, because they were only imported there from another place or did
nothing:

* ``CLEED_validator`` in ``phaseshifts.phsh``. Take ``CLEEDInputValidator`` from ``phaseshifts.leed``.
* ``function_not_implemented`` in ``phaseshifts.phsh``.
* Functions of Python and NumPy which the modules imported, for example ``phaseshifts.conphas.loadtxt`` or
  ``phaseshifts.leed.glob``. Import them from their own module.

Before and now:

.. code-block:: python

   # before: one routine of the programs, for the default method
   from phaseshifts.lib.libphsh import sbfit

   # now: the whole calculation for one muffin-tin potential
   from phaseshifts import bvh
   bvh.phsh_rel("mufftin.d", "phasout", "dataph.d", "inpdat")

Files which are not in the package any more
===========================================

* The examples for Rh(111) and for some molecules on Ni, Rh and W, because they came with the original programs. The
  other examples have the same names as before and are made new by ``phaseshifts/examples/make_input_files.py``. Seven
  examples with gold had two atoms of the second layer on wrong sites. If you used ``cluster_Au_slab.i``,
  ``clusterAu111_Cl.i`` or ``cluster_Au_r3xr3_*`` as the start for an own file, please check the second layer. In
  ``cluster_Re_bulk.i`` the cell was 0.6 % too low, so its layers did not have equal distances.
* ``examples/CLEED/rubenz``, which belongs to CLEED. There is a new example ``examples/CLEED/nicu``.
* Tables of the NIST which no program used.
* The Fortran source ``libphsh.f`` and its compiled library, and the icon and resource files for Windows in
  ``phaseshifts/res``.
* The programs for the browser, see :doc:`browser_calculator`.

Why
===

There were two reasons.

* The library in the older versions had faults which changed the phase shifts without a message, see `issue 1
  <https://github.com/Liam-Deacon/phaseshifts/issues/1>`_. We compared it with the original programs. This showed
  faults of our conversion, and also some faults of the originals.
* The authors ask on `their page <https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html>`_ that everybody gets
  the programs from there. The older versions of this package had a changed copy of them. Now the package has only its
  own part, and it is under the MIT License. This licence is not for the programs. The authors decide about them.

For the second reason the repository starts new with version 1.0. The old one has the changed copy in each version, so it
is not public any more. The open issues are here, with new numbers.

Version 2.0 is planned with own programs, which are written new from the published theory.

For packagers
=============

The wheel is ``py3-none-any`` and needs only NumPy. Please package only this Python part, for example for conda-forge.
Do not add the programs of Barbieri and Van Hove or EEASiSSS to a package or a container. Each user gets them with
``phaseshifts fetch-bvh`` and ``phaseshifts fetch-eeasisss``. The authors of these programs do not support this package.

.. list-table:: What an installation needs
   :header-rows: 1
   :widths: 34 33 33

   * - Topic
     - 0.1.8 and 0.1.9
     - Now
   * - Python
     - 2.7, 3.5, 3.7 and 3.9 to 3.11 (wheels of 0.1.8), 3.8 or newer (0.1.9)
     - 3.9 or newer. 1.0.0 and 1.0.1 also take 3.8
   * - Other packages
     - ``numpy``, ``scipy``, ``periodictable``, ``typing_extensions``
     - ``numpy``
   * - Extras
     - ``atorb``, ``gui``, ``dev``, ``test``, ``doc``
     - ``atorb``, ``gui``, ``dev``, ``test``, ``docs``, ``input``, ``viperleed``
   * - Windows of ``phaseshifts.gui``
     - ``PyQt4`` (0.1.8), ``qtpy`` (0.1.9)
     - ``qtpy``, with ``pip install "phaseshifts[gui]>=1.0.1"``
   * - Compiler
     - needed if there is no wheel for the computer
     - only for ``phaseshifts fetch-bvh``
