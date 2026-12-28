.. _changes_in_version_1:

********************
Changes in version 1
********************

Version 1.1.0
=============

**No result changes.** The corrections of the programs are the same as in version 1.0.1, so you do not have to calculate
or fetch anything again.

* Python 3.9 is the oldest version. With Python 3.8, pip installs version 1.0.1.
* The unfinished windows (``phaseshifts.gui``) can open and save settings files now. With Qt 5 and 6 this did not work.
  The code would also have run the text of such a file as Python code. Now it reads only values.
* **Only the optional file with the details of the potential was wrong** (``info_file`` of ``cavpot``, ``*_info.txt`` of
  ``MTZ_model.calculate_MTZ``). The potential file, the muffin-tin zero and the phase shifts are the same digit by
  digit. If you used the table of the potential in the details, make the file again:

  * For a crystal with one atom type the whole table was too high, by 0.90 Ry for Al and by 0.88 Ry for Cu. The
    versions 1.0.0 and 1.0.1 have this fault.
  * For a slab the table was relative to the zero of the slab, and the potential file to the zero of the bulk. Now both
    are relative to the zero of the bulk, and the header says it.
  * With charges in the cluster file (valences) the table was wrong by up to 0.5 % of the potential of the charge, at
    radii below 0.01 Bohr.

* Some small faults outside of the calculations are repaired. For example ``ELEMENTS[:]`` was empty, and
  ``Atorb.update_config()`` had no effect. The file ``ChangeLog`` has the list.
* :ref:`The reference <api>` describes all arguments, results, errors and units of the public functions.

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
potential in ``phsh_rel``. For them the advice stays: calculate again, see `Results which are different`_.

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

In short
========

* The programs of A. Barbieri and M. A. Van Hove are not a part of this package any more. You get them from the page
  of the authors with one command::

    pip install "phaseshifts>=1.0.1"
    phaseshifts fetch-bvh

  Type this in the environment which has the old version, and please type the number too. Then ``pip`` does not keep the
  old version. After it ``phsh --version`` shows the new one. If a command is still the old one, type ``hash -r``, because
  some shells remember where it was.

  The command shows the terms of the authors and asks. Then it fetches the official archive, corrects known faults
  on your computer, compiles the programs and tests them. You need a Fortran compiler. See
  :doc:`fetching_the_programs`.
* After this your old scripts, commands and input files work as before. Section `What stays`_ says how this is tested.
* **The numbers are different.** The versions 0.1.2-dev to 0.1.9 gave wrong phase shifts. Please calculate them
  again. See `Results which are different`_.
* This package is pure Python now. ``pip install`` does not compile anything and does not fetch the
  programs.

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

What stays
==========

* The commands ``phsh``, ``phsh.py`` and ``phaseshifts``, with all options and environment variables.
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

Results which are different
===========================

All sizes are from single examples. Other structures can have larger differences. The ``ChangeLog`` has all faults.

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
those of the originals on purpose. `Version 1.0.1`_ corrects one more:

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

There is no option in this package which brings the wrong numbers back. To compare with the untouched programs, type
``phaseshifts fetch-bvh --uncorrected``. The titles of the results then have the text "(not corrected)".

Some input which gave ``nan``, an empty file or a wrong number is an error now. Examples are an element without a
solution in the atomic calculation, spheres which overlap completely, a radius which is not a number, and a density of
another element. If a calculation ends with an error, the result files of an earlier run stay as they are. Before,
they could be empty. A result file which cannot be written is an error before the calculation, and then no other result
file changes.

The file ``atorb_<element>.txt`` in the current folder is only written if it is not there. An edited one stays as it is,
and one line on the screen says so. To calculate with your own input for an atom, use
``Atorb.calculate_Q_density(input="atorb_Ni.txt", output_dir="files")``. This writes the density ``files/at_Ni.i``. Then
use ``phsh`` with your usual options and with ``-t files``, and it takes this density.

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
       Python. They return the same as before: 0, the muffin-tin zero, and None for the three with phase shifts. The
       functions with the same names in ``phaseshifts.bvh`` also return the phase shifts.
   * - ``phaseshifts.phshift2007``
     - Its functions copy the files from the installation. Without an installation they start ``fetch-bvh``, which
       asks. In a script, where nobody can answer, this is an error with the command to type. A file with another
       content in the folder is an error, so an edited Fortran file stays.
   * - ``phaseshifts.conphas``
     - Written new. Faults of the old module are listed in the ``ChangeLog``.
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
   * - ``phsh -i slab.inp`` (version 0.1.8)
     - ``phsh -s slab.inp``. The option ``-i`` is for JSON and YAML files since version 0.1.9. A file with the ending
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
   * - The other 55 routines and data blocks of ``phaseshifts.lib.libphsh``, for example ``sbfit``, ``abinitio`` and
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
   * - ``phaseshifts.tools.post_cibuildwheel_check``
     - It checked compiled wheels, and the package has none any more. ``tools/check_archives.py`` in the repository
       checks what is in the archives.
   * - ``phaseshifts.wasm.get_dist_dir``
     - The browser calculator returns with version 2.0. See :doc:`browser_calculator`.
   * - ``ProxyTransport``, ``checkProxySetting`` and ``test`` in ``phaseshifts.contrib.xmlrpc_urllib2_transport``
     - They worked only with Python 2. Use ``xmlrpc.client`` and ``urllib.request`` of Python.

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
* The programs for the browser, see :doc:`browser_calculator`.

For packagers
=============

The wheel is ``py3-none-any`` and needs only NumPy. Please package only this Python part, for example for conda-forge.
Do not add the programs of Barbieri and Van Hove or EEASiSSS to a package or a container. Each user gets them with
``phaseshifts fetch-bvh`` and ``phaseshifts fetch-eeasisss``. The authors of these programs do not support this package.
