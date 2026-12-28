.. _changes_in_version_1:

********************
Changes in version 1
********************

Version 1.0.1
=============

**The numbers are different for all elements with a partly filled shell.** In the calculation of an atom each electron
of such a shell also repelled itself, so the atom was too large. This fault is in the original program and in all
versions of this package up to 1.0.0. The new correction ``open-shells`` repairs it. See :ref:`open_shells` for the
details.

Programs which were built with version 1.0.0 are not used any more. Each calculation stops with a message until you
type this again::

  phaseshifts fetch-bvh

It takes the archive which is already on your computer. If you use the files from
``python -m phaseshifts.phshift2007``, make them again too.

**Delete old densities.** ``phsh -t DIR`` uses the files ``at_*.i`` which are in this folder. Files from an older
version have the fault, and nothing in them shows it.

.. list-table:: Largest change of a phase for l = 0 to 8 and 20 to 300 eV
   :header-rows: 1
   :widths: 34 66

   * - Where
     - Size in rad
   * - Crystals
     - Ti, V, Cr, TiC and TiN 0.12 to 0.16. Fe and Mn 0.07 to 0.08. Co, Nb, Mo, Ta and W 0.05, also O in MgO and NiO.
       Ni, Si and Cl 0.03 to 0.04. Cu, Al, Na, K, Pt, Au and Pb below 0.01
   * - Atoms on a surface of Ni, with the muffin-tin zero of the bulk
     - K 0.44. C 0.20, N 0.16, Al 0.15, Na 0.12 and Cu 0.11. H, O and S 0.08. Cl 0.06

These are single examples, and the largest changes are near 20 eV. From 100 eV on they are at most 0.06 in the crystals
and 0.09 on a surface. The mean potential between the spheres changes by up to 7 eV, for Al. A LEED program usually
fits it. But on a surface the potential of each atom moves against the one of the bulk, and no fit of one number
repairs this.

We compared the new phases with those for densities of our own Hartree-Fock program, which has no line in common with
the original one. They differ by at most 0.003 rad, for W.

These results do not change: atoms with full shells only, such as Mg, Ca, Zn, Pd and the noble gases, and densities
with a local exchange. So EEASiSSS of 2021 is not concerned, because its densities have a local exchange.

Sc, Y, La, Lu, Hf and many of the lanthanides and actinides had no solution with the default input. They have one now.

In short
========

* The programs of A. Barbieri and M. A. Van Hove are not a part of this package any more. You get them from the page
  of the authors with one command::

    pip install "phaseshifts>=1.0"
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
