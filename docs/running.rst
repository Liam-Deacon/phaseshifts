.. _running:

*******
Running
*******

The command ``phsh`` does all steps from the input files to the phase shifts. Before the first calculation, install the
package and get the programs of A. Barbieri and M. A. Van Hove once, see :doc:`installing_phaseshifts`.

To see how an atomic density becomes a row of the CLEED file, see :doc:`how_it_works`.

The first calculation
=====================

This is nickel, Ni(111), with one layer of copper. The first command copies the examples of the package into a new folder
``examples``::

  python -c "import shutil, phaseshifts; shutil.copytree(phaseshifts.__path__[0] + '/examples', 'examples')"
  cd examples/CLEED/nicu
  phsh -b Ni111_Cu.bul -s Ni111_Cu.inp -f cleed

``-b`` is the file for the bulk, ``-s`` the file for the surface, and ``-f`` the format of the results. This takes some
seconds and makes these files:

* ``Ni_metal.phs`` and ``Cu_top.phs``, the phase shifts. CLEED reads them as they are. The first line has the number of
  the energies (117) and the highest l (10). Then there are two lines for each energy: the energy in Hartree (from 20 to
  600 eV in steps of 5 eV), and the phases in rad.
* ``atorb_Ni.txt`` and ``atorb_Cu.txt``, the input for the free atoms. You do not need them.

The names of the results are those of the atoms in the input files, here in the lines ``pb: Ni_metal ...`` and ``po: Cu_top
...``. If the environment variable :envvar:`CLEED_PHASE` names the folder in which CLEED looks for phase shifts, ``phsh``
writes them there.

Your own surface
================

Write one file for the bulk (``.bul``) and one for the surface (``.inp``), as for CLEED, and give both to ``phsh``. The
part before ``_`` in the name of an atom is its element. Atoms with different neighbours need different names::

  phsh -b model.bul -s model.inp -f cleed

``-r 20 300 5`` changes the energies, and ``-l 8`` the highest l. The files can also have the format of the programs
(``cluster*.i``), see :doc:`bvh_package`.

Without the programs the command checks your input files and then says what to type. ``phsh.py``, ``phaseshifts phsh`` and
``python -m phaseshifts.phsh`` are the same command. All options are on the page :doc:`scripts`.

With docker
===========

If you do not want a Fortran compiler on your computer, docker is another way. You build the image yourself, because no
image of version 1.0 is published. It has the Python part and a compiler, but not the programs. So the second command
puts them into a volume::

  # build the image, in the folder of the repository
  docker build -t phaseshifts -f dockerfiles/phaseshifts-phsh.dockerfile .

  # obtain the programs, only once
  docker run -it -v phaseshifts-programs:/programs --entrypoint phaseshifts phaseshifts fetch-bvh

  # display the usage
  docker run phaseshifts

  # or more generally (adjust as needed)
  docker run -v phaseshifts-programs:/programs -v /path/to/host/input/data:/data phaseshifts [<phsh-args> ...]

.. warning:: Please do not publish an image which has the programs inside. The authors ask that everybody gets them
             from their page.

.. note:: Calculations at the same time do not disturb each other. Each call of a program has its own process and its
          own folder. The library in the versions before 1.0 was not thread-safe.


Browser-Based Calculator
========================

The calculator for the browser returns with version 2.0, see :doc:`browser_calculator`.
