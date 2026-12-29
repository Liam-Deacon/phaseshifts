.. _running:

*******
Running
*******

The command ``phsh`` does all steps from the input files to the phase shifts. Before the first calculation, install the
package, see :doc:`installing_phaseshifts`. You need nothing else.

To see how an atomic density becomes a row of the CLEED file, see :doc:`how_it_works`.

The first calculation
=====================

This is nickel, Ni(111), with one layer of copper. The first command copies the examples of the package into a new folder
``examples``::

  python -c "import shutil, phaseshifts; shutil.copytree(phaseshifts.__path__[0] + '/examples', 'examples')"
  cd examples/CLEED/nicu
  phsh -b Ni111_Cu.bul -s Ni111_Cu.inp -f cleed

``-b`` is the file for the bulk, ``-s`` the file for the surface, and ``-f`` the format of the results. This takes some
seconds. The first line on the screen says what calculates::

  Backend: core, the library phaseshifts_core 2.0.0. For the numbers of version 1 use --backend bvh. With neutral atoms
  they differed by up to 0.09 rad in our tests, see https://liam-deacon.github.io/phaseshifts/new_library.html#from-version-1

The results are ``Ni_metal.phs`` and ``Cu_top.phs``. CLEED reads them as they are. The first line has the number of the
energies (117) and the highest l (15). Then there are two lines for each energy: the energy in Hartree (from 20 to 600 eV in
steps of 5 eV), and the phases in rad. The other lines on the screen are explained in :ref:`new_library_example`.

The names of the results are those of the atoms in the input files, here in the lines ``pb: Ni_metal ...`` and ``po: Cu_top
...``. If the environment variable :envvar:`CLEED_PHASE` names the folder in which CLEED looks for phase shifts, ``phsh``
writes them there.

Your own surface
================

Write one file for the bulk (``.bul``) and one for the surface (``.inp``), as for CLEED, and give both to ``phsh``. The
part before ``_`` in the name of an atom is its element. Atoms with different neighbours need different names::

  phsh -b model.bul -s model.inp -f cleed

``-r 20 300 5`` changes the energies, and ``-l 8`` the highest l. The files can also have the format of the older programs
(``cluster*.i``), see :doc:`bvh_package`, or be one file in JSON or YAML, see :doc:`input_files`.

``phsh.py``, ``phaseshifts phsh`` and ``python -m phaseshifts.phsh`` are the same command. All options are on the page
:doc:`scripts`.

With the older programs
=======================

``--backend bvh`` calculates the same example with the programs of A. Barbieri and M. A. Van Hove, as in version 1. They
are not a part of this package. The first command gets them, only once, and needs the compiler ``gfortran``. See
:doc:`fetching_the_programs`::

  phaseshifts fetch-bvh
  phsh --backend bvh -b Ni111_Cu.bul -s Ni111_Cu.inp -f cleed

The files have the same names and other numbers, with l = 0 to 10. So use another folder if you want to keep both. For
EEASiSSS see :doc:`eeasisss_package`.

With docker
===========

You build the image yourself, because no image is published. It has this package, the library and a Fortran compiler, but
not the programs of other authors::

  # build the image, in the folder of the repository
  docker build -t phaseshifts -f dockerfiles/phaseshifts-phsh.dockerfile .

  # display the usage
  docker run phaseshifts --help

  # calculate (adjust as needed)
  docker run -v /path/to/host/input/data:/data phaseshifts [<phsh-args> ...]

  # only for --backend bvh: obtain the programs once, into a volume, and use this volume
  docker run -it -v phaseshifts-programs:/programs --entrypoint phaseshifts phaseshifts fetch-bvh
  docker run -v phaseshifts-programs:/programs -v /path/to/host/input/data:/data phaseshifts --backend bvh [<phsh-args> ...]

.. warning:: Please do not publish an image which has the programs of other authors inside. The authors ask that everybody
             gets them from their page.

.. note:: Calculations at the same time do not disturb each other. Each run has its own folder for intermediate files, and
          each call of an older program has its own process.
