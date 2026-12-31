.. _installing_phaseshifts:

**********************************
Installing the phaseshifts package
**********************************

TLDR;
-----

.. until-release
   For Python 3.9 or newer. The first two commands make a new environment for Python in the current folder::

     python3 -m venv phaseshifts-env
     source phaseshifts-env/bin/activate
     pip install "phaseshifts>=2.0"
     phsh --version

   On Windows they are ``python -m venv phaseshifts-env`` and ``phaseshifts-env\Scripts\activate``. Without an environment many
   systems refuse ``pip install``.

   This is all. You need no compiler and no other program. The first calculation is on the page :doc:`running`.

   Please type the number too. Then ``pip`` does not take or keep an old version.

.. now

For Python 3.9 or newer. :ref:`Version 2.0 is not out yet <not_out_yet>`, so it comes from a checkout. The first two
commands make a new environment for Python in the current folder::

  python3 -m venv phaseshifts-env
  source phaseshifts-env/bin/activate
  git clone https://github.com/Liam-Deacon/phaseshifts
  cd phaseshifts
  pip install -e .
  phsh --version

On Windows the first two are ``python -m venv phaseshifts-env`` and ``phaseshifts-env\Scripts\activate``. Without an
environment many systems refuse ``pip install``.

This is all. You need no compiler and no other program. The first calculation is on the page :doc:`running`.

.. /until-release

Details
-------

The `phaseshifts <https://pypi.org/project/phaseshifts/>`_ package is pure Python. ``pip`` also installs `numpy
<https://numpy.org>`_ and the library ``phaseshifts-core``, which calculates. This library is compiled, and ``pip`` takes the
file for your system. In Python its name is ``phaseshifts_core``.

There are optional parts:

.. until-release
   ===============================================  =========================================================
   ``pip install "phaseshifts[input]>=2.0"``        structured input files (YAML or JSON) and their check
   ``pip install "phaseshifts[viperleed]>=2.0"``    EEASiSSS of 2006 through ViPErLEED
   ``pip install "phaseshifts[atorb]>=2.0"``        more helpers for elements in ``atorb``
   ``pip install "phaseshifts[gui]>=2.0"``          the graphical program (Qt)
   ``pip install "phaseshifts[docs]>=2.0"``         to build the documentation
   ``pip install "phaseshifts[test]>=2.0"``         to run the tests
   ``pip install "phaseshifts[dev]>=2.0"``          tools for development
   ===============================================  =========================================================

.. now

In the folder of the checkout:

=================================  =========================================================
``pip install -e ".[viperleed]"``  EEASiSSS of 2006 through ViPErLEED
``pip install -e ".[input]"``      structured input files (YAML or JSON) and their check
``pip install -e ".[atorb]"``      more helpers for elements in ``atorb``
``pip install -e ".[gui]"``        the graphical program (Qt)
``pip install -e ".[docs]"``       to build the documentation
``pip install -e ".[test]"``       to run the tests
``pip install -e ".[dev]"``        tools for development
=================================  =========================================================

.. /until-release

To look if the library is there, use an interactive session of the python interpreter:

  >>> import phaseshifts
  >>> from phaseshifts import core
  >>> module, version = core.library()

If these execute without errors then all is well. Otherwise the message names what is missing. In case of problems or bugs
please `open an issue <https://github.com/Liam-Deacon/phaseshifts/issues>`_ and I will do my best to address the problem
quickly.

.. note:: Nothing is downloaded or compiled at an import or by ``phsh``.

.. note:: If you update from version 1, please read :ref:`from_version_1`. From a version before 1.0 read
          :doc:`changes_in_version_1` too.

.. _other_systems:

Other systems
-------------

There is a file of the library for these systems, with the usual Python (CPython):

=======  ==========================================
Linux    64 bit, Intel and Arm (x86_64, aarch64)
macOS    Intel and Arm
Windows  64 bit, Intel and Arm
=======  ==========================================

**Everywhere else**, for example with 32 bit, on BSD or with PyPy, ``pip`` installs this package without the library. You can
read and write all files, and use the programs of other authors. ``phsh`` needs ``--backend bvh`` then, see
:doc:`fetching_the_programs`. Without it, a message names your system and what is missing. If you have the compiler of `Rust
<https://rustup.rs>`_, you can try to compile the library. We did not test this on these systems::

  pip install "phaseshifts-core>=2.0,<3"

.. until-release
   **In two cases** ``pip`` **does not see the difference**: a Python for 32 bit on a system with 64 bit, and a Python without
   the global lock (``python3.13t``, ``python3.14t``). There it tries to compile the library, and without Rust it stops with an
   error. These commands leave the library out::

     pip install numpy
     pip install --no-deps "phaseshifts>=2.0"

.. now

**In two cases** ``pip`` **does not see the difference**: a Python for 32 bit on a system with 64 bit, and a Python without
the global lock (``python3.13t``, ``python3.14t``). There it tries to compile the library, and without Rust it stops with an
error. These commands, in the folder of the checkout, leave the library out::

  pip install numpy
  pip install --no-deps -e .

.. /until-release

The programs of other authors
-----------------------------

You need this part only for ``phsh --backend bvh`` and for EEASiSSS, for example to repeat a result of version 1.

 1. Install the Fortran compiler ``gfortran``.

    ==================  =======================================================
    macOS               ``brew install gcc``
    Debian/Ubuntu       ``sudo apt-get install -y gfortran``
    Windows, MSYS2      ``pacman -S mingw-w64-ucrt-x86_64-gcc-fortran``
    Windows, Conda      ``conda install -c conda-forge gfortran``
    ==================  =======================================================

 2. Get the programs of A. Barbieri and M. A. Van Hove from the page of the authors::

      phaseshifts fetch-bvh

    The command shows the terms of the authors and asks. Type ``y`` if you agree. Then it gets the official archive,
    corrects known faults, compiles the programs and tests them. :doc:`fetching_the_programs` has the options, for example
    for a computer without a connection to the internet. Scripts without an answer to the question need
    ``phaseshifts fetch-bvh --yes``.

    If the answer is ``invalid choice: 'fetch-bvh'``, your shell still uses an older ``phaseshifts`` from another place.
    Type ``hash -r`` and try again.

 3. Look if they are there::

      python -m phaseshifts.bvh status

For EEASiSSS see :doc:`eeasisss_package`.

Development
-----------

This is best in its own environment::

  git clone https://github.com/Liam-Deacon/phaseshifts
  cd phaseshifts
  pip install -e ".[dev,test]"
  make check

``make check`` runs the test suite. The tests which need the library or the programs are skipped if these are not
installed. With the environment variable ``PHASESHIFTS_REQUIRE_PROGRAMS=1`` missing programs are an error. For EEASiSSS of
2021 this is ``PHASESHIFTS_REQUIRE_EEASISSS=1``.

Build distributions
-------------------

To build source distributions and wheels locally, use the standard ``build``
module or the Makefile targets::

  # With build
  python -m pip install build
  python -m build

  # Or via Makefile
  make sdist
  make wheel

``python tools/check_archives.py`` builds both and checks that no file or text of the programs of other authors is inside.
