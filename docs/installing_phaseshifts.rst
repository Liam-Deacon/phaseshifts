.. _installing_phaseshifts:

**********************************
Installing the phaseshifts package
**********************************

TLDR;
-----

For Python 3.8 or newer, on macOS and Linux. The first two commands make a new environment for Python in the current
folder::

  python3 -m venv phaseshifts-env
  source phaseshifts-env/bin/activate
  pip install "phaseshifts>=1.0.1"

This gets the programs of A. Barbieri and M. A. Van Hove from the page of the authors. It needs the compiler
``gfortran``, shows the terms and asks. Type ``y`` if you agree::

  phaseshifts fetch-bvh
  phsh --help

If the answer is ``invalid choice: 'fetch-bvh'``, your shell still uses an older ``phaseshifts`` from another place. Type
``hash -r`` and try again.

Please type the number too. Then ``pip`` does not take or keep an old version, which gives wrong phase shifts.
The first calculation is on the page :doc:`running`.

Details
-------

The `phaseshifts <https://pypi.org/project/phaseshifts/>`_ package needs Python 3.8 or newer and `numpy
<https://numpy.org>`_. It is pure Python, so ``pip`` compiles nothing. The programs which calculate the phase shifts are
not a part of it. You need them, and a Fortran compiler, for calculations only.

 1. Make an environment for Python and activate it. The commands are above. On Windows they are ``python -m venv
    phaseshifts-env`` and ``phaseshifts-env\Scripts\activate``. Without an environment many systems refuse ``pip
    install``. Then install the phaseshifts package::

      pip install "phaseshifts>=1.0.1"

    There are optional parts:

    ===============================================  =========================================================
    ``pip install "phaseshifts[viperleed]>=1.0.1"``  EEASiSSS of 2006 through ViPErLEED
    ``pip install "phaseshifts[input]>=1.0.1"``      structured input files (YAML or JSON) and their check
    ``pip install "phaseshifts[atorb]>=1.0.1"``      more helpers for elements in ``atorb``
    ``pip install "phaseshifts[gui]>=1.0.1"``        the graphical program (Qt)
    ``pip install "phaseshifts[docs]>=1.0.1"``       to build the documentation
    ``pip install "phaseshifts[test]>=1.0.1"``       to run the tests
    ``pip install "phaseshifts[dev]>=1.0.1"``        tools for development
    ===============================================  =========================================================

 2. Install the Fortran compiler ``gfortran``.

    ==================  =======================================================
    Mac OS X            ``brew install gcc``
    Debian/Ubuntu       ``sudo apt-get install -y gfortran``
    Windows, MSYS2      ``pacman -S mingw-w64-ucrt-x86_64-gcc-fortran``
    Windows, Conda      ``conda install -c conda-forge gfortran``
    ==================  =======================================================

 3. Get the programs::

      phaseshifts fetch-bvh

    The command shows the terms of the authors and asks. Then it gets the official archive, corrects known faults,
    compiles the programs and tests them. :doc:`fetching_the_programs` has the options, for example for a computer
    without a connection to the internet.

 4. A simple check may suffice using an interactive session of the python interpreter:

      >>> import phaseshifts
      >>> from phaseshifts import bvh
      >>> bvh.installed() is not None
      True

    If these execute without errors then it is likely that all is well, but in case of
    problems or bugs please `open an issue <https://github.com/Liam-Deacon/phaseshifts/issues>`_ and I will do my best
    to address the problem quickly.

.. note:: Nothing is downloaded or compiled at the installation or at an import, only by the command
          ``phaseshifts fetch-bvh``. Scripts without an answer to the question need ``phaseshifts fetch-bvh --yes``.

.. note:: If you update from a version before 1.0, please read :doc:`changes_in_version_1`.

Development
-----------

This is best in its own environment::

  git clone https://github.com/Liam-Deacon/phaseshifts
  cd phaseshifts
  pip install -e ".[dev,test]"
  make check

``make check`` runs the test suite. The tests which need the programs are skipped if the programs are not installed. With
the environment variable ``PHASESHIFTS_REQUIRE_PROGRAMS=1`` they are errors. For EEASiSSS of 2021 this is
``PHASESHIFTS_REQUIRE_EEASISSS=1``.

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
