.. _PortingNotes:

==============================
``phshift2007`` Porting Notes
==============================

.. note::

    This page is about the versions before 1.0, which had a changed copy of the programs, the file ``libphsh.f``.
    Since version 1.0 this package gets the original programs from the page of the authors, corrects a small number of
    lines and compiles them on your computer. See :doc:`changes_in_version_1` and :doc:`fetching_the_programs`.
    The notes stay here, because phase shifts from these versions are in use.

This document contains notes on porting the original Barbieri / Van Hove
`phshift2007 <https://www.icts.hkbu.edu.hk/VanHove_files/leed/phshift2007.zip>`_
phase shift package code into the phaseshifts package.

In order to compile the FORTRAN code on a modern system as a library, a number of changes were
made, including:

* The original code was written in FORTRAN 77 with some FORTRAN 66 features
  that are not allowed in common open source f77 compilers such as ``gfortran`` and ``flang``.
  In addition, some language-intrinsic functions were not portable such as ``DFLOAT``
  and were replaced with the equivalent standard functions, e.g. ``DFLOAT``
  (a GNU extension) was replaced with ``DBLE`` [1]_ and ``dexp`` replaced with ``exp``.
* In order to use as a callable library, ``PROGRAM`` units were replaced with ``SUBROUTINE``
  blocks. As part of this process these subroutines gained additional parameters for the input/output
  file names. Without these changes there would be multiple main blocks and the code would not be
  suitable for inclusion in a shared library.
* Data types were updated to be FORTRAN 77 compatible. Notably, ``HOLLERITH`` [2]_ constants
  representing string constants were replaced with the standard ``CHARACTER`` type.
* Leading tabs were replaced with 7 spaces to avoid ``-Wtabs`` warnings on ``gfortran`` due to the
  fact that tabs are not members of the Fortran Character Set [3]_ .

Additional changes were made to improve the readability of the code:

* Translated the comments in ``PHSH3.FOR`` (i.e. the CONPHAS program) from German to English.
  The module ``phaseshifts.conphas`` does this work. It is written new for version 1.0.
* Trailing whitespace was removed from all lines.
* Continuation lines such as those starting with ``'     1'`` were replaced with ``'     +'`` to
  improve readability by more easily distinguishing continuation lines from labels.
* ``real*8`` was replaced with ``double precision`` (and related casts, i.e. ``dfloat`` to ``dble``).
* ``GOTO`` semantics and DO with labels were refactored to more closely resemble other modern
  programming language constructs.
* ``c$OMP PARALLEL DO`` blocks were added where appropriate to allow for parallel execution of
  loops via OpenMP. This is only enabled when compiling with ``-fopenmp``.

.. [1] Commit fbd701e in the old repository, which is not public any more.
.. [2] https://en.wikipedia.org/wiki/Hollerith_constant#Examples
.. [3] https://gcc.gnu.org/onlinedocs/gfortran/Error-and-Warning-Options.html#index-Wtabs

.. danger::

    Even with the original code, the LEED Calculation Home Page offers no guarantees of correctness
    in the calculated phase shifts. Furthermore, compiling the code with a modern compiler
    against an unknown benchmark means that there are no assurances that the compiled programs
    will produce the same results as the original code authors' intended. There are probably plenty
    of bugs, as such please open an issue if you find any.

.. note::

    The first notebook on the page :doc:`notebooks` shows how to get, build and run the original programs. The older
    notebook ``porting-phshift2007-notes.ipynb`` in the main folder of the repository is only a record of the first
    conversion.

.. warning::

    Significant changes were made to the original code in order to port it for ``f2py``. Some of them were wrong and
    changed the phase shifts, see :doc:`changes_in_version_1`. Since version 1.0 you can get the original programs with
    ``phaseshifts fetch-bvh --uncorrected``, to compare results. ``make phshift2007`` puts the programs into
    the folder ``bin``. They have only a part of the corrections, see :doc:`phshift2007`.

Compiler Notes
--------------

When originally porting the code back in 2014, the code was compiled with f2py,
Python 2.7 (32-bit) and the mingw32 toolchain on Windows 7 (installed together
via `Python(x, y) <https://python-xy.github.io/>`_ version <2.7.6.1). This was
a more permissive compiler toolchain than modern GCC-toolchain `gfortran <https://gcc.gnu.org/fortran/>`_
and LLVM-based `(classic) flang <https://github.com/flang-compiler/flang>`_ compilers tested
for the release v0.1.7.

.. note::

    According to wikipedia [4]_ ``g77`` is no longer included in the GCC project since v4
    as the maintainer decided to no longer support it. Another prominent fortran compiler ``g95``
    was also discontinued in 2012 and has diverged considerably from the original GNU compiler
    collection. As such it is possible that the fortran compiler included in the mingw32 toolchain
    used in the original porting was one of these compilers and this would explain why additional
    changes were required to compile the code with modern compilers.

.. [4] https://en.wikipedia.org/wiki/GNU_Compiler_Collection#Fortran

.. tip::

    Those wishing to perform a Windows build would be advised to use `Anaconda <https://www.anaconda.com/>`_
    and can be installed on Windows 10/11 using :command:`winget install --id Anaconda.Anaconda3`.
    Once installed, the conda environment can be installed with :command:`conda env create -f environment.yml`
    and activated with :command:`conda activate phaseshifts`. The phshift2007 code `could` then be compiled with
    :command:`gfortran -static-libgcc -static-libgfortran ...` (however no modern Windows build has been tried yet)


Compiler Test Matrix
--------------------

The following table compilers provides some summary information on compilers and platforms tested:

+------------------+--------+----------------+--------------+--------+---------------------------------------------------------+--------------+--------------+
| Compiler         | Version| Platform       | Architecture | Status | Notes                                                   | Date Tested  | Commit / Tag |
+==================+========+================+==============+========+=========================================================+==============+==============+
| gfortran         | 11     | Ubuntu 22.04   | x86_64       | ✔      | Built via ``ubuntu-latest`` GitHub Action runner [5]_   | 2024-01-21   | v0.1.8 [6]_  |
+------------------+--------+----------------+--------------+--------+---------------------------------------------------------+--------------+--------------+
| gfortran         | 11     | Mac OS X 12    | x86_64       | ✔      | Built via ``macos-latest`` GitHub Action runner [5]_    | 2024-01-21   | v0.1.8 [6]_  |
+------------------+--------+----------------+--------------+--------+---------------------------------------------------------+--------------+--------------+

.. [5] A workflow of the old repository, which is not public any more.
.. [6] A release of the old repository, which is not public any more.

Phase Shift Workflow Summary
----------------------------

See the table on the page :doc:`bvh_package`. The official programs read and write files with fixed names.

Workflow Steps
~~~~~~~~~~~~~~

1. **STEP 0, atomic orbitals (PhSh0)**: from ``atorb`` to a density for each element.

2. **STEP 1, muffin-tin potential (PhSh1)**: from ``cluster.i`` and ``atomic.i`` (all densities, one after the other) to
   ``mufftin.d``.

3. **STEP 2, phase shifts (one of the PhSh2 programs)**: from ``mufftin.d`` to ``phasout`` and ``dataph.d``.

4. **STEP 3, jumps by pi (PhSh3)**: from a part of ``phasout`` for each atom type to ``leedph.d``.

Known Issues
------------

These issues of ``libphsh.f`` ended with version 1.0:

1. The code was not thread-safe. This was due to the use of global variables
   in the original code as well as large arrays that do not fit into stack memory.
   Now each call has its own process.
2. Many minor compiler warnings were ignored, such as those related to
   implicit typing of variables. Now ``phaseshifts fetch-bvh`` tests the compiled programs with known numbers.
