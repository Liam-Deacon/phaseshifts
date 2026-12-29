Which program for my phase shifts?
==================================

Several programs calculate phase shifts for LEED, with similar models.
This page says when another one than this library is the better choice.

.. list-table::
   :header-rows: 1
   :widths: 46 54

   * - My situation
     - Take
   * - I start a new LEED calculation
     - **This library.** It needs no compiler and no download
   * - I want to repeat a published calculation
     - The program named in the article. For the programs of Barbieri and
       Van Hove take `phaseshifts 1.x`_, which gets and corrects them
   * - The fit stays bad for an oxide or over a wide range of energies
     - First let the inner potential change with the energy in the LEED
       program. Then try EEASiSSS
   * - I work with ViPErLEED
     - ViPErLEED makes them by itself, with its own version of EEASiSSS
   * - Much charge moves between the atoms
     - A self-consistent potential from a program for solids. Give it to
       :doc:`this library as a table <tables>`
   * - My electrons have only a few eV
     - A method with a self-consistent potential of any shape. Spheres
       with a constant between them are a poor model there
   * - The result is important
     - Two of them. Fit the inner potential again for each. If the
       structure changes by more than its error, the phase shifts matter

Do not mix phase shifts of different programs in one calculation. Their
zeros of energy are different.

.. _phaseshifts 1.x: https://liam-deacon.github.io/phaseshifts/

Side by side
------------

State of 28th December 2026.

.. list-table::
   :header-rows: 1
   :stub-columns: 1
   :widths: 22 26 26 26

   * -
     - This library
     - Barbieri and Van Hove
     - EEASiSSS (2021)
   * - Free atom
     - Local density or Hartree-Fock
     - Hartree-Fock or a local exchange
     - Takes a density from another program
   * - Potential changes with the energy
     - No
     - No
     - Yes
   * - Radii of the spheres
     - Touching, or yours
     - Yours
     - Chosen by the program, may overlap
   * - Relativity
     - Dirac equation, each spin
     - Dirac or Schrödinger equation
     - Dirac equation, each spin
   * - Numerical error
     - Estimated for each phase
     - No estimate
     - No estimate. `phaseshifts 1.x`_ compares two methods
   * - Language
     - Rust, C, Python, JavaScript
     - Fortran
     - Fortran
   * - Needs a compiler
     - No
     - Yes
     - Yes
   * - In a web page
     - Yes
     - No
     - No
   * - May I pass it on?
     - Yes, MIT licence
     - Free to use, but only its authors pass it on
     - Yes, GPL

How far apart are the results?
------------------------------

Six crystals (Al, Ni, Cu, W, Pt and MgO), l from 0 to 8, energies from 20
to 300 eV. The largest difference of any phase:

.. list-table::
   :header-rows: 1
   :widths: 70 30

   * - Compared with this library
     - Largest difference (rad)
   * - Programs of Barbieri and Van Hove as corrected by `phaseshifts 1.x`_,
       same settings
     - 0.003
   * - The same programs as published, same settings
     - 0.07
   * - This library with the default atom and exchange of
       `phaseshifts 1.x`_, instead of its own defaults
     - 0.04

So with equal settings the two programs, which were written
independently, confirm each other. For these crystals the choice of the
model changed more than the choice between them. :doc:`Repeat the comparison
<notebooks/6_compare_with_the_original_programs>` and see it for your l.

What this comparison does not say
---------------------------------

- It does not say which phases fit measured curves best. We did not test
  this.
- Both programs use the same picture of a crystal, so they share its
  weak points: round potentials, a constant between the spheres, and
  charge which cannot move.
- We did not compare this library with EEASiSSS yet.
