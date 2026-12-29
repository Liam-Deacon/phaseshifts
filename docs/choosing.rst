.. _choosing:

*****************************
Which phase shifts to choose?
*****************************

For the equations and a worked example with aluminium and gold, see :doc:`how_it_works`.

- **If you have no special reason, take the library of this package.** This is ``phsh`` without ``--backend``. It needs no
  compiler, and :doc:`running` has a first example.
- **If you want to repeat a result of version 1, or to compare with it, take the programs of Barbieri and Van Hove with
  our corrections.** ``phaseshifts fetch-bvh`` gets them, and ``phsh --backend bvh`` uses them.
- **If an atom has a charge, take the library.** The programs of Barbieri and Van Hove give wrong phase shifts for it, see
  :ref:`charged_atoms`.
- **If you want to see what the corrections change, take the same programs untouched,** with ``phaseshifts
  fetch-bvh --uncorrected``. Do not use this for new results.
- **If you want a potential which depends on the energy of the electron, take EEASiSSS of 2021,** with ``phaseshifts
  fetch-eeasisss``. If the R factor (the difference between the calculated and the measured curves)
  stays high for an oxide or a wide range of energies, first let the inner potential of the LEED calculation change with
  the
  energy, then try EEASiSSS. See :doc:`eeasisss_package`.
- **If you work with ViPErLEED, let ViPErLEED make the phase shifts.** If there is no file with
  phase shifts, it makes one with EEASiSSS.
- **If your electrons have only a few eV, look for a method with a self-consistent potential of any shape.** This
  package has none, see :ref:`other ways <choosing_others>`.
- **If a result is important, calculate it with two ways.** Fit the inner potential again for each. If the structure
  changes by more than your error, the phase shifts matter.

Do not mix phase shifts of different ways in one calculation. All facts are from 28th December 2026. If one is wrong or
old,
please `open an issue <https://github.com/Liam-Deacon/phaseshifts/issues>`_.

The ways
========

.. list-table::
   :header-rows: 1
   :widths: 17 23 21 19 20

   * - Way
     - What you get
     - Limits
     - Terms, language, systems
     - Maintained? Checked how?
   * - **The library of this package**

       ``phsh``, the default
     - One potential for all energies, from the densities of free atoms, as with the programs of Barbieri and Van Hove. You
       choose the radii, the exchange parameter and the atom model. Ions have their own electrons.

       Dirac equation. The bulk is below a surface from files of CLEED, JSON and YAML.

       Files for CLEED, ViPErLEED and plots.
     - Highest l 35, and 18 for ViPErLEED.

       The potential is not self-consistent. More limits are in :ref:`new_library_limits`.
     - MIT.

       Rust, but ``pip`` installs it compiled. Linux, macOS, Windows with 64 bit, see :ref:`other_systems`.
     - By us, new in version 2.0.

       :ref:`Compared <new_library_numbers>` with the programs of Barbieri and Van Hove: within 0.0022 rad for five metals
       and MgO with neutral atoms, and within 0.0053 rad for four slabs, with the same settings.
   * - **Barbieri and Van Hove, corrected**

       ``fetch-bvh``
     - One potential for all energies, from the densities of free atoms. You choose the radii and the exchange
       parameter.

       Dirac equation (``phsh_rel``), or Schroedinger equation (``phsh_cav``, ``phsh_wil``).

       Files for CLEED, ViPErLEED and plots.
     - 40 atoms in 10 groups, or 1000 in 99 with ``--with larger-cells``. 250 energies. Highest l 12 for ``phsh_rel``.

       The potential is not self-consistent.
     - Free to use, but not to pass on. So each user gets them from `the authors
       <https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html>`__. They require an acknowledgment and a
       reference in publications, see their page. Our part: MIT.

       Fortran (``gfortran``) and Python. Linux, macOS, Windows.
     - The corrections are ours, not from the authors. We maintain them.

       :ref:`Checked <corrections_of_the_programs>` against exact potentials, own solutions of both equations, and
       values from the literature for atoms.
   * - **The same, untouched**

       ``fetch-bvh --uncorrected``
     - The same, as the authors publish it. The files for CLEED and for plots have the text "(not corrected)". The file
       for
       ViPErLEED has no place for it, so there is only a warning on the screen.
     - The same, and the :ref:`faults <corrections_of_the_programs>`. For example 0.03 rad for Cu on Ni(111)
       from the zero of the potential, up to 0.87 rad for Na on Ni(100) from its sign, and 0.15 rad for Cr from its
       open shells.
     - The same.
     - We found no newer version than ``phshift2007`` on the page of the authors.

       Checked in the same way. This is how we found the faults.
   * - **EEASiSSS of 2021**

       ``fetch-eeasisss``
     - A potential which depends on the energy, without a step at the radii. This package chooses the radii.

       Dirac equation, both spins.

       Files for ViPErLEED, CLEED and plots.
     - 1000 atoms, 999 energies, l from 1 to 20, elements 1 to 92.

       Needs ``fetch-bvh`` too. You must save one file by hand. No conversion of older input files.
     - GPL. From the `supplement <https://iopscience.iop.org/article/10.1088/2399-6528/ac2c31/data>`__ of an article.

       Fortran (``gfortran``) and Python.
     - Two :ref:`corrections <corrections_of_eeasisss>` are ours.

       Checked against exact formulas, own solutions of the Dirac equation, and an example of the author with 177 atoms.
   * - **EEASiSSS of 2006**

       with ViPErLEED
     - A potential which depends on the energy, with parts of the neighbours, and other radii for each energy.

       ViPErLEED makes the types of atoms and all input. A file for ViPErLEED.
     - Highest l `18 <https://www.viperleed.org/stable/content/calc/parameters/lmax.html>`__ in ViPErLEED. No file for
       CLEED.
     - `Used by ViPErLEED with permission
       <https://github.com/viperleed/viperleed-tensorleed/blob/master/LICENSE.md>`__. Others may not pass it on.

       Fortran and Python. Linux, macOS. For Windows its authors recommend WSL, and say that the
       direct use is experimental.
     - Yes, with ViPErLEED (0.15.0 of 23 December 2026). Its authors have changed the version of 2006 since then.

       Here only the :ref:`start of ViPErLEED <eeasisss_calculation>` is tested, with a small program in place of
       EEASiSSS.

The library needs no compiler. All other ways need a Fortran compiler.

.. _choosing_others:

Other ways
----------

- **Tables.** The `page of Van Hove <https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html>`__ has older phase
  shifts from several sources. It warns that a mixture can lead to small errors, and advises to make all phase shifts of
  an accurate work in one calculation.
- **Self-consistent potentials.** Here the electrons of the crystal and the potential are calculated together, so charge
  can
  move between the atoms. `Lindsay and others (2005) <https://doi.org/10.1103/PhysRevLett.94.246102>`__ made phase
  shifts
  for TiO\ :sub:`2`\ (110) in this way. `Borek and others (2015) <https://arxiv.org/abs/1504.08198>`__ calculated the
  diffraction from Fe(001) with and without oxygen directly, with the program SPR-KKR.
- **Electrons with a few eV.** `Flege and others (2011) <https://doi.org/10.1103/PhysRevB.84.115441>`__ calculated how
  oxidised Ni(111) reflects them. They used a self-consistent potential of any shape and waves in the whole crystal in
  place
  of phase shifts. They explain why the usual LEED programs are difficult to use at such energies.
- **Molecules as one scatterer.** `TMOL <https://doi.org/10.1016/j.cpc.2004.05.003>`__ (2004) calculates the scattering
  of a
  whole molecule, with the multiple scattering inside of it. Its authors name LEED90 and CLEED
  as programs which can use the result after some changes. The `source code
  <https://data.mendeley.com/datasets/pv6j72xvvg/1>`__ is free for non-profit use, with a citation.

How we compared
===============

**The programs with exact answers.** The corrections for :ref:`Barbieri and Van Hove <corrections_of_the_programs>` and
for
:ref:`EEASiSSS of 2021 <corrections_of_eeasisss>` are listed with each fault, its size and what is left after the
correction. The tests are in the folder ``tests`` of the `source code <https://github.com/Liam-Deacon/phaseshifts>`__.

**Small faults can be harmless.** We fitted the positions of the first two layers of Cu on Ni(111) to measured curves,
with
and without the fault in the sign of the potential (0.021 rad). They moved by less than 0.001 Å. For Na on Ni(100) the
same
fault gives up to 0.87 rad.

**Both versions of EEASiSSS.** With the overlap of 0.3, which the authors recommend as a first value for the version of
2021, the phases of
four crystals differ by 0.12 to 0.15 rad (root mean square) and by up to 0.48 rad. This is a difference of the models
and
not a fault. See :doc:`eeasisss_package`.

**With measured curves, by others.** `Nascimento and others (2007) <https://doi.org/10.1103/PhysRevB.75.035408>`__
compared
two ways for the oxide Ca\ :sub:`1.5`\ Sr\ :sub:`0.5`\ RuO\ :sub:`4`\ (001). Smaller Pendry R factors are better:

.. list-table::
   :header-rows: 1
   :widths: 70 30

   * - Phase shifts
     - Pendry R factor
   * - Method of Rundgren (2003), real and imaginary inner potential depend on the energy
     - 0.28
   * - The same, only the real part depends on the energy
     - 0.31
   * - The same, constant inner potential
     - 0.35
   * - Package of Barbieri and Van Hove, two sets of radii, both kinds of inner potential
     - 0.36 to 0.43

All of them gave the same structure within the errors. This is one oxide. The article is older than the corrections of
this
package and than EEASiSSS of 2021. So it is a reason to try EEASiSSS for an oxide, but no proof that it is better for
your
surface.

What we did not test
====================

- We did not test which way agrees best with measured I(V) curves. For the library we have one example, see
  :ref:`new_library_example`.
- We did not calculate the examples under "Other ways", and we did not compare our phase shifts with those from a
  self-consistent potential.
- We measured no speed.
- Our automatic tests on Linux, macOS and Windows do not have the program EEASiSSS, because each user must save it by
  hand.
- Real crystals have no exact answer. So the checks show that the programs solve their model right, but not how good the
  model is for your surface.
