Phase shifts for LEED
=====================

Surface scientists use **low-energy electron diffraction (LEED)** to
find how atoms are arranged at a crystal surface. Comparing measured and
calculated spot intensities over a range of energies helps locate atoms
and measure layer spacings.

This guide is for researchers preparing single-atom scattering data
for their first LEED calculation.

.. figure:: _static/steps.svg
   :alt: Choose a free atom model, combine neighbours in a crystal or slab, then match radial waves and choose spin channels.

   Copper at 100 eV. Follow the links below from left to right.

.. list-table::
   :header-rows: 1

   * - I want to
     - Go to
     - Copper example
   * - Find a density
     - :ref:`1. Atom <atomic-step>`
     - 29 electrons
   * - Set the energy zero
     - :ref:`2. Crystal <crystal-step>`
     - −0.485928 Hartree
   * - Read a phase
     - :ref:`3. Wave <matching>`
     - s = 1.41012 rad
   * - Combine channels
     - :ref:`4. Spin <spin-step>`
     - d = −0.09110 rad

In LEED a beam of electrons strikes a surface. Waves scattered by
different atoms meet at the detector. Where crests meet crests, the
beam gets brighter. Where crests meet troughs, it gets dimmer.

A **phase shift** is the angular displacement of a radial wave compared
with one that met no atom. It depends on energy and angular momentum.
:doc:`Watch a crest move <method>` or :doc:`run the copper example <start>`.

.. raw:: html

   <details><summary>Check yourself. Does a large phase guarantee a bright spot?</summary>
   No. The waves from different atoms can cancel at the detector.
   </details>

This guide is about the library ``phaseshifts-core``. The command ``phsh``,
which reads and writes the files of LEED programs, is in the Python package
``phaseshifts``, and it uses this library. It has its own
`documentation <https://liam-deacon.github.io/phaseshifts/>`_.

**This is the first version of a new library.** It was compared with published
values and with :doc:`one other program for phase shifts
<notebooks/6_compare_with_the_original_programs>`, not with experiments.
Large parts of the library, its tests and its texts were
made with AI tools.
It does not calculate spot intensities
or magnetism. It adds fixed atomic densities, so the crystal is not
self-consistent. Electrons cannot move between sites. For significant
charge transfer you can :doc:`supply your own potential <tables>`.

Hartree-Fock is an alternative to local density for free atoms.
A Watson sphere is a shell of positive charge that helps bind extra
electrons in a negative ion. See :ref:`why Hartree-Fock limits its radius
to 5 Bohr <hf-limits>`.

Start with :doc:`the copper example <notebooks/1_first_phase_shifts>`. If you already have a radial table, go to
:doc:`tables`. To explore a result without installing anything, use
:doc:`the calculator <try>`,
:doc:`the sensitivity tests <notebooks/2_what_changes_the_result>` or
:doc:`the ZnO example <notebooks/3_compounds_and_alloys>`.

**Common mistakes**

.. list-table::
   :header-rows: 1

   * - Symptom
     - Cause
     - Remedy
   * - Unexpected spacing
     - Mixed length units
     - :doc:`Check the radius <cells>`
   * - Unexpected phase jump
     - Different branches
     - :doc:`Check the sampling <checks>`

.. toctree::
   :caption: Start here
   :maxdepth: 1

   start
   choosing
   glossary

.. toctree::
   :caption: How to
   :maxdepth: 1

   cells
   surface
   models
   tables
   use_from_c
   checks

.. toctree::
   :caption: Try it
   :maxdepth: 1

   try
   notebooks/1_first_phase_shifts
   notebooks/2_what_changes_the_result
   notebooks/3_compounds_and_alloys
   notebooks/4_surface_with_adsorbed_atom
   notebooks/5_can_I_trust_it
   notebooks/6_compare_with_the_original_programs

.. toctree::
   :caption: Method and accuracy
   :maxdepth: 1

   method
   accuracy
   details
   sources

.. toctree::
   :caption: Reference
   :maxdepth: 1

   python
   javascript
   c
   rust
   project
