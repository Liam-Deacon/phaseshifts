====
TODO
====

These features are planned or done:

 1. Full implementation of python convenience functions and classes to easily
    generate phase shift output files. This really boils down to the following:

    - Provide function to automatically generate phase shifts from a single
      function by providing the slab and bulk cluster input files. Python
      will then handle all the tedius atorb, muffin-tin potential (MTZ) and
      phase shift calculations (including removing pi jumps). *DONE*, see
      ``phsh.py``.

    - Classes and modules to support the above.

    - Additional functionality not originally envisaged can be added to the
      ``plugins/`` directory.

 2. Documentation. Let the docstrings be a guide, but this should also include greater
    detail concerning models and the calculations themselves (i.e. background info
    on radial charge distributions, muffin-tin potentials and phase shifts). The aim
    is to also include a GUI section to help guide the casual scientific reader.

    .. important:: *STARTED* - Liam Deacon (will accept others to take this role).

 3. Test suite to determine whether the functions work as expected. *DONE*. The programs of Barbieri
    and Van Hove are tested on the computer of the user after ``phaseshifts fetch-bvh`` has compiled them.

    .. important:: See https://github.com/Liam-Deacon/phaseshifts/issues/4 for current status.

 4. GUI frontend (Qt ui files are provided in the ``gui/`` directory for anyone
    wishing to undertake this challenge). Other frontends are welcome (I use Qt due
    to familiarity). [NOT YET ASSIGNED - any takers?].

    .. important:: See https://github.com/Liam-Deacon/phaseshifts/issues/6 for current status

 5. REST API to allow some sort of web stack usage, see https://github.com/Liam-Deacon/phaseshifts/issues/2

 6. Version 2.0: own programs, written new from the published theory, for everything which version 1 gets from
    the programs of Barbieri and Van Hove. The calculator for the browser returns with them. They also end
    these limits of the old programs:

      + A fixed largest number of atoms, atom types and energies in one input file
      + Truncation of phase shift labels over 9 characters in length
      + A Fortran compiler on the computer of the user

 7. Miscellanea:

    Ensure mutual compatibility between hartfock and model input files from
    EEASiSSS and Barbieri/Van Hove backends.

    Add ruff pre-commit hook.
