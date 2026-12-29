.. _input_output_reference:

**************************
Input and Output Reference
**************************

Overview
--------

This page summarizes the input and output files used by the CLI, the library,
the Barbieri/Van Hove backend, and the EEASiSSS backend. It is a quick
reference; the detailed formats live in the backend guides and examples.

Inputs
------

Command-line inputs (phsh.py)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

- ``--bulk`` and ``--slab`` accept either:

  - CLEED input files (``*.bul``, ``*.inp``)
  - MTZ cluster input files (``*_bulk.i``, ``*_slab.i``, or ``cluster.i``)

- ``--input`` accepts a cleedpy-style JSON/YAML document. The schema lives in
  :py:data:`phaseshifts.leed._CLEEDPY_SCHEMA` and is validated when
  ``jsonschema`` is installed.

  Required top-level keys: ``unit_cell``, ``bulk_layers``, ``overlayers``.
- ``--backend`` selects the calculation backend: ``core`` (the default), ``bvh``, ``eeasisss`` or ``viperleed``.
  ``core`` and ``bvh`` take the same files, see :doc:`new_library`.
  Use ``--backend-params`` for backend-specific input files:

  - ``viperleed``: the ``PARAMETERS`` file of ViPErLEED, and its ``POSCAR`` file for ``--slab``.
  - ``eeasisss`` with ``--backend-mode native``: the file ``inputX`` of EEASiSSS of 2021, which also has the
    crystal. :py:func:`phaseshifts.eeasisss.write_input` writes one. Without this option it is the same as
    ``viperleed`` if ViPErLEED is installed and there is a ``--slab`` file.

Input file inventory (Barbieri/Van Hove)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

These are the files between the steps with ``--backend bvh``. The library has none of them.

.. list-table:: Simplified file flow
   :header-rows: 1

   * - Stage
     - Inputs
     - Outputs
     - Notes
   * - Atorb (PhSh0)
     - ``atorb`` per element
     - ``at_*.i`` / ``atelem*.i``
     - Atomic orbital charge densities
   * - Muffin-tin (PhSh1 / cavpot)
     - ``cluster.i``, ``atomic.i``
     - ``mufftin.d``, ``*.bmtz``
     - ``atomic.i`` is concatenated ``at_*.i``
   * - Phase shifts (PhSh2*)
     - ``mufftin.d``
     - ``phasout``, ``dataph.d``, ``inpdat``
     - Algorithm depends on ``nform``
   * - Postprocess (PhSh3 / conphas)
     - ``phasout`` or ``*.ph``
     - ``*.phs`` / ``*.cur``
     - Removes pi-jumps and formats output

Example inputs live under ``phaseshifts/examples/input_files/`` and
``phaseshifts/examples/CLEED/``.

Outputs
-------

Primary outputs
~~~~~~~~~~~~~~~

- ``phsh.py`` writes one phase shift file for each name of an atom in the input. The extension and
  format are controlled by ``--format``:

  - ``cleed`` writes ``*.phs`` and copies to ``$CLEED_PHASE`` when set.
  - ``curve`` writes ``*.cur`` for plotting.
  - ``viperleed`` writes the file ``PHASESHIFTS`` for ViPErLEED with all atom types. The order is on the screen.
    ViPErLEED expects the order of the elements in ``POSCAR``. There is also one file ``*.phs`` for each type.
  - ``none`` writes ``*.phs`` with only the numbers, without the first line which CLEED needs.

Intermediate outputs
~~~~~~~~~~~~~~~~~~~~

With the library only the files ``*.ph`` are in the folder of ``--tmpdir``. Their title has the version of the library and
the settings. If you convert them later with ``phaseshifts.conphas.Conphas``, this text is in the header of the new file.
The others are from ``--backend bvh``.

- Each run has a new temporary folder, which is deleted at the end. After an error it stays, and its name is on the
  screen. Use ``--tmpdir`` to keep the files in a folder with a name. Only one run at a time can use this folder.
- Intermediate files commonly include:

  - ``*_bulk.i``, ``*_slab.i`` (generated MTZ inputs)
  - ``*_mufftin.d`` (muffin-tin potential)
  - ``*_phasout.i``, ``*_dataph.d``, ``*_inpdat.txt``
  - ``*.ph`` for each name of an atom, before the format is made

See Also
--------

- :doc:`scripts` for CLI usage
- :doc:`bvh_package` for the Barbieri/Van Hove input format
- :doc:`eeasisss_package` for both versions of EEASiSSS
- :doc:`porting_phshift2007_notes` for step-by-step file lists
