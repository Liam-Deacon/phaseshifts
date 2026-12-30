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
    There is also one file ``*.phs`` for each type.
  - ``none`` writes ``*.phs`` with only the numbers, without the first line which CLEED needs.

Check the block order for ViPErLEED
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

Before sharing a file, check which block belongs to each site. The ViPErLEED
`PHASESHIFTS guide <https://www.viperleed.org/0.14.1/content/calc/files/input/phaseshifts.html#format>`_
describes a block for each site and each element that can occupy it. It gives no general sorting rule.
Use the order shown by
`Phaseshifts-plots.pdf <https://www.viperleed.org/0.14.1/content/calc/files/supp/phaseshiftplots.html>`_
for your structure. List each occupant of a mixed site separately.

.. code-block:: text

    phaseshifts check-order PHASESHIFTS --expect top:Cu top:Ni bulk:Cu \
        --source top:Ni=Ni_top.phs bulk:Cu=Cu_bulk.phs top:Cu=Cu_top.phs

Give the expected order first and the source files in any order. Use the individual
ViPErLEED or CLEED files, the original ``Conphas`` tables, or recorded ``rad`` tables.
If a source folder contains ``phases.json``, the command checks the record and file
digests first. It trusts your labels and never changes a file.

Each numbered line refers to the expected order. A match requires every energy and
phase in the same sequence, including the same highest l. The writer prints four decimals.
The check rounds the same way, at most 0.00005 Hartree or 0.00005 rad per value.
Two blocks in each other's place are ``exchanged``. Any other wrong place reads ``found in block n``.
A missing source or unmatched table is marked ``missing``. Repeated keys or blocks are
marked ``twice``. Without labels, or when two sources round to the same numbers, the
order cannot be decided. The exit code is 0 only for a complete match, 1 for a
discrepancy or uncertainty, and 2 for bad input.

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
