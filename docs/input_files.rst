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

For one block, choose a label such as ``top:Cu`` for copper on the top site.
Give the file to check and the known source of that block.

.. code-block:: text

    phaseshifts check-order PHASESHIFTS --expect top:Cu --source top:Cu=Cu_top.phs

`ViPErLEED <https://www.viperleed.org/0.14.1/content/calc/files/input/phaseshifts.html>`_
accepts one block per element or one per site and element. After ``--expect``, list your labels
in the order your calculation expects, as shown in
`Phaseshifts-plots.pdf <https://www.viperleed.org/0.14.1/content/calc/files/supp/phaseshiftplots.html>`_.
Every block needs its own known source. Give the sources in any order.
If you convert with ``phsh.py --format viperleed``, there is one file ``*.phs`` for each site beside ``PHASESHIFTS``.
It can stop at a lower l than ``PHASESHIFTS``. Then give the table from which it was made (``*.ph``, in the
folder of ``--tmpdir``).

.. code-block:: text

    phaseshifts check-order PHASESHIFTS --expect top:Cu top:Ni bulk:Cu \
        --source top:Ni=Ni_top.phs bulk:Cu=Cu_bulk.phs top:Cu=Cu_top.phs

Use individual ViPErLEED or CLEED files, ``Conphas`` inputs or recorded ``rad`` tables.
The command verifies the file digests in any ``phases.json`` beside a source. It never changes a file.
It compares all phases through the highest l in the file.
If a source has more, it says so, and these phases stay unchecked.
The writer copies the energies of the first source and allows the others to differ by up to 0.002 eV.
So one source must have exactly the energies of the file.
The check also allows for rounding. The writer rounds each value to four decimals (up to 0.00005
Hartree or rad), so two different sources can print the same numbers. Their order is then undecided.

The command trusts your labels and numbers the blocks in ``--expect`` order.
Two blocks in each other's place are ``exchanged``. Any other wrong place reads ``found in block n``.
The exit code is 0 if each block agrees with its source in everything that the file contains, 1 for a discrepancy or
uncertainty and 2 for bad input.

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
