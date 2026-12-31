.. _scripts:

*******
Scripts
*******

.. _phsh:

phsh.py
=======

Command line usage
------------------

The *phsh.py* script is placed into the system ``PATH`` during installation of the
phaseshifts package. It can then be used from the command line, e.g. ``phsh.py --help``
will produce a list of command line options::

  usage: phsh.py [-h] [-b <bulk_file>] [-i <input.json|input.yml>] [-s <slab_file>]
                 [-t <temp_dir>] [-l <lmax>] [--lmax-tolerance <rad>]
                 [-f <format>] [--backend <backend>] [--atom-model <model>]
                 [--exchange <factor>] [--backend-params <parameters>]
                 [--backend-mode {auto,native,viperleed}]
                 [--backend-workdir <dir>]
                 [-r <energy> [<energy> ...]] [-g] [-a] [-p <package>]
                 [-S <subdir>] [-v] [-V]


  phsh.py - quickly generate phase shifts

        Created by Liam Deacon. Copyright 2013-2026 Liam Deacon.
        Licensed under the MIT license (see LICENSE file for details)

        The calculations use the library phaseshifts_core, which is new in
        version 2.0. For the numbers of version 1, use --backend bvh. These are
        the programs of A. Barbieri and M. A. Van Hove. They are not a part of
        this package. To install them, type:
          phaseshifts fetch-bvh

      usage:-

    options:
    -h, --help            show this help message and exit
    -b <bulk_file>, --bulk <bulk_file>
                          path to MTZ bulk or CLEED *.bul input file
    -t <temp_dir>, --tmpdir <temp_dir>
                          folder for the intermediate files. They stay there,
                          and the backend bvh uses densities (at_*.i) in it
                          again.
                          [default: a new folder for each run, which is deleted
                          at the end]
    -l <lmax>, --lmax <lmax>
                          Maximum angular momentum quantum number, or 'auto':
                          the smallest one for which all higher phases are below
                          --lmax-tolerance at the highest energy [default: the
                          one of the --input file, otherwise auto. The other
                          backends do not have 'auto', and take 10]
    --lmax-tolerance <rad>
                          Only for the backend core: the largest phase which
                          '--lmax auto' leaves out [default: 0.001]
    -f <format>, --format <format>
                          Use specific phase shift format i.e., 'cleed', 'curve',
                          'viperleed' or 'none'. Choose 'curve' if you wish to
                          produce XYY... data for easy plotting. <format> is
                          case-insensitive. [default: 'cleed', but 'viperleed' for
                          the backend eeasisss]
    --backend <backend>
                          Phase shift backend to use: 'core', the library
                          phaseshifts_core, 'bvh', the programs of Barbieri and
                          Van Hove, which were the default before version 2.0,
                          or 'eeasisss'. EEASiSSS has two versions, see
                          --backend-mode. 'viperleed' is 'eeasisss' with this
                          mode. They give different numbers. [default: core]
    --atom-model <model>  Only for the backend core: the model for the free
                          atoms, 'relativistic' (local density), 'local' (the
                          same with an exchange without relativity),
                          'exchange_only' or 'hartree_fock' [default:
                          relativistic]
    --exchange <factor>   Only for the backend core: the factor alpha of the
                          exchange potential in the crystal, from 0 to 1.5
                          [default: the one in the input files, otherwise 2/3]
    --backend-params <parameters>
                          Parameters file of the backend. For viperleed this
                          is the ViPErLEED file PARAMETERS, and for EEASiSSS
                          of 2021 its input file inputX, which also has the
                          crystal, the energies and lmax.
    --backend-mode {auto,native,viperleed}
                          Version of EEASiSSS: 'native' is the one of 2021
                          (see 'phaseshifts fetch-eeasisss'), 'viperleed' the
                          one of 2006 through an installed ViPErLEED, and
                          'auto' is ViPErLEED if it is installed and there is
                          a slab file, otherwise 'native'. The two versions
                          give different numbers. [default: auto]
    --backend-workdir <dir>
                          Backend working directory (viperleed uses it for
                          the files of ViPErLEED).
    -r <energy> [<energy> ...], --range <energy> [<energy> ...]
                          Energy range in eV with the format:
                          '<start> <stop> [<step>]', where the <step> value is
                          optional.  Valid for relativistic calculations
                          only. CLEED needs at least two energies, because it
                          interpolates between them. [default: (20, 600, 5)]
    -i <input>, --input <input>
                          Optional cleedpy-style structured input (JSON or
                          YAML). Converts input into bulk/slab ``.i`` files
                          before running the normal workflow. PyYAML is needed
                          for YAML; JSON works without it. If ``jsonschema`` is
                          installed, the input will be validated. The energy
                          range of the file is used if there is no --range. Its
                          end is raised by the real part of the optical
                          potential (8 eV if it is not in the file), because the
                          electrons have this additional energy in the crystal,
                          and by at most one step for the rounding in the files.
                          The sign does not matter, as in CLEED.
    -s <slab_file>, --slab <slab_file>
                          path to MTZ slab or CLEED *.inp input file (required unless --input is used)
    -g, --generate-only
                          Exit after generating phaseshifts; do not launch
                          subprocess using PHASESHIFTS_LEED environment
                          variable. [default: False]
    -a, --atorbs-only     Only for the backend bvh: only generate atomic
                          orbitals of elements found in the input files, then
                          exit. Without the programs of
                          Barbieri and Van Hove it writes their input files
                          and has the exit status 2. [default: False]
    -p <package>, --package <package>
                          Old form of --backend: 'VHT' (van Hove-Tong) is
                          --backend bvh, and 'Rundgren' is --backend eeasisss.
    -S <subdir>, --store <subdir>
                          Folder for the phase shift files, for all formats
                          except 'cleed'. The intermediate files are in the
                          folder of --tmpdir. [default: the current folder]
    -v, --verbose         Set verbosity level [default: None].
    -V, --version         Show program's version number and exit

.. note::
   .. until-release
      To install the optional dependencies for structured input and validation,
      use: ``pip install "phaseshifts[input]>=2.0"``.

   .. now

   To install the optional dependencies for structured input and validation,
   use in a checkout: ``pip install -e ".[input]"`` (:ref:`not out yet <not_out_yet>`).

   .. /until-release

.. note::
   .. until-release
      To use EEASiSSS via ViPErLEED, install ``pip install "phaseshifts[viperleed]>=2.0"``
      and pass ``--backend viperleed`` with a POSCAR slab file and
      ``--backend-params PARAMETERS``. For EEASiSSS of 2021 see
      :doc:`eeasisss_package`.

   .. now

   To use EEASiSSS via ViPErLEED, install in a checkout ``pip install -e ".[viperleed]"``
   (:ref:`not out yet <not_out_yet>`)
   and pass ``--backend viperleed`` with a POSCAR slab file and
   ``--backend-params PARAMETERS``. For EEASiSSS of 2021 see
   :doc:`eeasisss_package`.

   .. /until-release

   Example::

      phsh.py --backend viperleed --backend-params PARAMETERS --slab POSCAR --format viperleed

.. warning::
   Breaking change in version 2.0.0: without ``--backend`` the library calculates and not the programs of Barbieri and Van
   Hove, so the numbers are other ones. See :ref:`from_version_1`.

.. warning::
   Breaking change in version 2.0.0: an option which ``phsh`` does not know is an error, with the exit code 2. The message
   names the nearest option. Only if ``phsh`` starts a LEED program afterwards, unknown options go to that program, and one
   line on the error stream names them. This is so if :envvar:`PHASESHIFTS_LEED` is set and there is no ``-g`` or ``-a``.

.. warning::
   Breaking change in version 1.0.0: the ``-i`` option for specifying the slab file is
   now ``-s``. The new ``-i`` flag is reserved for structured input (JSON/YAML).
   When ``--input`` is provided, any ``--bulk``/``--slab`` arguments are ignored
   (a warning is emitted). A slab file (``.inp``, ``.pmin``, ``.par`` or ``.i``) after ``-i`` still
   works, with a message.

.. note::
   See :doc:`input_files` for a compact reference of input and output files.

.. _cleed_search:

CLEED compatibility
-------------------
It is possible to use this script to generate phase shift files iteratively
during a geometry search for the CLEED package. In this manner phase shifts
will be generated at the beginning of each cycle of the search.

For this to work, the environment variable :envvar:`CSEARCH_LEED` must point to the
:code:`phsh.py` script, which will invoke the LEED program in :envvar:`PHASESHIFTS_LEED`
after execution. The LEED program gets all arguments of :code:`phsh.py` except ``--backend``, so ``-b``, ``-i`` and
``-o`` from the search. If you add other options of :code:`phsh.py` in a script, CLEED gets them too, and stops if it does
not know them. When operating in this mode, the following assumptions are made:

 1. `-b <bulk_file>` option is not needed and the filename is assumed by
    changing the file extension of `<slab_file>` to '.bul'
 2. `-f CLEED` format is implied.
 3. The generated phase shifts are stored in the directory set by the
    :envvar:`CLEED_PHASE` environment variable, however a named copy with the
    iteration number (read from the matching '.log' file) will be placed in the
    same directory as the <slab_file>.

    Each start calculates the atoms again, because it has a new folder. With ``--backend bvh -t <temp_dir>`` the
    densities are calculated once.
 4. `<lmax>` is chosen for the highest energy (``-l auto``), and is 10 with ``--backend bvh``, unless additional
    parameter syntax is given in the CLEED `\*.inp` file. To use phase shift specific lmax values, then add a new line
    with::

        lmax:  <phase_shift> <lmax>

    for each phase shift you wish to have a different lmax to that of the default.

    A phase above `<lmax>` can be larger at a lower energy. `This example
    <https://github.com/Liam-Deacon/phaseshifts/tree/master/core/docs/examples/channel_audit>`__ checks a table at all
    its energies.
 5. The element and oxidation of each atom in a model is guessed by reading the phase
    shift tag from the CLEED input file. For example::

        po:  O_COOH ...

    is a neutral oxygen atom with the name ``O_COOH``, to show that it is in a carboxylic
    group.

    **Do not give a charge** with ``--backend bvh``. ``O_-2_COOH`` and ``O_2-_COOH`` are oxygen with the charge -2,
    and also the lines ``ox: O -2``, ``val: O -2`` and ``phs: O valence -2`` and the field
    ``valence`` in JSON and YAML give one. The library calculates the ions. With
    ``--backend bvh`` the phase shifts of charged atoms are wrong, and there is a
    warning, see :ref:`charged_atoms`. A number without a sign is not used.

    The next lines are only for old input files with charges. The sign is the usual one, so ``O_-2`` has two electrons more than neutral oxygen. In
    the versions before 1.0 it had two electrons less. The cluster file for the program
    (``*.i``) counts added electrons, so it has the opposite sign, and the comment behind
    the numbers says it. If you write such a file yourself, the warning also names the sign.

    The charges of all atoms in the unit cell must have the sum zero, so a charge on one
    type needs opposite charges on other atoms. The program prints a warning if this is
    not the case. Only 0.00005 for each atom is allowed for rounded numbers. The phase
    shifts of a charged slab depend on the empty space between
    the repeated slabs and have no meaning. For a neutral slab with charges they become
    constant only slowly with this space. With ``--backend bvh`` compare the results for
    different lengths with a line :code:`phs: c <length>`.
 6. The muffin-tin radius of each atom is the covalent radius of the element in the
    :code:`ELEMENTS` dictionary within :py:mod:`phaseshifts.elements`. It does not
    depend on the valency. The radius in lines with::

        rm:  <phase_shift> <radius>

    is not used. The program prints a warning with the radius which it uses instead.
    Another muffin-tin radius in Angstroms can be given with::

        phs:  <phase_shift> radius <radius>

    This line is only valid for its own file, so the `\*.bul` and the `\*.inp` file
    can both need it.

**The numbers of version 1 in a search.** :envvar:`CSEARCH_LEED` is the name of one program without options. So write a small
script with these two lines, make it executable, and give its name to :envvar:`CSEARCH_LEED`:

.. code-block:: bash

   #!/bin/sh
   exec phsh.py --backend bvh "$@"

The option ``--backend`` is not given to the LEED program. Do not change the backend between two searches which you compare.

A full list of additional syntax to customise the generation of the phase shifts
when using CLEED input files can be found in
:py:meth:`phaseshifts.leed.Converter.import_CLEED`.

.. note::
  With the CLEED format the phase shift files are written to the folder in
  :envvar:`CLEED_PHASE`, or to the current folder if this variable is not set. The
  folder of :code:`-S <subdir>` is only used for other formats.

Limits of the calculation with ``--backend bvh``
------------------------------------------------

For the library see :ref:`new_library_limits`.

 * There is one phase shift file for each name (tag) of an atom type. It belongs to the
   first atom with this name in the slab. Give different names, such as Ni_1 and Ni_2,
   to atoms with different neighbours. For one layer of Cu on Ni(111) the two Ni layers
   differ by 0.08 rad, so with one name the result depends on the order of the atoms.
 * The cluster file has four decimals for positions and vectors in units of the lattice
   constant. This changes the muffin-tin zero, by 0.003 Ry for Cu on Ni(111) with
   a2 + 40 a1 instead of a2, so two descriptions of the same crystal can differ.
 * The muffin-tin zero is the mean of the potential between the spheres. It is calculated
   with about 64 nh\ :sup:`3` random points in the cell (nh is 10 if there is no other
   value), which are the same in each run. The file `*_info.txt` has an estimate of the
   error, which is about 0.001 Ry or less for the examples.
 * :code:`phsh_rel` solves the Dirac equation inside the sphere, but uses the wave number
   :math:`k = \sqrt{E}` without a relativistic correction outside. For Re this changes the
   phases by up to 0.005 rad at 600 eV.
 * The phase files have the mean of the phases of both spins. It has no meaning near a
   narrow resonance, where the two phases differ by up to :math:`\pi/2` and the mean can
   jump. There is a warning with the energies if they differ by more than :math:`\pi/4`.
   In simple cubic cells (edge 2.90 and radius 1.30 Angstroms) only Ds, Rg and Cn of 92
   elements had this above 20 eV, up to 37.5 eV. Other distances were not tested.
 * :code:`phsh_rel` needs the potential of an atom with its nucleus. It takes the sign of
   the potential from the first value, so it cannot calculate a potential which is
   repulsive at the centre.
