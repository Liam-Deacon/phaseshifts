.. _corrected_faults:

*************************************
All corrected faults, with their size
*************************************

This is the complete list for version 1.0.0. :ref:`faults_1_0_1` has those which came to light after it. For a short answer read :ref:`different_results`. For the corrections which
``phaseshifts fetch-bvh`` makes in the programs, with their sizes today, read :ref:`corrections_of_the_programs`.

All of this is about the programs of Barbieri and Van Hove, which are ``phsh --backend bvh`` since version 2.0, and about the
Python code around them.

.. list-table:: Where to look
   :header-rows: 1
   :widths: 60 40

   * - Your calculation
     - Section
   * - The default, relativistic phases (``phsh``, ``phsh_rel``)
     - :ref:`faults_relativistic`, :ref:`faults_original`
   * - With files of CLEED (``.bul``, ``.inp``)
     - also :ref:`faults_cleed`
   * - With cluster files (``.i``)
     - also :ref:`faults_cluster`
   * - With charged atoms, for example ``O_-2``
     - also :ref:`faults_ions`
   * - ``phsh_cav``, ``phsh_wil``, or own input for ``hartfock``
     - also :ref:`faults_other_methods`
   * - Version 1.0.0, or a density from it
     - :ref:`faults_1_0_1`
   * - ``Conphas``, or files for ViPErLEED
     - :ref:`faults_conphas`
   * - Several runs at the same time, or a script around ``phsh``
     - :ref:`faults_files`
   * - A version from GitHub after 0.1.9
     - also :ref:`faults_development`

**Known and not corrected.** This page has only faults which are repaired. The short list of the others is
:ref:`not_corrected`. The most important one is that :ref:`charged atoms give wrong phase shifts <charged_atoms>`.

How to read the list
====================

- The sizes are from single examples. Other structures can have larger errors.
- "Original" means the programs ``phsh0``, ``phsh1`` and ``phsh2`` of Barbieri and Van Hove.
- If nothing else is said, a fault was found in 0.1.5-dev, 0.1.7, 0.1.8 and 0.1.9. The table in :doc:`changelog` says
  for the most important faults which older version has them. The two largest ones are in 0.1.2-dev and newer.
- The "development version" was at GitHub after 0.1.9 until 27th December 2026. It was never a release.
- Most sizes were measured with a repaired copy of the programs, which was never released. Version 1.0 corrects the
  official programs on your computer instead. The examples ``r7hcp.inp``, ``atomic_C2Rh.i`` and ``atomic_Ni1x7.i``, which
  are named here, are not in version 1.0.

.. _faults_relativistic:

Relativistic phase shifts
=========================

These faults came from the conversion of the programs to a library and from the Python code. The limit of 250 energies
is also in the original.

.. list-table::
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - All phases except l = 1 were calculated with the Bessel functions of l = 1 (``sbfit``)
     - up to pi / 2
     - ``phsh_rel``, the default
   * - The muffin-tin potential had too few neighbours for the second and all later atom types (``nbr``)
     - depends on the crystal
     - all models with two or more types, also with ``phsh_cav`` and ``phsh_wil``
   * - The last three points of the atomic orbitals were not defined (``augment``)
     - depends on the memory of the computer. Some calculations did not end
     - all methods
   * - Elements without a solution in the atomic calculation gave NaN or a wrong density. In 1.0.0 this was an error, for
       Hf and Rf after about 20 seconds. All of them have a solution since 1.0.1
     - no usable result
     - with the default input Sc, Y, La, Ce, Pr, Nd, Pm, Sm, Gd, Lu, Hf, Ac, Pa, U, Np, Pu, Am, Cm, Lr and Rf
   * - The energy range was used for the first atom type only, also without ``--range``
     - the other types had 20 to 300 eV
     - models with two or more types
   * - A range with more than 250 energies ended after 250, but the header had the full number. Now this is an error
     - ``--range 20 600 1`` ended at 269 eV
     - ranges with many energies
   * - A range with energies up to zero gave pi / 2 for all phases. This is an error now, also an end below the start and
       a step below 0.003 eV, because the files have the energies in Hartree with four decimals
     - pi / 2
     - impossible ranges

.. _faults_original:

Faults which are also in the original programs
==============================================

The results differ from those of the originals on purpose. The next table has the largest change by all faults of this
section together, for 20 to 600 eV and l = 0 to 10.

.. list-table:: Largest change by the corrections of the originals
   :header-rows: 1
   :widths: 50 25 25

   * - Example
     - Phases
     - Muffin-tin zero of the bulk
   * - ``examples/CLEED/nicu/Ni111_Cu.inp``, only Ni
     - 0.031 rad
     - 0.046 Ry
   * - Cu on Ni(111) in ``tests/test_phsh_end_to_end.py``
     - 0.034 rad
     - 0.046 Ry
   * - ``examples/CLEED/rubenz/r7hcp.inp``
     - 0.010 rad
     - 0.009 Ry
   * - Re(0001) in ``tests/Re0001``
     - 0.067 rad
     - 0.091 Ry

.. list-table:: Atoms
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - The charge of the atoms was too small by up to 0.0017 electrons (elements up to Es, default radial mesh), so the sum
       over all atoms did not converge. There is a warning if a coarse mesh loses more than 0.01 electrons
     - 0.005 to 0.014 rad in the examples
     - all models
   * - A density of an ion or of another element was used without a message. It is an error now if the number of electrons
       or the nuclear charge is not the one of the cluster file. The density after the command ``p`` of ``hartfock`` has
       only the valence electrons, so it is refused too. Calculate the neutral atom without this command
     - not measured
     - own densities
   * - A density in the form of Clementi ended at the first radius where it is almost zero, also at a node or near the
       nucleus. With ``IPRINT`` = 1 the other formats were cut in the same way
     - up to 0.09 rad for a hydrogen atom with a tight first term. With a node the muffin-tin zero was 0
     - own densities in this form
   * - ``hartfock`` stopped too early with a mixing ratio near 1, because it used only a part of the change of the levels
     - He with the ratio 0.99: the largest density was 1.724 and not 1.733
     - not the default of 0.5
   * - ``hartfock`` did not end if an atom does not converge. It is an error now. In 1.0.0 it came after 1000 / ratio more
       steps (at most one million), since 1.0.1 after 500 rounds
     - no result
     - some atoms
   * - ``hartfock`` wrote ``*****`` for the number of protons, so the next program could not read the density
     - no result
     - elements from Fm on
   * - Some input gave wrong results without a message and is an error now: ``nh`` = 0 with more than one type, frozen core
       levels which are not known, and a mixing ratio which is not between 0 and 1
     - not measured
     - own input files

.. list-table:: Crystals
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - The muffin-tin zero depended on the cell and on the sites which describe the crystal, because ``mtz`` did not use all
       atoms. Now it is the sum over all atoms
     - Ni(111): -1.50 Ry with the heights 0, -2 and -4 Angstroms, -1.89 Ry with -2, -4 and -6, now -1.46. W(110) with
       a = 3.165 and the radius 1.30 Angstroms: -1.65 to about -3 Ry if all atoms are moved by up to half a cell, now
       -1.63
     - all models
   * - The muffin-tin zero was a mean over a regular grid. Now the cell has its shortest vectors and is cut into about
       64 nh\ :sup:`3` boxes (default ``nh`` = 10) with one random point in each. The points are the same on every
       computer. ``*_info.txt`` has an estimate of the error, and ``phs: nh 20`` in the bulk file uses eight times more
       points
     - 0.10 Ry for ten cubic cells of Ni (3.5238 Angstroms) in a row. Then at most 0.0006 Ry, in tests with Ni and W, with
       sheared cells and up to 97 cells in a row
     - all models
   * - The mean of a neighbour over a sphere around the atom had wrong weights at the ends of the integral (``sumax``)
     - Cu on Ni(111): 1.7 Ry at 0.01 Bohr, up to 0.08 from 0.12 Bohr, up to 0.01 near the edge of the sphere. Re: 0.46,
       0.034 and 0.006 Ry. In the phases 0.003 to 0.006 rad
     - all models
   * - ``phsh1`` used single precision. In 1.0.0 the option ``--with precision`` changes this, see
       :ref:`faults_against_repaired_copy`
     - up to 0.003 Ry and 0.002 rad in the examples
     - all models
   * - The potential of an atom had only the nearest 30 shells of neighbours, counted for each type, so the phases depended
       on the number of types
     - up to 0.036 rad at 20 eV for Al with 32 types, 0.0001 rad in the four examples
     - large cells with many types
   * - Neighbours were missing if the third vector is oblique
     - 10 of 87 for the primitive cell of Cu(711)
     - oblique cells
   * - Neighbours were missing if the vectors in the surface plane are very oblique
     - 0.07 rad for Cu(111) with a2 + 8 a1 in place of a2
     - oblique cells
   * - Neighbours were missing if a site is many cells away from the others
     - 0.085 rad for Cu on Ni(111) with Cu 30 cells away
     - such sites
   * - The potential of charged atoms was wrong for all types except the first, often zero, because an array had another
       size in the subroutine
     - up to 0.59 rad for O in rock salt NiO (a = 4.18, radii 1.22 and 0.85 Angstroms, charges 1 and -1, zero of -1 Ry)
     - models with valences
   * - The same potential was wrong for more than five types, and for oblique vectors
     - 0.04 rad for Ni in NiO with a2 + 2 a1 in place of a2
     - models with valences

.. list-table:: Scattering
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - ``phsh_rel`` made all values of the potential negative. Near the edge of a sphere it can be above the muffin-tin
       zero
     - 0.021 rad for Cu on Ni(111), up to 0.87 rad for Na on Ni(100)
     - atoms with a large sphere, above all alkali metals
   * - ``phsh_rel`` could use the wrong branch for the first energy of a range
     - l = 1 of Re with a range from 90 eV: 0.58 rad and not -1.51 rad
     - not the four examples
   * - ``phsh_rel`` could make the mean of the two spins with the wrong branch
     - up to 1.05 rad for Pb and Bi (l = 1), up to 1.26 rad for Re and W (l = 2)
     - some energies between 2.5 and 6 eV
   * - ``phsh_rel`` ended the sphere at a point of its mesh, 3.0 % below to 4.5 % above the muffin-tin radius, in all
       versions. It ends at the radius now. The table of the program ends before the radius for about a quarter of the
       atoms. It has one more point then. A radius behind the end of the table in a file is an error. If the file is from
       an older version, calculate the potential again
     - 0.001 to 0.05 rad for most atoms, 0.08 rad for Re in a slab with its own zero, up to 0.15 rad for Au, W and Pb with
       spheres of 1.4 to 1.7 Bohr
     - all elements
   * - ``phsh_cav`` gave pi / 2 for all phases and energies if the four decimals of the radius are those of a point of the
       mesh, for example 2.1170 Bohr
     - pi / 2
     - about one of 1000 radii, but none with two decimals in Angstroms, so not the default radii

.. _faults_ions:

Charges in the input
====================

**Charged atoms still give wrong phase shifts**, because the original program puts the charge on the nucleus. Do not use
charges, see :ref:`charged_atoms`. These faults were in the way from your input to the program:

.. list-table::
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - Ions had the wrong sign. The program adds electrons for a positive valence, but the tags (``Ni_+2``, ``O_-2``), the
       lines ``ox:``, ``val:`` and ``phs:``, ``Atom.valence`` and the structured input have the usual sign. So ``O_-2``
       had two electrons less than neutral oxygen, not two more. The sign is changed now when a file ``cluster*.i`` is
       written or read. These files keep the sign of the program. If such a file is not from this package, the warning about
       its charges also names the sign
     - up to 1.57 rad for NiO
     - all models with charges
   * - The valence in a name such as ``O_2-`` had the wrong sign (+2)
     - not measured
     - such names
   * - Some charges had no effect, without a message: a line ``ox: dir/Ni 2`` for the atoms ``pb: dir/Ni``, lines in a slab
       file which has another base name than the bulk file (they were only used for the slab), and the field ``valence`` of
       an atom in JSON or YAML. They are used now, for all atoms with this name in both files
     - not measured
     - such input
   * - A line ``phs: Ni valence 2`` was an error in a file without an atom Ni. It is used now
     - no result
     - such input
   * - Two different charges for one name, or a charge for a name without an atom, are errors now
     - not measured
     - such input
   * - There was no message if the sum of the valences in a cell is not zero. There is a warning now, from 0.00005 for each
       atom on. The phases of a charged slab depend on the empty space between the slabs
     - more than 1.5 rad between the repeat lengths 15 and 25 Angstroms, for Cu with the valence 2 on Ni(111)
     - charged cells

.. _faults_cleed:

Models from CLEED files
=======================

.. list-table::
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - With Python 3 the vectors were not read at all
     - the potential was NaN
     - all ``.bul`` and ``.inp`` files
   * - Only one atom of each type was used
     - bulk Ni(111): a muffin-tin zero of -0.52 Ry and not -1.46 Ry
     - also all models which are written with ``MTZ_model.gen_input``
   * - The superstructure matrix was ignored. The cell comes from the bulk file now (``m1``, ``m2`` or ``b1``, ``b2``), as in
       CLEED. A matrix in the overlayer file which describes another lattice is an error, and so are numbers in ``m1`` and
       ``m2`` which are not integers (within 0.0001)
     - ``r7hcp.inp`` was a (1x1) cell with one Ru and one C atom
     - superstructures
   * - Names in capital letters or without a colon (``M1:``, ``m1 2 0``) were ignored. CLEED reads capital
       letters. Without a colon it stops with an error since CLEED pull request 113
     - another structure
     - such files
   * - The distance of the repeated slabs depended on the height of the slab and on the lattice constant. Now the empty
       space is 10 Angstroms, and ``phs: c <length>`` in the overlayer file gives the repeat length instead
     - 5.26 Angstroms for ``r7hcp.inp``, 11.4 for ``Ni111_Cu.inp``
     - all slabs
   * - The height was wrong for a slab with all atoms below z = 0
     - not measured
     - such slabs
   * - ``a3:`` and ``pb:`` lines in an overlayer file and ``po:`` lines in a bulk file were used, but CLEED ignores them
     - another structure
     - such files
   * - A bulk file without ``a3:`` was calculated as a slab. This is an error now
     - another structure
     - such files
   * - The documented lines ``phs:`` and ``ox:`` had no effect or stopped with an error. Only ``nh`` and ``exchange`` worked
     - not measured
     - such lines
   * - A line ``alpha:``, ``exchange:`` or ``exc:`` with the value 0, with a comment or without a number was ignored. The
       value must be finite and not negative now
     - 0.72 was used. With nan all phases were pi / 2 or -pi / 2
     - such lines
   * - The highest l of a phase shift came from the bulk or from the slab, different from run to run. Now ``lmax:`` and
       ``ox:`` lines in the overlayer file are for the atoms of the slab, and so for the phase files. The atoms of the bulk
       have the values of the bulk file
     - another number of phases
     - two files with another value for one name
   * - Lines with impossible values are errors now: a1 or a2 with a part along z, lmax not between 1 and 18 (the default
       method calculates up to 12), valences, coordinates and ``phs:`` values which are not finite, and a radius which is
       not above zero
     - not measured
     - such lines
   * - A line ``pb: dir/Ni.phs`` had the unknown element Niphs. The ending is not a part of the element now
     - no result
     - such lines
   * - The radius in ``rm:`` lines was never used and is still not used. There is a warning now. The calculation uses the
       covalent radius, and ``phs: <phase_shift> radius <radius>`` gives another one
     - another radius than you think
     - files with ``rm:``

.. _faults_cluster:

Models from cluster files
=========================

.. list-table::
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - The order of the atom types came from a Python set, so an atom could get the density of another element, different
       from run to run
     - Cu with the density of Ni
     - models with two or more types
   * - Two types with the same tag got one phase file, and in cluster files also one density for both
     - one of them is wrong
     - such models
   * - A cluster file which was read with ``MTZ_model.load_from_file`` and written again with ``gen_input`` had another
       crystal, in all versions. The model has all lengths in Angstroms now. If your script reads the vectors, positions
       or radii of such a model, it gets Angstroms and not units of a or Bohr radii. The command ``phsh`` does not write a
       file which it read, so its results had no such fault
     - NiO with a = 3 Angstroms: vectors and positions divided by 3, radii by 0.529
     - own scripts
   * - An existing file ``at_X.i`` in the temporary folder was used without a check. It is an error now if it is not a
       density of this element. The configuration of the atom is not checked
     - another atom
     - all runs with the same folder
   * - Sites below -10 times the lattice constant did not fit into the cluster file. They are moved into the cell
     - an error
     - such sites
   * - The four decimals of the cluster file change the crystal for very oblique vectors. ``MTZ_model.gen_input`` uses a
       smaller unit of length then. If this is not sufficient, for example for a2 + 450 a1, it is an error
     - 0.016 Ry for the shortest vectors of Cu(59 1 1)
     - very oblique cells
   * - Files with an element name such as GOLDxxx stopped with a ``KeyError``. The number of protons is used now
     - no result
     - ten of the examples
   * - A muffin-tin radius which is not on the radial mesh, for example 0, stopped the process. It is an error now
     - no result
     - such radii
   * - Two atoms closer than 1 Angstrom (0.5 with hydrogen), with all periodic images, are an error now
     - no meaning
     - wrong positions
   * - There is a warning now if muffin-tin spheres overlap by more than 0.02 Angstroms
     - not measured
     - large radii

.. list-table:: Faults in the examples
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - The cell was larger than the (r3xr3) cell of Au(111) by a third
     - a muffin-tin zero of -0.098 Ry and not -0.116 Ry in one example
     - the five examples ``cluster_Au_r3xr3_*``
   * - The second gold layer had two atoms on wrong sites, 1.67 Angstroms from their neighbours
     - up to 1.5 rad for this layer
     - these five, ``clusterAu111_Cl.i`` and ``cluster_Au_slab.i``
   * - The cell was 0.6 % too low, so its layers did not have equal distances
     - 0.6 % of the height
     - ``cluster_Re_bulk.i``
   * - The files could not be read. A tag, the columns, three lines of text and eight line breaks were corrected, but no
       number
     - no result
     - ``cluster_pseudoNi.i``, ``cluster_Ni_1x7_on_W.i``, ``atomic_C2Rh.i``, ``atomic_Ni1x7.i``

.. _faults_other_methods:

Other methods and own input for the atoms
=========================================

.. list-table::
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - ``phsh_cav`` (``nform`` = 0) wrote no phases to the phase file, and almost all phases in the file for the plots were
       wrong
     - up to 1.57 rad for a slab of Re, modulo pi
     - ``phsh_cav``
   * - ``phsh_wil`` (``nform`` = 1) calculated one energy only, or stopped with an error. Some phases were not continuous.
       If the input ended too early it wrote phases for the potential before
     - wrong by pi, or no result
     - ``phsh_wil``
   * - ``phsh_wil`` used the number of types, the potential, the energies or the phases of the calculation before if they
       were missing in its input. This is an error now. The phases of a ninth type replaced those of the first
     - another calculation
     - ``phsh_wil``
   * - ``phsh_cav`` and ``phsh_wil`` calculated only the first calculation in a file, without a message. This is an error
       now
     - missing results
     - own input
   * - ``phsh_cav`` and ``phsh_wil`` left the phase file of an earlier run in place if they had no result, and closed the
       output of the library, so the next calculation wrote a file ``fort.6`` into the current folder
     - an old result
     - both methods
   * - The file of ``phsh_rel`` for the plots had phases of the calculation before if the highest l is below 7
     - another calculation
     - the file for the plots
   * - ``hartfock`` used the option ``u`` without a line for it, if there was a 1 or a 2 in the memory by chance. It gives
       one potential to adjacent levels with the same n and l (and the same spin with the value 1)
     - W: 0.06 % of the density, 0.0007 Ry
     - a second calculation in one process
   * - ``hartfock`` used the core polarisation (command ``c``) and the pseudopotential of the atom before. The Python
       functions do not write these commands. The files of the command ``g`` stayed open, so the next calculation wrote
       into them
     - up to 4 % of the density for an Al pseudopotential after a calculation with ``c``
     - a second calculation in one process
   * - ``hartfock`` used the mesh or a level of the atom before, or did not end, if a command came before the line ``i`` or
       needs a level which does not exist. This is an error now
     - another calculation
     - own input
   * - ``hartfock`` with local exchange (abs(alfa) >= 0.001), open levels with spin, or empty levels had a wrong potential
     - Al with local exchange: a total energy of -328.217 and not -241.308 Hartree
     - not the default input
   * - The pseudopotential of ``hartfock`` (command ``p``) was only made for the levels up to the first s level
     - missing levels
     - own input
   * - The default input could not be written for elements after Rn
     - no result
     - elements after Rn
   * - ``cavpot`` with given potentials in place of densities (format ``POTE``) ignored the output format of the cluster file
       and wrote values from the memory as energy shift and muffin-tin zero
     - no meaning
     - own potentials
   * - The files have the mean of both spins, which is not defined near a difference of pi / 2 and can jump there. There is a
       warning now if the spins differ by more than pi / 4, as at a narrow resonance
     - in simple cubic cells (edge 2.90, radius 1.30 Angstroms) only Ds, Rg and Cn of 92 elements above 20 eV, up to
       37.5 eV
     - narrow resonances

.. _faults_conphas:

The module ``conphas``
======================

It joins the phase shifts and writes the files. It is written new in version 1.0.

.. list-table::
   :header-rows: 1
   :widths: 60 40

   * - Fault, and what happens now
     - Affects
   * - The file for ViPErLEED had blanks between its columns. This format has columns with a fixed width and no blanks, so
       the numbers were read at the wrong places, for example 50.58 for 0.5829. Calculate such files again
     - ``--format viperleed`` of the development version since 7th December 2025. No release had this format
   * - The format of ViPErLEED needs an lmax of 1 or more, two or more energies, and at most 999 input files. Everything
       else is an error for this format now
     - the format ``viperleed``
   * - A jump by 2 pi was changed only by pi, so a jump by pi was left
     - all formats
   * - With ``cleed`` and more than one input file, the phases of all sites were in one file, and the number of energies in
       the header was the sum over all files. CLEED reads one site from each file, so this is an error now. Use one ``Conphas`` for each input file. The command ``phsh`` does this, so its files do not have this
       fault
     - own scripts
   * - Only the first 250 energies were used, without a message
     - long tables
   * - A missing input file was left out without a message. This is an error now
     - own scripts
   * - Input files with different energies are an error now, and also a table which is not complete, has too many numbers, or
       has NaN or stars in place of a number. The output file of an earlier run stays as it is then
     - own scripts
   * - ``Conphas.read_datafile`` had a fixed name of a file. It reads the file which is given now
     - own scripts
   * - A format which is not known gives a warning with the possible names. The file has no header, as before
     - a wrong name
   * - ``Conphas(lmax=...)`` can be more than 18, as with ``set_lmax``. The table limits it
     - own scripts
   * - ``Conphas.split_phasout`` and ``Conphas.calculate`` do not replace an input file, this is an error now.
       ``split_phasout`` checks all names before it writes the first table, so a wrong name changes no file
     - own scripts
   * - If a correction of the programs is switched off, the title of each table says so, for example "(not corrected: sign)".
       The first line of the files for CLEED and a comment in the files for plots say it too. The files for ViPErLEED and
       those without a header have no place for it, so there is a warning
     - ``--without`` and ``--uncorrected``
   * - The first line of a file for CLEED has at most 200 characters, with at most 20 for the name of the user. CLEED reads
       up to 255 characters of this line. Before, a long name could make it longer
     - long names

.. _faults_files:

Files, commands and Python functions
====================================

.. list-table::
   :header-rows: 1
   :widths: 60 40

   * - Fault, and what happens now
     - Affects
   * - Two runs of ``phsh`` at the same time could give each other's phase shifts without an error, because their
       intermediate files had the same names in the temporary folder of the system. Of 12 runs with two structures 3 were
       right, 7 had an error, and 2 gave the phases of the other structure. Each run has its own folder now. It is deleted
       at the end, and stays after an error. If you used a script with parallel runs, calculate these phase shifts again
     - runs at the same time
   * - With ``-t DIR`` the files stay in this folder. It is locked with a file ``.phsh-lock``, which is deleted at the end.
       A second run in it at the same time is an error, and also a lock file which cannot be made or has content
     - ``phsh -t DIR``
   * - ``phsh -t DIR`` did not use a folder which was not there. It makes the folder now
     - ``phsh -t DIR``
   * - If a calculation ended with an error, some result files of an earlier run were empty. They stay as they are now. All
       names are checked before the calculation. A result which is a folder or a read-only file is an error, and then no
       other result is new either
     - all runs with an error
   * - An input file could be replaced by a result with the same name: ``hartfock`` with an input file ``fort.10`` and the
       command ``v``, ``Atorb`` with an output of the same name, and ``MTZ_model.gen_atomic`` and ``calculate_MTZ``. All
       names are checked first now, and this is an error
     - own scripts
   * - A bulk, slab or structured input file could be replaced by an output file, for example ``at_Ni.i``,
       ``cluster_bulk.i`` or ``cluster_phasout.i``. This is an error now, before anything is written, also with
       ``--atorbs-only``. The program also compares the input files at the end. If one is different, its original content is
       saved in a new file beside it (``*.original``) and there is an error. Nothing is written into the changed file,
       because you can have edited it
     - files with such names
   * - Two results with one file, for example ``Ni.phs`` as a link to ``Cu.phs``, had the numbers of one atom. This is an
       error before the calculation now. If one of several results cannot be written, all old ones are still there
     - links
   * - ``MTZ_model.calculate_MTZ`` writes the copy of an old result (``<name>.bak``) only after the calculation, so the old
       result stays after an error. Without ``atomic_file`` it ended with an ``UnboundLocalError``. It makes the densities
       now, and checks their names (``<name>_atomic.i``) too
     - own scripts
   * - The file ``atorb_<element>.txt`` in the current folder was replaced, also an edited one. It is only written now if it
       is not there, and one line says so if it has other input. The calculation never read this file. It is only for you
     - ``phsh``
   * - The current folder of Python changed during the calculation of a density, so files of other threads could get into the
       wrong folder. With ``output_dir`` it also stayed changed after it. Now densities can be calculated in several
       threads, also for one element with different options. The folder still changes for an own function which is given as
       ``subroutine``, because such a function writes its result into the current folder. So two of these calls wait for
       each other
     - ``Atorb.calculate_Q_density``, ``MTZ_model.create_atorbs``
   * - Fortran files and other files in the folder of ``phaseshifts.phshift2007`` were replaced, also edited ones. A file with
       another content is an error now, and nothing is written
     - ``phaseshifts.phshift2007``
   * - ``python -m phaseshifts.phshift2007 --action unzip`` ended with a ``NameError`` (in 0.1.9 an ``UnboundLocalError``)
     - ``phaseshifts.phshift2007``
   * - ``Atorb.gen_conf_file()`` ended with an error for a name without a folder, also for its default ``hf.conf``
     - own scripts
   * - If an input or configuration file, or a file in YAML, could not be written completely, the old one was lost
     - a full disk
   * - If the phase shifts could not be copied to their folder, there was only a message. It is an error now
     - ``phsh``
   * - ``phsh -i slab.inp`` as in version 0.1.8 works again, with a message about the new name of the option, ``-s``
     - ``phsh``
   * - ``CLEEDInputValidator.validate`` wrote a ``#`` before most lines of the file. It does not change the file now
     - own scripts
   * - ``phsh_cav``, ``phsh_wil`` and ``phsh_rel`` in ``phaseshifts.lib.libphsh`` return None, as in the older versions. The
       functions in ``phaseshifts.bvh`` return the phase shifts
     - own scripts
   * - The report about the muffin-tin zero in the details of ``cavpot`` has new headings and units
     - scripts which read a log
   * - The table of the potential in the details of ``cavpot`` was wrong in the versions 1.0.0 and 1.0.1.
       The potential file and the phases were right. With one atom type it was too high by about 0.9 Ry (Al, Cu), for
       a slab it was relative to another zero than the potential file, and with charges their part was wrong by up to 0.5 %
       below 0.01 Bohr. Version 1.1.0 has the right table. If you used it, make this file again
     - ``info_file``, ``*_info.txt``
   * - ``Atorb.update_config()`` had no effect up to version 1.0.1, and a file ``hf.conf`` in the usual folders replaced the
       values of the file for ``Atorb.get_conf_parameters()``. No calculation used these settings
     - own scripts
   * - ``ELEMENTS[:]`` was empty and ``ELEMENTS[1:]`` ended before Cn, and the description of Cn was a ``RecursionError``, up
       to version 1.0.1
     - own scripts
   * - The settings of the unfinished windows could not be saved or opened up to version 1.0.1, and their text went through
       ``eval``
     - ``phaseshifts.gui``
   * - The window with the periodic table did not start with Python 3
     - ``phaseshifts.gui``
   * - The documentation named a paper of 1979 about these programs which does not exist. The authors ask for the citation
       "A. Barbieri and M. A. Van Hove, private communication"
     - publications

.. _faults_1_0_1:

The corrections of version 1.0.1
================================

These three faults are in the original program ``phsh0`` (``hartfock``) and in all versions of this package up to 1.0.0.
:ref:`version_1_0_1` says who has to calculate again.

.. list-table::
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - ``open-shells``: each electron of a partly filled shell also repelled itself, so the atom was too large. See
       :ref:`open_shells`
     - see the next table
     - all atoms with a partly filled shell and the exchange of Hartree and Fock, and their neighbours
   * - ``old-tail``: a wave function kept old values behind its end, also those of the atom before it in the same input
     - two electrons at Z = 80: 260 Hartree. He with 500 points behind Zn with 1000 points: -3.546288 and not -2.861761
       Hartree. Neutral atoms: 0.002 Hartree and 0.0003 rad
     - heavy nuclei with very few electrons, and own input files in which an atom has a smaller mesh than one before it.
       Atoms with full shells too
   * - ``moving-nodes``: some atoms did not settle, because the sign of a wave function beside a node changed in each round.
       With the default input ``phsh0`` of our build of 1.0.0 needed 627 rounds for Ra, and it stopped for U after 50 and
       for Lr after 14 rounds with ``MIXING TOO STRONG``, the exit status 0 and no density. ``hartfock`` and ``phsh`` made
       this an error. Version 1.0.1, with all three corrections, needs 111, 115 and 135 rounds
     - no result
     - some heavy atoms. Which ones depends on the build and on the mesh. See :ref:`settling`

**The examples for** ``open-shells`` **in the next table are not upper limits.** The phases of adsorbed atoms change by
up to 0.4 or 0.5 rad near 20 eV, and by up to about 0.15 rad from 50 eV on. If the spheres of two atoms overlap, it can
be much more: 1.1 rad for Cs atoms with a radius of 4.2 Bohr which are only 3.52 Angstrom apart.

.. list-table:: Change of the phases for l = 0 to 8 and 20 to 300 eV in rad, with relativity
   :header-rows: 1
   :widths: 40 24 12 12 12

   * - Example
     - Radius in Bohr
     - Largest
     - Largest from 50 eV
     - Root mean square
   * - Ti in TiN, 4.24 Angstrom
     - 2.40, N 1.55
     - 0.165
     - 0.063
     - 0.028
   * - Cr, bcc, 2.885 Angstrom
     - 2.34
     - 0.147
     - 0.062
     - 0.027
   * - Eu, bcc, 4.582 Angstrom
     - 3.71
     - 0.082
     - 0.081
     - 0.037
   * - Fe, bcc, 2.866 Angstrom
     - 2.32
     - 0.070
     - 0.057
     - 0.025
   * - O in MgO, 4.212 Angstrom
     - 2.03, Mg 1.88
     - 0.053
     - 0.041
     - 0.017
   * - Ni, fcc, 3.524 Angstrom
     - 2.33
     - 0.033
     - 0.031
     - 0.013
   * - Pd in PdH, 4.09 Angstrom
     - 2.60, H 1.20
     - 0.031
     - 0.031
     - 0.009
   * - Cu, fcc, 3.615 Angstrom
     - 2.39
     - 0.008
     - 0.006
     - 0.003
   * - Al, fcc, 4.05 Angstrom
     - 2.68
     - 0.006
     - 0.005
     - 0.002
   * - Cr on Ni(100), height 1.75 Angstrom
     - 2.30
     - 0.42
     - 0.14
     - 0.070
   * - K on Ni(100), height 2.68 Angstrom
     - 3.70
     - 0.27
     - 0.09
     - 0.038
   * - Rb on Ni(100), height 2.90 Angstrom
     - 3.90
     - 0.25
     - 0.09
     - 0.040
   * - Cs on Ni(100), height 3.00 Angstrom
     - 4.20
     - 0.24
     - 0.10
     - 0.045
   * - C on Ni(100), height 0.20 Angstrom
     - 1.05
     - 0.20
     - 0.07
     - 0.024
   * - Al on Ni(100), height 1.70 Angstrom
     - 2.30
     - 0.11
     - 0.09
     - 0.033
   * - Na on Ni(100), height 2.23 Angstrom
     - 3.00
     - 0.08
     - 0.07
     - 0.027
   * - O on Ni(100), height 0.77 Angstrom
     - 1.30
     - 0.08
     - 0.04
     - 0.018

The largest change is at 20 to 25 eV for most of them. On Ni(100) one atom is in each p(2x2) cell, above the hollow
place on both sides of five layers of Ni with a radius of 2.30 Bohr. No spheres overlap, and the muffin-tin zero is the
one of the bulk. The phases of the Ni atoms at the surface change by 0.03 to 0.07 rad there.

The mean potential between the spheres changes by up to 7 eV, for Al. A LEED program usually fits it. But on a surface
the potential of each atom moves against the one of the bulk, and no fit of one number repairs this.

We compared the new phases with those for densities of our own Hartree-Fock program, which has no line in common with
the original one. They differ by at most 0.006 rad, for Cs on Ni(100), and by at most 0.003 rad for the other examples
which we compared.

**A structure which is already fitted** often stays as it is. We calculated intensities with the new phases for ten
surfaces and fitted them with the old phases: Cu, Fe, Cr, MgO and NiO (100), O on Ni(100) and Ni(111), Cu and K on
Ni(111), and Na on Ni(100), with 1500 to 2200 eV of data in 5 to 10 beams. With a free inner potential the distances
changed by at most 0.006 Angstrom, and usual error bars are 0.009 to 0.025 Angstrom. The R factor of Pendry at the
minimum was at most 0.027. So a structure of these kinds does not have to be determined again. Look at it again if the
inner potential was not fitted (0.02 Angstrom for Cu(100)), if only low energies were used (0.012 Angstrom for Na with
20 to 160 eV), or if a conclusion depends on less than about 0.01 Angstrom. New calculations should always use the new
densities. We did not test 4d, 5d and 4f metals, semiconductors, molecules, the choice between adsorption sites and
fitted vibrations.

.. _faults_against_repaired_copy:

Differences between the repaired copy and version 1.0
=====================================================

The sizes above are from the repaired copy of the programs. Version 1.0 uses the official programs with corrections, so a
few numbers are different.

.. list-table::
   :header-rows: 1
   :widths: 60 40

   * - Difference
     - Size
   * - The official program calculates the potential with single precision. ``phaseshifts fetch-bvh --with precision`` gives
       the digits
     - up to 0.0006 rad (``phsh_rel``) or 0.0018 rad (``phsh_cav``). More near a narrow resonance, because it moves by about
       0.003 eV, for example 0.016 rad for Pb at 3.5 eV in a sphere of 1.4 Bohr
   * - The potential of charged atoms was still wrong in the copy
     - near the nucleus up to 0.016 Ry, between the spheres about 0.6 Ry for each electron of a cell with a charge. Up to
       0.006 rad in the tests
   * - The official program has room for 40 atoms in 10 groups and does not check this. A larger cell is an error which names
       the command ``phaseshifts fetch-bvh --with larger-cells`` (1000 atoms in 99 groups)
     - none for smaller cells
   * - Not changed: ``model.py`` takes 0.529 Angstrom for one Bohr, as before, and not 0.529177
     - at most 0.0006 rad for Cu on Ni(111) with the better value

.. _faults_development:

Only in the development version
===============================

These were never in a release. They concern you if you installed this package from GitHub after 0.1.9.

.. list-table::
   :header-rows: 1
   :widths: 50 25 25

   * - Fault, and what happens now
     - Size
     - Affects
   * - The height of the bulk cell was used for the slab, so an atom could be on the image of another one. The bulk layers
       were not repeated in a superstructure. The energy range of the file, the valence and the highest l in names such as
       ``Cu_1+_lmax5`` were ignored, and the radii were atomic ones, which overlap. Now it gives the same phases as CLEED
       files if the model and all options are the same. The energies cover the range of the file and the optical potential,
       also with the four decimals of the phase files. A matrix with missing numbers is an error, and so is a
       ``maximum_angular_momentum`` which is not between 1 and 18
     - another structure
     - ``phsh --input`` (JSON or YAML)
   * - The atom types could be mixed, and the energy range was used for the first type only
     - another element
     - ``PhaseshiftFactory``, ``BVHWrapper``
   * - The points for the muffin-tin zero depended on the order of the types and did not fill some cells
     - 0.02 Ry for a cell with Ni and O. Simple cubic Ni: 0.13 Ry for one sheared cell, 0.05 Ry for 64 cells
     - all models
   * - The library for Python 3.8 had the wrong precision for ten routines, for example ``sumax``. A call from Python with
       arrays could stop the process
     - none for the calculation of phase shifts
     - Python 3.8
   * - ``--backend viperleed`` did not work with ViPErLEED 0.15.0. It starts an installed ViPErLEED as its own program now
     - no result
     - ``--backend viperleed``
   * - The mode "native" of ``--backend eeasisss`` never gave phase shifts, because it called another routine of the library.
       It uses EEASiSSS of 2021 now. Without a mode ``--backend eeasisss`` takes ViPErLEED if it is installed and there is a
       slab file, as before
     - no result
     - ``--backend eeasisss``
   * - ``phsh -f viperleed`` wrote one file for each type, but ViPErLEED needs all in one file. It is ``PHASESHIFTS``, in
       addition to the single files
     - no usable file
     - the format ``viperleed``
   * - ``phsh --backend viperleed --store DIR`` could write into ``DIR/DIR``. The result is ``DIR/PHASESHIFTS`` now
     - another folder
     - ``--backend viperleed``
   * - ``phaseshifts.io.CleedpyYamlAdapter`` was always None, because of the order of two imports
     - no function
     - own scripts

EEASiSSS of 2021
================

``phaseshifts fetch-eeasisss --from FILE`` corrects two faults of this program. :doc:`eeasisss_package` has the details.

.. list-table::
   :header-rows: 1
   :widths: 20 50 30

   * - Name
     - Fault, and what happens now
     - Size
   * - ``self-energy``
     - A wrong sign between the points of a table
     - up to 0.35 eV in the potential between the spheres, and 0.03 rad
   * - ``radii``
     - The program chooses the radii of the spheres with random numbers, so each run had others. This package takes the
       largest radii with one common potential, which is our choice
     - two runs for Cu differed by up to 0.60 rad

ViPErLEED has the version of 2006 with other numbers, so each result says which version made it.
