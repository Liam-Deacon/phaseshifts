Where a phase file came from
============================

.. note::

   This part is newer than version 2.0.0. It comes with the next version. Until then you find it only
   in the source code at GitHub.

Use ``cached_phases`` for a bulk crystal, an isolated slab or a surface
on its substrate. It writes one file per site or group of equivalent
sites. A single ``phases.json`` ties the files to the same calculation.
Caching is optional. Import this module before loading the native library so
that the package can check which build it uses.

.. code-block:: text

    cell + sites + free atoms or densities + probe + energy grid
                               |
                      check inputs and build
                               |
                        one phase key
                       /             \
                check hit       solve on miss
                       \             /
                     phase files + phases.json

Copper
------

Run the examples in an empty directory. These are illustrative
geometries. The second call uses the saved copper result. The CLEED
header omits the user name and clock so that the two files can be
compared byte for byte.

.. code-block:: python

   from pathlib import Path
   from phaseshifts.provenance import cached_phases, cache_entries, verify_record

   a = 3.615 / 2
   copper = dict(
       atoms={"Cu": dict(Z=29, model="relativistic", density=None)},
       sites=[dict(atom="Cu", positions=[[0., 0., 0.]], radius=1.27, file="Cu.phs")],
       cell=[[0., a, a], [a, 0., a], [a, a, 0.]], length_unit="angstrom",
       speed_of_light=137.035999177, probe_exchange=2/3,
       points=600, constant="mean", lmax=7, format="cleed",
       energies=[50., 100.], energy_unit="ev", zero="interstitial",
   )
   for folder in ("cu", "again"):
       Path(folder).mkdir()
       cached_phases(folder, copper, cache_dir="phase-cache")
       verify_record(folder, copper)
   assert Path("cu/Cu.phs").read_bytes() == Path("again/Cu.phs").read_bytes()
   print(sum(cache_entries("phase-cache").values()), "bytes")

Wurtzite ZnO
------------

Keep the probe from the copper example and use four energies. Give the
four positions in Cartesian coordinates. The two zinc atoms share
a file, as do the two oxygen atoms. Use a full precision table here.

.. code-block:: python

   from math import sqrt

   a, c, u = 3.25, 5.2, 0.38
   h = a * sqrt(3) / 2
   zno = dict(
       copper, format="rad", energies=[30., 75., 150., 240.],
       cell=[[a, 0, 0], [-a/2, h, 0], [0, 0, c]],
       atoms={"Zn": dict(Z=30, model="relativistic", density=None),
              "O": dict(Z=8, model="relativistic", density=None)},
       sites=[
           dict(atom="Zn", positions=[[0, 0, 0], [a/2, h/3, c/2]],
                radius=1.02, file="Zn.phs"),
           dict(atom="O", positions=[[0, 0, c*u], [a/2, h/3, c*(u+0.5)]],
                radius=0.90, file="O.phs"),
       ],
   )
   Path("zno").mkdir()
   cached_phases("zno", zno, cache_dir="phase-cache")
   for item in verify_record("zno", zno)["files"]:
       print(item["file"], item["sites"], item["Z"], item["radius"])

Changing the free atom from the default ``relativistic`` to ``local``
in this ZnO example changes the phases by at most about 1.9e-3 rad
for Zn and 2.9e-4 rad for O over the four energies and l up to 7.

Each site group has one atom, radius and file. The first position
supplies the output. For every other position, the largest absolute
phase difference from the first, modulo pi, must be at most 1e-5 rad
over all requested energies and angular momenta. This is one tenth
of a CLEED printing step. The record gives the maximum before rounding
as ``max_difference_rad``, zero for one position. The comparison holds
only on the chosen grid. If it fails, use more digits in the
coordinates or give the positions separate files.

One nickel layer on Cu(111)
---------------------------

Use two translations for the surface. Supply the substrate as
``bulk`` with the same two vectors and a third pointing down into
the crystal. Here one copper cell contains three layers. Three
repeats place nine layers below the adsorbate. The library first
solves the bulk, then uses that solution as the reference for the
slab. Check convergence by increasing ``repeats``.

.. code-block:: python

   from phaseshifts.core import energy_grid

   a = 1.278
   h, d = a * sqrt(3), 2 * a * sqrt(2/3)
   plane = [[a, -h, 0], [a, h, 0]]
   layers = [[0, 0, 0], [a, -h/3, -d], [a, h/3, -2*d]]
   substrate = dict(
       cell=plane + [[0, 0, -3*d]], repeats=3,
       sites=[dict(atom="Cu", positions=layers, radius=1.17, file="Cu_sub.phs")],
   )
   surface = dict(
       copper, cell=plane, bulk=substrate, format="rad",
       atoms={"Ni": dict(Z=28, model="relativistic", density=None),
              "Cu": dict(Z=29, model="relativistic", density=None)},
       sites=[dict(atom="Ni", positions=[[a, h/3, d]], radius=1.15, file="Ni_ad.phs")],
       energies=energy_grid(50, 100, 50).tolist(), energy_unit="hartree",
   )
   Path("surface").mkdir()
   cached_phases("surface", surface, cache_dir="phase-cache")
   verify_record("surface", surface)

``energy_grid`` uses the same rounded Hartree energies as ``phsh``.
The nickel phases come from the slab. The copper phases come from
the bulk solution. Site numbers start at zero and count the listed
positions in order, surface first, then one bulk cell. The extra
layers used to solve the slab get no additional files.

Inputs and units
----------------

All fields in the copper request are required. Use ``positions`` even
for one atom. Without ``bulk``, three vectors mean a bulk crystal
and two mean an isolated slab with the library's ``planes`` option.
Give Cartesian vectors, positions and radii in ``angstrom`` or ``bohr``.
Choose plain file names without folder parts. Names must differ even
after converting case. The record name and names ending in
``.phasecache`` are reserved. Leave room for a 37-character suffix
when the writer stages a file.

Specify the free-atom model explicitly. The library and ``phsh``
default to ``relativistic``, which includes the relativistic correction
to exchange. Both this model and ``local`` use Kohn-Sham exchange
with factor 2/3 and unpolarised NIST VWN correlation.
``exchange_only`` uses local exchange alone. ``hartree_fock`` uses
orbital exchange without a local factor or correlation.
The speed of light in atomic units applies to the Dirac orbitals
and to scattering. For imported data it applies only to scattering.
The probe exchange factor is dimensionless. Choose ``mean`` or
``mean_density`` for the interstitial constant. Fewer than 600 radial
points give a warning. Even at the default of 600, check convergence
by repeating with more points.

Supply increasing positive energies in ``ev`` or ``hartree`` relative
to ``vacuum`` or the ``interstitial`` constant. Output energies are
kinetic energies in Hartree. Phases are in radians for l = 0 through
``lmax``. The ``cleed`` writer removes jumps by multiples of pi and
prints four decimals. A ``rad`` table keeps the mean phases before
jump removal.

Reusing a set
-------------

``phase_key(inputs)`` includes all the settings, file assignments,
installed versions, the native library digest and each imported
density digest. Key version 4 sorts object keys, keeps list order
and uses each float's exact hexadecimal value. Earlier cache entries
are ignored. Use separate caches for different development checkouts
with the same package version. Use an installed wheel with a SHA-256
entry for the extension. Restart Python after changing the library.

``verify_record(folder)`` checks the record and every listed file
against their SHA-256 digests. Pass the request too to check inputs
and installed versions. The checks detect accidental edits. They
cannot establish authorship. Keep the original JSON bytes when
transferring a record.

Use one existing output directory per set and one writer at a time.
A repeat call can restore missing files if the record and remaining
files still verify. With no record, replacing a named file requires
``overwrite=True``. Use a fresh folder if a file has changed or the
set of names differs. Invalid records stop the call.

The writer stages all files and rolls back earlier replacements
if a later one fails. Readers can see a transition between files.
Two writers can overwrite each other. Killing a process during
replacement can destroy the old set. Verify the files before use.
If the cache holds the result, repeat the same request in a fresh
folder to recover it without solving again.

Omit ``cache_dir`` to disable caching. A hit checks the whole entry
and repeats the recorded warnings. Calculation warnings are raised
after writing, even when treated as errors. Damage stops the call. On a miss
the writer tests hard links first. Without them it warns and solves
without caching, so each miss costs another solution. New files
follow the user's umask. Use a shared directory only with trusted
writers. Concurrent cache writers keep the first entry and warn if
results differ. If output fails after a solve, a writable cache still
receives the result. A later cache failure leaves saved output intact.
``cache_entries(folder, remove=True)`` skips links, unreadable files
and damaged entries.

Import a free atom
------------------

:func:`phaseshifts.dftatom.read_dftatom` reads the nonrelativistic
``lda`` output of the dftatom ``atoms`` driver. Supply the original
file and executable digests, version, revision, Z, interval count,
occupations and convergence evidence. The first and third columns
give radius and number density. The ground state potential does
not enter the scattering calculation.

Keep the full RadialV1 record for each imported atom. The phase
record saves its digest. For a saved copper density, continue the
first example with the following code.

.. code-block:: python

   import json

   atom = json.loads(Path("copper-radial.json").read_text())
   imported = dict(copper, atoms={"Cu": dict(Z=29, model="imported", density=atom)})
   Path("imported").mkdir()
   cached_phases("imported", imported, cache_dir="phase-cache")
   verify_record("imported", imported)

Local and imported atoms may share a cell. Different exchange or
correlation models give a warning. For imports the configuration and
functional labels are marked ``declared, not checked``. The occupation
sum, element, Z and charge are checked. Samples alone cannot prove
which configuration or functional produced them. A different density
alone gives no assurance of better phases.

See ``tests/hydrogen-lda.json`` for the radial format. Number density
n counts electrons per volume. The radial distribution D includes
the factor 4πr². Divide D by that factor once to recover n.
The adapter integrates the density before crystal normalisation.

The integral alone cannot identify a wrong length scale. At a
nonrelativistic point nucleus the logarithmic slope of n tends to
−2Z in inverse bohr. The check uses the first radius and the first
one at or beyond the larger of twice that radius and 0.001/Z bohr.
The relative slope error must be below 0.0002. This can expose a
unit swap, wrong element or distorted first sample. It cannot
certify the rest of the density or its convergence. A sparse mesh
can fail even for a correct continuous density.

.. list-table:: What it cannot do
   :header-rows: 1

   * - Request
     - Limit
   * - Ions, partial occupancy or fractional shell populations
     - Use neutral atoms on fully occupied sites with whole shell populations.
   * - Different in-plane cells for the slab and substrate
     - Express both in the same surface cell. List the bulk positions in that cell.
   * - Temperature, damping or custom local configurations
     - Unknown fields and unsupported settings stop the call.
   * - Integrated charge or missing form or unit
     - Supply n per cubic bohr or angstrom, or D per bohr or angstrom.
   * - Relativistic, finite-nucleus, partial, pseudo or spin-resolved imports
     - Supply the full spin-summed density of an isolated nonrelativistic point nucleus.
   * - Wrong count, weighting or cusp
     - The count must agree to less than 1e-7 electron.
   * - Negative or nonfinite samples, unequal arrays or unordered radii
     - No clipping or repair is applied.
   * - Short range, large tail or coarse radial grid
     - Cover 1e-5 to 10 bohr. The outer fifth must contain less than 1e-7 electron.
       Keeping alternate points and the last point must change the count by
       less than 1e-7 times the requested electron number.
   * - Missing evidence, failed provider or inconsistent digest
     - The call stops without changing provider.
