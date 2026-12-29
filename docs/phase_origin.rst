Where a phase file came from
============================

Use ``cached_phase`` to calculate mean phase shifts for a neutral atom
in a bulk cell with one site. The same inputs go to the installed
library and into the record. The cache is off by default.

.. code-block:: text

    cell + site + atom or density + probe + energy grid
                            |
               check units and settings
                            |
               add versions and digests
                            |
                      phase key
                    /           \
             check hit         solve on miss
                    \           /
                phase file + JSON record
                            |
                publish any new entry

A copper example
----------------

Run this example in an empty directory. It writes a CLEED file and
``Cu.phs.json``. The second call reads the same phase bytes from
the cache. The CLEED header omits the user and clock so that the
same calculation can reproduce the whole file.

.. code-block:: python

   from pathlib import Path
   from phaseshifts.provenance import cached_phase, cache_entries, verify_record

   a = 3.615 / 2
   inputs = dict(
       Z=29, cell=[[0., a, a], [a, 0., a], [a, a, 0.]],
       position=[0., 0., 0.], radius=1.27, length_unit="angstrom",
       model="local", density=None, speed_of_light=137.035999177,
       probe_exchange=2/3, points=600, constant="mean",
       energies=[50., 100.], energy_unit="ev", zero="interstitial",
       lmax=5, format="cleed",
   )
   for name in ("Cu.phs", "again.phs"):
       cached_phase(name, inputs, cache_dir="phase-cache")
       verify_record(name, inputs)
   assert Path("Cu.phs").read_bytes() == Path("again.phs").read_bytes()
   print(sum(cache_entries("phase-cache").values()), "bytes")

All fields in the example are required. Give three cell vectors and
a Cartesian position and radius in ``angstrom`` or ``bohr``. The site
is fully occupied. For several inequivalent sites use the general
crystal interface. Separate single-site calls each pay for a complete
solution on a miss and cannot represent a multi-site cell.

The local atom uses the library configuration for Z, Slater exchange
and unpolarised NIST VWN correlation. The speed of light in atomic
units applies to its Dirac orbitals and to scattering. For imported
data it applies only to scattering. The probe exchange factor is
dimensionless. Set the number of radial points with ``points`` and
choose the interstitial constant with ``mean`` or ``mean_density``.

Supply increasing positive energies in ``ev`` or ``hartree`` relative
to ``vacuum`` or the ``interstitial`` constant. Output energies are
kinetic energies in Hartree. Phases are in radians for l = 0 through
``lmax``. The ``cleed`` writer removes jumps by multiples of pi and
prints four decimals. Use ``format="rad"`` for a full precision text
table of energy and mean phases before jump removal.

What makes a hit?
-----------------

``phase_key(inputs)`` includes the calculation settings, installed
versions, the library binary digest and the imported density digest
when present. Key version 2 sorts object keys, keeps list order and
uses the exact hexadecimal value of each float. It does not read old
entries. Keep the original JSON bytes when transferring a record.

``verify_record(path)`` checks the record and the phase file against
their SHA-256 digests. Pass the request too to check the calculation
and installed versions. These checks detect accidental edits. They
cannot establish authorship.

Choose distinct output paths for concurrent jobs. An existing JSON
file must already verify against the phase file. A damaged cache hit
stops the calculation. On a miss the output comes first. If a cache
write then fails or a competing calculation stored different bytes,
the output stays and a warning explains why. The first cache entry
wins. Use a folder that supports hard links. Listing and removal with
``cache_entries(folder, remove=True)`` skip links, unreadable files
and damaged entries.

Import a free atom
------------------

``phaseshifts.dftatom.read_dftatom`` reads the native nonrelativistic
``lda`` output of the dftatom ``atoms`` driver. It runs no program.
Supply the original file digest, executable digest, version, revision,
atomic number, interval count, occupations and convergence evidence
from the run. See :func:`phaseshifts.dftatom.read_dftatom`.
The first and third columns give radius and number density. The
ground state potential does not enter the scattering calculation.

Keep the returned RadialV1 record as JSON alongside the result.
For a saved neutral copper record, continue the example as follows.

.. code-block:: python

   import json
   from phaseshifts.dftatom import radial_density

   atom = json.loads(Path("copper-radial.json").read_text())
   print(radial_density(atom).converted_count)
   imported = dict(inputs, model="imported", density=atom)
   cached_phase("imported.phs", imported, cache_dir="phase-cache")
   verify_record("imported.phs", imported)

The phase record stores the digest of the density record. To repeat
the calculation supply the full record again. The example in
``tests/hydrogen-lda.json`` shows the complete radial format. The
samples have one part, one spin channel and one value per radius.
Number density n counts electrons per volume. Only the radial
distribution D includes the factor 4πr². Divide D by that factor
once to recover n. Integrated charge is a different quantity.

The adapter checks the declared units and integrates the converted
density before crystal normalisation. The integral alone cannot
identify a wrong length scale. For a nonrelativistic point nucleus
the logarithmic slope of n tends to −2Z in inverse bohr. The check
uses the first sample and the first radius at or beyond the larger
of twice that radius and 0.001/Z bohr. It requires a relative slope
error below 0.0002. This can expose a unit swap, a wrong element or
a distorted first sample. It cannot certify the density between or
beyond those samples, its functional or its convergence. A sparse
mesh near the nucleus may fail even for a correct continuous density.

.. list-table:: When the calculation stops
   :header-rows: 1

   * - Input
     - Reason
   * - Unknown fields, units, negative lmax or unsupported settings
     - This route has no temperature, damping, fractional occupancy or ion option.
   * - Missing form, inconsistent unit labels or cumulative charge
     - Supply n in electrons per cubic bohr or angstrom, or D in electrons per bohr or angstrom.
   * - Relativistic, finite-nucleus, partial, pseudo or spin-resolved density
     - The adapter requires an isolated nonrelativistic point nucleus and the full spin-summed electron density.
   * - Wrong element, weighting, count or cusp
     - The integral must differ from the requested electron count by less than 1e-7 electron.
   * - Negative or nonfinite samples, unequal arrays or unordered radii
     - No clipping or repair is applied.
   * - Short range, large tail or coarse radial grid
     - Cover 1e-5 to 10 bohr. The outer fifth must contain less than 1e-7 electron.
       Thinning by two must change the count by less than 1e-7 electron.
   * - Missing evidence, failed run, ambiguous model or inconsistent digest
     - The calculation stops without changing provider.

Another density does **not** by itself give better phase shifts.
