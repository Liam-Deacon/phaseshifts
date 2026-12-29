Where a phase file came from
============================

Keep ``Cu.phs`` for CLEED. Store the inputs and the SHA-256 of the
file beside it in ``Cu.phs.json``. The cache is off by default.
Choose a folder in Python to turn it on.

.. code-block:: text

    cell + sites + atom model + probe + energies + versions
                           |
                     exact input key
                    /               \
               cache hit             miss
            check key and hash      run chosen solver
                    \               /
                     phase file bytes  ---->  reader
                           |
                   SHA-256 and inputs  ---->  .json

A copper example
----------------

Start in an empty directory. This example saves a table of mean
phases in radians. Each row starts with the vacuum energy in eV,
followed by l = 0 through 5. Both calls give identical files.
Only a miss calls the solver. For your own file format, return the
bytes of that file from the function instead.

.. code-block:: python

   from hashlib import sha256
   from importlib.util import find_spec
   from io import BytesIO
   from pathlib import Path

   import numpy as np
   import phaseshifts
   from phaseshifts.core import library
   from phaseshifts.provenance import cached_phase, cache_entries, verify_record

   ps, version = library()
   binary = Path(find_spec("phaseshifts_core.phaseshifts_core").origin)
   provider = dict(name="phaseshifts-core", version=version,
                   sha256=sha256(binary.read_bytes()).hexdigest())
   a = 3.615 / 2
   site = dict(Z=29, configuration=ps.configuration(29), net_charge=0.0,
               position=[0., 0., 0.], occupancy=1.0, radius=1.27)
   inputs = dict(
       cell=[[0., a, a], [a, 0., a], [a, a, 0.]], sites=[site],
       length_unit="angstrom", model="local", exchange="Slater",
       correlation="VWN (NIST)", probe_exchange=2/3,
       energies=[50., 100.], energy_unit="ev", zero="vacuum", lmax=5,
       temperature=None, damping=None, provider=provider,
       backend=dict(name="core", version=phaseshifts.__version__),
       core_version=version, output="Cu", format="text-eV-rad",
       numpy_version=np.__version__,
   )

   def calculate():
       atom = ps.free_atom(site["Z"], shells=site["configuration"],
                           model=inputs["model"])
       place = ps.Site(site["position"], 0, site["radius"])
       solid = ps.crystal([atom.atom()], inputs["cell"], [place],
                          length_unit=inputs["length_unit"],
                          exchange=inputs["probe_exchange"])
       e = solid.energies_hartree(inputs["energies"], energy_unit=inputs["energy_unit"])
       phases = ps.phases(solid.potential(0), e, inputs["lmax"], energy_unit="hartree")
       stream = BytesIO()
       np.savetxt(stream, np.column_stack([inputs["energies"], phases.mean_rad]))
       return stream.getvalue()

   for name in ("Cu.txt", "again.txt"):
       cached_phase(name, inputs, calculate, cache_dir="phase-cache")
       verify_record(name, inputs)
   assert Path("Cu.txt").read_bytes() == Path("again.txt").read_bytes()
   print(sum(cache_entries("phase-cache").values()), "bytes")

For an existing file, call ``write_record(path, inputs)`` from
``phaseshifts.provenance`` once it has been written. Use the correct
format and energy reference. Call ``verify_record(path)`` to check the
pair. Pass the expected inputs too when selecting a calculation.
A checksum can detect accidental edits. It cannot certify who
produced the file.

What makes a hit?
-----------------

The caller supplies the full inputs, including all nondefault options.
Include the slab as well as the bulk, the output site, mesh settings,
provider revision and density digest where applicable. Give temperature
and damping as a value and unit, or ``None`` when unused. Use JSON data.
Use lists for arrays. Do not put file paths in place of file hashes.

``phase_key(inputs)`` hashes the schema, key version and all input
fields. It sorts object keys and keeps list order. Each finite float
enters as its exact hexadecimal value under the reserved key ``$float``.
Units, versions, integers and floats remain distinct. Preserve the
JSON file when transferring it between programs.

A miss writes a temporary file in the chosen directory and renames it.
A broken entry stops the calculation. Inspect the file named in the error.
``cache_entries(folder, remove=True)`` removes only verified entries.
It leaves other files, links and damaged entries for inspection.
Use separate output paths for concurrent calculations.

Import a free atom
------------------

The optional adapter reads the nonrelativistic ``lda`` table of the
dftatom ``atoms`` driver. It expects Z, mode, number N of intervals,
total energy in Hartree, electron count and occupied levels. Below the
header ``# density: r_bohr dr_dt n_per_bohr3 v_total_hartree`` it reads
N + 1 rows. It uses the first and third columns. It does not import the
ground state potential for scattering.

Use ``phaseshifts.dftatom.read_dftatom`` with the path and the keyword
arguments ``z``, ``occupations``,
``intervals``, ``version``, ``revision``, ``executable_sha256``,
``raw_sha256`` and ``convergence``. Use hashes from the original run log.
Give the expected occupations as a list of (n, l, electrons) in file order.
For convergence, supply a dictionary with ``converged=True`` and ``evidence`` describing
the check. A completed file alone cannot establish convergence.
Save the returned RadialV1 dictionary as JSON. For a saved record::

   import json
   from pathlib import Path
   from phaseshifts.dftatom import radial_density

   record = json.loads(Path("copper-radial.json").read_text())
   density = radial_density(record)
   print(density.original_count, density.converted_count)
   atom = density.atom()  # pass [atom] to ps.crystal

To repeat a verified calculation with your own copy of the driver,
call ``phaseshifts.dftatom.repeat_dftatom(executable, record)``. Only
this explicit call runs the program. It checks the executable hash
before starting ``atoms Z lda N outfile`` in a fresh directory. It
checks the full output hash before returning a full-resolution record.
A different build needs a separate reference. No driver is installed
or downloaded.

Keep the full density record. Use its ``output_sha256`` in the phase
inputs alongside the provider version, revision and executable hash.
The record binds the input settings and the original file digest to the
exported samples. Check the expected digest against your run log.

The samples are spin-summed, all-electron, isolated atom data. The
shape is one part, one channel, then the radial grid. Number density n
is in electrons per volume. Only D includes the factor 4πr². Divide D
by this factor once. The integral of D over radius counts electrons.
An integrated charge is a different quantity. The adapter checks
the integral independently in the original units and in bohr, before
the crystal can rescale it. It integrates a polynomial through six
neighbours on each interval and repeats on every other point.

The exported JSON has ``schema="RadialV1"``, ``kind="atom_density"``,
``scope="atom"``, ``spin="summed"``, ``parts="AE_total"`` and ``zero="NA"``.
The table is ``r`` and ``values[0][0]``. See ``tests/hydrogen-lda.json``
in the source distribution for a complete example. It retains every
third sample. The original file hash still covers every row.

The ``input_sha256`` in ``origin`` covers its ``input`` object. The
``output_sha256`` covers the whole record except that field itself.
For both hashes replace floats by single-key objects with ``$float``
and the result of Python's ``float.hex()``. Use UTF-8 bytes of
``json.dumps(data, sort_keys=True, separators=(",", ":"), ensure_ascii=True)``.
For other sources include Z, occupations, exchange, correlation,
length_unit and form in the input object as well as the record.

.. list-table:: When the adapter stops
   :header-rows: 1

   * - Input
     - Reason
   * - Missing form, mismatched units or cumulative charge
     - Supply n in electrons/bohr^3 or electrons/angstrom^3, or D in electrons/bohr or electrons/angstrom.
       The native driver gives n in electrons/bohr^3.
   * - Partial, pseudo, spin-resolved or crystal density
     - The atom needs the full electron population once.
   * - Wrong element, configuration, charge or weighting
     - Counts before and after conversion must agree with the atom within 1e-7 electron.
   * - Negative density, nonfinite samples or unequal arrays
     - No clipping or repair is applied.
   * - Short range, nonpositive or unordered radii
     - Cover 1e-5 to 10 bohr and the tail on a strictly increasing grid.
   * - Coarse mesh or large tail
     - Thinning by two must change the integral by less than 1e-7 electron.
       The outer fifth must hold less than 1e-7 electron. Extend the grid to check the omitted tail.
   * - Missing evidence, failed run, ambiguous model or inconsistent digest
     - The calculation stops. It never substitutes another provider.

The dftatom LDA driver uses Slater exchange and unpolarised VWN
correlation. The library's ``local`` model uses these terms but still
solves Dirac orbitals. A large atomic speed of light approaches the
nonrelativistic limit. Keep the probe exchange, energy reference and
geometry fixed when comparing phases. Another density does **not**
by itself give better phase shifts.
