Choose a density or a potential
===============================

Use an atomic density to build a crystal. Use a complete radial potential
to go straight to scattering. **A ground state DFT potential is not the
LEED scattering potential.** The incident electron needs its own exchange
term and an energy zero relative to the constant between the spheres.
See :doc:`new_library` for the crystal model.

.. list-table:: Inputs and limits
   :header-rows: 1
   :widths: 20 25 27 28

   * - Source and licence
     - Quantity and unit
     - What it includes
     - Checks and refusals
   * - dftatom library (MIT), saved ``atoms`` table.
       Check the driver and data licences separately.
     - Radius in bohr and number density in electrons per cubic bohr.
     - All electrons of the neutral atom. The point nucleus, exchange
       and VWN correlation shape the density. No potential is imported.
     - ``read_dftatom`` checks the file bytes against the supplied digest.
       It checks occupations, charge, tail and cusp. It refuses relativistic
       runs, incomplete tables and a start beyond 1e-5 bohr.
   * - ``phaseshifts_core.free_atom`` (MIT)
     - Radius in bohr and number density in electrons per cubic bohr.
     - All electrons in the nuclear field. Local models can include
       correlation. Hartree-Fock uses orbital exchange without correlation.
       The crystal builds the probe potential separately.
     - The core checks the configuration and convergence.
       ``cached_phases`` takes neutral atoms with default shells.
       It refuses unknown models and a second density for a built-in atom.
   * - Radial potential from a file, ``phaseshifts_core.Potential`` (MIT).
       Check the file's own licence.
     - Potential energy :math:`V(r)` in Hartree, Rydberg or eV at radii
       in bohr or angstrom. Supply :math:`V` directly, without a factor of radius.
     - Only the terms in the file. Check the nuclear and electron
       fields, probe exchange and zero yourself. Nothing is added.
     - Supply at least seven increasing positive radii reaching the
       sphere boundary by default. A mesh or origin inconsistent with
       the declared charge is refused. Use charge zero for a finite well.

For a spherical number density :math:`n`, the radial distribution is
:math:`D(r)=4\pi r^2 n(r)`. Integrate :math:`D` over radius to count electrons.
The import requires a count error below 1e-7 electron before normalisation
(see ``read_dftatom`` in ``phaseshifts/dftatom.py`` and :doc:`phase_origin`).
The caller supplies the convergence evidence and identifies the executable.
The reader cannot independently establish which program produced the file
or whether it converged. Keep the original density record and run log.

For a radial potential, load the radius and potential columns into arrays.
Pass both arrays to ``Potential``. It does not open the file. See the
`finite well example <https://liam-deacon.github.io/phaseshifts/library/tables.html#start-from-a-potential>`_.

Compare two saved sets
----------------------

Change the sphere radius of copper from 1.27 to 1.25 angstrom.
Only the two calls to ``cached_phases`` solve the crystal.

.. doctest::

   >>> from tempfile import TemporaryDirectory
   >>> from phaseshifts.provenance import cached_phases
   >>> from phaseshifts.record_diff import compare_records
   >>> a = 3.615 / 2
   >>> settings = dict(
   ...     atoms={"Cu": dict(Z=29, model="local", density=None)},
   ...     cell=[[0, a, a], [a, 0, a], [a, a, 0]], length_unit="angstrom",
   ...     energies=[50, 100], energy_unit="ev", zero="interstitial",
   ...     constant="mean", points=600, probe_exchange=2/3,
   ...     speed_of_light=137.035999177, lmax=5, format="rad")
   >>> with TemporaryDirectory() as first, TemporaryDirectory() as second:
   ...     for folder, radius in [(first, 1.27), (second, 1.25)]:
   ...         site = dict(atom="Cu", positions=[[0, 0, 0]], radius=radius, file="Cu.phs")
   ...         saved = cached_phases(folder, dict(settings, sites=[site]))
   ...     compare_records(first, second)
   ['sites[0].radius']

Both records must match the current format and agree with their listed
files. Otherwise ``compare_records`` raises ``ValueError``. It leaves the cache
alone and reports only field names, including ``warnings`` if the warnings
differ. It compares site groups by position, starting at zero. Atom indices
use the sorted names from both sets together.

An empty list means the inputs and warnings match as written. The comparison
flags equal values in different units, such as the same radius in bohr and
angstrom. It distinguishes ``0`` from ``0.0`` and ignores dictionary key order.
It neither compares phase values across sets nor establishes authorship.
