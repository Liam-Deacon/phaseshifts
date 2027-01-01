"""Muffin-tin potentials of crystals and surfaces, and the phase shifts of their atoms for low-energy
electron diffraction (LEED). `help(phaseshifts_core)` describes all arguments."""

from collections.abc import Sequence
from typing import Literal, Never, final

from numpy import float64
from numpy.typing import ArrayLike, NDArray

__all__ = [
    "Atom",
    "AtomSummary",
    "Crystal",
    "Curves",
    "FreeAtom",
    "Level",
    "PhaseShiftError",
    "PhaseShiftWarning",
    "Phases",
    "Potential",
    "Site",
    "Sphere",
    "Summary",
    "Surface",
    "SurfaceError",
    "SurfaceTables",
    "configuration",
    "crystal",
    "free_atom",
    "make_continuous",
    "phases",
]

_Length = Literal["bohr", "angstrom"]
_Energy = Literal["hartree", "rydberg", "ev"]
_Vector = tuple[float, float, float]

class PhaseShiftError(ValueError):
    """There is no result."""

    code: int
    """Number of the reason, as in the header for C."""
    which: tuple[int, ...]
    """0 to 2 indices, of the kind of atom for code 27, of the first wrong energy in `phases` for 6 and 10,
    of the shells for 36, otherwise of the sites. For 11, 39, 40, 43 and 46 the numbers n and
    l of a level or shell."""
    value: float
    """A number of electrons for code 16 to 18, 36, 37 and 43, a length in Bohr for 21 to 23, 27 and 33, the sum of
    the charges for 24, an energy in Hartree for 25, 29 and 30, a number of neighbours for 28, the charge for 35
    and 38, the last change for 42, otherwise 0."""

class PhaseShiftWarning(UserWarning):
    """Sign of a probable mistake in the input of `crystal`."""

    code: int
    """Its number in `Crystal.warnings`."""

@final
class Atom:
    """A kind of free atom: density table (electrons per volume), nuclear charge, number of electrons."""

    def __new__(
        cls, r: ArrayLike, density: ArrayLike, protons: float, electrons: float, *, length_unit: _Length
    ) -> Atom: ...

@final
class AtomSummary:
    """Values for a free atom. The errors are estimates and no limits."""

    def __new__(cls, _: Never) -> AtomSummary: ...  # only made by this package
    @property
    def charge(self) -> float: ...
    @property
    def electrons(self) -> float: ...
    @property
    def total_hartree(self) -> float: ...
    @property
    def kinetic_hartree(self) -> float: ...
    @property
    def nuclear_hartree(self) -> float: ...
    @property
    def coulomb_hartree(self) -> float: ...
    @property
    def exchange_correlation_hartree(self) -> float: ...
    @property
    def sphere_hartree(self) -> float: ...
    @property
    def square_radius_bohr2(self) -> float: ...
    @property
    def virial_hartree(self) -> float: ...
    @property
    def total_error_hartree(self) -> float: ...
    @property
    def level_error_hartree(self) -> float:
        """For excited atoms the real error was up to 118 times larger, but at most 1.1e-6 Hartree (default step)."""
    @property
    def iterations(self) -> int: ...

@final
class Level:
    """One level of a free atom, with j = two_j / 2."""

    def __new__(cls, _: Never) -> Level: ...  # only made by this package
    @property
    def n(self) -> int: ...
    @property
    def l(self) -> int: ...
    @property
    def two_j(self) -> int: ...
    @property
    def electrons(self) -> float: ...
    @property
    def energy_hartree(self) -> float: ...

@final
class FreeAtom:
    """Result of `free_atom`."""

    def __new__(cls, _: Never) -> FreeAtom: ...  # only made by this package
    @property
    def summary(self) -> AtomSummary: ...
    @property
    def levels(self) -> list[Level]:
        """In the order of `configuration`, not of the shells in the input."""
    @property
    def r_bohr(self) -> NDArray[float64]: ...
    @property
    def density_per_bohr3(self) -> NDArray[float64]: ...
    def atom(self) -> Atom:
        """The atom for `crystal`."""

@final
class Site:
    """One atom of the cell. Position and radius have the `length_unit` of `crystal`. Radius 0: default."""

    def __new__(cls, position: ArrayLike, kind: int, radius: float = 0.0) -> Site: ...
    @property
    def position(self) -> _Vector: ...
    @property
    def kind(self) -> int: ...
    @property
    def radius(self) -> float: ...

@final
class Summary:
    """Values for the whole crystal or slab."""

    def __new__(cls, _: Never) -> Summary: ...  # only made by this package
    @property
    def constant_hartree(self) -> float: ...
    @property
    def mean_hartree(self) -> float: ...
    @property
    def mean_density_hartree(self) -> float: ...
    @property
    def coulomb_hartree(self) -> float: ...
    @property
    def density_per_bohr3(self) -> float: ...
    @property
    def volume_bohr3(self) -> float: ...
    @property
    def cutoff_bohr(self) -> float: ...
    @property
    def error_hartree(self) -> float: ...
    @property
    def table_error_hartree(self) -> float: ...
    @property
    def cutoff_error_hartree(self) -> float: ...
    @property
    def integral_error_hartree(self) -> float: ...
    @property
    def check_error_hartree(self) -> float: ...
    @property
    def ends_error_hartree(self) -> float: ...
    @property
    def inner_error_hartree(self) -> float: ...
    @property
    def slab_error_hartree(self) -> float: ...
    @property
    def dipole_hartree(self) -> float: ...
    @property
    def gap_bohr(self) -> float: ...
    @property
    def cell_bohr(self) -> tuple[_Vector, _Vector, _Vector]: ...

@final
class Sphere:
    """Values for one sphere."""

    def __new__(cls, _: Never) -> Sphere: ...  # only made by this package
    @property
    def position_bohr(self) -> _Vector: ...
    @property
    def radius_bohr(self) -> float: ...
    @property
    def charge(self) -> float: ...
    @property
    def step_hartree(self) -> float: ...
    @property
    def coulomb_hartree(self) -> float: ...
    @property
    def density_per_bohr3(self) -> float: ...
    @property
    def table_end_bohr(self) -> float: ...
    @property
    def kind(self) -> int: ...
    @property
    def same_as(self) -> int: ...

@final
class Curves:
    """Radii and values inside one sphere, read-only arrays. The last radius is the muffin-tin radius."""

    def __new__(cls, _: Never) -> Curves: ...  # only made by this package
    @property
    def r_bohr(self) -> NDArray[float64]: ...
    @property
    def v_hartree(self) -> NDArray[float64]: ...
    @property
    def coulomb_hartree(self) -> NDArray[float64]: ...
    @property
    def density_per_bohr3(self) -> NDArray[float64]: ...

@final
class Crystal:
    """Result of `crystal`. Lengths are in Bohr and energies in Hartree, for all units of the input."""

    def __new__(cls, _: Never) -> Crystal: ...  # only made by this package
    @property
    def summary(self) -> Summary: ...
    @property
    def spheres(self) -> list[Sphere]: ...
    @property
    def warnings(self) -> dict[int, str]: ...
    def curves(self, site: int) -> Curves: ...
    def potential(self, site: int) -> Potential: ...
    def energies_hartree(self, vacuum: ArrayLike, *, energy_unit: _Energy) -> NDArray[float64]:
        """Energies for `phases` in Hartree, from the energies of electrons far away from the crystal."""

@final
class Potential:
    """Potential inside one muffin-tin sphere, relative to the constant between the spheres."""

    def __new__(
        cls,
        r: ArrayLike,
        v: ArrayLike,
        radius: float,
        *,
        charge: float,
        length_unit: _Length,
        energy_unit: _Energy,
        extend: bool = False,
    ) -> Potential: ...

@final
class Phases:
    """Result of `phases`: read-only arrays with one row for each energy and one column for each l."""

    def __new__(cls, _: Never) -> Phases: ...  # only made by this package
    @property
    def energies_hartree(self) -> NDArray[float64]: ...
    @property
    def l_max(self) -> int: ...
    @property
    def up_rad(self) -> NDArray[float64]: ...
    @property
    def down_rad(self) -> NDArray[float64]: ...
    @property
    def mean_rad(self) -> NDArray[float64]: ...
    @property
    def coherence(self) -> NDArray[float64]: ...
    @property
    def error_rad(self) -> NDArray[float64]: ...
    @property
    def mesh_error_rad(self) -> NDArray[float64]: ...

def free_atom(
    protons: int,
    charge: float = 0.0,
    shells: ArrayLike | None = None,
    *,
    model: Literal["relativistic", "local", "exchange_only", "hartree_fock"] = "relativistic",
    exchange: float = 0.6666666666666666,
    sphere_bohr: tuple[float, float] | None = None,
    speed_of_light: float = 137.035999177,
    step: float = 0.0125,
    max_iterations: int = 100,
) -> FreeAtom:
    """Density and energies of a free atom or ion.

    protons: 1 to 103. shells: list of (n, l, electrons), None selects the tabulated shells. exchange: 0 to 1.5.
    sphere_bohr: charge and radius of a Watson sphere, only for negative ions. With "hartree_fock" the radius is at
    most 5 Bohr. Typical crystals need about 2 to 4.3 Bohr. Wider spheres can have several solutions.
    The sphere charge is positive. step: 0.002 to 0.05,
    for "hartree_fock" to 0.025. max_iterations: 1 to 10000. speed_of_light: at least 1.1 times protons.
    """

def configuration(protons: int, charge: int = 0) -> list[tuple[int, int, float]] | None:
    """Default shells (n, l, electrons), or None for a missing entry. Negative ions use closed shells."""

def crystal(
    atoms: Sequence[Atom],
    cell: ArrayLike,
    sites: Sequence[Site],
    *,
    length_unit: _Length,
    bulk: Crystal | None = None,
    exchange: float = 0.6666666666666666,
    points: int = 600,
    first_radius_bohr: float = 1e-5,
    max_error_hartree: float = 1e-5,
    constant: Literal["mean", "mean_density"] = "mean",
    slab: Literal["bulk", "planes"] = "bulk",
    allow_overlap: bool = False,
) -> Crystal:
    """Potentials in the spheres of a crystal (three lattice vectors) or slab (two), from free atoms.

    exchange: 0 to 1.5. points: 7 to 1000000. first_radius_bohr: larger than 0 and not before the first
    radius of the tables. max_error_hartree: 1e-12 to 1, default 1e-5 Hartree.
    Rounded density tables from other programs may need about 3e-3 Hartree.

    Check the cell of `bulk` yourself, because `slab_error_hartree` and the warnings do not find every wrong
    bulk, for example not one of neutral hydrogen with a wrong distance between the layers.
    """

def phases(
    potential: Potential,
    energies: ArrayLike,
    l_max: int,
    *,
    energy_unit: _Energy,
    speed_of_light: float = 137.035999177,
    relativistic_outside: bool = True,
    tolerance: float = 1e-13,
) -> Phases:
    """Phase shifts in radian for l = 0 to l_max. The energies count from the constant between the spheres.

    energies: larger than 0. l_max: 0 to 100. speed_of_light: in atomic units, larger than the charge.
    tolerance: 1e-15 to 1e-3.
    """

def make_continuous(phases: Phases) -> tuple[Phases, float]:
    """Adds multiples of pi for continuous curves. Also returns the largest change which is left, in radian."""

class SurfaceError(ValueError):
    """There are no tables of a `Surface`. A wrong type is a TypeError instead, a value which cannot be converted
    a ValueError which is not of this class."""

    code: str
    """The reason as a word. slab_not_bulk, thin_slab and inner_error are warnings of the core which stop, with
    several of them the first one in this order. The message has all."""
    stage: str
    """input, bulk, slab, atom or phase."""
    ids: tuple[str, ...]
    """The rows which it is about, B0 is the first bulk row and O0 the first overlayer row."""
    core: int | None
    """Number of the error of the core."""
    forbidden: bool
    """The spheres overlap: the structure is not allowed, nothing went wrong."""

@final
class SurfaceTables:
    """The tables of one trial of a `Surface`."""

    def __new__(cls, _: Never) -> SurfaceTables: ...  # only made by this package
    @property
    def request(self) -> bytes:
        """The request with the positions of this trial, bytes `PSQ1` (Å, eV, Hartree)."""

    @property
    def response(self) -> bytes:
        """Bytes `PSR1`, the same as from Rust, C and WebAssembly (Å, eV, Hartree, radian)."""

    @property
    def constant_hartree(self) -> float:
        """Constant between the spheres of the bulk in Hartree."""

    @property
    def energies_hartree(self) -> NDArray[float64]:
        """Energies inside in Hartree, one more below and one above the requested ones."""

    @property
    def sites(self) -> tuple[Phases, ...]:
        """Phases in radian for each row: the bulk rows, then the overlayer rows."""

    @property
    def bulk_warnings(self) -> int:
        """Sum of the warning numbers of the core for the bulk crystal, 0 without a warning."""

    @property
    def slab_warnings(self) -> int:
        """The same sum for the slab of this trial."""

@final
class Surface:
    """One surface, ready for trials: phase shifts from the positions of its atoms."""

    def __new__(
        cls,
        *,
        a_angstrom: ArrayLike,
        bulk: Sequence[tuple[str, int, ArrayLike, float]],
        overlayer: Sequence[tuple[str, int, ArrayLike, float]],
        repeats: int,
        start_ev: float,
        step_ev: float,
        count: int,
        vr_ev: float,
        l_max: int,
        superstructure: Sequence[Sequence[int]] = ((1, 0), (0, 1)),
        constant_hartree: float | None = None,
    ) -> Surface:
        """Lengths in Å, `_ev` in eV against the vacuum, `constant_hartree` in Hartree."""

    @property
    def request(self) -> bytes:
        """The sealed request with the start positions, bytes `PSQ1` (Å, eV, Hartree)."""

    @property
    def constant_hartree(self) -> float | None:
        """Constant between the spheres of the bulk in Hartree."""

    def evaluate(self, positions_angstrom: ArrayLike) -> SurfaceTables:
        """The tables of one trial. positions_angstrom: shape (overlayer rows, 3), in Å."""
