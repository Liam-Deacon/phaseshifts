"""
Phase shifts with the library ``phaseshifts_core``, for the crystals and the files of this package.

This is the default since version 2.0. The library needs no Fortran and no other program. It calculates free atoms, the
potentials of a crystal or a slab, and the phase shifts, but it knows no files. This module gives it the models from the
input files, and writes the results in all formats of this package. pip installs the library together with this package.
On a system for which there is no library, only the functions :func:`calculate` and :func:`run` do not work.

All energies count from the constant potential between the spheres of the bulk, as in the files of version 1.
"""

import base64
import copy
import functools
import glob
import math
import os
import platform
import shutil
import sys
import sysconfig
import tempfile
import warnings
from collections import namedtuple
from importlib import metadata
from pathlib import Path

import numpy as np

from phaseshifts import model
from phaseshifts.bvh.crystal import sign_warning
from phaseshifts.conphas import HARTREE
from phaseshifts.leed import CLEEDInputValidator, Converter
from phaseshifts.utils import find_file, replace_files, same_file, work_folder, write_text

BOHR = 0.529177210544  # Angstrom, as in the library
CLUSTER_BOHR = 0.529  # Angstrom. The model has read the lengths of a cluster file with this value
EV = 27.211386245981  # one Hartree, only for the text on the screen
ATOM_MODELS = ("relativistic", "local", "exchange_only", "hartree_fock")
EXCHANGE = 2.0 / 3.0
TOLERANCE = 0.001  # rad, for the option "auto" of lmax
LEFT_OUT = 0.01  # rad. The choice of the atom model changes the phases by about as much
MAX_L = 35  # CLEED reads 255 characters of a line, and a phase has 7
MAX_L_VIPERLEED = 18
RANGE = (20.0, 600.0, 5.0)  # eV
MAX_ENERGIES = 10000
THICKNESS = 12.0  # Angstrom of the bulk below the atoms of a surface file
EMPTY = 5.0  # Angstrom between two planes of atoms. A larger distance is the empty space between two slabs
SAME_SPHERE = 0.002  # Bohr. Watson spheres with this difference change the phases of O in MgO by 0.0006 rad
EQUAL_SPHERE = 1e-6  # Bohr. The spheres of places which are equal by symmetry differ only by rounding

NEEDED = "2.0"  # the first version of the library with all of these names
_NAMES = (
    "Atom",
    "PhaseShiftError",
    "PhaseShiftWarning",
    "Potential",
    "Site",
    "configuration",
    "crystal",
    "free_atom",
    "phases",
)
NOT_INSTALLED = """\
The library phaseshifts_core is not installed. pip installs it together with phaseshifts, but only on Linux, macOS and
Windows with a 64 bit Intel or Arm processor. This is {system}. To install the library alone, type
this in the same environment. On another system it needs the compiler of Rust, https://rustup.rs:
  pip install "phaseshifts-core>=2.0,<3"
All other backends work without it. For the programs of Barbieri and Van Hove, as in version 1, type --backend bvh."""
NOT_LOADED = """\
The library phaseshifts_core is installed, but Python ({system}) cannot load it: {error}
To install it again, type this in the same environment:
  pip install --force-reinstall "phaseshifts-core>=2.0,<3"
All other backends work without it. For the programs of Barbieri and Van Hove, as in version 1, type --backend bvh."""

# texts of the library which are about a mistake that cannot happen here, or which can be said with our words
_WARNINGS = {
    2: "Two atoms are nearer than 0.74 Angstrom. Check the coordinates",
    8: "There is much empty space between the atoms. The mean potential in it is not the constant of a crystal",
    4: "The constant between the spheres is below -33 eV. The atoms are probably too close together",
    64: "The lowest layers of the slab are not like the bulk. The slab needs more layers of the bulk below its "
    "surface, or the bulk file has another structure",
    512: "The slab file has too few layers of the bulk below its surface to show if it is thick enough",
    128: None,  # only without a bulk, and the message about the thin slab says it
    256: None,  # check_model has the names of the atoms, and accepts what is only rounding
}


class LibraryNotInstalled(ImportError):
    """The library ``phaseshifts_core`` is not installed, or Python cannot load it. The text says how to get it."""


class WrongLibraryVersion(ImportError):
    """The installed library does not have all functions which are necessary here. The text says which version has."""

    status = 1  # of the command phsh


_AtomPhases = namedtuple("_AtomPhases", "name radius charge sphere phases lmax enough")


class AtomPhases(_AtomPhases):
    """
    The phase shifts of one atom type.

    Parameters
    ----------
    name : str
        The name of the type, as in the input file.
    radius : float
        The muffin-tin radius in Bohr.
    charge : float
        The charge of the ion with the usual sign, 0 for a neutral atom.
    sphere : float or None
        The radius in Bohr of the Watson sphere for the free negative ion.
    phases : numpy.ndarray
        The mean phases of both spins in rad, one row for each energy and one column for each l from 0. They can
        have jumps by pi.
    lmax : int
        The highest l for the file of this atom.
    enough : int
        The smallest highest l for this atom: all higher phases are below the tolerance at the highest energy.
    """

    __slots__ = ()


_Calculation = namedtuple("_Calculation", "energies atoms constant version atom_model exchange notes")


class Calculation(_Calculation):
    """
    The result of :func:`calculate`.

    Parameters
    ----------
    energies : numpy.ndarray
        The energies in Hartree above the constant between the spheres of the bulk.
    atoms : list of AtomPhases
        The atom types in the order of the slab, and then those which are only in the bulk.
    constant : float
        The constant between the spheres of the bulk in Hartree. The zero is the vacuum, without the dipole of the
        surface.
    version : str
        The version of the library.
    atom_model : str
        The model for the free atoms.
    exchange : float
        The exchange factor of the crystal.
    notes : list of str
        What the user should know about the calculation. Warnings are not in this list.
    """

    __slots__ = ()


@functools.lru_cache(maxsize=1)
def _wheel():
    """Pin the installed extension's wheel metadata before the first calculation."""
    if "phaseshifts_core.phaseshifts_core" in sys.modules:
        return None  # An earlier load has no verifiable build identity.
    try:
        dist = metadata.distribution("phaseshifts-core")
    except metadata.PackageNotFoundError:
        return None
    for item in dist.files or ():
        if not item.name.startswith("phaseshifts_core.") or not item.name.endswith((".so", ".pyd")):
            continue
        if item.hash and item.hash.mode == "sha256":
            digest = base64.urlsafe_b64decode(item.hash.value + "==").hex()
            return dist.version, Path(dist.locate_file(item)).resolve(), digest
    return None


def library():
    """
    Import the library.

    Returns
    -------
    tuple(module, str)
        The module ``phaseshifts_core`` and its version.

    Raises
    ------
    LibraryNotInstalled
        If it is not installed, or if Python cannot load it.
    WrongLibraryVersion
        If it does not have all functions which are necessary here.
    """
    _wheel()  # Remember the build before loading it, even if provenance is imported later.
    try:
        import phaseshifts_core
    except ImportError as error:
        system = "%s, %s %s" % (
            sysconfig.get_platform(),
            platform.python_implementation(),
            platform.python_version(),
        )
        missing = isinstance(error, ModuleNotFoundError) and error.name == "phaseshifts_core"
        text = (NOT_INSTALLED if missing else NOT_LOADED).format(system=system, error=error)
        raise LibraryNotInstalled(text) from error
    try:
        version = metadata.version("phaseshifts-core")
    except metadata.PackageNotFoundError:
        version = "of an unknown version"
    missing = [name for name in _NAMES if not hasattr(phaseshifts_core, name)]
    if missing:
        raise WrongLibraryVersion(
            "The library phaseshifts_core %s has no %s. The backend core needs version %s or a later one"
            % (version, ", ".join(missing), NEEDED)
        )
    return phaseshifts_core, version


# ---------------------------------------------------------------------------------------------------------------------
# free atoms


def _outer_shells(core, protons, charge):
    """Return the shells {(n, l): electrons} of an ion with a whole charge."""
    known = core.configuration(protons, charge)
    if known is not None:
        return {(n, l): electrons for n, l, electrons in known}
    # not in the table of the library: first the electrons with the largest n go, and of these the largest l. New
    # electrons go into the outer p shell
    shells = {(n, l): electrons for n, l, electrons in core.configuration(protons, 0)}
    if charge > 0:
        missing = charge
        for shell in sorted(shells, reverse=True):
            taken = min(missing, shells[shell])
            shells[shell] -= taken
            missing -= taken
        return {shell: electrons for shell, electrons in shells.items() if electrons}
    outer = max(n for n, _ in shells)
    shells[(outer, 1)] = shells.get((outer, 1), 0.0) - charge
    if outer < 2 or shells[(outer, 1)] > 6:
        raise ValueError("there is no usual ion with this charge")
    return shells


def _shells(core, protons, charge):
    """Return the shells of an ion for the library, or None if it knows them. A fraction is between two ions."""
    whole = int(math.floor(charge + 1e-9))
    part = charge - whole
    if abs(part) < 1e-9 and core.configuration(protons, whole) is not None:
        return None
    lower = _outer_shells(core, protons, whole)
    if part > 1e-9:
        upper = _outer_shells(core, protons, whole + 1)
        for shell in set(lower) | set(upper):
            lower[shell] = (1 - part) * lower.get(shell, 0.0) + part * upper.get(shell, 0.0)
    return [(n, l, electrons) for (n, l), electrons in sorted(lower.items()) if electrons > 0]


def _free_atom(core, symbol, protons, charge, atom_model, sphere):
    """Return the free atom or ion for the potential of the crystal. A negative ion needs the radius of its sphere."""
    try:
        if not charge:
            return core.free_atom(protons, model=atom_model).atom()
        if charge >= protons:
            raise ValueError("it has no electrons")
        options = {"sphere_bohr": (-charge, sphere)} if charge < 0 else {}
        shells = _shells(core, protons, charge)
        return core.free_atom(protons, charge, shells, model=atom_model, **options).atom()
    except ValueError as error:
        raise ValueError(
            "The free %s %s%s has no result with the atom model %s: %s"
            % ("ion" if charge else "atom", symbol, " %+g" % charge if charge else "", atom_model, error)
        ) from error


def _potential_of_ions(cell, places, charges):
    """Return the electrostatic potential of all other ions at each atom of a crystal, in Hartree for a unit charge."""
    cell, charges = np.asarray(cell, dtype=float), np.asarray(charges, dtype=float)
    parts = np.dot(places, np.linalg.inv(cell)) % 1  # each atom can be given in any cell
    volume = abs(np.linalg.det(cell))
    # the method of Ewald. The result does not depend on this width, only the time for the two sums
    width = 1.4 * math.sqrt(math.pi) * (len(parts) / volume**2) ** (1 / 6.0)

    def lattice(vectors, reach):
        size = [int(math.ceil(reach * length + 0.5)) for length in np.linalg.norm(np.linalg.inv(vectors), axis=0)]
        grid = np.stack(np.meshgrid(*[np.arange(-n, n + 1) for n in size], indexing="ij"), axis=-1)
        return np.dot(grid.reshape(-1, 3), vectors)

    moves = lattice(cell, 5 / width)
    waves = lattice(2 * math.pi * np.linalg.inv(cell).T, 10 * width)
    squares = (waves**2).sum(axis=1)
    inside = (squares > 1e-12) & (squares < (10 * width) ** 2)
    waves, squares = waves[inside], squares[inside]
    turns = np.exp(1j * np.dot(np.dot(parts, cell), waves.T))
    weights = 4 * math.pi / volume * np.exp(-squares / 4 / width**2) / squares * np.dot(charges, turns)
    result = np.dot(turns.conj(), weights).real - 2 * width / math.sqrt(math.pi) * charges
    for atom, part in enumerate(parts):
        nearest = parts - part
        places = np.dot(nearest - np.rint(nearest), cell)
        for move in moves:
            distances = np.linalg.norm(places + move, axis=1)
            near = (distances > 1e-6) & (distances < 5 / width)
            if near.any():
                values = [math.erfc(width * distance) / distance for distance in distances[near]]
                result[atom] += np.dot(charges[near], values)
    return result


def _potential_in_a_slab(plane, places, charges, height):
    """
    Return the potential of all other ions at each atom of a slab, with the zero of the crystal below its surface.

    The slab is repeated only along the two vectors `plane`. In a crystal the zero is the mean potential. So it is here
    the mean one in the middle of the slab, over the `height` of one cell of the crystal.
    """
    normal = np.cross(*plane)
    area = np.linalg.norm(normal)
    normal /= area
    heights = np.dot(places, normal)
    low, high = heights.min(), heights.max()
    size = high - low + 2 * max(np.linalg.norm(plane, axis=1).max(), EMPTY / BOHR)
    result = _potential_of_ions([*plane, size * normal], places, charges)
    # remove the copies above and below. They are so far away that only the mean charge of each plane has an effect
    result -= 2 * math.pi / area / size * np.dot((heights[:, None] - heights) ** 2, charges)
    # the potential of a charged plane is proportional to the distance from it. These are the mean distances
    start, stop = (low + high - height) / 2, (low + high + height) / 2
    distances = np.abs(heights - (low + high) / 2)
    inside = (heights > start) & (heights < stop)
    distances[inside] = ((heights[inside] - start) ** 2 + (stop - heights[inside]) ** 2) / 2 / height
    return result + 2 * math.pi / area * np.dot(distances, charges)


class _Kinds:
    """
    The free atoms of the bulk and of the slab.

    The library compares both by the numbers of their atoms, so there is one list. Positive ions and neutral atoms are
    free atoms. The electrons of a negative ion are held by a Watson sphere, a charged shell with the opposite charge of
    the ion. Its potential inside is the one of all other ions of the crystal at this place. So there is one free ion
    for all places with the same potential, and not only one for each element.
    """

    def __init__(self, core, atom_model, bohr):
        self.core, self.atom_model, self.bohr = core, atom_model, bohr
        self.keys, self.atoms, self.spheres = [], [], []

    def _radii(self, mtz_model, height, count):
        """Return the radius of the sphere for each atom, 0 for an atom without one."""
        atoms = mtz_model.atoms
        if not any(atom.valence < 0 for atom in atoms[:count]):
            return [0.0] * len(atoms[:count])
        cell = np.array(mtz_model.unitcell.basis, dtype=float) / self.bohr
        places = np.array([atom.coordinates for atom in atoms], dtype=float) / self.bohr
        charges = [float(atom.valence) for atom in atoms]
        if height is None:
            potentials = _potential_of_ions(cell, places, charges)
        else:
            potentials = _potential_in_a_slab(cell[:2], places, charges, height / self.bohr)
        for atom, potential in zip(atoms[:count], potentials):
            if atom.valence < 0 and potential <= 0:
                raise ValueError(
                    "The negative ion '%s' is at a place where the other ions repel electrons, so no crystal holds "
                    "it there. Check the charges, or use neutral atoms" % atom.tag
                )
        return [-atom.valence / v if atom.valence < 0 else 0.0 for atom, v in zip(atoms[:count], potentials)]

    def numbers(self, mtz_model, height=None, count=None):
        """
        Return the number of the free atom for each atom of a model, or for the first `count` ones.

        A slab needs the `height` of the cell of its bulk, see :func:`_potential_in_a_slab`.
        """
        radii = self._radii(mtz_model, height, count)
        keys = [(int(atom.Z), float(atom.valence)) for atom in mtz_model.atoms[:count]]
        numbers = [self._known(key, radius) for key, radius in zip(keys, radii)]
        for key in dict.fromkeys(keys):
            new = [i for i, number in enumerate(numbers) if number is None and keys[i] == key]
            groups = []
            for i in sorted(new, key=lambda i: radii[i]):
                if (
                    not groups
                    or radii[i] - radii[groups[-1][0]] > SAME_SPHERE
                    and radii[i] - radii[groups[-1][-1]] > EQUAL_SPHERE
                ):
                    groups.append([])
                groups[-1].append(i)
            for group in groups:
                sphere = (radii[group[0]] + radii[group[-1]]) / 2 or None
                symbol = mtz_model.atoms[group[0]].element.symbol
                self.atoms.append(_free_atom(self.core, symbol, *key, self.atom_model, sphere))
                self.spheres.append(sphere)
                self.keys.append(key)
                for i in group:
                    numbers[i] = len(self.atoms) - 1
        return numbers

    def _known(self, key, radius):
        """Return the number of a free atom which is there already, or None."""
        for number, sphere in enumerate(self.spheres):
            if self.keys[number] == key and abs((sphere or 0.0) - radius) <= SAME_SPHERE:
                return number
        return None


# ---------------------------------------------------------------------------------------------------------------------
# the crystal


def _with_neutral_cell(models):
    """
    Return copies of the models of the bulk and of the slab in which charges with rounded numbers have the sum zero.

    Files have charges such as 2.6667. The negative charges are changed. If both models need the same change, an ion of
    the bulk stays the same ion in the slab.
    """
    factor = 1.0
    models = [copy.deepcopy(mtz_model) for mtz_model in models]
    for name, mtz_model in zip(("bulk", "slab"), models):
        total = sum(atom.valence for atom in mtz_model.atoms)
        if abs(total) > 5e-5 * len(mtz_model.atoms) + 1e-9:
            raise ValueError(
                "The charges of the ions in the %s have the sum %+.4f. It must be zero. Correct the charges, or use "
                "neutral atoms (without charges)" % (name, total)
            )
        negative = sum(atom.valence for atom in mtz_model.atoms if atom.valence < 0)
        if negative and abs(1 - total / negative - factor) > 1e-10:
            factor = 1 - total / negative
        for atom in mtz_model.atoms:
            if atom.valence < 0:
                atom.valence *= factor
    return models


def _add_bulk(bulk, slab, first, count):
    """
    Return the slab with layers of the bulk below it. The surface of both files is at the same place, as in CLEED.

    The cell of the bulk is repeated `count` times from the number `first` along its third vector, which points into
    the crystal, and in all places of the surface cell.
    """
    cell, surface = np.array(bulk.unitcell.basis, dtype=float), np.array(slab.unitcell.basis, dtype=float)[:2]
    down = cell[2] if cell[2][2] < 0 else -cell[2]
    numbers = np.dot(surface[:, :2], np.linalg.inv(cell[:2, :2]))
    matrix = np.rint(numbers)
    area = int(round(abs(np.linalg.det(matrix))))
    if np.abs(numbers - matrix).max() > 0.01 or not area:
        raise ValueError("The surface cell of the slab is not a multiple of the one of the bulk")
    size = int(np.abs(matrix).sum())
    moves = np.array([(i, j) for i in range(-size, size + 1) for j in range(-size, size + 1)])
    inside = np.dot(moves, np.linalg.inv(matrix))
    moves = moves[((inside > -1e-6) & (inside < 1 - 1e-6)).all(axis=1)]
    result = copy.deepcopy(slab)
    for repeat in range(first, first + count):
        for move in moves:
            for atom in copy.deepcopy(bulk.atoms):
                place = np.array(atom.coordinates, dtype=float) + repeat * down + np.dot(move, cell[:2])
                atom.set_coordinates(place.tolist())
                result.atoms.append(atom)
    heights = [atom.coordinates[2] for atom in result.atoms]
    vectors = surface.tolist() + [[0.0, 0.0, max(heights) - min(heights) + 10.0]]
    result.set_unitcell(model.Unitcell(slab.unitcell.a, vectors[2][2], vectors))
    return result


def _planes(mtz_model):
    """Return the heights of the atoms in the cell, the height of the cell, and the distances to the next atom above."""
    cell = np.array(mtz_model.unitcell.basis, dtype=float)
    normal = np.cross(cell[0], cell[1])
    normal /= np.linalg.norm(normal)
    height = abs(np.dot(cell[2], normal))
    places = np.array([atom.coordinates for atom in mtz_model.atoms], dtype=float)
    heights = np.sort(np.dot(places, normal) % height)
    return heights, height, np.diff(np.append(heights, heights[0] + height))


def _join_slab(slab):
    """
    Move the atoms so that no slab goes through the border of the cell. Return False if there is no empty space.

    Then the file has a crystal which is repeated in all three directions.
    """
    heights, height, distances = _planes(slab)
    if distances.max() <= EMPTY:
        return False
    cell = np.array(slab.unitcell.basis, dtype=float)
    normal = np.cross(cell[0], cell[1])
    normal /= np.linalg.norm(normal)
    up = cell[2] * np.sign(np.dot(cell[2], normal))
    places = np.array([atom.coordinates for atom in slab.atoms], dtype=float)
    start = heights[(int(np.argmax(distances)) + 1) % len(heights)] - 1e-3
    places -= np.outer(np.floor((np.dot(places, normal) - start) / height), up)
    for atom, place in zip(slab.atoms, places):
        atom.set_coordinates(place.tolist())
    return True


class _Solid:
    """The potentials of one model from the library, relative to the constant of the bulk."""

    def __init__(self, core, mtz_model, numbers, result, shift=0.0, given=None):
        self.core, self.model, self.result, self.shift = core, mtz_model, result, shift
        self.numbers = numbers  # of the free atoms, for each atom of the model
        self.given = len(mtz_model.atoms) if given is None else given  # atoms of the file, these are the first ones

    def potential(self, index):
        """Return the potential of an atom for the function ``phases`` of the library."""
        if not self.shift:
            return self.result.potential(index)
        curves = self.result.curves(index)
        return self.core.Potential(
            curves.r_bohr,
            curves.v_hartree + self.shift,
            curves.r_bohr[-1],
            charge=self.model.atoms[index].Z,
            length_unit="bohr",
            energy_unit="hartree",
        )


def _crystal(core, kinds, mtz_model, numbers, vectors=3, **options):
    """Call the function ``crystal`` of the library for a model and the numbers of its free atoms. Return its result."""
    bohr = kinds.bohr
    sites = [
        core.Site(np.array(atom.coordinates, dtype=float) / bohr, number, atom.radius / bohr)
        for atom, number in zip(mtz_model.atoms, numbers)
    ]
    cell = np.array(mtz_model.unitcell.basis, dtype=float)[:vectors] / bohr
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", core.PhaseShiftWarning)  # all of them are in the result
            return core.crystal(kinds.atoms, cell, sites, length_unit="bohr", allow_overlap=True, **options)
    except core.PhaseShiftError as error:
        if error.code in (21, 22, 23):  # the numbers of the other errors are not those of sites
            error.names = " (%s)" % ", ".join("%i is '%s'" % (i, mtz_model.atoms[i].tag) for i in error.which)
        if error.code == 25:
            raise ValueError(
                "The slab has a dipole. The potentials on both sides differ by %.1f eV, and this is not possible with "
                "the library. It happens with ions at polar surfaces, or if their places are wrong. Neutral atoms "
                "have no dipole" % (abs(error.value) * EV)
            ) from error
        raise


def _give_warnings(result, name, without=()):
    for code, text in result.warnings.items():
        text = _WARNINGS.get(code, text)
        if code == 32:
            text = (
                "The surface has a dipole. The potential above the slab is %.2f eV higher than below it for an "
                "electron. The energies still count from the constant of the bulk"
                % (result.summary.dipole_hartree * EV)
            )
        if text and code not in without:
            warnings.warn("%s: %s" % (name, text), stacklevel=3)


def _content(mtz_model):
    """Return the numbers of a model, to find out if two files have the same crystal."""
    atoms = [(atom.Z, atom.valence, atom.radius, list(atom.coordinates)) for atom in mtz_model.atoms]
    return np.array(mtz_model.unitcell.basis).tolist(), atoms


def _slab(core, kinds, inside, slab, repeats, exchange, notes):
    """
    Return the potentials of the slab, for the ones in the bulk (`inside`).

    `repeats` is the number of the first cell of the bulk below the atoms of the file, or None if the file has the whole
    slab.
    """
    bulk, constant = inside.model, inside.result.summary.constant_hartree
    ions = any(atom.valence for atom in slab.atoms)
    if not slab.atoms or repeats is None and _content(slab) == _content(bulk):
        return _Solid(core, slab, inside.numbers, inside.result)
    if repeats is None and not _join_slab(slab):
        notes.append(
            "The slab file has no empty space of more than %g Angstroms, so it is calculated as a crystal which is "
            "repeated in all three directions" % EMPTY
        )
        model._check_model(slab, "the slab")
        numbers = kinds.numbers(slab)
        result = _crystal(core, kinds, slab, numbers, exchange=exchange)
        shift = result.summary.constant_hartree - constant
        if ions and abs(shift) > 1e-4:
            raise ValueError(
                "The slab file is a crystal of ions which is not the one of the bulk file. Their potentials have no "
                "common zero. Add empty space (10 Angstroms) above the slab"
            )
        _give_warnings(result, "Slab")
        return _Solid(core, slab, numbers, result, shift if abs(shift) > 1e-9 else 0.0)

    whole, given = slab, len(slab.atoms)
    if repeats is not None:
        count = max(3, int(math.ceil(THICKNESS / abs(np.array(bulk.unitcell.basis)[2][2]))))
        whole = _add_bulk(bulk, slab, repeats, count)
    model._check_model(whole, "the slab")
    numbers = kinds.numbers(whole, _planes(bulk)[1], given)
    options = {"exchange": exchange, "bulk": inside.result}

    def with_bulk():
        """Return the numbers of all atoms. Those which are added are atoms of the bulk, in the order of its file."""
        return numbers + inside.numbers * ((len(whole.atoms) - given) // len(bulk.atoms))

    try:
        result = _crystal(core, kinds, whole, with_bulk(), 2, **options)
        while repeats is not None and 64 in result.warnings and count < 24:
            count *= 2
            whole = _add_bulk(bulk, slab, repeats, count)
            result = _crystal(core, kinds, whole, with_bulk(), 2, **options)
    except core.PhaseShiftError as error:
        if error.code != 26 or ions:
            raise
        # Each atom has the potential from the densities around it. For neutral atoms its zero is the vacuum, in the
        # bulk and in the slab, so the constant of the bulk can be used here too
        result = _crystal(core, kinds, whole, with_bulk(), 2, exchange=exchange, slab="planes")
        shift = result.summary.constant_hartree - constant
        warnings.warn(
            "The slab file has fewer than two layers of the bulk below its surface. So its lowest atoms have the "
            "potential of atoms beside an empty space, as with the backend bvh. Add layers of the bulk",
            stacklevel=2,
        )
        _give_warnings(result, "Slab", without=(8,))  # the constant is not used
        return _Solid(core, whole, with_bulk(), result, shift, given)
    if repeats is not None:
        notes.append("%i atoms of the bulk are below the %i atoms of the slab file" % (len(whole.atoms) - given, given))
    _give_warnings(result, "Slab")
    return _Solid(core, whole, with_bulk(), result, given=given)


# ---------------------------------------------------------------------------------------------------------------------
# phases


def _without_turns(phases):
    """Return the absolute values of phases without multiples of pi."""
    return np.abs(phases - np.pi * np.rint(phases / np.pi))


def _left_out(core, potential, radius, energy):
    """Return for each l the largest phase above it at one energy. The last one is 0."""
    highest = min(100, int(math.sqrt(2 * energy) * radius) + 15)  # the wave with this l is too far away
    sizes = _without_turns(core.phases(potential, [energy], highest, energy_unit="hartree").mean_rad[0])
    return np.append(np.maximum.accumulate(sizes[::-1])[::-1][1:], 0.0)


def _value(left_out, l):
    return left_out[l] if l < len(left_out) else 0.0


class _HighestL:
    """The highest l for each atom type. An atom can have its own one in the input file."""

    def __init__(self, core, potentials, radii, energies, tolerance):
        self.core, self.potentials, self.radii = core, potentials, radii
        self.energies, self.tolerance = energies, tolerance
        self.left_out = {name: _left_out(core, potentials[name], radii[name], energies[-1]) for name in potentials}
        self.enough = {name: max(1, int(np.argmax(sizes < tolerance))) for name, sizes in self.left_out.items()}

    def choose(self, lmax, own, limit, notes):
        """Return {name: highest l}, and tell the user how it was chosen or what is left out."""
        automatic = [self.enough[name] for name in self.enough if name not in own]
        if lmax == "auto" and automatic:
            lmax = min(limit, max(automatic))
            if lmax == max(automatic):
                needs = ", ".join("%s needs %i" % item for item in self.enough.items() if item[0] not in own)
                text = "lmax is %i. At %.0f eV all higher phases are below %g rad (%s)"
                notes.append(text % (lmax, self.energies[-1] * HARTREE, self.tolerance, needs))
        else:
            limit = None
        chosen = {name: own.get(name, lmax) for name in self.enough}
        short = [name for name in chosen if chosen[name] < self.enough[name]]
        if short:
            name = max(short, key=lambda name: _value(self.left_out[name], chosen[name]))
            text, size = self._left_out_text(name, chosen[name], None if name in own else limit)
            if size > LEFT_OUT or limit:
                warnings.warn(text, stacklevel=3)
            else:
                notes.append(text)
        return chosen

    def _left_out_text(self, name, lmax, limit):
        """Return a text about the phases above lmax, and the largest one. `limit` is the one of the LEED program."""
        size, last = _value(self.left_out[name], lmax), self.energies[-1] * HARTREE
        if limit:
            text = "The tolerance of %g rad is not reached. %s at most l = %i, and '%s' needs l = %i" % (
                self.tolerance,
                {MAX_L: "CLEED reads", MAX_L_VIPERLEED: "ViPErLEED reads"}.get(limit, "The limit is"),
                limit,
                name,
                self.enough[name],
            )
            text += ". This leaves out phases of up to %.4f rad at %.0f eV" % (size, last)
        else:
            text = "lmax %i is too small for '%s'. It leaves out phases of up to %.4f rad at %.0f eV" % (
                lmax,
                name,
                size,
                last,
            )
            text += ". For %g rad it must be %i" % (self.tolerance, self.enough[name])
        for energy in self.energies[::-1]:
            if _value(_left_out(self.core, self.potentials[name], self.radii[name], energy), lmax) < self.tolerance:
                text += ". Up to %.0f eV %i is enough" % (energy * HARTREE, lmax)
                break
        return text, size


def _compare_names(core, solids, with_bulk, atoms, tables, energies, notes):
    """Tell the user if atoms with one name have different phases, because only the first one is in the file."""
    few = np.unique(np.linspace(0, len(energies) - 1, 12).astype(int))
    for solid, first, atom in atoms:
        # both files are for one LEED calculation of CLEED. In two cluster files a name can have two meanings
        others = [
            (other, i)
            for other in (solids["slab"], solids["bulk"])
            for i, twin in enumerate(other.model.atoms[: other.given])
            if (with_bulk and twin.tag == atom.tag if other is solids["bulk"] else twin == atom)
        ]
        table, largest = tables[atom.tag][few], 0.0
        known = {(solids[solid], solids[solid].result.spheres[first].same_as)}
        for other, i in others:
            same = (other, other.result.spheres[i].same_as)  # it has the same neighbours
            if same not in known:
                known.add(same)
                phases = core.phases(other.potential(i), energies[few], table.shape[1] - 1, energy_unit="hartree")
                largest = max(largest, _without_turns(phases.mean_rad - table).max())
        if largest > LEFT_OUT:
            notes.append(
                "Atoms with the name '%s' have different neighbours. The file has the phases of the first one. Those "
                "of the others differ by up to %.3f rad. To have both, give them different names" % (atom.tag, largest)
            )


def _check_options(atom_model, lmax, tolerance, exchange):
    if atom_model not in ATOM_MODELS:
        raise ValueError("The atom model '%s' is not known. Possible are %s" % (atom_model, ", ".join(ATOM_MODELS)))
    if lmax != "auto" and not (isinstance(lmax, int) and 1 <= lmax <= MAX_L):
        raise ValueError("lmax must be 'auto' or a whole number from 1 to %i, not %s" % (MAX_L, lmax))
    if not 0 < tolerance < 1:
        raise ValueError("The tolerance for lmax must be between 0 and 1 rad, not %s" % tolerance)
    if not 0 <= exchange <= 1.5:  # also not true for NaN
        raise ValueError("The exchange factor must be a number from 0 to 1.5, not %s" % exchange)


def _exchange(models, exchange, notes):
    """Return the exchange factor: the option, or the number in the files, or the default."""
    given = sorted({mtz_model.exchange for mtz_model in models if mtz_model.exchange_given})
    if exchange is None:
        if len(given) > 1:
            raise ValueError(
                "The bulk file and the slab file have the exchange factors %g and %g. Both need the same one"
                % tuple(given)
            )
        exchange = given[0] if given else EXCHANGE
    if given and given != [exchange]:
        notes.append(
            "The exchange factor is %g from the option, not %s from the input files"
            % (exchange, " and ".join("%g" % number for number in given))
        )
    return float(exchange)


def _types(bulk, slab, first_repeat):
    """Return the atom types as ("slab" or "bulk", number of the first atom, atom)."""
    atoms = [("slab", slab.atoms.index(atom), atom) for atom in slab.unique_atoms]
    if first_repeat is not None:  # a LEED program puts the slab on this bulk, and needs the phases of both
        names = {atom.tag for atom in slab.atoms}
        atoms += [("bulk", bulk.atoms.index(atom), atom) for atom in bulk.unique_atoms if atom.tag not in names]
    return atoms


def calculate(
    bulk,
    slab,
    energies,
    lmax="auto",
    atom_model="relativistic",
    exchange=None,
    tolerance=TOLERANCE,
    first_repeat=None,
    bohr=BOHR,
    limit=MAX_L,
):
    """
    Calculate the phase shifts of a crystal and its surface with the library ``phaseshifts_core``.

    Parameters
    ----------
    bulk, slab : phaseshifts.model.MTZ_model
        The crystal and the slab, for example from :meth:`phaseshifts.leed.Converter.import_CLEED`. The slab has more
        than 5 Angstroms of empty space above it in its cell. Without it the slab is a crystal too.
    energies : array_like
        The energies in Hartree above the constant between the spheres of the bulk. They must increase.
    lmax : int or str
        The highest l. With "auto" it is the smallest one for which all higher phases are below the tolerance, at the
        highest energy and for all atoms. The attribute ``lmax`` of an atom goes before it.
    atom_model : str
        The model for the free atoms: "relativistic", "local", "exchange_only" or "hartree_fock", see the function
        ``free_atom`` of the library.
    exchange : float, optional
        The factor of the exchange potential in the crystal. By default it is the one of the models, if their files have
        one, and otherwise 2/3.
    tolerance : float
        The largest phase in rad which "auto" leaves out.
    first_repeat : int, optional
        Put cells of the bulk below the slab, from this one on, as CLEED does. 0 is for a slab without the atoms of the
        bulk file, and 1 if the slab already has them once. By default the slab is complete.
    bohr : float
        The length of one Bohr in the unit of the models (default: in Angstroms).
    limit : int
        The largest lmax which "auto" can choose.

    Returns
    -------
    Calculation
        The phases, and what is necessary to repeat the calculation.

    Raises
    ------
    LibraryNotInstalled
        If the library is not installed.
    ValueError
        If the input is wrong or a calculation has no result.
    """
    core, version = library()
    notes = []
    exchange = _exchange((bulk, slab), exchange, notes)
    _check_options(atom_model, lmax, tolerance, exchange)
    energies = np.array(energies, dtype=float)
    bulk, slab = _with_neutral_cell((bulk, slab))
    for mtz_model in (bulk, slab):
        mtz_model.label_types()
    kinds = _Kinds(core, atom_model, bohr)
    try:
        model._check_model(bulk, "the bulk")
        distance = _planes(bulk)[2].max()
        if distance > EMPTY:
            raise ValueError(
                "The bulk has %.1f Angstroms of empty space, so it is a slab. The zero of the energy comes from the "
                "bulk. Give the crystal without a surface there" % distance
            )
        numbers = kinds.numbers(bulk)
        result = _crystal(core, kinds, bulk, numbers, exchange=exchange)
        _give_warnings(result, "Bulk")
        solids = {"bulk": _Solid(core, bulk, numbers, result)}
        solids["slab"] = _slab(core, kinds, solids["bulk"], slab, first_repeat, exchange, notes)
        atoms = _types(bulk, slab, first_repeat)
        potentials = {atom.tag: solids[solid].potential(i) for solid, i, atom in atoms}
        radii = {atom.tag: atom.radius / bohr for _, _, atom in atoms}
        own = {atom.tag: atom.lmax for _, _, atom in atoms if getattr(atom, "lmax", None)}
        if own and max(own.values()) > limit:
            raise ValueError("An atom has lmax %i in the input. It can be at most %i" % (max(own.values()), limit))
        highest = _HighestL(core, potentials, radii, energies, tolerance)
        chosen = highest.choose(lmax, own, limit, notes)
        tables = {
            name: core.phases(potential, energies, max(chosen.values()), energy_unit="hartree").mean_rad
            for name, potential in potentials.items()
        }
        _compare_names(core, solids, first_repeat is not None, atoms, tables, energies, notes)
    except core.PhaseShiftError as error:
        raise ValueError("%s%s" % (error, getattr(error, "names", ""))) from error
    phases = []
    for solid, i, atom in atoms:
        sphere, name = kinds.spheres[solids[solid].numbers[i]], atom.tag
        phases.append(
            AtomPhases(name, radii[name], atom.valence, sphere, tables[name], chosen[name], highest.enough[name])
        )
    return Calculation(energies, phases, result.summary.constant_hartree, version, atom_model, exchange, notes)


# ---------------------------------------------------------------------------------------------------------------------
# files


def energy_grid(start, stop, step):
    """
    Return the energies of a phase shift file.

    The file has the energies in Hartree with four decimals. The phases are calculated for these rounded numbers.

    Parameters
    ----------
    start, stop, step : float
        The first and the last energy and the step in eV. As in all phase files of this package, one Hartree is
        27.21 eV here.

    Returns
    -------
    numpy.ndarray
        The energies in Hartree.

    Raises
    ------
    ValueError
        If the range is empty, the step is below 0.003 eV, or there are more than 10000 energies.
    """
    if not (0 < start <= stop < float("inf") and 0.003 <= step < float("inf")):  # also not true for NaN
        raise ValueError(
            "The energy range %g to %g eV in steps of %g eV is not possible. The start must be above zero, the step at "
            "least 0.003 eV, and the stop must not be below the start" % (start, stop, step)
        )
    count = int((stop - start) / step + 0.5) + 1  # as in the programs of version 1
    if count > MAX_ENERGIES:
        raise ValueError("The energy range has %i energies, the maximum is %i" % (count, MAX_ENERGIES))
    energies = np.round((start + step * np.arange(count)) / HARTREE, 4)
    if energies[0] <= 0:
        raise ValueError("The first energy is too small, it must be at least 0.003 eV")
    return energies


def _check_only_old(bulk_file, bulk, slab_file, slab, notes):
    """Raise a ValueError for settings of an input file which only the old programs know."""
    for name, mtz_model in ((bulk_file, bulk), (slab_file, slab)):
        nform = getattr(mtz_model, "nform", 2)
        if nform != 2:
            raise ValueError(
                "'%s' asks with nform %s for the program %s. Only the backend bvh has it, so type --backend bvh. The "
                "backend core solves the Dirac equation, as with nform 2"
                % (name, nform, ["phsh_cav", "phsh_wil"][nform])
            )
        if mtz_model.nh != 10:
            notes.append("nh %i in '%s' is not used. The library finds its own precision" % (mtz_model.nh, name))
    if CLEEDInputValidator.is_cleed_file(slab_file):
        heights = [atom.coordinates[2] for atom in slab.atoms]
        if abs(slab.unitcell.basis[2][2] - (max(heights) - min(heights) + 10.0)) > 1e-6:
            raise ValueError(
                "'%s' has a distance of the slabs (phs: c). The backend core calculates one slab without copies above "
                "it, so remove this number, or type --backend bvh" % slab_file
            )


def _read(bulk_file, slab_file, structured_input, verbose):
    """
    Return the models of the bulk and of the slab, the length of one Bohr in them, and the first repeat.

    The last value is a dictionary with the other entries of a structured file.
    """
    from phaseshifts.phsh import Wrapper

    if structured_input:
        bulk, slab, found = Converter.import_cleedpy_input(structured_input)
        # the reader has put the atoms of the bulk behind the ones of the surface. Without them it is as with CLEED
        area = [abs(np.linalg.det(np.array(mtz_model.unitcell.basis)[:2, :2])) for mtz_model in (slab, bulk)]
        slab.atoms = slab.atoms[: len(slab.atoms) - int(round(area[0] / area[1])) * len(bulk.atoms)]
        for atom in bulk.atoms + slab.atoms:
            atom.tag = str(atom.tag).split()[0]  # as in the cluster file of the other backends
            atom.lmax = model.lmax_from_tag(atom.tag)  # the global one is the default of the option
        return bulk, slab, BOHR, 0, found
    files = [find_file(bulk_file), find_file(slab_file)]
    cleed = [CLEEDInputValidator.is_cleed_file(name) for name in files]
    if cleed[0] != cleed[1]:
        raise ValueError(
            "'%s' and '%s' must both be files of CLEED or both cluster files. Only --backend bvh takes one of each"
            % tuple(files)
        )
    bulk, slab = Wrapper._read_models(files, verbose)
    if not cleed[0]:
        _check_signs(files, (bulk, slab))
    return bulk, slab, BOHR if cleed[0] else CLUSTER_BOHR, 0 if cleed[0] else None, {}


def _check_signs(files, models):
    """Give a warning if the charges in cluster files can have the wrong sign. The backend bvh gives its own one."""
    not_sure = {}
    for name, mtz_model in zip(files, models):
        with open(name, encoding="latin-1") as stream:
            for message in sign_warning(stream.read(), [atom.valence for atom in mtz_model.atoms]):
                not_sure.setdefault(message, {})[name] = True  # one warning for both files
    for message, names in not_sure.items():
        warnings.warn("%s: %s" % (", ".join("'%s'" % name for name in names), message), stacklevel=4)


def _settings(result, *atoms):
    """Return a text for the first line of a file."""
    parts = ["phaseshifts_core " + result.version, "atom " + result.atom_model, "exchange %.4f" % result.exchange]
    for atom in atoms:
        parts.append(("%s " % atom.name if len(atoms) > 1 else "") + "radius %.4f Bohr" % atom.radius)
        if atom.charge:
            parts[-1] += " charge %+g" % atom.charge
        if atom.sphere:
            parts[-1] += " Watson sphere %.3f Bohr" % atom.sphere
    return "(%s)" % ", ".join(parts)


def _write_table(filename, name, settings, energies, phases):
    """
    Write the phases of one atom in the format which :class:`phaseshifts.conphas.Conphas` reads.

    The settings are in the title, so they are also in a file which somebody makes from this table later.
    """
    step = energies[1] - energies[0] if len(energies) > 1 else 0.0
    lines = [
        "RELATIVISTIC PHASE SHIFTS %s FOR %s" % (settings, name),
        "%.4f %.4f %i %i" % (energies[0] * HARTREE, step * HARTREE, len(energies), phases.shape[1] - 1),
    ]
    for energy, row in zip(energies, phases):
        lines.append(" ".join(["%.6f" % (energy * HARTREE)] + ["%.6f" % phase for phase in row]))
    write_text(filename, "\n".join(lines) + "\n", encoding="utf-8")


def run(
    bulk_file,
    slab_file,
    tmp_dir=None,
    structured_input=None,
    lmax=None,
    atom_model="relativistic",
    exchange=None,
    tolerance=TOLERANCE,
    **kwargs,
):
    """
    Calculate the phase shifts for two input files, and write them in one of the formats of this package.

    Parameters
    ----------
    bulk_file, slab_file : str
        Two files of CLEED, or two cluster files.
    tmp_dir : str, optional
        The folder for the intermediate files. They stay there. Without it they are deleted at the end.
    structured_input : str, optional
        A file of cleedpy (YAML or JSON) in place of the two files.
    lmax : int or str, optional
        The highest l or "auto", see :func:`calculate`. By default it is the ``maximum_angular_momentum`` of a
        structured file, and "auto" without one.
    atom_model : str
        The model for the free atoms, see :func:`calculate`.
    exchange : float, optional
        The exchange factor (default: the one in the files, or 2/3).
    tolerance : float
        The largest phase in rad which "auto" leaves out.
    **kwargs : dict, optional
        The options ``format``, ``range``, ``store`` and ``verbose`` of
        :meth:`phaseshifts.phsh.Wrapper.autogen_from_input`. Without a range the energies come from the
        ``energy_range`` of a structured file, or are 20 to 600 eV in steps of 5 eV.

    Returns
    -------
    list of str
        The names of the phase shift files.

    Raises
    ------
    LibraryNotInstalled
        If the library is not installed.
    WrongLibraryVersion
        If the library does not have all functions which are necessary here.
    ValueError
        If the input is wrong or a calculation has no result.
    OSError
        If a file cannot be read or written.
    """
    from phaseshifts.phsh import VIPERLEED_FILE, Wrapper, _phase_shift_range

    library()
    # all options are checked before a file is read
    formatting = Wrapper._resolve_output_format(kwargs)
    viperleed = formatting in ("viper", "viperleed")
    _check_options(atom_model, "auto" if lmax is None else lmax, tolerance, EXCHANGE if exchange is None else exchange)
    if viperleed and lmax not in (None, "auto") and lmax > MAX_L_VIPERLEED:
        raise ValueError("lmax can be at most %i for ViPErLEED, not %i" % (MAX_L_VIPERLEED, lmax))
    energy_range = kwargs.get("range")
    energies = energy_grid(*(energy_range or RANGE))

    bulk, slab, bohr, first_repeat, found = _read(bulk_file, slab_file, structured_input, kwargs.get("verbose"))
    if lmax is None:
        lmax = found.get("maximum_angular_momentum") or "auto"
    if found.get("energy_range") and not energy_range:
        energy_range = _phase_shift_range(found["energy_range"], found.get("optical_potential"), RANGE)
        print("Energy range from '%s': %s eV" % (structured_input, energy_range))
        energies = energy_grid(*energy_range)
    for mtz_model in (bulk, slab):
        mtz_model.label_types()
    inputs = [structured_input] if structured_input else [find_file(bulk_file), find_file(slab_file)]
    notes = []
    if not structured_input:
        _check_only_old(inputs[0], bulk, inputs[1], slab, notes)

    if tmp_dir and glob.glob(os.path.join(glob.escape(tmp_dir), "at_*.i")):
        notes.append(
            "The densities at_*.i in '%s' are not used. The library calculates the atoms. Only the backend bvh uses "
            "these files" % tmp_dir
        )

    with work_folder(tmp_dir) as folder:
        names = [atom.tag for _, _, atom in _types(bulk, slab, first_repeat)]
        files = [name + (".cur" if formatting == "curve" else ".phs") for name in names]
        files += [VIPERLEED_FILE] if viperleed else []
        destination = Wrapper._resolve_copy_destination(formatting, kwargs)
        # the tables come first, and the results are in both folders
        outputs = [os.path.join(folder, name) for atom in names for name in (atom + ".ph", "dataph_%s.d" % atom)]
        outputs += [os.path.join(place, name) for place in (folder, destination) for name in files]
        Wrapper._check_outputs(inputs, outputs)

        result = calculate(
            bulk,
            slab,
            energies,
            lmax,
            atom_model,
            exchange,
            tolerance,
            first_repeat,
            bohr,
            MAX_L_VIPERLEED if viperleed else MAX_L,
        )
        _show(result, notes)
        with tempfile.TemporaryDirectory() as new:
            _write_files(new, result, formatting)
            print("\nCopying files to '%s'" % destination)
            _store(new, outputs, destination)
            print("\n".join(files))
    return [os.path.join(folder if tmp_dir else destination, name) for name in files]


def _write_files(folder, result, formatting):
    """Write all files of a calculation into a new folder."""
    from phaseshifts.phsh import Wrapper

    names = [atom.name for atom in result.atoms]
    tables = [os.path.join(folder, name + ".ph") for name in names]
    remarks = {atom.name: _settings(result, atom) for atom in result.atoms}
    for filename, atom in zip(tables, result.atoms):
        _write_table(filename, atom.name, remarks[atom.name], result.energies, atom.phases)
    remarks[None] = _settings(result, *result.atoms)
    highest = {atom.name: atom.lmax for atom in result.atoms}
    Wrapper._remove_pi_jumps(tables, names, formatting, highest, remarks)


def _store(new, outputs, destination):
    """Copy files from the folder `new` to their places `outputs`: all of them, or none if there is an error."""
    if not os.path.isdir(destination):
        os.makedirs(destination)
    places = []
    for name in outputs:  # both folders can be the same one
        if os.path.exists(os.path.join(new, os.path.basename(name))) and not any(same_file(name, x) for x in places):
            places.append(name)
    replace_files(
        [(name, functools.partial(shutil.copyfile, os.path.join(new, os.path.basename(name)))) for name in places]
    )


def _show(result, notes):
    """Print what was calculated."""
    print(
        "Phase shifts with the library phaseshifts_core %s: atom model %s, exchange factor %.4f"
        % (result.version, result.atom_model, result.exchange)
    )
    for atom in result.atoms:
        text = "  %-16s radius %.4f Angstrom" % (atom.name, atom.radius * BOHR)
        if atom.charge:
            text += ", charge %+g, calculated as an ion with its own electrons" % atom.charge
        if atom.sphere:
            text += " in a Watson sphere with the radius %.3f Angstrom" % (atom.sphere * BOHR)
        print(text)
    print("Constant between the spheres of the bulk: %.2f eV. The energies count from it" % (result.constant * EV))
    for note in notes + result.notes:
        print("Note: " + note)
