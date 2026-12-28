"""
The input file of EEASiSSS (``inputX``), the densities of the atoms, and the radii of the spheres.

Lengths are in Bohr radii and potentials in Rydberg, as in the program.
"""

import itertools
import re
from collections import namedtuple

import numpy as np

from ..bvh.errors import ProgramError
from ..elements import ELEMENTS
from ..utils import write_text

BOHR = 0.5291772083  # Angstrom, the value in the program
MAX_ATOMS, MAX_CHARGE, MAX_L, MAX_ENERGIES = 1000, 92, 20, 999
SMALLEST_L = 2  # below it the program has no Bessel function for the slope of l = 1, and says nothing
OVERLAP, LIMITS = 0.3, (0.3, 0.9)  # for new input files, as the article recommends (appendix B)
REACH = 15.0  # the program looks for neighbours in this distance
POINTS, FIRST, LAST = 2000, 1e-10, 60.0
STEP = np.log(LAST / FIRST) / POINTS
MESH = FIRST * np.exp(STEP * np.arange(1, POINTS + 1))  # the same mesh for all atoms, as the program needs it

# atoms of one type: positions has a row for each atom, smallest and largest are the limits of the radius, and
# overlap is the part of the distance of the nearest neighbour by which the spheres can overlap
Atoms = namedtuple("Atoms", "charge label positions smallest largest overlap")


def symbol(charge):
    """Return the symbol of the element with this atomic number."""
    return ELEMENTS[charge].symbol


class _Lines:
    """The lines of the input file. Fortran reads as many values as it needs and ignores the rest of the line."""

    def __init__(self, text):
        self.lines, self.next = text.replace("\r\n", "\n").split("\n"), 0

    def text(self):
        if self.next >= len(self.lines):
            raise ProgramError("the file ends too early")
        self.next += 1
        return self.lines[self.next - 1].strip()

    def numbers(self, kind, count, meaning):
        words = re.split(r"[\s,]+", self.text())
        try:
            return [kind(re.sub("[dD]", "e", words[index])) for index in range(count)]
        except (ValueError, IndexError) as err:
            raise ProgramError(
                "line %i needs %s, but it is '%s'" % (self.next, meaning, self.lines[self.next - 1])
            ) from err

    def letter(self, allowed, meaning):
        value = self.text().lstrip("'\"")[:1]
        if value not in tuple(allowed):
            raise ProgramError("line %i needs %s ('%s')" % (self.next, meaning, "' or '".join(allowed)))
        return value


class Crystal:
    """The content of an input file, or of the arguments of :func:`write_input`."""

    def __init__(self, title, cell, atoms, bulk, energies, lmax, tolerances=(1e-6, 1e-9), search=None):
        self.title, self.cell, self.atoms, self.bulk = title, np.array(cell, float), atoms, bulk
        self.energies, self.lmax, self.tolerances = tuple(energies), lmax, tuple(tolerances)
        self.search = search or ["0.8 0.5", "0 1 0", "2 0.8", "8000"]  # numbers for the random search of the program
        self._check()

    @classmethod
    def read(cls, text):
        """Read the input file of the version of 2021."""
        lines = _Lines(text)
        if not lines.text().upper().startswith("STRUCTURE"):
            raise ProgramError("it is not an input file of EEASiSSS, the first line must be 'STRUCTURE:'")
        title = lines.text()
        lines.text()
        (unit,) = lines.numbers(float, 1, "the unit of length in Bohr radii")
        cell = [lines.numbers(float, 3, "a vector of the cell") for _ in range(3)]
        (types,) = lines.numbers(int, 1, "the number of types")
        found = []
        for _ in range(types):
            count, charge, label = lines.numbers(int, 3, "the number of atoms, the atomic number and a label")
            found.append((charge, label, [lines.numbers(float, 3, "a position") for _ in range(count)]))
        atoms = []
        for charge, label, positions in found:
            values = lines.numbers(
                float,
                5,
                "a label, the smallest and largest radius, the overlap and a factor. "
                "Other versions of EEASiSSS have other input files",
            )
            if values[4] != 1:
                raise ProgramError(
                    "the last factor in line %i is %g. The program only works with 1, because it does "
                    "not use the factor between the spheres" % (lines.next, values[4])
                )
            atoms.append(Atoms(charge, str(label), np.reshape(positions, (-1, 3)) * unit, *values[1:4]))
        if len(set((atom.charge, atom.label) for atom in atoms)) < types:
            # the program ignores the labels, but here they are the names of the results
            atoms = [atom._replace(label=str(number)) for number, atom in enumerate(atoms, 1)]
        lines.text()
        bulk = lines.letter("bs", "bulk or slab") == "b"
        for meaning in ("phases of both spins", "densities", "potentials", "wave functions"):
            lines.letter("yn", meaning)
        energies = lines.numbers(float, 3, "the first and last energy and the step in eV")
        lmax = lines.numbers(int, 2, "the number of processes and lmax")[1]
        tolerances = lines.numbers(float, 2, "two tolerances")
        lines.text()
        return cls(
            title,
            np.multiply(cell, unit),
            atoms,
            bulk,
            energies,
            lmax,
            tolerances,
            [lines.text().split("!")[0].split("|")[0] for _ in range(4)],
        )

    def _check(self):
        def wrong(text, *values):
            raise ProgramError(text % values)

        count = sum(len(atom.positions) for atom in self.atoms)
        if not 1 <= count <= MAX_ATOMS or any(len(atom.positions) < 1 for atom in self.atoms):
            wrong("it has %i atoms. The program needs 1 to %i, and at least one of each type", count, MAX_ATOMS)
        for atom in self.atoms:
            if not 1 <= atom.charge <= MAX_CHARGE or atom.charge != int(atom.charge):
                wrong("the program has no element with the atomic number %g", atom.charge)
            if not (0 < atom.smallest <= atom.largest and 0 <= atom.overlap <= 1):
                wrong(
                    "the radii of %s must be above 0 and in the right order, and the overlap from 0 to 1",
                    self.name(atom),
                )
        if not 1 <= self.lmax <= MAX_L:
            wrong("lmax is %i, not 1 to %i", self.lmax, MAX_L)
        start, stop, step = self.energies
        if not (0 < start <= stop and step > 0 and np.isfinite(stop)):
            wrong("the energies %g to %g eV with the step %g are not possible", start, stop, step)
        if 1 + round((stop - start) / step) > MAX_ENERGIES:
            wrong("it has more than %i energies", MAX_ENERGIES)
        if not all(0 < value < 0.01 for value in self.tolerances):
            wrong("the tolerances must be above 0 and below 0.01")
        if not np.isfinite(self.cell).all() or not abs(np.linalg.det(self.cell)) > 1e-3:
            wrong("the three vectors of the cell have no volume")

    @staticmethod
    def name(atom):
        """Return the name of an atom type, the symbol with its label."""
        return "%s_%s" % (symbol(atom.charge), atom.label)

    def inside(self):
        """Return the positions of each type, moved into the cell where the crystal is periodic."""
        result = []
        for atom in self.atoms:
            part = np.dot(atom.positions, np.linalg.inv(self.cell))
            axes = 3 if self.bulk else 2
            part[:, :axes] -= np.floor(part[:, :axes] + 1e-9)
            result.append(np.dot(part, self.cell))
        return result

    def distances(self):
        """Return the shortest distance of the atoms of each type to those of each other type, up to REACH."""
        height = abs(np.linalg.det(self.cell)) / np.array(
            [np.linalg.norm(np.cross(self.cell[k - 2], self.cell[k - 1])) for k in range(3)]
        )
        numbers = np.ceil(REACH / height).astype(int) + 1
        numbers[2] = numbers[2] if self.bulk else 0
        cells = np.dot(list(itertools.product(*[range(-n, n + 1) for n in numbers])), self.cell)
        positions = self.inside()
        result = np.full((len(positions), len(positions)), np.inf)
        for i, one in enumerate(positions):
            for k in range(i, len(positions)):
                for index, place in enumerate(one):
                    length = np.linalg.norm(cells[:, None] + positions[k] - place, axis=2)
                    if i == k:
                        length[len(cells) // 2, index] = np.inf  # the atom itself
                    result[i, k] = result[k, i] = min(result[i, k], length.min())
        for atom, row in zip(self.atoms, result):
            if row.min() < 0.5:
                raise ProgramError("there are two atoms at the place of an atom %s" % self.name(atom))
            if row.min() > REACH:
                raise ProgramError("an atom %s has no neighbour within %g Bohr radii" % (self.name(atom), REACH))
        return result

    def text(self, limits=None, processes=1):
        """Return the input file for the program. ``limits`` replaces the smallest and largest radii and the overlap."""
        limits = limits or [atom[3:6] for atom in self.atoms]
        rows = ["STRUCTURE:", "phaseshifts", "-", "1.0"] + ["%.12g %.12g %.12g" % tuple(v) for v in self.cell]
        rows.append("%i" % len(self.atoms))
        for atom, positions in zip(self.atoms, self.inside()):
            rows.append("%i %i 1" % (len(positions), atom.charge))
            rows += ["%.10f %.10f %.10f" % tuple(position) for position in positions]
        rows += ["1 %.10f %.10f %.6f 1.0" % tuple(limit) for limit in limits]
        rows += ["OPTIONS:", "'b'" if self.bulk else "'s'"] + ["'n'"] * 4
        rows += ["%.10g %.10g %.10g" % self.energies, "%i %i" % (processes, max(self.lmax, SMALLEST_L))]
        rows += ["%.3e %.3e" % self.tolerances]
        return "\n".join(rows + ["SEARCH"] + self.search) + "\n"


def write_input(path, cell, atoms, energies=(20, 300, 5), lmax=10, bulk=False, title="made by phaseshifts"):
    """
    Write an input file for :func:`calculate`.

    Parameters
    ----------
    path : str
        The new file.
    cell : three vectors
        The cell in Angstrom. The first two are parallel to the surface of a slab.
    atoms : list
        The types in the order of the results. ViPErLEED needs the order of the elements in its file POSCAR, and the
        order of ``SITE_DEF`` for an element with more than one type. One item for each type: the atomic number and the
        positions in Angstrom, for example ``(28, [(0, 0, 0)])``. A third value is the overlap of the spheres, as a part
        of the distance to the nearest neighbour. 0 is for spheres which touch. A fourth and a fifth value are the
        smallest and the largest radius in Bohr radii. Without these values the overlap is 0.3, and the radii are from
        0.3 to 0.9 of the distance to the nearest neighbour. The authors of the program recommend this.
    energies : (float, float, float)
        First and last energy of the electrons above the Fermi level and the step in eV. The energy of a measurement is
        smaller by the work function of the filament. So for ViPErLEED with ``THEO_ENERGIES = 20 300 5`` type
        ``(20, 305, 5)``: the same first energy, and a higher last one.
    lmax : int
        The highest l.
    bulk : bool
        True for a crystal, False for a slab.
    title : str
        A text for the second line.
    """
    kinds = []
    for number, (charge, positions, *rest) in enumerate(atoms, 1):
        overlap, smallest, largest = (list(rest) + [OVERLAP, None, None][len(rest) :])[:3]
        places = np.reshape(positions, (-1, 3)) / BOHR
        charge = int(charge) if charge == int(charge) else charge  # the check of Crystal refuses 28.7
        kinds.append(Atoms(charge, str(number), places, smallest, largest, overlap))
    others = np.array(cell, float) / BOHR, bulk, energies, int(lmax)
    first = Crystal(title, others[0], [atom._replace(smallest=1, largest=1) for atom in kinds], *others[1:])
    for number, (atom, nearest) in enumerate(zip(kinds, first.distances().min(axis=1))):
        smallest, largest = [value * nearest for value in LIMITS]
        kinds[number] = atom._replace(smallest=atom.smallest or smallest, largest=atom.largest or largest)
    crystal = Crystal(title, others[0], kinds, *others[1:])
    rows = ["STRUCTURE:", title.replace("\n", " "), "-", "%.12g   ! Angstrom" % (1 / BOHR)]
    rows += ["%14.8f %14.8f %14.8f" % tuple(vector) for vector in np.array(cell, float)] + ["%i" % len(kinds)]
    for number, atom in enumerate(kinds, 1):
        rows.append("%i %i %i   ! %s" % (len(atom.positions), atom.charge, number, symbol(atom.charge)))
        rows += ["%14.8f %14.8f %14.8f" % tuple(position) for position in atom.positions * BOHR]
    rows += ["%i %.6f %.6f %.6f 1.0   ! radii, overlap" % ((n,) + atom[3:6]) for n, atom in enumerate(kinds, 1)]
    rows += ["OPTIONS:", "'b'" if bulk else "'s'"] + ["'n'"] * 4
    rows += ["%g %g %g   ! eV" % tuple(energies), "1 %i   ! lmax" % lmax, "1e-6 1e-9", "SEARCH"] + crystal.search
    write_text(path, "\n".join(rows) + "\n", encoding="utf-8")
    return path


# ---------------------------------------------------------------------------------------------------------------------
# the atoms


def cubic(x, y, places):
    """Return the cubic polynomials through four neighbours of a table with equal steps of x, at the places."""
    step = (x[-1] - x[0]) / (len(x) - 1)
    index = np.clip(((places - x[0]) / step).astype(int) - 1, 0, len(x) - 4)
    t = (places - x[index]) / step
    return (
        y[index] * (t - 1) * (t - 2) * (3 - t) / 6
        + y[index + 1] * t * (t - 2) * (t - 3) / 2
        + y[index + 2] * t * (t - 1) * (3 - t) / 2
        + y[index + 3] * t * (t - 1) * (t - 2) / 6
    )


def density_on_mesh(radii, density, charge):
    """
    Return 4 pi r^2 rho on the mesh of the program from a density of the program phsh0.

    phsh0 writes ten decimals, so the values near the nucleus are zero. The program divides by them. There the density
    follows the power law of the innermost electrons.
    """
    first = int(np.argmax(density > 1e-6))
    power = 2 * np.sqrt(1 - (charge / 137.036) ** 2)
    found = cubic(np.log(radii), density, np.log(MESH))
    found = np.where(MESH > radii[-1], 0, np.maximum(found, 0))
    return np.where(MESH < radii[first], density[first] * (MESH / radii[first]) ** power, found)


def potential(density, charge):
    """Return the potential of a free atom in Rydberg, zero far away."""
    inner = (np.cumsum(density * MESH) - density * MESH / 2) * STEP
    outer = (np.cumsum(density[::-1])[::-1] - density / 2) * STEP
    return 2 * ((inner - charge) / MESH + outer)


def density_file(density, charge):
    """Return the text of the file ``chgden...`` for the program."""
    rows = ["made by phaseshifts", "%.1f %i %.14e %.14e" % (charge, POINTS, FIRST, LAST)]
    return "\n".join(rows + ["%.8e %.8e" % pair for pair in zip(MESH, density)]) + "\n"


def at_radii(size, potentials):
    """Return the potential of each free atom at its radius."""
    return np.array([np.interp(np.log(radius), np.log(MESH), values) for radius, values in zip(size, potentials)])


def radii(crystal, potentials):
    """
    Return the radii of all types: the largest ones with the same potential on all spheres.

    The program shifts the potential in each sphere, so that all have the same value at the radius. The shifts are
    equal if the potentials are equal there from the start. Many sets of radii fulfil this. The program takes a random
    one, and it only looks at the neighbours of the first atom of each type. To take the largest ones is our choice.

    ``potentials`` are the potentials of the free atoms on MESH. All radii are between the limits of the input file, so
    the first atom at its largest radius also stops the others. The spheres overlap as much as the file allows, but
    not more. If both limits of all types are the same, these are the radii.
    """
    low, high = np.array([(atom.smallest, atom.largest) for atom in crystal.atoms]).T
    distances = crystal.distances()
    near = distances < distances.min(axis=1)[:, None] * 1.0001
    most = distances * (1 + np.array([atom.overlap for atom in crystal.atoms]))[:, None]
    names = [crystal.name(atom) for atom in crystal.atoms]

    def too_large(size):
        """Return the types of the two spheres which overlap too much, or None."""
        rest = np.where(near, size[:, None] + size[None] - most, -1)
        return np.unravel_index(rest.argmax(), rest.shape) if rest.max() > 1e-9 else None

    def spheres(level):
        return np.clip([np.exp(np.interp(level, values, np.log(MESH))) for values in potentials], low, high)

    lowest, highest = at_radii(low, potentials), at_radii(high, potentials)
    first, last = lowest.argmax(), highest.argmin()
    below, above = lowest[first], min(highest[last], -1e-9)
    given = (low == high).all()
    if below > above and not given:
        raise ProgramError(
            "the limits of the radii allow no common potential: at the largest radius of %s (%.3f Bohr radii) the "
            "potential is lower than at the smallest radius of %s (%.3f). Change one of these two limits"
            % (names[last], high[last], names[first], low[first])
        )
    size = low if given else spheres(below)
    pair = too_large(size)
    if pair is not None:
        raise ProgramError(
            "the smallest radii are too large: with the same potential on all spheres %s and %s have %.3f and %.3f Bohr"
            " radii, and this is more than the overlap allows. Change the overlap or the smallest radius of %s (%.3f)"
            % (*[names[k] for k in pair], *size[list(pair)], names[first], low[first])
        )
    if given:
        return low
    if too_large(spheres(above)) is None:
        return spheres(above)
    while above - below > 1e-9:
        level = (below + above) / 2
        below, above = (level, above) if too_large(spheres(level)) is None else (below, level)
    return spheres(below)
