"""
The crystal and the densities of the atoms for the muffin-tin program phsh1.

This is our own code. It checks the input, prepares it so that the program does not lose electrons or neighbours, and
calculates the muffin-tin zero. The program itself makes the potential of each atom.

Lengths are in Bohr radii and energies in Rydberg, as in the program.
"""

import copy
import math

import numpy as np

from .formats import Reader, column, real

# the radial mesh of the program
MESH_START, MESH_STEP, MESH_SIZE = -8.8, 0.05, 250
MESH = np.exp(MESH_START + MESH_STEP * np.arange(MESH_SIZE))
RELATIVISTIC_MESH = 60.0 * np.exp(0.03125 * np.arange(-420, 1))  # the mesh of phsh2rel
CHARGE_TOLERANCE = 0.01  # electrons
ADDED_ELECTRONS = "added electrons"  # the model writes this behind a valence, so its sign is known


def sign_warning(text, valences):
    """Return a warning if the sign of the valences in a cluster file can be wrong, or an empty list."""
    if not any(valences) or ADDED_ELECTRONS in text:
        return []
    return [
        "The program takes a positive valence in the cluster file as additional electrons of the atom. For ions with "
        "the usual sign, such as +2 for Ni and -2 for O, change the sign of all valences in this file."
    ]


class Crystal:
    """The content of a cluster file."""

    def __init__(self, text, name="the cluster file"):
        reader = Reader(text, name)
        self.title = reader.line()
        self.unit = reader.fields("F8.4")[0]
        self.axes = np.array([reader.fields(*["F8.4"] * 3) for _ in range(3)])  # in the unit of the file
        self.names, self.numbers, self.charges, self.valences, self.radii, sites = [], [], [], [], [], []
        types = reader.fields("I4")[0]
        if types < 1:
            raise ValueError("'%s' has no atoms" % name)
        for _ in range(types):
            self.names.append(reader.line()[:16])
            number, charge, valence, radius = reader.fields("I4", "F8.4", "F8.4", "F8.4")
            if number < 1:
                raise ValueError("'%s' has no site for '%s'" % (name, self.names[-1].strip()))
            self.numbers.append(number)
            self.charges.append(charge)
            self.valences.append(valence)
            self.radii.append(radius)
            sites += [reader.fields(*["F8.4"] * 3) for _ in range(number)]
        self.sites = np.array(sites)
        self.form = reader.fields("I4")[0]
        # files for given potentials can end here
        self.alpha = 0.0 if reader.end() else reader.fields("F8.4")[0]
        self.nh = 0 if reader.end() else reader.fields("I4")[0]
        self.types = np.repeat(np.arange(types), self.numbers)
        self.charges, self.radii = np.array(self.charges), np.array(self.radii)
        self.sign_warning = sign_warning(text, self.valences)

    def label(self, index):
        """Return the name of an atom type for messages."""
        return self.names[index].strip() or "type %i" % (index + 1)

    @property
    def cell(self):
        """The three vectors as rows."""
        return self.unit * self.axes

    @property
    def places(self):
        """The positions of the atoms in Bohr radii, one row for each."""
        return self.unit * self.sites

    @property
    def volume(self):
        """The volume of the unit cell in cubic Bohr radii."""
        return abs(np.linalg.det(self.cell))

    def text(self, nh=None):
        """Return the cluster file."""
        lines = [self.title, column(self.unit, 8, 4)]
        lines += ["".join("%8.4f" % value for value in row) for row in self.axes]
        lines.append("%4i" % len(self.names))
        start = 0
        for index, name in enumerate(self.names):
            lines += [name, "%4i" % self.numbers[index]]
            for value in (self.charges[index], self.valences[index], self.radii[index]):
                lines[-1] += column(value, 8, 4)
            for site in self.sites[start : start + self.numbers[index]]:
                lines.append("".join("%8.4f" % value for value in site))
            start += self.numbers[index]
        lines += ["%4i" % self.form, column(self.alpha, 8, 4), "%4i" % (self.nh if nh is None else nh)]
        if any(len(line) > 24 for line in lines[2:5]):
            raise ValueError("a vector of the cell does not fit into the columns of the file")
        return "\n".join(lines) + "\n"


# ---------------------------------------------------------------------------------------------------------------------
# the lattice


def shortest_vectors(cell):
    """
    Return the shortest vectors of the lattice, sorted by their lengths.

    Multiples of the other vectors are subtracted from a vector until none gets shorter. For the longest vector also
    the sums with both others are tried.
    """
    less = 1 - 1e-6  # so the loop ends for vectors of the same length
    cell = np.array(cell, dtype=float)
    change = True
    while change:
        change = False
        for j in range(3):
            for k in range(3):
                if k == j:
                    continue
                part = np.dot(cell[j], cell[k]) / np.dot(cell[k], cell[k])
                if abs(part) * less > 0.5:
                    cell[j] -= np.rint(part) * cell[k]
                    change = True
        cell = cell[np.argsort([np.dot(v, v) for v in cell], kind="stable")]
        if change:
            continue
        for first, second in ((1, 1), (-1, 1), (1, -1), (-1, -1)):
            other = cell[2] + first * cell[0] + second * cell[1]
            if np.dot(other, other) < less * np.dot(cell[2], cell[2]):
                cell[2], change = other, True
    return cell


def plane_distances(cell):
    """Return the distances between the lattice planes which have the two other vectors."""
    return 1 / np.linalg.norm(np.linalg.inv(cell), axis=0)


def images(cell, offsets, radius):
    """
    Return the index of the offset and the vector for all offsets + n cell which are not longer than the radius.

    The distances of the planes give the range of n for each vector, so no image is missing for any cell.
    """
    offsets = np.atleast_2d(offsets)
    # inside of the cell around the origin
    offsets = offsets - np.dot(np.rint(np.dot(offsets, np.linalg.inv(cell))), cell)
    reach = np.floor(radius / plane_distances(cell) + 0.5 + 1e-9)
    ranges = [np.arange(-r, r + 1) for r in reach]
    lattice = np.dot(np.stack(np.meshgrid(*ranges, indexing="ij"), axis=-1).reshape(-1, 3), cell)
    longest = np.linalg.norm(offsets, axis=1).max() + radius
    lattice = lattice[np.einsum("ij,ij->i", lattice, lattice) <= longest * longest * (1 + 1e-9)]
    vectors = offsets[:, None] + lattice[None]
    index, step = np.nonzero(np.einsum("ijk,ijk->ij", vectors, vectors) <= radius * radius)
    return index, vectors[index, step]


# ---------------------------------------------------------------------------------------------------------------------
# the densities


class Density:
    """
    The electrons of an atom on the radial mesh of the program: 4 pi r^2 times the density.

    ``electrons`` is the number of electrons on the mesh of the file, and ``nucleus`` the charge of the nucleus in the
    file or None. ``title`` is the complete line with the name, but only for the format which phsh0 writes.
    """

    def __init__(self, name, values, electrons, nucleus=None, title=None):
        self.name, self.values, self.electrons, self.nucleus, self.title = name, values, electrons, nucleus, title


def interpolate(radii, values, points, size=3):
    """Return the values at other points from polynomials through ``size`` points. The program uses parabolas."""
    index = np.clip(np.searchsorted(radii, points) + size // 2 - 1, size - 1, len(radii) - 1)
    result = np.zeros(len(points))
    x, y = [[table[index - k] for k in range(size)] for table in (radii, values)]
    for k in range(size):
        weight = 1.0
        for other in range(size):
            if other != k:
                weight = weight * (points - x[other]) / (x[k] - x[other])
        result += weight * y[k]
    return result


def _to_mesh(radii, values):
    """Return the values on the mesh of the program, and zero behind the last radius."""
    return np.where(MESH <= radii[-1], interpolate(radii, values, MESH), 0.0)


def _relativistic(reader):
    title = reader.line()
    name = title[:16]
    reader.line()  # print the density?
    start, end, number, nucleus = reader.fields("D15.8", "D15.8", "I5", "A5")
    values = np.array(reader.table(number, 1, "F15.10")) if number > 2 else np.zeros(0)
    if not (0 < start < end and number > 2):
        raise ValueError("the density of '%s' has no radial mesh" % name.strip())
    ratio = np.log(end / start) / number
    radii = start * np.exp(ratio * np.arange(1, number + 1))
    weights = radii * (np.exp(ratio / 2) - np.exp(-ratio / 2))
    try:
        nucleus = real(nucleus, 2) or None
    except ValueError:  # stars if there was no space for the digits
        nucleus = None
    return Density(name, _to_mesh(radii, values), np.dot(weights, values), nucleus, title)


def _clementi(reader):
    """Orbitals as sums of the functions r^n exp(-z r) with their norm."""
    from math import factorial

    name = reader.line()[:16]
    reader.line()  # print the orbitals?
    reader.line()  # the number of levels
    density = np.zeros(MESH_SIZE)
    while True:
        size = reader.fields("I4")[0]
        if size <= 0:
            break
        powers, exponents = zip(*[reader.fields("I4", "F11.5") for _ in range(size)])
        while True:
            angular = reader.fields("I4")[0]
            if angular < 0:
                break
            factors = reader.table(size, 5, "F11.5")
            electrons = 2 * (2 * angular + 1) * reader.fields("F11.5")[0]
            wave = sum(
                f * (2 * z) ** (n + 0.5) / factorial(2 * n) ** 0.5 * MESH**n * np.exp(-z * MESH)
                for f, n, z in zip(factors, powers, exponents)
            )
            density += electrons * wave**2
    return Density(name, density, None)


def _herman(reader):
    """
    Orbitals on the mesh of the tables of Herman and Skillman (1963).

    The file has no radii, so this mesh must be the one of the tables: it starts at zero, and its first block has steps
    of 0.01 Thomas-Fermi lengths. In each following block they are twice as long. The length is (3 pi / 4)^(2/3) / 2
    Bohr for Z = 1, and it falls with the cube root of Z.
    """
    name = reader.line()[:16]
    nucleus = reader.fields("F9.4")[0]
    reader.line()  # print the orbitals?
    block = reader.fields("I4")[0]
    levels = reader.fields("I4")[0]
    if not nucleus > 0 or block < 3:  # tables have 40. The program does not double the steps if it is 1 or 2
        raise ValueError("the density of '%s' has no radial mesh" % name.strip())
    length = 0.5 * (9 * np.pi**2 / 16 / nucleus) ** (1 / 3.0)
    steps = 0.01 * length * 2.0 ** (np.arange(MESH_SIZE - 1) // block)
    radii = np.append(0, steps.cumsum())
    density, size = np.zeros(MESH_SIZE), 0
    for _ in range(levels):
        angular, points, part = reader.fields("I4", "I4", "F9.4")
        if not 0 < points <= MESH_SIZE:
            raise ValueError("an orbital of '%s' has %i points" % (name.strip(), points))
        wave = np.array(reader.table(points, 5, "F9.4"))
        density[:points] += 2 * (2 * angular + 1) * part * wave**2
        size = max(size, points)
    if size < 3:
        raise ValueError("the density of '%s' is missing" % name.strip())
    return Density(name, _to_mesh(radii[:size], density[:size]), None, nucleus)


def _potentials(reader, number):
    """Potentials of atoms, which are used as they are. All types are behind one header."""
    size = reader.fields("I4")[0]
    mesh = reader.table(size, 5, "E14.5")
    return mesh, [reader.table(reader.fields("I4")[0], 5, "E14.5") for _ in range(number)]


def read_atoms(text, crystal, name="the density file"):
    """Return a list with the densities of all atom types, or the tuple (mesh, potentials) of the format POTE."""
    reader, result = Reader(text, name), []
    formats = {"RELA": _relativistic, "CLEM": _clementi, "HERM": _herman}
    for index in range(len(crystal.names)):
        label = crystal.label(index)
        if reader.end():
            raise ValueError("The charge density of '%s' is missing in '%s'." % (label, name))
        form = reader.line()[:4]
        if form == "POTE" and index == 0:
            return _potentials(reader, len(crystal.names))
        if form not in formats:
            raise ValueError("The charge density of '%s' has an unknown format in '%s'." % (label, name))
        density = formats[form](reader)
        if not np.isfinite(density.values).all():
            raise ValueError("The charge density of '%s' is not a number at some points." % label)
        result.append(density)
    return result


def neutral_density(density, charge, label):
    """
    Return the density of the neutral atom with exactly the electrons for the program, and a warning or None.

    The program adds the potentials of hundreds of atoms, so the electrons and the nucleus of each atom must have the
    same charge in its own integral. This integral has other weights at the first two points of the mesh, which follow
    from its boundary condition there. The atom ends where 1e-8 electrons are outside.
    """
    hint = ""
    known = density.electrons
    first = np.exp(MESH_STEP / 2)
    weights = MESH_STEP * MESH
    weights[:2] *= np.array([first, 10 + first]) / (10 + first + 1 / first)
    found = np.dot(weights, density.values)
    electrons = found if known is None else known
    if density.nucleus and electrons < density.nucleus - CHARGE_TOLERANCE:
        hint = (
            " It does not have all electrons of its atom. Calculate the neutral atom, without the option 'p' of the "
            "atomic program."
        )
    if density.nucleus and abs(density.nucleus - charge) > CHARGE_TOLERANCE:
        raise ValueError(
            "The charge density of '%s' is from an atom with the nuclear charge %.4f, but the input file has %.4f.%s"
            % (label, density.nucleus, charge, hint)
        )
    if not abs(electrons - charge) <= CHARGE_TOLERANCE:
        raise ValueError(
            "The charge density of '%s' has %.4f electrons, but the nuclear charge is %.4f. The atom must be neutral.%s"
            % (label, electrons, charge, hint)
        )
    warning = None
    if abs(found - electrons) > CHARGE_TOLERANCE:
        warning = (
            "The interpolated charge density of '%s' has %.4f electrons instead of %.4f. Its radial mesh is too "
            "coarse, use more points." % (label, found, electrons)
        )
    values = density.values * (charge / found)
    outside = np.cumsum((weights * values)[::-1])[::-1]
    end = max(3, int(np.argmax(outside < 1e-8)) if (outside < 1e-8).any() else MESH_SIZE)
    # the last point has the first radius with less than 1e-8 electrons outside
    values = np.where(np.arange(MESH_SIZE) < end, values, 0.0)
    return values, end, warning


MAX_SHELLS = 2000  # with the correction "neighbour-shells"


def _reach(values):
    """Return the radius with 1e-6 electrons outside. Atoms which are farther away change nothing."""
    outside = np.cumsum((values * MESH * MESH_STEP)[::-1])[::-1]
    return MESH[max(3, np.count_nonzero(outside > 1e-6)) - 1]


def _steps_and_shells(crystal, reach, limit):
    """
    Return how many cells away the needed neighbours are, and the largest number of shells up to the limit.

    The program looks for neighbours of the first atom of each type, and counts a shell for each type and distance.
    """
    inverse = np.linalg.inv(crystal.cell)
    steps, shells = 0, 0
    for index, radius in enumerate(crystal.radii):
        center = crystal.places[np.argmax(crystal.types == index)]
        offsets = crystal.places - center
        border = MESH[min(np.searchsorted(MESH, radius), MESH_SIZE - 1)]
        kinds, vectors = images(crystal.cell, offsets, max(reach + border, limit))
        distances = np.linalg.norm(vectors, axis=1)
        cells = np.rint(np.dot(vectors - offsets[kinds], inverse))
        steps = max(steps, abs(cells[distances <= reach + border]).max())
        found = 0
        for kind in range(len(crystal.radii)):
            part = np.sort(distances[(crystal.types[kinds] == kind) & (distances <= limit)])
            found += bool(len(part)) + np.count_nonzero(np.diff(part) > 1e-4)
        shells = max(shells, found)
    return steps, shells


def _with_shortest_vectors(crystal):
    """Return the same crystal with the shortest vectors and all sites in one cell. All numbers keep four decimals."""
    result = copy.copy(crystal)
    axes, sites = np.rint(crystal.axes * 1e4), np.rint(crystal.sites * 1e4)
    numbers = np.rint(np.dot(shortest_vectors(axes), np.linalg.inv(axes)))
    axes = np.dot(numbers, axes)
    parts = np.dot(sites - sites[0], np.linalg.inv(axes))
    sites = sites - np.dot(np.floor(parts + 1e-9), axes) - sites[0]
    result.axes, result.sites = axes / 1e4, sites / 1e4
    return result


def complete_cell(crystal, densities, sizes, all_shells):
    """
    Return a description of the crystal with which the program finds all neighbours, and the sizes of the densities.

    The program looks for neighbours up to the last radius of the densities, and only R / (shortest vector) + 1 cells
    away. This is not enough for oblique vectors and for sites which are many cells apart. The shortest vectors
    describe the same crystal. If they are oblique too, zeros behind the densities make R larger.
    """
    reach = max(_reach(values) for values in densities) if densities else MESH[-1] / 2
    size = max(sizes) if sizes else MESH_SIZE

    def range_of_program(cell, size):
        return int(MESH[size - 1] / np.linalg.norm(cell, axis=1).min()) + 1

    steps, shells = _steps_and_shells(crystal, reach, MESH[size - 1])
    if steps > range_of_program(crystal.cell, size):
        crystal = _with_shortest_vectors(crystal)
        steps, shells = _steps_and_shells(crystal, reach, MESH[size - 1])
    larger = size
    while densities and steps > range_of_program(crystal.cell, larger) and larger < MESH_SIZE:
        larger += 1
    if larger > size:
        sizes = [max(value, larger) for value in sizes]
        shells = _steps_and_shells(crystal, reach, MESH[larger - 1])[1]
    if densities and steps > range_of_program(crystal.cell, larger):
        raise ValueError("The program cannot find all neighbours of the atoms in this cell.")
    if all_shells and shells > MAX_SHELLS:
        raise ValueError("The atoms have %i shells of neighbours. The program has space for %i." % (shells, MAX_SHELLS))
    return crystal, sizes


def density_text(name, values, size, charge):
    """Return a density for the program with the points of its own mesh."""
    # One point more, a little before that point of the mesh of the program. So the program finds exactly ``size``
    # points, and rounding cannot lose the last one. A shift of the mesh by 1e-7 would already add 1e-7 Z electrons.
    size = min(size, MESH_SIZE) + 1
    end = np.exp(MESH_START + MESH_STEP * (size - 1))
    unit = 10.0 ** (np.floor(np.log10(end)) - 8)
    end = (np.ceil(end / unit) - 1) * unit
    start = end * np.exp(-MESH_STEP * size)
    values = np.append(values, 0.0)[:size]
    lines = ["RELA", name, "   0", "%15.8E%15.8E%5i%5.2f" % (start, end, size, charge if charge < 99.99 else 0)]
    return "\n".join(lines + ["%15.10f" % value for value in values]) + "\n"


# ---------------------------------------------------------------------------------------------------------------------
# charged atoms


def point_charges(crystal):
    """
    Return functions of r, one for each atom type: the potential of all charges (valences) of the crystal in Rydberg.

    A valence is a number of additional electrons, as in the program. So the energy of an electron at an atom with a
    positive valence is higher. The usual sign of ions is the opposite one.

    The potential is the mean over a sphere around the atom, and its zero is the mean between the spheres. On a sphere
    with the radius r the other charges give a constant (Ewald's method). If the cell is charged, a constant density
    makes it neutral, and this gives the term with r^2.
    """
    cell, places = crystal.cell, crystal.places
    charges = np.asarray(crystal.valences, dtype=float)[crystal.types]
    width = np.sqrt(np.pi) / crystal.volume ** (1 / 3.0)
    waves = images(2 * np.pi * np.linalg.inv(cell).T, np.zeros((1, 3)), 12 * width)[1]
    squares = (waves**2).sum(axis=1)
    waves, squares = waves[squares > 1e-12], squares[squares > 1e-12]
    phases = np.dot(waves, places.T)
    weights = 4 * np.pi / crystal.volume * np.exp(-squares / 4 / width**2) / squares
    cosine, sine = weights * np.dot(np.cos(phases), charges), weights * np.dot(np.sin(phases), charges)
    background = charges.sum() / crystal.volume
    erfc = np.vectorize(math.erfc, otypes=[float])
    constants, volume, inside = [], crystal.volume, 0.0
    for kind, (charge, radius, number) in enumerate(zip(crystal.valences, crystal.radii, crystal.numbers)):
        atom = int(np.argmax(crystal.types == kind))
        index, vectors = images(cell, places - places[atom], 6 / width)
        distances = np.linalg.norm(vectors, axis=1)
        other = distances > 1e-6
        constant = np.sum(charges[index[other]] * erfc(width * distances[other]) / distances[other])
        constant += np.dot(np.cos(phases[:, atom]), cosine) + np.dot(np.sin(phases[:, atom]), sine)
        constant -= 2 * width / np.sqrt(np.pi) * charge + np.pi / width**2 * background
        constants.append(constant)
        volume -= number * 4 * np.pi / 3 * radius**3
        inside += number * (2 * np.pi * charge * radius**2 + 4 * np.pi / 3 * constant * radius**3)
        inside += number * 8 * np.pi**2 / 15 * background * radius**5
    if not volume > 0:
        raise ValueError("There is no space between the spheres.")

    def function(charge, constant):
        return lambda r: 2 * (charge / r + constant + inside / volume + 2 * np.pi / 3 * background * r**2)

    return [function(charge, constant) for charge, constant in zip(crystal.valences, constants)]


# ---------------------------------------------------------------------------------------------------------------------
# the muffin-tin zero


def _cumulative(values):
    """Return the integral from the first point of the mesh to each point, from cubics through four points."""
    padded = np.concatenate([[0.0], values, [0.0]])
    steps = (13 * (padded[1:-2] + padded[2:-1]) - padded[:-3] - padded[3:]) * MESH_STEP / 24
    return np.concatenate([[0.0], np.cumsum(steps)])


def atomic_potential(values, charge):
    """
    Return the electrostatic potential of a neutral atom at the points of the mesh, from its nucleus and electrons.

    V(r) = -2 Z / r + 2 Q(r) / r + 2 (integral of the electrons outside / their radius), where Q is the charge inside.
    """
    inside = _cumulative(values * MESH)
    inside *= charge / inside[-1]
    shells = _cumulative(values)
    return 2 * ((inside - charge) / MESH + shells[-1] - shells)


def random_numbers(count):
    """Return numbers between 0 and 1 from x -> 48271 x modulo 2^31 - 1. They are the same on every computer."""
    prime = np.uint64(2147483647)
    numbers = np.array([48271], dtype=np.uint64)
    while len(numbers) < count:
        numbers = np.concatenate([numbers, numbers * numbers[-1] % prime])
    return numbers[:count].astype(float) / 2147483647.0


FINE = 128  # points of the fine tables for one step of the mesh


def _fine_table(values):
    """Return the values between the points of the mesh, from cubics through four points."""
    place = np.arange((MESH_SIZE - 1) * FINE + 1) / FINE
    index = np.clip(place.astype(int), 1, MESH_SIZE - 3)
    y = place - index
    a, b, c = y + 1, y - 1, y - 2
    weights = (-y * b * c / 6, a * b * c / 2, -a * y * c / 2, a * y * b / 6)
    return sum(weight * values[index + k - 1] for k, weight in enumerate(weights))


def _overlap(cell, places, radii, types):
    """Return True if muffin-tin spheres overlap."""
    for i, place in enumerate(places):
        reach = radii[types[i]] + radii[types].max()
        indices, vectors = images(cell, places - place, reach)
        distances = np.linalg.norm(vectors, axis=1)
        limits = radii[types[i]] + radii[types[indices]]
        if ((distances < limits) & (distances > 1e-6)).any():
            return True
    return False


class MuffinTinZero:
    """The mean potential between the spheres: Hartree part, exchange part, estimated error and numbers of points."""

    def __init__(self, hartree, exchange, error, points, all_points, volume, exact):
        self.hartree, self.exchange, self.error = hartree, exchange, error
        self.points, self.all_points, self.volume, self.exact = points, all_points, volume, exact

    @property
    def value(self):
        """The mean potential in Rydberg."""
        return self.hartree + self.exchange

    def text(self):
        """Return the lines for the log."""
        lines = [
            "",
            " Mean potential between the spheres, from random points in all of the cell",
            "   points between the spheres  %14i of %i" % (self.points, self.all_points),
            "   their part of the cell      %14.4f Bohr^3" % self.volume,
        ]
        if self.exact is not None:
            lines.append("   the same from the radii     %14.4f Bohr^3, no spheres overlap" % self.exact)
        lines += [
            "   Hartree part                %14.5f Ry" % self.hartree,
            "   exchange part               %14.5f Ry" % self.exchange,
            "   sum, used as zero           %14.5f Ry" % self.value,
            "   expected error              %14.5f Ry, from 8 sets of points" % self.error,
        ]
        return "\n".join(lines) + "\n"


def muffin_tin_zero(crystal, densities):
    """
    Return the mean of the potential between the spheres, with all atoms of the crystal.

    ``densities`` has the values of :func:`neutral_density` for each type. The cell with the
    shortest vectors is cut into about 8 nh^3 boxes with almost equal edges, and each box into eight parts. There is one
    random point in each part. So the result does not depend on the vectors and sites which describe the crystal.
    """
    cell = crystal.cell
    types, radii = crystal.types, crystal.radii
    tables, reaches = [], []
    for values, charge in zip(densities, crystal.charges):
        table = [_fine_table(atomic_potential(values, charge)), _fine_table(values / MESH**2)]
        tables.append(np.transpose(table))
        reaches.append(_reach(values))  # atoms which are farther away change the mean by less than 0.00001 Ry
    tables, reaches = np.concatenate(tables), np.array(reaches)

    short = shortest_vectors(cell)
    lengths = np.linalg.norm(short, axis=1)
    boxes = 8.0 * crystal.nh**3
    first = max(1, int(np.floor(lengths[0] * (boxes / lengths.prod()) ** (1 / 3.0) + 0.5)))
    second = max(1, int(np.floor(lengths[1] * np.sqrt(boxes / first / (lengths[1] * lengths[2])) + 0.5)))
    third = max(1, int(np.floor(boxes / first / second + 0.5)))
    shape = (first, second, third)

    # for each box one number for the order of the parts, and three for the point in each of the parts
    numbers = random_numbers(25 * first * second * third).reshape(shape + (25,))
    parts = ((8 * numbers[..., :1]).astype(int) + np.arange(1, 9)) % 8
    offsets = numbers[..., 1:].reshape(shape + (8, 3))
    offsets = 0.5 * (offsets + np.stack([parts % 2, parts // 2 % 2, parts // 4], axis=-1))

    sums, counts = np.zeros((8, 2)), np.zeros(8)
    # blocks of boxes in the same part of the cell, so only the atoms near to them are needed
    edges = [np.array_split(np.arange(n), max(1, int(np.ceil(length / 6.0)))) for n, length in zip(shape, lengths)]
    factor = -1.5 * crystal.alpha * (6 / np.pi**2) ** (1 / 3.0)
    for one in edges[0]:
        for two in edges[1]:
            for three in edges[2]:
                corner = np.stack(np.meshgrid(one, two, three, indexing="ij"), axis=-1)[..., None, :]
                block = offsets[one[0] : one[-1] + 1, two[0] : two[-1] + 1, three[0] : three[-1] + 1]
                points = (corner + block) / shape
                points = np.einsum("ij,jk->ik", points.reshape(-1, 3), short) + crystal.places[0]
                sets = np.tile(np.arange(8), len(points) // 8)
                _add_points(crystal, cell, points, sets, tables, reaches, radii, types, factor, sums, counts)

    total = counts.sum()
    if total == 0:
        raise ValueError(
            "No sampled point of the cell is outside of the muffin-tin spheres. The radii are too large or nh is too "
            "small."
        )
    hartree, exchange = sums.sum(axis=0) / total
    # each set of points fills the whole cell
    error = np.sqrt(((sums.sum(axis=1) - counts * (hartree + exchange)) ** 2).sum() * 8 / 7) / total
    all_points = 8 * first * second * third
    volume, exact = total / all_points * crystal.volume, None
    if not _overlap(cell, crystal.places, radii, types):
        exact = crystal.volume - 4 * np.pi / 3 * (radii[types] ** 3).sum()
        part = exact / crystal.volume
        limit = 6 * np.sqrt(max(part * (1 - part), 0) / all_points) + 3.0 / all_points
        if abs(volume - exact) > limit * crystal.volume:
            raise ValueError(
                "The points for the muffin-tin zero do not fill the cell evenly. Their volume between the spheres is "
                "wrong."
            )
    if not np.isfinite(hartree + exchange):
        raise ValueError("The muffin-tin zero is not a finite number.")
    return MuffinTinZero(hartree, exchange, error, int(total), all_points, volume, exact)


def _add_points(crystal, cell, points, sets, tables, reaches, radii, types, factor, sums, counts):
    """Add the potential at those of the points which are between the spheres."""
    center = (points.min(axis=0) + points.max(axis=0)) / 2
    size = np.sqrt(((points - center) ** 2).sum(axis=1).max())
    indices, vectors = images(cell, crystal.places - center, max(reaches.max(), radii.max()) + size)
    kinds = types[indices]
    distances = np.linalg.norm(vectors, axis=1)
    points = points - center

    near = distances < radii[kinds] + size
    outside = np.ones(len(points), dtype=bool)
    for start in range(0, len(points), 2000):
        part = points[start : start + 2000]
        squares = ((part[:, None] - vectors[near][None]) ** 2).sum(axis=2)
        outside[start : start + 2000] = (squares > radii[kinds[near]] ** 2).all(axis=1)
    points, sets = points[outside], sets[outside]

    near = distances <= reaches[kinds] + size
    kinds, vectors = kinds[near], vectors[near]
    lengths, limits = (vectors**2).sum(axis=1), reaches[kinds] ** 2
    columns = vectors.T.copy()  # in one block of memory, which is faster
    first = kinds * (len(tables) // len(reaches))  # the start of the table of each atom
    for start in range(0, len(points), 1000):
        part = points[start : start + 1000]
        # not np.dot: some libraries use all cores for this small product and need ten times longer
        squares = (part**2).sum(axis=1)[:, None] + lengths[None] - 2 * np.einsum("ij,jk->ik", part, columns)
        chosen = squares <= limits
        place = (0.5 * np.log(squares[chosen]) - MESH_START) * (FINE / MESH_STEP)
        index = place.astype(np.int64)
        place -= index
        index += np.broadcast_to(first, chosen.shape)[chosen]
        row = np.nonzero(chosen)[0]
        potential = np.empty((len(part), 2))
        for k in (0, 1):
            low = tables[index, k]
            low += place * (tables[index + 1, k] - low)
            potential[:, k] = np.bincount(row, low, minlength=len(part))
        potential[:, 1] = factor * np.maximum(potential[:, 1], 0) ** (1 / 3.0)
        chosen = sets[start : start + 1000]
        for k in (0, 1):
            sums[:, k] += np.bincount(chosen, potential[:, k], minlength=8)
        counts += np.bincount(chosen, minlength=8)
