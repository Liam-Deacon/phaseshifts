"""
The muffin-tin zero and the potentials must not depend on the cell and the sites which describe a crystal.

The expected values are for the densities of version 1.0.1. An independent sum over all atoms gives them, with 65536
points and splines. The wrong values in the texts are older. There each electron of an open shell also repelled itself.
"""

import itertools
import os
import re
import warnings

import numpy as np
import pytest

from phaseshifts import bvh
from phaseshifts.atorb import Atorb
from phaseshifts.lib import libphsh
from phaseshifts.model import Atom, MTZ_model, Unitcell

BOHR = 0.529  # Angstroms, as in phaseshifts.model
RADII = {"Ni": 1.15, "W": 1.30}
EXCHANGE = 0.72

NI_CELL = np.array([[1.2459, -2.15796, 0.0], [1.2459, 2.15796, 0.0], [0.0, 0.0, -6.1037]])
NI_SITES = np.array([[0.0, 0.0, 0.0], [1.2459, 0.71932, -2.03457], [1.2459, -0.71932, -4.06913]])
W_CELL = np.array([[3.165, 0.0, 0.0], [1.5825, 2.238, 0.0], [0.0, 0.0, -4.476]])
W_SITES = np.array([[0.0, 0.0, 0.0], [1.5825, 0.0, -2.238]])


@pytest.fixture(scope="module")
def densities(tmp_path_factory):
    """Calculate the charge densities of the atoms and return the names of the files."""
    folder = str(tmp_path_factory.mktemp("densities"))
    elements = ("Ni", "W", "Au", "Cu", "O")
    for element in elements:
        Atorb.calculate_Q_density(element=element, output_dir=folder)
    return dict((element, os.path.join(folder, "at_%s.i" % element)) for element in elements)


def run_cavpot(folder, density, element, cell, sites, radius=None, unit=None):
    """Return the muffin-tin zero in Rydberg and the text with the details for one type of atoms."""
    cluster = str(folder / "cluster.i")
    atoms = [Atom(element, coordinates=list(site), radius=radius or RADII[element]) for site in sites]
    unit = unit or max(np.hypot(*vector[:2]) for vector in cell)
    unitcell = Unitcell(unit, abs(cell[2][2]), [list(v) for v in cell])
    MTZ_model(unitcell, atoms=atoms).gen_input(filename=cluster, exchange=EXCHANGE)

    names = [str(folder / name) for name in ("mufftin.d", "bmtz.o", "info.txt")]
    mtz = libphsh.cavpot("", 0, density, cluster, *names)

    with open(names[2]) as handle:
        return float(mtz), handle.read()


def halton_points(number):
    """Return points which fill a cube evenly. The library has another sequence."""
    points = np.zeros((number, 3))
    for column, base in enumerate((2, 3, 5)):
        rest, scale = np.arange(1, number + 1), 1.0
        while rest.any():
            scale /= base
            points[:, column] += scale * (rest % base)
            rest //= base
    return points


def summed_muffin_tin_zero(density, element, cell, sites, cutoff=20.0, points=8000):
    """
    Return the muffin-tin zero of neutral atoms without the Fortran code.

    It is the mean of the Hartree and exchange potential of all atoms up to the cutoff in Bohr, at the points between
    the spheres. The fixed number of images is enough, because the cells for it are not oblique.
    """
    with open(density) as handle:
        lines = handle.read().splitlines()
    start, end, size, number = [float(text.replace("D", "E")) for text in (lines[3][:15], lines[3][15:30])] + [
        int(lines[3][30:35]),
        float(lines[3][35:]),
    ]
    radii = start * (end / start) ** (np.arange(1, size + 1) / float(size))
    charges = np.array([float(line) for line in lines[4 : 4 + size]])  # 4 pi r^2 times the density
    weights = charges * radii * np.log(end / start) / size
    inside = np.cumsum(weights) - weights / 2
    charges, inside, weights = [values * number / weights.sum() for values in (charges, inside, weights)]
    outside = np.cumsum((weights / radii)[::-1])[::-1] - weights / radii / 2
    potential = 2 * ((inside - number) / radii + outside)

    cell, sites, sphere = np.array(cell) / BOHR, np.array(sites) / BOHR, RADII[element] / BOHR
    images = np.array(list(itertools.product(range(-12, 13), repeat=3))).dot(cell)
    atoms = (images[:, None] + sites[None]).reshape(-1, 3)
    atoms = atoms[np.linalg.norm(atoms - sites[0], axis=1) < cutoff + np.linalg.norm(cell, axis=1).sum()]

    values = []
    for place in np.dot(halton_points(points), cell):
        distances = np.sqrt(((atoms - sites[0] - place) ** 2).sum(axis=1))
        if distances.min() >= sphere:
            logarithms = np.log(distances[distances < cutoff])
            hartree = np.interp(logarithms, np.log(radii), potential).sum()
            sum_of_densities = np.interp(logarithms, np.log(radii), charges / radii**2).sum()
            values.append(hartree - 1.5 * EXCHANGE * (6 / np.pi**2 * sum_of_densities) ** (1.0 / 3))
    return np.mean(values)


@pytest.mark.needs_programs
@pytest.mark.parametrize("element, cell, sites", [("Ni", NI_CELL, NI_SITES), ("W", W_CELL, W_SITES)])
def test_muffin_tin_zero_is_the_mean_of_the_converged_sum(tmp_path, densities, element, cell, sites):
    """
    Only the atoms up to two cells away were used, so the muffin-tin zero was too low by 0.035 Ry for Ni.

    The points of the grid with 10 points for each vector gave -1.447 Ry for Ni and -1.637 Ry for W.
    """
    values = [summed_muffin_tin_zero(densities[element], element, cell, sites, cutoff) for cutoff in (10, 15, 20)]
    assert values == pytest.approx([values[-1]] * 3, abs=1e-3)

    mtz = run_cavpot(tmp_path, densities[element], element, cell, sites)[0]

    assert mtz == pytest.approx(values[-1], abs=2e-3)
    assert mtz == pytest.approx({"Ni": -1.4715, "W": -1.5187}[element], abs=1e-3)  # with 65536 points and splines


DESCRIPTIONS = [
    ("Ni", NI_CELL, NI_SITES),
    ("Ni", NI_CELL, NI_SITES[[1, 2, 0]] - [[0, 0, 0], [0, 0, 0], [0, 0, 6.1037]]),  # other heights
    ("Ni", NI_CELL, NI_SITES - [0, 0, 3 * 6.1037]),
    ("Ni", NI_CELL, NI_SITES + 10 * NI_CELL[0] - 10 * NI_CELL[1]),  # all atoms 10 cells away
    ("Ni", NI_CELL, NI_SITES[[2, 0, 1]]),
    ("Ni", np.array([[1, 0, 0], [1, 1, 0], [0, 0, 1]]).dot(NI_CELL), NI_SITES),  # a2 + a1
    ("Ni", np.array([[1, 0, 0], [3, 1, 0], [0, 0, 1]]).dot(NI_CELL), NI_SITES),
    ("Ni", np.array([[1, -1, 0], [0, 1, 0], [1, 0, 1]]).dot(NI_CELL), NI_SITES),
    ("Ni", NI_CELL * [[1], [1], [-1]], NI_SITES),
    ("Ni", np.array([NI_CELL[0], NI_CELL[1], NI_SITES[1]]), NI_SITES[:1]),  # the primitive cell
    ("W", np.array([[1, 0, 0], [-1, 1, 0], [0, 0, 1]]).dot(W_CELL), W_SITES),
    ("W", np.array([[1, -1, 0], [0, 1, 0], [0, 0, 1]]).dot(W_CELL), W_SITES),
    ("W", W_CELL[[1, 0, 2]], W_SITES),
] + [
    ("W", W_CELL, W_SITES + np.dot(origin, W_CELL))
    for origin in [
        (0, 0, 0),
        (0.5, 0, 0),
        (0.25, 0.25, 0),
        (1 / 3.0, 1 / 3.0, 0),
        (0, 0.5, 0),
        (0.5, 0.5, 0),
        (2, 2, 0),
    ]
]


@pytest.mark.needs_programs
@pytest.mark.parametrize("element, cell, sites", DESCRIPTIONS)
def test_all_descriptions_of_a_crystal_have_the_same_muffin_tin_zero(tmp_path, densities, element, cell, sites):
    """The images of the atoms were looked for in a fixed number of cells around the cell of the file."""
    expected = {"Ni": -1.4715, "W": -1.5187}[element]

    assert run_cavpot(tmp_path, densities[element], element, cell, sites)[0] == pytest.approx(expected, abs=1e-3)


@pytest.mark.needs_programs
@pytest.mark.parametrize("site", [[0.0, 0.0, 0.0], [2.6, 0.0, 0.0], [5.19, 2.5, 2.5]])
def test_muffin_tin_zero_of_one_atom_at_any_place(tmp_path, densities, site):
    cell = np.array([[5.2, 0.0, 0.0], [0.0, 2.6, 0.0], [0.0, 0.0, 2.6]])
    expected = summed_muffin_tin_zero(densities["Ni"], "Ni", cell, [[0.0, 0.0, 0.0]])

    assert run_cavpot(tmp_path, densities["Ni"], "Ni", cell, [site])[0] == pytest.approx(expected, abs=3e-3)


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "normal, vector", [((7, 1, 1), (-1, 3, 4)), ((9, 1, 1), (-1, 4, 5)), ((29, 1, 1), (-1, 14, 15))]
)
def test_all_neighbours_are_found_for_a_stepped_surface(tmp_path, densities, normal, vector):
    """
    The third vector of these cells is almost in the surface plane, and the distance of the planes is small.

    Only 77 (711) and 61 (911) of 87 atoms up to the sixth shell of a face-centred cubic metal were found.
    """
    lattice = 3.524
    x_axis, z_axis = [np.array(axis) / np.linalg.norm(axis) for axis in ((0, 1, -1), normal)]
    axes = np.array([x_axis, np.cross(z_axis, x_axis), z_axis])
    cell = np.array([(0, 1, -1), vector, (0, -1, -1)]).dot(axes.T) * lattice / 2

    text = run_cavpot(tmp_path, densities["Ni"], "Ni", cell, [[0.0, 0.0, 0.0]])[1]

    lines = text.split("NEAREST NEIGHBOUR SHELLS FOR TYPE")[1].splitlines()
    distances, numbers = [
        [float(number) for line in lines if line.startswith(name) for number in line.split()[1:]]
        for name in (" DISTANCE", " NUMBER")
    ]
    shells = [
        sum(number for distance, number in zip(distances, numbers) if abs(distance * BOHR / lattice - radius) < 0.02)
        for radius in np.sqrt([0, 0.5, 1, 1.5, 2, 2.5, 3])
    ]
    assert shells == [1, 12, 6, 24, 12, 24, 8]


@pytest.mark.needs_programs
def test_potential_has_all_shells_of_neighbours(tmp_path, densities):
    """
    The list of neighbours had room for 30 shells, and each type of atoms needs its own ones.

    So the potential of the same crystal depended on the names. The phases of Al changed by up to 0.036 rad at 20 eV.
    """
    axis = np.array([[4.6, 0.0, 0.0], [0.0, 4.6, 0.0], [0.0, 0.0, 4.6]])
    sites = [np.dot(numbers, axis) / 2 for numbers in itertools.product(range(2), repeat=3)]
    cell = Unitcell(4.6, 4.6, [list(vector) for vector in axis])
    with open(densities["Ni"]) as handle:
        density = handle.read()
    potentials = []
    for name, tags in (("equal", ["Ni"] * 8), ("different", ["Ni_%i" % i for i in range(8)])):
        (tmp_path / name).mkdir()
        atoms = [Atom("Ni", tag=tag, coordinates=list(site), radius=1.1) for tag, site in zip(tags, sites)]
        names = [str(tmp_path / name / part) for part in ("atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")]
        MTZ_model(cell, atoms=atoms).gen_input(filename=names[1])
        with open(names[0], "w") as handle:
            handle.write(density * len(set(tags)))

        libphsh.cavpot("-1.5", 1, *names)

        with open(names[2]) as handle:
            block = handle.read().split("Nickel")[1]
        potentials.append([float(text) for text in re.findall(r"-?\d\.\d+E[-+]\d\d", block)])
    assert len(potentials[0]) > 300
    # single precision, the values are up to 56 Ry. The neighbours change the outer part, where the limit is 1e-4
    assert potentials[1] == pytest.approx(potentials[0], abs=1e-4, rel=1e-5)


CUBE = 7 * BOHR * np.identity(3)


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "element, points, cell, sites, radius",
    [
        ("Ni", 225, NI_CELL, NI_SITES, 1.15),  # the muffin-tin zero was -2.335 Ry instead of -1.447 Ry
        ("W", 250, W_CELL, W_SITES, 1.30),  # -2.981 instead of -1.637
        ("W", 250, CUBE, [[0.0, 0.0, 0.0]], 2 * BOHR),  # -1.159 instead of -0.740
        ("Au", 250, CUBE, [[0.0, 0.0, 0.0]], 2 * BOHR),  # -1.000 instead of -0.547
    ],
)
def test_coarse_radial_mesh_gives_a_warning(tmp_path, densities, element, points, cell, sites, radius):
    """The interpolation of these densities loses more than 0.01 electrons. They were taken for ions."""
    density = Atorb.calculate_Q_density(
        element=element, output_dir=str(tmp_path), filename=str(tmp_path / "atorb"), ngrid=points
    )
    expected = run_cavpot(tmp_path, densities[element], element, cell, sites, radius)[0]
    mtz_model = MTZ_model(Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])
    mtz_model.load_from_file(str(tmp_path / "cluster.i"))
    options = {"cluster_file": str(tmp_path / "cluster.i"), "output_file": str(tmp_path / "bulk.bmtz")}

    with pytest.warns(UserWarning, match="Its radial mesh is too coarse, use more points"):
        mtz_model.calculate_MTZ(atomic_file=density, **options)

    assert mtz_model.mtz == pytest.approx(expected, abs=2e-3)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        mtz_model.calculate_MTZ(atomic_file=densities[element], **options)


def primitive_cell(edge, vectors):
    return edge / 2 * np.array(vectors, dtype=float)


def turned(cell, degrees):
    """Return the vectors after a rotation around the third axis."""
    c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees))
    return np.dot(cell, [[c, s, 0], [-s, c, 0], [0, 0, 1]])


CU_CELL = primitive_cell(3.615, [[0, 1, 1], [1, 0, 1], [1, 1, 0]])
BCC_CELL = primitive_cell(3.165, [[-1, 1, 1], [1, -1, 1], [1, 1, -1]])


@pytest.mark.needs_programs
@pytest.mark.parametrize("degrees", [0, 30, 45])
@pytest.mark.parametrize(
    "element, cell, radius, expected",
    [("Cu", CU_CELL, 1.2781, -1.0679), ("W", BCC_CELL, 1.3705, -1.4759), ("W", BCC_CELL, 1.3700, -1.4763)],
)
def test_muffin_tin_zero_for_touching_spheres(tmp_path, densities, element, cell, radius, expected, degrees):
    """
    Points of the grid were exactly on the spheres, so the rounding decided if they were inside.

    The muffin-tin zero of Cu was -1.2997 Ry, or -1.3069 Ry for the turned crystal, and that of W with the radius 1.37
    was -1.6052 Ry. The expected values have 65536 points and splines for the potentials.
    """
    mtz = run_cavpot(tmp_path, densities[element], element, turned(cell, degrees), [[0.0, 0.0, 0.0]], radius)[0]

    assert mtz == pytest.approx(expected, abs=1e-3)


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "vectors",
    [
        [[0, 1, -1], [1, -14, -15], [0, -1, -1]],  # the shortest vectors for the surface (29 1 1)
        [[0, 1, -1], [1, -20, -21], [0, -1, -1]],  # (41 1 1)
        [[0, 1, -1], [1, 39, -40], [-1, -1, 0]],  # a2 + 40 a1 for (111)
    ],
)
def test_oblique_vectors_describe_the_same_crystal(tmp_path, densities, vectors):
    """These cells were refused. With four decimals in the usual unit of length the error was up to 0.016 Ry."""
    cell = primitive_cell(3.615, vectors)
    first = cell[0] / np.linalg.norm(cell[0])
    normal = np.cross(cell[0], cell[1])
    normal *= -np.sign(np.dot(normal, cell[2])) / np.linalg.norm(normal)
    cell = np.dot(cell, np.transpose([first, np.cross(normal, first), normal]))

    mtz = run_cavpot(tmp_path, densities["Cu"], "Cu", cell, [[7.3, -81.2, 33.3]], 1.17)[0]
    expected = run_cavpot(tmp_path, densities["Cu"], "Cu", CU_CELL, [[0.0, 0.0, 0.0]], 1.17)[0]

    assert mtz == pytest.approx(expected, abs=1.5e-3)


@pytest.mark.needs_programs
@pytest.mark.parametrize("order", [("Ni", "O"), ("O", "Ni")])
@pytest.mark.parametrize("shift", [[0.0, 0.0, 0.0], [0.3, 0.7, 1.1], [1.0, 1.0, 1.0]])
def test_order_of_the_types_does_not_change_the_muffin_tin_zero(tmp_path, densities, order, shift):
    """The first atom is the origin of the points. The grid gave -0.801 Ry for Ni as first type, else -0.780 Ry."""
    radii, heights = {"Ni": 1.15, "O": 0.65}, {"Ni": 0.0, "O": 2.3}
    atoms = [
        Atom(element, coordinates=[shift[0], shift[1], shift[2] + heights[element]], radius=radii[element])
        for element in order
    ]
    names = [str(tmp_path / name) for name in ("atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")]
    MTZ_model(Unitcell(2.6, 5.2, [[2.6, 0, 0], [0, 2.6, 0], [0, 0, 5.2]]), atoms).gen_input(filename=names[1])
    with open(names[0], "w") as handle:
        for element in order:
            with open(densities[element]) as density:
                handle.write(density.read())

    assert libphsh.cavpot("", 0, *names) == pytest.approx(-0.7775, abs=1e-3)


@pytest.mark.needs_programs
@pytest.mark.parametrize("numbers", [(1, 1, 1), (2, 1, 1), (1, 2, 1), (2, 2, 2), (10, 1, 1), (1, 1, 7)])
def test_supercell_has_the_same_muffin_tin_zero(tmp_path, densities, numbers):
    """The points of the grid were at the same places in every part of these cells, or in other planes."""
    edge = 3.5238
    sites = [edge * np.array(site) for site in itertools.product(*[range(number) for number in numbers])]
    faces = edge / 2 * np.array([[0, 0, 0], [0, 1, 1], [1, 0, 1], [1, 1, 0]])
    sites = [site + face for site in sites for face in faces]

    mtz = run_cavpot(tmp_path, densities["Ni"], "Ni", edge * np.diag(numbers), sites)[0]

    assert mtz == pytest.approx(-1.4719, abs=1e-3)


EDGE = 5 * BOHR  # simple cubic Ni with the radius 2.17 Bohr. An independent calculation gives -0.94254 Ry
RADIUS = 2.17 * BOHR


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "vectors",
    [
        [[1, 0, 63], [0, 1, -36], [0, 0, 1]],
        [[1, 0, 28], [0, 1, -35], [0, 0, 1]],
        [[1, 0, 0], [0, 1, 0], [64, 0, 1]],
        [[1, 0, 0], [5, 1, 0], [-40, 7, 1]],
    ],
)
def test_sheared_cell_has_the_same_muffin_tin_zero(tmp_path, densities, vectors):
    """The points of the regular sequence were in a few planes only. The first cell gave -1.0632 Ry."""
    zero, text = run_cavpot(tmp_path, densities["Ni"], "Ni", EDGE * np.array(vectors), [[0.0, 0.0, 0.0]], RADIUS)

    assert zero == pytest.approx(-0.94254, abs=8e-4)
    volumes = [float(value) for value in re.findall(r" +([0-9.]+) Bohr\^3", text)]
    assert volumes == [pytest.approx(82.1976, abs=0.4), pytest.approx(82.1976, abs=0.02)]


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "numbers", [(1, 1, 64), (1, 64, 1), (64, 1, 1), (1, 1, 10), (1, 1, 97), (97, 1, 1), (4, 4, 4), (8, 8, 1)]
)
def test_repeated_cell_has_the_same_muffin_tin_zero(tmp_path, densities, numbers):
    """A step of the sequence was close to a multiple of 1/64, so 64 cells along the axis z gave -0.8805 Ry."""
    sites = [EDGE * np.array(site) for site in itertools.product(*[range(number) for number in numbers])]

    if len(sites) > 40 and "larger-cells" not in bvh.installed()["corrections"]:
        pytest.skip("more than 40 atoms, the correction larger-cells was left out")

    # the file has four decimals in this unit of length
    zero = run_cavpot(tmp_path, densities["Ni"], "Ni", EDGE * np.diag(numbers), sites, RADIUS, unit=EDGE)[0]

    assert zero == pytest.approx(-0.94254, abs=8e-4)


@pytest.mark.needs_programs
def test_muffin_tin_zero_of_a_layer_with_much_vacuum(tmp_path, densities):
    """The cell is 400 Bohr high, so only few of the points are near the atoms. The error was 0.0015 Ry."""
    zero = run_cavpot(tmp_path, densities["Ni"], "Ni", EDGE * np.diag([1, 1, 80]), [[0.0, 0.0, 0.0]], RADIUS)[0]

    assert zero == pytest.approx(-0.013080, abs=5e-4)


@pytest.mark.needs_programs
def test_exact_volume_is_only_given_without_overlap(tmp_path, densities):
    """The volume of overlapping spheres was subtracted twice, and 11.9 Bohr^3 was called the true volume."""
    zero, text = run_cavpot(tmp_path, densities["Ni"], "Ni", EDGE * np.eye(3), [[0.0, 0.0, 0.0]], 3 * BOHR)

    assert zero == pytest.approx(-0.75083, abs=2e-3)
    assert "from the radii" not in text and "TRUE VOLUME" not in text
    assert float(re.search(r"part of the cell +(\S+)", text).group(1)) == pytest.approx(25.25, abs=0.3)


@pytest.mark.needs_programs
def test_estimated_error_does_not_depend_on_earlier_calculations(tmp_path, densities):
    """The number of groups was kept after a calculation with few points, so the estimate of the next one was wrong."""
    names = [str(tmp_path / name) for name in ("cluster.i", "mufftin.d", "bmtz.o", "info.txt")]
    texts = []
    for nh in (10, 1, 10, 26):
        atoms = [Atom("Ni", coordinates=[0.0, 0.0, 0.0], radius=1.15)]
        cell = primitive_cell(3.5238, [[0, 1, 1], [1, 0, 1], [1, 1, 0]])
        MTZ_model(Unitcell(3.5, 3.5, [list(v) for v in cell]), atoms).gen_input(filename=names[0], nh=nh)
        libphsh.cavpot("", 0, densities["Ni"], *names)
        with open(names[3]) as handle:
            texts.append(handle.read().split("Mean potential between the spheres")[1].split("POTENTIALS")[0])

    assert texts[0] == texts[2] != texts[1]
    results = []
    for text in texts:
        inside, points = re.search(r"between the spheres +(\d+) of (\d+)", text).groups()
        zero, error = [re.search(name + r" +(\S+) Ry", text).group(1) for name in ("used as zero", "expected error")]
        results.append((int(inside), int(points), float(zero), float(error)))
    assert [result[1] for result in results] == [64000, 64, 64000, 1124864]  # there was no space for seven digits
    assert results[1][3] > results[0][3] > results[3][3] > 0
    for result in results[:3]:  # the error is not larger than the estimate
        assert abs(result[2] - results[3][2]) < result[3] < 0.03


@pytest.mark.needs_programs
def test_overlapping_spheres_without_a_point_between_them(tmp_path, densities):
    """The program looked for a point with more and more points, and never ended."""
    cell = primitive_cell(3.5238, [[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    run_cavpot(tmp_path, densities["Ni"], "Ni", cell, [[0.0, 0.0, 0.0]])
    names = [str(tmp_path / name) for name in ("large.i", "large.d", "large.o", "large.txt")]
    with open(names[0], "w") as handle:
        handle.write((tmp_path / "cluster.i").read_text().replace("%7.4f" % (1.15 / BOHR), "%7.4f" % (2.5 / BOHR)))

    with pytest.raises(ValueError, match="muffin-tin sphere"):
        libphsh.cavpot("", 0, densities["Ni"], *names)
    assert not os.path.exists(names[1]) and not os.path.exists(names[2])
    model = MTZ_model(Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])
    with pytest.raises(ValueError, match="muffin-tin sphere"):
        model.calculate_MTZ(cluster_file=names[0], atomic_file=densities["Ni"], output_file=str(tmp_path / "bulk.bmtz"))


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "old, new, message",
    [
        ("\n  10 ", "\n   0 ", "needs nh above 0, not 0"),
        ("  0.7200", "     nan", "is not a (finite )?number"),
        ("  2.1739", "  0.0000", "radius of 'Ni.*' is not on the radial mesh"),
    ],
)
def test_direct_calls_have_no_muffin_tin_zero_for_impossible_numbers(tmp_path, densities, old, new, message):
    """
    The result was 0.0 for nh = 0 with two types of atoms, and a file with NaN for the exchange term NaN.

    The radius zero ended the whole process. Now there is an error with the reason.
    """
    names = [str(tmp_path / name) for name in ("atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")]
    atoms = [Atom("Ni", coordinates=[0.0, 0.0, 0.0], radius=1.15), Atom("O", coordinates=[0.0, 0.0, 2.3], radius=0.65)]
    MTZ_model(Unitcell(2.6, 5.2, [[2.6, 0, 0], [0, 2.6, 0], [0, 0, 5.2]]), atoms).gen_input(filename=names[1])
    with open(names[1]) as handle:
        text = handle.read()
    assert old in text
    with open(names[1], "w") as handle:
        handle.write(text.replace(old, new))
    with open(names[0], "w") as handle:
        for element in ("Ni", "O"):
            with open(densities[element]) as density:
                handle.write(density.read())

    with pytest.raises(ValueError, match=message):
        libphsh.cavpot("", 0, *names)
    assert not os.path.exists(names[2]) and not os.path.exists(names[3])
    model = MTZ_model(Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])
    with pytest.raises(ValueError, match=message):
        model.calculate_MTZ(cluster_file=names[1], atomic_file=names[0], output_file=str(tmp_path / "ni.bmtz"))
