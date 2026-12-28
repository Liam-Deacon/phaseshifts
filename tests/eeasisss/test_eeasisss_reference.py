"""
The numbers of EEASiSSS of 2021 against answers which do not come from it.

The first tests give the second program potentials with known phases. The others compare whole calculations with an own
one, the descriptions of the same crystal with each other, and the example of the author with his tables.
"""

import re
import warnings

import numpy as np
import pytest

import own_calculation as own
import solvers
from phaseshifts import bvh, eeasisss
from phaseshifts.eeasisss import corrections, crystal, run, selftest

ENERGIES = np.array([5.0, 20, 100, 300, 800])  # eV
RADIUS = 2.4
A = 2.09  # half the lattice constant of the test crystals in Angstrom


def dirac(potential, charge, highest, energies=ENERGIES, radius=RADIUS):
    """Return the phases of both spins for each energy."""
    rows = [
        [solvers.dirac(potential, charge, radius, energies / own.RYDBERG, k) for k in kappas]
        for kappas in ([-l - 1 for l in range(highest + 1)], [-1] + list(range(1, highest + 1)))
    ]
    return np.array(rows).transpose(2, 0, 1)


def check(record, folder, potential, charge, right, tolerance=2e-5):
    found = own.run_second_program(record, str(folder), potential, charge, RADIUS, ENERGIES, right.shape[2] - 1)
    found[:, [1, 3], 0] = found[:, [0, 2], 0]  # there is no second spin for l = 0
    assert own.difference(found[:, :2], right) < tolerance
    return own.difference(found[:, 2:], right)


def test_no_potential(builds, tmp_path):
    """Nothing scatters."""
    check(builds(), tmp_path, lambda r: 0 * r, 1.0, np.zeros((5, 2, 11)))


@pytest.mark.parametrize("depth", [0.5, 4.0])
def test_square_well(builds, tmp_path, depth):
    """The phases follow from the wave numbers inside and outside."""
    energies = ENERGIES / own.RYDBERG
    outside, inside = [np.sqrt(e * (1 + e / own.LIGHT**2)) for e in (energies, energies + depth)]
    right = np.empty((5, 2, 11))
    for l in range(11):
        j, n, dj, dn = solvers.bessel(l, outside * RADIUS)
        value, _, slope, _ = solvers.bessel(l, inside * RADIUS)
        ratio = inside * slope / value
        right[:, :, l] = np.arctan((outside * dj - ratio * j) / (outside * dn - ratio * n))[:, None]
    # the exact formula for u has a small part of the second component more, 1 + (E - V) / c^2
    check(builds(), tmp_path, lambda r: np.full_like(r, -depth), 0.001, right, 5e-5)


@pytest.mark.parametrize("charge, length", [(8, 0.9), (29, 0.6), (47, 0.5), (79, 0.4)])
def test_screened_nucleus(builds, tmp_path, charge, length):
    def potential(r):
        return -2 * charge / r * (np.exp(-r / length) - r / RADIUS * np.exp(-RADIUS / length))

    second_way = check(builds(), tmp_path, potential, charge, dirac(potential, charge, 10))
    assert second_way < 0.005


@pytest.mark.parametrize("charge", [79, 92])
def test_second_way_is_only_a_check(builds, tmp_path, charge):
    """The other way of the program has larger errors for heavy atoms. Only the first one gives results."""

    def potential(r):
        return -2 * charge / r * (np.exp(-r / 0.4) - r / RADIUS * np.exp(-RADIUS / 0.4))

    assert check(builds(), tmp_path, potential, charge, dirac(potential, charge, 10), 1e-4) > 1e-3


# ---------------------------------------------------------------------------------------------------------------------
# whole calculations


def slab(layers, a=A, vacuum=14.0):
    """The (100) surface of rock salt, each layer has two types."""
    t, atoms = a * np.sqrt(2), []
    for k in range(layers):
        here, there = [((k + n) % 2 * t / 2, (k + n) % 2 * t / 2, k * a) for n in (0, 1)]
        atoms += [(28, [here]), (8, [there])]
    return [(t, 0, 0), (0, t, 0), (0, 0, (layers - 1) * a + vacuum)], atoms


def adsorbate(a=3.524, height=0.8):
    """Oxygen in c(2x2) on four layers of Ni(100)."""
    atoms = [(8, [(0, 0, 0)])]
    for k in range(4):
        z = height + k * a / 2
        if k % 2:
            atoms += [(28, [(0, 0, z)]), (28, [(a / 2, a / 2, z)])]
        else:
            atoms += [(28, [(a / 2, 0, z), (0, a / 2, z)])]
    return [(a, 0, 0), (0, a, 0), (0, 0, 3 * a / 2 + height + 14)], atoms


def keep_files(monkeypatch, target):
    """Copy the files for the second program before the temporary folder is deleted."""
    original = run.shutil.rmtree

    def rmtree(folder, **options):
        if run.os.path.exists(run.os.path.join(folder, "uinp2")):
            run.shutil.copytree(folder, str(target), dirs_exist_ok=True)
        original(folder, **options)

    monkeypatch.setattr(run.shutil, "rmtree", rmtree)


@pytest.mark.parametrize("structure", [slab(3), adsorbate()], ids=["oxide", "adsorbate"])
def test_whole_calculation(calculate, monkeypatch, tmp_path, structure):
    """Self-energy, potential between the spheres and phases of all atoms against the own calculation."""
    keep_files(monkeypatch, tmp_path / "kept")
    path = eeasisss.write_input(str(tmp_path / "in"), *structure, energies=(30, 270, 80), lmax=8)
    found = calculate(path)
    data = own.read_input(str(tmp_path / "kept"))
    for number in range(4):
        zero, phases = own.phases(data, number)
        assert abs(found.inner_potential[number] - zero) < 0.002
        for atom, right in zip(found.atoms, phases):
            assert own.difference(atom.spin_up[number], right[0]) < 1e-4
            assert own.difference(atom.spin_down[number], right[1]) < 1e-4
    # the potential of the free atoms, which is known for these densities
    for charge, coulomb, radius in zip(data["charges"], data["coulomb"], data["radii"]):

        def exact(r):
            shells = selftest.SHELLS[int(charge)]  # noqa: B023 - used at once
            return sum(-2 * n * np.exp(-k * r) * (1 / r + k / 2) for n, k in shells)

        inside = (crystal.MESH > 0.05) & (crystal.MESH < radius)
        assert abs(coulomb - exact(crystal.MESH) + exact(radius))[inside].max() < 0.003


@pytest.mark.parametrize("lmax", [1, 2])
def test_only_the_first_l(calculate, tmp_path, lmax):
    """With lmax 1 the program itself has a wrong l = 1, up to 3 rad away, and no message."""
    results = []
    for number in (lmax, 10):
        path = eeasisss.write_input(str(tmp_path / "in"), *slab(3), energies=(20, 80, 20), lmax=number)
        results.append(calculate(path))
    for few, many in zip(results[0].atoms, results[1].atoms):
        assert few.phases.shape == few.spin_up.shape == (4, lmax + 1)
        assert own.difference(few.phases, many.phases[:, : lmax + 1]) < 1e-5


def test_self_energy(calculate, tmp_path):
    """
    The table of the self-energy has values for p / p_F and rs. Two of the four cases of the interpolation had a wrong
    sign. So the self-energy had steps between the points of the table.
    """
    path = eeasisss.write_input(str(tmp_path / "in"), *slab(3), energies=(40, 280, 24), lmax=6)
    right, wrong = [calculate(path, without) for without in (None, "self-energy")]
    assert np.abs(right.inner_potential - wrong.inner_potential).max() > 0.1
    assert max(own.difference(a.phases, b.phases) for a, b in zip(right.atoms, wrong.atoms)) > 0.004


def test_radii(calculate, tmp_path):
    """
    With one type the program takes any radius between the limits, another one each time. The own rule takes the largest
    one, so the result is always the same.
    """
    cell = [(0, 1.76, 1.76), (1.76, 0, 1.76), (1.76, 1.76, 0)]
    path = eeasisss.write_input(str(tmp_path / "in"), cell, [(28, [(0, 0, 0)], 0.1, 1.5, 3)], (30, 90, 30), 4, True)
    good = [calculate(path) for _ in range(2)]
    half = 1.76 * np.sqrt(2) / crystal.BOHR / 2
    assert abs(good[0].radii[0] - 1.1 * half) < 1e-6
    assert (good[0].atoms[0].phases == good[1].atoms[0].phases).all()
    program = [calculate(path, "radii") for _ in range(4)]
    assert all(1.5 <= result.radii[0] <= 1.1 * half + 1e-4 for result in program)
    assert np.ptp([result.radii[0] for result in program]) > 0.01


def rock_salt(a, metal, other):
    half = a / 2
    return [(0, half, half), (half, 0, half), (half, half, 0)], [(metal, [(0, 0, 0)]), (other, [(half, 0, 0)])], True


def fluorite(a, metal, other):
    cell, atoms, bulk = rock_salt(a, metal, other)
    return cell, [atoms[0], (other, [(a / 4,) * 3, (3 * a / 4,) * 3])], bulk


def perovskite(a, first, second):
    half = a / 2
    oxygen = [(half, half, 0), (half, 0, half), (0, half, half)]
    return np.eye(3) * a, [(first, [(0, 0, 0)]), (second, [(half,) * 3]), (8, oxygen)], True


def oxygen_on_silver(height=1.2):
    """p(2x2) on three layers of Ag(111), and each layer is a type."""
    a = 4.09 / np.sqrt(2)
    one, two = np.array((a, 0, 0)), np.array((-a / 2, a * np.sqrt(3) / 2, 0))
    atoms = [(8, [one / 3 + two * 2 / 3 + (0, 0, height)])]
    for k in range(3):
        places = [(i + k / 3) * one + (j + 2 * k / 3) * two - (0, 0, 2.36 * k) for i in range(2) for j in range(2)]
        atoms.append((47, places))
    return [2 * one, 2 * two, (0, 0, 22)], atoms, False


@pytest.mark.parametrize(
    "structure, overlap",
    [
        (rock_salt(4.18, 28, 8), 0.8),
        (oxygen_on_silver(), 0.75),
        (fluorite(6.20, 56, 9), 0.4),
        (fluorite(5.41, 58, 8), 0.4),
        (rock_salt(5.52, 56, 8), 0.4),
        (fluorite(5.47, 92, 8), 0.4),
        (fluorite(5.46, 20, 9), 0.4),
        (rock_salt(6.01, 55, 9), 0.4),
        (perovskite(3.905, 38, 22), 0.6),
        (rock_salt(6.01, 55, 9), 0.3),
        (fluorite(6.20, 56, 9), 0.3),
    ],
    ids="NiO O/Ag(111) BaF2 CeO2 BaO UO2 CaF2 CsF SrTiO3 CsF-0.3 BaF2-0.3".split(),
)
def test_radii_of_large_atoms(builds, tmp_path, structure, overlap):
    """
    The largest radius of a large atom is reached before the spheres overlap as much as they can. All other spheres
    must stop there too. The search of the program finds a random set of the same family, and none has larger radii.
    """
    if not bvh.installed():
        pytest.skip("the densities need the programs of Barbieri and Van Hove, type: phaseshifts fetch-bvh")
    cell, atoms, bulk = structure
    atoms = [atom + (overlap,) for atom in atoms]
    path = eeasisss.write_input(str(tmp_path / "in"), cell, atoms, (50, 90, 40), 4, bulk)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        ours, program = [eeasisss.calculate(path, _record=builds(without)) for without in (None, "radii")]
    assert ours.step < 0.001 and program.step < 0.01
    assert (program.radii <= ours.radii + 0.002).all()
    # the program with the limits at our radii has no choice left, so it must give the same phases
    atoms = [atom + (radius - 1e-6, radius + 1e-6) for atom, radius in zip(atoms, ours.radii)]
    path = eeasisss.write_input(str(tmp_path / "in"), cell, atoms, (50, 90, 40), 4, bulk)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        same = eeasisss.calculate(path, _record=builds("radii"))
    assert np.abs(same.inner_potential - ours.inner_potential).max() < 0.001
    assert max(own.difference(one.phases, two.phases) for one, two in zip(same.atoms, ours.atoms)) < 1e-4


def test_every_correction_has_a_test():
    names = [name[5:].replace("_", "-") for name in globals() if name.startswith("test_")]
    assert [name for name in corrections.NAMES if name not in names] == []


# ---------------------------------------------------------------------------------------------------------------------
# the same crystal in other words


def largest(one, other, order=None):
    order = order or range(len(one.atoms))
    assert np.abs(one.inner_potential - other.inner_potential).max() < 1e-4
    return max(own.difference(atom.phases, other.atoms[k].phases) for atom, k in zip(one.atoms, order))


@pytest.mark.parametrize("structure", [slab(4), adsorbate()], ids=["oxide", "adsorbate"])
def test_other_descriptions(calculate, tmp_path, structure):
    """Order of the types and atoms, origin, atoms in other cells, other vectors, and a cell of twice the size."""

    def result(cell, atoms):
        return calculate(eeasisss.write_input(str(tmp_path / "in"), cell, atoms, (30, 230, 100), 8))

    cell, atoms = [np.array(cell) for cell in structure[0]], structure[1]
    right = result(cell, atoms)
    order = list(range(len(atoms)))[::-1]
    assert largest(right, result(cell, [atoms[k] for k in order]), order) < 1e-5
    assert largest(right, result(cell, [(z, places[::-1]) for z, places in atoms])) < 1e-5
    moved = [(z, np.array(places) + [0.37, 0.21, 0.5]) for z, places in atoms]
    assert largest(right, result(cell, moved)) < 1e-5
    moved = [(z, np.array(places) + (k % 3 - 1) * 2 * cell[0] - k * cell[1]) for k, (z, places) in enumerate(atoms)]
    assert largest(right, result(cell, moved)) < 1e-5
    assert largest(right, result([cell[0], cell[1] + 3 * cell[0], cell[2]], atoms)) < 1e-5
    twice = [(z, np.concatenate([places, np.array(places) + cell[0]])) for z, places in atoms]
    assert largest(right, result([2 * cell[0], cell[1], cell[2]], twice)) < 1e-5


def test_types_with_different_atoms(calculate, tmp_path):
    """
    A type can have atoms with different distances of the nearest neighbour. The program only looked at the first one,
    so the order of the atoms changed the result, and the spheres of the others overlapped more than was allowed.
    """
    cell, places = [(6, 0, 0), (0, 6, 0), (0, 0, 30)], [(0, 0, 0), (3, 3, 0)]
    oxygen = [(0, 0, 1.9), (3, 3, 1.6)]
    results = []
    for step in (1, -1):
        path = eeasisss.write_input(
            str(tmp_path / "in"), cell, [(28, places, 0), (8, oxygen[::step], 0)], (50, 50, 1), 4
        )
        results.append(calculate(path))
        assert sum(results[-1].radii) == pytest.approx(1.6 / crystal.BOHR, abs=1e-4)
    assert largest(*results) < 1e-6


# ---------------------------------------------------------------------------------------------------------------------
# the example of the author


def test_example_of_the_author(builds, supplement, tmp_path):
    """
    The untouched program with our densities and the radii of the author gives the tables which he published.

    The example and the tables are read from the file of the user.
    """
    if not bvh.installed():
        pytest.skip("the densities need the programs of Barbieri and Van Hove, type: phaseshifts fetch-bvh")
    with open(supplement, encoding="utf-8") as handle:
        text = handle.read()
    start = text.index("\nSTRUCTURE:") + 1
    example = text[start : text.index("\nSTRUCTURE:", start)]
    radii = [float(word) for word in re.findall(r"(?m)^rmt\(B\)\s*\n\s*([\d. ]+)$", text)[-1].split()]
    lines = example.split("\n")
    end = next(k for k, line in enumerate(lines) if line.strip() == "OPTIONS:")
    for k, radius in enumerate(radii):
        words = lines[end - len(radii) + k].split()
        lines[end - len(radii) + k] = " ".join([words[0], str(radius), str(radius), "0.5", words[4]])
    (tmp_path / "in").write_text("\n".join(lines))
    found = eeasisss.calculate(str(tmp_path / "in"), _record=builds("everything"))
    compared = 0
    for number, atom in enumerate(found.atoms, 1):
        table = re.search(r"(?m)^PS\.%i\.%i\S*[^\n]*\n[^\n]*\n((?:[-\d. ]+\n)+)" % (number_of(atom), number), text)
        if table:
            rows = [line.split() for line in table.group(1).split("\n") if len(line.split()) == 11]
            right = np.array(rows, dtype=float)
            assert np.abs(atom.energies - right[:, 0]).max() < 0.01
            assert own.difference(atom.phases, right[:, 1:]) < 0.001
            compared += right.size
    assert compared > 1000


def number_of(atom):
    return next(z for z in range(1, 93) if crystal.symbol(z) == atom.name.split("_")[0])
