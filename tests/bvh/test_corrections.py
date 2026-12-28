"""
Each correction repairs a fault of the original programs.

Every test compares three builds with an independent answer from solvers.py or from the literature: with all
corrections, without the one of the test, and the untouched programs.
"""

import os
import re
import subprocess
import warnings

import numpy as np
import pytest

import solvers
from phaseshifts import bvh
from phaseshifts.atorb import Atorb
from phaseshifts.bvh import corrections, programs, run

CORE = [(10, 20.0), (4, 1.6)]  # shells of an atom with 14 electrons
FCC = 3.4 * np.array([[0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0]])


def tables(path):
    """Return radii and potential of each atom type from a file for phsh_cav."""
    with open(str(path)) as handle:
        lines = handle.read().split("\n")
    result, place = [], 1
    while place + 1 < len(lines) and lines[place].strip():
        size = int(lines[place + 2])
        result.append(np.array([line.split() for line in lines[place + 3 : place + 3 + size]], dtype=float))
        place += 3 + size
    return result


def errors(crystal, folder, valences=None, **options):
    """Return a function for ``three``: the errors of the muffin-tin zero and of the potential of each atom type."""
    atomic, cluster = crystal.write(folder, valences=valences, **options)
    zero = crystal.zero()

    def calculate():
        found = bvh.cavpot("", 0, atomic, cluster, str(folder / "potential"))
        result = []
        for kind, table in enumerate(tables(folder / "potential")):
            atom = int(np.argmax(crystal.types == kind))
            table = table[table[:, 0] > 0.3]
            right = crystal.around(atom, table[:, 0]) - found
            if valences:
                right += solvers.madelung(crystal, valences, atom, table[:, 0])
            result.append(np.abs(table[:, 1] - right).max())
        return abs(found - zero), max(result)

    return calculate


def test_every_correction_has_a_test():
    names = [name[5:].replace("_", "-") for name in globals() if name.startswith("test_")]
    assert [name for name in corrections.NAMES if name not in names] == []


def test_sign(three, tmp_path):
    """A part of the potential above the muffin-tin zero became attractive."""

    def potential(r):  # like Na in a large sphere on Ni
        return -20 / r * np.exp(-r / 0.6) + 0.6 * np.exp(-((r - 2.9) ** 2))

    path = solvers.write_potential(tmp_path / "in", 2, 11, 3.0, potential, (20, 40, 300), 5)[0]
    right = solvers.spin_mean(potential, 11, 3.0, np.arange(20, 301, 40) / 13.6, 5)
    good, without, original = three("sign", lambda: solvers.difference(bvh.phsh_rel(path)[0].phases, right))
    assert good < 0.003
    assert without > 0.3 and original > 0.3


def _atom(charge, outer, inner, well):
    def potential(r):
        screened = 0.6 * np.exp(-r * inner) + 0.4 * np.exp(-r * outer)
        return -2 * charge / r * screened - well * np.exp(-((r / 3) ** 2))

    return potential


def _write_like_phsh1(path, charge, radius, potential, energies, highest):
    """Write a potential for phsh_rel. The table ends where that of cavpot does, up to 5 % behind the radius."""
    solvers.write_potential(path, 2, charge, radius, potential, energies, highest)
    loucks = np.exp(-8.8 + 0.05 * np.arange(250))
    mesh = 60 * np.exp(0.03125 * np.arange(-420, 1))
    mesh = mesh[: max(np.sum(mesh <= loucks[loucks >= radius][0]), np.sum(mesh < radius) + 1)]
    lines = open(path).read().split("\n")[:2] + ["%4i%10.6f%4i" % (charge, radius, len(mesh))]
    values = ["%14.7E" % (r * potential(r)) for r in mesh]
    with open(path, "w") as handle:
        handle.write("\n".join(lines + ["".join(values[k : k + 5]) for k in range(0, len(values), 5)]) + "\n")


@pytest.mark.parametrize(
    "charge, potential, radius",
    [
        (28, _atom(28, 1.9, 5.0, 0.5), 2.226),  # Ni, the end of the table is 4.5 % above the radius
        (75, _atom(75, 2.0, 7.0, 0.5), 2.678),
        (79, _atom(79, 2.1, 7.0, 0.4), 2.65),
        (82, _atom(82, 2.1, 7.0, 0.4), 1.4),
        (82, _atom(82, 2.1, 7.0, 0.4), 1.411062),  # the last point of the table is 1.4110648
        (82, _atom(82, 2.1, 7.0, 0.4), 1.411065),
        (11, _atom(11, 1.5, 4.0, 0.3), 3.502),
        (8, _atom(8, 1.7, 3.5, 0.6), 1.35),  # the table of phsh1 ends 1.5 % below the radius
        (8, _atom(8, 1.7, 3.5, 0.6), 1.3297),
    ],
)
def test_sphere_radius(three, tmp_path, charge, potential, radius):
    """phsh2rel ends the sphere at the last point of the table. The radius in the file was not used."""
    path = str(tmp_path / "potential")
    _write_like_phsh1(path, charge, radius, potential, (5.0, 15.0, 500.0), 17)
    right = solvers.spin_mean(potential, charge, radius, np.arange(5.0, 501, 15) / 13.6, 17, simple=True)
    good, without, original = [
        solvers.difference(found.phases, right) for found in three("sphere-radius", lambda: bvh.phsh_rel(path)[0])
    ]
    assert good < (0.0004 if radius > 3 else 0.0001)  # the mesh of the program is coarse there above 300 eV
    if abs(radius - 1.411) > 0.001 and radius != 1.3297:  # there the end of the table is close to the radius
        assert without > 0.01 and original > 0.01


@pytest.mark.parametrize("radius", [1.4, 1.411062, 1.411064, 1.411065, 1.415])
def test_energy_of_a_resonance(installed, tmp_path, radius):
    """
    Pb in a small sphere has a resonance for l = 2 at some eV. The phases jump there by pi in less than 0.5 eV, so a
    phase is no measure. The energy of the jump is wrong by 0.0014 eV in the original at the end of its own mesh.
    """
    potential, path = _atom(82, 1.85, 7.0, 0.4), str(tmp_path / "potential")
    _write_like_phsh1(path, 82, radius, potential, (2.5, 0.02, 7.0), 3)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", ".* has a resonance for l =  2")
        found = bvh.phsh_rel(path)[0]

    def place(phases):
        phases = np.unwrap(2 * phases) / 2
        middle = np.argmax(np.diff(phases))
        near = slice(middle - 4, middle + 6)
        assert phases[near][-1] - phases[near][0] > 0.4
        return np.interp(phases[middle], phases[near], found.energies[near]), phases[middle]

    for phases, kappa in ((found.spin_down[:, 2], 2), (found.spin_up[:, 2], -3)):
        right = solvers.dirac(potential, 82, radius, found.energies / 13.6, kappa, simple=True)
        (energy, middle), known = place(phases), np.unwrap(2 * right) / 2
        known += np.pi * np.round((middle - np.interp(energy, found.energies, known)) / np.pi)
        assert abs(np.interp(middle, *_rising(known, found.energies)) - energy) < 0.0003


def _rising(phases, energies):
    """Return the part of a resonance in which the phase rises."""
    middle = np.argmax(np.diff(phases))
    return phases[middle - 6 : middle + 8], energies[middle - 6 : middle + 8]


def _run_alone(folder, *blocks):
    """Start phsh2rel without this package. Return the phases of each block."""
    (folder / "mufftin.d").write_text("".join(blocks))
    subprocess.check_call([programs._executable(bvh.installed()["folder"], "phsh2rel.for")], cwd=str(folder))
    lines = (folder / "phasout").read_text().split("\n")
    starts = [number for number, line in enumerate(lines) if line[:1].isalpha() or line.startswith(" test")] or [0]
    return ["\n".join(lines[a:b]).rstrip() for a, b in zip(starts, starts[1:] + [None])]


@pytest.mark.parametrize("mark", ["%10.1f" % -2, "%10.1f" % -1, "%10.6f" % 7, "%10.0f" % -7e5])
def test_each_atom_has_its_own_mesh(installed, tmp_path, monkeypatch, mark):
    """
    The next atoms had the mesh of the one before, if that one ended at its radius. A negative number in a column of the
    input which the program does not use was the sign for it, and each file can have one there.
    """
    texts, sent = [], []
    for name, values in (("in1", (82, 1.4, _atom(82, 2.1, 7.0, 0.4))), ("in2", (75, 2.6, _atom(75, 2.0, 7.0, 0.5)))):
        _write_like_phsh1(str(tmp_path / name), *values, (20.0, 20.0, 300.0), 7)
        texts.append((tmp_path / name).read_text())
    calculate = run._calculate
    monkeypatch.setattr(run, "_calculate", lambda *a: sent.append(a[2]["mufftin.d"]) or calculate(*a))
    results = [bvh.phsh_rel(str(tmp_path / name))[0].phases for name in ("in1", "in2")]
    lines = texts[0].split("\n")
    lines[2] += "  " + mark
    kinds = [texts[0], texts[1], "\n".join(lines)] + sent  # as in the file of a user, and with the mesh of the package
    alone = [_run_alone(tmp_path, kind)[0] for kind in kinds]
    assert alone[2] == alone[0] and alone[3] != alone[0] and alone[4] != alone[1]
    for order in ([2, 1], [3, 1], [1, 3], [3, 4, 0, 1], [4, 3, 1, 2], [0, 4, 1]):
        assert _run_alone(tmp_path, *[kinds[k] for k in order]) == [alone[k] for k in order], order
    for order in ([0, 1], [1, 0], [1, 1, 0]):
        (tmp_path / "all").write_text("".join(texts[k] for k in order))
        for k, found in zip(order, bvh.phsh_rel(str(tmp_path / "all"))):
            assert (found.phases == results[k]).all()


def test_the_program_alone_keeps_its_mesh(builds, tmp_path, monkeypatch):
    """phaseshifts.phshift2007 gives the program to users. Their files have the potential on the mesh of phsh1."""
    path, texts = str(tmp_path / "mufftin.d"), []
    _write_like_phsh1(path, 82, 1.4, _atom(82, 2.1, 7.0, 0.4), (20.0, 20.0, 300.0), 7)
    for folder in (builds.complete(), builds.without("sphere-radius")):
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", folder)
        subprocess.check_call([programs._executable(bvh.installed()["folder"], "phsh2rel.for")], cwd=str(tmp_path))
        texts.append((tmp_path / "phasout").read_text())
    assert texts[0] == texts[1]


def test_radius_which_does_not_belong_to_the_table(installed, tmp_path):
    """No potential is made for the space behind the table. Only the digits of the radius in the file are rounded."""
    path = str(tmp_path / "potential")
    _write_like_phsh1(path, 82, 1.4, _atom(82, 2.1, 7.0, 0.4), (20.0, 20.0, 300.0), 7)
    text = open(path).read()
    for radius, good in ((1.411065, True), (1.411067, False), (1.455, False), (1.457, False)):
        with open(path, "w") as handle:
            handle.write(text.replace("  1.400000 301", "%10.6f 301" % radius))
        if good:
            assert bvh.phsh_rel(path)[0].phases.shape == (15, 8)
        else:
            with pytest.raises(ValueError, match="the radius %s of 'test' .* its potential, which ends" % radius):
                bvh.phsh_rel(path)


def test_spin_mean(three, tmp_path):
    """The mean of both spins used phases of different branches if they are on two sides of pi/2."""

    def potential(r):  # like Pt
        return -2 * (77 * np.exp(-r / 0.38) + 1) / r * np.exp(-((r / 2.8) ** 4))

    path = solvers.write_potential(tmp_path / "in", 2, 78, 2.6, potential, (5, 5, 300), 4)[0]
    right = solvers.spin_mean(potential, 78, 2.6, np.arange(5, 301, 5) / 13.6, 4)
    good, without, original = three("spin-mean", lambda: bvh.phsh_rel(path)[0])
    assert solvers.difference(good.phases, right) < 0.01
    assert solvers.difference(without.phases, right) > 0.5 and solvers.difference(original.phases, right) > 0.5
    # the phases of the spins belong to the mean
    l = np.arange(5)
    mean = ((l + 1) * good.spin_up + l * good.spin_down) / (2 * l + 1)
    assert solvers.difference(mean, good.phases) < 2e-5
    assert without.spin_up is None and without.corrections == "without spin-mean"


def test_neighbour_integral(three, tmp_path):
    """The integral over the density of a neighbour had wrong weights at its ends."""
    crystal = solvers.Crystal(FCC, [[0, 0, 0]], [0], [[(10, 20.0), (4, 1.6)]], [2.3])
    good, without, original = [result[1] for result in three("neighbour-integral", errors(crystal, tmp_path))]
    assert good < 0.0015
    assert without > 0.01 and original > 0.005


def test_neighbour_shells(three, tmp_path):
    """Only the first 30 shells of neighbours were used, also if atoms behind them have an effect."""
    wide = [(10, 20.0), (3, 1.2), (1, 0.6)]
    sites = [[0, 0, 4.2 * k] for k in range(10)]
    crystal = solvers.Crystal([[4.2, 0, 0], [0, 4.2, 0], [0, 0, 42.0]], sites, range(10), [wide] * 10, [2.0] * 10)
    good, without, original = [result[1] for result in three("neighbour-shells", errors(crystal, tmp_path))]
    assert good < 0.002
    assert without > 0.02 and original > 0.02


def test_precision(builds, monkeypatch, tmp_path):
    """
    Single precision changes the last digits of the potential.

    An option, because this is smaller than the error of the method. The error of phsh_cav for Ni in a crystal like NiO
    is 0.0045 rad and 0.0028 with the option. Near the nucleus the method is exact, so the digits can be compared there.
    """
    crystal = solvers.Crystal(6 * np.eye(3), [[0, 0, 0], [3, 3, 3]], [0, 0], [[(60, 20.0), (10, 1.6), (4, 0.8)]], [2.4])
    atomic, cluster = crystal.write(tmp_path, form=2)
    radii = 60 * np.exp(0.03125 * np.arange(-420, -270))

    def calculate():
        bvh.cavpot("-1", 1, atomic, cluster, str(tmp_path / "potential"))
        lines = (tmp_path / "potential").read_text().split("\n")[3:33]
        values = np.array([line[k : k + 14] for line in lines for k in range(0, 70, 14)], dtype=float)
        return np.abs(values - radii * (crystal.around(0, radii) + 1)).max()

    errors = []
    for folder in (builds.extra("precision"), builds.complete()):
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", folder)
        errors.append(calculate())
    assert errors[0] < 7e-5 and 1.5e-4 < errors[1] < 3e-4


def test_density(three, tmp_path):
    """Hundreds of atoms with a small charge changed the potential."""
    crystal = solvers.Crystal(FCC, [[0, 0, 0]], [0], [[(2, 140.0), (60, 30.0), (10, 3.0), (2, 1.3)]], [2.6])
    good, without, original = [result[1] for result in three("density", errors(crystal, tmp_path))]
    assert good < 0.002
    assert without > 2 * good and original > 2 * good


@pytest.mark.parametrize("steps", [6, 20])
def test_cell(three, tmp_path, steps):
    """The program missed neighbours if the vectors of the cell are oblique."""
    crystal = solvers.Crystal([FCC[0], FCC[1] + steps * FCC[0], FCC[2]], [[0, 0, 0]], [0], [CORE], [2.3])
    good, without, original = [result[1] for result in three("cell", errors(crystal, tmp_path))]
    assert good < 0.0015
    assert without > 0.01 and original > 0.01


@pytest.mark.parametrize("case", ["behind the cell", "oblique", "sphere over the upper side"])
def test_muffin_tin_zero(three, tmp_path, case):
    """The mean between the spheres depended on the description of the cell."""
    if case == "oblique":
        # the correction "cell" also helps the program here, so the rest is the error of its few points
        crystal = solvers.Crystal([FCC[0], FCC[1], FCC[2] + 8 * FCC[0] + 8 * FCC[1]], [[0, 0, 0]], [0], [CORE], [2.3])
    else:
        heights = [-4.6667, -9.3333, -14.0] if case == "behind the cell" else [4.6667, 9.3333, 13.9]
        cell = [[4.7, 0, 0], [0, 4.7, 0], [0, 0, 14.0]]
        crystal = solvers.Crystal(cell, [[0, 0, z] for z in heights], [0] * 3, [CORE], [2.2])
    good, without, original = [result[0] for result in three("muffin-tin-zero", errors(crystal, tmp_path))]
    assert good < 0.001
    assert without > 0.01 and original > (0.2 if case == "oblique" else 0.02)


@pytest.mark.filterwarnings("ignore:The program takes a positive valence")
@pytest.mark.parametrize("types", [2, 8])
def test_madelung(three, tmp_path, types):
    """The potential of charged atoms was only right for the first atom type."""
    a, half = 7.9, 3.95
    sites = [[0, 0, 0], [half, half, 0], [half, 0, half], [0, half, half]]
    sites += [[half, 0, 0], [0, half, 0], [0, 0, half], [half, half, half]]
    kinds = [0] * 4 + [1] * 4 if types == 2 else list(range(8))
    shells = [CORE, [(2, 12.0), (6, 2.0)]] if types == 2 else [CORE] * 4 + [[(2, 12.0), (6, 2.0)]] * 4
    radii = [2.2, 1.6] if types == 2 else [2.2] * 4 + [1.6] * 4
    valences = [1.0, -1.0] if types == 2 else [1.0] * 4 + [-1.0] * 4
    crystal = solvers.Crystal(np.eye(3) * a, sites, kinds, shells, radii)
    good, without, original = [result[1] for result in three("madelung", errors(crystal, tmp_path, valences))]
    assert good < 0.002
    assert without > 1 and original > 1


def test_cell_with_a_charge(builds, tmp_path, monkeypatch):
    """
    One charged atom in a simple cubic cell. A constant density makes the cell neutral.

    The potential of all other charges at the atom is a constant from the literature, -2.837297 / a.
    """
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.complete())
    a, radius, valence = 7.0, 2.5, 0.5
    crystal = solvers.Crystal(np.eye(3) * a, [[0, 0, 0]], [0], [CORE], [radius])
    found = []
    for valences in ([valence], [0.0]):
        atomic, cluster = crystal.write(tmp_path, valences=valences)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            bvh.cavpot("", 0, atomic, cluster, str(tmp_path / "potential"))
        found.append(tables(tmp_path / "potential")[0])
    r, change = found[0][:, 0], found[0][:, 1] - found[1][:, 1]
    chosen = (r > 0.5) & (r < radius)  # nearer to the nucleus the five digits of the radius are not enough
    volume = 4 * np.pi / 3 * radius**3
    inside = 2 * np.pi * radius**2 - 2.837297 / a * volume + 8 * np.pi**2 * radius**5 / (15 * a**3)
    right = 2 * valence * (1 / r - 2.837297 / a + 2 * np.pi * r**2 / (3 * a**3) + inside / (a**3 - volume))
    assert np.abs(change - right)[chosen].max() < 0.0002


def test_radius_on_mesh(three, tmp_path):
    """A muffin-tin radius on a point of the mesh gave a division by zero, and wrong phases without an error."""
    radius = 2.0138  # the file of phsh1 has the point 0.20138E+01

    def potential(r):
        return -28 / r * np.exp(-r / 0.35)

    path = solvers.write_potential(tmp_path / "in", 0, 14, radius, potential)[0]

    def calculate():
        try:
            found = bvh.phsh_cav(path)[0]
        except bvh.ProgramError as error:
            return error
        chosen = found.energies > 40
        right = [solvers.schroedinger(potential, 14, radius, found.energies[chosen] / 13.605, l) for l in range(4)]
        return solvers.difference(found.phases[chosen, :4], np.array(right).T)

    good, without, original = three("radius-on-mesh", calculate)
    assert good < 0.003
    for result in (without, original):
        assert isinstance(result, bvh.ProgramError) or result > 0.05


def test_long_tables(three, tmp_path):
    """phsh2wil read only 200 points, so it lost the potential behind 3.158 Bohr radii."""

    def potential(r):
        return -110 / r * np.exp(-r / 0.45) - 1.5 * np.exp(-((r / 3.9) ** 8))

    path = solvers.write_potential(tmp_path / "in", 1, 55, 4.0, potential)[0]

    def calculate():
        found = bvh.phsh_wil(path)[0]
        chosen = found.energies > 40
        right = [solvers.schroedinger(potential, 55, 4.0, found.energies[chosen] / 13.605, l) for l in range(5)]
        return solvers.difference(found.phases[chosen, :5], np.array(right).T)

    good, without, original = three("long-tables", calculate)
    assert good < 0.004
    assert without > 0.01 and original > 0.01


@pytest.mark.parametrize("ratio", [0.3, 0.9, 0.99])
def test_mixing(three, tmp_path, ratio):
    """With a mixing ratio near 1 the atomic program stopped before the end. Known: <r> of helium, 0.92727."""
    name = tmp_path / "density"
    lines = ["i", "2 1000", "d", "0", "x", "0.0", "a", "0 1 %g 0.0005 100" % ratio, "1 0 0 -0.5 1 2.0"]
    (tmp_path / "in").write_text("\n".join(lines + ["w", str(name), "q"]) + "\n")

    def calculate():
        bvh.hartfock(str(tmp_path / "in"))
        text = name.read_text().split("\n")
        first, last = [float(text[3][k : k + 15].replace("D", "E")) for k in (0, 15)]
        count = int(text[3][30:35])
        r = first * (last / first) ** (np.arange(1, count + 1) / float(count))
        return abs(np.dot(np.array(text[4 : 4 + count], float), r * r) * np.log(last / first) / count / 2 - 0.92727)

    good, without, original = three("mixing", calculate)
    assert good < 1e-4
    assert ratio == 0.3 or without > 1e-3 and original > 1e-3


CORES = {2: "1s2", 10: "1s2 2s2 2p6", 18: "1s2 2s2 2p6 3s2 3p6"}
CORES[54] = CORES[18] + " 3d10 4s2 4p6 4d10 5s2 5p6"


def levels(text):
    """Return the lines "n l m j s q" for shells like 2p4, with both j as in the input files of this package."""
    result = []
    for n, letter, q in re.findall(r"(\d)(\w)([\d.]+)", text):
        l = "spdf".index(letter)
        for j, states in ((l - 0.5, 2 * l), (l + 0.5, 2 * l + 2)):
            if states:
                result.append("%s %i 0 %.1f 1 %.8f" % (n, l, -j, float(q) * states / (4 * l + 2)))
    return result


def free_atom(charge, lines, exchange=0.0, points=1000, relativistic=0):
    """Return the total energy, the levels and the density of an atom. The energy is infinite without a result."""
    text = ["i", "%i %i" % (charge, points), "d", "%i" % relativistic, "x", "%.1f" % exchange, "a"]
    text += ["0 %i 0.3 0.000001 100" % len(lines)] + lines + ["w", "density", "q", ""]
    text = "\n".join(text)
    limit = run._limit_of_rounds(run.atom.AtomInput(text))
    try:
        results, output = run._calculate(programs.require(), "phsh0.for", {"atorb": text}, watch=limit)
    except bvh.ProgramError as error:
        assert "the atom does not settle" in str(error)
        return np.inf, None, None
    energy = [re.search(r"-\d+\.\d{6}", line).group() for line in output if "TOTAL ENERGY" in line]
    if not energy:
        return np.inf, None, None
    return float(energy[0]), [float(line.split()[-1]) for line in output if "/2" in line], results["density"]


# The energies of single terms are the limits of Bunge, Barrientos and Bunge, At. Data Nucl. Data Tables 53, 113 (1993),
# with the outer level. One electron or one hole in a shell has only one term. The others are the means of all terms
# from table I of J. B. Mann, LA-3690, Los Alamos (1967), which has seven digits in Rydberg.
@pytest.mark.parametrize(
    "charge, core, outer, right, level",
    [
        (3, 2, "2s1", -7.432726924, -0.196323),
        (5, 2, "2s2 2p1", -24.52906069, -0.309856),
        (9, 2, "2s2 2p5", -99.40934928, -0.730018),
        (13, 10, "3s2 3p1", -241.8767070, -0.209951),
        (17, 10, "3s2 3p5", -459.4820719, -0.506400),
        (21, 18, "4s2 3d1", -759.7357123, None),
        (29, 18, "3d10 4s1", -1638.963723, -0.238481),
        (6, 2, "2s2 2p2", -75.31940 / 2, None),
        (7, 2, "2s2 2p3", -108.5923 / 2, None),
        (8, 2, "2s2 2p4", -149.5384 / 2, None),
        (22, 18, "4s2 3d2", -1696.740 / 2, None),
        (26, 18, "4s2 3d6", -2524.582 / 2, None),
        (28, 18, "4s2 3d8", -3013.632 / 2, None),
        (59, 54, "6s2 4f3", -17842.13 / 2, None),
    ],
)
def test_open_shells(three, charge, core, outer, right, level):
    """Each electron in a partly filled shell also repelled itself. Known: energies of the Hartree-Fock limit."""
    lines = levels(CORES[core] + " " + outer)
    points = 4000 if charge < 30 else 1000
    good, without, original = three("open-shells", lambda: free_atom(charge, lines, points=points)[:2])
    assert abs(good[0] / right - 1) < (1e-6 if charge < 30 else 5e-6)
    assert level is None or abs(good[1][-1] - level) < 2e-4
    for energy, _ in (without, original):
        assert energy - right > 0.03


def test_part_of_an_electron(installed):
    """
    The energy is a straight line between whole numbers of electrons, and a part of one electron is alone.

    The electrons of these ions do not disturb each other much, so their orbitals are the same for each number.
    """
    for shell, last in (("1s", 2), ("2p", 6), ("3d", 6)):
        energies = [free_atom(80, levels(shell + "%.1f" % (half / 2.0)))[0] for half in range(1, 2 * last + 1)]
        whole = [0.0] + energies[1::2]
        for half, before, after in zip(energies[::2], whole, whole[1:]):
            assert abs(half - (before + after) / 2) < 0.03
        # the energy of one pair. With q (q - 1) / 2 pairs the half numbers would be wrong by one eighth of it
        assert whole[2] - 2 * whole[1] > 4
    # half of the electron of H in each spin. Without the minus sign both are single orbitals, as in the original
    halves = [["1 0 0 %s 1 0.5" % j, "1 0 0 %s -1 0.5" % j] for j in ("-0.5", "0.5")]
    assert np.abs(np.array([free_atom(1, lines)[0] for lines in halves]) - (-0.5, -0.357708)).max() < 1e-4


@pytest.mark.parametrize("shares", [(3.2, 4.8), (3.19999999, 4.8), (3.2, 4.80000001), (2.66666667, 5.33333333)])
def test_rounding_of_a_whole_number(installed, shares):
    """The part of the pairs is found with the whole number below q. A rounding error of q must not be a jump."""
    core = levels(CORES[18] + " 4s2")
    right = free_atom(28, core + ["3 2 0 -2.5 1 8.0"])[0]
    found = free_atom(28, core + ["3 2 0 -%.1f 1 %.8f" % line for line in zip((1.5, 2.5), shares)])[0]
    assert abs(found - right) < 5e-5


@pytest.mark.parametrize(
    "electrons, ways",
    [
        # one electron: also without the minus sign, where the program has never let it repel itself
        (1, ["2 1 0 0.5 1 0.3333|2 1 0 1.5 1 0.6667", "2 1 0 1.5 1 1.0", "2 1 0 -1.5 1 1.0", "2 1 0 -0.5 1 1.0"]),
        # one line for both j or only one j, up and down in own lines, and without the minus sign. There the first line
        # has less than one electron, so the program takes it as a single orbital and the second one as a mean
        (2, ["2 1 0 -1.0 1 2.0", "2 1 0 -0.5 1 2.0", "2 1 0 -1.5 1 1.0|2 1 0 -1.5 -1 1.0"]),
        (2, ["2 1 0 0.5 1 0.6667|2 1 0 1.5 1 1.3333", "2 1 0 1.5 1 1.3333|2 1 0 0.5 1 0.6667"]),
    ],
)
def test_other_input_for_the_same_shell(installed, electrons, ways):
    core = levels("1s2 2s2")
    right = free_atom(4 + electrons, core + levels("2p%i" % electrons))[0]
    for way in ways:
        assert abs(free_atom(4 + electrons, core + way.split("|"))[0] - right) < 1e-5


def test_a_level_without_electrons_changes_nothing(installed):
    """Three single orbitals of nitrogen with equal spins. An empty line with a minus sign made a mean of them."""
    lines = levels("1s2 2s2") + ["2 1 %i 1.5 1 1.0" % m for m in (1, 0, -1)]
    energies = [free_atom(7, lines + more)[0] for more in ([], ["2 1 0 -0.5 -1 0.0"], ["2 1 0 -1.5 1 0.0"])]
    # the ground term of nitrogen: C. F. Bunge, J. A. Barrientos and A. V. Bunge (1993). The mean has -54.2960
    assert energies[0] == energies[1] == energies[2] and abs(energies[0] + 54.40093421) < 2e-4


@pytest.mark.parametrize(
    "charge, lines, exchange",
    [
        (18, levels(CORES[18]), 0.0),  # full shells
        (54, levels(CORES[54]), 0.0),
        (18, [line.replace("-", "") for line in levels(CORES[18])], 0.0),
        # A local exchange is made for a potential which has the electron itself, so nothing is missing there
        (13, levels(CORES[10] + " 3s2 3p1"), 1.0),
        (26, levels(CORES[18] + " 4s2 3d6"), -0.7),
        (6, levels("1s2 2s2") + ["2 1 0 0.5 1 0.6667", "2 1 0 1.5 1 1.3333"], 1.0),
        # single orbitals, nitrogen with three equal spins
        (7, levels("1s2 2s2") + ["2 1 %i 1.5 1 1.0" % m for m in (1, 0, -1)], 0.0),
    ],
)
@pytest.mark.parametrize("relativistic", [0, 1])
def test_open_shells_do_not_change_other_atoms(builds, monkeypatch, charge, lines, exchange, relativistic):
    """All digits are equal. "old-tail" changes the last ones, so the untouched program is compared without it."""
    only_this = builds.without("old-tail", "moving-nodes")
    for pair in ((only_this, builds.original()), (builds.complete(), builds.without("open-shells"))):
        results = []
        for folder in pair:
            monkeypatch.setenv("PHASESHIFTS_BVH_DIR", folder)
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", "The phase shift programs in")
                results.append(free_atom(charge, lines, exchange=exchange, relativistic=relativistic))
        assert results[0] == results[1]
    assert results[0][2]


def test_old_tail(three):
    """
    Behind its end 1s kept the values of the round before, and for a heavy atom each round made them larger.

    Known: the series -Z^2 + 5 Z / 8 - 0.1110 for the Hartree-Fock energy of two electrons. The next part is 0.001 / Z.
    """
    right, meshes = -(80**2) + 5 * 80 / 8.0 - 0.1110, range(950, 1000, 5)

    def error(points):
        return abs(free_atom(80, levels("1s2"), points=points)[0] - right)

    # which meshes are wrong depends on the compiler. Here 28 of the 50 from 950 to 999 are
    good, without, original = three("old-tail", lambda: [error(points) for points in meshes])
    assert max(good) < 0.003
    assert max(without) > 1 and max(original) > 1


def test_an_atom_does_not_change_the_next_one(builds, tmp_path, monkeypatch):
    """
    The last three points of a wave function were those of the atom before in the same input, if its mesh was larger.

    Known: the same atom alone in its input. H after U had the energy -0.456 and not -0.500.
    """
    atoms = [("Au", 1000, True), ("H", 500, True), ("He", 2000, False), ("H", 1000, False)]
    texts = []
    for number, (element, points, relativistic) in enumerate(atoms):
        name = Atorb.gen_input(
            element, ngrid=points, rel=relativistic, atorb_file=str(tmp_path / "in"), output="at_%i" % number
        )
        with open(name) as handle:
            texts.append(handle.read())
    texts.append("\n".join(text.rstrip().rstrip("q") for text in texts) + "q\n")

    def densities(text):
        task = run.atom.AtomInput(text)
        results, _ = run._calculate(programs.require(), "phsh0.for", {"atorb": task.text})
        return [results[short] for short, _, _ in task.files]

    same = []
    for folder in (builds.complete(), builds.without("old-tail")):
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", folder)
        alone = [densities(text)[0] for text in texts[:-1]]
        same.append([one == other for one, other in zip(alone, densities(texts[-1]))])
    assert same == [[True] * 4, [True, False, True, False]]


def test_a_pseudo_atom_does_not_change_the_next_one(builds, monkeypatch):
    """The command v also writes a d potential. Al has no d level, and got the one of the Zn before it in the input."""

    def pseudo(charge, core, outer, commands=""):
        """Return the input of a pseudo atom with these outer levels, all with the radius 2."""
        first, lines = len(levels(core)) + 1, levels(core + " " + outer)
        text = ["i", "%i 1000" % charge, "d", "1", "x", "0.0", "a", "0 %i 0.5 0.0005 100" % len(lines)] + lines
        text += ["c", "0.0 1.0 1.0 1.0", "p", "%i 0.0 10.0" % first] + ["2.0 1.0"] * (len(lines) - first + 1)
        return "\n".join(text + ["w", "at_%i" % charge, commands])

    alone = pseudo(13, CORES[10], "3s2 3p1", "v\nq\n")
    both = pseudo(30, CORES[18], "3d10 4s2") + alone
    same = []
    for folder in (builds.complete(), builds.without("old-tail")):
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", folder)
        results = []
        for text in (alone, both):
            task = run.atom.AtomInput(text)
            results.append(run._calculate(programs.require(), "phsh0.for", {"atorb": task.text})[0])
        same.append([results[0][name] == results[1][name] for name in ("fort.10", "fort.11", "fort.12")])
    assert same == [[True, True, True], [True, True, False]]


@pytest.mark.parametrize("element", ["Ra", "U", "Lr"])
def test_moving_nodes(builds, tmp_path, monkeypatch, element):
    """
    A node beside a point of the mesh changed the sign of this point in each round, so these atoms never came to an end.

    Known: the energy with 1010 points, where they end without the correction. Near meshes differ by up to 0.045.
    """
    monkeypatch.chdir(tmp_path)

    def energy(points):
        name = Atorb.gen_input(element, ngrid=points, atorb_file="in", output="density")
        with open(name) as handle:
            task = run.atom.AtomInput(handle.read())
        limit = run._limit_of_rounds(task)
        _, output = run._calculate(programs.require(), "phsh0.for", {"atorb": task.text}, watch=limit)
        return [float(re.search(r"-\d+\.\d{6}", line).group()) for line in output if "TOTAL ENERGY" in line][0]

    without = builds.without("moving-nodes")
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", without)
    right = energy(1010)
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.complete())
    assert abs(energy(1000) - right) < 0.05
    # the changes of the other two are as small as the tolerance, so without the correction it depends on the compiler
    if element == "U":
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", without)
        stopped = pytest.raises(bvh.ProgramError, match="does not settle on this mesh. It was stopped after 501 rounds")
        with pytest.warns(UserWarning, match="built without moving-nodes"), stopped:
            bvh.hartfock("in")
        assert os.listdir(".") == ["in"]


@pytest.mark.parametrize("element", ["Cu", "Yb", "Au"])
def test_other_atoms_settle_as_before(builds, tmp_path, monkeypatch, element):
    """All digits are equal. In Yb one sign changes 17 times before the end, more than in all other elements."""
    name = Atorb.gen_input(element, atorb_file=str(tmp_path / "in"), output="out")
    with open(name) as handle:
        text = run.atom.AtomInput(handle.read()).text
    results = []
    for folder in (builds.complete(), builds.without("moving-nodes")):
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", folder)
        results.append(run._calculate(programs.require(), "phsh0.for", {"atorb": text}))
    assert results[0] == results[1] and "TOTAL ENERGY" in "".join(results[0][1])


def test_larger_cells(builds, tmp_path, monkeypatch):
    """
    More than 40 atoms or 10 types overwrite other variables of the original, which has no check.

    What happens depends on the compiler: a potential which is wrong by 0.2 Ry, NaN, a file without numbers or a crash.
    Here a simple crystal is described as a row of 80 cells.
    """
    size = 80
    sites = [[0, 0, 5.0 * k] for k in range(size)]
    crystal = solvers.Crystal([[5.0, 0, 0], [0, 5.0, 0], [0, 0, 5.0 * size]], sites, [0] * size, [CORE], [2.3])
    atomic, cluster = crystal.write(tmp_path)
    radii = np.exp(-8.8 + 0.05 * np.arange(155, 190))
    right = crystal.around(0, radii)
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.extra("larger-cells"))
    zero = bvh.cavpot("", 0, atomic, cluster, str(tmp_path / "potential"))
    assert np.abs(tables(tmp_path / "potential")[0][155:190, 1] + zero - right).max() < 0.0015
    # the untouched program, without our check of the size
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.original())
    files = {"atomic.i": open(atomic).read(), "cluster.i": open(cluster).read()}
    try:
        results, lines = run._calculate(bvh.installed(), "phsh1.for", files, "0\n")
    except bvh.ProgramError as error:
        assert "crashed" in str(error)
    else:
        (tmp_path / "original").write_text(results["mufftin.d"])
        try:
            wrong = tables(tmp_path / "original")[0][155:190, 1] + float(lines[-1]) - right
        except (IndexError, ValueError):
            wrong = np.array([np.nan])
        assert not np.abs(wrong).max() < 0.1
    with pytest.raises(bvh.ProgramError, match="space for 40 atoms"):
        bvh.cavpot("", 0, atomic, cluster)


def test_larger_cells_do_not_change_small_ones(builds, tmp_path, monkeypatch):
    """All files are equal to the last digit."""
    crystal = solvers.Crystal(FCC, [[0, 0, 0], [3.4, 0, 0]], [0, 1], [CORE, [(2, 12.0), (6, 2.0)]], [2.0, 1.3])
    found = []
    for folder in (builds.extra("larger-cells"), builds.complete()):
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", folder)
        for form in range(3):
            atomic, cluster = crystal.write(tmp_path, form=form)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                bvh.cavpot("", 0, atomic, cluster, str(tmp_path / "potential"))
            found.append((tmp_path / "potential").read_bytes())
    assert found[:3] == found[3:]
