"""The result of a calculation must not depend on the calculations before it in the same process.

The compiled library kept its local arrays and common blocks between two calls. A value which was read before it was
set then had the value of the calculation before, and in a new process it had another one. Now each calculation has its
own process. Each case below runs in a new process, after all other cases, and after itself. All files which it writes
and the messages of its errors must be the same, byte for byte.
"""

import json
import math
import subprocess
import sys

import pytest

from phaseshifts.atorb import Atorb
from phaseshifts.lib import libphsh

# run the cases in the given order, each in its own folder
RUN = """
import json, os, sys
from phaseshifts.lib import libphsh
folder = os.getcwd()
for index, steps in enumerate(json.load(sys.stdin)):
    os.mkdir(os.path.join(folder, str(index)))
    os.chdir(os.path.join(folder, str(index)))
    for routine, arguments, files in steps:
        for name, text in files.items():
            with open(name, "w") as handle:
                handle.write(text)
        try:
            value = getattr(libphsh, routine)(*arguments)
        except ValueError as error:
            value = "error: " + str(error)
        with open("value-" + routine, "w") as handle:
            handle.write(str(value))
"""

LEVELS = {
    "C": ["6", "1 0 0 -0.5 1 2.0", "2 0 0 -0.5 1 2.0", "2 1 1 -0.5 1 0.66667", "2 1 1 -1.5 1 1.33333"],
    "Al": ["13", "1 0 0 -0.5 1 2.0", "2 0 0 -0.5 1 2.0", "2 1 1 -1.0 1 6.0", "3 0 0 -0.5 1 2.0", "3 1 1 -1.0 1 1.0"],
    # levels with their own m, as from the option of the input files for open shells
    "C-m": ["6"]
    + ["%i %i %i -0.5 1 1.0" % level for level in 2 * [(1, 0, 0)] + 2 * [(2, 0, 0)] + [(2, 1, 0), (2, 1, 1)]],
}
PSEUDO = ["p", "4 0.0 10.0", "2.0 1.0", "2.0 1.0"]


def write_potential(unit):
    return ["g", str(unit), " one", " two", " three"]


def atom(element, before=(), after=(), rel=0, exchange="1.0d0", nr=600):
    """Input of the atomic program with lines before and after the calculation of the atom."""
    charge, levels = LEVELS[element][0], LEVELS[element][1:]
    lines = ["i", "%s %i" % (charge, nr), "d", str(rel), "x", exchange] + list(before)
    lines += ["a", "0 %i 0.5 0.0005 100" % len(levels)] + levels + list(after)
    return "\n".join(lines + ["w", "density", "q"]) + "\n"


def atomic(text):
    return [["hartfock", ["input"], {"input": text}]]


MESH = [math.exp(0.05 * index - 8.8) for index in range(250)]
FCC = [(0.0, 0.5, 0.5), (0.5, 0.0, 0.5), (0.5, 0.5, 0.0)]


def fortran(values, width="%14.5E"):
    """The values in lines with five columns."""
    texts = [width % value for value in values]
    return ["".join(texts[start : start + 5]) for start in range(0, len(texts), 5)]


def relativistic_file():
    """Density of a hydrogen-like helium atom on the mesh of the atomic program."""
    lines = ["RELA", "He", "   0", "%15.8E%15.8E%5i%5.2f" % (5.0e-5, 500.0, 1000, 2.0)]
    radii = [5.0e-5 * 1.0e7 ** (index / 1000.0) for index in range(1, 1001)]
    return lines + ["%15.10f" % (8 * 1.7**3 * r * r * math.exp(-3.4 * r)) for r in radii]


def clementi_file(show=0):
    """Density of a helium atom from one Slater function."""
    return [
        "CLEM",
        "He",
        "%4i" % show,
        "   1",
        "   1",
        "%4i%11.5f" % (1, 1.7),
        "   0",
        "%11.5f" % 1,
        "%11.5f" % 1,
        "  -1",
        "   0",
    ]


def herman_file(show=0):
    """Density of a hydrogen-like helium atom on the mesh of Herman and Skillman."""
    step, radii = 0.005 * 0.88534138 / 2.0 ** (1.0 / 3.0), [0.0]
    for index in range(2, 201):
        step *= 2 if index % 40 == 2 else 1
        radii.append(radii[-1] + step)
    lines = ["HERM", "He", "%9.4f" % 2.0, "%4i" % show, "  40", "   1", "%4i%4i%9.4f" % (0, 200, 1.0)]
    return lines + fortran([2 * 1.7**1.5 * r * math.exp(-1.7 * r) for r in radii], "%9.4f")


def potential_file(points=190):
    """The potential of an atom, which the program uses instead of a density."""
    values = [-4.0 * math.exp(-1.2 * r) / r for r in MESH]
    return ["POTE", " 250"] + fortran(MESH) + ["%4i" % points] + fortran(values[:points])


def cluster(types, nform=2, alpha=0.6667, nh=4, edge=5.0):
    """Input of the muffin-tin program for an fcc cell. A type is a list (charge, valence, radius, position)."""
    lines = ["cluster", "%8.4f" % edge] + ["%8.4f%8.4f%8.4f" % vector for vector in FCC] + ["%4i" % len(types)]
    for charge, valence, radius, position in types:
        lines += ["He", "%4i%8.4f%8.4f%8.4f" % (1, charge, valence, radius), "%8.4f%8.4f%8.4f" % position]
    return "\n".join(lines + ["%4i" % nform, "%8.4f" % alpha, "%4i" % nh]) + "\n"


def helium(valence=0.0, radius=1.0, place=0.0):
    return 2.0, valence, radius, (place, place, place)


PHASE_SHIFTS = {0: "phsh_cav", 1: "phsh_wil", 2: "phsh_rel"}


def crystal(atom_lines, text, nform, slab=0, zero=""):
    """The muffin-tin program and the program for the phase shifts of this format."""
    files = {"atomic": "\n".join(atom_lines) + "\n", "cluster": text}
    return [
        ["cavpot", [zero, slab, "atomic", "cluster", "mufftin", "mtz", "info"], files],
        [PHASE_SHIFTS[nform], ["mufftin", "phases", "plot", "log"], {}],
    ]


WILLIAMS_MESH = [r for r in MESH if r < 2.4]


def williams(header, types, points=len(WILLIAMS_MESH)):
    """Input of the program of Williams with the lines NL2 and NL16 and an attractive potential for each type."""
    lines = [" &NL2 %s &end" % header]
    for number, values in enumerate(types):
        lines.append(" &NL16 %s &end" % values)
        lines += ["%14.5E%14.5E" % (r, -(20 + number) * math.exp(-r)) for r in WILLIAMS_MESH[:points]] + ["%14.5E" % -1]
    return [["phsh_wil", ["mufftin", "phases", "plot", "log"], {"mufftin": "\n".join(lines) + "\n"}]]


def relativistic(lmax=12, points=311, step=5.0):
    """Input of the relativistic program for the phase shifts."""
    radii = [60.0 * math.exp(0.03125 * (index - 420)) for index in range(points)]
    lines = [
        "He",
        "%12.4E%12.4E%12.4E    %3i    %12.4E" % (20.0, step, 100.0, lmax, -1.0),
        "%4i%10.6f%4i" % (2, 1.9, points),
    ]
    lines += fortran([-40 * math.exp(-r) for r in radii], "%14.7E")
    return [["phsh_rel", ["mufftin", "phases", "plot", "log"], {"mufftin": "\n".join(lines) + "\n"}]]


CASES = {
    # the atomic program: all commands
    "atom": atomic(atom("C")),
    "relativistic atom": atomic(atom("C", rel=1, exchange="-0.7")),
    "Hartree-Fock": atomic(atom("C", ["u", "1"], exchange="0.0")),
    "levels with m": atomic(atom("C-m", exchange="0.0")),
    "relativistic levels with m": atomic(atom("C-m", exchange="0.0", rel=1)),
    "pseudopotential": atomic(atom("Al", (), PSEUDO + ["v", "V"] + write_potential(30))),
    "core polarisation": atomic(
        atom("Al", (), ["c", "0.5 1.0 1.2 1.5"] + PSEUDO + ["v", "V"] + write_potential(31), rel=1)
    ),
    "no pseudopotential": atomic(atom("Al", (), ["v", "V"] + write_potential(32))),
    "atom of a pseudopotential": atomic(
        atom("Al", (), PSEUDO + ["a", "0 2 0.5 0.0005 100", "1 0 0 -0.5 1 2.0", "2 1 1 -1.0 1 1.0"])
    ),
    "second atom": atomic(
        atom("Al", (), ["c", "0.5 1.0 1.0 1.0"] + atom("Al", (), PSEUDO + ["v"], nr=500).split("\n")[:-4])
    ),
    "frozen levels": atomic(atom("Al", (), ["a", "4 5 0.5 0.0005 100", "3 1 1 -1.0 1 0.5"])),
    "no mesh": atomic("a\n0 1 0.5 0.0005 100\n1 0 0 -0.5 1 2.0\nw\ndensity\nq\n"),
    # the program of Williams: values which are not in the input
    "Williams without NRR": williams("IP=1", ["Z=20.0,RT=2.2"]),
    "Williams without Z": williams("NRR= 1", ["RT=2.2"]),
    "Williams without RT": williams("NRR= 1", ["Z=20.0"]),
    "Williams without phases": williams("IP=0,NRR= 1", ["Z=20.0,RT=2.2,NE=20"]),
    "Williams with a plot": williams("IP=3,NRR= 1", ["Z=20.0,RT=2.2,NE=20"]),
    "Williams with other energies": williams("NRR= 2", ["Z=20.0,RT=2.2,NE=5", "Z=21.0,RT=2.2,NE=9"]),
    "Williams with other lmax": williams("NRR= 2", ["Z=20.0,RT=2.2,NL=5", "Z=21.0,RT=2.2,NL=9"]),
    "Williams with three points": williams("NRR= 1", ["Z=20.0,RT=2.2"], points=3),
    # the relativistic program: fewer phases or points than usual
    "few phases": relativistic(lmax=3),
    "too few points": relativistic(points=5),
    "too many energies": relativistic(step=0.1),
}

# the muffin-tin program: all formats of the density and of the output, and both kinds of exchange
for _format, _name in PHASE_SHIFTS.items():
    _two = [helium(), helium(0.0, 1.2, 0.5)]
    CASES["RELA " + _name] = crystal(relativistic_file(), cluster([helium()], _format), _format)
    CASES["CLEM " + _name] = crystal(clementi_file(1) + clementi_file(), cluster(_two, _format, 1.0), _format)
    CASES["HERM " + _name] = crystal(herman_file(1) + relativistic_file(), cluster(_two, _format), _format)
    CASES["ions " + _name] = crystal(
        clementi_file() + herman_file(), cluster([helium(1.0), helium(-1.0, 1.2, 0.5)], _format), _format
    )
    CASES["slab " + _name] = crystal(clementi_file(), cluster([helium()], _format), _format, 1, "-0.5")
    CASES["no nh " + _name] = crystal(clementi_file(), cluster([helium()], _format, nh=0), _format)
NAMES = sorted(CASES)


def run(folder, names):
    """Run the cases in one process. Return the files of each as a dictionary."""
    folder.mkdir()
    process = subprocess.run(
        [sys.executable, "-c", RUN],
        input=json.dumps([CASES[name] for name in names]),
        cwd=str(folder),
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        universal_newlines=True,
        timeout=300,
    )
    assert process.returncode == 0, process.stderr[-1000:]
    return [{path.name: path.read_bytes() for path in (folder / str(index)).iterdir()} for index in range(len(names))]


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    """The files of all cases for three histories of the process."""
    folder = tmp_path_factory.mktemp("state")
    after = run(folder / "after", NAMES + NAMES[::-1])
    twice = run(folder / "twice", [name for name in NAMES for _ in range(2)])
    return folder, {
        name: {"the cases before it": after[i], "the cases behind it": after[-1 - i], "itself": twice[2 * i + 1]}
        for i, name in enumerate(NAMES)
    }


@pytest.mark.needs_programs
@pytest.mark.parametrize("name", NAMES)
def test_result_does_not_depend_on_the_calculation_before(name, results):
    """The files are the same in a new process, after other calculations and after the same calculation."""
    folder, histories = results
    new = run(folder / "new-{}".format(NAMES.index(name)), [name])[0]
    for history, found in histories[name].items():
        assert sorted(found) == sorted(new), "after " + history
        assert [key for key in new if new[key] != found[key]] == [], "after " + history


def write(steps):
    """Run the steps of one case in this process, in the current folder."""
    for routine, arguments, files in steps:
        for name, text in files.items():
            with open(name, "w") as handle:
                handle.write(text)
        value = getattr(libphsh, routine)(*arguments)
    return value


def read(name):
    with open(name) as handle:
        return handle.read()


@pytest.mark.needs_programs
def test_most_cases_have_a_result(results):
    """The cases with an error are the ones without all their values."""
    files = dict((name, found["itself"]) for name, found in results[1].items())
    names = [name for name in files if any(b"error: " in files[name][key] for key in files[name] if "value" in key)]
    assert sorted(names) == sorted(
        [
            "Williams with other energies",
            "Williams with other lmax",
            "Williams with three points",
            "Williams without NRR",
        ]
        + ["Williams without RT", "Williams without Z", "Williams without phases", "no mesh", "too few points"]
        + ["too many energies"]
    )


@pytest.mark.needs_programs
def test_channels_without_a_level_have_no_core_polarisation(tmp_path, monkeypatch):
    """The potential of the d channel of aluminium has no level, so only the end outside of 10 Bohr is set."""
    monkeypatch.chdir(tmp_path)
    assert write(CASES["pseudopotential"]) == 0
    rows = [[float(value) for value in line.split()] for line in read("fort.12").splitlines()]
    assert len(rows) == 600
    assert {product for r, product in rows if r < 9.9} == {0.0}
    assert all(product == pytest.approx(-3.0) for r, product in rows if r > 10.1)


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "lines",
    [
        ["a", "0 1 0.5 0.0005 100", "1 0 0 -0.5 1 2.0"],
        ["i", "13 600"] + PSEUDO,
        ["i", "2 600", "a", "0 1 0.5 0.0005 100", "1 0 0 -0.5 1 2.0", "p", "0 0.0 10.0", "2.0 1.0"],
        ["i", "2 600", "a", "0 1 0.5 0.0005 100", "1 0 0 -0.5 1 2.0", "f", "1 1.0", "2 1 -0.01", "-0.001"],
    ],
    ids=["no mesh", "no level", "level 0", "level 2 of 1"],
)
def test_atomic_program_refuses_a_command_without_its_values(tmp_path, monkeypatch, lines):
    """Without the check these commands use the mesh or the levels of the calculation before, or never end."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "input").write_text("\n".join(lines + ["w", "density", "q"]) + "\n")
    for function in (libphsh.hartfock, Atorb._run_hartfock):
        with pytest.raises(RuntimeError, match="needs a mesh or a level"):
            function("input")
    assert not (tmp_path / "density").exists()


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "charge, reason", [(3, "nuclear charge 13.0000, but the input file has 3.0000"), (13, "has 3.0000 electrons, but")]
)
def test_density_of_a_pseudopotential_is_refused_with_a_reason(tmp_path, monkeypatch, charge, reason):
    """It has only the valence electrons. The potential near the nucleus would be that of the ion, without a warning."""
    monkeypatch.chdir(tmp_path)
    assert write(CASES["pseudopotential"]) == 0
    (tmp_path / "cluster").write_text(cluster([(float(charge), 0.0, 2.6, (0.0, 0.0, 0.0))], edge=7.6))

    with pytest.raises(ValueError) as error:
        libphsh.cavpot("", 0, "density", "cluster", "mufftin", "mtz", "info")
    assert reason in str(error.value)
    assert str(error.value).endswith("Calculate the neutral atom, without the option 'p' of the atomic program.")


def cavleed_phases(name="phases"):
    """The phase shifts of phsh_cav as {energy: phases}."""
    values = [float(value) for line in read(name).splitlines()[2:] for value in line.split()]
    return {values[start]: values[start + 1 : start + 13] for start in range(0, len(values), 13)}


@pytest.mark.needs_programs
@pytest.mark.parametrize("point", [177, 178, 187, 192, 205])
def test_phases_for_a_radius_on_the_mesh(tmp_path, monkeypatch, point):
    """
    A radius with the same four decimals as a point of the mesh gave pi/2 for all phase shifts.

    The program integrates to the last point of the mesh below the radius. So there is a small step where the radius
    goes over a point, 0.010 for point 192. It depends on the last digits at which side the radius is.
    """
    monkeypatch.chdir(tmp_path)
    radius = round(MESH[point - 1], 4)
    write(crystal(clementi_file(), cluster([helium(radius=radius + 0.0001)], 0, edge=12.0), 0))
    text = read("mufftin")
    found = {}
    for shift in (0, 1, 2):
        (tmp_path / "mufftin").write_text(
            text.replace("%8.4f" % (radius + 0.0001), "%8.4f" % (radius + 1e-4 * shift), 1)
        )
        libphsh.phsh_cav("mufftin", "phases", "plot", "log")
        found[shift] = cavleed_phases()
    assert len(found[0]) == 45
    for energy, phases in found[0].items():
        assert phases == pytest.approx(found[1][energy], abs=1.2e-2)
        assert found[2][energy] == pytest.approx(found[1][energy], abs=1.2e-2)


@pytest.mark.needs_programs
@pytest.mark.parametrize("nform", [0, 1, 2])
def test_potential_of_an_atom_is_used_as_it_is(tmp_path, monkeypatch, nform):
    """The format POTE has no muffin-tin zero. The format of the output is in the cluster file, as for a density."""
    monkeypatch.chdir(tmp_path)
    write(CASES["RELA " + PHASE_SHIFTS[nform]])
    steps = crystal(potential_file(), cluster([helium()], nform), nform)
    assert write(steps[:1]) == 0.0
    assert float(read("mtz")) == 0.0
    write([[steps[1][0], steps[1][1], {}]])
    lines = read("mufftin").splitlines()
    if nform == 2:
        count = int(lines[2].split()[2])
        table = [float(line[k : k + 14]) for line in lines[3:] for k in range(0, len(line), 14)]
        radii = [60.0 * math.exp(0.03125 * (index - 420)) for index in range(count)]
        table = [(r, value / r) for r, value in zip(radii, table)]
    else:
        table = [tuple(map(float, line.split())) for line in lines if len(line) == 28]
        table = [(r, value / r if nform == 1 else value) for r, value in table]
    assert len(table) > 180
    for r, value in table:
        if r > 0.01:
            assert value == pytest.approx(-4.0 * math.exp(-1.2 * r) / r, rel=1e-3)
    assert len(read("phases").splitlines()) > 30


@pytest.mark.needs_programs
@pytest.mark.parametrize("points", [2, 200, 251])
def test_potential_of_an_atom_with_a_wrong_number_of_points(tmp_path, monkeypatch, points):
    """The table has 190 points, and the arrays have space for 250."""
    monkeypatch.chdir(tmp_path)
    text = "\n".join(potential_file()).replace("\n 190", "\n%4i" % points, 1)
    with pytest.raises(ValueError, match="A potential is not complete|ends too early"):
        write(crystal(text.split("\n"), cluster([helium()]), 2)[:1])
    assert not (tmp_path / "mufftin").exists()


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "name, reason",
    [
        ("Williams without NRR", "the number of atom types, is missing"),
        ("Williams without Z", "no potential or wrong values for atom type 1"),
        ("Williams without RT", "no potential or wrong values for atom type 1"),
        ("Williams with three points", "no potential or wrong values for atom type 1"),
        ("Williams with other energies", "atom type 2 has other energies"),
        ("Williams with other lmax", "atom type 2 has other energies"),
        ("Williams without phases", "no phase"),
    ],
)
def test_williams_program_gives_no_phases_without_its_values(tmp_path, monkeypatch, name, reason):
    """The phases were from numbers of the calculation before."""
    monkeypatch.chdir(tmp_path)
    with pytest.raises(ValueError, match=reason):
        write(CASES[name])
    assert not (tmp_path / "phases").exists()


@pytest.mark.needs_programs
def test_williams_program_with_nine_atom_types(tmp_path, monkeypatch):
    """The table had only space for eight types, and the ninth changed the first."""
    monkeypatch.chdir(tmp_path)
    write(williams("NRR= 1", ["Z=20.0,RT=2.2,NE=5"]))
    first = read("phases").split("\n")[2:]
    write(williams("NRR= 9", ["Z=%4.1f,RT=2.2,NE=5" % (20 + number) for number in range(9)]))
    lines = read("phases").split("\n")[1:]
    assert len(lines) == 5 * 10 + 1
    assert lines[1::10] == first[::2]


@pytest.mark.needs_programs
@pytest.mark.parametrize("steps", [relativistic(points=0), relativistic(lmax=18)], ids=["no points", "lmax 18"])
def test_no_old_phase_shifts_without_a_result(tmp_path, monkeypatch, steps):
    """The files of an earlier calculation did look like the result. Now there is an error, and they stay as they are."""
    monkeypatch.chdir(tmp_path)
    for name in ("phases", "plot", "log"):
        (tmp_path / name).write_text("old\n")
    with pytest.raises(ValueError, match="'He'"):
        write(steps)
    assert [read(name) for name in ("phases", "plot", "log")] == 3 * ["old\n"]


@pytest.mark.needs_programs
def test_messages_of_the_atomic_program_after_phase_shifts(tmp_path, monkeypatch):
    """phsh_cav and phsh_wil closed the standard output, so the next atom wrote a file fort.6."""
    monkeypatch.chdir(tmp_path)
    write(CASES["RELA phsh_cav"])
    write(CASES["RELA phsh_wil"])
    assert write(CASES["atom"]) == 0
    assert not (tmp_path / "fort.6").exists()
