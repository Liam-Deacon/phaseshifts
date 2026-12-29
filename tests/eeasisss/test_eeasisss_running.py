"""
Files, errors and messages around a calculation with EEASiSSS of 2021.

Most tests use a stand-in for the two programs with known phases, so they need no program and no compiler.
"""

import importlib.util
import os
import re
import signal
import subprocess
import sys
import time
import warnings
from pathlib import Path

import numpy as np
import pytest

from phaseshifts import backends, eeasisss
from phaseshifts.eeasisss import corrections, crystal, programs, run, selftest

INPUT = (
    [(0, 2.09, 2.09), (2.09, 0, 2.09), (2.09, 2.09, 0)],
    [(28, [(0, 0, 0)], 0, 0.5, 5), (8, [(2.09, 0, 0)], 0, 0.5, 5)],
)
ZERO = -0.5  # the potential between the spheres in Rydberg


def read(path):
    return Path(path).read_text()


class StandIn:
    """The two programs with phases which are known: 0.1 (l + 1), and one more in steps of the energy for l = 1."""

    def __init__(self):
        self.record = {"folder": "nowhere", "corrections": corrections.NAMES, "left_out": []}
        self.values, self.message, self.inputs = self.phases, None, []

    def phases(self, energy, types, l):
        up = np.tile(0.1 * (l + 1), (types, 1))
        up[:, 1] += energy / 40
        down = up - 0.03
        down[:, 0] = 99  # the program has no value here
        return up, down + np.pi, up + 1e-3, down

    def start(self, record, program, folder, answer="", watch=None, arguments=(), kind=None):
        assert kind is programs and record is self.record
        if program == "eeasisss":
            text = read(os.path.join(folder, "inputX"))
            self.inputs.append(crystal.Crystal.read(text))
            self.processes = int(text.split("'n'\n")[-1].split()[3])
            with open(os.path.join(folder, "logX"), "w") as handle:
                handle.write(self.message or "log of the first program\n")
            if not self.message:
                Path(folder, "uinp2").touch()
            return []
        number = int(read(os.path.join(folder, "threadno")))
        given = self.inputs[-1]
        start, stop, step = given.energies
        l = np.arange(given.lmax + 1)
        for index in range(number, int(round((stop - start) / step)) + 2, self.processes):
            values = self.values(start + step * (index - 1), len(given.atoms), l)
            np.append(ZERO, np.ravel(values)).tofile(os.path.join(folder, os.pardir, "udat%i" % index))
            with open(os.path.join(folder, os.pardir, "ulog%i" % index), "w") as handle:
                handle.write("log of energy %i\n" % index)
        return []


@pytest.fixture
def stand_in(monkeypatch, tmp_path):
    module = StandIn()
    monkeypatch.setattr(run._shared, "_start", module.start)
    monkeypatch.setattr(run, "density", selftest.density)
    monkeypatch.setattr(programs, "require", lambda: module.record)
    monkeypatch.setattr(eeasisss, "installed", lambda: module.record)
    monkeypatch.setattr(run.tempfile, "tempdir", str(tmp_path))
    monkeypatch.chdir(tmp_path)
    return module


def write(name="inputX", **options):
    return eeasisss.write_input(name, *INPUT, **dict({"energies": (20, 200, 10), "lmax": 11, "bulk": True}, **options))


# ---------------------------------------------------------------------------------------------------------------------
# results


@pytest.mark.parametrize("processes", [1, 3, None])
def test_arrays(stand_in, processes):
    """The mean of both spins, without jumps, and energies above the potential between the spheres."""
    result = eeasisss.calculate(write(), processes=processes)
    assert [atom.name for atom in result.atoms] == ["Ni_1", "O_2"]
    assert (result.incident == np.arange(20, 201, 10)).all()
    assert result.inner_potential == pytest.approx([ZERO * run.RYDBERG_EV] * 19)
    l = np.arange(12)
    for atom in result.atoms:
        assert atom.energies == pytest.approx(result.incident + 6.80284586)
        up = 0.1 * (l + 1) + np.where(l == 1, result.incident[:, None] / 40, 0)
        down = up - np.where(l == 0, 0, 0.03)
        for found, right in (
            (atom.spin_up, up),
            (atom.spin_down, down),
            (atom.phases, ((l + 1) * up + l * down) / (2 * l + 1)),
        ):
            shift = (found - right)[:1]  # the first energy can have another multiple of pi, all others have the same
            assert shift / np.pi == pytest.approx(np.round(shift / np.pi), abs=1e-9)
            assert found - shift == pytest.approx(right, abs=1e-9)
    assert result.accuracy == pytest.approx(1e-3)
    assert result.program == "EEASiSSS of 28 March 2021" and result.corrections == ""
    assert os.listdir(".") == ["inputX"]  # the temporary folder is gone


def test_files(stand_in):
    """PHASESHIFTS has the form of ViPErLEED. The first lines say which program and version made it."""
    result = eeasisss.calculate(write(), "PHASESHIFTS", "logX")
    lines = read("PHASESHIFTS").split("\n")
    assert int(lines[0][:3]) == 2 and "EEASiSSS of 28 March 2021" in lines[0]
    assert [float(word) for word in lines[0].split()[1:5]] == pytest.approx(result.v0_params, abs=0.005)
    assert len(lines) == 1 + 19 * 5 + 1
    assert float(lines[1]) * 27.211396 == pytest.approx(result.atoms[0].energies[0], abs=0.002)
    assert lines[2] == "".join("%7.4f" % x for x in result.atoms[0].phases[0][:10])
    assert lines[5] == "".join("%7.4f" % x for x in result.atoms[1].phases[0][10:])
    log = read("logX")
    assert log.startswith("EEASiSSS of 28 March 2021") and "2006" in log.split("\n")[1]
    assert (
        "Ni_1 %.4f" % result.radii[0] in log and "log of the first program" in log and log.count("log of energy") == 19
    )


def test_mark_of_missing_corrections(stand_in):
    """Results of another choice have a mark and a warning."""
    stand_in.record.update(corrections=["radii"], left_out=["self-energy"])
    with pytest.warns(UserWarning, match="without self-energy"):
        result = eeasisss.calculate(write(), "PHASESHIFTS", "logX")
    assert result.corrections == "without self-energy" == result.atoms[0].corrections
    assert (
        "without self-energy" in read("PHASESHIFTS").split("\n")[0]
        and "without self-energy" in read("logX").split("\n")[0]
    )


def test_resonance(stand_in):
    """The mean of both spins has no meaning if they differ by a large part of pi."""

    def values(energy, types, l):
        up, down, up2, down2 = stand_in.phases(energy, types, l)
        if energy == 60:
            up, up2 = [part + np.where(l == 3, 1.2, 0) for part in (up, up2)]
        return up, down, up2, down2

    stand_in.values = values
    with pytest.warns(UserWarning, match="resonance for l =  3") as warned:
        eeasisss.calculate(write(), log_file="logX")
    assert len(warned) == 2 and "resonance" in read("logX")
    assert warned[0].filename == __file__


@pytest.mark.parametrize("size, warning", [(0.012, False), (0.03, True)])
def test_the_two_ways_do_not_agree(stand_in, size, warning):
    """The second way is only a check. It is wrong by up to 0.023 rad for Ra and others, and the first one is right."""
    stand_in.values = lambda *given: [part + size * k for k, part in enumerate(stand_in.phases(*given))]
    with warnings.catch_warnings(record=True) as found:
        warnings.simplefilter("always")
        assert eeasisss.calculate(write()).accuracy == pytest.approx(2 * size, abs=2e-3)
    assert any("two ways of the program" in str(item.message) for item in found) == warning


@pytest.mark.parametrize("numbers", [(-10.9, -0.28, -92.5, 23.0), (-8.0, 1.0, -60.0, 1.0), (-20.0, -5.0, 0.0, 1.0)])
def test_inner_potential(numbers):
    """The four numbers for ViPErLEED describe the values."""
    energies = np.arange(5.0, 300, 5)
    values = np.maximum(numbers[0], numbers[1] + numbers[2] / np.sqrt(energies + numbers[3]))
    c = run.inner_potential(energies, values)
    assert np.abs(np.maximum(c[0], c[1] + c[2] / np.sqrt(energies + c[3])) - values).max() < 0.05
    assert run.inner_potential(energies[:2], values[:2])[2] == 0


# ---------------------------------------------------------------------------------------------------------------------
# errors


def change(old, new, count=1):
    text = read(write())
    assert old in text
    with open("inputX", "w") as handle:
        handle.write(text.replace(old, new, count))


@pytest.mark.parametrize(
    "old, new, message",
    [
        ("STRUCTURE:", "BULK", "first line must be 'STRUCTURE:'"),
        ("STRUCTURE:\nmade", "STRUCTURE:", "Other|needs"),
        ("1 28 1", "1 93 1", "no element with the atomic number 93"),
        ("1 28 1", "x 28 1", "line 9 needs the number of atoms"),
        ("5.000000 0.000000 1.0", "5.000000 0.000000 1.2", "factor in line 13 is 1.2"),
        ("5.000000 0.000000 1.0", "5.000000 0.000000", "Other versions of EEASiSSS"),
        ("0.500000 5.000000", "5.500000 5.000000", "radii of Ni_1"),
        ("0.500000 5.000000", "3.500000 5.000000", "smallest radii are too large"),
        ("20 200 10", "0 200 10", "energies 0 to 200 eV"),
        ("20 200 10", "20 200 0.1", "more than 999 energies"),
        ("1 11 ", "1 21 ", "lmax is 21, not 1 to 20"),
        ("2.09000000     0.00000000     0.00000000\n1 0.5", "0.0 0.0 0.0\n1 0.5", "two atoms at the place"),
        ("1.88972", "11.88972", "no neighbour within 15"),
        ("    2.09000000     0.00000000     2.09000000", " 0 2.09 2.09", "no volume"),
    ],
)
def test_input_which_cannot_be_used(stand_in, old, new, message):
    """The error names the file and the reason. The program does not start, and no file is written."""
    change(old, new)
    with pytest.raises(eeasisss.ProgramError, match=message) as error:
        eeasisss.calculate("inputX", "PHASESHIFTS", "logX")
    assert "'inputX'" in str(error.value)
    assert not stand_in.inputs and os.listdir(".") == ["inputX"]


def test_an_input_is_never_replaced(stand_in):
    before = read(write())
    for outputs in (("inputX", None), (None, "./inputX"), ("same", "same")):
        with pytest.raises(ValueError, match="No file was written"):
            eeasisss.calculate("inputX", *outputs)
    assert read("inputX") == before and os.listdir(".") == ["inputX"]


def test_messages_of_the_programs(stand_in):
    """The program ends with the status 0 after its own errors. The last line of its log says why."""
    Path("PHASESHIFTS").write_text("old result")
    stand_in.message = "first\nit does not go on.\n\n"
    with pytest.raises(eeasisss.ProgramError, match="eeasisss has no result: it does not go on"):
        eeasisss.calculate(write(), "PHASESHIFTS")
    stand_in.message = None
    stand_in.values = lambda energy, types, l: np.full((4, types, len(l)), np.nan if energy == 50 else 0.1)
    with pytest.raises(eeasisss.ProgramError, match="energy number 4"):
        eeasisss.calculate("inputX", "PHASESHIFTS")
    assert read("PHASESHIFTS") == "old result"
    assert sorted(os.listdir(".")) == ["PHASESHIFTS", "inputX"]


def test_input_file_can_be_read_again(stand_in):
    """write_input, and the file which the program gets, describe the same crystal."""
    cell = [(3.524, 0, 0), (0.5, 3.524, 0), (0, 0, 25)]
    atoms = [(8, [(-0.1, 4, 0)], 0.1, 0.7, 1.9), (28, [(1.762, 0, 0.8), (0, 1.762, 0.8)])]
    eeasisss.calculate(eeasisss.write_input("in", cell, atoms, (30, 90, 15), 7, title="Ni + O"))
    given, used = crystal.Crystal.read(read("in")), stand_in.inputs[0]
    nearest = np.sqrt((1.762 - 0.6) ** 2 + (4 - 3.524) ** 2 + 0.8**2) / crystal.BOHR
    right = 0.3 * nearest, 0.9 * nearest, 0.3  # what the authors recommend, for an atom without own limits
    assert given.title == "Ni + O" and not given.bulk and given.energies == used.energies == (30, 90, 15)
    assert given.cell * crystal.BOHR == pytest.approx(np.array(cell), abs=1e-6)
    assert given.atoms[0][3:6] == pytest.approx((0.7, 1.9, 0.1)) and given.atoms[1][3:6] == pytest.approx(right)
    assert used.distances() == pytest.approx(given.distances(), abs=1e-6)
    assert used.atoms[0].smallest == used.atoms[0].largest <= 1.9


def on_radii(limits, overlap=0.0):
    """The radii for the crystal of INPUT, the potentials of the atoms there in Rydberg, and the sum if they touch."""
    potentials = [crystal.potential(selftest.density(charge), charge) for charge in (28, 8)]
    atoms = [
        crystal.Atoms(charge, "1", np.array(places) / crystal.BOHR, *limit, overlap)
        for (charge, places, *_), limit in zip(INPUT[1], limits)
    ]
    given = crystal.Crystal("", np.array(INPUT[0]) / crystal.BOHR, atoms, True, (20, 30, 5), 4)
    size = crystal.radii(given, potentials)
    values = [np.interp(np.log(r), np.log(crystal.MESH), v) for r, v in zip(size, potentials)]
    return size, values, 2.09 / crystal.BOHR


@pytest.mark.parametrize(
    "limits, overlap, sticks",
    [
        ([(0.5, 5), (0.5, 5)], 0, None),
        ([(0.5, 5), (0.5, 5)], 0.4, None),
        ([(0.5, 5), (0.5, 1.3)], 0, 1),  # the limit of O also limits Ni
        ([(0.5, 1.6), (0.5, 5)], 0.4, 0),
        ([(1.9, 1.9), (0.5, 5)], 0, 0),
    ],
)
def test_radii(limits, overlap, sticks):
    """All spheres have the same potential, also if one of them is at a limit. They touch or one is at its limit."""
    size, values, distance = on_radii(limits, overlap)
    assert values[0] == pytest.approx(values[1], abs=1e-6)
    assert all(low - 1e-9 <= r <= high + 1e-9 for r, (low, high) in zip(size, limits))
    if sticks is None:
        assert size.sum() == pytest.approx(distance * (1 + overlap), abs=1e-6)
    else:
        assert size[sticks] == pytest.approx(limits[sticks][1]) and size.sum() < distance * (1 + overlap)


@pytest.mark.parametrize(
    "limits, message",
    [
        ([(0.5, 1.0), (1.5, 2.5)], "largest radius of Ni_1 .1.000.* smallest radius of O_1 .1.500"),
        ([(0.5, 5), (2.2, 2.5)], "Ni_1 and O_1 .*overlap.* smallest radius of O_1 .2.200"),
    ],
)
def test_radii_which_are_not_possible(limits, message):
    """The error says which atoms do not fit, and which number to change."""
    with pytest.raises(eeasisss.ProgramError, match=message):
        on_radii(limits)


def test_step_of_given_radii(stand_in):
    """If both limits of all types are the same, there is nothing to choose. The result says how large the step is."""
    assert eeasisss.calculate(write(), log_file="logX").step < 1e-4
    assert "Step between the potentials" in read("logX")
    given = INPUT[0], [(28, [(0, 0, 0)], 0, 2.0, 2.0), (8, [(2.09, 0, 0)], 0, 1.8, 1.8)]
    with pytest.warns(UserWarning, match="Ni_1 .*O_2 .* differ by .* eV"):
        result = eeasisss.calculate(
            eeasisss.write_input("inputX", *given, energies=(20, 60, 10), bulk=True), None, "logX"
        )
    assert result.radii == pytest.approx([2.0, 1.8]) and result.step > 1
    assert "WARNING" in read("logX")


# ---------------------------------------------------------------------------------------------------------------------
# the backend and the command line


def command(monkeypatch, *arguments):
    from phaseshifts.phsh import main

    monkeypatch.setattr(sys, "argv", ["phsh.py"] + list(arguments))
    return main()


def test_two_types_with_one_label(stand_in):
    """The program ignores the labels, so a file can have the same one twice. Then one result replaced the other."""
    text = read(write())
    assert text.count("1 8 2 ") == 1
    Path("inputX").write_text(text.replace("1 8 2 ", "1 28 1 "))
    result = eeasisss.calculate("inputX")
    assert [atom.name for atom in result.atoms] == ["Ni_1", "Ni_2"]
    assert run.write_phases(result, ".", "cleed") == [os.path.join(".", "Ni_%i.phs" % k) for k in (1, 2)]


def test_only_the_first_l_with_the_stand_in(stand_in):
    result = eeasisss.calculate(write(lmax=1))
    assert stand_in.inputs[0].lmax == 2 and result.atoms[0].phases.shape[1] == 2


def test_mode_native(stand_in, monkeypatch, capsys, tmp_path_factory):
    """The old options, and the names of the results, are the same as before."""
    write()
    options = ["--backend", "eeasisss", "--backend-params", "inputX", "--backend-mode", "native"]
    leed = tmp_path_factory.mktemp("leed") / "leed.bat"  # the command "true" for Windows
    leed.write_text("@exit /b 0\n")
    monkeypatch.setenv("PHASESHIFTS_LEED", "true" if os.name != "nt" else str(leed))
    assert not command(monkeypatch, *options)
    assert "EEASiSSS of 28 March 2021 (not of the version in ViPErLEED)" in capsys.readouterr().out
    assert sorted(os.listdir(".")) == ["PHASESHIFTS", "inputX", "logX"]
    assert not command(monkeypatch, *options + ["-S", "result", "-s", "slab.i", "-g"])
    assert sorted(os.listdir("result")) == ["PHASESHIFTS", "logX"]
    backend = backends.EEASiSSSBackend(mode="native")
    paths = backend.autogen_from_input(None, None, backend_params="inputX", tmp_dir="work", output_file="other")
    assert paths == [os.path.join("work", "other")] and os.path.isfile(paths[0])


READ_BY_VIPERLEED = """
import sys
from types import SimpleNamespace as New
from viperleed.calc.files.phaseshifts import readPHASESHIFTS

last, filament, elements = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3:]
sites = [New(el=element, mixedEls=[]) for element in elements]
slab = New(elements=elements, chemelem=elements, sitelist=sites)
parameters = New(ELEMENT_MIX={}, ELEMENT_RENAME={}, V0_REAL="default", LMAX=New(max=8), FILAMENT_WF=filament,
    THEO_ENERGIES=New(start=20, stop=last, step=5), PHASESHIFT_EPS=0.01, setHaltingLevel=lambda level: None)
first, phases, make_new, write_new = readPHASESHIFTS(slab, parameters)
print(first)
print(make_new, len(phases), *[block[0] for block in phases[0][1]])
"""


@pytest.mark.parametrize("last, accepted", [(300, False), (305, True)])
def test_file_in_the_real_viperleed(stand_in, last, accepted):
    """
    ViPErLEED adds the work function of the filament to its energies. If the file ends before that, it makes new phases
    with the version of 2006 and only its log says so. The example of the documentation must be accepted.
    """
    if importlib.util.find_spec("viperleed") is None:
        pytest.skip("viperleed is not installed")
    result = eeasisss.calculate(write(energies=(20, last, 5), lmax=8), "PHASESHIFTS")
    for filament in (2.65, 4.5):  # of LaB6 and tungsten, the values of ViPErLEED
        command_line = [sys.executable, "-c", READ_BY_VIPERLEED, "300", str(filament), "Ni", "O"]
        environment = dict(os.environ, PYTHONPATH="")
        output = subprocess.run(command_line, env=environment, stdout=subprocess.PIPE, text=True, check=True)
        first, answer = output.stdout.splitlines()[-2:]
        make_new, energies, *phases = answer.split()
        assert make_new == str(not accepted) and int(energies) == len(result.incident)
        assert [float(phase) for phase in phases] == pytest.approx([a.phases[0, 0] for a in result.atoms], abs=1e-4)
        assert first.endswith(" Ni_1 O_2")


def test_order_of_the_atoms(stand_in, monkeypatch, capsys):
    """ViPErLEED takes the blocks by their position, so the user must see which one belongs to which element."""
    eeasisss.write_input("inputX", INPUT[0], INPUT[1][::-1], energies=(20, 60, 10), bulk=True)
    options = ["--backend", "eeasisss", "--backend-params", "inputX", "--backend-mode", "native"]
    assert not command(monkeypatch, *options)
    assert "1: O (O_1), 2: Ni (Ni_2)" in capsys.readouterr().out
    assert read("PHASESHIFTS").split("\n")[0].endswith(" O_1 Ni_2")
    assert "1: O (O_1), 2: Ni (Ni_2)" in read("logX")


def test_failed_write_keeps_the_old_file(stand_in, monkeypatch):
    """A full disk must not leave a part of a file, or destroy the results of the last calculation."""
    resource = pytest.importorskip("resource", reason="needs a system with a limit for the size of files")
    write()
    eeasisss.calculate("inputX", "PHASESHIFTS", "log")
    old, limits, text = read("PHASESHIFTS"), resource.getrlimit(resource.RLIMIT_FSIZE), eeasisss.run._phaseshifts_file

    def text_for_a_full_disk(result):
        resource.setrlimit(resource.RLIMIT_FSIZE, (1000, limits[1]))
        return text(result)

    monkeypatch.setattr(eeasisss.run, "_phaseshifts_file", text_for_a_full_disk)
    try:
        with pytest.raises(OSError):
            eeasisss.calculate("inputX", "PHASESHIFTS", "log")
    finally:
        resource.setrlimit(resource.RLIMIT_FSIZE, limits)
    assert len(old) > 1000 and read("PHASESHIFTS") == old
    assert sorted(os.listdir(".")) == ["PHASESHIFTS", "inputX", "log"]


@pytest.mark.skipif(os.name == "nt" or not getattr(os, "geteuid", lambda: 0)(), reason="this user can write everywhere")
def test_file_in_a_folder_which_cannot_be_changed(stand_in):
    """A new file beside the old one is not possible there, but the old one can be written."""
    write()
    os.mkdir("results")
    open("results/PHASESHIFTS", "w").close()
    os.chmod("results", 0o500)
    try:
        eeasisss.calculate("inputX", "results/PHASESHIFTS")
    finally:
        os.chmod("results", 0o700)
    assert "EEASiSSS" in read("results/PHASESHIFTS")


def test_format_of_cleed(stand_in, monkeypatch, capsys):
    """One file for each type, as with the other programs. Without the option the file is that of ViPErLEED."""
    write()
    options = ["--backend", "eeasisss", "--backend-params", "inputX", "--backend-mode", "native"]
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    assert not command(monkeypatch, *options + ["--format", "cleed"])
    assert sorted(os.listdir(".")) == ["Ni_1.phs", "O_2.phs", "inputX", "logX"]
    right = eeasisss.calculate("inputX")
    for atom in right.atoms:
        first, *rows = read(atom.name + ".phs").splitlines()
        assert first.split()[:2] == ["19", "11"] and "EEASiSSS of 28 March 2021" in first
        assert [float(row) for row in rows[::2]] == pytest.approx(atom.energies / 27.21, abs=1e-4)
        found = np.array([row.split() for row in rows[1::2]], float) - atom.phases
        assert np.abs(found - np.pi * np.round(found / np.pi)).max() < 1e-4
        assert np.ptp(np.round(found / np.pi), axis=0).max() == 0
    os.mkdir("phases")
    monkeypatch.setenv("CLEED_PHASE", os.path.abspath("phases"))
    assert not command(monkeypatch, *options + ["-f", "CLEED"])
    assert sorted(os.listdir("phases")) == ["Ni_1.phs", "O_2.phs", "logX"]
    assert not command(monkeypatch, *options + ["-f", "curve", "-S", "curves"])
    assert sorted(os.listdir("curves")) == ["Ni_1.cur", "O_2.cur", "logX"]
    capsys.readouterr()
    assert command(monkeypatch, *options + ["-f", "other"]) == 2
    assert "format 'other'" in capsys.readouterr().err


def test_atomic_number_with_decimals(stand_in):
    """A mixture of Ni and Cu is not possible. It must not become Ni."""
    with pytest.raises(eeasisss.ProgramError, match="atomic number 28.7"):
        eeasisss.write_input("inputX", INPUT[0], [(28.7, [(0, 0, 0)])], bulk=True)
    assert os.listdir(".") == []
    assert " 28 " in read(eeasisss.write_input("inputX", INPUT[0], [(np.float64(28), [(0, 0, 0)])], bulk=True))


def test_mode_auto(stand_in, monkeypatch, capsys):
    """With a slab file ViPErLEED is the first choice, as before. EEASiSSS of 2021 needs no slab file."""
    write()
    used = []
    monkeypatch.setattr(backends, "_run_viperleed", lambda *given, **options: used.append("viperleed"))
    options = {"backend_params": "inputX", "backend_workdir": "."}
    for there, slab, right in ((True, "POSCAR", "viperleed"), (True, None, None), (False, "POSCAR", None)):
        command = ["viperleed"] if there else None
        monkeypatch.setattr(backends, "_viperleed_command", lambda command=command: command)
        del used[:], stand_in.inputs[:]
        backends.get_backend("eeasisss").autogen_from_input(None, slab, **options)
        assert (used, len(stand_in.inputs)) == ((["viperleed"], 0) if right else ([], 1))
    monkeypatch.setattr(eeasisss, "installed", lambda: None)
    with pytest.raises(backends.BackendError, match="fetch-eeasisss(.|\n)*pip install viperleed"):
        backends.get_backend("eeasisss").autogen_from_input(None, "POSCAR", **options)
    with pytest.raises(backends.BackendError, match="backend-params"):
        backends.get_backend("eeasisss").autogen_from_input(None, "POSCAR")


def test_errors_of_the_command_line(stand_in, monkeypatch, capsys):
    options = ["--backend", "eeasisss", "--backend-mode", "native", "--backend-params"]
    for name, message in (("missing", "no input file 'missing'"), ("inputX", "atomic number 93")):
        change("1 28 1", "1 93 1")
        assert command(monkeypatch, *options + [name]) == 2
        assert message in capsys.readouterr().err
    assert command(monkeypatch, "--backend-mode", "native", "-s", "slab.i") == 2
    assert "This option needs --backend eeasisss" in capsys.readouterr().err
    assert command(monkeypatch, "--backend", "bvh", "--backend-mode", "native", "-s", "slab.i") == 2
    assert "only for the backend eeasisss" in capsys.readouterr().err
    assert command(monkeypatch, "--backend", "eeasisss") == 2
    assert "slab input is required" in capsys.readouterr().err


# ---------------------------------------------------------------------------------------------------------------------
# with the program


def test_real_files(calculate, tmp_path):
    """The same numbers in the arrays and in the file, for any number of processes."""
    path = eeasisss.write_input(str(tmp_path / "in"), *INPUT, energies=(20, 100, 10), lmax=12, bulk=True)
    results = [calculate(path, output_file=str(tmp_path / "out"), processes=n) for n in (1, 3)]
    assert (results[0].atoms[1].phases == results[1].atoms[1].phases).all()
    text = re.sub(r"(\.\d{4})", r"\1 ", (tmp_path / "out").read_text().split("\n", 1)[1])
    numbers = np.array(text.split(), float).reshape(9, 27)
    assert numbers[:, 1:] == pytest.approx(np.hstack([atom.phases for atom in results[1].atoms]), abs=6e-5)
    assert results[0].accuracy < 1e-3


@pytest.mark.skipif(os.name == "nt", reason="uses signals")
def test_ctrl_c_leaves_nothing(builds, tmp_path, stop_later):
    folder = builds.folder()
    path = eeasisss.write_input(str(tmp_path / "in"), *INPUT, energies=(20, 700, 1), lmax=20, bulk=True)
    code = (  # Ctrl-C is ignored if pytest runs in the background of a shell, so the handler is set again
        "import signal, sys; signal.signal(signal.SIGINT, signal.default_int_handler); "
        "sys.path[:] = %r; from phaseshifts.eeasisss import run, selftest; run.density = selftest.density; "
        "print('go', flush=True); run.calculate(%r)" % (sys.path, path)
    )
    (tmp_path / "temporary").mkdir()
    process = subprocess.Popen(
        [sys.executable, "-c", code], stdout=subprocess.PIPE, stderr=subprocess.PIPE, start_new_session=True,
        env=dict(os.environ, TMPDIR=str(tmp_path / "temporary"), PHASESHIFTS_EEASISSS_DIR=folder),
    )  # fmt: skip
    stop_later(process)
    process.stdout.readline()
    for _ in range(200):
        if list((tmp_path / "temporary").glob("*/thread1/threadno")):
            break
        time.sleep(0.02)
    time.sleep(0.2)
    os.killpg(process.pid, signal.SIGINT)  # as in a terminal and in a notebook
    error = process.communicate(timeout=20)[1].decode()
    assert "KeyboardInterrupt" in error
    assert os.listdir(str(tmp_path / "temporary")) == []
    with pytest.raises(OSError):  # no process of this session is left
        os.killpg(process.pid, 0)
