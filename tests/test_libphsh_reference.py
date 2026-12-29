"""
Compare the programs with recorded results for Re(0001), and check the work of Python around them.

Most tests calculate with the programs of Barbieri and Van Hove (mark ``needs_programs``). The tests with the fixture
``programs`` check files, names and messages. They use the recorded results of stand_in.py without the programs.
"""

import math
import os
import re
import shutil
import subprocess
import sys
import warnings

import numpy as np
import pytest

from phaseshifts import phsh
from phaseshifts.atorb import Atorb, find_density
from phaseshifts.factories import PhaseshiftFactory
from phaseshifts.leed import Converter
from phaseshifts.lib import libphsh
from phaseshifts.model import Atom, CoordinatesError, MTZ_model, Unitcell
from phaseshifts.phsh import Wrapper
from phaseshifts.phsh import main as phsh_main
from phaseshifts.wrappers import BVHWrapper

RE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Re0001")


def with_radii_of_the_original(source, target):
    """
    Copy a potential with the last point of each table as the radius.

    phsh2 ends the sphere there, and does not use the radius in the file. phsh_rel does, so it only gives the recorded
    phases for this radius. tests/bvh/test_corrections.py compares other radii with the Dirac equation.
    """
    with open(source) as handle:
        text = handle.read()
    text, count = re.subn(
        r"(?m)^( *\d+) *\d+\.\d{6}( *)(\d+)$",
        lambda found: "%s%10.6f%s%s" % (found[1], 60 * math.exp((int(found[3]) - 421) / 32), found[2], found[3]),
        text,
    )
    assert count
    with open(target, "w") as handle:
        handle.write(text)


@pytest.fixture
def re_phases(tmp_path):
    """Run phsh_rel for the muffin-tin potential in Re0001 and return the output files."""
    source, phasout, dataph, inpdat = [str(tmp_path / name) for name in ("mufftin", "phasout", "dataph.d", "inpdat")]
    with_radii_of_the_original(os.path.join(RE_DIR, "mufftin_Re_slab.d"), source)
    libphsh.phsh_rel(source, phasout, dataph, inpdat)
    return phasout, dataph, inpdat


def read_rows(filename, length):
    """Return the numbers of a file in rows. Neighbouring numbers may have no space between them."""
    with open(filename) as handle:
        numbers = [float(number) for number in re.findall(r"-?\d*\.\d+", handle.read())]
    return [numbers[i : i + length] for i in range(0, len(numbers), length)]


def assert_refused(reason, function, *arguments):
    """The function stops with an exception which has the reason."""
    with pytest.raises((RuntimeError, ValueError)) as error:
        function(*arguments)
    assert reason in " ".join(str(error.value).split())


def pi_distance(phase, expected):
    """Return the difference of two phases without multiples of pi."""
    return abs((phase - expected + math.pi / 2) % math.pi - math.pi / 2)


@pytest.mark.needs_programs
def test_phsh_rel_accepts_file_names(re_phases):
    assert all(os.path.getsize(filename) > 0 for filename in re_phases)


@pytest.mark.needs_programs
def test_phsh_rel_matches_original_program(re_phases):
    """The phases for l > 1 and l = 0 were wrong, because sbfit did one recursion step for every l."""
    lines = open(re_phases[0]).read().splitlines(True)
    with open(re_phases[0], "w") as handle:  # keep the first of two equal atom types without the header
        handle.writelines(lines[2 : 2 + 57 * 2])
    rows = read_rows(re_phases[0], 14)  # energy in eV and l = 0 to 12
    expected_rows = read_rows(os.path.join(RE_DIR, "leedph_Re.d"), 12)  # energy in Hartree and l = 0 to 10

    assert len(rows) == len(expected_rows) == 57
    for row, expected in zip(rows, expected_rows):
        assert row[0] / 27.21 == pytest.approx(expected[0], abs=1e-3)
        for phase, expected_phase in zip(row[1:12], expected[1:]):
            assert pi_distance(phase, expected_phase) < 2e-4


@pytest.mark.needs_programs
def test_phsh_rel_matches_original_program_for_all_types_and_l(re_phases):
    """phasout_Re_rel is the output of phsh2 for the same potential."""
    blocks, expected_blocks = [], []
    for filename, target in ((re_phases[0], blocks), (os.path.join(RE_DIR, "phasout_Re_rel"), expected_blocks)):
        with open(filename) as handle:
            for block in handle.read().split("RELATIVISTIC PHASE SHIFTS FOR ")[1:]:
                name, header, text = block.split("\n", 2)
                numbers = [float(number) for number in re.findall(r"-?\d*\.\d+", text)]
                rows = [numbers[i : i + 14] for i in range(0, len(numbers), 14)]  # energy and l = 0 to 12
                target.append((name.split(), header.split(), rows))

    assert [block[:2] for block in blocks] == [block[:2] for block in expected_blocks]
    assert [len(block[2]) for block in blocks] == [57, 57]
    for (_, _, rows), (_, _, expected_rows) in zip(blocks, expected_blocks):
        for row, expected in zip(rows, expected_rows):
            assert row[0] == pytest.approx(expected[0], abs=1e-3)
            for phase, expected_phase in zip(row[1:], expected[1:]):
                # the start of the original mesh is 0.0004 % beside that of the potential, which changes up to 0.00003
                assert pi_distance(phase, expected_phase) < 1e-4


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "energies, count",
    [
        ((20.0, 1.0, 600.0), None),  # 581 energies
        ((20.0, 1.0, 270.0), None),  # 251 energies
        ((20.0, 1.0, 269.0), 250),
        ((60.0, 1.0, 60.0), 1),
        ((60.0, 1.0, 20.0), None),
    ],
)
def test_phsh_rel_refuses_more_energies_than_it_can_store(tmp_path, energies, count):
    """The header had the number of all energies, but only the first 250 were in the table."""
    with open(os.path.join(RE_DIR, "mufftin_Re_slab.d")) as handle:
        lines = handle.read().splitlines(True)
    lines[69] = "%12.4f%12.4f%12.4f" % energies + lines[69][36:]  # second type only
    (tmp_path / "mufftin.d").write_text("".join(lines))
    outputs = [str(tmp_path / name) for name in ("phasout", "dataph.d", "inpdat")]
    if count is None:
        assert_refused("1 to 250 energies", libphsh.phsh_rel, str(tmp_path / "mufftin.d"), *outputs)
        assert os.listdir(str(tmp_path)) == ["mufftin.d"]
        return
    libphsh.phsh_rel(str(tmp_path / "mufftin.d"), *outputs)

    with open(outputs[0]) as handle:
        table = handle.read().splitlines()
    assert len(table) == 2 + 2 * 57 + 2 + 2 * count  # two lines for each energy
    assert int(table[2 + 2 * 57 + 1].split()[2]) == count


# The references mufftin_Re_bulk.d, phasout_Re_cav and phasout_Re_wil are from the original programs phsh1 and phsh2
# too. phsh1 had four changes for them: it normalised the densities, which are lines in comments there, it had all
# shells of neighbours and not only 30, its routine SUMAX had the correct weights at the ends of the integrals, and
# gfortran made all real numbers double precision (-fdefault-real-8). A calculation of the potential without code of
# phsh1 gives the same: r V of the bulk differs from the file by at most 0.003 Ry Bohr. It is -150 Ry Bohr at the
# nucleus.
# The bulk muffin-tin zero is an input here. tests/test_muffin_tin_zero.py checks the values of the library.


def run_nonrelativistic(folder, program, nform):
    """Make the potential of the Re slab for phsh_cav (nform 0) or phsh_wil (nform 1), run it, return the phase file."""
    with open(os.path.join(RE_DIR, "cluster_Re_slab.i")) as handle:
        head, tail = handle.read().rsplit("\n   2\n", 1)
    (folder / "cluster.i").write_text("{}\n   {}\n{}".format(head, nform, tail))
    names = [str(folder / name) for name in ("cluster.i", "mufftin.d", "bmtz.o", "info.txt")]
    libphsh.cavpot("-1.5520692", 1, os.path.join(RE_DIR, "atomic_Re.i"), *names)
    outputs = [str(folder / name) for name in ("phasout", "dataph.d", "zph.o")]
    program(names[1], *outputs)
    return outputs[0]


def split_types(filename):
    """Return the header numbers and the rows with 12 phases for each atom type in the output of phsh_cav."""
    with open(filename) as handle:
        blocks = re.split("NON-RELATIVISTIC PHASE SHIFTS.* FOR ", handle.read())[1:]
    for block in blocks:
        _, header, rows = block.split("\n", 2)
        numbers = [float(number) for number in re.findall(r"-?\d*\.\d+", rows)]
        yield [float(number) for number in header.split()], [numbers[i : i + 13] for i in range(0, len(numbers), 13)]


@pytest.mark.needs_programs
def test_phsh_cav_writes_the_phases_to_the_phase_file(tmp_path):
    """The header and the phases were in the file for the plots, the phase file was empty."""
    types = list(split_types(run_nonrelativistic(tmp_path, libphsh.phsh_cav, 0)))
    expected_types = list(split_types(os.path.join(RE_DIR, "phasout_Re_cav")))

    assert len(types) == 2
    for (header, rows), (expected_header, expected_rows) in zip(types, expected_types):
        assert header == expected_header
        assert [row[0] for row in rows] == [row[0] for row in expected_rows]
    assert (tmp_path / "dataph.d").read_text().count("L=") == 2 * 12


@pytest.mark.needs_programs
def test_phsh_cav_matches_original_program(tmp_path):
    """The derivative at the muffin-tin radius was wrong, because the sum in ps ended at the term with I = J."""
    types = split_types(run_nonrelativistic(tmp_path, libphsh.phsh_cav, 0))
    expected_types = split_types(os.path.join(RE_DIR, "phasout_Re_cav"))

    for (_, rows), (_, expected_rows) in zip(types, expected_types):
        assert len(rows) == len(expected_rows) == 45
        for row, expected in zip(rows, expected_rows):
            for phase, expected_phase in zip(row[1:], expected[1:]):
                assert pi_distance(phase, expected_phase) < 1.5e-3  # 5e-4 with the correction "precision"


def run_williams(folder, options=""):
    """Run phsh_wil for the Re slab in a child process, because a Fortran error ends the process."""

    def program(mufftin, *outputs):
        with open(mufftin) as handle:
            text = handle.read().replace("&NL2 ", "&NL2 " + options)
        with open(mufftin, "w") as handle:
            handle.write(text)
        code = "import sys; from phaseshifts.lib import libphsh; libphsh.phsh_wil(*sys.argv[1:])"
        subprocess.run([sys.executable, "-c", code, mufftin] + list(outputs), timeout=60, check=True)

    return run_nonrelativistic(folder, program, 1)


@pytest.mark.needs_programs
def test_phsh_wil_writes_the_phases_as_numbers(tmp_path):
    """The format of this output was in quotes, so the program stopped at the first energy."""
    run_williams(tmp_path)

    log = (tmp_path / "zph.o").read_text()
    first = [float(number) for number in re.findall(r"-?\d\.\d{7}E[-+]\d\d", log)[:10]]
    expected = [2.0] + read_rows(os.path.join(RE_DIR, "phasout_Re_wil"), 1 + 2 * 9)[0][1:10]
    assert first == pytest.approx(expected, abs=1e-3)


@pytest.mark.needs_programs
def test_phsh_wil_calculates_all_energies(tmp_path):
    """Only the first of the 30 energies was stored, the other phases in the file were zero or undefined."""
    phases, expected_phases = [
        read_rows(filename, 1 + 2 * 9)  # energy and l = 0 to 8 for both atom types
        for filename in (run_williams(tmp_path), os.path.join(RE_DIR, "phasout_Re_wil"))
    ]

    assert len(phases) == len(expected_phases) == 30
    for row, expected in zip(phases, expected_phases):
        assert row[0] == pytest.approx(expected[0], abs=1e-3)
        for phase, expected_phase in zip(row[1:], expected[1:]):
            assert pi_distance(phase, expected_phase) < 5e-4


@pytest.mark.needs_programs
def test_phsh_wil_phases_are_continuous(tmp_path):
    """Multiples of pi were removed only for the first l, and the phases of the last energy were not stored for this."""
    phases, expected_phases = [
        read_rows(filename, 1 + 2 * 9) for filename in (run_williams(tmp_path), os.path.join(RE_DIR, "phasout_Re_wil"))
    ]

    for row, following in zip(phases, phases[1:]):
        assert all(abs(phase - next_phase) < 0.7 for phase, next_phase in zip(row[1:], following[1:]))
    for row, expected in zip(phases, expected_phases):
        assert row[1:] == pytest.approx(expected[1:], abs=5e-4)  # no multiples of pi are allowed here


@pytest.mark.needs_programs
def test_phsh_wil_reports_only_series_without_convergence(tmp_path):
    """The report starts with the energy and l + 1. It was written for every energy and l, phsh2 writes none for Re."""
    run_williams(tmp_path)

    log = (tmp_path / "zph.o").read_text()
    assert re.findall(r"^ *\d\.\d\dE\+\d\d +\d .*$", log, re.MULTILINE) == []


@pytest.mark.needs_programs
def test_phsh_wil_plots_have_numbers(tmp_path):
    """The format of the plots for IP > 1 was in quotes, so the energies and values were not readable."""
    run_williams(tmp_path, "IP=2,")

    log = (tmp_path / "zph.o").read_bytes().decode("ascii", "replace")
    energies = [
        float(energy) for energy in re.findall(r"^ +(\d\.\d{6}E\+\d\d) +-?\d\.\d{6}E.\d\d  ", log, re.MULTILINE)
    ]
    assert len(energies) == 2 * 9 * 30  # S and C for each l
    assert energies[:30:29] == [2.0, 12.0]


def run_wrapper(folder, monkeypatch, nform, second_tag="A2", wrapper=Wrapper, height="20.0000", **options):
    """Run all steps of the package for the Re slab and return {file name: rows} of the CLEED phase files."""
    monkeypatch.chdir(folder)
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    (folder / "tmp").mkdir()
    with open(os.path.join(RE_DIR, "atomic_Re.i")) as handle:  # twice the density for the recorded phases
        text = handle.read()
        (folder / "tmp" / "at_Re.i").write_text(text[: len(text) // 2])
    with open(os.path.join(RE_DIR, "cluster_Re_slab.i")) as handle:
        text = handle.read().replace("Rhenium A2", "Rhenium " + second_tag).replace("20.0000", height)
        (folder / "slab.i").write_text("\n   {}\n".format(nform).join(text.rsplit("\n   2\n", 1)))

    files = wrapper.autogen_from_input(
        os.path.join(RE_DIR, "cluster_Re_bulk.i"), "slab.i", tmp_dir=str(folder / "tmp"), format="cleed", **options
    )

    phases = {}
    for filename in files:
        with open(os.path.basename(filename)) as handle:
            lmax = int(handle.readline().split()[1])
            numbers = [float(number) for number in re.findall(r"-?\d*\.\d+", handle.read())]
        phases[os.path.basename(filename)] = [numbers[i : i + lmax + 2] for i in range(0, len(numbers), lmax + 2)]
    return phases


@pytest.mark.parametrize("wrapper", [Wrapper, PhaseshiftFactory("bvh").backend])
@pytest.mark.parametrize("names", [("re.i", "re_bulk.i"), ("re_slab.i", "re.i"), ("re.bul", "re_bulk.i")])
def test_calculation_does_not_write_into_its_input_files(tmp_path, monkeypatch, wrapper, names):
    """The densities for 're.i' go to 're_bulk.i'. This was also the file of the slab, so Fortran stopped later."""
    monkeypatch.chdir(tmp_path)
    for name, source in zip(names, ("cluster_Re_bulk.i", "cluster_Re_slab.i")):
        shutil.copy(os.path.join(RE_DIR, source), name)
    if names[0] == "re.bul":
        (tmp_path / "re.bul").write_text("a1: 2.76 0\na2: -1.38 2.39\na3: 0 0 -4.45\npb: Re 0 0 0\n")
    before = [(tmp_path / name).read_text() for name in names]
    shutil.copy(os.path.join(RE_DIR, "at_Re.i"), "at_Re.i")

    with pytest.raises(ValueError, match="would write into the input file"):
        wrapper.autogen_from_input(*names, tmp_dir=str(tmp_path), format="cleed")

    assert [(tmp_path / name).read_text() for name in names] == before
    assert sorted(os.listdir(str(tmp_path))) == sorted(["at_Re.i"] + list(names))


@pytest.mark.parametrize("wrapper", [Wrapper, PhaseshiftFactory("bvh").backend])
@pytest.mark.parametrize(
    "names",
    [
        ("re%s" % ending, "re.i")
        for ending in ("_phasout.i", "_dataph.d", "_inpdat.txt", "_info.txt", "_mufftin.d", ".mtz")
    ]
    + [("Re_top.ph", "re.i"), ("dataph_Re_top.d", "re.i"), ("out/Re_top.phs", "re.i")]
    + [("re.i", "re.bmtz"), ("re.i", "at_Re.i"), ("../link.i", "re.i")],
)
def test_no_file_of_the_calculation_replaces_an_input_file(tmp_path, monkeypatch, wrapper, names):
    """Only the names of the cluster and density files were checked, so 're_phasout.i' got the phase shifts."""
    (tmp_path / "tmp" / "out").mkdir(parents=True)
    monkeypatch.chdir(tmp_path / "tmp")
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    for name, source in zip(names, ("cluster_Re_bulk.i", "cluster_Re_slab.i")):
        with open(os.path.join(RE_DIR, source)) as handle:
            text = handle.read().replace("Rhenium A1", "Rhenium Re_top")
        if name == "../link.i":
            os.symlink(os.path.join("tmp", "re_phasout.i"), os.path.join("..", "link.i"))
        with open(name, "w") as handle:
            handle.write(text)
    before = {name: open(name).read() for name in names}
    files = sorted(os.listdir("."))

    with pytest.raises(ValueError, match="would write into the input file"):
        wrapper.autogen_from_input(*names, tmp_dir=str(tmp_path / "tmp"), store="out")

    assert {name: open(name).read() for name in names} == before
    assert sorted(os.listdir(".")) == files


@pytest.mark.usefixtures("programs")
@pytest.mark.parametrize("nform", [0, 1, 2])
@pytest.mark.parametrize("out_format", ["cleed", "curve", "none"])
def test_all_files_of_a_calculation_are_known_before_it(tmp_path, monkeypatch, nform, out_format):
    """The names are compared with the input files, so a new output file must be in Wrapper._output_files too."""
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    (tmp_path / "store").mkdir()
    monkeypatch.chdir(tmp_path)
    for name in ("bulk", "slab"):
        with open(os.path.join(RE_DIR, "cluster_Re_%s.i" % name)) as handle:
            lines = handle.read().splitlines()
        lines[-3] = "%4i" % nform
        (tmp_path / (name + ".i")).write_text("\n".join(lines) + "\n")
    known = []
    output_files = Wrapper._output_files
    monkeypatch.setattr(Wrapper, "_output_files", lambda *args: known.extend(output_files(*args)) or known)

    Wrapper.autogen_from_input("bulk.i", "slab.i", tmp_dir=str(tmp_path), store="store", format=out_format)

    files = [os.path.join(folder, name) for folder, _, names in os.walk(str(tmp_path)) for name in names]
    written = {os.path.relpath(name, str(tmp_path)) for name in files} - {"bulk.i", "slab.i"}
    written -= {"at_Re.i", "atorb_Re.txt"}  # the names of the densities are checked in another way
    assert len(written) > 15
    assert written <= {os.path.relpath(name, str(tmp_path)) for name in known}


def test_structured_input_is_not_replaced(tmp_path):
    text = '{"system_name": "ni", "unit_cell": {"a1": [2.5, 0, 0], "a2": [0, 2.5, 0], "a3": [0, 0, -4]}, '
    text += '"bulk_layers": [{"phase_file": "Ni", "position": [0, 0, 0]}], "overlayers": []}'
    (tmp_path / "ni_bulk.i").write_text(text)

    with pytest.raises(ValueError, match="would replace this input file"):
        Converter.cleedpy_to_inputs(str(tmp_path / "ni_bulk.i"), tmp_dir=str(tmp_path))

    assert (tmp_path / "ni_bulk.i").read_text() == text


STRUCTURED_NI = """{"system_name": "ni", "unit_cell": {"a1": [2.5, 0, 0], "a2": [0, 2.5, 0], "a3": [0, 0, -2.5]},
"bulk_layers": [{"phase_file": "Ni_top", "position": [0, 0, 0]}], "overlayers": [], "minimum_radius": {"Ni": 1.1}}
"""


def _written(path, text):
    path.write_text(text)
    return str(path)


@pytest.mark.parametrize(
    "name, options",
    [
        (name, options)
        for name in (
            "ni_slab_phasout.i",
            "ni_slab_mufftin.d",
            "ni_bulk_bulk.i",
            "Ni_top.phs",
            "at_Ni.i",
        )
        for options in ([], ["--atorbs-only"])
        if not options or name.startswith("at")
    ],
)
def test_no_file_of_the_calculation_replaces_a_structured_input(tmp_path, monkeypatch, capsys, name, options):
    """Only the names of the two cluster files were compared, so 'ni_slab_phasout.i' got the phase shifts."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    (tmp_path / name).write_text(STRUCTURED_NI)
    monkeypatch.setattr(
        sys, "argv", ["phsh.py", "--backend", "bvh", "-i", name, "-t", str(tmp_path), "-g", "-f", "cleed"] + options
    )

    assert phsh_main() == 2

    assert "would write into the input file '%s'" % name in capsys.readouterr().err
    assert os.listdir(".") == [name]
    assert (tmp_path / name).read_text() == STRUCTURED_NI


@pytest.mark.parametrize(
    "name, tag, options",
    [
        ("Ni.phs", "Ni top", ["-f", "cleed"]),  # the tag is 'Ni' after the cluster file is read
        ("Ni_top.cur", "Ni_top", ["-f", "curve", "-S", "Ni_top.cur"]),  # a file means its folder
        ("Ni_top.phs", "Ni_top", ["-f", "none", "-S", "$PWD/Ni_top.phs"]),
    ],
)
def test_check_knows_the_names_of_the_calculation(tmp_path, monkeypatch, capsys, name, tag, options):
    """The check had the tags of the structured input and 'Ni_top.cur/Ni_top.cur', so the phases replaced the input."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PWD", str(tmp_path))
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    (tmp_path / "t").mkdir()
    text = STRUCTURED_NI.replace("Ni_top", tag)
    (tmp_path / name).write_text(text)
    monkeypatch.setattr(
        sys, "argv", ["phsh.py", "--backend", "bvh", "-i", name, "-t", "t", "-g", "-r", "20", "25", "5"] + options
    )

    assert phsh_main() == 2

    assert "would write into the input file '%s'" % name in capsys.readouterr().err
    assert (tmp_path / name).read_text() == text
    assert sorted(os.listdir(".")) == sorted([name, "t"]) and os.listdir("t") == []


@pytest.mark.parametrize("link", [False, True])
def test_check_knows_the_folder_if_the_system_name_has_another_one(tmp_path, monkeypatch, capsys, link):
    """The check looked in 't/sub', but only the cluster files are there."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    (tmp_path / "t" / "sub").mkdir(parents=True)
    text = STRUCTURED_NI.replace('"system_name": "ni"', '"system_name": "sub/ni"')
    assert "sub/ni" in text
    (tmp_path / "t" / "ni_bulk.bmtz.bak").write_text(text)
    (tmp_path / "t" / "ni_bulk.bmtz").write_text("-1.0")
    name = os.path.join("t", "ni_bulk.bmtz.bak")
    if link:
        os.symlink(name, "in.json")
        name = "in.json"
    monkeypatch.setattr(
        sys, "argv", ["phsh.py", "--backend", "bvh", "-i", name, "-t", "t", "-g", "-r", "20", "25", "5", "-f", "cleed"]
    )

    assert phsh_main() == 2

    assert "would write into the input file '%s'" % name in capsys.readouterr().err
    assert (tmp_path / "t" / "ni_bulk.bmtz.bak").read_text() == text
    assert (tmp_path / "t" / "ni_bulk.bmtz").read_text() == "-1.0"


@pytest.mark.parametrize("pattern", ["at_*.i", "at_R?.i", "$INPUT", "$PWD/at_Re.i"])
@pytest.mark.parametrize("option", ["-b", "-s"])
def test_atomic_calculation_does_not_replace_an_input_file_with_a_pattern(
    tmp_path, monkeypatch, capsys, pattern, option
):
    """The check compared the pattern itself, so 'at_*.i' was replaced by the density of the atom."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("PWD", str(tmp_path))
    monkeypatch.setenv("INPUT", "at_Re.i")
    for name in ("at_Re.i", "other.i"):
        shutil.copy(os.path.join(RE_DIR, "cluster_Re_slab.i"), name)
    before = (tmp_path / "at_Re.i").read_text()
    other = "-s" if option == "-b" else "-b"
    arguments = ["phsh.py", "--backend", "bvh", option, pattern, other, "other.i", "-t", ".", "--atorbs-only"]
    monkeypatch.setattr(sys, "argv", arguments)

    assert phsh_main() == 2

    assert "at_Re.i'. Use another name" in capsys.readouterr().err
    assert (tmp_path / "at_Re.i").read_text() == before
    assert sorted(os.listdir(".")) == ["at_Re.i", "other.i"]


@pytest.mark.usefixtures("programs")
@pytest.mark.parametrize("stop", [False, True])
@pytest.mark.parametrize(
    "options",
    [
        ["-i", "Ni_top.phs"],
        ["-b", "bulk.i", "-s", "Ni_top.p*"],
        ["-b", "Ni_top.phs", "-s", "slab.i"],
        ["-s", "Ni_top.phs"],
    ],
)
def test_content_of_a_changed_input_file_is_saved(tmp_path, monkeypatch, capsys, options, stop):
    """
    No check of the names is complete, so main() compares the input files after the run.

    This test takes the check away. The calculation can also end with an exception after it wrote the file.
    """
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    monkeypatch.setattr(Wrapper, "_check_outputs", lambda *args: None)
    Converter.cleedpy_to_inputs(_written(tmp_path / "ni.json", STRUCTURED_NI), tmp_dir=str(tmp_path))
    for name in ("bulk.i", "slab.i"):
        shutil.copy("ni_" + name, name)
    (tmp_path / "Ni_top.bul").write_text("a1: 2.5 0 0\na2: 0 2.5 0\na3: 0 0 -2.5\npb: Ni 0 0 0\n")
    shutil.copy("ni.json" if "-i" in options else "ni_slab.i", "Ni_top.phs")
    before = {name: (tmp_path / name).read_bytes() for name in ("bulk.i", "slab.i", "Ni_top.phs", "Ni_top.bul")}
    (tmp_path / "t").mkdir()
    if stop:
        copy_files = Wrapper._copy_output_files

        def copy_and_stop(*args):
            copy_files(*args)
            raise RuntimeError("stopped")

        monkeypatch.setattr(Wrapper, "_copy_output_files", copy_and_stop)
    monkeypatch.setattr(
        sys, "argv", ["phsh.py", "--backend", "bvh", "-t", "t", "-g", "-r", "20", "25", "5", "-f", "cleed"] + options
    )

    if stop:
        with pytest.raises(RuntimeError, match="stopped"):
            phsh_main()
    else:
        assert phsh_main() == 2

    error = capsys.readouterr().err
    path = os.path.join(os.getcwd(), "Ni_top.phs")
    assert (
        "The input file '%s' changed during the calculation. Its original content is in '%s.original'"
        % (
            path,
            path,
        )
        in error
    )
    assert (tmp_path / "Ni_top.phs.original").read_bytes() == before.pop("Ni_top.phs")
    assert {name: (tmp_path / name).read_bytes() for name in before} == before


@pytest.mark.parametrize("folder_is_read_only", [False, True])
def test_input_file_which_the_user_edits_during_the_calculation_stays(
    tmp_path, monkeypatch, capsys, folder_is_read_only
):
    """Neither the new text nor the text of the calculation is lost, and no older file is replaced."""
    if folder_is_read_only and (os.name == "nt" or os.geteuid() == 0):
        pytest.skip("the folder can not be protected")
    folder = tmp_path / "in"
    folder.mkdir()
    monkeypatch.chdir(tmp_path)
    for name in ("bulk.i", "slab.i"):
        shutil.copy(os.path.join(RE_DIR, "cluster_Re_slab.i"), str(folder / name))
    before = (folder / "bulk.i").read_bytes()
    (folder / "bulk.i.original").write_text("older")

    def edit(*args, **kwargs):
        (folder / "bulk.i").write_text("edited")
        if folder_is_read_only:
            folder.chmod(0o500)
        return []

    monkeypatch.setattr(Wrapper, "autogen_from_input", edit)
    monkeypatch.setattr(sys, "argv", ["phsh.py", "--backend", "bvh", "-b", "in/bulk.i", "-s", "in/slab.i", "-g"])

    try:
        assert phsh_main() == 2
    finally:
        folder.chmod(0o700)

    saved = capsys.readouterr().err.split("Its original content is in '")[1].split("'")[0]
    assert (os.path.dirname(saved) == str(folder)) is not folder_is_read_only
    with open(saved, "rb") as handle:
        assert handle.read() == before
    os.remove(saved)
    assert (folder / "bulk.i").read_text() == "edited"
    assert (folder / "bulk.i.original").read_text() == "older"


@pytest.mark.skipif(os.name == "nt", reason="needs the permissions and names of POSIX")
@pytest.mark.parametrize("length", [20, 250])
def test_saved_content_is_private_and_a_long_name_does_not_lose_it(tmp_path, monkeypatch, capsys, length):
    """There is no space for '.original' in a name with 250 characters, 255 is the usual limit."""
    monkeypatch.chdir(tmp_path)
    name = "b" * (length - 2) + ".i"
    for target in (name, "slab.i"):
        shutil.copy(os.path.join(RE_DIR, "cluster_Re_slab.i"), target)
    before = (tmp_path / name).read_bytes()

    def change(*args, **kwargs):
        (tmp_path / name).write_text("changed")
        return []

    monkeypatch.setattr(Wrapper, "autogen_from_input", change)
    monkeypatch.setattr(sys, "argv", ["phsh.py", "--backend", "bvh", "-b", name, "-s", "slab.i", "-g"])

    assert phsh_main() == 2

    saved = capsys.readouterr().err.split("Its original content is in '")[1].split("'")[0]
    assert (os.path.dirname(saved) == os.getcwd()) is (length == 20)
    with open(saved, "rb") as handle:
        assert handle.read() == before
    assert os.stat(saved).st_mode & 0o077 == 0
    os.remove(saved)


def test_deleted_input_file_gets_its_content_back(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    for name in ("bulk.i", "slab.i"):
        shutil.copy(os.path.join(RE_DIR, "cluster_Re_slab.i"), name)
    before = (tmp_path / "bulk.i").read_bytes()
    monkeypatch.setattr(Wrapper, "autogen_from_input", lambda *args, **kwargs: os.remove("bulk.i") or [])
    monkeypatch.setattr(sys, "argv", ["phsh.py", "--backend", "bvh", "-b", "bulk.i", "-s", "slab.i", "-g"])

    assert phsh_main() == 2

    assert "changed during the calculation" in capsys.readouterr().err
    assert (tmp_path / "bulk.i").read_bytes() == before


@pytest.mark.parametrize("names", [("at_Re.i", "slab.i"), ("bulk.i", "at_Re.i")])
def test_atomic_calculation_does_not_replace_an_input_file(tmp_path, monkeypatch, capsys, names):
    """With --atorbs-only no name was compared, so the density of the atom replaced the file of the bulk."""
    monkeypatch.chdir(tmp_path)
    for name, source in zip(names, ("cluster_Re_bulk.i", "cluster_Re_slab.i")):
        shutil.copy(os.path.join(RE_DIR, source), name)
    before = [(tmp_path / name).read_text() for name in names]
    options = ["-b", names[0], "-s", names[1], "-t", str(tmp_path), "--atorbs-only"]
    monkeypatch.setattr(sys, "argv", ["phsh.py", "--backend", "bvh"] + options)

    assert phsh_main() == 2

    assert "would write into the input file 'at_Re.i'" in capsys.readouterr().err
    assert [(tmp_path / name).read_text() for name in names] == before
    assert sorted(os.listdir(".")) == sorted(names)


@pytest.mark.parametrize("wrapper", [Wrapper, PhaseshiftFactory("bvh").backend])
def test_missing_input_file_has_a_clear_message(tmp_path, wrapper):
    """There was an IndexError without the name of the file."""
    cluster = os.path.join(RE_DIR, "cluster_Re_slab.i")
    for names in (("nothere.bul", cluster), (cluster, "nothere.inp")):
        with pytest.raises(IOError, match="filename 'nothere....' not found"):
            wrapper.autogen_from_input(*names, tmp_dir=str(tmp_path))
    mtz_model = MTZ_model(Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])
    for load in (mtz_model.load_from_file, Converter.import_CLEED):
        with pytest.raises(IOError, match="filename 'nothere.i' not found"):
            load("nothere.i")


@pytest.mark.parametrize("first_line", ["Nickel cluster", "# comment\nRELA"])
def test_file_without_a_density_is_refused(tmp_path, first_line):
    """An input file for the muffin-tin program with the name at_Re.i gave phases of pi/2 without a message."""
    (tmp_path / "at_Re.i").write_text(first_line + "\n")

    with pytest.raises(ValueError, match="at_Re.i' is not the charge density of an atom, its first line is"):
        find_density("Re", str(tmp_path))


@pytest.mark.needs_programs
def test_density_of_an_element_above_99(tmp_path):
    """The charge had only stars in the file for Z = 100 and more, so at_Fm.i was also a density of Ni."""
    filename = Atorb.calculate_Q_density(element="Fm", output_dir=str(tmp_path), filename=str(tmp_path / "atorb_Fm"))
    with open(filename) as handle:
        text = handle.read()
    assert text.splitlines()[3].endswith(" 1000100.0")
    assert find_density("Fm", str(tmp_path)) == filename

    (tmp_path / "at_Ni.i").write_text(text)
    (tmp_path / "at_Md.i").write_text(text)
    for element in ("Ni", "Md"):
        with pytest.raises(ValueError, match="of an atom with Z = 100.0 and not of " + element):
            find_density(element, str(tmp_path))

    # a file of an earlier version. The muffin-tin program counts its electrons
    (tmp_path / "at_Fm.i").write_text(text.replace("100.0\n", "*****\n", 1))
    (tmp_path / "at_Ni.i").write_text(text.replace("100.0\n", "*****\n", 1))
    assert find_density("Fm", str(tmp_path)) == filename
    with pytest.raises(ValueError, match="of an atom with Z = ..... and not of Ni"):
        find_density("Ni", str(tmp_path))
    unitcell = Unitcell(4.0, 4.0, [[4.0, 0, 0], [0, 4.0, 0], [0, 0, 4.0]])
    mtz_model = MTZ_model(unitcell, [Atom("Fm", valence=0.0, radius=1.5)])
    mtz_model.gen_input(filename=str(tmp_path / "cluster.i"))
    mtz_model.calculate_MTZ(
        cluster_file=str(tmp_path / "cluster.i"), atomic_file=filename, output_file=str(tmp_path / "fm.bmtz")
    )
    assert -2.0 < mtz_model.mtz < -0.2


@pytest.mark.usefixtures("programs")
@pytest.mark.parametrize("wrapper", [Wrapper, PhaseshiftFactory("bvh").backend])
@pytest.mark.parametrize("charge", ["28.00", " 6.00", ""])
def test_density_of_another_element_is_refused(tmp_path, monkeypatch, wrapper, charge):
    """An existing at_Re.i was used without a look at its atomic number."""
    monkeypatch.chdir(tmp_path)
    with open(os.path.join(RE_DIR, "at_Re.i")) as handle:
        text = handle.read()
    (tmp_path / "at_Re.i").write_text(text.replace("75.00", charge, 1))

    with pytest.raises(ValueError, match="at_Re.i' has the charge density of an atom with Z = .* and not of Re"):
        wrapper.autogen_from_input(
            *[os.path.join(RE_DIR, "cluster_Re_%s.i" % name) for name in ("bulk", "slab")], tmp_dir=str(tmp_path)
        )

    assert (tmp_path / "at_Re.i").read_text() == text.replace("75.00", charge, 1)


@pytest.mark.usefixtures("programs")
@pytest.mark.parametrize("second_tag, second_file", [("A2", "A2.phs"), ("A1", "A_2.phs")])
def test_wrapper_makes_phase_files_with_phsh_cav(tmp_path, monkeypatch, second_tag, second_file):
    """
    The number of phases in the header was read as the highest l, so the phases could not be read.

    Two types with the same tag were one type for the package, but two types for the muffin-tin program.
    """
    phases = run_wrapper(tmp_path, monkeypatch, nform=0, second_tag=second_tag)
    expected_types = split_types(os.path.join(RE_DIR, "phasout_Re_cav"))

    assert sorted(phases) == ["A1.phs", second_file]
    for rows, (_, expected_rows) in zip((phases["A1.phs"], phases[second_file]), expected_types):
        assert len(rows) == len(expected_rows) == 45
        for row, expected in zip(rows, expected_rows):
            assert row[0] == pytest.approx(expected[0] / 27.21, abs=1e-4)
            for phase, expected_phase in zip(row[1:], expected[1:]):
                assert pi_distance(phase, expected_phase) < 1e-3


@pytest.mark.needs_programs
@pytest.mark.parametrize("nform", [0, 1, 2])
def test_an_old_density_in_the_folder_is_named(tmp_path, monkeypatch, nform):
    """run_wrapper puts a density of an older version there. It gave the old numbers without a message."""
    with pytest.warns(UserWarning, match="at_Re.i' does not say if it has the correction open-shells"):
        run_wrapper(tmp_path, monkeypatch, nform, range=(20.0, 60.0, 20.0))

    for name in ("A1.phs", "A2.phs"):
        header = (tmp_path / name).read_text().splitlines()[0]
        assert header.endswith(" (open-shells not certain: at_Re.i)")
    # the option --atorbs-only names it too, and a new density has no message
    files = [os.path.join(RE_DIR, "cluster_Re_%s.i" % name) for name in ("bulk", "slab")]
    with pytest.warns(UserWarning, match="at_Re.i' does not say if it has the correction open-shells"):
        phsh._generate_atomic_orbitals(*files, tmp_dir=str(tmp_path / "tmp"))
    (tmp_path / "tmp" / "at_Re.i").unlink()
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for _ in range(2):
            phsh._generate_atomic_orbitals(*files, tmp_dir=str(tmp_path / "tmp"))


@pytest.mark.needs_programs
def test_the_potential_names_old_densities_of_other_functions(tmp_path, monkeypatch):
    """autogen_atorbs and create_atorbs return an old file without a message, but nothing else reads these files."""
    (tmp_path / "Atorb").mkdir()
    old, cluster = str(tmp_path / "Atorb" / "at_Re.i"), str(tmp_path / "cluster.i")
    shutil.copyfile(os.path.join(RE_DIR, "atomic_Re.i"), old)
    mtz_model = MTZ_model(Unitcell(4.0, 4.0, 4.0 * np.eye(3)), [Atom("Re", valence=0.0, radius=2.5)])
    mtz_model.gen_input(filename=cluster)
    message = "The density of Re in '%s' does not say if it has the correction" % re.escape(old)
    with pytest.warns(UserWarning, match=message) as caught:  # this uses create_atorbs
        mtz_model.calculate_MTZ(cluster_file=cluster, output_file=str(tmp_path / "one.bmtz"))
    assert len(caught) == 1 and mtz_model.mtz.corrections == "open-shells not certain: at_Re.i"

    files = BVHWrapper().autogen_atorbs(["Re"], str(tmp_path / "Atorb"))
    joined = mtz_model.gen_atomic(input_files=files.values(), output_file=str(tmp_path / "joined.i"))
    with pytest.warns(UserWarning, match=message):
        mtz_model.calculate_MTZ(cluster_file=cluster, atomic_file=joined, output_file=str(tmp_path / "two.bmtz"))
    # the user makes the density again, but the old one is still in the joined file, which is the one to replace
    monkeypatch.chdir(tmp_path)
    Atorb.calculate_Q_density(element="Re", output_dir=str(tmp_path / "Atorb"))
    with pytest.warns(UserWarning, match=message.replace(re.escape(old), re.escape(joined))) as caught:
        mtz_model.calculate_MTZ(cluster_file=cluster, atomic_file=joined, output_file=str(tmp_path / "two.bmtz"))
    assert len(caught) == 1 and mtz_model.mtz.corrections == "open-shells not certain: joined.i"


@pytest.mark.usefixtures("programs")
@pytest.mark.parametrize("nform", [0, 1, 2])
def test_factory_makes_the_same_phase_files(tmp_path, monkeypatch, nform):
    """PhaseshiftFactory has its own steps. They stopped with an error or gave no files, and the order was random."""
    results = []
    for name, wrapper in (("wrapper", Wrapper), ("factory", PhaseshiftFactory("bvh").backend)):
        (tmp_path / name).mkdir()
        results.append(run_wrapper(tmp_path / name, monkeypatch, nform, wrapper=wrapper, range=(20.0, 60.0, 20.0)))

    assert sorted(results[0]) == ["A1.phs", "A2.phs"]
    assert results[1] == results[0]


@pytest.mark.usefixtures("programs")
def test_wrapper_makes_phase_files_with_phsh_wil(tmp_path, monkeypatch):
    """The phases of all types were in the file of the first type, and no phase files were returned."""
    phases = run_wrapper(tmp_path, monkeypatch, nform=1)
    expected_rows = read_rows(os.path.join(RE_DIR, "phasout_Re_wil"), 1 + 2 * 9)

    assert sorted(phases) == ["A1.phs", "A2.phs"]
    for i, filename in enumerate(["A1.phs", "A2.phs"]):
        assert len(phases[filename]) == len(expected_rows) == 30
        for row, expected in zip(phases[filename], expected_rows):
            assert row[0] == pytest.approx(expected[0], abs=1e-3)
            assert row[1:] == pytest.approx(expected[1 + 9 * i : 10 + 9 * i], abs=1e-3)


@pytest.mark.needs_programs
def test_phsh_wil_stops_at_the_end_of_the_input(tmp_path, monkeypatch):
    """
    IX=0 ends the input. The original program stops here, without phases.

    phsh_wil went on with the potential of the type before and wrote 540 phases.
    """

    def program(mufftin, phasout, *outputs):
        with open(mufftin) as handle:
            head, tail = handle.read().rsplit("&NL16 ", 1)
        with open(mufftin, "w") as handle:
            handle.write(head + "&NL16 IX=0," + tail)
        with open(phasout, "w") as handle:
            handle.write("phases of an earlier calculation\n")
        libphsh.phsh_wil(mufftin, phasout, *outputs)

    assert_refused("no potential or wrong values for atom type 2", run_nonrelativistic, tmp_path, program, 1)

    monkeypatch.setattr("phaseshifts.phsh.phsh_wil", program)
    (tmp_path / "wrapper").mkdir()
    with pytest.raises(RuntimeError, match="atom type 2"):
        run_wrapper(tmp_path / "wrapper", monkeypatch, nform=1)


@pytest.mark.needs_programs
@pytest.mark.parametrize("name", ["", " "])
@pytest.mark.parametrize(
    "program, nform, log", [("phsh_cav", 0, "zph.o"), ("phsh_wil", 1, "zph.o"), ("phsh_rel", 2, "inpdat")]
)
def test_blank_file_names_mean_the_default_names(tmp_path, program, nform, log, name):
    """The default name was cut to the length of the given name, so " " gave a file "i" or "m"."""
    run_nonrelativistic(tmp_path, getattr(libphsh, program), nform)
    (tmp_path / "default").mkdir()
    shutil.copy(str(tmp_path / "mufftin.d"), str(tmp_path / "default"))
    code = "import sys; from phaseshifts.lib import libphsh; getattr(libphsh, sys.argv[1])(*sys.argv[2:])"
    subprocess.run(
        [sys.executable, "-c", code, program] + 4 * [name], timeout=60, check=True, cwd=str(tmp_path / "default")
    )

    assert sorted(os.listdir(str(tmp_path / "default"))) == sorted(["mufftin.d", "phasout", "dataph", log])
    assert (tmp_path / "default" / "phasout").read_text() == (tmp_path / "phasout").read_text()


@pytest.mark.usefixtures("programs")
@pytest.mark.parametrize("nform, highest", [(0, 11), (1, 8), (2, 12)])
def test_wrapper_limits_lmax_to_the_calculated_phases(tmp_path, monkeypatch, capsys, nform, highest):
    """phsh_cav has l = 0 to 11 and phsh_rel l = 0 to 12. A higher lmax gave an IndexError."""
    phases = run_wrapper(tmp_path, monkeypatch, nform, lmax=highest + 1, range=(20.0, 60.0, 20.0))

    assert sorted(phases) == ["A1.phs", "A2.phs"]
    assert all(len(row) == 1 + highest + 1 for rows in phases.values() for row in rows)  # energy and l = 0 to highest
    assert "ends at l = {0}, lmax is {0} instead of {1}".format(highest, highest + 1) in capsys.readouterr().out


@pytest.mark.parametrize("wrapper", [Wrapper(), BVHWrapper()])
def test_wrapper_refuses_atoms_which_are_too_close(tmp_path, monkeypatch, wrapper):
    """The programs calculate phases for every cell, also if images of the atoms are at the same place."""
    with pytest.raises(CoordinatesError, match="are only 0.83 Angstroms apart"):
        run_wrapper(tmp_path, monkeypatch, 2, wrapper=wrapper, height="0.3000")


def read_potential(filename):
    with open(filename) as handle:
        return [float(number.replace("D", "E")) for number in re.findall(r"-?\d*\.\d+E[-+]\d\d", handle.read())]


def run_cavpot(folder, basis, sites):
    """Return the muffin-tin zero and the potentials for two Re atoms in Angstroms."""
    folder.mkdir()
    cluster, mufftin, output, info = [str(folder / name) for name in ("cluster.i", "mufftin.d", "bmtz.o", "info.txt")]
    atoms = [Atom("Re", coordinates=site, tag=tag, radius=1.37) for site, tag in zip(sites, ["A1", "A2"])]
    MTZ_model(Unitcell(max(math.hypot(*vector[:2]) for vector in basis), 4.46, basis), atoms).gen_input(
        filename=cluster
    )

    mtz = libphsh.cavpot("", 0, os.path.join(RE_DIR, "atomic_Re.i"), cluster, mufftin, output, info)

    return float(mtz), read_potential(mufftin)


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "basis_change, moves",
    [
        ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, 0, 0], [30, 0, 0]]),  # an atom 30 cells away
        ([[1, 0, 0], [0, 1, 0], [0, 0, 1]], [[0, -40, 0], [3, 5, -20]]),
        ([[1, 0, 0], [3, 1, 0], [0, 0, 1]], [[0, 0, 0], [0, 0, 0]]),  # oblique cells
        ([[0, 1, 0], [-1, 4, 0], [0, 0, 1]], [[0, 0, 0], [0, 0, 0]]),
        ([[1, 0, 0], [0, 1, 0], [5, -2, 1]], [[0, 0, 0], [0, 0, 0]]),
    ],
)
def test_equivalent_cells_have_the_same_potential(tmp_path, basis_change, moves):
    """The routine nbr looks for neighbours in a fixed number of cells and missed some of them."""
    basis = [[1.38, -2.3902, 0.0], [1.38, 2.3902, 0.0], [0.0, 0.0, 4.46]]
    sites = [[0.0, 0.0, 0.0], [1.38, 0.7967, 2.23]]

    def combine(numbers):
        return [sum(number * vector[i] for number, vector in zip(numbers, basis)) for i in range(3)]

    mtz, potential = run_cavpot(tmp_path / "normal", basis, sites)
    moved_sites = [[x + dx for x, dx in zip(site, combine(move))] for site, move in zip(sites, moves)]
    other_mtz, other_potential = run_cavpot(
        tmp_path / "other", [combine(numbers) for numbers in basis_change], moved_sites
    )

    # the file has four decimals in units of a, so the lattice is less exact for long vectors
    assert other_mtz == pytest.approx(mtz, abs=2e-3)
    assert other_potential == pytest.approx(potential, rel=1e-3, abs=4e-3)


@pytest.mark.needs_programs
def test_cavpot_matches_original_program(tmp_path):
    """
    The second of the two atom types had too few neighbours, because nbr left the loop over the types too early.

    The library gets the muffin-tin zero of phsh1, so the other parts of the potential can be compared.
    The differences were up to 0.0008 Ry. They are up to 0.0004 Ry now, and 0.00023 with the correction "precision",
    because each atom has exactly Z electrons. In phsh1 it ends at 38 Bohr, so an error of the charge has more
    influence.
    """
    mufftin, output, info = [str(tmp_path / name) for name in ("mufftin.d", "bmtz.o", "info.txt")]

    libphsh.cavpot(
        "-1.61611462",
        1,
        os.path.join(RE_DIR, "atomic_Re.i"),
        os.path.join(RE_DIR, "cluster_Re_bulk.i"),
        mufftin,
        output,
        info,
    )
    potential = read_potential(mufftin)
    expected = read_potential(os.path.join(RE_DIR, "mufftin_Re_bulk.d"))

    assert len(potential) == len(expected) == 2 * 321
    # 150 Ry beside the nucleus are not better than 0.0008 Ry in single precision with the compiler for Windows
    assert potential == pytest.approx(expected, abs=5e-4, rel=1e-5)


def run_cavpot_with_changed_density(folder, factor):
    """Return the muffin-tin zero and the potentials of Re for the density times the factor, and the info file."""
    with open(os.path.join(RE_DIR, "atomic_Re.i")) as handle:
        text = handle.read()
    names = [str(folder / filename) for filename in ("atomic.i", "mufftin.d", "bmtz.o", "info.txt")]
    with open(names[0], "w") as handle:
        handle.write(re.sub(r"(?m)^ *\d+\.\d{11}$", lambda match: "%15.11f" % (factor * float(match.group())), text))
    mtz = libphsh.cavpot("", 0, names[0], os.path.join(RE_DIR, "cluster_Re_bulk.i"), *names[1:])
    with open(names[3]) as handle:
        return [mtz] + (read_potential(names[1]) if os.path.exists(names[1]) else []), handle.read()


@pytest.mark.needs_programs
@pytest.mark.parametrize("factor", [1.0001, 0.9999])
def test_cavpot_normalises_the_density_of_a_neutral_atom(tmp_path, factor):
    """
    The charge of the densities was too small by up to 0.0017 of 75, because of the interpolation.

    So the potential of a neutral atom had a long tail, and the muffin-tin zero depended on the number of atoms in the
    sum.
    """
    expected = run_cavpot_with_changed_density(tmp_path, 1.0)[0]

    assert run_cavpot_with_changed_density(tmp_path, factor)[0] == pytest.approx(expected, abs=5e-4)


@pytest.mark.needs_programs
@pytest.mark.parametrize("factor, number", [(0.99, "74.2500"), (74.985 / 75, "74.9850"), (76.0 / 75, "76.0000")])
def test_cavpot_refuses_the_density_of_an_ion(tmp_path, factor, number):
    """The sum of the potentials of charged atoms does not converge, so the muffin-tin zero had no meaning."""
    message = "The charge density of 'RHENIUM A' has %s electrons, but the nuclear charge is 75.0000" % number

    assert_refused(message, run_cavpot_with_changed_density, tmp_path, factor)

    assert os.listdir(str(tmp_path)) == ["atomic.i"]


HYDROGEN_FUNCTION = """CLEM
Hydrogen
   0
   1
   1
   1    1.00000
   0
    1.00000
{occupation:11.5f}
  -1
   0
"""


def herman_skillman_hydrogen(occupation, points=241):
    """Return a table with r R(r) = 2 r exp(-r) on the mesh of Herman and Skillman. Its step doubles after 40 points."""
    step, radii = 0.005 * 0.88534138, [0.0]
    for i in range(points - 1):
        step *= 2 if i % 40 == 0 else 1
        radii.append(radii[-1] + step)
    lines = ["HERM", "Hydrogen", "%9.4f" % 1.0, "   0", "  40", "   1", "%4i%4i%9.4f" % (0, len(radii), occupation)]
    values = ["%9.4f" % (2 * radius * math.exp(-radius)) for radius in radii]
    return "\n".join(lines + ["".join(values[i : i + 5]) for i in range(0, len(values), 5)]) + "\n"


@pytest.mark.needs_programs
@pytest.mark.parametrize("occupation, neutral", [(0.5, True), (0.4925, False)])
def test_electrons_of_all_density_formats_are_counted(tmp_path, monkeypatch, occupation, neutral):
    """The two formats have the same wave function of hydrogen, once as a table with four decimals."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "cluster.i").write_text(HYDROGEN_CLUSTER)
    results = []
    for text in (
        HYDROGEN_FUNCTION.format(occupation=occupation),
        herman_skillman_hydrogen(occupation),
        herman_skillman_hydrogen(occupation, 250),  # the largest table. The point after its end was used
    ):
        (tmp_path / "atomic.i").write_text(text)
        arguments = ["", 0, "atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt"]
        if neutral:
            results.append(libphsh.cavpot(*arguments))
        else:
            assert_refused("has 0.9850 electrons", libphsh.cavpot, *arguments)

    if neutral:
        assert results[1:] == pytest.approx([results[0]] * 2, abs=2e-4)


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "text, reason",
    [
        ("", "is missing"),
        ("# comment\n" + HYDROGEN_FUNCTION, "unknown format"),
        (HYDROGEN_FUNCTION[:40], "too early"),
        ("RELA\ntext\n0\ntext\n", "not a number"),
    ],
)
def test_cavpot_refuses_a_file_without_a_density(tmp_path, monkeypatch, text, reason):
    """The result was a muffin-tin zero of 0.0, and all phases were pi/2."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "cluster.i").write_text(HYDROGEN_CLUSTER)
    (tmp_path / "atomic.i").write_text(text)

    assert_refused(reason, libphsh.cavpot, "", 0, "atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")
    assert_refused("atomic.i", libphsh.cavpot, "", 0, "atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")

    assert sorted(os.listdir(str(tmp_path))) == ["atomic.i", "cluster.i"]


@pytest.mark.parametrize("text", [HYDROGEN_FUNCTION.format(occupation=0.5), herman_skillman_hydrogen(0.5)])
def test_other_density_formats_are_found(tmp_path, text):
    (tmp_path / "at_H.i").write_text(text)

    assert find_density("H", str(tmp_path)) == str(tmp_path / "at_H.i")


@pytest.mark.parametrize("charge, found", [("28.00", True), (" 2800", True), (" 28.0", True), ("   28", False)])
def test_nuclear_charge_without_a_point_is_read_as_in_fortran(tmp_path, charge, found):
    """The Fortran programs read ' 2800' as 28.00, but the file was refused as the density of another element."""
    (tmp_path / "at_Ni.i").write_text("RELA\nNickel\n   0\n" + "%15.8f%15.8f%5d%s\n" % (1e-4, 50, 1000, charge))

    if found:
        assert find_density("Ni", str(tmp_path)) == str(tmp_path / "at_Ni.i")
    else:
        with pytest.raises(ValueError, match="of an atom with Z = 28 and not of Ni"):
            find_density("Ni", str(tmp_path))


# the occupation 0.51978 gives one electron, because the functions are not normalised
CLEMENTI_HYDROGEN = """CLEM
Hydrogen
   0
   1
   2
   1   40.00000
   1    1.00000
   0
    0.02000    0.98000
    0.51978
  -1
   0
"""

HYDROGEN_CLUSTER = """Hydrogen
  5.0000
  1.0000  0.0000  0.0000
  0.0000  1.0000  0.0000
  0.0000  0.0000  1.0000
   1
Hydrogen H
   1  1.0000  0.0000  1.5000
  0.0000  0.0000  0.0000
   2
  0.7000
  10
"""


@pytest.mark.needs_programs
def test_cavpot_uses_all_terms_of_a_clementi_wave_function(tmp_path, monkeypatch):
    """The expected values are from phsh1 (as changed for Re) and phsh2. The first term below exp(-80) ended the sum."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "atomic.i").write_text(CLEMENTI_HYDROGEN)
    (tmp_path / "cluster.i").write_text(HYDROGEN_CLUSTER)

    # with the muffin-tin zero of phsh1, the sum of the library has more atoms
    libphsh.cavpot("-0.561959", 1, "atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")
    with_radii_of_the_original("mufftin.d", "mufftin.d")
    libphsh.phsh_rel("mufftin.d", "phasout", "dataph.d", "inpdat")

    lines = (tmp_path / "phasout").read_text().splitlines()
    assert [float(lines[2][i : i + 8]) for i in (9, 17, 25)] == pytest.approx([1.01649, 0.11507, 0.00764], abs=2e-5)


# r R(r) in Clementi's form: 2 r (1 - r) exp(-r) with a node, and the 2p function r^2 exp(-r/2) / sqrt(24)
CLEMENTI_NODE = """CLEM
Hydrogen
{iprint:4d}
   1
   2
   1    1.00000
   2    1.00000
   0
    1.00000   -1.73205
    0.50000
  -1
   0
"""
CLEMENTI_2P = """CLEM
Hydrogen
{iprint:4d}
   1
   1
   2    0.50000
   1
    1.00000
    0.16667
  -1
   0
"""


def logarithmic_density(density, iprint):
    """Return a density, which is 4 pi r^2 times the number of electrons per volume, in the format of phsh0."""
    first, last, size = 1e-4, 60.0, 1000
    lines = ["RELA", "Hydrogen", "%4d" % iprint, "%15.8E%15.8E%5i" % (first, last, size)]
    radii = [first * (last / first) ** (i / float(size)) for i in range(1, size + 1)]
    return "\n".join(lines + ["%15.11f" % density(radius) for radius in radii]) + "\n"


@pytest.mark.needs_programs
@pytest.mark.parametrize("form", ["CLEM", "RELA"])
@pytest.mark.parametrize("iprint", [0, 1])
@pytest.mark.parametrize(
    "clementi, density, zero",
    [
        (CLEMENTI_NODE, lambda r: (2 * r * (1 - r) * math.exp(-r)) ** 2, -0.66356),
        (CLEMENTI_2P, lambda r: r**4 * math.exp(-r) / 24, -1.31508),
    ],
    ids=["node", "2p"],
)
def test_density_which_is_zero_inside_of_the_atom(tmp_path, monkeypatch, form, iprint, clementi, density, zero):
    """
    The density ended at the first radius where it is tiny, and with IPRINT = 1 in all formats.

    The atom with a node lost everything outside of 1 Bohr, so the muffin-tin zero was 0. The 2p density is tiny near
    the nucleus, so nothing was left. The expected values are from a separate calculation.
    """
    monkeypatch.chdir(tmp_path)
    text = clementi.format(iprint=iprint) if form == "CLEM" else logarithmic_density(density, iprint)
    (tmp_path / "atomic.i").write_text(text)
    (tmp_path / "cluster.i").write_text(HYDROGEN_CLUSTER.replace("0.7000", "0.7200"))

    result = libphsh.cavpot("", 0, "atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")

    assert result == pytest.approx(zero, abs=1e-3)


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "form, number, message",
    [
        ("RELA", " 1.00", None),
        ("RELA", " 2.00", "nuclear charge 2.0000, but the input file has 1.0000."),
        ("RELA", "  100", None),  # a number without a point has two decimals, as in the original format
        ("RELA", "  200", "nuclear charge 2.0000, but the input file has 1.0000."),
        ("RELA", "*****", None),  # an old file of an atom with Z >= 100
        ("RELA", "", None),
        ("HERM", "%9.4f" % 1.0, None),
        ("HERM", "%9.4f" % 2.0, "nuclear charge 2.0000, but the input file has 1.0000."),
    ],
)
def test_density_of_an_ion_of_another_element(tmp_path, monkeypatch, form, number, message):
    """He+ has one electron, so its density was used for H. The muffin-tin zero was -0.159 instead of -0.429 Ry."""
    monkeypatch.chdir(tmp_path)
    if form == "RELA":
        text = logarithmic_density(lambda r: 4 * r**2 * math.exp(-2 * r), 0).replace(" 1000\n", " 1000%s\n" % number, 1)
    else:
        text = herman_skillman_hydrogen(0.5).replace("%9.4f" % 1.0, number, 1)
    (tmp_path / "atomic.i").write_text(text)
    (tmp_path / "cluster.i").write_text(HYDROGEN_CLUSTER)

    arguments = ["", 0, "atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt"]
    if message:
        assert_refused(message, libphsh.cavpot, *arguments)
    else:
        assert math.isfinite(libphsh.cavpot(*arguments))


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "radius, touching, zero", [(0.4727, True, None), (0.4728, False, None), (0.4777, False, -0.913862)]
)
def test_exact_volume_of_spheres_which_overlap_a_little(tmp_path, monkeypatch, radius, touching, zero):
    """An overlap below 0.01 Bohr was not counted, so the check of the volume refused a correct muffin-tin zero."""
    monkeypatch.chdir(tmp_path)
    head = "atom\n  1.3370\n  1.0000  0.0000  0.0000\n  0.0000  1.0000  0.0000\n  0.0000  0.0000  1.0000\n   1\nH\n"
    sites = "  0.0000  0.0000  0.0000\n  0.0000  0.5000  0.5000\n  0.5000  0.0000  0.5000\n  0.5000  0.5000  0.0000\n"
    numbers = "   4  1.0000  0.0000%8.4f\n" % radius
    (tmp_path / "cluster.i").write_text(head + numbers + sites + "   2\n  0.7200\n%4i\n" % (60 if zero else 6))
    # a narrow function, because this cell is very small
    density = "CLEM\nHydrogen\n   0\n   1\n   1\n   1    8.00000\n   0\n    1.00000\n    0.50000\n  -1\n   0\n"
    (tmp_path / "atomic.i").write_text(density)

    result = libphsh.cavpot("", 0, "atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")

    text = (tmp_path / "info.txt").read_text()
    assert ("from the radii" in text) is touching
    assert math.isfinite(result)
    if zero:
        volume = float(text.split("their part of the cell")[1].split()[0])
        assert volume == pytest.approx(0.5653, abs=5e-4)
        assert result == pytest.approx(zero, abs=1e-4)


@pytest.mark.needs_programs
def test_madelung_correction_for_all_atom_types(tmp_path, monkeypatch):
    """
    Compare the correction for two atom types in the NaCl structure with the Madelung constant.

    The original program phsh1 can not be the reference, because it has the same fault: the
    correction of the second type was zero.
    """
    monkeypatch.chdir(tmp_path)
    lattice, charge, madelung = 7.0, 0.5, 1.747565
    face_centred = [(0, 0, 0), (0.5, 0.5, 0), (0.5, 0, 0.5), (0, 0.5, 0.5)]
    head, tail = HYDROGEN_CLUSTER.replace("5.0000", "%.4f" % lattice).split("   1\nHydrogen H\n")
    cluster = head + "   2\n"
    for name, shift, valence in (("H1", 0.0, charge), ("H2", 0.5, -charge)):
        cluster += "Hydrogen {}\n   4  1.0000{:8.4f}  1.5000\n".format(name, valence)
        cluster += "".join("{:8.4f}{:8.4f}{:8.4f}\n".format(x + shift, y, z) for x, y, z in face_centred)
    cluster += tail.split("\n", 2)[2]
    (tmp_path / "atomic.i").write_text(CLEMENTI_HYDROGEN * 2)
    (tmp_path / "cluster.i").write_text(cluster)

    libphsh.cavpot("", 0, "atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")

    rows = re.findall(r"^ +(\d\.\d{5})" + 4 * r" +(-?\d\.\d{6}E[-+]\d\d)" + "$", open("info.txt").read(), re.MULTILINE)
    assert len(rows) % 2 == 0 and len(rows) > 300
    first, second = rows[: len(rows) // 2], rows[len(rows) // 2 :]
    for row, other in list(zip(first, second))[100:]:
        radius = float(row[0])
        expected = 4 * charge / radius - 4 * madelung * charge / (lattice / 2)  # in Rydberg
        assert float(row[3]) - float(other[3]) == pytest.approx(expected, rel=5e-3)


@pytest.mark.needs_programs
@pytest.mark.parametrize("cell", [[(1, 0), (0, 1), (0, 0)], [(1, 0), (3, 1), (0, 0)], [(1, 0), (2, 1), (0, -3)]])
def test_madelung_correction_for_oblique_cells(tmp_path, monkeypatch, cell):
    """The sums had a fixed number of cells for each vector, so they were not complete if the vectors are oblique."""
    monkeypatch.chdir(tmp_path)
    lattice, charge, madelung = 7.0, 0.5, 1.747565
    first, second, third = (0.5, 0.5, 0.0), (0.5, 0.0, 0.5), (0.0, 0.5, 0.5)
    vectors = [[i * x + j * y for x, y in zip(first, second)] for i, j in cell]
    vectors[2] = [x + y for x, y in zip(vectors[2], third)]
    lines = ["NaCl", "%8.4f" % lattice] + ["%8.4f%8.4f%8.4f" % tuple(vector) for vector in vectors] + ["   2"]
    for site, valence in ((0.0, charge), (0.5, -charge)):
        lines += ["Hydrogen", "   1  1.0000%8.4f  1.5000" % valence, "%8.4f  0.0000  0.0000" % site]
    (tmp_path / "cluster.i").write_text("\n".join(lines + ["   2", "  0.7000", "  10"]) + "\n")
    (tmp_path / "atomic.i").write_text(CLEMENTI_HYDROGEN * 2)

    libphsh.cavpot("", 0, "atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")

    text = (tmp_path / "info.txt").read_text()
    rows = re.findall(r"^ +(\d\.\d{5})" + 4 * r" +(-?\d\.\d{6}E[-+]\d\d)" + "$", text, re.MULTILINE)
    for row, other in list(zip(rows[: len(rows) // 2], rows[len(rows) // 2 :]))[100:]:
        expected = 4 * charge / float(row[0]) - 4 * madelung * charge / (lattice / 2)  # in Rydberg
        assert float(row[3]) - float(other[3]) == pytest.approx(expected, rel=5e-3)


@pytest.mark.needs_programs
def test_madelung_correction_for_more_than_five_atom_types(tmp_path, monkeypatch):
    """The arrays were for five types, so the sixth one overwrote the prefactor of the first one (also in phsh1)."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "atomic.i").write_text(CLEMENTI_HYDROGEN * 8)
    lines = ["Hydrogen", "%8.4f" % 32.0, "  1.0000  0.0000  0.0000", "  0.0000  0.1250  0.0000"]
    lines += ["  0.0000  0.0000  0.1250", "   8"]
    for i in range(8):  # a line of charges with alternating signs
        charge = 0.5 - i % 2
        lines += ["H%i" % i, "   1  1.0000%8.4f  1.5000" % charge, "%8.4f  0.0000  0.0000" % (i / 8.0)]
    (tmp_path / "cluster.i").write_text("\n".join(lines + ["   2", "  0.7000", "  10"]) + "\n")

    libphsh.cavpot("", 0, "atomic.i", "cluster.i", "mufftin.d", "bmtz.o", "info.txt")

    potential = read_potential("mufftin.d")
    size = len(potential) // 8
    types = [potential[i * size : (i + 1) * size] for i in range(8)]
    for i in range(2, 8):  # the types with the same charge have the same surroundings
        assert types[i] == pytest.approx(types[i % 2], abs=1e-3)


@pytest.mark.needs_programs
def test_resonance_with_different_spins_gives_a_warning(tmp_path, monkeypatch):
    """
    The phase of a file is the mean of both spins. Near a resonance they differ by up to pi/2, and the mean can jump.

    For the 89 elements with a density this happens only below 20 eV, with a usual lattice constant.
    """
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    cell = Unitcell(4.0, 4.0, [[4.0, 0, 0], [0, 4.0, 0], [0, 0, 4.0]])
    atoms = [Atom("Pb", tag="Pb_top", coordinates=[0.0, 0.0, 0.0], radius=1.6)]
    for name in ("bulk.i", "slab.i"):
        MTZ_model(cell, atoms).gen_input(filename=name)
    options = {"tmp_dir": str(tmp_path), "format": "cleed"}

    with pytest.warns(UserWarning) as records:
        Wrapper.autogen_from_input("bulk.i", "slab.i", range=(0.5, 10.0, 0.5), **options)

    texts = [str(record.message) for record in records if "resonance" in str(record.message)]
    assert len(texts) == 1
    assert "Pb_top has a resonance for l = 1. The phases of the two spins differ by more than pi/4 from" in texts[0]
    first, last = [float(number) for number in re.findall(r"(\d+\.\d+)", texts[0])]
    assert 0.5 < first < last < 4.0
    with open("slab_inpdat.txt", encoding="ascii") as handle:  # some characters were not defined
        assert " WARNING: " in handle.read()

    with warnings.catch_warnings():
        warnings.simplefilter("error")
        Wrapper.autogen_from_input("bulk.i", "slab.i", range=(20.0, 600.0, 5.0), **options)


@pytest.mark.needs_programs
def test_hartfock_matches_original_program(tmp_path):
    """
    Compare the density of Re with the recorded one. The calculation did not converge within 60 s on one computer,
    if the last grid points of the orbitals were undefined.
    """
    shutil.copy(os.path.join(RE_DIR, "atorb_Re"), str(tmp_path / "atorb_Re"))
    code = "from phaseshifts.lib import libphsh; libphsh.hartfock('atorb_Re')"

    subprocess.run([sys.executable, "-c", code], cwd=str(tmp_path), timeout=60, check=True, stdout=subprocess.DEVNULL)

    density, expected = [
        [float(number.replace("D", "E")) for line in open(filename).read().splitlines()[3:] for number in line.split()]
        for filename in (str(tmp_path / "at_Re.i"), os.path.join(RE_DIR, "at_Re.i"))
    ]
    assert len(expected) == 1003
    assert density == pytest.approx(expected, abs=1e-5)


@pytest.mark.needs_programs
def test_density_does_not_depend_on_an_earlier_calculation(tmp_path, monkeypatch):
    """The mean over the levels of the line "u" was also used for a later file without it, or for no reason at all."""
    monkeypatch.chdir(tmp_path)
    text = open(Atorb.gen_input("Ni", filename="atorb_Ni.txt", output="at_Ni.i")).read()
    assert text.count("\na\n") == 1

    def density(changed_text):
        (tmp_path / "atorb.txt").write_text(changed_text)
        assert libphsh.hartfock("atorb.txt") == 0
        return (tmp_path / "at_Ni.i").read_text()

    first = density(text)
    averaged = density(text.replace("\na\n", "\nu\n1\na\n"))

    assert averaged != first
    assert density(text) == first


def read_density(filename):
    """Return the charge density on the 1000 grid points."""
    with open(str(filename)) as handle:
        return [float(number.replace("D", "E")) for number in handle.read().split()[-1000:]]


def run_hartfock(folder, text):
    """Run hartfock for an input text and return the charge density on the 1000 grid points."""
    (folder / "atorb").write_text(text)
    libphsh.hartfock("atorb")
    return read_density(folder / "at_out.i")


ALUMINIUM = """i
13 1000
d
0
x
1.0d0
a
0 5 0.5 0.0005 100
1 0 0 -0.5 1 2.0
2 0 0 -0.5 1 2.0
2 1 1 -1.0 1 6.0
3 0 0 -0.5 1 2.0
3 1 1 -1.0 1 1.0
w
at_out.i
q
"""

NITROGEN_WITH_SPIN = """i
7 1000
d
0
x
0.0d0
a
0 6 0.5 0.0005 100
1 0 0 0.5 1 1.0
1 0 0 0.5 -1 1.0
2 0 0 -0.5 1 2.0
2 1 1 0.5 1 1.0
2 1 0 0.5 -1 1.0
2 1 -1 0.5 1 1.0
w
at_out.i
q
"""


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "text, expected",
    [
        (ALUMINIUM, [0.79385, 10.27555, 8.64172, 1.60936, 0.02541, 0.0, 0.0]),
        (NITROGEN_WITH_SPIN, [0.32337, 4.48831, 3.22113, 1.50979, 0.0, 0.0, 0.0]),
    ],
    ids=["local exchange", "open levels with spin"],
)
def test_hartfock_counts_all_pairs_of_levels(tmp_path, monkeypatch, text, expected):
    """The expected values are from phsh0. A pair without exchange term ended the sum over the other levels."""
    monkeypatch.chdir(tmp_path)

    assert run_hartfock(tmp_path, text)[399::100] == pytest.approx(expected, abs=1e-4)


@pytest.mark.needs_programs
def test_hartfock_can_run_twice_for_the_same_input(tmp_path):
    """The input file was still open at its end, so the second call stopped the process with a runtime error."""
    (tmp_path / "atorb").write_text(ALUMINIUM)
    code = "from phaseshifts.lib import libphsh; libphsh.hartfock('atorb'); libphsh.hartfock('atorb')"

    subprocess.run([sys.executable, "-c", code], cwd=str(tmp_path), timeout=60, check=True)

    assert (tmp_path / "at_out.i").exists()


ONE_ELECTRON = """i
{charge} 1000
d
{relativity}
x
0.0d0
a
0 1 {ratio} 0.0005 100
{level} 0 0 -0.5 1 1.0
w
at_out.i
q
"""
CROSSING_PSEUDO = "c\n0.0 1.0 1.0 1.0\np\n4 0.0 10.0\n5.0 0.5\n2.0 1.0\nw\n"


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "text, message",
    [
        (ONE_ELECTRON.format(charge=1, relativity=0, ratio=0.5, level=30), "no solution for one of the levels"),
        (ONE_ELECTRON.format(charge=140, relativity=1, ratio=0.5, level=1), "failed"),
        (ALUMINIUM.replace("w\n", CROSSING_PSEUDO), "failed"),
    ],
    ids=["no solution", "large Z", "pseudopotential"],
)
def test_hartfock_writes_no_density_after_a_failure(tmp_path, monkeypatch, text, message):
    """The original program stops in all these cases."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "atorb").write_text(text)

    assert_refused(message, libphsh.hartfock, "atorb")

    assert os.listdir(str(tmp_path)) == ["atorb"]


HELIUM = """i
2 1000
d
0
x
0.0d0
a
{levels}
w
at_out.i
q
"""
HELIUM_LEVELS = "0 2 {ratio} 0.0005 100\n1 0 0 -0.5 1 1.0\n2 0 0 -0.5 1 1.0"


@pytest.mark.needs_programs
def test_frozen_levels_need_an_earlier_calculation(tmp_path, monkeypatch):
    """The levels were not defined, so the result depended on the calculation before in the same process."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "atorb_He").write_text(HELIUM.format(levels=HELIUM_LEVELS.format(ratio=0.5).replace("0 2", "1 2")))

    with pytest.raises(RuntimeError, match="the levels of the core .relic. are not from an earlier calculation"):
        Atorb.calculate_Q_density(input="atorb_He")
    assert os.listdir(str(tmp_path)) == ["atorb_He"]

    frozen = "1 2 0.5 0.0005 100\n2 0 0 -0.5 1 1.0"
    # the frozen level is known after the calculation of all levels
    both = run_hartfock(tmp_path, HELIUM.format(levels=HELIUM_LEVELS.format(ratio=0.5)))
    again = run_hartfock(tmp_path, HELIUM.format(levels=HELIUM_LEVELS.format(ratio=0.5) + "\na\n" + frozen))
    assert again == pytest.approx(both, abs=2e-3)


@pytest.mark.needs_programs
@pytest.mark.parametrize("ratio", ["1.0", "1.5", "0.0", "-0.5"])
def test_mixing_ratio_must_be_between_0_and_1(tmp_path, monkeypatch, ratio):
    """The test of convergence is always true for 1 or more, so phsh0 and the library stopped after the first step."""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "atorb_He").write_text(HELIUM.format(levels=HELIUM_LEVELS.format(ratio=ratio)))

    with pytest.raises(RuntimeError, match="the mixing ratio must be above 0 and below 1"):
        Atorb.calculate_Q_density(input="atorb_He")

    assert os.listdir(str(tmp_path)) == ["atorb_He"]


@pytest.mark.needs_programs
@pytest.mark.parametrize("ratio", [0.05, 0.3, 0.7, 0.9, 0.99, 0.9999])
def test_density_does_not_depend_on_the_mixing_ratio(tmp_path, monkeypatch, ratio):
    """
    The change of the levels was multiplied by (1 - ratio) / ratio, so nearly every step was good enough near 1.

    The largest value of the density of He was 2.1654 for 0.9999 and 1.7236 for 0.99, it is 1.7327.
    For 0.9 it was 1.7413, because one small change of the levels was chance.
    """
    monkeypatch.chdir(tmp_path)
    level = "0 1 {ratio} 0.0005 100\n1 0 0 -0.5 1 2.0"

    density = run_hartfock(tmp_path, HELIUM.format(levels=level.format(ratio=ratio)))

    assert density == pytest.approx(run_hartfock(tmp_path, HELIUM.format(levels=level.format(ratio=0.5))), abs=1e-3)


@pytest.mark.needs_programs
def test_hartfock_makes_a_pseudopotential_for_all_valence_levels(tmp_path, monkeypatch):
    """The expected values are from phsh0. The library did not continue after the first s level."""
    monkeypatch.chdir(tmp_path)
    pseudo = "c\n0.0 1.0 1.0 1.0\np\n4 0.0 10.0\n2.0 1.0\n2.0 1.0\nw\n"  # levels 3s and 3p, rcut and factor for each

    density = run_hartfock(tmp_path, ALUMINIUM.replace("w\n", pseudo))

    assert density[399::100] == pytest.approx([0.0, 0.00011, 0.00388, 0.52404, 0.02543, 0.0, 0.0], abs=1e-4)


@pytest.mark.needs_programs
@pytest.mark.parametrize("element, mean_radius", [("Sc", 1.01965), ("Gd", 0.70486)])
def test_elements_with_one_outer_d_electron(tmp_path, monkeypatch, element, mean_radius):
    """
    The original program stops for these elements, because the d electron repels itself. So it had no solution in all
    versions up to 1.0.0. The mean radii of all electrons are from our own independent Hartree-Fock program.
    """
    monkeypatch.chdir(tmp_path)

    filename = Atorb.calculate_Q_density(element=element)

    with open(filename) as handle:
        ends = handle.read().replace("D", "E").splitlines()[3]
    first, last = float(ends[:15]), float(ends[15:30])
    weights = [  # the points have equal steps in ln r
        (radius, radius * density)
        for index, density in enumerate(read_density(filename), 1)
        for radius in [first * (last / first) ** (index / 1000.0)]
    ]
    found = sum(radius * weight for radius, weight in weights) / sum(weight for _, weight in weights)
    assert found == pytest.approx(mean_radius, rel=5e-4)


def write_oxide_ion(filename):
    """Write the input for O with two more electrons. It is bound only in a crystal, not as a free ion."""
    with open(Atorb.gen_input("O", filename=filename)) as handle:
        text = handle.read()
    with open(filename, "w") as handle:
        handle.write(text.replace("1.33333333", "2.00000000").replace("2.66666667", "4.00000000"))
    return filename


@pytest.mark.needs_programs
def test_atomic_calculation_without_solution_is_an_error(tmp_path, monkeypatch):
    """The library wrote NaN or a wrong density."""
    monkeypatch.chdir(tmp_path)

    with pytest.raises(RuntimeError, match="no solution for one of the levels"):
        Atorb.calculate_Q_density(input=write_oxide_ion("atorb_O"), output_dir=str(tmp_path / "out"))

    assert list((tmp_path / "out").iterdir()) == []


@pytest.mark.needs_programs
def test_atomic_calculation_without_convergence_is_an_error(tmp_path):
    """There was no limit for the number of steps. The calculations for Hf and Rf did not end in some minutes."""
    levels = HELIUM_LEVELS.format(ratio=0.5).replace("0.0005", "-1.0")  # this tolerance is never reached
    (tmp_path / "atorb_He").write_text(HELIUM.format(levels=levels))
    code = "from phaseshifts.atorb import Atorb; Atorb.calculate_Q_density(input='atorb_He')"

    process = subprocess.run(
        [sys.executable, "-c", code], check=False, cwd=str(tmp_path), timeout=60, capture_output=True
    )

    message = process.stderr.decode("utf-8")
    assert process.returncode == 1
    assert "the atom does not settle on this mesh. It was stopped after 501 rounds." in message
    # what the user can do, with the names which this package has
    assert "for example 1010 and not 1000" in message and "ngrid=1010 for Atorb.calculate_Q_density" in message
    assert "--tmpdir" in message and "A larger tolerance than -1 can also help" in message
    assert os.listdir(str(tmp_path)) == ["atorb_He"]


@pytest.mark.needs_programs
def test_later_commands_are_not_rounds(tmp_path, monkeypatch):
    """The lines of the command f, which looks for a radius, were counted as rounds. He with 13 of them was an error."""
    monkeypatch.chdir(tmp_path)
    alone = run_hartfock(tmp_path, HELIUM.format(levels=HELIUM_LEVELS.format(ratio=0.5)))
    radius = "\nf\n1 {}\n1 1 0\n0.6"  # the potential of a core, the level, and the energy which it must get
    levels = HELIUM_LEVELS.format(ratio=0.5)

    assert run_hartfock(tmp_path, HELIUM.format(levels=levels + 13 * radius.format("1.0"))) == alone
    with pytest.raises(RuntimeError, match="The command 'f' of the atomic program finds no radius"):
        run_hartfock(tmp_path, HELIUM.format(levels=levels + radius.format("0.0")))


@pytest.mark.needs_programs
def test_failed_atomic_calculation_keeps_an_existing_density(tmp_path):
    """The existing file was removed before the calculation."""
    (tmp_path / "at_O.i").write_text("density of an earlier calculation")

    with pytest.raises(RuntimeError, match="no solution for one of the levels"):
        Atorb.calculate_Q_density(input=write_oxide_ion(str(tmp_path / "atorb_O.txt")), output_dir=str(tmp_path))

    assert (tmp_path / "at_O.i").read_text() == "density of an earlier calculation"
    assert sorted(path.name for path in tmp_path.iterdir()) == ["at_O.i", "atorb_O.txt"]


@pytest.mark.usefixtures("programs")
def test_atomic_calculation_replaces_an_existing_density(tmp_path):
    (tmp_path / "at_H.i").write_text("density of an earlier calculation")

    result = Atorb.calculate_Q_density(element="H", filename=str(tmp_path / "atorb_H.txt"), output_dir=str(tmp_path))

    assert result == str(tmp_path / "at_H.i")
    assert len((tmp_path / "at_H.i").read_text().splitlines()) > 1000
    assert sorted(path.name for path in tmp_path.iterdir()) == ["at_H.i", "atorb_H.txt"]


@pytest.mark.needs_programs
def test_error_after_the_density_was_written_is_an_error(tmp_path, monkeypatch):
    """The density of the first calculation was used, although the second one had no solution."""
    monkeypatch.chdir(tmp_path)
    first = ONE_ELECTRON.format(charge=1, relativity=0, ratio=0.5, level=1)
    second = "a\n0 1 0.5 0.0005 100\n30 0 0 -0.5 1 1.0\n"
    (tmp_path / "atorb_H").write_text(first.replace("q\n", second + "q\n"))
    (tmp_path / "at_out.i").write_text("old density")

    with pytest.raises(RuntimeError, match="no solution for one of the levels"):
        Atorb.calculate_Q_density(input="atorb_H")

    assert (tmp_path / "at_out.i").read_text() == "old density"
    assert sorted(os.listdir(str(tmp_path))) == ["at_out.i", "atorb_H"]
    assert_refused("no solution for one of the levels", libphsh.hartfock, "atorb_H")
    (tmp_path / "atorb_H").write_text(first)
    assert libphsh.hartfock("atorb_H") == 0


@pytest.mark.usefixtures("programs")
@pytest.mark.parametrize(
    "lines, name",
    [
        ("w\nat_H.i\nq\n", "at_H.i"),
        ("w # output\nat_H.i\nq\n", "at_H.i"),
        ("w ! output\nat_H.i ! name\nq\n", "at_H.i"),
        ("w\nat_H.i   # name\nq # end\n", "at_H.i"),
        ("  w\n\n  at_H.i  \n  q\n", "at_H.i"),
        ("W\nat_H.i\nq\n", "at_H.i"),
        ("w\n! name\n# name\nC name\n\nat_H.i\nq\n", "at_H.i"),
        ("w\nmy density.i ! name\nq\n", "my density.i"),
        ("w # output\n my density.i # name\nq\n", "my density.i"),
        ("w\nCu density.i\nq\n", "Cu density.i"),
        ("w\nC.i\nq\n", "C.i"),
        ("w\nat#1.i\nq\n", "at#1.i"),
        ("w\nw\nq\n", "w"),
    ],
)
@pytest.mark.parametrize("comment", ["", " # comment"])
def test_atomic_calculation_with_comments_and_blanks(tmp_path, monkeypatch, lines, name, comment):
    """
    The name in the input was read in one way by the validation and in another way for the calculation.

    'w # output' gave the error "no solution", and names with blanks or with C as the first letter were wrong.
    """
    monkeypatch.chdir(tmp_path)
    text = ONE_ELECTRON.format(charge=1, relativity=0, ratio=0.5, level=1)
    expected = run_hartfock(tmp_path, text)
    os.remove("at_out.i")
    text = text.replace("\n", comment + "\n")
    (tmp_path / "atorb").write_text(text[: text.index("w")] + lines)

    assert Atorb.calculate_Q_density(input="atorb") == name

    assert sorted(os.listdir(str(tmp_path))) == sorted(["atorb", name])
    assert read_density(name) == expected


@pytest.mark.needs_programs
@pytest.mark.parametrize("name", ["at_out.i", "w", "r", "g"])
@pytest.mark.parametrize("title", ["w\nw\nr\n", "text\nr\nw\n", "g\ng\nq\n"])
def test_atomic_calculation_with_text_like_a_command(tmp_path, monkeypatch, name, title):
    """The line after a text line 'w' was taken as the name of a density, which does not exist."""
    monkeypatch.chdir(tmp_path)
    text = ONE_ELECTRON.format(charge=1, relativity=0, ratio=0.5, level=1).replace("at_out.i", name)
    (tmp_path / "atorb").write_text(text.replace("q\n", "g\n20\n" + title + "q\n"))

    assert Atorb.calculate_Q_density(input="atorb") == name

    files = set(os.listdir(str(tmp_path))) - {"fort.20"}  # the text, Fortran makes the file only once in a process
    assert files == {"atorb", name}
    assert 0.1 < max(read_density(name)) < 1.0


@pytest.mark.needs_programs
def test_atomic_calculation_with_several_output_files(tmp_path, monkeypatch):
    """Only the first density was safe, the others changed existing files also after a failure."""
    monkeypatch.chdir(tmp_path)
    text = ONE_ELECTRON.format(charge=1, relativity=0, ratio=0.5, level=1)
    second = "a\n0 1 0.5 0.0005 100\n2 0 0 -0.5 1 1.0\nw\nat_2s.i # second\n"
    third = "a\n0 1 0.5 0.0005 100\n30 0 0 -0.5 1 1.0\nq\n"
    names = ["at_2s.i", "at_out.i"]
    for name in names:
        (tmp_path / name).write_text("old density")

    (tmp_path / "atorb").write_text(text.replace("q\n", second + third))
    with pytest.raises(RuntimeError, match="no solution for one of the levels"):
        Atorb.calculate_Q_density(input="atorb")
    assert [(tmp_path / name).read_text() for name in names] == ["old density", "old density"]

    (tmp_path / "atorb").write_text(text.replace("q\n", second + "q\n"))
    assert Atorb.calculate_Q_density(input="atorb") == "at_out.i"
    assert sorted(os.listdir(str(tmp_path))) == ["at_2s.i", "at_out.i", "atorb"]
    assert max(read_density("at_2s.i")) < 0.3 < max(read_density("at_out.i"))
