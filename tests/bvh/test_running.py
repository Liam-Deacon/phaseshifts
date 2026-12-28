"""The five functions from the side of the caller: names of files, errors, other processes and what stays behind."""

import os
import signal
import subprocess
import sys
import threading
import time
import warnings

import numpy as np
import pytest

import solvers
import test_reference
from phaseshifts import bvh
from phaseshifts.bvh import crystal as _crystal, programs, run
from phaseshifts.lib import libphsh
from phaseshifts.phsh import Wrapper

FCC = 3.4 * np.array([[0.0, 1.0, 1.0], [1.0, 0.0, 1.0], [1.0, 1.0, 0.0]])
CORE = [(10, 20.0), (4, 1.6)]
ATOM = ["i", "2 1000", "d", "0", "x", "0.0", "a", "0 1 0.5 0.0005 100", "1 0 0 -0.5 1 2.0", "w", "at_He", "q"]


def well(r):
    return -28 / r * np.exp(-r / 0.35)


def crystal():
    return solvers.Crystal(FCC, [[0, 0, 0]], [0], [CORE], [2.3])


@pytest.fixture
def work(installed, tmp_path, monkeypatch):
    """An empty working folder, and a folder for temporary files which must be empty at the end."""
    folder, temporary = tmp_path / "work", tmp_path / "temporary"
    folder.mkdir()
    temporary.mkdir()
    monkeypatch.chdir(folder)
    monkeypatch.setattr(run.tempfile, "tempdir", str(temporary))
    yield folder
    assert os.listdir(str(temporary)) == []


NAMES = ["with blanks and (signs) $HOME; & 'x'", "Zwölf Größen ü", "a" * 200, os.path.join("b" * 200, "c" * 200, "d")]


@pytest.mark.parametrize("name", NAMES)
def test_names_of_files(work, name):
    folder = work / os.path.dirname(name)
    folder.mkdir(parents=True, exist_ok=True)
    path = str(work / name)
    solvers.write_potential(path, 2, 14, 2.3, well)
    results = bvh.phsh_rel(path, path + ".p", path + ".d", path + ".i")
    assert os.path.getsize(path + ".p") > 1000 and os.path.getsize(path + ".d") > 1000
    assert results[0].phases.shape == (57, 8)
    atomic, cluster = crystal().write(folder)
    zero = bvh.cavpot("", 0, atomic, cluster, path + ".m", path + ".z", path + ".l")
    with open(path + ".z") as handle:
        assert float(handle.read()) == zero
    (work / "in").write_text("\n".join(ATOM).replace("at_He", path) + "\n", encoding="latin-1")
    assert bvh.hartfock(str(work / "in")) == 0
    with open(path) as handle:
        assert handle.read(4) == "RELA"


def test_old_calls_with_padded_names(work):
    """Older scripts call the module libphsh with positions, and pad the names with blanks."""
    atomic, cluster = crystal().write(work, form=2)
    (work / "atorb").write_text("\n".join(ATOM) + "\n")
    libphsh.hartfock("atorb".ljust(255))
    assert (work / "at_He").is_file()
    zero = libphsh.cavpot("".ljust(20), 0, "atomic.i".ljust(255), "cluster.i".ljust(255), "m".ljust(255), "z ", "i ")
    assert zero < 0
    libphsh.phsh_rel("m".ljust(255), "phasout".ljust(255), "dataph ", "inpdat ")
    libphsh.phsh_rel(b"m  ", b"p2", b"d2", b"i2")
    assert (work / "phasout").read_text() == (work / "p2").read_text()
    libphsh.phsh_rel("m", " ", " ", " ")  # blank names are the names of the program
    assert sorted(os.listdir(str(work))) == sorted(
        ["atomic.i", "cluster.i", "atorb", "at_He", "m", "z", "i", "phasout", "dataph", "inpdat", "p2", "d2", "i2"]
    )


def test_arrays_and_files_have_the_same_numbers(work):
    solvers.write_potential("rel", 2, 14, 2.3, well)
    solvers.write_potential("cav", 0, 14, 2.3, well)
    solvers.write_potential("wil", 1, 14, 2.3, well)
    before = sorted(os.listdir(str(work)))
    assert [r.phases.shape for r in bvh.phsh_rel("rel") + bvh.phsh_cav("cav") + bvh.phsh_wil("wil")] == [
        (57, 8), (45, 12), (30, 9)]  # fmt: skip
    assert sorted(os.listdir(str(work))) == before  # no file without a name for it
    result = bvh.phsh_cav("cav", "p", "d", "l")[0]
    assert test_reference.phases("p", 0, 1) == result.phases[::7].tolist() and result.corrections == ""


@pytest.mark.skipif(os.name == "nt", reason="Windows has other rights for folders")
def test_input_in_a_folder_which_cannot_be_written(work):
    folder = work / "read only"
    folder.mkdir()
    atomic, cluster = crystal().write(folder)
    os.chmod(str(folder), 0o500)
    try:
        bvh.cavpot("", 0, atomic, cluster, "m", "z", "i")
        with pytest.raises((IOError, OSError), match="cannot be written"):
            bvh.cavpot("", 0, atomic, cluster, str(folder / "m"), "z", "i")
    finally:
        os.chmod(str(folder), 0o700)


def test_parallel_calls(work):
    """Threads do not disturb each other, and each one has the same numbers as a single call."""
    radii = [2.1, 2.2, 2.3, 2.4]
    for radius in radii:
        solvers.write_potential("in%g" % radius, 2, 14, radius, well)
    single = [bvh.phsh_rel("in%g" % radius)[0].phases for radius in radii]
    found, folders = {}, set()

    def work_of_thread(number):
        for step in range(5):
            radius = radii[(number + step) % 4]
            found[number, step] = (radius, bvh.phsh_rel("in%g" % radius, "p%i" % number, "d%i" % number)[0].phases)
            folders.add(os.getcwd())

    threads = [threading.Thread(target=work_of_thread, args=(number,)) for number in range(4)]
    [thread.start() for thread in threads]
    [thread.join() for thread in threads]
    assert len(found) == 20 and folders == {os.path.realpath(str(work))}
    for radius, phases in found.values():
        assert (phases == single[radii.index(radius)]).all()


def test_an_input_is_never_replaced(work):
    solvers.write_potential("in", 2, 14, 2.3, well)
    os.link("in", "link")
    os.symlink("in", "symlink")
    text = (work / "in").read_text()
    for name in ("in", "./in", str(work / "in"), "in  ", "link", "symlink"):
        with pytest.raises(ValueError, match="also an input file"):
            bvh.phsh_rel("in", name, "d", "i")
    with pytest.raises(ValueError, match="are the same file"):
        bvh.phsh_rel("in", "p", "p", "i")
    assert (work / "in").read_text() == text and not (work / "p").exists()
    (work / "atorb").write_text("\n".join(ATOM).replace("at_He", "atorb") + "\n")
    with pytest.raises(ValueError, match="also an input file"):
        bvh.hartfock("atorb")


def test_old_results_stay_if_there_is_an_error(work):
    for name in ("p", "d", "i", "m", "at_U"):
        (work / name).write_text("old")
    (work / "empty").write_text("")
    solvers.write_potential("nan", 2, 14, 2.3, lambda r: float("nan"))
    for name in ("empty", "nan"):
        with pytest.raises(bvh.ProgramError):
            bvh.phsh_rel(name, "p", "d", "i")
    with pytest.raises((IOError, OSError)):
        bvh.phsh_rel("missing", "p", "d", "i")
    # an atom without a solution for one of its levels
    text = "\n".join(ATOM).replace("0 1 0.5", "0 2 0.5").replace("\nw", "\n2 1 0 -1.5 1 4.0\nw")
    text = text.replace("at_He", "at_U")
    (work / "atorb").write_text(text + "\n")
    with pytest.raises(bvh.ProgramError) as error:
        bvh.hartfock("atorb")
    assert error.value.status == 1
    assert [(work / name).read_text() for name in ("p", "d", "i", "m", "at_U")] == ["old"] * 5
    assert os.getcwd() == os.path.realpath(str(work))


@pytest.mark.parametrize("file", ["at_second", None])
def test_second_calculation_without_a_solution(work, file):
    """The program ends with the exit status 0 there, and the first density is already written."""
    (work / "at_He").write_text("old")
    second = ["a", "0 1 0.5 0.0005 100", "30 0 0 -0.5 1 2.0"] + (["w", file] if file else [])
    (work / "atorb").write_text("\n".join(ATOM[:-1] + second + ["q"]) + "\n")
    with pytest.raises(bvh.ProgramError, match="no solution for one of the levels") as error:
        bvh.hartfock("atorb")
    assert error.value.status == 1
    assert (work / "at_He").read_text() == "old" and sorted(os.listdir(".")) == ["at_He", "atorb"]


def test_no_zero_bytes(work):
    """The program phsh2rel writes a text into its log which it never sets."""
    for form, name in enumerate(("phsh_cav", "phsh_wil", "phsh_rel")):
        atomic, cluster = crystal().write(work, form=form)
        bvh.cavpot("", 0, atomic, cluster, "m", "z", "l")
        getattr(bvh, name)("m", "p", "d", "i")
        for result in "mzlpdi":
            content = (work / result).read_bytes()
            assert content and b"\0" not in content


STRANGE_NAMES = ["", "-1.0", "   0", "  2.0  3.0", "nanotube", "Zn_inf", "Ni**", "0.2000D+02", "       1.23456 9"]


@pytest.mark.parametrize("form, program", [(0, "phsh_cav"), (1, "phsh_wil"), (2, "phsh_rel")])
def test_names_of_atoms_do_not_change_the_numbers(work, form, program):
    """With a blank name the charges were missing (1.57 rad), and "nanotube" was "not a finite number"."""
    sites = [[0, 0, 0], [3.95, 3.95, 0], [3.95, 0, 3.95], [0, 3.95, 3.95]]
    sites += [[3.95, 0, 0], [0, 3.95, 0], [0, 0, 3.95], [3.95, 3.95, 3.95]]
    k = solvers.Crystal(np.eye(3) * 7.9, sites, [0] * 4 + [1] * 4, [CORE, [(2, 12.0), (6, 2.0)]], [2.2, 1.6])
    atomic, cluster = k.write(work, form=form, valences=[1.0, -1.0])
    text = (work / "cluster.i").read_text()

    def calculate():
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            zero = bvh.cavpot("", 0, atomic, cluster, "m", "z", "i")
        results = getattr(bvh, program)("m", "p", "d", "l")
        return [zero] + [number for result in results for number in result.phases.ravel()], results

    right = calculate()[0]
    for name in STRANGE_NAMES:
        for kind in (0, 1):
            (work / "cluster.i").write_text(text.replace("type %i\n" % kind, name.ljust(16) + "\n"))
            numbers, results = calculate()
            assert numbers == right, name
            assert form == 1 or results[kind].name == name.strip()


def test_message_of_a_fortran_error(work):
    with pytest.raises(bvh.ProgramError) as error:
        run._calculate(bvh.installed(), "phsh2rel.for", {"mufftin.d": "name\n  no numbers\n"})
    assert "Fortran runtime error: Bad value" in str(error.value) and "At line" in str(error.value)
    assert error.value.status == 1 and isinstance(error.value, ValueError) and isinstance(error.value, RuntimeError)


@pytest.mark.parametrize(
    "change, text",
    [
        (("     300.0000", "    3000.0000"), "1 to 250 energies"),
        (("      20.0000", "       0.0000"), "above 0"),
        (("      7  ", "     18  "), "0 to 17"),
    ],
)
def test_limits_of_the_relativistic_program(work, change, text):
    """The program stops at 250 energies without a message, but its header has the number which was asked for."""
    solvers.write_potential("in", 2, 14, 2.3, well)
    source = (work / "in").read_text()
    head, rest = source.split("\n", 2)[1:]
    changed = head.replace("%12.4f" % float(change[0]), "%12.4f" % float(change[1])) if "." in change[0] else (
        head.replace("    7", "   18"))  # fmt: skip
    assert changed != head
    (work / "in").write_text("\n".join(["test", changed, rest]))
    with pytest.raises(bvh.ProgramError, match=text):
        bvh.phsh_rel("in")


@pytest.mark.parametrize("radius, right", [(-1.0, 0), (0.0, 0), (9.0, 0), (2.6, 0), (2.45, 0), (2.1, 1)])
def test_radius_which_does_not_belong_to_the_potential(work, builds, monkeypatch, radius, right):
    """The answer was the same for each radius in the file. A potential which ends before the sphere has no answer."""
    solvers.write_potential("in", 2, 14, 2.4, well)  # the last point is at 2.40
    lines = (work / "in").read_text().split("\n")
    lines[2] = lines[2][:4] + "%10.6f" % radius + lines[2][14:]
    (work / "in").write_text("\n".join(lines))
    if right:
        found = bvh.phsh_rel("in", "p", "d", "i")[0]
        exact = solvers.spin_mean(well, 14, radius, found.energies[::8] / 13.6, 7, simple=True)
        assert solvers.difference(found.phases[::8], exact) < 0.001
    else:
        with pytest.raises(bvh.ProgramError, match="the radius .* does not fit"):
            bvh.phsh_rel("in", "p", "d", "i")
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.without("sphere-radius"))
    if radius != 2.45:  # without the correction the end of the table is used, so it must be near
        with pytest.raises(bvh.ProgramError, match="the radius .* does not fit"):
            bvh.phsh_rel("in", "p", "d", "i")


def test_each_radius_of_cavpot_fits(work):
    """The table for phsh_rel ends at the radius or up to 5 % above it. That of phsh1 can end 3.1 % below it."""
    k = solvers.Crystal(np.eye(3) * 12.0, [[0, 0, 0]], [0], [[(4, 2.0)]], [1.0])
    mesh = np.exp(-8.8 + 0.05 * np.arange(167, 205))  # the length of the table changes at these radii
    listed = [1.032, 1.134, 1.411, 1.599, 1.869, 2.053, 2.4, 2.636, 3.082, 3.385, 3.836, 4.213]  # in the documentation
    for radius in listed + list(mesh.round(4)[::3]) + list((mesh + 1.1e-4).round(4)[::3]) + [2.7134, 3.6702]:
        k.radii = [radius]
        bvh.cavpot("", 0, *k.write(work, form=2, nh=1), mufftin_file="m")
        assert bvh.phsh_rel("m", "p", "d", "i")
        points = int((work / "m").read_text().split("\n")[2][14:18])
        end = 60 * np.exp((points - 421) / 32.0)
        assert radius <= end < 1.052 * radius
        assert radius not in listed or min(abs(end - radius), abs(end / np.exp(1 / 32.0) - radius)) < 0.0006


@pytest.mark.parametrize("radii", [(2.1, 1.6), (1.4724, 1.6248), (2.6, 1.4)])
@pytest.mark.parametrize("valences", [None, [2, -2]])
def test_the_potential_at_the_radius_is_the_one_of_the_program(work, builds, monkeypatch, radii, valences):
    """
    phsh1 can end the table for phsh_rel below the radius, and the potential behind it was only continued as a
    polynomial. For phsh_cav it writes the next value above the radius too, so both must agree at the radius.
    """
    k = solvers.Crystal(4.0 * np.array([[0.0, 1, 1], [1, 0, 1], [1, 1, 0]]), [[0, 0, 0], [4, 4, 4]], [0, 1],
                        [CORE, CORE], list(radii))  # fmt: skip
    for form in (0, 2):
        bvh.cavpot("", 0, *k.write(work, form=form, valences=valences), str(work / ("m%i" % form)))
    mesh = np.exp(-8.8 + 0.05 * np.arange(250))
    lines, place = (work / "m2").read_text().split("\n"), 0
    for radius, block in zip(radii, bvh.run._read_cavendish((work / "m0").read_text(), "m0")):
        size = int(lines[place + 2][14:18])
        rows, place = lines[place + 3 : place + 3 + (size + 4) // 5], place + 3 + (size + 4) // 5
        table = np.array([float(row[k : k + 14]) for row in rows for k in range(0, len(row.rstrip()), 14)])
        end, points = np.array([np.log(radius)]), np.log(60 * np.exp((np.arange(size) - 420) / 32.0))
        count = len(block["values"])
        right = _crystal.interpolate(np.log(mesh[:count]), mesh[:count] * block["values"], end, 5)[0]
        assert len(table) == size and points[-1] >= end[0] - 1e-6
        assert abs(_crystal.interpolate(points, table, end, 6)[0] - right) < 4e-4  # the other file has four digits
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.without("sphere-radius"))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        bvh.cavpot("", 0, *k.write(work, form=2, valences=valences), str(work / "old"))
    assert int((work / "old").read_text().split("\n")[2][14:18]) == int(lines[2][14:18]) - (radii[0] != 2.6)


def check_details(details, potential, form, zeros, mesh=_crystal.MESH):
    """The details have these zeros in the headers of the atom types, and the same potential as the potential file."""
    headers, tables = [], []
    for line in open(details).read().split("\n"):
        if "POTENTIALS IN RYDBERGS" in line:
            headers.append(float(line.split()[-1]))
            tables.append([])
        elif tables and len(line.split()) == 5 and line.count("E") == 4:
            tables[-1].append([float(number) for number in line.split()[1:]])
    assert headers == pytest.approx(zeros, abs=6e-5)
    text = open(potential).read().split("\n")
    for table, (start, end) in zip(tables, run._tables(text, form, len(zeros))):
        table, r = np.array(table), mesh[: len(table)]
        keep = r > (0.001 if form == 2 else 0)  # near the nucleus the mesh of phsh_rel is too wide to interpolate
        if form == 2:
            right = np.array([float(row[i : i + 14]) for row in text[start:end] for i in range(0, len(row) - 13, 14)])
            right = _crystal.interpolate(np.log(_crystal.RELATIVISTIC_MESH[: len(right)]), right, np.log(r), 6)
        else:
            right = np.array([float(row[14:28]) for row in text[start:end]]) * (r if form == 0 else 1)
        assert (abs(table[:, 3] - table[:, :3].sum(axis=1)) < 1.6e-5 * abs(table).max(axis=1)).all()  # six digits
        assert (r * table[:, 3])[keep] == pytest.approx(right[keep], rel=2e-4, abs=4e-4)


@pytest.mark.parametrize("form", [0, 1, 2])
@pytest.mark.parametrize("bulk_zero", [None, -0.75])
@pytest.mark.parametrize("valences, nh", [(None, 10), (None, 0), ([1], 10), ([1], 0), ([-2, 2], 10)])
def test_the_details_have_the_potential_of_the_file(work, form, bulk_zero, valences, nh):
    """
    For one atom type the table of the details was wrong by a constant, 0.77 Ry here, and for a slab by the difference
    of the two zeros. With charges it was wrong near the nucleus. The potential file was right.
    """
    k = crystal()
    if valences and len(valences) == 2:
        k = solvers.Crystal(FCC, [[0, 0, 0], [3.4, 3.4, 3.4]], [0, 1], [CORE, [(2, 12.0), (6, 3.0)]], [1.8, 1.5])
    files = k.write(work, form=form, nh=nh, valences=valences)
    zero = bvh.cavpot(bulk_zero, int(bulk_zero is not None), *files, "potential", "zero", "details")
    check_details("details", "potential", form, [zero if bulk_zero is None else bulk_zero] * len(k.shells))


def test_a_constant_in_the_details_does_not_change_the_point_at_the_radius(work, monkeypatch):
    """The table for phsh_rel gets one point from the details, before the zero in them is replaced."""
    pairs = []

    def reach(text, log, count, original=run._reach_radius):
        moved = run._change_tables(log, lambda kind, point, h, x, charges: (h + 0.7, x - 0.2, charges))
        pairs.append((text, original(text, log, count), original(text, moved, count)))
        return pairs[-1][1]

    monkeypatch.setattr(run, "_reach_radius", reach)
    k = solvers.Crystal(FCC, [[0, 0, 0]], [0], [CORE], [2.1])  # the table ends at 2.05 Bohr
    bvh.cavpot("", 0, *k.write(work, form=2), "potential")
    before, one, other = [[line for line in text.split("\n") if line.count("E") > 3] for text in pairs[0]]
    numbers = [[float(row[i : i + 14]) for row in rows for i in range(0, len(row) - 13, 14)] for rows in (one, other)]
    assert before != one and numbers[0] == pytest.approx(numbers[1], abs=1e-5)


@pytest.mark.parametrize("radius, above", [(2.1, 2.117), (1.4724, 1.4918), (1.6248, 1.6487), (1.5988, 1.6487)])
def test_the_potential_between_the_end_of_a_table_and_the_radius(radius, above):
    """The polynomial goes through the next value of the program, so there is no extrapolation up to the radius."""
    mesh = _crystal.RELATIVISTIC_MESH

    def values(r):  # the potential of an atom and of its neighbours
        return -2 * 28 * np.exp(-r / 0.4) - 0.8 * r * np.exp((r - 2.5) / 0.35) + 1.2 * r

    old = values(mesh[mesh < radius])
    new, end = run._add_point(old, above, values(above)), np.log([radius])
    assert len(new) == len(old) + 1 and (new[:-1] == old).all()
    wrong, right = [
        abs(_crystal.interpolate(np.log(mesh[: len(table)]), table, end, 6)[0] - values(radius)) for table in (old, new)
    ]
    assert right < 1.2e-4 and (right < 0.6 * wrong or wrong < 1e-5), (right, wrong)


def test_limits_of_the_cell(work, builds, monkeypatch):
    sites = [[0, 0, 5.0 * k] for k in range(41)]
    cell = [[5.0, 0, 0], [0, 5.0, 0], [0, 0, 205.0]]
    large = solvers.Crystal(cell, sites, [0] * 41, [CORE], [2.3])
    atomic, cluster = large.write(work)
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.complete())
    with pytest.raises(bvh.ProgramError, match="space for 40 atoms of 10 types(.|\n)* fetch-bvh --with larger-cells$"):
        bvh.cavpot("", 0, atomic, cluster)
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.without("sign"))
    with pytest.raises(bvh.ProgramError, match="fetch-bvh --without sign --with larger-cells$"):
        bvh.cavpot("", 0, atomic, cluster)
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.extra("larger-cells"))
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # the option adds something, so it is not a missing correction
        assert bvh.cavpot("", 0, atomic, cluster).corrections == ""


def test_slab_needs_a_number(work):
    atomic, cluster = crystal().write(work)
    for value in ("", "x", "nan", None):
        with pytest.raises(bvh.ProgramError, match="muffin-tin zero of the bulk"):
            bvh.cavpot(value, 1, atomic, cluster)
    # the result is the mean of this crystal, and the potential is relative to the zero of the bulk
    right = bvh.cavpot("", 0, atomic, cluster, "bulk")
    for name, value in (("one", " -1.0D0 "), ("two", -1.0)):
        assert abs(bvh.cavpot(value, 1, atomic, cluster, name) - right) < 1e-9
    rows = [(work / name).read_text().split("\n")[160].split() for name in ("bulk", "one", "two")]
    assert abs(float(rows[1][1]) - 1.0 - float(rows[0][1]) - right) < 1e-3 and rows[1] == rows[2]


def test_the_result_says_which_corrections_are_missing(work, builds, monkeypatch):
    solvers.write_potential("in", 2, 14, 2.3, well)
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.without("sign"))
    with pytest.warns(UserWarning, match="built without sign"):
        assert bvh.phsh_rel("in", "p", "d", "i")[0].corrections == "without sign"
    assert "built without sign" in (work / "i").read_text()
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.original())
    with pytest.warns(UserWarning, match="built as uncorrected"):
        assert bvh.phsh_rel("in")[0].corrections == "uncorrected"


@pytest.mark.parametrize("form, program", [(0, "phsh_cav"), (1, "phsh_wil"), (2, "phsh_rel")])
def test_all_results_name_a_missing_correction(work, builds, monkeypatch, form, program):
    """Only the plain number of the muffin-tin zero has no place for it. The readers still accept all files."""
    (work / "atorb").write_text("\n".join(ATOM) + "\n")
    atomic, cluster = crystal().write(work, form=form)

    def calculate():
        status = bvh.hartfock("atorb")
        zero = bvh.cavpot("", 0, atomic, cluster, "m", "z", "i")
        results = getattr(bvh, program)("m", "p", "d", "l")
        assert status == 0 and float((work / "z").read_text()) == zero
        found = {result.corrections for result in results + [status, zero]}
        return found, dict((name, (work / name).read_text()) for name in ["at_He", "m", "i", "p", "d", "l"])

    assert calculate()[0] == {""}
    files = calculate()[1]
    assert not any("not corrected" in text or "CORRECTIONS" in text for text in files.values())
    for folder, mark in ((builds.without("mixing"), "without mixing"), (builds.original(), "uncorrected")):
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", folder)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            found, marked = calculate()
        assert found == {mark}
        short = "(not corrected: mixing)" if "mixing" in mark else "(not corrected)"
        for name, text in marked.items():
            assert short in "".join(text.split("\n")[:2]) or "built %s." % mark in text.split("\n")[0], name
            if mark == "without mixing":  # nothing else is different, and the title ends with the name of the atom
                lines = [line for line in text.replace(" (not corrected: mixing)", "").split("\n")]
                lines = [line for line in lines if "CORRECTIONS" not in line and line != "TitleText: PHASE SHIFTS"]
                assert [line.rstrip() for line in lines] == [line.rstrip() for line in files[name].split("\n")], name
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.complete())
        with open("p") as handle:
            titles = [line.split() for line in handle if line.strip()[:1].isalpha()]
        if form == 1:
            Wrapper._split_williams_phasout("p", ["one"])
            assert short in (work / "one").read_text().split("\n")[0]
        last = ["type", "mixing)" if "mixing" in mark else "corrected)", "0"][form]
        assert [title[-1] for title in titles] == [last]
        getattr(bvh, program)("m")  # a corrected program can still read the marked potential


@pytest.mark.parametrize("form, program", [(0, "phsh_cav"), (1, "phsh_wil"), (2, "phsh_rel")])
def test_old_densities_are_named(work, builds, monkeypatch, form, program):
    """A density of version 1.0.0 gave the old numbers without a message, also one with a mark."""
    (work / "atorb").write_text("\n".join(ATOM).replace("at_He", "at_He.i") + "\n")
    cluster = solvers.Crystal(FCC, [[0, 0, 0]], [0], [[(2, 3.4)]], [2.3]).write(work, form=form)[1]

    def calculate(title=None):
        lines = (work / "at_He.i").read_text().split("\n")
        lines[1] = title or lines[1]
        (work / "at_He.i").write_text("\n".join(lines))
        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            zero = bvh.cavpot("", 0, "at_He.i", cluster, "m", "z", "info")  # the screen has them too
            results = getattr(bvh, program)("m", "p", "d", "l")
        texts = [(work / name).read_text() for name in ("m", "p", "d", "l")]
        assert {result.corrections for result in results} == {zero.corrections}
        return zero.corrections, [str(warning.message) for warning in caught], texts, results[0].phases

    bvh.hartfock("atorb")
    title = "RELAT. ATOMIC CHARGE DENSITY"
    assert (work / "at_He.i").read_text().split("\n")[1] == title + " (phsh0 with open-shells)"
    mark, messages, texts, right = calculate()
    assert (mark, messages) == ("", []) and "open-shells" not in "".join(texts)

    unknown = "(open-shells not certain: at_He.i)"
    for old, marks in (
        (title, [unknown]),
        (title + " (phsh0 1.0.0)", [unknown]),
        ((title + " (phsh0) (not corrected: open-shells)")[:50], [unknown]),
        (title + " (not corrected: sign)", ["(not corrected: sign in at_He.i)", unknown]),
        (title + " (not corrected)", ["(not corrected in at_He.i)"]),
        ("a density from another program", [unknown]),
    ):
        mark, messages, texts, phases = calculate(old)
        assert mark and len(messages) == len(marks) and all("'at_He.i'" in message for message in messages)
        assert all(" ".join(marks) in text for text in texts[:3]), old
        assert texts[3].count(" CORRECTIONS: ") == len(marks)
        assert (work / "info").read_text().count(" WARNING: ") == len(marks)
        assert (phases == right).all()  # it is only a note
    # the potential keeps the mark, and the programs of this version write it
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.without("open-shells"))
    with pytest.warns(UserWarning, match="built without open-shells"):
        bvh.hartfock("atorb")
        assert calculate()[0] == "without open-shells"
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.complete())
    mark, messages, texts, _ = calculate()
    assert mark == "without open-shells in at_He.i" and "were built without open-shells" in messages[0]
    assert "(not corrected: open-shells in at_He.i)" in texts[1].split("\n")[0]


def test_the_file_which_was_read_is_named(work):
    """The message named a new file at_He.i beside an old one with another name, and the user deleted the new one."""
    (work / "atorb").write_text("\n".join(ATOM).replace("at_He", "at_He.i") + "\n")
    bvh.hartfock("atorb")
    (work / "my old (He).i").write_text((work / "at_He.i").read_text().replace(" (phsh0 with open-shells)", ""))
    cluster = solvers.Crystal(FCC, [[0, 0, 0]], [0], [[(2, 3.4)]], [2.3]).write(work)[1]
    with pytest.warns(UserWarning, match=r"The density of He in 'my old \(He\).i' does not say") as caught:
        bulk = bvh.cavpot("", 0, "my old (He).i", cluster)
    assert len(caught) == 1 and bulk.corrections == "open-shells not certain: my_old__He_.i"
    # a slab with this zero is not right either
    slab = bvh.cavpot(bulk, 1, "at_He.i", cluster, "m")
    assert (
        slab.corrections == bulk.corrections and "(open-shells not certain: my_old__He_.i)" in (work / "m").read_text()
    )
    assert bvh.cavpot(float(bulk), 1, "at_He.i", cluster).corrections == ""


def test_tables_from_books_are_not_from_phsh0():
    assert run.density_marks(None) == []


def test_warning_about_the_sign_of_a_valence(work):
    k = solvers.Crystal(7.9 * np.eye(3), [[0, 0, 0], [3.95] * 3], [0, 1], [CORE, CORE], [2.3, 2.3])
    with pytest.warns(UserWarning, match="change the sign of all valences"):
        bvh.cavpot("", 0, *k.write(work, valences=[1, -1]))


def test_other_formats_of_the_densities(work, builds, monkeypatch):
    """The formats CLEM (sums of exponentials) and HERM (orbitals on a mesh with growing steps)."""
    atomic, cluster = crystal().write(work)
    right = bvh.cavpot("", 0, atomic, cluster, "right")
    lines = ["CLEM", "test", "   0", "   2"]
    for electrons, k in CORE:
        lines += ["   1", "   1%11.5f" % (k / 2), "   0", "%11.5f" % 1, "%11.5f" % (electrons / 2.0), "  -1"]
    (work / "clem").write_text("\n".join(lines + ["   0"]) + "\n")
    assert abs(bvh.cavpot("", 0, "clem", cluster, "one") - right) < 1e-4
    lines, step = ["HERM", "test", "%9.4f" % 14, "   0", "  40", "   2"], 0.01 * 0.8853414 / 14 ** (1 / 3.0)
    ends = [step * 40 * (2**n - 1) for n in range(8)]  # of the blocks with 40 steps
    r = np.concatenate([np.linspace(a, b, 40, endpoint=False) for a, b in zip(ends, ends[1:])])[:250]
    for electrons, k in CORE:
        wave = np.sqrt(k**3 / 2) * r * np.exp(-k * r / 2)
        lines.append("%4i%4i%9.4f" % (0, 250, electrons / 2.0))
        lines += ["".join("%9.4f" % v for v in wave[n : n + 5]) for n in range(0, 250, 5)]
    (work / "herm").write_text("\n".join(lines) + "\n")
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert abs(bvh.cavpot("", 0, "herm", cluster, "two") - right) < 2e-3
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", builds.original())  # the program reads the same from these files
        assert abs(bvh.cavpot("", 0, "herm", cluster) - bvh.cavpot("", 0, atomic, cluster)) < 2e-3
        assert abs(bvh.cavpot("", 0, "clem", cluster) - bvh.cavpot("", 0, atomic, cluster)) < 1e-3


@pytest.mark.parametrize(
    "charge, right",
    [("14.00", True), (" 1400", True), ("     ", True), ("*****", True), ("   14", False), ("28.00", False)],
)
def test_charge_in_the_file_of_a_density(work, charge, right):
    """A number without a point has two decimals, as in the program. Another element must never be used."""
    atomic, cluster = crystal().write(work)
    zero = bvh.cavpot("", 0, atomic, cluster)
    text = (work / "atomic.i").read_text()
    assert text.count("14.00\n") == 1
    (work / "atomic.i").write_text(text.replace("14.00\n", charge + "\n"))
    if right:
        assert bvh.cavpot("", 0, atomic, cluster) == zero
    else:
        with pytest.raises(bvh.ProgramError, match="nuclear charge"):
            bvh.cavpot("", 0, atomic, cluster)


@pytest.mark.parametrize("form", [0, 1, 2])
def test_given_potentials(work, form):
    """With the format POTE the potential is used as it is, and all three programs get it."""
    _, cluster = crystal().write(work, form=form)
    r = np.exp(-8.8 + 0.05 * np.arange(200))

    def table(values):
        return ["".join("%14.5E" % v for v in values[n : n + 5]) for n in range(0, len(values), 5)]

    (work / "pote").write_text("\n".join(["POTE", " 200"] + table(r) + [" 200"] + table(well(r))) + "\n")
    bvh.cavpot("", 0, "pote", cluster, "m")
    found = [bvh.phsh_cav, bvh.phsh_wil, bvh.phsh_rel][form]("m")[0]
    if form == 2:
        right = solvers.spin_mean(well, 14, 2.3, found.energies[::8] / 13.6, 3, 3000, simple=True)
        assert solvers.difference(found.phases[::8, :4], right) < 0.004
    else:
        chosen = found.energies > 40
        right = [solvers.schroedinger(well, 14, 2.3, found.energies[chosen] / 13.605, l, 3000) for l in range(4)]
        assert solvers.difference(found.phases[chosen, :4], np.array(right).T) < 0.004


def test_details_of_given_potentials_with_charges(work):
    """They have a mesh of their own."""
    _, cluster = crystal().write(work, valences=[1])
    r = 0.9 * np.exp(-8.8 + 0.05 * np.arange(200))
    lines = ["".join("%14.5E" % v for v in table[n : n + 5]) for table in (r, well(r)) for n in range(0, 200, 5)]
    (work / "pote").write_text("\n".join(["POTE", " 200"] + lines[:40] + [" 200"] + lines[40:]) + "\n")
    bvh.cavpot("", 0, "pote", cluster, "potential", None, "details")
    check_details("details", "potential", 0, [0], r)


@pytest.mark.parametrize("form, name", [(0, "phsh_cav"), (1, "phsh_wil"), (2, "phsh_rel")])
def test_old_functions_for_phase_shifts_return_nothing(work, form, name):
    """This was so before, for example a script can say "if libphsh.phsh_rel(...): error". The files are the same."""
    solvers.write_potential("in", form, 14, 2.3, well)
    assert getattr(libphsh, name)("in", "one") is None
    assert len(getattr(bvh, name)("in", "two")) == 1
    assert (work / "one").read_text() == (work / "two").read_text() != ""
    with pytest.raises(FileNotFoundError):
        getattr(libphsh, name)("missing")


@pytest.mark.parametrize("form", [0, 1, 2])
def test_second_calculation_in_a_file(work, form):
    """phsh_cav and phsh_wil calculated only the first one, without a message."""
    program = [bvh.phsh_cav, bvh.phsh_wil, bvh.phsh_rel][form]
    solvers.write_potential("in", form, 14, 2.3, well)
    text = (work / "in").read_text()
    assert len(program("in")) == 1
    (work / "in").write_text(text + "\n   \n")  # blank lines are allowed
    assert len(program("in", "p")) == 1
    before = (work / "p").read_text()
    if form == 2:  # this file has no number of atom types, so it is one more type
        return
    for more in (text, "more"):
        (work / "in").write_text(text + more)
        with pytest.raises(bvh.ProgramError, match="line [0-9]+ of .*behind the last atom type.*own file"):
            program("in", "p")
        assert (work / "p").read_text() == before


def test_more_than_eight_types_for_williams(work):
    """The program has space for eight types, so more of them need more than one run."""
    solvers.write_potential("one", 1, 14, 2.3, well)
    solvers.write_potential("two", 1, 14, 2.4, lambda r: 1.1 * well(r))
    one, two = [(work / name).read_text().split("\n", 1)[1] for name in ("one", "two")]
    (work / "in").write_text(" &NL2 NRR=11 &END\n" + (one + two) * 5 + one)
    found = bvh.phsh_wil("in", "p", "d", "i")
    assert len(found) == 11
    single = [bvh.phsh_wil("one")[0].phases, bvh.phsh_wil("two")[0].phases]
    assert all((result.phases == single[k % 2]).all() for k, result in enumerate(found))


def test_a_build_which_is_replaced_during_a_call(work, builds):
    """The call uses the new build, but never one with other corrections."""
    solvers.write_potential("in", 2, 14, 2.3, well)
    record = dict(bvh.installed())
    right = bvh.phsh_rel("in")[0].phases
    gone = dict(record, folder=record["folder"] + "-gone")
    assert (bvh.phsh_rel("in", _record=gone)[0].phases == right).all()
    with pytest.raises(bvh.ProgramsNotInstalled, match="does not start"):
        bvh.phsh_rel("in", _record=dict(gone, corrections=["sign"]))


def test_a_program_which_is_killed_because_its_file_is_deleted(work, builds, monkeypatch):
    """macOS does this if the file is deleted while the program starts. A program which crashes is still an error."""
    solvers.write_potential("in", 2, 14, 2.3, well)
    record = dict(bvh.installed())
    right = bvh.phsh_rel("in")[0].phases
    run_process, calls = programs.run_process, []

    def killed(command, *args):
        calls.append(command[0])
        if len(calls) == 1:
            raise programs.ProcessFailed(-9, [])
        return run_process(command, *args)

    monkeypatch.setattr(programs, "run_process", killed)
    gone = dict(record, folder=record["folder"] + "-gone")
    assert (bvh.phsh_rel("in", _record=gone)[0].phases == right).all()
    assert len(calls) == 2 and record["folder"] in calls[1]
    calls.clear()
    with pytest.raises(bvh.ProgramError, match="crashed with the signal 9"):
        bvh.phsh_rel("in")
    assert len(calls) == 1


SCRIPT = """
import signal, sys
signal.signal(signal.SIGINT, signal.default_int_handler)  # it is ignored if pytest runs in the background of a shell
sys.path.insert(0, {source!r})
from phaseshifts import bvh
print("start", flush=True)
while True:
    bvh.hartfock("atorb")
"""


@pytest.mark.skipif(os.name == "nt", reason="uses signals")
def test_ctrl_c_leaves_nothing(work, tmp_path, stop_later):
    lines = ["i", "74 4000", "d", "1", "x", "0.0", "a", "0 1 0.01 1e-14 100", "1 0 0 -0.5 1 2.0", "w", "at_W", "q"]
    (work / "atorb").write_text("\n".join(lines) + "\n")
    source = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(bvh.__file__))))
    environment = dict(os.environ, TMPDIR=str(tmp_path / "temporary"))
    process = subprocess.Popen(
        [sys.executable, "-I", "-c", SCRIPT.format(source=source)],
        env=environment, stdout=subprocess.PIPE, stderr=subprocess.PIPE, start_new_session=True,
    )  # fmt: skip
    stop_later(process)
    process.stdout.readline()
    for _ in range(100):
        if os.listdir(str(tmp_path / "temporary")):
            break
        time.sleep(0.05)
    time.sleep(0.3)
    process.send_signal(signal.SIGINT)
    error = process.communicate(timeout=20)[1].decode()
    assert "KeyboardInterrupt" in error
    with pytest.raises(OSError):  # no process of this session is left
        os.killpg(process.pid, 0)


def test_time_limit(work, monkeypatch):
    """A program which does not end is stopped."""
    monkeypatch.setattr(run, "TIME_LIMIT", 0.5)
    lines = ["i", "74 4000", "d", "1", "x", "0.0", "a", "0 1 0.01 1e-14 100", "1 0 0 -0.5 1 2.0", "w", "at_W", "q"]
    (work / "atorb").write_text("\n".join(lines) + "\n")
    start = time.time()
    with pytest.raises(bvh.ProgramError, match="stopped after 0.5 seconds"):
        bvh.hartfock("atorb")
    assert time.time() - start < 5


def test_without_the_programs(tmp_path, monkeypatch):
    """The package can be imported, and the first call says what to type. Nothing is fetched or written."""
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", str(tmp_path / "nothing"))
    assert bvh.installed() is None
    for function, arguments in (
        (libphsh.hartfock, 1), (libphsh.cavpot, 7), (libphsh.phsh_cav, 4), (libphsh.phsh_wil, 4), (libphsh.phsh_rel, 4)
    ):  # fmt: skip
        with pytest.raises(bvh.ProgramsNotInstalled, match="phaseshifts fetch-bvh"):
            function(*["x"] * arguments)
    assert os.listdir(str(tmp_path)) == []
    assert programs.programs_folder() == str(tmp_path / "nothing")
