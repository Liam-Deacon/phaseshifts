"""
No calculation replaces one of its input files or another file of the user. After an error all files are as before.

All names are checked before the first file is written.
"""

import os
import re
import shutil
import sys
import threading
import time
from functools import partial

import numpy as np
import pytest

from phaseshifts import atorb as atorb_module, bvh, model as model_module, phsh, utils
from phaseshifts.atorb import Atorb, EEASiSSSAtorb
from phaseshifts.leed import CLEEDInputValidator
from phaseshifts.lib import libphsh
from phaseshifts.model import Atom, MTZ_model, Unitcell
from phaseshifts.wrappers import BVHWrapper

NICU = os.path.join(os.path.dirname(os.path.abspath(phsh.__file__)), "examples", "CLEED", "nicu")
no_permissions = pytest.mark.skipif(os.name == "nt" or os.geteuid() == 0, reason="uses the permissions of a file")


@pytest.fixture
def work(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    return tmp_path


def contents():
    return {name: open(name).read() for name in os.listdir(".") if os.path.isfile(name)}


@pytest.mark.needs_programs
@pytest.mark.parametrize("name", ["fort.10", "link"])
def test_a_file_with_a_name_from_the_program(work, name):
    """The command v writes fort.10. If this was the input file, it was lost."""
    with open("fort.10", "w") as handle:
        handle.write("i\n1 100\nv\nq\n")
    if name == "link":
        os.link("fort.10", "link") if os.name == "nt" else os.symlink("fort.10", "link")
    before = contents()
    with pytest.raises(ValueError, match="'fort.10' is also an input file"):
        bvh.hartfock(name)
    with open("fort.10", "w") as handle:  # Atorb gives the program a copy of the file
        handle.write("i\n1 100\nd\n1\nx\n0.0\na\n0 1 0.5 0.0005 100\n1 0 0 -0.5 1 1.0\nw\nat_H\nv\nq\n")
    before = contents()
    with pytest.raises(ValueError, match="'fort.10' is also an input file"):
        Atorb.calculate_Q_density(input=name)
    assert contents() == before
    os.rename("fort.10", "atom")
    assert bvh.hartfock("atom") == 0 and os.path.getsize("fort.10")


@pytest.mark.needs_programs
def test_densities_are_not_written_if_another_file_cannot_be(work):
    """The first file was there, and then came the error for the second one."""
    os.mkdir("fort.10")
    levels = "0 1 0.5 0.0005 100\n1 0 0 -0.5 1 1.0\n"
    with open("atom", "w") as handle:
        handle.write("i\n1 100\nd\n1\nx\n0.0\na\n" + levels + "w\nat_H\nv\nq\n")
    with pytest.raises(OSError, match="fort.10"):
        bvh.hartfock("atom")
    assert sorted(os.listdir(".")) == ["atom", "fort.10"]


@pytest.mark.parametrize("output", ["atom", os.path.join("missing", "at_H")])
def test_density_with_the_name_of_the_input(work, programs, output):
    name = Atorb.gen_input("H", output=output, filename="atom")
    before = contents()
    with pytest.raises((ValueError, OSError), match="also an input file|does not exist"):
        Atorb.calculate_Q_density(input=name)
    assert contents() == before and [x for x in os.listdir(".") if x != "atom"] == []


def model():
    atom = Atom("Ni", coordinates=[0.0, 0.0, 0.0], radius=1.2)
    return MTZ_model(Unitcell(3.0, 3.0, [[3.0, 0, 0], [0, 3.0, 0], [0, 0, 3.0]]), atoms=[atom])


@pytest.mark.parametrize("output, second", [("one", "two"), ("two", "two"), ("new", "missing")])
def test_densities_of_a_model(work, output, second):
    """The output file was empty before the densities were read."""
    for name in ("one", "two"):
        with open(name, "w") as handle:
            handle.write("density " + name + "\n")
    before = contents()
    with pytest.raises((ValueError, OSError)):
        model().gen_atomic(input_files=["one", second], output_file=output)
    assert contents() == before
    name = model().gen_atomic(input_files=["one", "two"], output_file="new")
    assert open(name).read() == "density one\ndensity two\n"


@pytest.mark.parametrize(
    "cluster, output",
    [("cluster.i", "cluster.i"), ("cluster.i", "atomic.i"), ("out.bak", "out"), ("OUT.BAK", "out")],
)
def test_potential_with_the_name_of_an_input(work, programs, cluster, output):
    """The input file was moved to a file with the ending .bak, or an old result was moved to the input file."""
    if cluster.isupper() and not os.path.exists(str(work).upper()):
        pytest.skip("this file system has different files for small and large letters")
    Atorb.calculate_Q_density(element="Ni", output_dir=".")
    os.rename("at_Ni.i", "atomic.i")
    mtz_model = model()
    mtz_model.gen_input(filename=cluster)
    if not os.path.exists(output):
        (work / output).write_text("an old result")
    before = contents()
    with pytest.raises(ValueError, match="is also an input file"):
        mtz_model.calculate_MTZ(cluster_file=cluster, atomic_file="atomic.i", output_file=output)
    assert contents() == before


@pytest.mark.parametrize("name, output", [("out_atomic.i", "out"), ("at_Ni.i", os.path.join("Atorb", "at_Ni.i"))])
def test_the_names_of_the_densities_are_checked_too(work, programs, name, output):
    """Without atomic_file the densities are calculated, and they replaced the crystal."""
    model().gen_input(filename=name)
    if name == "at_Ni.i":
        Atorb.calculate_Q_density(element="Ni", output_dir="Atorb")
    files = [name] + [os.path.join("Atorb", x) for x in ("at_Ni.i", "atorb_Ni.i") if os.path.exists("Atorb")]
    before = {name: open(name).read() for name in files if os.path.exists(name)}
    with pytest.raises(ValueError, match="is also an input file. No file was written"):
        model().calculate_MTZ(cluster_file=name, output_file=output)
    assert {name: open(name).read() for name in files if os.path.exists(name)} == before
    assert name == "at_Ni.i" or os.listdir(".") == [name]


@pytest.mark.parametrize("name", ["out.bak", "out", "out_info.txt"])
def test_old_results_stay_if_one_file_cannot_be_written(work, programs, monkeypatch, name):
    """The copy of the old result was the last file. If the disk was full then, the old result was lost."""
    atomic_file = Atorb.calculate_Q_density(element="Ni", output_dir=".")
    model().gen_input(filename="cluster.i")
    for result in ("out", "out.bak", "out_mufftin.d", "out_info.txt"):
        (work / result).write_text("the old file " + result)
    before, replace = contents(), os.replace

    def full(source, target):
        if os.path.basename(target) == name and ".new" in source:
            raise OSError(28, "No space left on device", target)
        replace(source, target)

    with monkeypatch.context() as patch:
        patch.setattr(os, "replace", full)
        with pytest.raises(OSError, match="No space"):
            model().calculate_MTZ(cluster_file="cluster.i", atomic_file=atomic_file, output_file="out")
    assert contents() == before


def test_old_potential_stays_until_the_new_one_is_there(work, programs, monkeypatch):
    """It was moved away before the calculation, and after an error there was no result."""
    atomic_file = Atorb.calculate_Q_density(element="Ni", output_dir=".")
    model().gen_input(filename="cluster.i")
    (work / "out").write_text("an old result")
    (work / "out.bak").write_text("an older result")
    before = contents()
    with monkeypatch.context() as patch:
        patch.setattr(model_module.libphsh, "cavpot", lambda *args: 1 / 0)
        with pytest.raises(ZeroDivisionError):
            model().calculate_MTZ(cluster_file="cluster.i", atomic_file=atomic_file, output_file="out")
        assert contents() == before
    model().calculate_MTZ(cluster_file="cluster.i", atomic_file=atomic_file, output_file="out")
    assert (work / "out.bak").read_text() == "an old result" and float(open("out").readline()) < 0


@no_permissions
def test_old_potential_stays_in_a_folder_without_permission(work, programs):
    """Each file is written at once there. The copy of the old result came last, so it was the new result."""
    atomic_file = os.path.abspath(Atorb.calculate_Q_density(element="Ni", output_dir="."))
    model().gen_input(filename="cluster.i")
    (work / "results").mkdir()
    for name in ("out", "out.bak", "out_info.txt", "out_mufftin.d"):
        (work / "results" / name).write_text("an old result")
    (work / "results").chmod(0o555)
    try:
        output = os.path.join("results", "out")
        model().calculate_MTZ(cluster_file="cluster.i", atomic_file=atomic_file, output_file=output)
        assert open(output + ".bak").read() == "an old result" and float(open(output).readline()) < 0
    finally:
        (work / "results").chmod(0o755)


def test_potential_without_a_density(work, programs):
    """There was an UnboundLocalError, and a file atomic.i in the current folder was replaced."""
    (work / "atomic.i").write_text("mine")
    (work / "sub").mkdir()
    model().gen_input(filename=os.path.join("sub", "cluster.i"))
    output = os.path.join("sub", "bulk.bmtz")
    mtz_model = model()
    assert mtz_model.calculate_MTZ(cluster_file=os.path.join("sub", "cluster.i"), output_file=output)
    assert (work / "atomic.i").read_text() == "mine" and mtz_model.mtz == float(open(output).readline()) < 0


# ---------------------------------------------------------------------------------------------------------------------
# the lock of the folder with the intermediate files


def run(monkeypatch, *arguments):
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    monkeypatch.delenv("PHASESHIFTS_LEED", raising=False)
    monkeypatch.setattr(sys, "argv", ["phsh", "--backend", "bvh", "-r", "20", "60", "20", "-g"] + list(arguments))
    return phsh.main()


@pytest.fixture
def nicu(work):
    for name in ("Ni111_Cu.bul", "Ni111_Cu.inp"):
        shutil.copy(os.path.join(NICU, name), name)
    return work


INPUT = ("-b", "Ni111_Cu.bul", "-s", "Ni111_Cu.inp")


def test_input_file_with_the_old_name_of_the_lock(nicu, programs, monkeypatch):
    """The run deleted it at the end, with the exit status 0."""
    assert not run(monkeypatch, *INPUT + ("-t", "."))
    os.rename("Ni111_Cu_slab.i", "phsh.lock")
    before = open("phsh.lock").read()
    assert not run(monkeypatch, "-b", "Ni111_Cu_bulk.i", "-s", "phsh.lock", "-t", ".")
    assert open("phsh.lock").read() == before
    assert not [name for name in os.listdir(".") if name.startswith(".phsh")]


@pytest.mark.parametrize(
    "kind", ["file", "folder", "link", pytest.param("read-only", marks=no_permissions), "missing link"]
)
def test_another_file_with_the_name_of_the_lock(nicu, programs, monkeypatch, capsys, kind):
    """Such a file was deleted, and with a read-only one several runs had the same folder at once."""
    name = os.path.join("files", utils.LOCK_NAME)
    (nicu / "files").mkdir()
    if kind == "folder":
        os.mkdir(name)
    elif "link" in kind:
        if os.name == "nt":
            pytest.skip("links need a permission there")
        (nicu / "mine").write_text("") if kind == "link" else None
        os.symlink(str(nicu / "mine"), name)
    else:
        (nicu / name).write_text("mine" if kind == "file" else "")
        os.chmod(name, 0o600 if kind == "file" else 0o400)
    before = contents()
    assert run(monkeypatch, *INPUT + ("-t", "files")) == 2
    assert utils.LOCK_NAME in capsys.readouterr().err
    assert os.listdir("files") == [utils.LOCK_NAME] and contents() == before
    assert kind != "file" or open(name).read() == "mine"


@pytest.mark.parametrize("text", ["", "mine"])
@pytest.mark.parametrize("new", [True, False])
def test_a_file_which_replaced_the_lock_stays(work, text, new):
    """The run deleted each file with this name at its end."""
    folder = utils.WorkFolder("files")
    name = os.path.join(folder, utils.LOCK_NAME)
    if new and os.name == "nt":
        pytest.skip("nobody can replace an open file there")
    if new:
        (work / "other").write_text(text)
        os.replace("other", name)
    elif text and os.name != "nt":
        (work / "files" / utils.LOCK_NAME).write_text(text)
    folder.close()
    assert os.path.exists(name) == (new or (bool(text) and os.name != "nt"))
    assert not os.path.exists(name) or open(name).read() == text


# ---------------------------------------------------------------------------------------------------------------------
# the densities


def test_input_of_an_atom_which_was_edited_stays(nicu, programs, monkeypatch, capsys):
    """The run replaced it, and the user did not see this."""
    assert not run(monkeypatch, *INPUT)
    assert "atorb_Ni.txt" not in capsys.readouterr().err  # it is new, and it is there for the user
    right = open("Ni_metal.phs").read().split("\n", 1)[1]
    before = open("atorb_Ni.txt").read()
    for text, other in (("C only my remark\n" + before, False), (before.replace("0.d0", "1.d0"), True)):
        (nicu / "atorb_Ni.txt").write_text(text)
        assert not run(monkeypatch, *INPUT)
        assert ("stays as it is" in capsys.readouterr().err) == other
        assert open("atorb_Ni.txt").read() == text
    before = text
    for options in (INPUT, INPUT + ("-t", "files"), INPUT + ("--atorbs-only",)):
        assert not run(monkeypatch, *options)
        assert open("atorb_Ni.txt").read() == before
        text = capsys.readouterr().err
        assert text.count("atorb_Ni.txt") == 1 and "stays as it is" in text and "atorb_Cu" not in text
        assert open("Ni_metal.phs").read().split("\n", 1)[1] == right
    assert open(os.path.join("files", "atorb_Ni.txt")).read().replace("0.d0", "1.d0") == before


def test_input_of_an_atom_which_was_edited_stays_without_the_programs(nicu, monkeypatch, capsys):
    monkeypatch.setattr(bvh, "installed", lambda: None)
    (nicu / "atorb_Ni.txt").write_text("mine")
    (nicu / "atorb_Cu.txt").mkdir()
    assert run(monkeypatch, *INPUT + ("-t", "files", "--atorbs-only")) == 2
    text = capsys.readouterr().err
    names = [os.path.join("files", "atorb_%s.txt" % name) for name in ("Cu", "Ni")]
    assert "are ready: %s, %s." % tuple(names) in text and text.count("stays as it is") == 2
    assert (nicu / "atorb_Ni.txt").read_text() == "mine"


def test_slab_with_the_name_of_the_input_of_an_atom(nicu, programs, monkeypatch, capsys):
    """This was an error, because the file would have been replaced."""
    assert not run(monkeypatch, *INPUT + ("-t", "files"))
    os.remove("atorb_Ni.txt")
    os.rename(os.path.join("files", "Ni111_Cu_slab.i"), "atorb_Ni.txt")
    before = open("atorb_Ni.txt").read()
    assert not run(monkeypatch, "-b", INPUT[1], "-s", "atorb_N*.txt")
    assert open("atorb_Ni.txt").read() == before


def test_densities_in_several_threads(work, programs, monkeypatch):
    """The current folder belongs to all threads, so each density could be in the folder of another one."""
    monkeypatch.setattr(os, "chdir", lambda name: pytest.fail("the current folder changed"))
    calculate = bvh.hartfock

    def slow(*args, **kwargs):
        time.sleep(0.2)
        return calculate(*args, **kwargs)

    monkeypatch.setattr(bvh, "hartfock", slow)
    elements = {"H": 1, "He": 2, "Li": 3}
    results = {}

    def density(name):
        results[name] = Atorb.calculate_Q_density(element=name, output_dir=os.path.join("out", name))

    threads = [threading.Thread(target=density, args=[name]) for name in elements]
    [thread.start() for thread in threads]
    [thread.join() for thread in threads]
    assert results == {name: os.path.join("out", name, "at_%s.i" % name) for name in elements}
    for name in elements:
        assert os.listdir(os.path.join("out", name)) == ["at_%s.i" % name]
        assert name in open(results[name]).read() or float(open(results[name]).read().split("\n")[3][35:40])


@pytest.mark.parametrize("options", [{}, {"filename": "atorb_H.txt"}])
def test_two_threads_with_other_input_for_one_atom(work, programs, monkeypatch, options):
    """Both read the file atorb_H.txt in the current folder, so one of them could have the result of the other one."""
    points, results = threading.Barrier(2, timeout=60), {}
    validate = atorb_module.validate_atorb_file

    def wait(path):  # both files are written now
        points.wait()
        found = validate(path)
        points.wait()
        return found

    monkeypatch.setattr(atorb_module, "validate_atorb_file", wait)
    calculate = bvh.hartfock

    def density(ngrid):
        assert os.path.getsize(
            Atorb.calculate_Q_density(element="H", ngrid=ngrid, output_dir="out%i" % ngrid, **options)
        )

    def read(path, *args, **kwargs):
        with open(path) as handle:
            results[int(threading.current_thread().name)] = int(re.search(r"(?m)^1 (\d+)", handle.read()).group(1))
        return calculate(path, *args, **kwargs)

    monkeypatch.setattr(bvh, "hartfock", read)
    threads = [threading.Thread(target=density, args=[ngrid], name=str(ngrid)) for ngrid in (400, 1000)]
    [thread.start() for thread in threads]
    [thread.join() for thread in threads]
    assert results == {400: 400, 1000: 1000}


def test_a_function_of_the_caller_writes_into_the_output_folder(work, programs):
    """The result was in the current folder, where it replaced another file, and not where the return value says."""
    (work / "at_H.i").write_text("mine")
    read = []

    def calculate(path):
        read.append(open(path).read())
        with open("at_H.i", "w") as handle:  # this is how the program hartfock did it
            handle.write("new")

    for function in (libphsh.hartfock, calculate):
        for options in ({"element": "H", "ngrid": 300}, {"input": "atorb_H.txt"}):
            name = Atorb.calculate_Q_density(output_dir="dens", subroutine=function, **options)
            assert name == os.path.join("dens", "at_H.i") and os.path.getsize(name)
            os.remove(name)
            assert (work / "at_H.i").read_text() == "mine" and os.getcwd() == os.path.realpath(str(work))
    assert "1 300" in read[0] and "1 300" in read[1]


def test_functions_of_callers_in_two_threads(work):
    """The second one changed the current folder of the first one, which then wrote its density there."""
    (work / "at_H.i").write_text("mine")

    def calculate(path):
        points = re.search(r"(?m)^1 (\d+)", open(path).read()).group(1)
        time.sleep(0.2 if points == "400" else 0.4)
        with open("at_H.i", "w") as handle:
            handle.write(points)

    def density(points):
        Atorb.calculate_Q_density(element="H", ngrid=points, output_dir="out%i" % points, subroutine=calculate)

    threads = [threading.Thread(target=density, args=[points]) for points in (400, 1000)]
    [thread.start() for thread in threads]
    [thread.join() for thread in threads]
    assert [(work / name / "at_H.i").read_text() for name in ("out400", "out1000")] == ["400", "1000"]
    assert (work / "at_H.i").read_text() == "mine" and os.getcwd() == os.path.realpath(str(work))


@pytest.mark.needs_programs
def test_all_densities_of_an_input_are_in_the_folder(work):
    (work / "atom").write_text("i\n1 100\nd\n1\nx\n0.0\na\n0 1 0.5 0.0005 100\n1 0 0 -0.5 1 1.0\nw\nat_H\nv\nq\n")
    assert Atorb.calculate_Q_density(input="atom", output_dir="out") == os.path.join("out", "at_H")
    assert sorted(os.listdir("out")) == ["at_H", "fort.10", "fort.11", "fort.12"] and sorted(os.listdir(".")) == [
        "atom",
        "out",
    ]


# ---------------------------------------------------------------------------------------------------------------------
# results of an earlier run


@pytest.mark.parametrize("link", ["symlink", "link"])
def test_two_results_with_one_file(nicu, programs, monkeypatch, link):
    """Both results went into one file, so the phase shifts of one atom were those of the other one."""
    if link == "symlink" and os.name == "nt":
        pytest.skip("links need special rights there")
    (nicu / "Cu_top.phs").write_text("old")
    getattr(os, link)("Cu_top.phs", "Ni_metal.phs")
    before = contents()
    monkeypatch.setattr(Atorb, "calculate_Q_density", lambda **kwargs: pytest.fail("the calculation started"))
    with pytest.raises(ValueError, match="Two output files, .*Cu_top.phs' and '.*Ni_metal.phs', are the same file"):
        run(monkeypatch, *INPUT)
    assert contents() == before
    with pytest.raises(ValueError, match="Two output files, 'Cu_top.phs' and 'Ni_metal.phs', are the same file"):
        utils.replace_files([(x, partial(shutil.copyfile, "Ni111_Cu.inp")) for x in ("Cu_top.phs", "Ni_metal.phs")])
    assert contents() == before
    os.mkdir("new")
    getattr(os, link)(os.path.abspath("Cu_top.phs"), os.path.join("new", "Ni111_Cu.inp"))
    os.link("Cu_top.phs", os.path.join("new", "Ni111_Cu.bul"))
    assert utils.FileUtils.copy_files(["Ni111_Cu.inp", "Ni111_Cu.bul"], "new") == ["Ni111_Cu.inp", "Ni111_Cu.bul"]
    assert contents() == before


def test_the_folder_of_the_results_can_be_a_link_to_the_work_folder(nicu, programs, monkeypatch):
    """Then each result is written twice with one name, and this is no fault."""
    assert not run(monkeypatch, *INPUT + ("-t", ".")) and os.path.getsize("Ni_metal.phs")
    if os.name != "nt":
        (nicu / "files").mkdir()
        os.symlink("files", "link")
        assert not run(monkeypatch, *INPUT + ("-t", "files", "-S", "link", "-f", "curve"))
        assert os.path.getsize(os.path.join("files", "Ni_metal.cur"))


@pytest.mark.parametrize("old", [True, False])
def test_all_results_are_new_or_none(work, monkeypatch, old):
    """If the second file could not take its place, the first one was new already."""
    if old:
        (work / "one").write_text("old one")
        (work / "two").write_text("old two")
    before, replace = contents(), os.replace

    def full(source, target):
        if os.path.basename(target) == "two":
            raise OSError(28, "No space left on device", target)
        replace(source, target)

    monkeypatch.setattr(os, "replace", full)
    files = [(name, partial(shutil.copyfile, __file__)) for name in ("one", "two")]
    with pytest.raises(OSError, match="No space"):
        utils.replace_files(files)
    assert contents() == before
    monkeypatch.setattr(os, "replace", replace)
    utils.replace_files(files)
    assert sorted(os.listdir(".")) == ["one", "two"] and "def full" in open("one").read()


@pytest.mark.parametrize("kind", ["folder", pytest.param("read-only", marks=no_permissions)])
@pytest.mark.parametrize("name, options", [("Ni_metal.phs", ()), ("PHASESHIFTS", ("-f", "viperleed"))])
def test_results_stay_if_one_of_them_cannot_be_written(nicu, programs, monkeypatch, capsys, kind, name, options):
    """The first result was new, and the second one was from the earlier run."""
    (nicu / "Cu_top.phs").write_text("from an earlier run")
    if kind == "folder":
        (nicu / name).mkdir()
    else:
        (nicu / name).write_text("mine")
        os.chmod(name, 0o400)
    before = contents()
    monkeypatch.setattr(Atorb, "calculate_Q_density", lambda **kwargs: pytest.fail("the calculation started"))
    assert run(monkeypatch, *INPUT + options) == 2
    assert name in capsys.readouterr().err
    assert contents() == before


@pytest.mark.parametrize("wrapper", [phsh.Wrapper, BVHWrapper()])
@pytest.mark.parametrize("place", ["bulk", "slab"])
def test_a_cell_which_is_too_large_is_known_before_the_calculation(work, programs, monkeypatch, wrapper, place):
    """The densities and the potential of the bulk were calculated first."""
    record = {"corrections": [name for name in bvh.installed()["corrections"] if name != "larger-cells"]}
    monkeypatch.setattr(bvh, "installed", lambda: record)
    monkeypatch.setattr(Atorb, "calculate_Q_density", lambda **kwargs: pytest.fail("the calculation started"))
    folder = os.path.join(os.path.dirname(os.path.dirname(NICU)), "input_files")
    names = [os.path.join(folder, name) for name in ("cluster_W.i", "cluster_Ni_1x7_on_W.i")]
    with pytest.raises(ValueError, match="23 atoms of 23 types(.|\n)*--with larger-cells"):
        wrapper.autogen_from_input(*names[:: 1 if place == "slab" else -1])
    assert os.listdir(".") == []


def test_names_which_the_format_does_not_use_are_free(nicu, programs, monkeypatch):
    (nicu / "Ni_metal.cur").mkdir()
    (nicu / "PHASESHIFTS").mkdir()
    assert not run(monkeypatch, *INPUT)


@pytest.mark.parametrize("fault", ["folder", "missing", "write"])
def test_copies_are_made_for_all_files_or_for_none(work, monkeypatch, capsys, fault):
    os.mkdir("new")
    for name in ("one", "two", "three"):
        (work / name).write_text("new")
        (work / "new" / name).write_text("old")
    if fault == "folder":
        os.remove(os.path.join("new", "two"))
        os.mkdir(os.path.join("new", "two"))
    elif fault == "missing":
        os.remove("two")
    else:
        copy = utils.copy

        def full_disk(source, name):
            copy(source, name)
            if source == "two":
                raise OSError("no space left")

        monkeypatch.setattr(utils, "copy", full_disk)
    names = os.listdir("new")
    assert "two" in utils.FileUtils.copy_files(["one", "two", "three"], "new")
    assert "two" in capsys.readouterr().err
    assert os.listdir("new") == names
    assert {open(os.path.join("new", name)).read() for name in ("one", "three")} == {"old"}


@no_permissions
def test_a_file_which_is_read_only_is_not_replaced(work):
    """A new file could take its place, because this only needs the permission of the folder."""
    (work / "mine").write_text("mine")
    os.chmod("mine", 0o400)
    (work / "one").write_text("1\n")
    for write in (
        lambda: Atorb.gen_input("H", filename="mine"),
        lambda: EEASiSSSAtorb.gen_input(["H"], atorb_file="mine"),
        lambda: model().gen_input(filename="mine"),
        lambda: model().gen_atomic(input_files=["one"], output_file="mine"),
        lambda: utils.replace_file("mine", lambda name: shutil.copy("one", name)),
    ):
        with pytest.raises(PermissionError, match="mine"):
            write()
        assert contents() == {"mine": "mine", "one": "1\n"}


@no_permissions
def test_a_private_file_stays_private(work):
    (work / "mine").write_text("mine")
    os.chmod("mine", 0o600)
    model().gen_input(filename="mine")
    assert os.stat("mine").st_mode & 0o777 == 0o600 and "MTZ cluster" in open("mine").read()


def test_input_file_of_a_model_stays_after_an_error(work, monkeypatch):
    """The file was empty after an error in the middle."""
    (work / "cluster.i").write_text("old")
    monkeypatch.setattr(model_module, "_numbers_comment", lambda atom: 1 / 0)
    with pytest.raises(ZeroDivisionError):
        model().gen_input(filename="cluster.i")
    assert contents() == {"cluster.i": "old"}


def test_the_check_of_a_cleed_file_does_not_change_it(nicu):
    """The method validate wrote the file again, with a '#' before each line without an atom of the overlayer."""
    before = contents()
    for name in list(before):
        assert CLEEDInputValidator().validate(name) is None
    assert contents() == before
    for old, new, message in (("a1: ", "a1: x", "a1"), ("rm: Cu 1.0", "rm: Cu", "rm"), ("po: ", "po: 1 ", "po")):
        text = before["Ni111_Cu.inp"] + "rm: Cu 1.0\n"
        assert old in text
        (nicu / "wrong.inp").write_text(text.replace(old, new))
        with pytest.raises(ValueError, match="'%s" % message):
            CLEEDInputValidator().validate("wrong.inp")


def test_files_of_the_other_writers_stay_after_an_error(work, monkeypatch):
    """These functions opened the file first, so an old one was empty after any error."""
    yaml = pytest.importorskip("yaml")
    from phaseshifts import eeasisss
    from phaseshifts.io.cleedpy_yaml import CleedpyYamlAdapter

    (work / "mine").write_text("mine")
    adapter = CleedpyYamlAdapter()
    monkeypatch.setattr(adapter, "from_model", lambda data: data)
    with pytest.raises(yaml.YAMLError):
        adapter.write({"a": 1, "b": object()}, "mine")
    assert contents() == {"mine": "mine"}
    os.chmod("mine", 0o400)  # these are errors only if a new file takes the place of the old one
    try:
        for write in (
            lambda: adapter.write({"a": 1}, "mine"),
            lambda: Atorb.gen_input("H", filename="mine", fmt="vht"),
            lambda: EEASiSSSAtorb().gen_conf_file("mine"),
            lambda: eeasisss.write_input("mine", [[3, 0, 0], [0, 3, 0], [0, 0, 20]], [(28, [(0, 0, 0)], 0.1)]),
        ):
            with pytest.raises(OSError, match="cannot be written.*mine"):
                write()
        assert contents() == {"mine": "mine"}
    finally:
        os.chmod("mine", 0o600)


def test_configuration_file_with_a_plain_name(work):
    """The default name hf.conf was an error, because it has no folder."""
    Atorb(ngrid=800).gen_conf_file()
    EEASiSSSAtorb(ngrid=900).gen_conf_file("other.conf")
    assert "ngrid = 800" in open("hf.conf").read()
    text = open("other.conf").read()
    assert text.index("[DEFAULT]") < text.index("[EEASiSSS]") and "ifil" in text
    assert EEASiSSSAtorb()._get_conf_parameters("other.conf")["ngrid"] == "900"


def test_tables_of_eeasisss_are_all_written_or_none(work):
    """The first one was new, and then came the error for the second one."""
    from phaseshifts import bvh, eeasisss

    phases = np.zeros((2, 3))
    atoms = [bvh.PhaseShifts(name, np.array([10.0, 20]), phases, phases, phases, "") for name in ("A", "B")]
    result = eeasisss.run.Result(atoms, *[None] * 6, "EEASiSSS", "", "")
    (work / "A.phs").write_text("old")
    (work / "B.phs").mkdir()
    with pytest.raises(OSError, match="is a folder.*B.phs"):
        eeasisss.run.write_phases(result, ".", "cleed")
    assert contents() == {"A.phs": "old"}
    os.rmdir("B.phs")
    with pytest.raises(ValueError, match="A.phs' is also an input file"):
        eeasisss.run.write_phases(result, ".", "cleed", ["A.phs"])
    assert contents() == {"A.phs": "old"}
    assert [os.path.basename(name) for name in eeasisss.run.write_phases(result, ".", "cleed")] == ["A.phs", "B.phs"]
    assert "(EEASiSSS, by" in open("A.phs").readline() and sorted(os.listdir(".")) == ["A.phs", "B.phs"]


@pytest.mark.parametrize("name", ["PARAMETERS", "POSCAR"])
def test_viperleed_does_not_replace_an_input_file(work, monkeypatch, name):
    from phaseshifts import backends

    monkeypatch.setattr(backends, "_viperleed_command", lambda: [sys.executable, "-c", "open('PHASESHIFTS', 'w')"])
    for file in ("PARAMETERS", "POSCAR"):
        (work / file).write_text(file)
    with pytest.raises(backends.BackendError, match="is also an input file"):
        backends._run_viperleed("PARAMETERS", "POSCAR", ".", name)
    assert contents() == {"PARAMETERS": "PARAMETERS", "POSCAR": "POSCAR"} and len(os.listdir(".")) == 2
