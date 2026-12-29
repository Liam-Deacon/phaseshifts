"""
Two runs of phsh at the same time, and the folder for their intermediate files.

All runs had the folder for temporary files of the system in common, with the same names for the files. So a run could
read the potential of another structure, and gave its phases without an error.
"""

import glob
import json
import os
import re
import stat
import subprocess
import sys
import tempfile

import pytest

from phaseshifts import phsh, utils
from phaseshifts.atorb import Atorb
from phaseshifts.backends import get_backend
from phaseshifts.leed import Converter
from phaseshifts.wrappers import BVHWrapper

NAMES = ("Ni111_Cu.bul", "Ni111_Cu.inp")
RESULTS = ("Cu_top.phs", "Ni_metal.phs")
OPTIONS = ["--backend", "bvh", "-b", NAMES[0], "-s", NAMES[1], "-r", "20", "60", "20", "-g"]


def write_example(folder, factor=1.0):
    """Copy the example Cu on Ni(111) into a new folder. All lengths are multiplied with the factor."""
    folder.mkdir()
    source = os.path.join(os.path.dirname(os.path.abspath(phsh.__file__)), "examples", "CLEED", "nicu")
    for name in NAMES:
        lines = []
        with open(os.path.join(source, name)) as handle:
            for line in handle:
                if re.match(r"a\d:|p[ob]:", line):
                    line = re.sub(r"-?\d+\.\d{4}", lambda found: "%.4f" % (factor * float(found.group())), line)
                lines.append(line)
        (folder / name).write_text("".join(lines))
    return folder


@pytest.fixture
def start(stop_later):
    """Start phsh in a folder as its own process."""
    return lambda folder, **environment: stop_later(
        subprocess.Popen(
            [sys.executable, "-m", "phaseshifts.phsh"] + OPTIONS,
            cwd=str(folder),
            env=dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path), **environment),
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            universal_newlines=True,
        )
    )


def results(folder):
    return [(folder / name).read_text().split("\n", 1)[1] for name in RESULTS]  # the first line has the time


@pytest.fixture
def work(tmp_path, monkeypatch, programs):
    """The folder "run" with the example is the current one, and the folder "temporary" is that of the system."""
    (tmp_path / "temporary").mkdir()
    monkeypatch.setattr(tempfile, "tempdir", str(tmp_path / "temporary"))
    monkeypatch.chdir(write_example(tmp_path / "run"))
    for name in ("CLEED_PHASE", "PHASESHIFTS_LEED"):
        monkeypatch.delenv(name, raising=False)
    return tmp_path


def run(monkeypatch, *arguments):
    monkeypatch.setattr(sys, "argv", ["phsh"] + OPTIONS + list(arguments))
    return phsh.main()


@pytest.mark.needs_programs
def test_runs_at_the_same_time_do_not_mix(tmp_path, start):
    """Of 12 runs 3 were right, 7 ended with an error, and 2 gave the phases of the other structure without an error."""
    (tmp_path / "temporary").mkdir()
    environment = {name: str(tmp_path / "temporary") for name in ("TMPDIR", "TEMP", "TMP")}
    folders = [write_example(tmp_path / name, factor) for name, factor in (("a", 1.0), ("b", 1.05))]
    right = []
    for folder in folders:
        process = start(folder, **environment)
        assert process.communicate(timeout=100) and process.returncode == 0
        right.append(results(folder))
    assert right[0][0] != right[1][0] and right[0][1] != right[1][1]

    for _ in range(3):
        for folder in folders:
            [os.remove(str(folder / name)) for name in RESULTS]
        processes = [start(folder, **environment) for folder in folders]
        texts = [process.communicate(timeout=100)[0] for process in processes]
        assert [process.returncode for process in processes] == [0, 0], texts
        assert [results(folder) for folder in folders] == right
    assert os.listdir(environment["TMPDIR"]) == []


def test_files_of_another_run_are_not_used(work, monkeypatch, capsys):
    assert not run(monkeypatch)
    right = results(work / "run")
    assert os.listdir(str(work / "temporary")) == []  # the folder of the run is deleted
    for name in ("at_Ni.i", "at_Cu.i", "Ni111_Cu_bulk.i", "Ni111_Cu_slab.i", "Ni111_Cu_slab_mufftin.d", "Cu_top.ph"):
        (work / "temporary" / name).write_text("from another run")

    assert not run(monkeypatch)

    assert results(work / "run") == right
    assert {(work / "temporary" / name).read_text() for name in os.listdir(str(work / "temporary"))} == {
        "from another run"
    }


@pytest.mark.parametrize("wrapper", [phsh.Wrapper, BVHWrapper(), get_backend("bvh")])
def test_names_which_a_wrapper_returns_exist(work, wrapper):
    """Without a folder for temporary files these are the copies."""
    names = wrapper.autogen_from_input(*NAMES, format="cleed", range=(20.0, 60.0, 20.0))
    assert [os.path.realpath(name) for name in names] == [os.path.realpath(str(work / "run" / x)) for x in RESULTS]
    assert all(os.path.getsize(name) for name in names) and os.listdir(str(work / "temporary")) == []

    names = wrapper.autogen_from_input(*NAMES, tmp_dir="own", format="cleed", range=(20.0, 60.0, 20.0))
    assert names == [os.path.join("own", name) for name in RESULTS]
    assert all(os.path.getsize(name) for name in names) and os.listdir(str(work / "temporary")) == []


def test_files_stay_after_an_error(work, monkeypatch, capsys):
    def stop(*args, **kwargs):
        raise RuntimeError("no phases")

    monkeypatch.setattr(phsh, "phsh_rel", stop)
    with pytest.raises(RuntimeError):
        run(monkeypatch)
    folder = glob.glob(str(work / "temporary" / "phsh_*"))
    assert len(folder) == 1 and folder[0] in capsys.readouterr().err
    assert os.path.getsize(os.path.join(folder[0], "Ni111_Cu_slab_mufftin.d"))
    assert os.name == "nt" or os.stat(folder[0]).st_mode & 0o077 == 0


@pytest.mark.skipif(os.name == "nt", reason="uses the permissions of a folder")
def test_files_stay_if_they_cannot_be_copied(work, monkeypatch, capsys):
    """There was only a message, and the exit status was 0."""
    (work / "closed").mkdir(mode=0o500)
    monkeypatch.setenv("CLEED_PHASE", str(work / "closed"))
    assert run(monkeypatch) == 2
    assert "Cu_top.phs" in capsys.readouterr().err
    assert os.listdir(str(work / "temporary")) == []  # this is known before the calculation

    monkeypatch.delenv("CLEED_PHASE")
    monkeypatch.setattr(utils, "copy", lambda source, name: open(str(work / "closed" / "x"), "w"))
    assert run(monkeypatch) == 2
    folder = glob.glob(str(work / "temporary" / "phsh_*"))
    assert len(folder) == 1 and folder[0] in capsys.readouterr().err
    assert set(RESULTS) < set(os.listdir(folder[0]))


def test_no_folder_stays_for_an_error_of_the_input(work, monkeypatch, capsys):
    (work / "run" / NAMES[1]).write_text("po: nothing\n")
    with pytest.raises(Exception):  # noqa: B017
        run(monkeypatch)
    assert os.listdir(str(work / "temporary")) == []
    monkeypatch.setattr(sys, "argv", ["phsh", "--backend", "bvh", "-s", "missing.inp", "-l", "40", "-g"])
    assert phsh.main() == 2
    assert os.listdir(str(work / "temporary")) == []


def test_named_folder_is_made_and_kept(work, monkeypatch):
    """A name without a folder was ignored, and the files went into the folder of the system."""
    assert not run(monkeypatch, "-t", os.path.join("new", "files"))
    names = os.listdir(os.path.join("new", "files"))
    assert {"at_Ni.i", "at_Cu.i", "Ni111_Cu_slab_mufftin.d", "Ni111_Cu_slab_phasout.i", "Cu_top.ph"} < set(names)
    assert not [name for name in names if "lock" in name]
    assert os.listdir(str(work / "temporary")) == []


HOLD = """
import sys, time
from phaseshifts.utils import work_folder
with work_folder(sys.argv[1]):
    print("ready", flush=True)
    time.sleep(100)
"""


def test_second_run_in_the_same_folder_stops(work, monkeypatch, capsys):
    """The system gives the lock back, also if the first run is killed."""
    first = subprocess.Popen(
        [sys.executable, "-c", HOLD, "files"],
        env=dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path)),
        stdout=subprocess.PIPE,
    )
    try:
        assert first.stdout.readline().strip() == b"ready"
        assert run(monkeypatch, "-t", "files") == 2
        assert "'files' is used by another run" in capsys.readouterr().err
        with pytest.raises(RuntimeError, match="is used by another run"):
            BVHWrapper().autogen_from_input(*NAMES, tmp_dir="files")
        assert os.listdir("files") == [utils.LOCK_NAME] and not os.path.exists(RESULTS[0])
    finally:
        first.kill()
        first.communicate()
    assert not run(monkeypatch, "-t", "files")
    assert [name for name in os.listdir("files") if "lock" in name] == [utils.LOCK_NAME]  # from the killed run


def test_densities_only(work, monkeypatch, capsys):
    """The densities are the result, so their folder is not deleted, and its name is on the screen."""
    assert not run(monkeypatch, "--atorbs-only")
    folder = glob.glob(str(work / "temporary" / "phsh_*"))
    assert len(folder) == 1 and folder[0] in capsys.readouterr().out
    assert {"at_Ni.i", "at_Cu.i"} <= set(os.listdir(folder[0]))


def test_structured_input_has_its_own_folder(work):
    """The names of the two files come from the name of the system, so two inputs with the same name were mixed."""
    structure = {
        "system_name": "x",
        "unit_cell": {"a1": [3, 0, 0], "a2": [0, 3, 0], "a3": [0, 0, 6]},
        "bulk_layers": [{"phase_file": "Ni", "position": [0, 0, -1]}],
        "overlayers": [{"phase_file": "Ni", "position": [0, 0, 1]}],
    }
    names = []
    for _ in range(2):
        (work / "run" / "x.json").write_text(json.dumps(structure))
        names += Converter.cleedpy_to_inputs("x.json")[:2]
    assert len({os.path.realpath(name) for name in names if os.path.getsize(name)}) == 4


def test_input_of_an_atom_is_complete_at_each_moment(work, monkeypatch):
    """Two runs in one folder write the same atorb_Ni.txt, and one of them could read a part of it."""
    name = Atorb.gen_input("Ni")
    with open(name) as handle:
        before = handle.read()
        if os.name == "nt":  # the file cannot be replaced while somebody reads it, so it stays as it is
            with pytest.raises(PermissionError):
                Atorb.gen_input("Ni")
            assert open(name).read() == before
            return
        Atorb.gen_input("Ni")
        assert not os.path.samestat(os.fstat(handle.fileno()), os.stat(name))  # a new file took its place at the end
    assert open(name).read() == before
    assert [x for x in os.listdir(".") if x.startswith("atorb_")] == [name]


@pytest.mark.skipif(os.name == "nt" or not hasattr(os, "geteuid") or os.geteuid() == 0, reason="needs modes of files")
def test_a_new_file_keeps_the_mode_and_a_protected_file_stays(work):
    """A file which nobody may change was replaced without a word, because only the folder must allow this."""
    from phaseshifts.utils import replace_file

    def write(name):
        with open(name, "w") as handle:
            handle.write("new")

    for mode, content in ((0o664, "new"), (0o600, "new"), (0o444, "old")):
        with open("x", "w") as handle:
            handle.write("old")
        os.chmod("x", mode)
        if content == "old":
            with pytest.raises(PermissionError, match="x"):
                replace_file("x", write)
        else:
            replace_file("x", write)
        assert open("x").read() == content and stat.S_IMODE(os.stat("x").st_mode) == mode
        os.remove("x")
    assert not [name for name in os.listdir(".") if name.endswith(".new")]


def viperleed_blocks(path):
    """Return the energies and the phases [energy][site] of a file PHASESHIFTS with l = 0 to 8."""
    lines = path.read_text().splitlines()
    sites = int(lines[0].split()[0])
    rows = [[float(line[k : k + 7]) for k in range(0, len(line.rstrip()), 7)] for line in lines[1:]]
    return [row[0] for row in rows[:: sites + 1]], [rows[k + 1 : k + 1 + sites] for k in range(0, len(rows), sites + 1)]


def test_one_file_for_viperleed_with_all_sites(work, programs, monkeypatch, capsys):
    """ViPErLEED needs all sites in one file. There was one file for each atom type, and the manual promised one."""
    if hasattr(programs, "_phases"):  # the recorded results are equal for all types, so the order would not be tested
        recorded, factors = programs._phases, [1.0]

        def different(energies, table):
            factors[0] *= 0.9
            return factors[0] * recorded(energies, table)

        monkeypatch.setattr(programs, "_phases", different)
    (work / "run" / "PHASESHIFTS").write_text("from an earlier run")
    assert not run(monkeypatch, "-f", "viperleed", "-l", "8", "-t", "own")

    text = capsys.readouterr().out
    assert "PHASESHIFTS has the atom types in this order: Cu_top, Ni_metal" in text and "POSCAR" in text
    energies, both = viperleed_blocks(work / "run" / "PHASESHIFTS")
    single = [viperleed_blocks(work / "run" / name) for name in RESULTS]  # these stay for old scripts
    assert len(energies) == 3 and single[0][0] == single[1][0] == energies
    assert [[row[0], row[1]] for row in both] == [[a[0], b[0]] for a, b in zip(single[0][1], single[1][1])]
    assert single[0][1] != single[1][1]
    assert (work / "run" / "own" / "PHASESHIFTS").read_text() == (work / "run" / "PHASESHIFTS").read_text()


def test_input_with_the_name_of_the_file_for_viperleed(work, monkeypatch):
    assert not run(monkeypatch, "-t", "own")
    os.rename(os.path.join("own", "Ni111_Cu_slab.i"), "PHASESHIFTS")
    monkeypatch.setattr(
        sys, "argv", ["phsh", "--backend", "bvh", "-b", NAMES[0], "-s", "PHASESHIFTS", "-f", "viperleed", "-g"]
    )
    with pytest.raises(ValueError, match="would write into the input file"):
        phsh.main()
