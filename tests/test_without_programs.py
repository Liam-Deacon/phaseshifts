"""The package without the programs of Barbieri and Van Hove, as it is after its installation."""

import os
import shutil
import subprocess
import sys

import pytest

from phaseshifts import bvh, cli, phsh
from phaseshifts.atorb import Atorb
from phaseshifts.model import MTZ_model, Unitcell

HERE = os.path.dirname(os.path.abspath(__file__))
RE_DIR = os.path.join(HERE, "Re0001")
CLUSTERS = [os.path.join(RE_DIR, "cluster_Re_%s.i" % name) for name in ("bulk", "slab")]

IMPORT_ALL = """
import os, pkgutil, socket, subprocess, sys

def refuse(*args, **kwargs):
    raise SystemExit("an import wants to use the network or a program: %r" % (args,))

def start(process, command, *args, **kwargs):
    if command != ("uname", "-p"):  # the module platform of Python 3.8 asks for the processor
        refuse(command)
    popen(process, command, *args, **kwargs)

popen = subprocess.Popen.__init__
subprocess.Popen.__init__ = start
socket.socket.connect = os.system = refuse
import phaseshifts
names = ["phaseshifts"]
for module in pkgutil.walk_packages(phaseshifts.__path__, "phaseshifts.", onerror=lambda name: None):
    # these need PyQt, or start the program. Only Windows knows main.pyw as a module
    if ".gui" in module.name or module.name.split(".")[-1] in ("__main__", "main"):
        continue
    try:
        __import__(module.name)
    except ImportError as error:
        print("ImportError", module.name, error)
    names.append(module.name)
print(len(names))
"""


@pytest.fixture(autouse=True)
def not_installed(tmp_path, monkeypatch):
    """An empty folder for the programs, which must stay empty."""
    folder = tmp_path / "programs"
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", str(folder))
    assert not bvh.installed()
    (tmp_path / "work").mkdir()
    monkeypatch.chdir(tmp_path / "work")
    yield
    assert not folder.exists() or os.listdir(str(folder)) == []


def run_phsh(monkeypatch, *arguments):
    monkeypatch.setattr(sys, "argv", ["phsh.py"] + list(arguments))
    return phsh.main()


def test_import_of_all_modules_fetches_and_compiles_nothing(tmp_path):
    """Before version 1.0 an import could start the compiler."""
    (tmp_path / "home").mkdir()
    environment = dict(os.environ, HOME=str(tmp_path / "home"), USERPROFILE=str(tmp_path / "home"))
    folder = os.path.dirname(os.path.dirname(os.path.abspath(phsh.__file__)))
    environment["PYTHONPATH"] = folder

    result = subprocess.run(
        [sys.executable, "-B", "-c", IMPORT_ALL], env=environment, stdout=subprocess.PIPE, stderr=subprocess.PIPE
    )

    output = result.stdout.decode()
    assert result.returncode == 0, output + result.stderr.decode()
    assert "ImportError" not in output
    assert int(output.split()[-1]) > 20
    assert os.listdir(str(tmp_path / "home")) == os.listdir(".") == []


def test_calculation_says_what_to_type(monkeypatch, capsys):
    """There is one clear message, the exit code of an error, and no file."""
    assert run_phsh(monkeypatch, "-b", CLUSTERS[0], "-s", CLUSTERS[1], "-t", ".", "-g") == 2

    error = capsys.readouterr().err
    assert "are not installed" in error and "  phaseshifts fetch-bvh" in error
    assert "Traceback" not in error
    assert os.listdir(".") == []


def test_input_errors_come_before_the_message_about_the_programs(monkeypatch, capsys):
    """Nobody must fetch the programs to learn that a file is wrong."""
    assert run_phsh(monkeypatch, "-b", "nothere.i", "-s", CLUSTERS[1], "-g") == 2
    assert "filename 'nothere.i' not found" in capsys.readouterr().err


def test_atorbs_only_makes_the_input_files(monkeypatch, capsys):
    """The input files of the atomic program do not need it. The exit code says that there are no densities."""
    assert run_phsh(monkeypatch, "-b", CLUSTERS[0], "-s", CLUSTERS[1], "-t", ".", "--atorbs-only") == 2

    error = capsys.readouterr().err
    assert "atorb_Re.txt" in error and "phaseshifts fetch-bvh" in error
    assert os.listdir(".") == ["atorb_Re.txt"]
    assert Atorb.validate_input_file("atorb_Re.txt").z == 75


def test_functions_raise_the_error_of_the_package(monkeypatch):
    """A script can catch one exception for all of them."""
    model = MTZ_model(Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])
    shutil.copy(os.path.join(RE_DIR, "atorb_Re"), "atorb_Re")
    calls = [
        lambda: Atorb.calculate_Q_density(element="Ni"),
        lambda: Atorb.calculate_Q_density(input="atorb_Re"),
        lambda: model.calculate_MTZ(
            cluster_file=CLUSTERS[0], atomic_file=os.path.join(RE_DIR, "atomic_Re.i"), output_file="re.bmtz"
        ),
        lambda: phsh.Wrapper.autogen_from_input(*CLUSTERS, tmp_dir="."),
        lambda: bvh.phsh_rel(os.path.join(RE_DIR, "mufftin_Re_slab.d"), "phasout", "dataph.d", "inpdat"),
    ]
    for call in calls:
        with pytest.raises(bvh.ProgramsNotInstalled, match="fetch"):
            call()
    assert "phasout" not in os.listdir(".") and "re.bmtz" not in os.listdir(".")


@pytest.mark.parametrize("module", ["phaseshifts", "phaseshifts.phsh", "phaseshifts.phshift2007"])
def test_help_and_version_need_no_programs(module):
    environment = dict(os.environ, PYTHONPATH=os.path.dirname(os.path.dirname(os.path.abspath(phsh.__file__))))
    output = subprocess.check_output([sys.executable, "-m", module, "--help"], env=environment)
    assert b"usage" in output
    if module != "phaseshifts.phshift2007":
        name = "phaseshifts.phsh"
        output = subprocess.check_output([sys.executable, "-m", name, "-V"], env=environment, stderr=subprocess.STDOUT)
        assert b"1.0" in output


def test_fetch_bvh_gives_its_options_to_the_fetch(monkeypatch):
    """The command is another name for "python -m phaseshifts.bvh fetch"."""
    seen = []
    monkeypatch.setattr(
        cli.main.__globals__["runpy"], "run_module", lambda name, **_: seen.append((name, sys.argv[1:]))
    )
    monkeypatch.setattr(sys, "argv", ["phaseshifts", "fetch-bvh", "--yes", "--from", "file.zip"])

    assert cli.main() == 0

    assert seen == [("phaseshifts.bvh", ["fetch", "--yes", "--from", "file.zip"])]


def test_fetch_bvh_without_a_terminal_only_says_what_to_type(compiler):
    """A script, a notebook or the CI must not agree to the terms of the authors for the user."""
    environment = dict(os.environ, PYTHONPATH=os.path.dirname(os.path.dirname(os.path.abspath(phsh.__file__))))
    result = subprocess.run(
        [sys.executable, "-m", "phaseshifts", "fetch-bvh"],
        env=environment,
        stdin=subprocess.DEVNULL,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        timeout=60,
    )
    assert result.returncode != 0
    assert b"--yes" in result.stdout and b"Traceback" not in result.stdout
