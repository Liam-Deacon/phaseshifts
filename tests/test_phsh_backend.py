import ast
import os
import sys

import pytest

import phaseshifts.backends as backends
from phaseshifts.backends import (
    BVHBackend,
    BackendError,
    EEASiSSSBackend,
    get_backend,
)


def test_get_backend_default():
    backend = get_backend(None)
    assert isinstance(backend, BVHBackend)


def test_get_backend_case_insensitive():
    backend = get_backend("EEASiSSS")
    assert isinstance(backend, EEASiSSSBackend)


def test_get_backend_invalid():
    with pytest.raises(BackendError):
        get_backend("unknown")


def test_eeasisss_backend_requires_params():
    backend = get_backend("eeasisss")
    with pytest.raises(BackendError):
        backend.autogen_from_input("bulk", "POSCAR")


def test_eeasisss_backend_requires_viperleed(tmp_path, monkeypatch):
    """The message says what to install."""
    monkeypatch.setattr(backends, "_viperleed_command", lambda: None)
    monkeypatch.setenv("PHASESHIFTS_EEASISSS_DIR", str(tmp_path / "nothing"))
    for name in ("eeasisss", "viperleed"):
        with pytest.raises(BackendError, match="pip install viperleed"):
            get_backend(name).autogen_from_input("bulk", "POSCAR", backend_params="PARAMETERS", tmp_dir=str(tmp_path))
    assert os.listdir(str(tmp_path)) == []


def test_native_eeasisss_is_not_a_part_of_the_package(tmp_path, monkeypatch):
    """The user gets it from the supplement of an article. The message has the command which says how."""
    monkeypatch.setenv("PHASESHIFTS_EEASISSS_DIR", str(tmp_path / "nothing"))
    backend = EEASiSSSBackend(mode="native")
    with pytest.raises(BackendError, match="phaseshifts fetch-eeasisss"):
        backend.autogen_from_input("bulk", "POSCAR", backend_params="inputX", tmp_dir=str(tmp_path))
    assert os.listdir(str(tmp_path)) == []


def test_viperleed_backend():
    backend = get_backend("viperleed")
    assert isinstance(backend, EEASiSSSBackend)
    assert backend.mode == "viperleed"


VIPERLEED = """
import os, sys
assert sys.argv[1:] == ["-y"], sys.argv
print("work of ViPErLEED")
texts = dict((name, open(name).read()) for name in sorted(os.listdir(".")))
if "Xx" in texts["POSCAR"]:
    print("### ERROR ### in SECTION INITIALIZATION\\n# ValueError: unknown element")
    sys.exit(2)
open("PHASESHIFTS", "w").write(repr(texts))
"""


@pytest.fixture
def viperleed(tmp_path, monkeypatch):
    """A stand-in for the command of ViPErLEED, which writes its input files into the file PHASESHIFTS."""
    folder = tmp_path / "site" / "viperleed" / "calc"
    folder.mkdir(parents=True)
    (folder.parent / "__init__.py").write_text("raise ImportError('only its own process may use it')\n")
    (folder / "__main__.py").write_text(VIPERLEED)
    (folder / "__init__.py").write_text("")
    monkeypatch.syspath_prepend(str(tmp_path / "site"))
    (tmp_path / "program.py").write_text(VIPERLEED)
    monkeypatch.setattr(backends, "_viperleed_command", lambda: [sys.executable, str(tmp_path / "program.py")])
    monkeypatch.chdir(tmp_path)
    (tmp_path / "in").mkdir()
    (tmp_path / "in" / "POSCAR").write_text("Ni(111)\n")
    (tmp_path / "in" / "PARAMETERS").write_text("RUN = 0-3\nLMAX = 12\n")
    return tmp_path


def run_viperleed(**options):
    from phaseshifts.backends import get_backend

    options = dict({"backend_params": "in/PARAMETERS", "backend_workdir": "work"}, **options)
    return get_backend("viperleed").autogen_from_input(None, "in/POSCAR", **options)


def test_viperleed_is_looked_up_and_not_imported(viperleed, monkeypatch):
    """ViPErLEED has another licence, so it stays a program of its own."""
    monkeypatch.undo()
    monkeypatch.syspath_prepend(str(viperleed / "site"))
    assert backends._viperleed_command() == [sys.executable, "-m", "viperleed.calc"]
    assert "viperleed" not in sys.modules


def test_viperleed_command_in_the_path(tmp_path, monkeypatch):
    """The program can be in another environment."""
    monkeypatch.setattr(backends.importlib.util, "find_spec", lambda name: None)
    monkeypatch.setattr(backends.shutil, "which", lambda name: "/other/bin/" + name)
    assert backends._viperleed_command() == ["/other/bin/viperleed", "calc"]
    monkeypatch.setattr(backends.shutil, "which", lambda name: None)
    assert backends._viperleed_command() is None


def test_viperleed_calculates_only_the_phase_shifts(viperleed):
    """The input files of the user stay as they are. ViPErLEED gets copies, and only the first section runs."""
    assert run_viperleed() == [os.path.join("work", "PHASESHIFTS")]

    texts = ast.literal_eval((viperleed / "work" / "PHASESHIFTS").read_text())
    assert texts["POSCAR"] == "Ni(111)\n"
    assert texts["PARAMETERS"] == "LMAX = 12\nRUN = 0\nT_DEBYE = 300\nT_EXPERIMENT = 300\n"
    assert texts["IVBEAMS"] == "h k\n1 0\n"
    assert os.listdir(str(viperleed / "work")) == ["PHASESHIFTS"]
    assert (viperleed / "in" / "PARAMETERS").read_text() == "RUN = 0-3\nLMAX = 12\n"


def test_viperleed_gets_the_other_files_of_the_user(viperleed):
    (viperleed / "in" / "VIBROCC").write_text("= Vibrational Amplitudes\n")
    (viperleed / "in" / "EXPBEAMS.csv").write_text("E, (1|0)\n")

    run_viperleed()

    texts = ast.literal_eval((viperleed / "work" / "PHASESHIFTS").read_text())
    assert sorted(texts) == ["EXPBEAMS.csv", "PARAMETERS", "POSCAR", "VIBROCC"]
    assert texts["PARAMETERS"] == "LMAX = 12\nRUN = 0\n"


def test_error_of_viperleed_is_shown(viperleed):
    """The folder with the files of ViPErLEED stays for a look."""
    (viperleed / "in" / "POSCAR").write_text("Xx\n")
    with pytest.raises(BackendError, match="ValueError: unknown element") as error:
        run_viperleed()
    assert "exit status 2" in str(error.value)
    assert len(os.listdir(str(viperleed / "work"))) == 1

    with pytest.raises(BackendError, match="no input file 'nothere'"):
        run_viperleed(backend_params="nothere")


@pytest.mark.parametrize("backend", ["viperleed", "eeasisss"])
def test_command_line_with_viperleed(viperleed, monkeypatch, backend):
    """The options and the name of the result are the same as before."""
    from phaseshifts.phsh import main

    options = ["--backend", backend, "-s", "in/POSCAR", "--backend-params", "in/PARAMETERS", "--store", "result"]
    monkeypatch.setattr(sys, "argv", ["phsh.py", "--backend-workdir", "work"] + options)

    assert not main()

    assert "Ni(111)" in (viperleed / "result" / "PHASESHIFTS").read_text()


@pytest.mark.skipif(
    not os.environ.get("PHASESHIFTS_RUN_EEASISSS_TESTS"),
    reason="Set PHASESHIFTS_RUN_EEASISSS_TESTS=1 to calculate with an installed ViPErLEED.",
)
def test_installed_viperleed(tmp_path):
    """PHASESHIFTS_EEASISSS_INPUTX and PHASESHIFTS_EEASISSS_SLAB are the names of its files PARAMETERS and POSCAR."""
    inputs = [os.environ.get("PHASESHIFTS_EEASISSS_" + name) for name in ("INPUTX", "SLAB")]
    if not all(inputs):
        pytest.skip("Provide PHASESHIFTS_EEASISSS_INPUTX and PHASESHIFTS_EEASISSS_SLAB to run this test.")
    parameters, slab = inputs
    output = get_backend("viperleed").autogen_from_input(
        None, slab, backend_params=parameters, backend_workdir=str(tmp_path)
    )
    assert os.path.getsize(output[0]) > 0
