"""All command options, environment variables and documented scripts of the versions before 1.0."""

import io
import json
import math
import os
import re
import shutil
import subprocess
import sys
import types

import pytest

import phaseshifts
from phaseshifts import atorb, bvh, cli, phsh, phshift2007, settings

HERE = os.path.dirname(os.path.abspath(__file__))
SOURCE = os.path.dirname(os.path.dirname(os.path.abspath(phsh.__file__)))
RE_DIR = os.path.join(HERE, "Re0001")
RECORDING = "docs/_static/phase/Al.phs"

# the options in 0.1.8, in the last development version, or in both
OPTIONS = """--action --atom_dir --atorbs-only --backend --backend-params --backend-workdir --bulk --format
--generate-only --input --lmax --log --method --ngrid --output-dir --output-dirpath --package --range --rel --slab
--store --tmpdir --verbose --version --wheelhouse --widget -S -V -W -a -b -f -g -i -l -p -r -s -t -v""".split()
tested = set()

NICKEL = {  # a structured input in the style of cleedpy
    "system_name": "ni",
    "unit_cell": {"a1": [2.49, 0.0, 0.0], "a2": [0.0, 2.49, 0.0], "a3": [0.0, 0.0, 3.52]},
    "superstructure_matrix": {"m1": [1, 0], "m2": [0, 1]},
    "bulk_layers": [{"phase_file": "Ni", "position": [0.0, 0.0, 0.0]}],
    "overlayers": [{"phase_file": "Ni_top", "position": [0.0, 0.0, 1.76]}],
}


@pytest.fixture
def work(tmp_path, monkeypatch, programs):
    """A folder with the two input files of Re, and the programs or their recorded results."""
    for name in ("bulk", "slab"):
        shutil.copy(os.path.join(RE_DIR, "cluster_Re_%s.i" % name), str(tmp_path / (name + ".i")))
    monkeypatch.chdir(tmp_path)
    for name in ("CLEED_PHASE", "PHASESHIFTS_LEED"):
        monkeypatch.delenv(name, raising=False)
    return tmp_path


def run(monkeypatch, *arguments):
    """Start phsh. Since version 2.0 a command of an older version needs --backend bvh, or -p with the program."""
    backend = [] if {"-p", "--package"} & set(arguments) else ["--backend", "bvh"]
    monkeypatch.setattr(sys, "argv", ["phsh.py", "-v"] + backend + [str(argument) for argument in arguments])
    return phsh.main()


def files(folder="."):
    return sorted(os.listdir(str(folder)))


BASE = ["-b", "bulk.i", "-s", "slab.i", "-t", "tmp", "-g"]


@pytest.mark.parametrize(
    "arguments, result",
    [
        (["-b", "bulk.i", "-s", "slab.i", "-t", "tmp", "-g"], "A1.phs"),
        (["--bulk", "bulk.i", "--slab", "slab.i", "--tmpdir", "tmp", "--generate-only", "--verbose", "-v"], "A1.phs"),
        (["-b", "bulk.i", "-i", "slab.i", "-t", "tmp", "-g"], "A1.phs"),  # -i as in 0.1.8
        (BASE + ["-f", "curve"], "A1.cur"),
        (BASE + ["--format", "CLEED"], "A1.phs"),
        (BASE + ["-f", "curve", "-S", "out"], os.path.join("out", "A1.cur")),
        (BASE + ["--format", "curve", "--store", "out"], os.path.join("out", "A1.cur")),
        (BASE + ["-p", "VHT"], "A1.phs"),
        (BASE + ["--package", "VHT", "--backend", "bvh"], "A1.phs"),
    ],
)
def test_options_for_files(work, monkeypatch, capsys, arguments, result):
    for name in ("tmp", "out"):
        (work / name).mkdir()
    tested.update(argument for argument in arguments if argument.startswith("-"))

    assert not run(monkeypatch, *arguments)

    assert "no option" not in capsys.readouterr().err
    assert os.path.getsize(result) > 0


@pytest.mark.parametrize("lmax", ["-l", "--lmax"])
@pytest.mark.parametrize("energies", ["-r", "--range"])
def test_options_for_numbers(work, monkeypatch, lmax, energies):
    tested.update([lmax, energies])

    assert not run(monkeypatch, *BASE[:4] + ["-t", ".", "-g", lmax, "4", energies, "20", "40", "10"])

    header, first = (work / "A1.phs").read_text().split("\n")[:2]
    assert header.split()[:2] == ["3", "4"]  # number of energies, highest l
    assert float(first.split()[0]) == pytest.approx(20 / 27.21, abs=1e-3)


@pytest.mark.parametrize("option, name", [("-i", "ni.json"), ("--input", "ni.json"), ("-i", "ni.i"), ("-i", "ni.inp")])
def test_option_for_a_structured_input(work, monkeypatch, option, name):
    """The content of a file with the ending of a slab decides, because -i was the slab in version 0.1.8."""
    tested.add(option)
    (work / name).write_text(json.dumps(NICKEL))
    assert not run(monkeypatch, option, name, "-t", ".", "-g", "-r", "20", "40", "10")
    assert "Ni_top.phs" in files()


@pytest.mark.parametrize("option", ["-a", "--atorbs-only"])
def test_option_for_the_atoms_only(work, monkeypatch, capsys, option):
    tested.add(option)
    assert not run(monkeypatch, option, *BASE[:4] + ["-t", "."])
    assert "at_Re.i" in files() and "A1.phs" not in files()


@pytest.mark.parametrize("option", ["-V", "--version"])
def test_option_for_the_version(monkeypatch, capsys, option):
    tested.add(option)
    with pytest.raises(SystemExit) as error:
        run(monkeypatch, option)
    assert not error.value.code
    assert capsys.readouterr().out == "phsh.py v%s\n" % phaseshifts.__version__


def test_options_of_the_backend(work, monkeypatch, capsys):
    """See test_phsh_backend.py for a calculation. Without ViPErLEED each of them has the same clear message."""
    tested.update(["--backend", "--backend-params", "--backend-workdir", "-p"])
    monkeypatch.setattr("phaseshifts.backends._viperleed_command", lambda: None)
    monkeypatch.setenv("PHASESHIFTS_EEASISSS_DIR", str(work / "nothing"))
    for choice in (["--backend", "eeasisss"], ["--backend", "viperleed"], ["-p", "Rundgren"]):
        assert (
            run(monkeypatch, "--backend-params", "PARAMETERS", "--backend-workdir", ".", "-s", "POSCAR", *choice) == 2
        )
        assert "pip install viperleed" in capsys.readouterr().err


def test_options_for_the_input_files_of_all_atoms(tmp_path, monkeypatch, capsys):
    tested.update(["--output-dir", "--rel", "--ngrid", "--method"])
    options = ["--output-dir", str(tmp_path / "lib"), "--rel", "--ngrid", "2000", "--method", "HF"]
    monkeypatch.setattr(sys, "argv", ["phaseshifts", "atorb"] + options)

    assert cli.main() == 0

    assert len(files(tmp_path / "lib")) == 112  # H to Cn, and the new elements have a message
    assert "28 2000" in (tmp_path / "lib" / "atorb_Ni.txt").read_text()


def test_options_of_the_module_phshift2007(monkeypatch):
    tested.update(["--action", "--output-dirpath"])
    seen = []
    monkeypatch.setattr(phshift2007, "do_action", lambda **arguments: seen.append(arguments))
    phshift2007.main(["phshift2007", "--action", "download", "--output-dirpath", "folder"])
    phshift2007.main(["phshift2007"])
    assert seen == [
        {"action": "download", "output_dirpath": "folder"},
        {"action": "all", "output_dirpath": "."},
    ]


def test_option_for_the_folder_of_wheels(tmp_path):
    """There are no compiled wheels any more. An old workflow must not take this as a check which passed."""
    tested.add("--wheelhouse")
    command = [sys.executable, "-m", "phaseshifts.tools.post_cibuildwheel_check", "--wheelhouse", str(tmp_path)]
    result = subprocess.run(command, check=False, stderr=subprocess.PIPE, text=True)
    assert result.returncode == 1
    assert "not offered since version 1.0" in result.stderr and "tools/check_archives.py" in result.stderr


def test_options_of_the_graphical_interface():
    tested.update(["-W", "--widget"])
    main = pytest.importorskip("phaseshifts.gui.__main__", reason="needs PyQt", exc_type=ImportError)
    for option in ("-W", "--widget"):
        assert main.get_parser().parse_args([option, "PeriodicTable"]).widget == "PeriodicTable"


def test_options_of_the_native_eeasisss():
    """These two options belonged to the commands of the old EEASiSSS library. The modules say what to use instead."""
    from phaseshifts._compat import NotOffered
    from phaseshifts.lib.EEASiSSS import EEASiSSS

    tested.update(["--log", "--atom_dir"])
    with pytest.raises(NotOffered, match="viperleed"):
        EEASiSSS.main(["eeasisss", "--log", "ulog", "--atom_dir", "atoms"])


def test_every_old_option_has_a_test():
    """This is the last test of the options in this file."""
    if len(tested) < 10:
        pytest.skip("only a part of this file runs")
    assert sorted(set(OPTIONS) - tested) == []


# ---------------------------------------------------------------------------------------------------------------------
# environment variables


def test_folder_for_phase_files(work, monkeypatch):
    """CLEED_PHASE is the folder where CLEED looks for the phase files."""
    (work / "phases").mkdir()
    monkeypatch.setenv("CLEED_PHASE", str(work / "phases"))
    assert not run(monkeypatch, *BASE[:4] + ["-t", ".", "-g"])
    assert files(work / "phases") == ["A1.phs", "A2.phs"]


@pytest.mark.skipif(os.name == "nt", reason="a script with #! is no program on Windows")
@pytest.mark.parametrize("option", ["-s", "-i"])
def test_leed_program_after_the_calculation(work, monkeypatch, option):
    """PHASESHIFTS_LEED is the LEED program. It gets the same arguments, so CSEARCH_LEED can be phsh.py.

    Only the choice of the backend and the name of phsh are not for it.
    """
    program = work / "leed"
    program.write_text("#!%s\nimport sys\nopen('arguments', 'w').write(repr(sys.argv[1:]))\n" % sys.executable)
    program.chmod(0o755)
    monkeypatch.setenv("PHASESHIFTS_LEED", str(program))

    assert not run(monkeypatch, "-b", "bulk.i", option, "slab.i", "-t", ".")
    assert (work / "arguments").read_text() == repr(["-v", "-b", "bulk.i", option, "slab.i", "-t", "."])

    (work / "arguments").unlink()
    assert not run(monkeypatch, "-b", "bulk.i", option, "slab.i", "-t", ".", "-g")
    assert not (work / "arguments").exists()


def test_library_of_atoms(tmp_path, monkeypatch):
    """ATLIB is the folder for the densities and their settings. (APPDATA is the same for Windows.)"""
    monkeypatch.setenv("ATLIB", str(tmp_path))
    atorb.EEASiSSSAtorb().gen_conf_file("$ATLIB/hf.conf")
    assert files(tmp_path) == ["hf.conf"]


@pytest.mark.parametrize("name", ["PHASESHIFTS_COMPILE_MISSING", "PHASESHIFTS_SKIP_COMPILE_ON_IMPORT", "CI"])
def test_variables_for_the_compiler_do_nothing(name):
    """Before version 1.0 they decided if an import compiled the library. Now no import does this."""
    environment = dict(os.environ, PYTHONPATH=SOURCE)
    environment[name] = "1"
    code = "import phaseshifts.settings as s; from phaseshifts.lib import libphsh; print(s.COMPILE_MISSING)"
    assert subprocess.check_output([sys.executable, "-c", code], env=environment).split() == [b"False"]
    assert settings.COMPILE_MISSING is False


def test_variable_for_all_atoms(tmp_path):
    """PHASESHIFTS_RUN_FULL_ATORB=1 calculated the atoms with EEASiSSS. Now the module says why it does not."""
    environment = dict(
        os.environ, PYTHONPATH=SOURCE, ATLIB=str(tmp_path), HOME=str(tmp_path), USERPROFILE=str(tmp_path)
    )
    environment.pop("PHASESHIFTS_RUN_FULL_ATORB", None)
    command = [sys.executable, "-m", "phaseshifts.atorb"]
    (tmp_path / "atlib").mkdir()
    output = subprocess.check_output(command, env=environment, stderr=subprocess.STDOUT)
    assert b"Set PHASESHIFTS_RUN_FULL_ATORB=1" in output
    environment["PHASESHIFTS_RUN_FULL_ATORB"] = "1"
    result = subprocess.run(command, check=False, env=environment, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    assert result.returncode == 1
    assert b"is not offered since version 1.0" in result.stdout


# ---------------------------------------------------------------------------------------------------------------------
# scripts of the old documentation, as they were


def test_script_of_the_readme(work):
    """The first lines for a new user in the README of version 0.1.9. tests/test_readme.py has the ones of today."""
    bulk_file, slab_file = "bulk.i", "slab.i"
    names = {"bulk_file": bulk_file, "slab_file": slab_file}
    lines = io.StringIO(
        ">>> from phaseshifts.phsh import Wrapper as phsh\n>>> phsh.autogen_from_input(bulk_file, slab_file)\n"
    )
    for line in lines:
        exec(line.replace(">>> ", ""), names)


def test_scripts_with_the_library(work, programs):
    """The introduction to the library: its five functions with the names of the files."""
    from phaseshifts.lib import libphsh  # compiled FORTRAN .pyd or .so using f2py

    shutil.copy(os.path.join(RE_DIR, "atorb_Re"), "atorb_Re")
    assert libphsh.hartfock("atorb_Re") == 0
    with open("atomic.i", "w") as handle, open("at_Re.i") as density:
        handle.write(density.read() * 2)
    zero = libphsh.cavpot("", 0, "atomic.i", "bulk.i", "bulk.d", "bulk.o", "bulk.txt")
    if programs is bvh:  # an independent sum over all atoms. The recorded result is for the density in atomic_Re.i
        assert zero == pytest.approx(-1.4879, abs=1e-3)
    assert float(open("bulk.o").read()) == pytest.approx(zero, abs=1e-6)
    libphsh.cavpot(str(zero), 1, "atomic.i", "slab.i", "mufftin.d", "slab.o", "slab.txt")
    libphsh.phsh_rel("mufftin.d", "phasout", "dataph.d", "inpdat")
    assert "RELATIVISTIC PHASE SHIFTS" in open("phasout").readline()


@pytest.mark.parametrize(
    "arguments",
    [
        ["-m", "phaseshifts", "--help"],
        ["-m", "phaseshifts", "phsh", "--help"],
        ["-m", "phaseshifts.cli", "--help"],
        ["-m", "phaseshifts.phsh", "--help"],
        ["-m", "phaseshifts", "atorb", "--output-dir", "./atorb_lib", "--rel", "--ngrid", "2000", "--method", "HF"],
        ["-m", "phaseshifts.phshift2007", "--help"],
        ["-c", "import phaseshifts; print('Success!')"],
    ],
)
def test_commands_of_the_documentation(tmp_path, arguments):
    """README, docs/running.rst, docs/installing_phaseshifts.rst and the tutorial notebook."""
    environment = dict(os.environ, PYTHONPATH=SOURCE)
    result = subprocess.run(
        [sys.executable] + arguments, check=False, cwd=str(tmp_path), env=environment, capture_output=True
    )
    assert result.returncode == 0, result.stderr.decode()
    assert len(result.stdout) > 5


def test_search_with_cleed(work, monkeypatch):
    """docs/scripts.rst, CLEED compatibility: without -b the bulk file has the name of the slab file with .bul."""
    folder = os.path.join(SOURCE, "phaseshifts", "examples", "CLEED", "nicu")
    for name in ("Ni111_Cu.bul", "Ni111_Cu.inp"):
        shutil.copy(os.path.join(folder, name), name)
    (work / "phases").mkdir()
    monkeypatch.setenv("CLEED_PHASE", str(work / "phases"))

    assert not run(monkeypatch, "-i", "Ni111_Cu.inp", "-t", ".", "-g", "-r", "20", "60", "20")

    assert len(files(work / "phases")) >= 2


@pytest.mark.parametrize("live", [False, pytest.param(True, marks=pytest.mark.needs_programs)])
def test_code_of_the_tutorial_notebook(tmp_path, monkeypatch, live):
    """The code cells of tutorial.ipynb, with the recorded results as on Binder and with the programs."""
    path, recording = [os.path.join(SOURCE, *name.split("/")) for name in ("tutorial.ipynb", RECORDING)]
    if not os.path.isfile(path):
        pytest.skip("the notebook is only in the source")
    with open(path, encoding="utf-8") as handle:
        cells = [cell for cell in json.load(handle)["cells"] if cell["cell_type"] == "code"]
    shown = []
    page = types.SimpleNamespace(FileLink=str, Markdown=str, display=shown.append)  # also without IPython
    monkeypatch.setitem(sys.modules, "IPython.display", page)
    for name in [name for name in os.environ if name.startswith("BINDER_")]:
        monkeypatch.delenv(name)
    if not live:
        monkeypatch.setenv("BINDER_SERVICE_HOST", "x")
    (tmp_path / RECORDING).parent.mkdir(parents=True)
    shutil.copy(recording, str(tmp_path / RECORDING))
    monkeypatch.chdir(tmp_path)

    names = {}
    exec("\n".join("".join(cell["source"]) for cell in cells), names)

    assert names["live"] is live and len(shown) == 2
    found, expected = [
        [[float(number) for number in re.findall(r"-?\d+\.\d+", line)] for line in text.splitlines()[1:]]
        for text in (names["output"].read_text(), (tmp_path / RECORDING).read_text())
    ]
    assert [len(row) for row in found] == [1, 9] * 57
    for row, other in zip(found, expected):
        assert all(abs((x - y + math.pi / 2) % math.pi - math.pi / 2) < 2e-3 for x, y in zip(row, other))
    names["run"].cleanup()
    assert files("build") == [] and set(files()) <= {"atorb_Al.txt", "build", "docs"}


@pytest.mark.parametrize(
    "arguments, status", [(["--version"], 0), (["-b"], 2), (["-b", "missing.bul", "-s", "missing.inp"], 2)]
)
def test_the_status_of_the_command_stays_with_the_profile(tmp_path, arguments, status):
    """A wrong option or a missing file was a success with PHASESHIFTS_PROFILE=1."""
    for profile in ("0", "1"):
        environment = dict(os.environ, PYTHONPATH=SOURCE, PHASESHIFTS_PROFILE=profile)
        command = [sys.executable, "-m", "phaseshifts.phsh"] + arguments
        result = subprocess.run(command, cwd=str(tmp_path), env=environment, capture_output=True, check=False)
        assert result.returncode == status, result.stderr.decode()
    assert "function calls" in (tmp_path / "profile_stats.txt").read_text()
    assert (tmp_path / "wrapper_profile.txt").stat().st_size > 1000
