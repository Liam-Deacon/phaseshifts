"""``pip install phaseshifts`` and the first calculation need no compiler, no network and none of the older programs.

The environment variable PHASESHIFTS_TEST_WHEELS names a folder with the wheels of phaseshifts, phaseshifts-core and
NumPy for this Python. The CI makes it. Without it only the condition of the dependency is checked.
"""

import os
import shutil
import subprocess
import sys

import pytest

import phaseshifts

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
WHEELS = os.environ.get("PHASESHIFTS_TEST_WHEELS")
EXAMPLE = os.path.join(os.path.dirname(os.path.abspath(phaseshifts.__file__)), "examples", "CLEED", "nicu")
COMMAND = ["-b", "Ni111_Cu.bul", "-s", "Ni111_Cu.inp", "-f", "cleed"]
# Python runs this file at each start in the new environment
REFUSE = """
import socket, subprocess

def refuse(*args, **kwargs):
    raise SystemExit("this wants to use the network or another program: %r" % (args[-1],))

socket.socket.connect = subprocess.Popen.__init__ = refuse
"""

needs_wheels = pytest.mark.skipif(not WHEELS, reason="PHASESHIFTS_TEST_WHEELS does not name a folder with wheels")


class Environment:
    """A new environment for Python, in which nothing is installed."""

    def __init__(self, folder):
        self.programs = str(folder / "env" / ("Scripts" if os.name == "nt" else "bin"))
        self.work = folder / "work"
        shutil.copytree(EXAMPLE, str(self.work))
        subprocess.run([sys.executable, "-m", "venv", str(folder / "env")], check=True)
        # nothing of this computer: no compiler in the path, no other packages, no programs of Barbieri and Van Hove
        self.variables = {"PATH": self.programs, "HOME": str(folder), "USERPROFILE": str(folder)}
        self.variables.update((name, os.environ[name]) for name in ("SYSTEMROOT", "TEMP") if name in os.environ)

    def run(self, program, *arguments):
        """Start a program of the environment in the folder with the example."""
        command = [shutil.which(program, path=self.programs), *arguments]
        return subprocess.run(
            command, cwd=str(self.work), env=self.variables, capture_output=True, text=True, check=False
        )

    def install(self, *arguments):
        """Install from the folder with the wheels only."""
        result = self.run("python", "-m", "pip", "install", "--no-index", "--find-links", WHEELS, *arguments)
        assert result.returncode == 0, result.stdout + result.stderr
        packages = self.run("python", "-c", "import sysconfig; print(sysconfig.get_path('purelib'))").stdout.strip()
        with open(os.path.join(packages, "sitecustomize.py"), "w") as handle:
            handle.write(REFUSE)


@needs_wheels
def test_first_calculation_after_the_installation(tmp_path):
    environment = Environment(tmp_path)
    environment.install("phaseshifts")

    result = environment.run("phsh", *COMMAND)

    assert result.returncode == 0, result.stderr
    assert result.stdout.startswith("Backend: core, the library phaseshifts_core 2.")
    for name in ("Cu_top.phs", "Ni_metal.phs"):
        lines = (environment.work / name).read_text().splitlines()
        assert lines[0].split()[:2] == ["117", "15"] and len(lines) == 1 + 2 * 117


@needs_wheels
def test_installation_without_the_library(tmp_path):
    """As on a system for which there is no wheel. The package works, and the command says what is missing."""
    environment = Environment(tmp_path)
    environment.install("--no-deps", "phaseshifts", "numpy")
    before = sorted(os.listdir(str(environment.work)))

    assert environment.run("phsh", "--version").returncode == 0
    for options, text in (([], "phaseshifts_core is not installed"), (["--backend", "bvh"], "phaseshifts fetch-bvh")):
        result = environment.run("phsh", *options, *COMMAND)
        assert result.returncode == 2 and text in result.stderr, result.stderr
    assert sorted(os.listdir(str(environment.work))) == before


@pytest.mark.parametrize(
    "system, machine, implementation, needed",
    [
        ("linux", "x86_64", "CPython", True),
        ("linux", "aarch64", "CPython", True),
        ("darwin", "x86_64", "CPython", True),
        ("darwin", "arm64", "CPython", True),
        ("win32", "AMD64", "CPython", True),
        ("win32", "ARM64", "CPython", True),
        ("win32", "x86", "CPython", False),
        ("linux", "i686", "CPython", False),
        ("linux", "armv7l", "CPython", False),
        ("linux", "riscv64", "CPython", False),
        ("freebsd14", "amd64", "CPython", False),
        ("emscripten", "wasm32", "CPython", False),
        ("linux", "x86_64", "PyPy", False),
    ],
)
def test_systems_of_the_library(system, machine, implementation, needed):
    """pip needs a wheel of the library where this is True. Otherwise the package would not install there."""
    settings = os.path.join(ROOT, "pyproject.toml")
    if not os.path.isfile(settings):
        pytest.skip("this test needs the repository or the source archive")
    tomllib = pytest.importorskip("tomllib", reason="tomllib is new in Python 3.11")
    requirements = pytest.importorskip("packaging.requirements")
    with open(settings, "rb") as handle:
        texts = tomllib.load(handle)["project"]["dependencies"]
    (library,) = [text for text in map(requirements.Requirement, texts) if text.name == "phaseshifts-core"]
    names = {"sys_platform": system, "platform_machine": machine, "platform_python_implementation": implementation}
    assert library.marker.evaluate(names) is needed
