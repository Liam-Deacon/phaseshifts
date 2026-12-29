"""The code in the README and in docs/included/about_the_code.rst runs as it is written, in an empty folder."""

import doctest
import glob
import os
import re
import shlex
import subprocess
import sys
import warnings

import numpy as np
import pytest

import phaseshifts
from phaseshifts.bvh.crystal import Crystal
from phaseshifts.model import check_cluster_file

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FOLDER = os.path.join(os.path.dirname(os.path.abspath(phaseshifts.__file__)), "examples", "input_files")
FILES = ["README.md", os.path.join("docs", "included", "about_the_code.rst")]


@pytest.fixture
def library():
    """Skip a test without the library, which the package needs since version 2.0."""
    pytest.importorskip("phaseshifts_core", reason="the library phaseshifts-core is not installed")


def blocks(filename):
    """Return the (language, text) of the code in the section about the code."""
    with open(os.path.join(ROOT, filename), encoding="utf-8") as handle:
        text = handle.read()
    if filename.endswith(".md"):
        section = text.split("\n## About the code\n")[1].split("\n## ")[0]
        return re.findall(r"^```(\w+)\n(.*?)^```$", section, re.MULTILINE | re.DOTALL)
    found = re.findall(r"^\.\. code-block:: (\w+)\n\n((?:   .*\n|\n)+)", text, re.MULTILINE)
    return [(language, re.sub(r"(?m)^   ", "", code).strip() + "\n") for language, code in found]


def run(command, folder):
    """Start a command and return what it writes."""
    environment = {name: value for name, value in os.environ.items() if name != "CLEED_PHASE"}
    environment["PYTHONPATH"] = os.pathsep.join([os.path.dirname(phaseshifts.__path__[0])] + sys.path)
    start = {"python": [sys.executable], "phsh": [sys.executable, "-m", "phaseshifts.phsh"]}[command[0]]
    result = subprocess.run(
        start + command[1:], check=False, cwd=folder, env=environment, capture_output=True, text=True,
    )  # fmt: skip
    assert result.returncode == 0, result.stderr
    return result.stdout


def run_block(language, code, folder):
    """Run the code, and return the folder behind it and the last text on the screen."""
    if language == "python":
        return folder, run(["python", "-c", code], folder)
    text = ""
    for line in code.splitlines():
        command = shlex.split(line, comments=True)
        if command[:1] == ["cd"]:
            folder = os.path.join(folder, command[1])
        elif command:
            text = run(command, folder)
    return folder, text


@pytest.mark.parametrize("filename", FILES)
def test_examples_are_in_the_package(filename, tmp_path):
    """The names in the text are files which are there after the first command. This needs no library."""
    (shell, commands), (language, code) = blocks(filename)
    assert (shell, language) == ("bash", "python")
    copy, change = commands.splitlines()[:2]
    folder, _ = run_block("bash", copy + "\n" + change, str(tmp_path))
    names = set(re.findall(r"cluster_\w+\.i", commands + code))
    assert names == {"cluster_W.i", "cluster_W_slab.i"}
    assert all(os.path.isfile(os.path.join(folder, name)) for name in names)
    assert len(os.listdir(folder)) == len(os.listdir(FOLDER))


@pytest.mark.usefixtures("library")
@pytest.mark.parametrize("filename", FILES)
def test_code_gives_the_results_in_the_text(filename, tmp_path):
    (_, commands), (_, code) = blocks(filename)
    folder, _ = run_block("bash", commands, str(tmp_path))
    results = [os.path.join(folder, name) for name in ("A1.phs", "A2.phs")]
    texts = []
    for name in results:
        with open(name) as handle:
            texts.append(handle.read())
        assert "neng lmax" in texts[-1].splitlines()[0]
        os.remove(name)
    _, text = run_block("python", code, folder)
    assert all(os.path.basename(name) in text.splitlines()[-1] for name in results)
    for name, old in zip(results, texts):
        with open(name) as handle:
            assert handle.read().splitlines()[1:] == old.splitlines()[1:]


@pytest.mark.parametrize(
    "backend, highest_l",
    [("core", "15"), pytest.param("bvh", "10", marks=pytest.mark.needs_programs)],
)
@pytest.mark.parametrize("filename", ["README.md", os.path.join("docs", "running.rst")])
def test_first_calculation(request, filename, backend, highest_l, tmp_path):
    """The first example, nickel with a layer of copper, gives the files and the numbers in the text.

    The text has it without --backend. The page also says what the older programs give.
    """
    if backend == "core":
        request.getfixturevalue("library")
    with open(os.path.join(ROOT, filename), encoding="utf-8") as handle:
        lines = [line.strip() for line in handle]
    first = next(number for number, line in enumerate(lines) if line.startswith('python -c "import shutil'))
    commands = "\n".join(lines[first : first + 3])
    assert "\nphsh -b " in commands
    if backend != "core":
        commands = commands.replace("\nphsh -b ", "\nphsh --backend %s -b " % backend)
    folder, text = run_block("bash", commands, str(tmp_path))
    assert text.startswith("Backend: %s, " % backend)
    for name in ("Ni_metal.phs", "Cu_top.phs"):
        with open(os.path.join(folder, name)) as handle:
            result = handle.read().splitlines()
        assert result[0].split()[:2] == ["117", highest_l] and len(result) == 1 + 2 * 117


@pytest.mark.usefixtures("library")
def test_lines_with_an_answer():
    """The lines with >>> in the README."""
    with open(os.path.join(ROOT, "README.md"), encoding="utf-8") as handle:
        code = "\n".join(re.findall(r"^```python\n(>>>.*?)^```$", handle.read(), re.MULTILINE | re.DOTALL))
    failed, number = doctest.DocTestRunner().run(doctest.DocTestParser().get_doctest(code, {}, "README", None, 0))
    assert number > 0 and failed == 0


@pytest.mark.parametrize("name", sorted(name for name in os.listdir(FOLDER) if name.startswith("cluster")))
def test_spheres_of_the_examples_do_not_overlap(name):
    """Seven examples with gold had two atoms of the second layer on wrong sites, 1.67 Angstroms from the next."""
    with warnings.catch_warnings(record=True) as found:
        warnings.simplefilter("always")
        check_cluster_file(os.path.join(FOLDER, name))
    assert [str(warning.message) for warning in found] == []


@pytest.mark.parametrize(
    "name", ["cluster_Au.i", "cluster_Au_2.2.i", "cluster_Ni.i", "cluster_W.i", "cluster_Re_bulk.i"]
)
def test_layers_of_the_bulk_examples_have_equal_distances(name):
    """The layers of Re were 0.8072 and 0.7973 apart in units of a. The crystal is hcp with c = 1.6144 a."""
    crystal = Crystal(open(os.path.join(FOLDER, name)).read())
    heights = sorted(crystal.sites[:, 2])
    gaps = np.diff(heights + [heights[0] + crystal.axes[2, 2]])
    assert len(gaps) > 1 and np.ptp(gaps) < 2.1e-4, gaps  # the file has four decimals


def test_commands_for_the_installation_have_the_version():
    """With "phaseshifts>=1.0" pip keeps version 1.0.0, which has the fault of open shells.

    The notebooks and the page about version 1 use only the programs of Barbieri and Van Hove, so 1.0.1 is enough there.
    """
    names = glob.glob(os.path.join(ROOT, "docs", "**", "*.rst"), recursive=True)
    names += glob.glob(os.path.join(ROOT, "notebooks", "*.ipynb")) + [os.path.join(ROOT, "tutorial.ipynb")]
    found = []
    for name in names + [os.path.join(ROOT, "README.md")]:
        oldest = ">=1.0.1" if name.endswith((".ipynb", "changes_in_version_1.rst")) else ">=2.0"
        with open(name, encoding="utf-8") as handle:
            texts = re.findall(r'(?:install|--from)\b[^\n"]*"(phaseshifts\b(?!-core)[^"\\]*)', handle.read())
        assert [text for text in texts if not text.endswith(oldest)] == [], name
        found += texts
    assert len(found) > 20
