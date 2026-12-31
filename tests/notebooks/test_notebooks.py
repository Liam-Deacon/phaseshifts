"""Run the notebooks from the first to the last cell.

The programs which the notebooks explain are not part of this repository. So these tests have some switches:

    PHASESHIFTS_TEST_ARCHIVE      path of phshift2007.zip, which you fetched from the page of its authors
    VIPERLEED, VIPERLEED_TENSORLEED  the command viperleed and the folder of its compiled Fortran part
    PHASESHIFTS_EEASISSS_FILE     the supplement with EEASiSSS of 2021, which you saved. It also needs
                                  PHASESHIFTS_BVH_DIR
    PHASESHIFTS_TEST_REQUIRE      if set, a test which cannot run is an error and is not skipped

Nothing is fetched from the internet.
"""

import hashlib
import http.server
import importlib.util
import json
import os
import pathlib
import re
import shutil
import sys
import threading
import urllib.parse
import urllib.request
import zipfile

import pytest

ROOT = pathlib.Path(__file__).resolve().parents[2]
FOLDER = ROOT / "notebooks"
FIRST, SECOND = "original_programs.ipynb", "eeasisss_with_viperleed.ipynb"
sys.path.insert(0, str(FOLDER))
import phase_table as pt  # noqa: E402


def missing(reason):
    if os.environ.get("PHASESHIFTS_TEST_REQUIRE"):
        pytest.fail(reason)
    pytest.skip(reason)


try:
    import matplotlib  # noqa: F401
    import nbclient
    import nbformat
except ImportError as error:
    nbclient = nbformat = None
    WHY = "the notebooks need nbclient, ipykernel and Matplotlib: %s" % error


def run(name, folder, monkeypatch, changes=(), compiler=True, viperleed=False, **environment):
    """Run a notebook with a folder of its own for all files. Returns the text of all outputs."""
    if nbclient is None:
        missing(WHY)
    for variable in list(os.environ):
        if variable.startswith(("BINDER_", "COLAB_")) or variable == "VIPERLEED_TENSORLEED":
            monkeypatch.delenv(variable)
    empty = folder / "empty"
    empty.mkdir(exist_ok=True)
    if not compiler:
        monkeypatch.setenv("FC", str(empty / "gfortran"))
    if not viperleed:  # hide a command which happens to be installed
        found = os.environ["PATH"].split(os.pathsep)
        monkeypatch.setenv("PATH", os.pathsep.join(p for p in found if not shutil.which("viperleed", path=p)))
    for variable in ("http_proxy", "https_proxy", "HTTP_PROXY", "HTTPS_PROXY"):
        monkeypatch.setenv(variable, "http://127.0.0.1:9")  # no way to the internet
    monkeypatch.setenv("PHASESHIFTS_NOTEBOOK_DIR", str(folder / "work"))
    monkeypatch.setenv("PHASESHIFTS_EEASISSS_DIR", str(folder / "eeasisss"))  # not the program of the user
    if name == FIRST:  # not the programs of the user, only with the argument PHASESHIFTS_BVH_DIR
        monkeypatch.setenv("PHASESHIFTS_BVH_DIR", str(empty))
    monkeypatch.setenv("PYTHONPATH", str(ROOT))
    for variable in ("IPYTHONDIR", "JUPYTER_CONFIG_DIR", "MPLCONFIGDIR"):
        monkeypatch.setenv(variable, str(folder / "settings"))
    monkeypatch.setenv("PYTHONDONTWRITEBYTECODE", "1")
    for variable, value in environment.items():
        monkeypatch.setenv(variable, value)
    notebook = nbformat.read(str(FOLDER / name), 4)
    for old, new in changes:
        cells = [cell for cell in notebook.cells if cell.cell_type == "code" and old in cell.source.splitlines()]
        assert len(cells) == 1, old
        cells[0].source = cells[0].source.replace(old, new)
    before = {path: path.stat().st_mtime_ns for path in FOLDER.rglob("*") if path.is_file()}
    client = nbclient.NotebookClient(
        notebook, timeout=300, kernel_name="python3", resources={"metadata": {"path": str(FOLDER)}}
    )
    client.execute()
    assert before == {path: path.stat().st_mtime_ns for path in FOLDER.rglob("*") if path.is_file()}
    return outputs(notebook)


def outputs(notebook):
    parts = []
    for cell in notebook["cells"]:
        for output in cell.get("outputs", ()):
            assert output["output_type"] != "error"
            text = (
                output.get("text")
                or output.get("data", {}).get("text/markdown")
                or output.get("data", {}).get("text/plain")
            )
            parts.append("".join(text or ""))
    return "\n".join(parts)


def files(folder):
    return sorted(path.relative_to(folder).as_posix() for path in folder.rglob("*") if path.is_file())


def largest_difference(folder, name):
    pairs = list(zip(pt.read_table(str(folder / name)), pt.read_table(str(FOLDER / "data" / name))))
    assert pairs and all(a[:5] == b[:5] or a.program == b.program and a.element == b.element for a, b in pairs)
    return max(abs(pt.wrap(a.phase - b.phase)).max() for a, b in pairs)


def test_first_notebook_without_agreement_fetches_nothing(tmp_path, monkeypatch):
    text = run(FIRST, tmp_path, monkeypatch)
    assert "Nothing is fetched." in text and "Recorded results are used from here on." in text
    assert files(tmp_path / "work") == ["results/Ni.phs", "results/Ni_surface.phs", "results/O_on_Ni.phs"]


@pytest.mark.parametrize("variable", ["BINDER_SERVICE_HOST", "COLAB_RELEASE_TAG"])
def test_first_notebook_never_builds_on_a_shared_service(tmp_path, monkeypatch, variable):
    agreed = [("I_ACCEPT_THE_TERMS = False", "I_ACCEPT_THE_TERMS = True")]
    text = run(FIRST, tmp_path, monkeypatch, agreed, **{variable: "x"})
    assert "shared service" in text and "Recorded results are used from here on." in text
    assert not (tmp_path / "work" / "original_programs").exists()


def test_first_notebook_needs_a_compiler(tmp_path, monkeypatch):
    assert "There is no gfortran" in run(FIRST, tmp_path, monkeypatch, compiler=False)
    agreed = [("I_ACCEPT_THE_TERMS = False", "I_ACCEPT_THE_TERMS = True")]
    with pytest.raises(nbclient.exceptions.CellExecutionError, match="install a Fortran compiler first"):
        run(FIRST, tmp_path, monkeypatch, agreed, compiler=False)


def test_first_notebook_refuses_another_archive(tmp_path, monkeypatch):
    if nbclient is None or not shutil.which("gfortran"):
        missing("there is no gfortran, or no nbclient")
    wrong = tmp_path / "phshift2007.zip"
    with zipfile.ZipFile(str(wrong), "w") as archive:
        archive.writestr("psprog.ab3", "c  program phsh0.for\n      end\n")
    changes = [
        ("I_ACCEPT_THE_TERMS = False", "I_ACCEPT_THE_TERMS = True"),
        ("ARCHIVE = None", "ARCHIVE = %r" % str(wrong)),
    ]
    with pytest.raises(nbclient.exceptions.CellExecutionError, match="not the archive which we know"):
        run(FIRST, tmp_path, monkeypatch, changes)
    assert not (tmp_path / "work").exists()


def test_first_notebook_asks_no_other_page(tmp_path):
    """The host was checked after the other page had answered."""
    asked = []

    class Pages(http.server.BaseHTTPRequestHandler):
        def do_GET(self):
            asked.append(self.path)
            self.send_response(302 if self.path == "/start" else 200)
            self.send_header("Location", "http://localhost:%i/other" % self.server.server_port)
            self.end_headers()

        def log_message(self, *args):
            pass

    server = http.server.HTTPServer(("127.0.0.1", 0), Pages)
    threading.Thread(target=server.serve_forever, daemon=True).start()
    cells = json.loads((FOLDER / FIRST).read_text(encoding="utf-8"))["cells"]
    code = ["".join(cell["source"]) for cell in cells if cell["cell_type"] == "code"]
    source = "\n".join(text for text in code if "def get_archive" in text)
    names = {"ARCHIVE": None, "urllib": urllib, "urlsplit": urllib.parse.urlsplit, "hashlib": hashlib}
    exec(source.split("def split_programs")[0], names)
    names["ADDRESS"] = "http://127.0.0.1:%i/start" % server.server_port
    try:
        with pytest.raises(RuntimeError, match="sends us to another place"):
            names["get_archive"]()
    finally:
        server.shutdown()
        server.server_close()
    assert asked == ["/start"]


def test_first_notebook_does_not_use_wrong_programs(tmp_path, monkeypatch):
    if nbclient is None:
        missing(WHY)
    archive = os.environ.get("PHASESHIFTS_TEST_ARCHIVE")
    if not archive or not shutil.which("gfortran"):
        missing("PHASESHIFTS_TEST_ARCHIVE is not set, or there is no gfortran")
    known = "HELIUM = 0.92727  # the mean radius of a helium atom in Bohr, a known value"
    changes = [("I_ACCEPT_THE_TERMS = False", "I_ACCEPT_THE_TERMS = True")]
    changes.append(("ARCHIVE = None", "ARCHIVE = %r" % archive))
    with pytest.raises(nbclient.exceptions.CellExecutionError, match="so they are not used"):
        run(FIRST, tmp_path, monkeypatch, changes + [(known, "HELIUM = 0.93")])
    assert not (tmp_path / "work" / "original_programs" / "bin").exists()
    assert os.name == "nt" or (tmp_path / "work" / "original_programs").stat().st_mode & 0o077 == 0


def test_first_notebook_with_the_programs(tmp_path, monkeypatch):
    archive = os.environ.get("PHASESHIFTS_TEST_ARCHIVE")
    if not archive or not shutil.which("gfortran"):
        missing("PHASESHIFTS_TEST_ARCHIVE is not set, or there is no gfortran")
    changes = [("I_ACCEPT_THE_TERMS = False", "I_ACCEPT_THE_TERMS = True")]
    changes.append(("ARCHIVE = None", "ARCHIVE = %r" % archive))
    text = run(FIRST, tmp_path, monkeypatch, changes)
    assert "The programs are ready." in text and "recorded" not in text
    for name in ("nickel", "oxygen_on_nickel", "sodium_on_nickel", "platinum"):
        assert largest_difference(tmp_path / "work" / "results", name + "_phases.csv") < 0.002
    # The second run uses the programs which are there, also without the agreement.
    assert "The programs are built already." in run(FIRST, tmp_path, monkeypatch)


@pytest.mark.needs_programs
def test_first_notebook_with_the_package(tmp_path, monkeypatch):
    """Section 8 does not need the programs of section 2. All four faults of the original programs are gone there."""
    text = run(FIRST, tmp_path, monkeypatch, PHASESHIFTS_BVH_DIR=os.environ["PHASESHIFTS_BVH_DIR"])
    assert "Recorded results are used from here on." in text and "The package calculates." in text
    assert largest_difference(tmp_path / "work" / "results", "library_phases.csv") < 0.002


def test_the_package_corrects_the_three_faults():
    text = outputs(json.loads((FOLDER / FIRST).read_text(encoding="utf-8")))
    rows = re.findall(r"^\| (Nickel|Sodium|Platinum)[^|]*\| ([\d.]+) \| ([\d.]+) \| ([\d.]+) \|$", text, re.M)
    assert [row[0] for row in rows] == ["Nickel", "Sodium", "Platinum"]
    assert all(float(row[2]) < 0.001 for row in rows) and all(float(row[1]) > 0.8 for row in rows[1:])


def test_second_notebook_without_viperleed(tmp_path, monkeypatch):
    text = run(SECOND, tmp_path, monkeypatch)
    assert "The notebook shows recorded results." in text
    assert "EEASiSSS of 2021 is not here. The notebook shows recorded results." in text
    assert files(tmp_path / "work") == [] and not (tmp_path / "eeasisss").exists()


def test_second_notebook_with_the_version_of_2021(tmp_path, monkeypatch):
    supplement = os.environ.get("PHASESHIFTS_EEASISSS_FILE")
    if not supplement or not os.environ.get("PHASESHIFTS_BVH_DIR") or not shutil.which("gfortran"):
        missing("PHASESHIFTS_EEASISSS_FILE or PHASESHIFTS_BVH_DIR is not set, or there is no gfortran")
    path = ('SUPPLEMENT = None  # for example "/Users/me/Downloads/supplement1.txt"', "SUPPLEMENT = %r" % supplement)
    agreed = ("I_AGREE = False", "I_AGREE = True")
    # without the agreement, and on a shared service, nothing is built
    assert "EEASiSSS of 2021 is not here" in run(SECOND, tmp_path, monkeypatch, [path])
    assert "EEASiSSS of 2021 is not here" in run(SECOND, tmp_path, monkeypatch, [path, agreed], COLAB_RELEASE_TAG="x")
    assert not (tmp_path / "eeasisss").exists()
    assert "Found EEASiSSS of 2021" in run(SECOND, tmp_path, monkeypatch, [path, agreed])
    assert largest_difference(tmp_path / "work" / "results", "eeasisss_2021_phases.csv") < 0.002


def test_second_notebook_with_viperleed(tmp_path, monkeypatch):
    command, folder = os.environ.get("VIPERLEED") or shutil.which("viperleed"), os.environ.get("VIPERLEED_TENSORLEED")
    if not command or not folder:
        missing("viperleed is not installed, or VIPERLEED_TENSORLEED is not set")
    changes = [('VIPERLEED = None  # for example "/Users/me/viperleed-env/bin/viperleed"', "VIPERLEED = %r" % command)]
    text = run(SECOND, tmp_path, monkeypatch, changes, viperleed=True, VIPERLEED_TENSORLEED=folder)
    assert "with EEASiSSS." in text
    assert text.count("shows recorded results.") == text.count("EEASiSSS of 2021 is not here.") == 1
    for name in ("nickel", "oxygen"):
        assert largest_difference(tmp_path / "work" / "results", "eeasisss_%s_phases.csv" % name) < 0.02


@pytest.mark.parametrize("name", [FIRST, SECOND])
def test_the_stored_notebook_is_clean(name):
    raw = (FOLDER / name).read_text(encoding="utf-8")
    notebook = json.loads(raw)
    text = outputs(notebook)
    code = [cell for cell in notebook["cells"] if cell["cell_type"] == "code"]
    assert [cell["execution_count"] for cell in code] == list(range(1, len(code) + 1)), "stored after one complete run"
    assert not re.search(r"/(?:Users|home|private|tmp|var)/|[A-Z]:\\\\", text), "no private path in the outputs"
    assert not [o for cell in code for o in cell["outputs"] if o.get("name") == "stderr"]
    settings = "".join(line for cell in code for line in cell["source"])
    for line in (
        ("I_ACCEPT_THE_TERMS = False", "ARCHIVE = None")
        if name == FIRST
        else ("VIPERLEED = None", "TENSORLEED = None", "SUPPLEMENT = None", "I_AGREE = False")
    ):
        assert line in settings
    for cell in notebook["cells"]:
        assert "\u2014" not in "".join(cell["source"])


# The names of the authors, and a reference to a paper.
CITATIONS = ["A. Barbieri and M. A. Van Hove", "K. Schwarz, Phys. Rev. B 5, 2466 (1972)"]


def words(text):
    return re.findall(r"\w+|[^\w\s]", text.lower())


def test_nothing_of_the_archive_is_in_the_notebooks():
    """No eight words or signs in a row are as in the programs or in their guide, except numbers and simple input."""
    archive = os.environ.get("PHASESHIFTS_TEST_ARCHIVE")
    if not archive:
        missing("PHASESHIFTS_TEST_ARCHIVE is not set")
    theirs = set()
    with zipfile.ZipFile(archive) as content:
        for item in content.namelist():
            found = words(content.read(item).decode("latin-1"))
            theirs.update(tuple(found[i : i + 8]) for i in range(len(found) - 7))
    ours = [
        FOLDER / "phase_table.py",
        FOLDER / "radial_dirac.py",
        FOLDER / FIRST,
        FOLDER / SECOND,
        *FOLDER.glob("data/*"),
    ]
    for path in ours:
        text = path.read_text(encoding="utf-8")
        if path.suffix == ".ipynb":
            notebook = json.loads(text)
            text = "\n".join("".join(cell["source"]) for cell in notebook["cells"]) + "\n" + outputs(notebook)
        for citation in CITATIONS:
            text = text.replace(citation, " ")
        found = words(text)
        same = {
            part
            for part in (tuple(found[i : i + 8]) for i in range(len(found) - 7))
            if part in theirs and sum(word.isalpha() and len(word) > 2 for word in part) >= 3
        }
        assert not same, "%s: %s" % (path.name, sorted(same)[:3])


# The lessons of the library, core/notebooks. The build of its guide runs each of them once.
LESSONS = ROOT / "core" / "notebooks"


def lesson_results(name, folder):
    """Run one lesson in a copy of its folders. Printed text and data of each cell, without warnings."""
    for part in ("notebooks", "tests/reference"):
        shutil.copytree(ROOT / "core" / part, folder / part)
    notebook = nbformat.read(str(folder / "notebooks" / name), 4)
    resources = {"metadata": {"path": str(folder / "notebooks")}}
    nbclient.NotebookClient(notebook, timeout=300, kernel_name="python3", resources=resources).execute()
    return [
        (
            "".join(o.text for o in cell.outputs if o.get("name") == "stdout"),
            [o.data for o in cell.outputs if o.output_type != "stream"],
        )
        for cell in notebook.cells
        if cell.cell_type == "code"
    ]


@pytest.mark.parametrize("name", ["4_surface_with_adsorbed_atom.ipynb", "5_can_I_trust_it.ipynb"])
def test_a_lesson_of_the_library_gives_the_same_twice(name, tmp_path, monkeypatch):
    if not LESSONS.is_dir():
        pytest.skip("core/notebooks is not in the source archive of this package")
    if nbclient is None or importlib.util.find_spec("phaseshifts_core") is None:
        missing("the lessons need nbclient, ipykernel and phaseshifts-core")
    monkeypatch.setenv("PHASESHIFTS_STATIC", "1")  # all choices of every menu are in the output
    for variable in ("IPYTHONDIR", "JUPYTER_CONFIG_DIR"):
        monkeypatch.setenv(variable, str(tmp_path / "settings"))
    monkeypatch.setenv("PYTHONDONTWRITEBYTECODE", "1")
    first, second = (lesson_results(name, tmp_path / run) for run in ("first", "second"))
    assert first == second
