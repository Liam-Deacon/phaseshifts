"""The check which looks for files and texts of the old programs in both archives."""

import importlib.util
import os
import tarfile
import zipfile

import pytest

from phaseshifts import bvh
from phaseshifts.bvh.programs import split_archive

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TOOL = os.path.join(ROOT, "tools", "check_archives.py")
TEXT = "the quick brown fox jumps over the lazy dog and then it sleeps for 7 hours under a green tree near water"

if not os.path.isfile(TOOL):
    pytest.skip("the folder tools is only in the repository", allow_module_level=True)

SPEC = importlib.util.spec_from_file_location("check_archives", TOOL)
tool = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(tool)


@pytest.fixture
def sums(tmp_path, monkeypatch):
    """The check sums of a text which is not one of the old programs."""
    monkeypatch.setattr(tool, "SUMS", str(tmp_path / "sums"))
    monkeypatch.setattr(tool.write_sums, "__defaults__", (str(tmp_path / "sums"),))
    monkeypatch.setattr(tool.read_sums, "__defaults__", (str(tmp_path / "sums"),))
    (tmp_path / "old.txt").write_text(TEXT)
    assert tool.main(["--add", str(tmp_path / "old.txt")]) == 0
    return tool.read_sums()


def make(tmp_path, name, files):
    path = str(tmp_path / name)
    if name.endswith(".whl"):
        with zipfile.ZipFile(path, "w") as archive:
            for key, content in files.items():
                archive.writestr(key, content)
        return path
    (tmp_path / "content").write_bytes(b"")
    with tarfile.open(path, "w:gz") as archive:
        for key, content in files.items():
            (tmp_path / "content").write_bytes(content.encode() if isinstance(content, str) else content)
            archive.add(str(tmp_path / "content"), key)
    return path


@pytest.mark.parametrize("name", ["a-1.0-py3-none-any.whl", "a-1.0.tar.gz"])
def test_archive_without_old_text(tmp_path, sums, name, capsys):
    path = make(
        tmp_path, name, {"a.py": "print('own text')\n" * 20, "a.png": b"\x89PNG\0", "a.i": "0.5 0.5 0.5 0.0 " * 9}
    )
    assert tool.check(path, sums) == []
    assert tool.main([path]) == 0
    assert "0 problems" in capsys.readouterr().out


@pytest.mark.parametrize("name", ["a-1.0-py3-none-any.whl", "a-1.0.tar.gz"])
@pytest.mark.parametrize(
    "file, content",
    [
        ("phaseshifts/lib/libphsh.f", "      end\n"),
        ("phaseshifts/lib/libphsh.cpython-312-darwin.so", "x"),
        ("programs/phshift2007.zip", "x"),
        ("programs/PSPROG.AB3", "x"),
        ("bin/phsh2rel", "x"),
        ("CMakeLists.txt", "x"),
        ("a.dat", b"\x7fELF\0\0"),
        ("a.png", b"\x7fELF\0\0"),
        ("a.py", "# own words\n# " + " ".join(TEXT.split()[4:15]) + "\n"),
        ("a.py", "C     " + "\nC     ".join(TEXT.upper().split()[7:18])),
    ],
)
def test_archive_with_an_old_file_or_text(tmp_path, sums, name, file, content):
    path = make(tmp_path, name, {"b.py": "print(1)\n", file: content})
    (problem,) = tool.check(path, sums)
    assert problem.startswith(file)
    assert tool.main([path]) == 1


def test_every_copy_of_eleven_words_is_found(sums):
    """This is so if no run repeats its words, like the words of this text."""
    words = TEXT.split()
    for start in range(len(words) - 10):
        found = [run for _, value, run in tool.runs(" ".join(words[start : start + 11])) if value in sums]
        assert found, start


def test_runs_which_do_not_count_do_not_hide_the_next_ones(tmp_path, sums):
    """The list had the runs 0, 4, 8. If these were numbers only, the runs between them were not in it."""
    (tmp_path / "line.txt").write_text("1 2 3 4 5 6 7 red yellow green 8 9")
    assert tool.main(["--add", str(tmp_path / "line.txt")]) == 0
    path = make(tmp_path, "a-1.0.tar.gz", {"a.txt": "1 2 3 4 5 6 7 red yellow green 8 9"})
    assert [index for index, _, _ in tool.runs((tmp_path / "line.txt").read_text())] == [2, 3, 4]
    assert tool.check(path, tool.read_sums())


def test_comparison_with_the_texts(tmp_path, sums, capsys):
    """With the texts at hand, one run of 8 words is enough. A zip file, a folder or a file can have them."""
    (tmp_path / "old").mkdir()
    with zipfile.ZipFile(str(tmp_path / "old" / "a.zip"), "w") as archive:
        archive.writestr("a.for", "C  " + TEXT + "\r\nC  A. Barbieri and M.A. Van Hove, private communication\r\n")
    words = TEXT.split()
    for start in range(len(words) - 7):
        path = make(tmp_path, "a-1.0.tar.gz", {"a.txt": " ".join(words[start : start + 8])})
        for old in (tmp_path / "old" / "a.zip", tmp_path / "old"):
            assert tool.main(["--texts", str(old), path]) == 1
    path = make(tmp_path, "a-1.0.tar.gz", {"a.txt": "A. Barbieri and M. A. Van Hove, private communication"})
    assert tool.main(["--texts", str(tmp_path / "old"), path]) == 0
    with pytest.raises(OSError):
        tool.main(["--texts", str(tmp_path / "missing"), path])


@pytest.mark.needs_programs
@pytest.mark.parametrize("folder", ["phaseshifts", "tests", "docs", "notebooks", "tools"])
def test_every_run_of_the_official_archive(folder):
    """The installation has the archive, so its texts can be compared completely."""
    archive = os.path.join(bvh.installed()["folder"], "phshift2007.zip")
    texts = tool.read_texts(archive)
    assert len(texts) > 20000
    with open(archive, "rb") as handle:
        programs = split_archive(handle.read())
    for name, number in (("phsh1.for", 242), ("phsh1.for", 23), ("phsh0.for", 617)):  # these copies were not found
        assert texts & set(tool.every_run(programs[name].split("\n")[number - 1])), (name, number)
    assert tool.check(os.path.join(ROOT, folder), set(), texts) == []


@pytest.mark.parametrize("line", ["GO TO 10 GO TO 20 GO TO", "1.5 2.5 3.5 4.5", "x = y + x + y + x + y + x + y"])
def test_comparison_with_the_texts_has_no_filter(tmp_path, sums, line):
    """A line which repeats its words was not found, and one with less than three different words."""
    (tmp_path / "old.for").write_text("      " + line + "\n")
    path = make(tmp_path, "a-1.0.tar.gz", {"a.txt": "own words, then " + line.lower()})
    assert tool.main([path]) == 0
    assert tool.main(["--texts", str(tmp_path / "old.for"), path]) == 1


@pytest.mark.parametrize("line", ["1 0 0 -0.5 1 2.00000000", "0.5000 0.8660 0.0000 0.0000 0.0000"])
def test_tables_which_must_be_equal_are_allowed(tmp_path, sums, line):
    (tmp_path / "old.i").write_text(line)
    path = make(tmp_path, "a-1.0.tar.gz", {"a.txt": line})
    assert tool.main(["--texts", str(tmp_path / "old.i"), path]) == 0


def test_archive_for_one_system_or_without_files(tmp_path, sums):
    path = make(tmp_path, "a-1.0-cp312-cp312-win_amd64.whl", {"a.py": "print(1)\n"})
    assert "pure Python" in tool.check(path, sums)[0]
    assert "is empty" in tool.check(make(tmp_path, "a-1.0.tar.gz", {}), sums)[0]


def test_source_archive_has_what_the_tests_need():
    """The notebooks were not in it, so three files of tests could not be loaded."""
    with open(os.path.join(ROOT, "pyproject.toml")) as handle:
        included = handle.read().split("[tool.hatch.build.targets.sdist]")[1].split("]")[0]
    for folder in ("phaseshifts", "tests", "tools", "docs", "notebooks"):
        assert '"/%s"' % folder in included


def test_own_text_is_allowed(tmp_path, sums):
    path = make(tmp_path, "a-1.0.tar.gz", {"a.txt": TEXT})
    assert tool.check(path, sums)
    (tmp_path / "own.txt").write_text(TEXT)
    assert tool.main(["--own", str(tmp_path / "own.txt")]) == 0
    assert tool.check(path, tool.read_sums()) == []


def test_built_documentation_is_only_checked_in_an_archive(tmp_path):
    """'make html' in docs made the check of the source fail. In an archive these files are still a problem."""
    (tmp_path / "docs" / "_build").mkdir(parents=True)
    (tmp_path / "docs" / "index.rst").write_text("own text")
    (tmp_path / "docs" / "_build" / "index.doctree").write_bytes(b"\0\1")
    assert tool.check(str(tmp_path / "docs"), set()) == []
    with zipfile.ZipFile(str(tmp_path / "a.whl"), "w") as archive:
        archive.write(str(tmp_path / "docs" / "_build" / "index.doctree"), "docs/_build/index.doctree")
    problems = tool.check(str(tmp_path / "a.whl"), set())
    assert [problem for problem in problems if "index.doctree: this binary file is not known" in problem]


@pytest.mark.parametrize("folder", ["phaseshifts", "tests", "docs"])
def test_files_of_this_repository(folder):
    """The same check for the source, with the check sums of the real texts. It needs no archive."""
    real = tool.read_sums(os.path.join(ROOT, "tools", "old_texts.sums"))
    assert len(real) > 20000
    assert tool.check(os.path.join(ROOT, folder), real) == []
