import hashlib
import os
import re
import zipfile

import pytest

import phaseshifts.phshift2007 as phshift2007
from phaseshifts import bvh
from phaseshifts.bvh import corrections

PROGRAMS = [
    name + (".exe" if os.name == "nt" else "") for name in ("phsh0", "phsh1", "phsh2cav", "phsh2rel", "phsh2wil")
]


@pytest.mark.needs_programs
def test_e2e(tmp_path):
    """The action "all" gives the same files as before version 1.0, from the installation of the user."""
    phshift2007.do_action("all", str(tmp_path))

    files = os.listdir(str(tmp_path))
    assert "phshift2007.zip" in files
    assert {"psprog.ab3", "psprog.ab4", "phsh0.for", "phsh1.for", "phsh2cav.for", "phsh2rel.for", "phsh2wil.for"} <= {
        name.lower() for name in files
    }
    assert set(PROGRAMS) <= set(files)
    assert all(os.access(str(tmp_path / name), os.X_OK) for name in PROGRAMS)


@pytest.fixture
def installation(tmp_path, monkeypatch):
    """An installation with own small files."""
    folder = tmp_path / "installation"
    folder.mkdir()
    with zipfile.ZipFile(str(folder / "phshift2007.zip"), "w") as archive:
        archive.writestr("read.me", "own text")
    for name in PROGRAMS:
        (folder / name).write_text(name)
    record = {"folder": str(folder), "corrections": corrections.NAMES}
    monkeypatch.setattr(bvh, "installed", lambda: record)
    monkeypatch.setattr(bvh.programs, "require", lambda: record)
    monkeypatch.chdir(tmp_path)
    return folder


def test_archive_and_programs_are_from_the_installation(installation, tmp_path):
    """No function downloads or compiles anything itself."""
    assert phshift2007.download_phshift2007("new/folder") == os.path.join("new/folder", "phshift2007.zip")
    phshift2007.compile_phshift2007("new/folder")

    files = tmp_path / "new" / "folder"
    assert (files / "phshift2007.zip").read_bytes() == (installation / "phshift2007.zip").read_bytes()
    assert sorted(os.listdir(str(files))) == PROGRAMS + ["phshift2007.zip"]


def test_the_corrections_which_the_programs_do_not_have_are_named(installation, tmp_path, capsys):
    """The text said that the programs have the corrections of this package. Most of them are in phaseshifts.bvh."""
    missing = "density cell muffin-tin-zero madelung sphere-radius radius-on-mesh long-tables mixing".split()
    for correction in corrections.CORRECTIONS:
        if correction.name != "sphere-radius":  # only a part of it is in the program
            assert (correction.name in missing) == (correction.default and not correction.edits)
    phshift2007.compile_phshift2007(str(tmp_path))
    texts = [capsys.readouterr().out]
    with open(os.path.join(os.path.dirname(__file__), "..", "docs", "phshift2007.rst")) as handle:
        texts.append(handle.read().split("not have")[1])
    for text in texts:
        assert all(name in text for name in missing)
    assert "open-shells" not in texts[0]


def test_edited_files_in_the_folder_stay(installation, tmp_path, monkeypatch):
    """The folder is the current one if no other is given. An edited Fortran file there was replaced."""
    with open(str(installation / "phshift2007.zip"), "rb") as handle:
        monkeypatch.setattr(phshift2007, "PHSHIFT2007_SHA256", hashlib.sha256(handle.read()).hexdigest())
    lines = ["1", "2", "3", "C***", "C  program A.FOR", "one", "C***", "C  program B.FOR", "two"]
    for ending in ("3", "4"):
        (tmp_path / ("psprog.ab" + ending)).write_text("\n".join(lines) + "\n")

    def names():
        return sorted(name for name in os.listdir(".") if os.path.isfile(name))

    for action, name in (("download", "phshift2007.zip"), ("unzip", "read.me"), ("extract", "b.for")):
        before = names()
        (tmp_path / name).write_text("mine")
        with pytest.raises(FileExistsError, match="%s' is there with another content" % re.escape(name)):
            phshift2007.do_action(action, ".")
        assert (tmp_path / name).read_text() == "mine" and names() == sorted(before + [name])
        os.remove(str(tmp_path / name))
        for _ in range(2):  # the same content is no error
            phshift2007.do_action(action, ".")
    (tmp_path / PROGRAMS[2]).write_text("mine")
    with pytest.raises(FileExistsError, match=PROGRAMS[2]):
        phshift2007.do_action("compile", ".")
    assert (tmp_path / PROGRAMS[2]).read_text() == "mine" and PROGRAMS[0] not in names()


def test_only_the_official_archive_is_unpacked(installation, tmp_path):
    """An archive of another version, or a changed one, would give programs which nobody checked."""
    phshift2007.download_phshift2007()
    with pytest.raises(ValueError, match="is not the official archive"):
        phshift2007.do_action("unzip")
    assert not (tmp_path / "read.me").exists()


def test_programs_of_an_archive_are_split(tmp_path):
    """Each program begins one line before its name. The file here has no text of the package."""
    lines = ["1", "2", "3", "C***", "C  program A.FOR", "one", "C***", "C  program B.FOR", "two"]
    (tmp_path / "own.ab3").write_text("\n".join(lines) + "\n")

    phshift2007._extract_fortran_programs_from_ab_file(str(tmp_path / "own.ab3"))

    assert (tmp_path / "a.for").read_text() == "C***\nC  program A.FOR\none\n"
    assert (tmp_path / "b.for").read_text() == "C***\nC  program B.FOR\ntwo\n"


def test_without_the_programs_the_fetch_asks(tmp_path, monkeypatch, capsys):
    """The module starts the fetch. If nobody can answer, the command ends with the text of its error."""

    def fetch():
        raise RuntimeError("nobody is here, type: phaseshifts fetch-bvh --yes")

    monkeypatch.setattr(bvh, "installed", lambda: None)
    monkeypatch.setattr(bvh, "fetch", fetch)
    for action in ("all", "download", "compile"):
        with pytest.raises(SystemExit) as error:
            phshift2007.main(["phshift2007", "--action", action, "--output-dirpath", str(tmp_path)])
        assert str(error.value) == "nobody is here, type: phaseshifts fetch-bvh --yes"
    assert os.listdir(str(tmp_path)) == []
