"""
From the supplement of the article to tested programs. The build is that of phaseshifts.bvh, which has its own tests.
Here are the parts which are different: the file comes from the user, and the texts name the right program.
"""

import io
import os
import re
import subprocess
import sys

import pytest

from phaseshifts import eeasisss
from phaseshifts.eeasisss import __main__ as command
from phaseshifts.eeasisss import corrections, programs, run, selftest


@pytest.fixture
def folder(tmp_path, monkeypatch):
    """The folder for the programs, which does not exist yet."""
    monkeypatch.setenv("PHASESHIFTS_EEASISSS_DIR", str(tmp_path / "home"))
    return tmp_path / "home"


def test_without_a_file_there_are_only_the_steps(folder, capsys):
    """The publisher does not allow programs to fetch the file. So nothing is fetched, and a script sees the status."""
    assert command.main(["fetch"]) == 1
    text = capsys.readouterr().out
    assert programs.ARCHIVE_URL in text and "phaseshifts fetch-eeasisss --from FILE" in text
    assert command.main(["fetch", "--yes"]) == 1
    assert eeasisss.fetch(show=lambda text: None) is None
    assert not folder.exists()


def test_command_of_the_package(folder):
    """phaseshifts fetch-eeasisss is the same as python -m phaseshifts.eeasisss fetch."""
    environment = dict(os.environ, PYTHONPATH=os.pathsep.join(sys.path))
    for line in (["phaseshifts", "fetch-eeasisss"], ["phaseshifts.eeasisss", "fetch"]):
        process = subprocess.run(
            [sys.executable, "-m"] + line,
            check=False,
            env=environment,
            stdin=subprocess.DEVNULL,
            stdout=subprocess.PIPE,
        )
        assert process.returncode == 1 and b"--from FILE" in process.stdout
    assert not folder.exists()


@pytest.mark.parametrize("content", [b"", b"program eeas\n", b"\xff" * 1000])
def test_another_file(folder, compiler, tmp_path, content):
    """The page has more than one file. The message says which one is right."""
    (tmp_path / "other").write_bytes(content)
    with pytest.raises(eeasisss.FetchError, match="not supplement 1(.|\n)*%i bytes" % programs.ARCHIVE_SIZE):
        eeasisss.fetch(str(tmp_path / "other"), yes=True, show=lambda text: None)
    with pytest.raises(eeasisss.FetchError, match="cannot be read"):
        eeasisss.fetch(str(tmp_path / "missing"), yes=True, show=lambda text: None)
    assert not folder.exists()


def test_no_question_without_a_person(folder, compiler, tmp_path, capsys, monkeypatch):
    """The error has the exact command. The terms and the corrections are shown before."""
    monkeypatch.setattr(sys, "stdin", io.StringIO())
    (tmp_path / "file").write_bytes(b"")
    assert command.main(["fetch", "--from", str(tmp_path / "file"), "--without", "radii"]) == 1
    text, error = capsys.readouterr()
    assert re.search(r"phaseshifts fetch-eeasisss --from \S*file --without radii --yes", error)
    for part in ("J. Rundgren", "GNU General Public License", "does not support phaseshifts", "2006"):
        assert part in text
    assert all(c.name in text and c.summary in text for c in corrections.CORRECTIONS)
    assert not folder.exists()


def test_calculation_without_the_program(folder, tmp_path):
    with pytest.raises(eeasisss.ProgramsNotInstalled, match="EEASiSSS of 2021 is not installed(.|\n)*fetch-eeasisss"):
        eeasisss.calculate(str(tmp_path / "inputX"))
    assert eeasisss.installed() is None


# ---------------------------------------------------------------------------------------------------------------------
# with the supplement


def test_corrections_need_the_official_text(supplement):
    with open(supplement, "rb") as handle:
        texts = programs.split_archive(handle.read())
    assert sorted(texts) == sorted(corrections.SOURCES)
    for part, text in texts.items():
        changed = corrections.correct(part, text, corrections.NAMES)
        assert sum(a != b for a, b in zip(changed.split("\n"), text.split("\n"))) == {"eeas.f90": 2}.get(
            part, 1 if part == "eeasisss.f90" else 0
        )
        for other in (text + " ", text.replace("\n", " \n", 1), text.lower()):
            with pytest.raises(corrections._shared.SourceMismatch):
                corrections.correct(part, other, corrections.NAMES)


def test_record_and_removal(folder, supplement, capsys):
    record = eeasisss.fetch(supplement, yes=True, without=["radii"], show=lambda text: None)
    assert record["corrections"] == ["self-energy"] and record["left_out"] == ["radii"]
    assert record["archive_sha256"] == programs.ARCHIVE_SHA256
    assert "right answers" in record["test"] and "GNU Fortran" in record["compiler_version"]
    assert eeasisss.installed()["folder"] == record["folder"]
    # the file of the user is there now, so another choice needs no file
    assert eeasisss.fetch(yes=True, show=lambda text: None)["left_out"] == []
    assert command.main(["status"]) == 0
    text = capsys.readouterr().out
    assert "EEASiSSS of 2021: installed" in text and "python -m phaseshifts.eeasisss remove" in text
    eeasisss.remove(show=lambda text: None)
    assert not folder.exists() or os.listdir(str(folder)) == []
    assert os.path.isfile(supplement)


def test_wrong_numbers_never_replace_a_good_build(folder, supplement, monkeypatch):
    good = eeasisss.fetch(supplement, yes=True, show=lambda text: None)
    real = run._calculate
    monkeypatch.setattr(run, "_calculate", lambda *arguments: change(real(*arguments)))

    def change(result):
        result.atoms[1].phases[2, 1] += 0.001
        return result

    with pytest.raises(eeasisss.FetchError, match="a phase of eeas"):
        eeasisss.fetch(supplement, yes=True, force=True, show=lambda text: None)
    assert eeasisss.installed()["folder"] == good["folder"]


def test_numbers_of_the_test_are_our_own(calculate, tmp_path):
    """The reference of selftest.py from the own calculation, for the potential of the exponential functions."""
    import own_calculation as own
    from test_eeasisss_reference import keep_files

    with pytest.MonkeyPatch.context() as patch:
        keep_files(patch, tmp_path / "kept")
        path = eeasisss.write_input(
            str(tmp_path / "in"), selftest.CELL, selftest.ATOMS, selftest.ENERGIES, 4, bulk=True
        )
        calculate(path)
    data = own.read_input(str(tmp_path / "kept"))
    for number in range(3):
        zero, (one, other) = own.phases(data, number)
        assert abs(zero - selftest.INNER_POTENTIAL[number]) < 0.001
        for (up, down), right in zip((one, other), [rows[number] for rows in selftest.PHASES]):
            down = up + run._branch(down - up)
            mean = [((l + 1) * up[l] + l * down[l]) / (2 * l + 1) for l in range(5)]
            assert own.difference(mean, right) < 1e-4
