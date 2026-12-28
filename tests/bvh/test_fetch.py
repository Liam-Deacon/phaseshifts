"""
The way from the archive to tested programs: no step without the consent of the user, no other source, no half
installation, no lost files.
"""

import http.client
import io
import json
import os
import re
import shutil
import signal
import subprocess
import sys
import threading
import time
import zipfile

import pytest

from phaseshifts import bvh, phshift2007
from phaseshifts.bvh import __main__ as command
from phaseshifts.bvh import corrections, programs, selftest

SOURCE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(bvh.__file__))))
SCRIPT = (  # Ctrl-C is ignored if pytest runs in the background of a shell, so the handler is set again
    "import signal, sys; signal.signal(signal.SIGINT, signal.default_int_handler); sys.path.insert(0, %r); "
    "from phaseshifts.bvh.__main__ import main; sys.exit(main(sys.argv[1:]))"
)


@pytest.fixture
def folder(tmp_path, monkeypatch):
    """The folder for the programs, which does not exist yet."""
    path = tmp_path / "home" / "bvh"
    (tmp_path / "home").mkdir()
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", str(path))
    return path


@pytest.fixture
def no_network(monkeypatch):
    def refuse(*args, **kwargs):
        raise AssertionError("the network was used")

    monkeypatch.setattr(programs, "_download", refuse)


@pytest.fixture
def start(stop_later):
    """Start the command as its own process."""

    def start(*arguments, **options):
        line = [sys.executable, "-I", "-c", SCRIPT % SOURCE] + list(arguments)
        options = dict(dict(stdin=subprocess.DEVNULL, stdout=subprocess.PIPE, stderr=subprocess.STDOUT), **options)
        return stop_later(subprocess.Popen(line, **options))

    return start


def listing(folder):
    return sorted(os.listdir(str(folder)))


def builds_in(folder):
    return [name for name in listing(folder) if name.startswith(programs.BUILD_PREFIX) and "." not in name]


# ---------------------------------------------------------------------------------------------------------------------
# consent


def test_the_choice_of_corrections():
    """An option which is off is not a missing correction, so the results have no mark."""
    usual = programs.choose()
    assert not {"larger-cells", "precision"} & set(usual) and programs.mark({"corrections": usual}) == ""
    assert programs._options(usual) == []
    larger = programs.choose(extra=["larger-cells"])
    assert larger == usual + ["larger-cells"] and programs.mark({"corrections": larger}) == ""
    assert programs._options(larger) == ["--with larger-cells"]
    mixed = programs.choose(without=["sign"], extra=["larger-cells"])
    assert programs.mark({"corrections": mixed}) == "without sign"
    assert programs._options(mixed) == ["--without sign", "--with larger-cells"]
    assert programs.choose(uncorrected=True) == [] and programs.mark({"corrections": []}) == "uncorrected"
    for options in (dict(uncorrected=True, extra=["larger-cells"]), dict(extra=["larger"])):
        with pytest.raises(bvh.FetchError):
            programs.choose(**options)


def test_no_question_without_a_person(folder, compiler, start):
    """Without a terminal there is an error with the exact command, and nothing is fetched or written."""
    process = start("fetch", "--without", "sign")
    text = process.communicate(timeout=30)[0].decode()
    assert process.returncode == 1 and "phaseshifts fetch-bvh --without sign --yes" in text
    assert not folder.exists() and not listing(folder.parent)


@pytest.mark.parametrize("answer", ["", "n", "no", "maybe", EOFError()])
def test_the_default_answer_is_no(folder, compiler, no_network, monkeypatch, capsys, answer):
    def reply(question):
        assert question.endswith("[y/N] ")
        if isinstance(answer, Exception):
            raise answer
        return answer

    monkeypatch.setattr(sys, "stdin", type("Terminal", (), {"isatty": lambda self: True})())
    monkeypatch.setattr("builtins.input", reply)
    assert command.main(["fetch"]) == 1
    text = capsys.readouterr().out
    # the terms and each correction are shown before the question
    for part in (programs.TERMS_URL, programs.ARCHIVE_URL, "private communication", "Do not share"):
        assert part in text
    assert all(c.name in text and c.summary in text for c in corrections.CORRECTIONS)
    assert not folder.exists()


# ---------------------------------------------------------------------------------------------------------------------
# the source


def test_only_the_official_archive(folder, archive, tmp_path):
    with open(archive, "rb") as handle:
        data = handle.read()
    changed = bytearray(data)
    changed[5000] ^= 1
    other = io.BytesIO()
    with zipfile.ZipFile(other, "w") as new, zipfile.ZipFile(archive) as old:  # the same files in a new archive
        for name in old.namelist():
            new.writestr(name, old.read(name))
    for content in (bytes(changed), other.getvalue(), data[:-1], b""):
        path = tmp_path / "other.zip"
        path.write_bytes(content)
        with pytest.raises(bvh.FetchError, match="not the official archive(.|\n)*expected"):
            bvh.fetch(str(path), yes=True, show=lambda text: None)
        assert not folder.exists()
    with pytest.raises(bvh.FetchError, match="cannot be read"):
        bvh.fetch(str(tmp_path / "missing.zip"), yes=True, show=lambda text: None)
    (tmp_path / "large.zip").write_bytes(b"x" * (programs.ARCHIVE_LIMIT + 1))
    with pytest.raises(bvh.FetchError, match="too large"):
        bvh.fetch(str(tmp_path / "large.zip"), yes=True, show=lambda text: None)


def test_corrections_need_the_official_text(archive):
    with open(archive, "rb") as handle:
        texts = programs.split_archive(handle.read())
    assert sorted(texts) == sorted(corrections.SOURCES)
    for program, text in texts.items():
        assert corrections.correct(program, text, []) == text  # untouched
        for other in (text + " ", text.replace("\n", " \n", 1), text.lower()):
            with pytest.raises(corrections.SourceMismatch):
                corrections.correct(program, other, corrections.NAMES)


class Answer(io.BytesIO):
    """An answer of a server."""

    def __init__(self, data, url=programs.ARCHIVE_URL, pause=0):
        super().__init__(data)
        self.url, self.pause = url, pause

    def geturl(self):
        return self.url

    def read1(self, size=-1):
        time.sleep(self.pause)
        return super().read1(100 if self.pause else size)


@pytest.mark.parametrize(
    "answer, text",
    [
        (Answer(b"<html>moved</html>"), "not the official archive"),
        (Answer(b"x" * 1100000), "another, larger file"),
        (http.client.BadStatusLine("no answer of a web server"), "does not answer"),
        (Answer(b"x", "https://mirror.example.org/phshift2007.zip"), "another place"),
        (Answer(b"x", programs.ARCHIVE_URL.replace("https", "http")), "another place"),
        (OSError("timed out"), "does not answer: timed out(.|\n)*--from"),
        (ConnectionResetError("reset"), "does not answer: reset"),
    ],
)
def test_download_problems(folder, monkeypatch, answer, text):
    class Opener:
        def open(self, request, timeout):
            assert request.full_url == programs.ARCHIVE_URL and timeout <= 60
            assert request.get_header("User-agent") == "Mozilla/5.0 (compatible; phaseshifts)"
            if isinstance(answer, Exception):
                raise answer
            return answer

    monkeypatch.setattr(programs, "find_compiler", lambda command: (["gfortran"], "GNU Fortran"))
    monkeypatch.setattr(programs.urllib.request, "build_opener", lambda *handlers: Opener())
    with pytest.raises(bvh.FetchError, match=text):
        bvh.fetch(yes=True, show=lambda text: None)
    assert not folder.exists()


def test_slow_download_is_stopped(monkeypatch):
    opener = type("Opener", (), {"open": lambda self, request, timeout: Answer(b"x" * 100000, pause=0.05)})
    monkeypatch.setattr(programs.urllib.request, "build_opener", lambda *handlers: opener())
    begin = time.time()
    with pytest.raises(bvh.FetchError, match="too slow"):
        programs._download("command", total=0.3)
    assert time.time() - begin < 3


def test_redirects_stay_on_the_official_host():
    handler = programs._OfficialHostOnly()
    for url in ("https://example.org/x.zip", "http://www.icts.hkbu.edu.hk/x.zip", "file:///etc/passwd"):
        with pytest.raises(bvh.FetchError, match="another place"):
            handler.redirect_request(None, None, 302, "Found", {}, url)


# ---------------------------------------------------------------------------------------------------------------------
# the compiler and the test


def test_missing_or_other_compiler(folder, monkeypatch, tmp_path):
    monkeypatch.setenv("FC", "no-such-compiler")
    with pytest.raises(bvh.FetchError, match="FC is 'no-such-compiler'(.|\n)*brew(.|\n)*apt(.|\n)*Windows"):
        bvh.fetch(yes=True, show=lambda text: None)
    monkeypatch.setenv("FC", "")
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(bvh.FetchError, match="gfortran"):
        bvh.fetch(yes=True, show=lambda text: None)
    monkeypatch.setenv("FC", sys.executable)
    with pytest.raises(bvh.FetchError, match="not GNU Fortran"):
        bvh.fetch(yes=True, show=lambda text: None)
    assert not folder.exists()


def test_wrong_numbers_never_replace_a_good_build(folder, archive, monkeypatch):
    first = bvh.fetch(archive, yes=True, show=lambda text: None)
    with monkeypatch.context() as patch:
        patch.setattr(selftest, "DIRAC", [[0.01 + x for x in row] for row in selftest.DIRAC])
        with pytest.raises(bvh.FetchError, match="do not give the right numbers(.|\n)*phsh2rel is wrong by 0.01"):
            bvh.fetch(archive, yes=True, force=True, show=lambda text: None)
    with monkeypatch.context() as patch:
        patch.setitem(corrections.OWN_FORTRAN, "phsh2rel.for", "no Fortran\n")
        with pytest.raises(bvh.FetchError, match="could not build phsh2rel.for"):
            bvh.fetch(archive, yes=True, force=True, show=lambda text: None)
    assert builds_in(folder) == [first["build"]] and bvh.installed()["date"] == first["date"]


def test_record_and_another_choice(folder, archive, no_network, monkeypatch):
    first = bvh.fetch(archive, yes=True, show=lambda text: None)
    record = json.loads((folder / programs.RECORD_NAME).read_text())
    for key in ("archive_sha256", "corrections", "left_out", "compiler_version", "options", "system", "date", "test"):
        assert record[key] or key == "left_out"
    assert os.stat(str(folder / first["build"])).st_mode & 0o077 == 0 or os.name == "nt"
    # the same choice needs no build, and another one no download
    assert bvh.fetch(yes=True, show=lambda text: None)["build"] == first["build"]
    second = bvh.fetch(yes=True, without=["sign"], show=lambda text: None)
    assert second["left_out"] == ["sign"] and builds_in(folder) == [second["build"]]
    assert bvh.installed()["build"] == second["build"]
    # newer corrections ask for a new build with the same choice
    monkeypatch.setattr(corrections, "FLAGS", corrections.FLAGS + ["-O1"])
    with pytest.raises(bvh.ProgramsNotInstalled, match="phaseshifts fetch-bvh --without sign$"):
        programs.require()
    # a correction which the build does not know was not left out by the user
    record = json.loads((folder / programs.RECORD_NAME).read_text())
    record["corrections"].remove("open-shells")
    (folder / programs.RECORD_NAME).write_text(json.dumps(record))
    with pytest.raises(bvh.ProgramsNotInstalled, match="phaseshifts fetch-bvh --without sign$"):
        programs.require()
    with pytest.raises(bvh.FetchError, match="no correction 'sing'"):
        bvh.fetch(yes=True, without=["sing"], show=lambda text: None)


def test_copy_of_the_programs(folder, archive, tmp_path, monkeypatch, capsys):
    """The old command also copied programs of an older version, and did not name what the user had left out."""
    bvh.fetch(archive, yes=True, without=["open-shells"], show=lambda text: None)
    (tmp_path / "copy").mkdir()
    arguments = ["phshift2007", "--action", "compile", "--output-dirpath", str(tmp_path / "copy")]
    phshift2007.main(arguments)
    assert "open-shells" in capsys.readouterr().out
    shutil.rmtree(str(tmp_path / "copy"))
    (tmp_path / "copy").mkdir()
    monkeypatch.setattr(corrections, "FLAGS", corrections.FLAGS + ["-O1"])
    with pytest.raises(SystemExit, match="phaseshifts fetch-bvh --without open-shells$"):
        phshift2007.main(arguments)
    assert listing(tmp_path / "copy") == []


# ---------------------------------------------------------------------------------------------------------------------
# other files, other processes


def test_files_of_the_user_stay(folder, archive, capsys):
    folder.mkdir()
    (folder / "notes.txt").write_text("mine")
    (folder / "phaseshifts-bvh-mine").mkdir()  # the name fits, but it is not from here
    (folder / "phaseshifts-bvh-mine" / "data").write_text("mine")
    (folder / "phaseshifts-bvh-link").symlink_to(folder / "phaseshifts-bvh-mine", target_is_directory=True)
    bvh.fetch(archive, yes=True, show=lambda text: None)
    assert command.main(["status"]) == 0
    assert command.main(["remove"]) == 0
    assert "notes.txt" in capsys.readouterr().out
    assert set(listing(folder)) - {programs.LOCK_NAME} == {"notes.txt", "phaseshifts-bvh-mine", "phaseshifts-bvh-link"}
    assert (folder / "phaseshifts-bvh-mine" / "data").read_text() == "mine"
    assert bvh.installed() is None


def test_only_our_own_folders_and_files_are_deleted(folder, archive, capsys):
    """A folder with the right name and a READ_ME.txt of the user was deleted by the next fetch."""
    build = folder / bvh.fetch(archive, yes=True, show=lambda text: None)["build"]
    mine = folder / "phaseshifts-bvh-notes"
    mine.mkdir()
    (mine / "READ_ME.txt").write_text("not a build")
    (mine / "measurements").write_text("mine")
    (build / "measurements").write_text("mine too")  # beside the programs
    for force in (False, True):
        bvh.fetch(archive, yes=True, force=force, show=lambda text: None)
        assert (mine / "measurements").read_text() == "mine" and (mine / "READ_ME.txt").exists()
        assert (build / "measurements").read_text() == "mine too"
    assert os.listdir(str(build)) == ["measurements"]  # the old programs are gone
    programs.remove()
    assert "phaseshifts-bvh-notes" in capsys.readouterr().out
    assert set(listing(folder)) - {programs.LOCK_NAME} == {mine.name, build.name}


def test_files_of_the_user_in_a_build_stay(folder, archive, capsys):
    """All names with the start of a program were deleted, and the whole folder with the Fortran files."""
    build = folder / bvh.fetch(archive, yes=True, show=lambda text: None)["build"]
    mine = [build / "phsh1-notes.txt", build / "phsh1.txt", build / "source" / "own-notes", build / "sub" / "phsh1"]
    (build / "sub").mkdir()
    for path in mine:
        path.write_text("mine")
    bvh.fetch(yes=True, extra=["precision"], show=lambda text: None)
    programs.remove()
    assert build.name in capsys.readouterr().out
    assert sorted(name for name in listing(folder) if "lock" not in name) == [build.name]
    files = sorted(os.path.join(place, name) for place, _, names in os.walk(str(build)) for name in names)
    assert files == sorted(map(str, mine)) and {path.read_text() for path in mine} == {"mine"}


def test_only_files_of_the_list_and_an_empty_lock_are_deleted(folder, archive, capsys):
    """Each file *.mod beside the Fortran files was deleted, and the file for the lock with any content."""
    build = folder / bvh.fetch(archive, yes=True, show=lambda text: None)["build"]
    (build / "source" / "personal.mod").write_text("mine")
    (folder / programs.LOCK_NAME).write_text("mine")
    bvh.fetch(archive, yes=True, force=True, show=lambda text: None)
    programs.remove()
    assert (build / "source" / "personal.mod").read_text() == "mine"
    assert (folder / programs.LOCK_NAME).read_text() == "mine"
    os.remove(str(build / "source" / "personal.mod"))
    shutil.rmtree(str(build))
    capsys.readouterr()
    programs.remove()  # only the lock is there
    assert (folder / programs.LOCK_NAME).read_text() == "mine" and programs.LOCK_NAME in capsys.readouterr().out


def test_a_new_file_with_the_name_of_the_lock_stays(folder):
    folder.mkdir()
    with programs._lock(str(folder), lambda text: None):
        if os.name == "nt":  # nobody can replace an open file there
            return
        os.remove(str(folder / programs.LOCK_NAME))
        (folder / programs.LOCK_NAME).write_text("")
    assert listing(folder) == [programs.LOCK_NAME]


def test_the_list_has_the_modules_of_the_compiler():
    """The compiler makes these files, so they are in the list before it starts."""
    texts = {"a.f90": "module one\n contains\n MODULE  Two ! for x\n module procedure x\nend module one\n"}
    assert programs._module_files(texts) == ["one.mod", "one.mod0", "two.mod", "two.mod0"]


def test_names_in_the_list_of_a_build_stay_inside(folder, archive):
    build = folder / bvh.fetch(archive, yes=True, show=lambda text: None)["build"]
    for path in (folder / "outside", folder.parent / "outside"):
        path.write_text("mine")
    with open(str(build / "READ_ME.txt"), "a") as handle:
        handle.write("../outside\nsource/../../../outside\n%s\n" % (folder / "outside"))
    if os.name != "nt":  # the folder with the Fortran files is somewhere else
        os.rename(str(build / "source"), str(folder / "kept"))
        os.symlink(str(folder / "kept"), str(build / "source"))
    programs.remove(show=lambda text: None)
    assert (folder / "outside").exists() and (folder.parent / "outside").exists()
    assert os.name == "nt" or (folder / "kept" / "phsh1.for").exists()


def test_a_build_with_a_file_in_use_is_found_again(folder, archive, monkeypatch):
    """Windows does not delete a program which runs. The rest was not known as our folder after that."""
    build = folder / bvh.fetch(archive, yes=True, show=lambda text: None)["build"]
    name, remove = os.path.basename(programs._executable("", "phsh1.for")), os.remove

    def in_use(path):
        if os.path.basename(str(path)) == name:
            raise PermissionError(path)
        remove(path)

    with monkeypatch.context() as patch:
        patch.setattr(os, "remove", in_use)
        programs.remove(show=lambda text: None)
        assert sorted(listing(build)) == ["READ_ME.txt", name, "source"]
    programs.remove(show=lambda text: None)
    assert not build.exists()


def test_remove_leaves_nothing(folder, archive, start):
    bvh.fetch(archive, yes=True, show=lambda text: None)
    programs.remove(show=lambda text: None)
    assert listing(folder.parent) == []
    assert start("remove").wait(timeout=30) == 0 and listing(folder.parent) == []


def test_failed_first_attempt_leaves_nothing(folder, archive, monkeypatch):
    monkeypatch.setattr(selftest, "DIRAC", [[9.0] * 4] * 3)
    with pytest.raises(bvh.FetchError):
        bvh.fetch(archive, yes=True, show=lambda text: None)
    assert listing(folder.parent) == []


def test_two_processes_at_once(folder, archive, start):
    """Both end well, there is one build, and it works."""
    line = ["fetch", "--yes", "--force", "--from", archive]
    processes = [start(*line) for _ in range(3)]
    texts = [process.communicate(timeout=120)[0].decode() for process in processes]
    assert [process.returncode for process in processes] == [0, 0, 0], texts
    assert any("Wait for another process" in text for text in texts)
    assert builds_in(folder) == [bvh.installed()["build"]]
    selftest.run(bvh.installed())


def test_record_which_is_replaced_while_it_is_read(folder, archive, monkeypatch):
    """The old record was read, then a new build replaced it, and the message was that nothing is installed."""
    bvh.fetch(archive, yes=True, show=lambda text: None)
    old, record = bvh.installed(), folder / programs.RECORD_NAME
    new = programs.BUILD_PREFIX + "new"

    def replace_first(build, program, original=programs._executable):
        if not (folder / new).exists():
            os.rename(old["folder"], str(folder / new))
            record.write_text(record.read_text().replace(old["build"], new))
        return original(build, program)

    monkeypatch.setattr(programs, "_executable", replace_first)
    assert bvh.installed()["build"] == new
    os.remove(programs._executable(str(folder / new), "phsh1.for"))
    assert bvh.installed() is None


def test_calls_during_a_new_build(folder, archive, tmp_path, start):
    """A calculation works while another process builds and replaces the programs."""
    import solvers

    path = solvers.write_potential(tmp_path / "in", 2, 14, 2.3, lambda r: -10 / r)[0]
    bvh.fetch(archive, yes=True, show=lambda text: None)
    right, errors, count, done = bvh.phsh_rel(path)[0].phases, [], [0], threading.Event()

    def calculate():
        while not done.is_set():
            try:
                assert (bvh.phsh_rel(path)[0].phases == right).all()
                count[0] += 1
            except Exception as error:
                errors.append(error)

    threads = [threading.Thread(target=calculate) for _ in range(2)]
    [thread.start() for thread in threads]
    try:
        for _ in range(3):
            assert start("fetch", "--yes", "--force").wait(timeout=60) == 0
    finally:
        done.set()
        [thread.join() for thread in threads]
    assert errors == [] and count[0] > 20


@pytest.mark.skipif(os.name == "nt", reason="uses signals")
@pytest.mark.parametrize("name, code", [("SIGINT", 130), ("SIGKILL", -9)])
@pytest.mark.parametrize("before", [False, True])
def test_stopped_attempt(folder, archive, name, code, before, start):
    """The programs from before still work, and the next attempt removes what a killed process left."""
    old = bvh.fetch(archive, yes=True, show=lambda text: None)["build"] if before else None
    own = dict(os.environ, TMPDIR=str(folder.parent.parent))  # the temporary files of its compiler are here
    process = start("fetch", "--yes", "--force", "--from", archive, start_new_session=True, env=own)
    for _ in range(400):
        if folder.exists() and set(builds_in(folder)) - {old}:
            break
        time.sleep(0.01)
    time.sleep(0.4)  # in the middle of the compilation
    process.send_signal(getattr(signal, name))
    text = process.communicate(timeout=20)[0].decode()
    assert process.returncode == code, text
    if name == "SIGINT":
        assert (builds_in(folder) == [old]) if before else (listing(folder.parent) == [])
        time.sleep(0.2)
        running = subprocess.run(["ps", "-A", "-ww", "-o", "command"], stdout=subprocess.PIPE, check=True).stdout
        compiler = [line for line in running.decode().split("\n") if re.match(r"\S*(f951|gfortran\S*|as|ld) ", line)]
        assert [line for line in compiler if own["TMPDIR"] in line] == []  # the compiler is stopped too
    assert (bvh.installed() or {}).get("build") == old
    if before:
        selftest.run(bvh.installed())
    new = bvh.fetch(archive, yes=True, force=True, show=lambda text: None)["build"]
    assert builds_in(folder) == [new] and bvh.installed()["build"] == new


@pytest.mark.skipif(os.name == "nt" or os.environ.get("USER") == "root", reason="needs the rights of a normal user")
def test_folder_which_cannot_be_written(folder, archive):
    os.chmod(str(folder.parent), 0o500)
    try:
        with pytest.raises(bvh.FetchError, match="could not be installed"):
            bvh.fetch(archive, yes=True, show=lambda text: None)
    finally:
        os.chmod(str(folder.parent), 0o700)


@pytest.mark.parametrize("text", ["", "{", "[]", '{"build": "../x"}', '{"build": "phaseshifts-bvh-x"}'])
def test_damaged_record(folder, text):
    folder.mkdir()
    (folder / programs.RECORD_NAME).write_text(text)
    assert bvh.installed() is None
    with pytest.raises(bvh.ProgramsNotInstalled):
        programs.require()
