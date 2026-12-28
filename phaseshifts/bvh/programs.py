"""
Fetch, correct, compile and remove the phase shift programs of Barbieri and Van Hove.

Nothing is downloaded, compiled or changed without the explicit command ``phaseshifts fetch-bvh``.

The folder of the programs has the file ``phaseshifts-bvh.json`` and one folder ``phaseshifts-bvh-*`` for the build
which it names. A new build is made and tested in its own folder. Only then the file is replaced in one step. So an
attempt which fails or is stopped changes nothing, and other processes see the old build or the new one.

:mod:`phaseshifts.eeasisss.programs` uses the same functions for another program. It has the same constants, and gives
itself to the functions as ``kind``.
"""

import contextlib
import datetime
import hashlib
import http.client
import io
import json
import os
import platform
import re
import shlex
import shutil
import signal
import subprocess  # nosec B404
import sys
import tempfile
import threading
import time
import urllib.parse
import urllib.request
import zipfile

from . import corrections as _corrections

TERMS_URL = "https://www.icts.hkbu.edu.hk/VanHove_files/leed/leedpack.html"
ARCHIVE_URL = "https://www.icts.hkbu.edu.hk/VanHove_files/leed/phshift2007.zip"
ARCHIVE_SHA256 = "ffb217013db5b017af46a24002410fb81e2961e2c2b41d4cfe3e1a77e19f7d68"
ARCHIVE_NAME = "phshift2007.zip"
ARCHIVE_LIMIT = 1000000  # bytes. The official file has 72119
MEMBERS = ("psprog.ab3", "psprog.ab4")  # the parts of the archive with the five programs

TITLE = "The programs of Barbieri and Van Hove"
MODULE = "phaseshifts.bvh"
PROGRAMS = tuple(_corrections.SOURCES)  # the names of the compiled programs are the same without ".for"
FOLDER_VARIABLE, FOLDER_NAME = "PHASESHIFTS_BVH_DIR", "bvh"
BUILD_PREFIX = "phaseshifts-bvh-"
RECORD_NAME = "phaseshifts-bvh.json"
LOCK_NAME = "phaseshifts-bvh.lock"
MARKER = "READ_ME.txt"  # each build has this file
FILE_LIST = "The files of this installation:\n"  # at the end of the marker. Only these files are deleted
FETCH_COMMAND = "phaseshifts fetch-bvh"  # the same as "python -m phaseshifts.bvh fetch"
FILE_BY_HAND = False  # True: the user has to get the file, there is no download

NOT_INSTALLED = """\
The phase shift programs of Barbieri and Van Hove are not installed in '{folder}'.
They are not a part of this package. To read their terms, fetch and compile them, type:
  {command}"""

TERMS = """\
These programs calculate atoms, muffin-tin potentials and phase shifts for LEED. They are not a part of phaseshifts.

  Authors:   A. Barbieri and M. A. Van Hove. The atomic program is by E. L. Shirley.
  From:      {archive}
  Terms:     {terms}

  - The use is free. Each user gets the programs directly from the page of the authors.
  - Do not share the archive, the changed files or the compiled programs.
  - A publication must acknowledge the use of the package. Citation:
    A. Barbieri and M. A. Van Hove, private communication.

This command checks the archive, makes the corrections below, compiles the programs on this computer and runs a test.
The corrections are ours and not from the authors. They change results. Check important results in another way.
""".format(
    archive=ARCHIVE_URL, terms=TERMS_URL
)

READ_ME = """\
This folder was made by the command "{command}" of the Python package phaseshifts.

It has the phase shift programs of A. Barbieri and M. A. Van Hove (the atomic program is by E. L. Shirley), from
{terms}
with the corrections which are named in the file phaseshifts-bvh.json. Do not share this folder. Publications must
acknowledge the use of the package: A. Barbieri and M. A. Van Hove, private communication.

To remove it, type: python -m phaseshifts.bvh remove
""".format(
    command=FETCH_COMMAND, terms=TERMS_URL
)

COMPILER_HELP = """\
There is no Fortran compiler. Nothing was downloaded or changed. Install gfortran:
  macOS:    brew install gcc
  Linux:    sudo apt install gfortran   (Debian, Ubuntu)
            sudo dnf install gcc-gfortran   (Fedora)
  Windows:  winget install MSYS2.MSYS2, then in its window "pacman -S mingw-w64-ucrt-x86_64-gcc-fortran",
            and add C:\\msys64\\ucrt64\\bin to PATH
  conda:    conda install -c conda-forge gfortran
If gfortran has another name or place, set the environment variable FC to it. Then type again:
  {command}"""

corrections = _corrections
_THIS = sys.modules[__name__]


def test(record):
    """Test a new build. Return a line with the result, or raise ``selftest.TestFailed``."""
    from . import selftest

    return selftest.run(record)


class ProgramsNotInstalled(RuntimeError):
    """The programs are missing, or their build is too old."""


class FetchError(RuntimeError):
    """The programs were not installed. What was there before is unchanged."""


# ---------------------------------------------------------------------------------------------------------------------
# where the programs are


def programs_folder(kind=_THIS):
    """Return the folder of the programs: ``PHASESHIFTS_BVH_DIR``, or the usual place for the data of the user."""
    folder = os.environ.get(kind.FOLDER_VARIABLE)
    if folder:
        return os.path.abspath(os.path.expanduser(folder))
    home = os.path.expanduser("~")
    if sys.platform == "win32":
        base = os.environ.get("LOCALAPPDATA") or os.path.join(home, "AppData", "Local")
    elif sys.platform == "darwin":
        base = os.path.join(home, "Library", "Application Support")
    else:
        base = os.environ.get("XDG_DATA_HOME") or os.path.join(home, ".local", "share")
    return os.path.join(base, "phaseshifts", kind.FOLDER_NAME)


def _executable(build, program):
    return os.path.join(build, os.path.splitext(program)[0] + (".exe" if os.name == "nt" else ""))


def _read_record(folder, kind=_THIS, gone=None):
    """Return the record of the installation with the path of its build, or None if it is missing or not complete."""
    try:
        with open(os.path.join(folder, kind.RECORD_NAME), encoding="utf-8") as handle:
            record = json.load(handle)
        name = record["build"]
        if not name.startswith(kind.BUILD_PREFIX) or os.path.basename(name) != name:
            return None
        record["folder"] = os.path.join(folder, name)
        complete = all(os.path.isfile(_executable(record["folder"], p)) for p in kind.PROGRAMS)
        list(record["corrections"]), record["corrections_version"]
    except (OSError, ValueError, KeyError, TypeError, AttributeError):
        return None
    if complete or name == gone:
        return record if complete else None
    return _read_record(folder, kind, gone=name)  # another process can have replaced the build after we read the record


def installed(kind=_THIS):
    """
    Return what is installed, or None.

    Parameters
    ----------
    kind : module
        The module with the constants of the programs, by default those of Barbieri and Van Hove.

    Returns
    -------
    dict or None
        The folder, the corrections which are used, those which were left out, the check sum of the archive, the
        compiler with its version and options, the system and the date.
    """
    return _read_record(programs_folder(kind), kind)


def mark(record, kind=_THIS):
    """Return the text for results of a build which has not all corrections, else an empty text."""
    missing = _left_out(record["corrections"], kind)
    if not record["corrections"]:
        return "uncorrected"
    return "without " + ", ".join(missing) if missing else ""


def _left_out(names, kind=_THIS):
    return [c.name for c in kind.corrections.CORRECTIONS if c.default and c.name not in names]


def _options(names, kind=_THIS):
    """Return the options of the command which choose these corrections."""
    if not names:
        return ["--uncorrected"]
    extra = [c.name for c in kind.corrections.CORRECTIONS if not c.default and c.name in names]
    return ["--without " + name for name in _left_out(names, kind)] + ["--with " + name for name in extra]


def _same_choice(record, kind=_THIS):
    """Return the names for a new build with the choice of the user. A correction which is new was not left out."""
    used, left_out = record["corrections"], record.get("left_out", [])
    names = [c.name for c in kind.corrections.CORRECTIONS if c.name in used or c.default and c.name not in left_out]
    return names if used else []


def require(kind=_THIS):
    """Return the record of the installation. Raise ProgramsNotInstalled with the command if there is none."""
    folder = programs_folder(kind)
    record = _read_record(folder, kind)
    if record is None:
        raise ProgramsNotInstalled(kind.NOT_INSTALLED.format(folder=folder, command=kind.FETCH_COMMAND))
    if record["corrections_version"] != kind.corrections.version():
        raise ProgramsNotInstalled(
            "The phase shift programs in '%s' were built with other corrections than those of this version of "
            "phaseshifts. To build them again, type:\n  %s"
            % (folder, " ".join([kind.FETCH_COMMAND] + _options(_same_choice(record, kind), kind)))
        )
    return record


# ---------------------------------------------------------------------------------------------------------------------
# other processes


class ProcessFailed(Exception):
    """A process did not end well. The attributes are the exit status and the last lines which it wrote."""

    def __init__(self, status, lines):
        Exception.__init__(self, "exit status %s" % status)
        self.status, self.lines = status, lines


def run_process(command, folder, answer="", timeout=1800, watch=None, group=False):
    """
    Run a command without a shell in a folder and return the lines which it writes.

    The process is stopped if anything goes wrong here, also if the user presses Ctrl-C. ``watch`` is called with each
    line and can raise an exception to stop the process. With ``group`` the processes which it started are stopped too.
    """
    # variables like GFORTRAN_CONVERT_UNIT change how Fortran programs read and write files
    environment = dict((k, v) for k, v in os.environ.items() if not k.upper().startswith("GFORTRAN_"))
    environment["LC_ALL"] = "C"  # messages in English
    options = {"creationflags": 0x08000000} if os.name == "nt" else {"start_new_session": group}  # no window
    lines, late = [], []
    process = subprocess.Popen(  # nosec B603
        command,
        cwd=folder,
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        env=environment,
        **options,
    )

    def kill():
        with contextlib.suppress(ProcessLookupError):
            if group and os.name != "nt":
                os.killpg(process.pid, signal.SIGKILL)
            else:
                process.kill()

    def stop():
        late.append(True)
        kill()

    timer = threading.Timer(timeout, stop)
    timer.daemon = True
    try:
        timer.start()
        with contextlib.suppress(OSError):  # it can end before it reads the answer
            process.stdin.write(answer.encode("ascii"))
            process.stdin.close()
        for line in process.stdout:
            lines.append(line.decode("utf-8", "replace").rstrip())
            if len(lines) > 20000:
                del lines[:10000]
            if watch:
                watch(lines[-1])
        process.wait()
    finally:
        timer.cancel()
        if process.poll() is None:
            kill()
            process.wait()
        with contextlib.suppress(OSError):
            process.stdin.close()
        process.stdout.close()
    if late:
        raise ProcessFailed("none, it was stopped after %g seconds" % timeout, lines)
    if process.returncode != 0:
        raise ProcessFailed(process.returncode, lines)
    return lines


# ---------------------------------------------------------------------------------------------------------------------
# the archive


class _OfficialHostOnly(urllib.request.HTTPRedirectHandler):
    def redirect_request(self, req, fp, code, msg, headers, newurl):
        _check_address(newurl)
        return urllib.request.HTTPRedirectHandler.redirect_request(self, req, fp, code, msg, headers, newurl)


def _check_address(url):
    address = urllib.parse.urlsplit(url)
    if address.scheme != "https" or address.hostname != urllib.parse.urlsplit(ARCHIVE_URL).hostname:
        raise FetchError("The page of the authors points to another place: %s. Nothing was fetched from there." % url)


def _by_hand(command):
    return (
        "You can get the file in another way. Open %s in a browser, save %s and type:\n  %s --from %s\n"
        "Only the official file of the authors is accepted. There is no copy in another place."
        % (TERMS_URL, ARCHIVE_NAME, command, ARCHIVE_NAME)
    )


def _download(command, timeout=30, total=120):
    """Return the bytes of the official archive."""
    request = urllib.request.Request(  # noqa: S310 - a constant address with https, see also _OfficialHostOnly
        ARCHIVE_URL, headers={"User-Agent": "Mozilla/5.0 (compatible; phaseshifts)"}
    )
    end = time.time() + total
    data = b""
    try:
        with contextlib.closing(
            urllib.request.build_opener(_OfficialHostOnly).open(request, timeout=timeout)  # nosec B310
        ) as answer:
            _check_address(answer.geturl())
            while True:
                part = answer.read1(65536)
                if not part:
                    return data
                data += part
                if len(data) > ARCHIVE_LIMIT:
                    raise FetchError("The page of the authors sends another, larger file. " + _by_hand(command))
                if time.time() > end:
                    raise FetchError("The page of the authors is too slow. Try again later. " + _by_hand(command))
    except (OSError, ValueError, http.client.HTTPException) as error:  # OSError has all errors of the network
        raise FetchError("The page of the authors does not answer: %s.\n%s" % (error, _by_hand(command))) from error


def _read_archive(path):
    path = os.path.expanduser(os.fspath(path))
    try:
        if os.path.getsize(path) > ARCHIVE_LIMIT:
            raise FetchError("'%s' is too large for the official archive." % path)
        with open(path, "rb") as handle:
            return handle.read(ARCHIVE_LIMIT + 1)
    except OSError as error:
        raise FetchError("The archive cannot be read: %s" % error) from error


def split_archive(data, command=FETCH_COMMAND):
    """Check the bytes of the archive and return the text of the five programs. Nothing is written."""
    found = hashlib.sha256(data).hexdigest()
    if found != ARCHIVE_SHA256:
        raise FetchError(
            "This is not the official archive of 2007, or it is damaged. It was not used.\n"
            "  check sum (SHA-256): %s\n  expected:            %s\n"
            "Try again. If the sum is the same, the authors may have a new version. Our corrections only fit the old "
            "one, so please report it at https://github.com/Liam-Deacon/phaseshifts/issues.\n%s"
            % (found, ARCHIVE_SHA256, _by_hand(command))
        )
    programs = {}
    with zipfile.ZipFile(io.BytesIO(data)) as archive:
        for member in MEMBERS:
            if archive.getinfo(member).file_size > ARCHIVE_LIMIT:
                raise FetchError("The archive has a file which is too large.")
            text = archive.read(member).decode("latin-1").replace("\x1a", "").replace("\r\n", "\n")
            # each program starts with a comment which has its name
            starts = list(re.finditer(r"(?im)^c\s+program\s+(\S+?\.for).*$", text))
            for start, end in zip(starts, [s.start() for s in starts[1:]] + [len(text)]):
                programs[start.group(1).lower()] = text[start.start() : end]
    return dict((name, programs[name]) for name in _corrections.SOURCES)


# ---------------------------------------------------------------------------------------------------------------------
# the build


def find_compiler(command=FETCH_COMMAND):
    """Return the command of the compiler as a list, and the first line of its version."""
    name = os.environ.get("FC") or "gfortran"
    parts = shlex.split(name, posix=os.name != "nt")
    path = shutil.which(parts[0]) if parts else None
    if path is None:
        text = COMPILER_HELP.format(command=command)
        if os.environ.get("FC"):
            text = "The environment variable FC is '%s', but this program does not exist.\n%s" % (name, text)
        raise FetchError(text)
    try:
        lines = run_process([path] + parts[1:] + ["--version"], None, timeout=60)
    except (OSError, ProcessFailed) as error:
        raise FetchError("The compiler '%s' does not run: %s" % (path, error)) from error
    if not any("GNU Fortran" in line for line in lines[:3]):
        raise FetchError(
            "'%s' is not GNU Fortran. These programs were only tested with gfortran. Set FC to it or unset it." % path
        )
    return [path] + parts[1:], lines[0]


def source_files(texts, names):
    """Return for each program its corrected files {name: text} and the options of the compiler."""
    result = {}
    for program, text in sorted(texts.items()):
        files = {program: _corrections.correct(program, text, names)}
        if program in _corrections.OWN_FORTRAN:
            files["own_" + program.replace(".for", ".f90")] = _corrections.OWN_FORTRAN[program]
        flags = _corrections.DOUBLE_PRECISION.get(program, []) if "precision" in names else []
        result[program] = files, _corrections.FLAGS + flags
    return result


def _module_files(texts):
    """Return the names of the files which gfortran makes for the modules in these texts, and of their first form."""
    names = [name for text in texts.values() for name in re.findall(r"(?im)^\s*module\s+(\w+)\s*(?:!.*)?$", text)]
    return [name.lower() + ending for name in names for ending in (".mod", ".mod0")]


def _compile(compiler, build, sources):
    """Compile the programs of :func:`source_files` in the folder build/source. Return the options which were used."""
    source = os.path.join(build, "source")
    os.mkdir(source)
    used = {}
    # with the libraries inside, the programs still run if the compiler is updated or removed
    static = [["-static"]] if os.name == "nt" else [["-static-libgfortran", "-static-libquadmath", "-static-libgcc"]]
    static += [["-static-libgfortran", "-static-libgcc"], []]
    for program, (files, flags) in sources.items():
        for name, text in files.items():
            with open(os.path.join(source, name), "w", encoding="latin-1", newline="\n") as handle:
                handle.write("" + text)
        while True:
            options = flags + static[0]
            try:
                command = compiler + options + list(files) + ["-o", _executable(build, program)]
                run_process(command, source, timeout=300, group=True)
                break
            except ProcessFailed as error:
                if len(static) == 1:
                    raise FetchError(
                        "The compiler could not build %s:\n  %s" % (program, "\n  ".join(error.lines[-15:]))
                    ) from error
                del static[0]
        used[program] = options
    return used


def _open_lock(path, wait):
    """Return the open file with the lock, or None if another process has it."""
    handle = open(path, "a+b")  # noqa: SIM115 - it stays open as long as the lock is needed
    try:
        if os.name == "nt":
            import msvcrt

            handle.seek(0)
            msvcrt.locking(handle.fileno(), msvcrt.LK_LOCK if wait else msvcrt.LK_NBLCK, 1)  # waits for ten seconds
        else:
            import fcntl

            fcntl.flock(handle, fcntl.LOCK_EX if wait else fcntl.LOCK_EX | fcntl.LOCK_NB)
        # the process before us can have deleted the file with everything else
        if os.path.samestat(os.fstat(handle.fileno()), os.stat(path)):
            return handle
    except OSError as error:
        if os.name != "nt" and not isinstance(error, (BlockingIOError, FileNotFoundError)):
            handle.close()
            raise
    except BaseException:
        handle.close()
        raise
    handle.close()
    return None


@contextlib.contextmanager
def _lock(folder, show, kind=_THIS):
    """
    Only one process at a time changes the folder. The system ends the lock if the process ends in any way.

    The folder is made if it is missing, and deleted if it is empty at the end.
    """
    missing, parent = [], folder
    while not os.path.isdir(parent) and parent != os.path.dirname(parent):
        missing.append(parent)
        parent = os.path.dirname(parent)
    path = os.path.join(folder, kind.LOCK_NAME)
    handle, wait = None, False
    while handle is None:
        os.makedirs(folder, exist_ok=True)
        with contextlib.suppress(FileNotFoundError):  # another process has just deleted the empty folder
            handle = _open_lock(path, wait)
        if handle is None and not wait:
            show("Wait for another process which changes %s" % folder)
            wait = True
    try:
        yield
    finally:
        with contextlib.suppress(OSError):
            status = os.lstat(path)  # a file with content or another one with this name is not from us
            ours = os.path.samestat(os.fstat(handle.fileno()), status) and not status.st_size
            if ours and os.listdir(folder) == [kind.LOCK_NAME]:
                if os.name == "nt":
                    handle.close()
                os.remove(path)
                for name in missing or [folder]:
                    os.rmdir(name)
        handle.close()


def _is_build(path, kind=_THIS):
    """Is this a folder which was made here? The first line of our READ_ME.txt is there before anything else."""
    if not os.path.basename(path).startswith(kind.BUILD_PREFIX) or os.path.islink(path):
        return False
    try:
        with open(os.path.join(path, kind.MARKER), encoding="utf-8", errors="replace") as handle:
            return handle.readline().strip() == kind.READ_ME.split("\n")[0]
    except OSError:
        return False


def _own_files(build, kind=_THIS):
    """Return the paths of the files which the installation has made, from the list at the end of its READ_ME.txt."""
    with open(os.path.join(build, kind.MARKER), encoding="utf-8", errors="replace") as handle:
        names = handle.read().partition(FILE_LIST)[2].split()
    build = os.path.realpath(build)
    paths = [os.path.join(build, *name.split("/")) for name in names]
    return [p for p in paths if os.path.realpath(os.path.dirname(p)) in (build, os.path.join(build, "source"))]


def _delete_builds(folder, keep=None, kind=_THIS):
    """Delete all other builds. A file which is not from us stays, also in a build."""
    for name in os.listdir(folder):
        build = os.path.join(folder, name)
        paths = _own_files(build, kind) if name != keep and _is_build(build, kind) else []
        for path in paths:
            with contextlib.suppress(OSError):  # Windows does not delete a program which is running
                os.remove(path)
        if paths and not any(map(os.path.lexists, paths)):  # otherwise READ_ME.txt stays, so the rest is found again
            for delete, path in ((os.rmdir, "source"), (os.remove, kind.MARKER), (os.rmdir, "")):
                with contextlib.suppress(OSError):
                    delete(os.path.join(build, path))


def choose(uncorrected=False, without=(), extra=(), kind=_THIS):
    """Return the names of the corrections for these options."""
    known = kind.corrections.NAMES
    for name in list(without) + list(extra):
        if name not in known:
            raise FetchError("There is no correction '%s'. The names are: %s." % (name, ", ".join(known)))
    if uncorrected and extra:
        raise FetchError("The untouched programs cannot have '%s'." % extra[0])
    names = [c.name for c in kind.corrections.CORRECTIONS if c.default or c.name in extra]
    return [] if uncorrected else [name for name in names if name not in without]


def describe(names, kind=_THIS):
    """Return a text with one line for each correction."""
    lines = []
    for c in kind.corrections.CORRECTIONS:
        lines.append("  [%s] %-19s %s" % ("x" if c.name in names else " ", c.name, c.summary))
    return "\n".join(lines)


def _ask(names, command, yes, show, kind=_THIS):
    show(kind.TERMS)
    show("Corrections ([x] is used). Options: --without NAME, --with NAME, and --uncorrected for none of them:")
    show(describe(names, kind) + "\n")
    if yes:
        return
    try:
        if not (sys.stdin and sys.stdin.isatty()):
            raise EOFError
        answer = input("Do you agree, and shall the programs be fetched and compiled now? [y/N] ")
    except EOFError:  # Windows says that the empty input NUL is a terminal, so this is known only after the question
        raise FetchError(
            "Nobody can answer the question about the terms here, so nothing was fetched. If you agree, type:\n"
            "  %s --yes\nor call %s.fetch(yes=True) in Python." % (command, kind.MODULE)
        ) from None
    if answer.strip().lower() not in ("y", "yes"):
        raise FetchError("Nothing was fetched or changed.")


def fetch(source=None, yes=False, uncorrected=False, without=(), force=False, show=print, extra=(), kind=_THIS):
    """
    Fetch, correct, compile and test the programs.

    Parameters
    ----------
    source : str
        Path of the official archive if you have it already. Without it the archive comes from the page of the authors.
    yes : bool
        You have read the terms and agree. Without it there is a question at the terminal.
    uncorrected : bool
        Use the untouched programs, only to compare results.
    without : list of str
        Names of corrections to leave out. All results then say so.
    force : bool
        Build again, also if the same build is there.
    show : function
        It gets each line of text for the user.
    extra : list of str
        Names of corrections to add which are off, for example "larger-cells".
    kind : module
        The module with the constants of the programs, by default those of Barbieri and Van Hove.

    Returns
    -------
    dict
        The same as from :func:`installed`.

    Raises
    ------
    FetchError
        If the programs were not installed. What was there before is unchanged.
    """
    names = choose(uncorrected, without, extra, kind)
    quote = shlex.quote if os.name != "nt" else lambda name: subprocess.list2cmdline([name])
    by_hand = ["--from " + quote(os.fspath(source))] if kind.FILE_BY_HAND and source is not None else []
    command = " ".join([kind.FETCH_COMMAND] + by_hand + _options(names, kind))
    folder = programs_folder(kind)
    compiler, compiler_version = find_compiler(command)
    _ask(names, command, yes, show, kind)
    data = None
    if source is not None:
        data = _read_archive(source)
        kind.split_archive(data, command)  # before anything is written
    try:
        with _lock(folder, show, kind):
            old = _read_record(folder, kind)
            _delete_builds(folder, old["build"] if old else None, kind)  # from a process which was killed
            same = old and old["corrections"] == names and old["corrections_version"] == kind.corrections.version()
            if same and not force:
                show("These programs are installed already in %s" % folder)
                return old
            if data is None:
                data = (
                    _stored_archive(old, kind) if old else None
                )  # another choice of corrections needs no new download
                show("Fetch %s" % kind.ARCHIVE_URL if data is None else "Use the archive which was fetched before.")
                data = data or kind._download(command)
            record = _install(folder, data, names, compiler, compiler_version, command, show, kind)
            _delete_builds(folder, record["build"], kind)
            record["folder"] = os.path.join(folder, record["build"])
    except OSError as error:
        raise FetchError("The programs could not be installed in '%s': %s" % (folder, error)) from error
    show("The programs are ready. To see what is installed: python -m %s status" % kind.MODULE)
    return record


def _stored_archive(record, kind=_THIS):
    try:
        data = _read_archive(os.path.join(record["folder"], kind.ARCHIVE_NAME))
        kind.split_archive(data)
    except FetchError:
        return None
    return data


def _install(folder, data, names, compiler, compiler_version, command, show, kind=_THIS):
    """Make a new build, test it, and only then name it in the record."""
    from .selftest import TestFailed

    sources = kind.source_files(kind.split_archive(data, command), names)
    files = [kind.ARCHIVE_NAME, kind.RECORD_NAME] + [_executable("", program) for program in sources]
    files += sorted("source/" + name for texts, _ in sources.values() for name in list(texts) + _module_files(texts))
    build = tempfile.mkdtemp(prefix=kind.BUILD_PREFIX, dir=folder)  # only the user can read it
    try:
        with open(os.path.join(build, kind.MARKER), "w", encoding="utf-8") as handle:
            handle.write(kind.READ_ME + "\n" + FILE_LIST + "\n".join(files) + "\n")
        with open(os.path.join(build, kind.ARCHIVE_NAME), "wb") as handle:
            handle.write(data)
        show("Compile with %s" % compiler_version)
        options = _compile(compiler, build, sources)
        record = {
            "build": os.path.basename(build),
            "corrections": names,
            "left_out": _left_out(names, kind),
            "corrections_version": kind.corrections.version(),
            "archive": kind.ARCHIVE_URL,
            "archive_sha256": kind.ARCHIVE_SHA256,
            "compiler": compiler,
            "compiler_version": compiler_version,
            "options": options,
            "system": platform.platform(),
            "date": datetime.datetime.now().strftime("%Y-%m-%d %H:%M:%S"),
        }
        show("Test the programs")
        try:
            record["test"] = kind.test(dict(record, folder=build))
        except TestFailed as error:
            raise FetchError(
                "The new programs do not give the right numbers, so they were deleted: %s\n"
                "Please report this at https://github.com/Liam-Deacon/phaseshifts/issues with the line '%s'."
                % (error, compiler_version)
            ) from error
        show("  " + record["test"])
        new = os.path.join(build, kind.RECORD_NAME)
        with open(new, "w", encoding="utf-8") as handle:
            handle.write("" + json.dumps(record, indent=2, sort_keys=True) + "\n")
        os.replace(new, os.path.join(folder, kind.RECORD_NAME))
    except BaseException:
        shutil.rmtree(build, ignore_errors=True)
        raise
    return record


def remove(show=print, kind=_THIS):
    """
    Delete the programs, the archive and the record. Other files in the folder are not touched.

    Parameters
    ----------
    show : function
        It gets each line of text for the user.
    kind : module
        The module with the constants of the programs, by default those of Barbieri and Van Hove.

    Raises
    ------
    FetchError
        If a file could not be deleted.
    """
    folder = programs_folder(kind)
    if not os.path.isdir(folder) or not any(
        name in (kind.RECORD_NAME, kind.LOCK_NAME) or _is_build(os.path.join(folder, name), kind)
        for name in os.listdir(folder)
    ):
        show("There are no programs in %s" % folder)
        return
    try:
        with _lock(folder, show, kind):
            with contextlib.suppress(FileNotFoundError):
                os.remove(os.path.join(folder, kind.RECORD_NAME))
            _delete_builds(folder, kind=kind)
            lock = os.path.join(folder, kind.LOCK_NAME)
            left = [n for n in os.listdir(folder) if n != kind.LOCK_NAME or os.path.getsize(lock)]
    except OSError as error:
        raise FetchError("The programs in '%s' could not be deleted: %s" % (folder, error)) from error
    show("The programs in %s are deleted." % folder)
    if left:
        show("These files are still there: %s" % ", ".join(sorted(left)))
