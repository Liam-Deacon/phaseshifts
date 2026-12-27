"""
Correct, compile and remove EEASiSSS of 2021 by J. Rundgren.

The user gets the file from the page of the publisher, because this page does not allow programs to fetch files. The
command ``phaseshifts fetch-eeasisss`` says how, and with ``--from FILE`` it builds the programs. The build, the record
and the lock are those of :mod:`phaseshifts.bvh.programs`. Only the names and the texts are different.
"""

import hashlib
import sys

from ..bvh import programs as _shared
from ..bvh.programs import FetchError, ProgramsNotInstalled  # noqa: F401
from . import corrections

ARTICLE = "J. Rundgren, B. E. Sernelius and W. Moritz, J. Phys. Commun. 5, 105012 (2021)"
VERSION = "EEASiSSS of 28 March 2021"
TERMS_URL = "https://iopscience.iop.org/article/10.1088/2399-6528/ac2c31/data"
ARCHIVE_URL = TERMS_URL
ARCHIVE_SHA256 = "af4442e13cc0f507f3844f5fe084822ef58776df458ae9e8b0056be76a4b88f4"
ARCHIVE_NAME = "eeasisss-2021.txt"
ARCHIVE_SIZE = 212887

TITLE = "EEASiSSS of 2021"
MODULE = "phaseshifts.eeasisss"
PROGRAMS = tuple(corrections.PROGRAMS)
FOLDER_VARIABLE, FOLDER_NAME = "PHASESHIFTS_EEASISSS_DIR", "eeasisss"
BUILD_PREFIX = "phaseshifts-eeasisss-"
RECORD_NAME = "phaseshifts-eeasisss.json"
LOCK_NAME = "phaseshifts-eeasisss.lock"
MARKER = "READ_ME.txt"  # each build has this file
FETCH_COMMAND = "phaseshifts fetch-eeasisss"  # the same as "python -m phaseshifts.eeasisss fetch"
FILE_BY_HAND = True

NOT_INSTALLED = """\
EEASiSSS of 2021 is not installed in '{folder}'.
It is not a part of this package. To see how to get it, type:
  {command}"""

STEPS = """\
EEASiSSS of 2021 is the first supplement of an article with free access. Nothing was fetched, because the page of the
publisher does not allow programs to fetch files. You can get it by hand:

  1. Open {url}
  2. Save the first supplement, a text of {size} bytes with the program.
  3. Type:  {command} --from FILE

This shows the terms and the corrections, asks, compiles the program on this computer and runs a test.
It needs the compiler gfortran. The densities of the atoms come from another program: phaseshifts fetch-bvh
""".format(
    url=ARCHIVE_URL, size=ARCHIVE_SIZE, command=FETCH_COMMAND
)

TERMS = """\
EEASiSSS calculates muffin-tin potentials and phase shifts for LEED. It is not a part of phaseshifts.

  Author:    J. Rundgren, version of 28 March 2021. Some routines in it are from other authors.
  From:      {url}
             supplement 1 of {article}
  Terms:     the author published it as free software under the GNU General Public License.

  - The programs which are made here are for you. phaseshifts does not share them.
  - Please cite the article if you publish results.

This command checks the file, makes the corrections below, compiles the program on this computer and runs a test.
The corrections are ours and not from the author, and the author does not support phaseshifts. The corrections change
results. ViPErLEED has another version of EEASiSSS (2006), which gives other numbers.
""".format(
    url=ARCHIVE_URL, article=ARTICLE
)

READ_ME = """\
This folder was made by the command "{command}" of the Python package phaseshifts.

It has EEASiSSS by J. Rundgren, from supplement 1 of {article},
{url}
with the corrections which are named in the file phaseshifts-eeasisss.json. The author published it under the GNU
General Public License. Please cite the article if you publish results.

To remove it, type: python -m phaseshifts.eeasisss remove
""".format(
    command=FETCH_COMMAND, article=ARTICLE, url=ARCHIVE_URL
)

_THIS = sys.modules[__name__]


def test(record):
    """Test a new build. Return a line with the result, or raise ``TestFailed``."""
    from . import selftest

    return selftest.run(record)


def _download(command):
    raise FetchError(STEPS)


def split_archive(data, command=FETCH_COMMAND):
    """Check the bytes of the supplement and return the text of its four parts. Nothing is written."""
    found = hashlib.sha256(data).hexdigest()
    if found != ARCHIVE_SHA256:
        raise FetchError(
            "This is not supplement 1 of the article, or it is damaged. It was not used.\n"
            "  check sum (SHA-256): %s, %i bytes\n  expected:            %s, %i bytes\n"
            "The page of the publisher has more than one file. Our corrections only fit this one.\n\n%s"
            % (found, len(data), ARCHIVE_SHA256, ARCHIVE_SIZE, STEPS)
        )
    lines = data.decode("utf-8").replace("\r\n", "\n").split("\n")
    return {name: "\n".join(lines[a - 1 : b - 1]) + "\n" for name, (a, b, _) in corrections.PARTS.items()}


def source_files(texts, names):
    """Return for each program its corrected files {name: text} and the options of the compiler."""
    return {
        program: ({name: corrections.correct(name, texts[name], names) for name in files}, corrections.FLAGS)
        for program, files in corrections.PROGRAMS.items()
    }


def installed():
    """Return what is installed as a dictionary, or None. See :func:`phaseshifts.bvh.installed`."""
    return _shared.installed(_THIS)


def require():
    """Return the record of the installation. Raise ProgramsNotInstalled with the command if there is none."""
    return _shared.require(_THIS)


def fetch(source=None, yes=False, uncorrected=False, without=(), force=False, show=print, extra=()):
    """
    Correct, compile and test the programs in the file ``source``. Return the same dictionary as :func:`installed`.

    Without ``source`` this only says how to get the file, and returns None. After the first time the file is there,
    and ``source`` is only needed if it is another one. The other arguments are those of
    :func:`phaseshifts.bvh.fetch`.
    """
    if source is None and installed() is None:
        show(STEPS)
        return None
    return _shared.fetch(source, yes, uncorrected, without, force, show, extra, _THIS)


def remove(show=print):
    """Delete the programs, the supplement and the record. Other files in the folder are not touched."""
    _shared.remove(show, _THIS)
