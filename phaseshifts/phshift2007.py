"""
Copy the official package phshift2007 and its programs into a folder.

The functions are those of the versions before 1.0. They now use the installation of ``phaseshifts fetch-bvh``. If there
is none, they start it. It shows the terms of the authors, asks, checks the archive and compiles the programs with the
corrections of this package.
"""

import argparse
import hashlib
import os
import os.path
import shutil
import sys
import zipfile

from phaseshifts import bvh, conphas
from phaseshifts._compat import NotOffered
from phaseshifts.bvh.corrections import CORRECTIONS
from phaseshifts.utils import replace_files

PHSHIFT2007_DOWNLOAD_URL = "https://www.icts.hkbu.edu.hk/VanHove_files/leed/phshift2007.zip"
PHSHIFT2007_SHA256 = "ffb217013db5b017af46a24002410fb81e2961e2c2b41d4cfe3e1a77e19f7d68"
DEFAULT_DIRPATH = "."

_OLD_COMPILER_NAMES = (
    "BASE_GFORTRAN_FLAGS",
    "COMPILER_FLAGS",
    "COVERAGE_ENV_VAR",
    "COVERAGE_FLAGS",
    "WINDOWS_INCOMPATIBLE_FLAGS",
)


def __getattr__(name):
    if name in _OLD_COMPILER_NAMES:
        raise NotOffered(
            "phaseshifts.phshift2007.%s is not offered since version 1.0, because this module does not compile any "
            "more. phaseshifts.bvh.installed() has the compiler and the options of the installed programs." % name
        )
    raise AttributeError("module %r has no attribute %r" % (__name__, name))


def _installation():
    """Return the record of the installed programs. Without them start the fetch, which asks the user."""
    return bvh.installed() or bvh.fetch()


def _put(files):
    """
    Write a list of (path, content). A file which is there with another content is an error, and nothing is written.

    So a Fortran file which the user has edited stays.
    """
    new = []
    for path, content in files:
        if os.path.lexists(path):
            with open(path, "rb") as handle:
                if handle.read() == content:
                    continue
            raise FileExistsError("'%s' is there with another content. Please move it or use another folder" % path)
        new.append((path, conphas._writer(content)))
    replace_files(new)


def _read(path):
    with open(path, "rb") as handle:
        return handle.read()


def download_phshift2007(dirpath=DEFAULT_DIRPATH):
    # type: (str) -> str
    """Copy the official archive of the installation into a folder, and return its path."""
    archive = os.path.join(_installation()["folder"], "phshift2007.zip")
    os.makedirs(dirpath, exist_ok=True)
    zipfile_path = os.path.join(dirpath, "phshift2007.zip")
    _put([(zipfile_path, _read(archive))])
    return zipfile_path


def unzip_phshift2007(zipfile_path, dirpath=DEFAULT_DIRPATH):
    # type: (str, str) -> None
    """Unzip the official archive. Another file is an error, and nothing is written."""
    check_sum = hashlib.sha256(_read(zipfile_path)).hexdigest()
    if check_sum != PHSHIFT2007_SHA256:
        raise ValueError("'%s' is not the official archive, its check sum (SHA-256) is %s" % (zipfile_path, check_sum))
    with zipfile.ZipFile(zipfile_path, mode="r") as zip_ref:
        _put([(os.path.join(dirpath, name), zip_ref.read(name)) for name in zip_ref.namelist()])


def _extract_fortran_programs_from_ab_file(ab_filepath, output_dirpath=None):
    """Write the Fortran programs of an .ab file of phshift2007.zip into single files. Return their names."""
    with open(ab_filepath, encoding="ascii") as fp_in:
        lines = fp_in.readlines()[3:]  # skip first three comment lines
        prog_marker = "C  program "
        program_start_lines = [i for i, line in enumerate(lines) if line.startswith(prog_marker)]
        programs, texts = {}, []
        for i, marker in enumerate(program_start_lines):
            prog_name = lines[marker].lstrip(prog_marker).lower().strip("\n").strip("\r")
            filename = os.path.join(output_dirpath or os.path.dirname(ab_filepath), prog_name)
            end = (program_start_lines + [len(lines) + 1])[i + 1] - 1
            texts.append((filename, "".join(lines[marker - 1 : end]).replace("\n", os.linesep).encode("ascii")))
            programs[prog_name] = filename
        _put(texts)
        return programs


def extract_phshift2007(dirpath=DEFAULT_DIRPATH):
    """Write the Fortran programs of phshift2007.zip into single files. The .ab files must be in this folder."""
    for filename in ("psprog.ab3", "psprog.ab4"):
        filepath = os.path.join(dirpath, filename)
        print(_extract_fortran_programs_from_ab_file(filepath, dirpath))


def compile_phshift2007(dirpath=DEFAULT_DIRPATH):
    """
    Copy the compiled programs of the installation into a folder.

    They have only the corrections which are made in the Fortran files, without those which the user left out. The
    functions of :py:mod:`phaseshifts.bvh` make the other ones, for example the right muffin-tin zero, and check the
    input.
    """
    record = bvh.programs.require() if bvh.installed() else bvh.fetch()  # programs of an older version are an error
    folder = record["folder"]
    ending = ".exe" if os.name == "nt" else ""
    names = [program + ending for program in ("phsh0", "phsh1", "phsh2cav", "phsh2wil", "phsh2rel")]
    _put([(os.path.join(dirpath, name), _read(os.path.join(folder, name))) for name in names])
    for name in names:
        shutil.copymode(os.path.join(folder, name), os.path.join(dirpath, name))
        print("Compiled %s" % os.path.join(dirpath, name))
    print("There is no program phsh3. Use phaseshifts.conphas for its work.")
    # the program only ends the sphere at its radius if phaseshifts.bvh gives it the potential for this mesh
    used = [c.name for c in CORRECTIONS if c.name in record["corrections"] and c.edits and c.name != "sphere-radius"]
    missing = [c.name for c in CORRECTIONS if c.default and c.name not in used]
    print(
        "Without this package the programs do not check their input, and they do not have these corrections: %s. "
        "Use 'phsh' or phaseshifts.bvh for results with all corrections." % ", ".join(missing)
    )


def do_action(action, output_dirpath=DEFAULT_DIRPATH):
    """Perform the specified action."""
    zipfile_path = os.path.join(output_dirpath, "phshift2007.zip")
    if action in ("download", "all"):
        zipfile_path = download_phshift2007(output_dirpath)
        print("Downloaded phshift2007 to {}".format(zipfile_path))

    if action in ("unzip", "all"):
        unzip_phshift2007(zipfile_path, output_dirpath)
        print("Unzipped phshift2007 to {}".format(output_dirpath))

    if action in ("extract", "all"):
        extract_phshift2007(output_dirpath)
        print("Extracted phshift2007 Fortran programs to {}".format(output_dirpath))

    if action in ("compile", "all"):
        compile_phshift2007(output_dirpath)
        print("Compiled phshift2007 Fortran programs to {}".format(output_dirpath))


def get_parser():
    # type: () -> argparse.ArgumentParser
    """Get the parser object for the script."""
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output-dirpath",
        type=str,
        default=DEFAULT_DIRPATH,
        help="The directory path to download and extract phshift2007 to.",
    )
    parser.add_argument(
        "--action",
        type=str,
        default="all",
        choices=["download", "unzip", "extract", "compile", "all"],
        help="The action to perform [default %(default)s].",
    )
    return parser


def main(argv=None):
    """Run the command ``phshift2007``."""
    parser = get_parser()
    args, _ = parser.parse_known_args(argv or sys.argv)
    try:
        do_action(action=args.action, output_dirpath=args.output_dirpath)
    except (RuntimeError, FileExistsError) as error:  # the text says what to do
        sys.exit(str(error))


if __name__ == "__main__":
    main()
