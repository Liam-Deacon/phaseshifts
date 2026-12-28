"""Check that no file and no text of the old programs is in the wheel and in the source archive.

python tools/check_archives.py                 build both archives in a temporary folder and check them
python tools/check_archives.py FILE ...        check these archives, or the files below a folder
python tools/check_archives.py --texts OLD     compare each run of words with the old texts themselves
python tools/check_archives.py --add FILE ...  add the texts of these files to tools/old_texts.sums
python tools/check_archives.py --own FILE ...  these texts are allowed, take them out of tools/old_texts.sums

The programs of Barbieri and Van Hove and EEASiSSS are not a part of this package. The user gets them from the authors.
tools/old_texts.sums has check sums of runs of 8 words, names and numbers in these programs, in their guides, in the
supplement of the article with EEASiSSS of 2021, in the old documentation pages with the texts of other authors, and in
the old Python translations of the programs. It has only each fourth run, because a complete list would be a hidden
copy: who knows seven words can try all words for the eighth, and so on, and reads the text. With this list a copy of 11
or more words is found if each run in it counts (see runs), but some copies of one short line are not found.

So please use --texts before a release. It compares each run of 8 words, also those which repeat their words or are only
numbers. What may be equal is in ALLOWED: citations, and tables with the same numbers. OLD is a file, a zip file or a
folder, for example phshift2007.zip, which "phaseshifts fetch-bvh" keeps in the folder of the programs. A test does the
same for this archive if the programs are installed. No check finds a translation into another language or the same
sentence in other words.
"""

import argparse
import base64
import hashlib
import os
import re
import subprocess  # nosec B404
import sys
import tarfile
import tempfile
import zipfile

HERE = os.path.dirname(os.path.abspath(__file__))
SUMS = os.path.join(HERE, "old_texts.sums")
LENGTH = 8  # words, names and numbers in a run
STEP = 4  # each fourth run has a check sum. With less the texts could be read from the list
SIZE = 5  # bytes of each check sum, so that a wrong hit is unlikely
ALLOWED = (  # these runs can be equal in the comparison with --texts
    "a barbieri and m a van hove private|barbieri and m a van hove private communication",
    "k schwarz phys rev b 5 2466 1972|j rundgren phys rev b 68 125405 2003",
    "elastic electron atom scattering in solids and solid|electron atom scattering in solids and solid surfaces",
    r".*\b[0-3] [0-3] [0-3] 5 1 \d+\b.*",  # a shell of an atom: l, m, j and the number of electrons
    r".*\b0 0+ 0 0+\b.*|0003 0000.*|0005 0000.*",  # numbers of a cell or of a table with phase shifts
    "20 0000 5 0000 57 12 20 0000|a 0 4 0 5 0 0005 100|d 15 8 d 15 8 i 5",  # formats which the programs read
    "([12] ){7}[12]|1 2 3 4 5 6 7 8",
)
ELEMENTS = (  # each run of these names is allowed too
    "HHeLiBeBCNOFNeNaMgAlSiPSClArKCaScTiVCrMnFeCoNiCuZnGaGeAsSeBrKrRbSrYZrNbMoTcRuRhPdAgCdInSnSbTeIXeCsBa"
    "LaCePrNdPmSmEuGdTbDyHoErTmYbLuHfTaWReOsIrPtAuHgTlPbBiPoAtRnFrRaAcThPaUNpPuAmCmBkCfEsFmMdNoLr"
)
FORBIDDEN = (
    r"\.(f|for|ftn|f77|f90|f95|pyf|c|h|o|a|obj|lib|mod|so|pyd|dll|dylib|exe|wasm|zip|tar|t?gz)$"  # code and programs
    r"|psprog|(^|/)phsh[0-3](cav|wil|rel)?$|(^|/)phshift2007\.(txt|zip)$|(^|/)CMakeLists\.txt$"
)


def every_run(text):
    """Return the texts of all runs."""
    text = re.sub(r"(?m)^[cC*!](?=\s)", " ", text)  # the sign for a comment in Fortran
    tokens = re.findall(r"[a-z]+|\d+", text.lower())
    return [" ".join(tokens[index : index + LENGTH]) for index in range(len(tokens) - LENGTH + 1)]


def runs(text):
    """Return the position, the check sum and the text of each run. Runs of numbers only are not text."""
    for index, joined in enumerate(every_run(text)):
        run = joined.split(" ")
        if len(set(run)) > LENGTH // 2 and len(set(token for token in run if token.isalpha())) > 2:
            yield index, hashlib.sha256(joined.encode()).digest()[:SIZE], joined


def choose(text):
    """Return the check sums for the list. Between two of them are always at least three other runs."""
    last, chosen = -STEP, set()
    for index, value, _ in runs(text):
        if index - last >= STEP:
            last = index
            chosen.add(value)
    return chosen


def read_texts(path):
    """Return all runs in a file, in a zip file or in the files of a folder, without those which are ALLOWED."""
    if os.path.isdir(path):
        return {run for name in sorted(os.listdir(path)) for run in read_texts(os.path.join(path, name))}
    if zipfile.is_zipfile(path):
        with zipfile.ZipFile(path) as archive:
            contents = [archive.read(name) for name in archive.namelist()]
    else:
        with open(path, "rb") as handle:
            contents = [handle.read()]
    found = {run for content in contents for run in every_run(content.decode("latin-1"))}
    allowed, elements = re.compile("|".join(ALLOWED)), " ".join(re.findall("[A-Z][a-z]?", ELEMENTS)).lower()
    return {run for run in found if run not in elements and not allowed.fullmatch(run)}


def read_sums(filename=SUMS):
    """Return the check sums in the list."""
    with open(filename) as handle:
        data = base64.b85decode("".join(line.strip() for line in handle if not line.startswith("# ")))
    return {data[index : index + SIZE] for index in range(0, len(data), SIZE)}


def write_sums(sums, filename=SUMS):
    """Write the list of the check sums."""
    text = base64.b85encode(b"".join(sorted(sums))).decode()
    with open(filename, "w") as handle:
        handle.write("# check sums for check_archives.py, %i runs of %i words\n" % (len(sums), LENGTH))
        handle.writelines(text[index : index + 120] + "\n" for index in range(0, len(text), 120))


def read_files(path):
    """Yield the name and the content of each file in an archive or below a folder."""
    if os.path.isdir(path):
        for folder, folders, names in os.walk(path):
            folders[:] = [name for name in folders if name not in (".git", "__pycache__", "_build")]
            for name in names:
                with open(os.path.join(folder, name), "rb") as handle:
                    yield os.path.relpath(os.path.join(folder, name), path).replace(os.sep, "/"), handle.read()
    elif path.endswith(".whl"):
        with zipfile.ZipFile(path) as archive:
            for name in archive.namelist():
                yield name, archive.read(name)
    else:
        with tarfile.open(path) as archive:
            for member in archive.getmembers():
                if member.isfile():
                    yield member.name, archive.extractfile(member).read()
                elif not member.isdir():
                    yield member.name, b"\0"  # a link


def check(path, sums, texts=()):
    """Return a list of sentences, one for each problem. ``texts`` has all runs of old texts, see read_texts."""
    problems = []
    if path.endswith(".whl") and not path.endswith("-py3-none-any.whl"):
        problems.append("%s: the name of the wheel is not one of a pure Python package" % os.path.basename(path))
    files = list(read_files(path))
    if not files:
        problems.append("%s is empty" % path)
    for name, content in files:
        if re.search(FORBIDDEN, name, re.IGNORECASE):
            problems.append("%s: a file with this name is not allowed" % name)
        if b"\0" in content:
            if not (name.endswith(".png") and content.startswith(b"\x89PNG")):
                problems.append("%s: this binary file is not known" % name)
            continue
        content = content.decode("latin-1")
        found = [text for _, value, text in runs(content) if value in sums]
        found += [run for run in every_run(content) if run in texts] if texts else []
        if found:
            problems.append(
                "%s: %i runs of words are in the old texts, the first is: %s" % (name, len(found), found[0])
            )
    return problems


def main(argv=None):
    """Check the archives, or change the list. Return 1 if there is a problem."""
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("paths", nargs="*", metavar="FILE", help="a wheel, a source archive or a folder")
    parser.add_argument("--add", action="store_true", help="add the texts of these files to the check sums")
    parser.add_argument("--texts", action="append", default=[], metavar="OLD", help="compare with these texts too")
    parser.add_argument("--own", action="store_true", help="take the texts of these files out of the check sums")
    args = parser.parse_args(argv)
    if args.add or args.own:
        sums = read_sums() if os.path.exists(SUMS) else set()
        for path in args.paths:
            with open(path, "rb") as handle:
                text = handle.read().decode("latin-1")
            if args.add:
                sums |= choose(text)
            else:
                sums.difference_update(value for _, value, _ in runs(text))
        write_sums(sums)
        return 0
    folder = None
    if not args.paths:
        folder = tempfile.TemporaryDirectory()
        command = [sys.executable, "-m", "build", "--outdir", folder.name, os.path.dirname(HERE)]
        subprocess.check_call(command)  # nosec B603
        args.paths = sorted(os.path.join(folder.name, name) for name in os.listdir(folder.name))
    problems, sums = [], read_sums()
    texts = {run for path in args.texts for run in read_texts(path)}
    for path in args.paths:
        print("%s, %i bytes" % (path, os.path.getsize(path)))
        problems += check(path, sums, texts)
    for problem in problems:
        print(problem)
    print("%i problems" % len(problems))
    if folder:
        folder.cleanup()
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
