"""
Run the programs of Barbieri and Van Hove.

Each call starts the compiled program in its own process in a new temporary folder. The program only sees short names of
files in this folder. The files of the caller are written at the end, if there is a result. So an error of the program
cannot end Python, and it leaves the files and the folder of the caller as they were.
"""

import copy
import os
import re
import shutil
import tempfile
import warnings
from collections import namedtuple

import numpy as np

from ..elements import ELEMENTS
from ..utils import check_different, check_writable, replace_files, same_file
from . import atom, crystal as _crystal, programs
from .errors import ProgramError
from .formats import Reader, column, fields

TIME_LIMIT = 1800  # seconds for one run of a program
HARTREE_EV = 27.21  # the value in the programs
MAX_ENERGIES, MAX_L, MAX_RADII = 250, 17, 340  # of the relativistic program
OPEN_SHELLS = "open-shells"
# Atoms need up to 74 rounds, those which only settle with the correction "moving-nodes" up to 368, and all of them
# about 11 / ratio for a small mixing ratio
ROUNDS = 500
NOTE = "(phsh0 with %s)" % OPEN_SHELLS  # in line 2 of a density
NOT_CERTAIN = OPEN_SHELLS + " not certain"
CHARGED_ATOMS = "https://phaseshifts.readthedocs.io/en/latest/fetching_the_programs.html#charged-atoms"

_PhaseShifts = namedtuple("_PhaseShifts", "name energies phases spin_up spin_down corrections")


class PhaseShifts(_PhaseShifts):
    """
    The phase shifts of one atom type.

    Parameters
    ----------
    name : str
        The text of the potential file. ``phsh_wil`` has no names and gives "type 1" and so on.
    energies : numpy.ndarray
        The energies in eV above the muffin-tin zero.
    phases : numpy.ndarray
        The phase shifts in rad, one row for each energy and one column for each l from 0. The relativistic program
        gives the mean of both spins.
    spin_up, spin_down : numpy.ndarray or None
        The phases for j = l + 1/2 and j = l - 1/2. ``spin_down`` is on the branch next to ``spin_up``.
    corrections : str
        Empty, or a text like "uncorrected" if the programs were built without some of the corrections. A density
        which has not all of them, or does not say it, is also in this text.
    """

    __slots__ = ()


class Number(float):
    """
    A number in Rydberg. ``corrections`` is the same as in :class:`PhaseShifts`.

    ``charged`` is True if an atom of the crystal has a charge. There was a warning about it then.
    """

    corrections, charged = "", False
    _told: "frozenset[str]" = frozenset()  # the names in the warning


class Status(int):
    """The status 0 of a calculation without an error. ``corrections`` is the same as in :class:`PhaseShifts`."""

    corrections = ""


def _with_mark(result, mark):
    result.corrections = mark
    return result


# ---------------------------------------------------------------------------------------------------------------------
# files of the caller


def _name(name, default=None):
    """Return the path. Old scripts pad the names with blanks, and a blank name means the default name."""
    if name is None:
        return None
    name = os.fsdecode(name)
    return name if os.path.lexists(name) else name.rstrip() or default


def _read(path):
    with open(path, "rb") as handle:
        return handle.read().decode("latin-1").replace("\r\n", "\n")


def _check_outputs(inputs, outputs):
    """Raise an error before the calculation if a result cannot be written or would replace an input."""
    outputs = [path for path in outputs if path is not None]
    for path in outputs:
        folder = os.path.dirname(path) or os.curdir
        if not os.path.isdir(folder):
            raise OSError("The folder of the output file '%s' does not exist." % path)
        check_writable(path)
        if any(same_file(path, other) for other in inputs):
            raise ValueError("The output file '%s' is also an input file. No file was written." % path)
    check_different(outputs)


def _write(path, text):
    _write_all([(path, text)])


def _write_all(files):
    """Write a list of (path, text), but not those without a path. If this fails, all old files are still there."""

    def writer(text):
        def write(name):
            with open(name, "wb") as handle:
                handle.write(text.encode("latin-1", "replace"))

        return write

    replace_files([(path, writer(text)) for path, text in files if path is not None])


# ---------------------------------------------------------------------------------------------------------------------
# one run of a program


def _reason(error):
    """Return the important part of the last lines of a Fortran program."""
    if isinstance(error.status, int) and error.status < 0:
        return "the program crashed with the signal %i" % -error.status
    lines = [line.strip() for line in error.lines]
    for index, line in enumerate(lines):
        if line.lower().startswith("fortran runtime error"):
            place = [text for text in lines[max(0, index - 2) : index] if text.lower().startswith("at line")]
            return " ".join([line] + ["(%s)" % text for text in place])
    return "the exit status is %s%s" % (error.status, ", last line: " + lines[-1] if lines and lines[-1] else "")


def _calculate(record, program, files, answer="", watch=None):
    """Run a program with input files {name: text}. Return the texts of all files in its folder and what it writes."""
    folder = tempfile.mkdtemp(prefix="phaseshifts-")
    try:
        for name, text in files.items():
            _write(os.path.join(folder, name), text)
        lines = _start(record, program, folder, answer, watch)
        # a text which phsh2rel never sets has zero bytes in its log
        names = [name for name in os.listdir(folder) if name not in files]
        results = dict((name, _read(os.path.join(folder, name)).replace("\0", " ")) for name in names)
        return results, lines
    finally:
        shutil.rmtree(folder, ignore_errors=True)


def _start(record, program, folder, answer="", watch=None, arguments=(), kind=programs):
    """Run a program in a folder with its input files, and return the lines which it writes."""
    command = [programs._executable(record["folder"], program)] + list(arguments)
    try:
        return programs.run_process(command, folder, answer, TIME_LIMIT, watch)
    except programs.ProcessFailed as error:
        # macOS kills a program if its file is deleted while it starts
        killed = isinstance(error.status, int) and error.status < 0
        current = _built_again(record, command[0], kind) if killed else None
        if current:
            return _start(current, program, folder, answer, watch, arguments, kind)
        name = os.path.splitext(program)[0]
        raise ProgramError("%s has no result: %s." % (name, _reason(error)), 1, error.lines[-20:]) from error
    except OSError as error:
        current = _built_again(record, command[0], kind)
        if current:
            return _start(current, program, folder, answer, watch, arguments, kind)
        raise programs.ProgramsNotInstalled(
            "The program '%s' does not start: %s.\nIt was built on %s. To build it again, type:\n  %s --force"
            % (command[0], error, record.get("system"), kind.FETCH_COMMAND)
        ) from error


def _built_again(record, executable, kind=programs):
    """Return the record of the new build if the same programs were built again since our start and the old are gone."""
    current = None if os.path.exists(executable) else programs.installed(kind)
    return current if current and _same_build(current, record) else None


def _same_build(new, old):
    return new["folder"] != old["folder"] and all(
        new[key] == old[key] for key in ("corrections", "corrections_version")
    )


def _mark(record, kind=programs, source=""):
    """
    Return the mark of a build without all corrections, and warn the user.

    ``source`` is an input file of the calculation. The marks in it are added.
    """
    mark = programs.mark(record, kind)
    if mark:
        warnings.warn(
            "The phase shift programs in '%s' were built %s%s. The results are only for comparisons."
            % (record["folder"], "" if mark.startswith("without") else "as ", mark),
            stacklevel=3,
        )
    return _join([mark] + _marks(source))


def _join(marks):
    """Return one text for all marks, with "; " between them. Marks for the same reason are one, with all files."""
    found = {}
    for mark in filter(None, marks):
        reason, names = re.match(r"(.* in |.* certain: |.*)(.*)", mark).groups()
        found.setdefault(reason, {}).update(dict.fromkeys(filter(None, names.split(", "))))
    return "; ".join(reason + ", ".join(names) for reason, names in found.items())


def _marks(text):
    """Return the marks in the names or titles of a file."""
    found = re.findall(r"\((not corrected[^()]*|%s[^()]*)\)" % NOT_CERTAIN, text)
    return [re.sub("^not corrected", "uncorrected", re.sub("^not corrected: ", "without ", mark)) for mark in found]


def density_marks(title):
    """
    Return the marks for a density with this title, or an empty list. The title is None if phsh0 did not write the file.

    Only the complete note says that the correction is there. Files of older versions and from other sources have none.
    """
    marks = _marks(title or "")
    known = title is None or NOTE in title or any(OPEN_SHELLS in mark or mark == "uncorrected" for mark in marks)
    return marks if known else marks + [NOT_CERTAIN]


def density_warning(mark, symbol, path):
    """Return the message for the user about a density with this mark."""
    if mark == NOT_CERTAIN:
        return (
            "The density of %s in '%s' does not say if it has the correction open-shells. If it is from phsh0 and from "
            "a version before 1.0.1, a partly filled shell is wrong in it. Then delete the file and calculate again. "
            "A density from another source can stay." % (symbol, path)
        )
    return "The density of %s in '%s' is from programs which were built %s. Delete the file and calculate again." % (
        symbol,
        path,
        mark if mark.startswith("without") else "as " + mark,
    )


def _mark_lines(text, mark, *places):
    """Add the mark to the lines with these numbers. They have a name of 16 letters or a title, and then free space."""
    lines = text.split("\n")
    short = re.sub("(^|; )uncorrected", r"\1not corrected", re.sub("(^|; )without ", r"\1not corrected: ", mark))
    for place in places if mark else ():
        lines[place] = "%s (%s)" % (lines[place].rstrip().ljust(16), short.replace("; ", ") ("))
    return "\n".join(lines)


def _mark_phases(text, mark):
    """Add the mark to all titles in a file with phases. A title still ends with the name of the atom."""
    lines = text.split("\n")
    for number, line in enumerate(lines):
        if mark and line.strip()[:1].isalpha():
            title, separator, name = line.partition(" FOR ")
            lines[number] = _mark_lines(title, mark, 0) + separator + name
    return "\n".join(lines)


def _mark_plot(text, mark):
    """Add the mark to the title of a plot. phsh2rel writes no title, but the other programs do."""
    if mark and not text.startswith("TitleText:"):
        text = "TitleText: PHASE SHIFTS\n" + text
    return _mark_lines(text, mark, 0)


def _finish_log(text, mark, messages, path):
    """Return the text of the log with the mark and the warnings. The warnings go to Python if there is no log."""
    for part in reversed(mark.split("; ") if mark else []):
        start = "" if part.startswith(NOT_CERTAIN) or " in " in part else "the programs were built "
        text = " CORRECTIONS: %s%s.\n" % (start, part) + text
    if messages and not text.endswith("\n"):
        text += "\n"
    for message in messages:
        text += " WARNING: %s\n" % message
        if path is None:
            warnings.warn(message, stacklevel=3)
    return text


def _input_error(error, path):
    return ProgramError("The input file '%s' cannot be used: %s." % (path, str(error).rstrip(".")))


# ---------------------------------------------------------------------------------------------------------------------
# the atom


def _limit_of_rounds(task):
    """Return a function which gets each line of phsh0, and stops it if the atom does not settle."""
    state = {"calculation": -1, "rounds": 0, "settled": True}

    def watch(line):
        # the program writes a line with the largest change and the energy after each round, and has no limit
        if "N L M J S OCC" in line:
            state.update(calculation=state["calculation"] + 1, rounds=0, settled=False)
        elif "TOTAL ENERGY" in line or "PLEASE ENTER" in line:
            state.update(rounds=0, settled=True)  # the atom is ready. Each later command has its own count
        elif re.match(r"^\s*[-+\d.*NaINfity]+\s+[-+\d.*NaINfity]+\s*$", line):
            state["rounds"] += 1
            if state["settled"]:
                if state["rounds"] > ROUNDS:  # it halves an interval, which needs about 40 lines
                    raise ProgramError("The command 'f' of the atomic program finds no radius.", atom.NO_CONVERGENCE)
                return
            ratio, points, tolerance = task.calculations[state["calculation"]]
            if state["rounds"] > max(ROUNDS, min(100 / ratio, 1e6)):
                raise atom.not_settled(state["rounds"], points, tolerance)

    return watch


def hartfock(input_file, _record=None, _inputs=(), _folder=""):
    """
    Calculate the electrons of an atom with the program phsh0 of Barbieri and Van Hove (by E. L. Shirley).

    The input file has the names of the files for the densities. They are written if there was no error.

    Parameters
    ----------
    input_file : str
        The path of the input file, see :meth:`phaseshifts.atorb.Atorb.gen_input`. An empty name means "atorb".
    _record : dict, optional
        Only for this package: the installed programs, as from :func:`installed`.
    _inputs : sequence of str, optional
        Only for this package: other files which the results must not replace.
    _folder : str, optional
        Only for this package: the folder for the results. By default this is the current folder.

    Returns
    -------
    int
        Always 0. The attribute ``corrections`` of this number is the same as in :class:`PhaseShifts`.

    Raises
    ------
    ProgramError
        If there is no result, for example because the levels do not settle.
    ProgramsNotInstalled
        If the programs are not installed.
    """
    record = _record or programs.require()
    path = _name(input_file, "atorb")
    source = _read(path)
    task = atom.AtomInput(source, "mixing" in record["corrections"])
    # the class Atorb gives a copy of the input file, and the folder for the results
    inputs, names = [path] + list(_inputs), [os.path.join(_folder, name) for _, name, _ in task.files]
    _check_outputs(inputs, names)
    mark = _mark(record)
    results, lines = _calculate(record, "phsh0.for", {"atorb": task.text}, watch=_limit_of_rounds(task))
    # after an error the program ends with one of these lines and the exit status 0, also behind the first density
    end = "\n".join(lines[-5:])
    if "CROSS AXIS" in end:
        raise atom.failed(atom.CROSSES)
    if "TOO STRONG FOR LEVEL" in end or any(short not in results for short, _, _ in task.files):
        raise atom.failed(atom.NO_SOLUTION, _level(lines))
    if "IS TOO BIG" in end:
        raise atom.failed(atom.CHARGE)
    densities = {short: results.pop(short) for short, _, _ in task.files}
    # the commands g, v and V write fort.10 and so on. These names are known only now
    extra = [os.path.join(_folder, name) for name in sorted(results)]
    _check_outputs(inputs, names + extra)
    texts = []
    for name, (short, _, charge) in zip(names, task.files):
        density = densities[short]
        rows = density.split("\n")
        if record["corrections"] and "*" in rows[3]:  # the program has no space for a charge of 100 or more
            rows[3] = rows[3][:35] + "%5.1f" % charge
        if any("N" in row or "*" in row for row in rows[4:]):
            raise atom.failed(atom.NO_SOLUTION, "The density is not a number.")
        note = NOTE if OPEN_SHELLS in record["corrections"] else "(phsh0)"
        rows[1] = "%s %s" % (rows[1].rstrip(), note)
        texts.append((name, _mark_lines("\n".join(rows), mark, 1)))
    _write_all(texts + list(zip(extra, map(results.get, sorted(results)))))
    return _with_mark(Status(0), mark)


def _level(lines):
    for line in reversed(lines):
        match = re.search(r"FOR LEVEL\s*:\s*(\d+)", line)
        if match:
            return "It is level %s of the input." % match.group(1)
    return ""


# ---------------------------------------------------------------------------------------------------------------------
# the potential


def cavpot(
    mtz_string,
    slab_flag,
    atomic_file,
    cluster_file,
    mufftin_file=None,
    output_file=None,
    info_file=None,
    _record=None,
    _densities=(),
):
    """
    Calculate the muffin-tin potentials of a crystal with the program phsh1.

    The potentials are relative to the muffin-tin zero of the bulk. The atoms must be neutral: there is a warning for a
    valence which is not zero, because the program puts it on the nucleus and this gives wrong phase shifts.

    Parameters
    ----------
    mtz_string : str or float
        The muffin-tin zero of the bulk in Rydberg, for a slab. It is not used for a bulk calculation. The number which
        this function returned for the bulk also has its missing corrections, and the results for the slab name them.
    slab_flag : int
        1 for a slab and 0 for a bulk calculation.
    atomic_file, cluster_file : str
        The densities of the atoms, one behind the other, and the crystal.
    mufftin_file, output_file, info_file : str or None
        The files for the potentials, for the muffin-tin zero of a bulk, and for the details. None writes no file.
    _record : dict, optional
        Only for this package: the installed programs, as from :func:`installed`.
    _densities : sequence of str, optional
        Only for this package: the files of the single densities, for the warnings about them.

    Returns
    -------
    float
        The muffin-tin zero in Rydberg. For a slab this is the mean between its own spheres. The attribute
        ``corrections`` of this number is the same as in :class:`PhaseShifts`.

    Raises
    ------
    ProgramError
        If there is no result, or if an input file has a mistake.
    ProgramsNotInstalled
        If the programs are not installed.
    """
    record = _record or programs.require()
    atomic_file, cluster_file = _name(atomic_file, "atomic.i"), _name(cluster_file, "cluster.i")
    mufftin_file, output_file, info_file = _name(mufftin_file), _name(output_file), _name(info_file)
    atomic_text, cluster_text = _read(atomic_file), _read(cluster_file)
    _check_outputs([atomic_file, cluster_file], [mufftin_file, output_file, info_file])
    slab = int(slab_flag) == 1
    try:
        task = _Potential(record, cluster_text, atomic_text, cluster_file, atomic_file)
        bulk_zero = _bulk_zero(mtz_string) if slab else None
        marks = [_mark(record)] + task.check_densities(_densities)
        mark = _join(marks + (getattr(mtz_string, "corrections", "").split("; ") if slab else []))
        potential, zero, log = task.run(bulk_zero)
    except ProgramError:
        raise
    except ValueError as error:
        raise ProgramError(str(error)) from error
    charges, about = task.charge_warning(), task.charged_atoms() | set(task.crystal.sign_warning)
    told = slab and about <= getattr(mtz_string, "_told", frozenset())
    log = _finish_log(log, mark, task.warnings + ([] if told else charges), None)  # on the screen and in the log
    if told:  # the warning of the bulk named all of these atoms, and one warning for both is enough
        log = _finish_log(log, "", charges, "")
    # nothing reads the space behind the 16 letters of a name, or behind the end of a namelist
    names = [start - 3 for start, _ in _tables(potential.split("\n"), task.crystal.form, len(task.crystal.names))]
    potential = _mark_lines(potential, mark, *([0] if task.crystal.form == 1 else names))
    _write_all([(mufftin_file, potential), (output_file, "" if slab else "  %.16g\n" % zero), (info_file, log)])
    result = _with_mark(Number(zero), mark)
    result.charged, result._told = bool(charges), frozenset(about)
    return result


def _bulk_zero(value):
    try:
        number = float(str(value).strip().replace("D", "E").replace("d", "e"))
    except ValueError:
        number = np.nan
    if not np.isfinite(number):
        raise ValueError("The slab needs the muffin-tin zero of the bulk as a number, not %r." % (value,))
    return number


def check_crystal(record, path, text=None):
    """Return the crystal in a cluster file. Raise a ValueError if phsh1 cannot calculate it."""
    crystal = _crystal.Crystal(_read(path) if text is None else text, path)
    used = record["corrections"]
    larger = "larger-cells" in used
    types, atoms = (99, 1000) if larger else (10, 40)
    if len(crystal.names) > types or len(crystal.sites) > atoms:
        text = "The cell has %i atoms of %i types. The program has space for %i atoms of %i types." % (
            len(crystal.sites),
            len(crystal.names),
            atoms,
            types,
        )
        if not larger:
            options = programs._options(used + ["larger-cells"]) if used else ["--with larger-cells"]
            text += " To build it with more space, type:\n  " + " ".join([programs.FETCH_COMMAND] + options)
        raise ValueError(text)
    if crystal.form not in (0, 1, 2):
        raise ValueError("The number of the output format is %i, not 0, 1 or 2." % crystal.form)
    if not crystal.volume > 1e-6 or not np.isfinite(crystal.volume):
        raise ValueError("The three vectors of the cell have no volume.")
    for index, radius in enumerate(crystal.radii):
        if not _crystal.MESH[0] < radius < _crystal.MESH[-1]:
            raise ValueError("The muffin-tin radius of '%s' is not on the radial mesh." % crystal.label(index))
    return crystal


class _Potential:
    """The input of phsh1 for one crystal."""

    def __init__(self, record, cluster_text, atomic_text, cluster_name, atomic_name):
        self.record, self.used = record, record["corrections"]
        self.warnings = []
        self.cluster_text, self.atomic_text = cluster_text, atomic_text
        self.crystal = crystal = check_crystal(record, cluster_name, cluster_text)
        self.atoms = _crystal.read_atoms(atomic_text, crystal, atomic_name)
        self.given = isinstance(self.atoms, tuple)  # potentials instead of densities
        self.atomic_name = atomic_name

    def _symbol(self, index):
        """Return the symbol of the element of an atom type, for messages."""
        charge = int(round(self.crystal.charges[index]))
        return ELEMENTS[charge].symbol if charge in ELEMENTS else self.crystal.label(index)

    def charged_atoms(self):
        """Return the set of the atoms with a charge, for example ``{"O -2"}``."""
        valences = enumerate(self.crystal.valences)
        return {"%s %+g" % (self._symbol(index), -value): None for index, value in valences if value}.keys()

    def charge_warning(self):
        """Return a list with one warning for all atoms with a charge, or an empty list."""
        crystal, ions = self.crystal, self.charged_atoms()
        if not ions:
            return []
        text = (
            "Atoms with a charge: %s. The program of Barbieri and Van Hove keeps the electrons of the neutral atom and "
            "puts the charge on the nucleus. This gives wrong phase shifts, by up to 1.56 rad for MgO."
        ) % ", ".join(ions)
        advice = "%s the charges and calculate with neutral atoms, see %s"
        advice %= ("Or better, leave out" if crystal.sign_warning else "Leave out", CHARGED_ATOMS)
        return [" ".join([text, *crystal.sign_warning, advice])]

    def check_densities(self, files):
        """
        Return the marks for densities without all corrections, and add a warning for each of them.

        ``files`` are those from which the file with all densities was made, or nothing if this is not known.
        """
        marks, densities = [], [] if self.given else self.atoms
        files = files if len(files) == len(densities) else [self.atomic_name] * len(densities)
        for index, (density, path) in enumerate(zip(densities, files)):
            symbol = self._symbol(index)
            for mark in density_marks(density.title):
                if mark == programs.mark(self.record) or (mark == NOT_CERTAIN and OPEN_SHELLS not in self.used):
                    continue  # the results have a mark for the same reason
                name = re.sub(r"[^\w.+-]", "_", os.path.basename(path), flags=re.ASCII)
                marks.append("%s%s%s" % (mark, ": " if mark == NOT_CERTAIN else " in ", name))
                message = density_warning(mark, symbol, path)
                self.warnings += [message] if message not in self.warnings else []
        return marks

    def run(self, bulk_zero):  # noqa: C901 - the steps of one calculation in their order
        """Return the texts of the potential and of the details, and the muffin-tin zero."""
        if self.given:
            return self._run_given_potentials()
        crystal = self.crystal
        if not (np.isfinite(crystal.alpha) and np.isfinite(crystal.valences).all()):
            raise ValueError("The exchange parameter or a valence is not a finite number.")
        average = (0.75 * crystal.volume / len(crystal.sites) / np.pi) ** (1 / 3.0)
        if not average < _crystal.MESH[-2]:
            raise ValueError("The cell is too large for its atoms. The mesh of the program ends at 38 Bohr radii.")
        if crystal.nh < 0 or (crystal.nh == 0 and len(crystal.names) > 1):
            raise ValueError("The muffin-tin zero of this cell needs nh above 0, not %i." % crystal.nh)
        densities, sizes = [], []
        for index, density in enumerate(self.atoms):
            if "density" in self.used or "muffin-tin-zero" in self.used:
                values, size, warning = _crystal.neutral_density(density, crystal.charges[index], crystal.label(index))
                densities.append(values)
                sizes.append(size)
                self.warnings += [warning] if warning else []
        self._check_neighbours()
        zero, own_zero = None, None
        if "muffin-tin-zero" in self.used and crystal.nh > 0:
            own_zero = _crystal.muffin_tin_zero(crystal, densities)
            zero = own_zero.value
        cluster_text, atomic_text = self.cluster_text, self.atomic_text
        nh, neutral = None, self._neutral()
        if zero is not None:  # the program does not need its own zero
            nh = 0 if len(crystal.names) > 1 else 1
        crystal = neutral
        if "cell" in self.used:
            crystal, sizes = _crystal.complete_cell(crystal, densities, sizes, "neighbour-shells" in self.used)
        if nh is not None or crystal is not self.crystal:
            cluster_text = crystal.text(nh)
        if "density" in self.used:
            atomic_text = "".join(
                _crystal.density_text(density.name, values, size, charge)
                for density, values, size, charge in zip(self.atoms, densities, sizes, crystal.charges)
            )
        wanted = bulk_zero if bulk_zero is not None else zero
        answer = "0\n" if wanted is None else "1\n%.17g\n" % wanted
        results, lines = _calculate(
            self.record, "phsh1.for", {"atomic.i": atomic_text, "cluster.i": cluster_text}, answer
        )
        potential, log = results["mufftin.d"], results["check.o"]
        if crystal.form == 2 and "sphere-radius" in self.used:
            potential = _reach_radius(potential, log, len(crystal.names))
        if zero is None:
            zero = self._zero_of_program(lines, log, bulk_zero is None)
        else:
            log = _replace_zero(log, own_zero)
            potential = _replace_header(potential, crystal.form, zero, len(crystal.names))
        if bulk_zero is not None and self.used:
            log = _relate_to_bulk(log, zero, bulk_zero)
        if neutral is not self.crystal:
            log, potential = self._add_charges(log, potential, crystal.form)
        lines = potential.split("\n")  # the names of the atoms can have every text
        for start, end in _tables(lines, crystal.form, len(crystal.names)):
            if re.search(r"nan|inf|\*\*", "\n".join(lines[start:end]), re.IGNORECASE) or not np.isfinite(zero):
                raise ValueError("The muffin-tin potential is not a finite number.")
        return potential, zero, log

    def _neutral(self):
        """
        Return the crystal without charges, if it has some and we add their potential.

        The program has the right potential of charges only for the first atom type.
        """
        if "madelung" not in self.used or not any(self.crystal.valences):
            return self.crystal
        neutral = copy.copy(self.crystal)
        neutral.valences = [0.0] * len(neutral.names)
        return neutral

    def _add_charges(self, log, potential, form, mesh=_crystal.MESH):
        functions = _crystal.point_charges(self.crystal)
        log = _change_tables(log, lambda kind, point, h, x, _: (h, x, functions[kind](mesh[point])))
        lines = potential.split("\n")
        for kind, (start, end) in enumerate(_tables(lines, form, len(functions))):
            if form == 2:
                values = [float(row[k : k + 14]) for row in lines[start:end] for k in range(0, len(row.rstrip()), 14)]
                radii = _crystal.RELATIVISTIC_MESH[: len(values)]
                values = values + radii * functions[kind](radii)
                lines[start:end] = _rows(values)
                continue
            for number in range(start, end):
                radius, value = fields(lines[number], "E14.5", "E14.5")
                change = functions[kind](radius) * (radius if form == 1 else 1)
                lines[number] = lines[number][:14] + _exponent(value + change, 14, 5, "E")
        return log, "\n".join(lines)

    def _check_neighbours(self):
        crystal = self.crystal
        for index, radius in enumerate(crystal.radii):
            place = crystal.places[crystal.types == index]
            kinds, vectors = _crystal.images(crystal.cell, crystal.places - place[0], 1.1 * radius)
            distances = np.linalg.norm(vectors, axis=1)
            first = np.argmin(np.where(kinds == np.argmax(crystal.types == index), distances, np.inf))
            distances = np.delete(distances, first)  # the atom itself
            if len(distances) and distances.min() < radius:
                raise ValueError(
                    "The muffin-tin sphere of '%s' has another atom inside, at %.4f Bohr radii."
                    % (crystal.label(index), distances.min())
                )

    @staticmethod
    def _zero_of_program(lines, log, bulk):
        if bulk:
            # the last line, but the compiler can add a note about small numbers behind it
            return float([line for line in lines if re.match(r"\s*-?[\d.]+(E[-+]\d+)?\s*$", line)][-1])
        return float(re.findall(r"MUFFIN-TIN ZERO\?\s*(\S+)", log)[0])  # only with five decimals

    def _run_given_potentials(self):
        """Return the results for given potentials. The program adds the Madelung potential, we make the format."""
        crystal = self.crystal
        mesh, tables = self.atoms
        mesh = np.array(mesh)
        ok = 3 <= len(mesh) <= 250 and all(3 <= len(table) <= len(mesh) for table in tables)
        if not ok or not (np.diff(mesh) > 0).all() or not mesh[0] > 0:
            raise ValueError("A potential is not complete. It needs 3 to 250 points, and not more than its mesh.")
        neutral = self._neutral()
        text = self.cluster_text if neutral is crystal else neutral.text()
        results = _calculate(self.record, "phsh1.for", {"atomic.i": self.atomic_text, "cluster.i": text}, "0\n")[0]
        potential, log = results["mufftin.d"], results["check.o"]
        if neutral is not crystal:
            log, potential = self._add_charges(log, potential, 0, mesh)
        if crystal.form != 0 and self.used:  # the program always uses the first format here
            potential = _other_format(potential, crystal.form, "sphere-radius" in self.used)
        return potential, 0.0, log


def _replace_zero(log, zero):
    """
    Put our muffin-tin zero into the details, instead of the rough one of the program which is not used.

    The program calculates a rough one only for a crystal with one atom type, and its tables are relative to it.
    """
    start = re.search(r"\n[^\n]*MUFFIN-TIN ZERO CALCULATION, SAMPLING.*?\n0MUFFIN-TIN ZERO\?[^\n]*", log, re.DOTALL)
    rough = re.findall(r"AVERAGE \w+ POTENTIAL\?\s*(\S+)", start.group()) if start else (0, 0)
    hartree, exchange = [float(value) for value in rough]
    place = start.start() if start else re.search(r"\n1[^\n]*POTENTIALS IN RYDBERGS", log).start()
    log = log[:place] + "\n" + zero.text() + log[start.end() + 1 if start else place + 1 :]
    return _change_tables(
        _name_zero(log, zero.value),
        lambda kind, point, h, x, charges: (h + hartree - zero.hartree, x + exchange - zero.exchange, charges),
    )


def _relate_to_bulk(log, zero, bulk_zero):
    """Make the tables in the details of a slab relative to the zero of the bulk, as the potential file is."""
    place = re.search(r"\n1[^\n]*POTENTIALS IN RYDBERGS", log).start()
    text = (
        "\n\n The tables and the potential file are relative to the zero of the bulk, %.5f Ry."
        "\n The column of the Hartree potential has the difference to the zero of this cell." % bulk_zero
    )
    log = _name_zero(log[:place].replace("sum, used as zero", "sum              ") + text + log[place:], bulk_zero)
    return _change_tables(log, lambda kind, point, h, x, charges: (h + zero - bulk_zero, x, charges))


def _name_zero(log, zero):
    """Put a muffin-tin zero into the headers of the tables of the details."""
    return re.sub(r"(CORRECT TO MUFFIN-TIN ZERO\?)[^\n]*", r"\g<1>%8.4f" % zero, log)


def _change_tables(log, function):
    """
    Change the three parts of the potential in the tables of the details, and their sum.

    The function gets the numbers of the atom type and of the point, because a small radius has only two digits here.
    """
    lines, kind, point = log.split("\n"), -1, 0
    for number, line in enumerate(lines):
        if "POTENTIALS IN RYDBERGS CORRECT TO" in line:
            kind, point = kind + 1, 0
        elif kind >= 0 and re.match(r"\s*\d+\.\d{5}(\s+-?0?\.\d{6}E[-+]\d\d){4}\s*$", line):
            _, hartree, exchange, charges, _ = fields(line, "F12.5", "E20.6", "E20.6", "E20.6", "E20.6")
            parts = function(kind, point, hartree, exchange, charges)
            point += 1
            lines[number] = line[:12] + "".join(_exponent(value, 20, 6, "E") for value in parts + (sum(parts),))
    return "\n".join(lines)


def _reach_radius(text, log, count):
    """
    Add one point to each table for phsh_rel which ends below the radius of the sphere.

    The details of the program have the next value above the radius, on another mesh.
    """
    lines, tables = text.split("\n"), [[] for _ in range(count)]
    _change_tables(log, lambda kind, _, h, x, charges: tables[kind].append(h + x + charges) or (h, x, charges))
    for (start, end), table in reversed(list(zip(_tables(lines, 2, count), tables))):
        values = np.array([float(row[k : k + 14]) for row in lines[start:end] for k in range(0, len(row.rstrip()), 14)])
        mesh = _crystal.RELATIVISTIC_MESH[: len(values)]
        if mesh[-1] < float(lines[start - 1][4:14]):
            below, above = _crystal.MESH[len(table) - 2 : len(table)]
            shift = table[-2] - _crystal.interpolate(np.log(mesh), values, np.log([below]), 6)[0] / below
            values = _add_point(values, above, above * (table[-1] - shift))
            lines[start - 1] = lines[start - 1][:14] + "%4i" % len(values) + lines[start - 1][18:]
            lines[start:end] = _rows(values)
    return "\n".join(lines)


def _add_point(values, radius, value):
    """
    Return a table for phsh_rel with one point more, which is on the polynomial through the last five and this value.

    So the values between the old end of the table and this radius are between known values.
    """
    mesh, end = np.log(_crystal.RELATIVISTIC_MESH), len(values)
    points, known = np.append(mesh[end - 5 : end], np.log(radius)), np.append(values[-5:], value)
    return np.append(values, _crystal.interpolate(points, known, mesh[end : end + 1], 6))


def _exponent(value, width, digits, letter):
    """Return a number as Fortran writes it, with a zero before the point."""
    number, power = ("%.*E" % (digits - 1, abs(value))).split("E")
    power = int(power) + 1 if float(number) else 0
    return ("%s0.%s%s%+03i" % ("-" if value < 0 else "", number.replace(".", ""), letter, power)).rjust(width)


def _rows(values):
    """Return the lines of a table for phsh_rel."""
    texts = [_exponent(value, 14, 7, "E") for value in values]
    return ["".join(texts[k : k + 5]) for k in range(0, len(texts), 5)]


def _tables(lines, form, count):
    """Return the first line and the line behind the table of each of the ``count`` atom types in a potential file."""
    result, place = [], {0: 1, 1: 1, 2: 0}[form]
    for _ in range(count):
        if form == 1:
            start = place + 1
            end = next(k for k in range(start, len(lines)) if fields(lines[k], "E14.5")[0] < 0)
            place = end + 1
        else:
            start = place + 3
            end = start + (int(lines[place + 2]) if form == 0 else (int(lines[place + 2][14:18]) + 4) // 5)
            place = end
        result.append((start, end))
    return result


def _replace_header(text, form, zero, count):
    """Put our muffin-tin zero into the header of each atom in the potential file."""
    lines = text.split("\n")
    for start, _ in _tables(lines, form, count):
        if form == 0:
            lines[start - 2] = lines[start - 2][:16] + "%8.4f" % zero
        elif form == 2:
            lines[start - 2] = lines[start - 2][:43] + _exponent(zero, 16, 4, "D")
    return "\n".join(lines)


def _other_format(text, form, to_radius):
    """Return a potential file for phsh_wil (1) or phsh_rel (2) from one for phsh_cav."""
    result = []
    blocks = _read_cavendish(text, "the potential")
    if form == 1:
        result.append(" &NL2 NRR=%2i &END" % len(blocks))
    for block in blocks:
        radii, values = block["radii"], block["values"]
        if form == 1:
            result.append(" &NL16 Z=%7.4f,RT=%7.4f &END" % (block["charge"], block["radius"]))
            result += [_exponent(r, 14, 5, "E") + _exponent(r * v, 14, 5, "E") for r, v in zip(radii, values)]
            result.append(_exponent(-1, 14, 5, "E"))
            continue
        mesh = _crystal.RELATIVISTIC_MESH[_crystal.RELATIVISTIC_MESH <= radii[-1]]
        table = _crystal.interpolate(radii, radii * values, mesh)
        if to_radius and mesh[-1] < block["radius"] <= radii[-1]:
            table = _add_point(table, radii[-1], radii[-1] * values[-1])
        result += [block["name"], "  0.2000D+02  0.5000D+01  0.3000D+03     12      0.0000D+00"]
        result.append("%4i%10.6f%4i" % (block["charge"], block["radius"], len(table)))
        result += _rows(table)
    return "\n".join(result) + "\n"


# ---------------------------------------------------------------------------------------------------------------------
# the phase shifts


def _run_phases(record, program, text, path, names):
    """Run a program for phase shifts. ``names`` are its files for the phases, the plot and the log."""
    results = _calculate(record, program, {"mufftin.d": text})[0]
    phases = [results.get(name, "") for name in names]
    if not phases[0].strip():
        raise ProgramError("%s has no phase shifts for '%s'." % (program[:-4], path), 1, phases[2].split("\n")[-20:])
    return phases + [results]


def _phase_numbers(line, first, width):
    """Return the numbers in a line of a result. The first one has another width."""
    line = line.rstrip()
    try:
        numbers = [float(line[:first])] + [float(line[k : k + width]) for k in range(first, len(line), width)]
    except ValueError:  # stars if there was no space for the digits
        numbers = [np.nan]
    if not np.isfinite(numbers).all():
        raise ProgramError("The program has phase shifts which are not numbers: '%s'." % line.strip())
    return numbers


def _phase_table(lines, place, size, count):
    """Return the energies and phases behind the two header lines, and the number of the next line."""
    values = []
    place += 2
    while len(values) < count * (size + 1):
        if place >= len(lines) or not lines[place].strip():
            raise ProgramError("The program ended before the last energy.")
        values += _phase_numbers(lines[place], 9, 8)
        place += 1
    table = np.array(values).reshape(count, size + 1)
    return table[:, 0], table[:, 1:], place


def _phase_tables(text, shapes):
    """Return the energies and phases for each atom type. ``shapes`` has the number of phases and of energies."""
    lines, place, tables = text.split("\n"), 0, []
    for size, count in shapes:
        energies, phases, place = _phase_table(lines, place, size, count)
        tables.append((energies, phases))
    if "".join(lines[place:]).strip():
        raise ProgramError("The program wrote other phase shifts than the input asks for.")
    return tables


def phsh_rel(mufftin_file, phasout_file=None, dataph_file=None, inpdat_file=None, _record=None):
    """
    Calculate the phase shifts with the relativistic program phsh2rel.

    The mesh of the program ends at the muffin-tin radius (correction "sphere-radius"), so it gets the potential of the
    file at the points of this mesh.

    Parameters
    ----------
    mufftin_file : str
        The potentials from :func:`cavpot`.
    phasout_file, dataph_file, inpdat_file : str or None
        The files for the phases, for the phases as a table for plots, and for the input with the warnings. None writes
        no file, and a blank name means the usual name of the program.
    _record : dict, optional
        Only for this package: the installed programs, as from :func:`installed`.

    Returns
    -------
    list of PhaseShifts
        One item for each atom type, in the order of the file.

    Raises
    ------
    ProgramError
        If there is no result, or if the input file has a mistake.
    ProgramsNotInstalled
        If the programs are not installed.
    """
    record = _record or programs.require()
    path = _name(mufftin_file, "mufftin.d")
    outputs = [_name(phasout_file, "phasout"), _name(dataph_file, "dataph"), _name(inpdat_file, "inpdat")]
    source = _read(path)
    _check_outputs([path], outputs)
    try:
        blocks, text = _check_relativistic(source, path, "sphere-radius" in record["corrections"])
    except ValueError as error:
        raise _input_error(error, path) from error
    mark = _mark(record, source=source)
    phases, plot, log, others = _run_phases(record, "phsh2rel.for", text, path, ["phasout", "dataph.d", "inpdat"])
    tables = _phase_tables(phases, [(block["lmax"] + 1, block["count"]) for block in blocks])
    results, messages, spins = [], [], others.get("spins", "").split("\n")
    place, plots = 0, plot.split('"L=')
    kept = plots[0]
    for index, (block, (energies, table)) in enumerate(zip(blocks, tables)):
        up = down = None
        if "spin-mean" in record["corrections"]:
            size = block["lmax"] * block["count"]
            pairs = np.array([line.split() for line in spins[place : place + size]], dtype=float).reshape(size, 3)
            place += size
            up, down = [np.hstack([table[:, :1], pairs[:, k].reshape(block["lmax"], block["count"]).T]) for k in (2, 1)]
        if up is not None:
            messages += _resonances(block["name"], energies, up - down)
        results.append(PhaseShifts(block["name"].strip(), energies, table, up, down, mark))
        # the program always writes eight phases for the plot, also those which it did not calculate
        for l, part in enumerate(plots[1 + 8 * index : 9 + 8 * index]):
            kept += '"L=' + part if l <= block["lmax"] else ""
    log = _finish_log(log, mark, messages, outputs[2])
    _write_all(zip(outputs, [_mark_phases(phases, mark), _mark_plot(kept, mark), log]))
    return results


def _check_relativistic(source, path, to_radius):
    """
    Return the blocks of the potential file, and the text for the program with the sign which it needs.

    With ``to_radius`` the values are for the mesh which ends at the radius. Its points are between those of the file.
    """
    reader, blocks = Reader(source, path), []
    lines = reader.lines
    while not reader.end():
        name = reader.line()[:16]
        start, step, end, lmax = reader.fields("D12.4", "D12.4", "D12.4", "X4", "I3")
        _, radius, points = reader.fields("I4", "F10.6", "I4")
        label = name.strip() or "type %i" % (len(blocks) + 1)
        if not 7 <= points <= MAX_RADII:
            raise ValueError(
                "the potential of '%s' has %i points and the program needs 7 to %i. The last one is the largest "
                "possible radius of 4.77 Bohr radii" % (label, points, MAX_RADII)
            )
        last = _crystal.RELATIVISTIC_MESH[points - 1]
        # the table of phsh1 ends at the last point of this mesh below the next point of its other mesh
        steps = 32 * np.log(radius / last) if radius > _crystal.RELATIVISTIC_MESH[7] else np.inf
        if not (radius < last + 1e-6 and steps < 0.001 if to_radius else -1.63 < steps < 1.001):  # it has six decimals
            raise ValueError(
                "the radius %.8g of '%s' does not fit to its potential, which ends at %.6f Bohr radii. Please "
                "calculate the potential again with this version" % (radius, label, last)
            )
        if not 0 <= lmax <= MAX_L:
            raise ValueError("the highest l of '%s' is %i, and the program needs 0 to %i" % (label, lmax, MAX_L))
        if not (start > 0 and step > 0 and end < 10000):
            raise ValueError("the energies of '%s' must be above 0 and below 10000 eV, with a step above 0" % label)
        count = (end - start) / step + 0.5
        if not 0 <= count < MAX_ENERGIES:
            raise ValueError(
                "no phase shifts for '%s', %g to %g eV in steps of %g eV: 1 to %i energies are possible"
                % (label, start, end, step, MAX_ENERGIES)
            )
        first = reader.number
        values = np.array(reader.table(points, 5, "E14.6"))
        if not np.isfinite(values).all():
            raise ValueError("the potential of '%s' is not a number at some points" % label)
        if values[0] > 0:  # old files can have an attractive potential with positive values
            values = -values
            lines[first : reader.number] = _rows(values)
        blocks.append({"name": name, "lmax": lmax, "count": int(count) + 1})
        if to_radius:
            mesh = np.log(_crystal.RELATIVISTIC_MESH[:points])
            size = min(points, int((np.log(radius) - mesh[0]) * 32 + 1e-6) + 1)
            rows = _rows(_crystal.interpolate(mesh, values, np.log(radius) - np.arange(size)[::-1] / 32.0, 6))
            number = programs.corrections.MESH_NUMBER  # the sign for our own line in the program
            lines[first - 1] = lines[first - 1][:14] + "%4i%12s" % (size, number) + lines[first - 1][30:]
            lines[first : reader.number] = rows + [None] * (reader.number - first - len(rows))
    if not blocks:
        raise ValueError("it is empty")
    return blocks, "\n".join(line for line in lines if line is not None) + "\n"


def _resonances(name, energies, difference):
    """Return a warning for each range of energies where the mean of both spins has no meaning (a narrow resonance)."""
    messages = []
    for l in range(1, difference.shape[1]):
        wide = np.concatenate([[False], abs(difference[:, l]) > np.pi / 4, [False]])
        for start, end in zip(np.nonzero(wide[1:] & ~wide[:-1])[0], np.nonzero(wide[:-1] & ~wide[1:])[0]):
            messages.append(
                "%s has a resonance for l =%3i. The phases of the two spins differ by more than pi/4 from%9.3f to%9.3f "
                "eV, so their mean is not exact and can jump there."
                % (name.strip(), l, energies[start], energies[end - 1])
            )
    return messages


def _read_cavendish(text, path):
    reader = Reader(text, path)
    blocks = []
    for _ in range(reader.fields("I4")[0]):
        name = reader.line()[:16]
        charge, radius, zero = reader.fields("F8.4", "F8.4", "F8.4")
        size = reader.fields("I4")[0]
        first = reader.number
        table = np.array([reader.fields("E14.5", "E14.5") for _ in range(size)]).reshape(size, 2)
        blocks.append(
            {
                "name": name,
                "charge": charge,
                "radius": radius,
                "zero": zero,
                "line": first - 2,
                "radii": table[:, 0],
                "values": table[:, 1],
            }
        )
    if not blocks:
        raise ValueError("it has no potentials")
    reader.finish()
    return blocks


def phsh_cav(mufftin_file, phasout_file=None, dataph_file=None, zph_file=None, _record=None):
    """
    Calculate the phase shifts with the non-relativistic program phsh2cav.

    The program has 45 fixed energies up to 12 Hartree and l = 0 to 11.

    Parameters
    ----------
    mufftin_file : str
        The potentials from :func:`cavpot`.
    phasout_file, dataph_file, zph_file : str or None
        The files for the phases, for the phases as a table for plots, and for the details. None writes no file, and a
        blank name means the usual name of the program.
    _record : dict, optional
        Only for this package: the installed programs, as from :func:`installed`.

    Returns
    -------
    list of PhaseShifts
        One item for each atom type, in the order of the file.

    Raises
    ------
    ProgramError
        If there is no result, or if the input file has a mistake.
    ProgramsNotInstalled
        If the programs are not installed.
    """
    record = _record or programs.require()
    path = _name(mufftin_file, "mufftin.d")
    outputs = [_name(phasout_file, "phasout"), _name(dataph_file, "dataph"), _name(zph_file, "zph.o")]
    source = _read(path)
    _check_outputs([path], outputs)
    try:
        blocks = _read_cavendish(source, path)
        text = _check_cavendish(source, blocks, "radius-on-mesh" in record["corrections"])
    except ValueError as error:
        raise _input_error(error, path) from error
    mark = _mark(record, source=source)
    phases, plot, log, _ = _run_phases(record, "phsh2cav.for", text, path, ["phasout", "dataph.d", "zph.o"])
    tables = _phase_tables(phases, [(12, 45)] * len(blocks))
    log = _finish_log(log, mark, [], outputs[2])
    _write_all(zip(outputs, [_mark_phases(phases, mark), _mark_plot(plot, mark), log]))
    return [PhaseShifts(b["name"].strip(), e, p, None, None, mark) for b, (e, p) in zip(blocks, tables)]


def _check_cavendish(source, blocks, correct):
    """Return the text for the program. It divides by zero if the radius is a point of the mesh."""
    lines = source.split("\n")
    for number, block in enumerate(blocks):
        radii, radius = block["radii"], block["radius"]
        label = block["name"].strip() or "type %i" % (number + 1)
        if not 5 <= len(radii) <= 250:
            raise ValueError("the potential of '%s' has %i points, the program needs 5 to 250" % (label, len(radii)))
        if not np.isfinite(block["values"]).all():
            raise ValueError("the potential of '%s' is not a number at some points" % label)
        mesh = _crystal.MESH[: len(radii)]
        if not (abs(radii / mesh - 1) < 1e-3).all():
            raise ValueError("the potential of '%s' is not on the radial mesh of the program" % label)
        if not radii[3] < radius < radii[-1] * 1.0001:
            raise ValueError("the potential of '%s' ends before its radius of %g Bohr radii" % (label, radius))
        # the program counts the points of the exact mesh up to the radius, and needs the next one too
        if correct and (np.float32(radii) == np.float32(radius)).any() or radius >= min(radii[-1], mesh[-1]):
            smallest = 10.0 ** -(7 - max(1, len("%i" % radius)))
            text = column(min(radius, radii[-1], mesh[-1]) - smallest, 8, 4)
            line = block["line"]
            lines[line] = lines[line][:8].ljust(8) + text + lines[line][16:]
    return "\n".join(lines)


_NUMBER = r"[-+]?(?:\d+\.?\d*|\.\d+)(?:[EeDd][-+]?\d+)?"


def _group(reader, name):
    """Return the values of a namelist group, with names in capital letters."""
    text, start = "", None
    while True:
        text += " " + reader.line()
        if start is None:
            match = re.search(r"[&$]%s\b" % name, text, re.IGNORECASE)
            if not match:
                continue
            start = match.end()
        end = re.search(r"/|[&$]END\b", text[start:], re.IGNORECASE)
        if end:
            break
    text = text[start : start + end.start()]
    values = dict(
        (key.upper(), float(value.upper().replace("D", "E")))
        for key, value in re.findall(r"([A-Za-z]\w*)\s*=\s*(%s)" % _NUMBER, text)
    )
    if re.sub(r"[A-Za-z]\w*\s*=\s*%s|[\s,]" % _NUMBER, "", text):
        raise ValueError("the group %s before line %i cannot be read" % (name, reader.number + 1))
    return values


# The settings of phsh2wil: the value if the file does not name it, and the limits of the program.
WILLIAMS = {
    "NE": (30, 1, 401),  # number of energies
    "NL": (9, 1, 15),  # number of phase shifts
    "NR": (101, 5, 201),  # number of radii
    "NEUI": (1, 1, 2),  # unit of the energies in the file
    "NEUO": (2, 1, 2),  # unit of the energies in the result
    "POTYP": (2, 1, 2),  # form of the potential
    "IX": (1, 1, 1),
    "E1": (4, None, None),  # first energy
    "E2": (24, None, None),  # last energy
}


def _read_williams(source, path):  # noqa: C901 - one branch for each kind of line
    """Return the settings and for each atom type its values and its lines."""
    reader = Reader(source, path)
    settings = _group(reader, "NL2")
    number = int(settings.get("NRR", 0))
    if number < 1:
        raise ValueError("NRR, the number of atom types, is missing")
    if settings.get("IP", 1) < 1:
        raise ValueError("IP is 0, so the program calculates no phase shifts")
    blocks = []
    for index in range(number):
        if reader.end():
            raise ValueError("it has %i of %i atom types" % (index, number))
        first = reader.number
        values = dict(((name, usual) for name, (usual, _, _) in WILLIAMS.items()), **_group(reader, "NL16"))
        problem = "no potential or wrong values for atom type %i: " % (index + 1)
        for name in ("Z", "RT"):
            if not values.get(name, 0) > 0:
                raise ValueError(problem + "%s is missing" % name)
        for name, (_, low, high) in WILLIAMS.items():
            if low is None:
                continue
            if not low <= values[name] <= high or values[name] != int(values[name]):
                raise ValueError(problem + "%s is %g, not %i to %i" % (name, values[name], low, high))
        if not 0 < values["E1"] <= values["E2"]:
            raise ValueError(problem + "the energies E1 and E2 must be above 0")
        radii = []
        while True:
            radius, _ = reader.fields("E14.5", "E14.5")
            if radius < 0:
                break
            radii.append(radius)
            if len(radii) > 250:
                raise ValueError(problem + "it has more than 250 points")
        if len(radii) < 4 or not (np.diff(radii) > 0).all() or not radii[-1] > 0.95 * values["RT"]:
            raise ValueError(problem + "the table needs 4 or more points up to the radius")
        if blocks and any(blocks[0][0][name] != values[name] for name in ("E1", "E2", "NE", "NL", "NEUI", "NEUO")):
            raise ValueError("atom type %i has other energies or another NL than the first" % (index + 1))
        blocks.append((values, reader.lines[first : reader.number], len(radii)))
    reader.finish()
    return settings, blocks


def _shorten(block):
    """
    Return the lines of an atom type with not more than 200 points.

    The program reads only 200, so it loses the end of the table for a radius above 3.158 Bohr radii. Near the nucleus
    r V(r) is almost constant, and every second point is enough there.
    """
    lines, points = block[1:]
    start, extra = len(lines) - 1 - points, max(0, points - 200)
    return lines[:start] + lines[start : start + 2 * extra : 2] + lines[start + 2 * extra :]


def phsh_wil(mufftin_file, phasout_file=None, dataph_file=None, zph_file=None, _record=None):
    """
    Calculate the phase shifts with the program phsh2wil of A. R. Williams.

    The program has space for eight atom types, so more types need more runs.

    Parameters
    ----------
    mufftin_file : str
        The potentials from :func:`cavpot`.
    phasout_file, dataph_file, zph_file : str or None
        The files for the phases, for the phases as a table for plots, and for the details. None writes no file, and a
        blank name means the usual name of the program.
    _record : dict, optional
        Only for this package: the installed programs, as from :func:`installed`.

    Returns
    -------
    list of PhaseShifts
        One item for each atom type, in the order of the file. The energies are in eV, also if the file has Rydberg.

    Raises
    ------
    ProgramError
        If there is no result, or if the input file has a mistake.
    ProgramsNotInstalled
        If the programs are not installed.
    """
    record = _record or programs.require()
    path = _name(mufftin_file, "mufftin.d")
    outputs = [_name(phasout_file, "phasout"), _name(dataph_file, "dataph"), _name(zph_file, "zph.o")]
    source = _read(path)
    _check_outputs([path], outputs)
    try:
        settings, blocks = _read_williams(source, path)
        texts = [_shorten(block) if "long-tables" in record["corrections"] else block[1] for block in blocks]
    except ValueError as error:
        raise _input_error(error, path) from error
    mark = _mark(record, source=source)
    parts = []
    for start in range(0, len(blocks), 8):
        group = texts[start : start + 8]
        lines = [" &NL2 IP=%i,NRR=%i &END" % (settings.get("IP", 1), len(group))]
        text = "\n".join(lines + [line for block in group for line in block]) + "\n"
        parts.append(_run_phases(record, "phsh2wil.for", text, path, ["leedph.d", "dataph.d", "zph.o"]))
    size, count = int(blocks[0][0]["NL"]), int(blocks[0][0]["NE"])
    height = (size + 9) // 10  # lines of one atom type
    tables = [part[0].rstrip("\n").split("\n") for part in parts]
    rows = tables[0][:1]
    for step in range(count):
        for index, table in enumerate(tables):
            width = 1 + height * len(blocks[8 * index : 8 * index + 8])
            if len(table) != 1 + count * width:
                raise ProgramError("phsh2wil ended before the last energy.")
            block = table[1 + step * width : 1 + (step + 1) * width]
            rows += block if index == 0 else block[1:]
    numbers = [number for line in rows[1:] for number in _phase_numbers(line, 7, 7)]
    values = np.array(numbers).reshape(count, 1 + size * len(blocks))
    energies = values[:, 0] * (HARTREE_EV if blocks[0][0]["NEUO"] == 2 else HARTREE_EV / 2)
    plot = parts[0][1] + "".join(part[1].split("\n", 1)[1] for part in parts[1:])
    log = _finish_log("".join(part[2] for part in parts), mark, [], outputs[2])
    phases = "\n".join(rows) + "\n"
    _write_all(zip(outputs, [_mark_phases(phases, mark), _mark_plot(plot, mark), log]))
    return [
        PhaseShifts("type %i" % (k + 1), energies, values[:, 1 + k * size : 1 + (k + 1) * size], None, None, mark)
        for k in range(len(blocks))
    ]
