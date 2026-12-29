"""
Continuous phase shifts, and the phase files for CLEED, ViPErLEED and plots.

A phase is only defined up to a multiple of pi, so the tables of the phase shift programs have jumps. This module reads
such tables, removes the jumps and writes the result::

    con = Conphas(input_files=["S_top.ph"], output_file="S_top.phs", formatting="cleed", lmax=8)
    con.calculate()

A table has a title, a line with the first energy, the step, the number of energies and the size, and then the energy in
eV and the phases for l = 0, 1, ... in radians, for each energy. The size is the number of phases if the title starts
with ``NON-RELATIVISTIC``, and the highest l for every other title.
"""

import contextlib
import getpass
import itertools
import math
import numbers
import os
import re
import sys
import time
import warnings
from collections import namedtuple

from phaseshifts.utils import replace_file, replace_files, same_file

HARTREE = 27.21  # eV, the value which is used for all phase files
VERBOSE = 1  # 0: no text about jumps on the standard output

_V0_PARAMS = (-10.17, -0.08, -74.19, 19.18)  # from the documentation of ViPErLEED
_SAME_ENERGY = 0.002  # eV. The last decimal of an energy in the output is 0.0027 eV
_COLUMNS = 7  # of each number for ViPErLEED
_PER_LINE = 10  # phases in a line for ViPErLEED
_MAX_SITES = 999  # the number of sites has three columns for ViPErLEED

# A number ends before a blank, before the minus sign of the next number, or at the end of the line.
_NUMBER = re.compile(r"\s*([-+]?(?:[0-9]+\.?[0-9]*|\.[0-9]+))(?=[\s-]|$)")

_BRACKETS = re.compile(r"\((?:[^()]|\([^()]*\))*\)")

_ORIGIN = "(phaseshifts_core "  # the start of the text in the title of a table which the backend core made

_Table = namedtuple("_Table", "energies rows remarks")  # energies in eV, phases for each energy, texts from the title
_Site = namedtuple("_Site", "name rows")  # an input file, and its phases for each energy


# ---------------------------------------------------------------------------------------------------------------------
# small helpers


def _names(value):
    """Return a list of names. One name alone is also possible."""
    return [value] if isinstance(value, (str, os.PathLike)) else list(value or [])


def _format_name(formatting):
    """Return the name of a format in lower case, or None for a file without a header."""
    name = "" if formatting is None else str(formatting).lower()
    return None if name in ("", "none") else name


def _highest_l(lmax):
    """Return lmax as a whole number of 0 or more."""
    try:
        value = int(float(lmax))
        if value >= 0 and value == float(lmax):
            return value
    except (TypeError, ValueError, OverflowError):
        pass
    raise ValueError("lmax must be a whole number of 0 or more, but it is %r" % (lmax,))


def _ascii(text):
    """Return the text with a question mark for each sign which an ASCII file cannot have."""
    return re.sub("[^ -~]", "?", text)


def _say(text, stream):
    """Write a line for the user. A name with letters which the stream does not know is not an error."""
    if stream is None:  # a program with a window on Windows
        return
    try:
        stream.write(text + "\n")
    except UnicodeEncodeError:
        stream.write(_ascii(text) + "\n")


def _writer(content):
    """Return a function which writes these bytes into a file, for :func:`phaseshifts.utils.replace_files`."""

    def write(name):
        with open(name, "wb") as handle:
            handle.write(content)

    return write


# ---------------------------------------------------------------------------------------------------------------------
# reading


def _read_lines(filename):
    """Return the lines of a file as bytes, with their ends."""
    with open(filename, "rb") as handle:
        return handle.read().splitlines(True)


def _decode(line):
    """Return a line as text. Only the title can have letters which are not ASCII."""
    try:
        return line.decode("utf-8-sig")
    except UnicodeDecodeError:
        return line.decode("latin-1")


def _split_numbers(line):
    """Return the numbers of a line as texts. A ValueError has the first word which is not a number."""
    result, position = [], 0
    line = line.rstrip()
    while position < len(line):
        match = _NUMBER.match(line, position)
        if match is None:
            raise ValueError("'%s' is not a number" % line[position:].split()[0])
        result.append(match.group(1))
        position = match.end()
    return result


def _read_size(title, line):
    """Return the step, the number of energies and the number of phases from line 2."""
    try:
        _, step, n_energies, size = _split_numbers(line)
        n_phases = int(size) + (not _has_number_of_phases(title))
        if int(n_energies) > 0 and n_phases > 0:
            return float(step), int(n_energies), n_phases
    except ValueError:
        pass
    raise ValueError(
        "line 2 must have the first energy, the step, the number of energies and the size of the table, but it is '%s'"
        % line.strip()
    )


def _has_number_of_phases(title):
    """Return True if the size of the table is the number of phases, and False if it is the highest l."""
    return title.lstrip().startswith("NON-RELATIVISTIC")


def _parse_table(lines):
    """Return the first energy, the step, the number of energies, the highest l and all numbers after line 2."""
    step, n_energies, n_phases = _read_size(lines[0], lines[1] if len(lines) > 1 else "")
    data = []
    for i, line in enumerate(lines[2:]):
        try:
            data += [float(text) for text in _split_numbers(line)]
        except ValueError as error:
            raise ValueError("%s, in line %i" % (error, i + 3)) from None
    expected = n_energies * (n_phases + 1)
    if len(data) != expected:
        meaning = "number of phases" if _has_number_of_phases(lines[0]) else "highest l"
        raise ValueError(
            "it has %i numbers after line 2, but %i energies with %i phases for each of them are %i numbers. "
            "The last number of line 2 is the %s for this title" % (len(data), n_energies, n_phases, expected, meaning)
        )
    # The energies of the table count, because one program writes line 2 in Hartree.
    if n_energies > 1:
        step = round(data[n_phases + 1] - data[0], 5)
    return data[0], step, n_energies, n_phases - 1, data


def _remarks(title):
    """
    Return the texts in brackets which say that a correction of the programs was switched off.

    They are before the word FOR and the name of the atom. A title without FOR can be one of the user, so only a text
    with the usual start counts there.
    """
    head, *name = re.split(r"\sFOR\s", title, maxsplit=1)
    texts = _BRACKETS.findall(head)
    return [_ascii(text) for text in texts if name or text.startswith(("(not corrected", "(open-shells not certain"))]


def _is_title(line):
    return _decode(line).lstrip()[:1].isalpha()


# ---------------------------------------------------------------------------------------------------------------------
# curves


def _without_jumps(phases):
    """
    Return a curve in which neighbours differ by at most pi/2.

    Parameters
    ----------
    phases : list of float
        The phases of one l for all energies. The first one stays as it is.

    Returns
    -------
    tuple(list of float, list of int)
        The new phases, and the multiple of pi which was added to each of them.
    """
    curve, turns = [phases[0]], [0]
    for phase in phases[1:]:
        turns.append(round((curve[-1] - phase) / math.pi))
        curve.append(phase + turns[-1] * math.pi)
    return curve, turns


def _smooth(name, energies, rows, lmax):
    """Return the phases up to lmax without jumps, for each energy, and tell the user where a jump was."""
    curves = []
    for l in range(lmax + 1):
        curve, turns = _without_jumps([row[l] for row in rows])
        curves.append(curve)
        for i in range(1, len(turns)):
            if VERBOSE and turns[i] != turns[i - 1]:
                _say(
                    "Jump of %+i pi between %.4f and %.4f eV removed for l = %i in '%s'"
                    % (turns[i - 1] - turns[i], energies[i - 1], energies[i], l, name),
                    sys.stdout,
                )
    return [list(row) for row in zip(*curves)]


def _check_energies(tables):
    """Raise a ValueError if the input files do not have the same energies."""
    (first_name, (expected, *_)), *others = tables.items()
    for name, (energies, *_) in others:
        if len(energies) != len(expected):
            raise ValueError("'%s' has %i energies, but '%s' has %i" % (name, len(energies), first_name, len(expected)))
        for i, pair in enumerate(zip(energies, expected)):
            if abs(pair[0] - pair[1]) > _SAME_ENERGY:
                raise ValueError(
                    "Energy %i of '%s' is %.4f eV, but it is %.4f eV in '%s'" % (i + 1, name, *pair, first_name)
                )


# ---------------------------------------------------------------------------------------------------------------------
# output formats. The energies are in Hartree, and each site has the same number of phases


def _phase_rows(energies, sites):
    """Return two lines for each energy: the energy, and the phases of all sites. A minus sign can replace a blank."""
    lines = []
    for i, energy in enumerate(energies):
        texts = ["%7.4f" % phase for site in sites for phase in site.rows[i]]
        lines += ["%7.4f" % energy, "".join(text if text[0] in " -" else " " + text for text in texts)]
    return lines


def _cleed(remarks, energies, sites, *, attribution=True):
    header = "%i %i neng lmax" % (len(energies), len(sites[0].rows[0]) - 1)
    if attribution:
        try:
            user = _ascii(getpass.getuser())[:20]
        except (KeyError, ImportError, OSError):  # a computer without names of users, for example a container
            user = "somebody"
        header += " (calculated by %s on %s)" % (user, time.strftime("%Y-%m-%d at %H:%M:%S", time.gmtime()))
    text, space = " ".join(remarks), 199 - len(header)
    if len(text) > space:  # CLEED reads 255 characters, and takes the rest for the first energy
        text = text[: space - len(", ...)")]
        text = (text.rpartition(",")[0] or text) + ", ...)"
    return [(header + " " + text).rstrip()] + _phase_rows(energies, sites)


def _curve(output_file, remarks, energies, sites):
    names = ["l=%i" % l for site in sites for l in range(len(site.rows[0]))]
    comments = ["phase shift curve: " + _ascii(os.path.basename(output_file))] + remarks
    lines = ["# " + comment for comment in comments] + [" ".join(["#energy"] + names)]
    for i, energy in enumerate(energies):
        row = [energy] + [phase for site in sites for phase in site.rows[i]]
        lines.append(" ".join("%7.4f" % number for number in row))
    return lines


def _check_v0_params(v0_params):
    """Return the four numbers for the header of the ViPErLEED file."""
    if v0_params is None:
        return _V0_PARAMS
    if isinstance(v0_params, (list, tuple)) and len(v0_params) >= 4:
        values = v0_params[:4]
        if all(isinstance(v, numbers.Real) and not isinstance(v, bool) and math.isfinite(v) for v in values):
            return tuple(values)
    raise ValueError("v0_params must be a list or tuple with at least four numbers, but it is %r" % (v0_params,))


def _column(number, text, *values):
    """Return a number with exactly seven columns."""
    column = "%7.4f" % number
    if len(column) > _COLUMNS:
        raise ValueError(
            "%s is %s, but a number in the file for ViPErLEED can only have %i columns"
            % (text % values, column, _COLUMNS)
        )
    return column


def _viper(v0_params, energies, sites, remark=""):
    if len(sites[0].rows[0]) < 2:
        raise ValueError(
            "ViPErLEED takes the only phase of a site as an energy, so its file needs lmax = 1 or more, but it is 0"
        )
    if len(energies) < 2:
        raise ValueError(
            "ViPErLEED cannot read a file with only one energy. '%s' needs at least two energies" % sites[0].name
        )
    if len(sites) > _MAX_SITES:
        raise ValueError(
            "There are %i input files, but a file for ViPErLEED can only have %i" % (len(sites), _MAX_SITES)
        )
    header = "%i %8.2f %8.2f %8.2f %8.2f phaseshifts " % ((len(sites),) + v0_params)
    lines = [(header + time.strftime("%y%m%d-%H%M%S", time.gmtime()) + " " + remark).rstrip()]
    for i, energy in enumerate(energies):
        lines.append(_column(energy, "Energy %i of '%s' in Hartree", i + 1, sites[0].name))
        for name, rows in sites:
            texts = [
                _column(phase, "The phase for l = %i, energy %i of '%s'", l, i + 1, name)
                for l, phase in enumerate(rows[i])
            ]
            lines += ["".join(texts[start : start + _PER_LINE]) for start in range(0, len(texts), _PER_LINE)]
    return lines


def _plot_data(energies, rows):
    """Return the lines of a file ``dataph_*.d``, one block for each l."""
    lines = []
    for l in range(len(rows[0])):
        lines.append('"L = %i' % l)
        lines += ["%.7f\t%.7f" % (energy, row[l]) for energy, row in zip(energies, rows)]
        lines.append("")
    return lines


def _content(lines):
    return ("\n".join(lines) + "\n").encode("ascii")


# ---------------------------------------------------------------------------------------------------------------------


class Conphas:
    """
    Phase shifts without jumps by multiples of pi.

    Parameters
    ----------
    input_files : list of str, optional
        Files with one table each, one for each site. Several files must have the same energies. The format ``cleed``
        has one site in a file, so it can only have one input file.
    output_file : str, optional
        The phase file.
    formatting : str, optional
        ``cleed``, ``curve`` for plots, ``viper`` or ``viperleed`` for the file PHASESHIFTS of ViPErLEED, or ``None``
        for the format of CLEED without the header line.
    lmax : int
        The highest l in the output. A table which ends before it limits the output of all files. ViPErLEED cannot
        read 0.
    v0_params : list or tuple, optional
        Four parameters of the inner potential for the header of the ViPErLEED file.
    **kwargs : dict
        Each other argument becomes an attribute. ``remark`` is a text for the first line of the file, if the format has
        one.
    """

    def __init__(self, input_files=None, output_file=None, formatting=None, lmax=10, v0_params=None, **kwargs):
        self.input_files = []
        self.output_file = os.path.abspath(output_file) if output_file else None
        self.lmax = 10
        self.v0_params = v0_params
        self.set_input_files(input_files)
        self.set_format(formatting)
        self.set_lmax(lmax)
        self.__dict__.update(kwargs)

    def set_input_files(self, input_files=None):
        """
        Set the names of the input files. Nothing changes without a name.

        Parameters
        ----------
        input_files : str or list of str, optional
            The names of the files.
        """
        self.input_files = _names(input_files) or self.input_files

    def set_output_file(self, output_file):
        """
        Set the name of the phase file.

        Parameters
        ----------
        output_file : str
            The name of the file.
        """
        self.output_file = output_file

    def set_format(self, formatting=None):
        """
        Set the format of the phase file.

        Parameters
        ----------
        formatting : str, optional
            ``cleed``, ``curve``, ``viper``, ``viperleed``, or ``None`` for no header.
        """
        self.format = _format_name(formatting)

    def set_lmax(self, lmax):
        """
        Set the highest l of the output.

        Parameters
        ----------
        lmax : int or None
            A whole number of 0 or more. ``None`` changes nothing.

        Raises
        ------
        ValueError
            If it is another number or no number.
        """
        if lmax is not None:
            self.lmax = _highest_l(lmax)

    def load_data(self, filename):
        """
        Read a file with one table.

        Parameters
        ----------
        filename : str
            The name of the file.

        Returns
        -------
        tuple(float, float, int, int, list of float)
            The first energy and the step in eV, the number of energies, the highest l, and a list with the energy and
            all phases of the first energy, then those of the second one, and so on. The phases are in rad.

        Raises
        ------
        ValueError
            If the table is not complete or has something else than numbers. The text has the name of the file.
        """
        return self._load(filename)[1]

    @staticmethod
    def _load(filename):
        """Return the title of a table, and the numbers as in load_data."""
        lines = [_decode(line) for line in _read_lines(filename)]
        if not any(line.strip() for line in lines):
            raise ValueError("The file '%s' is empty" % filename)
        try:
            return lines[0], _parse_table(lines)
        except ValueError as error:
            raise ValueError("The table '%s' is wrong: %s" % (filename, error)) from None

    def read_datafile(self, filename):
        """
        Keep the numbers of a table in the attribute ``data``. A file which does not exist changes nothing.

        Parameters
        ----------
        filename : str
            The name of a file with one table, see :meth:`load_data`.
        """
        with contextlib.suppress(FileNotFoundError):
            self.data = self.load_data(filename)[-1]

    @staticmethod
    def split_phasout(filename, output_filenames=None):
        """
        Write each table of a file into its own file, without a change.

        Parameters
        ----------
        filename : str
            A file with one or more tables. Each line which starts with a letter is the title of a new table.
        output_filenames : list of str or str, optional
            The names of the new files in this order. A table without a name gets the last word of its title and
            ``.ph``. One string gives names with ``_0.ph``, ``_1.ph``, ... in place of its ending.

        Returns
        -------
        list of str
            The names of the files which were written.

        Raises
        ------
        ValueError
            If the file has no table, or if a name is given twice or is the input file.
        OSError
            If one of the files cannot be written. All names are checked before the first table is written.
        """
        tables = []
        for line in _read_lines(filename):
            if _is_title(line):
                tables.append([])
            elif not tables and line.strip():
                raise ValueError("The first table in '%s' has no title" % filename)
            if tables:
                tables[-1].append(line)
        if not tables:
            raise ValueError("There is no table in '%s'" % filename)

        source = os.path.splitext(os.path.basename(filename))[0]
        if output_filenames and isinstance(output_filenames, (str, os.PathLike)):
            stem = os.path.splitext(output_filenames)[0]
            output_filenames = ["%s_%i.ph" % (stem, i) for i in range(len(tables))]
        given = _names(output_filenames)

        names = []
        for i, table in enumerate(tables):
            if i < len(given):
                name = given[i]
                if same_file(name, filename):
                    raise ValueError("'%s' is the input file, so a table of it needs another name" % name)
                if any(same_file(name, other) for other in names):
                    raise ValueError("The name '%s' is given for two tables of '%s'" % (name, filename))
            else:
                word = re.sub(r'[<>:"/\\|?*\x00-\x1f]', "_", _decode(table[0]).split()[-1])
                if not any(letter.isalnum() for letter in word):
                    word = "%s_%i" % (source, i)
                free = itertools.chain([word + ".ph"], ("%s_%i.ph" % (word, n) for n in itertools.count(2)))
                name = next(n for n in free if not any(same_file(n, other) for other in [filename] + names))
            names.append(name)
        replace_files([(name, _writer(b"".join(table))) for name, table in zip(names, tables)])
        return names

    def calculate(self):
        """
        Read all input files, remove the jumps and write the output file.

        The curves of each input file ``NAME.ph`` are also written to ``dataph_NAME.d`` in its folder, for plots.

        If a correction of the programs was switched off, the titles of the tables say so in brackets. This text is
        also in the header of the formats ``cleed`` and ``curve``. The other formats have no place for it, so there is a
        warning. The title of a table from the library ``phaseshifts_core`` has its version and the settings. They are
        in the header of all formats which have one.

        Raises
        ------
        ValueError
            If a name is missing, a table is wrong, the input files have different energies, the output file is one of
            them, or the program of this format cannot read the result. No file is changed then.
        """
        input_files, formatting, lmax = _names(self.input_files), _format_name(self.format), _highest_l(self.lmax)
        if not input_files:
            raise ValueError("There is no input file. Give at least one name with input_files or set_input_files")
        if not self.output_file:
            raise ValueError("There is no output file. Give a name with output_file or set_output_file")
        if formatting == "cleed" and len(input_files) > 1:
            raise ValueError(
                "CLEED reads one site from a file and does not use the phases of a second one. Calculate each of "
                "the %i input files alone, with its own output file" % len(input_files)
            )
        own = [_ascii(self.remark)] if vars(self).get("remark") else []
        writers = {
            None: _phase_rows,
            "cleed": lambda *args: _cleed(texts, *args),
            "curve": lambda *args: _curve(self.output_file, texts, *args),
            "viper": lambda *args: _viper(_check_v0_params(self.v0_params), *args, " ".join(own + origins)),
        }
        writers["viperleed"] = writers["viper"]
        if formatting not in writers:
            warnings.warn(
                "The format '%s' is not known, so the file has no header. Possible names are cleed, curve, viper, "
                "viperleed and none" % formatting,
                UserWarning,
                stacklevel=2,
            )

        tables = {name: self._read_table(name) for name in input_files}
        for name in tables:
            if same_file(name, self.output_file):
                raise ValueError(
                    "The output file '%s' is the input file '%s'. Use another name" % (self.output_file, name)
                )
        _check_energies(tables)
        remarks = list(dict.fromkeys(remark for table in tables.values() for remark in table.remarks))
        texts = list(dict.fromkeys(remarks + own))
        origins = [remark for remark in remarks if remark.startswith(_ORIGIN)]
        faults = [remark for remark in remarks if remark not in origins]
        if any(remark.startswith(_ORIGIN) for remark in own):  # it is about all tables
            origins = []
        lmax = self._limit(lmax, {name: len(table.rows[0]) - 1 for name, table in tables.items()})
        curves = {name: _smooth(name, table.energies, table.rows, lmax) for name, table in tables.items()}
        energies = [energy / HARTREE for energy in tables[input_files[0]].energies]

        sites = [_Site(name, curves[name]) for name in input_files]
        content = _content(writers.get(formatting, _phase_rows)(energies, sites))
        if faults and formatting not in ("cleed", "curve"):
            warnings.warn(
                "The phase shifts for '%s' are marked with '%s' in the input files. This format has no place for it"
                % (self.output_file, " ".join(faults)),
                UserWarning,
                stacklevel=2,
            )
        replace_file(self.output_file, _writer(content))
        self._write_plot_data(energies, curves)

    def _read_table(self, filename):
        """Return the energies in eV, a list of phases for each of them, and the remarks in the title."""
        title, (_, _, n_energies, highest, data) = self._load(filename)
        width = highest + 2
        rows = [data[i * width : (i + 1) * width] for i in range(n_energies)]
        return _Table([row[0] for row in rows], [row[1:] for row in rows], _remarks(title))

    @staticmethod
    def _limit(lmax, highest):
        """Return the highest l which all tables have, but not more than lmax. ``highest`` is {name: highest l}."""
        result = min([lmax] + list(highest.values()))
        for name, value in highest.items():
            if value < lmax:
                text = "The table '%s' ends at l = %i, lmax is %i instead of %i"
                _say(text % (name, value, result, lmax), sys.stdout)
        return result

    def _write_plot_data(self, energies, curves):
        """Write a file for plots beside each input file. An error is only a message."""
        used = [self.output_file] + list(curves)
        for name, rows in curves.items():
            folder, base = os.path.split(name)
            plot_file = os.path.join(folder, "dataph_%s.d" % os.path.splitext(base)[0])
            try:
                if any(same_file(plot_file, other) for other in used):
                    raise OSError("another file of this calculation has this name")
                replace_file(plot_file, _writer(_content(_plot_data(energies, rows))))
                used.append(plot_file)
            except OSError as error:
                _say("The file '%s' for plots is not written: %s" % (plot_file, error), sys.stderr)
