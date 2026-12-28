"""
The input of the atomic program phsh0 (hartfock).

The input is a list of commands with one letter, and most of them need values in the lines behind them. This module
reads it as the program does, so faults are found before the program starts. It also exchanges the names of the files,
because the program only takes ten characters, and works around the faults of the program which depend on the input.
"""

import re

from .errors import ProgramError

MAX_POINTS, MAX_LEVELS, MAX_CHARGE, MAX_L = 4000, 33, 137, 3
SHORT_NAME = "density.%i"

# the numbers are those which the function hartfock returned for these errors in older versions
NO_SOLUTION, CHARGE, CROSSES, FROZEN, RATIO, NO_CONVERGENCE, NO_VALUES = 1, 2, 3, 4, 5, 6, 7
REASONS = {
    NO_SOLUTION: "there is no solution for one of the levels",
    CHARGE: "the atomic number is too large",
    CROSSES: "the pseudo wave function crosses the axis",
    FROZEN: "the levels of the core (relic) are not from an earlier calculation",
    RATIO: "the mixing ratio must be above 0 and below 1",
    NO_CONVERGENCE: "the atom does not settle on this mesh",
    NO_VALUES: "a command needs a mesh or a level which the lines before it do not give",
}


def failed(status, detail=""):
    """Return the error for a calculation which ended with this status."""
    text = "The atomic calculation failed: %s." % REASONS[status]
    return ProgramError(text + (" " + detail if detail else ""), status)


def not_settled(rounds, points, tolerance):
    """Return the error for a calculation in which the levels still change after so many rounds."""
    other = points + (10 if points + 10 <= MAX_POINTS else -10)
    text = (
        "It was stopped after %i rounds. Try another number of points, for example %i and not %i. It is the second "
        "number after the line 'i' of the input file, or ngrid=%i for Atorb.calculate_Q_density and Atorb.gen_input. "
        "phsh has no option for it, but it uses a density at_*.i which is in the folder of --tmpdir."
    ) % (rounds, other, points, other)
    if tolerance < 0.0005:
        text += " A larger tolerance than %g can also help, 0.0005 is usual (tolerance=0.0005)." % tolerance
    return failed(NO_CONVERGENCE, text)


class AtomInput:
    """
    The prepared input for the atomic program.

    ``text`` is the input, ``files`` has the tuples (short name, name in the input, nuclear charge), and
    ``calculations`` has the tuples (mixing ratio, number of points, tolerance).
    """

    def __init__(self, text, better_mixing=True):
        self._lines = text.replace("\r\n", "\n").split("\n")
        self._next, self._result = 0, []
        self.files, self.calculations = [], []
        self._charge, self._points, self._levels = None, None, []
        self._better_mixing = better_mixing
        while self._next < len(self._lines):
            command = self._take()[:1]
            action = getattr(self, "_command_" + {"V": "fourier"}.get(command, command or "none"), None)
            if command == "q":
                break
            if action and command.isalpha():
                action()
        self._result += ["q", ""]  # without it the program stops with an error at the end of the file
        self.text = "\n".join(self._result)

    def _take(self):
        if self._next >= len(self._lines):
            raise ProgramError("The input of the atomic program ends too early.", NO_VALUES)
        self._next += 1
        self._result.append(self._lines[self._next - 1])
        return self._result[-1]

    def _values(self, *kinds):
        """Return the next values, which can be in more than one line. The rest of the last line is a comment."""
        values = []
        while len(values) < len(kinds):
            for word in re.split(r"[\s,]+", self._take().strip()):
                if word and len(values) < len(kinds):
                    count, _, number = word.rpartition("*")  # "3*0.5" is three times 0.5
                    try:
                        number = kinds[len(values)](re.sub("[dDqQ]", "e", number))
                        values += [number] * int(count or 1)
                    except ValueError as err:
                        raise ProgramError(
                            "Line %i of the input of the atomic program needs %i numbers, but has '%s'."
                            % (self._next, len(kinds), self._lines[self._next - 1].strip()),
                            NO_VALUES,
                        ) from err
        return values[: len(kinds)]

    def _need(self, levels=1):
        if self._points is None:
            raise failed(NO_VALUES, "The line 'i' with the nuclear charge and the number of points is missing.")
        if levels > len(self._levels):
            raise failed(NO_VALUES, "Level %i is not known." % levels)

    def _command_i(self):
        charge, points = self._values(float, int)
        if not 0 < charge <= MAX_CHARGE:
            raise failed(CHARGE, "It is %g, and the program needs a number above 0 up to 137." % charge)
        if not 10 <= points <= MAX_POINTS:
            raise ProgramError("The radial mesh has %i points. The program needs 10 to 4000." % points, NO_VALUES)
        self._charge, self._points, self._levels = charge, points, []

    def _command_d(self):
        self._values(float)

    def _command_x(self):
        self._values(float)

    def _command_u(self):
        self._values(int)

    def _command_c(self):
        self._need(0)
        self._values(*[float] * 4)

    def _command_a(self):
        self._need(0)
        start = len(self._result)
        frozen, number, ratio, tolerance, factor = self._values(int, int, float, float, float)
        if not 0 < ratio < 1:
            raise failed(RATIO, "It is %g." % ratio)
        if not 1 <= number <= MAX_LEVELS:
            raise ProgramError("The atom has %i levels. The program needs 1 to %i." % (number, MAX_LEVELS), NO_VALUES)
        if not 0 <= frozen <= min(number, len(self._levels)):
            raise failed(FROZEN, "%i levels are not calculated, but %i are known." % (frozen, len(self._levels)))
        if self._better_mixing:
            # The program compares the change of the levels times (1 - ratio) / ratio with the tolerance, so it stops
            # too early with a large ratio. The levels also jump there, and one small change is no sign of the end.
            ratio = min(ratio, 0.5)
        self._result[start:] = ["%i %i %r %r %r" % (frozen, number, ratio, tolerance, factor)]
        self._levels = self._levels[:frozen]
        for _ in range(frozen, number):
            level = self._values(int, int, int, float, int, float)
            if not 0 <= level[1] <= MAX_L or level[0] <= level[1]:
                raise ProgramError("There is no level with n = %i and l = %i in this program." % tuple(level[:2]), 1)
            self._levels.append(level)
        self.calculations.append((ratio, self._points, tolerance))

    def _file(self):
        self._need()
        name = re.split(r"\s!", self._take())[0].strip()
        if not name:
            raise ProgramError("The name of the file for the density is missing.", NO_VALUES)
        self._result[-1] = SHORT_NAME % len(self.files)
        self.files.append((self._result[-1], name, self._charge))

    _command_w = _command_r = _file

    def _command_f(self):
        self._need()
        self._values(int, float)
        level, number, _ = self._values(int, int, float)
        self._need(max(level, 1))
        if level < 1:
            raise failed(NO_VALUES, "Level %i is not known." % level)
        self._values(*[float] * (1 if number == 1 else 2))

    def _command_p(self):
        self._need()
        first = self._values(int, float, float)[0]
        self._need(first)
        if first < 1:
            raise failed(NO_VALUES, "Level %i is not known." % first)
        for _ in range(first, len(self._levels) + 1):
            self._values(float, float)
        self._levels = self._levels[first - 1 :]

    def _command_g(self):
        self._need()
        unit = self._values(int)[0]
        if not 7 <= unit <= 99:
            raise ProgramError("The command 'g' needs a number from 7 to 99 for its file, not %i." % unit, NO_VALUES)
        for _ in range(3):
            self._take()

    def _command_v(self):
        self._need(0)

    _command_fourier = _command_v
