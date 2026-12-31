"""
Judge the phase shifts which a highest l leaves out, at all energies of a table.

Usage: python channel_audit.py TABLE.ph L TOLERANCE
The table must have more l than L. See README.md for what the answer does not say.
"""

import argparse
import operator
from typing import NamedTuple, Optional

import numpy as np

from phaseshifts.conphas import Conphas

ROUNDING = 1e-12  # rad. Adding pi changes the last bits of a number, so a size equal to the tolerance needs this
LARGEST = 1000.0  # rad. The rounding error grows with the phase, up to here it stays below 1e-12 rad


class Audit(NamedTuple):
    """The answer. `largest` and `last` are (size in rad, energy in eV, l), over all energies and at the highest one."""

    answer: str
    reason: str = ""
    largest: Optional[tuple[float, float, int]] = None
    last: Optional[tuple[float, float, int]] = None


def read_table(filename):
    """
    Read a table ``*.ph`` with the reader of the package.

    Return the energies in eV, and the phases in rad with one row for each energy and one column for each l.
    """
    _, _, count, lmax, data = Conphas().load_data(filename)
    rows = np.array(data).reshape(count, lmax + 2)
    return rows[:, 0], rows[:, 1:]


def audit(energies_ev, phases_rad, l, tolerance):
    """
    Judge the phases above l at all energies.

    Parameters
    ----------
    energies_ev : array_like
        The energies in eV, each one once, in any order.
    phases_rad : array_like
        One row for each energy, one column for each l from 0, in rad. It has more columns than l + 1.
    l : int
        The highest l which was used.
    tolerance : float
        From 1e-9 rad to pi / 2. A left out phase equal to it, modulo pi, counts as above.
    """
    l = operator.index(l)
    energies, phases = np.asarray(energies_ev, float), np.asarray(phases_rad, float)
    if l < 0 or energies.ndim != 1 or phases.ndim != 2 or len(phases) != len(energies):
        raise ValueError("Needed are l of 0 or more, a list of energies, and one row of phases for each energy")
    if not 1e-9 <= tolerance <= np.pi / 2:  # no phase modulo pi is larger than pi / 2
        raise ValueError("The tolerance must be from 1e-9 rad to pi / 2")
    reason = ""
    if not (np.isfinite(energies).all() and np.isfinite(phases).all()):
        reason = "a value is not finite"
    elif len(energies) < 2:
        reason = "there are fewer than two energies"
    elif len(np.unique(energies)) < len(energies):
        reason = "an energy is there twice"
    elif np.abs(phases).max(initial=0) > LARGEST:
        reason = "a phase is above %g rad, too large to take it modulo pi" % LARGEST
    elif phases.shape[1] <= l + 1:
        reason = "the table has no l above %i" % l
    if reason:
        return Audit("cannot say", reason)

    left_out = phases[:, l + 1 :]
    sizes = np.abs(left_out - np.pi * np.rint(left_out / np.pi))

    def place(row):
        column = int(np.argmax(sizes[row]))
        return float(sizes[row, column]), float(energies[row]), l + 1 + column

    largest, last = place(int(np.argmax(sizes.max(axis=1)))), place(int(np.argmax(energies)))
    above = largest[0] >= tolerance - ROUNDING
    return Audit("above the tolerance" if above else "below the tolerance at all given energies", "", largest, last)


def report(result, tolerance):
    """Return the result as text. The tolerance is in rad."""
    if result.largest is None:
        return "%s: %s" % (result.answer, result.reason)
    return "\n".join(
        [
            "%s (tolerance %g rad)" % (result.answer, tolerance),
            "largest left out phase, all energies: %.4g rad at %g eV, l = %i" % result.largest,
            "largest left out phase, highest energy: %.4g rad at %g eV, l = %i" % result.last,
        ]
    )


def main():
    """Read one table and print the answer."""
    parser = argparse.ArgumentParser(description="Which phase shifts did a highest l leave out?")
    parser.add_argument("table", help="a table *.ph which has more l than L")
    parser.add_argument("l", type=int, metavar="L", help="the highest l which was used")
    parser.add_argument("tolerance", type=float, metavar="TOLERANCE", help="in rad")
    options = parser.parse_args()
    try:
        energies, phases = read_table(options.table)
        result = audit(energies, phases, options.l, options.tolerance)
    except (OSError, ValueError) as error:
        parser.error(str(error))
    print(report(result, options.tolerance))


if __name__ == "__main__":
    main()
