"""One simple table for phase shifts, so that different programs can be compared.

The notebooks in this folder write their results in this form and read them again. It is a CSV file with one line of
column names and one line for each phase:

    program       name of the program
    version       version of the program
    input_sha256  the first 16 characters of the SHA-256 of the input file, so that you know what was calculated
    element       chemical symbol, or symbol and site such as "Ni surface"
    energy_eV     kinetic energy above the muffin-tin zero in eV
    l             angular momentum
    spin          "up" for j = l + 1/2, "down" for j = l - 1/2, "mean" for the mean of both with the weights l + 1 and l
    phase_rad     phase in rad, it may differ by a multiple of pi between two programs

Only NumPy and the standard library are needed.
"""

import csv
import hashlib
from typing import NamedTuple

import numpy as np

RYDBERG = 13.605693  # eV
HARTREE = 27.211386  # eV
COLUMNS = ("program", "version", "input_sha256", "element", "energy_eV", "l", "spin", "phase_rad")


class Phases(NamedTuple):
    """The phases of one program for one kind of atom: phase[i, l] belongs to energy[i]."""

    program: str
    version: str
    input_sha256: str
    element: str
    spin: str
    energy: np.ndarray
    phase: np.ndarray


def checksum(path):
    """The first 16 characters of the SHA-256 of a file."""
    with open(path, "rb") as file:
        return hashlib.sha256(file.read()).hexdigest()[:16]


def check(phases):
    """Return the phases with NumPy arrays, or raise ValueError if they make no sense."""
    name = "%s, %s, %s" % (phases.program, phases.element, phases.spin)
    energy = np.asarray(phases.energy, float)
    phase = np.asarray(phases.phase, float)
    if phases.spin not in ("up", "down", "mean"):
        raise ValueError(name + ": the spin must be up, down or mean")
    if energy.ndim != 1 or phase.ndim != 2 or len(energy) != len(phase) or not phase.size:
        raise ValueError(name + ": one line of phases is needed for each energy")
    if not (np.isfinite(energy).all() and np.isfinite(phase).all()):
        raise ValueError(name + ": there is a value which is not a number")
    if energy[0] <= 0 or (np.diff(energy) <= 0).any():
        raise ValueError(name + ": the energies must be above zero and increase")
    return phases._replace(energy=energy, phase=phase)


def write_table(path, results):
    """Write a list of Phases into one file."""
    results = [check(phases) for phases in results]
    with open(path, "w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerow(COLUMNS)
        for item in results:
            first = [item.program, item.version, item.input_sha256, item.element]
            for energy, line in zip(item.energy, item.phase):
                for l, value in enumerate(line):
                    writer.writerow(first + ["%.4f" % energy, l, item.spin, "%.5f" % value])


def read_table(path):
    """Read a file and return a list of Phases in the order of the file."""
    found = {}
    with open(path, newline="", encoding="utf-8") as file:
        reader = csv.DictReader(file)
        if tuple(reader.fieldnames or ()) != COLUMNS:
            raise ValueError("%s does not have the columns %s" % (path, ", ".join(COLUMNS)))
        for row in reader:
            key = tuple(row[name] for name in ("program", "version", "input_sha256", "element", "spin"))
            line = found.setdefault(key, {}).setdefault(float(row["energy_eV"]), {})
            if int(row["l"]) in line:
                raise ValueError("%s has a phase twice: line %d" % (path, reader.line_num))
            line[int(row["l"])] = float(row["phase_rad"])
    results = []
    for key, lines in found.items():
        count = len(next(iter(lines.values())))
        if any(sorted(line) != list(range(count)) for line in lines.values()):
            raise ValueError("%s has not the same l for all energies: %s" % (path, ", ".join(key)))
        phase = [[line[l] for l in range(count)] for line in lines.values()]
        results.append(check(Phases(*key, energy=np.array(list(lines)), phase=np.array(phase))))
    return results


def select(results, **wanted):
    """The one result with these properties, for example select(results, program="phsh2rel", element="Ni")."""
    found = [item for item in results if all(getattr(item, name) == value for name, value in wanted.items())]
    if len(found) != 1:
        raise ValueError("%d results for %s" % (len(found), wanted))
    return found[0]


def wrap(difference):
    """A difference of phases without multiples of pi, between -pi/2 and pi/2."""
    return (np.asarray(difference) + np.pi / 2) % np.pi - np.pi / 2


def continuous(phase):
    """The same phases without jumps of pi from one energy to the next. The first energy stays as it is."""
    phase = np.asarray(phase, float)
    return phase[0] + np.concatenate([np.zeros_like(phase[:1]), np.cumsum(wrap(np.diff(phase, axis=0)), axis=0)])


def scattering_factor(phase):
    """t = sin(phase) exp(i phase). It is the same for phases which differ by a multiple of pi."""
    return np.sin(phase) * np.exp(1j * np.asarray(phase))
