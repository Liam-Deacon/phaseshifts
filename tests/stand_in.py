"""
Recorded results in place of the programs of Barbieri and Van Hove.

The programs are not a part of this repository, and the CI must not fetch them. This module has the same functions as
``phaseshifts.bvh``. It gives the results for Re(0001) which are recorded in the folder Re0001: the density at_Re.i,
the potential mufftin_Re_slab.d and the phases phasout_Re_*. The density is from version 1.0.1. The potential and the
phases are for the older density atomic_Re.i, where the electrons of open shells repelled themselves. For all other
input the files have the right names, types, energies and formats, but the numbers are those of Re. So it can test all
work of Python around the programs, but no result of physics. test_stand_in.py compares it with the programs, if they
are installed.
"""

import os
import re

import numpy as np

RE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Re0001")
HARTREE = 27.21
BULK_ZERO = -1.5520058  # Ry, for cluster_Re_bulk.i
SLAB_ZERO = -0.0697258  # Ry, for cluster_Re_slab.i. The vacuum is a part of this mean
FUNCTIONS = ("hartfock", "cavpot", "phsh_cav", "phsh_rel", "phsh_wil")

calls = []  # names of the functions which were used, for the tests


def _lines(filename):
    with open(filename) as handle:
        return [line.split("!")[0].split("#")[0].strip() for line in handle]


def _recorded(name):
    with open(os.path.join(RE_DIR, name)) as handle:
        return handle.read()


# ---------------------------------------------------------------------------------------------------------------------
# the programs


def hartfock(input_file, _inputs=(), _folder=""):
    """Write the density of Re, scaled with the atomic number, into each file after a line ``w``."""
    calls.append("hartfock")
    lines = [line for line in _lines(input_file) if not re.match(r"C\s|C\*|$", line)]
    number = float(lines[lines.index("i") + 1].split()[0])
    density = [float(text) for text in _recorded("at_Re.i").splitlines()[4:]]
    with open(os.path.join(RE_DIR, "at_Re.i")) as handle:
        head = handle.read().splitlines()[:4]
    head[1] = "stand-in for the atomic number %g" % number
    head[3] = "%s%10.2f" % (head[3][: -len("100075.00") - 1], 100000 + number)
    text = "\n".join(head + ["%15.11f" % (value * number / 75) for value in density]) + "\n"
    for index, line in enumerate(lines):
        if line == "w":
            with open(os.path.join(_folder, lines[index + 1]), "w") as handle:
                handle.write(text)
    return 0


def _write(name, text):
    """Write a file. The programs have no file for None."""
    if name is not None:
        with open(name, "w") as handle:
            handle.write(text)


def _read_cluster(filename):
    """Return the types as a list of (name, atomic number, radius), and nform."""
    lines = [line for line in _lines(filename)[1:] if line]
    types, index = [], 5
    for _ in range(int(lines[4].split()[0])):
        atoms, number, _, radius = lines[index + 1].split()[:4]
        types.append((lines[index], float(number), float(radius)))
        index += 2 + int(atoms)
    return types, int(lines[index].split()[0])


def cavpot(
    mtz_string,
    slab_flag,
    atomic_file,
    cluster_file,
    mufftin_file=None,
    output_file=None,
    info_file=None,
    _densities=(),
):
    """Write the potential of Re for each type of the cluster file, and return the muffin-tin zero."""
    calls.append("cavpot")
    for name in (atomic_file, cluster_file):
        open(name).close()
    types, _ = _read_cluster(cluster_file)
    block = _recorded("mufftin_Re_slab.d").splitlines()[1:68]
    text = ""
    for name, number, radius in types:
        lines = [name, block[0], "%4i%10.6f%4i" % (number, radius, 321)] + block[2:]
        text += "\n".join(lines) + "\n"
    zero = SLAB_ZERO if slab_flag else BULK_ZERO
    _write(mufftin_file, text)
    _write(output_file, "" if slab_flag else "%10.7f\n" % zero)
    _write(info_file, "stand-in\n")
    return zero


def _types(mufftin_file):
    """Return the name and the line of the energies for each type."""
    with open(mufftin_file) as handle:
        lines = handle.read().splitlines()
    types, index = [], 0
    while index + 2 < len(lines):
        types.append((lines[index], [float(text.replace("D", "E")) for text in lines[index + 1].split()]))
        index += 3 + (int(lines[index + 2].split()[2]) + 4) // 5
    return types


def _table(name, columns, first_line=1):
    """Return the recorded energies and phases of the first type as arrays."""
    numbers = []
    for line in _recorded(name).splitlines()[1 + first_line :]:
        if "PHASE" in line.upper():
            break
        numbers += [float(text) for text in re.findall(r"-?\d+\.\d+", line)]
    rows = np.array(numbers).reshape(-1, columns)
    return rows[:, 0], rows[:, 1:]


def _phases(energies, table):
    """Interpolate the phases, and bring them between -pi/2 and pi/2 as the programs do."""
    recorded, phases = table
    jumps = np.vstack([np.zeros(phases.shape[1]), np.round(np.diff(phases, axis=0) / np.pi)])
    smooth = phases - np.pi * np.cumsum(jumps, axis=0)
    result = np.array([np.interp(energies, recorded, column) for column in smooth.T]).T
    for row, energy in enumerate(energies):  # recorded numbers stay as they are
        found = np.flatnonzero(np.isclose(recorded, energy))
        result[row] = phases[found[0]] if len(found) else result[row] - np.pi * np.round(result[row] / np.pi)
    return result


def _rows(energies, phases, decimals):
    text = ""
    for energy, row in zip(energies, phases):
        texts = ["%9.4f" % energy] + ["%8.*f" % (decimals, phase) for phase in row]
        text += "".join(texts[:9]) + "\n " + "".join(texts[9:]) + "\n"
    return text


def phsh_rel(mufftin_file, phasout_file=None, dataph_file=None, inpdat_file=None):
    """Write l = 0 to 12 for the energies of the muffin-tin file."""
    calls.append("phsh_rel")
    table, text = _table("phasout_Re_rel", 14), ""
    for name, (start, step, stop, _, _) in _types(mufftin_file):
        energies = start + step * np.arange(int((stop - start) / step + 0.5) + 1)
        text += "RELATIVISTIC PHASE SHIFTS FOR %s\n" % name
        text += "%10.4f%10.4f%5i%5i\n" % (start, step, len(energies), 12)
        text += _rows(energies, _phases(energies, table), 5)
    _write(phasout_file, text)
    _write(dataph_file, "stand-in\n")
    _write(inpdat_file, "stand-in\n")


def phsh_cav(mufftin_file, phasout_file=None, dataph_file=None, zph_file=None):
    """Write l = 0 to 11 for the 45 energies of this program."""
    calls.append("phsh_cav")
    (energies, phases), text = _table("phasout_Re_cav", 13), ""
    for name, _ in _types(mufftin_file):
        text += "NON-RELATIVISTIC PHASE SHIFTS FOR %s\n" % name
        text += "%9.4f%9.4f%5i%5i\n" % (energies[0] / HARTREE, 0.25, len(energies), 12)
        text += _rows(energies, phases, 4)
    _write(phasout_file, text)
    _write(dataph_file, "stand-in\n")
    _write(zph_file, "stand-in\n")


def phsh_wil(mufftin_file, phasout_file=None, dataph_file=None, zph_file=None):
    """Write l = 0 to 8. The energy has its own line in Hartree, and each type has one line after it."""
    calls.append("phsh_wil")
    lines, text = _recorded("phasout_Re_wil").splitlines()[1:], "stand-in\n"
    for index in range(0, len(lines), 3):
        text += "\n".join([lines[index]] + [lines[index + 1]] * len(_types(mufftin_file))) + "\n"
    _write(phasout_file, text)
    _write(dataph_file, "stand-in\n")
    _write(zph_file, "stand-in\n")


# ---------------------------------------------------------------------------------------------------------------------
# the installation


def installed():
    """Return the entries which the package needs."""
    from phaseshifts.bvh.corrections import CORRECTIONS

    names = [correction.name for correction in CORRECTIONS if correction.default]
    return {"folder": os.path.join(RE_DIR, "no_programs"), "corrections": names}


def fetch(*args, **kwargs):
    raise AssertionError("no test fetches the programs")


def use(monkeypatch):
    """Replace the functions in all modules which have them."""
    from phaseshifts import bvh, phsh
    from phaseshifts.lib import libphsh

    del calls[:]
    for name in FUNCTIONS + ("installed", "fetch"):
        for module in (bvh, phsh, libphsh):
            if name in vars(module):
                monkeypatch.setattr(module, name, globals()[name])
