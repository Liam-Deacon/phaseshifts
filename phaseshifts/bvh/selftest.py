"""
The test of new programs before they replace the old ones.

The right answers do not come from the programs: exact densities of atoms like hydrogen, known values of helium and
boron, an exact crystal potential, and phase shifts from an own solution of the radial equations (tests/bvh/solvers.py).
"""

import io
import os
import shutil
import tempfile
import warnings

import numpy as np

from . import run as _run

# phases in rad for l = 0 to 3 at three energies, for the potential below
ENERGIES = (54.42, 108.84, 299.31)  # eV
SCHROEDINGER = (
    (-1.14839, -0.1923, -0.07688, 0.30172),
    (1.4435, -0.59797, -0.08825, 0.56195),
    (0.4927, -1.30932, -0.18818, 1.1676),
)
DIRAC = (  # the mean of both spins
    (-1.10131, -0.16847, -0.06553, 0.30187),
    (1.49447, -0.57077, -0.0791, 0.56227),
    (0.54466, -1.28097, -0.1784, 1.16961),
)


class TestFailed(Exception):
    """The programs give wrong numbers or no numbers."""


def potential(radii):
    """Return the test potential in Rydberg: a screened copper nucleus and a wide well."""
    return -58 / radii * np.exp(-radii / 0.35) - 1.2 * np.exp(-((radii / 2) ** 2))


CHARGE, RADIUS = 29, 2.4


def _write(folder, name, text):
    path = os.path.join(folder, name)
    with io.open(path, "w") as handle:
        handle.write("" + text)
    return path


def _compare(name, found, right, tolerance):
    error = np.abs(np.asarray(found) - right).max()
    if not error <= tolerance:
        raise TestFailed("%s is wrong by %.5f, more than %g" % (name, error, tolerance))
    return error


def _phases(name, found, right, tolerance):
    difference = np.asarray(found) - right
    return _compare(name, difference - np.pi * np.round(difference / np.pi), 0, tolerance)


def _density(record, folder, charge, relativistic, *levels):
    """Return the radii, the density for one electron and the weights for integrals of an atom with (n, l, j, q)."""
    path, electrons = os.path.join(folder, "density"), sum(level[3] for level in levels)
    lines = ["i", "%i 1000" % charge, "d", "%i" % relativistic, "x", "0.0", "a", "0 %i 0.5 0.0000001 100" % len(levels)]
    lines += ["%i %i 0 %.1f 1 %.10g" % level for level in levels] + ["w", path, "q"]
    _run.hartfock(_write(folder, "atorb", "\n".join(lines) + "\n"), _record=record)
    with io.open(path) as handle:
        text = handle.read().split("\n")
    first, last = [float(text[3][k : k + 15].replace("D", "E")) for k in (0, 15)]
    count = int(text[3][30:35])
    radii = first * (last / first) ** (np.arange(1, count + 1) / float(count))
    return radii, np.array(text[4 : 4 + count], float) / electrons, radii * np.log(last / first) / count


def _atoms(record, folder):
    # So few electrons do not disturb each other, and the density is the exact one of an atom like hydrogen.
    for charge, relativistic in ((1, 0), (74, 1)):
        radii, density, weights = _density(record, folder, charge, relativistic, (1, 0, -0.5, 0.0001))
        power = 2 * np.sqrt(1 - (relativistic * charge / 137.036) ** 2)
        right = radii**power * np.exp(-2.0 * charge * radii)
        right *= density.max() / right.max()
        _compare("the density for Z = %i" % charge, density / density.max(), right / density.max(), 2e-4)
        _compare("the number of electrons for Z = %i" % charge, np.dot(density, weights), 1, 2e-4)
    # the known mean values of r and 1 / r of helium in the Hartree-Fock limit
    radii, density, weights = _density(record, folder, 2, 0, (1, 0, -0.5, 2))
    _compare("the mean radius of helium", np.dot(density, weights * radii), 0.92727, 2e-4)
    _compare("the mean 1 / r of helium", np.dot(density, weights / radii), 1.68728, 5e-4)
    if "open-shells" in record["corrections"]:  # the same for boron, with one electron in the shell 2p
        levels = (1, 0, -0.5, 2), (2, 0, -0.5, 2), (2, 1, -0.5, 1 / 3.0), (2, 1, -1.5, 2 / 3.0)
        radii, density, weights = _density(record, folder, 5, 0, *levels)
        _compare("the mean radius of boron", np.dot(density, weights * radii), 1.36212, 2e-4)


def _write_potentials(folder):
    radii = np.exp(-8.8 + 0.05 * np.arange(250))
    radii = radii[radii < 1.06 * RADIUS]
    rows = ["%14.5E%14.5E" % (r, v) for r, v in zip(radii, potential(radii))]
    header = "%8.4f%8.4f%8.4f" % (CHARGE, RADIUS, 0)
    cavendish = _write(folder, "cav", "\n".join(["   1", "test", header, "%4i" % len(radii)] + rows) + "\n")
    rows = ["%14.5E%14.5E" % (r, r * v) for r, v in zip(radii, potential(radii))]
    header = " &NL16 Z=%i,RT=%.4f,E1=4.0,E2=22.0,NE=10,NL=4 &END" % (CHARGE, RADIUS)
    williams = _write(folder, "wil", "\n".join([" &NL2 NRR=1 &END", header] + rows + ["%14.5E" % -1]) + "\n")
    radii = 60 * np.exp(0.03125 * np.arange(-420, 1))[:318]  # the last one is the radius
    values = ["%14.7E" % value for value in radii * potential(radii)]
    rows = ["".join(values[k : k + 5]) for k in range(0, len(values), 5)]
    header = "%12.4f%12.4f%12.4f    %3i    %12.4f" % (54.42, 54.42 / 2, 299.31, 3, 0)
    header += "\n%4i%10.6f%4i" % (CHARGE, RADIUS, len(radii))
    return cavendish, williams, _write(folder, "rel", "\n".join(["test", header] + rows) + "\n")


CELL = np.array([[0.0, 3.4, 3.4], [3.4, 0.0, 3.4], [3.4, 3.4, 0.0]])
DECAY, ELECTRONS, ALPHA = 1.6, 14, 0.7


def crystal(folder):
    """Write a crystal with an exact potential: the density of each atom is Z k^3 / (8 pi) exp(-k r)."""
    count = 1000
    radii = 1e-4 * (40 / 1e-4) ** (np.arange(1, count + 1) / float(count))
    values = ELECTRONS * DECAY**3 / 2 * radii**2 * np.exp(-DECAY * radii)
    lines = ["RELA", "test", "   0", "%15.8E%15.8E%5i%5.2f" % (1e-4, 40, count, ELECTRONS)]
    atomic = _write(folder, "atomic", "\n".join(lines + ["%15.10f" % value for value in values]) + "\n")
    lines = ["test", "%8.4f" % 1] + ["%8.4f%8.4f%8.4f" % tuple(row) for row in CELL]
    lines += ["   1", "test", "   1%8.4f%8.4f%8.4f" % (ELECTRONS, 0, 2.3), "%8.4f%8.4f%8.4f" % (0, 0, 0)]
    return atomic, _write(folder, "cluster", "\n".join(lines + ["   0", "%8.4f" % ALPHA, "   1"]) + "\n")


CRYSTAL_RADII = (154, 174, 184, 190)  # numbers of points of the mesh, r = 0.33 to 2.01
CRYSTAL = (-64.98544, -14.44467, -5.36293, -2.9608)  # Ry


def run(record):
    """Test the programs of a record. Return a line with the result, or raise TestFailed."""
    folder = tempfile.mkdtemp(prefix="phaseshifts-test-")
    complete = not record["left_out"]
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")  # about corrections which were left out
            _atoms(record, folder)
            cavendish, williams, relativistic = _write_potentials(folder)
            found = _run.phsh_cav(cavendish, _record=record)[0]
            index = [int(np.argmin(abs(found.energies - energy))) for energy in ENERGIES]
            largest = _phases("a phase of phsh2cav", found.phases[index, :4], SCHROEDINGER, 0.003)
            found = _run.phsh_wil(williams, _record=record)[0]
            largest = max(largest, _phases("a phase of phsh2wil", found.phases[[0, 2, 9]], SCHROEDINGER, 0.003))
            found = _run.phsh_rel(relativistic, _record=record)[0]
            largest = max(largest, _phases("a phase of phsh2rel", found.phases[[0, 2, 9]], DIRAC, 0.003))
            atomic, cluster = crystal(folder)
            path = os.path.join(folder, "mufftin")
            _run.cavpot("-1.0", 1, atomic, cluster, path, _record=record)
            with io.open(path) as handle:
                table = np.array([line.split() for line in handle.read().split("\n")[4:] if line.strip()], float)
            # without our corrections the program has larger errors, which are not a fault of the compiler
            tolerance = 0.002 if complete else 0.05
            error = _compare("the crystal potential of phsh1", table[list(CRYSTAL_RADII), 1] - 1.0, CRYSTAL, tolerance)
    except TestFailed:
        raise
    except Exception as error:  # each error means that the programs cannot be used
        raise TestFailed("%s: %s" % (type(error).__name__, error)) from error
    finally:
        shutil.rmtree(folder, ignore_errors=True)
    atoms = 4 if "open-shells" in record["corrections"] else 3
    text = "right answers for %i atoms, 1 crystal and 36 phases. Largest errors: %.4f rad, %.4f Ry"
    return text % (atoms, largest, error)
