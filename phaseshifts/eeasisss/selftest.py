"""
The test of a new build of EEASiSSS before it replaces the old one.

The crystal is like NiO, with densities which are sums of exponential functions. The right numbers come from our own
calculation (tests/eeasisss/own_calculation.py): Poisson's equation, the self-energy by bisection, and the Dirac
equation.
"""

import os
import shutil
import tempfile
import warnings

import numpy as np

from ..bvh.selftest import TestFailed, _compare, _phases
from . import run as _run
from .crystal import MESH, write_input

SHELLS = {28: [(2, 53.0), (8, 19.0), (16, 5.6), (2, 1.6)], 8: [(2, 15.0), (6, 3.9)]}  # electrons, exponent
CELL = [(0, 2.09, 2.09), (2.09, 0, 2.09), (2.09, 2.09, 0)]
ATOMS = [(28, [(0, 0, 0)], 0.1, 2.15, 2.15), (8, [(2.09, 0, 0)], 0.1, 1.85, 1.85)]
ENERGIES = (40, 280, 120)
INNER_POTENTIAL = (-7.2133, -4.0613, -3.1481)  # eV
PHASES = (  # the mean of both spins for l = 0 to 4: for each atom one row for each energy
    (
        (0.62834, 1.09554, 0.4748, 0.05881, 0.00694),
        (-0.22156, 0.68305, 1.18548, 0.40628, 0.16651),
        (-0.66056, 0.40821, 1.37568, 0.55565, 0.27277),
    ),
    (
        (0.33563, 1.12205, 0.13521, 0.01571, 0.00142),
        (-0.28034, 1.22574, 0.44668, 0.17153, 0.05617),
        (-0.59682, 1.17377, 0.51477, 0.24269, 0.11823),
    ),
)


def density(charge):
    """Return 4 pi r^2 rho of a sum of exponential functions."""
    return sum(n * k**3 / 2 * MESH**2 * np.exp(-k * MESH) for n, k in SHELLS[charge])


def run(record):
    """Test the programs of a record. Return a line with the result, or raise TestFailed."""
    folder = tempfile.mkdtemp(prefix="phaseshifts-test-")
    # the untouched program has larger errors, which are not a fault of the compiler
    complete = "self-energy" in record["corrections"]
    try:
        path = write_input(os.path.join(folder, "inputX"), CELL, ATOMS, ENERGIES, 4, bulk=True)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")  # about corrections which were left out
            found = _run.calculate(path, _record=record, _densities=density)
        error = _compare(
            "the potential between the spheres", found.inner_potential, INNER_POTENTIAL, 0.005 if complete else 0.5
        )
        phases = np.array([atom.phases for atom in found.atoms])
        largest = _phases("a phase of eeas", phases, PHASES, 0.0005 if complete else 0.05)
    except TestFailed:
        raise
    except Exception as error:  # each error means that the program cannot be used
        raise TestFailed("%s: %s" % (type(error).__name__, error)) from error
    finally:
        shutil.rmtree(folder, ignore_errors=True)
    return "right answers for %i phases of 2 atoms. Largest errors: %.5f rad, %.4f eV" % (phases.size, largest, error)
