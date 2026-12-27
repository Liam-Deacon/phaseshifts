"""
EEASiSSS of 2021 by J. Rundgren: muffin-tin potentials and phase shifts for LEED.

The program is not a part of this package. ``phaseshifts fetch-eeasisss`` says how to get it, and corrects, compiles and
tests it on this computer. Then the functions below work. ViPErLEED has another version of EEASiSSS (2006), see
:mod:`phaseshifts.backends`. The two versions give different numbers.
"""

from ..bvh import FetchError, PhaseShifts, ProgramError, ProgramsNotInstalled
from .crystal import write_input
from .programs import fetch, installed, remove
from .run import Result, calculate

__all__ = [
    "FetchError",
    "PhaseShifts",
    "ProgramError",
    "ProgramsNotInstalled",
    "Result",
    "calculate",
    "fetch",
    "installed",
    "remove",
    "write_input",
]
