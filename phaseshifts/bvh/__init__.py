"""
The phase shift programs of A. Barbieri and M. A. Van Hove.

The programs are not a part of this package. ``phaseshifts fetch-bvh`` shows their terms, asks, gets them from
the page of the authors, corrects known faults, and compiles and tests them on this computer. Then the functions
below work. Without the programs they raise :class:`ProgramsNotInstalled` with this command.
"""

from .errors import ProgramError
from .programs import FetchError, ProgramsNotInstalled, fetch, installed, remove
from .run import PhaseShifts, cavpot, hartfock, phsh_cav, phsh_rel, phsh_wil

__all__ = [
    "FetchError",
    "PhaseShifts",
    "ProgramError",
    "ProgramsNotInstalled",
    "cavpot",
    "fetch",
    "hartfock",
    "installed",
    "phsh_cav",
    "phsh_rel",
    "phsh_wil",
    "remove",
]
