"""
The five functions of the compiled library ``libphsh`` in versions before 1.0, for old scripts.

They do the same as those in :mod:`phaseshifts.bvh`, and new code should use this module. As before, ``hartfock``
returns 0, ``cavpot`` returns the muffin-tin zero, and the other three return None. The inner routines of the old
library are not offered.
"""

import functools

from phaseshifts import bvh
from phaseshifts.bvh import cavpot, hartfock

from ._old_names import not_offered

__all__ = ["cavpot", "hartfock", "phsh_cav", "phsh_rel", "phsh_wil"]


def _without_result(name):
    @functools.wraps(getattr(bvh, name))
    def function(*args, **kwargs):
        getattr(bvh, name)(*args, **kwargs)

    function.__doc__ = "The same as :func:`phaseshifts.bvh.%s`, but it only writes the files and returns None." % name
    return function


phsh_cav, phsh_wil, phsh_rel = map(_without_result, ["phsh_cav", "phsh_wil", "phsh_rel"])

__getattr__ = not_offered(
    __name__,
    "The programs run in their own process now, so their inner routines cannot be called from Python. This module has "
    "the functions cavpot, hartfock, phsh_cav, phsh_rel and phsh_wil.",
)
