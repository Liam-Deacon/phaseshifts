"""
The place of the compiled library in versions before 1.0.

Version 1 has no Fortran. ``from phaseshifts.lib import libphsh`` still works, and its five functions run the programs
of Barbieri and Van Hove which ``phaseshifts fetch-bvh`` has made on this computer.
"""

import importlib.util
import os
import sys
import warnings
from importlib.machinery import EXTENSION_SUFFIXES

from ._old_names import not_offered

NO_BUILD = (
    "The package has no Fortran and compiles nothing by itself. To fetch and compile the programs of Barbieri and Van "
    "Hove, type: phaseshifts fetch-bvh"
)

__getattr__ = not_offered(
    __name__,
    NO_BUILD,
    (
        "FORTRAN_LIBS",
        "LIBPHSH_MODULE",
        "compile_f2py_shared_library",
        "find_shared_library_path",
        "is_module_importable",
        "print_package_tree",
    ),
)


def _pass_the_old_library():
    """
    Load ``libphsh.py`` also beside a compiled ``libphsh`` of an older version.

    Older versions could compile this library at the first import. pip does not know the file, so it stays after an
    update. Python takes a compiled file before the one with the same name in Python, and old scripts would still get the
    wrong phase shifts.
    """
    folder = os.path.dirname(os.path.abspath(__file__))
    old = sorted(name for name in os.listdir(folder) if name in ["libphsh" + end for end in EXTENSION_SUFFIXES])
    if not old:
        return
    warnings.warn(
        "The compiled library of a version before 1.0 is still here, and it gives wrong phase shifts. It is not used. "
        "Please delete it: " + ", ".join(os.path.join(folder, name) for name in old),
        stacklevel=2,
    )
    name = __name__ + ".libphsh"
    spec = importlib.util.spec_from_file_location(name, os.path.join(folder, "libphsh.py"))
    module = sys.modules[name] = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
    except BaseException:
        del sys.modules[name]
        raise
    globals()["libphsh"] = module


_pass_the_old_library()
