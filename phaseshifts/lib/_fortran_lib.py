"""Before 1.0 this module helped to compile the Fortran library. Version 1 has no Fortran."""

from . import NO_BUILD
from ._old_names import not_offered

__getattr__ = not_offered(__name__, NO_BUILD)
