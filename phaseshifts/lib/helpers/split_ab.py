"""Before 1.0 this module split the official archive of Barbieri and Van Hove into its programs."""

from .._old_names import not_offered

__getattr__ = not_offered(
    __name__, "To fetch the archive, correct and compile its programs, type: phaseshifts fetch-bvh"
)
