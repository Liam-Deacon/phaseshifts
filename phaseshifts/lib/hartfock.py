"""Before 1.0 this was a translation of the Fortran program phsh0."""

from ._old_names import not_offered

__getattr__ = not_offered(
    __name__, "It was a translation of a program of other authors. Use phaseshifts.bvh.hartfock(input_file)."
)
