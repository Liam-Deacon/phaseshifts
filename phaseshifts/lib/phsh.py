"""Before 1.0 this was a translation of the Fortran programs for the phase shifts."""

from ._old_names import not_offered

__getattr__ = not_offered(
    __name__,
    "It was a translation of programs of other authors. Use phsh_cav, phsh_rel or phsh_wil of phaseshifts.bvh.",
)
