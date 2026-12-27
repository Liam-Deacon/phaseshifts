from __future__ import absolute_import, division, print_function, unicode_literals

from .model import (  # isort:skip
    AtomParameters,
    EnergyRange,
    InputParameters,
    Position,
    SuperstructureMatrix,
    UnitCell,
)


class IOAdapter(object):
    """Base adapter interface for LEED input/output formats."""

    def read(self, path):
        raise NotImplementedError

    def write(self, model, path):
        raise NotImplementedError

    def to_model(self, data):
        raise NotImplementedError

    def from_model(self, model):
        raise NotImplementedError


# this module needs the class IOAdapter from above
from .cleedpy_yaml import CleedpyYamlAdapter  # noqa: E402 isort:skip

__all__ = [
    "AtomParameters",
    "CleedpyYamlAdapter",
    "EnergyRange",
    "InputParameters",
    "IOAdapter",
    "Position",
    "SuperstructureMatrix",
    "UnitCell",
]
