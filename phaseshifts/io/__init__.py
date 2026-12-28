"""Input files of other LEED programs, as objects of Python."""

from .model import (  # isort:skip
    AtomParameters,
    EnergyRange,
    InputParameters,
    Position,
    SuperstructureMatrix,
    UnitCell,
)


class IOAdapter:
    """Base adapter interface for LEED input/output formats."""

    def read(self, path):
        """Return the model in a file."""
        raise NotImplementedError

    def write(self, model, path):
        """Write a model into a file."""
        raise NotImplementedError

    def to_model(self, data):
        """Return the model for the data of a file."""
        raise NotImplementedError

    def from_model(self, model):
        """Return the data of a file for a model."""
        raise NotImplementedError


# this module needs the class IOAdapter from above
from .cleedpy_yaml import CleedpyYamlAdapter  # noqa: E402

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
