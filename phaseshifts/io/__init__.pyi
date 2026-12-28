from typing import Any

from .model import (
    AtomParameters,
    EnergyRange,
    InputParameters,
    Position,
    SuperstructureMatrix,
    UnitCell,
)

from .cleedpy_yaml import CleedpyYamlAdapter

class IOAdapter:
    def read(self, path: str) -> Any: ...
    def write(self, model: Any, path: str) -> str: ...
    def to_model(self, data: Any) -> Any: ...
    def from_model(self, model: Any) -> Any: ...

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
