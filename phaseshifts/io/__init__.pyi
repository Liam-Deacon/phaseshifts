from typing import Any

from .model import (  # noqa: F401
    AtomParameters,
    EnergyRange,
    InputParameters,
    Position,
    SuperstructureMatrix,
    UnitCell,
)

try:
    from .cleedpy_yaml import CleedpyYamlAdapter as _CleedpyYamlAdapter
except ImportError:
    _CleedpyYamlAdapter = None  # type: ignore[misc,assignment]

class IOAdapter:
    def read(self, path: str) -> Any: ...
    def write(self, model: Any, path: str) -> str: ...
    def to_model(self, data: Any) -> Any: ...
    def from_model(self, model: Any) -> Any: ...

CleedpyYamlAdapter: type[_CleedpyYamlAdapter] | None
