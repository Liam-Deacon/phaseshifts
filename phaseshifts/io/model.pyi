from typing import Any, Union
from collections.abc import Sequence

VectorLike = Union[tuple[float, float, float], Sequence[float]]
VibrationalDisplacement = Union[float, list[str | float]]

class Position:
    x: float
    y: float
    z: float

    def __init__(self, x: float, y: float, z: float) -> None: ...
    def to_dict(self) -> dict[str, float]: ...

class UnitCell:
    a1: tuple[float, float, float]
    a2: tuple[float, float, float]
    a3: tuple[float, float, float]

    def __init__(self, a1: VectorLike, a2: VectorLike, a3: VectorLike) -> None: ...
    def to_dict(self) -> dict[str, Any]: ...

class SuperstructureMatrix:
    m1: tuple[float, float, float]
    m2: tuple[float, float, float]

    def __init__(self, m1: VectorLike, m2: VectorLike) -> None: ...
    def to_dict(self) -> dict[str, Any]: ...

class AtomParameters:
    phase_file: str
    position: Position
    vibrational_displacement: VibrationalDisplacement

    def __init__(
        self,
        phase_file: str,
        position: Position,
        vibrational_displacement: VibrationalDisplacement,
        valence: float | None = None,
    ) -> None: ...
    def to_dict(self) -> dict[str, Any]: ...

class EnergyRange:
    initial: float
    final: float
    step: float

    def __init__(self, initial: float, final: float, step: float) -> None: ...
    def to_dict(self) -> dict[str, float]: ...

class InputParameters:
    system_name: str
    unit_cell: UnitCell
    superstructure_matrix: SuperstructureMatrix
    overlayers: list[AtomParameters]
    bulk_layers: list[AtomParameters]
    minimum_radius: dict[str, float]
    optical_potential: tuple[float, float]
    energy_range: EnergyRange
    polar_incidence_angle: float
    azimuthal_incidence_angle: float
    epsilon: float
    maximum_angular_momentum: int
    sample_temperature: float

    def __init__(
        self,
        system_name: str,
        unit_cell: UnitCell,
        superstructure_matrix: SuperstructureMatrix,
        overlayers: list[AtomParameters],
        bulk_layers: list[AtomParameters],
        minimum_radius: dict[str, float],
        energy_range: EnergyRange,
        optical_potential: tuple[float, float] = ...,
        polar_incidence_angle: float = ...,
        azimuthal_incidence_angle: float = ...,
        epsilon: float = ...,
        maximum_angular_momentum: int = ...,
        sample_temperature: float = ...,
    ) -> None: ...
    def to_dict(self) -> dict[str, Any]: ...
