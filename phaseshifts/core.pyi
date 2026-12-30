from pathlib import Path
from types import ModuleType
from typing import Any, NamedTuple

import numpy as np

from phaseshifts.model import MTZ_model

BOHR: float
CLUSTER_BOHR: float
EV: float
ATOM_MODELS: tuple[str, ...]
EXCHANGE: float
TOLERANCE: float
LEFT_OUT: float
MAX_L: int
MAX_L_VIPERLEED: int
RANGE: tuple[float, float, float]
MAX_ENERGIES: int
THICKNESS: float
EMPTY: float
SAME_SPHERE: float
NEEDED: str
NOT_INSTALLED: str
NOT_LOADED: str

class LibraryNotInstalled(ImportError): ...

class WrongLibraryVersion(ImportError):
    status: int

class AtomPhases(NamedTuple):
    name: str
    radius: float
    charge: float
    sphere: float | None
    phases: np.ndarray
    lmax: int
    enough: int

class Calculation(NamedTuple):
    energies: np.ndarray
    atoms: list[AtomPhases]
    constant: float
    version: str
    atom_model: str
    exchange: float
    notes: list[str]

def _wheel() -> tuple[str, Path, str] | None: ...
def library() -> tuple[ModuleType, str]: ...
def energy_grid(start: float, stop: float, step: float) -> np.ndarray: ...
def calculate(
    bulk: MTZ_model,
    slab: MTZ_model,
    energies: Any,
    lmax: int | str = ...,
    atom_model: str = ...,
    exchange: float | None = ...,
    tolerance: float = ...,
    first_repeat: int | None = ...,
    bohr: float = ...,
    limit: int = ...,
) -> Calculation: ...
def run(
    bulk_file: str,
    slab_file: str,
    tmp_dir: str | None = ...,
    structured_input: str | None = ...,
    lmax: int | str | None = ...,
    atom_model: str = ...,
    exchange: float | None = ...,
    tolerance: float = ...,
    **kwargs: Any,
) -> list[str]: ...
