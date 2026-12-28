from typing import Any
from typing_extensions import Self
from pydantic import BaseModel

class ValidationError(ValueError): ...

def coerce_model(model_cls, data): ...
def parse_relic(value: Any) -> int: ...
def read_atorb_records(filename: str) -> tuple[list[str], list[int]]: ...

class AtorbElectron(BaseModel):

    n: int
    l: int
    m: int
    j: float
    s: int
    occ: float
    def ensure_valid(self) -> Self: ...

class AtorbInputModel(BaseModel):

    z: int
    nr: int
    rel: int
    method: str
    relic: int
    nlevels: int
    mixing_scf: float
    eigen_tol: float
    ech: int
    orbitals: list[AtorbElectron]
    output: str
    header: str = ...
    def ensure_valid(self) -> Self: ...

def format_orbital_line(orbital) -> str: ...
def validate_atorb_file(filename) -> AtorbInputModel: ...
def render_atorb_file(model, filename, file_handle=None): ...
