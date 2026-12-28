import argparse
from typing import Literal

BMTZ_SUFFIX: str
MUFFTIN_SUFFIX: str
VIPERLEED_FILE: str
PROGRAMS_NEEDED: str
MAX_ENERGIES: int
MAX_L: int

def required_length(nmin: int, nmax: int) -> type[argparse.Action]: ...

class Wrapper:
    def __init__(self, **kwargs) -> None: ...
    @staticmethod
    def autogen_from_input(bulk_file, slab_file, tmp_dir=..., model_name=..., **kwargs): ...

class CLIError(Exception):
    def __init__(self, msg) -> None: ...
    def __str__(self) -> str: ...

def main(argv=...) -> Literal[0, 2] | None: ...
