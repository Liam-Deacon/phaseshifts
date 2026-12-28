import os
from typing import Any
from collections.abc import Sequence

_Name = str | os.PathLike[str]

HARTREE: float
VERBOSE: int

class Conphas:

    input_files: list[_Name]
    output_file: _Name | None
    format: str | None
    lmax: int
    v0_params: Sequence[float] | None
    data: list[float]  # only after read_datafile

    def __init__(
        self,
        input_files: None | _Name | Sequence[_Name] = ...,
        output_file: _Name | None = ...,
        formatting: str | None = ...,
        lmax: None | int | float | str = ...,
        v0_params: None | list[float] | tuple[float, ...] = ...,
        **kwargs: Any,
    ) -> None: ...
    def __getattr__(self, name: str) -> Any: ...  # the other arguments of the constructor
    def set_input_files(self, input_files: None | _Name | Sequence[_Name] = ...) -> None: ...
    def set_output_file(self, output_file: _Name) -> None: ...
    def set_format(self, formatting: str | None = ...) -> None: ...
    def set_lmax(self, lmax: None | int | float | str) -> None: ...
    def load_data(self, filename: _Name) -> tuple[float, float, int, int, list[float]]: ...
    def read_datafile(self, filename: _Name) -> None: ...
    @staticmethod
    def split_phasout(filename: _Name, output_filenames: None | _Name | Sequence[_Name] = ...) -> list[_Name]: ...
    def calculate(self) -> None: ...

# for phaseshifts.eeasisss
_Site: Any
_viper: Any
