import os
from typing import Any, List, Optional, Sequence, Tuple, Union

_Name = Union[str, "os.PathLike[str]"]

HARTREE: float
VERBOSE: int

class Conphas:
    """Phase shifts without jumps by multiples of pi, for CLEED, ViPErLEED and plots."""

    input_files: List[_Name]
    output_file: Optional[_Name]
    format: Optional[str]
    lmax: int
    v0_params: Optional[Sequence[float]]
    data: List[float]  # only after read_datafile

    def __init__(
        self,
        input_files: Union[None, _Name, Sequence[_Name]] = ...,
        output_file: Optional[_Name] = ...,
        formatting: Optional[str] = ...,
        lmax: Union[None, int, float, str] = ...,
        v0_params: Union[None, List[float], Tuple[float, ...]] = ...,
        **kwargs: Any,
    ) -> None: ...
    def __getattr__(self, name: str) -> Any: ...  # the other arguments of the constructor
    def set_input_files(self, input_files: Union[None, _Name, Sequence[_Name]] = ...) -> None: ...
    def set_output_file(self, output_file: _Name) -> None: ...
    def set_format(self, formatting: Optional[str] = ...) -> None: ...
    def set_lmax(self, lmax: Union[None, int, float, str]) -> None: ...
    def load_data(self, filename: _Name) -> Tuple[float, float, int, int, List[float]]: ...
    def read_datafile(self, filename: _Name) -> None: ...
    @staticmethod
    def split_phasout(filename: _Name, output_filenames: Union[None, _Name, Sequence[_Name]] = ...) -> List[_Name]: ...
    def calculate(self) -> None: ...
