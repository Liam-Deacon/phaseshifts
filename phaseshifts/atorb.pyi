from collections.abc import Callable
from typing import Any, Literal
from phaseshifts.elements import Element
from phaseshifts.validation.atorb import (
    AtorbElectron as AtorbElectron,
    AtorbInputModel as AtorbInputModel,
    coerce_model as coerce_model,
    parse_relic as parse_relic,
    read_atorb_records as read_atorb_records,
    render_atorb_file as render_atorb_file,
    validate_atorb_file as validate_atorb_file,
)

ElementBackendType = Literal["mendeleev", "elementy", "periodictable"]
elements_dict: dict[str, str]
eeasisss_hartfock: Callable[..., Any]

def get_element(element: str | int | Element, backend: ElementBackendType | None = ...) -> Element: ...
def get_electron_config(element_obj: Element) -> str: ...
def find_density(symbol: str, folder: str) -> str | None: ...
def get_substr_positions(string: str, substring: str = ...) -> list[int]: ...

class Atorb:
    atlib: str
    userhome: str
    datalib: str
    ngrid: int
    rel: bool
    exchange: float
    relic: int
    mixing_SCF: float
    tolerance: float
    xnum: float
    ifil: int
    fmt: str
    def __init__(
        self,
        ngrid: int = ...,
        rel: bool = ...,
        exchange: float = ...,
        relic: int = ...,
        mixing_SCF: float = ...,
        tolerance: float = ...,
        xnum: int = ...,
        ifil: int = ...,
        **kwargs: Any,
    ) -> None: ...
    def gen_conf_file(self, conf_file: str = ...) -> None: ...
    def update_config(self, conf: str | dict[str, Any]) -> None: ...
    def get_conf_parameters(self, conf_file: str = ...) -> list[tuple[str, str]]: ...
    @staticmethod
    def get_quantum_info(shell: str) -> tuple[int, int, list[float], list[float]]: ...
    @staticmethod
    def replace_core_config(electron_config: str) -> str: ...
    @staticmethod
    def gen_input(element: str | int | Element, **kwargs: Any) -> str: ...
    @staticmethod
    def validate_input_file(input_path: str) -> AtorbInputModel: ...
    @staticmethod
    def calculate_Q_density(**kwargs: Any) -> str: ...

class EEASiSSSAtorb(Atorb):
    def __init__(self, ifil: int = ..., **kwargs: Any) -> None: ...
    def get_conf_parameters(self, conf_file: str = ...) -> dict[str, str]: ...  # type: ignore[override]
    @staticmethod
    def gen_input(elements: list[str | int | Element] | None = ..., atorb_file: str = ..., **kwargs: Any) -> str: ...  # type: ignore[override]
    @staticmethod
    def calculate_Q_density(  # type: ignore[override]
        elements: list[str | int | Element] | None = ...,
        atorb_input: str = ...,
        output_dir: str | None = ...,
        **kwargs: Any,
    ) -> list[str]: ...
