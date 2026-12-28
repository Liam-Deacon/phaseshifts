from collections.abc import Callable, Iterator

from typing import Any, overload

__all__ = ["ELEMENTS"]

class lazyattr:
    func: Callable[..., Any]

    __slots__: list[str]
    def __init__(self, func: Callable[..., Any]) -> None: ...
    def __get__(self, instance: Any, owner: Any) -> Any: ...

class Isotope:

    __slots__: list[str]
    mass: float
    abundance: float
    massnumber: int
    def __init__(self, mass: float = ..., abundance: float = ..., massnumber: int = ...) -> None: ...
    def __str__(self) -> str: ...
    def __repr__(self) -> str: ...

class ElementError(ValueError, AssertionError): ...

class Element:

    number: int
    symbol: str
    name: str
    group: int
    period: int
    block: str
    series: int
    protons: int
    neutrons: int
    nominalmass: int
    electrons: int
    mass: float
    exactmass: float
    eleneg: float
    covrad: float
    atmrad: float
    vdwrad: float
    tboil: float
    tmelt: float
    density: float
    oxistates: str
    eleaffin: float
    eleconfig: str
    eleconfig_dict: dict[tuple[int, str], int]
    eleshells: tuple[int, ...]
    ionenergy: tuple[float, ...]
    isotopes: dict[int, Isotope]
    description: str

    def __init__(self, number: int, symbol: str, name: str, **kwargs: Any) -> None: ...
    def __str__(self) -> str: ...
    def __repr__(self) -> str: ...
    def validate(self) -> None: ...

class ElementsDict:
    def __init__(self, *elements: Element) -> None: ...
    def __str__(self) -> str: ...
    def __contains__(self, item: object) -> bool: ...
    def __iter__(self) -> Iterator[Element]: ...
    def __len__(self) -> int: ...
    @overload
    def __getitem__(self, key: int | str) -> Element: ...
    @overload
    def __getitem__(self, key: slice) -> list[Element]: ...
    def get(self, key: int | str, default: Element | None = ...) -> Element | None: ...

ELEMENTS: ElementsDict
PERIODS: dict[int, str]
BLOCKS: dict[str, str]
GROUPS: dict[int, tuple[str, str]]
SERIES: dict[int, str]

def sqlite_script() -> str: ...
def word_wrap(text: str, linelen: int = ..., indent: int = ..., joinstr: str = ...) -> str: ...
