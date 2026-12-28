"""
A program of a user. pytest runs it, and mypy checks it with the files *.pyi, so both have to agree about the types.

About ten of these lines were an error of mypy, for example the atomic number of an atom and a slice of the elements.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from phaseshifts import cli
from phaseshifts.atorb import Atorb, EEASiSSSAtorb, get_element, validate_atorb_file
from phaseshifts.bvh import PhaseShifts
from phaseshifts.elements import ELEMENTS, Element, ElementError
from phaseshifts.io import CleedpyYamlAdapter, Position
from phaseshifts.model import Atom, MTZ_model, Unitcell
from phaseshifts.phsh import main
from phaseshifts.validation.atorb import AtorbInputModel, ValidationError


def test_an_atom() -> None:
    atom = Atom("Cu", np.array([0.0, 0.0, 1.8]), valence=0.5)
    number: int = atom.Z
    element: Element = atom.element
    symbol: str = atom.symbol
    valence: float = atom.valence
    assert (number, symbol, valence) == (29, "Cu", 0.5)
    assert element.number == 29 and Atom("Cu", (0.0, 0.0, 1.8)).__ne__(Atom("Ni"))
    assert Atom("Cu", symbol="Cu_own").symbol == "Cu_own"  # an argument with any name is an attribute, as before


def test_a_model() -> None:
    model = MTZ_model(Unitcell(3.6, 3.6, np.eye(3) * 3.6), [Atom("Cu"), Atom("Ni", [1.8, 1.8, 0.0])])
    elements: set[Element] = model.elements
    types: list[Atom] = model.unique_atoms
    assert {element.symbol for element in elements} == {atom.tag for atom in types} == {"Cu", "Ni"}


def test_the_elements() -> None:
    some: list[Element] = ELEMENTS[1:4]
    one: Element = ELEMENTS["Cu"]
    error: AssertionError = ElementError("text")
    assert [element.symbol for element in some] == ["H", "He", "Li"]
    assert one is ELEMENTS[29] is get_element(one) and isinstance(error, ValueError)


def test_the_input_of_an_atom(tmp_path: Path) -> None:
    path: str = Atorb.gen_input(ELEMENTS["Cu"], filename=str(tmp_path / "atorb_Cu.txt"))
    values: AtorbInputModel = validate_atorb_file(path)
    Atorb().gen_conf_file(str(tmp_path / "hf.conf"))
    pairs: list[tuple[str, str]] = Atorb().get_conf_parameters(str(tmp_path / "hf.conf"))
    settings: dict[str, str] = EEASiSSSAtorb().get_conf_parameters(str(tmp_path / "hf.conf"))
    assert values.z == 29 and pairs[0] == ("ngrid", "1000") and settings["ngrid"] == "1000"
    assert issubclass(ValidationError, ValueError)


def test_the_other_names() -> None:
    place: Position = Position(0, 0, 1)
    assert place.to_dict() == {"x": 0.0, "y": 0.0, "z": 1.0}
    assert all(callable(name) for name in (cli.main, main, PhaseShifts, CleedpyYamlAdapter().read))
