"""The table of the elements."""

import copy
import doctest
import sqlite3

import pytest

from phaseshifts import elements
from phaseshifts.elements import ELEMENTS


def test_examples_in_the_text():
    assert doctest.testmod(elements) == (0, 14)


def test_all_elements_have_a_description():
    """Cn had none because of a wrong name, and each question for it was a RecursionError."""
    assert all(len(element.description) > 50 for element in ELEMENTS)
    assert "Copernicus" in ELEMENTS["Cn"].description


def test_sql():
    connection = sqlite3.connect(":memory:")
    connection.executescript(elements.sqlite_script())
    assert connection.execute("SELECT number, symbol, name, mass FROM element ORDER BY number").fetchall() == [
        (element.number, element.symbol, element.name, element.mass) for element in ELEMENTS
    ]
    for table, name in (("isotope", "isotopes"), ("eleconfig", "eleconfig_dict"), ("ionenergy", "ionenergy")):
        rows = connection.execute('SELECT count(*) FROM "%s"' % table).fetchone()[0]
        assert rows == sum(len(getattr(element, name)) for element in ELEMENTS)
    connection.close()


@pytest.mark.parametrize("name, value", [("period", 8), ("group", 0), ("block", "h"), ("series", 11)])
def test_a_wrong_place_in_the_table(name, value):
    element = copy.copy(ELEMENTS["Cu"])
    element.validate()
    setattr(element, name, value)
    with pytest.raises(ValueError, match="Cu - there is no %s %r" % (name, value)):
        element.validate()


def test_unknown_element():
    with pytest.raises(KeyError, match="Xx"):
        ELEMENTS["Xx"]
    assert [element.symbol for element in ELEMENTS[1:4]] == ["H", "He", "Li"]
