"""The table of the elements."""

import copy
import doctest
import sqlite3
from types import SimpleNamespace

import pytest

from phaseshifts import atorb, elements
from phaseshifts.elements import ELEMENTS


def test_examples_in_the_text(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)  # some examples write a file
    assert doctest.testmod(elements) == (0, 14)
    assert doctest.testmod(atorb)[0] == 0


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


@pytest.mark.parametrize("backend", ["mendeleev", "elementy", "periodictable", None])
def test_other_tables_have_the_elements_after_cn(monkeypatch, backend):
    """Two of the names had a mistake, so these libraries were never used, and the search in one was wrong."""
    own = SimpleNamespace(protons=113, symbol="Nh", name="Nihonium", econf="[Rn] 5f14 6d10 7s2 7p1")
    lower = SimpleNamespace(number=113, symbol="Nh", name="nihonium")
    monkeypatch.setattr(atorb, "mendeleev", SimpleNamespace(get_all_elements=lambda: [own]))
    monkeypatch.setattr(atorb, "elementy", SimpleNamespace(PeriodicTable=lambda: SimpleNamespace(elements=[own])))
    monkeypatch.setattr(atorb, "periodictable", SimpleNamespace(elements=[lower]))
    for name in (113, "Nh", "Nihonium"):
        assert atorb.get_element(name, backend) is (lower if backend == "periodictable" else own)
    assert atorb.get_element("Cu", backend) is ELEMENTS["Cu"]
    with pytest.raises(LookupError, match="Unable to match element Xx"):
        atorb.get_element("Xx", backend)


def test_input_for_an_object_of_the_table(tmp_path):
    """This was a LookupError. The input is the same as for the symbol."""
    texts = []
    for element in (ELEMENTS["Fe"], "Fe", 26):
        path = atorb.Atorb.gen_input(element, filename=str(tmp_path / "atorb_Fe.txt"), output="at_Fe.i")
        with open(path) as f:
            texts.append(f.read())
    assert texts[0] == texts[1] == texts[2] and "at_Fe.i" in texts[0]


def test_no_other_table(monkeypatch):
    for name in ("mendeleev", "elementy", "periodictable"):
        monkeypatch.setattr(atorb, name, None)
    with pytest.raises(LookupError, match="Unable to match element Nh"):
        atorb.get_element("Nh")
