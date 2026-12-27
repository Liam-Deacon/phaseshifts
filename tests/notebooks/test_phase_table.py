"""The table which the notebooks use to exchange phase shifts."""

import hashlib
import importlib.util
import pathlib

import numpy as np
import pytest

FOLDER = pathlib.Path(__file__).resolve().parents[2] / "notebooks"
spec = importlib.util.spec_from_file_location("phase_table", str(FOLDER / "phase_table.py"))
pt = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pt)

GOOD = pt.Phases(
    "own", "1", "0123456789abcdef", "Ni surface", "mean", np.array([20.0, 25.5]), np.array([[0.1, -0.2], [3.2, 0.0]])
)


def test_a_table_can_be_written_and_read(tmp_path):
    other = GOOD._replace(spin="up", phase=np.array([[0.123456, 1, 2], [3, 4, 5.0]]))
    pt.write_table(str(tmp_path / "t.csv"), [GOOD, other])
    first, second = pt.read_table(str(tmp_path / "t.csv"))
    assert first[:5] == GOOD[:5] and second[:5] == other[:5]
    assert np.array_equal(first.energy, GOOD.energy) and np.array_equal(first.phase, GOOD.phase)
    assert np.allclose(second.phase, other.phase, atol=5e-6)


def test_the_form_of_the_file(tmp_path):
    pt.write_table(str(tmp_path / "t.csv"), [GOOD])
    lines = (tmp_path / "t.csv").read_text().splitlines()
    assert lines[0] == "program,version,input_sha256,element,energy_eV,l,spin,phase_rad"
    assert lines[1] == "own,1,0123456789abcdef,Ni surface,20.0000,0,mean,0.10000"
    assert len(lines) == 5


@pytest.mark.parametrize(
    "change",
    [
        {"spin": "both"},
        {"energy": np.array([20.0])},
        {"energy": np.array([25.0, 20.0])},
        {"energy": np.array([0.0, 20.0])},
        {"phase": np.array([[0.1, np.nan], [0.1, 0.2]])},
        {"phase": np.array([0.1, 0.2])},
    ],
)
def test_wrong_values_are_not_written(tmp_path, change):
    with pytest.raises(ValueError, match="own, Ni surface"):
        pt.write_table(str(tmp_path / "t.csv"), [GOOD._replace(**change)])
    assert not (tmp_path / "t.csv").exists()


@pytest.mark.parametrize(
    "old, new, message",
    [
        ("energy_eV", "energy", "columns"),
        ("20.0000,1,", "20.0000,0,", "twice"),
        ("20.0000,1,", "20.0000,2,", "not the same l"),
        ("0.10000", "nan", "not a number"),
    ],
)
def test_a_damaged_file_is_an_error(tmp_path, old, new, message):
    pt.write_table(str(tmp_path / "t.csv"), [GOOD])
    text = (tmp_path / "t.csv").read_text()
    (tmp_path / "t.csv").write_text(text.replace(old, new, 1))
    with pytest.raises(ValueError, match=message):
        pt.read_table(str(tmp_path / "t.csv"))


def test_select_needs_exactly_one_result():
    results = [GOOD, GOOD._replace(spin="up")]
    assert pt.select(results, spin="up").spin == "up"
    with pytest.raises(ValueError, match="2 results"):
        pt.select(results, element="Ni surface")
    with pytest.raises(ValueError, match="0 results"):
        pt.select(results, element="Cu")


def test_checksum(tmp_path):
    (tmp_path / "x").write_bytes(b"abc\r\n")
    assert pt.checksum(str(tmp_path / "x")) == hashlib.sha256(b"abc\r\n").hexdigest()[:16]


def test_multiples_of_pi_have_no_meaning():
    phase = np.linspace(-1.4, 4.0, 40)[:, None] * np.array([1.0, -0.7])
    folded = pt.wrap(phase)
    assert np.abs(folded).max() <= np.pi / 2 and np.allclose(pt.wrap(phase - folded), 0)
    assert np.allclose(pt.continuous(folded) - phase, pt.continuous(folded)[0] - phase[0])
    assert np.allclose(pt.continuous(phase + np.pi * (np.arange(40) % 3)[:, None]), phase)
    assert np.allclose(pt.scattering_factor(folded), pt.scattering_factor(phase))


def test_the_recorded_tables_can_be_read():
    files = sorted((FOLDER / "data").glob("*_phases.csv"))
    assert files
    for file in files:
        assert pt.read_table(str(file))
