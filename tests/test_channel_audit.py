"""The example core/docs/examples/channel_audit: which phase shifts did a highest l leave out?"""

import importlib.util
import subprocess
import sys
from pathlib import Path

import numpy as np
import pytest

import phaseshifts

ROOT = Path(__file__).resolve().parent.parent
FOLDER = ROOT / "core" / "docs" / "examples" / "channel_audit"
if not (ROOT / "core").is_dir():
    pytest.skip("the source archive does not have the folder core", allow_module_level=True)

spec = importlib.util.spec_from_file_location("channel_audit", FOLDER / "channel_audit.py")
channel_audit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(channel_audit)
audit, report = channel_audit.audit, channel_audit.report

BELOW, ABOVE, UNKNOWN = "below the tolerance at all given energies", "above the tolerance", "cannot say"
INVENTED = FOLDER / "invented.ph"


def command(*arguments):
    return subprocess.run(
        [sys.executable, str(FOLDER / "channel_audit.py"), *map(str, arguments)],
        capture_output=True,
        text=True,
        check=False,
    )


def test_the_invented_peak_is_found_and_the_last_row_alone_passes():
    energies, phases = channel_audit.read_table(INVENTED)
    result = audit(energies, phases, 2, 0.01)
    assert result.answer == ABOVE
    assert result.largest == (pytest.approx(0.15), 60.0, 3)
    assert result.last == (pytest.approx(0.004), 100.0, 3)
    assert audit(energies[[0, 2]], phases[[0, 2]], 2, 0.01).answer == BELOW  # the peak is only in the middle


def test_the_readme_shows_the_output_of_the_command():
    done = command(INVENTED, 2, 0.01)
    assert done.returncode == 0, done.stderr
    assert done.stdout.startswith(ABOVE)
    assert done.stdout in (FOLDER / "README.md").read_text(encoding="utf-8")


def test_the_highest_energy_need_not_be_the_last_row():
    result = audit([100, 20], [[0, 0.2], [0, 0.5]], 0, 0.1)
    assert result.last == (pytest.approx(0.2), 100, 1)
    assert result.largest == (pytest.approx(0.5), 20, 1)


@pytest.mark.parametrize("turns", [-1, 1, 2])
def test_multiples_of_pi_change_nothing(turns):
    random = np.random.default_rng(1)
    energies, phases = np.arange(1.0, 8.0), random.uniform(-1.5, 1.5, (7, 9))
    plain = audit(energies, phases, 3, 0.1)
    for shifted in (phases + turns * np.pi, phases + turns * np.pi * (random.random(phases.shape) < 0.5)):
        result = audit(energies, shifted, 3, 0.1)
        assert result.answer == plain.answer
        for one, other in ((result.largest, plain.largest), (result.last, plain.last)):
            assert abs(one[0] - other[0]) <= 1e-12 and one[1:] == other[1:]


@pytest.mark.parametrize("turns", [-1, 0, 1, 2])
@pytest.mark.parametrize("sign", [-1, 1])
def test_a_value_equal_to_the_tolerance_is_above(turns, sign):
    for tolerance in (0.001, 0.01, 0.1, 1.0):
        phases = np.zeros((2, 2))
        phases[0, 1] = sign * tolerance + turns * np.pi
        assert audit([1, 2], phases, 0, tolerance).answer == ABOVE
        assert audit([1, 2], phases, 0, tolerance + 1e-9).answer == BELOW


def test_a_small_size_is_not_shown_as_zero():
    result = audit([1, 2], [[0, 1.1e-9], [0, 0]], 0, 1e-9)
    assert result.answer == ABOVE and "1.1e-09 rad at 1 eV" in report(result, 1e-9)


def table(value=0.0, column=2):
    phases = np.zeros((2, 3))
    phases[0, column] = value
    return phases


@pytest.mark.parametrize(
    "energies, phases, l, tolerance",
    [
        ([1, 2], table(), 2, 0.1),  # no l above
        ([1, 2], table(), 7, 0.1),
        ([1], np.zeros((1, 3)), 1, 0.1),
        ([1, 1], table(), 1, 0.1),  # one energy two times
        ([1, 2, 2], [[0, 0.01], [0, 0.02], [0, 0.6]], 0, 0.1),  # which one is the last?
        ([1, 2], table(1e16), 1, 0.1),  # its rounding error is larger than pi
        ([1, 2], table(-1001.0), 1, 0.1),
        ([], np.empty((0, 3)), 1, 0.1),
        ([1, np.nan], table(), 1, 0.1),
        ([1, np.inf], table(), 1, 0.1),
        ([1, 2], table(np.nan), 1, 0.1),
        ([1, 2], table(-np.inf), 1, 0.1),
        ([1, 2], table(np.nan, column=0), 1, 0.1),  # also in an l which is not left out
    ],
)
def test_cannot_say(energies, phases, l, tolerance):
    result = audit(energies, phases, l, tolerance)
    assert (result.answer, result.largest, result.last) == (UNKNOWN, None, None)
    assert result.reason
    text = report(result, tolerance)
    assert text.startswith(UNKNOWN) and "below" not in text


@pytest.mark.parametrize(
    "energies, phases, l, tolerance",
    [
        ([1, 2], np.zeros(3), 0, 0.1),
        ([1, 2, 3], np.zeros((2, 3)), 0, 0.1),
        ([1, 2], np.zeros((2, 3)), -1, 0.1),
        ([1, 2], np.zeros((2, 3)), 0.5, 0.1),
        ([1, 2], np.zeros((2, 3)), 2.5, 0.1),  # above the last l, so no slice refuses it
        *(([1, 2], np.zeros((2, 3)), 0, wrong) for wrong in (np.nan, np.inf, -0.1, 0, 1e-13, 1.6)),
    ],
)
def test_wrong_input(energies, phases, l, tolerance):
    with pytest.raises((ValueError, TypeError)):
        audit(energies, phases, l, tolerance)


def test_a_file_which_the_reader_refuses_gives_no_answer(tmp_path):
    wrong = tmp_path / "wrong.ph"
    wrong.write_text(INVENTED.read_text(encoding="utf-8").replace("0.150000", "nan"), encoding="utf-8")
    done = command(wrong, 2, 0.01)
    assert done.returncode != 0 and "is wrong" in done.stderr
    assert done.stdout == ""


def test_a_real_potential(tmp_path, monkeypatch):
    """An example of the whole way from input files to the answer. It says nothing about the accuracy."""
    pytest.importorskip("phaseshifts_core")
    from phaseshifts import core

    example = Path(phaseshifts.__file__).parent / "examples" / "CLEED" / "nicu"
    monkeypatch.chdir(tmp_path)
    core.run(
        str(example / "Ni111_Cu.bul"),
        str(example / "Ni111_Cu.inp"),
        tmp_dir=str(tmp_path),
        lmax=18,
        range=(20, 300, 10),
    )
    energies, phases = channel_audit.read_table(tmp_path / "Ni_metal.ph")
    assert phases.shape == (29, 19)
    result = audit(energies, phases, 8, 0.01)
    assert result.answer in (ABOVE, BELOW)
    assert result.largest[0] >= result.last[0]
    print(report(result, 0.01))
