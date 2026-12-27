"""The phase files for the examples in conphas_examples."""

import re
import shutil
from pathlib import Path

import pytest

from phaseshifts.conphas import HARTREE, Conphas

HERE = Path(__file__).resolve().parent
EXAMPLES = next(HERE / name for name in ("conphas_examples", "examples") if (HERE / name).is_dir())


def numbers(path, skip=0):
    """All numbers of each line. A minus sign starts a new number."""
    lines = Path(str(path)).read_text(encoding="ascii").splitlines()[skip:]
    return [[float(number) for number in re.findall(r"-?\d+\.\d+", line)] for line in lines if line[:1] != "#"]


def assert_same(result, expected):
    assert [len(row) for row in result] == [len(row) for row in expected]
    for row, expected_row in zip(result, expected):
        assert row == pytest.approx(expected_row, abs=1.01e-4)


def run(tmp_path, names, formatting, lmax, output="result.txt", **options):
    """Copy the tables, because a second file is written beside them, and calculate."""
    copies = []
    for i, name in enumerate(names):
        copies.append(str(tmp_path / ("%i_%s" % (i, Path(name).name))))
        shutil.copy(str(EXAMPLES / name), copies[-1])
    options.update(input_files=copies, output_file=str(tmp_path / output), formatting=formatting, lmax=lmax)
    Conphas(**options).calculate()
    return tmp_path / output


@pytest.mark.parametrize("folder", ["relativistic", "cavity", "williams"])
@pytest.mark.parametrize("name", ["Ag_metal", "S_top"])
def test_tables_of_the_programs(tmp_path, folder, name):
    table = "%s/%s.ph" % (folder, name)
    expected = EXAMPLES / folder / (name + ".phs")

    cleed = run(tmp_path, [table], "cleed", 8, "a.phs")
    assert cleed.read_text().split()[:2] == expected.read_text().split()[:2]
    assert_same(numbers(cleed, skip=1), numbers(expected, skip=1))
    assert_same(numbers(run(tmp_path, [table], None, 8, "b.phs")), numbers(expected, skip=1))
    assert_same(numbers(run(tmp_path, [table], "curve", 8, "c.cur")), numbers(EXAMPLES / folder / (name + ".cur")))


@pytest.mark.parametrize("name, lmax", [("jumps", 1), ("number_of_phases", 2)])
def test_tables_written_by_hand(tmp_path, name, lmax):
    result = run(tmp_path, ["by_hand/%s.ph" % name], "CLEED", lmax)
    expected = EXAMPLES / "by_hand" / (name + "_expected.phs")

    assert result.read_text().split()[:2] == expected.read_text().split()[:2]
    assert_same(numbers(result, skip=1), numbers(expected, skip=1))


@pytest.mark.parametrize("formatting", ["viper", "viperleed"])
@pytest.mark.parametrize(
    "name, tables, lmax", [("two_sites", ["jumps", "jumps"], 1), ("twelve_phases", ["twelve_phases"], 11)]
)
def test_viperleed_has_fixed_columns(tmp_path, formatting, name, tables, lmax):
    result = run(tmp_path, ["by_hand/%s.ph" % table for table in tables], formatting, lmax).read_text().splitlines()
    expected = (EXAMPLES / "by_hand" / (name + "_expected_viperleed.txt")).read_text().splitlines()

    assert result[0].split()[:6] == expected[0].split()
    assert int(result[0][:3]) == len(tables)
    assert result[1:] == expected[1:]


def test_neighbours_in_a_curve_differ_by_at_most_half_of_pi(tmp_path):
    rows = numbers(run(tmp_path, ["by_hand/jumps.ph"], "curve", 1))

    assert [row[0] for row in rows] == pytest.approx([energy / HARTREE for energy in (10, 20, 30, 40, 50)], abs=1e-4)
    for l in (1, 2):
        assert all(abs(row[l] - before[l]) <= 1.5709 for row, before in zip(rows[1:], rows))


@pytest.mark.parametrize("names", [["a.ph", "b.ph"], ["a.ph"]])
def test_split_a_file_with_two_tables(tmp_path, monkeypatch, names):
    monkeypatch.chdir(tmp_path)

    written = Conphas.split_phasout(
        filename=str(EXAMPLES / "split" / "two_tables.txt"), output_filenames=[str(tmp_path / name) for name in names]
    )

    assert len(set(written)) == 2
    assert written[: len(names)] == [str(tmp_path / name) for name in names]
    texts = [Path(name).read_text() for name in written]
    assert texts == [(EXAMPLES / "split" / name).read_text() for name in ("first_expected.ph", "second_expected.ph")]


def test_the_table_limits_l(tmp_path, capsys):
    result = run(tmp_path, ["cavity/S_top.ph"], "cleed", 12)

    assert result.read_text().split()[1] == "11"
    assert "ends at l = 11, lmax is 11 instead of 12" in capsys.readouterr().out
