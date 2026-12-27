"""Input, errors, output formats and old calls of phaseshifts.conphas. The examples are in test_conphas.py."""

import ast
import errno
import getpass
import inspect
import io
import math
import os
import re
import sys
import time
import warnings
from pathlib import Path

import pytest

from phaseshifts import conphas
from phaseshifts.bvh import corrections
from phaseshifts.conphas import HARTREE, Conphas

EXAMPLES = Path(__file__).resolve().parent / "conphas_examples"
SPLIT = EXAMPLES / "split" / "two_tables.txt"
ROWS = [[20, 0.1, -0.2, 0.3], [25, 0.15, -0.25, 0.35]]
VIPER = "   -10.17    -0.08   -74.19    19.18 phaseshifts "


@pytest.fixture(autouse=True)
def work(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)


def write(name, rows, title="OWN TABLE", size=None, decimals=4):
    """Write a table for the energies and phases in rows. Without a size it is the highest l."""
    size = len(rows[0]) - 2 if size is None else size
    text = title + "\n%10.4f%10.4f%5i%5i\n" % (rows[0][0], 5, len(rows), size)
    for row in rows:
        text += (
            "%9.4f" % row[0]
            + "".join("%*.*f" % (decimals + 4 + (phase >= 100), decimals, phase) for phase in row[1:])
            + "\n"
        )
    Path(name).write_text(text)
    return name


def run(names, formatting=None, lmax=10, **options):
    """Calculate, and return the lines of the output file."""
    Conphas(names if isinstance(names, list) else [names], "out.txt", formatting, lmax, **options).calculate()
    text = Path("out.txt").read_bytes().decode("ascii")
    assert text.endswith("\n") and "\r" not in text and "\n\n" not in text
    return text.splitlines()


def curves(lines):
    """The phases of each l from the lines of a file without header."""
    return list(zip(*[[float(text) for text in re.findall(r"-?\d+\.\d{4}", line)] for line in lines[1::2]]))


# ---------------------------------------------------------------------------------------------------------------------
# the same files as before


@pytest.mark.parametrize("folder", ["relativistic", "cavity", "williams"])
@pytest.mark.parametrize("name", ["Ag_metal", "S_top"])
def test_each_character_of_the_old_files(folder, name):
    table = EXAMPLES / folder / (name + ".ph")
    Path("table.ph").write_bytes(table.read_bytes())

    assert run("table.ph", None, 8) == table.with_suffix(".phs").read_text().splitlines()[1:]
    old = [line.rstrip() for line in table.with_suffix(".cur").read_text().splitlines()]
    assert run("table.ph", "curve", 8)[1:] == old[1:]


def test_the_file_for_plots_is_the_same():
    Path("S_top.ph").write_bytes((EXAMPLES / "relativistic" / "S_top.ph").read_bytes())
    run("S_top.ph", "cleed", 8)
    assert Path("dataph_S_top.d").read_text() == (EXAMPLES / "relativistic" / "dataph_S_top.d").read_text()


# ---------------------------------------------------------------------------------------------------------------------
# input


def test_load_data_knows_both_kinds_of_tables():
    con = Conphas()
    flat = [number for row in ROWS for number in row]

    assert con.load_data(write("a.ph", ROWS)) == (20.0, 5.0, 2, 2, flat)
    assert con.load_data(write("b.ph", ROWS, "  NON-RELATIVISTIC X", size=3)) == (20.0, 5.0, 2, 2, flat)
    assert con.load_data(write("c.ph", ROWS[:1])) == (20.0, 5.0, 1, 2, flat[:4])  # the step of line 2
    # this program writes 1.0000 and 0.2500 into line 2, which is in Hartree
    assert con.load_data(str(EXAMPLES / "cavity" / "S_top.ph"))[:4] == (27.21, 6.8025, 45, 11)


@pytest.mark.parametrize(
    "text",
    [
        "20.0000-0.95800-0.52408 0.05501\n25.0000-0.00000 1.00000-1.00000\n",
        "20.0000\n-0.95800-0.52408\n\n0.05501 25.0000\n-0.00000 1.00000\n-1.00000",
        "  20.0000\t-.95800 -.52408 .05501 25 -0. 1 -1.0  \n   \n",
    ],
)
def test_numbers_without_blanks_and_line_ends_without_meaning(text):
    Path("a.ph").write_text("TITLE\n 20.0 5.0 2 2\n" + text)
    data = Conphas().load_data("a.ph")[-1]
    assert data == [20, -0.958, -0.52408, 0.05501, 25, 0, 1, -1]
    assert math.copysign(1, data[5]) == -1


@pytest.mark.parametrize("line_end", [b"\r\n", b"\r"])
@pytest.mark.parametrize(
    "title", [b"\xef\xbb\xbfNON-RELATIVISTIC", b"NON-RELATIVISTIC Gr\xfc\xdfe", b" NON-RELATIVISTIC"]
)
def test_line_ends_of_windows_and_old_texts(line_end, title):
    lines = Path(write("a.ph", ROWS, size=3)).read_bytes().splitlines()
    Path("a.ph").write_bytes(line_end.join([title] + lines[1:]))
    expected = [" 0.7350", " 0.1000-0.2000 0.3000", " 0.9188", " 0.1500-0.2500 0.3500"]
    assert run("a.ph") == expected


def test_more_than_250_energies():
    rows = [[10 + i, math.atan(i / 100.0), -(i % 3)] for i in range(1200)]
    lines = run(write("a.ph", rows), "cleed", 1)
    assert lines[0].split()[:2] == ["1200", "1"]
    assert len(lines) == 1 + 2 * 1200
    assert float(lines[-2]) == pytest.approx(1209 / HARTREE, abs=1e-4)
    assert Path("dataph_a.d").read_text().count("\n") == 2 * 1202


@pytest.mark.parametrize(
    "text, reason",
    [
        ("", "is empty"),
        (" \n\n", "is empty"),
        ("TITLE\n", "line 2 must have"),
        ("TITLE\n20.0 5.0 2\n", "line 2 must have"),
        ("TITLE\n20.0 5.0 2 1 1\n", "line 2 must have"),
        ("TITLE\n20.0 5.0 2.5 1\n", "line 2 must have"),
        ("TITLE\n20.0 5.0 0 1\n", "line 2 must have"),
        ("TITLE\n20.0 5.0 *** 1\n", "line 2 must have"),
        ("TITLE\n20.0 5.0 1 -1\n20.0\n", "line 2 must have"),
        ("NON-RELATIVISTIC\n20.0 5.0 1 0\n20.0\n", "line 2 must have"),
        ("20.0 5.0 2 1\n20.0 0.1 0.2\n25.0 0.1 0.2\n", "line 2 must have"),  # no title
        ("TITLE\n20.0 5.0 2 1\n20.0 0.1 0.2\n25.0 0.1\n", "5 numbers.*2 energies with 2 phases.*highest l"),
        ("TITLE\n20.0 5.0 2 1\n20.0 0.1 0.2\n", "3 numbers.*are 6 numbers"),
        ("TITLE\n20.0 5.0 2 1\n20.0 0.1 0.2\n25.0 0.1 0.2 0.3\n", "7 numbers"),
        ("TITLE\n20.0 5.0 1 1\n20.0 0.1 0.2\n25.0 0.1 0.2\n", "6 numbers"),
        ("NON-RELATIVISTIC\n20.0 5.0 1 1\n20.0 0.1 0.2\n", "3 numbers.*number of phases"),
        ("TITLE\n20.0 5.0 1 1\n20.0 0.1 NaN\n", "'NaN' is not a number, in line 3"),
        ("TITLE\n20.0 5.0 1 1\n20.0\n 0.1 inf\n", "'inf' is not a number, in line 4"),
        ("TITLE\n20.0 5.0 1 1\n20.0 0.1*******\n", r"'0\.1\*{7}' is not a number"),
        ("TITLE\n20.0 5.0 1 1\n20.0 0.1 *******\n", r"'\*{7}' is not a number"),
        ("TITLE\n20.0 5.0 1 1\n20.0 0.1 0.2E-1\n", "'0.2E-1' is not a number"),
        ("TITLE\n20.0 5.0 1 1\n20.0 0.10000010.20000\n", "is not a number"),
        ("TITLE\n20.0 5.0 1 1\n20.0 0.1 -\n", "'-' is not a number"),
        ("TITLE\n20.0 5.0 1 1\n20.0 0.1 0.2\nTITLE\n20.0 5.0 1 1\n20.0 0.1 0.2\n", "'TITLE' is not a number"),
    ],
)
def test_wrong_tables(text, reason):
    """The message has the name of the file, and the output of an earlier calculation stays."""
    Path("out.txt").write_text("before")
    Path("wrong table.ph").write_text(text)

    with pytest.raises(ValueError, match="(?s)'wrong table.ph'.*" + reason):
        run([write("good.ph", ROWS), "wrong table.ph"])

    assert Path("out.txt").read_text() == "before"
    assert sorted(os.listdir(".")) == ["good.ph", "out.txt", "wrong table.ph"]


def test_names_which_are_missing():
    write("a.ph", ROWS)
    with pytest.raises(ValueError, match="input file"):
        Conphas(output_file="out.txt").calculate()
    with pytest.raises(ValueError, match="output file"):
        Conphas(["a.ph"]).calculate()
    with pytest.raises(FileNotFoundError, match="missing.ph"):
        run(["a.ph", "missing.ph"])
    assert os.listdir(".") == ["a.ph"]
    with pytest.raises(FileNotFoundError, match="nowhere"):
        Conphas(["a.ph"], os.path.join("nowhere", "out.txt")).calculate()


# ---------------------------------------------------------------------------------------------------------------------
# jumps


def test_jumps_in_both_directions_and_at_the_first_energy(capsys):
    smooth = [[3.0 + 0.4 * i, -3.0 - 0.4 * i, 0.5, 1.0] for i in range(8)]
    turns = [
        [0, 0, 0, 0],
        [-1, 1, 0, 0],
        [-2, 2, 0, 0],
        [0, 0, 1, 0],
        [1, -1, -2, 0],
        [-3, 3, 0, 0],
        [0, 0, 0, 0],
        [0] * 4,
    ]
    rows = [[10 * (i + 1)] + [a + math.pi * n for a, n in zip(*pair)] for i, pair in enumerate(zip(smooth, turns))]

    result = curves(run(write("a.ph", rows, decimals=5), None, 3))

    assert list(zip(*result)) == [pytest.approx(row, abs=1.01e-4) for row in smooth]
    text = capsys.readouterr().out
    assert "Jump of -1 pi between 10.0000 and 20.0000 eV removed for l = 0 in 'a.ph'" in text
    assert "Jump of +2 pi between 30.0000 and 40.0000 eV removed for l = 0 in 'a.ph'" in text
    assert "l = 3" not in text and len(text.splitlines()) == 6 + 6 + 3


def test_the_first_phase_stays_as_it_is():
    """It can be far away from zero, and the others follow it."""
    rows = [[10, 7.0], [20, 7.0 - 3 * math.pi], [30, 0.6]]
    assert curves(run(write("a.ph", rows))) == [pytest.approx([7.0, 7.0, 0.6 + 2 * math.pi], abs=1.01e-4)]


def test_verbose_is_only_for_jumps(capsys, monkeypatch):
    write("jump.ph", [[10, 1.5, 0.0], [20, -1.5, 0.0]])
    run("jump.ph", None, 5)
    assert capsys.readouterr().out.splitlines() == [
        "The table 'jump.ph' ends at l = 1, lmax is 1 instead of 5",
        "Jump of -1 pi between 10.0000 and 20.0000 eV removed for l = 0 in 'jump.ph'",
    ]
    monkeypatch.setattr(conphas, "VERBOSE", 0)
    run("jump.ph", None, 5)
    assert capsys.readouterr() == ("The table 'jump.ph' ends at l = 1, lmax is 1 instead of 5\n", "")


# ---------------------------------------------------------------------------------------------------------------------
# the limit of l


@pytest.mark.parametrize("lmax, highest", [(0, 0), (1, 1), ("1", 1), (2.0, 2), (30, 2), ("400", 2)])
def test_lmax(lmax, highest):
    write("a.ph", ROWS)
    assert run("a.ph", "cleed", lmax)[0].split()[1] == str(highest)
    con = Conphas(["a.ph"], "b.txt", "cleed")
    con.set_lmax(lmax)
    assert con.lmax == int(lmax)
    con.calculate()
    assert Path("b.txt").read_text().split()[1] == str(highest)
    assert Path("dataph_a.d").read_text().count('"L = ') == highest + 1


def test_more_than_18_l():
    """The old constructor made an object which could not calculate this."""
    phases = [round(1.5 - 0.1 * l, 4) for l in range(26)]
    write("a.ph", [[20] + phases, [25] + phases])
    assert run("a.ph", "cleed", 25)[0].split()[1] == "25"
    assert [column[1] for column in curves(run("a.ph", None, 25))] == phases


@pytest.mark.parametrize("lmax", [-1, "-1", 1.5, "nine", "", float("nan"), float("inf"), [9]])
def test_wrong_lmax(lmax):
    with pytest.raises(ValueError, match="lmax must be a whole number of 0 or more"):
        Conphas(lmax=lmax)
    con = Conphas(lmax=7)
    with pytest.raises(ValueError, match="lmax"):
        con.set_lmax(lmax)
    con.set_lmax(None)
    assert con.lmax == 7


def test_the_shortest_table_limits_all_files(capsys):
    names = [write("%i.ph" % n, [[20] + [0.1] * n, [25] + [0.2] * n]) for n in (4, 3, 5)]

    lines = run(names, "viper", 4)

    assert [len(line) for line in lines[1:5]] == [7, 21, 21, 21]
    assert capsys.readouterr().out.splitlines() == [
        "The table '4.ph' ends at l = 3, lmax is 2 instead of 4",
        "The table '3.ph' ends at l = 2, lmax is 2 instead of 4",
    ]


# ---------------------------------------------------------------------------------------------------------------------
# several input files


@pytest.fixture
def two():
    return [write("a.ph", ROWS), write("b.ph", [[20, 1, 1.1, 1.2], [25, 1.3, 1.4, 1.5]])]


def test_several_input_files(two):
    rows = [" 0.1000-0.2000 0.3000 1.0000 1.1000 1.2000", " 0.1500-0.2500 0.3500 1.3000 1.4000 1.5000"]

    assert run(two, None) == [" 0.7350", rows[0], " 0.9188", rows[1]]
    assert run(two, "curve") == [
        "# phase shift curve: out.txt",
        "#energy l=0 l=1 l=2 l=0 l=1 l=2",
        " 0.7350  0.1000 -0.2000  0.3000  1.0000  1.1000  1.2000",
        " 0.9188  0.1500 -0.2500  0.3500  1.3000  1.4000  1.5000",
    ]
    lines = run(two[::-1], "viper")
    assert lines[0].startswith("2" + VIPER)
    assert lines[1:] == [" 0.7350", rows[0][21:], rows[0][:21], " 0.9188", rows[1][21:], rows[1][:21]]
    assert sorted(os.listdir(".")) == ["a.ph", "b.ph", "dataph_a.d", "dataph_b.d", "out.txt"]


def test_one_table_for_two_sites(two, capfd):
    lines = run([two[0], two[0]], "viperleed", 3)
    assert lines[2] == lines[3] == " 0.1000-0.2000 0.3000"
    assert capfd.readouterr() == ("The table 'a.ph' ends at l = 2, lmax is 2 instead of 3\n", "")


@pytest.mark.parametrize(
    "rows, reason",
    [
        (ROWS[:1], "'b.ph' has 1 energies, but 'a.ph' has 2"),
        ([ROWS[0], [25.003, 0, 0, 0]], "Energy 2 of 'b.ph' is 25.0030 eV, but it is 25.0000 eV in 'a.ph'"),
        ([[19.9, 0, 0, 0], ROWS[1]], "Energy 1 of 'b.ph' is 19.9000 eV"),
    ],
)
def test_different_energies_are_an_error(two, rows, reason):
    write("b.ph", rows)
    with pytest.raises(ValueError, match=reason):
        run(two)
    assert sorted(os.listdir(".")) == two


def test_the_last_decimal_of_an_energy_can_differ(two):
    """The programs round the energies in a different way, and the output has fewer decimals."""
    write("b.ph", [ROWS[0], [25.0014, 0, 0, 0]])
    assert run(two)[2] == " 0.9188"


# ---------------------------------------------------------------------------------------------------------------------
# output formats


def test_letter_case_and_no_format(recwarn):
    write("a.ph", ROWS)
    expected = [" 0.7350", " 0.1000-0.2000 0.3000", " 0.9188", " 0.1500-0.2500 0.3500"]
    for name in (None, "", "none", "NONE"):
        assert Conphas(formatting=name).format is None
        assert run("a.ph", name) == expected
    assert run("a.ph", "Cleed")[1:] == expected
    assert run("a.ph", "CURVE")[1] == "#energy l=0 l=1 l=2"
    assert run("a.ph", "ViPErLEED")[0].startswith("1" + VIPER)
    assert len(recwarn) == 0


def test_a_format_which_is_not_known():
    write("a.ph", ROWS)
    with pytest.warns(UserWarning, match="'clead' is not known.*cleed, curve, viper, viperleed and none") as seen:
        lines = run("a.ph", "Clead")
    assert lines == run("a.ph", None)
    assert len(seen) == 1 and seen[0].filename == __file__


def test_header_for_cleed(monkeypatch):
    """The unit of the energies would be the word after the two numbers. The time is UTC."""
    monkeypatch.setattr(getpass, "getuser", lambda: "J\u00f6rg\nX")
    monkeypatch.setattr(time, "gmtime", lambda: time.struct_time((2026, 1, 2, 3, 4, 5, 4, 2, 0)))
    header = run(write("a.ph", ROWS), "cleed")[0]
    assert header == "2 2 neng lmax (calculated by J?rg?X on 2026-01-02 at 03:04:05)"
    assert run("a.ph", "viper")[0] == "1" + VIPER + "260102-030405"


@pytest.mark.parametrize("error", [KeyError("uid"), OSError("no user"), ImportError("pwd")])
def test_a_computer_without_a_user_name(monkeypatch, error):
    def getuser():
        raise error

    monkeypatch.setattr(getpass, "getuser", getuser)
    assert "(calculated by somebody on " in run(write("a.ph", ROWS), "cleed")[0]


def test_large_phases_for_cleed_and_plots():
    """CLEED needs a blank between two numbers if the second one is positive."""
    write("a.ph", [[20, 10.5, 9.99996, 11.0, -12.0, 0.5]], decimals=5)
    assert run("a.ph")[1] == " 10.5000 10.0000 11.0000-12.0000 0.5000"
    assert run("a.ph", "curve")[2] == " 0.7350 10.5000 10.0000 11.0000 -12.0000  0.5000"


def test_columns_for_viperleed():
    """Each number has seven columns, and a line has ten of them."""
    phases = [10.5, -9.9999, 0, 1, 2, 3, 4, 5, 6, 7, 8, 9]
    write("a.ph", [[20] + phases, [25] + phases])
    assert run("a.ph", "viper", 9)[2:3] == ["10.5000-9.9999" + "".join("%7.4f" % phase for phase in phases[2:10])]
    lines = run("a.ph", "viper", 11)[2:4]
    assert [float(line[i : i + 7]) for line in lines for i in range(0, len(line), 7)] == phases
    assert [len(line) for line in lines] == [70, 14]


@pytest.mark.parametrize(
    "row, reason",
    [
        ([20, 0.1, -10.0], "The phase for l = 1, energy 1 of 'a.ph' is -10.0000,.* 7 columns"),
        ([20, 0.1, -9.99996], "is -10.0000"),
        ([20, 100, 0.1], "l = 0, energy 1 of 'a.ph' is 100.0000"),
        ([2721.0, 0.1, 0.2], "Energy 1 of 'a.ph' in Hartree is 100.0000"),
    ],
)
def test_too_many_columns_for_viperleed(row, reason):
    write("a.ph", [row, [2700, 0.1, 0.2]], decimals=5)
    with pytest.raises(ValueError, match=reason):
        run("a.ph", "viper")
    assert os.listdir(".") == ["a.ph"]
    assert run("a.ph", "cleed")


@pytest.mark.parametrize("v0_params", [(1, 2.5, -3, 4), [1, 2.5, -3, 4, "not used"]])
def test_v0_params(v0_params):
    header = run(write("a.ph", ROWS), "viper", v0_params=v0_params)[0]
    assert header.startswith("1     1.00     2.50    -3.00     4.00 phaseshifts ")


@pytest.mark.parametrize("v0_params", [[], [1, 2, 3], "1234", 5, [1, 2, 3, "4"], [1, 2, 3, None], (1, 2, 3, math.nan)])
def test_wrong_v0_params(v0_params):
    write("a.ph", ROWS)
    with pytest.raises(ValueError, match="v0_params.*" + re.escape(repr(v0_params))):
        run("a.ph", "viper", v0_params=v0_params)
    assert os.listdir(".") == ["a.ph"]
    run("a.ph", "cleed", v0_params=v0_params)  # not used


# ---------------------------------------------------------------------------------------------------------------------
# the text in a title if a correction of the programs is switched off

REMARK = "(not corrected: sign)"
OTHER = "(not corrected: radius (old), \u03b1)"
TITLES = ["RELATIVISTIC PHASE SHIFTS %s FOR Re (top) FOR x", "NON-RELATIVISTIC PHASE SHIFTS %s FOR", "PHASE SHIFTS %s"]


def write_titles(*titles):
    """Write a file for each title. Its table is always the one of ROWS."""
    names = ["%i.ph" % i for i in range(len(titles))]
    for name, title in zip(names, titles):
        write(name, ROWS, size=3 if title.startswith("NON-") else 2)
        Path(name).write_bytes(title.encode() + b"\n" + Path(name).read_bytes().split(b"\n", 1)[1])
    return names


@pytest.mark.parametrize("title", TITLES)
def test_the_remark_of_a_title_is_in_the_header(title, recwarn):
    names = write_titles(title % REMARK)
    lines = run(names, "cleed")
    assert re.match(r"2 2 neng lmax \(calculated by .*\) \(not corrected: sign\)$", lines[0])
    assert lines[1:] == [" 0.7350", " 0.1000-0.2000 0.3000", " 0.9188", " 0.1500-0.2500 0.3500"]
    lines = run(names, "curve")
    assert lines[:3] == ["# phase shift curve: out.txt", "# " + REMARK, "#energy l=0 l=1 l=2"]
    assert len(lines) == 5 and len(recwarn) == 0


def test_the_header_for_cleed_has_at_most_200_characters(monkeypatch):
    """CLEED reads 255 characters, and takes the rest of a longer line for the first energy."""
    monkeypatch.setattr(getpass, "getuser", lambda: 26 * "a")
    remark = "(not corrected: %s)" % ", ".join(c.name for c in corrections.CORRECTIONS)
    header = run(write_titles(TITLES[0] % remark), "cleed")[0]
    assert len(header) <= 200 and "(not corrected: " in header and header.endswith(", ...)")
    assert "calculated by %s on 2" % (20 * "a") in header
    remark = "(not corrected: %s)" % ", ".join(c.name for c in corrections.CORRECTIONS[:6])
    assert run(write_titles(TITLES[0] % remark), "cleed")[0].endswith(remark)
    for remark in ("(%s)" % (150 * "x"), "(%s)" % (150 * "x,"), "(not corrected: %s)" % (150 * "x")):
        header = run(write_titles(TITLES[0] % remark), "cleed")[0]  # only the remark is cut, not the two numbers
        assert re.match(r"2 2 neng lmax \(calculated by a{20} on 2\S+ at \S+\) \(\S.*x, \.\.\.\)$", header)
        assert 190 < len(header) <= 200


def test_each_remark_is_written_once():
    names = write_titles(
        TITLES[0] % REMARK, TITLES[1] % OTHER, TITLES[2] % REMARK, "TITLE", TITLES[0] % (OTHER + " " + REMARK)
    )
    old = "(not corrected: radius (old), ?)"
    assert run(names, "curve")[1:4] == ["# " + REMARK, "# " + old, "#energy" + 5 * " l=0 l=1 l=2"]
    assert run(names[4:], "cleed")[0].endswith(") %s %s" % (old, REMARK))
    assert run(write_titles("PHASE SHIFTS (another text) FOR Re"), "curve")[1] == "# (another text)"


@pytest.mark.parametrize("formatting, start", [("viper", "2" + VIPER), ("viperleed", "2" + VIPER), (None, " 0.7350")])
def test_a_format_without_free_text_gives_a_warning(formatting, start):
    names = write_titles(TITLES[0] % REMARK, TITLES[1] % OTHER)
    with pytest.warns(
        UserWarning, match=re.escape("marked with '%s %s'" % (REMARK, OTHER.replace("\u03b1", "?")))
    ) as seen:
        lines = run(names, formatting)
    assert len(seen) == 1 and "out.txt" in str(seen[0].message)
    assert lines[0].startswith(start) and "not corrected" not in "".join(lines)


@pytest.mark.parametrize(
    "title",
    ["X FOR Re (not corrected: x)", "S (2x2) FORM", "S ON Ag(100) (2x2)", "X (open", "X (not corrected"],
)
def test_other_brackets_are_not_a_remark(title, recwarn):
    """The name of an atom can have brackets, and also a title by hand."""
    names = write_titles(title)
    assert run(names, "cleed")[0].count("(") == 1
    assert len(run(names, "curve")) == 4
    run(names, "viper")
    assert len(recwarn) == 0


@pytest.mark.parametrize(
    "name", ["", "     ", "nan", " NaN 1", "-nan", "inf", "1.0 2.0", "*******", "FOR", "NON-RELATIVISTIC"]
)
@pytest.mark.parametrize("kind", ["RELATIVISTIC", "NON-RELATIVISTIC"])
@pytest.mark.parametrize("remark", ["", REMARK + " "])
def test_the_name_of_an_atom_makes_no_difference(monkeypatch, name, kind, remark):
    monkeypatch.setattr(time, "gmtime", lambda: time.struct_time((2026, 1, 2, 3, 4, 5, 4, 2, 0)))
    title = "%s PHASE SHIFTS %sFOR " % (kind, remark)
    first, second = write_titles(title + "Re_top", title + name)
    assert Conphas().load_data(first) == Conphas().load_data(second)
    for formatting in ("cleed", "curve", "viper", None):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            assert run(first, formatting) == run(second, formatting)
    assert Path("dataph_0.d").read_bytes() == Path("dataph_1.d").read_bytes()

    texts = [Path(second).read_bytes(), Path(first).read_bytes(), Path(second).read_bytes()]
    Path("all").write_bytes(b"".join(texts))
    for names in (["a", "b", "c"], None):
        written = Conphas.split_phasout("all", names)
        assert [Path(name).read_bytes() for name in written] == texts


# ---------------------------------------------------------------------------------------------------------------------
# writing


def test_the_files_for_plots_are_beside_the_input_files():
    for folder in ("one", "two.x"):
        os.mkdir(folder)
    names = [write(os.path.join("one", "S.top.ph"), ROWS), write(os.path.join("two.x", "S"), ROWS)]
    run(names, None, 1)
    text = (
        '"L = 0\n0.7350239\t0.1000000\n0.9187799\t0.1500000\n\n"L = 1\n0.7350239\t-0.2000000\n0.9187799\t-0.2500000\n\n'
    )
    assert Path("one", "dataph_S.top.d").read_bytes() == text.encode()
    assert Path("two.x", "dataph_S.d").read_bytes() == text.encode()
    assert len(os.listdir(".")) == 3


def test_only_the_output_file_is_important(capsys):
    write("a.ph", ROWS)
    os.mkdir("dataph_a.d")
    assert run("a.ph", None, 2) == run("a.ph", None, 2)
    streams = capsys.readouterr()
    assert streams.out == "" and streams.err.count("'dataph_a.d' for plots is not written: ") == 2


def test_no_file_for_plots_replaces_another_file(capsys):
    """The output file has this name, or two input files give the same name."""
    names = [
        write("a.ph", ROWS),
        write("a.txt", [[20, 1, 1, 1], [25, 1, 1, 1]]),
        write("dataph_b", ROWS),
        write("b", ROWS),
    ]
    Conphas(names, "dataph_dataph_b.d", "none", 2).calculate()
    assert "0.1000000" in Path("dataph_a.d").read_text()
    assert Path("dataph_dataph_b.d").read_text().startswith(" 0.7350\n")
    assert capsys.readouterr().err.count("another file of this calculation has this name") == 2


class Full(io.BytesIO):
    def write(self, data):
        raise OSError(errno.ENOSPC, "No space left on device")


def full_disk(name, mode="r"):
    """Open a file, but nothing can be written into it."""
    if mode == "wb":
        open(name, mode).close()
        return Full()
    return open(name, mode)


def test_no_half_file_on_a_full_disk(monkeypatch):
    write("a.ph", ROWS)
    monkeypatch.setattr(conphas, "open", full_disk, raising=False)
    with pytest.raises(OSError, match="No space left"):
        run("a.ph")
    assert os.listdir(".") == ["a.ph"]


@pytest.mark.parametrize("formatting", ["curve", "viper", None])
@pytest.mark.parametrize("output", ["b.ph", os.path.join("x", "..", "b.ph"), "link"])
def test_calculate_does_not_replace_an_input_file(formatting, output):
    os.mkdir("x")
    names = [write("a.ph", ROWS), write("b.ph", ROWS)]
    try:
        os.link("b.ph", "link")
    except OSError:
        pytest.skip("no links on this disk")
    before = snapshot()
    with pytest.raises(ValueError, match="The output file '.*' is the input file 'b.ph'"):
        Conphas(names, output, formatting, 2).calculate()
    assert snapshot() == before


@pytest.mark.parametrize("output, error", [("x", OSError), (os.path.join("missing", "out"), FileNotFoundError)])
def test_no_file_for_plots_without_an_output_file(output, error):
    os.mkdir("x")
    write("a.ph", ROWS)
    before = snapshot()
    with pytest.raises(error, match=output.split(os.sep)[0]):
        Conphas(["a.ph"], output, None, 2).calculate()
    assert snapshot() == before


@pytest.mark.parametrize("formatting", ["cleed", "curve", "viper", None])
def test_names_with_blanks_and_other_letters(formatting, capsys):
    folder = "Gr\u00f6\u00dfe \u03b1"
    os.mkdir(folder)
    name = write(os.path.join(folder, "S \u00fcber Ag.ph"), ROWS)
    output = os.path.join(folder, "\u9280 $HOME.phs")

    Conphas([name], output, formatting, 3).calculate()

    text = Path(output).read_bytes().decode("ascii")
    assert " 0.7350" in text
    assert formatting != "curve" or text.startswith("# phase shift curve: ? $HOME.phs\n#energy")
    assert os.path.isfile(os.path.join(folder, "dataph_S \u00fcber Ag.d"))
    assert "'%s' ends at l = 2" % name in capsys.readouterr().out


def test_a_name_which_the_screen_cannot_show(monkeypatch):
    stream = io.TextIOWrapper(io.BytesIO(), encoding="ascii")
    monkeypatch.setattr(sys, "stdout", stream)
    run(write("\u03b1.ph", ROWS), None, 3)
    stream.flush()
    assert stream.buffer.getvalue().split(b" ends")[0] == b"The table '?.ph'"
    monkeypatch.setattr(sys, "stdout", None)  # pythonw on Windows
    run("\u03b1.ph", None, 3)


# ---------------------------------------------------------------------------------------------------------------------
# the class


def test_a_script_for_the_old_version():
    write("ph1", ROWS)
    con = Conphas(output_file="leedph.d", lmax=10)
    con.set_input_files(["ph1"])
    con.set_format("cleed")
    con.calculate()
    assert Path("leedph.d").read_text().startswith("2 2 neng lmax ")


def test_attributes():
    con = Conphas(["x"], "y", "CLEED", "9", (1, 2, 3, 4), neng=5, comment="text")
    attributes = {"input_files": ["x"], "output_file": os.path.abspath("y"), "format": "cleed", "lmax": 9}
    assert vars(con) == dict(attributes, v0_params=(1, 2, 3, 4), neng=5, comment="text")

    con.set_input_files()
    con.set_input_files([])
    assert con.input_files == ["x"]
    con.set_input_files(["a b", "c"])
    con.set_output_file("z")
    con.set_format()
    assert (con.input_files, con.output_file, con.format) == (["a b", "c"], "z", None)

    con = Conphas()
    assert (con.input_files, con.output_file, con.format, con.lmax, con.v0_params) == ([], None, None, 10, None)
    assert Conphas("one.ph").input_files == ["one.ph"]
    assert HARTREE == 27.21 and conphas.VERBOSE == 1


def test_attributes_can_be_set_without_a_method():
    con = Conphas([write("a.ph", ROWS)], "out.txt")
    con.format, con.lmax = "CLEED", "1"
    con.calculate()
    assert Path("out.txt").read_text().startswith("2 1 neng")


def test_read_datafile():
    con = Conphas()
    assert con.read_datafile("missing.ph") is None and not hasattr(con, "data")
    assert con.read_datafile(write("a.ph", ROWS)) is None
    assert con.data == ROWS[0] + ROWS[1]
    con.read_datafile("missing.ph")
    assert con.data == ROWS[0] + ROWS[1]


def test_the_stub_has_the_same_names_and_arguments():
    path = Path(__file__).resolve().parents[1] / "phaseshifts" / "conphas.pyi"
    if not path.is_file():
        path = Path(conphas.__file__).with_suffix(".pyi")
    tree = ast.parse(path.read_text())
    methods = {
        node.name: [argument.arg for argument in node.args.args]
        for body in [next(node.body for node in tree.body if isinstance(node, ast.ClassDef))]
        for node in body
        if isinstance(node, ast.FunctionDef) and node.name != "__getattr__"
    }
    for name, arguments in methods.items():
        found = [str(argument) for argument in inspect.signature(getattr(Conphas, name)).parameters]
        assert [argument for argument in found if argument != "kwargs"] == arguments
    assert set(methods) == {name for name in vars(Conphas) if not name.startswith("_")} | {"__init__"}


# ---------------------------------------------------------------------------------------------------------------------
# split_phasout


def parts(*titles):
    """Write a file with a table for each title, and return the texts of the tables."""
    texts = ["%s\r\n 20.0 5.0 1 0\r\n  20.0%s\r\n" % (title, i * "-0.1") for i, title in enumerate(titles, 1)]
    Path("all tables.txt").write_bytes("".join(texts).encode())
    return texts


def split(*arguments):
    """Return the names, and check that each file has the text of its table."""
    names = Conphas.split_phasout("all tables.txt", *arguments)
    assert set(os.listdir(".")) == {"all tables.txt"} | {os.path.basename(name) for name in names}
    assert b"".join(Path(name).read_bytes() for name in names) == Path("all tables.txt").read_bytes()
    return names


def test_split_with_names():
    parts("ONE A", "TWO B", " THREE C")
    os.mkdir("x.y")
    assert Conphas.split_phasout("all tables.txt", [os.path.join("x.y", "\u00fc 1.ph")])[0] == os.path.join(
        "x.y", "\u00fc 1.ph"
    )
    assert sorted(os.listdir(".")) == ["B.ph", "C.ph", "all tables.txt", "x.y"]
    for name in ("B.ph", "C.ph"):
        os.remove(name)
    assert Conphas.split_phasout("all tables.txt", os.path.join("x.y", "ph")) == [
        os.path.join("x.y", "ph_%i.ph" % i) for i in range(3)
    ]
    assert sorted(os.listdir(".")) == ["all tables.txt", "x.y"]


@pytest.mark.parametrize(
    "titles, arguments, names",
    [
        (["ONE A", " TWO B  "], [], ["A.ph", "B.ph"]),
        (["ONE A", "TWO B"], [None], ["A.ph", "B.ph"]),
        (["ONE A", "TWO B"], [[]], ["A.ph", "B.ph"]),
        (["ONE A", "TWO B"], [["1"]], ["1", "B.ph"]),
        (["ONE A", "TWO B"], [("1", "2", "3")], ["1", "2"]),
        (["ONE A", "TWO B"], ["new.dat"], ["new_0.ph", "new_1.ph"]),
        (["ONE A", "TWO A", "THREE A"], [], ["A.ph", "A_2.ph", "A_3.ph"]),
        (["ONE A_2", "TWO A", "THREE A"], [], ["A_2.ph", "A.ph", "A_3.ph"]),
        (["ONE A", "TWO B"], [["B.ph"]], ["B.ph", "B_2.ph"]),
        (["ONE A", "TWO ../x/A", "THREE C:\\A*"], [], ["A.ph", ".._x_A.ph", "C__A_.ph"]),
        (["ONE ***", "TWO ..", "THREE -"], [], ["all tables_0.ph", "all tables_1.ph", "all tables_2.ph"]),
        (["\u00dcBER Gr\u00f6\u00dfe"], [], ["Gr\u00f6\u00dfe.ph"]),
        (["X"], [], ["X.ph"]),
    ],
)
def test_split_names(titles, arguments, names):
    parts(*titles)
    assert split(*arguments) == names


def snapshot():
    """The files below the working folder with their content and time."""
    paths = sorted(path for path in Path().rglob("*") if path.is_file())
    return {str(path): (path.read_bytes(), path.stat().st_mtime_ns) for path in paths}


def test_split_does_not_write_two_tables_into_one_file():
    """Two names which differ only in the letter case are the same file on Windows and macOS."""
    parts("ONE Ag", "TWO AG")
    names = split()
    assert names[0] == "Ag.ph" and names[1] in ("AG.ph", "AG_2.ph")


@pytest.mark.parametrize("old", [[], ["1.ph"], ["1.ph", "2.ph"]])
@pytest.mark.parametrize(
    "names, error, reason",
    [
        (["all tables.txt", "2.ph"], ValueError, "'all tables.txt' is the input file"),
        (["1.ph", os.path.join(".", "all tables.txt")], ValueError, "all tables.txt' is the input file"),
        (["1.ph", "link to the input"], ValueError, "'link to the input' is the input file"),
        (["1.ph", os.path.join(".", "1.ph")], ValueError, "1.ph' is given for two tables of 'all tables.txt'"),
        (["1.ph", "2.ph", "2.ph"], ValueError, "'2.ph' is given for two tables"),
        (["1.ph", "2.ph", "folder"], OSError, "folder"),
        (["1.ph", os.path.join("missing", "2.ph")], FileNotFoundError, "missing"),
        (["1.ph", "2.ph", os.path.join("closed", "3.ph")], PermissionError, "closed"),
        (["1.ph", "2.ph", "read only"], PermissionError, "read only"),
    ],
)
def test_split_checks_all_names_before_it_writes(names, error, reason, old):
    """The second table replaced the input file, or the error came after the first files."""
    parts("ONE A", "TWO B", "THREE C")
    os.mkdir("folder")
    for name in old + ["read only"]:
        Path(name).write_text("old")
    try:
        os.link("all tables.txt", "link to the input")
    except OSError:
        pytest.skip("no links on this disk")
    os.mkdir("closed")
    os.chmod("read only", 0o400)
    os.chmod("closed", 0o500)
    try:
        if error is PermissionError and (os.access(names[-1], os.W_OK) or os.name == "nt" or os.geteuid() == 0):
            pytest.skip("this user can write everywhere")
        before = snapshot()

        with pytest.raises(error, match=re.escape(reason)):
            Conphas.split_phasout("all tables.txt", names)

        assert snapshot() == before
    finally:
        os.chmod("closed", 0o700)


def test_split_with_names_which_differ_in_the_letter_case():
    """Two files on Linux, and one file on Windows and macOS. This is known before the first table is written."""
    parts("ONE A", "TWO B")
    before = snapshot()
    Path("x").write_text("")
    one_file = os.path.exists("X")
    os.remove("x")
    if one_file:
        with pytest.raises(ValueError, match="'AG.ph' is given for two tables"):
            Conphas.split_phasout("all tables.txt", ["Ag.ph", "AG.ph"])
        assert snapshot() == before
    else:
        assert split(["Ag.ph", "AG.ph"]) == ["Ag.ph", "AG.ph"]


def test_split_on_a_full_disk(monkeypatch):
    parts("ONE A", "TWO B")
    monkeypatch.setattr(conphas, "open", full_disk, raising=False)
    with pytest.raises(OSError, match="No space left"):
        Conphas.split_phasout("all tables.txt")
    assert os.listdir(".") == ["all tables.txt"]


def test_split_keeps_its_input_file():
    parts("ONE A", "TWO B")
    os.rename("all tables.txt", "A.ph")
    text = Path("A.ph").read_bytes()
    assert Conphas.split_phasout("A.ph") == ["A_2.ph", "B.ph"]
    assert Path("A.ph").read_bytes() == text


@pytest.mark.parametrize(
    "text, reason",
    [("", "no table in 'x'"), ("\n \n", "no table in 'x'"), ("\n1.0\nTITLE\n", "first table in 'x' has no title")],
)
def test_split_a_wrong_file(text, reason):
    Path("x").write_text(text)
    with pytest.raises(ValueError, match=reason):
        Conphas.split_phasout("x")
    with pytest.raises(FileNotFoundError):
        Conphas.split_phasout("missing")
    assert os.listdir(".") == ["x"]


def test_split_and_calculate():
    """As in the command phsh."""
    names = Conphas.split_phasout(filename=str(SPLIT), output_filenames=["S.ph", "Ag.ph"])
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        for name in names:
            Conphas(input_files=[name], output_file=name + "s", formatting="cleed", lmax=8).calculate()
    for name, example in (("S.phs", "S_top.phs"), ("Ag.phs", "Ag_metal.phs")):
        expected = (EXAMPLES / "relativistic" / example).read_text().splitlines()[1:]
        assert Path(name).read_text().splitlines()[1:] == expected
