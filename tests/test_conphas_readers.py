"""
Small readers for the files of phaseshifts.conphas, written from the description of each format.

Each combination of format, lmax, number of files and number of energies must come back as it was, or be an error which
says what to do.
"""

import itertools
import re
from pathlib import Path

import pytest

from phaseshifts.conphas import HARTREE, Conphas

LMAX = list(range(14)) + [19, 20, 21, 30, 31]
SITES = [1, 2, 3]
ENERGIES = [1, 2, 3, 11]


# ---------------------------------------------------------------------------------------------------------------------
# the readers. Each returns the energies, and for each energy a list with the phases of each site


def read_cleed(text, header=True, n_sites=1, lmax=None):
    """
    CLEED reads the two numbers of the first line, and then the energy and lmax + 1 phases for each energy.

    A number ends at a blank or before a minus sign. A file has one site, and the rest of a line is not used.
    """
    lines = text.splitlines()
    if header:
        words = lines.pop(0).split()
        assert not words[2].lower().startswith(("ev", "ry"))  # the unit of the energies
        n_energies, lmax = int(words[0]), int(words[1])
    else:
        n_energies = len(lines) // 2
    size = lmax + 1
    energies, phases = [], []
    for i in range(n_energies):
        energies.append(float(lines[2 * i]))
        numbers = [float(number) for number in re.findall(r"-?[^\s-]+", lines[2 * i + 1])]
        phases.append([numbers[k * size : (k + 1) * size] for k in range(n_sites)])
    return energies, phases


def read_viperleed(text):
    """
    ViPErLEED reads ten numbers of seven columns in a line, and the number of sites from the first three columns.

    The first line for each energy has only the energy, and the other lines have the phases, the same number for each
    site. This reader finds the lines of an energy from the sizes of all lines, which repeat. It gives the same results
    as ViPErLEED 0.15.0 in all cases which were compared, but it is not a copy of its way to do this.
    """
    lines = text.splitlines()
    n_sites = int(lines[0][:3])
    assert len([float(number) for number in lines[0][3:].split()[:4]]) == 4
    rows = [[float(line[i : i + 7].replace(" ", "")) for i in range(0, min(len(line), 70), 7)] for line in lines[1:]]
    sizes = [len(row) for row in rows]
    periods = [n for n in range(1, len(rows)) if len(rows) % n == 0 and sizes == sizes[:n] * (len(rows) // n)]
    if not periods:
        raise AttributeError("ViPErLEED stops, because nothing repeats in a file with one energy")
    energies, phases = [], []
    for start in range(0, len(rows), periods[0]):
        (energy,), *block = rows[start : start + periods[0]]
        size = len(block) // n_sites
        energies.append(energy)
        phases.append([sum(block[k * size : (k + 1) * size], []) for k in range(n_sites)])
    return energies, phases


def read_curve(text, n_sites):
    """A program for plots skips the lines with #. The last one of them has a name for each column."""
    lines = text.splitlines()
    names = [line for line in lines if line.startswith("#")][-1][1:].split()
    rows = [[float(number) for number in line.split()] for line in lines if not line.startswith("#")]
    assert {len(row) for row in rows} == {len(names)}
    size = (len(names) - 1) // n_sites
    assert names == ["energy"] + ["l=%i" % l for l in range(size)] * n_sites
    return [row[0] for row in rows], [[row[1 + k * size :][:size] for k in range(n_sites)] for row in rows]


def read_plot_data(text):
    """Blocks with an empty line after each of them, and the name of the block in the first line."""
    blocks = [block.splitlines() for block in text.split("\n\n")[:-1]]
    assert [block[0] for block in blocks] == ['"L = %i' % l for l in range(len(blocks))]
    columns = [[[float(number) for number in line.split("\t")] for line in block[1:]] for block in blocks]
    return [row[0] for row in columns[0]], [[[column[i][1] for column in columns]] for i in range(len(columns[0]))]


def test_the_reader_for_viperleed_reads_as_viperleed():
    """These are results of ViPErLEED 0.15.0."""
    head = "2   -10.17    -0.08   -74.19    19.18 phaseshifts\n"
    # an older version of this package wrote blanks between the columns
    blanks = " 0.7350\n" + 2 * " 0.7711  1.5295  0.5829  0.0166\n"
    assert read_viperleed(head + 2 * blanks)[1][0][0][:4] == [0.7711, 1.529, 50.58, 290.0]
    # lmax = 0 is read in a wrong way
    energies, phases = read_viperleed(head + 2 * (" 0.7350\n" + 2 * " 0.1000\n"))
    assert len(energies) == 6 and phases == 6 * [[[], []]]
    # lmax = 10 is read in the right way, with a last line of one phase
    energies, phases = read_viperleed(head + 2 * (" 0.7350\n" + 2 * (10 * " 0.1000" + "\n 0.2000\n")))
    assert energies == 2 * [0.735] and phases == 2 * [2 * [10 * [0.1] + [0.2]]]
    # a file with one energy cannot be read, for each lmax
    for block in (" 0.1000 0.1000\n", 10 * " 0.1000" + "\n", 10 * " 0.1000" + "\n 0.2000\n"):
        with pytest.raises(AttributeError):
            read_viperleed(head + " 0.7350\n" + 2 * block)


# ---------------------------------------------------------------------------------------------------------------------


def phase(site, i, l):
    """Phases of both signs, without jumps, and some of them are above 10."""
    return (10.2 if (site + l) % 7 == 6 else 1.4) * (-1 if l % 5 in (1, 2) and (site + l) % 7 != 6 else 1) - 0.03 * i


def write_tables(n_sites, n_energies, highest):
    names = []
    for site in range(n_sites):
        names.append("%i.ph" % site)
        lines = ["OWN TABLE", "%10.4f%10.4f%5i%5i" % (20, 5, n_energies, highest)]
        for i in range(n_energies):
            numbers = [20 + 5 * i] + [phase(site, i, l) for l in range(highest + 1)]
            lines.append(" ".join("%.4f" % number for number in numbers))
        Path(names[-1]).write_text("\n".join(lines) + "\n")
    return names


READERS = {
    "cleed": lambda text, n_sites, lmax: read_cleed(text),
    "none": lambda text, n_sites, lmax: read_cleed(text, False, n_sites, lmax),
    "curve": lambda text, n_sites, lmax: read_curve(text, n_sites),
    "viperleed": lambda text, n_sites, lmax: read_viperleed(text),
}


@pytest.mark.parametrize("formatting", sorted(READERS))
@pytest.mark.parametrize("longer", [0, 1, 5])
def test_all_combinations_come_back(tmp_path, monkeypatch, capsys, formatting, longer):
    """The tables end at lmax, or are longer."""
    monkeypatch.chdir(tmp_path)
    refused = set()
    for lmax, n_sites, n_energies in itertools.product(LMAX, SITES, ENERGIES):
        names = write_tables(n_sites, n_energies, lmax + longer)
        con = Conphas(names, "out", formatting, lmax)
        try:
            con.calculate()
        except ValueError as error:
            refused.add((lmax, n_sites, n_energies))
            assert "ViPErLEED" in str(error) or "CLEED" in str(error)
            assert not Path("out").exists()
            continue
        energies, phases = READERS[formatting](Path("out").read_text(), n_sites, lmax)

        assert energies == pytest.approx([(20 + 5 * i) / HARTREE for i in range(n_energies)], abs=1e-4)
        assert [len(sites) for sites in phases] == [n_sites] * n_energies
        found = len(phases[0][0]) - 1
        assert found == lmax, (lmax, n_sites, n_energies)
        for i, site in itertools.product(range(n_energies), range(n_sites)):
            assert phases[i][site] == pytest.approx([phase(site, i, l) for l in range(found + 1)], abs=1.01e-4)
            energies, plotted = read_plot_data(Path("dataph_%i.d" % site).read_text())
            assert len(energies) == n_energies
            assert plotted[i][0] == pytest.approx(phases[i][site], abs=1.01e-4)
        Path("out").unlink()

    expected = {
        "cleed": lambda lmax, n_sites, n_energies: n_sites > 1,
        "viperleed": lambda lmax, n_sites, n_energies: (lmax == 0 or n_energies == 1),
    }.get(formatting, lambda *_: False)
    assert refused == {numbers for numbers in itertools.product(LMAX, SITES, ENERGIES) if expected(*numbers)}


@pytest.mark.parametrize("names, lmax", [(["long.ph"], 0), (["short.ph", "long.ph"], 5)])
def test_viperleed_takes_the_only_phase_of_a_site_as_an_energy(tmp_path, monkeypatch, names, lmax):
    """The second table of this test has only l = 0."""
    monkeypatch.chdir(tmp_path)
    for name, highest in (("long.ph", 3), ("short.ph", 0)):
        Path(write_tables(1, 2, highest)[0]).rename(name)
    with pytest.raises(ValueError, match="ViPErLEED.*needs lmax = 1 or more"):
        Conphas(names, "out", "viper", lmax).calculate()
    assert sorted(path.name for path in Path().iterdir()) == ["long.ph", "short.ph"]


@pytest.mark.parametrize("n_sites, lmax", [(1, 1), (2, 1), (1, 9), (2, 11)])
def test_viperleed_needs_two_energies(tmp_path, monkeypatch, n_sites, lmax):
    monkeypatch.chdir(tmp_path)
    names = write_tables(n_sites, 1, lmax)
    with pytest.raises(ValueError, match="ViPErLEED cannot read.*'0.ph' needs at least two energies"):
        Conphas(names, "out", "viper", lmax).calculate()
    assert sorted(path.name for path in Path().iterdir()) == names


def test_cleed_reads_only_one_site(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    for name in ("a.ph", "b.ph"):
        Path(name).write_text("TITLE\n10 10 2 1\n10 0.2 1.56\n20 0.2 -1.56\n")
    con = Conphas(["a.ph", "b.ph"], "out", "cleed")
    with pytest.raises(
        ValueError, match="CLEED reads one site from a file.*each of the 2 input files.*own output file"
    ):
        con.calculate()
    assert sorted(path.name for path in Path().iterdir()) == ["a.ph", "b.ph"]

    for name in ("a.ph", "b.ph"):
        con.set_input_files([name])
        con.set_output_file(name + "s")
        con.calculate()
        assert read_cleed(Path(name + "s").read_text())[1] == [[[0.2, 1.56]], [[0.2, 1.5816]]]


def test_viperleed_has_three_columns_for_the_number_of_sites(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    (name,) = write_tables(1, 2, 1)
    Conphas([name] * 999, "out", "viper").calculate()
    assert len(read_viperleed(Path("out").read_text())[1][0]) == 999
    with pytest.raises(ValueError, match="1000 input files.*ViPErLEED.*999"):
        Conphas([name] * 1000, "out", "viper").calculate()
