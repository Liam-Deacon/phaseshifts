"""Read back actual Conphas output. All site assignments here are synthetic."""

import json
import sys
from pathlib import Path

import pytest

from phaseshifts import cli, conphas, provenance
from phaseshifts.phsh import Wrapper

TARGET = Path("PHASESHIFTS")
ORDER = "--expect top:Cu bulk:Cu"
SOURCES = "--source bulk:Cu=b.ph top:Cu=a.ph"


def _table(name, phase, highest=1):
    # The sites differ only in the last angular momentum at the last energy.
    common = "0.123449 " * (highest - 1)
    Path(name).write_text(
        f"TABLE\n27.21 27.21 2 {highest}\n27.21 1.50 {common}-0.444449\n54.42 -1.50 {common}{phase}\n"
    )


def _write(*names, output=TARGET, highest=1):
    conphas.Conphas(list(names), output, formatting="viperleed", lmax=highest).calculate()


@pytest.fixture
def check(tmp_path, monkeypatch, capsys):
    monkeypatch.chdir(tmp_path)
    _table("a.ph", -0.123449)
    _table("b.ph", -0.123451)
    _write("a.ph", "b.ph")

    def snapshot():
        return {p: p.read_bytes() for p in tmp_path.rglob("*") if p.is_file()}

    def run(options="", code=1):
        before = snapshot()
        capsys.readouterr()
        monkeypatch.setattr(sys, "argv", ["phaseshifts", "check-order", str(TARGET), *options.split()])
        if code == 2:
            with pytest.raises(SystemExit) as error:
                cli.main()
            assert error.value.code == 2
        else:
            assert cli.main() == code
        assert snapshot() == before
        out, err = capsys.readouterr()
        assert not (err if code != 2 else out)
        return err if code == 2 else out

    return run


@pytest.mark.parametrize("highest", [1, 9, 10, 11, 18, 19, 20])
def test_equal_sizes_rounding_and_jump_removal(check, highest):
    _table("a.ph", -0.123449, highest)
    _table("b.ph", -0.123451, highest)
    _write("a.ph", "b.ph", highest=highest)
    _write("b.ph", highest=highest, output="b.phs")
    assert " 1.6416" in TARGET.read_text()  # -1.5 + pi
    assert "-0.1234" in TARGET.read_text() and "-0.1235" in TARGET.read_text()
    assert check(f"{ORDER} --source bulk:Cu=b.phs top:Cu=a.ph", 0) == "1 top:Cu  in order\n2 bulk:Cu  in order\n"


def test_same_element_exchanged(check):
    _write("b.ph", "a.ph")
    assert check(f"{ORDER} {SOURCES}") == "1 top:Cu  exchanged with block 2\n2 bulk:Cu  exchanged with block 1\n"


def test_three_way_move_does_not_claim_a_pair_swap(check):
    _table("c.ph", -0.2345)
    _write("b.ph", "c.ph", "a.ph")
    out = check(f"{ORDER} top:Ni {SOURCES} top:Ni=c.ph")
    assert "exchanged with" not in out
    assert "1 top:Cu  found in block 3" in out


def test_two_adjacent_full_columns(check):
    Path("a.ph").write_text("SITE\n10 10 2 1\n10 -0.2000 10.23456\n20 -0.3000 10.23456\n")
    _write("a.ph")
    assert "-0.200010.2346" in TARGET.read_text()
    assert "1 top:Cu  in order" in check("--expect top:Cu --source top:Cu=a.ph", 0)


@pytest.mark.parametrize("highest,limit", [(2, 1), (9, 7), (11, 10)])
def test_phsh_cuts_to_the_shorter_source(check, capsys, highest, limit):
    _table("a.ph", -0.123449, highest)
    _table("b.ph", -0.123451, limit)
    Wrapper._remove_pi_jumps(["a.ph", "b.ph"], ["A", "B"], "viperleed", {"A": highest, "B": limit})
    assert "PHASESHIFTS has A, B in that order. Use 'phaseshifts check-order'." in capsys.readouterr().out
    expected = (
        "1 top:Cu  in order\n2 bulk:Cu  in order\n"
        f"top:Cu: the source goes to l = {highest}, the file to l = {limit}. "
        f"Compared up to l = {limit}, the rest cannot be checked.\n"
    )
    assert check(f"{ORDER} {SOURCES}", 0) == expected
    assert check(f"{ORDER} --source top:Cu=a.phs bulk:Cu=b.phs", 0) == expected
    conphas.Conphas(["a.ph"], "a.cleed", formatting="cleed", lmax=highest).calculate()
    assert check(f"{ORDER} --source top:Cu=a.cleed bulk:Cu=b.ph", 0) == expected


def test_sources_that_differ_only_above_the_limit_are_ambiguous(check):
    _table("a.ph", -0.2, highest=2)
    _table("b.ph", -0.4, highest=2)
    _write("b.ph", "a.ph", highest=1)
    result = check(f"{ORDER} {SOURCES}")
    assert result.count("cannot be decided") == 2
    assert result.count("Compared up to l = 1") == 2


def test_file_with_more_phases_than_source_does_not_match(check):
    _table("a.ph", -0.123449, highest=2)
    _write("a.ph", highest=2)
    _write("a.ph", output="short.phs", highest=1)
    assert check("--expect top:Cu --source top:Cu=short.phs") == (
        "1 top:Cu  missing\ntop:Cu: the source stops at l = 1, the file goes to l = 2. "
        "It cannot be compared. Give the table with all phases.\n"
    )
    assert check("--expect top:Cu --source top:Cu=a.ph", 0) == "1 top:Cu  in order\n"


@pytest.mark.parametrize("first,second", [("27.21", "27.2115"), ("27.21135", "27.21137"), ("27.21135", "27.21334")])
def test_writer_uses_first_energy_even_across_rounding_boundary(check, first, second):
    for name, energy in (("a.ph", first), ("b.ph", second)):
        path = Path(name)
        path.write_text(path.read_text().replace("\n27.21 1.50", f"\n{energy} 1.50"))
    _write("a.ph", "b.ph")
    _write("b.ph", output="b.phs")
    assert TARGET.read_text().splitlines()[1] == " 1.0000"
    assert Path("b.phs").read_text().splitlines()[1] == " 1.0001"
    assert check(f"{ORDER} {SOURCES}", 0).count("in order") == 2
    assert check(f"{ORDER} --source bulk:Cu=b.phs top:Cu=a.ph", 0).count("in order") == 2


def test_unrounded_source_energy_just_outside_tolerance(check):
    # Half a printed step plus 0.002 eV is 0.0033605 eV. Both sources would print 1.0001 Hartree.
    source = Path("b.ph")
    original = source.read_text()
    for energy, code in (("27.21336", 0), ("27.21337", 1)):
        source.write_text(original.replace("\n27.21 1.50", f"\n{energy} 1.50"))
        assert ("bulk:Cu  missing" in check(f"{ORDER} {SOURCES}", code)) == bool(code)


@pytest.mark.parametrize("energy", ["54.4233605", "54.4166395"])
def test_inclusive_energy_limits(check, energy):
    source = Path("b.ph")
    source.write_text(source.read_text().replace("54.42", energy))
    assert check(f"{ORDER} {SOURCES}", 0).count("in order") == 2


@pytest.mark.parametrize("options", [f"{ORDER} {SOURCES}", "--expect top:Cu --source top:Cu=a.ph"])
def test_one_source_must_have_the_energies_of_the_file(check, options):
    # 1.0001 Hartree is within the tolerance for each source, but the writer copies the energies of the first one.
    if options.count(":Cu") == 2:
        _write("a.ph")
    text = TARGET.read_text()
    assert "in order" in check(options, 0)
    TARGET.write_text(text.replace("1.0000\n", "1.0001\n"))
    assert TARGET.read_text() != text
    out = check(options)
    assert "missing" in out and "in order" not in out and "None of the sources has exactly the energies" in out


def test_extra_energy_is_not_ignored(check):
    source = Path("b.ph")
    source.write_text(source.read_text().replace("2 1\n", "3 1\n") + "81.63 -1.5 -0.3\n")
    assert "bulk:Cu  missing" in check(f"{ORDER} {SOURCES}")


@pytest.mark.parametrize("also_declared", [False, True])
def test_mixed_site_missing_occupant(check, also_declared):
    _write("a.ph")
    sources = "--source top:Cu=a.ph" + (" top:Ni=b.ph" if also_declared else "")
    assert check(f"--expect top:Cu top:Ni {sources}") == "1 top:Cu  in order\n2 top:Ni  missing\n"


def test_key_twice_in_either_list_or_file(check):
    assert "1 top:Cu  twice" in check(f"{ORDER} {SOURCES} --source top:Cu=a.ph")
    assert check(f"--expect top:Cu top:Cu {SOURCES}").count("twice") == 2
    _write("a.ph", "a.ph")
    assert check(f"{ORDER} {SOURCES}") == "1 top:Cu  twice\n2 bulk:Cu  missing\n"


@pytest.mark.parametrize("options", ["", ORDER, SOURCES])
def test_no_labels(check, options):
    assert check(options).count("cannot be decided") == 2


def test_indistinguishable_after_rounding(check):
    _table("b.ph", -0.123401)
    _write("b.ph", "a.ph")
    assert check(f"{ORDER} {SOURCES}").count("cannot be decided") == 2


@pytest.mark.parametrize("old,new", [("-0.1235", "-0.1236"), (" 2.0000", " 2.0002")])
def test_changed_phase_or_energy_outside_tolerance_is_visible(check, old, new):
    TARGET.write_text(TARGET.read_text().replace(old, new))
    assert "bulk:Cu  missing" in check(f"{ORDER} {SOURCES}")


def test_unexpected_and_extra_blocks(check):
    assert "2 ?  cannot be decided" in check("--expect top:Cu --source top:Cu=a.ph")
    _write("a.ph")
    assert "bulk:Cu  unexpected source" in check(f"--expect top:Cu {SOURCES}")


@pytest.mark.parametrize("options", ["--expect Cu", "--source a.ph", "--source top:Cu=absent"])
def test_bad_declaration(check, options):
    assert "error" in check(options, 2)


@pytest.mark.parametrize("content", ["", "  \n", "1 0 0 0 0\n 1.0000\n 0.2222-0.1234\n 2.0000\n", "1 0 0 0 0\nnan\n"])
def test_bad_layout(check, content):
    TARGET.write_text(content)
    assert "error" in check(f"{ORDER} {SOURCES}", 2)


def test_bad_header_is_not_silently_ignored(check):
    TARGET.write_text(TARGET.read_text().replace("-10.17", "nan"))
    assert "error" in check(f"{ORDER} {SOURCES}", 2)


@pytest.mark.parametrize("remark", [b"\xe9", b"\xc3\xa9", b"\x85"])
def test_remarks_and_trailing_blanks_in_both_files(check, remark):
    _write("a.ph", output="top.phs")
    for path in (TARGET, Path("top.phs")):
        header, *body = path.read_bytes().splitlines()
        path.write_bytes(header + b" " + remark + b"\r\n" + b"".join(row + b"  \r\n" for row in body))
    assert check(f"{ORDER} --source top:Cu=top.phs bulk:Cu=b.ph", 0).count("in order") == 2


@pytest.mark.parametrize("path", [TARGET, Path("a.ph")])
@pytest.mark.parametrize("data", [b"", b" \r\n", b"bad data\n", None])
def test_empty_or_unreadable_file_names_the_path(check, path, data):
    if data is None:
        path.unlink()
    else:
        path.write_bytes(data)
    error = check(f"{ORDER} {SOURCES}", 2)
    assert str(path) in error.split("error:")[-1]
    if data is not None and not data.strip():
        assert "empty" in error


def test_multiblock_file_is_not_one_source(check):
    assert "single site" in check(f"{ORDER} --source top:Cu=PHASESHIFTS bulk:Cu=b.ph", 2)


def test_numeric_title_does_not_name_a_site(check):
    raw = Path("a.ph")
    raw.write_text(raw.read_text().replace("TABLE", "1 Cu"))
    assert check(f"{ORDER} {SOURCES}", 0).count("in order") == 2


@pytest.mark.parametrize("kind", ["cleed", "rad"])
def test_record_checks_original_bytes_before_matching(check, kind):
    folder = Path("set")
    folder.mkdir()
    files = {}
    for name, last in [("a", -0.123449), ("b", -0.123451)]:
        files[name] = provenance._render({"format": kind, "lmax": 1}, [1, 2], [[1.5, -0.444449], [-1.5, last]])
        (folder / name).write_bytes(files[name])
    sites = [dict(file=name, atom="Cu", radius=1, positions=[[0, 0, i]]) for i, name in enumerate(files)]
    inputs = dict(format=kind, sites=sites, atoms={"Cu": {"Z": 29}})
    identity = dict(schema="PhaseOriginV2", key_version=provenance.KEY_VERSION, inputs=inputs)
    record = provenance._record(identity, files, dict.fromkeys(files, 0.0), [])
    manifest = folder / "phases.json"
    manifest.write_text(json.dumps(record))
    options = f"{ORDER} --source top:Cu=set/a bulk:Cu=set/b"
    assert check(options, 0).count("in order") == 2
    _write("b.ph", "a.ph")
    assert check(options).count("exchanged with block") == 2
    (folder / "copy").write_bytes(files["a"])
    assert "does not match" in check(options.replace("set/a", "set/copy"), 2)
    (folder / "a").write_bytes(files["a"] + b"\n")
    assert "Changed or swapped" in check(options, 2)
    (folder / "a").write_bytes(files["a"])
    record["files"].reverse()
    manifest.write_text(json.dumps(record))
    assert "checksum" in check(options, 2)
