"""Read back actual Conphas output. All site assignments here are synthetic."""

import json
import sys
from pathlib import Path

import pytest

from phaseshifts import cli, conphas, provenance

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


def test_no_prefix_match_if_highest_l_differs(check):
    _table("a.ph", -0.123449, highest=2)
    _write("a.ph", highest=1)
    assert check("--expect top:Cu --source top:Cu=a.ph") == "1 top:Cu  missing\n"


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


@pytest.mark.parametrize("old,new", [("-0.1235", "-0.1236"), (" 2.0000", " 2.0001")])
def test_change_of_one_printed_step_is_visible(check, old, new):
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
