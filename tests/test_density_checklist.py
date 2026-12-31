"""The checklist names what is not said. Only the reader accepts. All data here are invented."""

import copy
import hashlib
import json
import sys

import pytest

from phaseshifts import density_checklist as dc
from phaseshifts.cli.main import main
from phaseshifts.provenance import _digest
from test_atom_density import hydrogen, seal, stored

HANDOVER = (
    "program path z intervals occupations version revision executable_sha256 raw_sha256 "
    "convergence.converged convergence.evidence"
).split()


def table(folder, mode="lda"):
    """A table in the dftatom layout, filled from the stored record."""
    record = stored()
    origin = record["origin"]
    rows = [f"{r} 1 {n} 0" for r, n in zip(record["r"], record["values"][0][0])]
    header = ["Z 1", "mode " + mode, f"N {len(rows) - 1}", f"etot_hartree {origin['total_hartree']}"]
    header += ["electrons_dftatom 1", "level 1 0 0 1 -0.25", "# density: r_bohr dr_dt n_per_bohr3 v_total_hartree"]
    path = folder / "atom.dat"
    path.write_text("\n".join(header + rows))
    return dict(
        program="dftatom",
        path=path.name,
        z=1,
        intervals=len(rows) - 1,
        occupations=record["occupations"],
        version=origin["version"],
        revision=origin["revision"],
        executable_sha256=origin["executable_sha256"],
        raw_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        convergence=origin["convergence"],
    )


def leaves(value, prefix=""):
    """Dotted names of all fields. Lists are one field each."""
    for name, item in value.items():
        if isinstance(item, dict) and name != "relativity":
            yield from leaves(item, prefix + name + ".")
        else:
            yield prefix + name


def without(value, *names):
    value = copy.deepcopy(value)
    for name in names:
        *parents, last = name.split(".")
        inner = value
        for parent in parents:
            inner = inner[parent]
        del inner[last]
    return value


def items(result):
    return [gap.item for gap in result.gaps]


def test_complete(tmp_path):
    handover = table(tmp_path)
    for result in (dc.check_handover(handover, tmp_path), dc.check_record(hydrogen()), dc.check_record(stored())):
        assert result == ("accepted", [], "")


def test_three_at_once(tmp_path):
    names = ["executable_sha256", "raw_sha256", "convergence.evidence"]
    result = dc.check_handover(without(table(tmp_path), *names), tmp_path)
    assert result.state == "incomplete" and items(result) == names
    assert all(gap.where and gap.problem and gap.group for gap in result.gaps)


def test_each_handover_field(tmp_path):
    handover = table(tmp_path)
    assert sorted(leaves(handover)) == sorted(HANDOVER)
    for name in HANDOVER:
        result = dc.check_handover(without(handover, name), tmp_path)
        assert (result.state, items(result)) == ("incomplete", [name])
    assert sorted(items(dc.check_handover({}))) == sorted(HANDOVER)


@pytest.mark.parametrize("record", [hydrogen(), stored()], ids=["other", "dftatom"])
def test_each_record_field(record):
    # The reader never reads these two back.
    names = [name for name in leaves(record) if name not in ("origin.total_hartree", "origin.input.state")]
    for name in names:
        result = dc.check_record(without(record, name))
        assert (result.state, items(result)) == ("incomplete", [name])
    everything = items(dc.check_record({}))
    assert set(everything) <= set(names) and len(everything) == len(set(everything))
    # Without a program name nothing says which further fields are needed.
    program = record["origin"]["program"]
    named = items(dc.check_record({"origin": {"program": program}}))
    assert sorted(named + ["origin.program"]) == sorted(names)


@pytest.mark.parametrize("empty", [None, "", "  ", [], {}])
def test_empty_is_not_said(empty):
    record = hydrogen()
    record["exchange"] = empty
    assert items(dc.check_record(record)) == ["exchange"]


def test_wrong_kind(tmp_path):
    handover = table(tmp_path, mode="rlda")
    result = dc.check_handover(handover, tmp_path)
    assert result.state == "refused" and "model" in result.reason
    result = dc.check_handover(without(handover, "z", "intervals", "version"), tmp_path)
    assert result.state == "incomplete"
    assert items(result) == ["path", "z", "intervals", "version"]
    assert "Unexpected dftatom atom, model or interval count" in result.gaps[0].problem


@pytest.mark.parametrize("path", ["absent.dat", ".", 5, "a\0b"])
def test_no_table(tmp_path, path):
    result = dc.check_handover(dict(table(tmp_path), path=path), tmp_path)
    assert (result.state, items(result)) == ("incomplete", ["path"])


@pytest.mark.parametrize(("name", "value"), [("z", "1"), ("raw_sha256", "0" * 64), ("occupations", 5)])
def test_reader_refuses_handover(tmp_path, name, value):
    result = dc.check_handover(dict(table(tmp_path), **{name: value}), tmp_path)
    assert result.state == "refused" and result.reason and not result.gaps


@pytest.mark.parametrize(("form", "unit"), [("D", "bohr"), ("n", "angstrom"), (None, None)])
def test_reader_refuses_record(form, unit):
    record = hydrogen()
    if form is None:  # Only half of the electrons, as if the core were left out.
        record["values"] = [[[0.5 * value for value in record["values"][0][0]]]]
    else:  # Samples of one kind under the label of another.
        origin = record["origin"]
        record["form"] = origin["form"] = origin["input"]["form"] = form
        record["length_unit"] = origin["input"]["length_unit"] = unit
        record["value_unit"] = "electrons/" + unit + ("^3" if form == "n" else "")
        origin["input_sha256"] = _digest(origin["input"])
    seal(record)
    with pytest.raises(ValueError) as error:
        dc.radial_density(record)
    assert dc.check_record(record) == ("refused", [], str(error.value))


@pytest.mark.parametrize("program", ["GPAW", 5])
def test_other_program_is_not_read(tmp_path, monkeypatch, program):
    handover = dict(table(tmp_path), program=program)
    monkeypatch.setattr(dc, "read_dftatom", None)
    monkeypatch.setattr(dc, "_table", None)
    result = dc.check_handover(handover, tmp_path)
    assert result.state == "refused" and "RadialV1" in result.reason


def test_only_the_reader_accepts(tmp_path, monkeypatch):
    def refuse(*args, **kwargs):
        raise ValueError("no")

    handover = table(tmp_path)
    monkeypatch.setattr(dc, "read_dftatom", refuse)
    monkeypatch.setattr(dc, "radial_density", refuse)
    assert dc.check_handover(handover, tmp_path) == ("refused", [], "no")
    assert dc.check_record(hydrogen()) == ("refused", [], "no")


def run(monkeypatch, capsys, file):
    monkeypatch.setattr(sys, "argv", ["phaseshifts", "check-density", str(file)])
    try:
        code = main()
    except SystemExit as stop:
        code = stop.code
    captured = capsys.readouterr()
    return code, captured.out + captured.err


@pytest.mark.parametrize(
    ("change", "code", "state"),
    [({}, 0, "accepted"), ({"raw_sha256": "0" * 64}, 1, "refused"), ({"raw_sha256": None}, 1, "incomplete")],
)
def test_command(tmp_path, monkeypatch, capsys, change, code, state):
    handover = table(tmp_path)
    digest = handover["raw_sha256"]
    handover.update(change)
    before = copy.deepcopy(handover)
    result = dc.check_handover(handover, tmp_path)
    assert handover == before and digest not in repr(result)
    # The path is relative to the JSON file, not to the working folder.
    file = tmp_path / "handover.json"
    file.write_text(json.dumps(handover))
    monkeypatch.chdir(tmp_path.parent)
    found, output = run(monkeypatch, capsys, file)
    assert (found, output.splitlines()[0]) == (code, "state: " + state)
    assert digest not in output and output.endswith(dc.LIMITS + "\n")


def test_command_record(tmp_path, monkeypatch, capsys):
    record = hydrogen()
    before = copy.deepcopy(record)
    assert dc.check_record(record).state == "accepted" and record == before
    file = tmp_path / "record.json"
    file.write_text(json.dumps(record))
    assert run(monkeypatch, capsys, file)[0] == 0


@pytest.mark.parametrize("text", [None, "[1]", '"a"', '{"z": NaN}', "{", "[" * 100000])
def test_command_unreadable(tmp_path, monkeypatch, capsys, text):
    file = tmp_path / "input.json"
    if text is not None:
        file.write_text(text)
    code, output = run(monkeypatch, capsys, file)
    assert code == 2 and "check-density" in output and "state:" not in output
