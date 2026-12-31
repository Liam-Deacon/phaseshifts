"""The checklist names what is not said. Only the reader accepts. All data here are invented."""

import copy
import hashlib
import json
import sys
import textwrap
from pathlib import Path

import pytest

from phaseshifts import density_checklist as dc
from phaseshifts.cli.main import main
from phaseshifts.provenance import _digest
from test_atom_density import hydrogen, seal, stored

HANDOVER = (
    "program path z intervals occupations version revision executable_sha256 raw_sha256 "
    "convergence.converged convergence.evidence"
).split()


OTHER_KIND = {"analytic": "only if the program is dftatom", "dftatom": "only if the program is not dftatom"}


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
        if isinstance(item, dict):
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
    assert all(gap.problem == "not said" and gap.group for gap in result.gaps)
    # A digest calculated from the file at hand would check nothing.
    assert [gap.where for gap in result.gaps[:2]] == ["take it from the run log"] * 2


@pytest.mark.parametrize("digest", ["oops", "A" * 64, "0" * 65, 98765])
def test_malformed_digest_beside_another_gap(tmp_path, digest):
    names = ["executable_sha256", "raw_sha256", "convergence.evidence"]
    handover = dict(without(table(tmp_path), names[2]), executable_sha256=digest, raw_sha256=digest)
    result = dc.check_handover(handover, tmp_path)
    assert result.state == "incomplete" and items(result) == names
    assert "64" in result.gaps[0].problem and str(digest) not in repr(result.gaps[0])
    record = without(stored(), "origin.convergence.evidence")
    record["origin"]["raw_sha256"] = digest
    assert items(dc.check_record(record)) == ["origin.raw_sha256", "origin.convergence.evidence"]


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
        if name == "origin.program":
            result = result._replace(gaps=[gap for gap in result.gaps if "needed only" not in gap.problem])
        assert (result.state, items(result)) == ("incomplete", [name])
    # Without a program name the fields of both kinds are listed, each with its condition.
    everything = dc.check_record({}).gaps
    asked = [gap.item for gap in everything if not gap.problem.endswith(OTHER_KIND[record["origin"]["program"]])]
    assert sorted(asked) == sorted(names)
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
    assert digest not in output
    for sentence in (
        "accepted means that the reader took the data, not that the density is right.",
        "The reader cannot prove which program wrote the file or that it converged.",
        "A potential in the file is not used.",
        "The energy zero of the phase shifts comes from the crystal, not from the atom.",
    ):
        assert output.count(sentence) == 1


def test_command_record(tmp_path, monkeypatch, capsys):
    record = hydrogen()
    before = copy.deepcopy(record)
    assert dc.check_record(record).state == "accepted" and record == before
    file = tmp_path / "record.json"
    file.write_text(json.dumps(record))
    assert run(monkeypatch, capsys, file)[0] == 0
    # Without its schema it is still a record.
    file.write_text(json.dumps(without(record, "schema")))
    code, output = run(monkeypatch, capsys, file)
    assert code == 1 and "schema: not said" in output and "intervals" not in output


def test_handover_with_notes_stays_a_handover(tmp_path, monkeypatch, capsys):
    file = tmp_path / "handover.json"
    file.write_text(json.dumps(dict(table(tmp_path), origin={"program": "dftatom"}, values="see the log")))
    assert run(monkeypatch, capsys, file)[0] == 0


def test_the_guide_leads_from_a_gap_to_acceptance(tmp_path, monkeypatch, capsys):
    record = hydrogen()
    form = record["origin"]["input"].pop("form")
    file = tmp_path / "record.json"
    file.write_text(json.dumps(record))
    code, output = run(monkeypatch, capsys, file)
    assert code == 1 and "origin.input.form: not said" in output and "renew_digests" in output
    record["origin"]["input"]["form"] = form
    record["origin"]["input"]["note"] = "added later"
    file.write_text(json.dumps(record))
    assert run(monkeypatch, capsys, file)[0] == 1
    guide = (Path(__file__).parents[1] / "docs" / "density_sources.rst").read_text(encoding="utf-8")
    code = guide.split("make both again", 1)[1].split(".. code-block:: python", 1)[1].split("No check here", 1)[0]
    monkeypatch.chdir(tmp_path)
    code, new = textwrap.dedent(code), tmp_path / "record-new.json"
    exec(code, {})
    assert run(monkeypatch, capsys, new)[0] == 0
    kept = new.read_bytes()
    with pytest.raises(FileExistsError):
        exec(code, {})
    assert new.read_bytes() == kept
    new.unlink()
    file.write_text('{"origin": {}}')
    with pytest.raises(KeyError):
        exec(code, {})
    assert not new.exists()


def test_renewed_digests_change_nothing_else():
    record = hydrogen()
    kept = copy.deepcopy(record)
    assert dc.renew_digests(record) == record == kept
    record["origin"].update(raw_sha256="1" * 64, input_sha256="0" * 64)
    renewed = dc.renew_digests(record)
    assert renewed["origin"]["raw_sha256"] == "1" * 64 and record["origin"]["input_sha256"] == "0" * 64
    assert renewed["origin"]["input_sha256"] == kept["origin"]["input_sha256"]


def test_conditions_and_kind_are_kept_for_odd_records(tmp_path, monkeypatch, capsys):
    record = without(hydrogen(), "origin.program")
    record["origin"]["raw_sha256"] = "bad"
    gap = next(gap for gap in dc.check_record(record).gaps if gap.item == "origin.raw_sha256")
    assert gap.problem.startswith("no SHA-256") and gap.problem.endswith("only if the program is dftatom")
    file = tmp_path / "record.json"
    file.write_text(json.dumps(dc.renew_digests(dict(hydrogen(), path="notes.txt"))))
    assert run(monkeypatch, capsys, file)[0] == 0


# Short names: pytest keeps the name of a test in an environment variable, and Windows limits its length.
@pytest.mark.parametrize(
    "text",
    [None, "[1]", '"a"', '{"z": NaN}', "{", "[" * 100000],
    ids=["missing", "list", "text", "nan", "cut", "deep"],
)
def test_command_unreadable(tmp_path, monkeypatch, capsys, text):
    file = tmp_path / "input.json"
    if text is not None:
        file.write_text(text)
    code, output = run(monkeypatch, capsys, file)
    assert code == 2 and "check-density" in output and "state:" not in output
