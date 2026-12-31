"""
Name everything a free-atom density does not yet say, then ask the reader.

The checklist only decides whether something is said. Whether it is right is
decided by :func:`phaseshifts.dftatom.read_dftatom` and
:func:`phaseshifts.dftatom.radial_density` alone.
"""

import json
import re
from pathlib import Path
from typing import Any, NamedTuple

from phaseshifts.dftatom import _ATOM, _table, radial_density, read_dftatom
from phaseshifts.provenance import _HEX, _digest

_RELATIVITY: Any = _ATOM["relativity"]
_GROUPS = (
    "files",
    "units and form",
    "atom and electrons",
    "what the density contains",
    "model",
    "energy zero",
    "grid",
    "run and digests",
    "convergence",
)

# Rows of (group, where a person finds it, field names).
_HANDOVER = (
    ("files", "the run log: the name of the program", "program"),
    ("files", "the saved atoms table of the run", "path"),
    ("atom and electrons", "the input of the run", "z"),
    ("atom and electrons", "the input of the run: n, l and electrons of each shell", "occupations"),
    ("grid", "the input of the run", "intervals"),
    ("run and digests", "the run log or the installed program", "version revision"),
    ("run and digests", "take it from the run log", "executable_sha256 raw_sha256"),
    ("convergence", "the run log", "convergence.converged convergence.evidence"),
)
_RECORD = (
    ("files", "the RadialV1 record format", "schema kind"),
    ("units and form", "the manual of the program which wrote the samples", "length_unit form value_unit origin.form"),
    ("atom and electrons", "the input of the run", "scope Z element electrons net_charge occupations nucleus"),
    ("atom and electrons", "the input of the run", "origin.input.Z origin.input.occupations"),
    ("what the density contains", "the input of the run and the manual: what the samples hold", "spin parts core"),
    ("model", "the input and output of the run", "exchange correlation soc corrections origin.functional"),
    ("model", "the input of the run", " ".join("relativity." + part for part in _RELATIVITY)),
    ("energy zero", "the RadialV1 record format", "zero"),
    ("grid", "the radial output of the run", "r values"),
    ("run and digests", "the run log or the installed program", "origin.program origin.version origin.revision"),
    ("run and digests", "renew_digests makes it, see the guide", "origin.input_sha256 output_sha256"),
    ("convergence", "the run log", "origin.convergence.converged origin.convergence.evidence"),
)
# The reader asks for more fields after dftatom than after another program.
_DFTATOM = (
    ("model", "the input of the run", "exchange_factor origin.input.mode"),
    ("grid", "the input of the run", "origin.input.intervals"),
    ("run and digests", "take it from the run log", "origin.executable_sha256 origin.raw_sha256"),
    ("run and digests", "take it from the run log", "origin.input.executable_sha256"),
    ("run and digests", "the output of the run", "origin.electrons_dftatom"),
)
_OTHER = (
    ("units and form", "the input of the run", "origin.input.length_unit origin.input.form"),
    ("model", "the input of the run", "origin.input.exchange origin.input.correlation"),
)

_RENEW = "After the last change call renew_digests of phaseshifts.density_checklist and save what it returns."

LIMITS = """What no check here can tell you:
The state accepted means that the reader took the data, not that the density is right.
The reader cannot prove which program wrote the file or that it converged.
A potential in the file is not used. A ground state potential is not the scattering potential of LEED.
The energy zero of the phase shifts comes from the crystal, not from the atom."""


class Gap(NamedTuple):
    """One thing which is not said or cannot be used, and where a person finds it. No units."""

    group: str
    item: str
    problem: str
    where: str


class Check(NamedTuple):
    """State ``incomplete``, ``refused`` or ``accepted``, the gaps, and the reason or the last step. No units."""

    state: str
    gaps: list
    reason: str


def _get(data, item):
    for name in item.split("."):
        data = data.get(name) if isinstance(data, dict) else None
    return data


def _said(item, value):
    if isinstance(value, str):
        return bool(value.strip())
    if isinstance(value, (list, tuple, dict)):
        # An empty list of corrections is a statement, the reader's own.
        return bool(value) or value == _ATOM.get(item)
    return value is not None


def _dftatom(program):
    return isinstance(program, str) and program.strip().casefold() == "dftatom"


def _sorted(gaps):
    return sorted(gaps, key=lambda gap: _GROUPS.index(gap.group))


def _gaps(data, rows, condition=""):
    gaps = []
    for group, where, names in rows:
        for item in names.split():
            value, problem = _get(data, item), None
            if not _said(item, value):
                problem = "not said" + condition
            elif item.endswith("sha256") and not (isinstance(value, str) and re.fullmatch(_HEX, value)):
                problem = "no SHA-256 of 64 small hex digits" + condition
            if problem:
                gaps.append(Gap(group, item, problem, where))
    return gaps


def _ask(reader):
    try:
        reader()
    except (TypeError, ValueError) as error:
        return Check("refused", [], str(error))
    return Check("accepted", [], "")


def check_handover(handover: dict, folder=".") -> Check:
    """
    Check what would be given to ``read_dftatom``, without changing it.

    Parameters
    ----------
    handover : dict
        ``program``, ``path`` and the arguments of ``read_dftatom``: ``z`` in
        elementary charges, ``intervals`` as a count, ``occupations`` in electrons,
        ``version``, ``revision``, the two SHA-256 digests and ``convergence``.
    folder : str or pathlib.Path, optional
        Folder to which a relative ``path`` belongs.

    Returns
    -------
    Check
        State, gaps and reason. No units.
    """
    program = handover.get("program")
    if _said("program", program) and not _dftatom(program):
        return Check(
            "refused",
            [],
            "Only dftatom has a file reader here, so this file was not read. "
            "For another program write a RadialV1 record and check that.",
        )
    gaps = _gaps(handover, _HANDOVER)
    file, raw = Path(folder), None
    if _said("path", handover.get("path")):
        try:
            file = file / handover["path"]
            raw = file.read_bytes()
        except (OSError, TypeError, ValueError):
            gaps.append(Gap("files", "path", "no file can be read here", "the saved atoms table of the run"))
    if not gaps:
        names = {name.split(".")[0] for _, _, row in _HANDOVER for name in row.split()} - {"program", "path"}
        arguments = {name: handover[name] for name in names}
        return _ask(lambda: read_dftatom(file, **arguments))
    if raw is not None:
        # The header's own atom and grid serve only to recognise the kind of file.
        lines = raw.decode("ascii", "replace").splitlines()[:5]
        header = dict(line.split()[:2] for line in lines if len(line.split()) > 1)
        intervals = header.get("N", "")
        try:
            _table(raw, header.get("Z"), int(intervals) if intervals.isdigit() else 0)
        except (IndexError, ValueError) as error:
            problem = f"wrong kind of file. Invalid dftatom output: {error}"
            gaps.append(Gap("files", "path", problem, "the first lines of the file"))
    return Check("incomplete", _sorted(gaps), "")


def check_record(record: dict) -> Check:
    """
    Check a ``RadialV1`` record from any program, without changing it.

    Parameters
    ----------
    record : dict
        Record as ``radial_density`` takes it, in the units which it names
        (bohr or angstrom, electrons per length or per volume).

    Returns
    -------
    Check
        State, gaps and reason. No units.
    """
    program = _get(record, "origin.program")
    gaps = _gaps(record, _RECORD)
    if not _said("origin.program", program):
        gaps += _gaps(record, _DFTATOM, ", needed only if the program is dftatom")
        gaps += _gaps(record, _OTHER, ", needed only if the program is not dftatom")
    else:
        gaps += _gaps(record, _DFTATOM if _dftatom(program) else _OTHER)
    if gaps:
        return Check("incomplete", _sorted(gaps), _RENEW)
    return _ask(lambda: radial_density(record))


def renew_digests(record: dict) -> dict:
    """
    Make the two digests which a ``RadialV1`` record holds about itself.

    They only show later changes of the record. The old ones are not checked, so
    keep the original file. The digests of the program and of its output file come
    from the run log and are not touched.

    Parameters
    ----------
    record : dict
        Record with ``origin.input``, in the units which it names. It is not changed.

    Returns
    -------
    dict
        Copy with new ``origin.input_sha256`` and ``output_sha256``. Same units.
        The other entries are shared with ``record``.
    """
    origin = dict(record["origin"], input_sha256=_digest(record["origin"]["input"]))
    renewed = {name: value for name, value in record.items() if name != "output_sha256"}
    renewed["origin"] = origin
    return dict(renewed, output_sha256=_digest(renewed))


def _constant(name):
    raise ValueError(name + " is not a JSON number.")


def check_density(file) -> int:
    """
    Print the checklist for a JSON file.

    A file with ``schema`` is a record. Without it, ``origin`` or ``values`` mark a record,
    unless ``program`` or ``path`` mark a handover.

    Parameters
    ----------
    file : str or pathlib.Path
        Record or handover. A relative ``path`` in a handover starts at its folder.

    Returns
    -------
    int
        Exit code, 0 for ``accepted`` and 1 otherwise. No units.
    """
    file = Path(file)
    data = json.loads(file.read_text(encoding="utf-8"), parse_constant=_constant)
    if not isinstance(data, dict):
        raise ValueError("Expected a JSON object.")
    handover = data.keys() & {"program", "path"} or not data.keys() & {"origin", "values"}
    result = check_handover(data, file.parent) if handover and "schema" not in data else check_record(data)
    print("state: " + result.state)
    group = None
    for gap in result.gaps:
        if gap.group != group:
            group = gap.group
            print(group)
        print(f"  {gap.item}: {gap.problem} (where: {gap.where})")
    if result.reason:
        print(("reason: " if result.state == "refused" else "last step: ") + result.reason)
    print()
    print(LIMITS)
    return 0 if result.state == "accepted" else 1
