"""Compare the inputs and warnings of two saved phase calculations."""

import re
from pathlib import Path
from typing import Union

from phaseshifts import provenance

_SETTINGS = sorted(provenance._FIELDS - {"atoms", "sites"}) + ["numpy_version"]
_ATOM = ("Z", "model", "density", "configuration", "exchange", "exchange_factor", "correlation", "labels")


def _verified(folder, side):
    try:
        return provenance.verify_record(folder)
    except (OSError, ValueError, TypeError, RecursionError, OverflowError):
        # The original message can include the folder and file names.
        raise ValueError(f"Cannot verify the {side} phase set. Check its record and files.") from None


def _fields(left, right, names, prefix=""):
    # Only fixed field names and checked hashes may reach the report.
    for name in names:
        if name not in left and name not in right:
            continue
        a, b = left.get(name), right.get(name)
        if name in left and name in right and provenance._canonical(a) == provenance._canonical(b):
            continue
        path = prefix + name
        if name in ("sha256", "density") and all(
            isinstance(v, str) and re.fullmatch(provenance._HEX, v) for v in (a, b)
        ):
            size = 12 if a[:12] != b[:12] else 64
            path += f" ({a[:size]} -> {b[:size]})"
        yield path


def _sites(left, right, prefix):
    if len(left) != len(right):
        yield prefix + " count"
    # Match groups by their unique file names across a reorder. A change
    # confined to file assignments should still appear as a file change.
    files = [group["file"] for group in left]
    other = {group["file"]: group for group in right}
    fields = ("atom", "positions", "radius")
    if (
        files != list(other)
        and set(files) == other.keys()
        and any(change for a, b in zip(left, right) for change in _fields(a, b, fields))
    ):
        yield prefix + " order"
        right = [other[name] for name in files]
    for i, (a, b) in enumerate(zip(left, right)):
        path = f"{prefix}[{i}]."
        yield from _fields(a, b, ("atom", "radius", "file"), path)
        if provenance._canonical(a["positions"]) != provenance._canonical(b["positions"]):
            before, after = (sorted(map(provenance._digest, group["positions"])) for group in (a, b))
            yield path + ("positions order" if before == after else "positions")


def _changes(left, right):
    a, b = left["inputs"], right["inputs"]
    yield from _fields(a, b, _SETTINGS)
    yield from _fields(a["provider"], b["provider"], ("name", "version", "sha256"), "provider.")
    yield from _fields(a["backend"], b["backend"], ("name", "version"), "backend.")
    for i, name in enumerate(sorted(a["atoms"].keys() | b["atoms"].keys())):
        if name not in a["atoms"]:
            yield f"atoms[{i}] added"
        elif name not in b["atoms"]:
            yield f"atoms[{i}] removed"
        else:
            yield from _fields(a["atoms"][name], b["atoms"][name], _ATOM, f"atoms[{i}].")
    yield from _sites(a["sites"], b["sites"], "sites")
    if "bulk" in a and "bulk" in b:
        yield from _fields(a["bulk"], b["bulk"], ("cell", "repeats"), "bulk.")
        yield from _sites(a["bulk"]["sites"], b["bulk"]["sites"], "bulk.sites")
    elif ("bulk" in a) != ("bulk" in b):
        yield "bulk"
    if left["warnings"] != right["warnings"]:
        yield "warnings"


def compare_records(left: Union[str, Path], right: Union[str, Path]) -> list[str]:
    """
    List changed inputs and warnings in two verified phase folders.

    Compare saved values in their recorded units, without conversion or
    recalculation. The result contains field names and digest changes only.
    Site indices start at zero in the first set. Atom indices refer to the
    sorted union of atom names. An invalid set raises ValueError.
    """
    first = _verified(left, "first")
    second = _verified(right, "second")
    return list(_changes(first, second))
