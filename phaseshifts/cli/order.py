"""Compare named source tables with the unnamed blocks in a ViPErLEED file."""

import hashlib
import re
from collections import Counter, defaultdict
from itertools import chain
from pathlib import Path

from phaseshifts import conphas, provenance


def _read(path, records=None):
    """Read a combined file or one of its sources, keeping the name in error messages."""
    data = path.read_bytes()
    try:
        if not data.strip():
            raise ValueError("empty file")
        lines = [line.decode("latin-1").rstrip() for line in data.splitlines()]
        return _blocks(lines) if records is None else _source(path, data, lines, records)
    except (ValueError, OverflowError) as error:
        raise ValueError(f"{path}: {error}") from error


def _blocks(lines):
    """Find the repeated layout, including a possible one-phase continuation line."""
    header, *body = lines
    number, *fields = header.split()
    count = int(number)
    conphas._check_v0_params([float(value) for value in fields[:4]])
    rows = []
    for line in body:
        if not re.fullmatch(r"(?:[ \d-]\d\.\d{4}){1,10}", line):
            raise ValueError(f"Expected seven columns per number, got {line!r}")
        rows.append(tuple(float(line[i : i + 7]) for i in range(0, len(line), 7)))
    widths = list(map(len, rows))
    if not 0 < count < len(rows):
        raise ValueError("Invalid number of blocks")
    # Each energy has one line of its own, then count blocks of size lines.
    for size in range(1, (len(rows) // 2 - 1) // count + 1):
        shape = widths[1 : size + 1]
        group = [1] + shape * count
        step = len(group)
        if sum(shape) > 1 and widths == group * (len(rows) // step):
            groups = [rows[i : i + step] for i in range(0, len(rows), step)]
            return [tuple((*g[0], *chain.from_iterable(g[j : j + size])) for g in groups) for j in range(1, step, size)]
        if shape[-1] != 10:
            break
    raise ValueError("Inconsistent PHASESHIFTS block sizes or energy rows")


def _source(path, data, lines, records):
    """Read one source, checking its original bytes before rounding."""
    folder = path.parent
    record = folder / "phases.json"
    if record.exists() or record.is_symlink():
        if folder not in records:
            records[folder] = provenance.verify_record(folder)
        origin = records[folder]
        digest = hashlib.sha256(data).hexdigest()
        if not any(f["file"] == path.name and f["sha256"] == digest for f in origin["files"]):
            raise ValueError(f"does not match a file in {record}")
        if origin["inputs"].get("format") == "rad":
            return _continuous([list(map(float, line.split())) for line in lines])

    header, *body = lines
    if header.split()[2:4] == ["neng", "lmax"]:
        energies, highest = map(int, header.split()[:2])
        rows = [tuple(map(float, conphas._split_numbers(line))) for line in body]
        if not rows or len(rows) != 2 * energies or list(map(len, rows)) != [1, highest + 1] * energies:
            raise ValueError("Incomplete CLEED table")
        return tuple(e + row for e, row in zip(rows[::2], rows[1::2]))
    if body and len(body[0].split()) == 1:
        blocks = _blocks(lines)
        if len(blocks) != 1:
            raise ValueError("Expected a single site")
        return blocks[0]
    _, _, _, highest, values = conphas._parse_table(lines)
    width = highest + 2
    table = [[values[i] / conphas.HARTREE, *values[i + 1 : i + width]] for i in range(0, len(values), width)]
    return _continuous(table)


def _continuous(table):
    """Remove jumps in each curve, keeping the original energies in Hartree."""
    if len(set(map(len, table))) != 1:
        raise ValueError("Expected the same number of phases at each energy")
    energies, *curves = zip(*table)
    return list(zip(energies, *(conphas._without_jumps(list(curve))[0] for curve in curves)))


def _sources(expected, sources, reference):
    """Compare on the file's grid, allowing the writer's energy tolerance and half a printed step."""
    records, tables, notes, printed = {}, defaultdict(list), [], False
    limit = len(reference[0]) - 2
    tolerance = conphas._SAME_ENERGY / conphas.HARTREE + 0.00005
    for item in sources:
        key, separator, name = item.partition("=")
        if not separator or not name:
            raise ValueError("Give each source as SITE:ELEMENT=FILE")
        rows = _read(Path(name), records)
        highest = len(rows[0]) - 2
        if highest > limit:
            notes.append(
                f"{key}: the source goes to l = {highest}, the file to l = {limit}. "
                f"Compared up to l = {limit}, the rest cannot be checked."
            )
        elif highest < limit:
            notes.append(
                f"{key}: the source stops at l = {highest}, the file goes to l = {limit}. "
                "It cannot be compared. Give the table with all phases."
            )
        same_grid = len(rows) == len(reference) and all(
            ref[0] - tolerance <= row[0] <= ref[0] + tolerance for row, ref in zip(rows, reference)
        )
        printed = printed or [round(row[0], 4) for row in rows] == [ref[0] for ref in reference]
        phases = tuple(tuple(round(x, 4) for x in row[1 : limit + 2]) for row in rows) if same_grid else ()
        tables[key].append(phases)
    if any(not re.fullmatch(r"[^\s:=]+:[^\s:=]+", key) for key in expected + list(tables)):
        raise ValueError("Give each name as SITE:ELEMENT")
    if tables and not printed:
        # The writer copies the energies of its first source.
        notes.append("None of the sources has exactly the energies of the file, so none can be its first source.")
        tables = defaultdict(list, {key: [()] * len(entries) for key, entries in tables.items()})
    return tables, notes


def _locate(key, repeats, tables, counts, positions):
    """Return a unique one-based block number or explain why there is none."""
    entries = tables.get(key, [])
    if repeats[key] > 1 or len(entries) > 1:
        return "twice"
    if not entries or not positions[entries[0]]:
        return "missing" if tables else "cannot be decided"
    table = entries[0]
    if counts[table] > 1:
        return "cannot be decided"
    return "twice" if len(positions[table]) > 1 else positions[table][0]


def check_order(filename: str, expected: list[str], sources: list[str]) -> int:
    """Check the declared order at all energies in Hartree and all phases in radians."""
    blocks = _read(Path(filename))
    tables, notes = _sources(expected, sources, blocks[0])

    positions: dict[tuple, list[int]] = defaultdict(list)
    for i, block in enumerate(blocks, 1):
        positions[tuple(row[1:] for row in block)].append(i)
    counts = Counter(chain.from_iterable(tables.values()))
    repeats = Counter(expected)
    matches = {i: _locate(key, repeats, tables, counts, positions) for i, key in enumerate(expected, 1)}

    ok = len(blocks) == len(expected) and set(tables) == set(expected)
    for i in range(1, max(len(blocks), len(expected)) + 1):
        key = expected[i - 1] if i <= len(expected) else "?"
        position = matches.get(i, "cannot be decided")
        if isinstance(position, str):
            status = position
        elif position == i:
            status = "in order"
        elif matches.get(position) == i:
            status = f"exchanged with block {position}"
        else:
            status = f"found in block {position}"
        print(f"{i} {key}  {status}")
        ok = ok and status == "in order"
    for key in sorted(set(tables) - set(expected)):
        print(f"{key}  unexpected source")
    for note in notes:
        print(note)
    return int(not ok)
