"""Compare named source tables with the unnamed blocks in a ViPErLEED file."""

import hashlib
import re
from collections import Counter, defaultdict
from itertools import chain
from pathlib import Path

from phaseshifts import conphas, provenance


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
            blocks = []
            for j in range(1, step, size):
                block = []
                for i in range(0, len(rows), step):
                    phases = chain.from_iterable(rows[i + j : i + j + size])
                    block.append((*rows[i], *phases))
                blocks.append(tuple(block))
            return blocks
        if shape[-1] != 10:
            break
    raise ValueError("Inconsistent PHASESHIFTS block sizes or energy rows")


def _source(path, records):
    """Read one source, checking its original bytes before rounding."""
    folder = path.parent
    data = path.read_bytes()
    record = folder / "phases.json"
    if record.exists() or record.is_symlink():
        if folder not in records:
            records[folder] = provenance.verify_record(folder)
        origin = records[folder]
        digest = hashlib.sha256(data).hexdigest()
        if not any(f["file"] == path.name and f["sha256"] == digest for f in origin["files"]):
            raise ValueError(f"{path} does not match a file in {record}")
        if origin["inputs"].get("format") == "rad":
            table = [list(map(float, line.split())) for line in data.splitlines()]
            return _rounded(table)

    header, *body = data.decode("latin-1").splitlines()
    if header.split()[2:4] == ["neng", "lmax"]:
        energies, highest = map(int, header.split()[:2])
        rows = [tuple(map(float, conphas._split_numbers(line))) for line in body]
        if len(rows) != 2 * energies or list(map(len, rows)) != [1, highest + 1] * energies:
            raise ValueError(f"Incomplete CLEED table in {path}")
        return tuple(e + row for e, row in zip(rows[::2], rows[1::2]))
    if body and len(body[0].split()) == 1:
        blocks = _blocks([header, *body])
        if len(blocks) != 1:
            raise ValueError(f"Expected a single site in {path}")
        return blocks[0]
    _, _, _, highest, values = conphas.Conphas().load_data(path)
    width = highest + 2
    table = [[values[i] / conphas.HARTREE, *values[i + 1 : i + width]] for i in range(0, len(values), width)]
    return _rounded(table)


def _rounded(table):
    """Remove jumps in each curve and apply the writer's four-decimal rounding."""
    if len(set(map(len, table))) != 1:
        raise ValueError("Expected the same number of phases at each energy")
    energies, *curves = zip(*table)
    columns = [energies] + [conphas._without_jumps(list(curve))[0] for curve in curves]
    return tuple(tuple(float(conphas._column(x, "Source value")) for x in row) for row in zip(*columns))


def _sources(expected, sources):
    """Keep repeated declarations so that no key silently replaces another."""
    records, tables = {}, defaultdict(list)
    for item in sources:
        key, separator, name = item.partition("=")
        if not separator or not name:
            raise ValueError("Give each source as SITE:ELEMENT=FILE")
        tables[key].append(_source(Path(name), records))
    if any(not re.fullmatch(r"[^\s:=]+:[^\s:=]+", key) for key in expected + list(tables)):
        raise ValueError("Give each name as SITE:ELEMENT")
    return tables


def _locate(key, repeats, tables, counts, positions):
    """Return a unique one-based block number or explain why there is none."""
    entries = tables.get(key, [])
    if repeats[key] > 1 or len(entries) > 1:
        return "twice"
    if not tables:
        return "cannot be decided"
    if not entries or not positions[entries[0]]:
        return "missing"
    table = entries[0]
    if counts[table] > 1:
        return "cannot be decided"
    if len(positions[table]) > 1:
        return "twice"
    return positions[table][0]


def check_order(filename: str, expected: list[str], sources: list[str]) -> int:
    """Check the declared order at all energies in Hartree and all phases in radians."""
    blocks = _blocks(Path(filename).read_text(encoding="ascii").splitlines())
    tables = _sources(expected, sources)

    positions: dict[tuple, list[int]] = defaultdict(list)
    for i, block in enumerate(blocks, 1):
        positions[block].append(i)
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
    return int(not ok)
