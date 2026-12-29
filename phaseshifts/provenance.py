"""Record the inputs to one phase file and optionally reuse its exact bytes."""

import hashlib
import json
import math
import re
from collections.abc import Callable
from pathlib import Path
from typing import Optional, Union

from phaseshifts.utils import check_different, replace_file, replace_files

KEY_VERSION = 1
_Path = Union[str, Path]
_HEX = r"[0-9a-f]{64}"
_MAGIC = b"PhaseCacheV1\n"


def _canonical(value):
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError("A phase input is not finite.")
        return {"$float": float.hex(value)}
    if isinstance(value, dict):
        if any(not isinstance(k, str) or k == "$float" for k in value):
            raise ValueError("Use string keys and reserve $float for the encoder.")
        return {k: _canonical(v) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_canonical(v) for v in value]
    if value is None or isinstance(value, (str, int, bool)):
        return value
    raise TypeError("Use JSON data for the calculation inputs.")


def _digest(value):
    text = json.dumps(_canonical(value), sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _require(data, names):
    if not isinstance(data, dict):
        raise ValueError("Expected an object with " + names)
    for name in names.split():
        value = data.get(name)
        if value is None or value == "" or (isinstance(value, (dict, list, tuple)) and not value):
            raise ValueError("Missing phase input: " + name)


def _identity(inputs):
    _require(inputs, "cell length_unit sites exchange correlation probe_exchange energies energy_unit lmax")
    _require(inputs, "provider backend core_version format output")
    _require(inputs["provider"], "name version sha256")
    _require(inputs["backend"], "name version")
    digest = inputs["provider"]["sha256"]
    if not isinstance(digest, str) or not re.fullmatch(_HEX, digest):
        raise ValueError("Expected a lowercase provider SHA-256 digest.")
    for site in inputs["sites"]:
        _require(site, "Z position occupancy radius configuration net_charge")
    for name in ("temperature", "damping"):
        if name not in inputs:
            raise ValueError("Provide " + name + " or set it to None.")
        if inputs[name] is not None:
            _require(inputs[name], "value unit")
    return {"schema": "PhaseOriginV1", "key_version": KEY_VERSION, "inputs": inputs}


def phase_key(inputs: dict) -> str:
    """Return a SHA-256 key for one output, including every input and its units."""
    return _digest(_identity(inputs))


def _record(inputs, data):
    if not isinstance(data, bytes) or not data:
        raise ValueError("Expected a nonempty phase file in bytes.")
    record = _identity(inputs)
    record["key"] = _digest(record)
    record["phase_sha256"] = hashlib.sha256(data).hexdigest()
    record["record_sha256"] = _digest(record)
    return record


def _writer(record):
    text = json.dumps(record, indent=2, sort_keys=True, allow_nan=False) + "\n"
    return lambda name: Path(name).write_text(text, encoding="utf-8")


def write_record(path: _Path, inputs: dict) -> dict:
    """Write path.json for an existing phase file, preserving its bytes and input units."""
    record = _record(inputs, Path(path).read_bytes())
    check_different([str(path), str(path) + ".json"])
    replace_file(str(path) + ".json", _writer(record))
    return record


def _unique(pairs):
    data = dict(pairs)
    if len(data) != len(pairs):
        raise ValueError("Duplicate key in the origin record.")
    return data


def verify_record(path: _Path, inputs: Optional[dict] = None) -> dict:
    """Check the phase bytes, origin and optionally the expected inputs including units."""
    try:
        record = json.loads(Path(str(path) + ".json").read_text(encoding="utf-8"), object_pairs_hook=_unique)
        expected = _record(record["inputs"], Path(path).read_bytes())
        if _digest(record) != _digest(expected):
            raise ValueError("The phase file and its origin do not match.")
        if inputs is not None and phase_key(inputs) != expected["key"]:
            raise ValueError("The phase inputs do not match.")
    except (TypeError, KeyError, ValueError, RecursionError) as error:
        raise ValueError(f"Invalid phase record for {path}: {error}") from error
    return record


def _entry(key, data):
    header = _MAGIC + key.encode("ascii") + b"\n"
    return header + hashlib.sha256(header + data).digest() + data


def _read(path, key):
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular phase cache file at {path}.")
    raw = path.read_bytes()
    data = raw[len(_MAGIC) + len(key) + 1 + hashlib.sha256().digest_size :]
    if not data or _entry(key, data) != raw:
        raise ValueError(f"Damaged phase cache entry or wrong key at {path}.")
    return data


def _store(path, key, data):
    path.parent.mkdir(parents=True, exist_ok=True)
    replace_file(str(path), lambda name: Path(name).write_bytes(_entry(key, data)))


def cache_entries(folder: _Path, *, remove: bool = False) -> dict[str, int]:
    """List valid phase keys and sizes in bytes, optionally removing only those entries."""
    entries = {}
    for path in Path(folder).glob("*.phasecache"):
        if path.is_symlink() or not path.is_file() or not re.fullmatch(_HEX, path.stem):
            continue
        try:
            _read(path, path.stem)
        except ValueError:
            continue  # an unrelated file can have the same suffix
        entries[path.stem] = path.stat().st_size
        if remove:
            path.unlink()
    return entries


def cached_phase(
    path: _Path, inputs: dict, calculate: Callable[[], bytes], *, cache_dir: Optional[_Path] = None
) -> dict:
    """Write phase bytes and their origin using declared units. Only cache if given a folder."""
    key = phase_key(inputs)
    entry = Path(cache_dir) / (key + ".phasecache") if cache_dir is not None else None
    if entry is not None:
        check_different([str(path), str(path) + ".json", str(entry)])
    hit = entry is not None and (entry.is_symlink() or entry.exists())
    data = _read(entry, key) if hit else calculate()
    record = _record(inputs, data)
    if record["key"] != key:
        raise ValueError("The inputs changed during the phase calculation.")
    if entry is not None and not hit:
        _store(entry, key, data)
    replace_files([(str(path), lambda name: Path(name).write_bytes(data)), (str(path) + ".json", _writer(record))])
    return record
