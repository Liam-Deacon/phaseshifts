"""Record the inputs to one phase file and optionally reuse its exact bytes."""

import hashlib
import json
import math
import os
import re
import warnings
from copy import deepcopy
from importlib.util import find_spec
from io import BytesIO
from pathlib import Path
from tempfile import NamedTemporaryFile, TemporaryFile
from types import SimpleNamespace
from typing import Optional, Union

import numpy as np

from phaseshifts import __version__, conphas, core
from phaseshifts.utils import check_different, check_writable, replace_files

KEY_VERSION = 2
_Path = Union[str, Path]
_HEX = r"[0-9a-f]{64}"
_MAGIC = b"PhaseCacheV2\n"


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


_CHOICES = dict(
    length_unit=("bohr", "angstrom"), energy_unit=("ev", "hartree"), zero=("vacuum", "interstitial"),
    constant=("mean", "mean_density"), model=("local", "imported"), format=("rad", "cleed"),
)
_FIELDS = set(_CHOICES).union(
    "Z cell position radius energies probe_exchange points lmax speed_of_light density".split()
)


def _validate(x):
    if not isinstance(x, dict) or not all(isinstance(k, str) for k in x):
        raise ValueError("Expected phase inputs with string keys.")
    if diff := _FIELDS.symmetric_difference(x):
        raise ValueError(f"Missing or unsupported phase fields: {sorted(diff)}")
    for field, choices in _CHOICES.items():
        if x[field] not in choices:
            raise ValueError(f"Expected {field} in {choices}.")
    for field, low, high in (("Z", 1, 103), ("lmax", 0, core.MAX_L), ("points", 7, None)):
        if type(x[field]) is not int or x[field] < low or (high and x[field] > high):
            raise ValueError(f"Invalid {field}.")
    for field in ("speed_of_light", "probe_exchange", "radius"):
        if type(x[field]) not in (int, float) or x[field] <= 0:
            raise ValueError(f"Expected positive {field}.")
    for field, shape in (("cell", (3, 3)), ("position", (3,)), ("energies", None)):
        numbers = np.asarray(x[field], dtype=object)
        if any(type(v) not in (int, float) for v in numbers.flat) or (shape and numbers.shape != shape):
            raise ValueError(f"Invalid {field}.")
    energies = np.asarray(x["energies"])
    if energies.ndim != 1 or not energies.size or energies[0] <= 0 or (np.diff(energies) <= 0).any():
        raise ValueError("Expected increasing positive energies.")
    if (x["density"] is None) != (x["model"] == "local"):
        raise ValueError("Supply a density only for the imported model.")


def _prepare(inputs):
    from phaseshifts.dftatom import radial_density

    x = deepcopy(inputs)
    _validate(x)
    ps, version = core.library()
    binary = Path(find_spec("phaseshifts_core.phaseshifts_core").origin)
    provider = dict(name="phaseshifts-core", version=version, sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    record = x["density"]
    density = None
    if record is None:
        x.update(configuration=[list(a) for a in ps.configuration(x["Z"])], exchange="Slater", correlation="VWN (NIST)")
    else:
        density = radial_density(record)
        if density.protons != x["Z"] or record["net_charge"] != 0:
            raise ValueError("Expected a neutral density of the requested Z.")
        x.update(configuration=record["occupations"], density=record["output_sha256"],
                 exchange=record["exchange"], correlation=record["correlation"])
    x.update(provider=provider, backend=dict(name="core", version=__version__), numpy_version=np.__version__)
    identity = dict(schema="PhaseOriginV1", key_version=KEY_VERSION, inputs=x)
    return identity, ps, density


def phase_key(inputs: dict) -> str:
    """
    Return the exact key of a single-site calculation without solving it.

    Parameters
    ----------
    inputs : dict
        Same geometry, energies, units and model as for :func:`cached_phase`.

    Returns
    -------
    str
        SHA-256 digest including installed versions and the density identity.
    """
    return _digest(_prepare(inputs)[0])


def _calculate(x, ps, density):
    c = x["speed_of_light"]
    if density is None:
        density = ps.free_atom(x["Z"], shells=x["configuration"], model=x["model"], speed_of_light=c)
    site = ps.Site(x["position"], 0, x["radius"])
    crystal = ps.crystal(
        [density.atom()], x["cell"], [site], length_unit=x["length_unit"], exchange=x["probe_exchange"],
        points=x["points"], constant=x["constant"],
    )
    if x["zero"] == "vacuum":
        kinetic = crystal.energies_hartree(x["energies"], energy_unit=x["energy_unit"])
    else:
        kinetic = np.asarray(x["energies"]) / (core.EV if x["energy_unit"] == "ev" else 1)
    rows = ps.phases(crystal.potential(0), kinetic, x["lmax"], energy_unit="hartree", speed_of_light=c).mean_rad
    if x["format"] == "cleed":
        table = SimpleNamespace(rows=conphas._smooth("site", np.asarray(kinetic) * core.EV, rows, x["lmax"]))
        return conphas._content(conphas._cleed([], kinetic, [table], attribution=False))
    stream = BytesIO()
    np.savetxt(stream, np.column_stack([kinetic, rows]))
    return stream.getvalue()


def _unique(pairs):
    data = dict(pairs)
    if len(data) != len(pairs):
        raise ValueError("Duplicate key in the origin record.")
    return data


def verify_record(path: _Path, inputs: Optional[dict] = None) -> dict:
    """
    Check a phase file and its JSON record.

    Parameters
    ----------
    path : str or pathlib.Path
        Phase file with energies in Hartree and phases in radians.
    inputs : dict, optional
        Check against these inputs and the installed library too.

    Returns
    -------
    dict
        Verified record.
    """
    try:
        record = json.loads(Path(str(path) + ".json").read_text(encoding="utf-8"), object_pairs_hook=_unique)
        identity = dict(schema="PhaseOriginV1", key_version=KEY_VERSION, inputs=record["inputs"])
        key = _digest(identity)
        expected = dict(identity, key=key, phase_sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest())
        if _digest(record) != _digest(dict(expected, record_sha256=_digest(expected))):
            raise ValueError("The phase file and its origin do not match.")
        if inputs is not None and phase_key(inputs) != key:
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
    # Linking a finished temporary file publishes it only if the name is still free.
    with NamedTemporaryFile(dir=path.parent, prefix=".phasecache-") as temp:
        temp.write(_entry(key, data))
        temp.flush()
        try:
            os.link(temp.name, path)
        except FileExistsError:
            if _read(path, key) != data:
                raise ValueError("Different phase bytes for the same key. Kept the first entry.") from None


def cache_entries(folder: _Path, *, remove: bool = False) -> dict[str, int]:
    """
    List verified cache entries and their sizes in bytes.

    Parameters
    ----------
    folder : str or pathlib.Path
        Directory chosen for the cache.
    remove : bool, optional
        Remove the listed entries. Skip links, damaged and inaccessible files.

    Returns
    -------
    dict
        Phase keys and sizes in bytes.
    """
    entries = {}
    for path in Path(folder).glob("*.phasecache"):
        if re.fullmatch(_HEX, path.stem):
            try:
                _read(path, path.stem)
                size = path.stat().st_size
                if remove:
                    path.unlink()
                entries[path.stem] = size
            except (ValueError, OSError):
                continue
    return entries


def _check_output(path, sidecar):
    for name in (path, sidecar):
        if name.is_symlink() or (name.exists() and not name.is_file()):
            raise ValueError(f"Expected a regular output file at {name}.")
        check_writable(str(name))
    if sidecar.exists():
        verify_record(path)


def cached_phase(path: _Path, inputs: dict, *, cache_dir: Optional[_Path] = None) -> dict:
    """
    Solve one bulk site and write its phase file and JSON record.

    Parameters
    ----------
    path : str or pathlib.Path
        Output file for kinetic energies in Hartree and phases in radians.
    inputs : dict
        Complete calculation in the units specified in :doc:`phase_origin`.
    cache_dir : str or pathlib.Path, optional
        Directory for verified phase bytes. Omit to disable caching.

    Returns
    -------
    dict
        Record of the actual calculation.
    """
    identity, ps, density = _prepare(inputs)
    key = _digest(identity)
    path, sidecar = Path(path), Path(str(path) + ".json")
    _check_output(path, sidecar)
    with TemporaryFile(dir=path.parent) as probe:
        probe.write(b"0")
    entry = Path(cache_dir) / (key + ".phasecache") if cache_dir is not None else None
    if entry is not None:
        check_different([str(path), str(sidecar), str(entry)])
    hit = entry is not None and (entry.is_symlink() or entry.exists())
    if entry is not None and not hit:
        entry.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryFile(dir=entry.parent) as probe:
            probe.write(b"0")
    data = _read(entry, key) if hit else _calculate(identity["inputs"], ps, density)
    if _digest(identity) != key:
        raise ValueError("The inputs changed during the phase calculation.")
    record = dict(identity, key=key, phase_sha256=hashlib.sha256(data).hexdigest())
    record["record_sha256"] = _digest(record)
    text = json.dumps(record, sort_keys=True, indent=2) + "\n"
    _check_output(path, sidecar)
    replace_files([
        (str(path), lambda name: Path(name).write_bytes(data)),
        (str(sidecar), lambda name: Path(name).write_text(text, encoding="utf-8")),
    ])
    if entry is not None and not hit:
        try:
            _store(entry, key, data)
        except (OSError, ValueError) as error:
            warnings.warn(f"Output saved. Cannot cache {entry}: {error}", RuntimeWarning, stacklevel=2)
    return record
