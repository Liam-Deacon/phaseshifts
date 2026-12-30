"""Calculate and verify a complete set of phase files for one cell."""

import hashlib
import json
import math
import os
import re
import unicodedata
import warnings
from io import BytesIO
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from typing import Optional, Union

import numpy as np

from phaseshifts import __version__, conphas, core
from phaseshifts.utils import check_different, check_writable, replace_files

KEY_VERSION = 4
_Path = Union[str, Path]
_HEX = r"[0-9a-f]{64}"
_MAGIC = b"PhaseCacheV4\n"


def _canonical(value, *, hex_floats=True):
    """Copy a request into JSON types, using exact hexadecimal floats for hashing."""
    if isinstance(value, float):
        if not math.isfinite(value):
            raise ValueError("A phase input is not finite.")
        return {"$float": float.hex(value)} if hex_floats else value
    if isinstance(value, dict):
        if any(not isinstance(k, str) or k == "$float" for k in value):
            raise ValueError("Use string keys and reserve $float for the encoder.")
        return {k: _canonical(v, hex_floats=hex_floats) for k, v in value.items()}
    if isinstance(value, (list, tuple)):
        return [_canonical(v, hex_floats=hex_floats) for v in value]
    if value is None or isinstance(value, (str, int, bool)):
        return value
    raise TypeError("Use JSON data for the calculation inputs.")


def _digest(value):
    text = json.dumps(_canonical(value), sort_keys=True, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


_CHOICES = dict(
    length_unit=("bohr", "angstrom"),
    energy_unit=("ev", "hartree"),
    zero=("vacuum", "interstitial"),
    constant=("mean", "mean_density"),
    format=("rad", "cleed"),
)
_FIELDS = set(_CHOICES).union("atoms sites cell energies probe_exchange points lmax speed_of_light".split())
_RECORD = "phases.json"
_EQUIVALENT = 1e-5  # rad, one tenth of the CLEED printing step
_MODELS = {
    "relativistic": ("relativistic Kohn-Sham", core.EXCHANGE, "VWN (NIST)"),
    "local": ("Kohn-Sham", core.EXCHANGE, "VWN (NIST)"),
    "exchange_only": ("Kohn-Sham", core.EXCHANGE, "none"),
    "hartree_fock": ("Hartree-Fock", None, "none"),
}

_BUILD = core._wheel()


def _provider(ps, version):
    message = "Cannot verify the loaded core. Check the wheel and restart Python with provenance imported first."
    try:
        binary = Path(ps.phaseshifts_core.__file__).resolve()
        digest = hashlib.sha256(binary.read_bytes()).hexdigest()
    except (AttributeError, OSError) as error:
        raise ValueError(message) from error
    if (version, binary, digest) != _BUILD or ps.crystal is not ps.phaseshifts_core.crystal:
        raise ValueError(message)
    return dict(name="phaseshifts-core", version=version, sha256=digest)


def _fields(data, required):
    if not isinstance(data, dict) or not all(isinstance(k, str) and k.strip() for k in data):
        raise ValueError("Expected phase inputs with nonempty string keys.")
    if diff := set(required).symmetric_difference(data):
        raise ValueError(f"Missing or unsupported phase fields: {sorted(diff)}")


def _vectors(values, name, lengths=None):
    a = np.asarray(values, dtype=object)
    if a.ndim != 2 or not len(a) or a.shape[1] != 3 or (lengths and len(a) not in lengths):
        raise ValueError(f"Invalid {name}. Expected rows of three coordinates.")
    if any(type(v) not in (int, float) for v in a.flat):
        raise ValueError(f"Invalid {name} coordinates.")


def _plain(name):
    if not isinstance(name, str) or not name or name != name.strip() or name.endswith("."):
        raise ValueError(f"Invalid file name {name!r}.")
    folded = unicodedata.normalize("NFC", name).casefold()
    if re.search(r'[\\/:*?"<>|\x00-\x1f]', name) or folded == _RECORD or folded.endswith(".phasecache"):
        raise ValueError(f"Expected a plain, unreserved file name, got {name!r}.")
    return folded


def _validate(x):
    _fields(x, _FIELDS | {"bulk"} if isinstance(x, dict) and "bulk" in x else _FIELDS)
    for field, choices in _CHOICES.items():
        if x[field] not in choices:
            raise ValueError(f"Expected {field} in {choices}.")
    for field, low, high in (("lmax", 0, core.MAX_L), ("points", 7, None)):
        if type(x[field]) is not int or x[field] < low or (high is not None and x[field] > high):
            raise ValueError(f"Invalid {field}.")
    for field in ("speed_of_light", "probe_exchange"):
        if type(x[field]) not in (int, float) or x[field] <= 0:
            raise ValueError(f"Expected positive {field}.")
    _vectors(x["cell"], "cell", (2, 3))
    energies = x["energies"]
    if (
        not isinstance(energies, (list, tuple))
        or not energies
        or any(type(e) not in (int, float) for e in energies)
        or energies[0] <= 0
        or (np.diff(energies) <= 0).any()
    ):
        raise ValueError("Expected increasing positive energies.")
    if "bulk" in x:
        b = x["bulk"]
        _fields(b, ("cell", "sites", "repeats"))
        _vectors(b["cell"], "bulk cell", (3,))
        if x["cell"] != b["cell"][:2] or b["cell"][2][2] >= 0:
            raise ValueError("Match the two surface vectors and point the third bulk vector down.")
        if type(b["repeats"]) is not int or b["repeats"] < 1:
            raise ValueError("Expected a positive number of bulk repeats.")
        if not isinstance(b["sites"], list) or not b["sites"]:
            raise ValueError("Expected bulk sites.")
    _validate_sites(x)


def _groups(x):
    return x["sites"] + x.get("bulk", {}).get("sites", [])


def _validate_sites(x):
    if not isinstance(x["atoms"], dict) or not x["atoms"]:
        raise ValueError("Expected a dictionary of atoms.")
    if not isinstance(x["sites"], list) or not x["sites"]:
        raise ValueError("Expected a nonempty list of sites.")
    names, used = set(), set()
    for site in _groups(x):
        _fields(site, ("atom", "positions", "radius", "file"))
        _vectors(site["positions"], "positions")
        if type(site["radius"]) not in (int, float) or site["radius"] <= 0:
            raise ValueError("Expected positive radius.")
        name = _plain(site["file"])
        if name in names:
            raise ValueError("Duplicate phase file name: " + site["file"])
        names.add(name)
        if not isinstance(site["atom"], str):
            raise ValueError("Expected an atom name.")
        used.add(site["atom"])
    if used != set(x["atoms"]) or not all(isinstance(k, str) and k.strip() for k in used):
        raise ValueError("Missing or unused atom in the site list.")


def _prepare(inputs):
    from phaseshifts.dftatom import radial_density

    x = _canonical(inputs, hex_floats=False)
    _validate(x)
    ps, version = core.library()
    provider = _provider(ps, version)
    densities = {}
    for name, atom in x["atoms"].items():
        _fields(atom, ("Z", "model", "density"))
        if type(atom["Z"]) is not int or not 1 <= atom["Z"] <= 103:
            raise ValueError("Invalid Z.")
        record = atom["density"]
        if isinstance(atom["model"], str) and atom["model"] in _MODELS and record is None:
            exchange, factor, correlation = _MODELS[atom["model"]]
            atom.update(
                configuration=[list(a) for a in ps.configuration(atom["Z"])],
                exchange=exchange,
                exchange_factor=factor,
                correlation=correlation,
            )
        elif atom["model"] == "imported" and isinstance(record, dict):
            density = radial_density(record)
            if density.protons != atom["Z"] or record["net_charge"] != 0:
                raise ValueError(f"Expected a neutral density of the requested Z for {name}.")
            if any(not float(population).is_integer() for _, _, population in record["occupations"]):
                raise ValueError("Expected whole shell occupations.")
            factor = record.get("exchange_factor")
            if factor is not None and type(factor) not in (int, float):
                raise ValueError("Expected a numeric exchange factor.")
            densities[name] = density
            atom.update(
                configuration=record["occupations"],
                density=record["output_sha256"],
                exchange=record["exchange"],
                exchange_factor=factor,
                correlation=record["correlation"],
                labels="declared, not checked",
            )
        else:
            raise ValueError("Expected a free-atom model with no density, or imported with a density record.")
    x.update(provider=provider, backend=dict(name="core", version=__version__), numpy_version=np.__version__)
    return dict(schema="PhaseOriginV2", key_version=KEY_VERSION, inputs=x), ps, densities


def phase_key(inputs: dict) -> str:
    """
    Return the exact key for all sites in a cell without solving it.

    Parameters
    ----------
    inputs : dict
        Geometry, energies, units and atom models as for :func:`cached_phases`.

    Returns
    -------
    str
        SHA-256 digest including installed versions and all density identities.
    """
    return _digest(_prepare(inputs)[0])


def _render(x, kinetic, rows):
    if x["format"] == "cleed":
        table = SimpleNamespace(rows=conphas._smooth("site", np.asarray(kinetic) * core.EV, rows, x["lmax"]))
        return conphas._content(conphas._cleed([], kinetic, [table], attribution=False))
    stream = BytesIO()
    np.savetxt(stream, np.column_stack([kinetic, rows]))
    return stream.getvalue()


def _calculate(x, ps, densities):
    kinds, atoms = {}, []
    c = x["speed_of_light"]
    for name in sorted(x["atoms"]):
        a = x["atoms"][name]
        density = densities.get(name)
        if density is None:
            density = ps.free_atom(
                a["Z"], shells=a["configuration"], model=a["model"], exchange=core.EXCHANGE, speed_of_light=c
            )
        kinds[name] = len(atoms)
        atoms.append(density.atom())

    def sites(cell, shift=0):
        return [
            ps.Site(np.asarray(pos) + shift, kinds[s["atom"]], s["radius"])
            for s in cell["sites"]
            for pos in s["positions"]
        ]

    options = dict(
        length_unit=x["length_unit"], exchange=x["probe_exchange"], points=x["points"], constant=x["constant"]
    )
    places = sites(x)
    surface = len(places)
    bulk = None
    if "bulk" in x:
        b = x["bulk"]
        bulk = ps.crystal(atoms, b["cell"], sites(b), **options)
        for i in range(b["repeats"]):
            places.extend(sites(b, i * np.asarray(b["cell"][2])))
    mode = "planes" if len(x["cell"]) == 2 and bulk is None else "bulk"
    crystal = ps.crystal(atoms, x["cell"], places, bulk=bulk, slab=mode, **options)
    if x["zero"] == "vacuum":
        kinetic = crystal.energies_hartree(x["energies"], energy_unit=x["energy_unit"])
    else:
        kinetic = np.asarray(x["energies"]) / (core.EV if x["energy_unit"] == "ev" else 1)

    def table(index):
        potential = crystal.potential(index) if index < surface else bulk.potential(index - surface)
        return ps.phases(potential, kinetic, x["lmax"], energy_unit="hartree", speed_of_light=c).mean_rad

    result, differences = {}, {}
    first = 0
    for group in _groups(x):
        name = group["file"]
        reference = table(first)
        largest = 0.0
        for index in range(first + 1, first + len(group["positions"])):
            diff = table(index) - reference
            delta = float(np.max(np.abs(diff - np.rint(diff / np.pi) * np.pi)))
            if not delta <= _EQUIVALENT:
                raise ValueError(
                    f"{name}: sites {first} and {index} differ by {delta:.9g} rad modulo pi "
                    f"(limit {_EQUIVALENT:g} rad). Use more digits or separate files."
                )
            largest = max(largest, delta)
        differences[name] = largest
        result[name] = _render(x, kinetic, reference)
        first += len(group["positions"])
    return result, differences


def _solve(identity, ps, densities):
    x = identity["inputs"]
    models = {(a["exchange"], a["exchange_factor"], a["correlation"]) for a in x["atoms"].values()}
    notes = []
    if len(models) > 1:
        notes.append("Mixed exchange or correlation functionals. Check each atom in the record.")
    if x["points"] < 600:
        notes.append(f"Only {x['points']} radial points, below the default 600. Check phase convergence.")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        data, differences = _calculate(x, ps, densities)
    notes.extend(str(w.message) for w in caught)
    return data, differences, notes


def _unique(pairs):
    data = dict(pairs)
    if len(data) != len(pairs):
        raise ValueError("Duplicate key in the origin record.")
    return data


def _record(identity, data, differences, notes):
    first, files = 0, []
    x = identity["inputs"]
    for site in _groups(x):
        name = site["file"]
        stop = first + len(site["positions"])
        files.append(
            dict(
                file=name,
                sites=list(range(first, stop)),
                atom=site["atom"],
                Z=x["atoms"][site["atom"]]["Z"],
                radius=site["radius"],
                max_difference_rad=differences[name],
                sha256=hashlib.sha256(data[name]).hexdigest(),
            )
        )
        first = stop
    record = dict(identity, key=_digest(identity), files=files, warnings=notes)
    record["record_sha256"] = _digest(record)
    return record


def _check_record(record):
    body = dict(record)
    checksum = body.pop("record_sha256")
    if body["key_version"] != KEY_VERSION:
        raise ValueError(f"Found key version {body['key_version']}, expected {KEY_VERSION}. Use a new folder.")
    identity = dict(schema="PhaseOriginV2", key_version=KEY_VERSION, inputs=body["inputs"])
    if _digest(body) != checksum or body["key"] != _digest(identity) or body["schema"] != identity["schema"]:
        raise ValueError("Phase record checksum, key or schema mismatch.")
    if not body["files"] or len({_plain(f["file"]) for f in body["files"]}) != len(body["files"]):
        raise ValueError("Invalid or duplicate phase file names.")


def _existing(folder, *, allow_missing=False):
    path = folder / _RECORD
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Missing or invalid phase record {path}.")
    try:
        record = json.loads(path.read_text(encoding="utf-8"), object_pairs_hook=_unique)
        _check_record(record)
        for f in record["files"]:
            target = folder / f["file"]
            if allow_missing and not target.exists() and not target.is_symlink():
                continue
            if target.is_symlink() or not target.is_file():
                raise ValueError(f"Missing or moved phase file {target}.")
            if hashlib.sha256(target.read_bytes()).hexdigest() != f["sha256"]:
                raise ValueError(f"Changed or swapped phase file {target}.")
    except (TypeError, KeyError, ValueError, RecursionError) as error:
        raise ValueError(f"Invalid phase record for {folder}: {error}") from error
    return record


def verify_record(folder: _Path, inputs: Optional[dict] = None) -> dict:
    """
    Check a complete set of phase files and its JSON record.

    Parameters
    ----------
    folder : str or pathlib.Path
        Directory of phase files with energies in Hartree and phases in radians.
    inputs : dict, optional
        Check against these inputs and the installed library too.

    Returns
    -------
    dict
        Verified record with an entry for every output file.
    """
    record = _existing(Path(folder))
    if inputs is not None and phase_key(inputs) != record["key"]:
        raise ValueError("The phase inputs do not match.")
    return record


def _entry(record, data):
    # Both writers produce ASCII. Keep the exact text, including line endings.
    body = dict(record=record, data={k: v.decode("ascii") for k, v in data.items()})
    return _MAGIC + json.dumps(body, sort_keys=True, separators=(",", ":")).encode("ascii")


def _read(path, key):
    if path.is_symlink() or not path.is_file():
        raise ValueError(f"Expected a regular phase cache file at {path}.")
    raw = path.read_bytes()
    try:
        body = json.loads(raw[len(_MAGIC) :], object_pairs_hook=_unique)
        record = body["record"]
        data = {k: v.encode("ascii") for k, v in body["data"].items()}
        identity = dict(schema="PhaseOriginV2", key_version=KEY_VERSION, inputs=record["inputs"])
        differences = {f["file"]: f["max_difference_rad"] for f in record["files"]}
        expected = _record(identity, data, differences, record["warnings"])
        if record["key"] != key or set(data) != {f["file"] for f in record["files"]} or raw != _entry(expected, data):
            raise ValueError("Checksum or key mismatch.")
    except (TypeError, KeyError, ValueError, RecursionError, AttributeError) as error:
        raise ValueError(f"Damaged phase cache entry or wrong key at {path}.") from error
    return record, data


def _store(path, record, data):
    # The file inherits the user's umask. Only its temporary directory is private.
    with TemporaryDirectory(dir=path.parent) as folder:
        new = Path(folder) / "new"
        new.write_bytes(_entry(record, data))
        try:
            os.link(new, path)
        except FileExistsError:
            if _read(path, record["key"]) != (record, data):
                raise ValueError("Different results for the same key. Kept the first entry.") from None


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


def _check_output(folder, filenames, overwrite):
    record = folder / _RECORD
    targets = [folder / name for name in filenames]
    for name in targets + [record]:
        if name.is_symlink() or (name.exists() and not name.is_file()):
            raise ValueError(f"Expected a regular output file at {name}.")
        check_writable(str(name))
    if record.exists():
        old = _existing(folder, allow_missing=True)
        if {f["file"] for f in old["files"]} != set(filenames):
            raise ValueError("Use a new folder for a different set of phase file names.")
    elif not overwrite:
        for name in targets:
            if name.exists():
                raise ValueError(f"No phase record for {name}. Use overwrite=True to replace it.")


def _publish(folder, record, data, overwrite):
    _check_output(folder, data, overwrite)
    files = dict(data)
    files[_RECORD] = (json.dumps(record, sort_keys=True, indent=2) + "\n").encode()
    replace_files([(str(folder / name), lambda path, b=b: Path(path).write_bytes(b)) for name, b in files.items()])


def _cache_path(cache_dir, key):
    if cache_dir is None:
        return None
    folder = Path(cache_dir)
    path = folder / (key + ".phasecache")
    if not (path.is_symlink() or path.exists()):
        folder.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=folder) as tmp:
            probe = Path(tmp) / "probe"
            probe.write_bytes(b"0")
            try:
                os.link(probe, Path(tmp) / "link")
            except OSError as error:
                warnings.warn(f"Cache needs hard links. Solving without cache: {error}", RuntimeWarning, stacklevel=3)
                return None
    return path


def cached_phases(folder: _Path, inputs: dict, *, cache_dir: Optional[_Path] = None, overwrite: bool = False) -> dict:
    """
    Solve one cell and write all its phase files and one phases.json record.

    Parameters
    ----------
    folder : str or pathlib.Path
        Existing output directory. Energies are in Hartree and phases in radians.
    inputs : dict
        Atomic models, Cartesian sites, cell and settings in the units of :doc:`phase_origin`.
    cache_dir : str or pathlib.Path, optional
        Directory for verified phase sets. Omit to disable caching.
    overwrite : bool, optional
        Replace existing phase files without a record. Never replace invalid records.

    Returns
    -------
    dict
        Record with file hashes, zero-based site indices, maximum phase differences in radians and warnings.
    """
    if type(overwrite) is not bool:
        raise ValueError("Expected a boolean overwrite flag.")
    identity, ps, densities = _prepare(inputs)
    key = _digest(identity)
    folder = Path(folder)
    names = [s["file"] for s in _groups(identity["inputs"])]
    _check_output(folder, names, overwrite)
    # replace_files appends a dot, 32 hex digits and .new or .old.
    with TemporaryDirectory(dir=folder) as tmp:
        for name in names:
            (Path(tmp) / (name + "." + "0" * 32 + ".new")).write_bytes(b"0")
    if cache_dir is not None:
        cache = Path(cache_dir).resolve()
        if any((folder / name).resolve() in (cache, *cache.parents) for name in names + [_RECORD]):
            raise ValueError("Choose a cache directory separate from output files.")
    entry = _cache_path(cache_dir, key)
    targets = [str(folder / name) for name in names + [_RECORD]]
    check_different(targets + ([str(entry)] if entry is not None else []))
    if entry is not None and (entry.is_symlink() or entry.exists()):
        record, data = _read(entry, key)
        entry = None  # The cache already has the complete set.
    else:
        data, differences, notes = _solve(identity, ps, densities)
        if _digest(identity) != key:
            raise ValueError("The inputs changed during the phase calculation.")
        record = _record(identity, data, differences, notes)
    try:
        _publish(folder, record, data, overwrite)
    finally:
        if entry is not None:
            try:
                _store(entry, record, data)
            except (OSError, ValueError) as error:
                warnings.warn(f"Cannot cache {entry}: {error}", RuntimeWarning, stacklevel=2)
    for note in record["warnings"]:
        warnings.warn(note, ps.PhaseShiftWarning, stacklevel=2)
    return record
