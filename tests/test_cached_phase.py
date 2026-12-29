"""One phase file, its record and the optional cache."""

import copy
import hashlib
import json
import math
import multiprocessing
from importlib.util import find_spec
from pathlib import Path

import pytest

from phaseshifts import provenance as p


def settings():
    return dict(
        cell=[[0.0, 1.8075, 1.8075], [1.8075, 0.0, 1.8075], [1.8075, 1.8075, 0.0]],
        length_unit="angstrom",
        sites=[
            dict(
                Z=29,
                position=[0.0, 0.0, 0.0],
                occupancy=1.0,
                radius=1.27,
                configuration="[Ar] 3d10 4s1",
                net_charge=0.0,
            )
        ],
        exchange="Slater",
        correlation="VWN (NIST)",
        probe_exchange=2 / 3,
        energies=[100.0],
        energy_unit="eV",
        lmax=5,
        damping=None,
        temperature=None,
        provider=dict(name="example", version="1", sha256=hashlib.sha256(b"example provider").hexdigest()),
        backend=dict(name="core", version="2.0.0"),
        core_version="2.0.0",
        format="cleed",
        output="Cu",
    )


CHANGES = {
    "cell.0.1": 1.82,
    "sites.0.position.1": 0.1,
    "sites.0.occupancy": 0.9,
    "sites.0.radius": 1.25,
    "length_unit": "bohr",
    "sites.0.Z": 30,
    "sites.0.configuration": "excited",
    "sites.0.net_charge": 1.0,
    "exchange": "relativistic",
    "correlation": "none",
    "probe_exchange": 0.72,
    "energies.0": 110.0,
    "energy_unit": "Ha",
    "lmax": 6,
    "damping.value": 2.0,
    "damping.unit": "Ha",
    "temperature.value": 400,
    "temperature.unit": "degC",
    "provider.name": "other",
    "provider.version": "2",
    "provider.sha256": "1" * 64,
    "backend.name": "another",
    "backend.version": "2.0.1",
    "core_version": "2.1",
    "format": "curve",
    "output": "Cu2",
    "mesh": 1200,
    "cell.1.0": math.nextafter(1.8075, 2),
    "sites.0.position.0": -0.0,
}


@pytest.mark.parametrize("field", CHANGES)
def test_one_change(field):
    initial = dict(settings(), mesh=600, temperature={"value": 300, "unit": "K"}, damping={"value": 1.0, "unit": "eV"})
    changed = copy.deepcopy(initial)
    obj = changed
    *parents, last = field.split(".")
    for part in parents:
        obj = obj[int(part) if part.isdigit() else part]
    obj[int(last) if last.isdigit() else last] = CHANGES[field]
    assert p.phase_key(initial) != p.phase_key(changed)


def test_canonical(monkeypatch):
    values = settings()
    key = p.phase_key(values)
    assert key == "d94796709b1bceac98b0040351756b3fd3ed43699f246c02aa0da8a7fcc95084"
    assert p.phase_key(dict(reversed(list(values.items())))) == key
    assert p.phase_key(dict(values, probe_exchange=(2 / 3).hex())) != key
    monkeypatch.setattr(p, "KEY_VERSION", 2)
    assert p.phase_key(values) != key


@pytest.mark.parametrize("invalid", [float("inf"), float("nan"), {"$float": "0x0.0p+0"}, {1: "value"}])
def test_invalid(invalid):
    with pytest.raises(ValueError):
        p.phase_key(dict(settings(), extra=invalid))


def test_missing_input():
    for path in ("cell", "sites", "energies", "core_version", "damping", "temperature", "provider", "backend"):
        values = settings()
        del values[path]
        with pytest.raises(ValueError, match=path):
            p.phase_key(values)


def test_file(tmp_path):
    path = tmp_path / "Cu.phs"
    original = b"example phase bytes\n"
    path.write_bytes(original)
    record = p.write_record(path, settings())
    assert p.verify_record(path) == record
    assert path.read_bytes() == original
    with pytest.raises(ValueError, match="inputs"):
        p.verify_record(path, dict(settings(), lmax=6))
    path.write_bytes(original[:-1])
    with pytest.raises(ValueError, match="match"):
        p.verify_record(path)
    path.write_bytes(original)
    record["inputs"]["lmax"] += 1
    path.with_suffix(".phs.json").write_text(json.dumps(record))
    with pytest.raises(ValueError, match="match"):
        p.verify_record(path)


def test_no_fallback(tmp_path):
    path = tmp_path / "result"
    for value in (b"first", b"second"):
        p.cached_phase(path, settings(), lambda value=value: value)
        assert path.read_bytes() == value
    assert len(list(tmp_path.iterdir())) == 2

    def failed():
        raise RuntimeError("provider failed")

    with pytest.raises(RuntimeError, match="provider failed"):
        p.cached_phase(path, settings(), failed, cache_dir=tmp_path)
    assert not p.cache_entries(tmp_path)
    assert p.verify_record(path)["phase_sha256"] == hashlib.sha256(b"second").hexdigest()


def test_cache(tmp_path):
    path, folder = tmp_path / "output", tmp_path / "cache"
    record = p.cached_phase(path, settings(), lambda: b"data", cache_dir=folder)
    other = tmp_path / "other"
    p.cached_phase(other, dict(reversed(list(settings().items()))), pytest.fail, cache_dir=folder)
    assert other.read_bytes() == b"data"
    (entry,) = folder.iterdir()
    size = entry.stat().st_size
    unrelated = folder / ("f" * 64 + ".phasecache")
    unrelated.write_bytes(b"user file")
    link = folder / ("e" * 64 + ".phasecache")
    link.symlink_to(entry)
    assert p.cache_entries(folder) == {record["key"]: size}
    assert p.cache_entries(folder, remove=True) == {record["key"]: size}
    assert not entry.exists() and unrelated.read_bytes() == b"user file" and link.is_symlink()


@pytest.mark.parametrize("damage", ["cut", "edit", "swap", "empty"])
def test_damage(tmp_path, damage):
    path = tmp_path / "file"
    p.cached_phase(path, settings(), lambda: b"fresh", cache_dir=tmp_path)
    (entry,) = tmp_path.glob("*.phasecache")
    raw = entry.read_bytes()
    p.cached_phase(path, dict(settings(), lmax=6), lambda: b"different", cache_dir=tmp_path)
    (other,) = set(tmp_path.glob("*.phasecache")) - {entry}
    entry.write_bytes({"cut": raw[:-1], "edit": raw[:-1] + b"x", "swap": other.read_bytes(), "empty": b""}[damage])
    with pytest.raises(ValueError, match="cache"):
        p.cached_phase(path, settings(), pytest.fail, cache_dir=tmp_path)
    assert path.read_bytes() == b"different"


def _worker(folder, index, barrier):
    def calculate():
        barrier.wait(timeout=60)
        return b"phase" * 10000

    p.cached_phase(folder / str(index), settings(), calculate, cache_dir=folder)


def test_writers(tmp_path):
    context = multiprocessing.get_context("spawn")
    barrier = context.Barrier(2)
    workers = [context.Process(target=_worker, args=(tmp_path, i, barrier)) for i in range(2)]
    for process in workers:
        process.start()
    for process in workers:
        process.join(90)
        assert process.exitcode == 0
    assert len(p.cache_entries(tmp_path)) == 1
    p.cached_phase(tmp_path / "again", settings(), pytest.fail, cache_dir=tmp_path)
    assert (tmp_path / "again").read_bytes() == b"phase" * 10000


def test_real_phases(tmp_path):
    pytest.importorskip("phaseshifts_core")
    from phaseshifts import core

    values = settings()
    ps, version = core.library()
    calls = 0
    values.update(
        core_version=version,
        temperature=None,
        damping=None,
        format="float64-le",
        model="local",
        zero="interstitial",
        provider=dict(
            name="core",
            version=version,
            sha256=hashlib.sha256(Path(find_spec("phaseshifts_core.phaseshifts_core").origin).read_bytes()).hexdigest(),
        ),
    )

    def calculate():
        nonlocal calls
        calls += 1
        site = values["sites"][0]
        atom = ps.free_atom(site["Z"], model=values["model"])
        crystal = ps.crystal(
            [atom.atom()],
            values["cell"],
            [ps.Site(site["position"], 0, site["radius"])],
            length_unit=values["length_unit"],
            exchange=values["probe_exchange"],
        )
        table = ps.phases(crystal.potential(0), values["energies"], values["lmax"], energy_unit="ev")
        return table.mean_rad.astype("<f8").tobytes()

    fresh, hit = tmp_path / "fresh", tmp_path / "hit"
    p.cached_phase(fresh, values, calculate, cache_dir=tmp_path)
    p.cached_phase(hit, values, calculate, cache_dir=tmp_path)
    assert calls == 1
    assert len(fresh.read_bytes()) == 48 and fresh.read_bytes() == hit.read_bytes()
    assert p.verify_record(fresh) == p.verify_record(hit)
