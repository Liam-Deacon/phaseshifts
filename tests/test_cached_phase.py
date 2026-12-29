"""A checked request is the only way to produce a phase record."""

import copy
import hashlib
import json
import math
import multiprocessing
import warnings
from importlib.util import find_spec
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest

from phaseshifts import provenance as p

pytest.importorskip("phaseshifts_core")


def settings():
    a = 1.8075
    return dict(
        Z=29,
        cell=[[0.0, a, a], [a, 0.0, a], [a, a, 0.0]],
        position=[0.0, 0.0, 0.0],
        radius=1.27,
        length_unit="angstrom",
        model="local",
        density=None,
        speed_of_light=137.035999177,
        energies=[50.0, 100.0],
        energy_unit="ev",
        zero="interstitial",
        lmax=5,
        constant="mean",
        points=600,
        probe_exchange=2 / 3,
        format="rad",
    )


CHANGES = {
    "Z": 30,
    "cell.0.0": 0.02,
    "cell.0.1": 1.82,
    "cell.0.2": 1.85,
    "cell.1.0": math.nextafter(1.8075, 2),
    "cell.1.1": 0.05,
    "cell.1.2": 1.83,
    "cell.2.0": 1.8,
    "cell.2.1": 1.81,
    "cell.2.2": 0.01,
    "position.0": -0.0,
    "position.1": 0.1,
    "position.2": 0.2,
    "radius": 1.25,
    "length_unit": "bohr",
    "speed_of_light": 1e6,
    "energies.0": 55.0,
    "energies.1": 101.0,
    "energy_unit": "hartree",
    "zero": "vacuum",
    "lmax": 6,
    "constant": "mean_density",
    "points": 1199,
    "probe_exchange": 0.72,
    "format": "cleed",
}


@pytest.mark.parametrize("field", CHANGES)
def test_one_change(field):
    initial = settings()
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
    assert p.phase_key(dict(reversed(list(values.items())))) == key
    assert p._digest("eV") != p._digest("ev")
    assert p._digest(1.0) != p._digest(float.hex(1.0))
    monkeypatch.setattr(p, "KEY_VERSION", 3)
    assert p.phase_key(values) != key


@pytest.mark.parametrize("field", list(settings()))
def test_missing_input(field):
    x = settings()
    del x[field]
    with pytest.raises(ValueError, match=field):
        p.phase_key(x)


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("occupancy", 0.5),
        ("occupancy", -3),
        ("net_charge", 2),
        ("temperature", 300),
        ("damping", 1.0),
        ("correlation", "PBE"),
        ("modle", "local"),
        ("exchange", "LDA"),
        ("provider", dict(sha256="none")),
        ("backend", "other"),
        ("configuration", []),
        ("length_unit", "furlong"),
        ("energy_unit", "banana"),
        ("zero", "Fermi"),
        ("model", "PBE"),
        ("constant", "avg"),
        ("format", "raw"),
        ("Z", 0),
        ("Z", True),
        ("lmax", -4),
        ("lmax", 1.1),
        ("points", 0),
        ("radius", 0),
        ("speed_of_light", -1.0),
        ("position", [0, 0]),
        ("cell", [[0.0]]),
        ("energies", []),
        ("energies", [-1.0]),
        ("energies", [1.0, 1.0]),
        ("energies", [1.0, False]),
        ("density", {}),
    ],
)
def test_invalid(field, value, tmp_path, monkeypatch):
    monkeypatch.setattr(p, "_calculate", pytest.fail)
    with pytest.raises(ValueError, match=field):
        p.cached_phase(tmp_path / "bad", dict(settings(), **{field: value}))


@pytest.mark.parametrize("invalid", [float("inf"), float("nan")])
def test_nonfinite(invalid):
    with pytest.raises(ValueError, match="finite"):
        p.phase_key(dict(settings(), radius=invalid))


@pytest.fixture
def solver(monkeypatch):
    calculate = Mock(return_value=b"phase")
    monkeypatch.setattr(p, "_calculate", calculate)
    return calculate


def test_file(tmp_path, solver):
    path = tmp_path / "Cu.phs"
    x = settings()
    record = p.cached_phase(path, x)
    x["position"][0] = 1.0
    assert p.verify_record(path) == record
    binary = Path(find_spec("phaseshifts_core.phaseshifts_core").origin)
    assert record["inputs"]["provider"]["sha256"] == hashlib.sha256(binary.read_bytes()).hexdigest()
    assert path.read_bytes() == b"phase"
    with pytest.raises(ValueError, match="inputs"):
        p.verify_record(path, x)
    path.write_bytes(b"phas")
    with pytest.raises(ValueError, match="match"):
        p.verify_record(path)
    path.write_bytes(b"phase")
    record["inputs"]["lmax"] += 1
    path.with_suffix(".phs.json").write_text(json.dumps(record))
    with pytest.raises(ValueError, match="match"):
        p.verify_record(path)


def test_duplicate_keys(tmp_path, solver):
    path = tmp_path / "out"
    p.cached_phase(path, settings())
    side = tmp_path / "out.json"
    side.write_text('{"key":"ignored",' + side.read_text()[1:])
    with pytest.raises(ValueError, match="Duplicate"):
        p.verify_record(path)


def test_changed_during_run(tmp_path, solver):
    def change(x, *args):
        x["position"][0] = 1.0
        return b"phase"

    solver.side_effect = change
    with pytest.raises(ValueError, match="changed during"):
        p.cached_phase(tmp_path / "out", settings(), cache_dir=tmp_path)
    assert not list(tmp_path.iterdir())


def test_no_fallback(tmp_path, solver):
    path = tmp_path / "out"
    for value in (b"first", b"second"):
        solver.return_value = value
        p.cached_phase(path, settings())
        assert path.read_bytes() == value
    assert len(list(tmp_path.iterdir())) == 2
    solver.side_effect = RuntimeError("provider failed")
    with pytest.raises(RuntimeError, match="provider failed"):
        p.cached_phase(path, settings(), cache_dir=tmp_path)
    assert not p.cache_entries(tmp_path)
    assert p.verify_record(path)["phase_sha256"] == hashlib.sha256(b"second").hexdigest()


def test_cache(tmp_path, solver):
    folder = tmp_path / "cache"
    record = p.cached_phase(tmp_path / "output", settings(), cache_dir=folder)
    (entry,) = folder.iterdir()
    size = entry.stat().st_size
    unrelated = folder / ("f" * 64 + ".phasecache")
    unrelated.write_bytes(b"user file")
    link = folder / ("e" * 64 + ".phasecache")
    link.symlink_to(entry)
    assert p.cache_entries(folder) == {record["key"]: size}
    assert p.cache_entries(folder, remove=True) == {record["key"]: size}
    assert not entry.exists() and unrelated.read_bytes() == b"user file" and link.is_symlink()


def test_listing(tmp_path, solver, monkeypatch):
    p.cached_phase(tmp_path / "out", settings(), cache_dir=tmp_path)
    (entry,) = tmp_path.glob("*.phasecache")
    with monkeypatch.context() as patch:
        patch.setattr(Path, "read_bytes", Mock(side_effect=PermissionError("denied")))
        assert p.cache_entries(tmp_path, remove=True) == {}
    assert entry.exists()
    real = Path.unlink

    def lost(self):
        real(self)
        real(self)

    monkeypatch.setattr(Path, "unlink", lost)
    assert p.cache_entries(tmp_path, remove=True) == {}


@pytest.mark.parametrize("damage", ["cut", "edit", "swap", "empty"])
def test_damage(tmp_path, damage, solver):
    path = tmp_path / "file"
    p.cached_phase(path, settings(), cache_dir=tmp_path)
    (entry,) = tmp_path.glob("*.phasecache")
    raw = entry.read_bytes()
    solver.return_value = b"different"
    p.cached_phase(path, dict(settings(), lmax=6), cache_dir=tmp_path)
    (other,) = set(tmp_path.glob("*.phasecache")) - {entry}
    entry.write_bytes({"cut": raw[:-1], "edit": raw[:-1] + b"x", "swap": other.read_bytes(), "empty": b""}[damage])
    with pytest.raises(ValueError, match="Damaged phase cache"):
        p.cached_phase(path, settings(), cache_dir=tmp_path)
    assert path.read_bytes() == b"different"


def test_link_and_output_collision(tmp_path, solver):
    entry = tmp_path / (p.phase_key(settings()) + ".phasecache")
    with pytest.raises(ValueError, match="same file"):
        p.cached_phase(entry, settings(), cache_dir=tmp_path)
    saved = tmp_path / "saved"
    saved.write_bytes(p._entry(p.phase_key(settings()), b"fake"))
    entry.symlink_to(saved)
    with pytest.raises(ValueError, match="regular phase cache"):
        p.cached_phase(tmp_path / "out", settings(), cache_dir=tmp_path)
    solver.assert_not_called()


def test_before_solver(tmp_path, solver):
    path = tmp_path / "out"
    with pytest.raises(FileNotFoundError, match="missing"):
        p.cached_phase(tmp_path / "missing" / "out", settings())
    bad = tmp_path / "unwritable"
    bad.write_text("file")
    with pytest.raises(FileExistsError, match="unwritable"):
        p.cached_phase(path, settings(), cache_dir=bad)
    other = tmp_path / "out.json"
    other.write_text('{"mine":1}')
    with pytest.raises(ValueError, match="Invalid phase record"):
        p.cached_phase(path, settings())
    assert other.read_text() == '{"mine":1}'
    assert not path.exists()
    solver.assert_not_called()


def test_read_only_cache(tmp_path, solver, monkeypatch):
    folder = tmp_path / "cache"
    original = p.TemporaryFile

    def open_probe(*, dir):
        if dir == folder:
            raise PermissionError("read-only cache")
        return original(dir=dir)

    monkeypatch.setattr(p, "TemporaryFile", open_probe)
    with pytest.raises(PermissionError, match="read-only cache"):
        p.cached_phase(tmp_path / "out", settings(), cache_dir=folder)
    solver.assert_not_called()


def test_unrelated_file_appears(tmp_path, solver):
    other = tmp_path / "out.json"

    def late(*args):
        other.write_text('{"user":1}')
        return b"phase"

    solver.side_effect = late
    with pytest.raises(ValueError, match="Invalid phase record"):
        p.cached_phase(tmp_path / "out", settings(), cache_dir=tmp_path)
    assert other.read_text() == '{"user":1}'
    assert not p.cache_entries(tmp_path)


def test_publish(tmp_path, solver, monkeypatch):
    out = tmp_path / "out"

    def full(source, target):
        assert p.verify_record(out, settings())
        assert source != target and not target.exists()
        assert Path(source).read_bytes() == p._entry(p.phase_key(settings()), b"phase")
        raise OSError("No space left")

    monkeypatch.setattr(p.os, "link", full)
    with pytest.warns(RuntimeWarning, match="No space left"):
        p.cached_phase(out, settings(), cache_dir=tmp_path)
    assert out.read_bytes() == b"phase" and not p.cache_entries(tmp_path)


def _worker(folder, index, barrier, different):
    def calculate(*args):
        barrier.wait(timeout=60)
        return (str(index).encode() if different else b"phase") * 10000

    p._calculate = calculate
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        p.cached_phase(folder / str(index), settings(), cache_dir=folder)
        if caught:
            (folder / ("warn" + str(index))).write_text(str(caught[0].message))


@pytest.mark.parametrize("different", [False, True])
def test_writers(tmp_path, different):
    context = multiprocessing.get_context("spawn")
    barrier = context.Barrier(2)
    workers = [context.Process(target=_worker, args=(tmp_path, i, barrier, different)) for i in range(2)]
    for process in workers:
        process.start()
    for process in workers:
        process.join(90)
        assert process.exitcode == 0
    assert len(p.cache_entries(tmp_path)) == 1
    p.cached_phase(tmp_path / "again", settings(), cache_dir=tmp_path)
    result = (tmp_path / "again").read_bytes()
    if different:
        (warning,) = tmp_path.glob("warn*")
        assert "Kept the first" in warning.read_text()
        assert result == (tmp_path / str(1 - int(warning.name[-1]))).read_bytes()
        for i in (0, 1):
            assert (tmp_path / str(i)).read_bytes() == str(i).encode() * 10000
            p.verify_record(tmp_path / str(i))
    else:
        assert not list(tmp_path.glob("warn*")) and result == b"phase" * 10000


def test_real_phases(tmp_path, monkeypatch):
    from test_conphas_readers import read_cleed

    x = dict(settings(), format="cleed")
    calls = Mock(wraps=p._calculate)
    monkeypatch.setattr(p, "_calculate", calls)
    fresh, hit = tmp_path / "Cu.phs", tmp_path / "hit.phs"
    p.cached_phase(fresh, x, cache_dir=tmp_path)
    p.cached_phase(hit, dict(reversed(list(x.items()))), cache_dir=tmp_path)
    calls.assert_called_once()
    assert fresh.read_bytes() == hit.read_bytes()
    assert p.verify_record(fresh, x) == p.verify_record(hit)
    energies, phases = read_cleed(hit.read_text())
    assert np.shape(phases) == (2, 1, 6)
    np.testing.assert_allclose(energies, np.array(x["energies"]) / p.core.EV, atol=0.00005)


def test_real_changes(tmp_path):
    x = settings()
    ps, _ = p.core.library()
    base = None
    for i, change in enumerate(
        [{}, dict(zero="vacuum"), dict(speed_of_light=1e6), dict(constant="mean_density"), dict(points=1199)]
    ):
        values = dict(x, **change)
        file = tmp_path / str(i)
        p.cached_phase(file, values, cache_dir=tmp_path)
        p.verify_record(file, values)
        c = values["speed_of_light"]
        atom = ps.free_atom(29, model="local", speed_of_light=c)
        solid = ps.crystal(
            [atom.atom()],
            x["cell"],
            [ps.Site(x["position"], 0, x["radius"])],
            length_unit="angstrom",
            exchange=2 / 3,
            points=values["points"],
            constant=values["constant"],
        )
        e = solid.energies_hartree(x["energies"], energy_unit="ev") if i == 1 else np.array(x["energies"]) / p.core.EV
        ref = ps.phases(solid.potential(0), e, 5, energy_unit="hartree", speed_of_light=c).mean_rad
        np.testing.assert_array_equal(np.loadtxt(file)[:, 1:], ref)
        if i:
            assert not np.array_equal(ref, base)
        else:
            base = ref
    assert len(p.cache_entries(tmp_path)) == 5


@pytest.mark.parametrize("first_import", [True, False])
def test_real_import(tmp_path, first_import):
    from test_atom_density import stored

    x = dict(settings(), Z=1)
    y = dict(x, model="imported", density=stored())
    if first_import:
        x, y = y, x
    a, b = tmp_path / "a", tmp_path / "b"
    for path, values in [(a, x), (b, y)]:
        p.cached_phase(path, values, cache_dir=tmp_path)
        p.cached_phase(tmp_path / "fresh", values)
        assert path.read_bytes() == (tmp_path / "fresh").read_bytes()
    assert len(p.cache_entries(tmp_path)) == 2
    assert a.read_bytes() != b.read_bytes()
