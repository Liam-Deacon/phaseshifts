"""A checked request is the only way to produce a phase record."""

import copy
import hashlib
import json
import math
import multiprocessing
import os
import stat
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
        atoms={"Cu": dict(Z=29, model="local", density=None)},
        sites=[dict(atom="Cu", positions=[[0.0, 0.0, 0.0]], radius=1.27, file="Cu.phs")],
        cell=[[0.0, a, a], [a, 0.0, a], [a, a, 0.0]],
        length_unit="angstrom",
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
    "atoms.Cu.Z": 30,
    "cell.0.0": 0.02,
    "cell.0.1": 1.82,
    "cell.0.2": 1.85,
    "cell.1.0": math.nextafter(1.8075, 2),
    "cell.1.1": 0.05,
    "cell.1.2": 1.83,
    "cell.2.0": 1.8,
    "cell.2.1": 1.81,
    "cell.2.2": 0.01,
    "sites.0.positions.0.0": -0.0,
    "sites.0.positions.0.1": 0.1,
    "sites.0.positions.0.2": 0.2,
    "sites.0.radius": 1.25,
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
    monkeypatch.setattr(p, "KEY_VERSION", 5)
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
        ("positions", [[0, 0]]),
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
    x = settings()
    target = x["atoms"]["Cu"] if field in x["atoms"]["Cu"] else x["sites"][0] if field in x["sites"][0] else x
    target[field] = value
    with pytest.raises(ValueError, match=field):
        p.cached_phases(tmp_path, x)


@pytest.mark.parametrize("invalid", [float("inf"), float("nan")])
def test_nonfinite(invalid):
    x = settings()
    x["sites"][0]["radius"] = invalid
    with pytest.raises(ValueError, match="finite"):
        p.phase_key(x)


@pytest.fixture
def solver(monkeypatch):
    calculate = Mock(return_value=({"Cu.phs": b"phase"}, {"Cu.phs": 0.0}))
    monkeypatch.setattr(p, "_calculate", calculate)
    return calculate


def test_file(tmp_path, solver):
    path = tmp_path / "Cu.phs"
    x = settings()
    record = p.cached_phases(tmp_path, x)
    x["sites"][0]["positions"][0][0] = 1.0
    assert p.verify_record(tmp_path) == record
    binary = Path(find_spec("phaseshifts_core.phaseshifts_core").origin)
    assert record["inputs"]["provider"]["sha256"] == hashlib.sha256(binary.read_bytes()).hexdigest()
    assert path.read_bytes() == b"phase"
    with pytest.raises(ValueError, match="inputs"):
        p.verify_record(tmp_path, x)
    path.write_bytes(b"phas")
    with pytest.raises(ValueError, match="swapped"):
        p.verify_record(tmp_path)
    path.write_bytes(b"phase")
    record["inputs"]["lmax"] += 1
    (tmp_path / "phases.json").write_text(json.dumps(record))
    with pytest.raises(ValueError, match="mismatch"):
        p.verify_record(tmp_path)


def test_tuple_round_trip(tmp_path, solver):
    x = settings()
    x["energies"] = tuple(x["energies"])
    x["cell"] = tuple(map(tuple, x["cell"]))
    x["sites"][0]["positions"] = ((0.0, 0.0, 0.0),)
    fresh = p.cached_phases(tmp_path, x, cache_dir=tmp_path)
    assert fresh == p.verify_record(tmp_path, x) == p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    solver.assert_called_once()


def test_duplicate_keys(tmp_path, solver):
    p.cached_phases(tmp_path, settings())
    side = tmp_path / "phases.json"
    side.write_text('{"key":"ignored",' + side.read_text()[1:])
    with pytest.raises(ValueError, match="Duplicate"):
        p.verify_record(tmp_path)


def test_changed_during_run(tmp_path, solver):
    def change(x, *args):
        x["sites"][0]["positions"][0][0] = 1.0
        return {"Cu.phs": b"phase"}, {"Cu.phs": 0.0}

    solver.side_effect = change
    with pytest.raises(ValueError, match="changed during"):
        p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    assert not list(tmp_path.iterdir())


def test_no_fallback(tmp_path, solver):
    for value in (b"first", b"second"):
        solver.return_value = {"Cu.phs": value}, {"Cu.phs": 0.0}
        p.cached_phases(tmp_path, settings())
        assert (tmp_path / "Cu.phs").read_bytes() == value
    assert len(list(tmp_path.iterdir())) == 2
    solver.side_effect = RuntimeError("provider failed")
    with pytest.raises(RuntimeError, match="provider failed"):
        p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    assert not p.cache_entries(tmp_path)
    assert p.verify_record(tmp_path)["files"][0]["sha256"] == hashlib.sha256(b"second").hexdigest()


def test_cache(tmp_path, solver):
    folder = tmp_path / "cache"
    record = p.cached_phases(tmp_path, settings(), cache_dir=folder)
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
    p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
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
    path = tmp_path / "Cu.phs"
    p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    (entry,) = tmp_path.glob("*.phasecache")
    raw = entry.read_bytes()
    solver.return_value = {"Cu.phs": b"different"}, {"Cu.phs": 0.0}
    p.cached_phases(tmp_path, dict(settings(), lmax=6), cache_dir=tmp_path)
    (other,) = set(tmp_path.glob("*.phasecache")) - {entry}
    entry.write_bytes({"cut": raw[:-1], "edit": raw[:-1] + b"x", "swap": other.read_bytes(), "empty": b""}[damage])
    with pytest.raises(ValueError, match="Damaged phase cache"):
        p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    assert path.read_bytes() == b"different"


def test_link_and_output_collision(tmp_path, solver):
    entry = tmp_path / (p.phase_key(settings()) + ".phasecache")
    with pytest.raises(ValueError, match="separate"):
        p.cached_phases(tmp_path, settings(), cache_dir=tmp_path / "Cu.phs")
    saved = tmp_path / "saved"
    saved.write_bytes(b"fake")
    entry.symlink_to(saved)
    with pytest.raises(ValueError, match="regular phase cache"):
        p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    solver.assert_not_called()


def test_before_solver(tmp_path, solver):
    with pytest.raises(FileNotFoundError, match="missing"):
        p.cached_phases(tmp_path / "missing" / "out", settings())
    bad = tmp_path / "unwritable"
    bad.write_text("file")
    with pytest.raises(FileExistsError, match="unwritable"):
        p.cached_phases(tmp_path, settings(), cache_dir=bad)
    other = tmp_path / "phases.json"
    other.write_text('{"mine":1}')
    with pytest.raises(ValueError, match="Invalid phase record"):
        p.cached_phases(tmp_path, settings())
    assert other.read_text() == '{"mine":1}'
    assert not (tmp_path / "Cu.phs").exists()
    solver.assert_not_called()


def test_read_only_cache(tmp_path, solver, monkeypatch):
    folder = tmp_path / "cache"
    original = p.TemporaryDirectory

    def open_probe(*, dir):
        if dir == folder:
            raise PermissionError("read-only cache")
        return original(dir=dir)

    monkeypatch.setattr(p, "TemporaryDirectory", open_probe)
    with pytest.raises(PermissionError, match="read-only cache"):
        p.cached_phases(tmp_path, settings(), cache_dir=folder)
    solver.assert_not_called()


def test_unrelated_file_appears(tmp_path, solver):
    other = tmp_path / "phases.json"

    def late(*args):
        other.write_text('{"user":1}')
        return {"Cu.phs": b"phase"}, {"Cu.phs": 0.0}

    solver.side_effect = late
    with pytest.raises(ValueError, match="Invalid phase record"):
        p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    assert other.read_text() == '{"user":1}'
    assert len(p.cache_entries(tmp_path)) == 1


def test_publish(tmp_path, solver, monkeypatch):
    link = os.link

    def full(source, target):
        if target.suffix != ".phasecache":
            return link(source, target)
        record = p.verify_record(tmp_path, settings())
        assert source != target and not target.exists()
        assert Path(source).read_bytes() == p._entry(record, {"Cu.phs": b"phase"})
        raise OSError("No space left")

    monkeypatch.setattr(p.os, "link", full)
    with pytest.warns(RuntimeWarning, match="No space left"):
        p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    assert (tmp_path / "Cu.phs").read_bytes() == b"phase" and not p.cache_entries(tmp_path)


def _worker(folder, index, barrier, different):
    def calculate(*args):
        barrier.wait(timeout=60)
        return {"Cu.phs": (str(index).encode() if different else b"phase") * 10000}, {"Cu.phs": 0.0}

    p._calculate = calculate
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        (folder / str(index)).mkdir()
        p.cached_phases(folder / str(index), settings(), cache_dir=folder)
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
    (tmp_path / "again").mkdir()
    p.cached_phases(tmp_path / "again", settings(), cache_dir=tmp_path)
    result = (tmp_path / "again" / "Cu.phs").read_bytes()
    if different:
        (warning,) = tmp_path.glob("warn*")
        assert "Kept the first" in warning.read_text()
        assert result == (tmp_path / str(1 - int(warning.name[-1])) / "Cu.phs").read_bytes()
        for i in (0, 1):
            assert (tmp_path / str(i) / "Cu.phs").read_bytes() == str(i).encode() * 10000
            p.verify_record(tmp_path / str(i))
    else:
        assert not list(tmp_path.glob("warn*")) and result == b"phase" * 10000


def test_real_phases(tmp_path, monkeypatch):
    from test_conphas_readers import read_cleed

    x = dict(settings(), format="cleed")
    calls = Mock(wraps=p._calculate)
    monkeypatch.setattr(p, "_calculate", calls)
    fresh, hit = tmp_path / "fresh", tmp_path / "hit"
    fresh.mkdir()
    hit.mkdir()
    p.cached_phases(fresh, x, cache_dir=tmp_path)
    p.cached_phases(hit, dict(reversed(list(x.items()))), cache_dir=tmp_path)
    calls.assert_called_once()
    data = (fresh / "Cu.phs").read_bytes()
    assert data == (hit / "Cu.phs").read_bytes()
    assert hashlib.sha256(data).hexdigest() == "ee3481581545e00d879bdeff9743493e289f75b51cca1fd81567c4e5add54610"
    assert p.verify_record(fresh, x) == p.verify_record(hit)
    energies, phases = read_cleed((hit / "Cu.phs").read_text())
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
        file.mkdir()
        p.cached_phases(file, values, cache_dir=tmp_path)
        p.verify_record(file, values)
        c = values["speed_of_light"]
        atom = ps.free_atom(29, model="local", speed_of_light=c)
        solid = ps.crystal(
            [atom.atom()],
            x["cell"],
            [ps.Site([0.0, 0.0, 0.0], 0, 1.27)],
            length_unit="angstrom",
            exchange=2 / 3,
            points=values["points"],
            constant=values["constant"],
        )
        e = solid.energies_hartree(x["energies"], energy_unit="ev") if i == 1 else np.array(x["energies"]) / p.core.EV
        ref = ps.phases(solid.potential(0), e, 5, energy_unit="hartree", speed_of_light=c).mean_rad
        np.testing.assert_array_equal(np.loadtxt(file / "Cu.phs")[:, 1:], ref)
        if i:
            assert not np.array_equal(ref, base)
        else:
            base = ref
    assert len(p.cache_entries(tmp_path)) == 5


@pytest.mark.parametrize("first_import", [True, False])
def test_real_import(tmp_path, first_import):
    from test_atom_density import stored

    x = settings()
    x["atoms"] = {"H": dict(Z=1, model="local", density=None)}
    x["sites"][0].update(atom="H", file="H.phs")
    y = dict(x, atoms={"H": dict(Z=1, model="imported", density=stored())})
    if first_import:
        x, y = y, x
    a, b = tmp_path / "a", tmp_path / "b"
    (tmp_path / "fresh").mkdir()
    for path, values in [(a, x), (b, y)]:
        path.mkdir()
        p.cached_phases(path, values, cache_dir=tmp_path)
        p.cached_phases(tmp_path / "fresh", values)
        assert (path / "H.phs").read_bytes() == (tmp_path / "fresh" / "H.phs").read_bytes()
    assert len(p.cache_entries(tmp_path)) == 2
    assert (a / "H.phs").read_bytes() != (b / "H.phs").read_bytes()


def test_undeclared_output(tmp_path, solver):
    foreign = tmp_path / "Cu.phs"
    foreign.write_bytes(b"user")
    with pytest.raises(ValueError, match="overwrite=True"):
        p.cached_phases(tmp_path, settings())
    with pytest.raises(ValueError, match="boolean"):
        p.cached_phases(tmp_path, settings(), overwrite="no")
    assert foreign.read_bytes() == b"user"
    solver.assert_not_called()
    p.cached_phases(tmp_path, settings(), overwrite=True)
    assert foreign.read_bytes() == b"phase"


def test_no_hard_links(tmp_path, solver, monkeypatch):
    def unsupported(*args):
        solver.assert_not_called()
        raise OSError("not supported")

    monkeypatch.setattr(p.os, "link", unsupported)
    with pytest.warns(RuntimeWarning, match="hard links.*not supported"):
        p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    solver.assert_called_once()
    assert p.verify_record(tmp_path) and not p.cache_entries(tmp_path)


def test_modes(tmp_path, solver):
    original = os.umask(0o027)
    try:
        p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    finally:
        os.umask(original)
    if os.name == "posix":
        assert {stat.S_IMODE(f.stat().st_mode) for f in tmp_path.iterdir()} == {0o640}


@pytest.mark.parametrize("change", ["version", "binary", "unverified", "removed"])
def test_replaced_core(tmp_path, solver, change, monkeypatch):
    p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    ps, _ = p.core.library()
    if change == "version":
        monkeypatch.setattr(p.core, "library", lambda: (ps, "2.1.0"))
    elif change == "removed":
        monkeypatch.setattr(ps.phaseshifts_core, "__file__", str(tmp_path / "missing.so"))
    elif change == "binary":
        original = Path.read_bytes
        binary = Path(ps.phaseshifts_core.__file__).resolve()
        monkeypatch.setattr(Path, "read_bytes", lambda file: b"updated" if file == binary else original(file))
    else:
        monkeypatch.setattr(p, "_BUILD", None)
    with pytest.raises(ValueError, match="restart Python"):
        p.cached_phases(tmp_path, settings(), cache_dir=tmp_path)
    solver.assert_called_once()


@pytest.mark.parametrize(
    ("change", "message"), [({"length_unit": "bohr"}, "lattice"), ({"points": 7}, "7 radial points")]
)
def test_warning_replay(tmp_path, change, message, monkeypatch):
    calls = Mock(wraps=p._calculate)
    monkeypatch.setattr(p, "_calculate", calls)
    for _ in range(2):
        with pytest.warns(p.core.library()[0].PhaseShiftWarning, match=message) as caught:
            r = p.cached_phases(tmp_path, dict(settings(), **change), cache_dir=tmp_path)
        assert r["warnings"] == [str(w.message) for w in caught]
        assert r == p.verify_record(tmp_path)
    calls.assert_called_once()


def test_old_key(tmp_path, solver):
    record = p.cached_phases(tmp_path, settings())
    record["key_version"] = 3
    record.pop("record_sha256")
    record["record_sha256"] = p._digest(record)
    (tmp_path / "phases.json").write_text(json.dumps(record))
    with pytest.raises(ValueError, match=r"key version 3, expected 4"):
        p.cached_phases(tmp_path, settings())
    solver.assert_called_once()


def test_name_too_long(tmp_path, solver):
    x = settings()
    x["sites"][0]["file"] = "x" * 230 + ".phs"
    with pytest.raises(OSError, match=r"too long|[x]{230}"):
        p.cached_phases(tmp_path, x)
    solver.assert_not_called()
    assert not list(tmp_path.iterdir())


def test_warning_as_error(tmp_path, monkeypatch):
    x = dict(settings(), points=400)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        with pytest.raises(p.core.library()[0].PhaseShiftWarning, match="400 radial points"):
            p.cached_phases(tmp_path, x, cache_dir=tmp_path)
        record = p.verify_record(tmp_path, x)
        assert list(p.cache_entries(tmp_path)) == [record["key"]]
        (tmp_path / "Cu.phs").unlink()
        monkeypatch.setattr(p, "_calculate", pytest.fail)
        with pytest.raises(p.core.library()[0].PhaseShiftWarning, match="400 radial points"):
            p.cached_phases(tmp_path, x, cache_dir=tmp_path)
        assert p.verify_record(tmp_path) == record
