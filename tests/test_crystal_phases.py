"""Check each file against phases from its own potential in the complete cell."""

import copy
import hashlib
import math
from pathlib import Path
from unittest.mock import Mock

import numpy as np
import pytest

from phaseshifts import provenance as p
from phaseshifts import utils

from test_cached_phase import settings


def local(z):
    return dict(Z=z, model="local", density=None)


def zinc_oxide():
    a, c, u = 3.25, 5.2, 0.38
    h = a * math.sqrt(3) / 2
    return dict(
        settings(),
        atoms={"Zn": local(30), "O": local(8)},
        cell=[[a, 0, 0], [-a / 2, h, 0], [0, 0, c]],
        sites=[
            dict(atom="Zn", positions=[[0, 0, 0], [a / 2, h / 3, c / 2]], radius=1.02, file="Zn.phs"),
            dict(atom="O", positions=[[0, 0, c * u], [a / 2, h / 3, c * (u + 0.5)]], radius=0.90, file="O.phs"),
        ],
    )


def nickel_oxide():
    a = 2.09
    return dict(
        settings(),
        atoms={"Ni": local(28), "O": local(8)},
        cell=[[0, a, a], [a, 0, a], [a, a, 0]],
        sites=[
            dict(atom="Ni", position=[0, 0, 0], radius=1.02, file="Ni.phs"),
            dict(atom="O", position=[a, 0, 0], radius=0.95, file="O.phs"),
        ],
    )


def direct(x, slab):
    # Use request order, including zinc before oxygen. No group reduction or writer.
    from phaseshifts.dftatom import radial_density

    ps, _ = p.core.library()
    atoms = []
    for a in x["atoms"].values():
        if a["density"] is None:
            atom = ps.free_atom(a["Z"], model="local", exchange=2 / 3, speed_of_light=x["speed_of_light"])
        else:
            atom = radial_density(a["density"])
        atoms.append(atom.atom())
    sites, files = [], []
    for s in x["sites"]:
        positions = s["positions"] if "positions" in s else [s["position"]]
        kind = list(x["atoms"]).index(s["atom"])
        for position in positions:
            sites.append(ps.Site(position, kind, s["radius"]))
            files.append(s["file"])
    crystal = ps.crystal(
        atoms,
        x["cell"],
        sites,
        length_unit=x["length_unit"],
        exchange=x["probe_exchange"],
        points=x["points"],
        constant=x["constant"],
        slab=slab,
    )
    if x["zero"] == "interstitial":
        energies = np.array(x["energies"]) * (1 / p.core.EV if x["energy_unit"] == "ev" else 1)
    else:
        energies = crystal.energies_hartree(x["energies"], energy_unit=x["energy_unit"])
    for i, name in enumerate(files):
        phases = ps.phases(
            crystal.potential(i), energies, x["lmax"], energy_unit="hartree", speed_of_light=x["speed_of_light"]
        ).mean_rad
        yield name, np.asarray(energies), phases


def compare(folder, x, slab="bulk"):
    for name, energies, phases in direct(x, slab):
        table = np.loadtxt(folder / name)
        np.testing.assert_allclose(table[:, 0], energies, rtol=0, atol=1e-14)
        assert table[:, 1:].shape == phases.shape
        diff = table[:, 1:] - phases
        assert np.max(np.abs(diff - np.rint(diff / np.pi) * np.pi)) <= 1e-12


@pytest.mark.parametrize("example", ["Cu", "ZnO", "NiO", "slab", "probe", "hartree", "bohr"])
def test_direct(tmp_path, example, monkeypatch):
    x = settings()
    if example == "ZnO":
        x = zinc_oxide()
    elif example == "NiO":
        x = nickel_oxide()
    elif example == "slab":
        x.update(cell=[[2.56, 0, 0], [0, 2.56, 0]])
    elif example == "probe":
        x.update(probe_exchange=1.0)
    elif example == "hartree":
        x.update(zero="vacuum", energy_unit="hartree", energies=[1.5, 3.5])
    elif example == "bohr":
        x.update(length_unit="bohr", cell=(np.array(x["cell"]) / p.core.BOHR).tolist())
        x["sites"][0]["radius"] /= p.core.BOHR
    ps, _ = p.core.library()
    counter = Mock(wraps=ps.crystal)
    before = copy.deepcopy(x)
    cache = tmp_path / "cache"
    hit = tmp_path / "hit"
    hit.mkdir()
    with monkeypatch.context() as patch:
        patch.setattr(ps, "crystal", counter)
        patch.setattr(ps.phaseshifts_core, "crystal", counter)
        r = p.cached_phases(tmp_path, x, cache_dir=cache)
        again = dict(x, atoms=dict(reversed(list(x["atoms"].items()))))
        assert r == p.cached_phases(hit, again, cache_dir=cache)
    counter.assert_called_once()
    assert x == before
    assert list(p.cache_entries(cache)) == [r["key"]]
    assert r == p.verify_record(tmp_path, x) == p.verify_record(hit, x)
    assert (tmp_path / "phases.json").read_bytes() == (hit / "phases.json").read_bytes()
    assert len(r["files"]) == len(x["sites"])
    for i, site in enumerate(x["sites"]):
        name = site["file"]
        data = (tmp_path / name).read_bytes()
        assert (hit / name).read_bytes() == data
        assert r["files"][i] == dict(
            atom=site["atom"],
            Z=x["atoms"][site["atom"]]["Z"],
            radius=site["radius"],
            sites=[2 * i, 2 * i + 1] if example == "ZnO" else [i],
            file=name,
            sha256=hashlib.sha256(data).hexdigest(),
        )
        atom = r["inputs"]["atoms"][site["atom"]]
        assert atom["exchange"] == "Kohn-Sham" and atom["exchange_factor"] == 2 / 3
    compare(tmp_path, x, slab="planes" if example == "slab" else "bulk")


@pytest.mark.parametrize("field", ["atom", "radius", "file"])
def test_swap(tmp_path, field):
    x = nickel_oxide()
    r = p.cached_phases(tmp_path, x, cache_dir=tmp_path)
    a, b = x["sites"]
    a[field], b[field] = b[field], a[field]
    assert p.phase_key(x) != r["key"]
    with pytest.raises(ValueError, match="inputs do not match"):
        p.verify_record(tmp_path, x)
    new = p.cached_phases(tmp_path, x, cache_dir=tmp_path)
    assert new["files"] != r["files"] and len(p.cache_entries(tmp_path)) == 2
    compare(tmp_path, x)


def test_inequivalent(tmp_path):
    x = zinc_oxide()
    original = p.phase_key(x)
    x["sites"][1]["positions"][1][2] += 0.03
    assert p.phase_key(x) != original
    with pytest.raises(ValueError, match=r"Zn.phs: sites 0 and 1 differ by [0-9.e+-]+ rad modulo pi"):
        p.cached_phases(tmp_path, x, cache_dir=tmp_path)
    assert not list(tmp_path.iterdir())
    x["sites"] = [
        dict(atom=s["atom"], position=pos, radius=s["radius"], file=f"{s['atom']}{i}.phs")
        for s in x["sites"]
        for i, pos in enumerate(s["positions"])
    ]
    p.cached_phases(tmp_path, x)
    compare(tmp_path, x)
    assert (tmp_path / "Zn0.phs").read_bytes() != (tmp_path / "Zn1.phs").read_bytes()


@pytest.mark.parametrize(
    "name",
    [
        "",
        ".",
        "..",
        "Ni.phs",
        "nI.PHS",
        "a/b",
        "../a",
        "a\\b",
        "f:a",
        "Phases.json",
        ".phases-writing",
        "f.phasecache",
        "a\x00b",
        "a.",
    ],
)
def test_names(name):
    x = nickel_oxide()
    x["sites"][1]["file"] = name
    with pytest.raises(ValueError, match="file name"):
        p.phase_key(x)


@pytest.mark.parametrize(
    ("field", "reason"),
    [
        ("occupancy", "occupancy"),
        ("charge", "charge"),
        ("fraction", "fraction"),
        ("atom", "Missing or unused"),
        ("positions", "position"),
    ],
)
def test_site_fields(field, reason):
    x = nickel_oxide()
    x["sites"][1][field] = "Ni" if field == "atom" else 0.5
    with pytest.raises(ValueError, match=reason):
        p.phase_key(x)


def test_missing_and_swapped(tmp_path, monkeypatch):
    x = nickel_oxide()
    p.cached_phases(tmp_path, x, cache_dir=tmp_path)
    monkeypatch.setattr(p, "_calculate", pytest.fail)
    a, b = tmp_path / "Ni.phs", tmp_path / "O.phs"
    moved = tmp_path / "other"
    b.rename(moved)
    with pytest.raises(ValueError, match="Missing or moved.*O.phs"):
        p.verify_record(tmp_path)
    p.cached_phases(tmp_path, x, cache_dir=tmp_path)
    assert moved.read_bytes() == b.read_bytes()
    first, second = a.read_bytes(), b.read_bytes()
    assert first != second
    a.write_bytes(second)
    b.write_bytes(first)
    with pytest.raises(ValueError, match="swapped.*Ni.phs"):
        p.verify_record(tmp_path)
    with pytest.raises(ValueError, match="swapped.*Ni.phs"):
        p.cached_phases(tmp_path, x, cache_dir=tmp_path, overwrite=True)


@pytest.mark.parametrize("fail_at", ["O.phs", "phases.json"])
def test_rollback(tmp_path, monkeypatch, fail_at):
    x = nickel_oxide()
    cache = tmp_path / "cache"
    old = p.cached_phases(tmp_path, x)
    files = {f: f.read_bytes() for f in tmp_path.iterdir()}
    replace = utils._replace
    failed = False

    def fault(source, target):
        nonlocal failed
        if Path(target).name == fail_at and not failed:
            failed = True
            assert (tmp_path / "Ni.phs").read_bytes() != files[tmp_path / "Ni.phs"]
            raise OSError("disk full")
        replace(source, target)

    x["lmax"] += 1
    with monkeypatch.context() as patch:
        patch.setattr(utils, "_replace", fault)
        with pytest.raises(OSError, match="disk full"):
            p.cached_phases(tmp_path, x, cache_dir=cache)
    assert {f: f.read_bytes() for f in tmp_path.iterdir() if f != cache} == files
    assert p.verify_record(tmp_path) == old
    assert list(p.cache_entries(cache)) == [p.phase_key(x)]
    monkeypatch.setattr(p, "_calculate", pytest.fail)
    p.cached_phases(tmp_path, x, cache_dir=cache)
    assert p.verify_record(tmp_path, x)["key"] != old["key"]


def test_busy(tmp_path):
    lock = tmp_path / ".phases-writing"
    lock.mkdir()
    with pytest.raises(FileExistsError, match=".phases-writing"):
        p.cached_phases(tmp_path, nickel_oxide())
    assert list(tmp_path.iterdir()) == [lock]


def imported(record, z=1):
    return dict(
        settings(),
        atoms={"H": dict(Z=z, model="imported", density=record)},
        sites=[dict(atom="H", position=[0, 0, 0], radius=1.27, file="H.phs")],
    )


def test_foreign_z():
    from test_atom_density import hydrogen

    with pytest.raises(ValueError, match="neutral density of the requested Z"):
        p.phase_key(imported(hydrogen(), 2))


@pytest.mark.parametrize(
    ("change", "reason"),
    [("ion", "neutral density"), ("sum", "wrong electron number"), ("fractional", "whole shell occupations")],
)
def test_import_occupations(change, reason):
    from test_atom_density import hydrogen, seal

    h = hydrogen()
    if change == "ion":
        # Hydrogenic He+ has one electron and the correct cusp for Z=2.
        h.update(Z=2, element="He", net_charge=1)
        h["origin"]["input"]["Z"] = 2
        h["values"] = [[(8 * np.exp(-4 * np.asarray(h["r"])) / np.pi).tolist()]]
    else:
        h["occupations"][0][2] = 0.5
    if change == "fractional":
        h["occupations"].append([2, 0, 0.5])
    origin = h["origin"]
    origin["input"]["occupations"] = h["occupations"]
    origin["input_sha256"] = p._digest(origin["input"])
    with pytest.raises(ValueError, match=reason):
        p.phase_key(imported(seal(h), h["Z"]))


def test_mixed(tmp_path):
    from test_atom_density import hydrogen

    x = nickel_oxide()
    del x["atoms"]["O"]
    x["atoms"]["H"] = dict(Z=1, model="imported", density=hydrogen())
    x["sites"][1].update(atom="H", file="H.phs")
    with pytest.warns(p.core.library()[0].PhaseShiftWarning, match="Mixed exchange"):
        record = p.cached_phases(tmp_path, x)
    h = record["inputs"]["atoms"]["H"]
    assert (h["exchange"], h["correlation"], h["labels"]) == ("none", "none", "declared, not checked")
    assert h["configuration"] == [[1, 0, 1.0]] and h["density"] == x["atoms"]["H"]["density"]["output_sha256"]
    assert record["inputs"]["atoms"]["Ni"]["exchange_factor"] == 2 / 3
    assert any("Mixed exchange" in w for w in record["warnings"])
    compare(tmp_path, x)


def test_name_set(tmp_path):
    x = nickel_oxide()
    r = p.cached_phases(tmp_path, x)
    x["sites"][0]["file"] = "other.phs"
    with pytest.raises(ValueError, match="new folder"):
        p.cached_phases(tmp_path, x, overwrite=True)
    assert p.verify_record(tmp_path) == r


def test_site_collision(tmp_path):
    x = nickel_oxide()
    a, b = tmp_path / "Ni.phs", tmp_path / "O.phs"
    a.write_text("user file")
    b.symlink_to(a)
    with pytest.raises(ValueError, match="regular output file"):
        p.cached_phases(tmp_path, x, overwrite=True)
    assert a.read_text() == "user file"
