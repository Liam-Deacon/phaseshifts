"""Compare invented PhaseOriginV2 sets and the copper example in the guide."""

import copy
import doctest
import json
from pathlib import Path

import pytest

from phaseshifts import provenance as p
from phaseshifts import record_diff


def _atom(z, density):
    return dict(
        Z=z,
        model="imported",
        density=density,
        configuration=[[1, 0, z]],
        exchange="none",
        exchange_factor=None,
        correlation="none",
        labels="declared, not checked",
    )


@pytest.fixture
def pair():
    x = dict(
        atoms={"H": _atom(1, "a" * 64), "He": _atom(2, "b" * 64)},
        sites=[
            dict(atom="H", radius=1.0, positions=[[0, 0, 0.0], [2, 2, 0]], file="H.phs"),
            dict(atom="He", radius=1.1, positions=[[0, 2, 2]], file="He.phs"),
        ],
        cell=[[4, 0, 0], [0, 4, 0], [0, 0, 4]],
        length_unit="bohr",
        energies=[50, 100],
        energy_unit="ev",
        zero="interstitial",
        constant="mean",
        format="rad",
        points=600,
        speed_of_light=137.035999177,
        probe_exchange=2 / 3,
        lmax=0,
        provider=dict(name="phaseshifts-core", version="2.0.0", sha256="c" * 64),
        backend=dict(name="core", version="2.0.0"),
        numpy_version="2.0.0",
    )
    return x, copy.deepcopy(x)


def _save(folder, x, warnings=()):
    folder.mkdir()
    identity = dict(schema="PhaseOriginV2", key_version=p.KEY_VERSION, inputs=x)
    data = {site["file"]: b"1.0 0.0\n2.0 0.1\n" for site in p._groups(x)}
    record = p._record(identity, data, dict.fromkeys(data, 0.0), list(warnings))
    p._publish(folder, record, data, overwrite=False)
    return folder


def _compare(tmp_path, a, b, warnings=()):
    return record_diff.compare_records(_save(tmp_path / "a", a), _save(tmp_path / "b", b, warnings))


def test_equal_sets_without_solver_or_cache(tmp_path, pair, monkeypatch):
    a, b = pair
    b["atoms"] = dict(reversed(list(b["atoms"].items())))
    first, second = _save(tmp_path / "a", a), _save(tmp_path / "b", b)
    (first / "unused.phasecache").write_bytes(b"leave alone")
    monkeypatch.setattr(p, "_solve", pytest.fail)
    monkeypatch.setattr(p, "_read", pytest.fail)

    def snapshot():
        return {f: f.read_bytes() for f in tmp_path.rglob("*") if f.is_file()}

    saved = snapshot()
    assert record_diff.compare_records(str(first), second) == []
    assert snapshot() == saved


@pytest.mark.parametrize(
    ("keys", "value", "expected"),
    [
        (("sites", 0, "radius"), 1.01, "sites[0].radius"),
        (("sites", 1, "file"), "second.phs", "sites[1].file"),
        (("sites", 0, "positions", 0, 2), -0.0, "sites[0].positions"),
        (("atoms", "H", "density"), "d" * 64, "atoms[0].density"),
        (("provider", "sha256"), "e" * 64, "provider.sha256"),
        (("provider", "version"), "2.0.1", "provider.version"),
        (("backend", "version"), "2.0.1", "backend.version"),
        (("numpy_version",), "2.1.0", "numpy_version"),
        (("atoms", "He", "configuration"), [[2, 0, 2]], "atoms[1].configuration"),
        (("energies", 1), 101, "energies"),
    ],
)
def test_one_change(tmp_path, pair, keys, value, expected):
    a, b = pair
    target = b
    for key in keys[:-1]:
        target = target[key]
    target[keys[-1]] = value
    assert _compare(tmp_path, a, b) == [expected]


def test_recorded_units(tmp_path, pair):
    a, b = pair
    b["energy_unit"] = "hartree"
    b["energies"] = [energy / p.core.EV for energy in a["energies"]]
    b["sites"][0]["positions"][0][0] = 0.0
    assert _compare(tmp_path, a, b) == ["energies", "energy_unit", "sites[0].positions"]


def test_reordered_sites(tmp_path, pair):
    a, b = pair
    b["sites"].reverse()
    assert _compare(tmp_path, a, b) == [
        f"sites[{i}].{field}" for i in (0, 1) for field in ("atom", "file", "positions", "radius")
    ]


def test_position_order(tmp_path, pair):
    a, b = pair
    b["sites"][0]["positions"].reverse()
    assert _compare(tmp_path, a, b) == ["sites[0].positions"]


@pytest.mark.parametrize("bulk", [False, True])
def test_file_swap_and_radius(tmp_path, pair, bulk):
    if bulk:
        for x in pair:
            sites = [dict(s, file="base" + s["file"]) for s in x["sites"]]
            x["cell"] = x["cell"][:2]
            x["bulk"] = dict(cell=x["cell"] + [[0, 0, -4]], sites=sites, repeats=2)
    a, b = pair
    first, second = b.get("bulk", b)["sites"]
    first["file"], second["file"] = second["file"], first["file"]
    first["radius"] = 1.1
    prefix = "bulk." if bulk else ""
    assert _compare(tmp_path, a, b) == [prefix + key for key in ("sites[0].file", "sites[0].radius", "sites[1].file")]


def test_site_assignment(tmp_path, pair):
    a, b = pair
    for x in pair:
        x["sites"].append(dict(x["sites"][0], file="third.phs", positions=[[1, 3, 2]]))
    b["sites"][0]["atom"] = "He"
    assert _compare(tmp_path, a, b) == ["sites[0].atom"]


def test_private_text_and_arrays(tmp_path, pair, capsys):
    a, b = pair
    b["atoms"]["private/path"] = b["atoms"].pop("He")
    b["sites"][1].update(atom="private/path", file="sensitive.phs")
    b["cell"][2][2] = 4.3251
    b["atoms"]["H"]["exchange"] = "private/model"
    changes = _compare(tmp_path, a, b, ["warning from private/folder"])
    assert changes == [
        "atoms[0].exchange",
        "atoms[1]",
        "atoms[2]",
        "cell",
        "sites[1].atom",
        "sites[1].file",
        "warnings",
    ]
    assert capsys.readouterr() == ("", "")


def test_changed_warning_only(tmp_path, pair):
    left = _save(tmp_path / "a", pair[0], ["one"])
    right = _save(tmp_path / "b", pair[1], ["two"])
    assert record_diff.compare_records(left, right) == ["warnings"]


@pytest.mark.parametrize(
    ("path", "value"),
    [
        ("foreign", True),
        ("warnings", "private"),
        ("warnings", [1]),
        ("inputs.future_scattering_option", "private"),
        ("inputs.sites.0", "private"),
        ("inputs.sites.0.positions", {"private": 1}),
        ("inputs.sites.0.radius", True),
        ("inputs.sites.1.file", "other.phs"),
        ("inputs.atoms.H.extra", 1),
        ("inputs.atoms.H.Z", True),
        ("inputs.atoms.H.Z", 1.0),
        ("inputs.atoms.H.model", "foreign"),
        ("inputs.atoms.H.labels", "foreign"),
        ("inputs.atoms.H.density", "private"),
        ("inputs.atoms.H.configuration", [[1, 0, True]]),
        ("inputs.atoms.H.configuration", [[1, 0, 2]]),
        ("inputs.atoms.H.configuration", [[1, 0, 0.5], [2, 0, 0.5]]),
        ("inputs.atoms.H.exchange", []),
        ("inputs.atoms.H.exchange_factor", False),
        ("inputs.provider.sha256", "private"),
        ("inputs.provider.version", 1),
        ("inputs.backend.extra", True),
        ("inputs.backend.name", "private"),
        ("inputs.backend.version", None),
        ("inputs.numpy_version", None),
        ("files.0.extra", "private"),
        ("files.0.Z", True),
        ("files.0.sites", [0, True]),
        ("files.0.radius", 1),
        ("files.0.atom", "He"),
        ("files.0.max_difference_rad", -1.0),
        ("files.0.max_difference_rad", 0),
        ("files.0.max_difference_rad", "private"),
        ("files.1.sites", [3]),
    ],
)
def test_foreign_record_with_valid_checksums(tmp_path, pair, path, value):
    left, right = (_save(tmp_path / name, x) for name, x in zip(("a", "b"), pair))
    record = json.loads((right / "phases.json").read_bytes())
    target = record
    *parents, key = [int(k) if k.isdigit() else k for k in path.split(".")]
    for part in parents:
        target = target[part]
    target[key] = value
    _refuse(left, right, record)


@pytest.mark.parametrize("change", ["missing", "reversed", "shell_type", "wrong_model"])
def test_file_list_and_builtin_atom(tmp_path, pair, change):
    for x in pair:
        x["atoms"]["H"] = dict(
            Z=1,
            model="local",
            density=None,
            configuration=[[1, 0, 1.0]],
            exchange="Kohn-Sham",
            exchange_factor=p.core.EXCHANGE,
            correlation="VWN (NIST)",
        )
    left, right = (_save(tmp_path / name, x) for name, x in zip(("a", "b"), pair))
    assert record_diff.compare_records(left, right) == []
    record = json.loads((right / "phases.json").read_bytes())
    if change == "missing":
        record["files"].pop()
    elif change == "reversed":
        record["files"].reverse()
    elif change == "shell_type":
        record["inputs"]["atoms"]["H"]["configuration"][0][2] = 1
    else:
        record["inputs"]["atoms"]["H"]["model"] = "hartree_fock"
    _refuse(left, right, record)


def _refuse(left, right, record):
    record["key"] = p._digest({k: record[k] for k in ("schema", "key_version", "inputs")})
    del record["record_sha256"]
    record["record_sha256"] = p._digest(record)
    (right / "phases.json").write_text(json.dumps(record), encoding="utf-8")
    assert p.verify_record(right) == record
    for side, folders in (("first", (right, left)), ("second", (left, right))):
        text = rf"^Cannot verify the {side} phase set\. Check its record and files\.$"
        with pytest.raises(ValueError, match=text) as e:
            record_diff.compare_records(*folders)
        # The original error names the folder. It must not follow the new one, not even as hidden context.
        assert e.value.__cause__ is None and e.value.__context__ is None


@pytest.mark.parametrize("side", ["first", "second"])
@pytest.mark.parametrize("file", ["phases.json", "He.phs", None])
def test_damage_before_comparison(tmp_path, pair, side, file, monkeypatch):
    left = _save(tmp_path / "private1", pair[0])
    right = _save(tmp_path / "private2", pair[1])
    target = left if side == "first" else right
    if file is None:
        (target / "He.phs").rename(target / "missing")
    else:
        (target / file).write_bytes(b"damaged")
    monkeypatch.setattr(record_diff, "_changes", pytest.fail)
    with pytest.raises(ValueError, match=f"Cannot verify the {side}") as caught:
        record_diff.compare_records(left, right)
    assert "private" not in str(caught.value) and caught.value.__context__ is None


def test_copper_example(tmp_path, monkeypatch):
    pytest.importorskip("phaseshifts_core")
    monkeypatch.chdir(tmp_path)
    page = Path(__file__).resolve().parents[1] / "docs" / "density_sources.rst"
    failures, count = doctest.testfile(str(page), module_relative=False, encoding="utf-8")
    assert count > 0 and failures == 0
