"""Compare invented PhaseOriginV2 sets and the copper example in the guide."""

import copy
import doctest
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
        (("atoms", "H", "density"), "d" * 64, "atoms[0].density (aaaaaaaaaaaa -> dddddddddddd)"),
        (("provider", "sha256"), "e" * 64, "provider.sha256 (cccccccccccc -> eeeeeeeeeeee)"),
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


def test_digest_with_same_prefix(tmp_path, pair):
    a, b = pair
    digest = "a" * 63 + "f"
    b["atoms"]["H"]["density"] = digest
    assert _compare(tmp_path, a, b) == [f"atoms[0].density ({'a' * 64} -> {digest})"]


def test_reordered_sites_and_positions(tmp_path, pair):
    a, b = pair
    b["sites"][0]["positions"].reverse()
    b["sites"].reverse()
    assert _compare(tmp_path, a, b) == ["sites order", "sites[0].positions order"]


def test_file_swap(tmp_path, pair):
    a, b = pair
    first, second = b["sites"]
    first["file"], second["file"] = second["file"], first["file"]
    assert _compare(tmp_path, a, b) == ["sites[0].file", "sites[1].file"]


def test_site_assignment(tmp_path, pair):
    a, b = pair
    for x in pair:
        x["sites"].append(dict(x["sites"][0], file="third.phs", positions=[[1, 3, 2]]))
    b["sites"][0]["atom"] = "He"
    assert _compare(tmp_path, a, b) == ["sites[0].atom"]


def test_substrate(tmp_path, pair):
    for x in pair:
        groups = [dict(site, file="base" + site["file"]) for site in x["sites"]]
        x["bulk"] = dict(cell=x["cell"][:2] + [[0, 0, -4]], sites=groups, repeats=2)
        x["cell"] = x["cell"][:2]
    a, b = pair
    b["bulk"]["repeats"] += 1
    b["bulk"]["sites"][0]["radius"] += 0.1
    b["bulk"]["sites"].reverse()
    assert _compare(tmp_path, a, b) == ["bulk.repeats", "bulk.sites order", "bulk.sites[0].radius"]


def test_private_text_and_arrays(tmp_path, pair, capsys):
    a, b = pair
    b["atoms"]["private/path"] = b["atoms"].pop("He")
    b["sites"][1].update(atom="private/path", file="sensitive.phs")
    b["cell"][2][2] = 4.3251
    b["atoms"]["H"]["exchange"] = "private/model"
    changes = _compare(tmp_path, a, b, ["warning from private/folder"])
    assert changes == [
        "cell",
        "atoms[0].exchange",
        "atoms[1] removed",
        "atoms[2] added",
        "sites[1].atom",
        "sites[1].file",
        "warnings",
    ]
    assert capsys.readouterr() == ("", "")


def test_changed_warning_only(tmp_path, pair):
    left = _save(tmp_path / "a", pair[0], ["one"])
    right = _save(tmp_path / "b", pair[1], ["two"])
    assert record_diff.compare_records(left, right) == ["warnings"]


@pytest.mark.parametrize("side", ["first", "second"])
@pytest.mark.parametrize("file", ["phases.json", "He.phs"])
def test_damage_before_comparison(tmp_path, pair, side, file, monkeypatch):
    left = _save(tmp_path / "private1", pair[0])
    right = _save(tmp_path / "private2", pair[1])
    target = left if side == "first" else right
    (target / file).write_bytes(b"damaged")
    monkeypatch.setattr(record_diff, "_changes", pytest.fail)
    with pytest.raises(ValueError, match=f"Cannot verify the {side}") as caught:
        record_diff.compare_records(left, right)
    assert "private" not in str(caught.value) and caught.value.__suppress_context__


def test_copper_example(tmp_path, monkeypatch):
    pytest.importorskip("phaseshifts_core")
    monkeypatch.chdir(tmp_path)
    page = Path(__file__).resolve().parents[1] / "docs" / "density_sources.rst"
    failures, count = doctest.testfile(str(page), module_relative=False, encoding="utf-8")
    assert count > 0 and failures == 0
