"""Check densities before the crystal can rescale them."""

import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np
import pytest

from phaseshifts import dftatom as da
from phaseshifts.core import BOHR
from phaseshifts.provenance import _digest


def seal(record):
    record.pop("output_sha256", None)
    record["output_sha256"] = _digest(record)
    return record


def hydrogen(form="n", unit="bohr", power=None):
    r = np.geomspace(1e-6, 40, 4097)
    scale = BOHR if unit == "angstrom" else 1.0
    n = np.exp(-2 * r) / np.pi / scale**3
    radius = r * scale
    if power is None:
        power = int(form == "D")
    y = n * (4 * np.pi * radius**2) ** power
    settings = {
        "Z": 1,
        "state": "1s",
        "length_unit": unit,
        "form": form,
        "occupations": [[1, 0, 1.0]],
        "exchange": "none",
        "correlation": "none",
    }
    origin = dict(
        program="analytic",
        version="1",
        revision="1s",
        form=form,
        functional="hydrogenic 1s",
        input=settings,
        input_sha256=_digest(settings),
        convergence=dict(converged=True, evidence="Exact 1s. Integral of 4 r² exp(-2r) is one."),
    )
    return seal(
        dict(
            da._ATOM,
            Z=1,
            element="H",
            electrons=1.0,
            net_charge=0.0,
            occupations=[[1, 0, 1.0]],
            exchange="none",
            correlation="none",
            form=form,
            length_unit=unit,
            origin=origin,
            r=radius.tolist(),
            value_unit="electrons/" + unit + ("^3" if form == "n" else ""),
            values=[[y.tolist()]],
        )
    )


@pytest.mark.parametrize("unit", ["bohr", "angstrom"])
def test_hydrogen(unit):
    n, d = [da.radial_density(hydrogen(form, unit)) for form in ("n", "D")]
    for atom in (n, d):
        for count in (atom.original_count, atom.converted_count):
            assert abs(count - 1) < 1e-10
    assert abs(n.converted_count / d.converted_count - 1) < 1e-10
    np.testing.assert_allclose(n.density_per_bohr3, d.density_per_bohr3, atol=0, rtol=1e-14)
    np.testing.assert_allclose(n.density_per_bohr3, np.exp(-2 * n.r_bohr) / np.pi, atol=0, rtol=5e-14)


@pytest.mark.parametrize(("form", "power"), [("D", 0), ("D", 2), ("n", 1)])
def test_wrong_weight(form, power):
    with pytest.raises(ValueError, match="electron"):
        da.radial_density(hydrogen(form, power=power))


@pytest.mark.parametrize(
    "field",
    [
        "form",
        "length_unit",
        "value_unit",
        "origin",
        "exchange",
        "correlation",
        "occupations",
        "spin",
        "core",
        "relativity",
        "nucleus",
        "parts",
    ],
)
def test_missing(field):
    record = hydrogen()
    del record[field]
    with pytest.raises(ValueError, match=field):
        da.radial_density(seal(record))


@pytest.mark.parametrize(
    ("field", "value"),
    [
        ("form", "Q"),
        ("value_unit", "electrons"),
        ("spin", "up_down"),
        ("parts", "valence_only"),
        ("parts", "pseudo"),
        ("core", "absent"),
        ("element", "Cu"),
        ("zero", "vacuum"),
        ("scope", "cell"),
        ("kind", "site_density"),
        ("net_charge", 1),
        ("electrons", 0.5),
        ("occupations", [[1, 0, 2]]),
        ("exchange", "LDA"),
        ("correlation", ""),
        ("soc", True),
    ],
)
def test_wrong_metadata(field, value):
    record = hydrogen()
    record[field] = value
    with pytest.raises(ValueError):
        da.radial_density(seal(record))


@pytest.mark.parametrize(
    "issue", ["negative", "reversed", "repeated", "zero", "short", "late", "unequal", "tail", "wrong count"]
)
def test_samples(issue):
    record = hydrogen()
    r, y = record["r"], record["values"][0][0]
    if issue == "negative":
        y[9] = -1.0
    if issue == "reversed":
        r.reverse()
    if issue == "repeated":
        r[3] = r[2]
    if issue == "zero":
        r[0] = 0
    if issue == "short":
        del r[3000:], y[3000:]
    if issue == "late":
        del r[:1000], y[:1000]
    if issue == "unequal":
        y.pop()
    if issue == "tail":
        y[-1] = 1e-6
    if issue == "wrong count":
        record["values"] = [[[value * 0.99 for value in y]]]
    with pytest.raises(ValueError):
        da.radial_density(seal(record))


def stored():
    return json.loads(Path(__file__).with_name("hydrogen-lda.json").read_text(encoding="utf-8"))


def test_stored():
    density = da.radial_density(stored())
    assert abs(density.converted_count - 1) < 1e-7
    ps = pytest.importorskip("phaseshifts_core")
    assert isinstance(density.atom(), ps.Atom)


@pytest.mark.parametrize(
    "issue", ["input", "samples", "evidence", "failed", "functional", "form", "hash", "config", "stride", "empty"]
)
def test_bad_origin(issue):
    record = stored()
    origin = record["origin"]
    if issue == "input":
        origin["input"]["intervals"] += 1
    if issue == "evidence":
        del origin["convergence"]
    if issue == "failed":
        origin["convergence"]["converged"] = False
    if issue == "functional":
        record["correlation"] = "PZ"
    if issue == "form":
        origin["form"] = "D"
    if issue == "config":
        record["occupations"] = [[2, 0, 1.0]]
    if issue == "stride":
        origin["stride"] = 1
    if issue == "empty":
        origin["convergence"]["evidence"] = " "
    if issue == "hash":
        origin["raw_sha256"] = "wrong"
    seal(record)
    if issue == "samples":
        record["r"][1] += 1e-15
    with pytest.raises(ValueError):
        da.radial_density(record)


def test_nonfinite():
    record = hydrogen()
    record["values"][0][0][3] = float("inf")
    with pytest.raises(ValueError, match="finite"):
        da.radial_density(record)


def test_driver_request_types():
    record = stored()
    origin = record["origin"]
    origin["input"]["intervals"] = float(origin["input"]["intervals"])
    origin["input_sha256"] = _digest(origin["input"])
    with pytest.raises(ValueError, match="integer"):
        da.radial_density(seal(record))


def test_raw_table(tmp_path):
    # Synthetic parser input. Only the radii and densities come from the saved table.
    record = stored()
    origin = record["origin"]
    header = [
        "Z 1",
        "mode lda",
        f"N {len(record['r']) - 1}",
        "etot_hartree " + str(origin["total_hartree"]),
        "electrons_dftatom 1",
        "level 1 0 0 1 -0.25",
        "# density: r_bohr dr_dt n_per_bohr3 v_total_hartree",
    ]
    rows = [f"{r} 1 {n} 0" for r, n in zip(record["r"], record["values"][0][0])]
    path = tmp_path / "example.dat"
    path.write_text("\n".join(header + rows))
    arguments = dict(
        z=1,
        intervals=len(rows) - 1,
        occupations=record["occupations"],
        version=origin["version"],
        revision=origin["revision"],
        executable_sha256=origin["executable_sha256"],
        raw_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
        convergence=origin["convergence"],
    )
    result = da.read_dftatom(path, **arguments)
    assert result["r"] == record["r"] and result["values"] == record["values"]
    with pytest.raises(ValueError, match="occupations"):
        da.read_dftatom(path, **dict(arguments, occupations=[[2, 0, 1]]))
    path.write_bytes(path.read_bytes()[:-30])
    with pytest.raises(ValueError, match="SHA-256"):
        da.read_dftatom(path, **arguments)
    arguments["raw_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="dftatom"):
        da.read_dftatom(path, **arguments)


def test_bad_executable(tmp_path, monkeypatch):
    record = stored()
    path = tmp_path / "unrelated"
    path.write_bytes(b"wrong")
    with pytest.raises(ValueError, match="SHA-256"):
        da.repeat_dftatom(path, record)

    def fail(args, **kwargs):
        raise subprocess.CalledProcessError(1, args)

    monkeypatch.setattr(subprocess, "run", fail)
    origin = record["origin"]
    origin["executable_sha256"] = origin["input"]["executable_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    origin["input_sha256"] = _digest(origin["input"])
    with pytest.raises(subprocess.CalledProcessError):
        da.repeat_dftatom(path, seal(record))
