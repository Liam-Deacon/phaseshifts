"""Check densities before the crystal can rescale them."""

import hashlib
import json
from pathlib import Path

import numpy as np
import pytest

from phaseshifts import dftatom as da
from phaseshifts.core import BOHR, library
from phaseshifts.provenance import _digest


def seal(record):
    record.pop("output_sha256", None)
    record["output_sha256"] = _digest(record)
    return record


def hydrogen(form="n", unit="bohr", power=None, end=40, size=4097):
    r = np.geomspace(1e-6, end, size)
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
        assert abs(atom.converted_count - 1) < 1e-10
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
    if field in ("exchange", "correlation", "form", "occupations"):
        origin = record["origin"]
        origin["input"][field] = value
        origin["input_sha256"] = _digest(origin["input"])
        if field == "form":
            origin["form"] = value
    reason = {
        "form": "integrated charge",
        "value_unit": "Expected electrons/bohr",
        "net_charge": "this charge",
        "electrons": "this charge",
        "occupations": "wrong electron number",
    }.get(field, field)
    with pytest.raises(ValueError, match=reason):
        da.radial_density(seal(record))


SAMPLE_ERRORS = {
    "negative": "Negative density",
    "reversed": "increasing",
    "repeated": "increasing",
    "zero": "positive radii",
    "short": "Radial range",
    "late": "Radial range",
    "unequal": "shape",
    "tail": "density tail",
    "wrong count": "Wrong electron number",
    "swap": "increasing",
    "coarse": "integral is unresolved",
    "spike": "cusp",
    "Gaussian": "cusp",
}


@pytest.mark.parametrize("issue", SAMPLE_ERRORS)
def test_samples(issue):
    record = hydrogen()
    r, y = record["r"], record["values"][0][0]
    if issue == "negative":
        y[9] = -1.0
    if issue == "reversed":
        r.reverse()
    if issue == "repeated":
        r[3] = r[2]
    if issue == "swap":
        r[5], r[6] = r[6], r[5]
        y[5], y[6] = y[6], y[5]
    if issue == "zero":
        r[0] = 0
    if issue == "short":
        record = hydrogen(end=9.0)
    if issue == "late":
        del r[:1000], y[:1000]
    if issue == "unequal":
        y.pop()
    if issue == "tail":
        record = hydrogen(end=11.0)
    if issue == "coarse":
        record = hydrogen(size=140)
    if issue == "wrong count":
        record["values"] = [[[value * 0.99999 for value in y]]]
    if issue == "spike":
        y[:200] = [value * 1000 for value in y[:200]]
    if issue == "Gaussian":
        y[:] = (np.exp(-(np.array(r) ** 2)) / np.pi**1.5).tolist()
    with pytest.raises(ValueError, match=SAMPLE_ERRORS[issue]):
        da.radial_density(seal(record))


@pytest.mark.parametrize("form", ["n", "D"])
def test_relabel(form):
    record = hydrogen(form)
    record["value_unit"] = "electrons/angstrom" + ("^3" if form == "n" else "")
    origin = record["origin"]
    record["length_unit"] = origin["input"]["length_unit"] = "angstrom"
    origin["input_sha256"] = _digest(origin["input"])
    with pytest.raises(ValueError, match="cusp"):
        da.radial_density(seal(record))


def stored():
    return json.loads(Path(__file__).with_name("hydrogen-lda.json").read_text(encoding="utf-8"))


def test_stored():
    density = da.radial_density(stored())
    assert abs(density.converted_count - 1) < 1e-7
    ps = pytest.importorskip("phaseshifts_core")
    assert isinstance(density.atom(), ps.Atom)


@pytest.mark.parametrize(
    "issue",
    [
        "input",
        "samples",
        "evidence",
        "failed",
        "functional",
        "form",
        "hash",
        "config",
        "intervals",
        "empty",
        "mode",
        "count",
        "executable",
        "case",
    ],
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
    if issue == "intervals":
        record["r"].pop()
    if issue == "mode":
        origin["input"]["mode"] = "rlda"
        origin["input_sha256"] = _digest(origin["input"])
    if issue == "count":
        origin["electrons_dftatom"] = 0.99999
    if issue == "executable":
        origin["executable_sha256"] = "0" * 64
    if issue == "case":
        origin["program"] = " DFTATOM "
        origin["input"].update({k: record[k] for k in ("exchange", "correlation", "length_unit", "form")})
        origin["executable_sha256"] = origin["input"]["executable_sha256"] = "none"
        origin["input_sha256"] = _digest(origin["input"])
    if issue == "empty":
        origin["convergence"]["evidence"] = " "
    if issue == "hash":
        origin["raw_sha256"] = "wrong"
    seal(record)
    if issue == "samples":
        record["r"][1] += 1e-15
    reasons = {
        "input": "input SHA",
        "samples": "output SHA",
        "evidence": "convergence",
        "failed": "convergence",
        "empty": "convergence",
        "functional": "NIST VWN",
        "form": "original density form",
        "hash": "raw_sha256",
        "config": "occupations",
        "intervals": "interval count",
        "mode": "neutral dftatom",
        "count": "dftatom electron count",
        "executable": "differs from the request",
        "case": "executable_sha256",
    }
    with pytest.raises(ValueError, match=reasons[issue]):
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
    with pytest.raises(ValueError, match="interval count"):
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
    path.write_text("\n".join(header + rows[:-1]))
    with pytest.raises(ValueError, match="SHA-256"):
        da.read_dftatom(path, **arguments)
    arguments["raw_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="N\\+1 finite rows"):
        da.read_dftatom(path, **arguments)
    header[1] = "mode rlda"
    path.write_text("\n".join(header + rows))
    arguments["raw_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match="Unexpected dftatom atom, model"):
        da.read_dftatom(path, **arguments)


@pytest.mark.parametrize("wrong", ["length", "element"])
def test_copper_cusp(wrong):
    pytest.importorskip("phaseshifts_core")
    ps, _ = library()
    z = 29 if wrong == "length" else 30
    atom = ps.free_atom(z, model="local", speed_of_light=1e6)
    unit = "angstrom" if wrong == "length" else "bohr"
    inputs = dict(
        Z=29,
        occupations=ps.configuration(29),
        exchange="Kohn-Sham",
        correlation="VWN (NIST)",
        length_unit=unit,
        form="n",
    )
    record = dict(
        da._ATOM,
        **inputs,
        element="Cu",
        electrons=29.0,
        net_charge=0.0,
        value_unit="electrons/" + unit + "^3",
        r=atom.r_bohr.tolist(),
        values=[[(atom.density_per_bohr3 * (29 / z)).tolist()]],
    )
    record["origin"] = dict(
        program="test",
        version="1",
        revision="1",
        functional="local",
        form="n",
        input=inputs,
        input_sha256=_digest(inputs),
        convergence=dict(converged=True, evidence=f"Converged in {atom.summary.iterations} steps."),
    )
    with pytest.raises(ValueError, match="cusp"):
        da.radial_density(seal(record))


@pytest.mark.parametrize(("z", "digits"), [(8, None), (29, None), (79, None), (92, None), (79, 8)])
def test_relative_thinning(z, digits):
    pytest.importorskip("phaseshifts_core")
    ps, version = library()
    step = 0.0125 if digits else 0.025
    atom = ps.free_atom(z, model="local", exchange=2 / 3, speed_of_light=1e6, step=step)
    y = atom.density_per_bohr3
    if digits:
        y = np.array([float(f"{v:.8g}") for v in y])
    inputs = dict(
        Z=z,
        occupations=ps.configuration(z),
        exchange="Kohn-Sham",
        exchange_factor=2 / 3,
        correlation="VWN (NIST)",
        length_unit="bohr",
        form="n",
    )
    record = dict(
        da._ATOM,
        **inputs,
        element=da.ELEMENTS[z].symbol,
        electrons=float(z),
        net_charge=0.0,
        value_unit="electrons/bohr^3",
        r=atom.r_bohr.tolist(),
        values=[[y.tolist()]],
    )
    inputs.update(speed_of_light=1e6, model="local", step=step, digits=digits)
    record["origin"] = dict(
        program="phaseshifts-core",
        version=version,
        revision=version,
        functional="local",
        form="n",
        input=inputs,
        input_sha256=_digest(inputs),
        convergence=dict(converged=True, evidence=f"Converged in {atom.summary.iterations} steps."),
    )
    density = da.radial_density(seal(record))
    assert abs(density.converted_count - z) < 1e-7


def test_near_cusp_error():
    record = hydrogen()
    r = np.array(record["r"])
    # A one-percent slope error confined to the first few thousandths of a bohr.
    factor = np.exp(-0.02 * np.minimum(r, 0.002) * (r < 0.003))
    record["values"] = [[(np.asarray(record["values"][0][0]) * factor).tolist()]]
    with pytest.raises(ValueError, match="cusp"):
        da.radial_density(seal(record))
