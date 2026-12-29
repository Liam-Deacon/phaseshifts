"""Import isolated all-electron densities. The dftatom driver is optional."""

import copy
import hashlib
import math
import re
from pathlib import Path
from typing import NamedTuple

import numpy as np

from phaseshifts.core import BOHR, library
from phaseshifts.elements import ELEMENTS
from phaseshifts.provenance import _digest

_LIMIT = 1e-7  # electrons
_ATOM = dict(
    schema="RadialV1",
    kind="atom_density",
    scope="atom",
    spin="summed",
    parts="AE_total",
    core="relaxed",
    relativity={"core": "none", "valence": "none"},
    soc=False,
    nucleus="point",
    zero="NA",
    corrections=[],
)


class Density(NamedTuple):
    """Validated radii in bohr, number density in electrons/bohr³ and integrated electrons."""

    r_bohr: np.ndarray
    density_per_bohr3: np.ndarray
    protons: int
    electrons: float
    converted_count: float

    def atom(self):
        """Pass the number density in electrons/bohr³ to phaseshifts_core.Atom."""
        core, _ = library()
        return core.Atom(self.r_bohr, self.density_per_bohr3, self.protons, self.electrons, length_unit="bohr")


def _integral(r, y):
    """Integrate electrons per length over a nonuniform grid, before any normalisation."""
    # On each interval interpolate through six neighbours. Scale that interval to
    # [0, 1] and choose weights that integrate each monomial up to degree five.
    width = np.diff(r)
    first = np.clip(np.arange(len(width)) - 2, 0, len(r) - 6)
    indices = first[:, None] + np.arange(6)
    x = (r[indices] - r[:-1, None]) / width[:, None]
    powers = x[:, None, :] ** np.arange(6)[:, None]
    moments = np.broadcast_to(1 / np.arange(1, 7), x.shape)
    weights = np.linalg.solve(powers, moments[..., None])[..., 0]
    return float(np.sum(width * np.sum(weights * y[indices], axis=1)))


def _count(r, distribution, electrons):
    count = _integral(r, distribution)
    coarse = np.arange(0, len(r), 2)
    if coarse[-1] != len(r) - 1:
        coarse = np.append(coarse, len(r) - 1)
    if len(coarse) < 6 or not abs(_integral(r[coarse], distribution[coarse]) - count) < _LIMIT * electrons:
        raise ValueError("The electron integral is unresolved on this radial grid.")
    outer = max(0, np.searchsorted(r, 0.8 * r[-1]) - 1)
    if len(r) - outer < 6 or not abs(_integral(r[outer:], distribution[outer:])) < _LIMIT:
        raise ValueError("The density tail is too large or unresolved.")
    return count


def _check_driver(record, origin):
    request = origin["input"]
    model = (origin["functional"], record["exchange"], record["exchange_factor"], record["correlation"])
    if model != ("lda", "Kohn-Sham", 2 / 3, "VWN (NIST)"):
        raise ValueError("Expected dftatom nonrelativistic Kohn-Sham exchange (2/3) and NIST VWN.")
    if record["form"] != "n" or record["length_unit"] != "bohr":
        raise ValueError("The dftatom driver supplies n in electrons/bohr^3.")
    if type(request["Z"]) is not int or request["mode"] != "lda" or record["net_charge"] != 0:
        raise ValueError("Expected the requested neutral dftatom atom.")
    if type(request["intervals"]) is not int or len(record["r"]) != request["intervals"] + 1:
        raise ValueError("The density grid differs from the requested interval count.")
    if request["executable_sha256"] != origin["executable_sha256"]:
        raise ValueError("The dftatom executable SHA-256 differs from the request.")
    for name in ("raw_sha256", "executable_sha256"):
        if not re.fullmatch("[0-9a-f]{64}", origin[name]):
            raise ValueError("Missing dftatom SHA-256 for " + name)
    if abs(origin["electrons_dftatom"] - record["Z"]) >= _LIMIT:
        raise ValueError("Wrong dftatom electron count.")


def _check_origin(record):
    origin = record["origin"]
    for name in ("program", "version", "revision", "functional"):
        if not isinstance(origin[name], str) or not origin[name].strip():
            raise ValueError("Missing provider " + name)
    if _digest(origin["input"]) != origin["input_sha256"]:
        raise ValueError("RadialV1 input SHA-256 mismatch.")
    if _digest({k: v for k, v in record.items() if k != "output_sha256"}) != record["output_sha256"]:
        raise ValueError("RadialV1 output SHA-256 mismatch.")
    convergence = origin["convergence"]
    if convergence["converged"] is not True or not convergence["evidence"].strip():
        raise ValueError("Missing convergence evidence.")
    if origin["form"] != record["form"]:
        raise ValueError("The original density form differs from the samples.")
    if origin["program"].strip().casefold() == "dftatom":
        _check_driver(record, origin)
        names = ("Z", "occupations")
    else:
        names = ("Z", "occupations", "exchange", "correlation", "length_unit", "form")
    for name in names:
        if origin["input"][name] != record[name]:
            raise ValueError("Provider input differs from the record: " + name)


def _identity(record):
    for name, value in _ATOM.items():
        if type(record[name]) is not type(value) or record[name] != value:
            raise ValueError("Unsupported RadialV1 " + name)
    for name in ("exchange", "correlation"):
        if not record[name].strip() or record[name].strip().lower() == "lda":
            raise ValueError("Specify the exact " + name + " model.")
    z, electrons = record["Z"], record["electrons"]
    if type(z) is not int or z not in ELEMENTS or record["element"] != ELEMENTS[z].symbol:
        raise ValueError("Inconsistent element and atomic number.")
    charge = record["net_charge"]
    if type(electrons) not in (int, float) or type(charge) not in (int, float):
        raise ValueError("Expected numbers for electrons and net_charge.")
    if electrons <= 0 or abs(z - charge - electrons) >= _LIMIT:
        raise ValueError("Wrong electron number for this charge.")
    shells = {}
    for n, l, population in record["occupations"]:
        if type(n) is not int or type(l) is not int or not 0 <= l < n:
            raise ValueError("Invalid shell quantum numbers.")
        if type(population) not in (int, float) or not 0 < population <= 4 * l + 2:
            raise ValueError("Invalid shell occupation.")
        if (n, l) in shells:
            raise ValueError("Repeated shell.")
        shells[n, l] = population
    if abs(sum(shells.values()) - electrons) >= _LIMIT:
        raise ValueError("The occupations give the wrong electron number.")
    return z, electrons


def _convert(record):
    z, electrons = _identity(record)
    unit, form = record["length_unit"], record["form"]
    if unit not in ("bohr", "angstrom") or form not in ("n", "D"):
        raise ValueError("Expected bohr or angstrom and density form n or D, never integrated charge.")
    expected = "electrons/" + unit + ("^3" if form == "n" else "")
    if record["value_unit"] != expected:
        raise ValueError("Expected " + expected)
    length = 1.0 if unit == "bohr" else 1.0 / BOHR
    r, values = np.asarray(record["r"]), np.asarray(record["values"])
    if r.ndim != 1 or r.size < 7 or values.shape != (1, 1, r.size):
        raise ValueError("Expected at least seven radii and values of shape (1, 1, radii).")
    if r.dtype.kind not in "iuf" or values.dtype.kind not in "iuf":
        raise ValueError("Expected real radii and density.")
    r, y = r.astype(float), values[0, 0].astype(float)
    if r[0] <= 0 or not (np.diff(r) > 0).all():
        raise ValueError("Expected strictly increasing positive radii.")
    if (y < 0).any():
        raise ValueError("Negative density.")
    if r[0] * length > 1e-5 or r[-1] * length < 10:
        raise ValueError("Radial range too short. Cover 1e-5 to 10 bohr and the tail.")
    weight = 4 * math.pi * r**2
    density = (y / weight if form == "D" else y) / length**3
    bohr = r * length
    converted = _count(bohr, 4 * math.pi * bohr**2 * density, electrons)
    if not abs(converted - electrons) < _LIMIT:
        raise ValueError(f"Wrong electron number: expected {electrons}, integrated {converted}.")
    _cusp(bohr, density, z)
    bohr.flags.writeable = density.flags.writeable = False
    return Density(bohr, density, z, electrons, converted)


def _cusp(r, n, z):
    """Check the log-density slope in inverse bohr for a nonrelativistic point nucleus."""
    i = np.searchsorted(r, max(0.001 / z, 2 * r[0]))
    if min(n[0], n[i]) <= 0 or abs(1 + (math.log(n[i]) - math.log(n[0])) / (2 * z * (r[i] - r[0]))) >= 0.0002:
        raise ValueError("Density cusp inconsistent with Z or the radial unit.")


def radial_density(record: dict) -> Density:
    """
    Validate an isolated atom and convert its samples to electrons per cubic bohr.

    Parameters
    ----------
    record : dict
        RadialV1 number density or radial distribution in bohr or angstrom units.

    Returns
    -------
    Density
        Radii in bohr, density, atomic number and electron counts.
    """
    try:
        _check_origin(record)
        with np.errstate(over="raise", invalid="raise", divide="raise"):
            return _convert(record)
    except (KeyError, TypeError, AttributeError, OverflowError, FloatingPointError, np.linalg.LinAlgError) as error:
        raise ValueError(f"Invalid or missing RadialV1 data: {error}") from error


def _table(raw, z, intervals):
    lines = raw.decode("ascii").splitlines()
    header = [line.split() for line in lines[:5]]
    if header[:3] != [["Z", str(z)], ["mode", "lda"], ["N", str(intervals)]]:
        raise ValueError("Unexpected dftatom atom, model or interval count.")
    if [row[0] for row in header[3:]] != ["etot_hartree", "electrons_dftatom"]:
        raise ValueError("Missing dftatom energy or electron count.")
    energy, count = (float(row[1]) for row in header[3:])
    marker = lines.index("# density: r_bohr dr_dt n_per_bohr3 v_total_hartree")
    shells = []
    for line in lines[5:marker]:
        tag, n, l, spin, population, eigenvalue = line.split()
        if tag != "level" or spin != "0" or not math.isfinite(float(eigenvalue)):
            raise ValueError("Invalid dftatom level.")
        shells.append([int(n), int(l), float(population)])
    table = np.loadtxt(lines[marker + 1 :], comments=None)
    if table.shape != (intervals + 1, 4) or not np.isfinite(table).all():
        raise ValueError("Expected N+1 finite rows of dftatom output.")
    return shells, table, energy, count


def read_dftatom(
    path: Path,
    *,
    z: int,
    intervals: int,
    occupations: list,
    version: str,
    revision: str,
    executable_sha256: str,
    raw_sha256: str,
    convergence: dict,
) -> dict:
    """
    Read a nonrelativistic atoms table in bohr, electrons per cubic bohr and Hartree.

    Parameters
    ----------
    path : pathlib.Path
        Native output file.
    z : int
        Nuclear charge in elementary charges.
    intervals : int
        Number of radial intervals.
    occupations : list
        Expected triples of principal number, angular momentum and electrons.
    version, revision : str
        Driver version and source revision.
    executable_sha256, raw_sha256 : str
        Driver and output file digests from the run log.
    convergence : dict
        Success flag and evidence of convergence.

    Returns
    -------
    dict
        Validated RadialV1 atom record.
    """
    if type(z) is not int or z not in ELEMENTS or type(intervals) is not int or intervals < 6:
        raise ValueError("Invalid atomic number or grid size.")
    raw = Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest() != raw_sha256:
        raise ValueError("The dftatom output SHA-256 does not match.")
    try:
        shells, table, energy, count = _table(raw, z, intervals)
    except (IndexError, ValueError) as error:
        raise ValueError(f"Invalid dftatom output: {error}") from error
    settings = dict(
        Z=z,
        mode="lda",
        intervals=intervals,
        executable_sha256=executable_sha256,
        occupations=[list(shell) for shell in occupations],
    )
    origin = dict(
        program="dftatom",
        version=version,
        revision=revision,
        functional="lda",
        form="n",
        input=settings,
        input_sha256=_digest(settings),
        convergence=copy.deepcopy(convergence),
        executable_sha256=executable_sha256,
        raw_sha256=raw_sha256,
        total_hartree=energy,
        electrons_dftatom=count,
    )
    record = dict(
        **copy.deepcopy(_ATOM),
        Z=z,
        element=ELEMENTS[z].symbol,
        electrons=float(z),
        net_charge=0.0,
        occupations=shells,
        exchange="Kohn-Sham",
        exchange_factor=2 / 3,
        correlation="VWN (NIST)",
        length_unit="bohr",
        form="n",
        value_unit="electrons/bohr^3",
        r=table[:, 0].tolist(),
        values=[[table[:, 2].tolist()]],
        origin=origin,
    )
    record["output_sha256"] = _digest(record)
    radial_density(record)
    return record
