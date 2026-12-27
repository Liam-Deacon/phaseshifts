"""Compare the recorded results of stand_in.py with the programs of Barbieri and Van Hove."""

import inspect
import os
import re

import numpy as np
import pytest

import stand_in as recorded
from phaseshifts import bvh

RE_DIR = recorded.RE_DIR


def numbers(filename, skip=0):
    """Return all numbers of a file. Numbers can have no blank between them."""
    with open(filename) as handle:
        text = "".join(line for line in handle.readlines()[skip:] if "PHASE" not in line)
    return np.array([float(x.replace("D", "E")) for x in re.findall(r"-?\d*\.\d+(?:[DE][-+]\d+)?", text)])


def run(module, folder):
    """Run all five functions for Re and return the muffin-tin zeros."""
    path = {name: os.path.join(RE_DIR, name) for name in os.listdir(RE_DIR)}
    os.mkdir(folder)
    os.chdir(folder)
    assert module.hartfock(path["atorb_Re"]) == 0
    others = ("mtz", "info")
    zeros = [module.cavpot("", 0, path["atomic_Re.i"], path["cluster_Re_bulk.i"], "bulk.d", *others)]
    names = path["atomic_Re.i"], path["cluster_Re_slab.i"], "slab.d"
    zeros.append(module.cavpot("-1.5520692", 1, *names + others))
    module.phsh_rel(path["mufftin_Re_slab.d"], "rel", "dataph", "inpdat")
    for name, nform in (("cav", 0), ("wil", 1)):  # these programs have their own format of the potential
        with open(path["cluster_Re_slab.i"]) as handle:
            text = handle.read()
        with open("cluster.i", "w") as handle:
            handle.write("\n   {}\n".format(nform).join(text.rsplit("\n   2\n", 1)))
        module.cavpot("-1.5520692", 1, path["atomic_Re.i"], "cluster.i", name + ".d", *others)
        getattr(module, "phsh_" + name)(name + ".d", name, "dataph", "zph")
    return zeros


def test_stand_in_gives_the_recorded_files(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert run(recorded, str(tmp_path / "a")) == [recorded.BULK_ZERO, recorded.SLAB_ZERO]
    for name, original in (
        ("at_Re.i", "at_Re.i"),
        ("slab.d", "mufftin_Re_slab.d"),
        ("rel", "phasout_Re_rel"),
        ("cav", "phasout_Re_cav"),
        ("wil", "phasout_Re_wil"),
    ):
        skip = 2 if name in ("at_Re.i", "wil") else 1
        np.testing.assert_allclose(numbers(name, skip), numbers(os.path.join(RE_DIR, original), skip), atol=1e-10)


@pytest.mark.parametrize("name", recorded.FUNCTIONS)
def test_stand_in_has_the_same_arguments(name):
    real, stand_in = [inspect.signature(getattr(module, name)) for module in (bvh, recorded)]
    found, expected = [
        [(key, value.default) for key, value in signature.parameters.items() if not key.startswith("_")]
        for signature in (real, stand_in)
    ]
    assert found == expected


@pytest.mark.needs_programs
def test_programs_give_the_recorded_results(tmp_path, monkeypatch):
    """
    The same types, energies and formats, and the same numbers within the rounding of the files.

    Only the recorded potential is from another calculation, which differs by up to 0.24 Ry near the muffin-tin radius.
    The recorded phases of phsh2rel are for a sphere which ends at the last point of the mesh, 0.2 % from its radius.
    """
    monkeypatch.chdir(tmp_path)
    expected = run(recorded, str(tmp_path / "recorded"))
    assert run(bvh, str(tmp_path / "programs")) == pytest.approx(expected, abs=5e-4)
    for name, tolerance in (("at_Re.i", 2e-5), ("slab.d", 0.24), ("rel", 3e-3), ("cav", 2e-3), ("wil", 2e-3)):
        skip = 2 if name in ("at_Re.i", "wil") else 0
        found, wanted = numbers(name, skip), numbers(os.path.join(str(tmp_path), "recorded", name), skip)
        assert found.shape == wanted.shape, name
        difference = abs(found - wanted) / np.maximum(1, abs(wanted) if name in ("at_Re.i", "slab.d") else 1)
        if name in ("rel", "cav", "wil"):  # without multiples of pi
            difference = np.minimum(difference, abs(difference - np.pi))
        assert difference.max() < tolerance, name
