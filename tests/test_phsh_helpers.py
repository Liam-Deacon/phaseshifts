import json
import os
import re
from pathlib import Path
from random import Random
from types import SimpleNamespace

import pytest

from phaseshifts import model
import phaseshifts.phsh as phsh
from phaseshifts.backends import get_backend


def test_wrapper_copy_files(tmp_path):
    src = tmp_path / "source.phs"
    src.write_text("data")
    dest = tmp_path / "dest"

    phsh.Wrapper._copy_files([str(src)], str(dest), verbose=True)

    assert (dest / "source.phs").read_text() == "data"


def test_generate_atomic_orbitals_requires_inputs():
    with pytest.raises(phsh.CLIError):
        phsh._generate_atomic_orbitals(None, "slab")


@pytest.mark.usefixtures("programs")
def test_generate_atomic_orbitals_collects_elements(monkeypatch, tmp_path):
    bulk_file = tmp_path / "bulk.bul"
    slab_file = tmp_path / "slab.inp"
    bulk_file.write_text("bulk")
    slab_file.write_text("slab")

    bulk_model = SimpleNamespace(atoms=[model.Atom("Ni")])
    slab_model = SimpleNamespace(atoms=[model.Atom("Ni"), model.Atom("Cu")])
    bulk_path = str(bulk_file)

    def fake_import(path, verbose=False, bulk=None, bulk_file=None, slab_file=None):
        assert bulk == (path == bulk_path)
        assert bulk or bulk_file == bulk_path
        return bulk_model if bulk else slab_model

    monkeypatch.setattr(phsh.Converter, "import_CLEED", fake_import)

    calls = []

    def fake_calc(element, output_dir, **kwargs):
        calls.append(element)
        output_path = Path(output_dir) / ("at_%s.i" % element)
        output_path.write_text("data")
        return str(output_path)

    monkeypatch.setattr(phsh.atorb.Atorb, "calculate_Q_density", staticmethod(fake_calc))

    result = phsh._generate_atomic_orbitals(str(bulk_file), str(slab_file), tmp_dir=str(tmp_path))

    assert set(result.keys()) == {"Ni", "Cu"}
    assert sorted(calls) == ["Cu", "Ni"]
    assert all(os.path.isfile(path) for path in result.values())


def test_main_package_maps_backend(monkeypatch, tmp_path):
    bulk_file = tmp_path / "bulk.bul"
    slab_file = tmp_path / "slab.inp"
    bulk_file.write_text("bulk")
    slab_file.write_text("slab")

    seen = {}

    class DummyBackend:
        name = "eeasisss"

    def fake_get_backend(name):
        # Backend registry maps package names (e.g., "rundgren" -> "eeasisss").
        seen["name"] = name
        return DummyBackend()

    monkeypatch.setattr(phsh._backend_registry, "get_backend", fake_get_backend)
    monkeypatch.setattr(phsh, "_generate_atomic_orbitals", lambda *args, **kwargs: {"Ni": "at_Ni.i"})
    monkeypatch.setattr(
        phsh.sys,
        "argv",
        [
            "phsh.py",
            "--atorbs-only",
            "--package",
            "rundgren",
            "--bulk",
            str(bulk_file),
            "--slab",
            str(slab_file),
        ],
    )

    result = phsh.main()

    assert result == 0
    assert seen["name"] == "eeasisss"


def test_apply_energy_range_changes_every_atom_type(tmp_path):
    """Only the first atom type got the energy range, the others kept 20 to 300 eV."""
    source = Path(__file__).parent / "Re0001" / "mufftin_Re_slab.d"
    mufftin_file = tmp_path / "mufftin.d"
    mufftin_file.write_text(source.read_text())

    assert phsh.Wrapper._apply_energy_range(str(mufftin_file), (30.0, 500.0, 4.0))

    lines, source_lines = mufftin_file.read_text().splitlines(), source.read_text().splitlines()
    changed = [index for index in range(len(lines)) if lines[index] != source_lines[index]]
    assert changed == [1, 69]
    assert [lines[index].split() for index in changed] == [["30.0000", "4.0000", "500.0000", "12", "0.0000"]] * 2


def test_too_many_energies_are_an_error(tmp_path, monkeypatch, capsys):
    """phsh_rel calculated only the first 250 energies, without a message and with the full number in the header."""
    source = Path(__file__).parent / "Re0001" / "mufftin_Re_slab.d"
    mufftin_file = tmp_path / "mufftin.d"
    mufftin_file.write_text(source.read_text())

    assert phsh.Wrapper._apply_energy_range(str(mufftin_file), (20.0, 518.0, 2.0))  # 250 energies
    accepted = mufftin_file.read_text()
    with pytest.raises(ValueError, match="has 251 energies, the maximum is 250"):
        phsh.Wrapper._apply_energy_range(str(mufftin_file), (20.0, 520.0, 2.0))
    assert mufftin_file.read_text() == accepted

    monkeypatch.setattr(
        phsh.sys, "argv", ["phsh.py", "--backend", "bvh", "-b", "bulk.bul", "-s", "slab.inp", "-r", "20", "600", "1"]
    )
    assert phsh.main() == 2
    assert "has 581 energies, the maximum is 250" in capsys.readouterr().err


@pytest.mark.parametrize("lmax, accepted", [("12", True), ("13", False), ("18", False)])
def test_main_refuses_a_higher_l_than_the_programs_calculate(monkeypatch, capsys, lmax, accepted):
    """13 to 18 were accepted, but the calculation ended with an IndexError after all other steps."""
    calls = []
    monkeypatch.setattr(phsh.Wrapper, "autogen_from_input", lambda *args, **kwargs: calls.append(kwargs["lmax"]) or [])
    monkeypatch.setattr(
        phsh.sys, "argv", ["phsh.py", "--backend", "bvh", "-b", "bulk.bul", "-s", "slab.inp", "-g", "-l", lmax]
    )

    phsh.main()

    assert calls == ([int(lmax)] if accepted else [])
    assert ("lmax is not between 1 and 12" in capsys.readouterr().err) is not accepted


@pytest.mark.parametrize(
    "energies, accepted",
    [
        (["20", "600"], True),
        (["20", "20", "5"], True),
        (["20", "600", "0"], False),
        (["20", "20.005", "0.001"], False),  # some energies are equal in the phase files
        (["20", "20.03", "0.003"], True),
        (["600", "20", "-5"], False),
        (["600", "20", "5"], False),
        (["20", "600", "-5"], False),
        (["0", "600", "5"], False),
        (["-10", "600", "5"], False),
        (["20", "nan", "5"], False),
        (["20", "600", "inf"], False),
    ],
)
def test_main_refuses_impossible_energy_ranges(monkeypatch, capsys, energies, accepted):
    """A step of zero gave 61 energies from -0.5 to 1 eV, and the phases are not defined up to 0 eV."""
    calls = []
    monkeypatch.setattr(phsh.Wrapper, "autogen_from_input", lambda *args, **kwargs: calls.append(kwargs["range"]) or [])
    monkeypatch.setattr(
        phsh.sys, "argv", ["phsh.py", "--backend", "bvh", "-b", "bulk.bul", "-s", "slab.inp", "-g", "-r"] + energies
    )

    result = phsh.main()

    assert len(calls) == (1 if accepted else 0)
    assert result == (None if accepted else 2)
    assert ("is not possible" in capsys.readouterr().err) is not accepted


@pytest.mark.parametrize(
    "energies, potential, options, expected",
    [
        ({"initial": 70, "final": 498, "step": 4}, [8.0, 4.0], [], [70.0, 510.0, 4.0]),
        ({"initial": 70, "final": 498, "step": 4}, [-8.0, 4.0], [], [70.0, 510.0, 4.0]),  # the same in CLEED
        ({"initial": 70, "final": 498, "step": 4}, None, [], [70.0, 510.0, 4.0]),  # the default is 8 eV
        ({"initial": 70, "final": 498, "step": 4}, [7.0, 4.0], [], [70.0, 506.0, 4.0]),
        ({"initial": 70, "final": 498, "step": 4}, [0.0, 4.0], [], [66.0, 498.0, 4.0]),
        ({"initial": 3, "final": 498, "step": 4}, [0.0, 4.0], [], [2.9999, 498.9999, 4.0]),  # not below 0 eV
        ({"initial": 3, "final": 11, "step": 4}, [0.0, 4.0], [], [2.9999, 10.9999, 4.0]),  # 3 eV is written as 3.0013
        ({"initial": 3, "final": 20, "step": 3}, [0.0, 4.0], [], [2.9999, 20.9999, 3.0]),
        ({"initial": 21, "final": 511, "step": 2}, [8.0, 4.0], [], [21.0, 519.0, 2.0]),  # 250 energies are enough
        ({"initial": 21, "final": 513, "step": 2}, [8.0, 4.0], [], [28.999, 522.999, 2.0]),  # were 252
        ({"initial": 23, "final": 47.9, "step": 0.1}, [0.0, 4.0], [], [22.9992, 47.8992, 0.1]),  # were 251
        ({"initial": 20, "final": 20, "step": 10}, [0.0, 4.0], [], [10.0, 30.0, 10.0]),  # it was only one energy
        ({"initial": 70, "final": 498}, [8.0, 4.0], [], [70.0, 510.0, 5.0]),
        ({"initial": 600}, None, [], [600.0, 610.0, 5.0]),  # it was only one energy
        ({"initial": 20, "final": 300, "step": 4.0 / 3}, [8.0, 4.0], [], [20.0, 309.3261, 1.3333]),  # was 307.9928
        ({"initial": 70, "final": 498, "step": 4}, [8.0, 4.0], ["-r", "30", "60", "10"], [30.0, 60.0, 10.0]),
        (None, [8.0, 4.0], [], [20.0, 600.0, 5.0]),
    ],
)
def test_main_uses_the_energy_range_of_a_structured_input(
    tmp_path, monkeypatch, energies, potential, options, expected
):
    """The energy range of the file was ignored."""
    ranges = []
    data = {
        "unit_cell": {"a1": [2.5, 0.0, 0.0], "a2": [0.0, 2.5, 0.0], "a3": [0.0, 0.0, -4.0]},
        "overlayers": [{"phase_file": "Ni", "position": [0.0, 0.0, 4.0]}],
        "bulk_layers": [{"phase_file": "Ni", "position": [0.0, 0.0, 0.0]}],
    }
    if potential:
        data["optical_potential"] = potential
    if energies:
        data["energy_range"] = energies
    (tmp_path / "structure.json").write_text(json.dumps(data))
    monkeypatch.setattr(
        phsh.Wrapper, "autogen_from_input", lambda *args, **kwargs: ranges.append(kwargs["range"]) or []
    )
    monkeypatch.setattr(
        phsh.sys,
        "argv",
        ["phsh.py", "--backend", "bvh", "-i", str(tmp_path / "structure.json"), "-t", str(tmp_path), "-g"] + options,
    )

    phsh.main()

    assert len(ranges) == 1
    if energies and not options:  # all energies of the LEED calculation are between those of the phase file
        written = [round(energy / phsh.HARTREE, 4) * phsh.HARTREE for energy in ranges[0][:2]]
        shift = abs(potential[0]) if potential else 8.0
        lowest, highest = energies["initial"], energies.get("final", 600)
        assert written[0] <= lowest + shift and highest + shift <= written[1]
    assert [float(energy) for energy in ranges[0]] == pytest.approx(expected, abs=1e-9)


def test_energy_range_of_a_structured_input_is_found_if_there_is_one():
    """Compare with a search over the starts with four decimals, for ranges near the largest number of energies."""
    random = Random(1)

    def written(energy):
        """The energy in units of 0.0001 Hartree in the phase file. energy is in units of 0.0001 eV."""
        return (200 * energy + 2721) // 5442

    possible = 0
    for _ in range(4000):
        step = random.choice([0.05, 0.1, 0.25, 1.0, 2.0, 5.0, round(random.uniform(0.01, 6.0), 4)])
        initial = random.choice([random.randint(1, 60), round(random.uniform(0.1, 60.0), 3)])
        final = initial + step * random.choice([random.randint(245, 250), random.uniform(245.0, 250.0)])
        shift = random.choice([0.0, 4.0, 8.0, random.uniform(0.0, 20.0)])
        lowest, highest = (initial + shift) / 27.2114, (final + shift) / 27.21

        width = int(round(step * 1e4))
        near = int((initial + shift) * 1e4)
        end = next(e for e in range(int((final + shift) * 1e4) - 40, 10**8) if written(e) / 1e4 >= highest)
        # each earlier start needs at least as many energies
        starts = [s for s in range(max(1, near - 200), near + 40) if written(s) / 1e4 <= lowest]
        exists = any((end - s + width - 1) // width + 1 <= 250 for s in starts)

        energy_range = phsh._phase_shift_range(
            {"initial": initial, "final": final, "step": step}, [shift, 4.0], (20.0, 600.0, 5.0)
        )
        try:
            phsh.Wrapper._check_energy_range(energy_range)
        except ValueError:
            assert not exists, (initial, final, step, shift)
            continue
        possible += 1
        first, last = [int(round(energy * 1e4)) for energy in energy_range[:2]]
        assert exists
        assert written(first) / 1e4 <= lowest and written(last) / 1e4 >= highest
    assert 1000 < possible < 3500


@pytest.mark.parametrize(
    "limit, options, expected", [(4, [], 4), (4, ["-l", "9"], 9), (4, ["-l", "10"], 10), (None, [], 10)]
)
def test_main_uses_the_highest_l_of_the_command_line(tmp_path, monkeypatch, limit, options, expected):
    """--lmax 10 was ignored if the structured input had another value, because 10 is also the default."""
    limits = []
    data = {
        "unit_cell": {"a1": [2.5, 0.0, 0.0], "a2": [0.0, 2.5, 0.0], "a3": [0.0, 0.0, -4.0]},
        "bulk_layers": [{"phase_file": "Ni", "position": [0.0, 0.0, 0.0]}],
        "overlayers": [],
    }
    if limit:
        data["maximum_angular_momentum"] = limit
    (tmp_path / "structure.json").write_text(json.dumps(data))
    monkeypatch.setattr(phsh.Wrapper, "autogen_from_input", lambda *args, **kwargs: limits.append(kwargs["lmax"]) or [])
    monkeypatch.setattr(
        phsh.sys,
        "argv",
        ["phsh.py", "--backend", "bvh", "-i", str(tmp_path / "structure.json"), "-t", str(tmp_path), "-g"] + options,
    )

    phsh.main()

    assert limits == [expected]


@pytest.mark.parametrize("filename", ["README.md", "docs/included/about_the_code.rst"])
def test_documented_functions_exist(filename):
    text = (Path(__file__).parent.parent / filename).read_text(encoding="utf-8")

    backends = re.findall(r"= get_backend\(\"(\w+)\"\)", text)
    names = re.findall(r"= backend\.(\w+)\(", text)

    assert backends and names
    assert [name for name in names for backend in backends if not hasattr(get_backend(backend), name)] == []


def test_atom_types_keep_the_order_of_the_model():
    """The order of a set changes from run to run, so elements could get the charge density of another one."""
    symbols = ["Ni", "Cu", "O", "Re", "C", "Fe", "Pd", "Ti"]
    atoms = [model.Atom(symbol, tag=symbol + "_BVH") for symbol in symbols]
    unitcell = model.Unitcell(1, 2, [[1, 0, 0], [0, 1, 0], [0, 0, 1]])
    mtz_model = model.MTZ_model(unitcell, atoms=atoms + atoms[::-1])

    files = phsh.Wrapper._collect_atomic_files(mtz_model, {symbol: "at_%s.i" % symbol for symbol in symbols})

    assert files == ["at_%s.i" % symbol for symbol in symbols]


def test_energies_of_the_smallest_step_are_different_in_the_phase_files():
    """CLEED divides by the difference of two energies."""
    energies = [20.0 + 0.003 * i for i in range(phsh.MAX_ENERGIES)]

    assert len(set("%7.4f" % (energy / phsh.HARTREE) for energy in energies)) == len(energies)
