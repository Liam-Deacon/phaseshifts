"""
The backend ``core``, which calculates with the library ``phaseshifts_core``.

The library has its own tests. These here are for what lies between it and the files of this package: units, signs, the
zero of the energy, the atoms below a surface, the radius of the Watson sphere, lmax, and the messages. The tests which
calculate are skipped if the library is not installed.
"""

import json
import math
import os
import re
import sys
import sysconfig
import types
import warnings
from unittest import mock

import numpy as np
import pytest

from phaseshifts import core, phsh
from phaseshifts.backends import BackendError, CoreBackend, get_backend
from phaseshifts.factories import PhaseshiftFactory
from phaseshifts.leed import Converter
from phaseshifts.model import Atom, MTZ_model, Unitcell

HARTREE = 27.21  # eV, in all phase files of this package
BULK = """\
c: Ni(111)
a1: 1.2450 -2.1564 0.0000
a2: 1.2450 2.1564 0.0000
a3: 0.0000 0.0000 -6.0990
pb: Ni_BVH 0.0000 0.0000 0.0000
pb: Ni_BVH 1.2450 -0.7188 -2.0330
pb: Ni_BVH 1.2450 0.7188 -4.0660
"""
SURFACE = """\
c: Cu on Ni(111)
a1: 1.2450 -2.1564 0.0000
a2: 1.2450 2.1564 0.0000
po: Cu_BVH 1.2450 0.7188 2.0330
"""
FCC = [(0, 0, 0), (0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)]


@pytest.fixture
def library():
    return pytest.importorskip("phaseshifts_core", reason="the library of version 2.0 is not installed")


@pytest.fixture
def folder(tmp_path, monkeypatch):
    """A folder with an adsorbate on a metal in files of CLEED. The old programs are not there."""
    monkeypatch.setenv("PHASESHIFTS_BVH_DIR", str(tmp_path / "nothing"))
    monkeypatch.chdir(tmp_path)
    (tmp_path / "ni.bul").write_text(BULK)
    (tmp_path / "cu.inp").write_text(SURFACE)
    return tmp_path


def cluster(a, atoms, alpha=0.72, nform=2, height=None):
    """Return a cluster file for a cubic cell. An atom type is (name, Z, charge, radius in Bohr, places)."""
    lines = ["crystal", "%8.4f" % (a / 0.529)]
    lines += ["%8.4f%8.4f%8.4f" % row for row in ((1, 0, 0), (0, 1, 0), (0, 0, height or 1))]
    lines.append("%4i" % len(atoms))
    for name, protons, charge, radius, places in atoms:
        lines += ["X " + name, "%4i%8.4f%8.4f%8.4f" % (len(places), protons, 0.0 - charge, radius)]
        lines += ["%8.4f%8.4f%8.4f" % place for place in places]
    return "\n".join(lines + ["%4i" % nform, "%8.4f" % alpha, "%4i" % 10]) + "\n"


def mgo(charge=0, a=4.212):
    """Return a cluster file of MgO."""
    oxygen = [(x + 0.5, y, z) for x, y, z in FCC]
    return cluster(a, [("Mg", 12, charge, 1.8, FCC), ("O", 8, -charge, 2.08, oxygen)])


def run(*options, bulk="ni.bul", slab="cu.inp", backend=("--backend", "core")):
    """Start phsh with the backend core, or another one from the options, and return the exit code."""
    arguments = ["phsh", *backend, *(["-b", bulk, "-s", slab] if bulk else []), *options]
    with mock.patch.object(sys, "argv", arguments):
        return phsh.main() or 0


def read(filename):
    """Return the first line of a file for CLEED, its energies in eV and its phases."""
    with open(filename) as stream:
        header, *lines = stream.read().rstrip().split("\n")
    count, lmax = [int(word) for word in header.split()[:2]]
    size = len(lines) // count
    energies = np.array([float(line) for line in lines[::size]]) * HARTREE
    texts = ["".join(lines[size * i + 1 : size * (i + 1)]) for i in range(count)]
    phases = np.array([[float(text[7 * l : 7 * l + 7]) for l in range(lmax + 1)] for text in texts])
    return header, energies, phases


def turns_removed(difference):
    return difference - np.pi * np.rint(difference / np.pi)


# ---------------------------------------------------------------------------------------------------------------------
# without the library


def test_missing_library_has_a_clear_message(folder, monkeypatch, capsys):
    """The message says how to get it, and no file is written."""
    monkeypatch.setitem(sys.modules, "phaseshifts_core", None)
    before = sorted(os.listdir("."))

    assert run() == 2

    message = capsys.readouterr().err
    assert "phaseshifts_core is not installed" in message
    assert sysconfig.get_platform() in message  # so that a report of a user has the system
    assert "\n  pip install" in message
    assert "All other backends work without it" in message
    assert sorted(os.listdir(".")) == before
    with pytest.raises(BackendError, match="pip install"):
        get_backend("core").autogen_from_input("ni.bul", "cu.inp")
    assert run(backend=()) == 2  # no other backend in its place
    assert capsys.readouterr() == ("", message)


def test_library_which_does_not_load(folder, monkeypatch, capsys):
    """This is another problem than a missing library, for example the file of another system."""
    (folder / "phaseshifts_core.py").write_text("raise ImportError('wrong architecture')\n")
    monkeypatch.delitem(sys.modules, "phaseshifts_core", raising=False)
    monkeypatch.syspath_prepend(str(folder))
    assert run() == 2
    message = capsys.readouterr().err
    assert "is installed, but Python" in message and "wrong architecture" in message
    assert "--force-reinstall" in message


# ---------------------------------------------------------------------------------------------------------------------
# the default since version 2.0


def test_first_line_names_the_backend(library, folder, capsys):
    """A user of version 1 gets other numbers without --backend. The first line says so, and how to get the old ones."""
    energies = ["-f", "cleed", "-r", "20", "60", "20"]
    assert run(*energies, backend=()) == 0
    first = capsys.readouterr().out.split("\n")[0]
    page = "https://liam-deacon.github.io/phaseshifts/new_library.html#from-version-1"
    assert first == (
        "Backend: core, the library phaseshifts_core %s. For the numbers of version 1 use --backend bvh. "
        "With neutral atoms they differed by up to 0.09 rad in our tests, see %s" % (core.library()[1], page)
    )
    texts = [path.read_text() for path in folder.iterdir() if path.is_file()]
    assert len(texts) == 4 and not any(word in text for text in texts for word in ("version 1", "http", "0.09 rad"))
    phases = read("Cu_BVH.phs")[2]
    assert run(*energies) == 0
    assert capsys.readouterr().out.split("\n")[0] == first.split(". For")[0]
    assert np.array_equal(read("Cu_BVH.phs")[2], phases)


@pytest.mark.parametrize("options", [["--backend", "bvh"], ["-p", "VHT"], ["--package", "Barbieri"]])
def test_old_programs_are_not_replaced(folder, capsys, options):
    """They are not installed in this folder. The library must not calculate in their place."""
    assert run(backend=options) == 2
    captured = capsys.readouterr()
    assert captured.out.startswith("Backend: bvh, the programs of A. Barbieri and M. A. Van Hove\n")
    assert "phaseshifts fetch-bvh" in captured.err
    assert sorted(os.listdir(".")) == ["cu.inp", "ni.bul"]


@pytest.mark.parametrize(
    "options, message",
    [
        (["-p", "Durham"], "--package can be VHT or Rundgren, not Durham"),
        (["--backend", "core", "-p", "VHT"], "--backend core and --package VHT are two different programs"),
        (["--backend", "bvh", "-p", "Rundgren"], "--backend bvh and --package Rundgren are two different programs"),
        (["--backend", "fortran"], "Unknown backend"),
    ],
)
def test_unclear_choice_of_the_backend_is_an_error(folder, capsys, options, message):
    assert run(backend=options) == 2
    captured = capsys.readouterr()
    assert message in captured.err and captured.out == ""


def test_default_in_python(library, folder, capsys):
    """get_backend and PhaseshiftFactory have the same default as the command."""
    assert isinstance(get_backend(None), CoreBackend)
    options = dict(bulk_file="ni.bul", slab_file="cu.inp", tmp_dir=None, format="cleed", store=".", range=(20, 60, 20))
    results = []
    for name, lmax in (("core", "auto"), ("core", "8"), ("Durham", 8)):
        files = PhaseshiftFactory(name, lmax=lmax, **options).get_phase_shift_files()
        assert sorted(os.path.basename(name) for name in files) == ["Cu_BVH.phs", "Ni_BVH.phs"]
        results.append(read("Cu_BVH.phs")[2])
    assert results[0].shape[1] != 9 and np.array_equal(results[1], results[2])
    assert "using default (core" in capsys.readouterr().err


@pytest.mark.parametrize(
    "options",
    [["--lmax", "auto"], ["--lmax-tolerance", "0.01"], ["--atom-model", "local"], ["--exchange", "0.7"]],
)
def test_new_options_are_errors_for_the_old_programs(folder, options, capsys):
    """They have no effect there, so silence would be wrong."""
    assert run("--backend", "bvh", *options) == 2
    assert "%s is only for the backend core" % " ".join(options[: 2 if options[1] == "auto" else 1]) in (
        capsys.readouterr().err
    )


@pytest.mark.parametrize(
    "options",
    [["--atorbs-only"], ["--backend-mode", "native"], ["--backend-params", "x"], ["--backend-workdir", "x"]],
)
@pytest.mark.parametrize("backend", [(), ("--backend", "core")])
def test_old_options_are_errors_for_the_library(folder, options, backend, capsys):
    """The message names the backend which has the option. No other backend starts without a word."""
    assert run(*options, backend=backend) == 2
    message = capsys.readouterr().err
    assert "%s is not possible with the backend core" % options[0] in message
    assert "This option needs --backend %s" % ("bvh" if len(options) == 1 else "eeasisss") in message
    assert ("default since version 2.0" in message) == (not backend)


def test_energies_are_those_of_the_file():
    """A file has Hartree with four decimals, and 1 Hartree is 27.21 eV in all files of this package."""
    energies = core.energy_grid(20, 600, 5)
    assert len(energies) == 117
    assert np.array_equal(energies, np.round(energies, 4))
    assert np.abs(energies * HARTREE - np.arange(20, 601, 5)).max() < 0.0014
    assert len(core.energy_grid(20, 101, 5)) == 17
    for wrong in ((0, 10, 1), (20, 10, 1), (20, 30, 0), (20, 30, float("nan")), (1, 1e6, 1)):
        with pytest.raises(ValueError, match="energ"):
            core.energy_grid(*wrong)


def test_potential_at_an_ion_is_the_constant_of_madelung():
    """1.747564594633 for NaCl and 1.762674773 for CsCl, from the literature. The unit is the shortest distance."""
    places = np.array(FCC + [(x + 0.5, y, z) for x, y, z in FCC])
    charges = [1.0] * 4 + [-1.0] * 4
    potential = core._potential_of_ions(np.eye(3) * 2, places * 2, charges)
    assert potential[5] == pytest.approx(1.747564594633, abs=1e-10)
    assert potential[0] == pytest.approx(-1.747564594633, abs=1e-10)
    cell = np.eye(3) * 2 / math.sqrt(3)
    places = np.array([(0, 0, 0), (0.5, 0.5, 0.5)]).dot(cell)
    assert core._potential_of_ions(cell, places, [2.0, -2.0])[0] == pytest.approx(-2 * 1.762674773, abs=1e-8)


def surface(vectors, *atoms):
    """Return a model with a surface cell."""
    basis = [list(vectors[0]) + [0.0], list(vectors[1]) + [0.0], [0.0, 0.0, 20.0]]
    return MTZ_model(Unitcell(2.0, 20.0, basis), atoms=[Atom(name, place, tag=name) for name, place in atoms])


@pytest.mark.parametrize("first", [0, 1])
@pytest.mark.parametrize("down", [-3.0, 3.0])
def test_layers_of_the_bulk_below_a_surface(first, down):
    """All atoms are where a list by hand has them. The third vector can point up or down in the file."""
    bulk = MTZ_model(
        Unitcell(2.0, 3.0, [[2.0, 0, 0], [0, 2.0, 0], [1.0 * np.sign(-down), 0, down]]), [Atom("Ni", [0.0, 0.0, 0.0])]
    )
    slab = surface([(2.0, 2.0), (-2.0, 2.0)], ("O", [0.0, 0.0, 1.5]))  # c(2x2)
    result = core._add_bulk(bulk, slab, first, 3)

    assert [atom.element.symbol for atom in result.atoms] == ["O"] + 6 * ["Ni"]
    inverse = np.linalg.inv([[2.0, 2.0], [-2.0, 2.0]])
    found = {
        (round(atom.coordinates[2], 6),) + tuple(np.round(np.dot(atom.coordinates[:2], inverse), 6) % 1)
        for atom in result.atoms[1:]
    }
    wanted = set()
    for repeat in range(first, first + 3):
        for x, y in ((0.0, 0.0), (2.0, 0.0)):
            wanted.add((-3.0 * repeat,) + tuple(np.round(np.dot([x + repeat, y], inverse), 6) % 1))
    assert found == wanted
    assert len(slab.atoms) == 1  # the model of the caller stays


def test_another_surface_cell_is_an_error():
    bulk = MTZ_model(Unitcell(2.0, 3.0, [[2.0, 0, 0], [0, 2.0, 0], [0, 0, 3.0]]), [Atom("Ni", [0.0, 0.0, 0.0])])
    with pytest.raises(ValueError, match="not a multiple"):
        core._add_bulk(bulk, surface([(3.0, 0.0), (0.0, 2.0)], ("O", [0.0, 0.0, 1.5])), 0, 3)


def test_slab_over_the_border_of_the_cell():
    """Its atoms come together, so that the empty space is above them."""
    slab = surface([(2.0, 0.0), (0.0, 2.0)], ("O", [0.0, 0.0, 1.5]), ("Ni", [0.0, 0.0, 0.0]), ("Ni", [0.0, 0.0, 18.0]))
    assert core._join_slab(slab)
    heights = np.array([atom.coordinates[2] for atom in slab.atoms])
    assert heights - heights[0] == pytest.approx([0.0, -1.5, -3.5])
    slab.atoms += [Atom("Ni", [0.0, 0.0, z]) for z in (5.0, 9.0, 14.0)]
    assert not core._join_slab(slab)


# ---------------------------------------------------------------------------------------------------------------------
# with the library


def direct(library, symbol, protons, a, radius, energies, lmax, model="relativistic", exchange=2 / 3):
    """Calculate an fcc metal with the library and without this package. All lengths are in Angstroms."""
    atom = library.free_atom(protons, model=model).atom()
    solid = library.crystal(
        [atom],
        np.array([[0, 0.5, 0.5], [0.5, 0, 0.5], [0.5, 0.5, 0]]) * a,
        [library.Site([0, 0, 0], 0, radius)],
        length_unit="angstrom",
        exchange=exchange,
    )
    return library.phases(solid.potential(0), energies / HARTREE, lmax, energy_unit="hartree").mean_rad


def test_file_has_the_numbers_of_the_library(library, folder):
    """The phases for a cluster file are those of a direct call, for the energies in the file."""
    (folder / "ni.i").write_text(cluster(3.524, [("Ni", 28, 0, 1.2 / 0.529, FCC)]))
    (folder / "same.i").write_text((folder / "ni.i").read_text())

    assert run("-f", "cleed", "-r", "20", "300", "20", "-l", "11", bulk="ni.i", slab="same.i") == 0

    header, energies, phases = read("Ni.phs")
    version = core.library()[1]
    assert "(phaseshifts_core %s, atom relativistic, exchange 0.7200, radius 2.2684 Bohr)" % version in header
    # a cluster file has Bohr, and the reader has multiplied with 0.529
    factor = core.BOHR / 0.529
    expected = direct(library, "Ni", 28, 3.524 * factor, 1.2 * factor, energies, 11, exchange=0.72)
    assert np.abs(turns_removed(phases - expected)).max() < 1.5e-4


def test_adsorbate_on_a_crystal(library, folder, capsys):
    """The Cu atom is on a half crystal of Ni, not in the empty space. Both atoms get a file."""
    assert run("-f", "cleed", "-r", "20", "300", "20") == 0
    text = capsys.readouterr().out
    assert "atoms of the bulk are below the 1 atoms of the slab file" in text
    _, energies, copper = read("Cu_BVH.phs")
    _, _, nickel = read("Ni_BVH.phs")

    # the same by hand
    kinds = [library.free_atom(protons).atom() for protons in (29, 28)]
    cell = np.array([[1.2450, -2.1564, 0], [1.2450, 2.1564, 0], [0, 0, -6.0990]])
    layers = np.array([[0, 0, 0], [1.2450, -0.7188, -2.0330], [1.2450, 0.7188, -4.0660]])
    radii = [1.17, 1.15]  # files of CLEED get the covalent radii
    bulk = library.crystal(kinds, cell, [library.Site(p, 1, radii[1]) for p in layers], length_unit="angstrom")
    places = [(np.array([1.2450, 0.7188, 2.0330]), 0)] + [(p + k * cell[2], 1) for k in range(4) for p in layers]
    slab = library.crystal(
        kinds, cell[:2], [library.Site(p, k, radii[k]) for p, k in places], length_unit="angstrom", bulk=bulk
    )
    for phases, solid in ((copper, slab), (nickel, bulk)):
        expected = library.phases(solid.potential(0), energies / HARTREE, phases.shape[1] - 1, energy_unit="hartree")
        assert np.abs(turns_removed(phases - expected.mean_rad)).max() < 1.5e-4


def test_structured_input_gives_the_same(library, folder):
    """YAML and JSON have the bulk layers in the slab, and the files of CLEED have them only in the bulk file."""
    data = {
        "unit_cell": {"a1": [1.2450, -2.1564, 0.0], "a2": [1.2450, 2.1564, 0.0], "a3": [0.0, 0.0, -6.0990]},
        "overlayers": [{"phase_file": "Cu_BVH", "position": [1.2450, 0.7188, 2.0330]}],
        "bulk_layers": [
            {"phase_file": "Ni_BVH", "position": [0.0, 0.0, 0.0]},
            {"phase_file": "Ni_BVH", "position": [1.2450, -0.7188, -2.0330]},
            {"phase_file": "Ni_BVH", "position": [1.2450, 0.7188, -4.0660]},
        ],
    }
    (folder / "structure.json").write_text(json.dumps(data))
    options = ["-f", "cleed", "-r", "20", "300", "20", "-l", "9"]
    assert run(*options) == 0
    _, _, copper = read("Cu_BVH.phs")
    assert run("--input", "structure.json", *options, bulk=None) == 0
    assert np.abs(read("Cu_BVH.phs")[2] - copper).max() < 1.5e-4
    assert read("Ni_BVH.phs")[2].shape == copper.shape


def slab_file(layers):
    """Return a cluster file with Ni(100) layers and an O atom above them."""
    places = [(0.5 * (i % 2), 0.5 * (i % 2), -0.7071 * i) for i in range(layers)]
    return cluster(2.4918, [("O", 8, 0, 1.4, [(0.5, 0.5, 0.35)]), ("Ni", 28, 0, 2.2, places)], height=12.0)


def test_thin_slab_has_the_zero_of_the_bulk(library, folder, monkeypatch):
    """
    A slab with less than three layers has another way through the library, in which this package moves the zero.

    For a thicker slab both ways are possible, and give the same phases.
    """
    bulk = cluster(2.4918, [("Ni_bulk", 28, 0, 2.2, [(0, 0, 0), (0.5, 0.5, 0.7071)])], height=1.4142)
    (folder / "bulk.i").write_text(bulk)
    (folder / "slab.i").write_text(slab_file(4))
    options = ["-f", "cleed", "-r", "20", "300", "20", "-l", "9"]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        assert run(*options, bulk="bulk.i", slab="slab.i") == 0
        normal = read("O.phs")[2]

        crystal = core._crystal

        def refuse(module, *arguments, **options):
            if "bulk" in options:
                raise _error(module)
            return crystal(module, *arguments, **options)

        monkeypatch.setattr(core, "_crystal", refuse)
        assert run(*options, bulk="bulk.i", slab="slab.i") == 0
    assert np.abs(turns_removed(read("O.phs")[2] - normal)).max() < 3e-4


def _error(module):
    error = module.PhaseShiftError("too few layers")
    error.code, error.which, error.value = 26, (), 0.0
    return error


def test_thin_slab_has_a_warning(library, folder):
    (folder / "bulk.i").write_text(
        cluster(2.4918, [("Ni_bulk", 28, 0, 2.2, [(0, 0, 0), (0.5, 0.5, 0.7071)])], height=1.4142)
    )
    (folder / "slab.i").write_text(slab_file(1))
    with pytest.warns(UserWarning, match="fewer than two layers of the bulk"):
        assert run("-f", "cleed", "-r", "20", "60", "20", bulk="bulk.i", slab="slab.i") == 0


def test_ion_has_its_electrons_and_a_watson_sphere(library, folder, capsys):
    """
    The radius of the sphere is the distance of the ions divided by the constant of Madelung for NaCl. The phases of the
    ion are near those of the atom.

    A wrong sign of the charges would need a sphere for Mg, and would change the phases by about 1 rad.
    """
    phases = {}
    for charge in (0, 2):
        (folder / "mgo.i").write_text(mgo(charge))
        assert run("-f", "cleed", "-r", "20", "300", "20", "-l", "9", bulk="mgo.i", slab="mgo.i") == 0
        header, _, phases[charge] = read("O.phs")
    radius = 4.212 / 2 / 1.747564594633
    assert "radius 2.0800 Bohr charge -2 Watson sphere %.3f Bohr" % (radius / 0.529) in header
    text = capsys.readouterr().out
    assert "charge +2" in text
    assert "in a Watson sphere with the radius %.3f Angstrom" % (radius * core.BOHR / 0.529) in text
    assert 0.02 < np.abs(turns_removed(phases[2] - phases[0])).max() < 0.2


def layers_of_mgo(names):
    """Return the unit cell, and the atoms (name, x, y, height) of two layers of MgO(100)."""
    side, layer = 2.9784, 2.106
    places = [(0, 0, 0), (side / 2, side / 2, 0), (side / 2, side / 2, layer), (0, 0, layer)]
    return side, 2 * layer, [(name, *place) for name, place in zip(names * 2, places)]


def cleed_files_of_mgo(names, lines=""):
    side, height, atoms = layers_of_mgo(names)
    vectors = "a1: %.4f 0. 0.\na2: 0. %.4f 0.\n" % (side, side)
    for name, atom, shift, sign in (("o.bul", "pb", 0, -1), ("o.inp", "po", height / 2, 1)):
        rows = ["%s: %s %.4f %.4f %.4f\n" % (atom, *row[:3], shift + sign * row[3]) for row in atoms]
        with open(name, "w") as stream:
            stream.write(vectors + ("a3: 0. 0. %.4f\n" % -height if atom == "pb" else "") + "".join(rows) + lines)
    return {"bulk": "o.bul", "slab": "o.inp"}


def structured_file_of_mgo(name):
    side, height, atoms = layers_of_mgo(("Mg", "O"))
    layers = [
        [
            {"phase_file": name, "position": [x, y, shift + sign * z], "valence": {"Mg": 2, "O": -2}[name]}
            for name, x, y, z in atoms
        ]
        for shift, sign in ((0, -1), (height / 2, 1))
    ]
    cell = {"a1": [side, 0, 0], "a2": [0, side, 0], "a3": [0, 0, -height]}
    with open(name, "w") as stream:
        json.dump({"unit_cell": cell, "bulk_layers": layers[0], "overlayers": layers[1]}, stream)  # also right for YAML
    return {"bulk": None, "slab": None}


def cluster_file_of_mgo(comment):
    with open("o.i", "w") as stream:
        stream.write(re.sub("(?m)^(   4.*)$", r"\1  # " + comment, mgo(2)))
    return {"bulk": "o.i", "slab": "o.i"}


@pytest.mark.parametrize(
    "way",
    [
        lambda: cleed_files_of_mgo(("Mg_+2", "O_-2")),
        lambda: cleed_files_of_mgo(("Mg", "O"), "ox: Mg 2\nox: O -2\n"),
        lambda: cleed_files_of_mgo(("Mg", "O"), "phs: Mg valence 2\nphs: O valence -2\n"),
        lambda: structured_file_of_mgo("o.json"),
        lambda: pytest.importorskip("yaml") and structured_file_of_mgo("o.yaml"),
        lambda: cluster_file_of_mgo("added electrons"),
    ],
    ids=["name", "ox", "phs", "json", "yaml", "cluster"],
)
def test_ions_are_calculated_without_the_warning_of_the_old_programs(library, folder, capfd, way):
    """The old programs put the charge on the nucleus, and have a warning about it. Here it would be wrong."""
    files = way()
    options = [] if files["bulk"] else ["--input", next(name for name in ("o.json", "o.yaml") if os.path.exists(name))]
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        assert run("-r", "50", "60", "10", "-l", "7", *options, **files) == 0
    screen = capfd.readouterr()
    texts = [str(one.message) for one in caught] + [screen.out, screen.err]
    assert not [text for text in texts if re.search("wrong phase shifts|on the nucleus|neutral atoms|the sign", text)]
    for charge in ("+2", "-2"):
        assert ", charge %s, calculated as an ion with its own electrons" % charge in screen.out


def test_ions_with_a_sign_which_is_not_sure_have_a_warning(library, folder):
    """Cluster files of other programs can have the usual sign. Then this would be Mg(2-) and O(2+)."""
    with pytest.warns(UserWarning) as caught:
        assert run("-r", "50", "60", "10", "-l", "7", **cluster_file_of_mgo("valence")) == 0
    (message,) = [str(one.message) for one in caught if "valence" in str(one.message)]
    assert message.startswith("'o.i': ") and "change the sign of all valences" in message


def test_charges_must_have_the_sum_zero(library, folder, capsys):
    (folder / "mgo.i").write_text(mgo(2).replace("   4  8.0000  2.0000", "   4  8.0000  1.0000"))
    assert run(bulk="mgo.i", slab="mgo.i") == 2
    assert "the sum +4.0000. It must be zero" in capsys.readouterr().err


def test_rounded_charges_are_no_error():
    """Three of -0.6667 and one of +2 have the sum -0.0001. The library accepts only 1e-6."""
    atoms = [Atom("Al", [0, 0, 0], valence=2.0)] + [Atom("O", [i, 0, 0], valence=-0.6667) for i in range(1, 4)]
    mtz_model = MTZ_model(Unitcell(1, 1, np.eye(3).tolist()), atoms=atoms)
    bulk, slab = core._with_neutral_cell((mtz_model, mtz_model))
    assert sum(atom.valence for atom in bulk.atoms) == pytest.approx(0, abs=1e-12)
    assert [atom.valence for atom in slab.atoms] == [atom.valence for atom in bulk.atoms]
    assert atoms[1].valence == -0.6667


def test_both_models_are_neutral():
    """The files of the bulk and of the slab can be rounded in another way. Each has its own correction."""

    def oxide(charge):
        atoms = [Atom("Mg", [0, 0, 0], valence=1.0), Atom("O", [2, 2, 2], valence=-charge)]
        return MTZ_model(Unitcell(4, 4, (4 * np.eye(3)).tolist()), atoms=atoms)

    for mtz_model in core._with_neutral_cell((oxide(0.99996), oxide(0.99998))):
        assert sum(atom.valence for atom in mtz_model.atoms) == pytest.approx(0, abs=1e-12)


@pytest.mark.parametrize("charge, electrons", [(-1.25, 5.25), (-1, 5), (0.25, 3.75), (3, 1)])
def test_shells_of_unusual_ions(library, charge, electrons):
    """The library needs the shells of ions which are not in its table. The outer p shell of O takes the difference."""
    shells = core._shells(library, 8, charge)
    if shells is None:  # in the table
        assert library.configuration(8, int(charge)) is not None
    else:
        assert dict(((n, l), number) for n, l, number in shells)[(2, 1)] == pytest.approx(electrons)
        assert sum(number for _, _, number in shells) == pytest.approx(8 - charge)


def test_two_atom_types_of_one_element(library, folder, capsys):
    """Each name has its own file, and the first line says which radius it has."""
    radii = "phs: Ni_BVH radius 1.2\nphs: Ni_TOP radius 1.1\n"
    (folder / "ni.bul").write_text(BULK.replace("pb: Ni_BVH 0.0", "pb: Ni_TOP 0.0") + radii)
    assert run("-f", "cleed", "-r", "20", "300", "20", "-l", "9") == 0
    top, _, first = read("Ni_TOP.phs")
    other, _, second = read("Ni_BVH.phs")
    assert "radius 2.0787 Bohr" in top
    assert "radius 2.2677 Bohr" in other
    assert np.abs(turns_removed(first - second)).max() > 0.01  # only the radius is different


def test_one_name_for_different_atoms_has_a_note(library, folder, capsys):
    """The file has only the phases of the first one, as in version 1."""
    (folder / "cu.inp").write_text(SURFACE.replace("Cu_BVH", "Ni_BVH"))
    assert run("-f", "cleed", "-r", "20", "300", "20", "-l", "9") == 0
    text = " ".join(capsys.readouterr().out.split())
    assert "Atoms with the name 'Ni_BVH' have different neighbours" in text


def test_command_of_a_search(library, folder, monkeypatch, capsys):
    """The program csearch of CLEED starts its LEED program with these options, and with these endings of the names."""
    commands = []
    monkeypatch.setenv("PHASESHIFTS_LEED", "cleed_nsym")
    monkeypatch.setattr(phsh.subprocess, "check_call", commands.append)
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    assert run("-g") == 0
    expected = read("Cu_BVH.phs")[2]
    os.remove("Cu_BVH.phs")
    (folder / "ni.bul").rename("ni.bsr")
    (folder / "cu.inp").rename("ni.par")
    options = ["-b", "ni.bsr", "-i", "ni.par", "-o", "ni.res"]
    capsys.readouterr()

    assert run(*options, bulk=None, backend=()) == 0

    assert commands == [["cleed_nsym", *options]]
    assert np.array_equal(read("Cu_BVH.phs")[2], expected)
    errors = capsys.readouterr().err.splitlines()
    assert len(errors) == 2 and "-i was the option for the slab file" in errors[1] and "-o ni.res" in errors[0]


@pytest.mark.parametrize("formatting", ["cleed", "curve", "viperleed", "none"])
def test_formats_have_the_same_phases(library, folder, formatting):
    """The units, the names and the branch of the phases are those of version 1. Only the first line has a new text."""
    assert run("-f", formatting, "-r", "20", "300", "20", "-l", "9", "-t", "work") == 0
    phases = {}
    for name in ("Cu_BVH", "Ni_BVH"):
        with open(os.path.join("work", name + ".ph")) as stream:
            rows = [[float(word) for word in line.split()] for line in stream.read().split("\n")[2:-1]]
        phases[name] = np.array(rows)
        assert np.abs(np.diff(np.unwrap(phases[name][:, 1:], axis=0, period=np.pi), axis=0)).max() < 1.6
    if formatting == "viperleed":
        with open("PHASESHIFTS") as stream:
            header, first = stream.readline(), float(stream.readline())
        assert first == pytest.approx(20 / HARTREE, abs=1e-4)
        assert header.split()[0] == "2"
        assert header.rstrip().endswith("Cu_BVH radius 2.2110 Bohr, Ni_BVH radius 2.1732 Bohr)")
    elif formatting == "curve":
        with open("Cu_BVH.cur") as stream:
            lines = stream.read().split("\n")
        assert "(phaseshifts_core" in "\n".join(lines[:3])
        numbers = np.array([[float(w) for w in line.split()] for line in lines if line and line[0] not in "#"])
        assert np.abs(turns_removed(numbers[:, 1:] - phases["Cu_BVH"][:, 1:])).max() < 1e-3
    else:
        assert os.path.exists("Cu_BVH.phs")


@pytest.mark.filterwarnings("error")
def test_a_table_knows_its_origin(library, folder):
    """The tables in the folder of --tmpdir can be converted later. Then the header is the one of the calculation."""
    from phaseshifts.conphas import Conphas

    def header(filename):
        with open(filename) as stream:
            text = "".join(stream.readlines()[:2])
        return re.findall(r"\(phaseshifts_core .*\)", text)

    options = ["-r", "20", "300", "20", "-l", "9", "-t", "work"]
    assert run("-f", "curve", *options) == 0
    assert run("-f", "viperleed", *options) == 0
    with open("PHASESHIFTS") as stream:  # with all atoms, and only once
        assert stream.readline().count("(phaseshifts_core") == 1
    assert run("-f", "none", *options) == 0
    assert run("-f", "cleed", *options) == 0
    settings = header("Cu_BVH.phs")
    assert settings == [
        "(phaseshifts_core %s, atom relativistic, exchange 0.6667, radius 2.2110 Bohr)" % library_text()
    ]
    tables = [os.path.join("work", name + ".ph") for name in ("Cu_BVH", "Ni_BVH")]
    with open(tables[0]) as stream:
        assert stream.readline() == "RELATIVISTIC PHASE SHIFTS %s FOR Cu_BVH\n" % settings[0]

    for formatting, name in (("cleed", "Cu_BVH.phs"), ("curve", "Cu_BVH.cur")):
        Conphas([tables[0]], "later", formatting=formatting, lmax=9).calculate()
        assert header("later") == header(name) == settings
        with open("later") as later, open(name) as first:
            assert later.readlines()[3:] == first.readlines()[3:]
    # ViPErLEED has one header for all atoms
    Conphas(tables, "later", formatting="viperleed", lmax=9).calculate()
    with open("later") as stream:
        text = stream.readline()
    assert text.count("(phaseshifts_core ") == 2 and settings[0] in text and "radius 2.1732 Bohr" in text
    Conphas(tables[:1], "later", formatting="viperleed", lmax=9, remark="my text").calculate()
    with open("later") as stream:
        assert stream.readline().rstrip().endswith(" my text " + settings[0])
    Conphas(tables[:1], "later", formatting="none", lmax=9).calculate()

    # each reader finds the numbers behind the title, and the name of the atom at its end
    with open("both", "w") as stream:
        for name in tables:
            with open(name) as table:
                stream.write(table.read())
    assert Conphas.split_phasout("both") == ["Cu_BVH.ph", "Ni_BVH.ph"]
    for name in tables:
        with open(name) as first, open(os.path.basename(name)) as second:
            assert first.read() == second.read()
        start, step, count, highest, numbers = Conphas().load_data(name)
        assert (start, step) == pytest.approx((20, 20), abs=0.001) and count == 15
        assert len(numbers) == 15 * (highest + 2)


def library_text():
    """Return the version of the library."""
    return core.library()[1]


def test_automatic_lmax(library, folder, capsys):
    """The phases above lmax are below 0.001 rad at the highest energy, and one l less is not enough."""
    assert run("-f", "cleed", "-r", "20", "600", "20") == 0
    _, energies, automatic = read("Ni_BVH.phs")
    lmax = automatic.shape[1] - 1
    assert "lmax is %i. At 600 eV all higher phases are below 0.001 rad" % lmax in capsys.readouterr().out

    assert run("-f", "cleed", "-r", "20", "600", "20", "-l", str(lmax + 4)) == 0
    left_out = [np.abs(turns_removed(read(name + ".phs")[2][-1])) for name in ("Ni_BVH", "Cu_BVH")]
    assert max(sizes[lmax + 1 :].max() for sizes in left_out) < 0.001
    assert max(sizes[lmax] for sizes in left_out) >= 0.001

    assert run("-f", "cleed", "-r", "20", "600", "20", "--lmax-tolerance", "0.02") == 0
    assert read("Ni_BVH.phs")[2].shape[1] - 1 < lmax


def test_too_small_lmax_has_a_warning(library, folder, capsys):
    """10 was always enough for the old range of energies, but not for 600 eV."""
    with pytest.warns(UserWarning, match=r"lmax 10 is too small.*at 600 eV.*Up to \d+ eV 10 is enough"):
        assert run("-f", "cleed", "-r", "20", "600", "20", "-l", "10") == 0
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert run("-f", "cleed", "-r", "20", "200", "20", "-l", "10") == 0


def test_viperleed_has_at_most_18(library, folder, capsys):
    """This is the limit of ViPErLEED."""
    assert run("-f", "viperleed", "-r", "20", "60", "20", "-l", "19") == 2
    assert "at most 18 for ViPErLEED" in capsys.readouterr().err


def test_exchange_and_atom_model(library, folder, capsys):
    """The option goes before the files, and the files go before the default."""

    def header():
        return read("Cu_BVH.phs")[0]

    short = ["-f", "cleed", "-r", "20", "60", "20"]
    assert run(*short) == 0
    assert "atom relativistic, exchange 0.6667" in header()
    (folder / "cu.inp").write_text(SURFACE + "phs: exchange 0.8\n")
    (folder / "ni.bul").write_text(BULK + "phs: exchange 0.8\n")
    assert run(*short) == 0
    assert "exchange 0.8000" in header()
    assert run(*short, "--exchange", "0.7", "--atom-model", "hartree_fock") == 0
    assert "atom hartree_fock, exchange 0.7000" in header()
    assert "The exchange factor is 0.7 from the option, not 0.8 from the input files" in capsys.readouterr().out
    (folder / "ni.bul").write_text(BULK + "phs: exchange 0.7\n")
    assert run(*short) == 2
    assert "Both need the same one" in capsys.readouterr().err
    assert run(*short, "--atom-model", "thomas_fermi") == 2
    assert "Possible are relativistic, local, exchange_only, hartree_fock" in capsys.readouterr().err


def test_settings_of_the_old_programs_in_a_file_are_errors(library, folder, capsys):
    """nform chooses one of the old programs, and c is the distance of the copies of a slab."""
    (folder / "ni.i").write_text(cluster(3.524, [("Ni", 28, 0, 2.2, FCC)], nform=1))
    assert run(bulk="ni.i", slab="ni.i") == 2
    message = capsys.readouterr().err
    assert "nform 1" in message and "--backend bvh" in message
    (folder / "cu.inp").write_text(SURFACE + "phs: c 30.0\n")
    assert run() == 2
    message = capsys.readouterr().err
    assert "phs: c" in message and "--backend bvh" in message


def test_wrong_input_is_a_message(library, folder, capsys):
    """An atom at the place of another one has its name in the message, and no result file is written."""
    (folder / "cu.inp").write_text(SURFACE.replace("2.0330", "0.0000").replace("1.2450 0.7188", "0.0000 0.0000"))
    assert run() == 2
    assert "Cu_BVH" in capsys.readouterr().err
    assert not os.path.exists("Cu_BVH.phs")


def test_errors_of_the_library_name_the_atoms(library):
    """The library knows the atoms only by their numbers."""
    atoms = [Atom("Ni", [0.0, 0.0, 0.0], tag="Ni_a"), Atom("O", [0.0, 0.0, 0.0], tag="O_b")]
    mtz_model = MTZ_model(Unitcell(4.0, 4.0, (4 * np.eye(3)).tolist()), atoms=atoms)
    kinds = core._Kinds(library, "relativistic", core.BOHR)
    with pytest.raises(library.PhaseShiftError, match="two atoms are at the same place") as error:
        core._crystal(library, kinds, mtz_model, kinds.numbers(mtz_model))
    assert error.value.names == " (0 is 'Ni_a', 1 is 'O_b')"


def test_from_python(library, folder):
    """The models of the package can be used without files."""
    bulk, slab = Converter.import_CLEED("ni.bul"), Converter.import_CLEED("cu.inp")
    result = core.calculate(bulk, slab, [1.0, 2.0], lmax=6, first_repeat=0)
    assert [atom.name for atom in result.atoms] == ["Cu_BVH", "Ni_BVH"]
    assert result.atoms[0].phases.shape == (2, 7)
    assert result.exchange == pytest.approx(2 / 3)
    assert -1.0 < result.constant < -0.3

    slab.atoms.append(Atom("Cu", [1.2450, 0.7188, 5.0], tag="Cu_BVH", radius=1.0))  # another type with this name
    result = core.calculate(bulk, slab, [1.0, 2.0], lmax=6, first_repeat=0)
    assert len({atom.name for atom in result.atoms}) == 3
    assert [round(atom.radius * core.BOHR, 6) for atom in result.atoms] == [1.17, 1.0, 1.15]
    assert [atom.tag for atom in slab.atoms] == ["Cu_BVH", "Cu_BVH"]
    assert isinstance(get_backend("core"), CoreBackend)


# ---------------------------------------------------------------------------------------------------------------------
# the numbers do not depend on how the crystal is written down


def solid(a, vectors, *atoms):
    """Return a model. An atom is (name, charge, radius, place). The vectors and the places are in units of a."""
    cell = Unitcell(a, a, (np.array(vectors, dtype=float) * a).tolist())
    return MTZ_model(
        cell,
        atoms=[
            Atom(name.split("_")[0], [a * x for x in place], tag=name, radius=radius, valence=charge)
            for name, charge, radius, place in atoms
        ],
    )


def phases_of(bulk, slab=None):
    """Return {name: phases} and the whole result."""
    result = core.calculate(bulk, slab or bulk, [1.0, 4.0, 11.0], lmax=8)
    return {atom.name: atom.phases for atom in result.atoms}, result


def largest(first, second):
    assert set(first) == set(second)
    return max(np.abs(turns_removed(first[name] - second[name])).max() for name in first)


PEROVSKITE = [  # CaTiO3, longer in one direction, with the Ti atom out of the middle: two kinds of O
    ("Ca", 2, 1.21, (0, 0, 0)),
    ("Ti", 4, 0.89, (0.5, 0.5, 0.61)),
    ("O_z", -2, 0.95, (0.5, 0.5, 0)),
    ("O_xy", -2, 0.95, (0.5, 0, 0.61)),
    ("O_xy", -2, 0.95, (0, 0.5, 0.61)),
]


def test_watson_sphere_belongs_to_a_place(library):
    """
    Two O ions with other neighbours have other spheres, in each order of the file.

    The radii are the charge divided by the potential of all other ions. This is a sum of its own here.
    """
    cell = np.diag([1, 1, 1.22])
    phases, result = phases_of(solid(3.9, cell, *PEROVSKITE))
    other, _ = phases_of(solid(3.9, cell, *PEROVSKITE[::-1]))

    assert largest(phases, other) < 1e-6
    spheres = {atom.name: atom.sphere for atom in result.atoms}
    places = np.array([place for _, _, _, place in PEROVSKITE]) * 3.9 / core.BOHR
    charges = [charge for _, charge, _, _ in PEROVSKITE]
    for name, index in (("O_z", 2), ("O_xy", 3)):
        assert spheres[name] == pytest.approx(
            2 / potential_by_hand(cell * 3.9 / core.BOHR, places, charges, index), rel=2e-5
        )
    assert spheres["O_z"] - spheres["O_xy"] > 0.3
    assert spheres["Ca"] is None


def potential_by_hand(cell, places, charges, atom):
    """
    Return the potential at an ion.

    The other ions are clouds with the shape of a bell and so wide that their charges cancel. This needs one sum only.
    """
    grid = np.arange(-9, 10)
    moves = np.stack(np.meshgrid(grid, grid, grid, indexing="ij"), axis=-1).reshape(-1, 3).dot(cell)
    width = 0.08
    result = -2 * width / math.sqrt(math.pi) * charges[atom]
    for place, charge in zip(places, charges):
        for distance in np.linalg.norm(moves + place - places[atom], axis=1):
            if distance > 1e-6:
                result += charge * math.erfc(width * distance) / distance
    return result


def test_equal_places_have_one_sphere(library):
    """Two names for the same O ions of MgO give the same numbers, although a file has rounded coordinates."""
    metal = [("Mg", 2, 0.95, place) for place in FCC]
    oxygen = [("O_%i" % (i // 2), -2, 1.10, (x + 0.5 + 2e-5 * i, y, z)) for i, (x, y, z) in enumerate(FCC)]
    _, result = phases_of(solid(4.212, np.eye(3), *metal, *oxygen))
    spheres = [atom.sphere for atom in result.atoms if atom.charge < 0]
    assert len(spheres) == 2
    assert spheres[0] == spheres[1]


@pytest.mark.parametrize("step", [0.0015, 1e-7])
def test_a_group_of_spheres_has_a_limit(monkeypatch, step):
    """Many places, each a little different from the next, are not one ion. But equal places stay together."""
    radii = [2.0 + step * i for i in range(8)] + [2.0 + core.SAME_SPHERE + 1e-9 * i for i in range(-3, 4)]
    atoms = [Atom("O", [0, 0, float(i)], valence=-2) for i in range(len(radii))]
    kinds = core._Kinds(None, "relativistic", core.BOHR)
    monkeypatch.setattr(kinds, "_radii", lambda *_: radii)
    monkeypatch.setattr(core, "_free_atom", lambda *_: None)
    numbers = kinds.numbers(MTZ_model(Unitcell(1, 1, np.eye(3).tolist()), atoms=atoms))
    for number, radius in zip(numbers, radii):
        assert abs(kinds.spheres[number] - radius) <= core.SAME_SPHERE
    assert len(set(numbers[8:])) == 1


ROCK_SALT = [("Mg", 2, 0.95, place) for place in FCC] + [("O", -2, 1.10, (x + 0.5, y, z)) for x, y, z in FCC]
CELLS = {
    "moved": (np.eye(3), [(0, 0, 0)]),
    "2x1x1": (np.diag([2, 1, 1]), [(0, 0, 0), (1, 0, 0)]),
    "1x1x2": (np.diag([1, 1, 2]), [(0, 0, 0), (0, 0, 1)]),
    "skew": ([(1, 0, 0), (1, 1, 0), (2, 1, 1)], [(0, 0, 0)]),
    "smallest": ([(0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)], None),
}


@pytest.mark.parametrize("name", CELLS)
def test_choice_of_the_cell(library, name):
    """MgO is the same crystal in each cell, and with each atom in another cell."""
    vectors, moves = CELLS[name]
    atoms = [ROCK_SALT[0], ROCK_SALT[4]]
    if moves:
        atoms = [(*atom[:3], tuple(np.add(atom[3], move))) for move in moves for atom in ROCK_SALT]
    numbers = np.random.default_rng(1).integers(-8, 9, (len(atoms), 3))
    atoms = [(*atom[:3], tuple(np.add(atom[3], np.dot(i, vectors)))) for atom, i in zip(atoms, numbers)]
    expected, _ = phases_of(solid(4.212, np.eye(3), *ROCK_SALT))
    assert largest(phases_of(solid(4.212, vectors, *atoms))[0], expected) < 1e-6


def surface_of_mgo(layers, moved=False, size=1):
    """Return a slab of MgO(100) with other names in each layer. The first O ions are 0.04 Angstroms higher."""
    atoms = []
    for i in range(layers):
        for name, charge, radius, (x, y, z) in ROCK_SALT:
            if z == 0.5 * (i % 2):
                place = (x, y, -0.5 * i + (0.01 if name == "O" and not i else 0))
                atoms.append(("%s_%i" % (name, i), charge, radius, place))
    vectors = np.diag([size, 1, 0.5 * layers + 2.5])
    atoms = [(*atom[:3], tuple(np.add(atom[3], (k, 0, 0)))) for k in range(size) for atom in atoms]
    if moved:
        numbers = np.random.default_rng(1).integers(-8, 9, (len(atoms), 3))
        atoms = [(*atom[:3], tuple(np.add(atom[3], np.dot(i, vectors)))) for atom, i in zip(atoms, numbers)][::-1]
    return solid(4.212, vectors, *atoms)


@pytest.mark.filterwarnings("ignore:Slab. The surface has a dipole")
@pytest.mark.parametrize("bulk_cell", ["2x1x1", "1x1x2", "smallest"])
def test_choice_of_the_cell_of_a_slab(library, bulk_cell):
    """The order of the atoms, the cell of the bulk and the places in other cells do not change a surface of ions."""
    bulk = solid(4.212, np.eye(3), *ROCK_SALT)
    expected, result = phases_of(bulk, surface_of_mgo(9))
    spheres = {atom.name: atom.sphere for atom in result.atoms}
    assert spheres["O_4"] == pytest.approx(4.212 / 2 / 1.747564594633 / core.BOHR, rel=1e-6)
    # the constant is 1.68155 for the ideal surface, and the higher ion is farther from its neighbours
    assert 1.02 < spheres["O_0"] / (4.212 / 2 / 1.68155 / core.BOHR) < 1.06

    vectors, moves = CELLS[bulk_cell]
    atoms = [ROCK_SALT[0], ROCK_SALT[4]]
    if moves:
        atoms = [(*atom[:3], tuple(np.add(atom[3], move))) for move in moves for atom in ROCK_SALT]
    other, _ = phases_of(solid(4.212, vectors, *atoms), surface_of_mgo(9, moved=True, size=2))
    assert largest(other, expected) < 1e-6


def test_potential_at_a_surface():
    """
    The constant of Madelung is 1.68155 for the first layer of NaCl(100), from the literature.

    The planes of CaF2(111) are F-, Ca2+ and F-, so the mean potential in this slab is not the one of the vacuum. Below
    the first layers the potential at an ion must still be the one of the crystal, because the ions there are the same.
    """
    places = np.array([(x, y, z - i) for i in range(4) for _, _, _, (x, y, z) in ROCK_SALT]) * 2
    charges = np.array([charge for _ in range(4) for _, charge, _, _ in ROCK_SALT]) / 2
    potential = core._potential_in_a_slab(np.eye(3)[:2] * 2, places, charges, 2.0)
    first = places[:, 2] == places[:, 2].max()
    assert np.abs(potential[first] * charges[first] + 1.68155).max() < 2e-5
    assert np.abs(potential[12:20] * charges[12:20] + 1.747564594633).max() < 1e-4

    cell = np.array([(0, 0.5, 0.5), (0.5, 0, 0.5), (0.5, 0.5, 0)]) * 10
    places = np.array([(0, 0, 0), (0.25, -0.25, -0.25), (-0.25, 0.25, 0.25)]) * 10
    charges = np.array([2.0, -1.0, -1.0])
    inside = core._potential_of_ions(cell, places, charges)
    plane = np.array([cell[0] - cell[1], cell[1] - cell[2]])
    slab = np.concatenate([places + i * cell[0] for i in range(9)])
    potential = core._potential_in_a_slab(plane, slab, np.tile(charges, 9), 10 / math.sqrt(3))
    assert potential[12:15] == pytest.approx(inside, abs=1e-6)
    assert inside[2] - potential[-1] > 0.01  # the last F ion has fewer neighbours


def structure(name="N_top", bulk="Fe_bulk", overlayers=True):
    """Return c(2x2) N on Fe(100) for cleedpy."""
    data = {
        "unit_cell": {"a1": [2.866, 0, 0], "a2": [0, 2.866, 0], "a3": [1.433, 1.433, -1.433]},
        "superstructure_matrix": {"m1": [1, 1], "m2": [-1, 1]},
        "bulk_layers": [{"phase_file": bulk, "position": [0, 0, 0]}],
        "overlayers": [{"phase_file": name, "position": [1.433, 1.433, 1.2]}] if overlayers else [],
    }
    return json.dumps(data)


@pytest.mark.parametrize("ending", ["json", "yaml"])
def test_three_formats_of_one_surface(library, folder, ending):
    """The reader of a structured file adds atoms of the bulk to the slab. They keep the phases of the bulk."""
    if ending == "yaml":
        pytest.importorskip("yaml")
    cell = "a1: 2.866 0 0\na2: 0 2.866 0\na3: 1.433 1.433 -1.433\nm1: 1 1\nm2: -1 1\n"
    (folder / "x.bul").write_text(cell + "pb: Fe_bulk 0 0 0\n")
    (folder / "x.inp").write_text("po: N_top 1.433 1.433 1.2\n")
    options = ["-f", "cleed", "-r", "20", "300", "20"]
    assert run(*options, bulk="x.bul", slab="x.inp") == 0
    expected = {name: (folder / (name + ".phs")).read_text().split("\n")[1:] for name in ("N_top", "Fe_bulk")}

    (folder / ("x." + ending)).write_text(structure())
    assert run("--input", "x." + ending, *options, bulk=None) == 0
    for name, lines in expected.items():
        assert (folder / (name + ".phs")).read_text().split("\n")[1:] == lines
    os.remove("N_top.phs")
    (folder / ("x." + ending)).write_text(structure(overlayers=False))
    assert run("--input", "x." + ending, *options, bulk=None) == 0
    assert read("Fe_bulk.phs")[2][:, :8] == pytest.approx(
        np.array([[float(line[7 * l : 7 * l + 7]) for l in range(8)] for line in expected["Fe_bulk"][1::2]]), abs=1e-4
    )
    assert not os.path.exists("N_top.phs")


@pytest.mark.parametrize("order", [1, -1])
def test_one_name_for_different_atoms_of_the_bulk(library, folder, capsys, order):
    """The two Fe atoms have other distances to the O atom. The note is there for a name without an atom in the slab."""
    lines = ["pb: Fe 0 0 0", "pb: Fe 1.92 1.92 -1.92"][::order]
    (folder / "x.bul").write_text(
        "\n".join(["a1: 3.84 0 0", "a2: 0 3.84 0", "a3: 0 0 -3.84", *lines, "pb: O 1.92 0 0"])
    )
    (folder / "x.inp").write_text("po: N 0 0 2.3\n")
    assert run("-f", "cleed", "-r", "20", "300", "20", "-l", "9", bulk="x.bul", slab="x.inp") == 0
    text = " ".join(capsys.readouterr().out.split())
    assert "Atoms with the name 'Fe' have different neighbours" in text
    assert "Atoms with the name 'O'" not in text


# ---------------------------------------------------------------------------------------------------------------------
# a run which fails


@pytest.mark.parametrize(
    "target, last",
    [
        (["-t", "."], "Ni_BVH.phs"),
        (["-t", "work", "-S", "store", "-f", "viperleed"], os.path.join("store", "PHASESHIFTS")),
        (["-t", "work"], "Ni_BVH.phs"),
    ],
)
def test_failure_at_the_last_file_changes_nothing(library, folder, monkeypatch, capsys, target, last):
    """All new files take the places of the old ones together."""
    options = ["-f", "cleed", "-r", "20", "60", "20", *target]
    (folder / "store").mkdir()
    assert run(*options) == 0
    before = contents(folder)

    replace = os.replace

    def fail(source, name):
        if os.path.realpath(name) == os.path.realpath(folder / last) and source.endswith(".new"):
            raise OSError(28, "No space left on device", str(name))
        return replace(source, name)

    monkeypatch.setattr(os, "replace", fail)
    assert run(*options, "-r", "20", "80", "20") == 2
    assert "No space left" in capsys.readouterr().err
    assert contents(folder) == before


def contents(folder):
    """Return {name: content} for all files."""
    return {str(path.relative_to(folder)): path.read_bytes() for path in folder.rglob("*") if path.is_file()}


@pytest.mark.parametrize(
    "wrong",
    [["--exchange", "2"], ["--atom-model", "x"], ["--lmax-tolerance", "3"], ["-l", "99"], ["-r", "20", "10", "5"]],
)
def test_wrong_option_is_found_before_a_file_is_read(library, folder, monkeypatch, capsys, wrong):
    """There is no conversion of a structured file, and the old files stay."""
    (folder / "x.json").write_text(structure())
    (folder / "x_bulk.i").write_text("mine")
    before = contents(folder)
    reader = mock.Mock(side_effect=AssertionError)
    monkeypatch.setattr(Converter, "import_cleedpy_input", reader)
    assert run("--input", "x.json", "-t", ".", *wrong, bulk=None) == 2
    assert not reader.called
    assert re.search("must be|not known|not possible", capsys.readouterr().err)
    assert contents(folder) == before


def test_structured_file_is_read_once(library, folder):
    """Its highest l and its energies are used, and an option goes before them. There are no cluster files."""
    data = json.loads(structure())
    data.update(maximum_angular_momentum=7, energy_range={"initial": 20.0, "final": 80.0, "step": 20.0})
    (folder / "x.json").write_text(json.dumps(data))
    with mock.patch.object(Converter, "_load_structured_input", wraps=Converter._load_structured_input) as reader:
        assert run("--input", "x.json", "-t", "work", bulk=None) == 0
    assert reader.call_count == 1
    assert not [name for name in os.listdir("work") if name.endswith(".i")]
    _, energies, phases = read("N_top.phs")
    assert (round(energies[-1]), phases.shape) == (100, (5, 8))  # CLEED needs them 8 eV higher
    assert run("--input", "x.json", bulk=None, backend=()) == 0  # the old programs are not there
    assert np.array_equal(read("N_top.phs")[2], phases)
    assert run("--input", "x.json", "-l", "5", "-r", "20", "60", "10", bulk=None) == 0
    assert read("N_top.phs")[2].shape == (5, 6)


@pytest.mark.parametrize("missing", ["free_atom", "phases", "PhaseShiftError"])
def test_another_version_of_the_library(folder, monkeypatch, capsys, missing):
    """One line says which version is needed."""
    names = ("free_atom", "configuration", "Atom", "Site", "crystal", "Potential", "phases", "PhaseShiftError")
    module = types.ModuleType("phaseshifts_core")
    for name in (*names, "PhaseShiftWarning"):
        if name != missing:
            setattr(module, name, ValueError)
    monkeypatch.setitem(sys.modules, "phaseshifts_core", module)
    before = contents(folder)
    assert run() == 1
    message = capsys.readouterr().err
    assert message.count("\n") == 1
    assert "has no %s" % missing in message
    assert core.NEEDED in message
    assert contents(folder) == before


# ---------------------------------------------------------------------------------------------------------------------
# automatic lmax for wide spheres


def potassium(folder):
    """Write bcc K. Its spheres are so wide that the phases need more than l = 18."""
    (folder / "k.i").write_text(cluster(5.328, [("K", 19, 0, 4.2, [(0, 0, 0), (0.5, 0.5, 0.5)])]))


def test_tolerance_which_viperleed_cannot_reach(library, folder, capsys):
    """The run ends with the largest l and says which phases are left out."""
    potassium(folder)
    with pytest.warns(UserWarning, match="ViPErLEED reads at most l = 18") as caught:
        assert run("-f", "viperleed", "-r", "100", "600", "100", bulk="k.i", slab="k.i") == 0
    text = str(caught[-1].message)
    assert "0.001 rad is not reached" in text
    assert "'K' needs l = 27" in text
    left_out = float(text.split("up to ")[1].split(" rad")[0])
    assert 0.03 < left_out < 0.04
    assert os.path.exists("PHASESHIFTS")


def test_tolerance_at_1000_ev_for_cleed(library, folder):
    """CLEED reads 255 characters of a line, and so all phases up to l = 35."""
    potassium(folder)
    with warnings.catch_warnings():
        warnings.simplefilter("error")
        assert run("-f", "cleed", "-r", "100", "1000", "100", bulk="k.i", slab="k.i") == 0
    phases = read("K.phs")[2]
    assert 30 < phases.shape[1] - 1 <= 35
    assert abs(turns_removed(phases[-1, -1])) < 0.002
    with open("K.phs") as stream:
        assert max(len(line) for line in stream) <= 255


# ---------------------------------------------------------------------------------------------------------------------
# against the programs of Barbieri and Van Hove


@pytest.mark.needs_programs
@pytest.mark.parametrize("name", ["Al", "Cu", "MgO"])
def test_same_phases_as_the_old_programs(library, tmp_path, monkeypatch, name):
    """With the same atom model, exchange factor and radii both ways agree within 0.0026 rad from 20 to 300 eV."""
    monkeypatch.chdir(tmp_path)
    crystals = {
        "Al": cluster(4.0495, [("Al", 13, 0, 2.6, FCC)]),
        "Cu": cluster(3.615, [("Cu", 29, 0, 2.4, FCC)]),
        "MgO": mgo(),
    }
    (tmp_path / "x.i").write_text(crystals[name])
    options = ["-f", "cleed", "-r", "20", "300", "20", "-l", "8"]
    names = {"Al": ["Al"], "Cu": ["Cu"], "MgO": ["Mg", "O"]}[name]
    assert run(*options, "--backend", "bvh", bulk="x.i", slab="x.i") == 0
    old = [read(atom + ".phs") for atom in names]
    assert run(*options, "--atom-model", "hartree_fock", bulk="x.i", slab="x.i") == 0
    for atom, (_, energies, phases) in zip(names, old):
        _, new_energies, new = read(atom + ".phs")
        assert np.array_equal(new_energies, energies)
        assert np.abs(new - phases).max() < 0.003  # with the same branch
