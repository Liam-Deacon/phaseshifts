import os
import re
import warnings
from copy import deepcopy
from types import SimpleNamespace

import numpy as np
import pytest

from phaseshifts import atorb, bvh, model, phsh
from phaseshifts.tools import debye


def test_calculate_mtz_accepts_existing_output_folder(monkeypatch, tmp_path):
    """WindowsError is only defined on Windows, so other systems stopped with a NameError."""
    cluster_file = tmp_path / "cluster.i"
    atomic_file = tmp_path / "atomic.i"
    output_file = tmp_path / "mufftin.i"
    cluster_file.write_text("cluster")
    atomic_file.write_text("atomic")

    def fake_cavpot(mtz, slab, atomic, cluster, mufftin, output, info):
        output_file.write_text("muffin-tin")
        return -1.5

    monkeypatch.setattr(model, "libphsh", SimpleNamespace(cavpot=fake_cavpot))
    mtz_model = model.MTZ_model(model.Unitcell(1, 2, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[model.Atom("Ni")])

    result = mtz_model.calculate_MTZ(
        cluster_file=str(cluster_file), atomic_file=str(atomic_file), slab=False, output_file=str(output_file)
    )

    assert result == str(output_file)
    assert mtz_model.mtz == -1.5


def test_calculate_mtz_stops_without_output_folder(monkeypatch, tmp_path):
    """Every error was ignored, so the Fortran program started and stopped the whole process."""
    for name in ("cluster.i", "atomic.i", "file"):
        (tmp_path / name).write_text("text")

    def fake_cavpot(*args):
        raise AssertionError("cavpot was started")

    monkeypatch.setattr(model, "libphsh", SimpleNamespace(cavpot=fake_cavpot))
    mtz_model = model.MTZ_model(model.Unitcell(1, 2, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[model.Atom("Ni")])

    with pytest.raises(OSError):
        mtz_model.calculate_MTZ(
            cluster_file=str(tmp_path / "cluster.i"),
            atomic_file=str(tmp_path / "atomic.i"),
            output_file=str(tmp_path / "file" / "mufftin.i"),
        )


def test_element_with_an_unknown_name_comes_from_the_number_of_protons():
    """The examples for gold have the name GOLDxxx, and the command line stopped with a KeyError."""
    folder = os.path.join(os.path.dirname(model.__file__), "examples", "input_files")
    mtz_model = model.MTZ_model(model.Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])

    mtz_model.load_from_file(os.path.join(folder, "cluster_Au_r3xr3_Cl_1.8.i"))

    assert [(atom.element.symbol, atom.tag) for atom in mtz_model.unique_atoms] == [
        ("Au", "A"),
        ("Au", "B"),
        ("Cl", "C"),
    ]


@pytest.mark.needs_programs
@pytest.mark.parametrize(
    "cluster, atomic, count, zero",  # these cells have a wide vacuum, so the zero is not far from 0
    [
        ("cluster_pseudoNi.i", "atomic_pseudoNi.i", 3, -0.18),  # NICKEL had no tag
        ("cluster_Au_r3xr3_Cl_2.0.i", "atomic_Au_r3xr3_Cl.i", 3, -0.10),
        ("cluster_Au_r3xr3_I_2.0.i", "atomic_Au_r3xr3_I.i", 3, -0.11),
        ("cluster_Ni_1x7_on_W.i", "atomic_Ni_1x7_on_w.i", 23, -0.18),  # the numbers were not in their columns
    ],
)
def test_shipped_examples_can_be_calculated(tmp_path, cluster, atomic, count, zero):
    if count > 10 and "larger-cells" not in bvh.installed()["corrections"]:
        pytest.skip("more than 10 types of atoms, the correction larger-cells was left out")
    folder = os.path.join(
        os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "phaseshifts/examples/input_files"
    )
    cluster, atomic = [os.path.join(folder, name) for name in (cluster, atomic)]
    mtz_model = model.MTZ_model(model.Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])

    mtz_model.load_from_file(cluster)
    outputs = [str(tmp_path / name) for name in ("mufftin.d", "bmtz.o", "info.txt")]
    found = model.libphsh.cavpot("", 0, atomic, cluster, *outputs)

    assert len(mtz_model.unique_atoms) == count
    assert found == pytest.approx(zero, abs=0.03)


def test_types_with_the_same_tag_get_one_final_tag_in_all_files(tmp_path):
    """Only the cluster file had the new tag, so the phase files of both types had the same name."""
    atoms = [
        model.Atom("Re", [0.0, 0.0, 0.0], tag="same", radius=1.3),
        model.Atom("Re", [0.0, 0.0, 2.0], tag="same", radius=1.4),
        model.Atom("Re", [0.0, 0.0, 4.0], tag="same_1", radius=1.4),
        model.Atom("Re", [0.0, 0.0, 6.0], tag="same", radius=1.4),
    ]
    mtz_model = model.MTZ_model(model.Unitcell(3, 9, [[3, 0, 0], [0, 3, 0], [0, 0, 9]]), atoms=atoms)
    cluster_file = tmp_path / "cluster.i"

    mtz_model.label_types()
    mtz_model.gen_input(filename=str(cluster_file))

    tags = [line.split()[1] for line in cluster_file.read_text().splitlines() if line.startswith("Rhenium")]
    assert len(set(tags)) == 3
    assert [atom.tag for atom in mtz_model.unique_atoms] == tags
    assert [tags.index(atom.tag) for atom in mtz_model.atoms] == [0, 1, 2, 1]

    mtz_model.load_from_file(str(cluster_file))
    assert [atom.tag for atom in mtz_model.unique_atoms] == tags


@pytest.mark.parametrize("nh", [10, -1])
def test_gen_input_does_not_change_the_tags_or_the_list_of_atoms(tmp_path, nh):
    """The second atom got the tag Ni_1. After an error the model had copies of the atoms."""
    atoms = [model.Atom("Ni", [0.0, 0.0, 0.0], radius=1.15), model.Atom("Ni", [0.0, 0.0, 212.6], radius=1.14)]
    before = [(repr(atom), list(atom.coordinates)) for atom in atoms]
    mtz_model = model.MTZ_model(model.Unitcell(2, 5.2, [[2, 0, 0], [0, 2, 0], [0, 0, 5.2]]), atoms=atoms)

    try:
        mtz_model.gen_input(filename=str(tmp_path / "cluster.i"), nh=nh)
    except ValueError:
        assert nh == -1

    assert [(repr(atom), list(atom.coordinates)) for atom in atoms] == before
    assert all(first is second for first, second in zip(mtz_model.atoms, atoms))
    if nh == 10:
        text = (tmp_path / "cluster.i").read_text()
        assert "Nickel Ni " in text and "Nickel Ni_1 " in text


def test_gen_atomic_has_one_density_for_each_type(tmp_path):
    """The muffin-tin program reads one density for each type, but the file had one for each atom."""
    for symbol in ("Ni", "Cu"):
        (tmp_path / ("at_%s.i" % symbol)).write_text(symbol + "\n")
    atoms = [model.Atom(symbol) for symbol in ("Ni", "Ni", "Cu", "Ni")]
    mtz_model = model.MTZ_model(model.Unitcell(1, 2, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=atoms)

    atomic_file = mtz_model.gen_atomic(input_dir=str(tmp_path), output_file=str(tmp_path / "atomic.i"))

    with open(atomic_file) as handle:
        assert handle.read().split() == ["Ni", "Cu"]


@pytest.mark.parametrize(
    "options, equal",
    [
        ({"tag": "Ni_1"}, True),
        ({"tag": "Ni_1", "coordinates": [1.0, 0.0, 0.0]}, True),  # the place does not belong to the type
        ({"tag": "Ni_2"}, False),
        ({"tag": "Ni_1", "radius": 1.0}, False),
        ({"tag": "Ni_1", "valence": 2.0}, False),
    ],
)
def test_atoms_are_equal_if_their_hash_is_equal(options, equal):
    """'==' ignored the tag, but the hash used it. The members of a set depended on the values of the hashes."""
    atom, other = model.Atom("Ni", tag="Ni_1"), model.Atom("Ni", **options)

    assert (atom == other) is equal
    assert (atom != other) is not equal
    assert hash(atom) == hash(other) or not equal
    assert len({atom, other}) == (1 if equal else 2)


def write_cluster(folder, atoms, basis=((3.0, 0.0, 0.0), (0.0, 3.0, 0.0), (0.0, 0.0, 12.0))):
    """Write a cluster file for (element, x, y, z) in Angstroms."""
    filename = str(folder / "cluster.i")
    unitcell = model.Unitcell(3, 12, [list(vector) for vector in basis])
    model.MTZ_model(
        unitcell, atoms=[model.Atom(atom[0], coordinates=list(atom[1:]), valence=0) for atom in atoms]
    ).gen_input(filename=filename)
    return filename


SKEW_CELL = ((3.0, 0.0, 0.0), (30.0, 3.0, 0.0), (0.0, 0.0, 12.0))


@pytest.mark.parametrize(
    "atoms, distance, options",
    [
        ([("Ni", 0, 0, 0), ("Ni", 1.5, 1.5, 2)], None, {}),
        ([("Ni", 0, 0, 0), ("Ni", 0, 0, 0.95)], "0.95", {}),
        ([("Ni", 0, 0, 0), ("Cu", 0, 0, 11.5)], "0.50", {}),  # an image in the next slab
        ([("Ni", 0, 0, 0), ("Cu", 30.3, -60.4, 24)], "0.50", {}),  # many cells away
        ([("Ni", 0, 0, 0), ("Cu", 0, 2.5, 0)], "0.50", {"basis": SKEW_CELL}),  # ten cells away
        ([("Ni", 0, 0, 0)], "0.90", {"basis": ((3, 0, 0), (0, 0.9, 0), (0, 0, 12))}),  # the image of the same atom
        ([("Ni", 0, 0, 0)], "no volume", {"basis": ((3, 0, 0), (6, 0, 0), (0, 0, 12))}),
        ([("C", 0, 0, 0), ("O", 0, 0, 1.13)], None, {}),
        ([("O", 0, 0, 0), ("H", 0, 0, 0.96)], None, {}),
        ([("H", 0, 0, 0), ("H", 0, 0, 0.74)], None, {}),
        ([("O", 0, 0, 0), ("H", 0, 0, 0.45)], "0.45", {}),
    ],
)
def test_atoms_of_a_cluster_file_need_a_distance(tmp_path, atoms, distance, options):
    filename = write_cluster(tmp_path, atoms, **options)

    if distance is None:
        model.check_cluster_file(filename)
    else:
        with pytest.raises(model.CoordinatesError, match=distance):
            model.check_cluster_file(filename)


@pytest.mark.parametrize(
    "atoms, message",
    [
        ([("C", 0, 0, 0), ("C", 0, 0, 1.55)], None),  # the radius is 0.77 Angstroms
        ([("C", 0, 0, 0), ("C", 0, 0, 1.40)], "overlap: C and C by 0.14 Angstroms$"),
        (
            [("C", 0, 0, 0), ("C", 0, 0, 1.44), ("C", 0, 0, 2.84), ("O", 0, 0, 4.04)],
            "overlap: C and C by 0.14 Angstroms, C and O by 0.30 Angstroms$",
        ),
        ([("Ni", 0, 0, 0), ("Ni", 0, 0, 10.0)], "overlap: Ni and Ni by 0.30 Angstroms$"),  # an image, radius 1.15
    ],
)
def test_overlapping_spheres_give_a_warning(tmp_path, atoms, message):
    filename = write_cluster(tmp_path, atoms)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model.check_cluster_file(filename)

    assert len(caught) == (1 if message else 0)
    if message:
        assert re.search(message, str(caught[0].message))


def read_cell(filename):
    """Return the basis vectors and the sites of a cluster file in units of a. The program reads eight columns."""
    lines = [line.split("#")[0].rstrip().ljust(24) for line in open(filename)]
    cell = [[float(line[i : i + 8]) for i in (0, 8, 16)] for line in lines[2:5]]
    return cell, [[float(line[i : i + 8]) for i in (0, 8, 16)] for line in lines[8:] if line.count(".") == 3]


@pytest.mark.parametrize(
    "third, sites, expected_third, expected_sites",
    [
        ([0, 0, -6.0], [[78.0, -2.0, -12.0]], [0, 0, -3.0], [[39.0, -1.0, -6.0]]),  # without a change
        ([0, 0, 60.0], [[0, 0, 29.0], [1.0, 0, -29.0]], [0, 0, 30.0], [[0, 0, 14.5], [0.5, 0, 15.5]]),
        ([0, 0, -30.0], [[0, 0, 0], [0, 0, -20.0]], [0, 0, 15.0], [[0, 0, 0], [0, 0, 5.0]]),
        ([0, 0, -6.0], [[-78.0, 0, 0], [300.5, 0, 0]], [0, 0, 3.0], [[0, 0, 0], [0.25, 0, 0]]),
    ],
)
def test_all_sites_fit_into_the_cluster_file(tmp_path, third, sites, expected_third, expected_sites):
    """Numbers below -9.9999 needed nine columns, so the program stopped with an error or read other numbers."""
    unitcell = model.Unitcell(2.0, abs(third[2]), [[2.0, 0, 0], [0, 2.0, 0], third])
    atoms = [model.Atom("Ni", coordinates=site) for site in sites]

    model.MTZ_model(unitcell, atoms=atoms).gen_input(filename=str(tmp_path / "cluster.i"))

    cell, places = read_cell(str(tmp_path / "cluster.i"))
    assert cell == [[1.0, 0, 0], [0, 1.0, 0], expected_third]
    assert places == expected_sites


@pytest.mark.parametrize("second, third", [([0, 2.0, 0], [0, 900.0, 4.0]), ([901.7, 2.0, 0], [0, 0, 4.0])])
def test_basis_vectors_which_do_not_fit_into_the_cluster_file(tmp_path, second, third):
    """With four decimals the crystal is another one for a vector such as a2 + 450 a1."""
    unitcell = model.Unitcell(max(2.0, second[0]), 4.0, [[2.0, 0, 0], second, third])

    with pytest.raises(ValueError, match="too long or too oblique for the input file"):
        model.MTZ_model(unitcell, atoms=[model.Atom("Ni")]).gen_input(filename=str(tmp_path / "cluster.i"))


@pytest.mark.parametrize(
    "valences, charge",
    [
        ([0.0, 0.0], None),
        ([2.0, -1.0], None),
        ([0.6667, -0.3333], None),
        ([0.67, -0.33], "+0.0100"),
        ([0.01, 0.0], "+0.0100"),
        ([-2.0, 0.0], "-2.0000"),
        ([0.0, 1.0], "+2.0000"),
    ],
)
def test_charged_cell_gives_a_warning(tmp_path, valences, charge):
    """The phases for Cu with the valence 2 on Ni(111) changed by 1.56 rad with the distance of the slabs."""
    atoms = [
        model.Atom(element, coordinates=[0.0, 0.0, z], valence=valence)
        for element, z, valence in [("O", 0.0, valences[0]), ("Ni", 3.0, valences[1]), ("Ni", 6.0, valences[1])]
    ]
    filename = str(tmp_path / "cluster.i")
    unitcell = model.Unitcell(3, 16, [[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 16.0]])
    model.MTZ_model(unitcell, atoms=atoms).gen_input(filename=filename)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model.check_cluster_file(filename)

    assert len(caught) == (1 if charge else 0)
    if charge:
        assert "is %s, but the unit cell must be neutral" % charge in str(caught[0].message)


def nickel_oxide(folder, nickel, oxygen):
    """Write the cluster file of a cell with one Ni and one O, and return its name."""
    atoms = [
        model.Atom("Ni", coordinates=[0.0, 0.0, 0.0], tag="Ni", radius=1.1, valence=nickel),
        model.Atom("O", coordinates=[0.0, 0.0, 2.1], tag="O", radius=0.8, valence=oxygen),
    ]
    unitcell = model.Unitcell(3, 4.2, [[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.2]])
    filename = str(folder / "cluster.i")
    model.MTZ_model(unitcell, atoms=atoms).gen_input(filename=filename)
    return filename


def test_valences_have_the_usual_sign_in_the_model_and_the_other_one_in_the_file(tmp_path):
    """The program adds electrons for a positive number, so Ni_+2 and O_-2 gave O two electrons less than neutral O."""
    filename = nickel_oxide(tmp_path, 2, -2.0)

    with open(filename) as handle:
        lines = [line for line in handle if "added electrons" in line]
    assert [float(line.split()[2]) for line in lines] == [-2.0, 2.0]
    loaded = model.MTZ_model(model.Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # the file is from us, so its sign is known
        loaded.load_from_file(filename)
    assert [(atom.tag, atom.valence) for atom in loaded.atoms] == [("Ni", 2.0), ("O", -2.0)]
    with open(nickel_oxide(tmp_path, 0, 0.0)) as handle:
        text = handle.read()
    assert "-0.0000  2.0" not in text and "added electrons" not in text


def test_warning_about_the_sign_in_a_file_from_the_user(tmp_path):
    filename = nickel_oxide(tmp_path, 2, -2.0)
    with open(filename) as handle:
        text = handle.read()
    with open(filename, "w") as handle:
        handle.write(text.replace("added electrons", "valence"))  # like the older versions
    loaded = model.MTZ_model(model.Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])

    with pytest.warns(UserWarning, match="as additional electrons"):
        loaded.load_from_file(filename)

    assert [atom.valence for atom in loaded.atoms] == [2.0, -2.0]


@pytest.mark.needs_programs
def test_an_ion_with_a_negative_valence_has_more_electrons(tmp_path):
    """r V(r) at the nucleus is -2 Z, and each added electron changes it by +2 in this program."""
    first = []
    for charge in (0.0, 2.0):
        filename = nickel_oxide(tmp_path, charge, -charge)
        densities = [atorb.Atorb.calculate_Q_density(element=name, output_dir=str(tmp_path)) for name in ("Ni", "O")]
        atomic = str(tmp_path / "atomic.i")
        with open(atomic, "w") as handle:
            for name in densities:
                with open(name) as density:
                    handle.write(density.read())
        with warnings.catch_warnings():
            warnings.simplefilter("error")
            warnings.filterwarnings("ignore", "Atoms with a charge")
            model.libphsh.cavpot("", 0, atomic, filename, *[str(tmp_path / name) for name in "mbi"])
        with open(str(tmp_path / "m")) as handle:
            tables = re.findall(r"(?m)^ *\d+ +[\d.]+ *\d+ *\n *(-\S+?E[-+]\d\d)", handle.read())
        first.append([float(number) for number in tables])

    assert first[0] == pytest.approx([-56.0, -16.0], abs=0.1)
    assert first[1] == pytest.approx([-60.0, -12.0], abs=0.1)


@pytest.mark.parametrize("valence, x", [("nan", 0.0), ("inf", 0.0), ("0.0", "nan")])
def test_numbers_which_are_not_finite_are_refused(tmp_path, valence, x):
    """A valence nan gave phases of pi/2 for all energies without a message."""
    filename = str(tmp_path / "cluster.i")
    unitcell = model.Unitcell(3, 16, [[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 16.0]])
    model.MTZ_model(unitcell, atoms=[model.Atom("Ni")]).gen_input(filename=filename)
    with open(filename) as handle:
        lines = handle.read().splitlines()
    lines[7:9] = ["1 28.0 %s 2.1739" % valence, "%s 0.0 0.0" % x]
    with open(filename, "w") as handle:
        handle.write("\n".join(lines) + "\n")
    atom = model.Atom("Ni", coordinates=[float(x), 0.0, 0.0], valence=float(valence))

    with pytest.raises(ValueError, match="of 'Ni' must be finite numbers"):
        model.check_cluster_file(filename)
    with pytest.raises(ValueError, match="of 'Ni' must be finite numbers"):
        model.MTZ_model(unitcell, atoms=[atom]).gen_input(filename=str(tmp_path / "new.i"))
    assert not (tmp_path / "new.i").exists()


@pytest.mark.parametrize("radius", [0.0, -1.0, 0.00001, float("nan"), float("inf")])
def test_radius_must_be_above_zero(tmp_path, radius):
    unitcell = model.Unitcell(3, 16, [[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 16.0]])

    with pytest.raises(ValueError, match="radius of 'Ni' must be above zero"):
        model.MTZ_model(unitcell, atoms=[model.Atom("Ni", radius=radius)]).gen_input(filename=str(tmp_path / "new.i"))

    assert not (tmp_path / "new.i").exists()


@pytest.mark.parametrize("nh, second", [(0, "Cu"), (-1, "Cu"), (-1, None)])
def test_nh_must_be_above_zero(tmp_path, nh, second):
    """The muffin-tin zero was 0.0 for nh = 0 and more than one type of atoms."""
    unitcell = model.Unitcell(3, 16, [[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 16.0]])
    atoms = [model.Atom("Ni")] + ([model.Atom(second, coordinates=[0.0, 0.0, 2.5])] if second else [])
    filename = tmp_path / "cluster.i"

    with pytest.raises(ValueError, match="needs nh above 0, not %i" % nh):
        model.MTZ_model(unitcell, atoms=atoms).gen_input(filename=str(filename), nh=nh)
    assert not filename.exists()

    model.MTZ_model(unitcell, atoms=atoms).gen_input(filename=str(filename), nh=10)
    model.check_cluster_file(str(filename))
    filename.write_text(filename.read_text().replace("  10 ", "%4i " % nh))
    with pytest.raises(ValueError, match="needs nh above 0, not %i" % nh):
        model.check_cluster_file(str(filename))


def test_nh_can_be_zero_for_one_type_of_atoms(tmp_path):
    unitcell = model.Unitcell(3, 3, [[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 3.0]])
    filename = str(tmp_path / "cluster.i")

    model.MTZ_model(unitcell, atoms=[model.Atom("Ni")]).gen_input(filename=filename, nh=0)

    model.check_cluster_file(filename)


def test_gen_input_does_not_change_the_atoms(tmp_path):
    """The model got copies of its atoms, and the atoms of the caller were moved into one unit cell."""
    atoms = [model.Atom("Ni"), model.Atom("Ni", coordinates=[-78.0, 0.0, 2.6])]
    unitcell = model.Unitcell(2.6, 5.2, [[2.6, 0.0, 0.0], [0.0, 2.6, 0.0], [0.0, 0.0, 5.2]])
    mtz_model = model.MTZ_model(unitcell, atoms=atoms)

    mtz_model.gen_input(filename=str(tmp_path / "cluster.i"))

    assert [list(atom.coordinates) for atom in atoms] == [[0.0, 0.0, 0.0], [-78.0, 0.0, 2.6]]
    assert all(atom is other for atom, other in zip(mtz_model.atoms, atoms))


HEXAGONAL = [[3.0, 0.0, 0.0], [-1.5, 1.5 * 3**0.5, 0.0], [0.0, 0.0, 4.9]]
CELLS = {
    "cubic": [[3.52, 0.0, 0.0], [0.0, 3.52, 0.0], [0.0, 0.0, 3.52]],
    "face-centred": [[0.0, 1.76, 1.76], [1.76, 0.0, 1.76], [1.76, 1.76, 0.0]],
    "tetragonal": [[3.0, 0.0, 0.0], [0.0, 3.0, 0.0], [0.0, 0.0, 4.2]],
    "orthorhombic": [[2.8, 0.0, 0.0], [0.0, 3.4, 0.0], [0.0, 0.0, 5.1]],
    "hexagonal": HEXAGONAL,
    "slab": HEXAGONAL[:2] + [[0.0, 0.0, 25.0]],
}


def empty_model():
    return model.MTZ_model(model.Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])


@pytest.mark.parametrize("name", sorted(CELLS))
def test_a_model_is_the_same_after_it_is_written_and_read(tmp_path, name):
    """The basis and the positions were in units of a after the reading, the radii in Bohr. The next file was wrong."""
    basis = CELLS[name]
    middle = [sum(vector[i] for vector in basis) / 2 for i in range(3)]
    atoms = [
        model.Atom("Ni", coordinates=[0.0, 0.0, 0.0], tag="Ni", radius=1.15, valence=2.0),
        model.Atom("O", coordinates=middle, tag="O", radius=0.62, valence=-2.0),
    ]
    length, height = [sum(x**2 for x in basis[i]) ** 0.5 for i in (0, 2)]
    written = model.MTZ_model(model.Unitcell(length, height, basis), atoms=atoms)
    files = [str(tmp_path / file) for file in ("1.i", "2.i", "3.i")]
    written.gen_input(filename=files[0])

    models = []
    for old, new in zip(files, files[1:]):
        models.append(empty_model())
        models[-1].load_from_file(old)
        models[-1].gen_input(filename=new)

    for loaded in models:
        cell = loaded.unitcell
        assert [cell.a, cell._a] == pytest.approx([length, length / 0.529], abs=1e-3)
        assert [cell.c, cell._c] == pytest.approx([height, height / 0.529], abs=2e-3)
        for vector, expected in zip(cell.basis, basis):
            assert vector == pytest.approx(expected, abs=2e-3)
        for atom, expected in zip(loaded.atoms, atoms):
            assert atom.coordinates == pytest.approx(expected.coordinates, abs=2e-3)
            assert atom._coordinates == pytest.approx([x / 0.529 for x in expected.coordinates], abs=2e-3)
            assert (atom.tag, atom.valence) == (expected.tag, expected.valence)
            assert atom.radius == pytest.approx(expected.radius, abs=1e-4)
    texts = [open(file).read() for file in files]
    assert texts[0] == texts[1] == texts[2]


def test_a_file_with_another_unit_of_length_is_the_same_after_it_is_read_and_written(tmp_path):
    """The unit is free. Here it is the cubic constant of Ni, and in the file of a user it can also be 1 Bohr."""
    text = """Ni
  6.6540                         # a lattice parameter distance in Bohr radii
  0.5000  0.5000  0.0000         # vectors of the unit cell in units of a
  0.5000  0.0000  0.5000
  0.0000  0.5000  0.5000         # the last one gives the height of the cell
   1                             # groups of equivalent atoms
Nickel Ni                        # element, name tag
   1 28.0000  0.0000  2.3500     # number of these atoms, Z, valence, radius in Bohr radii
  0.0000  0.0000  0.0000         # position in units of a
   2                             # nform: 2 rel, 1 wil, 0 cav
  0.7200                         # alpha of the exchange
  10                             # nh of the muffin-tin zero
"""
    (tmp_path / "1.i").write_text(text)
    loaded = empty_model()
    loaded.load_from_file(str(tmp_path / "1.i"))
    loaded.gen_input(filename=str(tmp_path / "2.i"), header="Ni")
    assert loaded.unitcell.basis[0] == pytest.approx([1.76, 1.76, 0.0], abs=1e-4)
    assert loaded.atoms[0].radius == pytest.approx(1.2432, abs=1e-4)
    assert [line.split("#")[0].split() for line in (tmp_path / "2.i").read_text().splitlines()] == [
        line.split("#")[0].split() for line in text.splitlines()
    ]


def test_the_height_of_a_bulk_cell_from_cleed_is_in_angstroms(tmp_path):
    (tmp_path / "Ni111.bul").write_text("a1: 1.245 -2.1564 0\na2: 1.245 2.1564 0\na3: 0 0 -6.099\npb: Ni 0 0 0\n")
    loaded = empty_model()
    loaded.load_from_file(str(tmp_path / "Ni111.bul"))
    assert [loaded.unitcell.c, loaded.unitcell._c] == pytest.approx([6.099, 6.099 / 0.529])


def test_add_atom_uses_the_other_values():
    """There was a TypeError for each call."""
    mtz_model = empty_model()
    mtz_model.add_atom("Ni", [0.0, 0.0, 1.0], radius=1.1, valence=2)
    assert [(a.tag, a.coordinates, a.radius, a.valence) for a in mtz_model.atoms] == [("Ni", [0.0, 0.0, 1.0], 1.1, 2)]


def test_atoms_without_coordinates_do_not_share_them():
    first, second = model.Atom("Cu"), model.Atom("Ni")
    first.coordinates[2] = 1.8
    assert second.coordinates == model.Atom("Cu").coordinates == [0.0, 0.0, 0.0]


def unit_cell(height=3.6, **kwargs):
    return model.Unitcell(3.6, height, np.diag([3.6, 3.6, height]), **kwargs)


def crystal(x=1.8, element="Cu", height=3.6):
    return model.MTZ_model(unit_cell(height), [model.Atom("Cu"), model.Atom(element, [x, 1.8, 0.0])])


@pytest.mark.parametrize("kind", [unit_cell, crystal])
def test_each_cell_and_each_model_is_its_own_key(kind):
    """As in the older versions, but there a model was also not equal to itself, and an atom gave an AttributeError."""
    first, second, other = kind(), kind(), kind(height=3.7)
    assert first == first and first != second and first != other
    assert first != model.Atom("Cu") and first != "text"
    assert not first.__neq__(first) and first.__neq__(second)
    results = {first: 1, second: 2, other: 3}
    assert len(results) == 3 and deepcopy(first) not in results
    for changed in (first, getattr(first, "unitcell", first)):
        changed.alpha = 120.0  # the entry was lost
    assert [results[key] for key in (first, second, other)] == [1, 2, 3]


def test_a_model_with_another_exchange_is_another_key():
    """The exchange and nh are not in the text of a model."""
    first, second = crystal(), crystal()
    first.set_exchange(0.7)
    second.set_exchange(1.0)
    assert repr(first) == repr(second) and len({first: "a", second: "b"}) == 2


@pytest.mark.parametrize("digits", [3, 8, 17])
def test_atoms_are_compared_with_all_digits(digits):
    """The text of numbers from numpy depends on the options for printing."""
    with np.printoptions(precision=digits):
        near = np.nextafter(1.28, 2)
        first, second = model.Atom("Cu", radius=np.array(1.28)), model.Atom("Cu", radius=np.array(near))
        same = model.Atom("Cu", [1, 2, 3], radius=1.28, valence=0.0)
        assert first != second and len({first, second}) == 2
        assert first == same and len({first, same}) == 1
    assert {first: 1}[same] == 1 and second not in {first: 1}


def test_not_equal_has_the_name_of_its_argument():
    assert model.Atom("Cu").__ne__(other=model.Atom("Ni")) is True
    assert model.Atom("Cu").__ne__(other=model.Atom("Cu")) is False


@pytest.mark.parametrize("kind", [list, tuple, np.array])
def test_an_atom_and_a_cell_have_their_own_numbers(kind):
    """The coordinates in Bohr radii did not follow if the caller changed the list."""
    place, vectors = kind([1.0, 2.0, 3.0]), [[3.6, 0, 0], [0, 3.6, 0], [0, 0, 3.6]]
    table = np.array([[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]])
    cell = model.Unitcell(3.6, 3.6, vectors)
    part = model.MTZ_model(cell, [model.Atom("Cu", place), model.Atom("Cu", table[0])])
    part.add_atom("Cu", place)
    part.atoms[0].set_coordinates(place)
    if kind is not tuple:
        place[0] = 8.0
    vectors[2][2] = table[0, 0] = 9.0
    for atom in part.atoms:
        assert list(atom.coordinates) == [1.0, 2.0, 3.0]
        assert [value * 0.529 for value in atom._coordinates] == pytest.approx([1.0, 2.0, 3.0])
    assert type(part.atoms[0].coordinates) is type(place) and cell.basis[2][2] == 3.6


@pytest.mark.parametrize("kind", [model.CoordinatesError, phsh.CLIError, debye.CLIError])
def test_the_errors_have_their_old_method(kind):
    assert kind("text").__unicode__() == str(kind("text")) != "text"


def test_number_of_atom_types_in_the_input_file(tmp_path):
    """None stopped with an error, because the method for the number has another name."""
    atoms = [model.Atom("Cu"), model.Atom("Cu", [1.8, 1.8, 0.0]), model.Atom("Ni", [0.0, 0.0, 1.8])]
    crystal = model.MTZ_model(model.Unitcell(3.6, 3.6, [[3.6, 0, 0], [0, 3.6, 0], [0, 0, 3.6]]), atoms)
    texts = []
    for number, options in enumerate(({}, {"nineq_atoms": None}, {"nineq_atoms": 2})):
        crystal.gen_input(filename=str(tmp_path / ("%i.i" % number)), **options)
        texts.append((tmp_path / ("%i.i" % number)).read_text())
    assert texts[0] == texts[1] == texts[2]
    assert texts[0].splitlines()[5].split() == "2 # groups of equivalent atoms".split()


def test_messages_name_the_file_and_the_cause(tmp_path):
    crystal = model.MTZ_model(model.Unitcell(1, 1, [[1, 0, 0], [0, 1, 0], [0, 0, 1]]), atoms=[])
    with pytest.raises(IOError, match="cannot read '.*missing'") as error:
        crystal.get_MTZ(str(tmp_path / "missing"))
    assert isinstance(error.value.__cause__, FileNotFoundError)
    (tmp_path / "bad.i").write_text("title\nx\n")
    with pytest.raises(ValueError, match="malformatted input in '.*bad.i'") as error:
        crystal.load_from_file(str(tmp_path / "bad.i"))
    assert "'x'" in str(error.value.__cause__)


def test_a_warning_shows_the_line_of_the_caller(tmp_path):
    atoms = [model.Atom("Cu", radius=1.5), model.Atom("Cu", [1.8, 1.8, 0.0], radius=1.5)]
    crystal = model.MTZ_model(model.Unitcell(3.6, 3.6, [[3.6, 0, 0], [0, 3.6, 0], [0, 0, 3.6]]), atoms)
    crystal.gen_input(filename=str(tmp_path / "cluster.i"))
    with pytest.warns(UserWarning, match="overlap") as warned:
        model.check_cluster_file(str(tmp_path / "cluster.i"))
    assert warned[0].filename == __file__
