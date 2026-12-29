import json
import os

import pytest

from phaseshifts import phsh
from phaseshifts.leed import Converter


def test_cleedpy_yaml_to_inputs(tmp_path):
    pytest.importorskip("yaml")

    yaml_content = """
system_name: test_structure
unit_cell:
  a1: [1.0, 0.0, 0.0]
  a2: [0.0, 1.0, 0.0]
  a3: [0.0, 0.0, 5.0]
overlayers:
  - phase_file: "Cu_extra.dat"
    position: [0.5, 0.5, 2.5]
bulk_layers:
  - phase_file: "Ni_pot.inp"
    position: [0.0, 0.0, 0.0]
minimum_radius:
  Cu: 1.0
  Ni: 0.9
maximum_angular_momentum: 4
"""
    yaml_path = tmp_path / "input.yml"
    yaml_path.write_text(yaml_content)

    bulk_file, slab_file, metadata = Converter.cleedpy_to_inputs(str(yaml_path), tmp_dir=tmp_path)

    assert os.path.exists(bulk_file)
    assert os.path.exists(slab_file)
    assert metadata["maximum_angular_momentum"] == 4

    # use explicit loader (dependency injection)
    import yaml

    bulk_model, slab_model, parsed = Converter.import_cleedpy_input(str(yaml_path), yaml_loader=yaml.safe_load)
    assert len(bulk_model.atoms) == 1
    assert len(slab_model.atoms) == 2
    assert slab_model.atoms[0].lmax == 4
    assert parsed["system_name"] == "test_structure"


NI111_CU = {
    "unit_cell": {"a1": [1.2450, -2.1564, 0.0], "a2": [1.2450, 2.1564, 0.0], "a3": [0.0, 0.0, -6.0990]},
    "overlayers": [{"phase_file": "Cu_BVH", "position": [1.2450, 0.7188, 2.0330]}],
    "bulk_layers": [
        {"phase_file": "Ni_BVH", "position": [0.0, 0.0, 0.0]},
        {"phase_file": "Ni_BVH", "position": [1.2450, -0.7188, -2.0330]},
        {"phase_file": "Ni_BVH", "position": [1.2450, 0.7188, -4.0660]},
    ],
}


def import_json(folder, **changes):
    """Import the structure NI111_CU with some changes and return the bulk, the slab and the other data."""
    path = folder / "structure.json"
    path.write_text(json.dumps(dict(NI111_CU, **changes)))
    return Converter.import_cleedpy_input(str(path))


def test_structured_input_separates_repeated_slabs(tmp_path):
    """The slab had the length a3 of the bulk, so the Cu atom had the same place as an image of the third Ni atom."""
    bulk_model, slab_model, _ = import_json(tmp_path)

    assert bulk_model.unitcell.basis == [[1.2450, -2.1564, 0.0], [1.2450, 2.1564, 0.0], [0.0, 0.0, -6.0990]]
    assert slab_model.unitcell.basis[:2] == bulk_model.unitcell.basis[:2]
    assert slab_model.unitcell.basis[2] == pytest.approx([0.0, 0.0, 2.0330 + 4.0660 + 10.0])


@pytest.mark.parametrize(
    "m1, m2, area",
    [([1, 0], [0, 1], 1), ([2, 0], [0, 2], 4), ([1, 1], [-1, 2], 3), ([3, 2], [1, 3], 7), ([0, 1], [2, 0], 2)],
)
def test_structured_input_repeats_the_bulk_layers_in_the_surface_cell(tmp_path, m1, m2, area):
    """The bulk cell was enlarged too, and both large cells had only the atoms of one (1x1) cell."""
    bulk_model, slab_model, _ = import_json(tmp_path, superstructure_matrix={"m1": m1, "m2": m2})

    a1, a2 = [NI111_CU["unit_cell"][name] for name in ("a1", "a2")]
    assert bulk_model.unitcell.basis[:2] == [a1, a2]
    assert len(bulk_model.atoms) == 3
    b1, b2, _ = slab_model.unitcell.basis
    assert b1 == pytest.approx([m1[0] * x + m1[1] * y for x, y in zip(a1, a2)])
    assert b2 == pytest.approx([m2[0] * x + m2[1] * y for x, y in zip(a1, a2)])

    places = {}  # places in the surface cell for each height
    for atom in slab_model.atoms:
        x, y, z = atom.coordinates
        places.setdefault((atom.tag, z), []).append(
            [number % 1.0 for number in Converter._coefficients([x, y], b1, b2)]
        )
    assert dict((key, len(value)) for key, value in places.items()) == {
        ("Cu_BVH", 2.0330): 1,
        ("Ni_BVH", 0.0): area,
        ("Ni_BVH", -2.0330): area,
        ("Ni_BVH", -4.0660): area,
    }
    for layer in places.values():
        assert len({tuple(round(number, 3) % 1.0 for number in place) for place in layer}) == len(layer)


@pytest.mark.parametrize("m1, m2", [([1, 1], [1, 1]), ([1.5, 0], [0, 1])])
def test_structured_input_needs_a_commensurate_superstructure(tmp_path, m1, m2):
    with pytest.raises(ValueError, match="superstructure_matrix"):
        import_json(tmp_path, superstructure_matrix={"m1": m1, "m2": m2})


def test_structured_input_uses_the_covalent_radius_without_a_minimum_radius(tmp_path):
    """The atomic radius of 1.62 Angstroms was used, but Ni atoms are only 2.49 Angstroms apart."""
    _, slab_model, _ = import_json(tmp_path, minimum_radius={"Cu": 1.2})

    assert [(atom.tag, atom.radius) for atom in slab_model.atoms] == [("Cu_BVH", 1.2)] + [("Ni_BVH", 1.15)] * 3


def test_structured_input_is_the_same_as_cleed_files(tmp_path):
    bulk_model, slab_model, _ = import_json(tmp_path, superstructure_matrix={"m1": [2, 0], "m2": [0, 2]})
    cell = NI111_CU["unit_cell"]
    places = [atom["position"] for atom in NI111_CU["bulk_layers"]]
    moves = [(0, 0), (0, 1), (1, 0), (1, 1)]
    (tmp_path / "ni.bul").write_text(
        "".join("%s: %.4f %.4f %.4f\n" % ((name,) + tuple(cell[name])) for name in ("a1", "a2", "a3"))
        + "m1: 2 0\nm2: 0 2\n"
        + "".join("pb: Ni_BVH %.4f %.4f %.4f\n" % tuple(place) for place in places)
    )
    (tmp_path / "ni.inp").write_text(
        "po: Cu_BVH 1.2450 0.7188 2.0330\n"
        + "".join(
            "po: Ni_BVH %.4f %.4f %.4f\n"
            % tuple(x + n1 * v1 + n2 * v2 for x, v1, v2 in zip(place, cell["a1"], cell["a2"]))
            for n1, n2 in moves
            for place in places
        )
    )
    bulk_file, slab_file = str(tmp_path / "ni.bul"), str(tmp_path / "ni.inp")

    for structured, cleed in [
        (bulk_model, Converter.import_CLEED(bulk_file, bulk=True)),
        (slab_model, Converter.import_CLEED(slab_file, bulk=False, bulk_file=bulk_file)),
    ]:
        assert [number for vector in structured.unitcell.basis for number in vector] == pytest.approx(
            [number for vector in cleed.unitcell.basis for number in vector]
        )
        atoms = [
            sorted((atom.tag, atom.radius) + tuple(round(x, 3) + 0.0 for x in atom.coordinates) for atom in mtz.atoms)
            for mtz in (structured, cleed)
        ]
        assert atoms[0] == atoms[1]


@pytest.mark.parametrize("radius", [0, -1.0])
def test_structured_input_with_a_radius_which_is_not_positive(tmp_path, radius):
    """A radius of zero was replaced by the covalent radius, and a negative one was used."""
    with pytest.raises(ValueError, match="radius of .Cu_BVH. must be above zero"):
        path = tmp_path / "structure.json"
        path.write_text(json.dumps(dict(NI111_CU, minimum_radius={"Cu": radius})))
        Converter.cleedpy_to_inputs(str(path), tmp_dir=str(tmp_path))


def test_structured_input_reads_the_valence_in_the_names(tmp_path):
    """The CLEED files with the same names had the charges, the structured input had neutral atoms."""
    names = ["Cu_1+", "O_1-", "O_-2_COOH", "O_2-.phs", "O_-0.5", "Ni_BVH", "Ni", "O_CO_Pendry_cs", "O_2"]
    layers = [{"phase_file": name, "position": [0.0, 0.0, 2.0 * i]} for i, name in enumerate(names)]

    slab_model = import_json(tmp_path, overlayers=layers, bulk_layers=[])[1]

    assert [atom.valence for atom in slab_model.atoms] == [1.0, -1.0, -2.0, -2.0, -0.5, 0.0, 0.0, 0.0, 0.0]


def layers(*atoms):
    return [dict(values, position=[0.0, 0.0, 2.0 * i]) for i, values in enumerate(atoms)]


@pytest.mark.parametrize("folder", ["", "dir/"])
def test_structured_input_reads_the_field_valence(tmp_path, folder):
    """The atoms were neutral without a message. All atoms with one name have one phase shift file, so one charge."""
    nickel, oxygen = {"phase_file": folder + "Ni", "valence": 2}, {"phase_file": "O", "valence": -2.0}
    bulk = layers(nickel, oxygen, {"phase_file": "Ni.phs"})
    top = layers(
        {"phase_file": "O"}, {"phase_file": "Ni_1+", "valence": 3}, {"phase_file": "Ni_1+"}, {"phase_file": "Ni_2+"}
    )

    bulk_model, slab_model, _ = import_json(tmp_path, overlayers=top, bulk_layers=bulk)

    assert [atom.valence for atom in bulk_model.atoms] == [2.0, -2.0, 2.0]
    assert [atom.valence for atom in slab_model.atoms[:4]] == [-2.0, 3.0, 3.0, 2.0]


@pytest.mark.parametrize("value", ["2-", None, [2], float("nan"), True])
def test_structured_input_with_a_valence_which_is_not_a_number(tmp_path, value):
    with pytest.raises(ValueError, match="valence"):
        import_json(tmp_path, bulk_layers=layers({"phase_file": "Ni", "valence": value}))


def test_structured_input_with_two_charges_for_one_name(tmp_path):
    atoms = layers({"phase_file": "Ni", "valence": 2}), layers({"phase_file": "dir/Ni.phs", "valence": 1})
    with pytest.raises(
        ValueError, match="'Ni' has the charge 2 in 'bulk_layers' and 1 in 'overlayers'. All atoms with this name"
    ):
        import_json(tmp_path, bulk_layers=atoms[0], overlayers=atoms[1])


@pytest.mark.parametrize("name", ["val", "Valence", "valency", "ox", "oxidation", "charge", "valences"])
def test_structured_input_with_another_name_for_the_charge(tmp_path, name):
    """These fields were ignored without a message."""
    with pytest.raises(ValueError, match="'%s' .*'valence'" % name):
        import_json(tmp_path, bulk_layers=layers({"phase_file": "Ni", name: 2}))
    with pytest.raises(ValueError, match="'%s' .*'valence'" % name):
        import_json(tmp_path, **{name: {"Ni": 2}})


@pytest.mark.parametrize(
    "matrix", [{"m1": [2, 0]}, {"m2": [0, 2]}, {"m1": [2, 0], "m2": [1]}, {"m1": [2, 0], "m2": None}]
)
def test_structured_input_with_an_incomplete_matrix(tmp_path, monkeypatch, matrix):
    """The matrix was ignored without a message."""
    monkeypatch.setattr("phaseshifts.leed.jsonschema", None)  # it finds this too, but it is not always installed

    with pytest.raises(ValueError, match="needs m1 and m2 with two numbers"):
        import_json(tmp_path, superstructure_matrix=matrix)


def test_structured_input_reads_the_highest_l_in_the_names(tmp_path):
    """Only the CLEED files used it. A value in the name goes before the one for all atoms."""
    names = ["Cu_1+_lmax5", "O_1-_LMAX12.phs", "Ni_BVH"]
    layers = [{"phase_file": name, "position": [0.0, 0.0, 2.0 * i]} for i, name in enumerate(names)]

    atoms = import_json(tmp_path, overlayers=layers, bulk_layers=[], maximum_angular_momentum=9)[1].atoms

    assert [atom.lmax for atom in atoms] == [5, 12, 9]


def test_structured_input_with_an_impossible_highest_l_in_a_name(tmp_path):
    layers = [{"phase_file": "Ni_lmax19", "position": [0.0, 0.0, 0.0]}]

    with pytest.raises(ValueError, match="highest l in the name 'Ni_lmax19' is not between 1 and 18"):
        import_json(tmp_path, overlayers=layers, bulk_layers=[])


@pytest.mark.parametrize("limit", [0, -1, 19])
def test_structured_input_with_an_impossible_highest_l_for_all_atoms(tmp_path, limit):
    """The value 0 was ignored, so the default of 10 was used."""
    with pytest.raises(ValueError, match="maximum_angular_momentum must be between 1 and 18, not %i" % limit):
        import_json(tmp_path, maximum_angular_momentum=limit)


@pytest.mark.usefixtures("programs")
def test_phase_files_of_structured_input_have_the_highest_l_in_the_names(tmp_path, monkeypatch):
    """The cluster file between the two steps has only the names, and the value in them was not read again."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    data = {
        "unit_cell": {"a1": [2.6, 0.0, 0.0], "a2": [0.0, 2.6, 0.0], "a3": [0.0, 0.0, -4.0]},
        "bulk_layers": [{"phase_file": "Ni_lmax5", "position": [0.0, 0.0, 0.0]}],
        "overlayers": [{"phase_file": "Ni_top", "position": [1.3, 1.3, 2.0]}],
        "maximum_angular_momentum": 9,
    }
    (tmp_path / "ni.json").write_text(json.dumps(data))
    options = ["-i", "ni.json", "-t", str(tmp_path), "-g", "-r", "20", "110", "5", "-f", "cleed"]
    monkeypatch.setattr("sys.argv", ["phsh.py", "--backend", "bvh"] + options)

    assert not phsh.main()

    headers = [(tmp_path / name).read_text().split()[:2] for name in ("Ni_lmax5.phs", "Ni_top.phs")]
    assert headers == [["19", "5"], ["19", "9"]]
