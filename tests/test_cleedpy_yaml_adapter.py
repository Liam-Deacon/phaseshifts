import pytest


yaml = pytest.importorskip("yaml")


def test_cleedpy_yaml_roundtrip(tmp_path):
    from phaseshifts.io import (
        AtomParameters,
        CleedpyYamlAdapter,
        EnergyRange,
        InputParameters,
        Position,
        SuperstructureMatrix,
        UnitCell,
    )

    adapter = CleedpyYamlAdapter()
    unit_cell = UnitCell((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
    superstructure = SuperstructureMatrix((1.0, 0.0), (0.0, 1.0))
    energy = EnergyRange(20.0, 200.0, 5.0)
    atom = AtomParameters("Ni", Position(0.0, 0.0, 0.0), ["dr3", 0.01, 0.01, 0.01])

    model = InputParameters(
        system_name="Ni(111)",
        unit_cell=unit_cell,
        superstructure_matrix=superstructure,
        overlayers=[atom],
        bulk_layers=[atom],
        minimum_radius={"Ni": 1.2},
        energy_range=energy,
    )

    path = tmp_path / "input.yml"
    adapter.write(model, str(path))
    loaded = adapter.read(str(path))

    assert loaded.system_name == "Ni(111)"
    assert loaded.unit_cell.a1 == unit_cell.a1


@pytest.mark.parametrize("valence", [2, -2.0, 0])
def test_the_adapter_keeps_a_valence(valence):
    """A file which was read and written again had neutral atoms."""
    from phaseshifts.io import CleedpyYamlAdapter

    layer = {"phase_file": "Ni", "position": [0, 0, 0], "vibrational_displacement": 0.1, "valence": valence}
    atom = CleedpyYamlAdapter()._parse_atom(layer)
    assert atom.to_dict()["valence"] == valence
    del layer["valence"]
    assert "valence" not in CleedpyYamlAdapter()._parse_atom(layer).to_dict()
