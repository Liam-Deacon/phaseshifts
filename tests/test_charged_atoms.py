"""
A charge of an atom gives wrong phase shifts, and each calculation with one gives one warning.

The program phsh1 keeps the density of the neutral atom and puts the charge on the nucleus. For MgO with the charges
+2 and -2 this changes the phases by up to 1.56 rad.
"""

import json
import sys
import warnings

import pytest

from phaseshifts import bvh, model, phsh
from phaseshifts.atorb import Atorb
from phaseshifts.leed import Converter

pytestmark = pytest.mark.needs_programs

SIDE, LAYER = 2.9776, 2.1055  # MgO(001) in Angstroms
PLACES = [("Mg", 0.0, 0.0), ("O", SIDE / 2, 0.0), ("Mg", SIDE / 2, LAYER), ("O", 0.0, LAYER)]


@pytest.fixture
def work(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    return tmp_path


def write_cleed(names, lines=""):
    vectors = "a1: %.4f 0. 0.\na2: 0. %.4f 0.\n" % (SIDE, SIDE)
    rows = [(names[element], place, place, height) for element, place, height in PLACES]
    with open("mgo.bul", "w") as handle:
        handle.write(vectors + "a3: 0. 0. %.4f\nm1: 1. 0.\nm2: 0. 1.\n" % (-2 * LAYER))
        handle.writelines("pb: %s %.4f %.4f %.4f dr3 0.02 0.02 0.02\n" % (row[:3] + (-row[3],)) for row in rows)
        handle.write(lines)
    with open("mgo.inp", "w") as handle:
        handle.write(vectors + "m1: 1. 0.\nm2: 0. 1.\n")
        handle.writelines("po: %s %.4f %.4f %.4f dr3 0.02 0.02 0.02\n" % (row[:3] + (row[3] + LAYER,)) for row in rows)
    return ["-b", "mgo.bul", "-s", "mgo.inp"]


def write_structured(name):
    def layers(first, sign):
        return [
            {
                "phase_file": element,
                "position": [place, place, first + sign * height],
                "valence": 2 if element == "Mg" else -2,
            }
            for element, place, height in PLACES
        ]

    content = {
        "unit_cell": {"a1": [SIDE, 0.0, 0.0], "a2": [0.0, SIDE, 0.0], "a3": [0.0, 0.0, -2 * LAYER]},
        "bulk_layers": layers(0.0, -1),
        "overlayers": layers(LAYER, 1),
    }
    with open(name, "w") as handle:
        json.dump(content, handle)  # YAML can read JSON
    return ["--input", name]


def write_clusters(comment="added electrons"):
    write_cleed({"Mg": "Mg_+2", "O": "O_-2"})
    for name, bulk in (("mgo.bul", True), ("mgo.inp", False)):
        cluster = name.replace(".", "_") + ".i"
        Converter.import_CLEED(name, bulk=bulk, bulk_file="mgo.bul").gen_input(filename=cluster)
        with open(cluster) as handle:
            text = handle.read()
        assert text.count("added electrons") == 2
        with open(cluster, "w") as handle:
            handle.write(text.replace("added electrons", comment))
    return ["-b", "mgo_bul.i", "-s", "mgo_inp.i"]


def about_charges(caught):
    return [str(one.message) for one in caught if "charge" in str(one.message) or "valence" in str(one.message)]


def run_phsh(monkeypatch, arguments):
    """Return the texts about charges on the screen."""
    monkeypatch.setattr(sys, "argv", ["phsh", "--backend", "bvh"] + arguments + ["-t", "files", "-r", "50", "60", "10"])
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        assert not phsh.main()  # the exit status 0
    return about_charges(caught)


NEUTRAL = {"Mg": "Mg", "O": "O"}
WAYS = {
    "names": lambda: write_cleed({"Mg": "Mg_+2", "O": "O_-2"}),
    "ox": lambda: write_cleed(NEUTRAL, "ox: Mg 2\nox: O -2\n"),
    "val": lambda: write_cleed(NEUTRAL, "val: Mg 2\nval: O -2\n"),
    "phs": lambda: write_cleed(NEUTRAL, "phs: Mg valence 2\nphs: O valence -2\n"),
    "json": lambda: write_structured("mgo.json"),
    "yaml": lambda: write_structured("mgo.yaml"),
    "cluster files": write_clusters,
}


@pytest.mark.parametrize("way", sorted(WAYS))
def test_phsh_gives_one_warning(work, monkeypatch, way):
    if way == "yaml":
        pytest.importorskip("yaml")
    (message,) = run_phsh(monkeypatch, WAYS[way]())
    assert message.startswith("Atoms with a charge: Mg +2, O -2. ")
    assert "wrong phase shifts" in message and message.endswith("fetching_the_programs.html#charged-atoms")
    assert "change the sign" not in message  # this package wrote the file, or its comment
    details = list((work / "files").glob("*_info.txt"))
    assert len(details) == 2 and all(path.read_text("latin-1").count(message) == 1 for path in details)


def test_one_text_for_the_charge_and_the_sign(work, monkeypatch):
    """The files of other programs can have the sign of the chemistry books."""
    (message,) = run_phsh(monkeypatch, write_clusters("valence"))
    assert message.startswith("Atoms with a charge: Mg +2, O -2. ") and "change the sign of all valences" in message
    assert "Or better, leave out the charges" in message


def test_no_warning_for_neutral_atoms(work, monkeypatch):
    assert run_phsh(monkeypatch, write_cleed(NEUTRAL)) == []


def test_models_and_cavpot_give_one_warning(work):
    cell = model.Unitcell(SIDE, 2 * LAYER, [[SIDE, 0, 0], [0, SIDE, 0], [0, 0, 2 * LAYER]])
    atoms = [
        model.Atom(element, [place, place, height], tag=element, valence=2 if element == "Mg" else -2)
        for element, place, height in PLACES
    ]
    crystal = model.MTZ_model(cell, atoms=atoms)
    crystal.gen_input(filename="cluster.i")
    for element in ("Mg", "O"):
        Atorb.calculate_Q_density(element=element, output_dir="files")
    crystal.gen_atomic(input_dir="files", output_file="atomic.i")
    options = {"cluster_file": "cluster.i", "atomic_file": "atomic.i"}

    with pytest.warns(UserWarning, match=r"Atoms with a charge: Mg \+2, O -2\."):
        crystal.calculate_MTZ(output_file="bulk.i", **options)
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # the zero of the bulk knows that there was a warning
        crystal.calculate_MTZ(crystal.mtz, slab=True, output_file="slab.i", **options)
    with pytest.warns(UserWarning, match="Atoms with a charge"):
        bvh.cavpot("-1.0", 1, "atomic.i", "cluster.i")  # nothing is known about the bulk

    # a slab with other charges than the bulk, and one with the charges of the chemistry books: these are not known yet
    text = (work / "cluster.i").read_text()
    for atom in atoms:
        atom.valence /= 2
    crystal.gen_input(filename="other.i")
    (work / "sign.i").write_text(text.replace("added electrons", "valence"))
    for cluster, expected in (("other.i", r"Mg \+1, O -1\."), ("sign.i", r"Mg \+2, O -2\. .*change the sign")):
        with pytest.warns(UserWarning, match="Atoms with a charge: " + expected):
            bvh.cavpot(crystal.mtz, 1, "atomic.i", cluster)
