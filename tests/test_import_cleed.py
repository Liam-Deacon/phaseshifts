"""Tests for the import of CLEED bulk (.bul) and overlayer (.inp) files."""

from types import SimpleNamespace
import warnings

import pytest

from phaseshifts.atorb import Atorb
from phaseshifts.factories import PhaseshiftFactory
from phaseshifts.leed import Converter
from phaseshifts.model import MTZ_model, check_cluster_file
from phaseshifts.phsh import Wrapper

NI111_BULK = """\
c: Ni(111)
a1:       1.2450  -2.1564   0.0000
a2:       1.2450   2.1564   0.0000
a3:       0.0000   0.0000  -6.0990
m1:  1. 0.
m2:  0. 1.
pb: Ni_BVH  0.0000    +0.0000   0.0000  dr3 0.025 0.025 0.025
pb: Ni_BVH  1.2450    -0.7188  -2.0330  dr3 0.025 0.025 0.025
pb: Ni_BVH  1.2450    +0.7188  -4.0660  dr3 0.025 0.025 0.025
"""

NI111_CU_2X1 = """\
a1:       1.2450   2.1564   0.0000
a2:       1.2450  -2.1564   0.0000
m1:  2. 0.
m2:  0. 1.
po: Cu_BVH  0.0000   0.0000  6.0900 dr3  0.032  0.032  0.032
po: Cu_BVH  1.2450   2.1564  6.0900 dr3  0.032  0.032  0.032
po: Ni_BVH  1.2450  -0.7188  4.0600 dr3  0.025  0.025  0.025
po: Ni_BVH  2.4900   1.4376  4.0600 dr3  0.025  0.025  0.025
"""


@pytest.fixture
def ni111_bulk(tmp_path):
    path = tmp_path / "Ni111.bul"
    path.write_text(NI111_BULK)
    return str(path)


def test_import_cleed_reads_basis_vectors(ni111_bulk):
    unitcell = Converter.import_CLEED(ni111_bulk).unitcell

    assert unitcell.a == pytest.approx(2.4900, abs=1e-4)
    assert unitcell.basis == [[1.2450, -2.1564, 0.0], [1.2450, 2.1564, 0.0], [0.0, 0.0, -6.0990]]


def test_import_cleed_applies_superstructure_to_overlayer(tmp_path):
    """The atoms of the large cell were put into the (1x1) cell, where some of them share one place."""
    path = tmp_path / "overlayer.inp"
    path.write_text(NI111_CU_2X1)

    unitcell = Converter.import_CLEED(str(path)).unitcell

    assert unitcell.basis[0] == pytest.approx([2.4900, 4.3128, 0.0])
    assert unitcell.basis[1] == pytest.approx([1.2450, -2.1564, 0.0])
    assert unitcell.a == pytest.approx(4.9800, abs=1e-4)


def test_import_cleed_does_not_apply_superstructure_to_bulk(tmp_path):
    path = tmp_path / "bulk.bul"
    path.write_text(NI111_BULK.replace("m1:  1. 0.", "m1:  2. 0."))

    assert Converter.import_CLEED(str(path)).unitcell.basis[0] == [1.2450, -2.1564, 0.0]


@pytest.mark.parametrize("name, bulk", [("bulk.bul", None), ("bulk.bmin", None), ("bulk.inp", True)])
def test_import_cleed_ignores_overlayer_atoms_in_a_bulk_file(tmp_path, name, bulk):
    """One 'po:' line made the bulk to an overlayer with the superstructure cell, but with the length a3."""
    path = tmp_path / name
    text = NI111_BULK.replace("m1:  1. 0.", "m1:  2. 0.") + "po: Cu_BVH  0.0000   0.0000  6.0900 dr3  0.032\n"
    path.write_text(text)

    mtz_model = Converter.import_CLEED(str(path), bulk=bulk)

    assert mtz_model.unitcell.basis == [[1.2450, -2.1564, 0.0], [1.2450, 2.1564, 0.0], [0.0, 0.0, -6.0990]]
    assert [atom.tag for atom in mtz_model.atoms] == ["Ni_BVH"] * 3


def test_import_cleed_ignores_bulk_lines_in_an_overlayer_file(tmp_path):
    """
    CLEED uses only the atoms of an overlayer file. Its example Cu110_3x2_ala.pmin has the vector a3 of the bulk.

    a3 was the distance of the repeated slabs, so the atoms of one slab were between the atoms of the next one.
    """
    path = tmp_path / "overlayer.inp"
    path.write_text(NI111_CU_2X1)
    expected = Converter.import_CLEED(str(path))
    path.write_text("a3:  0.0  0.0  -6.0990\n" + NI111_CU_2X1 + "pb: Ni_BVH  0.0  0.0  0.0  dr3 0.025\n")

    mtz_model = Converter.import_CLEED(str(path))

    assert mtz_model.unitcell.basis == expected.unitcell.basis
    assert mtz_model.unitcell.basis[2] == pytest.approx([0.0, 0.0, 12.03])
    assert [atom.coordinates for atom in mtz_model.atoms] == [atom.coordinates for atom in expected.atoms]


OVERLAYER_ATOMS = NI111_CU_2X1[NI111_CU_2X1.index("po:") :]
NI111_BULK_2X1 = NI111_BULK.replace("m1:  1. 0.", "m1:  2. 0.")
VECTORS_2X1 = "b1: 2.4900 -4.3128 0.0\nb2: 1.2450 2.1564 0.0\n"
CELL_2X1 = [[2.4900, -4.3128, 0.0], [1.2450, 2.1564, 0.0]]


@pytest.mark.parametrize(
    "bulk, overlayer",
    [
        (NI111_BULK_2X1, ""),
        (NI111_BULK_2X1, "m1: 2 0\nm2: 0 1\n"),
        (NI111_BULK_2X1.replace("m2:  0. 1.\n", ""), ""),  # CLEED uses the identity for a missing line
        (NI111_BULK_2X1.replace("m2:  0. 1.\n", "").replace("m1:  2. 0.", "m1: 2. # x"), "m2: 0 1\nm1: 2\n"),
        (NI111_BULK_2X1, "m1: 2 0\n"),
        (NI111_BULK_2X1, "a1: 1.245 -2.1564 0.0\na2: 1.245 2.1564 0.0\nm1: 2 0\nm2: 0 1\n"),
        (NI111_BULK_2X1, "m1: 0 1\nm2: 2 1\n"),  # other vectors for the same superstructure
        (NI111_BULK_2X1, "a1: 1.245 2.1564 0.0\na2: 1.245 -2.1564 0.0\nm1: 0 2\nm2: 1 0\n"),
        (NI111_BULK + VECTORS_2X1, ""),
        (NI111_BULK + VECTORS_2X1.replace(" 0.0\n", "\n"), ""),  # CLEED needs only x and y
        (NI111_BULK_2X1.replace("m1:  2. 0.", "m1: 2.00005 -0.00005"), ""),  # CLEED uses the whole numbers
        (NI111_BULK_2X1.replace("m1:  2. 0.", "m1: 1 0\nm1: 2"), ""),
        (NI111_BULK_2X1 + "b1: 0 0\nb2: 1.245 2.1564\n", ""),  # CLEED uses the matrix if b1 is zero
        (NI111_BULK_2X1.replace("-2.1564   0.0000", "-2.1564").replace(" 2.1564   0.0000", " 2.1564 # x y"), ""),
        (NI111_BULK + VECTORS_2X1, "m1: 2 0\nm2: 0 1\n"),
    ],
)
def test_import_cleed_reads_the_superstructure_from_the_bulk_file(tmp_path, bulk, overlayer):
    """CLEED does so. The import used only the lines of the overlayer file, which are often a copy."""
    (tmp_path / "bulk.bul").write_text(bulk)
    (tmp_path / "other.bul").write_text(NI111_BULK)
    (tmp_path / "other.inp").write_text(overlayer + OVERLAYER_ATOMS)
    (tmp_path / "bulk.inp").write_text(overlayer + OVERLAYER_ATOMS)

    same_name = Converter.import_CLEED(str(tmp_path / "bulk.inp"))
    given_name = Converter.import_CLEED(str(tmp_path / "other.inp"), bulk_file=str(tmp_path / "bulk.bul"))

    for mtz_model in (same_name, given_name):
        assert mtz_model.unitcell.basis[0] == pytest.approx(CELL_2X1[0])
        assert mtz_model.unitcell.basis[1] == pytest.approx(CELL_2X1[1])


@pytest.mark.parametrize(
    "bulk, overlayer",
    [
        (NI111_BULK, "m1: 2 0\nm2: 0 1\n"),
        (NI111_BULK.replace("m1:  1. 0.\nm2:  0. 1.\n", ""), "m1: 2 0\nm2: 0 1\n"),  # CLEED: no matrix is (1x1)
        (NI111_BULK_2X1, "m1: 1 0\nm2: 0 1\n"),
        (NI111_BULK_2X1, "m1: 1 0\nm2: 0 2\n"),  # same area
        (NI111_BULK + VECTORS_2X1, "m1: 2 0\nm2: 0 2\n"),
    ],
)
def test_import_cleed_refuses_a_different_superstructure(tmp_path, bulk, overlayer):
    (tmp_path / "Ni111.bul").write_text(bulk)
    (tmp_path / "Ni111.inp").write_text(overlayer + OVERLAYER_ATOMS)

    with pytest.raises(ValueError, match="different from the one in the bulk file"):
        Converter.import_CLEED(str(tmp_path / "Ni111.inp"))


@pytest.mark.parametrize(
    "vectors, warns",
    [
        ("a1: 2.4900 -4.3128 0.0\na2: 1.2450 2.1564 0.0\n", False),  # the superstructure
        ("a1: 1.2450 -2.1564 0.0\na2: 1.2450 2.1564 0.0\n", False),  # the bulk
        ("a1: 2.4900 -4.3128 0.0\na2: 2.4900 4.3128 0.0\n", True),
        ("a1: 2.6000 -4.3128 0.0\na2: 1.2450 2.1564 0.0\n", True),
    ],
)
def test_import_cleed_compares_the_cells_of_both_files(tmp_path, vectors, warns):
    """The matrix of the bulk file was also used for vectors which are those of the superstructure already."""
    (tmp_path / "Ni111.bul").write_text(NI111_BULK_2X1)
    (tmp_path / "Ni111.inp").write_text(vectors + OVERLAYER_ATOMS)

    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        mtz_model = Converter.import_CLEED(str(tmp_path / "Ni111.inp"))

    assert mtz_model.unitcell.basis[0] == pytest.approx(CELL_2X1[0])
    assert any("the one of the bulk file is used" in str(warning.message) for warning in caught) is warns


def test_import_cleed_reads_capital_letters(tmp_path):
    """CLEED reads them too. A line with PO: or M1: was ignored without a message."""
    models = []
    for change in (str, str.upper):
        for name, text in (("Ni111.bul", NI111_BULK_2X1), ("Ni111.inp", OVERLAYER_ATOMS + "lmax: Ni_BVH 7\n")):
            text = "".join(change(line[:5]) + line[5:] if ":" in line[:5] else line for line in text.splitlines(True))
            (tmp_path / name).write_text(text.replace("PO: Cu", "PO  Cu"))  # the colon is not needed
        models += [Converter.import_CLEED(str(tmp_path / name)) for name in ("Ni111.bul", "Ni111.inp")]

    assert [len(mtz_model.atoms) for mtz_model in models] == [3, 4, 3, 4]
    assert models[0].atoms == models[2].atoms and models[1].atoms == models[3].atoms
    assert models[3].atoms[-1].lmax == 7
    assert models[3].unitcell.basis == models[1].unitcell.basis
    assert models[3].unitcell.basis[0] == pytest.approx(CELL_2X1[0])


@pytest.mark.parametrize(
    "lines, message",
    [
        ("m1: 2.12\n", "not commensurate"),
        ("m1: 2 0.001\n", "not commensurate"),
        ("b1: 2.4920 -4.3128\nb2: 1.2450 2.1564\n", "not commensurate"),
        ("m1: 0 1\n", "no area"),
        ("b1: 2.4900 -4.3128\n", "no area"),
    ],
)
def test_import_cleed_refuses_a_superstructure_which_is_not_possible(tmp_path, lines, message):
    """m1 and m2 were used as they are."""
    (tmp_path / "Ni111.bul").write_text(NI111_BULK + lines)
    (tmp_path / "Ni111.inp").write_text(OVERLAYER_ATOMS)

    with pytest.raises(ValueError, match="Ni111.bul' .*" + message):
        Converter.import_CLEED(str(tmp_path / "Ni111.inp"))


def test_import_cleed_keeps_the_numbers_of_an_earlier_matrix_line(tmp_path):
    (tmp_path / "Ni111.bul").write_text(NI111_BULK_2X1 + "m1: 2 1\nm1: 2\n")
    (tmp_path / "Ni111.inp").write_text(OVERLAYER_ATOMS)

    basis = Converter.import_CLEED(str(tmp_path / "Ni111.inp")).unitcell.basis

    assert basis[0] == pytest.approx([3.7350, -2.1564, 0.0])  # 2 a1 + a2


def test_import_cleed_warns_about_other_basis_vectors(tmp_path):
    """The matrix is the same, but a1 and a2 are exchanged. CLEED uses those of the bulk file."""
    (tmp_path / "Ni111.bul").write_text(NI111_BULK_2X1)
    (tmp_path / "Ni111.inp").write_text(NI111_CU_2X1)

    with pytest.warns(UserWarning, match="the one of the bulk file is used"):
        mtz_model = Converter.import_CLEED(str(tmp_path / "Ni111.inp"))

    assert mtz_model.unitcell.basis[0] == pytest.approx(CELL_2X1[0])


def test_import_cleed_ignores_a3_of_an_overlayer_file_for_the_scale(tmp_path):
    """The lattice constant was the longest vector, also with a3. The cluster file has only four decimals."""
    scales = []
    for text in ("a3: 1 0\n", "a3: 1000 0 1\n"):  # an a3 which is not complete was an error
        (tmp_path / "Ni111.bul").write_text(NI111_BULK)
        (tmp_path / "Ni111.inp").write_text(text + OVERLAYER_ATOMS)
        scales.append(Converter.import_CLEED(str(tmp_path / "Ni111.inp")).unitcell.a)

    assert scales == pytest.approx([2.49, 2.49], abs=1e-3)


@pytest.mark.parametrize("name", ["a1", "a2"])
def test_import_cleed_needs_vectors_parallel_to_the_surface(tmp_path, name):
    """CLEED refuses this too. The cell was tilted."""
    (tmp_path / "Ni111.bul").write_text(NI111_BULK + name + ": 1.2450 2.1564 1.0\n")

    with pytest.raises(ValueError, match=name + " in .* is not parallel to the surface"):
        Converter.import_CLEED(str(tmp_path / "Ni111.bul"))


@pytest.mark.parametrize("bulk, name", [(True, "pb:"), (False, "po:")])
def test_import_cleed_needs_atoms(tmp_path, bulk, name):
    path = tmp_path / "input.bul"
    path.write_text((NI111_CU_2X1 if bulk else NI111_BULK) + "a3:  0.0  0.0  -6.0990\n")

    with pytest.raises(ValueError, match="has no '%s' lines with atoms" % name):
        Converter.import_CLEED(str(path), bulk=bulk)


@pytest.mark.parametrize("backend", [Wrapper, PhaseshiftFactory("bvh").backend])
def test_wrapper_tells_the_import_which_file_is_the_bulk(tmp_path, monkeypatch, backend):
    roles = {}

    def fake_import(filename, bulk=None, bulk_file=None, **_):
        roles[filename] = (bulk, None if bulk else bulk_file)
        if len(roles) == 2:
            raise RuntimeError("stop")
        return Converter.import_CLEED(filename, bulk=bulk)

    monkeypatch.setattr("phaseshifts.phsh.Converter", SimpleNamespace(import_CLEED=fake_import))
    files = [str(tmp_path / name) for name in ("bulk.inp", "slab.inp")]
    for filename, text in zip(files, (NI111_BULK, NI111_CU_2X1)):
        with open(filename, "w") as handle:
            handle.write(text)

    with pytest.raises(RuntimeError, match="stop"):
        backend.autogen_from_input(files[0], files[1], tmp_dir=str(tmp_path))

    assert roles == {files[0]: (True, None), files[1]: (False, files[0])}


@pytest.mark.parametrize("atoms", [NI111_CU_2X1, NI111_CU_2X1[: NI111_CU_2X1.index("po: Ni_BVH")]])
@pytest.mark.parametrize("scale", [1, 4])
def test_import_cleed_separates_repeated_slabs(tmp_path, atoms, scale):
    """The distance got smaller with the size of the cell, and it was zero for a single layer."""
    path = tmp_path / "overlayer.inp"
    path.write_text(atoms.replace("m2:  0. 1.", "m2:  0. %i." % scale))

    mtz_model = Converter.import_CLEED(str(path))

    heights = [atom.coordinates[2] for atom in mtz_model.atoms]
    assert mtz_model.unitcell.basis[2] == pytest.approx([0.0, 0.0, max(heights) - min(heights) + 10.0])


def test_import_cleed_slab_distance_does_not_depend_on_the_height(tmp_path):
    """The highest position started from zero, so a slab below zero got a larger distance to the next slab."""
    lengths = []
    for shift in (0.0, -10.0):
        path = tmp_path / "overlayer.inp"
        path.write_text(NI111_CU_2X1.replace("6.0900", str(6.09 + shift)).replace("4.0600", str(4.06 + shift)))
        lengths.append(Converter.import_CLEED(str(path)).unitcell.basis[2][2])

    assert lengths == pytest.approx([12.03, 12.03])


def test_import_cleed_needs_a3_for_bulk(tmp_path):
    """The bulk was calculated as a slab with a distance of 10 Angstroms to the next slab."""
    path = tmp_path / "bulk.bul"
    path.write_text("".join(line for line in NI111_BULK.splitlines(True) if not line.startswith("a3:")))

    with pytest.raises(ValueError, match="has no basis vector a3"):
        Converter.import_CLEED(str(path))


@pytest.mark.parametrize(
    "tag, valence",
    [("O", 0.0), ("O_2-", -2.0), ("O_-2", -2.0), ("O_-2_COOH", -2.0), ("O_2+", 2.0), ("O_+2", 2.0), ("O_0.5-", -0.5)],
)
@pytest.mark.parametrize("line, name", [("pb:", "Ni111.bul"), ("po:", "Ni111.inp")])
def test_import_cleed_reads_the_sign_of_the_valence(tmp_path, line, name, tag, valence):
    """O_2- had the valence +2."""
    path = tmp_path / name
    text = NI111_BULK if line == "pb:" else NI111_CU_2X1
    path.write_text(text + "%s %s  0.0  0.0  9.0 dr3  0.032\n" % (line, tag))

    atom = Converter.import_CLEED(str(path)).atoms[-1]

    assert (atom.tag, atom.valence) == (tag, valence)


def test_gen_input_writes_all_atoms_of_a_type(tmp_path, ni111_bulk):
    """Only one atom of each type was written, so the Ni(111) cell had one atom instead of three."""
    mtz_model = Converter.import_CLEED(ni111_bulk)
    mtz_model.atoms[1].tag = "Ni_second"
    filename = str(tmp_path / "cluster.i")

    mtz_model.gen_input(filename=filename)

    with open(filename) as handle:
        lines = [line.split("#")[0].split() for line in handle]
    assert lines[5] == ["2"]  # inequivalent atoms
    atoms = {}
    row = 6
    for _ in range(2):
        tag, count = lines[row][1], int(lines[row + 1][0])
        atoms[tag] = [[float(x) for x in line] for line in lines[row + 2 : row + 2 + count]]
        row += 2 + count
    assert atoms == {
        "Ni_BVH": [[0.0, 0.0, 0.0], [0.5, 0.2887, -1.6329]],
        "Ni_second": [[0.5, -0.2887, -0.8165]],
    }


def write_density(folder, element):
    path = folder / ("at_%s.i" % element)
    path.write_text("density of %s\n" % element)
    return str(path)


def import_with_line(folder, line, bulk=False):
    """Import the overlayer file or the bulk file with an additional line."""
    (folder / "Ni111.bul").write_text(NI111_BULK + (line + "\n" if bulk else ""))
    (folder / "Ni111.inp").write_text("po: Ni_BVH 0 0 0\npo: Cu_BVH 0 0 2.2\n" + ("" if bulk else line + "\n"))
    return Converter.import_CLEED(str(folder / ("Ni111.bul" if bulk else "Ni111.inp")))


@pytest.mark.parametrize("name", ["alpha", "exchange", "EXC"])
@pytest.mark.parametrize("bulk", [True, False])
def test_exchange_term_has_its_own_line(tmp_path, name, bulk):
    """A value of 0 or with a comment was ignored, so the default of 0.72 was used."""
    for text, value in (("0.7", 0.7), ("0.7  # for copper", 0.7), ("0", 0.0)):
        assert import_with_line(tmp_path, "%s: %s" % (name, text), bulk).exchange == value
    with pytest.raises(ValueError, match="has no number for the exchange term"):
        import_with_line(tmp_path, "%s: high" % name, bulk)


@pytest.mark.parametrize("wrapper", [Wrapper, PhaseshiftFactory("bvh").backend])
@pytest.mark.parametrize("line", ["alpha: nan", "exchange: inf", "exc: -0.1", "exc: nan"])
@pytest.mark.parametrize("bulk", [True, False])
def test_exchange_term_must_be_a_finite_number(tmp_path, wrapper, line, bulk):
    """With "exc: nan" the muffin-tin zero was not a number, and all phases were pi/2."""
    import_with_line(tmp_path, line, bulk)

    with pytest.raises(ValueError, match="The exchange term alpha must be a number from 0"):
        wrapper.autogen_from_input(str(tmp_path / "Ni111.bul"), str(tmp_path / "Ni111.inp"), tmp_dir=str(tmp_path))

    assert not list(tmp_path.glob("*.ph*"))


@pytest.mark.parametrize("line", ["  nan", " -1.0"])
def test_exchange_term_in_a_cluster_file_must_be_a_finite_number(tmp_path, line):
    model = import_with_line(tmp_path, "nh: 1")
    model.gen_input(filename=str(tmp_path / "cluster.i"))
    text = (tmp_path / "cluster.i").read_text()
    (tmp_path / "cluster.i").write_text(text.replace("  0.7200", line.ljust(8)))

    with pytest.raises(ValueError, match="The exchange term alpha must be a number from 0"):
        check_cluster_file(str(tmp_path / "cluster.i"))


def test_import_cleed_reads_the_phs_lines_of_a_phase_shift(tmp_path):
    """The name was changed to small letters and never found, so the values had no effect."""
    atoms = import_with_line(tmp_path, "phs: Cu_BVH valence 1.5 RAD 1.1  # copper").atoms

    assert [(atom.tag, atom.valence, atom.radius) for atom in atoms] == [("Ni_BVH", 0.0, 1.15), ("Cu_BVH", 1.5, 1.1)]


@pytest.mark.parametrize(
    "line",
    [
        "rm: Ni_BVH",
        "rm: Ni_BVH bad",
        "lmax: Ni_BVH",
        "lmax: Ni_BVH x",
        "lmax: Ni_BVH 0",
        "lmax: Ni_BVH 19",
        "ox: Ni_BVH",
        "val: Ni_BVH x",
        "po: Ni_BVH 0 0",
        "pb: Ni_BVH 0 x 0",
    ],
)
def test_import_cleed_shows_the_line_which_is_not_valid(tmp_path, line):
    """The error was an UnboundLocalError, or its text had '%s' instead of the line."""
    with pytest.raises(ValueError, match="'%s'.* is not valid, it needs a phase shift and" % line):
        import_with_line(tmp_path, line, bulk=line.startswith("pb:"))


@pytest.mark.parametrize("nform", [None, 0, 1, 2])
def test_import_cleed_reads_the_phs_line_of_the_model(tmp_path, nform):
    """'nform' was replaced by 2 later, and the letter 'c' was used instead of its value."""
    line = "phs: c 20.0 nh 12 exc 0.7" + ("" if nform is None else " nform %i" % nform)
    mtz_model = import_with_line(tmp_path, line)

    mtz_model.gen_input(filename=str(tmp_path / "slab.i"))

    lines = [text.split("#")[0].split() for text in (tmp_path / "slab.i").read_text().splitlines()]
    assert float(lines[1][0]) * float(lines[4][2]) * 0.529 == pytest.approx(20.0, abs=1e-3)
    assert [float(text[0]) for text in lines[-3:]] == [2 if nform is None else nform, 0.7, 12]


@pytest.mark.parametrize("name", ["ox:", "val:"])
def test_import_cleed_reads_the_valence_of_a_phase_shift(tmp_path, name):
    """The documentation has 'ox:', but only 'val:' was read."""
    assert [atom.valence for atom in import_with_line(tmp_path, name + " Cu_BVH 2").atoms] == [0.0, 2.0]


@pytest.mark.parametrize(
    "line, bulk",
    [
        ("phs: Co_BVH valence 1.0", False),  # there is no such atom
        ("phs: Cu_BVH valence", False),
        ("phs: Cu_BVH valence x", False),
        ("phs: Cu_BVH radius 0", False),
        ("phs: Cu_BVH radius -1.1", False),
        ("phs: Cu_BVH radius nan", False),
        ("phs: Cu_BVH radius inf", False),
        ("phs: Cu_BVH nform 1", False),
        ("phs: nform 3", False),
        ("phs: nh ten", False),
        ("phs: c 20.0", True),
        ("phs: c inf", False),
        ("phs: c nan", False),
        ("phs: c 0", False),
        ("phs: exc nan", False),
        ("phs:", False),
    ],
)
def test_import_cleed_refuses_unknown_phs_lines(tmp_path, line, bulk):
    with pytest.raises(ValueError, match="has an unknown phase shift, name or value|has no atom"):
        import_with_line(tmp_path, line, bulk)


@pytest.mark.usefixtures("programs")
@pytest.mark.parametrize("wrapper", [Wrapper, PhaseshiftFactory("bvh").backend])
def test_highest_l_is_the_one_of_the_slab(tmp_path, monkeypatch, wrapper):
    """The atoms of the bulk and the slab came from one set, and the last one with the same name was used."""
    limits = []
    tags = ["Ni_" + letter for letter in "abcdefghi"]  # one type is right by chance in half of the runs
    bulk = NI111_BULK[: NI111_BULK.index("pb:")].replace("-6.0990", "-48.0")
    bulk += "".join("pb: %s 0 0 %i\nlmax: %s 5\n" % (tag, -3 * i, tag) for i, tag in enumerate(tags))
    bulk += "".join("phs: %s radius 1.1\n" % tag for tag in tags)  # equal atoms are only once in a set
    (tmp_path / "Ni111.bul").write_text(bulk)
    slab = "".join("po: %s 0 0 %i\nlmax: %s 7\n" % (tag, -3 * i, tag) for i, tag in enumerate(tags))
    (tmp_path / "Ni111.inp").write_text("po: Cu_BVH 0 0 2.2\n" + slab)
    monkeypatch.setattr(Wrapper, "_generate_phase_shifts", lambda *args: limits.extend(args) or [])
    monkeypatch.setattr(Atorb, "calculate_Q_density", lambda **kwargs: write_density(tmp_path, kwargs["element"]))
    monkeypatch.setattr(MTZ_model, "calculate_MTZ", lambda self, *args, **kwargs: setattr(self, "mtz", 0.0))

    wrapper.autogen_from_input(str(tmp_path / "Ni111.bul"), str(tmp_path / "Ni111.inp"), tmp_dir=str(tmp_path))

    assert dict({tag: 7 for tag in tags}, Cu_BVH=10) in limits


def test_values_of_the_file_itself_replace_those_of_the_other_file(tmp_path):
    """The value for the slab came from the bulk file, and the one for the bulk from the overlayer file."""
    (tmp_path / "Ni111.bul").write_text(NI111_BULK + "lmax: Ni_BVH 5\nox: Ni_BVH 1\nox: Cu_BVH 2\n")
    (tmp_path / "Ni111.inp").write_text(OVERLAYER_ATOMS + "lmax: Ni_BVH 7\nval: Ni_BVH 1\nlmax: Cu_BVH 6\n")

    bulk, slab = [Converter.import_CLEED(str(tmp_path / name)).atoms for name in ("Ni111.bul", "Ni111.inp")]

    assert {(atom.tag, atom.lmax, atom.valence) for atom in bulk} == {("Ni_BVH", 5, 1.0)}
    assert {(atom.tag, atom.lmax, atom.valence) for atom in slab} == {("Ni_BVH", 7, 1.0), ("Cu_BVH", 6, 2.0)}


def charges(folder, bulk_lines="", slab_lines="", bulk_name="base.bul", slab_name="oxide.inp", names=("Ni", "O")):
    """Return the valences of the atoms of the bulk and of the slab, for two files as in 'phsh -b ... -s ...'."""
    text = NI111_BULK.replace("Ni_BVH", names[0]) + bulk_lines
    (folder / bulk_name).write_text(text)
    (folder / slab_name).write_text("po: %s 0 0 0\npo: %s 0 0 2.2\n" % names + slab_lines)
    models = Wrapper._read_models([str(folder / name) for name in (bulk_name, slab_name)])
    return [{(atom.tag, atom.valence) for atom in mtz_model.atoms} for mtz_model in models]


@pytest.mark.parametrize(
    "line", ["ox: %s 2", "val: %s +2.0  # nickel", "phs: %s valence 2", "PHS: %s radius 1.1 VAL 2"]
)
@pytest.mark.parametrize("name", ["Ni_a", "dir/Ni_a", "dir/Ni_a.phs", "$CLEED_PHASE/Ni_a"])
@pytest.mark.parametrize("atom", ["Ni_a", "dir/Ni_a", "Ni_a.phs"])
def test_a_charge_is_found_also_with_a_folder_in_the_name(tmp_path, line, name, atom):
    """'ox: dir/Ni +2' had no effect for the atom 'pb: dir/Ni', and there was no message."""
    lines = line % name + "\n"
    tag = atom.split("/")[-1]
    oxygen = "ox: other/O -2\n"
    assert charges(tmp_path, lines, oxygen, names=(atom, "O")) == [{(tag, 2.0)}, {(tag, 2.0), ("O", -2.0)}]


@pytest.mark.parametrize("name", ["dir/Ni.phs", "Ni_top.phs", "$HOME/Ni_x_y.phs", "Ni.phs", "C:/dir/Ni.phs"])
@pytest.mark.parametrize("line", ["phs: %s radius 1.1 valence 2", "ox: %s 2"])
def test_the_name_of_an_atom_can_be_the_one_of_its_file(tmp_path, name, line):
    """'pb: dir/Ni.phs' had the unknown element Niphs."""
    tag = name.split("/")[-1]  # the file with the phase shifts gets this name and the ending, as before
    for ending in (" dr3 0.03 0.03 0.03", " dmt 440.0 58.7 300.0", ""):
        text = NI111_BULK.replace("pb: Ni_BVH", "pb: " + name).replace("  dr3 0.025 0.025 0.025", ending)
        (tmp_path / "base.bul").write_text(text + line % name + "\nlmax: %s 7\n" % name)
        atoms = Converter.import_CLEED(str(tmp_path / "base.bul")).atoms
        assert {(atom.element.symbol, atom.tag, atom.valence, atom.lmax) for atom in atoms} == {("Ni", tag, 2.0, 7)}
        assert {atom.radius for atom in atoms} == {1.1} or line.startswith("ox")
        slab = text.replace("pb:", "po:").replace("a3:", "# a3:")
        (tmp_path / "slab.inp").write_text(slab + line % name + "\nlmax: %s 7\n" % name)
        atoms = Converter.import_CLEED(str(tmp_path / "slab.inp")).atoms
        assert {(atom.element.symbol, atom.tag, atom.valence, atom.lmax) for atom in atoms} == {("Ni", tag, 2.0, 7)}


@pytest.mark.parametrize("line", ["phs: Fe valence 2", "phs: dir/Fe.phs VAL 2", "ox: Fe 2"])
@pytest.mark.parametrize("bulk", [True, False])
def test_a_charge_can_be_in_the_file_which_does_not_have_the_atom(tmp_path, line, bulk):
    """A line 'phs:' with a valence was an error there, and a line 'ox:' was not."""
    (tmp_path / "other").mkdir()

    def read(more=""):
        texts = (NI111_BULK.replace("Ni_BVH", "Co" if bulk else "Fe"), "po: %s 0 0 0\n" % ("Fe" if bulk else "Co"))
        names = [str(tmp_path / name) for name in ("base.bul", "other/slab.inp")]
        for name, text, own in zip(names, texts, (bulk, not bulk)):
            with open(name, "w") as handle:
                handle.write(text + (line + "\n" + more if own else ""))
        return [{(atom.tag, atom.valence) for atom in found.atoms} for found in Wrapper._read_models(names)]

    assert read() == ([{("Co", 0.0)}, {("Fe", 2.0)}] if bulk else [{("Fe", 2.0)}, {("Co", 0.0)}])
    for wrong in ("phs: Fe radius 1.1", "phs: Fe c 20", "phs: Fe nh 5", "phs: Fe", "phs: Fe valence", "phs: Xx c 20"):
        with pytest.raises(ValueError, match="has an unknown phase shift, name or value"):
            read(wrong + "\n")


@pytest.mark.parametrize("slab_name", ["oxide.inp", "base.inp"])
@pytest.mark.parametrize("line", ["ox: Ni 2\nox: O -2\n", "phs: Ni val 2\nphs: O val -2\n"])
def test_charges_in_the_file_of_the_slab_are_for_both(tmp_path, slab_name, line):
    """With another base name than that of the bulk file the bulk had neutral atoms, and there was no message."""
    expected = [{("Ni", 2.0)}, {("Ni", 2.0), ("O", -2.0)}]
    if slab_name == "oxide.inp":  # not a part of this calculation
        (tmp_path / "base.inp").write_text("po: Ni 0 0 0\nox: Ni 1\n")
    assert charges(tmp_path, "", line, slab_name=slab_name) == expected


def test_lmax_is_found_also_with_a_folder_in_the_name(tmp_path):
    (tmp_path / "a.bul").write_text(NI111_BULK.replace("Ni_BVH", "dir/Ni") + "lmax: dir/Ni 5\n")
    assert {atom.lmax for atom in Converter.import_CLEED(str(tmp_path / "a.bul")).atoms} == {5}


@pytest.mark.parametrize(
    "bulk, slab",
    [
        ("ox: Ni 2\n", "ox: Ni 1\n"),
        ("ox: Ni 2\n", "phs: Ni val 0\n"),
        ("ox: Ni 2\nval: dir/Ni 3\n", ""),
        ("", "ox: Ni.phs 2\nphs: Ni valence 3\n"),
    ],
)
def test_two_charges_for_the_same_atom_are_an_error(tmp_path, bulk, slab):
    """The two files had different ions in one phase shift file. Which one is right is not known."""
    with pytest.raises(ValueError, match="'Ni' has the charge 2 in '.*' and .* in '.*'. All atoms with this name"):
        charges(tmp_path, bulk, slab)


@pytest.mark.parametrize("bulk, slab", [("ox: Nickel 2\n", ""), ("", "val: O_2- -2\n"), ("ox: ni 2\n", "")])
def test_a_charge_without_an_atom_is_an_error(tmp_path, bulk, slab):
    line = (bulk or slab).strip()
    with pytest.raises(ValueError, match="'%s' in '.*' has no atom. The names of the atoms are Ni, O" % line):
        charges(tmp_path, bulk, slab)


@pytest.mark.usefixtures("programs")
def test_phase_file_has_the_highest_l_of_the_overlayer_file(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    monkeypatch.delenv("CLEED_PHASE", raising=False)
    (tmp_path / "Ni111.bul").write_text(NI111_BULK + "lmax: Ni_BVH 5\n")
    (tmp_path / "Ni111.inp").write_text("po: Ni_BVH 0 0 0\nlmax: Ni_BVH 7\n")

    Wrapper.autogen_from_input(
        "Ni111.bul", "Ni111.inp", tmp_dir=str(tmp_path / "tmp"), format="cleed", range=(20.0, 40.0, 5.0)
    )

    assert (tmp_path / "Ni_BVH.phs").read_text().split()[:2] == ["5", "7"]


@pytest.mark.parametrize(
    "lines, messages",
    [
        ("lmax: Ni_BVH 8", []),
        ("rm: Ni_BVH 0.90", ["'rm: Ni_BVH 0.90' is not used, the calculation uses 1.15 Angstroms"]),
        (
            "rm: Cu_BVH 0.8\nphs: Cu_BVH radius 1.1",
            ["'rm: Cu_BVH 0.8' is not used, the calculation uses 1.10 Angstroms"],
        ),
        ("rm: Co_BVH 0.90", []),  # there is no such atom
    ],
)
def test_import_cleed_warns_about_the_unused_minimum_radius(tmp_path, lines, messages):
    """The lines are for CLEED. The documentation said that they give the muffin-tin radius."""
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        atoms = import_with_line(tmp_path, lines).atoms

    assert [str(warning.message).replace("The radius in ", "") for warning in caught] == messages
    assert atoms[0].radius == 1.15
