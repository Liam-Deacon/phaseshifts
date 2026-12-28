"""Make all files of the folder input_files.

    python make_input_files.py            the input files (needs only this package)
    python make_input_files.py density    the densities too (needs the programs, see "phaseshifts fetch-bvh")

The structures are given below by the distance of neighbours, the radii and the heights. The package writes the files.
"""

import os
import sys

from phaseshifts.atorb import Atorb
from phaseshifts.model import Atom, MTZ_model, Unitcell

BOHR = 0.529  # Angstrom, as in the package
HALF, ROW = 0.5, 0.75**0.5  # a hexagonal layer has the vectors (1/2, sqrt(3)/2) and (1/2, -sqrt(3)/2)
FCC_LAYER = (2.0 / 3.0) ** 0.5  # distance of the (111) layers in units of the distance of neighbours
VACUUM = 20.0
HEXAGONAL = [[HALF, ROW, 0.0], [HALF, -ROW, 0.0]]
ROOT3 = [[1.5, -ROW, 0.0], [0.0, 2 * ROW, 0.0]]
TWICE = [[1.0, 2 * ROW, 0.0], [1.0, -2 * ROW, 0.0]]
BCC = (1.0 / 3.0) ** 0.5  # half of the edge of the cube in units of the distance of neighbours
BCC110 = [[2**0.5 * BCC, BCC, 0.0], [2**0.5 * BCC, -BCC, 0.0]]
LAYER110 = 2**0.5 * BCC

ELEMENTS = ("Au", "C", "Cl", "H", "I", "Ni", "O", "Re", "W")
TOP3 = [(HALF, ROW), (1.0, 0.0), (0.0, 0.0)]  # three atoms of a layer in the cell of ROOT3
SECOND3 = [(HALF, ROW / 3), (0.0, 4 * ROW / 3), (1.0, 4 * ROW / 3)]
THIRD3 = [(HALF, -ROW / 3), (0.0, 2 * ROW / 3), (1.0, 2 * ROW / 3)]


def layer(points, height):
    """Return the positions of the atoms in a layer at this height."""
    return [(x, y, height) for x, y in points]


def fcc111(distance, element, radius):
    """Bulk with the layers A, B and C."""
    sites = [(0.0, 0.0, 0.0), (HALF, ROW / 3, -FCC_LAYER), (HALF, -ROW / 3, -2 * FCC_LAYER)]
    types = [(element, "A%i" % (i + 1), radius, [site]) for i, site in enumerate(sites)]
    return distance, HEXAGONAL, 3 * FCC_LAYER, types


def gold_with(adsorbate, height, radius, gold_radius):
    """Two layers of Au(111)-(sqrt(3) x sqrt(3)) and one atom in a hollow site."""
    types = [
        ("Au", "A", gold_radius, layer(TOP3, 0.0)),
        ("Au", "B", gold_radius, layer(SECOND3, -FCC_LAYER)),
        (adsorbate, "C", radius, [(HALF, -ROW / 3, height)]),
    ]
    return 5.4519, ROOT3, VACUUM, types


def gold_2x2():
    """Two layers of Au(111)-(2 x 2) and one atom of chlorine in a hollow site."""
    a, b = 2 * ROW / 3, ROW / 3
    types = [
        ("Au", "A1", 1.8, layer([(0.0, -a), (-HALF, b), (HALF, b)], 0.0)),
        ("Au", "A2", 1.8, [(0.0, 2 * a, 0.0)]),
        ("Au", "B1", 1.8, [(0.0, 0.0, -FCC_LAYER)]),
        ("Au", "B2", 1.8, layer([(-HALF, ROW), (HALF, ROW), (1.0, 0.0)], -FCC_LAYER)),
        ("Cl", "C", 1.5, [(0.0, 0.0, 0.6794)]),
    ]
    return 5.4519, TWICE, VACUUM, types


def tungsten110(height):
    """Two layers of W(110) in a cell of this height."""
    return 5.1612, BCC110, height, [("W", "A1", 1.8, [(0, 0, 0)]), ("W", "A2", 1.8, [(0, BCC, -LAYER110)])]


def nickel_on_tungsten():
    """One layer of nickel on the sites of W(110)."""
    types = [
        ("W", "A1", 1.8, [(0.0, BCC, -LAYER110)]),
        ("W", "A2", 1.8, [(0.0, 0.0, -2 * LAYER110)]),
        ("Ni", "O1", 1.7, [(0.0, 0.0, 0.0)]),
    ]
    return 5.1612, BCC110, VACUUM, types


def nickel_1x7_on_tungsten():
    """Nine atoms of nickel on seven atoms of W(110) along one direction."""
    x, y = LAYER110, BCC
    types = [("W", "A%i" % (i + 1), 1.8, [(i * x, -i * y, -x)]) for i in range(7)]
    types += [("W", "B%i" % (i + 1), 1.8, [(i * x, (1 - i) * y, -2 * x)]) for i in range(7)]
    types += [("Ni", "O%i" % (i + 1), 1.7, [(i * x, -7 * i * y / 9, 0.0)]) for i in range(9)]
    return 5.1612, [[2 * x, 0.0, 0.0], [-7 * x, 7 * y, 0.0]], VACUUM, types


def rhenium(height, first, second):
    """Two layers of Re(0001) in a cell of this height, with these names for the atoms."""
    sites = [("Re", first, 2.6, [(0.0, 0.0, 0.0)]), ("Re", second, 2.6, [(-HALF, ROW / 3, -0.8072)])]
    return 5.2156, HEXAGONAL, height, sites


gold_slab = (
    5.4519,
    ROOT3,
    VACUUM,
    [
        ("Au", tag, 2.6, layer(sites, -i * FCC_LAYER))
        for i, (tag, sites) in enumerate(zip("ABC", (TOP3, SECOND3, THIRD3)))
    ],
)

CLUSTERS = {
    "cluster_Au.i": ("Au(111)", fcc111(5.4519, "Au", 2.6)),
    "cluster_Au_slab.i": ("Au(111), three layers", gold_slab),
    "clusterAu111_Cl.i": ("Au(111)-(r3xr3)-Cl", gold_with("Cl", 0.6932, 1.8, 2.6)),
    "cluster_Au_r3xr3_I_2.0.i": ("Au(111)-(r3xr3)-I", gold_with("I", 0.8666, 2.0, 2.0)),
    "cluster_Cl_Au2x2.i": ("Au(111)-(2x2)-Cl", gold_2x2()),
    "cluster_Ni.i": ("Ni(111)", fcc111(4.7035, "Ni", 1.7)),
    "cluster.i": ("W(110), two layers", tungsten110(VACUUM)),
    "cluster_W.i": ("W(110)", tungsten110(2 * LAYER110)),
    "cluster_W_slab.i": ("W(110), two layers", tungsten110(VACUUM)),
    "cluster_pseudoNi.i": ("One layer of Ni on W(110)", nickel_on_tungsten()),
    "cluster_Ni_1x7_on_W.i": ("W(110)-(1x7)-Ni", nickel_1x7_on_tungsten()),
    "cluster_Re.i": ("Re(0001), two layers", rhenium(VACUUM, "A1", "A2")),
    "cluster_Re_bulk.i": ("Re(0001)", rhenium(2 * 0.8072, "A", "B")),
    "cluster_Re_slab.i": ("Re(0001), two layers", rhenium(VACUUM, "A1", "A2")),
}
for size in (1.8, 2.0, 2.2, 2.4):  # the same structures with other radii of gold
    CLUSTERS["cluster_Au_%.1f.i" % size] = ("Au(111)", fcc111(5.4519, "Au", size))
    CLUSTERS["cluster_Au_r3xr3_Cl_%.1f.i" % size] = ("Au(111)-(r3xr3)-Cl", gold_with("Cl", 0.6794, 1.5, size))

# one density for each type of the cluster files
DENSITIES = {
    "atomic.i": ["W", "W"],
    "atomic._Au_2x2_Cl.i": ["Au", "Au", "Au", "Au", "Cl"],
    "atomic_Au_bulk.i": ["Au", "Au", "Au"],
    "atomic_Au_r3xr3_Cl.i": ["Au", "Au", "Cl"],
    "atomic_Au_r3xr3_I.i": ["Au", "Au", "I"],
    "atomic_Ni.i": ["Ni", "Ni", "Ni"],
    "atomic_Re.i": ["Re", "Re"],
    "atomic_W.i": ["W", "W"],
    "atomic_pseudoNi.i": ["W", "W", "Ni"],
    "atomic_Ni_1x7_on_w.i": 14 * ["W"] + 9 * ["Ni"],
}


def write_cluster(filename, title, distance, vectors, height, types):
    """Write a cluster file. All lengths are in units of the distance, which is in Bohr radii."""
    a = distance * BOHR
    cell = Unitcell(a, height * a, [[a * x for x in vector] for vector in vectors] + [[0.0, 0.0, height * a]])
    atoms = []
    for element, tag, radius, sites in types:
        for site in sites:
            place = [a * x for x in site]
            atoms.append(Atom(element, coordinates=place, tag=tag, radius=radius * BOHR, valence=0.0))
    exchange = 0.72 if distance in (4.7035, 5.1612) else 0.7267
    MTZ_model(cell, atoms=atoms).gen_input(filename=filename, header=title, nform=2, exchange=exchange, nh=10)


def main(folder, density=False):
    """Write all input files into a folder, and also the densities if they are wanted."""
    for symbol in ELEMENTS:
        Atorb.gen_input(symbol, filename=os.path.join(folder, "atorb_%s.txt" % symbol), output="at_%s.i" % symbol)
    Atorb.gen_input("W", filename=os.path.join(folder, "atorb.txt"), output="at_W.i")
    for name, (title, structure) in sorted(CLUSTERS.items()):
        write_cluster(os.path.join(folder, name), title, *structure)
    if not density:
        return
    texts = {}
    for symbol in ELEMENTS:
        name = Atorb.calculate_Q_density(input=os.path.join(folder, "atorb_%s.txt" % symbol), output_dir=folder)
        with open(name) as handle:
            lines = handle.read().splitlines()
        note = lines[1][lines[1].index("(phsh0") :]  # the corrections of the program
        lines[1] = "Density of %s, made from atorb_%s.txt %s" % (symbol, symbol, note)  # this line is only a title
        lines[3] = lines[3].replace("D", "E")
        texts[symbol] = "\n".join(lines) + "\n"
        with open(name, "w") as handle:
            handle.write(texts[symbol])
    for name, symbols in DENSITIES.items():
        with open(os.path.join(folder, name), "w") as handle:
            handle.write("".join(texts[symbol] for symbol in symbols))


if __name__ == "__main__":
    main(os.path.join(os.path.dirname(os.path.abspath(__file__)), "input_files"), "density" in sys.argv[1:])
