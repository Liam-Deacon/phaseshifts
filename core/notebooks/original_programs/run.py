"""Calculate the crystals of notebook 6 with the original programs. It needs a Python with phaseshifts 1.0.1.

    python run.py crystals.json result.csv
"""

import csv
import json
import os
import sys
import tempfile
from pathlib import Path

from phaseshifts import bvh


def atom_input(protons, shells):
    levels = []
    for n, l, electrons in shells:
        for j in ([l - 0.5] if l else []) + [l + 0.5]:
            levels.append("%d %d 0 %.1f 1 %.8f" % (n, l, -j, electrons * (2 * j + 1) / (4 * l + 2)))
    return "\n".join(["i", "%d 2000" % protons, "d", "1", "x", "0.0", "a", "0 %d 0.5 0.00005 100" % len(levels)]
                     + levels + ["w", "density", "q", ""])


def cluster_input(crystal):
    def numbers(values):
        return "".join("%8.4f" % value for value in values)

    lines = [crystal["name"], numbers([crystal["a"]])] + [numbers(side) for side in crystal["cell"]]
    lines += ["%4d" % len(crystal["atoms"])]
    for atom in crystal["atoms"]:
        lines += [atom["name"], "%4d" % len(atom["places"]) + numbers([atom["protons"], 0, atom["radius"]])]
        lines += [numbers(place) for place in atom["places"]]
    return "\n".join(lines + ["   2", numbers([crystal["exchange"]]), "  10", ""])


def calculate(crystal):
    """Return the muffin-tin zero in Rydberg and the phase shifts of each kind of atom."""
    with tempfile.TemporaryDirectory() as folder:
        os.chdir(folder)
        densities = ""
        for atom in crystal["atoms"]:
            Path("atorb").write_text(atom_input(atom["protons"], atom["shells"]))
            bvh.hartfock("atorb")
            densities += Path("density").read_text()
        Path("atomic.i").write_text(densities)
        Path("cluster.i").write_text(cluster_input(crystal))
        zero = bvh.cavpot("", 0, "atomic.i", "cluster.i", "mufftin.d")
        result = bvh.phsh_rel("mufftin.d")
        os.chdir(os.path.dirname(folder))
    return zero, result


if __name__ == "__main__":
    crystals, path = json.loads(Path(sys.argv[1]).read_text()), Path(sys.argv[2]).resolve()
    with path.open("w", newline="") as file:
        table = csv.writer(file)
        table.writerow(["crystal", "atom", "zero_rydberg", "energy_ev"] + ["l%d" % l for l in range(9)])
        for crystal in crystals:
            zero, result = calculate(crystal)
            for item in result:
                for energy, phases in zip(item.energies, item.phases):
                    table.writerow([crystal["name"], item.name.strip(), "%.6f" % zero, "%g" % energy] + ["%.4f" % x for x in phases[:9]])
