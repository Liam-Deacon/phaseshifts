"""
The same numbers as the last version with its own repaired programs (commit 3311b94, it calls itself 0.1.9).

Three differences are switched off here: the radius of the sphere in phsh_rel, the electrons of open shells in
hartfock, and single precision in cavpot.

reference.json has phases of that version for the crystals below. This file made it: run it with the Python of the old
version and the name of an empty folder.
"""

import json
import os
import sys

import numpy as np
import pytest

REFERENCE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "reference.json")

# levels of the atoms: (n, l, j, electrons). A negative j is the mean of both spins
LEVELS = {
    "O": (8, [(1, 0, -0.5, 2), (2, 0, -0.5, 2), (2, 1, -0.5, 4 / 3.0), (2, 1, -1.5, 8 / 3.0)]),
    "Ni": (28, [(1, 0, -0.5, 2), (2, 0, -0.5, 2), (2, 1, -0.5, 2), (2, 1, -1.5, 4), (3, 0, -0.5, 2), (3, 1, -0.5, 2),
                (3, 1, -1.5, 4), (3, 2, -1.5, 3.2), (3, 2, -2.5, 4.8), (4, 0, -0.5, 2)]),
    "Cu": (29, [(1, 0, -0.5, 2), (2, 0, -0.5, 2), (2, 1, -0.5, 2), (2, 1, -1.5, 4), (3, 0, -0.5, 2), (3, 1, -0.5, 2),
                (3, 1, -1.5, 4), (3, 2, -1.5, 4), (3, 2, -2.5, 6), (4, 0, -0.5, 1)]),
}  # fmt: skip
CELLS = {
    # name: (cell, [(element, radius, sites)], slab), lengths in Bohr radii
    "Ni": ([[4.7089, 0, 0], [0, 4.7089, 0], [0, 0, 6.6594]], [("Ni", 2.35, [[0, 0, 0], [2.3545, 2.3545, 3.3297]])], 0),
    "NiO": (
        [[0, 3.9385, 3.9385], [3.9385, 0, 3.9385], [3.9385, 3.9385, 0]],
        [("Ni", 2.1, [[0, 0, 0]]), ("O", 1.6, [[3.9385, 0, 0]])],
        0,
    ),
    "oblique": (
        [[5.1, 0.3, 0], [9.6, 5.3, 0.4], [-4.4, 6.2, 9.7]],
        [("Cu", 2.2, [[0.2, 0.1, -9.6]]), ("O", 1.7, [[2.1, 2.7, 5.3]])],
        0,
    ),
    "slab": (
        [[4.7089, 0, 0], [0, 4.7089, 0], [0, 0, 80.0]],
        [("Cu", 2.35, [[0, 0, 3.4]]), ("Ni", 2.35, [[2.3545, 2.3545, 0]]), ("Ni", 2.35, [[0, 0, -3.3297]])],
        1,
    ),
}


def write_atom(folder, element):
    charge, levels = LEVELS[element]
    lines = ["i", "%i 1000" % charge, "d", "1", "x", "0.0", "a", "0 %i 0.5 0.0005 100" % len(levels)]
    lines += ["%i %i %i %.1f 1 %.8f" % (n, l, 0, j, electrons) for n, l, j, electrons in levels]
    path = os.path.join(str(folder), "atorb_" + element)
    with open(path, "w") as handle:
        handle.write("\n".join(lines + ["w", "at_" + element, "q"]) + "\n")
    return path


def calculate(libphsh, folder):
    """Calculate everything in a folder. Return {crystal: [zero, phases of the programs]} at some energies."""
    os.chdir(str(folder))
    densities, results = {}, {}
    for element in sorted(LEVELS):
        libphsh.hartfock(write_atom(folder, element))
        with open("at_" + element) as handle:
            densities[element] = handle.read()
    for name in sorted(CELLS):  # "Ni" is before "slab"
        cell, atoms, slab = CELLS[name]
        with open("atomic.i", "w") as handle:
            handle.write("".join(densities[element] for element, _, _ in atoms))
        lines = [name, "  1.0000"] + ["%8.4f%8.4f%8.4f" % tuple(row) for row in cell] + ["%4i" % len(atoms)]
        for element, radius, sites in atoms:
            lines += [element, "%4i%8.4f%8.4f%8.4f" % (len(sites), LEVELS[element][0], 0, radius)]
            lines += ["%8.4f%8.4f%8.4f" % tuple(site) for site in sites]
        results[name] = [None]
        for form, program in enumerate(("phsh_cav", "phsh_wil", "phsh_rel")):
            with open("cluster.i", "w") as handle:
                handle.write("\n".join(lines + ["%4i" % form, "  0.7100", "  10"]) + "\n")
            zero = "%.6f" % results["Ni"][0] if slab else ""
            libphsh.cavpot(zero, slab, "atomic.i", "cluster.i", "mufftin.d", "zero", "info")
            if not slab:
                with open("zero") as handle:
                    results[name][0] = float(handle.read())
            getattr(libphsh, program)("mufftin.d", "phasout", "dataph", "log")
            results[name].append(phases("phasout", form, len(atoms)))
    return results


def phases(path, form, types):
    """Return every seventh energy of a file of phases."""
    with open(path) as handle:
        lines = handle.read().split("\n")
    if form == 1:
        numbers = [float(line[k : k + 7]) for line in lines[1:] for k in range(0, len(line.rstrip()), 7)]
        return np.array(numbers).reshape(-1, 1 + 9 * types)[::7, 1:].tolist()
    result, place, count, size = [], 0, [45, None, 57][form], [12, None, 13][form]
    for _ in range(types):
        values, place = [], place + 2
        while len(values) < count * (size + 1):
            row = lines[place].rstrip()
            values += [float(row[:9])] + [float(row[k : k + 8]) for k in range(9, len(row), 8)]
            place += 1
        result += np.array(values).reshape(count, size + 1)[::7, 1:].tolist()
    return result


@pytest.fixture(scope="module")
def found(builds, tmp_path_factory):
    from phaseshifts.lib import libphsh

    here = os.getcwd()
    with pytest.MonkeyPatch.context() as patch:
        patch.setenv("PHASESHIFTS_BVH_DIR", builds.like_version_019())
        try:
            return calculate(libphsh, tmp_path_factory.mktemp("reference"))
        finally:
            os.chdir(here)


@pytest.mark.parametrize("name", sorted(CELLS))
@pytest.mark.filterwarnings("ignore:The phase shift programs in")
def test_same_numbers_as_the_old_version(found, name):
    with open(REFERENCE) as handle:
        right = json.load(handle)[name]
    if not CELLS[name][2]:
        assert abs(found[name][0] - right[0]) < 0.0005
    for one, other in zip(found[name][1:], right[1:]):
        change = np.array(one) - np.array(other)
        assert np.abs(change - np.pi * np.round(change / np.pi)).max() < 0.0002


if __name__ == "__main__":
    from phaseshifts.lib import libphsh as old

    numbers = calculate(old, sys.argv[1])
    with open(REFERENCE, "w") as output:
        output.write(json.dumps(numbers).replace("]], [[", "]],\n[[") + "\n")
