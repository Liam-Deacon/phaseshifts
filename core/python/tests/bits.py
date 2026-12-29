"""Same output as examples/dump.rs, from Python: all bits of all results.
python -I bits.py output-of-dump folders...   The names of the cases are the first words in the output of dump,
their files are in one of the folders. The free atoms come last, their file is interfaces/atoms.txt beside the
first folder."""
import struct
import sys
import warnings
from pathlib import Path

import numpy as np
from phaseshifts_core import (Atom, PhaseShiftError, PhaseShiftWarning, Potential, Site, configuration, crystal,
                              free_atom, make_continuous, phases)

warnings.simplefilter("ignore", PhaseShiftWarning)
ATOMIC = {"length_unit": "bohr", "energy_unit": "hartree"}


def bits(*values):
    return "".join(f" {struct.pack('>d', x).hex()}" for x in values)


def print_phases(name, table):
    columns = [table.up_rad, table.down_rad, table.mean_rad, table.coherence, table.error_rad, table.mesh_error_rad]
    for row in zip(*(x.ravel() for x in columns)):
        print(name + bits(*row))


def print_potential(name, take):
    charge, radius, c, n, m, l_max = take(6)
    r, v, energies = take(n), take(n), take(m)
    potential = Potential(r, v, radius, charge=charge, **ATOMIC)
    table = phases(potential, energies, int(l_max), energy_unit="hartree", speed_of_light=c)
    print_phases(name, table)
    print_phases(name, make_continuous(table)[0])


def print_status(name, e):
    first, second = (*e.which, -1, -1)[:2]
    print(f"{name} status {e.code} {first} {second}{bits(e.value)}")


def print_atom(name, protons, charge, exchange, c, step, sphere, radius, model, iterations, *shells):
    try:
        atom = free_atom(
            int(protons), charge, np.reshape(shells, (-1, 3)) if shells else None, exchange=exchange,
            speed_of_light=c, step=step, sphere_bohr=(sphere, radius) if sphere else None,
            model=("relativistic", "local", "exchange_only", "hartree_fock")[int(model)],
            max_iterations=int(iterations))
    except PhaseShiftError as e:
        return print_status(name, e)
    s, r, density = atom.summary, atom.r_bohr, atom.density_per_bohr3
    numbers = [
        s.charge, s.electrons, s.total_hartree, s.kinetic_hartree, s.nuclear_hartree, s.coulomb_hartree,
        s.exchange_correlation_hartree, s.sphere_hartree, s.square_radius_bohr2, s.virial_hartree,
        s.total_error_hartree, s.level_error_hartree]
    print(f"{name}{bits(*numbers)} {s.iterations} {len(r)} {len(atom.levels)}")
    for x in atom.levels:
        print(f"{name} {x.n} {x.l} {x.two_j}{bits(x.electrons, x.energy_hartree)}")
    for row in zip(r, density):
        print(name + bits(*row))


def print_crystal(name, take, before):
    atom_count, vectors, site_count = take(3)
    atoms = []
    for _ in range(int(atom_count)):
        n, charge, electrons = take(3)
        atoms.append(Atom(take(n), take(n), charge, electrons, length_unit="bohr"))
    cell = take(3 * vectors).reshape(-1, 3)
    sites = [Site(x[:3], int(x[4]), x[3]) for x in take(5 * site_count).reshape(-1, 5)]
    exchange, first, max_error, points, density, planes, overlap, bulk = take(8)
    try:
        result = crystal(
            atoms, cell, sites, length_unit="bohr", bulk=before if bulk else None, exchange=exchange,
            points=int(points), first_radius_bohr=first, max_error_hartree=max_error,
            constant="mean_density" if density else "mean", slab="planes" if planes else "bulk",
            allow_overlap=bool(overlap))
    except PhaseShiftError as e:
        print_status(name, e)
        return before
    s = result.summary
    numbers = [
        s.constant_hartree, s.mean_hartree, s.mean_density_hartree, s.coulomb_hartree, s.density_per_bohr3,
        s.volume_bohr3, s.cutoff_bohr, s.error_hartree, s.table_error_hartree, s.cutoff_error_hartree,
        s.integral_error_hartree, s.check_error_hartree, s.ends_error_hartree, s.inner_error_hartree,
        s.slab_error_hartree, s.dipole_hartree, s.gap_bohr]
    print(f"{name}{bits(*numbers, *np.ravel(s.cell_bohr))} {sum(result.warnings)} {len(result.spheres)}")
    for i, s in enumerate(result.spheres):
        numbers = [s.radius_bohr, s.charge, s.step_hartree, s.coulomb_hartree, s.density_per_bohr3, s.table_end_bohr]
        print(f"{name}{bits(*s.position_bohr, *numbers)} {s.kind} {s.same_as}")
        c = result.curves(i)
        for row in zip(c.r_bohr, c.v_hartree, c.coulomb_hartree, c.density_per_bohr3):
            print(name + bits(*row))
    energies = result.energies_hartree([1.0, 4.0], energy_unit="hartree")
    print_phases(name, phases(result.potential(len(sites) - 1), energies, 4, energy_unit="hartree"))
    return result


before = None
for name in dict.fromkeys(line.split()[0] for line in open(sys.argv[1])):
    if name == "shells":
        break
    path = next(p for p in (Path(folder, name + ".txt") for folder in sys.argv[2:]) if p.exists())
    numbers = np.array(path.read_text().split(), dtype=float)
    at = 0

    def take(n):
        global at
        at += int(n)
        return numbers[at - int(n):at]

    if path.parent == Path(sys.argv[2]):
        print_potential(name, take)
    else:
        before = print_crystal(name, take, before)

for z in range(105):
    for charge in range(-2, 8):
        print("shells", z, charge, *(f"{n} {l} {electrons:g}" for n, l, electrons in configuration(z, charge) or []))
for line in (Path(sys.argv[2]).parent / "interfaces" / "atoms.txt").read_text().splitlines()[1:]:
    name, *numbers = line.split()
    print_atom(name, *map(float, numbers))
