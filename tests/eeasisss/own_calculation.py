"""
Independent answers for EEASiSSS of 2021: the same physics without the program.

Units are Bohr radii and Rydberg. ``eeas`` gets its input from two binary files. The functions here write these files
for any potential, so its solution of the Dirac equation can be compared with an exact one.
"""

import os
import subprocess

import numpy as np

import solvers
from phaseshifts.bvh.programs import _executable
from phaseshifts.eeasisss.crystal import MESH, POINTS, STEP, cubic

RYDBERG = 13.60569172  # eV, as in the program
LIGHT = 2 / 7.297352533e-03
KINDS = {"i": "<i4", "d": "<f8"}


def _record(data):
    size = np.array([len(data)], "<i4").tobytes()
    return size + data + size


def _fields(sizes):
    points, types, count, _, shells, momenta, radii = sizes[:7]
    names = [("neq", "i", types), ("nx", "i", types), ("dx", "d", types), ("mesh", "d", points * types)]
    names += [("ad", "d", shells * types), ("ia", "i", shells * types), ("p", "d", momenta), ("rs_table", "d", radii)]
    names += [("table", "d", momenta * radii), ("energies", "d", count), ("coulomb", "d", points * types)]
    names += [("zero", "d", 1), ("radii", "d", types), ("nr", "i", types), ("charges", "d", types)]
    names += [("rho", "d", points * types), ("rs", "d", points * types), ("factor", "d", types), ("tolerance", "d", 2)]
    return names


def read_input(folder):
    """Return the content of the files uinp1 and uinp2 as a dictionary. Tables have a row for each type."""
    with open(os.path.join(folder, "uinp1"), "rb") as handle:
        sizes = np.frombuffer(handle.read()[4:-4], "<i4")
    with open(os.path.join(folder, "uinp2"), "rb") as handle:
        data = handle.read()[4:-4]
    place, result = 129 + 10 * sizes[1], {"sizes": sizes}
    for name, kind, size in _fields(sizes):
        result[name] = np.frombuffer(data, KINDS[kind], size, place).copy()
        place += size * int(KINDS[kind][2])
    assert place == len(data)
    for name in ("mesh", "coulomb", "rho", "rs", "table"):
        result[name] = result[name].reshape(-1, sizes[5] if name == "table" else sizes[0])
    return result


def run_second_program(record, folder, potential, charge, radius, energies, highest):
    """
    Return the phases of the second program for V(r) without a self-energy: energy, (up, down, up, down), l.

    V must be zero at the radius. ``energies`` are in eV.
    """
    last = int(np.searchsorted(MESH, radius)) + 1
    sizes = np.array([POINTS, 1, len(energies), 1, 8, 4, 4, 1, highest], "<i4")
    values = dict(neq=[1], nx=[POINTS], dx=[STEP], mesh=MESH, ad=np.ones(8), ia=np.ones(8), p=[0, 1, 2, 3])
    # the program divides by differences of its table, so it cannot be exactly zero
    values.update(
        rs_table=[1, 2, 3, 4], table=np.full(16, -1e-13), energies=energies, coulomb=potential(MESH), zero=[0]
    )
    values.update(radii=[radius], nr=[last], charges=[charge], rho=np.ones(POINTS), rs=np.full(POINTS, 2.0), factor=[1])
    values.update(tolerance=[1e-6, 1e-9])
    data = b" " * 127 + b"nn" + b" " * 10
    for name, kind, size in _fields(sizes):
        assert np.size(values[name]) == size
        data += np.asarray(values[name], KINDS[kind]).tobytes()
    os.makedirs(os.path.join(folder, "thread1"))
    for name, content in (("uinp1", _record(sizes.tobytes())), ("uinp2", _record(data)), ("thread1/threadno", b"1\n")):
        with open(os.path.join(folder, name), "wb") as handle:
            handle.write(content)
    subprocess.run([_executable(record["folder"], "eeas")], cwd=os.path.join(folder, "thread1"), check=True)
    found = [np.fromfile(os.path.join(folder, "udat%i" % (n + 1)))[1:] for n in range(len(energies))]
    return np.array(found).reshape(len(energies), 4, highest + 1)


def table(data, p, rs):
    """Return the table of the self-energy at p / p_F and rs, linear between its points, a / (p + b) above 3."""

    def linear(p, rs):
        rs = np.clip(rs, data["rs_table"][0], data["rs_table"][-1])
        i = np.clip(np.searchsorted(data["p"], p) - 1, 0, len(data["p"]) - 2)
        k = np.clip(np.searchsorted(data["rs_table"], rs) - 1, 0, len(data["rs_table"]) - 2)
        a = (p - data["p"][i]) / (data["p"][i + 1] - data["p"][i])
        b = (rs - data["rs_table"][k]) / (data["rs_table"][k + 1] - data["rs_table"][k])
        t = data["table"]
        return (1 - b) * ((1 - a) * t[k, i] + a * t[k, i + 1]) + b * ((1 - a) * t[k + 1, i] + a * t[k + 1, i + 1])

    end, before, again = [linear(np.full_like(rs, x), rs) for x in (3.0, 2.9, 2.8)]
    slope = 10 * (1.5 * end - 2 * before + 0.5 * again)
    return np.where(p > 3, -end * end / slope / (p - 3 - end / slope), linear(np.minimum(p, 3), rs))


def self_energy(data, energy, rs):
    """Return the self-energy for the energy in the vacuum, from equation (7) of the article by bisection."""
    fermi = (2.25 * np.pi) ** (2 / 3) / rs**2
    at_fermi = table(data, np.ones_like(rs), rs)
    low, high = np.zeros_like(rs), np.sqrt(1 + energy / fermi + rs) + 1
    for _ in range(60):
        p = (low + high) / 2
        above = p * p - 1 - energy / fermi - rs * (at_fermi - table(data, p, rs)) > 0
        low, high = np.where(above, low, p), np.where(above, p, high)
    return table(data, p, rs) * rs * fermi


def smooth(values, times=128):
    """The program smooths the self-energy along the mesh."""
    for _ in range(times):
        middle = (values[:-2] + 2 * values[1:-1] + values[2:]) / 4
        values = np.concatenate([[(2 * values[0] + values[1]) / 3], middle, [(values[-2] + 2 * values[-1]) / 3]])
    return values


def dirac(potential, charge, radius, energy, highest, steps=4000):
    """
    Return the phases of both spins for one energy and all l.

    This is solvers.dirac for many kappa at once, because the potential is another one for each energy. ``potential`` is
    relative to the one between the spheres, and so is the energy.
    """
    l = np.arange(highest + 1)
    kappa = np.array([-l - 1, np.where(l == 0, -1, l)], float)
    other = np.where(kappa > 0, l - 1, l + 1)
    zeta = 2 * charge / LIGHT
    gamma = np.sqrt(kappa**2 - zeta**2)
    x = np.linspace(np.log(1e-7), np.log(radius), 2 * steps + 1)  # with the points in the middle of the steps
    r = np.exp(x)
    small = r * (energy - potential(r)) / LIGHT
    large = small + r * LIGHT
    step = 2 * (x[1] - x[0])

    def derivative(k, y):
        return np.array([-(kappa + gamma) * y[0] + large[k] * y[1], (kappa - gamma) * y[1] - small[k] * y[0]])

    y = np.array([np.ones_like(kappa), (kappa + gamma) / zeta])
    for k in range(0, 2 * steps, 2):
        one = derivative(k, y)
        two = derivative(k + 1, y + step / 2 * one)
        three = derivative(k + 1, y + step / 2 * two)
        y = y + step / 6 * (one + 2 * two + 2 * three + derivative(k + 2, y + step * three))
        y = y / np.abs(y).max(axis=0)
    wave = np.sqrt(energy + (energy / LIGHT) ** 2)
    factor = wave / (energy / LIGHT + LIGHT) * np.where(kappa > 0, 1, -1)
    j, n = np.array([solvers.bessel(int(k), wave * radius)[:2] for k in range(highest + 2)], float).T
    ratio, l = y[1] / y[0], np.array([l, l])
    return np.arctan((factor * j[other] - ratio * j[l]) / (factor * n[other] - ratio * n[l]))


def phases(data, number):
    """Return the potential between the spheres in eV, and the phases (up, down) of each type for one energy."""
    energy, highest = data["energies"][number] / RYDBERG, data["sizes"][8]
    potentials, at_radius = [], []
    for kind, radius in enumerate(data["radii"]):
        inside = slice(0, data["nr"][kind])
        potentials.append(smooth(self_energy(data, energy, data["rs"][kind][inside])))
        x = np.log(data["mesh"][kind][inside])
        at_radius.append(cubic(x, potentials[-1], np.log([radius]))[0])
    zero = np.dot(data["neq"], at_radius) / data["neq"].sum()
    result = []
    for kind, radius in enumerate(data["radii"]):
        r = data["mesh"][kind][: data["nr"][kind]]
        values = r * (data["coulomb"][kind][: len(r)] + potentials[kind] - at_radius[kind])

        def potential(radii):  # relative to the one between the spheres
            return cubic(np.log(r), values, np.log(np.atleast_1d(radii))) / radii  # noqa: B023 - used at once

        result.append(dirac(potential, data["charges"][kind], radius, energy - zero, highest))
    return zero * RYDBERG, np.array(result)


def difference(one, other):
    """Return the largest difference of phases, which are only known up to a multiple of pi."""
    difference = np.asarray(one) - other
    return np.abs(difference - np.pi * np.round(difference / np.pi)).max()
