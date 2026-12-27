"""
Compare the phases of phsh_rel with an independent solution of the Dirac equation.

The solver has no code in common with the Fortran programs. So it can also find faults of the original phsh2.
"""

import os
import re

import numpy as np
import pytest
from scipy.interpolate import CubicSpline
from scipy.special import spherical_jn, spherical_yn

from phaseshifts.atorb import Atorb
from phaseshifts.lib import libphsh
from phaseshifts.model import Atom, MTZ_model, Unitcell

RE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Re0001")
LIGHT_SPEED = 137.036  # in atomic units
GRID_START, GRID_STEP = np.log(60.0) - 420 * 0.03125, 0.03125  # logarithm of the radii in Bohr, as in phsh1


def dirac_phases(potential, energies, lmax, radius, substeps=16):
    """
    Return the phases [energy, l] as the mean of both spins, for r V(r) in Rydberg and energies in Rydberg.

    The equations for both components are integrated with the method of Runge and Kutta in ln(r) up to the radius.
    The potential is zero outside.
    """
    logarithms = GRID_START + GRID_STEP * np.arange(len(potential))
    steps = (len(potential) - 1) * substeps
    step = (np.log(radius) - logarithms[0]) / steps
    points = np.linspace(logarithms[0], np.log(radius), 2 * steps + 1)
    radii, values = np.exp(points), CubicSpline(logarithms, np.asarray(potential) / 2.0)(points)  # in Hartree
    energy = np.asarray(energies, dtype=float)[:, None] / 2.0
    kappa = np.array([-l - 1.0 for l in range(lmax + 1)] + [float(l) for l in range(1, lmax + 1)])
    l_values = np.array(list(range(lmax + 1)) + list(range(1, lmax + 1)))

    def slope(index, large, small):
        kinetic = radii[index] * energy - values[index]
        return (
            -kappa * large + (kinetic + 2 * LIGHT_SPEED**2 * radii[index]) / LIGHT_SPEED * small,
            kappa * small - kinetic / LIGHT_SPEED * large,
        )

    charge = -values[0]
    large = np.ones((len(energy), len(kappa)))
    small = large * LIGHT_SPEED * (np.sqrt(kappa**2 - (charge / LIGHT_SPEED) ** 2) + kappa) / charge
    for i in range(0, 2 * steps, 2):
        first = slope(i, large, small)
        second = slope(i + 1, large + step / 2 * first[0], small + step / 2 * first[1])
        third = slope(i + 1, large + step / 2 * second[0], small + step / 2 * second[1])
        fourth = slope(i + 2, large + step * third[0], small + step * third[1])
        large = large + step / 6 * (first[0] + 2 * second[0] + 2 * third[0] + fourth[0])
        small = small + step / 6 * (first[1] + 2 * second[1] + 2 * third[1] + fourth[1])
        size = abs(large) + abs(small)
        large, small = large / size, small / size

    derivative = -kappa / radius + (energy + 2 * LIGHT_SPEED**2) / LIGHT_SPEED * small / large - 1 / radius
    wave = np.sqrt(2 * energy)
    tangent = (
        wave * spherical_jn(l_values, wave * radius, True) - derivative * spherical_jn(l_values, wave * radius)
    ) / (wave * spherical_yn(l_values, wave * radius, True) - derivative * spherical_yn(l_values, wave * radius))
    phases = np.arctan(tangent)
    up, down = phases[:, : lmax + 1], np.hstack([phases[:, :1], phases[:, lmax + 1 :]])
    down = up + (down - up + np.pi / 2) % np.pi - np.pi / 2  # both spins on the same branch
    l_values = np.arange(lmax + 1)
    return ((l_values + 1) * up + l_values * down) / (2 * l_values + 1)


def run_phsh_rel(folder, number, radius, potential, energies):
    """Return the energies in eV and the phases [energy, l] of the library for one type of atoms."""
    lines = ["Test", "%12.4f%12.4f%12.4f    %3i    %12.4f" % (energies[0], energies[2], energies[1], 12, 0.0)]
    lines.append("%4i%10.6f%4i" % (number, radius, len(potential)))
    lines += ["".join("%14.6E" % value for value in potential[i : i + 5]) for i in range(0, len(potential), 5)]
    names = [str(folder / name) for name in ("mufftin.d", "phasout", "dataph.d", "inpdat")]
    with open(names[0], "w") as handle:
        handle.write("\n".join(lines) + "\n")

    libphsh.phsh_rel(*names)

    with open(names[1]) as handle:
        numbers = [float(text) for text in re.findall(r"-?\d*\.\d+", handle.read().split("\n", 2)[2])]
    rows = np.array(numbers).reshape(-1, 14)
    return rows[:, 0], rows[:, 1:]


def distance(phases, others):
    """Return the largest difference modulo pi."""
    return abs((phases - others + np.pi / 2) % np.pi - np.pi / 2).max()


@pytest.mark.needs_programs
@pytest.mark.parametrize("height", [-0.2, 0.0, 0.3])
def test_phsh_rel_keeps_the_sign_of_the_potential(tmp_path, height):
    """
    Muffin-tin potentials can be above the muffin-tin zero near the edge of the sphere.

    phsh2 and the library made all values negative.
    """
    radii = np.exp(GRID_START + GRID_STEP * np.arange(318))
    potential = -58.0 * np.exp(-radii / 0.45) + height * radii  # r V(r) of an atom like Cu
    assert bool(potential.max() > 0) is (height > 0)

    energies, phases = run_phsh_rel(tmp_path, 29, 2.3, potential, (20.0, 300.0, 20.0))

    assert distance(phases[:, :8], dirac_phases(potential, energies / 13.6, 7, 2.3)) < 3e-4


@pytest.mark.needs_programs
@pytest.mark.parametrize("start", [20.0, 90.0, 100.0])
def test_phsh_rel_at_the_first_energy(tmp_path, start):
    """
    The phases of the two spins can be on different branches of the arc tangent.

    phsh2 and the library used the mean without a correction for the first energy, so l = 1 was wrong by pi/3 at 90 eV.
    """
    with open(os.path.join(RE_DIR, "mufftin_Re_bulk.d")) as handle:
        lines = handle.read().splitlines()
    number, radius, size = lines[2].split()[:3]
    text = " ".join(lines[3 : 3 + (int(size) + 4) // 5])
    potential = np.array([float(value) for value in re.findall(r"-?\d*\.\d+E[-+]\d\d", text)])
    assert len(potential) == int(size)

    energies, phases = run_phsh_rel(tmp_path, int(number), float(radius), potential, (start, 120.0, 5.0))

    assert energies[0] == start
    assert distance(phases[:, :8], dirac_phases(potential, energies / 13.6, 7, float(radius), 32)) < 3e-4


@pytest.fixture(scope="module", params=[("Pb", 3.6, 1.6), ("Re", 2.9, 1.37), ("W", 2.95, 1.3), ("Au", 3.0, 1.4)])
def heavy_atom(request, tmp_path_factory):
    """Return the charge, the radius and the potential of an atom in a simple cubic crystal."""
    element, size, radius = request.param
    folder = tmp_path_factory.mktemp(element)
    names = [str(folder / name) for name in ("cluster.i", "mufftin.d", "bmtz", "info")]
    density = Atorb.calculate_Q_density(element=element, output_dir=str(folder), filename=str(folder / "atorb"))
    cell = Unitcell(size, size, [[size, 0, 0], [0, size, 0], [0, 0, size]])
    atom = Atom(element, coordinates=[0.0, 0.0, 0.0], radius=radius)
    MTZ_model(cell, atoms=[atom]).gen_input(filename=names[0])
    libphsh.cavpot("", 0, density, *names)
    with open(names[1]) as handle:
        lines = handle.read().splitlines()
    number, radius, points = lines[2].split()[:3]
    values = re.findall(r"-?\d*\.\d+E[-+]\d\d", " ".join(lines[3:]))[: int(points)]
    return int(number), float(radius), np.array([float(value) for value in values])


@pytest.mark.needs_programs
@pytest.mark.parametrize("start, stop", [(1.0, 60.0), (3.5, 15.0), (4.0, 15.0), (7.0, 20.0), (11.0, 40.0)])
def test_phases_of_heavy_elements_are_the_mean_of_the_spins(tmp_path, heavy_atom, start, stop):
    """
    The phases of the two spins of Pb differ by up to 1.12 rad for l = 1, those of Re by 1.51 rad for l = 2.

    The library only looked for differences above 2.5 rad, so the phase of Pb was wrong by pi/3 from 4 eV.
    """
    number, radius, potential = heavy_atom

    energies, phases = run_phsh_rel(tmp_path, number, radius, potential, (start, stop, 0.5))

    assert distance(phases[:, :6], dirac_phases(potential, energies / 13.6, 5, radius, 32)) < 3e-4
