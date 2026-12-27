"""The independent calculation of the notebooks against results which are known exactly."""

import importlib.util
import pathlib

import numpy as np
import pytest

FOLDER = pathlib.Path(__file__).resolve().parents[2] / "notebooks"
spec = importlib.util.spec_from_file_location("radial_dirac", str(FOLDER / "radial_dirac.py"))
rd = importlib.util.module_from_spec(spec)
spec.loader.exec_module(rd)

START, STEP = -9.0, 0.03
RADII = np.exp(START + STEP * np.arange(340))
ENERGY = np.array([1.0, 5.0, 12.0, 22.0])


def difference(a, b):
    return np.abs((a - b + np.pi / 2) % np.pi - np.pi / 2).max()


def test_bessel_functions():
    x = np.array([0.05, 1.0, 7.3, 40.0])
    j, y = rd.bessel(12, x)
    assert np.allclose(j[2], (3 / x**2 - 1) * np.sin(x) / x - 3 * np.cos(x) / x**2, rtol=1e-9, atol=1e-13)
    assert np.allclose(j[1:] * y[:-1] - j[:-1] * y[1:], 1 / x**2, rtol=1e-9)


def test_no_potential_gives_no_phase():
    for phase in rd.spin_phases(START, STEP, 0 * RADII, 2.3, ENERGY, 8):
        assert np.abs(phase).max() < 2e-6


@pytest.mark.parametrize("potential", [-1.5, 0.6])
@pytest.mark.parametrize("radius", [2.3, 3.1])
def test_constant_potential(potential, radius):
    exact = rd.square_well(potential, radius, ENERGY, 8)
    for phase in rd.spin_phases(START, STEP, potential * RADII, radius, ENERGY, 8, light=1e6):
        assert difference(phase, exact) < 5e-6


def test_smaller_steps_change_nothing():
    rv = -56 * np.exp(-2 * RADII)
    rough, fine = (rd.spin_phases(START, STEP, rv, 2.3, ENERGY, 8, parts=n) for n in (4, 12))
    assert difference(rough[0], fine[0]) < 1e-5 and difference(rough[1], fine[1]) < 1e-5


def test_the_mean_of_both_spins_uses_one_branch():
    up, down = np.array([[0.2, 1.55]]), np.array([[0.2, -1.55]])
    assert np.allclose(rd.spin_mean(up, down), [[0.2, 1.55 + (2 * np.pi / 2 - 3.10) / 3]])
