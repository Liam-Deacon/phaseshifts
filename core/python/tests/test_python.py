"""Tests of the Python interface, with the installed package:   python -I python/tests/test_python.py
The numbers themselves are tested in the core. Here: units, arrays, errors, threads and memory."""
import contextlib
import functools
import gc
import inspect
import io
import math
import pickle
import re
import subprocess
import sys
import threading
import time
import unittest
import warnings
from pathlib import Path

try:
    import resource
except ImportError:  # Windows
    resource = None

import numpy as np
import phaseshifts_core
from phaseshifts_core import (Atom, PhaseShiftError, PhaseShiftWarning, Potential, Site, configuration, crystal,
                              free_atom, make_continuous, phases)

# by hand, not from the package: Bohr radius (1e-10 m), Hartree and Rydberg energy (eV), CODATA 2022
BOHR, HARTREE, RYDBERG = 0.529177210544, 27.211386245981, 13.605693122990
INPUT = {"length_unit": "bohr", "energy_unit": "hartree"}


def mesh(last=30.0, first=1e-6, step=0.0125):
    return first * np.exp(step * np.arange(math.ceil(math.log(last / first) / step) + 1))


def density(r, *shells):
    """Electrons in shells: (number, decay), or (number, decay, power of r)."""
    n = 0.0
    for number, decay, *power in shells:
        p = power[0] if power else 0
        n = n + number * decay ** (p + 3) / (4 * np.pi * math.factorial(p + 2)) * r**p * np.exp(-decay * r)
    return n


def atom(protons, *shells, r=None, unit="bohr", scale=1.0):
    r = mesh() if r is None else r
    return Atom(r * scale, density(r, *shells) / scale**3, protons, sum(s[0] for s in shells), length_unit=unit)


METAL = (13, (2, 25.4), (8, 8.85, 2), (3, 7 / 3, 4))
OXYGEN = (8, (2, 15.0), (6, 4.0))
TRICLINIC = np.array([[5.6, 0.0, 0.0], [1.3, 6.4, 0.0], [-0.9, 1.1, 7.3]])
PLACES = np.array([[0.0, 0.2, 0.1], [3.0, 3.5, 3.6]])


def two_atoms(unit="bohr", scale=1.0, **options):
    """A crystal without any symmetry, all lengths multiplied with `scale`."""
    atoms = [atom(*METAL, unit=unit, scale=scale), atom(*OXYGEN, unit=unit, scale=scale)]
    sites = [Site(PLACES[0] * scale, 0, 2.2 * scale), Site(PLACES[1] * scale, 1, 1.8 * scale)]
    options = {"points": 60, **options}
    return crystal(atoms, TRICLINIC * scale, sites, length_unit=unit, **options)


def values(result):
    """All numbers of a result of `free_atom`, `crystal`, `phases` or `curves` in one array."""
    if isinstance(result, phaseshifts_core.FreeAtom):
        parts = [values(x) for x in [result.summary, *result.levels]]
        return np.concatenate([*parts, result.r_bohr, result.density_per_bohr3])
    if isinstance(result, phaseshifts_core.Crystal):
        s = [getattr(result.summary, name) for name in names(phaseshifts_core.Summary)]
        spheres = [getattr(x, name) for x in result.spheres for name in names(phaseshifts_core.Sphere)]
        curves = [values(result.curves(i)) for i in range(len(result.spheres))]
        return np.concatenate([np.ravel(x) for x in s + spheres + curves])
    return np.concatenate([np.ravel(getattr(result, name)) for name in names(type(result))])


def names(kind):
    return [name for name in dir(kind) if not name.startswith("_")]


R = np.linspace(0.05, 2.5, 50)
V = -8.0 / R * np.exp(-1.3 * R)


def potential(r=R, v=V, radius=2.0, charge=8.0, **options):
    return Potential(r, v, radius, charge=charge, **{**INPUT, **options})


class Test(unittest.TestCase):
    def setUp(self):
        warnings.simplefilter("ignore", PhaseShiftWarning)

    def same(self, a, b):
        self.assertEqual(values(a).tobytes(), values(b).tobytes())

    def near(self, a, b, relative=1e-9):
        np.testing.assert_allclose(values(a), values(b), rtol=relative, atol=relative)

    def raises(self, kind, text, call):
        with self.assertRaisesRegex(kind, text) as caught:
            call()
        return caught.exception


class Units(Test):
    def test_crystal_in_angstrom(self):
        bohr, angstrom = two_atoms(), two_atoms("angstrom", BOHR)
        self.near(bohr, angstrom)
        self.assertEqual(bohr.spheres[1].radius_bohr, 1.8)
        # the same numbers in the wrong unit are another crystal
        self.assertGreater(abs(two_atoms("angstrom", 0.95 * BOHR).summary.constant_hartree
                               - bohr.summary.constant_hartree), 1e-3)

    def test_potential_and_energies(self):
        energies = np.array([0.7, 1.9, 4.0])
        right = phases(potential(), energies, 3, energy_unit="hartree")
        for unit, size in ("hartree", 1.0), ("rydberg", 2.0), ("ev", HARTREE), ("ev", 2 * RYDBERG):
            with self.subTest(unit):
                self.near(right, phases(potential(v=V * size, energy_unit=unit), energies, 3, energy_unit="hartree"))
                self.near(right, phases(potential(), energies * size, 3, energy_unit=unit))
        self.near(right, phases(potential(R * BOHR, radius=2.0 * BOHR, length_unit="angstrom"), energies, 3,
                                energy_unit="hartree"))
        # division by the constant, bit for bit
        self.same(phases(potential(), energies / HARTREE, 3, energy_unit="hartree"),
                  phases(potential(), energies, 3, energy_unit="ev"))

    def test_energies_from_the_vacuum(self):
        result = two_atoms()
        constant = result.summary.constant_hartree
        self.assertLess(constant, -0.1)
        for unit, size in ("hartree", 1.0), ("rydberg", 2.0), ("ev", HARTREE):
            energies = result.energies_hartree([1.0, 50.0], energy_unit=unit)
            self.assertEqual(list(energies), [1.0 / size - constant, 50.0 / size - constant])

    def test_units_have_no_default(self):
        length, energy = '"bohr" or "angstrom"', '"hartree" or "rydberg" or "ev"'
        good, result = potential(), two_atoms()
        calls = [
            (length, lambda **unit: Atom(R, V, 1, 1, **unit), "length_unit"),
            (length, lambda **unit: crystal([], TRICLINIC, [], **unit), "length_unit"),
            (length, lambda **unit: Potential(R, V, 2.0, charge=8, energy_unit="ev", **unit), "length_unit"),
            (energy, lambda **unit: Potential(R, V, 2.0, charge=8, length_unit="bohr", **unit), "energy_unit"),
            (energy, lambda **unit: phases(good, [1.0], 2, **unit), "energy_unit"),
            (energy, lambda **unit: result.energies_hartree([1.0], **unit), "energy_unit"),
        ]
        for choices, call, name in calls:
            self.raises(TypeError, f"{name} is missing.*{choices}", call)
            self.raises(ValueError, f'{name} must be {choices}, not "nm"', lambda: call(**{name: "nm"}))


class Interface(Test):
    def test_defaults_in_the_help_are_the_ones_of_the_core(self):
        def written(function):
            return {name: p.default for name, p in inspect.signature(function).parameters.items()
                    if p.default is not p.empty}

        options = written(crystal)
        self.assertEqual(len(options), 8)
        self.assertEqual(options.pop("points"), 600)
        self.same(two_atoms(), two_atoms(**options))
        self.assertEqual(len(two_atoms(points=600).curves(0).r_bohr), 600)
        atoms, sites = [atom(*METAL)], [Site([0, 0, 0], 0)]
        self.assertEqual(len(crystal(atoms, 5.4 * np.eye(3), sites, length_unit="bohr").curves(0).r_bohr), 600)
        self.assertEqual(two_atoms().curves(0).r_bohr[0], options["first_radius_bohr"])
        self.same(phases(potential(), [1.0], 3, energy_unit="hartree"),
                  phases(potential(), [1.0], 3, energy_unit="hartree", **written(phases)))
        self.assertEqual(len(written(free_atom)), 8)
        self.same(free_atom(3), free_atom(3, **written(free_atom)))

    def test_options_arrive(self):
        normal = two_atoms()
        s = two_atoms(constant="mean_density").summary
        self.assertEqual(s.constant_hartree, s.mean_density_hartree)
        self.assertEqual(normal.summary.constant_hartree, normal.summary.mean_hartree)
        self.assertNotEqual(s.mean_hartree, s.mean_density_hartree)
        self.assertLess(two_atoms(exchange=1.0).summary.mean_hartree, normal.summary.mean_hartree)
        self.assertEqual(two_atoms(first_radius_bohr=1e-4).curves(1).r_bohr[0], 1e-4)
        self.assertGreater(self.raises(PhaseShiftError, "", lambda: two_atoms(max_error_hartree=1e-10)).value, 1e-10)
        one = phases(potential(), [1.0], 3, energy_unit="hartree")
        for option in {"speed_of_light": 1e6}, {"relativistic_outside": False}, {"tolerance": 1e-4}:
            other = phases(potential(), [1.0], 3, energy_unit="hartree", **option)
            self.assertFalse(np.array_equal(one.up_rad, other.up_rad), option)
        self.raises(PhaseShiftError, "one mesh interval", lambda: potential(radius=2.52))
        potential(radius=2.52, extend=True)
        for name in "constant", "slab":
            self.raises(ValueError, f'{name} must be "', lambda: two_atoms(**{name: "x"}))

    def test_free_atom(self):
        """The same values as in the tests of the core, and the way to `crystal`."""
        lithium = free_atom(3)
        self.assertEqual(configuration(3), [(1, 0, 2.0), (2, 0, 1.0)])
        self.same(lithium, free_atom(3, 0, configuration(3)))
        self.same(lithium, free_atom(3, shells=np.array([[1, 0, 2], [2, 0, 1]])))
        self.assertIsNone(configuration(3, 2))
        self.assertEqual([(x.n, x.l, x.two_j, x.electrons) for x in lithium.levels], [(1, 0, 1, 2.0), (2, 0, 1, 1.0)])
        oxide = free_atom(8, -2, sphere_bohr=(2, 2.28))
        self.assertAlmostEqual(oxide.summary.total_hartree, -74.288750075, delta=2e-8)
        self.assertAlmostEqual(oxide.summary.square_radius_bohr2, 23.68933, delta=1e-5)
        self.assertEqual((oxide.summary.charge, oxide.summary.electrons), (8, 10))
        for options in ({"model": "local"}, {"model": "exchange_only"}, {"exchange": 1}, {"speed_of_light": 1e6},
                        {"step": 0.02}):
            self.assertNotEqual(free_atom(3, **options).summary.total_hartree, lithium.summary.total_hartree, options)
        r, n = lithium.r_bohr, lithium.density_per_bohr3
        cell, site = 6.6 * (np.ones((3, 3)) / 2 - np.eye(3)), [Site([0, 0, 0], 0)]
        atoms = lithium.atom(), Atom(r, n, 3, 3, length_unit="bohr")
        self.same(*(crystal([x], cell, site, length_unit="bohr") for x in atoms))

    def test_hartree_fock(self):
        """Values as in tests/hartree_fock.rs. Only the exchange, and the default stays the local density."""
        copper = free_atom(29, model="hartree_fock")
        self.assertAlmostEqual(copper.summary.total_hartree, -1653.4624545, delta=1e-7)
        self.assertAlmostEqual(max(x.energy_hartree for x in copper.levels), -0.2447758, delta=1e-7)
        self.assertGreater(free_atom(29).summary.total_hartree, copper.summary.total_hartree + 1)
        ion = free_atom(17, -1, model="hartree_fock")
        self.assertAlmostEqual(ion.summary.total_hartree, -461.0330616, delta=1e-7)
        self.assertEqual(ion.summary.electrons, 18)
        shells = [*configuration(18), (3, 2, 9.5), (4, 0, 1.5)]
        error = self.raises(PhaseShiftError, "mean of their densities",
                            lambda: free_atom(29, shells=shells, model="hartree_fock"))
        self.assertEqual((error.code, error.which), (46, (4, 0)))
        codes = [self.raises(PhaseShiftError, "", lambda: free_atom(3, sphere_bohr=(1, 2), model="hartree_fock",
                                                                    step=x)).code for x in (0.025, 0.0251)]
        self.assertEqual(codes, [45, 41])

    def test_rows_are_energies_and_columns_are_l(self):
        energies = [0.5, 1.0, 3.0]
        table = phases(potential(), energies, 4, energy_unit="hartree")
        self.assertEqual((table.l_max, list(table.energies_hartree)), (4, energies))
        self.assertEqual(table.up_rad.shape, (3, 5))
        for i, energy in enumerate(energies):
            one = phases(potential(), [energy], 4, energy_unit="hartree")
            self.assertTrue(np.array_equal(one.mean_rad[0], table.mean_rad[i]))
            for l_max in range(5):
                one = phases(potential(), [energy], l_max, energy_unit="hartree")
                self.assertAlmostEqual(one.mean_rad[0, l_max], table.mean_rad[i, l_max], places=13)
        self.assertTrue(np.array_equal(table.up_rad[:, 0], table.down_rad[:, 0]))
        self.assertEqual(phases(potential(), [], 4, energy_unit="ev").up_rad.shape, (0, 5))

    def test_continuous(self):
        energies = np.linspace(0.05, 20.0, 60)
        table = phases(potential(3 * R, 3 * V, 7.0, 72.0), energies, 5, energy_unit="hartree")
        before = values(table)
        curves, change = make_continuous(table)
        self.assertTrue(np.array_equal(values(table), before))
        for name in "up_rad", "down_rad", "mean_rad":
            old, new = getattr(table, name), getattr(curves, name)
            self.assertGreater(abs(np.diff(old, axis=0)).max(), 2.0)
            np.testing.assert_allclose(new, np.unwrap(old, axis=0, period=np.pi), atol=1e-12)
            self.assertTrue(np.array_equal(new[0], old[0]))
        largest = max(abs(np.diff(x, axis=0)).max() for x in (curves.up_rad, curves.down_rad, curves.mean_rad))
        self.assertAlmostEqual(change, largest, places=14)
        for name in "coherence", "error_rad", "mesh_error_rad", "energies_hartree":
            self.assertTrue(np.array_equal(getattr(table, name), getattr(curves, name)))
        self.assertEqual(curves.l_max, 5)
        for name in "mean_rad", "coherence", "energies_hartree":
            x = getattr(table, name)
            x.flags.writeable = True  # somebody can do this
            before, x.flat[-1] = x.flat[-1], np.nan
            self.raises(ValueError, f"{name} has a value which is not finite", lambda: make_continuous(table))
            x.flat[-1] = before

    def test_each_site_has_its_own_result(self):
        result = two_atoms()
        for i, (place, radius, charge) in enumerate(zip(PLACES, (2.2, 1.8), (13, 8))):
            sphere, curves = result.spheres[i], result.curves(i)
            self.assertEqual((sphere.position_bohr, sphere.radius_bohr, sphere.charge), (tuple(place), radius, charge))
            self.assertEqual((sphere.kind, sphere.same_as), (i, i))
            self.assertEqual((curves.r_bohr[-1], curves.v_hartree[-1]), (radius, sphere.step_hartree))
            self.assertAlmostEqual(curves.v_hartree[0] * curves.r_bohr[0], -charge, places=2)
            by_hand = Potential(curves.r_bohr, curves.v_hartree, radius, charge=charge, **INPUT)
            self.same(phases(by_hand, [1.0], 3, energy_unit="hartree"),
                      phases(result.potential(i), [1.0], 3, energy_unit="hartree"))
        for i in -1, 2:
            self.raises(IndexError, f"no site {i}, only 0 to 1", lambda: result.curves(i))
            self.raises(IndexError, f"no site {i}, only 0 to 1", lambda: result.potential(i))
        self.assertEqual(result.summary.cell_bohr, tuple(map(tuple, TRICLINIC)))

    def test_warnings(self):
        def close():
            return crystal([atom(*METAL)], 4.0 * np.eye(3) - 2.0, [Site([0, 0, 0], 0)], length_unit="bohr", points=20)

        with warnings.catch_warnings(record=True) as caught:
            warnings.simplefilter("always")
            result = close()
            line = close.__code__.co_firstlineno + 1
            normal = two_atoms()
        self.assertIn(4, result.warnings)
        self.assertEqual([str(w.message) for w in caught], list(result.warnings.values()))
        self.assertTrue(all(w.category is PhaseShiftWarning and w.lineno == line for w in caught))
        self.assertEqual([w.message.code for w in caught], list(result.warnings))
        self.assertEqual(normal.warnings, {})
        with warnings.catch_warnings():
            warnings.simplefilter("error", PhaseShiftWarning)
            error = self.raises(PhaseShiftWarning, "constant between the spheres", close)
        self.assertEqual(error.code, 4)

    def test_example_of_the_readme(self):
        text = (Path(__file__).parents[1] / "README.md").read_text()
        code, printed = re.search(r"```python\n(.*?)```\n.*?```text\n(.*?)```", text, re.S).groups()
        out = io.StringIO()
        with contextlib.redirect_stdout(out), warnings.catch_warnings():
            warnings.simplefilter("error")
            exec(code, {})
        self.assertEqual(out.getvalue(), printed)


class Errors(Test):
    def test_each_number_of_the_core(self):
        r, n = mesh(), density(mesh(), *METAL[1:])
        hole = np.where(abs(r - 1) < 0.1, -1.0, n)
        coarse, short = mesh(step=0.25), mesh(last=2.0)
        empty = Atom(R, 0 * R, 0, 0, length_unit="bohr")
        plus, minus = atom(3, (2, 6.0)), atom(8, (10, 6.0))
        wall = potential(v=np.full(50, 1e12), charge=0)
        tail = mesh(700.0)
        far = Atom(tail, density(tail, (1, 0.1)), 1, 1, length_unit="bohr")
        cube, square = 6.0 * np.eye(3), 6.0 * np.eye(3)[:2]
        metal, origin = atom(*METAL), Site([0, 0, 0], 0)

        def new(r, n, protons=13, electrons=13):
            return Atom(r, n, protons, electrons, length_unit="bohr")

        def run(energies=(1.0,), l_max=2, **options):
            return phases(potential(), energies, l_max, energy_unit="hartree", **options)

        def solid(atoms=(metal,), sites=(origin,), cell=cube, **options):
            return crystal(atoms, cell, sites, length_unit="bohr", **{"points": 20, **options})

        repeat = [Site([0, 0, -2], 0, 0.8), Site([0, 0, 0], 1, 1.2), Site([0, 0, 2], 0, 0.8)]
        calls = {
            1: lambda: new(R[:6], V[:6]),
            2: lambda: potential(np.append(R[:-1], np.nan)),
            3: lambda: potential(np.append(R[:-1], R[-2])),
            4: lambda: potential(radius=2.6),
            5: lambda: potential(charge=9),
            6: lambda: run([-1.0]),
            7: lambda: run(speed_of_light=0),
            8: lambda: run(tolerance=1),
            9: lambda: run(l_max=101),
            10: lambda: run([1e-30], 20),
            11: lambda: phases(wall, [1.0], 2, energy_unit="hartree"),
            14: lambda: new(r, hole),
            15: lambda: new(short, density(short, *METAL[1:])),
            16: lambda: new(r, n, 14, 14),
            17: lambda: new(r * BOHR, n),
            18: lambda: new(r, 4 * np.pi * r**2 * n),
            19: lambda: solid(cell=np.ones((3, 3))),
            20: lambda: solid(sites=[origin, Site([3, 3, 3], 1)]),
            21: lambda: solid(sites=[origin, Site([6, 0, 0], 0)]),
            22: lambda: solid(sites=[Site([0, 0, 0], 0, 3.25)]),
            23: lambda: solid([empty]),
            24: lambda: solid([plus]),
            25: lambda: solid([plus, minus, atom(9, (10, 6.0))], [Site([0, 0, 0], 0, 1), Site([3, 3, 1], 2, 1)],
                              square, slab="planes"),
            26: lambda: solid(cell=square),
            27: lambda: solid(first_radius_bohr=1e-7),
            28: lambda: solid([far]),
            29: lambda: solid([new(coarse, density(coarse, *METAL[1:]))]),
            # the error of the bulk is a part of the one of the slab
            30: lambda: solid(sites=[Site([0, 0, 6 * k], 0, 3) for k in range(5)], cell=square,
                              bulk=solid(max_error_hartree=1), max_error_hartree=3e-7),
            31: lambda: solid(exchange=2),
            33: lambda: solid([plus, minus], repeat, square, bulk=solid([plus, minus], repeat)),
            35: lambda: free_atom(104),
            36: lambda: free_atom(3, shells=[(1, 0, 2), (2, 0, 2.5)]),
            37: lambda: free_atom(3, shells=[(1, 0, 2)]),
            38: lambda: free_atom(3, 2.0),
            39: lambda: free_atom(9, -1),
            40: lambda: free_atom(30, shells=[*configuration(14), (4, 0, 2), (4, 3, 14)]),
            41: lambda: free_atom(3, step=0.06),
            42: lambda: free_atom(3, max_iterations=3),
            43: lambda: free_atom(1, 0.99, [(8, 0, 0.01)], step=0.05),
            45: lambda: free_atom(3, sphere_bohr=(1, 2.5)),
            46: lambda: free_atom(1, shells=[(1, 0, 0.5), (2, 0, 0.5)], model="hartree_fock"),
        }
        header = (Path(__file__).parents[2] / "include" / "phaseshifts.h").read_text()
        numbers = {int(x) for x in re.findall(r"^    PHASESHIFTS_[A-Z_]+ = (\d+)", header, re.M)}
        # no error, wrong pointer, three internal errors, and no memory (tests/memory.rs and python/src/lib.rs)
        self.assertEqual(numbers - {0, 12, 13, 32, 34, 44}, set(calls))
        found = {}
        for code, call in calls.items():
            with self.subTest(code=code):
                error = self.raises(PhaseShiftError, ".", call)
                self.assertEqual(error.code, code, error)
                self.assertTrue(error.which == () or isinstance(error.which[0], int))
                found[code] = error
        self.assertEqual((found[1].which, found[1].value), ((), 0.0))
        self.assertEqual((found[20].which, found[21].which, found[27].which), ((1,), (0, 1), (0,)))
        self.assertAlmostEqual(found[22].value, 0.5)
        self.assertIn("(numbers 0 and 1)", str(found[21]))
        self.assertAlmostEqual(found[16].value, 13.0)
        self.assertEqual((found[36].which, found[36].value, found[37].value), ((1,), 2.5, 2.0))
        self.assertEqual((found[39].which, found[40].which, found[35].value, found[38].value), ((2, 1), (4, 3), 104, 2))
        # what the help says about `value`, which is 0 here for 21, 23 and 28
        self.assertEqual({code for code in found if found[code].value},
                         {16, 17, 18, 22, 24, 25, 27, 29, 30, 33, 35, 36, 37, 38, 42, 43})
        for text in ("electrons for 16 to 18, 36, 37 and 43", "Bohr for 21 to 23, 27 and 33", "charges for 24",
                     "Hartree for 25, 29 and 30", "neighbours for 28", "charge for 35 and 38", "change for 42",
                     "atom for code 27", "for 6 and 10", "shells for 36", "11, 39, 40, 43 and 46 the numbers n and l"):
            self.assertIn(text, PhaseShiftError.__doc__)
        copy = pickle.loads(pickle.dumps(found[22]))
        self.assertEqual((type(copy), str(copy), vars(copy)), (PhaseShiftError, str(found[22]), vars(found[22])))
        self.assertTrue(issubclass(PhaseShiftError, ValueError))
        self.assertEqual(self.raises(PhaseShiftError, "increase", lambda: make_continuous(run([2.0, 1.0]))).code, 6)

    def test_lengths_which_are_too_large(self):
        """Rust stops the whole program if there is no memory, so this test would not come to its end."""
        class Claim:
            def __len__(self):
                return 2**56

            def __getitem__(self, i):
                raise IndexError

        good, result, metal, site = potential(), two_atoms(), atom(*METAL), Site([0, 0, 0], 0)
        for big in lambda x: np.broadcast_to(x, (2**56,)), lambda x: Claim():
            for call in (
                lambda: crystal([metal], np.eye(3), big(site), length_unit="bohr"),
                lambda: crystal(big(metal), np.eye(3), [site], length_unit="bohr"),
                lambda: Atom(big(1.0), [], 1, 1, length_unit="bohr"),
                lambda: potential(big(1.0), []),
                lambda: phases(good, big(1.0), 2, energy_unit="ev"),
                lambda: result.energies_hartree(big(1.0), energy_unit="ev"),
            ):
                self.raises(MemoryError, "", call)
        with self.assertRaises((MemoryError, ValueError)):
            Atom(R, np.broadcast_to(1.0, (2**56,)), 1, 1, length_unit="bohr")

    def test_units_in_the_texts(self):
        r, n = mesh(), density(mesh(), *METAL[1:])
        both = r"\(r and density must both be in the unit of length_unit\)$"
        for code, args in (16, (r, n, 14, 14)), (17, (r * BOHR, n, 13, 13)), (18, (r, 4 * np.pi * r**2 * n, 13, 13)):
            call = functools.partial(Atom, *args, length_unit="bohr")
            self.assertEqual(self.raises(PhaseShiftError, both, call).code, code)
        # Bohr with the name Angstrom has the right number of electrons
        wrong = crystal([Atom(r, n, 13, 13, length_unit="angstrom")], 6 * np.eye(3), [Site([0, 0, 0], 0)],
                        length_unit="bohr", points=20, max_error_hartree=1)
        self.assertRegex(wrong.warnings[16], both)
        self.raises(PhaseShiftError, "must be in length_unit and energy_unit", lambda: potential(charge=9))

    def test_limits_in_the_help(self):
        metal, site = [atom(*METAL)], [Site([0, 0, 0], 0)]

        def options(**options):  # these vectors are not possible, but the options are checked first
            return self.raises(PhaseShiftError, "", lambda: crystal(metal, np.ones((3, 3)), site, length_unit="bohr",
                                                                    **options))

        def run(l_max=2, **options):
            return self.raises(PhaseShiftError, "", lambda: phases(potential(), [-1.0], l_max, energy_unit="ev",
                                                                   **options)).code

        def described(function, name):
            """The text for this parameter in the help, in one line."""
            return " ".join(re.search(rf"\n{name} : .*\n((    .*\n)+)", function.__doc__)[1].split())

        text = str(options(points=6))
        for name, low, high in ("exchange", 0, 1.5), ("points", 7, 1000000), ("max_error_hartree", 1e-12, 1):
            self.assertIn(f"{name}: {low} to {high}", text)
            self.assertRegex(described(crystal, name), rf"\b{low} to {high}\b")
            below, above = (low - 1, high + 1) if name == "points" else (low - 1e-13, high * 1.001)
            codes = [options(**{name: x}).code for x in (below, low, high, above)]
            self.assertEqual(codes, [31, 19, 19, 31], name)
        self.assertIn("first_radius_bohr: larger than 0", text)
        self.assertEqual([options(first_radius_bohr=x).code for x in (0, 1e-300)], [31, 19])
        for function, name, limit in (
            (crystal, "first_radius_bohr", "Positive"), (Site, "radius", "larger than the first radius of the result"),
            (phases, "l_max", "0 to 100 "), (phases, "speed_of_light", "larger than the absolute nuclear charge"),
            (phases, "tolerance", "1e-15 to 1e-3."), (free_atom, "speed_of_light", "at least 1.1 times"),
        ):
            self.assertIn(limit, described(function, name))
        for name, low, high in ("exchange", 0, 1.5), ("step", 0.002, 0.05), ("max_iterations", 1, 10000):
            self.assertRegex(described(free_atom, name), rf"\b{low} to {high}\b")
            below, above = (low - 1, high + 1) if name == "max_iterations" else (low - 1e-13, high * 1.001)
            # a sphere for a neutral atom is an error too, but the options are checked first
            codes = [self.raises(PhaseShiftError, "", lambda: free_atom(3, sphere_bohr=(1, 2), **{name: x})).code
                     for x in (below, low, high, above)]
            self.assertEqual(codes, [41, 45, 45, 41], name)
        self.assertEqual([run(l_max=x) for x in (0, 100, 101, 2**62)], [6, 6, 9, 9])
        self.assertEqual([run(speed_of_light=x) for x in (8, 8.001)], [7, 6])
        self.assertEqual([run(tolerance=x) for x in (0.9e-15, 1e-15, 1e-3, 1.1e-3)], [8, 6, 6, 8])

    def test_the_first_wrong_energy(self):
        for energies, l_max, code, i in (
            ([1.0, 2.0, -1.0, np.nan], 2, 6, 2), ([1.0, np.nan], 2, 6, 1), ([1.0, 1e-30, 1e-31], 20, 10, 1),
            ([1.0, 1e-30, 0.0], 20, 6, 2),
        ):
            error = self.raises(PhaseShiftError, rf"\(number {i}\)$",
                                lambda: phases(potential(), energies, l_max, energy_unit="hartree"))
            self.assertEqual((error.code, error.which), (code, (i,)))

    def test_one_complex_number(self):
        metal, site = [atom(*METAL)], [Site([0, 0, 0], 0)]
        calls = {
            "protons": lambda x: Atom(R, V, x, 1, length_unit="bohr"),
            "electrons": lambda x: Atom(R, V, 1, x, length_unit="bohr"),
            "radius": lambda x: Site([0, 0, 0], 0, x),
            "radius ": lambda x: potential(radius=x),
            "charge": lambda x: potential(charge=x),
            **{name: lambda x, name=name: crystal(metal, np.eye(3), site, length_unit="bohr", **{name: x})
               for name in ("exchange", "first_radius_bohr", "max_error_hartree")},
            **{name: lambda x, name=name: phases(potential(), [1.0], 2, energy_unit="ev", **{name: x})
               for name in ("speed_of_light", "tolerance")},
            **{name + " ": lambda x, name=name: free_atom(3, **{name: x})
               for name in ("charge", "exchange", "speed_of_light", "step")},
        }
        for name, call in calls.items():
            for x in np.complex128(1 + 2j), np.complex64(1), np.array(1j), 1j:
                self.raises(TypeError, f"^{name.strip()}: a complex number", lambda: call(x))

    def test_wrong_shapes(self):
        good, result = potential(), two_atoms()
        metal = [atom(*METAL)]
        calls = {
            r"r has the shape \(5, 10\), but \(n,\) is needed": lambda: potential(R.reshape(5, 10)),
            r"v has the shape \(49,\), but \(50,\) is needed": lambda: potential(v=V[1:]),
            r"density has the shape \(\), but \(50,\)": lambda: Atom(R, 1.0, 1, 1, length_unit="bohr"),
            r"energies has the shape \(\), but \(n,\)": lambda: phases(good, 1.0, 2, energy_unit="ev"),
            r"vacuum has the shape \(1, 1\), but \(n,\)": lambda: result.energies_hartree([[1.0]], energy_unit="ev"),
            r"cell has the shape \(3, 2\), but \(n, 3\)": lambda: crystal(metal, np.eye(3)[:, :2], [], length_unit="bohr"),
            r"cell has the shape \(9,\), but \(n, 3\)": lambda: crystal(metal, np.ones(9), [], length_unit="bohr"),
            r"position has the shape \(2,\), but \(3,\)": lambda: Site([0, 0], 0),
            r"shells has the shape \(2,\), but \(n, 3\)": lambda: free_atom(1, shells=[1, 0]),
            r"sphere_bohr has the shape \(1,\), but \(2,\)": lambda: free_atom(8, -2, sphere_bohr=[2]),
            'model must be "relativistic" or "local" or "exchange_only" or "hartree_fock"': lambda: free_atom(3, model="x"),
            "max_iterations must not be negative": lambda: free_atom(3, max_iterations=-1),
        }
        for text, call in calls.items():
            self.raises(ValueError, text, call)
        self.raises(ValueError, "kind must not be negative", lambda: Site([0, 0, 0], -1))
        self.raises(ValueError, "l_max must not be negative", lambda: phases(good, [1.0], -1, energy_unit="ev"))
        self.assertEqual(self.raises(PhaseShiftError, "", lambda: potential([], [])).code, 1)

    def test_wrong_values(self):
        metal, site = [atom(*METAL)], [Site([0, 0, 0], 0)]
        for bad in np.nan, np.inf:
            for code, call in (
                (6, lambda: phases(potential(), [1.0, bad], 2, energy_unit="ev")),
                (4, lambda: potential(radius=bad)),
                (19, lambda: crystal(metal, np.diag([5, 5, bad]), site, length_unit="bohr")),
                (20, lambda: crystal(metal, 5 * np.eye(3), [Site([0, bad, 0], 0)], length_unit="bohr")),
                (20, lambda: crystal(metal, 5 * np.eye(3), [Site([0, 0, 0], 2**32)], length_unit="bohr")),
                (35, lambda: free_atom(-1)),
                (35, lambda: free_atom(2**32 + 3)),
                (36, lambda: free_atom(3, shells=[(1, 0, 2), (2.5, 0, 1)])),
                (36, lambda: free_atom(3, shells=[(1, 0, 2), (2, -1, 1)])),
                (36, lambda: free_atom(3, shells=[(1, 0, 2), (bad, 0, 1)])),
                (37, lambda: free_atom(3, bad)),
                (37, lambda: free_atom(1, -bad, [(1, 0, 1)])),
                (41, lambda: free_atom(8, -2, sphere_bohr=(2, bad))),
            ):
                self.assertEqual(self.raises(PhaseShiftError, "", call).code, code)
        for bad in [1j], np.array([1j]), ["1"], [None], "1", {}:
            self.raises(TypeError, "^energies: Cannot cast",
                        lambda: phases(potential(), np.ravel(bad), 2, energy_unit="ev"))
        self.raises(TypeError, "^position: Cannot cast", lambda: Site([0, None, 0], 0))
        self.raises(TypeError, "^sites: .*Site", lambda: crystal(metal, np.eye(3), [[0, 0, 0]], length_unit="bohr"))
        self.raises(TypeError, "^atoms: .*len", lambda: crystal(metal[0], np.eye(3), site, length_unit="bohr"))
        self.raises(PhaseShiftError, "", lambda: crystal(metal, 6 * np.eye(3), [Site([0, 0, 0], 0, np.nan)],
                                                         length_unit="bohr", points=20))
        stub = Path(phaseshifts_core.__file__).with_name("__init__.pyi").read_text()
        for name in "AtomSummary", "Crystal", "Curves", "FreeAtom", "Level", "Phases", "Sphere", "Summary":
            self.raises(TypeError, "", getattr(phaseshifts_core, name))
            self.assertIn(f"def __new__(cls, _: Never) -> {name}:", stub)  # an error for type checkers too


class Arrays(Test):
    def test_kinds_of_arrays(self):
        whole = np.arange(1, 51)
        right = phases(potential(whole, -1.0 / whole, 40, 1), [1, 2], 2, energy_unit="hartree")
        frozen = whole.astype(float)
        frozen.flags.writeable = False
        wide = np.zeros((50, 3), order="F")
        wide[:, 1] = whole
        for name, r in {
            "list": whole.tolist(), "tuple": tuple(whole.tolist()), "int8": whole.astype("i1"), "uint64": whole.astype("u8"),
            "float32": whole.astype("f4"), "big endian": whole.astype(">f8"), "big endian integers": whole.astype(">i4"),
            "read-only": frozen, "column": wide[:, 1], "backwards": frozen[::-1].copy()[::-1], "range": range(1, 51),
            "every second": np.repeat(frozen, 2)[::2], "not aligned": np.frombuffer(b"x" + frozen.tobytes(), "f8", offset=1),
        }.items():
            with self.subTest(name):
                self.same(right, phases(potential(r, -1.0 / whole, 40, 1), [1, 2], 2, energy_unit="hartree"))
                self.assertTrue(np.array_equal(r, whole))

    def test_order_of_the_cell(self):
        right = two_atoms()
        self.assertEqual(right.summary.cell_bohr, tuple(map(tuple, TRICLINIC)))  # one vector in each row
        atoms = [atom(*METAL), atom(*OXYGEN)]
        sites = [Site(tuple(PLACES[0]), 0, 2.2), Site(PLACES[1].astype(">f8"), np.int64(1), np.float32(1.8))]
        sites[1] = Site(sites[1].position, sites[1].kind, 1.8)
        turned = np.zeros((6, 6))
        turned[::2, ::-2] = TRICLINIC
        for cell in np.asfortranarray(TRICLINIC), TRICLINIC.tolist(), turned[::2, ::-2], list(TRICLINIC):
            self.same(right, crystal(tuple(atoms), cell, tuple(sites), length_unit="bohr", points=60))
        self.assertFalse(np.array_equal(
            values(right), values(crystal(atoms, TRICLINIC.T, sites, length_unit="bohr", points=60))))

    def test_results_own_their_memory_and_cannot_be_changed(self):
        result = two_atoms()
        table = phases(result.potential(1), [1.0, 2.0], 3, energy_unit="hartree")
        curves = result.curves(0)
        arrays = [getattr(x, name) for x in (curves, table) for name in names(type(x)) if name != "l_max"]
        arrays.append(result.energies_hartree([1.0], energy_unit="ev"))
        for x in arrays:
            self.assertTrue(x.flags.owndata and x.flags.c_contiguous and x.dtype == np.float64)
            self.raises(ValueError, "read-only", lambda: x.__imul__(180 / np.pi))
        self.assertRaises(AttributeError, setattr, table, "up_rad", None)
        cell = result.summary.cell_bohr
        for x in Site([0, 0, 0], 0).position, result.spheres[0].position_bohr, cell, *cell:
            self.assertIsInstance(x, tuple)

    def test_masked_entries(self):
        mask = np.arange(50) == 49
        good, metal, site = potential(), [atom(*METAL)], [Site([0, 0, 0], 0)]
        cell = np.ma.array(6.0 * np.eye(3), mask=np.eye(3) == 0)
        calls = {
            "r": lambda: potential(np.ma.array(R, mask=mask)),
            "v": lambda: potential(v=np.ma.array(V, mask=mask)),
            "density": lambda: Atom(R, np.ma.array(0 * R, mask=mask), 0, 0, length_unit="bohr"),
            "energies": lambda: phases(good, np.ma.array([50, 100], mask=[0, 1]), 0, energy_unit="ev"),
            "vacuum": lambda: two_atoms().energies_hartree(np.ma.array([1], mask=[1]), energy_unit="ev"),
            "position": lambda: Site(np.ma.array([0, 0, 0], mask=[0, 0, 1]), 0),
            "cell": lambda: crystal(metal, cell, site, length_unit="bohr", points=20),
            "cell ": lambda: crystal(metal, list(cell), site, length_unit="bohr", points=20),
        }
        for name, call in calls.items():
            with self.subTest(name):
                self.raises(ValueError, f"^{name.strip()} has masked entries", call)
        result = two_atoms()
        numbers = {
            "protons": free_atom, "protons ": configuration, "kind": lambda x: Site([0, 0, 0], x),
            "charge": lambda x: configuration(3, x), "charge ": lambda x: free_atom(3, x),
            "max_iterations": lambda x: free_atom(3, max_iterations=x), "points": lambda x: two_atoms(points=x),
            "l_max": lambda x: phases(good, [1.0], x, energy_unit="ev"), "site": result.curves,
            "site ": result.potential, "radius": lambda x: Site([0, 0, 0], 0, x),
        }
        for name, call in numbers.items():
            for x in np.ma.array(1, mask=True), np.ma.masked:
                with self.subTest(name):
                    self.raises(ValueError, f"^{name.strip()} is masked, it has no value$", lambda: call(x))
        self.assertEqual(configuration(np.ma.array(2)), [(1, 0, 2)])
        self.same(phases(good, [1.0], 2, energy_unit="ev"),
                  phases(potential(np.ma.array(R, mask=False)), np.ma.array([1.0]), 2, energy_unit="ev"))

    def test_objects_which_are_deleted(self):
        r, v = R.copy(), V.copy()
        first = potential(r, v)
        right = phases(first, [1.0], 3, energy_unit="hartree")
        r[:], v[:] = np.nan, np.nan
        del r, v
        bulk = two_atoms()
        curves, sphere, second = bulk.curves(1), bulk.spheres[1], bulk.potential(1)
        expected = values(phases(second, [1.0], 3, energy_unit="hartree"))
        del bulk
        gc.collect()
        [np.full(1000, np.nan) for _ in range(100)]
        self.same(right, phases(first, [1.0], 3, energy_unit="hartree"))
        self.assertTrue(np.array_equal(values(phases(second, [1.0], 3, energy_unit="hartree")), expected))
        self.assertEqual(curves.v_hartree[-1], sphere.step_hartree)


class Threads(Test):
    def test_eight_threads(self):
        """Equal bits, with one potential and one crystal for all threads."""
        shared, energies = potential(), np.linspace(0.5, 20, 40)
        right = values(phases(shared, energies, 8, energy_unit="hartree")), values(two_atoms())
        wrong, start = [], threading.Barrier(8)

        def work():
            start.wait()
            for _ in range(3):
                table = phases(shared, energies, 8, energy_unit="hartree")
                if not (np.array_equal(values(table), right[0]) and np.array_equal(values(two_atoms()), right[1])):
                    wrong.append(1)
            wrong.append(0)

        threads = [threading.Thread(target=work) for _ in range(8)]
        [t.start() for t in threads]
        [t.join() for t in threads]
        self.assertEqual(wrong, [0] * 8)

    def test_other_threads_run_during_a_calculation(self):
        # Python gives the lock to another thread only between two of its own instructions
        for name, call in {
            "crystal": lambda: two_atoms(points=2000),
            "phases": lambda: phases(potential(), np.linspace(0.5, 20, 1000), 8, energy_unit="hartree"),
            "free_atom": lambda: free_atom(47),
        }.items():
            times = []
            thread = threading.Thread(target=lambda: (times.append(time.perf_counter()), call(),
                                                      times.append(time.perf_counter())))
            ticks = []
            thread.start()
            while thread.is_alive():
                ticks.append(time.perf_counter())
                time.sleep(0.001)
            during = [t for t in ticks if times[0] < t < times[1]]
            longest = max(np.diff([times[0], *during, times[1]]))
            self.assertLess(longest, 0.5 * (times[1] - times[0]), name)

    def test_interrupt(self):
        """Ctrl-C has an effect after the calculation, not during it. The result is lost."""
        code = """if True:
            import signal, threading, time
            import numpy as np
            from phaseshifts_core import Potential, phases
            r = np.linspace(0.05, 2.5, 50)
            p = Potential(r, -8 / r, 2.0, charge=8, length_unit="bohr", energy_unit="hartree")
            energies = np.linspace(1, 20, 6000)  # more than half a second
            signal.signal(signal.SIGINT, signal.default_int_handler)  # a shell ignores it for programs in the background
            begin, sent, table = threading.Event(), [], None

            def send():
                begin.wait()
                time.sleep(0.2)
                sent.append(time.perf_counter())
                signal.raise_signal(signal.SIGINT)

            threading.Thread(target=send).start()
            try:
                begin.set()
                table = phases(p, energies, 8, energy_unit="hartree")
                time.sleep(60)
            except KeyboardInterrupt:
                print(time.perf_counter() - sent[0] > 0.2, table is None)
            print(phases(p, [1.0], 8, energy_unit="hartree").l_max)
        """
        run = subprocess.run([sys.executable, "-I", "-c", code], capture_output=True, text=True)
        self.assertEqual((run.stdout, run.stderr), ("True True\n8\n", ""))


class SurfaceTables(Test):
    """`Surface`. Its bytes are compared with the ones of Rust, C and WebAssembly by job-c/tests/parity.sh."""

    # the surface "column" of job-c/tests/cases.json, with fewer energies and a lower l_max, and its trial A
    A = [[0, 0, 2.54], [0, 0, 4.95], [0, 0, 6.97]]

    def surface(self, **changes):
        given = dict(a_angstrom=[[2.9, 0, 0], [0, 2.7, 0], [0, 0, -2.54]], bulk=[("Al", 13, (0, 0, 0), 1.15)],
                     overlayer=[("Al", 13, (0, 0, 2.54), 1.16), ("Ni", 28, (0, 0, 4.95), 1.1),
                                ("O", 8, (0, 0, 6.95), 0.8)],
                     repeats=3, start_ev=40, step_ev=10, count=2, vr_ev=-9, l_max=2)
        return phaseshifts_core.Surface(**{**given, **changes})

    def test_arrays_are_the_numbers_of_the_response(self):
        surface = self.surface()
        tables = surface.evaluate(np.array(self.A))
        data = tables.response
        length = int.from_bytes(data[4:8], "big")
        self.assertEqual(data[:4], b"PSR1")
        self.assertEqual(data[8:8 + length], tables.request)
        self.assertNotEqual(tables.request, surface.request)

        def floats(at, n):
            return np.frombuffer(data, ">f8", n, at)

        at = 8 + length
        self.assertEqual(floats(at, 1)[0], tables.constant_hartree)
        self.assertEqual(tables.constant_hartree, surface.constant_hartree)
        n = int.from_bytes(data[at + 8:at + 12], "big")
        np.testing.assert_array_equal(floats(at + 12, n), tables.energies_hartree)
        at += 12 + 8 * n
        self.assertEqual(len(tables.sites), int.from_bytes(data[at:at + 4], "big"))
        at += 4
        for site in tables.sites:
            np.testing.assert_array_equal(site.energies_hartree, tables.energies_hartree)
            self.assertEqual((site.l_max, site.up_rad.shape), (2, (n, 3)))
            self.assertFalse(site.up_rad.flags.writeable)
            values = floats(at + 28, 6 * n * 3).reshape(n, 3, 6)
            names = ["up_rad", "down_rad", "mean_rad", "coherence", "error_rad", "mesh_error_rad"]
            for i, name in enumerate(names):
                np.testing.assert_array_equal(getattr(site, name), values[..., i], name)
            at += 28 + 48 * n * 3
        self.assertEqual(at + 8, len(data))
        self.assertEqual((int.from_bytes(data[at:at + 4], "big"), int.from_bytes(data[at + 4:], "big")),
                         (tables.bulk_warnings, tables.slab_warnings))

    def test_deeper_gives_tables_and_shallow_stops(self):
        """The pair of the tests of the job: one crystal with 6 and with 4 repeats."""
        crystal = dict(a_angstrom=[[2.9, 0, 0], [0.9, 2.7, 0], [0.7, 0.5, -2.4]], superstructure=[[2, 1], [-1, 1]],
                       bulk=[("Al", 13, (0, 0, 0), 1.05), ("Ni", 28, (2.25, 1.6, -1.2), 1.0)],
                       overlayer=[("O", 8, (0.5, 0.3, 2.2), 0.8), ("Al2", 13, (3.0, 1.9, 2.4), 1.1)],
                       count=4, l_max=4)
        tables = self.surface(**crystal, repeats=6).evaluate([[0.5, 0.3, 2.2], [3.0, 1.9, 2.4]])
        self.assertEqual((tables.bulk_warnings, tables.slab_warnings), (0, 0))
        shallow = self.surface(**crystal, repeats=4)
        error = self.raises(phaseshifts_core.SurfaceError, "",
                            lambda: shallow.evaluate([[0.5, 0.3, 2.21], [3.0, 1.9, 2.4]]))
        self.assertEqual((error.code, error.stage, error.ids, error.core, error.forbidden),
                         ("slab_not_bulk", "slab", (), None, False))

    def test_three_repeats_of_a_small_surface_stop(self):
        """thin_slab is reported because slab_not_bulk, which comes before it, is not set here. The code follows
        from calculated values too, it is no rule for a number of repeats."""
        surface = self.surface(a_angstrom=[[2.9, 0, 0], [0, 2.7, 0], [0, 0, -2.5]],
                               bulk=[("Al", 13, (0, 0, 0), 1.1)], overlayer=[("Ni", 28, (0, 0, 2.5), 1.1)])
        error = self.raises(phaseshifts_core.SurfaceError, "fewer than two layers",
                            lambda: surface.evaluate([[0, 0, 2.6]]))
        self.assertEqual((error.code, error.stage, error.ids, error.core, error.forbidden),
                         ("thin_slab", "slab", (), None, False))

    def test_warnings_which_do_not_stop(self):
        half = 1.7677669529663687
        surface = self.surface(a_angstrom=[[2 * half, 0, 0], [0, 2 * half, 0], [0, 0, -5.0]],
                               bulk=[("A", 1, (0, 0, 0), 0.2), ("A", 1, (half, half, -2.5), 0.2)],
                               overlayer=[("T", 1, (half, half, 2.5), 0.2)], repeats=4, l_max=1)
        tables = surface.evaluate([[half, half, 2.5]])
        self.assertEqual((tables.bulk_warnings, tables.slab_warnings), (24, 16))

    def test_a_given_constant_and_a_failure(self):
        sealed = self.surface()
        self.assertEqual(self.surface(constant_hartree=sealed.constant_hartree).request, sealed.request)
        other = math.nextafter(sealed.constant_hartree, 0)
        error = self.raises(phaseshifts_core.SurfaceError, "constant", lambda: self.surface(constant_hartree=other))
        self.assertEqual((error.code, error.stage, error.ids, error.core, error.forbidden),
                         ("constant", "input", (), None, False))
        error = self.raises(phaseshifts_core.SurfaceError, "", lambda: sealed.evaluate([*self.A[:2], [0, 0, 6.0]]))
        self.assertEqual((error.code, error.stage, error.forbidden), ("overlap", "slab", True))
        self.assertIsInstance(error.core, int)
        self.assertEqual(error.ids, ("O1", "O2"))
        self.assertIsInstance(error, ValueError)

    def test_wrong_arguments(self):
        surface = self.surface()
        for kind, text, call in [
            (ValueError, "shape", lambda: surface.evaluate([0.0, 0.0, 2.5])),
            (TypeError, "positions_angstrom", lambda: surface.evaluate([[0, 0, 2.5 + 1j]])),
            (TypeError, "a_angstrom", lambda: self.surface(a_angstrom=np.eye(3) * 1j)),
            (TypeError, "radius", lambda: self.surface(bulk=[("Al", 13, (0, 0, 0), 1.1 + 1j)])),
            (ValueError, "repeats", lambda: self.surface(repeats=-1)),
            (ValueError, "l_max", lambda: self.surface(l_max=2**32 + 2)),
            (ValueError, "protons", lambda: self.surface(bulk=[("Al", -13, (0, 0, 0), 1.1)])),
        ]:
            self.raises(kind, text, call)

    def test_other_threads_run(self):
        def long():
            return self.surface(count=200, step_ev=1, l_max=8)

        surface = long()
        for name, call in {"prepare": long, "evaluate": lambda: surface.evaluate(self.A)}.items():
            times = []
            thread = threading.Thread(target=lambda: (times.append(time.perf_counter()), call(),
                                                      times.append(time.perf_counter())))
            ticks = []
            thread.start()
            while thread.is_alive():
                ticks.append(time.perf_counter())
                time.sleep(0.001)
            during = [t for t in ticks if times[0] < t < times[1]]
            longest = max(np.diff([times[0], *during, times[1]]))
            self.assertLess(longest, 0.5 * (times[1] - times[0]), name)


class Memory(Test):
    def test_many_calls(self):
        """10000 calls of all functions, also with errors and warnings, without growth."""
        r, n = mesh(20.0, 1e-3, 0.1), density(mesh(20.0, 1e-3, 0.1), (1, 2.0))
        empty = Atom(R, 0 * R, 0, 0, length_unit="bohr")

        def calls(count):
            for i in range(count):
                Atom(r, n, 1, 1, length_unit="bohr")
                if i % 100 == 0:
                    helium = free_atom(2, shells=[(1, 0, 2)], step=0.05)
                    helium.summary, helium.levels, helium.r_bohr, helium.density_per_bohr3, helium.atom()
                p = potential()
                make_continuous(phases(p, [1.0, 2.0], 2, energy_unit="hartree"))
                sites = [Site([0, 0, 0], 0, 1.0 if i % 2 else 1.6)]  # half of them overlap
                try:
                    c = crystal([empty], 3.0 * np.eye(3), sites, length_unit="bohr", points=7)
                    c.summary, c.spheres, c.warnings, c.curves(0), c.potential(0)
                    c.energies_hartree([1.0], energy_unit="ev")
                except PhaseShiftError as e:
                    assert e.code == 22 and i % 2 == 0
                with contextlib.suppress(ValueError):
                    phases(p, [[1.0]], 2, energy_unit="ev")

        def used():
            gc.collect()
            if not resource:
                return np.array([sys.getallocatedblocks(), 0])
            size = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / (1 if sys.platform == "darwin" else 1 / 1024)
            return np.array([sys.getallocatedblocks(), size])

        calls(1000)
        sizes = [used()]
        for _ in range(4):
            calls(2500)
            sizes.append(used())
        # The memory of a process also grows in single steps without a loss. A loss is in each part.
        blocks, size = np.diff(sizes, axis=0).min(axis=0)
        print(f"\n2500 rounds: at least {blocks:.0f} more objects, {size / 1e6:.2f} MB more")
        self.assertLess(blocks, 50)
        self.assertLess(size, 5e5)  # 200 bytes in each round


if __name__ == "__main__":
    unittest.main()
