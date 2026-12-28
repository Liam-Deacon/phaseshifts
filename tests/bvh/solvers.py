"""
Independent answers for the tests: phase shifts and crystal potentials without the programs of Barbieri and Van Hove.

The radial equations are integrated with the Runge-Kutta method of fourth order on a logarithmic mesh, in Rydberg
units: r in Bohr radii, energies and potentials in Rydberg.
"""

import math

import numpy as np

RYDBERG = 13.605  # eV, as in the programs
LIGHT = 274.0744  # speed of light in Rydberg units, 2 / alpha with alpha = 1 / 137.0372


def bessel(l, x):
    """Return the spherical Bessel functions j_l, n_l and their derivatives."""
    # downwards for j, upwards for n
    start = int(l + np.max(x) + 30)
    values = [np.zeros_like(x), np.full_like(x, 1e-250)]
    for k in range(start, 0, -1):
        values.append((2 * k + 1) / x * values[-1] - values[-2])
        scale = np.where(abs(values[-1]) > 1e100, 1e-100, 1.0)
        values = [value * scale for value in values]
    values = values[::-1]
    j = np.array(values[: l + 2]) * (np.sin(x) / x / values[0])
    n = [-np.cos(x) / x, -np.cos(x) / x**2 - np.sin(x) / x]
    for k in range(1, l + 1):
        n.append((2 * k + 1) / x * n[-1] - n[-2])
    return j[l], n[l], l / x * j[l] - j[l + 1], l / x * n[l] - n[l + 1]


def _integrate(derivative, start, first, radius, steps):
    x, end = np.log(first), np.log(radius)
    h = (end - x) / steps
    y = np.array(start, dtype=float)
    for _ in range(steps):
        a = h * derivative(x, y)
        b = h * derivative(x + h / 2, y + a / 2)
        c = h * derivative(x + h / 2, y + b / 2)
        d = h * derivative(x + h, y + c)
        y = y + (a + 2 * b + 2 * c + d) / 6
        x += h
        y = y / np.abs(y).max(axis=0)
    return y


def schroedinger(potential, charge, radius, energies, l, steps=6000):
    """Return the phase shifts for energies in Rydberg. ``potential`` is a function of r, charge the nuclear charge."""
    energies = np.asarray(energies, dtype=float)
    first = 1e-5

    def derivative(x, y):
        r = np.exp(x)
        # u = r^(l+1) y0, y1 = d y0 / dx
        return np.array([y[1], -(2 * l + 1) * y[1] + r * r * (potential(r) - energies) * y[0]])

    one = np.ones_like(energies)
    y = _integrate(derivative, [one, -charge / (l + 1) * first * one], first, radius, steps)
    ratio = (y[1] / y[0] + l) / radius  # R' / R with R = u / r
    k = np.sqrt(energies)
    j, n, dj, dn = bessel(l, k * radius)
    return np.arctan((k * dj - ratio * j) / (k * dn - ratio * n))


def dirac(potential, charge, radius, energies, kappa, steps=6000, simple=False):
    """
    Return the phase shifts of the Dirac equation. kappa = l for j = l - 1/2, and -l - 1 for j = l + 1/2.

    With ``simple`` the wave number outside of the sphere is that of an electron without relativity, as in phsh2rel and
    in many LEED programs. This changes a phase by up to 0.002 rad at 300 eV.
    """
    energies = np.asarray(energies, dtype=float)
    first = 1e-7
    zeta = 2 * charge / LIGHT
    gamma = np.sqrt(kappa**2 - zeta**2)

    def derivative(x, y):
        r = np.exp(x)
        e = energies - potential(r)
        return np.array(
            [
                -(kappa + gamma) * y[0] + r * (e / LIGHT + LIGHT) * y[1],
                (kappa - gamma) * y[1] - r * e / LIGHT * y[0],
            ]
        )

    one = np.ones_like(energies)
    y = _integrate(derivative, [one, (kappa + gamma) / zeta * one], first, radius, steps)
    k = np.sqrt(energies + (0 if simple else (energies / LIGHT) ** 2))
    l = kappa if kappa > 0 else -kappa - 1
    other = l - 1 if kappa > 0 else l + 1
    factor = k / (energies / LIGHT + LIGHT) * (1 if kappa > 0 else -1)
    j, n = bessel(l, k * radius)[:2]
    jo, no = bessel(other, k * radius)[:2]
    ratio = y[1] / y[0]
    if simple:  # with the derivative of the large part, because the small part has the exact wave number
        slope = -kappa / radius + ((energies - potential(radius)) / LIGHT + LIGHT) * ratio - 1 / radius
        j, n, dj, dn = bessel(l, k * radius)
        return np.arctan((k * dj - slope * j) / (k * dn - slope * n))
    return np.arctan((factor * jo - ratio * j) / (factor * no - ratio * n))


class Crystal:
    """
    A crystal with an exact potential.

    Each atom type is a list of shells [(electrons, k)] with the density ``electrons k^3 / (8 pi) exp(-k r)``. The
    potential of a shell with its part of the nucleus is -2 electrons exp(-k r) (1 / r + k / 2).
    """

    def __init__(self, cell, sites, types, shells, radii, alpha=0.7):
        self.cell, self.sites = np.array(cell, dtype=float), np.array(sites, dtype=float)
        self.types, self.shells, self.radii, self.alpha = np.array(types), shells, radii, alpha
        self.charges = [sum(n for n, _ in shell) for shell in shells]

    def _distances(self, points, kind, reach):
        """Return the distances of the atoms of a type from the points, the atoms are the columns."""
        planes = 1 / np.linalg.norm(np.linalg.inv(self.cell), axis=0)
        sites = self.sites[self.types == kind]
        parts = np.dot(points[:, None] - sites[None], np.linalg.inv(self.cell)).reshape(-1, 3)
        low, high = np.floor(parts.min(axis=0) - reach / planes), np.ceil(parts.max(axis=0) + reach / planes)
        steps = [np.arange(a, b + 1) for a, b in zip(low, high)]
        lattice = np.dot(np.stack(np.meshgrid(*steps, indexing="ij"), axis=-1).reshape(-1, 3), self.cell)
        atoms = (lattice[:, None] + sites[None]).reshape(-1, 3)
        middle = points.mean(axis=0)
        size = np.linalg.norm(points - middle, axis=1).max()
        atoms = atoms[np.linalg.norm(atoms - middle, axis=1) < reach + size]
        return np.linalg.norm(points[:, None] - atoms[None], axis=2)

    def _exchange(self, density):
        return -6 * self.alpha * (3 * density / (8 * np.pi)) ** (1 / 3.0)

    def around(self, atom, radii):
        """
        Return the mean potential on spheres around an atom, without muffin-tin zero.

        The mean of e^(-k R) / R over a sphere with the radius r around another point in the distance d is
        e^(-k d) / d sinh(k r) / (k r), and the derivative with k gives that of e^(-k R).
        """
        r = np.asarray(radii, dtype=float)[:, None]
        hartree, density = np.zeros(len(r)), np.zeros(len(r))
        for kind, shells in enumerate(self.shells):
            for electrons, k in shells:
                d = self._distances(self.sites[atom][None], kind, 25 / k)
                d = d[d > 1e-9][None, :]
                yukawa = np.exp(-k * d) / d * np.sinh(k * r) / (k * r)
                exponential = (yukawa * (d + 1 / k - r / np.tanh(k * r))).sum(axis=1)
                yukawa = yukawa.sum(axis=1)
                if kind == self.types[atom]:
                    yukawa += np.exp(-k * r[:, 0]) / r[:, 0]
                    exponential += np.exp(-k * r[:, 0])
                hartree -= 2 * electrons * (yukawa + k / 2 * exponential)
                density += electrons * k**3 / (8 * np.pi) * exponential
        return hartree + self._exchange(density)

    def zero(self, count=60000):
        """Return the mean potential between the spheres from regular points (multiples of three irrational numbers)."""
        numbers = np.arange(1, count + 1)[:, None] * np.array([0.8191725134, 0.6710436067, 0.5497004779])
        values = []
        for part in np.array_split(np.dot(numbers % 1, self.cell), max(1, count // 2000)):
            free = np.ones(len(part), dtype=bool)
            hartree, density = np.zeros(len(part)), np.zeros(len(part))
            for kind, shells in enumerate(self.shells):
                d = self._distances(part, kind, 25 / min(k for _, k in shells))
                free &= (d > self.radii[kind]).all(axis=1)
                for electrons, k in shells:
                    part_exponential = np.exp(-k * d)
                    hartree -= 2 * electrons * (part_exponential * (1 / d + k / 2)).sum(axis=1)
                    density += electrons * k**3 / (8 * np.pi) * part_exponential.sum(axis=1)
            values.append((hartree + self._exchange(density))[free])
        return np.concatenate(values).mean()

    def write(self, folder, form=0, nh=10, points=1000, last=60.0, valences=None, factor=1.0):
        """Write the two input files of phsh1 and return their paths. The densities have a mesh like that of phsh0."""
        atomic = []
        for kind, (shells, charge) in enumerate(zip(self.shells, self.charges)):
            first = 1e-4
            r = first * (last / first) ** (np.arange(1, points + 1) / float(points))
            values = sum(n * k**3 / 2 * r**2 * np.exp(-k * r) for n, k in shells) * factor
            atomic += ["RELA", "type %i (phsh0 with open-shells)" % kind, "   0"]  # exact, so nothing is missing
            atomic += ["%15.8E%15.8E%5i%5.2f" % (first, last, points, charge)]
            atomic += ["%15.10f" % value for value in values]
        lines = ["test", "%8.4f" % 1] + ["%8.4f%8.4f%8.4f" % tuple(row) for row in self.cell]
        lines.append("%4i" % len(self.shells))
        for kind, charge in enumerate(self.charges):
            sites = self.sites[self.types == kind]
            valence = valences[kind] if valences else 0
            lines += ["type %i" % kind, "%4i%8.4f%8.4f%8.4f" % (len(sites), charge, valence, self.radii[kind])]
            lines += ["%8.4f%8.4f%8.4f" % tuple(site) for site in sites]
        lines += ["%4i" % form, "%8.4f" % self.alpha, "%4i" % nh]
        names = [str(folder / "atomic.i"), str(folder / "cluster.i")]
        for name, text in zip(names, (atomic, lines)):
            with open(name, "w") as handle:
                handle.write("\n".join(text) + "\n")
        return names


def _other_charges(cell, sites, charges, atom):
    """Return the sum of charge / distance over all other atoms of a neutral crystal (Ewald's method)."""
    cell, sites = np.array(cell, dtype=float), np.array(sites, dtype=float)
    volume = abs(np.linalg.det(cell))
    width = np.sqrt(np.pi) / volume ** (1 / 3.0)
    planes = 1 / np.linalg.norm(np.linalg.inv(cell), axis=0)
    total = -2 * width / np.sqrt(np.pi) * charges[atom]
    parts = np.dot(sites[atom] - sites, np.linalg.inv(cell))
    for part, charge in zip(parts - np.floor(parts), charges):
        steps = [np.arange(-n - 1, n + 1) for n in np.ceil(6 / width / planes)]
        grid = np.stack(np.meshgrid(*steps, indexing="ij"), axis=-1).reshape(-1, 3)
        d = np.linalg.norm(np.dot(grid + part, cell), axis=1)
        d = d[(d > 1e-9) & (d < 6 / width)]
        total += charge * sum(math.erfc(width * x) / x for x in d)
        steps = [np.arange(-n, n + 1) for n in np.ceil(12 * width / (2 * np.pi) * np.linalg.norm(cell, axis=1))]
        grid = np.stack(np.meshgrid(*steps, indexing="ij"), axis=-1).reshape(-1, 3)
        square = (np.dot(2 * np.pi * grid, np.linalg.inv(cell).T) ** 2).sum(axis=1)
        keep = (square > 1e-9) & (square < (12 * width) ** 2)
        waves = np.exp(-square[keep] / 4 / width**2) / square[keep] * np.cos(2 * np.pi * np.dot(grid[keep], part))
        total += charge * 4 * np.pi / volume * waves.sum()
    return total


def madelung(crystal, valences, atom, radii):
    """
    Return the potential in Rydberg of the lattice of point charges, as mean on spheres around an atom.

    A valence is a number of additional electrons. The zero is the mean between the spheres. The mean over the whole
    cell is zero in Ewald's method, so the mean between the spheres follows from the integrals over the spheres. No
    other charge is in a sphere.
    """
    charges = [valences[kind] for kind in crystal.types]
    others = [_other_charges(crystal.cell, crystal.sites, charges, k) for k in range(len(charges))]
    volume = abs(np.linalg.det(crystal.cell))
    inside = 0.0
    for charge, other, kind in zip(charges, others, crystal.types):
        radius = crystal.radii[kind]
        volume -= 4 / 3.0 * np.pi * radius**3
        inside += 2 * np.pi * radius**2 * charge + 4 / 3.0 * np.pi * radius**3 * other
    return 2 * (charges[atom] / np.asarray(radii, dtype=float) + others[atom] + inside / volume)


def spin_mean(potential, charge, radius, energies, highest, steps=6000, simple=False):
    """Return the means of both spins of the Dirac equation, one column for each l. They are known modulo pi."""
    columns = [dirac(potential, charge, radius, energies, -1, steps, simple)]
    for l in range(1, highest + 1):
        up = dirac(potential, charge, radius, energies, -l - 1, steps, simple)
        down = dirac(potential, charge, radius, energies, l, steps, simple)
        down = down - np.pi * np.round((down - up) / np.pi)
        columns.append(((l + 1) * up + l * down) / (2 * l + 1))
    return np.array(columns).T


def difference(one, other):
    """Return the largest difference of phases, which are known modulo pi."""
    change = np.asarray(one) - other
    return np.abs(change - np.pi * np.round(change / np.pi)).max()


def write_potential(path, form, charge, radius, potential, energies=(20.0, 5.0, 300.0), highest=7):
    """
    Write a potential in Rydberg (a function of r) for phsh_cav (0), phsh_wil (1) or phsh_rel (2).

    ``energies`` are the first one, the step and the last one in eV, for phsh_rel. The numbers have as many
    digits as those of phsh1.
    """
    if form == 2:
        r = 60 * np.exp(0.03125 * np.arange(-420, 1))
        r = r[: int(np.sum(r < radius - 1e-6)) + 1]  # the last point is the first one which is not below the radius
        lines = ["test", "%12.4f%12.4f%12.4f    %3i    %12.4f" % (tuple(energies) + (highest, 0))]
        lines.append("%4i%10.6f%4i" % (charge, radius, len(r)))
        values = ["%14.7E" % (x * potential(x)) for x in r]
        lines += ["".join(values[k : k + 5]) for k in range(0, len(values), 5)]
    else:
        r = np.exp(-8.8 + 0.05 * np.arange(250))
        r = r[r < 1.06 * radius]
        if form == 0:
            lines = ["   1", "test", "%8.4f%8.4f%8.4f" % (charge, radius, 0), "%4i" % len(r)]
            lines += ["%14.4E%14.4E" % (x, potential(x)) for x in r]
        else:
            lines = [" &NL2 NRR=1 &END", " &NL16 Z=%7.4f,RT=%7.4f &END" % (charge, radius)]
            lines += ["%14.4E%14.4E" % (x, x * potential(x)) for x in r] + ["%14.5E" % -1]
    with open(str(path), "w") as handle:
        handle.write("\n".join(lines) + "\n")
    return str(path), r
