"""A small independent calculation of phase shifts, to check the results of other programs.

It solves the radial Dirac equation for a given potential with fourth order Runge-Kutta steps in ln r and compares the
solution at the end of the sphere with spherical Bessel functions. It is written for the notebooks from the equations
in the text books and has nothing in common with the programs which it checks. Only NumPy is needed.

Units: radius in Bohr, energies and potentials in Rydberg. The potential is given as r V(r), at the radii
exp(start + step * i).
"""

import numpy as np

LIGHT = 137.035999  # speed of light in atomic units


def bessel(lmax, x):
    """Spherical Bessel functions j and y for l = 0 to lmax + 1, one line for each l."""
    x = np.atleast_1d(np.asarray(x, float))
    top = lmax + 30 + int(x.max())
    j = np.zeros((top + 2, len(x)))
    j[top] = 1e-30
    for l in range(top, 0, -1):  # downwards, upwards is not stable for small x
        j[l - 1] = (2 * l + 1) / x * j[l] - j[l + 1]
        j[:, np.abs(j[l - 1]) > 1e200] *= 1e-200
    j0 = np.sin(x) / x
    j1 = j0 / x - np.cos(x) / x
    j = j * np.where(np.abs(j0) > np.abs(j1), j0 / j[0], j1 / j[1])
    y = np.zeros((lmax + 2, len(x)))
    y[0] = -np.cos(x) / x
    y[1] = y[0] / x - np.sin(x) / x
    for l in range(1, lmax + 1):
        y[l + 1] = (2 * l + 1) / x * y[l] - y[l - 1]
    return j[: lmax + 2], y


def match(slope, k, radius, l):
    """The phase for a solution with (dR/dr) / R = slope at the radius. slope[i, m] belongs to k[i] and l[m]."""
    j, y = bessel(max(l), k * radius)
    dj = k * (np.arange(len(j) - 1)[:, None] * j[:-1] / (k * radius) - j[1:])
    dy = k * (np.arange(len(y) - 1)[:, None] * y[:-1] / (k * radius) - y[1:])
    above, below = dj[l].T - slope * j[l].T, dy[l].T - slope * y[l].T
    return np.arctan(above / below)


def interpolate(start, step, values, x):
    """Cubic interpolation in a table with equal steps."""
    s = (x - start) / step
    i = np.clip(np.floor(s).astype(int), 1, len(values) - 3)
    t = s - i
    return (
        -t * (t - 1) * (t - 2) / 6 * values[i - 1]
        + (t + 1) * (t - 1) * (t - 2) / 2 * values[i]
        - (t + 1) * t * (t - 2) / 2 * values[i + 1]
        + (t + 1) * t * (t - 1) / 6 * values[i + 2]
    )


def spin_phases(start, step, rv, radius, energy, lmax, light=LIGHT, outside="exact", parts=4):
    """Phases for j = l + 1/2 and for j = l - 1/2, one line for each energy, l = 0 to lmax.

    light: a very large value gives the result without relativity
    outside: "exact", or "simple" for the wave number sqrt(E) outside of the sphere, as many LEED programs have it
    parts: number of steps for each interval of the table
    """
    e = np.atleast_1d(np.asarray(energy, float))[:, None] / 2  # Hartree
    kappa = np.array([-l - 1 for l in range(lmax + 1)] + list(range(1, lmax + 1)), float)[None, :]
    l = np.where(kappa > 0, kappa, -kappa - 1).astype(int)[0]
    count = int(np.ceil((np.log(radius) - start) / step)) * parts
    h = (np.log(radius) - start) / count
    x = start + h / 2 * np.arange(2 * count + 1)
    r, w = np.exp(x), interpolate(start, step, np.asarray(rv, float) / 2, x)

    # Start near the nucleus with the known form of the solution for a charge, or for a free electron.
    p = np.ones((len(e), kappa.shape[1]))
    charge = -w[0]
    if charge > 1e-6:
        q = light * (np.sqrt(kappa**2 - (charge / light) ** 2) + kappa) / charge * p
    else:
        q = np.where(kappa > 0, (2 * l + 1) / (2 * light * r[0]), -e * r[0] / (light * (2 * l + 3))) * p

    def change(i, p, q):
        kinetic = r[i] * e - w[i]
        return -kappa * p + (kinetic / light + 2 * light * r[i]) * q, kappa * q - kinetic / light * p

    for i in range(0, 2 * count, 2):
        p1, q1 = change(i, p, q)
        p2, q2 = change(i + 1, p + h / 2 * p1, q + h / 2 * q1)
        p3, q3 = change(i + 1, p + h / 2 * p2, q + h / 2 * q2)
        p4, q4 = change(i + 2, p + h * p3, q + h * q3)
        p = p + h / 6 * (p1 + 2 * p2 + 2 * p3 + p4)
        q = q + h / 6 * (q1 + 2 * q2 + 2 * q3 + q4)
        size = np.abs(p) + np.abs(q)
        p, q = p / size, q / size

    slope = -kappa / radius + (e / light + 2 * light) * q / p - 1 / radius
    k = np.sqrt(2 * e * (1 + e / (2 * light**2) * (outside == "exact")))[:, 0]
    phase = match(slope, k, radius, l)
    return phase[:, : lmax + 1], np.hstack([phase[:, :1], phase[:, lmax + 1 :]])


def spin_mean(up, down):
    """Mean of both spins with the weights l + 1 and l. Before that the phases are moved to the same branch."""
    l = np.arange(up.shape[1])
    down = up + (down - up + np.pi / 2) % np.pi - np.pi / 2
    mean = ((l + 1) * up + l * down) / (2 * l + 1)
    return (mean + np.pi / 2) % np.pi - np.pi / 2


def square_well(potential, radius, energy, lmax):
    """The known phases of a constant potential inside of a sphere, without relativity. Energies above the potential."""
    energy = np.atleast_1d(np.asarray(energy, float))
    l, k = np.arange(lmax + 1), np.sqrt(energy - potential)
    j, _ = bessel(lmax, k * radius)
    slope = k * (l[:, None] * j[:-1] / (k * radius) - j[1:]) / j[:-1]
    return match(slope.T, np.sqrt(energy), radius, l)
