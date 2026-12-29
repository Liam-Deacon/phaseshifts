"""Makes the reference files in this folder.

    python make_reference.py [names]

z*.txt: screened Coulomb potential V = -Z/r exp(-r/a), a = 0.8853 Z^(-1/3), power series with 40 digits
around r = 0 and then around more and more distant points. well*.txt, barrier*.txt: constant potential, coulomb*.txt:
V = -Z/r which ends at the radius, both from closed formulas with 40 digits. polynomial*.txt:
V = v0 + v1 r + v2 r^2, power series around r = 0 with 40 digits.

Format, only numbers with white space between them:
charge, radius, speed of light, number of mesh points n, number of energies m, highest l
n radii, n values of V (Hartree), m energies (Hartree)
for each energy, for each l: phase for j = l + 1/2, phase for j = l - 1/2 (modulo pi)
"""
import os, sys
import mpmath as mp
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
EV = 27.211386
mp.mp.dps = 40


def write(name, charge, radius, c, r, v, energies, lmax, up, down):
    rows = [[charge, radius, c], [len(r), len(energies), lmax]]
    rows += [list(a[i:i + 5]) for a in (r, v, energies) for i in range(0, len(a), 5)]
    rows += [[up[i][l], down[i][l]] for i in range(len(energies)) for l in range(lmax + 1)]
    with open(os.path.join(HERE, name + '.txt'), 'w') as f:
        for row in rows:
            f.write(' '.join(repr(int(x)) if isinstance(x, int) else repr(float(x)) for x in row) + '\n')


def j(l, x): return mp.sqrt(mp.pi / (2 * x)) * mp.besselj(l + mp.mpf(1) / 2, x)
def y(l, x): return mp.sqrt(mp.pi / (2 * x)) * mp.bessely(l + mp.mpf(1) / 2, x)


def constant_potential(v0, energy, radius, l, kappa, c):
    """c = None: Schroedinger equation. Continuous P and Q at the radius, both sides are free waves:
    P = r j_l(kr), Q = s c k/(E + 2c^2) r j_l'(kr), s = -1, l' = l + 1 (kappa < 0) or s = 1, l' = l - 1."""
    energy, v0, radius = mp.mpf(float(energy)), mp.mpf(float(v0)), mp.mpf(float(radius))
    if c is None:                                                # continuous value and slope
        k, q = mp.sqrt(2 * energy), mp.sqrt(mp.mpc(2 * (energy - v0)))
        slope = lambda f, l, x: l / x * f(l, x) - f(l + 1, x)
        a, b = q * slope(j, l, q * radius) / j(l, q * radius), k
        num = b * slope(j, l, k * radius) - a * j(l, k * radius)
        den = b * slope(y, l, k * radius) - a * y(l, k * radius)
    else:
        wave = lambda e: mp.sqrt(mp.mpc(e * (2 + e / mp.mpf(c) ** 2)))
        k, q = wave(energy), wave(energy - v0)
        other = l + 1 if kappa < 0 else l - 1
        a = q / (energy - v0 + 2 * mp.mpf(c) ** 2) * j(other, q * radius) / j(l, q * radius)
        b = k / (energy + 2 * mp.mpf(c) ** 2)
        num = b * j(other, k * radius) - a * j(l, k * radius)
        den = b * y(other, k * radius) - a * y(l, k * radius)
    return mp.atan(mp.re(num / den))


def coulomb(charge, energy, radius, kappa, c):
    """Regular Dirac-Coulomb wave with the confluent hypergeometric function (M. E. Rose,
    Relativistic Electron Theory, 1961), matched to free waves at the radius."""
    alpha, w = 1 / mp.mpf(c), 1 + mp.mpf(float(energy)) / mp.mpf(c) ** 2         # unit of w: m c^2
    p = mp.sqrt(w * w - 1)
    eta, gamma = alpha * charge * w / p, mp.sqrt(kappa ** 2 - (alpha * charge) ** 2)
    phase = mp.sqrt(-(kappa - 1j * eta / w) / (gamma + 1j * eta))
    def solution(r):
        x = p * r / alpha
        z = phase * mp.exp(-1j * x) * (gamma + 1j * eta) * mp.hyp1f1(gamma + 1 + 1j * eta, 2 * gamma + 1, 2j * x)
        return (2 * x) ** gamma * mp.sqrt(w + 1) * mp.re(z), -(2 * x) ** gamma * mp.sqrt(w - 1) * mp.im(z)
    radius, energy, c = mp.mpf(radius), mp.mpf(float(energy)), mp.mpf(c)
    big, small = solution(radius)
    inside = energy + charge / radius                            # check both Dirac equations
    for i, right in ((0, -kappa / radius * big + (inside + 2 * c ** 2) / c * small),
                     (1, kappa / radius * small - inside / c * big)):
        assert abs(mp.diff(lambda r: solution(r)[i], radius) / right - 1) < 1e-12
    k = mp.sqrt(energy * (2 + energy / c ** 2)); l = kappa if kappa > 0 else -kappa - 1
    b = mp.sign(kappa) * c * k / (energy + 2 * c ** 2); other = l - 1 if kappa > 0 else l + 1
    match = lambda f: b * f(other, k * radius) * big - f(l, k * radius) * small
    return mp.atan(match(j) / match(y))


def coulombs():
    lmax, radius, c = 8, 2.0, 137.035999177
    r = np.exp(np.linspace(-8, 0.8, 120)); energies = np.array([0.5, 1.7, 5.0, 11.0, 23.0])
    near_c = 100.00000000000001                                  # gamma = 1.7e-8 for kappa = -1 and 1
    for name, charge, c in (('coulomb_z29', 29, c), ('coulomb_z79', 79, c), ('coulomb_positron', -47, c),
                            ('coulomb_limit', 100, near_c)):
        up = [[coulomb(charge, e, radius, -l - 1, c) for l in range(lmax + 1)] for e in energies]
        down = [[coulomb(charge, e, radius, l or -1, c) for l in range(lmax + 1)] for e in energies]
        write(name, charge, radius, c, r, -charge / r, energies, lmax, up, down)


def polynomial(v, energy, radius, kappa, c):
    """P = r^|kappa| sum p[n] r^n and the same for Q, for a potential which is finite at r = 0."""
    c, radius, energy, g = mp.mpf(c), mp.mpf(radius), mp.mpf(float(energy)), abs(kappa)
    p, q = [mp.mpf(kappa < 0)], [mp.mpf(kappa > 0)]
    w = [energy - v[0]] + [-mp.mpf(x) for x in v[1:]]
    for n in range(1, 200):
        w_q, w_p = (sum(w[i] * x[n - 1 - i] for i in range(min(len(w), n))) for x in (q, p))
        p, q = (p + [(2 * c * q[-1] + w_q / c) / (g + n + kappa)], q + [-w_p / c / (g + n - kappa)])
    big, small = (sum(x * radius ** n for n, x in enumerate(y)) for y in (p, q))
    k = mp.sqrt(energy * (2 + energy / c ** 2)); l = kappa if kappa > 0 else -kappa - 1
    b = mp.sign(kappa) * c * k / (energy + 2 * c ** 2); other = l - 1 if kappa > 0 else l + 1
    match = lambda f: b * f(other, k * radius) * big - f(l, k * radius) * small
    return mp.atan(match(j) / match(y))


def polynomials():
    lmax, c, energies = 5, 137.035999177, np.array([0.3, 1.0, 4.0, 9.0])
    for name, v, r in (('polynomial_even', (1, 0, 4), np.arange(1, 9) / 8), ('polynomial', (-3, 1.5, -0.5), np.arange(1, 8) / 4)):
        up = [[polynomial(v, e, r[-1], -l - 1, c) for l in range(lmax + 1)] for e in energies]
        down = [[polynomial(v, e, r[-1], l or -1, c) for l in range(lmax + 1)] for e in energies]
        write(name, 0, r[-1], c, r, v[0] + v[1] * r + v[2] * r * r, energies, lmax, up, down)


def series(first, step, factor):
    """Sums of p[n] step^n and q[n] step^n until 10 terms change nothing. `step` gives the next p and q."""
    (p, q), power, big, small, quiet = ([x] for x in first), mp.mpf(1), first[0], first[1], 0
    while quiet < 10:
        for x, new in zip((p, q), step(p, q)):
            x.append(new)
        power *= factor
        big, small = big + p[-1] * power, small + q[-1] * power
        quiet = quiet + 1 if (abs(p[-1]) + abs(q[-1])) * power < 1e-38 * (abs(big) + abs(small)) else 0
    return big, small


def screened(charge, energy, radius, kappa, c):
    """P' = -kappa/r P + (E - V + 2c^2)/c Q and Q' = kappa/r Q - (E - V)/c P. Around 0 with the factor
    r^gamma up to a/10, then around each r0 up to 1.5 r0 (the next singular point is r = 0)."""
    c, radius, energy = mp.mpf(c), mp.mpf(radius), mp.mpf(float(energy))
    b, gamma, a = charge / c, mp.sqrt(kappa ** 2 - (charge / c) ** 2), mp.mpf(8853) / 10000 / mp.cbrt(charge)
    def coefficients(r0):                                        # of r (E - V)/c in powers of r - r0
        w = [charge * mp.exp(-r0 / a) / c]
        for k in range(1, 60):
            w.append(-w[-1] / a / k)
        w[0] += energy * r0 / c; w[1] += energy / c
        return w
    total = lambda w, x, n: mp.fsum(w[k] * x[n - k] for k in range(min(len(w), n + 1)))
    w = coefficients(mp.mpf(0))
    def around_0(p, q):
        n = len(p)
        first, second = 2 * c * q[-1] + total(w, q + [0], n), -total(w, p + [0], n)
        det = n * (n + 2 * gamma)
        return ((gamma + n - kappa) * first + b * second) / det, ((gamma + n + kappa) * second - b * first) / det
    r = a / 10
    big, small = series((kappa - gamma, b) if kappa < 0 else (b, gamma + kappa), around_0, r)
    while r < radius:
        w, h = coefficients(r), min(r / 2, radius - r)
        def around_r(p, q):
            n = len(p) - 1
            first = total(w, q, n) + 2 * c * (r * q[n] + (q[n - 1] if n else 0)) - (kappa + n) * p[n]
            second = -total(w, p, n) + (kappa - n) * q[n]
            return first / r / (n + 1), second / r / (n + 1)
        big, small = series((big, small), around_r, h)
        r += h
    k = mp.sqrt(energy * (2 + energy / c ** 2)); l = kappa if kappa > 0 else -kappa - 1
    outside = mp.sign(kappa) * c * k / (energy + 2 * c ** 2); other = l - 1 if kappa > 0 else l + 1
    match = lambda f: outside * f(other, k * radius) * big - f(l, k * radius) * small
    return mp.atan(match(j) / match(y))


def screened_coulomb(charge):
    """The mesh is an own choice: logarithmic from 1e-5 Bohr with steps of 0.02."""
    lmax, radius, c, energies = 12, 2.5, 137.035999177, np.linspace(20, 600, 30) / EV
    r = 1e-5 * np.exp(0.02 * np.arange(624))
    v = -charge / r * np.exp(-r / (0.8853 * charge ** (-1 / 3)))
    up = [[screened(charge, e, radius, -l - 1, c) for l in range(lmax + 1)] for e in energies]
    down = [[screened(charge, e, radius, l or -1, c) for l in range(lmax + 1)] for e in energies]
    write('z%d' % charge, charge, radius, c, r, v, energies, lmax, up, down)


def constant_potentials():
    lmax, radius = 12, 2.3
    r = np.concatenate([0.001 * 1.1 ** np.arange(60), np.linspace(0.4, 2.4, 21)])
    energies = np.array([0.05, 0.4, 0.9, 2.0, 3.7, 7.5, 15.0, 22.0])
    for name, v0, c in (('well', -0.75, None), ('barrier', 1.5, None),
                        ('well_relativistic', -20.0, 137.035999177), ('barrier_relativistic', 1.5, 20.0),
                        ('well_very_relativistic', -20.0, 10.0)):
        up = [[constant_potential(v0, e, radius, l, -l - 1, c) for l in range(lmax + 1)] for e in energies]
        down = [[constant_potential(v0, e, radius, l, l or -1, c) for l in range(lmax + 1)] for e in energies]
        write(name, 0, radius, c or 1e9, r, np.full(len(r), v0), energies, lmax, up, down)


if __name__ == '__main__':
    names = sys.argv[1:] or ['constant', 'coulomb', 'polynomial', '8', '29', '79']
    for name in names:
        others = {'constant': constant_potentials, 'coulomb': coulombs, 'polynomial': polynomials}
        others[name]() if name in others else screened_coulomb(int(name))
