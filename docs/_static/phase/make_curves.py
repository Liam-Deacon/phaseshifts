"""Regenerate the five plots and the tutorial's CLEED file beside this script.

Run with phaseshifts 1.0.1, NumPy and both corrected installations (EEASiSSS 2021).
Only the calculated numbers leave the temporary working directory.
"""

import os
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from phaseshifts import bvh, eeasisss
from phaseshifts.atorb import Atorb
from phaseshifts.bvh import crystal
from phaseshifts.conphas import Conphas

HERE = Path(__file__).resolve().parent
AL = 7.65  # conventional cubic cell, Bohr
RADIUS = 2.4
ALPHA = 0.72


def bulk(symbol, z, side, form):
    """One atom in a primitive fcc cell. Lengths in Bohr, potential in Ry."""
    Path("cluster.i").write_text(f"""fcc {symbol}
{side:8.4f}
  0.0000  0.5000  0.5000
  0.5000  0.0000  0.5000
  0.5000  0.5000  0.0000
   1
{symbol}
   1{z:8.4f}  0.0000{RADIUS:8.4f}
  0.0000  0.0000  0.0000
{form:4}
{ALPHA:8.4f}
  10
""")
    return bvh.cavpot("", 0, f"at_{symbol}.i", "cluster.i", "mufftin.d")


def plot(name, title, description, body, height=272):
    svg = f"""<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 500 {height}" width="100%" role="img"
     aria-labelledby="{name}-title {name}-desc" class="phase-plot">
<title id="{name}-title">{title}</title>
<desc id="{name}-desc">{description}</desc>
<style>
.phase-plot {{ --ink:#203650; --paper:#f6f8fb; --wave:#0067b1; --atom:#087565; --pot:#ad4517; --grid:#c4cfda }}
@media (prefers-color-scheme:dark) {{
.phase-plot {{ --ink:#e2eaf2; --paper:#142335; --wave:#77caff; --atom:#5adebb; --pot:#ffad74; --grid:#456079 }}
}}
.phase-plot text {{ font:17px sans-serif; fill:var(--ink) }}
.phase-plot path {{ fill:none; stroke-width:3; stroke-linejoin:round }}
.phase-plot .grid {{ stroke:var(--grid); stroke-width:1.3 }}
.phase-plot .dash {{ stroke-dasharray:7 5 }}
</style>
<rect width="500" height="{height}" rx="10" fill="var(--paper)"/>
{body}</svg>
"""
    (HERE / f"{name}.svg").write_text(svg, encoding="utf-8")


def label(x, y, text, anchor="middle"):
    return f'<text x="{x:.1f}" y="{y}" text-anchor="{anchor}">{text}</text>\n'


def line(x, y, color, extra=""):
    points = " ".join(f"{a:.2f},{b:.2f}" for a, b in zip(x, y))
    return f'<path stroke="var(--{color})" {extra} d="M{points}"/>\n'


def key(x, text, color, dash=False, y=26):
    return line([x, x + 32], [y - 5] * 2, color, 'class="dash"' if dash else "") + label(x + 40, y, text, "start")


def axes(xticks, yticks, x, y, caption, top=52, bottom=211):
    body = ""
    for tick in yticks:
        v = y(tick)
        body += f'<path class="grid" d="M58 {v:.2f}H470"/>\n' + label(50, round(v) + 6, f"{tick:g}", "end")
    for tick in xticks:
        u = x(tick)
        body += f'<path class="grid" d="M{u:.2f} {top}V{bottom}"/>\n' + label(u, bottom + 21, f"{tick:g}")
    return body + label(264, bottom + 48, caption)


def wave(delta):
    r = np.linspace(RADIUS, 7.2, 241)
    kr = r * np.sqrt(100 / 13.6)

    def x(s):
        return 58 + (s - RADIUS) * 412 / 4.8

    def y(u):
        return 131 - 70 * u

    body = key(58, "Free wave", "ink", True) + key(256, "With phase shift", "wave")
    body += axes([2.4, 3.6, 4.8, 6, 7.2], [-1, 0, 1], x, y, "Distance from Al nucleus (Bohr)")
    body += line(x(r), y(np.sin(kr)), "ink", 'class="dash"')
    body += line(x(r), y(np.sin(kr + delta)), "wave", f'id="shifted-wave" data-phase="{delta}"')
    plot("wave", "Aluminium s wave at 100 eV", "Reduced waves outside the sphere, normalised to unit amplitude.", body)


def atom():
    rows = Path("at_Al.i").read_text().replace("D", "E").splitlines()
    first, last, count = float(rows[3][:15]), float(rows[3][15:30]), int(rows[3][30:35])
    r = np.geomspace(first, last, count + 1)[1:]
    q = np.array(rows[4:4 + count], float)
    print("Electrons", np.dot(q, r) * np.log(last / first) / count)

    def x(s):
        return 58 + (np.log10(s) + 2) * 412 / 3

    def y(u):
        return 211 - 10 * u

    body = key(58, "Free Al atom, electrons per Bohr", "atom")
    body += axes([0.01, 0.1, 1, 10], [0, 5, 10, 15], x, y, "Radius (Bohr, logarithmic scale)")
    show = (r >= 0.01) & (r <= 10)
    body += line(x(r[show]), y(q[show]), "atom")
    for radius, height, shell in [(0.04, 87, "1s"), (0.6, 66, "2s, 2p"), (2.1, 181, "3s, 3p")]:
        body += label(x(radius), height, shell)
    plot("density", "Radial density of aluminium", "Three groups of shells. The integral over radius is 13.", body)


def potential(zero):
    """Reconstruct the unspherised cut from the same atomic tables used for the interstitial mean."""
    cell = crystal.Crystal(Path("cluster.i").read_text())
    density = crystal.read_atoms(Path("at_Al.i").read_text(), cell)[0]
    q = crystal.neutral_density(density, 13, "Al")[0]
    r = crystal.MESH
    d = AL / np.sqrt(2)
    s = np.linspace(1.75, d - 1.75, 191)
    sites = np.indices((15, 15, 15)).reshape(3, -1).T - 7
    sites = sites[sites.sum(axis=1) % 2 == 0] * AL / 2
    points = s[:, None] * np.array([0, 1, 1]) / np.sqrt(2)
    distance = np.linalg.norm(points[:, None] - sites, axis=2)

    def total(table):
        return crystal.interpolate(r, table, np.minimum(distance.ravel(), r[-1]), 4).reshape(distance.shape).sum(axis=1)

    n = total(q / (4 * np.pi * r**2))
    before = (total(crystal.atomic_potential(q, 13)) - zero) / 2 - 1.5 * ALPHA * np.cbrt(3 * n / np.pi)
    radius, values = np.loadtxt("mufftin.d", skiprows=4).T  # phsh2cav input
    left = np.linspace(s[0], RADIUS, 66)
    inside = crystal.interpolate(radius, values, left, 4) / 2
    after = np.r_[inside, 0, 0, inside[::-1]]
    print("Midpoint and inner edge (Ha)", before[len(s) // 2], inside[-1])

    def x(t):
        return 58 + (t - s[0]) * 412 / (s[-1] - s[0])

    def y(u):
        return 74 - 300 * u

    body = key(58, "Before averaging", "ink", True) + key(286, "Muffin tin", "pot")
    body += axes([1.8, 2.4, 3, 3.6], [-0.4, -0.2, 0], x, y, "Along the bond from Al (Bohr)")
    body += label(24, 51, "Ha")
    body += line(x(np.r_[left, RADIUS, d - RADIUS, d - left[::-1]]), y(after), "pot")
    body += line(x(s), y(before), "ink", 'class="dash"')
    body += label(264, 60, "Gap")
    plot("potential", "Between two nearest neighbours in Al",
         "Potential relative to the interstitial mean. Averaging leaves a flat gap with a step on each side.", body)


def inner():
    h = AL * 0.529177 / 2  # Angstrom
    energy = np.arange(20, 301, 5)

    def x(e):
        return 58 + (e - 20) * 412 / 280

    def y(v):
        return 52 - 17 * v

    body = key(58, "Touching", "pot") + key(260, "30% overlap", "pot", True)
    body += axes([20, 100, 200, 300], [-9, -6, -3, 0], x, y, "Energy above the Fermi level (eV)")
    body += label(20, 58, "eV")
    for overlap in [0, 0.3]:
        eeasisss.write_input("inputX", [(0, h, h), (h, 0, h), (h, h, 0)], [(13, [(0, 0, 0)], overlap)],
                             energies=(20, 300, 5), lmax=8, bulk=True)
        result = eeasisss.calculate("inputX", processes=1)
        print(result.program, result.radii, result.inner_potential[[0, 16, -1]])
        body += line(x(energy), y(result.inner_potential), "pot", 'class="dash"' if overlap else "")
    plot("inner", "Inner potential of aluminium, EEASiSSS 2021",
         "The potential becomes less attractive with energy. Larger spheres give a shallower potential.", body)


def phases():
    def x(e):
        return 58 + (e - 20) * 412 / 280

    def y(v):
        return 52 - 40 * v

    body = key(58, "Dirac", "wave") + key(260, "Schrödinger", "ink", True)
    body += axes([20, 100, 200, 300], [0, -1, -2, -3, -4], x, y, "Energy above the gap potential (eV)")
    body += label(19, 58, "rad")
    for symbol, z, side in [("Al", 13, AL), ("Au", 79, 7.71)]:
        Atorb.calculate_Q_density(element=symbol)
        for form, solver in [(2, bvh.phsh_rel), (0, bvh.phsh_cav)]:
            zero = bulk(symbol, z, side, form)
            data = solver("mufftin.d", "phases")[0]
            if data.corrections or zero.corrections:
                raise ValueError("Use the default corrections for these plots.")
            delta = np.unwrap(2 * data.phases[:, 0]) / 2
            energy = data.energies
            show = energy <= 300
            print(symbol, solver.__name__, zero, "s at 100 eV", np.interp(100, energy, delta))
            body += line(x(energy[show]), y(delta[show]), "wave" if form else "ink", "" if form else 'class="dash"')
            if symbol == "Al" and form:
                atom()
                wave(delta[16])
                Conphas(input_files=["phases"], output_file="Al.phs", formatting="cleed", lmax=8).calculate()
                rows = Path("Al.phs").read_text().splitlines()
                rows[0] = "57 8 neng lmax (fcc Al, phaseshifts 1.0.1, corrected phsh_rel)"
                (HERE / "Al.phs").write_text("\n".join(rows) + "\n")
            elif symbol == "Al":
                potential(zero)
    body += label(396, 110, "Al") + label(396, 160, "Au")
    plot("phases", "Continuous s phases of aluminium and gold",
         "The two curves nearly coincide for Al. For Au the Dirac phase lies above the Schrödinger phase.", body)


if __name__ == "__main__":
    with TemporaryDirectory() as folder:
        old = Path.cwd()
        try:
            os.chdir(folder)
            phases()
            inner()
        finally:
            os.chdir(old)
