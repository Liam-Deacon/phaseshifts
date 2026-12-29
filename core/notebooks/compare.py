"""Read the recorded results of the original programs, and show tables and two curves in one picture."""

import csv
from html import escape
import json
from pathlib import Path

import numpy as np

FOLDER = Path(__file__).with_name("original_programs")
RYDBERG_EV = 13.6  # the original programs use this rounded value


def crystals(name="crystals"):
    """The input of both programs. Lengths are in units of the edge a, which is in Bohr."""
    return {item["name"]: item for item in json.loads((FOLDER / f"{name}.json").read_text())}


def recorded(name):
    """Results of the original programs: {(crystal, atom): (constant in eV, energies in eV, phases in rad)}."""
    rows = {}
    with (FOLDER / f"{name}.csv").open(newline="") as file:
        for row in csv.DictReader(file):
            rows.setdefault((row["crystal"], row["atom"]), []).append(row)
    return {key: (float(group[0]["zero_rydberg"]) * RYDBERG_EV,
                  np.array([float(row["energy_ev"]) for row in group]),
                  np.array([[float(row[f"l{l}"]) for l in range(9)] for row in group]))
            for key, group in rows.items()}


def difference(a, b):
    """The difference of two phases. A phase shift has no meaning beyond a multiple of pi."""
    d = np.asarray(a) - np.asarray(b)
    return d - np.pi * np.rint(d / np.pi)


def table(head, rows):
    """A table which can be moved sideways on a small screen."""
    top = "".join(f'<th scope="col" style="text-align:left">{escape(cell)}</th>' for cell in head)
    body = "".join("<tr>" + "".join(f'<td style="text-align:left">{escape(cell)}</td>' for cell in row) + "</tr>"
                   for row in rows)
    return (f'<div style="overflow-x:auto" tabindex="0" role="region" aria-label="{escape(head[-1])}">'
            f"<table><thead><tr>{top}</tr></thead><tbody>{body}</tbody></table></div>")


def two_curves(x, first, second, title, names, xlabel="Energy in the crystal (eV)", ylabel="Phase (rad)"):
    """A solid curve, dots for the second one, their difference below, and all points in a table."""
    x, first, second = (np.asarray(v, float) for v in (x, first, second))
    gap = first - second
    lo, hi = min(first.min(), second.min()), max(first.max(), second.max())
    lo, hi = (lo - 0.05, hi + 0.05) if hi - lo < 0.01 else (lo, hi)
    top = max(1e-4, np.abs(gap).max())
    px = 100 + 384 * (x - x[0]) / (x[-1] - x[0])
    line = " ".join(f"{a:.2f},{178 - 148 * (b - lo) / (hi - lo):.2f}" for a, b in zip(px, first))
    dots = "".join(f'<circle cx="{a:.2f}" cy="{178 - 148 * (b - lo) / (hi - lo):.2f}" r="3.4"/>'
                   for a, b in zip(px[::2], second[::2]))
    bars = "".join(f"M{a:.2f} 246V{246 - 30 * b / top:.2f}" for a, b in zip(px, gap))
    rows = "".join(f"<tr><td>{e:g}</td><td>{a:.4f}</td><td>{b:.4f}</td><td>{a - b:.4f}</td></tr>"
                   for e, a, b in zip(x, first, second))
    head = "".join(f'<th scope="col">{escape(t)}</th>' for t in (xlabel, *names, "Difference"))
    return f"""
    <figure style="margin:1em 0">
      <figcaption><strong>{escape(title)}</strong> · {escape(ylabel)}</figcaption>
      <svg viewBox="0 0 504 322" width="100%" role="img" xmlns="http://www.w3.org/2000/svg">
        <title>{escape(title)}. {escape(names[0])} and {escape(names[1])}, {escape(ylabel)} against
        {escape(xlabel)}. Largest difference {np.abs(gap).max():.4f} rad. Data below.</title>
        <rect width="504" height="322" rx="10" fill="#eff7f5"/>
        <path d="M100 30H484M100 104H484M100 178H484M100 246H484" stroke="#a1bfb8" fill="none"/>
        <path d="{bars}" stroke="#163c41" stroke-width="3" fill="none"/>
        <polyline points="{line}" fill="none" stroke="#006d60" stroke-width="3"/>
        <g fill="#eff7f5" stroke="#98420d" stroke-width="2">{dots}</g>
        <g fill="#163c41" font-family="sans-serif" font-size="20" text-anchor="end">
          <text x="92" y="37">{hi:.2f}</text><text x="92" y="111">{(hi + lo) / 2:.2f}</text>
          <text x="92" y="185">{lo:.2f}</text>
          <text x="92" y="223">{top:.2g}</text><text x="92" y="253">0</text><text x="92" y="283">−{top:.2g}</text>
          <text x="484" y="208" fill="#163c41">Difference</text>
          <text x="100" y="311" text-anchor="start">{x[0]:g}</text>
          <text x="292" y="311" text-anchor="middle">{escape(xlabel)}</text><text x="484" y="311">{x[-1]:g}</text>
        </g>
      </svg>
      <p><span style="color:#006d60">▬</span> {escape(names[0])} &nbsp; <span style="color:#98420d">○</span>
      {escape(names[1])} (every second point)</p>
      <details><summary>Read the values</summary><table><thead><tr>{head}</tr></thead>
      <tbody>{rows}</tbody></table></details>
    </figure>"""
