"""Present the same calculation with a live kernel or a set of static results."""

from html import escape
from itertools import product
import os
import warnings

from IPython.display import HTML, display
import numpy as np

# Treat scientific warnings as failures, including in interactive callbacks.
warnings.simplefilter("error")


def chart(x, y, title, xlabel="Vacuum energy (eV)", ylabel="Phase (rad)"):
    """One curve on linear axes. Also provide every point in a labelled table."""
    x, y = np.asarray(x), np.asarray(y)
    if not np.isfinite([x, y]).all() or not np.all(np.diff(x) > 0):
        raise ValueError("Expected finite samples on an increasing grid")
    lo, hi = y.min(), y.max()
    if hi == lo:
        lo, hi = lo - 0.5, hi + 0.5
    points = " ".join(f"{88+396*(a-x[0])/(x[-1]-x[0]):.2f},{192-168*(b-lo)/(hi-lo):.2f}"
                      for a, b in zip(x, y, strict=True))
    rows = "".join(f"<tr><td>{a:.7g}</td><td>{b:.8g}</td></tr>" for a, b in zip(x, y))
    return f"""
    <figure style="margin:1em 0">
      <figcaption><strong>{escape(title)}</strong> · {escape(ylabel)}</figcaption>
      <svg viewBox="0 0 504 242" width="100%" role="img" xmlns="http://www.w3.org/2000/svg">
        <title>{escape(title)}. {escape(ylabel)} against {escape(xlabel)}.
        Minimum {y.min():.5g}, maximum {y.max():.5g}. Data below.</title>
        <desc>Line segments join the calculated samples on linear axes.</desc>
        <rect width="504" height="242" rx="10" fill="#eff7f5"/>
        <path d="M88 24H484M88 108H484M88 192H484" stroke="#a1bfb8" fill="none"/>
        <g fill="#163c41" font-family="sans-serif" font-size="17" text-anchor="end">
          <text x="79" y="30">{hi:.3g}</text><text x="79" y="114">{(hi+lo)/2:.3g}</text>
          <text x="79" y="198">{lo:.3g}</text>
          <text x="88" y="224" text-anchor="start">{x[0]:g}</text>
          <text x="286" y="224" text-anchor="middle">{escape(xlabel)}</text>
          <text x="484" y="224">{x[-1]:g}</text>
        </g>
        <polyline points="{points}" fill="none" stroke="#006d60" stroke-width="3"/>
      </svg>
      <details><summary>Read the values</summary><table><thead><tr>
      <th scope="col">{escape(xlabel)}</th><th scope="col">{escape(ylabel)}</th>
      </tr></thead><tbody>{rows}</tbody></table></details>
    </figure>"""


def explore(calculate, controls):
    """Call calculate with the selected values. Never interpolate between choices."""
    if os.environ.get("PHASESHIFTS_STATIC") == "1":
        labels = []
        for name, options in controls.items():
            items = "".join(f"<option>{escape(str(value))}</option>" for value in options)
            labels.append(f"<label>{escape(name)} <select>{items}</select></label>")
        panels = []
        for values in product(*controls.values()):
            panels.append(f'<div class="case">{calculate(*values)}</div>')
        display(HTML('<div class="explorer">' + "".join(labels)
                     + '<div aria-live="polite">' + "".join(panels) + "</div></div>"))
        return

    import ipywidgets as widgets

    inputs = [widgets.Dropdown(description=name, options=options, style={"description_width": "initial"})
              for name, options in controls.items()]
    output = widgets.HTML()

    def refresh(change=None):
        output.value = calculate(*(item.value for item in inputs))

    refresh()
    for item in inputs:
        item.observe(refresh, names="value")
    display(widgets.VBox([*inputs, output]))
