"""Run python docs/figures.py from the root to redraw the lesson figures."""
from html import escape
from math import pi
from pathlib import Path

import numpy as np

from physics import A, R, copper, phases, resonance, run

OUT = Path(__file__).parent / "notebooks" / "figures"
STYLE = """<style>
.diagram {--ink:#173a41;--paper:#f2f8f7;--grid:#b6cdcc;--wave:#12649c;--atom:#087360;--potential:#b04413;--other:#81439b}
@media(prefers-color-scheme:dark){.diagram {--ink:#edf7f6;--paper:#162c34;--grid:#49636b;--wave:#7cc8ff;--atom:#76dec6;--potential:#ffab7b;--other:#e7a4ff}}
.diagram text {font:18px sans-serif;fill:var(--ink)}
.diagram .strong {font-weight:bold}
</style>"""


def save(name, title, desc, content, height=272):
    data = f"""<svg xmlns="http://www.w3.org/2000/svg" class="diagram" viewBox="0 0 520 {height}" role="img">
<title>{escape(title)}</title><desc>{escape(desc)}</desc>
{STYLE}
<rect width="520" height="{height}" rx="14" fill="var(--paper)"/>
{content}
</svg>
"""
    assert len(data.encode()) < 25000
    (OUT / (name + ".svg")).write_text(data)


def label(x, y, text, anchor="start", bold=False):
    return f'<text x="{x}" y="{y}" text-anchor="{anchor}" class="{"strong" if bold else ""}">{escape(text)}</text>\n'


def path(d, colour="grid", dash="", width=2, extra=""):
    return (f'<path fill="none" stroke="var(--{colour})" stroke-width="{width}" '
            f'stroke-dasharray="{dash or "none"}" d="{d}" {extra}/>\n')


def line(x, y, colour, dash="", extra=""):
    return path("M"+" ".join(f"{u:.2f},{v:.2f}" for u, v in zip(x, y)), colour, dash, 3, extra)


def graph(name, title, desc, xlabel, x, series, ymin=None, ymax=None, marks=""):
    """Keep the key above the axes, even on narrow screens."""
    lo = min(y.min() for _, y, *_ in series) if ymin is None else ymin
    hi = max(y.max() for _, y, *_ in series) if ymax is None else ymax
    px = 82+410*(x-x[0])/(x[-1]-x[0])
    body = label(18, 26, title, bold=True)
    for y in (lo, (lo+hi)/2, hi):
        row = round(219-141*(y-lo)/(hi-lo))
        body += path(f"M82 {row}H492", width=1) + label(73, row+6, f"{y:.3g}", "end")
    body += label(82, 254, f"{x[0]:.3g}") + label(287, 254, xlabel, "middle")
    body += label(492, 254, f"{x[-1]:.3g}", "end") + marks
    for i, (key, y, colour, dash) in enumerate(series):
        start = 18+i*(500//len(series))
        body += path(f"M{start} 50h34", colour, dash, 3)+label(start+41, 56, key)
        body += line(px, 219-141*(y-lo)/(hi-lo), colour, dash)
    save(name, title, desc, body)


def wave(k, delta):
    x = np.linspace(R, R+5, 201)
    xx = np.linspace(30, 490, len(x))
    body = label(20, 28, "Copper · s wave outside the sphere", bold=True)
    for i, (key, phase, colour, dash) in enumerate([("Free wave", 0, "ink", "7 6"), ("With copper", delta, "wave", "")]):
        left = 20+i*235
        body += path(f"M{left} 54h36", colour, dash, 3)+label(left+45, 60, key)
        extra = f'data-k="{k}" data-r="{R}" data-phase="{delta}"' if i else ""
        body += line(xx, 149-60*np.sin(k*x+phase), colour, dash, extra)
    body += path("M30 149H490M30 80V218", width=1)+label(25, 248, "R")
    body += label(260, 248, "Radius (Bohr)", "middle")+label(490, 248, "R + 5", "end")
    save("wave", "The s wave at 100 eV", "On the reported branch the copper crest is 0.489 Bohr to the left. The phase is defined modulo pi. Both have unit amplitude.", body)


def inside(r, regular, k):
    # Keep the same normalisation as the exterior wave. Concentrate
    # samples near the nucleus so the first zero remains visible.
    x = R*np.linspace(0, 1, 401)**2
    graph("inside", "Inside copper · radial s wave at 100 eV",
          "The solid copper wave crosses zero four times before the boundary. The dashed free wave crosses twice. The horizontal axis shows the square root of radius in Bohr.",
          "√(radius / Bohr)", np.sqrt(x),
          [("Free wave", np.sin(k*x), "ink", "7 6"),
           ("With copper", np.interp(x, r, regular, left=0), "wave", "")], -1, 1)


def spin():
    p = resonance()
    a, b = np.exp(2j*np.array([p.up_rad[0, 3], p.down_rad[0, 3]]))
    mean = (4*a+3*b)/7
    body = '<circle cx="138" cy="135" r="97" fill="none" stroke="var(--grid)" stroke-width="2"/>'
    body += path("M26 135H253M138 24V244")+label(149, 27, "Im")+label(245, 157, "Re")
    body += label(283, 46, "f wave · model well", bold=True)
    for i, (z, key, colour, dash) in enumerate([(a,"j = 7/2", "wave",""),(b,"j = 5/2","other","6 4"),(mean,"Weighted mean","potential","")]):
        tip = 138+135j+97*z.conjugate()
        end = tip-12*z.conjugate()/abs(z)
        wing = 6j*z.conjugate()/abs(z)
        def xy(u):
            return f"{u.real:.2f},{u.imag:.2f}"
        body += path(f"M138 135L{xy(tip)}", colour, dash, 4)
        body += path(f"M{xy(end+wing)}L{xy(tip)} {xy(end-wing)}", colour, width=4)
        body += path(f"M283 {82+i*40}h32", colour, dash, 4)+label(325, 88+i*40, key)
    body += label(283, 216, f"Length {abs(mean):.4f}", bold=True)
    save("spin", "Averaging two scattering factors", "The two unit arrows end on the circle. The shorter arrow ends four sevenths of the way from the lower-j tip towards the upper-j tip.", body)


def comparisons(results):
    for file, title, settings in [
        ("models", "Atomic model", [("local", "Local"), ("exchange_only", "Exchange only"),
                                    ("hartree_fock", "Hartree-Fock")]),
        ("relativity", "Relativity", [("outside", "Exterior only"), ("slow", "Large c throughout scattering")]),
    ]:
        # Label each row and its peak. The exterior effect is under 1% of
        # the large-c effect, so these two rows need separate scales.
        changes = [abs(results[key].mean_rad[0]-results["relativistic"].mean_rad[0])
                   for key, _ in settings]
        body = label(18, 28, title+" · absolute change at 100 eV", bold=True)
        summary = []
        for i, ((_, name), d) in enumerate(zip(settings, changes)):
            top = 60+130*i
            colour = ["atom", "potential", "other"][i]
            scale = np.max(d) if file == "relativity" else np.max(changes)
            body += path(f"M19 {top-6}h20", colour, width=12)+label(49, top, name, bold=True)
            body += label(501, top, f"Peak {max(d):.3g} rad", "end")
            body += path(f"M20 {top+83}H500", width=1)
            for j, value in enumerate(d[:4]):
                x = 80+120*j
                body += path(f"M{x} {top+82}v{-69*value/scale:.3f}", colour, width=38)
                body += label(x, top+105, "spdf"[j], "middle")
            summary.append(f"{name} peaks at {max(d):.3g} rad for {'spdf'[np.argmax(d)]}.")
        note = "Different scales. Compare the peak values." if file == "relativity" else "All rows use the same scale."
        bottom = 86+130*len(settings)
        body += label(260, bottom-16, note, "middle")
        save(file, title, " ".join(summary)+" "+note, body, height=bottom)


def main():
    atoms, solid, x, raw, k, p, results, intensity, ions, regular = run()
    wave(k, p.mean_rad[0, 0])
    inside(solid.curves(0).r_bohr, regular, k)
    spin()
    comparisons(results)
    for file, title, pair, desc in [
        ("atom", "Copper · electrons per Bohr", [("Local density", atoms["relativistic"]), ("Hartree-Fock", atoms["hartree_fock"])],
         "Several shells give maxima in the radial count. Both areas extend beyond the plot and integrate to 29 electrons."),
        ("ions", "Oxygen · electrons per Bohr", [("Neutral", ions[0]),("Oxide ion", ions[1])],
         "The ion in a Watson sphere has a taller outer peak and a longer tail.")]:
        grid = np.linspace(.001, 3.5, 360)
        series = [(key, np.interp(grid, a.r_bohr, 4*pi*a.r_bohr**2*a.density_per_bohr3), colour, dash)
                  for (key,a), colour, dash in zip(pair, ["atom","other"], ["","6 5"])]
        graph(file, title, desc, "Radius (Bohr)", grid, series, 0)
    curve = solid.curves(0)
    mt = np.interp(np.minimum(x, A-x), curve.r_bohr, curve.v_hartree, right=0)+solid.summary.constant_hartree
    bounds = [82+410*(r-x[0])/np.ptp(x) for r in (R,A-R)]
    marks = "".join(path(f"M{u} 75V226", "grid","4 3") for u in bounds)
    graph("crystal", "Across a copper cube edge · energy (Hartree)",
          "The two vertical guides mark sphere edges. The solid curve is flat between them at the interstitial constant.",
          "Position (Bohr)", x, [("Before averaging",raw,"ink","7 4"), ("Muffin-tin",mt,"potential","")], marks=marks)
    angle = np.linspace(0, 180, 181)
    graph("angle", "Copper · differential cross section (Bohr²/sr)",
          "Forward scattering is strongest. The curve is for one sphere, without propagation between sites.",
          "Angle (degrees)", angle, [("Unpolarised · 100 eV", intensity(np.cos(np.radians(angle))), "wave","")], 0)
    ev = np.arange(20,301,2)
    def d_wave(alpha):
        return phases(copper(atoms["relativistic"],alpha=alpha),ev).mean_rad[:,2]
    graph("exchange", "Copper · mean d phase (rad)", "The two curves separate most strongly at low energy.",
          "Vacuum energy (eV)",ev,[("α = 2/3", d_wave(2/3),"wave",""), ("α = 1",d_wave(1),"potential","7 4")])


if __name__ == "__main__":
    main()
