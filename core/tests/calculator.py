"""Check the built Try it here page. Pass the HTML folder and the Python with the wheel.

For the quick build check use --native HTML WHEEL SHA256 with the wheel installed.
Run the browser checks with Playwright for Python. The browser and
the reference wheel can live in separate environments. No public server is needed.
"""
import argparse
import csv
from datetime import datetime
from functools import partial
from hashlib import sha256
from html.parser import HTMLParser
from http.server import SimpleHTTPRequestHandler, ThreadingHTTPServer
import json
import math
from pathlib import Path
import struct
import subprocess
import sys
from threading import Event, Thread
from zipfile import ZipFile

CRYSTALS = {
    "Al": (4.050, [13]), "Ni": (3.524, [28]), "Cu": (3.615, [29]),
    "W": (3.165, [74]), "Pt": (3.924, [78]), "MgO": (4.212, [12, 8]),
    "NaCl": (5.640, [11, 17]),
}
ENERGY = list(range(20, 301, 5))


def reference(copper_only=False):
    """Calculate the native reference for the selected examples in eV, Bohr and radians."""
    import numpy as np
    import phaseshifts_core as ps

    def solve(name, model="relativistic", exchange=2/3, radius=0):
        edge, elements = CRYSTALS[name]
        atoms = [ps.free_atom(z, model=model).atom() for z in elements]
        cell = (np.ones((3, 3)) - (2 if name == "W" else 1) * np.eye(3)) * edge / 2
        sites = [ps.Site([edge * i / 2, 0, 0], i, radius) for i in range(len(atoms))]
        solid = ps.crystal(atoms, cell, sites, length_unit="angstrom", exchange=exchange)
        result = []
        for i, sphere in enumerate(solid.spheres):
            p = ps.phases(solid.potential(i), ENERGY, 3, energy_unit="ev")
            continuous, _ = ps.make_continuous(p)
            result.append(dict(constant=solid.summary.constant_hartree * 27.211386245981,
                               radius=sphere.radius_bohr, table=continuous.mean_rad.tolist()))
        return result

    if copper_only:
        return solve("Cu")[0]["table"]
    cases = {name: solve(name) for name in CRYSTALS}
    cases["zero"] = solve("Cu", exchange=0)
    cases["max"] = solve("Cu", exchange=1.5)
    cases["exchange"] = solve("Cu", exchange=1)
    cases["radius"] = solve("Cu", radius=1.2)
    cases["model"] = solve("Cu", model="hartree_fock")
    return cases


class _Page(HTMLParser):
    """Read form defaults and the engine identity from the actual guide."""

    def __init__(self):
        super().__init__()
        self.select = None
        self.fields = {}
        self.build = {}
        self.downloads = {}

    def handle_starttag(self, tag, attrs):
        """Collect the input values, in the units of the page."""
        attributes = dict(attrs)
        if tag == "script" and "calculator.js" in attributes.get("src", ""):
            self.build = {key[5:]: value for key, value in attrs if key.startswith("data-")}
        name = attributes.get("id")
        if tag == "button" and name in ("inputs", "receipt"):
            self.downloads[name] = attributes.get("type")
        if tag == "a" and name in ("csv", "python"):
            self.downloads[name] = attributes.get("download")
        if tag == "input" and "id" in attributes:
            self.fields[attributes["id"]] = attributes.get("value")
        if tag == "select":
            self.select = attributes.get("id")
        if tag == "option" and self.select == "model":
            self.fields.setdefault("model", attributes["value"])


def _check_bits(actual, expected):
    values = struct.unpack("<228d", bytes.fromhex(actual))
    if len(expected) != 57 or any(len(row) != 4 for row in expected):
        raise ValueError("Expected 57 energies and four waves")
    for index, value in enumerate(values):
        i, wave = divmod(index, 4)
        wanted = expected[i][wave]
        if not math.isfinite(value) or value.hex() != wanted.hex():
            raise AssertionError(f"{ENERGY[i]} eV, l={wave}: {value.hex()} != {wanted.hex()} rad")


def _native(html, wheel, checksum):
    from importlib.metadata import version

    if sha256(wheel.read_bytes()).hexdigest() != checksum:
        raise ValueError("Wrong wheel SHA-256")
    page = _Page()
    page.feed((html / "try.html").read_text(encoding="utf-8"))
    if page.downloads != dict(inputs="button", receipt="button", csv="phases.csv", python="phases.py"):
        raise ValueError("Missing or incorrect download controls")
    for name in ("LICENSE", "LICENSE-libm.txt", "LICENSE-runtime.txt"):
        if not (html / "_static/solver" / name).read_bytes().strip():
            raise ValueError(f"Empty solver notice: {name}")
    release = version("phaseshifts-core")
    if release != page.build["version"] or not wheel.name.startswith(f"phaseshifts_core-{release}-"):
        raise ValueError("Wheel and guide versions differ")
    import phaseshifts_core as ps

    extension = Path(ps.phaseshifts_core.__file__)
    with ZipFile(wheel) as archive:
        binary = archive.read("phaseshifts_core/" + extension.name)
        if sha256(binary).digest() != sha256(extension.read_bytes()).digest():
            raise ValueError("Loaded extension does not match the checked wheel")
    print(f"phaseshifts-core {release}, wheel SHA-256 {checksum}, Wasm SHA-256 {page.build['wasm']}", flush=True)
    result = subprocess.check_output(
        ["node", Path(__file__).with_suffix(".mjs"), html],
        input=json.dumps({"fields": page.fields, "build": page.build}), text=True, timeout=60)
    _check_bits(result, reference(copper_only=True))
    print("Cu: 57 energies x 4 waves, all 228 mean phases match bit for bit. CSV and receipt checked.")


class Guide(SimpleHTTPRequestHandler):
    def do_GET(self):
        if self.path.endswith("/core.wasm") and not self.server.hold.is_set():
            self.server.hold.wait(timeout=30)
            return  # Stop and the deadline both close the request.
        if self.path.endswith("/core.wasm") and self.server.no_wasm:
            return self.send_error(503)
        super().do_GET()

    def log_message(self, *args):
        pass

    def end_headers(self):
        self.send_header("Content-Security-Policy",
                         # Permit just the theme bootstrap from the pinned Furo release.
                         "default-src 'self'; script-src 'self' 'wasm-unsafe-eval' "
                         "'sha256-ySvT2PEZeueHGC1y2crNuNTfphBynFPP7i+U21fEgX0='; "
                         "style-src 'self' 'unsafe-inline'; worker-src 'self'; img-src 'self' data:")
        self.send_header("Cross-Origin-Opener-Policy", "same-origin")
        self.send_header("Cross-Origin-Embedder-Policy", "require-corp")
        super().end_headers()


def wait_for_flag(page, key):
    for _ in range(200):
        if page.evaluate("key => !!window[key]", key):
            return
        page.wait_for_timeout(50)
    raise AssertionError(key)


def ready(page):
    page.wait_for_selector("#answer:not([hidden]), #retry:not([hidden])", timeout=65000)
    assert page.locator("#answer").is_visible(), page.locator("#progress").inner_text()


def pictures(page, name, shots):
    stroke = "el => getComputedStyle(el).stroke"
    curve = page.locator("#plot polyline")
    for width in (1000, 360):
        page.set_viewport_size({"width": width, "height": 850})
        colours = {}
        for theme in ("light", "dark"):
            page.emulate_media(color_scheme=theme)
            page.wait_for_timeout(200)
            colours[theme] = curve.evaluate(stroke)
            if shots:
                page.screenshot(path=shots / f"{name}-{width}-{theme}.png", full_page=True)
            assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        assert colours["light"] != colours["dark"]
    for summary in ("#calc form summary", "#answer summary"):
        page.locator(summary).click()
        assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
        page.locator(summary).click()
    page.locator(".theme-toggle:visible").first.click()
    page.wait_for_timeout(300)
    theme = page.locator("body").get_attribute("data-theme")
    assert curve.evaluate(stroke) == colours[theme]
    size = "parseFloat(getComputedStyle(document.querySelector('#plot text')).fontSize)"
    normal = page.evaluate(size)
    page.evaluate("document.documentElement.style.fontSize='200%'")
    page.wait_for_timeout(200)
    assert page.evaluate(size) >= normal * 1.99
    assert page.evaluate("document.documentElement.scrollWidth <= innerWidth")
    assert page.locator("#plot text").evaluate_all(
        "ts => ts.every(t => t.getBoundingClientRect().left >= 0 && t.getBoundingClientRect().right <= innerWidth)")
    page.evaluate("document.documentElement.style.fontSize=''")
    page.set_viewport_size({"width": 1000, "height": 850})


def download(page, link):
    with page.expect_download() as event:
        page.locator(link).click()
    return Path(event.value.path())


def _receipt(page):
    """Verify the current run and the exact bytes of all its downloads."""
    for name in ("Download inputs", "Download receipt"):
        assert page.get_by_role("button", name=name, exact=True).is_visible()
    receipt = json.loads(download(page, "#receipt").read_bytes())
    data = {name: download(page, selector).read_bytes() for name, selector in
            (("inputs.json", "#inputs"), ("phases.csv", "#csv"), ("phases.py", "#python"))}
    inputs = json.loads(data["inputs.json"])
    assert receipt["schema"] == "leed.run/1" and receipt["program"] == "phaseshifts-core"
    build = page.locator("script[data-wasm]").evaluate("s => ({...s.dataset})")
    assert receipt["version"] == build["version"] and receipt["providers"][0]["sha256"] == build["wasm"]
    assert receipt["commit"] == (build.get("commit") or None)
    assert receipt["inputs"]["input"] == sha256(data["inputs.json"]).hexdigest()
    assert {f["file"]: f["sha256"] for f in receipt["files"]} == {
        name: sha256(content).hexdigest() for name, content in data.items()}
    assert receipt["units"] == inputs["units"] == {"length": "angstrom", "energy": "eV", "phase": "rad"}
    assert datetime.fromisoformat(receipt["completed_utc"].replace("Z", "+00:00")).tzinfo
    assert receipt["duration_s"] >= 0
    assert receipt["settings"]["wave"] == page.locator("#wave").evaluate("s => s.selectedIndex")
    assert inputs["settings"]["zero"] == "interstitial"
    return receipt, inputs


def _late_hash(page):
    """Hold old checksums until after the next run has failed to hash."""
    page.evaluate("""() => {
        const digest = crypto.subtle.digest.bind(crypto.subtle);
        window.hold = [];
        crypto.subtle.digest = async (...args) => {
            const hash = await digest(...args);
            return new Promise(resolve => {
                hold.push(() => resolve(hash));
                if (hold.length === 3) window.held = true;
            });
        };
        window.restoreHash = () => { crypto.subtle.digest = digest; };
    }""")
    page.select_option("#crystal", "Ni")
    ready(page)
    wait_for_flag(page, "held")
    assert page.locator("#receipt").is_disabled()
    page.evaluate("() => { crypto.subtle.digest = async () => { throw new Error('unavailable'); }; }")
    page.select_option("#view", index=1)
    page.locator("#receipt-error").wait_for()
    page.evaluate("() => { hold.forEach(release => release()); restoreHash(); }")
    assert page.locator("#receipt").is_disabled()
    assert "SHA-256" in page.locator("#receipt-error").text_content()
    assert json.loads(download(page, "#inputs").read_bytes())["settings"]["view"] == "difference"
    page.select_option("#view", index=0)
    receipt, _ = _receipt(page)
    assert receipt["source"] == "Ni" and receipt["settings"]["view"] == "phase"


def numbers(page, expected, old=None):
    ready(page)
    unit = "Difference (rad)" if old else "Mean phase (rad)"
    header = ["Energy in the crystal (eV)"] + [f"{unit}, l = {i}" for i in range(4)]
    facts = (f"Constant between spheres {expected['constant']:.5f} eV · "
             f"Radius {expected['radius'] * .529177210544:.5f} Å ({expected['radius']:.5f} Bohr)")
    assert page.locator("#facts").text_content() == facts, page.locator("#facts").text_content()
    assert "Result ready" in page.inner_text("#progress")
    table = expected["table"]
    if old:
        # Exhaustive search over the small shifts in the examples, independent of the median.
        delta = [[a - b for a, b in zip(row, prev)] for row, prev in zip(table, old["table"])]
        shifts = [min(range(-5, 6), key=lambda n: sum(abs(v + n * math.pi) for v in column))
                  for column in zip(*delta)]
        table = [[v + n * math.pi for v, n in zip(row, shifts)] for row in delta]
    values = [[str(e)] + [f"{p:.5f}" for p in row] for e, row in zip(ENERGY, table)]
    for wave in (0, 1, 3, 2):
        page.select_option("#wave", index=wave)
        if old and shifts[wave]:
            assert f"{shifts[wave]}π" in page.inner_text("#before")
        assert page.locator("#answer th").all_text_contents() == [header[0], header[wave + 1]]
        actual = page.locator("#answer tbody tr").evaluate_all(
            "rows => rows.map(row => Array.from(row.cells, c => c.textContent))")
        assert len(actual) == len(values)
        for got, want in zip(actual, values):
            assert got == [want[0], want[wave + 1]], (got, want)

    # Check the plotted coordinates and the ticks independently of the table.
    curve = [row[2] for row in table]
    assert page.inner_text("#axis") == header[0]
    assert f"{curve[16]:.5f} rad at 100 eV" in page.inner_text("#readout")
    assert unit in page.get_attribute("#plot", "aria-label")
    ys, xs = [page.locator(f'#plot text[text-anchor="{anchor}"]').evaluate_all(
        "ts => ts.map(t => [+t.textContent, +t.getAttribute('x'), +t.getAttribute('y')])")
        for anchor in ("end", "middle")]
    for ticks in (xs, ys):
        interval = ticks[1][0] - ticks[0][0]
        assert any(math.isclose(interval, m * 10**e) for m in (1, 2, 5) for e in range(-6, 5))
        assert all(math.isclose(b[0]-a[0], interval) for a, b in zip(ticks, ticks[1:]))
    lo, hi = ys[0][0], ys[-1][0]
    assert lo <= min(curve) and hi >= max(curve)
    if old:
        assert hi - lo >= .01 and any(v == 0 for v, x, y in ys)
    lines = page.locator("#plot path").evaluate_all("paths => paths.map(p => p.getBBox().y)")
    assert len(lines) == len(ys)
    (x0, left, _), (x1, right, _) = xs[0], xs[-1]
    points = page.locator("#plot polyline").get_attribute("points").split()
    assert len(points) == len(curve)
    for e, y, pair in zip(ENERGY, curve, points):
        x_px, y_px = map(float, pair.split(","))
        assert abs((x_px - left) / (right - left) * (x1 - x0) + x0 - e) < 1e-8
        assert abs((lines[0] - y_px) / (lines[0] - lines[-1]) * (hi - lo) + lo - y) < 1e-6

    with download(page, "#csv").open() as f:
        comments = [line for line in f if line.startswith("#")]
        assert "Crystal:" in comments[0] and "Å" in comments[0]
        assert all(key in comments[0] for key in ("exchange", "radius", "l = 0 to 3", "20 to 300 eV by 5 eV"))
        if old:
            assert "Before:" in comments[1]
            assert comments[2].strip().endswith(", ".join(map(str, shifts)))
        f.seek(0)
        reader = csv.reader(line for line in f if not line.startswith("#"))
        assert next(reader) == header
        rows = list(reader)
        assert [[row[0]] + [f"{float(x):.5f}" for x in row[1:]] for row in rows] == values
    return values


def reproduce(page, python, values, result):
    file = download(page, "#python")
    lines = subprocess.check_output([python, file], text=True).splitlines()
    assert lines[0].startswith("Constant (eV) ") and lines[1].startswith("Radius (Bohr) ")
    for line, key in zip(lines, ("constant", "radius")):
        assert round(float(line.split()[-1]), 5) == round(result[key], 5)
    assert lines[-len(values)-1] in ("Energy (eV), phase (rad)", "Energy (eV), difference (rad)")
    assert [row.split() for row in lines[-len(values):]] == [
        [f"{float(row[0]):.5f}", *row[1:]] for row in values]


def experiments(page, cases, python):
    base = cases["Cu"][0]
    page.locator("#calc form summary").click()
    items = page.locator("#what-to-try li").all_text_contents()
    assert len(items) == 4
    for item, (key, value) in zip(items, [("exchange", "1"), ("radius", "1.2"),
                                          ("model", "hartree_fock"), ("crystal", "Ni")]):
        page.locator("#restart").click()
        ready(page)
        assert page.locator("#wave").evaluate("s => s.selectedIndex") == 2
        if key in ("exchange", "radius"):
            enter(page, key, value)
        else:
            page.select_option("#" + key, value)
        ready(page)
        page.select_option("#view", label="What did I change?")
        result = cases["Ni" if key == "crystal" else key][0]
        values = numbers(page, result, base)
        d = float(values[16][3])
        direction = "rises" if d > 0 else "falls"
        assert f"{direction} by {abs(d):.5f} rad" in " ".join(item.split())
        if key == "exchange":
            receipt, inputs = _receipt(page)
            assert inputs["current"]["exchange"] == 1 and inputs["previous"]["exchange"] == 2/3
            assert inputs["settings"]["view"] == "difference" and inputs["settings"]["energies"] == ENERGY
            assert inputs["settings"]["shifts_pi"] == receipt["settings"]["shifts_pi"]
            reproduce(page, python, values, result)
    print("Four experiments and difference downloads passed")


def unavailable(page):
    assert page.locator("#answer").is_hidden()
    assert page.locator("#answer a[href]").count() == 0
    assert page.locator("#receipt").is_disabled()
    assert page.locator("#inputs, #receipt").evaluate_all("buttons => buttons.every(b => !b.onclick)")


def changes(page, cases):
    page.locator("#restart").click()
    ready(page)
    enter(page, "exchange", "2")
    unavailable(page)
    assert "0 to 1.5" in page.locator("#progress").text_content()
    enter(page, "exchange", "2/3")
    ready(page)

    # Hold a genuine answer, then deliver it even though its worker was cancelled.
    page.evaluate("""() => {
      const send = Worker.prototype.postMessage;
      Worker.prototype.postMessage = function(input) {
        const deliver = this.onmessage;
        if (input.elements[0] === 13)
          this.onmessage = event => { window.late = () => deliver(event); };
        else if (input.elements[0] === 74)
          this.onmessage = () => this.onerror(new Event("error"));
        send.call(this, input);
      };
      window.restore = () => { Worker.prototype.postMessage = send; };
    }""")
    page.set_viewport_size({"width": 360, "height": 780})
    panel = page.locator("#what-to-try")
    top = panel.evaluate("el => el.getBoundingClientRect().top + scrollY")
    page.select_option("#crystal", "Al")
    wait_for_flag(page, "late")
    page.locator("#stop").wait_for()
    assert abs(panel.evaluate("el => el.getBoundingClientRect().top + scrollY") - top) < 1
    unavailable(page)
    page.select_option("#crystal", "Ni")
    ready(page)
    page.evaluate("window.late()")
    numbers(page, cases["Ni"][0])
    page.select_option("#crystal", "W")
    page.locator("#retry").wait_for()
    unavailable(page)
    assert "stopped" in page.locator("#progress").text_content()
    page.evaluate("window.restore()")
    page.locator("#retry").click()
    ready(page)
    assert page.locator("#progress:focus").count()
    numbers(page, cases["W"][0])
    print("Invalid inputs, stale responses and retry passed")


def custom(page, python):
    """Check the editable Mg example in angstrom, eV and radians."""
    page.select_option("#crystal", "own")
    page.select_option("#element", "Mg")
    page.fill("#edge", "3.2")
    page.fill("#low", "50")
    page.fill("#high", "100")
    page.fill("#step", "10")
    enter(page, "highest", "4")
    for kind in ("fcc", "bcc", "hcp"):
        page.select_option("#cell", kind)
        ready(page)
        page.select_option("#wave", index=4)
        assert page.locator("#answer tbody tr").count() == 6
        assert page.locator("#answer th").last.text_content() == "Mean phase (rad), l = 4"
        assert "100 eV" in page.locator("#readout").text_content()
        with download(page, "#csv").open() as file:
            rows = list(csv.reader(line for line in file if not line.startswith("#")))
            assert len(rows) == 7 and all(len(row) == 6 for row in rows)
    script = download(page, "#python")
    result = subprocess.check_output([python, script], text=True)
    receipt, inputs = _receipt(page)
    assert inputs["current"]["elements"] == [12] and len(inputs["current"]["sites"]) == 2
    assert inputs["current"]["energies"] == list(range(50, 101, 10)) and receipt["source"] == "own"
    assert "Mg (hcp)" in script.read_text()
    assert result.splitlines()[-1].split()[-1] == page.locator("#answer td").last.text_content()
    enter(page, "highest", "1.5")
    unavailable(page)
    assert "whole number" in page.locator("#progress").text_content()
    print("Custom cells and energy grid passed")


def enter(page, key, value):
    page.fill("#" + key, value)
    page.press("#" + key, "Enter")


def continuous(page, cases, args):
    for old, new in (("Al", "Cu"), ("Cu", "W"), ("Ni", "Pt"), ("zero", "max")):
        if old == "zero":
            page.select_option("#crystal", "Cu")
            ready(page)
            page.locator("#calc form summary").click()
            enter(page, "exchange", "0")
            ready(page)
            enter(page, "exchange", "1.5")
        else:
            page.select_option("#crystal", old)
            ready(page)
            page.select_option("#crystal", new)
        ready(page)
        page.select_option("#view", index=1)
        values = numbers(page, cases[new][0], cases[old][0])
        d = [float(row[3]) for row in values]
        assert max(abs(a - b) for a, b in zip(d, d[1:])) < .5
        if new == "W":
            reproduce(page, args.python, values, cases[new][0])
    print("All four continuous differences passed")


def slow_typist(page):
    page.locator("#calc form summary").click()
    page.fill("#radius", "")
    page.locator("#radius").press_sequentially("1.2", delay=500)
    page.press("#radius", "Tab")
    ready(page)
    page.select_option("#view", index=1)
    assert "-0.01394 rad" in page.locator("#answer").text_content(), "lost original copper"
    enter(page, "radius", "1.3")
    unavailable(page)
    enter(page, "radius", "1.2")
    ready(page)
    assert "-0.01394 rad" in page.locator("#answer").text_content(), "compared with itself"


def limits(page):
    page.locator("#calc form summary").click()
    for value, hint in (("1.3", "1.278095 Å"), ("0.00001", "0.265")):
        enter(page, "radius", value)
        unavailable(page)
        assert hint in page.locator("#progress").text_content(), "missing radius bound"
        assert page.locator("#retry").is_hidden()
        assert page.get_attribute("#radius", "aria-invalid") == "true"
        assert page.get_attribute("#radius", "aria-describedby") == "progress"
    for value in ("0.265", "1.278095"):
        enter(page, "radius", value)
        ready(page)
        assert page.get_attribute("#radius", "aria-invalid") is None
    enter(page, "step", "3")
    unavailable(page)
    assert "divides" in page.inner_text("#progress")
    for field, value in (("step", "1"), ("low", "1"), ("high", "301")):
        enter(page, field, value)
        ready(page)
    assert page.locator("#numbers tr").count() == 301
    enter(page, "high", "302")
    unavailable(page)
    assert "301 energies" in page.inner_text("#progress")


def radii(page):
    page.locator("#calc form summary").click()
    assert "1.27810 Å" in page.locator("#radius").locator("..").text_content(), "missing automatic radius"
    enter(page, "radius", "1.2")
    ready(page)
    assert "1.20000 Å (2.26767 Bohr)" in page.locator("#facts").text_content()
    assert "1.27810 Å" in page.locator("#radius").locator("..").text_content()


def stalled(browser, url, server):
    with browser.new_page() as page:
        server.hold.clear()
        page.add_init_script("""
            const timer = window.setTimeout;
            window.setTimeout = (f, ms, ...rest) => {
              if (ms === 60000) window.expire = f;
              return timer(f, ms, ...rest);
            };
        """)
        try:
            page.goto(url + "try.html")
            page.locator("#stop").wait_for(timeout=5000)
            unavailable(page)
            page.click("#stop")
            assert "stopped" in page.inner_text("#progress").lower()
            page.click("#retry")
            page.locator("#stop").wait_for(timeout=5000)
            page.evaluate("window.expire()")
            assert "60" in page.inner_text("#progress")
            unavailable(page)
        finally:
            server.hold.set()
        page.click("#retry")
        ready(page)
        assert page.evaluate("document.activeElement !== document.body")


def fallback(browser, url, server):
    for js in (False, True):
        with browser.new_page(java_script_enabled=js) as page:
            if js:
                page.add_init_script("window.WebAssembly = undefined;")
            page.goto(url + "try.html")
            assert page.locator("#fixed svg").is_visible()
            assert page.locator("#calc").is_hidden()
            assert page.locator("#what-to-try").is_hidden()
            assert not page.workers
    with browser.new_page() as page:
        server.no_wasm = True
        page.goto(url + "try.html")
        page.locator("#retry").wait_for()
        unavailable(page)
        assert page.locator("#fixed svg").is_visible()
        assert page.locator("#calc form").is_hidden()
        assert "503" in page.inner_text("#progress")
        assert page.locator("#what-to-try").is_hidden()
        server.no_wasm = False
        page.locator("#retry").click()
        ready(page)
        assert page.locator("#fixed").is_hidden()
    print("Fallbacks passed")


def check(browser, name, url, args, cases):
    page = browser.new_page(viewport={"width": 1000, "height": 850})
    errors, outside = [], []
    page.on("pageerror", lambda exc: errors.append(str(exc)))
    page.context.on("request", lambda r: outside.append(r.url) if not r.url.startswith((url, "blob:")) else None)
    page.on("console", lambda msg: print(msg.text, flush=True) if msg.type == "error" else None)
    page.add_init_script("""
        window.Worker = class extends Worker {
            constructor(...args) {
                super(...args);
                this.addEventListener("message", event => {
                    if (event.data.phases && !window.bits) {
                        const table = event.data.phases;
                        const bytes = new Uint8Array(table.buffer, table.byteOffset, table.byteLength);
                        window.bits = Array.from(bytes, b => b.toString(16).padStart(2, "0")).join("");
                    }
                });
            }
        };
        const observer = new MutationObserver(() => {
          if (document.querySelector('#answer:not([hidden]) polyline')) {
            observer.disconnect();
            requestAnimationFrame(() => requestAnimationFrame(() => window.firstPlot = performance.now()));
          }
        });
        observer.observe(document, { childList: true, subtree: true });
    """)
    page.goto(url + "try.html")
    ready(page)
    wait_for_flag(page, "firstPlot")
    print(name, "first graph (ms)", round(page.evaluate("firstPlot")))
    assert not page.locator("article script:not([src])").count()
    assert len(page.workers) == 1
    assert page.locator("#crystal").input_value() == "Cu"
    _check_bits(page.evaluate("window.bits"), cases["Cu"][0]["table"])
    receipt, inputs = _receipt(page)
    assert inputs["current"]["energies"] == ENERGY and inputs["previous"] is None
    assert inputs["current"]["sites"] == [[[0, 0, 0], 0, 0]]
    assert receipt["source"] == "Cu" and receipt["settings"]["wave"] == 2
    pictures(page, name, args.shots)
    page.locator("#crystal").focus()
    page.keyboard.press("Tab")
    assert page.locator("#wave:focus").count()
    page.keyboard.press("1")
    assert page.locator("#wave").evaluate("el => el.selectedIndex") == 1
    assert f"{cases['Cu'][0]['table'][16][1]:.5f} rad at 100 eV" in page.locator("#readout").text_content()
    page.wait_for_timeout(1050)
    page.keyboard.press("2")
    page.keyboard.press("Tab")
    page.keyboard.press("Tab")
    page.keyboard.press("Enter")
    assert page.locator("#calc form details").get_attribute("open") is not None
    page.keyboard.press("Enter")
    page.select_option("#wave", index=1)
    again = json.loads(download(page, "#receipt").read_bytes())
    assert again["completed_utc"] == receipt["completed_utc"] and again["settings"]["wave"] == 1
    print("Exact phases, downloads, keyboard and layout passed")

    for material, (edge, elements) in CRYSTALS.items():
        assert page.locator(f"#crystal option[value={material}]").text_content() == f"{material} · {edge:.3f} Å"
        page.select_option("#crystal", material)
        for i in range(len(elements)):
            if i:
                page.select_option("#site", index=i)
            result = cases[material][i]
            rows = numbers(page, result)
            if material in ("Cu", "W", "NaCl"):
                reproduce(page, args.python, rows, result)
            print(material, i, "passed")
    continuous(page, cases, args)
    page.reload()
    ready(page)
    slow_typist(page)
    for test in (limits, radii):
        page.reload()
        ready(page)
        test(page)
    page.reload()
    ready(page)
    experiments(page, cases, args.python)
    changes(page, cases)
    custom(page, args.python)
    page.reload()
    ready(page)
    page.locator("#receipt:enabled").wait_for()
    _late_hash(page)
    assert not errors and not outside, (errors, outside)
    page.close()


def main():
    from playwright.sync_api import sync_playwright
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("html", type=Path)
    parser.add_argument("python")
    parser.add_argument("--shots", type=Path)
    parser.add_argument("--without-solver", type=Path, help="HTML built after a failed solver build")
    parser.add_argument("--chromium")
    parser.add_argument("--firefox")
    parser.add_argument("--webkit")
    parser.add_argument("--browser", action="append", choices=("chromium", "firefox", "webkit"))
    args = parser.parse_args()
    cases = json.loads(subprocess.check_output([args.python, __file__, "--reference"]))
    with ThreadingHTTPServer(("127.0.0.1", 0), partial(Guide, directory=args.html)) as server:
        server.no_wasm = False
        server.hold = Event()
        server.hold.set()
        url = f"http://127.0.0.1:{server.server_port}/"
        Thread(target=server.serve_forever, daemon=True).start()
        with sync_playwright() as pw:
            for name in args.browser or ("chromium", "firefox", "webkit"):
                engine = getattr(pw, name)
                with engine.launch(executable_path=getattr(args, engine.name)) as browser:
                    if args.without_solver:
                        with browser.new_page() as page:
                            page.goto((args.without_solver / "try.html").resolve().as_uri())
                            assert "built without the WebAssembly module" in page.inner_text("article")
                            assert page.locator("#what-to-try").is_hidden()
                            assert not page.locator('script[src*="calculator.js"]').count()
                    fallback(browser, url, server)
                    stalled(browser, url, server)
                    check(browser, engine.name, url, args, cases)
        server.shutdown()


if __name__ == "__main__":
    if sys.argv[1:2] == ["--native"]:
        _native(Path(sys.argv[2]), Path(sys.argv[3]), sys.argv[4])
    elif sys.argv[1:] == ["--reference"]:
        print(json.dumps(reference()))
    else:
        main()
