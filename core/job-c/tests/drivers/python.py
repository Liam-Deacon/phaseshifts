"""The Python way of parity.sh: the class Surface of the installed phaseshifts_core.
A surface with "stops" or "warnings" is evaluated once, the other ones get all trials, as in flat.py.
python3 python.py cases.json folder"""

import json
import struct
import sys
from pathlib import Path

import phaseshifts_core as ps


def keywords(request):
    energies = request["energies"]
    sites = {
        name: [(s["label"], s["z"], s["position"], s["radius"]) for s in request[name]]
        for name in ("bulk", "overlayer")
    }
    return dict(
        sites,
        a_angstrom=request["a"],
        superstructure=request["superstructure"],
        repeats=request["repeats"],
        start_ev=energies["start"],
        step_ev=energies["step"],
        count=energies["count"],
        vr_ev=energies["vr"],
        l_max=request["lMax"],
    )


def line(name, action):
    try:
        action()
    except ps.SurfaceError as e:
        core = "-" if e.core is None else e.core
        ids = ",".join(e.ids)
        return f"{name} code={e.code} stage={e.stage} ids={ids} core={core} forbidden={int(e.forbidden)} message={e}\n"
    raise AssertionError(f"{name} did not fail")


def trial(folder, surface, name, positions):
    tables = surface.evaluate(positions)
    (folder / f"response-{name}.bin").write_bytes(tables.response)
    return f"bulk={tables.bulk_warnings} slab={tables.slab_warnings}\n"


print(f"python way: {ps.__file__}")
for case in json.loads(Path(sys.argv[1]).read_text()):
    folder = Path(sys.argv[2]) / case["name"]
    folder.mkdir(parents=True)
    surface = ps.Surface(**keywords(case["request"]))
    (folder / "request.bin").write_bytes(surface.request)
    if "stops" in case or "warnings" in case:
        try:
            warnings = trial(folder, surface, "A", case["A"])
        except ps.SurfaceError:
            (folder / "failures.txt").write_bytes(line("A", lambda: surface.evaluate(case["A"])).encode())
        else:
            (folder / "warnings.txt").write_bytes(warnings.encode())
        continue

    (folder / "warnings.txt").write_bytes(trial(folder, surface, "A", case["A"]).encode())
    trial(folder, surface, "B", case["B"])
    failures = line("overlap", lambda: surface.evaluate(case["overlap"]))
    trial(folder, surface, "A2", case["A"])

    bits = int.from_bytes(surface.request[-8:], "big") ^ 1
    wrong = struct.unpack(">d", bits.to_bytes(8, "big"))[0]
    failures += line("constant", lambda: ps.Surface(**keywords(case["request"]), constant_hartree=wrong))
    bad = dict(keywords(case["request"]), l_max=case["bad"]["lMax"], vr_ev=case["bad"]["vr"])
    failures += line("bad", lambda: ps.Surface(**bad))
    (folder / "failures.txt").write_bytes(failures.encode())
