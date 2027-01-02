"""cases.json as words in one file for each surface, for the Rust and C drivers, which read no JSON.
A surface with "stops" or "warnings" is evaluated once, the other ones get all trials. A second
file says for parity.sh what is expected: the code of the stop and the two warning numbers, or "-".
python3 flat.py cases.json folder"""

import json
import sys
from pathlib import Path


def once(case):
    return "stops" in case or "warnings" in case


def words(case):
    r = case["request"]
    yield from (x for vector in r["a"] for x in vector)
    yield from (m for row in r["superstructure"] for m in row)
    yield r["repeats"]
    for sites in (r["bulk"], r["overlayer"]):
        yield len(sites)
        for s in sites:
            yield from (s["label"], s["z"], *s["position"], s["radius"])
    yield from (r["energies"][key] for key in ("start", "step", "count", "vr"))
    yield r["lMax"]
    yield "once" if once(case) else "full"
    for trial in ("A",) if once(case) else ("A", "B", "overlap"):
        yield from (x for position in case[trial] for x in position)
    if not once(case):
        yield from (case["bad"]["lMax"], case["bad"]["vr"])


folder = Path(sys.argv[2])
folder.mkdir(parents=True)
for case in json.loads(Path(sys.argv[1]).read_text()):
    (folder / (case["name"] + ".txt")).write_text(" ".join(str(word) for word in words(case)) + "\n")
    expected = [case.get("stops", "-"), *case.get("warnings", ["-", "-"])]
    (folder / (case["name"] + ".expect")).write_text(" ".join(str(word) for word in expected) + "\n")
