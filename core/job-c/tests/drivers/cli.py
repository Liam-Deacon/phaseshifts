"""The program phsh against the direct Rust way of parity.sh, through `phsh seal`, `phsh run` and `phsh check`.
python3 cli.py phsh cases.json folder-of-rust folder

request.bin and response.bin must have the bytes of the Rust way, and the tables the bits of its energies and
mean phases. The program has no other way to tell a failure than its exit code and one line, so only what the
line has is compared. atoms.json has one radius for each name: a name with two radii gets other letters of the
same length for one of them, and the bytes of the Rust way are changed only there."""

import hashlib
import json
import re
import struct
import subprocess
import sys
from pathlib import Path

PHSH, CASES, RUST, OUT = (Path(a).resolve() for a in sys.argv[1:5])
ELEMENTS = {1: "H", 8: "O", 13: "Al", 28: "Ni", 29: "Cu"}
# The warnings of the approved surfaces, with the numbers of Warning and its text in core/src/error.rs. Only "several"
# has any: its "warnings" in cases.json are 24 (8 and 16) for the bulk and 16 for the slab.
TEXT = {
    8: "there is much empty space, more than 3 Bohr from the nearest sphere, or equal layers with one larger distance: "
       "a mean value over a vacuum is not the constant of a crystal, and an atom alone in the vacuum is not described",
    16: "the electrons of an atom are much nearer to the nucleus, or much farther away, than in a real atom: are the "
        "radii of its table in Bohr?",
}
WARNINGS = {"several": ((8, 16), (16,))}
problems, transcript, checks = [], [], 0


def check(good, what):
    global checks
    checks += 1
    if not good:
        problems.append(what)
    return good


def phsh(folder, *args, code=0, error=None, says=None):
    """Runs phsh and compares the exit code and, if given, all of standard error or a part of it."""
    run = subprocess.run([str(PHSH), *args], cwd=folder, capture_output=True, text=True, env={})
    transcript.append(f"[{folder.name}] phsh {' '.join(args)}\n  exit {run.returncode}\n" +
                      "".join(f"  | {line}\n" for line in run.stderr.splitlines()))
    what = f"{folder.name}: phsh {' '.join(args)}"
    check(run.returncode == code, f"{what}: exit {run.returncode}, not {code}: {run.stderr.strip()}")
    if error is not None:
        check(run.stderr == error + "\n", f"{what}: says {run.stderr!r}, not {error!r}")
    if says is not None:
        check(says in run.stderr, f"{what}: says {run.stderr!r}, without {says!r}")
    return run


def warning_lines(surface):
    """All of standard error of a successful seal or run: each warning once, the bulk first."""
    parts = zip(("bulk", "slab"), WARNINGS.get(surface, ((), ())))
    return "".join(f"phsh: warning: {part}: {TEXT[n]}\n" for part, numbers in parts for n in numbers)


def labels(case):
    """The name in the files for each row, bulk rows first, and what atoms.json says for each name."""
    names, atoms = [], {}
    for site in case["request"]["bulk"] + case["request"]["overlayer"]:
        name = site["label"]
        entry = {"element": ELEMENTS[site["z"]], "radius_A": site["radius"]}
        if atoms.get(name, entry) != entry:
            name = name.swapcase()
            assert atoms.get(name, entry) == entry, name
        atoms[name] = entry
        names.append(name)
    return names, atoms


def renamed(data, names):
    """The bytes of the Rust way with the names of the files in the request."""
    out = bytearray(data)
    at = (8 if data[:4] == b"PSR1" else 0) + 4 + 72 + 16 + 4
    names = iter(names)
    for _ in range(2):
        count = int.from_bytes(out[at:at + 4], "big")
        at += 4
        for _ in range(count):
            length = int.from_bytes(out[at:at + 4], "big")
            name = next(names).encode()
            assert len(name) == length
            out[at + 4:at + 4 + length] = name
            at += 4 + length + 4 + 32
    return bytes(out)


def decode(data):
    """Bits of the energies, bits of the mean phases of each row, the two warning numbers."""
    at = 8 + int.from_bytes(data[4:8], "big") + 8

    def number():
        nonlocal at
        at += 4
        return int.from_bytes(data[at - 4:at], "big")

    def floats(n):
        nonlocal at
        at += 8 * n
        return list(struct.unpack(f">{n}Q", data[at - 8 * n:at]))

    energies = floats(number())
    rows = []
    for _ in range(number()):
        at += 24
        rows.append(floats(6 * number())[2::6])
    return energies, rows, (number(), number())


def bits(text):
    return struct.unpack(">Q", struct.pack(">d", float(text)))[0]


def sha(data):
    return hashlib.sha256(data).hexdigest()


def files(case, names, folder, positions, l_max=None, vr=None):
    r, e = case["request"], case["request"]["energies"]
    rows = lambda key, values: "".join(f"{key}{i}: {' '.join(map(repr, v))}\n" for i, v in enumerate(values, 1))
    n = len(r["bulk"])
    bulk = (f"# the surface {case['name']} of job-c/tests/cases.json\n" + rows("a", r["a"]) +
            rows("m", r["superstructure"]) + f"vr: {e['vr'] if vr is None else vr!r}\n" +
            "".join(f"pb: {name} {' '.join(map(repr, s['position']))}\n" for name, s in zip(names, r["bulk"])) +
            f"ei: {e['start']!r}\nef: {e['start'] + (e['count'] - 1) * e['step']!r}\nes: {e['step']!r}\n" +
            f"lm: {r['lMax'] if l_max is None else l_max!r}\n")
    (folder / "p.bul").write_text(bulk)
    for file, value in positions.items():
        (folder / file).write_text("".join(f"po: {name} {' '.join(map(repr, p))}\n" for name, p in zip(names[n:], value)))


SEAL = ("seal", "--atoms", "atoms.json", "-b", "p.bul", "-i", "p.inp", "-o")


def trial(folder, name, positions_file, expected, response):
    """One `phsh run` and `phsh check`. Its request.bin is the request inside of the response."""
    args = ("run", "plan.json", "-o", name) + (("-i", positions_file) if positions_file else ())
    run = phsh(folder, *args)
    if run.returncode:
        return
    out, what = folder / name, f"{folder.name}: {name}"
    request, got = (out / "request.bin").read_bytes(), (out / "response.bin").read_bytes()
    if response:
        length = int.from_bytes(expected[4:8], "big")
        check(got == expected, f"{what}: response.bin differs")
        check(request == expected[8:8 + length], f"{what}: request.bin differs")
    else:  # the start positions: only the sealed request of the Rust way is to compare
        check(request == expected, f"{what}: request.bin differs from the sealed request")
    energies, rows, warnings = decode(got)
    check(list(warnings) == [sum(n) for n in WARNINGS.get(folder.name, ((), ()))], f"{what}: warning numbers")
    check(run.stderr == warning_lines(folder.name), f"{what}: warning lines are {run.stderr!r}")

    tables = {p.stem: p.read_bytes() for p in out.glob("*.phs")}
    record = json.loads((out / "record.json").read_text())
    check(record == {"program": version, "core": "2.0.0", "request_sha256": sha(request),
                     "response_sha256": sha(got), "tables_sha256": {k: sha(v) for k, v in tables.items()}},
          f"{what}: record.json")
    bulk_rows = sum(1 for k in tables if k.startswith("B"))
    order = [f"B{i}" for i in range(bulk_rows)] + [f"O{i}" for i in range(len(tables) - bulk_rows)]
    if check(len(rows) == len(tables) and set(order) == set(tables), f"{what}: names of the tables"):
        for key, means in zip(order, rows):
            head, *lines = tables[key].decode().splitlines()
            same = (head == f"{len(energies)} {len(means) // len(energies) - 1} Hartree"
                    and [bits(x) for x in lines[0::2]] == energies
                    and [bits(x) for line in lines[1::2] for x in line.split()] == means)
            check(same, f"{what}: {key}.phs has other bits")
    phsh(folder, "check", name)


OUT.mkdir(parents=True)
version = subprocess.run([str(PHSH), "--version"], capture_output=True, text=True, check=True).stdout.strip()
for case in json.loads(CASES.read_text()):
    name, r = case["name"], case["request"]
    folder, direct = OUT / name, RUST / name
    folder.mkdir()
    names, atoms = labels(case)
    changed = [f"{s['label']} -> {n}" for n, s in zip(names, r["bulk"] + r["overlayer"]) if n != s["label"]]
    depth = round(r["repeats"] * -r["a"][2][2], 9)
    (folder / "atoms.json").write_text(json.dumps({"v": 1, "atoms": atoms, "depth_A": depth}))
    failures = {}
    if (direct / "failures.txt").exists():
        pattern = r"(\w+) code=(\S+) stage=(\S+) ids=(\S*) core=(\S+) forbidden=(\d) message=(.*)"
        for line in (direct / "failures.txt").read_text().splitlines():
            key, code, stage, ids, _, _, message = re.fullmatch(pattern, line).groups()
            failures[key] = (code, stage, ids.replace(",", " "), message)
    start = [s["position"] for s in r["overlayer"]]
    once = "stops" in case or "warnings" in case
    # seal calculates the start structure. A surface with one trial has this trial as its start.
    files(case, names, folder, {"p.inp": case["A"] if once else start, "A.inp": case["A"],
                                **({} if once else {"B.inp": case["B"], "overlap.inp": case["overlap"]})})

    if "stops" in case:
        code, stage, ids, message = failures["A"]
        phsh(folder, *SEAL, "plan.json", code=4, error=f"phsh: {stage} {code} {ids}: {message}")
        check(code == case["stops"] and not (folder / "plan.json").exists(), f"{name}: stop and plan")
        print(f"cli {name}: seal stops with {code}, exit 4, the message of Rust, no plan")
        continue

    seals = [phsh(folder, *SEAL, "plan.json")]
    if seals[0].returncode:
        continue
    seals.append(phsh(folder, *SEAL, "plan2.json"))
    for seal in seals:
        check(seal.stderr == warning_lines(name), f"{name}: warning lines of seal are {seal.stderr!r}")
    plan = (folder / "plan.json").read_text()
    check(plan == (folder / "plan2.json").read_text(), f"{name}: two seals, two plans")
    sealed = renamed((direct / "request.bin").read_bytes(), names)
    plan_data = json.loads(plan)
    check(plan_data["repeats"] == r["repeats"] and plan_data["constant_hex"] == sealed[-8:].hex(),
          f"{name}: repeats or constant of the plan")
    expected = lambda t: renamed((direct / f"response-{t}.bin").read_bytes(), names)
    if once:
        trial(folder, "A", "A.inp", expected("A"), True)
        trial(folder, "start", None, sealed, False)
        trials = "A"
    else:
        trial(folder, "start", None, sealed, False)
        trial(folder, "A", "A.inp", expected("A"), True)
        trial(folder, "B", "B.inp", expected("B"), True)
        code, stage, ids, _ = failures["overlap"]
        phsh(folder, "run", "plan.json", "-o", "overlap", "-i", "overlap.inp", code=6,
             error=f"phsh: forbidden: {code} {ids}")
        trial(folder, "A2", "A.inp", expected("A2"), True)
        # the program takes no constant: a changed one is a changed plan
        old = plan_data["constant_hex"]
        (folder / "changed.json").write_text(plan.replace(old, f"{int(old, 16) ^ 1:016x}"))
        phsh(folder, "run", "changed.json", "-o", "constant", code=3, says="the plan was changed after phsh seal")
        trials = "start A B A2, overlap exit 6, changed constant exit 3"

        bad = case["bad"]
        if bad["vr"] > 0:
            trials += f"; bad vr {bad['vr']} NOT POSSIBLE, the program takes -|vr|"
        else:
            other = folder / "bad"
            other.mkdir()
            (other / "atoms.json").write_bytes((folder / "atoms.json").read_bytes())
            files(case, names, other, {"p.inp": start}, l_max=bad["lMax"], vr=bad["vr"])
            code, stage, ids, message = failures["bad"]
            if bad["lMax"] < 1:
                phsh(other, *SEAL, "plan.json", code=3, says="lm: which is not a whole number above 0")
                trials += f"; lm {bad['lMax']} refused by the reader, exit 3, not as {code}"
            else:
                phsh(other, *SEAL, "plan.json", code=3, error=f"phsh: {stage} {code} {ids}: {message}")
                trials += f"; lm {bad['lMax']} refused as in Rust, exit 3"
            check(not (other / "plan.json").exists(), f"{name}: plan after a refusal")
    check(not (folder / "overlap").exists() and not (folder / "constant").exists(), f"{name}: output after a failure")
    print(f"cli {name}: bytes of {trials}" + (f"; renamed {', '.join(changed)}" if changed else ""))

# wrong command lines and files, on the inputs of the surface column. None of them gets to a calculation.
folder = OUT / "column"
atoms = (folder / "atoms.json").read_text()
bulk = (folder / "p.bul").read_text()
inp = (folder / "p.inp").read_text()


def seal_with(file, text, code, says):
    (folder / file).write_text(text)
    args = list(SEAL)
    args[args.index(file.removeprefix("wrong-"))] = file
    phsh(folder, *args, "refused.json", code=code, says=says)


phsh(folder, code=2, says="no command")
phsh(folder, *SEAL, "refused.json", "--foo", code=3, says="option --foo")
phsh(folder, "run", "plan.json", code=2, says="wrong arguments")
phsh(folder, "run", "plan.json", "-o", "A", code=5, says="cannot make")
phsh(folder, "run", "no-plan.json", "-o", "refused", code=2, says="cannot read")
seal_with("wrong-atoms.json", atoms.replace('"O":', '"Xx":'), 3, "O is not in atoms.json")
seal_with("wrong-atoms.json", atoms.replace('"element": "O"', '"element": "Qq"'), 3, "unknown element Qq")
seal_with("wrong-atoms.json", atoms.replace('"v": 1', '"v": 1, "charge": 1'), 3, "charges are not supported")
seal_with("wrong-p.bul", bulk.replace("vr: -9", "vr: -9 2"), 2, "vr: a further number")
seal_with("wrong-p.bul", bulk.replace("ei: 40", "ei: forty"), 2, "ei: a number is missing")
(folder / "other.inp").write_text(inp.replace("po: O ", "po: Ni "))
phsh(folder, "run", "plan.json", "-o", "refused", "-i", "other.inp", code=3, says="other input than the plan")
check(not (folder / "refused.json").exists() and not (folder / "refused").exists(), "output after a refusal")
table = folder / "A" / "O0.phs"
good = table.read_bytes()
table.write_bytes(good.replace(b"e", b"E", 1))
phsh(folder, "check", "A", code=4, says="check failed: O0.phs")
table.write_bytes(good)
phsh(folder, "check", "A")

(OUT / "transcript.txt").write_text(f"{version}\n" + "".join(transcript))
for problem in problems:
    print(f"cli DIFFERENT: {problem}")
print(f"cli: {checks} checks, {len(problems)} not passed")
sys.exit(1 if problems else 0)
