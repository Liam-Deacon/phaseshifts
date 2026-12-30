"""Compare two saved phase sets without running the solver."""

import re
from pathlib import Path

from phaseshifts import dftatom as da, provenance as p


def _verified(folder, side):
    def require(valid):
        if not valid:
            raise ValueError

    try:
        r = p.verify_record(folder)
        x = r["inputs"].copy()
        lib, app, numpy = x.pop("provider"), x.pop("backend"), x.pop("numpy_version")
        p._validate(x)
        p._fields(lib, ("name", "version", "sha256"))
        require(app == dict(name="core", version=app["version"]))
        require(lib["name"] == "phaseshifts-core" and re.fullmatch(p._HEX, lib["sha256"]))
        require(all(v.strip() for v in (lib["version"], app["version"], numpy)))
        for a in x["atoms"].values():
            z, model, cfg = a["Z"], a["model"], a["configuration"]
            fields = "Z model configuration exchange exchange_factor correlation density".split()
            p._fields(a, fields + (["labels"] if model == "imported" else []))
            require(1 <= z <= 103 and all(float(q).is_integer() for n, l, q in cfg))
            da._identity(dict(da._ATOM, **a, element=da.ELEMENTS[z].symbol, electrons=z, net_charge=0, occupations=cfg))
            if model == "imported":
                require(a["labels"] == "declared, not checked" and re.fullmatch(p._HEX, a["density"]))
                require(a["exchange_factor"] is None or type(a["exchange_factor"]) in (int, float))
            else:
                require(a["density"] is None and all(type(q) is float for _, _, q in cfg))
                require((a["exchange"], a["exchange_factor"], a["correlation"]) == p._MODELS[model])
        notes = r["warnings"]
        require(isinstance(notes, list) and all(isinstance(w, str) for w in notes))
        errors = {f["file"]: f["max_difference_rad"] for f in r["files"]}
        require(all(type(e) is float and 0 <= e <= p._EQUIVALENT for e in errors.values()))
        data = {name: (Path(folder) / name).read_bytes() for name in errors}
        identity = dict(schema=r["schema"], key_version=p.KEY_VERSION, inputs=r["inputs"])
        require(p._record(identity, data, errors, notes)["record_sha256"] == r["record_sha256"])
        return dict(r["inputs"], warnings=notes)
    except (OSError, ValueError, TypeError, KeyError, AttributeError, IndexError, RecursionError, OverflowError):
        pass  # The original error can name private folders. Raise a new one outside, without its context.
    raise ValueError(f"Cannot verify the {side} phase set. Check its record and files.")


def _changes(a, b, prefix=""):
    for i, k in enumerate(sorted(a.keys() | b.keys())):
        path = f"{prefix}[{i}]" if prefix in ("sites", "bulk.sites", "atoms") else f"{prefix}.{k}".lstrip(".")
        if isinstance(a.get(k), dict) and isinstance(b.get(k), dict):
            yield from _changes(a[k], b[k], path)
        elif path in ("sites", "bulk.sites"):
            yield from _changes(dict(enumerate(a[k])), dict(enumerate(b[k])), path)
        elif k not in a or k not in b or p._canonical(a[k]) != p._canonical(b[k]):
            yield path


def compare_records(left: p._Path, right: p._Path) -> list[str]:
    """List changed field names in verified records, preserving written units."""
    return list(_changes(_verified(left, "first"), _verified(right, "second")))
