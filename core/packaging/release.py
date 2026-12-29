"""Reads the names and the version from the files where they are needed anyway, so that no workflow contains them:
Cargo.toml, python/pyproject.toml and npm/package.json. The Python package phaseshifts in the folder above, which uses this
library, has the same version. Without this folder, as in the archive of the source, it is left out.
python3 packaging/release.py                 checks that all versions agree, and prints names and version
python3 packaging/release.py 2.0.0           also that this is the version
python3 packaging/release.py 2.0.0 publish   also that this is the right repository, branch and event on GitHub
These are the versions of the source. packaging/check_files.py reads the ones of the finished packages.
Needs Python 3.11."""
import json
import os
import re
import sys
import tomllib
from pathlib import Path

root = Path(__file__).parents[1]
crate = tomllib.loads((root / "Cargo.toml").read_text("utf-8"))["package"]
project = tomllib.loads((root / "python/pyproject.toml").read_text("utf-8"))["project"]
npm = json.loads((root / "npm/package.json").read_text("utf-8"))
package = root.parent / "phaseshifts/__init__.py"

wanted = sys.argv[1] if len(sys.argv) > 1 else crate["version"]
versions = {
    "Cargo.toml": crate["version"],
    "python/Cargo.toml": tomllib.loads((root / "python/Cargo.toml").read_text("utf-8"))["package"]["version"],
    "packaging/vcpkg/phaseshifts/vcpkg.json": json.loads(
        (root / "packaging/vcpkg/phaseshifts/vcpkg.json").read_text("utf-8"))["version-semver"],
    "npm/package.json": npm["version"],
}
TAG, NPM = r"--tag v(\S+[\w])", r"/download/v([^/]+)/phaseshifts-(\S+)\.tgz"
for file, patterns in {"README.md": [r"^Version (\S+)\.$", TAG, NPM], "docs/details.md": [r"^Version (\S+)"],
                       "CITATION.cff": [r"^version: (\S+)"], "docs/rust.rst": [TAG], "npm/README.md": [NPM],
                       "docs/javascript.rst": [NPM, r"\.\./npm/phaseshifts-(\S+)\.tgz"],
                       "docs/use_from_c.md": [r"^phaseshifts/(\S+)"]}.items():
    for pattern in patterns:
        found = re.search(pattern, (root / file).read_text("utf-8"), re.M)
        for number, version in enumerate(found.groups() if found else ["nowhere"]):
            versions[f"{file} ({pattern}, {number + 1})"] = version
errors = [f"{file} has the version {version}, not {wanted}" for file, version in versions.items() if version != wanted]
if "version" in project or "version" not in project.get("dynamic", []):
    errors.append("python/pyproject.toml has its own version, it must be the one of python/Cargo.toml: dynamic")

# the same version as PyPI writes it: 2.0.0a1. Other forms are not used here
parts = re.fullmatch(r"(\d+\.\d+\.\d+)(?:-(alpha|beta|rc)\.(\d+))?", wanted)
if not parts:
    errors.append(f"{wanted} is not a version like 2.0.0, 2.0.0-alpha.1, 2.0.0-beta.1 or 2.0.0-rc.1")

python_version = f"{parts[1]}{(parts[2] or '').replace('alpha', 'a').replace('beta', 'b')}{parts[3] or ''}" if parts else ""
if package.exists():
    found = re.search(r'^__version__ = "(.*)"$', package.read_text("utf-8"), re.M)
    if not found or found[1] != python_version:
        errors.append(f"../phaseshifts/__init__.py has the version {found and found[1]}, not {python_version}")

if sys.argv[2:] == ["publish"]:
    if not package.exists():
        errors.append("the Python package phaseshifts is not there")
    # Python compares these exactly. The expressions of a workflow would take MASTER for master
    here = f"{os.environ.get('GITHUB_SERVER_URL')}/{os.environ.get('GITHUB_REPOSITORY')}"
    if crate.get("repository") != here:
        errors.append(f"only the repository in Cargo.toml can publish, {crate.get('repository')}, and this is {here}")
    for name, right in ("GITHUB_REF", "refs/heads/master"), ("GITHUB_EVENT_NAME", "workflow_dispatch"):
        if os.environ.get(name) != right:
            errors.append(f"{name} is {os.environ.get(name)} and not {right}")
elif sys.argv[2:]:
    errors.append(f"unknown argument {sys.argv[2:]}")
if errors:
    sys.exit("\n".join(errors))

print(f"version={wanted}")
print(f"python_version={python_version}")
print(f"crate={crate['name']}")
print(f"pypi={project['name']}")
print(f"npm={npm['name']}")
print(f"publish={'yes' if sys.argv[2:] else 'no'}")
