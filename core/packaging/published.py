"""Compares the files of a release with the ones which PyPI hands out now.
python3 packaging/published.py folder [core]     the folder with core and phaseshifts, the files of both projects, which
                                                 publish-to-pypi.yaml made. With "core" only the ones of the library
Exit status 0 only if all are public and equal.
python3 packaging/published.py folder before     before the upload: exit status 0 only if no other file is public
Uploads nothing."""
import hashlib
import json
import subprocess
import sys
import urllib.error
import urllib.request
from pathlib import Path


def public(project, version):
    """SHA-256 of the public files of this version, by the name."""
    request = urllib.request.Request(f"https://pypi.org/pypi/{project}/{version}/json", headers={"User-Agent": "release-check"})
    try:
        with urllib.request.urlopen(request, timeout=60) as answer:
            return {file["filename"]: file["digests"]["sha256"] for file in json.load(answer)["urls"]}
    except urllib.error.HTTPError as error:
        if error.code == 404:  # there is no such version
            return {}
        raise


def compare(folder, there, before=False):
    """Prints a line for each file, and returns how many are not right. Before the upload a file can be missing."""
    files = {file.name: hashlib.sha256(file.read_bytes()).hexdigest() for file in sorted(folder.glob("*"))}
    bad = 0
    if not files:
        sys.exit(f"{folder} has no files of a release")
    for name in sorted(files | there):
        state = ("public and equal" if files.get(name) == there.get(name) else "not public yet" if name not in there
                 else "PUBLIC, BUT NOT IN THIS RELEASE" if name not in files else "PUBLIC, BUT DIFFERENT")
        bad += state != "public and equal" and not (before and state == "not public yet")
        print(f"{name}: {state}")
    return bad


if __name__ == "__main__":
    lines = subprocess.run([sys.executable, Path(__file__).with_name("release.py")], check=True,
                           stdout=subprocess.PIPE, encoding="utf-8").stdout.splitlines()
    names = dict(line.split("=", 1) for line in lines)
    projects = {"core": names["pypi"], "phaseshifts": "phaseshifts"}
    before = sys.argv[2:] == ["before"]
    sys.exit(any([compare(Path(sys.argv[1]) / part, public(projects[part], names["python_version"]), before)
                  for part in (not before and sys.argv[2:]) or projects]))
