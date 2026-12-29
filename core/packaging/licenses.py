"""Copies the licence texts of everything which is inside of the compiled library into a folder: the crates
(not the ones which only run while compiling) and the standard library of Rust.
python3 packaging/licenses.py folder [Cargo.toml of the library]"""
import json
import shutil
import subprocess
import sys
from pathlib import Path


def output(*command):
    return subprocess.run(command, check=True, stdout=subprocess.PIPE, encoding="utf-8").stdout


out = Path(sys.argv[1])
manifest = sys.argv[2] if len(sys.argv) > 2 else "Cargo.toml"
shutil.rmtree(out, ignore_errors=True)
out.mkdir(parents=True)

tree = json.loads(output("cargo", "metadata", "--locked", "--format-version", "1", "--manifest-path", manifest))
packages = {package["id"]: package for package in tree["packages"]}
uses = {node["id"]: node["deps"] for node in tree["resolve"]["nodes"]}
inside, new = set(), [tree["resolve"]["root"]]
while new:
    package = new.pop()
    if package not in inside and "proc-macro" not in packages[package]["targets"][0]["kind"]:
        inside.add(package)
        new += [use["pkg"] for use in uses[package] if any(kind["kind"] is None for kind in use["dep_kinds"])]

for package in (packages[i] for i in sorted(inside - set(tree["workspace_members"]))):
    folder = Path(package["manifest_path"]).parent
    texts = [f for f in folder.iterdir() if f.name.upper().startswith(("LICEN", "COPY", "NOTICE", "UNLICENSE"))]
    if not texts:
        sys.exit(f"{package['name']} {package['version']} has no licence text")
    for text in texts:
        shutil.copyfile(text, out / f"{package['name']}-{package['version']}-{text.name}")

# rustup installs it with each version of Rust, the packages of some systems leave it out
library = list(Path(output("rustc", "--print", "sysroot").strip()).glob("share/doc/*/COPYRIGHT-library.html"))
if not library:
    sys.exit("this Rust has no licence texts of its standard library: take the one of rustup")
shutil.copyfile(library[0], out / "rust-standard-library.html")
more = "rust-standard-library-more.txt"  # what this page leaves out
shutil.copyfile(Path(__file__).with_name(more), out / more)
print(*sorted(f.name for f in out.iterdir()), sep="\n")
