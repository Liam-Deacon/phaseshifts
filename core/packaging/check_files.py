"""Looks into finished packages: is the name, the version, the description, each licence text and each library in them?
Of the Python package phaseshifts, which has no library in it, only the name, the version, the description and the
dependency on this library. tools/check_archives.py in the folder above looks at its content.
Each file which packaging/licenses.py makes must be in the package, in any folder, with this name and content (npm has
its own names). The machine code of the libraries must be for the system in the name of the package.
python3 packaging/check_files.py [--sums file] package ...
    A package is a wheel, the source archive for Python, a crate, a package for npm, an archive for C or the folder of
    one. With --sums it writes the SHA-256 of each file into this file, if all are right.
python3 packaging/check_files.py --built-here package
    For a wheel or an archive for C which nobody uploads: it can be from any version of Rust, and on Linux pip names a
    wheel only linux_x86_64.
python3 packaging/check_files.py --complete [--sums file] folder
    The folders core, phaseshifts, c, crate and npm of this folder have exactly the files of one release, and each is right.
The right values are the ones of this source. Needs Python 3.11, and cargo for the licence texts of the crates. Without
cargo the variable LICENSES can name a folder which packaging/licenses.py made for the same library."""
import argparse
import hashlib
import json
import os
import platform
import re
import subprocess
import sys
import tarfile
import tempfile
import tomllib
import zipfile
from email.parser import BytesParser
from itertools import product
from pathlib import Path

root = Path(__file__).resolve().parents[1]
names = dict(line.split("=", 1) for line in subprocess.run(
    [sys.executable, root / "packaging/release.py"], check=True, stdout=subprocess.PIPE, encoding="utf-8"
).stdout.splitlines())
version, python_version = names["version"], names["python_version"]
python_name = re.sub(r"[-_.]+", "_", names["pypi"]).lower()  # in file names
module = tomllib.loads((root / "python/pyproject.toml").read_text("utf-8"))["tool"]["maturin"]["module-name"]
WHEELS = {"manylinux.*_x86_64": "linux-x86_64", "manylinux.*_aarch64": "linux-aarch64",
          "musllinux.*_x86_64": "musl-x86_64", "musllinux.*_aarch64": "musl-aarch64",
          "win_amd64": "windows-x86_64", "win_arm64": "windows-aarch64",
          "macosx.*_arm64": "macos-aarch64", "macosx.*_x86_64": "macos-x86_64"}
C = ["linux-x86_64.tar.gz", "linux-aarch64.tar.gz", "windows-x86_64.zip", "macos-aarch64.tar.gz",
     "macos-x86_64.tar.gz"]
major, number = version.split(".")[0], version.split("-")[0]
LIBRARIES = {
    "linux": ["lib/libphaseshifts.a", "lib/libphaseshifts.so", f"lib/libphaseshifts.so.{major}",
              f"lib/libphaseshifts.so.{number}"],
    "macos": ["lib/libphaseshifts.a", "lib/libphaseshifts.dylib", f"lib/libphaseshifts.{major}.dylib",
              f"lib/libphaseshifts.{number}.dylib"],
    "windows": ["lib/phaseshifts.lib", "lib/phaseshifts.dll.lib", "bin/phaseshifts.dll"],
}
VERSION = rb"(\d+\.\d+\.\d+(?:[-+][\w.+-]*\w)?)"  # in paths and in licence texts
texts_of = {}


def words(text):
    return b" ".join(text.split())


def licences(manifest):
    """The texts which must be in a package with the compiled library of this Cargo.toml."""
    if manifest not in texts_of:
        with tempfile.TemporaryDirectory() as folder:
            source = os.environ.get("LICENSES", folder)
            if source == folder:
                subprocess.run([sys.executable, "packaging/licenses.py", folder, manifest], cwd=root, check=True,
                               stdout=subprocess.DEVNULL)
            texts = {file.name: words(file.read_bytes()) for file in Path(source).iterdir()}
        if "rust-standard-library.html" not in texts or len(texts) < 2:
            sys.exit(f"{source} is not a complete folder of packaging/licenses.py")
        texts_of[manifest] = texts
    return texts_of[manifest]


def machines(data):
    """For which systems the machine code of this library is, for example {"linux-x86_64"}. Reads only the numbers in
    the headers of ELF, Mach-O and PE files. musl is Linux without libc.so.6, the one of glibc."""
    def number(at, size=2):
        return int.from_bytes(data[at:at + size], "little")

    def cpu(x86_64, aarch64, value):
        return "x86_64" if value == x86_64 else "aarch64" if value == aarch64 else "unknown"

    if data.startswith(b"\x7fELF"):
        shared = number(16) == 3
        system = "musl" if shared and b"\0libc.so.6\0" not in data else "linux"
        return {f"{system}-{cpu(62, 183, number(18))}"}
    if data.startswith(b"\xcf\xfa\xed\xfe"):
        return {f"macos-{cpu(0x1000007, 0x100000c, number(4, 4))}"}
    if data.startswith(b"!<arch>\n"):  # a static library, or the one which Windows needs for a DLL
        found, at = set(), 8
        while at + 60 <= len(data):
            name, size = data[at:at + 16].rstrip(), int(data[at + 48:at + 58])
            member = data[at + 60:at + 60 + size]
            if name.startswith(b"#1/"):  # macOS writes a long name before the content
                name, member = member[:int(name[3:])], member[int(name[3:]):]
            if name not in (b"/", b"//", b"/SYM64/") and not name.startswith((b"/<", b"__.SYMDEF")):
                found |= machines(member)
            at += 60 + size + size % 2
        return found
    if data.startswith(b"MZ"):
        at = number(60, 4) + 4
    else:  # an object for Windows, or an entry for a function of a DLL
        at = 6 if data.startswith(b"\0\0\xff\xff") else 0
    return {f"windows-{cpu(0x8664, 0xaa64, number(at))}"}


def contents(package):
    """All files of a package with their bytes, without the folder which contains all of them. Follows links."""
    if package.is_dir():
        return {x.relative_to(package).as_posix(): x.read_bytes() for x in package.rglob("*") if x.is_file()}
    if package.suffix in (".whl", ".zip"):
        with zipfile.ZipFile(package) as archive:
            files = {name: archive.read(name) for name in archive.namelist() if not name.endswith("/")}
    else:
        with tarfile.open(package) as archive:
            files = {}
            for x in archive:
                if x.isfile() or x.issym():
                    try:
                        files[x.name] = archive.extractfile(x).read()
                    except KeyError:  # a link to a file which is not there
                        files[x.name] = b""
    if package.suffix == ".whl":
        return files
    if len({name.split("/")[0] for name in files}) != 1:
        return {}  # then everything is missing
    return {name.split("/", 1)[1]: data for name, data in files.items()}


def faults(package):
    """What is wrong with this package, as a list of texts."""
    try:
        files, found = contents(package), []
    except (OSError, tarfile.TarError, zipfile.BadZipFile) as error:
        return [f"cannot be read: {error}".splitlines()[0]]

    def equal(what, value, right):
        if value != right:
            found.append(f"{what} is {value!r} and not {right!r}")

    def need(*wanted):
        found.extend(f"{name} is missing or empty" for name in wanted if not files.get(name))

    def need_machine(platform, *libraries, other=None):
        for name in libraries:
            if files.get(name) and machines(files[name]) not in ({platform}, {other}):
                found.append(f"{name} is for {' and '.join(sorted(machines(files[name]))) or 'no system'}, not {platform}")

    def need_licences(manifest, npm=False):
        inside = {(name.split("/")[-1], words(data)) for name, data in files.items()}
        wanted = {"LICENSE": words((root / "LICENSE").read_bytes())} | (licences(manifest) if manifest else {})
        if npm:  # other names, and only the parts of the standard library which are in the module
            wanted = {re.sub(r"^(.+?)-[0-9].*", r"LICENSE-\1.txt", name): text for name, text in wanted.items()
                      if not name.startswith("rust-standard-library")}
            wanted["LICENSE-runtime.txt"] = words((root / "npm/LICENSE-runtime.txt").read_bytes())
        found.extend(f"the licence text {name} is missing or different, see packaging/licenses.py"
                     for name, text in wanted.items() if (name, text) not in inside)

    def need_versions(notices):
        """The module says which Rust built it, and paths in it name the crates of Rust. The notices are for these."""
        wasm = files.get("dist/core.wasm", b"")
        inside = {(b"Rust", x) for x in re.findall(rb"\x05rustc[\0-\x7f]" + VERSION, wasm) or [b"?"]}
        inside |= set(re.findall(rb"/([\w-]+)-" + VERSION + rb"/src/", wasm))
        said = set(re.findall(rb"([\w-]+) " + VERSION, words(notices)))
        for name, x in sorted(inside):
            own = f"LICENSE-{name.decode()}.txt" in files  # need_licences looks at these
            if not own and {b for a, b in said if a == name} != {x}:
                found.append(f"LICENSE-runtime.txt is not for {name.decode()} {x.decode()}, which is in core.wasm: "
                             "see docs/release.md")

    def need_texts(manifest, *libraries):
        """Paths in the libraries name the commit of Rust and crates, also the ones of its standard library. The licence
        texts must be for these."""
        if arguments.built_here:
            return
        inside, texts = b"".join(files.get(name, b"") for name in libraries), licences(manifest)
        more = texts["rust-standard-library-more.txt"]
        named = set(re.findall(rb"[\w.+-]+", texts["rust-standard-library.html"]))
        named |= {b"-".join(x) for x in re.findall(rb"([\w-]+) " + VERSION, more)}
        commits = {x[:9] for x in re.findall(rb"/rustc/([0-9a-f]{40})", inside)}
        if not commits:
            found.append("no library names its Rust")
        found.extend(f"rust-standard-library-more.txt is not for the Rust {x.decode()}, see docs/release.md"
                     for x in commits if x not in more)
        for x in sorted({b"-".join(x) for x in re.findall(rb"[/\\]([\w-]+)-" + VERSION + rb"[/\\]src[/\\]", inside)}):
            if x not in named and not any(name.startswith(x.decode() + "-") for name in texts):
                found.append(f"no licence text names {x.decode()}, see docs/release.md")

    def metadata(file, name=names["pypi"], readme=root / "python/README.md"):
        need(file)
        data = BytesParser().parsebytes(files.get(file, b""))
        equal("the name", data["Name"], name)
        equal("the version", data["Version"], python_version)
        if words(data.get_payload(decode=True)) != words(readme.read_bytes()):
            found.append(f"the description is not {readme.relative_to(root.parent).as_posix()}")
        return data

    def package_above(file):
        """The Python package phaseshifts. pip must take a library with this first number."""
        data = metadata(file, "phaseshifts", root.parent / "README.md")
        library = [text.replace(" ", "") for text in data.get_all("Requires-Dist", []) if text.startswith(names["pypi"])]
        limits = [set(re.match(rf"{names['pypi']}([^;]*)", text)[1].split(",")) for text in library]
        equal("the versions of the library which it takes", limits, [{f">={major}.0", f"<{int(major) + 1}"}])

    archive = re.fullmatch(rf"phaseshifts-c-{re.escape(version)}-({'|'.join(map(re.escape, C))})", package.name)
    if package.name == f"phaseshifts-{python_version}-py3-none-any.whl":
        package_above(f"phaseshifts-{python_version}.dist-info/METADATA")
    elif package.suffix == ".whl":
        equal("the start of the file name", package.name.split("-")[:2], [python_name, python_version])
        metadata(f"{python_name}-{python_version}.dist-info/METADATA")
        need(f"{module}/__init__.pyi")
        equal("the mark for types, py.typed,", f"{module}/py.typed" in files, True)
        compiled = [name for name in files if re.fullmatch(rf"{module}/{module}\..*(so|pyd)", name)]
        if len(compiled) != 1:
            found.append("the compiled module is missing")
        python, abi, systems = (part.split(".") for part in package.stem.split("-")[2:])
        tags = BytesParser().parsebytes(files.get(f"{python_name}-{python_version}.dist-info/WHEEL", b""))
        equal("the list of systems in WHEEL", sorted(tags.get_all("Tag", [])),
              sorted(map("-".join, product(python, abi, systems))))
        tag, other = ".".join(systems), None
        system = next((x for name, x in WHEELS.items() if re.fullmatch(name, tag)), "a known system")
        if arguments.built_here and tag in ("linux_x86_64", "linux_aarch64"):  # the same name for glibc and musl
            system, other = tag.replace("_", "-", 1), tag.replace("linux_", "musl-")
        need_machine(system, *compiled, other=other)
        need_licences("python/Cargo.toml")
        need_texts("python/Cargo.toml", *compiled)
    elif package.name == f"{python_name}-{python_version}.tar.gz":
        metadata("PKG-INFO")
        need("Cargo.lock", "pyproject.toml", "python/Cargo.toml", "python/src/lib.rs", "src/lib.rs")
        need_licences("python/Cargo.toml")
    elif package.name == f"phaseshifts-{python_version}.tar.gz":
        package_above("PKG-INFO")
    elif package.name == f"{names['crate']}-{version}.crate":
        manifest = tomllib.loads(files.get("Cargo.toml", b"").decode()).get("package", {})
        equal("the name", manifest.get("name"), names["crate"])
        equal("the version", manifest.get("version"), version)
        need("Cargo.lock", "README.md", "src/lib.rs", "include/phaseshifts.h")
        need_licences(None)
        same = {}
        for name, data in files.items():
            if not name.endswith("LICENSE"):  # the package for npm needs its own
                same.setdefault(data, []).append(name)
        found.extend(f"{' and '.join(sorted(names))} are the same file" for data, names in same.items()
                     if data and len(names) > 1)
    elif package.suffix == ".tgz":
        manifest = json.loads(files.get("package.json", b"{}"))
        equal("the name", manifest.get("name"), names["npm"])
        equal("the version", manifest.get("version"), version)
        need("README.md", "dist/index.js", "dist/index.d.ts")
        if not files.get("dist/core.wasm", b"").startswith(b"\0asm"):
            found.append("the WebAssembly module dist/core.wasm is missing")
        need_licences("Cargo.toml", npm=True)
        need_versions((root / "npm/LICENSE-runtime.txt").read_bytes())
    elif archive or package.is_dir():
        system = archive[1].split("-")[0] if archive else {"Darwin": "macos", "Linux": "linux"}.get(
            platform.system(), "windows")
        need(*LIBRARIES[system])
        if archive:
            need_machine(archive[1].split(".")[0], *LIBRARIES[system])
        need("share/phaseshifts/phaseshifts-config.cmake", "share/phaseshifts/phaseshifts-config-version.cmake",
             "share/doc/phaseshifts/c.md", "share/doc/phaseshifts/example/CMakeLists.txt")
        if files.get("include/phaseshifts.h") != (root / "include/phaseshifts.h").read_bytes():
            found.append("the header is not the one of this source")
        text = files.get("lib/pkgconfig/phaseshifts.pc", b"").decode()
        equal("the version in phaseshifts.pc", re.findall(r"^Version: (.*?)\r?$", text, re.M), [version])
        need_licences("Cargo.toml")
        need_texts("Cargo.toml", *LIBRARIES[system])
    else:
        found.append(f"this is no package of version {version}")
    return found


def not_complete(folder):
    """The files which are missing or too many in the folder of a release."""
    start = rf"core/{python_name}-{re.escape(python_version)}"
    wanted = [rf"{start}-cp39-abi3-{system}\.whl" for system in WHEELS] + [rf"{start}\.tar\.gz"]
    wanted += [re.escape(f"phaseshifts/phaseshifts-{python_version}{end}") for end in ("-py3-none-any.whl", ".tar.gz")]
    wanted += [re.escape(f"c/phaseshifts-c-{version}-{system}") for system in C] + [r"crate/.*\.crate", r"npm/.*\.tgz"]
    there = [file.relative_to(folder).as_posix() for file in packages]
    for name in wanted:
        count = sum(bool(re.fullmatch(name, file)) for file in there)
        if count != 1:
            yield f"{count} files instead of one: {name}"
    for file in there:
        if not any(re.fullmatch(name, file) for name in wanted):
            yield f"{file} does not belong to this release"


parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
parser.add_argument("--complete", action="store_true")
parser.add_argument("--built-here", action="store_true")
parser.add_argument("--sums")
parser.add_argument("packages", nargs="+", type=Path)
arguments = parser.parse_args()
if arguments.built_here and (arguments.sums or arguments.complete):
    parser.error("--built-here is not for files which will be uploaded")

packages, folder, bad = arguments.packages, None, []
if arguments.complete:
    folder, = packages
    packages = sorted(file for file in folder.rglob("*") if file.is_file())
    bad += not_complete(folder)
for package in packages:
    found = faults(package)
    bad += [f"{package}: {fault}" for fault in found]
    if not found:
        print(f"{package}: right")
if bad:
    sys.exit("\n".join(bad))
if arguments.sums:
    with open(arguments.sums, "w", encoding="utf-8", newline="\n") as sums:
        for package in packages:
            name = package.relative_to(folder).as_posix() if folder else package.name
            print(f"{hashlib.sha256(package.read_bytes()).hexdigest()}  {name}", file=sums)
