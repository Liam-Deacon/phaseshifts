"""Proves that each check of the packages and of a release can fail: breaks one thing in a finished package or in a copy
of the source and expects the right message. Exit status 0 if all do. Uploads nothing and needs no network.
python3 packaging/can_fail.py folder-for-the-copies wheel source-archive crate npm-archive archive-for-C \\
    wheel-of-phaseshifts source-archive-of-phaseshifts
The packages of this source and this system, docs/release.md has the commands. Before it: tests/interfaces/check.sh.
Needs also what packaging/check.sh needs."""
import fnmatch
import io
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import zipfile
from pathlib import Path

root = Path(__file__).resolve().parents[1]
work = Path(sys.argv[1]).resolve() / "phaseshifts-packaging-can-fail"
wheel, source_archive, crate, npm, c_archive, *above = (Path(name).resolve() for name in sys.argv[2:9])
bad = count = 0


def expect(what, message, *command, cwd=root, **variables):
    """Runs the command. Message None: it must pass. Otherwise it must fail and say this."""
    global bad, count
    run = subprocess.run([str(x) for x in command], cwd=cwd, env=os.environ | variables, text=True,
                         stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
    right = run.returncode == 0 if message is None else run.returncode != 0 and message in run.stdout
    count += 1
    bad += not right
    print(f"{'ok ' if right else 'BAD'} {what}: {'passes' if run.returncode == 0 else 'fails'}"
          f"{f', {message}' if message and right else ''}", flush=True)
    if not right:
        print(run.stdout[-1500:])


FIRST = "first"


def once(text, old, new):
    """The text with one change. The old one must be there exactly once."""
    assert text.count(old) == 1, (text.count(old), old)
    return text.replace(old, new)


def changed(package, *edits, name=None, rename=lambda name: name):
    """A copy of the package. An edit is (files, None) to delete them, (files, None, all), (files, old, new), where the
    old text must be there exactly once, or (files, old, new, FIRST), where it can be there more often."""
    out = work / (name or package.name)
    zipped = package.suffix in (".whl", ".zip")
    if zipped:
        with zipfile.ZipFile(package) as old:
            files = [(x, old.read(x)) for x in old.infolist() if not x.is_dir()]
    else:
        with tarfile.open(package) as old:
            files = [(x, old.extractfile(x).read() if x.isfile() else b"") for x in old if not x.isdir()]
    found = dict.fromkeys(edits, 0)
    new = zipfile.ZipFile(out, "w") if out.suffix in (".whl", ".zip") else tarfile.open(out, "w:gz")
    with new:
        for info, data in files:
            path = info.filename if zipped else info.name
            keep = True
            for edit in edits:
                if fnmatch.fnmatch(path, edit[0]):
                    keep = keep and edit[1:] != (None,)
                    if edit[1] is None:
                        found[edit] += 1
                        data = edit[2] if len(edit) == 3 else data
                    else:
                        found[edit] += data.count(edit[1])
                        data = data.replace(edit[1], edit[2], 1)
            path = rename(path) if keep else None
            if path and out.suffix in (".whl", ".zip"):
                new.writestr(path, data)
            elif path:
                info.name, info.size = path, len(data)
                new.addfile(info, io.BytesIO(data))
    for edit, count in found.items():  # an edit which changes nothing, or something else, proves nothing
        assert count == 1 or count and (edit[1] is None or edit[3:] == (FIRST,)), (package.name, count, edit)
    return out


module = "*.pyd" if sys.platform == "win32" else "*.so"
with zipfile.ZipFile(wheel) as archive:  # the commit of Rust in the paths of its library
    RUST = re.search(rb"/rustc/[0-9a-f]{40}", archive.read(fnmatch.filter(archive.namelist(), module)[0]))[0]


def library(platform, static=False, rust=RUST):
    """The start of a library for this system and a path of Rust, so much as packaging/check_files.py reads."""
    system, cpu = platform.split("-")
    first = cpu == "x86_64"
    if system == "macos":
        data = b"\xcf\xfa\xed\xfe" + (0x1000007 if first else 0x100000c).to_bytes(4, "little")
    elif system == "windows":
        machine = (0x8664 if first else 0xaa64).to_bytes(2, "little")
        data = machine if static else b"MZ" + bytes(58) + (64).to_bytes(4, "little") + b"PE\0\0" + machine
    else:
        data = b"\x7fELF" + bytes(12) + bytes([1 if static else 3, 0, 62 if first else 183, 0])
        data += b"\0libc.so.6\0" if system == "linux" and not static else b""
    data += rust
    return f"!<arch>\n{'a.o/':48}{len(data):<10}`\n".encode() + data if static else data


def look(what, message, *arguments, source=root):
    expect(what, message, sys.executable, source / "packaging/check_files.py", *arguments)


shutil.rmtree(work, ignore_errors=True)
copy = work / "source"
for file in subprocess.run(["git", "ls-files", "--cached", "--others", "--exclude-standard"], cwd=root, check=True,
                           stdout=subprocess.PIPE, text=True).stdout.splitlines():
    (copy / file).parent.mkdir(parents=True, exist_ok=True)
    shutil.copy(root / file, copy / file, follow_symlinks=False)
init = work / "phaseshifts/__init__.py"  # the Python package in the folder above, only what the checks read of it
init.parent.mkdir()
for file in "phaseshifts/__init__.py", "README.md":
    shutil.copy(root.parent / file, work / file)
release = [sys.executable, copy / "packaging/release.py"]
version = json.loads((root / "packaging/vcpkg/phaseshifts/vcpkg.json").read_text())["version-semver"]


def edited(file, old, new, *check, **variables):
    """One more change in the copy of the source, only for one check."""
    path = copy / file
    text = path.read_text("utf-8")
    path.write_text(once(text, old, new), "utf-8")
    expect(f"{file}: {old!r} -> {new!r}", *check, **variables)
    path.write_text(text, "utf-8")


print("--- the versions of the source")
expect("nothing changed", None, *release, version)
expect("another version", "not 9.9.9", *release, "9.9.9")
for file in "Cargo.toml", "python/Cargo.toml", "packaging/vcpkg/phaseshifts/vcpkg.json", "docs/details.md", "CITATION.cff", \
        "docs/rust.rst", "docs/use_from_c.md", "npm/package.json":
    edited(file, version, "9.9.9", "has the version", *release)
TAG, NPM = f"/v{version}/phaseshifts-", f"{version}/phaseshifts-{version}.tgz"  # in the address of the package for JavaScript
for file, before in (("README.md", "\nVersion "), ("README.md", "--tag v"), ("docs/javascript.rst", "/npm/phaseshifts-")):
    edited(file, before + version, before + "9.9.9", "has the version", *release)
for file in "README.md", "npm/README.md", "docs/javascript.rst":
    edited(file, TAG, "/v9.9.9/phaseshifts-", "has the version", *release)
    edited(file, NPM, f"{version}/phaseshifts-9.9.9.tgz", "has the version", *release)
edited("../phaseshifts/__init__.py", f'"{version}"', '"9.9.9"', "phaseshifts/__init__.py has the version 9.9.9", *release)
edited("python/pyproject.toml", "[project]\n", '[project]\nversion = "9.9.9"\n', "has its own version", *release)

print("--- who can publish")
here = dict(GITHUB_SERVER_URL="https://github.com", GITHUB_REPOSITORY="Liam-Deacon/phaseshifts",
            GITHUB_REF="refs/heads/master", GITHUB_EVENT_NAME="workflow_dispatch")
publish = [*release, version, "publish"]
expect("everything is right", None, *publish, **here)
for name, value in (("GITHUB_REF", "refs/heads/MASTER"), ("GITHUB_REF", "refs/heads/other"), ("GITHUB_REF", "refs/tags/master"),
                    ("GITHUB_REPOSITORY", "liam-deacon/phaseshifts"), ("GITHUB_REPOSITORY", "fork/phaseshifts"),
                    ("GITHUB_EVENT_NAME", "pull_request")):
    message = {"GITHUB_REPOSITORY": "only the repository"}.get(name, name)
    expect(f"{name}={value}", message, *publish, **here | {name: value})
edited("Cargo.toml", 'repository = "', 'homepage = "', "only the repository", *publish, **here)
init.rename(work / "away")
expect("the library alone", None, *release)
expect("the library alone cannot be published", "the Python package phaseshifts is not there", *publish, **here)
(work / "away").rename(init)

print("--- the packages")
look("nothing changed", None, wheel, source_archive, crate, npm, c_archive, *above)
with zipfile.ZipFile(wheel) as archive:
    texts = [name for name in archive.namelist() if "/licenses/" in name]
for text in texts:
    look(f"wheel without {text.split('/')[-1]}", "the licence text", changed(wheel, (text, None)))
python_version = wheel.name.split("-")[1].encode()
METADATA, PKG = "*.dist-info/METADATA", "*/PKG-INFO"
look("wheel with a cut licence", "the licence text libm", changed(wheel, ("*/licenses/libm-*", b"Permission", b"")))
look("wheel with another version", "the version is '9.9.9'",
     changed(wheel, (METADATA, b"\nVersion: " + python_version, b"\nVersion: 9.9.9")))
look("wheel with another version in the name", "the start of the file name",
     changed(wheel, name=wheel.name.replace(python_version.decode(), "9.9.9")))
look("wheel with another name", "the name is", changed(wheel, (METADATA, b"\nName: ", b"\nName: x")))
look("wheel with another description", "description", changed(
    wheel, (METADATA, b"\n\n" + (root / "python/README.md").read_bytes()[:20], b"\n\n# x")))
look("wheel without types", "__init__.pyi", changed(wheel, ("*/__init__.pyi", None)))
look("wheel without the module", "the compiled module", changed(wheel, ("*.so", None) if sys.platform != "win32" else ("*.pyd", None)))
look("wheel with the name of another system", "the list of systems in WHEEL", changed(
    wheel, name="-".join(wheel.name.split("-")[:4]) + "-musllinux_1_2_x86_64.whl"))
TAGS = "*.dist-info/WHEEL"


def other_wheel(platform, tags, inside=None, **rust):
    """A wheel for another system. The machine code is only the start of a library, for the platform `inside`."""
    text = "Wheel-Version: 1.0\n" + "".join(f"Tag: cp39-abi3-{tag}\n" for tag in tags.split("."))
    return changed(wheel, (TAGS, None, text.encode()), (module, None, library(inside or platform, **rust)),
                   name="-".join(wheel.name.split("-")[:4]) + f"-{tags}.whl")


systems = {"linux-x86_64": "manylinux_2_17_x86_64.manylinux2014_x86_64", "musl-x86_64": "musllinux_1_2_x86_64",
           "linux-aarch64": "manylinux_2_17_aarch64.manylinux2014_aarch64", "musl-aarch64": "musllinux_1_2_aarch64",
           "windows-x86_64": "win_amd64", "windows-aarch64": "win_arm64", "macos-aarch64": "macosx_11_0_arm64",
           "macos-x86_64": "macosx_10_12_x86_64"}
for platform, tags in systems.items():
    look(f"wheel for {platform}", None, other_wheel(platform, tags))
    system, cpu = platform.split("-")
    for inside in [f"{system}-{'aarch64' if cpu == 'x86_64' else 'x86_64'}"] + [
            f"{'musl' if system == 'linux' else 'linux'}-{cpu}"] * (system in ("linux", "musl")):
        look(f"wheel for {platform} with a library for {inside}", f"is for {inside}, not {platform}",
             other_wheel(platform, tags, inside))
for platform in "linux-x86_64", "musl-x86_64", "linux-aarch64", "musl-aarch64":
    tag = "linux_" + platform.split("-")[1]
    own = other_wheel(platform, tag)
    look(f"wheel which pip built, {platform}", None, "--built-here", own)
    look(f"the same to upload, {platform}", f"is for {platform}, not a known system", own)
look("checksums for a wheel which pip built", "not for files which will be uploaded", "--built-here", "--sums",
     work / "sums", own)
look("wheel which pip built, with a library for Intel", "is for linux-x86_64, not linux-aarch64", "--built-here",
     other_wheel("linux-aarch64", "linux_aarch64", "linux-x86_64"))
# a library has many paths of Rust, one other is enough. With the same length, for the static library
new_rust = RUST, b"/rustc/" + 40 * b"0", FIRST
new_crate = RUST, b"/addr2line-9.9.9/src/".ljust(47, b"-"), FIRST
look("wheel of a newer Rust", "is not for the Rust 000000000", changed(wheel, (module, *new_rust)))
look("wheel with a newer crate of Rust", "no licence text names addr2line-9.9.9", changed(wheel, (module, *new_crate)))
look("the same for no upload", None, "--built-here", changed(wheel, (module, *new_rust), (module, *new_crate)))
look("wheel which does not say its Rust", "no library names its Rust", other_wheel(
    "linux-x86_64", systems["linux-x86_64"], rust=b""))
look("source archive with another version", "the version is '9.9.9'",
     changed(source_archive, (PKG, b"\nVersion: " + python_version, b"\nVersion: 9.9.9")))
core = (root / "README.md").read_bytes()
look("source archive with the description of the core", "description",
     changed(source_archive, (PKG, (root / "python/README.md").read_bytes(), core)))
look("source archive without a licence", "the licence text pyo3", changed(source_archive, ("*/licenses/pyo3-[0-9]*", None)))
look("source archive without the core", "src/lib.rs", changed(source_archive, ("*[0-9]/src/lib.rs", None)))
look("crate with another version", "the version is '9.9.9'",
     changed(crate, ("*/Cargo.toml", f'version = "{version}"'.encode(), b'version = "9.9.9"')))
look("crate without a licence", "the licence text LICENSE", changed(crate, ("*/LICENSE", None)))
look("crate without the header", "phaseshifts.h is missing", changed(crate, ("*/include/phaseshifts.h", None)))
look("crate with a file twice", "CITATION.cff and README.md are the same file", changed(
    crate, ("phaseshifts-core-[0-9.a-z-]*/CITATION.cff", None, (root / "README.md").read_bytes())))
with (zipfile.ZipFile if c_archive.suffix == ".zip" else tarfile.open)(c_archive) as archive:
    inside = archive.namelist() if c_archive.suffix == ".zip" else [x.name for x in archive if not x.isdir()]
for file in inside:
    if re.search(r"/(lib|bin)/[^/]*\.(a|so|dylib|lib|dll)[.0-9]*$", file):
        look(f"archive for C without {file.split('/', 1)[1]}", "is missing", changed(c_archive, (file, None)))
    elif "/licenses/" in file:
        look(f"archive for C without {file.split('/')[-1]}", "the licence text", changed(c_archive, (file, None)))
static = "*/lib/phaseshifts.lib" if sys.platform == "win32" else "*/lib/libphaseshifts.a"
look("archive for C of a newer Rust", "is not for the Rust 000000000", changed(c_archive, (static, *new_rust)))
look("archive for C with a newer crate of Rust", "no licence text names addr2line-9.9.9", changed(
    c_archive, (static, *new_crate)))
look("archive for C with version 2.9.9", "the version in phaseshifts.pc is ['2.9.9']",
     changed(c_archive, ("*.pc", b"\nVersion: " + version.encode(), b"\nVersion: 2.9.9")))
look("archive for C with an old header", "the header is not", changed(
    c_archive, ("*/phaseshifts.h", b"define PHASESHIFTS_INTERFACE ", b"define PHASESHIFTS_INTERFACE 1")))
look("archive for C of an old version", "no package of version", changed(
    c_archive, name=c_archive.name.replace(version, "1.9.0")))

print("--- the package for npm")
for file in "LICENSE", "LICENSE-libm.txt", "LICENSE-runtime.txt":
    look(f"no {file}", f"the licence text {file}", changed(npm, (f"package/{file}", None), name="1.tgz"))
look("a cut licence", "the licence text LICENSE-runtime.txt", changed(
    npm, ("package/LICENSE-runtime.txt", b"dlmalloc", b""), name="1.tgz"))
for what, message, *edit in [
        ("a module of a newer Rust", "Rust 9.9.9", b"\x05rustc", b"\x05rustc\x069.9.9 "),
        ("a newer dlmalloc in the module", "dlmalloc 9.9.9", b"/dlmalloc-", b"/dlmalloc-9.9.9/src/"),
        ("a module without the version of Rust", "Rust ?", b"\x05rustc", b"")]:
    look(what, f"LICENSE-runtime.txt is not for {message}", changed(npm, ("*.wasm", *edit), name="1.tgz"))
look("another version", "the version is '9.9.9'", changed(npm, ("*/package.json", version.encode(), b"9.9.9"), name="1.tgz"))
look("no WebAssembly", "the WebAssembly module", changed(npm, ("*.wasm", None), name="1.tgz"))
look("no real WebAssembly", "the WebAssembly module", changed(npm, ("*.wasm", None, b"fixture"), name="1.tgz"))
look("no types", "dist/index.d.ts is missing", changed(npm, ("*/dist/index.d.ts", None), name="1.tgz"))

print("--- the Python package phaseshifts")
for package, file in zip(above, (METADATA, PKG)):
    look(f"{package.name} with another version", "the version is '9.9.9'",
         changed(package, (file, b"\nVersion: " + python_version, b"\nVersion: 9.9.9")))
    look(f"{package.name} with another description", "the description is not README.md", changed(
        package, (file, b"\n\n" + (root.parent / "README.md").read_bytes()[:20], b"\n\n# x")))
    for old, new in ((b"\nRequires-Dist: phaseshifts-core<3,>=2.0;", b"\nRequires-Dist: phaseshifts-core<3;"),
                     (b"\nRequires-Dist: phaseshifts-core<3,>=2.0;", b"\nRequires-Dist: phaseshifts-core<4,>=3.0;"),
                     (b"\nRequires-Dist: phaseshifts-core", b"\nRequires-Dist: other")):
        look(f"{package.name} with {new.decode().strip()}", "the versions of the library", changed(package, (file, old, new)))

print("--- all files of a release (the ones of the other systems have only the start of a library)")
built = work / "artifacts"


def put(folder, *packages):
    (built / folder).mkdir(parents=True)
    for package in packages:
        shutil.move(package, built / folder)
    expect(f"checksums of {folder}", None, sys.executable, copy / "packaging/check_files.py", "--sums",
           built / folder / f"SHA256SUMS-{folder}", *sorted((built / folder).iterdir()))


for platform, tags in systems.items():
    put(f"wheels-{platform}", other_wheel(platform, tags))
put("wheels-source", shutil.copy(source_archive, work))
put("crate", shutil.copy(crate, work))
put("phaseshifts", *(shutil.copy(package, work) for package in above))
put("npm", shutil.copy(npm, work))
LIBRARIES = {"linux": ("a", "so", "so.2", "so.2.0.0"), "macos": ("a", "dylib", "2.dylib", "2.0.0.dylib")}
with (zipfile.ZipFile if c_archive.suffix == ".zip" else tarfile.open)(c_archive) as archive:
    top = inside[0].split("/")[0]
    same = {name: archive.read(name) if c_archive.suffix == ".zip" else archive.extractfile(name).read()
            for name in inside if not name.endswith("/") and not re.search(r"/(lib|bin)/[^/]*$", name)}


def other_c(platform, **replaced):
    """The archive for C of another system, with the start of each library. `replaced`: another system for one."""
    system = platform.split("-")[0]
    libraries = {f"lib/libphaseshifts.{end}": end == "a" for end in LIBRARIES.get(system, ())} or {
        "lib/phaseshifts.lib": True, "lib/phaseshifts.dll.lib": True, "bin/phaseshifts.dll": False}
    out = work / f"phaseshifts-c-{version}-{platform}.{'zip' if system == 'windows' else 'tar.gz'}"
    files = same | {f"{top}/{name}": library(replaced.get(re.sub(r".*[/.]", "", name), platform), static)
                    for name, static in libraries.items()}
    with zipfile.ZipFile(out, "w") if system == "windows" else tarfile.open(out, "w:gz") as new:
        for name, data in files.items():
            if system == "windows":
                new.writestr(name, data)
            else:
                info = tarfile.TarInfo(name)
                info.size = len(data)
                new.addfile(info, io.BytesIO(data))
    return out


for platform, other, *names in (("linux-x86_64", "linux-aarch64", "a", "so"), ("linux-aarch64", "linux-x86_64", "a", "so"),
                                ("linux-x86_64", "musl-x86_64", "so"), ("macos-aarch64", "macos-x86_64", "a", "dylib"),
                                ("macos-x86_64", "macos-aarch64", "a", "dylib"),
                                ("windows-x86_64", "windows-aarch64", "lib", "dll")):
    for name in names:
        look(f"archive for C for {platform} with a .{name} for {other}", f"is for {other}, not {platform}",
             other_c(platform, **{name: other}))
for platform in "linux-x86_64", "linux-aarch64", "windows-x86_64", "macos-aarch64", "macos-x86_64":
    put(f"c-{platform}", other_c(platform))


def collect(what, message, change=lambda folder: None, *arguments):
    shutil.rmtree(work / "run", ignore_errors=True)
    shutil.copytree(built, work / "run/artifacts")
    change(work / "run/artifacts")
    expect(what, message, copy / "packaging/collect.sh", "artifacts", "release", *arguments, cwd=work / "run")


def exchange(folder):  # another right crate, so only its checksum is different
    package = next((folder / "crate").glob("*.crate"))
    data = changed(package, (f"phaseshifts-core-{version}/README.md", None, b"other"), name="other.crate")
    shutil.move(data, package)


def exchanged_wheels(folder):
    first, second = (next((folder / f"wheels-linux-{cpu}").glob("*.whl")) for cpu in ("x86_64", "aarch64"))
    data = first.read_bytes()
    first.write_bytes(second.read_bytes())
    second.write_bytes(data)


def exchanged_names(folder):  # both files are right, only the list of the job which built them has the names exchanged
    file, = (folder / "wheels-source").glob("SHA*")
    other, = (folder / "crate").glob("SHA*")
    (one, one_name), (two, two_name) = file.read_text().split(), other.read_text().split()
    file.write_text(f"{two}  {one_name}\n")
    other.write_text(f"{one}  {two_name}\n")


collect("nothing changed", None)
collect("the wheels for Intel and Arm exchanged", "the list of systems in WHEEL", exchanged_wheels)
collect("the checksums of two files exchanged", "not the one which was built", exchanged_names)
collect("no musl for Arm", "0 files instead of one", lambda x: shutil.rmtree(x / "wheels-musl-aarch64"))
collect("no archive for Windows", "0 files instead of one", lambda x: shutil.rmtree(x / "c-windows-x86_64"))
collect("no Mac", "0 files instead of one", lambda x: shutil.rmtree(x / "c-macos-x86_64"))
collect("no package for npm", "0 files instead of one", lambda x: shutil.rmtree(x / "npm"))
collect("no package phaseshifts", "0 files instead of one", lambda x: shutil.rmtree(x / "phaseshifts"))
collect("no source archive of phaseshifts", "0 files instead of one", lambda x: (x / "phaseshifts" / above[1].name).unlink())
collect("a file too many", "does not belong", lambda x: (x / "crate/more.txt").write_text("x"))
collect("another crate than the one which was built", "not the one which was built", exchange)


print("--- the comparison with the public files")
collect("the files for it", None)
SHOW = """import hashlib, sys
from pathlib import Path
sys.path.insert(0, sys.argv[1])
import published
folder = Path(sys.argv[2])
there = {file.name: hashlib.sha256(file.read_bytes()).hexdigest() for file in folder.iterdir()}
name = sorted(there)[0]
exec(sys.argv[3])
sys.exit(published.compare(folder, there) != 0)"""
for what, message, change in (
        ("all are equal", None, ""), ("nothing is public", "not public yet", "there.clear()"),
        ("one is missing", f"{source_archive.name}: not public yet", f"del there[{source_archive.name!r}]"),
        ("another file has this name", "PUBLIC, BUT DIFFERENT", "there[name] = 64 * '0'"),
        ("a file which nobody knows", "new.whl: PUBLIC, BUT NOT IN THIS RELEASE", "there['new.whl'] = there[name]"),
        ("an empty folder", "has no files of a release", "folder = folder / 'nothing'")):
    expect(what, message, sys.executable, "-c", SHOW, root / "packaging", work / "run/release/core", change)

print("--- the comparison of the numbers of all systems")
numbers = (Path(os.environ.get("CARGO_TARGET_DIR", root / "target")) / "interfaces/numbers.txt").read_bytes()


def compare(what, message, change=lambda files: None):
    names = ["one", "two", "three"]
    files = {name: numbers for name in names}
    change(files)
    shutil.rmtree(work / "numbers", ignore_errors=True)
    for name, data in files.items():
        (work / f"numbers/numbers-{name}").mkdir(parents=True)
        (work / f"numbers/numbers-{name}/numbers.txt").write_bytes(data)
    expect(what, message, root / "tests/interfaces/compare_systems.sh", work / "numbers", *names)


lines = numbers.splitlines(True)
compare("nothing changed", None)
compare("one bit", "three: 1 lines are different", lambda x: x.update(
    three=b"".join([*lines[:-2], lines[-2][:-2] + bytes([lines[-2][-2] ^ 1]) + b"\n", lines[-1]])))
compare("all empty", "two has no numbers, or not all", lambda x: x.update(dict.fromkeys(x, b"")))
compare("all end after 30000 lines", "two has no numbers, or not all",
        lambda x: x.update(dict.fromkeys(x, b"".join(lines[:30000]))))
compare("all without one line in the middle", "two has no numbers, or not all",
        lambda x: x.update(dict.fromkeys(x, b"".join(lines[:20000] + lines[20001:]))))
compare("all without the last line", "two has no numbers, or not all",
        lambda x: x.update(dict.fromkeys(x, b"".join(lines[:-1]))))
compare("another name of a system", "three has no numbers, or not all", lambda x: x.update(four=x.pop("three")))

print("--- the finished archive for C is used")
check = [root / "packaging/check.sh"]
expect("nothing changed", None, *check, c_archive)
expect("CMake finds only the static library", "does not use the shared library", *check, changed(
    c_archive, ("*/phaseshifts-config.cmake", b"if(EXISTS \"${_phaseshifts_lib}/${_phaseshifts_file}\")\n            add_library(phaseshifts::shared",
                b"if(FALSE)\n            add_library(phaseshifts::shared")))
expect("no libraries of the system", "but rustc prints", *check, changed(c_archive, ("*.pc", b"\nLibs.private:", b"\nLibs.lost:")))
if sys.platform != "win32":
    expect("pkg-config has a wrong folder", "phaseshifts.h", *check, changed(
        c_archive, ("*.pc", b"includedir=${prefix}/include", b"includedir=${prefix}/inc")))
    expect("a library without functions", "copper", *check, changed(
        c_archive, ("*/libphaseshifts.a", None, library(re.search("(linux|macos)-(x86_64|aarch64)", c_archive.name)[0], True))))

shutil.rmtree(work, ignore_errors=True)
print(f"{count} checks, " + ("as expected" if bad == 0 else f"{bad} NOT AS EXPECTED"))
sys.exit(bad != 0)
