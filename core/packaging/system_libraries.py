"""Compares the libraries of the system which a package takes for the static library with the ones which rustc prints.

cargo-c takes them from rustc and writes them into phaseshifts.pc. The packages for CMake and Conan read them there. If
a new Rust or a package manager writes them in another form, some get lost, and on Windows no program can be linked.

python3 packaging/system_libraries.py folder         # an installed package for CMake, with phaseshifts::static
python3 packaging/system_libraries.py --names name ...
"""
import re
import subprocess
import sys
import tempfile
from pathlib import Path

PROJECT = """cmake_minimum_required(VERSION 3.21)
project(libraries LANGUAGES NONE)
find_package(phaseshifts CONFIG REQUIRED)
get_target_property(libraries phaseshifts::static INTERFACE_LINK_LIBRARIES)
file(WRITE "${CMAKE_BINARY_DIR}/libraries.txt" "${libraries}")
"""


def printed():
    """The names from rustc. Not the ones of C itself, each C compiler takes them without a question."""
    command = "cargo --color never rustc --release --locked --lib --crate-type staticlib -- --print native-static-libs"
    run = subprocess.run(command.split(), cwd=Path(__file__).parents[1], stderr=subprocess.PIPE, encoding="utf-8")
    line = re.search("native-static-libs: (.*)", run.stderr)
    if run.returncode or not line:
        sys.exit(run.stderr + "\nrustc prints no list")
    words = [x for x in line[1].split() if not x.lower().startswith("/defaultlib:")]
    names = [re.fullmatch(r"-l([\w.+-]+)|([\w.+-]+)\.lib", x) for x in words]
    if None in names:
        sys.exit(f"rustc prints a library in a new form: {line[1]}")
    return [x for x in (x[1] or x[2] for x in names) if x not in ("c", "System", "msvcrt")]


def from_cmake(folder):
    with tempfile.TemporaryDirectory() as work:
        (Path(work) / "CMakeLists.txt").write_text(PROJECT, "utf-8")
        place = f"-DCMAKE_PREFIX_PATH={Path(folder).resolve().as_posix()}"
        subprocess.run(["cmake", "-S", work, "-B", f"{work}/build", place], check=True, stdout=subprocess.DEVNULL)
        return [x for x in (Path(work) / "build/libraries.txt").read_text("utf-8").split(";") if x]


found = sys.argv[2:] if sys.argv[1] == "--names" else from_cmake(sys.argv[1])
right = printed()
if list(dict.fromkeys(found)) != list(dict.fromkeys(right)):  # some versions of Rust print a name twice
    sys.exit(f"the package takes {found}, but rustc prints {right}")
print(f"libraries of the system for the static library, as rustc prints them: {' '.join(found) or 'none'}")
