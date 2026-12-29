#!/bin/sh
# Tests the finished archive for C of a release, or a folder made by packaging/install.sh, in another place whose name
# contains spaces: looks for everything which must be in it, builds examples/c with CMake and with pkg-config, with the
# static and with the shared library, and compares the phases which it prints. Needs cargo, python3, cmake, cc and
# pkg-config. On Windows in Git Bash, without pkg-config.
#    packaging/check.sh archive-or-folder
# The Intel package on an Arm Mac: ARCH=x86_64 packaging/check.sh archive-or-folder
set -eu
if [ -n "${ARCH:-}" ]; then export CMAKE_OSX_ARCHITECTURES="$ARCH" CFLAGS="-arch $ARCH"; fi
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT
place="$build/another place"
mkdir "$place"
package="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
case "$1" in
    *.zip) python3 -m zipfile -e "$package" "$place" ;; # Git Bash has no unzip
    *.tar.gz) tar xzf "$1" -C "$place" ;;
    *) cp -R "${1%/}" "$place" ;;
esac
mv "$place"/* "$place/package"
cd "$(dirname "$0")/.."
python3 packaging/check_files.py --built-here "$package" # packaging/archive.sh has the more strict check before

export PATH="$place/package/bin:$PATH" # Windows looks there for the DLL
if command -v cygpath > /dev/null; then build="$(cygpath -m "$build")"; fi
place="$build/another place/package"
python3 packaging/system_libraries.py "$place"
right="1.41012   -0.68180   -0.09110    0.74147"

for shared in OFF ON; do
    cmake -S examples/c -B "$build/$shared" -DCMAKE_PREFIX_PATH="$place" -DBUILD_SHARED_LIBS=$shared -DCMAKE_BUILD_TYPE=Release
    cmake --build "$build/$shared" --config Release
    ctest --test-dir "$build/$shared" --build-config Release --output-on-failure --no-tests=error
done
unix=yes
case "$(uname -s)" in MINGW* | MSYS*) unix=no ;; esac
if [ $unix = yes ]; then
    # as in docs/use_from_c.md. eval because pkg-config puts a \ before each space
    export PKG_CONFIG_PATH="$place/lib/pkgconfig"
    eval "cc ${CFLAGS:-} examples/c/main.c $(pkg-config --cflags --libs phaseshifts) -Wl,-rpath,$(pkg-config --variable=libdir phaseshifts) -o '$build/ON/pkg-config'"
    "$build/ON/pkg-config" | grep "$right"
fi

# Without the shared library the programs which use it must not run, and the others must
mkdir "$build/away"
if [ $unix = yes ]; then
    mv "$place"/lib/libphaseshifts*.so* "$place"/lib/libphaseshifts*.dylib "$build/away" 2> /dev/null || true
else
    mv "$place/bin/phaseshifts.dll" "$build/away"
fi
if [ $unix = yes ]; then # now the linker takes the static library
    eval "cc ${CFLAGS:-} examples/c/main.c $(pkg-config --static --cflags --libs phaseshifts) -o '$build/OFF/pkg-config'"
fi
for program in "$build"/*/copper "$build"/*/pkg-config "$build"/*/Release/copper.exe; do
    [ -e "$program" ] || continue
    if "$program" 2> /dev/null | grep -q "$right"; then used=static; else used=shared; fi
    case "$program" in "$build/OFF/"*) wanted=static ;; *) wanted=shared ;; esac
    [ $used = $wanted ] || { echo "$program does not use the $wanted library" >&2; exit 1; }
    echo "$(basename "$program") with the $wanted library: right"
done
echo "$(basename "$package"): contents, libraries, CMake package and pkg-config file are right"
