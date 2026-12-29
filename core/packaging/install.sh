#!/bin/sh
# Builds the library for C and installs header, static and shared library, pkg-config file, CMake package,
# documentation and licences into a folder which can be moved. The names of the folders of this computer are not
# in it. Needs cargo, cargo-c 0.10 and python3.   packaging/install.sh folder [options of cargo cinstall]
# For a fixed place this is enough: cargo cinstall --release --locked --prefix=/usr/local
set -eu
mkdir -p "$1"
out="$(cd "$1" && pwd)"
shift
cd "$(dirname "$0")/.."
. packaging/flags.sh
if command -v cygpath > /dev/null; then # otherwise Git Bash changes / to the folder of Git
    out="$(cygpath -m "$out")"
    export MSYS2_ARG_CONV_EXCL='*'
fi
cargo cinstall --release --locked --prefix=/ --libdir=/lib --destdir="$out" "$@"

# the places relative to the files
pc="$out/lib/pkgconfig/phaseshifts.pc"
# shellcheck disable=SC2016 # the variable is one of pkg-config
sed 's|^prefix=.*|prefix=${pcfiledir}/../..|' "$pc" > "$pc.new"
mv "$pc.new" "$pc"
library="$out/lib/libphaseshifts.dylib"
if [ -e "$library" ]; then
    install_name_tool -id "@rpath/$(basename "$(otool -D "$library" | tail -1)")" "$library"
fi

licences="$out/share/licenses/phaseshifts"
python3 packaging/licenses.py "$licences"
cp LICENSE "$licences"
mkdir -p "$out/share/doc/phaseshifts/example"
cp README.md "$out/share/doc/phaseshifts"
cp docs/use_from_c.md "$out/share/doc/phaseshifts/c.md"
cp examples/c/* "$out/share/doc/phaseshifts/example"
