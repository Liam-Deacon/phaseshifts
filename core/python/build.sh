#!/bin/sh
# Builds the wheel into a folder, without the names of the folders of this computer in it and with the licence
# texts of all crates. Needs cargo, maturin and python3.   python/build.sh folder [options of maturin build]
set -eu
mkdir -p "$1"
out="$(cd "$1" && pwd)"
shift
cd "$(dirname "$0")/.."
python3 packaging/licenses.py python/licenses python/Cargo.toml > /dev/null
. packaging/flags.sh
maturin build --quiet --release --manifest-path python/Cargo.toml --out "$out" "$@"
