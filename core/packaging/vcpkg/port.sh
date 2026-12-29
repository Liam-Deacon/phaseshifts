#!/bin/sh
# Makes the overlay port for vcpkg with the source in it, so that vcpkg never takes an older build for this source:
# it compares all files of the folder of a port, but none outside of it. Needs cargo and python3.
#    packaging/vcpkg/port.sh folder && vcpkg install phaseshifts --overlay-ports=folder
set -eu
mkdir -p "$1/phaseshifts"
out="$(cd "$1/phaseshifts" && pwd)"
cd "$(dirname "$0")/../.."
target="$(mktemp -d)"
trap 'rm -rf "$target"' EXIT
cp packaging/vcpkg/phaseshifts/* "$out"
cargo package --quiet --locked --no-verify --allow-dirty --target-dir "$target"
cp "$target"/package/*.crate "$out/source.tar.gz"
