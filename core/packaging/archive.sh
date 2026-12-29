#!/bin/sh
# Makes the archive for C of a release, writes its checksum and tests the finished archive. Needs what
# packaging/install.sh and packaging/check.sh need.
#    packaging/archive.sh folder system [options of cargo cinstall]     system: linux-x86_64, macos-aarch64 ...
set -eu
mkdir -p "$1"
out="$(cd "$1" && pwd)"
system="$2"
shift 2
cd "$(dirname "$0")/.."
name="phaseshifts-c-$(python3 packaging/release.py | sed -n 's/^version=//p')-$system"
work="$(mktemp -d)"
trap 'rm -rf "$work"' EXIT
packaging/install.sh "$work/$name" "$@"
case "$system" in
    windows*)
        archive="$out/$name.zip"
        (cd "$work" && 7z a -bso0 "$name.zip" "$name")
        mv "$work/$name.zip" "$archive"
        ;;
    *)
        archive="$out/$name.tar.gz"
        COPYFILE_DISABLE=1 tar czf "$archive" -C "$work" "$name"
        ;;
esac
python3 packaging/check_files.py --sums "$out/SHA256SUMS-c-$system" "$archive"
packaging/check.sh "$archive"
