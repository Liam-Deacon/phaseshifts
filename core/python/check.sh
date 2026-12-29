#!/bin/sh
# Builds the wheel, installs it into a new environment for each given Python outside of this folder and
# runs all tests there. Needs also what tests/interfaces/check.sh needs.   python/check.sh python3.9 ...
set -eu
cd "$(dirname "$0")/.."
here="$PWD"
build="${CARGO_TARGET_DIR:-$here/target}"
rm -rf "$build/python"

tests/interfaces/check.sh
PYO3_PYTHON="$(command -v "$1")" cargo test --quiet --locked -p phaseshifts-python
python/build.sh "$build/python"
wheel="$(echo "$build"/python/*.whl)"
python3 -m zipfile -e "$wheel" "$build/python/content"
if grep -r -l -a -e "$HOME" -e "$here" -e "$build" "$build/python/content"; then
    echo "the wheel contains the name of a folder of this computer" >&2
    exit 1
fi
echo "$(basename "$wheel"): $(wc -c < "$wheel") bytes"

python/check_wheel.sh "$wheel" "$@"
