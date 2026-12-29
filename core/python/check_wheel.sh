#!/bin/sh
# Looks for everything which must be in a wheel, installs it into a new environment for each given Python, outside of
# this folder, and runs all tests there. First run tests/interfaces/check.sh, or the same with the argument rust.
# Needs python3 from 3.11 and cargo, or see packaging/check_files.py. Runs on Windows in Git Bash too.
#    python/check_wheel.sh wheel python3.9 ...
set -eu
wheel="$(cd "$(dirname "$1")" && pwd)/$(basename "$1")"
shift
cd "$(dirname "$0")/.."
here="$PWD"
mkdir -p "${CARGO_TARGET_DIR:-target}/python"
build="$(cd "${CARGO_TARGET_DIR:-target}" && pwd)"
out="$build/interfaces"

# the wheels for an upload were checked with --sums before, which is more strict about the name
python3 packaging/check_files.py --built-here "$wheel"

for python in "$@"; do
    environment="$build/python/$(basename "$python")"
    "$python" -m venv --clear "$environment"
    installed="$environment/bin/python"
    [ -e "$installed" ] || installed="$environment/Scripts/python"
    # shellcheck disable=SC2086 # NUMPY can be more than one argument
    "$installed" -m pip install --quiet --disable-pip-version-check --no-cache-dir "$wheel" ${NUMPY:-numpy}
    (
        cd /
        "$installed" -I "$here/python/tests/bits.py" "$out/rust.txt" "$here/tests/reference" "$out" > "$out/python.txt"
        tr -d '\r' < "$out/python.txt" | cmp "$out/rust.txt" -
        "$installed" -I -c "import sys, numpy; print('Python', *sys.version_info[:3], 'NumPy', numpy.__version__)"
        "$installed" -I "$here/python/tests/test_python.py"
    )
    echo "$(wc -l < "$out/python.txt") lines of numbers: Python = Rust"
done
