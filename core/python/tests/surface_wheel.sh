#!/bin/sh
# Builds the wheel of this tree, unpacks it into a new environment in a temporary folder and runs the tests of
# test_python.py whose names have one of the given texts (SurfaceTables without one), each test with its result:
#   sh python/tests/surface_wheel.sh [text ...]
# With SURFACE_WHEEL_KEEP set to a folder, the wheel and the environment stay in a new folder there.
# Needs cargo, maturin and a python3 (PYTHON) with NumPy. Installs nothing. Without a wheel it says
# "could not compile", so tests/can_fail.py does not count this as a test which failed.
set -eu
[ $# != 0 ] || set -- SurfaceTables
texts=$#
for text in "$@"; do set -- "$@" -k "$text"; done
shift "$texts"
cd "$(dirname "$0")/../.."
here="$PWD"
python="${PYTHON:-python3}"
if [ -n "${SURFACE_WHEEL_KEEP:-}" ]; then
    work="$(mktemp -d "$SURFACE_WHEEL_KEEP/wheel.XXXXXX")"
    echo "wheel kept in $work/wheel"
else
    work="$(mktemp -d "${TMPDIR:-/tmp}/surface-wheel.XXXXXX")"
    trap 'rm -rf "${work:?}"' EXIT
fi
no_wheel() { tail -n 20 "$work/log"; echo "could not compile: no wheel to test"; exit 3; }
sh python/build.sh "$work/wheel" -i "$python" >"$work/log" 2>&1 || no_wheel
"$python" -m venv --without-pip --system-site-packages "$work/venv" >"$work/log" 2>&1 || no_wheel
venv="$work/venv/bin/python"
site="$("$venv" -c 'import sysconfig; print(sysconfig.get_path("purelib"))')"
"$venv" -m zipfile -e "$work"/wheel/*.whl "$site" >"$work/log" 2>&1 || no_wheel
"$python" -c 'import hashlib, sys; print("wheel sha256", hashlib.sha256(open(sys.argv[1], "rb").read()).hexdigest())' "$work"/wheel/*.whl
cd /
# the module of this wheel, not one which is installed somewhere else
"$venv" -I -B -c 'import os, sys, phaseshifts_core as p; sys.exit(not os.path.samefile(os.path.dirname(os.path.dirname(p.__file__)), sys.argv[1]))' "$site" >"$work/log" 2>&1 || no_wheel
"$venv" -I -B "$here/python/tests/test_python.py" -v "$@"
