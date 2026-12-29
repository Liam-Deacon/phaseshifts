#!/bin/sh
# Run from the project root after installing the wheel.
set -eu
export CARGO_BUILD_JOBS=1
RUSTDOCFLAGS="-D warnings" cargo doc --locked --no-deps
python docs/physics.py
codespell -L hove docs notebooks README.md python/src/lib.rs python/phaseshifts_core.pyi
python -m sphinx -W -E -b doctest docs target/doctest
