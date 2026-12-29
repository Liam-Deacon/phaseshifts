#!/bin/sh
# Builds the C library and the WebAssembly module and compares all bits of their results with
# the ones of the Rust library. Needs cargo with the target wasm32-unknown-unknown, cc and node.
# On Windows it runs in Git Bash and needs Visual Studio and CMake instead of cc.
# With the argument rust it stops when target/interfaces/rust.txt is written, the results of the Rust library.
# numbers.txt has the same lines and one more, which says that it is complete.
# shellcheck disable=SC2086 # the lists of names are separate arguments
set -eu
cd "$(dirname "$0")/../.."
build="${CARGO_TARGET_DIR:-target}"
out="$build/interfaces"
mkdir -p "$out"
names="z8 z29 z79 well barrier well_relativistic barrier_relativistic well_very_relativistic coulomb_z29 coulomb_z79 coulomb_positron coulomb_limit polynomial_even polynomial"
crystals="fcc slab overlap triclinic charged ions repeat stack"
atoms=tests/interfaces/atoms.txt

cargo build --quiet --release --lib --example dump
"$build/release/examples/dump" write "$out"
"$build/release/examples/dump" $names > "$out/rust.txt"
"$build/release/examples/dump" crystals "$out" $crystals >> "$out/rust.txt"
# only the charged cell may be an error, otherwise less is compared
[ "$(grep -c status "$out/rust.txt")" = 1 ] || { echo "a crystal has no result"; exit 1; }
"$build/release/examples/dump" atoms $atoms > "$out/atoms_rust.txt"
[ "$(grep -c status "$out/atoms_rust.txt")" = 16 ] || { echo "wrong number of atoms without a result"; exit 1; }
cat "$out/atoms_rust.txt" >> "$out/rust.txt"
# for compare_systems.sh, which must see if the end is missing
(cat "$out/rust.txt" && echo "complete: $(($(wc -l < "$out/rust.txt"))) lines") > "$out/numbers.txt"
[ "${1:-}" != rust ] || exit 0

cargo build --quiet --example dump
cargo rustc --quiet --release --lib --target wasm32-unknown-unknown --crate-type cdylib
wasm="$build/wasm32-unknown-unknown/release/phaseshifts_core.wasm"
case "$(uname -s)" in
MINGW* | MSYS*)
    library="$(cygpath -m "$(cd "$build" && pwd)/release/phaseshifts_core.lib")"
    cmake -S tests/interfaces -B "$out/cmake" -DLIBRARY="$library"
    cmake --build "$out/cmake" --config Release
    cp "$out/cmake/Release/check_c.exe" "$out"
    ;;
*)
    cc -std=c11 -Wall -Wextra -Werror -pedantic -O2 -Iinclude tests/interfaces/check.c "$build/release/libphaseshifts_core.a" -lm -o "$out/check_c"
    cc -x c++ -std=c++17 -Wall -Wextra -Werror -fsyntax-only include/phaseshifts.h
    ;;
esac

"$build/debug/examples/dump" $names > "$out/debug.txt"
"$out/check_c" tests/reference $names > "$out/c.txt"
node tests/interfaces/check.mjs "$wasm" tests/reference $names > "$out/wasm.txt"
"$build/debug/examples/dump" crystals "$out" $crystals >> "$out/debug.txt"
"$out/check_c" crystals "$out" $crystals >> "$out/c.txt"
node tests/interfaces/check.mjs "$wasm" "$out" crystals $crystals >> "$out/wasm.txt"
"$build/debug/examples/dump" atoms $atoms >> "$out/debug.txt"
"$out/check_c" atoms $atoms >> "$out/c.txt"
node tests/interfaces/check.mjs "$wasm" $atoms atoms >> "$out/wasm.txt"
for other in debug c wasm; do
    # C ends its lines on Windows with two characters
    if ! tr -d '\r' < "$out/$other.txt" | cmp "$out/rust.txt" -; then
        echo "$other: $(tr -d '\r' < "$out/$other.txt" | diff "$out/rust.txt" - | grep -c '^<') of $(wc -l < "$out/rust.txt") lines are different" >&2
        exit 1
    fi
done
echo "$(wc -l < "$out/rust.txt") lines of numbers: Rust release = Rust debug = C = WebAssembly"
echo "WebAssembly module: $(wc -c < "$wasm") bytes"
"$build/release/examples/dump" time
node tests/interfaces/check.mjs "$wasm" tests/reference time
