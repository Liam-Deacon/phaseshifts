#!/bin/sh
# The surfaces of cases.json through each way into phsh-job, all compared byte for byte with the direct
# Rust calls: tables, warning numbers and all fields of each failure and stop. Run it with a folder
# which is new or empty:   sh job-c/tests/parity.sh folder
# Ways: c (needs cc and c++), node (NODE, at least 22.6, and the target wasm32-unknown-unknown),
# python (PYTHON, default python3, with phaseshifts_core of this tree installed), cli (the program phsh, compared by drivers/cli.py: bytes
# of what it writes, and what its exit code and line tell of a failure).
# A way which cannot run is an error. PARITY_WITHOUT="c node python cli" leaves ways out by name.
set -eu
[ $# = 1 ] || { echo "usage: parity.sh new-or-empty-folder" >&2; exit 2; }
mkdir -p "$1"
out="$(cd "$1" && pwd)"
[ -z "$(ls -A "$out")" ] || { echo "$out is not empty" >&2; exit 2; }
cd "$(dirname "$0")/../.."
build="${CARGO_TARGET_DIR:-target}"
drivers=job-c/tests/drivers
cases=job-c/tests/cases.json
ways=""
for way in c node python cli; do
    case " ${PARITY_WITHOUT:-} " in
    *" $way "*) echo "left out: $way" ;;
    *) ways="$ways $way" ;;
    esac
done
for way in ${PARITY_WITHOUT:-}; do
    case "$way" in c | node | python | cli) ;; *) echo "no way has the name $way" >&2; exit 2 ;; esac
done

python3 "$drivers/flat.py" "$cases" "$out/cases"
cargo run --quiet --locked --release -p phsh-job-c --example direct -- "$out/rust" "$out"/cases/*.txt
for way in $ways; do
    case "$way" in
    c)
        cargo build --quiet --locked --release -p phsh-job-c --lib
        cc -std=c11 -Wall -Wextra -Werror -pedantic -O2 -Ijob-c/include "$drivers/c.c" "$build/release/libphsh_job_c.a" -lm -o "$out/c_driver"
        c++ -x c++ -std=c++17 -Wall -Wextra -Werror -fsyntax-only job-c/include/phsh_job.h
        for case in "$out"/cases/*.txt; do
            mkdir -p "$out/c/$(basename "$case" .txt)"
        done
        "$out/c_driver" "$out/c" "$out"/cases/*.txt
        # the same driver with a library of interface 1 must end before it reads anything
        cc -std=c11 -Ijob-c/include "$drivers/c.c" "$drivers/old_library.c" -o "$out/c_driver_old"
        old=0
        "$out/c_driver_old" "$out/c" "$out"/cases/*.txt 2>"$out/old_library.txt" || old=$?
        [ "$old" = 3 ] || { echo "c: a library of interface 1 was not refused, exit $old" >&2; exit 1; }
        ;;
    node)
        # job.ts with a stand-in for the module: arguments, failed allocations and traps
        "${NODE:-node}" --experimental-strip-types --no-warnings --test job-c/tests/input.test.mjs
        cargo rustc --quiet --locked --release -p phsh-job-c --lib --target wasm32-unknown-unknown --crate-type cdylib
        "${NODE:-node}" --experimental-strip-types --no-warnings "$drivers/node.mjs" \
            "$build/wasm32-unknown-unknown/release/phsh_job_c.wasm" "$cases" "$out/node"
        ;;
    python)
        "${PYTHON:-python3}" "$drivers/python.py" "$cases" "$out/python"
        ;;
    cli)
        cargo build --quiet --locked --release -p phsh-cli
        python3 "$drivers/cli.py" "$build/release/phsh" "$cases" "$out/rust" "$out/cli"
        ;;
    esac
done
different=0
for expect in "$out"/cases/*.expect; do
    case="$(basename "$expect" .expect)"
    direct="$out/rust/$case"
    read -r stops bulk slab <"$expect"
    if [ "$stops" != - ]; then
        grep -q "^A code=$stops stage=slab ids= core=- forbidden=0 message=." "$direct/failures.txt" ||
            { echo "$case: no stop with $stops"; different=1; }
        [ ! -e "$direct/response-A.bin" ] || { echo "$case: tables and a stop"; different=1; }
    elif [ "$bulk" != - ]; then
        [ "$(cat "$direct/warnings.txt")" = "bulk=$bulk slab=$slab" ] || { echo "$case: other warnings"; different=1; }
    else
        # the comparison means nothing if the trials do not differ or a failure is missing
        cmp -s "$direct/response-A.bin" "$direct/response-A2.bin" || { echo "$case: A again is not A"; different=1; }
        if cmp -s "$direct/response-A.bin" "$direct/response-B.bin"; then echo "$case: B is A"; different=1; fi
        grep -q '^overlap code=overlap stage=slab .* forbidden=1 ' "$direct/failures.txt" || { echo "$case: no overlap"; different=1; }
    fi
    for way in $ways; do
        [ "$way" != cli ] || continue # other files, see drivers/cli.py
        [ "$(ls "$direct")" = "$(ls "$out/$way/$case")" ] || { echo "$case: $way has other files"; different=1; }
        for file in "$direct"/*; do
            cmp "$file" "$out/$way/$case/$(basename "$file")" || different=1
        done
    done
done
[ "$different" = 0 ] || { echo "parity: DIFFERENT" >&2; exit 1; }
echo "parity: all bytes equal: rust =${ways% cli}"
for direct in "$out"/rust/*; do
    # the names in byte order, which is the same on each system, each with a blank behind it
    (
        LC_ALL=C
        printf '%s: ' "${direct##*/}"
        for file in "$direct"/*; do
            [ ! -e "$file" ] || printf '%s ' "${file##*/}"
        done
        echo
    )
    cat "$direct/warnings.txt" "$direct/failures.txt" 2>/dev/null | cut -d' ' -f1-6 || true
done
