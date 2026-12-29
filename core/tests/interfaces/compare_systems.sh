#!/bin/sh
# Compares the numbers of several systems, which tests/interfaces/check.sh wrote there. All bits have to be the same, and
# the last line of each file has to say that nothing is missing.
#    tests/interfaces/compare_systems.sh folder system ...    with the files folder/numbers-system/numbers.txt
set -eu
folder="$1"
shift
first="$folder/numbers-$1/numbers.txt"
failed=0
for system in "$@"; do
    file="$folder/numbers-$system/numbers.txt"
    lines=0
    [ ! -e "$file" ] || lines=$(($(wc -l < "$file")))
    if [ $lines -lt 2 ] || [ "$(tail -n 1 "$file")" != "complete: $((lines - 1)) lines" ]; then
        echo "::error::$system has no numbers, or not all"
        failed=1
    elif ! cmp "$first" "$file"; then
        echo "::error::$system: $(diff "$first" "$file" | grep -c '^<') lines are different from $1"
        diff "$first" "$file" | head -6 || true
        failed=1
    else
        echo "$system: $((lines - 1)) lines, all bits are the ones of $1"
    fi
done
exit $failed
