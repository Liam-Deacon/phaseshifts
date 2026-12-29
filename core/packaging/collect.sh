#!/bin/sh
# Sorts the artifacts of a run of publish-to-pypi.yaml into the folder of the release, and proves that they are complete,
# right and still the files whose checksums the jobs wrote which built them. The other artifacts of the run stay.
#    packaging/collect.sh artifacts release
# The folders of the release: core and phaseshifts for the two projects at PyPI. c, crate and npm for GitHub.
set -eu
artifacts="$1"
release="$2"
mkdir "$release" "$release/core" "$artifacts/sums"
mv "$artifacts"/*/SHA256SUMS-* "$artifacts/sums"
mv "$artifacts"/wheels-*/* "$release/core"
mkdir "$release/c"
mv "$artifacts"/c-*/* "$release/c"
for part in phaseshifts crate npm; do # check_files.py says what is missing
    if [ -e "$artifacts/$part" ]; then mv "$artifacts/$part" "$release"; fi
done
python3 "$(dirname "$0")/check_files.py" --complete --sums "$release/SHA256SUMS" "$release"
cat "$artifacts"/sums/* | sort > "$artifacts/sums/built" # checksum and name, here without the folder
sed 's|  [a-z]*/|  |' "$release/SHA256SUMS" | sort | diff "$artifacts/sums/built" - ||
    { echo "a file is not the one which was built" >&2; exit 1; }
cat "$release/SHA256SUMS"
