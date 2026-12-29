#!/bin/sh
# Waits up to seven minutes until PyPI hands out the files of a release, because a new file is not everywhere at once.
# Used by publish-to-pypi.yaml. The arguments are the ones of packaging/published.py.
set -eu
for seconds in 0 60 120 240; do
    sleep "$seconds"
    if python3 "$(dirname "$0")/published.py" "$@"; then exit 0; fi
done
echo "::error::not everything is public and equal, see core/docs/release.md"
exit 1
