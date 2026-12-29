# Read by python/build.sh and packaging/install.sh in the folder of the program: flags for rustc which take the names
# of the folders of this computer out of the result.
# shellcheck shell=sh
cargo_home="${CARGO_HOME:-$HOME/.cargo}"
here="$PWD"
if command -v cygpath > /dev/null; then # Windows
    cargo_home="$(cygpath -w "$cargo_home")"
    here="$(cygpath -w "$here")"
fi
# one flag after the other with the character 31 between them, so that folders can contain spaces
CARGO_ENCODED_RUSTFLAGS="$(printf '%s\037%s' "--remap-path-prefix=$cargo_home=cargo" "--remap-path-prefix=$here=phaseshifts")"
export CARGO_ENCODED_RUSTFLAGS
