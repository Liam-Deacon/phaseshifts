#!/bin/sh
# Stage a matched set of ES modules and WebAssembly for the HTML guide.
set -eu
cd npm
out=../docs/_static/solver
rm -f "$out/core.wasm"
if [ "${1:-}" = --check-clang ]; then
    clang --version
    echo 'int width(void) { return sizeof(void *); }' | clang -target wasm32 -ffreestanding -xc -c -o /dev/null -
fi
rustup target list --installed | grep -qx wasm32-unknown-unknown || rustup target add wasm32-unknown-unknown
npm install --ignore-scripts
npm run build
mkdir -p "$out"
cp LICENSE* dist/*.js "$out/"
cp dist/core.wasm "$out/"
