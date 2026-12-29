#!/bin/sh
# Linker for shared libraries which run on each Linux with glibc 2.17 (from 2012) or newer. Needs cargo-zigbuild and
# ziglang from PyPI. Used with CARGO_TARGET_X86_64_UNKNOWN_LINUX_GNU_LINKER, see .github/workflows/core-c.yml
exec cargo-zigbuild zig cc -- -target "${ARCH:-$(uname -m)}-linux-gnu.2.17" "$@"
