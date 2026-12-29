#!/bin/sh
# Makes the overlay port, installs it with vcpkg and builds and runs examples/c with it. Runs on Windows in Git Bash too.
#    VCPKG_ROOT=folder packaging/vcpkg/check.sh triplet ...
set -eu
cd "$(dirname "$0")/../.."
build="$(mktemp -d)"
trap 'rm -rf "$build"' EXIT
packaging/vcpkg/port.sh "$build/ports"
for triplet in "$@"; do
    "$VCPKG_ROOT/vcpkg" remove phaseshifts --triplet "$triplet" # otherwise vcpkg keeps an installed one
    "$VCPKG_ROOT/vcpkg" install phaseshifts --overlay-ports="$build/ports" --triplet "$triplet" --host-triplet "$triplet"
    # not an older build
    cmp include/phaseshifts.h "$VCPKG_ROOT/installed/$triplet/include/phaseshifts.h"
    case "$triplet" in # the others are with the static library
        *-windows | *-dynamic) ;;
        *) python3 packaging/system_libraries.py "$VCPKG_ROOT/installed/$triplet" ;;
    esac
    case "$triplet" in # vcpkg does not tell CMake which runtime of Visual Studio its libraries take
        *-windows-static) runtime=MultiThreaded ;;
        *) runtime=MultiThreadedDLL ;;
    esac
    cmake -S examples/c -B "$build/$triplet" -DCMAKE_BUILD_TYPE=Release -DCMAKE_MSVC_RUNTIME_LIBRARY="$runtime" \
        -DVCPKG_TARGET_TRIPLET="$triplet" -DCMAKE_TOOLCHAIN_FILE="$VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake"
    cmake --build "$build/$triplet" --config Release
    ctest --test-dir "$build/$triplet" --build-config Release --output-on-failure --no-tests=error
done
