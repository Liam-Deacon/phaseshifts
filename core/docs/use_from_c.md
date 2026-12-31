# phaseshifts from C and C++

The header [phaseshifts.h](../include/phaseshifts.h) describes each function. All numbers are in atomic units: Bohr
and Hartree. The functions have no state and can be called from several threads. Each calculation returns 0 or a status
code, and `phaseshifts_message` has the text for it. A complete program is [examples/c/main.c](../examples/c/main.c): from
copper to its phases. It is also valid C++.

## Get the library

<!-- until-release
**From the archive of [a release](https://github.com/Liam-Deacon/phaseshifts/releases)**, without Rust. Take the one for your system and unpack it where you like. It has
the header, the static and the shared library, files for CMake and pkg-config, this page, the example and the
licences. The folder can be moved.

| Archive | Runs on |
| --- | --- |
| `linux-x86_64`, `linux-aarch64` | Linux with glibc 2.17 or newer. Not Alpine, which has musl: build it there |
| `macos-aarch64`, `macos-x86_64` | macOS 11 on Arm, 10.12 on Intel, or newer |
| `windows-x86_64` | Windows 10 or newer, for Visual Studio (not MinGW) |

If macOS refuses a downloaded library: `xattr -dr com.apple.quarantine folder`. The files are not signed by Apple.
-->
**From an archive of the release**, without Rust: [not out yet](https://github.com/Liam-Deacon/phaseshifts/blob/master/core/README.md#not-out-yet). Build it from the source.
<!-- /until-release -->

**From the source.** Needs Rust 1.81 or newer and [cargo-c](https://github.com/lu-zero/cargo-c) 0.10
(`cargo install cargo-c --version 0.10.28 --locked`, which itself needs Rust 1.98):

```sh
cargo cinstall --release --locked --prefix=/usr/local   # a fixed place
packaging/install.sh folder                             # or a folder which can be moved. Needs python3
```

Static or shared? The static library needs no other file when your program runs. It adds about 0.7 MB to the program.
For the shared library the system must find it: on Linux and macOS with an rpath, on Windows beside the program or in
`PATH`.

## CMake

A complete project is in [examples/c](../examples/c/CMakeLists.txt), in the archive in `share/doc/phaseshifts/example`. For your own
program `main.c` put this `CMakeLists.txt` beside it:

```cmake
cmake_minimum_required(VERSION 3.21)
project(main LANGUAGES C)
find_package(phaseshifts 2.0 CONFIG REQUIRED)
add_executable(main main.c)
target_link_libraries(main PRIVATE phaseshifts::phaseshifts)
```

```sh
cmake -B build -DCMAKE_PREFIX_PATH="/folder/of phaseshifts" -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
```

`phaseshifts::phaseshifts` is the static library, or the shared one with `-DBUILD_SHARED_LIBS=ON`.
`phaseshifts::static` and `phaseshifts::shared` are always the one of their name. CMake sets the rpath by itself in the
folder of the build, on Windows copy the DLL. For C++ write `LANGUAGES CXX` and `main.cpp`.

## pkg-config

```sh
export PKG_CONFIG_PATH="/folder/of phaseshifts/lib/pkgconfig"
eval "cc main.c $(pkg-config --cflags --libs phaseshifts) -Wl,-rpath,$(pkg-config --variable=libdir phaseshifts) -o main"
```

`eval` is only needed if the folder has spaces in its name: pkg-config puts a `\` before each, and without `eval` the
shell does not understand it. If both libraries are there, the linker takes the shared one. For the static library
remove the shared one from the folder, or give the file itself:

```sh
eval "cc main.c $(pkg-config --cflags phaseshifts)" "'/folder/of phaseshifts/lib/libphaseshifts.a'" -lm -lpthread -ldl -o main
```

`pkg-config --static --libs phaseshifts` prints the libraries of the system which the static library needs.

## Conan

The package is not in ConanCenter, which has no recipes that need Rust. Make it from the source, with cargo, cargo-c
and python3 in the path:

```sh
conan create . --build=missing                       # static
conan create . --build=missing -o "&:shared=True"    # shared
```

In your project, with the `CMakeLists.txt` from above, `conanfile.txt`:

```ini
[requires]
phaseshifts/2.0.0
[generators]
CMakeDeps
CMakeToolchain
```

```sh
conan install . --output-folder=build
cmake -B build -DCMAKE_TOOLCHAIN_FILE=conan_toolchain.cmake -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
```

## vcpkg

The port is not in the registry of vcpkg, which cannot build with Rust. A script makes an overlay port with the source
in it. It needs cargo, cargo-c and python3, and vcpkg needs them too:

```sh
packaging/vcpkg/port.sh /folder/ports
```

In your project, with the `CMakeLists.txt` from above, `vcpkg.json`:

```json
{ "dependencies": ["phaseshifts"] }
```

```sh
cmake -B build -DCMAKE_TOOLCHAIN_FILE=$VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake -DVCPKG_OVERLAY_PORTS=/folder/ports \
    -DCMAKE_BUILD_TYPE=Release
cmake --build build --config Release
```

After a change of the source run `port.sh` again. vcpkg then builds the new one. Without a `vcpkg.json`, so with
`vcpkg install phaseshifts --overlay-ports=/folder/ports`, first use `vcpkg remove phaseshifts`. The library is always
built for release, also for a debug build of your program: this is fine, because the interface is plain C.
