# Port for vcpkg. packaging/vcpkg/port.sh adds the source as source.tar.gz.
# Needs cargo and cargo-c 0.10, vcpkg does not install them.
vcpkg_extract_source_archive(SOURCE_PATH ARCHIVE "${CMAKE_CURRENT_LIST_DIR}/source.tar.gz")
find_program(CARGO cargo REQUIRED # vcpkg hides the path on Windows
    PATHS "$ENV{CARGO_HOME}/bin" "$ENV{HOME}/.cargo/bin" "$ENV{USERPROFILE}/.cargo/bin")
get_filename_component(cargo_folder "${CARGO}" DIRECTORY)
vcpkg_add_to_path("${cargo_folder}") # also for packaging/licenses.py

# only one library: Rust always takes the release runtime of Visual Studio. Fine for debug programs, the interface is C
set(VCPKG_BUILD_TYPE release)
set(VCPKG_POLICY_MISMATCHED_NUMBER_OF_BINARIES enabled)
if(VCPKG_LIBRARY_LINKAGE STREQUAL "static")
    set(type staticlib)
else()
    set(type cdylib)
endif()
if(VCPKG_TARGET_IS_WINDOWS AND VCPKG_CRT_LINKAGE STREQUAL "static")
    set(ENV{RUSTFLAGS} -Ctarget-feature=+crt-static)
endif()
if(VCPKG_TARGET_ARCHITECTURE STREQUAL "arm64")
    set(target aarch64)
else()
    set(target x86_64)
endif()
if(VCPKG_TARGET_IS_WINDOWS)
    string(APPEND target -pc-windows-msvc)
elseif(VCPKG_TARGET_IS_OSX)
    string(APPEND target -apple-darwin)
else()
    string(APPEND target -unknown-linux-gnu)
endif()

# all files of source.tar.gz have the same old time, so cargo would take an older build for a new source
file(REMOVE_RECURSE "${CURRENT_BUILDTREES_DIR}/cargo")
vcpkg_execute_required_process(
    COMMAND "${CARGO}" cinstall --release --locked --library-type=${type} --target=${target} --prefix=/ --libdir=/lib
        "--destdir=${CURRENT_PACKAGES_DIR}" "--target-dir=${CURRENT_BUILDTREES_DIR}/cargo"
    WORKING_DIRECTORY "${SOURCE_PATH}"
    LOGNAME "cargo-${TARGET_TRIPLET}")
vcpkg_fixup_pkgconfig()

vcpkg_find_acquire_program(PYTHON3)
vcpkg_execute_required_process(
    COMMAND "${PYTHON3}" packaging/licenses.py "${CURRENT_BUILDTREES_DIR}/licenses"
    WORKING_DIRECTORY "${SOURCE_PATH}"
    LOGNAME "licenses-${TARGET_TRIPLET}")
file(GLOB licenses "${CURRENT_BUILDTREES_DIR}/licenses/*")
vcpkg_install_copyright(FILE_LIST "${SOURCE_PATH}/LICENSE" ${licenses})
file(INSTALL "${CMAKE_CURRENT_LIST_DIR}/usage" DESTINATION "${CURRENT_PACKAGES_DIR}/share/${PORT}")
