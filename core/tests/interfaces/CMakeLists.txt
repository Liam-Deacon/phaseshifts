# check.c with Visual Studio, for check.sh on Windows. LIBRARY is the static library of cargo.
cmake_minimum_required(VERSION 3.21)
project(check LANGUAGES C)
add_executable(check_c check.c)
target_include_directories(check_c PRIVATE ../../include)
target_link_libraries(check_c PRIVATE "${LIBRARY}")
if(MSVC)
    target_compile_features(check_c PRIVATE c_std_11)
    target_compile_options(check_c PRIVATE /W4)
    target_compile_definitions(check_c PRIVATE _CRT_SECURE_NO_WARNINGS) # fopen and strtok are fine here
    target_link_libraries(check_c PRIVATE kernel32 ntdll userenv ws2_32 dbghelp synchronization) # for the standard library of Rust
endif()
