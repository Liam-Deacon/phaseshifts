# cmake -B build -DCMAKE_PREFIX_PATH=folder-of-phaseshifts && cmake --build build
cmake_minimum_required(VERSION 3.21)
project(copper LANGUAGES C)

find_package(phaseshifts 2.0 CONFIG REQUIRED)

add_executable(copper main.c)
target_link_libraries(copper PRIVATE phaseshifts::phaseshifts)

enable_testing()
add_test(NAME copper COMMAND copper)
set_tests_properties(copper PROPERTIES PASS_REGULAR_EXPRESSION "100    1\\.41012   -0\\.68180   -0\\.09110    0\\.74147")
