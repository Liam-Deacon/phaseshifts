# For find_package(phaseshifts 2.0 CONFIG): the version of the pkg-config file. Fits if the first number is the
# same and the version is not older.
file(GLOB _phaseshifts_pc "${CMAKE_CURRENT_LIST_DIR}/../../lib*/pkgconfig/phaseshifts.pc"
    "${CMAKE_CURRENT_LIST_DIR}/../../lib/*/pkgconfig/phaseshifts.pc")
file(STRINGS "${_phaseshifts_pc}" PACKAGE_VERSION REGEX "^Version:")
string(REGEX MATCH "([0-9]+)[.][0-9]+[.][0-9]+" PACKAGE_VERSION "${PACKAGE_VERSION}")
if(PACKAGE_VERSION VERSION_GREATER_EQUAL PACKAGE_FIND_VERSION
    AND (PACKAGE_FIND_VERSION_COUNT EQUAL 0 OR CMAKE_MATCH_1 EQUAL PACKAGE_FIND_VERSION_MAJOR))
    set(PACKAGE_VERSION_COMPATIBLE TRUE)
endif()
if(PACKAGE_VERSION VERSION_EQUAL PACKAGE_FIND_VERSION)
    set(PACKAGE_VERSION_EXACT TRUE)
endif()
