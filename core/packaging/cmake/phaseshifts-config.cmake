# For find_package(phaseshifts CONFIG). Gives the targets
#   phaseshifts::static, phaseshifts::shared   the ones which are installed
#   phaseshifts::phaseshifts                   the static one, or the shared one if BUILD_SHARED_LIBS is on
#                                              or there is no static one
# All places are relative to this file, so the folder can be moved. The folder of the libraries, the version
# and the system libraries for the static library are the ones of the pkg-config file.
# cargo-c after 0.10.28 can write such files itself (package.metadata.capi.cmake). Then these can go.
get_filename_component(_phaseshifts_root "${CMAKE_CURRENT_LIST_DIR}/../.." ABSOLUTE)
file(GLOB _phaseshifts_pc "${_phaseshifts_root}/lib*/pkgconfig/phaseshifts.pc"
    "${_phaseshifts_root}/lib/*/pkgconfig/phaseshifts.pc")
get_filename_component(_phaseshifts_lib "${_phaseshifts_pc}/../.." ABSOLUTE)

if(NOT TARGET phaseshifts::phaseshifts)
    foreach(_phaseshifts_file libphaseshifts.a phaseshifts.lib)
        if(EXISTS "${_phaseshifts_lib}/${_phaseshifts_file}")
            # vcpkg moves the ones of Libs.private to Libs
            file(STRINGS "${_phaseshifts_pc}" _phaseshifts_system REGEX "^Libs(.private)?:")
            string(REGEX MATCHALL " -l[^ ;]+" _phaseshifts_system "${_phaseshifts_system}")
            string(REPLACE " -l" "" _phaseshifts_system "${_phaseshifts_system}")
            # each C compiler takes c, System and msvcrt itself, and Visual Studio decides which runtime
            list(REMOVE_ITEM _phaseshifts_system phaseshifts c System msvcrt)
            list(REMOVE_DUPLICATES _phaseshifts_system)
            add_library(phaseshifts::static STATIC IMPORTED)
            set_target_properties(phaseshifts::static PROPERTIES
                IMPORTED_LOCATION "${_phaseshifts_lib}/${_phaseshifts_file}"
                INTERFACE_LINK_LIBRARIES "${_phaseshifts_system}"
                INTERFACE_INCLUDE_DIRECTORIES "${_phaseshifts_root}/include")
        endif()
    endforeach()
    foreach(_phaseshifts_file libphaseshifts.so libphaseshifts.dylib phaseshifts.dll.lib phaseshifts.dll.a)
        if(EXISTS "${_phaseshifts_lib}/${_phaseshifts_file}")
            add_library(phaseshifts::shared SHARED IMPORTED)
            set_target_properties(phaseshifts::shared PROPERTIES
                IMPORTED_LOCATION "${_phaseshifts_lib}/${_phaseshifts_file}"
                INTERFACE_INCLUDE_DIRECTORIES "${_phaseshifts_root}/include")
            if(_phaseshifts_file MATCHES "dll")
                set_target_properties(phaseshifts::shared PROPERTIES
                    IMPORTED_IMPLIB "${_phaseshifts_lib}/${_phaseshifts_file}"
                    IMPORTED_LOCATION "${_phaseshifts_root}/bin/phaseshifts.dll")
            endif()
        endif()
    endforeach()
    if(TARGET phaseshifts::shared AND (BUILD_SHARED_LIBS OR NOT TARGET phaseshifts::static))
        add_library(phaseshifts::phaseshifts ALIAS phaseshifts::shared)
    elseif(TARGET phaseshifts::static)
        add_library(phaseshifts::phaseshifts ALIAS phaseshifts::static)
    else()
        set(phaseshifts_FOUND FALSE)
        set(phaseshifts_NOT_FOUND_MESSAGE "There is no library in ${_phaseshifts_root}")
    endif()
endif()
