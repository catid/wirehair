cmake_minimum_required(VERSION 3.15)
project(wirehair VERSION 3.0.0 LANGUAGES C CXX)

include(GNUInstallDirs)
include(CMakePackageConfigHelpers)
include(CheckCXXCompilerFlag)

set(WIREHAIR_WASM OFF)
if(EMSCRIPTEN OR WASI OR CMAKE_SYSTEM_NAME MATCHES "^(Emscripten|WASI)$"
   OR CMAKE_SYSTEM_PROCESSOR MATCHES "^wasm" OR CMAKE_CXX_COMPILER_TARGET MATCHES "^wasm")
    set(WIREHAIR_WASM ON)
endif()
set(_wirehair_is_wasm ${WIREHAIR_WASM})
if(NOT WIREHAIR_WASM)
    find_package(Threads REQUIRED)
endif()

option(BUILD_SHARED_LIBS "Build Wirehair as a shared library" OFF)
if(CMAKE_SOURCE_DIR STREQUAL PROJECT_SOURCE_DIR AND NOT WIREHAIR_WASM)
    set(_wirehair_tests_default ON)
else()
    set(_wirehair_tests_default OFF)
endif()
option(BUILD_TESTS "Build and register the Wirehair V3 correctness tests" ${_wirehair_tests_default})
option(MARCH_NATIVE "Tune test/benchmark drivers for the build host (codec/v3 stays ISA-isolated)" OFF)
option(WIREHAIR_BUILD_BOTH "Build both static and shared library variants" OFF)
if(_wirehair_is_wasm)
    set(_wirehair_static_pic_default OFF)
else()
    set(_wirehair_static_pic_default ON)
endif()
option(WIREHAIR_STATIC_PIC "Build static Wirehair objects as position-independent code" ${_wirehair_static_pic_default})
option(WIREHAIR_BUILD_BENCHMARKS "Include benchmark executables in the default build" OFF)
option(WIREHAIR_ENABLE_LIBFUZZER "Build V3 fuzz entry point with Clang libFuzzer main/coverage" OFF)
option(WIREHAIR_STRICT_WARNINGS "Treat compiler warnings as errors for Wirehair targets" OFF)
if(ANDROID)
    set(_wirehair_default_android_16k ON)
else()
    set(_wirehair_default_android_16k OFF)
endif()
option(WIREHAIR_ANDROID_16K_PAGES
    "Align ELF LOAD segments to >= 16 KiB for Android 15+ Play Store compatibility"
    ${_wirehair_default_android_16k})

set(WH_LTO "OFF" CACHE STRING "Link-time optimization mode for non-kernel drivers: OFF, ON, AUTO, or THIN")
set_property(CACHE WH_LTO PROPERTY STRINGS OFF ON AUTO THIN)
set(WH_PGO_MODE "OFF" CACHE STRING "Profile-guided optimization mode: OFF, GENERATE, or USE")
set_property(CACHE WH_PGO_MODE PROPERTY STRINGS OFF GENERATE USE)
set(WH_PGO_DIR "${CMAKE_BINARY_DIR}/pgo" CACHE PATH "Profile data directory for WH_PGO_MODE")

# Detect the actual compiler target architecture (not host/kernel uname -m):
#   - Plain -DCMAKE_SYSTEM_NAME=iOS can leave CMAKE_SYSTEM_PROCESSOR empty
#   - 32-bit armhf Raspberry Pi OS on a 64-bit kernel reports aarch64
#   - CMAKE_OSX_ARCHITECTURES cross-builds can differ from the build host
set(WIREHAIR_PROCESSOR "${CMAKE_SYSTEM_PROCESSOR}")
if(NOT WIREHAIR_WASM AND (APPLE OR CMAKE_CROSSCOMPILING OR CMAKE_SIZEOF_VOID_P EQUAL 4 OR
   NOT WIREHAIR_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$"))
    include(CheckCXXSourceCompiles)
    set(_wh3_saved_try_compile_type "${CMAKE_TRY_COMPILE_TARGET_TYPE}")
    set(CMAKE_TRY_COMPILE_TARGET_TYPE STATIC_LIBRARY)
    check_cxx_source_compiles(
        "#if !defined(__aarch64__) && !defined(_M_ARM64)\n#error Not AArch64\n#endif\nint wh3_arch_probe;\n"
        _wh3_target_is_arm64)
    check_cxx_source_compiles(
        "#if (!defined(__x86_64__) && !defined(_M_X64)) || defined(__arm64ec__) || defined(_M_ARM64EC)\n#error Not x86_64\n#endif\nint wh3_arch_probe;\n"
        _wh3_target_is_x86_64)
    set(CMAKE_TRY_COMPILE_TARGET_TYPE "${_wh3_saved_try_compile_type}")
    if(_wh3_target_is_arm64)
        set(WIREHAIR_PROCESSOR "arm64")
    elseif(_wh3_target_is_x86_64)
        set(WIREHAIR_PROCESSOR "x86_64")
    elseif(APPLE)
        message(WARNING "Wirehair V3: multi-architecture Apple builds get scalar kernels only; "
            "build each architecture separately and merge with lipo")
        set(WIREHAIR_PROCESSOR "unknown")
    elseif(WIREHAIR_PROCESSOR MATCHES "^(aarch64|arm64|arm64e|ARM64|x86_64|AMD64|amd64)$")
        set(WIREHAIR_PROCESSOR "arm")
    endif()
endif()
set(WIREHAIR_ARM64 OFF)
if(WIREHAIR_PROCESSOR MATCHES "^(aarch64|arm64|arm64e|ARM64)$" AND CMAKE_SIZEOF_VOID_P EQUAL 8)
    set(WIREHAIR_ARM64 ON)
endif()

# Set ELF PT_LOAD max-page-size explicitly (never common-page-size):
#   - Non-Android Linux AArch64 uses 65536 (0x10000), valid on 4K (Pi 3/4), 16K (Pi 5), and 64K (Grace/Neoverse-V2) kernels.
#   - Android (every ABI) and non-ARM64 Linux use 16384 (0x4000) for Android 15+ 16 KiB page compatibility.
set(WIREHAIR_PAGE_LINK_OPTIONS "")
if(ANDROID)
    if(WIREHAIR_ANDROID_16K_PAGES)
        set(WIREHAIR_PAGE_LINK_OPTIONS "LINKER:-z,max-page-size=16384")
    endif()
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
    if(WIREHAIR_ARM64)
        set(WIREHAIR_PAGE_LINK_OPTIONS "LINKER:-z,max-page-size=65536")
    else()
        set(WIREHAIR_PAGE_LINK_OPTIONS "LINKER:-z,max-page-size=16384")
    endif()
endif()

set(WIREHAIR_ELF_EXPORT_MAP "${PROJECT_SOURCE_DIR}/abi/wirehair.map")
set(WIREHAIR_MACHO_EXPORT_LIST "")
if(APPLE)
    file(STRINGS "${WIREHAIR_ELF_EXPORT_MAP}"
        _wirehair_export_lines REGEX "^[ \t]*wirehair_[A-Za-z0-9_]+;")
    list(LENGTH _wirehair_export_lines _wirehair_export_count)
    if(NOT _wirehair_export_count EQUAL 26)
        message(FATAL_ERROR "Expected 26 public symbols in ${WIREHAIR_ELF_EXPORT_MAP}")
    endif()
    set(WIREHAIR_MACHO_EXPORT_LIST "${CMAKE_CURRENT_BINARY_DIR}/wirehair-macho.exports")
    file(WRITE "${WIREHAIR_MACHO_EXPORT_LIST}" "")
    foreach(_wirehair_export_line IN LISTS _wirehair_export_lines)
        string(STRIP "${_wirehair_export_line}" _wirehair_export_line)
        if(NOT _wirehair_export_line MATCHES "^wirehair_v3_[A-Za-z0-9_]+;$")
            message(FATAL_ERROR "Malformed public export: '${_wirehair_export_line}'")
        endif()
        string(REGEX REPLACE ";$" "" _wirehair_export_symbol "${_wirehair_export_line}")
        file(APPEND "${WIREHAIR_MACHO_EXPORT_LIST}" "_${_wirehair_export_symbol}\n")
    endforeach()
    set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${WIREHAIR_ELF_EXPORT_MAP}")
endif()

set(WIREHAIR_NATIVE_COMPILE_OPTION "")
check_cxx_compiler_flag("-march=native" WIREHAIR_HAS_MARCH_NATIVE)
if(MARCH_NATIVE)
    if(NOT WIREHAIR_HAS_MARCH_NATIVE)
        message(FATAL_ERROR
            "MARCH_NATIVE=ON was requested, but ${CMAKE_CXX_COMPILER_ID} does not support -march=native")
    endif()
    set(WIREHAIR_NATIVE_COMPILE_OPTION "-march=native")
endif()

set(WIREHAIR_OPT_COMPILE_OPTIONS "")
set(WIREHAIR_OPT_LINK_OPTIONS "")
set(WIREHAIR_DRIVER_LTO_LINK_OPTIONS "")
set(WIREHAIR_PGO_COMPILE_OPTIONS "")
set(WIREHAIR_PGO_OBJECT_DEPENDS "")
if(NOT MSVC)
    string(TOUPPER "${WH_LTO}" WH_LTO_UC)
    set(WH_LTO_FLAG "")
    if(WH_LTO_UC STREQUAL "ON")
        set(WH_LTO_FLAG "-flto")
    elseif(WH_LTO_UC STREQUAL "AUTO")
        set(WH_LTO_FLAG "-flto=auto")
    elseif(WH_LTO_UC STREQUAL "THIN")
        if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            message(FATAL_ERROR "WH_LTO=THIN requires Clang; ${CMAKE_CXX_COMPILER_ID} does not support -flto=thin")
        endif()
        set(WH_LTO_FLAG "-flto=thin")
    elseif(NOT WH_LTO_UC STREQUAL "OFF")
        message(FATAL_ERROR "Unknown WH_LTO='${WH_LTO}' (expected OFF, ON, AUTO, or THIN)")
    endif()
    if(WH_LTO_FLAG)
        list(APPEND WIREHAIR_OPT_COMPILE_OPTIONS "${WH_LTO_FLAG}")
        list(APPEND WIREHAIR_DRIVER_LTO_LINK_OPTIONS "${WH_LTO_FLAG}")
    endif()

    string(TOUPPER "${WH_PGO_MODE}" WH_PGO_UC)
    if(WH_PGO_UC STREQUAL "GENERATE" OR WH_PGO_UC STREQUAL "USE")
        string(STRIP "${WH_PGO_DIR}" _wh_pgo_dir_trimmed)
        if(_wh_pgo_dir_trimmed STREQUAL "")
            message(FATAL_ERROR "WH_PGO_DIR must be a non-empty path when WH_PGO_MODE='${WH_PGO_MODE}'")
        endif()
    endif()
    if(WH_PGO_UC STREQUAL "GENERATE")
        file(MAKE_DIRECTORY "${WH_PGO_DIR}")
        if(CMAKE_C_COMPILER_ID STREQUAL CMAKE_CXX_COMPILER_ID)
            list(APPEND WIREHAIR_PGO_COMPILE_OPTIONS "-fprofile-generate=${WH_PGO_DIR}")
            list(APPEND WIREHAIR_OPT_LINK_OPTIONS "-fprofile-generate=${WH_PGO_DIR}")
        else()
            list(APPEND WIREHAIR_PGO_COMPILE_OPTIONS "$<$<COMPILE_LANGUAGE:CXX>:-fprofile-generate=${WH_PGO_DIR}>")
            list(APPEND WIREHAIR_OPT_LINK_OPTIONS "$<$<LINK_LANGUAGE:CXX>:-fprofile-generate=${WH_PGO_DIR}>")
        endif()
    elseif(WH_PGO_UC STREQUAL "USE")
        set(_wh_clang_prof "${WH_PGO_DIR}")
        if(IS_DIRECTORY "${WH_PGO_DIR}" AND EXISTS "${WH_PGO_DIR}/default.profdata")
            set(_wh_clang_prof "${WH_PGO_DIR}/default.profdata")
        endif()
        set(_wh_has_clang_prof FALSE)
        if(EXISTS "${_wh_clang_prof}" AND NOT IS_DIRECTORY "${_wh_clang_prof}")
            set(_wh_has_clang_prof TRUE)
        endif()

        string(REGEX REPLACE "[/:\\]" "#" _wh_bdir_mangled "${CMAKE_BINARY_DIR}")
        set(_wh_gcda_matching "")
        if(IS_DIRECTORY "${WH_PGO_DIR}")
            file(GLOB _wh_gcda_flat "${WH_PGO_DIR}/*${_wh_bdir_mangled}#*.gcda")
            file(GLOB_RECURSE _wh_gcda_sub "${WH_PGO_DIR}${CMAKE_BINARY_DIR}/*.gcda")
            list(APPEND _wh_gcda_matching ${_wh_gcda_flat} ${_wh_gcda_sub})
            list(REMOVE_DUPLICATES _wh_gcda_matching)
        endif()

        if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            if(NOT _wh_has_clang_prof)
                message(FATAL_ERROR
                    "WH_PGO_MODE=USE (Clang): profile file '${_wh_clang_prof}' not found. "
                    "Merge .profraw files with llvm-profdata merge -output=${WH_PGO_DIR}/default.profdata first.")
            endif()
            list(APPEND WIREHAIR_PGO_OBJECT_DEPENDS "${_wh_clang_prof}")
            list(APPEND WIREHAIR_PGO_COMPILE_OPTIONS
                "$<$<COMPILE_LANGUAGE:CXX>:-fprofile-use=${_wh_clang_prof}>"
                "$<$<COMPILE_LANGUAGE:CXX>:-Wno-profile-instr-out-of-date>"
                "$<$<COMPILE_LANGUAGE:CXX>:-Wno-profile-instr-unprofiled>"
                "$<$<COMPILE_LANGUAGE:CXX>:-Wno-backend-plugin>")
            list(APPEND WIREHAIR_OPT_LINK_OPTIONS
                "$<$<LINK_LANGUAGE:CXX>:-fprofile-use=${_wh_clang_prof}>")
        else()
            if(NOT _wh_gcda_matching)
                message(FATAL_ERROR
                    "WH_PGO_MODE=USE (GCC): no .gcda profile files matching build directory '${CMAKE_BINARY_DIR}' "
                    "found in WH_PGO_DIR='${WH_PGO_DIR}'.")
            endif()
            list(APPEND WIREHAIR_PGO_OBJECT_DEPENDS ${_wh_gcda_matching})
            list(APPEND WIREHAIR_PGO_COMPILE_OPTIONS
                "$<$<COMPILE_LANGUAGE:CXX>:-fprofile-use=${WH_PGO_DIR}>"
                "$<$<COMPILE_LANGUAGE:CXX>:-fprofile-correction>"
                "$<$<COMPILE_LANGUAGE:CXX>:-fprofile-partial-training>"
                "$<$<COMPILE_LANGUAGE:CXX>:-Wno-missing-profile>")
            list(APPEND WIREHAIR_OPT_LINK_OPTIONS
                "$<$<LINK_LANGUAGE:CXX>:-fprofile-use=${WH_PGO_DIR}>"
                "$<$<LINK_LANGUAGE:CXX>:-fprofile-correction>"
                "$<$<LINK_LANGUAGE:CXX>:-Wno-missing-profile>")
        endif()

        if(CMAKE_C_COMPILER_ID STREQUAL CMAKE_CXX_COMPILER_ID)
            if(CMAKE_C_COMPILER_ID MATCHES "Clang" AND _wh_has_clang_prof)
                list(APPEND WIREHAIR_PGO_COMPILE_OPTIONS
                    "$<$<COMPILE_LANGUAGE:C>:-fprofile-use=${_wh_clang_prof}>"
                    "$<$<COMPILE_LANGUAGE:C>:-Wno-profile-instr-out-of-date>"
                    "$<$<COMPILE_LANGUAGE:C>:-Wno-profile-instr-unprofiled>"
                    "$<$<COMPILE_LANGUAGE:C>:-Wno-backend-plugin>")
                list(APPEND WIREHAIR_OPT_LINK_OPTIONS
                    "$<$<LINK_LANGUAGE:C>:-fprofile-use=${_wh_clang_prof}>")
            elseif(NOT CMAKE_C_COMPILER_ID MATCHES "Clang" AND _wh_gcda_matching)
                list(APPEND WIREHAIR_PGO_COMPILE_OPTIONS
                    "$<$<COMPILE_LANGUAGE:C>:-fprofile-use=${WH_PGO_DIR}>"
                    "$<$<COMPILE_LANGUAGE:C>:-fprofile-correction>"
                    "$<$<COMPILE_LANGUAGE:C>:-fprofile-partial-training>"
                    "$<$<COMPILE_LANGUAGE:C>:-Wno-missing-profile>")
                list(APPEND WIREHAIR_OPT_LINK_OPTIONS
                    "$<$<LINK_LANGUAGE:C>:-fprofile-use=${WH_PGO_DIR}>"
                    "$<$<LINK_LANGUAGE:C>:-fprofile-correction>"
                    "$<$<LINK_LANGUAGE:C>:-Wno-missing-profile>")
            endif()
        endif()
    elseif(NOT WH_PGO_UC STREQUAL "OFF")
        message(FATAL_ERROR "Unknown WH_PGO_MODE='${WH_PGO_MODE}' (expected OFF, GENERATE, or USE)")
    endif()
    if(WIREHAIR_PGO_COMPILE_OPTIONS)
        list(APPEND WIREHAIR_OPT_COMPILE_OPTIONS ${WIREHAIR_PGO_COMPILE_OPTIONS})
    endif()
endif()

function(wirehair_apply_driver_options target)
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4)
        if(WIREHAIR_STRICT_WARNINGS)
            target_compile_options(${target} PRIVATE /WX)
        endif()
    else()
        target_compile_options(${target} PRIVATE -Wall -Wextra)
        if(WIREHAIR_STRICT_WARNINGS)
            target_compile_options(${target} PRIVATE -Wpedantic -Werror)
        endif()
    endif()
    if(WIREHAIR_NATIVE_COMPILE_OPTION)
        target_compile_options(${target} PRIVATE "${WIREHAIR_NATIVE_COMPILE_OPTION}")
    endif()
    if(WIREHAIR_OPT_COMPILE_OPTIONS)
        target_compile_options(${target} PRIVATE ${WIREHAIR_OPT_COMPILE_OPTIONS})
    endif()
    if(WIREHAIR_PGO_OBJECT_DEPENDS)
        get_target_property(_wh_tgt_srcs ${target} SOURCES)
        if(_wh_tgt_srcs)
            foreach(_wh_src IN LISTS _wh_tgt_srcs)
                if(NOT _wh_src MATCHES "^\\$<")
                    set_property(SOURCE "${_wh_src}" DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
                        APPEND PROPERTY OBJECT_DEPENDS ${WIREHAIR_PGO_OBJECT_DEPENDS})
                endif()
            endforeach()
        endif()
    endif()
    get_target_property(_wirehair_target_type ${target} TYPE)
    if(NOT _wirehair_target_type STREQUAL "STATIC_LIBRARY" AND
       NOT _wirehair_target_type STREQUAL "OBJECT_LIBRARY")
        if(WIREHAIR_PAGE_LINK_OPTIONS)
            target_link_options(${target} PRIVATE ${WIREHAIR_PAGE_LINK_OPTIONS})
        endif()
        if(WIREHAIR_DRIVER_LTO_LINK_OPTIONS)
            target_link_options(${target} PRIVATE ${WIREHAIR_DRIVER_LTO_LINK_OPTIONS})
        endif()
        if(WIREHAIR_OPT_LINK_OPTIONS)
            target_link_options(${target} PRIVATE ${WIREHAIR_OPT_LINK_OPTIONS})
        endif()
    endif()
endfunction()

function(wirehair_configure_library target variant)
    set_target_properties(${target} PROPERTIES
        LINKER_LANGUAGE CXX
        INTERPROCEDURAL_OPTIMIZATION OFF
        VERSION ${PROJECT_VERSION}
        SOVERSION ${PROJECT_VERSION_MAJOR})
    target_include_directories(${target} PUBLIC
        $<BUILD_INTERFACE:${PROJECT_SOURCE_DIR}/include>
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>)
    if(NOT _wirehair_is_wasm)
        target_link_libraries(${target} PRIVATE Threads::Threads)
    endif()
    if(UNIX AND NOT _wirehair_is_wasm)
        if(variant STREQUAL "STATIC")
            target_link_libraries(${target} PUBLIC m)
        else()
            target_link_libraries(${target} PRIVATE m)
        endif()
    endif()
    if(variant STREQUAL "SHARED")
        target_compile_definitions(${target}
            PRIVATE WIREHAIR_BUILDING=1 WIREHAIR_DLL=1
            INTERFACE WIREHAIR_DLL=1)
        if(ANDROID OR CMAKE_SYSTEM_NAME STREQUAL "Linux")
            target_link_options(${target} PRIVATE
                "LINKER:--version-script=${WIREHAIR_ELF_EXPORT_MAP}")
            set_property(TARGET ${target} APPEND PROPERTY LINK_DEPENDS "${WIREHAIR_ELF_EXPORT_MAP}")
        elseif(APPLE)
            target_link_options(${target} PRIVATE
                "LINKER:-exported_symbols_list,${WIREHAIR_MACHO_EXPORT_LIST}")
            set_property(TARGET ${target} APPEND PROPERTY LINK_DEPENDS
                "${WIREHAIR_ELF_EXPORT_MAP}" "${WIREHAIR_MACHO_EXPORT_LIST}")
        endif()
        if(WIREHAIR_PAGE_LINK_OPTIONS)
            target_link_options(${target} PRIVATE ${WIREHAIR_PAGE_LINK_OPTIONS})
        endif()
        if(NOT MSVC)
            target_link_options(${target} PRIVATE -fno-lto)
        endif()
        if(WIREHAIR_OPT_LINK_OPTIONS)
            target_link_options(${target} PRIVATE ${WIREHAIR_OPT_LINK_OPTIONS})
        endif()
    else()
        target_compile_definitions(${target}
            PRIVATE WIREHAIR_BUILDING=1
            PUBLIC WIREHAIR_STATIC=1)
        set_target_properties(${target} PROPERTIES
            POSITION_INDEPENDENT_CODE ${WIREHAIR_STATIC_PIC})
    endif()
endfunction()

if(BUILD_SHARED_LIBS)
    set(WIREHAIR_PRIMARY_VARIANT SHARED)
else()
    set(WIREHAIR_PRIMARY_VARIANT STATIC)
endif()

add_subdirectory(codec/v3)

set(WIREHAIR_INSTALL_TARGETS wirehair)
add_library(wirehair ${WIREHAIR_PRIMARY_VARIANT} ${WIREHAIR_V3_OBJECT_EXPRESSIONS})
wirehair_configure_library(wirehair ${WIREHAIR_PRIMARY_VARIANT})

if(WIREHAIR_BUILD_BOTH)
    if(WIN32)
        if(BUILD_SHARED_LIBS)
            add_library(wirehair_static STATIC ${WIREHAIR_V3_STATIC_OBJECT_EXPRESSIONS})
            set_target_properties(wirehair_static PROPERTIES OUTPUT_NAME wirehair_static)
            wirehair_configure_library(wirehair_static STATIC)
            list(APPEND WIREHAIR_INSTALL_TARGETS wirehair_static)
        else()
            add_library(wirehair_shared SHARED ${WIREHAIR_V3_SHARED_OBJECT_EXPRESSIONS})
            set_target_properties(wirehair_shared PROPERTIES
                OUTPUT_NAME wirehair_shared
                RUNTIME_OUTPUT_NAME wirehair)
            wirehair_configure_library(wirehair_shared SHARED)
            list(APPEND WIREHAIR_INSTALL_TARGETS wirehair_shared)
        endif()
    else()
        if(BUILD_SHARED_LIBS)
            add_library(wirehair_static STATIC ${WIREHAIR_V3_OBJECT_EXPRESSIONS})
            set_target_properties(wirehair_static PROPERTIES OUTPUT_NAME wirehair)
            wirehair_configure_library(wirehair_static STATIC)
            list(APPEND WIREHAIR_INSTALL_TARGETS wirehair_static)
        else()
            add_library(wirehair_shared SHARED ${WIREHAIR_V3_OBJECT_EXPRESSIONS})
            set_target_properties(wirehair_shared PROPERTIES OUTPUT_NAME wirehair)
            wirehair_configure_library(wirehair_shared SHARED)
            list(APPEND WIREHAIR_INSTALL_TARGETS wirehair_shared)
        endif()
    endif()
endif()
add_library(wirehair::wirehair ALIAS wirehair)

if(WIREHAIR_PRIMARY_VARIANT STREQUAL "STATIC")
    set(WIREHAIR_INTERNAL_LIBRARY wirehair)
elseif(TARGET wirehair_static)
    set(WIREHAIR_INTERNAL_LIBRARY wirehair_static)
else()
    add_library(wirehair_internal_static STATIC EXCLUDE_FROM_ALL ${WIREHAIR_V3_STATIC_OBJECT_EXPRESSIONS})
    wirehair_configure_library(wirehair_internal_static STATIC)
    set(WIREHAIR_INTERNAL_LIBRARY wirehair_internal_static)
endif()

if(NOT _wirehair_is_wasm)
    if(WIREHAIR_BUILD_BENCHMARKS)
        set(WIREHAIR_V3_BENCH_EXCLUDE "")
    else()
        set(WIREHAIR_V3_BENCH_EXCLUDE EXCLUDE_FROM_ALL)
    endif()
    add_executable(wh3_bench ${WIREHAIR_V3_BENCH_EXCLUDE} bench/Wh3Bench.cpp)
    set_target_properties(wh3_bench PROPERTIES
        CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
    wirehair_apply_driver_options(wh3_bench)
    target_link_libraries(wh3_bench PRIVATE wirehair Threads::Threads)
endif()

install(TARGETS ${WIREHAIR_INSTALL_TARGETS}
    EXPORT wirehairTargets
    ARCHIVE DESTINATION ${CMAKE_INSTALL_LIBDIR}
    LIBRARY DESTINATION ${CMAKE_INSTALL_LIBDIR}
    RUNTIME DESTINATION ${CMAKE_INSTALL_BINDIR})
install(DIRECTORY include/ DESTINATION ${CMAKE_INSTALL_INCLUDEDIR})

set(WIREHAIR_PACKAGE_INSTALL_DIR "${CMAKE_INSTALL_LIBDIR}/cmake/wirehair")
set(WIREHAIR_PKGCONFIG_INSTALL_DIR "${CMAKE_INSTALL_LIBDIR}/pkgconfig")
if(IS_ABSOLUTE "${WIREHAIR_PKGCONFIG_INSTALL_DIR}")
    set(WIREHAIR_PC_PREFIX "${CMAKE_INSTALL_PREFIX}")
    set(WIREHAIR_PC_LIBDIR "${CMAKE_INSTALL_LIBDIR}")
else()
    set(_wirehair_pc_prefix_anchor "${CMAKE_CURRENT_BINARY_DIR}/wirehair-pc-prefix-anchor")
    file(RELATIVE_PATH WIREHAIR_PC_PREFIX_RELATIVE
        "${_wirehair_pc_prefix_anchor}/${WIREHAIR_PKGCONFIG_INSTALL_DIR}"
        "${_wirehair_pc_prefix_anchor}")
    unset(_wirehair_pc_prefix_anchor)
    set(WIREHAIR_PC_PREFIX "\${pcfiledir}/${WIREHAIR_PC_PREFIX_RELATIVE}")
    set(WIREHAIR_PC_LIBDIR "\${pcfiledir}/..")
endif()
if(IS_ABSOLUTE "${CMAKE_INSTALL_INCLUDEDIR}")
    set(WIREHAIR_PC_INCLUDEDIR "${CMAKE_INSTALL_INCLUDEDIR}")
else()
    set(WIREHAIR_PC_INCLUDEDIR "\${prefix}/${CMAKE_INSTALL_INCLUDEDIR}")
endif()

list(FIND CMAKE_CXX_IMPLICIT_LINK_LIBRARIES "stdc++" WIREHAIR_PC_LIBSTDCXX_INDEX)
list(FIND CMAKE_CXX_IMPLICIT_LINK_LIBRARIES "c++" WIREHAIR_PC_LIBCXX_INDEX)
if(_wirehair_is_wasm)
    set(WIREHAIR_PC_RUNTIME_LIBS "")
elseif(NOT WIREHAIR_PC_LIBSTDCXX_INDEX EQUAL -1)
    set(WIREHAIR_PC_RUNTIME_LIBS "-lstdc++ -pthread -lm")
elseif(NOT WIREHAIR_PC_LIBCXX_INDEX EQUAL -1)
    set(WIREHAIR_PC_RUNTIME_LIBS "-lc++ -pthread -lm")
elseif(APPLE)
    set(WIREHAIR_PC_RUNTIME_LIBS "-lc++ -pthread -lm")
elseif(ANDROID)
    set(WIREHAIR_PC_RUNTIME_LIBS "-lm")
elseif(CMAKE_CXX_COMPILER_ID MATCHES "GNU|Clang|Intel")
    set(WIREHAIR_PC_RUNTIME_LIBS "-lstdc++ -pthread -lm")
elseif(UNIX OR MINGW)
    message(FATAL_ERROR
        "Cannot determine the C++ runtime needed by static pkg-config users; "
        "implicit libraries are '${CMAKE_CXX_IMPLICIT_LINK_LIBRARIES}'")
else()
    set(WIREHAIR_PC_RUNTIME_LIBS "")
endif()
# A C-only consumer has no C++ linker driver for the static archive.
foreach(_target IN LISTS WIREHAIR_INSTALL_TARGETS)
    get_target_property(_type ${_target} TYPE)
    if(NOT MSVC AND _type STREQUAL "STATIC_LIBRARY" AND WIREHAIR_PC_RUNTIME_LIBS MATCHES "^-l([^ ]+)")
        target_link_libraries(${_target} INTERFACE "$<$<LINK_LANGUAGE:C>:${CMAKE_MATCH_1}>")
    endif()
endforeach()

if(NOT BUILD_SHARED_LIBS AND NOT WIREHAIR_BUILD_BOTH)
    set(WIREHAIR_PC_PUBLIC_RUNTIME_LIBS "${WIREHAIR_PC_RUNTIME_LIBS}")
    set(WIREHAIR_PC_PRIVATE_RUNTIME_LIBS "")
else()
    set(WIREHAIR_PC_PUBLIC_RUNTIME_LIBS "")
    set(WIREHAIR_PC_PRIVATE_RUNTIME_LIBS "${WIREHAIR_PC_RUNTIME_LIBS}")
endif()

configure_file(cmake/wirehair.pc.in "${CMAKE_CURRENT_BINARY_DIR}/wirehair.pc" @ONLY)
configure_package_config_file(
    cmake/wirehairConfig.cmake.in
    "${CMAKE_CURRENT_BINARY_DIR}/wirehairConfig.cmake"
    INSTALL_DESTINATION "${WIREHAIR_PACKAGE_INSTALL_DIR}")
write_basic_package_version_file(
    "${CMAKE_CURRENT_BINARY_DIR}/wirehairConfigVersion.cmake"
    VERSION ${PROJECT_VERSION}
    COMPATIBILITY SameMajorVersion)
install(EXPORT wirehairTargets
    FILE wirehairTargets.cmake
    NAMESPACE wirehair::
    DESTINATION "${WIREHAIR_PACKAGE_INSTALL_DIR}")
install(FILES
    "${CMAKE_CURRENT_BINARY_DIR}/wirehairConfig.cmake"
    "${CMAKE_CURRENT_BINARY_DIR}/wirehairConfigVersion.cmake"
    DESTINATION "${WIREHAIR_PACKAGE_INSTALL_DIR}")
install(FILES "${CMAKE_CURRENT_BINARY_DIR}/wirehair.pc"
    DESTINATION "${WIREHAIR_PKGCONFIG_INSTALL_DIR}")
install(FILES LICENSE
    DESTINATION "${CMAKE_INSTALL_DATADIR}/licenses/wirehair")

if(BUILD_TESTS AND WIREHAIR_WASM)
    message(FATAL_ERROR "BUILD_TESTS=ON is not supported on freestanding single-threaded WIREHAIR_WASM targets; run bindings/wasm/test_node.mjs instead.")
endif()

if(BUILD_TESTS)
    enable_testing()

    set(_wh3_tsan OFF)
    string(CONCAT _wh3_all_flags
        "${CMAKE_C_FLAGS} ${CMAKE_CXX_FLAGS} ${CMAKE_EXE_LINKER_FLAGS} "
        "${CMAKE_C_FLAGS_DEBUG} ${CMAKE_CXX_FLAGS_DEBUG} "
        "${CMAKE_C_FLAGS_RELEASE} ${CMAKE_CXX_FLAGS_RELEASE}")
    if(_wh3_all_flags MATCHES "-fsanitize=([^ ]*,)?thread")
        set(_wh3_tsan ON)
    endif()

    add_executable(wh3_cpp_consumer test/Wh3CppConsumer.cpp)
    target_compile_features(wh3_cpp_consumer PRIVATE cxx_std_20)
    wirehair_apply_driver_options(wh3_cpp_consumer)
    if(MSVC)
        target_compile_options(wh3_cpp_consumer PRIVATE /GR- /EHs-c- /GL-)
    else()
        target_compile_options(wh3_cpp_consumer PRIVATE -fno-exceptions -fno-rtti -fno-lto)
    endif()
    target_link_libraries(wh3_cpp_consumer PRIVATE wirehair)
    add_test(NAME wh3_cpp_consumer COMMAND wh3_cpp_consumer)
    set_tests_properties(wh3_cpp_consumer PROPERTIES LABELS "v3;cpp20;abi" TIMEOUT 60)

    add_executable(wh3_c_consumer test/Wh3CConsumer.c)
    set_target_properties(wh3_c_consumer PROPERTIES
        LINKER_LANGUAGE CXX C_STANDARD 99 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
    wirehair_apply_driver_options(wh3_c_consumer)
    target_compile_definitions(wh3_c_consumer PRIVATE
        "WH3_TEST_COMPILED_NEON_SHA3=$<BOOL:${WIREHAIR_V3_HAS_COMPILED_NEON_SHA3}>"
        "WH3_TEST_COMPILED_NEON_PMULL=${WIREHAIR_V3_HAS_COMPILED_NEON_PMULL}")
    set(_wh3_c_enum_link_opts "")
    if(NOT MSVC AND NOT APPLE AND CMAKE_SIZEOF_VOID_P EQUAL 4)
        check_cxx_compiler_flag("-Wl,--no-enum-size-warning" _wh3_has_no_enum_size_warn)
        if(_wh3_has_no_enum_size_warn)
            set(_wh3_c_enum_link_opts "LINKER:--no-enum-size-warning")
        endif()
    endif()
    if(NOT MSVC)
        target_compile_options(wh3_c_consumer PRIVATE
            -Wall -Wextra -Wpedantic -Wpadded -fshort-enums -Werror)
        if(_wh3_c_enum_link_opts)
            target_link_options(wh3_c_consumer PRIVATE ${_wh3_c_enum_link_opts})
        endif()
    endif()
    target_link_libraries(wh3_c_consumer PRIVATE wirehair)
    add_test(NAME wh3_c_consumer COMMAND wh3_c_consumer)
    set_tests_properties(wh3_c_consumer PROPERTIES LABELS "v3;c99;abi" TIMEOUT 60)

    if(TARGET wirehair_shared)
        add_executable(wh3_c_consumer_shared test/Wh3CConsumer.c)
        set_target_properties(wh3_c_consumer_shared PROPERTIES
            LINKER_LANGUAGE CXX C_STANDARD 99 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
        wirehair_apply_driver_options(wh3_c_consumer_shared)
        target_compile_definitions(wh3_c_consumer_shared PRIVATE
            "WH3_TEST_COMPILED_NEON_SHA3=$<BOOL:${WIREHAIR_V3_HAS_COMPILED_NEON_SHA3}>"
            "WH3_TEST_COMPILED_NEON_PMULL=${WIREHAIR_V3_HAS_COMPILED_NEON_PMULL}")
        if(NOT MSVC)
            target_compile_options(wh3_c_consumer_shared PRIVATE
                -Wall -Wextra -Wpedantic -Wpadded -fshort-enums -Werror)
            if(_wh3_c_enum_link_opts)
                target_link_options(wh3_c_consumer_shared PRIVATE ${_wh3_c_enum_link_opts})
            endif()
        endif()
        target_link_libraries(wh3_c_consumer_shared PRIVATE wirehair_shared)
        add_test(NAME wh3_c_consumer_shared COMMAND wh3_c_consumer_shared)
        set_tests_properties(wh3_c_consumer_shared PROPERTIES LABELS "v3;c99;abi;shared" TIMEOUT 60)
    endif()

    add_executable(test_wh3 test/Wh3Test.cpp)
    set_target_properties(test_wh3 PROPERTIES
        CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
    wirehair_apply_driver_options(test_wh3)
    if(MSVC AND NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
        target_compile_options(test_wh3 PRIVATE /constexpr:steps1000000)
    endif()
    target_compile_definitions(test_wh3 PRIVATE
        "WH3_TEST_COMPILED_NEON_SHA3=$<BOOL:${WIREHAIR_V3_HAS_COMPILED_NEON_SHA3}>"
        "WH3_TEST_COMPILED_NEON_PMULL=${WIREHAIR_V3_HAS_COMPILED_NEON_PMULL}"
        "WH3_REFERENCE_VECTORS_PATH=\"${PROJECT_SOURCE_DIR}/test/vectors/wirehair_v3_reference_vectors.json\"")
    target_link_libraries(test_wh3 PRIVATE ${WIREHAIR_INTERNAL_LIBRARY} Threads::Threads)
    if(_wh3_tsan)
        add_test(NAME test_wh3 COMMAND test_wh3 --fast)
    else()
        add_test(NAME test_wh3 COMMAND test_wh3)
    endif()
    set_tests_properties(test_wh3 PROPERTIES LABELS "v3;e2e;isa;megascale;sanitizer" TIMEOUT 240)

    add_executable(test_wh3_cyclic_burst test/Wh3CyclicBurstTest.cpp)
    set_target_properties(test_wh3_cyclic_burst PROPERTIES
        CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
    wirehair_apply_driver_options(test_wh3_cyclic_burst)
    target_link_libraries(test_wh3_cyclic_burst PRIVATE ${WIREHAIR_INTERNAL_LIBRARY})
    add_test(NAME test_wh3_cyclic_burst COMMAND test_wh3_cyclic_burst)

    add_executable(test_wh3_surplus_prevalidate test/Wh3SurplusPrevalidateTest.cpp)
    set_target_properties(test_wh3_surplus_prevalidate PROPERTIES
        CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
    wirehair_apply_driver_options(test_wh3_surplus_prevalidate)
    target_link_libraries(test_wh3_surplus_prevalidate PRIVATE ${WIREHAIR_INTERNAL_LIBRARY} Threads::Threads)
    add_test(NAME test_wh3_surplus_prevalidate COMMAND test_wh3_surplus_prevalidate)
    set_tests_properties(test_wh3_surplus_prevalidate PROPERTIES LABELS "v3;e2e;surplus;sanitizer" TIMEOUT 120)

    add_executable(wirehair_v3_stateful_fuzz
        codec/fuzz/V3StatefulFuzz.cpp
        codec/fuzz/Wh3FuzzDriver.cpp
        ${WIREHAIR_V3_FUZZ_OBJECT_EXPRESSIONS})
    set_target_properties(wirehair_v3_stateful_fuzz PROPERTIES
        CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
    target_include_directories(wirehair_v3_stateful_fuzz PRIVATE
        "${PROJECT_SOURCE_DIR}/include"
        "${PROJECT_SOURCE_DIR}/codec/fuzz")
    target_compile_definitions(wirehair_v3_stateful_fuzz PRIVATE
        WIREHAIR_STATIC=1
        "WIREHAIR_FUZZ_TARGET_NAME=\"wirehair_v3_stateful_fuzz\""
        "WIREHAIR_FUZZ_CORPUS_MANIFEST=\"${PROJECT_SOURCE_DIR}/codec/fuzz/corpus/v3_stateful/manifest.txt\"")
    wirehair_apply_driver_options(wirehair_v3_stateful_fuzz)
    target_link_libraries(wirehair_v3_stateful_fuzz PRIVATE Threads::Threads)
    if(UNIX)
        target_link_libraries(wirehair_v3_stateful_fuzz PRIVATE m)
    endif()
    if(WIREHAIR_ENABLE_LIBFUZZER)
        target_compile_definitions(wirehair_v3_stateful_fuzz PRIVATE WIREHAIR_ENABLE_LIBFUZZER=1)
        target_compile_options(wirehair_v3_stateful_fuzz PRIVATE -fsanitize=fuzzer)
        target_link_options(wirehair_v3_stateful_fuzz PRIVATE -fsanitize=fuzzer)
    else()
        set(_wh3_fuzz_artifacts "${CMAKE_BINARY_DIR}/Testing/Temporary/wh3-fuzz-artifacts")
        file(MAKE_DIRECTORY "${_wh3_fuzz_artifacts}")
        add_test(NAME wirehair_v3_stateful_fuzz_test
            COMMAND wirehair_v3_stateful_fuzz
                --mutations 2000
                --max-seconds 55
                --seed 0x574856334b303031
                --trace-current
                --artifact-dir "${_wh3_fuzz_artifacts}")
        set_tests_properties(wirehair_v3_stateful_fuzz_test PROPERTIES
            LABELS "fuzz;sanitizer;v3"
            TIMEOUT 60
            PROCESSORS 1)
    endif()

    add_executable(wirehair_v3_boundary_fuzz
        codec/fuzz/V3BoundaryFuzz.cpp
        codec/fuzz/Wh3FuzzDriver.cpp
        ${WIREHAIR_V3_FUZZ_OBJECT_EXPRESSIONS})
    set_target_properties(wirehair_v3_boundary_fuzz PROPERTIES
        CXX_STANDARD 20 CXX_STANDARD_REQUIRED ON CXX_EXTENSIONS OFF)
    target_include_directories(wirehair_v3_boundary_fuzz PRIVATE
        "${PROJECT_SOURCE_DIR}/include"
        "${PROJECT_SOURCE_DIR}/codec/fuzz")
    target_compile_definitions(wirehair_v3_boundary_fuzz PRIVATE
        WIREHAIR_STATIC=1
        "WIREHAIR_FUZZ_TARGET_NAME=\"wirehair_v3_boundary_fuzz\""
        "WIREHAIR_FUZZ_CORPUS_MANIFEST=\"${PROJECT_SOURCE_DIR}/codec/fuzz/corpus/v3_stateful/manifest.txt\"")
    wirehair_apply_driver_options(wirehair_v3_boundary_fuzz)
    target_link_libraries(wirehair_v3_boundary_fuzz PRIVATE Threads::Threads)
    if(UNIX)
        target_link_libraries(wirehair_v3_boundary_fuzz PRIVATE m)
    endif()
    if(WIREHAIR_ENABLE_LIBFUZZER)
        target_compile_definitions(wirehair_v3_boundary_fuzz PRIVATE WIREHAIR_ENABLE_LIBFUZZER=1)
        target_compile_options(wirehair_v3_boundary_fuzz PRIVATE -fsanitize=fuzzer)
        target_link_options(wirehair_v3_boundary_fuzz PRIVATE -fsanitize=fuzzer)
    else()
        add_test(NAME wirehair_v3_boundary_fuzz_test
            COMMAND wirehair_v3_boundary_fuzz
                --mutations 4000
                --max-seconds 55
                --seed 0x57485633424e4431
                --trace-current
                --artifact-dir "${_wh3_fuzz_artifacts}")
        set_tests_properties(wirehair_v3_boundary_fuzz_test PROPERTIES
            LABELS "fuzz;sanitizer;v3"
            TIMEOUT 60
            PROCESSORS 1)
    endif()

    if(ANDROID OR CMAKE_SYSTEM_NAME STREQUAL "Linux")
        set(WIREHAIR_ELF_SHARED_TARGET "")
        if(WIREHAIR_PRIMARY_VARIANT STREQUAL "SHARED")
            set(WIREHAIR_ELF_SHARED_TARGET wirehair)
        elseif(TARGET wirehair_shared)
            set(WIREHAIR_ELF_SHARED_TARGET wirehair_shared)
        endif()
        if(WIREHAIR_ELF_SHARED_TARGET)
            add_test(
                NAME elf_public_exports
                COMMAND ${CMAKE_COMMAND}
                    -DLIBRARY=$<TARGET_FILE:${WIREHAIR_ELF_SHARED_TARGET}>
                    -DMANIFEST=${WIREHAIR_ELF_EXPORT_MAP}
                    -DNM=${CMAKE_NM}
                    -P ${PROJECT_SOURCE_DIR}/test/cmake/CheckElfExports.cmake)
            set_tests_properties(elf_public_exports PROPERTIES
                LABELS "abi;elf;exports" TIMEOUT 30)
            add_test(
                NAME elf_public_exports_negative
                COMMAND ${CMAKE_COMMAND}
                    -DCHECKER=${PROJECT_SOURCE_DIR}/test/cmake/CheckElfExports.cmake
                    -DLIBRARY=$<TARGET_FILE:${WIREHAIR_ELF_SHARED_TARGET}>
                    -DMANIFEST=${WIREHAIR_ELF_EXPORT_MAP}
                    -DNM=${CMAKE_NM}
                    -DWORK_DIR=${CMAKE_CURRENT_BINARY_DIR}/elf-export-negative
                    -P ${PROJECT_SOURCE_DIR}/test/cmake/CheckElfExportsSelfTest.cmake)
            set_tests_properties(elf_public_exports_negative PROPERTIES
                DEPENDS elf_public_exports
                LABELS "abi;elf;exports;negative" TIMEOUT 30)
        endif()
    elseif(APPLE)
        set(WIREHAIR_MACHO_SHARED_TARGET "")
        if(WIREHAIR_PRIMARY_VARIANT STREQUAL "SHARED")
            set(WIREHAIR_MACHO_SHARED_TARGET wirehair)
        elseif(TARGET wirehair_shared)
            set(WIREHAIR_MACHO_SHARED_TARGET wirehair_shared)
        endif()
        if(WIREHAIR_MACHO_SHARED_TARGET AND CMAKE_NM)
            add_test(
                NAME macho_public_exports
                COMMAND ${CMAKE_COMMAND}
                    -DLIBRARY=$<TARGET_FILE:${WIREHAIR_MACHO_SHARED_TARGET}>
                    -DMANIFEST=${WIREHAIR_ELF_EXPORT_MAP}
                    -DNM=${CMAKE_NM}
                    -P ${PROJECT_SOURCE_DIR}/test/cmake/CheckElfExports.cmake)
            set_tests_properties(macho_public_exports PROPERTIES
                LABELS "abi;macho;exports" TIMEOUT 30)
        endif()
    endif()

    if(NOT CMAKE_CROSSCOMPILING)
        find_program(PKG_CONFIG_EXECUTABLE NAMES pkg-config pkgconf)
        get_property(_wh_multi_cfg GLOBAL PROPERTY GENERATOR_IS_MULTI_CONFIG)
        foreach(_pkg_var IN ITEMS static shared both)
            set(_pkg_shared OFF)
            set(_pkg_both OFF)
            if(_pkg_var STREQUAL "shared")
                set(_pkg_shared ON)
            elseif(_pkg_var STREQUAL "both")
                set(_pkg_both ON)
            endif()
            add_test(
                NAME package_${_pkg_var}_e2e
                COMMAND ${CMAKE_COMMAND}
                    -DPROJECT_SOURCE_DIR=${PROJECT_SOURCE_DIR}
                    -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/package-e2e-${_pkg_var}
                    -DTEST_GENERATOR=${CMAKE_GENERATOR}
                    -DTEST_GENERATOR_PLATFORM=${CMAKE_GENERATOR_PLATFORM}
                    -DTEST_GENERATOR_TOOLSET=${CMAKE_GENERATOR_TOOLSET}
                    -DTEST_C_COMPILER=${CMAKE_C_COMPILER}
                    -DTEST_CXX_COMPILER=${CMAKE_CXX_COMPILER}
                    -DTEST_SHARED=${_pkg_shared}
                    -DTEST_BOTH=${_pkg_both}
                    -DTEST_CONFIG=$<CONFIG>
                    -DTEST_STRICT=${WIREHAIR_STRICT_WARNINGS}
                    -DTEST_MANIFEST=${WIREHAIR_ELF_EXPORT_MAP}
                    -DTEST_NM=${CMAKE_NM}
                    -DTEST_PKG_CONFIG=${PKG_CONFIG_EXECUTABLE}
                    -DTEST_PROJECT_VERSION=${PROJECT_VERSION}
                    -P ${PROJECT_SOURCE_DIR}/test/package/RunPackageE2E.cmake)
            set_tests_properties(package_${_pkg_var}_e2e PROPERTIES
                TIMEOUT 240
                LABELS "package;cmake;e2e;ci-once")
        endforeach()

        if(UNIX AND NOT MSVC)
            if(APPLE)
                set(_wh_link_sent "-Wl,-headerpad,0x40")
                set(_wh_link_pat "-headerpad")
                set(_wh_pic_req ON)
            else()
                set(_wh_link_sent "-Wl,--as-needed")
                set(_wh_link_pat "--as-needed")
                set(_wh_pic_req ON)
            endif()
            add_test(
                NAME build_policy_e2e
                COMMAND ${CMAKE_COMMAND}
                    -DPROJECT_SOURCE_DIR=${PROJECT_SOURCE_DIR}
                    -DTEST_ROOT=${CMAKE_CURRENT_BINARY_DIR}/build-policy-e2e
                    -DTEST_GENERATOR=${CMAKE_GENERATOR}
                    -DTEST_GENERATOR_PLATFORM=${CMAKE_GENERATOR_PLATFORM}
                    -DTEST_GENERATOR_TOOLSET=${CMAKE_GENERATOR_TOOLSET}
                    -DTEST_C_COMPILER=${CMAKE_C_COMPILER}
                    -DTEST_CXX_COMPILER=${CMAKE_CXX_COMPILER}
                    -DTEST_CONFIG=$<CONFIG>
                    -DTEST_MULTI_CONFIG=${_wh_multi_cfg}
                    -DTEST_EXE_SUFFIX=${CMAKE_EXECUTABLE_SUFFIX}
                    -DTEST_LINKER_SENTINEL=${_wh_link_sent}
                    -DTEST_LINKER_PATTERN=${_wh_link_pat}
                    -DTEST_PIC_FLAG_REQUIRED=${_wh_pic_req}
                    -P ${PROJECT_SOURCE_DIR}/test/cmake/RunBuildPolicyE2E.cmake)
            set_tests_properties(build_policy_e2e PROPERTIES
                TIMEOUT 240
                RUN_SERIAL TRUE
                LABELS "build;cmake;e2e;ci-once")
        endif()
    endif()
endif()
