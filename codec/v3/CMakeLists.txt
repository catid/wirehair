# Private C++20 -fno-exceptions -fno-rtti -fno-lto object libraries for Wirehair V3.
# Scoped strictly to codec/v3/* so legacy Wirehair V1/V2 targets retain C++11 and
# C++ exceptions untouched, while honoring WIREHAIR_STATIC_PIC and MARCH_NATIVE.

if(BUILD_SHARED_LIBS OR WIREHAIR_BUILD_BOTH)
    set(_wh3_pic ON)
else()
    set(_wh3_pic ${WIREHAIR_STATIC_PIC})
endif()

function(wirehair_v3_configure_object target)
    set_target_properties(${target} PROPERTIES
        CXX_STANDARD 20
        CXX_STANDARD_REQUIRED ON
        CXX_EXTENSIONS OFF
        POSITION_INDEPENDENT_CODE ${_wh3_pic}
        INTERPROCEDURAL_OPTIMIZATION OFF)
    target_include_directories(${target} PRIVATE
        "${PROJECT_SOURCE_DIR}/include"
        "${CMAKE_CURRENT_SOURCE_DIR}")
    target_compile_definitions(${target} PRIVATE WIREHAIR_BUILDING=1)
    if(BUILD_SHARED_LIBS)
        target_compile_definitions(${target} PRIVATE WIREHAIR_DLL=1)
    elseif(NOT WIREHAIR_BUILD_BOTH)
        target_compile_definitions(${target} PRIVATE WIREHAIR_STATIC=1)
    endif()
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /GR- /EHs-c-)
        if(WIREHAIR_STRICT_WARNINGS)
            target_compile_options(${target} PRIVATE /WX)
        endif()
    else()
        target_compile_options(${target} PRIVATE
            -Wall -Wextra -fno-exceptions -fno-rtti -fno-lto)
        if(WIREHAIR_STRICT_WARNINGS)
            target_compile_options(${target} PRIVATE -Wpedantic -Werror)
        endif()
    endif()
endfunction()

add_library(wirehair_v3_core OBJECT
    wh3_c_api.cpp
    wh3_r0_cauchy.cpp
    wh3_r1_flat.cpp
    wh3_r2_ring.cpp
    kernels/wh3_kernels_scalar.cpp)
wirehair_v3_configure_object(wirehair_v3_core)

set(_wh3_obj_exprs "$<TARGET_OBJECTS:wirehair_v3_core>")

if(NOT MSVC AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
    check_cxx_compiler_flag("-mssse3" _wh3_f_ssse3)
    check_cxx_compiler_flag("-msse4.1" _wh3_f_sse41)
    check_cxx_compiler_flag("-mpclmul" _wh3_f_pclmul)
    check_cxx_compiler_flag("-mavx2" _wh3_f_avx2)
    check_cxx_compiler_flag("-mgfni" _wh3_f_gfni)
    check_cxx_compiler_flag("-mvpclmulqdq" _wh3_f_vpclmul)
    check_cxx_compiler_flag("-mavx512f" _wh3_f_avx512f)
    check_cxx_compiler_flag("-mavx512bw" _wh3_f_avx512bw)
    check_cxx_compiler_flag("-mavx512dq" _wh3_f_avx512dq)
    check_cxx_compiler_flag("-mavx512vl" _wh3_f_avx512vl)

    if(_wh3_f_ssse3 AND _wh3_f_sse41 AND _wh3_f_pclmul)
        add_library(wirehair_v3_isa_ssse3 OBJECT kernels/wh3_kernels_ssse3.cpp)
        wirehair_v3_configure_object(wirehair_v3_isa_ssse3)
        target_compile_options(wirehair_v3_isa_ssse3 PRIVATE -mssse3 -msse4.1 -mpclmul)
        target_compile_definitions(wirehair_v3_core PRIVATE WH3_COMPILED_SSSE3=1)
        list(APPEND _wh3_obj_exprs "$<TARGET_OBJECTS:wirehair_v3_isa_ssse3>")
    endif()

    if(_wh3_f_avx2 AND _wh3_f_pclmul)
        add_library(wirehair_v3_isa_avx2 OBJECT kernels/wh3_kernels_avx2.cpp)
        wirehair_v3_configure_object(wirehair_v3_isa_avx2)
        target_compile_options(wirehair_v3_isa_avx2 PRIVATE -mavx2 -mpclmul)
        target_compile_definitions(wirehair_v3_core PRIVATE WH3_COMPILED_AVX2=1)
        list(APPEND _wh3_obj_exprs "$<TARGET_OBJECTS:wirehair_v3_isa_avx2>")
    endif()

    if(_wh3_f_avx2 AND _wh3_f_gfni AND _wh3_f_pclmul AND _wh3_f_vpclmul)
        add_library(wirehair_v3_isa_avx2_gfni OBJECT kernels/wh3_kernels_avx2_gfni.cpp)
        wirehair_v3_configure_object(wirehair_v3_isa_avx2_gfni)
        target_compile_options(wirehair_v3_isa_avx2_gfni PRIVATE
            -mavx2 -mgfni -mpclmul -mvpclmulqdq)
        target_compile_definitions(wirehair_v3_core PRIVATE WH3_COMPILED_AVX2_GFNI=1)
        list(APPEND _wh3_obj_exprs "$<TARGET_OBJECTS:wirehair_v3_isa_avx2_gfni>")
    endif()

    if(_wh3_f_avx512f AND _wh3_f_avx512bw AND _wh3_f_avx512dq AND _wh3_f_avx512vl AND _wh3_f_pclmul AND _wh3_f_vpclmul)
        add_library(wirehair_v3_isa_avx512 OBJECT kernels/wh3_kernels_avx512.cpp)
        wirehair_v3_configure_object(wirehair_v3_isa_avx512)
        target_compile_options(wirehair_v3_isa_avx512 PRIVATE
            -mavx512f -mavx512bw -mavx512dq -mavx512vl -mpclmul -mvpclmulqdq)
        target_compile_definitions(wirehair_v3_core PRIVATE WH3_COMPILED_AVX512=1)
        list(APPEND _wh3_obj_exprs "$<TARGET_OBJECTS:wirehair_v3_isa_avx512>")
    endif()

    if(_wh3_f_avx512f AND _wh3_f_avx512bw AND _wh3_f_avx512dq AND _wh3_f_avx512vl AND _wh3_f_gfni AND _wh3_f_pclmul AND _wh3_f_vpclmul)
        add_library(wirehair_v3_isa_avx512_gfni OBJECT kernels/wh3_kernels_avx512_gfni.cpp)
        wirehair_v3_configure_object(wirehair_v3_isa_avx512_gfni)
        target_compile_options(wirehair_v3_isa_avx512_gfni PRIVATE
            -mavx512f -mavx512bw -mavx512dq -mavx512vl -mgfni -mpclmul -mvpclmulqdq)
        target_compile_definitions(wirehair_v3_core PRIVATE WH3_COMPILED_AVX512_GFNI=1)
        list(APPEND _wh3_obj_exprs "$<TARGET_OBJECTS:wirehair_v3_isa_avx512_gfni>")
    endif()
elseif(NOT MSVC AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64|ARM64)$")
    add_library(wirehair_v3_isa_neon OBJECT kernels/wh3_kernels_neon.cpp)
    wirehair_v3_configure_object(wirehair_v3_isa_neon)
    target_compile_definitions(wirehair_v3_core PRIVATE WH3_COMPILED_NEON=1)
    list(APPEND _wh3_obj_exprs "$<TARGET_OBJECTS:wirehair_v3_isa_neon>")
endif()

set(WIREHAIR_V3_OBJECT_EXPRESSIONS "${_wh3_obj_exprs}" PARENT_SCOPE)
