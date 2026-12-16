# Private C++20 -fno-exceptions -fno-rtti -fno-lto object libraries for Wirehair V3.
# Scoped strictly to codec/v3/* so legacy Wirehair V1/V2 targets retain C++11 and
# C++ exceptions untouched, while honoring WIREHAIR_STATIC_PIC and MARCH_NATIVE.

if(BUILD_SHARED_LIBS OR WIREHAIR_BUILD_BOTH)
    set(_wh3_pic ON)
else()
    set(_wh3_pic ${WIREHAIR_STATIC_PIC})
endif()

if(NOT MSVC AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
    check_cxx_compiler_flag("-mssse3" _wh3_f_ssse3)
    check_cxx_compiler_flag("-msse4.1" _wh3_f_sse41)
    check_cxx_compiler_flag("-mpclmul" _wh3_f_pclmul)
    check_cxx_compiler_flag("-mpopcnt" _wh3_f_popcnt)
    check_cxx_compiler_flag("-mavx2" _wh3_f_avx2)
    check_cxx_compiler_flag("-mgfni" _wh3_f_gfni)
    check_cxx_compiler_flag("-mvpclmulqdq" _wh3_f_vpclmul)
    check_cxx_compiler_flag("-mavx512f" _wh3_f_avx512f)
    check_cxx_compiler_flag("-mavx512bw" _wh3_f_avx512bw)
    check_cxx_compiler_flag("-mavx512dq" _wh3_f_avx512dq)
    check_cxx_compiler_flag("-mavx512vl" _wh3_f_avx512vl)
endif()

function(wirehair_v3_configure_object target export_def pic_flag)
    set_target_properties(${target} PROPERTIES
        CXX_STANDARD 20
        CXX_STANDARD_REQUIRED ON
        CXX_EXTENSIONS OFF
        POSITION_INDEPENDENT_CODE ${pic_flag}
        INTERPROCEDURAL_OPTIMIZATION OFF)
    target_include_directories(${target} PRIVATE
        "${PROJECT_SOURCE_DIR}/include"
        "${CMAKE_CURRENT_SOURCE_DIR}")
    target_compile_definitions(${target} PRIVATE WIREHAIR_BUILDING=1)
    if(NOT "${export_def}" STREQUAL "")
        target_compile_definitions(${target} PRIVATE "${export_def}")
    endif()
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /GR- /EHs-c-)
        if(NOT CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            target_compile_options(${target} PRIVATE /constexpr:steps1000000)
        endif()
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

function(wirehair_v3_build_variant suffix export_def pic_flag out_var)
    set(_core_tgt "wirehair_v3_core${suffix}")
    add_library(${_core_tgt} OBJECT
        wh3_c_api.cpp
        wh3_r0_cauchy.cpp
        wh3_r1_flat.cpp
        wh3_r2_ring.cpp
        kernels/wh3_kernels_scalar.cpp)
    wirehair_v3_configure_object(${_core_tgt} "${export_def}" ${pic_flag})

    set(_obj_exprs "$<TARGET_OBJECTS:${_core_tgt}>")

    if(NOT MSVC AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
        if(_wh3_f_ssse3 AND _wh3_f_sse41 AND _wh3_f_pclmul)
            set(_t "wirehair_v3_isa_ssse3${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_ssse3.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE -mssse3 -msse4.1 -mpclmul)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_SSSE3=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()

        if(_wh3_f_avx2 AND _wh3_f_pclmul)
            set(_t "wirehair_v3_isa_avx2${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_avx2.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE -mavx2 -mpclmul)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_AVX2=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()

        if(_wh3_f_avx2 AND _wh3_f_gfni AND _wh3_f_pclmul)
            set(_t "wirehair_v3_isa_avx2_gfni${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_avx2_gfni.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE -mavx2 -mgfni -mpclmul)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_AVX2_GFNI=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()

        if(_wh3_f_avx512f AND _wh3_f_avx512bw AND _wh3_f_avx512dq AND _wh3_f_avx512vl AND _wh3_f_avx2 AND _wh3_f_popcnt AND _wh3_f_pclmul)
            set(_t "wirehair_v3_isa_avx512${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_avx512.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE
                -mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx2 -mpopcnt -mpclmul)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_AVX512=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()

        if(_wh3_f_avx512f AND _wh3_f_avx512bw AND _wh3_f_avx512dq AND _wh3_f_avx512vl AND _wh3_f_avx2 AND _wh3_f_popcnt AND _wh3_f_gfni AND _wh3_f_pclmul AND _wh3_f_vpclmul)
            set(_t "wirehair_v3_isa_avx512_gfni${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_avx512_gfni.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE
                -mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx2 -mpopcnt -mgfni -mpclmul -mvpclmulqdq)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_AVX512_GFNI=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()
    elseif(NOT MSVC AND CMAKE_SYSTEM_PROCESSOR MATCHES "^(aarch64|arm64|ARM64)$")
        set(_t "wirehair_v3_isa_neon${suffix}")
        add_library(${_t} OBJECT kernels/wh3_kernels_neon.cpp)
        wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
        if(NOT MARCH_NATIVE)
            if(APPLE)
                target_compile_options(${_t} PRIVATE -mcpu=generic)
            else()
                target_compile_options(${_t} PRIVATE -mcpu=generic -march=armv8-a+simd)
            endif()
        endif()
        target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_NEON=1)
        list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
    endif()

    set(${out_var} "${_obj_exprs}" PARENT_SCOPE)
endfunction()

if(WIN32 AND (WIREHAIR_BUILD_BOTH OR (BUILD_SHARED_LIBS AND (BUILD_TESTS OR WIREHAIR_BUILD_TOOLS))))
    # Windows static and DLL targets require distinct __declspec(dllexport) vs extern definitions (P1-6 / D-P2-3).
    if(BUILD_SHARED_LIBS)
        wirehair_v3_build_variant("" "WIREHAIR_DLL=1" ON _wh3_shared_exprs)
        wirehair_v3_build_variant("_static" "WIREHAIR_STATIC=1" ${WIREHAIR_STATIC_PIC} _wh3_static_exprs)
        set(_wh3_primary_exprs "${_wh3_shared_exprs}")
    else()
        wirehair_v3_build_variant("" "WIREHAIR_STATIC=1" ${WIREHAIR_STATIC_PIC} _wh3_static_exprs)
        wirehair_v3_build_variant("_shared" "WIREHAIR_DLL=1" ON _wh3_shared_exprs)
        set(_wh3_primary_exprs "${_wh3_static_exprs}")
    endif()
else()
    if(BUILD_SHARED_LIBS)
        set(_wh3_exp_def "WIREHAIR_DLL=1")
    elseif(NOT WIREHAIR_BUILD_BOTH)
        set(_wh3_exp_def "WIREHAIR_STATIC=1")
    else()
        set(_wh3_exp_def "")
    endif()
    wirehair_v3_build_variant("" "${_wh3_exp_def}" ${_wh3_pic} _wh3_primary_exprs)
    set(_wh3_shared_exprs "${_wh3_primary_exprs}")
    set(_wh3_static_exprs "${_wh3_primary_exprs}")
endif()

set(WIREHAIR_V3_OBJECT_EXPRESSIONS "${_wh3_primary_exprs}" PARENT_SCOPE)
set(WIREHAIR_V3_SHARED_OBJECT_EXPRESSIONS "${_wh3_shared_exprs}" PARENT_SCOPE)
set(WIREHAIR_V3_STATIC_OBJECT_EXPRESSIONS "${_wh3_static_exprs}" PARENT_SCOPE)
