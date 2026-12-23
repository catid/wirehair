# Private C++20 -fno-exceptions -fno-rtti -fno-lto object libraries for Wirehair V3.
# Pure C++20 per-TU SIMD object libraries honoring WIREHAIR_STATIC_PIC and strict per-TU
# baseline ISA isolation (even under MARCH_NATIVE or user -mcpu/-march flags).

if(BUILD_SHARED_LIBS OR WIREHAIR_BUILD_BOTH)
    set(_wh3_pic ON)
else()
    set(_wh3_pic ${WIREHAIR_STATIC_PIC})
endif()

if(DEFINED WIREHAIR_WASM_SIMD128 AND NOT DEFINED WIREHAIR_ENABLE_WASM_SIMD128)
    set(_wh3_wasm_simd_default "${WIREHAIR_WASM_SIMD128}")
else()
    set(_wh3_wasm_simd_default ON)
endif()
option(WIREHAIR_ENABLE_WASM_SIMD128 "Compile WebAssembly SIMD128 kernel TU on wasm targets" ${_wh3_wasm_simd_default})
option(WIREHAIR_WASM_RELAXED_SIMD "Use opt-in Relaxed SIMD swizzles in the WASM SIMD128 kernel TU" OFF)

set(_wh3_x86_baseline_flags "")
set(_wh3_arm64_baseline_flags "")
set(_wh3_arm64_pmull_flags "")
set(_wh3_wasm_baseline_flags "")

if(NOT MSVC AND (WIREHAIR_WASM OR WIREHAIR_PROCESSOR MATCHES "wasm" OR CMAKE_SYSTEM_PROCESSOR MATCHES "wasm" OR WASI OR EMSCRIPTEN))
    check_cxx_compiler_flag("-mno-simd128" _wh3_f_mno_simd128)
    if(_wh3_f_mno_simd128)
        list(APPEND _wh3_wasm_baseline_flags "-mno-simd128")
    endif()
    check_cxx_compiler_flag("-mno-relaxed-simd" _wh3_f_mno_relaxed_simd)
    if(_wh3_f_mno_relaxed_simd)
        list(APPEND _wh3_wasm_baseline_flags "-mno-relaxed-simd")
    endif()
    check_cxx_compiler_flag("-msimd128" _wh3_f_wasm_simd128)
    if(WIREHAIR_WASM_RELAXED_SIMD)
        check_cxx_compiler_flag("-mrelaxed-simd" _wh3_f_wasm_relaxed_simd)
        if(NOT _wh3_f_wasm_relaxed_simd)
            message(FATAL_ERROR "WIREHAIR_WASM_RELAXED_SIMD=ON requires a compiler supporting -mrelaxed-simd")
        endif()
    endif()
elseif(NOT MSVC AND WIREHAIR_PROCESSOR MATCHES "^(x86_64|AMD64|amd64|i[3-6]86|x86)$")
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

    # Explicit baseline x86 SIMD/BMI/POPCNT reset for `wirehair_v3_core*` so global
    # `-march=native` / `CXXFLAGS` never leak AVX/SSE3+/POPCNT/TZCNT/LZCNT into baseline TUs.
    foreach(_rst
            -mno-sse3 -mno-ssse3 -mno-sse4.1 -mno-sse4.2
            -mno-avx -mno-avx2 -mno-avx512f
            -mno-pclmul -mno-vpclmulqdq -mno-gfni -mno-aes -mno-sha
            -mno-popcnt -mno-bmi -mno-bmi2 -mno-lzcnt
            -mno-movbe -mno-adx -mno-f16c -mno-fma)
        string(MAKE_C_IDENTIFIER "wh3_rst${_rst}" _rst_var)
        check_cxx_compiler_flag("${_rst}" ${_rst_var})
        if(${_rst_var})
            list(APPEND _wh3_x86_baseline_flags "${_rst}")
        endif()
    endforeach()
elseif(NOT MSVC AND WIREHAIR_ARM64)
    include(CheckCXXSourceCompiles)
    # P1-16: Fail-closed baseline ARMv8.0-A AdvSIMD isolation (overrides `-mcpu=apple-m1`,
    # `-mcpu=neoverse-v2`, or `MARCH_NATIVE` so `eor3`/SVE/Crypto/LSE `cas*` never leak).
    check_cxx_compiler_flag("-mcpu=generic" _wh3_f_arm_mcpu_generic)
    if(_wh3_f_arm_mcpu_generic)
        list(APPEND _wh3_arm64_baseline_flags "-mcpu=generic")
    endif()
    check_cxx_compiler_flag("-mgeneral-regs-only" _wh3_f_arm_general_regs_only)
    if(NOT APPLE)
        check_cxx_compiler_flag("-mno-outline-atomics" _wh3_f_arm_no_outline_atomics)
        if(_wh3_f_arm_no_outline_atomics)
            list(APPEND _wh3_arm64_baseline_flags "-mno-outline-atomics")
        endif()
    endif()
    set(_wh3_arm64_baseline_verified OFF)
    set(_wh3_arm64_baseline_probe_flags "")
    if(_wh3_f_arm_mcpu_generic)
        list(APPEND _wh3_arm64_baseline_probe_flags "-mcpu=generic")
    endif()
    check_cxx_compiler_flag("-march=armv8-a+simd+nosve+nosha3+nocrypto+nolse" _wh3_f_armv8_nolse)
    if(_wh3_f_armv8_nolse)
        list(APPEND _wh3_arm64_baseline_flags "-march=armv8-a+simd+nosve+nosha3+nocrypto+nolse")
        list(APPEND _wh3_arm64_baseline_probe_flags "-march=armv8-a+simd+nosve+nosha3+nocrypto+nolse")
        set(_wh3_arm64_baseline_verified ON)
    else()
        check_cxx_compiler_flag("-march=armv8-a+simd+nosve+nosha3+nocrypto" _wh3_f_armv8_strict)
        if(_wh3_f_armv8_strict)
            list(APPEND _wh3_arm64_baseline_flags "-march=armv8-a+simd+nosve+nosha3+nocrypto")
            list(APPEND _wh3_arm64_baseline_probe_flags "-march=armv8-a+simd+nosve+nosha3+nocrypto")
            set(_wh3_arm64_baseline_verified ON)
        elseif(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            check_cxx_compiler_flag("-march=armv8-a+simd" _wh3_f_armv8_simd)
            if(_wh3_f_armv8_simd)
                list(APPEND _wh3_arm64_baseline_flags "-march=armv8-a+simd")
                list(APPEND _wh3_arm64_baseline_probe_flags "-march=armv8-a+simd")
            endif()
            list(APPEND _wh3_arm64_baseline_flags
                "SHELL:-Xclang -target-feature -Xclang -sha3"
                "SHELL:-Xclang -target-feature -Xclang -crypto"
                "SHELL:-Xclang -target-feature -Xclang -sve"
                "SHELL:-Xclang -target-feature -Xclang -lse")
            list(APPEND _wh3_arm64_baseline_probe_flags
                -Xclang -target-feature -Xclang -sha3
                -Xclang -target-feature -Xclang -crypto
                -Xclang -target-feature -Xclang -sve
                -Xclang -target-feature -Xclang -lse)
            set(_wh3_saved_req_opts "${CMAKE_REQUIRED_FLAGS}")
            string(JOIN " " _wh3_base_join ${_wh3_arm64_baseline_probe_flags})
            set(CMAKE_REQUIRED_FLAGS "${_wh3_saved_req_opts} ${_wh3_base_join}")
            check_cxx_source_compiles(
                "#include <arm_neon.h>
int main(){ poly8x8_t a=vdup_n_p8(1); return vgetq_lane_u16(vreinterpretq_u16_p16(vmull_p8(a,a)),0); }
"
                _wh3_clang_nocrypto_ok)
            set(CMAKE_REQUIRED_FLAGS "${_wh3_saved_req_opts}")
            if(_wh3_clang_nocrypto_ok)
                set(_wh3_arm64_baseline_verified ON)
            endif()
        endif()
    endif()
    if(NOT _wh3_arm64_baseline_verified)
        message(FATAL_ERROR
            "Wirehair V3 requires verified ARMv8.0-A +nocrypto baseline compiler flags on ${CMAKE_CXX_COMPILER_ID}")
    endif()

    # P1-17: Isolated 8th TU (P-03) — require BOTH an explicit +aes/+crypto arch flag AND a
    # passing `vmull_p64` + `vmull_high_p64` intrinsic compile probe (never `-mcpu=generic` alone!).
    set(_wh3_found_pm_flag "")
    foreach(_pm_flag
            "-march=armv8-a+simd+aes+nosve+nosha3+nolse"
            "-march=armv8-a+simd+aes+nosve+nosha3"
            "-march=armv8-a+simd+crypto+nosve+nosha3"
            "-march=armv8-a+simd+aes"
            "-march=armv8-a+simd+crypto")
        string(MAKE_C_IDENTIFIER "wh3_pm${_pm_flag}" _pm_var)
        check_cxx_compiler_flag("${_pm_flag}" ${_pm_var})
        if(${_pm_var})
            set(_wh3_found_pm_flag "${_pm_flag}")
            break()
        endif()
    endforeach()
    if(NOT "${_wh3_found_pm_flag}" STREQUAL "")
        set(_wh3_cand_pmull "")
        if(_wh3_f_arm_mcpu_generic)
            list(APPEND _wh3_cand_pmull "-mcpu=generic")
        endif()
        list(APPEND _wh3_cand_pmull "${_wh3_found_pm_flag}")
        set(_wh3_saved_req_opts "${CMAKE_REQUIRED_FLAGS}")
        string(JOIN " " _wh3_pm_join ${_wh3_cand_pmull})
        set(CMAKE_REQUIRED_FLAGS "${_wh3_saved_req_opts} ${_wh3_pm_join}")
        check_cxx_source_compiles(
            "#include <arm_neon.h>
int main(){ poly64x2_t a=vdupq_n_p64(3); poly128_t r=vmull_p64(vgetq_lane_p64(a,0),vgetq_lane_p64(a,1)); poly128_t h=vmull_high_p64(a,a); return (int)vgetq_lane_u64(veorq_u64(vreinterpretq_u64_p128(r),vreinterpretq_u64_p128(h)),0); }
"
            _wh3_arm64_pmull_intrinsics_ok)
        set(CMAKE_REQUIRED_FLAGS "${_wh3_saved_req_opts}")
        if(_wh3_arm64_pmull_intrinsics_ok)
            set(_wh3_arm64_pmull_flags ${_wh3_cand_pmull})
            # Keep the architecture at v8.0, enabling only the extensions
            # required by this leaf. SHA3 does not imply PMULL in HWCAP.
            set(_wh3_arm64_sha3_ok OFF)
            foreach(_arch "-march=armv8-a+simd+aes+sha3+nosve+nolse"
                          "-march=armv8-a+simd+aes+sha3"
                          "-march=armv8.2-a+simd+aes+sha3+nosve+nolse")
                set(_wh3_sha3_flags ${_wh3_cand_pmull})
                list(POP_BACK _wh3_sha3_flags)
                list(APPEND _wh3_sha3_flags "${_arch}")
                string(JOIN " " _opts ${_wh3_sha3_flags})
                set(CMAKE_REQUIRED_FLAGS "${_wh3_saved_req_opts} ${_opts}")
                string(MAKE_C_IDENTIFIER "wh3_sha3_${_arch}" _probe)
                check_cxx_source_compiles(
                    "#include <arm_neon.h>
#if defined(__ARM_FEATURE_SVE) || defined(__ARM_FEATURE_ATOMICS)
#error Unexpected SVE or LSE
#endif
int main() {
    poly64x2_t p = vdupq_n_p64(3);
    uint8x16_t a = vreinterpretq_u8_p128(vmull_high_p64(p, p));
    return vgetq_lane_u8(veor3q_u8(a, a, a), 0);
}" ${_probe})
                set(CMAKE_REQUIRED_FLAGS "${_wh3_saved_req_opts}")
                if(${_probe})
                    set(_wh3_arm64_sha3_ok ON)
                    break()
                endif()
            endforeach()
        endif()
    endif()
elseif(MSVC AND WIREHAIR_ARM64)
    include(CheckCXXSourceCompiles)
    check_cxx_source_compiles(
        "#include <arm_neon.h>
int main(){ poly64x2_t a=vdupq_n_p64(3); poly128_t r=vmull_p64(vgetq_lane_p64(a,0),vgetq_lane_p64(a,1)); poly128_t h=vmull_high_p64(a,a); return (int)vgetq_lane_u64(veorq_u64(vreinterpretq_u64_p128(r),vreinterpretq_u64_p128(h)),0); }
"
        _wh3_msvc_arm64_pmull_ok)
    if(_wh3_msvc_arm64_pmull_ok AND CMAKE_CXX_COMPILER_ID STREQUAL "Clang")
        set(_wh3_saved_req_opts "${CMAKE_REQUIRED_FLAGS}")
        set(CMAKE_REQUIRED_FLAGS "${_wh3_saved_req_opts} /clang:-march=armv8.2-a+crypto+sha3")
        check_cxx_source_compiles(
            "#include <arm_neon.h>
int main(){ poly64x2_t p=vdupq_n_p64(1); uint8x16_t a=vreinterpretq_u8_p128(vmull_high_p64(p,p)); return vgetq_lane_u8(veor3q_u8(a,a,a),0); }
"
            _wh3_msvc_clangcl_arm64_sha3_ok)
        set(CMAKE_REQUIRED_FLAGS "${_wh3_saved_req_opts}")
        if(_wh3_msvc_clangcl_arm64_sha3_ok)
            set(_wh3_sha3_flags "/clang:-march=armv8.2-a+crypto+sha3")
            set(_wh3_arm64_sha3_ok ON)
        endif()
    endif()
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
    if(BUILD_TESTS)
        target_compile_definitions(${target} PRIVATE WH3_TEST_HOOKS=1)
    endif()
    if(NOT "${export_def}" STREQUAL "")
        target_compile_definitions(${target} PRIVATE "${export_def}")
    endif()
    if(MSVC)
        target_compile_options(${target} PRIVATE /W4 /GR- /EHs-c-)
        if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
            target_compile_options(${target} PRIVATE /clang:-fno-lto /clang:-Wvla /clang:-Werror=vla)
        else()
            target_compile_options(${target} PRIVATE /GL- /constexpr:steps1000000)
        endif()
        if(WIREHAIR_STRICT_WARNINGS)
            target_compile_options(${target} PRIVATE /WX)
        endif()
    else()
        target_compile_options(${target} PRIVATE
            -Wall -Wextra -Wvla -Werror=vla -fno-exceptions -fno-rtti -fno-lto)
        if(WIREHAIR_STRICT_WARNINGS)
            target_compile_options(${target} PRIVATE -Wpedantic -Werror)
        endif()
        if(WIREHAIR_PGO_COMPILE_OPTIONS)
            target_compile_options(${target} PRIVATE ${WIREHAIR_PGO_COMPILE_OPTIONS})
        endif()
        if(WIREHAIR_PGO_OBJECT_DEPENDS)
            get_target_property(_wh3_srcs ${target} SOURCES)
            if(_wh3_srcs)
                foreach(_wh3_s IN LISTS _wh3_srcs)
                    set_property(SOURCE "${_wh3_s}" DIRECTORY "${CMAKE_CURRENT_SOURCE_DIR}"
                        APPEND PROPERTY OBJECT_DEPENDS ${WIREHAIR_PGO_OBJECT_DEPENDS})
                endforeach()
            endif()
        endif()
    endif()
endfunction()

function(wirehair_v3_build_variant suffix export_def pic_flag out_var)
    set(_core_tgt "wirehair_v3_core${suffix}")
    add_library(${_core_tgt} OBJECT
        wh3_c_api.cpp
        wh3_prf.cpp
        wh3_pencil_solver.cpp
        kernels/wh3_kernels_scalar.cpp)
    wirehair_v3_configure_object(${_core_tgt} "${export_def}" ${pic_flag})

    if(_wh3_x86_baseline_flags)
        target_compile_options(${_core_tgt} PRIVATE ${_wh3_x86_baseline_flags})
    endif()
    if(_wh3_arm64_baseline_flags)
        target_compile_options(${_core_tgt} PRIVATE ${_wh3_arm64_baseline_flags})
        if(_wh3_f_arm_general_regs_only)
            target_compile_options(${_core_tgt} PRIVATE -mgeneral-regs-only)
        endif()
    endif()
    if(_wh3_wasm_baseline_flags)
        target_compile_options(${_core_tgt} PRIVATE ${_wh3_wasm_baseline_flags})
    endif()

    set(_obj_exprs "$<TARGET_OBJECTS:${_core_tgt}>")

    # P2A-P1-24: Runtime x86 CPUID+XGETBV dispatch is x86_64-only; do not compile dead SIMD TUs on 32-bit i386.
    if(WIREHAIR_WASM OR WIREHAIR_PROCESSOR MATCHES "wasm" OR CMAKE_SYSTEM_PROCESSOR MATCHES "wasm" OR WASI OR EMSCRIPTEN)
        if(WIREHAIR_ENABLE_WASM_SIMD128 AND _wh3_f_wasm_simd128)
            set(_t "wirehair_v3_isa_wasm_simd128${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_wasm_simd128.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE -msimd128)
            if(WIREHAIR_WASM_RELAXED_SIMD)
                target_compile_options(${_t} PRIVATE -mrelaxed-simd)
            endif()
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_WASM_SIMD128=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()
    elseif(MSVC AND CMAKE_SIZEOF_VOID_P EQUAL 8 AND WIREHAIR_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
        foreach(_leaf ssse3 avx2 avx2_gfni avx512 avx512_gfni)
            set(_t "wirehair_v3_isa_${_leaf}${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_${_leaf}.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            if(_leaf STREQUAL "ssse3")
                # Native x64 cl.exe exposes SSSE3/SSE4.1/PCLMULQDQ intrinsics without /arch:AVX (preserves non-VEX encoding).
                set(_arch "")
                set(_flags -mssse3 -msse4.1 -mpclmul)
            elseif(_leaf MATCHES "^avx2")
                set(_arch AVX2)
                set(_flags -mavx2 -mpclmul)
            else()
                set(_arch AVX512)
                set(_flags -mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx2 -mpopcnt -mpclmul)
            endif()
            if(CMAKE_CXX_COMPILER_ID MATCHES "Clang")
                if(_leaf MATCHES "gfni$")
                    list(APPEND _flags -mgfni)
                endif()
                if(_leaf STREQUAL "avx512_gfni")
                    list(APPEND _flags -mvpclmulqdq)
                endif()
                list(TRANSFORM _flags PREPEND "/clang:")
                target_compile_options(${_t} PRIVATE ${_flags})
            elseif(_arch)
                target_compile_options(${_t} PRIVATE /arch:${_arch})
            endif()
            string(TOUPPER "${_leaf}" _isa)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_${_isa}=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endforeach()
    elseif(NOT MSVC AND CMAKE_SIZEOF_VOID_P EQUAL 8 AND WIREHAIR_PROCESSOR MATCHES "^(x86_64|AMD64|amd64)$")
        if(_wh3_f_ssse3 AND _wh3_f_sse41 AND _wh3_f_pclmul)
            set(_t "wirehair_v3_isa_ssse3${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_ssse3.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE ${_wh3_x86_baseline_flags} -mssse3 -msse4.1 -mpclmul)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_SSSE3=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()

        if(_wh3_f_avx2 AND _wh3_f_pclmul)
            set(_t "wirehair_v3_isa_avx2${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_avx2.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE ${_wh3_x86_baseline_flags} -mavx2 -mpclmul)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_AVX2=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()

        if(_wh3_f_avx2 AND _wh3_f_gfni AND _wh3_f_pclmul)
            set(_t "wirehair_v3_isa_avx2_gfni${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_avx2_gfni.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE ${_wh3_x86_baseline_flags} -mavx2 -mgfni -mpclmul)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_AVX2_GFNI=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()

        if(_wh3_f_avx512f AND _wh3_f_avx512bw AND _wh3_f_avx512dq AND _wh3_f_avx512vl AND _wh3_f_avx2 AND _wh3_f_popcnt AND _wh3_f_pclmul)
            set(_t "wirehair_v3_isa_avx512${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_avx512.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE
                ${_wh3_x86_baseline_flags}
                -mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx2 -mpopcnt -mpclmul)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_AVX512=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()

        if(_wh3_f_avx512f AND _wh3_f_avx512bw AND _wh3_f_avx512dq AND _wh3_f_avx512vl AND _wh3_f_avx2 AND _wh3_f_popcnt AND _wh3_f_gfni AND _wh3_f_pclmul AND _wh3_f_vpclmul)
            set(_t "wirehair_v3_isa_avx512_gfni${suffix}")
            add_library(${_t} OBJECT kernels/wh3_kernels_avx512_gfni.cpp)
            wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
            target_compile_options(${_t} PRIVATE
                ${_wh3_x86_baseline_flags}
                -mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx2 -mpopcnt -mgfni -mpclmul -mvpclmulqdq)
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_AVX512_GFNI=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")
        endif()
    elseif(WIREHAIR_ARM64)
        set(_t "wirehair_v3_isa_neon${suffix}")
        add_library(${_t} OBJECT kernels/wh3_kernels_neon.cpp)
        wirehair_v3_configure_object(${_t} "${export_def}" ${pic_flag})
        if(NOT MSVC AND _wh3_arm64_baseline_flags)
            target_compile_options(${_t} PRIVATE ${_wh3_arm64_baseline_flags})
        endif()
        target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_NEON=1)
        list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_t}>")

        if((NOT MSVC AND _wh3_arm64_pmull_flags) OR (MSVC AND _wh3_msvc_arm64_pmull_ok))
            set(_tp "wirehair_v3_isa_neon_pmull${suffix}")
            add_library(${_tp} OBJECT kernels/wh3_kernels_neon_pmull.cpp)
            wirehair_v3_configure_object(${_tp} "${export_def}" ${pic_flag})
            if(NOT MSVC)
                target_compile_options(${_tp} PRIVATE ${_wh3_arm64_pmull_flags})
            endif()
            target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_NEON_PMULL=1)
            list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_tp}>")
            if(_wh3_arm64_sha3_ok)
                set(_ts "wirehair_v3_isa_neon_sha3${suffix}")
                add_library(${_ts} OBJECT kernels/wh3_kernels_neon_sha3.cpp)
                wirehair_v3_configure_object(${_ts} "${export_def}" ${pic_flag})
                target_compile_options(${_ts} PRIVATE ${_wh3_sha3_flags})
                target_compile_definitions(${_core_tgt} PRIVATE WH3_COMPILED_NEON_SHA3=1)
                list(APPEND _obj_exprs "$<TARGET_OBJECTS:${_ts}>")
            endif()
        endif()
    endif()

    set(${out_var} "${_obj_exprs}" PARENT_SCOPE)
endfunction()

if(WIN32 AND (WIREHAIR_BUILD_BOTH OR (BUILD_SHARED_LIBS AND BUILD_TESTS)))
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

set(_wh3_fuzz_exprs "${_wh3_static_exprs}")
if(BUILD_TESTS AND WIREHAIR_ENABLE_LIBFUZZER)
    wirehair_v3_build_variant("_fuzz" "WIREHAIR_STATIC=1" ${WIREHAIR_STATIC_PIC} _wh3_fuzz_exprs)
    foreach(_fexpr IN LISTS _wh3_fuzz_exprs)
        string(REPLACE "$<TARGET_OBJECTS:" "" _ftgt "${_fexpr}")
        string(REPLACE ">" "" _ftgt "${_ftgt}")
        set_target_properties(${_ftgt} PROPERTIES EXCLUDE_FROM_ALL TRUE)
        target_compile_options(${_ftgt} PRIVATE -fsanitize=fuzzer-no-link)
    endforeach()
endif()

set(_wh3_has_compiled_neon_pmull 0)
if(WIREHAIR_ARM64)
    if((NOT MSVC AND _wh3_arm64_pmull_flags) OR (MSVC AND _wh3_msvc_arm64_pmull_ok))
        set(_wh3_has_compiled_neon_pmull 1)
    endif()
endif()
set(WIREHAIR_V3_HAS_COMPILED_NEON_PMULL "${_wh3_has_compiled_neon_pmull}" PARENT_SCOPE)
set(WIREHAIR_V3_OBJECT_EXPRESSIONS "${_wh3_primary_exprs}" PARENT_SCOPE)
set(WIREHAIR_V3_SHARED_OBJECT_EXPRESSIONS "${_wh3_shared_exprs}" PARENT_SCOPE)
set(WIREHAIR_V3_STATIC_OBJECT_EXPRESSIONS "${_wh3_static_exprs}" PARENT_SCOPE)
set(WIREHAIR_V3_FUZZ_OBJECT_EXPRESSIONS "${_wh3_fuzz_exprs}" PARENT_SCOPE)
set(WIREHAIR_V3_HAS_COMPILED_NEON_SHA3 "${_wh3_arm64_sha3_ok}" PARENT_SCOPE)
