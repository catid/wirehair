#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [[ -n "${WIREHAIR_SRC_DIR:-}" ]]; then
    SRC_ROOT="$WIREHAIR_SRC_DIR"
elif [[ -f "$SCRIPT_DIR/../../include/wirehair/wirehair_v3.h" && -f "$SCRIPT_DIR/../../codec/v3/wh3_c_api.cpp" ]]; then
    SRC_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"
else
    echo "error: could not locate Wirehair V3 source root; set WIREHAIR_SRC_DIR" >&2
    exit 1
fi

if [[ ! -f "$SRC_ROOT/include/wirehair/wirehair_v3.h" || ! -f "$SRC_ROOT/codec/v3/wh3_c_api.cpp" ]]; then
    echo "error: WIREHAIR_SRC_DIR=$SRC_ROOT missing include/wirehair/wirehair_v3.h or codec/v3/wh3_c_api.cpp" >&2
    exit 1
fi

CXX="${CXX:-c++}"
AR="${AR:-ar}"

# P1-R4-05 & P2: Parse quote-preserving CXXFLAGS without eval BEFORE target detection!
EXTRA_CXXFLAGS=()
if [[ -n "${CXXFLAGS:-}" ]]; then
    _raw="$CXXFLAGS"
    _len=${#_raw}
    _tok=""
    _in_tok=0
    _sq=0
    _dq=0
    _esc=0
    for (( _i=0; _i<_len; _i++ )); do
        _ch="${_raw:_i:1}"
        if (( _esc )); then
            if [[ "$_ch" != $'\n' ]]; then
                if (( _dq )); then
                    case "$_ch" in
                        '"'|'\'|'$'|'`') _tok+="$_ch" ;;
                        *) _tok+="\\$_ch" ;;
                    esac
                else
                    _tok+="$_ch"
                    _in_tok=1
                fi
            fi
            _esc=0
        elif (( _sq )); then
            if [[ "$_ch" == "'" ]]; then
                _sq=0
            else
                _tok+="$_ch"
            fi
            _in_tok=1
        elif (( _dq )); then
            if [[ "$_ch" == '"' ]]; then
                _dq=0
            elif [[ "$_ch" == '\' ]]; then
                _esc=1
            else
                _tok+="$_ch"
            fi
            _in_tok=1
        else
            case "$_ch" in
                [[:space:]])
                    if (( _in_tok )); then
                        EXTRA_CXXFLAGS+=("$_tok")
                        _tok=""
                        _in_tok=0
                    fi
                    ;;
                "'")
                    _sq=1
                    _in_tok=1
                    ;;
                '"')
                    _dq=1
                    _in_tok=1
                    ;;
                '\')
                    _esc=1
                    ;;
                *)
                    _tok+="$_ch"
                    _in_tok=1
                    ;;
            esac
        fi
    done
    if (( _sq || _dq || _esc )); then
        echo "error: unterminated quote or escape in CXXFLAGS" >&2
        exit 1
    fi
    if (( _in_tok )); then
        EXTRA_CXXFLAGS+=("$_tok")
    fi
fi

OUT_DIR="$SCRIPT_DIR/native"
OBJ_DIR="$OUT_DIR/obj"
rm -rf "$OBJ_DIR"
mkdir -p "$OUT_DIR/include/wirehair" "$OBJ_DIR"
cp -f "$SRC_ROOT/include/wirehair/wirehair_v3.h" "$OUT_DIR/include/wirehair/wirehair_v3.h"

_dm_err="$OBJ_DIR/dumpmachine.err"
if ! TARGET_TRIPLE="$("$CXX" ${EXTRA_CXXFLAGS[@]+"${EXTRA_CXXFLAGS[@]}"} -dumpmachine 2>"$_dm_err")"; then
    echo "error: target triple detection failed ($CXX -dumpmachine); check CXX and CXXFLAGS" >&2
    cat "$_dm_err" >&2 || true
    rm -f "$_dm_err"
    exit 1
fi
rm -f "$_dm_err"
if [[ -z "$TARGET_TRIPLE" ]]; then
    echo "error: $CXX -dumpmachine returned an empty target triple" >&2
    exit 1
fi
case "$TARGET_TRIPLE" in
    aarch64*|arm64*) ARCH="aarch64" ;;
    x86_64*|amd64*)  ARCH="x86_64" ;;
    i*86*)           ARCH="i686" ;;
    *)               ARCH="$(uname -m)" ;;
esac

COMMON_FLAGS=(
    -std=c++20 -O3 -fPIC
    ${EXTRA_CXXFLAGS[@]+"${EXTRA_CXXFLAGS[@]}"}
    -fno-exceptions -fno-rtti -fno-lto
    -Wall -Wextra -Wvla -Werror=vla
    -DWIREHAIR_BUILDING=1 -DWIREHAIR_STATIC=1
    "-I$SRC_ROOT/include"
    "-I$SRC_ROOT/codec/v3"
    "-I$SCRIPT_DIR/native_src"
)

_sanity_err="$OBJ_DIR/sanity_probe.err"
if ! "$CXX" "${COMMON_FLAGS[@]}" -x c++ -fsyntax-only - <<< 'int wh3_go_sanity = 0;' >/dev/null 2>"$_sanity_err"; then
    echo "error: C++ compiler/CXXFLAGS sanity probe failed" >&2
    cat "$_sanity_err" >&2 || true
    rm -f "$_sanity_err"
    exit 1
fi
rm -f "$_sanity_err"

supports_flags() {
    "$CXX" "${COMMON_FLAGS[@]}" -x c++ -fsyntax-only ${@+"$@"} - <<< 'int main(){return 0;}' >/dev/null 2>&1
}

verifies_arm64_baseline_no_leak() {
    local err_log="$OBJ_DIR/arm64_noleak_probe.err"
    if "$CXX" "${COMMON_FLAGS[@]}" ${@+"$@"} -x c++ -fsyntax-only - >/dev/null 2>"$err_log" << 'EOF'
#if defined(__ARM_FEATURE_CRYPTO) || defined(__ARM_FEATURE_AES) || defined(__ARM_FEATURE_PMULL) || \
    defined(__ARM_FEATURE_SHA2) || defined(__ARM_FEATURE_SHA3) || defined(__ARM_FEATURE_SHA512) || \
    defined(__ARM_FEATURE_SM3) || defined(__ARM_FEATURE_SM4) || \
    defined(__ARM_FEATURE_SVE) || defined(__ARM_FEATURE_SVE2) || \
    defined(__ARM_FEATURE_SME) || defined(__ARM_FEATURE_SME2) || \
    defined(__ARM_FEATURE_ATOMICS) || defined(__ARM_FEATURE_CRC32) || defined(__ARM_FEATURE_RCPC) || \
    defined(__ARM_FEATURE_DOTPROD) || defined(__ARM_FEATURE_MATMUL_INT8) || defined(__ARM_FEATURE_BF16) || \
    defined(__ARM_FEATURE_FP16_VECTOR_ARITHMETIC) || defined(__ARM_FEATURE_FP16_SCALAR_ARITHMETIC) || \
    defined(__ARM_FEATURE_FP16_FML) || defined(__ARM_FEATURE_QRDMX) || \
    defined(__ARM_FEATURE_JCVT) || defined(__ARM_FEATURE_COMPLEX) || defined(__ARM_FEATURE_FRINT) || \
    defined(__ARM_FEATURE_MOPS) || defined(__ARM_FEATURE_LS64)
#error "ARMv8.0-A baseline flags leaked optional post-v8.0/Crypto/SVE/SME/LSE/LS64/CRC32/RCPC/DotProd/FP16 feature macro"
#endif
int wh3_go_arm64_base_ok = 0;
EOF
    then
        rm -f "$err_log"
        return 0
    fi
    cat "$err_log" >&2 || true
    rm -f "$err_log"
    return 1
}

supports_arm64_pmull() {
    local probe_obj="$OBJ_DIR/pmull_probe.o"
    local err_log="$OBJ_DIR/pmull_probe.err"
    local ok=1
    if "$CXX" "${COMMON_FLAGS[@]}" -x c++ ${@+"$@"} -c -o "$probe_obj" - >/dev/null 2>"$err_log" << 'EOF'
#include <arm_neon.h>
#include <cstdint>
#if defined(WH3_PROBE_SHA3)
#if defined(__ARM_FEATURE_SVE) || defined(__ARM_FEATURE_ATOMICS)
#error Unexpected SVE or LSE
#endif
uint8x16_t wh3_sha3_probe(uint8x16_t a) { return veor3q_u8(a,a,a); }
#endif
uint64_t wh3_pmull_probe(uint64_t a, uint64_t b) noexcept {
    poly64x2_t v = vdupq_n_p64(static_cast<poly64_t>(a));
    poly128_t p = vmull_p64(static_cast<poly64_t>(a), static_cast<poly64_t>(b));
    poly128_t h = vmull_high_p64(v, v);
    return vgetq_lane_u64(veorq_u64(vreinterpretq_u64_p128(p), vreinterpretq_u64_p128(h)), 0);
}
EOF
    then
        ok=0
    else
        cat "$err_log" >&2 || true
    fi
    rm -f "$probe_obj" "$err_log"
    return "$ok"
}

BASELINE_FLAGS=()
ARM_CORE_ONLY_FLAGS=()
PMULL_BASE=()
CORE_DEFS=()
LEAF_JOBS=()

if [[ "$ARCH" == "x86_64" || "$ARCH" == "amd64" || "$ARCH" == i*86 ]]; then
    for f in -mno-sse3 -mno-ssse3 -mno-sse4.1 -mno-sse4.2 \
             -mno-avx -mno-avx2 -mno-avx512f \
             -mno-pclmul -mno-vpclmulqdq -mno-gfni -mno-aes -mno-sha \
             -mno-popcnt -mno-bmi -mno-bmi2 -mno-lzcnt \
             -mno-movbe -mno-adx -mno-f16c -mno-fma; do
        if supports_flags "$f"; then
            BASELINE_FLAGS+=("$f")
        fi
    done

    IS_LP64=0
    _ptr_err="$OBJ_DIR/ptr_probe.err"
    if "$CXX" "${COMMON_FLAGS[@]}" -x c++ -fsyntax-only - <<< 'static_assert(sizeof(void*) == 8, "");' >/dev/null 2>"$_ptr_err"; then
        IS_LP64=1
    elif ! "$CXX" "${COMMON_FLAGS[@]}" -x c++ -fsyntax-only - <<< 'static_assert(sizeof(void*) == 4, "");' >/dev/null 2>"$_ptr_err"; then
        echo "error: pointer-size probe failed for $CXX" >&2
        cat "$_ptr_err" >&2 || true
        rm -f "$_ptr_err"
        exit 1
    fi
    rm -f "$_ptr_err"
    if [[ "$IS_LP64" == "1" && ( "$ARCH" == "x86_64" || "$ARCH" == "amd64" ) ]]; then
        if supports_flags -mssse3 -msse4.1 -mpclmul; then
            CORE_DEFS+=(-DWH3_COMPILED_SSSE3=1)
            LEAF_JOBS+=("ssse3|kernels/wh3_kernels_ssse3.cpp|-mssse3 -msse4.1 -mpclmul")
        fi
        if supports_flags -mavx2 -mpclmul; then
            CORE_DEFS+=(-DWH3_COMPILED_AVX2=1)
            LEAF_JOBS+=("avx2|kernels/wh3_kernels_avx2.cpp|-mavx2 -mpclmul")
        fi
        if supports_flags -mavx2 -mgfni -mpclmul; then
            CORE_DEFS+=(-DWH3_COMPILED_AVX2_GFNI=1)
            LEAF_JOBS+=("avx2_gfni|kernels/wh3_kernels_avx2_gfni.cpp|-mavx2 -mgfni -mpclmul")
        fi
        if supports_flags -mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx2 -mpopcnt -mpclmul; then
            CORE_DEFS+=(-DWH3_COMPILED_AVX512=1)
            LEAF_JOBS+=("avx512|kernels/wh3_kernels_avx512.cpp|-mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx2 -mpopcnt -mpclmul")
        fi
        if supports_flags -mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx2 -mpopcnt -mgfni -mpclmul -mvpclmulqdq; then
            CORE_DEFS+=(-DWH3_COMPILED_AVX512_GFNI=1)
            LEAF_JOBS+=("avx512_gfni|kernels/wh3_kernels_avx512_gfni.cpp|-mavx512f -mavx512bw -mavx512dq -mavx512vl -mavx2 -mpopcnt -mgfni -mpclmul -mvpclmulqdq")
        fi
    fi
elif [[ "$ARCH" == "aarch64" || "$ARCH" == "arm64" ]]; then
    if supports_flags -mcpu=generic; then
        BASELINE_FLAGS+=(-mcpu=generic)
    fi
    if supports_flags -march=armv8-a+simd+nosve+nosha3+nocrypto+nolse; then
        BASELINE_FLAGS+=(-march=armv8-a+simd+nosve+nosha3+nocrypto+nolse)
    elif supports_flags -march=armv8-a+simd+nosve+nosha3+nocrypto; then
        BASELINE_FLAGS+=(-march=armv8-a+simd+nosve+nosha3+nocrypto)
    elif "$CXX" --version 2>&1 | grep -qi clang && supports_flags -march=armv8-a+simd; then
        BASELINE_FLAGS+=(-march=armv8-a+simd
                         -Xclang -target-feature -Xclang -sha3
                         -Xclang -target-feature -Xclang -crypto
                         -Xclang -target-feature -Xclang -sve
                         -Xclang -target-feature -Xclang -lse)
    else
        echo "error: refusing to build AArch64 baseline without verified +nocrypto/+nosve/+nosha3 isolation" >&2
        exit 1
    fi
    if supports_flags -mno-outline-atomics; then
        BASELINE_FLAGS+=(-mno-outline-atomics)
    fi
    if supports_flags -mgeneral-regs-only; then
        ARM_CORE_ONLY_FLAGS+=(-mgeneral-regs-only)
    fi
    if supports_flags -mcpu=generic; then
        PMULL_BASE+=(-mcpu=generic)
    fi
    if supports_flags -mno-outline-atomics; then
        PMULL_BASE+=(-mno-outline-atomics)
    fi
    CORE_DEFS+=(-DWH3_COMPILED_NEON=1)
    LEAF_JOBS+=("neon|kernels/wh3_kernels_neon.cpp|")
    for pm_flag in -march=armv8-a+simd+aes+nosve+nosha3+nolse \
                   -march=armv8-a+simd+aes+nosve+nosha3 \
                   -march=armv8-a+simd+crypto; do
        if supports_flags ${PMULL_BASE[@]+"${PMULL_BASE[@]}"} "$pm_flag" && supports_arm64_pmull ${PMULL_BASE[@]+"${PMULL_BASE[@]}"} "$pm_flag"; then
            CORE_DEFS+=(-DWH3_COMPILED_NEON_PMULL=1)
            LEAF_JOBS+=("neon_pmull|kernels/wh3_kernels_neon_pmull.cpp|$pm_flag")
            for sha3_flag in -march=armv8-a+simd+aes+sha3+nosve+nolse \
                             -march=armv8-a+simd+aes+sha3; do
                if supports_arm64_pmull ${PMULL_BASE[@]+"${PMULL_BASE[@]}"} "$sha3_flag" -DWH3_PROBE_SHA3; then
                    CORE_DEFS+=(-DWH3_COMPILED_NEON_SHA3=1)
                    LEAF_JOBS+=("neon_sha3|kernels/wh3_kernels_neon_sha3.cpp|$sha3_flag")
                    break
                fi
            done
            break
        fi
    done
    if ! verifies_arm64_baseline_no_leak ${BASELINE_FLAGS[@]+"${BASELINE_FLAGS[@]}"} ||        ! verifies_arm64_baseline_no_leak ${BASELINE_FLAGS[@]+"${BASELINE_FLAGS[@]}"} ${ARM_CORE_ONLY_FLAGS[@]+"${ARM_CORE_ONLY_FLAGS[@]}"} ${CORE_DEFS[@]+"${CORE_DEFS[@]}"}; then
        echo "error: finalized AArch64 baseline/core flags leaked post-v8.0/Crypto/SVE/LSE/LS64/CRC32/DotProd/FP16 macros (check CXX and CXXFLAGS)" >&2
        exit 1
    fi
fi

PIDS=()
OBJS=()

compile_bg() {
    local obj="$1"
    shift
    OBJS+=("$obj")
    "$CXX" "${COMMON_FLAGS[@]}" ${@+"$@"} -c -o "$obj" &
    PIDS+=($!)
}

# Core baseline TUs + Go bridge (strict baseline ISA flags, max 10 concurrent compiles <= -j16).
compile_bg "$OBJ_DIR/wh3_c_api.o" ${BASELINE_FLAGS[@]+"${BASELINE_FLAGS[@]}"} ${ARM_CORE_ONLY_FLAGS[@]+"${ARM_CORE_ONLY_FLAGS[@]}"} ${CORE_DEFS[@]+"${CORE_DEFS[@]}"} "$SRC_ROOT/codec/v3/wh3_c_api.cpp"
compile_bg "$OBJ_DIR/wh3_prf.o" ${BASELINE_FLAGS[@]+"${BASELINE_FLAGS[@]}"} ${ARM_CORE_ONLY_FLAGS[@]+"${ARM_CORE_ONLY_FLAGS[@]}"} ${CORE_DEFS[@]+"${CORE_DEFS[@]}"} "$SRC_ROOT/codec/v3/wh3_prf.cpp"
compile_bg "$OBJ_DIR/wh3_pencil_solver.o" ${BASELINE_FLAGS[@]+"${BASELINE_FLAGS[@]}"} ${ARM_CORE_ONLY_FLAGS[@]+"${ARM_CORE_ONLY_FLAGS[@]}"} ${CORE_DEFS[@]+"${CORE_DEFS[@]}"} "$SRC_ROOT/codec/v3/wh3_pencil_solver.cpp"
compile_bg "$OBJ_DIR/wh3_kernels_scalar.o" ${BASELINE_FLAGS[@]+"${BASELINE_FLAGS[@]}"} ${ARM_CORE_ONLY_FLAGS[@]+"${ARM_CORE_ONLY_FLAGS[@]}"} ${CORE_DEFS[@]+"${CORE_DEFS[@]}"} "$SRC_ROOT/codec/v3/kernels/wh3_kernels_scalar.cpp"
compile_bg "$OBJ_DIR/wh3_go_bridge.o" ${BASELINE_FLAGS[@]+"${BASELINE_FLAGS[@]}"} "$SCRIPT_DIR/native_src/wh3_go_bridge.cpp"

for entry in ${LEAF_JOBS[@]+"${LEAF_JOBS[@]}"}; do
    IFS='|' read -r name rel flags <<< "$entry"
    leaf_arr=()
    if [[ -n "$flags" ]]; then
        read -r -a leaf_arr <<< "$flags"
    fi
    if [[ "$name" == "neon_pmull" || "$name" == "neon_sha3" ]]; then
        compile_bg "$OBJ_DIR/wh3_isa_${name}.o" ${PMULL_BASE[@]+"${PMULL_BASE[@]}"} ${leaf_arr[@]+"${leaf_arr[@]}"} "$SRC_ROOT/codec/v3/$rel"
    else
        compile_bg "$OBJ_DIR/wh3_isa_${name}.o" ${BASELINE_FLAGS[@]+"${BASELINE_FLAGS[@]}"} ${leaf_arr[@]+"${leaf_arr[@]}"} "$SRC_ROOT/codec/v3/$rel"
    fi
done

for pid in "${PIDS[@]}"; do
    wait "$pid"
done

rm -f "$OUT_DIR/libwirehair_v3.a"
"$AR" rcs "$OUT_DIR/libwirehair_v3.a" "${OBJS[@]}"
rm -rf "$OBJ_DIR"
echo "Built $OUT_DIR/libwirehair_v3.a (${#OBJS[@]} TUs, arch=$ARCH)"
