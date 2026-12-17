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
ARCH="$(uname -m)"

OUT_DIR="$SCRIPT_DIR/native"
OBJ_DIR="$OUT_DIR/obj"
rm -rf "$OBJ_DIR"
mkdir -p "$OUT_DIR/include/wirehair" "$OBJ_DIR"
cp -f "$SRC_ROOT/include/wirehair/wirehair_v3.h" "$OUT_DIR/include/wirehair/wirehair_v3.h"

COMMON_FLAGS=(
    -std=c++20 -O3 -fPIC
    -fno-exceptions -fno-rtti -fno-lto
    -Wall -Wextra -Wvla -Werror=vla
    -DWIREHAIR_BUILDING=1 -DWIREHAIR_STATIC=1
    "-I$SRC_ROOT/include"
    "-I$SRC_ROOT/codec/v3"
    "-I$SCRIPT_DIR/native_src"
)

supports_flags() {
    "$CXX" -std=c++20 -x c++ -fsyntax-only "$@" - <<< 'int main(){return 0;}' >/dev/null 2>&1
}

BASELINE_FLAGS=()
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
    if "$CXX" -std=c++20 -x c++ -fsyntax-only - <<< 'static_assert(sizeof(void*) == 8, "");' >/dev/null 2>&1; then
        IS_LP64=1
    fi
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
    elif supports_flags -march=armv8-a+simd; then
        BASELINE_FLAGS+=(-march=armv8-a+simd)
        if "$CXX" --version 2>&1 | grep -qi clang; then
            BASELINE_FLAGS+=(-Xclang -target-feature -Xclang -sha3
                            -Xclang -target-feature -Xclang -crypto
                            -Xclang -target-feature -Xclang -sve
                            -Xclang -target-feature -Xclang -lse)
        fi
    fi
    CORE_DEFS+=(-DWH3_COMPILED_NEON=1)
    LEAF_JOBS+=("neon|kernels/wh3_kernels_neon.cpp|")
    if supports_flags -march=armv8-a+simd+aes+nosve+nosha3+nolse; then
        CORE_DEFS+=(-DWH3_COMPILED_NEON_PMULL=1)
        LEAF_JOBS+=("neon_pmull|kernels/wh3_kernels_neon_pmull.cpp|-march=armv8-a+simd+aes+nosve+nosha3+nolse")
    elif supports_flags -march=armv8-a+simd+aes+nosve+nosha3; then
        CORE_DEFS+=(-DWH3_COMPILED_NEON_PMULL=1)
        LEAF_JOBS+=("neon_pmull|kernels/wh3_kernels_neon_pmull.cpp|-march=armv8-a+simd+aes+nosve+nosha3")
    elif supports_flags -march=armv8-a+simd+crypto; then
        CORE_DEFS+=(-DWH3_COMPILED_NEON_PMULL=1)
        LEAF_JOBS+=("neon_pmull|kernels/wh3_kernels_neon_pmull.cpp|-march=armv8-a+simd+crypto")
    fi
fi

PIDS=()
OBJS=()

compile_bg() {
    local obj="$1"
    shift
    OBJS+=("$obj")
    "$CXX" "${COMMON_FLAGS[@]}" "$@" -c -o "$obj" &
    PIDS+=($!)
}

# Core baseline TUs + Go bridge (strict baseline ISA flags, max 10 concurrent compiles <= -j16).
compile_bg "$OBJ_DIR/wh3_c_api.o" "${BASELINE_FLAGS[@]}" "${CORE_DEFS[@]}" "$SRC_ROOT/codec/v3/wh3_c_api.cpp"
compile_bg "$OBJ_DIR/wh3_prf.o" "${BASELINE_FLAGS[@]}" "${CORE_DEFS[@]}" "$SRC_ROOT/codec/v3/wh3_prf.cpp"
compile_bg "$OBJ_DIR/wh3_pencil_solver.o" "${BASELINE_FLAGS[@]}" "${CORE_DEFS[@]}" "$SRC_ROOT/codec/v3/wh3_pencil_solver.cpp"
compile_bg "$OBJ_DIR/wh3_kernels_scalar.o" "${BASELINE_FLAGS[@]}" "${CORE_DEFS[@]}" "$SRC_ROOT/codec/v3/kernels/wh3_kernels_scalar.cpp"
compile_bg "$OBJ_DIR/wh3_go_bridge.o" "${BASELINE_FLAGS[@]}" "$SCRIPT_DIR/native_src/wh3_go_bridge.cpp"

for entry in "${LEAF_JOBS[@]}"; do
    IFS='|' read -r name rel flags <<< "$entry"
    read -r -a leaf_arr <<< "$flags"
    if [[ "$name" == "neon_pmull" ]]; then
        PMULL_BASE=()
        if supports_flags -mcpu=generic; then PMULL_BASE+=(-mcpu=generic); fi
        compile_bg "$OBJ_DIR/wh3_isa_${name}.o" "${PMULL_BASE[@]}" "${leaf_arr[@]}" "$SRC_ROOT/codec/v3/$rel"
    else
        compile_bg "$OBJ_DIR/wh3_isa_${name}.o" "${BASELINE_FLAGS[@]}" "${leaf_arr[@]}" "$SRC_ROOT/codec/v3/$rel"
    fi
done

for pid in "${PIDS[@]}"; do
    wait "$pid"
done

rm -f "$OUT_DIR/libwirehair_v3.a"
"$AR" rcs "$OUT_DIR/libwirehair_v3.a" "${OBJS[@]}"
rm -rf "$OBJ_DIR"
echo "Built $OUT_DIR/libwirehair_v3.a (${#OBJS[@]} TUs, arch=$ARCH)"
