#!/usr/bin/env bash
# Build compact freestanding WebAssembly reactor modules for Wirehair V3:
#   - <out_dir>/wirehair_simd128.wasm (-msimd128 on isolated SIMD128 kernel TU)
#   - <out_dir>/wirehair_scalar.wasm  (-mno-simd128 pure scalar fallback)
# Zero Emscripten bloat, zero SharedArrayBuffer, zero WASI host imports ([]).
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
OUT_DIR="${1:-${REPO_ROOT}/build_wasm}"
mkdir -p "${OUT_DIR}"
OUT_DIR="$(cd "${OUT_DIR}" && pwd)"

TOOLCHAIN_FILE="${REPO_ROOT}/cmake/wasm32.toolchain.cmake"
if [[ ! -f "${TOOLCHAIN_FILE}" ]]; then
    echo "ERROR: missing toolchain file ${TOOLCHAIN_FILE}" >&2
    exit 1
fi

# Locate WASI sysroot & Clang 20+ toolchain
if [[ -z "${WASI_SYSROOT:-}" ]]; then
    if [[ -n "${WASI_SDK_PATH:-}" && -d "${WASI_SDK_PATH}/share/wasi-sysroot" ]]; then
        WASI_SYSROOT="${WASI_SDK_PATH}/share/wasi-sysroot"
    elif [[ -n "${WASI_SDK_PREFIX:-}" && -d "${WASI_SDK_PREFIX}/share/wasi-sysroot" ]]; then
        WASI_SYSROOT="${WASI_SDK_PREFIX}/share/wasi-sysroot"
    elif [[ -d "/opt/wasi-sdk/share/wasi-sysroot" ]]; then
        WASI_SYSROOT="/opt/wasi-sdk/share/wasi-sysroot"
    elif [[ -d "/usr/share/wasi-sysroot" ]]; then
        WASI_SYSROOT="/usr/share/wasi-sysroot"
    elif [[ -n "${HOME:-}" && -d "${HOME}/wasm_simd128/carbon_tools/wasi-sysroot" ]]; then
        WASI_SYSROOT="${HOME}/wasm_simd128/carbon_tools/wasi-sysroot"
    else
        echo "ERROR: WASI_SYSROOT not found" >&2
        exit 1
    fi
fi

CLANG_BIN=""
for cand in "${CC:-}" clang-20 clang-19 clang-18 clang; do
    if [[ -n "${cand}" ]] && command -v "${cand}" >/dev/null 2>&1; then
        CLANG_BIN="$(command -v "${cand}")"
        break
    fi
done
if [[ -z "${CLANG_BIN}" ]]; then
    echo "ERROR: clang not found" >&2
    exit 1
fi

RES_FLAG=()
if [[ -n "${WASI_CLANG_RESOURCE_DIR:-}" && -d "${WASI_CLANG_RESOURCE_DIR}" ]]; then
    RES_FLAG=("-resource-dir=${WASI_CLANG_RESOURCE_DIR}")
elif [[ -n "${HOME:-}" && -d "${HOME}/wasm_simd128/carbon_tools/clang-resource" ]]; then
    RES_FLAG=("-resource-dir=${HOME}/wasm_simd128/carbon_tools/clang-resource")
fi

# Freestanding WASI preview1 stubs so libc malloc/free/abort pull in zero host imports
STUBS_C="${OUT_DIR}/_wasi_freestanding_stubs.c"
if [[ -n "${HOME:-}" && -f "${HOME}/wasm_simd128/carbon_tools/wasi_freestanding_stubs.c" ]]; then
    cp -f "${HOME}/wasm_simd128/carbon_tools/wasi_freestanding_stubs.c" "${STUBS_C}"
else
    cat > "${STUBS_C}" << 'EOF'
#include <stdint.h>
__attribute__((weak)) int32_t __imported_wasi_snapshot_preview1_fd_close(int32_t fd) { (void)fd; return 0; }
__attribute__((weak)) int32_t __imported_wasi_snapshot_preview1_fd_seek(int32_t fd, int64_t off, int32_t whence, int32_t newoff_ptr) {
    (void)fd; (void)off; (void)whence; (void)newoff_ptr; return 0;
}
__attribute__((weak)) int32_t __imported_wasi_snapshot_preview1_fd_write(int32_t fd, int32_t iovs, int32_t iovs_len, int32_t nwritten_ptr) {
    (void)fd; (void)iovs; (void)iovs_len;
    if (nwritten_ptr) *(uint32_t*)(uintptr_t)nwritten_ptr = 0;
    return 0;
}
__attribute__((weak)) int32_t __imported_wasi_snapshot_preview1_fd_read(int32_t fd, int32_t iovs, int32_t iovs_len, int32_t nread_ptr) {
    (void)fd; (void)iovs; (void)iovs_len;
    if (nread_ptr) *(uint32_t*)(uintptr_t)nread_ptr = 0;
    return 0;
}
__attribute__((weak)) int32_t __imported_wasi_snapshot_preview1_environ_sizes_get(int32_t c_ptr, int32_t b_ptr) {
    if (c_ptr) *(uint32_t*)(uintptr_t)c_ptr = 0;
    if (b_ptr) *(uint32_t*)(uintptr_t)b_ptr = 0;
    return 0;
}
__attribute__((weak)) int32_t __imported_wasi_snapshot_preview1_environ_get(int32_t e, int32_t b) { (void)e; (void)b; return 0; }
__attribute__((weak)) int32_t __imported_wasi_snapshot_preview1_clock_time_get(int32_t id, int64_t prec, int32_t t_ptr) {
    (void)id; (void)prec;
    if (t_ptr) *(uint64_t*)(uintptr_t)t_ptr = 0;
    return 0;
}
__attribute__((weak)) _Noreturn void __imported_wasi_snapshot_preview1_proc_exit(int32_t code) { (void)code; __builtin_trap(); }
EOF
fi

# Extract exact 26 WIREHAIR_3.0 C99 ABI exports from abi/wirehair.map
MAP_FILE="${REPO_ROOT}/abi/wirehair.map"
mapfile -t ABI_SYMS < <(grep -E '^[[:space:]]*wirehair_v3_[A-Za-z0-9_]+;' "${MAP_FILE}" | sed -E 's/^[[:space:]]*//; s/;[[:space:]]*$//')
if [[ "${#ABI_SYMS[@]}" -ne 26 ]]; then
    echo "ERROR: expected 26 WIREHAIR_3.0 ABI symbols in ${MAP_FILE}, got ${#ABI_SYMS[@]}" >&2
    exit 1
fi

EXPORT_FLAGS=("-Wl,--export=malloc" "-Wl,--export=free")
for sym in "${ABI_SYMS[@]}"; do
    EXPORT_FLAGS+=("-Wl,--export=${sym}")
done

JOBS="${JOBS:-4}"

build_variant() {
    local variant="$1"
    local simd_on="$2"
    local extra_cflag="$3"
    local bdir="${OUT_DIR}/build_${variant}"
    local out_wasm="${OUT_DIR}/wirehair_${variant}.wasm"

    cmake -S "${REPO_ROOT}" -B "${bdir}" \
        -DCMAKE_TOOLCHAIN_FILE="${TOOLCHAIN_FILE}" \
        -DWASI_SYSROOT="${WASI_SYSROOT}" \
        -DCMAKE_BUILD_TYPE=Release \
        -DCMAKE_EXPORT_COMPILE_COMMANDS=ON \
        -DBUILD_SHARED_LIBS=OFF \
        -DBUILD_TESTS=OFF \
        -DWIREHAIR_BUILD_BOTH=OFF \
        -DWIREHAIR_STATIC_PIC=OFF \
        -DWIREHAIR_BUILD_BENCHMARKS=OFF \
        -DWIREHAIR_STRICT_WARNINGS=ON \
        -DWIREHAIR_ENABLE_WASM_SIMD128="${simd_on}" \
        -DWIREHAIR_WASM_RELAXED_SIMD="${WIREHAIR_WASM_RELAXED_SIMD:-OFF}" \
        -DCMAKE_C_FLAGS_RELEASE="-O3 -DNDEBUG ${extra_cflag}" \
        -DCMAKE_CXX_FLAGS_RELEASE="-O3 -DNDEBUG -fstack-usage ${extra_cflag}"

    cmake --build "${bdir}" --parallel "${JOBS}"

    "${CLANG_BIN}" --target=wasm32-wasi --sysroot="${WASI_SYSROOT}" "${RES_FLAG[@]}" \
        -O3 ${extra_cflag} -mexec-model=reactor \
        "${STUBS_C}" "${bdir}/libwirehair.a" \
        -Wl,--no-entry -Wl,--stack-first -Wl,-z,stack-size=262144 -Wl,--gc-sections -Wl,--strip-all \
        "${EXPORT_FLAGS[@]}" \
        -o "${out_wasm}"
}

build_variant "simd128" "ON"  ""
build_variant "scalar"  "OFF" "-mno-simd128 -mno-relaxed-simd"
rm -f "${STUBS_C}"

ls -lh "${OUT_DIR}/wirehair_simd128.wasm" "${OUT_DIR}/wirehair_scalar.wasm"
