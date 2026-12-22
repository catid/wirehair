#!/usr/bin/env bash
# Cross-build Wirehair V3 for Android (arm64-v8a, armeabi-v7a, x86_64) with mandatory
# Android 15+ Play Store 16 KiB (0x4000) ELF LOAD segment alignment verification.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/.." && pwd)"
BUILD_ROOT="${BUILD_ROOT:-${REPO_ROOT}/build-android}"
ANDROID_API="${ANDROID_API:-24}"
ABIS=(${ANDROID_ABIS:-arm64-v8a armeabi-v7a x86_64})
JOBS="${JOBS:-$(getconf _NPROCESSORS_ONLN 2>/dev/null || sysctl -n hw.logicalcpu 2>/dev/null || echo 4)}"

NDK_DIR="${ANDROID_NDK_HOME:-${ANDROID_NDK_ROOT:-${ANDROID_NDK:-}}}"
if [[ -z "${NDK_DIR}" && -n "${ANDROID_HOME:-}" && -d "${ANDROID_HOME}/ndk" ]]; then
    NDK_DIR="$(ls -1d "${ANDROID_HOME}"/ndk/* 2>/dev/null | sort -V | tail -n 1 || true)"
fi
if [[ -z "${NDK_DIR}" || ! -f "${NDK_DIR}/build/cmake/android.toolchain.cmake" ]]; then
    echo "ERROR: Android NDK not found. Set ANDROID_NDK_HOME or ANDROID_NDK_ROOT." >&2
    exit 1
fi

TOOLCHAIN="${NDK_DIR}/build/cmake/android.toolchain.cmake"
READELF_BIN=""
for cand in "${NDK_DIR}"/toolchains/llvm/prebuilt/*/bin/llvm-readelf llvm-readelf-20 llvm-readelf readelf; do
    if command -v "${cand}" >/dev/null 2>&1; then
        READELF_BIN="$(command -v "${cand}")"
        break
    elif [[ -x "${cand}" ]]; then
        READELF_BIN="${cand}"
        break
    fi
done
if [[ -z "${READELF_BIN}" ]]; then
    echo "ERROR: llvm-readelf / readelf not found to verify 16 KiB LOAD segment alignment." >&2
    exit 1
fi

verify_16k_alignment() {
    local elf_path="$1"
    python3 - "${READELF_BIN}" "${elf_path}" <<'PY'
import subprocess
import sys

readelf_bin, elf_path = sys.argv[1], sys.argv[2]
out = subprocess.check_output([readelf_bin, "-l", "-W", elf_path], text=True)
loads = []
for line in out.splitlines():
    s = line.strip()
    if s.startswith("LOAD"):
        toks = s.split()
        align_hex = toks[-1]
        loads.append(int(align_hex, 16))
if not loads:
    print(f"ERROR: no PT_LOAD segments found in {elf_path}", file=sys.stderr)
    sys.exit(1)
bad = [hex(a) for a in loads if a < 0x4000 or (a & 0x3fff) != 0]
if bad:
    print(f"ERROR: {elf_path} has PT_LOAD alignment < 16 KiB (0x4000): {bad}", file=sys.stderr)
    sys.exit(1)
print(f"PASS: {elf_path} PT_LOAD alignments = {[hex(a) for a in loads]} (>= 0x4000)")
PY
}

for abi in "${ABIS[@]}"; do
    bdir="${BUILD_ROOT}/${abi}"
    echo "=== Building Wirehair for Android ABI=${abi} (API ${ANDROID_API}, 16 KiB pages) ==="
    cmake -S "${REPO_ROOT}" -B "${bdir}" \
        -DCMAKE_TOOLCHAIN_FILE="${TOOLCHAIN}" \
        -DANDROID_ABI="${abi}" \
        -DANDROID_PLATFORM="android-${ANDROID_API}" \
        -DWIREHAIR_ANDROID_16K_PAGES=ON \
        -DCMAKE_BUILD_TYPE=Release \
        -DBUILD_SHARED_LIBS=ON \
        -DWIREHAIR_BUILD_BOTH=ON \
        -DBUILD_TESTS=OFF \
        -DWIREHAIR_BUILD_BENCHMARKS=OFF \
        -DWIREHAIR_STRICT_WARNINGS=ON \
        -DCMAKE_EXPORT_COMPILE_COMMANDS=ON
    cmake --build "${bdir}" -j "${JOBS}"
    verify_16k_alignment "${bdir}/libwirehair.so"
    python3 -B "${REPO_ROOT}/scripts/audit_isa.py" --build-dir "${bdir}" --hooks-off --require-shared
done

echo "PASS: All Android ABIs (${ABIS[*]}) built and verified (16 KiB PT_LOAD + WIREHAIR_3.0 ISA/ABI clean)."
