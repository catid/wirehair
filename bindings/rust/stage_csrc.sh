#!/usr/bin/env bash
# Stage Wirehair V3 headers, C++20 codec/v3 sources, and LICENSE before `cargo package` / `cargo publish`.
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "${SCRIPT_DIR}/../.." && pwd)"
DEST="${SCRIPT_DIR}/wirehair-sys/_csrc"

rm -rf "${DEST}"
mkdir -p "${DEST}/codec"
cp -R "${REPO_ROOT}/include" "${DEST}/include"
cp -R "${REPO_ROOT}/codec/v3" "${DEST}/codec/v3"
cp -f "${REPO_ROOT}/LICENSE" "${SCRIPT_DIR}/wirehair-sys/LICENSE"
cp -f "${REPO_ROOT}/LICENSE" "${SCRIPT_DIR}/LICENSE"
echo "Staged Wirehair V3 sources and LICENSE into ${DEST}"
