#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_ROOT="$(cd "$SCRIPT_DIR/../.." && pwd)"

export PATH="$HOME/.cargo/bin:$PATH"

CORE="${CORE:-16}"
OUT_CSV="${1:-$REPO_ROOT/results/wh3_vs_raptorq_9980x.csv}"
EXTRA_ARGS=("${@:2}")

cd "$SCRIPT_DIR"

echo "[1/3] Building wh3_raptorq_shootout (release, target-cpu=native)..."
RUSTFLAGS="-C target-cpu=native" cargo build --release -j8

BIN="$SCRIPT_DIR/target/release/wh3_raptorq_shootout"

echo "[2/3] Verifying AVX-512+GFNI SIMD dispatch (runtime + ELF disassembly)..."
taskset -c "$CORE" "$BIN" --verify-simd --require-avx512-gfni

ZMM_GFNI_CNT="$(objdump -d "$BIN" | grep -c 'vgf2p8affineqb.*%zmm' || true)"
ZMM_XOR_CNT="$(objdump -d "$BIN" | grep -cE 'vpxor[dq].*%zmm' || true)"
echo "ELF disassembly check: vgf2p8affineqb(%zmm)=$ZMM_GFNI_CNT, vpxor[dq](%zmm)=$ZMM_XOR_CNT"
if [[ "$ZMM_GFNI_CNT" -lt 100 ]]; then
  echo "FATAL: Expected AVX-512+GFNI instructions in shootout binary, got $ZMM_GFNI_CNT!" >&2
  exit 1
fi

echo "[3/3] Running pinned 1T shootout on core $CORE -> $OUT_CSV"
taskset -c "$CORE" "$BIN" --csv "$OUT_CSV" "${EXTRA_ARGS[@]}"
