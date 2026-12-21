# Wirehair V3 Python Bindings (`bindings/python`)

Zero-CMake, zero-runtime-dependency Python bindings (`wirehair_v3`) for **Wirehair V3 (`WIREHAIR_3.0`)**, wrapping all 26 C99 exports (including reusable $`K`$-only `EncoderPlan` and Direct-Form $`W`$ tiny-$`K`$ emission across supported ISA backends) with strict per-TU SIMD ISA isolation and GIL-free strip-parallel MT execution (`1..63` workers).

`pyproject.toml` lives strictly inside `bindings/python/`.

## Build, Test & Run

From the repository root:

```bash
cd bindings/python
python3 setup.py build_ext --inplace
python3 -B -m pytest -v
python3 -B demo.py
```

Or install into a virtual environment:

```bash
pip install --no-build-isolation --no-deps ./bindings/python
```

To build against an out-of-tree Wirehair V3 checkout, set `WIREHAIR_SRC_DIR=/path/to/wirehair`.
