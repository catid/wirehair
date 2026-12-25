# Wirehair CI Entry Points

`ci/run_ci.py` and `ci/run_portability.py` run the repository's local and GitHub Actions verification lanes for **Wirehair V3 (`WIREHAIR_3.0`, 26 C99 ABI exports)**:

```bash
# Source, ISA-auditor, and performance-gate self-tests:
python3 -B ci/run_ci.py data-integrity
python3 -B -m unittest ci/test_run_ci.py ci/test_run_portability.py

# Build, CTest, install, and package consumer matrix cell:
python3 -B ci/run_ci.py matrix --linkage shared --strict --repository-gates \
  --build-dir build/ci-gcc-shared --install-dir build/install-gcc-shared \
  --generator Ninja --cmake-arg=-DCMAKE_C_COMPILER=gcc --cmake-arg=-DCMAKE_CXX_COMPILER=g++

# Sanitizer lanes (Clang ASan+UBSan and GCC TSan):
python3 -B ci/run_ci.py sanitizer --config Debug --generator Ninja \
  --cmake-arg=-DCMAKE_C_COMPILER=clang --cmake-arg=-DCMAKE_CXX_COMPILER=clang++
python3 -B ci/run_ci.py tsan --config Debug --generator Ninja \
  --cmake-arg=-DCMAKE_C_COMPILER=gcc --cmake-arg=-DCMAKE_CXX_COMPILER=g++
```
