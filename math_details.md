# Wirehair V3 Mathematical & Wire Reference (`math_details.md`)

This index links the complete mathematical derivations, finite-field identities, degree-distribution proofs, arena-compaction invariants, and wire specifications for **Wirehair V3 (`WIREHAIR_3.0`)**. Each chapter is kept compact ($`\lt 22\text{ KiB}`$) so browser and GitHub MathJax renderers never time out.

- **Quick 5-Minute Overview:** [`math.md`](math.md)
- **Verified Benchmarks & Charts:** [`docs/BENCHMARKS.md`](docs/BENCHMARKS.md)
- **Legacy Wirehair V2 (`0x14D`) Wire Specification:** [`V2_WIRE_PROFILE.md`](V2_WIRE_PROFILE.md)
- **Legacy Wirehair V1 Wire Profiles:** [`LEGACY_WIRE_PROFILES.md`](LEGACY_WIRE_PROFILES.md)

---

## Chapters

1. **[Chapter 1 — Standard `0x11D` Field Tower, Hardware SIMD & `R0-Cauchy` MDS](docs/math/01-field-0x11d-and-r0-cauchy.md)**
   - Primitive Reed-Solomon base field $`\mathbb{F}_{2^8} = \mathbb{F}_2[z]/(z^8 + z^4 + z^3 + z^2 + 1)`$ (`0x11D`, generator `0x02`).
   - Quadratic Artin-Schreier / Cantor tower $`\mathbb{F}_{2^8} \subset \mathbb{F}_{2^{16}} \subset \mathbb{F}_{2^{32}}`$ ($`\kappa = \mathtt{0x20}`$, trace proofs, and 3-multiply Karatsuba formulas).
   - Hardware SIMD algebra: `2 KiB` `consteval` `VGF2P8AFFINEQB` matrix table, self-inverse Pascal shift isomorphism $`T = \mathtt{0xFFAACC88F0A0C080}`$ (`0x11D <-> 0x11B`), and baseline `ARMv8.0-A` 2-step `0x1D` `PMULL.P8` reduction.
   - `R0-Cauchy` ($`2 \le K \lt 288`$): automatic $`2^{32}`$-horizon field tiering, $`O(e^2)`$ rank-1 diagonal Cauchy inverse factorization, single-pass merged recovery matrix $`M = C_{\mathrm{miss}}^{-1}[I_e \mid C_{\mathrm{surv}}]`$, and $`4`$-byte remainder $`S\text{-TAIL}`$ fields.

2. **[Chapter 2 — `R1-Flat` & `R2-Ring` Sparse-Heavy Precode, Q60 CDF & 8-Phase Arena](docs/math/02-r1-flat-and-r2-ring-precode.md)**
   - Homogeneous sparse-heavy linear system $`D_i = W_i Y`$ ($`n_b = K + s`$, zero-loss `L0` bypass).
   - Pure-integer deterministic **Q60** fixed-point degree schedule (`wh3_u128_div64`, `wh3_neg_ln_q60`, `WH3_HCDF`, Matched-Fold bisection, and `top8_lut`).
   - $`8 \times 64 = 512`$-bucket $`\mathbb{F}_{2^{24}}^\times`$ 3D cube heavy sketch ($`d_{\min} \ge 6`$) and single-register `uint64_t` ($`52 + 12 = 64`$-column) companion-shift closure over $`\mathbb{F}_{2^{64}}`$ (`0x1B`).
   - Tail-biting circular spatial coupling (`R2-Ring`, $`60{,}001 \le K \le 4{,}194{,}304`$), independent-round keyed Latin rotor, zero-DSU reverse-CSR peeling, bordered-band M4RI LU, and 8-phase interval arena compaction (`1.0025x–1.094x` live RAM).

3. **[Chapter 3 — `WIREHAIR_3.0` Descriptor, $`S\text{-TAIL}`$ Unpadded Framing & Zero-Copy Receive FSM](docs/math/03-wire-format-and-zero-copy-fsm.md)**
   - Canonical 32-byte little-endian `"WHV3"` descriptor (`WIREHAIR_V3_PROFILE_STANDARD_2026_12`), domain validation, and deterministic PRNG / bijection seeding.
   - Complete 9-field unpadded $`S\text{-TAIL}`$ specification ($`t \in \{5, 6, 7, 9, 10, 11, 12, 13, 14\}`$ bytes, degrees $`40 .. 112`$) for arbitrary block sizes $`S \ge 7\text{ B}`$.
   - Transactional 4-state Receive FSM (`reserve_slot`, `commit_slot`, `try_decode`, `recover`, `recover_block`), **Pigeonhole `+0 B` Slot-Backup Theorem**, and side-by-side `WIREHAIR_2.0` (`0x14D`) ABI isolation.

---

## Core Symbol Glossary

| Symbol | Meaning | Source Location |
| :--- | :--- | :--- |
| $`M, S, S_{\mathrm{final}}`$ | Message length (bytes), nominal block size ($`7 \le S \le 64\text{ MiB}`$), and final block length ($`1 \le S_{\mathrm{final}} \le S`$) | `include/wirehair/wirehair_v3.h` |
| $`K`$ | Source block count $`\lceil M / S \rceil \in [2, 4{,}194{,}304]`$ | `include/wirehair/wirehair_v3.h` |
| $`p_8(z)`$ | Primitive RS base polynomial $`z^8 + z^4 + z^3 + z^2 + 1`$ (`0x11D`, generator $`g = \mathtt{0x02}`$) | `codec/v3/wh3_kernels.hpp` |
| $`\kappa`$ | Quadratic Cantor tower constant $`\mathtt{0x20}`$ ($`\operatorname{Tr}_{\mathbb{F}_{2^8}/\mathbb{F}_2}(\kappa) = 1`$) | `codec/v3/wh3_kernels.hpp` |
| $`T`$ | Self-inverse Pascal isomorphism $`T = T^{-1} = \mathtt{0xFFAACC88F0A0C080}`$ (`0x11D <-> 0x11B`) | `codec/v3/wh3_kernels.hpp` |
| $`s, n_b`$ | Precode sparse/cube check count $`s`$ and main intermediate column count $`n_b = K + s`$ | `codec/v3/wh3_sparse_engine.hpp` |
| $`b_0, h`$ | Binary heavy parity columns ($`b_0 = 12`$) and algebraic heavy columns ($`h = 52`$, $`b_0 + h = 64`$) | `codec/v3/wh3_sparse_engine.hpp` |
| $`\Theta`$ | Companion shift operator of $`x^{64} + x^4 + x^3 + x + 1`$ (`0x1B`) on transposed 8-byte lanes | `codec/v3/wh3_kernels.hpp` |
| $`L, w`$ | Circular ring slot count $`L \ge 8`$ (power of two) and coupling window $`w = 4`$ in `R2-Ring` | `codec/v3/wh3_sparse_engine.hpp` |
| $`E`$ | Extra repair staging slots `max_extra_repairs` ($`16`$ default, $`\le 1024`$) in the decoder arena | `codec/v3/wh3_c_api.cpp` |
