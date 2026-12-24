# Wirehair V3 — Matrix Walkthrough for Encoding & Decoding

Wirehair V3 (`WIREHAIR_3.0`) turns `K = 2 .. 262,144` source blocks (`S = 7 B .. 64 MiB` each) into a rateless stream of interchangeable packets. Rather than inverting a dense `GF(256)` matrix (`~1 in 300` exact-`K` failures), Wirehair V3 uses **`N = K + S_LDPC + h`** intermediate blocks `D[0 .. N-1]` where **99%+ of the matrix is sparse binary XOR** and only **`h ∈ {32, 48}` rows** use `GF(2⁶⁴)` (`X⁶⁴ + X⁴ + X³ + X + 1`, `0x1B`, where `θ = 2` is a 1-bit shift).

**Encoder and decoder walk through the same three-layer matrix `A · D = b`.** The encoder plugs `M[0 .. K-1]` into the top rows to solve for `D` once, then emits unlimited repairs by XORing `5` or `6` blocks of `D`; the decoder plugs any `M_rx ≥ K` received packets into those top rows, solves for `D`, and reconstructs missing originals (`~1 in 4.5M` general exact-`K` miss rate; `0` misses on certified `seed = 0` prefix losses).

---

## 1. The Matrix (Sizes, Layout & Density)

> **Density legend:** `·` ultra-sparse (`0.004%–0.1%`, `2–6` ones/row) · `:` sparse (`0.5%–5%`) · `▓` dense binary (`~50%` over `GF(2)`) · `█` dense pencil (`~50%` over `GF(2) + θ·GF(2)`)

```text
ORIGINAL THREE-LAYER SYSTEM  —  (M_rx + S_LDPC + h) rows x N cols   (N = K + S_LDPC + h)
Columns split into:  a = N - p active peeling cols (~95%..99.6%) | p permanent hubs (0.4%..5%)

                          <----------- a = N - p -----------> <-- p -->
                          (active columns: peeled first)      (hubs)
                        +------------------------------------+---------+   +-------+   +------+
G_rx  (M_rx >= K rows)  |  ·    ·         ·                  |  :   :  |   |  D_0  |   | Y_rx |
~90% of all rows        |     ·      ·             ·         | :  :    |   |  ...  |   | (or  |
Exact w=6 (K<=1024) or  |  ·             ·    ·              |   :   : |   |       |   |  M)  |
w=5 (K>=1025) ones/row  |        ·    ·         ·            | :   :   |   |       |   |      |
                        +------------------------------------+---------+   |       |   +------+
H_LDPC  (S_LDPC rows)   |  :   ·    :       ·    :      ·    |  : :  : | x |  D_j  | = |  0   |
~9% of all rows (GF(2)) |    ·   :     :  ·    :    ·  :     | :   : : |   |  ...  |   |      |
                        +====================================+=========+   |       |   +------+
A_heavy + θ*B_heavy     |██████████████████████████████████████████████|   | D_N-1 |   |  0   |
h = 32 or 48 rows ONLY  +------------------------------------+---------+   +-------+   +------+
(1.06% @ K=4K, 0.07% @ K=64K)  Never stored as h x N: factored via 3m <= 261 XOR buckets!
```

### Submatrix Dimensions & Storage (`K = 256`, `4,096`, `65,536`)

| Submatrix | `rows × cols` | `K = 256` (`N = 328`) | `K = 4,096` (`N = 4,536`) | `K = 65,536` (`N = 72,240`) | Density & Nonzeros | Field & Physical Layout |
| :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| **Packets `G_rx`** | `M_rx × N` | `256 × 328` | `4,096 × 4,536` | `65,536 × 72,240` | `w = 6` or `5`/row (`1.8% → 0.11% → 0.007%`) | `GF(2)` CSR (`u16` `≤ 58,368`, `u32` above) |
| **Hub strip** | `M_rx × p` | `256 × 48` | `4,096 × 224` | `65,536 × 256` | `0–4` taps/row (`~5.5% → 0.9% → 0.8%`) | `GF(2)` inline (`col ≥ N - p`) |
| **LDPC `H_LDPC`** | `S_LDPC × N` | `40 × 328` | `392 × 4,536` | `6,656 × 72,240` | `~25–37` ones/row (`11.3% → 0.60% → 0.035%`) | `GF(2)` column-sampled CSR |
| **Heavy `A ⊕ θB`** | `h × N` | `32 × 328` | `48 × 4,536` | `48 × 72,240` | `~50%` dense (**never** allocated as `h × N`) | `GF(2⁶⁴)` via `3m ≤ 261` XOR buckets + `8×8` panel |
| **Peeled `L_PP`** | `P₀ × P₀` | `~276 × 276` | `~4,295 × 4,295` | `~71,500 × 71,500` | `1` diag + `1–4` sub-diag (`1.1% → 0.004%`) | `GF(2)` sequential `piv4`/`piv5` tape |
| **Residual `H_res`** | `q × u` | `~20 × 52` | `~193 × 241` | `~692 × 740` | `~35%–50%` dense binary after `L_PP` | `GF(2)` SWAR or `8`-bit `M4RI` → `8×8` panels |
| **Core `A_f ⊕ θB_f`** | `h × f` (`f ≤ h`) | **`32 × 32`** | **`48 × 48`** | **`48 × 48`** (`0.000044%`!) | `~50%` dense (`0`, `1`, `θ`, `1 ⊕ θ`) | `GF(2⁶⁴)` Krylov chains (`c ≈ 2` inverses) |

---

## 2. How Encoding Walks Through the Matrix (By Regime)

### 2.1 General Table Mode (`K = 2 .. 262,144`): Solve `D` Once, Emit by Pure XOR

During `wirehair_v3_encoder_init` (or `wirehair_v3_plan_init`), the compiler reduces `[G_sys; H_LDPC; A ⊕ θ·B]` symbolically **once** without touching payload bytes. Each `64 B` strip (`8 × GF(2⁶⁴)` lanes, plus one unpadded `7..14 B` `GF(2⁵⁶..2¹¹²)` tail lane when `S mod 8 != 0`) executes Steps `1–4`, and every outgoing packet runs Step `5`:

```text
STEP 1: SPARSE PEELING + DSU INACTIVATION (Pure GF(2) — Resolves ~95%..99% of Columns)
  Defer p hubs. Pop degree-1 rows (reading the lone column in O(1) via row.col_xor); when
  peeling stalls at degree >= 2, move one DSU degree-2 component representative into U:

      <--------- P_0 peeled (~95%..99%) --------> <-- u -->
   +--------------------------------------------+---------+   +-----+   +-------+
   | \                                          |  :    : |   | D_P |   | Y_piv |  Pass 1:
   | ·\   L_PP (unit lower-triangular,          | :  :    |   |     |   |       |  Forward XOR
   |  · \       1..4 taps/row in piv4/5 tape)   |   :  :  | x +-----+ = +-------+  sweep gives
   | ·  · \                    F_PU (sparse)    |  : :    |   | D_U |   | Y_res |  y = L_PP⁻¹·b
   +--------------------------------------------+---------+   +-----+   +-------+
   |          0 (eliminated across L_PP)        |▓▓ H_res |               (q)
   +============================================+=========+             +-------+
   |          0 (eliminated via reverse tags)   |██ A+θB █|             | rhs_h |
   +--------------------------------------------+---------+             +-------+

STEP 2: BINARY RREF ON H_res (q x u)          STEP 3: 3m BUCKETS + h x f KRYLOV PENCIL
  SWAR (F64/F128/F192 for max(u,q) <= 192)      3*P_0 XOR scatters into 3m <= 261 L1D buckets
  or 8-bit M4RI Gray-code RREF splits D_U       (<= 16.5 KiB) + 8x8 panel forms rhs_h.
  into r binary pivots + f = h free cols:       Left-invert B_core -> T = L_inv * A_core:

       <--- r ---> <- f=h ->                         <-- m_c <= 48 -->
     +------------+---------+                      +---------+--------+
   r | I_r (8x8)  |▓▓ U_p ▓▓| -> D_piv             | C(p_0)  |▓▓▓▓▓▓▓▓|  c ~ 2.00 cyclic chains:
     +------------+---------+                      +---------+--------+  (L_i-1) 1-bit θ-shifts
q-r  |     0      |    0    | (q_chk = 0)          |    0    | C(p_1) |  + 1 GF(2^64) multiply!
     +============+=========+                      +---------+--------+
   h |     0      |██ A_f+θB| -> D_free
     +------------+---------+

STEP 4: PURE-XOR BACK-SUBSTITUTION -> STRIP-MAJOR d_table_64[num_strips_64][N][64 B]
  D_piv = U_p*D_free (+) Q_top*Y_res (8x8 GFNI/shuffle), then replay L_PP forward in 64 B XORs!

STEP 5: ON-DEMAND SPARSE PACKET EMISSION (`wh3_multi_stripes.hpp` — 0 Field Multiplies!)
  SipHash-2-4(seed ^ offset(K), K, id) -> 5 or 6 cols {c0, c1, c2, c3, c4[, c5]}:

  d_table_64[strip s]:  [ D_0 | .. | D_c0 | .. | D_c1 | .. | D_c2 | .. | D_c3 | .. | D_c4 | .. ]
                                      |           |           |           |           |
                                      +-----(⊕)---+-----(⊕)---+-----(⊕)---+-----(⊕)---+
                                                              |
                                                              v
  Output packet[strip s]:                          [  64 B pure-XOR payload  ]
  * Tables > 32 MiB: hold 1 stripe in L2/L3 across 256+ packets + non-temporal streaming stores.
```

### 2.2 Plan-Backed Tiny-`K` `Direct-W` Mode (`K ≤ 32`)

For **`K ≤ 32`** (`S < 1 KiB`, `K < 12`, or multi-threaded), a `WirehairV3EncoderPlan` pre-solves `⌈K / 8⌉` identity `64 B` strips once to store the `N × K` operator `W` over `GF(2⁶⁴)`, bypassing `d_table_64` per message:

```text
TINY-K DIRECT-W BYPASS (K <= 32 — Skips Per-Message d_table_64 Build!)
  Plan time (once):  XOR 6 rows of W -> W_pkt[id] = [ w_0  w_1  ...  w_{K-1} ]  (GF(2^64))
  Per message:       id < K   -> direct memcpy from retained message M[id]
                     id >= K  -> Y[id] = w_0*M[0] ⊕ w_1*M[1] ⊕ ... ⊕ w_{K-1}*M[K-1]
                                 (`wh3_direct_four.hpp` shares 1 source load across 4 repairs)
```

---

## 3. How Decoding Walks Through the Matrix (By Regime)

### 3.1 Zero-Copy Row Substitution & Transactional Rank/Integrity Check

Incoming packets stage directly into `output_blocks[0 .. K-1]` plus `E` overflow buffers (`extra_blocks[0 .. E-1]`, default `16`). When all `K` originals arrive (`0` losses), `finalize_l0_systematic_complete()` finishes in `O(1)` with zero matrix work. Otherwise, once `M_rx ≥ K` unique packets arrive, received repairs replace missing systematic rows in `G_rx`:

```text
ROW SUBSTITUTION AT RECEIVER (Example: K = 6, originals 1 & 4 lost, repairs 6 & 7 arrived)

  G_rx rows       Active & Hub Columns (N)     Staged Buffer
  ---------   +------------------------------+   +--------+
  ID 0 (sys)  | ·     ·        ·     ·   : : |   |  M_0   |  In home output_blocks[0]
  ID 2 (sys)  |    ·     ·         ·   · : : |   |  M_2   |  In home output_blocks[2]
  ID 3 (sys)  | ·           ·   ·      · : : |   |  M_3   |  In home output_blocks[3]
  ID 5 (sys)  |      ·   ·        ·    · : : |   |  M_5   |  In home output_blocks[5]
  ID 6 (rep)  |   ·    ·     ·       ·   : : |   |  R_6   |  Staged in vacant output_blocks[1]
  ID 7 (rep)  | ·        ·      ·  ·     : : |   |  R_7   |  Staged in vacant output_blocks[4]
              +------------------------------+   +--------+
  ---> Symbolic Compile (Steps 1..3 in comp_ws):
       * Rank f > h or singular pencil? -> WirehairV3_NeedMore (0 staged buffers mutated!).
       * Surplus rows (M_rx > K -> q_chk = q - r > 0 or f < h)? -> Read-only Prevalidate checks
         `Q_bot * Y_res == 0` & surplus heavy rows == 0 BEFORE relocating R_6 / R_7!
```

### 3.2 Hand-Verifiable `3`-Block Hex Trace (`1` Byte / Lane)

Trace `K = 3` originals (`M₀ = 5B, M₁ = 1A, M₂ = 06`) over `N = 8` cols `(a..f, hubs x, y)` when `M₁, M₂` drop and repairs `R₃ = 1C, R₄ = 41` arrive (`C₀: a⊕x=0`, `C₁: a⊕b⊕y=0`, `C₂: c⊕d⊕x=0`; `H₀: e⊕y⊕θc=0`, `H₁: f⊕θy=0`):

```text
1. Peel degree-1 LDPC C_0, C_1:  a = x,  b = x ⊕ y   (collapses a⊕b⊕x⊕y -> x in packet rows)
2. Remaining 4 rows all have degree 2 -> Inactivate c (defer c with hubs x, y):
     P_0: e = 5B ⊕ x ⊕ c      P_3: d = 1C ⊕ x ⊕ e = 47 ⊕ c      P_4: f = 41 ⊕ x ⊕ d
3. Residual binary row C_2:  x ⊕ c ⊕ (47 ⊕ c) = 0   ==>  Binary RREF fixes pivot x = 47!
4. Plug e = 1C⊕c, f = 41⊕c into heavy pencil H_0, H_1 (2 x 2 GF(2^64) core):
     [ 1⊕θ  1 ] [ c ] = [ 1C ]  --(r1 ^= θ*r0)--> (1⊕θ⊕θ^2)c = 41⊕38 = 79  ==>  c = 13
     [  1   θ ] [ y ]   [ 41 ]                    y = 1C ⊕ 13 ⊕ 26          ==>  y = 29
5. Recover missing blocks:  e = 1C⊕13 = 0F,  f = 41⊕13 = 52
     M_1 = x ⊕ e ⊕ f = 47 ⊕ 0F ⊕ 52 = 1A!          M_2 = x ⊕ c ⊕ f = 47 ⊕ 13 ⊕ 52 = 06!
```

### 3.3 Three Payload Strip Cache Regimes (`Small-K` vs `In-L3 Unpeel` vs `L3 Slab`)

```text
REGIME A — SMALL / MEDIUM K < 4,096 (Grouped 4/8-Strip Sweep or Missing-Output Projection)
  * 4-strip (`wh3_pivot_four.hpp`) / 8-strip grouping decodes the pivot tape ONCE while
    advancing 4 or 8 adjacent 64 B strips together (+12-step input prefetch).
  * Few losses (<= min(2h, 96) lost, S >= 256 B): `Wh3OutputProjPlan` projects (D_piv, D_free)
    directly onto missing systematic rows, skipping Pass-2 L_PP replay across all N cols!

REGIME B — LARGE K >= 4,096, COMPACT PACKETS (S <= 2 KiB or K*S < 8 MiB: +0 B In-L3 Unpeel)
  `d_stripe` fits in L3 (290 KiB @ K=4K, 4.6 MiB @ K=64K) and inverts L_PP in place (+0 B RAM):

  Pass 1 (fwd):   inputs[O] --(peel L_PP^-1)--> d_stripe[0..P_0-1] = y     | [P_0..N-1] = 0
  Core solve:     3m buckets + 8x8 panels + Krylov -> (D_piv, D_free)
  Unpeel (bwd!):  walk piv4 tape P_0-1 -> 0 while [P_0..N-1]==0  ==>  d_stripe[0..P_0-1] = b!
  Repeel (in L3): write (D_piv, D_free) into [P_0..N-1], walk 0 -> P_0-1 (0 DRAM ptr reads!)

REGIME C — LARGE K >= 4,096, WIDE PACKETS (S > 2 KiB & K*S >= 8 MiB: Monotonic L3 Slab)
  At K = 65,536, random `inputs[O[step]]` gather touches 65,536 4 KiB pages — thrashing the
  ~1,536-entry CPU STLB (6 MiB reach). Tiling G in {2, 4, 8, 16} strips keeps all I/O monotonic:

  DRAM Received Buffers (0 .. K+E-1)              L3 Slab: slab_base[0..G-1][0..N-1][64 B]
  +------+------+------+------+------+            +--------------------------------------+
  | Buf0 | Buf1 | Buf2 | ...  |Buf255| ===(A)===> | G strips x N cols (100% L3-resident) |
  +------+------+------+------+------+  Monotonic |                                      |
   Sequential 256-buffer windows keep   gather    |  (B) Parallel In-L3 Solve across G   |
   active 4 KiB pages <= 1,536 STLB!              |      strips (Pass 1 -> Krylov ->     |
                                                  |      Backward-Unpeel -> Repeel,      |
  DRAM Missing Output Buffers (0 .. K-1)          |      ZERO DRAM/STLB pointer reads!)  |
  +------+      +------+      +------+            |                                      |
  | Out1 |      | Out4 |      | ...  | <===(C)=== +--------------------------------------+
  +------+      +------+      +------+  Monotonic writeback (_mm512_stream_si512 + task sfence)
```

---

## 4. Regime Cheatsheet & Where to Read the Code

| Regime | Active When | Index / Core `h` / Tap `w` | Matrix & Cache Path |
| :--- | :--- | :---: | :--- |
| **Tiny-`K` `Direct-W`** | Plan-backed encoder, `K ≤ 32` (`S < 1 KiB`, `K < 12`, or `MT`) | `u16` · `h = 32` · `w = 6` | Precomputed `N × K` `GF(2⁶⁴)` `W` (`0` `d_table_64` solve) |
| **Small / Low-Mid `Pc16`** | `K = 2 .. 2,048` | `u16` · `h = 32` (`48` on `257..512`) · `w = 6` / `5` | `F64`/`F128`/`F192` SWAR RREF + Composed panels + `8`/`4`-strip group |
| **Mid / Upper `Pc16`** | `K = 2,049 .. 58,368` (`K + S_LDPC + E ≤ 65,533`) | `u16` · `h = 48` · `w = 5` | `8`-bit `M4RI` RREF + In-L3 Unpeel (`S ≤ 2 KiB`) or Monotonic L3 Slab |
| **Large `Pc32`** | `K = 58,369 .. 262,144` | `u32` (`16/17b` `piv4` tape `≤ 60K`) · `h = 48` · `w = 5` | `8`-bit `M4RI` RREF + In-L3 Unpeel or `G ∈ {2, 4}` L3 Slab (`~1.09×` RAM) |
| **Unpadded `S-TAIL`** | Any `K` when `S mod 8 != 0` (`t ∈ {7, 9..14} B`) | Reuses main binary schedule | Single `Wh3U128` lane over `GF(2⁵⁶ .. 2¹¹²)` (`0` wire padding) |

| Matrix Stage | Source Files | Key Functions |
| :--- | :--- | :--- |
| **C99 API, Zero-Copy Pool & `0`-Loss** | `include/wirehair/wirehair_v3.h`, `codec/v3/wh3_c_api.cpp` | `wirehair_v3_encoder_init`, `wirehair_v3_decoder_try_decode`, `finalize_l0_systematic_complete` |
| **`11`-Band Params, Seeds & `3m` Tags** | `codec/v3/wh3_prf.cpp`, `codec/v3/wh3k002_seed_table.hpp` | `wh3_get_pc_params`, `wh3_default_seed_offset`, `sample_pc_support_impl`, `build_precode_and_tags_impl` |
| **Steps 1–3 (Peel, SWAR/M4RI, Krylov)** | `codec/v3/wh3_pencil_solver.cpp` | `compile_pc_system`, `run_inactivation_peel`, `m4ri_rref`, `compile_pencil_schedule` |
| **Steps 4–5 (`4`-Strip, `Direct-W`, XOR)** | `codec/v3/kernels/wh3_multi_stripes.hpp`, `wh3_pivot_four.hpp`, `wh3_direct_four.hpp` | `wh3_emit_multi_stripes_t`, `solve_four_strips`, `emit_four_dense` |
| **Large-`K` Unpeel & Monotonic L3 Slab** | `codec/v3/kernels/wh3_strip64_unpeel.hpp`, `wh3_avx512_common.hpp`, `wh3_pencil_solver.cpp` | `strip64_unpeel_inplace_backward`, `compute_l3_slab_params`, `GatherCtx` / `ScatterCtx` |
| **Arena, `S-TAIL` & `10` SIMD Backends** | `codec/v3/wh3_internal.hpp`, `codec/v3/wh3_kernels.hpp`, `codec/v3/kernels/wh3_kernels_*.cpp` | `Wh3LayoutPlanner`, `wh3_split_sparse_lanes`, `select_wh3_kernels` |
