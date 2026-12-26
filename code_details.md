# Wirehair V3 — Matrix Walkthrough for Encoding & Decoding

Wirehair V3 (`WIREHAIR_3.0`) maps `K = 2 .. 262,144` source blocks (`S = 7 B .. 64 MiB` nominal; final block `1 .. S` B) through **`N = K + S_LDPC + h`** intermediate blocks `D[0 .. N-1]` governed by **`A · D = b`**. All `M_rx + S_LDPC` packet and LDPC rows are binary XOR over `GF(2)`; **only `h ∈ {32, 48}` rows** use `GF(2⁶⁴)` (`X⁶⁴ + X⁴ + X³ + X + 1`, `0x1B`, where `θ = 2` is a 1-bit shift).

**Encoder and decoder solve the same matrix.** The encoder puts `M[0 .. K-1]` in the top rows to solve `D` once and emits packets by XORing `5` or `6` blocks of `D`; the decoder puts `M_rx ≥ K` received packets in those top rows, solves `D`, and reconstructs missing originals.

---

## 1. The Matrix (Sizes, Layout & Density)

> **Shading:** `·` low-weight (`5` or `6` ones/row) · `:` sparse `GF(2)` · `▓` dense `GF(2)` · `█` dense `GF(2⁶⁴)` pencil (`a ⊕ θ·b`, where binary planes `A` and `B` each average `~50%` ones)

```text
ORIGINAL THREE-LAYER SYSTEM  —  (M_rx + S_LDPC + h) rows x N cols   (N = K + S_LDPC + h)
Columns:  a = N - p active peeling cols [0, a)  |  p permanent hubs [a, N)

                          <--------- a = N - p ---------> <-- p -->
                          (active columns: peeled first)    (hubs)
                        +---------------------------------+--------+   +-------+   +------+
G_rx  (M_rx >= K rows)  |  ·    ·        ·                |  :  :  |   |  D_0  |   | Y_rx |
Exact w=6 (K<=1024) or  |    ·     ·            ·         | :  :   |   |  ...  |   | (or  |
w=5 (K>=1025) ones/row  |  ·           ·    ·             |   :  : |   |       |   |  M)  |
                        +---------------------------------+--------+   |       |   +------+
H_LDPC  (S_LDPC rows)   |  :   ·   :      ·    :     ·    |  : : : | x |  D_j  | = |  0   |
Sparse check rows GF(2) |    ·   :    : ·    :   ·  :     | :  : : |   |  ...  |   |      |
                        +=================================+========+   |       |   +------+
A_heavy + θ*B_heavy     |██████████████████████████████████████████|   | D_N-1 |   |  0   |
h = 32 or 48 rows ONLY  +---------------------------------+--------+   +-------+   +------+
                        Factored through 3m <= 261 XOR buckets (never allocated as h x N)
```

### Exact Submatrix Dimensions & Typical Exact-`K` Peel Sizes (`K = 256`, `4,096`, `65,536`)

| Submatrix | `rows × cols` | `K = 256` (`N = 328`) | `K = 4,096` (`N = 4,536`) | `K = 65,536` (`N = 72,240`) | Nonzeros & Layout |
| :--- | :---: | :---: | :---: | :---: | :--- |
| **Packets `G_rx`** *(exact)* | `M_rx × N` | `256 × 328` | `4,096 × 4,536` | `65,536 × 72,240` | `w = 6` or `5`/row · `GF(2)` CSR (`u16` / `u32`) |
| **Hub strip** *(exact)* | `M_rx × p` | `256 × 48` | `4,096 × 224` | `65,536 × 256` | `0–4` taps/row (`col ≥ N - p`) |
| **LDPC `H_LDPC`** *(exact)* | `S_LDPC × N` | `40 × 328` | `392 × 4,536` | `6,656 × 72,240` | `~25–37` ones/row · `GF(2)` CSR |
| **Heavy `A ⊕ θB`** *(exact)* | `h × N` | `32 × 328` | `48 × 4,536` | `48 × 72,240` | `~50%`/plane (`{0,1,θ,1⊕θ}`) via `3m ≤ 261` buckets |
| **Peeled `L_PP`** *(typical)* | `P₀ × P₀` | `~276 × 276` | `~4,295 × 4,295` | `~71,500 × 71,500` | `1` diag + `1–4` sub-diag · `piv4`/`piv5` tape |
| **Residual `H_res`** *(typical)* | `q × u` | `~20 × 52` | `~193 × 241` | `~692 × 740` | Dense `GF(2)` after `L_PP` · SWAR or `8`-bit `M4RI` |
| **Core `A_f ⊕ θB_f`** *(exact-`K`)* | `h × f` (`f ≤ h`) | **`32 × 32`** | **`48 × 48`** | **`48 × 48`** | `GF(2⁶⁴)` `ker(B_f)` deflation + Krylov chains |

---

## 2. How Encoding Walks Through the Matrix (By Regime)

### 2.1 General Table Mode (`K = 2 .. 262,144`): Compile Once, Solve `D`, Emit by XOR

1. **Symbolic compile (once per `(profile, K, seed)`):** `compile_pc_system` builds the `piv4`/`piv5` peeling tape, `8×8` binary panels, and Krylov companion schedule before reading payload bytes.
2. **Per-message strip solve:** Payloads split into `L` main `64 B` strips (`8 × GF(2⁶⁴)` lanes; last main strip `≤ 64 B`) plus **at most `1` optional unpadded `t ∈ {7, 9..14} B` tail lane per packet** (`GF(2⁵⁶..2¹¹²)`) when `S mod 8 != 0`:

```text
STEP 1: SPARSE PEELING + DSU INACTIVATION (Pure GF(2) -> P_0 = N - u Peeled Columns)
  Defer p hubs. Pop degree-1 rows (O(1) via row.col_xor); when peeling stalls at
  degree >= 2, move one DSU degree-2 component representative into U:

      <-------- P_0 = N - u peeled --------> <-- u -->
   +----------------------------------------+---------+   +-----+   +-------+
   | \                                      |  :    : |   | D_P |   | Y_piv |  Pass 1:
   | ·\   L_PP (unit lower-triangular,      | :  :    |   |     |   |       |  Forward XOR
   |  · \       1..4 taps/row in piv4/5)    |   :  :  | x +-----+ = +-------+  sweep gives
   | ·  · \                 F_PU (sparse)   |  : :    |   | D_U |   | Y_res |  y = L_PP⁻¹·b
   +----------------------------------------+---------+   +-----+   +-------+
   |        0 (eliminated across L_PP)      |▓▓ H_res |               (q)
   +========================================+=========+             +-------+
   |        0 (eliminated via reverse tags) |██ A+θB █|             | rhs_h |
   +----------------------------------------+---------+             +-------+

STEP 2: BINARY RREF ON H_res (q x u)          STEP 3: 3m BUCKETS + KRYLOV PENCIL (f <= h)
  SWAR (max(u,q) <= 192) or 8-bit M4RI splits   3*P_0 bucket XORs (<= 16.5 KiB) + 8x8 panel
  D_U into r pivots + f = u - r <= h free cols  form rhs_h. Deflate ker(B_f) (ν = f - m_c),
  (exact-K full-rank case: f = h, q_chk = 0):   then left-invert B_core -> T = L_inv*A_core:

        <--- r ---> <- f <= h ->                     <-- m_c <= 48 -->
      +------------+------------+                 +---------+--------+
    r | I_r (8x8)  |▓▓▓ U_p ▓▓▓▓| -> D_piv        | C(p_0)  |▓▓▓▓▓▓▓▓|  c ~ 2.00 chains:
      +------------+------------+                 +---------+--------+  2(L_i-1) 1-bit shifts
q_chk |     0      |     0      | (Q_bot*Y_res)   |    0    | C(p_1) |  + 1 GF(2^64) multiply
      +============+============+                 +---------+--------+
    h |     0      |██ A_f+θB_f | -> D_free
      +------------+------------+

STEP 4: PURE-XOR BACK-SUBSTITUTION -> STRIP-MAJOR d_table_64[L][N][64 B] (+ optional d_tail)
  D_piv = U_p*D_free ⊕ Q_top*Y_res (8x8 panels), then replay L_PP forward in 64 B XORs.
```

3. **Step 5 — On-demand sparse packet emission (`0` field multiplies):** SipHash-2-4 maps `(seed ⊕ c(K), K, id)` to `w ∈ {5, 6}` columns and XORs `Y[id] = D[c0] ⊕ ... ⊕ D[c_{w-1}]` (`wh3_multi_stripes.hpp`). Large batches (`count ≥ 512` when `d_table_64 > 32 MiB` with `1 MiB < 64N ≤ 24 MiB`, or `AVX-512` streaming; [Ch. 4 §4.4](docs/math/04-unpadded-tail-and-parallel.md)) put strips outside `512`-packet tiles.

### 2.2 Plan-Backed `Direct-W`, Small-Loss Cache & Strip-Resident Bulk Encode

For a `WirehairV3EncoderPlan` at **`K ≤ 32`** (`Pc16`) when `max_workers > 1`, `K < 12`, `S < 1,024 B`, or `plan.prefix_supp_count < K` ([Ch. 4 §4.4](docs/math/04-unpadded-tail-and-parallel.md)), the plan pre-solves `⌈K / 8⌉` identity strips once to store the `N × K` `GF(2⁶⁴)` operator `W`. `encoder_init_with_plan` retains an internal copy of `M` (so callers can free `msg` immediately) and skips `d_table_64`:

```text
TINY-K DIRECT-W BYPASS (K <= 32 — Skips Per-Message d_table_64 Build)
  Plan time (once):  XOR 6 rows of W -> W_pkt[id] = [ w_0  w_1  ...  w_{K-1} ]  (GF(2^64))
  Per message:       id < K   -> memcpy from encoder's internal source snapshot M[id]
                     id >= K  -> Y[id] = w_0*M[0] ⊕ w_1*M[1] ⊕ ... ⊕ w_{K-1}*M[K-1]
```

Two additional opt-in fastpaths cut memory or small-loss latency ([Ch. 4 §4.4](docs/math/04-unpadded-tail-and-parallel.md)):
- **Plan small-loss decoder cache (`WirehairV3DecoderOptions::plan`):** `wirehair_v3_plan_init` solves a `1`-strip transposed-adjoint pass to cache `r_cache = min(prefix_supp_count, 4)` dense `GF(2⁶⁴)` rows (`32 * K` B at `r_cache = 4`), letting decoders sharing `(profile_id, K, seed)` resolve `m ≤ r_cache` losses repaired within `[K, K + r_cache)` directly in `O(K)` (`+0 B` decoder arena).
- **Strip-resident bulk encoder (`WirehairV3EncoderOptions::strip_resident = 1`, `K ≥ 4,096`):** Borrows caller `message` by reference instead of allocating `num_strips_64 * N * 64 B` for `d_table_64`, solving `G`-strip L3 Schur waves on demand across serialized `emit_*` calls.

---

## 3. How Decoding Walks Through the Matrix (By Regime)

### 3.1 Zero-Copy Row Substitution & Transactional Validation

Packets stage directly into `output_blocks[0 .. K-1]` plus `E` overflow buffers (`extra_blocks[0 .. E-1]`, default `16`). When all `K` originals arrive (`0` losses), `finalize_l0_systematic_complete()` finishes in `O(1)` without matrix work. Otherwise, once `M_rx ≥ K` unique packets arrive, staged repairs substitute for missing systematic rows in `G_rx`:

```text
ROW SUBSTITUTION AT RECEIVER (K = 4, originals 1 & 3 lost, repairs 4 & 5 staged in place)
  G_rx row 0 (ID 0, sys) -> | ·   ·      ·    ·  : : |   output_blocks[0] = M_0 (home)
  G_rx row 1 (ID 2, sys) -> |   ·    ·     ·  ·  : : |   output_blocks[2] = M_2 (home)
  G_rx row 2 (ID 4, rep) -> | ·    ·   ·      ·  : : |   output_blocks[1] = R_4 (vacant 1)
  G_rx row 3 (ID 5, rep) -> |   ·   ·    ·    ·  : : |   output_blocks[3] = R_5 (vacant 3)
```

Compilation runs in `comp_ws`: if `f > h` or the pencil is singular, `try_decode` returns `WirehairV3_NeedMore` (**`0` staged buffers mutated**). When `M_rx > K` gives `q_chk > 0` or `f < h`, a read-only **`checks_only` prevalidation pass** checks `Q_bot · Y_res == 0` and all `h` heavy rows before relocating repairs (`WirehairV3_CorruptPayload` on mismatch).

### 3.2 Toy `3`-Block Hex Trace (`1` Byte / Lane Teaching Example)

*Reduced toy system (`K = 3, N = 8, 1 B/lane`; production `K = 3` uses `N = 63` and `S ≥ 7 B`).* Source bytes `M₀ = 5B, M₁ = 1A, M₂ = 06` over `(a..f, hubs x, y)` obey `M₀ = a⊕b⊕e⊕y = 5B`, `M₁ = x⊕e⊕f = 1A`, `M₂ = x⊕c⊕f = 06`, LDPC `C₀: a⊕x=0`, `C₁: a⊕b⊕y=0`, `C₂: c⊕d⊕x=0`, and heavy `H₀: e⊕y⊕θc=0`, `H₁: f⊕θy=0`. Drop `M₁, M₂`; receive `M₀ = 5B`, `R₃ = a⊕b⊕d⊕e⊕y = 1C`, `R₄ = a⊕b⊕d⊕f⊕y = 41`:

```text
1. Peel degree-1 LDPC C_0, C_1:  a = x,  b = x ⊕ y   (collapses a⊕b⊕y -> x in M_0, R_3, R_4)
2. Remaining 4 rows all have degree 2 -> Inactivate c (defer c with hubs x, y):
     M_0: e = 5B ⊕ x ⊕ c      R_3: d = 1C ⊕ x ⊕ e = 47 ⊕ c      R_4: f = 41 ⊕ x ⊕ d
3. Residual binary row C_2:  x ⊕ c ⊕ (47 ⊕ c) = 0   ==>  Binary RREF fixes pivot x = 47!
4. Substitute e = 1C⊕c, f = 41⊕c into heavy pencil H_0, H_1 (2 x 2 GF(2^64) core, θ = 2):
     [ 1⊕θ  1 ] [ c ] = [ 1C ]  --(r1 ^= θ*r0)--> (1⊕θ⊕θ^2)c = 41⊕38 = 79  ==>  c = 13
     [  1   θ ] [ y ]   [ 41 ]                    y = 1C ⊕ 13 ⊕ 26          ==>  y = 29
5. Recover missing blocks:  e = 1C⊕13 = 0F,  f = 41⊕13 = 52
     M_1 = x ⊕ e ⊕ f = 47 ⊕ 0F ⊕ 52 = 1A!          M_2 = x ⊕ c ⊕ f = 47 ⊕ 13 ⊕ 52 = 06!
```

### 3.3 Three Payload Strip Cache Regimes

```text
REGIME A — SMALL / MEDIUM K < 4,096 (Grouped 4/8-Strip Sweep or Missing-Output Projection)
  * 4/8-strip grouping (`wh3_pivot_four.hpp`) decodes the pivot tape once across 4–8 strips.
  * Few losses (<= min(2h, 96) lost, S >= 256 B): `Wh3OutputProjPlan` projects (D_piv, D_free)
    directly onto missing systematic rows, skipping Pass-2 L_PP replay across all N cols.

REGIME B — LARGE K >= 4,096, COMPACT PACKETS (+0 B In-L3 Backward-Unpeel)
  `d_stripe` (`64*N` B = 283.5 KiB @ K=4,096; 4.41 MiB @ K=65,536) stays in L3 (+0 B RAM):
  1. Pass 1 (fwd):   inputs[O] --(L_PP⁻¹)--> d_stripe[0..P_0-1] = y (+ Y_res & 3m buckets)
  2. Unpeel (bwd!):  walk piv4 P_0-1 -> 0 while [P_0..N-1]==0  ==>  d_stripe[0..P_0-1] = b!
  3. Core solve:     8x8 panels + Krylov write (D_piv, D_free) into d_stripe[P_0..N-1]
  4. Repeel (in L3): walk piv4 0 -> P_0-1 inside d_stripe (ZERO second DRAM pointer gather)

REGIME C — LARGE K >= 4,096, WIDE PACKETS (S > 2,048 B & K*S >= 8 MiB: Monotonic L3 Slab)
  `compute_l3_slab_params` tiles G = min(L, G_max(K)) full strips (G_max = 16 @ 4K, 8 @ <=16K,
  4 @ <=64K, 2 @ >64K; 1T: G <= 1 + floor(0.035*K*S / (64N)); MT: K <= 64K, S < 32 KiB,
  G >= workers) on x86 AVX2+ / ARM64 NEON+:
    (A) Monotonic Gather -> (B) In-L3 Solve across G strips -> (C) Monotonic Scatter to DRAM
```

---

## 4. Regime Cheatsheet & Where to Read the Code

| Regime | Governing Condition | Key Parameters & Path |
| :--- | :--- | :--- |
| **Tiny-`K` `Direct-W`** | Plan encoder, `K ≤ 32` (`MT`, `K < 12`, `S < 1 KiB`, or `prefix_supp < K`) | `u16` · `h = 32` · `w = 6` · `N × K` `GF(2⁶⁴)` `W` |
| **Compact `Pc16`** | `K ≤ 58,368` and `K + S_LDPC + E ≤ 65,533` | `u16` · `h = 32` / `48` · `w = 6` (`≤ 1,024`) / `5` |
| **Extended `Pc32`** | `K = 58,369 .. 262,144` (or `K + S_LDPC + E > 65,533`) | `u32` (`16/17b` `piv4` `≤ 60K`) · `h = 48` · `w = 5` (`~1.09×` `1T` MTU RAM) |
| **RREF & Strip Cache** | `max(u, q) ≤ 192` vs `> 192` · `K < 4,096` vs `K ≥ 4,096` | SWAR vs `8`-bit `M4RI` · `4/8`-strip group vs In-L3 Unpeel / Slab |
| **Unpadded `S-TAIL`** | Any `K` when `S mod 8 != 0` (`1` tail lane `t ∈ {7, 9..14} B` / pkt) | Reuses binary schedule over `GF(2⁵⁶ .. 2¹¹²)` (`0` padding) |

| Matrix Stage | Primary Source File | Main Entry Point |
| :--- | :--- | :--- |
| **C99 API & Zero-Copy Pool** | `codec/v3/wh3_c_api.cpp` | `wirehair_v3_encoder_init`, `wirehair_v3_decoder_try_decode` |
| **`11`-Band Params & `3m` Tags** | `codec/v3/wh3_prf.cpp` | `wh3_get_pc_params`, `sample_pc_support_impl` |
| **Peel, SWAR/M4RI & Krylov** | `codec/v3/wh3_pencil_solver.cpp` | `compile_pc_system`, `compile_pencil_schedule` |
| **Grouped Strips & XOR Emit** | `codec/v3/kernels/wh3_multi_stripes.hpp` | `wh3_emit_multi_stripes_t`, `solve_four_strips` |
| **In-L3 Unpeel & L3 Slab** | `codec/v3/kernels/wh3_strip64_unpeel.hpp` | `strip64_unpeel_inplace_backward`, `compute_l3_slab_params` |
| **5-Phase Arena & `10` ISAs** | `codec/v3/wh3_internal.hpp` | `Wh3LayoutPlanner`, `select_wh3_kernels` |
