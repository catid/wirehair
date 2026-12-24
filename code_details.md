# Wirehair V3 — Visual Architecture & Subalgorithm Guide

Wirehair V3 (`WIREHAIR_3.0`) turns any message of `K = 2 .. 262,144` source blocks (`S = 7 B .. 64 MiB` per block) into an on-demand rateless fountain of interchangeable packets. A receiver reconstructs the exact message as soon as *any* `K` independent packets arrive in any order — without retransmission handshakes, generator matrices on the wire, byte-field lookup tables, or hot-path heap allocations.

This guide combines a 60-second mental model, a hand-solvable hex example paired with a byte-exact production test vector, and **12 focused Mermaid diagrams** tracing every encoding and decoding subalgorithm from `include/wirehair/wirehair_v3.h` down to the 10 per-TU SIMD backends in `codec/v3/kernels/`.

---

## 1. 60-Second Mental Model & Bird's-Eye Architecture

### Why Naive Random XOR Stalls — and Why `GF(256)` Cores Hit a Wall

- **Direct random XORs stall near the finish line:** XORing random subsets of original blocks `M₀ .. M_{K-1}` hits the Coupon Collector bottleneck (needing `O(K log K)` packets) unless backed by `O(K³)` Gaussian elimination.
- **Dense `GF(256)` cores trade away scale and exact-`K` reliability:** RFC 6330 RaptorQ introduces intermediate precode blocks, but solves its residual dense core over `GF(256)` — capping `K ≤ 56,403`, relying on byte lookup tables, and failing roughly `1 in 300` exact-`K` decodes due to `GF(256)` rank deficits.

### Wirehair V3's Three-Part Engine (Shared by Encoder and Decoder)

1. **One intermediate precode vector `D[0 .. N-1]` (`N = K + s + h`):** Before emitting packets, the encoder solves a sparse linear system once so that every original packet `id ∈ [0, K)` equals the pure binary XOR of exactly `w = 6` (`K ≤ 1,024`) or `w = 5` (`K ≥ 1,025`) intermediate blocks `D[j]`, while `s` sparse binary LDPC parity rows and `h ∈ {32, 48}` heavy `GF(2⁶⁴)` matrix-pencil rows evaluate to zero.
2. **Pure-XOR rateless repair emission (`id ≥ K`):** Every repair packet ID seeds `SipHash-2-4` to pick `6` or `5` indices in `[0, N)` and XORs those `D[j]` blocks together (`4` or `5` vector XORs per `64 B` strip — zero finite-field multiplies during repair generation).
3. **Linear-time binary peeling + compact `32`/`48`-row `GF(2⁶⁴)` Krylov finish:** The receiver feeds whichever `M_rx ≥ K` packets arrived into the *exact same solver*. Sparse peeling and binary elimination resolve nearly all `N` unknowns in pure XORs, leaving at most `f ≤ h ≤ 48` free variables over `GF(2⁶⁴)` (`X⁶⁴ + X⁴ + X³ + X + 1`, `0x1B`). Cyclic Krylov companion chains solve that core using 1-bit shifts plus an average of **2.00 vector-scalar `GF(2⁶⁴)` multiplies per `64 B` strip**, cutting general exact-`K` rank misses to **`~1 in 4.5 million` (`2.20 × 10⁻⁷`)** and **`0`** on certified prefix loss patterns (`seed = 0`).

```mermaid
flowchart LR
    M["Original Message M (K = 2..262,144 blocks, S = 7 B..64 MiB)"] --> PRE["Shared Solver on G_sys: Build D_0..D_{N-1} (N = K + s + h)"]
    PRE --> SYS["Systematic IDs (0 .. K-1): Exact Original Block Payloads"]
    PRE --> REP["Rateless Repair IDs (K .. 2^32-1): 5-Tap or 6-Tap Pure XOR of D"]
    SYS --> NET["Lossy / Reordered Transport (Drops, Reordering, Multi-Path)"]
    REP --> NET
    NET --> RX["Zero-Copy Receive Pool (Any M_rx >= K Distinct Packets)"]
    RX --> PEEL["Flat-CSR + DSU Binary Peeling & SWAR / 8-Bit M4RI RREF"]
    PEEL --> KRY["32/48-Row GF(2^64) Krylov Companion-Chain Solve"]
    KRY --> OUT["In-L3 Repeel / Projection -> Exact Contiguous Message View"]
```

### End-to-End Session Flow

```mermaid
sequenceDiagram
    participant App as "Sender Application"
    participant Enc as "WirehairV3Encoder"
    participant Net as "Lossy Channel (UDP / QUIC / Radio)"
    participant Dec as "WirehairV3Decoder"

    App->>Enc: wirehair_v3_encoder_init() with 32 B WHV3 descriptor + message
    Note over Enc: Solve G_sys * D = M once (or bind immutable Plan)
    App->>Dec: Deliver 32 B WHV3 descriptor out-of-band (AEAD / TLS / QUIC)
    Enc->>Net: Emit systematic blocks id = 0 .. K - 1
    Note over Net: Channel drops L blocks and reorders survivors
    Net->>Dec: Stage surviving originals directly into output_blocks
    Enc->>Net: Stream on-demand repair blocks id = K, K + 1, ...
    Net->>Dec: Stage repairs into vacant output_blocks + extra_blocks
    alt All K originals arrived (L == 0)
        Note over Dec: O(1) finalize_l0_systematic_complete() bypasses solver
    else Mixed originals + repairs reach M_rx == K
        Note over Dec: Transactional Compile -> Prevalidate -> Strip Execute
        alt Rare rank deficit (~1 in 4.5M)
            Dec-->>Net: WirehairV3_NeedMore (0 buffer mutations, await 1 repair)
            Net->>Dec: Next independent repair -> recompile & solve
        end
    end
    Dec-->>App: wirehair_v3_decoder_message_view() exposes exact message_bytes
```

### Core Vocabulary & `32`-Byte `"WHV3"` Wire Descriptor

| Quantity / Field | Meaning | Code Symbol & Wire Layout |
| :--- | :--- | :--- |
| `K`, `S`, `S_final` | Source block count `⌈message_bytes / S⌉`, nominal & final block size | `Wh3PcParams::k` (`2..262,144`), `block_bytes` (`7 B..64 MiB`), `final_block_bytes` (`1..S`) |
| `s`, `h`, `N` | Sparse LDPC rows `s`, heavy pencil rows `h ∈ {32, 48}`, total columns `N = K + s + h` | `Wh3PcParams::{s, h, n}` (`N = 60` at `K = 2` up to `N = 288,816` at `K = 262,144`) |
| `p`, `a` | Permanent-inactive hub columns `[a, N)` and active peeling columns `[0, a)` | `Wh3PcParams::p` (`20..320`), `Wh3PcParams::a = N - p` |
| `D[0 .. N-1]` | Solved intermediate precode blocks | `d_table_64[num_strips_64][N][64 B]` + optional `d_tail[N]` (`Wh3U128`) |
| `WirehairV3Descriptor` | Canonical `32 B` little-endian session header | `[0..3] "WHV3"`, `[4..7] version=1`, `[8..15] profile_id`, `[16..23] message_bytes`, `[24..27] block_bytes`, `[28..31] seed` |

> [!IMPORTANT]
> **Pure erasure contract:** Wirehair V3 does not embed a cryptographic MAC or packet CRC inside payloads. Applications carry the `32 B` descriptor and packet IDs inside an authenticated or CRC-checked transport frame (QUIC, DTLS, AEAD, or link-layer CRC).

---

## 2. Worked Numeric Mini-Example & Byte-Exact Production Vector

### 2.1 Hand-Solvable Miniature (`K = 3` Originals, `N = 8` Intermediate Unknowns)

To see every solver stage on paper without 60-column matrices, take three 1-byte originals `M₀ = 5B`, `M₁ = 1A`, `M₂ = 06` over eight intermediate unknowns `(a, b, c, d, e, f, x, y)` where `(x, y)` are permanent-inactive hubs (`p = 2`), `θ` is a 1-bit left shift (`0x02`), every packet has degree `6`, three sparse LDPC rows `C₀..C₂` equal `00`, and two heavy pencil rows `H₀, H₁` equal `00`:

```text
Systematic & repair supports (degree 6):        Sparse LDPC checks:         Heavy pencil checks:
  ID 0 (sys): a ^ b ^ c ^ e ^ x ^ y = 5B          C0: a ^ x         = 00      H0: e ^ y ^ theta*c = 00
  ID 1 (sys): a ^ b ^ e ^ f ^ x ^ y = 1A          C1: a ^ b ^ y     = 00      H1: f ^ theta*y     = 00
  ID 2 (sys): a ^ b ^ c ^ f ^ x ^ y = 06          C2: c ^ d ^ x     = 00
  ID 3 (rep): a ^ b ^ d ^ e ^ x ^ y = Y3
  ID 4 (rep): a ^ b ^ d ^ f ^ x ^ y = Y4
```

1. **Encoder Peeling & Binary RREF:** From `C₀` and `C₁`, `a = x` and `b = x ⊕ y`, so the shared prefix `a ⊕ b ⊕ x ⊕ y` collapses to `x` in every packet row (`P₀: x ⊕ c ⊕ e = 5B`, `P₁: x ⊕ e ⊕ f = 1A`, `P₂: x ⊕ c ⊕ f = 06`). XORing `P₀ ⊕ P₁ ⊕ P₂` cancels `c, e, f` in pairs, yielding binary pivot **`x = 5B ⊕ 1A ⊕ 06 = 47`**, plus `e = c ⊕ 1C`, `f = c ⊕ 41`, `d = c ⊕ 47` in terms of two free variables `(c, y)`.
2. **Encoder `2 × 2` Matrix-Pencil Solve:** Substituting `e` and `f` into `H₀, H₁` produces `(1 ⊕ θ)c ⊕ y = 1C` and `c ⊕ θy = 41`. Shifting the first row by `θ` (`θ·1C = 38`) and XORing into the second eliminates `θy`:
   - `(1 ⊕ θ ⊕ θ²)c = 41 ⊕ 38 = 79` → **`c = 13`** (since `13 ⊕ 26 ⊕ 4C = 79`), and **`y = 1C ⊕ 13 ⊕ 26 = 29`**.
   - Back-substitution fills the table: `a = 47, b = 6E, c = 13, d = 54, e = 0F, f = 52, x = 47, y = 29`.
3. **Pure-XOR Repair Emission:**
   - **`Y₃`** `= a ⊕ b ⊕ d ⊕ e ⊕ x ⊕ y = x ⊕ d ⊕ e = 47 ⊕ 54 ⊕ 0F =` **`1C`**
   - **`Y₄`** `= a ⊕ b ⊕ d ⊕ f ⊕ x ⊕ y = x ⊕ d ⊕ f = 47 ⊕ 54 ⊕ 52 =` **`41`**

```mermaid
flowchart LR
    P0["Sent ID 0: 5B"] --> RX["Receiver Pool (IDs 0, 3, 4)"]
    P1["Sent ID 1: 1A"] --> DROP["Dropped by Channel"]
    P2["Sent ID 2: 06"] --> DROP
    P3["Sent Repair ID 3: 1C"] --> RX
    P4["Sent Repair ID 4: 41"] --> RX
    RX --> INACT["Peel a, b; Inactivate c; RREF Fixes x = 47"]
    INACT --> PENC["2x2 Pencil Recovers c = 13, y = 29"]
    PENC --> REC["Reconstruct Missing ID 1 = 1A and ID 2 = 06"]
```

4. **Decoder Recovery from `{ID 0 = 5B, ID 3 = 1C, ID 4 = 41}` (`M₁, M₂` lost!):**
   - After `a = x` and `b = x ⊕ y`, all four remaining rows (`P₀: x ⊕ c ⊕ e = 5B`, `P₃: x ⊕ d ⊕ e = 1C`, `P₄: x ⊕ d ⊕ f = 41`, `C₂: x ⊕ c ⊕ d = 00`) have active degree `≥ 2` — peeling stalls!
   - **Inactivation** defers `c` to the inactive set, unlocking `e = 5B ⊕ x ⊕ c`, `d = 1C ⊕ x ⊕ e = 47 ⊕ c`, and `f = 41 ⊕ x ⊕ d`. Residual row `C₂` (`x ⊕ c ⊕ (47 ⊕ c) = 00`) fixes **`x = 47`**, yielding the identical `2 × 2` heavy pencil (`c = 13, y = 29`), `e = 0F`, `f = 52`, and exact missing originals **`M₁ = x ⊕ e ⊕ f = 1A`** and **`M₂ = x ⊕ c ⊕ f = 06`**!

### 2.2 Byte-Exact Interoperable Production Vector (`test/vectors/wirehair_v3_reference_vectors.json`)

For the smallest production geometry (`profile = "WHV3K002"`, `message_bytes = 14`, `S = 7 B`, `K = 2`, `seed = 0`), `wh3_get_pc_params(2)` configures `s = 26, h = 32, N = 60, p = 20, a = 40` over a single unpadded `7`-byte `GF(2⁵⁶)` `S-TAIL` lane (reduction mask `0x95`):
- **Original `ID 0`:** `29 AC 2F B2 35 B8 3B` · **Original `ID 1`:** `BE 41 C4 47 CA 4D D0`
- **Repair `ID 2`:** `99 9F 94 AE 65 E6 D6` · **Repair `ID 3`:** `3C AE 04 ED DD 47 11` (dropping both originals and feeding `ID 2` + `ID 3` recovers all `14 B` at `0` overhead!).
- **Hand-verifiable `θ`-linearity check:** Multiplying every input lane by `θ` shifts the `56`-bit little-endian repair `ID 2` left by 1 bit (`32 3F 29 5D CB CC AD`) and XORs `0x95` into byte 0 because the top bit of `0xD6` was `1`, producing `A7 3F 29 5D CB CC AD` (`wh3_tail_xtime`).

---

## 3. Complete Code Regime Dispatch Trees

### 3.1 Algebraic, Certified-Seed & Index-Width Dispatch (`K = 2 .. 262,144`)

```mermaid
flowchart TD
    DESC["Descriptor: (profile = WHV3K002, K in 2..262,144, S in 7 B..64 MiB, seed)"] --> SEED["Seed Involution: eff_seed = seed XOR wh3_default_seed_offset(K) (980 B Table, 486 Nonzero Entries)"]
    SEED --> IDX{"K <= 58,368 and N <= 65,533 and K + s + E <= 65,533?"}
    IDX -->|"Yes"| PC16["WirehairV3Regime_Pc16: uint16_t Column Indices (2 B/edge)"]
    IDX -->|"No (K in 58,369..262,144)"| PC32["WirehairV3Regime_Pc32: uint32_t Indices (16/17-Bit Packed piv4 Tape Through K <= 60,000)"]

    PC16 --> DW{"Plan-Backed Encoder & K <= 32?"}
    DW -->|"Yes (MT, K < 12, S < 1 KiB, or prefix < K)"| DIRW["Direct-Form W Mode: Precomputed N x K GF(2^64) Matrix (Skip d_table_64)"]
    DW -->|"No"| BANDS{"Select 11-Band Parameter Schedule wh3_get_pc_params(K)"}
    DIRW --> BANDS

    BANDS -->|"K in 2..256 (A0, A1a, A1b)"| B1["h = 32, Tap w = 6 (20b Draws), F64 SWAR RREF (Full MDS at seed=0 for K <= 27)"]
    BANDS -->|"K in 257..512 (B-lo)"| B2["h = 48, Tap w = 6 (20b Draws), F128 2-Word SWAR RREF"]
    BANDS -->|"K in 513..1,024 (B-hi-lo)"| B3["h = 32, Tap w = 6 (20b Draws), F128 2-Word SWAR RREF"]
    BANDS -->|"K in 1,025..2,048 (B-hi-hi)"| B4["h = 32, Tap w = 5 (24b Draws), F192 3-Word SWAR RREF"]
    BANDS -->|"K in 2,049..58,368 (C, D-lo, D-hi)"| B5["h = 48, Tap w = 5 (24b Draws), Slabbed F_slab + 8-Bit M4RI RREF"]
    PC32 --> B6["Band E (K in 58,369..262,144): h = 48, Tap w = 5 (24b Draws), Slabbed F_slab + 8-Bit M4RI RREF"]
```

### Eleven-Band Master Schedule (`wh3_get_pc_params` in `codec/v3/wh3_prf.cpp`) & Certified `seed = 0` Prefix Coverage

| Band | `K` Range | Index | Heavy `h` | Tap `w` (`t₀/t₁` Active/Hub Split) | Sparse `s` | Hubs `p` | Axis `m` (`3m` bkts) | `seed = 0` Prefix `K..K+L-1` Zero-Overhead Loss Guarantee |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :--- |
| **`A0`** | `2 .. 16` | `u16` | `32` | `6` (`(4,2)/(5,1)/(6,0)`) | `26 .. 38` | `20 .. 24` | `21` (`63`) | **Full MDS (`100%` of all `L ≤ K` loss masks)** |
| **`A1a-lo`** | `17 .. 63` | `u16` | `32` | `6` (`(4,2)/(5,1)/(6,0)`) | `38 .. 32` | `24` | `21` (`63`) | **Full MDS (`K ≤ 27`)**; up to `8` (`≤ 38`), `7` (`≤ 46`), `6` (`≤ 63`) |
| **`A1a-hi`** | `64 .. 128` | `u16` | `32` | `6` (`(4,2)/(5,1)/(6,0)`) | `32` | `24 .. 32` | `21` (`63`) | `100%` of `L ≤ 6` (`K = 64`) and `L ≤ 5` (`K = 65..128`) |
| **`A1b`** | `129 .. 256` | `u16` | `32` | `6` (`(2,4)/(3,3)/(6,0)`) | `36 .. 40` | `48` | `29` (`87`) | `100%` of `L ≤ 4` losses |
| **`B-lo`** | `257 .. 512` | `u16` | `48` | `6` (`(2,4)/(3,3)/(6,0)`) | `36 .. 48` | `60 .. 88` | `31` (`93`) | `100%` of `L ≤ 5` losses |
| **`B-hi-lo`** | `513 .. 1,024` | `u16` | `32` | `6` (`(2,4)/(3,3)/(6,0)`) | `64 .. 72` | `80 .. 88` | `31` (`93`) | `100%` of `L ≤ 3` losses |
| **`B-hi-hi`** | `1,025 .. 2,048` | `u16` | `32` | `5` (`(2,3)/(3,2)/(5,0)`) | `72 .. 168` | `128 .. 176` | `31` (`93`) | `100%` of `L ≤ 2` losses |
| **`C`** | `2,049 .. 4,096` | `u16` | `48` | `5` (`(2,3)/(3,2)/(5,0)`) | `192 .. 392` | `180 .. 224` | `47` (`141`) | `100%` of `L ≤ 3` losses |
| **`D-lo`** | `4,097 .. 16,384` | `u16` | `48` | `5` (`(2,3)/(3,2)/(5,0)`) | `408 .. 1,664` | `192 .. 256` | `47 / 55` | `100%` of `L ≤ 3` (`K ≤ 8,192`) and `L ≤ 2` (`> 8,192`) |
| **`D-hi`** | `16,385 .. 58,368` | `u16` | `48` | `5` (`(2,3)/(3,2)/(5,0)`) | `1,696 .. 5,952` | `256` | `80 / 87` | `100%` of `L ≤ 2` losses |
| **`E`** | `58,369 .. 262,144` | `u32` | `48` | `5` (`(2,3)/(3,2)/(5,0)`) | `5,952 .. 26,624` | `256 / 320` | `87` (`261`) | `100%` of `L ≤ 2` losses |

> [!NOTE]
> **Why `h = 48` above `K = 2,048`:** Each entry of `A_f ⊕ X·B_f` is linear in `X`, so `det(A_h ⊕ X·B_h)` has degree `≤ h < 64` in `GF(2)[X]` without wrapping modulo `X⁶⁴ + X⁴ + X³ + X + 1`. Across `C(K, 2)` 2-loss pairs, birthday collisions scale as `C(K, 2) · 2⁻ʰ`: stepping `h` from `32` to `48` eliminates all 2-loss birthday collisions across `K = 2,049..262,144` while holding `1T` zero-copy decoder RAM at `1.082×–1.095×`.

### 3.2 Unpadded Packet Lane Split (`S = 7 B .. 64 MiB`) & Decoder L3 Memory Regimes

When `S mod 8 != 0`, `wh3_split_sparse_lanes` (`wh3_internal.hpp:233`) avoids wire padding by holding back `7 B` (if `S mod 8 == 7`) or `8 + (S mod 8) ∈ {9..14} B` (if `S mod 8 ∈ {1..6}`) into a single **`Wh3U128` `S-TAIL` element** over `GF(2^δ)` (`δ = 8t ∈ {56, 72, 80, 88, 96, 104, 112}`, Rabin-irreducible low masks `0x95, 0x5F, 0xAF, 0x3F, 0x6F, 0x1B, 0x39`). Because every Krylov companion polynomial has degree `L_i ≤ h ≤ 48 < 56 ≤ δ`, `p_i(θ_δ) != 0` unconditionally — so the tail reuses the **identical compiled binary schedule**!

```mermaid
flowchart TD
    PKT["Nominal Packet Length S (7 B .. 64 MiB)"] --> SPLIT["wh3_split_sparse_lanes: Main 64 B Strips (8 x GF(2^64)) + Partial 8 B Strip + Optional S-TAIL"]
    SPLIT --> TAILQ{"S mod 8 != 0? (t in 7, 9..14 B)"}
    TAILQ -->|"Yes"| STAIL["S-TAIL Solver: Pure-Binary Wh3U128 GF(2^56..2^112) Krylov (0 Wire Padding)"]
    TAILQ -->|"No"| MEMQ{"Select Main-Strip Decoder Schedule by (K, S, K*S, ISA)"}
    SPLIT --> MEMQ

    MEMQ -->|"Small K (<= 256) & Eligible Strip Count"| COMP["Composed RHS / Adaptive Output Projection (Skip Pass-1 or Pass-2 Peel)"]
    MEMQ -->|"K < 4,096 (>= 64 Strips, In-Place W)"| GRP["Grouped Multi-Strip Solve: 8-Strip (K <= 512) or 4-Strip pivot_four (K <= 4,096)"]
    MEMQ -->|"K >= 4,096 & (S <= 2,048 B or K*S < 8 MiB)"| INL3["Zero-Alloc In-L3 Backward-Unpeel + Forward-Repeel (+0 B Workspace)"]
    MEMQ -->|"K >= 4,096, S > 2,048 B, K*S >= 8 MiB (7 Wide-Vector ISAs)"| SLAB["3-Subphase Monotonic Multi-Strip L3 Slab (G in 2, 4, 8, 16 Strips)"]

    COMP --> DONE["Disjoint Strip / Tail Outputs Written to Missing Systematic Buffers"]
    GRP --> DONE
    INL3 --> DONE
    SLAB --> DONE
    STAIL --> DONE
```

### 3.3 Per-TU Runtime ISA & Parallel Worker Dispatch (`10` Backends, `1 .. 63` Workers)

```mermaid
flowchart TD
    SEL["select_wh3_kernels(isa_override) + effective_strip_workers(K, L, max_workers)"] --> OVR{"isa_override Mode?"}
    OVR -->|"Explicit Backend"| CHK["Verify Compiled & OS/CPU Supported (Else WirehairV3_UnsupportedIsa)"]
    OVR -->|"Auto + Bound Plan"| INH["Inherit Plan Wh3KernelTable Pointer"]
    OVR -->|"Auto Standalone"| ARCH{"Probe Host Architecture & OS Vector State"}

    ARCH -->|"x86-64"| X86["AVX512_GFNI -> AVX512 -> AVX2_GFNI -> AVX2 -> SSSE3 -> Scalar"]
    ARCH -->|"ARM64"| ARM["NEON_SHA3 (PMULL+EOR3) -> NEON_PMULL -> NEON (ARMv8.0-A +nocrypto) -> Scalar"]
    ARCH -->|"WebAssembly"| WASM["WASM_SIMD128 -> Scalar"]

    CHK --> KT["Immutable .rodata Wh3KernelTable (17 Function Pointers, 0 .init_array)"]
    INH --> KT
    X86 --> KT
    ARM --> KT
    WASM --> KT
    KT --> PAR["1T Inline or WirehairV3Exec::parallel_for (1..63 Workers, Batch-Balanced, Multi-CCD Strided at K >= 16,384)"]
```

---

## 4. Shared Symbolic Compiler & `GF(2⁶⁴)` Krylov Matrix-Pencil Engine

Both encoder preparation (`G_sys`, IDs `0..K-1`) and decoder recovery (`G_rx`, `M_rx ≥ K` committed IDs) invoke `compile_pc_system` (`codec/v3/wh3_pencil_solver.cpp`). All graph work is **100% payload-independent**.

### 4.0 Sketch of the Matrix Structure (Sizes, Layout & Density)

> **Density legend:** `·` ultra-sparse (`0.007%–0.1%`, 2–5 ones/row) · `:` sparse (`0.5%–5%`) · `▓` dense binary (`~50%` over `GF(2)`) · `█` dense pencil (`~50%` over `GF(2) + θ·GF(2)`)

```text
1. ORIGINAL SYSTEM MATRIX  —  (M_rx + S_LDPC + h) rows  ×  N columns    (N = K + S_LDPC + h)
   Columns:  a = N - p active columns (~95%–99.6% of N)   |   p permanent hubs (~0.4%–5% of N)

                            <----------- a = N - p -----------> <-- p -->
                            (95%..99.6% of columns)            (0.4%..5%)
                          +------------------------------------+---------+   +-------+   +------+
  G_rx  (M_rx >= K rows)  |  ·    ·         ·                  |  :   :  |   |  D_0  |   | Y_rx |
  ~90% of all rows        |     ·      ·             ·         | :  :    |   |  ...  |   | (or  |
  Exact w=5 or 6 ones/row |  ·             ·    ·              |   :   : |   |       |   |  M)  |
  (pure 0/1 over GF(2))   |        ·    ·         ·            | :   :   |   |       |   |      |
                          +------------------------------------+---------+   |       |   +------+
  H_LDPC  (S_LDPC rows)   |  :   ·    :       ·    :      ·    |  : :  : | x |  D_j  | = |  0   |
  ~9% of all rows         |    ·   :     :  ·    :    ·  :     | :   : : |   |  ...  |   |      |
  (pure 0/1 over GF(2))   +====================================+=========+   |       |   +------+
  A_heavy + θ*B_heavy     |██████████████████████████████████████████████|   | D_N-1 |   |  0   |
  h = 32 or 48 rows ONLY  +------------------------------------+---------+   +-------+   +------+
  (1.06% @ K=4K, 0.07% @ K=64K)  Factored in RAM via 3m <= 261 buckets (3 XOR taps/col, <= 16.5 KiB!)

2. PERMUTED BLOCK FORM (After Sparse Peeling + DSU Inactivation)
   Columns:  P_0 peeled pivots (~95%–99% of N)            |   U inactive set u = p + u_dsu (~1%–5%)

                            <--------- P_0 (~95%..99%) --------> <-- u -->
                          +------------------------------------+---------+   +-------+   +-------+
  Peeled rows (P_0 rows)  | \                                  |  :    : |   |       |   |       |
  L_PP: unit lower-tri    | ·\     (upper triangle = 0)        | :  :    |   |  D_P  |   | Y_piv |
  (1..4 ones below diag,  |  · \                               |   :  :  |   | (P_0) |   |       |
   0.004%..0.07% dense!)  | ·  · \  L_PP                       | :    :  |   |       |   |       |
                          |   ·  · \        F_PU (sparse XOR)  |  : :    |   +-------+   +-------+
                          +------------------------------------+---------+ x |       | = |       |
  Residual binary         |                                    |▓▓▓▓▓▓▓▓▓|   |  D_U  |   |       |
  H_res (q x u rows)      |         0  (eliminated by L_PP)    |▓▓ H_res |   |  (u)  |   | Y_res |
  q = M_rx + S_LDPC - P_0 |                                    |▓▓▓▓▓▓▓▓▓|   |       |   |       |
                          +====================================+=========+   +-------+   +-------+
  Heavy pencil (h rows)   |  0  (eliminated via O(N) reverse   |  |██████|               | rhs_h |
  h = 32 or 48 rows       |      heavy-tag sweep over L_PP)    |0 |A+θB  |               |  (h)  |
                          +------------------------------------+--+------+               +-------+
                                                                r   f<=h
                                                              (piv)(free)

3. WHAT EACH SOLVER STAGE ACTUALLY TOUCHES
   [A] Binary RREF (SWAR / 8-bit M4RI over GF(2)) on H_res (q × u):
       Splits u inactive columns D_U into r dependent pivots (D_piv) + f = u - r <= h free columns (D_free).
       Produces compact 8x8 bit-panels Q_top (r × q), Q_bot ((q-r) × q), and U_p (r × f).
   [B] Cyclic Krylov over GF(2^64) on the tiny h × f pencil (A_f + θ*B_f) * D_free = rhs_h:
       At K = 65,536 this dense GF(2^64) core is ONLY 48 × 48 = 0.000044% of the full matrix!
       Solves in mean E[c] = 2.00 scalar GF(2^64) multiplies per 64 B strip.
   [C] Pure-XOR Back-Substitution (0 field multiplies):
       D_free -> D_piv = U_p*D_free + Q_top*Y_res -> D_U, then replay L_PP forward in L3 cache -> D_P.
```

#### Exact Submatrix Dimensions, Sparsity/Density & In-Memory Layout (`K = 256`, `4,096`, `65,536`)

| Submatrix | Symbolic Size (`rows × cols`) | `K = 256` (`N = 328`) | `K = 4,096` (`N = 4,536`) | `K = 65,536` (`N = 72,240`) | Nonzeros / Row & Density | Field & Physical Storage Layout |
| :--- | :---: | :---: | :---: | :---: | :--- | :--- |
| **Packet rows `G_rx`** | `M_rx × N` (`~90%` rows) | `256 × 328` | `4,096 × 4,536` | `65,536 × 72,240` | Exact `w = 6` (`K ≤ 1,024`) or `5` (`K ≥ 1,025`) → **`1.83%` → `0.11%` → `0.0069%`** | `GF(2)` — Flat CSR (`5–6` col IDs/row, `u16` / `u32`), zero dense matrix |
| **Hub strip inside `G_rx`** | `M_rx × p` (`p = 48 / 224 / 256`) | `256 × 48` (`14.6%` cols) | `4,096 × 224` (`4.9%` cols) | `65,536 × 256` (`0.35%` cols) | `0–4` hub taps/row (avg `~2.1`) → **`~5.5%` → `~0.9%` → `~0.8%`** | `GF(2)` — Stored inline in same CSR row (`col ≥ N - p`) |
| **Precode `H_LDPC`** | `S_LDPC × N` (`~9%` rows) | `40 × 328` | `392 × 4,536` | `6,656 × 72,240` | Mean col wt `4.5` (`K=256`) / `~2.35` (`K≥4K`) → `~25–37` ones/row (**`11.3%` → `0.60%` → `0.035%`**) | `GF(2)` — Column-sampled CSR (pure XOR check rows) |
| **Heavy `A_heavy ⊕ θ·B_heavy`** | `h × N` (`h = 32 / 48`) | `32 × 328` (`9.8%` rows) | `48 × 4,536` (`1.06%` rows) | `48 × 72,240` (`0.066%` rows) | **`~50%` dense** in both `A` and `B` (**never** materialized as `h × N`!) | `GF(2⁶⁴)` — Factored as `3m` buckets (`87 / 141 / 261` rows, `3` XOR taps/col, `≤ 16.5 KiB` L1D) + `2h × 3m` `8×8` bit-panel |
| **Peeled triangle `L_PP`** | `P₀ × P₀` (`~95%–99%` of `N`) | `~276 × 276` | `~4,295 × 4,295` | `~71,500 × 71,500` | `1` on diag + `1–4` below diag → **`~1.1%` → `~0.07%` → `~0.004%`** | `GF(2)` — Packed `piv4`/`piv5` sequential tape (`u16` / `16–17b` packed) |
| **Inactive couplings `F_PU`** | `P₀ × u` (`u = p + u_dsu`) | `~276 × 52` | `~4,295 × 241` | `~71,500 × 740` | `~2–4` nonzeros/row → **`~5.8%` → `~1.0%` → `~0.35%`** | `GF(2)` — Stored in same `piv4`/`piv5` tape; propagated via sequential `F_slab` (`1..8` `u64` words) |
| **Residual core `H_res`** | `q × u` (`q = M_rx+S_LDPC-P₀`) | `~20 × 52` (`0.96%` area) | `~193 × 241` (`0.23%` area) | `~692 × 740` (`0.010%` area) | **`~35%–50%` dense** after `L_PP` elimination | `GF(2)` — Dense bitset rows (`F64`/`F128`/`F192` SWAR or `8`-bit `M4RI` Gray-code RREF) → `8×8` `Q_top`/`Q_bot`/`U_p` panels |
| **Reduced pencil `A_f ⊕ θ·B_f`** | `h × f` (`f = u - r ≤ h`) | **`32 × 32`** (`0.95%` area) | **`48 × 48`** (`0.011%` area) | **`48 × 48`** (`0.000044%` area!) | **`~50%` dense** binary pencil (`a_ij ⊕ θ·b_ij`) | `GF(2⁶⁴)` — Deflated `ker(B_f)` + cyclic Krylov companion chains (`8×8` `L_core`/`W_core` + `c ≈ 2` `GF(2⁶⁴)` inverses) |

*(Typical `P₀`, `u`, and `q` values above are shown for exact-`K` `M_rx = K` recovery; `u` is bounded above by `default_ucap = 112 / 272 / 1,088` across the three sizes, and extra repair packets `M_rx > K` simply add rows to `q` while keeping `f ≤ h`.)*

### 4.1 Graph Generation, XOR-Index Peeling, DSU Inactivation & Binary RREF

```mermaid
flowchart TD
    IDS["Packet IDs (K Systematic or M_rx Received) + Wh3PrfKeys"] --> GEN["SipHash-2-4 Lemire+Floyd Supports + Column-Sampled LDPC CSR + 3D (x,y,z) Bucket Coords"]
    GEN --> CSR["Build Column-to-Row CSR + rs_hot Packed (active_deg, col_xor) + Inactivate p Hubs"]
    CSR --> Q1{"Degree-1 Row Available?"}
    Q1 -->|"Yes (Packet FIFO / Precode LIFO)"| PIV["Extract Unique Pivot col = rs_hot.col_xor in O(1) & Update Neighbors (peel_kill_col)"]
    PIV --> Q1
    Q1 -->|"No (Peeling Stalled)"| DSU{"Active Rows Remain?"}
    DSU -->|"Yes"| INACT["Inactivate 64-Bucket DSU Degree-2 Component Rep (or Min-Degree Row) -> Unlock New Pivots"]
    INACT --> Q1
    DSU -->|"No (p0 Pivots, u <= ucap Inactive)"| RREF{"Reduce Residual Binary [H_res | I_q] by max(u, q)"}

    RREF -->|"max(u, q) in 1..192"| SWAR["Wordwise Register RREF: F64 (<= 64), F128 (<= 128), or Aligned F192 (<= 192)"]
    RREF -->|"max(u, q) >= 193"| M4RI["1/2/4/8-Word Sequential F_slab Propagation + 8-Bit M4RI Gray-Code RREF (Up to 256 Combos)"]
    SWAR --> RANK["Rank r -> Free Count f = u - r, Surplus Binary Checks q_chk = q - r"]
    M4RI --> RANK
    RANK --> GUARD{"f <= h (32 or 48)?"}
    GUARD -->|"No"| MORE["Abort Compile (Decoder NeedMore / Encoder BadSeed)"]
    GUARD -->|"Yes"| PAN["Pack 8x8 Binary Bit-Panels (Q_top, Q_bot, Y) & Advance to Heavy Pencil"]
```

- **The `col_xor` trick (`rs_hot`):** Each row stores `(active_deg, c₀ ⊕ c₁ ⊕ ...)`. Removing column `c` decrements `active_deg` and executes `col_xor ^= c`; the instant `active_deg == 1`, `col_xor` *is* the surviving pivot index with zero adjacency scanning.
- **3D Generalized Feistel heavy coordinates (`wh3_prf.cpp`):** Each column `j ∈ [0, N)` maps to a collision-free triple `(x_j, y_j, z_j) ∈ {0..m-1}³` (via a `1,160 B` bitmap for `K ≤ 128`, open-addressed hash for `K ∈ [129, 132]`, `5`-round modular Feistel shear for `200 < N ≤ 8,192`, or `3`-round Feistel shear for `N > 8,192`). On payload strips, `3·p₀` pure-XOR scatters into `3m ≤ 261` buckets (`≤ 16.5 KiB` in L1D) plus one `2h × 3m` `8×8` panel multiply replace `O(h·N)` dense row scans!

### 4.2 Reverse Heavy-Tag Sweep, `ker(B_f)` Deflation & Cyclic Krylov Companion Chains

```mermaid
flowchart TD
    TAGS["3m Bucket Wh3Tag96 Masks (48-Bit A, 48-Bit B)"] --> REV["reverse_tag_prop_96: Walk Peeled Triangle Backward in O(N) Scalar Bit Ops"]
    REV --> SUB["Substitute Binary Pivot Expressions -> Reduced h x f Binary Pencil (A_f + theta*B_f) * D_free = rhs_h"]
    SUB --> KER{"Nonzero Binary v in ker(B_f)?"}
    KER -->|"Yes, and A_f * v == 0"| SING["Pencil Singular -> Return NeedMore / BadSeed"]
    KER -->|"Yes, and A_f * v != 0"| DEF["Record Pure-Binary Deflation Pivot (Eliminate 1 Row & Column)"]
    DEF --> KER
    KER -->|"No (B_core Full Column Rank m_c)"| TMAT["Binary Left-Inverse L_inv * B_core = I -> Transition Matrix T = L_inv * A_core"]
    TMAT --> SIFT["Sift T into c Upper-Triangular Krylov Companion Chains (v, Tv, T^2v, ..., Mean E[c] = 2.00)"]
    SIFT --> EGCD["Extended Binary Poly GCD + Montgomery Batch Inverse -> p_i(theta)^-1 in GF(2^64)"]
    EGCD --> GFNI["Pack Wh3PencilSchedule + 8x8 L_core / W_core / chain_mul_gfni Panels + Remapped Pivot Tape"]
```

- **Why `8×8` bit-panels + Krylov chains fly on every CPU:** An `8×8` binary matrix fits in one `uint64_t` (`VGF2P8AFFINEQB` on `AVX512_GFNI`/`AVX2_GFNI`, or two `4`-bit nibble-LUT vector shuffles `VPSHUFB`/`VQTBL1Q_U8` on non-GFNI SIMD). Inside the `h × f` pencil, each Krylov chain of length `L_i` executes `L_i - 1` 1-bit `θ`-shifts, **1 general `GF(2⁶⁴)` scalar multiply** by `p_i(θ)⁻¹`, and `L_i - 1` back-shifts (`≤ 94` core shifts total).

---

## 5. Encoding Pipeline Across All Regimes

```mermaid
flowchart TD
    IN["Encoder Input: Descriptor + Message M (Consumed Synchronously at Init)"] --> MODE{"Standalone or Plan-Backed?"}
    MODE -->|"Create Reusable Plan"| PCOMP["wirehair_v3_plan_init: Compile G_sys + Cache prefix_supp (Optional N x K Direct-W When K <= 32)"]
    PCOMP --> BIND["PROT_READ Wh3EncoderPlanBase -> wirehair_v3_encoder_init_with_plan()"]
    MODE -->|"Standalone Encoder"| SCOMP["wirehair_v3_encoder_init: Compile G_sys in Arena + Solve d_table_64 & Optional d_tail"]

    BIND --> UDW{"use_direct_w Active? (K <= 32 & (MT, K < 12, S < 1 KiB, or prefix < K))"}
    UDW -->|"Yes"| SNAP["Snapshot M into owned_msg (+ Solve d_tail if S mod 8 != 0; Skip d_table_64)"]
    UDW -->|"No"| STBL["Solve Main Strips -> Strip-Major d_table_64[L][N][64 B] (+ d_tail)"]

    SCOMP --> EMIT{"Emit Single Packet or Strided Repair Batch"}
    SNAP --> EMIT
    STBL --> EMIT
    EMIT -->|"Direct-W: id < K"| DWSYS["memcpy Exact Bytes from owned_msg"]
    EMIT -->|"Direct-W: id >= K"| DWREP["emit_four_dense (4-Output GF(2^64) SIMD MAC) or Compact Unit/Mul Row"]
    EMIT -->|"Table Mode: Any id (K-1 Truncated to S_final)"| TSUPP["Lookup Cached sys_supp / prefix_supp / RepairSuppPrefixHdr or Batch-Sample 5/6 Taps"]
    TSUPP --> TKERN["wh3_multi_stripes.hpp: Zero-GFNI 5/6-Tap SIMD XOR (L1D Prefetch Gate ds > 12 KiB, L2/L3 Tile, NT Stream + Task sfence)"]
```

- **Caller frees `message` immediately after `init`:** In `Direct-W` mode (`K ≤ 32`), `init` snapshots `M` into `owned_msg`. In general Table mode, `init` solves `d_table_64` (`+ d_tail`) immediately and reconstructs *both* systematic packets (`id < K`, using cached `sys_supp` through `K ≤ 1,024`) and repairs (`id ≥ K`) by XORing `5` or `6` intermediate rows!
- **Shared zero-GFNI multi-stripe emitters (`codec/v3/kernels/wh3_multi_stripes.hpp`):** Repair emission needs zero field multiplications. `wh3_emit_multi_stripes_t` unifies `Deg ∈ {5, 6}` bulk XOR emission across `AVX512_GFNI`, `AVX512`, `AVX2_GFNI`, `AVX2`, and `NEON`/`PMULL`/`SHA3`, suppressing `_mm_prefetch` when a stripe fits in L1D (`ds ≤ 12,288 B`, `K ≤ 128`), gating parallel `deg == 6` multi-stripe dispatch on `p_cnt ≥ 8`, and engaging `_mm512_stream_si512` / `_mm256_stream_si256` non-temporal stores (with per-worker task `sfence`) on `64 B`-aligned bulk outputs (`batch ≥ 4 MiB` at `S ≤ 4 KiB`, or `S ≥ 32 KiB`).

---

## 6. Decoding Pipeline, Transactional FSM & Large-`K` L3 Engines

### 6.1 Zero-Copy Receive Pool & Transactional State Machine

The decoder pool manages `K + E` packet buffers (`E = max_extra_repairs`, default `16`, max `1,024`). The first `K` buffers double as the contiguous `output_blocks` array (`internal` or caller `external_output_buf`). Callers either push buffers (`wirehair_v3_decoder_push_packet`) or receive datagrams **zero-copy** directly into decoder memory (`reserve_slot` → socket `recv` → `commit_slot` / `abort_slot`), tracked by a `2`-bit state (`0 = Free`, `1 = Reserved`, `2 = Occupied`, `3 = Displaced Systematic`) and an open-addressed repair dedup hash.

```mermaid
stateDiagram-v2
    [*] --> Collecting
    state "Collecting Packets (rx_count < K)" as Collecting
    state "Ready (rx_count >= K)" as Ready
    state "Stage 1: Symbolic Compile (WH3_PH_SOLVE_COMP)" as Compile
    state "Stage 2: Read-Only Prevalidate (WH3_PH_SOLVE_PREVAL)" as Prevalidate
    state "Stage 3: Relocate & Strip Execute (WH3_PH_SOLVE_EXEC)" as Execute
    state "Decoded (Contiguous Message Ready)" as Decoded
    state "CorruptPayload Latched" as Corrupt

    Collecting --> Collecting : Unique packet < K or matching duplicate returns NeedMore (conflicting duplicate -> DuplicateConflict)
    Collecting --> Decoded : All K systematic originals arrive -> finalize_l0_systematic_complete() (0 solver work)
    Collecting --> Ready : K unique packets committed
    Ready --> Decoded : Final missing systematic original arrives before solve
    Ready --> Compile : push_packet auto-trigger or explicit wirehair_v3_decoder_try_decode()
    Compile --> Collecting : f > h, u > ucap, or singular pencil -> WirehairV3_NeedMore (0 buffer mutations)
    Compile --> Prevalidate : Surplus checks (q_chk > 0 or f < h) or held systematic reservations
    Compile --> Execute : Exact square solve with 0 held systematic reservations
    Prevalidate --> Corrupt : Surplus binary or heavy check mismatch -> WirehairV3_CorruptPayload (buffers untouched)
    Prevalidate --> Execute : Read-only strip + S-TAIL checks pass -> settle physical relocations
    Execute --> Decoded : All 64 B strips + S-TAIL solved -> WirehairV3_Success
    Decoded --> Decoded : message_view() / recover() / check_decoded_repair() on late packets
```

### 6.2 Four Payload Strip Execution Regimes (Small-`K` Panels to `262,144`-Block L3 Slabs)

At large `K` (`4,096 .. 262,144`), naively dereferencing `K` scattered packet pointers `inputs[O[step]] + strip_off` on every `64 B` strip touches `K` random `4 KiB` pages per strip — thrashing the CPU's ~`1,536`-entry Second-Level TLB (`STLB`, ~`6 MiB` reach) twice per strip. Wirehair V3 routes across four specialized strip engines:

```mermaid
flowchart TD
    START["Stage 3 Strip Execution: CompiledSystemT + Missing-Support Cache (Flat / Packed13 / Packed14 / Packed19)"] --> ROUTE{"Select Strip Engine by (K, S, K*S, Missing Count, ISA)"}

    subgraph FAST["Regime A: Small-K Composed Panels & Adaptive Output Projection"]
        ROUTE -->|"Composed RHS (K <= 64..256) or <= min(2h, 96) Missing"| CPROJ["composed_W/Z_panels Bypass Pass-1 Peel; Wh3OutputProjPlan Projects Inactive Cols Directly to Missing Outputs"]
    end

    subgraph GROUP["Regime B: Small / Medium K < 4,096 Grouped Multi-Strip"]
        ROUTE -->|"K < 4,096 (>= 64 Strips, In-Place W)"| G48["8-Strip Group (K <= 512) or 4-Strip pivot_four (K <= 4,096, +12 Input Prefetch)"]
        G48 --> GSOLVE["Shared Pivot Decode -> Per-Strip 8x8 Panels + Krylov Solve -> Pass-2 Grouped Repeel"]
    end

    subgraph UNPEEL["Regime C: Large K >= 4,096, S <= 2,048 B or K*S < 8 MiB (+0 B Extra RAM)"]
        ROUTE -->|"Compact Packet / Strict 1.09x RAM Gate"| P1["Pass 1: Forward Peel 1 Strip into L3-Resident d_stripe[0..p0-1]"]
        P1 --> PKRY["8x8 Panels + Krylov Companion Solve for D_free + Y_panels Expansion for D_piv"]
        PKRY --> PBACK["In-L3 Backward-Unpeel: Walk piv4 Tape Backward While d_stripe[p0..N-1] == 0 -> Restores b = L*y in L3"]
        PBACK --> PFWD["Write (D_piv, D_free) into d_stripe[p0..N-1] & Forward-Repeel Purely in L3 (0 DRAM input_ptrs Re-Reads)"]
    end

    subgraph SLAB["Regime D: Large K >= 4,096, S > 2,048 B, K*S >= 8 MiB on 7 Wide-Vector ISAs"]
        ROUTE -->|"STLB-Bound Large Message (G in 2, 4, 8, 16 Strips)"| SA["Subphase A (GatherCtx): Monotonic Physical-Buffer Sweep (256-Buffer 2-Pass STLB Cap) -> L3 slab_base[0..G-1][0..N-1]"]
        SA --> SB["Subphase B (solve_wave_worker): Parallel In-L3 Solve (Pass 1 -> Krylov -> Backward-Unpeel -> Repeel, 0 DRAM Ptr Reads)"]
        SB --> SC["Subphase C (ScatterCtx): Monotonic Destination Sweep Writing Missing Originals (Aligned NT Stream + Task Fence)"]
    end
```

> [!TIP]
> **Algebraic trick behind Zero-Alloc In-L3 Backward-Unpeel (`wh3_strip64_unpeel.hpp` & `wh3_avx512_common.hpp`):**
> After Pass 1, `d_stripe[0 .. p₀-1]` holds `y = L⁻¹ · b` while `d_stripe[p₀ .. N-1]` is still zero. Walking the `piv4` tape **backward** (`step = p₀ - 1 → 0`) XORs each step's `4` child columns back into `d_stripe[step]`, computing `L · y = b` in place inside L3 (`+0 B` arena RAM) so Pass 2 never re-reads scattered `inputs[]` from DRAM!

---

## 7. Lifespan-Multiplexed Zero-Alloc Arena & Source File Map

Every handle (`WirehairV3EncoderPlan`, `WirehairV3Encoder`, `WirehairV3Decoder`) executes strictly inside one caller-owned `64 B`-aligned arena (`hot_alloc == 0`, `-fno-exceptions -fno-rtti -fno-lto`, worker stack frames `≤ 8,992 B < 12,288 B`). `Wh3LayoutPlanner` (`wh3_internal.hpp:195–227`) tracks five lifetime cursors (`WH3_PH_*`) so non-overlapping solver phases reuse the same physical memory:

```mermaid
flowchart LR
    subgraph ENC["Plan & Encoder Arenas (WH3_PH_ALL)"]
        PA["Plan Arena: CompiledSystemT + prefix_supp + Optional Direct-W"] --> EA["Encoder Arena: d_table_64 (or owned_msg) + d_tail + Worker Scratch"]
    end

    subgraph LIVE["Decoder Always-Live Prefix (WH3_PH_FSM_PERSIST)"]
        H["Wh3DecoderBase + 1b/2b Pool Bitmaps (64 B Aligned)"] --> OB["output_blocks: K x S Bytes (Internal or Caller External Buffer)"]
        OB --> EB["extra_blocks: E x S Bytes + rx_ids / rx_slots"]
    end

    subgraph MUX["Decoder Time-Multiplexed Workspace Tail (Shared Base Offset)"]
        EB --> C1["Compile (WH3_PH_FSM_HASH | SOLVE_COMP): Repair Hash + CSR + DSU + F_slab + M4RI Table"]
        EB --> C2["Prevalidate (WH3_PH_SOLVE_PREVAL): CompactedSystem + Read-Only Strip/Tail Check Scratch"]
        EB --> C3["Execute (WH3_PH_SOLVE_EXEC): Reclaims Hash/rx_ids -> Panels + MissCache + Worker d_stripe / L3 Slab"]
    end
```

- **Compact representations keeping `1T` zero-copy RAM at `1.082×–1.095×` (`S = 1,408 B, E = 32`):**
  1. **Packed `piv4` tapes (`Wh3Piv4Cursor`):** Stores `4` non-pivot neighbors per degree-5 packet pivot in `8 B` (`4 × u16` for `N ≤ 65,536`), `9 B` (`4 × u16` + `4`-bit high-bit side byte for `Pc32` up to `K ≤ 60,000`), or `16 B` (`4 × u32` above `60,000`).
  2. **Bit-packed missing-source caches (`MissCacheView`):** Regenerates missing systematic supports once after compile in `kPacked13` (`8 B`/row for `N ≤ 8,192`), `kPacked14` (`9 B`/row for `N ≤ 16,384`), `kPacked19U32` (`12 B` `PackedEmit5` in `Pc32`), or `kFlatCols`.

### Source File to Subalgorithm Map

| File Path | Key Symbols & Owned Subalgorithms |
| :--- | :--- |
| `include/wirehair/wirehair_v3.h` | Public C99 ABI (`26` `WIREHAIR_3.0` exports), `32 B` `"WHV3"` descriptor, `WirehairV3Exec` parallel contract, zero-copy `reserve_slot`/`commit_slot`/`abort_slot`, `Pc16`/`Pc32` & `10`-ISA enums |
| `include/wirehair/wirehair.hpp` | Header-only C++20 RAII wrappers (`Plan`, `Encoder`, `Decoder`, `View`) over the C99 ABI |
| `codec/v3/wh3_c_api.cpp` | Descriptor validation/serialization, `K + E` zero-copy buffer pool, `lookup_repair_hash`, `finalize_l0_systematic_complete`, transactional `try_decode`, `check_decoded_repair` |
| `codec/v3/wh3_internal.hpp` | `Wh3LayoutPlanner` 5-phase arena planner (`WH3_PH_*`), `Wh3U128` Rabin-irreducible `S-TAIL` arithmetic (`wh3_split_sparse_lanes`, `wh3_tail_mul/inv`), baseline-clean SWAR bit ops |
| `codec/v3/wh3k002_seed_table.hpp` | `980`-byte `.rodata` per-`K` seed-offset involution (`wh3_default_seed_offset`, `486` nonzero entries) certifying `0`-overhead prefix recovery & `0 / 262,143` `seed = 0` `BadSeed` |
| `codec/v3/wh3_prf.cpp` | `11`-band `wh3_get_pc_params`, `SipHash-2-4` key schedule, Lemire+Floyd constant-weight sampler, Lehmer/sparse LDPC CSR builder, 3D Generalized Feistel `(x, y, z)` bucket bijection |
| `codec/v3/wh3_pencil_solver.cpp` | `compile_pc_system` (`run_inactivation_peel`, `F64/F128/F192` SWAR & `8`-bit `M4RI` RREF, `reverse_tag_prop_96`, `compile_pencil_schedule`, Montgomery `GF(2⁶⁴)` batch inverse), Composed `W/Z` panels, `Wh3OutputProjPlan`, 3-subphase Monotonic L3 Slab (`GatherCtx`/`ScatterCtx`), L2/L3 NT batch emitter |
| `codec/v3/wh3_kernels.hpp` | POD-only `Wh3KernelTable` (`17` slots), `Wh3PencilSchedule`, `Wh3PencilGfniPanels`, `Wh3SparseStripPlanT`, `Wh3Piv4Cursor` |
| `codec/v3/kernels/wh3_multi_stripes.hpp` | Unified zero-GFNI `Deg ∈ {5, 6}` multi-stripe SIMD repair emitters (`AVX-512`, `AVX2`, `NEON`) with `ds > 12 KiB` L1D prefetch gate & aligned NT streaming stores |
| `codec/v3/kernels/wh3_strip64_unpeel.hpp` | Shared `Strip64` In-L3 backward-unpeel (`strip64_unpeel_inplace_backward`) for `AVX2`, `AVX2_GFNI`, and `NEON` (`K ≥ 4,096`, `+0 B` RAM) |
| `codec/v3/kernels/wh3_avx512_common.hpp` | Shared `512`-bit `vpternlogq`-fused `AVX-512` backward-unpeel, `pivot_four`, and 3-bucket scatter primitives |
| `codec/v3/kernels/wh3_pivot_four.hpp` | `4`-strip grouped forward peel + backwards-reclaimed 3-bucket scatter (`pivot_four`, `solve_four_strips`) |
| `codec/v3/kernels/wh3_direct_four*.hpp` | Small-`K` (`K ≤ 32`) `4`-output grouped Direct-Form `W` (`emit_four_dense`, `PclmulFour`) `GF(2⁶⁴)` repair emitters |
| `codec/v3/kernels/wh3_kernels_*.cpp` | `10` per-TU ISA-isolated backends (`scalar`, `ssse3`, `avx2`, `avx2_gfni`, `avx512`, `avx512_gfni`, `neon`, `neon_pmull`, `neon_sha3`, `wasm_simd128`) + `select_wh3_kernels` |

### Seven-Function Code-Reading Route

To trace one packet end-to-end through the C++ source in ~20 minutes without reading all 10 SIMD backends:
1. `wirehair_v3_descriptor_init` (`codec/v3/wh3_c_api.cpp`) — message geometry `(K, S, S_final)` and `32 B` `"WHV3"` header validation.
2. `wh3_get_pc_params` (`codec/v3/wh3_prf.cpp`) — continuous `11`-band mapping from `K` to `(s, h, p, m, w, ucap)`.
3. `sample_pc_support_impl` (`codec/v3/wh3_prf.cpp`) — `SipHash-2-4` + Lemire/Floyd conversion of any `32`-bit `packet_id` into `5` or `6` columns.
4. `run_inactivation_peel` (`codec/v3/wh3_pencil_solver.cpp`) — `col_xor` degree-1 peeling + 64-bucket DSU inactivation into `[L | F]`.
5. `compile_pencil_schedule` (`codec/v3/wh3_pencil_solver.cpp`) — binary `ker(B_f)` deflation + cyclic Krylov companion chains over `GF(2⁶⁴)`.
6. `scalar_solve_strip_64_impl` (`codec/v3/kernels/wh3_kernels_scalar.cpp`) — readable reference execution of one `64 B` strip (`Pass 1 → Panels → Krylov → Pass 2`).
7. `wirehair_v3_decoder_try_decode` (`codec/v3/wh3_c_api.cpp`) — transactional `Compile → Prevalidate → Execute` driver over the zero-copy receive pool.
