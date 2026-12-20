# Chapter 4: Unpadded `S-TAIL` Fields, Transactions & Parallelism

> **Navigation:** [Quick Overview](../../math.md) | [Chapter Index](../../math_details.md) | [Prev: Ch. 3](03-binary-pencil-and-krylov.md)

Network datagrams and storage chunks rarely align to 8-byte or 64-byte multiples. Wirehair V3 supports the full descriptor domain $`2 \le K \le 262{,}144`$ source packets and $`7 \le S \le 67{,}108{,}864`$ bytes per packet (with checked storage sizes and arbitrary final block length $`1 \le S_{\mathrm{final}} \le S`$). This chapter proves how `S-TAIL` preserves exact unpadded packet lengths, specifies the transactional decode contract, details the strip-major memory architecture and runtime arena planner, and summarizes all 8 ISA backends.

---

## 4.1 Pure-Binary `S-TAIL` Extension Fields ($`7 \le S \le 67{,}108{,}864`$ Bytes)

Partition any block length $`S \ge 7`$ into $`\ell \ge 0`$ aligned 8-byte lanes (grouped into 64-byte SIMD strips over $`\mathbb{F}_{2^{64}}`$) plus a single unpadded remainder tail of width $`t`$ bytes:

```math
S = 8 \ell + t, \qquad t = \begin{cases} 0 & \text{if } S \equiv 0 \pmod 8, \\ 7 & \text{if } S \equiv 7 \pmod 8, \\ 8 + (S \bmod 8) \in \{9, 10, 11, 12, 13, 14\} & \text{if } S \bmod 8 \in \{1, 2, 3, 4, 5, 6\}. \end{cases}
```

Because $`S \ge 7`$, whenever $`S \bmod 8 \in \{1..6\}`$ we have $`S \ge 9`$, so borrowing one 8-byte lane gives $`\ell = \lfloor S / 8 \rfloor - 1 \ge 0`$ and $`t \in \{9..14\}`$; whenever $`S \bmod 8 = 7`$, $`\ell = \lfloor S / 8 \rfloor \ge 0`$ and $`t = 7`$. Thus **only seven nonzero tail widths** occur across all $`S \ge 7`$:

```math
t \in \{7, 9, 10, 11, 12, 13, 14\} \quad \Longrightarrow \quad \delta = 8 t \in \{56, 72, 80, 88, 96, 104, 112\}.
```

### Theorem 4.1 (Pure-Binary `S-TAIL` Krylov Algebraic Invariance)

For every $`t \in \{7, 9, 10, 11, 12, 13, 14\}`$, let $`\delta = 8 t`$ and let $`\mathbb{F}_{2^\delta} = \mathbb{F}_2[\theta_\delta] / (g_\delta(\theta_\delta))`$ use the Rabin-verified irreducible polynomial $`g_\delta(X) = X^\delta + \mathrm{poly}_\delta(X) \in \mathbb{F}_2[X]`$ listed below (LSB-first wire order: byte $`0`$ holds $`X^0 \dots X^7`$). Then:

1. **Identical compiled binary schedule:** The binary peeling DAG, M4RI matrices, $`2h`$-bit heavy tags, singular-$`B'`$ deflation steps, and Krylov companion chains $`\{(L_i, p_i(X))\}_{i=0}^{c-1}`$ ([Ch. 2](02-peeling-m4ri-and-panels.md), [Ch. 3](03-binary-pencil-and-krylov.md)) are independent of $`\delta`$ and execute identically on the tail lane.
2. **Unconditional companion invertibility:** Every companion polynomial $`p_i(X) \in \mathbb{F}_2[X]`$ is monic of degree $`L_i \le h \le 48 \lt 56 \le \delta`$, so irreducible $`g_\delta(X)`$ cannot divide $`p_i(X)`$, guaranteeing $`p_i(\theta_\delta) \neq 0 \in \mathbb{F}_{2^\delta}`$.
3. **Identical algebraic rank & zero wire padding:** The tail lane has full column rank if and only if the main $`\mathbb{F}_{2^{64}}`$ lane has full column rank (both reduce strictly to full column rank of $`A_f \oplus X B_f`$ over $`\mathbb{F}_2[X]`$, i.e. existence of a nonzero $`f \times f`$ maximal minor). Wire packets stay exact length $`S`$ with zero padding and zero byte-field tables. *(On an overdetermined channel with corrupted payload bytes, tail-byte corruption can still fail residual verification independently of main-lane bytes.)*

*Proof.* Every matrix prior to final companion-block scalar inversion has entries in $`\mathbb{F}_2`$, which embeds identically into every $`\mathbb{F}_{2^\delta}`$. Singular-$`B'`$ deflation (Theorem 3.1) and Krylov sifting operate exclusively over $`\mathbb{F}_2`$, yielding identical monic $`p_i(X) \in \mathbb{F}_2[X]`$ with $`1 \le \deg p_i = L_i \le m_c \le h \le 48 \lt 56 \le \delta`$. Irreducibility of $`g_\delta`$ gives $`\gcd(p_i, g_\delta) = 1`$, hence $`p_i(\theta_\delta) \in \mathbb{F}_{2^\delta}^\times`$. $`\blacksquare`$

### Verified Irreducible `S-TAIL` Polynomials

All seven polynomials (plus `0x1B` for $`\mathbb{F}_{2^{64}}`$) pass Rabin's irreducibility test ($`X^{2^\delta} \equiv X \pmod{g_\delta}`$ and $`\gcd(X^{2^{\delta/q}} - X, g_\delta) = 1`$ for every prime $`q \mid \delta`$):

| Tail Width $`t`$ (B) | Degree $`\delta = 8 t`$ | Hex Mask | Irreducible Polynomial $`g_\delta(X) \in \mathbb{F}_2[X]`$ | Used When ($`S \ge 7`$) |
| :---: | :---: | :---: | :--- | :--- |
| $`7`$ | $`56`$ | `0x95` | $`X^{56} + X^7 + X^4 + X^2 + 1`$ | $`S \bmod 8 = 7`$ |
| $`9`$ | $`72`$ | `0x5F` | $`X^{72} + X^6 + X^4 + X^3 + X^2 + X + 1`$ | $`S \bmod 8 = 1`$ ($`S \ge 9`$) |
| $`10`$ | $`80`$ | `0xAF` | $`X^{80} + X^7 + X^5 + X^3 + X^2 + X + 1`$ | $`S \bmod 8 = 2`$ ($`S \ge 10`$) |
| $`11`$ | $`88`$ | `0x3F` | $`X^{88} + X^5 + X^4 + X^3 + X^2 + X + 1`$ | $`S \bmod 8 = 3`$ ($`S \ge 11`$) |
| $`12`$ | $`96`$ | `0x6F` | $`X^{96} + X^6 + X^5 + X^3 + X^2 + X + 1`$ | $`S \bmod 8 = 4`$ ($`S \ge 12`$) |
| $`13`$ | $`104`$ | `0x1B` | $`X^{104} + X^4 + X^3 + X + 1`$ | $`S \bmod 8 = 5`$ ($`S \ge 13`$) |
| $`14`$ | $`112`$ | `0x39` | $`X^{112} + X^5 + X^4 + X^3 + 1`$ | $`S \bmod 8 = 6`$ ($`S \ge 14`$) |

Because $`\delta \le 112 \lt 128`$, each tail element lives in a portable 128-bit pair `Wh3U128 { uint64_t lo, hi; }` (LSB-first: `lo` holds bits $`0\text{..}63`$, `hi` holds bits $`64\text{..}\delta - 1`$). Tail multiplication uses a 16-entry 4-bit nibble table; chain inversion $`p_i(\theta_\delta)^{-1} = p_i(\theta_\delta)^{2^\delta - 2}`$ runs via binary square-and-multiply at most once per chain per tail execution, with adjacent identical companion-polynomial inverses reused (including during read-only prevalidation when required).

---

## 4.2 Exact Final Systematic Packet Wire Contract ($`1 \le S_{\mathrm{final}} \le S`$)

For message length $`B_{\mathrm{msg}} \gt 0`$ and nominal block length $`S \in [7, 67{,}108{,}864]`$, $`K = \lceil B_{\mathrm{msg}} / S \rceil \in [2, 262{,}144]`$ and final block length is $`S_{\mathrm{final}} = B_{\mathrm{msg}} - (K - 1) S \in [1, S]`$:

- **Exact wire length required:** Systematic packet $`K - 1`$ **must** be emitted, pushed (`push_packet`), and committed (`commit_slot`) with exact length $`S_{\mathrm{final}}`$; passing `data_bytes == S` when $`S_{\mathrm{final}} \lt S`$ returns **`WirehairV3_InvalidSize`**.
- **Slot reservation & internal zero-extension:** `wirehair_v3_decoder_reserve_slot` exposes a full $`S`$-byte staging buffer capacity, and internal linear-combination storage zero-extends bytes $`[S_{\mathrm{final}}, S)`$ of block $`K - 1`$ so every repair packet ($`i \ge K`$) is exact length $`S`$.
- **External zero-copy output:** When `external_output_buf` is configured, its capacity must be **$`\ge K S`$ bytes** (so full $`S`$-byte repair blocks can stage in place); `wirehair_v3_decoder_recover` writes exact $`B_{\mathrm{msg}}`$ bytes and `recover_block(K - 1)` writes exact $`S_{\mathrm{final}}`$ bytes.

---

## 4.3 Transactional 3-Phase `try_decode` Contract

Incremental network decoders retry `try_decode` as packets arrive and may use zero-copy socket reservations (`reserve_slot`/`commit_slot`). Wirehair V3 structures decoding into three phases:

1. **Phase 1 — Preflight, Early Completion & Symbolic Compilation (`WH3_PH_SOLVE_COMP`):**
   - If all $`K`$ systematic packets are already committed (with zero uncommitted systematic reservations; active systematic reservations return `WirehairV3_NotReady` for in-place recovery until committed/quiesced), the decoder completes immediately without invoking the linear solver.
   - Otherwise, capacity preflight verifies slot/index bounds and compiles peeling, M4RI, and Krylov schedules strictly in solver scratch. If $`f \gt h`$ or the pencil is singular, `try_decode` returns `WirehairV3_NeedMore` with zero mutation to staged slots or external output memory.
2. **Phase 2 — Read-Only Prevalidation (`WH3_PH_SOLVE_PREVAL`):** Whenever overdetermined ($`q_{\mathrm{chk}} \gt 0`$ or $`f \lt h`$) or uncommitted systematic reservations exist, a read-only pass sets `checks_only = 1` in existing `Wh3SparseStripPlanT` padding (`+0 B` plan/arena growth) to verify $`Q_{\mathrm{bot}} Y_{\mathrm{res}} = 0`$ (when $`q_{\mathrm{chk}} \gt 0`$) and all $`h`$ heavy pencil residuals when $`f \lt h`$ or $`m_c + \nu \lt h`$ ([Ch. 3, Sec. 3.6](03-binary-pencil-and-krylov.md)) across every strip and tail lane, returning early across all x86-64, ARM64, and scalar kernels before redundant full-payload reconstruction, slot relocation, or output writes. Any algebraic inconsistency returns **`WirehairV3_InvalidInput`** with staged packets intact.
3. **Phase 3 — Slot Relocation & Lock-Free Strip Execution (`WH3_PH_SOLVE_EXEC`):** Rebuilds metadata and relocates staged packets as needed (restoring reserved-slot descriptors; an unexpected failure after relocation transitions the decoder to an invalidated state), solves independent 64-byte strips in parallel (followed by the tail lane if $`t \gt 0`$), and reconstructs missing systematic blocks directly into `external_output_buf`. Caching missing-source supports keeps `1T` `S = 1,408 B` solve-only `L99/L10` throughput at `0.81x–0.94x` across `K = 64–262,144` (`0.69x` minimum at `S = 65,536 B, K = 64`).

---

## 4.4 Strip-Major Storage, Parallelism & Runtime Arena Planner

### 1. Strip-Major Encoder Table $`D_{\mathrm{table}}`$

With $`\ell = (S - t) / 8`$ main 8-byte lanes, the number of 64-byte strips is **$`n_{\mathrm{strip}} = \lceil \ell / 8 \rceil`$** (e.g., $`S = 8\text{..}63 \implies n_{\mathrm{strip}} = 1`$; $`S = 72 \implies n_{\mathrm{strip}} = 2`$; $`S = 1{,}408 \implies n_{\mathrm{strip}} = 22`$). The encoder stores intermediate symbols in strip-major order plus an optional tail array `d_tail[N]` of `Wh3U128`:

```math
\mathrm{Bytes}(D_{\mathrm{table}}) = 64 \cdot N \cdot \lceil \ell / 8 \rceil + 16 \cdot N \cdot \mathbf{1}_{t \gt 0}.
```

- **Parallel execution contract:** Wirehair creates no internal thread pool; callers supply a synchronous `parallel_for` callback with $`1 \le \mathrm{max\_workers} \le 63`$ (`max_workers == 0` with a non-null callback returns `WirehairV3_InvalidInput`). Active strip workers are capped by $`n_{\mathrm{strip}}`$ and per-regime decoder limits (e.g., at $`S = 1{,}408`$ B with `22` strips, encoder uses up to `22` strip workers, decoder caps at `8`/`22`/`11` workers depending on $`K`$, and the tail lane runs after main strips). Each strip writes directly into `D_table[strip_idx]` (`+0 B` extra per-worker `d_stripe` table, while per-worker `w_buf`/`ab_buf`/stage scratch is bounded inside the arena; audited worker stack frames stay **$`\le 12\,\text{KiB}`$ (`12,288 B`)**).
- **Plan reuse & batch emission:** `wirehair_v3_encoder_init` compiles and encodes the initial message; calling `encode_block` again reuses the compiled plan (`0` re-peeling/M4RI) strictly while attached to a `BorrowedImmutable` source (`Detached`, `OwnedCopy`, and `PreparedFast` return `WirehairV3_NotReady`). `detach_input()` allocates `+0 B` RAM (copying $`O(B_{\mathrm{msg}})`$ into pre-reserved arena storage on first detach for Direct-Form $`W`$ at $`K \le 32`$, scrubbing the $`K`$-pointer table in $`O(K)`$ with `+0 B` payload copy on first detach for $`K \gt 32`$, and returning in $`O(1)`$ on repeat or already-detached calls). `emit_repair_batch` takes a `const` handle while atomically coordinating transient scratch (`emit_scratch_claim`) and the shared repair-support prefix cache — callers must pass disjoint output buffers and a compatible synchronous executor. For repeated small/mid-$`K`$ messages, `wirehair_v3_plan_init` precompiles a bitwise-immutable in-process `WirehairV3EncoderPlan` shareable across threads and reusable across arbitrary $`S \ge 7`$ (not cross-process/ASLR-relocatable); for $`K \le 32`$, `plan_init` also extracts the exact Direct-Form generator matrix $`W \in \mathbb{F}_{2^{64}}^{N \times K}`$ via $`\lceil K / 8 \rceil`$ identity strips so `BorrowedImmutable` and `OwnedCopy` encoders allocate $`0\,\text{B}`$ of `D_table` and emit repair packets directly via lazy-reduction carry-less products ($`\bigoplus_{j=0}^{K-1} (W_{r,j} \otimes M_j)`$ reduced once modulo $`X^{64} + \mathtt{0x1B}`$). For `PreparedFast` and reusable-plan encoders at $`K \le 1{,}024`$, single-packet systematic emission (`emit_packet` for $`i \lt K`$) reconstructs an $`O(K)`$ systematic row-support cache directly from the compacted pivot/residual tapes inside existing post-compile plan workspace slack (`+0 B` arena growth), avoiding per-packet SipHash recomputation. On large aligned single-thread batch emissions (`>= 4 MiB` total output, `block_bytes <= 4,096`), L3-resident `512`-packet tiling with software prefetching and non-temporal stores (`WH3_EMIT_FLAG_STREAM_NT_NOFENCE` on intermediate tiles followed by a single trailing `WH3_EMIT_FLAG_STREAM_NT` fence) prevents output writes from evicting `D_table` from L3 cache (and `>= 32 MiB` large-`Pc32` reconstructions similarly stream decoded blocks non-temporally).

### 2. Runtime 5-Phase Arena Planner (`Wh3LayoutPlanner`)

`wirehair_v3_{plan,encoder,decoder}_requirements` (and `_encoder_requirements_with_plan`) size a single 64-byte-aligned caller arena (`hot_alloc = 0`). At layout time, `Wh3LayoutPlanner` advances 5 per-phase watermark cursors in $`O(1)`$ per allocation across persistent (`WH3_PH_FSM_PERSIST`), hash/receive (`WH3_PH_FSM_HASH`), compilation (`WH3_PH_SOLVE_COMP`), prevalidation (`WH3_PH_SOLVE_PREVAL`), and execution (`WH3_PH_SOLVE_EXEC`) phases, overlapping disjoint phases safely in a single pass.

For zero-copy decoding of message size $`B_{\mathrm{msg}}`$ (requiring external buffer $`K S \ge B_{\mathrm{msg}}`$), total live memory ratio is $`(K S + \mathrm{arena\_bytes}) / B_{\mathrm{msg}}`$. On `1T` with `32` extra repair slots, measured ratios stay strictly below **`1.10x`** for $`S = 1{,}408\,\text{B}`$ across **$`K = 4{,}096\text{..}262{,}144`$** (`1.090x` at `4K`, `1.085x` at `16K`, `1.082x` at `58,368`, `1.090x` at `60,000` via 16/17-bit packed degree-5 pivot indices for $`K \le 60{,}000`$, and `1.090x–1.095x` at `60,001–262K`, up to `369 MB` / `352 MiB` messages; higher at `K = 64–1,024`: `1.901x–1.125x`, and `1.45x–2.18x` in `8T/63T` MT mode), and **`1.004x–1.037x`** for `1T` bulk $`S = 65{,}536\,\text{B}`$ (`K = 1,024–16,384`).

---

## 4.5 Per-TU ISA Kernel Isolation (8 Source Backends)

Eight isolated kernel translation units (`codec/v3/kernels/wh3_kernels_*.cpp`, compiled per target availability with `-fno-exceptions -fno-rtti -fno-lto` and zero cross-TU instruction leaks) dispatch through one runtime function table (with `WirehairV3Isa_*` override, falling back gracefully to `Scalar` if unsupported):

| Backend | Vector Width | `8x8` Bit-Panel Primitive | $`\mathbb{F}_{2^{64}}`$ Strip Multiply Primitive |
| :--- | :---: | :--- | :--- |
| `AVX512_GFNI` | 512-bit (64 B) | `VGF2P8AFFINEQB` (`8` insns / `8 x 64 B` block) | Chain `0`: `2` wide `VPCLMULQDQ`; secondary chains: `0`-`VPCLMUL` `VGF2P8AFFINEQB` maps (`4` cached) |
| `AVX512` | 512-bit (64 B) | 4-bit nibble LUT (`VPSHUFB` 512-bit) | `8` 128-bit `PCLMULQDQ` (zero `-mvpclmulqdq`) |
| `AVX2_GFNI` | 256-bit (32 B) | `VGF2P8AFFINEQB` (`16` insns / `8 x 64 B` block) | `8` 128-bit `PCLMULQDQ` (zero `-mvpclmulqdq`) |
| `AVX2` | 256-bit (32 B) | 4-bit nibble LUT (`VPSHUFB` 256-bit) | `8` 128-bit `PCLMULQDQ` |
| `SSSE3` | 128-bit (16 B) | 4-bit nibble LUT (`PSHUFB`, requires SSE4.1) | `8` 128-bit `PCLMULQDQ` (requires `-mpclmul`) |
| `NEON_PMULL` (`ARMv8+Crypto`) | 128-bit (16 B) | `2x` tiled `VQTBL1Q_U8` (16/32 V-regs, 0 spills) | `8` 64-bit `PMULL.1Q` (`vmull_p64`, runtime-gated via `HWCAP_PMULL` / `FEAT_PMULL`) + lazy `0x1B` reduction; isolated `+sha3` leaf (`wh3_kernels_neon_sha3.cpp`, gated on `PMULL` + `SHA3`) adds `EOR3` |
| `NEON` (`ARMv8.0-A`) | 128-bit (16 B) | `2x` tiled `VQTBL1Q_U8` (16/32 V-regs, 0 spills) | Byte-sliced Karatsuba `VMULL.P8` (`57` `PMULL.8H` / 8 lanes, 22/32 V-regs, 0 spills; strictly `+nocrypto`, zero `pmull.1q`/SVE/`eor3`) |
| `Scalar` | 64-bit (8 B) | Portable 64-bit transpose + bit-table | Portable 4-bit windowed carry-less multiply |

---

## Primary References for Chapter 4

- <a id="ref-rabin1980"></a>M. O. Rabin, "Probabilistic Algorithms in Finite Fields," *SIAM Journal on Computing*, 9(2):273–280, May 1980.
- <a id="ref-karatsuba1962"></a>A. Karatsuba and Yu. Ofman, "Multiplication of Many-Digital Numbers by Automatic Computers," *Doklady Akademii Nauk SSSR*, 145:293–294, 1962.
- <a id="ref-intelclmul"></a>Intel Corporation, *Intel Carry-Less Multiplication Instruction and its Usage for Computing the GCM Mode*, White Paper, rev. 2.02, 2014.
- <a id="ref-armv8"></a>ARM Limited, *Arm Architecture Reference Manual for A-profile Architecture (ARMv8.0-A)* — Advanced SIMD `VMULL.P8` (`PMULL .8H`) and `VQTBL1Q_U8` (`TBL`) baseline instructions.
