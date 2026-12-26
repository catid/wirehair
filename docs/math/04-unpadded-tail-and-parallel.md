# Chapter 4: Unpadded `S-TAIL` Fields, Transactions & Parallelism

> **Navigation:** [Quick Overview](../../math.md) | [Chapter Index](../../math_details.md) | [Prev: Ch. 3](03-binary-pencil-and-krylov.md)

Network datagrams and storage chunks rarely align to 8-byte or 64-byte multiples. Wirehair V3 supports the full descriptor domain $`2 \le K \le 262{,}144`$ source packets and $`7 \le S \le 67{,}108{,}864`$ bytes per packet (with checked storage sizes and arbitrary final block length $`1 \le S_{\mathrm{final}} \le S`$). This chapter proves how `S-TAIL` preserves exact unpadded packet lengths, specifies the transactional decode contract, details the strip-major memory architecture and runtime arena planner, and summarizes all ten ISA backends.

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
3. **Identical algebraic rank & zero wire padding:** The tail lane has full column rank if and only if the main $`\mathbb{F}_{2^{64}}`$ lane has full column rank (both reduce strictly to full column rank of $`A_f \oplus X B_f`$ over $`\mathbb{F}_2[X]`$, i.e. existence of a nonzero $`f \times f`$ maximal minor). Nominal wire packets stay exact length $`S`$ (and final systematic packet $`K - 1`$ stays exact length $`S_{\mathrm{final}} \in [1, S]`$, §4.2) with zero padding and zero byte-field tables. *(On an overdetermined channel with corrupted payload bytes, tail-byte corruption can still fail residual verification independently of main-lane bytes.)*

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

Because $`\delta \le 112 \lt 128`$, each tail element lives in a portable 128-bit pair `Wh3U128 { uint64_t lo, hi; }` (LSB-first: `lo` holds bits $`0\text{..}63`$, `hi` holds bits $`64\text{..}\delta - 1`$). Tail multiplication uses a 16-entry nibble table. For inversion, `wh3_tail_inv` looks up operands below 16 in a table for the selected field. Larger operands use the extended Euclidean algorithm for binary polynomials. Adjacent identical companion polynomials share the inverse.

---

## 4.2 Exact Final Systematic Packet Wire Contract ($`1 \le S_{\mathrm{final}} \le S`$)

For message length $`B_{\mathrm{msg}} \gt 0`$ and nominal block length $`S \in [7, 67{,}108{,}864]`$, $`K = \lceil B_{\mathrm{msg}} / S \rceil \in [2, 262{,}144]`$ and final block length is $`S_{\mathrm{final}} = B_{\mathrm{msg}} - (K - 1) S \in [1, S]`$:

- **Exact wire length required:** Systematic packet $`K - 1`$ **must** be emitted, pushed (`push_packet`), and committed (`commit_slot`) with exact length $`S_{\mathrm{final}}`$; passing `data_bytes == S` when $`S_{\mathrm{final}} \lt S`$ returns **`WirehairV3_InvalidSize`**.
- **Slot reservation & internal zero-extension:** `wirehair_v3_decoder_reserve_slot` exposes a full $`S`$-byte staging buffer capacity, and internal linear-combination storage zero-extends bytes $`[S_{\mathrm{final}}, S)`$ of block $`K - 1`$ so every repair packet ($`i \ge K`$) is exact length $`S`$.
- **External zero-copy output:** Use `wirehair_v3_external_output_bytes` to size the output and `use_external_output` to size the arena before allocating the buffer. When `external_output_buf` is configured, its capacity must be **$`\ge K S`$ bytes** (so full $`S`$-byte repair blocks can stage in place); `wirehair_v3_decoder_recover` writes exact $`B_{\mathrm{msg}}`$ bytes and `recover_block(K - 1)` writes exact $`S_{\mathrm{final}}`$ bytes.

---

## 4.3 Transactional 3-Stage `try_decode` Contract

Incremental network decoders retry `try_decode` as packets arrive and may use zero-copy socket reservations (`reserve_slot`/`commit_slot`). Wirehair V3 structures decoding into three stages:

1. **Stage 1 — Preflight, Early Completion & Symbolic Compilation (`WH3_PH_SOLVE_COMP`):**
   - Once all $`K`$ systematic packets are committed, the decoder completes without invoking the linear solver. It parks any displaced blocks in extra slots while the caller holds their home slots. `message_view` returns `WirehairV3_NotReady` until those reservations are committed or aborted.
   - Otherwise, capacity preflight verifies slot/index bounds and compiles peeling, M4RI, and Krylov schedules strictly in solver scratch. If $`f \gt h`$ or the pencil is singular, `try_decode` returns `WirehairV3_NeedMore` with zero mutation to staged slots or external output memory.
2. **Stage 2 — Read-Only Prevalidation (`WH3_PH_SOLVE_PREVAL`):** Whenever overdetermined ($`q_{\mathrm{chk}} \gt 0`$ or $`f \lt h`$) or uncommitted systematic reservations exist, a read-only pass sets `checks_only = 1` in existing `Wh3SparseStripPlanT` padding (`+0 B` plan/arena growth) to verify $`Q_{\mathrm{bot}} Y_{\mathrm{res}} = 0`$ (when $`q_{\mathrm{chk}} \gt 0`$) and all $`h`$ heavy pencil residuals when $`f \lt h`$ or $`m_c + \nu \lt h`$ ([Ch. 3, Sec. 3.6](03-binary-pencil-and-krylov.md)) across every strip and tail lane, returning early across all x86-64, ARM64, and scalar kernels before redundant full-payload reconstruction, slot relocation, or output writes. Inconsistent surplus equations return **`WirehairV3_CorruptPayload`** with staged packets intact. The decoder latches this result until reinitialization. Call `abort_slot` to release an outstanding reservation.
3. **Stage 3 — Relocation and execution.** The decoder relocates staged packets, solves independent strips and any tail, and writes missing systematic blocks to output. It preserves outstanding reservations. An unexpected failure after relocation invalidates the decoder.

After success, `message_view` borrows the exact decoded bytes once all systematic reservations are settled. A conflicting systematic packet or an inconsistent repair, even one with a new ID, returns `WirehairV3_DuplicateConflict` without invalidating the decoded message. The same status reports mismatched duplicates before decoding. The transport still needs its own integrity check.

---

## 4.4 Strip-Major Storage, Parallelism & Runtime Arena Planner

### 1. Strip-Major Encoder Table $`D_{\mathrm{table}}`$

Write $`\ell=(S-t)/8`$ and $`L=\lceil\ell/8\rceil`$ (`num_strips_64`). Each stripe of the encoder table stores a 64-byte cell for every intermediate symbol. The last strip may contain fewer than 64 useful bytes. The separate `d_tail` stores one 128-bit element per symbol when $`t\gt0`$.

```math
\mathrm{Bytes}(D_{\mathrm{table}}) = 64 N L + 16 N \mathbf{1}_{t \gt 0}.
```

For example, $`S=9`$ gives only a tail, $`S=63`$ gives a 56-byte main strip and a 7-byte tail, and $`S=1{,}408`$ gives 22 complete strips.

#### Worker selection and the unaligned tail

The caller supplies a synchronous `parallel_for` with 1–63 workers. A null callback with `max_workers` set to zero or one selects serial execution. `effective_strip_workers` returns one for at most one main strip or one available worker. Otherwise it starts with $`w=\min(L,\mathrm{max\_workers})`$ and applies these limits.

- For $`K\le1{,}024`$ on encode or $`K\le4{,}096`$ on decode, cap $`w`$ at 8 when $`L\le32`$, and at $`\lceil L/4\rceil`$ otherwise.
- For decode with $`K\gt65{,}536`$ and $`L\le32`$, cap $`w`$ at $`\lceil L/2\rceil`$ when per-worker workspaces are used; whenever `compute_l3_slab_params` activates the L3-tiled multi-strip slab ($`K\ge4{,}096`$, $`S\gt2{,}048`$, $`K S\ge8\,\mathrm{MiB}`$, $`L\ge2`$, and on multithreaded calls $`K\le65{,}536`$, $`S\lt32{,}768`$, and $`G\ge w_{\mathrm{eff}}`$), $`G\in[2,16]`$ full strips share one L3 slab across up to $`\min(G, w_{\mathrm{eff}})`$ active workers.
- Compute $`v=\lceil L/w\rceil`$ and use $`\lceil L/v\rceil`$ workers. This removes workers without increasing the number of rounds. At 22 strips the three possible limits with a large enough pool give 8, 22 or 11 workers.

A short final main strip stays in its worker partition. With multiple workers and a separate tail, the last worker solves the tail first while the others process main strips. Boundary $`i`$ is $`\min(L,\lfloor (L+4)i/w\rfloor)`$ with the final worker count $`w`$, giving the tail the weight of four strips. A packet shorter than 64 bytes has at most one main strip and uses the serial path. During wide encoding with at least eight workers, $`K\gt4{,}096`$, $`S\ge32{,}768`$ and $`4096\mid S`$, worker $`i`$ solves strips $`i,i+w,\ldots`$ to avoid simultaneous accesses at the same page offset.

Worker frames stay below 12 KiB (`12,288 B`) and the decoder’s strip-dispatch frame stays below 2 KiB (`2,048 B`). The executor and nested calls need additional stack.

#### Plans and strided repairs

`wirehair_v3_plan_init` compiles an immutable in-process plan for a profile, $`K`$ and seed. `wirehair_v3_encoder_init_with_plan` reuses it across packet sizes with that block count. Both encoder initializers consume the source synchronously unless `WirehairV3EncoderOptions::strip_resident` is set ($`K\ge4{,}096`$), which borrows `message` by reference to solve $`G`$-strip L3 Schur waves on demand without allocating $`D_{\mathrm{table}}`$. The plan must outlive its encoders and decoders. At $`K\le32`$ the plan stores the direct generator $`W`$ (a single worker uses $`D_{\mathrm{table}}`$ instead when $`K\ge12`$, $`S\ge1024`$ and the plan caches at least $`K`$ supports). When $`\mathrm{prefix\_supp\_count}\ge1`$, the plan also runs a 1-strip transposed-adjoint pass to cache $`r_{\mathrm{cache}}=\min(\mathrm{prefix\_supp\_count},4)`$ dense $`\mathbb{F}_{2^{64}}`$ repair rows ($`32K`$ bytes at $`r_{\mathrm{cache}}=4`$) so `WirehairV3DecoderOptions::plan` resolves $`m\le r_{\mathrm{cache}}`$ small losses in $`O(K)`$.

`emit_range` accepts consecutive repair IDs and `emit_repairs` accepts explicit IDs. Concurrent calls require disjoint destinations and a concurrency-safe executor. In the multithreaded sparse path with $`K\ge1024`$ and at least one main strip per task, workers own disjoint strips of the output. If the immutable prefix does not cover a batch, a caller can claim free encoder scratch for the supports. For a contiguous range of at least 128 packets the workers sample in parallel. Explicit lists use the span sampler. The caller releases scratch after the workers join. If scratch is busy or too small the workers divide packets instead.

#### Single-thread emission from precomputed supports

Both `Pc16` and `Pc32` use the same tiling tests. `wh3_use_u32_indices` selects `Pc32` if $`K\gt58{,}368`$, $`N\gt65{,}533`$ or $`K+S_{\mathrm{LDPC}}+E_{\mathrm{extra}}\gt65{,}533`$. The extra count is zero for encoders. Otherwise the indices are 16 bits.

The four-stripe `AVX512_GFNI` emitter runs first either for 16-bit degree-6 supports ($`K\le128`$, at least eight packets, $`S\ge8192`$, $`256\mid S`$) or for degree-5 large-table batches ($`K\ge1{,}025`$, $`256\mid S`$, $`D\gt1\,\mathrm{MiB}`$, $`24\,\mathrm{MiB}\lt LD\le96\,\mathrm{MiB}`$), processing four adjacent full strips per packet to amortize support loads and page-table walks by $`4\times`$.

For the other batches, `stream_nt_1t` requires **all four** conditions.

```math
S\le4096,\qquad 64\mid S,\qquad L\gt1,\qquad
\mathrm{count}\cdot S\ge 4\cdot 2^{20}.
```

The smallest eligible packet is 128 bytes. A 72-byte packet spans two strips but fails alignment. With stripe size $`D=64N`$ bytes, `kL3Tile = 512` puts strips outside the packet loop when `count >= 512` and either of the following holds.

- $`D\le1\,\mathrm{MiB}`$, `stream_nt_1t` is true, and the kernel is `AVX512` or `AVX512_GFNI`.
- $`1\,\mathrm{MiB}\lt D\le24\,\mathrm{MiB}`$ and $`LD\gt32\,\mathrm{MiB}`$. This test is independent of the streaming flag.

Each stripe then serves tiles of up to 512 packets. Full strips request non-temporal stores when `stream_nt_1t` holds or when $`64\mid S`$ and $`S\ge32{,}768`$. Intermediate tiles defer the fence until the final tile of the last strip. Otherwise the ordinary packet-outer loop requests streaming only for `stream_nt_1t`. Kernels check destination alignment before streaming. Linux ARM64 NEON recovery uses cached stores with a single worker, including indexed destinations.

#### Zero-alloc In-L3 backward-unpeel and L3-tiled multi-strip slab

On large-$`K`$ decodes where the packet footprint exceeds L3 but the active stripe working set fits in L3, re-gathering `input_ptrs[O[t]]` during Pass-2 forward repeeling would incur $`P_0`$ random DRAM/STLB misses per strip. Because Pass-1 forward peeling computes $`y = L_{PP}^{-1} b`$ in `d_stripe`[$`0 \dots P_0 - 1`$] while `d_stripe`[$`P_0 \dots N - 1`$] remains identically zero prior to `Q_top_panels` writing `w_dst`, every non-pivot column $`c`$ of row $`t`$ satisfies $`c \lt t`$ (still holding $`y_c`$ during a reverse sweep) or $`c \ge P_0`$ (still zero), and precode rows ($`O[t] \ge M_{\mathrm{rx}}`$) satisfy $`b_t = 0`$. Walking the `piv4`/`piv5` tape backward ($`t = P_0 - 1 \to 0`$) therefore evaluates $`b = L_{PP}\, y`$ in-place inside L3 with **`+0 B` extra workspace** across all x86-64 (`AVX512_GFNI`, `AVX512`, `AVX2_GFNI`, `AVX2`) and ARM64 (`NEON_SHA3`, `NEON_PMULL`, `NEON`) backends; subsequent Pass-2 repeeling runs 100% inside L3 without re-reading scattered packet pointers.

For wide packets on `AVX2`/`AVX-512`/`NEON` families ($`K \ge 4{,}096`$, $`S \gt 2{,}048`$, $`K S \ge 8\,\mathrm{MiB}`$, $`L \ge 2`$, ungrouped strips), `compute_l3_slab_params` selects slab width $`G = \min(L, G_{\max}(K))`$ with $`G_{\max}(K) = 16`$ ($`K = 4{,}096`$), $`8`$ ($`4{,}097 \le K \le 16{,}384`$), $`4`$ ($`16{,}385 \le K \le 65{,}536`$), and $`2`$ ($`K \gt 65{,}536`$), clamped on `1T` to $`G \le 1 + \lfloor 0.035 K S / D \rfloor`$ (requiring $`G \ge 2`$) and on multithreaded calls requiring $`K \le 65{,}536`$, $`S \lt 32{,}768`$, and $`G \ge w_{\mathrm{eff}}`$. Full 64-byte strips execute in waves of $`G`$ strips inside one shared L3 slab via three subphases: (A) monotonic slot-order gather copying $`64 G`$ contiguous bytes per received packet into `d_stripe[slot_to_peel_pos[slot]]`, (B) cooperative In-L3 strip solves across workers (`WH3_STRIP_FLAG_PREGATHERED`), and (C) 32-block L1-DTLB tiled scatter writing $`64 G`$ contiguous bytes per missing systematic block (`+0 B` incremental slab workspace at $`S \le 2{,}048\,\text{B}`$, while multithreaded calls with $`K \gt 65{,}536`$, $`S \ge 32{,}768\,\text{B}`$, or $`G \lt w_{\mathrm{eff}}`$ stay on independent strip-owned workers).

### 2. Runtime 5-Phase Arena Planner (`Wh3LayoutPlanner`)

`wirehair_v3_{plan,encoder,decoder}_requirements` (and `_encoder_requirements_with_plan`) size a single 64-byte-aligned caller arena (`hot_alloc = 0`). At layout time, `Wh3LayoutPlanner` advances 5 per-phase watermark cursors in $`O(1)`$ per allocation across persistent (`WH3_PH_FSM_PERSIST`), hash/receive (`WH3_PH_FSM_HASH`), compilation (`WH3_PH_SOLVE_COMP`), prevalidation (`WH3_PH_SOLVE_PREVAL`), and execution (`WH3_PH_SOLVE_EXEC`) phases, overlapping disjoint phases safely in a single pass.

For zero-copy decoding of message size $`B_{\mathrm{msg}}`$ (external buffer $`K S \ge B_{\mathrm{msg}}`$), total live memory ratio is $`(K S + \mathrm{arena\_bytes}) / B_{\mathrm{msg}}`$. In the standalone release grid ([`BENCHMARKS.md`](../../BENCHMARKS.md), `32` extra repair slots), `1T` ratios at $`S = 1{,}408\,\text{B}`$ stay below **`1.10x`** across measured $`K = 4{,}096\text{..}262{,}144`$ (`1.089x` at `4,096`, `1.086x` at `16,384`, `1.090x` at `60,000` via 16/17-bit packed degree-5 pivot indices for $`K \le 60{,}000`$, `1.094x` at `65,536`, and `1.095x` at `262,144`), and **`1.012x–1.037x`** for `1T` bulk $`S = 65{,}536\,\text{B}`$ (`K = 1,024–16,384`); multi-thread per-worker strip scratch raises $`S = 1{,}408\,\text{B}`$ (`K = 16,384–262,144`) ratios to `1.448x–1.452x` on `8T` and `1.60x–2.18x` on `63T`.

---

## 4.5 Per-TU ISA kernel isolation

The ten backends compile separately with `-fno-exceptions -fno-rtti -fno-lto`. `WirehairV3Isa_Auto` selects a supported kernel, or inherits the plan kernel during plan-backed initialization. An unavailable explicit override returns `WirehairV3_UnsupportedIsa`. The diagnostic `wirehair_v3_active_isa_name` returns `NULL` for an unknown or unavailable override.

| Backend | Vector Width | `8x8` Bit-Panel Primitive | $`\mathbb{F}_{2^{64}}`$ Strip Multiply Primitive |
| :--- | :---: | :--- | :--- |
| `AVX512_GFNI` | 512-bit (64 B) | `VGF2P8AFFINEQB` (`8` insns / `8 x 64 B` block) | Chain `0`: `2` wide `VPCLMULQDQ`; secondary chains: `0`-`VPCLMUL` `VGF2P8AFFINEQB` maps (`4` cached) |
| `AVX512` | 512-bit (64 B) | 4-bit nibble LUT (`VPSHUFB` 512-bit) | `8` 128-bit `PCLMULQDQ` (zero `-mvpclmulqdq`) |
| `AVX2_GFNI` | 256-bit (32 B) | `VGF2P8AFFINEQB` (`16` insns / `8 x 64 B` block) | `8` 128-bit `PCLMULQDQ` (zero `-mvpclmulqdq`) |
| `AVX2` | 256-bit (32 B) | 4-bit nibble LUT (`VPSHUFB` 256-bit) | `8` 128-bit `PCLMULQDQ` |
| `SSSE3` | 128-bit (16 B) | 4-bit nibble LUT (`PSHUFB`, requires SSE4.1) | `8` 128-bit `PCLMULQDQ` (requires `-mpclmul`) |
| `NEON_SHA3` | 128-bit (16 B) | `VQTBL1Q_U8` with three-input XOR | `PMULL.1Q` and `EOR3`, gated on both PMULL and SHA3 |
| `NEON_PMULL` | 128-bit (16 B) | `VQTBL1Q_U8` | `PMULL.1Q` with lazy `0x1B` reduction, no `EOR3` |
| `NEON` (`ARMv8.0-A`) | 128-bit (16 B) | `2x` tiled `VQTBL1Q_U8` (16/32 V-regs, 0 spills) | Byte-sliced Karatsuba `VMULL.P8` (`57` `PMULL.8H` / 8 lanes, 22/32 V-regs, 0 spills; strictly `+nocrypto`, zero `pmull.1q`/SVE/`eor3`) |
| `WASM_SIMD128` | 128-bit (16 B) | `2x` `i8x16.swizzle` 4-bit nibble LUT + 24-`v128.bitselect` transpose | Deinterleaved byte-plane Karatsuba `i8x16.swizzle` (`-msimd128 -mno-relaxed-simd`, 0 host imports) |
| `Scalar` | 64-bit (8 B) | Portable 64-bit transpose + bit-table | Portable 4-bit windowed carry-less multiply |

---

## Primary References for Chapter 4

- <a id="ref-rabin1980"></a>M. O. Rabin, "Probabilistic Algorithms in Finite Fields," *SIAM Journal on Computing*, 9(2):273–280, May 1980.
- <a id="ref-karatsuba1962"></a>A. Karatsuba and Yu. Ofman, "Multiplication of Many-Digital Numbers by Automatic Computers," *Doklady Akademii Nauk SSSR*, 145:293–294, 1962.
- <a id="ref-intelclmul"></a>Intel Corporation, *Intel Carry-Less Multiplication Instruction and its Usage for Computing the GCM Mode*, White Paper, rev. 2.02, 2014.
- <a id="ref-armv8"></a>ARM Limited, *Arm Architecture Reference Manual for A-profile Architecture (ARMv8.0-A)* — Advanced SIMD `VMULL.P8` (`PMULL .8H`) and `VQTBL1Q_U8` (`TBL`) baseline instructions.
