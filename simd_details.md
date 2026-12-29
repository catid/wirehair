# How does Wirehair apply one equation to a whole packet?

[SIMD architecture](#simd-architecture-and-kernel-design) · [Worked trace](#worked-trace-five-intermediate-blocks-across-22-strips) · [Layout](#where-do-the-bytes-live) · [Bit panels](#how-can-a-byte-hold-eight-equations) · [Field arithmetic](#where-does-field-multiplication-enter) · [Cache](#what-stays-in-cache) · [Threads](#who-runs-the-workers) · [Dispatch](#which-kernel-runs)

## SIMD architecture and kernel design

Wirehair V3 decouples `O(N)` graph/matrix compilation from payload execution, then applies the compiled straight-line schedule across **`64 B` strip-major payload tiles** (`8 × 64-bit` `GF(2⁶⁴)` words per strip, plus one optional `16 B` `Wh3U128` slot per block for unpadded `7 B` or `9..14 B` tail words) across 10 per-TU-isolated backends (`AVX512_GFNI`, `AVX512`, `AVX2_GFNI`, `AVX2`, `SSSE3`, `NEON_SHA3`, `NEON_PMULL`, `NEON`, `WASM_SIMD128`, `Scalar`) with zero hot-path heap allocations and zero vector-register stack spills ([wh3_kernels.hpp](codec/v3/wh3_kernels.hpp), [wh3_pencil_solver.cpp](codec/v3/wh3_pencil_solver.cpp)):

| Kernel Subsystem | Vector Mechanism Across ISAs | Memory & Cache-Hierarchy Optimization | Source Anchor |
| --- | --- | --- | --- |
| **Strip-major `64 B` intermediate table & multi-strip emitter** | Stores `D` as `d_table_64[strip][C[j]]` (`64 B` contiguous per logical block in pivot order `C[j]`). Batch emission fuses `2–4` adjacent strips (`128–256 B`) per support lookup using `VPTERNLOGD` (`AVX-512`) or `EOR3` (`NEON_SHA3`) 3-input XOR trees | Keeps `D = 64 × N` strip rows resident in L2/L3 across `512–2,048`-packet tiles; `emit_wave_shared_l3_worker` synchronizes multi-threaded pools on shared `4`-strip (`≤ 18.5 MiB`) L3 waves; uses aligned non-temporal streaming stores when output `≥ 4 MiB` | [wh3_multi_stripes.hpp](codec/v3/kernels/wh3_multi_stripes.hpp), [wh3_emit_prefetch.hpp](codec/v3/kernels/wh3_emit_prefetch.hpp), [wh3_pencil_solver.cpp](codec/v3/wh3_pencil_solver.cpp) |
| **Bit-transposed `8 × 8` `GF(2)` payload panels** | Partitions dense M4RI/Schur binary matrices into `8 × 8` bit panels. Bit-transposes `8` input rows × `64 B` into `512` packed bytes (`1` bit from each row per byte), applies the `8 × 8` linear map in `1` `VGF2P8AFFINEQB(..., 0)` (`64 B/inst` on `AVX512_GFNI`, `32 B/inst` on `AVX2_GFNI`) or `2` 16-entry nibble shuffles (`VPSHUFB` / `TBL` / `i8x16.swizzle`), and accumulates remained panels in transposed domain before untransposing once | Eliminates irregular per-row sparse pointer chasing during binary Schur elimination and back-substitution | [wh3_pencil_solver.cpp](codec/v3/wh3_pencil_solver.cpp), [wh3_kernels_avx512_gfni.cpp](codec/v3/kernels/wh3_kernels_avx512_gfni.cpp) |
| **Vectorized `GF(2⁶⁴)` (`0x1B`) Krylov Horner & carry-less reduction** | `θ`-step (`acc = y ⊕ θ·acc`) shifts `8` `uint64_t` lanes left by `1` and conditionally XORs `0x1B` via sign-bit masks. Terminal chain inverse `× p(θ)⁻¹` uses `2` `512b` `VPCLMULQDQ` (`even`/`odd` `64×64→128b` products) folded via `X⁶⁴ = (1+X)(1+X³)` (`q = H ⊕ (H≪1)`, `L ⊕ q ⊕ (q≪3)` + `4`-bit top-nibble shuffle correction) on chain `0` and cached `64 × 64` `GFNI` bit-matrix maps on chains `≥ 1` (`PMULL`/`PMULL2` on ARMv8 Crypto; `vmull_p8` byte-sliced Karatsuba on baseline ARMv8.0-A NEON; nibble-swizzle `32b` Karatsuba on WASM128) | Fuses peeled-pivot accumulation directly into `3` heavy-check CRT buckets and fuses `a ⊕ θ·b` into panel transpose without intermediate RAM round-trips | [wh3_kernels_avx512_gfni.cpp](codec/v3/kernels/wh3_kernels_avx512_gfni.cpp), [wh3_kernels_neon.cpp](codec/v3/kernels/wh3_kernels_neon.cpp), [wh3_kernels_wasm_simd128.cpp](codec/v3/kernels/wh3_kernels_wasm_simd128.cpp) |
| **In-place backward-unpeel & L3 multi-strip slab scheduling** | `strip_resident = 1` encoder solves `2–8` strips per worker in L3 without allocating the full `N × S` table. On large messages (`K ≥ 4,096`, `S > 2,048`, `K·S ≥ 8 MiB`), decoder `compute_l3_slab_params` gathers `2–16` strips into a `≤ 3.5%`-overhead L3 slab and runs an in-place **reverse XOR walk** (`b_i = y_i ⊕ y_prev`) to recover pre-peel inputs without re-reading scattered packet pages | Eliminates second pass over scattered page-faulting RX packet pointers and bounds working-set growth on `262K`-block messages | [wh3_strip64_unpeel.hpp](codec/v3/kernels/wh3_strip64_unpeel.hpp), [wh3_pencil_solver.cpp](codec/v3/wh3_pencil_solver.cpp) |

*The sections below trace these kernels on a concrete `4,096 × 1,408 B` message; skip them if the summary above is already clear.*

---

## Worked trace: five intermediate blocks across 22 strips

Take 4,096 source packets of 1,408 bytes each, the default profile and seed 0. Fill the message with `message[i] = i % 251`, starting at zero. What are the first four bytes of repair 4,096?

The [row generator](codec/v3/wh3_prf.cpp) picks five intermediate blocks. Here are the actual bytes in the default encoder.

| Intermediate block | Byte 0 | Byte 1 | Byte 2 | Byte 3 |
| ---: | ---: | ---: | ---: | ---: |
| 3,847 | `ef` | `1f` | `2e` | `6d` |
| 2,933 | `df` | `43` | `fc` | `2b` |
| 1,697 | `94` | `26` | `2d` | `ec` |
| 4,438 | `e4` | `ac` | `cd` | `46` |
| 4,341 | `ce` | `95` | `44` | `fb` |
| **Repair** | **`8e`** | **`43`** | **`76`** | **`17`** |

XOR down the first column to get `ef ⊕ df ⊕ 94 ⊕ e4 ⊕ ce = 8e`. The same five blocks supply the next 1,407 bytes. **The indices stay fixed as you move across the packet.**

A SIMD instruction applies one operation to many values at once. AVX-512 can hold 64 bytes from a block in one register.

Load the five pieces, XOR them together and write 64 repair bytes. Repeat for **22 strips** and the packet is ready.

For the origin of the five blocks, see the [scalar walkthrough](codec_details.md). The [math overview](math.md) follows the solve before any hardware choices.

## Where do the bytes live?

Your application sees ordinary contiguous packets. The default encoder solves for the intermediate blocks once. It stores them in **strip-major order**, putting the same 64-byte range of every block together.

```text
One packet, seen by the caller

  bytes 0…63     bytes 64…127       …    bytes 1344…1407
┌─────────────┬───────────────┬────────┬─────────────────┐
│   strip 0   │    strip 1    │   …    │    strip 21     │
└─────────────┴───────────────┴────────┴─────────────────┘

Encoder table, seen by the kernel

                 position 0   position 1         position 4535
                ┌────────────┬────────────┬─────┬─────────────┐
strip 0         │   64 B     │   64 B     │  …  │    64 B     │
                ├────────────┼────────────┼─────┼─────────────┤
strip 1         │   64 B     │   64 B     │  …  │    64 B     │
                ├────────────┼────────────┼─────┼─────────────┤
  …             │     …      │     …      │  …  │      …      │
                └────────────┴────────────┴─────┴─────────────┘
```

There are `N = 4,096 + 392 + 48 = 4,536` intermediate blocks in this example. Each table row occupies `64 × N = 290,304` bytes, for a total of 6,386,688 bytes. The encoder arena also holds the handle, indices and working memory.

The solver can store the blocks in pivot order. Then `C[j]` translates logical block `j` to a position in the row.

In this example `C[3847] = 2907`. The address of its first byte in strip `s` is `d_table_64 + 64 × (s × N + 2907)`. The wire carries no memory positions.

<details>
<summary>What happens when the last strip is incomplete?</summary>

The main kernel works on groups of eight 64-bit words, with the last group sometimes shorter. AVX-512 has masked loads and stores for partial strips. A very short single emit can also call byte-counted XOR helpers.

A packet length that leaves bytes after the last whole word poses a different problem. A 1,409-byte block uses 175 ordinary words and a final nine-byte word.

That gives 21 full strips, a 56-byte partial strip and one nine-byte element. The full table reserves one 64-byte cell per ordinary strip and a separate 16-byte `Wh3U128` per block for that element.

The [tail solver](codec/v3/wh3_pencil_solver.cpp) uses the same binary schedule and computes inverses in the tail field. Only nine tail bytes go into the repair. [Why this preserves rank](docs/math/04-unpadded-tail-and-parallel.md).

</details>

## How can a byte hold eight equations?

During the solve, Wirehair often needs several different XORs of the same input rows. It divides each binary matrix into **8 × 8 panels**. Each panel describes eight output rows in terms of eight input rows.

Pick one bit position from each input row and pack those eight bits into one byte, with row 0 in the low bit. Suppose rows 0, 2 and 4 have a one. The packed byte is `00010101`, or `0x15`.

| Output bit | Input rows to XOR | Result |
| ---: | --- | ---: |
| 0 | 0, 2 | `1 ⊕ 1 = 0` |
| 1 | 1, 2 | `0 ⊕ 1 = 1` |
| 2 | 0, 4, 7 | `1 ⊕ 1 ⊕ 0 = 0` |
| 3–7 | None in this example | `0` |

The panel maps `0x15 → 0x02`. Eight input rows of 64 bytes have **512 bit positions** in common. A bit transpose packs them into 512 bytes that all use the same matrix.

Contributions from neighboring panels combine by XOR.

**With GFNI**, `VGF2P8AFFINEQB` applies the matrix to each byte, with the affine constant set to zero. A 512-bit vector handles 64 packed bytes per instruction. A 256-bit vector handles 32.

**With byte shuffles**, two 16-entry tables suffice. One maps the low four bits, the other the high four.

Here the low part `0x05` maps to `0x06` and the high part `0x10` maps to `0x04`. XOR gives `0x02` again.

<details>
<summary>How do I recognize these maps in the source?</summary>

The panel above has row masks `05 06 91 00 00 00 00 00`. The [packer](codec/v3/wh3_pencil_solver.cpp) puts the first row in the high byte of `0x0506910000000000` for GFNI. The scalar panel code can expand a matrix to a 256-byte lookup table.

The low and high tables work because each panel is linear over `GF(2)`. This is also why the kernel can keep a result transposed between compatible maps. Only the input and output boundaries need to agree on the order of the bit planes.

The [M4RI tables](docs/math/02-peeling-m4ri-and-panels.md#what-does-the-lookup-table-do) solve a different problem. They store combinations of pivot rows during binary elimination. The panels apply the resulting transformations to payloads.

</details>

## Where does field multiplication enter?

The heavy checks have two binary parts. After applying the panels, the solver combines their results as `a ⊕ θ·b`.

Multiplying by `θ` shifts each 64-bit word left and XORs in `0x1B` when its high bit was set. Each of the eight words in a strip has its own high bit.

Inside a [Krylov chain](docs/math/03-binary-pencil-and-krylov.md), the kernel repeats the multiply-add `acc = y ⊕ θ·acc`, multiplies the result by a precomputed inverse, then walks backward. All eight words share the inverse.

**One field product per chain per word** counts algebraic work. The instruction count depends on the kernel.

GFNI's byte operations implement binary maps. Even the baseline NEON kernel that multiplies byte-sized pieces combines the partial products into a `GF(2⁶⁴)` result. Wirehair has no `GF(2⁸)` payload solver.

<details>
<summary>How many carry-less multiplies does AVX-512+GFNI need?</summary>

A carry-less multiply forms a polynomial product without carrying between bit positions. In [`avx512_gf64_mul_vec`](codec/v3/kernels/wh3_kernels_avx512_gfni.cpp), one `VPCLMULQDQ` handles the even words of the strip and one handles the odd words. Together they produce eight 128-bit products.

Write one product as `L ⊕ X⁶⁴·H`. Since `X⁶⁴ = (1 + X)(1 + X³)` in this field, form `q = H ⊕ (H << 1)` and combine `L ⊕ q ⊕ (q << 3)`. A byte shuffle indexed by the top four bits of `H` supplies the correction for bits lost above bit 63.

The pencil kernel uses those **two wide multiplies for chain 0** if a chain exists. It solves higher-numbered chains first, using 64 × 64 binary maps for multiplication by their fixed inverses. It can cache four of those maps and build others on demand.

That count covers the chain products in this kernel. The separate direct source-to-repair dot products use carry-less multiply-accumulate loops and their own reductions. AVX2+GFNI uses GFNI for panels and 128-bit `PCLMULQDQ` for the chain products.

</details>

## What stays in cache?

The first repair in our example reads five scattered positions within a 290,304-byte table row. If a batch needs hundreds of repairs, doing more work on that same row gives the cache a chance to serve subsequent reads. Finishing one whole packet before starting the next may evict the row too soon.

The [multi-strip emitter](codec/v3/kernels/wh3_multi_stripes.hpp) can combine adjacent strips while reusing the same five indices. In the AVX-512 code, one three-input XOR combines the first three vectors and a second combines that result with the other two. Four such strips fill 256 consecutive output bytes.

On the solve side, a kernel can feed each newly peeled value straight into three heavy-check buckets. And when the square weighted solve needs no deflation, the AVX-512+GFNI kernel can combine `a ⊕ θ·b` and transpose the result before storing it. Both save a trip through a temporary array.

<details>
<summary>When does the single-worker encoder change the loop order?</summary>

In [`emit_from_precomputed_cols_1t_wide`](codec/v3/wh3_pencil_solver.cpp), let `D = 64 × N` and let `L` count main strips, including a partial one. These are fixed thresholds in the implementation. The code doesn't measure your cache size.

| Condition | What the encoder tries |
| --- | --- |
| `D ≤ 1 MiB`, AVX-512 family, streaming requested, at least 512 repairs | Loop over strips, then tiles of up to 512 packets |
| `1 MiB < D ≤ 24 MiB` and `L × D > 32 MiB` | For at least 256 repairs, try groups of 4 strips through 5 MiB or 2 through 10 MiB, with tiles of up to 2,048 packets |
| Same large-table condition, grouped path unavailable, at least 512 repairs | Process one strip at a time in tiles of up to 512 packets |

The small-table streaming request needs multiple strips, `S ≤ 4,096`, a multiple of 64 bytes and at least 4 MiB of output. Streaming stores aim to avoid filling the cache with newly written packets. Kernels check alignment before using them.

There are other paths, including a special multi-strip case for `K ≤ 128` with wide packets. The table describes one helper with supports already in hand. It doesn't predict which path a single `emit_packet` call takes.

</details>

### Why does the decoder sometimes walk the peels backward?

Each received packet may be on a different memory page. A second visit to every packet in pivot order can cost more than replaying some XORs in a buffer already nearby.

Suppose the forward pass stores `y₀ = b₀` and `y₁ = b₁ ⊕ y₀`, where `b` is the input. To restore the second input, compute `b₁ = y₁ ⊕ y₀`. Work backward so every earlier value is still available when needed.

The [reverse loop](codec/v3/kernels/wh3_strip64_unpeel.hpp) restores packet inputs in place while deferred columns still contain zeros. After solving the deferred variables, replay the pivots forward. Another path keeps the first pass in separate scratch space and avoids the reverse walk.

<details>
<summary>When does the decoder group strips for the last-level cache?</summary>

On AVX2, AVX-512 and NEON families, [`compute_l3_slab_params`](codec/v3/wh3_pencil_solver.cpp) considers a group of full strips called a **slab**. It gathers adjacent bytes from each input, solves the strips, then writes adjacent bytes of each missing original. This improves locality without requiring the entire message to fit in cache.

The planner requires `K ≥ 4,096`, `S > 2,048`, `K × S ≥ 8 MiB`, at least two strips, an ungrouped starting layout and space to reuse the stripe for binary pivots. It starts with the following upper limits.

| Sources | 4,096 | 4,097–16,384 | 16,385–65,536 | 65,537–262,144 |
| --- | ---: | ---: | ---: | ---: |
| Main strips per slab | 16 | 8 | 4 | 2 |

One decoder stripe takes `64 × (N + 8)` bytes. With one worker the planner allows at most 3.5% of `K × S` for additional stripe buffers, including any separate first-pass buffer. If fewer than two main strips fit, it skips the slab.

For example, at `K = 4,096` and `S = 4,096` this budget fits three stripe buffers in total. The planner selects **two strips and one scratch stripe**. At `S = 8,192` it selects **five strips** and uses the backward walk.

With multiple workers the planner also requires `K ≤ 65,536`, `S < 32,768` and a group at least as wide as the requested worker count. The execution path checks the actual compiled layout. A compact solve, a validation-only pass or a direct projection of missing rows can bypass this work.

</details>

## How does the encoder trade memory for work?

The [encoder options](include/wirehair/wirehair_v3.h) control how long to keep intermediate results. A reusable plan holds the equations and optionally some repair supports. It can serve many messages with the same profile, seed and `K`.

| Path | What stays live | Work on a repair request |
| --- | --- | --- |
| Full table | All solved intermediate blocks | Look up or regenerate the support, then XOR the selected blocks |
| `strip_resident = 1` | Borrowed input and working buffers | Solve groups of strips and emit the requested repairs before reusing the buffers |
| Direct coefficients with a small plan | Source data and a map from sources to intermediates | Combine rows of the map and evaluate a weighted sum directly on the sources |

The borrowed-input path can save substantial memory on wide packets. For small packets its extra working buffers can cost more than a full table.

**Query both sizes.** Keep borrowed input unchanged, serialize emission on that encoder and batch repairs to amortize the solves. [See actual arena sizes](docs/USAGE.md#how-can-i-reduce-encoder-memory).

<details>
<summary>How large are the groups, and when do direct coefficients apply?</summary>

For borrowed input, `compute_strip_resident_enc_params` aims for eight strips per worker through `K = 1,024`, four through `8,192` and two above that. It clips the group to the available full strips and handles a partial strip separately.

A worker also has a scratch stripe. The number of workers is limited to keep the working set down.

For `K ≤ 32`, an attached plan supplies the direct map `W`. The encoder selects this path if it borrows input, has more than one worker, has `K < 12` or `S < 1,024`, or caches fewer than `K` repair supports. Otherwise the full table can be preferable even at these sizes.

The direct path copies the sources unless borrowing was requested. It skips the ordinary intermediate table but still solves any special tail at initialization. Multiplication by a coefficient of one becomes XOR, and a zero coefficient skips the source.

Separately, a plan can cache dense coefficients for up to the first four repairs at **any** `K`. For a few missing originals, [the direct decoder](docs/USAGE.md#when-can-i-reuse-a-plan) can invert a matrix of at most 4 × 4 and form the missing outputs directly. Ineligible cases use the general solver.

</details>

### Where does the working memory come from?

The C caller supplies 64-byte-aligned arenas. The [layout planner](codec/v3/wh3_internal.hpp) tracks which buffers must coexist and lets others share space. For example, temporary storage for building a binary matrix can be reused after the solver has compiled the maps it needs.

During packet processing the native library uses this memory and bounded stack frames. It makes **no heap allocations on the hot path**.

The C++ wrapper allocates at initialization. Your executor, language bindings and network buffers have their own costs.

An [external decoder output](docs/USAGE.md#can-i-give-the-decoder-my-output-buffer) needs `K × S` bytes even with a short final original. Reserving space there avoids a separate packet copy on input. The decoder can still move packets internally to recover in place.

## Who runs the workers?

**Your application owns the threads.** By default Wirehair runs on the calling thread. To share the work, supply [`WirehairV3Exec`](include/wirehair/wirehair_v3.h) with a synchronous `parallel_for` callback and a limit of 1 to 63 workers.

The callback receives a task count and a function. Run each task index exactly once and finish all of them before returning.

The codec can reuse the scratch memory immediately. Calling back into the active handle from a task is unsafe.

Independent strips make good tasks because they write disjoint byte ranges. One task may handle several strips. During batch emission, workers can instead own different packets or work on different packets within the same small group of strips.

<details>
<summary>Why might 63 workers receive only eight tasks?</summary>

With 1,408-byte packets, there are 22 strips. [`effective_strip_workers`](codec/v3/wh3_pencil_solver.cpp) limits the number of workers for an ordinary strip solve. These are the calculated counts with a requested limit of 63.

| Sources | Encoder table solve | Decoder strip solve |
| ---: | ---: | ---: |
| 1,024 | 8 | 8 |
| 4,096 | 22 | 8 |
| 16,384 | 22 | 22 |
| 262,144 | 22 | 11 |

For up to 32 strips, the small-message limit is eight workers through `K = 1,024` on encode and `K = 4,096` on decode. Above 32 strips those cases cap workers at `ceil(strips / 4)`. For `K > 65,536` and at most 32 strips, the decoder caps workers at `ceil(strips / 2)` to limit scratch space.

The planner also drops workers if that leaves the same maximum number of ordinary strips per worker. With 22 strips and a limit of ten, both ten and eight workers need up to three strips each. A single strip needs only one worker for the strip solve.

The ordinary range splitter gives a special tail the weight of four extra strips when several workers run. Other work, such as generating supports, forming a slab or doing a direct solve, uses separate scheduling rules.

</details>

The [benchmark pool](bench/Wh3Bench.cpp) keeps worker threads alive across submissions. The calling thread takes tasks too. It waits for all tasks in the current submission before returning.

On Linux the benchmark also pins workers to CPUs. Applications choose their own placement and synchronization. The [Go](bindings/go/README.md), [Rust](bindings/rust/README.md) and [Python](bindings/python/README.md) bindings supply their own pools.

<details>
<summary>What does one batch look like to a thread pool?</summary>

Take `K = 65,536`, `S = 4,096` and eight workers. Use a default plan with seed 0, build the ordinary encoder table and ask for the first 4,096 repairs in one `emit_range`. All the supports fit in the plan's prefix cache.

The table row for one strip is `72,240 × 64 = 4,623,360` bytes. Eight tasks working on eight different strips would touch rows spanning over 35 MiB. [`emit_wave_shared_l3_worker`](codec/v3/wh3_pencil_solver.cpp) lets the tasks share four rows at a time.

```text
Submission       Strips      Bytes per repair     Repairs per task
     0             0–3             0–255                512
     1             4–7           256–511                512
     …              …                …                   …
    15            60–63         3840–4095               512
```

Each of the **16 submissions** has eight tasks. Task 0 writes the indicated bytes of packet IDs 65,536–66,047. Task 1 takes IDs 66,048–66,559, and so on.

The pool waits after each four-strip group. This costs synchronization but reduces the range of the table competing for cache at one time. For the opening example, the 1,408-byte packets are too short to trigger this grouping.

</details>

## Which kernel runs?

The [CMake build](codec/v3/CMakeLists.txt) compiles the portable core and specialized kernels as separate objects. It limits instruction sets per object and disables link-time optimization across them. The [dispatcher](codec/v3/kernels/wh3_kernels_scalar.cpp) selects from backends present in the build and supported on the host.

The table shows the main operations on a **64-byte strip**. Vector widths describe individual registers. Even a 128-bit backend can process a strip in four pieces.

| Backend | Register | Binary panels | Ordinary chain product |
| --- | ---: | --- | --- |
| [`AVX512_GFNI`](codec/v3/kernels/wh3_kernels_avx512_gfni.cpp) | 512 bits | GFNI | Wide carry-less products and GFNI maps |
| [`AVX512`](codec/v3/kernels/wh3_kernels_avx512.cpp) | 512 bits | `VPSHUFB` | Eight 128-bit `PCLMULQDQ` operations |
| [`AVX2_GFNI`](codec/v3/kernels/wh3_kernels_avx2_gfni.cpp) | 256 bits | GFNI | Eight 128-bit `PCLMULQDQ` operations |
| [`AVX2`](codec/v3/kernels/wh3_kernels_avx2.cpp) | 256 bits | `VPSHUFB` | Eight 128-bit `PCLMULQDQ` operations |
| [`SSSE3`](codec/v3/kernels/wh3_kernels_ssse3.cpp) | 128 bits | `PSHUFB` | Eight 128-bit `PCLMULQDQ` operations |
| [`NEON_SHA3`](codec/v3/kernels/wh3_kernels_neon_sha3.cpp) | 128 bits | `TBL` | 64-bit `PMULL` and three-input `EOR3` |
| [`NEON_PMULL`](codec/v3/kernels/wh3_kernels_neon_pmull.cpp) | 128 bits | `TBL` | 64-bit `PMULL` and `PMULL2` |
| [`NEON`](codec/v3/kernels/wh3_kernels_neon.cpp) | 128 bits | `TBL` | Byte-sliced Karatsuba with `vmull_p8` |
| [`WASM_SIMD128`](codec/v3/kernels/wh3_kernels_wasm_simd128.cpp) | 128 bits | `i8x16.swizzle` | Nibble tables, lane shifts and XOR |
| [`Scalar`](codec/v3/kernels/wh3_kernels_scalar.cpp) | Portable | Byte lookup | Four-bit polynomial windows |

<details>
<summary>Which features does automatic selection check?</summary>

**x86-64** selection tries the five x86 rows in table order. The core reads CPUID and checks OS support for saving vector state using `OSXSAVE` and `XGETBV` before enabling AVX or AVX-512. All five paths require `PCLMULQDQ`.

- `SSSE3` also requires SSE4.1.
- Both AVX2 paths require AVX2. The GFNI variant adds GFNI.
- Both AVX-512 paths require AVX2, POPCNT and AVX-512 F, DQ, BW and VL. The GFNI variant adds both GFNI and VPCLMULQDQ.

On **AArch64**, Linux and Android use hardware capability bits when available. Apple platforms use `sysctlbyname`.

The baseline NEON code can multiply byte polynomials without the optional 64-bit PMULL instructions. The PMULL specialization requires that extension, and only the SHA3 specialization uses `EOR3`. It requires both features.

For **WebAssembly**, choose a module the runtime can load. A module built with SIMD instructions needs a SIMD-capable runtime even if you intend to request scalar execution.

The [build script](scripts/build_wasm.sh) produces scalar and SIMD variants. Relaxed SIMD is a separate build option.

**Portable fallback.** Automatic selection uses scalar code when no eligible vector path is available. Big-endian hosts use the scalar implementation with explicit little-endian word access.

</details>

Use `wirehair_v3_active_isa_name(WirehairV3Isa_Auto)` to ask what the host would select. With an attached plan, `Auto` inherits the plan's backend. A handle can request another available backend explicitly.

The name query returns `NULL` for an unknown or unavailable override. Options validation returns `WirehairV3_UnsupportedIsa` for an unavailable backend and `WirehairV3_InvalidInput` for an out-of-range value. [The ISA audit](scripts/audit_isa.py) checks compiled objects for instructions outside their permitted sets.

## How much does SIMD help?

On a Threadripper 9980X, the [single-core ISA sweep](results/wh3_final_isa_9980x.csv) used the opening example's dimensions and 50% simulated loss. Full decode measured **1.07 GB/s** with scalar code and **3.95 GB/s** with AVX-512+GFNI.

The prepared batch emitter in the same rows measured **29.51 GB/s** with AVX-512 and **29.32 GB/s** with AVX-512+GFNI. Generating repairs from a solved table spends much of its time reading and XORing blocks. Measure the operation your application performs.

[Benchmark definitions and charts](BENCHMARKS.md) · [Configure the C API](docs/USAGE.md) · [Recover a packet by hand](codec_details.md) · [Math chapters](math_details.md)
