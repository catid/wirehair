# <img src="docs/logo.svg" alt="Wirehair logo" width="64" height="64" align="absmiddle">&nbsp; Wirehair — High-Speed Rateless Fountain Code

**Wirehair is a high-speed rateless fountain code (erasure coding without retransmissions) for C99, C++20, Rust, Go, and Python.** Split a message into $`K`$ packets (`2`–`262,144` packets, `7 B`–`64 MiB` each), generate repair packets on demand, and recover the original data — usually as soon as $`K`$ distinct packets arrive in any order.

![Wirehair fountain code animation: data blocks streaming across a lossy network with repair symbols filling in missing blocks](docs/charts/wirehair_fountain_demo.gif)

## How It Works

From a shared session seed and each packet's `32`-bit ID, each repair packet XORs just `5` or `6` intermediate blocks alongside compact binary and heavy check rows — requiring zero out-of-band generator matrices or coordination packets. Sparse XOR peeling handles most of the decoding work in linear time. **The key trick** confines the expensive arithmetic to `32` or `48` dense check rows, even when a message contains hundreds of thousands of packets, and solves that core as a binary matrix pencil over $`\mathbb{F}_{2^{64}}`$ instead of $`\mathbb{F}_{2^8}`$ byte tables.

Byte-field ($`\mathbb{F}_{2^8}`$) fountain codes often need an extra repair packet in roughly **`~0.4%`** of exact-$`K`$ trials (matching the $`1/256 \approx 0.39\%`$ rank-deficit heuristic for a random $`\mathbb{F}_{2^8}`$ dense core, within IETF RFC 6330 §5.8's $`\le 1\%`$ average failure ceiling at exact $`K'`$). Earlier **Wirehair V2** measured **`0.37%`** (`4 / 1,088` trials with `1,280 B` packets), and both **RFC 6330 RaptorQ** implementations ([`ursoid-tech/nanorq`](https://github.com/ursoid-tech/nanorq) and [`cberner/raptorq`](https://github.com/cberner/raptorq)) measured **`0.28%`** (`3 / 1,065` deterministic recovery trials) in our shootout. **Wirehair V3** recorded `33` misses in `150,000,000` Monte Carlo trials — **`~0.000022%`** ($`2.20 \times 10^{-7}`$, or about **1 in 4.5 million**, over four orders of magnitude lower across those observed campaigns) — and **`0 / 1,080`** deterministic recovery trials in the shootout. Additional independent repair packets resolve rare rank deficits. [Explore the mathematics →](math.md) · [Lean 4 proofs (18 theorems) →](proofs/wirehair_v3_bounds/README.md)

## Where It's Useful

**Multicast game patches and fleet OTA updates**

Broadcast one repair stream to thousands of endpoints experiencing independent packet loss without NACK storms or per-client retransmission state. Against **RFC 6330 RaptorQ** ([`cberner/raptorq`](https://github.com/cberner/raptorq) and [`ursoid-tech/nanorq`](https://github.com/ursoid-tech/nanorq)), Wirehair decoded **2.1×–4.6× as fast** across $`K = 1{,}024\text{–}56{,}403`$ (`1,408 B` UDP MTU payloads, `50%` loss) in under half the decoder RAM.

**High-RTT satellite links and drone telemetry**

Avoid `600 ms` ARQ round-trip stalls by pacing continuous forward repair packets alongside live telemetry or media blocks. Unlike fixed-rate **Reed-Solomon (`GF(256)` / Intel ISA-L)** (`255` packets max per codeword), Wirehair scales up to `262,144` packets per block and emits fresh repairs on the fly whenever channel loss spikes.

**Distributed object storage and AI checkpoint fan-in**

Read stripes in parallel from multiple storage nodes and reconstruct — usually after $`K`$ distinct chunks arrive — cutting tail-latency stragglers. Whereas **RFC 6330 RaptorQ** caps symbol sizes at `65,535 B` ($`\lt 64\text{ KiB}`$), Wirehair supports chunks up to **`64 MiB`** and decoded `65,472 B` blocks **1.55×–4.70× as fast** (`50%` loss).

**Multi-path Wi-Fi and cellular UDP bonding**

Stripe distinct fountain packets across Wi-Fi and 5G/LTE simultaneously so the receiver reconstructs — usually after $`K`$ distinct packets arrive across the combined paths — avoiding the `2×` bandwidth waste of full-stream duplication and the stall of active-passive failover. Across the single-thread release grid and RaptorQ shootout (`1,408 B` MTU, `50%` loss), one x86-64 core sustains **3.74–5.76 GB/s** cold encode and **3.08–5.60 GB/s** full decode over $`K = 64\text{–}4{,}096`$, while one ARM64 Neoverse-V2 core (`NEON_SHA3`) sustains **1.64 / 1.61 GB/s** cold encode / full decode (**3.94 GB/s** warm encode on Apple M5 Max) at $`K = 1{,}024`$.

**Unidirectional broadcasts, data diodes, and animated QR streams**

Join an air-gapped optical or radio transmission mid-stream and finish without a backchannel once enough distinct frames are captured. Unlike **carousel file repetition**, where a receiver must wait for specific missed offsets to cycle back around, fresh repair frames give receivers another opportunity to recover missing information.

## Wirehair vs. RFC 6330 RaptorQ

Measured on an idle AMD Ryzen Threadripper 9980X (`Clang 20`, `PGO=OFF`, `AVX-512+GFNI`). See the [benchmark methodology](BENCHMARKS.md) for full configurations, multi-core scaling, ARM64 results, and source CSVs.

![Wirehair vs RFC 6330 RaptorQ](docs/charts/wh3_vs_raptorq.png)

At `50%` original-packet loss (`1,408 B` UDP MTU payloads, single CPU core, `PGO=OFF`), Wirehair reaches **5.49 GB/s** cold encode and **5.19 GB/s** full end-to-end decode in the shootout (**5.76 / 5.60 GB/s** on the release grid), outperforming both RFC 6330 RaptorQ engines at every shared block count for $`K \ge 256`$ while holding live decoder RAM at `1.08×–1.14×` for $`K \ge 1{,}024`$. [Full benchmarks →](BENCHMARKS.md)

- **Throughput (`GB/s` = $`10^9`$ `B/s`):** Original message bytes (`K * S`) processed per second on one CPU core, including encoder/decoder setup.
- **Overhead (`K + 0`):** Extra packets beyond $`K`$ needed to decode (`0` extra packets across all `60` throughput cells and all `1,080` deterministic recovery trials in the shootout for Wirehair).
- **Decoder RAM (`×` message size):** Live decoder workspace divided by `K * S` (`1.09×` = `+9%` arena overhead beyond the output buffer).

## API and platform support

- **C99** · [`wirehair_v3.h`](include/wirehair/wirehair_v3.h) exposes 26 functions under `WIREHAIR_3.0`. Zero-initialize the options or pass `NULL`. The codec uses caller-owned, 64-byte-aligned arenas and makes no hot-path heap allocations.
- **C++20** · The header-only [`wirehair.hpp`](include/wirehair/wirehair.hpp) wrapper manages aligned arenas, accepts `std::span` and returns status codes without exceptions. Its `ReservedSlot` automatically aborts an uncommitted reservation. The core builds with `-fno-exceptions -fno-rtti -fno-lto`.
- **Bindings** · [Rust](bindings/rust/), [Go](bindings/go/) and [Python](bindings/python/) share the same packet format and reusable plans.
- **SIMD** · Auto dispatch selects among AVX-512 and AVX2 with or without GFNI, SSSE3, ARM64 `NEON`, `NEON_PMULL`, `NEON_SHA3` and portable scalar code. Only `WirehairV3Isa_NEON_SHA3` uses `EOR3` and requires both PMULL and SHA3. A valid explicit override that the build or host cannot run returns `WirehairV3_UnsupportedIsa`.
- **Parallelism** · Bind a synchronous executor at initialization for up to 63 workers. Release builds keep individual worker frames below 12 KiB and the decoder’s phase-4 dispatch frame below 5 KiB. Allow stack space for nested calls and your executor.

## Quick Start

Build with CMake 3.15+ and a C++20 compiler. Add `-DBUILD_SHARED_LIBS=ON` for a shared library.

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
(cd build && ctest --output-on-failure)
```

This C99 example drops every other original packet, then reads the recovered 1 MB message directly from the decoder arena.

```c
#include <wirehair/wirehair_v3.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* align64(size_t n, void** raw) {
  *raw = malloc(n + 64u);
  return *raw ? (void*)(((uintptr_t)*raw + 63u) & ~(uintptr_t)63u) : NULL;
}

int main(void) {
  const uint64_t len = 1000000u; /* 711 packets (last = 320 B, unpadded) */
  uint8_t *msg = (uint8_t*)malloc((size_t)len), pkt[1408];
  const void* out = NULL;
  void *eraw = NULL, *draw = NULL, *ea = NULL, *da = NULL;
  WirehairV3Descriptor d;
  WirehairV3Requirements er, dr;
  WirehairV3Encoder* enc = NULL;
  WirehairV3Decoder* dec = NULL;
  WirehairV3Result r = WirehairV3_Success;
  uint32_t nb = 0u, id = 0u;
  uint64_t got = 0u;
  int rc = 1;

  if (!msg) goto done;
  for (size_t i = 0; i < (size_t)len; ++i) msg[i] = (uint8_t)(i * 131u + 17u);
  if ((r = wirehair_v3_descriptor_init(&d, WIREHAIR_V3_PROFILE_DEFAULT, len, 1408u, 1u)) != WirehairV3_Success ||
      (r = wirehair_v3_encoder_requirements(&d, NULL, &er)) != WirehairV3_Success ||
      (r = wirehair_v3_decoder_requirements(&d, NULL, &dr)) != WirehairV3_Success ||
      !(ea = align64((size_t)er.arena_bytes, &eraw)) || !(da = align64((size_t)dr.arena_bytes, &draw)) ||
      (r = wirehair_v3_encoder_init(&d, msg, NULL, ea, (size_t)er.arena_bytes, &enc)) != WirehairV3_Success ||
      (r = wirehair_v3_decoder_init(&d, NULL, da, (size_t)dr.arena_bytes, &dec)) != WirehairV3_Success) goto done;

  for (id = 0u; id < UINT32_MAX; ++id) {
    if (id < er.block_count && (id & 1u) == 0u) continue; /* Drop every other original packet */
    if ((r = wirehair_v3_encoder_emit_packet(enc, id, pkt, sizeof(pkt), &nb)) != WirehairV3_Success) goto done;
    if ((r = wirehair_v3_decoder_push_packet(dec, id, pkt, nb)) == WirehairV3_Success) break;
    if (r != WirehairV3_NeedMore) goto done;
  }
  if (r == WirehairV3_Success && (r = wirehair_v3_decoder_message_view(dec, &out, &got)) == WirehairV3_Success &&
      got == len && memcmp(msg, out, (size_t)len) == 0) {
    printf("Recovered %llu bytes via %s\n", (unsigned long long)got, wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
    rc = 0;
  }
done:
  if (rc != 0) {
    if (r != WirehairV3_Success) fprintf(stderr, "%s\n", wirehair_v3_result_string(r));
    else fputs(!msg || !ea || !da ? "Allocation failed\n" : "Recovery mismatch\n", stderr);
  }
  free(eraw); free(draw); free(msg);
  return rc;
}
```

### Sending repairs in batches

Both encoder initializers consume the message before returning. For repeated messages with the same profile, block count and seed, compile a `WirehairV3EncoderPlan` once and call `wirehair_v3_encoder_init_with_plan` for each message. Keep the plan alive while its encoders are in use.

Use `wirehair_v3_encoder_emit_range` for consecutive IDs or `wirehair_v3_encoder_emit_repairs` for a list of IDs in transmission order. Each ID must be at least `K`. A stride of zero packs packets together. A larger stride leaves space for framing and preserves the padding. Reserve `count * stride` bytes using the effective stride.

```cpp
#include <wirehair/wirehair.hpp>

// Write 16 repairs into 1,440-byte slots for a 1,408-byte payload.
wirehair::Result send_batch(const wirehair::Encoder& encoder, uint32_t first_id,
                            std::span<uint8_t> slots) noexcept {
    return encoder.emit_range(first_id, 16, slots, 1440);
}
```

### Receiving without a copy

Use `reserve_slot` to receive directly into decoder storage. Call `commit_slot` on a valid packet or `abort_slot` to cancel. After staging a batch, call `try_decode`. For caller-owned output, size the buffer with `wirehair_v3_external_output_bytes` and set `use_external_output` when sizing the arena. Supply the buffer and its capacity at initialization. After success, `message_view` borrows the exact message until the arena or output is reused. Settle outstanding systematic reservations before taking the view.

Check packet integrity in the transport. `WirehairV3_NeedMore` asks for additional independent packets. Inconsistent surplus equations latch `WirehairV3_CorruptPayload` until you reinitialize the decoder. A conflicting duplicate or a packet that disagrees with the decoded message returns `WirehairV3_DuplicateConflict` and leaves the recovered data intact.

## Further reading

- **[BENCHMARKS.md](BENCHMARKS.md)** — x86-64, ARM64 (Apple M5 Max & Linux Neoverse-V2), multi-core scaling, zero-copy memory, and RFC 6330 RaptorQ shootout tables.
- **[math.md](math.md)**, **[math_details.md](math_details.md)** & **[proofs/](proofs/wirehair_v3_bounds/README.md)** — 5-minute overview, full derivations (`docs/math/`), and `18` machine-checked Lean 4 theorems.
- **[Whitepaper / Defensive Prior Art](docs/papers/01_block_tower_storage_fec.pdf)** ([Zenodo DOI 10.5281/zenodo.25497474](https://doi.org/10.5281/zenodo.25497474), [Markdown](docs/papers/01_block_tower_storage_fec.md), [LaTeX](docs/papers/01_block_tower_storage_fec.tex)) — `38`-page block fountain, tower-FFT, and distributed storage erasure-coding technical whitepaper and open defensive publication (`INV-W1..W3`, `INV-C1..C3`, `INV-L1..L3`).
- **[bindings/](bindings/)** — **[Rust](bindings/rust/)**, **[Go](bindings/go/)**, **[Python](bindings/python/)**, CMake (`wirehair::wirehair`), and `pkg-config`.

## Credits, Prior Art & References

Software created and maintained by **Christopher A. Taylor** (`catid/wirehair`, `<mrcatid@gmail.com>`) and released under the **BSD 3-Clause License**. Please reach out if you need support or would like to collaborate on a project.

Wirehair V3 builds on foundational work in erasure coding, binary linear algebra, unbiased sampling, and symmetric cryptography:

- **LT & Fountain Codes:** M. Luby, *"LT Codes,"* *Proc. 43rd Annual IEEE Symposium on Foundations of Computer Science (FOCS 2002)*, pp. 271–280, 2002.
- **Raptor Codes & Inactivation Decoding:** A. Shokrollahi, *"Raptor Codes,"* *IEEE Transactions on Information Theory*, vol. 52, no. 6, pp. 2551–2567, 2006; M. Luby, A. Shokrollahi, M. Watson, and T. Stockhammer, *IETF RFC 5053*, 2007; M. Luby, A. Shokrollahi, M. Watson, T. Stockhammer, and L. Minder, *"RaptorQ Forward Error Correction Scheme for Object Delivery,"* *IETF RFC 6330*, 2011. Benchmarked against [`cberner/raptorq`](https://github.com/cberner/raptorq) and [`ursoid-tech/nanorq`](https://github.com/ursoid-tech/nanorq).
- **Unbiased Without-Replacement Sampling:** J. Bentley and R. Floyd, *"Programming Pearls: A Sample of Brilliance,"* *Communications of the ACM*, vol. 30, no. 9, pp. 754–757, 1987; D. Lemire, *"Fast Random Integer Generation in an Interval,"* *ACM Transactions on Modeling and Computer Simulation*, vol. 29, no. 1, article 3, pp. 1–12, 2019.
- **Method of Four Russians (M4RI):** V. L. Arlazarov, E. A. Dinic, M. A. Kronrod, and I. A. Faradžev, *"On Economical Construction of the Transitive Closure of a Directed Graph,"* *Soviet Mathematics Doklady*, vol. 11, no. 5, pp. 1209–1210, 1970; G. V. Bard, *"Accelerating Cryptanalysis with the Method of Four Russians,"* IACR Cryptology ePrint Archive, Report 2006/251, 2006 (and *Algebraic Cryptanalysis*, Springer, 2009); M. Albrecht, G. Bard, and W. Hart, *"Algorithm 898: Efficient Multiplication of Dense Matrices over GF(2),"* *ACM Transactions on Mathematical Software*, vol. 37, no. 1, article 9, pp. 1–14, 2010.
- **Matrix Pencils, Krylov Algebra & Batch Inversion:** F. R. Gantmacher, *The Theory of Matrices*, Vol. 2, Ch. XII (*"Singular Pencils of Matrices"*), Chelsea Publishing, 1959; D. H. Wiedemann, *"Solving Sparse Linear Equations over Finite Fields,"* *IEEE Transactions on Information Theory*, vol. 32, no. 1, pp. 54–62, 1986; D. Coppersmith, *"Solving Homogeneous Linear Equations over GF(2) via Block Wiedemann Algorithm,"* *Mathematics of Computation*, vol. 62, no. 205, pp. 333–350, 1994; P. L. Montgomery, *"Speeding the Pollard and Elliptic Curve Methods of Factorization,"* *Mathematics of Computation*, vol. 48, no. 177, pp. 243–264, 1987; R. Lidl and H. Niederreiter, *Finite Fields*, 2nd ed., Cambridge University Press, 1997.
- **Finite-Field Arithmetic & Carry-Less Multiplication:** A. Karatsuba and Yu. Ofman, *"Multiplication of Many-Digital Numbers by Automatic Computers,"* *Doklady Akademii Nauk SSSR*, vol. 145, pp. 293–294, 1962; M. O. Rabin, *"Probabilistic Algorithms in Finite Fields,"* *SIAM Journal on Computing*, vol. 9, no. 2, pp. 273–280, 1980; S. Gueron and M. E. Kounavis, *Intel Carry-Less Multiplication Instruction and its Usage for Computing the GCM Mode*, Intel Corporation, rev. 2.02, 2014; ARM Limited, *Arm Architecture Reference Manual for A-profile Architecture (ARMv8.0-A)*.
- **Deterministic sampling (SipHash-2-4):** J.-P. Aumasson and D. J. Bernstein, *"SipHash: A Fast Short-Input PRF,"* *INDOCRYPT 2012*, LNCS 7668, pp. 489–508, 2012.
- **Prior Generations:** Original Wirehair V1 and Wirehair V2 (`catid/wirehair`, Christopher A. Taylor, BSD 3-Clause; historical code archived on branch `archive/wirehair-v1-v2`).
