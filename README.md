# <img src="docs/logo.svg" alt="Wirehair logo" width="64" height="64" align="absmiddle">&nbsp; Wirehair — Fast Packet Recovery Without Retransmissions

**Wirehair lets you recover lost packets without asking for them again.**

Send a file as a stream of packets. If some disappear, keep sending fresh ones. Every receiver can lose different packets and still rebuild the same file.

Split a file into `1,000` packets and a receiver usually needs just `1,000` different packets to recover it, in any order. If it needs another, the sender simply makes one.

## How It Works

Imagine a repair packet made by mixing five blocks together. If you already have four of them, you can undo the mix and recover the fifth.

Now that recovered block helps unlock another packet. Then another. A chain reaction rebuilds most of the file using a fast bitwise operation called XOR.

**Here's the trick.** Wirehair arranges the mixes so the expensive math is confined to just `32` or `48` final checks. That stays tiny even when the file contains hundreds of thousands of packets.

Both sides share the same transfer settings, so a packet's `32`-bit ID tells the receiver which blocks went into the mix. [Explore the mathematics →](math.md)

## Where It's Useful

**Game patches and fleet updates**

Send one update to thousands of devices. Each loses different packets, yet one stream repairs them all. Against **RFC 6330 RaptorQ** ([`cberner/raptorq`](https://github.com/cberner/raptorq) and [`ursoid-tech/nanorq`](https://github.com/ursoid-tech/nanorq)), Wirehair decoded **2.0×–4.6× as fast** across `1,024–56,403` packets (`1,408 B`, `50%` loss) in under half the RAM.

**Satellite links and drone telemetry**

A retransmission costs another half-second on a satellite link with a `600 ms` round trip. Unlike fixed-rate **Reed-Solomon (`GF(256)` / Intel ISA-L)** (`255` data packets max), Wirehair handles up to `262,144` packets per block and keeps making repairs when loss worsens.

**Cloud storage and AI checkpoints**

Read chunks from several servers at once and rebuild the file as soon as enough arrive, without waiting on the slowest node. While **RFC 6330 RaptorQ** caps symbols below `64 KiB` (`65,535 B`), Wirehair supports chunks up to **`64 MiB`** and decoded `65,472 B` chunks **1.54×–4.05× as fast** (`50%` loss).

**Wi-Fi and cellular bonding**

Send different packets over both links so the receiver combines whatever arrives first. Compared with **Wirehair V2**, V3 encodes **1.75×–2.73× as fast** and decodes **1.48×–2.87× as fast** (`1,408 B`, `50%` loss) and ships alongside the V2 C API.

**Animated QR codes and one-way broadcasts**

Start scanning halfway through a transmission. Unlike **carousel file repetition**, where you wait for a file to loop around, each new frame carries a fresh repair packet until you have enough to finish.

## Wirehair V3 vs. RFC 6330 RaptorQ

![Wirehair V3 vs RFC 6330 RaptorQ](docs/charts/wh3_vs_raptorq.png)

With half the original packets missing, Wirehair recovered data at up to **5.34 GB/s on one CPU core** (encoding at up to **5.47 GB/s**). It outperformed both RaptorQ implementations at every packet count they shared in this `1,408 B`, `50%`-loss test. [Full benchmarks →](BENCHMARKS.md)

- **Speed** is how much original data one CPU core processes each second (`1 GB/s = 10^9 B/s`).
- **Overhead** is how many extra packets a receiver needs.
- **Memory** is estimated live decoder RAM against the file size — for example, `1.1×` means `10%` extra RAM.

## Why Developers Pick It

- **Wide size range & efficiency:** `2`–`262,144` packets per block and `7 B`–`64 MiB` per packet (unpadded tails), recovering at the original count in `~99.99998%` of `150,000,000` trials ([`math.md`](math.md)).
- **Fast on x86-64 & ARM64:** Automatic CPU dispatch on Intel/AMD, Apple Silicon, and Linux ARM64 with bit-identical output.
- **Zero hot-path allocations:** Runs inside caller buffers (`0` dynamic allocations) with zero wire padding.
- **Existing Wirehair applications:** V3 (`<wirehair/wirehair_v3.h>`) ships alongside the full V2 C API (`<wirehair/wirehair.h>`).
- **Permissive BSD 3-Clause & bindings:** C99 / C++20 library plus **[Rust](bindings/rust/)**, **[Go](bindings/go/)**, and **[Python](bindings/python/)** packages for commercial apps, games, and servers.

## Quick Start

Build and test (CMake 3.15+ and C++20; add `-DBUILD_SHARED_LIBS=ON` for a shared library):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
(cd build && ctest --output-on-failure)
```

Recover a `1 MB` message after dropping every other original packet:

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
  uint8_t *msg = (uint8_t*)malloc((size_t)len), *out = (uint8_t*)malloc((size_t)len), pkt[1408];
  void *eraw = NULL, *draw = NULL, *ea = NULL, *da = NULL;
  WirehairV3Descriptor d;
  WirehairV3Requirements er, dr;
  WirehairV3Encoder* enc = NULL;
  WirehairV3Decoder* dec = NULL;
  WirehairV3Result r = WirehairV3_InvalidInput;
  uint32_t nb = 0u, id = 0u;
  uint64_t got = 0u;
  int rc = 1;

  if (!msg || !out) goto done;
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
  if (r == WirehairV3_Success && (r = wirehair_v3_decoder_recover(dec, out, len, &got)) == WirehairV3_Success &&
      got == len && memcmp(msg, out, (size_t)len) == 0) {
    printf("Recovered %llu bytes via %s\n", (unsigned long long)got, wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
    rc = 0;
  }
done:
  if (rc != 0) fprintf(stderr, "Wirehair V3 error: %s\n", wirehair_v3_result_string(r));
  free(eraw); free(draw); free(msg); free(out);
  return rc;
}
```

> **For production:** Wirehair supports zero-copy receive, reusable encoding plans, and multi-core processing. Use an integrity-checked transport to detect damaged packets. See the [C API](include/wirehair/wirehair_v3.h).

- **[BENCHMARKS.md](BENCHMARKS.md)** — x86-64, ARM64 (M5 Max & Neoverse-V2), multi-core, memory, and RaptorQ / V2 tables.
- **[math.md](math.md)** & **[math_details.md](math_details.md)** — 5-minute overview and full derivations (`docs/math/`).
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
- **Prior Generations:** Original Wirehair V1 and Wirehair V2 (`catid/wirehair`, Christopher A. Taylor, BSD 3-Clause).
