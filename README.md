# <img src="docs/logo.svg" alt="Wirehair logo" width="64" height="64" align="absmiddle">&nbsp; Wirehair — Fast Packet Recovery Without Retransmissions

**Wirehair** turns any file or message (`2` to `262,144` packets, `7 B` to `64 MiB` each) into an endless on-demand stream of interchangeable recovery packets. Receivers rebuild the exact original bytes as soon as they collect enough packets in any arrival order (`~99.99998%` on the exact original packet count, or typically `1–2` extra packets in the rare remainder) — with zero waiting for acknowledgments or retransmission round-trips.

---

## Where It's Useful

Every comparison below comes from verified end-to-end benchmarks ([**BENCHMARKS.md**](BENCHMARKS.md)) using four plain-English metrics:
- **Encode / Decode Speed (`GB/s`):** How fast one CPU core (`10^9 B/s`) creates recovery packets or rebuilds lost data (higher is better).
- **Packet Overhead (`%` / extra packets):** How many extra packets beyond the original packet count `K` a receiver needs to finish (`0` extra packets = `0%` overhead).
- **Working Memory (`×` message size):** Live RAM used per active transfer relative to the message itself (`1.00×` = message buffer only; lower lets a server or client hold more transfers at once).
- **Zero-RTT Window Size (`K`):** How many packets fit in one transfer window that recovers in a single forward pass without waiting for sender ACKs.

### 1. Game Patches, Live Multicast & Fleet Updates
When one server pushes an update to `10,000` players or edge nodes over Wi-Fi or WAN multicast, every receiver drops *different* packets. Retransmitting individual missing chunks triggers an ACK storm; streaming interchangeable Wirehair packets lets every receiver finish as soon as it catches any `K` packets.
- **Closest well-known codec:** **RFC 6330 RaptorQ** ([`cberner/raptorq`](https://github.com/cberner/raptorq) in Rust, [`ursoid-tech/nanorq`](https://github.com/ursoid-tech/nanorq) in C) — the IETF broadcast/multicast standard.
- **Verified Wirehair V3 advantage (`1` core, `1,408 B` UDP packets, `50%` packet loss, `K = 1,024–56,403`):** **3.26×–4.41× faster encode** and **3.53×–4.62× faster decode** than `cberner/raptorq` (**1.80×–2.41×** / **2.02×–2.59×** faster than `nanorq`), peaking at **5.47 GB/s** encode (`264 µs` for `1.44 MB`) and **5.34 GB/s** decode (`270 µs`), while cutting live decoder RAM to **1.08×–1.13×** of the message size (vs. **2.73×–2.77×** for `nanorq` and **4.13×–4.28×** for `cberner/raptorq`) with **`0` extra packets (`100.00%` exact-`K` recovery)** across all `60` shootout cells.

### 2. Satellite, Drone, Maritime & High-Latency UDP Links
On a `600 ms` geostationary hop, radio telemetry link, or lossy cross-ocean tunnel, waiting for retransmission round-trips stalls throughput, and loss spikes are impossible to predict ahead of time.
- **Closest well-known codec:** **Fixed-Rate Byte-Field Reed-Solomon (e.g., `GF(256)` RS / Intel ISA-L)** — traditional fixed-parity block coding.
- **Verified Wirehair V3 advantage:** Standard byte-field Reed-Solomon caps a single block at `<= 255` data packets (`data + parity <= 255–256` over `GF(256)`) and locks in a fixed parity budget up front — if link loss spikes above that budget, the block fails. Wirehair V3 protects up to **`262,144` packets in a single window** (`> 1,000×` a byte-field RS block and **`4.65×`** RFC 6330 RaptorQ's `56,403`-packet ceiling), generates new packets on demand across `32`-bit IDs, and holds **3.38–4.62 GB/s** single-core decode (`K = 256–4,096`, `1,408 B`) even under **`99%` packet loss** (retaining **85.5%–100.0%** of `10%`-loss speed across `K = 64–262,144`).

### 3. Cloud Object Striping, AI Checkpoints & Straggler-Free Storage
Distributing multi-hundred-megabyte container layers, ML weight shards, or database snapshots across busy nodes often stalls on the slowest storage server or congested rack link. Writing or requesting slightly more Wirehair chunks than `K` lets readers finish from whichever `K` chunks arrive first.
- **Closest well-known codec:** **RFC 6330 RaptorQ (`64 KiB` bulk symbols)**.
- **Verified Wirehair V3 advantage:** RFC 6330 limits chunk size to `65,535 B` (`16`-bit symbol length). Wirehair V3 handles exact unpadded chunks up to **`64 MiB`** (`67,108,864 B`), beats `cberner/raptorq` at max-aligned `65,472 B` (`K = 64–56,403`, `50%` loss) by **1.63×–3.51×** encode and **1.99×–4.05×** decode (**1.04×–2.31×** / **1.54×–2.66×** vs. `nanorq`) at just **1.00×–1.04×** decoder RAM for `K >= 1,024` (vs. **2.03×–2.09×** / **3.02×–3.08×**), and scales across `8` CPU threads (`65,536 B` chunks, `K = 64`, `50%` loss) to **27.09 GB/s** cold encode and **19.36 GB/s** full decode.

### 4. Multi-Path Wi-Fi + Cellular Bonding & Mesh Delivery
When an app bonds Wi-Fi, 5G, and Ethernet simultaneously, splitting traffic cleanly without head-of-line blocking is tricky. With Wirehair, each interface simply streams distinct packet IDs with zero per-packet coordination, and the receiver reconstructs the message the moment the combined count reaches `K`.
- **Closest well-known codec:** **Wirehair V2 (`WIREHAIR_2.0`)** — widely deployed in open-source UDP transports.
- **Verified Wirehair V3 advantage (`1` core, `1,408 B`, `50%` loss, `K = 64–60,000`):** **1.75×–2.73× faster cold encode** and **1.48×–2.87× faster full decode** than Wirehair V2 (up to **2.99×** / **4.08×** on `65,536 B` chunks), **`4.1×` larger block count** (`262,144` vs. `64,000`), and **`0` hot-path heap allocations** — while keeping the complete Wirehair V2 C API in the same library.

### 5. One-Way Broadcasts, Air-Gapped QR Loops & Data Diodes
For screen-to-camera animated QR transfers, stadium/IOT broadcasts, or hardware data diodes where receivers have **no return channel** and join mid-stream, every packet must help every listener equally.
- **Closest well-known codec:** **Carousel file repetition or RFC 6330 RaptorQ**.
- **Verified Wirehair V3 advantage:** Carousel loops waste bandwidth resending chunks a receiver already has, while Wirehair makes every fresh packet useful until completion — streaming pre-prepared repair batches at **28.07–39.13 GB/s** on a single core (`K = 64–4,096`, `1,408 B`, `50%` loss) and up to **177.57 GB/s** across `8` threads (`K = 4,096`).

---

## Wirehair V3 vs. RFC 6330 RaptorQ

![Wirehair V3 vs RFC 6330 RaptorQ](docs/charts/wh3_vs_raptorq.png)

On a single pinned CPU core (`1,408 B` UDP packets, `50%` packet loss, AMD Ryzen Threadripper 9980X with `AVX-512+GFNI` verified on all three codecs), Wirehair V3 reaches **5.47 GB/s** cold encode and **5.34 GB/s** full end-to-end decode — beating both `cberner/raptorq` and `nanorq` across every block size while scaling **`4.65×` beyond RFC 6330's `56,403`-packet ceiling** to `K = 262,144`. Live decoder memory stays at **1.08×–1.13×** of the message size for `K >= 1,024` (versus **2.73×–2.77×** for `nanorq` and **4.13×–4.28×** for `cberner/raptorq`); see **[BENCHMARKS.md](BENCHMARKS.md)** for full x86-64, ARM64 (Apple M5 Max & Linux Neoverse-V2), and multi-core benchmark tables.

---

## How It Works

Fixed-rate codes like Reed-Solomon run heavy lookup-table math across every packet and force you to pick a loss ceiling up front. Classic fountain codes remove the fixed ceiling, but still fall back on byte-by-byte finite-field tables when equations tangle together. Wirehair takes a faster shortcut:

- **Mix packets with plain XOR:** Each packet combines just `5` or `6` internal blocks chosen from a shared `32`-bit packet ID. Both sender and receiver derive the exact same recipe from the ID alone, so packets carry zero matrix headers.
- **Unwind almost the whole message at memory speed:** Whenever an equation has only one unknown block left, Wirehair solves it with a plain XOR and substitutes it into neighboring equations. A lightweight binary check layer keeps that chain reaction rolling through nearly every packet.
- **Save heavy math for the last `32` or `48` rows:** Only a tiny core of `32` or `48` stubborn equations ever needs finite-field algebra — whether the transfer has `100` packets or `262,144` packets. Solving that tiny sliver over `64`-bit CPU words delivers RaptorQ-class reliability (`~99.99998%` exact-count recovery across `150,000,000` trials) at near-`memcpy` speed.

For exact equations, theorem proofs, and wire specifications, read the 5-minute overview in **[math.md](math.md)** or the full chapter derivations in **[math_details.md](math_details.md)**.

---

## Why Developers Pick It

- **Patent-free BSD-3-Clause:** Clean, permissive open-source license ready for commercial games, apps, servers, and embedded devices.
- **Fast out of the box on x86-64 & ARM64:** Automatic runtime CPU dispatch on Intel/AMD machines, Apple Silicon, and Linux ARM64 servers — producing bit-identical packets everywhere.
- **Zero runtime allocations & zero wire padding:** Runs strictly inside caller-provided memory buffers (`0` hot-path heap allocations) and sends exact packet lengths (`7 B` to `64 MiB`).
- **Drop-in Wirehair V2 compatibility:** Preserves the full `<wirehair/wirehair.h>` V2 C API alongside `<wirehair/wirehair_v3.h>` in one zero-dependency library.
- **First-party language bindings:** Native C99 / C++20 library plus self-contained **[Rust](bindings/rust/)**, **[Go](bindings/go/)**, and **[Python](bindings/python/)** bindings in [`bindings/`](bindings/).

---

## Quick Start

Build and run the test suite (requires CMake 3.15+ and a C++20 compiler; add `-DBUILD_SHARED_LIBS=ON` for a shared library):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
ctest --test-dir build --output-on-failure
```

Minimal C99 / C++20 example (`<wirehair/wirehair_v3.h>`) recovering a `1 MB` message across `50%` packet loss:

```c
#include <wirehair/wirehair_v3.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void* alloc64(size_t n, void** raw) {
    *raw = malloc(n + 64u);
    return *raw ? (void*)(((uintptr_t)*raw + 63u) & ~(uintptr_t)63u) : NULL;
}

int main(void) {
    const uint64_t msg_len = 1000000u; /* 711 packets (final packet = 320 B, unpadded) */
    const uint32_t pkt_len = 1408u;    /* Any block size from 7 B to 64 MiB */
    uint8_t *msg = (uint8_t*)malloc((size_t)msg_len), *out = (uint8_t*)malloc((size_t)msg_len);
    uint8_t pkt[1408];
    void *eraw = NULL, *draw = NULL, *ea = NULL, *da = NULL;
    WirehairV3Descriptor desc;
    WirehairV3Requirements er, dr;
    WirehairV3Encoder* enc = NULL;
    WirehairV3Decoder* dec = NULL;
    WirehairV3Result r = WirehairV3_InvalidInput;
    uint32_t nbytes = 0u, id = 0u;
    uint64_t recovered = 0u;
    int rc = 1;

    if (!msg || !out) goto done;
    for (size_t i = 0; i < (size_t)msg_len; ++i) msg[i] = (uint8_t)(i * 131u + 17u);
    if ((r = wirehair_v3_descriptor_init(&desc, WIREHAIR_V3_PROFILE_DEFAULT, msg_len, pkt_len, 1u)) != WirehairV3_Success ||
        (r = wirehair_v3_encoder_requirements(&desc, NULL, &er)) != WirehairV3_Success ||
        (r = wirehair_v3_decoder_requirements(&desc, NULL, &dr)) != WirehairV3_Success) goto done;
    if (!(ea = alloc64((size_t)er.arena_bytes, &eraw)) || !(da = alloc64((size_t)dr.arena_bytes, &draw))) goto done;
    if ((r = wirehair_v3_encoder_init(&desc, msg, NULL, ea, (size_t)er.arena_bytes, &enc)) != WirehairV3_Success ||
        (r = wirehair_v3_decoder_init(&desc, NULL, da, (size_t)dr.arena_bytes, &dec)) != WirehairV3_Success) goto done;

    for (id = 0u; id < UINT32_MAX; ++id) {
        if (id < er.block_count && (id & 1u) == 0u) continue; /* Simulate 50% packet loss */
        if ((r = wirehair_v3_encoder_emit_packet(enc, id, pkt, sizeof(pkt), &nbytes)) != WirehairV3_Success) goto done;
        if ((r = wirehair_v3_decoder_push_packet(dec, id, pkt, nbytes)) == WirehairV3_Success) break;
        if (r != WirehairV3_NeedMore) goto done;
    }
    if (r == WirehairV3_Success &&
        (r = wirehair_v3_decoder_recover(dec, out, msg_len, &recovered)) == WirehairV3_Success &&
        recovered == msg_len && memcmp(msg, out, (size_t)msg_len) == 0) {
        printf("Recovered %llu bytes via %s\n", (unsigned long long)recovered,
               wirehair_v3_active_isa_name(WirehairV3Isa_Auto));
        rc = 0;
    }
done:
    if (rc != 0) fprintf(stderr, "Wirehair V3 error: %s\n", wirehair_v3_result_string(r));
    free(eraw); free(draw); free(msg); free(out);
    return rc;
}
```

> **Production notes:** Pass `external_output_buf` (`>= K * block_bytes`) in `WirehairV3DecoderOptions` + `wirehair_v3_decoder_reserve_slot()` / `_commit_slot()` for zero-copy socket receive, `wirehair_v3_plan_init()` to share precompiled per-`K` plans across threads, and `exec.parallel_for` for multi-core encoding/decoding. Wirehair is a pure erasure codec without an internal MAC or CRC — carry the `32`-byte descriptor and packets inside an integrity-checked or authenticated transport frame (QUIC, DTLS, AEAD, or link CRC).

### Next Steps & Documentation

- **[BENCHMARKS.md](BENCHMARKS.md)** — Full x86-64, ARM64 (Apple M5 Max & Linux Neoverse-V2), multi-core, loss-stability, memory, and RaptorQ / V2 comparison tables and charts.
- **[math.md](math.md)** & **[math_details.md](math_details.md)** — 5-minute mathematical overview and complete four-chapter derivations (`docs/math/`).
- **[bindings/](bindings/)** — Idiomatic **[Rust](bindings/rust/)**, **[Go](bindings/go/)**, and **[Python](bindings/python/)** packages, plus CMake (`wirehair::wirehair`) and `pkg-config` (`wirehair`) integration.

---

## Credits, Prior Art & References

Software created and maintained by **Christopher A. Taylor** (`catid/wirehair`, `<mrcatid@gmail.com>`) and released under the **BSD 3-Clause License**. Please reach out if you need support or would like to collaborate on a project.

Wirehair V3 builds on foundational work in erasure coding, binary linear algebra, unbiased sampling, and symmetric cryptography:

- **LT & Fountain Codes:** M. Luby, *"LT Codes,"* *Proc. 43rd Annual IEEE Symposium on Foundations of Computer Science (FOCS 2002)*, pp. 271–280, 2002.
- **Raptor Codes & Inactivation Decoding:** A. Shokrollahi, *"Raptor Codes,"* *IEEE Transactions on Information Theory*, vol. 52, no. 6, pp. 2551–2567, 2006; M. Luby, A. Shokrollahi, M. Watson, and T. Stockhammer, *IETF RFC 5053*, 2007; M. Luby, A. Shokrollahi, M. Watson, T. Stockhammer, and L. Minder, *"RaptorQ Forward Error Correction Scheme for Object Delivery,"* *IETF RFC 6330*, 2011. Benchmarked against [`cberner/raptorq`](https://github.com/cberner/raptorq) and [`ursoid-tech/nanorq`](https://github.com/ursoid-tech/nanorq).
- **Unbiased Without-Replacement Sampling:** J. Bentley and R. Floyd, *"Programming Pearls: A Sample of Brilliance,"* *Communications of the ACM*, vol. 30, no. 9, pp. 754–757, 1987; D. Lemire, *"Fast Random Integer Generation in an Interval,"* *ACM Transactions on Modeling and Computer Simulation*, vol. 29, no. 1, article 3, pp. 1–12, 2019.
- **Method of Four Russians:** V. L. Arlazarov, E. A. Dinic, M. A. Kronrod, and I. A. Faradžev, *"On Economical Construction of the Transitive Closure of a Directed Graph,"* *Soviet Mathematics Doklady*, vol. 11, no. 5, pp. 1209–1210, 1970; G. V. Bard, *"Accelerating Cryptanalysis with the Method of Four Russians,"* IACR Cryptology ePrint Archive, Report 2006/251, 2006 (and *Algebraic Cryptanalysis*, Springer, 2009); M. Albrecht, G. Bard, and W. Hart, *"Algorithm 898: Efficient Multiplication of Dense Matrices over GF(2),"* *ACM Transactions on Mathematical Software*, vol. 37, no. 1, article 9, pp. 1–14, 2010.
- **Matrix Pencils, Krylov Algebra & Batch Inversion:** F. R. Gantmacher, *The Theory of Matrices*, Vol. 2, Ch. XII (*"Singular Pencils of Matrices"*), Chelsea Publishing, 1959; D. H. Wiedemann, *"Solving Sparse Linear Equations over Finite Fields,"* *IEEE Transactions on Information Theory*, vol. 32, no. 1, pp. 54–62, 1986; D. Coppersmith, *"Solving Homogeneous Linear Equations over GF(2) via Block Wiedemann Algorithm,"* *Mathematics of Computation*, vol. 62, no. 205, pp. 333–350, 1994; P. L. Montgomery, *"Speeding the Pollard and Elliptic Curve Methods of Factorization,"* *Mathematics of Computation*, vol. 48, no. 177, pp. 243–264, 1987; R. Lidl and H. Niederreiter, *Finite Fields*, 2nd ed., Cambridge University Press, 1997.
- **Finite-Field Arithmetic & Carry-Less Multiplication:** A. Karatsuba and Yu. Ofman, *"Multiplication of Many-Digital Numbers by Automatic Computers,"* *Doklady Akademii Nauk SSSR*, vol. 145, pp. 293–294, 1962; M. O. Rabin, *"Probabilistic Algorithms in Finite Fields,"* *SIAM Journal on Computing*, vol. 9, no. 2, pp. 273–280, 1980; Intel Corporation, *Intel Carry-Less Multiplication Instruction and its Usage for Computing the GCM Mode*, rev. 2.02, 2014; ARM Limited, *Arm Architecture Reference Manual for A-profile Architecture (ARMv8.0-A)*.
- **Deterministic PRF:** J.-P. Aumasson and D. J. Bernstein, *"SipHash: A Fast Short-Input PRF,"* *INDOCRYPT 2012*, LNCS 7668, pp. 489–508, 2012.
- **Prior Generations:** Original Wirehair V1 and Wirehair V2 (`catid/wirehair`, Christopher A. Taylor, BSD 3-Clause).
