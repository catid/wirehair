# How fast is Wirehair?

A message of 1,024 packets × 1,408 bytes occupies **1,441,792 bytes**. With 50% simulated loss, the [native benchmark](results/wh3_final_release_9980x.csv) decoded it at **5.09 GB/s** on one Threadripper 9980X core. That's about **283 µs** once the packets are available, compared with **131 µs** for eight workers.

Those times include receiving from memory, solving and writing the output. Network delay, file I/O and transport headers are outside the clock.

[Compare codecs](#how-does-wirehair-compare-with-raptorq) · [Reuse a plan](#what-does-a-reusable-plan-save) · [Threads](#should-i-use-all-my-cores) · [Loss and RAM](#how-much-do-loss-and-buffer-space-matter) · [SIMD](#how-much-does-simd-help) · [Run locally](#how-do-i-measure-my-machine)

## What do the numbers mean?

Read each pair as **cold encode / full decode** in decimal GB/s, unless the column gives times. Divide the original message size by the unrounded rate in bytes per second to get elapsed time. Only the batch rate counts repair bytes.

| Measurement | What's on the clock |
| --- | --- |
| Cold encode | Set up a fresh encoder and emit `max(1, floor(K × loss_pct / 100))` repairs. Storage can be reused. |
| Warm encode | Initialize with a previously compiled plan and emit the same repairs. |
| Warm preparation | Initialize with the plan, before emitting repairs. |
| Batch | Emit `min(K, 4096)` consecutive repairs from prepared state. |
| Full decode | Initialize, ingest the prepared input and reconstruct the message. |
| Solve | Start at the first `try_decode` after staging `K` packets. Include any further ingestion and retries. |

`K` counts original packets and `S` is their nominal byte length. Each measurement uses full-length originals.

The receiver drops each original according to a deterministic mask, then gets increasing repair IDs. **50% is a target.** At `K = 1,024` the timed mask drops 519 originals, while the sender timing emits 512 repairs.

The [five CSVs](results/) record separate runs on the AMD Ryzen Threadripper 9980X. Keep comparisons within a run.

The native release, ISA and large-block files use [Wh3Bench.cpp](bench/Wh3Bench.cpp). The other two use a [single-core comparison driver](bench/raptorq_shootout/README.md) with its own timing and memory accounting.

## How does Wirehair compare with RaptorQ?

At `S = 1,408` bytes and 50% loss, [the comparison run](results/wh3_vs_raptorq_9980x.csv) puts nanorq slightly ahead on **decode at 64 packets**. At 1,024 packets Wirehair decoded in 279.4 µs. With 56,403 packets, the message grew to 79.4 MB and took 47.62 ms.

| Sources | Wirehair | Wirehair time | nanorq | Rust raptorq | Wirehair decode RAM |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 3.74 / 3.08 | 24.1 µs / 29.2 µs | 3.24 / 3.18 | 1.58 / 1.66 | 2.137× |
| 256 | 5.49 / 5.19 | 65.7 µs / 69.4 µs | 3.44 / 3.21 | 1.46 / 1.42 | 1.378× |
| 1,024 | 5.44 / 5.16 | 265.2 µs / 279.4 µs | 2.34 / 2.12 | 1.20 / 1.17 | 1.136× |
| 4,096 | 4.32 / 4.18 | 1.34 ms / 1.38 ms | 1.98 / 1.99 | 1.13 / 1.16 | 1.089× |
| 16,384 | 2.59 / 2.61 | 8.90 ms / 8.84 ms | 1.28 / 1.13 | 0.73 / 0.66 | 1.086× |
| 56,403 | 1.74 / 1.67 | 45.54 ms / 47.62 ms | 0.69 / 0.64 | 0.38 / 0.36 | 1.083× |
| 262,144 | 1.04 / 1.08 | 354.11 ms / 342.01 ms | — | — | 1.095× |

![Single-core cold encode, full decode and decoder memory at 1,408 bytes per packet and 50% loss](docs/charts/wh3_vs_raptorq.png)

The chart's speedup ranges cover the four shared points from 1,024 to 56,403 sources.

The harness reports `AVX512_GFNI` for all three codecs. It queries Wirehair's dispatch and checks CPU features for the other two. Its binary-wide instruction count cannot confirm each codec's execution path.

<details><summary>What changes at 64 KiB per packet?</summary>

[RFC 6330](https://www.rfc-editor.org/rfc/rfc6330) allows up to 56,403 source symbols per block and uses a 16-bit symbol length. **65,472 bytes** is the largest multiple of 64 that fits. These rows use the same single-core comparison at 50% loss.

| Sources | Wirehair | Wirehair time | nanorq | Rust raptorq | Wirehair decode RAM |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.85 / 5.14 | 716.2 µs / 815.3 µs | 3.30 / 3.31 | 2.72 / 2.68 | 1.526× |
| 256 | 3.68 / 6.88 | 4.55 ms / 2.44 ms | 3.18 / 2.89 | 2.13 / 2.07 | 1.139× |
| 1,024 | 3.20 / 4.64 | 20.97 ms / 14.46 ms | 1.60 / 1.56 | 0.97 / 1.02 | 1.037× |
| 4,096 | 3.30 / 4.13 | 81.27 ms / 64.88 ms | 1.32 / 1.29 | 0.85 / 0.88 | 1.013× |
| 16,384 | 2.96 / 2.83 | 362.49 ms / 379.16 ms | 1.15 / 1.13 | 0.75 / 0.80 | 1.004× |
| 56,403 | 2.21 / 2.37 | 1.67 s / 1.56 s | 0.99 / 0.97 | 0.66 / 0.72 | 1.002× |

At **65,536 bytes**, nanorq's C core accepts the stride outside the RFC symbol-size limit. A dash marks an unsupported combination. The last Wirehair row represents 16 GiB of input and reports just **one** sample in `reps`.

| Sources | Wirehair | Wirehair time | nanorq | Rust raptorq | Wirehair decode RAM |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.68 / 4.97 | 738.8 µs / 843.5 µs | 3.29 / 3.30 | — | 1.526× |
| 256 | 3.66 / 6.04 | 4.58 ms / 2.78 ms | 3.11 / 2.87 | — | 1.139× |
| 1,024 | 3.02 / 4.03 | 22.26 ms / 16.65 ms | 1.64 / 1.58 | — | 1.037× |
| 4,096 | 3.14 / 3.44 | 85.46 ms / 77.99 ms | 1.32 / 1.30 | — | 1.013× |
| 16,384 | 2.86 / 1.70 | 375.32 ms / 630.86 ms | 1.15 / 1.13 | — | 1.004× |
| 56,403 | 2.05 / 1.16 | 1.81 s / 3.17 s | 0.99 / 0.97 | — | 1.002× |
| 262,144 | 1.32 / 0.74 | 12.97 s / 23.11 s | — | — | 1.002× |

</details>

<details><summary>How many extra packets did the receivers need?</summary>

All 60 timed Wirehair rows in the main comparison report zero extra packets. A separate recovery sweep uses 64-byte payloads and caches results by codec, source count and loss rate. Count `oh_trials` once per such group.

| Implementation | Trials | Recovered by K | Recovered by K + 1 |
| --- | ---: | ---: | ---: |
| Wirehair | 1,080 | 1,080 | 1,080 |
| [nanorq](https://github.com/ursoid-tech/nanorq/tree/873ce1827ab3c8941a37a2bb98a0f1ad19f129ed) | 1,065 | 1,062 | 1,065 |
| [cberner/raptorq v2.0.2+](https://github.com/cberner/raptorq/tree/3bec7755fe01c9ad232355838d4a9cc56ca8f386) | 1,065 | 1,062 | 1,065 |

Wirehair has 15 additional trials at `K = 262,144`. Each RaptorQ implementation needed an extra packet once at 256 sources and 99% loss, and twice at 4,096 sources and 10% loss.

The sweep tests specific masks. Arbitrary sets of `K` distinct IDs can be dependent. See [what seed zero covers](docs/math/01-fountain-model-and-precode.md#which-losses-does-seed-zero-cover) for the stronger results about consecutive repairs.

</details>

<details><summary>What did the separate profile-guided build measure?</summary>

Profile-guided optimization (PGO) is off by default. The [PGO comparison](results/wh3_vs_raptorq_pgo_9980x.csv) uses one core, 1,408-byte packets and 50% loss.

Treat it as a separate run. Even the reported arena sizes differ, so the change in throughput cannot be attributed solely to compiler profiling.

| Sources | Wirehair | Wirehair time | nanorq | Rust raptorq | Wirehair decode RAM |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 4.57 / 3.72 | 19.7 µs / 24.2 µs | 3.52 / 3.42 | 1.71 / 1.76 | 1.890× |
| 128 | 5.27 / 5.00 | 34.2 µs / 36.1 µs | 3.63 / 3.45 | 1.53 / 1.54 | 1.508× |
| 256 | 5.59 / 5.32 | 64.5 µs / 67.7 µs | 3.66 / 3.42 | 1.56 / 1.51 | 1.322× |
| 512 | 5.54 / 5.07 | 130.1 µs / 142.1 µs | 3.29 / 3.12 | 1.23 / 1.44 | 1.183× |
| 1,024 | 5.63 / 5.58 | 256.3 µs / 258.2 µs | 2.52 / 2.29 | 1.28 / 1.27 | 1.125× |
| 4,096 | 4.61 / 4.57 | 1.25 ms / 1.26 ms | 2.12 / 2.14 | 0.93 / 1.24 | 1.090× |
| 16,384 | 2.71 / 2.86 | 8.50 ms / 8.06 ms | 1.32 / 1.18 | 0.83 / 0.73 | 1.085× |
| 56,403 | 1.85 / 1.77 | 43.01 ms / 44.78 ms | 0.71 / 0.67 | 0.39 / 0.39 | 1.083× |

</details>

## What does a reusable plan save?

For 1,024 sources the native sender went from **5.23 to 8.76 GB/s** by reusing the symbolic solve. That helps if the next message has the same profile, source count and seed. A [reusable plan](docs/USAGE.md#when-can-i-reuse-a-plan) still requires preparing each message and emitting its repairs.

These [native release rows](results/wh3_final_release_9980x.csv) use one worker, AVX-512+GFNI, 1,408-byte packets and 50% loss. The batch column measures a separate operation on a prepared encoder.

| Sources | Cold / full | Warm encode | Solve | Batch | Decode RAM |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 4.05 / 3.51 | 7.59 | 3.78 | 49.19 | 2.137× |
| 256 | 5.82 / 5.60 | 9.76 | 6.30 | 46.32 | 1.378× |
| 1,024 | 5.23 / 5.09 | 8.76 | 5.70 | 35.18 | 1.136× |
| 4,096 | 4.02 / 3.91 | 6.75 | 4.78 | 29.70 | 1.089× |
| 16,384 | 2.52 / 2.36 | 3.26 | 3.25 | 9.81 | 1.086× |
| 60,000 | 1.78 / 1.76 | 2.19 | 2.21 | 8.61 | 1.090× |
| 65,536 | 1.70 / 1.94 | 2.13 | 2.50 | 8.42 | 1.094× |
| 262,144 | 1.05 / 1.08 | 1.28 | 1.28 | 4.57 | 1.095× |

<details><summary>How does plan reuse look with 65,536-byte packets?</summary>

| Sources | Cold / full | Warm encode | Solve | Batch | Decode RAM |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 5.10 / 5.16 | 5.85 | 5.75 | 29.49 | 1.526× |
| 256 | 3.63 / 5.82 | 3.87 | 7.31 | 9.26 | 1.139× |
| 1,024 | 3.16 / 4.50 | 3.17 | 5.77 | 6.75 | 1.037× |
| 4,096 | 3.26 / 3.50 | 3.29 | 4.26 | 6.54 | 1.013× |
| 16,384 | 3.00 / 3.48 | 2.97 | 4.22 | 8.84 | 1.013× |

For these wide packets, processing data takes much of the total time. At 16,384 sources the measured warm rate is slightly lower than the cold rate. Measure both on your workload.

</details>

## Should I use all my cores?

With 1,024 sources of 1,408 bytes, full decode reached **11.04 GB/s with eight** and **9.53 GB/s with 63**. The packet contains just 22 independent 64-byte strips. Some of the solve is serial, and the codec can use fewer tasks than the advertised worker count.

![Cold encode for 1,408-byte packets with 1, 8 and 63 workers, and full decode for 64 KiB packets with 1 and 8](docs/charts/wh3_mt_scaling.png)

<details><summary>See the native measurements with eight and 63 workers at 50% loss</summary>

**Eight workers, 1,408 bytes**

| Sources | Cold / full | Warm encode | Solve | Batch | Decode RAM |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 6.22 / 5.53 | 23.01 | 6.40 | 58.44 | 3.384× |
| 256 | 11.28 / 9.54 | 38.09 | 11.81 | 92.99 | 2.146× |
| 1,024 | 13.85 / 11.04 | 49.90 | 14.57 | 165.48 | 1.551× |
| 4,096 | 9.96 / 6.60 | 49.68 | 10.05 | 242.77 | 1.477× |
| 16,384 | 7.01 / 4.33 | 15.66 | 7.97 | 40.08 | 1.452× |
| 60,000 | 5.09 / 3.44 | 10.42 | 5.79 | 23.25 | 1.448× |
| 65,536 | 5.09 / 3.46 | 10.46 | 5.79 | 21.65 | 1.451× |
| 262,144 | 3.32 / 2.56 | 7.92 | 3.66 | 25.83 | 1.450× |

**63 workers, 1,408 bytes**

| Sources | Cold / full | Warm encode | Solve | Batch | Decode RAM |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1,024 | 10.67 / 9.53 | 33.59 | 12.24 | 117.04 | 1.551× |
| 4,096 | 7.51 / 6.23 | 27.54 | 8.26 | 57.85 | 1.477× |
| 16,384 | 7.37 / 4.14 | 24.00 | 7.46 | 41.52 | 2.181× |
| 60,000 | 5.33 / 3.53 | 16.08 | 6.00 | 22.78 | 2.164× |
| 65,536 | 5.33 / 3.56 | 15.37 | 6.10 | 22.74 | 2.166× |
| 262,144 | 3.26 / 2.38 | 9.42 | 3.33 | 17.91 | 1.602× |

**Eight workers, 65,536 bytes**

| Sources | Cold / full | Warm encode | Solve | Batch | Decode RAM |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 26.30 / 20.21 | 31.73 | 35.53 | 84.87 | 1.657× |
| 256 | 10.83 / 16.88 | 19.86 | 41.42 | 34.84 | 1.219× |
| 1,024 | 11.41 / 11.65 | 12.13 | 26.93 | 20.88 | 1.071× |
| 4,096 | 9.76 / 10.12 | 9.96 | 19.93 | 22.27 | 1.045× |
| 16,384 | 11.66 / 8.25 | 11.87 | 13.89 | 29.95 | 1.012× |

</details>

<details><summary>Does it matter which cores share a cache?</summary>

The [large-block experiment](results/wh3_large_k_l3_9980x.csv) compares different placements at 50% loss. Each entry below gives cold encode / full decode in GB/s from the `v3_l3_unpeel` rows. The eight-worker columns group cores on one chiplet (CCD) or spread them across chiplets.

| Payload | Sources | One worker | Eight on one CCD | Eight across CCDs |
| ---: | ---: | ---: | ---: | ---: |
| 4 KiB | 16,384 | 2.75 / 3.12 | 5.38 / 6.22 | 8.63 / 5.82 |
| 4 KiB | 65,536 | 1.94 / 2.52 | 4.31 / 3.69 | 6.12 / 4.67 |
| 4 KiB | 262,144 | 1.19 / 1.36 | 2.94 / 2.46 | 4.76 / 3.88 |
| 16 KiB | 16,384 | 2.90 / 3.13 | 5.63 / 8.21 | 10.66 / 7.43 |
| 16 KiB | 65,536 | 2.06 / 2.34 | 4.89 / 4.57 | 7.31 / 5.75 |
| 16 KiB | 262,144 | 1.27 / 1.48 | 3.20 / 2.80 | 5.65 / 4.73 |
| 64 KiB | 16,384 | 2.94 / 3.25 | 6.15 / 6.63 | 11.51 / 8.20 |
| 64 KiB | 65,536 | 2.23 / 2.05 | 4.92 / 4.51 | 7.36 / 5.99 |

At 16,384 sources and 16 KiB per packet, spreading out helped encoding, while staying on one chiplet helped decoding. The [SIMD guide](simd_details.md) explains which buffers workers share and how a group of strips reuses cached data.

</details>

## How much do loss and buffer space matter?

At 4,096 sources of 1,408 bytes, raising the simulated loss from 10% to 99% took one-worker full decode from **4.05 to 3.56 GB/s**. The decoder arena stayed at **510,464 bytes**. Loss changes the work the receiver does, but the decoder reserves its capacity before the first packet arrives.

![Full decode by loss rate and decoder arena overhead above the output buffer](docs/charts/wh3_loss_and_ram.png)

For external output and 32 extra repairs, the native benchmark reports `1 + arena_bytes / (K × S)` as its live decoder RAM ratio. A ratio of `1.089×` means about 8.9% on top of one message. The benchmark's input copies, thread stacks and other process memory are outside this figure.

<details><summary>See single-worker full decode by loss rate, in GB/s</summary>

**1,408 bytes**

| Sources | 10% | 50% | 99% | 99% / 10% | Arena bytes | Overhead |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 3.93 | 3.51 | 3.74 | 95.1% | 102,464 | 113.7% |
| 256 | 5.71 | 5.60 | 5.03 | 88.1% | 136,128 | 37.8% |
| 1,024 | 5.42 | 5.09 | 4.73 | 87.3% | 195,904 | 13.6% |
| 4,096 | 4.05 | 3.91 | 3.56 | 87.7% | 510,464 | 8.9% |
| 16,384 | 2.40 | 2.36 | 2.32 | 96.9% | 1,977,984 | 8.6% |
| 60,000 | 1.85 | 1.76 | 1.71 | 92.6% | 7,568,576 | 9.0% |
| 65,536 | 2.00 | 1.94 | 1.76 | 88.0% | 8,703,296 | 9.4% |
| 262,144 | 1.17 | 1.08 | 1.05 | 89.9% | 35,135,936 | 9.5% |

**65,536 bytes**

| Sources | 10% | 50% | 99% | 99% / 10% | Arena bytes | Overhead |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 6.38 | 5.16 | 4.88 | 76.5% | 2,206,976 | 52.6% |
| 256 | 6.45 | 5.82 | 4.91 | 76.2% | 2,331,392 | 13.9% |
| 1,024 | 4.84 | 4.50 | 4.05 | 83.6% | 2,490,240 | 3.7% |
| 4,096 | 3.87 | 3.50 | 3.38 | 87.4% | 3,558,272 | 1.3% |
| 16,384 | 3.84 | 3.48 | 3.27 | 85.3% | 13,581,568 | 1.3% |

These are the native release CSV's arena sizes. The comparison harness uses codec-specific [memory estimates](bench/raptorq_shootout/README.md#why-do-recovery-percentages-repeat-across-packet-sizes).

Some comparison and large-block runs report different sizes for the same geometry. Always [query the library](docs/USAGE.md#can-i-give-the-decoder-my-output-buffer) with your actual worker, plan, output and extra-repair settings.

</details>

## How much does SIMD help?

At 4,096 packets, the [ISA sweep](results/wh3_final_isa_9980x.csv) measured **1.07 GB/s** full decode with scalar code and **3.95 GB/s** with AVX-512+GFNI. The difference narrows for some larger working sets. All rows use one core, 1,408-byte payloads and 50% loss.

![Cold encode and full decode with six x86 kernel choices at 4,096 packets](docs/charts/wh3_isa_speedup.png)

<details><summary>Compare cold encode / full decode for all 48 ISA measurements</summary>

| Sources | Scalar | SSSE3 | AVX2 | AVX2+GFNI | AVX-512 | AVX-512+GFNI |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 64 | 0.28 / 0.30 | 1.20 / 1.12 | 2.02 / 1.86 | 2.75 / 2.50 | 3.35 / 2.94 | 4.08 / 3.53 |
| 256 | 0.35 / 0.66 | 1.78 / 1.87 | 2.98 / 2.90 | 4.03 / 3.89 | 4.78 / 3.80 | 6.04 / 5.65 |
| 1,024 | 0.27 / 1.14 | 1.32 / 2.50 | 2.04 / 3.54 | 3.76 / 3.90 | 3.39 / 4.76 | 5.11 / 5.09 |
| 4,096 | 1.09 / 1.07 | 2.37 / 2.23 | 3.14 / 2.96 | 3.40 / 3.33 | 3.86 / 3.71 | 4.08 / 3.95 |
| 16,384 | 1.17 / 0.93 | 1.70 / 1.50 | 2.16 / 1.83 | 2.19 / 1.91 | 2.47 / 2.23 | 2.51 / 2.35 |
| 60,000 | 0.78 / 0.69 | 1.07 / 0.91 | 1.56 / 1.45 | 1.60 / 1.48 | 1.75 / 1.75 | 1.78 / 1.82 |
| 65,536 | 0.79 / 0.68 | 1.08 / 0.94 | 1.53 / 1.54 | 1.55 / 1.57 | 1.69 / 1.87 | 1.75 / 1.88 |
| 262,144 | 0.45 / 0.33 | 0.66 / 0.53 | 0.87 / 0.92 | 0.90 / 0.94 | 1.00 / 1.10 | 1.03 / 1.10 |

</details>

These CSVs cover x86-64. To measure an AArch64 system such as Neoverse-V2 or Apple M5 Max, use the native benchmark with `--isa auto` and compare available [NEON kernels](simd_details.md). The selected ISA appears in the output.

## How do I measure my machine?

From the repository root with a single-configuration CMake generator, run a small case first.

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release \
  -DCMAKE_EXPORT_COMPILE_COMMANDS=ON -DWIREHAIR_BUILD_BENCHMARKS=ON
cmake --build build --parallel
(cd build && ctest --output-on-failure)
./build/wh3_bench --k 1024 --s 1408 --loss 50 --threads 1 --stage-prof
```

`--stage-prof` breaks out initialization, ingestion and solve time in the text report. For machine-readable data, run `--header` once and append rows with `--csv`. An unavailable explicit ISA fails.

On Linux the driver pins the caller and workers within the allowed CPU set. `--threads all` requests runs with 1, 8 and 63 workers.

<details><summary>How are results checked?</summary>

The native benchmark prepares a message and packet stream outside the clock. It discards one warm-up and reports median rates over 3, 5, 9 or 19 repetitions depending on size. Both native and comparison drivers use seed `0x20261215` for Wirehair.

Each decode checks the full message. For cold and warm encoding the driver compares digests of every repair in the final chunk and samples earlier chunks outside the timing loop. The separate batch test checks each emitted repair.

The native driver attempts a solve as soon as it stages `K` packets. A receiver that stages more packets before solving can pay for an additional [read-only consistency pass](docs/math/04-unpadded-tail-and-parallel.md#which-checks-run-before-relocation). These measurements don't isolate that cost.

The 96 native release rows and all 48 ISA rows have `verified = 1`, `extra_pkts_v3 = 0` and `hot_alloc = 0`. Native allocation interception is conditional on glibc and an unsanitized build.

The driver copies input into reserved packet buffers inside the decode timing. In an application, a socket can [fill those buffers directly](docs/USAGE.md#how-do-i-receive-directly-into-the-decoder).

</details>

<details><summary>Collect the 96 native rows and the 48 x86 ISA rows</summary>

Use an idle Linux host with at least 63 allowed CPUs, the six listed backends and sufficient memory. The driver defaults to eight source counts. Keep the candidate CSVs separate from the published results.

```sh
set -e
mkdir -p build/measurements
./build/wh3_bench --header > build/measurements/release.csv
for loss in 10 50 99; do
  for threads in 1 8; do
    ./build/wh3_bench --threads "$threads" --loss "$loss" --s 1408 \
      --csv >> build/measurements/release.csv
    for k in 64 256 1024 4096 16384; do
      ./build/wh3_bench --threads "$threads" --loss "$loss" --s 65536 \
        --k "$k" --csv >> build/measurements/release.csv
    done
  done
  for k in 1024 4096 16384 60000 65536 262144; do
    ./build/wh3_bench --threads 63 --loss "$loss" --s 1408 \
      --k "$k" --csv >> build/measurements/release.csv
  done
done

./build/wh3_bench --header > build/measurements/isa.csv
for isa in scalar ssse3 avx2 avx2_gfni avx512 avx512_gfni; do
  ./build/wh3_bench --threads 1 --loss 50 --s 1408 --isa "$isa" \
    --csv >> build/measurements/isa.csv
done
```

On comparable hardware, check the independent candidate against the pinned baseline.

```sh
python3 -B scripts/verify_perf_gates.py --release-mode \
  --strict-cold-incumbent --require-hot-alloc \
  --baseline-csv results/wh3_final_release_9980x.csv \
  build/measurements/release.csv
```

The [RaptorQ harness](bench/raptorq_shootout/README.md#can-i-run-it-from-this-checkout) builds separately. In [its manifest](bench/raptorq_shootout/Cargo.toml), the driver needs this alias under `[dependencies]` to import the local package as `wirehair_sys`.

```toml
wirehair-sys = { package = "purrfec-wirehair-sys", path = "../../bindings/rust/wirehair-sys" }
```

If [the lockfile](bench/raptorq_shootout/Cargo.lock) still names the package `wirehair-sys`, run `cargo generate-lockfile --manifest-path bench/raptorq_shootout/Cargo.toml` from the repository root. Review the changes and check for `purrfec-wirehair-sys` before running the comparison.

</details>

<details><summary>Regenerate the four charts from the published inputs</summary>

With NumPy and Matplotlib installed, write a separate set under `build/`. The chart script labels the plots for the Threadripper 9980X.

```sh
python3 -B -W error::UserWarning scripts/plot_wh3_benchmarks.py \
  --csv results/wh3_final_release_9980x.csv \
  --isa-csv results/wh3_final_isa_9980x.csv \
  --raptorq-csv results/wh3_vs_raptorq_9980x.csv \
  --out-dir build/measurements/charts --require-isa
```

</details>

<details><summary>Train a profile-guided build</summary>

Configure with `-DWH_PGO_MODE=GENERATE` and an absolute `-DWH_PGO_DIR=...`. Build and run representative workloads, including both `Pc16` and `Pc32` sizes if you use them. For Clang, merge the profiles in that directory with the matching `llvm-profdata`.

```sh
llvm-profdata merge -output=default.profdata ./*.profraw
```

Reconfigure the same build directory with `-DWH_PGO_MODE=USE` and the same profile directory, then rebuild. GCC matches `.gcda` paths to the build directory and needs no Clang merge. The [Rust FFI build](bindings/rust/wirehair-sys/build.rs) reads `WH_PGO_MODE` and `WH_PGO_DIR` from the environment.

</details>
