# V2 & V3 fuzz targets

Four bounded entry points exercise independent failure surfaces across `WIREHAIR_2.0` and `WIREHAIR_3.0`:

- `wirehair_v2_profile_fuzz` mutates precode dimensions and row storage,
  versioned profile fields and salts, packet domains, and sparse solves checked
  against the extracted dense GF(256) oracle.
- `wirehair_v2_stateful_fuzz` mutates packet order and sizes, identical and
  conflicting duplicates, rank-deficient prefixes, allocation retries,
  post-completion calls, malformed-profile retries, and transactional V1/V2
  facade reuse.
- `wirehair_v2_borrowed_facade_fuzz` drives the installed C and C++ facade
  through malformed storage-policy options, all borrowed constructor routes,
  direct and high-ID packets, retained-source overlap failures, detach, source
  release, and transactional C++ replacement/move operations.
- `wirehair_v3_stateful_fuzz` (`V3StatefulFuzz.cpp`, seeded from
  `test/vectors/wirehair_v3_reference_vectors.json`) exercises all `24/24`
  `WIREHAIR_3.0` C ABI exports: untrusted 32-byte wire descriptors, reusable
  `WirehairV3EncoderPlan` & Direct-Form `W`, `BorrowedImmutable`
  `encode_block` / `detach_input` with post-detach source poisoning, `> 1,024`
  shuffled/overlapping `emit_repair_batch`, and zero-copy `reserve_slot` /
  `commit_slot` / `push_packet` / `try_decode` / `recover(_block)` sequences.

Ordinary and ASan/UBSan CTest execute every fixed corpus entry followed by
10,000 deterministic mutations per V2 target (`wirehair_v2_*_fuzz`) and 2,000
deterministic mutations for the heavier multi-export V3 target
(`wirehair_v3_stateful_fuzz --mutations 2000 --seed 0x574856334b303031`).  Inputs are capped at 64 MiB,
deterministic mutations at 64 KiB, block bytes at 4096, and the dense oracle at
K <= 128.  Corpus manifests reject aggregate artifacts above 5 MiB.  Failing
properties write the exact input plus seed/index metadata beneath
`Testing/Temporary/v2-fuzz-artifacts`; `--replay FILE` and
`--seed S --replay-index I` reproduce them.

Example:

```bash
cmake -S . -B build -DBUILD_TESTS=ON
cmake --build build --target wirehair_v2_profile_fuzz wirehair_v2_stateful_fuzz wirehair_v2_borrowed_facade_fuzz
build/codec/wirehair_v2_profile_fuzz --mutations 10000 --seed 0x243f6a8885a308d3
build/codec/wirehair_v2_stateful_fuzz --mutations 10000 --seed 0x13198a2e03707344
build/codec/wirehair_v2_borrowed_facade_fuzz --mutations 10000 --seed 0xa4093822299f31d0
```

Clang coverage-guided binaries use `-DWIREHAIR_ENABLE_LIBFUZZER=ON`.  The
scheduled workflow gives each target a pinned seed and at least 1,800 seconds,
with `-max_len=65536`, a 1,024 MiB RSS ceiling, and a persistent
crash-artifact prefix.
