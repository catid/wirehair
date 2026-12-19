# Wirehair V3 Fuzz Target (`WIREHAIR_3.0`)

`wirehair_v3_stateful_fuzz` (`V3StatefulFuzz.cpp`, seeded from `test/vectors/wirehair_v3_reference_vectors.json` and `codec/fuzz/corpus/v3_stateful/`) exercises all `24/24` `WIREHAIR_3.0` C99 ABI exports:

- Untrusted 32-byte wire descriptors (`wirehair_v3_descriptor_validate` / `serialize` / `init`),
- Reusable `WirehairV3EncoderPlan` and Direct-Form `W` (`wirehair_v3_plan_requirements` / `plan_init` / `encoder_requirements_with_plan` / `encoder_init_with_plan`),
- `BorrowedImmutable` `encode_block` and `detach_input` with post-detach source poisoning,
- Large (`> 1,024`) shuffled and overlapping `emit_repair_batch` bursts, and
- Zero-copy `reserve_slot` / `commit_slot` / `push_packet` / `try_decode` / `recover` / `recover_block` sequences.

Ordinary and ASan/UBSan CTest runs execute every fixed corpus entry followed by `2,000` deterministic mutations (`wirehair_v3_stateful_fuzz --mutations 2000 --seed 0x574856334b303031`). Clang coverage-guided builds use `-DWIREHAIR_ENABLE_LIBFUZZER=ON`:

```bash
cmake -S . -B build -DBUILD_TESTS=ON
cmake --build build --target wirehair_v3_stateful_fuzz
./build/wirehair_v3_stateful_fuzz --mutations 2000 --seed 0x574856334b303031
```
