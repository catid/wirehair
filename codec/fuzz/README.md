# Wirehair V3 Fuzz Targets (`WIREHAIR_3.0`)

`wirehair_v3_stateful_fuzz` (`V3StatefulFuzz.cpp`) and `wirehair_v3_boundary_fuzz` (`V3BoundaryFuzz.cpp`), seeded from `test/vectors/wirehair_v3_reference_vectors.json` and `codec/fuzz/corpus/v3_stateful/`, exercise all `26/26` `WIREHAIR_3.0` C99 ABI exports and the `<wirehair/wirehair.hpp>` C++20 RAII wrapper across all active host ISAs:

- Untrusted 32-byte wire descriptors (`wirehair_v3_descriptor_validate` / `serialize` / `init`),
- Reusable `WirehairV3EncoderPlan` and Direct-Form `W` (`wirehair_v3_plan_requirements` / `plan_init` / `encoder_requirements_with_plan` / `encoder_init_with_plan`),
- Encoder snapshots with source poisoning after initialization,
- Large (`> 1,024`) strided `emit_range` and `emit_repairs` bursts, and
- Zero-copy `reserve_slot` / `abort_slot` / `commit_slot` / `message_view` / `push_packet` / `try_decode` / `recover` / `recover_block` sequences.

Ordinary and ASan/UBSan CTest runs execute every fixed corpus entry followed by `2,000` deterministic mutations (`wirehair_v3_stateful_fuzz --mutations 2000 --seed 0x574856334b303031`). Clang coverage-guided builds use `-DWIREHAIR_ENABLE_LIBFUZZER=ON`:

```bash
cmake -S . -B build -DBUILD_TESTS=ON
cmake --build build --target wirehair_v3_stateful_fuzz
./build/wirehair_v3_stateful_fuzz --mutations 2000 --seed 0x574856334b303031
```
