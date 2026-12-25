# PurrFEC Wirehair V3 Python Bindings (`purrfec-wirehair` 3.0.2)

Zero-CMake, zero-runtime-dependency Python bindings (`wirehair_v3`) for **Wirehair V3** (`WIREHAIR_3.0`), wrapping all 26 C99 exports (including reusable `K`-only `EncoderPlan` and Direct-Form `W` tiny-`K` emission across supported ISA backends) with strict per-TU SIMD ISA isolation and GIL-free strip-parallel MT execution (`1..63` workers).

## Install

```bash
pip install purrfec-wirehair
```

## Quick Start

```python
import wirehair_v3 as wh

message = bytes((i * 131) & 0xFF for i in range(16_384))
desc = wh.Descriptor(message_bytes=len(message), block_bytes=1024, seed=42)

with wh.Encoder(desc, message) as enc, wh.Decoder(desc) as dec:
    # Drop systematic blocks 1 and 5; heal with rateless repair packets (>= 16)
    solved = False
    for pkt_id in range(16):
        if pkt_id in (1, 5):
            continue
        if dec.push_packet(pkt_id, enc.emit_packet(pkt_id)):
            solved = True
            break
    repair_id = 16
    while not solved:
        solved = dec.push_packet(repair_id, enc.emit_repair(repair_id))
        repair_id += 1
    recovered = dec.recover()
    assert recovered == message
```

## Build & Test From Repository Checkout

```bash
cd bindings/python
python3 setup.py build_ext --inplace
python3 -B -m pytest -v
python3 -B demo.py
```

See the [Wirehair repository](https://github.com/catid/wirehair/tree/master) and [PurrFEC suite overview](https://purrfec.com) for full API details, benchmarks, and formal bounds.
