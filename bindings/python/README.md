# Wirehair for Python

Install `purrfec-wirehair` on Python 3.10 or later and import `wirehair_v3`. The package includes a native codec and has no Python runtime dependencies outside the standard library.

```sh
python3 -m pip install purrfec-wirehair
```

## How do I recover two missing packets?

Split 32 bytes into four 8-byte packets. Suppose IDs 1 and 2 disappear. With seed 0 the first two repairs, 4 and 5, cover those losses.

```python
import wirehair_v3 as wh

message = bytearray(32)
message[::8] = bytes.fromhex("11 22 37 44")
desc = wh.Descriptor(len(message), block_bytes=8, seed=0)
received_desc = wh.Descriptor.validate(desc.serialize())

with wh.Encoder(desc, message) as enc, wh.Decoder(received_desc) as dec:
    for packet_id in (0, 3, 4, 5):
        if dec.push_packet(packet_id, enc.emit_packet(packet_id)):
            break
    else:
        raise RuntimeError("need another repair")
    recovered = dec.recover()

assert recovered == message
```

`push_packet` returns `True` on recovery and `False` while more data is needed. Start repairs at `K = desc.block_count` and advance to the next unused ID. If you've sent 4 and 5 and need another repair, send 6. Reusing an ID repeats the same equation.

Native failures raise `wh.WirehairError` with a `result` and numeric `code`. The decoder has **`K + 16` slots** by default, including reservations. If `exc.result == wh.Result.POOL_FULL`, commit or abort outstanding slots and call `dec.try_decode()`. If it still needs packets and the pool is full, create a decoder with a larger `max_extra_repairs` (up to 1,024) and replay the verified packets.

On a real link, carry the message identity, packet ID and exact payload length. Protect the descriptor and packets with your transport's integrity checks. See [framing and recovery limits](https://github.com/catid/wirehair/blob/master/docs/USAGE.md).

## Which methods copy data?

| Method | Result |
| --- | --- |
| `emit_packet`, `emit_repair`, `recover`, `recover_block` | New `bytes` object |
| `emit_packet_into`, `emit_repair_into`, `recover_into` | Write into your buffer and return the length |
| `emit_range_into`, `emit_repairs_into` | Write repairs with optional stride. Explicit IDs need a contiguous native unsigned 32-bit buffer, such as `array('I')` with four-byte items. |
| `message_view` | Read-only `memoryview`. Derived views keep storage alive after decoder close. |

Use immutable `bytes` for input where convenient. The wrapper takes a snapshot of mutable buffers and memoryviews before passing them to native code. Give writable destinations exclusive access for the duration of each call.

<details>
<summary>How do reservations work in Python?</summary>

`dec.reserve_slot()` gives a `ReservedSlot` with a writable `payload` memoryview backed by Python staging storage. A successful commit snapshots the payload and copies it into native decoder storage. This keeps Python views separate from buffers the solver may relocate.

Release derived slices and other buffer exports before `commit(packet_id, n)` or `abort()`. If you get `BufferError`, release the outstanding export and retry. With all derived views released, a wrong integer length aborts the reservation and raises `WirehairError`.

Use a context manager to abort an unused reservation. After committing a batch, call `dec.try_decode()`. A `False` commit can simply mean that the solve has yet to run.

</details>

## How do I reuse work?

`wh.EncoderPlan(block_count, seed)` can supply `plan=` to encoders for the same profile, block count and seed.

Use `workers=4` for a private worker pool or pass a shared `wh.ThreadPool(4)` with `pool=`. The maximum is 63 workers. Create native handles in the process that uses them.

`wh.Decoder` limits arena plus external output to 4 GiB on 64-bit systems or 1 GiB on 32-bit systems by default. Set `max_memory_bytes` to your application's budget. With `use_external_output=True`, the wrapper allocates separate padded output storage.

`wh.external_output_bytes(message_bytes, block_bytes)` returns a **size**. With external output enabled, `dec.external_output_bytes()` copies the exact **message** into Python bytes after recovery. With internal storage use `dec.recover()`.

## How do I test a checkout?

Run these commands from the repository root in a virtual environment with Python headers and C and C++20 compilers available. The build uses setuptools and compiles the native sources directly.

```sh
python3 -m pip install ./bindings/python pytest
python3 -B -m pytest bindings/python/tests
python3 -B bindings/python/demo.py
```

[The demo](https://github.com/catid/wirehair/blob/master/bindings/python/demo.py) imports the installed package. It drops every fifth original and verifies the recovered bytes with one and four workers. See the [Python API](https://github.com/catid/wirehair/blob/master/bindings/python/wirehair_v3/__init__.py) for the full set of options.
