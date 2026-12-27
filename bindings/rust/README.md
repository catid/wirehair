# Wirehair for Rust

Use `purrfec-wirehair` for a safe Rust interface to the native codec. Cargo builds the C++20 sources through [`purrfec-wirehair-sys`](wirehair-sys/README.md) with the `cc` crate. You need a C++20 compiler and a Rust toolchain.

## How do I recover two missing packets?

Here we split 32 bytes into four 8-byte originals. Keep 0 and 3, then send repairs 4 and 5. The default profile with seed 0 [covers any two losses with those first two repairs](../../docs/math/01-fountain-model-and-precode.md#which-losses-does-seed-zero-cover).

```rust
use purrfec_wirehair::{DecodeStatus, Decoder, Descriptor, Encoder, Result};

fn main() -> Result<()> {
    let mut message = [0u8; 32];
    message[0] = 0x11;
    message[8] = 0x22;
    message[16] = 0x37;
    message[24] = 0x44;

    let desc = Descriptor::new(message.len() as u64, 8, 0)?;
    let enc = Encoder::new(desc, &message, Default::default())?;
    let mut dec = Decoder::new(desc, Default::default())?;
    let mut packet = [0u8; 8];
    for id in [0, 3, 4, 5] {
        let n = enc.emit_packet_into(id, &mut packet)?;
        if dec.push_packet(id, &packet[..n])? == DecodeStatus::Decoded {
            break;
        }
    }
    assert_eq!(dec.message_view()?, &message[..]);
    Ok(())
}
```

Start repairs at `K = desc.block_count()`. While `push_packet` returns `DecodeStatus::NeedMore`, send the next unused repair ID. If you've sent 4 and 5, the next ID is 6. Repeating an ID adds no equation.

The decoder has **`K + 16` slots** by default, including reservations. On `Error::PoolFull`, finish any reservation by committing or aborting it, then call `dec.try_decode()?`. If it still needs data and the pool is full, create a decoder with a larger allowance, such as `DecoderOptions::default().with_max_extra_repairs(32)`, and replay the verified packets.

The last original may be shorter than the rest. Carry the exact payload, packet ID and message identity, and exchange the 32-byte descriptor using `serialize` and `Descriptor::validate`.

## Which operations copy data?

| Need | Use |
| --- | --- |
| Own a packet | `emit_packet` or `emit_repair` returns a `Vec<u8>` |
| Reuse a buffer | `emit_packet_into` or `emit_repair_into` returns the written length |
| Batch repairs | `emit_range_into` or `emit_repairs_into` with zero stride for packed output |
| Read directly into decoder storage | `reserve_slot` → `payload_mut` → `commit`, then `try_decode` after a batch |
| Borrow the decoded message | `message_view` returns a slice tied to the decoder |
| Own the message | `recover` copies. With `with_external_output(true)`, `into_external_output` consumes the decoder and returns its vector without copying. |

A `ReservedSlot<'_>` holds an exclusive borrow of the decoder. Commit or abort consumes the reservation. Dropping an unsettled reservation aborts it.

<details>
<summary>How do I reuse a plan or a pool?</summary>

Wrap `EncoderPlan::new(block_count, seed, options)?` in an `Arc`. Pass a clone to `Encoder::with_plan` with a matching descriptor, message and options. The encoder keeps its reference alive, and you can reuse your `Arc` for other block sizes with the same profile, block count and seed.

`ThreadPool::new(4)?` returns an `Arc<ThreadPool>` that you can share through `with_pool` on the encoder and decoder options. For a private pool use `with_workers`. The maximum is 63 workers.

`DecoderOptions::with_max_memory_bytes` limits arena plus external output. The default is 4 GiB on 64-bit systems and 1 GiB on 32-bit systems. `Decoder::requirements` reports the arena separately.

</details>

## How do I run the tests?

From the repository root, use

```sh
cd bindings/rust
cargo test --workspace --release
cargo clippy --workspace --all-targets -- -D warnings
cargo run --release --example demo
```

The [demo](examples/demo.rs) shares a pool, drops every fifth original and takes ownership of the recovered buffer. To compile against a different checkout, set `WIREHAIR_SRC_DIR` to its root.

[Rust API](src/lib.rs) · [Framing and recovery limits](../../docs/USAGE.md) · [How the codec works](../../codec_details.md)
