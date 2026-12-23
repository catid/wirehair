//! End-to-end Wirehair V3 Rust demo (1T and strip-parallel MT recovery).

use purrfec_wirehair::{
    active_isa_name, DecodeStatus, Decoder, DecoderOptions, Descriptor, Encoder, EncoderOptions,
    IsaOverride, ThreadPool,
};

fn run_demo(k: u32, block_bytes: u32, workers: u32) -> purrfec_wirehair::Result<()> {
    let message_bytes = u64::from(k) * u64::from(block_bytes) - 17;
    let message: Vec<u8> = (0..message_bytes as usize)
        .map(|i| ((i.wrapping_mul(131) ^ (i >> 7)) & 0xff) as u8)
        .collect();

    let desc = Descriptor::new(message_bytes, block_bytes, 1)?;
    let wire_desc = desc.serialize()?;
    let rx_desc = Descriptor::validate(&wire_desc)?;

    let pool = ThreadPool::new(workers)?;
    let enc = Encoder::new(
        desc,
        &message,
        EncoderOptions::default().with_pool(pool.clone()),
    )?;
    let mut dec = Decoder::new(
        rx_desc,
        DecoderOptions::default()
            .with_pool(pool)
            .with_external_output(true),
    )?;

    // Drop every 5th systematic packet (20% loss) and recover using repair packets.
    let mut sent = 0u32;
    let mut dropped = 0u32;
    let mut decoded = false;
    let mut pkt = vec![0u8; block_bytes as usize];

    for id in 0..k {
        if id % 5 == 0 {
            dropped += 1;
            continue;
        }
        let n = enc.emit_packet_into(id, &mut pkt)?;
        sent += 1;
        if dec.push_packet(id, &pkt[..n])? == DecodeStatus::Decoded {
            decoded = true;
            break;
        }
    }

    let mut repair_id = k;
    let mut repairs = 0u32;
    while !decoded {
        let n = enc.emit_repair_into(repair_id, &mut pkt)?;
        sent += 1;
        repairs += 1;
        repair_id += 1;
        if dec.push_packet(repair_id - 1, &pkt[..n])? == DecodeStatus::Decoded {
            decoded = true;
        }
    }

    let recovered = dec.into_external_output()?;
    assert_eq!(recovered, message);

    println!(
        "[Rust {}T] K={:<6} S={:<4}B  dropped={:<4} repairs={:<4} overhead={:+}  OK ({} B verified)",
        workers,
        k,
        block_bytes,
        dropped,
        repairs,
        (sent as i64) - i64::from(k),
        recovered.len()
    );
    Ok(())
}

fn main() -> purrfec_wirehair::Result<()> {
    println!(
        "Wirehair V3 Rust demo (active ISA: {})",
        active_isa_name(IsaOverride::Auto).unwrap_or("unknown")
    );
    run_demo(1024, 1408, 1)?;
    run_demo(4096, 1408, 4)?;
    Ok(())
}
