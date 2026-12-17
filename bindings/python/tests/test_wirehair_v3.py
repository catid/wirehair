from __future__ import annotations

import struct
import unittest
from concurrent.futures import ThreadPoolExecutor

import wirehair_v3 as wh3


def make_payload(length: int, salt: int) -> bytes:
    out = bytearray(length)
    x = (salt ^ 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
    for off in range(0, length, 8):
        x = (x + 0x9E3779B97F4A7C15) & 0xFFFFFFFFFFFFFFFF
        z = x
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & 0xFFFFFFFFFFFFFFFF
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & 0xFFFFFFFFFFFFFFFF
        z = (z ^ (z >> 31)) & 0xFFFFFFFFFFFFFFFF
        chunk = struct.pack("<Q", z)
        end = min(off + 8, length)
        out[off:end] = chunk[: end - off]
    return bytes(out)


def roundtrip_case(
    tc: unittest.TestCase,
    k: int,
    block_bytes: int,
    final_bytes: int,
    drop_every: int,
    workers: int,
    use_external: bool,
) -> None:
    msg_bytes = (k - 1) * block_bytes + final_bytes
    msg = make_payload(msg_bytes, k * 131 + block_bytes)
    desc = wh3.Descriptor(msg_bytes, block_bytes, seed=1)
    tc.assertEqual(desc.block_count, k)
    tc.assertEqual(desc.final_block_bytes, final_bytes)

    enc_req = wh3.Encoder.requirements(desc, workers=workers)
    tc.assertEqual(enc_req.arena_alignment, wh3.ARENA_ALIGNMENT)
    tc.assertEqual(enc_req.regime, wh3.Regime.PC16 if k <= 60_000 else wh3.Regime.PC32)

    dec_req = wh3.Decoder.requirements(
        desc,
        max_extra_repairs=32,
        workers=workers,
        use_external_output=use_external,
    )
    tc.assertEqual(dec_req.block_count, k)

    with (
        wh3.Encoder(desc, msg, workers=workers) as enc,
        wh3.Decoder(
            desc,
            max_extra_repairs=32,
            workers=workers,
            use_external_output=use_external,
        ) as dec,
    ):
        pkt_buf = bytearray(block_bytes)
        pkt_mv = memoryview(pkt_buf)
        received = 0
        decoded = False

        for pid in range(k):
            if drop_every > 0 and (pid % drop_every == 0):
                continue
            n = enc.emit_packet_into(pid, pkt_buf)
            received += 1
            if dec.push_packet(pid, pkt_mv[:n]):
                decoded = True
                break

        rid = k
        while not decoded:
            n = enc.emit_repair_into(rid, pkt_buf)
            tc.assertEqual(n, block_bytes)
            received += 1
            if dec.push_packet(rid, pkt_mv[:n]):
                decoded = True
            rid += 1
            tc.assertLessEqual(received, k + 16)

        for bid in (0, k // 2, k - 1):
            blk = dec.recover_block(bid)
            off = bid * block_bytes
            want_len = final_bytes if bid + 1 == k else block_bytes
            tc.assertEqual(blk, msg[off : off + want_len])

        if use_external:
            tc.assertEqual(dec.external_output_bytes(), msg)

        tc.assertEqual(dec.recover(), msg)


class TestWirehairV3(unittest.TestCase):
    def test_diagnostics_and_descriptor_roundtrip(self) -> None:
        self.assertEqual(wh3.result_string(wh3.Result.SUCCESS), "WirehairV3_Success")
        self.assertEqual(wh3.result_string(wh3.Result.POOL_FULL), "WirehairV3_PoolFull")
        self.assertTrue(wh3.active_isa_name(wh3.IsaOverride.AUTO))
        self.assertEqual(wh3.active_isa_name(wh3.IsaOverride.SCALAR), "Scalar")

        desc = wh3.Descriptor(123_456, 1408, seed=42)
        wire = desc.serialize()
        self.assertEqual(len(wire), wh3.DESCRIPTOR_BYTES)
        self.assertEqual(wire[:4], b"WHV3")

        parsed = wh3.Descriptor.validate(wire)
        self.assertEqual(parsed, desc)
        self.assertEqual(parsed.encoding_version, wh3.ENCODING_VERSION)
        self.assertEqual(parsed.profile_id, wh3.PROFILE_DEFAULT)
        self.assertEqual(parsed.seed, 42)

        bad = bytearray(wire)
        bad[0] = ord("X")
        with self.assertRaises(wh3.WirehairError) as cm:
            wh3.Descriptor.validate(bad)
        self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)

        with self.assertRaises(wh3.WirehairError) as cm:
            wh3.Descriptor.validate(wire[:16])
        self.assertEqual(cm.exception.result, wh3.Result.INVALID_SIZE)

    def test_roundtrip_small_odd_and_mid_1t(self) -> None:
        roundtrip_case(self, 2, 7, 7, 2, 1, False)
        roundtrip_case(self, 3, 13, 5, 3, 1, False)
        roundtrip_case(self, 7, 37, 11, 2, 1, True)
        roundtrip_case(self, 64, 1408, 777, 5, 1, False)
        roundtrip_case(self, 512, 1024, 333, 4, 1, True)
        roundtrip_case(self, 4096, 1408, 999, 10, 1, False)

    def test_roundtrip_large_pc32_and_max_k_262144(self) -> None:
        roundtrip_case(self, 65_536, 16, 11, 100, 1, True)
        roundtrip_case(self, 262_144, 16, 13, 250, 1, True)
        roundtrip_case(self, 262_144, 16, 13, 250, 4, True)

    def test_roundtrip_multithreaded(self) -> None:
        roundtrip_case(self, 2048, 2048, 1234, 4, 4, False)
        roundtrip_case(self, 4096, 4096, 2049, 5, 4, True)

    def test_borrowed_encode_detach_and_batch_emit(self) -> None:
        k = 64
        block_bytes = 512
        msg = make_payload(k * block_bytes, 999)
        desc = wh3.Descriptor(len(msg), block_bytes, seed=7)

        with wh3.Encoder(
            desc, msg, source_policy=wh3.SourcePolicy.BORROWED_IMMUTABLE
        ) as enc:
            enc.encode_block()
            rep_before = enc.emit_repair(k + 3)

            enc.detach_input()
            with self.assertRaises(wh3.WirehairError) as cm:
                enc.encode_block()
            self.assertEqual(cm.exception.result, wh3.Result.NOT_READY)

            rep_after = enc.emit_repair(k + 3)
            self.assertEqual(rep_before, rep_after)

            ids = list(range(k, k + 16))
            batch = enc.emit_repair_batch(ids)
            for rid, pkt in zip(ids, batch):
                self.assertEqual(pkt, enc.emit_repair(rid))

        with wh3.Encoder(desc, msg, source_policy=wh3.SourcePolicy.OWNED_COPY) as oc:
            self.assertEqual(oc.emit_repair(k + 3), rep_after)

    def test_zero_copy_reserve_commit_and_concurrent_emit(self) -> None:
        k = 64
        block_bytes = 1024
        final_bytes = 555
        msg_bytes = (k - 1) * block_bytes + final_bytes
        msg = make_payload(msg_bytes, 4242)
        desc = wh3.Descriptor(msg_bytes, block_bytes, seed=3)

        with (
            wh3.Encoder(desc, msg, workers=4) as enc,
            wh3.Encoder(desc, msg, isa_override=wh3.IsaOverride.SCALAR) as enc_scalar,
            wh3.Decoder(desc, max_extra_repairs=16, workers=4) as dec,
        ):
            # Context manager releases uncommitted slots cleanly without leaking.
            for _ in range(32):
                with dec.reserve_slot() as slot:
                    self.assertEqual(slot.capacity, block_bytes)

            # Concurrent emit_repair_batch across Python threads (GIL released in C) + scalar parity.
            ids = list(range(k, k + 16))
            want = enc_scalar.emit_repair_batch(ids)

            def worker(_idx: int) -> None:
                got = enc.emit_repair_batch(ids)
                self.assertEqual(got, want)

            with ThreadPoolExecutor(max_workers=4) as ex:
                list(ex.map(worker, range(4)))

            # Zero-copy reserve -> fill -> commit -> try_decode (drop first 8 systematic packets).
            pid = 8
            while True:
                with dec.reserve_slot() as slot:
                    n = enc.emit_packet_into(pid, slot.payload)
                    done = slot.commit(pid, n)
                if done or dec.try_decode():
                    break
                pid += 1

            self.assertEqual(dec.recover(), msg)

    def test_error_paths(self) -> None:
        with self.assertRaises(wh3.WirehairError) as cm:
            wh3.Descriptor(10, 6, seed=1)
        self.assertEqual(cm.exception.result, wh3.Result.INVALID_SIZE)

        desc = wh3.Descriptor(1024, 128, seed=1)
        msg = make_payload(1024, 1)
        with wh3.Encoder(desc, msg) as enc, wh3.Decoder(desc) as dec:
            with self.assertRaises(wh3.WirehairError) as cm:
                dec.recover()
            self.assertEqual(cm.exception.result, wh3.Result.NOT_READY)

            with self.assertRaises(wh3.WirehairError) as cm:
                dec.recover_block(99)
            self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)

            with self.assertRaises(wh3.WirehairError) as cm:
                enc.emit_packet_into(0, bytearray(4))
            self.assertEqual(cm.exception.result, wh3.Result.BUFFER_TOO_SMALL)

            with self.assertRaises(wh3.WirehairError) as cm:
                enc.emit_repair(0)
            self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)

            p0 = bytearray(enc.emit_packet(0))
            self.assertFalse(dec.push_packet(0, p0))
            p0[0] ^= 0xFF
            with self.assertRaises(wh3.WirehairError) as cm:
                dec.push_packet(0, p0)
            self.assertEqual(cm.exception.result, wh3.Result.DUPLICATE_CONFLICT)

        # Negative IDs must raise INVALID_INPUT instead of wrapping uint32.
        with wh3.Encoder(desc, msg) as enc, wh3.Decoder(desc) as dec:
            for fn in (
                lambda: enc.emit_packet(-1),
                lambda: enc.emit_repair(-1),
                lambda: dec.push_packet(-1, b"0" * 128),
                lambda: dec.recover_block(-1),
            ):
                with self.assertRaises(wh3.WirehairError) as cm:
                    fn()
                self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)

            # High 0xFFFFFFFF repair ID and embedded-NUL bytes roundtrip.
            self.assertEqual(enc.emit_packet(0xFFFFFFFF), enc.emit_repair(0xFFFFFFFF))

        # Embedded NUL bytes payload roundtrip.
        nul_msg = b"\x00" * 128 + b"\x00AB\x00CD\x00" + b"\x00" * (1024 - 135)
        with wh3.Encoder(desc, nul_msg) as enc, wh3.Decoder(desc) as dec:
            for pid in range(1, desc.block_count):
                dec.push_packet(pid, enc.emit_packet(pid))
            self.assertTrue(dec.push_packet(desc.block_count, enc.emit_repair(desc.block_count)))
            self.assertEqual(dec.recover(), nul_msg)

        # Double close & use-after-close must raise INVALID_INPUT cleanly.
        enc2 = wh3.Encoder(desc, msg)
        enc2.close()
        enc2.close()
        with self.assertRaises(wh3.WirehairError) as cm:
            enc2.emit_packet(0)
        self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)

        dec2 = wh3.Decoder(desc)
        dec2.close()
        dec2.close()
        with self.assertRaises(wh3.WirehairError) as cm:
            dec2.try_decode()
        self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)

        with self.assertRaises(wh3.WirehairError) as cm:
            wh3.Encoder(desc, msg, workers=64)
        self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)

    def test_encoder_plan_direct_w_and_early_plan_close_safety(self) -> None:
        self.assertEqual(wh3.PROFILE_DEFAULT, 0x574856334B303031)
        for k in (2, 16, 32, 64):
            seed = 0x3377 ^ k
            plan = wh3.EncoderPlan(k, seed=seed)
            self.assertEqual(plan.info.block_count, k)
            self.assertEqual(plan.info.profile_id, wh3.PROFILE_DEFAULT)
            for s in (31, 1216):
                msg_len = k * s - 3
                msg = make_payload(msg_len, k * 100 + s)
                desc = wh3.Descriptor(msg_len, s, seed=seed)
                with wh3.Encoder(desc, msg) as ref_enc:
                    plan_enc = plan.new_encoder(desc, msg, source_policy=wh3.SourcePolicy.OWNED_COPY)
                    for pid in (0, k - 1, k, k + 1, k + 75):
                        self.assertEqual(plan_enc.emit_packet(pid), ref_enc.emit_packet(pid))
                    if s == 1216:
                        # Early plan.close() must keep C arena alive until plan_enc.close()!
                        plan.close()
                        self.assertEqual(plan_enc.emit_repair(k + 9), ref_enc.emit_repair(k + 9))
                    plan_enc.close()
            plan.close()


if __name__ == "__main__":
    unittest.main()
