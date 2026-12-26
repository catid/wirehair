from __future__ import annotations

import copy
import ctypes
import gc
import os
import pickle
import struct
import sys
import threading
import time
from array import array
import unittest
import unittest.mock
import warnings
import weakref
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
    tc.assertEqual(enc_req.regime, wh3.Regime.PC16 if k <= 58_368 else wh3.Regime.PC32)

    dec_req = wh3.Decoder.requirements(
        desc,
        max_extra_repairs=32,
        workers=workers,
        use_external_output=use_external,
    )
    tc.assertEqual(dec_req.block_count, k)
    tc.assertEqual(dec_req.regime, enc_req.regime)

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
        self.assertEqual(wh3.result_string(-1), "WirehairV3_Unknown")
        self.assertEqual(wh3.result_string(99), "WirehairV3_Unknown")
        self.assertEqual(wh3.result_string(2**40), "WirehairV3_Unknown")
        self.assertTrue(wh3.active_isa_name(wh3.IsaOverride.AUTO))
        self.assertEqual(wh3.active_isa_name(wh3.IsaOverride.SCALAR), "Scalar")
        self.assertIsNone(wh3.active_isa_name(-1))  # type: ignore[arg-type]
        self.assertIsNone(wh3.active_isa_name(2**32))  # type: ignore[arg-type]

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
        roundtrip_case(self, 16, 63, 1, 3, 1, False)
        roundtrip_case(self, 16, 65, 1, 3, 1, True)
        roundtrip_case(self, 64, 1408, 777, 5, 1, False)
        roundtrip_case(self, 512, 1024, 333, 4, 1, True)
        roundtrip_case(self, 4096, 1408, 999, 10, 1, False)

    def test_roundtrip_large_pc32_and_max_k_262144(self) -> None:
        roundtrip_case(self, 58_368, 16, 11, 500, 1, True)
        roundtrip_case(self, 58_369, 16, 11, 500, 1, True)
        roundtrip_case(self, 65_536, 16, 11, 100, 1, True)
        roundtrip_case(self, 262_144, 16, 13, 250, 1, True)
        roundtrip_case(self, 262_144, 16, 13, 250, 4, True)

    def test_roundtrip_multithreaded(self) -> None:
        roundtrip_case(self, 2048, 2048, 1234, 4, 4, False)
        roundtrip_case(self, 4096, 4096, 2049, 5, 4, True)

    def test_regime_cutover_58368_58369_and_60000(self) -> None:
        for k, want in (
            (58_368, wh3.Regime.PC16),
            (58_369, wh3.Regime.PC32),
            (60_000, wh3.Regime.PC32),
            (60_001, wh3.Regime.PC32),
        ):
            plan_req = wh3.EncoderPlan.requirements(k, seed=0)
            self.assertEqual(plan_req.regime, want, f"plan regime mismatch at K={k}")
            desc = wh3.Descriptor(k * 16, 16, seed=0)
            enc_req = wh3.Encoder.requirements(desc)
            self.assertEqual(enc_req.regime, want, f"enc regime mismatch at K={k}")
            for extra in (16, 32, 1024):
                dec_req = wh3.Decoder.requirements(desc, max_extra_repairs=extra)
                self.assertEqual(
                    dec_req.regime, want, f"dec regime mismatch at K={k}, E={extra}"
                )

    def test_binding_edges(self):
        bad = wh3.Descriptor(1024, 64, seed=1241082)
        for build in (lambda: wh3.Encoder(bad, bytes(1024)), lambda: wh3.EncoderPlan(16, 1241082)):
            with self.assertRaises(wh3.WirehairError) as exc:
                build()
            self.assertEqual(exc.exception.result, wh3.Result.BAD_SEED)
        desc = wh3.Descriptor(1024, 64, seed=3)
        with wh3.Encoder(desc, bytes(1024)) as enc, wh3.Decoder(desc) as dec:
            with self.assertRaises(wh3.WirehairError) as exc:
                dec.push_packet(0, b"")
            self.assertEqual(exc.exception.result, wh3.Result.INVALID_SIZE)
            with self.assertRaises(wh3.WirehairError) as exc:
                enc.emit_packet_into(0, bytearray())
            self.assertEqual(exc.exception.result, wh3.Result.BUFFER_TOO_SMALL)
            with self.assertRaises(wh3.WirehairError) as exc:
                enc.emit_range_into(16, 2, bytearray(), 2**64 - 1)
            self.assertEqual(exc.exception.result, wh3.Result.INVALID_SIZE)

    def test_snapshot_strides_and_view(self) -> None:
        src = bytearray(make_payload(64 * 512 - 3, 999))
        expected = bytes(src)
        desc = wh3.Descriptor(len(src), 512, seed=7)
        self.assertEqual(wh3.external_output_bytes(len(src), 512), 64 * 512)
        with wh3.ThreadPool(4) as pool:
            enc = wh3.Encoder(desc, src, pool=pool)
            dec = wh3.Decoder(desc, pool=pool, use_external_output=True)
        src[0] ^= 0xff
        with enc, dec:
            ids = array("I", range(64, 64 + 1025))
            dst = bytearray(520 * len(ids))
            enc.emit_range_into(64, len(ids), dst, 520)
            ids.reverse()
            shuffled = bytearray(len(dst))
            enc.emit_repairs_into(ids, shuffled, 520)
            for i, rid in enumerate(ids):
                pkt = shuffled[i * 520:i * 520 + 512]
                self.assertEqual(pkt, enc.emit_repair(rid))
                self.assertEqual(pkt, dst[(rid - 64) * 520:(rid - 64) * 520 + 512])
            for i in range(64):
                dec.push_packet(i, enc.emit_packet(i))
            view = dec.message_view()[:]
            self.assertTrue(view.readonly)
        gc.collect()
        self.assertEqual(bytes(view), expected)
        view.release()
        self.assertTrue(dec._freed)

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
            for _ in range(32):
                with dec.reserve_slot() as slot:
                    self.assertEqual(slot.capacity, block_bytes)

            ids = array("I", range(k, k + 16))
            want = bytearray(block_bytes * len(ids))
            enc_scalar.emit_repairs_into(ids, want)

            def worker(_idx: int) -> None:
                got = bytearray(len(want))
                enc.emit_repairs_into(ids, got)
                self.assertEqual(got, want)

            with ThreadPoolExecutor(max_workers=4) as ex:
                list(ex.map(worker, range(4)))

            pid = 8
            while True:
                with dec.reserve_slot() as slot:
                    n = enc.emit_packet_into(pid, slot.payload)
                    done = slot.commit(pid, n)
                if done or dec.try_decode():
                    break
                pid += 1

            self.assertEqual(dec.recover(), msg)

    def test_reserved_slot_derived_view_lease_retry_and_gc_recycle(self) -> None:
        k = 8
        block_bytes = 128
        msg = make_payload(k * block_bytes, 777)
        desc = wh3.Descriptor(len(msg), block_bytes)

        with wh3.Encoder(desc, msg) as enc:
            dec = wh3.Decoder(desc, max_extra_repairs=1)
            slot = dec.reserve_slot()
            # Indexed byte reads/writes work directly on slot.payload (format 'B').
            slot.payload[0] = 0x5A
            self.assertEqual(slot.payload[0], 0x5A)

            n0 = enc.emit_packet_into(0, slot.payload)

            # P1-11: Invalid commit() arguments keep slot open and retryable.
            with self.assertRaises(wh3.WirehairError) as cm:
                slot.commit(-1, n0)
            self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)
            with self.assertRaises(wh3.WirehairError) as cm:
                slot.commit(2**33, n0)
            self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)
            with self.assertRaises(wh3.WirehairError) as cm:
                slot.commit(0, -1)
            self.assertEqual(cm.exception.result, wh3.Result.INVALID_SIZE)
            for invalid in (0, block_bytes + 1, block_bytes - 1):
                slot = dec.reserve_slot()
                with self.assertRaises(wh3.WirehairError) as cm:
                    slot.commit(0, invalid)
                self.assertEqual(cm.exception.result, wh3.Result.INVALID_SIZE)
                self.assertEqual(dec._storage_leases, 0)
            slot = dec.reserve_slot()
            n0 = enc.emit_packet_into(0, slot.payload)
            with self.assertRaises(TypeError):
                slot.commit(True, n0)  # type: ignore[arg-type]

            # P0-06: Derived memoryview slice must block commit() and release() with BufferError.
            mv_slice = slot.payload[4:20]
            with self.assertRaises(BufferError):
                slot.commit(0, n0)
            with self.assertRaises(BufferError):
                slot.abort()
            # Releasing derived slice allows commit() to succeed on the same slot!
            mv_slice.release()
            self.assertFalse(slot.commit(0, n0))

            # P1-11: Abandoned uncommitted slots are recycled on GC without POOL_FULL.
            for _ in range(24):
                _dropped = dec.reserve_slot()
                del _dropped
            gc.collect()
            s_ok = dec.reserve_slot()
            s_ok.abort()

            # P0-06: If dec.close() is called while a derived memoryview is still open,
            # native arena free is deferred until the derived view is released.
            slot2 = dec.reserve_slot()
            mv_hold = slot2.payload[0:16]
            mv_hold[:4] = b"SAFE"
            dec.close()
            self.assertFalse(dec._freed)
            self.assertEqual(bytes(mv_hold[:4]), b"SAFE")
            with self.assertRaises(BufferError):
                slot2.abort()
            self.assertFalse(dec._freed)
            mv_hold.release()
            slot2.abort()
            self.assertTrue(dec._freed)

    def test_enum_and_integer_narrowing_guards(self) -> None:
        desc = wh3.Descriptor(8 * 64, 64)
        msg = make_payload(8 * 64, 123)

        for bad_isa in (-1, 99, 2**32):
            with self.assertRaises(wh3.WirehairError) as cm:
                wh3.Encoder(desc, msg, isa_override=bad_isa)  # type: ignore[arg-type]
            self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)
            with self.assertRaises(wh3.WirehairError) as cm:
                wh3.Decoder(desc, isa_override=bad_isa)  # type: ignore[arg-type]
            self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)
            with self.assertRaises(wh3.WirehairError) as cm:
                wh3.EncoderPlan(8, isa_override=bad_isa)  # type: ignore[arg-type]
            self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)

        with self.assertRaises(TypeError):
            wh3.Encoder(desc, msg, workers=True)  # type: ignore[arg-type]

    def test_native_handles_reject_copy_deepcopy_and_pickle(self) -> None:
        desc = wh3.Descriptor(8 * 64, 64)
        msg = make_payload(8 * 64, 55)
        with (
            wh3.EncoderPlan(8) as plan,
            wh3.Encoder(desc, msg) as enc,
            wh3.Decoder(desc) as dec,
        ):
            with dec.reserve_slot() as slot:
                for obj in (plan, enc, dec, slot):
                    with self.assertRaises(TypeError):
                        copy.copy(obj)
                    with self.assertRaises(TypeError):
                        copy.deepcopy(obj)
                    with self.assertRaises(TypeError):
                        pickle.dumps(obj)

    def test_default_seed_plan_descriptor_and_cross_isa_plan(self) -> None:
        # P1-13: Descriptor and EncoderPlan both default to seed=0 and compose directly.
        k = 16
        s = 65
        msg = make_payload(k * s - 64, 901)  # 1-byte final block with odd 65B block size
        desc = wh3.Descriptor(len(msg), s)
        self.assertEqual(desc.seed, 0)
        self.assertEqual(desc.final_block_bytes, 1)
        with wh3.EncoderPlan(k, isa_override=wh3.IsaOverride.SCALAR, prefix_repair_cache=8) as plan:
            self.assertEqual(plan.info.seed, 0)
            with (
                plan.new_encoder(desc, msg, isa_override=wh3.IsaOverride.AUTO) as enc_plan,
                wh3.Encoder(desc, msg, isa_override=wh3.IsaOverride.SCALAR) as enc_ref,
                wh3.Decoder(desc) as dec,
            ):
                for pid in (0, k - 1, k, k + 5, k + 20):
                    self.assertEqual(enc_plan.emit_packet(pid), enc_ref.emit_packet(pid))
                for pid in range(1, k):
                    dec.push_packet(pid, enc_plan.emit_packet(pid))
                self.assertTrue(dec.push_packet(k, enc_plan.emit_repair(k)))
                self.assertEqual(dec.recover_block(k - 1), msg[-1:])
                self.assertEqual(dec.recover(), msg)

    def test_concurrent_plan_encoder_decoder_close_races(self) -> None:
        # P0-04 & P0-05: Concurrent close() vs requirements / emit / push / reserve_slot.
        k = 32
        s = 256
        msg = make_payload(k * s, 31415)
        desc = wh3.Descriptor(len(msg), s)

        for _ in range(16):
            plan = wh3.EncoderPlan(k)
            barrier = threading.Barrier(4)

            def req_worker() -> None:
                barrier.wait()
                for _ in range(8):
                    try:
                        req = wh3.Encoder.requirements(desc, plan=plan)
                        self.assertEqual(req.block_count, k)
                    except wh3.WirehairError as exc:
                        self.assertEqual(exc.result, wh3.Result.INVALID_INPUT)

            def close_plan_worker() -> None:
                barrier.wait()
                plan.close()
                plan.close()

            threads = [threading.Thread(target=req_worker) for _ in range(3)] + [
                threading.Thread(target=close_plan_worker)
            ]
            for t in threads:
                t.start()
            for t in threads:
                t.join()

        rep_pkt = wh3.Encoder(desc, msg).emit_repair(k)
        for _ in range(16):
            enc = wh3.Encoder(
                desc, msg, workers=2
            )
            dec = wh3.Decoder(desc, workers=2)
            barrier2 = threading.Barrier(5)

            def enc_emit_worker() -> None:
                barrier2.wait()
                for rid in range(k, k + 8):
                    try:
                        enc.emit_repair(rid)
                    except wh3.WirehairError as exc:
                        self.assertIn(
                            exc.result, (wh3.Result.INVALID_INPUT, wh3.Result.NOT_READY)
                        )

            def enc_range_worker() -> None:
                barrier2.wait()
                try:
                    enc.emit_range_into(k, 1, bytearray(desc.block_bytes))
                except wh3.WirehairError as exc:
                    self.assertIn(
                        exc.result, (wh3.Result.INVALID_INPUT, wh3.Result.NOT_READY)
                    )

            def dec_op_worker() -> None:
                barrier2.wait()
                for rid in range(k, k + 8):
                    try:
                        dec.push_packet(rid, rep_pkt)
                    except wh3.WirehairError as exc:
                        self.assertEqual(exc.result, wh3.Result.INVALID_INPUT)

            def closer_worker() -> None:
                barrier2.wait()
                enc.close()
                dec.close()

            threads2 = [
                threading.Thread(target=enc_emit_worker),
                threading.Thread(target=enc_emit_worker),
                threading.Thread(target=enc_range_worker),
                threading.Thread(target=dec_op_worker),
                threading.Thread(target=closer_worker),
            ]
            for t in threads2:
                t.start()
            for t in threads2:
                t.join()

    def test_reserved_slot_weakref_exporter_reacquisition_race(self) -> None:
        # P0-R2-01 & P1-R2-06: Reproduce exporter weak-ref reacquisition while release()
        # blocks waiting for decoder exclusivity, verifying deterministic BufferError,
        # unfreed storage lease while derived view lives, and 0-byte revocation upon release.
        import weakref

        desc = wh3.Descriptor(8 * 128, 128)
        dec = wh3.Decoder(desc, max_extra_repairs=2)
        slot = dec.reserve_slot()
        slot.payload[:8] = b"RACEGUARD"[:8]
        exporter_wref = weakref.ref(slot.payload.obj)
        self.assertIsNotNone(exporter_wref())

        # Hold decoder exclusivity on a helper thread so `slot.abort()` blocks waiting on `_cond`.
        excl_acquired = threading.Event()
        release_excl = threading.Event()
        reacquired_holders: list[memoryview] = []
        rel_result: list[object] = []

        def hold_decoder_excl() -> None:
            dec._enter_exclusive()
            try:
                excl_acquired.set()
                release_excl.wait(timeout=5.0)
            finally:
                dec._exit_exclusive()

        def call_slot_release() -> None:
            try:
                slot.abort()
                rel_result.append("ok")
            except BaseException as exc:
                rel_result.append(exc)

        t_hold = threading.Thread(target=hold_decoder_excl)
        t_hold.start()
        self.assertTrue(excl_acquired.wait(timeout=5.0))

        orig_wait = dec._cond.wait
        in_cond_wait = threading.Event()

        def hooked_cond_wait(timeout=None):
            in_cond_wait.set()
            return orig_wait(timeout=timeout)

        dec._cond.wait = hooked_cond_wait  # type: ignore[method-assign]
        t_rel = threading.Thread(target=call_slot_release)
        t_rel.start()
        self.assertTrue(in_cond_wait.wait(timeout=5.0))
        with dec._cond:
            dec._cond.wait = orig_wait  # type: ignore[method-assign]
        exp_obj = exporter_wref()
        self.assertIsNotNone(exp_obj)
        reacquired_holders.append(memoryview(exp_obj)[0:8])

        release_excl.set()
        t_hold.join(timeout=5.0)
        t_rel.join(timeout=5.0)

        self.assertEqual(len(rel_result), 1)
        self.assertIsInstance(rel_result[0], BufferError)
        self.assertEqual(dec._storage_leases, 1)
        self.assertEqual(bytes(reacquired_holders[0]), b"RACEGUAR")

        # Also test try_decode() while ReservedSlot view is open (P1-R2-06: 0 C-slot race).
        self.assertFalse(dec.try_decode())

        # Now close decoder while reacquired view is still open: native free must wait!
        dec.close()
        self.assertFalse(dec._freed)
        with self.assertRaises(BufferError):
            slot.abort()
        self.assertFalse(dec._freed)

        # Release the reacquired view and retry slot.abort(): now lease retires and frees!
        reacquired_holders.pop().release()
        slot.abort()
        self.assertTrue(dec._freed)
        still_obj = exporter_wref()
        if still_obj is not None:
            self.assertEqual(len(still_obj), 0)

    def test_fork_safety_with_active_mt_pools(self) -> None:
        # P1-R2-05: Inherited EncoderPlan / Encoder / Decoder / ReservedSlot handles across
        # os.fork() MUST fail closed with RuntimeError BEFORE acquiring Python locks (even when
        # forked while another parent thread holds exclusive mutation locks!), while GC cleanup
        # and newly created handles in the child execute without deadlock.
        if not hasattr(os, "fork"):
            self.skipTest("os.fork not available on this platform")

        k = 64
        s = 512
        msg = make_payload(k * s, 2026)
        desc = wh3.Descriptor(len(msg), s, seed=9)
        plan = wh3.EncoderPlan(k, seed=9, workers=2)
        enc = wh3.Encoder(desc, msg, workers=4, plan=plan)
        dec = wh3.Decoder(desc, workers=4)
        slot = dec.reserve_slot()
        rep_expected = enc.emit_repair(k)

        # Simulate active mutation lock held by a non-forking parent thread across os.fork()!
        lock_held = threading.Event()
        unlock_parent = threading.Event()

        def hold_parent_mutation_locks() -> None:
            enc._enter_exclusive()
            dec._enter_exclusive()
            try:
                lock_held.set()
                unlock_parent.wait(timeout=10.0)
            finally:
                dec._exit_exclusive()
                enc._exit_exclusive()

        t_locker = threading.Thread(target=hold_parent_mutation_locks)
        t_locker.start()
        self.assertTrue(lock_held.wait(timeout=5.0))

        try:
            with warnings.catch_warnings():
                warnings.filterwarnings("ignore", category=DeprecationWarning)
                pid_child = os.fork()
            if pid_child == 0:
                rc_code = 1
                try:
                    # Confirm parent exclusive locks were genuinely held across os.fork()!
                    if not (enc._mutating and dec._mutating):
                        os._exit(4)
                    # Every inherited handle (including metadata properties and plan-backed Encoder
                    # constructor BEFORE spawning any native worker pool) must fail closed!
                    for bad_call in (
                        lambda: plan.info,
                        lambda: plan.new_encoder(desc, msg, workers=4),
                        lambda: wh3.Encoder(desc, msg, workers=4, plan=plan),
                        lambda: wh3.Encoder.from_plan(plan, desc, msg, workers=4),
                        lambda: wh3.Encoder.requirements(desc, workers=4, plan=plan),
                        lambda: plan.close(),
                        lambda: enc.descriptor,
                        lambda: enc.info,
                        lambda: enc.emit_packet(-1),
                        lambda: enc.emit_repair(k),
                        lambda: enc.close(),
                        lambda: dec.descriptor,
                        lambda: dec.info,
                        lambda: dec.push_packet(-1, b""),
                        lambda: dec.try_decode(),
                        lambda: dec.close(),
                        lambda: slot.slot_id,
                        lambda: slot.capacity,
                        lambda: slot.payload,
                        lambda: slot.commit(0, s),
                        lambda: slot.abort(),
                    ):
                        raised = False
                        try:
                            bad_call()
                        except wh3.WirehairError:
                            os._exit(5)
                        except RuntimeError as exc:
                            if "fork" in str(exc) or "PID" in str(exc):
                                raised = True
                        if not raised:
                            os._exit(3)

                    # Dropping inherited wrappers and running GC must NOT deadlock in __del__/finalizer!
                    del slot, dec, enc, plan
                    gc.collect()

                    # Fresh MT handles in the child process must work and close cleanly!
                    with (
                        wh3.EncoderPlan(k, seed=9, workers=2) as c_plan,
                        c_plan.new_encoder(desc, msg, workers=2) as c_enc,
                        wh3.Decoder(desc, workers=2) as c_dec,
                    ):
                        if c_enc.emit_repair(k) == rep_expected:
                            for pid in range(1, k):
                                c_dec.push_packet(pid, c_enc.emit_packet(pid))
                            if c_dec.push_packet(k, rep_expected) and c_dec.recover() == msg:
                                rc_code = 0
                except BaseException:
                    rc_code = 2
                os._exit(rc_code)

            waited_pid, status = os.waitpid(pid_child, 0)
            self.assertEqual(waited_pid, pid_child)
            self.assertTrue(os.WIFEXITED(status), f"child abnormal status={status}")
            self.assertEqual(os.WEXITSTATUS(status), 0)
        finally:
            unlock_parent.set()
            t_locker.join(timeout=5.0)
            slot.abort()
            enc.close()
            dec.close()
            plan.close()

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

        # Embedded NUL bytes payload and non-contiguous memoryview slice roundtrip.
        nul_msg = b"\x00" * 128 + b"\x00AB\x00CD\x00" + b"\x00" * (1024 - 135)
        interleaved = bytearray(2048)
        interleaved[0::2] = nul_msg
        sliced_mv = memoryview(interleaved)[0::2]
        with wh3.Encoder(desc, sliced_mv) as enc, wh3.Decoder(desc) as dec:
            for pid in range(1, desc.block_count):
                dec.push_packet(pid, enc.emit_packet(pid))
            self.assertTrue(dec.push_packet(desc.block_count, enc.emit_repair(desc.block_count)))
            self.assertEqual(dec.recover(), nul_msg)
        sliced_mv.release()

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
        self.assertEqual(wh3.PROFILE_DEFAULT, 0x574856334B303032)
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
                    plan_enc = plan.new_encoder(desc, msg)
                    for pid in (0, k - 1, k, k + 1, k + 75):
                        self.assertEqual(plan_enc.emit_packet(pid), ref_enc.emit_packet(pid))
                    if s == 1216:
                        # Early plan.close() must keep C arena alive until plan_enc.close()!
                        plan.close()
                        self.assertEqual(plan_enc.emit_repair(k + 9), ref_enc.emit_repair(k + 9))
                    plan_enc.close()
            plan.close()



    def test_reserved_slot_released_payload_obj_clear_and_ctypes_pin(self) -> None:
        # P0-R3-01, P1-R5-01, P1-R5-02 & P2-R5-01 regression test:
        # Backing `slot.payload` with a fixed-size C-API `_SlotBuffer` guarantees:
        # 1) NO resize path exists anywhere (neither `arr.clear/resize/...` nor unbound
        #    `bytearray.clear(arr)` / `bytearray.pop(arr)` / CPython 3.14 `bytearray.resize(arr, N)`),
        # 2) forging `arr.revoke_and_snapshot(object(), ...)` fails with PermissionError,
        # 3) active `ctypes.from_buffer` and sliced `memoryview` exports block `commit()`/`release()`
        #    GIL-atomically while keeping the slot 100% retryable under concurrent thread hammering,
        # 4) integer RHS (`mv[:] = s`) raises TypeError instead of zero-filling,
        # 5) reentrant callbacks (`__index__`, PEP-688 `__buffer__`, generator RHS) calling
        #    `slot.abort()` never deadlock.
        k = 8
        s = 1408
        msg = make_payload(k * s, 90301)
        desc = wh3.Descriptor(len(msg), s, seed=5)
        with wh3.Encoder(desc, msg) as enc, wh3.Decoder(desc) as dec:
            slot0 = dec.reserve_slot()
            mv = slot0.payload
            pkt0 = enc.emit_packet(0)
            mv[:s] = pkt0
            arr = mv.obj
            self.assertNotIsInstance(arr, bytearray)

            # P2-R5-01: Integer RHS on slot.payload must raise TypeError (never zero-fill).
            with self.assertRaises(TypeError):
                mv[:] = s  # type: ignore[assignment]

            # Forged revocation token must fail closed with PermissionError.
            with self.assertRaises(PermissionError):
                arr.revoke_and_snapshot(object(), mv, -1)

            mv.release()

            def check_all_resizes_blocked(target_arr) -> None:
                self.assertNotIsInstance(target_arr, bytearray)
                # Unbound bytearray C-level mutators (incl. CPython 3.14 bytearray.resize) must fail with TypeError.
                unbound_ba = [
                    lambda: bytearray.clear(target_arr),  # type: ignore[arg-type]
                    lambda: bytearray.pop(target_arr),  # type: ignore[arg-type]
                    lambda: bytearray.extend(target_arr, b"X"),  # type: ignore[arg-type]
                ]
                if hasattr(bytearray, "resize"):
                    unbound_ba.append(
                        lambda: bytearray.resize(target_arr, 16)  # type: ignore[attr-defined]
                    )
                for fn in unbound_ba:
                    with self.assertRaises(TypeError):
                        fn()
                # Direct resize/subscripting/re-init attempts must never mutate size.
                for fn in (
                    lambda: target_arr.clear(),
                    lambda: target_arr.resize(16),
                    lambda: target_arr.pop(),
                    lambda: target_arr.append(1),
                    lambda: target_arr.insert(0, 1),
                    lambda: target_arr.extend(b"X"),
                    lambda: target_arr.remove(0),
                ):
                    with self.assertRaises(AttributeError):
                        fn()
                for fn in (
                    lambda: target_arr.__delitem__(slice(None)),
                    lambda: target_arr.__iadd__(b"X"),
                    lambda: target_arr.__imul__(2),
                    lambda: target_arr.__setitem__(slice(None), b"short"),
                    lambda: target_arr.__setitem__(slice(None), s),
                ):
                    with self.assertRaises((AttributeError, TypeError)):
                        fn()
                with self.assertRaises(BufferError):
                    target_arr.__init__(4)

            check_all_resizes_blocked(arr)
            self.assertEqual(len(arr), s)

            # Non-integer float data_bytes must fail with TypeError (operator.index, not coercive int)!
            with self.assertRaises(TypeError):
                slot0.commit(0, float(s))  # type: ignore[arg-type]

            # Active ctypes.from_buffer export must block BOTH commit() and release() while keeping slot0 retryable!
            c_view = (ctypes.c_uint8 * 16).from_buffer(arr)
            with self.assertRaises(BufferError):
                slot0.commit(0, s)
            with self.assertRaises(BufferError):
                slot0.abort()
            check_all_resizes_blocked(arr)
            self.assertEqual(len(arr), s)

            # P1-R4-03 & P1-R5-02 concurrency test: hammer unbound bytearray mutators + buffer exports
            # from background threads during failed & successful revocation!
            stop_hammer = threading.Event()
            hammer_unexpected: list[BaseException] = []

            def resize_hammer() -> None:
                has_ba_resize = hasattr(bytearray, "resize")
                while not stop_hammer.is_set():
                    try:
                        bytearray.clear(arr)  # type: ignore[arg-type]
                        hammer_unexpected.append(AssertionError("bytearray.clear succeeded!"))
                        return
                    except TypeError:
                        pass
                    try:
                        bytearray.pop(arr)  # type: ignore[arg-type]
                        hammer_unexpected.append(AssertionError("bytearray.pop succeeded!"))
                        return
                    except TypeError:
                        pass
                    if has_ba_resize:
                        try:
                            bytearray.resize(arr, 16)  # type: ignore[attr-defined]
                            hammer_unexpected.append(AssertionError("bytearray.resize succeeded!"))
                            return
                        except TypeError:
                            pass
                    try:
                        arr.__init__(4)
                        hammer_unexpected.append(AssertionError("arr.__init__ succeeded!"))
                        return
                    except BufferError:
                        pass
                    except BaseException as exc:
                        hammer_unexpected.append(exc)
                        return

            hammers = [threading.Thread(target=resize_hammer) for _ in range(3)]
            for th in hammers:
                th.start()
            try:
                for _ in range(40):
                    with self.assertRaises(BufferError):
                        slot0.commit(0, s)
                    self.assertEqual(len(arr), s)
                del c_view
                gc.collect()
                self.assertFalse(slot0.commit(0, s))
                self.assertEqual(len(arr), 0)
                with self.assertRaises(BufferError):
                    memoryview(arr)
                with self.assertRaises(BufferError):
                    (ctypes.c_uint8 * 1).from_buffer(arr)
                check_all_resizes_blocked(arr)
            finally:
                stop_hammer.set()
                for th in hammers:
                    th.join(timeout=5.0)
            self.assertEqual(hammer_unexpected, [])

            # Concurrent memoryview(arr) acquire/release contention during slot.abort() revocation:
            slot_mv = dec.reserve_slot()
            mv_arr = slot_mv.payload.obj
            stop_mv_race = threading.Event()
            mv_race_errs: list[BaseException] = []

            def mv_contender() -> None:
                while not stop_mv_race.is_set():
                    try:
                        tmp = memoryview(mv_arr)
                        tmp.release()
                    except BufferError:
                        return
                    except BaseException as exc:
                        mv_race_errs.append(exc)
                        return

            contender = threading.Thread(target=mv_contender)
            contender.start()
            try:
                released_ok = False
                for _ in range(200):
                    try:
                        slot_mv.abort()
                        released_ok = True
                        break
                    except BufferError:
                        time.sleep(0.001)
                self.assertTrue(released_ok, "slot_mv.release failed to complete under contention")
                self.assertEqual(len(mv_arr), 0)
            finally:
                stop_mv_race.set()
                contender.join(timeout=5.0)
            self.assertEqual(mv_race_errs, [])

            # P1-R5-01 reentrancy regression test (zero self-deadlock on generator / __index__ / __buffer__):
            slot_re = dec.reserve_slot()
            re_mv = slot_re.payload
            re_arr = re_mv.obj

            def evil_gen():
                slot_re.abort()
                yield 1

            with self.assertRaises(TypeError):
                re_mv[:] = evil_gen()  # type: ignore[assignment]
            with self.assertRaises(TypeError):
                re_arr[:] = evil_gen()  # type: ignore[index]

            class EvilIndex:
                def __index__(self) -> int:
                    slot_re.abort()
                    return 0

            with self.assertRaises(ValueError):
                re_mv[EvilIndex()] = 0x42
            self.assertEqual(len(re_arr), 0)

            # Reentrant __index__ calling slot.abort() during slot.commit() must not deadlock.
            slot_re2 = dec.reserve_slot()
            class EvilCommitBytes:
                def __index__(self) -> int:
                    slot_re2.abort()
                    return s

            with self.assertRaises(wh3.WirehairError) as cm:
                slot_re2.commit(0, EvilCommitBytes())  # type: ignore[arg-type]
            self.assertEqual(cm.exception.result, wh3.Result.INVALID_INPUT)

            # PEP-688 __buffer__ reentrancy (Python >= 3.12): releasing slot inside __buffer__ must not deadlock.
            if sys.version_info >= (3, 12):
                slot_re3 = dec.reserve_slot()
                re3_mv = slot_re3.payload
                class EvilBuf:
                    def __buffer__(self, flags: int) -> memoryview:
                        slot_re3.abort()
                        return memoryview(b"A" * s)

                with self.assertRaises(ValueError):
                    re3_mv[:] = EvilBuf()  # type: ignore[assignment]
                with self.assertRaises(ValueError):
                    _ = re3_mv.obj

            # GC-threshold=1 regression: __del__ running during revocation must never re-export a freed buffer.
            slot_gc = dec.reserve_slot()
            gc_arr = slot_gc.payload.obj
            gc_saw: list[str] = []

            class GcProbe:
                def __del__(self) -> None:
                    try:
                        v = memoryview(gc_arr)
                        v.release()
                        gc_saw.append("live")
                    except BufferError:
                        gc_saw.append("revoked")

            old_thresh = gc.get_threshold()
            gc.set_threshold(1, 1, 1)
            try:
                cyc = [GcProbe()]
                cyc.append(cyc)
                del cyc
                slot_gc.abort()
                gc.collect()
            finally:
                gc.set_threshold(*old_thresh)
            self.assertEqual(len(gc_arr), 0)
            with self.assertRaises(BufferError):
                memoryview(gc_arr)

            # Weakref callback reentrancy regression: callbacks on `slot.payload` and `slot.payload.obj`
            # invoking `slot.abort()` during commit/release must run outside all locks with zero deadlock.
            import typing
            self.assertIsNotNone(typing.get_type_hints(wh3.ReservedSlot.__copy__))
            for via_exporter in (False, True):
                for mode in ("release", "commit"):
                    sl_wr = dec.reserve_slot()
                    wr_fired: list[bool] = []
                    target_obj = sl_wr.payload.obj if via_exporter else sl_wr.payload
                    wr_ref = weakref.ref(target_obj, lambda _r, _s=sl_wr, _f=wr_fired: (_f.append(True), _s.abort()))
                    del target_obj
                    if mode == "release":
                        sl_wr.abort()
                    else:
                        sl_wr.payload[:s] = enc.emit_packet(0)
                        sl_wr.commit(0, s)
                    gc.collect()
                    self.assertTrue(wr_fired and wr_ref() is None)
            # Also verify post-close release weakref callback triggers outside all locks with zero deadlock.
            for via_exporter in (False, True):
                dec_cl = wh3.Decoder(desc)
                sl_cl = dec_cl.reserve_slot()
                wr_fired_cl: list[bool] = []
                target_cl = sl_cl.payload.obj if via_exporter else sl_cl.payload
                wr_cl = weakref.ref(target_cl, lambda _r, _s=sl_cl, _f=wr_fired_cl: (_f.append(True), _s.abort()))
                del target_cl
                dec_cl.close()
                sl_cl.abort()
                gc.collect()
                self.assertTrue(wr_fired_cl and wr_cl() is None and dec_cl._freed)

            # P2-R6-03 fault-injection regression: MemoryError in finalizer.detach() must never strand a lease.
            for fault_mode in ("commit", "release", "closed_release"):
                dec_fi = wh3.Decoder(desc)
                sl_fi = dec_fi.reserve_slot()
                class FailingFinalizer:
                    def detach(self) -> None:
                        raise MemoryError("injected detach OOM")
                sl_fi._finalizer = FailingFinalizer()  # type: ignore[assignment]
                if fault_mode == "commit":
                    sl_fi.payload[:s] = enc.emit_packet(0)
                    self.assertFalse(sl_fi.commit(0, s))
                    dec_fi.close()
                elif fault_mode == "release":
                    sl_fi.abort()
                    dec_fi.close()
                else:
                    dec_fi.close()
                    sl_fi.abort()
                gc.collect()
                self.assertEqual(dec_fi._storage_leases, 0)
                self.assertTrue(dec_fi._freed)

            for pid in range(1, k):
                done = dec.push_packet(pid, enc.emit_packet(pid))
                if pid + 1 < k:
                    self.assertFalse(done)
                else:
                    self.assertTrue(done)
            self.assertEqual(dec.recover(), msg)

    def test_emit_repairs_readonly_ctypes_and_message_view_fork(self) -> None:
        import array
        import sys

        k, s = 16, 64
        msg = bytes((i * 37 + 11) & 0xFF for i in range(k * s))
        desc = wh3.Descriptor(len(msg), s, seed=7)
        with wh3.Encoder(desc, msg) as enc:
            expected = bytearray(3 * s)
            enc.emit_range_into(k, 3, expected)

            # (a) Read-only memoryview over array("I")
            ro_ids = memoryview(array.array("I", [k, k + 1, k + 2])).toreadonly()
            out_ro = bytearray(3 * s)
            enc.emit_repairs_into(ro_ids, out_ro)
            self.assertEqual(out_ro, expected)
            ro_ids.release()

            # (b) Native-endian ctypes uint32 array (exports PEP-3118 "<I" on little-endian)
            c_ids = (ctypes.c_uint32 * 3)(k, k + 1, k + 2)
            out_ct = bytearray(3 * s)
            enc.emit_repairs_into(c_ids, out_ct)
            self.assertEqual(out_ct, expected)

            # Reject signed / non-native-endian / wrong-width buffers
            with self.assertRaises(TypeError):
                enc.emit_repairs_into(array.array("i", [k, k + 1, k + 2]), bytearray(3 * s))
            other_endian = (ctypes.c_uint32.__ctype_be__ if sys.byteorder == "little" else ctypes.c_uint32.__ctype_le__) * 3
            with self.assertRaises(TypeError):
                enc.emit_repairs_into(other_endian(k, k + 1, k + 2), bytearray(3 * s))

            # (c) Decoder.message_view() weakref finalizer must stay quiet across os.fork()
            if hasattr(os, "fork"):
                dec = wh3.Decoder(desc)
                try:
                    for pid in range(k):
                        dec.push_packet(pid, enc.emit_packet(pid))
                    mv = dec.message_view()
                    self.assertEqual(bytes(mv), msg)
                    r_fd, w_fd = os.pipe()
                    pid = os.fork()
                    if pid == 0:
                        os.close(r_fd)
                        os.dup2(w_fd, 2)
                        os.close(w_fd)
                        try:
                            del mv
                            gc.collect()
                            sys.stderr.flush()
                            os._exit(0)
                        except BaseException:
                            os._exit(2)
                    os.close(w_fd)
                    chunks = []
                    while True:
                        chunk = os.read(r_fd, 4096)
                        if not chunk:
                            break
                        chunks.append(chunk)
                    os.close(r_fd)
                    _, status = os.waitpid(pid, 0)
                    self.assertTrue(os.WIFEXITED(status) and os.WEXITSTATUS(status) == 0)
                    self.assertEqual(b"".join(chunks), b"")
                    mv.release()
                finally:
                    dec.close()

    def test_c_header_enum_and_status_parity(self) -> None:
        import re
        import wirehair_v3 as wh
        from pathlib import Path

        self.assertEqual(wh.result_string(wh.Result.UNSUPPORTED_ISA), "WirehairV3_UnsupportedIsa")
        err = wh.WirehairError(wh.Result.UNSUPPORTED_ISA)
        self.assertEqual(err.result, wh.Result.UNSUPPORTED_ISA)
        self.assertEqual(err.name, "WirehairV3_UnsupportedIsa")
        self.assertIn("WirehairV3_UnsupportedIsa", str(err))
        self.assertEqual(wh.result_string(-1), "WirehairV3_Unknown")
        self.assertEqual(wh.result_string(int(wh.Result.UNSUPPORTED_ISA) + 1), "WirehairV3_Unknown")

        self.assertEqual(int(wh.IsaOverride.NEON_SHA3), 9)
        self.assertEqual(int(wh.IsaOverride.WASM_SIMD128), 10)
        self.assertIsNone(wh.active_isa_name(-1))
        self.assertIsNone(wh.active_isa_name(int(wh.IsaOverride.WASM_SIMD128) + 1))

        for isa in wh.IsaOverride:
            name = wh.active_isa_name(isa)
            if name is not None:
                self.assertIsInstance(name, str)
                self.assertGreater(len(name), 0)
                req = wh.EncoderPlan.requirements(32, 0, isa_override=isa)
                self.assertGreater(req.arena_bytes, 0)
            else:
                with self.assertRaises(wh.WirehairError) as ctx:
                    wh.EncoderPlan.requirements(32, 0, isa_override=isa)
                self.assertEqual(ctx.exception.result, wh.Result.UNSUPPORTED_ISA)
                self.assertEqual(ctx.exception.name, "WirehairV3_UnsupportedIsa")

        hdr_path = Path(__file__).resolve().parents[3] / "include" / "wirehair" / "wirehair_v3.h"
        if hdr_path.is_file():
            hdr = hdr_path.read_text(encoding="utf-8")
            c_results = {
                m.group(1): int(m.group(2))
                for m in re.finditer(r"\bWirehairV3_([A-Za-z0-9_]+)\s*=\s*(\d+)\b", hdr)
                if not m.group(1).startswith(("Regime_", "Isa_")) and m.group(1) != "Padding"
            }
            self.assertEqual(len(c_results), len(wh.Result))
            for cname, val in c_results.items():
                self.assertEqual(wh.result_string(val), f"WirehairV3_{cname}")
                py_member = wh.Result(val)
                self.assertEqual(int(py_member), val)

            c_isas = {
                m.group(1).upper(): int(m.group(2))
                for m in re.finditer(r"\bWirehairV3Isa_([A-Za-z0-9_]+)\s*=\s*(\d+)\b", hdr)
                if m.group(1) != "Padding"
            }
            py_isas = {m.name: int(m.value) for m in wh.IsaOverride}
            self.assertEqual(py_isas, c_isas)


    def test_message_view_finalizer_disables_atexit(self) -> None:
        """WIREHAIR-R2-009: Decoder.message_view finalizer sets atexit = False (matching ReservedSlot)."""
        msg = make_payload(16 * 64, 41)
        desc = wh3.Descriptor(len(msg), 64, seed=41)
        repairs: list[tuple[int, bytes]] = []
        with wh3.Encoder(desc, msg) as enc:
            pkt_buf = bytearray(64)
            for r in range(20):
                n = enc.emit_packet_into(16 + r, pkt_buf)
                repairs.append((16 + r, bytes(pkt_buf[:n])))

        dec = wh3.Decoder(desc)
        try:
            for pid, pkt in repairs:
                if dec.push_packet(pid, pkt):
                    break
            mv = dec.message_view()
            self.assertEqual(bytes(mv), msg)

            matched = [
                (fin, info)
                for fin, info in list(weakref.finalize._registry.items())
                if getattr(info, "func", None) == dec._release_lease_only
            ]
            self.assertEqual(len(matched), 1)
            self.assertFalse(matched[0][0].atexit)
            self.assertFalse(matched[0][1].atexit)

            del matched
            mv.release()
            del mv
            gc.collect()
        finally:
            dec.close()

    def test_writable_buffer_unpinned_on_error_for_resize_retry(self) -> None:
        """Astra-R2: Failing *_into calls must release PEP-3118 export before unwinding into exc.__traceback__."""
        msg = make_payload(16 * 64, 77)
        desc = wh3.Descriptor(len(msg), 64, seed=77)
        with wh3.Encoder(desc, msg) as enc, wh3.Decoder(desc) as dec:
            for pid in range(16):
                self.assertEqual(dec.push_packet(pid, enc.emit_packet(pid)), pid == 15)

            # 1. emit_packet_into: resize inside live `except WirehairError as exc:` block
            buf = bytearray(8)
            try:
                enc.emit_packet_into(0, buf)
                self.fail("expected BUFFER_TOO_SMALL")
            except wh3.WirehairError as exc:
                self.assertEqual(exc.result, wh3.Result.BUFFER_TOO_SMALL)
                buf.extend(b"\x00" * 56)
                self.assertEqual(enc.emit_packet_into(0, buf), 64)
                self.assertEqual(bytes(buf), msg[:64])

            # 2. emit_repair_into
            buf = bytearray(8)
            try:
                enc.emit_repair_into(16, buf)
                self.fail("expected BUFFER_TOO_SMALL")
            except wh3.WirehairError as exc:
                self.assertEqual(exc.result, wh3.Result.BUFFER_TOO_SMALL)
                buf.extend(b"\x00" * 56)
                self.assertEqual(enc.emit_repair_into(16, buf), 64)

            # 3. emit_range_into
            buf = bytearray(8)
            try:
                enc.emit_range_into(16, 2, buf)
                self.fail("expected BUFFER_TOO_SMALL")
            except wh3.WirehairError as exc:
                self.assertEqual(exc.result, wh3.Result.BUFFER_TOO_SMALL)
                buf.extend(b"\x00" * 120)
                enc.emit_range_into(16, 2, buf)

            # 4. emit_repairs_into
            ids = array("I", [16, 17])
            buf = bytearray(8)
            try:
                enc.emit_repairs_into(ids, buf)
                self.fail("expected BUFFER_TOO_SMALL")
            except wh3.WirehairError as exc:
                self.assertEqual(exc.result, wh3.Result.BUFFER_TOO_SMALL)
                ids.append(18)
                buf.extend(b"\x00" * (3 * 64 - 8))
                enc.emit_repairs_into(ids, buf)

            # 5. recover_into
            buf = bytearray(8)
            try:
                dec.recover_into(buf)
                self.fail("expected BUFFER_TOO_SMALL")
            except wh3.WirehairError as exc:
                self.assertEqual(exc.result, wh3.Result.BUFFER_TOO_SMALL)
                buf.extend(b"\x00" * (len(msg) - 8))
                self.assertEqual(dec.recover_into(buf), len(msg))
                self.assertEqual(bytes(buf), msg)

            # 6. recover_block_into
            buf = bytearray(8)
            try:
                dec.recover_block_into(3, buf)
                self.fail("expected BUFFER_TOO_SMALL")
            except wh3.WirehairError as exc:
                self.assertEqual(exc.result, wh3.Result.BUFFER_TOO_SMALL)
                buf.extend(b"\x00" * 56)
                self.assertEqual(dec.recover_block_into(3, buf), 64)
                self.assertEqual(bytes(buf), msg[3 * 64 : 4 * 64])

    def test_r3_oversized_descriptor_pool_oserror_and_single_copy(self) -> None:
        # WH-BUG-02: valid 16 TiB wire descriptor rejected by default max_memory_bytes cap with
        # INVALID_SIZE, and raises MemoryError cleanly when max_memory_bytes=None.
        desc_16tib = wh3.Descriptor.validate(wh3.Descriptor(16 << 40, 64 << 20, seed=1).serialize())
        with self.assertRaises(wh3.WirehairError) as ctx:
            wh3.Decoder(desc_16tib)
        self.assertEqual(ctx.exception.result, wh3.Result.INVALID_SIZE)
        with self.assertRaises(wh3.WirehairError) as ctx_ext:
            wh3.Decoder(desc_16tib, use_external_output=True)
        self.assertEqual(ctx_ext.exception.result, wh3.Result.INVALID_SIZE)
        with self.assertRaises(MemoryError):
            wh3.Decoder(desc_16tib, max_memory_bytes=None)

        small_desc = wh3.Descriptor(1000, 64, seed=5)
        with self.assertRaises(wh3.WirehairError) as ctx_cap:
            wh3.Decoder(small_desc, max_memory_bytes=512)
        self.assertEqual(ctx_cap.exception.result, wh3.Result.INVALID_SIZE)

        # WH-BUG-07: native worker pool creation failure raises OSError instead of INVALID_INPUT.
        small_msg = make_payload(1000, 0xB07)
        with unittest.mock.patch.object(wh3._SUPPORT, "wh3_py_pool_create", return_value=0):
            with self.assertRaises(OSError):
                wh3.ThreadPool(4)
            with self.assertRaises(OSError):
                wh3.Encoder(small_desc, small_msg, workers=4)
            with self.assertRaises(OSError):
                wh3.Decoder(small_desc, workers=4)

        # WH-OPT-06: single-copy memoryview convenience methods return exact bytes incl. partial final block.
        with wh3.Encoder(small_desc, small_msg) as enc, wh3.Decoder(small_desc) as dec:
            k = small_desc.block_count
            p_last = enc.emit_packet(k - 1)
            self.assertIs(type(p_last), bytes)
            self.assertEqual(len(p_last), small_desc.final_block_bytes)
            self.assertEqual(p_last, small_msg[(k - 1) * 64 :])
            r0 = enc.emit_repair(k)
            self.assertIs(type(r0), bytes)
            self.assertEqual(len(r0), 64)
            self.assertFalse(dec.push_packet(k - 1, p_last))
            rid = k
            while not dec.push_packet(rid, enc.emit_repair(rid)):
                rid += 1
            rec = dec.recover()
            self.assertIs(type(rec), bytes)
            self.assertEqual(rec, small_msg)
            b_last = dec.recover_block(k - 1)
            self.assertIs(type(b_last), bytes)
            self.assertEqual(b_last, small_msg[(k - 1) * 64 :])

    def test_r6_settled_slot_precedence_and_flag_isa_rejection(self) -> None:
        desc = wh3.Descriptor(16 * 64, 64, seed=7)
        msg = make_payload(16 * 64, 0xA601)
        for bad_isa in (-1, 11, 99, 0x10000, -0x10000):
            with self.assertRaises(wh3.WirehairError) as ctx_e:
                wh3.Encoder(desc, msg, isa_override=bad_isa)  # type: ignore[arg-type]
            self.assertEqual(ctx_e.exception.result, wh3.Result.INVALID_INPUT)
            with self.assertRaises(wh3.WirehairError) as ctx_p:
                wh3.EncoderPlan(16, seed=7, isa_override=bad_isa)  # type: ignore[arg-type]
            self.assertEqual(ctx_p.exception.result, wh3.Result.INVALID_INPUT)
            with self.assertRaises(wh3.WirehairError) as ctx_d:
                wh3.Decoder(desc, isa_override=bad_isa)  # type: ignore[arg-type]
            self.assertEqual(ctx_d.exception.result, wh3.Result.INVALID_INPUT)

        with wh3.Encoder(desc, msg) as enc, wh3.Decoder(desc) as dec:
            # Already-aborted slot must raise INVALID_INPUT even when data_bytes is wrong (0 or 999).
            s1 = dec.reserve_slot()
            s1.abort()
            for bad_len in (0, 63, 65, 999):
                with self.assertRaises(wh3.WirehairError) as ctx_s1:
                    s1.commit(0, bad_len)
                self.assertEqual(ctx_s1.exception.result, wh3.Result.INVALID_INPUT)

            # Already-committed slot must raise INVALID_INPUT even when data_bytes is wrong.
            s2 = dec.reserve_slot()
            s2.payload[:] = enc.emit_packet(0)
            self.assertFalse(s2.commit(0, 64))
            for bad_len in (0, 63, 65):
                with self.assertRaises(wh3.WirehairError) as ctx_s2:
                    s2.commit(0, bad_len)
                self.assertEqual(ctx_s2.exception.result, wh3.Result.INVALID_INPUT)

            # Slot on an already-closed decoder must raise INVALID_INPUT even when data_bytes is wrong.
            s3 = dec.reserve_slot()
            dec.close()
            with self.assertRaises(wh3.WirehairError) as ctx_s3:
                s3.commit(1, 0)
            self.assertEqual(ctx_s3.exception.result, wh3.Result.INVALID_INPUT)
            s3.abort()


if __name__ == "__main__":
    unittest.main()
