#!/usr/bin/env node
// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Executable Node V8 Differential Parity & SIMD128 vs Scalar Speedup Benchmark:
//   node bindings/wasm/test_node.mjs <build_wasm_dir>

import assert from 'node:assert/strict';
import fs from 'node:fs';
import path from 'node:path';
import { performance } from 'node:perf_hooks';
import { fileURLToPath } from 'node:url';

import {
    loadWirehairModule,
    WirehairResult,
    WirehairIsaOverride,
    WIREHAIR_DESCRIPTOR_BYTES,
} from './wirehair.mjs';

const __dirname = path.dirname(fileURLToPath(import.meta.url));
const buildDir = path.resolve(process.argv[2] || path.join(__dirname, '..', '..', 'build_wasm'));
const simdPath = path.join(buildDir, 'wirehair_simd128.wasm');
const scalarPath = path.join(buildDir, 'wirehair_scalar.wasm');

if (!fs.existsSync(simdPath) || !fs.existsSync(scalarPath)) {
    console.error(`ERROR: missing wirehair_simd128.wasm or wirehair_scalar.wasm in ${buildDir}`);
    process.exit(1);
}

const FROZEN_EXPORTS = [
    'wirehair_v3_active_isa_name',
    'wirehair_v3_decoder_abort_slot',
    'wirehair_v3_decoder_commit_slot',
    'wirehair_v3_decoder_init',
    'wirehair_v3_decoder_message_view',
    'wirehair_v3_decoder_push_packet',
    'wirehair_v3_decoder_recover',
    'wirehair_v3_decoder_recover_block',
    'wirehair_v3_decoder_requirements',
    'wirehair_v3_decoder_reserve_slot',
    'wirehair_v3_decoder_try_decode',
    'wirehair_v3_descriptor_init',
    'wirehair_v3_descriptor_serialize',
    'wirehair_v3_descriptor_validate',
    'wirehair_v3_encoder_emit_packet',
    'wirehair_v3_encoder_emit_range',
    'wirehair_v3_encoder_emit_repair',
    'wirehair_v3_encoder_emit_repairs',
    'wirehair_v3_encoder_init',
    'wirehair_v3_encoder_init_with_plan',
    'wirehair_v3_encoder_requirements',
    'wirehair_v3_encoder_requirements_with_plan',
    'wirehair_v3_external_output_bytes',
    'wirehair_v3_plan_init',
    'wirehair_v3_plan_requirements',
    'wirehair_v3_result_string',
];

function fillDeterministic(buf, seed) {
    let s = (seed >>> 0) || 0x9e3779b9;
    for (let i = 0; i < buf.length; i++) {
        s ^= s << 13;
        s ^= s >>> 17;
        s ^= s << 5;
        buf[i] = (s + i * 37) & 0xff;
    }
}

function arraysEqual(a, b) {
    if (a.byteLength !== b.byteLength) return false;
    for (let i = 0; i < a.byteLength; i++) {
        if (a[i] !== b[i]) return false;
    }
    return true;
}

function makeLossSchedule(k, extraRepairs, lossPct, rngSeed) {
    let s = (rngSeed >>> 0) || 0x12345678;
    const nextU32 = () => {
        s ^= s << 13;
        s ^= s >>> 17;
        s ^= s << 5;
        return s >>> 0;
    };
    const ids = [];
    for (let i = 0; i < k; i++) {
        if ((nextU32() % 100) >= lossPct) {
            ids.push(i);
        }
    }
    let nextRep = k;
    while (ids.length < k + extraRepairs) {
        ids.push(nextRep++);
    }
    return ids;
}

async function main() {
    const simdBytes = fs.statSync(simdPath).size;
    const scalarBytes = fs.statSync(scalarPath).size;
    console.log(`[Wirehair WASM] Loading modules from ${buildDir}`);
    console.log(`  wirehair_simd128.wasm : ${simdBytes} bytes (${(simdBytes / 1024).toFixed(1)} KiB)`);
    console.log(`  wirehair_scalar.wasm  : ${scalarBytes} bytes (${(scalarBytes / 1024).toFixed(1)} KiB)`);

    const whSimd = await loadWirehairModule(simdPath);
    const whScalar = await loadWirehairModule(scalarPath);

    // 1. Verify zero imports & exact 26/26 WIREHAIR_3.0 C99 ABI + malloc + free + memory exports
    for (const [label, wh] of [['simd128', whSimd], ['scalar', whScalar]]) {
        const imps = WebAssembly.Module.imports(wh.module);
        assert.equal(imps.length, 0, `${label}: expected 0 imports`);
        const exps = WebAssembly.Module.exports(wh.module);
        const fnNames = new Set(exps.filter((e) => e.kind === 'function').map((e) => e.name));
        const whExports = [...fnNames].filter((n) => n.startsWith('wirehair_v3_')).sort();
        assert.deepEqual(whExports, FROZEN_EXPORTS, `${label}: WIREHAIR_3.0 26-symbol export mismatch`);
        assert.ok(fnNames.has('malloc') && fnNames.has('free'), `${label}: missing malloc/free`);
    }

    assert.equal(whSimd.activeIsaName(WirehairIsaOverride.Auto), 'WASM_SIMD128');
    assert.equal(whSimd.activeIsaName(WirehairIsaOverride.WASM_SIMD128), 'WASM_SIMD128');
    assert.equal(whSimd.activeIsaName(WirehairIsaOverride.Scalar), 'Scalar');
    assert.equal(whScalar.activeIsaName(WirehairIsaOverride.Auto), 'Scalar');
    assert.equal(whScalar.activeIsaName(WirehairIsaOverride.WASM_SIMD128), null);

    // 2. Differential Bit-Exact Parity Matrix (SIMD128 vs Scalar across Direct-W, Pc16 deg-6/deg-5, S-TAIL, zero-copy slots)
    const parityCases = [
        { k: 16,   blockBytes: 1408, messageBytes: 16 * 1408,   lossPct: 50, seed: 11, usePlan: true  },
        { k: 32,   blockBytes: 1408, messageBytes: 32 * 1408,   lossPct: 99, seed: 23, usePlan: true  },
        { k: 64,   blockBytes: 1408, messageBytes: 64 * 1408,   lossPct: 50, seed: 37, usePlan: false },
        { k: 100,  blockBytes: 137,  messageBytes: 13619,       lossPct: 50, seed: 53, usePlan: true  },
        { k: 256,  blockBytes: 1408, messageBytes: 256 * 1408,  lossPct: 50, seed: 71, usePlan: true  },
        { k: 1024, blockBytes: 1415, messageBytes: 1023 * 1415 + 37, lossPct: 1, seed: 83, usePlan: false },
        { k: 1024, blockBytes: 256,  messageBytes: 1024 * 256,  lossPct: 2,  seed: 85, usePlan: false },
        { k: 1024, blockBytes: 1408, messageBytes: 1024 * 1408, lossPct: 10, seed: 89, usePlan: false },
        { k: 1024, blockBytes: 1408, messageBytes: 1024 * 1408, lossPct: 50, seed: 97, usePlan: true  },
        { k: 1024, blockBytes: 1408, messageBytes: 1024 * 1408, lossPct: 99, seed: 101, usePlan: false },
        { k: 4096, blockBytes: 1408, messageBytes: 4096 * 1408, lossPct: 2,  seed: 127, usePlan: false },
        { k: 4096, blockBytes: 1408, messageBytes: 4096 * 1408, lossPct: 50, seed: 131, usePlan: false },
        { k: 58369, blockBytes: 64,   messageBytes: 58369 * 64,  lossPct: 10, seed: 157, usePlan: false },
    ];

    for (const tc of parityCases) {
        const msg = new Uint8Array(tc.messageBytes);
        fillDeterministic(msg, 0xA5000000 ^ (tc.k * 977 + tc.seed));

        const planSimd = tc.usePlan ? whSimd.createPlan({ blockCount: tc.k, seed: tc.seed }) : null;
        const planScal = tc.usePlan ? whScalar.createPlan({ blockCount: tc.k, seed: tc.seed }) : null;

        const encSimd = whSimd.createEncoder({
            message: msg,
            blockBytes: tc.blockBytes,
            seed: tc.seed,
            plan: planSimd,
            maxBatchPackets: 32,
        });
        const encScal = whScalar.createEncoder({
            message: msg,
            blockBytes: tc.blockBytes,
            seed: tc.seed,
            plan: planScal,
            maxBatchPackets: 32,
        });
        const encSimdScalarOv = whSimd.createEncoder({
            message: msg,
            blockBytes: tc.blockBytes,
            seed: tc.seed,
            isaOverride: WirehairIsaOverride.Scalar,
            maxBatchPackets: 8,
        });

        const wireDescSimd = encSimd.serializeDescriptor();
        const wireDescScal = encScal.serializeDescriptor();
        assert.equal(wireDescSimd.byteLength, WIREHAIR_DESCRIPTOR_BYTES);
        assert.ok(arraysEqual(wireDescSimd, wireDescScal), `K=${tc.k}: descriptor mismatch`);
        const parsedDesc = whSimd.validateWireDescriptor(wireDescSimd);
        assert.equal(parsedDesc.messageBytes, tc.messageBytes);
        assert.equal(parsedDesc.blockBytes, tc.blockBytes);

        const batchSimd = encSimd.emitRangeView(tc.k, 16).slice();
        const batchScal = encScal.emitRangeView(tc.k, 16).slice();
        assert.ok(arraysEqual(batchSimd, batchScal), `K=${tc.k} S=${tc.blockBytes}: emitRangeView SIMD128 vs Scalar mismatch`);
        const batchOv = encSimdScalarOv.emitRangeView(tc.k, 8);
        assert.ok(arraysEqual(batchSimd.subarray(0, 8 * tc.blockBytes), batchOv), `K=${tc.k}: Scalar override mismatch`);
        encSimdScalarOv.destroy();

        const decSimd = whSimd.createDecoder({
            messageBytes: tc.messageBytes,
            blockBytes: tc.blockBytes,
            seed: tc.seed,
            useExternalOutput: (tc.k === 256),
        });
        const decScal = whScalar.createDecoder({
            messageBytes: tc.messageBytes,
            blockBytes: tc.blockBytes,
            seed: tc.seed,
        });

        const sched = makeLossSchedule(tc.k, 24, tc.lossPct, tc.seed * 1337 + tc.k);
        let simdDone = false;
        let scalDone = false;
        let simdPkts = 0;
        let scalPkts = 0;

        for (const pid of sched) {
            const pSimd = encSimd.emitPacketView(pid);
            const pScal = encScal.emitPacketView(pid);
            assert.ok(arraysEqual(pSimd, pScal), `K=${tc.k} pid=${pid}: emitPacketView mismatch`);

            if (!simdDone) {
                const slotObj = decSimd.reserveSlot();
                slotObj.view.subarray(0, pSimd.byteLength).set(pSimd);
                let rc = decSimd.commitSlot(slotObj.slot, pid, pSimd.byteLength);
                simdPkts++;
                if (rc === WirehairResult.NeedMore && simdPkts >= tc.k) {
                    rc = decSimd.tryDecode();
                }
                if (rc === WirehairResult.Success) {
                    simdDone = true;
                } else {
                    assert.equal(rc, WirehairResult.NeedMore, `K=${tc.k}: unexpected SIMD decode status ${rc}`);
                }
            }
            if (!scalDone) {
                const rc = decScal.pushPacket(pid, pScal);
                scalPkts++;
                if (rc === WirehairResult.Success) {
                    scalDone = true;
                } else {
                    assert.equal(rc, WirehairResult.NeedMore, `K=${tc.k}: unexpected Scalar decode status ${rc}`);
                }
            }
            if (simdDone && scalDone) break;
        }

        assert.ok(simdDone && scalDone, `K=${tc.k}: failed to decode within K+24 packets`);
        assert.equal(simdPkts, scalPkts, `K=${tc.k}: SIMD128 (${simdPkts}) vs Scalar (${scalPkts}) packet count drift`);

        const viewSimd = decSimd.messageView();
        const viewScal = decScal.messageView();
        assert.ok(arraysEqual(viewSimd, msg), `K=${tc.k}: SIMD128 recovered message mismatch`);
        assert.ok(arraysEqual(viewScal, msg), `K=${tc.k}: Scalar recovered message mismatch`);

        const lastBlkSimd = decSimd.recoverBlockCopy(tc.k - 1);
        const lastOff = (tc.k - 1) * tc.blockBytes;
        assert.ok(arraysEqual(lastBlkSimd, msg.subarray(lastOff)), `K=${tc.k}: recoverBlockCopy final block mismatch`);

        const goodNext = encSimd.emitRepairView(tc.k + 50).slice();
        goodNext[0] ^= 0xff;
        assert.equal(decSimd.pushPacket(tc.k + 50, goodNext), WirehairResult.DuplicateConflict);

        decSimd.destroy();
        decScal.destroy();
        encSimd.destroy();
        encScal.destroy();
        if (planSimd) planSimd.destroy();
        if (planScal) planScal.destroy();
    }
    console.log(`[Wirehair WASM] PASS: ${parityCases.length}/${parityCases.length} bit-exact SIMD128 == Scalar parity suites verified.`);

    // 3. Node V8 SIMD128 vs Scalar Throughput / Latency Speedup Benchmark
    const benchConfigs = [
        { label: 'Plan Warm Enc (K=32,   S=1408, Direct-W)', mode: 'warm_enc', k: 32,   s: 1408,  lossPct: 50, iters: 400 },
        { label: 'Plan Warm Enc (K=256,  S=1408, Pc16)',     mode: 'warm_enc', k: 256,  s: 1408,  lossPct: 50, iters: 120 },
        { label: 'Plan Warm Enc (K=1024, S=1408, Pc16)',     mode: 'warm_enc', k: 1024, s: 1408,  lossPct: 50, iters: 36  },
        { label: 'Plan Warm Enc (K=1024, S=16384, Bulk)',    mode: 'warm_enc', k: 1024, s: 16384, lossPct: 50, iters: 8   },
        { label: 'Cold Enc      (K=1024, S=1408, Pc16)',     mode: 'cold_enc', k: 1024, s: 1408,  lossPct: 50, iters: 28  },
        { label: 'Decode L50    (K=256,  S=1408, 50% loss)', mode: 'decode',   k: 256,  s: 1408,  lossPct: 50, iters: 90  },
        { label: 'Decode L50    (K=1024, S=1408, 50% loss)', mode: 'decode',   k: 1024, s: 1408,  lossPct: 50, iters: 24  },
        { label: 'Decode L99    (K=1024, S=1408, 99% loss)', mode: 'decode',   k: 1024, s: 1408,  lossPct: 99, iters: 24  },
        { label: 'Decode L50    (K=1024, S=16384, Bulk)',    mode: 'decode',   k: 1024, s: 16384, lossPct: 50, iters: 6   },
        { label: 'Decode L50    (K=4096, S=1408, 50% loss)', mode: 'decode',   k: 4096, s: 1408,  lossPct: 50, iters: 6   },
    ];

    function measureBench(wh, cfg) {
        const msgBytes = cfg.k * cfg.s;
        const msgBuf = wh.allocAligned(msgBytes, 64);
        fillDeterministic(msgBuf.view(), 0x51510000 ^ cfg.k);
        const repairCount = Math.max(16, Math.ceil((cfg.k * cfg.lossPct) / 100));

        if (cfg.mode === 'warm_enc') {
            const plan = wh.createPlan({ blockCount: cfg.k, seed: 77 });
            const enc = wh.createEncoder({
                messagePtr: msgBuf.ptr,
                messageBytes: msgBytes,
                blockBytes: cfg.s,
                seed: 77,
                plan,
                maxBatchPackets: repairCount,
            });
            for (let w = 0; w < 3; w++) {
                const rc = wh.exports.wirehair_v3_encoder_init_with_plan(
                    plan.handle, enc._desc.ptr, msgBuf.ptr, 0, enc._arena.ptr, enc._arena.byteLength, enc._idsBuf.ptr
                );
                assert.equal(rc, WirehairResult.Success);
                const h = new DataView(wh.memory.buffer).getUint32(enc._idsBuf.ptr, true);
                assert.equal(
                    wh.exports.wirehair_v3_encoder_emit_range(h, cfg.k, repairCount, enc._outBuf.ptr, cfg.s),
                    WirehairResult.Success
                );
            }
            const t0 = performance.now();
            for (let it = 0; it < cfg.iters; it++) {
                wh.exports.wirehair_v3_encoder_init_with_plan(
                    plan.handle, enc._desc.ptr, msgBuf.ptr, 0, enc._arena.ptr, enc._arena.byteLength, enc._idsBuf.ptr
                );
                const h = new DataView(wh.memory.buffer).getUint32(enc._idsBuf.ptr, true);
                wh.exports.wirehair_v3_encoder_emit_range(h, cfg.k, repairCount, enc._outBuf.ptr, cfg.s);
            }
            const elapsedMs = performance.now() - t0;
            enc.destroy();
            plan.destroy();
            msgBuf.free();
            const totalBytes = cfg.iters * msgBytes;
            return { msPerOp: elapsedMs / cfg.iters, mbs: (totalBytes / (1024 * 1024)) / (elapsedMs / 1000) };
        }

        if (cfg.mode === 'cold_enc') {
            const enc = wh.createEncoder({
                messagePtr: msgBuf.ptr,
                messageBytes: msgBytes,
                blockBytes: cfg.s,
                seed: 77,
                maxBatchPackets: repairCount,
            });
            for (let w = 0; w < 2; w++) {
                wh.exports.wirehair_v3_encoder_init(
                    enc._desc.ptr, msgBuf.ptr, 0, enc._arena.ptr, enc._arena.byteLength, enc._idsBuf.ptr
                );
                const h = new DataView(wh.memory.buffer).getUint32(enc._idsBuf.ptr, true);
                wh.exports.wirehair_v3_encoder_emit_range(h, cfg.k, repairCount, enc._outBuf.ptr, cfg.s);
            }
            const t0 = performance.now();
            for (let it = 0; it < cfg.iters; it++) {
                wh.exports.wirehair_v3_encoder_init(
                    enc._desc.ptr, msgBuf.ptr, 0, enc._arena.ptr, enc._arena.byteLength, enc._idsBuf.ptr
                );
                const h = new DataView(wh.memory.buffer).getUint32(enc._idsBuf.ptr, true);
                wh.exports.wirehair_v3_encoder_emit_range(h, cfg.k, repairCount, enc._outBuf.ptr, cfg.s);
            }
            const elapsedMs = performance.now() - t0;
            enc.destroy();
            msgBuf.free();
            const totalBytes = cfg.iters * msgBytes;
            return { msPerOp: elapsedMs / cfg.iters, mbs: (totalBytes / (1024 * 1024)) / (elapsedMs / 1000) };
        }

        const enc = wh.createEncoder({
            messagePtr: msgBuf.ptr,
            messageBytes: msgBytes,
            blockBytes: cfg.s,
            seed: 77,
        });
        const sched = makeLossSchedule(cfg.k, 12, cfg.lossPct, 0xBEEF00 + cfg.k + cfg.lossPct);
        const rxSlab = wh.allocAligned(sched.length * cfg.s, 64);
        for (let i = 0; i < sched.length; i++) {
            const p = enc.emitPacketView(sched[i]);
            rxSlab.view().subarray(i * cfg.s, i * cfg.s + p.byteLength).set(p);
        }
        const dec = wh.createDecoder({ messageBytes: msgBytes, blockBytes: cfg.s, seed: 77 });

        const runOneDecode = () => {
            dec.reset();
            for (let i = 0; i < sched.length; i++) {
                const rc = wh.exports.wirehair_v3_decoder_push_packet(
                    dec.handle,
                    sched[i],
                    rxSlab.ptr + i * cfg.s,
                    cfg.s
                );
                if (rc === WirehairResult.Success) return;
            }
            throw new Error(`Benchmark decode did not converge for K=${cfg.k}`);
        };

        for (let w = 0; w < 2; w++) runOneDecode();
        const t0 = performance.now();
        for (let it = 0; it < cfg.iters; it++) runOneDecode();
        const elapsedMs = performance.now() - t0;

        dec.destroy();
        rxSlab.free();
        enc.destroy();
        msgBuf.free();
        const totalBytes = cfg.iters * msgBytes;
        return { msPerOp: elapsedMs / cfg.iters, mbs: (totalBytes / (1024 * 1024)) / (elapsedMs / 1000) };
    }

    console.log('\n=== Wirehair V3 Node V8 WebAssembly SIMD128 vs Scalar Throughput Table ===');
    console.log(
        'Workload'.padEnd(42) +
        'Scalar (MB/s)'.padStart(15) +
        'SIMD128 (MB/s)'.padStart(16) +
        'Scalar (ms)'.padStart(13) +
        'SIMD128 (ms)'.padStart(14) +
        'Speedup'.padStart(10)
    );
    console.log('-'.repeat(110));

    for (const cfg of benchConfigs) {
        const sc = measureBench(whScalar, cfg);
        const sm = measureBench(whSimd, cfg);
        const speedup = sm.mbs / sc.mbs;
        console.log(
            cfg.label.padEnd(42) +
            sc.mbs.toFixed(1).padStart(15) +
            sm.mbs.toFixed(1).padStart(16) +
            sc.msPerOp.toFixed(3).padStart(13) +
            sm.msPerOp.toFixed(3).padStart(14) +
            `${speedup.toFixed(2)}x`.padStart(10)
        );
    }
}

main().catch((err) => {
    console.error(err);
    process.exit(1);
});
