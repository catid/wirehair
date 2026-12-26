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

import * as whEsm from './wirehair.mjs';
import {
    loadWirehairModule,
    WirehairResult,
    WirehairRegime,
    WirehairIsaOverride,
    WirehairEncoderPlan,
    WirehairEncoder,
    WirehairDecoder,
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
        { k: 64,   blockBytes: 1200, messageBytes: 64 * 1200,   lossPct: 50, seed: 39,  usePlan: true  },
        { k: 256,  blockBytes: 1400, messageBytes: 255 * 1400 + 73, lossPct: 50, seed: 73, usePlan: false },
        { k: 2048, blockBytes: 72,   messageBytes: 2048 * 72,   lossPct: 25, seed: 109, usePlan: true  },
        { k: 2048, blockBytes: 1200, messageBytes: 2048 * 1200, lossPct: 25, seed: 113, usePlan: false },
        { k: 2048, blockBytes: 1400, messageBytes: 2048 * 1400, lossPct: 50, seed: 119, usePlan: true  },
        { k: 58369, blockBytes: 64,   messageBytes: 58369 * 64,  lossPct: 10, seed: 157, usePlan: false },
        { k: 58369, blockBytes: 72,   messageBytes: 58369 * 72,  lossPct: 5,  seed: 163, usePlan: false },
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

    // 2b. Systematic Hostile WASM Contract, Lifecycle & C-Header/.d.ts Parity Suite (TA-W01, TA-W02, TA-W03, TA-W13)
    function testHeaderAndDtsParity() {
        const hdrPath = path.join(__dirname, '..', '..', 'include', 'wirehair', 'wirehair_v3.h');
        const dtsPath = path.join(__dirname, 'wirehair.d.ts');
        const hdr = fs.readFileSync(hdrPath, 'utf8');
        const dts = fs.readFileSync(dtsPath, 'utf8');

        const parseCEnum = (prefix) => {
            const out = new Map();
            const re = new RegExp(`\\b${prefix}([A-Za-z0-9_]+)\\s*=\\s*(0x[0-9a-fA-F]+|\\d+)`, 'g');
            let m;
            while ((m = re.exec(hdr)) !== null) {
                if (m[1] === 'Padding') continue;
                out.set(m[1], Number(m[2]));
            }
            return out;
        };

        const cResults = parseCEnum('WirehairV3_');
        assert.equal(cResults.size, Object.keys(WirehairResult).length, 'WirehairResult count drift vs wirehair_v3.h');
        for (const [name, code] of cResults) {
            assert.equal(WirehairResult[name], code, `WirehairResult.${name} mismatch vs wirehair_v3.h`);
            assert.equal(whSimd.resultString(code), `WirehairV3_${name}`, `resultString(${code}) mismatch`);
        }

        const cRegimes = parseCEnum('WirehairV3Regime_');
        assert.equal(cRegimes.size, Object.keys(WirehairRegime).length, 'WirehairRegime count drift vs wirehair_v3.h');
        for (const [name, code] of cRegimes) {
            assert.equal(WirehairRegime[name], code, `WirehairRegime.${name} mismatch vs wirehair_v3.h`);
        }

        const cIsas = parseCEnum('WirehairV3Isa_');
        assert.equal(cIsas.size, Object.keys(WirehairIsaOverride).length, 'WirehairIsaOverride count drift vs wirehair_v3.h');
        for (const [name, code] of cIsas) {
            assert.equal(WirehairIsaOverride[name], code, `WirehairIsaOverride.${name} mismatch vs wirehair_v3.h`);
        }

        // TA-W03: Every `export declare const|class|function` in wirehair.d.ts MUST exist on wirehair.mjs at runtime!
        const dtsValueExports = [...dts.matchAll(/^export\s+declare\s+(?:const|class|function)\s+([A-Za-z0-9_]+)/gm)].map((m) => m[1]);
        assert.ok(dtsValueExports.length >= 10, 'Failed to parse value exports from wirehair.d.ts');
        for (const sym of dtsValueExports) {
            assert.ok(sym in whEsm && whEsm[sym] !== undefined, `wirehair.d.ts declares runtime export '${sym}' missing from wirehair.mjs`);
        }
    }

    function testHostilePacketAndDescriptorLengths() {
        const msgBytes = 15 * 64 + 19; // K = 16, finalBlockBytes = 19
        const msg = new Uint8Array(msgBytes);
        fillDeterministic(msg, 0xCAFE1234);
        const enc = new WirehairEncoder(whSimd, { message: msg, blockBytes: 64, seed: 5 });
        const dec = new WirehairDecoder(whSimd, { messageBytes: msgBytes, blockBytes: 64, seed: 5 });
        assert.ok(enc instanceof WirehairEncoder && enc instanceof whSimd.WirehairEncoder);
        assert.ok(dec instanceof WirehairDecoder && dec instanceof whSimd.WirehairDecoder);

        // TA-W01: Oversized and undersized external Uint8Array inputs MUST NEVER overflow `_pktStage`!
        const canary = whSimd.allocAligned(256, 64);
        canary.view().fill(0x5A);
        for (const badLen of [0, 1, 18, 20, 63, 65, 128, 65536]) {
            const pkt = new Uint8Array(badLen);
            pkt.fill(0xEE);
            if (badLen !== 64) {
                assert.equal(dec.pushPacket(0, pkt), WirehairResult.InvalidSize, `pid=0 badLen=${badLen}`);
                assert.equal(dec.pushPacket(16, pkt), WirehairResult.InvalidSize, `pid=16 badLen=${badLen}`);
            }
            if (badLen !== 19) {
                assert.equal(dec.pushPacket(15, pkt), WirehairResult.InvalidSize, `tail pid=15 badLen=${badLen}`);
            }
        }
        // Oversized/undersized views backed by WASM linear memory itself
        const wasmSliceBuf = whSimd.allocAligned(128, 64);
        assert.equal(dec.pushPacket(0, wasmSliceBuf.view().subarray(0, 0)), WirehairResult.InvalidSize);
        assert.equal(dec.pushPacket(0, wasmSliceBuf.view().subarray(0, 63)), WirehairResult.InvalidSize);
        assert.equal(dec.pushPacket(0, wasmSliceBuf.view().subarray(0, 65)), WirehairResult.InvalidSize);
        assert.equal(dec.pushPacket(15, wasmSliceBuf.view().subarray(0, 64)), WirehairResult.InvalidSize);
        wasmSliceBuf.free();

        assert.throws(() => dec.pushPacket(0, [1, 2, 3]), TypeError);
        assert.ok(canary.view().every((b) => b === 0x5A), 'TA-W01: adjacent WASM heap corrupted by invalid pushPacket');
        canary.free();

        // Descriptor length mismatches
        for (const badDescLen of [0, 16, 31, 33, 128]) {
            assert.throws(() => whSimd.validateWireDescriptor(new Uint8Array(badDescLen)), RangeError);
        }
        assert.throws(() => whSimd.validateWireDescriptor('not-bytes'), RangeError);

        enc.destroy();
        dec.destroy();
    }

    function testHostileAllocAlignedAndU32Bounds() {
        for (const badBytes of [-1, -64, 1.5, NaN, Infinity, 0x7FFFFF01, 0x100000000, '64']) {
            assert.throws(() => whSimd.allocAligned(badBytes, 64), RangeError);
        }
        for (const badAlign of [0, -8, 3, 24, 1.5, 131072, 0x80000000]) {
            assert.throws(() => whSimd.allocAligned(64, badAlign), RangeError);
        }
        const buf = whSimd.allocAligned(64, 64);
        assert.equal(buf.ptr & 63, 0);
        buf.view().fill(0xA5);
        buf.free();
        buf.free(); // idempotent double-free safe
        assert.throws(() => buf.view(), /freed/);

        const msg = new Uint8Array(16 * 64);
        fillDeterministic(msg, 0x99887766);
        const enc = whSimd.createEncoder({ message: msg, blockBytes: 64, seed: 9 });
        const dec = whSimd.createDecoder({ messageBytes: msg.byteLength, blockBytes: 64, seed: 9 });

        for (const badU32 of [-1, 1.5, NaN, 0x100000000]) {
            assert.throws(() => enc.emitPacketView(badU32), RangeError);
            assert.throws(() => enc.emitRepairView(badU32), RangeError);
            assert.throws(() => enc.emitRangeView(16, badU32), RangeError);
            assert.throws(() => enc.emitRangeView(badU32, 1), RangeError);
            assert.throws(() => enc.emitRepairsView([badU32]), RangeError);
            assert.throws(() => dec.pushPacket(badU32, new Uint8Array(64)), RangeError);
            assert.throws(() => dec.abortSlot(badU32), RangeError);
            assert.throws(() => dec.commitSlot(badU32, 0, 64), RangeError);
            assert.throws(() => dec.commitSlot(0, badU32, 64), RangeError);
            assert.throws(() => dec.commitSlot(0, 0, badU32), RangeError);
            assert.throws(() => dec.recoverBlockCopy(badU32), RangeError);
            assert.throws(() => whSimd.activeIsaName(badU32), RangeError);
            assert.throws(() => whSimd.resultString(badU32), RangeError);
            assert.throws(() => whSimd.createPlan({ blockCount: badU32 }), RangeError);
            assert.throws(() => whSimd.createPlan({ blockCount: 16, seed: badU32 }), RangeError);
        }

        // TA-W02(a): `_ensureBatchCap` overflow must leave existing `_outBuf`/`_idsBuf` live (no UAF/double-free)
        assert.throws(() => enc.emitRangeView(16, 0x04000000), RangeError);
        assert.ok(arraysEqual(enc.emitPacketView(0).slice(), msg.subarray(0, 64)));

        enc.destroy();
        dec.destroy();
    }

    function testPostDestroyAndReservationLifecycle() {
        const msg = new Uint8Array(16 * 64 - 7);
        fillDeterministic(msg, 0x13572468);
        const plan = new WirehairEncoderPlan(whSimd, { blockCount: 16, seed: 12 });
        const enc = new WirehairEncoder(whSimd, { message: msg, blockBytes: 64, seed: 12, plan });
        const dec = new WirehairDecoder(whSimd, {
            messageBytes: msg.byteLength,
            blockBytes: 64,
            seed: 12,
            maxExtraRepairs: 2,
        });

        // Push systematic 1..15 (leaving systematic slot 0 free + 2 extra slots free),
        // then reserve systematic slot 0 BEFORE decoding and hold it open across decode!
        for (let pid = 1; pid < 16; pid++) {
            assert.equal(dec.pushPacket(pid, enc.emitPacketView(pid)), WirehairResult.NeedMore);
        }
        const ex0 = dec.reserveSlot();
        const ex1 = dec.reserveSlot();
        const sysHeld = dec.reserveSlot();
        assert.ok(sysHeld.slot < 16, `expected systematic slot < 16, got ${sysHeld.slot}`);
        dec.abortSlot(ex0.slot);
        dec.abortSlot(ex1.slot);
        sysHeld.view.fill(0xDE);

        assert.equal(dec.pushPacket(16, enc.emitRepairView(16)), WirehairResult.Success);
        // `messageView()` must refuse with `WirehairV3_NotReady` while systematic slot 0 is reserved,
        // whereas `recoverCopy()` MUST succeed from authoritative backup blocks (`TA-W02`)!
        assert.throws(() => dec.messageView(), /WirehairV3_NotReady/);
        assert.ok(arraysEqual(dec.recoverCopy(), msg), 'TA-W02: recoverCopy failed under open reservation');
        assert.ok(sysHeld.view.every((b) => b === 0xDE), 'Reserved systematic slot was mutated during decode!');
        dec.abortSlot(sysHeld.slot);
        assert.ok(arraysEqual(dec.messageView(), msg));

        // Failed constructor cleanup & destroyed-plan rejection
        assert.throws(() => whSimd.createEncoder({ message: new Uint8Array(10), blockBytes: 4, seed: 0 }));
        assert.throws(() => whSimd.createDecoder({ messageBytes: 10, blockBytes: 4, seed: 0 }));
        assert.throws(() => whSimd.createEncoder({
            message: msg,
            blockBytes: 64,
            seed: 12,
            maxBatchPackets: 0x04000000,
        }), RangeError);

        plan.destroy();
        plan.destroy(); // idempotent
        assert.throws(() => whSimd.createEncoder({ message: msg, blockBytes: 64, seed: 12, plan }), TypeError);

        enc.destroy();
        enc.destroy(); // idempotent
        assert.throws(() => enc.emitPacketView(0), /destroyed/);
        assert.throws(() => enc.emitRepairView(16), /destroyed/);
        assert.throws(() => enc.emitRangeView(16, 2), /destroyed/);
        assert.throws(() => enc.emitRepairsView([16, 17]), /destroyed/);
        assert.throws(() => enc.serializeDescriptor(), /destroyed/);

        dec.destroy();
        dec.destroy(); // idempotent
        assert.throws(() => dec.reset(), /destroyed/);
        assert.throws(() => dec.reserveSlot(), /destroyed/);
        assert.throws(() => dec.abortSlot(0), /destroyed/);
        assert.throws(() => dec.commitSlot(0, 0, 64), /destroyed/);
        assert.throws(() => dec.tryDecode(), /destroyed/);
        assert.throws(() => dec.pushPacket(0, new Uint8Array(64)), /destroyed/);
        assert.throws(() => dec.messageView(), /destroyed/);
        assert.throws(() => dec.recoverCopy(), /destroyed/);
        assert.throws(() => dec.recoverBlockCopy(0), /destroyed/);
    }

    function testShortStripAllRemaindersParity() {
        // WIREHAIR-R2-001: Exercise all 7 short-strip remainders {8,16,24,32,40,48,56}
        // (both pure 8B-multiple and combined short-strip + S-TAIL) across Direct-W (K=16),
        // Pc16 deg-6 piv5_cols (K=128), and Pc16 deg-5 piv4_tape (K=1025).
        for (const k of [16, 128, 1025]) {
            for (const rem of [8, 16, 24, 32, 40, 48, 56]) {
                for (const tailExtra of [0, 9]) {
                    const blockBytes = 64 + rem + tailExtra;
                    const msgBytes = k * blockBytes - (tailExtra ? 3 : 0);
                    const seed = (k * 31 + rem * 7 + tailExtra) >>> 0;
                    const msg = new Uint8Array(msgBytes);
                    fillDeterministic(msg, 0x77000000 ^ seed);

                    const usePlan = ((rem >> 3) & 1) === 1;
                    const pSimd = usePlan ? whSimd.createPlan({ blockCount: k, seed }) : null;
                    const pScal = usePlan ? whScalar.createPlan({ blockCount: k, seed }) : null;
                    const eSimd = whSimd.createEncoder({ message: msg, blockBytes, seed, plan: pSimd, maxBatchPackets: 8 });
                    const eScal = whScalar.createEncoder({ message: msg, blockBytes, seed, plan: pScal, maxBatchPackets: 8 });

                    const repSimd = eSimd.emitRangeView(k, 8).slice();
                    const repScal = eScal.emitRangeView(k, 8).slice();
                    assert.ok(
                        arraysEqual(repSimd, repScal),
                        `WIREHAIR-R2-001: short-strip encode mismatch at K=${k}, S=${blockBytes} (rem=${rem}, tail=${tailExtra})`
                    );

                    const decSimd = whSimd.createDecoder({ messageBytes: msgBytes, blockBytes, seed });
                    const sched = makeLossSchedule(k, 16, 50, seed ^ 0x55AA);
                    let solved = false;
                    for (const pid of sched) {
                        const pkt = eSimd.emitPacketView(pid);
                        const rc = decSimd.pushPacket(pid, pkt);
                        if (rc === WirehairResult.Success) {
                            solved = true;
                            break;
                        }
                        assert.equal(rc, WirehairResult.NeedMore);
                    }
                    assert.ok(solved, `WIREHAIR-R2-001: decode did not converge at K=${k}, S=${blockBytes}`);
                    assert.ok(
                        arraysEqual(decSimd.messageView(), msg),
                        `WIREHAIR-R2-001: short-strip decode corruption at K=${k}, S=${blockBytes}`
                    );

                    decSimd.destroy();
                    eSimd.destroy();
                    eScal.destroy();
                    if (pSimd) pSimd.destroy();
                    if (pScal) pScal.destroy();
                }
            }
        }
    }

    function testPlanRefcountAndCrossInstanceGuard() {
        // WIREHAIR-R2-004: Destroying a WirehairEncoderPlan while Pc16 encoders still borrow it
        // must immediately block new encoders while keeping the native plan arena alive until
        // the last attached encoder is destroyed. Also reject cross-instance plans.
        const k = 128;
        const s = 1200;
        const seed = 313;
        const msgA = new Uint8Array(k * s);
        const msgB = new Uint8Array(k * s);
        fillDeterministic(msgA, 0x11112222);
        fillDeterministic(msgB, 0x33334444);

        const foreignPlan = whScalar.createPlan({ blockCount: k, seed });
        assert.throws(
            () => whSimd.createEncoder({ message: msgA, blockBytes: s, seed, plan: foreignPlan }),
            TypeError
        );

        const plan = whSimd.createPlan({ blockCount: k, seed });
        const refEncA = whScalar.createEncoder({ message: msgA, blockBytes: s, seed, plan: foreignPlan });
        const refEncB = whScalar.createEncoder({ message: msgB, blockBytes: s, seed, plan: foreignPlan });

        const encA = whSimd.createEncoder({ message: msgA, blockBytes: s, seed, plan, maxBatchPackets: 8 });
        const encB = whSimd.createEncoder({ message: msgB, blockBytes: s, seed, plan, maxBatchPackets: 8 });

        // Destroy plan BEFORE using or destroying encA / encB!
        plan.destroy();
        assert.equal(plan.handle, 0);
        assert.throws(() => whSimd.createEncoder({ message: msgA, blockBytes: s, seed, plan }), TypeError);

        // Churn & poison WASM heap so any prematurely freed plan arena would be overwritten with 0xFE
        const churn = [];
        for (let i = 0; i < 64; i++) {
            const b = whSimd.allocAligned(16384, 64);
            b.view().fill(0xFE);
            churn.push(b);
        }

        assert.ok(
            arraysEqual(encA.emitRangeView(k, 8).slice(), refEncA.emitRangeView(k, 8).slice()),
            'WIREHAIR-R2-004: encA repair corrupted after plan.destroy() + heap poison'
        );
        encA.destroy();
        encA.destroy(); // idempotent: must NOT double-decrement plan refcount!

        for (let i = 0; i < 32; i++) {
            const b = whSimd.allocAligned(16384, 64);
            b.view().fill(0xEF);
            churn.push(b);
        }

        assert.ok(
            arraysEqual(encB.emitRangeView(k, 8).slice(), refEncB.emitRangeView(k, 8).slice()),
            'WIREHAIR-R2-004: encB repair corrupted after encA.destroy() + heap poison'
        );
        encB.destroy();
        for (const b of churn) b.free();

        refEncA.destroy();
        refEncB.destroy();
        foreignPlan.destroy();
    }

    function testWasmBackedMessageDetachOnMemoryGrow() {
        // WIREHAIR-R2-005: Passing `decoder.messageView()` (or any Uint8Array backed by
        // `wh.memory.buffer`) to `createEncoder` must survive `memory.grow` triggered by
        // internal `_desc`, `_arena`, or `_outBuf` allocations.
        const k = 64;
        const s = 1200;
        const seed = 419;
        const orig = new Uint8Array(k * s);
        fillDeterministic(orig, 0xCAFE1234);

        const srcEnc = whSimd.createEncoder({ message: orig, blockBytes: s, seed });
        const dec = whSimd.createDecoder({ messageBytes: orig.byteLength, blockBytes: s, seed });
        const sched = makeLossSchedule(k, 16, 50, seed);
        for (const pid of sched) {
            if (dec.pushPacket(pid, srcEnc.emitPacketView(pid)) === WirehairResult.Success) break;
        }
        srcEnc.destroy();

        // Fill slack near current linear-memory ceiling so `_arena` allocation itself triggers `memory.grow`!
        const memBefore = whSimd.memory.buffer.byteLength;
        const pressure = whSimd.allocAligned(memBefore, 64);
        pressure.view().fill(0x33);
        const memAfterPressure = whSimd.memory.buffer.byteLength;

        const liveView = dec.messageView();
        assert.equal(liveView.buffer, whSimd.memory.buffer);

        // Request enough batch capacity + arena to deterministically grow linear memory inside WirehairEncoder constructor
        const forceGrowBatch = Math.ceil((memAfterPressure + (2 << 20)) / s);
        const relayEnc = whSimd.createEncoder({
            message: liveView,
            blockBytes: s,
            seed: 521,
            maxBatchPackets: forceGrowBatch,
        });
        assert.ok(
            whSimd.memory.buffer.byteLength > memAfterPressure,
            'Expected WASM linear memory to grow during WirehairEncoder construction'
        );
        assert.equal(liveView.byteLength, 0, 'Pre-grow messageView ArrayBuffer should now be detached');

        // Also verify passing an ALREADY-detached Uint8Array is rejected cleanly with TypeError
        assert.throws(
            () => whSimd.createEncoder({ message: liveView, blockBytes: s, seed: 521 }),
            (err) => err instanceof TypeError || err.code === WirehairResult.InvalidSize
        );

        const relayDec = whScalar.createDecoder({ messageBytes: orig.byteLength, blockBytes: s, seed: 521 });
        const relaySched = makeLossSchedule(k, 16, 99, 521);
        let recovered = false;
        for (const pid of relaySched) {
            if (relayDec.pushPacket(pid, relayEnc.emitPacketView(pid).slice()) === WirehairResult.Success) {
                recovered = true;
                break;
            }
        }
        assert.ok(recovered, 'WIREHAIR-R2-005: relay decode did not converge');
        assert.ok(arraysEqual(relayDec.messageView(), orig), 'WIREHAIR-R2-005: relay message mismatch after memory.grow');

        relayDec.destroy();
        relayEnc.destroy();
        pressure.free();
        dec.destroy();

        // WIREHAIR-R2-2: Reject OOB messagePtr/messageBytes and missing message without WASM heap leaks or OOB traps
        assert.throws(() => whSimd.createEncoder({ messageBytes: 4096, blockBytes: 1024 }), TypeError);
        assert.throws(
            () => whSimd.createEncoder({ message: new Uint8Array(64), messagePtr: 64, messageBytes: 64, blockBytes: 64 }),
            TypeError
        );
        assert.throws(
            () => whSimd.createEncoder({
                messagePtr: whSimd.memory.buffer.byteLength - 16,
                messageBytes: 4096,
                blockBytes: 1024,
            }),
            RangeError
        );
        assert.throws(
            () => whSimd.createEncoder({ messagePtr: 64, messageBytes: 0, blockBytes: 64 }),
            RangeError
        );
    }

    // Astra-R2: On 32-bit wasm32, wirehair_v3_external_output_bytes returns 0 when K*S overflows 32-bit size_t (4 GiB)
    assert.equal(whSimd.exports.wirehair_v3_external_output_bytes(0x100000000n, 65536), 0n);
    assert.equal(whScalar.exports.wirehair_v3_external_output_bytes(0x100000000n, 65536), 0n);

    testHeaderAndDtsParity();
    testHostilePacketAndDescriptorLengths();
    testHostileAllocAlignedAndU32Bounds();
    testPostDestroyAndReservationLifecycle();
    testShortStripAllRemaindersParity();
    testPlanRefcountAndCrossInstanceGuard();
    testWasmBackedMessageDetachOnMemoryGrow();
    testR3EmitRepairsViewWasmBackedIdsDetachAndMaxMem();
    testR6IsaFlagRejectionAndZeroOffsetPushPacket();
    console.log('[Wirehair WASM] PASS: Hostile contract, lifecycle, short-strip & memory.grow suite (TA-W01..13 + R2-001/004/005 + R3 + R6) verified.');

    function testR6IsaFlagRejectionAndZeroOffsetPushPacket() {
        const k = 16;
        const blockBytes = 64;
        const msg = new Uint8Array(k * blockBytes);
        fillDeterministic(msg, 0xA6001);

        // Passing legacy bitflag 0x10000 or out-of-range ISA overrides must fail closed with
        // WirehairV3_InvalidInput instead of borrowing transient staging memory (UAF).
        for (const badIsa of [11, 99, 0x10000, 0x10001, 0x7FFFFFFF, 0xFFFFFFFF]) {
            assert.throws(
                () => whSimd.createEncoder({ message: msg, blockBytes, seed: 3, isaOverride: badIsa }),
                /WirehairV3_InvalidInput/
            );
            assert.throws(
                () => whSimd.createPlan({ blockCount: k, seed: 3, isaOverride: badIsa }),
                /WirehairV3_InvalidInput/
            );
            assert.throws(
                () => whSimd.createDecoder({ messageBytes: msg.byteLength, blockBytes, seed: 3, isaOverride: badIsa }),
                /WirehairV3_InvalidInput/
            );
        }

        // Valid WASM linear-memory view starting at byteOffset === 0 must not fail as NULL in pushPacket.
        const enc = whSimd.createEncoder({ message: msg, blockBytes, seed: 3 });
        const dec = whSimd.createDecoder({ messageBytes: msg.byteLength, blockBytes, seed: 3 });
        const pkt0 = enc.emitPacketView(0).slice();
        const savedZero = new Uint8Array(whSimd.memory.buffer, 0, blockBytes).slice();
        try {
            const zeroView = new Uint8Array(whSimd.memory.buffer, 0, blockBytes);
            zeroView.set(pkt0);
            assert.equal(dec.pushPacket(0, zeroView), WirehairResult.NeedMore);
        } finally {
            new Uint8Array(whSimd.memory.buffer, 0, blockBytes).set(savedZero);
        }
        for (let pid = 1; pid < k; pid++) {
            const rc = dec.pushPacket(pid, enc.emitPacketView(pid));
            if (pid + 1 === k) {
                assert.equal(rc, WirehairResult.Success);
            } else {
                assert.equal(rc, WirehairResult.NeedMore);
            }
        }
        assert.ok(arraysEqual(dec.messageView(), msg));
        dec.destroy();
        enc.destroy();
    }

    function testR3EmitRepairsViewWasmBackedIdsDetachAndMaxMem() {
        // WH-BUG-05: Pass a Uint32Array backed directly by whSimd.memory.buffer to emitRepairsView
        // with a batch size large enough to force _ensureBatchCap() -> memory.grow(), detaching the
        // caller's typed array mid-call.
        const k = 32;
        const blockBytes = 4096;
        const msg = new Uint8Array(k * blockBytes);
        fillDeterministic(msg, 0xB0605);
        const enc = whSimd.createEncoder({
            message: msg,
            blockBytes,
            seed: 9,
            maxBatchPackets: 1,
        });
        // Compute a batch count guaranteed to exceed current WASM linear memory spare capacity.
        const batchCount = Math.max(512, Math.ceil((whSimd.memory.buffer.byteLength + 65536) / blockBytes));
        const idsAlloc = whSimd.allocAligned(batchCount * 4, 16);
        const wasmBackedIds = new Uint32Array(whSimd.memory.buffer, idsAlloc.ptr, batchCount);
        for (let i = 0; i < batchCount; i++) {
            wasmBackedIds[i] = k + i * 3;
        }
        const beforeBytes = whSimd.memory.buffer.byteLength;
        const batchOut = enc.emitRepairsView(wasmBackedIds).slice();
        assert.ok(whSimd.memory.buffer.byteLength > beforeBytes, 'WH-BUG-05 test must trigger WASM memory.grow()');
        assert.equal(wasmBackedIds.byteLength, 0, 'WH-BUG-05 test expected wasmBackedIds to detach on memory.grow()');
        assert.equal(batchOut.byteLength, batchCount * blockBytes);
        for (const idx of [0, 1, 7, Math.floor(batchCount / 2), batchCount - 1]) {
            const single = enc.emitRepairView(k + idx * 3);
            const slice = batchOut.subarray(idx * blockBytes, (idx + 1) * blockBytes);
            assert.ok(arraysEqual(slice, single), `WH-BUG-05 repair mismatch at batch index ${idx}`);
        }
        idsAlloc.free();
        enc.destroy();

        // WH-BUG-02: maxMemoryBytes cap rejects oversized decoder configurations.
        assert.throws(
            () => whSimd.createDecoder({ messageBytes: 65536, blockBytes: 1024, seed: 1, maxMemoryBytes: 1024 }),
            RangeError
        );
        assert.throws(
            () => whSimd.createDecoder({ messageBytes: 128 * 1024 * 1024, blockBytes: 1024 * 1024, seed: 1, useExternalOutput: true, maxMemoryBytes: 64 * 1024 * 1024 }),
            RangeError
        );
        assert.throws(
            () => whSimd.createDecoder({ messageBytes: 3n * (1024n ** 3n), blockBytes: 64 * 1024 * 1024, seed: 1 }),
            /WirehairV3_InvalidSize/
        );
        assert.throws(
            () => whSimd.createDecoder({ messageBytes: 16n * (1024n ** 4n), blockBytes: 64 * 1024 * 1024, seed: 1 }),
            /WirehairV3_InvalidSize/
        );
    }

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
