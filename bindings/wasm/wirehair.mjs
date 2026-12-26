// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Zero-Copy Freestanding Browser / Worker / Node ESM Bindings for Wirehair V3 (`WIREHAIR_3.0`).
// Exposes live `Uint8Array` views directly into `wasm.memory.buffer` with zero hot-path allocations.

export const WirehairResult = Object.freeze({
    Success:            0,
    NeedMore:           1,
    InvalidInput:       2,
    InvalidSize:        3,
    UnsupportedVersion: 4,
    UnsupportedProfile: 5,
    CorruptPayload:     6,
    BufferTooSmall:     7,
    UnalignedArena:     8,
    PoolFull:           9,
    DuplicateConflict:  10,
    BadSeed:            11,
    NotReady:           12,
    UnsupportedIsa:     13,
});

export const WirehairRegime = Object.freeze({
    Pc16: 0,
    Pc32: 1,
});

export const WirehairIsaOverride = Object.freeze({
    Auto:         0,
    Scalar:       1,
    SSSE3:        2,
    AVX2:         3,
    AVX2_GFNI:    4,
    AVX512:       5,
    AVX512_GFNI:  6,
    NEON:         7,
    NEON_PMULL:   8,
    NEON_SHA3:    9,
    WASM_SIMD128: 10,
});

export const WIREHAIR_DESCRIPTOR_BYTES = 32;
export const WIREHAIR_ARENA_ALIGNMENT  = 64;
export const WIREHAIR_PROFILE_DEFAULT  = 0x574856334B303032n;

const MAX_WASM_ALLOC_BYTES = 0x7FFFFF00;
const kWasmCtx = Symbol('WirehairWasmContext');
const utf8Decoder = new TextDecoder();

function assertU32(val, name) {
    if (typeof val !== 'number' || !Number.isInteger(val) || val < 0 || val > 0xFFFFFFFF) {
        throw new RangeError(`${name} must be an integer in [0, 4294967295], got ${String(val)}`);
    }
    return val;
}

function assertU64BigInt(val, name) {
    if (typeof val === 'bigint') {
        if (val < 0n || val > 0xFFFFFFFFFFFFFFFFn) {
            throw new RangeError(`${name} must be in [0, 2^64 - 1], got ${String(val)}`);
        }
        return val;
    }
    if (typeof val === 'number' && Number.isSafeInteger(val) && val >= 0) {
        return BigInt(val);
    }
    throw new RangeError(`${name} must be a non-negative safe integer or uint64 BigInt, got ${String(val)}`);
}

function resolveCtx(wasmOrCtx, maybeOpts, className) {
    if (wasmOrCtx && typeof wasmOrCtx === 'object') {
        if (wasmOrCtx[kWasmCtx]) {
            if (!maybeOpts || typeof maybeOpts !== 'object') {
                throw new TypeError(`${className} options must be an object`);
            }
            return { ctx: wasmOrCtx[kWasmCtx], opts: maybeOpts };
        }
    }
    throw new TypeError(
        `${className} requires a loaded WirehairWasm module: use wh.create${className.replace('Wirehair', '')}(opts), ` +
        `new wh.${className}(opts), or new ${className}(wh, opts)`
    );
}

function readCString(memory, ptr) {
    const p = ptr >>> 0;
    if (p === 0) return null;
    const u8 = new Uint8Array(memory.buffer);
    let end = p;
    while (end < u8.length && u8[end] !== 0) end++;
    return utf8Decoder.decode(u8.subarray(p, end));
}

async function resolveWasmModule(wasmSource) {
    if (wasmSource instanceof WebAssembly.Module) {
        return wasmSource;
    }
    if (wasmSource instanceof ArrayBuffer || ArrayBuffer.isView(wasmSource)) {
        const bytes = ArrayBuffer.isView(wasmSource)
            ? new Uint8Array(wasmSource.buffer, wasmSource.byteOffset, wasmSource.byteLength)
            : new Uint8Array(wasmSource);
        return WebAssembly.compile(bytes);
    }
    if (typeof Response !== 'undefined' && wasmSource instanceof Response) {
        if (typeof WebAssembly.compileStreaming === 'function') {
            return WebAssembly.compileStreaming(wasmSource);
        }
        return WebAssembly.compile(await wasmSource.arrayBuffer());
    }
    if (typeof wasmSource === 'string' || wasmSource instanceof URL) {
        const isNode = typeof process !== 'undefined' && !!(process.versions && process.versions.node);
        if (isNode && (typeof wasmSource === 'string' ? !/^https?:\/\//.test(wasmSource) : wasmSource.protocol === 'file:')) {
            const fs = await import('node:fs/promises');
            const bytes = await fs.readFile(wasmSource);
            return WebAssembly.compile(bytes);
        }
        const resp = await fetch(wasmSource);
        if (!resp.ok) {
            throw new Error(`Failed to fetch Wirehair WASM (${resp.status}): ${String(wasmSource)}`);
        }
        if (typeof WebAssembly.compileStreaming === 'function') {
            return WebAssembly.compileStreaming(resp);
        }
        return WebAssembly.compile(await resp.arrayBuffer());
    }
    throw new TypeError('Unsupported wasmSource passed to loadWirehairModule()');
}

function checkStatus(exports, memory, rc, context) {
    if (rc !== WirehairResult.Success) {
        const name = readCString(memory, exports.wirehair_v3_result_string(rc)) || `WirehairV3Result(${rc})`;
        const err = new Error(`${context} failed: ${name} (${rc})`);
        err.code = rc;
        err.resultName = name;
        throw err;
    }
}

export class WirehairEncoderPlan {
    constructor(wasm, options) {
        const { ctx, opts } = resolveCtx(wasm, options, 'WirehairEncoderPlan');
        const {
            blockCount,
            seed = 0,
            profileId = 0n,
            isaOverride = WirehairIsaOverride.Auto,
            prefixRepairCache = 0,
        } = opts;

        this._ctx = ctx;
        this._arena = null;
        this._refCount = 1;
        this._destroyed = false;
        this.handle = 0;

        try {
            const kU32 = assertU32(blockCount, 'blockCount');
            const seedU32 = assertU32(seed, 'seed');
            const profU64 = assertU64BigInt(profileId, 'profileId');
            const isaU32 = assertU32(isaOverride, 'isaOverride');
            const prefU32 = assertU32(prefixRepairCache, 'prefixRepairCache');

            ctx.writePlanOptions(ctx.OFF_OPTS, isaU32, prefU32);
            let rc = ctx.ex.wirehair_v3_plan_requirements(
                profU64,
                kU32,
                seedU32,
                ctx.OFF_OPTS,
                ctx.OFF_REQ
            );
            checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_plan_requirements');
            this.requirements = ctx.readPlanRequirements(ctx.OFF_REQ);
            this._arena = ctx.allocAligned(this.requirements.arenaBytes, this.requirements.arenaAlignment);
            rc = ctx.ex.wirehair_v3_plan_init(
                profU64,
                kU32,
                seedU32,
                ctx.OFF_OPTS,
                this._arena.ptr,
                this._arena.byteLength,
                ctx.OFF_OUT0
            );
            checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_plan_init');
            this.handle = ctx.dv().getUint32(ctx.OFF_OUT0, true) >>> 0;
            this.isaOverride = isaU32;
        } catch (err) {
            this.destroy();
            throw err;
        }
    }

    _retain() {
        if (this._destroyed || !this.handle) {
            throw new TypeError('plan must be a live WirehairEncoderPlan');
        }
        this._refCount += 1;
    }

    _release() {
        if (this._refCount > 0) {
            this._refCount -= 1;
            if (this._refCount === 0 && this._arena) {
                this._arena.free();
                this._arena = null;
            }
        }
    }

    destroy() {
        if (this._destroyed) return;
        this._destroyed = true;
        this.handle = 0;
        this._release();
    }
}

export class WirehairEncoder {
    constructor(wasm, options) {
        const { ctx, opts } = resolveCtx(wasm, options, 'WirehairEncoder');
        const {
            message,
            messagePtr = 0,
            messageBytes,
            blockBytes,
            seed = 0,
            profileId = 0n,
            isaOverride = WirehairIsaOverride.Auto,
            plan = null,
            maxBatchPackets = 1,
        } = opts;

        this._ctx = ctx;
        this._desc = null;
        this._arena = null;
        this._outBuf = null;
        this._idsBuf = null;
        this._plan = null;
        this._batchCap = 0;
        this.handle = 0;

        let tempMsg = null;
        try {
            if (message !== undefined && !(message instanceof Uint8Array)) {
                throw new TypeError('message must be a Uint8Array when provided');
            }
            if (message && message.buffer && message.buffer.detached === true) {
                throw new TypeError('message ArrayBuffer is detached');
            }
            const srcPtrIn = assertU32(messagePtr, 'messagePtr');
            if (!message && srcPtrIn === 0) {
                throw new TypeError('WirehairEncoder requires either message (Uint8Array) or non-zero messagePtr');
            }
            if (message && srcPtrIn !== 0) {
                throw new TypeError('WirehairEncoder accepts either message or messagePtr, not both');
            }
            // WIREHAIR-R2-005: Capture WASM-backed message offset/length BEFORE any allocAligned()
            // call can grow `ctx.memory` and detach `message.buffer`.
            const msgIsOwnWasm = Boolean(message && message.buffer === ctx.memory.buffer);
            const msgOwnOffset = msgIsOwnWasm ? (message.byteOffset >>> 0) : 0;
            const msgOwnLength = msgIsOwnWasm ? (message.byteLength >>> 0) : 0;
            const msgLenBig = message ? BigInt(message.byteLength) : assertU64BigInt(messageBytes, 'messageBytes');
            if (srcPtrIn !== 0) {
                const memBytes = BigInt(ctx.memory.buffer.byteLength);
                if (msgLenBig <= 0n || BigInt(srcPtrIn) + msgLenBig > memBytes) {
                    throw new RangeError(
                        `messagePtr (${srcPtrIn}) + messageBytes (${String(msgLenBig)}) exceeds WASM linear memory (${String(memBytes)})`
                    );
                }
            }
            const blockBytesU32 = assertU32(blockBytes, 'blockBytes');
            const seedU32 = assertU32(seed, 'seed');
            const profU64 = assertU64BigInt(profileId, 'profileId');
            const isaU32 = assertU32(isaOverride, 'isaOverride');
            const batchCapIn = assertU32(maxBatchPackets, 'maxBatchPackets');

            let planHandle = 0;
            if (plan !== null) {
                if (!(plan instanceof WirehairEncoderPlan) || plan._ctx !== ctx || !plan.handle || plan._destroyed) {
                    throw new TypeError('plan must be a live WirehairEncoderPlan from the same WirehairWasm instance');
                }
                planHandle = plan.handle;
                plan._retain();
                this._plan = plan;
            }

            this._desc = ctx.allocAligned(WIREHAIR_DESCRIPTOR_BYTES, 16);
            ctx.writeDescriptor(this._desc.ptr, {
                profileId: profU64,
                messageBytes: msgLenBig,
                blockBytes: blockBytesU32,
                seed: seedU32,
            });
            ctx.writeEncoderOptions(ctx.OFF_OPTS, isaU32);

            let rc;
            if (planHandle) {
                rc = ctx.ex.wirehair_v3_encoder_requirements_with_plan(planHandle, this._desc.ptr, ctx.OFF_OPTS, ctx.OFF_REQ);
                checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_encoder_requirements_with_plan');
            } else {
                rc = ctx.ex.wirehair_v3_encoder_requirements(this._desc.ptr, ctx.OFF_OPTS, ctx.OFF_REQ);
                checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_encoder_requirements');
            }
            this.requirements = ctx.readRequirements(ctx.OFF_REQ);
            this.blockBytes = this.requirements.blockBytes;
            this.blockCount = this.requirements.blockCount;
            this.messageBytes = this.requirements.messageBytes;

            this._arena = ctx.allocAligned(this.requirements.arenaBytes, this.requirements.arenaAlignment);
            let srcPtr = srcPtrIn;
            if (srcPtr === 0) {
                if (msgIsOwnWasm) {
                    if (msgOwnOffset !== 0 && !ctx.overlapsScratch(msgOwnOffset, msgOwnLength)) {
                        srcPtr = msgOwnOffset;
                    } else {
                        tempMsg = ctx.allocAligned(msgOwnLength, 64);
                        tempMsg.view().set(new Uint8Array(ctx.memory.buffer, 0, msgOwnLength));
                        srcPtr = tempMsg.ptr;
                    }
                } else {
                    tempMsg = ctx.allocAligned(message.byteLength, 64);
                    tempMsg.view().set(message);
                    srcPtr = tempMsg.ptr;
                }
            }

            if (planHandle) {
                rc = ctx.ex.wirehair_v3_encoder_init_with_plan(
                    planHandle,
                    this._desc.ptr,
                    srcPtr,
                    ctx.OFF_OPTS,
                    this._arena.ptr,
                    this._arena.byteLength,
                    ctx.OFF_OUT0
                );
            } else {
                rc = ctx.ex.wirehair_v3_encoder_init(
                    this._desc.ptr,
                    srcPtr,
                    ctx.OFF_OPTS,
                    this._arena.ptr,
                    this._arena.byteLength,
                    ctx.OFF_OUT0
                );
            }
            if (tempMsg) {
                tempMsg.free();
                tempMsg = null;
            }
            checkStatus(ctx.ex, ctx.memory, rc, plan ? 'wirehair_v3_encoder_init_with_plan' : 'wirehair_v3_encoder_init');
            this.handle = ctx.dv().getUint32(ctx.OFF_OUT0, true) >>> 0;

            const batchCap = Math.max(1, batchCapIn);
            const outBytes = batchCap * this.blockBytes;
            const idsBytes = batchCap * 4;
            if (!Number.isSafeInteger(outBytes) || outBytes > MAX_WASM_ALLOC_BYTES ||
                !Number.isSafeInteger(idsBytes) || idsBytes > MAX_WASM_ALLOC_BYTES) {
                throw new RangeError(`Batch capacity ${batchCap} * ${this.blockBytes} exceeds WASM allocation limit`);
            }
            this._outBuf = ctx.allocAligned(outBytes, 64);
            this._idsBuf = ctx.allocAligned(idsBytes, 16);
            this._batchCap = batchCap;
        } catch (err) {
            if (tempMsg) tempMsg.free();
            this.destroy();
            throw err;
        }
    }

    _assertAlive() {
        if (!this.handle) {
            throw new Error('WirehairEncoder has been destroyed');
        }
    }

    _ensureBatchCap(count) {
        const cap = assertU32(count, 'count');
        if (cap > this._batchCap) {
            const outBytes = cap * this.blockBytes;
            const idsBytes = cap * 4;
            if (!Number.isSafeInteger(outBytes) || outBytes > MAX_WASM_ALLOC_BYTES ||
                !Number.isSafeInteger(idsBytes) || idsBytes > MAX_WASM_ALLOC_BYTES) {
                throw new RangeError(`Batch capacity ${cap} * ${this.blockBytes} exceeds WASM allocation limit`);
            }
            const newOut = this._ctx.allocAligned(outBytes, 64);
            let newIds;
            try {
                newIds = this._ctx.allocAligned(idsBytes, 16);
            } catch (err) {
                newOut.free();
                throw err;
            }
            if (this._outBuf) this._outBuf.free();
            if (this._idsBuf) this._idsBuf.free();
            this._outBuf = newOut;
            this._idsBuf = newIds;
            this._batchCap = cap;
        }
    }

    /** Zero-copy packet emission returning a live Uint8Array view into WASM linear memory. */
    emitPacketView(packetId) {
        this._assertAlive();
        const pid = assertU32(packetId, 'packetId');
        const ctx = this._ctx;
        const rc = ctx.ex.wirehair_v3_encoder_emit_packet(
            this.handle,
            pid,
            this._outBuf.ptr,
            this.blockBytes,
            ctx.OFF_OUT0
        );
        checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_encoder_emit_packet');
        const n = ctx.dv().getUint32(ctx.OFF_OUT0, true);
        return new Uint8Array(ctx.memory.buffer, this._outBuf.ptr, n);
    }

    /** Zero-copy single repair emission returning a live Uint8Array view into WASM linear memory. */
    emitRepairView(repairId) {
        this._assertAlive();
        const rid = assertU32(repairId, 'repairId');
        const ctx = this._ctx;
        const rc = ctx.ex.wirehair_v3_encoder_emit_repair(
            this.handle,
            rid,
            this._outBuf.ptr,
            this.blockBytes,
            0
        );
        checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_encoder_emit_repair');
        return new Uint8Array(ctx.memory.buffer, this._outBuf.ptr, this.blockBytes);
    }

    /** Zero-copy contiguous repair range emission returning a live Uint8Array view of `count * blockBytes`. */
    emitRangeView(firstRepairId, count) {
        this._assertAlive();
        const firstId = assertU32(firstRepairId, 'firstRepairId');
        const n = assertU32(count, 'count');
        this._ensureBatchCap(Math.max(1, n));
        const ctx = this._ctx;
        const rc = ctx.ex.wirehair_v3_encoder_emit_range(
            this.handle,
            firstId,
            n,
            this._outBuf.ptr,
            this.blockBytes
        );
        checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_encoder_emit_range');
        return new Uint8Array(ctx.memory.buffer, this._outBuf.ptr, n * this.blockBytes);
    }

    /** Zero-copy indexed repair batch emission returning a live Uint8Array view of `repairIds.length * blockBytes`. */
    emitRepairsView(repairIds) {
        this._assertAlive();
        if (!repairIds || typeof repairIds.length !== 'number') {
            throw new TypeError('repairIds must be an array-like list of uint32 repair IDs');
        }
        const n = assertU32(repairIds.length, 'repairIds.length');
        const snapIds = new Uint32Array(n);
        for (let i = 0; i < n; i++) {
            snapIds[i] = assertU32(repairIds[i], `repairIds[${i}]`);
        }
        this._ensureBatchCap(Math.max(1, n));
        const ctx = this._ctx;
        if (n > 0) {
            new Uint32Array(ctx.memory.buffer, this._idsBuf.ptr, n).set(snapIds);
        }
        const rc = ctx.ex.wirehair_v3_encoder_emit_repairs(
            this.handle,
            this._idsBuf.ptr,
            n,
            this._outBuf.ptr,
            this.blockBytes
        );
        checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_encoder_emit_repairs');
        return new Uint8Array(ctx.memory.buffer, this._outBuf.ptr, n * this.blockBytes);
    }

    serializeDescriptor() {
        this._assertAlive();
        const ctx = this._ctx;
        const rc = ctx.ex.wirehair_v3_descriptor_serialize(this._desc.ptr, ctx.OFF_OUT0, WIREHAIR_DESCRIPTOR_BYTES);
        checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_descriptor_serialize');
        return new Uint8Array(ctx.memory.buffer, ctx.OFF_OUT0, WIREHAIR_DESCRIPTOR_BYTES).slice();
    }

    destroy() {
        if (this._idsBuf) { this._idsBuf.free(); this._idsBuf = null; }
        if (this._outBuf) { this._outBuf.free(); this._outBuf = null; }
        if (this._arena)  { this._arena.free();  this._arena = null; }
        if (this._desc)   { this._desc.free();   this._desc = null; }
        if (this._plan)   {
            const p = this._plan;
            this._plan = null;
            p._release();
        }
        this._batchCap = 0;
        this.handle = 0;
    }
}

export class WirehairDecoder {
    constructor(wasm, options) {
        const { ctx, opts } = resolveCtx(wasm, options, 'WirehairDecoder');
        const {
            messageBytes,
            blockBytes,
            seed = 0,
            profileId = 0n,
            isaOverride = WirehairIsaOverride.Auto,
            maxExtraRepairs = 16,
            useExternalOutput = false,
            maxMemoryBytes = MAX_WASM_ALLOC_BYTES,
        } = opts;

        this._ctx = ctx;
        this._desc = null;
        this._extOut = null;
        this._arena = null;
        this._pktStage = null;
        this.handle = 0;

        try {
            const msgLenBig = assertU64BigInt(messageBytes, 'messageBytes');
            const blockBytesU32 = assertU32(blockBytes, 'blockBytes');
            const seedU32 = assertU32(seed, 'seed');
            const profU64 = assertU64BigInt(profileId, 'profileId');
            const isaU32 = assertU32(isaOverride, 'isaOverride');
            const extraU32 = assertU32(maxExtraRepairs, 'maxExtraRepairs');
            const maxMemBig = assertU64BigInt(maxMemoryBytes, 'maxMemoryBytes');

            this._desc = ctx.allocAligned(WIREHAIR_DESCRIPTOR_BYTES, 16);
            ctx.writeDescriptor(this._desc.ptr, {
                profileId: profU64,
                messageBytes: msgLenBig,
                blockBytes: blockBytesU32,
                seed: seedU32,
            });

            let extPtr = 0;
            let extBytes = 0;
            if (useExternalOutput) {
                const extBig = ctx.ex.wirehair_v3_external_output_bytes(msgLenBig, blockBytesU32);
                if (extBig === 0n || extBig > BigInt(MAX_WASM_ALLOC_BYTES)) {
                    throw new RangeError(`External output buffer size ${String(extBig)} exceeds WASM allocation limit`);
                }
                extBytes = Number(extBig);
                this._extOut = ctx.allocAligned(extBytes, 64);
                extPtr = this._extOut.ptr;
            }

            ctx.writeDecoderOptions(ctx.OFF_OPTS, {
                isaOverride: isaU32,
                maxExtraRepairs: extraU32,
                externalOutputPtr: extPtr,
                externalOutputBytes: extBytes,
            });
            let rc = ctx.ex.wirehair_v3_decoder_requirements(this._desc.ptr, ctx.OFF_OPTS, ctx.OFF_REQ);
            checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_decoder_requirements');
            this.requirements = ctx.readRequirements(ctx.OFF_REQ);
            this.blockBytes = this.requirements.blockBytes;
            this.blockCount = this.requirements.blockCount;
            this.messageBytes = this.requirements.messageBytes;
            this.finalBlockBytes = this.requirements.finalBlockBytes;

            if (BigInt(this.requirements.arenaBytes) + BigInt(extBytes) > maxMemBig) {
                throw new RangeError(`Decoder memory ${this.requirements.arenaBytes + extBytes} exceeds maxMemoryBytes ${String(maxMemBig)}`);
            }
            this._arena = ctx.allocAligned(this.requirements.arenaBytes, this.requirements.arenaAlignment);
            this._pktStage = ctx.allocAligned(this.blockBytes, 64);
            this._arenaBytes = this._arena.byteLength;
            this._isaOverride = isaU32;
            this._maxExtraRepairs = extraU32;
            this._extPtr = extPtr;
            this._extBytes = extBytes;

            rc = ctx.ex.wirehair_v3_decoder_init(
                this._desc.ptr,
                ctx.OFF_OPTS,
                this._arena.ptr,
                this._arenaBytes,
                ctx.OFF_OUT0
            );
            checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_decoder_init');
            this.handle = ctx.dv().getUint32(ctx.OFF_OUT0, true) >>> 0;
        } catch (err) {
            this.destroy();
            throw err;
        }
    }

    _assertAlive() {
        if (!this.handle) {
            throw new Error('WirehairDecoder has been destroyed');
        }
    }

    /** Re-initialize decoder in place inside the existing pre-allocated arena (0 allocations!). */
    reset() {
        this._assertAlive();
        const ctx = this._ctx;
        ctx.writeDecoderOptions(ctx.OFF_OPTS, {
            isaOverride: this._isaOverride,
            maxExtraRepairs: this._maxExtraRepairs,
            externalOutputPtr: this._extPtr,
            externalOutputBytes: this._extBytes,
        });
        const rc = ctx.ex.wirehair_v3_decoder_init(
            this._desc.ptr,
            ctx.OFF_OPTS,
            this._arena.ptr,
            this._arenaBytes,
            ctx.OFF_OUT0
        );
        checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_decoder_init(reset)');
        this.handle = ctx.dv().getUint32(ctx.OFF_OUT0, true) >>> 0;
    }

    /** Reserve a direct zero-copy receive slot in WASM linear memory (`hot_alloc == 0`). */
    reserveSlot() {
        this._assertAlive();
        const ctx = this._ctx;
        const rc = ctx.ex.wirehair_v3_decoder_reserve_slot(this.handle, ctx.OFF_OUT0, ctx.OFF_OUT1, ctx.OFF_OUT2);
        checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_decoder_reserve_slot');
        const v = ctx.dv();
        const slot = v.getUint32(ctx.OFF_OUT0, true);
        const ptr  = v.getUint32(ctx.OFF_OUT1, true) >>> 0;
        const cap  = v.getUint32(ctx.OFF_OUT2, true);
        return {
            slot,
            ptr,
            capacity: cap,
            view: new Uint8Array(ctx.memory.buffer, ptr, cap),
        };
    }

    abortSlot(slot) {
        this._assertAlive();
        const s = assertU32(slot, 'slot');
        const ctx = this._ctx;
        const rc = ctx.ex.wirehair_v3_decoder_abort_slot(this.handle, s);
        checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_decoder_abort_slot');
    }

    commitSlot(slot, packetId, dataBytes) {
        this._assertAlive();
        const s = assertU32(slot, 'slot');
        const pid = assertU32(packetId, 'packetId');
        const len = assertU32(dataBytes, 'dataBytes');
        return this._ctx.ex.wirehair_v3_decoder_commit_slot(this.handle, s, pid, len);
    }

    tryDecode() {
        this._assertAlive();
        return this._ctx.ex.wirehair_v3_decoder_try_decode(this.handle);
    }

    /** Push a packet from either a WASM linear-memory view (0-copy if inside `memory.buffer`) or external Uint8Array. */
    pushPacket(packetId, packetData) {
        this._assertAlive();
        const pid = assertU32(packetId, 'packetId');
        if (!(packetData instanceof Uint8Array)) {
            throw new TypeError('packetData must be a Uint8Array');
        }
        const len = packetData.byteLength;
        const ctx = this._ctx;
        if (packetData.buffer === ctx.memory.buffer && packetData.byteOffset !== 0) {
            if (len > 0xFFFFFFFF) {
                return WirehairResult.InvalidSize;
            }
            return ctx.ex.wirehair_v3_decoder_push_packet(
                this.handle,
                pid,
                packetData.byteOffset >>> 0,
                len >>> 0
            );
        }
        // TA-W01: Never copy oversized or empty external packets into `this._pktStage` (sized to `this.blockBytes`).
        // Delegating `data_bytes = 0` preserves native `CorruptPayload` vs `InvalidSize` precedence with 0 writes.
        if (len === 0 || len > this.blockBytes) {
            return ctx.ex.wirehair_v3_decoder_push_packet(this.handle, pid, this._pktStage.ptr, 0);
        }
        new Uint8Array(ctx.memory.buffer, this._pktStage.ptr, len).set(packetData);
        return ctx.ex.wirehair_v3_decoder_push_packet(this.handle, pid, this._pktStage.ptr, len);
    }

    /** Borrow a zero-copy Uint8Array view of the reconstructed message directly inside `wasm.memory.buffer`. */
    messageView() {
        this._assertAlive();
        const ctx = this._ctx;
        const rc = ctx.ex.wirehair_v3_decoder_message_view(this.handle, ctx.OFF_OUT0, ctx.OFF_OUT1);
        checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_decoder_message_view');
        const v = ctx.dv();
        const ptr = v.getUint32(ctx.OFF_OUT0, true) >>> 0;
        const len = Number(v.getBigUint64(ctx.OFF_OUT1, true));
        return new Uint8Array(ctx.memory.buffer, ptr, len);
    }

    /** Copy the reconstructed message into a standalone Uint8Array (succeeds even while zero-copy slots are reserved). */
    recoverCopy() {
        this._assertAlive();
        const ctx = this._ctx;
        const viewRc = ctx.ex.wirehair_v3_decoder_message_view(this.handle, ctx.OFF_OUT0, ctx.OFF_OUT1);
        if (viewRc === WirehairResult.Success) {
            const v = ctx.dv();
            const ptr = v.getUint32(ctx.OFF_OUT0, true) >>> 0;
            const len = Number(v.getBigUint64(ctx.OFF_OUT1, true));
            return new Uint8Array(ctx.memory.buffer, ptr, len).slice();
        }
        // When `reserved_sys_count > 0`, `message_view` returns `NotReady` to protect borrowed slots, whereas
        // block recovery reads authoritative backup blocks with zero extra WASM heap allocations.
        const out = new Uint8Array(this.messageBytes);
        let dstOff = 0;
        for (let s = 0; s < this.blockCount; s++) {
            const rc = ctx.ex.wirehair_v3_decoder_recover_block(
                this.handle,
                s,
                this._pktStage.ptr,
                this.blockBytes,
                ctx.OFF_OUT0
            );
            checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_decoder_recover');
            const len = ctx.dv().getUint32(ctx.OFF_OUT0, true);
            out.set(new Uint8Array(ctx.memory.buffer, this._pktStage.ptr, len), dstOff);
            dstOff += len;
        }
        return out;
    }

    recoverBlockCopy(blockId) {
        this._assertAlive();
        const bid = assertU32(blockId, 'blockId');
        const ctx = this._ctx;
        const rc = ctx.ex.wirehair_v3_decoder_recover_block(
            this.handle,
            bid,
            this._pktStage.ptr,
            this.blockBytes,
            ctx.OFF_OUT0
        );
        checkStatus(ctx.ex, ctx.memory, rc, 'wirehair_v3_decoder_recover_block');
        const len = ctx.dv().getUint32(ctx.OFF_OUT0, true);
        return new Uint8Array(ctx.memory.buffer, this._pktStage.ptr, len).slice();
    }

    destroy() {
        if (this._pktStage) { this._pktStage.free(); this._pktStage = null; }
        if (this._arena)    { this._arena.free();    this._arena = null; }
        if (this._extOut)   { this._extOut.free();   this._extOut = null; }
        if (this._desc)     { this._desc.free();     this._desc = null; }
        this.handle = 0;
    }
}

export async function loadWirehairModule(wasmSource) {
    const mod = await resolveWasmModule(wasmSource);
    const imports = WebAssembly.Module.imports(mod);
    if (imports.length !== 0) {
        throw new Error(`Expected 0 WASM imports on freestanding Wirehair reactor, got ${imports.length}`);
    }
    const instance = await WebAssembly.instantiate(mod, {});
    const ex = instance.exports;
    if (typeof ex._initialize === 'function') {
        ex._initialize();
    }
    const memory = ex.memory;

    // Reusable 256-byte scratch block in WASM linear memory for small C structs & out-pointers
    // so hot-path calls perform ZERO malloc/free heap allocations.
    const scratchRaw = ex.malloc(320) >>> 0;
    if (scratchRaw === 0) {
        throw new Error('Wirehair WASM scratch allocation failed');
    }
    const scratchPtr = ((scratchRaw + 63) & ~63) >>> 0;
    // Scratch layout (all 8-byte aligned inside [scratchPtr .. scratchPtr + 255]):
    //   +0   (32 B): WirehairV3Descriptor
    //   +32  (40 B): WirehairV3Requirements / WirehairV3PlanRequirements
    //   +72  (40 B): WirehairV3DecoderOptions / WirehairV3PlanOptions / WirehairV3EncoderOptions
    //   +120 (32 B): out pointers / slot / len / u64 bytes_out
    const OFF_DESC = scratchPtr;
    const OFF_REQ  = (scratchPtr + 32) >>> 0;
    const OFF_OPTS = (scratchPtr + 72) >>> 0;
    const OFF_OUT0 = (scratchPtr + 120) >>> 0;
    const OFF_OUT1 = (scratchPtr + 128) >>> 0;
    const OFF_OUT2 = (scratchPtr + 136) >>> 0;

    function dv() {
        return new DataView(memory.buffer);
    }

    function overlapsScratch(byteOffset, byteLength) {
        return byteLength > 0 && byteOffset < (scratchRaw + 320) && (byteOffset + byteLength) > scratchRaw;
    }

    function allocAligned(byteLength, alignment = WIREHAIR_ARENA_ALIGNMENT) {
        if (typeof byteLength !== 'number' || !Number.isInteger(byteLength) ||
            byteLength < 0 || byteLength > MAX_WASM_ALLOC_BYTES) {
            throw new RangeError(`Invalid WASM allocation size: ${String(byteLength)}`);
        }
        if (typeof alignment !== 'number' || !Number.isInteger(alignment) ||
            alignment < 1 || alignment > 65536 || (alignment & (alignment - 1)) !== 0) {
            throw new RangeError(`Alignment must be a power of 2 in [1, 65536], got ${String(alignment)}`);
        }
        const align = Math.max(8, alignment);
        const allocSize = Math.max(1, byteLength) + align;
        if (allocSize > 0x7FFFFFFF) {
            throw new RangeError(`WASM allocation size overflow: ${byteLength} + ${align}`);
        }
        const rawPtr = ex.malloc(allocSize) >>> 0;
        if (rawPtr === 0) {
            throw new Error(`Wirehair WASM malloc(${allocSize}) failed`);
        }
        const ptr = ((rawPtr + (align - 1)) & ~(align - 1)) >>> 0;
        let freed = false;
        return {
            rawPtr,
            ptr,
            byteLength,
            view() {
                if (freed) throw new Error('Use of freed Wirehair WASM buffer');
                return new Uint8Array(memory.buffer, ptr, byteLength);
            },
            free() {
                if (!freed) {
                    freed = true;
                    ex.free(rawPtr);
                }
            },
        };
    }

    function writeDescriptor(ptr, { profileId = 0n, messageBytes, blockBytes, seed = 0 }) {
        const profU64 = assertU64BigInt(profileId, 'profileId');
        const msgU64 = assertU64BigInt(messageBytes, 'messageBytes');
        const blkU32 = assertU32(blockBytes, 'blockBytes');
        const seedU32 = assertU32(seed, 'seed');
        const rc = ex.wirehair_v3_descriptor_init(ptr, profU64, msgU64, blkU32, seedU32);
        checkStatus(ex, memory, rc, 'wirehair_v3_descriptor_init');
    }

    function writeEncoderOptions(ptr, isaOverride = WirehairIsaOverride.Auto) {
        const isaU32 = assertU32(isaOverride, 'isaOverride');
        const v = dv();
        // ILP32 WirehairV3EncoderOptions (20 B): exec (12 B = 0, 0, 1) + i32 isa_override @12 + u32 strip_resident (0) @16
        v.setUint32(ptr + 0, 0, true);
        v.setUint32(ptr + 4, 0, true);
        v.setUint32(ptr + 8, 1, true);
        v.setUint32(ptr + 12, isaU32, true);
        v.setUint32(ptr + 16, 0, true);
    }

    function writePlanOptions(ptr, isaOverride = WirehairIsaOverride.Auto, prefixRepairCache = 0) {
        const isaU32 = assertU32(isaOverride, 'isaOverride');
        const prefU32 = assertU32(prefixRepairCache, 'prefixRepairCache');
        const v = dv();
        // ILP32 WirehairV3PlanOptions (20 B): u32 isa_override @0, u32 prefix_repair_cache @4, exec @8
        v.setUint32(ptr + 0, isaU32, true);
        v.setUint32(ptr + 4, prefU32, true);
        v.setUint32(ptr + 8, 0, true);
        v.setUint32(ptr + 12, 0, true);
        v.setUint32(ptr + 16, 1, true);
    }

    function writeDecoderOptions(ptr, {
        isaOverride = WirehairIsaOverride.Auto,
        maxExtraRepairs = 16,
        externalOutputPtr = 0,
        externalOutputBytes = 0,
    } = {}) {
        const isaU32 = assertU32(isaOverride, 'isaOverride');
        const extraU32 = assertU32(maxExtraRepairs, 'maxExtraRepairs');
        const extPtr = assertU32(externalOutputPtr, 'externalOutputPtr');
        const extBytes = assertU64BigInt(externalOutputBytes, 'externalOutputBytes');
        const v = dv();
        // ILP32 WirehairV3DecoderOptions (40 B):
        //   u64 external_output_bytes      @0
        //   u32 max_extra_repairs          @8
        //   i32 isa_override               @12
        //   exec (12 B)                    @16
        //   void* external_output_buf      @28
        //   const WirehairV3EncoderPlan*   @32
        //   size_t use_external_output     @36
        v.setBigUint64(ptr + 0, extBytes, true);
        v.setUint32(ptr + 8, extraU32, true);
        v.setUint32(ptr + 12, isaU32, true);
        v.setUint32(ptr + 16, 0, true);
        v.setUint32(ptr + 20, 0, true);
        v.setUint32(ptr + 24, 1, true);
        v.setUint32(ptr + 28, extPtr, true);
        v.setUint32(ptr + 32, 0, true);
        v.setUint32(ptr + 36, extPtr !== 0 ? 1 : 0, true);
    }

    function readRequirements(ptr) {
        const v = dv();
        return {
            arenaBytes:      Number(v.getBigUint64(ptr + 0, true)),
            messageBytes:    Number(v.getBigUint64(ptr + 8, true)),
            blockBytes:      v.getUint32(ptr + 16, true),
            finalBlockBytes: v.getUint32(ptr + 20, true),
            blockCount:      v.getUint32(ptr + 24, true),
            regime:          v.getUint32(ptr + 28, true),
            arenaAlignment:  Number(v.getBigUint64(ptr + 32, true)),
        };
    }

    function readPlanRequirements(ptr) {
        const v = dv();
        return {
            arenaBytes:     Number(v.getBigUint64(ptr + 0, true)),
            profileId:      v.getBigUint64(ptr + 8, true),
            blockCount:     v.getUint32(ptr + 16, true),
            seed:           v.getUint32(ptr + 20, true),
            arenaAlignment: v.getUint32(ptr + 24, true),
            regime:         v.getUint32(ptr + 28, true),
        };
    }

    const ctx = {
        ex,
        memory,
        OFF_DESC,
        OFF_REQ,
        OFF_OPTS,
        OFF_OUT0,
        OFF_OUT1,
        OFF_OUT2,
        dv,
        overlapsScratch,
        allocAligned,
        writeDescriptor,
        writeEncoderOptions,
        writePlanOptions,
        writeDecoderOptions,
        readRequirements,
        readPlanRequirements,
    };

    const api = {
        [kWasmCtx]: ctx,
        module: mod,
        instance,
        exports: ex,
        memory,
        WirehairResult,
        WirehairRegime,
        WirehairIsaOverride,
        activeIsaName(isaOverride = WirehairIsaOverride.Auto) {
            const isaU32 = assertU32(isaOverride, 'isaOverride');
            return readCString(memory, ex.wirehair_v3_active_isa_name(isaU32));
        },
        resultString(result) {
            const rcU32 = assertU32(result, 'result');
            return readCString(memory, ex.wirehair_v3_result_string(rcU32));
        },
        validateWireDescriptor(wireBytes32) {
            if (!(wireBytes32 instanceof Uint8Array) || wireBytes32.byteLength !== WIREHAIR_DESCRIPTOR_BYTES) {
                throw new RangeError('Wirehair descriptor must be a 32-byte Uint8Array');
            }
            const srcDesc = (wireBytes32.buffer === memory.buffer && overlapsScratch(wireBytes32.byteOffset, wireBytes32.byteLength))
                ? wireBytes32.slice()
                : wireBytes32;
            new Uint8Array(memory.buffer, OFF_OUT0, WIREHAIR_DESCRIPTOR_BYTES).set(srcDesc);
            const rc = ex.wirehair_v3_descriptor_validate(OFF_OUT0, WIREHAIR_DESCRIPTOR_BYTES, OFF_DESC);
            checkStatus(ex, memory, rc, 'wirehair_v3_descriptor_validate');
            const v = dv();
            return {
                encodingVersion: v.getUint32(OFF_DESC + 4, true),
                profileId:       v.getBigUint64(OFF_DESC + 8, true),
                messageBytes:    Number(v.getBigUint64(OFF_DESC + 16, true)),
                blockBytes:      v.getUint32(OFF_DESC + 24, true),
                seed:            v.getUint32(OFF_DESC + 28, true),
            };
        },
        allocAligned,
        createPlan(opts) { return new BoundWirehairEncoderPlan(opts); },
        createEncoder(opts) { return new BoundWirehairEncoder(opts); },
        createDecoder(opts) { return new BoundWirehairDecoder(opts); },
    };

    class BoundWirehairEncoderPlan extends WirehairEncoderPlan {
        constructor(opts) {
            super(api, opts);
        }
        static [Symbol.hasInstance](obj) {
            return obj instanceof WirehairEncoderPlan && obj._ctx === ctx;
        }
    }

    class BoundWirehairEncoder extends WirehairEncoder {
        constructor(opts) {
            super(api, opts);
        }
        static [Symbol.hasInstance](obj) {
            return obj instanceof WirehairEncoder && obj._ctx === ctx;
        }
    }

    class BoundWirehairDecoder extends WirehairDecoder {
        constructor(opts) {
            super(api, opts);
        }
        static [Symbol.hasInstance](obj) {
            return obj instanceof WirehairDecoder && obj._ctx === ctx;
        }
    }

    api.WirehairEncoderPlan = BoundWirehairEncoderPlan;
    api.WirehairEncoder = BoundWirehairEncoder;
    api.WirehairDecoder = BoundWirehairDecoder;

    return api;
}
