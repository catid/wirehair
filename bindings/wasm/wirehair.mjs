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

const utf8Decoder = new TextDecoder();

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
    const OFF_REQ  = scratchPtr + 32;
    const OFF_OPTS = scratchPtr + 72;
    const OFF_OUT0 = scratchPtr + 120;
    const OFF_OUT1 = scratchPtr + 128;
    const OFF_OUT2 = scratchPtr + 136;

    function dv() {
        return new DataView(memory.buffer);
    }

    function allocAligned(byteLength, alignment = WIREHAIR_ARENA_ALIGNMENT) {
        const len = Number(byteLength);
        if (!Number.isFinite(len) || len < 0 || len > 0x7fffffff) {
            throw new RangeError(`Invalid WASM allocation size: ${byteLength}`);
        }
        const align = Math.max(8, alignment >>> 0);
        if ((align & (align - 1)) !== 0) {
            throw new RangeError(`Alignment must be a power of 2, got ${alignment}`);
        }
        const allocSize = Math.max(1, len) + align;
        const rawPtr = ex.malloc(allocSize) >>> 0;
        if (rawPtr === 0) {
            throw new Error(`Wirehair WASM malloc(${allocSize}) failed`);
        }
        const ptr = ((rawPtr + (align - 1)) & ~(align - 1)) >>> 0;
        let freed = false;
        return {
            rawPtr,
            ptr,
            byteLength: len,
            view() {
                if (freed) throw new Error('Use of freed Wirehair WASM buffer');
                return new Uint8Array(memory.buffer, ptr, len);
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
        const rc = ex.wirehair_v3_descriptor_init(
            ptr,
            BigInt(profileId),
            BigInt(messageBytes),
            blockBytes >>> 0,
            seed >>> 0
        );
        checkStatus(ex, memory, rc, 'wirehair_v3_descriptor_init');
    }

    function writeEncoderOptions(ptr, isaOverride = WirehairIsaOverride.Auto) {
        const v = dv();
        // ILP32 WirehairV3EncoderOptions (16 B): exec (12 B = 0, 0, 1) + size_t isa_override (4 B)
        v.setUint32(ptr + 0, 0, true);
        v.setUint32(ptr + 4, 0, true);
        v.setUint32(ptr + 8, 1, true);
        v.setUint32(ptr + 12, isaOverride >>> 0, true);
    }

    function writePlanOptions(ptr, isaOverride = WirehairIsaOverride.Auto, prefixRepairCache = 0) {
        const v = dv();
        // ILP32 WirehairV3PlanOptions (20 B): u32 isa_override @0, u32 prefix_repair_cache @4, exec @8
        v.setUint32(ptr + 0, isaOverride >>> 0, true);
        v.setUint32(ptr + 4, prefixRepairCache >>> 0, true);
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
        const v = dv();
        // ILP32 WirehairV3DecoderOptions (40 B):
        //   u64 external_output_bytes @0
        //   u32 max_extra_repairs     @8
        //   u32 isa_override          @12
        //   u64 use_external_output   @16
        //   exec (12 B)               @24
        //   void* external_output_buf @36
        const extPtr = externalOutputPtr >>> 0;
        const extBytes = BigInt(externalOutputBytes);
        v.setBigUint64(ptr + 0, extBytes, true);
        v.setUint32(ptr + 8, maxExtraRepairs >>> 0, true);
        v.setUint32(ptr + 12, isaOverride >>> 0, true);
        v.setBigUint64(ptr + 16, extPtr !== 0 ? 1n : 0n, true);
        v.setUint32(ptr + 24, 0, true);
        v.setUint32(ptr + 28, 0, true);
        v.setUint32(ptr + 32, 1, true);
        v.setUint32(ptr + 36, extPtr, true);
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

    class WirehairEncoderPlan {
        constructor({ blockCount, seed = 0, profileId = 0n, isaOverride = WirehairIsaOverride.Auto, prefixRepairCache = 0 }) {
            writePlanOptions(OFF_OPTS, isaOverride, prefixRepairCache);
            let rc = ex.wirehair_v3_plan_requirements(
                BigInt(profileId),
                blockCount >>> 0,
                seed >>> 0,
                OFF_OPTS,
                OFF_REQ
            );
            checkStatus(ex, memory, rc, 'wirehair_v3_plan_requirements');
            this.requirements = readPlanRequirements(OFF_REQ);
            this._arena = allocAligned(this.requirements.arenaBytes, this.requirements.arenaAlignment);
            rc = ex.wirehair_v3_plan_init(
                BigInt(profileId),
                blockCount >>> 0,
                seed >>> 0,
                OFF_OPTS,
                this._arena.ptr,
                this._arena.byteLength,
                OFF_OUT0
            );
            if (rc !== WirehairResult.Success) {
                this._arena.free();
                checkStatus(ex, memory, rc, 'wirehair_v3_plan_init');
            }
            this.handle = dv().getUint32(OFF_OUT0, true);
            this.isaOverride = isaOverride;
        }

        destroy() {
            if (this._arena) {
                this._arena.free();
                this._arena = null;
                this.handle = 0;
            }
        }
    }

    class WirehairEncoder {
        constructor({
            message,
            messagePtr = 0,
            messageBytes,
            blockBytes,
            seed = 0,
            profileId = 0n,
            isaOverride = WirehairIsaOverride.Auto,
            plan = null,
            maxBatchPackets = 1,
        }) {
            const msgLen = message ? message.byteLength : Number(messageBytes);
            this._desc = allocAligned(WIREHAIR_DESCRIPTOR_BYTES, 16);
            writeDescriptor(this._desc.ptr, { profileId, messageBytes: msgLen, blockBytes, seed });
            writeEncoderOptions(OFF_OPTS, isaOverride);

            let rc;
            if (plan) {
                rc = ex.wirehair_v3_encoder_requirements_with_plan(plan.handle, this._desc.ptr, OFF_OPTS, OFF_REQ);
                if (rc !== WirehairResult.Success) {
                    this._desc.free();
                    checkStatus(ex, memory, rc, 'wirehair_v3_encoder_requirements_with_plan');
                }
            } else {
                rc = ex.wirehair_v3_encoder_requirements(this._desc.ptr, OFF_OPTS, OFF_REQ);
                if (rc !== WirehairResult.Success) {
                    this._desc.free();
                    checkStatus(ex, memory, rc, 'wirehair_v3_encoder_requirements');
                }
            }
            this.requirements = readRequirements(OFF_REQ);
            this.blockBytes = this.requirements.blockBytes;
            this.blockCount = this.requirements.blockCount;
            this.messageBytes = this.requirements.messageBytes;

            this._arena = allocAligned(this.requirements.arenaBytes, this.requirements.arenaAlignment);
            let tempMsg = null;
            let srcPtr = messagePtr >>> 0;
            if (srcPtr === 0) {
                tempMsg = allocAligned(msgLen, 64);
                tempMsg.view().set(message);
                srcPtr = tempMsg.ptr;
            }

            if (plan) {
                rc = ex.wirehair_v3_encoder_init_with_plan(
                    plan.handle,
                    this._desc.ptr,
                    srcPtr,
                    OFF_OPTS,
                    this._arena.ptr,
                    this._arena.byteLength,
                    OFF_OUT0
                );
            } else {
                rc = ex.wirehair_v3_encoder_init(
                    this._desc.ptr,
                    srcPtr,
                    OFF_OPTS,
                    this._arena.ptr,
                    this._arena.byteLength,
                    OFF_OUT0
                );
            }
            // Encoder synchronously consumes input on init; temp buffer can be freed immediately.
            if (tempMsg) tempMsg.free();
            if (rc !== WirehairResult.Success) {
                this._arena.free();
                this._desc.free();
                checkStatus(ex, memory, rc, plan ? 'wirehair_v3_encoder_init_with_plan' : 'wirehair_v3_encoder_init');
            }
            this.handle = dv().getUint32(OFF_OUT0, true);
            const batchCap = Math.max(1, maxBatchPackets >>> 0);
            this._outBuf = allocAligned(batchCap * this.blockBytes, 64);
            this._idsBuf = allocAligned(batchCap * 4, 16);
            this._batchCap = batchCap;
        }

        _ensureBatchCap(count) {
            if (count > this._batchCap) {
                this._outBuf.free();
                this._idsBuf.free();
                this._outBuf = allocAligned(count * this.blockBytes, 64);
                this._idsBuf = allocAligned(count * 4, 16);
                this._batchCap = count;
            }
        }

        /** Zero-copy packet emission returning a live Uint8Array view into WASM linear memory. */
        emitPacketView(packetId) {
            const rc = ex.wirehair_v3_encoder_emit_packet(
                this.handle,
                packetId >>> 0,
                this._outBuf.ptr,
                this.blockBytes,
                OFF_OUT0
            );
            checkStatus(ex, memory, rc, 'wirehair_v3_encoder_emit_packet');
            const n = dv().getUint32(OFF_OUT0, true);
            return new Uint8Array(memory.buffer, this._outBuf.ptr, n);
        }

        /** Zero-copy single repair emission returning a live Uint8Array view into WASM linear memory. */
        emitRepairView(repairId) {
            const rc = ex.wirehair_v3_encoder_emit_repair(
                this.handle,
                repairId >>> 0,
                this._outBuf.ptr,
                this.blockBytes,
                0
            );
            checkStatus(ex, memory, rc, 'wirehair_v3_encoder_emit_repair');
            return new Uint8Array(memory.buffer, this._outBuf.ptr, this.blockBytes);
        }

        /** Zero-copy contiguous repair range emission returning a live Uint8Array view of `count * blockBytes`. */
        emitRangeView(firstRepairId, count) {
            const n = count >>> 0;
            this._ensureBatchCap(Math.max(1, n));
            const rc = ex.wirehair_v3_encoder_emit_range(
                this.handle,
                firstRepairId >>> 0,
                n,
                this._outBuf.ptr,
                this.blockBytes
            );
            checkStatus(ex, memory, rc, 'wirehair_v3_encoder_emit_range');
            return new Uint8Array(memory.buffer, this._outBuf.ptr, n * this.blockBytes);
        }

        /** Zero-copy indexed repair batch emission returning a live Uint8Array view of `repairIds.length * blockBytes`. */
        emitRepairsView(repairIds) {
            const n = repairIds.length >>> 0;
            this._ensureBatchCap(Math.max(1, n));
            const idView = new Uint32Array(memory.buffer, this._idsBuf.ptr, n);
            for (let i = 0; i < n; i++) idView[i] = repairIds[i] >>> 0;
            const rc = ex.wirehair_v3_encoder_emit_repairs(
                this.handle,
                this._idsBuf.ptr,
                n,
                this._outBuf.ptr,
                this.blockBytes
            );
            checkStatus(ex, memory, rc, 'wirehair_v3_encoder_emit_repairs');
            return new Uint8Array(memory.buffer, this._outBuf.ptr, n * this.blockBytes);
        }

        serializeDescriptor() {
            const rc = ex.wirehair_v3_descriptor_serialize(this._desc.ptr, OFF_OUT0, WIREHAIR_DESCRIPTOR_BYTES);
            checkStatus(ex, memory, rc, 'wirehair_v3_descriptor_serialize');
            return new Uint8Array(memory.buffer, OFF_OUT0, WIREHAIR_DESCRIPTOR_BYTES).slice();
        }

        destroy() {
            if (this._idsBuf) { this._idsBuf.free(); this._idsBuf = null; }
            if (this._outBuf) { this._outBuf.free(); this._outBuf = null; }
            if (this._arena)  { this._arena.free();  this._arena = null; }
            if (this._desc)   { this._desc.free();   this._desc = null; }
            this.handle = 0;
        }
    }

    class WirehairDecoder {
        constructor({
            messageBytes,
            blockBytes,
            seed = 0,
            profileId = 0n,
            isaOverride = WirehairIsaOverride.Auto,
            maxExtraRepairs = 16,
            useExternalOutput = false,
        }) {
            this._desc = allocAligned(WIREHAIR_DESCRIPTOR_BYTES, 16);
            writeDescriptor(this._desc.ptr, { profileId, messageBytes, blockBytes, seed });

            this._extOut = null;
            let extPtr = 0;
            let extBytes = 0;
            if (useExternalOutput) {
                extBytes = Number(ex.wirehair_v3_external_output_bytes(BigInt(messageBytes), blockBytes >>> 0));
                this._extOut = allocAligned(extBytes, 64);
                extPtr = this._extOut.ptr;
            }

            writeDecoderOptions(OFF_OPTS, {
                isaOverride,
                maxExtraRepairs,
                externalOutputPtr: extPtr,
                externalOutputBytes: extBytes,
            });
            let rc = ex.wirehair_v3_decoder_requirements(this._desc.ptr, OFF_OPTS, OFF_REQ);
            if (rc !== WirehairResult.Success) {
                if (this._extOut) this._extOut.free();
                this._desc.free();
                checkStatus(ex, memory, rc, 'wirehair_v3_decoder_requirements');
            }
            this.requirements = readRequirements(OFF_REQ);
            this.blockBytes = this.requirements.blockBytes;
            this.blockCount = this.requirements.blockCount;
            this.messageBytes = this.requirements.messageBytes;

            this._arena = allocAligned(this.requirements.arenaBytes, this.requirements.arenaAlignment);
            this._pktStage = allocAligned(this.blockBytes, 64);
            this._arenaBytes = this._arena.byteLength;
            this._isaOverride = isaOverride;
            this._maxExtraRepairs = maxExtraRepairs;
            this._extPtr = extPtr;
            this._extBytes = extBytes;

            rc = ex.wirehair_v3_decoder_init(
                this._desc.ptr,
                OFF_OPTS,
                this._arena.ptr,
                this._arenaBytes,
                OFF_OUT0
            );
            if (rc !== WirehairResult.Success) {
                this._pktStage.free();
                this._arena.free();
                if (this._extOut) this._extOut.free();
                this._desc.free();
                checkStatus(ex, memory, rc, 'wirehair_v3_decoder_init');
            }
            this.handle = dv().getUint32(OFF_OUT0, true);
        }

        /** Re-initialize decoder in place inside the existing pre-allocated arena (0 allocations!). */
        reset() {
            writeDecoderOptions(OFF_OPTS, {
                isaOverride: this._isaOverride,
                maxExtraRepairs: this._maxExtraRepairs,
                externalOutputPtr: this._extPtr,
                externalOutputBytes: this._extBytes,
            });
            const rc = ex.wirehair_v3_decoder_init(
                this._desc.ptr,
                OFF_OPTS,
                this._arena.ptr,
                this._arenaBytes,
                OFF_OUT0
            );
            checkStatus(ex, memory, rc, 'wirehair_v3_decoder_init(reset)');
            this.handle = dv().getUint32(OFF_OUT0, true);
        }

        /** Reserve a direct zero-copy receive slot in WASM linear memory (`hot_alloc == 0`). */
        reserveSlot() {
            const rc = ex.wirehair_v3_decoder_reserve_slot(this.handle, OFF_OUT0, OFF_OUT1, OFF_OUT2);
            checkStatus(ex, memory, rc, 'wirehair_v3_decoder_reserve_slot');
            const v = dv();
            const slot = v.getUint32(OFF_OUT0, true);
            const ptr  = v.getUint32(OFF_OUT1, true);
            const cap  = v.getUint32(OFF_OUT2, true);
            return {
                slot,
                ptr,
                capacity: cap,
                view: new Uint8Array(memory.buffer, ptr, cap),
            };
        }

        abortSlot(slot) {
            const rc = ex.wirehair_v3_decoder_abort_slot(this.handle, slot >>> 0);
            checkStatus(ex, memory, rc, 'wirehair_v3_decoder_abort_slot');
        }

        commitSlot(slot, packetId, dataBytes) {
            return ex.wirehair_v3_decoder_commit_slot(
                this.handle,
                slot >>> 0,
                packetId >>> 0,
                dataBytes >>> 0
            );
        }

        tryDecode() {
            return ex.wirehair_v3_decoder_try_decode(this.handle);
        }

        /** Push a packet from either a WASM linear-memory view (0-copy if inside `memory.buffer`) or external Uint8Array. */
        pushPacket(packetId, packetData) {
            let ptr;
            if (packetData.buffer === memory.buffer) {
                ptr = packetData.byteOffset >>> 0;
            } else {
                new Uint8Array(memory.buffer, this._pktStage.ptr, packetData.byteLength).set(packetData);
                ptr = this._pktStage.ptr;
            }
            return ex.wirehair_v3_decoder_push_packet(
                this.handle,
                packetId >>> 0,
                ptr,
                packetData.byteLength >>> 0
            );
        }

        /** Borrow a zero-copy Uint8Array view of the reconstructed message directly inside `wasm.memory.buffer`. */
        messageView() {
            const rc = ex.wirehair_v3_decoder_message_view(this.handle, OFF_OUT0, OFF_OUT1);
            checkStatus(ex, memory, rc, 'wirehair_v3_decoder_message_view');
            const v = dv();
            const ptr = v.getUint32(OFF_OUT0, true);
            const len = Number(v.getBigUint64(OFF_OUT1, true));
            return new Uint8Array(memory.buffer, ptr, len);
        }

        recoverCopy() {
            return this.messageView().slice();
        }

        recoverBlockCopy(blockId) {
            const rc = ex.wirehair_v3_decoder_recover_block(
                this.handle,
                blockId >>> 0,
                this._pktStage.ptr,
                this.blockBytes,
                OFF_OUT0
            );
            checkStatus(ex, memory, rc, 'wirehair_v3_decoder_recover_block');
            const len = dv().getUint32(OFF_OUT0, true);
            return new Uint8Array(memory.buffer, this._pktStage.ptr, len).slice();
        }

        destroy() {
            if (this._pktStage) { this._pktStage.free(); this._pktStage = null; }
            if (this._arena)    { this._arena.free();    this._arena = null; }
            if (this._extOut)   { this._extOut.free();   this._extOut = null; }
            if (this._desc)     { this._desc.free();     this._desc = null; }
            this.handle = 0;
        }
    }

    return {
        module: mod,
        instance,
        exports: ex,
        memory,
        WirehairResult,
        WirehairRegime,
        WirehairIsaOverride,
        activeIsaName(isaOverride = WirehairIsaOverride.Auto) {
            return readCString(memory, ex.wirehair_v3_active_isa_name(isaOverride >>> 0));
        },
        resultString(result) {
            return readCString(memory, ex.wirehair_v3_result_string(result >>> 0));
        },
        validateWireDescriptor(wireBytes32) {
            if (wireBytes32.byteLength !== WIREHAIR_DESCRIPTOR_BYTES) {
                throw new RangeError('Wirehair descriptor must be 32 bytes');
            }
            new Uint8Array(memory.buffer, OFF_OUT0, WIREHAIR_DESCRIPTOR_BYTES).set(wireBytes32);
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
        createPlan(opts) { return new WirehairEncoderPlan(opts); },
        createEncoder(opts) { return new WirehairEncoder(opts); },
        createDecoder(opts) { return new WirehairDecoder(opts); },
        WirehairEncoderPlan,
        WirehairEncoder,
        WirehairDecoder,
    };
}
