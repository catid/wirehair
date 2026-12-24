// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.

export declare const WirehairResult: {
    readonly Success: 0;
    readonly NeedMore: 1;
    readonly InvalidInput: 2;
    readonly InvalidSize: 3;
    readonly UnsupportedVersion: 4;
    readonly UnsupportedProfile: 5;
    readonly CorruptPayload: 6;
    readonly BufferTooSmall: 7;
    readonly UnalignedArena: 8;
    readonly PoolFull: 9;
    readonly DuplicateConflict: 10;
    readonly BadSeed: 11;
    readonly NotReady: 12;
    readonly UnsupportedIsa: 13;
};

export type WirehairResultCode = (typeof WirehairResult)[keyof typeof WirehairResult];

export declare const WirehairRegime: {
    readonly Pc16: 0;
    readonly Pc32: 1;
};

export type WirehairRegimeCode = (typeof WirehairRegime)[keyof typeof WirehairRegime];

export declare const WirehairIsaOverride: {
    readonly Auto: 0;
    readonly Scalar: 1;
    readonly SSSE3: 2;
    readonly AVX2: 3;
    readonly AVX2_GFNI: 4;
    readonly AVX512: 5;
    readonly AVX512_GFNI: 6;
    readonly NEON: 7;
    readonly NEON_PMULL: 8;
    readonly NEON_SHA3: 9;
    readonly WASM_SIMD128: 10;
};

export type WirehairIsaOverrideCode = (typeof WirehairIsaOverride)[keyof typeof WirehairIsaOverride];

export declare const WIREHAIR_DESCRIPTOR_BYTES: 32;
export declare const WIREHAIR_ARENA_ALIGNMENT: 64;
export declare const WIREHAIR_PROFILE_DEFAULT: bigint;

export interface WasmAlignedBuffer {
    readonly rawPtr: number;
    readonly ptr: number;
    readonly byteLength: number;
    view(): Uint8Array;
    free(): void;
}

export interface WirehairRequirements {
    readonly arenaBytes: number;
    readonly messageBytes: number;
    readonly blockBytes: number;
    readonly finalBlockBytes: number;
    readonly blockCount: number;
    readonly regime: WirehairRegimeCode;
    readonly arenaAlignment: number;
}

export interface WirehairPlanRequirements {
    readonly arenaBytes: number;
    readonly profileId: bigint;
    readonly blockCount: number;
    readonly seed: number;
    readonly arenaAlignment: number;
    readonly regime: WirehairRegimeCode;
}

export interface WirehairDescriptorInfo {
    readonly encodingVersion: number;
    readonly profileId: bigint;
    readonly messageBytes: number;
    readonly blockBytes: number;
    readonly seed: number;
}

export interface WirehairReservedSlot {
    readonly slot: number;
    readonly ptr: number;
    readonly capacity: number;
    /**
     * Live zero-copy `Uint8Array` view into `wasm.memory.buffer`. Invalidated on `commitSlot`,
     * `abortSlot`, `reset`, `destroy`, or any operation that triggers WASM `memory.grow()`.
     */
    readonly view: Uint8Array;
}

export interface WirehairPlanOptions {
    blockCount: number;
    seed?: number;
    profileId?: bigint;
    isaOverride?: WirehairIsaOverrideCode;
    prefixRepairCache?: number;
}

export interface WirehairEncoderOptions {
    message?: Uint8Array;
    messagePtr?: number;
    messageBytes?: number | bigint;
    blockBytes: number;
    seed?: number;
    profileId?: bigint;
    isaOverride?: WirehairIsaOverrideCode;
    plan?: WirehairEncoderPlan | null;
    maxBatchPackets?: number;
}

export interface WirehairDecoderOptions {
    messageBytes: number | bigint;
    blockBytes: number;
    seed?: number;
    profileId?: bigint;
    isaOverride?: WirehairIsaOverrideCode;
    maxExtraRepairs?: number;
    useExternalOutput?: boolean;
    maxMemoryBytes?: number | bigint;
}

export declare class WirehairEncoderPlan {
    readonly requirements: WirehairPlanRequirements;
    readonly handle: number;
    readonly isaOverride: WirehairIsaOverrideCode;
    constructor(wasm: WirehairWasm, options: WirehairPlanOptions);
    /**
     * Invalidates `handle` for new `WirehairEncoder` creations immediately and releases the
     * underlying WASM arena once all attached `WirehairEncoder` instances have been destroyed.
     */
    destroy(): void;
}

export declare class WirehairEncoder {
    readonly requirements: WirehairRequirements;
    readonly blockBytes: number;
    readonly blockCount: number;
    readonly messageBytes: number;
    readonly handle: number;
    constructor(wasm: WirehairWasm, options: WirehairEncoderOptions);
    /**
     * Live zero-copy view into the encoder's WASM output scratch buffer. Aliases across calls:
     * overwritten by subsequent `emit*View` calls on this encoder and invalidated by `destroy()`
     * or any WASM `memory.grow()`. Copy with `.slice()` to retain beyond the next call.
     */
    emitPacketView(packetId: number): Uint8Array;
    /**
     * Live zero-copy view into the encoder's WASM output scratch buffer. Overwritten by
     * subsequent `emit*View` calls and invalidated by `destroy()` or WASM `memory.grow()`.
     */
    emitRepairView(repairId: number): Uint8Array;
    /**
     * Live zero-copy view into the encoder's WASM batch scratch buffer (`count * blockBytes`).
     * Overwritten by subsequent `emit*View` calls and invalidated by `destroy()` or `memory.grow()`.
     */
    emitRangeView(firstRepairId: number, count: number): Uint8Array;
    /**
     * Live zero-copy view into the encoder's WASM batch scratch buffer (`repairIds.length * blockBytes`).
     * Safe to pass `repairIds` backed by `wasm.memory.buffer` even when batch growth occurs.
     * Returned view is overwritten by subsequent `emit*View` calls and invalidated by `destroy()` or `memory.grow()`.
     */
    emitRepairsView(repairIds: ArrayLike<number>): Uint8Array;
    serializeDescriptor(): Uint8Array;
    destroy(): void;
}

export declare class WirehairDecoder {
    readonly requirements: WirehairRequirements;
    readonly blockBytes: number;
    readonly blockCount: number;
    readonly messageBytes: number;
    readonly finalBlockBytes: number;
    readonly handle: number;
    constructor(wasm: WirehairWasm, options: WirehairDecoderOptions);
    reset(): void;
    reserveSlot(): WirehairReservedSlot;
    abortSlot(slot: number): void;
    commitSlot(slot: number, packetId: number, dataBytes: number): WirehairResultCode;
    tryDecode(): WirehairResultCode;
    pushPacket(packetId: number, packetData: Uint8Array): WirehairResultCode;
    /**
     * Live zero-copy `Uint8Array` view of the reconstructed message inside WASM linear memory.
     * Invalidated by `reset()`, `destroy()`, or any allocation triggering WASM `memory.grow()`.
     */
    messageView(): Uint8Array;
    recoverCopy(): Uint8Array;
    recoverBlockCopy(blockId: number): Uint8Array;
    destroy(): void;
}

export interface WirehairWasm {
    readonly module: WebAssembly.Module;
    readonly instance: WebAssembly.Instance;
    readonly exports: WebAssembly.Exports;
    readonly memory: WebAssembly.Memory;
    readonly WirehairResult: typeof WirehairResult;
    readonly WirehairRegime: typeof WirehairRegime;
    readonly WirehairIsaOverride: typeof WirehairIsaOverride;
    activeIsaName(isaOverride?: WirehairIsaOverrideCode): string | null;
    resultString(result: WirehairResultCode): string | null;
    validateWireDescriptor(wireBytes32: Uint8Array): WirehairDescriptorInfo;
    allocAligned(byteLength: number, alignment?: number): WasmAlignedBuffer;
    createPlan(options: WirehairPlanOptions): WirehairEncoderPlan;
    createEncoder(options: WirehairEncoderOptions): WirehairEncoder;
    createDecoder(options: WirehairDecoderOptions): WirehairDecoder;
    readonly WirehairEncoderPlan: new (options: WirehairPlanOptions) => WirehairEncoderPlan;
    readonly WirehairEncoder: new (options: WirehairEncoderOptions) => WirehairEncoder;
    readonly WirehairDecoder: new (options: WirehairDecoderOptions) => WirehairDecoder;
}

export type WasmSource = string | URL | ArrayBuffer | ArrayBufferView | WebAssembly.Module | Response;

export declare function loadWirehairModule(wasmSource: WasmSource): Promise<WirehairWasm>;
