//! Raw C99 FFI bindings for Wirehair V3 (`WIREHAIR_3.0`, 24 exported symbols).
//!
//! Matches `include/wirehair/wirehair_v3.h` exactly on both LP64 and ILP32 targets.

#![no_std]
#![allow(non_camel_case_types)]
#![allow(non_upper_case_globals)]

use core::ffi::{c_char, c_void};

pub const WIREHAIR_V3_API_VERSION: u32 = 1;
pub const WIREHAIR_V3_ENCODING_VERSION: u32 = 1;
pub const WIREHAIR_V3_DESCRIPTOR_BYTES: usize = 32;
pub const WIREHAIR_V3_ARENA_ALIGNMENT: usize = 64;
pub const WIREHAIR_V3_MIN_BLOCK_BYTES: u32 = 7;
pub const WIREHAIR_V3_MAX_BLOCK_BYTES: u32 = 64 * 1024 * 1024;
pub const WIREHAIR_V3_MIN_BLOCKS: u32 = 2;
pub const WIREHAIR_V3_MAX_BLOCKS: u32 = 262_144;
pub const WIREHAIR_V3_MAX_WORKERS: u32 = 63;

pub const WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2: u64 = 0x5748_5633_4B30_3031;
pub const WIREHAIR_V3_PROFILE_STANDARD_2026_12: u64 = WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2;
pub const WIREHAIR_V3_PROFILE_DEFAULT: u64 = WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2;

/// Fixed-width 32-bit result enum (`WirehairV3Result`).
pub type WirehairV3Result = i32;
pub const WirehairV3_Success: WirehairV3Result = 0;
pub const WirehairV3_NeedMore: WirehairV3Result = 1;
pub const WirehairV3_InvalidInput: WirehairV3Result = 2;
pub const WirehairV3_InvalidSize: WirehairV3Result = 3;
pub const WirehairV3_UnsupportedVersion: WirehairV3Result = 4;
pub const WirehairV3_UnsupportedProfile: WirehairV3Result = 5;
pub const WirehairV3_ReservedNonzero: WirehairV3Result = 6;
pub const WirehairV3_BufferTooSmall: WirehairV3Result = 7;
pub const WirehairV3_UnalignedArena: WirehairV3Result = 8;
pub const WirehairV3_PoolFull: WirehairV3Result = 9;
pub const WirehairV3_DuplicateConflict: WirehairV3Result = 10;
pub const WirehairV3_BadSeed: WirehairV3Result = 11;
pub const WirehairV3_NotReady: WirehairV3Result = 12;

/// Fixed-width 32-bit regime enum (`WirehairV3Regime`).
pub type WirehairV3Regime = i32;
pub const WirehairV3Regime_Pc16: WirehairV3Regime = 0;
pub const WirehairV3Regime_Pc32: WirehairV3Regime = 1;

/// Fixed-width 32-bit encoder source policy enum (`WirehairV3SourcePolicy`).
pub type WirehairV3SourcePolicy = i32;
pub const WirehairV3Source_BorrowedImmutable: WirehairV3SourcePolicy = 0;
pub const WirehairV3Source_OwnedCopy: WirehairV3SourcePolicy = 1;
pub const WirehairV3Source_PreparedFast: WirehairV3SourcePolicy = 2;

/// Fixed-width 32-bit runtime SIMD ISA override enum (`WirehairV3IsaOverride`).
pub type WirehairV3IsaOverride = i32;
pub const WirehairV3Isa_Auto: WirehairV3IsaOverride = 0;
pub const WirehairV3Isa_Scalar: WirehairV3IsaOverride = 1;
pub const WirehairV3Isa_SSSE3: WirehairV3IsaOverride = 2;
pub const WirehairV3Isa_AVX2: WirehairV3IsaOverride = 3;
pub const WirehairV3Isa_AVX2_GFNI: WirehairV3IsaOverride = 4;
pub const WirehairV3Isa_AVX512: WirehairV3IsaOverride = 5;
pub const WirehairV3Isa_AVX512_GFNI: WirehairV3IsaOverride = 6;
pub const WirehairV3Isa_NEON: WirehairV3IsaOverride = 7;
pub const WirehairV3Isa_NEON_PMULL: WirehairV3IsaOverride = 8;

/// Opaque immutable precompiled Wirehair V3 encoder plan handle.
#[repr(C)]
pub struct WirehairV3EncoderPlan {
    _private: [u8; 0],
}

/// Opaque Wirehair V3 encoder handle.
#[repr(C)]
pub struct WirehairV3Encoder {
    _private: [u8; 0],
}

/// Opaque Wirehair V3 decoder handle.
#[repr(C)]
pub struct WirehairV3Decoder {
    _private: [u8; 0],
}

pub type WirehairV3TaskFn = unsafe extern "C" fn(task_ctx: *mut c_void, task_index: u32);

pub type WirehairV3ParallelForFn = unsafe extern "C" fn(
    exec_ctx: *mut c_void,
    task_count: u32,
    task_fn: WirehairV3TaskFn,
    task_ctx: *mut c_void,
);

#[repr(C)]
#[derive(Debug, Copy, Clone)]
pub struct WirehairV3Exec {
    pub parallel_for: Option<WirehairV3ParallelForFn>,
    pub exec_ctx: *mut c_void,
    pub max_workers: u32,
    pub reserved: u32,
}

impl Default for WirehairV3Exec {
    fn default() -> Self {
        Self {
            parallel_for: None,
            exec_ctx: core::ptr::null_mut(),
            max_workers: 1,
            reserved: 0,
        }
    }
}

#[repr(C)]
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct WirehairV3Descriptor {
    pub magic: [u8; 4],
    pub encoding_version: u32,
    pub profile_id: u64,
    pub message_bytes: u64,
    pub block_bytes: u32,
    pub seed: u32,
}

#[repr(C)]
#[derive(Debug, Copy, Clone)]
pub struct WirehairV3EncoderOptions {
    pub struct_bytes: u32,
    pub options_version: u32,
    pub source_policy: WirehairV3SourcePolicy,
    pub isa_override: WirehairV3IsaOverride,
    pub exec: WirehairV3Exec,
    pub reserved: u64,
}

impl Default for WirehairV3EncoderOptions {
    fn default() -> Self {
        Self {
            struct_bytes: core::mem::size_of::<Self>() as u32,
            options_version: WIREHAIR_V3_API_VERSION,
            source_policy: WirehairV3Source_PreparedFast,
            isa_override: WirehairV3Isa_Auto,
            exec: WirehairV3Exec::default(),
            reserved: 0,
        }
    }
}

#[repr(C)]
#[derive(Debug, Copy, Clone)]
pub struct WirehairV3DecoderOptions {
    pub struct_bytes: u32,
    pub options_version: u32,
    pub max_extra_repairs: u32,
    pub isa_override: WirehairV3IsaOverride,
    pub external_output_buf: *mut c_void,
    #[cfg(target_pointer_width = "32")]
    pub external_ptr_pad: u32,
    pub external_output_bytes: u64,
    pub exec: WirehairV3Exec,
    pub reserved: u64,
}

impl Default for WirehairV3DecoderOptions {
    fn default() -> Self {
        Self {
            struct_bytes: core::mem::size_of::<Self>() as u32,
            options_version: WIREHAIR_V3_API_VERSION,
            max_extra_repairs: 16,
            isa_override: WirehairV3Isa_Auto,
            external_output_buf: core::ptr::null_mut(),
            #[cfg(target_pointer_width = "32")]
            external_ptr_pad: 0,
            external_output_bytes: 0,
            exec: WirehairV3Exec::default(),
            reserved: 0,
        }
    }
}

#[repr(C)]
#[derive(Debug, Copy, Clone, PartialEq, Eq, Default)]
pub struct WirehairV3Requirements {
    pub arena_bytes: u64,
    pub message_bytes: u64,
    pub block_bytes: u32,
    pub final_block_bytes: u32,
    pub block_count: u32,
    pub arena_alignment: u32,
    pub regime: WirehairV3Regime,
    pub reserved: u32,
}

// Compile-time ABI layout assertions matching include/wirehair/wirehair_v3.h.
#[repr(C)]
#[derive(Debug, Copy, Clone)]
pub struct WirehairV3PlanOptions {
    pub struct_bytes: u32,
    pub options_version: u32,
    pub isa_override: WirehairV3IsaOverride,
    pub prefix_repair_cache: u32,
    pub exec: WirehairV3Exec,
    pub reserved: u64,
}

impl Default for WirehairV3PlanOptions {
    fn default() -> Self {
        Self {
            struct_bytes: core::mem::size_of::<Self>() as u32,
            options_version: WIREHAIR_V3_API_VERSION,
            isa_override: WirehairV3Isa_Auto,
            prefix_repair_cache: 0,
            exec: WirehairV3Exec::default(),
            reserved: 0,
        }
    }
}

#[repr(C)]
#[derive(Debug, Copy, Clone, Default, PartialEq, Eq)]
pub struct WirehairV3PlanRequirements {
    pub arena_bytes: u64,
    pub profile_id: u64,
    pub block_count: u32,
    pub seed: u32,
    pub arena_alignment: u32,
    pub regime: WirehairV3Regime,
}

const _: () = {
    assert!(
        core::mem::size_of::<WirehairV3PlanOptions>()
            == 24 + core::mem::size_of::<WirehairV3Exec>()
    );
    assert!(core::mem::size_of::<WirehairV3PlanRequirements>() == 32);
};
const _: () = {
    assert!(core::mem::size_of::<WirehairV3Result>() == 4);
    assert!(core::mem::size_of::<WirehairV3Regime>() == 4);
    assert!(core::mem::size_of::<WirehairV3SourcePolicy>() == 4);
    assert!(core::mem::size_of::<WirehairV3IsaOverride>() == 4);
    assert!(core::mem::size_of::<WirehairV3Descriptor>() == 32);
    assert!(core::mem::offset_of!(WirehairV3Descriptor, encoding_version) == 4);
    assert!(core::mem::offset_of!(WirehairV3Descriptor, profile_id) == 8);
    assert!(core::mem::offset_of!(WirehairV3Descriptor, message_bytes) == 16);
    assert!(core::mem::offset_of!(WirehairV3Descriptor, block_bytes) == 24);
    assert!(core::mem::offset_of!(WirehairV3Descriptor, seed) == 28);
    assert!(core::mem::size_of::<WirehairV3Requirements>() == 40);
    assert!(core::mem::size_of::<WirehairV3Exec>() == 2 * core::mem::size_of::<*mut c_void>() + 8);
    assert!(
        core::mem::size_of::<WirehairV3EncoderOptions>()
            == 24 + core::mem::size_of::<WirehairV3Exec>()
    );
    assert!(
        core::mem::size_of::<WirehairV3DecoderOptions>()
            == 40 + core::mem::size_of::<WirehairV3Exec>()
    );
    assert!(core::mem::offset_of!(WirehairV3DecoderOptions, external_output_bytes) == 24);
};

extern "C" {
    // 1-5: Diagnostics & Descriptor API
    pub fn wirehair_v3_result_string(result: WirehairV3Result) -> *const c_char;

    pub fn wirehair_v3_active_isa_name(isa_override: WirehairV3IsaOverride) -> *const c_char;

    pub fn wirehair_v3_descriptor_init(
        desc_out: *mut WirehairV3Descriptor,
        profile_id: u64,
        message_bytes: u64,
        block_bytes: u32,
        seed: u32,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_descriptor_serialize(
        desc: *const WirehairV3Descriptor,
        bytes_out: *mut c_void,
        capacity: usize,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_descriptor_validate(
        bytes: *const c_void,
        byte_len: usize,
        desc_out: *mut WirehairV3Descriptor,
    ) -> WirehairV3Result;

    // Reusable Per-K Encoder Plan API
    pub fn wirehair_v3_plan_requirements(
        profile_id: u64,
        block_count: u32,
        seed: u32,
        options: *const WirehairV3PlanOptions,
        req_out: *mut WirehairV3PlanRequirements,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_plan_init(
        profile_id: u64,
        block_count: u32,
        seed: u32,
        options: *const WirehairV3PlanOptions,
        plan_arena: *mut c_void,
        plan_arena_bytes: usize,
        plan_out: *mut *mut WirehairV3EncoderPlan,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_encoder_requirements_with_plan(
        plan: *const WirehairV3EncoderPlan,
        desc: *const WirehairV3Descriptor,
        options: *const WirehairV3EncoderOptions,
        req_out: *mut WirehairV3Requirements,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_encoder_init_with_plan(
        plan: *const WirehairV3EncoderPlan,
        desc: *const WirehairV3Descriptor,
        message: *const c_void,
        options: *const WirehairV3EncoderOptions,
        arena: *mut c_void,
        arena_bytes: usize,
        encoder_out: *mut *mut WirehairV3Encoder,
    ) -> WirehairV3Result;

    // 6-12: Encoder API
    pub fn wirehair_v3_encoder_requirements(
        desc: *const WirehairV3Descriptor,
        options: *const WirehairV3EncoderOptions,
        req_out: *mut WirehairV3Requirements,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_encoder_init(
        desc: *const WirehairV3Descriptor,
        message: *const c_void,
        options: *const WirehairV3EncoderOptions,
        arena: *mut c_void,
        arena_bytes: usize,
        encoder_out: *mut *mut WirehairV3Encoder,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_encoder_encode_block(
        encoder: *mut WirehairV3Encoder,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_encoder_detach_input(
        encoder: *mut WirehairV3Encoder,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_encoder_emit_packet(
        encoder: *const WirehairV3Encoder,
        packet_id: u32,
        packet_out: *mut c_void,
        output_capacity: u32,
        packet_bytes_out: *mut u32,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_encoder_emit_repair(
        encoder: *const WirehairV3Encoder,
        repair_id: u32,
        repair_out: *mut c_void,
        output_capacity: u32,
        repair_bytes_out: *mut u32,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_encoder_emit_repair_batch(
        encoder: *const WirehairV3Encoder,
        repair_ids: *const u32,
        repairs_out: *const *mut c_void,
        count: u32,
        each_output_capacity: u32,
    ) -> WirehairV3Result;

    // 13-20: Decoder API
    pub fn wirehair_v3_decoder_requirements(
        desc: *const WirehairV3Descriptor,
        options: *const WirehairV3DecoderOptions,
        req_out: *mut WirehairV3Requirements,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_decoder_init(
        desc: *const WirehairV3Descriptor,
        options: *const WirehairV3DecoderOptions,
        arena: *mut c_void,
        arena_bytes: usize,
        decoder_out: *mut *mut WirehairV3Decoder,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_decoder_reserve_slot(
        decoder: *mut WirehairV3Decoder,
        slot_out: *mut u32,
        payload_buf_out: *mut *mut c_void,
        buf_capacity_out: *mut u32,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_decoder_commit_slot(
        decoder: *mut WirehairV3Decoder,
        slot: u32,
        packet_id: u32,
        data_bytes: u32,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_decoder_try_decode(
        decoder: *mut WirehairV3Decoder,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_decoder_push_packet(
        decoder: *mut WirehairV3Decoder,
        packet_id: u32,
        packet_data: *const c_void,
        data_bytes: u32,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_decoder_recover(
        decoder: *const WirehairV3Decoder,
        message_out: *mut c_void,
        output_capacity: u64,
        bytes_out: *mut u64,
    ) -> WirehairV3Result;

    pub fn wirehair_v3_decoder_recover_block(
        decoder: *const WirehairV3Decoder,
        block_id: u32,
        block_out: *mut c_void,
        output_capacity: u32,
        bytes_out: *mut u32,
    ) -> WirehairV3Result;
}
