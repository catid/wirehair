//! Safe, idiomatic Rust bindings for **Wirehair V3 (`WIREHAIR_3.0`)**.
//!
//! Wirehair V3 is a rateless erasure-correcting block code supporting
//! `K = 2..=262,144` source blocks (`block_bytes = 7..=64 MiB`), deterministic
//! 32-byte `"WHV3"` wire descriptors, zero-copy receive slots, optional
//! external output staging, and multi-threaded strip-parallel execution (`1..=63` workers).
//!
//! # Quick Start
//! ```
//! use purrfec_wirehair::{DecodeStatus, Decoder, DecoderOptions, Descriptor, Encoder, EncoderOptions};
//!
//! let message: Vec<u8> = (0..16_000u32).map(|i| (i.wrapping_mul(31) & 0xff) as u8).collect();
//! let desc = Descriptor::new(message.len() as u64, 1000, 1)?;
//!
//! let encoder = Encoder::new(desc, &message, EncoderOptions::default())?;
//! let mut decoder = Decoder::new(desc, DecoderOptions::default())?;
//!
//! // Deliver packets 2..K (skipping systematic blocks 0 and 1) plus repair packets K, K+1, ...
//! let k = desc.block_count();
//! let mut next_id = 2u32;
//! loop {
//!     let pkt = encoder.emit_packet(next_id)?;
//!     if decoder.push_packet(next_id, &pkt)? == DecodeStatus::Decoded {
//!         break;
//!     }
//!     next_id += 1;
//! }
//!
//! let recovered = decoder.recover()?;
//! assert_eq!(recovered, message);
//! # Ok::<(), purrfec_wirehair::Error>(())
//! ```

#![deny(unsafe_op_in_unsafe_fn)]
#![deny(missing_debug_implementations)]
#![warn(missing_docs)]

use std::alloc::{alloc, dealloc, Layout};
use std::cell::Cell;
use std::ffi::{c_void, CStr};
use std::fmt;
use std::marker::PhantomData;
use std::ptr::NonNull;
use std::slice;
use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::thread::{self, JoinHandle};

pub use purrfec_wirehair_sys as sys;

/// Minimum supported source block size in bytes (`7`).
pub const MIN_BLOCK_BYTES: u32 = sys::WIREHAIR_V3_MIN_BLOCK_BYTES;
/// Maximum supported source block size in bytes (`64 MiB`).
pub const MAX_BLOCK_BYTES: u32 = sys::WIREHAIR_V3_MAX_BLOCK_BYTES;
/// Minimum supported source block count `K` (`2`).
pub const MIN_BLOCKS: u32 = sys::WIREHAIR_V3_MIN_BLOCKS;
/// Maximum supported source block count `K` (`262,144`).
pub const MAX_BLOCKS: u32 = sys::WIREHAIR_V3_MAX_BLOCKS;
/// Maximum supported worker threads for strip-parallel execution (`63`).
pub const MAX_WORKERS: u32 = sys::WIREHAIR_V3_MAX_WORKERS;
/// Wire length in bytes of a serialized `"WHV3"` descriptor (`32`).
pub const DESCRIPTOR_BYTES: usize = sys::WIREHAIR_V3_DESCRIPTOR_BYTES;
/// Required arena alignment in bytes (`64`).
pub const ARENA_ALIGNMENT: usize = sys::WIREHAIR_V3_ARENA_ALIGNMENT;
/// Standard certified V3.0 K-only profile identifier (`"WHV3K002"`).
pub const PROFILE_DEFAULT: u64 = sys::WIREHAIR_V3_PROFILE_DEFAULT;

/// Default per-decoder memory ceiling (`4 GiB` on 64-bit targets, `1 GiB` on 32-bit targets)
/// guarding against untrusted oversized wire descriptors.
#[cfg(target_pointer_width = "64")]
pub const DEFAULT_MAX_DECODER_MEMORY_BYTES: usize = 1usize << 32;
/// Default per-decoder memory ceiling (`4 GiB` on 64-bit targets, `1 GiB` on 32-bit targets)
/// guarding against untrusted oversized wire descriptors.
#[cfg(not(target_pointer_width = "64"))]
pub const DEFAULT_MAX_DECODER_MEMORY_BYTES: usize = 1usize << 30;

/// Convenience `Result` alias for Wirehair V3 operations.
pub type Result<T> = std::result::Result<T, Error>;

/// Error codes returned by Wirehair V3 (`WirehairV3Result`).
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash)]
pub enum Error {
    /// Additional linearly independent packets are required before decoding can finish.
    NeedMore,
    /// One or more arguments were null, out of range, or improperly aliased.
    InvalidInput,
    /// Message, block, packet, or option struct size is invalid or overflows bounds.
    InvalidSize,
    /// Descriptor encoding version is unsupported.
    UnsupportedVersion,
    /// Descriptor profile identifier is unsupported.
    UnsupportedProfile,
    /// Extra equations disagree with the received payload.
    CorruptPayload,
    /// Explicit ISA unavailable on this build or host.
    UnsupportedIsa,
    /// Caller-supplied buffer is too small for the requested operation.
    BufferTooSmall,
    /// Arena base pointer was not 64-byte aligned.
    UnalignedArena,
    /// Decoder receive slot pool is full; increase `max_extra_repairs` or commit/release slots.
    PoolFull,
    /// Duplicate packet ID arrived with conflicting payload bytes.
    DuplicateConflict,
    /// Seed failed to produce a full-rank encoding matrix (retry with another seed).
    BadSeed,
    /// Handle is not in the required state (e.g. decoder not decoded yet, or reserved slot open).
    NotReady,
    /// Host memory allocation or worker-thread creation failed.
    ResourceExhausted,
    /// Unrecognized numeric result code from the C library.
    Unknown(i32),
}

impl Error {
    /// Convert a raw `WirehairV3Result` status into `Result<()>`.
    pub fn from_raw(code: sys::WirehairV3Result) -> Result<()> {
        match code {
            sys::WirehairV3_Success => Ok(()),
            sys::WirehairV3_NeedMore => Err(Self::NeedMore),
            sys::WirehairV3_InvalidInput => Err(Self::InvalidInput),
            sys::WirehairV3_InvalidSize => Err(Self::InvalidSize),
            sys::WirehairV3_UnsupportedVersion => Err(Self::UnsupportedVersion),
            sys::WirehairV3_UnsupportedProfile => Err(Self::UnsupportedProfile),
            sys::WirehairV3_UnsupportedIsa => Err(Self::UnsupportedIsa),
            sys::WirehairV3_CorruptPayload => Err(Self::CorruptPayload),
            sys::WirehairV3_BufferTooSmall => Err(Self::BufferTooSmall),
            sys::WirehairV3_UnalignedArena => Err(Self::UnalignedArena),
            sys::WirehairV3_PoolFull => Err(Self::PoolFull),
            sys::WirehairV3_DuplicateConflict => Err(Self::DuplicateConflict),
            sys::WirehairV3_BadSeed => Err(Self::BadSeed),
            sys::WirehairV3_NotReady => Err(Self::NotReady),
            other => Err(Self::Unknown(other)),
        }
    }

    /// Return the underlying raw `WirehairV3Result` integer code.
    pub fn raw_code(self) -> sys::WirehairV3Result {
        match self {
            Self::NeedMore => sys::WirehairV3_NeedMore,
            Self::InvalidInput => sys::WirehairV3_InvalidInput,
            Self::InvalidSize => sys::WirehairV3_InvalidSize,
            Self::UnsupportedVersion => sys::WirehairV3_UnsupportedVersion,
            Self::UnsupportedProfile => sys::WirehairV3_UnsupportedProfile,
            Self::UnsupportedIsa => sys::WirehairV3_UnsupportedIsa,
            Self::CorruptPayload => sys::WirehairV3_CorruptPayload,
            Self::BufferTooSmall => sys::WirehairV3_BufferTooSmall,
            Self::UnalignedArena => sys::WirehairV3_UnalignedArena,
            Self::PoolFull => sys::WirehairV3_PoolFull,
            Self::DuplicateConflict => sys::WirehairV3_DuplicateConflict,
            Self::BadSeed => sys::WirehairV3_BadSeed,
            Self::NotReady => sys::WirehairV3_NotReady,
            Self::ResourceExhausted => -1,
            Self::Unknown(code) => code,
        }
    }

    /// Return the canonical C result string from `wirehair_v3_result_string`.
    pub fn as_str(self) -> &'static str {
        match self {
            Self::ResourceExhausted => "WirehairV3_ResourceExhausted",
            other => result_string(other.raw_code()),
        }
    }
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

impl std::error::Error for Error {}

/// Return the static result name string for any raw `WirehairV3Result` code.
pub fn result_string(code: sys::WirehairV3Result) -> &'static str {
    if !(sys::WirehairV3_Success..=sys::WirehairV3_UnsupportedIsa).contains(&code) {
        return "WirehairV3_Unknown";
    }
    // SAFETY: `code` is validated to be a defined `WirehairV3Result` enumerator (`0..=13`),
    // and `wirehair_v3_result_string` returns a static NUL-terminated ASCII literal.
    let ptr = unsafe { sys::wirehair_v3_result_string(code) };
    if ptr.is_null() {
        return "WirehairV3_Unknown";
    }
    // SAFETY: static lifetime string literal owned by the compiled C library.
    unsafe { CStr::from_ptr(ptr) }
        .to_str()
        .unwrap_or("WirehairV3_Unknown")
}

/// Internal Wirehair V3 index width regime selected automatically from `K`.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash)]
pub enum Regime {
    /// 16-bit column index regime (`K <= 58,368` for `max_extra_repairs <= 1,024`).
    Pc16,
    /// 32-bit column index regime (`K > 58,368`, up to `262,144`, or when `K + s + max_extra_repairs > 65,533`).
    Pc32,
}

impl Regime {
    fn from_raw(raw: sys::WirehairV3Regime) -> Result<Self> {
        match raw {
            sys::WirehairV3Regime_Pc16 => Ok(Self::Pc16),
            sys::WirehairV3Regime_Pc32 => Ok(Self::Pc32),
            _ => Err(Error::InvalidInput),
        }
    }
}

/// Runtime SIMD kernel override (`WirehairV3IsaOverride`).
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash, Default)]
pub enum IsaOverride {
    /// Automatically select the fastest ISA supported by the host CPU and OS.
    #[default]
    Auto,
    /// Portable scalar fallback.
    Scalar,
    /// x86-64 SSSE3 + SSE4.1 + PCLMULQDQ.
    Ssse3,
    /// x86-64 AVX2 + PCLMULQDQ.
    Avx2,
    /// x86-64 AVX2 + GFNI + PCLMULQDQ.
    Avx2Gfni,
    /// x86-64 AVX-512 (F/BW/DQ/VL) + PCLMULQDQ.
    Avx512,
    /// x86-64 AVX-512 + GFNI + VPCLMULQDQ.
    Avx512Gfni,
    /// ARMv8.0-A NEON (AdvSIMD, `+nocrypto`).
    Neon,
    /// ARMv8-A NEON + 64-bit Polynomial Multiply (`PMULL64` / `+aes`).
    NeonPmull,
    /// ARMv8 NEON with PMULL and SHA3 (`EOR3`).
    NeonSha3,
    /// WebAssembly `SIMD128` (`v128`).
    WasmSimd128,
}

impl IsaOverride {
    fn to_raw(self) -> sys::WirehairV3IsaOverride {
        match self {
            Self::Auto => sys::WirehairV3Isa_Auto,
            Self::Scalar => sys::WirehairV3Isa_Scalar,
            Self::Ssse3 => sys::WirehairV3Isa_SSSE3,
            Self::Avx2 => sys::WirehairV3Isa_AVX2,
            Self::Avx2Gfni => sys::WirehairV3Isa_AVX2_GFNI,
            Self::Avx512 => sys::WirehairV3Isa_AVX512,
            Self::Avx512Gfni => sys::WirehairV3Isa_AVX512_GFNI,
            Self::Neon => sys::WirehairV3Isa_NEON,
            Self::NeonPmull => sys::WirehairV3Isa_NEON_PMULL,
            Self::NeonSha3 => sys::WirehairV3Isa_NEON_SHA3,
            Self::WasmSimd128 => sys::WirehairV3Isa_WASM_SIMD128,
        }
    }
}

/// Query the active SIMD kernel table name selected for `isa_override` on this host.
pub fn active_isa_name(isa_override: IsaOverride) -> Option<&'static str> {
    // SAFETY: wirehair_v3_active_isa_name returns either null or a static ASCII string.
    let ptr = unsafe { sys::wirehair_v3_active_isa_name(isa_override.to_raw()) };
    if ptr.is_null() {
        return None;
    }
    // SAFETY: static lifetime string literal owned by the compiled C library.
    unsafe { CStr::from_ptr(ptr) }.to_str().ok()
}

/// Progress status returned by decoder packet ingestion and `try_decode`.
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash)]
pub enum DecodeStatus {
    /// More linearly independent packets are still needed.
    NeedMore,
    /// Message recovery succeeded; call `recover()` or `recover_block()`.
    Decoded,
}

/// Canonical 32-byte `"WHV3"` session descriptor.
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct Descriptor {
    raw: sys::WirehairV3Descriptor,
}

impl Descriptor {
    /// Initialize a validated descriptor using the default certified V3.0 profile.
    pub fn new(message_bytes: u64, block_bytes: u32, seed: u32) -> Result<Self> {
        Self::with_profile(PROFILE_DEFAULT, message_bytes, block_bytes, seed)
    }

    /// Initialize a validated descriptor with an explicit profile identifier (`0` selects default).
    pub fn with_profile(
        profile_id: u64,
        message_bytes: u64,
        block_bytes: u32,
        seed: u32,
    ) -> Result<Self> {
        let mut raw = sys::WirehairV3Descriptor {
            magic: [0; 4],
            encoding_version: 0,
            profile_id: 0,
            message_bytes: 0,
            block_bytes: 0,
            seed: 0,
        };
        // SAFETY: raw is valid writable storage for WirehairV3Descriptor.
        let rc = unsafe {
            sys::wirehair_v3_descriptor_init(&mut raw, profile_id, message_bytes, block_bytes, seed)
        };
        Error::from_raw(rc)?;
        Ok(Self { raw })
    }

    /// Serialize this descriptor into its canonical 32-byte little-endian wire representation.
    pub fn serialize(&self) -> Result<[u8; DESCRIPTOR_BYTES]> {
        let mut out = [0u8; DESCRIPTOR_BYTES];
        // SAFETY: &self.raw and out are disjoint, properly sized buffers.
        let rc = unsafe {
            sys::wirehair_v3_descriptor_serialize(
                &self.raw,
                out.as_mut_ptr().cast::<c_void>(),
                out.len(),
            )
        };
        Error::from_raw(rc)?;
        Ok(out)
    }

    /// Parse and validate a 32-byte wire descriptor.
    pub fn validate(bytes: &[u8]) -> Result<Self> {
        let mut raw = sys::WirehairV3Descriptor {
            magic: [0; 4],
            encoding_version: 0,
            profile_id: 0,
            message_bytes: 0,
            block_bytes: 0,
            seed: 0,
        };
        // SAFETY: bytes is valid for bytes.len() reads and raw is disjoint writable storage.
        let rc = unsafe {
            sys::wirehair_v3_descriptor_validate(
                bytes.as_ptr().cast::<c_void>(),
                bytes.len(),
                &mut raw,
            )
        };
        Error::from_raw(rc)?;
        Ok(Self { raw })
    }

    /// Wire encoding version (`1`).
    pub fn encoding_version(&self) -> u32 {
        self.raw.encoding_version
    }

    /// Profile identifier.
    pub fn profile_id(&self) -> u64 {
        self.raw.profile_id
    }

    /// Exact original message length in bytes.
    pub fn message_bytes(&self) -> u64 {
        self.raw.message_bytes
    }

    /// Nominal packet payload size in bytes (`7..=64 MiB`).
    pub fn block_bytes(&self) -> u32 {
        self.raw.block_bytes
    }

    /// Seed value for deterministic matrix and repair generation.
    pub fn seed(&self) -> u32 {
        self.raw.seed
    }

    /// Total number of source blocks `K = ceil(message_bytes / block_bytes)`.
    pub fn block_count(&self) -> u32 {
        let bb = u64::from(self.raw.block_bytes);
        let q = self.raw.message_bytes / bb;
        let rem = self.raw.message_bytes % bb;
        (q + u64::from(rem != 0)) as u32
    }

    /// Byte length of the final systematic block `K - 1` (`1..=block_bytes`).
    pub fn final_block_bytes(&self) -> u32 {
        let bb = u64::from(self.raw.block_bytes);
        let rem = self.raw.message_bytes % bb;
        if rem == 0 {
            self.raw.block_bytes
        } else {
            rem as u32
        }
    }

    /// Access the underlying raw C descriptor struct.
    pub fn as_raw(&self) -> &sys::WirehairV3Descriptor {
        &self.raw
    }
}

/// Arena memory and geometry requirements reported by Wirehair V3.
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct Requirements {
    /// Required 64-byte-aligned arena size in bytes.
    pub arena_bytes: u64,
    /// Exact original message length in bytes.
    pub message_bytes: u64,
    /// Nominal packet payload size in bytes.
    pub block_bytes: u32,
    /// Byte length of the final systematic block `K - 1`.
    pub final_block_bytes: u32,
    /// Number of source blocks `K`.
    pub block_count: u32,
    /// Required arena alignment in bytes (`64`).
    pub arena_alignment: u32,
    /// Selected internal regime (`Pc16` or `Pc32`).
    pub regime: Regime,
}

impl Requirements {
    fn from_raw(raw: sys::WirehairV3Requirements) -> Result<Self> {
        Ok(Self {
            arena_bytes: raw.arena_bytes,
            message_bytes: raw.message_bytes,
            block_bytes: raw.block_bytes,
            final_block_bytes: raw.final_block_bytes,
            block_count: raw.block_count,
            arena_alignment: raw.arena_alignment as u32,
            regime: Regime::from_raw(raw.regime)?,
        })
    }
}

/// Configuration options for [`Encoder`].
#[derive(Debug, Clone)]
pub struct EncoderOptions {
    /// Optional shared executor, retained for the codec lifetime.
    pub pool: Option<Arc<ThreadPool>>,

    /// Runtime SIMD ISA override (default: [`IsaOverride::Auto`]).
    pub isa_override: IsaOverride,
    /// Worker thread count (`0` or `1` = single-threaded; `2..=63` = strip-parallel MT).
    pub workers: u32,
}

impl Default for EncoderOptions {
    fn default() -> Self {
        Self {
            isa_override: IsaOverride::Auto,
            pool: None,
            workers: 1,
        }
    }
}

impl EncoderOptions {
    /// Bind a shared executor.
    pub fn with_pool(mut self, pool: Arc<ThreadPool>) -> Self {
        self.workers = pool.max_workers;
        self.pool = Some(pool);
        self
    }

    /// Set runtime SIMD ISA override.
    pub fn with_isa_override(mut self, isa_override: IsaOverride) -> Self {
        self.isa_override = isa_override;
        self
    }

    /// Set worker thread count (`0` or `1` for 1T; `2..=63` for strip-parallel MT).
    pub fn with_workers(mut self, workers: u32) -> Self {
        self.pool = None;
        self.workers = workers;
        self
    }
}

/// Configuration options for [`Decoder`].
#[derive(Debug, Clone)]
pub struct DecoderOptions {
    /// Optional shared executor, retained for the codec lifetime.
    pub pool: Option<Arc<ThreadPool>>,
    /// Extra repair slots beyond `K` (`0` uses C default `16`; maximum `1024`).
    pub max_extra_repairs: u32,
    /// Runtime SIMD ISA override (default: [`IsaOverride::Auto`]).
    pub isa_override: IsaOverride,
    /// Worker thread count (`0` or `1` = single-threaded; `2..=63` = strip-parallel MT).
    pub workers: u32,
    /// Stage decoded `K * block_bytes` output in a separate owned buffer instead of inside the arena.
    ///
    /// When `true`, callers can extract the decoded message zero-copy via
    /// [`Decoder::into_external_output`].
    pub use_external_output: bool,
    /// Maximum combined arena + external-output bytes allowed for [`Decoder::new`]
    /// (default: [`DEFAULT_MAX_DECODER_MEMORY_BYTES`]; pass `usize::MAX` to disable cap).
    pub max_memory_bytes: usize,
}

impl Default for DecoderOptions {
    fn default() -> Self {
        Self {
            max_extra_repairs: 16,
            isa_override: IsaOverride::Auto,
            pool: None,
            workers: 1,
            use_external_output: false,
            max_memory_bytes: DEFAULT_MAX_DECODER_MEMORY_BYTES,
        }
    }
}

impl DecoderOptions {
    /// Bind a shared executor.
    pub fn with_pool(mut self, pool: Arc<ThreadPool>) -> Self {
        self.workers = pool.max_workers;
        self.pool = Some(pool);
        self
    }
    /// Set extra repair pool capacity (`0` uses default `16`, max `1024`).
    pub fn with_max_extra_repairs(mut self, max_extra_repairs: u32) -> Self {
        self.max_extra_repairs = max_extra_repairs;
        self
    }

    /// Set runtime SIMD ISA override.
    pub fn with_isa_override(mut self, isa_override: IsaOverride) -> Self {
        self.isa_override = isa_override;
        self
    }

    /// Set worker thread count (`0` or `1` for 1T; `2..=63` for strip-parallel MT).
    pub fn with_workers(mut self, workers: u32) -> Self {
        self.pool = None;
        self.workers = workers;
        self
    }

    /// Enable or disable external output buffer staging.
    pub fn with_external_output(mut self, use_external_output: bool) -> Self {
        self.use_external_output = use_external_output;
        self
    }

    /// Set the maximum combined arena + external-output bytes allowed for [`Decoder::new`].
    pub fn with_max_memory_bytes(mut self, max_memory_bytes: usize) -> Self {
        self.max_memory_bytes = max_memory_bytes;
        self
    }
}

/// Owned 64-byte-aligned arena allocation for Wirehair V3 handles.
struct AlignedArena {
    ptr: NonNull<u8>,
    layout: Layout,
}

// SAFETY: AlignedArena owns its heap allocation exclusively.
unsafe impl Send for AlignedArena {}
// SAFETY: Shared references only allow reading via synchronized / const C APIs.
unsafe impl Sync for AlignedArena {}

impl AlignedArena {
    fn new(size: usize, align: usize) -> Result<Self> {
        let align = align.max(ARENA_ALIGNMENT);
        if !align.is_power_of_two() || size == 0 {
            return Err(Error::InvalidSize);
        }
        let layout = Layout::from_size_align(size, align).map_err(|_| Error::InvalidSize)?;
        // SAFETY: layout has non-zero size and power-of-two alignment.
        let raw = unsafe { alloc(layout) };
        let ptr = NonNull::new(raw).ok_or(Error::ResourceExhausted)?;
        Ok(Self { ptr, layout })
    }

    fn as_mut_ptr(&mut self) -> *mut c_void {
        self.ptr.as_ptr().cast::<c_void>()
    }

    fn len(&self) -> usize {
        self.layout.size()
    }
}

impl Drop for AlignedArena {
    fn drop(&mut self) {
        // SAFETY: ptr was allocated with self.layout via alloc_zeroed.
        unsafe { dealloc(self.ptr.as_ptr(), self.layout) };
    }
}

fn alloc_uninit_bytes(total: usize, max_bytes: usize) -> Result<Vec<u8>> {
    if total > max_bytes {
        return Err(Error::InvalidSize);
    }
    let mut buf = Vec::new();
    buf.try_reserve_exact(total)
        .map_err(|_| Error::ResourceExhausted)?;
    Ok(buf)
}

struct WorkState {
    epoch: u64,
    task_count: u32,
    task_fn: Option<sys::WirehairV3TaskFn>,
    task_ctx: usize,
    done_workers: usize,
    stop: bool,
}

struct PoolState {
    dispatch_lock: Mutex<()>,
    shared: Mutex<WorkState>,
    cv_work: Condvar,
    cv_done: Condvar,
    next_idx: AtomicU32,
    bg_count: usize,
}

/// Synchronous strip-parallel worker pool implementing `WirehairV3Exec`.
pub struct ThreadPool {
    state: Arc<PoolState>,
    workers: Vec<JoinHandle<()>>,
    max_workers: u32,
}

impl fmt::Debug for ThreadPool {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ThreadPool")
            .field("workers", &self.max_workers)
            .finish()
    }
}
impl ThreadPool {
    fn bind(workers: u32, shared: Option<&Arc<Self>>) -> Result<Option<Arc<Self>>> {
        if let Some(pool) = shared {
            return Ok(Some(pool.clone()));
        }
        if workers <= 1 {
            return Ok(None);
        }
        Self::new(workers).map(Some)
    }

    /// Create a synchronous pool that may be shared by multiple codecs.
    pub fn new(workers: u32) -> Result<Arc<Self>> {
        if workers == 0 || workers > MAX_WORKERS {
            return Err(Error::InvalidInput);
        }
        let bg_count = (workers - 1) as usize;
        let state = Arc::new(PoolState {
            dispatch_lock: Mutex::new(()),
            shared: Mutex::new(WorkState {
                epoch: 0,
                task_count: 0,
                task_fn: None,
                task_ctx: 0,
                done_workers: 0,
                stop: false,
            }),
            cv_work: Condvar::new(),
            cv_done: Condvar::new(),
            next_idx: AtomicU32::new(0),
            bg_count,
        });

        struct SpawnGuard {
            state: Arc<PoolState>,
            workers: Vec<thread::JoinHandle<()>>,
        }

        impl Drop for SpawnGuard {
            fn drop(&mut self) {
                if !self.workers.is_empty() {
                    {
                        let mut guard = self.state.shared.lock().unwrap_or_else(|e| e.into_inner());
                        guard.stop = true;
                    }
                    self.state.cv_work.notify_all();
                    for h in self.workers.drain(..) {
                        let _ = h.join();
                    }
                }
            }
        }

        let mut spawn_guard = SpawnGuard {
            state: Arc::clone(&state),
            workers: Vec::with_capacity(bg_count),
        };
        for idx in 0..bg_count {
            let st = Arc::clone(&state);
            let h = thread::Builder::new()
                .name(format!("wh3-worker-{idx}"))
                .spawn(move || {
                    let mut seen_epoch = 0u64;
                    loop {
                        let (task_count, task_fn, task_ctx) = {
                            let mut guard = st.shared.lock().unwrap_or_else(|e| e.into_inner());
                            while !guard.stop && guard.epoch == seen_epoch {
                                guard = st.cv_work.wait(guard).unwrap_or_else(|e| e.into_inner());
                            }
                            if guard.stop {
                                break;
                            }
                            seen_epoch = guard.epoch;
                            (guard.task_count, guard.task_fn, guard.task_ctx)
                        };

                        if let Some(func) = task_fn {
                            let ctx_ptr = task_ctx as *mut c_void;
                            loop {
                                let i = st.next_idx.fetch_add(1, Ordering::Relaxed);
                                if i >= task_count {
                                    break;
                                }
                                // SAFETY: C++ Wirehair task_fn is safe across distinct task indices.
                                unsafe { func(ctx_ptr, i) };
                            }
                        }

                        let mut guard = st.shared.lock().unwrap_or_else(|e| e.into_inner());
                        guard.done_workers += 1;
                        if guard.done_workers == st.bg_count {
                            st.cv_done.notify_one();
                        }
                    }
                })
                .map_err(|_| Error::ResourceExhausted)?;
            spawn_guard.workers.push(h);
        }

        let workers_vec = std::mem::take(&mut spawn_guard.workers);
        Ok(Arc::new(Self {
            state,
            workers: workers_vec,
            max_workers: workers,
        }))
    }

    fn as_exec(&self) -> sys::WirehairV3Exec {
        sys::WirehairV3Exec {
            parallel_for: Some(parallel_for_trampoline),
            exec_ctx: Arc::as_ptr(&self.state) as *mut c_void,
            max_workers: self.max_workers as usize,
        }
    }
}

impl Drop for ThreadPool {
    fn drop(&mut self) {
        {
            let mut guard = self.state.shared.lock().unwrap_or_else(|e| e.into_inner());
            guard.stop = true;
        }
        self.state.cv_work.notify_all();
        for h in self.workers.drain(..) {
            let _ = h.join();
        }
    }
}

unsafe extern "C" fn parallel_for_trampoline(
    exec_ctx: *mut c_void,
    task_count: u32,
    task_fn: sys::WirehairV3TaskFn,
    task_ctx: *mut c_void,
) {
    if task_count == 0 {
        return;
    }
    if exec_ctx.is_null() || task_count == 1 {
        for i in 0..task_count {
            // SAFETY: Contract of WirehairV3ParallelForFn requires invoking task_fn(task_ctx, i).
            unsafe { task_fn(task_ctx, i) };
        }
        return;
    }

    let _ = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        // SAFETY: exec_ctx points to the pinned PoolState inside Arc<PoolState>, kept alive by
        // the owning Encoder / Decoder for its entire lifetime.
        let st = unsafe { &*(exec_ctx as *const PoolState) };
        let _dispatch_guard = st.dispatch_lock.lock().unwrap_or_else(|e| e.into_inner());
        {
            let mut guard = st.shared.lock().unwrap_or_else(|e| e.into_inner());
            guard.task_count = task_count;
            guard.task_fn = Some(task_fn);
            guard.task_ctx = task_ctx as usize;
            guard.done_workers = 0;
            st.next_idx.store(0, Ordering::Relaxed);
            guard.epoch = guard.epoch.wrapping_add(1);
        }
        st.cv_work.notify_all();

        loop {
            let idx = st.next_idx.fetch_add(1, Ordering::Relaxed);
            if idx >= task_count {
                break;
            }
            // SAFETY: Distinct indices are claimed atomically via fetch_add.
            unsafe { task_fn(task_ctx, idx) };
        }

        let mut guard = st.shared.lock().unwrap_or_else(|e| e.into_inner());
        while guard.done_workers < st.bg_count {
            guard = st.cv_done.wait(guard).unwrap_or_else(|e| e.into_inner());
        }
        guard.task_fn = None;
        guard.task_ctx = 0;
    }));
}

fn build_raw_encoder_options(
    options: EncoderOptions,
    pool: Option<&Arc<ThreadPool>>,
) -> Result<sys::WirehairV3EncoderOptions> {
    let exec = match pool.or(options.pool.as_ref()) {
        Some(p) => p.as_exec(),
        None => {
            if options.workers > MAX_WORKERS {
                return Err(Error::InvalidInput);
            }
            if options.workers > 1 {
                // Used for requirements() queries without spawning threads.
                sys::WirehairV3Exec {
                    parallel_for: Some(parallel_for_trampoline),
                    exec_ctx: std::ptr::null_mut(),
                    max_workers: options.workers as usize,
                }
            } else {
                sys::WirehairV3Exec::default()
            }
        }
    };
    Ok(sys::WirehairV3EncoderOptions {
        isa_override: options.isa_override.to_raw(),
        strip_resident: 0,
        exec,
    })
}

fn build_raw_decoder_options(
    options: DecoderOptions,
    pool: Option<&Arc<ThreadPool>>,
    ext_ptr: *mut c_void,
    ext_bytes: u64,
) -> Result<sys::WirehairV3DecoderOptions> {
    let exec = match pool.or(options.pool.as_ref()) {
        Some(p) => p.as_exec(),
        None => {
            if options.workers > MAX_WORKERS {
                return Err(Error::InvalidInput);
            }
            if options.workers > 1 {
                sys::WirehairV3Exec {
                    parallel_for: Some(parallel_for_trampoline),
                    exec_ctx: std::ptr::null_mut(),
                    max_workers: options.workers as usize,
                }
            } else {
                sys::WirehairV3Exec::default()
            }
        }
    };
    Ok(sys::WirehairV3DecoderOptions {
        max_extra_repairs: options.max_extra_repairs,
        isa_override: options.isa_override.to_raw(),
        use_external_output: usize::from(options.use_external_output),
        external_output_buf: ext_ptr,
        external_output_bytes: ext_bytes,
        plan: std::ptr::null(),
        exec,
    })
}

fn emit_packet_raw(
    raw: *const sys::WirehairV3Encoder,
    packet_id: u32,
    out: &mut [u8],
) -> Result<usize> {
    let cap = u32::try_from(out.len()).unwrap_or(u32::MAX);
    let mut written = 0u32;
    // SAFETY: raw is a valid initialized encoder handle; out is valid writable memory.
    let rc = unsafe {
        sys::wirehair_v3_encoder_emit_packet(
            raw,
            packet_id,
            out.as_mut_ptr().cast::<c_void>(),
            cap,
            &mut written,
        )
    };
    Error::from_raw(rc)?;
    Ok(written as usize)
}

fn emit_repair_raw(
    raw: *const sys::WirehairV3Encoder,
    repair_id: u32,
    out: &mut [u8],
) -> Result<usize> {
    let cap = u32::try_from(out.len()).unwrap_or(u32::MAX);
    let mut written = 0u32;
    // SAFETY: raw is a valid initialized encoder handle; out is valid writable memory.
    let rc = unsafe {
        sys::wirehair_v3_encoder_emit_repair(
            raw,
            repair_id,
            out.as_mut_ptr().cast::<c_void>(),
            cap,
            &mut written,
        )
    };
    Error::from_raw(rc)?;
    Ok(written as usize)
}

/// Configuration options for [`EncoderPlan::new`].
#[derive(Debug, Clone)]
pub struct PlanOptions {
    /// Optional shared executor, retained for the codec lifetime.
    pub pool: Option<Arc<ThreadPool>>,
    /// Runtime SIMD ISA override (`IsaOverride::Auto` by default).
    pub isa_override: IsaOverride,
    /// Pre-cached sequential repair supports `[K .. K + count)` (`0` = default `max(64, min(K, 4096))`, `u32::MAX` = disabled).
    pub prefix_repair_cache: u32,
    /// Worker thread count for parallel precode compilation at large `K` (`1` by default).
    pub workers: u32,
}

impl Default for PlanOptions {
    fn default() -> Self {
        Self {
            isa_override: IsaOverride::Auto,
            prefix_repair_cache: 0,
            pool: None,
            workers: 1,
        }
    }
}

impl PlanOptions {
    /// Bind a shared executor.
    pub fn with_pool(mut self, pool: Arc<ThreadPool>) -> Self {
        self.workers = pool.max_workers;
        self.pool = Some(pool);
        self
    }
    /// Set runtime SIMD ISA override.
    pub fn with_isa_override(mut self, isa_override: IsaOverride) -> Self {
        self.isa_override = isa_override;
        self
    }

    /// Set pre-cached sequential repair support count (`0` = default, `u32::MAX` = disabled).
    pub fn with_prefix_repair_cache(mut self, count: u32) -> Self {
        self.prefix_repair_cache = count;
        self
    }

    /// Set worker thread count for plan compilation (`0..=63`; `0` or `1` runs single-threaded).
    pub fn with_workers(mut self, workers: u32) -> Self {
        self.pool = None;
        self.workers = workers;
        self
    }
}

/// Arena memory and geometry requirements for an [`EncoderPlan`].
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct PlanRequirements {
    /// Required 64-byte-aligned arena size in bytes.
    pub arena_bytes: u64,
    /// Validated profile identifier.
    pub profile_id: u64,
    /// Source block count `K`.
    pub block_count: u32,
    /// Precode seed.
    pub seed: u32,
    /// Required arena alignment in bytes (`64`).
    pub arena_alignment: u32,
    /// Internal index width regime (`Pc16` or `Pc32`).
    pub regime: Regime,
}

impl PlanRequirements {
    fn from_raw(raw: sys::WirehairV3PlanRequirements) -> Result<Self> {
        Ok(Self {
            arena_bytes: raw.arena_bytes,
            profile_id: raw.profile_id,
            block_count: raw.block_count,
            seed: raw.seed,
            arena_alignment: raw.arena_alignment,
            regime: Regime::from_raw(raw.regime)?,
        })
    }
}

fn build_raw_plan_options(
    options: PlanOptions,
    pool: Option<&Arc<ThreadPool>>,
) -> Result<sys::WirehairV3PlanOptions> {
    let exec = match pool.or(options.pool.as_ref()) {
        Some(p) => p.as_exec(),
        None => {
            if options.workers > MAX_WORKERS {
                return Err(Error::InvalidInput);
            }
            if options.workers > 1 {
                sys::WirehairV3Exec {
                    parallel_for: Some(parallel_for_trampoline),
                    exec_ctx: std::ptr::null_mut(),
                    max_workers: options.workers as usize,
                }
            } else {
                sys::WirehairV3Exec::default()
            }
        }
    };
    Ok(sys::WirehairV3PlanOptions {
        isa_override: options.isa_override.to_raw(),
        prefix_repair_cache: options.prefix_repair_cache,
        exec,
    })
}

/// Immutable precompiled per-`(profile_id, K, seed)` Wirehair V3 encoder plan.
///
/// Once constructed via [`EncoderPlan::new`], the plan is 100% bitwise immutable (`Send + Sync`)
/// and may be shared across threads and reused across arbitrary packet sizes `S in [7 B .. 64 MiB]`
/// via [`Encoder::with_plan`]. For `K <= 32` the plan precomputes the
/// Direct-Form generator matrix `W`.
pub struct EncoderPlan {
    raw: NonNull<sys::WirehairV3EncoderPlan>,
    req: PlanRequirements,
    _arena: AlignedArena,
}

// SAFETY: EncoderPlan's arena is 100% immutable after `wirehair_v3_plan_init` completes.
unsafe impl Send for EncoderPlan {}
unsafe impl Sync for EncoderPlan {}

impl fmt::Debug for EncoderPlan {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("EncoderPlan")
            .field("req", &self.req)
            .finish()
    }
}

impl EncoderPlan {
    /// Query arena requirements for an immutable `(K, seed)` encoder plan using [`PROFILE_DEFAULT`].
    pub fn requirements(
        block_count: u32,
        seed: u32,
        options: PlanOptions,
    ) -> Result<PlanRequirements> {
        Self::requirements_with_profile(PROFILE_DEFAULT, block_count, seed, options)
    }

    /// Query arena requirements for an immutable `(profile_id, K, seed)` encoder plan.
    pub fn requirements_with_profile(
        profile_id: u64,
        block_count: u32,
        seed: u32,
        options: PlanOptions,
    ) -> Result<PlanRequirements> {
        let raw_opts = build_raw_plan_options(options, None)?;
        let mut raw_req = sys::WirehairV3PlanRequirements::default();
        // SAFETY: raw_opts and raw_req are valid disjoint stack structs.
        let rc = unsafe {
            sys::wirehair_v3_plan_requirements(
                profile_id,
                block_count,
                seed,
                &raw_opts,
                &mut raw_req,
            )
        };
        Error::from_raw(rc)?;
        PlanRequirements::from_raw(raw_req)
    }

    /// Compile an immutable reusable encoder plan for `(block_count, seed)` using [`PROFILE_DEFAULT`].
    pub fn new(block_count: u32, seed: u32, options: PlanOptions) -> Result<Self> {
        Self::with_profile(PROFILE_DEFAULT, block_count, seed, options)
    }

    /// Compile an immutable reusable encoder plan for `(profile_id, block_count, seed)`.
    pub fn with_profile(
        profile_id: u64,
        block_count: u32,
        seed: u32,
        options: PlanOptions,
    ) -> Result<Self> {
        let pool = ThreadPool::bind(options.workers, options.pool.as_ref())?;
        let raw_opts = build_raw_plan_options(options, pool.as_ref())?;

        let mut raw_req = sys::WirehairV3PlanRequirements::default();
        // SAFETY: Valid stack structs.
        let rc = unsafe {
            sys::wirehair_v3_plan_requirements(
                profile_id,
                block_count,
                seed,
                &raw_opts,
                &mut raw_req,
            )
        };
        Error::from_raw(rc)?;
        let req = PlanRequirements::from_raw(raw_req)?;

        let arena_bytes = usize::try_from(req.arena_bytes).map_err(|_| Error::InvalidSize)?;
        let mut arena = AlignedArena::new(arena_bytes, req.arena_alignment as usize)?;

        let mut raw_plan: *mut sys::WirehairV3EncoderPlan = std::ptr::null_mut();
        // SAFETY: `arena` is 64B-aligned and `pool` is used synchronously only during `plan_init`.
        let rc = unsafe {
            sys::wirehair_v3_plan_init(
                profile_id,
                block_count,
                seed,
                &raw_opts,
                arena.as_mut_ptr(),
                arena.len(),
                &mut raw_plan,
            )
        };
        Error::from_raw(rc)?;
        let raw = NonNull::new(raw_plan).ok_or(Error::InvalidInput)?;

        Ok(Self {
            raw,
            req,
            _arena: arena,
        })
    }

    /// Plan metadata & arena requirements.
    pub fn info(&self) -> PlanRequirements {
        self.req
    }

    /// Raw immutable FFI pointer.
    pub fn as_raw(&self) -> *const sys::WirehairV3EncoderPlan {
        self.raw.as_ptr()
    }
}

/// Owned, self-contained Wirehair V3 encoder (`'static`).
///
/// `Encoder` is both `Send` and `Sync`: emitting systematic/repair packets concurrently
/// through `&Encoder` is synchronized and safe across threads.
pub struct Encoder {
    raw: NonNull<sys::WirehairV3Encoder>,
    desc: Descriptor,
    req: Requirements,
    // Drop order: `_arena` drops before `_pool` and `_plan`, ensuring the C handle's memory is
    // released while the executor pool and shared immutable `EncoderPlan` remain live.
    _arena: AlignedArena,
    _pool: Option<Arc<ThreadPool>>,
    _plan: Option<Arc<EncoderPlan>>,
}

// SAFETY: Encoder owns its arena and retains its pool and holds no borrowed caller pointers.
unsafe impl Send for Encoder {}
// SAFETY: `&Encoder` only invokes `const WirehairV3Encoder*` C emission routines, whose internal
// repair prefix cache uses atomic release/acquire synchronization and whose `ThreadPool` serializes
// concurrent `parallel_for` dispatches.
unsafe impl Sync for Encoder {}

impl fmt::Debug for Encoder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Encoder")
            .field("desc", &self.desc)
            .field("req", &self.req)
            .finish()
    }
}

impl Encoder {
    /// Query the arena size and geometry requirements for an encoder configuration.
    pub fn requirements(desc: Descriptor, options: EncoderOptions) -> Result<Requirements> {
        let raw_opts = build_raw_encoder_options(options, None)?;
        let mut raw_req = sys::WirehairV3Requirements::default();
        // SAFETY: desc.as_raw(), raw_opts, and raw_req are valid disjoint structs.
        let rc = unsafe {
            sys::wirehair_v3_encoder_requirements(desc.as_raw(), &raw_opts, &mut raw_req)
        };
        Error::from_raw(rc)?;
        Requirements::from_raw(raw_req)
    }

    /// Create an owned Wirehair V3 encoder for `message`.
    pub fn new(desc: Descriptor, message: &[u8], options: EncoderOptions) -> Result<Self> {
        if message.len() as u64 != desc.message_bytes() {
            return Err(Error::InvalidSize);
        }

        let pool = ThreadPool::bind(options.workers, options.pool.as_ref())?;
        let raw_opts = build_raw_encoder_options(options, pool.as_ref())?;

        let mut raw_req = sys::WirehairV3Requirements::default();
        // SAFETY: Valid pointers for requirements query.
        let rc = unsafe {
            sys::wirehair_v3_encoder_requirements(desc.as_raw(), &raw_opts, &mut raw_req)
        };
        Error::from_raw(rc)?;
        let req = Requirements::from_raw(raw_req)?;

        let arena_bytes = usize::try_from(req.arena_bytes).map_err(|_| Error::InvalidSize)?;
        let mut arena = AlignedArena::new(arena_bytes, req.arena_alignment as usize)?;

        let mut raw_enc: *mut sys::WirehairV3Encoder = std::ptr::null_mut();
        // SAFETY: `arena` is 64B-aligned and sized to `req.arena_bytes`; `message` has exact length
        // `desc.message_bytes()`. The encoder consumes the input during init.
        let rc = unsafe {
            sys::wirehair_v3_encoder_init(
                desc.as_raw(),
                message.as_ptr().cast::<c_void>(),
                &raw_opts,
                arena.as_mut_ptr(),
                arena.len(),
                &mut raw_enc,
            )
        };
        Error::from_raw(rc)?;
        let raw = NonNull::new(raw_enc).ok_or(Error::InvalidInput)?;

        Ok(Self {
            raw,
            desc,
            req,
            _arena: arena,
            _pool: pool,
            _plan: None,
        })
    }

    /// Query arena requirements for a plan-backed encoder.
    pub fn requirements_with_plan(
        plan: &EncoderPlan,
        desc: Descriptor,
        options: EncoderOptions,
    ) -> Result<Requirements> {
        let raw_opts = build_raw_encoder_options(options, None)?;
        let mut raw_req = sys::WirehairV3Requirements::default();
        // SAFETY: plan.as_raw(), desc.as_raw(), raw_opts, and raw_req are valid disjoint structs.
        let rc = unsafe {
            sys::wirehair_v3_encoder_requirements_with_plan(
                plan.as_raw(),
                desc.as_raw(),
                &raw_opts,
                &mut raw_req,
            )
        };
        Error::from_raw(rc)?;
        Requirements::from_raw(raw_req)
    }

    /// Create an owned `'static` Wirehair V3 encoder backed by a shared [`EncoderPlan`].
    pub fn with_plan(
        plan: Arc<EncoderPlan>,
        desc: Descriptor,
        message: &[u8],
        options: EncoderOptions,
    ) -> Result<Self> {
        if message.len() as u64 != desc.message_bytes() {
            return Err(Error::InvalidSize);
        }

        let pool = ThreadPool::bind(options.workers, options.pool.as_ref())?;
        let raw_opts = build_raw_encoder_options(options, pool.as_ref())?;

        let mut raw_req = sys::WirehairV3Requirements::default();
        // SAFETY: Valid pointers for requirements_with_plan query.
        let rc = unsafe {
            sys::wirehair_v3_encoder_requirements_with_plan(
                plan.as_raw(),
                desc.as_raw(),
                &raw_opts,
                &mut raw_req,
            )
        };
        Error::from_raw(rc)?;
        let req = Requirements::from_raw(raw_req)?;

        let arena_bytes = usize::try_from(req.arena_bytes).map_err(|_| Error::InvalidSize)?;
        let mut arena = AlignedArena::new(arena_bytes, req.arena_alignment as usize)?;

        let mut raw_enc: *mut sys::WirehairV3Encoder = std::ptr::null_mut();
        // SAFETY: `plan` is retained inside `Self._plan` until after `Self._arena` drops.
        let rc = unsafe {
            sys::wirehair_v3_encoder_init_with_plan(
                plan.as_raw(),
                desc.as_raw(),
                message.as_ptr().cast::<c_void>(),
                &raw_opts,
                arena.as_mut_ptr(),
                arena.len(),
                &mut raw_enc,
            )
        };
        Error::from_raw(rc)?;
        let raw = NonNull::new(raw_enc).ok_or(Error::InvalidInput)?;

        Ok(Self {
            raw,
            desc,
            req,
            _arena: arena,
            _pool: pool,
            _plan: Some(plan),
        })
    }

    /// Descriptor associated with this encoder.
    pub fn descriptor(&self) -> Descriptor {
        self.desc
    }

    /// Arena and geometry requirements for this encoder.
    pub fn info(&self) -> Requirements {
        self.req
    }

    /// Emit any systematic (`packet_id < K`) or repair (`packet_id >= K`) packet into a new `Vec<u8>`.
    pub fn emit_packet(&self, packet_id: u32) -> Result<Vec<u8>> {
        let cap = if packet_id == self.req.block_count - 1 {
            self.req.final_block_bytes as usize
        } else {
            self.req.block_bytes as usize
        };
        let mut buf = vec![0u8; cap];
        let written = self.emit_packet_into(packet_id, &mut buf)?;
        buf.truncate(written);
        Ok(buf)
    }

    /// Emit any systematic or repair packet directly into `out`, returning bytes written.
    pub fn emit_packet_into(&self, packet_id: u32, out: &mut [u8]) -> Result<usize> {
        emit_packet_raw(self.raw.as_ptr(), packet_id, out)
    }

    /// Emit a single repair packet (`repair_id >= K`) into a new `Vec<u8>`.
    pub fn emit_repair(&self, repair_id: u32) -> Result<Vec<u8>> {
        let mut buf = vec![0u8; self.req.block_bytes as usize];
        let written = self.emit_repair_into(repair_id, &mut buf)?;
        buf.truncate(written);
        Ok(buf)
    }

    /// Emit a single repair packet (`repair_id >= K`) directly into `out`, returning bytes written.
    pub fn emit_repair_into(&self, repair_id: u32, out: &mut [u8]) -> Result<usize> {
        emit_repair_raw(self.raw.as_ptr(), repair_id, out)
    }

    fn check_dst(&self, count: u32, len: usize, stride: usize) -> Result<()> {
        let block = self.req.block_bytes as usize;
        let step = if stride == 0 { block } else { stride };
        if step < block {
            return Err(Error::InvalidSize);
        }
        let need = step.checked_mul(count as usize).ok_or(Error::InvalidSize)?;
        if len < need {
            return Err(Error::BufferTooSmall);
        }
        Ok(())
    }

    /// Write consecutive repairs. A zero stride packs blocks.
    pub fn emit_range_into(
        &self,
        first: u32,
        count: u32,
        dst: &mut [u8],
        stride: usize,
    ) -> Result<()> {
        self.check_dst(count, dst.len(), stride)?;
        // SAFETY: The checked span is writable and disjoint from the encoder.
        Error::from_raw(unsafe {
            sys::wirehair_v3_encoder_emit_range(
                self.raw.as_ptr(),
                first,
                count,
                dst.as_mut_ptr().cast(),
                stride,
            )
        })
    }
    /// Write selected IDs in order, without constructing a pointer table.
    pub fn emit_repairs_into(&self, ids: &[u32], dst: &mut [u8], stride: usize) -> Result<()> {
        let count = u32::try_from(ids.len()).map_err(|_| Error::InvalidSize)?;
        self.check_dst(count, dst.len(), stride)?;
        // SAFETY: Both slices are live, disjoint and large enough for count.
        Error::from_raw(unsafe {
            sys::wirehair_v3_encoder_emit_repairs(
                self.raw.as_ptr(),
                ids.as_ptr(),
                count,
                dst.as_mut_ptr().cast(),
                stride,
            )
        })
    }
}

/// Padded output size, or zero if the requested geometry is invalid.
pub fn external_output_bytes(message_bytes: u64, block_bytes: u32) -> u64 {
    unsafe { sys::wirehair_v3_external_output_bytes(message_bytes, block_bytes) }
}

/// Safe RAII guard for a zero-copy receive slot reserved from [`Decoder::reserve_slot`].
///
/// Holding `&mut Decoder` enforces Wirehair V3's quiescence contract at compile time:
/// `try_decode`, `recover`, and `recover_block` cannot be called while the slot buffer is
/// being filled. If dropped without calling [`ReservedSlot::commit`], the slot is
/// automatically released back to the decoder pool.
pub struct ReservedSlot<'a> {
    decoder: &'a mut Decoder,
    slot: u32,
    buf: NonNull<u8>,
    capacity: usize,
    committed: bool,
}

impl fmt::Debug for ReservedSlot<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ReservedSlot")
            .field("slot", &self.slot)
            .field("capacity", &self.capacity)
            .field("committed", &self.committed)
            .finish()
    }
}

impl ReservedSlot<'_> {
    /// Numeric pool slot index assigned by `wirehair_v3_decoder_reserve_slot`.
    pub fn slot_id(&self) -> u32 {
        self.slot
    }

    /// Writable slice (`block_bytes` long) into the decoder's zero-copy receive slot.
    pub fn payload_mut(&mut self) -> &mut [u8] {
        // SAFETY: `buf` is uniquely reserved inside `self.decoder` for `self.capacity` bytes
        // and `&mut self` prevents aliasing.
        unsafe { slice::from_raw_parts_mut(self.buf.as_ptr(), self.capacity) }
    }

    /// Commit the bytes written into [`ReservedSlot::payload_mut`] as `packet_id`.
    ///
    /// Note: `commit_slot` only triggers L0 fast-path completion when all `K` systematic blocks
    /// have arrived; call [`Decoder::try_decode`] after committing repair packets once at least
    /// `K` packets have been received.
    pub fn commit(mut self, packet_id: u32, data_bytes: usize) -> Result<DecodeStatus> {
        if data_bytes == 0 || data_bytes > self.capacity {
            return Err(Error::InvalidSize);
        }
        let len_u32 = u32::try_from(data_bytes).map_err(|_| Error::InvalidSize)?;
        self.committed = true;
        // SAFETY: self.decoder.raw is valid and self.slot is currently reserved.
        let rc = unsafe {
            sys::wirehair_v3_decoder_commit_slot(
                self.decoder.raw.as_ptr(),
                self.slot,
                packet_id,
                len_u32,
            )
        };
        match rc {
            sys::WirehairV3_Success => Ok(DecodeStatus::Decoded),
            sys::WirehairV3_NeedMore => Ok(DecodeStatus::NeedMore),
            other => Err(Error::from_raw(other).unwrap_err()),
        }
    }

    /// Release the reservation without ingesting a packet.
    pub fn abort(mut self) -> Result<()> {
        self.committed = true;
        Error::from_raw(unsafe {
            sys::wirehair_v3_decoder_abort_slot(self.decoder.raw.as_ptr(), self.slot)
        })
    }
}
impl Drop for ReservedSlot<'_> {
    fn drop(&mut self) {
        if !self.committed {
            unsafe {
                sys::wirehair_v3_decoder_abort_slot(self.decoder.raw.as_ptr(), self.slot);
            }
        }
    }
}
/// Safe, arena-backed Wirehair V3 decoder.
///
/// `Decoder` is `Send` (can be moved between threads) and `!Sync` (packet ingestion mutates
/// internal receive state).
pub struct Decoder {
    raw: NonNull<sys::WirehairV3Decoder>,
    desc: Descriptor,
    req: Requirements,
    // Drop order: `_arena` drops before `external_output` and `_pool` so the C header never
    // outlives its external output buffer or executor pool.
    _arena: AlignedArena,
    external_output: Option<Vec<u8>>,
    _pool: Option<Arc<ThreadPool>>,
    _not_sync: PhantomData<Cell<()>>,
}

// SAFETY: Decoder owns its arena, optional external output buffer, and pool exclusively.
unsafe impl Send for Decoder {}

impl fmt::Debug for Decoder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Decoder")
            .field("desc", &self.desc)
            .field("req", &self.req)
            .field("has_external_output", &self.external_output.is_some())
            .finish()
    }
}

impl Decoder {
    /// Query the arena size and geometry requirements for a decoder configuration.
    pub fn requirements(desc: Descriptor, options: DecoderOptions) -> Result<Requirements> {
        let raw_opts = build_raw_decoder_options(options, None, std::ptr::null_mut(), 0)?;
        let mut raw_req = sys::WirehairV3Requirements::default();
        // SAFETY: Valid pointers for requirements query.
        let rc = unsafe {
            sys::wirehair_v3_decoder_requirements(desc.as_raw(), &raw_opts, &mut raw_req)
        };
        Error::from_raw(rc)?;
        Requirements::from_raw(raw_req)
    }

    /// Create a Wirehair V3 decoder for `desc`.
    pub fn new(desc: Descriptor, options: DecoderOptions) -> Result<Self> {
        let max_memory_bytes = options.max_memory_bytes;
        let use_external = options.use_external_output;
        let pool = ThreadPool::bind(options.workers, options.pool.as_ref())?;

        let ext_total = if use_external {
            (desc.block_count() as usize)
                .checked_mul(desc.block_bytes() as usize)
                .ok_or(Error::InvalidSize)?
        } else {
            0
        };

        let mut raw_opts = build_raw_decoder_options(options, pool.as_ref(), std::ptr::null_mut(), 0)?;
        let mut raw_req = sys::WirehairV3Requirements::default();
        // SAFETY: Valid pointers for requirements query.
        let rc = unsafe {
            sys::wirehair_v3_decoder_requirements(desc.as_raw(), &raw_opts, &mut raw_req)
        };
        Error::from_raw(rc)?;
        let req = Requirements::from_raw(raw_req)?;

        let arena_bytes = usize::try_from(req.arena_bytes).map_err(|_| Error::InvalidSize)?;
        let total_mem = arena_bytes
            .checked_add(ext_total)
            .ok_or(Error::InvalidSize)?;
        if total_mem > max_memory_bytes {
            return Err(Error::InvalidSize);
        }

        let mut external_output = if use_external {
            Some(alloc_uninit_bytes(ext_total, isize::MAX as usize)?)
        } else {
            None
        };
        if let Some(v) = external_output.as_mut() {
            raw_opts.external_output_buf = v.as_mut_ptr().cast::<c_void>();
            raw_opts.external_output_bytes = ext_total as u64;
        }

        let mut arena = AlignedArena::new(arena_bytes, req.arena_alignment as usize)?;

        let mut raw_dec: *mut sys::WirehairV3Decoder = std::ptr::null_mut();
        // SAFETY: `arena` is 64B-aligned and sized to `req.arena_bytes`; `external_output` (if any)
        // stays pinned at its heap allocation without resizing until `Decoder` is dropped or consumed.
        let rc = unsafe {
            sys::wirehair_v3_decoder_init(
                desc.as_raw(),
                &raw_opts,
                arena.as_mut_ptr(),
                arena.len(),
                &mut raw_dec,
            )
        };
        Error::from_raw(rc)?;
        let raw = NonNull::new(raw_dec).ok_or(Error::InvalidInput)?;

        Ok(Self {
            raw,
            desc,
            req,
            _arena: arena,
            external_output,
            _pool: pool,
            _not_sync: PhantomData,
        })
    }

    /// Descriptor associated with this decoder.
    pub fn descriptor(&self) -> Descriptor {
        self.desc
    }

    /// Arena and geometry requirements for this decoder.
    pub fn info(&self) -> Requirements {
        self.req
    }

    /// Ingest a received packet (systematic or repair) and attempt decoding once ready.
    pub fn push_packet(&mut self, packet_id: u32, data: &[u8]) -> Result<DecodeStatus> {
        let len_u32 = u32::try_from(data.len()).map_err(|_| Error::InvalidSize)?;
        // SAFETY: self.raw is valid; data is valid for len_u32 bytes.
        let rc = unsafe {
            sys::wirehair_v3_decoder_push_packet(
                self.raw.as_ptr(),
                packet_id,
                data.as_ptr().cast::<c_void>(),
                len_u32,
            )
        };
        match rc {
            sys::WirehairV3_Success => Ok(DecodeStatus::Decoded),
            sys::WirehairV3_NeedMore => Ok(DecodeStatus::NeedMore),
            other => Err(Error::from_raw(other).unwrap_err()),
        }
    }

    /// Reserve a zero-copy receive slot for direct packet ingestion (e.g. from a socket).
    pub fn reserve_slot(&mut self) -> Result<ReservedSlot<'_>> {
        let mut slot = 0u32;
        let mut payload_buf: *mut c_void = std::ptr::null_mut();
        let mut cap = 0u32;
        // SAFETY: self.raw is valid and out-pointers are disjoint stack locals.
        let rc = unsafe {
            sys::wirehair_v3_decoder_reserve_slot(
                self.raw.as_ptr(),
                &mut slot,
                &mut payload_buf,
                &mut cap,
            )
        };
        Error::from_raw(rc)?;
        let buf = NonNull::new(payload_buf.cast::<u8>()).ok_or(Error::InvalidInput)?;
        Ok(ReservedSlot {
            decoder: self,
            slot,
            buf,
            capacity: cap as usize,
            committed: false,
        })
    }

    /// Attempt to solve and reconstruct the message from all committed slots.
    pub fn try_decode(&mut self) -> Result<DecodeStatus> {
        // SAFETY: self.raw is valid; no ReservedSlot<'_> can exist concurrently due to `&mut self`.
        let rc = unsafe { sys::wirehair_v3_decoder_try_decode(self.raw.as_ptr()) };
        match rc {
            sys::WirehairV3_Success => Ok(DecodeStatus::Decoded),
            sys::WirehairV3_NeedMore => Ok(DecodeStatus::NeedMore),
            other => Err(Error::from_raw(other).unwrap_err()),
        }
    }

    /// Borrow the exact decoded message until the next mutable decoder operation.
    pub fn message_view(&self) -> Result<&[u8]> {
        let mut ptr = std::ptr::null();
        let mut n = 0;
        // SAFETY: The decoder owns both its arena and any external backing.
        // A shared borrow prevents mutation or destruction for the view lifetime.
        unsafe {
            Error::from_raw(sys::wirehair_v3_decoder_message_view(
                self.raw.as_ptr(),
                &mut ptr,
                &mut n,
            ))?;
            Ok(std::slice::from_raw_parts(
                ptr.cast(),
                usize::try_from(n).map_err(|_| Error::InvalidSize)?,
            ))
        }
    }

    /// Copy the exact decoded message.
    pub fn recover(&self) -> Result<Vec<u8>> {
        let len = usize::try_from(self.desc.message_bytes()).map_err(|_| Error::InvalidSize)?;
        let mut out = alloc_uninit_bytes(len, isize::MAX as usize)?;
        let mut written = 0u64;
        // SAFETY: `self.raw` is valid and `out` has reserved capacity `len`.
        let rc = unsafe {
            sys::wirehair_v3_decoder_recover(
                self.raw.as_ptr(),
                out.as_mut_ptr().cast::<c_void>(),
                len as u64,
                &mut written,
            )
        };
        Error::from_raw(rc)?;
        let written = usize::try_from(written).map_err(|_| Error::InvalidSize)?;
        if written > out.capacity() {
            return Err(Error::InvalidSize);
        }
        // SAFETY: `wirehair_v3_decoder_recover` initialized `0..written`.
        unsafe { out.set_len(written) };
        Ok(out)
    }

    /// Copy the reconstructed message directly into `out`, returning bytes written.
    pub fn recover_into(&self, out: &mut [u8]) -> Result<usize> {
        let mut written = 0u64;
        // SAFETY: self.raw is valid and out is disjoint writable memory.
        let rc = unsafe {
            sys::wirehair_v3_decoder_recover(
                self.raw.as_ptr(),
                out.as_mut_ptr().cast::<c_void>(),
                out.len() as u64,
                &mut written,
            )
        };
        Error::from_raw(rc)?;
        usize::try_from(written).map_err(|_| Error::InvalidSize)
    }

    /// Copy out a single reconstructed source block (`0 <= block_id < K`).
    pub fn recover_block(&self, block_id: u32) -> Result<Vec<u8>> {
        let cap = if block_id == self.req.block_count - 1 {
            self.req.final_block_bytes as usize
        } else {
            self.req.block_bytes as usize
        };
        let mut out = alloc_uninit_bytes(cap, isize::MAX as usize)?;
        let cap_u32 = u32::try_from(cap).unwrap_or(u32::MAX);
        let mut written = 0u32;
        // SAFETY: `self.raw` is valid and `out` has reserved capacity `cap`.
        let rc = unsafe {
            sys::wirehair_v3_decoder_recover_block(
                self.raw.as_ptr(),
                block_id,
                out.as_mut_ptr().cast::<c_void>(),
                cap_u32,
                &mut written,
            )
        };
        Error::from_raw(rc)?;
        let written = written as usize;
        if written > out.capacity() {
            return Err(Error::InvalidSize);
        }
        // SAFETY: `wirehair_v3_decoder_recover_block` initialized `0..written`.
        unsafe { out.set_len(written) };
        Ok(out)
    }

    /// Copy a single reconstructed source block (`0 <= block_id < K`) into `out`.
    pub fn recover_block_into(&self, block_id: u32, out: &mut [u8]) -> Result<usize> {
        let cap = u32::try_from(out.len()).unwrap_or(u32::MAX);
        let mut written = 0u32;
        // SAFETY: self.raw is valid and out is disjoint writable memory.
        let rc = unsafe {
            sys::wirehair_v3_decoder_recover_block(
                self.raw.as_ptr(),
                block_id,
                out.as_mut_ptr().cast::<c_void>(),
                cap,
                &mut written,
            )
        };
        Error::from_raw(rc)?;
        Ok(written as usize)
    }

    /// Consume a decoder configured with `use_external_output = true` and return the decoded
    /// message buffer with zero extra copy.
    ///
    /// Returns [`Error::InvalidInput`] if external output staging was not enabled, or
    /// [`Error::NotReady`] if decoding has not finished.
    pub fn into_external_output(mut self) -> Result<Vec<u8>> {
        let ext = self.external_output.as_mut().ok_or(Error::InvalidInput)?;
        let ext_cap = ext.capacity();
        let mut bytes_out = 0u64;
        // SAFETY: Passing the decoder's own `external_output_buf` verifies `decoded_ready` and
        // `reserved_sys_count == 0` with zero memcpy in C (`message_out == dec->output_blocks`).
        let rc = unsafe {
            sys::wirehair_v3_decoder_recover(
                self.raw.as_ptr(),
                ext.as_mut_ptr().cast::<c_void>(),
                ext_cap as u64,
                &mut bytes_out,
            )
        };
        Error::from_raw(rc)?;
        let len = usize::try_from(bytes_out).map_err(|_| Error::InvalidSize)?;
        let mut vec = self.external_output.take().ok_or(Error::InvalidInput)?;
        if len > vec.capacity() {
            return Err(Error::InvalidSize);
        }
        // SAFETY: `wirehair_v3_decoder_recover` succeeded, confirming `0..len` is initialized.
        unsafe { vec.set_len(len) };
        Ok(vec)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn make_payload(len: usize, salt: u64) -> Vec<u8> {
        let mut out = vec![0u8; len];
        let mut x = salt ^ 0x9E37_79B9_7F4A_7C15;
        for chunk in out.chunks_mut(8) {
            x = x.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = x;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^= z >> 31;
            let bytes = z.to_le_bytes();
            chunk.copy_from_slice(&bytes[..chunk.len()]);
        }
        out
    }

    fn roundtrip_case(
        k: u32,
        block_bytes: u32,
        final_bytes: u32,
        drop_every: u32,
        workers: u32,
        use_external: bool,
    ) {
        let msg_bytes = u64::from(k - 1) * u64::from(block_bytes) + u64::from(final_bytes);
        let msg = make_payload(
            msg_bytes as usize,
            u64::from(k) * 131 + u64::from(block_bytes),
        );
        let desc = Descriptor::new(msg_bytes, block_bytes, 1).expect("descriptor init");
        assert_eq!(desc.block_count(), k);
        assert_eq!(desc.final_block_bytes(), final_bytes);

        let enc_opts = EncoderOptions::default().with_workers(workers);
        let enc_req = Encoder::requirements(desc, enc_opts.clone()).expect("enc req");
        assert_eq!(enc_req.arena_alignment, ARENA_ALIGNMENT as u32);
        assert_eq!(
            enc_req.regime,
            if k <= 58_368 {
                Regime::Pc16
            } else {
                Regime::Pc32
            }
        );

        let enc = Encoder::new(desc, &msg, enc_opts).expect("encoder init");

        let dec_opts = DecoderOptions::default()
            .with_workers(workers)
            .with_max_extra_repairs(32)
            .with_external_output(use_external);
        let mut dec = Decoder::new(desc, dec_opts).expect("decoder init");

        let mut received = 0u32;
        let mut decoded = false;
        let mut buf = vec![0u8; block_bytes as usize];

        for id in 0..k {
            if drop_every > 0 && (id % drop_every == 0) {
                continue;
            }
            let n = enc.emit_packet_into(id, &mut buf).expect("emit sys");
            let st = dec.push_packet(id, &buf[..n]).expect("push sys");
            received += 1;
            if st == DecodeStatus::Decoded {
                decoded = true;
                break;
            }
        }

        let mut repair_id = k;
        while !decoded {
            let n = enc
                .emit_repair_into(repair_id, &mut buf)
                .expect("emit repair");
            assert_eq!(n, block_bytes as usize);
            let st = dec.push_packet(repair_id, &buf[..n]).expect("push repair");
            received += 1;
            repair_id += 1;
            if st == DecodeStatus::Decoded {
                decoded = true;
            }
            assert!(
                received <= k + 16,
                "K={k} S={block_bytes} took too many packets ({received})"
            );
        }

        // Spot-check single-block recovery before full recovery.
        for &bid in &[0u32, k / 2, k - 1] {
            let blk = dec.recover_block(bid).expect("recover_block");
            let off = (bid as usize) * (block_bytes as usize);
            let expected_len = if bid + 1 == k {
                final_bytes as usize
            } else {
                block_bytes as usize
            };
            assert_eq!(blk.as_slice(), &msg[off..off + expected_len]);
        }

        let recovered = if use_external {
            dec.into_external_output().expect("into_external_output")
        } else {
            dec.recover().expect("recover")
        };
        assert_eq!(recovered, msg);
    }

    #[test]
    fn diagnostics_and_descriptor_roundtrip() {
        assert_eq!(result_string(sys::WirehairV3_Success), "WirehairV3_Success");
        assert_eq!(Error::NeedMore.as_str(), "WirehairV3_NeedMore");
        assert_eq!(format!("{}", Error::PoolFull), "WirehairV3_PoolFull");

        let auto_isa = active_isa_name(IsaOverride::Auto).expect("auto ISA");
        assert!(!auto_isa.is_empty());
        assert_eq!(active_isa_name(IsaOverride::Scalar), Some("Scalar"));

        let desc = Descriptor::new(123_456, 1408, 42).expect("descriptor init");
        let wire = desc.serialize().expect("serialize");
        assert_eq!(&wire[0..4], b"WHV3");
        let parsed = Descriptor::validate(&wire).expect("validate");
        assert_eq!(parsed, desc);
        assert_eq!(parsed.encoding_version(), sys::WIREHAIR_V3_ENCODING_VERSION);
        assert_eq!(parsed.profile_id(), PROFILE_DEFAULT);
        assert_eq!(parsed.seed(), 42);

        // Corrupt magic and short buffer errors.
        let mut bad = wire;
        bad[0] = b'X';
        assert_eq!(Descriptor::validate(&bad), Err(Error::InvalidInput));
        assert_eq!(Descriptor::validate(&wire[..16]), Err(Error::InvalidSize));
    }

    #[test]
    fn roundtrip_small_and_odd_sizes_1t() {
        roundtrip_case(2, 7, 7, 2, 1, false);
        roundtrip_case(3, 13, 5, 3, 1, false);
        roundtrip_case(7, 37, 11, 2, 1, true);
        roundtrip_case(64, 1408, 777, 5, 1, false);
        roundtrip_case(512, 1024, 333, 4, 1, true);
        roundtrip_case(4096, 1408, 999, 10, 1, false);
    }

    #[test]
    fn roundtrip_large_pc32_and_max_k_262144() {
        // Pc32 boundary & max K = 262,144 (1T and MT).
        roundtrip_case(65_536, 16, 11, 100, 1, true);
        roundtrip_case(262_144, 16, 13, 250, 1, true);
        roundtrip_case(262_144, 16, 13, 250, 4, true);
    }

    #[test]
    fn roundtrip_multithreaded_encoder_and_decoder() {
        roundtrip_case(2048, 2048, 1234, 4, 4, false);
        roundtrip_case(4096, 4096, 2049, 5, 4, true);
    }

    #[test]
    fn binding_edges() {
        let bad = Descriptor::new(1024, 64, 1241082).unwrap();
        assert_eq!(
            Encoder::new(bad, &[0; 1024], EncoderOptions::default()).unwrap_err(),
            Error::BadSeed
        );
        assert_eq!(
            EncoderPlan::new(16, 1241082, PlanOptions::default()).unwrap_err(),
            Error::BadSeed
        );
        let desc = Descriptor::new(1024, 64, 3).unwrap();
        let mut dec = Decoder::new(desc, DecoderOptions::default()).unwrap();
        assert_eq!(dec.push_packet(0, &[]), Err(Error::InvalidSize));
        for n in [0, 63, 65] {
            assert_eq!(
                dec.reserve_slot().unwrap().commit(0, n),
                Err(Error::InvalidSize)
            );
        }
        let enc = Encoder::new(desc, &[0; 1024], EncoderOptions::default()).unwrap();
        assert_eq!(enc.emit_packet_into(0, &mut []), Err(Error::BufferTooSmall));
        assert_eq!(
            enc.emit_range_into(16, 2, &mut [], usize::MAX),
            Err(Error::InvalidSize)
        );
    }

    #[test]
    fn bound_pool_strides_and_view() {
        let pool = ThreadPool::new(4).unwrap();
        let src = make_payload(16 * 64 - 3, 3);
        let d = Descriptor::new(src.len() as u64, 64, 3).unwrap();
        let enc = Encoder::new(d, &src, EncoderOptions::default().with_pool(pool.clone())).unwrap();
        let mut dec = Decoder::new(
            d,
            DecoderOptions::default()
                .with_pool(pool)
                .with_external_output(true),
        )
        .unwrap();
        assert_eq!(external_output_bytes(src.len() as u64, 64), 1024);
        let mut x = [0; 204];
        let mut y = [0; 204];
        enc.emit_range_into(16, 3, &mut x, 68).unwrap();
        enc.emit_repairs_into(&[16, 17, 18], &mut y, 68).unwrap();
        assert_eq!(x, y);
        assert_eq!(dec.message_view(), Err(Error::NotReady));
        dec.reserve_slot().unwrap().abort().unwrap();
        for i in 0..16 {
            dec.push_packet(i, &enc.emit_packet(i).unwrap()).unwrap();
        }
        assert_eq!(dec.message_view().unwrap(), src);
    }

    #[test]
    fn zero_copy_reserve_commit_slot_and_auto_release() {
        let k = 32u32;
        let block_bytes = 256u32;
        let final_bytes = 100u32;
        let msg_bytes = u64::from(k - 1) * u64::from(block_bytes) + u64::from(final_bytes);
        let msg = make_payload(msg_bytes as usize, 4242);
        let desc = Descriptor::new(msg_bytes, block_bytes, 3).expect("desc");

        let enc = Encoder::new(desc, &msg, EncoderOptions::default()).expect("enc");
        let mut dec =
            Decoder::new(desc, DecoderOptions::default().with_max_extra_repairs(8)).expect("dec");

        // Verify dropping an uncommitted slot releases it back to the pool without leaking.
        for _ in 0..24 {
            let slot = dec.reserve_slot().expect("reserve");
            assert_eq!(slot.capacity, block_bytes as usize);
            drop(slot);
        }

        // Recover via zero-copy reserve_slot -> fill -> commit -> try_decode (dropping 6 sys blocks).
        let mut pid = 6u32;
        loop {
            let mut slot = dec.reserve_slot().expect("reserve_slot");
            let n = enc.emit_packet_into(pid, slot.payload_mut()).expect("emit");
            let st = slot.commit(pid, n).expect("commit");
            if st == DecodeStatus::Decoded {
                break;
            }
            if dec.try_decode().expect("try_decode") == DecodeStatus::Decoded {
                break;
            }
            pid += 1;
        }

        assert_eq!(dec.recover().expect("recover"), msg);
    }

    #[test]
    fn concurrent_emit_sync_safety_and_isa_parity() {
        let k = 128u32;
        let block_bytes = 1024u32;
        let msg = make_payload((k * block_bytes) as usize, 7777);
        let desc = Descriptor::new(msg.len() as u64, block_bytes, 5).expect("desc");

        let enc_scalar = Encoder::new(
            desc,
            &msg,
            EncoderOptions::default().with_isa_override(IsaOverride::Scalar),
        )
        .expect("scalar enc");
        let enc_mt = Arc::new(
            Encoder::new(desc, &msg, EncoderOptions::default().with_workers(4)).expect("mt enc"),
        );

        let expected: Vec<Vec<u8>> = (k..k + 16)
            .map(|id| enc_scalar.emit_repair(id).expect("scalar repair"))
            .collect();

        // Exercise concurrent `&Encoder` batch emission across 4 caller threads sharing the MT pool.
        let mut joins = Vec::new();
        for t in 0..4u32 {
            let enc = Arc::clone(&enc_mt);
            let exp = expected.clone();
            joins.push(thread::spawn(move || {
                let ids: Vec<u32> = (k..k + 16).collect();
                let mut flat = vec![0u8; 16 * block_bytes as usize];
                enc.emit_repairs_into(&ids, &mut flat, 0).expect("mt batch");
                for (i, expected_pkt) in exp.iter().enumerate() {
                    let off = i * block_bytes as usize;
                    assert_eq!(
                        &flat[off..off + block_bytes as usize],
                        expected_pkt.as_slice()
                    );
                }
                let single = enc.emit_packet(t).expect("concurrent sys emit");
                assert_eq!(single.len(), block_bytes as usize);
            }));
        }
        for j in joins {
            j.join().expect("thread join");
        }
    }

    #[test]
    fn error_paths_and_edge_cases() {
        // Invalid descriptor sizes.
        assert_eq!(Descriptor::new(10, 6, 1), Err(Error::InvalidSize));
        assert_eq!(Descriptor::new(10, 10, 1), Err(Error::InvalidSize)); // K = 1 < MIN_BLOCKS

        let desc = Descriptor::new(1024, 128, 1).expect("desc");
        let msg = make_payload(1024, 1);
        let enc = Encoder::new(desc, &msg, EncoderOptions::default()).expect("enc");
        let mut dec = Decoder::new(desc, DecoderOptions::default()).expect("dec");

        // Recover before decode -> NotReady.
        assert_eq!(dec.recover(), Err(Error::NotReady));
        assert_eq!(dec.recover_block(0), Err(Error::NotReady));
        assert_eq!(dec.recover_block(99), Err(Error::InvalidInput));

        // Wrong buffer sizes -> BufferTooSmall / InvalidSize.
        let mut tiny = [0u8; 8];
        assert_eq!(
            enc.emit_packet_into(0, &mut tiny),
            Err(Error::BufferTooSmall)
        );
        assert_eq!(
            enc.emit_repair_into(0, &mut [0u8; 128]),
            Err(Error::InvalidInput)
        );

        // Conflicting duplicate packet -> DuplicateConflict.
        let mut p0 = enc.emit_packet(0).expect("p0");
        assert_eq!(
            dec.push_packet(0, &p0).expect("push 0"),
            DecodeStatus::NeedMore
        );
        p0[0] ^= 0xFF;
        assert_eq!(dec.push_packet(0, &p0), Err(Error::DuplicateConflict));

        // High u32::MAX repair ID must never overflow in debug builds.
        let p_max = enc.emit_packet(u32::MAX).expect("emit_packet(u32::MAX)");
        let r_max = enc.emit_repair(u32::MAX).expect("emit_repair(u32::MAX)");
        assert_eq!(p_max, r_max);
        assert_eq!(dec.recover_block(u32::MAX), Err(Error::InvalidInput));

        // Too many workers -> InvalidInput.
        assert_eq!(
            Encoder::new(desc, &msg, EncoderOptions::default().with_workers(64)).unwrap_err(),
            Error::InvalidInput
        );
    }

    #[test]
    fn encoder_plan_direct_w_cross_mtu_and_snapshot() {
        for &k in &[2u32, 16, 32, 64] {
            let seed = 0x4242 ^ k;
            let plan = Arc::new(EncoderPlan::new(k, seed, PlanOptions::default()).expect("plan"));
            assert_eq!(plan.info().profile_id, PROFILE_DEFAULT);
            assert_eq!(plan.info().block_count, k);

            for &s in &[31u32, 1216u32] {
                let msg_len = (k as usize) * (s as usize) - 3;
                let msg = make_payload(msg_len, (k as u64) * 1000 + s as u64);
                let desc = Descriptor::new(msg_len as u64, s, seed).expect("desc");

                let ref_enc = Encoder::new(desc, &msg, EncoderOptions::default()).expect("ref");
                let owned_enc =
                    Encoder::with_plan(Arc::clone(&plan), desc, &msg, EncoderOptions::default())
                        .expect("owned with_plan");

                for pid in [0u32, k - 1, k, k + 1, k + 77] {
                    let p_ref = ref_enc.emit_packet(pid).expect("ref pkt");
                    let p_own = owned_enc.emit_packet(pid).expect("own pkt");

                    assert_eq!(p_own, p_ref);
                }

                let snapshot = {
                    let mut tmp = msg.clone();
                    let det = Encoder::with_plan(
                        Arc::clone(&plan),
                        desc,
                        &tmp,
                        EncoderOptions::default(),
                    )
                    .expect("arc bor");

                    tmp.fill(0xFF);
                    det
                };
                assert_eq!(
                    snapshot.emit_repair(k).expect("det rep"),
                    ref_enc.emit_repair(k).unwrap()
                );

                let mut dec = Decoder::new(desc, DecoderOptions::default()).expect("dec");
                for i in 0..k {
                    let st = dec
                        .push_packet(k + i, &owned_enc.emit_repair(k + i).unwrap())
                        .expect("push");
                    if i + 1 == k {
                        assert_eq!(st, DecodeStatus::Decoded);
                    }
                }
                assert_eq!(dec.recover().expect("recover"), msg);
            }
        }
    }

    #[test]
    fn hardening_regime_cutover_shuffled_1025_batch_and_snapshot() {
        // P1-08: out-of-range discriminants must not cross C++ enum FFI.
        assert_eq!(result_string(-1), "WirehairV3_Unknown");
        assert_eq!(result_string(9999), "WirehairV3_Unknown");
        assert_eq!(Error::Unknown(-1).as_str(), "WirehairV3_Unknown");

        // P0-09: exact Pc16 <= 58,368 -> Pc32 >= 58,369 regime cutover across plan/enc/dec (E=16 & E=1024).
        for &(k, want) in &[
            (58_368u32, Regime::Pc16),
            (58_369u32, Regime::Pc32),
            (60_000u32, Regime::Pc32),
            (60_001u32, Regime::Pc32),
        ] {
            let desc = Descriptor::new((k as u64) * 64, 64, 1).expect("desc");
            let pr = EncoderPlan::requirements(k, 1, PlanOptions::default()).expect("plan req");
            let er = Encoder::requirements(desc, EncoderOptions::default()).expect("enc req");
            let dr16 =
                Decoder::requirements(desc, DecoderOptions::default().with_max_extra_repairs(16))
                    .expect("dec16");
            let dr1024 =
                Decoder::requirements(desc, DecoderOptions::default().with_max_extra_repairs(1024))
                    .expect("dec1024");
            assert_eq!(pr.regime, want, "plan regime K={k}");
            assert_eq!(er.regime, want, "enc regime K={k}");
            assert_eq!(dr16.regime, want, "dec(E=16) regime K={k}");
            assert_eq!(dr1024.regime, want, "dec(E=1024) regime K={k}");
        }

        // P0-02: large prefix_repair_cache requirements query (1 << 28, workers=16) succeeds without overflow.
        let big_req = EncoderPlan::requirements(
            16,
            0,
            PlanOptions::default()
                .with_workers(16)
                .with_prefix_repair_cache(1u32 << 28),
        )
        .expect("large prefix requirements");
        assert!(big_req.arena_bytes > (1u64 << 31));

        // P1-06: valid disjoint shuffled > 1,024-slice batch must succeed and match emit_repair!
        let k = 16u32;
        let s = 64usize;
        let msg = make_payload((k as usize) * s, 0xCAFE);
        let desc = Descriptor::new(msg.len() as u64, s as u32, 0).expect("desc");
        let enc = Encoder::new(desc, &msg, EncoderOptions::default()).expect("enc");
        let count = 1025usize;
        let mut ids: Vec<u32> = (0..count as u32).map(|i| k + i).collect();
        let mut backing = vec![0u8; count * s];

        ids.swap(0, 500);
        ids.swap(1, 1024);
        ids.swap(257, 777);
        enc.emit_repairs_into(&ids, &mut backing, 0)
            .expect("shuffled 1025 batch");
        for (i, &rid) in ids.iter().enumerate() {
            assert_eq!(
                &backing[i * s..(i + 1) * s],
                enc.emit_repair(rid).unwrap().as_slice()
            );
        }

        let plan = Arc::new(
            EncoderPlan::new(
                16,
                0,
                PlanOptions::default().with_isa_override(IsaOverride::Scalar),
            )
            .expect("scalar plan"),
        );
        let msg_1b = make_payload(15 * 63 + 1, 0x1234);
        let desc_1b = Descriptor::new(msg_1b.len() as u64, 63, 0).expect("desc 1b");
        assert_eq!(desc_1b.final_block_bytes(), 1);

        let det_cross = {
            let mut tmp = msg_1b.clone();
            let det = Encoder::with_plan(
                Arc::clone(&plan),
                desc_1b,
                &tmp,
                EncoderOptions::default().with_isa_override(IsaOverride::Auto),
            )
            .expect("bor arc");

            tmp.fill(0xAA);
            det
        };
        let ref_auto = Encoder::new(desc_1b, &msg_1b, EncoderOptions::default()).expect("ref auto");
        for pid in [0u32, 15, 16, 17, 99] {
            assert_eq!(
                det_cross.emit_packet(pid).unwrap(),
                ref_auto.emit_packet(pid).unwrap()
            );
        }
    }

    #[test]
    fn plan_options_workers_and_raw_option_bounds() {
        let opts = PlanOptions::default().with_workers(4);
        assert_eq!(opts.workers, 4);
        let plan = EncoderPlan::new(48, 7, opts).expect("4-thread plan init");
        assert_eq!(plan.info().block_count, 48);

        let zero_opts = PlanOptions::default().with_workers(0);
        assert_eq!(zero_opts.workers, 0);
        assert!(EncoderPlan::new(48, 7, zero_opts).is_ok());

        let max_ok = PlanOptions::default().with_workers(MAX_WORKERS);
        assert_eq!(max_ok.workers, MAX_WORKERS);
        assert!(EncoderPlan::requirements(48, 7, max_ok).is_ok());

        let bad_opts = PlanOptions::default().with_workers(MAX_WORKERS + 1);
        assert_eq!(bad_opts.workers, MAX_WORKERS + 1);
        assert_eq!(
            EncoderPlan::requirements(48, 7, bad_opts.clone()).unwrap_err(),
            Error::InvalidInput
        );
        assert_eq!(
            EncoderPlan::new(48, 7, bad_opts).unwrap_err(),
            Error::InvalidInput
        );

        let desc = Descriptor::new(48 * 64, 64, 7).expect("desc");
        let mut raw_req = sys::WirehairV3Requirements::default();
        let bad_eopts = sys::WirehairV3EncoderOptions {
            strip_resident: 2,
            ..Default::default()
        };
        assert_eq!(
            unsafe { sys::wirehair_v3_encoder_requirements(desc.as_raw(), &bad_eopts, &mut raw_req) },
            sys::WirehairV3_InvalidInput
        );
        let bad_dopts = sys::WirehairV3DecoderOptions {
            use_external_output: 2,
            ..Default::default()
        };
        assert_eq!(
            unsafe { sys::wirehair_v3_decoder_requirements(desc.as_raw(), &bad_dopts, &mut raw_req) },
            sys::WirehairV3_InvalidInput
        );
        let ok_dopts = sys::WirehairV3DecoderOptions {
            plan: plan.as_raw(),
            ..Default::default()
        };
        assert_eq!(
            unsafe { sys::wirehair_v3_decoder_requirements(desc.as_raw(), &ok_dopts, &mut raw_req) },
            sys::WirehairV3_Success
        );
    }

    #[test]
    fn external_output_alloc_guard_rejects_above_isize_max_without_panic() {
        assert_eq!(
            alloc_uninit_bytes(0x8000_0000usize, 0x7FFF_FFFFusize),
            Err(Error::InvalidSize)
        );
        assert_eq!(
            alloc_uninit_bytes(usize::MAX, isize::MAX as usize),
            Err(Error::InvalidSize)
        );
        let ok = alloc_uninit_bytes(64, 64).expect("64 bytes fits");
        assert!(ok.is_empty() && ok.capacity() >= 64);
    }

    #[test]
    fn c_header_enum_and_status_parity() {
        assert_eq!(result_string(sys::WirehairV3_UnsupportedIsa), "WirehairV3_UnsupportedIsa");
        assert_eq!(Error::UnsupportedIsa.as_str(), "WirehairV3_UnsupportedIsa");
        assert_eq!(format!("{}", Error::UnsupportedIsa), "WirehairV3_UnsupportedIsa");
        assert_eq!(result_string(-1), "WirehairV3_Unknown");
        assert_eq!(result_string(sys::WirehairV3_UnsupportedIsa + 1), "WirehairV3_Unknown");

        let all_isas = [
            (IsaOverride::Auto, "Auto", 0),
            (IsaOverride::Scalar, "Scalar", 1),
            (IsaOverride::Ssse3, "SSSE3", 2),
            (IsaOverride::Avx2, "AVX2", 3),
            (IsaOverride::Avx2Gfni, "AVX2_GFNI", 4),
            (IsaOverride::Avx512, "AVX512", 5),
            (IsaOverride::Avx512Gfni, "AVX512_GFNI", 6),
            (IsaOverride::Neon, "NEON", 7),
            (IsaOverride::NeonPmull, "NEON_PMULL", 8),
            (IsaOverride::NeonSha3, "NEON_SHA3", 9),
            (IsaOverride::WasmSimd128, "WASM_SIMD128", 10),
        ];
        for (isa, c_suffix, expected_val) in all_isas {
            assert_eq!(isa.to_raw(), expected_val, "IsaOverride::{c_suffix} value mismatch");
            let opts = PlanOptions::default().with_isa_override(isa);
            match active_isa_name(isa) {
                Some(name) => {
                    assert!(!name.is_empty());
                    assert!(EncoderPlan::requirements(32, 0, opts).is_ok());
                }
                None => {
                    assert_eq!(
                        EncoderPlan::requirements(32, 0, opts).unwrap_err(),
                        Error::UnsupportedIsa
                    );
                }
            }
        }

        let hdr_path = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("../../include/wirehair/wirehair_v3.h");
        if hdr_path.is_file() {
            let hdr = std::fs::read_to_string(&hdr_path).expect("read wirehair_v3.h");
            let mut result_cnt = 0usize;
            let mut isa_cnt = 0usize;
            for line in hdr.lines() {
                let trimmed = line.trim().trim_end_matches(',');
                if let Some((lhs, rhs)) = trimmed.split_once('=') {
                    let name = lhs.trim();
                    let val_str = rhs.trim();
                    if val_str == "0x7fffffff" {
                        continue;
                    }
                    if name.starts_with("WirehairV3_") && !name.starts_with("WirehairV3Regime_") && !name.starts_with("WirehairV3Isa_") {
                        let code: i32 = val_str.parse().expect("result int");
                        assert_eq!(result_string(code), name, "result_string({code}) vs C header");
                        result_cnt += 1;
                    } else if let Some(suffix) = name.strip_prefix("WirehairV3Isa_") {
                        let code: i32 = val_str.parse().expect("isa int");
                        let found = all_isas.iter().find(|(_, s, _)| *s == suffix).expect("missing Rust IsaOverride variant");
                        assert_eq!(found.2, code, "C header WirehairV3Isa_{suffix} value drift");
                        isa_cnt += 1;
                    }
                }
            }
            assert_eq!(result_cnt, 14, "expected 14 WirehairV3Result values (0..=13)");
            assert_eq!(isa_cnt, all_isas.len(), "WirehairV3IsaOverride count drift");
        }
    }

    #[test]
    fn r3_oversized_peer_descriptor_and_resource_exhausted() {
        // WH-BUG-06: manual Default on WirehairV3DecoderOptions initializes raw pointers to null.
        let raw_dec_opts = sys::WirehairV3DecoderOptions::default();
        assert!(raw_dec_opts.external_output_buf.is_null());
        assert!(raw_dec_opts.plan.is_null());
        assert!(raw_dec_opts.exec.exec_ctx.is_null());
        assert_eq!(raw_dec_opts.exec.max_workers, 1);

        // WH-BUG-02: valid 16 TiB wire descriptor (block_bytes = 64 MiB, K = 262,144) must return Err
        // cleanly without aborting via handle_alloc_error.
        let desc_16tib = Descriptor::new(16u64 << 40, 64 << 20, 1).expect("valid 16 TiB descriptor");
        let wire = desc_16tib.serialize().expect("serialize 16 TiB descriptor");
        let parsed = Descriptor::validate(&wire).expect("validate 16 TiB descriptor");
        assert_eq!(parsed.block_count(), 262_144);

        assert_eq!(
            Decoder::new(parsed, DecoderOptions::default()).unwrap_err(),
            Error::InvalidSize
        );
        assert_eq!(
            Decoder::new(parsed, DecoderOptions::default().with_external_output(true)).unwrap_err(),
            Error::InvalidSize
        );

        // WH-BUG-07: raising max_memory_bytes to usize::MAX exercises fallible AlignedArena::new OOM
        // returning Error::ResourceExhausted (or Error::InvalidSize on 32-bit usize overflow).
        let oom_err = Decoder::new(
            parsed,
            DecoderOptions::default().with_max_memory_bytes(usize::MAX),
        )
        .unwrap_err();
        #[cfg(target_pointer_width = "64")]
        assert_eq!(oom_err, Error::ResourceExhausted);
        #[cfg(not(target_pointer_width = "64"))]
        assert_eq!(oom_err, Error::InvalidSize);

        assert_eq!(Error::ResourceExhausted.raw_code(), -1);
        assert_eq!(Error::ResourceExhausted.as_str(), "WirehairV3_ResourceExhausted");

        let small_desc = Descriptor::new(65_536, 1024, 1).unwrap();
        assert_eq!(
            Decoder::new(small_desc, DecoderOptions::default().with_max_memory_bytes(1024)).unwrap_err(),
            Error::InvalidSize
        );
    }
}
