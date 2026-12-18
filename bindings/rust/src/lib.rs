//! Safe, idiomatic Rust bindings for **Wirehair V3 (`WIREHAIR_3.0`)**.
//!
//! Wirehair V3 is a rateless erasure-correcting block code supporting
//! `K = 2..=262,144` source blocks (`block_bytes = 7..=64 MiB`), deterministic
//! 32-byte `"WHV3"` wire descriptors, zero-copy receive slots, optional
//! external output staging, and multi-threaded strip-parallel execution (`1..=63` workers).
//!
//! # Quick Start
//! ```
//! use wirehair::{DecodeStatus, Decoder, DecoderOptions, Descriptor, Encoder, EncoderOptions};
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
//! # Ok::<(), wirehair::Error>(())
//! ```

#![deny(unsafe_op_in_unsafe_fn)]
#![deny(missing_debug_implementations)]
#![warn(missing_docs)]

use std::alloc::{alloc_zeroed, dealloc, handle_alloc_error, Layout};
use std::cell::Cell;
use std::ffi::{c_void, CStr};
use std::fmt;
use std::marker::PhantomData;
use std::ptr::NonNull;
use std::slice;
use std::sync::atomic::{AtomicU32, Ordering};
use std::sync::{Arc, Condvar, Mutex};
use std::thread::{self, JoinHandle};

pub use wirehair_sys as sys;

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
/// Standard certified V3.0 K-only profile identifier (`"WHV3K001"`).
pub const PROFILE_DEFAULT: u64 = sys::WIREHAIR_V3_PROFILE_DEFAULT;
/// Explicit R2 K-only profile constant (`0x5748_5633_4B30_3031`).
pub const PROFILE_STANDARD_2026_12_R2: u64 = sys::WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2;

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
    /// Descriptor encoding version or options ABI version is unsupported.
    UnsupportedVersion,
    /// Descriptor profile identifier is unsupported.
    UnsupportedProfile,
    /// A reserved ABI field was non-zero.
    ReservedNonzero,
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
    /// Handle is not in the required state (e.g. decoder not decoded yet, encoder detached, or reserved slot open).
    NotReady,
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
            sys::WirehairV3_ReservedNonzero => Err(Self::ReservedNonzero),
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
            Self::ReservedNonzero => sys::WirehairV3_ReservedNonzero,
            Self::BufferTooSmall => sys::WirehairV3_BufferTooSmall,
            Self::UnalignedArena => sys::WirehairV3_UnalignedArena,
            Self::PoolFull => sys::WirehairV3_PoolFull,
            Self::DuplicateConflict => sys::WirehairV3_DuplicateConflict,
            Self::BadSeed => sys::WirehairV3_BadSeed,
            Self::NotReady => sys::WirehairV3_NotReady,
            Self::Unknown(code) => code,
        }
    }

    /// Return the canonical C result string from `wirehair_v3_result_string`.
    pub fn as_str(self) -> &'static str {
        result_string(self.raw_code())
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
    if !(sys::WirehairV3_Success..=sys::WirehairV3_NotReady).contains(&code) {
        return "WirehairV3_Unknown";
    }
    // SAFETY: `code` is validated to be a defined `WirehairV3Result` enumerator (`0..=12`),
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

/// Encoder input lifetime and preparation policy (`WirehairV3SourcePolicy`).
#[derive(Debug, Copy, Clone, PartialEq, Eq, Hash)]
pub enum SourcePolicy {
    /// Borrows caller's immutable slice until detached; use with [`BorrowedEncoder`].
    BorrowedImmutable,
    /// Immediately detaches from caller's input buffer after initialization.
    OwnedCopy,
    /// Eagerly prepares strip-major intermediate blocks and detaches on init (default).
    PreparedFast,
}

impl SourcePolicy {
    fn to_raw(self) -> sys::WirehairV3SourcePolicy {
        match self {
            Self::BorrowedImmutable => sys::WirehairV3Source_BorrowedImmutable,
            Self::OwnedCopy => sys::WirehairV3Source_OwnedCopy,
            Self::PreparedFast => sys::WirehairV3Source_PreparedFast,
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
            arena_alignment: raw.arena_alignment,
            regime: Regime::from_raw(raw.regime)?,
        })
    }
}

/// Configuration options for [`Encoder`] and [`BorrowedEncoder`].
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct EncoderOptions {
    /// Source buffer policy (default: [`SourcePolicy::PreparedFast`]).
    pub source_policy: SourcePolicy,
    /// Runtime SIMD ISA override (default: [`IsaOverride::Auto`]).
    pub isa_override: IsaOverride,
    /// Worker thread count (`0` or `1` = single-threaded; `2..=63` = strip-parallel MT).
    pub workers: u32,
}

impl Default for EncoderOptions {
    fn default() -> Self {
        Self {
            source_policy: SourcePolicy::PreparedFast,
            isa_override: IsaOverride::Auto,
            workers: 1,
        }
    }
}

impl EncoderOptions {
    /// Set encoder source policy.
    pub fn with_source_policy(mut self, source_policy: SourcePolicy) -> Self {
        self.source_policy = source_policy;
        self
    }

    /// Set runtime SIMD ISA override.
    pub fn with_isa_override(mut self, isa_override: IsaOverride) -> Self {
        self.isa_override = isa_override;
        self
    }

    /// Set worker thread count (`0` or `1` for 1T; `2..=63` for strip-parallel MT).
    pub fn with_workers(mut self, workers: u32) -> Self {
        self.workers = workers;
        self
    }
}

/// Configuration options for [`Decoder`].
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct DecoderOptions {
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
}

impl Default for DecoderOptions {
    fn default() -> Self {
        Self {
            max_extra_repairs: 16,
            isa_override: IsaOverride::Auto,
            workers: 1,
            use_external_output: false,
        }
    }
}

impl DecoderOptions {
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
        self.workers = workers;
        self
    }

    /// Enable or disable external output buffer staging.
    pub fn with_external_output(mut self, use_external_output: bool) -> Self {
        self.use_external_output = use_external_output;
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
        let raw = unsafe { alloc_zeroed(layout) };
        let Some(ptr) = NonNull::new(raw) else {
            handle_alloc_error(layout);
        };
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
struct ThreadPool {
    state: Arc<PoolState>,
    workers: Vec<JoinHandle<()>>,
    max_workers: u32,
}

impl ThreadPool {
    fn new(workers: u32) -> Result<Option<Arc<Self>>> {
        if workers <= 1 {
            return Ok(None);
        }
        if workers > MAX_WORKERS {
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
                .map_err(|_| Error::InvalidInput)?;
            spawn_guard.workers.push(h);
        }

        let workers_vec = std::mem::take(&mut spawn_guard.workers);
        Ok(Some(Arc::new(Self {
            state,
            workers: workers_vec,
            max_workers: workers,
        })))
    }

    fn as_exec(&self) -> sys::WirehairV3Exec {
        sys::WirehairV3Exec {
            parallel_for: Some(parallel_for_trampoline),
            exec_ctx: Arc::as_ptr(&self.state) as *mut c_void,
            max_workers: self.max_workers,
            reserved: 0,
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
    let exec = match pool {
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
                    max_workers: options.workers,
                    reserved: 0,
                }
            } else {
                sys::WirehairV3Exec::default()
            }
        }
    };
    Ok(sys::WirehairV3EncoderOptions {
        struct_bytes: std::mem::size_of::<sys::WirehairV3EncoderOptions>() as u32,
        options_version: sys::WIREHAIR_V3_API_VERSION,
        source_policy: options.source_policy.to_raw(),
        isa_override: options.isa_override.to_raw(),
        exec,
        reserved: 0,
    })
}

fn build_raw_decoder_options(
    options: DecoderOptions,
    pool: Option<&Arc<ThreadPool>>,
    ext_ptr: *mut c_void,
    ext_bytes: u64,
) -> Result<sys::WirehairV3DecoderOptions> {
    let exec = match pool {
        Some(p) => p.as_exec(),
        None => {
            if options.workers > MAX_WORKERS {
                return Err(Error::InvalidInput);
            }
            if options.workers > 1 {
                sys::WirehairV3Exec {
                    parallel_for: Some(parallel_for_trampoline),
                    exec_ctx: std::ptr::null_mut(),
                    max_workers: options.workers,
                    reserved: 0,
                }
            } else {
                sys::WirehairV3Exec::default()
            }
        }
    };
    Ok(sys::WirehairV3DecoderOptions {
        struct_bytes: std::mem::size_of::<sys::WirehairV3DecoderOptions>() as u32,
        options_version: sys::WIREHAIR_V3_API_VERSION,
        max_extra_repairs: options.max_extra_repairs,
        isa_override: options.isa_override.to_raw(),
        external_output_buf: ext_ptr,
        #[cfg(target_pointer_width = "32")]
        external_ptr_pad: 0,
        external_output_bytes: ext_bytes,
        exec,
        reserved: 0,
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

fn emit_repair_batch_raw(
    raw: *const sys::WirehairV3Encoder,
    repair_ids: &[u32],
    outputs: &mut [&mut [u8]],
) -> Result<()> {
    if repair_ids.len() != outputs.len() {
        return Err(Error::InvalidInput);
    }
    if repair_ids.is_empty() {
        return Ok(());
    }
    let count = u32::try_from(repair_ids.len()).map_err(|_| Error::InvalidSize)?;
    let min_cap = outputs
        .iter()
        .map(|s| s.len())
        .min()
        .unwrap_or(0);
    let each_cap = u32::try_from(min_cap).unwrap_or(u32::MAX);

    let mut ptrs: Vec<*mut c_void> = Vec::with_capacity(outputs.len());
    for slice in outputs.iter_mut() {
        ptrs.push(slice.as_mut_ptr().cast::<c_void>());
    }

    // SAFETY: `outputs` guarantees mutually non-aliasing writable slices of at least `each_cap` bytes.
    let rc = unsafe {
        sys::wirehair_v3_encoder_emit_repair_batch(
            raw,
            repair_ids.as_ptr(),
            ptrs.as_ptr(),
            count,
            each_cap,
        )
    };
    Error::from_raw(rc)
}

fn emit_repair_batch_flat_raw(
    raw: *const sys::WirehairV3Encoder,
    block_bytes: u32,
    repair_ids: &[u32],
    flat_out: &mut [u8],
) -> Result<()> {
    if repair_ids.is_empty() {
        return Ok(());
    }
    let count = u32::try_from(repair_ids.len()).map_err(|_| Error::InvalidSize)?;
    let stride = block_bytes as usize;
    let total = repair_ids
        .len()
        .checked_mul(stride)
        .ok_or(Error::InvalidSize)?;
    if flat_out.len() < total {
        return Err(Error::BufferTooSmall);
    }

    let base = flat_out.as_mut_ptr();
    let mut ptrs: Vec<*mut c_void> = Vec::with_capacity(repair_ids.len());
    for i in 0..repair_ids.len() {
        // SAFETY: `i * stride + stride <= total <= flat_out.len()`, so each slice is in-bounds and disjoint.
        let p = unsafe { base.add(i * stride) };
        ptrs.push(p.cast::<c_void>());
    }

    // SAFETY: Each pointer in `ptrs` points to a disjoint `block_bytes` region inside `flat_out`.
    let rc = unsafe {
        sys::wirehair_v3_encoder_emit_repair_batch(
            raw,
            repair_ids.as_ptr(),
            ptrs.as_ptr(),
            count,
            block_bytes,
        )
    };
    Error::from_raw(rc)
}

/// Configuration options for [`EncoderPlan::new`].
#[derive(Debug, Copy, Clone, PartialEq, Eq)]
pub struct PlanOptions {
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
            workers: 1,
        }
    }
}

impl PlanOptions {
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
        self.workers = workers;
        self
    }

    /// Alias for [`PlanOptions::with_workers`] (`0..=63`; `0` or `1` runs single-threaded).
    pub fn with_max_threads(mut self, max_threads: u32) -> Self {
        self.workers = max_threads;
        self
    }

    /// Configured maximum worker thread count (`0..=63`; `0` or `1` runs single-threaded).
    pub const fn max_threads(&self) -> u32 {
        self.workers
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
    let exec = match pool {
        Some(p) => p.as_exec(),
        None => {
            if options.workers > MAX_WORKERS {
                return Err(Error::InvalidInput);
            }
            if options.workers > 1 {
                sys::WirehairV3Exec {
                    parallel_for: Some(parallel_for_trampoline),
                    exec_ctx: std::ptr::null_mut(),
                    max_workers: options.workers,
                    reserved: 0,
                }
            } else {
                sys::WirehairV3Exec::default()
            }
        }
    };
    Ok(sys::WirehairV3PlanOptions {
        struct_bytes: std::mem::size_of::<sys::WirehairV3PlanOptions>() as u32,
        options_version: sys::WIREHAIR_V3_API_VERSION,
        isa_override: options.isa_override.to_raw(),
        prefix_repair_cache: options.prefix_repair_cache,
        exec,
        reserved: 0,
    })
}

/// Immutable precompiled per-`(profile_id, K, seed)` Wirehair V3 encoder plan.
///
/// Once constructed via [`EncoderPlan::new`], the plan is 100% bitwise immutable (`Send + Sync`)
/// and may be shared across threads and reused across arbitrary packet sizes `S in [7 B .. 64 MiB]`
/// (via [`Encoder::with_plan`] or zero-copy [`BorrowedEncoder::with_plan`]).
/// For `K <= 32`, `EncoderPlan` precomputes the Direct-Form `GF(2^64)` generator matrix `W`,
/// enabling sub-microsecond encoder initialization with [`SourcePolicy::OwnedCopy`] or [`BorrowedEncoder::with_plan`].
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
    pub fn requirements(block_count: u32, seed: u32, options: PlanOptions) -> Result<PlanRequirements> {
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
            sys::wirehair_v3_plan_requirements(profile_id, block_count, seed, &raw_opts, &mut raw_req)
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
        let pool = ThreadPool::new(options.workers)?;
        let raw_opts = build_raw_plan_options(options, pool.as_ref())?;

        let mut raw_req = sys::WirehairV3PlanRequirements::default();
        // SAFETY: Valid stack structs.
        let rc = unsafe {
            sys::wirehair_v3_plan_requirements(profile_id, block_count, seed, &raw_opts, &mut raw_req)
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
/// Created with [`SourcePolicy::PreparedFast`] (default) or [`SourcePolicy::OwnedCopy`],
/// or promoted from a [`BorrowedEncoder`] via [`BorrowedEncoder::into_detached`].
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

// SAFETY: Encoder owns its arena and pool exclusively and holds no borrowed caller pointers.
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
    ///
    /// Rejects [`SourcePolicy::BorrowedImmutable`] with [`Error::InvalidInput`] (use
    /// [`BorrowedEncoder::new`] so Rust enforces the input slice lifetime at compile time).
    pub fn new(desc: Descriptor, message: &[u8], options: EncoderOptions) -> Result<Self> {
        if options.source_policy == SourcePolicy::BorrowedImmutable {
            return Err(Error::InvalidInput);
        }
        if message.len() as u64 != desc.message_bytes() {
            return Err(Error::InvalidSize);
        }

        let pool = ThreadPool::new(options.workers)?;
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
        // `desc.message_bytes()`; `OwnedCopy`/`PreparedFast` detach immediately inside init.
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
    ///
    /// For `K <= 32`, passing `EncoderOptions::default().with_source_policy(SourcePolicy::OwnedCopy)`
    /// uses the sub-microsecond Direct-Form `W` path (`0 B` `D`-table!).
    pub fn with_plan(
        plan: Arc<EncoderPlan>,
        desc: Descriptor,
        message: &[u8],
        options: EncoderOptions,
    ) -> Result<Self> {
        if options.source_policy == SourcePolicy::BorrowedImmutable {
            return Err(Error::InvalidInput);
        }
        if message.len() as u64 != desc.message_bytes() {
            return Err(Error::InvalidSize);
        }

        let pool = ThreadPool::new(options.workers)?;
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

    /// Invoke `wirehair_v3_encoder_encode_block`.
    ///
    /// On a detached [`Encoder`], this returns [`Error::NotReady`] as defined by the C ABI;
    /// use [`BorrowedEncoder::encode_block`] when re-encoding from a live input slice.
    pub fn encode_block(&mut self) -> Result<()> {
        // SAFETY: self.raw is a valid initialized encoder handle.
        let rc = unsafe { sys::wirehair_v3_encoder_encode_block(self.raw.as_ptr()) };
        Error::from_raw(rc)
    }

    /// Invoke `wirehair_v3_encoder_detach_input` (idempotent on owned/detached encoders).
    pub fn detach_input(&mut self) -> Result<()> {
        // SAFETY: self.raw is a valid initialized encoder handle.
        let rc = unsafe { sys::wirehair_v3_encoder_detach_input(self.raw.as_ptr()) };
        Error::from_raw(rc)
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

    /// Emit a batch of repair packets (`repair_id >= K`) into separate output slices.
    pub fn emit_repair_batch(&self, repair_ids: &[u32], outputs: &mut [&mut [u8]]) -> Result<()> {
        emit_repair_batch_raw(self.raw.as_ptr(), repair_ids, outputs)
    }

    /// Emit a batch of repair packets (`repair_id >= K`) into a contiguous buffer of
    /// `repair_ids.len() * block_bytes` bytes.
    pub fn emit_repair_batch_flat(&self, repair_ids: &[u32], flat_out: &mut [u8]) -> Result<()> {
        emit_repair_batch_flat_raw(self.raw.as_ptr(), self.req.block_bytes, repair_ids, flat_out)
    }
}

/// Lifetime-checked Wirehair V3 encoder borrowing the caller's source message (`BorrowedImmutable`).
///
/// Rust's borrow checker ensures the borrowed `message: &'a [u8]` remains live and immutable
/// until the `BorrowedEncoder` is dropped or detached via [`BorrowedEncoder::into_detached`].
pub struct BorrowedEncoder<'a> {
    raw: NonNull<sys::WirehairV3Encoder>,
    desc: Descriptor,
    req: Requirements,
    _arena: AlignedArena,
    _pool: Option<Arc<ThreadPool>>,
    _plan: Option<Arc<EncoderPlan>>,
    uses_borrowed_plan: bool,
    _borrowed: PhantomData<&'a [u8]>,
}

// SAFETY: `&'a [u8]` is `Send + Sync`, and the underlying encoder arena/pool follow the same
// thread-safety invariants as `Encoder`.
unsafe impl<'a> Send for BorrowedEncoder<'a> {}
// SAFETY: `&BorrowedEncoder<'a>` only invokes `const WirehairV3Encoder*` C emission routines.
unsafe impl<'a> Sync for BorrowedEncoder<'a> {}

impl fmt::Debug for BorrowedEncoder<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("BorrowedEncoder")
            .field("desc", &self.desc)
            .field("req", &self.req)
            .finish()
    }
}

impl<'a> BorrowedEncoder<'a> {
    /// Create an encoder borrowing `message` under [`SourcePolicy::BorrowedImmutable`].
    ///
    /// Note: `options.source_policy` is forced to [`SourcePolicy::BorrowedImmutable`].
    pub fn new(desc: Descriptor, message: &'a [u8], mut options: EncoderOptions) -> Result<Self> {
        if message.len() as u64 != desc.message_bytes() {
            return Err(Error::InvalidSize);
        }
        options.source_policy = SourcePolicy::BorrowedImmutable;

        let pool = ThreadPool::new(options.workers)?;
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
        // SAFETY: `message` is tied to lifetime `'a` of `Self` and `arena` is 64B-aligned.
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
            uses_borrowed_plan: false,
            _borrowed: PhantomData,
        })
    }

    /// Zero-copy plan-backed borrowed encoder (`0 B` `D`-table & `0 B` payload copy for `K <= 32`
    /// when `message_bytes` is a multiple of `block_bytes`; a single padded trailing block is
    /// copied when `final_block_bytes < block_bytes`).
    ///
    /// Both `plan` and `message` are tied at compile time to lifetime `'a`.
    /// Because this handle borrows `&'a EncoderPlan`, [`Self::into_detached`] will consume the
    /// handle and return [`Error::InvalidInput`]; use [`Self::with_arc_plan`] if you need to
    /// promote to an owned `'static` [`Encoder`].
    pub fn with_plan(
        plan: &'a EncoderPlan,
        desc: Descriptor,
        message: &'a [u8],
        mut options: EncoderOptions,
    ) -> Result<Self> {
        if message.len() as u64 != desc.message_bytes() {
            return Err(Error::InvalidSize);
        }
        options.source_policy = SourcePolicy::BorrowedImmutable;

        let pool = ThreadPool::new(options.workers)?;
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
        // SAFETY: Both `plan` and `message` are alive for `'a`.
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
            _plan: None,
            uses_borrowed_plan: true,
            _borrowed: PhantomData,
        })
    }

    /// Zero-copy plan-backed borrowed encoder holding `Arc<EncoderPlan>`, supporting [`Self::into_detached`].
    pub fn with_arc_plan(
        plan: Arc<EncoderPlan>,
        desc: Descriptor,
        message: &'a [u8],
        mut options: EncoderOptions,
    ) -> Result<Self> {
        if message.len() as u64 != desc.message_bytes() {
            return Err(Error::InvalidSize);
        }
        options.source_policy = SourcePolicy::BorrowedImmutable;

        let pool = ThreadPool::new(options.workers)?;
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
        // SAFETY: `plan` is retained in `Self._plan` and `message` is alive for `'a`.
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
            uses_borrowed_plan: false,
            _borrowed: PhantomData,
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

    /// Re-run Stage E2 encoding against the attached borrowed source buffer (`wirehair_v3_encoder_encode_block`).
    pub fn encode_block(&mut self) -> Result<()> {
        // SAFETY: self.raw is valid and borrowed_msg is live for `'a`.
        let rc = unsafe { sys::wirehair_v3_encoder_encode_block(self.raw.as_ptr()) };
        Error::from_raw(rc)
    }

    /// Detach the borrowed source slice (`wirehair_v3_encoder_detach_input`) and promote this
    /// handle into an owned `'static` [`Encoder`] with zero extra allocation.
    ///
    /// Returns [`Error::InvalidInput`] (consuming `self`) if this handle was created with
    /// [`Self::with_plan`] instead of [`Self::with_arc_plan`], because a borrowed `&'a EncoderPlan`
    /// cannot be promoted to `'static`.
    pub fn into_detached(self) -> Result<Encoder> {
        if self.uses_borrowed_plan {
            // Cannot promote a `&'a EncoderPlan` reference to `'static`; use `with_arc_plan` instead.
            return Err(Error::InvalidInput);
        }
        // SAFETY: self.raw is valid and uniquely owned by `self`.
        let rc = unsafe { sys::wirehair_v3_encoder_detach_input(self.raw.as_ptr()) };
        Error::from_raw(rc)?;
        Ok(Encoder {
            raw: self.raw,
            desc: self.desc,
            req: self.req,
            _arena: self._arena,
            _pool: self._pool,
            _plan: self._plan,
        })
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

    /// Emit a batch of repair packets (`repair_id >= K`) into separate output slices.
    pub fn emit_repair_batch(&self, repair_ids: &[u32], outputs: &mut [&mut [u8]]) -> Result<()> {
        emit_repair_batch_raw(self.raw.as_ptr(), repair_ids, outputs)
    }

    /// Emit a batch of repair packets (`repair_id >= K`) into a contiguous buffer of
    /// `repair_ids.len() * block_bytes` bytes.
    pub fn emit_repair_batch_flat(&self, repair_ids: &[u32], flat_out: &mut [u8]) -> Result<()> {
        emit_repair_batch_flat_raw(self.raw.as_ptr(), self.req.block_bytes, repair_ids, flat_out)
    }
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
        self.committed = true;
        if data_bytes > self.capacity {
            // Release the reserved slot cleanly before reporting InvalidSize.
            // SAFETY: Passing data_bytes = 0 (< MIN_BLOCK_BYTES) releases the slot cleanly.
            unsafe {
                let _ = sys::wirehair_v3_decoder_commit_slot(
                    self.decoder.raw.as_ptr(),
                    self.slot,
                    0,
                    0,
                );
            }
            return Err(Error::InvalidSize);
        }
        let len_u32 = u32::try_from(data_bytes).map_err(|_| Error::InvalidSize)?;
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
}

impl Drop for ReservedSlot<'_> {
    fn drop(&mut self) {
        if !self.committed {
            // SAFETY: Passing data_bytes = 0 (< MIN_BLOCK_BYTES = 7) always triggers
            // `InvalidSize` and releases the reserved slot back to the decoder pool.
            unsafe {
                let _ = sys::wirehair_v3_decoder_commit_slot(
                    self.decoder.raw.as_ptr(),
                    self.slot,
                    0,
                    0,
                );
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
        let (ext_ptr, ext_bytes) = if options.use_external_output {
            let k = u64::from(desc.block_count());
            let bb = u64::from(desc.block_bytes());
            let total = k.checked_mul(bb).ok_or(Error::InvalidSize)?;
            // Non-null sentinel aligned address strictly for requirements() sizing (never dereferenced).
            (ARENA_ALIGNMENT as *mut c_void, total)
        } else {
            (std::ptr::null_mut(), 0)
        };
        let raw_opts = build_raw_decoder_options(options, None, ext_ptr, ext_bytes)?;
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
        let pool = ThreadPool::new(options.workers)?;

        let mut external_output = if options.use_external_output {
            let total = (desc.block_count() as usize)
                .checked_mul(desc.block_bytes() as usize)
                .ok_or(Error::InvalidSize)?;
            Some(vec![0u8; total])
        } else {
            None
        };

        let (ext_ptr, ext_bytes) = match external_output.as_mut() {
            Some(v) => (v.as_mut_ptr().cast::<c_void>(), v.len() as u64),
            None => (std::ptr::null_mut(), 0),
        };

        let raw_opts = build_raw_decoder_options(options, pool.as_ref(), ext_ptr, ext_bytes)?;
        let mut raw_req = sys::WirehairV3Requirements::default();
        // SAFETY: Valid pointers for requirements query.
        let rc = unsafe {
            sys::wirehair_v3_decoder_requirements(desc.as_raw(), &raw_opts, &mut raw_req)
        };
        Error::from_raw(rc)?;
        let req = Requirements::from_raw(raw_req)?;

        let arena_bytes = usize::try_from(req.arena_bytes).map_err(|_| Error::InvalidSize)?;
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

    /// Copy out the fully reconstructed message after decoding completes.
    pub fn recover(&self) -> Result<Vec<u8>> {
        let len = usize::try_from(self.desc.message_bytes()).map_err(|_| Error::InvalidSize)?;
        let mut out = vec![0u8; len];
        let written = self.recover_into(&mut out)?;
        out.truncate(written);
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
        let mut out = vec![0u8; cap];
        let written = self.recover_block_into(block_id, &mut out)?;
        out.truncate(written);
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
        let mut bytes_out = 0u64;
        // SAFETY: Passing the decoder's own `external_output_buf` verifies `decoded_ready` and
        // `reserved_sys_count == 0` with zero memcpy in C (`message_out == dec->output_blocks`).
        let rc = unsafe {
            sys::wirehair_v3_decoder_recover(
                self.raw.as_ptr(),
                ext.as_mut_ptr().cast::<c_void>(),
                ext.len() as u64,
                &mut bytes_out,
            )
        };
        Error::from_raw(rc)?;
        let len = usize::try_from(bytes_out).map_err(|_| Error::InvalidSize)?;
        let mut vec = self.external_output.take().ok_or(Error::InvalidInput)?;
        vec.truncate(len);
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
        let msg = make_payload(msg_bytes as usize, u64::from(k) * 131 + u64::from(block_bytes));
        let desc = Descriptor::new(msg_bytes, block_bytes, 1).expect("descriptor init");
        assert_eq!(desc.block_count(), k);
        assert_eq!(desc.final_block_bytes(), final_bytes);

        let enc_opts = EncoderOptions::default().with_workers(workers);
        let enc_req = Encoder::requirements(desc, enc_opts).expect("enc req");
        assert_eq!(enc_req.arena_alignment, ARENA_ALIGNMENT as u32);
        assert_eq!(
            enc_req.regime,
            if k <= 58_368 { Regime::Pc16 } else { Regime::Pc32 }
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
            let n = enc.emit_repair_into(repair_id, &mut buf).expect("emit repair");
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
    fn borrowed_encoder_reencode_detach_and_batch_emit() {
        let k = 64u32;
        let block_bytes = 512u32;
        let msg = make_payload((k * block_bytes) as usize, 999);
        let desc = Descriptor::new(msg.len() as u64, block_bytes, 7).expect("desc");

        // Owned Encoder::new rejects BorrowedImmutable.
        assert_eq!(
            Encoder::new(
                desc,
                &msg,
                EncoderOptions::default().with_source_policy(SourcePolicy::BorrowedImmutable)
            )
            .unwrap_err(),
            Error::InvalidInput
        );

        let mut borrowed = BorrowedEncoder::new(desc, &msg, EncoderOptions::default()).expect("borrowed");
        borrowed.encode_block().expect("encode_block on borrowed");
        let repair_before = borrowed.emit_repair(k + 3).expect("emit_repair");

        // Promote to owned `'static` Encoder via detach_input.
        let mut owned = borrowed.into_detached().expect("into_detached");
        assert_eq!(owned.encode_block(), Err(Error::NotReady));
        owned.detach_input().expect("idempotent detach");

        let repair_after = owned.emit_repair(k + 3).expect("emit_repair after detach");
        assert_eq!(repair_before, repair_after);

        // Batch repair emission (both slice-of-slices and flat buffer) must match single emission.
        let ids: Vec<u32> = (k..k + 16).collect();
        let mut bufs: Vec<Vec<u8>> = (0..16).map(|_| vec![0u8; block_bytes as usize]).collect();
        let mut slices: Vec<&mut [u8]> = bufs.iter_mut().map(|v| v.as_mut_slice()).collect();
        owned.emit_repair_batch(&ids, &mut slices).expect("batch slices");

        let mut flat = vec![0u8; 16 * block_bytes as usize];
        owned.emit_repair_batch_flat(&ids, &mut flat).expect("batch flat");

        for (i, &rid) in ids.iter().enumerate() {
            let single = owned.emit_repair(rid).expect("single");
            assert_eq!(bufs[i], single);
            let off = i * block_bytes as usize;
            assert_eq!(&flat[off..off + block_bytes as usize], single.as_slice());
        }

        // OwnedCopy policy roundtrip.
        let owned_copy = Encoder::new(
            desc,
            &msg,
            EncoderOptions::default().with_source_policy(SourcePolicy::OwnedCopy),
        )
        .expect("owned copy");
        assert_eq!(owned_copy.emit_repair(k + 3).expect("owned copy emit"), repair_after);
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
        let mut dec = Decoder::new(desc, DecoderOptions::default().with_max_extra_repairs(8)).expect("dec");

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
                enc.emit_repair_batch_flat(&ids, &mut flat).expect("mt batch");
                for (i, expected_pkt) in exp.iter().enumerate() {
                    let off = i * block_bytes as usize;
                    assert_eq!(&flat[off..off + block_bytes as usize], expected_pkt.as_slice());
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
        assert_eq!(enc.emit_packet_into(0, &mut tiny), Err(Error::BufferTooSmall));
        assert_eq!(enc.emit_repair_into(0, &mut [0u8; 128]), Err(Error::InvalidInput));

        // Conflicting duplicate packet -> DuplicateConflict.
        let mut p0 = enc.emit_packet(0).expect("p0");
        assert_eq!(dec.push_packet(0, &p0).expect("push 0"), DecodeStatus::NeedMore);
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
    fn encoder_plan_direct_w_cross_mtu_and_detach() {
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
                let owned_enc = Encoder::with_plan(
                    Arc::clone(&plan),
                    desc,
                    &msg,
                    EncoderOptions::default().with_source_policy(SourcePolicy::OwnedCopy),
                )
                .expect("owned with_plan");
                let borrowed_enc =
                    BorrowedEncoder::with_plan(&plan, desc, &msg, EncoderOptions::default())
                        .expect("borrowed with_plan");

                for pid in [0u32, k - 1, k, k + 1, k + 77] {
                    let p_ref = ref_enc.emit_packet(pid).expect("ref pkt");
                    let p_own = owned_enc.emit_packet(pid).expect("own pkt");
                    let p_bor = borrowed_enc.emit_packet(pid).expect("bor pkt");
                    assert_eq!(p_own, p_ref);
                    assert_eq!(p_bor, p_ref);
                }

                // Verify `with_arc_plan` -> `into_detached` keeps functioning after dropping `msg`!
                let detached = {
                    let mut tmp = msg.clone();
                    let arc_bor = BorrowedEncoder::with_arc_plan(
                        Arc::clone(&plan),
                        desc,
                        &tmp,
                        EncoderOptions::default(),
                    )
                    .expect("arc bor");
                    let det = arc_bor.into_detached().expect("detach");
                    tmp.fill(0xFF);
                    det
                };
                assert_eq!(detached.emit_repair(k).expect("det rep"), ref_enc.emit_repair(k).unwrap());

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
    fn hardening_regime_cutover_shuffled_1025_batch_and_promotion_guards() {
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
            let dr16 = Decoder::requirements(desc, DecoderOptions::default().with_max_extra_repairs(16)).expect("dec16");
            let dr1024 = Decoder::requirements(desc, DecoderOptions::default().with_max_extra_repairs(1024)).expect("dec1024");
            assert_eq!(pr.regime, want, "plan regime K={k}");
            assert_eq!(er.regime, want, "enc regime K={k}");
            assert_eq!(dr16.regime, want, "dec(E=16) regime K={k}");
            assert_eq!(dr1024.regime, want, "dec(E=1024) regime K={k}");
        }

        // P0-02: large prefix_repair_cache requirements query (1 << 28, workers=16) succeeds without overflow.
        let big_req = EncoderPlan::requirements(
            16,
            0,
            PlanOptions::default().with_workers(16).with_prefix_repair_cache(1u32 << 28),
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
        let ids: Vec<u32> = (0..count as u32).map(|i| k + i).collect();
        let mut backing = vec![0u8; count * s];
        let mut slices: Vec<&mut [u8]> = backing.chunks_exact_mut(s).collect();
        slices.swap(0, 500);
        slices.swap(1, 1024);
        slices.swap(257, 777);
        enc.emit_repair_batch(&ids, &mut slices).expect("shuffled 1025 batch");
        for (i, &rid) in ids.iter().enumerate() {
            assert_eq!(slices[i], enc.emit_repair(rid).unwrap().as_slice());
        }

        // P2-10 & P2-12: BorrowedEncoder::with_plan rejects into_detached(), and 1-byte final + cross-ISA plan works!
        let plan = Arc::new(
            EncoderPlan::new(16, 0, PlanOptions::default().with_isa_override(IsaOverride::Scalar))
                .expect("scalar plan"),
        );
        let msg_1b = make_payload(15 * 63 + 1, 0x1234);
        let desc_1b = Descriptor::new(msg_1b.len() as u64, 63, 0).expect("desc 1b");
        assert_eq!(desc_1b.final_block_bytes(), 1);
        let bor_ref = BorrowedEncoder::with_plan(&plan, desc_1b, &msg_1b, EncoderOptions::default()).expect("bor");
        assert_eq!(bor_ref.into_detached().err(), Some(Error::InvalidInput));

        let det_cross = {
            let mut tmp = msg_1b.clone();
            let bor_arc = BorrowedEncoder::with_arc_plan(
                Arc::clone(&plan),
                desc_1b,
                &tmp,
                EncoderOptions::default().with_isa_override(IsaOverride::Auto),
            )
            .expect("bor arc");
            let det = bor_arc.into_detached().expect("detach 1b");
            tmp.fill(0xAA);
            det
        };
        let ref_auto = Encoder::new(desc_1b, &msg_1b, EncoderOptions::default()).expect("ref auto");
        for pid in [0u32, 15, 16, 17, 99] {
            assert_eq!(det_cross.emit_packet(pid).unwrap(), ref_auto.emit_packet(pid).unwrap());
        }
    }

    #[test]
    fn plan_options_max_threads_alias_and_bounds() {
        let opts = PlanOptions::default().with_max_threads(4);
        assert_eq!(opts.max_threads(), 4);
        assert_eq!(opts.workers, 4);
        let plan = EncoderPlan::new(48, 7, opts).expect("4-thread plan init");
        assert_eq!(plan.info().block_count, 48);

        let zero_opts = PlanOptions::default().with_max_threads(0);
        assert_eq!(zero_opts.max_threads(), 0);
        assert!(EncoderPlan::new(48, 7, zero_opts).is_ok());

        let max_ok = PlanOptions::default().with_max_threads(MAX_WORKERS);
        assert_eq!(max_ok.max_threads(), MAX_WORKERS);
        assert!(EncoderPlan::requirements(48, 7, max_ok).is_ok());

        let bad_opts = PlanOptions::default().with_max_threads(MAX_WORKERS + 1);
        assert_eq!(bad_opts.max_threads(), MAX_WORKERS + 1);
        assert_eq!(
            EncoderPlan::requirements(48, 7, bad_opts).unwrap_err(),
            Error::InvalidInput
        );
        assert_eq!(
            EncoderPlan::new(48, 7, bad_opts).unwrap_err(),
            Error::InvalidInput
        );
    }
}
