use raptorq::{
    EncodingPacket, ObjectTransmissionInformation, PayloadId, SourceBlockDecoder,
    SourceBlockEncoder, SourceBlockEncodingPlan,
};
use std::alloc::{GlobalAlloc, Layout, System};
use std::collections::HashMap;
use std::ffi::{CStr, c_void};
use std::fs::{File, read_to_string};
use std::io::{BufWriter, Write};
use std::ptr;
use std::sync::atomic::{AtomicBool, AtomicI64, AtomicU64, Ordering};
use std::time::Instant;
use wirehair_sys::*;

// ============================================================================
// Tracking Global Allocator (zero-overhead when disabled; tracks live peak RAM
// for cberner/raptorq and verifies 0 Rust-side allocations during V3 hot loops)
// ============================================================================

struct TrackingAlloc;

static TRACKING_ON: AtomicBool = AtomicBool::new(false);
static TRACK_LIVE: AtomicI64 = AtomicI64::new(0);
static TRACK_PEAK: AtomicI64 = AtomicI64::new(0);
static TRACK_ALLOCS: AtomicU64 = AtomicU64::new(0);

#[global_allocator]
static GLOBAL_ALLOC: TrackingAlloc = TrackingAlloc;

unsafe impl GlobalAlloc for TrackingAlloc {
    unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
        let ptr = unsafe { System.alloc(layout) };
        if !ptr.is_null() && TRACKING_ON.load(Ordering::Relaxed) {
            TRACK_ALLOCS.fetch_add(1, Ordering::Relaxed);
            let new_live =
                TRACK_LIVE.fetch_add(layout.size() as i64, Ordering::Relaxed) + layout.size() as i64;
            TRACK_PEAK.fetch_max(new_live, Ordering::Relaxed);
        }
        ptr
    }

    unsafe fn alloc_zeroed(&self, layout: Layout) -> *mut u8 {
        let ptr = unsafe { System.alloc_zeroed(layout) };
        if !ptr.is_null() && TRACKING_ON.load(Ordering::Relaxed) {
            TRACK_ALLOCS.fetch_add(1, Ordering::Relaxed);
            let new_live =
                TRACK_LIVE.fetch_add(layout.size() as i64, Ordering::Relaxed) + layout.size() as i64;
            TRACK_PEAK.fetch_max(new_live, Ordering::Relaxed);
        }
        ptr
    }

    unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
        if TRACKING_ON.load(Ordering::Relaxed) {
            TRACK_LIVE.fetch_sub(layout.size() as i64, Ordering::Relaxed);
        }
        unsafe { System.dealloc(ptr, layout) };
    }

    unsafe fn realloc(&self, ptr: *mut u8, layout: Layout, new_size: usize) -> *mut u8 {
        let out = unsafe { System.realloc(ptr, layout, new_size) };
        if !out.is_null() && TRACKING_ON.load(Ordering::Relaxed) {
            TRACK_ALLOCS.fetch_add(1, Ordering::Relaxed);
            let delta = new_size as i64 - layout.size() as i64;
            let new_live = TRACK_LIVE.fetch_add(delta, Ordering::Relaxed) + delta;
            TRACK_PEAK.fetch_max(new_live, Ordering::Relaxed);
        }
        out
    }
}

struct AllocTrackerGuard;

impl AllocTrackerGuard {
    fn start() -> Self {
        TRACKING_ON.store(false, Ordering::SeqCst);
        TRACK_LIVE.store(0, Ordering::SeqCst);
        TRACK_PEAK.store(0, Ordering::SeqCst);
        TRACK_ALLOCS.store(0, Ordering::SeqCst);
        TRACKING_ON.store(true, Ordering::SeqCst);
        Self
    }

    fn finish(self) -> (u64, u64) {
        TRACKING_ON.store(false, Ordering::SeqCst);
        let peak = TRACK_PEAK.load(Ordering::SeqCst).max(0) as u64;
        let allocs = TRACK_ALLOCS.load(Ordering::SeqCst);
        std::mem::forget(self);
        (peak, allocs)
    }
}

impl Drop for AllocTrackerGuard {
    fn drop(&mut self) {
        TRACKING_ON.store(false, Ordering::SeqCst);
    }
}

// ============================================================================
// Optional C FFI for ursoid-tech/nanorq @ 873ce1827ab3c8941a37a2bb98a0f1ad19f129ed
// ============================================================================

#[cfg(has_nanorq)]
mod nrq_ffi {
    use std::ffi::{CStr, c_char};

    #[repr(C)]
    pub struct NrqEncCtx {
        _private: [u8; 0],
    }

    #[repr(C)]
    pub struct NrqDecCtx {
        _private: [u8; 0],
    }

    unsafe extern "C" {
        pub fn nrq_active_isa_name() -> *const c_char;
        pub fn nrq_oblas_align_size() -> usize;

        pub fn nrq_enc_create(k: u32, t: u32) -> *mut NrqEncCtx;
        pub fn nrq_enc_destroy(ctx: *mut NrqEncCtx);
        pub fn nrq_enc_cold(
            ctx: *mut NrqEncCtx,
            msg: *const u8,
            n_rep_emit: u32,
            rep_out: *mut u8,
        ) -> i32;
        pub fn nrq_enc_emit_batch(
            ctx: *mut NrqEncCtx,
            start_repair_idx: u32,
            count: u32,
            rep_out: *mut u8,
        ) -> i32;
        pub fn nrq_enc_ram_bytes(ctx: *const NrqEncCtx) -> u64;

        pub fn nrq_dec_create(k: u32, t: u32, max_extra: u32) -> *mut NrqDecCtx;
        pub fn nrq_dec_destroy(ctx: *mut NrqDecCtx);
        pub fn nrq_dec_run(
            ctx: *mut NrqDecCtx,
            rx_ids: *const u32,
            rx_pkts: *const u8,
            rx_count: u32,
            out_msg: *mut u8,
            extra_used_out: *mut u32,
            dec_ram_bytes_out: *mut u64,
        ) -> i32;
        pub fn nrq_dec_try_exact_oh(
            ctx: *mut NrqDecCtx,
            rx_ids: *const u32,
            rx_pkts: *const u8,
            rx_count: u32,
            exact_oh: u32,
            out_msg: *mut u8,
        ) -> i32;
    }

    pub fn active_isa() -> String {
        unsafe {
            let p = nrq_active_isa_name();
            if p.is_null() {
                "UNKNOWN".to_string()
            } else {
                CStr::from_ptr(p).to_string_lossy().into_owned()
            }
        }
    }
}

// ============================================================================
// 64-byte Aligned Buffer (required by Wirehair V3 arenas and AVX-512 kernels)
// ============================================================================

struct AlignedBuf {
    ptr: *mut u8,
    len: usize,
    layout: Layout,
}

impl AlignedBuf {
    fn new_zeroed(len: usize) -> Self {
        let alloc_len = len.max(64);
        let layout = Layout::from_size_align(alloc_len, WIREHAIR_V3_ARENA_ALIGNMENT)
            .expect("invalid AlignedBuf layout");
        let ptr = unsafe { std::alloc::alloc_zeroed(layout) };
        if ptr.is_null() {
            std::alloc::handle_alloc_error(layout);
        }
        Self { ptr, len, layout }
    }

    fn as_slice(&self) -> &[u8] {
        if self.len == 0 {
            &[]
        } else {
            unsafe { std::slice::from_raw_parts(self.ptr, self.len) }
        }
    }

    fn as_mut_slice(&mut self) -> &mut [u8] {
        if self.len == 0 {
            &mut []
        } else {
            unsafe { std::slice::from_raw_parts_mut(self.ptr, self.len) }
        }
    }

    fn fill(&mut self, byte: u8) {
        if self.len > 0 {
            unsafe { ptr::write_bytes(self.ptr, byte, self.len) };
        }
    }
}

impl Drop for AlignedBuf {
    fn drop(&mut self) {
        unsafe { std::alloc::dealloc(self.ptr, self.layout) };
    }
}

// ============================================================================
// Deterministic RNG, Message Generator, Erasure Masks, and Packet Digests
// ============================================================================

const MAX_EXTRA_REPAIRS: u32 = 32;
const BATCH_CAP: u32 = 4096;
const RFC6330_MAX_K: u32 = 56_403;
const RFC6330_MAX_U16_T: u32 = 65_535;
const WH3_SEED: u32 = 0x2026_1215;

#[inline]
fn splitmix64(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn fill_message(k: u32, s: u32) -> AlignedBuf {
    let msg_bytes = (k as usize) * (s as usize);
    let mut buf = AlignedBuf::new_zeroed(msg_bytes);
    let dst = buf.as_mut_slice();
    let mut rng = 0xD1B5_4A32_D192_ED03u64 ^ ((k as u64) << 16) ^ (s as u64);
    let mut off = 0usize;
    while off + 8 <= msg_bytes {
        let w = splitmix64(&mut rng).to_le_bytes();
        dst[off..off + 8].copy_from_slice(&w);
        off += 8;
    }
    while off < msg_bytes {
        dst[off] = (splitmix64(&mut rng) & 0xFF) as u8;
        off += 1;
    }
    buf
}

/// Exact same deterministic erasure mask shared identically across all codecs.
/// For `trial == 0`, uses the exact Wh3Bench.cpp LCG sequence; for `trial > 0`,
/// uses deterministic SplitMix64 keyed on `(k, loss_pct, trial)`.
fn generate_rx_ids(k: u32, loss_pct: u32, max_extra: u32, trial: u32) -> Vec<u32> {
    let rx_cap = (k + max_extra) as usize;
    let mut rx_ids = Vec::with_capacity(rx_cap);
    let mut sys_kept = 0u32;

    if trial == 0 {
        let mut rng: u64 = 0x0123_4567_89AB_CDEF;
        for id in 0..k {
            rng = rng.wrapping_mul(6364136223846793005).wrapping_add(1);
            let p = ((rng >> 32) % 100) as u32;
            if p < loss_pct {
                continue;
            }
            rx_ids.push(id);
            sys_kept += 1;
        }
    } else {
        let mut rng: u64 = 0x9E37_79B9_7F4A_7C15
            ^ ((k as u64) << 32)
            ^ ((loss_pct as u64) << 16)
            ^ (trial as u64);
        for id in 0..k {
            let p = (splitmix64(&mut rng) % 100) as u32;
            if p < loss_pct {
                continue;
            }
            rx_ids.push(id);
            sys_kept += 1;
        }
    }

    // Guarantee at least 1 systematic drop so we always exercise real reconstruction.
    if sys_kept == k {
        rx_ids.remove(0);
    }

    let mut next_rep = k;
    while rx_ids.len() < rx_cap {
        rx_ids.push(next_rep);
        next_rep += 1;
    }
    rx_ids
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
struct PktDigest {
    fnv64: u64,
    first: u8,
    last: u8,
}

fn digest_packet(data: &[u8]) -> PktDigest {
    let mut h: u64 = 0xCBF2_9CE4_8422_2325;
    for &b in data {
        h ^= b as u64;
        h = h.wrapping_mul(0x0000_0100_0000_01B3);
    }
    PktDigest {
        fnv64: h,
        first: data.first().copied().unwrap_or(0),
        last: data.last().copied().unwrap_or(0),
    }
}

fn median_of(vals: &mut [f64]) -> f64 {
    assert!(!vals.is_empty());
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}

/// Adaptive repetition driver:
/// - Fast cells (probe < 2.0s): discards 1 warmup probe, collects `target_reps` (5..11) medians
///   within `phase_budget_secs` (minimum 5 timed reps).
/// - Multi-second cells (2.0s <= probe < 6.0s): discards warmup unless `pre_warmed`, collects 3 medians.
/// - Giant multi-GB cells (6.0s <= probe < 15.0s): keeps probe + 2 more = 3 medians.
/// - Extreme cells (>= 15.0s per single block): keeps 1 verified run cleanly without hanging.
fn time_adaptive<F>(
    target_reps: usize,
    phase_budget_secs: f64,
    pre_warmed: bool,
    mut f: F,
) -> (f64, usize)
where
    F: FnMut(usize) -> f64,
{
    let t0 = f(0);
    if t0 >= 15.0 {
        return (t0, 1);
    }

    let mut samples = Vec::with_capacity(target_reps);
    let (goal, min_reps, start_it) = if t0 >= 6.0 {
        samples.push(t0);
        (target_reps.min(3), target_reps.min(3), 1)
    } else if t0 >= 2.0 {
        if pre_warmed {
            samples.push(t0);
        }
        let g = target_reps.min(3);
        (g, g, 1)
    } else {
        let min_r = 5.min(target_reps);
        (target_reps, min_r, 1)
    };

    let phase_start = Instant::now();
    let mut it = start_it;
    while samples.len() < goal {
        let dt = f(it);
        samples.push(dt);
        it += 1;
        if samples.len() >= min_reps && phase_start.elapsed().as_secs_f64() >= phase_budget_secs {
            break;
        }
    }
    let med = median_of(&mut samples);
    (med, samples.len())
}

// ============================================================================
// System Info, SIMD Probing, and Available RAM Guard
// ============================================================================

#[cfg(target_vendor = "apple")]
fn apple_sysctl_string(name: &[u8]) -> Option<String> {
    unsafe extern "C" {
        fn sysctlbyname(
            name: *const i8,
            oldp: *mut c_void,
            oldlenp: *mut usize,
            newp: *const c_void,
            newlen: usize,
        ) -> i32;
    }
    let mut len: usize = 0;
    let rc0 = unsafe {
        sysctlbyname(name.as_ptr().cast::<i8>(), ptr::null_mut(), &mut len, ptr::null(), 0)
    };
    if rc0 != 0 || len == 0 || len > 512 {
        return None;
    }
    let mut buf = vec![0u8; len];
    let rc1 = unsafe {
        sysctlbyname(
            name.as_ptr().cast::<i8>(),
            buf.as_mut_ptr().cast::<c_void>(),
            &mut len,
            ptr::null(),
            0,
        )
    };
    if rc1 != 0 {
        return None;
    }
    if let Some(nul) = buf.iter().position(|&b| b == 0) {
        buf.truncate(nul);
    }
    let s = String::from_utf8_lossy(&buf).trim().to_string();
    if s.is_empty() { None } else { Some(s) }
}

fn read_hostname() -> String {
    if let Ok(h) = std::env::var("HOSTNAME") {
        let t = h.trim().to_string();
        if !t.is_empty() {
            return t;
        }
    }
    #[cfg(target_vendor = "apple")]
    if let Some(h) = apple_sysctl_string(b"kern.hostname\0") {
        return h;
    }
    #[cfg(all(target_os = "linux", not(target_os = "android")))]
    if let Ok(s) = read_to_string("/etc/hostname") {
        let t = s.trim().to_string();
        if !t.is_empty() {
            return t;
        }
    }
    "unknown".to_string()
}

fn read_cpu_model() -> String {
    if let Ok(m) = std::env::var("WH3_CPU_MODEL") {
        let t = m.trim().replace(',', ";");
        if !t.is_empty() {
            return t;
        }
    }
    #[cfg(target_vendor = "apple")]
    {
        if let Some(s) = apple_sysctl_string(b"machdep.cpu.brand_string\0")
            .or_else(|| apple_sysctl_string(b"hw.model\0"))
        {
            return s.replace(',', ";");
        }
        return "apple-arm64".to_string();
    }
    #[cfg(target_os = "android")]
    {
        return std::env::consts::ARCH.to_string();
    }
    #[cfg(all(target_os = "linux", not(target_os = "android")))]
    {
        if let Ok(text) = read_to_string("/proc/cpuinfo") {
            for line in text.lines() {
                if let Some(rest) = line.strip_prefix("model name") {
                    if let Some((_, val)) = rest.split_once(':') {
                        return val.trim().replace(',', ";");
                    }
                }
            }
        }
        "unknown".to_string()
    }
    #[cfg(not(any(target_vendor = "apple", target_os = "android", target_os = "linux")))]
    {
        "unknown".to_string()
    }
}

fn read_mem_available_bytes() -> u64 {
    #[cfg(target_vendor = "apple")]
    {
        unsafe extern "C" {
            fn sysctlbyname(
                name: *const i8,
                oldp: *mut c_void,
                oldlenp: *mut usize,
                newp: *const c_void,
                newlen: usize,
            ) -> i32;
        }
        let mut mem: u64 = 0;
        let mut len = std::mem::size_of::<u64>();
        let rc = unsafe {
            sysctlbyname(
                b"hw.memsize\0".as_ptr().cast::<i8>(),
                (&mut mem as *mut u64).cast::<c_void>(),
                &mut len,
                ptr::null(),
                0,
            )
        };
        if rc == 0 && mem > 0 {
            return mem;
        }
    }
    #[cfg(all(target_os = "linux", not(target_os = "android")))]
    if let Ok(text) = read_to_string("/proc/meminfo") {
        for line in text.lines() {
            if let Some(rest) = line.strip_prefix("MemAvailable:") {
                let kb_str = rest.trim().split_whitespace().next().unwrap_or("0");
                if let Ok(kb) = kb_str.parse::<u64>() {
                    return kb * 1024;
                }
            }
        }
    }
    u64::MAX
}

fn wh3_active_isa() -> String {
    unsafe {
        let p = wirehair_v3_active_isa_name(WirehairV3Isa_Auto);
        if p.is_null() {
            "UNKNOWN".to_string()
        } else {
            CStr::from_ptr(p).to_string_lossy().into_owned()
        }
    }
}

fn raptorq_active_isa() -> String {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    {
        if std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512bw") {
            if std::is_x86_feature_detected!("gfni") {
                return "AVX512_GFNI".to_string();
            }
            return "AVX512".to_string();
        }
        if std::is_x86_feature_detected!("avx2") {
            return "AVX2".to_string();
        }
        if std::is_x86_feature_detected!("ssse3") {
            return "SSSE3".to_string();
        }
    }
    "SCALAR".to_string()
}

// ============================================================================
// Overhead Sweep (`K+0`, `K+1`, `K+2`) — Cached per `(codec, K, loss_pct)`
// ============================================================================

#[derive(Clone, Copy, Debug)]
struct OverheadStats {
    succ_k0_pct: f64,
    succ_k1_pct: f64,
    succ_k2_pct: f64,
    trials: u32,
}

fn overhead_trial_count(k: u32, quick: bool) -> u32 {
    if quick {
        match k {
            0..=1024 => 20,
            1025..=4096 => 10,
            4097..=16384 => 5,
            _ => 3,
        }
    } else {
        match k {
            0..=1024 => 100,
            1025..=4096 => 40,
            4097..=16384 => 10,
            _ => 5,
        }
    }
}

fn wh3_check(res: WirehairV3Result, what: &str, k: u32) {
    if res != WirehairV3_Success {
        let msg = unsafe {
            let p = wirehair_v3_result_string(res);
            if p.is_null() {
                "unknown"
            } else {
                CStr::from_ptr(p).to_str().unwrap_or("unknown")
            }
        };
        panic!("Wirehair V3 {} failed at K={}: {} ({})", what, k, msg, res);
    }
}

fn wh3_check_ingest(res: WirehairV3Result, what: &str, k: u32) {
    if res != WirehairV3_Success && res != WirehairV3_NeedMore {
        wh3_check(res, what, k);
    }
}

fn sweep_overhead_wh3(k: u32, loss_pct: u32, quick: bool) -> OverheadStats {
    const S_OH: u32 = 64;
    let max_trials = overhead_trial_count(k, quick);
    let msg = fill_message(k, S_OH);
    let msg_bytes = (k as u64) * (S_OH as u64);

    let mut desc = WirehairV3Descriptor {
        magic: [0; 4],
        encoding_version: 0,
        profile_id: 0,
        message_bytes: 0,
        block_bytes: 0,
        seed: 0,
    };
    wh3_check(
        unsafe { wirehair_v3_descriptor_init(&mut desc, 0, msg_bytes, S_OH, WH3_SEED) },
        "descriptor_init(oh)",
        k,
    );

    let eopts = WirehairV3EncoderOptions::default();
    let mut ereq = WirehairV3Requirements::default();
    wh3_check(
        unsafe { wirehair_v3_encoder_requirements(&desc, &eopts, &mut ereq) },
        "encoder_requirements(oh)",
        k,
    );
    let earena = AlignedBuf::new_zeroed(ereq.arena_bytes as usize);
    let mut enc: *mut WirehairV3Encoder = ptr::null_mut();
    wh3_check(
        unsafe {
            wirehair_v3_encoder_init(
                &desc,
                msg.ptr as *const c_void,
                &eopts,
                earena.ptr as *mut c_void,
                earena.len,
                &mut enc,
            )
        },
        "encoder_init(oh)",
        k,
    );

    let mut out = AlignedBuf::new_zeroed(msg_bytes as usize);
    let dopts = WirehairV3DecoderOptions {
        max_extra_repairs: MAX_EXTRA_REPAIRS,
        isa_override: WirehairV3Isa_Auto,
        external_output_buf: out.ptr as *mut c_void,
        external_output_bytes: msg_bytes,
        ..Default::default()
    };
    let mut dreq = WirehairV3Requirements::default();
    wh3_check(
        unsafe { wirehair_v3_decoder_requirements(&desc, &dopts, &mut dreq) },
        "decoder_requirements(oh)",
        k,
    );
    let darena = AlignedBuf::new_zeroed(dreq.arena_bytes as usize);

    let max_rep = k + 4;
    let rep_pool = AlignedBuf::new_zeroed((max_rep as usize) * (S_OH as usize));
    for r in 0..max_rep {
        let mut plen = 0u32;
        wh3_check(
            unsafe {
                wirehair_v3_encoder_emit_repair(
                    enc,
                    k + r,
                    rep_pool.ptr.add((r as usize) * (S_OH as usize)) as *mut c_void,
                    S_OH,
                    &mut plen,
                )
            },
            "emit_repair(oh)",
            k,
        );
        assert_eq!(plen, S_OH);
    }

    let start = Instant::now();
    let mut ok0 = 0u32;
    let mut ok1 = 0u32;
    let mut ok2 = 0u32;
    let mut done = 0u32;

    for trial in 0..max_trials {
        if done >= 3 && start.elapsed().as_secs_f64() >= 12.0 {
            break;
        }
        let rx_ids = generate_rx_ids(k, loss_pct, 4, trial);
        out.fill(0xA5);

        let mut dec: *mut WirehairV3Decoder = ptr::null_mut();
        wh3_check(
            unsafe {
                wirehair_v3_decoder_init(
                    &desc,
                    &dopts,
                    darena.ptr as *mut c_void,
                    darena.len,
                    &mut dec,
                )
            },
            "decoder_init(oh)",
            k,
        );

        let push_pkt = |dec: *mut WirehairV3Decoder, id: u32| {
            let mut slot = 0u32;
            let mut p: *mut c_void = ptr::null_mut();
            let mut cap = 0u32;
            wh3_check(
                unsafe { wirehair_v3_decoder_reserve_slot(dec, &mut slot, &mut p, &mut cap) },
                "reserve_slot(oh)",
                k,
            );
            assert!(cap >= S_OH);
            let src = if id < k {
                unsafe { msg.ptr.add((id as usize) * (S_OH as usize)) }
            } else {
                unsafe { rep_pool.ptr.add(((id - k) as usize) * (S_OH as usize)) }
            };
            unsafe { ptr::copy_nonoverlapping(src, p as *mut u8, S_OH as usize) };
            wh3_check_ingest(
                unsafe { wirehair_v3_decoder_commit_slot(dec, slot, id, S_OH) },
                "commit_slot(oh)",
                k,
            );
        };

        for &id in &rx_ids[..(k as usize)] {
            push_pkt(dec, id);
        }
        let mut res = unsafe { wirehair_v3_decoder_try_decode(dec) };
        if res == WirehairV3_Success {
            assert_eq!(out.as_slice(), msg.as_slice(), "WH3 K+0 decode mismatch!");
            ok0 += 1;
            ok1 += 1;
            ok2 += 1;
        } else {
            assert_eq!(res, WirehairV3_NeedMore);
            push_pkt(dec, rx_ids[k as usize]);
            res = unsafe { wirehair_v3_decoder_try_decode(dec) };
            if res == WirehairV3_Success {
                assert_eq!(out.as_slice(), msg.as_slice(), "WH3 K+1 decode mismatch!");
                ok1 += 1;
                ok2 += 1;
            } else {
                assert_eq!(res, WirehairV3_NeedMore);
                push_pkt(dec, rx_ids[(k + 1) as usize]);
                res = unsafe { wirehair_v3_decoder_try_decode(dec) };
                if res == WirehairV3_Success {
                    assert_eq!(out.as_slice(), msg.as_slice(), "WH3 K+2 decode mismatch!");
                    ok2 += 1;
                }
            }
        }
        done += 1;
    }

    let d = done.max(1) as f64;
    OverheadStats {
        succ_k0_pct: 100.0 * (ok0 as f64) / d,
        succ_k1_pct: 100.0 * (ok1 as f64) / d,
        succ_k2_pct: 100.0 * (ok2 as f64) / d,
        trials: done,
    }
}

fn sweep_overhead_raptorq(k: u32, loss_pct: u32, quick: bool) -> OverheadStats {
    const S_OH: u16 = 64;
    let max_trials = overhead_trial_count(k, quick);
    let msg = fill_message(k, S_OH as u32);
    let msg_bytes = (k as u64) * (S_OH as u64);
    let oti = ObjectTransmissionInformation::new(msg_bytes, S_OH, 1, 1, 1);

    let plan = SourceBlockEncodingPlan::generate(k as u16);
    let enc = SourceBlockEncoder::with_encoding_plan(0, &oti, msg.as_slice(), &plan);
    let src_pkts = enc.source_packets();
    let rep_pkts = enc.repair_packets(0, k + 4);

    let start = Instant::now();
    let mut ok0 = 0u32;
    let mut ok1 = 0u32;
    let mut ok2 = 0u32;
    let mut done = 0u32;

    for trial in 0..max_trials {
        if done >= 3 && start.elapsed().as_secs_f64() >= 15.0 {
            break;
        }
        let rx_ids = generate_rx_ids(k, loss_pct, 4, trial);
        let get_pkt = |id: u32| -> EncodingPacket {
            if id < k {
                src_pkts[id as usize].clone()
            } else {
                rep_pkts[(id - k) as usize].clone()
            }
        };

        let mut dec = SourceBlockDecoder::new(0, &oti, msg_bytes);
        let init_pkts: Vec<EncodingPacket> =
            rx_ids[..(k as usize)].iter().map(|&id| get_pkt(id)).collect();
        if let Some(got) = dec.decode(init_pkts) {
            assert_eq!(got.as_slice(), msg.as_slice(), "raptorq K+0 mismatch!");
            ok0 += 1;
            ok1 += 1;
            ok2 += 1;
        } else if let Some(got) = dec.decode(std::iter::once(get_pkt(rx_ids[k as usize]))) {
            assert_eq!(got.as_slice(), msg.as_slice(), "raptorq K+1 mismatch!");
            ok1 += 1;
            ok2 += 1;
        } else if let Some(got) = dec.decode(std::iter::once(get_pkt(rx_ids[(k + 1) as usize]))) {
            assert_eq!(got.as_slice(), msg.as_slice(), "raptorq K+2 mismatch!");
            ok2 += 1;
        }
        done += 1;
    }

    let d = done.max(1) as f64;
    OverheadStats {
        succ_k0_pct: 100.0 * (ok0 as f64) / d,
        succ_k1_pct: 100.0 * (ok1 as f64) / d,
        succ_k2_pct: 100.0 * (ok2 as f64) / d,
        trials: done,
    }
}

#[cfg(has_nanorq)]
fn sweep_overhead_nanorq(k: u32, loss_pct: u32, quick: bool) -> OverheadStats {
    const S_OH: u32 = 64;
    let max_trials = overhead_trial_count(k, quick);
    let msg = fill_message(k, S_OH);
    let msg_bytes = (k as usize) * (S_OH as usize);

    let enc = unsafe { nrq_ffi::nrq_enc_create(k, S_OH) };
    assert!(!enc.is_null(), "nrq_enc_create(oh) failed at K={}", k);

    let max_rep = k + 4;
    let rep_pool = AlignedBuf::new_zeroed((max_rep as usize) * (S_OH as usize));
    let ok = unsafe { nrq_ffi::nrq_enc_cold(enc, msg.ptr, max_rep, rep_pool.ptr) };
    assert_eq!(ok, 1, "nrq_enc_cold(oh) failed at K={}", k);
    unsafe { nrq_ffi::nrq_enc_destroy(enc) };

    let dec = unsafe { nrq_ffi::nrq_dec_create(k, S_OH, 4) };
    assert!(!dec.is_null(), "nrq_dec_create(oh) failed at K={}", k);

    let rx_cap = (k + 4) as usize;
    let rx_buf = AlignedBuf::new_zeroed(rx_cap * (S_OH as usize));
    let mut out = AlignedBuf::new_zeroed(msg_bytes);

    let start = Instant::now();
    let mut ok0 = 0u32;
    let mut ok1 = 0u32;
    let mut ok2 = 0u32;
    let mut done = 0u32;

    for trial in 0..max_trials {
        if done >= 3 && start.elapsed().as_secs_f64() >= 12.0 {
            break;
        }
        let rx_ids = generate_rx_ids(k, loss_pct, 4, trial);
        for (i, &id) in rx_ids.iter().enumerate() {
            let src = if id < k {
                unsafe { msg.ptr.add((id as usize) * (S_OH as usize)) }
            } else {
                unsafe { rep_pool.ptr.add(((id - k) as usize) * (S_OH as usize)) }
            };
            unsafe {
                ptr::copy_nonoverlapping(src, rx_buf.ptr.add(i * (S_OH as usize)), S_OH as usize);
            }
        }

        out.fill(0xA5);
        if unsafe {
            nrq_ffi::nrq_dec_try_exact_oh(
                dec,
                rx_ids.as_ptr(),
                rx_buf.ptr,
                rx_ids.len() as u32,
                0,
                out.ptr,
            )
        } == 1
        {
            assert_eq!(out.as_slice(), msg.as_slice(), "nanorq K+0 mismatch!");
            ok0 += 1;
            ok1 += 1;
            ok2 += 1;
        } else {
            out.fill(0xA5);
            if unsafe {
                nrq_ffi::nrq_dec_try_exact_oh(
                    dec,
                    rx_ids.as_ptr(),
                    rx_buf.ptr,
                    rx_ids.len() as u32,
                    1,
                    out.ptr,
                )
            } == 1
            {
                assert_eq!(out.as_slice(), msg.as_slice(), "nanorq K+1 mismatch!");
                ok1 += 1;
                ok2 += 1;
            } else {
                out.fill(0xA5);
                if unsafe {
                    nrq_ffi::nrq_dec_try_exact_oh(
                        dec,
                        rx_ids.as_ptr(),
                        rx_buf.ptr,
                        rx_ids.len() as u32,
                        2,
                        out.ptr,
                    )
                } == 1
                {
                    assert_eq!(out.as_slice(), msg.as_slice(), "nanorq K+2 mismatch!");
                    ok2 += 1;
                }
            }
        }
        done += 1;
    }

    unsafe { nrq_ffi::nrq_dec_destroy(dec) };
    let d = done.max(1) as f64;
    OverheadStats {
        succ_k0_pct: 100.0 * (ok0 as f64) / d,
        succ_k1_pct: 100.0 * (ok1 as f64) / d,
        succ_k2_pct: 100.0 * (ok2 as f64) / d,
        trials: done,
    }
}

// ============================================================================
// Result Row Struct (Strictly Honest End-to-End Cold Encode & Full Decode!)
// ============================================================================

struct ShootoutRow {
    codec: &'static str,
    codec_version: &'static str,
    isa: String,
    k: u32,
    s: u32,
    loss_pct: u32,
    status: &'static str,
    reps: usize,
    cold_enc_gbs: f64,
    full_dec_gbs: f64,
    batch_emit_gbs: f64,
    enc_ram_x: f64,
    dec_ram_x: f64,
    enc_ram_bytes: u64,
    dec_ram_bytes: u64,
    extra_pkts_used: u32,
    oh: OverheadStats,
    verified: bool,
    hot_alloc: u64,
}

impl ShootoutRow {
    fn unsupported(
        codec: &'static str,
        codec_version: &'static str,
        isa: String,
        k: u32,
        s: u32,
        loss_pct: u32,
        status: &'static str,
    ) -> Self {
        Self {
            codec,
            codec_version,
            isa,
            k,
            s,
            loss_pct,
            status,
            reps: 0,
            cold_enc_gbs: 0.0,
            full_dec_gbs: 0.0,
            batch_emit_gbs: 0.0,
            enc_ram_x: 0.0,
            dec_ram_x: 0.0,
            enc_ram_bytes: 0,
            dec_ram_bytes: 0,
            extra_pkts_used: 0,
            oh: OverheadStats {
                succ_k0_pct: 0.0,
                succ_k1_pct: 0.0,
                succ_k2_pct: 0.0,
                trials: 0,
            },
            verified: false,
            hot_alloc: 0,
        }
    }
}

// ============================================================================
// Codec 1: Wirehair V3 (WIREHAIR_3.0)
// ============================================================================

fn emit_wh3_chunked(
    enc: *const WirehairV3Encoder,
    k: u32,
    start_offset: u32,
    count: u32,
    s: u32,
    batch_buf: &mut AlignedBuf,
) {
    let mut done = 0u32;
    while done < count {
        let chunk = (count - done).min(BATCH_CAP);
        wh3_check(
            unsafe {
                wirehair_v3_encoder_emit_range(
                    enc,
                    k + start_offset + done,
                    chunk,
                    batch_buf.ptr.cast(),
                    s as usize,
                )
            },
            "emit_range",
            k,
        );
        done += chunk;
    }
}

fn bench_wirehair_v3(
    k: u32,
    s: u32,
    loss_pct: u32,
    msg: &AlignedBuf,
    rx_ids: &[u32],
    oh: OverheadStats,
    target_reps: usize,
    phase_budget: f64,
) -> ShootoutRow {
    let isa = wh3_active_isa();
    let msg_bytes = (k as u64) * (s as u64);
    let mem_avail = read_mem_available_bytes();
    if msg_bytes.saturating_mul(4) > (mem_avail * 4) / 5 {
        return ShootoutRow::unsupported(
            "wirehair_v3",
            "WIREHAIR_3.0",
            isa,
            k,
            s,
            loss_pct,
            "SKIPPED_LOW_RAM",
        );
    }

    let n_rep_emit = ((k as u64 * loss_pct as u64) / 100).max(1) as u32;
    let emit_cnt = k.min(BATCH_CAP);
    let last_chunk_start = ((n_rep_emit - 1) / BATCH_CAP) * BATCH_CAP;
    let last_chunk_cnt = n_rep_emit - last_chunk_start;

    let mut desc = WirehairV3Descriptor {
        magic: [0; 4],
        encoding_version: 0,
        profile_id: 0,
        message_bytes: 0,
        block_bytes: 0,
        seed: 0,
    };
    wh3_check(
        unsafe { wirehair_v3_descriptor_init(&mut desc, 0, msg_bytes, s, WH3_SEED) },
        "descriptor_init",
        k,
    );

    let eopts = WirehairV3EncoderOptions::default();
    let mut ereq = WirehairV3Requirements::default();
    wh3_check(
        unsafe { wirehair_v3_encoder_requirements(&desc, &eopts, &mut ereq) },
        "encoder_requirements",
        k,
    );

    let enc_ram_bytes = msg_bytes + ereq.arena_bytes;
    let enc_ram_x = (enc_ram_bytes as f64) / (msg_bytes as f64);

    // Scope encoder arena so it is freed BEFORE allocating giant decoder arenas!
    let (cold_sec, emit_sec, reps_enc, rx_pkts, enc_hot_allocs) = {
        let earena = AlignedBuf::new_zeroed(ereq.arena_bytes as usize);
        let mut enc: *mut WirehairV3Encoder = ptr::null_mut();
        wh3_check(
            unsafe {
                wirehair_v3_encoder_init(
                    &desc,
                    msg.ptr as *const c_void,
                    &eopts,
                    earena.ptr as *mut c_void,
                    earena.len,
                    &mut enc,
                )
            },
            "encoder_init(setup)",
            k,
        );

        let rx_cap = rx_ids.len();
        let rx_pkts = AlignedBuf::new_zeroed(rx_cap * (s as usize));
        for (i, &id) in rx_ids.iter().enumerate() {
            let mut plen = 0u32;
            wh3_check(
                unsafe {
                    wirehair_v3_encoder_emit_packet(
                        enc,
                        id,
                        rx_pkts.ptr.add(i * (s as usize)) as *mut c_void,
                        s,
                        &mut plen,
                    )
                },
                "emit_packet(setup)",
                k,
            );
            assert_eq!(plen, s);
        }

        let ref_single = AlignedBuf::new_zeroed(s as usize);
        let mut ref_emit = Vec::with_capacity(emit_cnt as usize);
        for i in 0..emit_cnt {
            let mut plen = 0u32;
            wh3_check(
                unsafe {
                    wirehair_v3_encoder_emit_repair(
                        enc,
                        k + i,
                        ref_single.ptr as *mut c_void,
                        s,
                        &mut plen,
                    )
                },
                "emit_repair(ref)",
                k,
            );
            assert_eq!(plen, s);
            ref_emit.push(digest_packet(ref_single.as_slice()));
        }
        let mut ref_last = Vec::with_capacity(last_chunk_cnt as usize);
        for i in 0..last_chunk_cnt {
            let mut plen = 0u32;
            wh3_check(
                unsafe {
                    wirehair_v3_encoder_emit_repair(
                        enc,
                        k + last_chunk_start + i,
                        ref_single.ptr as *mut c_void,
                        s,
                        &mut plen,
                    )
                },
                "emit_repair(ref_last)",
                k,
            );
            assert_eq!(plen, s);
            ref_last.push(digest_packet(ref_single.as_slice()));
        }

        let mut batch_buf = AlignedBuf::new_zeroed((BATCH_CAP as usize) * (s as usize));
        let mut total_hot_allocs = 0u64;

        // 1. Full End-to-End Cold Encode: fresh encoder_init + emit_range(n_rep_emit)
        let (cold_sec, cold_reps) = time_adaptive(target_reps, phase_budget, true, |it| {
            let poison = (0xC1u32 ^ (it as u32)) as u8;
            unsafe {
                ptr::write_bytes(batch_buf.ptr, poison, (last_chunk_cnt as usize) * (s as usize));
            }
            let guard = AllocTrackerGuard::start();
            let t0 = Instant::now();
            let mut c_enc: *mut WirehairV3Encoder = ptr::null_mut();
            wh3_check(
                unsafe {
                    wirehair_v3_encoder_init(
                        &desc,
                        msg.ptr as *const c_void,
                        &eopts,
                        earena.ptr as *mut c_void,
                        earena.len,
                        &mut c_enc,
                    )
                },
                "encoder_init(cold)",
                k,
            );
            emit_wh3_chunked(
                c_enc,
                k,
                0,
                n_rep_emit,
                s,
                &mut batch_buf,
            );
            let dt = t0.elapsed().as_secs_f64();
            let (_, allocs) = guard.finish();
            total_hot_allocs += allocs;
            enc = c_enc;

            for i in 0..(last_chunk_cnt as usize) {
                let sl = &batch_buf.as_slice()[i * (s as usize)..(i + 1) * (s as usize)];
                assert_eq!(digest_packet(sl), ref_last[i], "WH3 cold_enc digest mismatch");
            }
            dt
        });

        // 2. Secondary metric: Batch Repair Emit (`min(K, 4096)` repairs)
        let (emit_sec, _) = time_adaptive(target_reps, phase_budget, true, |it| {
            let poison = (0xE3u32 ^ (it as u32)) as u8;
            unsafe {
                ptr::write_bytes(batch_buf.ptr, poison, (emit_cnt as usize) * (s as usize));
            }
            let guard = AllocTrackerGuard::start();
            let t0 = Instant::now();
            emit_wh3_chunked(
                enc,
                k,
                0,
                emit_cnt,
                s,
                &mut batch_buf,
            );
            let dt = t0.elapsed().as_secs_f64();
            let (_, allocs) = guard.finish();
            total_hot_allocs += allocs;

            for i in 0..(emit_cnt as usize) {
                let sl = &batch_buf.as_slice()[i * (s as usize)..(i + 1) * (s as usize)];
                assert_eq!(digest_packet(sl), ref_emit[i], "WH3 batch_emit digest mismatch");
            }
            dt
        });

        (cold_sec, emit_sec, cold_reps, rx_pkts, total_hot_allocs)
    };

    // 3. Full End-to-End Decode: fresh decoder_init + ingest K (+ extra if NeedMore) + try_decode
    let mut out = AlignedBuf::new_zeroed(msg_bytes as usize);
    let dopts = WirehairV3DecoderOptions {
        max_extra_repairs: MAX_EXTRA_REPAIRS,
        isa_override: WirehairV3Isa_Auto,
        external_output_buf: out.ptr as *mut c_void,
        external_output_bytes: msg_bytes,
        ..Default::default()
    };
    let mut dreq = WirehairV3Requirements::default();
    wh3_check(
        unsafe { wirehair_v3_decoder_requirements(&desc, &dopts, &mut dreq) },
        "decoder_requirements",
        k,
    );
    let darena = AlignedBuf::new_zeroed(dreq.arena_bytes as usize);

    let dec_ram_bytes = msg_bytes + dreq.arena_bytes;
    let dec_ram_x = (dec_ram_bytes as f64) / (msg_bytes as f64);

    let mut dec_hot_allocs = 0u64;
    let mut extra_used = 0u32;
    let rx_cap = rx_ids.len();

    let (dec_sec, dec_reps) = time_adaptive(target_reps, phase_budget, false, |it| {
        out.fill((0xA5u32 ^ (it as u32)) as u8);
        let guard = AllocTrackerGuard::start();
        let t0 = Instant::now();
        let mut dec: *mut WirehairV3Decoder = ptr::null_mut();
        wh3_check(
            unsafe {
                wirehair_v3_decoder_init(
                    &desc,
                    &dopts,
                    darena.ptr as *mut c_void,
                    darena.len,
                    &mut dec,
                )
            },
            "decoder_init",
            k,
        );

        for i in 0..(k as usize) {
            let mut sl = 0u32;
            let mut p: *mut c_void = ptr::null_mut();
            let mut cap = 0u32;
            wh3_check(
                unsafe { wirehair_v3_decoder_reserve_slot(dec, &mut sl, &mut p, &mut cap) },
                "reserve_slot",
                k,
            );
            assert!(cap >= s);
            unsafe {
                ptr::copy_nonoverlapping(
                    rx_pkts.ptr.add(i * (s as usize)),
                    p as *mut u8,
                    s as usize,
                );
            }
            wh3_check_ingest(
                unsafe { wirehair_v3_decoder_commit_slot(dec, sl, rx_ids[i], s) },
                "commit_slot",
                k,
            );
        }

        let mut dres = unsafe { wirehair_v3_decoder_try_decode(dec) };
        let mut idx = k as usize;
        while dres == WirehairV3_NeedMore && idx < rx_cap {
            let mut sl = 0u32;
            let mut p: *mut c_void = ptr::null_mut();
            let mut cap = 0u32;
            wh3_check(
                unsafe { wirehair_v3_decoder_reserve_slot(dec, &mut sl, &mut p, &mut cap) },
                "reserve_slot(extra)",
                k,
            );
            assert!(cap >= s);
            unsafe {
                ptr::copy_nonoverlapping(
                    rx_pkts.ptr.add(idx * (s as usize)),
                    p as *mut u8,
                    s as usize,
                );
            }
            wh3_check_ingest(
                unsafe { wirehair_v3_decoder_commit_slot(dec, sl, rx_ids[idx], s) },
                "commit_slot(extra)",
                k,
            );
            idx += 1;
            dres = unsafe { wirehair_v3_decoder_try_decode(dec) };
        }
        let dt = t0.elapsed().as_secs_f64();
        let (_, allocs) = guard.finish();
        dec_hot_allocs += allocs;

        wh3_check(dres, "decoder_try_decode", k);
        extra_used = (idx - k as usize) as u32;
        assert_eq!(
            out.as_slice(),
            msg.as_slice(),
            "FATAL: Wirehair V3 decode byte mismatch at K={} S={}",
            k,
            s
        );
        dt
    });

    let total_hot_allocs = enc_hot_allocs + dec_hot_allocs;
    assert_eq!(
        total_hot_allocs, 0,
        "FATAL: Rust-side hot allocation detected during Wirehair V3 benchmark!"
    );

    ShootoutRow {
        codec: "wirehair_v3",
        codec_version: "WIREHAIR_3.0",
        isa,
        k,
        s,
        loss_pct,
        status: "OK",
        reps: reps_enc.min(dec_reps),
        cold_enc_gbs: (msg_bytes as f64 / 1e9) / cold_sec,
        full_dec_gbs: (msg_bytes as f64 / 1e9) / dec_sec,
        batch_emit_gbs: ((emit_cnt as f64 * s as f64) / 1e9) / emit_sec,
        enc_ram_x,
        dec_ram_x,
        enc_ram_bytes,
        dec_ram_bytes,
        extra_pkts_used: extra_used,
        oh,
        verified: true,
        hot_alloc: total_hot_allocs,
    }
}

// ============================================================================
// Codec 2: cberner/raptorq @ 3bec7755fe01c9ad232355838d4a9cc56ca8f386
// ============================================================================

fn emit_raptorq_chunked(enc: &SourceBlockEncoder, n_rep_emit: u32) -> Vec<EncodingPacket> {
    let mut done = 0u32;
    let mut last_chunk = Vec::new();
    while done < n_rep_emit {
        let chunk = (n_rep_emit - done).min(BATCH_CAP);
        last_chunk = enc.repair_packets(done, chunk);
        done += chunk;
    }
    last_chunk
}

fn bench_raptorq_rust(
    k: u32,
    s: u32,
    loss_pct: u32,
    msg: &AlignedBuf,
    rx_ids: &[u32],
    oh: OverheadStats,
    target_reps: usize,
    phase_budget: f64,
) -> ShootoutRow {
    let isa = raptorq_active_isa();
    if k > RFC6330_MAX_K {
        return ShootoutRow::unsupported(
            "raptorq_rust",
            "cberner/raptorq@3bec7755",
            isa,
            k,
            s,
            loss_pct,
            "UNSUPPORTED_RFC6330_K_MAX",
        );
    }
    if s > RFC6330_MAX_U16_T {
        return ShootoutRow::unsupported(
            "raptorq_rust",
            "cberner/raptorq@3bec7755",
            isa,
            k,
            s,
            loss_pct,
            "UNSUPPORTED_RFC6330_U16_T",
        );
    }

    let msg_bytes = (k as u64) * (s as u64);
    let mem_avail = read_mem_available_bytes();
    if msg_bytes.saturating_mul(6) > (mem_avail * 4) / 5 {
        return ShootoutRow::unsupported(
            "raptorq_rust",
            "cberner/raptorq@3bec7755",
            isa,
            k,
            s,
            loss_pct,
            "SKIPPED_LOW_RAM",
        );
    }

    let oti = ObjectTransmissionInformation::new(msg_bytes, s as u16, 1, 1, 1);
    let n_rep_emit = ((k as u64 * loss_pct as u64) / 100).max(1) as u32;
    let emit_cnt = k.min(BATCH_CAP);

    // Scope setup encoder: measures enc_ram_bytes, builds reference digests + rx_raw_pkts,
    // and runs Batch Repair Emit BEFORE dropping encoder so giant decoders don't overlap!
    let (enc_ram_bytes, emit_sec, ref_last, rx_raw_pkts) = {
        let guard = AllocTrackerGuard::start();
        let plan = SourceBlockEncodingPlan::generate(k as u16);
        let enc = SourceBlockEncoder::with_encoding_plan(0, &oti, msg.as_slice(), &plan);
        let _probe = enc.repair_packets(0, 1);
        let (peak_enc_alloc, _) = guard.finish();
        drop(_probe);
        drop(plan);

        let enc_ram_bytes = msg_bytes + peak_enc_alloc;

        let emit_pkts = enc.repair_packets(0, emit_cnt);
        let ref_emit: Vec<PktDigest> = emit_pkts.iter().map(|p| digest_packet(p.data())).collect();
        drop(emit_pkts);

        let last_chunk_start = ((n_rep_emit - 1) / BATCH_CAP) * BATCH_CAP;
        let last_chunk_cnt = n_rep_emit - last_chunk_start;
        let last_pkts = enc.repair_packets(last_chunk_start, last_chunk_cnt);
        let ref_last: Vec<PktDigest> = last_pkts.iter().map(|p| digest_packet(p.data())).collect();
        drop(last_pkts);

        // Secondary metric: Batch Repair Emit (`min(K, 4096)` repairs)
        let (emit_sec, _) = time_adaptive(target_reps, phase_budget, true, |_| {
            let t0 = Instant::now();
            let pkts = enc.repair_packets(0, emit_cnt);
            let dt = t0.elapsed().as_secs_f64();

            assert_eq!(pkts.len(), ref_emit.len());
            for (pkt, &exp) in pkts.iter().zip(ref_emit.iter()) {
                assert_eq!(digest_packet(pkt.data()), exp, "raptorq batch_emit digest mismatch");
            }
            dt
        });

        let max_rep_needed = rx_ids
            .iter()
            .filter(|&&id| id >= k)
            .map(|&id| id - k + 1)
            .max()
            .unwrap_or(0);
        let mut rx_raw = AlignedBuf::new_zeroed(rx_ids.len() * (s as usize));
        let mut rep_by_idx: HashMap<u32, usize> = HashMap::new();
        for (pos, &id) in rx_ids.iter().enumerate() {
            if id < k {
                let src = &msg.as_slice()
                    [(id as usize) * (s as usize)..((id as usize) + 1) * (s as usize)];
                rx_raw.as_mut_slice()[pos * (s as usize)..(pos + 1) * (s as usize)]
                    .copy_from_slice(src);
            } else {
                rep_by_idx.insert(id - k, pos);
            }
        }
        let mut rdone = 0u32;
        while rdone < max_rep_needed {
            let chunk = (max_rep_needed - rdone).min(BATCH_CAP);
            let pkts = enc.repair_packets(rdone, chunk);
            for (ci, pkt) in pkts.into_iter().enumerate() {
                let r_id = rdone + ci as u32;
                if let Some(&pos) = rep_by_idx.get(&r_id) {
                    rx_raw.as_mut_slice()[pos * (s as usize)..(pos + 1) * (s as usize)]
                        .copy_from_slice(pkt.data());
                }
            }
            rdone += chunk;
        }

        (enc_ram_bytes, emit_sec, ref_last, rx_raw)
    };
    let enc_ram_x = (enc_ram_bytes as f64) / (msg_bytes as f64);

    // 1. Full End-to-End Cold Encode: explicit SourceBlockEncodingPlan::generate(K) +
    //    SourceBlockEncoder::with_encoding_plan + emit n_rep_emit repairs
    //    (bypasses cberner/raptorq's static global plan cache inside SourceBlockEncoder::new!)
    let (cold_sec, cold_reps) = time_adaptive(target_reps, phase_budget, true, |_| {
        let t0 = Instant::now();
        let cold_plan = SourceBlockEncodingPlan::generate(k as u16);
        let enc = SourceBlockEncoder::with_encoding_plan(0, &oti, msg.as_slice(), &cold_plan);
        let last = emit_raptorq_chunked(&enc, n_rep_emit);
        let dt = t0.elapsed().as_secs_f64();

        assert_eq!(last.len(), ref_last.len());
        for (pkt, &exp) in last.iter().zip(ref_last.iter()) {
            assert_eq!(digest_packet(pkt.data()), exp, "raptorq cold_enc digest mismatch");
        }
        dt
    });

    let build_rx_packets = |count: usize| -> Vec<EncodingPacket> {
        let mut v = Vec::with_capacity(count);
        let raw = rx_raw_pkts.as_slice();
        for i in 0..count {
            let id = rx_ids[i];
            let payload = raw[i * (s as usize)..(i + 1) * (s as usize)].to_vec();
            v.push(EncodingPacket::new(PayloadId::new(0, id), payload));
        }
        v
    };

    // Measure peak decoder RAM (received packets + solver + output Vec) & warm up decoder caches
    let (dec_ram_bytes, mut extra_used) = {
        let guard = AllocTrackerGuard::start();
        let mut pkts = build_rx_packets(rx_ids.len());
        let mut dec = SourceBlockDecoder::new(0, &oti, msg_bytes);
        let mut res = dec.decode(pkts.drain(..(k as usize)));
        let mut extra = 0u32;
        let mut rem = pkts.into_iter();
        while res.is_none() {
            let next_pkt = rem
                .next()
                .expect("raptorq failed to converge within MAX_EXTRA_REPAIRS");
            extra += 1;
            res = dec.decode(std::iter::once(next_pkt));
        }
        let recovered = res.unwrap();
        let (peak_dec_alloc, _) = guard.finish();
        assert_eq!(
            recovered.as_slice(),
            msg.as_slice(),
            "FATAL: raptorq decode byte mismatch at K={} S={}",
            k,
            s
        );
        let unused_pkts = (rx_ids.len() - (k as usize) - (extra as usize)) as u64 * (s as u64);
        let tight_dec_ram = peak_dec_alloc.saturating_sub(unused_pkts);
        (tight_dec_ram, extra)
    };
    let dec_ram_x = (dec_ram_bytes as f64) / (msg_bytes as f64);

    // 2. Full End-to-End Decode timing (packet Vec built outside timer; pre-warmed by RAM pass)
    let need_rx_count = ((k as usize) + (extra_used as usize) + 2).min(rx_ids.len());
    let (dec_sec, dec_reps) = time_adaptive(target_reps, phase_budget, true, |_| {
        let mut pkts = build_rx_packets(need_rx_count);
        let t0 = Instant::now();
        let mut dec = SourceBlockDecoder::new(0, &oti, msg_bytes);
        let mut res = dec.decode(pkts.drain(..(k as usize)));
        let mut extra = 0u32;
        let mut rem = pkts.into_iter();
        while res.is_none() {
            let next_pkt = rem.next().expect("raptorq decode failed to converge");
            extra += 1;
            res = dec.decode(std::iter::once(next_pkt));
        }
        let recovered = res.unwrap();
        let dt = t0.elapsed().as_secs_f64();

        extra_used = extra;
        assert_eq!(
            recovered.as_slice(),
            msg.as_slice(),
            "FATAL: raptorq decode byte mismatch at K={} S={}",
            k,
            s
        );
        dt
    });

    ShootoutRow {
        codec: "raptorq_rust",
        codec_version: "cberner/raptorq@3bec7755",
        isa,
        k,
        s,
        loss_pct,
        status: "OK",
        reps: cold_reps.min(dec_reps),
        cold_enc_gbs: (msg_bytes as f64 / 1e9) / cold_sec,
        full_dec_gbs: (msg_bytes as f64 / 1e9) / dec_sec,
        batch_emit_gbs: ((emit_cnt as f64 * s as f64) / 1e9) / emit_sec,
        enc_ram_x,
        dec_ram_x,
        enc_ram_bytes,
        dec_ram_bytes,
        extra_pkts_used: extra_used,
        oh,
        verified: true,
        hot_alloc: 0,
    }
}

// ============================================================================
// Codec 3: ursoid-tech/nanorq @ 873ce1827ab3c8941a37a2bb98a0f1ad19f129ed
// ============================================================================

#[cfg(has_nanorq)]
fn emit_nanorq_chunked(
    enc: *mut nrq_ffi::NrqEncCtx,
    start_offset: u32,
    count: u32,
    batch_buf: &mut AlignedBuf,
) {
    let mut done = 0u32;
    while done < count {
        let chunk = (count - done).min(BATCH_CAP);
        let ok = unsafe {
            nrq_ffi::nrq_enc_emit_batch(enc, start_offset + done, chunk, batch_buf.ptr)
        };
        assert_eq!(ok, 1, "nrq_enc_emit_batch failed");
        done += chunk;
    }
}

#[cfg(has_nanorq)]
fn bench_nanorq_c(
    k: u32,
    s: u32,
    loss_pct: u32,
    msg: &AlignedBuf,
    rx_ids: &[u32],
    oh: OverheadStats,
    target_reps: usize,
    phase_budget: f64,
) -> ShootoutRow {
    let isa = nrq_ffi::active_isa();
    if k > RFC6330_MAX_K {
        return ShootoutRow::unsupported(
            "nanorq_c",
            "ursoid-tech/nanorq@873ce182",
            isa,
            k,
            s,
            loss_pct,
            "UNSUPPORTED_RFC6330_K_MAX",
        );
    }

    let msg_bytes = (k as u64) * (s as u64);
    let mem_avail = read_mem_available_bytes();
    if msg_bytes.saturating_mul(4) > (mem_avail * 4) / 5 {
        return ShootoutRow::unsupported(
            "nanorq_c",
            "ursoid-tech/nanorq@873ce182",
            isa,
            k,
            s,
            loss_pct,
            "SKIPPED_LOW_RAM",
        );
    }

    let n_rep_emit = ((k as u64 * loss_pct as u64) / 100).max(1) as u32;
    let emit_cnt = k.min(BATCH_CAP);
    let last_chunk_start = ((n_rep_emit - 1) / BATCH_CAP) * BATCH_CAP;
    let last_chunk_cnt = n_rep_emit - last_chunk_start;

    let (cold_sec, emit_sec, reps_enc, enc_ram_bytes, rx_pkts) = {
        let enc = unsafe { nrq_ffi::nrq_enc_create(k, s) };
        assert!(!enc.is_null(), "nrq_enc_create failed at K={} S={}", k, s);

        let mut batch_buf = AlignedBuf::new_zeroed((BATCH_CAP as usize) * (s as usize));
        let ok = unsafe { nrq_ffi::nrq_enc_cold(enc, msg.ptr, 0, ptr::null_mut()) };
        assert_eq!(ok, 1, "nrq_enc_cold(setup) failed at K={}", k);
        let enc_ram_bytes = msg_bytes + unsafe { nrq_ffi::nrq_enc_ram_bytes(enc) };

        let ok = unsafe { nrq_ffi::nrq_enc_emit_batch(enc, 0, emit_cnt, batch_buf.ptr) };
        assert_eq!(ok, 1);
        let mut ref_emit = Vec::with_capacity(emit_cnt as usize);
        for i in 0..(emit_cnt as usize) {
            ref_emit.push(digest_packet(
                &batch_buf.as_slice()[i * (s as usize)..(i + 1) * (s as usize)],
            ));
        }

        let ok = unsafe {
            nrq_ffi::nrq_enc_emit_batch(enc, last_chunk_start, last_chunk_cnt, batch_buf.ptr)
        };
        assert_eq!(ok, 1);
        let mut ref_last = Vec::with_capacity(last_chunk_cnt as usize);
        for i in 0..(last_chunk_cnt as usize) {
            ref_last.push(digest_packet(
                &batch_buf.as_slice()[i * (s as usize)..(i + 1) * (s as usize)],
            ));
        }

        let mut rx_pkts = AlignedBuf::new_zeroed(rx_ids.len() * (s as usize));
        let single_rep = AlignedBuf::new_zeroed(s as usize);
        for (pos, &id) in rx_ids.iter().enumerate() {
            if id < k {
                let src = &msg.as_slice()
                    [(id as usize) * (s as usize)..((id as usize) + 1) * (s as usize)];
                rx_pkts.as_mut_slice()[pos * (s as usize)..(pos + 1) * (s as usize)]
                    .copy_from_slice(src);
            } else {
                let ok = unsafe { nrq_ffi::nrq_enc_emit_batch(enc, id - k, 1, single_rep.ptr) };
                assert_eq!(ok, 1);
                rx_pkts.as_mut_slice()[pos * (s as usize)..(pos + 1) * (s as usize)]
                    .copy_from_slice(single_rep.as_slice());
            }
        }

        // 1. Full End-to-End Cold Encode: prepare + precalculate + place + solve + emit repairs
        let (cold_sec, cold_reps) = time_adaptive(target_reps, phase_budget, true, |it| {
            let poison = (0xC1u32 ^ (it as u32)) as u8;
            unsafe {
                ptr::write_bytes(batch_buf.ptr, poison, (last_chunk_cnt as usize) * (s as usize));
            }
            let t0 = Instant::now();
            if n_rep_emit <= BATCH_CAP {
                let ok = unsafe { nrq_ffi::nrq_enc_cold(enc, msg.ptr, n_rep_emit, batch_buf.ptr) };
                assert_eq!(ok, 1, "nrq_enc_cold failed");
            } else {
                let ok = unsafe { nrq_ffi::nrq_enc_cold(enc, msg.ptr, 0, ptr::null_mut()) };
                assert_eq!(ok, 1, "nrq_enc_cold failed");
                emit_nanorq_chunked(enc, 0, n_rep_emit, &mut batch_buf);
            }
            let dt = t0.elapsed().as_secs_f64();

            for i in 0..(last_chunk_cnt as usize) {
                let sl = &batch_buf.as_slice()[i * (s as usize)..(i + 1) * (s as usize)];
                assert_eq!(digest_packet(sl), ref_last[i], "nanorq cold_enc digest mismatch");
            }
            dt
        });

        // 2. Secondary metric: Batch Repair Emit (`min(K, 4096)` repairs)
        let (emit_sec, _) = time_adaptive(target_reps, phase_budget, true, |it| {
            let poison = (0xE3u32 ^ (it as u32)) as u8;
            unsafe {
                ptr::write_bytes(batch_buf.ptr, poison, (emit_cnt as usize) * (s as usize));
            }
            let t0 = Instant::now();
            emit_nanorq_chunked(enc, 0, emit_cnt, &mut batch_buf);
            let dt = t0.elapsed().as_secs_f64();

            for i in 0..(emit_cnt as usize) {
                let sl = &batch_buf.as_slice()[i * (s as usize)..(i + 1) * (s as usize)];
                assert_eq!(digest_packet(sl), ref_emit[i], "nanorq batch_emit digest mismatch");
            }
            dt
        });

        unsafe { nrq_ffi::nrq_enc_destroy(enc) };
        (cold_sec, emit_sec, cold_reps, enc_ram_bytes, rx_pkts)
    };
    let enc_ram_x = (enc_ram_bytes as f64) / (msg_bytes as f64);

    // 3. Full End-to-End Decode: generate + patch + precalculate + place + solve + recover full output
    let dec = unsafe { nrq_ffi::nrq_dec_create(k, s, MAX_EXTRA_REPAIRS) };
    assert!(!dec.is_null(), "nrq_dec_create failed at K={} S={}", k, s);
    let mut out = AlignedBuf::new_zeroed(msg_bytes as usize);
    let mut extra_used = 0u32;
    let mut dec_arena_bytes = 0u64;

    let (dec_sec, dec_reps) = time_adaptive(target_reps, phase_budget, false, |it| {
        out.fill((0xA5u32 ^ (it as u32)) as u8);
        let t0 = Instant::now();
        let ok = unsafe {
            nrq_ffi::nrq_dec_run(
                dec,
                rx_ids.as_ptr(),
                rx_pkts.ptr,
                rx_ids.len() as u32,
                out.ptr,
                &mut extra_used,
                &mut dec_arena_bytes,
            )
        };
        let dt = t0.elapsed().as_secs_f64();
        assert_eq!(ok, 1, "FATAL: nanorq_c decode failed at K={} S={}", k, s);
        assert_eq!(
            out.as_slice(),
            msg.as_slice(),
            "FATAL: nanorq_c decode byte mismatch at K={} S={}",
            k,
            s
        );
        dt
    });

    unsafe { nrq_ffi::nrq_dec_destroy(dec) };
    let dec_ram_bytes = msg_bytes + dec_arena_bytes;
    let dec_ram_x = (dec_ram_bytes as f64) / (msg_bytes as f64);

    ShootoutRow {
        codec: "nanorq_c",
        codec_version: "ursoid-tech/nanorq@873ce182",
        isa,
        k,
        s,
        loss_pct,
        status: "OK",
        reps: reps_enc.min(dec_reps),
        cold_enc_gbs: (msg_bytes as f64 / 1e9) / cold_sec,
        full_dec_gbs: (msg_bytes as f64 / 1e9) / dec_sec,
        batch_emit_gbs: ((emit_cnt as f64 * s as f64) / 1e9) / emit_sec,
        enc_ram_x,
        dec_ram_x,
        enc_ram_bytes,
        dec_ram_bytes,
        extra_pkts_used: extra_used,
        oh,
        verified: true,
        hot_alloc: 0,
    }
}

// ============================================================================
// CLI & Main Driver
// ============================================================================

fn parse_u32_list(val: &str) -> Vec<u32> {
    val.split(',')
        .filter(|s| !s.is_empty())
        .map(|s| s.trim().parse::<u32>().expect("invalid integer in CLI list"))
        .collect()
}

fn print_simd_probe(require_avx512_gfni: bool) {
    let wh3 = wh3_active_isa();
    let rq = raptorq_active_isa();
    #[cfg(has_nanorq)]
    let nrq = format!("{} (align={})", nrq_ffi::active_isa(), unsafe {
        nrq_ffi::nrq_oblas_align_size()
    });
    #[cfg(not(has_nanorq))]
    let nrq = "DISABLED".to_string();

    println!("=== Active SIMD Probe ===");
    println!("host:         {}", read_hostname());
    println!("cpu_model:    {}", read_cpu_model());
    println!("wirehair_v3:  {}", wh3);
    println!("raptorq_rust: {} (cberner/raptorq@3bec7755)", rq);
    println!("nanorq_c:     {} (ursoid-tech/nanorq@873ce182)", nrq);
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    println!(
        "x86_features: avx2={} avx512f={} avx512bw={} avx512vl={} gfni={}",
        std::is_x86_feature_detected!("avx2"),
        std::is_x86_feature_detected!("avx512f"),
        std::is_x86_feature_detected!("avx512bw"),
        std::is_x86_feature_detected!("avx512vl"),
        std::is_x86_feature_detected!("gfni"),
    );

    if require_avx512_gfni {
        assert_eq!(wh3, "AVX512_GFNI", "Wirehair V3 is NOT using AVX512_GFNI!");
        assert_eq!(rq, "AVX512_GFNI", "cberner/raptorq is NOT using AVX512_GFNI!");
        #[cfg(has_nanorq)]
        assert_eq!(
            nrq_ffi::active_isa(),
            "AVX512_GFNI",
            "nanorq_c is NOT using AVX512_GFNI!"
        );
        println!("PASS: All codecs verified on AVX512_GFNI!");
    }
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mut csv_path: Option<String> = None;
    let mut quick = false;
    let mut verify_simd_only = false;
    let mut require_avx512_gfni = false;
    let mut phase_budget = 25.0f64;
    let mut custom_ks = false;
    let mut custom_ss = false;

    let mut ks: Vec<u32> = vec![64, 256, 1024, 4096, 16384, 56403, 262144];
    let mut ss: Vec<u32> = vec![1408, 65472, 65536];
    let mut losses: Vec<u32> = vec![10, 50, 99];
    let mut codecs: Vec<String> = vec![
        "wirehair_v3".to_string(),
        "raptorq_rust".to_string(),
        #[cfg(has_nanorq)]
        "nanorq_c".to_string(),
    ];

    let mut i = 1usize;
    while i < args.len() {
        match args[i].as_str() {
            "--csv" => {
                i += 1;
                csv_path = Some(args[i].clone());
            }
            "--quick" => quick = true,
            "--verify-simd" => verify_simd_only = true,
            "--require-avx512-gfni" => require_avx512_gfni = true,
            "--phase-budget-secs" => {
                i += 1;
                phase_budget = args[i].parse().expect("invalid --phase-budget-secs");
            }
            "--only-k" => {
                i += 1;
                ks = parse_u32_list(&args[i]);
                custom_ks = true;
            }
            "--only-s" => {
                i += 1;
                ss = parse_u32_list(&args[i]);
                custom_ss = true;
            }
            "--only-loss" => {
                i += 1;
                losses = parse_u32_list(&args[i]);
            }
            "--only-codec" => {
                i += 1;
                codecs = args[i]
                    .split(',')
                    .filter(|s| !s.is_empty())
                    .map(|s| s.trim().to_string())
                    .collect();
            }
            other => {
                panic!(
                    "Unknown CLI flag: {}\nUsage: wh3_raptorq_shootout [--csv PATH] [--quick] [--verify-simd] [--require-avx512-gfni] [--phase-budget-secs N] [--only-k ...] [--only-s ...] [--only-loss ...] [--only-codec ...]",
                    other
                );
            }
        }
        i += 1;
    }

    print_simd_probe(require_avx512_gfni);
    if verify_simd_only {
        return;
    }

    let host = read_hostname();
    let cpu_model = read_cpu_model();

    let mut csv_writer = csv_path.as_ref().map(|p| {
        if let Some(parent) = std::path::Path::new(p).parent() {
            if !parent.as_os_str().is_empty() {
                let _ = std::fs::create_dir_all(parent);
            }
        }
        let f = File::create(p).expect("failed to create CSV file");
        let mut w = BufWriter::new(f);
        writeln!(
            w,
            "host,cpu_model,codec,codec_version,isa,K,S,loss_pct,status,reps,cold_enc_gbs,full_dec_gbs,batch_emit_gbs,enc_ram_x,dec_ram_x,enc_ram_bytes,dec_ram_bytes,extra_pkts_used,succ_k0_pct,succ_k1_pct,succ_k2_pct,oh_trials,verified,hot_alloc"
        )
        .unwrap();
        w.flush().unwrap();
        w
    });

    println!(
        "\n{:<13} {:>6} {:>6} {:>4} {:<10} {:>4} {:>9} {:>9} {:>9} {:>7} {:>7} {:>5} {:>16}",
        "codec", "K", "S", "loss", "status", "reps", "cold_enc", "full_dec", "emit_bat",
        "enc_xM", "dec_xM", "xtra", "K0/K1/K2(%)"
    );
    println!("{}", "-".repeat(116));

    // Cache overhead sweep results per (codec, K, loss_pct) since matrix rank is S-independent
    let mut oh_cache: HashMap<(String, u32, u32), OverheadStats> = HashMap::new();

    for &s in &ss {
        for &k in &ks {
            // In default matrix, S=65472 exists strictly for matched 3-codec ~64 KiB comparison
            // within RFC 6330's u16 T<=65535 & K<=56403 limits; K=262144 runs at S=1408 & S=65536.
            if !custom_ks && !custom_ss && s == 65_472 && k > RFC6330_MAX_K {
                continue;
            }

            let msg_bytes = (k as u64) * (s as u64);
            let target_reps = if quick {
                5
            } else if k >= 56_403 || msg_bytes >= (64 << 20) {
                5
            } else if k >= 16_384 || msg_bytes >= (8 << 20) {
                7
            } else {
                11
            };

            let msg = fill_message(k, s);

            for &loss_pct in &losses {
                let rx_ids = generate_rx_ids(k, loss_pct, MAX_EXTRA_REPAIRS, 0);

                for codec in &codecs {
                    let row = match codec.as_str() {
                        "wirehair_v3" => {
                            let oh = *oh_cache
                                .entry((codec.clone(), k, loss_pct))
                                .or_insert_with(|| sweep_overhead_wh3(k, loss_pct, quick));
                            bench_wirehair_v3(
                                k,
                                s,
                                loss_pct,
                                &msg,
                                &rx_ids,
                                oh,
                                target_reps,
                                phase_budget,
                            )
                        }
                        "raptorq_rust" => {
                            if k > RFC6330_MAX_K {
                                ShootoutRow::unsupported(
                                    "raptorq_rust",
                                    "cberner/raptorq@3bec7755",
                                    raptorq_active_isa(),
                                    k,
                                    s,
                                    loss_pct,
                                    "UNSUPPORTED_RFC6330_K_MAX",
                                )
                            } else if s > RFC6330_MAX_U16_T {
                                ShootoutRow::unsupported(
                                    "raptorq_rust",
                                    "cberner/raptorq@3bec7755",
                                    raptorq_active_isa(),
                                    k,
                                    s,
                                    loss_pct,
                                    "UNSUPPORTED_RFC6330_U16_T",
                                )
                            } else {
                                let oh = *oh_cache
                                    .entry((codec.clone(), k, loss_pct))
                                    .or_insert_with(|| sweep_overhead_raptorq(k, loss_pct, quick));
                                bench_raptorq_rust(
                                    k,
                                    s,
                                    loss_pct,
                                    &msg,
                                    &rx_ids,
                                    oh,
                                    target_reps,
                                    phase_budget,
                                )
                            }
                        }
                        #[cfg(has_nanorq)]
                        "nanorq_c" => {
                            if k > RFC6330_MAX_K {
                                ShootoutRow::unsupported(
                                    "nanorq_c",
                                    "ursoid-tech/nanorq@873ce182",
                                    nrq_ffi::active_isa(),
                                    k,
                                    s,
                                    loss_pct,
                                    "UNSUPPORTED_RFC6330_K_MAX",
                                )
                            } else {
                                let oh = *oh_cache
                                    .entry((codec.clone(), k, loss_pct))
                                    .or_insert_with(|| sweep_overhead_nanorq(k, loss_pct, quick));
                                bench_nanorq_c(
                                    k,
                                    s,
                                    loss_pct,
                                    &msg,
                                    &rx_ids,
                                    oh,
                                    target_reps,
                                    phase_budget,
                                )
                            }
                        }
                        other => panic!("Unsupported codec: {}", other),
                    };

                    if row.status == "OK" {
                        println!(
                            "{:<13} {:>6} {:>6} {:>3}% {:<10} {:>4} {:>9.3} {:>9.3} {:>9.3} {:>6.2}x {:>6.2}x {:>5} {:>5.1}/{:>5.1}/{:>5.1}",
                            row.codec,
                            row.k,
                            row.s,
                            row.loss_pct,
                            row.status,
                            row.reps,
                            row.cold_enc_gbs,
                            row.full_dec_gbs,
                            row.batch_emit_gbs,
                            row.enc_ram_x,
                            row.dec_ram_x,
                            row.extra_pkts_used,
                            row.oh.succ_k0_pct,
                            row.oh.succ_k1_pct,
                            row.oh.succ_k2_pct,
                        );
                    } else {
                        println!(
                            "{:<13} {:>6} {:>6} {:>3}% {:<26}",
                            row.codec, row.k, row.s, row.loss_pct, row.status
                        );
                    }

                    if let Some(ref mut w) = csv_writer {
                        writeln!(
                            w,
                            "{},{},{},{},{},{},{},{},{},{},{:.6},{:.6},{:.6},{:.6},{:.6},{},{},{},{:.2},{:.2},{:.2},{},{},{}",
                            host,
                            cpu_model,
                            row.codec,
                            row.codec_version,
                            row.isa,
                            row.k,
                            row.s,
                            row.loss_pct,
                            row.status,
                            row.reps,
                            row.cold_enc_gbs,
                            row.full_dec_gbs,
                            row.batch_emit_gbs,
                            row.enc_ram_x,
                            row.dec_ram_x,
                            row.enc_ram_bytes,
                            row.dec_ram_bytes,
                            row.extra_pkts_used,
                            row.oh.succ_k0_pct,
                            row.oh.succ_k1_pct,
                            row.oh.succ_k2_pct,
                            row.oh.trials,
                            if row.verified { 1 } else { 0 },
                            row.hot_alloc,
                        )
                        .unwrap();
                        w.flush().unwrap();
                    }
                }
            }
        }
    }

    if let Some(p) = csv_path {
        println!("\nWrote canonical shootout CSV to {}", p);
    }
}
