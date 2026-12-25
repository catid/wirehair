/*
    Copyright (c) 2012-2026 Christopher A. Taylor.  All rights reserved.

    Redistribution and use in source and binary forms, with or without
    modification, are permitted provided that the following conditions are met:

    * Redistributions of source code must retain the above copyright notice,
      this list of conditions and the following disclaimer.
    * Redistributions in binary form must reproduce the above copyright notice,
      this list of conditions and the following disclaimer in the documentation
      and/or other materials provided with the distribution.
    * Neither the name of Wirehair nor the names of its contributors may be
      used to endorse or promote products derived from this software without
      specific prior written permission.

    THIS SOFTWARE IS PROVIDED BY THE COPYRIGHT HOLDERS AND CONTRIBUTORS "AS IS"
    AND ANY EXPRESS OR IMPLIED WARRANTIES, INCLUDING, BUT NOT LIMITED TO, THE
    IMPLIED WARRANTIES OF MERCHANTABILITY AND FITNESS FOR A PARTICULAR PURPOSE
    ARE DISCLAIMED.  IN NO EVENT SHALL THE COPYRIGHT HOLDER OR CONTRIBUTORS BE
    LIABLE FOR ANY DIRECT, INDIRECT, INCIDENTAL, SPECIAL, EXEMPLARY, OR
    CONSEQUENTIAL DAMAGES (INCLUDING, BUT NOT LIMITED TO, PROCUREMENT OF
    SUBSTITUTE GOODS OR SERVICES; LOSS OF USE, DATA, OR PROFITS; OR BUSINESS
    INTERRUPTION) HOWEVER CAUSED AND ON ANY THEORY OF LIABILITY, WHETHER IN
    CONTRACT, STRICT LIABILITY, OR TORT (INCLUDING NEGLIGENCE OR OTHERWISE)
    ARISING IN ANY WAY OUT OF THE USE OF THIS SOFTWARE, EVEN IF ADVISED OF THE
    POSSIBILITY OF SUCH DAMAGE.
*/

#ifndef WIREHAIR_V3_H
#define WIREHAIR_V3_H

/*
    Wirehair V3.0 Public Strict-C99 Arena-Allocated Codec API (WIREHAIR_3.0)

    Every hot path executes strictly inside a caller-owned 64-byte-aligned
    arena with zero dynamic heap allocations (hot_alloc == 0).

    Unified Pure-Binary + 32/48-Row GF(2^64) Matrix-Pencil Architecture (K = 2 .. 262,144):
      - Zero GF(2^8) / GF(2^16) / GF(2^32) tables or Cauchy matrices anywhere.
      - Exact 6-symbol (K <= 1,024) / 5-symbol (K > 1,024) binary XOR packet supports + sparse binary LDPC
        precode + 3-bucket tag scatter.
      - Flat-CSR + DSU inactivation peeling + SWAR/M4RI 8x8 bit-panels + 32/48-row
        GF(2^64) (0x1B) Krylov companion-chain pencil (plus pure-binary S-TAIL Krylov
        for unpadded odd packet sizes >= 7 bytes).
      - Pc16 uses 16-bit indices when K <= 58,368, n <= 65,533 and
        K + s + extra <= 65,533. Pc32 uses 32-bit indices otherwise.
        Here n = K + s + h and extra is the decoder's repair allowance
        (zero for encoders and plans). Read regime from the requirements.

    Transport Framing & Integrity Contract:
      - Wirehair V3 is a pure erasure codec and does NOT embed a cryptographic MAC
        or CRC checksum inside descriptors or packet payloads.  Callers MUST carry
        `(profile_id, message_bytes, block_bytes, seed)` and packet payloads inside
        an authenticated or integrity-checked transport frame (e.g., AEAD / QUIC /
        DTLS / link-layer CRC).
*/

#include <stddef.h>
#include <stdint.h>

#if defined(WIREHAIR_STATIC)
    #define WIREHAIR_V3_EXPORT extern
#elif defined(WIREHAIR_BUILDING)
# if defined(WIREHAIR_DLL) && defined(_WIN32)
    #define WIREHAIR_V3_EXPORT __declspec(dllexport)
# elif defined(__GNUC__) || defined(__clang__)
    #define WIREHAIR_V3_EXPORT __attribute__((visibility("default")))
# else
    #define WIREHAIR_V3_EXPORT
# endif
#else
# if defined(WIREHAIR_DLL) && defined(_WIN32)
    #define WIREHAIR_V3_EXPORT __declspec(dllimport)
# else
    #define WIREHAIR_V3_EXPORT extern
# endif
#endif

#ifdef __cplusplus
extern "C" {
#endif

/*----------------------------------------------------------------------------*/
/* Constants & Profile Identifiers                                            */
/*----------------------------------------------------------------------------*/

#define WIREHAIR_V3_ENCODING_VERSION   1u
#define WIREHAIR_V3_DESCRIPTOR_BYTES   32u
#define WIREHAIR_V3_ARENA_ALIGNMENT    64u
#define WIREHAIR_V3_MIN_BLOCK_BYTES    7u
#define WIREHAIR_V3_MAX_BLOCK_BYTES    67108864u /* 64 MiB; plain literal so Swift imports it */
#define WIREHAIR_V3_MIN_BLOCKS         2u
#define WIREHAIR_V3_MAX_BLOCKS         262144u
#define WIREHAIR_V3_MAX_WORKERS        63u

/* Standard certified V3.0 wire profile ("WHV3K002": injective K-only PRF key packing
   over all valid (profile_id, seed, K) with 2 <= K <= 262,144 < 2^32 via
   effective_seed = seed ^ wh3_default_seed_offset(K), m0 = profile_id,
   m1 = (uint64_t)effective_seed | ((uint64_t)K << 32), with h = 48 in Regime D-lo
   and certified 0-overhead 0/1/2-loss (& small-K 3/4-loss) seed table). */
#define WIREHAIR_V3_PROFILE_DEFAULT ((uint64_t)0x574856334B303032ULL)

/*----------------------------------------------------------------------------*/
/* Result, Regime & Policy Enumerations (32-bit fixed width)                  */
/*----------------------------------------------------------------------------*/

#if defined(__cplusplus) && ((__cplusplus >= 201103L) || (defined(_MSC_VER) && (_MSC_VER >= 1800)))
#  define WIREHAIR_V3_ENUM_U32 : uint32_t
#else
#  define WIREHAIR_V3_ENUM_U32
#endif

typedef enum WirehairV3Result_t WIREHAIR_V3_ENUM_U32
{
    WirehairV3_Success            = 0,
    WirehairV3_NeedMore           = 1,
    WirehairV3_InvalidInput       = 2,
    WirehairV3_InvalidSize        = 3,
    WirehairV3_UnsupportedVersion = 4,
    WirehairV3_UnsupportedProfile = 5,
    WirehairV3_CorruptPayload     = 6,
    WirehairV3_BufferTooSmall     = 7,
    WirehairV3_UnalignedArena     = 8,
    WirehairV3_PoolFull           = 9,
    WirehairV3_DuplicateConflict  = 10,
    WirehairV3_BadSeed            = 11,
    WirehairV3_NotReady           = 12,
    WirehairV3_UnsupportedIsa     = 13,
    WirehairV3Result_Padding      = 0x7fffffff
} WirehairV3Result;

typedef enum WirehairV3Regime_t WIREHAIR_V3_ENUM_U32
{
    WirehairV3Regime_Pc16    = 0,
    WirehairV3Regime_Pc32    = 1,
    WirehairV3Regime_Padding = 0x7fffffff
} WirehairV3Regime;

/* Only Auto selects a fallback. Requirements and initialization reject an
   unavailable explicit override with WirehairV3_UnsupportedIsa and an unknown
   value with WirehairV3_InvalidInput. Auto inherits the plan ISA when using
   a plan. WirehairV3Isa_NEON_SHA3 requires both PMULL and SHA3 (EOR3) and
   a build containing that separate kernel. WirehairV3Isa_WASM_SIMD128 exists
   only in wasm32 builds compiled with SIMD128. */
typedef enum WirehairV3IsaOverride_t WIREHAIR_V3_ENUM_U32
{
    WirehairV3Isa_Auto        = 0,
    WirehairV3Isa_Scalar      = 1,
    WirehairV3Isa_SSSE3       = 2,
    WirehairV3Isa_AVX2        = 3,
    WirehairV3Isa_AVX2_GFNI   = 4,
    WirehairV3Isa_AVX512      = 5,
    WirehairV3Isa_AVX512_GFNI = 6,
    WirehairV3Isa_NEON        = 7,
    WirehairV3Isa_NEON_PMULL   = 8,
    WirehairV3Isa_NEON_SHA3    = 9,
    WirehairV3Isa_WASM_SIMD128 = 10,
    WirehairV3Isa_Padding      = 0x7fffffff
} WirehairV3IsaOverride;

/*----------------------------------------------------------------------------*/
/* Opaque Handles & Optional Strip-Parallel Executor                          */
/*----------------------------------------------------------------------------*/

typedef struct WirehairV3EncoderPlan_t WirehairV3EncoderPlan;
typedef struct WirehairV3Encoder_t     WirehairV3Encoder;
typedef struct WirehairV3Decoder_t     WirehairV3Decoder;

typedef void (*WirehairV3TaskFn)(void* task_ctx, uint32_t task_index);

typedef void (*WirehairV3ParallelForFn)(
    void* exec_ctx,
    uint32_t task_count,
    WirehairV3TaskFn task_fn,
    void* task_ctx);

/* Synchronous task-parallel executor contract:
   - Either `parallel_for == NULL` with `max_workers <= 1` (serial 1T mode), or
     `parallel_for != NULL` with `1 <= max_workers <= WIREHAIR_V3_MAX_WORKERS (63)`.
   - `parallel_for` MUST invoke `task_fn(task_ctx, i)` exactly once for every
     `0 <= i < task_count` and join/wait for all tasks to complete synchronously
     before returning (`exec_ctx` must remain valid for the handle lifetime).
   - Concurrency & non-reentrancy: `parallel_for` MUST be safe to invoke concurrently
     from multiple caller threads when sharing a `const WirehairV3Encoder*` or
     `const WirehairV3EncoderPlan*`, and `task_fn` callbacks MUST NOT re-enter any
     Wirehair V3 API on the active encoder/decoder handle.
   - Release stack budgets apply to individual codec frames. Worker frames
     use < 12 KiB and the caller's decoder strip-dispatch frame uses < 2 KiB.
     Allow additional stack for nested calls and the executor itself.
   - Multi-CCD guidance: for `K >= 16,384`, striding workers across distinct CCD/L3
     slices avoids single-CCD L3 thrash on strip-local working sets. */
typedef struct WirehairV3Exec_t
{
    WirehairV3ParallelForFn parallel_for;
    void*                   exec_ctx;
    size_t                  max_workers;
} WirehairV3Exec;

/*----------------------------------------------------------------------------*/
/* Canonical 32-Byte Little-Endian "WHV3" Descriptor                          */
/*   [0..3]   "WHV3"                                                          */
/*   [4..7]   uint32_t encoding_version                                       */
/*   [8..15]  uint64_t profile_id                                             */
/*   [16..23] uint64_t message_bytes                                          */
/*   [24..27] uint32_t block_bytes                                            */
/*   [28..31] uint32_t seed                                                   */
/*----------------------------------------------------------------------------*/

typedef struct WirehairV3Descriptor_t
{
    uint8_t  magic[4];
    uint32_t encoding_version;
    uint64_t profile_id;
    uint64_t message_bytes;
    uint32_t block_bytes;
    uint32_t seed;
} WirehairV3Descriptor;

/*----------------------------------------------------------------------------*/
/* Options & Arena Requirements (Explicitly Aligned for Zero -Wpadded)        */
/*----------------------------------------------------------------------------*/

/* Optional bitflag OR'd into `WirehairV3EncoderOptions::isa_override` to select
   Strip-Resident Schur wave execution (WH-ALG-R4-01):
     - Eliminates the persistent `num_strips_64 * N * 64 B` encoder D-table
       (e.g., 1,186 MB -> 3.47 MB payload workspace at K = 16,384, S = 64 KiB, 1T),
       solving G-strip L3 waves on demand during repair emission.
     - Contract when set: caller `message` is borrowed by reference and MUST remain
       live and unmodified across all `emit_*` calls on that encoder handle, and
       `emit_*` calls on the same handle must be serialized by the caller (internal
       `options->exec` multi-worker strip parallelism remains active). */
#define WIREHAIR_V3_ENCODER_OPT_STRIP_RESIDENT 0x10000u

typedef struct WirehairV3EncoderOptions_t
{
    WirehairV3Exec exec;
    /* Pointer-sized strictly to eliminate tail padding under -Wpadded; accepts
       WirehairV3IsaOverride values optionally OR'd with WIREHAIR_V3_ENCODER_OPT_STRIP_RESIDENT. */
    size_t         isa_override;
} WirehairV3EncoderOptions;

/* Optional helper macros encoding a 64B-aligned immutable `const WirehairV3EncoderPlan*`
   into `WirehairV3DecoderOptions::use_external_output` (0 ABI / struct-layout change):
     - Enables the plan's precomputed `r_cache = 4` (`32 * K` B) direct `GF(2^64)` small-loss
       (`m <= 4`) decoder fastpath across reusable `(profile_id, block_count, seed)` sessions
       (`plan` must outlive the decoder handle and match descriptor `(profile_id, K, seed)`).
     - Use `WIREHAIR_V3_DECODER_WITH_PLAN(plan)` for arena-internal output, or
       `WIREHAIR_V3_DECODER_EXT_WITH_PLAN(plan)` when pairing with `external_output_buf`
       (also safe in `wirehair_v3_decoder_requirements` when sizing external output). */
#if defined(__cplusplus)
#  define WIREHAIR_V3_DECODER_WITH_PLAN(plan_ptr) \
      (static_cast<uint64_t>(reinterpret_cast<uintptr_t>(static_cast<const WirehairV3EncoderPlan*>(plan_ptr))))
#  define WIREHAIR_V3_DECODER_EXT_WITH_PLAN(plan_ptr) \
      (WIREHAIR_V3_DECODER_WITH_PLAN(plan_ptr) | static_cast<uint64_t>(1u))
#else
#  define WIREHAIR_V3_DECODER_WITH_PLAN(plan_ptr) \
      ((uint64_t)(uintptr_t)(const WirehairV3EncoderPlan*)(plan_ptr))
#  define WIREHAIR_V3_DECODER_EXT_WITH_PLAN(plan_ptr) \
      (WIREHAIR_V3_DECODER_WITH_PLAN(plan_ptr) | (uint64_t)1u)
#endif

typedef struct WirehairV3DecoderOptions_t
{
    uint64_t              external_output_bytes;
    uint32_t              max_extra_repairs; /* 0 selects 16 */
    WirehairV3IsaOverride isa_override;
    /* Low bit (0 or 1): set for sizing external output without a buffer (init
       requires external_output_buf and its capacity in bytes; a non-null buffer
       implies external storage even when bit 0 is 0). Upper bits (>= bit 6)
       optionally carry a 64B-aligned const WirehairV3EncoderPlan* via
       WIREHAIR_V3_DECODER_WITH_PLAN / WIREHAIR_V3_DECODER_EXT_WITH_PLAN. */
    uint64_t              use_external_output;
    WirehairV3Exec        exec;
    void*                 external_output_buf;
} WirehairV3DecoderOptions;

typedef struct WirehairV3PlanOptions_t
{
    WirehairV3IsaOverride isa_override;
    /* 0 caches max(64, min(K, 4096)) sequential repairs. UINT32_MAX disables it. */
    uint32_t              prefix_repair_cache;
    WirehairV3Exec        exec;
} WirehairV3PlanOptions;

typedef struct WirehairV3PlanRequirements_t
{
    uint64_t         arena_bytes;
    uint64_t         profile_id;
    uint32_t         block_count;
    uint32_t         seed;
    uint32_t         arena_alignment;
    WirehairV3Regime regime;
} WirehairV3PlanRequirements;

typedef struct WirehairV3Requirements_t
{
    uint64_t         arena_bytes;
    uint64_t         message_bytes;
    uint32_t         block_bytes;
    uint32_t         final_block_bytes;
    uint32_t         block_count;
    WirehairV3Regime regime;
    uint64_t         arena_alignment;
} WirehairV3Requirements;

/* Strict C99 compile-time ABI struct size, field offset & enum width checks (LP64 & ILP32) */
typedef char wirehair_v3_assert_res_sz_[(sizeof(WirehairV3Result) == 4u) ? 1 : -1];
typedef char wirehair_v3_assert_reg_sz_[(sizeof(WirehairV3Regime) == 4u) ? 1 : -1];
typedef char wirehair_v3_assert_isa_sz_[(sizeof(WirehairV3IsaOverride) == 4u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_sz_[(sizeof(WirehairV3Descriptor) == 32u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_ver_off_[(offsetof(WirehairV3Descriptor, encoding_version) == 4u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_prof_off_[(offsetof(WirehairV3Descriptor, profile_id) == 8u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_msg_off_[(offsetof(WirehairV3Descriptor, message_bytes) == 16u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_blk_off_[(offsetof(WirehairV3Descriptor, block_bytes) == 24u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_seed_off_[(offsetof(WirehairV3Descriptor, seed) == 28u) ? 1 : -1];
typedef char wirehair_v3_assert_req_sz_[(sizeof(WirehairV3Requirements) == 40u) ? 1 : -1];
typedef char wirehair_v3_assert_exec_sz_[(sizeof(WirehairV3Exec) == (3u * sizeof(void*))) ? 1 : -1];
typedef char wirehair_v3_assert_popt_sz_[(sizeof(WirehairV3PlanOptions) == (8u + sizeof(WirehairV3Exec))) ? 1 : -1];
typedef char wirehair_v3_assert_preq_sz_[(sizeof(WirehairV3PlanRequirements) == 32u) ? 1 : -1];
typedef char wirehair_v3_assert_eopt_sz_[(sizeof(WirehairV3EncoderOptions) == (sizeof(void*) + sizeof(WirehairV3Exec))) ? 1 : -1];
typedef char wirehair_v3_assert_dopt_sz_[(sizeof(WirehairV3DecoderOptions) == (24u + sizeof(void*) + sizeof(WirehairV3Exec))) ? 1 : -1];
typedef char wirehair_v3_assert_dopt_ext_off_[(offsetof(WirehairV3DecoderOptions, external_output_bytes) == 0u) ? 1 : -1];

/*----------------------------------------------------------------------------*/
/* Diagnostics & Descriptor API                                               */
/*----------------------------------------------------------------------------*/

WIREHAIR_V3_EXPORT const char* wirehair_v3_result_string(
    WirehairV3Result result);

/* Returns NULL for an unavailable or unknown override. */
WIREHAIR_V3_EXPORT const char* wirehair_v3_active_isa_name(
    WirehairV3IsaOverride isa_override);

WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_descriptor_init(
    WirehairV3Descriptor* desc_out,
    uint64_t profile_id,
    uint64_t message_bytes,
    uint32_t block_bytes,
    uint32_t seed);

WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_descriptor_serialize(
    const WirehairV3Descriptor* desc,
    void* bytes_out,
    size_t capacity);

WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_descriptor_validate(
    const void* bytes,
    size_t byte_len,
    WirehairV3Descriptor* desc_out);

/*----------------------------------------------------------------------------*/
/* Reusable Per-K Encoder Plan API (100% Immutable After Init, hot_alloc == 0)*/
/*----------------------------------------------------------------------------*/

/* Compute caller-owned 64B-aligned arena size required to compile an immutable
   per-(profile_id, block_count, seed) encoder plan (`profile_id == 0` selects
   WIREHAIR_V3_PROFILE_DEFAULT).  Once initialized via wirehair_v3_plan_init(),
   the plan memory is 100% bitwise immutable after init and safe to share
   concurrently across threads within one process (including in-process
   PROT_READ pages; not relocatable across processes or distinct virtual-address
   mappings under ASLR because the handle stores process-virtual pointers) across
   arbitrary packet sizes `7 <= block_bytes <= 64 MiB` whose
   `ceil(message_bytes / block_bytes) == block_count`. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_plan_requirements(
    uint64_t profile_id,
    uint32_t block_count,
    uint32_t seed,
    const WirehairV3PlanOptions* options,
    WirehairV3PlanRequirements* req_out);

WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_plan_init(
    uint64_t profile_id,
    uint32_t block_count,
    uint32_t seed,
    const WirehairV3PlanOptions* options,
    void* plan_arena,
    size_t plan_arena_bytes,
    WirehairV3EncoderPlan** plan_out);

/*----------------------------------------------------------------------------*/
/* Encoder API (Caller-Owned 64B Arena, hot_alloc == 0)                       */
/*----------------------------------------------------------------------------*/

WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_requirements(
    const WirehairV3Descriptor* desc,
    const WirehairV3EncoderOptions* options,
    WirehairV3Requirements* req_out);

/* Both init functions consume the complete message synchronously. The input
   can be released on return. Concurrent emission is safe with disjoint outputs. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_init(
    const WirehairV3Descriptor* desc,
    const void* message,
    const WirehairV3EncoderOptions* options,
    void* arena,
    size_t arena_bytes,
    WirehairV3Encoder** encoder_out);

/* Fast zero-compile encoder requirements & initialization backed by a pre-built
   immutable `const WirehairV3EncoderPlan*` (`plan` must outlive `encoder_out`
   and match `(desc->profile_id, ceil(desc->message_bytes / desc->block_bytes), desc->seed)`). */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_requirements_with_plan(
    const WirehairV3EncoderPlan* plan,
    const WirehairV3Descriptor* desc,
    const WirehairV3EncoderOptions* options,
    WirehairV3Requirements* req_out);

WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_init_with_plan(
    const WirehairV3EncoderPlan* plan,
    const WirehairV3Descriptor* desc,
    const void* message,
    const WirehairV3EncoderOptions* options,
    void* arena,
    size_t arena_bytes,
    WirehairV3Encoder** encoder_out);

/* Emit any systematic (packet_id < K) or repair (packet_id >= K) packet.
   `packet_bytes_out` is optional (may be NULL). */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_emit_packet(
    const WirehairV3Encoder* encoder,
    uint32_t packet_id,
    void* packet_out,
    uint32_t output_capacity,
    uint32_t* packet_bytes_out);

/* Fastpath emitter for repair packets (repair_id >= K, always block_bytes). */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_emit_repair(
    const WirehairV3Encoder* encoder,
    uint32_t repair_id,
    void* repair_out,
    uint32_t output_capacity,
    uint32_t* repair_bytes_out);

/* Write count repairs into count * stride_bytes bytes. Zero stride selects
   block_bytes. Other strides must be >= block_bytes. Padding is untouched.
   Repair IDs must be >= K. The exclusive end of a range must fit uint32_t.
   For count == 0, the data pointers may be NULL. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_emit_range(
    const WirehairV3Encoder* encoder, uint32_t first_repair_id,
    uint32_t count, void* dst_base, size_t stride_bytes);

WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_emit_repairs(
    const WirehairV3Encoder* encoder, const uint32_t* repair_ids,
    uint32_t count, void* dst_base, size_t stride_bytes);

/*----------------------------------------------------------------------------*/
/* Decoder API (Incremental Slot Ingestion, hot_alloc == 0)                   */
/*----------------------------------------------------------------------------*/

/* Padded output size, or 0 for an invalid or unaddressable geometry. */
WIREHAIR_V3_EXPORT uint64_t wirehair_v3_external_output_bytes(
    uint64_t message_bytes, uint32_t block_bytes);

WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_requirements(
    const WirehairV3Descriptor* desc,
    const WirehairV3DecoderOptions* options,
    WirehairV3Requirements* req_out);

WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_init(
    const WirehairV3Descriptor* desc,
    const WirehairV3DecoderOptions* options,
    void* arena,
    size_t arena_bytes,
    WirehairV3Decoder** decoder_out);

/* Reserve a direct zero-copy receive buffer slot of size block_bytes.
   Quiescence contract: caller must not concurrently mutate an uncommitted
   reserved slot buffer while try_decode(), recover(), or recover_block() is
   executing on the same decoder handle. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_reserve_slot(
    WirehairV3Decoder* decoder,
    uint32_t* slot_out,
    void** payload_buf_out,
    uint32_t* buf_capacity_out);

/* Cancel an outstanding reservation, restoring displaced data if needed. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_abort_slot(
    WirehairV3Decoder* decoder, uint32_t slot);

/* Commit a reserved slot once packet_id and data_bytes have been written.
   Returns WirehairV3_NeedMore until try_decode() succeeds, or returns
   WirehairV3_Success immediately when all K systematic packets have arrived.
   Note: if `data_bytes` does not match the expected length for `packet_id`,
   `commit_slot` releases/settles `slot` and returns `WirehairV3_InvalidSize`
   (callers must invoke `reserve_slot` again before staging another packet).
   Before decode completes, duplicate packet_ids (< K or >= K) are byte-checked
   against the previously staged copy (returning WirehairV3_DuplicateConflict
   on mismatch). Once decoded, systematic packets are compared with the
   message and repairs are checked against the decoded equations. A mismatch
   in either case returns WirehairV3_DuplicateConflict, even for a new repair
   ID (or WirehairV3_BadSeed if all-systematic decode bypassed precode
   compilation on an uncertified singular seed). The decoded message remains
   valid. push_packet uses the same checks. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_commit_slot(
    WirehairV3Decoder* decoder,
    uint32_t slot,
    uint32_t packet_id,
    uint32_t data_bytes);

/* Attempt full message recovery from committed packets (>= K unique IDs).
   WirehairV3_NeedMore means more independent packets are needed.
   Inconsistent surplus equations return WirehairV3_CorruptPayload. Neither
   result changes staged payloads. Corruption latches until decoder init.
   Subsequent reserve_slot, commit_slot, push_packet and try_decode calls
   return WirehairV3_CorruptPayload. Outstanding slots can still be aborted.
   A duplicate conflict alone does not latch corruption. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_try_decode(
    WirehairV3Decoder* decoder);

/* Convenience helper combining reserve_slot + copy + commit_slot +
   automatic try_decode() whenever a newly accepted unique packet reaches
   unique_packets >= K (valid duplicate packets return WirehairV3_NeedMore
   prior to decode or WirehairV3_Success once decoded). */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_push_packet(
    WirehairV3Decoder* decoder,
    uint32_t packet_id,
    const void* packet_data,
    uint32_t data_bytes);

/* Borrow the exact decoded message until arena/output reuse. Returns NotReady
   while decoding or while any systematic slot is still reserved. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_message_view(
    const WirehairV3Decoder* decoder, const void** data_out, uint64_t* bytes_out);

/* Copy out the full reconstructed message after WirehairV3_Success.
   Returns WirehairV3_NotReady if message_out aliases external_output_buf while
   any systematic slot (< K) still has an uncommitted reservation. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_recover(
    const WirehairV3Decoder* decoder,
    void* message_out,
    uint64_t output_capacity,
    uint64_t* bytes_out);

/* Copy out a single reconstructed source block (0 <= block_id < K).
   Returns WirehairV3_NotReady if block_out aliases external_output_buf while
   any systematic slot (< K) still has an uncommitted reservation. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_recover_block(
    const WirehairV3Decoder* decoder,
    uint32_t block_id,
    void* block_out,
    uint32_t output_capacity,
    uint32_t* bytes_out);

#ifdef __cplusplus
}
#endif

#endif /* WIREHAIR_V3_H */
