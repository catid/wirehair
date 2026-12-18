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

    Coexists side-by-side with <wirehair/wirehair.h> (WIREHAIR_VERSION == 2,
    WIREHAIR_2.0 ABI).  Every hot path executes strictly inside a caller-owned
    64-byte-aligned arena with zero dynamic heap allocations (hot_alloc == 0).

    Unified Pure-Binary + 32/48-Row GF(2^64) Matrix-Pencil Architecture (K = 2 .. 262,144):
      - Zero GF(2^8) / GF(2^16) / GF(2^32) tables or Cauchy matrices anywhere.
      - Exact 6-symbol (K <= 1,024) / 5-symbol (K > 1,024) binary XOR packet supports + sparse binary LDPC
        precode + 3-bucket tag scatter.
      - Flat-CSR + DSU inactivation peeling + SWAR/M4RI 8x8 bit-panels + 32/48-row
        GF(2^64) (0x1B) Krylov companion-chain pencil (plus pure-binary S-TAIL Krylov
        for unpadded odd packet sizes >= 7 bytes).
      - Pc16 (2 <= K <= 58,368)      : 16-bit uint16_t indices for all max_extra_repairs <= 1,024
      - Pc32 (58,369 <= K <= 262,144): 32-bit uint32_t indices + slabbed symbolic F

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

#define WIREHAIR_V3_API_VERSION        1u
#define WIREHAIR_V3_ENCODING_VERSION   1u
#define WIREHAIR_V3_DESCRIPTOR_BYTES   32u
#define WIREHAIR_V3_ARENA_ALIGNMENT    64u
#define WIREHAIR_V3_MIN_BLOCK_BYTES    7u
#define WIREHAIR_V3_MAX_BLOCK_BYTES    (64u * 1024u * 1024u)
#define WIREHAIR_V3_MIN_BLOCKS         2u
#define WIREHAIR_V3_MAX_BLOCKS         262144u
#define WIREHAIR_V3_MAX_WORKERS        63u

/* Standard certified V3.0 wire profile ("WHV3K001": injective K-only PRF key packing
   over all valid (profile_id, seed, K) with 2 <= K <= 262,144 < 2^32 via
   m0 = profile_id, m1 = (uint64_t)seed | ((uint64_t)K << 32), enabling reusable
   per-K WirehairV3EncoderPlan across arbitrary message_bytes & block_bytes). */
#define WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2 ((uint64_t)0x574856334B303031ULL)
#define WIREHAIR_V3_PROFILE_STANDARD_2026_12    WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2
#define WIREHAIR_V3_PROFILE_DEFAULT             WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2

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
    WirehairV3_ReservedNonzero    = 6,
    WirehairV3_BufferTooSmall     = 7,
    WirehairV3_UnalignedArena     = 8,
    WirehairV3_PoolFull           = 9,
    WirehairV3_DuplicateConflict  = 10,
    WirehairV3_BadSeed            = 11,
    WirehairV3_NotReady           = 12,
    WirehairV3Result_Padding      = 0x7fffffff
} WirehairV3Result;

typedef enum WirehairV3Regime_t WIREHAIR_V3_ENUM_U32
{
    WirehairV3Regime_Pc16    = 0,
    WirehairV3Regime_Pc32    = 1,
    WirehairV3Regime_Padding = 0x7fffffff
} WirehairV3Regime;

typedef enum WirehairV3SourcePolicy_t WIREHAIR_V3_ENUM_U32
{
    /* Retains read-only pointer to caller's message for systematic IDs < K
       and supports repeated wirehair_v3_encoder_encode_block() refreshes
       until wirehair_v3_encoder_detach_input() is called.  With a reusable
       WirehairV3EncoderPlan at tiny K <= 32, BorrowedImmutable emits repairs
       directly via the plan's GF(2^64) Direct-Form W matrix (0 B D-table!). */
    WirehairV3Source_BorrowedImmutable = 0,

    /* Copies K * block_bytes into the encoder arena (or solves D for K > 32 /
       uncached encoders) and immediately detaches from caller's input buffer
       on init; caller may immediately free or mutate its input buffer. */
    WirehairV3Source_OwnedCopy         = 1,

    /* Eagerly prepares strip-major intermediate blocks D in the arena and
       detaches on init so every repair emission is a pure 5/6-span SIMD XOR
       (optimal when emitting large R >> K repair floods). */
    WirehairV3Source_PreparedFast      = 2,

    WirehairV3Source_Padding           = 0x7fffffff
} WirehairV3SourcePolicy;

/* Runtime SIMD table override.  If an explicit override is not compiled into
   the current binary or not supported by the host CPU/OS, Wirehair V3 falls
   back gracefully to WirehairV3Isa_Scalar; call wirehair_v3_active_isa_name()
   to query the actual table selected for a given override value. */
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
    WirehairV3Isa_NEON_PMULL  = 8,
    WirehairV3Isa_Padding     = 0x7fffffff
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
   - Multi-CCD guidance: for `K >= 16,384`, striding workers across distinct CCD/L3
     slices avoids single-CCD L3 thrash on strip-local working sets. */
typedef struct WirehairV3Exec_t
{
    WirehairV3ParallelForFn parallel_for;
    void*                   exec_ctx;
    uint32_t                max_workers;
    uint32_t                reserved;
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

typedef struct WirehairV3EncoderOptions_t
{
    uint32_t               struct_bytes;
    uint32_t               options_version;
    WirehairV3SourcePolicy source_policy;
    WirehairV3IsaOverride  isa_override;
    WirehairV3Exec         exec;
    uint64_t               reserved;
} WirehairV3EncoderOptions;

typedef struct WirehairV3DecoderOptions_t
{
    uint32_t              struct_bytes;
    uint32_t              options_version;
    uint32_t              max_extra_repairs;
    WirehairV3IsaOverride isa_override;
    /* Optional caller-owned mutable K * block_bytes output buffer.
       When non-null, received systematic and repair blocks stage directly in
       its K slots (plus max_extra_repairs slots in the arena), eliminating an
       extra K * block_bytes copy and holding 1T live RAM <= 1.090x (Pc16,
       4,096 <= K <= 58,368) and <= 1.098x (Pc32, K <= 262,144) for standard
       extra-repair pools (max_extra_repairs <= 32) and realistic packet
       payloads (block_bytes >= 1,408). */
    void*                 external_output_buf;
#if (defined(UINTPTR_MAX) && (UINTPTR_MAX <= 0xFFFFFFFFu)) || \
    (!defined(UINTPTR_MAX) && (defined(__ILP32__) || defined(_ILP32) || \
     defined(_M_IX86) || defined(__i386__) || defined(__arm__)))
    uint32_t              external_ptr_pad;
#endif
    uint64_t              external_output_bytes;
    WirehairV3Exec        exec;
    uint64_t              reserved;
} WirehairV3DecoderOptions;

typedef struct WirehairV3PlanOptions_t
{
    uint32_t              struct_bytes;
    uint32_t              options_version;
    WirehairV3IsaOverride isa_override;
    /* Pre-cached sequential repair supports [K .. K + count):
       0 = default max(64, min(K, 4096)); UINT32_MAX = disable prefix cache. */
    uint32_t              prefix_repair_cache;
    WirehairV3Exec        exec;
    uint64_t              reserved;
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
    uint32_t         arena_alignment;
    WirehairV3Regime regime;
    uint32_t         reserved;
} WirehairV3Requirements;

/* Strict C99 compile-time ABI struct size, field offset & enum width checks (LP64 & ILP32) */
typedef char wirehair_v3_assert_res_sz_[(sizeof(WirehairV3Result) == 4u) ? 1 : -1];
typedef char wirehair_v3_assert_reg_sz_[(sizeof(WirehairV3Regime) == 4u) ? 1 : -1];
typedef char wirehair_v3_assert_src_sz_[(sizeof(WirehairV3SourcePolicy) == 4u) ? 1 : -1];
typedef char wirehair_v3_assert_isa_sz_[(sizeof(WirehairV3IsaOverride) == 4u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_sz_[(sizeof(WirehairV3Descriptor) == 32u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_ver_off_[(offsetof(WirehairV3Descriptor, encoding_version) == 4u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_prof_off_[(offsetof(WirehairV3Descriptor, profile_id) == 8u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_msg_off_[(offsetof(WirehairV3Descriptor, message_bytes) == 16u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_blk_off_[(offsetof(WirehairV3Descriptor, block_bytes) == 24u) ? 1 : -1];
typedef char wirehair_v3_assert_desc_seed_off_[(offsetof(WirehairV3Descriptor, seed) == 28u) ? 1 : -1];
typedef char wirehair_v3_assert_req_sz_[(sizeof(WirehairV3Requirements) == 40u) ? 1 : -1];
typedef char wirehair_v3_assert_exec_sz_[(sizeof(WirehairV3Exec) == (2u * sizeof(void*) + 8u)) ? 1 : -1];
typedef char wirehair_v3_assert_popt_sz_[(sizeof(WirehairV3PlanOptions) == (24u + sizeof(WirehairV3Exec))) ? 1 : -1];
typedef char wirehair_v3_assert_preq_sz_[(sizeof(WirehairV3PlanRequirements) == 32u) ? 1 : -1];
typedef char wirehair_v3_assert_eopt_sz_[(sizeof(WirehairV3EncoderOptions) == (24u + sizeof(WirehairV3Exec))) ? 1 : -1];
typedef char wirehair_v3_assert_dopt_sz_[(sizeof(WirehairV3DecoderOptions) == (40u + sizeof(WirehairV3Exec))) ? 1 : -1];
typedef char wirehair_v3_assert_dopt_ext_off_[(offsetof(WirehairV3DecoderOptions, external_output_bytes) == 24u) ? 1 : -1];

/*----------------------------------------------------------------------------*/
/* Diagnostics & Descriptor API                                               */
/*----------------------------------------------------------------------------*/

WIREHAIR_V3_EXPORT const char* wirehair_v3_result_string(
    WirehairV3Result result);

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

/* Refresh strip-major intermediate generator blocks D from the attached
   BorrowedImmutable source buffer without recompiling the binary graph.
   Called automatically during wirehair_v3_encoder_init(_with_plan)().
   Synchronization: mutates encoder state and requires exclusive access
   (must not run concurrently with emit_* or detach_input).  Returns
   WirehairV3_NotReady if the encoder has detached its source pointer
   (OwnedCopy, PreparedFast, or after wirehair_v3_encoder_detach_input()). */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_encode_block(
    WirehairV3Encoder* encoder);

/* End any BorrowedImmutable source-buffer lifetime obligation (+0 B heap allocation).
   Synchronization & cost:
   - Mutates encoder state and requires exclusive access (must not run concurrently
     with emit_* or encode_block; while attached, the borrowed message buffer must
     remain live and immutable across all emit_* calls).
   - Already-detached encoders (OwnedCopy, PreparedFast, or repeat detach_input)
     return WirehairV3_Success immediately in O(1).
   - Attached plan-backed BorrowedImmutable encoders with K <= 32 (Direct-Form W)
     copy message_bytes into pre-reserved arena storage (O(message_bytes));
     standalone encoders and K > 32 plan-backed encoders already hold materialized
     D_table strips (+0 B payload copy) and scrub their K-entry temporary
     source-pointer table in O(K) on first detach (O(1) on repeat calls). */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_detach_input(
    WirehairV3Encoder* encoder);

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

/* Batched SIMD repair emitter for count repair IDs (all >= K). */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_encoder_emit_repair_batch(
    const WirehairV3Encoder* encoder,
    const uint32_t* repair_ids,
    void* const* repairs_out,
    uint32_t count,
    uint32_t each_output_capacity);

/*----------------------------------------------------------------------------*/
/* Decoder API (Incremental Slot Ingestion, hot_alloc == 0)                   */
/*----------------------------------------------------------------------------*/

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

/* Commit a reserved slot once packet_id and data_bytes have been written.
   Returns WirehairV3_NeedMore until try_decode() succeeds, or returns
   WirehairV3_Success immediately when all K systematic packets have arrived.
   Note: if `data_bytes` does not match the expected length for `packet_id`,
   `commit_slot` releases/settles `slot` and returns `WirehairV3_InvalidSize`
   (callers must invoke `reserve_slot` again before staging another packet).
   Before decode completes, duplicate packet_ids (< K or >= K) are byte-checked
   against the previously staged copy (returning WirehairV3_DuplicateConflict
   on mismatch).  After decode completes, systematic packets (< K) continue to
   be byte-checked against the recovered message while redundant repair packets
   (>= K) with valid data_bytes uniformly return WirehairV3_Success. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_commit_slot(
    WirehairV3Decoder* decoder,
    uint32_t slot,
    uint32_t packet_id,
    uint32_t data_bytes);

/* Attempt full message recovery from committed packets (>= K unique IDs).
   Transactional: returns WirehairV3_NeedMore (or an error code on corrupted
   overdetermined input) without mutating staged payloads. */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_try_decode(
    WirehairV3Decoder* decoder);

/* Convenience helper combining reserve_slot + memmove + commit_slot +
   automatic try_decode() whenever a newly accepted unique packet reaches
   unique_packets >= K (valid duplicate packets return WirehairV3_NeedMore
   prior to decode or WirehairV3_Success once decoded). */
WIREHAIR_V3_EXPORT WirehairV3Result wirehair_v3_decoder_push_packet(
    WirehairV3Decoder* decoder,
    uint32_t packet_id,
    const void* packet_data,
    uint32_t data_bytes);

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
