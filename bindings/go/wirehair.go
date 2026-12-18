// Package wirehair provides safe, idiomatic Go cgo bindings for Wirehair V3 (WIREHAIR_3.0).
//
// Wirehair V3 is a rateless erasure-correcting block code supporting
// K = 2..262,144 source blocks, deterministic 32-byte "WHV3" descriptors,
// zero-copy receive slots, optional external output staging, and multi-threaded
// strip-parallel execution (1..63 workers).
package wirehair

//go:generate ./build_native.sh

/*
#cgo CFLAGS: -DWIREHAIR_STATIC=1 -I${SRCDIR}/native/include -I${SRCDIR}/../../include -I${SRCDIR}/native_src
#cgo linux LDFLAGS: ${SRCDIR}/native/libwirehair_v3.a -lstdc++ -lm -lpthread
#cgo darwin LDFLAGS: ${SRCDIR}/native/libwirehair_v3.a -lc++ -lm

#include "wirehair/wirehair_v3.h"
#include "wh3_go_bridge.h"
#include <stdlib.h>
#include <string.h>
*/
import "C"

import (
	"fmt"
	"math"
	"runtime"
	"sync"
	"sync/atomic"
	"unsafe"
)

const (
	APIVersion      uint32 = C.WIREHAIR_V3_API_VERSION
	EncodingVersion uint32 = C.WIREHAIR_V3_ENCODING_VERSION
	DescriptorBytes int    = C.WIREHAIR_V3_DESCRIPTOR_BYTES
	ArenaAlignment  uint32 = C.WIREHAIR_V3_ARENA_ALIGNMENT
	MinBlockBytes   uint32 = C.WIREHAIR_V3_MIN_BLOCK_BYTES
	MaxBlockBytes   uint32 = C.WIREHAIR_V3_MAX_BLOCK_BYTES
	MinBlocks       uint32 = C.WIREHAIR_V3_MIN_BLOCKS
	MaxBlocks       uint32 = C.WIREHAIR_V3_MAX_BLOCKS
	MaxWorkers      uint32 = C.WIREHAIR_V3_MAX_WORKERS
	ProfileStandard202612R2 uint64 = C.WIREHAIR_V3_PROFILE_STANDARD_2026_12_R2
	ProfileDefault          uint64 = C.WIREHAIR_V3_PROFILE_DEFAULT
)

// Error represents a non-success WirehairV3Result status code.
type Error int32

const (
	ErrNeedMore           Error = C.WirehairV3_NeedMore
	ErrInvalidInput       Error = C.WirehairV3_InvalidInput
	ErrInvalidSize        Error = C.WirehairV3_InvalidSize
	ErrUnsupportedVersion Error = C.WirehairV3_UnsupportedVersion
	ErrUnsupportedProfile Error = C.WirehairV3_UnsupportedProfile
	ErrReservedNonzero    Error = C.WirehairV3_ReservedNonzero
	ErrBufferTooSmall     Error = C.WirehairV3_BufferTooSmall
	ErrUnalignedArena     Error = C.WirehairV3_UnalignedArena
	ErrPoolFull           Error = C.WirehairV3_PoolFull
	ErrDuplicateConflict  Error = C.WirehairV3_DuplicateConflict
	ErrBadSeed            Error = C.WirehairV3_BadSeed
	ErrNotReady           Error = C.WirehairV3_NotReady
)

// Error returns the canonical C result string for this error code.
func (e Error) Error() string {
	return ResultString(int32(e))
}

func checkResult(rc C.WirehairV3Result) error {
	if rc == C.WirehairV3_Success {
		return nil
	}
	return Error(rc)
}

// ResultString returns the canonical name string for any WirehairV3Result value.
func ResultString(code int32) string {
	if code < C.WirehairV3_Success || code > C.WirehairV3_NotReady {
		return "WirehairV3_Unknown"
	}
	s := C.wirehair_v3_result_string(C.WirehairV3Result(code))
	if s == nil {
		return "WirehairV3_Unknown"
	}
	return C.GoString(s)
}

// Regime identifies the internal Wirehair V3 index width regime selected from K.
type Regime int32

const (
	RegimePc16 Regime = C.WirehairV3Regime_Pc16
	RegimePc32 Regime = C.WirehairV3Regime_Pc32
)

// SourcePolicy controls how the encoder handles the caller's source message buffer.
type SourcePolicy int32

const (
	SourceBorrowedImmutable SourcePolicy = C.WirehairV3Source_BorrowedImmutable
	SourceOwnedCopy         SourcePolicy = C.WirehairV3Source_OwnedCopy
	SourcePreparedFast      SourcePolicy = C.WirehairV3Source_PreparedFast
)

// ISAOverride selects or overrides the runtime SIMD kernel table.
type ISAOverride int32

const (
	ISAAuto       ISAOverride = C.WirehairV3Isa_Auto
	ISAScalar     ISAOverride = C.WirehairV3Isa_Scalar
	ISASSSE3      ISAOverride = C.WirehairV3Isa_SSSE3
	ISAAVX2       ISAOverride = C.WirehairV3Isa_AVX2
	ISAAVX2GFNI   ISAOverride = C.WirehairV3Isa_AVX2_GFNI
	ISAAVX512     ISAOverride = C.WirehairV3Isa_AVX512
	ISAAVX512GFNI ISAOverride = C.WirehairV3Isa_AVX512_GFNI
	ISANEON       ISAOverride = C.WirehairV3Isa_NEON
	ISANEONPMULL  ISAOverride = C.WirehairV3Isa_NEON_PMULL
)

// ActiveISAName returns the SIMD kernel table selected for isa on this host.
func ActiveISAName(isa ISAOverride) string {
	s := C.wirehair_v3_active_isa_name(C.WirehairV3IsaOverride(isa))
	if s == nil {
		return ""
	}
	return C.GoString(s)
}

// Descriptor is the canonical 32-byte "WHV3" Wirehair V3 session descriptor.
type Descriptor struct {
	raw C.WirehairV3Descriptor
}

// NewDescriptor initializes a validated descriptor using ProfileDefault.
func NewDescriptor(messageBytes uint64, blockBytes, seed uint32) (Descriptor, error) {
	return NewDescriptorWithProfile(ProfileDefault, messageBytes, blockBytes, seed)
}

// NewDescriptorWithProfile initializes a validated descriptor with an explicit profile ID (0 selects default).
func NewDescriptorWithProfile(profileID, messageBytes uint64, blockBytes, seed uint32) (Descriptor, error) {
	var d Descriptor
	rc := C.wirehair_v3_descriptor_init(
		&d.raw,
		C.uint64_t(profileID),
		C.uint64_t(messageBytes),
		C.uint32_t(blockBytes),
		C.uint32_t(seed),
	)
	if err := checkResult(rc); err != nil {
		return Descriptor{}, err
	}
	return d, nil
}

// Serialize encodes the descriptor into its 32-byte little-endian wire representation.
func (d Descriptor) Serialize() ([32]byte, error) {
	var out [32]byte
	rc := C.wirehair_v3_descriptor_serialize(
		&d.raw,
		unsafe.Pointer(&out[0]),
		C.size_t(len(out)),
	)
	if err := checkResult(rc); err != nil {
		return [32]byte{}, err
	}
	return out, nil
}

// ValidateDescriptor parses and validates a 32-byte wire descriptor.
func ValidateDescriptor(wire []byte) (Descriptor, error) {
	var d Descriptor
	var ptr unsafe.Pointer
	if len(wire) > 0 {
		ptr = unsafe.Pointer(&wire[0])
	}
	rc := C.wirehair_v3_descriptor_validate(ptr, C.size_t(len(wire)), &d.raw)
	if err := checkResult(rc); err != nil {
		return Descriptor{}, err
	}
	return d, nil
}

func (d Descriptor) EncodingVersion() uint32 { return uint32(d.raw.encoding_version) }
func (d Descriptor) ProfileID() uint64       { return uint64(d.raw.profile_id) }
func (d Descriptor) MessageBytes() uint64    { return uint64(d.raw.message_bytes) }
func (d Descriptor) BlockBytes() uint32      { return uint32(d.raw.block_bytes) }
func (d Descriptor) Seed() uint32            { return uint32(d.raw.seed) }

// BlockCount returns K = ceil(message_bytes / block_bytes).
func (d Descriptor) BlockCount() uint32 {
	bb := uint64(d.raw.block_bytes)
	if bb == 0 {
		return 0
	}
	q := uint64(d.raw.message_bytes) / bb
	if uint64(d.raw.message_bytes)%bb != 0 {
		q++
	}
	return uint32(q)
}

// FinalBlockBytes returns the byte length of the final systematic block K-1.
func (d Descriptor) FinalBlockBytes() uint32 {
	bb := uint64(d.raw.block_bytes)
	if bb == 0 {
		return 0
	}
	rem := uint64(d.raw.message_bytes) % bb
	if rem == 0 {
		return uint32(bb)
	}
	return uint32(rem)
}

// Requirements describes arena memory and geometry requirements.
type Requirements struct {
	ArenaBytes      uint64
	MessageBytes    uint64
	BlockBytes      uint32
	FinalBlockBytes uint32
	BlockCount      uint32
	ArenaAlignment  uint32
	Regime          Regime
}

func fromRawRequirements(r C.WirehairV3Requirements) Requirements {
	return Requirements{
		ArenaBytes:      uint64(r.arena_bytes),
		MessageBytes:    uint64(r.message_bytes),
		BlockBytes:      uint32(r.block_bytes),
		FinalBlockBytes: uint32(r.final_block_bytes),
		BlockCount:      uint32(r.block_count),
		ArenaAlignment:  uint32(r.arena_alignment),
		Regime:          Regime(r.regime),
	}
}

// EncoderOptions configures Encoder creation. Zero values use safe defaults
// (PreparedFast, Auto ISA, 1 worker).
type EncoderOptions struct {
	// SourcePolicy selects BorrowedImmutable, OwnedCopy, or PreparedFast.
	// Note: because Go zero-value is 0 (SourceBorrowedImmutable), set UseBorrowedImmutable=true
	// explicitly if you want BorrowedImmutable; otherwise zero-value defaults to SourcePreparedFast.
	SourcePolicy         SourcePolicy
	UseBorrowedImmutable bool
	ISAOverride          ISAOverride
	Workers              uint32
}

func (o EncoderOptions) effectivePolicy() SourcePolicy {
	if o.UseBorrowedImmutable {
		return SourceBorrowedImmutable
	}
	if o.SourcePolicy == SourceBorrowedImmutable {
		return SourcePreparedFast
	}
	return o.SourcePolicy
}

func makeRawEncoderOptions(o EncoderOptions, pool *C.Wh3GoPool) (C.WirehairV3EncoderOptions, error) {
	if o.Workers > MaxWorkers {
		return C.WirehairV3EncoderOptions{}, ErrInvalidInput
	}
	var raw C.WirehairV3EncoderOptions
	raw.struct_bytes = C.uint32_t(unsafe.Sizeof(raw))
	raw.options_version = C.WIREHAIR_V3_API_VERSION
	raw.source_policy = C.WirehairV3SourcePolicy(o.effectivePolicy())
	raw.isa_override = C.WirehairV3IsaOverride(o.ISAOverride)
	if pool != nil {
		raw.exec = C.wh3_go_pool_exec(pool)
	} else if o.Workers > 1 {
		raw.exec = C.wh3_go_probe_exec(C.uint32_t(o.Workers))
	} else {
		raw.exec.max_workers = 1
	}
	return raw, nil
}

// EncoderRequirements queries arena and geometry requirements for an encoder configuration.
func EncoderRequirements(desc Descriptor, opts EncoderOptions) (Requirements, error) {
	rawOpts, err := makeRawEncoderOptions(opts, nil)
	if err != nil {
		return Requirements{}, err
	}
	var req C.WirehairV3Requirements
	rc := C.wirehair_v3_encoder_requirements(&desc.raw, &rawOpts, &req)
	if err := checkResult(rc); err != nil {
		return Requirements{}, err
	}
	return fromRawRequirements(req), nil
}

// PlanOptions configures reusable per-(profileID, K, seed) EncoderPlan compilation.
type PlanOptions struct {
	ISAOverride       ISAOverride
	PrefixRepairCache uint32
	Workers           uint32
}

// PlanRequirements describes arena memory and geometry requirements for a Plan.
type PlanRequirements struct {
	ArenaBytes     uint64
	ProfileID      uint64
	BlockCount     uint32
	Seed           uint32
	ArenaAlignment uint32
	Regime         Regime
}

func fromRawPlanRequirements(r C.WirehairV3PlanRequirements) PlanRequirements {
	return PlanRequirements{
		ArenaBytes:     uint64(r.arena_bytes),
		ProfileID:      uint64(r.profile_id),
		BlockCount:     uint32(r.block_count),
		Seed:           uint32(r.seed),
		ArenaAlignment: uint32(r.arena_alignment),
		Regime:         Regime(r.regime),
	}
}

func makeRawPlanOptions(o PlanOptions, pool *C.Wh3GoPool) (C.WirehairV3PlanOptions, error) {
	if o.Workers > MaxWorkers {
		return C.WirehairV3PlanOptions{}, ErrInvalidInput
	}
	var raw C.WirehairV3PlanOptions
	raw.struct_bytes = C.uint32_t(unsafe.Sizeof(raw))
	raw.options_version = C.WIREHAIR_V3_API_VERSION
	raw.isa_override = C.WirehairV3IsaOverride(o.ISAOverride)
	raw.prefix_repair_cache = C.uint32_t(o.PrefixRepairCache)
	if pool != nil {
		raw.exec = C.wh3_go_pool_exec(pool)
	} else if o.Workers > 1 {
		raw.exec = C.wh3_go_probe_exec(C.uint32_t(o.Workers))
	} else {
		raw.exec.max_workers = 1
	}
	return raw, nil
}

// QueryPlanRequirements queries arena size and regime for an immutable per-(K, seed) encoder plan.
func QueryPlanRequirements(profileID uint64, blockCount, seed uint32, opts PlanOptions) (PlanRequirements, error) {
	rawOpts, err := makeRawPlanOptions(opts, nil)
	if err != nil {
		return PlanRequirements{}, err
	}
	var req C.WirehairV3PlanRequirements
	rc := C.wirehair_v3_plan_requirements(
		C.uint64_t(profileID),
		C.uint32_t(blockCount),
		C.uint32_t(seed),
		&rawOpts,
		&req,
	)
	if err := checkResult(rc); err != nil {
		return PlanRequirements{}, err
	}
	return fromRawPlanRequirements(req), nil
}

type planArenaHolder struct {
	arena unsafe.Pointer
	refs  atomic.Int64
}

func (h *planArenaHolder) release() {
	if h != nil && h.refs.Add(-1) == 0 && h.arena != nil {
		C.wh3_go_aligned_free(h.arena)
		h.arena = nil
	}
}

type planState struct {
	mu     sync.RWMutex
	raw    *C.WirehairV3EncoderPlan
	holder *planArenaHolder
	req    PlanRequirements
}

func (st *planState) close() {
	if st == nil {
		return
	}
	st.mu.Lock()
	defer st.mu.Unlock()
	runtime.SetFinalizer(st, nil)
	st.raw = nil
	if st.holder != nil {
		h := st.holder
		st.holder = nil
		h.release()
	}
}

// Plan is an immutable precompiled per-(profileID, K, seed) Wirehair V3 encoder plan.
// Safe for concurrent reuse across goroutines (and safe even if copied by value) across
// arbitrary packet sizes S in [7 B .. 64 MiB].
type Plan struct {
	st *planState
}

// NewPlan compiles an immutable encoder plan for (blockCount, seed) under ProfileDefault.
func NewPlan(blockCount, seed uint32, opts PlanOptions) (*Plan, error) {
	return NewPlanWithProfile(ProfileDefault, blockCount, seed, opts)
}

// NewPlanWithProfile compiles an immutable encoder plan for (profileID, blockCount, seed).
func NewPlanWithProfile(profileID uint64, blockCount, seed uint32, opts PlanOptions) (*Plan, error) {
	if opts.Workers > MaxWorkers {
		return nil, ErrInvalidInput
	}
	var pool *C.Wh3GoPool
	if opts.Workers > 1 {
		pool = C.wh3_go_pool_create(C.uint32_t(opts.Workers))
		if pool == nil {
			return nil, ErrInvalidInput
		}
		defer C.wh3_go_pool_destroy(pool)
	}
	rawOpts, err := makeRawPlanOptions(opts, pool)
	if err != nil {
		return nil, err
	}
	var rawReq C.WirehairV3PlanRequirements
	if err := checkResult(C.wirehair_v3_plan_requirements(
		C.uint64_t(profileID),
		C.uint32_t(blockCount),
		C.uint32_t(seed),
		&rawOpts,
		&rawReq,
	)); err != nil {
		return nil, err
	}
	req := fromRawPlanRequirements(rawReq)
	arena := C.wh3_go_aligned_alloc(C.size_t(req.ArenaAlignment), C.size_t(req.ArenaBytes))
	if arena == nil {
		return nil, ErrInvalidSize
	}
	var rawPlan *C.WirehairV3EncoderPlan
	rc := C.wirehair_v3_plan_init(
		C.uint64_t(profileID),
		C.uint32_t(blockCount),
		C.uint32_t(seed),
		&rawOpts,
		arena,
		C.size_t(req.ArenaBytes),
		&rawPlan,
	)
	if err := checkResult(rc); err != nil {
		C.wh3_go_aligned_free(arena)
		return nil, err
	}
	holder := &planArenaHolder{arena: arena}
	holder.refs.Store(1)
	st := &planState{
		raw:    rawPlan,
		holder: holder,
		req:    req,
	}
	runtime.SetFinalizer(st, (*planState).close)
	return &Plan{st: st}, nil
}

// Close releases the Plan's reference to its C arena (deferred safely if any Encoder using it is still open).
func (p *Plan) Close() error {
	if p == nil || p.st == nil {
		return nil
	}
	p.st.close()
	return nil
}

func (p *Plan) Requirements() PlanRequirements {
	if p == nil || p.st == nil {
		return PlanRequirements{}
	}
	return p.st.req
}

// EncoderRequirementsWithPlan queries arena requirements for an encoder backed by plan.
func EncoderRequirementsWithPlan(plan *Plan, desc Descriptor, opts EncoderOptions) (Requirements, error) {
	if plan == nil || plan.st == nil {
		return Requirements{}, ErrInvalidInput
	}
	st := plan.st
	st.mu.RLock()
	defer st.mu.RUnlock()
	if st.raw == nil {
		return Requirements{}, ErrInvalidInput
	}
	rawOpts, err := makeRawEncoderOptions(opts, nil)
	if err != nil {
		return Requirements{}, err
	}
	var req C.WirehairV3Requirements
	rc := C.wirehair_v3_encoder_requirements_with_plan(st.raw, &desc.raw, &rawOpts, &req)
	runtime.KeepAlive(st)
	if err := checkResult(rc); err != nil {
		return Requirements{}, err
	}
	return fromRawRequirements(req), nil
}

// NewEncoderWithPlan initializes a fast plan-backed Encoder (using Direct-Form W for K <= 32 when SourceOwnedCopy or UseBorrowedImmutable is set).
func NewEncoderWithPlan(plan *Plan, desc Descriptor, message []byte, opts EncoderOptions) (*Encoder, error) {
	if plan == nil || plan.st == nil || desc.BlockCount() == 0 {
		return nil, ErrInvalidInput
	}
	if len(message) == 0 || uint64(len(message)) != desc.MessageBytes() {
		return nil, ErrInvalidSize
	}
	if opts.Workers > MaxWorkers {
		return nil, ErrInvalidInput
	}

	st := plan.st
	st.mu.RLock()
	if st.raw == nil || st.holder == nil {
		st.mu.RUnlock()
		return nil, ErrInvalidInput
	}
	rawPlan := st.raw
	holder := st.holder
	holder.refs.Add(1)
	st.mu.RUnlock()

	var pool *C.Wh3GoPool
	if opts.Workers > 1 {
		pool = C.wh3_go_pool_create(C.uint32_t(opts.Workers))
		if pool == nil {
			holder.release()
			return nil, ErrInvalidInput
		}
	}

	rawOpts, err := makeRawEncoderOptions(opts, pool)
	if err != nil {
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		holder.release()
		return nil, err
	}

	var rawReq C.WirehairV3Requirements
	if err := checkResult(C.wirehair_v3_encoder_requirements_with_plan(rawPlan, &desc.raw, &rawOpts, &rawReq)); err != nil {
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		holder.release()
		return nil, err
	}
	req := fromRawRequirements(rawReq)

	arena := C.wh3_go_aligned_alloc(C.size_t(req.ArenaAlignment), C.size_t(req.ArenaBytes))
	if arena == nil {
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		holder.release()
		return nil, ErrInvalidSize
	}

	var msgPtr unsafe.Pointer
	var borrowedBuf unsafe.Pointer
	if opts.effectivePolicy() == SourceBorrowedImmutable {
		borrowedBuf = C.wh3_go_malloc(C.size_t(len(message)))
		if borrowedBuf == nil {
			C.wh3_go_aligned_free(arena)
			if pool != nil {
				C.wh3_go_pool_destroy(pool)
			}
			holder.release()
			return nil, ErrInvalidSize
		}
		C.memcpy(borrowedBuf, unsafe.Pointer(&message[0]), C.size_t(len(message)))
		msgPtr = borrowedBuf
	} else {
		msgPtr = unsafe.Pointer(&message[0])
	}

	var rawEnc *C.WirehairV3Encoder
	rc := C.wirehair_v3_encoder_init_with_plan(
		rawPlan,
		&desc.raw,
		msgPtr,
		&rawOpts,
		arena,
		C.size_t(req.ArenaBytes),
		&rawEnc,
	)
	runtime.KeepAlive(message)
	if err := checkResult(rc); err != nil {
		if borrowedBuf != nil {
			C.free(borrowedBuf)
		}
		C.wh3_go_aligned_free(arena)
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		holder.release()
		return nil, err
	}

	e := &Encoder{
		raw:         rawEnc,
		arena:       arena,
		borrowedBuf: borrowedBuf,
		pool:        pool,
		planHolder:  holder,
		desc:        desc,
		req:         req,
	}
	runtime.SetFinalizer(e, (*Encoder).Close)
	return e, nil
}

// NewEncoder creates a plan-backed Encoder from p.
func (p *Plan) NewEncoder(desc Descriptor, message []byte, opts EncoderOptions) (*Encoder, error) {
	return NewEncoderWithPlan(p, desc, message, opts)
}

// Encoder is a Wirehair V3 encoder handle backed by a 64-byte-aligned C arena.
// Always call Close when finished to release C arena and worker pool resources.
type Encoder struct {
	mu          sync.RWMutex
	raw         *C.WirehairV3Encoder
	arena       unsafe.Pointer
	borrowedBuf unsafe.Pointer
	pool        *C.Wh3GoPool
	planHolder  *planArenaHolder
	desc        Descriptor
	req         Requirements
}

// NewEncoder creates a Wirehair V3 encoder for message.
func NewEncoder(desc Descriptor, message []byte, opts EncoderOptions) (*Encoder, error) {
	if desc.BlockCount() == 0 {
		return nil, ErrInvalidInput
	}
	if len(message) == 0 || uint64(len(message)) != desc.MessageBytes() {
		return nil, ErrInvalidSize
	}
	if opts.Workers > MaxWorkers {
		return nil, ErrInvalidInput
	}

	var pool *C.Wh3GoPool
	if opts.Workers > 1 {
		pool = C.wh3_go_pool_create(C.uint32_t(opts.Workers))
		if pool == nil {
			return nil, ErrInvalidInput
		}
	}

	rawOpts, err := makeRawEncoderOptions(opts, pool)
	if err != nil {
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		return nil, err
	}

	var rawReq C.WirehairV3Requirements
	if err := checkResult(C.wirehair_v3_encoder_requirements(&desc.raw, &rawOpts, &rawReq)); err != nil {
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		return nil, err
	}
	req := fromRawRequirements(rawReq)

	arena := C.wh3_go_aligned_alloc(C.size_t(req.ArenaAlignment), C.size_t(req.ArenaBytes))
	if arena == nil {
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		return nil, ErrInvalidSize
	}

	var msgPtr unsafe.Pointer
	var borrowedBuf unsafe.Pointer
	if opts.effectivePolicy() == SourceBorrowedImmutable {
		// Copy into C-owned memory so C's enc->borrowed_msg never holds a Go pointer past the cgo call.
		borrowedBuf = C.wh3_go_malloc(C.size_t(len(message)))
		if borrowedBuf == nil {
			C.wh3_go_aligned_free(arena)
			if pool != nil {
				C.wh3_go_pool_destroy(pool)
			}
			return nil, ErrInvalidSize
		}
		C.memcpy(borrowedBuf, unsafe.Pointer(&message[0]), C.size_t(len(message)))
		msgPtr = borrowedBuf
	} else {
		msgPtr = unsafe.Pointer(&message[0])
	}

	var rawEnc *C.WirehairV3Encoder
	rc := C.wirehair_v3_encoder_init(
		&desc.raw,
		msgPtr,
		&rawOpts,
		arena,
		C.size_t(req.ArenaBytes),
		&rawEnc,
	)
	runtime.KeepAlive(message)
	if err := checkResult(rc); err != nil {
		if borrowedBuf != nil {
			C.free(borrowedBuf)
		}
		C.wh3_go_aligned_free(arena)
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		return nil, err
	}

	e := &Encoder{
		raw:         rawEnc,
		arena:       arena,
		borrowedBuf: borrowedBuf,
		pool:        pool,
		desc:        desc,
		req:         req,
	}
	runtime.SetFinalizer(e, (*Encoder).Close)
	return e, nil
}

func (e *Encoder) arenaContainsGoRange(lo, hi uintptr) bool {
	if e == nil {
		return false
	}
	e.mu.RLock()
	defer e.mu.RUnlock()
	if e.arena == nil || e.req.ArenaBytes == 0 {
		return false
	}
	return C.wh3_go_arena_contains_range(
		e.arena,
		C.size_t(e.req.ArenaBytes),
		C.uintptr_t(lo),
		C.uintptr_t(hi),
	) != 0
}

// Close releases all native arena, borrowed copy, and thread-pool resources.
// Safe to call multiple times or concurrently with emit operations.
func (e *Encoder) Close() error {
	if e == nil {
		return nil
	}
	e.mu.Lock()
	defer e.mu.Unlock()
	runtime.SetFinalizer(e, nil)
	e.raw = nil
	if e.borrowedBuf != nil {
		C.free(e.borrowedBuf)
		e.borrowedBuf = nil
	}
	if e.arena != nil {
		C.wh3_go_aligned_free(e.arena)
		e.arena = nil
	}
	if e.pool != nil {
		C.wh3_go_pool_destroy(e.pool)
		e.pool = nil
	}
	if e.planHolder != nil {
		h := e.planHolder
		e.planHolder = nil
		h.release()
	}
	return nil
}

func (e *Encoder) Descriptor() Descriptor     { return e.desc }
func (e *Encoder) Requirements() Requirements { return e.req }

// EncodeBlock re-runs Stage E2 encoding against an attached BorrowedImmutable input buffer.
// Returns ErrNotReady if the encoder has been detached.
func (e *Encoder) EncodeBlock() error {
	if e == nil {
		return ErrInvalidInput
	}
	e.mu.Lock()
	defer e.mu.Unlock()
	if e.raw == nil {
		return ErrInvalidInput
	}
	rc := C.wirehair_v3_encoder_encode_block(e.raw)
	runtime.KeepAlive(e)
	return checkResult(rc)
}

// DetachInput detaches any BorrowedImmutable input buffer and frees the C-side input copy.
func (e *Encoder) DetachInput() error {
	if e == nil {
		return ErrInvalidInput
	}
	e.mu.Lock()
	defer e.mu.Unlock()
	if e.raw == nil {
		return ErrInvalidInput
	}
	rc := C.wirehair_v3_encoder_detach_input(e.raw)
	if err := checkResult(rc); err != nil {
		runtime.KeepAlive(e)
		return err
	}
	if e.borrowedBuf != nil {
		C.free(e.borrowedBuf)
		e.borrowedBuf = nil
	}
	runtime.KeepAlive(e)
	return nil
}

// EmitPacket emits any systematic (packetID < K) or repair (packetID >= K) packet.
func (e *Encoder) EmitPacket(packetID uint32) ([]byte, error) {
	if e == nil {
		return nil, ErrInvalidInput
	}
	capBytes := e.req.BlockBytes
	if e.req.BlockCount > 0 && packetID == e.req.BlockCount-1 {
		capBytes = e.req.FinalBlockBytes
	}
	out := make([]byte, capBytes)
	n, err := e.EmitPacketInto(packetID, out)
	if err != nil {
		return nil, err
	}
	return out[:n], nil
}

// EmitPacketInto writes a systematic or repair packet into dst and returns bytes written.
func (e *Encoder) EmitPacketInto(packetID uint32, dst []byte) (int, error) {
	if e == nil {
		return 0, ErrInvalidInput
	}
	e.mu.RLock()
	defer e.mu.RUnlock()
	if e.raw == nil {
		return 0, ErrInvalidInput
	}
	var dstPtr unsafe.Pointer
	if len(dst) > 0 {
		dstPtr = unsafe.Pointer(&dst[0])
	}
	capU32 := uint32(len(dst))
	if uint64(len(dst)) > math.MaxUint32 {
		capU32 = math.MaxUint32
	}
	var written C.uint32_t
	rc := C.wirehair_v3_encoder_emit_packet(
		e.raw,
		C.uint32_t(packetID),
		dstPtr,
		C.uint32_t(capU32),
		&written,
	)
	runtime.KeepAlive(e)
	if err := checkResult(rc); err != nil {
		return 0, err
	}
	return int(written), nil
}

// EmitRepair emits a single repair packet (repairID >= K).
func (e *Encoder) EmitRepair(repairID uint32) ([]byte, error) {
	if e == nil {
		return nil, ErrInvalidInput
	}
	out := make([]byte, e.req.BlockBytes)
	n, err := e.EmitRepairInto(repairID, out)
	if err != nil {
		return nil, err
	}
	return out[:n], nil
}

// EmitRepairInto writes a single repair packet (repairID >= K) into dst.
func (e *Encoder) EmitRepairInto(repairID uint32, dst []byte) (int, error) {
	if e == nil {
		return 0, ErrInvalidInput
	}
	e.mu.RLock()
	defer e.mu.RUnlock()
	if e.raw == nil {
		return 0, ErrInvalidInput
	}
	var dstPtr unsafe.Pointer
	if len(dst) > 0 {
		dstPtr = unsafe.Pointer(&dst[0])
	}
	capU32 := uint32(len(dst))
	if uint64(len(dst)) > math.MaxUint32 {
		capU32 = math.MaxUint32
	}
	var written C.uint32_t
	rc := C.wirehair_v3_encoder_emit_repair(
		e.raw,
		C.uint32_t(repairID),
		dstPtr,
		C.uint32_t(capU32),
		&written,
	)
	runtime.KeepAlive(e)
	if err := checkResult(rc); err != nil {
		return 0, err
	}
	return int(written), nil
}

// EmitRepairBatchFlat writes len(repairIDs) repair packets consecutively into flatOut
// (stride = BlockBytes). flatOut must be at least len(repairIDs)*BlockBytes bytes.
func (e *Encoder) EmitRepairBatchFlat(repairIDs []uint32, flatOut []byte) error {
	if e == nil {
		return ErrInvalidInput
	}
	e.mu.RLock()
	defer e.mu.RUnlock()
	if e.raw == nil {
		return ErrInvalidInput
	}
	if len(repairIDs) == 0 {
		return nil
	}
	if uint64(len(repairIDs)) > math.MaxUint32 {
		return ErrInvalidSize
	}
	need := uint64(len(repairIDs)) * uint64(e.req.BlockBytes)
	if uint64(len(flatOut)) < need {
		return ErrBufferTooSmall
	}
	rc := C.wh3_go_emit_repair_batch_flat(
		e.raw,
		(*C.uint32_t)(unsafe.Pointer(&repairIDs[0])),
		unsafe.Pointer(&flatOut[0]),
		C.uint32_t(len(repairIDs)),
		C.uint32_t(e.req.BlockBytes),
	)
	runtime.KeepAlive(e)
	return checkResult(rc)
}

// EmitRepairBatch allocates and returns len(repairIDs) repair packets in one batched call.
func (e *Encoder) EmitRepairBatch(repairIDs []uint32) ([][]byte, error) {
	if e == nil {
		return nil, ErrInvalidInput
	}
	if len(repairIDs) == 0 {
		return nil, nil
	}
	stride := int(e.req.BlockBytes)
	flat := make([]byte, len(repairIDs)*stride)
	if err := e.EmitRepairBatchFlat(repairIDs, flat); err != nil {
		return nil, err
	}
	res := make([][]byte, len(repairIDs))
	for i := range repairIDs {
		off := i * stride
		res[i] = flat[off : off+stride : off+stride]
	}
	return res, nil
}

// DecoderOptions configures Decoder creation.
type DecoderOptions struct {
	MaxExtraRepairs   uint32 // 0 uses default 16; max 1024.
	ISAOverride       ISAOverride
	Workers           uint32 // 0 or 1 = 1T; 2..63 = strip-parallel MT.
	UseExternalOutput bool   // Allocate K*BlockBytes output buffer outside arena.
}

func makeRawDecoderOptions(o DecoderOptions, pool *C.Wh3GoPool, extPtr unsafe.Pointer, extBytes uint64) (C.WirehairV3DecoderOptions, error) {
	if o.Workers > MaxWorkers {
		return C.WirehairV3DecoderOptions{}, ErrInvalidInput
	}
	var raw C.WirehairV3DecoderOptions
	raw.struct_bytes = C.uint32_t(unsafe.Sizeof(raw))
	raw.options_version = C.WIREHAIR_V3_API_VERSION
	raw.max_extra_repairs = C.uint32_t(o.MaxExtraRepairs)
	raw.isa_override = C.WirehairV3IsaOverride(o.ISAOverride)
	raw.external_output_buf = extPtr
	raw.external_output_bytes = C.uint64_t(extBytes)
	if pool != nil {
		raw.exec = C.wh3_go_pool_exec(pool)
	} else if o.Workers > 1 {
		raw.exec = C.wh3_go_probe_exec(C.uint32_t(o.Workers))
	} else {
		raw.exec.max_workers = 1
	}
	return raw, nil
}

// DecoderRequirements queries arena and geometry requirements for a decoder configuration.
func DecoderRequirements(desc Descriptor, opts DecoderOptions) (Requirements, error) {
	var extPtr unsafe.Pointer
	var extBytes uint64
	if opts.UseExternalOutput {
		extBytes = uint64(desc.BlockCount()) * uint64(desc.BlockBytes())
		// Non-null C-heap sentinel strictly for sizing (never dereferenced; avoids Go pointer in struct).
		sentinel := C.wh3_go_aligned_alloc(C.WIREHAIR_V3_ARENA_ALIGNMENT, C.WIREHAIR_V3_ARENA_ALIGNMENT)
		if sentinel == nil {
			return Requirements{}, ErrInvalidSize
		}
		defer C.wh3_go_aligned_free(sentinel)
		extPtr = sentinel
	}
	rawOpts, err := makeRawDecoderOptions(opts, nil, extPtr, extBytes)
	if err != nil {
		return Requirements{}, err
	}
	var req C.WirehairV3Requirements
	rc := C.wirehair_v3_decoder_requirements(&desc.raw, &rawOpts, &req)
	if err := checkResult(rc); err != nil {
		return Requirements{}, err
	}
	return fromRawRequirements(req), nil
}

// Decoder is a Wirehair V3 decoder handle backed by a 64-byte-aligned C arena.
// Always call Close when finished to release C arena, external output, and pool memory.
type Decoder struct {
	mu       sync.Mutex
	raw      *C.WirehairV3Decoder
	arena    unsafe.Pointer
	extBuf   unsafe.Pointer
	extBytes uint64
	pool     *C.Wh3GoPool
	desc     Descriptor
	req      Requirements
}

// NewDecoder creates a Wirehair V3 decoder for desc.
func NewDecoder(desc Descriptor, opts DecoderOptions) (*Decoder, error) {
	if desc.BlockCount() == 0 {
		return nil, ErrInvalidInput
	}
	if opts.Workers > MaxWorkers {
		return nil, ErrInvalidInput
	}

	var pool *C.Wh3GoPool
	if opts.Workers > 1 {
		pool = C.wh3_go_pool_create(C.uint32_t(opts.Workers))
		if pool == nil {
			return nil, ErrInvalidInput
		}
	}

	var extBuf unsafe.Pointer
	var extBytes uint64
	if opts.UseExternalOutput {
		extBytes = uint64(desc.BlockCount()) * uint64(desc.BlockBytes())
		extBuf = C.wh3_go_aligned_alloc(C.WIREHAIR_V3_ARENA_ALIGNMENT, C.size_t(extBytes))
		if extBuf == nil {
			if pool != nil {
				C.wh3_go_pool_destroy(pool)
			}
			return nil, ErrInvalidSize
		}
	}

	rawOpts, err := makeRawDecoderOptions(opts, pool, extBuf, extBytes)
	if err != nil {
		if extBuf != nil {
			C.wh3_go_aligned_free(extBuf)
		}
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		return nil, err
	}

	var rawReq C.WirehairV3Requirements
	if err := checkResult(C.wirehair_v3_decoder_requirements(&desc.raw, &rawOpts, &rawReq)); err != nil {
		if extBuf != nil {
			C.wh3_go_aligned_free(extBuf)
		}
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		return nil, err
	}
	req := fromRawRequirements(rawReq)

	arena := C.wh3_go_aligned_alloc(C.size_t(req.ArenaAlignment), C.size_t(req.ArenaBytes))
	if arena == nil {
		if extBuf != nil {
			C.wh3_go_aligned_free(extBuf)
		}
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		return nil, ErrInvalidSize
	}

	var rawDec *C.WirehairV3Decoder
	rc := C.wirehair_v3_decoder_init(
		&desc.raw,
		&rawOpts,
		arena,
		C.size_t(req.ArenaBytes),
		&rawDec,
	)
	if err := checkResult(rc); err != nil {
		C.wh3_go_aligned_free(arena)
		if extBuf != nil {
			C.wh3_go_aligned_free(extBuf)
		}
		if pool != nil {
			C.wh3_go_pool_destroy(pool)
		}
		return nil, err
	}

	d := &Decoder{
		raw:      rawDec,
		arena:    arena,
		extBuf:   extBuf,
		extBytes: extBytes,
		pool:     pool,
		desc:     desc,
		req:      req,
	}
	runtime.SetFinalizer(d, (*Decoder).Close)
	return d, nil
}

// Close releases all native arena, external output, and thread-pool memory.
// Safe to call multiple times or concurrently.
func (d *Decoder) Close() error {
	if d == nil {
		return nil
	}
	d.mu.Lock()
	defer d.mu.Unlock()
	runtime.SetFinalizer(d, nil)
	d.raw = nil
	if d.arena != nil {
		C.wh3_go_aligned_free(d.arena)
		d.arena = nil
	}
	if d.extBuf != nil {
		C.wh3_go_aligned_free(d.extBuf)
		d.extBuf = nil
		d.extBytes = 0
	}
	if d.pool != nil {
		C.wh3_go_pool_destroy(d.pool)
		d.pool = nil
	}
	return nil
}

func (d *Decoder) Descriptor() Descriptor     { return d.desc }
func (d *Decoder) Requirements() Requirements { return d.req }

// PushPacket ingests a received packet and attempts decode when ready.
// Returns (true, nil) when recovery is complete, (false, nil) when more packets are needed,
// or (false, err) on protocol/input errors.
func (d *Decoder) PushPacket(packetID uint32, data []byte) (bool, error) {
	if d == nil {
		return false, ErrInvalidInput
	}
	d.mu.Lock()
	defer d.mu.Unlock()
	if d.raw == nil {
		return false, ErrInvalidInput
	}
	if uint64(len(data)) > math.MaxUint32 {
		return false, ErrInvalidSize
	}
	var ptr unsafe.Pointer
	if len(data) > 0 {
		ptr = unsafe.Pointer(&data[0])
	}
	rc := C.wirehair_v3_decoder_push_packet(
		d.raw,
		C.uint32_t(packetID),
		ptr,
		C.uint32_t(len(data)),
	)
	runtime.KeepAlive(d)
	switch rc {
	case C.WirehairV3_Success:
		return true, nil
	case C.WirehairV3_NeedMore:
		return false, nil
	default:
		return false, Error(rc)
	}
}

// ReservedSlot is a zero-copy receive buffer slot reserved from Decoder.ReserveSlot.
// Call Commit (or Release) before closing the decoder.
type ReservedSlot struct {
	dec       *Decoder
	slot      uint32
	payload   []byte
	committed bool
}

func (s *ReservedSlot) SlotID() uint32 { return s.slot }

// Payload returns the writable slice backed directly by the decoder's C receive slot.
// Do not access this slice after Commit, Release, or Decoder.Close.
func (s *ReservedSlot) Payload() []byte {
	if s == nil || s.committed {
		return nil
	}
	return s.payload
}

// Commit commits dataBytes written into Payload() under packetID.
// Returns (true, nil) if L0 systematic fast-path completed, (false, nil) if more packets/try_decode are needed.
func (s *ReservedSlot) Commit(packetID uint32, dataBytes int) (bool, error) {
	if s == nil || s.dec == nil {
		return false, ErrInvalidInput
	}
	s.dec.mu.Lock()
	defer s.dec.mu.Unlock()
	if s.dec.raw == nil || s.committed {
		return false, ErrInvalidInput
	}
	s.committed = true
	s.payload = nil
	if dataBytes < 0 || uint64(dataBytes) > math.MaxUint32 {
		// Release slot cleanly before returning InvalidSize.
		C.wirehair_v3_decoder_commit_slot(s.dec.raw, C.uint32_t(s.slot), 0, 0)
		runtime.KeepAlive(s.dec)
		return false, ErrInvalidSize
	}
	rc := C.wirehair_v3_decoder_commit_slot(
		s.dec.raw,
		C.uint32_t(s.slot),
		C.uint32_t(packetID),
		C.uint32_t(dataBytes),
	)
	runtime.KeepAlive(s.dec)
	switch rc {
	case C.WirehairV3_Success:
		return true, nil
	case C.WirehairV3_NeedMore:
		return false, nil
	default:
		return false, Error(rc)
	}
}

// Release cancels an uncommitted slot reservation and returns it to the decoder pool.
func (s *ReservedSlot) Release() {
	if s == nil || s.dec == nil {
		return
	}
	s.dec.mu.Lock()
	defer s.dec.mu.Unlock()
	if s.dec.raw == nil || s.committed {
		return
	}
	s.committed = true
	s.payload = nil
	C.wirehair_v3_decoder_commit_slot(s.dec.raw, C.uint32_t(s.slot), 0, 0)
	runtime.KeepAlive(s.dec)
}

// ReserveSlot reserves a direct zero-copy receive buffer slot of size BlockBytes.
func (d *Decoder) ReserveSlot() (*ReservedSlot, error) {
	if d == nil {
		return nil, ErrInvalidInput
	}
	d.mu.Lock()
	defer d.mu.Unlock()
	if d.raw == nil {
		return nil, ErrInvalidInput
	}
	var slot C.uint32_t
	var buf unsafe.Pointer
	var capBytes C.uint32_t
	rc := C.wirehair_v3_decoder_reserve_slot(d.raw, &slot, &buf, &capBytes)
	runtime.KeepAlive(d)
	if err := checkResult(rc); err != nil {
		return nil, err
	}
	return &ReservedSlot{
		dec:     d,
		slot:    uint32(slot),
		payload: unsafe.Slice((*byte)(buf), int(capBytes)),
	}, nil
}

// TryDecode attempts to solve and reconstruct the message from all committed slots.
func (d *Decoder) TryDecode() (bool, error) {
	if d == nil {
		return false, ErrInvalidInput
	}
	d.mu.Lock()
	defer d.mu.Unlock()
	if d.raw == nil {
		return false, ErrInvalidInput
	}
	rc := C.wirehair_v3_decoder_try_decode(d.raw)
	runtime.KeepAlive(d)
	switch rc {
	case C.WirehairV3_Success:
		return true, nil
	case C.WirehairV3_NeedMore:
		return false, nil
	default:
		return false, Error(rc)
	}
}

// Recover copies out the reconstructed message after decoding completes.
func (d *Decoder) Recover() ([]byte, error) {
	if d == nil {
		return nil, ErrInvalidInput
	}
	out := make([]byte, d.desc.MessageBytes())
	n, err := d.RecoverInto(out)
	if err != nil {
		return nil, err
	}
	return out[:n], nil
}

// RecoverInto writes the reconstructed message into dst and returns bytes written.
func (d *Decoder) RecoverInto(dst []byte) (int, error) {
	if d == nil {
		return 0, ErrInvalidInput
	}
	d.mu.Lock()
	defer d.mu.Unlock()
	if d.raw == nil {
		return 0, ErrInvalidInput
	}
	var dstPtr unsafe.Pointer
	if len(dst) > 0 {
		dstPtr = unsafe.Pointer(&dst[0])
	}
	var written C.uint64_t
	rc := C.wirehair_v3_decoder_recover(
		d.raw,
		dstPtr,
		C.uint64_t(len(dst)),
		&written,
	)
	runtime.KeepAlive(d)
	if err := checkResult(rc); err != nil {
		return 0, err
	}
	return int(written), nil
}

// ExternalOutputView returns a zero-copy byte slice directly over the C-allocated external
// output buffer (when UseExternalOutput was enabled). Callers must keep d alive (e.g. via
// defer d.Close() or runtime.KeepAlive(d)) while reading the returned slice.
func (d *Decoder) ExternalOutputView() ([]byte, error) {
	if d == nil {
		return nil, ErrInvalidInput
	}
	d.mu.Lock()
	defer d.mu.Unlock()
	if d.raw == nil || d.extBuf == nil {
		return nil, ErrInvalidInput
	}
	var written C.uint64_t
	rc := C.wirehair_v3_decoder_recover(
		d.raw,
		d.extBuf,
		C.uint64_t(d.extBytes),
		&written,
	)
	runtime.KeepAlive(d)
	if err := checkResult(rc); err != nil {
		return nil, err
	}
	return unsafe.Slice((*byte)(d.extBuf), int(written)), nil
}

// RecoverBlock copies out a single reconstructed source block (0 <= blockID < K).
func (d *Decoder) RecoverBlock(blockID uint32) ([]byte, error) {
	if d == nil {
		return nil, ErrInvalidInput
	}
	capBytes := d.req.BlockBytes
	if d.req.BlockCount > 0 && blockID == d.req.BlockCount-1 {
		capBytes = d.req.FinalBlockBytes
	}
	out := make([]byte, capBytes)
	n, err := d.RecoverBlockInto(blockID, out)
	if err != nil {
		return nil, err
	}
	return out[:n], nil
}

// RecoverBlockInto copies a single reconstructed source block (0 <= blockID < K) into dst.
func (d *Decoder) RecoverBlockInto(blockID uint32, dst []byte) (int, error) {
	if d == nil {
		return 0, ErrInvalidInput
	}
	d.mu.Lock()
	defer d.mu.Unlock()
	if d.raw == nil {
		return 0, ErrInvalidInput
	}
	var dstPtr unsafe.Pointer
	if len(dst) > 0 {
		dstPtr = unsafe.Pointer(&dst[0])
	}
	capU32 := uint32(len(dst))
	if uint64(len(dst)) > math.MaxUint32 {
		capU32 = math.MaxUint32
	}
	var written C.uint32_t
	rc := C.wirehair_v3_decoder_recover_block(
		d.raw,
		C.uint32_t(blockID),
		dstPtr,
		C.uint32_t(capU32),
		&written,
	)
	runtime.KeepAlive(d)
	if err := checkResult(rc); err != nil {
		return 0, err
	}
	return int(written), nil
}

func (r Regime) String() string {
	switch r {
	case RegimePc16:
		return "Pc16"
	case RegimePc32:
		return "Pc32"
	default:
		return fmt.Sprintf("Regime(%d)", int32(r))
	}
}
