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
#cgo windows LDFLAGS: ${SRCDIR}/native/libwirehair_v3.a -lstdc++ -lm

#include "wirehair/wirehair_v3.h"
#include "wh3_go_bridge.h"
#include <stdlib.h>
#include <string.h>
*/
import "C"

import (
	"errors"
	"fmt"
	"math"
	"runtime"
	"sync"
	"sync/atomic"
	"unsafe"
)

const (
	EncodingVersion uint32 = C.WIREHAIR_V3_ENCODING_VERSION
	DescriptorBytes int    = C.WIREHAIR_V3_DESCRIPTOR_BYTES
	ArenaAlignment  uint32 = C.WIREHAIR_V3_ARENA_ALIGNMENT
	MinBlockBytes   uint32 = C.WIREHAIR_V3_MIN_BLOCK_BYTES
	MaxBlockBytes   uint32 = C.WIREHAIR_V3_MAX_BLOCK_BYTES
	MinBlocks       uint32 = C.WIREHAIR_V3_MIN_BLOCKS
	MaxBlocks       uint32 = C.WIREHAIR_V3_MAX_BLOCKS
	MaxWorkers      uint32 = C.WIREHAIR_V3_MAX_WORKERS
	ProfileDefault  uint64 = C.WIREHAIR_V3_PROFILE_DEFAULT

	// DefaultMaxDecoderMemoryBytes caps per-decoder allocations against oversized untrusted
	// wire descriptors (4 GiB on 64-bit platforms, 1 GiB on 32-bit platforms).
	DefaultMaxDecoderMemoryBytes uint64 = 1 << (30 + 2*(^uintptr(0)>>63))
)

// Error represents a non-success WirehairV3Result status code.
type Error int32

const (
	ErrNeedMore           Error = C.WirehairV3_NeedMore
	ErrInvalidInput       Error = C.WirehairV3_InvalidInput
	ErrInvalidSize        Error = C.WirehairV3_InvalidSize
	ErrUnsupportedVersion Error = C.WirehairV3_UnsupportedVersion
	ErrUnsupportedProfile Error = C.WirehairV3_UnsupportedProfile
	ErrCorruptPayload     Error = C.WirehairV3_CorruptPayload
	ErrUnsupportedISA     Error = C.WirehairV3_UnsupportedIsa
	ErrBufferTooSmall     Error = C.WirehairV3_BufferTooSmall
	ErrUnalignedArena     Error = C.WirehairV3_UnalignedArena
	ErrPoolFull           Error = C.WirehairV3_PoolFull
	ErrDuplicateConflict  Error = C.WirehairV3_DuplicateConflict
	ErrBadSeed            Error = C.WirehairV3_BadSeed
	ErrNotReady           Error = C.WirehairV3_NotReady
)

// ErrResourceExhausted indicates host memory allocation or worker-thread creation failed.
var ErrResourceExhausted = errors.New("wirehair: resource exhausted")

var (
	goAlignedAlloc = func(align, size uintptr) unsafe.Pointer {
		return C.wh3_go_aligned_alloc(C.size_t(align), C.size_t(size))
	}
	goPoolCreate = func(workers uint32) unsafe.Pointer {
		return unsafe.Pointer(C.wh3_go_pool_create(C.uint32_t(workers)))
	}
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
	if code < C.WirehairV3_Success || code > C.WirehairV3_UnsupportedIsa {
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
	ISANEON        ISAOverride = C.WirehairV3Isa_NEON
	ISANEONPMULL   ISAOverride = C.WirehairV3Isa_NEON_PMULL
	ISANEONSHA3    ISAOverride = C.WirehairV3Isa_NEON_SHA3
	ISAWASMSIMD128 ISAOverride = C.WirehairV3Isa_WASM_SIMD128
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

// ThreadPool owns one reference. Close prevents new bindings, while existing
// codecs keep the workers alive until their own Close.
type ThreadPool struct{ state *poolOwner }
type poolOwner struct {
	mu      sync.Mutex
	pool    *poolRef
	workers uint32
}
type poolRef struct {
	refs atomic.Int64
	raw  *C.Wh3GoPool
}

func (p *poolRef) release() {
	if p != nil && p.refs.Add(-1) == 0 && p.raw != nil {
		C.wh3_go_pool_destroy(p.raw)
	}
}
func bindPool(workers uint32, shared *ThreadPool) (*poolRef, error) {
	if shared != nil {
		s := shared.state
		if s == nil || (workers != 0 && workers != s.workers) {
			return nil, ErrInvalidInput
		}
		s.mu.Lock()
		defer s.mu.Unlock()
		if s.pool == nil {
			return nil, ErrInvalidInput
		}
		s.pool.refs.Add(1)
		return s.pool, nil
	}
	if workers > MaxWorkers {
		return nil, ErrInvalidInput
	}
	p := new(poolRef)
	if workers > 1 {
		p.raw = (*C.Wh3GoPool)(goPoolCreate(workers))
		if p.raw == nil {
			return nil, ErrResourceExhausted
		}
	}
	p.refs.Store(1)
	return p, nil
}

func NewThreadPool(workers uint32) (*ThreadPool, error) {
	if workers == 0 {
		return nil, ErrInvalidInput
	}
	p, err := bindPool(workers, nil)
	if err != nil {
		return nil, err
	}
	s := &poolOwner{pool: p, workers: workers}
	runtime.SetFinalizer(s, (*poolOwner).close)
	return &ThreadPool{s}, nil
}
func (s *poolOwner) close() {
	s.mu.Lock()
	defer s.mu.Unlock()
	runtime.SetFinalizer(s, nil)
	s.pool.release()
	s.pool = nil
}
func (p *ThreadPool) Close() error {
	if p != nil && p.state != nil {
		p.state.close()
	}
	return nil
}

// EncoderOptions binds either an existing pool or a private worker count.
type EncoderOptions struct {
	Pool        *ThreadPool
	ISAOverride ISAOverride
	Workers     uint32
}

func makeRawEncoderOptions(o EncoderOptions, pool *C.Wh3GoPool) (C.WirehairV3EncoderOptions, error) {
	if o.Pool != nil {
		if o.Pool.state == nil || (o.Workers != 0 && o.Workers != o.Pool.state.workers) {
			return C.WirehairV3EncoderOptions{}, ErrInvalidInput
		}
		o.Workers = o.Pool.state.workers
	}
	if o.Workers > MaxWorkers || o.ISAOverride < ISAAuto || o.ISAOverride > ISAWASMSIMD128 {
		return C.WirehairV3EncoderOptions{}, ErrInvalidInput
	}
	var raw C.WirehairV3EncoderOptions
	raw.isa_override = C.WirehairV3IsaOverride(o.ISAOverride)
	raw.strip_resident = 0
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
	Pool              *ThreadPool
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
	if o.Pool != nil {
		if o.Pool.state == nil || (o.Workers != 0 && o.Workers != o.Pool.state.workers) {
			return C.WirehairV3PlanOptions{}, ErrInvalidInput
		}
		o.Workers = o.Pool.state.workers
	}
	if o.Workers > MaxWorkers || o.ISAOverride < ISAAuto || o.ISAOverride > ISAWASMSIMD128 {
		return C.WirehairV3PlanOptions{}, ErrInvalidInput
	}
	var raw C.WirehairV3PlanOptions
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
	pool, err := bindPool(opts.Workers, opts.Pool)
	if err != nil {
		return nil, err
	}
	defer pool.release()
	rawOpts, err := makeRawPlanOptions(opts, pool.raw)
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
	if req.ArenaBytes > uint64(^uintptr(0)) {
		return nil, ErrInvalidSize
	}
	arena := goAlignedAlloc(uintptr(req.ArenaAlignment), uintptr(req.ArenaBytes))
	if arena == nil {
		return nil, ErrResourceExhausted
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

// NewEncoderWithPlan binds a reusable plan and snapshots message.
func NewEncoderWithPlan(plan *Plan, desc Descriptor, message []byte, opts EncoderOptions) (*Encoder, error) {
	if plan == nil || plan.st == nil {
		return nil, ErrInvalidInput
	}
	return newEncoder(plan, desc, message, opts)
}

// NewEncoder creates a plan-backed Encoder from p.
func (p *Plan) NewEncoder(desc Descriptor, message []byte, opts EncoderOptions) (*Encoder, error) {
	return NewEncoderWithPlan(p, desc, message, opts)
}

// Encoder is a Wirehair V3 encoder handle backed by a 64-byte-aligned C arena.
// Always call Close when finished to release C arena and worker pool resources.
type Encoder struct {
	mu         sync.RWMutex
	raw        *C.WirehairV3Encoder
	arena      unsafe.Pointer
	pool       *poolRef
	planHolder *planArenaHolder
	desc       Descriptor
	req        Requirements
}

// NewEncoder creates a Wirehair V3 encoder for message.
func NewEncoder(desc Descriptor, message []byte, opts EncoderOptions) (*Encoder, error) {
	return newEncoder(nil, desc, message, opts)
}

func newEncoder(plan *Plan, desc Descriptor, message []byte, opts EncoderOptions) (*Encoder, error) {
	if desc.BlockCount() == 0 {
		return nil, ErrInvalidInput
	}
	if len(message) == 0 || uint64(len(message)) != desc.MessageBytes() {
		return nil, ErrInvalidSize
	}
	pool, err := bindPool(opts.Workers, opts.Pool)
	if err != nil {
		return nil, err
	}
	e := &Encoder{desc: desc, pool: pool}
	defer func() {
		if e.raw == nil {
			e.Close()
		}
	}()
	o, err := makeRawEncoderOptions(opts, pool.raw)
	if err != nil {
		return nil, err
	}
	var req C.WirehairV3Requirements
	var rp *C.WirehairV3EncoderPlan
	if plan != nil {
		st := plan.st
		st.mu.RLock()
		rp = st.raw
		if rp != nil {
			e.planHolder = st.holder
			e.planHolder.refs.Add(1)
		}
		st.mu.RUnlock()
		if rp == nil {
			return nil, ErrInvalidInput
		}
		err = checkResult(C.wirehair_v3_encoder_requirements_with_plan(rp, &desc.raw, &o, &req))
	} else {
		err = checkResult(C.wirehair_v3_encoder_requirements(&desc.raw, &o, &req))
	}
	if err != nil {
		return nil, err
	}
	e.req = fromRawRequirements(req)
	if e.req.ArenaBytes > math.MaxInt {
		return nil, ErrInvalidSize
	}
	n := C.size_t(req.arena_bytes)
	e.arena = goAlignedAlloc(uintptr(req.arena_alignment), uintptr(req.arena_bytes))
	if e.arena == nil {
		return nil, ErrResourceExhausted
	}
	var raw *C.WirehairV3Encoder
	if rp != nil {
		err = checkResult(C.wirehair_v3_encoder_init_with_plan(rp, &desc.raw, unsafe.Pointer(&message[0]), &o, e.arena, n, &raw))
	} else {
		err = checkResult(C.wirehair_v3_encoder_init(&desc.raw, unsafe.Pointer(&message[0]), &o, e.arena, n, &raw))
	}
	if err != nil {
		return nil, err
	}
	e.raw = raw
	runtime.SetFinalizer(e, (*Encoder).Close)
	return e, nil
}

// Close releases all native arena and thread-pool resources.
// Safe to call multiple times or concurrently with emit operations.
func (e *Encoder) Close() error {
	if e == nil {
		return nil
	}
	e.mu.Lock()
	defer e.mu.Unlock()
	runtime.SetFinalizer(e, nil)
	e.raw = nil
	if e.arena != nil {
		C.wh3_go_aligned_free(e.arena)
		e.arena = nil
	}
	if e.pool != nil {
		e.pool.release()
		e.pool = nil
	}
	if e.planHolder != nil {
		h := e.planHolder
		e.planHolder = nil
		h.release()
	}
	return nil
}

func (e *Encoder) Descriptor() Descriptor {
	if e == nil {
		return Descriptor{}
	}
	return e.desc
}
func (e *Encoder) Requirements() Requirements {
	if e == nil {
		return Requirements{}
	}
	return e.req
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

// EmitRange writes count consecutive repair IDs. Zero stride packs blocks.
func (e *Encoder) EmitRange(first, count uint32, dst []byte, stride int) error {
	return e.emit(true, first, count, nil, dst, stride)
}

// EmitRepairs writes explicitly selected IDs in order.
func (e *Encoder) EmitRepairs(ids []uint32, dst []byte, stride int) error {
	if uint64(len(ids)) > math.MaxUint32 {
		return ErrInvalidSize
	}
	return e.emit(false, 0, uint32(len(ids)), ids, dst, stride)
}

func (e *Encoder) emit(consecutive bool, first, count uint32, ids []uint32, dst []byte, stride int) error {
	if e == nil {
		return ErrInvalidInput
	}
	e.mu.RLock()
	defer e.mu.RUnlock()
	if e.raw == nil {
		return ErrInvalidInput
	}
	if stride == 0 {
		stride = int(e.desc.BlockBytes())
	}
	if stride < int(e.desc.BlockBytes()) {
		return ErrInvalidSize
	}
	if count > 0 && uint64(stride) > uint64(^uintptr(0))/uint64(count) {
		return ErrInvalidSize
	}
	if count > 0 && uint64(stride) > uint64(len(dst))/uint64(count) {
		return ErrBufferTooSmall
	}
	ptr := unsafe.Pointer(unsafe.SliceData(dst))
	if !consecutive {
		return checkResult(C.wirehair_v3_encoder_emit_repairs(e.raw, (*C.uint32_t)(unsafe.Pointer(unsafe.SliceData(ids))), C.uint32_t(count), ptr, C.size_t(stride)))
	}
	return checkResult(C.wirehair_v3_encoder_emit_range(e.raw, C.uint32_t(first), C.uint32_t(count), ptr, C.size_t(stride)))
}

// DecoderOptions configures Decoder creation.
type DecoderOptions struct {
	Pool              *ThreadPool
	MaxExtraRepairs   uint32 // 0 uses default 16; max 1024.
	ISAOverride       ISAOverride
	Workers           uint32 // 0 or 1 = 1T; 2..63 = strip-parallel MT.
	UseExternalOutput bool   // Allocate K*BlockBytes output buffer outside arena.
	MaxMemoryBytes    uint64 // 0 uses DefaultMaxDecoderMemoryBytes; math.MaxUint64 disables cap.
}

func makeRawDecoderOptions(o DecoderOptions, pool *C.Wh3GoPool, extPtr unsafe.Pointer, extBytes uint64) (C.WirehairV3DecoderOptions, error) {
	if o.Pool != nil {
		if o.Pool.state == nil || (o.Workers != 0 && o.Workers != o.Pool.state.workers) {
			return C.WirehairV3DecoderOptions{}, ErrInvalidInput
		}
		o.Workers = o.Pool.state.workers
	}
	if o.Workers > MaxWorkers || o.ISAOverride < ISAAuto || o.ISAOverride > ISAWASMSIMD128 {
		return C.WirehairV3DecoderOptions{}, ErrInvalidInput
	}
	var raw C.WirehairV3DecoderOptions
	raw.max_extra_repairs = C.uint32_t(o.MaxExtraRepairs)
	raw.isa_override = C.WirehairV3IsaOverride(o.ISAOverride)
	if o.UseExternalOutput {
		raw.use_external_output = 1
	}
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
	rawOpts, err := makeRawDecoderOptions(opts, nil, nil, 0)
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

// ExternalOutputBytes returns the padded size, or zero for invalid geometry.
func ExternalOutputBytes(messageBytes uint64, blockBytes uint32) uint64 {
	return uint64(C.wirehair_v3_external_output_bytes(C.uint64_t(messageBytes), C.uint32_t(blockBytes)))
}

// Decoder pins Go byte arrays for the lifetime of its native handle. Returned
// slices keep their underlying arrays alive even after Close or finalization.
type Decoder struct {
	mu   sync.RWMutex
	raw  *C.WirehairV3Decoder
	pins runtime.Pinner
	pool *poolRef
	desc Descriptor
	req  Requirements
}

func (d *Decoder) storage(n uint64) unsafe.Pointer {
	b := make([]byte, int(n)+63)
	i := (-uintptr(unsafe.Pointer(&b[0]))) & 63
	d.pins.Pin(&b[i])
	return unsafe.Pointer(&b[i])
}

func NewDecoder(desc Descriptor, opts DecoderOptions) (*Decoder, error) {
	if desc.BlockCount() == 0 {
		return nil, ErrInvalidInput
	}
	req, err := DecoderRequirements(desc, opts)
	if err != nil {
		return nil, err
	}
	var extBytes uint64
	if opts.UseExternalOutput {
		extBytes = ExternalOutputBytes(desc.MessageBytes(), desc.BlockBytes())
	}
	maxMem := opts.MaxMemoryBytes
	if maxMem == 0 {
		maxMem = DefaultMaxDecoderMemoryBytes
	}
	if req.ArenaBytes > maxMem || extBytes > maxMem-req.ArenaBytes {
		return nil, ErrInvalidSize
	}
	if req.ArenaBytes > math.MaxInt-63 || extBytes > math.MaxInt-63 {
		return nil, ErrInvalidSize
	}
	pool, err := bindPool(opts.Workers, opts.Pool)
	if err != nil {
		return nil, err
	}
	d := &Decoder{desc: desc, req: req, pool: pool}
	var ext unsafe.Pointer
	if extBytes != 0 {
		ext = d.storage(extBytes)
	}
	o, err := makeRawDecoderOptions(opts, pool.raw, ext, extBytes)
	var raw *C.WirehairV3Decoder
	if err == nil {
		err = checkResult(C.wirehair_v3_decoder_init(&desc.raw, &o, d.storage(req.ArenaBytes), C.size_t(req.ArenaBytes), &raw))
	}
	if err != nil {
		d.Close()
		return nil, err
	}
	d.raw = raw
	runtime.SetFinalizer(d, (*Decoder).Close)
	return d, nil
}

func (d *Decoder) Close() error {
	if d == nil {
		return nil
	}
	d.mu.Lock()
	defer d.mu.Unlock()
	runtime.SetFinalizer(d, nil)
	d.raw = nil
	d.pool.release()
	d.pool = nil
	d.pins.Unpin()
	return nil
}

func (d *Decoder) Descriptor() Descriptor {
	if d == nil {
		return Descriptor{}
	}
	return d.desc
}
func (d *Decoder) Requirements() Requirements {
	if d == nil {
		return Requirements{}
	}
	return d.req
}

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
// Finish with Commit or Abort. Copies share the same settlement state.
type ReservedSlot struct{ *slotState }
type slotState struct {
	dec     *Decoder
	slot    uint32
	payload []byte
	settled bool
}

func (s *ReservedSlot) SlotID() uint32 {
	if s == nil || s.slotState == nil {
		return 0
	}
	return s.slot
}

// Payload is writable only until Commit, Abort or Close. Finish writing
// before calling any of those operations.
func (s *ReservedSlot) Payload() []byte {
	if s == nil || s.slotState == nil {
		return nil
	}
	d := s.dec
	d.mu.RLock()
	defer d.mu.RUnlock()
	if s.settled || d.raw == nil {
		return nil
	}
	return s.payload
}

func (s *ReservedSlot) Commit(packetID uint32, dataBytes int) (bool, error) {
	if s == nil || s.slotState == nil {
		return false, ErrInvalidInput
	}
	d := s.dec
	d.mu.Lock()
	defer d.mu.Unlock()
	if s.settled || d.raw == nil {
		return false, ErrInvalidInput
	}
	s.settled = true
	if dataBytes <= 0 || dataBytes > len(s.payload) {
		C.wirehair_v3_decoder_abort_slot(d.raw, C.uint32_t(s.slot))
		return false, ErrInvalidSize
	}
	rc := C.wirehair_v3_decoder_commit_slot(d.raw, C.uint32_t(s.slot), C.uint32_t(packetID), C.uint32_t(dataBytes))
	if rc == C.WirehairV3_NeedMore {
		return false, nil
	}
	return rc == C.WirehairV3_Success, checkResult(rc)
}

func (s *ReservedSlot) Abort() error {
	if s == nil || s.slotState == nil {
		return ErrInvalidInput
	}
	d := s.dec
	d.mu.Lock()
	defer d.mu.Unlock()
	if s.settled || d.raw == nil {
		return ErrInvalidInput
	}
	s.settled = true
	return checkResult(C.wirehair_v3_decoder_abort_slot(d.raw, C.uint32_t(s.slot)))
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
	return &ReservedSlot{&slotState{
		dec:     d,
		slot:    uint32(slot),
		payload: unsafe.Slice((*byte)(buf), int(capBytes)),
	}}, nil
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
	d.mu.RLock()
	if d.raw == nil {
		d.mu.RUnlock()
		return nil, ErrInvalidInput
	}
	msgBytes := d.desc.MessageBytes()
	if msgBytes > math.MaxInt {
		d.mu.RUnlock()
		return nil, ErrInvalidSize
	}
	var probe C.uint64_t
	rc := C.wirehair_v3_decoder_recover(d.raw, nil, 0, &probe)
	runtime.KeepAlive(d)
	d.mu.RUnlock()
	if rc != C.WirehairV3_BufferTooSmall && rc != C.WirehairV3_Success {
		return nil, Error(rc)
	}
	out := make([]byte, int(msgBytes))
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
	d.mu.RLock()
	defer d.mu.RUnlock()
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

// MessageView returns the exact message as a zero-copy, read-only-by-contract
// slice. The slice remains valid across Close and garbage collection.
func (d *Decoder) MessageView() ([]byte, error) {
	if d == nil {
		return nil, ErrInvalidInput
	}
	d.mu.RLock()
	defer d.mu.RUnlock()
	if d.raw == nil {
		return nil, ErrInvalidInput
	}
	var ptr unsafe.Pointer
	var n C.uint64_t
	if err := checkResult(C.wirehair_v3_decoder_message_view(d.raw, &ptr, &n)); err != nil {
		return nil, err
	}
	return unsafe.Slice((*byte)(ptr), int(n)), nil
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
	d.mu.RLock()
	defer d.mu.RUnlock()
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
