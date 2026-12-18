package wirehair

import (
	"bytes"
	"encoding/binary"
	"runtime"
	"sync"
	"testing"
	"unsafe"
)

func makePayload(n int, salt uint64) []byte {
	out := make([]byte, n)
	x := salt ^ 0x9E3779B97F4A7C15
	for off := 0; off < n; off += 8 {
		x += 0x9E3779B97F4A7C15
		z := x
		z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9
		z = (z ^ (z >> 27)) * 0x94D049BB133111EB
		z ^= z >> 31
		var tmp [8]byte
		binary.LittleEndian.PutUint64(tmp[:], z)
		copy(out[off:], tmp[:])
	}
	return out
}

func roundtripCase(t *testing.T, k, blockBytes, finalBytes, dropEvery, workers uint32, useExternal bool) {
	t.Helper()
	msgBytes := uint64(k-1)*uint64(blockBytes) + uint64(finalBytes)
	msg := makePayload(int(msgBytes), uint64(k)*131+uint64(blockBytes))

	desc, err := NewDescriptor(msgBytes, blockBytes, 1)
	if err != nil {
		t.Fatalf("NewDescriptor(K=%d, S=%d): %v", k, blockBytes, err)
	}
	if desc.BlockCount() != k || desc.FinalBlockBytes() != finalBytes {
		t.Fatalf("geometry mismatch: got K=%d final=%d, want K=%d final=%d",
			desc.BlockCount(), desc.FinalBlockBytes(), k, finalBytes)
	}

	encOpts := EncoderOptions{Workers: workers}
	encReq, err := EncoderRequirements(desc, encOpts)
	if err != nil {
		t.Fatalf("EncoderRequirements: %v", err)
	}
	wantRegime := RegimePc16
	if k > 58368 {
		wantRegime = RegimePc32
	}
	if encReq.Regime != wantRegime {
		t.Fatalf("K=%d regime got %v, want %v", k, encReq.Regime, wantRegime)
	}

	enc, err := NewEncoder(desc, msg, encOpts)
	if err != nil {
		t.Fatalf("NewEncoder: %v", err)
	}
	defer enc.Close()

	decOpts := DecoderOptions{
		MaxExtraRepairs:   32,
		Workers:           workers,
		UseExternalOutput: useExternal,
	}
	decReq, err := DecoderRequirements(desc, decOpts)
	if err != nil {
		t.Fatalf("DecoderRequirements: %v", err)
	}
	if decReq.ArenaAlignment != ArenaAlignment {
		t.Fatalf("unexpected arena alignment %d", decReq.ArenaAlignment)
	}

	dec, err := NewDecoder(desc, decOpts)
	if err != nil {
		t.Fatalf("NewDecoder: %v", err)
	}
	defer dec.Close()

	pkt := make([]byte, blockBytes)
	received := uint32(0)
	decoded := false

	for id := uint32(0); id < k; id++ {
		if dropEvery > 0 && id%dropEvery == 0 {
			continue
		}
		n, err := enc.EmitPacketInto(id, pkt)
		if err != nil {
			t.Fatalf("EmitPacketInto(%d): %v", id, err)
		}
		ok, err := dec.PushPacket(id, pkt[:n])
		if err != nil {
			t.Fatalf("PushPacket(%d): %v", id, err)
		}
		received++
		if ok {
			decoded = true
			break
		}
	}

	for rid := k; !decoded; rid++ {
		n, err := enc.EmitRepairInto(rid, pkt)
		if err != nil {
			t.Fatalf("EmitRepairInto(%d): %v", rid, err)
		}
		ok, err := dec.PushPacket(rid, pkt[:n])
		if err != nil {
			t.Fatalf("PushPacket(repair %d): %v", rid, err)
		}
		received++
		if ok {
			decoded = true
		}
		if received > k+16 {
			t.Fatalf("K=%d S=%d exceeded repair overhead budget (%d pkts)", k, blockBytes, received)
		}
	}

	// Spot-check single-block recovery.
	for _, bid := range []uint32{0, k / 2, k - 1} {
		blk, err := dec.RecoverBlock(bid)
		if err != nil {
			t.Fatalf("RecoverBlock(%d): %v", bid, err)
		}
		off := int(bid) * int(blockBytes)
		wantLen := int(blockBytes)
		if bid+1 == k {
			wantLen = int(finalBytes)
		}
		if !bytes.Equal(blk, msg[off:off+wantLen]) {
			t.Fatalf("RecoverBlock(%d) payload mismatch", bid)
		}
	}

	if useExternal {
		view, err := dec.ExternalOutputView()
		if err != nil {
			t.Fatalf("ExternalOutputView: %v", err)
		}
		if !bytes.Equal(view, msg) {
			t.Fatalf("ExternalOutputView mismatch for K=%d S=%d", k, blockBytes)
		}
	}

	recovered, err := dec.Recover()
	if err != nil {
		t.Fatalf("Recover: %v", err)
	}
	if !bytes.Equal(recovered, msg) {
		t.Fatalf("Recover payload mismatch for K=%d S=%d", k, blockBytes)
	}
}

func TestDiagnosticsAndDescriptorRoundtrip(t *testing.T) {
	if got := ResultString(0); got != "WirehairV3_Success" {
		t.Fatalf("ResultString(0) = %q", got)
	}
	if ErrPoolFull.Error() != "WirehairV3_PoolFull" {
		t.Fatalf("ErrPoolFull.Error() = %q", ErrPoolFull.Error())
	}
	if autoISA := ActiveISAName(ISAAuto); autoISA == "" {
		t.Fatal("ActiveISAName(ISAAuto) returned empty")
	}
	if scalarISA := ActiveISAName(ISAScalar); scalarISA != "Scalar" {
		t.Fatalf("ActiveISAName(ISAScalar) = %q, want Scalar", scalarISA)
	}

	desc, err := NewDescriptor(123456, 1408, 42)
	if err != nil {
		t.Fatalf("NewDescriptor: %v", err)
	}
	wire, err := desc.Serialize()
	if err != nil {
		t.Fatalf("Serialize: %v", err)
	}
	if string(wire[:4]) != "WHV3" {
		t.Fatalf("bad magic %q", wire[:4])
	}
	parsed, err := ValidateDescriptor(wire[:])
	if err != nil {
		t.Fatalf("ValidateDescriptor: %v", err)
	}
	if parsed != desc || parsed.EncodingVersion() != EncodingVersion || parsed.ProfileID() != ProfileDefault || parsed.Seed() != 42 {
		t.Fatalf("parsed descriptor mismatch: %+v vs %+v", parsed, desc)
	}

	bad := wire
	bad[0] = 'X'
	if _, err := ValidateDescriptor(bad[:]); err != ErrInvalidInput {
		t.Fatalf("expected ErrInvalidInput on bad magic, got %v", err)
	}
	if _, err := ValidateDescriptor(wire[:16]); err != ErrInvalidSize {
		t.Fatalf("expected ErrInvalidSize on short wire, got %v", err)
	}
}

func TestRoundtripSmallOddAndMid1T(t *testing.T) {
	roundtripCase(t, 2, 7, 7, 2, 1, false)
	roundtripCase(t, 3, 13, 5, 3, 1, false)
	roundtripCase(t, 7, 37, 11, 2, 1, true)
	roundtripCase(t, 64, 1408, 777, 5, 1, false)
	roundtripCase(t, 512, 1024, 333, 4, 1, true)
	roundtripCase(t, 4096, 1408, 999, 10, 1, false)
}

func TestRoundtripLargePc32AndMaxK262144(t *testing.T) {
	roundtripCase(t, 65536, 16, 11, 100, 1, true)
	roundtripCase(t, 262144, 16, 13, 250, 1, true)
	roundtripCase(t, 262144, 16, 13, 250, 4, true)
}

func TestRoundtripMultithreaded(t *testing.T) {
	roundtripCase(t, 2048, 2048, 1234, 4, 4, false)
	roundtripCase(t, 4096, 4096, 2049, 5, 4, true)
}

func TestBorrowedEncodeDetachAndBatchEmit(t *testing.T) {
	const k = uint32(64)
	const blockBytes = uint32(512)
	msg := makePayload(int(k*blockBytes), 999)
	desc, err := NewDescriptor(uint64(len(msg)), blockBytes, 7)
	if err != nil {
		t.Fatalf("NewDescriptor: %v", err)
	}

	enc, err := NewEncoder(desc, msg, EncoderOptions{UseBorrowedImmutable: true})
	if err != nil {
		t.Fatalf("NewEncoder(BorrowedImmutable): %v", err)
	}
	defer enc.Close()

	if err := enc.EncodeBlock(); err != nil {
		t.Fatalf("EncodeBlock on BorrowedImmutable: %v", err)
	}
	repBefore, err := enc.EmitRepair(k + 3)
	if err != nil {
		t.Fatalf("EmitRepair before detach: %v", err)
	}

	if err := enc.DetachInput(); err != nil {
		t.Fatalf("DetachInput: %v", err)
	}
	if err := enc.EncodeBlock(); err != ErrNotReady {
		t.Fatalf("expected ErrNotReady after DetachInput, got %v", err)
	}
	repAfter, err := enc.EmitRepair(k + 3)
	if err != nil {
		t.Fatalf("EmitRepair after detach: %v", err)
	}
	if !bytes.Equal(repBefore, repAfter) {
		t.Fatal("repair mismatch across detach")
	}

	ids := make([]uint32, 16)
	for i := range ids {
		ids[i] = k + uint32(i)
	}
	batch, err := enc.EmitRepairBatch(ids)
	if err != nil {
		t.Fatalf("EmitRepairBatch: %v", err)
	}
	for i, rid := range ids {
		single, err := enc.EmitRepair(rid)
		if err != nil {
			t.Fatalf("EmitRepair(%d): %v", rid, err)
		}
		if !bytes.Equal(batch[i], single) {
			t.Fatalf("batch[%d] mismatch", i)
		}
	}

	// OwnedCopy parity check.
	oc, err := NewEncoder(desc, msg, EncoderOptions{SourcePolicy: SourceOwnedCopy})
	if err != nil {
		t.Fatalf("NewEncoder(OwnedCopy): %v", err)
	}
	defer oc.Close()
	repOC, err := oc.EmitRepair(k + 3)
	if err != nil {
		t.Fatalf("OwnedCopy EmitRepair: %v", err)
	}
	if !bytes.Equal(repOC, repAfter) {
		t.Fatal("OwnedCopy parity mismatch")
	}
}

func TestZeroCopyReserveCommitAndConcurrentEmit(t *testing.T) {
	const k = uint32(64)
	const blockBytes = uint32(1024)
	const finalBytes = uint32(555)
	msgBytes := uint64(k-1)*uint64(blockBytes) + uint64(finalBytes)
	msg := makePayload(int(msgBytes), 4242)
	desc, err := NewDescriptor(msgBytes, blockBytes, 3)
	if err != nil {
		t.Fatalf("NewDescriptor: %v", err)
	}

	enc, err := NewEncoder(desc, msg, EncoderOptions{Workers: 4})
	if err != nil {
		t.Fatalf("NewEncoder: %v", err)
	}
	defer enc.Close()

	dec, err := NewDecoder(desc, DecoderOptions{MaxExtraRepairs: 16, Workers: 4})
	if err != nil {
		t.Fatalf("NewDecoder: %v", err)
	}
	defer dec.Close()

	// Verify Release returns reserved slots cleanly without leaking.
	for i := 0; i < 32; i++ {
		slot, err := dec.ReserveSlot()
		if err != nil {
			t.Fatalf("ReserveSlot release test #%d: %v", i, err)
		}
		if len(slot.Payload()) != int(blockBytes) {
			t.Fatalf("unexpected slot payload len %d", len(slot.Payload()))
		}
		slot.Release()
	}

	// Concurrent EmitRepairBatch across goroutines + scalar parity.
	encScalar, err := NewEncoder(desc, msg, EncoderOptions{ISAOverride: ISAScalar})
	if err != nil {
		t.Fatalf("scalar encoder: %v", err)
	}
	defer encScalar.Close()
	ids := make([]uint32, 16)
	for i := range ids {
		ids[i] = k + uint32(i)
	}
	wantBatch, err := encScalar.EmitRepairBatch(ids)
	if err != nil {
		t.Fatalf("scalar EmitRepairBatch: %v", err)
	}

	var wg sync.WaitGroup
	errCh := make(chan error, 4)
	for g := 0; g < 4; g++ {
		wg.Add(1)
		go func() {
			defer wg.Done()
			gotBatch, err := enc.EmitRepairBatch(ids)
			if err != nil {
				errCh <- err
				return
			}
			for i := range wantBatch {
				if !bytes.Equal(gotBatch[i], wantBatch[i]) {
					errCh <- ErrInvalidInput
					return
				}
			}
		}()
	}
	wg.Wait()
	close(errCh)
	for err := range errCh {
		t.Fatalf("concurrent emit failed: %v", err)
	}

	// Zero-copy reserve -> fill -> commit -> try_decode (drop first 8 systematic packets).
	for pid := uint32(8); ; pid++ {
		slot, err := dec.ReserveSlot()
		if err != nil {
			t.Fatalf("ReserveSlot(pid=%d): %v", pid, err)
		}
		n, err := enc.EmitPacketInto(pid, slot.Payload())
		if err != nil {
			slot.Release()
			t.Fatalf("EmitPacketInto(%d): %v", pid, err)
		}
		done, err := slot.Commit(pid, n)
		if err != nil {
			t.Fatalf("Commit(%d): %v", pid, err)
		}
		if done {
			break
		}
		done, err = dec.TryDecode()
		if err != nil {
			t.Fatalf("TryDecode(%d): %v", pid, err)
		}
		if done {
			break
		}
	}

	got, err := dec.Recover()
	if err != nil {
		t.Fatalf("Recover: %v", err)
	}
	if !bytes.Equal(got, msg) {
		t.Fatal("zero-copy recovered payload mismatch")
	}
}

func TestErrorPaths(t *testing.T) {
	if _, err := NewDescriptor(10, 6, 1); err != ErrInvalidSize {
		t.Fatalf("expected ErrInvalidSize for blockBytes=6, got %v", err)
	}
	desc, err := NewDescriptor(1024, 128, 1)
	if err != nil {
		t.Fatalf("NewDescriptor: %v", err)
	}
	msg := makePayload(1024, 1)
	enc, err := NewEncoder(desc, msg, EncoderOptions{})
	if err != nil {
		t.Fatalf("NewEncoder: %v", err)
	}
	defer enc.Close()
	dec, err := NewDecoder(desc, DecoderOptions{})
	if err != nil {
		t.Fatalf("NewDecoder: %v", err)
	}
	defer dec.Close()

	if _, err := dec.Recover(); err != ErrNotReady {
		t.Fatalf("expected ErrNotReady, got %v", err)
	}
	if _, err := dec.RecoverBlock(99); err != ErrInvalidInput {
		t.Fatalf("expected ErrInvalidInput for OOB block, got %v", err)
	}
	if _, err := enc.EmitPacketInto(0, make([]byte, 4)); err != ErrBufferTooSmall {
		t.Fatalf("expected ErrBufferTooSmall, got %v", err)
	}
	if _, err := enc.EmitRepair(0); err != ErrInvalidInput {
		t.Fatalf("expected ErrInvalidInput for repairID < K, got %v", err)
	}
	p0, err := enc.EmitPacket(0)
	if err != nil {
		t.Fatalf("EmitPacket(0): %v", err)
	}
	if ok, err := dec.PushPacket(0, p0); err != nil || ok {
		t.Fatalf("PushPacket(0): ok=%v err=%v", ok, err)
	}
	p0[0] ^= 0xFF
	if _, err := dec.PushPacket(0, p0); err != ErrDuplicateConflict {
		t.Fatalf("expected ErrDuplicateConflict, got %v", err)
	}
	// Max uint32 repair ID and OOB recover_block(MaxUint32) must not overflow.
	pMax, err := enc.EmitPacket(0xFFFFFFFF)
	if err != nil {
		t.Fatalf("EmitPacket(MaxUint32): %v", err)
	}
	rMax, err := enc.EmitRepair(0xFFFFFFFF)
	if err != nil {
		t.Fatalf("EmitRepair(MaxUint32): %v", err)
	}
	if !bytes.Equal(pMax, rMax) {
		t.Fatal("EmitPacket(MaxUint32) != EmitRepair(MaxUint32)")
	}
	if _, err := dec.RecoverBlock(0xFFFFFFFF); err != ErrInvalidInput {
		t.Fatalf("expected ErrInvalidInput for RecoverBlock(MaxUint32), got %v", err)
	}

	// Zero-value Descriptor must fail cleanly without panicking.
	if _, err := NewEncoder(Descriptor{}, nil, EncoderOptions{}); err != ErrInvalidInput {
		t.Fatalf("expected ErrInvalidInput for zero Descriptor encoder, got %v", err)
	}
	if _, err := NewDecoder(Descriptor{}, DecoderOptions{UseExternalOutput: true}); err != ErrInvalidInput {
		t.Fatalf("expected ErrInvalidInput for zero Descriptor decoder, got %v", err)
	}

	if _, err := NewEncoder(desc, msg, EncoderOptions{Workers: 64}); err != ErrInvalidInput {
		t.Fatalf("expected ErrInvalidInput for workers=64, got %v", err)
	}
}

func TestLifecycleCloseAndConcurrentSafety(t *testing.T) {
	desc, err := NewDescriptor(4096, 256, 9)
	if err != nil {
		t.Fatalf("NewDescriptor: %v", err)
	}
	msg := makePayload(4096, 9)
	enc, err := NewEncoder(desc, msg, EncoderOptions{Workers: 2})
	if err != nil {
		t.Fatalf("NewEncoder: %v", err)
	}
	dec, err := NewDecoder(desc, DecoderOptions{Workers: 2, UseExternalOutput: true})
	if err != nil {
		t.Fatalf("NewDecoder: %v", err)
	}
	slot, err := dec.ReserveSlot()
	if err != nil {
		t.Fatalf("ReserveSlot: %v", err)
	}

	// Concurrent emit + Close must be completely race-free under -race.
	var wg sync.WaitGroup
	for g := 0; g < 4; g++ {
		wg.Add(1)
		go func(id uint32) {
			defer wg.Done()
			for i := 0; i < 16; i++ {
				_, err := enc.EmitRepair(desc.BlockCount() + id)
				if err != nil && err != ErrInvalidInput {
					t.Errorf("unexpected error during concurrent emit/close: %v", err)
				}
			}
		}(uint32(g))
	}
	// Concurrent double Close on Encoder and Decoder.
	wg.Add(2)
	go func() { defer wg.Done(); _ = enc.Close() }()
	go func() { defer wg.Done(); _ = enc.Close() }()
	wg.Wait()

	if _, err := enc.EmitPacket(0); err != ErrInvalidInput {
		t.Fatalf("expected ErrInvalidInput after Encoder.Close, got %v", err)
	}

	var dwg sync.WaitGroup
	dwg.Add(2)
	go func() { defer dwg.Done(); _ = dec.Close() }()
	go func() { defer dwg.Done(); _ = dec.Close() }()
	dwg.Wait()

	if _, err := slot.Commit(0, 256); err != ErrInvalidInput {
		t.Fatalf("expected ErrInvalidInput committing slot after Decoder.Close, got %v", err)
	}
	slot.Release()
	if _, err := dec.PushPacket(0, make([]byte, 256)); err != ErrInvalidInput {
		t.Fatalf("expected ErrInvalidInput after Decoder.Close, got %v", err)
	}
}


func TestEncoderPlanDirectWAndEarlyPlanCloseSafety(t *testing.T) {
	for _, k := range []uint32{2, 16, 32, 64} {
		seed := uint32(0x55AA) ^ k
		plan, err := NewPlan(k, seed, PlanOptions{})
		if err != nil {
			t.Fatalf("NewPlan(K=%d): %v", k, err)
		}
		if plan.Requirements().ProfileID != ProfileDefault || plan.Requirements().BlockCount != k {
			t.Fatalf("unexpected plan requirements: %+v", plan.Requirements())
		}
		for _, s := range []uint32{31, 1216} {
			msgLen := int(k)*int(s) - 3
			msg := makePayload(msgLen, uint64(k)*100+uint64(s))
			desc, err := NewDescriptor(uint64(msgLen), s, seed)
			if err != nil {
				t.Fatalf("NewDescriptor: %v", err)
			}
			refEnc, err := NewEncoder(desc, msg, EncoderOptions{})
			if err != nil {
				t.Fatalf("NewEncoder: %v", err)
			}
			planEnc, err := plan.NewEncoder(desc, msg, EncoderOptions{SourcePolicy: SourceOwnedCopy})
			if err != nil {
				t.Fatalf("plan.NewEncoder: %v", err)
			}
			for _, pid := range []uint32{0, k - 1, k, k + 1, k + 70} {
				pRef, err := refEnc.EmitPacket(pid)
				if err != nil {
					t.Fatalf("ref EmitPacket(%d): %v", pid, err)
				}
				pGot, err := planEnc.EmitPacket(pid)
				if err != nil {
					t.Fatalf("plan EmitPacket(%d): %v", pid, err)
				}
				if !bytes.Equal(pRef, pGot) {
					t.Fatalf("K=%d S=%d pid=%d mismatch between plan Direct-W and uncached", k, s, pid)
				}
			}
			_ = refEnc.Close()
			if s == 1216 {
				// Close plan BEFORE planEnc to verify refcounted C arena lifetime safety!
				_ = plan.Close()
				if _, err := planEnc.EmitRepair(k + 5); err != nil {
					t.Fatalf("EmitRepair after early plan.Close(): %v", err)
				}
			}
			_ = planEnc.Close()
		}
		_ = plan.Close()
	}
}

func TestHardeningRegimeValueCopyCgoScrubAndOddTail(t *testing.T) {
	if ResultString(-1) != "WirehairV3_Unknown" || ResultString(9999) != "WirehairV3_Unknown" {
		t.Fatalf("unexpected ResultString for out-of-range code")
	}

	// P0-09: exact Pc16 <= 58,368 -> Pc32 >= 58,369 boundary across plan/encoder/decoder (E=16 & E=1024).
	for _, tc := range []struct {
		k    uint32
		want Regime
	}{
		{58368, RegimePc16},
		{58369, RegimePc32},
		{60000, RegimePc32},
		{60001, RegimePc32},
	} {
		desc, err := NewDescriptor(uint64(tc.k)*64, 64, 1)
		if err != nil {
			t.Fatalf("NewDescriptor(K=%d): %v", tc.k, err)
		}
		pr, err := QueryPlanRequirements(ProfileDefault, tc.k, 1, PlanOptions{})
		if err != nil || pr.Regime != tc.want {
			t.Fatalf("K=%d plan regime=%v err=%v want=%v", tc.k, pr.Regime, err, tc.want)
		}
		er, err := EncoderRequirements(desc, EncoderOptions{})
		if err != nil || er.Regime != tc.want {
			t.Fatalf("K=%d enc regime=%v err=%v want=%v", tc.k, er.Regime, err, tc.want)
		}
		dr16, err := DecoderRequirements(desc, DecoderOptions{MaxExtraRepairs: 16})
		if err != nil || dr16.Regime != tc.want {
			t.Fatalf("K=%d dec16 regime=%v err=%v want=%v", tc.k, dr16.Regime, err, tc.want)
		}
		dr1024, err := DecoderRequirements(desc, DecoderOptions{MaxExtraRepairs: 1024})
		if err != nil || dr1024.Regime != tc.want {
			t.Fatalf("K=%d dec1024 regime=%v err=%v want=%v", tc.k, dr1024.Regime, err, tc.want)
		}
	}

	// P0-03 & P1-07 & P2-12: value-copied Plan + cross-ISA + 1B final block + multiple retained encoders + C arena Go-pointer scan!
	for _, k := range []uint32{16, 64} {
		for _, s := range []uint32{63, 65} {
			msgLen := int(k-1)*int(s) + 1
			msg := makePayload(msgLen, uint64(k*1000+s))
			lo := uintptr(unsafe.Pointer(&msg[0]))
			hi := lo + uintptr(len(msg))
			desc, err := NewDescriptor(uint64(msgLen), s, 0)
			if err != nil {
				t.Fatalf("NewDescriptor: %v", err)
			}

			plan, err := NewPlan(k, 0, PlanOptions{ISAOverride: ISAScalar})
			if err != nil {
				t.Fatalf("NewPlan: %v", err)
			}
			planValCopy := *plan

			encStand, err := NewEncoder(desc, msg, EncoderOptions{SourcePolicy: SourcePreparedFast})
			if err != nil {
				t.Fatalf("NewEncoder standalone: %v", err)
			}
			encPlanPrep, err := planValCopy.NewEncoder(desc, msg, EncoderOptions{SourcePolicy: SourcePreparedFast, ISAOverride: ISAAuto})
			if err != nil {
				t.Fatalf("planValCopy.NewEncoder PreparedFast: %v", err)
			}
			encPlanOwn, err := plan.NewEncoder(desc, msg, EncoderOptions{SourcePolicy: SourceOwnedCopy, ISAOverride: ISAAuto})
			if err != nil {
				t.Fatalf("plan.NewEncoder OwnedCopy: %v", err)
			}
			encPlanBor, err := plan.NewEncoder(desc, msg, EncoderOptions{UseBorrowedImmutable: true, ISAOverride: ISAAuto})
			if err != nil {
				t.Fatalf("plan.NewEncoder Borrowed: %v", err)
			}

			if err := planValCopy.Close(); err != nil {
				t.Fatalf("planValCopy.Close: %v", err)
			}
			if err := plan.Close(); err != nil {
				t.Fatalf("plan.Close: %v", err)
			}

			if err := encPlanBor.DetachInput(); err != nil {
				t.Fatalf("DetachInput: %v", err)
			}
			if err := encPlanBor.DetachInput(); err != nil {
				t.Fatalf("repeat DetachInput: %v", err)
			}

			for i := range msg {
				msg[i] ^= 0xFF
			}
			runtime.GC()
			for name, e := range map[string]*Encoder{
				"standalone": encStand,
				"planPrep":   encPlanPrep,
				"planOwn":    encPlanOwn,
				"planBor":    encPlanBor,
			} {
				if e.arenaContainsGoRange(lo, hi) {
					t.Fatalf("%s encoder C arena still retains Go slice pointer in [%#x, %#x)!", name, lo, hi)
				}
			}

			for _, pid := range []uint32{0, k - 1, k, k + 1, k + 33} {
				want, err := encStand.EmitPacket(pid)
				if err != nil {
					t.Fatalf("encStand.EmitPacket(%d): %v", pid, err)
				}
				for name, e := range map[string]*Encoder{
					"planPrep": encPlanPrep,
					"planOwn":  encPlanOwn,
					"planBor":  encPlanBor,
				} {
					got, err := e.EmitPacket(pid)
					if err != nil || !bytes.Equal(got, want) {
						t.Fatalf("K=%d S=%d %s pid=%d mismatch (err=%v)", k, s, name, pid, err)
					}
				}
			}

			_ = encStand.Close()
			_ = encPlanPrep.Close()
			_ = encPlanOwn.Close()
			_ = encPlanBor.Close()
		}
	}
}
