package wirehair

import "unsafe"

// wh3EncoderHeaderScanBytes bounds the pointer-retention audit strictly to the
// Wh3EncoderBase header metadata prefix (<= 192 B), never scanning d_table_64
// solved payload stripes that legitimately contain arbitrary user message bytes.
const wh3EncoderHeaderScanBytes = 192

func (e *Encoder) arenaHeaderContainsGoRange(lo, hi uintptr) bool {
	if e == nil || lo >= hi {
		return false
	}
	e.mu.RLock()
	defer e.mu.RUnlock()
	if e.arena == nil || e.req.ArenaBytes == 0 {
		return false
	}
	scanBytes := uintptr(e.req.ArenaBytes)
	if scanBytes > wh3EncoderHeaderScanBytes {
		scanBytes = wh3EncoderHeaderScanBytes
	}
	const ptrSize = unsafe.Sizeof(uintptr(0))
	base := (*byte)(e.arena)
	for off := uintptr(0); off+ptrSize <= scanBytes; off += ptrSize {
		v := *(*uintptr)(unsafe.Add(unsafe.Pointer(base), off))
		if v >= lo && v < hi {
			return true
		}
	}
	return false
}
