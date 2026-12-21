// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
//
// Internal specialization of NEON_PMULL. Only the dispatcher may enter
// this translation unit, after checking both FEAT_PMULL and FEAT_SHA3.
#if defined(__aarch64__) || defined(_M_ARM64)
#if defined(_MSC_VER) && !defined(__clang__)
#include <arm64_neon.h>
#else
#include <arm_neon.h>
#endif
static inline uint64x2_t wh3_sha3_fold(uint64x2_t a, uint64x2_t b, uint64x2_t c) noexcept {
    return vreinterpretq_u64_u8(veor3q_u8(vreinterpretq_u8_u64(a), vreinterpretq_u8_u64(b),
                                          vreinterpretq_u8_u64(c)));
}
#endif
#define WH3_NEON_PMULL_TU 1
#define WH3_NEON_SHA3_TU 1
#include "wh3_kernels_neon.cpp"
