// Copyright (c) 2026 Christopher A. Taylor. All rights reserved.
// BSD-3-Clause License.
#pragma once

#include "wh3_direct_four.hpp"

namespace wirehair::v3 {
namespace {
// AVX2 and plain AVX512 only require 128-bit carry-less multiply.
struct PclmulFour {
    static constexpr size_t bytes = 16;
    struct Acc { __m128i even, odd; };
    static Acc zero() noexcept { return {_mm_setzero_si128(), _mm_setzero_si128()}; }
    static __m128i load(const uint8_t* p) noexcept {
        return _mm_loadu_si128(reinterpret_cast<const __m128i*>(p));
    }
    static void mac(Acc& a, __m128i x, uint64_t c) noexcept {
        const auto y = _mm_set1_epi64x(static_cast<long long>(c));
        a.even = _mm_xor_si128(a.even, _mm_clmulepi64_si128(x, y, 0));
        a.odd  = _mm_xor_si128(a.odd, _mm_clmulepi64_si128(x, y, 17));
    }
    static __m128i fold(__m128i x) noexcept {
        const auto poly = _mm_set1_epi64x(0x1b);
        const auto h = _mm_clmulepi64_si128(x, poly, 1);
        const auto r = _mm_clmulepi64_si128(h, poly, 1);
#if defined(__AVX512VL__)
        return _mm_ternarylogic_epi64(x, h, r, 0x96);
#else
        return _mm_xor_si128(x, _mm_xor_si128(h, r));
#endif
    }
    static void store(uint8_t* p, Acc a) noexcept {
        _mm_storeu_si128(reinterpret_cast<__m128i*>(p), _mm_unpacklo_epi64(fold(a.even), fold(a.odd)));
    }
};
} // namespace
} // namespace wirehair::v3
