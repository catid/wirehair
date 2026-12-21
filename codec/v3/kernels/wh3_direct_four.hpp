// Copyright (c) 2026 Christopher A. Taylor. All rights reserved.
// BSD-3-Clause License.
#pragma once

namespace wirehair::v3 {
namespace {
// Byte-sliced NEON needs more product temporaries than native carryless
// multiply. Keep two outputs live at a time on that backend.
template<class Ops>
inline void emit_two_dense(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                           size_t lanes, uint8_t* dst, size_t stride) noexcept {
    for (size_t off = 0; off < lanes * 8u; off += Ops::bytes) {
        auto a = Ops::zero(), b = Ops::zero();
        for (uint32_t j = 0; j < k; ++j) {
            const auto x = Ops::load(src[j] + off);
            Ops::mac(a, x, w[j]);
            Ops::mac(b, x, w[k + j]);
        }
        Ops::store(dst + off, a);
        Ops::store(dst + off + stride, b);
    }
}

// A single source load feeds four independent multiply-accumulate chains.
// Explicit accumulators avoid indexed vector temporaries in the inner loop.
template<class Ops>
inline void emit_four_dense(const uint64_t* w, const uint8_t* const* src, uint32_t k,
                              size_t lanes, uint8_t* dst, size_t stride) noexcept {
    for (size_t off = 0; off < lanes * 8u; off += Ops::bytes) {
        auto a = Ops::zero(), b = Ops::zero(), c = Ops::zero(), d = Ops::zero();
        for (uint32_t j = 0; j < k; ++j) {
            const auto x = Ops::load(src[j] + off);
            Ops::mac(a, x, w[j]);
            Ops::mac(b, x, w[k + j]);
            Ops::mac(c, x, w[2u * k + j]);
            Ops::mac(d, x, w[3u * k + j]);
        }
        Ops::store(dst + off, a);
        Ops::store(dst + off + stride, b);
        Ops::store(dst + off + 2u * stride, c);
        Ops::store(dst + off + 3u * stride, d);
    }
}
} // namespace
} // namespace wirehair::v3
