// Copyright (c) 2026 Christopher A. Taylor. All rights reserved.
// BSD-3-Clause License.
#pragma once

// Included by each x86 AVX leaf. Keep this local to the ISA translation unit.
namespace wirehair::v3 {
namespace {
template<class ColIdx>
inline void prefetch_support(const uint8_t* d, const ColIdx* cols, uint32_t degree) noexcept {
    // A hint for every tap saturates the load ports. Start two cache
    // misses early and let the independent XOR loads overlap the rest.
    for (unsigned j = 0; j < 2; ++j)
        _mm_prefetch(reinterpret_cast<const char*>(d + size_t(cols[j]) * 64u), _MM_HINT_T0);
    if (degree == 6u && cols[5] != static_cast<ColIdx>(-1))
        _mm_prefetch(reinterpret_cast<const char*>(d + size_t(cols[5]) * 64u), _MM_HINT_T0);
}
} // namespace
} // namespace wirehair::v3
