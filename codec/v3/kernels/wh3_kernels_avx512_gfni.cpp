// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.
// Initial forwarding stub for @cheetah-t1 to replace with full AVX512_GFNI SIMD kernels.

#include "wh3_kernels.hpp"

namespace wirehair {
namespace v3 {

const Wh3KernelTable* get_wh3_kernels_avx512_gfni() noexcept {
    return get_wh3_kernels_scalar();
}

}  // namespace v3
}  // namespace wirehair
