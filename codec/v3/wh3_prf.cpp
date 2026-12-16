// Copyright (c) 2026 Christopher A. Taylor.  All rights reserved.
// BSD-3-Clause License.

#include "wh3_internal.hpp"

namespace wirehair {
namespace v3 {

bool wh3_get_pc_params(uint32_t k, Wh3PcParams* out) noexcept {
    if (out == nullptr || k < WIREHAIR_V3_MIN_BLOCKS || k > WIREHAIR_V3_MAX_BLOCKS) {
        return false;
    }
    *out = Wh3PcParams{};
    out->k = k;
    out->h = 48u;
    return true;
}

}  // namespace v3
}  // namespace wirehair
